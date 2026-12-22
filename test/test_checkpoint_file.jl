# test/test_checkpoint_file.jl
# ----------------------------
# Checkpoint/restart, step 2 (projectinstructions/FloodA5_Checkpoint_Design_2026-12.md
# §2, §4): the checkpoint file — `FO.write_checkpoint` / `FO.read_checkpoint`
# (io/FloodA5Checkpoint.jl, docs/DATA_FORMATS.md §2b) and the mesh identity
# (`_geometry_id`, `_ckpt_mesh_ref`). Step 1 (test_checkpoint.jl) covers the
# in-memory round trip on every configuration; here the state goes through
# the file, on three of them (30×30 Cartesian grid, the step-1 fixtures).
#
#   F1  write → read → `_restore_state!` → on to T equals the uninterrupted
#       run bit for bit: standard (CPU), SGS (CPU, statistics on their own
#       cadence), SWE (KACPU Float32), SGS --sgs-momentum advection (KACPU
#       Float32: its wet centroids `wet_cx`, `wet_cy`, 0.22.0), and with the
#       fixes of 0.23.0 (KACPU Float32: `face_Astar` under --sgs-mom-dt
#       area); the read snapshot equals the one written.
#   C4  atomic overwrite: a failure mid-write leaves the previous checkpoint
#       readable and a `.partial`; the reader refuses complete = 0, a damaged
#       dataset, another format version, one wet centroid without the other
#       (a CheckpointError, 0.23.0; it was a KeyError); a failed rename keeps
#       the old file.
#   C7  Float32 runs store the solver's arrays as Float32 (volume, clamp
#       Float64); a value that is not exactly a Float32 (a snapshot before
#       the first step) keeps Float64. The wet centroids are written for an
#       advection run only.
#   F2  NaN, −Inf, −0.0 round trip; all-zero arrays are not written (zero = 1);
#       `state_id` identifies the state; `/mesh_ref` and `geometry_id`.
#
#   FLOODA5_NO_VIS=1 julia --project=. test/test_checkpoint_file.jl

ENV["FLOODMODEL_INCLUDE_ONLY"] = "1"
include(joinpath(@__DIR__, "..", "FloodModel.jl"))
ENV["FLOODMODEL_INCLUDE_ONLY"] = ""

using Test, Logging, HDF5

_quiet(f) = with_logger(f, SimpleLogger(stderr, Logging.Error))
const _R = A5Grid._EARTH_R
_deg(m) = rad2deg(m / _R)
const MESH = _quiet(() -> generate_cartesian_mesh_bounds(0.0, 0.0, 30.5 * _deg(25.0), 30.5 * _deg(25.0), 25.0;
                                                        lat_ref = 0.0))
const KAF32 = KADevice(KernelAbstractions.CPU(); precision = Float32)
const DIR = mktempdir()

_xn(m) = (x = [c.center_lon for c in m.cells]; y = [c.center_lat for c in m.cells];
          ((x .- minimum(x)) ./ (maximum(x) - minimum(x)), (y .- minimum(y)) ./ (maximum(y) - minimum(y))))

# test_checkpoint.jl's fixture: a sloping bed with a bump, a lake (x > 0.75),
# a point source upslope and a rain point; open boundaries
function _state(mesh, method; kw...)
    m = deepcopy(mesh); xm, ym = _xn(m)
    m.static_vars["elevation"] = 2.0 .* (1 .- xm) .+ 0.5 .* exp.(-((xm .- 0.4) .^ 2 .+ (ym .- 0.5) .^ 2) ./ 0.01)
    s = _quiet(() -> initialise_flow_model(m, method; manning_n = 0.03, kw...))
    fill!(s.ghost_cell_bc, ZeroGradient)
    s.volume .= max.(0.5 .- s.elevation, 0.0) .* s.cell_area
    s.water_depth .= s.volume ./ s.cell_area
    k = argmin(abs.(xm .- 0.6) .+ abs.(ym .- 0.5))
    kr = argmin(abs.(xm .- 0.3) .+ abs.(ym .- 0.3))
    srcs = AbstractSource[InjectionPoint(k, s.cell_ids[k], 5.0, m.cells[k].center_lon, m.cells[k].center_lat),
                          RainPoint(kr, s.cell_ids[kr], 0.5, m.cells[kr].center_lon, m.cells[kr].center_lat,
                                    0.5 * 3.6e6 / s.cell_area[kr])]
    return m, s, srcs
end

function _sgs_state(mesh; kw...)
    m, s, srcs = _state(mesh, StandardFlow(); kw...)
    nb = 8; nsl = s.max_neighbours
    s.sgs_tables = [begin
        z = s.elevation[i]; A = s.cell_area[i]
        eb = collect(range(z, z + 2.0; length = nb))
        SGSTable(eb, A .* (eb .- z) .* (1 .+ 0.1 .* (eb .- z)), fill(A, nb), A, z, z + 2.0,
                 repeat(10.0 .* (eb .- z) .+ 0.5, 1, nsl), repeat(10.0 .+ 2.0 .* (eb .- z), 1, nsl))
    end for i in eachindex(s.cell_ids)]
    return m, s, srcs
end
# --sgs-momentum advection, with wet centroids off the cell centres (as test_checkpoint.jl)
function _sgs_adv_state(mesh; kw...)
    m, s, srcs = _sgs_state(mesh; kw...)
    for (i, t) in enumerate(s.sgs_tables)
        f = (t.z_max .- t.elev_bins) ./ (t.z_max - t.z_min)
        t.wet_cx .= (3.0 + sin(i)) .* f; t.wet_cy .= -2.0 .* cos(0.7i) .* f
    end
    s.sgs_mom = _sgs_mom_work(_swe_face_geometry(m.cells, s.edges), s, :advection)
    return m, s, srcs
end
# … with the fixes of 0.23.0 (as test_checkpoint.jl): its Δt reads `Astar`
function _sgs_fix_state(mesh; kw...)
    m, s, srcs = _sgs_adv_state(mesh; kw...)
    _sgs_mom_options!(s.sgs_mom; inflow = :speedcap, dt = :area, residence = 1.0)
    return m, s, srcs
end

# isequal over nested NamedTuples / arrays (NaN = NaN, −0.0 ≠ 0.0): the fields that differ
function _diff(a, b, path = "")
    if a isa NamedTuple && b isa NamedTuple
        keys(a) == keys(b) || return ["$path: fields $(keys(a)) vs $(keys(b))"]
        return reduce(vcat, (_diff(a[k], b[k], "$path.$k") for k in keys(a)); init = String[])
    end
    return isequal(a, b) ? String[] : [path]
end

_cells(s) = (volume = s.volume, water_depth = s.water_depth, qvec_u = s.qvec_u, qvec_v = s.qvec_v,
             flux = s.edges.flux, flux_Q = s.edges.flux_Q, vol_removed = s.vol_removed,
             ghost = [(g.flux_prev, g.is_Q_flux) for g in s.ghost_edges],
             clamp = s.swe === nothing ? nothing : s.swe.clamp_vol)
function _file(p)
    st = FO.read_statistics(p)
    return (t = FO.frame_times(p), vars = Dict(v => FO.read_var(p, v) for v in FO.frame_vars(p)),
            stats = st === nothing ? nothing : st[1])
end
_out(path, T; stats_interval = NaN) =
    SimOutput(path = path, interval = T / 9.6, enabled = true, stats_interval = stats_interval, flood_depth = 0.05)
_run!(m, s, srcs, method, backend; T, order, courant, out, checkpoint = nothing, resume = nothing) =
    _quiet(() -> run_simulation!(s, m, T, 10.0, nothing, :none, out; method, courant, source_order = order,
                                 all_sources = srcs, backend, checkpoint, resume))

const _STD = scheme_options(:recommended, :standard)
const _SGS = scheme_options(:recommended, :sgs)
const CONFIGS = [
    ("standard", StandardFlow(), () -> _state(MESH, StandardFlow(); _STD...), CPUThreads(), :post, 0.7, NaN, 240.0),
    ("sgs", SGSFlow(), () -> _sgs_state(MESH; _SGS...), CPUThreads(), :post, 0.5, 7.0, 240.0),
    ("swe-f32", SWEFlow(), () -> _state(MESH, SWEFlow()), KAF32, :pre, 0.7, NaN, 120.0),
    ("sgs-adv-f32", SGSFlow(), () -> _sgs_adv_state(MESH; _SGS...), KAF32, :post, 0.5, NaN, 240.0),
    ("sgs-fix-f32", SGSFlow(), () -> _sgs_fix_state(MESH; _SGS...), KAF32, :post, 0.5, NaN, 240.0)]

# what PR 3 will pass: the run record, the mesh reference
_meta(s, m) = (run = Dict{String,Any}("argv" => ["--flow-model", "x"], "options" => Dict("courant" => 0.7),
                                      "flow_model" => "x"),
               mesh_ref = _ckpt_mesh_ref(s, m; cell_order = :file))

const SNAPS = Dict{String,Any}()          # mid-run snapshots, for the later test sets

@testset "F1 — through the file: continuation = the uninterrupted run ($name)" for
        (name, method, build, be, order, courant, si, T) in CONFIGS
    pA, pB = joinpath(DIR, "$(name)_A.h5"), joinpath(DIR, "$(name)_B.h5")
    ck = joinpath(DIR, "$(name).ckpt.h5")
    m, sA, srcs = build(); sB = deepcopy(sA)
    mid = Ref{Any}(nothing); finA = Ref{Any}(nothing); finB = Ref{Any}(nothing)
    meta = _meta(sA, m)
    cb = (info, take) -> begin
        if info.final
            finA[] = take()
        elseif mid[] === nothing && info.t >= T / 2
            mid[] = take()
            w = FO.write_checkpoint(ck, mid[]; kind = :at, t_requested = T / 2, sequence = 1, meta...,
                                    output_path = pA, accounting = Dict("vol_added" => 1.5))
            @test w.renamed && w.path == ck && !isfile(ck * ".partial") && w.bytes == filesize(ck)
            cp(pA, pB; force = true)
        end
    end
    _run!(m, sA, srcs, method, be; T, order, courant, out = _out(pA, T; stats_interval = si), checkpoint = cb)
    snap = mid[]
    SNAPS[name] = snap
    # the file holds the snapshot exactly
    r = FO.read_checkpoint(ck)
    d = _diff(r, snap)
    @test isempty(d) || (@info "differ: $d"; false)
    @test r.precision === snap.precision === (be isa CPUThreads ? Float64 : Float32)
    # restore from the file into a fresh state, on to T
    outB = _out(pB, T; stats_interval = si)
    resume = _restore_state!(sB, outB, r)
    _run!(m, sB, srcs, method, be; T, order, courant, out = outB, resume,
          checkpoint = (info, take) -> (info.final && (finB[] = take())))
    d = _diff(finA[], finB[])
    @test isempty(d) || (@info "differ: $d"; false)
    @test isempty(_diff(_cells(sA), _cells(sB)))
    @test isequal(_file(pA), _file(pB))
    # what else the file records
    info = FO.checkpoint_info(ck)
    @test info["kind"] == "at" && info["t_requested"] == T / 2 && info["sequence"] == 1
    @test info["t"] == snap.t && info["step"] == snap.step && info["complete"] == 1
    @test info["format"] == "FloodA5 checkpoint" && info["format_version"] == 1
    @test length(info["state_id"]) == 64 && !haskey(info, "parent_state_id")
    @test info["run"]["argv"] == ["--flow-model", "x"] && info["run"]["options"]["courant"] == 0.7
    @test info["mesh_ref"]["geometry_id"] == meta.mesh_ref["geometry_id"]
    @test info["mesh_ref"]["n_cells"] == length(sA.cell_ids) && info["mesh_ref"]["kind"] == "unsaved"
    @test info["state"]["flow_model"] == String(snap.flow_model)
    @test info["accounting"]["vol_applied"] == snap.vol_applied && info["accounting"]["vol_added"] == 1.5
    @test info["accounting"]["vol_domain"] == sum(snap.volume)
    @test info["output"]["parent_output"] == pA && info["output"]["frame_count"] == snap.output.frame_count
    println("  $name: $(length(sA.cell_ids)) cells, $(sA.edges.n_edges) edges: checkpoint ",
            filesize(ck), " bytes (", round(filesize(ck) / length(sA.cell_ids); digits = 1), " per cell)")
end

@testset "C7 — Float32 datasets" begin
    snap = SNAPS["swe-f32"]
    ck = joinpath(DIR, "swe-f32.ckpt.h5")
    h5open(ck, "r") do f
        T(n) = eltype(f["state/$n"])
        @test all(T(n) === Float32 for n in ("water_depth", "qvec_u", "qvec_v", "ghost_flux_prev"))
        @test T("volume") === Float64 && T("clamp_vol") === Float64 && T("ghost_is_Q") === UInt8
        @test eltype(f["output/stats/md"]) === Float32 && eltype(f["output/stats/pending"]) === UInt8
        @test eltype(f["output/stats/dur"]) === Float64          # the durations' sum (Float32 up to 0.25.2)
        @test read(attributes(f["state"])["precision"]) == "Float32"
    end
    # SGS advection (0.22.0): the wet centroids, Float32; SGS none has none
    h5open(joinpath(DIR, "sgs-adv-f32.ckpt.h5"), "r") do f
        @test eltype(f["state/wet_cx"]) === Float32 && eltype(f["state/wet_cy"]) === Float32
        @test eltype(f["state/flux_Q"]) === Float32 && eltype(f["state/face_A"]) === Float32
    end
    h5open(joinpath(DIR, "sgs.ckpt.h5"), "r") do f
        @test !haskey(f["state"], "wet_cx") && haskey(f["state"], "face_A")
    end
    # with --sgs-mom-dt area (0.23.0): the faces' flow areas of the last pass A0, Float32 too
    h5open(joinpath(DIR, "sgs-fix-f32.ckpt.h5"), "r") do f
        @test eltype(f["state/face_Astar"]) === Float32
    end
    h5open(joinpath(DIR, "sgs-adv-f32.ckpt.h5"), "r") do f
        @test !haskey(f["state"], "face_Astar")
    end
    @test haskey(FO.read_checkpoint(joinpath(DIR, "sgs-fix-f32.ckpt.h5")), :face_Astar)
    @test !haskey(FO.read_checkpoint(joinpath(DIR, "sgs.ckpt.h5")), :wet_cx)
    # standard flow on Float32: its edge momentum too
    m, s, srcs = _state(MESH, StandardFlow(); _STD...)
    fin = Ref{Any}(nothing)
    _run!(m, s, srcs, StandardFlow(), KAF32; T = 30.0, order = :post, courant = 0.7, out = SimOutput(),
          checkpoint = (info, take) -> (info.final && (fin[] = take())))
    p = joinpath(DIR, "std-f32.ckpt.h5")
    FO.write_checkpoint(p, fin[])
    h5open(p, "r") do f
        @test eltype(f["state/flux"]) === Float32 && eltype(f["state/water_depth"]) === Float32
    end
    @test isempty(_diff(FO.read_checkpoint(p), fin[]))
    # before the first step the host's depths are V/A in Float64, not Float32 values: kept Float64
    m, s, _ = _state(MESH, SWEFlow())
    s0 = merge(_snapshot_state(s, nothing, (t = 0.0, step = 0, vol_applied = 0.0, vol_initial = 0.0,
                                            flow_model = :swe), nothing), (precision = Float32,))
    @test !all(x -> Float64(Float32(x)) == x, s0.water_depth)
    p0 = joinpath(DIR, "swe-f32-0.ckpt.h5")
    FO.write_checkpoint(p0, s0)
    h5open(p0, "r") do f
        @test eltype(f["state/water_depth"]) === Float64
        @test eltype(f["state/qvec_u"]) === Float32           # zeros are Float32 values
    end
    @test isempty(_diff(FO.read_checkpoint(p0), s0))
end

@testset "F2 — special values, zero arrays, state_id, mesh identity" begin
    snap = SNAPS["standard"]
    o = snap.output
    q = copy(snap.qvec_u); q[1] = NaN; q[2] = -Inf; q[3] = Inf; q[4] = -0.0
    st = merge(o.stats, (t1 = NaN, tfirst = (x = copy(o.stats.tfirst); x[1] = -Inf32; x)))
    s2 = merge(snap, (qvec_u = q, output = merge(o, (last_write_t = -Inf, last_stats_t = -Inf,
                                                     stats_interval = NaN, stats = st))))
    p = joinpath(DIR, "special.ckpt.h5")
    FO.write_checkpoint(p, s2)
    r = FO.read_checkpoint(p)
    @test isempty(_diff(r, s2))
    @test isnan(r.qvec_u[1]) && r.qvec_u[2] == -Inf && r.qvec_u[3] == Inf && signbit(r.qvec_u[4])
    @test r.output.last_write_t == -Inf && isnan(r.output.stats_interval) && isnan(r.output.stats.t1)
    @test r.output.stats.tfirst[1] == -Inf32
    # no output; a snapshot before the first step: zero arrays are not written
    m, s, _ = _state(MESH, StandardFlow(); _STD...)
    s0 = _snapshot_state(s, nothing, (t = 0.0, step = 0, vol_applied = 0.0, vol_initial = 0.0,
                                      flow_model = :standard), nothing)
    p0 = joinpath(DIR, "zero.ckpt.h5")
    FO.write_checkpoint(p0, s0; kind = :end)
    r0 = FO.read_checkpoint(p0)
    @test isempty(_diff(r0, s0)) && r0.output === nothing
    h5open(p0, "r") do f
        for n in ("qvec_u", "qvec_v", "flux", "ghost_flux_prev", "ghost_is_Q")
            d = f["state/$n"]
            @test read(attributes(d)["zero"]) == 1 && length(d) > 0
        end
        @test !haskey(attributes(f["state/volume"]), "zero") && !haskey(f, "output")
    end
    # −0.0 is not zero: written
    s0m = merge(s0, (flux = (x = copy(s0.flux); x[5] = -0.0; x),))
    FO.write_checkpoint(p0, s0m)
    @test signbit(FO.read_checkpoint(p0).flux[5])
    h5open(p0, "r") do f; @test !haskey(attributes(f["state/flux"]), "zero"); end
    # state_id: the state, not the file
    id(x) = FO.write_checkpoint(joinpath(DIR, "id.ckpt.h5"), x; sequence = rand(1:9)).state_id
    @test id(snap) == id(snap) == FO.checkpoint_info(joinpath(DIR, "standard.ckpt.h5"))["state_id"]
    @test id(merge(snap, (step = snap.step + 1,))) != id(snap)
    @test id(merge(snap, (vol_applied = nextfloat(snap.vol_applied),))) != id(snap)
    vv = copy(snap.volume); vv[7] = nextfloat(vv[7])
    @test id(merge(snap, (volume = vv,))) != id(snap)
    FO.write_checkpoint(p0, s0; parent_state_id = id(snap), run_uuid = "u-1", flooda5_version = "9.9.9")
    i0 = FO.checkpoint_info(p0)
    @test i0["parent_state_id"] == id(snap) && i0["run_uuid"] == "u-1" && i0["flooda5_version"] == "9.9.9"
    @test i0["kind"] == "interval" && !haskey(i0, "t_requested")
    # the mesh identity
    m, s, _ = _state(MESH, StandardFlow(); _STD...)
    g = _geometry_id(s)
    @test g == _geometry_id(deepcopy(s)) && length(g.geometry_id) == 8
    s1 = deepcopy(s); s1.elevation[10] += 1e-9
    s2_ = deepcopy(s); s2_.edges.width[3] *= 1.0 + 1e-12
    @test _geometry_id(s1).geometry_id != g.geometry_id && _geometry_id(s2_).geometry_id != g.geometry_id
    _, ss, _ = _sgs_state(MESH; _SGS...)
    gs = _geometry_id(ss)
    ss.sgs_tables[5].face_A[2, 1] += 1e-9
    @test _geometry_id(ss).geometry_id != gs.geometry_id && _geometry_id(ss).sgs_tables_crc != gs.sgs_tables_crc
    perm = collect(length(s.cell_ids):-1:1)
    mr = _ckpt_mesh_ref(s, m; cell_order = :spatial, cell_perm = perm, output_path = "o.h5")
    @test mr["kind"] == "output" && mr["path"] == abspath("o.h5") && mr["cell_order"] == "spatial"
    @test mr["perm_crc"] != _ckpt_mesh_ref(s, m)["perm_crc"] && mr["geometry_id"] == g.geometry_id
    @test mr["n_ghost"] == length(s.ghost_edges) && mr["n_edges"] == s.edges.n_edges
    pq = joinpath(DIR, "mesh.parquet"); write(pq, "not really a mesh")
    mq = _ckpt_mesh_ref(s, m; mesh_path = pq)
    @test mq["kind"] == "parquet" && mq["sha256"] == FO.sha256_file(pq)
end

@testset "C4 — atomic overwrite and refusals" begin
    p = joinpath(DIR, "c4.ckpt.h5")
    a, b = SNAPS["standard"], SNAPS["sgs"]
    wa = FO.write_checkpoint(p, a; sequence = 1)
    # a failure in the middle of the next write: the old file stays, the new one is a .partial
    boom = stage -> stage === :state && error("disk full (test)")
    @test_throws ErrorException FO.write_checkpoint(p, b; sequence = 2, _hook = boom)
    @test isfile(p * ".partial")
    @test isempty(_diff(FO.read_checkpoint(p), a)) && FO.checkpoint_info(p)["sequence"] == 1
    e = try FO.read_checkpoint(p * ".partial"); nothing catch x; x end
    @test e isa FO.CheckpointError && occursin("incomplete", sprint(showerror, e))
    @test_throws FO.CheckpointError FO.checkpoint_info(p * ".partial")
    # the next write replaces both
    wb = FO.write_checkpoint(p, b; sequence = 2)
    @test wb.renamed && !isfile(p * ".partial") && isempty(_diff(FO.read_checkpoint(p), b))
    # a rename that fails (a viewer holding the file on Windows): the old one is kept, the run goes on
    wf = with_logger(NullLogger()) do
        FO.write_checkpoint(p, a; sequence = 3, rename = (x, y) -> error("in use (test)"))
    end
    @test !wf.renamed && wf.path == p * ".partial" && wf.state_id == wa.state_id
    @test isempty(_diff(FO.read_checkpoint(p), b))                 # the previous checkpoint
    @test isempty(_diff(FO.read_checkpoint(p * ".partial"), a))    # the new one, complete
    @test (@test_logs (:warn, r"cannot replace") match_mode = :any FO.write_checkpoint(p, a; rename = (x, y) -> error("x"))).renamed == false
    rm(p * ".partial")
    if Sys.iswindows()                     # the real case: the old file open (a viewer)
        wl = h5open(p, "r") do _
            with_logger(() -> FO.write_checkpoint(p, a), NullLogger())
        end
        @test !wl.renamed && isempty(_diff(FO.read_checkpoint(p), b))
        @test FO.write_checkpoint(p, a).renamed && !isfile(p * ".partial")   # closed: replaced
        FO.write_checkpoint(p, b)
    end
    # a damaged dataset
    q = joinpath(DIR, "c4-damaged.ckpt.h5"); cp(p, q; force = true)
    h5open(q, "r+") do f; f["state/volume"][3] = f["state/volume"][3] + 1.0; end
    e = try FO.read_checkpoint(q); nothing catch x; x end
    @test e isa FO.CheckpointError && occursin("damaged", sprint(showerror, e)) && occursin("volume", e.msg)
    cp(p, q; force = true)
    h5open(q, "r+") do f; f["output/stats/md"][1] = 99f0; end
    @test_throws FO.CheckpointError FO.read_checkpoint(q)
    # an edited CRC attribute (the data agree with it, not with state_id)
    cp(p, q; force = true)
    h5open(q, "r+") do f
        d = f["state/volume"]; x = read(d); x[3] += 1.0; d[:] = x
        delete_attribute(d, "crc32c"); attributes(d)["crc32c"] = FO.crc32c_array(x)
    end
    e = try FO.read_checkpoint(q); nothing catch x; x end
    @test e isa FO.CheckpointError && occursin("state_id", e.msg)
    # another format version; not a checkpoint
    cp(p, q; force = true)
    h5open(q, "r+") do f; delete_attribute(f, "format_version"); attributes(f)["format_version"] = 2; end
    e = try FO.read_checkpoint(q); nothing catch x; x end
    @test e isa FO.CheckpointError && occursin("version 2", e.msg)
    # one wet centroid without the other (0.23.0: a CheckpointError, not a KeyError)
    for drop in (:wet_cy, :wet_cx)
        q1 = joinpath(DIR, "c4-$drop.ckpt.h5")
        FO.write_checkpoint(q1, Base.structdiff(SNAPS["sgs-adv-f32"], NamedTuple{(drop,)}))
        e = try FO.read_checkpoint(q1); nothing catch x; x end
        @test e isa FO.CheckpointError && occursin(String(drop), e.msg)
    end
    @test_throws FO.CheckpointError FO.read_checkpoint(joinpath(DIR, "standard_A.h5"))
    @test_throws FO.CheckpointError FO.read_checkpoint(joinpath(DIR, "nothing-here.h5"))
    @test_throws ArgumentError FO.write_checkpoint(q, a; kind = :sometimes)
end

println("\nCheckpoint file tests complete.")
