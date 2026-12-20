# test/test_checkpoint.jl
# -----------------------
# Checkpoint/restart, step 1 (projectinstructions/FloodA5_Checkpoint_Design_2026-12.md
# §1, §4 C1): `_snapshot_state` gathers the state that carries from one step
# to the next, `_restore_state!` puts it back, and `run_simulation!` takes
# `resume` (go on from a restored state), `checkpoint` (a callback at the end
# of every step) and `clock`. No file yet: everything here is in memory.
#
#   C1  a run 0 → T taking a snapshot at the first step with t ≥ T/2 equals a
#       run without the callback; a fresh state restored from the snapshot and
#       run on to T equals the uninterrupted run bit for bit: the final
#       snapshots (every carried array, t, step, the accounting, the output
#       position, the raw statistics), the whole cell state, the accounting
#       of the timing log, and the output files (every frame and /statistics).
#       {standard recommended, SGS synthetic tables (legacy and positivity
#       limiter; --sgs-momentum advection, with wet centroids off the cell
#       centres), SWE} × {CPUThreads, KACPU Float64, KACPU Float32 (standard,
#       SGS since 0.21.0, SGS advection since 0.22.0, SWE)} × source order
#       {pre, post} (SWE: pre) on A5 level 16 and a 30×30
#       Cartesian grid: a sloping bed, a lake in its lowest quarter, a point
#       source, a rain point, open boundaries; most cells are dry, so the CPU
#       solvers are in active-edge list mode at the snapshot.
#   C2  SGS: the first Δt after a restore is the Δt the run would have taken —
#       it needs the restored face flow areas (`_workspace!` zero-fills them)
#       and the cell → edge index (`_cfl_dt_local` ignores the faces until
#       `ws.cptr` exists; a run builds it in its first step). Under
#       --sgs-momentum advection also the wet centroids of the last step's
#       start (its Δt reads them: `_sgs_mom_speed_k`; 0.22.0), on the CPU and
#       on KACPU (Float64, Float32: `_device_sync_ckpt!` brings them back);
#       with --sgs-mom-dt area also the faces' flow areas of the last step's
#       pass A0 (`face_Astar`, 0.23.0). C1 runs the advection state with the
#       three fixes of 0.23.0 on too (speedcap, dt area, residence limit).
#   C3  time-varying rain: a series (CPU, KACPU), a grid (CPU, KACPU, and SGS
#       on KACPU Float32: the device's copies of the layers are uploaded again
#       after a restart) and uniform rain; rain is a pure function of t (no
#       cursor to save).
#   C4  a start depth: the frame at t = 0 is not written again on resume, and
#       the initial volume stays in the accounting.
#
#   FLOODA5_NO_VIS=1 julia --project=. test/test_checkpoint.jl
#   (FLOODA5_CKPT_TESTS=C2,C4 runs only those)

ENV["FLOODMODEL_INCLUDE_ONLY"] = "1"
include(joinpath(@__DIR__, "..", "FloodModel.jl"))
ENV["FLOODMODEL_INCLUDE_ONLY"] = ""

using Test, Logging

_want(id) = (w = get(ENV, "FLOODA5_CKPT_TESTS", ""); isempty(w) || id in split(w, ","))
_quiet(f) = with_logger(f, SimpleLogger(stderr, Logging.Error))
const _R = A5Grid._EARTH_R
_deg(m) = rad2deg(m / _R)
const _AOI = """{"type":"Feature","properties":{},"geometry":{"type":"Polygon",
  "coordinates":[[[172.610,-43.515],[172.630,-43.515],[172.630,-43.500],[172.610,-43.500],[172.610,-43.515]]]}}"""
const _MESHES = [("A5", _quiet(() -> A5Grid.mesh_for_aoi(_AOI, 16))),
                 ("Cartesian", _quiet(() -> generate_cartesian_mesh_bounds(0.0, 0.0, 30.5 * _deg(25.0),
                                                                         30.5 * _deg(25.0), 25.0; lat_ref = 0.0)))]
const KACPU = KADevice(KernelAbstractions.CPU())
const KAF32 = KADevice(KernelAbstractions.CPU(); precision = Float32)
const DIR = mktempdir()

_xn(m) = (x = [c.center_lon for c in m.cells]; y = [c.center_lat for c in m.cells];
          ((x .- minimum(x)) ./ (maximum(x) - minimum(x)), (y .- minimum(y)) ./ (maximum(y) - minimum(y))))

# A sloping bed with a bump, a lake where the bed is below 0.5 m (x > 0.75),
# a point source upslope and a rain point. `dry`: no lake (start depth, C4).
function _state(mesh, method; dry = false, kw...)
    m = deepcopy(mesh); xm, ym = _xn(m)
    m.static_vars["elevation"] = 2.0 .* (1 .- xm) .+ 0.5 .* exp.(-((xm .- 0.4) .^ 2 .+ (ym .- 0.5) .^ 2) ./ 0.01)
    s = _quiet(() -> initialise_flow_model(m, method; manning_n = 0.03, kw...))
    fill!(s.ghost_cell_bc, ZeroGradient)
    if !dry
        s.volume .= max.(0.5 .- s.elevation, 0.0) .* s.cell_area
        s.water_depth .= s.volume ./ s.cell_area
    end
    k = argmin(abs.(xm .- 0.6) .+ abs.(ym .- 0.5))
    kr = argmin(abs.(xm .- 0.3) .+ abs.(ym .- 0.3))
    srcs = AbstractSource[InjectionPoint(k, s.cell_ids[k], 5.0, m.cells[k].center_lon, m.cells[k].center_lat),
                          RainPoint(kr, s.cell_ids[kr], 0.5, m.cells[kr].center_lon, m.cells[kr].center_lat,
                                    0.5 * 3.6e6 / s.cell_area[kr])]
    return m, s, srcs
end

# SGS: the standard state with synthetic prismatic tables (as test_backend.jl);
# `fA`: the faces' flow area per metre of depth (larger: the faces limit Δt)
function _sgs_state(mesh; fA = 10.0, kw...)
    m, s, srcs = _state(mesh, StandardFlow(); kw...)
    nb = 8; nsl = s.max_neighbours
    s.sgs_tables = [begin
        z = s.elevation[i]; A = s.cell_area[i]
        eb = collect(range(z, z + 2.0; length = nb))
        SGSTable(eb, A .* (eb .- z) .* (1 .+ 0.1 .* (eb .- z)), fill(A, nb), A, z, z + 2.0,
                 repeat(fA .* (eb .- z) .+ 0.5, 1, nsl), repeat(10.0 .+ 2.0 .* (eb .- z), 1, nsl))
    end for i in eachindex(s.cell_ids)]
    return m, s, srcs
end

# SGS with --sgs-momentum advection, its tables' wet centroids off the cell
# centres (m east/north, shrinking as the cell fills: a partly wet cell's water
# lies to one side), so that the time step's flow speed depends on them
function _sgs_adv_state(mesh; kw...)
    m, s, srcs = _sgs_state(mesh; kw...)
    for (i, t) in enumerate(s.sgs_tables)
        f = (t.z_max .- t.elev_bins) ./ (t.z_max - t.z_min)
        t.wet_cx .= (3.0 + sin(i)) .* f; t.wet_cy .= -2.0 .* cos(0.7i) .* f
    end
    s.sgs_mom = _sgs_mom_work(_swe_face_geometry(m.cells, s.edges), s, :advection)
    return m, s, srcs
end

# … with the fixes of 0.23.0 (--sgs-mom-inflow speedcap --sgs-mom-dt area
# --sgs-mom-residence 1): the time step also reads the flow areas `Astar`
function _sgs_fix_state(mesh; kw...)
    m, s, srcs = _sgs_adv_state(mesh; kw...)
    _sgs_mom_options!(s.sgs_mom; inflow = :speedcap, dt = :area, residence = 1.0)
    return m, s, srcs
end

# the configurations: (label, method, state builder, backends, source orders, courant, set-up)
_std_opts = scheme_options(:recommended, :standard)
_sgs_opts = scheme_options(:recommended, :sgs)
const _CONFIGS = [
    ("standard", StandardFlow(), mesh -> _state(mesh, StandardFlow(); _std_opts...),
     [CPUThreads(), KACPU, KAF32], (:pre, :post), 0.7, :std),
    ("sgs", SGSFlow(), mesh -> _sgs_state(mesh; _sgs_opts...),
     [CPUThreads(), KACPU, KAF32], (:pre, :post), 0.5, :none),
    ("sgs positivity", SGSFlow(), mesh -> _sgs_state(mesh; merge(_sgs_opts, (; limiter = :positivity))...),
     [CPUThreads(), KACPU, KAF32], (:pre, :post), 0.5, :none),
    # --sgs-momentum advection: its passes read the faces' flow areas of the
    # last step (`face_A`), its Δt the wet centroids of the last step's start
    # (`wcx`, `wcy`); on the devices since 0.22.0
    ("sgs advection", SGSFlow(), mesh -> _sgs_adv_state(mesh; _sgs_opts...),
     [CPUThreads(), KACPU, KAF32], (:pre, :post), 0.5, :none),
    # and with the fixes of 0.23.0: the time step reads `Astar` too
    ("sgs advection fixes", SGSFlow(), mesh -> _sgs_fix_state(mesh; _sgs_opts...),
     [CPUThreads(), KACPU, KAF32], (:post,), 0.5, :none),
    ("swe", SWEFlow(), mesh -> _state(mesh, SWEFlow()),
     [CPUThreads(), KACPU, KAF32], (:pre,), 0.7, :none)]

_blab(b) = b isa CPUThreads ? "CPU" : _precision(b) === Float32 ? "KA-F32" : "KA-F64"

# isequal over nested NamedTuples / arrays (NaN = NaN, −0.0 ≠ 0.0): the fields that differ
function _diff(a, b, path = "")
    if a isa NamedTuple && b isa NamedTuple
        keys(a) == keys(b) || return ["$path: fields $(keys(a)) vs $(keys(b))"]
        return reduce(vcat, (_diff(a[k], b[k], "$path.$k") for k in keys(a)); init = String[])
    end
    return isequal(a, b) ? String[] : [path]
end

# the cell and edge state as it stands after a run (host; diagnostics included)
_cells(s) = (volume = s.volume, water_depth = s.water_depth, velocity = s.velocity, vel_u = s.vel_u,
             vel_v = s.vel_v, qvec_u = s.qvec_u, qvec_v = s.qvec_v, flux = s.edges.flux,
             flux_Q = s.edges.flux_Q, vol_removed = s.vol_removed,
             ghost = [(g.flux_prev, g.is_Q_flux) for g in s.ghost_edges],
             clamp = s.swe === nothing ? nothing : s.swe.clamp_vol)
_acct(tl) = (n_steps = tl.n_steps, vol_added = tl.vol_added, vol_removed = tl.vol_removed,
             vol_domain = tl.vol_domain, mb_err = tl.mb_err, vol_applied = tl.vol_applied,
             vol_initial = tl.vol_initial)
# an output file's frames, statistics and the rows of /inputs/applied (the
# ledger carried in the snapshot: a restored run writes the same rows)
function _file(p)
    st = FO.read_statistics(p)
    return (t = FO.frame_times(p),
            vars = Dict(v => FO.read_var(p, v) for v in FO.frame_vars(p)),
            stats = st === nothing ? nothing : st[1],
            n_states = st === nothing ? nothing : (st[2]["n_states"], st[2]["t_last"]),
            applied = FO.read_inputs_applied(p))
end

_out(path, T; stats_interval = NaN) =                   # ten frames (not at the snapshot)
    SimOutput(path = path, interval = T / 9.6, enabled = true, stats_interval = stats_interval, flood_depth = 0.05)

function _run!(m, s, srcs, method, backend; T, order, courant, out = SimOutput(), checkpoint = nothing,
               resume = nothing, timing = TimingLog(), kw...)
    _quiet(() -> run_simulation!(s, m, T, 10.0, nothing, :none, out; method, courant, source_order = order,
                                 all_sources = srcs, backend, timing, checkpoint, resume, kw...))
    return timing
end

"""
Run A (0 → T, a snapshot at the first step with t ≥ T/2, its output file
copied there), run C (the same without the callback) and run B (a fresh state
restored from A's snapshot, on to T); test that they agree. Returns A's
snapshot and what the callback saw at it.
"""
function _round_trip(build, method, backend; T = 240.0, order = :pre, courant = 0.7, tag = "x",
                     stats_interval = NaN, run_kw = (;), probe = nothing)
    pA, pB, pC = (joinpath(DIR, "$(tag)_$k.h5") for k in ("A", "B", "C"))
    m, sA, srcs = build(); sC = deepcopy(sA); sB = deepcopy(sA)    # (B: fresh, restored below)
    mid = Ref{Any}(nothing); finA = Ref{Any}(nothing); finB = Ref{Any}(nothing); seen = Ref{Any}(nothing)
    walls = Float64[]
    cbA = (info, take) -> begin
        push!(walls, info.wall)
        if info.final
            finA[] = take()
        elseif mid[] === nothing && info.t >= T / 2
            mid[] = take()
            cp(pA, pB; force = true)                          # the output as it stands at the snapshot
            seen[] = probe === nothing ? nothing : probe(sA)
        end
    end
    tA = _run!(m, sA, srcs, method, backend; T, order, courant, out = _out(pA, T; stats_interval),
               checkpoint = cbA, clock = () -> 1.0 * length(walls), run_kw...)
    tC = _run!(m, sC, srcs, method, backend; T, order, courant, out = _out(pC, T; stats_interval), run_kw...)
    snap = mid[]
    @test snap !== nothing && finA[] !== nothing
    @test walls == 0.0:1.0:(length(walls) - 1)                # the injected clock, once per call
    # the callback changes nothing
    @test isempty(_diff(_cells(sA), _cells(sC)))
    @test _acct(tA) == _acct(tC)
    fA = _file(pA)
    @test isequal(fA, _file(pC))
    # the snapshot is a copy: the run went on without changing it
    @test snap.t < finA[].t && snap.step < finA[].step && snap.volume !== sA.volume
    # restore into a fresh state and go on to T
    outB = _out(pB, T; stats_interval)
    resume = _restore_state!(sB, outB, snap)
    @test resume == (t = snap.t, step = snap.step, vol_applied = snap.vol_applied)
    @test isempty(_diff(_snapshot_state(sB, nothing, merge(resume, (vol_initial = snap.vol_initial,
                                                                   flow_model = snap.flow_model)), outB),
                        merge(snap, (precision = Float64,))))
    tB = _run!(m, sB, srcs, method, backend; T, order, courant, out = outB, resume,
               checkpoint = (info, take) -> (info.final && (finB[] = take())), run_kw...)
    d = _diff(finA[], finB[])
    @test isempty(d) || (@info "differ: $d"; false)
    @test isempty(_diff(_cells(sA), _cells(sB)))
    @test _acct(tA) == _acct(tB)
    @test isequal(fA, _file(pB))
    @test length(fA.t) >= 8 && fA.n_states[1] >= length(fA.t)
    return snap, seen[]
end

_mode(s) = (n_act = s.ws.n_act, ready = s.ws.ready)

_want("C1") && @testset "C1 — continuation = the uninterrupted run ($lab, $name, $(_blab(be)), sources $order)" for (lab, mesh) in _MESHES,
        (name, method, build, backends, orders, courant, bpos) in _CONFIGS, be in backends, order in orders
    BOUNDARY_POSITIVITY[] = bpos === :std
    try
        tag = replace("c1_$(lab)_$(name)_$(_blab(be))_$order", " " => "_")
        # statistics at the frames, or every 7 s of simulated time (their own cadence)
        si = order === :pre ? NaN : 7.0
        # (SWE: shorter — its second-order steps on the A5 cells are the slow part)
        snap, seen = _round_trip(() -> build(mesh), method, be; order, courant, tag, stats_interval = si,
                                 T = method isa SWEFlow ? 120.0 : 240.0,
                                 probe = _mode)
        @test snap.flow_model === (method isa SGSFlow ? :sgs : method isa SWEFlow ? :swe : :standard)
        @test snap.precision === _precision(be)
        @test snap.vol_removed > 0.0                        # the open boundaries are in use
        @test snap.output.stats !== nothing && snap.output.frame_count >= 4
        @test any(snap.output.stats.pending)                # a frame weight still to come
        # the /inputs/applied ledger: volumes since the last frame and totals, in the snapshot
        li = snap.output.inputs
        @test li !== nothing && li.t_last == snap.output.last_write_t && sum(li.cum_sources) > 0.0
        @test length(li.sources) == length(li.keys) && li.input_last > 0.0
        if be isa CPUThreads && !(method isa SWEFlow)
            @test seen.n_act > 0                            # active-edge list mode at the snapshot
        end
        if method isa SGSFlow
            @test any(>(0.0), snap.face_A) && any(!=(0.0), snap.flux_Q)
            @test haskey(snap, :wet_cx) == startswith(name, "sgs advection")
            startswith(name, "sgs advection") && @test any(!=(0.0), snap.wet_cx) && any(!=(0.0), snap.wet_cy)
            @test haskey(snap, :face_Astar) == (name == "sgs advection fixes")
            name == "sgs advection fixes" && @test any(>(0.0), snap.face_Astar)
        elseif method isa StandardFlow
            @test any(!=(0.0), snap.flux)
        else
            @test any(!=(0.0), snap.qvec_u)
        end
    finally
        BOUNDARY_POSITIVITY[] = false
    end
end

_want("C2") && @testset "C2 — SGS: the first Δt after a restore ($lab)" for (lab, mesh) in _MESHES
    build = () -> _sgs_state(mesh; fA = 3000.0, _sgs_opts...)         # wide faces: they set Δt
    dtnext = s -> _cfl_dt(s, SGSFlow(); courant = 0.5)
    snap, dt_run = _round_trip(build, SGSFlow(), CPUThreads(); courant = 0.5, tag = "c2_$lab", probe = dtnext)
    _, s, _ = build()
    _restore_state!(s, nothing, snap)
    @test dtnext(s) == dt_run
    # the traps: without the face areas, or without the cell → edge index, Δt differs
    _, s1, _ = build(); _restore_state!(s1, nothing, snap); fill!(s1.ws.face_A, 0.0)
    _, s2, _ = build(); _restore_state!(s2, nothing, snap); s2.ws.cptr = Int[]
    @test dtnext(s1) != dt_run && dtnext(s2) != dt_run
    @test dtnext(s1) > dt_run                               # the faces limit Δt …
    @test dt_run < 10.0                                     # … below dt_max: the run's Δt
end

_want("C2") && @testset "C2 — SGS advection: the first Δt after a restore ($lab, $(_blab(be)))" for
        (lab, mesh) in _MESHES, be in (CPUThreads(), KACPU, KAF32)
    build = () -> _sgs_adv_state(mesh; _sgs_opts...)
    # the Δt the run takes next (on a device: from the device's arrays, as the run does)
    dtnext = s -> be isa CPUThreads ? _cfl_dt(s, SGSFlow(); courant = 0.5) :
                  _device_cfl(DeviceRun(deepcopy(s), SGSFlow(), be, AbstractSource[]), 0.5)
    snap, _ = _round_trip(build, SGSFlow(), be; courant = 0.5, tag = "c2adv_$(lab)_$(_blab(be))")
    _, s, _ = build(); _restore_state!(s, nothing, snap)
    @test s.ws.wcx == snap.wet_cx && s.ws.wcy == snap.wet_cy
    # the trap: without the wet centroids (a snapshot of 0.19.0–0.21.0) Δt differs
    _, s0, _ = build(); _restore_state!(s0, nothing, Base.structdiff(snap, NamedTuple{(:wet_cx, :wet_cy)}))
    @test all(iszero, s0.ws.wcx)
    @test dtnext(s0) != dtnext(s)
end

_want("C2") && @testset "C2 — SGS advection, --sgs-mom-dt area: the first Δt after a restore ($lab, $(_blab(be)))" for
        (lab, mesh) in _MESHES, be in (CPUThreads(), KACPU, KAF32)
    build = () -> _sgs_fix_state(mesh; _sgs_opts...)
    dtnext = s -> be isa CPUThreads ? _cfl_dt(s, SGSFlow(); courant = 0.5) :
                  _device_cfl(DeviceRun(deepcopy(s), SGSFlow(), be, AbstractSource[]), 0.5)
    snap, dt_run = _round_trip(build, SGSFlow(), be; courant = 0.5, tag = "c2fix_$(lab)_$(_blab(be))",
                               probe = dtnext)
    _, s, _ = build(); _restore_state!(s, nothing, snap)
    @test s.sgs_mom.Astar == snap.face_Astar
    @test dtnext(s) == dt_run
    # the trap: the flow areas of the restored state's own A0 (zeros: never run) give another Δt
    _, s0, _ = build(); _restore_state!(s0, nothing, snap); fill!(s0.sgs_mom.Astar, 0.0)
    @test dtnext(s0) != dt_run
    # a snapshot without them is refused (a run without --sgs-mom-dt area)
    _, s1, _ = build()
    @test_throws ArgumentError _restore_state!(s1, nothing, Base.structdiff(snap, NamedTuple{(:face_Astar,)}))
end

# --- C3: time-varying rain ----------------------------------------------------

# an in-memory rain grid (boundaryinputs/rainfall_grid.jl's source interface):
# 12 × 12 lon/lat pixels over the mesh, three layers, rates varying in space
struct _MemRain <: AbstractRainGridSource
    gt     :: Vector{Float64}
    starts :: Vector{Float64}
    rates  :: Vector{Matrix{Float64}}
end
function _MemRain(mesh)
    lon = [p[1] for c in mesh.cells for p in c.boundary]; lat = [p[2] for c in mesh.cells for p in c.boundary]
    x0, x1 = extrema(lon); y0, y1 = extrema(lat); pad = 0.05
    dx = (x1 - x0) * (1 + 2pad) / 12; dy = (y1 - y0) * (1 + 2pad) / 12
    gt = [x0 - pad * (x1 - x0), dx, 0.0, y1 + pad * (y1 - y0), 0.0, -dy]
    r(k) = [(20.0 + 10.0 * k * sin(i + 2j)^2) / 3.6e6 for i in 1:12, j in 1:12]
    return _MemRain(gt, [0.0, 70.0, 150.0], [r(1), r(2), r(3)])
end
const _WGS84 = ArchGDAL.toWKT(ArchGDAL.importEPSG(4326))
rain_grid_geometry(s::_MemRain) = (; gt = s.gt, nx = 12, ny = 12, proj = _WGS84)
rain_grid_starts(s::_MemRain) = s.starts
rain_grid_quantity(s::_MemRain) = :rate
rain_grid_rates(s::_MemRain, k::Int) = copy(s.rates[k])

const _SERIES = RainfallSeries([0.0, 60.0, 130.0, 200.0], [10.0, 60.0, 5.0, 30.0] ./ 3.6e6)

_want("C3") && @testset "C3 — time-varying rain ($lab, $rname, $(_blab(be)), sources $order)" for (lab, mesh) in _MESHES[2:2],
        rname in ("series", "grid", "uniform"), be in (CPUThreads(), KACPU), order in (:pre, :post)
    BOUNDARY_POSITIVITY[] = true
    try
        build = () -> _state(mesh, StandardFlow(); _std_opts...)
        m, s, _ = build()
        rain = rname == "series" ? (rainfall = _SERIES,) :
               rname == "grid" ? (rainfall = _quiet(() -> RainfallGrid(_MemRain(m), m, s.cell_area; interp = :linear)),) :
               (rainfall_rate = 30e-3 / 3600,)
        snap, _ = _round_trip(build, StandardFlow(), be; order, tag = "c3_$(rname)_$(_blab(be))_$order",
                              run_kw = rain)
        @test snap.vol_applied > 0.0
    finally
        BOUNDARY_POSITIVITY[] = false
    end
end

_want("C3") && @testset "C3 — time-varying rain, SGS and SWE ($lab)" for (lab, mesh) in _MESHES[2:2]
    _round_trip(() -> _sgs_state(mesh; _sgs_opts...), SGSFlow(), CPUThreads(); order = :post, courant = 0.5,
                tag = "c3_sgs", run_kw = (rainfall = _SERIES,))
    # SGS in Float32 on a device (0.21.0): its gridded rain stays Float64
    let (m, s, _) = _sgs_state(mesh; _sgs_opts...)
        grid = _quiet(() -> RainfallGrid(_MemRain(m), m, s.cell_area; interp = :linear))
        _round_trip(() -> _sgs_state(mesh; _sgs_opts...), SGSFlow(), KAF32; order = :post, courant = 0.5,
                    tag = "c3_sgs_f32", run_kw = (rainfall = grid,))
    end
    _round_trip(() -> _state(mesh, SWEFlow()), SWEFlow(), CPUThreads(); tag = "c3_swe",
                run_kw = (rainfall = _SERIES,))
end

# --- C4: start depth --------------------------------------------------------------

_want("C4") && @testset "C4 — start depth ($lab, $name, $(_blab(be)))" for (lab, mesh) in _MESHES[2:2],
        (name, method) in (("standard", StandardFlow()), ("sgs", SGSFlow())), be in (CPUThreads(), KACPU)
    # the lake as a start depth: volumes through the step's helper, as apply_start_depth! does
    function build()
        m, s, srcs = method isa SGSFlow ? _sgs_state(mesh; dry = true, _sgs_opts...) :
                     _state(mesh, StandardFlow(); dry = true, _std_opts...)
        V = max.(0.5 .- s.elevation, 0.0) .* s.cell_area
        method isa SGSFlow ? _apply_dV_sgs!(s, V) : _apply_dV_standard!(s, V)
        return m, s, srcs
    end
    _, s0, _ = build(); v0 = sum(s0.volume)
    @test v0 > 0.0
    snap, _ = _round_trip(build, method, be; order = :post, courant = method isa SGSFlow ? 0.5 : 0.7,
                          tag = "c4_$(name)_$(_blab(be))", run_kw = (vol_initial = v0, initial_frame = true))
    @test snap.vol_initial == v0
    f = _file(joinpath(DIR, "c4_$(name)_$(_blab(be))_B.h5"))
    @test f.t[1] == 0.0 && count(==(0.0), f.t) == 1        # the t = 0 frame once
end

println("\nCheckpoint tests complete.")
