# test/test_divergence_guard.jl
# ---------------------------
# The divergence guard (audit WP B, agent-hub #37).
#
#   G0  healthy runs through run_simulation! — every flow model, CPU threads and
#       the device path on the CPU (Float64, Float32), sources mid and pre: one
#       RUNPRINT line each (a hash of the end state). The guard must not move
#       them: compare the lines with those of the code before a change, at
#       -t 1 and -t 4 (as test/check_determinism.jl's FINGERPRINT lines).
#   G1  a volume that is not finite stops the run (was: a ⚠ on the progress
#       lines, and frames of NaN to the end): `_all_finite`; every flow model
#       on every backend, the error naming the step, the time and the first
#       such cell; in the middle of a run; and from the command line — the
#       state is the output's last frame (kept out of the statistics), the
#       summary says so, `<stem>_stop.ckpt.h5` holds it and --restart refuses it
#   G2  --dt-min: a step chosen below it stops the run before the step (equal
#       to it does not; the last step, shortened to the end, is exempt); from
#       the command line, --restart from the stop's checkpoint with --dt-min 0
#       ends bit for bit where the run without --dt-min ends
#   G3  --swe-max-substeps: `_swe_advance!` throws `SWESubstepLimit` at the cap
#       (host and device; a cap equal to the count changes nothing); from the
#       command line, a step that needs more stops the run, not restartable
#
#   FLOODA5_NO_VIS=1 julia --project=. test/test_divergence_guard.jl

ENV["FLOODMODEL_INCLUDE_ONLY"] = "1"
include(joinpath(@__DIR__, "..", "FloodModel.jl"))
ENV["FLOODMODEL_INCLUDE_ONLY"] = ""

using Test, Logging, HDF5

_quiet(f) = with_logger(f, SimpleLogger(stderr, Logging.Error))
_mute(f) = with_logger(f, NullLogger())
# the error a run ends with (nothing: it ran to its end)
_caught(f) = try
    _mute(() -> redirect_stdout(f, devnull)); nothing
catch e
    e
end
const _R = A5Grid._EARTH_R
_deg(m) = rad2deg(m / _R)
const _AOI = """{"type":"Feature","properties":{},"geometry":{"type":"Polygon",
  "coordinates":[[[172.610,-43.515],[172.630,-43.515],[172.630,-43.500],[172.610,-43.500],[172.610,-43.515]]]}}"""
const _MESHES = [("A5", _quiet(() -> A5Grid.mesh_for_aoi(_AOI, 16))),
                 ("Cartesian", _quiet(() -> generate_cartesian_mesh_bounds(0.0, 0.0, 30.5 * _deg(25.0),
                                                                         30.5 * _deg(25.0), 25.0; lat_ref = 0.0)))]
_xn(m) = (x = [c.center_lon for c in m.cells]; y = [c.center_lat for c in m.cells];
          ((x .- minimum(x)) ./ (maximum(x) - minimum(x)), (y .- minimum(y)) ./ (maximum(y) - minimum(y))))

# a sloping bed with a bump, water in the lower half, a point source upslope
# (the fixture of test_backend.jl)
function _state(mesh, method; kw...)
    m = deepcopy(mesh); xm, ym = _xn(m)
    m.static_vars["elevation"] = 2.0 .* (1 .- xm) .+ 0.5 .* exp.(-((xm .- 0.4) .^ 2 .+ (ym .- 0.5) .^ 2) ./ 0.01)
    s = _quiet(() -> initialise_flow_model(m, method; manning_n = 0.03, kw...))
    fill!(s.ghost_cell_bc, ZeroGradient)
    s.volume .= max.(1.0 .- s.elevation, 0.0) .* s.cell_area
    s.water_depth .= s.volume ./ s.cell_area
    k = argmin(abs.(xm .- 0.8) .+ abs.(ym .- 0.5))
    src = InjectionPoint(k, s.cell_ids[k], 5.0, m.cells[k].center_lon, m.cells[k].center_lat)
    return m, s, src
end

# SGS: the standard state with synthetic prismatic tables
function _sgs_state(mesh; kw...)
    m, s, src = _state(mesh, StandardFlow(); kw...)
    nb = 8; nsl = s.max_neighbours
    s.sgs_tables = [begin
        z = s.elevation[i]; A = s.cell_area[i]
        eb = collect(range(z, z + 2.0; length = nb))
        SGSTable(eb, A .* (eb .- z) .* (1 .+ 0.1 .* (eb .- z)), fill(A, nb), A, z, z + 2.0,
                 repeat(10.0 .* (eb .- z) .+ 0.5, 1, nsl), repeat(10.0 .+ 2.0 .* (eb .- z), 1, nsl))
    end for i in eachindex(s.cell_ids)]
    return m, s, src
end

const MODELS = (("standard", StandardFlow()), ("sgs", SGSFlow()), ("swe", SWEFlow()))
_model_state(ml, mesh, method) =
    ml == "sgs" ? _sgs_state(mesh; scheme_options(:recommended, :sgs)...) :
    ml == "standard" ? _state(mesh, method; scheme_options(:recommended, :standard)...) : _state(mesh, method)

function _run!(m, s, src, method, backend; T = 300.0, source_order = :mid, out = SimOutput(), kw...)
    run_simulation!(s, m, T, 10.0, nothing, :none, out; method = method, rainfall_rate = 20e-3 / 3600,
                    all_sources = AbstractSource[src], backend = backend, source_order, kw...)
    return s
end

_print(s) = string(hash((s.volume, s.water_depth, s.qvec_u, s.qvec_v, s.edges.flux, s.edges.flux_Q,
                         s.vol_removed, [g.flux_prev for g in s.ghost_edges])); base = 16)

const KA64 = KADevice(KernelAbstractions.CPU())
const KA32 = KADevice(KernelAbstractions.CPU(); precision = Float32)
const BACKENDS = (("cpu", CPUThreads()), ("ka64", KA64), ("ka32", KA32))

const PRINTS = Dict{NTuple{4,String},String}()
@testset "G0 — healthy runs: fingerprints ($lab, sources $order, $bl)" for (lab, mesh) in _MESHES,
        order in (:mid, :pre), (bl, be) in BACKENDS
    for (ml, method) in MODELS
        m, s, src = _model_state(ml, mesh, method)
        _quiet(() -> _run!(m, s, src, method, be; source_order = order))
        println("RUNPRINT $lab $ml $order $bl $(_print(s))")
        PRINTS[(lab, ml, string(order), bl)] = _print(s)
        @test all(isfinite, s.volume)
        bl == "ka64" && @test PRINTS[(lab, ml, string(order), "cpu")] == PRINTS[(lab, ml, string(order), bl)]
    end
end
println("threads = $(Threads.nthreads())")

# ── G1: a volume that is not finite ─────────────────────────────────────────

@testset "G1 — _all_finite" begin
    for T in (Float64, Float32), n in (0, 1, 7, 64, 1000)
        v = T.(collect(1:n) ./ 3)
        @test _all_finite(v) && _all_finite(view(v, 1:n))            # (a view: the generic reduction)
        for bad in (T(NaN), T(Inf), T(-Inf)), k in unique(filter(<=(n), (1, 2, n ÷ 2, n - 1, n)))
            k >= 1 || continue
            w = copy(v); w[k] = bad
            @test !_all_finite(w) && !_all_finite(view(w, 1:n))
        end
    end
    @test _all_finite([floatmax(Float64), floatmax(Float64), -floatmax(Float64)])   # their sum overflows: still finite
    @test !_all_finite([Inf, -Inf]) && _all_finite([0.0, -0.0, 5e-324])
end

@testset "G1 — a non-finite volume stops the run ($ml, $bl)" for (ml, method) in MODELS, (bl, be) in BACKENDS
    m, s, src = _model_state(ml, _MESHES[2][2], method)
    bad = argmax(s.volume)                                   # a wet cell, away from the source
    s.volume[bad] = NaN
    e = _caught(() -> _run!(m, s, src, method, be))
    @test e isa DivergenceError
    @test e.reason === :nonfinite && e.step == 1 && 0.0 < e.t <= 10.0 && e.dt == e.t
    # the host state is the device's; the first bad cell and their number are named
    @test isnan(s.volume[bad])
    @test e.cell == findfirst(!isfinite, s.volume) && e.cell_id == s.cell_ids[e.cell]
    @test e.n_bad == count(!isfinite, s.volume) >= 1
    msg = sprint(showerror, e)
    @test occursin("DivergenceError", msg) && occursin("after step 1 ", msg) && occursin("t = $(e.t) s", msg) &&
          occursin("cell $(e.cell) (id $(e.cell_id)", msg)
    @test !e.frame && e.checkpoint == ""                     # (no output, no checkpoint path)
    @test occursin("No output file", msg) && occursin("No checkpoint was written", msg)
end

# a callback at the end of every step (the checkpoint hook) that breaks one cell at step `at`
struct _Poison
    state :: FlowState
    cell  :: Int
    at    :: Int
end
(p::_Poison)(info, take) = (info.step == p.at && !info.final && (p.state.volume[p.cell] = NaN); nothing)

const DIR = mktempdir()

@testset "G1 — in the middle of a run: the frame, the statistics, the checkpoint ($ml)" for (ml, method) in MODELS
    m, s, src = _model_state(ml, _MESHES[2][2], method)
    out = joinpath(DIR, "mid_$ml.h5"); ck = joinpath(DIR, "mid_$(ml)_stop.ckpt.h5")
    o = SimOutput(path = out, interval = 20.0, enabled = true)
    bad = argmax(s.volume)
    e = _caught(() -> _run!(m, s, src, method, CPUThreads(); checkpoint = _Poison(s, bad, 30),
                            stop_checkpoint = _StopCheckpoint(ck, Returns(_CheckpointPlan())), out = o))
    @test e isa DivergenceError && e.reason === :nonfinite && e.step == 31 && e.t > e.dt > 0.0
    @test e.cell == findfirst(!isfinite, s.volume) && e.n_bad >= 1
    # the output: its last frame is the state the run stopped at …
    ts = FO.frame_times(out)
    @test e.frame && ts[end] == e.t && length(ts) == o.frame_count >= 3 && all(<(e.t), ts[1:end-1])
    V = FO.read_var(out, "volume")
    @test all(isfinite, V[:, 1:end-1]) && count(!isfinite, V[:, end]) == e.n_bad
    # … which the statistics leave out (the frames before it are all in)
    st, at = h5open(FO.read_statistics, out)
    @test at["n_states"] == length(ts) - 1 && at["t_last"] == ts[end-1] && all(isfinite, st["max_water_depth"])
    # the checkpoint: kind stop, the state as it is (the output's position before the stop's frame)
    @test e.checkpoint == ck && isfile(ck)
    i = FO.checkpoint_info(ck)
    @test i["kind"] == "stop" && i["stop_reason"] == "nonfinite" && i["t"] == e.t && i["step"] == 31
    @test i["stop_cell"] == e.cell && i["stop_cell_id"] == e.cell_id && i["stop_n_cells"] == e.n_bad
    snap = FO.read_checkpoint(ck)
    @test isequal(snap.volume, s.volume) && snap.output.frame_count == length(ts) - 1
    @test occursin(ck, e.msg) && occursin("cannot be restarted", e.msg) && occursin(out, e.msg)
end

# ── from the command line: a 40 × 40 grid of 10 m cells, closed, an inflow in the middle ──
const AOI = joinpath(DIR, "aoi.geojson")
write(AOI, """{"type":"FeatureCollection","features":[{"type":"Feature","properties":{},
  "geometry":{"type":"Polygon","coordinates":[[[0.0,0.0],[0.0036,0.0],[0.0036,0.0036],[0.0,0.0036],[0.0,0.0]]]}}]}""")
const MESH = joinpath(DIR, "m.parquet")
_main(args) = _mute(() -> redirect_stdout(() -> main(copy(args)), devnull))
_main(["--meshgen-cartesian", AOI, "--dx", "10", "--meshout", MESH, "--mesh-only"])
# 2 m³/s for 100 s, then a discharge no step can hold (5 s of it overflow a Float64)
const HYD_BAD = joinpath(DIR, "q_bad.csv")
write(HYD_BAD, "t_s,Q_m3s\n0,2\n100,2\n100.001,1e308\n1000000,1e308\n")
const CLI = ["--meshload", MESH, "--closed-boundaries", "--manning-n", "0.03", "--sim-duration", "600",
             "--output-interval", "20", "--dt-max", "5"]
const BAD = [CLI; ["--inflow-point", "0.0018,0.0018,$HYD_BAD", "--dt-source", "off"]]

@testset "G1 — command line ($backend)" for backend in ("cpu", "ka-cpu")
    out = joinpath(DIR, "g1_$backend.h5"); ck = joinpath(DIR, "g1_$(backend)_stop.ckpt.h5")
    e = _caught(() -> main([BAD; ["--flow-model", "standard", "--backend", backend, "--output", out]]))
    @test e isa DivergenceError && e.reason === :nonfinite
    @test 100.0 < e.t <= 110.0 && e.n_bad >= 1 && e.cell >= 1
    ts = FO.frame_times(out)
    @test e.frame && ts[end] == e.t && ts[end-1] <= 100.0
    ri = FO.run_info(out); s = ri["summary"]
    @test s["completed"] == false && s["stopped"] == "nonfinite" && s["stop_step"] == e.step &&
          s["stop_t"] == e.t && s["stop_cell_id"] == e.cell_id && s["stop_checkpoint"] == ck &&
          s["n_frames"] == length(ts) && s["stop_frame"] == true
    # the cell named, as the output numbers it: its volume in the last frame is not finite
    V = FO.read_var(out, "volume")
    @test !isfinite(V[s["stop_cell"], end]) && all(isfinite, V[:, 1:end-1])
    # the checkpoint: this run's record, its mesh; a restart from it is refused
    @test e.checkpoint == ck
    i = FO.checkpoint_info(ck)
    @test i["kind"] == "stop" && i["stop_reason"] == "nonfinite" && i["step"] == e.step && i["t"] == e.t
    @test i["mesh_ref"]["kind"] == "parquet" && i["run"]["argv"] == ri["argv"]
    @test i["output"]["parent_output"] == abspath(out)
    @test !isfinite(FO.read_checkpoint(ck).volume[e.cell])
    r = _caught(() -> main(["--restart", ck, "--output", joinpath(DIR, "g1_$(backend)_r.h5")]))
    @test r isa ArgumentError && occursin("cannot be continued", r.msg)
end

@testset "G1 — the two backends stop at the same step; the run's own checkpoints" begin
    a = FO.run_info(joinpath(DIR, "g1_cpu.h5"))["summary"]; b = FO.run_info(joinpath(DIR, "g1_ka-cpu.h5"))["summary"]
    @test a["stop_step"] == b["stop_step"] && a["stop_t"] == b["stop_t"] && a["stop_cell"] == b["stop_cell"]
    # with --checkpoint-at, the stop's checkpoint goes through the run's plan: listed in the summary
    out = joinpath(DIR, "g1_plan.h5")
    e = _caught(() -> main([BAD; ["--output", out, "--checkpoint-at", "60,300"]]))
    @test e isa DivergenceError && e.checkpoint == joinpath(DIR, "g1_plan_stop.ckpt.h5")
    s = FO.run_info(out)["summary"]
    cks = FO.JSON3.read(s["checkpoints"])
    @test [c["kind"] for c in cks] == ["at", "stop"] && s["checkpoint_writes"] == 2
    @test FO.checkpoint_info(e.checkpoint)["run_uuid"] == FO.checkpoint_info(joinpath(DIR, "g1_plan_t000060s.ckpt.h5"))["run_uuid"]
    # no output and no checkpoint path: the error alone
    e = _caught(() -> main(BAD))
    @test e isa DivergenceError && !e.frame && e.checkpoint == "" && e.step == a["stop_step"]
    # where the checkpoint goes
    @test _ckpt_stop_path(; checkpoint_path = nothing, output_path = nothing) === nothing
    @test _ckpt_stop_path(; checkpoint_path = nothing, output_path = joinpath(DIR, "a.h5")) ==
          joinpath(DIR, "a_stop.ckpt.h5")
    @test _ckpt_stop_path(; checkpoint_path = joinpath(DIR, "c", "k.ckpt.h5"), output_path = joinpath(DIR, "a.h5")) ==
          joinpath(DIR, "c", "k_stop.ckpt.h5")
    @test _ckpt_stop_path(; checkpoint_path = nothing, output_path = joinpath(DIR, "a.h5"),
                          taken = [joinpath(DIR, "a_stop.ckpt.h5")]) === nothing
end

# ── G2: --dt-min ────────────────────────────────────────────────────────────

# the times at the end of the steps (the checkpoint hook, every step)
struct _Times
    t :: Vector{Float64}
end
(r::_Times)(info, take) = (info.final || push!(r.t, info.t); nothing)

@testset "G2 — --dt-min stops before the step ($ml, $bl)" for (ml, method) in MODELS,
        (bl, be) in (("cpu", CPUThreads()), ("ka64", KA64))
    mesh = _MESHES[2][2]
    m, s, src = _model_state(ml, mesh, method)
    rec = _Times(Float64[])
    _quiet(() -> _run!(m, s, src, method, be; checkpoint = rec))
    ref = _print(s)
    # (the steps' lengths from the times: to round-off, hence the margins of 1e-9 below)
    dts = diff([0.0; rec.t])
    n = length(dts)
    @test n > 10 && rec.t[end] == 300.0
    lo = minimum(dts[1:n-1])
    # a limit just under the smallest step stops nothing: the run is the run without it
    m, s, src = _model_state(ml, mesh, method)
    @test _caught(() -> _run!(m, s, src, method, be; dt_min = lo * (1 - 1e-9))) === nothing
    @test _print(s) == ref
    # just above it: the run stops before the first step shorter than that, with the state before it
    m, s, src = _model_state(ml, mesh, method)
    k = findfirst(<(lo * (1 + 1e-9)), dts)
    e = _caught(() -> _run!(m, s, src, method, be; dt_min = lo * (1 + 1e-9)))
    @test e isa DivergenceError && e.reason === :dt_min
    @test e.step == k - 1 && e.t == (k == 1 ? 0.0 : rec.t[k-1]) && isapprox(e.dt, dts[k]; rtol = 1e-9) &&
          e.cell == 0
    @test occursin("below --dt-min", e.msg) && occursin("step after step $(k - 1) ", e.msg)
    @test all(isfinite, s.volume)
    # the last step, shortened to end the run, is exempt
    j = max(2, n ÷ 2)
    m, s, src = _model_state(ml, mesh, method)
    @test _caught(() -> _run!(m, s, src, method, be; T = rec.t[j] + 1e-3,
                              dt_min = minimum(dts[1:j]) * (1 - 1e-9))) === nothing
    # the limits are checked
    m, s, src = _model_state(ml, mesh, method)
    @test _caught(() -> _run!(m, s, src, method, be; dt_min = -1.0)) isa ArgumentError
    @test _caught(() -> _run!(m, s, src, method, be; dt_min = 11.0)) isa ArgumentError    # (dt_max 10 s)
end

# 0.5 → 40 m³/s over 600 s into the closed box: 0.76 m on average by then,
# where the CFL step of its 10 m cells is about 2.6 s (it starts at --dt-max, 5 s)
const HYD_OK = joinpath(DIR, "q_ok.csv")
write(HYD_OK, "t_s,Q_m3s\n0,0.5\n600,40\n1000000,40\n")
const OK = [CLI; ["--inflow-point", "0.0018,0.0018,$HYD_OK"]]

@testset "G2 — command line: the stop, then --restart with --dt-min 0 ($backend)" for backend in ("cpu", "ka-cpu")
    full = joinpath(DIR, "g2_full_$backend.h5")
    @test _caught(() -> main([OK; ["--backend", backend, "--output", full]])) === nothing
    @test FO.run_info(full)["options"]["dt_min"] == 0.0
    out = joinpath(DIR, "g2_$backend.h5"); ck = joinpath(DIR, "g2_$(backend)_stop.ckpt.h5")
    e = _caught(() -> main([OK; ["--backend", backend, "--output", out, "--dt-min", "4.99"]]))
    @test e isa DivergenceError && e.reason === :dt_min && e.dt < 4.99 && 0.0 < e.t < 600.0
    ri = FO.run_info(out); s = ri["summary"]
    @test s["completed"] == false && s["stopped"] == "dt_min" && s["stop_t"] == e.t && s["stop_checkpoint"] == ck
    @test ri["options"]["dt_min"] == 4.99
    # the frames up to the stop are the full run's, bit for bit
    ts = FO.frame_times(out); tf = FO.frame_times(full)
    nf = count(<(e.t), ts)
    @test ts[1:nf] == tf[1:nf] && FO.read_var(out, "volume")[:, 1:nf] == FO.read_var(full, "volume")[:, 1:nf]
    @test ts[end] == e.t                     # (the stop's frame; at a frame time it is that frame)
    i = FO.checkpoint_info(ck)
    @test i["kind"] == "stop" && i["stop_reason"] == "dt_min" && i["t"] == e.t && i["step"] == e.step
    @test occursin("--restart continues from it", e.msg)
    # continued with no limit, the run ends where the run without --dt-min ends
    rout = joinpath(DIR, "g2_$(backend)_r.h5")
    @test _caught(() -> main(["--restart", ck, "--dt-min", "0", "--output", rout])) === nothing
    @test FO.frame_times(rout)[end] == tf[end] == 600.0
    @test FO.read_var(rout, "volume")[:, end] == FO.read_var(full, "volume")[:, end]
    @test FO.read_var(rout, "water_depth")[:, end] == FO.read_var(full, "water_depth")[:, end]
    # and with the limit it stops again at once
    r = _caught(() -> main(["--restart", ck, "--output", joinpath(DIR, "g2_$(backend)_r2.h5")]))
    @test r isa DivergenceError && r.reason === :dt_min && r.t == e.t && r.step == e.step
end

@testset "G2 — command-line limits" begin
    @test _caught(() -> main([OK; ["--dt-min", "-1"]])) isa ArgumentError
    @test _caught(() -> main([OK; ["--dt-min", "6"]])) isa ArgumentError        # above --dt-max 5
    @test _caught(() -> main([OK; ["--flow-model", "swe", "--swe-max-substeps", "0"]])) isa ArgumentError
end

# ── G3: --swe-max-substeps ──────────────────────────────────────────────────

# a dam break onto a dry bed in a closed box (test_audit_ef.jl E4), stepped at
# eight times its CFL step: about eight sub-steps
function _dam()
    m = deepcopy(_MESHES[2][2]); m.static_vars["elevation"] = zeros(length(m.cells))
    s = _quiet(() -> initialise_flow_model(m, SWEFlow(); manning_n = 0.03))
    fill!(s.ghost_cell_bc, Closed)
    x = s.cell_lons .- minimum(s.cell_lons)
    s.volume .= [xi < 0.5 * maximum(x) ? 2.0 : 0.0 for xi in x] .* s.cell_area
    s.water_depth .= s.volume ./ s.cell_area
    return s
end
_swe_print(s) = (copy(s.volume), copy(s.water_depth), copy(s.qvec_u), copy(s.qvec_v), s.vol_removed)

@testset "G3 — the sub-step cap ($bl)" for (bl, be) in (("cpu", nothing), ("ka64", KA64))
    function go(cap)
        s = _dam(); dt = 8.0 * _cfl_dt(s, SWEFlow(); courant = 0.7)
        if be === nothing
            r = try step_swe!(s, dt; courant = 0.7, max_substeps = cap) catch e; e end
        else
            dev = DeviceRun(s, SWEFlow(), be, AbstractSource[])
            r = try _device_step!(dev, dt, 0.7; max_substeps = cap) catch e; e end
            _device_sync!(dev, s)
        end
        return r, s, dt
    end
    nsub, s0, dt = go(typemax(Int))
    @test nsub isa Int && nsub >= 4
    # a cap equal to the count: nothing changes
    r, s, _ = go(nsub)
    @test r == nsub && _swe_print(s) == _swe_print(s0)
    # below it: stopped part-way, the depth synced
    r, s, _ = go(2)
    @test r isa SWESubstepLimit && r.nsub == 2 && r.dt == dt && 0.0 < r.done < dt && 0.0 < r.h <= r.done
    @test occursin("2 sub-steps", sprint(showerror, r))
    @test s.volume != s0.volume && all(isfinite, s.volume) && s.vol_removed == 0.0
    w = s.cell_area .> 0
    @test s.water_depth[w] ≈ s.volume[w] ./ s.cell_area[w]
end

# 2 m³/s, then 5000 m³/s at 100 s, added before the step (--source-order pre):
# the cell holds metres of water its step was not sized for, and sub-steps
const HYD_JUMP = joinpath(DIR, "q_jump.csv")
write(HYD_JUMP, "t_s,Q_m3s\n0,2\n100,2\n100.001,5000\n1000000,5000\n")
const JUMP = [CLI; ["--flow-model", "swe", "--inflow-point", "0.0018,0.0018,$HYD_JUMP", "--dt-source", "off",
                    "--source-order", "pre"]]

@testset "G3 — command line ($backend)" for backend in ("cpu", "ka-cpu")
    out = joinpath(DIR, "g3_$backend.h5"); ck = joinpath(DIR, "g3_$(backend)_stop.ckpt.h5")
    e = _caught(() -> main([JUMP; ["--backend", backend, "--output", out, "--swe-max-substeps", "3"]]))
    @test e isa DivergenceError && e.reason === :swe_substeps && e.t > 100.0
    @test occursin("reached --swe-max-substeps 3", e.msg) && occursin("part-way through the step", e.msg)
    ri = FO.run_info(out); s = ri["summary"]
    @test s["completed"] == false && s["stopped"] == "swe_substeps" && s["stop_t"] == e.t
    @test ri["options"]["swe_max_substeps"] == 3
    @test e.frame && FO.frame_times(out)[end] == e.t && all(isfinite, FO.read_var(out, "volume")[:, end])
    i = FO.checkpoint_info(ck)
    @test i["kind"] == "stop" && i["stop_reason"] == "swe_substeps" && i["t"] == e.t
    r = _caught(() -> main(["--restart", ck, "--output", joinpath(DIR, "g3_$(backend)_r.h5")]))
    @test r isa ArgumentError && occursin("cannot be continued", r.msg)
end

@testset "G3 — the default cap is far from a healthy run's count" begin
    # the same run with the default cap goes to its end (the log reports its largest count)
    out = joinpath(DIR, "g3_default.h5")
    short = map(a -> a == "600" ? "120" : a, JUMP)            # (--sim-duration 120)
    @test "120" in short
    @test _caught(() -> main([short; ["--output", out]])) === nothing
    @test FO.run_info(out)["options"]["swe_max_substeps"] == SWE_MAX_SUBSTEPS_DEFAULT
    @test FO.run_info(out)["summary"]["completed"] == true
end
