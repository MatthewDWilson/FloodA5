# test/test_checkpoint_cli.jl
# ---------------------------
# Checkpoint/restart, step 3 (projectinstructions/FloodA5_Checkpoint_Design_2026-12.md
# §2.3, §2.4, §3.1, §4 C3; docs/USER_GUIDE.md §4.6a): the flags that write
# checkpoints — --checkpoint-every (wall clock), --checkpoint-at (simulation
# times), --checkpoint-path — on a 13 × 13 Cartesian grid (25 m) with rain.
#
#   K1  parsing: durations, time lists, file-name tags, paths
#   K2  --checkpoint-at: a file per time, named from the requested time,
#       written at the end of the first step with t ≥ Tₖ; --checkpoint-every:
#       the end-of-run write (kind = end) is taken before the final frame;
#       the output records the checkpoints (/run options, run_uuid, /summary)
#   K3  a run with checkpoints is bit-identical to one without (frames,
#       statistics, summary); --rerun of it reproduces it and writes none
#   K4  wall-clock trigger with an injected clock: the interval runs from the
#       end of the previous write; one file, overwritten, sequence counting
#   K5  a checkpoint read back, `_restore_state!`, and on to the end equals
#       the uninterrupted run
#   K6  refusals before any work: path = output, no output and no path,
#       --checkpoint-path alone, a generated mesh not saved, bad durations;
#       a failed write warns and the run carries on
#
#   FLOODA5_NO_VIS=1 julia --project=. test/test_checkpoint_cli.jl

ENV["FLOODA5_NO_VIS"] = "1"
include(joinpath(@__DIR__, "..", "FloodModel.jl"))
using Test, HDF5, Logging

const DIR = mktempdir()
const AOI = joinpath(DIR, "aoi.geojson")
write(AOI, """{"type":"FeatureCollection","features":[{"type":"Feature","properties":{},
  "geometry":{"type":"Polygon","coordinates":[[[0.0,0.0],[0.0027,0.0],[0.0027,0.0027],[0.0,0.0027],[0.0,0.0]]]}}]}""")
const MESH = joinpath(DIR, "m.parquet")

_quiet(f) = with_logger(f, NullLogger())
_silent(f) = _quiet(() -> redirect_stdout(f, devnull))
_run(args) = _quiet() do
    redirect_stdout(devnull) do
        main(copy(args))
    end
end
_same_results(a, b) = FO.frame_times(a) == FO.frame_times(b) &&
    FO.frame_vars(a) == FO.frame_vars(b) &&
    all(v -> isequal(FO.read_var(a, v), FO.read_var(b, v)), FO.frame_vars(a))
_ckpts() = sort(filter(f -> endswith(f, ".ckpt.h5") || endswith(f, ".partial"), readdir(DIR)))

# the mesh, once (a loaded mesh: the checkpoints point to this file)
_run(["--meshgen-cartesian", AOI, "--dx", "25", "--meshout", MESH, "--mesh-only"])
const BASE = ["--meshload", MESH, "--flow-model", "standard", "--rainfall", "40",
              "--sim-duration", "600", "--output-interval", "60", "--dt-max", "10", "--stats-interval", "30"]

@testset "K1 — parsing and naming" begin
    @test _ckpt_duration("30m") == 1800.0 && _ckpt_duration("1.5h") == 5400.0
    @test _ckpt_duration("90") == 90.0 && _ckpt_duration(" 45 s ") == 45.0 && _ckpt_duration(12) == 12.0
    @test_throws ArgumentError _ckpt_duration("2d")                 # wall clock: s, m, h
    @test _ckpt_duration("2d"; units = "smhd") == 172800.0
    for bad in ("", "x", "5x", "0", "-5m", "Inf", "NaN")
        @test_throws ArgumentError _ckpt_duration(bad; units = "smhd")
    end
    @test _ckpt_times("1h, 30m,1h,,3600s") == [1800.0, 3600.0]
    @test _ckpt_times([600, "1m"]) == [60.0, 600.0] && _ckpt_times(nothing) == Float64[]
    @test _ckpt_times(Any[]) isa Vector{Float64} && _ckpt_times("") isa Vector{Float64}
    @test _ckpt_time_tag(3600) == "003600" && _ckpt_time_tag(90.5) == "000090.5" &&
          _ckpt_time_tag(0.25) == "000000.25" && _ckpt_time_tag(1234567) == "1234567"
    @test _ckpt_stem("a/run.ckpt.h5") == "a/run" && _ckpt_stem("a/run.h5") == "a/run" && _ckpt_stem("a/run") == "a/run"
    e, a = _ckpt_paths(; every = 60.0, at = [3600.0, 7200.0], checkpoint_path = nothing,
                       output_path = joinpath(DIR, "run.h5"))
    @test e == joinpath(DIR, "run.ckpt.h5")
    @test a == [joinpath(DIR, "run_t003600s.ckpt.h5"), joinpath(DIR, "run_t007200s.ckpt.h5")]
    e, a = _ckpt_paths(; every = nothing, at = [60.0], checkpoint_path = joinpath(DIR, "ck", "c.ckpt.h5"),
                       output_path = nothing)
    @test e == "" && a == [joinpath(DIR, "ck", "c_t000060s.ckpt.h5")]
    @test _ckpt_paths(; every = nothing, at = Float64[], checkpoint_path = nothing, output_path = nothing) == ("", String[])
    @test occursin(r"^[0-9a-f]{8}-[0-9a-f]{4}-4[0-9a-f]{3}-[89ab][0-9a-f]{3}-[0-9a-f]{12}$", _new_run_uuid())
    @test _new_run_uuid() != _new_run_uuid()
end

const O1 = joinpath(DIR, "o1.h5")
const ARGS1 = [BASE; "--output"; O1; "--checkpoint-at"; "200,5m,1000"; "--checkpoint-every"; "1h"]
const RES1 = _run(ARGS1)                       # (mesh, state) at the end of the run
const S1 = (volume = copy(RES1[2].volume), water_depth = copy(RES1[2].water_depth),
            flux = copy(RES1[2].edges.flux), qvec_u = copy(RES1[2].qvec_u), qvec_v = copy(RES1[2].qvec_v),
            vol_removed = RES1[2].vol_removed, ghost = [g.flux_prev for g in RES1[2].ghost_edges])
const AT200, AT300, END1 = joinpath(DIR, "o1_t000200s.ckpt.h5"), joinpath(DIR, "o1_t000300s.ckpt.h5"),
                           joinpath(DIR, "o1.ckpt.h5")

@testset "K2 — --checkpoint-at files, the end-of-run write, the output's record" begin
    @test _ckpts() == basename.([END1, AT200, AT300])         # 1000 s is after the end: not written
    ri = FO.run_info(O1)
    nsteps = ri["summary"]["n_steps"]
    for (p, T) in ((AT200, 200.0), (AT300, 300.0))
        i = FO.checkpoint_info(p)
        @test i["kind"] == "at" && i["t_requested"] == T && i["t"] >= T && i["sequence"] == 1
        @test i["t"] < 600.0 && 0 < i["step"] < nsteps
        @test i["run_uuid"] == ri["run_uuid"] && i["run"]["argv"] == ARGS1
        @test i["mesh_ref"]["kind"] == "parquet" && i["mesh_ref"]["path"] == abspath(MESH) &&
              i["mesh_ref"]["sha256"] == FO.sha256_file(MESH) && i["mesh_ref"]["cell_order"] == "spatial"
        @test i["output"]["parent_output"] == abspath(O1)
        @test i["sources"]["rainfall"] ≈ 40 / 3.6e6 * i["t"] * sum(RES1[2].cell_area) rtol = 1e-12
        @test i["accounting"]["vol_added"] ≈ i["sources"]["rainfall"] rtol = 1e-12
        # the frames written by then are in its output position: those at t ≤ its t
        @test i["output"]["frame_count"] == count(<=(i["t"]), FO.frame_times(O1))
    end
    # end of run: kind = end, at the last step, before the end-of-run frame
    i = FO.checkpoint_info(END1)
    @test i["kind"] == "end" && i["sequence"] == 1 && i["t"] == 600.0 && i["step"] == nsteps
    nf = FO.n_frames(O1)
    @test FO.frame_times(O1)[end] == 600.0
    # the 600 s frame is written by the loop (600 − 540 ≥ 60) — or at the end; either
    # way the checkpoint holds the output as it was after the last step
    @test i["output"]["frame_count"] in (nf - 1, nf)
    snap = FO.read_checkpoint(END1)
    @test snap.t == 600.0 && snap.step == nsteps && snap.volume == S1.volume && snap.flux == S1.flux
    # the output's record
    o = ri["options"]
    @test o["checkpoint_every_s"] == 3600.0 && o["checkpoint_at_s"] == [200.0, 300.0, 1000.0] &&
          o["checkpoint_path"] === nothing
    s = ri["summary"]
    @test s["checkpoint_writes"] == 3 && s["checkpoint_failures"] == 0 && s["checkpoint_run_uuid"] == ri["run_uuid"]
    recs = FO.JSON3.read(s["checkpoints"])
    @test [r["path"] for r in recs] == [AT200, AT300, END1]
    @test [r["kind"] for r in recs] == ["at", "at", "end"]
    @test all(r -> r["state_id"] == FO.checkpoint_info(r["path"])["state_id"], recs)
end

@testset "K3 — bit-identical to a run without checkpoints; --rerun writes none" begin
    O2 = joinpath(DIR, "o2.h5")
    _run([BASE; "--output"; O2])
    @test _same_results(O1, O2)
    @test isequal(FO.read_statistics(O1), FO.read_statistics(O2))
    s1, s2 = FO.run_info(O1)["summary"], FO.run_info(O2)["summary"]
    for k in ("n_frames", "n_steps", "vol_added_m3", "vol_domain_m3", "vol_removed_m3", "vol_applied_m3",
              "mass_balance_error_m3", "conservation_error_m3")
        @test s1[k] == s2[k]
    end
    @test !haskey(s2, "checkpoints") && !haskey(FO.run_info(O2), "run_uuid")
    @test all(f -> f in FO._DROP_FLAGS && !(f in FO._BOOL_FLAGS),
              ("--checkpoint-every", "--checkpoint-at", "--checkpoint-path"))
    before = _ckpts(); mt = mtime(END1)
    OR = joinpath(DIR, "o1_rerun.h5")
    _run(["--rerun", O1, "--output", OR])
    @test _same_results(O1, OR)
    @test _ckpts() == before && mtime(END1) == mt
    ri = FO.run_info(OR)
    @test !any(a -> startswith(a, "--checkpoint"), ri["argv"]) && !haskey(ri["summary"], "checkpoints")
end

# the wall clock, one second per call
mutable struct _Clock
    t::Float64
end
(c::_Clock)() = (c.t += 1.0)

@testset "K4 — --checkpoint-every with an injected clock" begin
    ck = joinpath(DIR, "every", "e.ckpt.h5")                 # (the directory is made)
    clk = _Clock(0.0)
    O4 = joinpath(DIR, "o4.h5")
    mesh, st = _silent(() -> run_flood_model(; mesh_source = (:load, MESH, nothing), flow_method = :standard,
                                             rainfall_rate = 40 / 3.6e6, sim_duration = 600.0, dt_max = 10.0,
                                             stats_interval = 30.0,
                                             output_path = O4, output_interval = 60.0,
                                             checkpoint_every = "10s", checkpoint_path = ck,
                                             checkpoint_clock = clk))
    @test readdir(dirname(ck)) == ["e.ckpt.h5"]               # one file, no .partial left
    s = FO.run_info(O4)["summary"]
    n = s["n_steps"]
    # the clock: 1 at the loop's start, +1 per step and +1 after each write, so a
    # write every 10 steps (10 s since the end of the previous one), and the end
    @test s["checkpoint_writes"] == n ÷ 10 + 1
    i = FO.checkpoint_info(ck)
    @test i["kind"] == "end" && i["sequence"] == n ÷ 10 + 1 && i["t"] == 600.0 && i["step"] == n
    @test clk.t == 1 + n + n ÷ 10 + 2                        # start, steps, writes, the final call and write
    @test _same_results(O4, O1)                              # (the same run as K2's)
    @test length(FO.JSON3.read(s["checkpoints"])) == 1
    # a checkpoint without an output: --checkpoint-path required; then fine
    ck2 = joinpath(DIR, "noout.ckpt.h5")
    _silent(() -> run_flood_model(; mesh_source = (:load, MESH, nothing), rainfall_rate = 40 / 3.6e6,
                                 sim_duration = 120.0, checkpoint_at = [60.0], checkpoint_path = ck2))
    i = FO.checkpoint_info(joinpath(DIR, "noout_t000060s.ckpt.h5"))
    @test i["kind"] == "at" && i["t"] >= 60.0 && i["output"]["parent_output"] == ""
    @test !isfile(ck2)                                       # (no --checkpoint-every: no such file)
end

@testset "K5 — read back, restore, on to the end = the uninterrupted run" begin
    mesh, st = RES1
    snap = FO.read_checkpoint(AT300)
    resume = _restore_state!(st, nothing, snap)
    @test resume.t == snap.t >= 300.0
    _quiet(() -> run_simulation!(st, mesh, 600.0, 10.0, nothing, :none, SimOutput();
                                 method = StandardFlow(), courant = 0.7, source_order = DEFAULT_SOURCE_ORDER,   # as the CLI run
                                 rainfall_rate = 40 / 3.6e6, resume))
    @test st.volume == S1.volume && st.water_depth == S1.water_depth && st.edges.flux == S1.flux
    @test st.qvec_u == S1.qvec_u && st.qvec_v == S1.qvec_v && st.vol_removed == S1.vol_removed
    @test [g.flux_prev for g in st.ghost_edges] == S1.ghost
end

@testset "K5b — the at trigger step by step; a failed write carries on" begin
    mesh, st = RES1
    take(t) = _SnapshotTaker(st, nothing, (t = t, step = round(Int, t), vol_applied = 0.0, vol_initial = 0.0,
                                           flow_model = :standard), SimOutput())
    pa, pb = joinpath(DIR, "u_t000200s.ckpt.h5"), joinpath(DIR, "u_t000250s.ckpt.h5")
    blocker = joinpath(DIR, "blocker"); write(blocker, "x")
    p = _CheckpointPlan(; every = 5.0, every_path = joinpath(blocker, "e.ckpt.h5"),   # cannot be written
                        at = [200.0, 250.0, 400.0], at_paths = [pa, pb, joinpath(DIR, "u_t000400s.ckpt.h5")],
                        cell_area = st.cell_area, clock = _Clock(5.0))
    _checkpoint_start!(p, 0.0, 0.0)
    _quiet(() -> p((t = 199.9, step = 1, wall = 1.0, final = false), take(199.9)))
    @test !isfile(pa) && p.n_writes == 0 && p.n_failed == 0
    _quiet(() -> p((t = 260.0, step = 2, wall = 6.0, final = false), take(260.0)))   # two times in one step
    @test FO.checkpoint_info(pa)["t"] == 260.0 && FO.checkpoint_info(pa)["t_requested"] == 200.0
    @test FO.checkpoint_info(pb)["t"] == 260.0 && FO.checkpoint_info(pb)["t_requested"] == 250.0
    @test p.n_writes == 2 && p.n_failed == 1 && p.sequence == 1 && p.next_at == 3     # the run carries on
    _quiet(() -> p((t = 300.0, step = 3, wall = 7.0, final = false), take(300.0)))
    @test p.n_writes == 2 && p.n_failed == 1                  # nothing due
    # a continued run skips the times it starts after
    q = _CheckpointPlan(; at = [100.0, 300.0, 500.0], at_paths = [pa, pb, pa * "x"])
    _quiet(() -> _checkpoint_start!(q, 300.0, 0.0))
    @test q.next_at == 3
end

@testset "K6 — refusals before any work" begin
    nothing_written(f) = (n = length(readdir(DIR)); r = f(); length(readdir(DIR)) == n && r)
    O6 = joinpath(DIR, "o6.h5")
    refused(args) = try
        _run(args); false
    catch e
        e isa ArgumentError
    end
    @test nothing_written(() -> refused([BASE; "--output"; O6; "--checkpoint-every"; "1h"; "--checkpoint-path"; O6]))
    @test nothing_written(() -> refused([BASE; "--checkpoint-every"; "1h"]))          # no output, no path
    mt = mtime(MESH)                                          # an input file (the mesh)
    @test nothing_written(() -> refused([BASE; "--output"; O6; "--checkpoint-every"; "1h"; "--checkpoint-path"; MESH]))
    @test mtime(MESH) == mt
    @test nothing_written(() -> refused([BASE; "--output"; O6; "--checkpoint-path"; joinpath(DIR, "x.ckpt.h5")]))
    @test nothing_written(() -> refused([BASE; "--output"; O6; "--checkpoint-every"; "2d"]))
    @test nothing_written(() -> refused([BASE; "--output"; O6; "--checkpoint-at"; "60,x"]))
    # a generated mesh that is not saved: no file to point to
    gen = ["--meshgen-cartesian", AOI, "--dx", "25", "--rainfall", "40", "--sim-duration", "60"]
    @test nothing_written(() -> refused([gen; "--checkpoint-every"; "1h"; "--checkpoint-path"; joinpath(DIR, "g.ckpt.h5")]))
    @test nothing_written(() -> refused([gen; "--output"; O6; "--embed-mesh"; "geometry"; "--checkpoint-every"; "1h"]))
    # an at file that would be the output
    @test_throws ArgumentError _ckpt_paths(; every = nothing, at = [60.0], checkpoint_path = joinpath(DIR, "r"),
                                           output_path = joinpath(DIR, "r_t000060s.ckpt.h5"))
    Sys.iswindows() &&                                       # (one file on Windows)
        @test_throws ArgumentError _ckpt_paths(; every = 1.0, at = Float64[], checkpoint_path = uppercase(O6),
                                               output_path = O6)
end
