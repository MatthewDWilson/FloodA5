# test/test_restart.jl
# --------------------
# Checkpoint/restart, step 4 (projectinstructions/FloodA5_Checkpoint_Design_2026-12.md
# §3, §4 C2 and C5; docs/USER_GUIDE.md §4.6a): --restart FILE [overrides…], an
# exact continuation, through the command line, on a 13 × 13 Cartesian grid
# (25 m, flat) with rain, a point source and open boundaries.
#
#   R1  C2: a run with --checkpoint-at 300; --restart from it → the frames after
#       t0 are the run's, statistics and summary (n_steps, volumes, mass
#       balance) equal; the record (/run/restart, /initial at t0, the
#       checkpoint as an input); the stitch helper (FA.stitch_restart)
#   R2  --rerun of the restarted output: bit for bit; a checkpoint that holds
#       another state is refused
#   R3  a restart of a restart (its checkpoint): the same run again
#   R4  a damaged or edited checkpoint is refused
#   R5  C5 refusals: another mesh (cells, geometry, a changed file), flow
#       model, cell order, precision, numerics, scenario and statistics changes
#       ("branches come later"), output/end-time/start-depth/checkpoint paths —
#       nothing written; the option-class table covers every option
#   R6  different code: a warning, and the same continuation
#   R7  SWE; a checkpoint of a run without output (statistics from t0)
#
#   FLOODA5_NO_VIS=1 julia --project=. test/test_restart.jl

ENV["FLOODA5_NO_VIS"] = "1"
include(joinpath(@__DIR__, "..", "FloodModel.jl"))
include(joinpath(@__DIR__, "..", "analysis", "FloodA5Analysis.jl"))
const FA = FloodA5Analysis
using Test, HDF5, Logging

const DIR = mktempdir()
const AOI = joinpath(DIR, "aoi.geojson")
write(AOI, """{"type":"FeatureCollection","features":[{"type":"Feature","properties":{},
  "geometry":{"type":"Polygon","coordinates":[[[0.0,0.0],[0.0027,0.0],[0.0027,0.0027],[0.0,0.0027],[0.0,0.0]]]}}]}""")
const MESH = joinpath(DIR, "m.parquet")

_run(args) = with_logger(NullLogger()) do
    redirect_stdout(devnull) do
        main(copy(args))
    end
end
# the run's warnings and errors (the log at Warn and above)
function _run_logged(args)
    logs, r = Test.collect_test_logs(; min_level = Logging.Warn) do
        redirect_stdout(devnull) do
            main(copy(args))
        end
    end
    return logs, r
end
_refusal(args) = try
    _run(args); nothing
catch e
    e
end
_tafter(p, t0) = FO.frame_times(p) .> t0
# the frames of `b` are those of `a` after t0, every variable, bit for bit
_continues(a, b, t0) = FO.frame_times(b) == FO.frame_times(a)[_tafter(a, t0)] &&
    FO.frame_vars(a) == FO.frame_vars(b) &&
    all(v -> isequal(FO.read_var(b, v), FO.read_var(a, v)[:, _tafter(a, t0)]), FO.frame_vars(a))
_same_results(a, b) = FO.frame_times(a) == FO.frame_times(b) && FO.frame_vars(a) == FO.frame_vars(b) &&
    all(v -> isequal(FO.read_var(a, v), FO.read_var(b, v)), FO.frame_vars(a))
const EVENT_KEYS = ("n_steps", "vol_initial_m3", "vol_added_m3", "vol_domain_m3", "vol_removed_m3",
                    "vol_applied_m3", "mass_balance_error_m3", "conservation_error_m3")

_run(["--meshgen-cartesian", AOI, "--dx", "25", "--meshout", MESH, "--mesh-only"])
const BASE = ["--meshload", MESH, "--flow-model", "standard", "--rainfall", "40",
              "--injection-point", "0.0014,0.0012,0.3",
              "--sim-duration", "600", "--output-interval", "60", "--dt-max", "10", "--stats-interval", "30"]

const O1 = joinpath(DIR, "o1.h5")
_run([BASE; "--output"; O1; "--checkpoint-at"; "300"])
const CK = joinpath(DIR, "o1_t000300s.ckpt.h5")
const T0 = FO.checkpoint_info(CK)["t"]
const O2 = joinpath(DIR, "o2.h5")
const ARGS2 = ["--restart", CK, "--output", O2, "--info-steps", "7", "--checkpoint-at", "450"]
_run(ARGS2)

@testset "R1 — C2: the continuation is the run after t0" begin
    @test 300.0 <= T0 < 320.0
    @test _continues(O1, O2, T0)
    @test FO.n_frames(O2) == count(_tafter(O1, T0)) > 0
    @test isequal(FO.read_statistics(O1), FO.read_statistics(O2))       # continued from the checkpoint
    s1, s2 = FO.run_info(O1)["summary"], FO.run_info(O2)["summary"]
    for k in EVENT_KEYS
        @test s1[k] == s2[k]                                              # the event's, not the segment's
    end
    @test s2["n_frames"] == FO.n_frames(O2) && s2["restart_t0"] == T0
    ci = FO.checkpoint_info(CK)
    @test s2["n_steps_segment"] == s1["n_steps"] - ci["step"]
    @test abs(s2["conservation_error_m3"]) < 1e-9 * s2["vol_added_m3"]
    # the record
    ri = FO.run_info(O2)
    @test ri["argv"] == ARGS2
    eff = FO.JSON3.read(ri["argv_effective"])
    @test "--meshload" in eff && !("--restart" in eff) && !("--checkpoint-at" in eff[1:end-6]) &&
          eff[end-5:end] == ARGS2[3:end]                                  # the parent's line, then the overrides
    r = ri["restart"]
    @test r["checkpoint"] == abspath(CK) && r["state_id"] == ci["state_id"] && r["mode"] == "continuation"
    @test r["t0"] == T0 && r["step0"] == ci["step"] && r["frame_count0"] == count(<=(T0), FO.frame_times(O1))
    @test r["parent_run_uuid"] == FO.run_info(O1)["run_uuid"] && r["parent_output"] == abspath(O1)
    @test r["overrides"] == ARGS2[3:end] && r["parent_run"]["argv"] == FO.run_info(O1)["argv"]
    @test r["statistics"] == "continued" && r["vol_initial_m3"] == 0.0
    @test r["vol_added0_m3"] ≈ ci["accounting"]["vol_added"] && r["vol_applied0_m3"] == ci["accounting"]["vol_applied"]
    snap = FO.read_checkpoint(CK)
    perm = FO.read_initial(O2)                                            # /initial: the state at t0, file order
    @test sort(perm) == sort(snap.volume) && sum(perm) ≈ sum(snap.volume)
    @test FO.initial_info(O2)["source"] == "restart" && FO.initial_info(O2)["t"] == T0
    @test FO.frame_times(O2)[1] > T0                                      # no frame at t0
    inp = only(filter(i -> i["flag"] == "--restart", ri["inputs"]))
    @test inp["state_id"] == ci["state_id"] && !Bool(inp["embedded"]) && inp["argv_value"] == CK
    # the restarted run's own checkpoint: its parent is the source
    ck2 = FO.checkpoint_info(joinpath(DIR, "o2_t000450s.ckpt.h5"))
    @test ck2["parent_state_id"] == ci["state_id"] && ck2["run_uuid"] == ri["run_uuid"] != r["parent_run_uuid"]
    @test ck2["output"]["frame_count"] == count(<=(ck2["t"]), FO.frame_times(O2))
    # the stitch helper: parent frames ≤ t0 + the child's = the uninterrupted series
    for v in ("water_depth", "volume")
        st = FA.stitch_restart(O1, O2, v)
        @test st.t == FO.frame_times(O1) && isequal(st.values, FO.read_var(O1, v))
    end
end

@testset "R2 — --rerun of a restarted output" begin
    O2R = joinpath(DIR, "o2_rerun.h5")
    _run(["--rerun", O2, "--output", O2R])
    @test _same_results(O2, O2R) && isequal(FO.read_statistics(O2), FO.read_statistics(O2R))
    @test FO.run_info(O2R)["restart"]["state_id"] == FO.run_info(O2)["restart"]["state_id"]
    # the checkpoint replaced by one with another state: refused
    ckc = joinpath(DIR, "copy.ckpt.h5"); cp(CK, ckc)
    O2B = joinpath(DIR, "o2b.h5")
    _run(["--restart", ckc, "--output", O2B])
    @test _continues(O1, O2B, T0)
    cp(joinpath(DIR, "o2_t000450s.ckpt.h5"), ckc; force = true)
    e = _refusal(["--rerun", O2B, "--output", joinpath(DIR, "o2b_rerun.h5")])
    @test e isa ArgumentError && occursin("another state", e.msg)
    @test !isfile(joinpath(DIR, "o2b_rerun.h5"))
    e = _refusal(["--rerun", O2, "--restart", CK])
    @test e isa ArgumentError && occursin("exclude each other", e.msg)
end

@testset "R3 — a restart of a restart" begin
    ck2 = joinpath(DIR, "o2_t000450s.ckpt.h5")
    t2 = FO.checkpoint_info(ck2)["t"]
    O3 = joinpath(DIR, "o3.h5")
    _run(["--restart", ck2, "--output", O3])
    @test _continues(O1, O3, t2) && isequal(FO.read_statistics(O1), FO.read_statistics(O3))
    @test FO.run_info(O3)["summary"]["n_steps"] == FO.run_info(O1)["summary"]["n_steps"]
    @test FO.run_info(O3)["restart"]["frame_count0"] == count(<=(t2), FO.frame_times(O2))
end

@testset "R4 — a damaged or edited checkpoint is refused" begin
    bad = joinpath(DIR, "bad.ckpt.h5"); cp(CK, bad)
    h5open(bad, "r+") do f
        d = f["state/volume"]; v = read(d); v[1] += 1.0; write(d, v)
    end
    e = _refusal(["--restart", bad, "--output", joinpath(DIR, "x.h5")])
    @test e isa FO.CheckpointError && occursin("damaged", e.msg)
    cp(CK, bad; force = true)
    h5open(bad, "r+") do f
        delete_attribute(f, "state_id"); attributes(f)["state_id"] = "0"^64
    end
    e = _refusal(["--restart", bad, "--output", joinpath(DIR, "x.h5")])
    @test e isa FO.CheckpointError && occursin("state_id", e.msg)
    @test !isfile(joinpath(DIR, "x.h5"))
end

@testset "R5 — C5: refusals" begin
    X = joinpath(DIR, "refused.h5")
    function refused(extra; msg = "")
        isfile(X) && rm(X)
        e = _refusal(["--restart"; CK; "--output"; X; extra])
        ok = e isa ArgumentError && occursin(msg, e.msg)
        ok || @info "unexpected" e
        return ok && !isfile(X)
    end
    # another mesh: other cells; the same cells with another bed
    M50 = joinpath(DIR, "m50.parquet")
    _run(["--meshgen-cartesian", AOI, "--dx", "50", "--meshout", M50, "--mesh-only"])
    @test refused(["--meshload", M50]; msg = "n_cells")
    MZ = joinpath(DIR, "mz.parquet")
    m = load_mesh_geoparquet(MESH)
    m.static_vars["elevation"] = collect(range(0.0, 1.0; length = length(m.cells)))
    save_mesh_geoparquet(m, MZ)
    @test refused(["--meshload", MZ]; msg = "geometry_id")
    # the checkpoint's own mesh file changed (no --meshload): its checksum
    e = try
        with_logger(NullLogger()) do
            run_flood_model(; mesh_source = (:load, MZ, nothing), restart = CK, output_path = X,
                            rainfall_rate = 40 / 3.6e6, sim_duration = 600.0)
        end
        nothing
    catch err
        err
    end
    @test e isa ArgumentError && occursin("has changed since the checkpoint", e.msg) && !isfile(X)
    # the model
    @test refused(["--flow-model", "swe"]; msg = "flow_model")
    @test refused(["--cell-order", "file"]; msg = "cell_order")
    @test refused(["--backend", "ka_cpu", "--precision", "float32"]; msg = "precision")
    @test refused(["--scheme", "v02"]; msg = "scheme")
    # numerics, scenario, statistics: a continuation keeps them (branches come later)
    @test refused(["--courant", "0.5"]; msg = "later version")
    @test refused(["--rainfall", "50"]; msg = "rainfall_rate_m_per_s")
    @test refused(["--rainfall", "50"]; msg = "later version")
    @test refused(["--manning-n", "0.05"]; msg = "manning_n")
    @test refused(["--closed-boundaries"]; msg = "closed_boundaries")
    @test refused(["--flood-depth", "0.2"]; msg = "flood_depth")
    # paths and times
    e = _refusal(["--restart", CK]); @test e isa ArgumentError && occursin("needs --output", e.msg)
    e = _refusal(["--restart", CK, "--output", O1]); @test e isa ArgumentError && occursin("checkpoint run's output", e.msg)
    e = _refusal(["--restart", CK, "--output", CK]); @test e isa ArgumentError
    @test refused(["--sim-duration", "200"]; msg = "end time")
    @test refused(["--start-depth", MESH]; msg = "--start-depth")
    @test refused(["--checkpoint-every", "1h", "--checkpoint-path", CK]; msg = "input file")
    @test FO.checkpoint_info(CK)["state_id"] == FO.run_info(O2)["restart"]["state_id"]   # (untouched)
    # the option-class table: every option of a run has a class
    opts = keys(FO.run_info(O1)["options"])
    @test all(k -> haskey(_RESTART_CLASS_OF, k), opts)
    @test all(k -> k in opts, keys(_RESTART_CLASS_OF))
    @test sum(length, values(RESTART_OPTION_CLASSES)) == length(_RESTART_CLASS_OF)   # one class each
    ch = _restart_option_changes(Dict("courant" => 0.7, "sim_duration" => 600.0, "friction" => "a.tif"),
                                 Dict("courant" => 0.7, "sim_duration" => 900.0, "friction" => "/x/a.tif",
                                      "new_option" => 1))
    @test [(c.key, c.class) for c in ch] == [("new_option", :scheme), ("sim_duration", :free)]
end

@testset "R6 — different code warns; the continuation is the same" begin
    ckv = joinpath(DIR, "v.ckpt.h5"); cp(CK, ckv)
    h5open(ckv, "r+") do f
        a = attributes(f["run"]); delete_attribute(f["run"], "git_commit"); a["git_commit"] = "0"^40
    end
    O6 = joinpath(DIR, "o6.h5")
    logs, _ = _run_logged(["--restart", ckv, "--output", O6])
    @test any(l -> l.level == Logging.Warn && occursin("different code", string(l.message)), logs)
    @test _continues(O1, O6, T0)
end

@testset "R7 — SWE; a parent without output" begin
    S1 = joinpath(DIR, "s1.h5")
    _run([replace(BASE, "standard" => "swe"); "--output"; S1; "--checkpoint-at"; "300"])
    cks = joinpath(DIR, "s1_t000300s.ckpt.h5")
    ts = FO.checkpoint_info(cks)["t"]
    S2 = joinpath(DIR, "s2.h5")
    _run(["--restart", cks, "--output", S2])
    @test _continues(S1, S2, ts) && isequal(FO.read_statistics(S1), FO.read_statistics(S2))
    @test FO.run_info(S2)["summary"]["n_steps"] == FO.run_info(S1)["summary"]["n_steps"]
    # no output: frames output_interval after t0, the statistics from the state at t0
    _run([BASE; "--checkpoint-at"; "300"; "--checkpoint-path"; joinpath(DIR, "np")])
    ckn = joinpath(DIR, "np_t000300s.ckpt.h5")
    @test FO.read_checkpoint(ckn).volume == FO.read_checkpoint(CK).volume   # the same state (no statistics)
    O7 = joinpath(DIR, "o7.h5")
    _run(["--restart", ckn, "--output", O7])
    r = FO.run_info(O7)["restart"]
    @test r["frame_count0"] == 0 && r["statistics"] == "from t0"
    t7 = FO.frame_times(O7)
    @test t7[1] >= T0 + 60 && t7[end] == 600.0
    @test FO.read_frame(O7, "volume") == FO.read_frame(O1, "volume")       # the same end state
    @test FO.read_statistics(O7)[2]["n_states"] > FO.n_frames(O7)
end
