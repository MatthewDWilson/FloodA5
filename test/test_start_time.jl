# test/test_start_time.jl
# -----------------------
# --start-time T (GlobeViewer plan B2): the date and time of t = 0, ISO 8601
# with its zone, stored in UTC as the /run attribute start_time and in the
# resolved options; the viewers show dates and place the sun by it.
#
#   S1  FO.parse_start_time / format_start_time: Z, UTC, offsets (±hh:mm,
#       ±hhmm, ±hh), a date alone, seconds and milliseconds; refusals (no zone,
#       no such date, no such offset, not a date)
#   S2  a run with --start-time: /run start_time (UTC), the option, FO.start_time,
#       FO.run_record (the viewers' Run tab); results bit for bit those of the
#       run without it; FO.start_time is nothing without it; --rerun keeps it
#   S3  restart: a continuation keeps the checkpoint run's start time; another
#       start time is refused (class :clock); a checkpoint from before the
#       option reads as "no start time"
#
#   FLOODA5_NO_VIS=1 julia --project=. test/test_start_time.jl

ENV["FLOODA5_NO_VIS"] = "1"
include(joinpath(@__DIR__, "..", "FloodModel.jl"))
using Test, HDF5, Logging, Dates

const DIR = mktempdir()
const AOI = joinpath(DIR, "aoi.geojson")
write(AOI, """{"type":"FeatureCollection","features":[{"type":"Feature","properties":{},
  "geometry":{"type":"Polygon","coordinates":[[[0.0,0.0],[0.0018,0.0],[0.0018,0.0018],[0.0,0.0018],[0.0,0.0]]]}}]}""")
const MESH = joinpath(DIR, "m.parquet")

_run(args) = with_logger(NullLogger()) do
    redirect_stdout(devnull) do
        main(copy(args))
    end
end
_refusal(args) = try
    _run(args); nothing
catch e
    e
end
_same_results(a, b) = FO.frame_times(a) == FO.frame_times(b) && FO.frame_vars(a) == FO.frame_vars(b) &&
    all(v -> isequal(FO.read_var(a, v), FO.read_var(b, v)), FO.frame_vars(a))

@testset "S1 — parsing ISO 8601" begin
    P = FO.parse_start_time
    @test P("2005-01-07T00:00Z") == DateTime(2005, 1, 7)
    @test P("2005-01-07T00:00:00Z") == DateTime(2005, 1, 7)
    @test P("2005-01-07T00:00:00UTC") == DateTime(2005, 1, 7)
    @test P("2005-01-07 12:30z") == DateTime(2005, 1, 7, 12, 30)
    @test P("2005-01-07") == DateTime(2005, 1, 7)                       # a date alone: midnight UTC
    @test P("2005-01-07T01:00+01:00") == DateTime(2005, 1, 7)           # stored in UTC
    @test P("2005-01-07T00:30+0100") == DateTime(2005, 1, 6, 23, 30)
    @test P("2005-01-06T19:00-05") == DateTime(2005, 1, 7)
    @test P("2005-01-07T05:30+05:30") == DateTime(2005, 1, 7)
    @test P("2005-01-07T00:00:01.25Z") == DateTime(2005, 1, 7, 0, 0, 1, 250)
    @test P("2005-01-07T00:00:59.9996Z") == DateTime(2005, 1, 7, 0, 1, 0)   # rounded to the millisecond
    @test P(DateTime(2005, 1, 7)) == DateTime(2005, 1, 7)
    for bad in ("2005-01-07T00:00", "2005-02-30T00:00Z", "2005-01-07T24:00Z", "2005-01-07T00:00+15:00",
                "07/01/2005", "", "2005-01-07T00:00Zulu", "2005-1-7T00:00Z")
        e = try P(bad); nothing catch err; err end
        @test e isa ArgumentError && occursin("--start-time", e.msg)
    end
    @test occursin("time zone", (try P("2005-01-07T00:00") catch e; e end).msg)
    F = FO.format_start_time
    @test F(DateTime(2005, 1, 7)) == "2005-01-07T00:00:00Z"
    @test F(DateTime(2005, 1, 7, 0, 0, 1, 250)) == "2005-01-07T00:00:01.250Z"
    for s in ("2005-01-07T00:00:00Z", "1999-12-31T23:59:59.001Z")
        @test F(P(s)) == s
    end
end

_run(["--meshgen-cartesian", AOI, "--dx", "25", "--meshout", MESH, "--mesh-only"])
const BASE = ["--meshload", MESH, "--flow-model", "standard", "--rainfall", "40",
              "--injection-point", "0.0009,0.0009,0.2",
              "--sim-duration", "300", "--output-interval", "60", "--dt-max", "10"]

const O0 = joinpath(DIR, "o0.h5")
const O1 = joinpath(DIR, "o1.h5")
_run([BASE; "--output"; O0])
_run([BASE; "--output"; O1; "--start-time"; "2005-01-07T01:00+01:00"])

@testset "S2 — recorded in UTC; results unchanged" begin
    @test FO.start_time(O0) === nothing
    @test !haskey(FO.run_info(O0), "start_time")
    @test FO.run_info(O0)["options"]["start_time"] === nothing
    @test FO.start_time(O1) == DateTime(2005, 1, 7)
    h5open(O1, "r") do f
        @test read(attributes(f["run"])["start_time"]) == "2005-01-07T00:00:00Z"
    end
    ri = FO.run_info(O1)
    @test ri["start_time"] == "2005-01-07T00:00:00Z"
    @test ri["options"]["start_time"] == "2005-01-07T00:00:00Z"
    @test FO.start_time(ri) == DateTime(2005, 1, 7)
    @test FO.run_record(O1)["start_time"] == "2005-01-07T00:00:00Z"   # /api/run, the Run tab
    @test "--start-time" in ri["argv"]
    @test _same_results(O0, O1)
    # --rerun: the same start time
    O2 = joinpath(DIR, "o1_rerun.h5")
    _run(["--rerun", O1, "--output", O2])
    @test FO.start_time(O2) == DateTime(2005, 1, 7)
    @test _same_results(O1, O2)
    # a bad value is refused before any work (main prints the help and exits: run_flood_model throws)
    bad = joinpath(DIR, "bad.h5")
    e = try
        with_logger(NullLogger()) do
            run_flood_model(; mesh_source = (:load, MESH, nothing), output_path = bad, sim_duration = 60.0,
                            start_time = "2005-01-07T00:00")
        end
        nothing
    catch err
        err
    end
    @test e isa ArgumentError && occursin("time zone", e.msg)
    @test !isfile(bad)
end

@testset "S3 — a restart keeps the start time" begin
    OC = joinpath(DIR, "oc.h5")
    _run([BASE; "--output"; OC; "--start-time"; "2005-01-07T00:00Z"; "--checkpoint-at"; "120"])
    CK = joinpath(DIR, "oc_t000120s.ckpt.h5")
    @test isfile(CK)
    OR = joinpath(DIR, "or.h5")
    _run(["--restart", CK, "--output", OR])
    @test FO.start_time(OR) == DateTime(2005, 1, 7)
    # the same instant in another zone is no change; another instant is refused, in either mode
    OS = joinpath(DIR, "os.h5")
    _run(["--restart", CK, "--output", OS, "--start-time", "2005-01-07T01:00+01:00"])
    @test FO.start_time(OS) == DateTime(2005, 1, 7)
    for mode in ("continuation", "branch")
        X = joinpath(DIR, "x_$mode.h5")
        e = _refusal(["--restart", CK, "--output", X, "--restart-mode", mode, "--start-time", "2005-01-08T00:00Z"])
        @test e isa ArgumentError && occursin("start_time", e.msg)
        @test !isfile(X)
    end
    @test _restart_option_class("start_time") === :clock
    @test !any(m -> :clock in m, values(RESTART_MODE_CLASSES))
    # a checkpoint from before --start-time (no such option): the same as none given
    @test isempty(_restart_option_changes(Dict("courant" => 0.7), Dict("courant" => 0.7, "start_time" => nothing)))
    ch = _restart_option_changes(Dict("courant" => 0.7), Dict("courant" => 0.7, "start_time" => "2005-01-07T00:00:00Z"))
    @test [(c.key, c.class) for c in ch] == [("start_time", :clock)]
end
