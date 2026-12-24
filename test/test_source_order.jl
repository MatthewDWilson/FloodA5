# test/test_source_order.jl
# -------------------------
# When the sources enter a step (--source-order; HYDRAULICS §11.3).
#
#   O1  a strong point source into one small cell (standard flow): with mid
#       (the default since 0.29.0) its cell holds water at every frame, near
#       the depth around it; with pre (the default before) the positivity
#       limit empties it every step
#   O2  mid on standard flow and SWE: mass balance; the volume added is the
#       volume applied (rain and a point source; SWE: the dose enters with the
#       sub-steps, its total the step's)
#   O3  the defaults: DEFAULT_SOURCE_ORDER, the command line and
#       run_flood_model record mid; pre and post stay selectable
#   O4  --rerun and --restart pin a recorded order (and --dt-floor,
#       --dt-source): a file from before records pre/post, or none (pre)
#
#   (The device path = the CPU path for mid: test_backend.jl K1, K2, K5;
#    SGS mid keeps the level of a source's cell independent of Δt:
#    test_sgs_general.jl S10.)
#
#   FLOODA5_NO_VIS=1 julia --project=. test/test_source_order.jl

ENV["FLOODA5_NO_VIS"] = "1"
include(joinpath(@__DIR__, "..", "FloodModel.jl"))
include(joinpath(@__DIR__, "..", "analysis", "FloodA5Analysis.jl"))
const FA = FloodA5Analysis
using Test, HDF5, Logging, Statistics

const DIR = mktempdir()
const AOI = joinpath(DIR, "aoi.geojson")
write(AOI, """{"type":"FeatureCollection","features":[{"type":"Feature","properties":{},
  "geometry":{"type":"Polygon","coordinates":[[[0.0,0.0],[0.0036,0.0],[0.0036,0.0036],[0.0,0.0036],[0.0,0.0]]]}}]}""")
const MESH = joinpath(DIR, "m.parquet")

_run(args) = with_logger(NullLogger()) do
    redirect_stdout(devnull) do
        main(copy(args))
    end
end
out(name) = joinpath(DIR, name * ".h5")

_run(["--meshgen-cartesian", AOI, "--dx", "10", "--meshout", MESH, "--mesh-only"])
const LAT0, LON0 = 0.0018, 0.0018
# 60 m³/s into one 10 m cell of a closed, flat square: about 2.4 m of depth
# at the Froude limit to pass it through the cell's 40 m of faces
const STRONG = ["--meshload", MESH, "--flow-model", "standard", "--closed-boundaries",
                "--injection-point", "$LAT0,$LON0,60", "--manning-n", "0.03",
                "--sim-duration", "1200", "--output-interval", "60", "--dt-max", "5"]

"The source cell's depth and the mean of its 8 nearest cells' at the frames from `t0` on."
function src_ring(p; t0 = 600.0)
    r = FA.load_run(p); g = FA.mesh_geometry(p)
    c = h5open(FO.read_inputs, p)["sources"]["cell"][1]
    x, y = FA.local_xy(g, g.lon[c], g.lat[c])
    ring = sortperm(x .^ 2 .+ y .^ 2)[2:9]
    ks = [k for k in eachindex(r.t) if r.t[k] >= t0]
    return [FA.depth(r, k)[c] for k in ks], [mean(FA.depth(r, k)[ring]) for k in ks]
end

@testset "O1 — a strong source's cell (standard flow)" begin
    _run([STRONG; "--output"; out("mid")])
    _run([STRONG; "--output"; out("pre"); "--source-order"; "pre"])
    sm, rm = src_ring(out("mid")); sp, rp = src_ring(out("pre"))
    println("O1 mid: cell ", round.(extrema(sm); digits = 3), " ring ", round(mean(rm); digits = 3),
            " | pre: cell ", round.(extrema(sp); digits = 3), " ring ", round(mean(rp); digits = 3))
    @test FO.run_info(out("mid"))["options"]["source_order"] == "mid"
    # mid: the cell holds water (over a shallow ring it still swings, and can
    # touch 0 in a frame: the limit cycle is damped, not removed — HYDRAULICS §11.3)
    @test mean(sm) > mean(rm)
    @test count(>(0.05), sm) >= 0.8 * length(sm)
    @test all(sm .< rm .+ 2.5)                       # … no more than the Froude-limit head above
    @test mean(sp) < 0.1 * mean(rp)                    # pre: the limit empties it (the defect)
    @test isapprox(FA.stored_volume(FA.load_run(out("mid"))), FA.stored_volume(FA.load_run(out("pre"))); rtol = 1e-9)
end

@testset "O2 — mid: $fm" for fm in ("standard", "swe")
    args = ["--meshload", MESH, "--flow-model", fm, "--rainfall", "20",
            "--injection-point", "$LAT0,$LON0,5", "--sim-duration", "300", "--output-interval", "60",
            "--dt-max", "5", "--output", out("o2_$fm")]
    _run(args)
    s = FO.run_info(out("o2_$fm"))["summary"]
    @test FO.run_info(out("o2_$fm"))["options"]["source_order"] == "mid"
    @test s["vol_added_m3"] > 5 * 300                    # the point source and the rain …
    @test abs(s["vol_applied_m3"] - s["vol_added_m3"]) < 1e-9 * s["vol_added_m3"]   # … all entered (SWE: over the sub-steps)
    @test abs(FA.mass_balance_rel(s)) < 1e-9
end

@testset "O3 — defaults" begin
    @test DEFAULT_SOURCE_ORDER === :mid
    for o in ("pre", "post")
        _run([STRONG[1:end-6]; ["--sim-duration", "60", "--output", out("o3_$o"), "--source-order", o]])
        @test FO.run_info(out("o3_$o"))["options"]["source_order"] == o
    end
    @test_throws ArgumentError run_flood_model(; mesh_source = (:load, MESH, nothing), source_order = :middle)
end

@testset "O4 — --rerun / --restart pin the recorded numerics" begin
    pin(opts, argv = String[], over = String[]) = begin
        out = String[]
        FO._argv_pin_defaults!(out, Dict("options" => opts, "flow_model" => "standard"),
                               Set(first.(FO._argv_items(argv))), Set(over))
        Dict(out[i] => out[i + 1] for i in 1:2:length(out))
    end
    a = pin(Dict("source_order" => "pre", "dt_floor" => "none", "dt_source" => "on"))
    @test a["--source-order"] == "pre" && a["--dt-floor"] == "none" && a["--dt-source"] == "on"
    b = pin(Dict{String,Any}())                         # a file from before the options
    @test b["--source-order"] == "pre" && b["--dt-floor"] == "legacy" && b["--dt-source"] == "off"
    c = pin(Dict("source_order" => "post"), ["--source-order", "post"])   # given: not repeated
    @test !haskey(c, "--source-order")
    @test !haskey(pin(Dict("source_order" => "pre"), String[], ["--source-order"]), "--source-order")
    @test _restart_option_value("source_order", nothing) == "pre"
    # a whole file run with the default: its rerun pins --source-order mid
    ra = FO.rerun_argv(out("mid"); output = joinpath(DIR, "rr.h5"))
    k = findlast(==("--source-order"), ra)
    @test k !== nothing && ra[k + 1] == "mid"
end
