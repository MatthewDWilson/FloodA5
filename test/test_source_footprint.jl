# test/test_source_footprint.jl
# -----------------------------
# Point sources' footprints (--source-spread N, --source-area LABEL=GEOJSON;
# boundaryinputs/source_footprint.jl): the cells a point source enters and
# their shares of its discharge.
#
#   P1  --source-spread 1 is the run without it, bit for bit
#   P2  --source-spread 5: the source enters the 5 cells nearest its point,
#       shares by area summing to its discharge; the same volume enters
#   P3  --source-area (inline GeoJSON and a file): the cells whose centres lie
#       inside; a label no source has is refused; a polygon with no cell inside
#       is refused
#   P4  the warning for a source too strong for its cells (Froude-limit depth),
#       gone once spread; froude_depth
#   P5  --rerun maps a --source-area file; a branch replacing the sources drops
#       the footprint flags (FO.RESTART_FLAG_GROUPS); restart option values
#
#   FLOODA5_NO_VIS=1 julia --project=. test/test_source_footprint.jl

ENV["FLOODA5_NO_VIS"] = "1"
include(joinpath(@__DIR__, "..", "FloodModel.jl"))
include(joinpath(@__DIR__, "..", "analysis", "FloodA5Analysis.jl"))
const FA = FloodA5Analysis
using Test, HDF5, Logging

const DIR = mktempdir()
const AOI = joinpath(DIR, "aoi.geojson")
write(AOI, """{"type":"FeatureCollection","features":[{"type":"Feature","properties":{},
  "geometry":{"type":"Polygon","coordinates":[[[0.0,0.0],[0.0018,0.0],[0.0018,0.0018],[0.0,0.0018],[0.0,0.0]]]}}]}""")
const MESH = joinpath(DIR, "m.parquet")
const HYD = joinpath(DIR, "q.csv")
write(HYD, "t_s,Q_m3s\n0,0\n100,6\n1000,6\n")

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
_sources(p) = h5open(FO.read_inputs, p)["sources"]

_run(["--meshgen-cartesian", AOI, "--dx", "25", "--meshout", MESH, "--mesh-only"])
const LAT0, LON0 = 0.00091, 0.00089
const BASE = ["--meshload", MESH, "--flow-model", "standard",
              "--inflow-point", "$LAT0,$LON0,$HYD,riv",
              "--sim-duration", "300", "--output-interval", "60", "--dt-max", "10"]
out(name) = joinpath(DIR, name * ".h5")

const G = FA.mesh_geometry(begin _run([BASE; "--output"; out("base")]); out("base") end)
nearest(n) = begin
    c2 = cosd(LAT0)^2
    sortperm([(G.lon[i] - LON0)^2 * c2 + (G.lat[i] - LAT0)^2 for i in eachindex(G.lon)])[1:n]
end
qpeak(s) = [maximum(last(tq)) for tq in s["series"]]

@testset "P1 — --source-spread 1 is the run without it" begin
    _run([BASE; "--output"; out("s1"); "--source-spread"; "1"])
    @test _same_results(out("base"), out("s1"))
    s = _sources(out("base"))
    @test s["cell"] == nearest(1)
end

@testset "P2 — --source-spread 5" begin
    _run([BASE; "--output"; out("s5"); "--source-spread"; "5"])
    s = _sources(out("s5"))
    @test sort(s["cell"]) == sort(nearest(5))
    @test all(==("riv"), s["label"])
    q = qpeak(s)
    @test sum(q) ≈ 6.0 rtol = 1e-14
    a = G.area[s["cell"]]
    @test q ≈ 6.0 .* a ./ sum(a) rtol = 1e-14
    # the same volume enters (the sources' cells are all wet, none inert)
    rb = FA.load_run(out("base")); r5 = FA.load_run(out("s5"))
    @test FA.stored_volume(r5) ≈ FA.stored_volume(rb) rtol = 1e-9
    @test FO.run_info(out("s5"))["options"]["source_spread"] == 5
end

const SQ = "{\"type\":\"Polygon\",\"coordinates\":[[[0.00065,0.00065],[0.00115,0.00065],[0.00115,0.00115],[0.00065,0.00115],[0.00065,0.00065]]]}"
const SQFILE = joinpath(DIR, "area.geojson")
write(SQFILE, SQ)
inside() = [i for i in eachindex(G.lon) if 0.00065 < G.lon[i] < 0.00115 && 0.00065 < G.lat[i] < 0.00115]

@testset "P3 — --source-area" begin
    @test length(inside()) >= 2
    _run([BASE; "--output"; out("area"); "--source-area"; "riv=$SQ"])
    s = _sources(out("area"))
    @test sort(s["cell"]) == sort(inside())
    @test sum(qpeak(s)) ≈ 6.0 rtol = 1e-14
    # a file, and --source-spread does not apply to a source with an area
    _run([BASE; "--output"; out("areaf"); "--source-area"; "riv=$SQFILE"; "--source-spread"; "3"])
    @test _same_results(out("area"), out("areaf"))
    @test any(d -> d["flag"] == "--source-area" && d["argv_value"] == SQFILE, FO.run_info(out("areaf"))["inputs"])
    e = _refusal([BASE; "--output"; out("bad"); "--source-area"; "nope=$SQ"])
    @test e isa ArgumentError && occursin("no point source is labelled nope", e.msg)
    far = "{\"type\":\"Polygon\",\"coordinates\":[[[1,1],[1.001,1],[1.001,1.001],[1,1]]]}"
    e = _refusal([BASE; "--output"; out("bad"); "--source-area"; "riv=$far"])
    @test e isa ArgumentError && occursin("no active cell", e.msg)
end

@testset "P4 — the warning for a strong source" begin
    @test froude_depth(300.0, 20.0) ≈ (300 / (0.8 * sqrt(9.81) * 20))^(2 / 3)
    @test 3.29 < froude_depth(300.0, 20.0) < 3.31        # 300 m³/s out of one 5 m cell
    @test froude_depth(1.0, 0.0) == Inf
    big = joinpath(DIR, "big.csv"); write(big, "t_s,Q_m3s\n0,0\n100,600\n1000,600\n")
    warned(extra) = begin
        lg = Test.TestLogger(min_level = Logging.Warn)
        with_logger(lg) do
            redirect_stdout(devnull) do
                main(["--meshload", MESH, "--flow-model", "standard", "--inflow-point", "$LAT0,$LON0,$big,big",
                      "--sim-duration", "20", "--output-interval", "20", "--dt-max", "10",
                      "--output", out("big"), extra...])
            end
        end
        any(r -> occursin("source 'big'", string(r.message)) && occursin("--source-spread", string(r.message)), lg.logs)
    end
    @test warned(String[])                                 # 600 m³/s, 100 m of faces: 2.5 m
    @test !warned(["--source-spread", "25"])               # 25 cells, 500 m of faces: 0.86 m
end

@testset "P5 — rerun, restart groups and option values" begin
    @test FO._argv_remapped(["--source-area", "riv=$SQFILE"], Dict(SQFILE => "/x/a.geojson"), Set{String}(), ()) ==
          ["--source-area", "riv=/x/a.geojson"]
    @test FO._argv_remapped(["--source-area", "riv=$SQ"], Dict(SQFILE => "/x/a.geojson"), Set{String}(), ()) ==
          ["--source-area", "riv=$SQ"]
    rep, groups = FO.restart_replaced_flags(["--inflow-point", "1,2,f.csv"])
    @test "--source-spread" in rep && "--source-area" in rep && groups == ["sources"]
    @test _restart_option_class("source_spread") === :scenario
    @test _restart_option_class("source_areas") === :scenario
    @test _restart_option_value("source_spread", nothing) == 1
    @test isequal(_restart_option_value("source_areas", nothing), _restart_option_value("source_areas", Any[]))
end
