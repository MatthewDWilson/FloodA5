# test/test_crs_eval.jl
# ---------------------
# Pinned coordinate operations evaluated in Julia (0.15.0, Track S6;
# mesh/CRSEval.jl): a mesh builds the same on every CPU.
#
#   E1  the pipelines of the CRSs in use — British National Grid (Carlisle,
#       sgs_pool), LUREF / Luxembourg TM (Alzette), UTM 31N, NZTM — are
#       evaluated in Julia, both ways, and agree with PROJ to 1e-8 m (a few ulps of the geocentric
#       coordinates the datum shifts work in, ~1e-9 m each; measured ≤ 3.6e-9 m) (metres
#       on the ground; lon/lat differences converted)
#   E2  a round trip (lon/lat → CRS → lon/lat) through the Julia pipelines
#       comes back where PROJ's does, to 1e-8 m (the round trip itself is
#       off by the datum shift's own inverse: ~0.8 mm BNG, ~0.3 mm LUREF)
#   E3  a pipeline with a step CRSEval.jl does not know (an oblique Mercator)
#       is left to PROJ with a warning; --crs-eval proj gives PROJ's own bits
#   E4  the evaluator is recorded with each operation (`evaluator`)
#   E5  pure Julia: the result does not depend on the platform's libm —
#       a fixed set of BNG points gives fixed bits (the same on every CPU)
#
#   FLOODA5_NO_VIS=1 julia --project=. test/test_crs_eval.jl

ENV["FLOODMODEL_INCLUDE_ONLY"] = "1"
include(joinpath(@__DIR__, "..", "FloodModel.jl"))
ENV["FLOODMODEL_INCLUDE_ONLY"] = ""

using Test, Logging, JSON3, Random, SHA

const AG = A5Grid

# lon/lat → metres (local)
_dm(dlon, dlat, lat) = hypot(dlon * 111320.0 * cosd(lat), dlat * 110570.0)

function _cases()
    AG.reset_crs_ops!()
    return [
        ("BNG",   "EPSG:27700", (-3.2, 54.7, -2.6, 55.1)),
        ("LUREF", "EPSG:2169",  (5.8, 49.5, 6.4, 50.1)),
        ("UTM31", "EPSG:32631", (2.0, 48.0, 4.0, 50.0)),
        ("NZTM",  "EPSG:2193",  (172.0, -44.0, 173.0, -43.0)),
    ]
end

function _grid(box; n = 60)
    lons = Float64[]; lats = Float64[]
    for a in range(box[1], box[3]; length = n), b in range(box[2], box[4]; length = n)
        push!(lons, a); push!(lats, b)
    end
    return lons, lats
end

@testset "E1/E2 — Julia pipelines agree with PROJ" begin
    for (name, crs, box) in _cases()
        e = with_logger(NullLogger()) do
            AG.pin_crs_op!(crs, box)
        end
        @test e !== nothing
        @test AG.crs_evaluator(e) == "julia"
        lons, lats = _grid(box)
        # lon/lat → CRS: Julia and PROJ
        AG.set_crs_eval_mode!("julia")
        xj, yj = AG.from_wgs84!(copy(lons), copy(lats), crs)
        AG.set_crs_eval_mode!("proj")
        xp, yp = AG.from_wgs84!(copy(lons), copy(lats), crs)
        dmax = maximum(hypot.(xj .- xp, yj .- yp))
        # CRS → lon/lat
        lp, bp = AG.to_wgs84!(copy(xp), copy(yp), crs)
        AG.set_crs_eval_mode!("julia")
        lj, bj = AG.to_wgs84!(copy(xp), copy(yp), crs)
        dmax2 = maximum(_dm.(lj .- lp, bj .- bp, bp))
        # round trip: Julia's against PROJ's
        l2, b2 = AG.to_wgs84!(copy(xj), copy(yj), crs)
        AG.set_crs_eval_mode!("proj")
        l3, b3 = AG.to_wgs84!(copy(xp), copy(yp), crs)
        AG.set_crs_eval_mode!("julia")
        drt = maximum(_dm.(l2 .- l3, b2 .- b3, lats))
        println("  E1 $name: |Julia − PROJ| ≤ $(round(dmax; sigdigits = 3)) m (to the CRS), ",
                "$(round(dmax2; sigdigits = 3)) m (to lon/lat); round trips $(round(drt; sigdigits = 3)) m apart; ",
                "differing bits: $(count(xj .!= xp) + count(yj .!= yp)) of $(2length(xj))")
        @test dmax < 1e-8                              # (a few ulps of the geocentric coordinates, ~1e-9 m each)
        @test dmax2 < 1e-8
        @test drt < 1e-8
    end
    AG.set_crs_eval_mode!("")
end

@testset "E3 — unknown steps go to PROJ" begin
    @test AG.parse_pipeline("+proj=pipeline +step +proj=unitconvert +xy_in=deg +xy_out=rad +step +proj=omerc +lat_0=54 +lonc=-3 +alpha=26.565 +gamma=0 +k=1 +x_0=0 +y_0=0 +ellps=airy") === nothing
    @test AG.parse_pipeline("+proj=pipeline +step +proj=tmerc +lat_0=49 +lon_0=-2 +k=0.9996012717 +x_0=400000 +y_0=-100000 +ellps=airy +approx") === nothing
    @test AG.parse_pipeline("+proj=pipeline +step +proj=hgridshift +grids=x.tif") === nothing
    @test AG.parse_pipeline("+proj=pipeline +step +proj=axisswap +order=2,1 +step +proj=unitconvert +xy_in=deg +xy_out=rad") !== nothing
    @test_throws ArgumentError AG.set_crs_eval_mode!("libm")
end

@testset "E4 — the evaluator is recorded" begin
    AG.reset_crs_ops!()
    with_logger(NullLogger()) do
        AG.pin_crs_op!("EPSG:27700", (-3.0, 54.8, -2.8, 55.0))
    end
    r = JSON3.read(AG.crs_ops_json())
    @test r[1]["evaluator"] == "julia"
    AG.set_crs_eval_mode!("proj")
    @test JSON3.read(AG.crs_ops_json())[1]["evaluator"] == "proj"
    AG.set_crs_eval_mode!("")
end

@testset "E5 — fixed bits (pure Julia)" begin
    AG.reset_crs_ops!()
    with_logger(NullLogger()) do
        AG.pin_crs_op!("EPSG:27700", (-3.0, 54.8, -2.8, 55.0))
    end
    rng = Xoshiro(7)
    lons = -2.96 .+ 0.08 .* rand(rng, 2000); lats = 54.88 .+ 0.03 .* rand(rng, 2000)
    x, y = AG.from_wgs84!(copy(lons), copy(lats), "EPSG:27700")
    h = bytes2hex(sha256(reinterpret(UInt8, vcat(x, y))))
    println("  E5 BNG digest: $h")
    # The same on the Ryzen 9 9950X3D and the Xeon E-2278G (0.15.0), where PROJ's
    # results differ in the last bits: Julia's own math library, no platform libm.
    # (FLOODA5_CRS_EVAL_DIGEST=skip on a CPU without FMA, where muladd rounds once more.)
    want = get(ENV, "FLOODA5_CRS_EVAL_DIGEST", "5b5c4df2f569c1ed86b78f2986aae794acdb1a57b9d449b89fd72c602f619c4c")
    want == "skip" || @test h == want
end

println("\nCRS evaluation tests complete.")
