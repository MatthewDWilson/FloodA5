# test/test_planar_front.jl
# -------------------------
# Paper 1 N2 (CI part): the planar front of Hunter et al. (2005) / Bates et
# al. (2010, Test 1) — u = 1 m/s, n = 0.03, flat bed — at 0°, 22.5° and 45° on
# five mesh families (test/family_meshes_lib.jl, ~40 m; hex 64 m), with the
# harness of test/planar_front_lib.jl (the analytic solution held on a frame
# three cells deep, metrics inside it) and FA.front_metrics. The front runs
# from 1/4 to 3/4 of the 1.5 km domain.
#
#   R  --scheme recommended: area-weighted mean depth error < 2 cm (observed
#      0.7–1.4 cm against depths to 1.6 m), rms < 5 cm, the 1 cm contour within
#      2.5 cells of the analytic front (observed 0.7–1.6 cells ahead: the
#      modelled tip is smeared over a cell), its normal within 1.5° of the
#      direction of travel (observed ≤ 1.0°), and straight (rms distance from
#      the fitted line < 0.4 cells). Component friction gives the same at 0°.
#   L  --scheme legacy at Courant 0.7: its per-face donor caps (V/(2N) per face
#      and step) bind at u Δt / Δx ≈ 0.2 > 1/8, and the front lags by more
#      than a cell (observed 2.3 cells on Cartesian at 0°); with
#      --limiter positivity it is as good as recommended (HYDRAULICS §1).
#
# The Paper 1 driver runs the full matrix (all families, 0°–45° every 7.5°,
# n ∈ {0.01, 0.03}, three to four resolutions, the observed order).
#
#   FLOODA5_NO_VIS=1 julia --project=. test/test_planar_front.jl

ENV["FLOODMODEL_INCLUDE_ONLY"] = "1"
include(joinpath(@__DIR__, "..", "FloodModel.jl"))
ENV["FLOODMODEL_INCLUDE_ONLY"] = ""
include(joinpath(@__DIR__, "..", "analysis", "FloodA5Analysis.jl"))
const FA = FloodA5Analysis
include(joinpath(@__DIR__, "planar_front_lib.jl"))
include(joinpath(@__DIR__, "family_meshes_lib.jl"))

using Test

@testset "N2 planar front" begin
    for name in ("cart", "hex", "a5", "tri_delaunay", "voronoi_jit")
        family_available(name) || (@info "N2: $name skipped (library missing)"; continue)
        mesh = family_mesh(name)
        @testset "$name α=$α" for α in (0.0, 22.5, 45.0)
            r = planar_front(mesh; alpha_deg = α)
            @test length(r.samples) == 4
            q = r.samples[end]
            @test q.h_max > 1.0
            @test q.l1 < 0.02
            @test q.l2 < 0.05
            @test q.front_n >= 10
            @test abs(q.front_pos_err) < 2.5 * r.h
            @test abs(q.angle_err) < 1.5
            @test q.front_spread < 0.4 * r.h
        end
    end
    mesh = family_mesh("cart")
    @testset "component friction" begin
        q = planar_front(mesh; options = (friction_model = :component,)).samples[end]
        @test q.l1 < 0.02 && abs(q.front_pos_err) < 2.5 * 40
    end
    @testset "legacy donor caps" begin
        r = planar_front(mesh; scheme = :legacy)
        q = r.samples[end]
        @test q.front_pos_err < -r.h                    # lags by more than a cell
        @test q.l1 > 0.05
        p = planar_front(mesh; scheme = :legacy, options = (limiter = :positivity,)).samples[end]
        @test p.l1 < 0.02 && abs(p.front_pos_err) < 2.5 * r.h
    end
end
