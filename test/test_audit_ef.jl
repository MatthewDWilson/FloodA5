# test/test_audit_ef.jl
# ---------------------
# The small fixes of the code audit's work packages E and F (2026-12), one
# test set each:
#
#   E1  a boundary side of NaN width takes its cell's mean side width
#
#   FLOODA5_NO_VIS=1 julia --project=. test/test_audit_ef.jl

ENV["FLOODMODEL_INCLUDE_ONLY"] = "1"
include(joinpath(@__DIR__, "..", "FloodModel.jl"))
ENV["FLOODMODEL_INCLUDE_ONLY"] = ""

using Test, Logging

_quiet(f) = with_logger(f, SimpleLogger(stderr, Logging.Error))
const _R = A5Grid._EARTH_R
_deg(m) = rad2deg(m / _R)
_cart(nx, ny, dx; lat0 = 0.0) =
    generate_cartesian_mesh_bounds(0.0, lat0, (nx - 0.5) * _deg(dx) / cosd(lat0), lat0 + (ny - 0.5) * _deg(dx), dx;
                                   lat_ref = lat0)

@testset "E1 — degenerate boundary side width" begin
    # `isnan(w) || w < tol && (w = mean)` kept a NaN width (&& binds before ||)
    @test _ghost_side_width(NaN, 12.0) === 12.0
    @test _ghost_side_width(1e-9, 12.0) === 12.0            # under _DEGENERATE_REL of the mean
    @test _ghost_side_width(5.0, 12.0) === 5.0              # a real side keeps its width
    @test _ghost_side_width(12.0 * _DEGENERATE_REL, 12.0) === 12.0 * _DEGENERATE_REL
    # the ghost edges of a mesh: every width finite and that of its side
    m = _cart(6, 5, 20.0)
    s = _quiet(() -> initialise_flow_model(m, StandardFlow()))
    @test length(s.ghost_edges) == 2 * (6 + 5)
    @test all(g -> isfinite(g.width) && isapprox(g.width, 20.0; rtol = 1e-6), s.ghost_edges)
end
