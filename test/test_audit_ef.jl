# test/test_audit_ef.jl
# ---------------------
# The small fixes of the code audit's work packages E and F (2026-12), one
# test set each:
#
#   E1  a boundary side of NaN width takes its cell's mean side width
#   E2  flood durations are summed in Float64 (the output stays Float32)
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

@testset "E2 — flood durations summed in Float64" begin
    # 2 000 001 states 0.1 s apart, one cell flooded throughout: 200 000 s
    # (the numbers of viewer-common/test/local.test.js, the JavaScript port)
    nf = 2_000_001
    a = HZ.StatsAccumulator(2, HZ.HazardParams(flood_depth = 0.1); hazards = false)
    d = Float32[1.0, 0.0]
    for k in 0:nf-1
        HZ.accumulate_frame!(a, k * 0.1, d)
    end
    st = HZ.accumulated_statistics(a)
    @test st["flood_duration"] isa Vector{Float32}              # the output's type is unchanged
    @test st["flood_duration"] == Float32[200000, 0]
    @test eltype(a.dur) === Float64
    # the same sum in Float32, as before: each weight rounded into the sum
    old = 0.0f0
    for k in 1:nf-1
        w = k == 1 ? (0.1 - 0.0) / 2 : (k * 0.1 - (k - 2) * 0.1) / 2
        old = Float32(old + w)                                  # (a Float32 slot += Float64)
    end
    old = Float32(old + ((nf - 1) * 0.1 - (nf - 2) * 0.1) / 2)
    @info "E2: 200 000 s of 0.1 s states summed in Float32: $(old) s"
    @test abs(old - 200000) > 1000
    # short runs (every weight and sum a Float32): the values as before
    s = HZ.run_statistics([0.0, 60.0, 120.0, 180.0], k -> (Float32[0.0, 0.2, 0.5, 0.1][k:k], nothing), 1,
                          HZ.HazardParams(flood_depth = 0.15))
    @test s["flood_duration"] == Float32[120]
    # the checkpoint's raw accumulator carries the Float64 sum; a Float32 one (≤ 0.25.2) is taken as it is
    r = _stats_raw(a)
    @test r.dur isa Vector{Float64} && r.dur == a.dur
    b = _stats_from_raw(merge(r, (dur = Float32.(r.dur),)), 0.1)
    @test b.dur isa Vector{Float64} && b.dur == Float64.(Float32.(r.dur))
    @test isequal(_stats_from_raw(r, 0.1).dur, a.dur)
end
