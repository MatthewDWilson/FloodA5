# test/test_audit_ef.jl
# ---------------------
# The small fixes of the code audit's work packages E and F (2026-12), one
# test set each:
#
#   E1  a boundary side of NaN width takes its cell's mean side width
#   E2  flood durations are summed in Float64 (the output stays Float32)
#   E3  a point source's cell is the nearest with Δlon scaled by cos(lat)
#   E4  the SWE clamp volume is the water the clamp added (order 2: half a stage's)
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

@testset "E3 — the nearest cell with cos(lat)" begin
    # an A5 mesh at 55°N (cos = 0.57): 89 m pentagons, in no row or column
    aoi = """{"type":"Feature","properties":{},"geometry":{"type":"Polygon",
      "coordinates":[[[-2.960,54.890],[-2.930,54.890],[-2.930,54.905],[-2.960,54.905],[-2.960,54.890]]]}}"""
    m = _quiet(() -> A5Grid.mesh_for_aoi(aoi, 16))
    lon = [c.center_lon for c in m.cells]; lat = [c.center_lat for c in m.cells]
    plain(x, y) = argmin((lon .- x) .^ 2 .+ (lat .- y) .^ 2)          # up to 0.25.2
    dist(i, x, y) = A5Grid._haversine_m(x, y, lon[i], lat[i])
    moved = 0; np = 0; worst = 0.0
    for x in range(-2.955, -2.935; length = 23), y in range(54.893, 54.902; length = 19)
        i, id, d = _quiet(() -> _find_nearest_cell(m, x, y))
        dmin = minimum(dist(j, x, y) for j in eachindex(lon))
        np += 1
        @test dist(i, x, y) <= dmin * (1 + 1e-6)                       # the nearest centre on the sphere
        @test id == m.cells[i].id && isapprox(d, dmin; rtol = 1e-4)    # and its distance in metres
        k = plain(x, y)
        if k != i
            moved += 1
            worst = max(worst, dist(k, x, y) / dmin)
        end
    end
    @info "E3: plain degrees picked another cell for $moved of $np points (up to $(round(worst, digits = 2)) × the nearest distance)"
    @test moved > np ÷ 20 && worst > 1.2                               # what the fix changes
    # squares along the parallels and meridians: the same cell either way
    c = _cart(12, 9, 25.0; lat0 = 54.9)
    clon = [q.center_lon for q in c.cells]; clat = [q.center_lat for q in c.cells]
    for x in range(minimum(clon), maximum(clon); length = 17), y in range(minimum(clat), maximum(clat); length = 13)
        @test _find_nearest_cell(c, x + 1e-7, y + 1e-7)[1] ==
              argmin((clon .- (x + 1e-7)) .^ 2 .+ (clat .- (y + 1e-7)) .^ 2)
    end
    # ties: the first cell, as FA.source_cell's argmin
    @test _find_nearest_cell(c, 0.5 * (clon[1] + clon[2]), clat[1])[1] in (1, 2)
end

@testset "E4 — SWE clamp volume is the water the clamp added (order $o, $lab)" for o in (1, 2),
        (lab, be) in (("CPU", nothing), ("KA-F64", KADevice(KernelAbstractions.CPU())),
                      ("KA-F32", KADevice(KernelAbstractions.CPU(); precision = Float32)))
    # a dam break onto a dry bed in a closed box, stepped at eight times the
    # CFL step: cells go negative and are clamped. Nothing leaves, so the
    # volume gained is the clamps' — at order 2 each stage's at half weight
    # (until 0.25.2 counted whole: twice the gain)
    m = deepcopy(_cart(40, 3, 10.0)); m.static_vars["elevation"] = zeros(length(m.cells))
    s = _quiet(() -> initialise_flow_model(m, SWEFlow(); swe_order = o, manning_n = 0.0))
    fill!(s.ghost_cell_bc, Closed)
    x = s.cell_lons .- minimum(s.cell_lons)
    s.volume .= [xi < 0.5 * maximum(x) ? 2.0 : 0.0 for xi in x] .* s.cell_area
    s.water_depth .= s.volume ./ s.cell_area
    V0 = sum(s.volume)
    if be === nothing
        for _ in 1:4
            step_swe!(s, 8.0 * _cfl_dt(s, SWEFlow(); courant = 1.0); courant = 8.0)
        end
    else
        dev = DeviceRun(s, SWEFlow(), be, AbstractSource[])
        for _ in 1:4
            _device_step!(dev, 8.0 * _device_cfl(dev, 1.0), 8.0)
        end
        _device_sync!(dev, s)
    end
    gain = sum(s.volume) - V0
    clamp = sum(s.swe.clamp_vol)
    @test all(isfinite, s.volume) && all(>=(0.0), s.volume)
    @test clamp > 1e-3                                       # the clamp did act
    @test s.vol_removed == 0.0
    @test isapprox(gain, clamp; rtol = 1e-9)
end
