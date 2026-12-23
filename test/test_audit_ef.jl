# test/test_audit_ef.jl
# ---------------------
# The small fixes of the code audit's work packages E and F (2026-12), one
# test set each:
#
#   E1  a boundary side of NaN width takes its cell's mean side width
#   E2  flood durations are summed in Float64 (the output stays Float32)
#   E3  a point source's cell is the nearest with Δlon scaled by cos(lat)
#   E4  the SWE clamp volume is the water the clamp added (order 2: half a stage's)
#   E5  a flag given last, without its value, is an error; numeric flags are range-checked
#   E6  an inflow hydrograph with times out of order or a negative discharge is refused at set-up
#   F1  output frames (and --stats-interval states) fall on the multiples of their interval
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
    # the checkpoint's raw accumulator carries the Float64 sum; a Float32 one (≤ 0.26.0) is taken as it is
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
    plain(x, y) = argmin((lon .- x) .^ 2 .+ (lat .- y) .^ 2)          # up to 0.26.0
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
    # (until 0.26.0 counted whole: twice the gain)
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

@testset "E5 — a flag without a value, numbers out of range" begin
    # _pop_flag: the value after the flag; a flag at the end has none
    @test _pop_flag(["--a", "1", "--b", "x"], "--b") == ("x", ["--a", "1"])
    @test _pop_flag(["--a", "1"], "--c") == (nothing, ["--a", "1"])
    @test _pop_flag(["--a", "-1.5"], "--a") == ("-1.5", String[])           # a negative number is a value
    e = try _pop_flag(["--a", "1", "--b"], "--b"); nothing catch err; err end
    @test e isa ArgumentError && occursin("--b needs a value", e.msg)
    # _flag_number: type, NaN, finiteness and range, with the flag in the message
    @test _flag_number(Int, "--n", "12"; min = 1) === 12
    @test _flag_number(Float64, "--x", " 2.5 "; min = 0, xmin = true) === 2.5
    @test _flag_number(Float64, "--x", "0"; min = 0) === 0.0
    @test _flag_number(Float64, "--x", "Inf"; min = 0, finite = false) === Inf
    msg(f) = try f(); "" catch err; err isa ArgumentError ? err.msg : rethrow() end
    @test occursin("--n needs a whole number (got '1.5')", msg(() -> _flag_number(Int, "--n", "1.5")))
    @test occursin("--x needs a number (got 'abc')", msg(() -> _flag_number(Float64, "--x", "abc")))
    @test occursin("--x must be > 0 (got '0')", msg(() -> _flag_number(Float64, "--x", "0"; min = 0, xmin = true)))
    @test occursin("--x must be ≥ 0 (got '-1')", msg(() -> _flag_number(Float64, "--x", "-1"; min = 0)))
    @test occursin("--p must be ≥ 1 and ≤ 65535", msg(() -> _flag_number(Int, "--p", "70000"; min = 1, max = 65535)))
    @test occursin("--x must be ≥ 0 (got 'NaN')", msg(() -> _flag_number(Float64, "--x", "NaN"; min = 0)))
    @test occursin("--x must be ≥ 0 (got 'Inf')", msg(() -> _flag_number(Float64, "--x", "Inf"; min = 0)))
    @test occursin("--x must be a finite number", msg(() -> _flag_number(Float64, "--x", "-Inf")))
    # the command line: refused while the flags are read, before any mesh is loaded
    base = ["--meshload", joinpath(mktempdir(), "no_such_mesh.parquet")]
    cli(extra...) = msg(() -> _quiet(() -> main(vcat(base, collect(String, extra)))))
    @test occursin("--output-interval needs a value", cli("--sim-duration", "60", "--output-interval"))
    @test occursin("--sim-duration must be ≥ 0 (got '-60')", cli("--sim-duration", "-60"))
    @test occursin("--dt-max must be > 0", cli("--dt-max", "0"))
    @test occursin("--rainfall must be ≥ 0", cli("--rainfall", "-5"))
    @test occursin("--manning-n must be ≥ 0", cli("--manning-n", "-0.03"))
    @test occursin("--output-interval must be ≥ 0", cli("--output-interval", "-1"))
    @test occursin("--swe-order must be ≥ 1 and ≤ 2", cli("--flow-model", "swe", "--swe-order", "3"))
    @test occursin("--sgs-bins must be ≥ 2", cli("--sgs-bins", "1"))
    @test occursin("--vis-port must be ≥ 1 and ≤ 65535", cli("--vis-port", "0"))
    @test occursin("--injection-point (lat) must be ≥ -90 and ≤ 90", cli("--injection-point", "172.6,-43.5,1"))
    @test occursin("--rainpoint (rate, mm/h) must be ≥ 0", cli("--rainpoint", "-43.5,172.6,-1"))
    @test occursin("--inflow-point (lat) needs a number", cli("--inflow-point", "x,172.6,q.csv"))
    @test occursin("--bc-epsg must be ≥ 1", cli("--bc-epsg", "0"))
end

@testset "E6 — inflow hydrographs: times in order, Q ≥ 0" begin
    msg(f) = try f(); "" catch err; err isa ArgumentError ? err.msg : rethrow() end
    # the check itself: valid series pass (a step — equal times — and Q = 0 included)
    @test check_hydrograph([0.0, 60.0, 60.0, 120.0], [0.0, 1.0, 3.0, 0.0], "ok") === nothing
    @test check_hydrograph([300.0], [2.0], "one knot") === nothing
    @test occursin("row 3 (t = 120.0 s) has the negative discharge -0.5 m³/s",
                   msg(() -> check_hydrograph([0.0, 60.0, 120.0], [0.0, 1.0, -0.5], "q1"; path = "a.bdy")))
    @test occursin("inflow series 'q1' (a.bdy)", msg(() -> check_hydrograph([0.0], [-1.0], "q1"; path = "a.bdy")))
    @test occursin("times are not in order — row 3 is at 30.0 s, after row 2 at 60.0 s",
                   msg(() -> check_hydrograph([0.0, 60.0, 30.0], [0.0, 1.0, 1.0], "q1")))
    @test occursin("row 2 has the time NaN", msg(() -> check_hydrograph([0.0, NaN], [0.0, 1.0], "q1")))
    @test occursin("has the discharge Inf", msg(() -> check_hydrograph([0.0, 1.0], [0.0, Inf], "q1")))
    @test occursin("no rows", msg(() -> check_hydrograph(Float64[], Float64[], "q1")))
    @test occursin("2 times and 1 discharges", msg(() -> check_hydrograph([0.0, 1.0], [0.0], "q1")))
    @test occursin("m²/s", msg(() -> check_hydrograph([0.0], [-1.0], "q1"; unit = "m²/s")))

    # at load: a run with such a series stops at set-up; the reader alone still reads the file
    # (a .bdy may hold series the run does not use, and water levels)
    dir = mktempdir()
    aoi = joinpath(dir, "aoi.geojson"); mesh = joinpath(dir, "m.parquet")
    write(aoi, """{"type":"FeatureCollection","features":[{"type":"Feature","properties":{},
      "geometry":{"type":"Polygon","coordinates":[[[0.0,0.0],[0.0011,0.0],[0.0011,0.0011],[0.0,0.0011],[0.0,0.0]]]}}]}""")
    _quiet(() -> main(["--meshgen-cartesian", aoi, "--dx", "25", "--meshout", mesh, "--mesh-only"]))
    @test isfile(mesh)
    run(extra...) = _quiet(() -> main(vcat(["--meshload", mesh, "--closed-boundaries", "--no-prep",
                                            "--sim-duration", "120"], collect(String, extra))))
    neg = joinpath(dir, "neg.csv"); write(neg, "t_s,Q\n0,0\n60,2\n120,-1\n")
    back = joinpath(dir, "back.csv"); write(back, "t_s,Q\n0,0\n90,2\n60,1\n")
    good = joinpath(dir, "good.csv"); write(good, "t_s,Q\n0,0\n60,2\n60,1\n120,1\n")
    @test occursin("negative discharge -1.0 m³/s", msg(() -> run("--inflow-point", "0.0005,0.0005,$neg")))
    @test occursin("times are not in order", msg(() -> run("--inflow-point", "0.0005,0.0005,$back")))
    bci = joinpath(dir, "in.bci"); bdy = joinpath(dir, "in.bdy")
    write(bci, "P\t0.0005\t0.0005\tQVAR\tq1\n")
    write(bdy, "fixture\nq1\n3\tseconds\n0\t0\n2\t60\n-1\t120\nlevel\n2\tseconds\n-0.5\t0\n-0.2\t120\n")
    ser = _quiet(() -> read_timeseries(LisfloodBDYReader(bdy)))
    @test ser["q1"] == ([0.0, 60.0, 120.0], [0.0, 2.0, -1.0]) && ser["level"][2] == [-0.5, -0.2]
    @test occursin("inflow series 'q1'", msg(() -> run("--inflow-bci", bci)))
    write(bci, "W\t0.0\t0.0011\tQVAR\tq1\n")                         # an edge entry (q per unit width)
    @test occursin("negative discharge -1.0 m²/s", msg(() -> run("--inflow-bci", bci)))
    # a valid hydrograph (a step at 60 s: equal times) runs; its exact integral, the mass
    # balance's input, is 60 + 60 = 120 m³ (what each step applies is not touched here)
    out = joinpath(dir, "good.h5")
    run("--inflow-point", "0.0005,0.0005,$good", "--output", out, "--output-interval", "60")
    @test isapprox(FO.run_info(out)["summary"]["vol_added_m3"], 120.0; rtol = 1e-12)
end

@testset "F1 — frames on the multiples of the output interval" begin
    # the schedule alone: steps of `dt` to T, frames by `due(t, last)`
    function frames(due, dt, T, S)
        t = 0.0; last = -Inf; fr = Float64[]
        while t < T
            t += min(dt, T - t)
            due(t, last, S) && (push!(fr, t); last = t)
        end
        return fr
    end
    old(t, last, S) = (t - last) >= S                       # up to 0.26.0
    S = 60.0; T = 86400.0
    fo = frames(old, 7.0, T, S); fn = frames(_interval_due, 7.0, T, S)
    lag(f) = f[end-1] - S * (length(f) - 2)                 # the last frame in the loop against its multiple
    @info "F1: 7 s steps, 60 s interval, one day: $(length(fo)) frames before (the last $(round(lag(fo) / 60, digits = 1)) min late), $(length(fn)) now"
    @test length(fo) == 1372 && fo[2] - fo[1] == 63.0 && lag(fo) > 4000   # every 63 s: the lateness adds up
    @test fn[1] == 7.0 && length(fn) == 1 + 1440            # the first step, then one per multiple
    @test all(k -> S * k <= fn[k + 1] < S * k + 7.0, 1:1440)   # each less than a step after its multiple
    @test fn[end] == T
    # steps that divide the interval: on the multiples (before: one step after them)
    @test frames(_interval_due, 10.0, 600.0, S) == [10.0; 60.0:60.0:600.0]
    @test frames(old, 10.0, 600.0, S) == [10.0; 70.0:60.0:550.0]
    # round-off of summed steps: ten steps of 0.1 s end a hair under 1 s, and that is the frame
    t10 = 0.0; for _ in 1:10; t10 += 0.1; end
    @test t10 == 0.9999999999999999 && _interval_due(t10, 0.1, 1.0) && !_interval_due(t10 + 0.1, t10, 1.0)
    f01 = frames(_interval_due, 0.1, 300.0, S)
    @test length(f01) == 6 && all(k -> abs(f01[k + 1] - S * k) < 1e-9, 1:5)
    # the ends of the range
    @test _interval_due(5.0, -Inf, S) && _interval_due(5.0, -Inf, Inf)      # nothing yet: due
    @test _interval_due(5.0, 4.0, 0.0) && !_interval_due(1e9, 0.0, Inf)     # 0: every step; Inf: never
    @test !_interval_due(59.0, 7.0, S) && _interval_due(60.0, 7.0, S) && !_interval_due(119.9, 63.0, S)
    @test _interval_due(180.0, 63.0, S)                                     # a long step: one frame, not two
    # a run: 7 s steps (--dt-max), frames every 60 s, statistics every 30 s
    dir = mktempdir()
    aoi = joinpath(dir, "aoi.geojson"); out = joinpath(dir, "f.h5")
    write(aoi, """{"type":"FeatureCollection","features":[{"type":"Feature","properties":{},
      "geometry":{"type":"Polygon","coordinates":[[[0.0,0.0],[0.0011,0.0],[0.0011,0.0011],[0.0,0.0011],[0.0,0.0]]]}}]}""")
    _quiet(() -> main(["--meshgen-cartesian", aoi, "--dx", "25", "--closed-boundaries", "--rainfall", "20",
                       "--sim-duration", "600", "--dt-max", "7", "--output", out, "--output-interval", "60",
                       "--stats-interval", "30"]))
    tf = FO.frame_times(out)
    @test tf == frames(_interval_due, 7.0, 600.0, 60.0)
    @test tf == [7.0, 63.0, 126.0, 182.0, 245.0, 301.0, 364.0, 420.0, 483.0, 546.0, 600.0]
    @test FO.read_statistics(out)[2]["n_states"] == length(frames(_interval_due, 7.0, 600.0, 30.0)) == 21
end
