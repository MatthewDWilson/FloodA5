# test/test_rainfall_dynamic.jl — time-varying rain (0.11.2;
# boundaryinputs/rainfall.jl, rainfall_grid.jl)
#
#   FLOODA5_NO_VIS=1 julia --project=. test/test_rainfall_dynamic.jl
#
# D1  a uniform series integrates exactly (linear between knots, flat outside),
#     additively over any partition of the run
# D2  the series readers: LISFLOOD-FP .rain, .bdy (several series), CSV;
#     FILE[:NAME] arguments
# D3  --rainfall-series: the volume the steps add is the exact integral of the
#     series (vol_applied = vol_added) and is stored (closed domain), with the
#     sources before and after the fluxes; a constant series gives the
#     --rainfall run bit for bit; the run record and --rerun
# D4  the device path on the CPU (ka-cpu) = CPU threads, bit for bit; Float32
#     conserves the volume
# D5  gridded rain (netCDF): conventions, interval rates, the pixel → cell
#     mapping conserves the raster's volume over the mesh area; runs on the
#     CPU and on ka-cpu, with --rerun
# D6  rain on a domain that starts wet (--start-depth with --rainfall-series and
#     with --rainfall-grid): the mass balance closes counting the initial
#     volume, the rain input is the dry run's, /initial and the frame at t = 0
#     hold the start, --rerun reproduces the run bit for bit
# D7  what the values are and how they vary in time (--rainfall-units,
#     --rainfall-interp): (a) conventions and exact integrals of every mode,
#     the series default unchanged, gridded step = the pre-0.11.2 grid code bit
#     for bit, bad combinations refused; (b) runs: the volume over a run is the
#     analytic integral for series × {rate linear, rate step, depth} and grid ×
#     {rate linear, rate step, depth}; the device path, the run record, --rerun

ENV["FLOODA5_NO_VIS"] = "1"
include(joinpath(@__DIR__, "..", "FloodModel.jl"))
using Test, Logging, HDF5, ArchGDAL

const DIR = mktempdir()
_run(args) = with_logger(NullLogger()) do
    redirect_stdout(devnull) do
        main(copy(args))
    end
end
_quiet(f) = with_logger(f, SimpleLogger(stderr, Logging.Error))
# FLOODA5_RAIN_TESTS=D3,D5b runs only those testsets (all by default)
_want(id) = (w = get(ENV, "FLOODA5_RAIN_TESTS", ""); isempty(w) || id in split(w, ","))
_same_results(a, b) = FO.frame_times(a) == FO.frame_times(b) &&
    all(v -> isequal(FO.read_var(a, v), FO.read_var(b, v)), FO.frame_vars(a))

const AOI = joinpath(DIR, "aoi.geojson")
write(AOI, """{"type":"FeatureCollection","features":[{"type":"Feature","properties":{},
  "geometry":{"type":"Polygon","coordinates":[[[0.0,0.0],[0.0027,0.0],[0.0027,0.0027],[0.0,0.0027],[0.0,0.0]]]}}]}""")
const MESH = joinpath(DIR, "m.parquet")

_want("D1") && @testset "D1 — a uniform series integrates exactly" begin
    mmh = 1 / 3_600_000
    r = RainfallSeries([100.0, 400.0, 1000.0], [10.0, 40.0, 0.0] .* mmh)
    # flat before the first knot, linear between, flat (0) after the last
    @test rain_rate(r, 0.0) == 10mmh && rain_rate(r, 250.0) ≈ 25mmh && rain_rate(r, 5000.0) == 0.0
    @test rain_depth(r, 0.0, 100.0) ≈ 10mmh * 100
    @test rain_depth(r, 100.0, 400.0) ≈ 0.5 * (10 + 40) * mmh * 300
    @test rain_depth(r, 400.0, 1000.0) ≈ 0.5 * 40 * mmh * 600
    @test rain_depth(r, 1000.0, 9000.0) == 0.0
    total = rain_depth(r, 0.0, 1200.0)
    @test total ≈ (1000 + 7500 + 12000) * mmh rtol = 1e-14
    @test rain_depth(r, 300.0, 300.0) == 0.0 && rain_depth(r, 300.0, 200.0) == 0.0
    # mid-segment pieces: exact for a linear rate (∫ of 10 + 0.1(τ−100) over [150, 350])
    @test rain_depth(r, 150.0, 350.0) ≈ mmh * (10 * 200 + 0.05 * (250^2 - 50^2)) rtol = 1e-13
    # any partition adds up to the total (steps of random length)
    for seed in 1:3
        t = 0.0; s = 0.0
        x = 0.37 * seed
        while t < 1200.0
            x = mod(x * 7.31 + 0.17, 1.0)
            dt = min(1.0 + 60x, 1200.0 - t)
            s += rain_depth(r, t, t + dt); t += dt
        end
        @test s ≈ total rtol = 1e-13
    end
    # one knot: a constant rate
    @test rain_depth(RainfallSeries([0.0], [5mmh]), 10.0, 20.0) ≈ 50mmh
    @test_throws ArgumentError RainfallSeries([0.0, 0.0], [1.0, 1.0])
    @test_throws ArgumentError RainfallSeries([0.0, 1.0], [1.0, -1.0])
end

# rain series files (mm/h): one per format
const RAIN = joinpath(DIR, "storm.rain")
write(RAIN, "# storm (this first line is skipped, as LISFLOOD-FP does)\n4 minutes\n0 0\n36 5\n36 10\n0 20\n")
const BDY = joinpath(DIR, "rain.bdy")
write(BDY, "rain file\nlight\n2 seconds\n1 0\n1 3600\nheavy\n3 hours\n0 0\n50 0.1\n0 0.2\n")
const CSV = joinpath(DIR, "rain.csv")
write(CSV, "t_s,mm_h\n0,0\n300,36\n600,36\n1200,0\n")

_want("D2") && @testset "D2 — series readers, FILE[:NAME]" begin
    r = read_rainfall_series(RAIN)
    @test r.t_s == [0.0, 300.0, 600.0, 1200.0] && r.rate ≈ [0, 36, 36, 0] ./ 3.6e6
    c = read_rainfall_series(CSV)
    @test c.t_s == r.t_s && c.rate == r.rate
    @test_throws ErrorException read_rainfall_series(BDY)               # two series: choose one
    h = read_rainfall_series(BDY; series = "heavy")
    @test h.t_s ≈ [0.0, 360.0, 720.0] && h.rate ≈ [0, 50, 0] ./ 3.6e6 && h.name == "heavy"
    @test_throws ErrorException read_rainfall_series(BDY; series = "none")
    @test FO.split_file_spec("rain.bdy:heavy") == ("rain.bdy", "heavy")
    @test FO.split_file_spec("D:/x/rain.bdy") == ("D:/x/rain.bdy", nothing)
    @test FO.split_file_spec("D:\\x\\rain.bdy:S1") == ("D:\\x\\rain.bdy", "S1")
    @test FO.split_file_spec("C:rain.bdy") == ("C:rain.bdy", nothing)
    @test FO.split_file_spec("rain.nc") == ("rain.nc", nothing)
end

const BASE = ["--meshgen-cartesian", AOI, "--dx", "25", "--meshout", MESH, "--flow-model", "standard",
              "--closed-boundaries", "--sim-duration", "1500", "--dt-max", "7", "--output-interval", "300"]
_summary(p) = FO.run_info(p)["summary"]

_want("D3") && @testset "D3 — --rainfall-series: exact volume, both source orders, record, rerun" begin
    _run([BASE; ["--rainfall-series", RAIN, "--output", joinpath(DIR, "s_pre.h5")]])
    base = ["--meshload", MESH, "--flow-model", "standard", "--closed-boundaries",
            "--sim-duration", "1500", "--dt-max", "7", "--output-interval", "300"]
    _run([base; ["--rainfall-series", RAIN, "--source-order", "post", "--output", joinpath(DIR, "s_post.h5")]])
    r = read_rainfall_series(RAIN)
    for f in ("s_pre.h5", "s_post.h5")
        p = joinpath(DIR, f)
        s = _summary(p)
        area = sum(FO.cell_area(p))
        exact = rain_depth(r, 0.0, 1500.0) * area           # the series' integral over the run
        @test s["vol_added_m3"] ≈ exact rtol = 1e-12
        @test s["vol_applied_m3"] ≈ exact rtol = 1e-12      # what the steps added: the same
        @test abs(s["conservation_error_m3"]) < 1e-9 * exact
        @test abs(s["mass_balance_error_m3"]) < 1e-9 * exact
        @test sum(FO.read_frame(p, "volume")) ≈ exact rtol = 1e-12
        ri = FO.run_info(p)
        @test ri["options"]["rainfall_series"] == RAIN && ri["options"]["rainfall_series_name"] === nothing
        @test any(i -> i["flag"] == "--rainfall-series" && i["embedded"], ri["inputs"])
    end
    # a .bdy series by name, and --rerun with the file gone
    O = joinpath(DIR, "s_bdy.h5")
    _run([base; ["--rainfall-series", "$BDY:heavy", "--output", O]])
    h = read_rainfall_series(BDY; series = "heavy")
    @test _summary(O)["vol_added_m3"] ≈ rain_depth(h, 0.0, 1500.0) * sum(FO.cell_area(O)) rtol = 1e-12
    mv(BDY, BDY * ".away"); mv(MESH, MESH * ".away")
    O2 = joinpath(DIR, "s_bdy_rerun.h5")
    _run(["--rerun", O, "--output", O2])
    @test _same_results(O, O2)
    mv(BDY * ".away", BDY); mv(MESH * ".away", MESH)
    # a constant series is the --rainfall run, bit for bit (sources before and after)
    K = joinpath(DIR, "const.csv"); write(K, "0,40\n")
    for so in ("pre", "post")
        a = joinpath(DIR, "c_rate_$so.h5"); b = joinpath(DIR, "c_series_$so.h5")
        _run([base; ["--rainfall", "40", "--source-order", so, "--output", a]])
        _run([base; ["--rainfall-series", K, "--source-order", so, "--output", b]])
        @test _same_results(a, b)
        @test _summary(a)["vol_applied_m3"] == _summary(b)["vol_applied_m3"]
    end
    @test_throws ArgumentError _quiet(() -> run_flood_model(; mesh_source = (:load, MESH, nothing),
        rainfall_rate = 1e-6, rainfall_series = RAIN))
end

# ── device path ─────────────────────────────────────────────────────────────
const _R = A5Grid._EARTH_R
_deg(m) = rad2deg(m / _R)
const CMESH = _quiet(() -> generate_cartesian_mesh_bounds(0.0, 0.0, 20.5 * _deg(25.0), 20.5 * _deg(25.0), 25.0;
                                                           lat_ref = 0.0))
function _dstate(method)
    m = deepcopy(CMESH)
    x = [c.center_lon for c in m.cells]
    m.static_vars["elevation"] = 2.0 .* (x .- minimum(x)) ./ (maximum(x) - minimum(x))
    opts = method isa SWEFlow ? (;) : scheme_options(:recommended, :standard)
    s = _quiet(() -> initialise_flow_model(m, method; manning_n = 0.03, opts...))
    fill!(s.ghost_cell_bc, Closed)
    return m, s
end
function _drun(method, backend, rain; so = :pre, T = 900.0)
    m, s = _dstate(method)
    tl = TimingLog()
    _quiet(() -> run_simulation!(s, m, T, 10.0, nothing, :none; method, backend, rainfall = rain,
                                 source_order = so, timing = tl))
    return s, tl
end

_want("D4") && @testset "D4 — device path (ka-cpu): series" begin
    r = read_rainfall_series(RAIN)
    for (so, meth) in ((:pre, StandardFlow()), (:post, StandardFlow()), (:pre, SWEFlow()))
        a, ta = _drun(meth, CPUThreads(), r; so)
        b, tb = _drun(meth, KADevice(KernelAbstractions.CPU()), r; so)
        @test isequal(a.volume, b.volume) && isequal(a.water_depth, b.water_depth)
        @test ta.vol_applied == tb.vol_applied
        @test ta.vol_added ≈ rain_depth(r, 0.0, 900.0) * sum(a.cell_area) rtol = 1e-12
        @test abs(ta.vol_applied - ta.vol_added) < 1e-10 * ta.vol_added
        @test abs(sum(a.volume) - ta.vol_applied) < 1e-9 * ta.vol_applied
    end
    c, tc = _drun(StandardFlow(), KADevice(KernelAbstractions.CPU(); precision = Float32), r)
    # Float32: the rain on the Float64 areas (WP D; on Float32 areas until then, 1e-6 the bar)
    @test abs(sum(c.volume) - tc.vol_applied) < 1e-12 * tc.vol_applied
end

# ── gridded rain ────────────────────────────────────────────────────────────
import NCDatasets
const CMESH_FILE = joinpath(DIR, "cmesh.parquet")
save_mesh_geoparquet(CMESH, CMESH_FILE)

"""A netCDF rain file on a UTM 31N (EPSG:32631) grid of `dx` m pixels, cell
centres from (x0, y0); `layers` nx × ny × nt (row 1 = north unless `ascending`)."""
function _write_rain_nc(path, x0, y0, dx, layers, times; units = "mm", ascending = false,
                        tunits = "hours", fill = nothing, dims = (:x, :y))
    nx, ny, nt = size(layers)
    xs = [x0 + dx * (i - 1) for i in 1:nx]
    ys = [y0 - dx * (j - 1) for j in 1:ny]                       # north → south
    data = Float32.(layers)
    if ascending
        ys = reverse(ys); data = data[:, end:-1:1, :]
    end
    NCDatasets.NCDataset(path, "c") do ds
        ds.attrib["crs"] = "EPSG:32631"
        NCDatasets.defVar(ds, "time", Float64.(times), ("time",); attrib = ["units" => tunits])
        NCDatasets.defVar(ds, "x", xs, ("x",); attrib = ["units" => "m"])
        NCDatasets.defVar(ds, "y", ys, ("y",); attrib = ["units" => "m"])
        att = Pair{String,Any}["units" => units]
        fill === nothing || push!(att, "_FillValue" => Float32(fill))
        if dims == (:x, :y)
            NCDatasets.defVar(ds, "rain", data, ("x", "y", "time"); attrib = att)
        else                                                     # (time, y, x) as CF tools write
            NCDatasets.defVar(ds, "rain", permutedims(data, (3, 2, 1)), ("time", "y", "x"); attrib = att)
        end
    end
    return path
end

# the mesh is ~512 m square from (lon 0, lat 0): UTM 31N x ≈ 166 021 … 166 534, y ≈ 0 … 509
const GX0, GY0 = 165_955.0, 595.0
_layers(nx, ny, nt; seed = 1) = [Float64(mod(37i + 101j + 53k * seed, 97)) / 10 for i in 1:nx, j in 1:ny, k in 1:nt]

_want("D5a") && @testset "D5a — gridded rain: conventions, intervals, conservation" begin
    @test rain_convention("mm").quantity === :depth_per_interval && rain_convention("mm").to_si == 1e-3
    @test rain_convention("mm/h").quantity === :rate && rain_convention("kg m-2 s-1").to_si == 1e-3
    @test_throws ErrorException rain_convention("furlongs")
    @test_throws ErrorException rain_convention("m"; quantity = :depth_since_reference)   # hook
    @test_throws ErrorException rain_convention("mm"; time_stamp = :interval_end)          # hook
    @test rain_interval_lengths([0.0, 600.0, 1500.0]) == [600.0, 900.0, 900.0]

    times = [0.0, 0.1, 0.25]                                     # hours: 6 min, 9 min, then held
    L = _layers(70, 65, 3)                                       # 10 m pixels, the mesh inside
    p1 = _write_rain_nc(joinpath(DIR, "r10.nc"), GX0, GY0, 10.0, L, times)
    p2 = _write_rain_nc(joinpath(DIR, "r10_asc.nc"), GX0, GY0, 10.0, L, times; ascending = true,
                        dims = (:t, :y, :x), tunits = "minutes since 2021-07-14 18:00")
    # minutes: the same times in another unit
    NCDatasets.NCDataset(p2, "a") do ds; ds["time"][:] = times .* 60; end
    s1 = NetCDFRainSource(p1); s2 = NetCDFRainSource(p2)
    @test s1.starts == [0.0, 360.0, 900.0] && s2.starts == s1.starts
    @test s1.variable == "rain" && s1.nx == 70 && s1.ny == 65 && !s1.flip_y && s2.flip_y
    @test rain_grid_rates(s1, 2) == rain_grid_rates(s2, 2)       # any dimension order, y either way
    @test rain_grid_rates(s1, 1)[3, 4] ≈ L[3, 4, 1] * 1e-3 / 360 rtol = 1e-6
    @test rain_grid_rates(s1, 3)[3, 4] ≈ L[3, 4, 3] * 1e-3 / 540 rtol = 1e-6   # the last: over the one before

    m, s = _dstate(StandardFlow())
    g = _quiet(() -> RainfallGrid(s1, m, s.cell_area; path = p1))
    @test g.n_dry == 0
    cov = A5Grid.pixel_coverage(g.W)
    for k in 1:3
        # the raster's rain over the mesh (Σ_p r_p·|pixel_p ∩ mesh|) is what the cells get
        @test g.Q[k] ≈ sum(rain_grid_rates(s1, k) .* cov) rtol = 1e-12
        r = _rain_cells!(g, k)
        @test sum(r .* s.cell_area) ≈ g.Q[k] rtol = 1e-14
    end
    @test sum(cov) ≈ sum(g.W.cell_area) rtol = 1e-12            # the raster covers the whole mesh
    # analytic in t: interval lookup, cumulative input, step volumes
    @test rain_interval(g, 0.0) == 1 && rain_interval(g, 359.9) == 1 && rain_interval(g, 360.0) == 2 &&
          rain_interval(g, 5000.0) == 3
    @test rain_cumulative_volume(g, s.cell_area, 1200.0) ≈ g.Q[1] * 360 + g.Q[2] * 540 + g.Q[3] * 300 rtol = 1e-14
    @test rain_step_volume(g, 350.0, 20.0, 0.0) ≈ g.Q[1] * 10 + g.Q[2] * 10 rtol = 1e-14
    # a uniform field: every cell gets the depth (its area in the raster's CRS over its own)
    U = fill(6.0, 70, 65, 2)
    gu = _quiet(() -> RainfallGrid(NetCDFRainSource(_write_rain_nc(joinpath(DIR, "u.nc"), GX0, GY0, 10.0, U,
                                                                   [0.0, 1.0])), m, s.cell_area))
    @test gu.Q[1] ≈ 6e-3 / 3600 * sum(gu.W.cell_area) rtol = 1e-12
    @test gu.Q[1] ≈ 6e-3 / 3600 * sum(s.cell_area) rtol = 5e-3
    # big pixels (60 m), part of the mesh outside the raster, nodata pixels: no rain there
    B = _layers(6, 12, 2); B[2, 3, :] .= -999
    pb = _write_rain_nc(joinpath(DIR, "r60.nc"), GX0 + 200, GY0, 60.0, B, [0.0, 1.0]; fill = -999)
    gb = @test_logs (:warn, r"outside the rain raster") (:warn, r"partly covered") match_mode = :any RainfallGrid(
        NetCDFRainSource(pb), m, s.cell_area)
    @test gb.n_dry > 0
    covb = A5Grid.pixel_coverage(gb.W)
    @test gb.Q[1] ≈ sum(x -> isfinite(x[1]) ? x[1] * x[2] : 0.0, zip(rain_grid_rates(gb.src, 1), covb)) rtol = 1e-12
    @test count(==(0.0), _rain_cells!(gb, 1)) >= gb.n_dry
end

_want("D5b") && @testset "D5b — --rainfall-grid runs: exact volume, device, rerun" begin
    times = [0.0, 0.1, 0.25]
    p = _write_rain_nc(joinpath(DIR, "run.nc"), GX0, GY0, 10.0, _layers(70, 65, 3; seed = 2), times)
    base = ["--meshload", CMESH_FILE, "--flow-model", "standard", "--closed-boundaries",
            "--sim-duration", "1200", "--dt-max", "7", "--output-interval", "300"]
    outs = Dict{String,String}()
    for (lab, extra) in (("pre", String[]), ("post", ["--source-order", "post"]),
                         ("ka", ["--backend", "ka-cpu"]), ("ka32", ["--backend", "ka-cpu", "--precision", "float32"]))
        o = joinpath(DIR, "g_$lab.h5"); outs[lab] = o
        _run([base; ["--rainfall-grid", "$p:rain"]; extra; ["--output", o]])
        sm = _summary(o)
        ri = FO.run_info(o)
        @test ri["options"]["rainfall_grid"] == p && ri["options"]["rainfall_grid_var"] == "rain"
        @test any(i -> i["flag"] == "--rainfall-grid", ri["inputs"])
        tol = 1e-11                          # Float32 too (WP D: gridded rates and areas in Float64; was 1e-6)
        @test abs(sm["vol_applied_m3"] - sm["vol_added_m3"]) < 1e-11 * sm["vol_added_m3"]
        @test abs(sm["conservation_error_m3"]) < tol * sm["vol_added_m3"]
        @test abs(sm["mass_balance_error_m3"]) < tol * sm["vol_added_m3"]
    end
    @test _summary(outs["pre"])["vol_added_m3"] == _summary(outs["post"])["vol_added_m3"]
    @test _same_results(outs["pre"], outs["ka"])                 # device path on the CPU, bit for bit
    mv(p, p * ".away")
    O2 = joinpath(DIR, "g_rerun.h5")
    _run(["--rerun", outs["post"], "--output", O2])
    @test _same_results(outs["post"], O2)
    mv(p * ".away", p)
end

# ── rain on a wet start (--start-depth) ─────────────────────────────────────
_want("D6") && @testset "D6 — --start-depth with --rainfall-series and --rainfall-grid" begin
    # a bed sloping west → east (0 … 2 m), the depth raster in lon/lat with half-cell
    # pixels, one pixel beyond the mesh on every side; a pool at the low (west) end
    m = deepcopy(CMESH)
    x = [c.center_lon for c in m.cells]
    m.static_vars["elevation"] = 2.0 .* (x .- minimum(x)) ./ (maximum(x) - minimum(x))
    wmesh = joinpath(DIR, "wet.parquet")
    save_mesh_geoparquet(m, wmesh)
    e = 20.5 * _deg(25.0); px = _deg(12.5)
    n = ceil(Int, e / px) + 2
    gt = [-px, px, 0.0, e + px, 0.0, -px]
    d = [max(0.0, 0.8 - 2.0 * ((i - 0.5) * px - px) / e) + 0.01 * mod(i + 3j, 5) for i in 1:n, j in 1:n]
    tif = joinpath(DIR, "wet_depth.tif")
    ArchGDAL.create(tif; driver = ArchGDAL.getdriver("GTiff"), width = n, height = n, nbands = 1,
                    dtype = Float64) do ds
        ArchGDAL.setgeotransform!(ds, gt)
        ArchGDAL.setproj!(ds, ArchGDAL.toWKT(ArchGDAL.importEPSG(4326)))
        ArchGDAL.write!(ds, d, 1)
    end
    nc = _write_rain_nc(joinpath(DIR, "wet_rain.nc"), GX0, GY0, 10.0, _layers(70, 65, 3; seed = 3),
                        [0.0, 0.1, 0.25])
    rain = joinpath(DIR, "wet.rain"); cp(RAIN, rain)
    base = ["--meshload", wmesh, "--flow-model", "standard", "--closed-boundaries",
            "--sim-duration", "1200", "--dt-max", "7", "--output-interval", "300"]
    for (lab, rflags, extra) in (("series", ["--rainfall-series", rain], String[]),
                                 ("grid", ["--rainfall-grid", "$nc:rain"], ["--source-order", "post"]))
        o = joinpath(DIR, "wet_$lab.h5"); dry = joinpath(DIR, "dry_$lab.h5")
        _run([base; rflags; extra; ["--start-depth", tif, "--output", o]])
        _run([base; rflags; extra; ["--output", dry]])
        s = _summary(o); sd = _summary(dry)
        v0 = s["vol_initial_m3"]
        # the start: /initial, the frame at t = 0 (before any rain), the summary
        V0 = FO.read_initial(o)
        @test V0 !== nothing && v0 > 0
        @test sum(V0) ≈ v0 rtol = 1e-13                              # (file vs simulation order)
        @test FO.initial_info(o)["vol_initial_m3"] == v0
        @test FO.frame_times(o)[1] == 0.0 && FO.frame_times(o)[end] == 1200.0
        @test FO.read_frame(o, "volume", 1) == V0
        @test FO.frame_times(dry)[1] > 0 && FO.read_initial(dry) === nothing && sd["vol_initial_m3"] == 0.0
        # the rain input does not depend on the start; the steps add it exactly
        @test s["vol_added_m3"] == sd["vol_added_m3"] > 0
        lab == "series" &&
            @test s["vol_added_m3"] ≈ rain_depth(read_rainfall_series(rain), 0.0, 1200.0) * sum(FO.cell_area(o)) rtol = 1e-12
        @test abs(s["vol_applied_m3"] - s["vol_added_m3"]) < 1e-11 * s["vol_added_m3"]
        # the mass balance closes, the initial volume included (closed domain: nothing removed)
        total = v0 + s["vol_added_m3"]
        @test s["vol_removed_m3"] == 0.0
        @test abs(s["mass_balance_error_m3"]) < 1e-9 * total
        @test abs(s["conservation_error_m3"]) < 1e-9 * total
        @test s["mass_balance_error_m3"] == v0 + s["vol_added_m3"] - s["vol_domain_m3"] - s["vol_removed_m3"]
        @test s["vol_domain_m3"] ≈ sum(FO.read_frame(o, "volume")) rtol = 1e-12
        @test s["vol_domain_m3"] ≈ total rtol = 1e-12
        # both inputs in the run record; --rerun with every input file gone
        ri = FO.run_info(o)
        @test ri["options"]["start_depth"] == tif
        @test any(i -> i["flag"] == "--start-depth" && i["embedded"], ri["inputs"])
        @test any(i -> i["flag"] == rflags[1], ri["inputs"])
        moved = (tif, wmesh, lab == "series" ? rain : nc)
        foreach(f -> mv(f, f * ".away"), moved)
        R = joinpath(DIR, "wet_$(lab)_rerun.h5")
        try
            _run(["--rerun", o, "--output", R])
        finally
            foreach(f -> mv(f * ".away", f), moved)
        end
        @test _same_results(o, R)
        @test FO.read_initial(R) == V0
        @test _summary(R)["mass_balance_error_m3"] == s["mass_balance_error_m3"]
    end
end

# ── units and interpolation in time (--rainfall-units, --rainfall-interp) ───
# a series starting after t = 0 (none before it with step; the first value held
# with linear), the last value held to the end of the run (1200 s)
const S7 = joinpath(DIR, "s7.csv")
write(S7, "t_s,value\n120,6\n420,30\n900,10\n")
const MMH = 1 / 3_600_000
# ∫ over [0, 1200] s (mm/h · s, or mm): by hand
const S7_LINEAR = 6 * 120 + (6 + 30) / 2 * 300 + (30 + 10) / 2 * 480 + 10 * 300       # mm/h·s
const S7_STEP   = 6 * 300 + 30 * 480 + 10 * 300                                       # mm/h·s
const S7_DEPTH  = 6 + 30 + 10 * 300 / 480                                             # mm (last over 480 s, held)
# grid layers at 0, 360, 900 s; Q per layer (m³/s): ∫ over [0, 1200] s by hand
_grid_linear(Q) = 360 * (Q[1] + Q[2]) / 2 + 540 * (Q[2] + Q[3]) / 2 + 300 * Q[3]
_grid_step(Q)   = 360 * Q[1] + 540 * Q[2] + 300 * Q[3]

# the pre-0.11.2 gridded step (one cached interval), for the bit-for-bit check
function _old_grid_apply!(vol, area, g, t, dt)
    a, b = t, t + dt
    n = length(g.starts)
    k = max(searchsortedlast(g.starts, a), 1)
    while k <= n
        lo = max(a, g.starts[k]); hi = k < n ? min(b, g.starts[k+1]) : b
        if hi > lo
            I = A5Grid.cell_integrals(g.W, rain_grid_rates(g.src, k))
            rate = [g.area[i] > 0.0 ? I[i] / g.area[i] : 0.0 for i in eachindex(I)]
            for i in eachindex(vol)
                vol[i] += rate[i] * (hi - lo) * area[i]
            end
        end
        (k < n && g.starts[k+1] < b) || break
        k += 1
    end
end
function _old_grid_step_volume(g, t, dt)
    v = 0.0; a, b = t, t + dt; n = length(g.starts)
    k = max(searchsortedlast(g.starts, a), 1)
    while k <= n
        lo = max(a, g.starts[k]); hi = k < n ? min(b, g.starts[k+1]) : b
        hi > lo && (v += g.Q[k] * (hi - lo))
        (k < n && g.starts[k+1] < b) || break
        k += 1
    end
    return v
end
_steps(T; seed = 1) = (x = 0.37 * seed; t = 0.0; out = Tuple{Float64,Float64}[];
    while t < T; x = mod(x * 7.31 + 0.17, 1.0); dt = min(1.0 + 40x, T - t); push!(out, (t, dt)); t += dt; end; out)

_want("D7a") && @testset "D7a — units and interpolation: conventions, exact integrals, refusals" begin
    # conventions: the defaults, depth + linear refused with a clear message
    @test rain_interp(:rate, nothing) === :linear && rain_interp(:depth_per_interval, nothing) === :step
    @test rain_interp(:rate, :step) === :step && rain_interp(:depth_per_interval, :step) === :step
    err = try rain_interp(:depth_per_interval, :linear; what = "X"); "" catch e; sprint(showerror, e) end
    @test occursin("--rainfall-interp linear", err) && occursin("depths per interval", err) &&
          occursin("--rainfall-units", err)
    @test_throws ArgumentError rain_interp(:rate, :cubic)
    @test rain_convention("mm/h").to_si == 1 / 3_600_000 && rain_convention("mm/h").per == 3_600_000.0
    @test rain_convention("mm").to_si == 1e-3 && rain_convention("m").to_si == 1.0 &&
          rain_convention("kg m-2 s-1").to_si == 1e-3 && rain_convention("m/s").to_si == 1.0

    # the series default: mm/h, linear — the rates as before 0.11.2, bit for bit
    v = [6.0, 30.0, 10.0]
    r0 = read_rainfall_series(S7)
    @test r0.interp === :linear && r0.quantity === :rate && r0.rate == v ./ 3_600_000.0
    @test read_rainfall_series(S7; units = "mm/h", interp = :linear).rate == r0.rate
    @test rain_depth(r0, 0.0, 1200.0) ≈ S7_LINEAR * MMH rtol = 1e-14
    # rates, step: none before the first time, the last held
    rs = read_rainfall_series(S7; interp = :step)
    @test rs.interp === :step && rain_rate(rs, 100.0) == 0.0 && rain_rate(rs, 420.0) == 30 / 3_600_000 &&
          rain_rate(rs, 5000.0) == 10 / 3_600_000
    @test rain_depth(rs, 0.0, 1200.0) ≈ S7_STEP * MMH rtol = 1e-14
    @test rain_depth(rs, 400.0, 440.0) ≈ (20 * 6 + 20 * 30) * MMH rtol = 1e-14
    # depths per interval (LISFLOOD-FP's dynamic rain): the depth over each interval, spread
    rd = read_rainfall_series(S7; units = "mm")
    @test rd.interp === :step && rd.quantity === :depth_per_interval
    @test rd.rate ≈ [6e-3 / 300, 30e-3 / 480, 10e-3 / 480] rtol = 1e-15
    @test rain_depth(rd, 0.0, 1200.0) ≈ S7_DEPTH * 1e-3 rtol = 1e-14
    @test rain_depth(rd, 120.0, 420.0) ≈ 6e-3 rtol = 1e-14
    @test rain_depth(rd, 420.0, 900.0) ≈ 30e-3 rtol = 1e-14
    @test rain_depth(read_rainfall_series(S7; units = "m"), 0.0, 1200.0) ≈ S7_DEPTH rtol = 1e-14
    @test rain_depth(read_rainfall_series(S7; units = "mm/s"), 0.0, 1200.0) ≈ S7_LINEAR * 1e-3 rtol = 1e-14
    # any partition of the run adds up to the total (every mode)
    for r in (r0, rs, rd), seed in 1:2
        @test sum(rain_depth(r, t, t + dt) for (t, dt) in _steps(1200.0; seed)) ≈ rain_depth(r, 0.0, 1200.0) rtol = 1e-13
    end
    # refused: depths with linear, unknown units, one depth
    @test_throws ArgumentError read_rainfall_series(S7; units = "mm", interp = :linear)
    @test_throws ErrorException read_rainfall_series(S7; units = "furlongs")
    one = joinpath(DIR, "one.csv"); write(one, "0,5\n")
    @test_throws ErrorException read_rainfall_series(one; units = "mm")
    @test rain_depth(read_rainfall_series(one; interp = :step), 0.0, 10.0) ≈ 50MMH

    # grids: a rate file (mm/h) read as rates (linear, step) and as depths (--rainfall-units mm)
    times = [0.0, 0.1, 0.25]
    L = _layers(70, 65, 3; seed = 4)
    p = _write_rain_nc(joinpath(DIR, "rate7.nc"), GX0, GY0, 10.0, L, times; units = "mm/h")
    m, s = _dstate(StandardFlow())
    gl = _quiet(() -> RainfallGrid(NetCDFRainSource(p), m, s.cell_area))
    gs = _quiet(() -> RainfallGrid(NetCDFRainSource(p), m, s.cell_area; interp = :step))
    gd = _quiet(() -> RainfallGrid(NetCDFRainSource(p; units = "mm"), m, s.cell_area))
    @test gl.interp === :linear && gs.interp === :step && gd.interp === :step
    @test gl.Q == gs.Q                                           # the same layers, the same mapping
    @test rain_cumulative_volume(gl, s.cell_area, 1200.0) ≈ _grid_linear(gl.Q) rtol = 1e-14
    @test rain_cumulative_volume(gs, s.cell_area, 1200.0) ≈ _grid_step(gs.Q) rtol = 1e-14
    @test gd.Q ≈ gs.Q .* 3600 ./ [360, 540, 540] rtol = 1e-12  # mm over the interval, not mm/h
    @test rain_cumulative_volume(gd, s.cell_area, 1200.0) ≈ _grid_step(gd.Q) rtol = 1e-14
    # linear before the first layer: the first held (a file starting at 0.05 h)
    pl = _write_rain_nc(joinpath(DIR, "rate7_late.nc"), GX0, GY0, 10.0, L, times .+ 0.05; units = "mm/h")
    gll = _quiet(() -> RainfallGrid(NetCDFRainSource(pl), m, s.cell_area))
    @test rain_cumulative_volume(gll, s.cell_area, 180.0) ≈ 180 * gll.Q[1] rtol = 1e-14
    gsl = _quiet(() -> RainfallGrid(NetCDFRainSource(pl), m, s.cell_area; interp = :step))
    @test rain_cumulative_volume(gsl, s.cell_area, 180.0) == 0.0
    # refused: depths with linear (from the file's units, or --rainfall-units)
    pd = _write_rain_nc(joinpath(DIR, "depth7.nc"), GX0, GY0, 10.0, L, times)
    @test_throws ArgumentError RainfallGrid(NetCDFRainSource(pd), m, s.cell_area; interp = :linear)
    @test_throws ArgumentError RainfallGrid(NetCDFRainSource(p; units = "mm"), m, s.cell_area; interp = :linear)

    # stepping the cells: per cell, the exact integral of the blend of the layers' cell
    # rates (linear), and the pre-0.11.2 code bit for bit (step)
    R = [copy(_rain_cells!(gl, k)) for k in 1:3]
    for (g, exact) in ((gl, (R[1] .+ R[2]) ./ 2 .* 360 .+ (R[2] .+ R[3]) ./ 2 .* 540 .+ R[3] .* 300),
                       (gs, R[1] .* 360 .+ R[2] .* 540 .+ R[3] .* 300))
        _, st = _dstate(StandardFlow())
        fill!(st.volume, 0.0)
        vapp = 0.0
        for (t, dt) in _steps(1200.0)
            _apply_rain!(st, g, t, dt)
            vapp += rain_step_volume(g, t, dt, 0.0)
        end
        @test st.volume ≈ exact .* st.cell_area rtol = 1e-12
        @test vapp ≈ rain_cumulative_volume(g, st.cell_area, 1200.0) rtol = 1e-13
    end
    # linear: the rate at an instant is the blend of the two bracketing layers
    _, st = _dstate(StandardFlow()); fill!(st.volume, 0.0)
    _apply_rain!(st, gl, 450.0, 1e-3)                            # θ = (450 − 360) / 540
    @test st.volume ./ st.cell_area ./ 1e-3 ≈ R[2] .+ (R[3] .- R[2]) .* (90.0005 / 540) rtol = 1e-9
    # step = the pre-0.11.2 gridded code, bit for bit (volumes and the accounting)
    _, sa = _dstate(StandardFlow()); _, sb = _dstate(StandardFlow())
    gs2 = _quiet(() -> RainfallGrid(NetCDFRainSource(p), m, sa.cell_area; interp = :step))
    for (t, dt) in [_steps(1200.0; seed = 2); [(1200.0, 300.0)]]
        _apply_rain!(sa, gs2, t, dt)
        _old_grid_apply!(sb.volume, sb.cell_area, gs2, t, dt)
        @test rain_step_volume(gs2, t, dt, 0.0) == _old_grid_step_volume(gs2, t, dt)
    end
    @test sa.volume == sb.volume

    # run_flood_model refuses the bad combinations before any work
    rf(; kw...) = _quiet(() -> run_flood_model(; mesh_source = (:load, CMESH_FILE, nothing), kw...))
    @test_throws ArgumentError rf(rainfall_units = "mm")                          # no series / grid
    @test_throws ArgumentError rf(rainfall_rate = 1e-6, rainfall_interp = :step)  # constant rain
    @test_throws ArgumentError rf(rainfall_series = S7, rainfall_interp = :cubic)
    @test_throws ErrorException rf(rainfall_series = S7, rainfall_units = "furlongs")
    @test_throws ArgumentError rf(rainfall_series = S7, rainfall_units = "mm", rainfall_interp = :linear,
                                  sim_duration = 10.0)
    @test_throws ArgumentError rf(rainfall_grid = pd, rainfall_interp = :linear, sim_duration = 10.0)
end

_want("D7b") && @testset "D7b — every mode over a run: exact volume, device, record, rerun" begin
    times = [0.0, 0.1, 0.25]
    L = _layers(70, 65, 3; seed = 5)
    prate = _write_rain_nc(joinpath(DIR, "run7_rate.nc"), GX0, GY0, 10.0, L, times; units = "mm/h")
    pdep  = _write_rain_nc(joinpath(DIR, "run7_depth.nc"), GX0, GY0, 10.0, L, times)          # mm
    m, s = _dstate(StandardFlow())
    Qr = _quiet(() -> RainfallGrid(NetCDFRainSource(prate), m, s.cell_area)).Q
    Qd = _quiet(() -> RainfallGrid(NetCDFRainSource(pdep), m, s.cell_area)).Q
    base = ["--meshload", CMESH_FILE, "--flow-model", "standard", "--closed-boundaries",
            "--sim-duration", "1200", "--dt-max", "7", "--output-interval", "300"]
    A = sum(s.cell_area)
    cases = [
        ("series_linear", ["--rainfall-series", S7], S7_LINEAR * MMH * A, "linear", "rate"),
        ("series_step", ["--rainfall-series", S7, "--rainfall-interp", "step"], S7_STEP * MMH * A, "step", "rate"),
        ("series_depth", ["--rainfall-series", S7, "--rainfall-units", "mm"], S7_DEPTH * 1e-3 * A, "step",
         "depth_per_interval"),
        ("grid_linear", ["--rainfall-grid", prate], _grid_linear(Qr), "linear", "rate"),
        ("grid_step", ["--rainfall-grid", prate, "--rainfall-interp", "step"], _grid_step(Qr), "step", "rate"),
        ("grid_depth", ["--rainfall-grid", pdep], _grid_step(Qd), "step", "depth_per_interval"),
        # the unit overridden: the depth file read as rates (linear), the rate file as depths
        ("grid_depth_as_rate", ["--rainfall-grid", pdep, "--rainfall-units", "mm/h"], _grid_linear(Qr), "linear", "rate"),
        ("grid_rate_as_depth", ["--rainfall-grid", prate, "--rainfall-units", "mm"], _grid_step(Qd), "step",
         "depth_per_interval")]
    outs = Dict{String,String}()
    for (lab, flags, exact, interp, quantity) in cases
        o = joinpath(DIR, "m7_$lab.h5"); outs[lab] = o
        _run([base; flags; ["--output", o]])
        sm = _summary(o)
        @test sm["vol_added_m3"] ≈ exact rtol = 1e-11
        @test abs(sm["vol_applied_m3"] - sm["vol_added_m3"]) < 1e-11 * exact
        @test sum(FO.read_frame(o, "volume")) ≈ exact rtol = 1e-11
        @test abs(sm["mass_balance_error_m3"]) < 1e-9 * exact
        opts = FO.run_info(o)["options"]
        @test opts["rainfall_interp"] == interp && opts["rainfall_quantity"] == quantity
        @test opts["rainfall_units"] == (i = findfirst(==("--rainfall-units"), flags); i === nothing ? nothing : flags[i+1])
    end
    # the modes differ (the series and grid totals are not all the same by accident)
    @test length(unique(round(_summary(outs[l])["vol_added_m3"]; sigdigits = 8)
                        for l in ("series_linear", "series_step", "series_depth"))) == 3
    @test length(unique(round(_summary(outs[l])["vol_added_m3"]; sigdigits = 8)
                        for l in ("grid_linear", "grid_step", "grid_depth"))) == 3
    # the depth file read as mm/h is the rate file, bit for bit (the units attribute overridden)
    @test _same_results(outs["grid_linear"], outs["grid_depth_as_rate"])
    @test _same_results(outs["grid_depth"], outs["grid_rate_as_depth"])
    # gridded linear rates on the device path (ka-cpu) = CPU threads, bit for bit; Float32
    # conserves; both source orders give the same input
    o_ka = joinpath(DIR, "m7_grid_linear_ka.h5")
    _run([base; ["--rainfall-grid", prate, "--backend", "ka-cpu", "--output", o_ka]])
    @test _same_results(outs["grid_linear"], o_ka)
    o_32 = joinpath(DIR, "m7_grid_linear_ka32.h5")
    _run([base; ["--rainfall-grid", prate, "--backend", "ka-cpu", "--precision", "float32", "--output", o_32]])
    s32 = _summary(o_32)
    @test s32["vol_added_m3"] ≈ _grid_linear(Qr) rtol = 1e-11
    @test abs(s32["conservation_error_m3"]) < 1e-11 * s32["vol_added_m3"]   # (1e-6 until WP D)
    o_post = joinpath(DIR, "m7_grid_linear_post.h5")
    _run([base; ["--rainfall-grid", prate, "--source-order", "post", "--output", o_post]])
    @test _summary(o_post)["vol_added_m3"] == _summary(outs["grid_linear"])["vol_added_m3"]
    @test abs(_summary(o_post)["mass_balance_error_m3"]) < 1e-9 * _grid_linear(Qr)
    # --rerun, the input files gone: the flags replayed, the resolved interpolation pinned
    for lab in ("series_depth", "grid_linear", "grid_depth_as_rate")
        o = outs[lab]
        av = FO.rerun_argv(o; output = joinpath(DIR, "x.h5"))
        @test "--rainfall-interp" in av                          # given or pinned
        f = lab == "series_depth" ? S7 : lab == "grid_linear" ? prate : pdep
        mv(f, f * ".away")
        R = joinpath(DIR, "m7_$(lab)_rerun.h5")
        try
            _run(["--rerun", o, "--output", R])
        finally
            mv(f * ".away", f)
        end
        @test _same_results(o, R)
        @test FO.run_info(R)["options"]["rainfall_interp"] == FO.run_info(o)["options"]["rainfall_interp"]
    end
end
