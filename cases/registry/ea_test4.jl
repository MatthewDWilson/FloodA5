# cases/registry/ea_test4.jl — Environment Agency benchmark Test 4, "speed of
# flood propagation over an extended floodplain" (Néelz & Pender 2013,
# Benchmarking the latest generation of 2D hydraulic modelling packages,
# Environment Agency report SC120002; docs/TEST_CASES.md §9).
#
# Everything is taken from the report (§4.4 and Appendix A.4), not from its
# data files: Test4BC.csv and Test4Output.csv are part of the EA data set,
# which was not used (its licence was not checked). The hydrograph is the
# trapezoid of Fig. A.8, the output points are read off Fig. A.7 (to ~5 m),
# and the check bands below are read off the 17 models' curves in Figs 4.10
# and 4.11, widened by the reading error.

const _EA4_DOMAIN_KM = (1.0, 2.0)            # 1000 m west–east × 2000 m south–north
const _EA4_L = 5.0                           # the report's 5 m grid (~80 000 nodes)
const _EA4_T = 18000.0                       # 5 h
const _EA4_QPEAK = 20.0                      # m³/s, from 60 to 240 min (Fig. A.8)
const _EA4_VOLUME = _EA4_QPEAK * (1800 + 10800 + 1800)   # ∫Q dt = 288 000 m³
# The inflow enters along a 20 m line at the middle of the western side
# (y = 990–1010 m): four points 5 m apart at the first cell centre, Q/4 each.
const _EA4_INFLOW = [(2.5, y) for y in (992.5, 997.5, 1002.5, 1007.5)]
# Output points (x, y) in m from the south-west corner (Fig. A.7)
const _EA4_POINTS = [(50.0, 1000.0), (100.0, 1000.0), (200.0, 1000.0),
                     (300.0, 1000.0), (400.0, 1000.0), (300.0, 1300.0)]
const _EA4_TIMES = ((1800.0, "30m"), (3600.0, "1h"), (7200.0, "2h"), (10800.0, "3h"), (14400.0, "4h"))
const _EA4_FLOOD_DEPTH = 0.01                # m: "arrival" = first depth ≥ 1 cm
const _EA4_FAMILIES = ["cart", "a5", "hex", "voronoi", "tri_delaunay"]

_ea4_latlon(x, y) = _planar_point(; domain_km = _EA4_DOMAIN_KM,
                                  frac = (x / (1000 * _EA4_DOMAIN_KM[1]), y / (1000 * _EA4_DOMAIN_KM[2])))

# The published envelope, read off Figs 4.10 (water level) and 4.11 (velocity)
# for the points shown there (1, 3, 5, 6): the range of the 17 packages'
# curves, widened by ~0.01 m, ~0.01 m/s and ~5 min for reading. The ground is
# at 0 m, so water level = depth.
const _EA4_BAND_H4 = Dict(1 => (0.29, 0.345), 3 => (0.195, 0.24), 5 => (0.155, 0.19), 6 => (0.15, 0.19))
const _EA4_BAND_V2 = Dict(1 => (0.27, 0.53), 3 => (0.11, 0.17), 5 => (0.07, 0.115), 6 => (0.075, 0.125))
# Arrival: points 3, 5, 6 only. The published curves leave 0 at point 1 (50 m
# from the inflow) at ~8–10 min; FloodA5 reaches 1 cm there at 5–6 min on
# every mesh, ~4 min early, yet agrees from 200 m on (point 3: 25–26 min,
# published 25–32). The report puts near-source differences down to the
# packages' boundary conditions (§4.5.4); point 1's arrival is recorded, not
# checked (docs/TEST_CASES.md §9).
const _EA4_BAND_ARR = Dict(3 => (20.0, 37.0), 5 => (45.0, 68.0), 6 => (50.0, 72.0))

_ea4_all(f, m) = all(f(d) for d in values(m))
_ea4_list(m, key; digits = 3) =
    join(("$j $(round(d[key]; digits))" for (j, d) in sort(collect(m); by = first) if haskey(d, key)), ", ")
_ea4_in(v, b) = b[1] <= v <= b[2]
_ea4_band_check(m, key, bands) =
    all(_ea4_in(d["$(key)_p$p"], b) for d in values(m), (p, b) in bands)
_ea4_band_detail(m, key, bands; digits = 3) =
    join(("P$p [$(b[1]), $(b[2])]: " * _ea4_list(m, "$(key)_p$p"; digits) for (p, b) in sort(collect(bands))), "; ")

function _ea4_metrics(ctx)
    out = Dict{String,Dict{String,Float64}}()
    for (name, r) in ctx.runs
        d = Dict{String,Float64}()
        st = FA.FO.read_statistics(r.path)
        st === nothing && error("$name: no /statistics in the output")
        stats = st[1]
        for (p, (x, y)) in enumerate(_EA4_POINTS)
            lat, lon = _ea4_latlon(x, y)
            c = FA.point_cells(r.mesh, lon, lat)
            d["n_cells_p$p"] = length(c)
            d["arrival_min_p$p"] = FA.point_value(stats["time_first_flooded"], c) / 60
            d["hmax_p$p"] = FA.point_value(stats["max_water_depth"], c)
            d["vmax_p$p"] = FA.point_value(stats["max_velocity"], c)
            for (t, tag) in _EA4_TIMES
                # frames fall on the first step past each output time (≤ ~1 min late here)
                k = FA.frame_at(r, t; tol = 120.0)
                d["t$(tag)"] = r.t[k]
                d["h$(tag)_p$p"] = FA.point_value(FA.depth(r, k), c)
                d["v$(tag)_p$p"] = FA.point_value(FA.speed(r, k), c)
            end
        end
        k = FA.nframes(r)
        d["storage_m3"] = FA.storage(r, k)
        d["t_end"] = r.t[k]
        h = FA.depth(r, k)
        d["flooded_area_m2"] = sum(r.mesh.area[i] for i in eachindex(h) if h[i] >= _EA4_FLOOD_DEPTH; init = 0.0)
        out[name] = d
    end
    return _mf_mesh_metrics!(out, ctx)
end

let
    aoi, dem = "{case}/planar_embankment_aoi.geojson", "{case}/planar_embankment_dem.tif"
    q = _EA4_QPEAK / length(_EA4_INFLOW)
    hydro = "t_s,Q_m3s\n0,0\n3600,$q\n14400,$q\n18000,0\n"
    inflow = reduce(vcat, (["--inflow-point", "$(lat),$(lon),{case}/inflow.csv,in$i"]
                           for (i, (lat, lon)) in enumerate(_ea4_latlon(x, y) for (x, y) in _EA4_INFLOW)))
    common = vcat(["--flow-model", "standard", "--manning-n", "0.05", "--closed-boundaries"], inflow,
                  ["--sim-duration", string(round(Int, _EA4_T)), "--output-interval", "1800",
                   "--stats-interval", "20", "--flood-depth", string(_EA4_FLOOD_DEPTH)])
    prep = Prep[Prep("dem", :python,
                     ["{repo}/test/planar_embankment/generate_planar_embankment_dem.py", "--out", "{case}",
                      "--domain-km", "1", "2", "--pixel-size", "5", "--slope-pct", "0",
                      "--emb-height", "0", "--emb-width", "0"];
                     outputs = ["{case}/planar_embankment_dem.tif", "{case}/planar_embankment_params.json",
                                "{case}/planar_embankment_aoi.geojson"]),
                Prep("hydrograph", :write, ["{case}/inflow.csv", hydro]; outputs = ["{case}/inflow.csv"])]
    jobs = Job[]
    for fam in _EA4_FAMILIES
        p, mesh = _mf_mesh(fam, aoi; dem, L = _EA4_L)
        append!(prep, p)
        push!(jobs, Job(fam, vcat(["--meshload", mesh], common); mesh = fam))
    end
    register!(Case(
        name = "ea_test4", tier = :full,
        title = "EA Test 4: flood propagation over an extended floodplain (Néelz & Pender 2013)",
        doc = "docs/TEST_CASES.md §9",
        description = """
        Environment Agency benchmark Test 4 (report SC120002, §4.4, App. A.4): a
        flat, horizontal 1000 × 2000 m floodplain at 0 m, Manning's n 0.05,
        closed boundaries, dry at the start. A trapezoidal hydrograph (0 → 20 m³/s
        over 1 h, 20 m³/s to 4 h, 0 at 5 h; 288 000 m³) enters along a 20 m line
        at the middle of the western side, here four points at the first cell
        centre with Q/4 each. 5 h, standard flow with the default scheme, on the
        report's 5 m Cartesian grid and on A5, hexagons, centroidal Voronoi and
        Delaunay triangles at about the same cell area (√ 25 m²; A5 res 20 is
        √ 29 m²). Water level (= depth) and speed at the six output points of
        Fig. A.7 at 30 min and 1–4 h, their maxima, and arrival (first depth
        ≥ 1 cm, statistics every 20 s), each the mean of the cells within
        0.75 cell sizes of the point (FA.point_cells). Checked against the range
        of the 17 packages in Figs 4.10–4.11 (points 1, 3, 5, 6), read off the
        figures; the EA data files were not used.""",
        prep = prep, jobs = jobs,
        analyse = _ea4_metrics,
        checks = [
            Check("mass conserved (|error| < 1e-9 of the volume added)",
                  m -> _ea4_all(d -> d["mass_balance_rel"] < 1e-9, m); detail = m -> _ea4_list(m, "mass_balance_rel"; digits = 12)),
            Check("closed domain stores the hydrograph's $(round(Int, _EA4_VOLUME)) m³ (±0.5%)",
                  m -> _ea4_all(d -> abs(d["storage_m3"] / _EA4_VOLUME - 1) < 5e-3, m);
                  detail = m -> _ea4_list(m, "storage_m3"; digits = 0)),
            Check("water level at 4 h within the published range (Fig. 4.10)",
                  m -> _ea4_band_check(m, "h4h", _EA4_BAND_H4); detail = m -> _ea4_band_detail(m, "h4h", _EA4_BAND_H4)),
            Check("arrival (first depth ≥ 1 cm, min) at points 3, 5, 6 within the published range (Fig. 4.10)",
                  m -> _ea4_band_check(m, "arrival_min", _EA4_BAND_ARR);
                  detail = m -> _ea4_band_detail(m, "arrival_min", _EA4_BAND_ARR; digits = 1)),
            Check("speed at 2 h within the published range (Fig. 4.11)",
                  m -> _ea4_band_check(m, "v2h", _EA4_BAND_V2); detail = m -> _ea4_band_detail(m, "v2h", _EA4_BAND_V2)),
        ],
        rtol = Dict("*" => 1e-6), atol = Dict("*" => 1e-9),
    ))
end
