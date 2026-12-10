# test/test_crs_ops.jl
# --------------------
# One coordinate operation per CRS ↔ WGS 84 (0.13.0; mesh/CRSOps.jl).
# GDAL/PROJ choose the operation per point by area of use: for EPSG:2169
# (LUREF / Luxembourg TM) the datum shifts to WGS 84 cover lat 49.44–50.19,
# so south of 49.44°N PROJ fell back to a ballpark transformation (no datum
# shift, ~150 m off) and a raster straddling 49.44°N gave a mesh with a seam
# of stretched cells.
#
#   C1  a raster-aligned Cartesian mesh from an EPSG:2169 raster straddling
#       49.44°N is seamless: cell areas smooth row to row (the per-point
#       mesh's seam row reported, not asserted); a warning says the raster
#       reaches beyond the operation's area of use
#   C2  the mesh's cell centres go back to the pixel centres (round trip)
#   C3  a lon/lat mesh samples the raster where the pinned operation puts its
#       cells (a linear DEM, checked analytically); per point, the cells
#       south of 49.44° read pixels ~150 m off
#   C4  the pinned operation is PROJ's best for the extent: the same as
#       pyproj's TransformerGroup(...).transformers[0], to 1e-9°
#   C5  British National Grid: pinned == per point, to the bit, both ways,
#       with PROJ evaluating the pipeline (--crs-eval proj); to 1e-8 m with
#       the Julia evaluation (the default since 0.15.0; test_crs_eval.jl)
#   C6  WGS 84 itself: no transformation; EPSG:2169 and the raster's own WKT
#       share one operation; an extent wholly outside the datum shifts' areas
#       gets the nearest datum shift, not the ballpark
#   C7  records: mesh metadata `crs_operations`, kept through a GeoParquet
#       save/load and registered again on load; the mode's validation
#   C8  a run (friction raster in LUREF) records its operations in the run
#       record and /mesh; --rerun reproduces it; --crs-op per-point differs
#
#   FLOODA5_NO_VIS=1 julia --project=. test/test_crs_ops.jl

ENV["FLOODMODEL_INCLUDE_ONLY"] = "1"
include(joinpath(@__DIR__, "..", "FloodModel.jl"))
ENV["FLOODMODEL_INCLUDE_ONLY"] = ""

using Test, Logging, ArchGDAL, JSON3, PyCall

const DIR = mktempdir()
_quiet(f) = with_logger(f, SimpleLogger(stderr, Logging.Error))

# 50 × 60 pixels of 20 m in LUREF / Luxembourg TM, rows across 49.44°N
# (northing ≈ 56 140 at easting 74 000). The CRS as GeoTIFFs often carry it:
# EPSG:2169's definition under a name PROJ does not recognise (here that of
# the Alzette LiDAR DEM's horizontal CRS), so that PROJ cannot identify it
# with EPSG:2169 and its area of use — the case in which its per-point
# choice falls back to the ballpark south of 49.44°N. (Identified as
# EPSG:2169, PROJ extrapolates LUREF to WGS 84 there instead.)
const NX, NY, PX = 50, 60, 20.0
const X0, Y0 = 73_000.0, 56_700.0             # north-west corner
zfun(x, y) = 300.0 + 0.01 * (y - 55_000.0) + 0.002 * (x - 73_000.0)   # linear: bilinear is exact
const TIF = joinpath(DIR, "luref.tif")
ArchGDAL.create(TIF; driver = ArchGDAL.getdriver("GTiff"), width = NX, height = NY,
                nbands = 1, dtype = Float64) do ds
    ArchGDAL.setgeotransform!(ds, [X0, PX, 0.0, Y0, 0.0, -PX])
    wkt = replace(ArchGDAL.toWKT(ArchGDAL.importEPSG(2169)), r",AUTHORITY\[\"EPSG\",\"2169\"\]" => "",
                  "\"LUREF / Luxembourg TM\"" => "\"LUREF / Luxembourg TM + NG95 height\"")
    ArchGDAL.setproj!(ds, wkt)
    ArchGDAL.write!(ds, [zfun(X0 + (c - 0.5) * PX, Y0 - (r - 0.5) * PX) for c in 1:NX, r in 1:NY], 1)
end
const PROJ_WKT = ArchGDAL.read(ArchGDAL.getproj, TIF)

# mean cell area per row (south → north), from the polygons in lon/lat
function row_areas(m)
    a = [A5Grid._polygon_area_m2(c.boundary[1:end-1]) for c in m.cells]
    rows = [Int(parse(UInt64, c.id; base = 16) >> 32) for c in m.cells]
    return [sum(a[rows .== r]) / count(==(r), rows) for r in 0:(NY - 1)]
end

const SEAM = Ref(false)        # the per-point mesh has the seam (C1)
with_mode(f, mode) = (A5Grid.set_crs_op_mode!(mode); A5Grid.reset_crs_ops!();
                      try f() finally A5Grid.set_crs_op_mode!(""); A5Grid.reset_crs_ops!() end)

@testset "CRS operations (0.13.0)" begin

@testset "C1 seamless Cartesian mesh across 49.44°N" begin
    m = with_mode("pinned") do
        @test_logs (:warn, r"beyond the area of use.*LUREF to WGS 84"s) match_mode = :any min_level = Logging.Warn begin
            generate_cartesian_mesh_raster(TIF)
        end
    end
    lats = [c.center_lat for c in m.cells]
    @test minimum(lats) < 49.44 < maximum(lats)          # the raster straddles the edge
    ra = row_areas(m)
    jumps = abs.(diff(ra)) ./ ra[1:end-1]
    @test maximum(jumps) < 1e-5                            # no seam: areas smooth row to row
    @test maximum(ra) / minimum(ra) < 1.0001
    @test all(a -> abs(a / PX^2 - 1) < 0.01, ra)           # ≈ 400 m² (TM scale, sphere)
    mp = with_mode(() -> _quiet(() -> generate_cartesian_mesh_raster(TIF)), "per-point")
    rp = row_areas(mp)
    SEAM[] = maximum(rp) / minimum(rp) > 2
    SEAM[] || @warn "C1: this PROJ's per-point choice gives no seam on the test raster (the bug is not reproduced)"
    @info "C1: largest row-to-row area change: pinned $(round(maximum(jumps); sigdigits = 2)), " *
          "per point $(round(maximum(abs.(diff(rp)) ./ rp[1:end-1]); sigdigits = 2)) " *
          "(seam row $(argmax(rp) - 1) from the south, $(round(maximum(rp); digits = 0)) m²)"
    @test haskey(m.meta, "crs_operations") && !haskey(mp.meta, "crs_operations")
end

@testset "C2 round trip to the pixel centres" begin
    with_mode("pinned") do
        m = _quiet(() -> generate_cartesian_mesh_raster(TIF))
        xs, ys = from_wgs84!([c.center_lon for c in m.cells], [c.center_lat for c in m.cells], PROJ_WKT)
        cols = [(x - X0) / PX - 0.5 for x in xs]; rows = [(Y0 - y) / PX - 0.5 for y in ys]
        @test maximum(abs.(cols .- round.(cols))) < 1e-4         # ≲ 2 mm (the inverse's approximation)
        @test maximum(abs.(rows .- round.(rows))) < 1e-4
        # and the elevations are the pixels' own (the raster, not a resampling)
        @test m.static_vars["elevation"] ≈ [zfun(X0 + (round(cols[i]) + 0.5) * PX, Y0 - (round(rows[i]) + 0.5) * PX)
                                             for i in eachindex(xs)]
    end
end

@testset "C3 a lon/lat mesh samples the right pixels" begin
    lon0, lon1 = 6.0740, 6.0840; lat0, lat1 = 49.4360, 49.4440
    aoi = joinpath(DIR, "aoi.geojson")
    write(aoi, """{"type":"Polygon","coordinates":[[[$lon0,$lat0],[$lon1,$lat0],[$lon1,$lat1],[$lon0,$lat1],[$lon0,$lat0]]]}""")
    z = Dict{String,Vector{Float64}}()
    for mode in ("pinned", "per-point")
        z[mode] = with_mode(mode) do
            m = _quiet(() -> generate_cartesian_mesh(aoi, 40.0))
            _quiet(() -> sample_dem_centroid!(m, FileDEM(TIF)))
            m.static_vars["elevation"]
        end
    end
    m = _quiet(() -> generate_cartesian_mesh(aoi, 40.0))
    lats = [c.center_lat for c in m.cells]
    exact = with_mode("pinned") do
        xs, ys = _quiet(() -> from_wgs84!([c.center_lon for c in m.cells], copy(lats), "EPSG:2169"))
        zfun.(xs, ys)
    end
    ok = isfinite.(z["pinned"])
    @test count(ok) > 0.9 * length(ok)
    @test maximum(abs.(z["pinned"][ok] .- exact[ok])) < 1e-9
    south = ok .& (lats .< 49.4395); north = ok .& (lats .> 49.4405)
    @test count(south) > 0 && count(north) > 0
    # inside the area: PROJ's own choice — the same operation, evaluated in Julia
    # since 0.15.0 (--crs-eval julia; ≤ 4e-9 m from PROJ: test_crs_eval.jl)
    @test maximum(abs.(z["per-point"][north] .- z["pinned"][north])) < 1e-9
    south .&= isfinite.(z["per-point"])
    dz = abs.(z["per-point"][south] .- exact[south])
    SEAM[] && @test minimum(dz) > 0.5                           # ~117 m south × 0.01 + 105 m × 0.002
    @info "C3: per point, cells south of 49.44° read the raster $(round(minimum(dz); digits = 2))–" *
          "$(round(maximum(dz); digits = 2)) m off (the DEM rises 0.01 northwards, 0.002 eastwards)"
end

@testset "C4 the operation is PROJ's best (pyproj)" begin
    pyproj = pyimport("pyproj")
    with_mode("pinned") do
        box = (6.0, 49.40, 6.2, 49.50)
        e = _quiet(() -> pin_crs_op!("EPSG:2169", box))
        @test e isa CRSOp
        @test occursin("LUREF to WGS 84", e.name)
        @test e.area[2] ≈ 49.44
        aoi = pyproj.aoi.AreaOfInterest(box...)
        tg = pyproj.transformer.TransformerGroup("EPSG:2169", "EPSG:4326"; always_xy = true, area_of_interest = aoi)
        t = tg.transformers[1]
        xs = collect(range(70_000.0, 90_000.0; length = 41)); ys = collect(range(50_000.0, 70_000.0; length = 41))
        lo, la = A5Grid.to_wgs84!(copy(xs), copy(ys), "EPSG:2169")
        plo, pla = t.transform(xs, ys)
        @test maximum(abs.(lo .- plo)) < 1e-9 && maximum(abs.(la .- pla)) < 1e-9
        bx, by = A5Grid.from_wgs84!(copy(lo), copy(la), "EPSG:2169")
        qx, qy = t.transform(lo, la; direction = "INVERSE")
        @test maximum(abs.(bx .- qx)) < 1e-4 && maximum(abs.(by .- qy)) < 1e-4
        @test occursin("LUREF to WGS 84 (4)", e.name) && occursin("LUREF to WGS 84 (4)", String(t.description))
        # mesh/crs_ops.py (mesh_families.py import): the same operation, and a
        # record FloodModel.jl registers (a pipeline without its inverse)
        pushfirst!(PyVector(pyimport("sys")."path"), joinpath(@__DIR__, "..", "mesh"))
        co = pyimport("crs_ops"); gpd = pyimport("geopandas"); shp = pyimport("shapely")
        polys = [shp.box(x, y, x + 500.0, y + 500.0) for (x, y) in zip(xs[1:10], ys[1:10])]
        gdf = gpd.GeoDataFrame(geometry = polys, crs = "EPSG:2169")
        g2, rec = co.to_wgs84(gdf)
        @test rec["pipeline"] == e.pipeline
        v = [collect(c) for c in g2.geometry[1].exterior.coords]
        jx, jy = A5Grid.to_wgs84!(Float64[xs[1], xs[1] + 500.0], Float64[ys[1], ys[1]], "EPSG:2169")
        # (shapely's box: (maxx, miny), (maxx, maxy), (minx, maxy), (minx, miny), …)
        @test maximum(abs.([v[4][1] - jx[1], v[4][2] - jy[1], v[1][1] - jx[2], v[1][2] - jy[2]])) < 1e-12
        A5Grid.reset_crs_ops!()
        @test A5Grid.register_crs_ops!(JSON3.write([rec])) == 1
        @test crs_ops()[1].pipeline_inverse == ""
        bx2, by2 = A5Grid.from_wgs84!(copy(lo), copy(la), "EPSG:2169")
        @test maximum(abs.(bx2 .- qx)) < 1e-4 && maximum(abs.(by2 .- qy)) < 1e-4
        pm, _ = co.to_wgs84(gdf, "per-point")
        @test pm.crs.to_epsg() == 4326
    end
end

@testset "C5 British National Grid: unchanged to the bit (PROJ), to 1e-8 m (Julia)" begin
    xs = 330_000 .+ 40_000 .* rand(5000); ys = 540_000 .+ 30_000 .* rand(5000)
    wkt = ArchGDAL.toWKT(ArchGDAL.importEPSG(27700))
    for crs in ("EPSG:27700", wkt), ev in ("proj", "julia")
        A5Grid.set_crs_eval_mode!(ev)          # (0.15.0: who evaluates the pinned pipeline)
        a = with_mode(() -> to_wgs84!(copy(xs), copy(ys), crs), "per-point")
        b = with_mode(() -> _quiet(() -> to_wgs84!(copy(xs), copy(ys), crs)), "pinned")
        ia = with_mode(() -> from_wgs84!(copy(a[1]), copy(a[2]), crs), "per-point")
        ib = with_mode(() -> _quiet(() -> from_wgs84!(copy(a[1]), copy(a[2]), crs)), "pinned")
        if ev == "proj"
            @test a == b
            @test ia == ib
        else
            @test maximum(abs, a[1] .- b[1]) < 1e-8 / 70_000 && maximum(abs, a[2] .- b[2]) < 1e-8 / 110_000
            @test maximum(abs, ia[1] .- ib[1]) < 1e-8 && maximum(abs, ia[2] .- ib[2]) < 1e-8
        end
    end
    A5Grid.set_crs_eval_mode!("")
end

@testset "C6 WGS 84 itself; one operation per CRS" begin
    with_mode("pinned") do
        lo = 6 .+ rand(50); la = 49 .+ rand(50)
        w4 = ArchGDAL.toWKT(ArchGDAL.importEPSG(4326))
        @test from_wgs84!(copy(lo), copy(la), w4) == (lo, la)
        @test to_wgs84!(copy(lo), copy(la), "EPSG:4326") == (lo, la)
        @test isempty(crs_ops())
        _quiet(() -> to_wgs84!([74_000.0], [56_000.0], PROJ_WKT))
        _quiet(() -> to_wgs84!([74_000.0], [56_000.0], "EPSG:2169"))
        @test length(crs_ops()) == 1
        # an extent wholly outside every LUREF datum shift's area: PROJ's first
        # choice there is the ballpark; the nearest datum shift is used instead
        A5Grid.reset_crs_ops!()
        e = @test_logs (:warn, r"beyond the area of use"s) match_mode = :any min_level = Logging.Warn begin
            pin_crs_op!("EPSG:2169", (6.0, 49.30, 6.1, 49.40))
        end
        @test occursin("LUREF to WGS 84", e.name) && !occursin(r"(?i)ballpark", e.name)
    end
end

@testset "C7 records: mesh metadata, save/load, mode" begin
    with_mode("pinned") do
        m = _quiet(() -> generate_cartesian_mesh_raster(TIF))
        rec = JSON3.read(m.meta["crs_operations"])
        @test length(rec) == 1
        @test occursin("+proj=pipeline", rec[1]["pipeline"]) && occursin("+proj=pipeline", rec[1]["pipeline_inverse"])
        @test rec[1]["area_of_use"][2] ≈ 49.44
        p = joinpath(DIR, "m.parquet")
        _quiet(() -> save_mesh(m, p))
        A5Grid.reset_crs_ops!()
        m2 = _quiet(() -> load_mesh_geoparquet(p))
        @test m2.meta["crs_operations"] == m.meta["crs_operations"]
        ops = crs_ops()
        @test length(ops) == 1 && ops[1].pipeline == rec[1]["pipeline"]
        # reused, not chosen again, for another extent (warned beyond its area)
        @test _quiet(() -> pin_crs_op!("EPSG:2169", (6.2, 49.3, 6.3, 49.35))).pipeline == rec[1]["pipeline"]
        @test length(crs_ops()) == 1
    end
    @test_throws ArgumentError A5Grid.set_crs_op_mode!("best")
    withenv("FLOODA5_CRS_OP" => "per-point") do
        @test A5Grid.crs_op_mode() == "per-point"
    end
    @test A5Grid.crs_op_mode() == "pinned"
    @test "--crs-op" ∉ FO._BOOL_FLAGS && "--crs-op" ∉ FO._DROP_FLAGS     # a run option, kept for --rerun
end

@testset "C8 a run records its operations; --rerun uses them" begin
    # a lon/lat mesh run with a friction raster in the straddling LUREF CRS
    aoi = joinpath(DIR, "aoi8.geojson")
    write(aoi, """{"type":"Polygon","coordinates":[[[6.0740,49.4360],[6.0840,49.4360],[6.0840,49.4440],[6.0740,49.4440],[6.0740,49.4360]]]}""")
    nt = joinpath(DIR, "n.tif")
    ArchGDAL.create(nt; driver = ArchGDAL.getdriver("GTiff"), width = NX, height = NY, nbands = 1, dtype = Float64) do ds
        ArchGDAL.setgeotransform!(ds, [X0, PX, 0.0, Y0, 0.0, -PX])
        ArchGDAL.setproj!(ds, PROJ_WKT)
        ArchGDAL.write!(ds, [0.02 + 0.0005 * r for c in 1:NX, r in 1:NY], 1)
    end
    run!(args) = with_logger(NullLogger()) do
        redirect_stdout(devnull) do
            main(copy(args))
        end
    end
    o1 = joinpath(DIR, "c8.h5"); o2 = joinpath(DIR, "c8_rerun.h5")
    run!(["--meshgen-cartesian", aoi, "--dx", "40", "--flow-model", "standard", "--rainfall", "40",
          "--friction", nt, "--sim-duration", "120", "--output", o1, "--output-interval", "60"])
    ri = FO.run_info(o1)
    rec = JSON3.read(ri["crs_operations"])
    @test length(rec) == 1 && occursin("LUREF to WGS 84", rec[1]["operation"])
    @test ri["options"]["crs_op"] == "pinned"
    @test JSON3.read(FO.mesh_info(o1)["crs_operations"])[1]["pipeline"] == rec[1]["pipeline"]
    run!(["--rerun", o1, "--output", o2])
    @test FO.read_mesh_var(o1, "manning_n") == FO.read_mesh_var(o2, "manning_n")
    @test FO.frame_times(o1) == FO.frame_times(o2) &&
          all(v -> isequal(FO.read_var(o1, v), FO.read_var(o2, v)), FO.frame_vars(o1))
    @test FO.run_info(o2)["crs_operations"] == ri["crs_operations"]
    # per point: the cells south of 49.44° read another n
    o3 = joinpath(DIR, "c8_pp.h5")
    run!(["--meshgen-cartesian", aoi, "--dx", "40", "--flow-model", "standard", "--rainfall", "40",
          "--friction", nt, "--sim-duration", "120", "--output", o3, "--output-interval", "60",
          "--crs-op", "per-point"])
    A5Grid.set_crs_op_mode!("")
    @test FO.run_info(o3)["options"]["crs_op"] == "per-point" && FO.run_info(o3)["crs_operations"] == "[]"
    n1 = FO.read_mesh_var(o1, "manning_n"); n3 = FO.read_mesh_var(o3, "manning_n")
    @test count(n1 .!= n3) > 0
end

end
