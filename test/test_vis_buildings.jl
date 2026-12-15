# test/test_vis_buildings.jl — flooded buildings for the globe viewers
# (visualisation/viewer_buildings.jl, buildings_io.py, /api/buildings).
#
#   FLOODA5_NO_VIS=1 julia --project=. test/test_vis_buildings.jl

using Test, JSON3, HTTP
include(joinpath(@__DIR__, "..", "visualisation", "VisualisationServer.jl"))
const VS = VisualisationServer

# a regular grid of cell centres, spacing h (m), around (lon0, lat0)
function grid_centres(lon0, lat0, h, n)
    ky = 6_371_000.0 * π / 180; kx = ky * cosd(lat0)
    lon = Float64[]; lat = Float64[]
    for j in 0:n-1, i in 0:n-1
        push!(lon, lon0 + (i + 0.5) * h / kx); push!(lat, lat0 + (j + 0.5) * h / ky)
    end
    return lon, lat, kx, ky
end

# footprints JSON as buildings_io.py writes it, from rectangles in metres
function footprints_json(lon0, lat0, kx, ky, rects; ids = ["b$(k)" for k in eachindex(rects)])
    ring_b = Int[]; offs = [0]; lon = Float64[]; lat = Float64[]; clon = []; clat = []
    for (k, (x1, y1, x2, y2)) in enumerate(rects)
        for (x, y) in ((x1, y1), (x2, y1), (x2, y2), (x1, y2), (x1, y1))
            push!(lon, lon0 + x / kx); push!(lat, lat0 + y / ky)
        end
        push!(ring_b, k - 1); push!(offs, length(lon))
        push!(clon, lon0 + (x1 + x2) / 2 / kx); push!(clat, lat0 + (y1 + y2) / 2 / ky)
    end
    n = length(rects)
    return JSON3.write(Dict("crs" => "EPSG:2169", "n" => n, "feature_id" => ids, "name" => fill("", n),
        "class" => fill("house", n), "height_m" => fill(8.0, n), "ground_elev_m" => vcat([nothing], fill(300.0, n - 1)),
        "area_m2" => fill(100.0, n), "ring_building" => ring_b, "ring_offsets" => offs,
        "lon" => lon, "lat" => lat, "clon" => clon, "clat" => clat))
end

@testset "flooded buildings" begin
    lon0, lat0 = 6.09, 49.52
    lon, lat, kx, ky = grid_centres(lon0, lat0, 10.0, 20)          # 200 m × 200 m, 10 m cells
    cell(i, j) = j * 20 + i + 1                                       # centre at ((i+0.5)·10, (j+0.5)·10)
    rects = [(20.0, 20.0, 40.0, 40.0),     # centres (25,25) (35,25) (25,35) (35,35) inside; outline 5 m from them
             (101.0, 101.0, 104.0, 104.0), # small: no centre inside; nearest (105,105) by the outline (reach 5 m)
             (5000.0, 5000.0, 5010.0, 5010.0)]   # away from the mesh
    js = footprints_json(lon0, lat0, kx, ky, rects)

    @testset "read_footprints" begin
        fp = VS.read_footprints(JSON3.read(js))
        @test fp.feature_id == ["b1", "b2", "b3"] && fp.crs == "EPSG:2169"
        @test isnan(fp.ground[1]) && fp.ground[2] == 300.0                  # null → NaN
        @test fp.ring_off == [1, 6, 11, 16] && fp.ring_bldg == [1, 2, 3]    # 1-based
    end

    fp = VS.read_footprints(JSON3.read(js))
    @testset "building_cells" begin
        offs, cells = VS.building_cells(fp, lon, lat; reach = 1.0)        # inside only (outline 5 m away)
        @test cells[offs[1]:offs[2]-1] == sort([cell(2, 2), cell(3, 2), cell(2, 3), cell(3, 3)])
        @test cells[offs[2]:offs[3]-1] == [cell(10, 10)]                 # nearest to its point inside
        @test offs[4] == offs[3]                                          # away: none
        offs, cells = VS.building_cells(fp, lon, lat; reach = 6.0)          # centres 5 m outside the outline
        b1 = cells[offs[1]:offs[2]-1]
        @test length(b1) == 12 && cell(1, 2) in b1 && cell(4, 3) in b1   # 4 inside, 8 along the sides…
        @test cell(1, 1) ∉ b1 && cell(0, 0) ∉ b1                          # …not the corners (7.1 m)
        offs, cells = VS.building_cells(fp, lon, lat)                      # default: half the spacing (10 m)
        @test issubset([cell(2, 2), cell(3, 3)], cells[offs[1]:offs[2]-1]) && cell(0, 0) ∉ cells[offs[1]:offs[2]-1]
        @test cells[offs[2]:offs[3]-1] == [cell(10, 10)]
    end

    @testset "building_depths" begin
        offs, cells = VS.building_cells(fp, lon, lat; reach = 1.0)
        depth = [zeros(400), zeros(400), zeros(400)]
        depth[2][cell(3, 3)] = 0.4; depth[2][cell(2, 2)] = NaN; depth[3][cell(10, 10)] = 1.25
        D = VS.building_depths(k -> k == 1 ? nothing : depth[k], 3, offs, cells)
        @test size(D) == (3, 3) && eltype(D) == Float32
        @test all(isnan, D[:, 1])                                         # no frame
        @test D[1, 2] == 0.4f0 && D[2, 2] == 0 && isnan(D[3, 2])          # NaN cells skipped; no cells → NaN
        @test D[2, 3] == 1.25f0 && D[1, 3] == 0
    end

    @testset "/api/buildings" begin
        dir = mktempdir(); mkpath(joinpath(dir, "metadata"))
        write(joinpath(dir, "tileset.json"), "{}")
        write(joinpath(dir, "metadata", "features.parquet"), "not read: the cache is newer")
        sleep(1.1)                                                        # (file times to the second)
        write(joinpath(dir, "metadata", ".flooda5-buildings.json"), js)
        plain = mktempdir(); write(joinpath(plain, "tileset.json"), "{}")
        port = let s = HTTP.Sockets.listen(HTTP.Sockets.localhost, 0); p = Int(HTTP.Sockets.getsockname(s)[2]); close(s); p end
        viz = mktempdir(); mkpath(joinpath(viz, "viewer-common"))
        vis = VS.start(; port, viz_dir = viz, tiles = Dict("lux" => dir, "plain" => plain))
        try
            polys = [[[lon[i] - 1e-5, lat[i] - 1e-5], [lon[i] + 1e-5, lat[i] - 1e-5], [lon[i] + 1e-5, lat[i] + 1e-5]] for i in eachindex(lon)]
            VS.set_mesh!(vis, VS.encode_mesh(polys, string.(1:400), zeros(400), zeros(400); lon, lat))
            depth = [zeros(400), zeros(400)]; depth[2][cell(3, 3)] = 0.75
            VS.set_replay!(vis, [0.0, 60.0], ["water_depth"], (k, v) -> Float32.(depth[k]))
            get_(p) = HTTP.get("http://127.0.0.1:$port$p"; status_exception = false)
            info = JSON3.read(String(get_("/api/info").body))
            @test collect(info.buildings) == ["lux"]
            @test get_("/api/buildings/plain").status == 404
            @test get_("/api/buildings/nope").status == 404
            local r
            for _ in 1:100
                r = JSON3.read(String(get_("/api/buildings/lux").body))
                r.status == "computing" || break
                sleep(0.1)
            end
            @test r.status == "ready" && r.n == 3 && collect(r.feature_id) == ["b1", "b2", "b3"]
            @test collect(r.t) == [0.0, 60.0] && length(r.depth) == 6
            @test r.depth[4] == 0.75 && r.depth[5] == 0 && r.depth[6] === nothing   # frame 2: b1, b2, b3
            @test r.ground_elev_m[1] === nothing && r.n_cells[3] == 0
        finally
            VS.stop(vis)
        end
    end

    # buildings_io.py with the model's Python, when it has pyarrow, pyproj and shapely
    py = VS.buildings_python()
    ok = try success(VS._python_cmd(py, "-c", "import pyarrow, pyproj, shapely")) catch; false end
    @testset "buildings_io.py" begin
        if !ok
            @info "buildings_io.py: skipped ($py lacks pyarrow, pyproj or shapely)"
            @test_skip false
        else
            dir = mktempdir(); src = joinpath(dir, "features.parquet"); out = joinpath(dir, "b.json")
            # two features in EPSG:2169 (LUREF): a building (a 20 m square, one with a hole) and a tree
            mk = """
import sys, pyarrow as pa, pyarrow.parquet as pq, shapely, json
from pyproj import CRS
b = shapely.Polygon([(75000, 65000), (75020, 65000), (75020, 65020), (75000, 65020)],
                    holes=[[(75005, 65005), (75010, 65005), (75010, 65010), (75005, 65010)]])
m = shapely.MultiPolygon([shapely.box(75100, 65100, 75110, 65110), shapely.box(75120, 65100, 75130, 65110)])
t = shapely.Point(75050, 65050)
tab = pa.table({"feature_id": ["bldg:1", "bldg:2", "tree:1"], "feature_type": ["building", "building", "tree"],
                "name": ["Mairie", None, None], "class": ["civic", "house", "oak"], "height_m": [12.0, None, 9.0],
                "ground_elev_m": [280.5, 281.0, 282.0], "area_m2": [375.0, 200.0, 20.0],
                "geometry": [shapely.to_wkb(g) for g in (b, m, t)]})
geo = {"version": "1.0.0", "primary_column": "geometry",
       "columns": {"geometry": {"encoding": "WKB", "crs": CRS.from_epsg(2169).to_json_dict()}}}
tab = tab.replace_schema_metadata({b"geo": json.dumps(geo).encode()})
pq.write_table(tab, sys.argv[1])
"""
            mkfile = joinpath(dir, "mk.py"); write(mkfile, mk)
            run(VS._python_cmd(py, mkfile, src))
            run(VS._python_cmd(py, VS.BUILDINGS_SCRIPT, src, out))
            fp = VS.read_footprints(out)
            @test fp.feature_id == ["bldg:1", "bldg:2"] && fp.name == ["Mairie", ""] && fp.crs == "EPSG:2169"
            @test isnan(fp.height[2]) && fp.ground == [280.5, 281.0]
            @test fp.ring_bldg == [1, 2, 2] && length(fp.ring_off) == 4      # holes left out; multipolygon: 2 rings
            @test fp.ring_off[2] - fp.ring_off[1] == 5
            # LUREF (75000, 65000) is near 6.0937 E, 49.5143 N (PROJ, EPSG:2169 → 4326)
            @test 6.08 < fp.lon[1] < 6.11 && 49.50 < fp.lat[1] < 49.53
            # 20 m east is ~0.000277° at 49.5° N
            @test isapprox((fp.lon[2] - fp.lon[1]) * 6_371_000 * π / 180 * cosd(fp.lat[1]), 20; atol = 0.1)
            # load_footprints: the cache beside the parquet file
            tdir = mktempdir(); mkpath(joinpath(tdir, "metadata")); cp(src, joinpath(tdir, "metadata", "features.parquet"))
            fp2 = VS.load_footprints(tdir)
            @test fp2.feature_id == fp.feature_id && isfile(joinpath(tdir, "metadata", ".flooda5-buildings.json"))
            @test VS.load_footprints(mktempdir()) === nothing
        end
    end
end
