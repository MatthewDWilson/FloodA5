# test/test_vis_osm.jl — OpenStreetMap buildings for the globe viewers
# (visualisation/viewer_osm.jl, /api/osm-buildings): parsing Overpass answers,
# the area's tiles and queries, the cache, retries, the answer and the route.
# No network: the Overpass answers are fixtures (test/fixtures/overpass_carlisle_sample.json,
# a few buildings of Carlisle, © OpenStreetMap contributors, ODbL) or made here.
#
#   FLOODA5_NO_VIS=1 julia --project=. test/test_vis_osm.jl

using Test, JSON3, HTTP, Dates
include(joinpath(@__DIR__, "..", "visualisation", "VisualisationServer.jl"))
const VS = VisualisationServer

const KY = 6_371_000.0 * π / 180

# an Overpass element: a way with a closed rectangle (metres from lon0, lat0)
function way_rect(id, lon0, lat0, x1, y1, x2, y2; tags = Dict("building" => "yes"), close = true)
    kx = KY * cosd(lat0)
    pts = [(x1, y1), (x2, y1), (x2, y2), (x1, y2)]
    close && push!(pts, (x1, y1))
    Dict("type" => "way", "id" => id, "tags" => tags,
         "geometry" => [Dict("lat" => lat0 + y / KY, "lon" => lon0 + x / kx) for (x, y) in pts])
end
geom(lon0, lat0, pts) = (kx = KY * cosd(lat0); [Dict("lat" => lat0 + y / KY, "lon" => lon0 + x / kx) for (x, y) in pts])
elements(v) = JSON3.read(JSON3.write(Dict("elements" => v)))[:elements]

@testset "OpenStreetMap buildings" begin
    @testset "tags: height, levels, name" begin
        @test VS.osm_length("12") == 12 && VS.osm_length("12.5 m") == 12.5 && VS.osm_length("12,5") == 12.5
        @test VS.osm_length("40 ft") ≈ 12.192 && VS.osm_length("40'") ≈ 12.192 && VS.osm_length("40'6\"") ≈ 12.3444
        @test VS.osm_length("10;12") == 10 && VS.osm_length("12 metres") == 12
        @test isnan(VS.osm_length("tall")) && isnan(VS.osm_length("")) && isnan(VS.osm_length(nothing))
        @test VS.osm_levels("2.5") == 2.5 && VS.osm_levels("3;4") == 3 && isnan(VS.osm_levels("many"))
        @test VS.osm_height(Dict("height" => "15 m", "building:levels" => "2")) == (15.0, "height")
        @test VS.osm_height(Dict("height" => "?", "building:levels" => "2")) == (6.0, "levels")
        @test VS.osm_height(Dict("building:levels" => "0")) == (VS.OSM_DEFAULT_HEIGHT, "default")
        @test VS.osm_height(Dict{String,String}()) == (VS.OSM_DEFAULT_HEIGHT, "default")
        # absurd tags (anyone can edit OSM) count as missing: no huge extrusions in the viewers
        @test VS.osm_height(Dict("height" => "7000")) == (VS.OSM_DEFAULT_HEIGHT, "default")
        @test VS.osm_height(Dict("height" => "7000", "building:levels" => "4")) == (12.0, "levels")
        @test VS.osm_height(Dict("building:levels" => "1e100")) == (VS.OSM_DEFAULT_HEIGHT, "default")
        @test VS.osm_height(Dict("building:levels" => "250")) == (VS.OSM_DEFAULT_HEIGHT, "default")
        @test VS.osm_height(Dict("height" => "1000")) == (1000.0, "height")
        @test VS.osm_height(Dict("building:levels" => "200")) == (600.0, "levels")
        @test VS.osm_name(Dict("name" => "Town Hall", "addr:street" => "X")) == "Town Hall"
        @test VS.osm_name(Dict("addr:housenumber" => "12", "addr:street" => "Long Lane")) == "12 Long Lane"
        @test VS.osm_name(Dict{String,String}()) == ""
    end

    @testset "rings from ways" begin
        a = (0.0, 0.0); b = (1.0, 0.0); c = (1.0, 1.0); d = (0.0, 1.0)
        r = VS.osm_join_rings([[a, b, c, d, a]])
        @test r == [[a, b, c, d, a]]
        r = VS.osm_join_rings([[a, b], [c, b], [c, d, a]])            # joined end to end, one reversed
        @test length(r) == 1 && r[1][1] == r[1][end] && length(r[1]) == 5 && Set(r[1]) == Set([a, b, c, d])
        r = VS.osm_join_rings([[b, c], [a, b], [d, a], [c, d]])       # in any order
        @test length(r) == 1 && length(r[1]) == 5
        @test isempty(VS.osm_join_rings([[a, b, c]]))                  # does not close
        @test isempty(VS.osm_join_rings([[a, b, a]]))                  # fewer than 3 corners
    end

    @testset "point inside" begin
        # a U: its centroid is in the gap
        U = [(0.0, 0.0), (3.0, 0.0), (3.0, 3.0), (2.0, 3.0), (2.0, 1.0), (1.0, 1.0), (1.0, 3.0), (0.0, 3.0), (0.0, 0.0)]
        p = VS.osm_point_inside(U)
        @test VS._inside(first.(U), last.(U), p...)
        sq = [(0.0, 0.0), (2.0, 0.0), (2.0, 2.0), (0.0, 2.0), (0.0, 0.0)]
        @test all(VS.osm_point_inside(sq) .≈ (1.0, 1.0))
    end

    lon0, lat0 = -2.94, 54.89
    @testset "osm_buildings" begin
        els = elements([
            way_rect(1, lon0, lat0, 0, 0, 20, 20; tags = Dict("building" => "house", "building:levels" => "2", "name" => "A")),
            way_rect(2, lon0, lat0, 50, 0, 60, 10; tags = Dict("building" => "no")),                 # not a building
            way_rect(3, lon0, lat0, 70, 0, 80, 10; tags = Dict("highway" => "residential")),         # not a building
            way_rect(4, lon0, lat0, 90, 0, 95, 5; close = false),                                    # not closed
            Dict("type" => "way", "id" => 5, "tags" => Dict("building" => "yes"),
                 "geometry" => [nothing, Dict("lat" => lat0, "lon" => lon0)]),                       # a missing point
            way_rect(1, lon0, lat0, 0, 0, 20, 20),                                                   # a repeat
            # a multipolygon: two outer squares (one from two open ways), a hole in the first
            Dict("type" => "relation", "id" => 7, "tags" => Dict("building" => "school", "type" => "multipolygon", "height" => "12"),
                 "members" => [
                     Dict("type" => "way", "ref" => 71, "role" => "outer", "geometry" => geom(lon0, lat0, [(100, 0), (120, 0), (120, 20)])),
                     Dict("type" => "way", "ref" => 72, "role" => "outer", "geometry" => geom(lon0, lat0, [(100, 0), (100, 20), (120, 20)])),
                     Dict("type" => "way", "ref" => 73, "role" => "inner", "geometry" => geom(lon0, lat0, [(105, 5), (110, 5), (110, 10), (105, 10), (105, 5)])),
                     Dict("type" => "way", "ref" => 74, "role" => "outer", "geometry" => geom(lon0, lat0, [(200, 0), (210, 0), (210, 10), (200, 10), (200, 0)])),
                     Dict("type" => "node", "ref" => 75, "role" => "label", "lat" => lat0, "lon" => lon0)]),
            # a relation that is not a multipolygon (type=building): left to its parts
            Dict("type" => "relation", "id" => 8, "tags" => Dict("building" => "yes", "type" => "building"), "members" => []),
        ])
        ob = VS.osm_buildings(els)
        f = ob.fp
        @test f.feature_id == ["osm:way/1", "osm:relation/7"] && f.name == ["A", ""] && f.class == ["house", "school"]
        @test f.height == [6.0, 12.0] && ob.height_source == ["levels", "height"] && all(isnan, f.ground)
        @test f.crs == "EPSG:4326"
        @test isapprox(f.area[1], 400; rtol = 1e-3) && isapprox(f.area[2], 400 - 25 + 100; rtol = 1e-3)
        @test f.ring_bldg == [1, 2, 2] && diff(f.ring_off) == [5, 5, 5]               # exterior rings only
        @test ob.rings_bldg == [1, 2, 2, 2] && ob.rings_inner == [false, false, false, true]   # the hole after its outer
        @test ob.rlon[ob.rings_off[3]] ≈ lon0 + 100 / (KY * cosd(lat0))                      # (the joined square)
        # the point inside: building 1's centre; building 2's in its larger square, beside the hole
        kx = KY * cosd(lat0)
        @test isapprox((f.clon[1] - lon0) * kx, 10; atol = 0.01) && isapprox((f.clat[1] - lat0) * KY, 10; atol = 0.01)
        @test 100 < (f.clon[2] - lon0) * kx < 120
        sub = VS.osm_subset(ob, [2])
        @test sub.fp.feature_id == ["osm:relation/7"] && sub.rings_bldg == [1, 1, 1] && sub.rings_inner == [false, false, true]
        @test sub.fp.ring_bldg == [1, 1] && length(sub.rlon) == 15 && sub.rings_off == [1, 6, 11, 16]
    end

    @testset "a real answer (Carlisle)" begin
        j = JSON3.read(read(joinpath(@__DIR__, "fixtures", "overpass_carlisle_sample.json"), String))
        ob = VS.osm_buildings(j[:elements])
        f = ob.fp
        @test length(f.feature_id) == 9 && f.feature_id[1:3] == ["osm:relation/13803550", "osm:relation/15925704", "osm:way/333559278"]
        @test count(==("osm:relation/13803550"), f.feature_id[f.ring_bldg]) == 1     # four open ways, one ring
        b2 = findall(==(2), ob.rings_bldg)
        @test ob.rings_inner[b2] == [false, true]                                      # a retail block with a courtyard
        @test f.height[3] == 6.0 && ob.height_source[3] == "levels"                   # building:levels = 2
        @test f.name[4] == "The Lodge" && ob.height_source[4] == "levels" && f.height[4] == 3.0
        @test all(h -> h == "default", ob.height_source[5:end]) && f.height[5] == VS.OSM_DEFAULT_HEIGHT
        @test all(a -> a > 10, f.area)
        for b in eachindex(f.feature_id)                                               # each point inside its footprint
            rs = findall(==(b), f.ring_bldg)
            @test any(r -> VS._inside(f.lon[f.ring_off[r]:f.ring_off[r+1]-1], f.lat[f.ring_off[r]:f.ring_off[r+1]-1], f.clon[b], f.clat[b]), rs)
        end
    end

    @testset "tiles, boxes, query" begin
        d = VS.OSM_TILE_DEG
        lon = [-2.9355, -2.9345, -2.9255, -2.95, 0.0]; lat = [54.8955, 54.8955, 54.8955, 54.8955, 0.0]
        wet = [true, true, true, false, false]
        t = VS.osm_tiles(lon, lat, wet; margin = 10.0)
        @test t == [(-294, 5489), (-293, 5489)]                                       # two cells share a tile
        t2 = VS.osm_tiles([-2.93001], [54.8955], [true]; margin = 100.0)              # near a tile edge: both sides
        @test t2 == [(-294, 5489), (-293, 5489)]
        @test VS.osm_tile(-2.9355, 54.8955) == (-294, 5489)
        tiles = [(1, 5), (2, 5), (3, 5), (7, 5), (2, 6)]
        @test VS.osm_boxes(tiles) == [(5d, 1d, 6d, 4d), (5d, 7d, 6d, 8d), (6d, 2d, 7d, 3d)]
        q = VS.overpass_query([(54.89, -2.94, 54.9, -2.93)]; timeout = 60)
        @test startswith(q, "[out:json][timeout:60];(")
        @test occursin("way[\"building\"][\"building\"!=\"no\"](54.89,-2.94,54.9,-2.93);", q)
        @test occursin("relation[\"building\"][\"type\"=\"multipolygon\"](54.89,-2.94,54.9,-2.93);", q)
        @test endswith(q, ".w out tags geom qt;.r out body geom qt;")
        @test VS.osm_groups(collect(1:5), 2) == [[1, 2], [3, 4], [5]]
        @test isapprox(VS._tiles_area([(0, 0)]), 1.2364; atol = 1e-3)                # 0.01° × 0.01° at the equator, km²
    end

    @testset "cache" begin
        dir = mktempdir()
        body = Vector{UInt8}(JSON3.write(Dict("osm3s" => Dict("timestamp_osm_base" => "2026-12-01T00:00:00Z"),
                                              "elements" => [way_rect(1, lon0, lat0, 0, 0, 10, 10)])))
        j = JSON3.read(body)
        e1 = VS.osm_cache_write(dir, [(1, 1), (2, 1)], body, j, "https://example.org/api/interpreter")
        @test e1 !== nothing && isfile(e1.path) && read(e1.path) == body && e1.base == "2026-12-01T00:00:00Z"
        e2 = VS.osm_cache_write(dir, [(3, 1)], body, j, "https://example.org/api/interpreter")
        es = VS.osm_cache_entries(dir)
        @test length(es) == 2
        use, miss = VS.osm_cache_plan([(1, 1), (2, 1), (3, 1), (4, 1)], es)
        @test length(use) == 2 && miss == [(4, 1)] && use[1].tiles == Set([(1, 1), (2, 1)])
        use, miss = VS.osm_cache_plan([(2, 1)], es)
        @test length(use) == 1 && isempty(miss)
        use, miss = VS.osm_cache_plan([(9, 9)], es)
        @test isempty(use) && miss == [(9, 9)]
        # expired entries are not used, and are deleted
        later = Dates.now(Dates.UTC) + Dates.Day(VS.OSM_CACHE_DAYS + 1)
        @test isempty(VS.osm_cache_entries(dir; now = later)) && isempty(readdir(dir))
        @test isempty(VS.osm_cache_entries(joinpath(dir, "none")))
    end

    @testset "cache: unique temporary files, unreadable answers downloaded again" begin
        dir = mktempdir()
        body = Vector{UInt8}(JSON3.write(Dict("osm3s" => Dict("timestamp_osm_base" => "2026-12-01T00:00:00Z"),
                                              "elements" => [way_rect(1, lon0, lat0, 0, 0, 10, 10)])))
        j = JSON3.read(body)
        # the same entry written by several jobs at once: each through its own temporary file
        ts = [Threads.@spawn VS.osm_cache_write(dir, [(5, 5)], body, j, "u") for _ in 1:8]
        @test all(e -> e !== nothing, fetch.(ts))
        @test !any(endswith(".tmp"), readdir(dir)) && length(readdir(dir)) == 2
        es = VS.osm_cache_entries(dir)
        @test length(es) == 1 && read(es[1].path) == body && VS.osm_cache_elements(es[1]) !== nothing
        # an answer cut short: not used, deleted, its tiles downloaded again (once)
        write(es[1].path, body[1:end÷2])
        @test VS.osm_cache_elements(es[1]) === nothing
        asked = Ref(0)
        post = (url, q) -> (asked[] += 1; (status = 200, headers = Pair{String,String}[], body = body))
        use, els, nreq = VS.osm_gather([(5, 5)], dir, "u"; post)
        @test asked[] == 1 && nreq == 1 && length(use) == 1 && length(els) == 1
        @test VS.osm_cache_elements(only(VS.osm_cache_entries(dir))) !== nothing       # a good copy cached
        use, els, nreq = VS.osm_gather([(5, 5)], dir, "u"; post)                      # then read from the cache
        @test asked[] == 1 && nreq == 0 && length(els) == 1
        # a body that is JSON but no Overpass answer counts as unreadable too
        write(only(VS.osm_cache_entries(dir)).path, "[1, 2]")
        use, els, nreq = VS.osm_gather([(5, 5)], dir, "u"; post)
        @test asked[] == 2 && nreq == 1 && length(els) == 1
    end

    @testset "cache: replacing an entry (rename over it; Windows), temporary files removed" begin
        dir = mktempdir()
        body = Vector{UInt8}(JSON3.write(Dict("elements" => [way_rect(1, lon0, lat0, 0, 0, 10, 10)])))
        j = JSON3.read(body)
        # written again over itself (one after the other; mv(force = true) failed on Windows when racing)
        for _ in 1:3
            @test VS.osm_cache_write(dir, [(6, 6)], body, j, "u") !== nothing
        end
        @test length(readdir(dir)) == 2 && length(VS.osm_cache_entries(dir)) == 1
        # a rename that keeps failing while the entry exists (another writer replacing it): that copy is used
        failing = (a, b) -> throw(Base.IOError("rename: permission denied (EACCES)", -4092))
        e = VS.osm_cache_write(dir, [(6, 6)], body, j, "u"; rename = failing)
        @test e !== nothing && VS.osm_cache_elements(e) !== nothing
        @test !any(endswith(".tmp"), readdir(dir)) && length(readdir(dir)) == 2
        # … and with no entry to fall back on: nothing (the folder cannot be written), no temporary file left
        dir2 = mktempdir()
        @test VS.osm_cache_write(dir2, [(6, 6)], body, j, "u"; rename = failing) === nothing
        @test isempty(readdir(dir2))
        @test VS._write_replace(joinpath(dir2, "x.json"), "abc") && read(joinpath(dir2, "x.json"), String) == "abc"
        @test VS._write_replace(joinpath(dir2, "x.json"), "de") && read(joinpath(dir2, "x.json"), String) == "de"
        @test readdir(dir2) == ["x.json"]
        # an answer that cannot be cached (the folder is a file) is kept in a temporary file, deleted once read
        notdir = joinpath(mktempdir(), "file"); write(notdir, "x")
        post = (url, q) -> (status = 200, headers = Pair{String,String}[], body = body)
        use, els, nreq = VS.osm_gather([(7, 7)], notdir, "u"; post)
        @test nreq == 1 && length(els) == 1 && only(use).temp && !isfile(only(use).path)
    end

    @testset "cache: an element of another shape (corrupted entry) is downloaded again" begin
        bad_el = Dict("type" => "way", "id" => 9, "tags" => Dict("building" => "yes"),
                      "geometry" => [Dict("lat" => lat0), Dict("lat" => lat0, "lon" => lon0)])     # a point without lon
        @test !VS.osm_element_ok(elements([bad_el])[1])
        @test VS.osm_element_ok(elements([way_rect(1, lon0, lat0, 0, 0, 10, 10)])[1])
        @test !VS.osm_element_ok(elements([Dict("type" => "way", "geometry" => [Dict("lat" => "x", "lon" => 1)])])[1])
        @test !VS.osm_element_ok(elements([Dict("type" => "relation", "members" => [Dict("type" => "way", "geometry" => 3)])])[1])
        @test !VS.osm_element_ok(elements([5])[1]) && !VS.osm_element_ok(elements([Dict("type" => 1)])[1])
        @test VS.osm_element_ok(elements([Dict("type" => "node", "id" => 1, "lat" => lat0, "lon" => lon0)])[1])
        # osm_buildings skips such elements instead of throwing
        ob = VS.osm_buildings(elements([bad_el, way_rect(1, lon0, lat0, 0, 0, 10, 10),
                                        Dict("type" => "relation", "id" => 3, "tags" => Dict("building" => "yes", "type" => "multipolygon"),
                                             "members" => [Dict("type" => "way", "role" => "outer", "geometry" => [Dict("lon" => lon0)])])]))
        @test ob.fp.feature_id == ["osm:way/1"]
        dir = mktempdir()
        good = Vector{UInt8}(JSON3.write(Dict("elements" => [way_rect(1, lon0, lat0, 0, 0, 10, 10)])))
        bad = Vector{UInt8}(JSON3.write(Dict("elements" => [bad_el])))
        VS.osm_cache_write(dir, [(8, 8)], bad, JSON3.read(bad), "u")
        asked = Ref(0)
        post = (url, q) -> (asked[] += 1; (status = 200, headers = Pair{String,String}[], body = good))
        use, els, nreq = VS.osm_gather([(8, 8)], dir, "u"; post)
        @test asked[] == 1 && nreq == 1 && length(els) == 1 && VS.osm_element_ok(els[1])
        use, els, nreq = VS.osm_gather([(8, 8)], dir, "u"; post)                     # the good copy cached
        @test asked[] == 1 && nreq == 0
    end

    @testset "fetching: retries, splits, failures" begin
        ok = Vector{UInt8}(JSON3.write(Dict("osm3s" => Dict("timestamp_osm_base" => "2026-12-01T00:00:00Z"),
                                            "elements" => [way_rect(1, lon0, lat0, 0, 0, 10, 10)])))
        calls = Ref(0)
        busy_then_ok = (url, q) -> (calls[] += 1; calls[] == 1 ?
            (status = 429, headers = ["Retry-After" => "1"], body = UInt8[]) : (status = 200, headers = Pair{String,String}[], body = ok))
        msgs = String[]
        body, j = VS.overpass_fetch("u", "q"; post = busy_then_ok, wait = 0.01, progress = m -> push!(msgs, m))
        @test calls[] == 2 && body == ok && length(j[:elements]) == 1 && occursin("busy (HTTP 429)", msgs[1])
        always = (st, b) -> ((url, q) -> (status = st, headers = Pair{String,String}[], body = Vector{UInt8}(b)))
        e = try VS.overpass_fetch("u", "q"; post = always(502, "<html><p>at capacity</p></html>"), wait = 0.0, tries = 2); nothing catch x; x end
        @test e isa VS.OverpassError && occursin("HTTP 502: at capacity", e.msg) && !e.too_big
        timedout = JSON3.write(Dict("elements" => [], "remark" => "runtime error: Query timed out in \"query\" at line 1 after 181 seconds."))
        e = try VS.overpass_fetch("u", "q"; post = always(200, timedout)); nothing catch x; x end
        @test e isa VS.OverpassError && e.too_big
        e = try VS.overpass_fetch("u", "q"; post = always(200, "<html><p>Error: runtime error: open64</p></html>")); nothing catch x; x end
        @test e isa VS.OverpassError && occursin("open64", e.msg)
        # a group that times out is split in two and asked again; each answer cached
        asked = Int[]
        split_post = (url, q) -> begin
            n = count("way[", q); push!(asked, n)
            n > 1 ? (status = 200, headers = Pair{String,String}[], body = Vector{UInt8}(timedout)) :
                    (status = 200, headers = Pair{String,String}[], body = ok)
        end
        dir = mktempdir()
        ents = VS.osm_fetch_tiles("https://example.org/x", [(1, 1), (3, 1)], dir; post = split_post, wait = 0.0)
        @test asked == [2, 1, 1] && length(ents) == 2 && length(VS.osm_cache_entries(dir)) == 2
    end

    @testset "fetching: no split on HTTP errors, a cap on requests and time, cancel" begin
        ok = Vector{UInt8}(JSON3.write(Dict("elements" => [way_rect(1, lon0, lat0, 0, 0, 10, 10)])))
        resp(st, b) = (status = st, headers = Pair{String,String}[], body = Vector{UInt8}(b))
        # a 504 to the end is the server's trouble, not the query's size: no split (was: both halves asked again)
        n = Ref(0)
        gw = (url, q) -> (n[] += 1; resp(504, "<html>Gateway Timeout</html>"))
        e = try VS.overpass_fetch("u", "q"; post = gw, wait = 0.0, tries = 3); nothing catch x; x end
        @test e isa VS.OverpassError && !e.too_big && n[] == 3
        n[] = 0
        e = try VS.osm_fetch_tiles("https://example.org/x", [(k, 1) for k in 1:8], mktempdir(); post = gw, wait = 0.0); nothing catch x; x end
        @test e isa VS.OverpassError && occursin("HTTP 504", e.msg) && n[] == 4         # one group, its tries; no halves
        # splits on real timeouts stop at the cap on requests (retries and splits counted), with what is done cached
        timedout = JSON3.write(Dict("elements" => [], "remark" => "runtime error: Query timed out in \"query\" at line 1 after 181 seconds."))
        asked = Ref(0)
        split_post = (url, q) -> (asked[] += 1; count("way[", q) > 1 ? resp(200, timedout) : resp(200, ok))
        dir = mktempdir()
        e = try VS.osm_fetch_tiles("https://example.org/x", [(k, 1) for k in 1:2:15], dir; post = split_post, wait = 0.0, max_requests = 5); nothing catch x; x end
        @test e isa VS.OverpassError && occursin("stopped after 5 requests", e.msg) && occursin("2 of 8 tiles", e.msg)
        @test asked[] == 5 && length(VS.osm_cache_entries(dir)) == 2
        # … and at the job's time limit (a pause that would pass it is not waited for)
        busy = (url, q) -> (status = 429, headers = ["Retry-After" => "5"], body = UInt8[])
        t0 = time()
        e = try VS.osm_fetch_tiles("https://example.org/x", [(1, 1)], mktempdir(); post = busy, max_seconds = 2.0); nothing catch x; x end
        @test e isa VS.OverpassError && occursin("stopped", e.msg) && time() - t0 < 2.0
        # a cancelled job asks nothing more
        asked[] = 0
        e = try VS.osm_fetch_tiles("https://example.org/x", [(1, 1)], mktempdir(); post = split_post, cancelled = () -> true); nothing catch x; x end
        @test e isa VS.OSMCancelled && asked[] == 0
    end

    @testset "answer: buildings on the mesh, ground, depths, outlines" begin
        # 10 m cells over 200 m × 200 m from (lon0, lat0); bed rising eastwards
        kx = KY * cosd(lat0)
        lon = Float64[]; lat = Float64[]; elev = Float32[]
        for jj in 0:19, ii in 0:19
            push!(lon, lon0 + (ii + 0.5) * 10 / kx); push!(lat, lat0 + (jj + 0.5) * 10 / KY); push!(elev, 20 + ii)
        end
        elev[1] = NaN32                                                  # a cell without a bed
        els = elements([way_rect(1, lon0, lat0, 22, 22, 38, 38; tags = Dict("building" => "house", "height" => "9")),
                        way_rect(2, lon0, lat0, 0, 0, 4, 4),               # only the bedless cell under it
                        way_rect(3, lon0, lat0, 5000, 5000, 5010, 5010),   # off the mesh
                        way_rect(4, lon0, lat0, 150, 150, 160, 160)])      # on the mesh, outside the tiles
        ob = VS.osm_buildings(els)
        tiles = unique([VS.osm_tile(lon[i], lat[i]) for i in eachindex(lon) if (lon[i] - lon0) * kx < 100 && (lat[i] - lat0) * KY < 100])
        depth = [zeros(Float32, 400), zeros(Float32, 400)]
        depth[2][3 * 20 + 3 + 1] = 0.6
        d, n = VS.osm_answer(ob, lon, lat, elev, [0.0, 60.0], k -> depth[k], tiles)
        if VS.osm_tile(lon0 + 155 / kx, lat0 + 155 / KY) in tiles       # (the tiles may reach that far)
            @test n in (1, 2)
        else
            @test n == 1 && d["feature_id"] == ["osm:way/1"]
        end
        @test d["status"] == "ready" && d["feature_id"][1] == "osm:way/1" && d["crs"] == "EPSG:4326"
        @test d["height_m"][1] == 9.0 && d["height_source"][1] == "height"
        @test d["ground_elev_m"][1] == 22.0                               # the lowest bed of its cells (x = 25, 35 m)
        @test d["n_cells"][1] == 4 && d["depth"][1] == 0 && d["depth"][n+1] == 0.6
        r = d["rings"]
        @test r["building"][1] == 0 && r["offsets"][1:2] == [0, 5] && r["inner"][1] == false && length(r["lon"]) == r["offsets"][end]
    end

    @testset "/api/osm-buildings (cached: no network)" begin
        cache = mktempdir()
        withenv("FLOODA5_OSM_CACHE" => cache, "FLOODA5_OVERPASS_URL" => "http://127.0.0.1:9/api/interpreter") do
            kx = KY * cosd(lat0)
            lon = Float64[]; lat = Float64[]
            for jj in 0:19, ii in 0:19
                push!(lon, lon0 + 0.0005 + (ii + 0.5) * 10 / kx); push!(lat, lat0 + 0.0005 + (jj + 0.5) * 10 / KY)
            end
            depth = [zeros(400), zeros(400)]; depth[2][5 * 20 + 5 + 1] = 0.8           # one cell wet, at (55, 55) m
            tiles = VS.osm_tiles(lon, lat, [d >= VS.OSM_WET_DEPTH for d in depth[2]])
            body = Vector{UInt8}(JSON3.write(Dict("osm3s" => Dict("timestamp_osm_base" => "2026-12-01T00:00:00Z"),
                "elements" => [way_rect(11, lon[1], lat[1], 40, 40, 60, 60; tags = Dict("building" => "yes", "name" => "Mill"))])))
            VS.osm_cache_write(cache, tiles, body, JSON3.read(body), "cached")
            port = let s = HTTP.Sockets.listen(HTTP.Sockets.localhost, 0); p = Int(HTTP.Sockets.getsockname(s)[2]); close(s); p end
            viz = mktempdir(); mkpath(joinpath(viz, "viewer-common"))
            vis = VS.start(; port, viz_dir = viz)
            try
                polys = [[[lon[i] - 1e-5, lat[i] - 1e-5], [lon[i] + 1e-5, lat[i] - 1e-5], [lon[i] + 1e-5, lat[i] + 1e-5]] for i in eachindex(lon)]
                VS.set_mesh!(vis, VS.encode_mesh(polys, string.(1:400), fill(30.0, 400), fill(30.0, 400); lon, lat))
                VS.set_replay!(vis, [0.0, 60.0], ["water_depth"], (k, v) -> Float32.(depth[k]))
                get_(p, h = Pair{String,String}[]) = JSON3.read(String(HTTP.get("http://127.0.0.1:$port$p", h; status_exception = false).body))
                hdr = ["X-FloodA5" => "1"]                                                 # (the viewer's: osmRequest)
                status_(p, h = Pair{String,String}[]) = HTTP.get("http://127.0.0.1:$port$p", h; status_exception = false).status
                @test get_("/api/info").osm_buildings == "127.0.0.1"
                @test get_("/api/config").overpass_url == "http://127.0.0.1:9/api/interpreter"
                a = get_("/api/osm-buildings")
                @test a.status == "idle" && a.attribution == "© OpenStreetMap contributors"     # not asked: nothing done
                # a fetch without the viewer's header (a link or image on another site) starts nothing
                @test status_("/api/osm-buildings?fetch=1") == 403
                @test get_("/api/osm-buildings?fetch=1").status == "refused"
                @test status_("/api/osm-buildings?fetch=1", ["X-FloodA5" => "1", "Sec-Fetch-Site" => "cross-site"]) == 403
                @test status_("/api/osm-buildings?fetch=1", ["X-FloodA5" => "0"]) == 403
                @test get_("/api/osm-buildings").status == "idle"                              # nothing started
                # (a page of another origin needs a CORS preflight to add the header: never granted)
                pre = HTTP.request("OPTIONS", "http://127.0.0.1:$port/api/osm-buildings?fetch=1",
                                   ["Origin" => "http://evil.example", "Access-Control-Request-Method" => "GET",
                                    "Access-Control-Request-Headers" => "x-flooda5"]; status_exception = false)
                @test pre.status >= 400 && isempty(HTTP.header(pre, "Access-Control-Allow-Origin", "")) &&
                      isempty(HTTP.header(pre, "Access-Control-Allow-Headers", ""))
                local r
                r = get_("/api/osm-buildings?fetch=1", ["X-FloodA5" => "1", "Sec-Fetch-Site" => "same-origin"])
                for _ in 1:200
                    r.status == "computing" || break
                    sleep(0.05)
                    r = get_("/api/osm-buildings")
                end
                @test r.status == "ready" && r.source == "osm" && r.n == 1 && collect(r.feature_id) == ["osm:way/11"]
                @test r.name[1] == "Mill" && r.ground_elev_m[1] == 30.0 && r.requests == 0 && r.cached_parts == 1
                @test r.depth[2] == 0.8 && r.license == "ODbL 1.0" && startswith(r.fetched, string(year(now())))
                @test length(r.rings.lon) == 5 && r.tiles == length(tiles)
                @test get_("/api/osm-buildings").status == "ready"                             # kept
                # download again (refresh: the cache ignored) → Overpass, unreachable here → failed
                r = get_("/api/osm-buildings?fetch=refresh", hdr)                            # (asks once…)
                for _ in 1:400
                    r.status == "computing" || break
                    sleep(0.05)
                    r = get_("/api/osm-buildings")                                            # (…then looks)
                end
                @test r.status == "failed" && !isempty(r.error)
                # wet = 0 is the least depth (0 would mark every cell, dry ones too: the whole mesh)
                r = get_("/api/osm-buildings?fetch=1&wet=0", hdr)
                for _ in 1:200
                    r.status == "computing" || break
                    sleep(0.05)
                    r = get_("/api/osm-buildings?wet=0.001")
                end
                @test r.status == "ready" && r.wet_depth_m == VS.OSM_MIN_WET && r.tiles == length(tiles) && r.requests == 0
            finally
                VS.stop(vis)
            end
        end
    end

    @testset "live runs and one job at a time (run_osm_buildings)" begin
        cache = mktempdir()
        withenv("FLOODA5_OSM_CACHE" => cache, "FLOODA5_OVERPASS_URL" => "http://127.0.0.1:9/api/interpreter") do
            kx = KY * cosd(lat0)
            lon = Float64[]; lat = Float64[]
            for jj in 0:19, ii in 0:19
                push!(lon, lon0 + 0.0005 + (ii + 0.5) * 10 / kx); push!(lat, lat0 + 0.0005 + (jj + 0.5) * 10 / KY)
            end
            body = Vector{UInt8}(JSON3.write(Dict("osm3s" => Dict("timestamp_osm_base" => "2026-12-01T00:00:00Z"),
                "elements" => [way_rect(11, lon[1], lat[1], 40, 40, 60, 60)])))
            # a download held open until `go` is given, as a slow Overpass server
            go = Channel{Nothing}(10); asked = Threads.Atomic{Int}(0)
            slow = (url, q) -> (Threads.atomic_add!(asked, 1); take!(go); (status = 200, headers = Pair{String,String}[], body = body))
            port = let s = HTTP.Sockets.listen(HTTP.Sockets.localhost, 0); p = Int(HTTP.Sockets.getsockname(s)[2]); close(s); p end
            viz = mktempdir(); mkpath(joinpath(viz, "viewer-common"))
            vis = VS.start(; port, viz_dir = viz)                                     # live: frames pushed
            try
                polys = [[[lon[i] - 1e-5, lat[i] - 1e-5], [lon[i] + 1e-5, lat[i] - 1e-5], [lon[i] + 1e-5, lat[i] + 1e-5]] for i in eachindex(lon)]
                VS.set_mesh!(vis, VS.encode_mesh(polys, string.(1:400), fill(30.0, 400), fill(30.0, 400); lon, lat))
                d = zeros(400); d[5 * 20 + 5 + 1] = 0.8
                VS.push_frame!(vis, 0.0, Dict("water_depth" => zeros(400)))
                VS.push_frame!(vis, 60.0, Dict("water_depth" => d))
                osm(q; post = slow) = VS.run_osm_buildings(vis, q; post)
                wait_until(f) = (for _ in 1:400; f() && return true; sleep(0.025); end; false)
                @test osm(Dict("fetch" => "1"))["status"] == "computing"
                @test wait_until(() -> asked[] == 1)
                # frames keep arriving while it downloads: the job is still found (was "idle")
                VS.push_frame!(vis, 120.0, Dict("water_depth" => d))
                VS.push_frame!(vis, 180.0, Dict("water_depth" => d))
                @test osm(Dict{String,String}())["status"] == "computing"
                # one job at a time: another wet while it runs is refused (busy), nothing else asked
                r = osm(Dict("fetch" => "1", "wet" => "0.2"))
                @test r["status"] == "failed" && occursin("another", r["error"])
                @test osm(Dict("fetch" => "1"))["status"] == "computing"                   # (the same one: not started twice)
                put!(go, nothing)
                local a
                @test wait_until(() -> (a = osm(Dict{String,String}()); a["status"] != "computing"))
                @test a["status"] == "ready" && a["n"] == 1 && a["requests"] == 1 && length(a["t"]) == 2   # (the frames when asked)
                @test asked[] == 1
                # asked again after new frames: matched to them, from the cache (no download)
                VS.push_frame!(vis, 240.0, Dict("water_depth" => d))
                @test osm(Dict("fetch" => "1")) isa AbstractDict
                @test wait_until(() -> (a = osm(Dict{String,String}()); a["status"] != "computing"))
                @test a["status"] == "ready" && a["requests"] == 0 && a["cached_parts"] == 1 && length(a["t"]) == 5
                @test asked[] == 1
                # polls without fetch do not start it again
                @test osm(Dict{String,String}())["t"] == a["t"]
                # a refused fetch (no header) starts nothing, live or not
                @test VS.run_osm_buildings(vis, Dict("fetch" => "refresh"); fetch_ok = false)["status"] == "refused"
                @test VS.run_osm_buildings(vis, Dict("fetch" => "update"); fetch_ok = false)["status"] == "refused"
                @test asked[] == 1
                # the viewer's live update (fetch=update): matched to the new frames from the cache only — tiles
                # no cached answer covers (here: the cache emptied) are counted, not downloaded
                VS.push_frame!(vis, 300.0, Dict("water_depth" => d))
                foreach(f -> rm(joinpath(cache, f)), readdir(cache))
                @test osm(Dict("fetch" => "update")) isa AbstractDict
                @test wait_until(() -> (a = osm(Dict{String,String}()); a["status"] != "computing"))
                @test a["status"] == "ready" && a["requests"] == 0 && a["tiles_missing"] == a["tiles"] > 0
                @test a["n"] == 0 && length(a["t"]) == 6 && a["fetched"] === nothing
                @test asked[] == 1
                # then fetch=1 (the viewer's button) downloads the rest
                put!(go, nothing)
                @test osm(Dict("fetch" => "1")) isa AbstractDict
                @test wait_until(() -> (a = osm(Dict{String,String}()); a["status"] != "computing"))
                @test a["status"] == "ready" && a["requests"] == 1 && a["tiles_missing"] == 0
                @test asked[] == 2
                # a new mesh while a job downloads: the job is told to stop and still holds the lock
                @test osm(Dict("fetch" => "refresh"))["status"] == "computing"
                @test wait_until(() -> asked[] == 3)
                job = vis.buildings[(:osm, VS.OSM_WET_DEPTH)]
                VS.set_mesh!(vis, VS.encode_mesh(polys, string.(1:400), fill(30.0, 400), fill(30.0, 400); lon, lat))
                @test job.cancel[] && haskey(vis.buildings, (:osm_stopping, 1))
                @test osm(Dict{String,String}())["status"] == "idle"                             # (the new mesh: nothing asked yet)
                r = osm(Dict("fetch" => "1"))
                @test r["status"] == "failed" && occursin("stopping", r["error"])
                put!(go, nothing)
                @test wait_until(() -> istaskdone(job.task))
                @test asked[] == 3                                                             # (no request after the cancel)
                r = osm(Dict("fetch" => "1"))
                @test r["status"] in ("computing", "ready")                                    # then a new one starts
                @test wait_until(() -> (a = osm(Dict{String,String}()); a["status"] != "computing"))
                @test a["status"] == "ready" && a["requests"] == 0
            finally
                close(go)
                VS.stop(vis)
            end
        end
    end
end
