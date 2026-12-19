# viewer_osm.jl — OpenStreetMap buildings for the globe viewers' flooded-buildings
# view when the basemap has no buildings of its own (Google 3D tiles, imagery on
# terrain, flat maps). Included in module VisualisationServer after
# viewer_buildings.jl, whose matching it reuses.
#
# Only on an explicit request from the viewer (`GET /api/osm-buildings?fetch=1`;
# never at start-up: it sends the run's flooded area to an external service) the
# building footprints of the flooded area are downloaded from the Overpass API
# (`overpass_url` in viewer-common/defaults.json, `FLOODA5_OVERPASS_URL`), parsed
# to `Footprints` (`osm_buildings`), matched to the cells and given the depth at
# each over the run as a tileset's (`building_cells`, `building_depths`), and
# served with their outlines, which the viewer extrudes (js/osm-buildings.js).
#
# The area: a global grid of OSM_TILE_DEG tiles, those within OSM_MARGIN_M of a
# cell centre that was ever at least `wet` deep (default OSM_WET_DEPTH); rows of
# tiles become the query's boxes, OSM_TILES_PER_REQUEST tiles a request (the
# public server takes ~50 s a request whatever its size: few, large requests).
# Each request's answer is kept in the cache folder (`osm_cache_dir`) with the
# tiles it covers and its date, and reused for OSM_CACHE_DAYS: a later request
# downloads only the tiles no fresh cached answer covers.
#
# Measured on Carlisle (2026-12-16, overpass-api.de): the mesh's box, 15 km²:
# 5617 buildings, 4.2 MB, 61 s; one 0.01° tile: 202 buildings, 0.17 MB, 52 s;
# the 34 tiles of the run's flooded cells (one request, four boxes): 9387
# buildings, 5.5 MB, 51 s; a busy server answers 502 ("at capacity").

import Dates
import SHA

const OSM_TILE_DEG = 0.01            # tile size, degrees (~1.1 km × 0.64 km at 55° N)
const OSM_WET_DEPTH = 0.05           # m: a cell ever this deep marks its tiles
const OSM_MARGIN_M = 100.0           # m around such a cell (buildings beside the water)
const OSM_TILES_PER_REQUEST = 64     # tiles in one Overpass request
const OSM_MAX_TILES = 800            # beyond this the area is refused (~550 km² at 55° N)
const OSM_CACHE_DAYS = 30            # cached answers are reused this long
const OSM_CACHE_VERSION = 1          # cache entries of another version are ignored
const OSM_TIMEOUT_S = 180            # the query's [timeout:…]
const OSM_LEVEL_HEIGHT = 3.0         # m a storey (building:levels)
const OSM_DEFAULT_HEIGHT = 7.0       # m, a building with neither height nor levels
const OSM_MAX_HEIGHT = 1000.0        # m: a taller `height` tag is taken as missing (anyone can edit OSM tags)
const OSM_MAX_LEVELS = 200           # storeys: more in `building:levels` is taken as missing
const OSM_MIN_WET = 0.001            # m: the least `wet` (0 would mark every cell, dry ones too)
const OSM_MAX_REQUESTS = 40          # requests to Overpass in one job at most (retries and splits included)
const OSM_MAX_JOB_S = 1800.0         # s one job may spend downloading at most
const OSM_ATTRIBUTION = "© OpenStreetMap contributors"
const OSM_LICENSE = "ODbL 1.0"
const OSM_USER_AGENT = "FloodA5-viewer"
"The Overpass API interpreter (viewer-common/defaults.json `overpass_url`; `FLOODA5_OVERPASS_URL`)."
const DEFAULT_OVERPASS_URL = String(get(_DEFAULTS, "overpass_url", "https://overpass-api.de/api/interpreter"))

# ---------------------------------------------------------------------------
# Parsing (pure): Overpass JSON → buildings
# ---------------------------------------------------------------------------

"""
    osm_length(v) → metres or NaN

An OSM length (`height`): "12", "12.5 m", "12,5", "40 ft", "40'", "40'6\\"";
the first of several values ("10;12"). NaN if it is none of these.
"""
function osm_length(v)
    v isa Real && return Float64(v)
    v isa AbstractString || return NaN
    t = lowercase(strip(first(split(v, ';'))))
    isempty(t) && return NaN
    m = match(r"^(\d+(?:\.\d+)?)\s*'\s*(?:(\d+(?:\.\d+)?)\s*\")?$", t)            # feet and inches
    m !== nothing && return 0.3048 * parse(Float64, m[1]) + (m[2] === nothing ? 0.0 : 0.0254 * parse(Float64, m[2]))
    m = match(r"^(\d+(?:[.,]\d+)?)\s*(m|metres?|meters?|ft|feet)?$", t)
    m === nothing && return NaN
    x = parse(Float64, replace(m[1], ',' => '.'))
    return m[2] in ("ft", "feet") ? 0.3048 * x : x
end

"An OSM number of storeys (`building:levels`: \"3\", \"2.5\", \"3;4\"), NaN if none."
function osm_levels(v)
    v isa Real && return Float64(v)
    v isa AbstractString || return NaN
    return something(tryparse(Float64, replace(strip(first(split(v, ';'))), ',' => '.')), NaN)
end

"""
    osm_height(tags) → (height_m, source)

A building's height from its tags: `height`, else `building:levels` ×
OSM_LEVEL_HEIGHT, else OSM_DEFAULT_HEIGHT; `source` says which ("height",
"levels", "default"). A height over OSM_MAX_HEIGHT or more than OSM_MAX_LEVELS
storeys counts as missing (vandalism or typing errors: a huge extrusion would
break the viewers' bounding volumes and float32 positions).
"""
function osm_height(tags::AbstractDict)
    h = osm_length(get(tags, "height", nothing))
    isfinite(h) && 0 < h <= OSM_MAX_HEIGHT && return (h, "height")
    l = osm_levels(get(tags, "building:levels", nothing))
    isfinite(l) && 0 < l <= OSM_MAX_LEVELS && return (OSM_LEVEL_HEIGHT * l, "levels")
    return (OSM_DEFAULT_HEIGHT, "default")
end

"A building's name: `name`, else its address (house number and street), else \"\"."
function osm_name(tags::AbstractDict)
    n = strip(get(tags, "name", ""))
    isempty(n) || return String(n)
    return String(strip(get(tags, "addr:housenumber", "") * " " * get(tags, "addr:street", "")))
end

const _Pt = Tuple{Float64,Float64}           # (lon, lat)

_tags(t) = t === nothing ? Dict{String,String}() : Dict{String,String}(String(k) => string(v) for (k, v) in pairs(t))

_osm_num(x) = x isa Real && !(x isa Bool) && isfinite(x)
_osm_point_ok(p) = p === nothing || (p isa AbstractDict && _osm_num(get(p, :lon, nothing)) && _osm_num(get(p, :lat, nothing)))
_osm_geometry_ok(g) = g === nothing || (g isa AbstractVector && all(_osm_point_ok, g))

"""
    osm_element_ok(e) → Bool

Whether `e` has the shape of an Overpass element (`out geom`) as `osm_buildings`
reads it: an object with a string `type`, `tags` an object if present, a way's
`geometry` (a relation's members' geometries) a list of points, each `null`
or `{lat, lon}` with finite numbers. A cached answer with any other element is
taken as corrupted (`osm_gather`); `osm_buildings` skips such elements.
"""
function osm_element_ok(e)
    e isa AbstractDict || return false
    t = get(e, :tags, nothing)
    (t === nothing || t isa AbstractDict) || return false
    typ = get(e, :type, nothing)
    typ isa AbstractString || return false
    typ == "way" && return _osm_geometry_ok(get(e, :geometry, nothing))
    if typ == "relation"
        ms = get(e, :members, nothing)
        ms === nothing && return true
        ms isa AbstractVector || return false
        return all(m -> m isa AbstractDict && _osm_geometry_ok(get(m, :geometry, nothing)), ms)
    end
    return true
end

# an Overpass geometry (a list of {lat, lon}) as points; nothing if a point is missing or malformed
function _osm_points(g)
    (g isa AbstractVector && _osm_geometry_ok(g)) || return nothing
    pts = _Pt[]
    for p in g
        p === nothing && return nothing
        push!(pts, (Float64(p[:lon]), Float64(p[:lat])))
    end
    return pts
end

"""
    osm_join_rings(ways) → Vector{Vector{(lon, lat)}}

Closed rings (the first point repeated last, ≥ 3 corners) from way geometries:
closed ways as they are, open ones joined end to end (either direction) until
they close; pieces that do not close are dropped.
"""
function osm_join_rings(ways)
    rings = Vector{_Pt}[]; open = Vector{_Pt}[]
    for w in ways
        length(w) >= 2 || continue
        w[1] == w[end] ? (length(w) >= 4 && push!(rings, collect(w))) : push!(open, collect(w))
    end
    while !isempty(open)
        cur = popfirst!(open)
        while cur[1] != cur[end]
            j = findfirst(w -> w[1] == cur[end] || w[end] == cur[end], open)
            if j === nothing                                 # try the other end
                j = findfirst(w -> w[1] == cur[1] || w[end] == cur[1], open)
                j === nothing && break
                reverse!(cur)
            end
            w = popat!(open, j)
            append!(cur, w[1] == cur[end] ? w[2:end] : reverse(w)[2:end])
        end
        cur[1] == cur[end] && length(cur) >= 4 && push!(rings, cur)
    end
    return rings
end

# signed area of a closed ring in m² (local equirectangular; > 0 counter-clockwise)
function _ring_area(r, kx, ky)
    a = 0.0; x0, y0 = r[1]
    @inbounds for i in 1:length(r)-1
        x1 = (r[i][1] - x0) * kx; y1 = (r[i][2] - y0) * ky
        x2 = (r[i+1][1] - x0) * kx; y2 = (r[i+1][2] - y0) * ky
        a += x1 * y2 - x2 * y1
    end
    return a / 2
end

"""
    osm_point_inside(ring) → (lon, lat)

A point inside a closed ring: its centroid if that is inside, else the middle
of the widest stretch of a horizontal line through the middle of its extent.
"""
function osm_point_inside(r)
    xs = first.(r); ys = last.(r); m = length(r) - 1
    x0, y0 = r[1]
    a = 0.0; cx = 0.0; cy = 0.0
    for i in 1:m
        x1 = xs[i] - x0; y1 = ys[i] - y0; x2 = xs[i+1] - x0; y2 = ys[i+1] - y0
        c = x1 * y2 - x2 * y1
        a += c; cx += (x1 + x2) * c; cy += (y1 + y2) * c
    end
    if abs(a) > 0
        px = x0 + cx / (3a); py = y0 + cy / (3a)
        _inside(xs, ys, px, py) && return (px, py)
    end
    lo, hi = extrema(ys)
    py = (lo + hi) / 2 + (hi - lo) * 1e-3            # (off the corners' exact heights)
    xc = Float64[]
    for i in 1:m
        (ys[i] > py) != (ys[i+1] > py) || continue
        push!(xc, xs[i] + (py - ys[i]) * (xs[i+1] - xs[i]) / (ys[i+1] - ys[i]))
    end
    sort!(xc)
    best = 0.0; px = xs[1]
    for k in 1:2:length(xc)-1
        xc[k+1] - xc[k] > best && (best = xc[k+1] - xc[k]; px = (xc[k] + xc[k+1]) / 2)
    end
    return best > 0 ? (px, py) : (xs[1], ys[1])
end

"""
OpenStreetMap buildings (`osm_buildings`): `fp`, the footprints as a tileset's
(exterior rings; `ground` NaN, `crs` EPSG:4326), and every ring for drawing —
each exterior ring followed by its inner rings (`rings_inner`), CSR as in
`Footprints` (`rings_bldg`, `rings_off`, 1-based; closed rings) — and where
each height came from (`height_source`: "height", "levels", "default").
"""
struct OSMBuildings
    fp            :: Footprints
    height_source :: Vector{String}
    rings_bldg    :: Vector{Int}
    rings_off     :: Vector{Int}
    rings_inner   :: Vector{Bool}
    rlon          :: Vector{Float64}
    rlat          :: Vector{Float64}
end

"""
    osm_buildings(elements) → OSMBuildings

The buildings of an Overpass answer's `elements` (`out geom`): ways tagged
`building` (not `no`) and multipolygon relations tagged `building`, their
member ways joined into outer and inner rings (elements of another shape,
`osm_element_ok`, are skipped). Ids `osm:way/N`,
`osm:relation/N` (the first of repeats kept); `name` (`osm_name`), `class`
(the `building` value), height (`osm_height`), area (outer minus inner rings,
m²) and a point inside the largest outer ring. Inner rings count only for the
area and the drawing: matching to cells uses the outer rings, as for a tileset.
"""
function osm_buildings(elements)
    seen = Set{String}()
    ids = String[]; names = String[]; cls = String[]; hs = Float64[]; hsrc = String[]; area = Float64[]
    clon = Float64[]; clat = Float64[]
    eb = Int[]; eoff = [1]; elon = Float64[]; elat = Float64[]
    rb = Int[]; roff = [1]; rin = Bool[]; rlon = Float64[]; rlat = Float64[]
    ky = 6_371_000.0 * π / 180
    for e in elements
        osm_element_ok(e) || continue
        typ = string(get(e, :type, ""))
        typ in ("way", "relation") || continue
        tags = _tags(get(e, :tags, nothing))
        b = get(tags, "building", "")
        (isempty(b) || b == "no") && continue
        id = "osm:" * typ * "/" * string(get(e, :id, ""))
        id in seen && continue
        if typ == "way"
            g = _osm_points(get(e, :geometry, nothing))
            g === nothing && continue
            outers = osm_join_rings([g]); inners = Vector{_Pt}[]
        else
            get(tags, "type", "") == "multipolygon" || continue
            ow = Vector{_Pt}[]; iw = Vector{_Pt}[]
            for m in something(get(e, :members, nothing), ())
                string(get(m, :type, "")) == "way" || continue
                g = _osm_points(get(m, :geometry, nothing))
                g === nothing && continue
                role = string(something(get(m, :role, ""), ""))
                role == "inner" ? push!(iw, g) : (role in ("outer", "") && push!(ow, g))
            end
            outers = osm_join_rings(ow); inners = osm_join_rings(iw)
        end
        isempty(outers) && continue
        push!(seen, id)
        nb = length(ids) + 1
        kx = ky * cosd(outers[1][1][2])
        # each inner ring belongs to the outer ring around its first point (else it is dropped)
        owner = [something(findfirst(o -> _inside(first.(o), last.(o), r[1][1], r[1][2]), outers), 0) for r in inners]
        a = 0.0
        for (k, o) in enumerate(outers)
            push!(eb, nb); append!(elon, first.(o)); append!(elat, last.(o)); push!(eoff, length(elon) + 1)
            push!(rb, nb); push!(rin, false); append!(rlon, first.(o)); append!(rlat, last.(o)); push!(roff, length(rlon) + 1)
            a += abs(_ring_area(o, kx, ky))
            for (q, r) in enumerate(inners)
                owner[q] == k || continue
                push!(rb, nb); push!(rin, true); append!(rlon, first.(r)); append!(rlat, last.(r)); push!(roff, length(rlon) + 1)
                a -= abs(_ring_area(r, kx, ky))
            end
        end
        h, src = osm_height(tags)
        push!(ids, id); push!(names, osm_name(tags)); push!(cls, b); push!(hs, h); push!(hsrc, src)
        push!(area, max(a, 0.0))
        big = outers[argmax([abs(_ring_area(o, kx, ky)) for o in outers])]
        px, py = osm_point_inside(big)
        push!(clon, px); push!(clat, py)
    end
    n = length(ids)
    fp = Footprints(ids, names, cls, hs, fill(NaN, n), area, eb, eoff, elon, elat, clon, clat, "EPSG:4326")
    return OSMBuildings(fp, hsrc, rb, roff, rin, rlon, rlat)
end

"""
    osm_subset(ob, keep) → OSMBuildings

The buildings `keep` (indices, in that order) of `ob`, their rings with them.
"""
function osm_subset(ob::OSMBuildings, keep::AbstractVector{<:Integer})
    f = ob.fp
    newidx = zeros(Int, length(f.feature_id)); newidx[keep] = 1:length(keep)
    function rings(bldg, off, lon, lat, extra = nothing)
        nb_ = Int[]; no = [1]; nlon = Float64[]; nlat = Float64[]; nx = Bool[]
        order = sortperm(newidx[bldg]; alg = Base.Sort.DEFAULT_STABLE)
        for r in order
            k = newidx[bldg[r]]; k == 0 && continue
            push!(nb_, k); append!(nlon, @view lon[off[r]:off[r+1]-1]); append!(nlat, @view lat[off[r]:off[r+1]-1])
            push!(no, length(nlon) + 1); extra === nothing || push!(nx, extra[r])
        end
        return nb_, no, nlon, nlat, nx
    end
    eb, eo, elon, elat, _ = rings(f.ring_bldg, f.ring_off, f.lon, f.lat)
    rb, ro, rlon, rlat, rin = rings(ob.rings_bldg, ob.rings_off, ob.rlon, ob.rlat, ob.rings_inner)
    fp = Footprints(f.feature_id[keep], f.name[keep], f.class[keep], f.height[keep], f.ground[keep], f.area[keep],
                    eb, eo, elon, elat, f.clon[keep], f.clat[keep], f.crs)
    return OSMBuildings(fp, ob.height_source[keep], rb, ro, rin, rlon, rlat)
end

# ---------------------------------------------------------------------------
# The area: tiles, boxes, queries (pure)
# ---------------------------------------------------------------------------

"""
    osm_tiles(lon, lat, wet; margin = OSM_MARGIN_M, deg = OSM_TILE_DEG) → Vector{(ix, iy)}

The tiles of a global `deg` grid (tile (ix, iy): longitudes [ix·deg, (ix+1)·deg),
latitudes [iy·deg, (iy+1)·deg)) within about `margin` metres of a cell centre
where `wet` is true; sorted by row (iy), then ix.
"""
function osm_tiles(lon, lat, wet; margin = OSM_MARGIN_M, deg = OSM_TILE_DEG)
    s = Set{Tuple{Int,Int}}()
    ky = 6_371_000.0 * π / 180
    dy = margin / ky
    for i in eachindex(lon)
        wet[i] || continue
        x = lon[i]; y = lat[i]
        (isfinite(x) && isfinite(y)) || continue
        dx = margin / (ky * max(cosd(y), 1e-6))
        for ix in floor(Int, (x - dx) / deg):floor(Int, (x + dx) / deg), iy in floor(Int, (y - dy) / deg):floor(Int, (y + dy) / deg)
            push!(s, (ix, iy))
        end
    end
    return sort!(collect(s); by = t -> (t[2], t[1]))
end

"The tile (ix, iy) of a point."
osm_tile(lon, lat; deg = OSM_TILE_DEG) = (floor(Int, lon / deg), floor(Int, lat / deg))

"""
    osm_boxes(tiles; deg = OSM_TILE_DEG) → Vector{(south, west, north, east)}

Tiles (sorted by row, then ix) as boxes: each run of neighbouring tiles in a row one box.
"""
function osm_boxes(tiles; deg = OSM_TILE_DEG)
    boxes = NTuple{4,Float64}[]
    k = 1
    while k <= length(tiles)
        ix0, iy = tiles[k]; ix1 = ix0
        while k < length(tiles) && tiles[k+1] == (ix1 + 1, iy)
            k += 1; ix1 += 1
        end
        push!(boxes, (iy * deg, ix0 * deg, (iy + 1) * deg, (ix1 + 1) * deg))
        k += 1
    end
    return boxes
end

"""
    overpass_query(boxes; timeout = OSM_TIMEOUT_S) → String

The Overpass QL query for the buildings in `boxes` (south, west, north, east):
ways tagged `building` (not `no`) with tags and geometry, and multipolygon
relations tagged `building` with their members' geometry.
"""
function overpass_query(boxes; timeout::Integer = OSM_TIMEOUT_S)
    f(v) = string(round(v; digits = 6))
    bb = ["(" * join(f.(b), ",") * ")" for b in boxes]
    io = IOBuffer()
    print(io, "[out:json][timeout:", timeout, "];(")
    for b in bb
        print(io, "way[\"building\"][\"building\"!=\"no\"]", b, ";")
    end
    print(io, ")->.w;(")
    for b in bb
        print(io, "relation[\"building\"][\"type\"=\"multipolygon\"]", b, ";")
    end
    print(io, ")->.r;.w out tags geom qt;.r out body geom qt;")
    return String(take!(io))
end

"Tiles (sorted by row) in groups of at most `n` for one request each."
osm_groups(tiles, n = OSM_TILES_PER_REQUEST) = [tiles[k:min(k + n - 1, end)] for k in 1:n:length(tiles)]

# ---------------------------------------------------------------------------
# Cache
# ---------------------------------------------------------------------------

"""
The cache folder of Overpass answers: `FLOODA5_OSM_CACHE`, else
`~/.flooda5/cache/osm`. Each answer is `<key>.json` (the body as received) with
`<key>.meta.json` (`version`, `tile_deg`, `tiles`, `fetched` (UTC), `overpass_url`, `osm_base`).
"""
osm_cache_dir() = get(ENV, "FLOODA5_OSM_CACHE", joinpath(homedir(), ".flooda5", "cache", "osm"))

struct OSMCacheEntry
    path    :: String                    # the answer (.json)
    tiles   :: Set{Tuple{Int,Int}}
    fetched :: Dates.DateTime            # UTC
    base    :: String                    # the OSM data's timestamp (Overpass timestamp_osm_base)
    temp    :: Bool                      # a temporary file outside the cache (it could not be written): deleted once read
end
OSMCacheEntry(path, tiles, fetched, base) = OSMCacheEntry(path, tiles, fetched, base, false)

"""
    osm_cache_entries(dir; now, max_age_days = OSM_CACHE_DAYS) → Vector{OSMCacheEntry}

The usable cached answers in `dir`: this cache version and tile size, fetched
within `max_age_days` of `now` (UTC). Older ones are deleted.
"""
function osm_cache_entries(dir::AbstractString; now::Dates.DateTime = Dates.now(Dates.UTC),
                           max_age_days::Real = OSM_CACHE_DAYS)
    out = OSMCacheEntry[]
    isdir(dir) || return out
    for f in readdir(dir; join = true)
        endswith(f, ".meta.json") || continue
        body = f[1:end-length(".meta.json")] * ".json"
        try
            m = JSON3.read(read(f, String))
            (get(m, :version, 0) == OSM_CACHE_VERSION && get(m, :tile_deg, 0.0) == OSM_TILE_DEG) || continue
            t = Dates.DateTime(rstrip(string(m[:fetched]), 'Z'))
            if now - t > Dates.Millisecond(round(Int, max_age_days * 86_400_000))
                rm(f; force = true); rm(body; force = true)
                continue
            end
            isfile(body) || continue
            push!(out, OSMCacheEntry(body, Set((Int(p[1]), Int(p[2])) for p in m[:tiles]), t, string(get(m, :osm_base, ""))))
        catch e
            e isa InterruptException && rethrow()
        end
    end
    return out
end

"""
    osm_cache_plan(tiles, entries) → (use, missing)

Cached answers covering `tiles` (greedily: the entry covering most of the
tiles still needed first) and the tiles none covers (in `tiles`' order).
"""
function osm_cache_plan(tiles, entries)
    need = Set(tiles); use = OSMCacheEntry[]; left = collect(entries)
    while !isempty(need) && !isempty(left)
        c = [length(intersect(e.tiles, need)) for e in left]
        k = argmax(c)
        c[k] == 0 && break
        e = popat!(left, k)
        push!(use, e); setdiff!(need, e.tiles)
    end
    return use, [t for t in tiles if t in need]
end

"""
    _write_replace(path, data; rename, tries = 5) → Bool

Write `data` to `path` through a temporary file of its own beside it (unique:
two jobs or two servers writing the same entry do not share one), then rename
it over `path` (`Base.Filesystem.rename` replaces an existing file in one step,
on Windows too; `mv(…; force = true)` deletes the target first, which fails
there while another writer replaces it), trying again briefly if that fails.
`true` when written; `false` when it kept failing but `path` exists — another
writer's copy of the same entry (same key: same tiles), kept. Throws if there
is no file at `path` at all. The temporary file never stays behind.
"""
function _write_replace(path, data; rename = Base.Filesystem.rename, tries::Integer = 5)
    tmp = tempname(dirname(path); cleanup = false) * ".tmp"
    try
        write(tmp, data)
        for k in 1:tries
            try
                rename(tmp, path)
                return true
            catch e
                e isa InterruptException && rethrow()
                if k == tries
                    isfile(path) && return false
                    rethrow()
                end
                sleep(0.01 * 2^(k - 1))
            end
        end
        return false
    finally
        try rm(tmp; force = true) catch end
    end
end

"Remove a cached answer and its meta (a body that cannot be read: downloaded again)."
function osm_cache_remove(e::OSMCacheEntry)
    rm(e.path; force = true)
    endswith(e.path, ".json") && rm(e.path[1:end-length(".json")] * ".meta.json"; force = true)
    return nothing
end

"A cached answer's elements, or nothing if it cannot be read as an Overpass answer (cut short, corrupted)."
function osm_cache_elements(e::OSMCacheEntry)
    try
        j = JSON3.read(read(e.path))
        (j isa JSON3.Object && haskey(j, :elements)) || return nothing
        return j[:elements]
    catch x
        x isa InterruptException && rethrow()
        return nothing
    end
end

"""
Write a fetched answer for `tiles` into the cache; the entry (or nothing if the
folder cannot be written). If another writer is replacing the same entry at
that moment, its copy is used (`_write_replace`).
"""
function osm_cache_write(dir, tiles, body::Vector{UInt8}, j, url; rename = Base.Filesystem.rename)
    try
        mkpath(dir)
        key = bytes2hex(SHA.sha1(string(OSM_CACHE_VERSION, OSM_TILE_DEG, tiles)))[1:20]
        path = joinpath(dir, key * ".json")
        now = Dates.now(Dates.UTC)
        base = string(get(get(j, :osm3s, Dict()), :timestamp_osm_base, ""))
        meta = Dict("version" => OSM_CACHE_VERSION, "tile_deg" => OSM_TILE_DEG, "tiles" => [[t[1], t[2]] for t in tiles],
                    "fetched" => Dates.format(now, Dates.ISODateTimeFormat) * "Z", "overpass_url" => url,
                    "osm_base" => base, "attribution" => OSM_ATTRIBUTION, "license" => OSM_LICENSE)
        mpath = joinpath(dir, key * ".meta.json")
        _write_replace(path, body; rename)                # (the answer before its meta: a meta always has a whole body)
        _write_replace(mpath, JSON3.write(meta); rename)
        return OSMCacheEntry(path, Set(tiles), now, base)
    catch e
        e isa InterruptException && rethrow()
        @warn "VisServer: OSM buildings: cannot write the cache in $dir" exception = e
        return nothing
    end
end

# ---------------------------------------------------------------------------
# Fetching
# ---------------------------------------------------------------------------

"An Overpass failure; `too_big`: worth asking again for less (the query ran out of time or memory)."
struct OverpassError <: Exception
    msg     :: String
    too_big :: Bool
end
Base.showerror(io::IO, e::OverpassError) = print(io, e.msg)

"An OpenStreetMap job stopped because the server's run changed (`set_mesh!`, `set_replay!`)."
struct OSMCancelled <: Exception end
Base.showerror(io::IO, ::OSMCancelled) = print(io, "OpenStreetMap download stopped: another run was loaded")

# a pause of `p` s, in steps of at most 1 s with `check(0)` between (a job stops while it waits)
function _osm_pause(p, check)
    t1 = time() + p
    while (r = t1 - time()) > 0
        sleep(min(r, 1.0)); check(0.0)
    end
end

# the first words of a non-JSON answer (HTML or text), tags dropped
function _snippet(body)
    s = replace(String(copy(body)), r"<[^>]*>" => " ")
    s = strip(replace(s, r"\s+" => " "))
    return length(s) > 240 ? first(s, 240) * "…" : s
end

"POST a query: (status, headers, body). Generic User-Agent, no other identification."
function _overpass_post(url, query)
    r = HTTP.post(url, ["User-Agent" => OSM_USER_AGENT, "Content-Type" => "application/x-www-form-urlencoded",
                        "Accept" => "application/json"],
                  "data=" * HTTP.escapeuri(query);
                  status_exception = false, retry = false, connect_timeout = 30, readtimeout = OSM_TIMEOUT_S + 60)
    return (status = Int(r.status), headers = r.headers, body = Vector{UInt8}(r.body))
end

"""
    overpass_fetch(url, query; progress, post, tries = 4, wait = 15, check) → (body, parsed)

One Overpass request: `post(url, query)` (default: HTTP), again after a pause
(doubling from `wait` s, or the server's Retry-After) when the server is busy
(HTTP 429, 502, 503, 504), up to `tries` times. An `OverpassError` for other
failures — `too_big` only for a query that ran out of time or memory (the
answer's `remark`): an HTTP error (504 too) is no reason to ask for less.
`check(pause)` is called before each request and pause (it throws to stop:
`osm_fetch_tiles`' limits, a cancelled job).
"""
function overpass_fetch(url, query; progress = s -> nothing, post = _overpass_post, tries::Integer = 4, wait::Real = 15,
                        check = p -> nothing)
    w = Float64(wait)
    for k in 1:tries
        check(0.0)
        r = post(url, query)
        if r.status == 200
            j = try JSON3.read(r.body) catch; nothing end
            j isa JSON3.Object || throw(OverpassError("Overpass answered something else than JSON: " * _snippet(r.body), false))
            rem = string(get(j, :remark, ""))
            occursin("runtime error", rem) &&
                throw(OverpassError("Overpass: " * rem, occursin(r"timed out|out of memory|memory", rem)))
            haskey(j, :elements) || throw(OverpassError("Overpass: an answer without elements", false))
            return r.body, j
        elseif r.status in (429, 502, 503, 504) && k < tries
            ra = nothing
            for (h, v) in r.headers
                lowercase(String(h)) == "retry-after" && (ra = tryparse(Float64, strip(String(v))))
            end
            p = ra === nothing ? w : clamp(ra, 1.0, 300.0)
            check(p)
            progress("the Overpass server is busy (HTTP $(r.status)): trying again in $(round(Int, p)) s")
            _osm_pause(p, check); w *= 2
        else
            throw(OverpassError("Overpass: HTTP $(r.status): " * _snippet(r.body), false))
        end
    end
    throw(OverpassError("Overpass: no answer", false))                # (not reached)
end

"""
    osm_fetch_tiles(url, tiles, dir; progress, post, max_requests, max_seconds, cancelled) → Vector{OSMCacheEntry}

Download the buildings of `tiles` (sorted by row) in groups of
OSM_TILES_PER_REQUEST, one request after the other; a group that is too big
(`OverpassError.too_big`: the query ran out of time or memory) is split in two
and asked again. Each answer is cached in `dir`; the entries are returned (an
answer that could not be cached is kept in a temporary file, `temp`). At most
`max_requests` requests (retries and splits included) and `max_seconds` for
the whole job: beyond either it stops with an `OverpassError` (what was
downloaded is cached: asking again later continues). `cancelled()` true stops
it (`OSMCancelled`) before the next request or during a pause.
"""
function osm_fetch_tiles(url, tiles, dir; progress = s -> nothing, post = _overpass_post, wait::Real = 15,
                         max_requests::Integer = OSM_MAX_REQUESTS, max_seconds::Real = OSM_MAX_JOB_S,
                         cancelled = () -> false)
    out = OSMCacheEntry[]
    queue = osm_groups(tiles)
    done = 0; total = length(tiles); host = _host(url)
    t0 = time(); nposts = 0
    left() = "$(done) of $(total) tiles downloaded and cached: ask again later to continue"
    function check(pause)
        cancelled() && throw(OSMCancelled())
        time() + pause - t0 > max_seconds &&
            throw(OverpassError("OpenStreetMap download stopped: it would take over $(round(Int, max_seconds / 60)) min " *
                                "(the most for one job; $host busy or slow); " * left(), false))
        return nothing
    end
    function counted(u, q)
        nposts >= max_requests &&
            throw(OverpassError("OpenStreetMap download stopped after $(nposts) requests to $host (the most for one job); " * left(), false))
        nposts += 1
        return post(u, q)
    end
    while !isempty(queue)
        g = popfirst!(queue)
        progress("downloading OpenStreetMap buildings from $host: $(done) of $total tiles done, " *
                 "asking for $(length(g)) (the public server takes about a minute a request)")
        local body, j
        try
            body, j = overpass_fetch(url, overpass_query(osm_boxes(g)); progress, post = counted, wait, check)
        catch e
            if e isa OverpassError && e.too_big && length(g) > 1
                h = length(g) ÷ 2
                pushfirst!(queue, g[1:h], g[h+1:end])
                continue
            end
            rethrow()
        end
        ent = osm_cache_write(dir, g, body, j, url)
        if ent === nothing                                   # (deleted by osm_gather once read; else at exit)
            p = tempname(; cleanup = true) * ".json"; write(p, body)
            ent = OSMCacheEntry(p, Set(g), Dates.now(Dates.UTC), string(get(get(j, :osm3s, Dict()), :timestamp_osm_base, "")), true)
        end
        push!(out, ent)
        done += length(g)
    end
    return out
end

_host(url) = (m = match(r"^[a-z]+://([^/:]+)", string(url)); m === nothing ? string(url) : String(m[1]))

# ---------------------------------------------------------------------------
# The answer (/api/osm-buildings)
# ---------------------------------------------------------------------------

"""
    osm_fetch_allowed(req) → Bool

Whether a request may start an OpenStreetMap download: it carries the viewer's
header `X-FloodA5: 1` (a page of another origin cannot add it without a CORS
preflight, which this server does not grant) and its `Sec-Fetch-Site`, if the
browser sends one, is not `cross-site` or `same-site`. The Host check
(`_host_ok`) stops DNS rebinding; this stops a plain link or image elsewhere.
"""
function osm_fetch_allowed(req::HTTP.Request)
    strip(HTTP.header(req, "X-FloodA5", "")) == "1" || return false
    site = lowercase(strip(HTTP.header(req, "Sec-Fetch-Site", "")))
    return !(site in ("cross-site", "same-site"))
end

"The Overpass URL the server uses: `viewer_config` (config.json, `FLOODA5_OVERPASS_URL`, defaults.json)."
overpass_url(s::VisServer) = string(get(viewer_config(s), "overpass_url", DEFAULT_OVERPASS_URL))

# the deepest each cell was over the run: the model's /statistics, else the frames
function _osm_max_depth(s, n, nframes, frame)
    v = file_stat(s, "max_water_depth", HazardParams())
    v !== nothing && return v
    mx = fill(-Inf32, n)
    for k in 1:nframes
        d = frame(k)
        d === nothing && continue
        @inbounds for i in 1:n
            x = Float32(d[i]); isfinite(x) && x > mx[i] && (mx[i] = x)
        end
    end
    return mx
end

"""
    osm_answer(ob, lon, lat, elevation, times, frame, tiles) → (Dict, kept)

The `/api/osm-buildings` answer's buildings from parsed OSM buildings `ob`:
those whose point inside lies in one of `tiles` and that have cells (matched
as a tileset's: `building_cells`), each with its ground level (the lowest bed
of its cells: `elevation`, the model's datum), depths over the frames and
outlines (`rings`, 0-based CSR; each outer ring followed by its inner rings).
"""
function osm_answer(ob::OSMBuildings, lon, lat, elevation, times, frame, tiles)
    tileset = Set(tiles)
    f = ob.fp
    inarea = [isfinite(f.clon[b]) && osm_tile(f.clon[b], f.clat[b]) in tileset for b in eachindex(f.feature_id)]
    ob = osm_subset(ob, findall(inarea))
    offs, cells = building_cells(ob.fp, lon, lat)
    ground = [begin
                  g = Inf
                  for j in offs[b]:offs[b+1]-1
                      e = Float64(elevation[cells[j]]); isfinite(e) && e < g && (g = e)
                  end
                  g
              end for b in eachindex(ob.fp.feature_id)]
    keep = findall(b -> offs[b+1] > offs[b] && isfinite(ground[b]), eachindex(ob.fp.feature_id))
    sub = osm_subset(ob, keep)
    sub.fp.ground .= ground[keep]
    # the kept buildings' cells (CSR)
    noffs = ones(Int, length(keep) + 1); ncells = Int[]
    for (k, b) in enumerate(keep)
        append!(ncells, @view cells[offs[b]:offs[b+1]-1]); noffs[k+1] = length(ncells) + 1
    end
    D = building_depths(frame, length(times), noffs, ncells)
    d = _buildings_dict(sub.fp, noffs, D, times)
    d["height_source"] = sub.height_source
    r7(v) = round(v; digits = 7)
    d["rings"] = Dict{String,Any}("building" => sub.rings_bldg .- 1, "offsets" => sub.rings_off .- 1,
                                  "inner" => sub.rings_inner, "lon" => r7.(sub.rlon), "lat" => r7.(sub.rlat))
    return d, length(keep)
end

"""
    osm_gather(tiles, dir, url; refresh, cache_only, progress, post, cancelled) → (entries, elements, requests, missing)

The Overpass answers covering `tiles`: fresh cached ones (none with `refresh`),
the rest downloaded (`osm_fetch_tiles`, `requests` of them; with `cache_only`
nothing is downloaded and those tiles are returned as `missing`), and their
elements. A cached answer that cannot be read (cut short, corrupted, an
element of another shape: `osm_element_ok`) is deleted and its tiles
downloaded again, so one bad file does not fail every load until it expires.
An answer kept in a temporary file (the cache could not be written) is
deleted once read.
"""
function osm_gather(tiles, dir, url; refresh::Bool = false, cache_only::Bool = false, progress = s -> nothing,
                    post = _overpass_post, cancelled = () -> false)
    use, missing_ = refresh ? (OSMCacheEntry[], collect(tiles)) : osm_cache_plan(tiles, osm_cache_entries(dir))
    els = Any[]; good = OSMCacheEntry[]
    for e in use
        x = osm_cache_elements(e)
        x !== nothing && !all(osm_element_ok, x) && (x = nothing)
        if x === nothing
            @warn "VisServer: OSM buildings: a cached answer cannot be read; downloading its tiles again" path = e.path
            osm_cache_remove(e)
        else
            push!(good, e); append!(els, x)
        end
    end
    covered = Set{Tuple{Int,Int}}()
    for e in good; union!(covered, e.tiles); end
    missing_ = [t for t in tiles if !(t in covered)]
    nreq = 0
    if !isempty(missing_) && !cache_only
        got = osm_fetch_tiles(url, missing_, dir; progress, post, cancelled)
        nreq = length(got)
        for e in got
            x = osm_cache_elements(e)
            e.temp && rm(e.path; force = true)
            x === nothing && error("OpenStreetMap buildings: a downloaded answer cannot be read again ($(e.path))")
            push!(good, e); append!(els, x)
        end
        missing_ = eltype(missing_)[]
    end
    progress("reading the buildings…")
    return good, els, nreq, missing_
end

function _osm_task(s, m, times, frame, wet, mode, url, progress, cancel; post = _overpass_post)
    progress[] = "finding the flooded area…"
    mx = _osm_max_depth(s, m.n_cells, length(times), frame)
    w = [x >= wet for x in mx]
    tiles = osm_tiles(m.lon, m.lat, w)
    base = Dict{String,Any}("status" => "ready", "source" => "osm", "attribution" => OSM_ATTRIBUTION,
                            "license" => OSM_LICENSE, "overpass" => _host(url), "wet_depth_m" => wet,
                            "tile_deg" => OSM_TILE_DEG, "tiles" => length(tiles), "requests" => 0, "cached_parts" => 0,
                            "area_km2" => round(_tiles_area(tiles); digits = 2))
    if isempty(tiles)
        merge!(base, _buildings_dict(Footprints(String[], String[], String[], Float64[], Float64[], Float64[], Int[], [1],
                                                Float64[], Float64[], Float64[], Float64[], "EPSG:4326"),
                                     [1], zeros(Float32, 0, length(times)), times))
        base["height_source"] = String[]
        base["rings"] = Dict("building" => Int[], "offsets" => [0], "inner" => Bool[], "lon" => Float64[], "lat" => Float64[])
        base["note"] = "no cell was ever $(wet) m deep or more: no buildings asked for"
        return base
    end
    length(tiles) > OSM_MAX_TILES &&
        error("the flooded area covers $(length(tiles)) tiles of $(OSM_TILE_DEG)° (about $(round(Int, _tiles_area(tiles))) km²), " *
              "more than the $(OSM_MAX_TILES) asked of Overpass at most")
    dir = osm_cache_dir()
    cancel[] && throw(OSMCancelled())
    use, els, nreq, miss = osm_gather(tiles, dir, url; refresh = mode === :refresh, cache_only = mode === :update,
                                      progress = p -> (progress[] = p), post, cancelled = () -> cancel[])
    base["cached_parts"] = length(use) - nreq
    base["requests"] = nreq
    base["tiles_missing"] = length(miss)          # (`update`: tiles of the area no cached answer covers, not downloaded)
    ob = osm_buildings(els)
    progress[] = "matching $(length(ob.fp.feature_id)) buildings to the mesh and reading their depths…"
    d, _ = osm_answer(ob, m.lon, m.lat, m.elevation, times, frame, tiles)
    merge!(base, d)
    base["fetched"] = isempty(use) ? nothing : Dates.format(minimum(e.fetched for e in use), Dates.ISODateTimeFormat) * "Z"
    bases = filter(!isempty, [e.base for e in use])
    base["osm_base"] = isempty(bases) ? nothing : minimum(bases)
    return base
end

# km² of tiles (spherical)
_tiles_area(tiles; deg = OSM_TILE_DEG) =
    sum((6371.0 * π / 180)^2 * deg^2 * cosd((t[2] + 0.5) * deg) for t in tiles; init = 0.0)

"""
    run_osm_buildings(s, q) → Dict (the /api/osm-buildings answer)

`q`: the query — `fetch=1` starts the work if it has not been done for this
run, its frames and `wet` (only then is Overpass asked: never without it);
`fetch=refresh` downloads again ignoring the cache; `fetch=update` (a live
run's new frames) matches the buildings to the frames now from the cache
only — tiles of the area no cached answer covers are not downloaded but
counted (`tiles_missing`; a later `fetch=1` downloads them); `wet` (m,
default OSM_WET_DEPTH): the depth a cell must have reached to mark its tiles.
Without `fetch`: `{status: "idle", …}` until asked, then "computing" (with
`progress`), "ready" (the answer) or "failed" (`error`; asking again retries).

`fetch_ok`: whether the request may start work (`osm_fetch_allowed`: the
viewer's own header). Without it a `fetch` is "refused" — a page of another
site could otherwise send the run's flooded area to Overpass with a plain
link. One OpenStreetMap job runs at a time: a `fetch` for another `wet`
while one runs "failed" (busy) — also while a job of a run replaced by
`set_mesh!`/`set_replay!` is stopping (`osm_reset_jobs!`). A job is kept per
`wet` (not per live frame: polls find it while frames arrive); a `fetch`
after new live frames starts it again.
"""
function run_osm_buildings(s::VisServer, q::AbstractDict; fetch_ok::Bool = true, post = _overpass_post)
    fq = string(get(q, "fetch", ""))
    want = fq in ("1", "true", "yes", "refresh", "update")
    mode = fq == "refresh" ? :refresh : fq == "update" ? :update : :fetch
    w = something(tryparse(Float64, string(get(q, "wet", ""))), OSM_WET_DEPTH)
    wet = isfinite(w) ? clamp(w, OSM_MIN_WET, 10.0) : OSM_WET_DEPTH
    url = overpass_url(s)
    idle = Dict{String,Any}("status" => "idle", "source" => "osm", "overpass" => _host(url),
                            "attribution" => OSM_ATTRIBUTION, "license" => OSM_LICENSE)
    want && !fetch_ok && return merge(idle, Dict("status" => "refused",
        "error" => "a download is started only by the viewer (header X-FloodA5: 1, same origin)"))
    s.mesh === nothing && return merge(idle, Dict("status" => "failed", "error" => "no mesh yet"))
    entry = lock(s.lock) do
        f = s.frames
        stamp = f isa LiveFrames ? f.next : 0
        key = (:osm, wet)
        e = get(s.buildings, key, nothing)
        # (again: a refresh; new live frames; a fetch=1 after a cache-only update, which may have left tiles out)
        if want && (e === nothing || (istaskdone(e.task) && (mode === :refresh || e.stamp != stamp ||
                                                             (mode === :fetch && e.mode === :update))))
            for (k, o) in s.buildings
                _isosm(k) && k != key && !istaskdone(o.task) && return k[1] === :osm_stopping ? :stopping : :busy
            end
            m = s.mesh
            if f isa LiveFrames
                times = copy(f.t); data = [get(d, "water_depth", nothing) for d in f.data]
                frame = k -> data[k]
            else
                times = f.t; rd = f.read
                frame = k -> rd(k, "water_depth")
            end
            prog = Ref("starting…"); cancel = Threads.Atomic{Bool}(false)
            task = Threads.@spawn _osm_task(s, m, times, frame, wet, mode, url, prog, cancel; post)
            filter!(kv -> !_isosm(kv[1]), s.buildings)          # the other answers (done: one job at a time)
            e = s.buildings[key] = (task = task, progress = prog, stamp = stamp, cancel = cancel, mode = mode)
        end
        e
    end
    entry === :busy && return merge(idle, Dict("status" => "failed",
        "error" => "another OpenStreetMap download is running: ask again when it has finished"))
    entry === :stopping && return merge(idle, Dict("status" => "failed",
        "error" => "the OpenStreetMap download of the run shown before is stopping: ask again in a minute"))
    entry === nothing && return idle
    task, prog = entry.task, entry.progress
    istaskdone(task) || return merge(idle, Dict("status" => "computing", "progress" => prog[]))
    try
        return fetch(task)
    catch e
        lock(s.lock) do; filter!(kv -> kv[2] !== entry, s.buildings); end
        err = e isa TaskFailedException ? e.task.exception : e
        return merge(idle, Dict("status" => "failed", "error" => sprint(showerror, err)))
    end
end

# an OpenStreetMap job's key in s.buildings: (:osm, wet), or (:osm_stopping, n) for one of a replaced run
_isosm(k) = k isa Tuple && !isempty(k) && k[1] in (:osm, :osm_stopping)

"""
    osm_reset_jobs!(s)

For `set_mesh!` / `set_replay!` (under `s.lock`), instead of forgetting the
buildings' tasks: every answer is dropped, but an OpenStreetMap job still
running is told to stop (before its next request, or during a pause) and
kept as `(:osm_stopping, n)` until it has, so that no second download starts
beside it (one job at a time).
"""
function osm_reset_jobs!(s::VisServer)
    stopping = [(k, e) for (k, e) in s.buildings if _isosm(k) && !istaskdone(e.task)]
    empty!(s.buildings)
    for (n, (_, e)) in enumerate(stopping)
        e.cancel[] = true
        s.buildings[(:osm_stopping, n)] = e
    end
    return s
end
