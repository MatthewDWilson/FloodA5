# viewer_basemaps.jl — basemaps and terrain for the globe viewers (0.9.5):
# the checks of a basemap file and `/api/basemaps`. Included in
# VisualisationServer (uses its `_js_length`, `_is_number`, `_keys_only`,
# `flooda5_key`, `HTTP`, `JSON3`). The viewer applies the same rules
# (viewer-common/js/basemaps.js); the format: docs/DATA_FORMATS.md §6.

"Limits of a basemap file (the same as the viewer's, viewer-common/js/basemaps.js `LIMITS`)."
const BASEMAP_LIMITS = (max_entries = 64, max_bytes = 64 * 1024, max_label = 60, max_group = 40,
                        max_url = 2048, max_attribution = 400, max_text = 200, max_zoom = 24)
const BASEMAP_IMAGERY = ("xyz", "wmts", "wms")
const BASEMAP_TERRAIN = ("terrarium", "terrain-rgb", "quantized-mesh")
const BASEMAP_TILESETS = ("3dtiles",)
const BASEMAP_KINDS = (BASEMAP_IMAGERY..., BASEMAP_TERRAIN..., BASEMAP_TILESETS...)
"Ids of the engines' built-in basemaps (and `terrain`, terrain + OSM before 0.9.5)."
const BASEMAP_RESERVED = ("google3d", "none", "flat", "terrain", "cesium-world-terrain")
const _BM_COMMON = ("id", "label", "kind", "url", "attribution", "attributionUrl", "group", "key", "keyPlacement",
                    "minZoom", "maxZoom", "bounds")
const _BM_PER_KIND = Dict(
    "xyz" => ("subdomains", "projection", "tileSize"),
    "wmts" => ("subdomains", "projection", "tileSize", "layer", "style", "tileMatrixSet", "format", "matrixIdPrefix"),
    "wms" => ("projection", "tileSize", "layers", "styles", "format", "version"),
    "terrarium" => ("subdomains", "projection", "tileSize", "heights"),
    "terrain-rgb" => ("subdomains", "projection", "tileSize", "heights"),
    "quantized-mesh" => ("heights",),
    "3dtiles" => ("heights", "base"))
const _BM_XYZ = ("z", "x", "y", "-y", "s", "key")
const _BM_PLACEHOLDERS = Dict("xyz" => _BM_XYZ, "terrarium" => _BM_XYZ, "terrain-rgb" => _BM_XYZ,
    "wmts" => ("TileMatrix", "TileRow", "TileCol", "TileMatrixSet", "Style", "s", "key"),
    "wms" => ("key",), "quantized-mesh" => ("key",), "3dtiles" => ("key",))
const _BM_MAX_ZOOM = Dict("xyz" => 19, "wmts" => 19, "wms" => 19, "terrarium" => 15, "terrain-rgb" => 15,
                          "quantized-mesh" => 15)

function _bm_text(s, max)
    s isa AbstractString || return nothing
    t = String(strip(s))
    return 1 <= _js_length(t) <= max && !any(iscntrl, t) ? t : nothing
end
_bm_url(s) = (s isa AbstractString && length(s) <= BASEMAP_LIMITS.max_url &&
              occursin(r"^https?://[^\s/?#]+"i, s) && !occursin(r"[\s\"'<>\\`]", s) && !any(iscntrl, s)) ? String(s) : nothing
"A tileset the replay server serves (`--tiles`): /tiles/<name>/….json."
_bm_local_tiles(s) = s isa AbstractString && occursin(r"^/tiles/[a-z0-9][a-z0-9_.-]{0,39}/[A-Za-z0-9_./-]*\.json$", s) &&
                     !occursin("..", s) ? String(s) : nothing
_bm_placeholders(url) = [String(m.captures[1]) for m in eachmatch(r"\{([^{}]*)\}", url)]
_bm_int(v, lo, hi) = v isa Real && !(v isa Bool) && isfinite(v) && isinteger(v) && lo <= v <= hi

"JSON3 values → plain Dict{String,Any} / Vector{Any}."
_plain(x::AbstractDict) = Dict{String,Any}(String(k) => _plain(v) for (k, v) in x)
_plain(x::AbstractVector) = Any[_plain(v) for v in x]
_plain(x) = x

"""
    validate_basemap(e; served = false) → (entry, nothing) | (nothing, error message)

Check one basemap entry (docs/DATA_FORMATS.md §6, basemap files) as the
viewer does (viewer-common/js/basemaps.js `validateBasemap`): no unknown or
misplaced fields; id, label, kind, url and attribution required;
placeholders, subdomains, projection, tile size, zooms, bounds, the kind's
own fields, and the key's name and placement. Returns the entry with the
defaults filled in. `served`: an entry as `/api/basemaps` gives it.
"""
function validate_basemap(e; served::Bool = false)
    L = BASEMAP_LIMITS
    e isa AbstractDict || return nothing, "a basemap must be an object"
    e = _plain(e)
    id = get(e, "id", nothing)
    (id isa AbstractString && occursin(r"^[a-z0-9][a-z0-9_.-]{0,39}$", id)) ||
        return nothing, "an id is 1–40 characters: a–z, 0–9, \"_\", \".\", \"-\" (starting with a letter or digit)"
    bad(msg) = (nothing, "\"$id\": $msg")
    id in BASEMAP_RESERVED && return bad("this id is reserved for a built-in basemap")
    kind = get(e, "kind", nothing)
    kind in BASEMAP_KINDS || return bad("kind must be one of $(join(BASEMAP_KINDS, ", "))")
    allowed = (_BM_COMMON..., _BM_PER_KIND[kind]..., (served ? ("available", "reason") : ())...)
    for k in keys(e)
        k in allowed || return bad("unknown or misplaced field \"$k\" for kind $kind")
    end
    label = _bm_text(get(e, "label", nothing), L.max_label)
    label === nothing && return bad("label must be text of 1–$(L.max_label) characters")
    attribution = _bm_text(get(e, "attribution", nothing), L.max_attribution)
    attribution === nothing && return bad("attribution is required: text of 1–$(L.max_attribution) characters")
    out = Dict{String,Any}("id" => String(id), "label" => label, "kind" => kind, "attribution" => attribution)
    if haskey(e, "attributionUrl")
        u = _bm_url(e["attributionUrl"])
        (u === nothing || !isempty(_bm_placeholders(u))) && return bad("attributionUrl must be an http(s) link")
        out["attributionUrl"] = u
    end
    if haskey(e, "group")
        g = _bm_text(e["group"], L.max_group)
        g === nothing && return bad("group must be text of 1–$(L.max_group) characters")
        out["group"] = g
    end
    url = _bm_url(get(e, "url", nothing))
    kind == "3dtiles" && url === nothing && (url = _bm_local_tiles(get(e, "url", nothing)))
    url === nothing && return bad(kind == "3dtiles" ?
        "url must be the http(s) URL of a tileset.json, or /tiles/<name>/…json (a folder the replay server serves)" :
        "url must be an http(s) URL of at most $(L.max_url) characters, without spaces or quotes")
    out["url"] = url
    ph = _bm_placeholders(url)
    for p in ph
        p in _BM_PLACEHOLDERS[kind] || return bad("{$p} is not a placeholder of kind $kind")
    end
    occursin(r"[{}]", replace(url, r"\{[^{}]*\}" => "")) && return bad("unbalanced braces in url")
    if kind in ("xyz", "terrarium", "terrain-rgb")
        ("z" in ph && "x" in ph && ("y" in ph || "-y" in ph)) || return bad("url needs {z}, {x} and {y} (or {-y})")
    end
    if kind == "wmts"
        n = count(p -> p in ph, ("TileMatrix", "TileRow", "TileCol"))
        n in (0, 3) || return bad("a RESTful WMTS url needs {TileMatrix}, {TileRow} and {TileCol} (or none of them: KVP)")
    end
    if haskey(e, "subdomains")
        sd = e["subdomains"]
        (sd isa AbstractVector && 1 <= length(sd) <= 10 &&
         all(s -> s isa AbstractString && occursin(r"^[A-Za-z0-9-]{1,20}$", s), sd)) ||
            return bad("subdomains: 1–10 names (letters, digits, \"-\")")
        "s" in ph || return bad("subdomains need {s} in the url")
        out["subdomains"] = String.(sd)
    elseif "s" in ph
        return bad("{s} needs subdomains")
    end
    if kind == "3dtiles"
        # a 3D tileset: no grid or zooms; its heights and the imagery under it
        for z in ("minZoom", "maxZoom")
            haskey(e, z) && return bad("$z does not apply to kind 3dtiles")
        end
        h = get(e, "heights", "ellipsoid")
        h in ("ellipsoid", "geoid") || return bad("heights must be \"ellipsoid\" or \"geoid\"")
        out["heights"] = h
        if haskey(e, "base")
            b = e["base"]
            (b isa AbstractString && occursin(r"^[a-z0-9][a-z0-9_.-]{0,39}$", b) && b != id) ||
                return bad("base is the id of an imagery basemap")
            out["base"] = String(b)
        end
    else
        proj = get(e, "projection", "EPSG:3857")
        proj in ("EPSG:3857", "EPSG:4326") || return bad("projection must be EPSG:3857 or EPSG:4326")
        kind == "quantized-mesh" || (out["projection"] = proj)
        ts = get(e, "tileSize", 256)
        (ts isa Real && !(ts isa Bool) && ts in (256, 512)) || return bad("tileSize must be 256 or 512")
        kind == "quantized-mesh" || (out["tileSize"] = Int(ts))
        for z in ("minZoom", "maxZoom")
            haskey(e, z) && !_bm_int(e[z], 0, L.max_zoom) && return bad("$z must be an integer from 0 to $(L.max_zoom)")
        end
        out["minZoom"] = Int(get(e, "minZoom", 0))
        out["maxZoom"] = Int(get(e, "maxZoom", _BM_MAX_ZOOM[kind]))
        out["minZoom"] > out["maxZoom"] && return bad("minZoom is above maxZoom")
    end
    if haskey(e, "bounds")
        b = e["bounds"]
        (b isa AbstractVector && length(b) == 4 && all(v -> v isa Real && !(v isa Bool) && isfinite(v), b) &&
         b[1] >= -180 && b[3] <= 180 && b[2] >= -90 && b[4] <= 90 && b[1] < b[3] && b[2] < b[4]) ||
            return bad("bounds must be [west, south, east, north] in degrees, west < east, south < north")
        out["bounds"] = Float64.(b)
    end
    # the kind's own text fields
    function text!(name, required, dflt = nothing)
        if !haskey(e, name)
            required && return "$name is required for kind $kind"
            dflt === nothing || (out[name] = dflt)
            return nothing
        end
        v = e[name]
        (v isa AbstractString && _js_length(v) <= L.max_text && !any(iscntrl, v) &&
         !occursin(r"[\s\"'<>&?#{}]", v) && !(required && isempty(v))) ||
            return "$name must be text of at most $(L.max_text) characters without spaces, quotes or & ? # { }"
        out[name] = String(v)
        return nothing
    end
    err = nothing
    if kind == "wmts"
        for (n, r, d) in (("layer", true, nothing), ("style", false, "default"), ("tileMatrixSet", true, nothing),
                          ("format", false, "image/png"), ("matrixIdPrefix", false, ""))
            err = text!(n, r, d); err === nothing || break
        end
    elseif kind == "wms"
        for (n, r, d) in (("layers", true, nothing), ("styles", false, ""), ("format", false, "image/png"))
            err = text!(n, r, d); err === nothing || break
        end
        if err === nothing
            v = get(e, "version", "1.3.0")
            v in ("1.1.1", "1.3.0") ? (out["version"] = v) : (err = "version must be \"1.1.1\" or \"1.3.0\"")
        end
    end
    err === nothing || return bad(err)
    kind in ("terrarium", "terrain-rgb") && out["projection"] != "EPSG:3857" && return bad("terrain tiles are in EPSG:3857")
    if kind in BASEMAP_TERRAIN
        h = get(e, "heights", kind == "quantized-mesh" ? "ellipsoid" : "geoid")
        h in ("ellipsoid", "geoid") || return bad("heights must be \"ellipsoid\" or \"geoid\"")
        out["heights"] = h
    end
    if haskey(e, "key")
        k = e["key"]
        (k isa AbstractString && occursin(r"^FLOODA5_[A-Z0-9_]{1,60}$", k)) ||
            return bad("key is the name of a key: FLOODA5_ and capitals, digits, \"_\"")
        out["key"] = String(k)
    end
    if served
        haskey(e, "keyPlacement") && return bad("a served entry has no keyPlacement")
        a = get(e, "available", true)
        a isa Bool || return bad("available must be true or false")
        out["available"] = a
        if haskey(e, "reason")
            r = _bm_text(e["reason"], L.max_text)
            r === nothing && return bad("reason must be text")
            out["reason"] = r
        end
        a && "key" in ph && return bad("an available entry has no {key} left in its url")
        return out, nothing
    end
    kp = get(e, "keyPlacement", nothing)
    if kp !== nothing
        (kp isa AbstractString && (kp == "path" || occursin(r"^query:[A-Za-z0-9_.-]{1,40}$", kp))) ||
            return bad("keyPlacement must be \"path\" or \"query:<parameter>\"")
        haskey(out, "key") || return bad("keyPlacement needs a key")
        out["keyPlacement"] = String(kp)
    elseif haskey(out, "key")
        "key" in ph || return bad("a key needs keyPlacement (\"query:<parameter>\") or {key} in the url")
        out["keyPlacement"] = "path"
    end
    "key" in ph && get(out, "keyPlacement", nothing) != "path" &&
        return bad("{key} in the url needs a key with keyPlacement \"path\"")
    get(out, "keyPlacement", nothing) == "path" && !("key" in ph) &&
        return bad("keyPlacement \"path\" needs {key} in the url")
    return out, nothing
end

"""
    validate_basemaps(doc) → (entries, nothing) | (nothing, error message)

Check a basemap file: `{"flooda5_basemaps": 1, "basemaps": [...]}` and no
other keys, 0–64 entries (`validate_basemap`), ids unique.
"""
function validate_basemaps(doc)
    (doc isa AbstractDict && _keys_only(doc, ("flooda5_basemaps", "basemaps")) &&
     _is_number(get(doc, "flooda5_basemaps", nothing)) && doc["flooda5_basemaps"] == 1) ||
        return nothing, "not a basemap file ({\"flooda5_basemaps\": 1, \"basemaps\": [...]})"
    bs = get(doc, "basemaps", nothing)
    (bs isa AbstractVector && length(bs) <= BASEMAP_LIMITS.max_entries) ||
        return nothing, "0–$(BASEMAP_LIMITS.max_entries) basemaps are needed"
    out = Any[]; seen = Set{String}()
    for b in bs
        x, err = validate_basemap(b)
        x === nothing && return nothing, err
        x["id"] in seen && return nothing, "\"$(x["id"])\" appears twice"
        push!(seen, x["id"]); push!(out, x)
    end
    return out, nothing
end

"The url of a checked entry with the key `value` in its place, encoded (the viewer's `withKey`)."
function basemap_url_with_key(e::AbstractDict, value::AbstractString)
    haskey(e, "key") || return e["url"]
    v = HTTP.escapeuri(value)
    url = e["url"]
    e["keyPlacement"] == "path" && return replace(url, "{key}" => v)
    param = e["keyPlacement"][7:end]
    sep = occursin('?', url) ? (endswith(url, "?") || endswith(url, "&") ? "" : "&") : "?"
    return string(url, sep, param, "=", v)
end

"""
    resolve_basemaps(entries; key = flooda5_key) → Vector

The served form of checked entries: each entry's key (`key`, a FLOODA5_*
name looked up with `io/FloodA5Keys.jl`) put in its url and `available =
true`; or, without the key, `available = false` and a `reason` that names
the key (never a value). `keyPlacement` is dropped.
"""
function resolve_basemaps(entries; key = flooda5_key)
    return map(entries) do e
        o = Dict{String,Any}(k => v for (k, v) in e if k != "keyPlacement")
        if !haskey(e, "key")
            o["available"] = true
        else
            v = key(e["key"])
            if isempty(v)
                o["available"] = false
                o["reason"] = "needs the key $(e["key"]) (keys.json or the environment)"
            else
                o["url"] = basemap_url_with_key(e, v)
                o["available"] = true
            end
        end
        o
    end
end

"""
    tileset_basemap(name, folder) → Dict

The basemap entry of a local tileset the server serves (`local_tilesets`):
id `tiles-<name>`, kind 3dtiles, url `/tiles/<name>/tileset.json`, heights
ellipsoid, group "Local 3D tiles". Its attribution comes from the folder's
attribution.json (`{"sources": [{"attribution": …}, …]}`, as 3DGeo-Tiles
writes it; `_tileset_attribution`), else the first line of text of its
ATTRIBUTION.md (or README.md) that is not a heading or a "Licence:" line,
else "3D tiles: <name>". For another label, attribution or base imagery, add an
entry with the same url to basemaps.local.json: it replaces this one.
"""
function tileset_basemap(name::AbstractString, folder::AbstractString)
    attribution = something(_tileset_attribution(joinpath(folder, "attribution.json")), "3D tiles: $name")
    for f in ("ATTRIBUTION.md", "README.md")
        attribution == "3D tiles: $name" || break
        p = joinpath(folder, f)
        isfile(p) || continue
        lines = try readlines(p) catch; String[] end
        i = findfirst(l -> (s = strip(l); !isempty(s) && !startswith(s, "#") && !startswith(s, "---") &&
                            !occursin(r"^[-*]?\s*licen[cs]e\s*:"i, s)), lines)
        i === nothing && continue
        # Markdown links → their text; emphasis and code marks dropped
        line = replace(strip(lines[i]), r"\[([^\]]*)\]\([^)]*\)" => s"\1", r"[*_`]" => "")
        t = _bm_text(first(line, BASEMAP_LIMITS.max_attribution), BASEMAP_LIMITS.max_attribution)
        t === nothing || (attribution = t; break)
    end
    return Dict{String,Any}("id" => "tiles-$name", "label" => first(String(name), BASEMAP_LIMITS.max_label),
                            "kind" => "3dtiles", "url" => "/tiles/$name/tileset.json", "attribution" => attribution,
                            "heights" => "ellipsoid", "group" => "Local 3D tiles")
end

"""
    _tileset_attribution(path) → String or nothing

One line from an attribution.json's `sources[].attribution` texts: sources
of one holder joined ("A, B © Holder"), a text that only starts another
dropped, "; " between them, within the 400-character
limit (one that does not fit is left out). Nothing if the file is missing or has none.
"""
function _tileset_attribution(path::AbstractString)
    isfile(path) && filesize(path) <= 1 << 20 || return nothing
    texts = try
        j = JSON3.read(read(path, String))
        src = j isa JSON3.Object ? get(j, :sources, nothing) : nothing
        src isa AbstractVector || return nothing
        String[strip(string(s[:attribution])) for s in src if s isa JSON3.Object && get(s, :attribution, nothing) isa AbstractString]
    catch e
        e isa InterruptException && rethrow()
        return nothing
    end
    texts = unique(filter(!isempty, texts))
    isempty(texts) && return nothing
    # "Product © Holder" → products grouped under their holder, in first-seen order
    holders = String[]; products = Dict{String,Vector{String}}()
    for t in texts
        k = findfirst('©', t)
        prod, holder = k === nothing || k == firstindex(t) ? ("", t) : (strip(t[1:prevind(t, k)]), strip(t[k:end]))
        haskey(products, holder) || (push!(holders, holder); products[holder] = String[])
        isempty(prod) || push!(products[holder], prod)
    end
    # a holder text that only starts a longer one says nothing more
    keep = [h for h in holders if isempty(products[h]) ? !any(o -> o != h && startswith(o, rstrip(h, ['.', ';', ' '])), holders) : true]
    parts = [rstrip(isempty(products[h]) ? h : join(products[h], ", ") * " " * h, ['.', ';', ' ']) for h in keep]
    out = ""
    for p in parts
        cand = isempty(out) ? p : out * "; " * p
        length(cand) <= BASEMAP_LIMITS.max_attribution || continue
        out = cand
    end
    return _bm_text(isempty(out) ? first(parts[1], BASEMAP_LIMITS.max_attribution) : out, BASEMAP_LIMITS.max_attribution)
end

"Read and check one basemap file → (entries, error or nothing); a missing file has none."
function _read_basemap_file(f::AbstractString)
    isfile(f) || return Any[], nothing
    try
        filesize(f) > BASEMAP_LIMITS.max_bytes && return Any[], "larger than 64 KiB"
        bs, e = validate_basemaps(JSON3.read(read(f, String)))
        return bs === nothing ? (Any[], e) : (bs, nothing)
    catch e
        e isa InterruptException && rethrow()
        return Any[], "not readable as JSON"
    end
end

"""
    shared_basemaps(s) / shared_basemaps(dir; key = flooda5_key) → Dict

`/api/basemaps`: the entries of `basemaps.json` in `visualisation/viewer-common/`
(in the repository: the ready-made basemaps), then those of
`basemaps.local.json` beside it (optional, git-ignored: the user's own; group
"Your basemaps" unless an entry names one). Each file is checked as a whole
(`validate_basemaps`); a file that fails, or reuses an id, is left out and
named in `"error"`. The entries are resolved with their keys
(`resolve_basemaps`): `{"flooda5_basemaps": 1, "basemaps": [...], "error"?}`.
Read on each request; neither file is served as a static file. Key values
go only into this answer, never into a log.
"""
shared_basemaps(s::VisServer) = shared_basemaps(joinpath(s.viz_dir, "viewer-common"); tiles = s.tiles)
function shared_basemaps(dir::AbstractString; key = flooda5_key, tiles::AbstractDict = Dict{String,String}())
    entries = Any[]; errs = String[]; seen = Set{String}()
    for (name, group) in (("basemaps.json", nothing), ("basemaps.local.json", "Your basemaps"))
        bs, err = _read_basemap_file(joinpath(dir, name))
        if err === nothing
            i = findfirst(b -> b["id"] in seen, bs)
            i === nothing || (err = "\"$(bs[i]["id"])\" is already defined")
        end
        if err !== nothing
            push!(errs, "$name: $err")
            @warn "VisServer: $name ignored: $err" path = joinpath(dir, name)
            continue
        end
        for b in bs
            push!(seen, b["id"])
            group === nothing || haskey(b, "group") || (b["group"] = group)
            push!(entries, b)
        end
    end
    # the server's own tilesets (local_tilesets), unless a file already shows one (same url)
    urls = Set(get(b, "url", "") for b in entries)
    for name in sort!(collect(keys(tiles)))
        e = tileset_basemap(name, tiles[name])
        e["url"] in urls || e["id"] in seen || push!(entries, e)
    end
    out = Dict{String,Any}("flooda5_basemaps" => 1, "basemaps" => resolve_basemaps(entries; key))
    isempty(errs) || (out["error"] = join(errs, "; "))
    return out
end
