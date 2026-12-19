# VisualisationServer.jl
# ----------------------
# HTTP + WebSocket server for the web globe viewers — visualisation/cesium/
# (CesiumJS) and visualisation/giro3d/ (Giro3D), which share
# visualisation/viewer-common/ — for a running simulation (`--vis cesium`,
# `--vis giro3d`) or a recorded one (replay of an HDF5 output,
# visualisation/web_replay.jl). Plain HTTP.jl, no framework.
#
# The protocol (version 2, docs/DATA_FORMATS.md §6) is independent of the
# rendering engine: a binary mesh once, then per-frame Float32 arrays fetched
# on demand, one variable at a time, plus a WebSocket for notifications.
#
#   GET /                          → redirect to /viz/<viewer>/index.html
#   GET /viz/<dir>/<path>          → static files of the viewers (<dir>: cesium,
#                                    giro3d, viewer-common; no "..", no absolute paths)
#   GET /api/config                → viewer configuration (ion token, Cesium URL, …)
#   GET /api/info                  → run description, protocol version, state
#   GET /api/mesh                  → binary mesh (see `encode_mesh`); 204 until set
#   GET /api/frames                → {complete, frames: [{id, t}]}
#   GET /api/frames/{id}/{var}     → raw little-endian Float32[n_cells]; {var} may be a
#                                    hazard variable (HAZARD_VARS), with its parameters
#                                    in the query (`hazard_params`: landuse, mass, …)
#   GET /api/ranges?wet=0.05       → each variable's 2nd/98th percentiles over the run (`run_ranges`;
#                                    hazard variables too, with the hazard parameters; the
#                                    static layers over all their cells: `static_ranges`)
#   GET /api/stats/{name}?…        → a statistic over the run (STAT_VARS: max_water_depth,
#                                    time_first_flooded, …), Float32[n_cells] (`run_stats`)
#   GET /api/buildings/{tileset}   → the buildings of a local tileset's companion layer and the
#                                    depth at each over the run (viewer_buildings.jl; JSON,
#                                    "computing" until ready; /api/info "buildings")
#   GET /api/osm-buildings?fetch=1 → OpenStreetMap buildings of the run's flooded area, fetched
#                                    from the Overpass API only when asked (viewer_osm.jl;
#                                    "idle" until then, "computing" with progress, "ready");
#                                    a fetch needs the viewer's header X-FloodA5: 1 (else 403)
#   GET /api/static/{name}         → a static per-cell layer, an input that has no time
#                                    (manning_n, …: /api/info "static"), Float32[n_cells]
#                                    (`set_static!`, `static_data`)
#   GET /api/cell/{i}?frame={id}   → one cell (0-based index): id, centre, values (the
#                                    static layers' always; the frame's with frame=)
#   GET /api/series/{i}?var=V      → one cell's values of V over the frames kept (`series_data`)
#   GET /api/run                   → the run record (`set_run!`; {} until set)
#   GET /api/inputs                → the run's resolved inputs (`set_inputs!`: FloodA5Output.inputs_json —
#                                    sources, rainfall, boundaries, applied; {"available": false} until set)
#   GET /api/about                 → variable descriptions (io/variables.toml)
#   GET /api/palettes              → a group's shared palettes: viewer-common/palettes.json
#                                    if present, validated (`shared_palettes`)
#   GET /api/basemaps              → basemaps and terrain: viewer-common/basemaps.json (+ basemaps.local.json),
#                                    validated, keys substituted (`shared_basemaps`, viewer_basemaps.jl)
#
# The viewer can also read an output file from the user's computer itself
# (viewer-common/js/local/: h5wasm in a worker answers the same /api), and
# runs without this server from a static web host (defaults.json, about.json).
#   WS  /api/live                  → hello, mesh, frame, reindex, complete (JSON)
#
# Every request must carry a Host header naming localhost / 127.0.0.1 (a
# guard against DNS rebinding: /api/config can hold a Cesium ion token), and
# the server listens on 127.0.0.1 only.
#
# Live frames (0.15.1, projectinstructions/FloodA5_LargeMesh_Viewers_2026-12.md
# §4) are taken only while a viewer is connected (a WebSocket client; the
# first frame always, and one at once when a client connects), at most one
# per `interval` seconds of wall-clock time: `min_interval`, or more where
# the last frame cost more (the caller reports its sync + push time with
# `frame_cost!`), so that the viewer takes at most `max_overhead` (5 %) of
# the run's wall time. They are kept within a memory budget of at least
# `min_frames` frames: when it is exceeded the interior frame whose
# neighbours are closest in time is dropped (the first and last are kept),
# so a long run stays viewable end to end at a coarser time resolution.
# Frames have stable ids; clients refresh the list on "reindex". On meshes
# above `LIVE_ALL_VARS_CELLS` cells live frames carry depth and speed only
# (`live_vars`; FLOODA5_VIS_VARS).
#
# Usage (live):
#   vis = VisualisationServer.start(port = 8080, info = Dict("label" => "run"), listen = false)
#   VisualisationServer.set_mesh!(vis, VisualisationServer.encode_mesh(rings, ids, elev, base))
#   VisualisationServer.listen!(vis)              # when it can answer: before the time loop
#   each step: VisualisationServer.pump!(vis)     # (serve requests between steps)
#       if VisualisationServer.wants_frame(vis)
#           t0 = time(); (sync); VisualisationServer.push_frame!(vis, t, Dict("water_depth" => h, ...))
#           VisualisationServer.frame_cost!(vis, time() - t0)
#       end
#   VisualisationServer.notify_complete!(vis)
#   VisualisationServer.stop(vis)
#
# Usage (replay): set_replay!(vis, times, vars, (k, var) -> Vector{Float32};
#                             series = (var, cell) -> Vector{Float32}).
# Static layers (inputs without time, e.g. Manning's n; after set_mesh!):
#   set_static!(vis, names, name -> Vector; cell = (name, k) -> value)   (replay: read when asked)
#   set_static!(vis, "manning_n", values)                                 (live: the values)

module VisualisationServer

using HTTP
using JSON3
using Sockets
import TOML

# Access keys (Cesium ion token, Google key): environment, then key files
include(joinpath(@__DIR__, "..", "io", "FloodA5Keys.jl"))
using .FloodA5Keys: flooda5_key, key_source

# Hazard variables and statistics over a run: the same pure functions as
# FloodA5Analysis (FA.hazard_rating, FA.run_statistics, …)
include(joinpath(@__DIR__, "..", "analysis", "hazard.jl"))

# Call everything qualified (VisualisationServer.start, …): FloodModel.jl
# also loads MakieVisualiser, which has its own start/stop/push_frame!.
export VisServer, MeshPayload

const PROTOCOL = 2
const MESH_MAGIC = b"FA5M"
const MESH_VERSION = UInt32(1)
# Defaults of /api/config, shared with the viewer without a server (viewer-common/defaults.json)
const _DEFAULTS = Dict{String,Any}(String(k) => v for (k, v) in
    JSON3.read(read(joinpath(@__DIR__, "viewer-common", "defaults.json"), String)) if k != :_comment)
const DEFAULT_CESIUM_URL = String(_DEFAULTS["cesium_url"])
"The FloodA5 version (the repository's VERSION file), shown by the viewer (0.9.1)."
const FLOODA5_VERSION_TEXT = let f = joinpath(@__DIR__, "..", "VERSION")
    isfile(f) ? strip(read(f, String)) : ""
end
# Chart.js (the time-series plots), an ES module loaded when the first plot opens
const DEFAULT_CHARTJS_URL = String(_DEFAULTS["chartjs_url"])
"The h5wasm ES module (HDF5 in WebAssembly) the viewer reads local files with (0.8.10)."
const DEFAULT_H5WASM_URL = String(_DEFAULTS["h5wasm_url"])

# ---------------------------------------------------------------------------
# Mesh payload
# ---------------------------------------------------------------------------

"""
A mesh encoded for the viewer, plus the per-cell values `/api/cell` reports.

Binary layout (little-endian; every section 4-byte aligned):

    0   "FA5M"                 magic
    4   UInt32  version (1)
    8   UInt32  n_cells
    12  UInt32  n_vertices      (ring vertices; the closing repeat is dropped)
    16  Float64 origin_lon      (degrees; the mesh's bounding-box centre)
    24  Float64 origin_lat
    32  UInt32  offsets[n_cells + 1]     cell i (0-based) has vertices offsets[i] … offsets[i+1]-1
        Float32 dlon[n_vertices]         vertex lon − origin_lon (degrees)
        Float32 dlat[n_vertices]         vertex lat − origin_lat (degrees)
        Float32 elevation[n_cells]       cell bed elevation (m; NaN where unknown)
        Float32 base[n_cells]            depth datum: water level = base + depth (m)

Offsets from the origin in Float32 keep vertices to about 1 mm over a few
tens of kilometres.
"""
struct MeshPayload
    bytes     :: Vector{UInt8}
    n_cells   :: Int
    ids       :: Vector{String}
    lon       :: Vector{Float64}     # cell centres
    lat       :: Vector{Float64}
    elevation :: Vector{Float32}
    base      :: Vector{Float32}
end

# A cell ring's vertices: a vector of [lon, lat] points, or a 2×k (k×2) matrix.
_ring_length(b::AbstractVector{<:AbstractVector}) = length(b)
_ring_length(m::AbstractMatrix) = size(m, 1) == 2 ? size(m, 2) : size(m, 1)
_ring_point(b::AbstractVector{<:AbstractVector}, j) = (Float64(b[j][1]), Float64(b[j][2]))
_ring_point(m::AbstractMatrix, j) = size(m, 1) == 2 ? (Float64(m[1, j]), Float64(m[2, j])) :
                                                     (Float64(m[j, 1]), Float64(m[j, 2]))

"""
    encode_mesh(rings, ids, elevation, base; lon = nothing, lat = nothing) → MeshPayload

`rings[i]` is cell i's boundary: a vector of `[lon, lat]` points (an A5Mesh
cell's `boundary`) or a 2×k matrix (`FA.MeshGeom.polygons`); a closing
repeat of the first vertex is dropped. `base` is the depth datum (see
`depth_datum`). Centres default to the ring vertex means. The rings are
gathered as CSR arrays and encoded by `encode_mesh_csr`.
"""
function encode_mesh(rings::AbstractVector, ids::AbstractVector, elevation::AbstractVector,
                     base::AbstractVector; lon = nothing, lat = nothing)
    n = length(rings)
    length(ids) == n == length(elevation) == length(base) ||
        error("encode_mesh: rings, ids, elevation and base must have the same length")
    n > 0 || error("encode_mesh: empty mesh")
    offsets = Vector{Int}(undef, n + 1); offsets[1] = 0
    for (i, r) in enumerate(rings)
        offsets[i + 1] = offsets[i] + _ring_length(r)
    end
    vlon = Vector{Float64}(undef, offsets[end]); vlat = Vector{Float64}(undef, offsets[end])
    for (i, r) in enumerate(rings), j in 1:(offsets[i + 1] - offsets[i])
        vlon[offsets[i] + j], vlat[offsets[i] + j] = _ring_point(r, j)
    end
    return encode_mesh_csr(offsets, vlon, vlat, ids, elevation, base; lon, lat)
end

"""
    encode_mesh_csr(offsets, vlon, vlat, ids, elevation, base; lon = nothing, lat = nothing) → MeshPayload

`encode_mesh` from the polygons as CSR arrays (the output file's layout):
cell i's vertices are `vlon/vlat[offsets[i]+1 : offsets[i+1]]` (`offsets`
0-based, n + 1 of them); a closing repeat of the first vertex is dropped.
Written straight into the payload's bytes, in two passes (the origin is the
centre of all the vertices' box).
"""
function encode_mesh_csr(offsets::AbstractVector{<:Integer}, vlon::AbstractVector{<:Real},
                         vlat::AbstractVector{<:Real}, ids::AbstractVector, elevation::AbstractVector,
                         base::AbstractVector; lon = nothing, lat = nothing)
    n = length(offsets) - 1
    length(ids) == n == length(elevation) == length(base) ||
        error("encode_mesh: rings, ids, elevation and base must have the same length")
    n > 0 || error("encode_mesh: empty mesh")
    # pass 1: each ring's length without its closing repeat, the vertices' box
    len = Vector{Int32}(undef, n)
    nv = 0
    lo_min = la_min = Inf; lo_max = la_max = -Inf
    @inbounds for i in 1:n
        a = Int(offsets[i]) + 1; k = Int(offsets[i + 1]) - Int(offsets[i])
        (k > 1 && vlon[a] == vlon[a + k - 1] && vlat[a] == vlat[a + k - 1]) && (k -= 1)
        k < 3 && error("encode_mesh: a cell has fewer than 3 vertices")
        len[i] = k; nv += k
        for j in a:(a + k - 1)
            x = Float64(vlon[j]); y = Float64(vlat[j])
            lo_min = min(lo_min, x); lo_max = max(lo_max, x)
            la_min = min(la_min, y); la_max = max(la_max, y)
        end
    end
    olon = (lo_min + lo_max) / 2; olat = (la_min + la_max) / 2
    # pass 2: the payload (layout: MeshPayload)
    elev32 = Float32.(elevation); base32 = Float32.(base)
    bytes = Vector{UInt8}(undef, 32 + 4 * (n + 1) + 8 * nv + 8 * n)
    GC.@preserve bytes begin
        p = pointer(bytes)
        put(o, x) = unsafe_store!(Ptr{typeof(x)}(p + o), htol(x))
        for (k, c) in enumerate(MESH_MAGIC); put(k - 1, UInt8(c)); end
        put(4, MESH_VERSION); put(8, UInt32(n)); put(12, UInt32(nv))
        put(16, Float64(olon)); put(24, Float64(olat))
        o_off = 32; o_lon = o_off + 4 * (n + 1); o_lat = o_lon + 4 * nv
        o_elev = o_lat + 4 * nv; o_base = o_elev + 4 * n
        put(o_off, UInt32(0))
        v = 0
        @inbounds for i in 1:n
            a = Int(offsets[i])
            for j in 1:len[i]
                put(o_lon + 4v, Float32(Float64(vlon[a + j]) - olon))
                put(o_lat + 4v, Float32(Float64(vlat[a + j]) - olat))
                v += 1
            end
            put(o_off + 4i, UInt32(v))
        end
        @inbounds for i in 1:n
            put(o_elev + 4(i - 1), elev32[i]); put(o_base + 4(i - 1), base32[i])
        end
    end
    clon = lon === nothing ? _ring_means(offsets, len, vlon) : Float64.(lon)
    clat = lat === nothing ? _ring_means(offsets, len, vlat) : Float64.(lat)
    return MeshPayload(bytes, n, String.(ids), clon, clat, elev32, base32)
end

# Each ring's vertex mean (closing repeat dropped), summed as `sum` sums a Vector{Float64}.
function _ring_means(offsets, len, x)
    buf = Float64[]
    return [(resize!(buf, len[i]); copyto!(buf, 1, x, Int(offsets[i]) + 1, len[i]); sum(buf) / len[i])
            for i in eachindex(len)]
end

"""
    depth_datum(flow_model, elevation, static) → Vector{Float64}

The level the model's water depth is measured from: SGS depth is above the
cell's lowest sub-grid elevation (`sgs_z_min`), the other models' above the
cell elevation. Water level = datum + depth.
"""
function depth_datum(flow_model, elevation::AbstractVector, static::AbstractDict)
    if string(flow_model) == "sgs" && haskey(static, "sgs_z_min")
        z = Float64.(static["sgs_z_min"])
        return [isfinite(z[i]) ? z[i] : Float64(elevation[i]) for i in eachindex(z)]
    end
    return Float64.(elevation)
end

# ---------------------------------------------------------------------------
# Frame stores
# ---------------------------------------------------------------------------

mutable struct LiveFrames
    ids    :: Vector{Int}
    t      :: Vector{Float64}
    data   :: Vector{Dict{String,Vector{Float32}}}
    bytes  :: Int
    budget :: Int          # bytes
    next   :: Int
    min_frames :: Int      # kept whatever the budget (at least 2: the first and the last)
    warned :: Bool         # (the budget's warning, once)
end
LiveFrames(budget, min_frames = 2) =
    LiveFrames(Int[], Float64[], Dict{String,Vector{Float32}}[], 0, budget, 1, max(min_frames, 2), false)

struct ReplayFrames
    t      :: Vector{Float64}
    vars   :: Vector{String}
    read   :: Function                  # (k, var) → Vector{Float32}
    series :: Union{Function,Nothing}   # (var, cell) → Vector{Float32} over all frames, or nothing
    stats  :: Any                       # the file's /statistics: (stats, attrs) or nothing (0.8.13)
end
ReplayFrames(t, vars, read) = ReplayFrames(t, vars, read, nothing, nothing)
ReplayFrames(t, vars, read, series) = ReplayFrames(t, vars, read, series, nothing)

"""
Static per-cell layers: values without time that the run used (inputs:
Manning's n, …), served at `/api/static/{name}` and listed in `/api/info`
as `static`. A replay reads each one from the file when it is first asked
for (`read`), and keeps it (one field, 4 bytes a cell); one cell's value is
read alone (`cell`) while its field is not kept. A live run gives the values.
"""
mutable struct StaticLayers
    names  :: Vector{String}
    read   :: Union{Function,Nothing}        # name → values (mesh order), or nothing
    cell   :: Union{Function,Nothing}        # (name, cell 1-based) → value, or nothing
    data   :: Dict{String,Vector{Float32}}   # the fields read (or given)
    ranges :: Dict{String,Any}               # `static_ranges`, per layer
end
StaticLayers() = StaticLayers(String[], nothing, nothing, Dict{String,Vector{Float32}}(), Dict{String,Any}())

"""
The `/mesh` variables of an output file (`FloodA5Output.mesh_vars`) that are
not static layers: the cell centres, the bed (drawn as the bed surface: the
mesh payload's elevation), the cells' geometry and the sub-grid tables'
columns (names starting `sgs_`). The rest — `manning_n` (0.12.0), the mesh's
own columns (`friction`, land cover, …) — are (`static_layer_names`).
"""
const STATIC_SKIP = ("center_lons", "center_lats", "elevations", "cell_area", "cell_size_m", "dem_registration")

"`names` (an output file's `mesh_vars`) without those that are no static layer (`STATIC_SKIP`, `sgs_*`), sorted."
static_layer_names(names) = sort!(String[String(v) for v in names if !(v in STATIC_SKIP) && !startswith(v, "sgs_")])

_frame_bytes(d) = sum(v -> sizeof(v), values(d); init = 0)

"""
    _decimate!(f) → whether frames were dropped

While over budget and more than `min_frames` are kept, drop the interior
frame whose neighbours are closest in time (of equals, the oldest): the
first and last frames stay, and the rest stay spread over the run (older
stretches thin first). Warns once when `min_frames` frames exceed the budget.
"""
function _decimate!(f::LiveFrames)
    changed = false
    while f.bytes > f.budget && length(f.ids) > f.min_frames
        best = 2; gap = Inf
        @inbounds for i in 2:length(f.ids) - 1
            g = f.t[i + 1] - f.t[i - 1]
            g < gap && (gap = g; best = i)
        end
        f.bytes -= _frame_bytes(f.data[best])
        deleteat!(f.ids, best); deleteat!(f.t, best); deleteat!(f.data, best)
        changed = true
    end
    if f.bytes > f.budget && !f.warned
        f.warned = true
        fb = f.bytes / length(f.ids)
        @warn "VisServer: live frames of $(round(fb / 2^20; digits = 1)) MB: the budget of " *
              "$(round(f.budget / 2^20; digits = 1)) MB (FLOODA5_VIS_BUDGET_MB) holds fewer than " *
              "$(f.min_frames); $(f.min_frames) are kept whatever their size " *
              "($(round(f.min_frames * fb / 2^20; digits = 0)) MB)"
    end
    return changed
end

# ---------------------------------------------------------------------------
# Server
# ---------------------------------------------------------------------------

mutable struct VisServer
    host          :: String
    port          :: Int
    viz_dir       :: String
    lock          :: ReentrantLock
    mesh          :: Union{MeshPayload,Nothing}
    frames        :: Union{LiveFrames,ReplayFrames}
    complete      :: Bool
    info          :: Dict{String,Any}
    config        :: Dict{String,Any}
    clients       :: Vector{Channel{String}}
    min_interval  :: Float64
    last_push     :: Float64
    cache         :: Dict{Tuple{Int,String},Vector{Float32}}   # replay reads
    cache_order   :: Vector{Tuple{Int,String}}
    cache_size    :: Int                    # at most this many frame × variable arrays…
    server        :: Any
    task          :: Union{Task,Nothing}
    shutdown      :: Base.Event
    ranges        :: Dict{Any,Any}          # run_ranges, by (wet, frames pushed, limits, hazard parameters)
    run           :: Dict{String,Any}       # /api/run (`set_run!`)
    stats         :: Dict{Any,Any}          # run_stats: (hazard parameters, frames pushed) → Task
    cache_budget  :: Int                    # …within this many bytes (the 2 most recent kept whatever their size)
    cache_bytes   :: Int                    # bytes in the cache now
    # live pacing (0.15.1): frames only while a client is connected, at most
    # max_overhead of the wall time (`wants_frame`, `frame_cost!`)
    n_clients     :: Int                    # WebSocket clients connected
    want_now      :: Bool                   # a client connected since the last frame: one at once
    interval      :: Float64                # s between live frames now (≥ min_interval)
    max_overhead  :: Float64                # the viewer's share of the wall time (sync + push)
    last_cost     :: Float64                # s, a frame's sync + push (`frame_cost!`: the last, or more after a dearer one)
    logged_interval :: Float64              # the interval last logged…
    logged_at     :: Float64                # …and when (time())
    vars_policy   :: String                 # "auto", "all", "hazard" (`live_vars`)
    tiles         :: Dict{String,String}    # local 3D tilesets: name → folder, served at /tiles/<name>/ (`local_tilesets`)
    static        :: StaticLayers           # static per-cell layers (`set_static!`)
    buildings     :: Dict{Any,Any}          # run_buildings: (tileset, frames pushed) → Task; OpenStreetMap jobs (viewer_osm.jl)
    inputs        :: Dict{String,Any}       # /api/inputs (`set_inputs!`)
end

_envnum(name, default) = something(tryparse(Float64, get(ENV, name, "")), default)

"A local tileset's name: its path under /tiles/ and its basemap id `tiles-<name>`."
const TILESET_NAME = r"^[a-z0-9][a-z0-9_.-]{0,29}$"

"""
    local_tilesets(spec = ENV["FLOODA5_VIS_TILES"]) → Dict(name => folder)

Local 3D tilesets for the viewers: `"name=FOLDER;name2=FOLDER2"` (web_replay's
`--tiles name=FOLDER` sets it). Each folder holds a `tileset.json`; the
server serves the folder at `/tiles/<name>/` and offers it as a basemap
(`tiles-<name>`, kind 3dtiles: `shared_basemaps`). A name is 1–30
characters a–z, 0–9, `_ . -`. Entries that are not usable are left out with
a warning.
"""
function local_tilesets(spec::AbstractString = get(ENV, "FLOODA5_VIS_TILES", ""))
    out = Dict{String,String}()
    for item in split(spec, r"[;\n]")
        item = strip(item); isempty(item) && continue
        i = findfirst('=', item)
        if i === nothing
            @warn "VisServer: 3D tiles \"$item\": give name=FOLDER"; continue
        end
        name, dir = lowercase(strip(item[1:i-1])), abspath(expanduser(strip(item[i+1:end])))
        if !occursin(TILESET_NAME, name)
            @warn "VisServer: 3D tiles: the name \"$name\" must be 1–30 characters a–z, 0–9, _ . -"; continue
        elseif haskey(out, name)
            @warn "VisServer: 3D tiles: \"$name\" given twice (the first is kept)"; continue
        elseif !isfile(joinpath(dir, "tileset.json"))
            @warn "VisServer: 3D tiles \"$name\": no tileset.json in $dir"; continue
        end
        out[name] = dir
        @info "VisServer: 3D tiles \"$name\" from $dir at /tiles/$name/tileset.json"
    end
    return out
end

"""
Meshes above this many cells get live frames of depth and speed only (the
hazard inputs) unless FLOODA5_VIS_VARS=all: 4 bytes per cell per variable,
each frame kept in memory and fetched by the browser.
"""
const LIVE_ALL_VARS_CELLS = 1_000_000

"Every live frame variable the model offers, in the order it gives them."
const LIVE_VARS = ("water_depth", "velocity", "vel_u", "vel_v", "saturation")

"The web viewers (directories of `visualisation/`), and the directory they share."
const VIEWERS = ("cesium", "giro3d")
const _STATIC_DIRS = (VIEWERS..., "viewer-common")

"""
    start(; port = 8080, host = "127.0.0.1", viewer = "cesium", viz_dir, info = Dict(),
          config = Dict(), min_interval = 1.0, max_overhead = 0.05, frame_budget_mb = 1024,
          min_frames = 16, cache_budget_mb = 1024, listen = true) → VisServer

Start the server without blocking. `viewer` (`cesium` or `giro3d`) is the one
`/` opens; both are served from `viz_dir` (`visualisation/`). Live frames
(`wants_frame`) are taken only while a viewer is connected, at most one per
`min_interval` seconds of wall clock, and less often when a frame's sync and
push (`frame_cost!`) would take more than `max_overhead` of the wall time;
`frame_budget_mb` bounds the live frames kept in memory, but at least
`min_frames` are kept; `cache_budget_mb` the frames a replay keeps read (at
most 48 frame × variable arrays). Their defaults can be set with the
environment variables `FLOODA5_VIS_INTERVAL`, `FLOODA5_VIS_OVERHEAD`,
`FLOODA5_VIS_BUDGET_MB`, `FLOODA5_VIS_MIN_FRAMES` and `FLOODA5_VIS_CACHE_MB`;
`FLOODA5_VIS_VARS` (`auto`, `all`, `hazard`) picks the live variables
(`live_vars`). `info` describes the run (`label`, `flow_model`, …) for
`/api/info`; `config` adds viewer settings to `/api/config` (see
`viewer_config`).

`listen = false` checks that the port is free and returns the server without
listening yet: `listen!` starts it once it can answer (a live run: when the
mesh is set, just before the time loop — nothing is served while the main
task is busy without yielding). The handlers run on the interactive thread
pool when there is one (Julia 1.12 starts one by default); a live run's main
task runs there too, so it serves requests only when it yields (`pump!`).
"""
function start(; port::Int = 8080, host::AbstractString = "127.0.0.1",
               viewer::AbstractString = "cesium",
               viz_dir::AbstractString = @__DIR__,
               info::AbstractDict = Dict{String,Any}(), config::AbstractDict = Dict{String,Any}(),
               min_interval::Real = _envnum("FLOODA5_VIS_INTERVAL", 1.0),
               max_overhead::Real = _envnum("FLOODA5_VIS_OVERHEAD", 0.05),
               frame_budget_mb::Real = _envnum("FLOODA5_VIS_BUDGET_MB", 1024),
               min_frames::Integer = round(Int, _envnum("FLOODA5_VIS_MIN_FRAMES", 16)),
               cache_budget_mb::Real = _envnum("FLOODA5_VIS_CACHE_MB", 1024),
               tiles::AbstractDict = local_tilesets(),
               listen::Bool = true)
    viewer in VIEWERS || error("VisServer: viewer must be one of $(join(VIEWERS, ", ")) (got $viewer)")
    max_overhead > 0 || error("VisServer: max_overhead must be positive (got $max_overhead)")
    policy = lowercase(strip(get(ENV, "FLOODA5_VIS_VARS", "auto")))
    policy in ("auto", "all", "hazard") ||
        (@warn("VisServer: FLOODA5_VIS_VARS must be auto, all or hazard (got $policy): using auto"); policy = "auto")
    s = VisServer(String(host), port, String(viz_dir), ReentrantLock(), nothing,
                  LiveFrames(round(Int, frame_budget_mb * 2^20), min_frames), false,
                  merge(Dict{String,Any}(String(k) => v for (k, v) in info), Dict{String,Any}("viewer" => viewer)),
                  Dict{String,Any}(String(k) => v for (k, v) in config),
                  Channel{String}[], Float64(min_interval), -Inf,
                  Dict{Tuple{Int,String},Vector{Float32}}(), Tuple{Int,String}[], 48,
                  nothing, nothing, Base.Event(), Dict{Any,Any}(),
                  Dict{String,Any}(), Dict{Any,Any}(), round(Int, cache_budget_mb * 2^20), 0,
                  0, false, Float64(min_interval), Float64(max_overhead), 0.0, NaN, -Inf, String(policy),
                  Dict{String,String}(String(k) => String(v) for (k, v) in tiles), StaticLayers(), Dict{Any,Any}(),
                  Dict{String,Any}("available" => false, "note" => "no inputs record for this run (yet)"))
    _port_free(s.host, port) ||
        error("VisServer: port $port is already in use. Stop the other process or use --vis-port.")
    listen && listen!(s)
    return s
end

"Whether the server is listening (`listen!`)."
listening(s::VisServer) = s.server !== nothing

"""
    listen!(s) → s

Start answering requests (a server made with `start(; listen = false)`); a
no-op if it already listens.
"""
function listen!(s::VisServer)
    listening(s) && return s
    _warm_up(s)
    port = s.port
    ready = Channel{Any}(1)
    body = () -> begin
        try
            srv = HTTP.serve!(http -> _handle_stream(s, http), s.host, port;
                              stream = true, verbose = false, access_log = nothing)
            put!(ready, srv)
            wait(srv)
        catch e
            isready(ready) || put!(ready, e)
            e isa InterruptException || e isa Base.IOError || @warn "VisServer stopped" exception = e
        finally
            notify(s.shutdown)
        end
    end
    s.task = Threads.nthreads(:interactive) > 0 ? Threads.@spawn(:interactive, body()) :
                                                  Threads.@spawn(body())
    r = take!(ready)
    r isa Exception && throw(r)
    s.server = r
    @info "VisServer: listening on http://localhost:$port"
    src = key_source("FLOODA5_CESIUM_ION_TOKEN")
    src === nothing ?
        @info("VisServer: no Cesium ion token (FLOODA5_CESIUM_ION_TOKEN in the environment, keys.json " *
              "or ~/.flooda5/keys.json; template keys.example.json): Google 3D tiles unavailable") :
        @info("VisServer: Cesium ion token from $src")
    return s
end

"""
Answer the requests a page makes first, without a network (results
dropped), so that their code is compiled before the server listens: a live
run's server tasks share the main task's thread, so compiling them later
holds up both the page and the time loop.
"""
function _warm_up(s::VisServer)
    t0 = time()
    for p in ("/api/config", "/api/info", "/api/run", "/api/about", "/api/frames", "/api/palettes",
              "/api/basemaps", "/viz/viewer-common/defaults.json")
        try
            _route(s, HTTP.Request("GET", p, ["Host" => "localhost"]))
        catch
        end
    end
    @debug "VisServer: warm-up $(round(time() - t0; digits = 2)) s"
    return nothing
end

"Open `url` in the default browser (`--open`); a warning if that fails."
function open_browser(url::AbstractString)
    try
        Sys.iswindows() ? run(`cmd /c start "" $url`; wait = false) :
        Sys.isapple()   ? run(`open $url`; wait = false) : run(`xdg-open $url`; wait = false)
    catch e
        @warn "Could not open a browser" exception = e
    end
    return nothing
end

function _port_free(host, port)
    try
        close(Sockets.listen(Sockets.IPv4(host), port)); return true
    catch
        return false
    end
end

"Stop the server and close client connections."
function stop(s::VisServer)
    lock(s.lock) do
        foreach(close, s.clients); empty!(s.clients); s.n_clients = 0
    end
    s.server === nothing || try close(s.server) catch end
    notify(s.shutdown)
    return nothing
end

"""
    set_run!(s, record) → s

The run record `/api/run` serves (the viewer's *Run* tab):
`FloodA5Output.run_record` of the output file (replay) or of the run in
progress. Plain JSON-able data (`run_record` makes it so).
"""
function set_run!(s::VisServer, record::AbstractDict)
    lock(s.lock) do
        s.run = Dict{String,Any}(String(k) => v for (k, v) in record)
    end
    return s
end

"""
    set_inputs!(s, inputs) → s

The run's resolved inputs `/api/inputs` serves: `FloodA5Output.inputs_json`
of the output file (replay; DATA_FORMATS §2 "/inputs", §6) or of the run in
progress (its sources, rainfall and boundaries, in the live mesh's cell
order; no `applied`). Plain JSON-able data.
"""
function set_inputs!(s::VisServer, inputs::AbstractDict)
    lock(s.lock) do
        s.inputs = Dict{String,Any}(String(k) => v for (k, v) in inputs)
    end
    return s
end

const _VARIABLES_TOML = joinpath(@__DIR__, "..", "io", "variables.toml")
const _ABOUT = Ref{Any}(nothing)

"The variable descriptions (io/variables.toml; FloodA5Output.variable_docs reads the same file)."
function about()
    a = _ABOUT[]
    a === nothing || return a
    return (_ABOUT[] = TOML.parsefile(_VARIABLES_TOML))
end

"Set (or replace) the mesh and tell connected clients (the static layers, of the mesh before, are dropped)."
function set_mesh!(s::VisServer, m::MeshPayload)
    lock(s.lock) do
        s.mesh = m
        empty!(s.ranges); empty!(s.stats); s.static = StaticLayers(); osm_reset_jobs!(s)
        s.info["n_cells"] = m.n_cells
        _broadcast!(s, (type = "mesh", n_cells = m.n_cells))
    end
    return s
end

"""
    set_replay!(s, times, vars, read; series = nothing, stats = nothing) → s

Serve a recorded run: `read(k, var)` returns frame k's `var` (in mesh order).
`series(var, cell)` (optional; cell 1-based, mesh order) returns one cell's
values over all frames, for `/api/series` — without it a series is read
frame by frame. The run is complete from the start.
"""
function set_replay!(s::VisServer, times::AbstractVector, vars::AbstractVector, read::Function;
                     series::Union{Function,Nothing} = nothing, stats = nothing)
    lock(s.lock) do
        s.frames = ReplayFrames(Float64.(times), String.(vars), read, series, stats)
        s.complete = true
        empty!(s.cache); empty!(s.cache_order); s.cache_bytes = 0; empty!(s.ranges); empty!(s.stats); osm_reset_jobs!(s)
        _broadcast!(s, (type = "reindex",))
        _broadcast!(s, (type = "complete", frames = length(times)))
    end
    return s
end

"""
    set_static!(s, names, read; cell = nothing) → s
    set_static!(s, name, values) → s

Static per-cell layers (`StaticLayers`; after `set_mesh!`, which drops
them): `read(name)` returns layer `name`'s values in mesh order, read when
first asked for and kept; `cell(name, k)` (optional) one cell's (k 1-based),
read alone while the field is not kept. The second form gives one layer's
values (a live run: its `manning_n`), adding it to those served.
"""
function set_static!(s::VisServer, names::AbstractVector, read::Function; cell::Union{Function,Nothing} = nothing)
    lock(s.lock) do
        s.static = StaticLayers(String.(names), read, cell, Dict{String,Vector{Float32}}(), Dict{String,Any}())
        empty!(s.ranges)
    end
    return s
end
function set_static!(s::VisServer, name::AbstractString, values::AbstractVector{<:Real})
    n = s.mesh === nothing ? -1 : s.mesh.n_cells
    length(values) == n || error("set_static!: $name has $(length(values)) values, the mesh $n cells")
    v = Vector{Float32}(values)
    lock(s.lock) do
        st = s.static
        name in st.names || (push!(st.names, String(name)); sort!(st.names))
        st.data[String(name)] = v
        delete!(st.ranges, String(name)); empty!(s.ranges)
    end
    return s
end

"Names of the static layers served (`/api/info` \"static\")."
static_names(s::VisServer) = lock(() -> copy(s.static.names), s.lock)

"""
    static_data(s, name) → Vector{Float32} or nothing

Static layer `name` (mesh order), read when first asked for and kept;
`nothing` if it is not served or its length is not the mesh's.
"""
function static_data(s::VisServer, name::AbstractString)
    st, n = lock(() -> (s.static, s.mesh === nothing ? -1 : s.mesh.n_cells), s.lock)
    name in st.names || return nothing
    v = lock(() -> get(st.data, name, nothing), s.lock)
    v === nothing || return v
    st.read === nothing && return nothing
    x = st.read(name)
    length(x) == n || return nothing
    v = x isa Vector{Float32} ? x : Vector{Float32}(x)
    return lock(() -> get!(st.data, name, v), s.lock)     # (two requests at once: the first kept)
end

"Static layer `name` at cell `k` (1-based) as Float32: from the kept field, else read alone; nothing if not served."
function static_value(s::VisServer, name::AbstractString, k::Integer)
    st = lock(() -> s.static, s.lock)
    name in st.names || return nothing
    v = lock(() -> get(st.data, name, nothing), s.lock)
    v === nothing || return v[k]
    if st.cell !== nothing
        return Float32(st.cell(name, k))
    end
    d = static_data(s, name)
    return d === nothing ? nothing : d[k]
end

"""
    static_ranges(s; max_values = 4_000_000) → Dict(name => (p02, p98, min, max, n))

The colour range of each static layer: over its finite values on every cell
(no wet threshold: an input covers the whole mesh), evenly subsampled to at
most `max_values` cells; the same percentiles as `run_ranges`. Each is
computed once (it reads the layer: `static_data`).
"""
function static_ranges(s::VisServer; max_values::Int = 4_000_000)
    out = Dict{String,Any}()
    for name in static_names(s)
        st = lock(() -> s.static, s.lock)
        r = lock(() -> get(st.ranges, name, nothing), s.lock)
        if r === nothing
            v = static_data(s, name)
            v === nothing && continue
            stride = max(1, cld(length(v), max_values))
            a = sort!(Float32[v[i] for i in 1:stride:length(v) if isfinite(v[i])])
            r = _range_entry(a)
            lock(() -> (st.ranges[name] = r), s.lock)
        end
        out[name] = r
    end
    return out
end

"""
    wants_frame(s) → Bool

Whether a live frame pushed now would be kept: the first frame (so a viewer
that connects later finds one); then, only while a viewer (a WebSocket
client) is connected, one at once after it connects and one per `interval`
seconds of wall-clock time (`min_interval`, or longer: `frame_cost!`). Check
it before syncing a device or building the arrays for `push_frame!`: without
a viewer a run spends nothing on it.
"""
function wants_frame(s::VisServer)
    f = s.frames
    f isa LiveFrames || return false
    isempty(f.ids) && return true
    s.n_clients > 0 || return false
    return s.want_now || time() - s.last_push >= s.interval
end

"""
    frame_cost!(s, seconds) → interval (s)

Report what the last live frame cost the run (wall clock: the device sync,
the speeds and `push_frame!`). The next frames are then at least
`cost / max_overhead` apart (and `min_interval`), so that the viewer takes
at most `max_overhead` of the run's wall time; `cost` is this frame's, or
more after a dearer one (half of it carries over: one slow frame, e.g. a
garbage collection, does not make the interval flicker). The interval is
logged when it first exceeds `min_interval`, when it grows by half or more,
and when it falls by a third or more a minute or longer after the last
line. The first frame's cost is ignored (it includes compiling the code).
"""
function frame_cost!(s::VisServer, seconds::Real)
    s.frames isa LiveFrames && length(s.frames.ids) <= 1 && return s.interval   # (the first frame compiles)
    c = max(Float64(seconds), 0.0)
    cost = max(c, (s.last_cost + c) / 2)
    iv = max(s.min_interval, cost / s.max_overhead)
    s.last_cost = cost; s.interval = iv
    l = s.logged_interval; now = time()
    if iv > s.min_interval && (isnan(l) || iv > 1.5l || (iv < l / 1.5 && now - s.logged_at >= 60))
        s.logged_interval = iv; s.logged_at = now
        @info "VisServer: a live frame every $(round(iv; sigdigits = 2)) s of wall time (sync and push take " *
              "$(round(cost; sigdigits = 2)) s: at most $(round(100 * s.max_overhead; sigdigits = 2)) % of the run)"
    end
    return iv
end

"""
    live_vars(s) → Vector{String}

The frame variables a live run should push (of `LIVE_VARS`): all of them, or
on meshes above `LIVE_ALL_VARS_CELLS` cells depth and speed only (the hazard
inputs; no flow particles, no wetted fraction). FLOODA5_VIS_VARS=all or
hazard decides it for every mesh.
"""
function live_vars(s::VisServer)
    p = s.vars_policy
    n = s.mesh === nothing ? 0 : s.mesh.n_cells
    all_ = p == "all" || (p == "auto" && n <= LIVE_ALL_VARS_CELLS)
    return all_ ? collect(LIVE_VARS) : collect(DERIVED_INPUTS)
end

"""
    pump!(s; n = 4)

Let the server answer requests between time steps: yield `n` times. The main
task of a live run shares its thread with the server's tasks (the
interactive pool), which run, and whose I/O is serviced, only when it
yields; a request needs a few such turns (accept, read, answer), so one
yield per step cost each request about four step lengths. Cheap when there
is nothing to do (a few μs).
"""
function pump!(s::VisServer; n::Integer = 4)
    for _ in 1:n
        yield()
    end
    return nothing
end

"""
    push_frame!(s, t, vars) → frame id

Store a live frame (`vars`: name → values in mesh order; copied as Float32)
and notify clients.
"""
function push_frame!(s::VisServer, t::Real, vars::AbstractDict)
    d = Dict{String,Vector{Float32}}(String(k) => Vector{Float32}(v) for (k, v) in vars)
    return lock(s.lock) do
        f = s.frames
        f isa LiveFrames || error("push_frame!: the server is serving a replay")
        id = f.next; f.next += 1
        push!(f.ids, id); push!(f.t, Float64(t)); push!(f.data, d)
        f.bytes += _frame_bytes(d)
        s.last_push = time()
        s.want_now = false
        s.info["vars"] = sort!(collect(keys(d)))
        _decimate!(f) && _broadcast!(s, (type = "reindex",))
        _broadcast!(s, (type = "frame", id = id, t = Float64(t), frames = length(f.ids)))
        id
    end
end

"Mark the run complete (no more frames) and tell clients."
function notify_complete!(s::VisServer)
    n = lock(s.lock) do
        s.complete = true
        _broadcast!(s, (type = "complete", frames = _nframes(s.frames)))
        _nframes(s.frames)
    end
    @info "VisServer: run complete ($n frames kept)"
    return nothing
end

_nframes(f::LiveFrames) = length(f.ids)
_nframes(f::ReplayFrames) = length(f.t)
_frame_list(f::LiveFrames) = [(id = f.ids[i], t = f.t[i]) for i in eachindex(f.ids)]
_frame_list(f::ReplayFrames) = [(id = k, t = f.t[k]) for k in eachindex(f.t)]
_vars(s) = s.frames isa ReplayFrames ? s.frames.vars : get(s.info, "vars", String[])

# ---------------------------------------------------------------------------
# Derived (hazard) variables
# ---------------------------------------------------------------------------

"The frame variables the hazard variables are derived from."
const DERIVED_INPUTS = ("water_depth", "velocity")

"Whether `var` is a hazard variable derived from depth and velocity (`HAZARD_VARS`)."
is_derived(var::AbstractString) = haskey(HAZARD_VARS, var)

"""
    derived_values(var, get, p::HazardParams) → Vector{Float32} or nothing

Hazard variable `var` from its inputs: `get(name)` returns the input variable
"water_depth" or "velocity" (or nothing). The inputs may be of any length —
one frame's cells, or one cell's values over the frames — so a time series
derives the same way as a frame.
"""
function derived_values(var::AbstractString, get::Function, p::HazardParams)
    d = get("water_depth"); d === nothing && return nothing
    v = get("velocity");    v === nothing && return nothing
    return derive_hazard(var, d, v, p)
end

"Whether the run has the inputs of the hazard variables."
_has_derived(s::VisServer) = all(in(_vars(s)), DERIVED_INPUTS)

"Names of the hazard variables and statistics the run supports (for /api/info)."
_derived_names(s::VisServer) = _has_derived(s) ? sort!(collect(keys(HAZARD_VARS))) : String[]
_stat_names(s::VisServer) = _has_derived(s) ? collect(STAT_VARS) :
    ("water_depth" in _vars(s) ? ["max_water_depth", "time_max_water_depth", "time_first_flooded", "flood_duration"] : String[])

# Frame data (Float32, mesh order), or nothing. Hazard variables are derived
# (not cached: elementwise, cheap) from the cached inputs.
function _frame_data(s::VisServer, id::Int, var::String; params::HazardParams = HazardParams())
    is_derived(var) && return derived_values(var, v -> _frame_data(s, id, v), params)
    f = s.frames
    if f isa LiveFrames
        return lock(s.lock) do
            i = searchsortedfirst(f.ids, id)
            (i <= length(f.ids) && f.ids[i] == id) ? get(f.data[i], var, nothing) : nothing
        end
    end
    (1 <= id <= length(f.t) && var in f.vars) || return nothing
    key = (id, var)
    v = lock(s.lock) do; get(s.cache, key, nothing); end
    v === nothing || return v
    v = Vector{Float32}(f.read(id, var))
    lock(s.lock) do
        if !haskey(s.cache, key)
            s.cache[key] = v; push!(s.cache_order, key); s.cache_bytes += sizeof(v)
            while length(s.cache_order) > s.cache_size ||
                  (s.cache_bytes > s.cache_budget && length(s.cache_order) > 2)
                s.cache_bytes -= sizeof(pop!(s.cache, popfirst!(s.cache_order)))
            end
        end
    end
    return v
end

"""
    series_data(s, cell, var; params = HazardParams()) → (ids, t, values) or nothing

One cell's values of frame variable `var` over the frames kept (`cell`:
1-based, mesh order): frame ids, times (s) and Float32 values. `nothing` if
the variable is not served. A replay with a `series` reader reads the cell's
row once; otherwise (live, or no reader) the values come from each frame.
Hazard variables are derived from the depth and velocity series with
`params` (`derived_values`, as for a frame).
"""
function series_data(s::VisServer, cell::Int, var::String; params::HazardParams = HazardParams())
    if is_derived(var)
        base = Dict{String,Any}()
        for v in DERIVED_INPUTS
            r = series_data(s, cell, String(v))
            r === nothing && return nothing
            base[String(v)] = r
        end
        ids, t, _ = base["water_depth"]
        vals = derived_values(var, v -> base[v][3], params)
        return vals === nothing ? nothing : (ids, t, Vector{Float32}(vals))
    end
    f = s.frames
    if f isa LiveFrames
        return lock(s.lock) do
            any(d -> haskey(d, var), f.data) || return nothing
            vals = Float32[(v = get(d, var, nothing); v === nothing ? NaN32 : v[cell]) for d in f.data]
            (copy(f.ids), copy(f.t), vals)
        end
    end
    var in f.vars || return nothing
    ids = collect(1:length(f.t))
    if f.series !== nothing
        return (ids, copy(f.t), Vector{Float32}(f.series(var, cell)))
    end
    vals = Float32[(d = _frame_data(s, k, var); d === nothing ? NaN32 : d[cell]) for k in ids]
    return (ids, copy(f.t), vals)
end

# ---------------------------------------------------------------------------
# Colour ranges over the run
# ---------------------------------------------------------------------------

# q-quantile (0–1) of sorted values, linear between order statistics (NaN if empty)
function _sorted_quantile(a::AbstractVector, q::Real)
    isempty(a) && return NaN
    h = (length(a) - 1) * q + 1
    lo = floor(Int, h); hi = min(lo + 1, length(a))
    return Float64(a[lo]) + (h - lo) * (Float64(a[hi]) - Float64(a[lo]))
end

_finite_or_nothing(x) = isfinite(x) ? x : nothing           # (JSON has no NaN)

"A variable's entry in `/api/ranges` from its sorted values: 2nd and 98th percentiles, min, max, count."
_range_entry(a::AbstractVector) =
    (p02 = _finite_or_nothing(_sorted_quantile(a, 0.02)), p98 = _finite_or_nothing(_sorted_quantile(a, 0.98)),
     min = isempty(a) ? nothing : _finite_or_nothing(Float64(a[1])),
     max = isempty(a) ? nothing : _finite_or_nothing(Float64(a[end])), n = length(a))

"""
    run_ranges(s; wet = 0.05, max_frames = 24, max_values = 4_000_000) → NamedTuple

Colour ranges fixed for the whole run: for each frame variable, and `level`
(depth datum + depth), the 2nd and 98th percentiles (plus min, max and the
count) over the wet cells — water depth ≥ `wet` — of up to `max_frames`
frames spread evenly over the run (a live run: over its frames so far). Cells
are subsampled evenly when frames × cells exceeds `max_values`. The static
layers' ranges (`static_ranges`: every cell, no wet threshold) are added.
Cached until the mesh, the replay, the static layers or the live frames change.
"""
function run_ranges(s::VisServer; wet::Real = 0.05, max_frames::Int = 24, max_values::Int = 4_000_000,
                    params::HazardParams = HazardParams())
    m = s.mesh
    m === nothing && return (wet = Float64(wet), frames = 0, of = 0, complete = false, vars = Dict{String,Any}())
    # what to scan (under the lock), read outside it
    picks, getter, stamp, n, complete = lock(s.lock) do
        f = s.frames
        n = _nframes(f)
        ks = n <= max_frames ? collect(1:n) : unique(round.(Int, range(1, n; length = max_frames)))
        if f isa LiveFrames
            ([f.data[k] for k in ks], (d, v) -> get(d, v, nothing), f.next, n, s.complete)
        else
            (ks, (k, v) -> v in f.vars ? f.read(k, v) : nothing, 0, n, true)
        end
    end
    key = (Float64(wet), stamp, max_frames, max_values, hazard_key(params))
    hit = lock(s.lock) do; get(s.ranges, key, nothing); end
    hit === nothing || return hit
    names = String[v for v in _vars(s)]
    derived = _derived_names(s)
    vals = Dict{String,Vector{Float32}}(v => Float32[] for v in [names; derived])
    vals["level"] = Float32[]
    stride = max(1, cld(m.n_cells * max(length(picks), 1), max_values))
    for p in picks
        d = getter(p, "water_depth")
        d === nothing && continue
        idx = [i for i in 1:stride:min(length(d), m.n_cells) if d[i] >= wet]
        vel = nothing
        for v in names
            x = v == "water_depth" ? d : getter(p, v)
            v == "velocity" && (vel = x)
            x === nothing || append!(vals[v], (x[i] for i in idx if isfinite(x[i])))
        end
        if !isempty(derived) && vel !== nothing
            dw = Float32[d[i] for i in idx]; vw = Float32[vel[i] for i in idx]
            for v in derived
                append!(vals[v], filter(isfinite, derive_hazard(v, dw, vw, params)))
            end
        end
        append!(vals["level"], (m.base[i] + d[i] for i in idx if isfinite(m.base[i] + d[i])))
    end
    out = Dict{String,Any}()
    for (v, a) in vals
        out[v] = _range_entry(sort!(a))
    end
    merge!(out, static_ranges(s; max_values))          # (static layers: over every cell, no wet threshold)
    r = (wet = Float64(wet), frames = length(picks), of = n, complete = complete, vars = out)
    lock(s.lock) do
        filter!(kv -> kv[1][2] == stamp, s.ranges)     # older live states are stale
        s.ranges[key] = r
    end
    return r
end

# ---------------------------------------------------------------------------
# Statistics over the run (static maps)
# ---------------------------------------------------------------------------

"""
    run_stats(s, p::HazardParams) → Dict{String,Vector{Float32}}

`run_statistics` (maxima of depth, velocity and the hazard variables, time of
first flooding, duration of flooding) over every frame of the replay, or over
the live frames kept so far — at the resolution of those frames. Computed
once per parameter set and set of frames (concurrent requests share the
work), off the server's thread.
"""
function run_stats(s::VisServer, p::HazardParams)
    m = s.mesh
    m === nothing && return Dict{String,Vector{Float32}}()
    t = lock(s.lock) do
        f = s.frames
        stamp = f isa LiveFrames ? f.next : 0
        key = (hazard_key(p), stamp)
        task = get(s.stats, key, nothing)
        if task === nothing
            if f isa LiveFrames
                times = copy(f.t)
                data = [(get(d, "water_depth", nothing), get(d, "velocity", nothing)) for d in f.data]
                frame = k -> data[k]
            else
                times = f.t; rd = f.read; hv = "velocity" in f.vars
                frame = k -> (rd(k, "water_depth"), hv ? rd(k, "velocity") : nothing)
            end
            n = m.n_cells
            task = Threads.@spawn run_statistics(times, frame, n, p)
            filter!(kv -> kv[1][2] == stamp, s.stats)          # older live states are stale
            length(s.stats) >= 4 && empty!(s.stats)              # a few parameter sets at most
            s.stats[key] = task
        end
        task
    end
    try
        return fetch(t)
    catch
        lock(s.lock) do; filter!(kv -> kv[2] !== t, s.stats); end
        rethrow()
    end
end

"""
    file_stat(s, name, p) → Vector{Float32} or nothing

Statistic `name` as the model wrote it into the replayed file
(`/statistics`, `--stats-interval`; 0.8.13), when it answers the request:
those that depend on no hazard parameter (maximum depth and its time,
maximum speed and D·V, the ARR class) always, the time of first flooding
and the duration when `p.flood_depth` is the file's threshold. Otherwise
(and for older files) `nothing`: `run_stats` derives it from the frames.
"""
function file_stat(s::VisServer, name::AbstractString, p::HazardParams)
    f = s.frames
    (f isa ReplayFrames && f.stats !== nothing) || return nothing
    st, at = f.stats
    v = get(st, name, nothing)
    v === nothing && return nothing
    if name in ("time_first_flooded", "flood_duration")
        Float64(get(at, "flood_depth", NaN)) == p.flood_depth || return nothing
    end
    length(v) == (s.mesh === nothing ? -1 : s.mesh.n_cells) || return nothing
    return v isa Vector{Float32} ? v : Vector{Float32}(v)      # (read-only: answered as it is)
end

function _broadcast!(s::VisServer, msg)
    str = JSON3.write(msg)
    for ch in s.clients
        isopen(ch) && put!(ch, str)
    end
end

# ---------------------------------------------------------------------------
# Configuration for the viewer
# ---------------------------------------------------------------------------

"""
    viewer_config(s) → Dict

`/api/config`: `visualisation/viewer-common/config.json` (git-ignored) if present,
then the server's `config`, then the keys — `FLOODA5_CESIUM_ION_TOKEN`
(Cesium ion access token: Google Photorealistic 3D Tiles, Cesium World
Terrain) and `FLOODA5_GOOGLE_TILES_KEY` (Google Map Tiles API key, the other
route to the Google tiles) — from the environment or a key file
(`io/FloodA5Keys.jl`: keys.json in the repository root or
~/.flooda5/keys.json), then `FLOODA5_CESIUM_URL` (base URL of a CesiumJS
build, e.g. a local copy for offline use), `FLOODA5_CHARTJS_URL` (the
Chart.js ES module), `FLOODA5_H5WASM_URL` (the h5wasm ES module, for
local files), `FLOODA5_TZLOOKUP_URL` (the tz-lookup ES module, for local
time at the run) and `FLOODA5_OVERPASS_URL` (the Overpass API interpreter the
server asks for OpenStreetMap buildings, `/api/osm-buildings`) from the
environment. The defaults are viewer-common/defaults.json.
"""
function viewer_config(s::VisServer)
    c = merge(Dict{String,Any}(_DEFAULTS), Dict{String,Any}("protocol" => PROTOCOL, "ion_token" => "", "google_key" => "",
                                                         "version" => FLOODA5_VERSION_TEXT))
    f = joinpath(s.viz_dir, "viewer-common", "config.json")
    if isfile(f)
        try
            for (k, v) in JSON3.read(read(f, String), Dict{String,Any})
                k == "cesium_ion_token" ? (c["ion_token"] = v) : (c[String(k)] = v)
            end
        catch e
            @warn "VisServer: cannot read $f" exception = e
        end
    end
    merge!(c, s.config)
    for (k, e) in (("ion_token", "FLOODA5_CESIUM_ION_TOKEN"), ("google_key", "FLOODA5_GOOGLE_TILES_KEY"))
        v = flooda5_key(e)
        isempty(v) || (c[k] = v)
    end
    v = get(ENV, "FLOODA5_CESIUM_URL", "")
    isempty(v) || (c["cesium_url"] = v)
    v = get(ENV, "FLOODA5_CHARTJS_URL", "")
    isempty(v) || (c["chartjs_url"] = v)
    v = get(ENV, "FLOODA5_H5WASM_URL", "")
    isempty(v) || (c["h5wasm_url"] = v)
    v = get(ENV, "FLOODA5_TZLOOKUP_URL", "")
    isempty(v) || (c["tzlookup_url"] = v)
    v = get(ENV, "FLOODA5_OVERPASS_URL", "")
    isempty(v) || (c["overpass_url"] = v)
    occursin("YOUR_", string(c["ion_token"])) && (c["ion_token"] = "")
    endswith(string(c["cesium_url"]), "/") || (c["cesium_url"] = string(c["cesium_url"], "/"))
    return c
end

# ---------------------------------------------------------------------------
# Shared palettes
# ---------------------------------------------------------------------------

"Files of the viewer directories never served as static files (palettes.json only through `/api/palettes`)."
const _NOT_SERVED = ("config.json", "keys.json", "palettes.json", "basemaps.json", "basemaps.local.json")

"Limits of a palette file (the same as the viewer's, viewer-common/js/palettes.js `LIMITS`)."
const PALETTE_LIMITS = (min_stops = 2, max_stops = 32, max_name = 40, max_palettes = 64, max_bytes = 256 * 1024)

# A name's length as JavaScript counts it (UTF-16 code units).
_js_length(s::AbstractString) = sum(c -> UInt32(c) > 0xffff ? 2 : 1, s; init = 0)
_is_number(x) = x isa Real && !(x isa Bool) && isfinite(x)
_keys_only(o, allowed) = all(k -> String(k) in allowed, keys(o))

"""
    validate_palettes(doc) → (palettes, nothing) | (nothing, error message)

Check a palette file (docs/DATA_FORMATS.md §6), as the viewer does
(viewer-common/js/palettes.js): `{"flooda5_palettes": 1, "palettes": [...]}`
and no other keys; 1–64 palettes, each `{"name", "stops"}` and no other keys;
names text of 1–40 characters (trimmed, no control characters), unique
ignoring case; 2–32 stops `{"pos", "color"}`, positions numbers in [0, 1] in
non-decreasing order, colours `"#rrggbb"` (returned in lower case).
"""
function validate_palettes(doc)
    L = PALETTE_LIMITS
    (doc isa AbstractDict && _keys_only(doc, ("flooda5_palettes", "palettes")) &&
     _is_number(get(doc, "flooda5_palettes", nothing)) && doc["flooda5_palettes"] == 1) ||
        return nothing, "not a palette file ({\"flooda5_palettes\": 1, \"palettes\": [...]})"
    ps = get(doc, "palettes", nothing)
    (ps isa AbstractVector && 1 <= length(ps) <= L.max_palettes) ||
        return nothing, "1–$(L.max_palettes) palettes are needed"
    out = Any[]; seen = Set{String}()
    for p in ps
        (p isa AbstractDict && _keys_only(p, ("name", "stops"))) ||
            return nothing, "a palette is {\"name\", \"stops\"}"
        n = get(p, "name", nothing)
        name = n isa AbstractString ? String(strip(n)) : ""
        (1 <= _js_length(name) <= L.max_name && !any(iscntrl, name)) ||
            return nothing, "a name must be text of 1–$(L.max_name) characters"
        lowercase(name) in seen && return nothing, "\"$name\" appears twice"
        push!(seen, lowercase(name))
        st = get(p, "stops", nothing)
        (st isa AbstractVector && L.min_stops <= length(st) <= L.max_stops) ||
            return nothing, "\"$name\": $(L.min_stops)–$(L.max_stops) stops are needed"
        stops = Any[]; last = -Inf
        for x in st
            (x isa AbstractDict && _keys_only(x, ("pos", "color"))) ||
                return nothing, "\"$name\": a stop is {\"pos\", \"color\"}"
            pos = get(x, "pos", nothing); col = get(x, "color", nothing)
            (_is_number(pos) && 0 <= pos <= 1) || return nothing, "\"$name\": positions are numbers from 0 to 1"
            (col isa AbstractString && occursin(r"^#[0-9a-fA-F]{6}$", col)) ||
                return nothing, "\"$name\": colours are \"#rrggbb\""
            pos < last && return nothing, "\"$name\": positions must be sorted"
            last = pos
            push!(stops, Dict("pos" => Float64(pos), "color" => lowercase(col)))
        end
        push!(out, Dict("name" => name, "stops" => stops))
    end
    return out, nothing
end

"""
    shared_palettes(s) / shared_palettes(dir) → Dict

`/api/palettes`: the palettes of `palettes.json` in `visualisation/viewer-common/`
(beside config.json; optional, a group's shared palettes) after
`validate_palettes`: `{"flooda5_palettes": 1, "palettes": [...]}` — an empty
list when the file is absent, and also an `"error"` when it cannot be read,
is larger than 256 KiB or fails a check (then none of it is offered). The
file is read on each request; it is never served as a static file.
"""
shared_palettes(s::VisServer) = shared_palettes(joinpath(s.viz_dir, "viewer-common"))
function shared_palettes(dir::AbstractString)
    out = Dict{String,Any}("flooda5_palettes" => 1, "palettes" => Any[])
    f = joinpath(dir, "palettes.json")
    isfile(f) || return out
    err = try
        if filesize(f) > PALETTE_LIMITS.max_bytes
            "larger than 256 KiB"
        else
            ps, e = validate_palettes(JSON3.read(read(f, String)))
            ps === nothing ? e : (out["palettes"] = ps; nothing)
        end
    catch e
        e isa InterruptException && rethrow()
        "not readable as JSON"
    end
    if err !== nothing
        out["error"] = "palettes.json: $err"
        @warn "VisServer: palettes.json ignored: $err" path = f
    end
    return out
end

# Basemaps and terrain (0.9.5): validate_basemaps, shared_basemaps (/api/basemaps)
include(joinpath(@__DIR__, "viewer_basemaps.jl"))
include(joinpath(@__DIR__, "viewer_buildings.jl"))
include(joinpath(@__DIR__, "viewer_osm.jl"))

# ---------------------------------------------------------------------------
# HTTP handling
# ---------------------------------------------------------------------------

const _MIME = Dict(".html" => "text/html; charset=utf-8", ".js" => "text/javascript; charset=utf-8",
                   ".mjs" => "text/javascript; charset=utf-8", ".css" => "text/css; charset=utf-8",
                   ".json" => "application/json", ".png" => "image/png", ".svg" => "image/svg+xml",
                   ".ico" => "image/x-icon", ".wasm" => "application/wasm",
                   ".glb" => "model/gltf-binary", ".txt" => "text/plain; charset=utf-8",
                   ".gltf" => "model/gltf+json", ".ktx2" => "image/ktx2", ".jpg" => "image/jpeg",
                   ".jpeg" => "image/jpeg", ".webp" => "image/webp")

_json(x; status = 200) = HTTP.Response(status, ["Content-Type" => "application/json",
                                                "Cache-Control" => "no-store"], JSON3.write(x))
_text(status, msg) = HTTP.Response(status, ["Content-Type" => "text/plain; charset=utf-8"], msg)
_binary(bytes) = HTTP.Response(200, ["Content-Type" => "application/octet-stream",
                                     "Cache-Control" => "no-store"], bytes)

"Float32 values as little-endian bytes: the array's own memory on a little-endian host (no copy)."
_le_bytes(v::Vector{Float32}) = ENDIAN_BOM == 0x04030201 ? reinterpret(UInt8, v) : collect(reinterpret(UInt8, htol.(v)))
_le_bytes(v::AbstractVector) = _le_bytes(Vector{Float32}(v))

function _host_ok(req::HTTP.Request)
    h = lowercase(HTTP.header(req, "Host", ""))
    name = startswith(h, "[") ? h[1:something(findfirst(']', h), length(h))] :
           first(split(h, ':'))
    return name in ("localhost", "127.0.0.1", "[::1]")
end

function _handle_stream(s::VisServer, http::HTTP.Stream)
    req = http.message
    if !_host_ok(req)
        HTTP.setstatus(http, 403); HTTP.startwrite(http); write(http, "Forbidden host")
        return
    end
    if HTTP.WebSockets.isupgrade(req) && HTTP.URI(req.target).path == "/api/live"
        HTTP.WebSockets.upgrade(ws -> _serve_ws(s, ws), http)
        return
    end
    resp = try
        _route(s, req)
    catch e
        @warn "VisServer: error handling $(req.method) $(req.target)" exception = (e, catch_backtrace())
        _text(500, "Internal error")
    end
    HTTP.setstatus(http, resp.status)
    for (k, v) in resp.headers
        HTTP.setheader(http, k => v)
    end
    HTTP.setheader(http, "Content-Length" => string(length(resp.body)))
    HTTP.startwrite(http)
    req.method == "HEAD" || write(http, resp.body)
    return
end

function _serve_ws(s::VisServer, ws)
    ch = Channel{String}(Inf)
    lock(s.lock) do
        put!(ch, JSON3.write((type = "hello", protocol = PROTOCOL,
                              mode = s.frames isa ReplayFrames ? "replay" : "live",
                              complete = s.complete, frames = _nframes(s.frames),
                              mesh_ready = s.mesh !== nothing)))
        push!(s.clients, ch)
        s.n_clients = length(s.clients)
        s.want_now = true             # live: a frame of the state now (`wants_frame`)
    end
    # The writer sends queued messages; when the queue is closed (`stop`, or
    # the client left) it closes the WebSocket, which ends the reader below
    # and the client's side.
    writer = @async begin
        try
            for msg in ch
                HTTP.WebSockets.send(ws, msg)
            end
        catch
        end
        try close(ws) catch end
    end
    try
        for _ in ws      # the client sends nothing we need; read until it closes
        end
    catch
    finally
        lock(s.lock) do; filter!(c -> c !== ch, s.clients); s.n_clients = length(s.clients); end
        close(ch)
        try wait(writer) catch end
    end
    return nothing
end

function _route(s::VisServer, req::HTTP.Request)
    req.method in ("GET", "HEAD") || return _text(405, "Method not allowed")
    uri = HTTP.URI(req.target)
    path = HTTP.unescapeuri(uri.path)
    parts = filter(!isempty, split(path, '/'))
    isempty(parts) && return HTTP.Response(302, ["Location" => "/viz/$(s.info["viewer"])/index.html" *
                                                 (isempty(uri.query) ? "" : "?" * uri.query)], "")
    if parts[1] == "viz"
        return _static(s, parts[2:end])
    elseif parts[1] == "tiles"
        return _tiles_file(s, parts[2:end])
    elseif parts[1] == "api" && length(parts) >= 2
        a = parts[2]
        a == "config" && length(parts) == 2 && return _json(viewer_config(s))
        a == "info"   && length(parts) == 2 && return _json(_info(s))
        a == "run"    && length(parts) == 2 && return _json(lock(() -> copy(s.run), s.lock))
        a == "inputs" && length(parts) == 2 && return _json(lock(() -> copy(s.inputs), s.lock))
        a == "about"  && length(parts) == 2 && return _json(about())
        a == "palettes" && length(parts) == 2 && return _json(shared_palettes(s))
        a == "basemaps" && length(parts) == 2 && return _json(shared_basemaps(s))
        if a == "mesh" && length(parts) == 2
            m = s.mesh
            return m === nothing ? HTTP.Response(204, "") : _binary(m.bytes)
        end
        if a == "frames"
            length(parts) == 2 && return _json(lock(s.lock) do
                (complete = s.complete, frames = _frame_list(s.frames))
            end)
            if length(parts) == 4
                id = tryparse(Int, parts[3])
                id === nothing && return _text(400, "Bad frame id")
                v = _frame_data(s, id, String(parts[4]); params = hazard_params(HTTP.queryparams(uri)))
                v === nothing && return _text(404, "No frame $id variable $(parts[4])")
                return _binary(_le_bytes(v))
            end
        end
        if a == "ranges" && length(parts) == 2
            q = HTTP.queryparams(uri)
            w = something(tryparse(Float64, get(q, "wet", "")), 0.05)
            w = isfinite(w) ? max(w, 0.0) : 0.05
            # (scanning frames takes a moment: off the server's thread)
            return _json(fetch(Threads.@spawn run_ranges(s; wet = w, params = hazard_params(q))))
        end
        if a == "stats" && length(parts) == 3
            name = String(parts[3])
            name in STAT_VARS || return _text(404, "No statistic $name")
            p = hazard_params(HTTP.queryparams(uri))
            v = file_stat(s, name, p)
            v === nothing && (v = get(run_stats(s, p), name, nothing))
            v === nothing && return _text(404, "No statistic $name for this run")
            return _binary(_le_bytes(v))
        end
        if a == "buildings" && length(parts) == 3
            r = run_buildings(s, String(parts[3]))
            r === nothing && return _text(404, "No buildings for tileset $(parts[3])")
            return _json(r)
        end
        if a == "osm-buildings" && length(parts) == 2
            # (reads frames and may download for minutes: the work is a task; this only looks at it)
            # (a download only on the viewer's own request: osm_fetch_allowed)
            d = run_osm_buildings(s, HTTP.queryparams(uri); fetch_ok = osm_fetch_allowed(req))
            return _json(d; status = d["status"] == "refused" ? 403 : 200)
        end
        if a == "static" && length(parts) == 3
            name = String(parts[3])
            # (a layer is read from the file when first asked for: off the server's thread)
            v = fetch(Threads.@spawn static_data(s, name))
            v === nothing && return _text(404, "No static layer $name")
            return _binary(_le_bytes(v))
        end
        if a == "cell" && length(parts) == 3
            return _cell(s, tryparse(Int, parts[3]), HTTP.queryparams(uri))
        end
        if a == "series" && length(parts) == 3
            q = HTTP.queryparams(uri)
            return _series(s, tryparse(Int, parts[3]), get(q, "var", "water_depth"), hazard_params(q))
        end
    end
    return _text(404, "Not found")
end

function _info(s::VisServer)
    osm = _host(overpass_url(s))                     # (reads config.json: outside the lock)
    lock(s.lock) do
        d = Dict{String,Any}(s.info)
        d["protocol"] = PROTOCOL
        d["mode"] = s.frames isa ReplayFrames ? "replay" : "live"
        d["complete"] = s.complete
        d["frames"] = _nframes(s.frames)
        d["vars"] = _vars(s)
        d["derived"] = _derived_names(s)
        d["stats"] = _stat_names(s)
        # local tilesets with a buildings layer (`/api/buildings/{name}`)
        d["buildings"] = sort!([k for (k, v) in s.tiles if isfile(joinpath(v, FEATURES_FILE))])
        # OpenStreetMap buildings on request (`/api/osm-buildings`): the Overpass server's host
        d["osm_buildings"] = osm
        d["static"] = copy(s.static.names)
        d["mesh_ready"] = s.mesh !== nothing
        s.mesh === nothing || (d["n_cells"] = s.mesh.n_cells)
        s.frames isa LiveFrames && (d["frame_interval"] = s.interval)     # live: s between frames now
        return d
    end
end

function _cell(s::VisServer, i, q)
    m = s.mesh
    (m === nothing || i === nothing || !(0 <= i < m.n_cells)) && return _text(404, "No such cell")
    k = i + 1          # the protocol's cell indices are 0-based (mesh order)
    fl = (x -> isfinite(x) ? x : nothing)
    vals = Dict{String,Any}()
    for v in static_names(s)
        x = static_value(s, v, k)
        x === nothing || (vals[v] = fl(x))
    end
    fid = tryparse(Int, get(q, "frame", ""))
    if fid !== nothing
        for v in _vars(s)
            d = _frame_data(s, fid, v)
            d === nothing || (vals[v] = fl(d[k]))
        end
        p = hazard_params(q)
        for v in _derived_names(s)
            d = derived_values(v, n -> (x = _frame_data(s, fid, n); x === nothing ? nothing : x[k:k]), p)
            d === nothing || (vals[v] = fl(d[1]))
        end
    end
    return _json((index = i, id = m.ids[k], lon = m.lon[k], lat = m.lat[k],
                  elevation = fl(m.elevation[k]), base = fl(m.base[k]), frame = fid, values = vals))
end

function _series(s::VisServer, i, var, params::HazardParams = HazardParams())
    m = s.mesh
    (m === nothing || i === nothing || !(0 <= i < m.n_cells)) && return _text(404, "No such cell")
    r = series_data(s, i + 1, String(var); params)
    r === nothing && return _text(404, "No variable $var")
    ids, t, vals = r
    return _json((index = i, id = m.ids[i + 1], var = var, frames = ids, t = t,
                  values = [isfinite(x) ? x : nothing for x in vals]))
end

"""
A file of a local 3D tileset (`local_tilesets`): /tiles/<name>/<path>, inside
the tileset's folder only (no `..`, hidden files or drive letters). Cached by
the browser for an hour (a tileset's files do not change while it is shown).
"""
function _tiles_file(s::VisServer, parts)
    (length(parts) >= 2 && haskey(s.tiles, parts[1])) || return _text(404, "Not found")
    for p in parts
        (p in (".", "..") || occursin('\\', p) || occursin(':', p) || startswith(p, ".")) &&
            return _text(403, "Forbidden")
    end
    root = abspath(s.tiles[parts[1]])
    f = abspath(joinpath(root, parts[2:end]...))
    (startswith(f, rstrip(root, ['/', '\\'])) && isfile(f)) || return _text(404, "Not found")
    ext = lowercase(splitext(f)[2])
    return HTTP.Response(200, ["Content-Type" => get(_MIME, ext, "application/octet-stream"),
                               "Cache-Control" => "max-age=3600"], read(f))
end

function _static(s::VisServer, parts)
    (length(parts) >= 2 && parts[1] in _STATIC_DIRS) || return _text(404, "Not found")
    for p in parts
        (p in (".", "..") || occursin('\\', p) || occursin(':', p) || startswith(p, ".")) &&
            return _text(403, "Forbidden")
    end
    root = abspath(s.viz_dir)
    f = abspath(joinpath(root, parts...))
    (startswith(f, root) && isfile(f)) || return _text(404, "Not found")
    basename(f) in _NOT_SERVED && return _text(404, "Not found")   # never served as files
    ext = lowercase(splitext(f)[2])
    return HTTP.Response(200, ["Content-Type" => get(_MIME, ext, "application/octet-stream"),
                               "Cache-Control" => "no-cache"], read(f))
end

end # module VisualisationServer
