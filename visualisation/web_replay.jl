# visualisation/web_replay.jl — replay an output file in a web globe viewer
#
#   julia --project=. visualisation/web_replay.jl RUN.h5 [--viewer cesium|giro3d] [options]
#   julia --project=. visualisation/web_replay.jl [--viewer cesium|giro3d] [options]
#   julia --project=. FloodModel.jl --replay RUN.h5 --vis cesium|giro3d [--vis-port PORT]
#
# Serves a recorded run (FloodA5 output, format 2: the mesh is in the file) to
# the CesiumJS viewer (visualisation/cesium/) or the Giro3D one
# (visualisation/giro3d/) and waits; open the printed URL. Both viewers are
# served either way (/viz/cesium/index.html, /viz/giro3d/index.html); --viewer
# picks the one / opens. Frames are read from the file on demand, so files of
# any length work; frames written after start-up are not picked up.
#
# Without a file the viewer starts with no run and offers to open one from
# the user's computer: the browser reads it (h5wasm), nothing is uploaded and
# the server only serves the pages. Any viewer page can open a local file
# ("Open file…" or drop it on the page).
#
# Options:
#   --viewer V           cesium (default) or giro3d
#   --port N             HTTP port (default 8080; --vis-port is accepted too)
#   --mesh FILE.parquet  the run's GeoParquet mesh (format-1 files only)
#   --offset M           vertical offset in metres from the model's heights to
#                        ellipsoidal ones (Google 3D tiles, Cesium World
#                        Terrain); without it the viewer estimates it from the
#                        basemap and remembers it
#   --autoplay           start playing when the page opens (otherwise it shows
#                        the first frame and waits for Play; also ?autoplay=1)
#   --open               open the viewer in the default browser
#   --tiles NAME=FOLDER  a local 3D tileset (a folder with tileset.json), served
#                        at /tiles/NAME/ and offered as a basemap ("Local 3D
#                        tiles"); repeat for several (also FLOODA5_VIS_TILES)
#
# Cesium ion: set FLOODA5_CESIUM_ION_TOKEN for Google Photorealistic 3D Tiles
# (both viewers) and Cesium World Terrain (CesiumJS) — docs/USER_GUIDE.md §6.2.

isdefined(Main, :FloodA5Output) || include(joinpath(@__DIR__, "..", "io", "FloodA5Output.jl"))
isdefined(Main, :FloodA5Analysis) || include(joinpath(@__DIR__, "..", "analysis", "FloodA5Analysis.jl"))
isdefined(Main, :VisualisationServer) || include(joinpath(@__DIR__, "VisualisationServer.jl"))

using HDF5

const _WEB_REPLAY_VARS = ("water_depth", "velocity", "vel_u", "vel_v", "saturation")

# Cells without a bed elevation (NaN: a raster's nodata kept as cells, the only kind of
# Cartesian raster mesh before 0.11.0, or cells outside the DEM) are outside the domain. Until
# 0.20.0 the model rained on them and they kept it (depth rising linearly); the replay shows
# them dry: these variables read 0 there, the per-cell statistics NaN.
const _NO_BED_ZERO = ("water_depth", "velocity", "vel_u", "vel_v")

"""
    no_bed_mask!(x, var, nobed) → x

Frame values `x` of variable `var` with the cells `nobed` (indices of cells without a bed
elevation) set to 0 for depth and velocities (`_NO_BED_ZERO`); other variables unchanged.
"""
function no_bed_mask!(x::AbstractVector, var::AbstractString, nobed::AbstractVector{<:Integer})
    (isempty(nobed) || !(var in _NO_BED_ZERO)) && return x
    @inbounds for i in nobed
        x[i] = zero(eltype(x))
    end
    return x
end

"""
    web_replay_server(h5; port = 8080, viewer = "cesium", parquet = nothing, offset = nothing,
                      autoplay = false) → (server, file)

Start a `VisualisationServer` serving the run recorded in `h5`. The HDF5 file
stays open for reading (close it after `VisualisationServer.stop`).
"""
function web_replay_server(h5::AbstractString; port::Integer = 8080, viewer::AbstractString = "cesium",
                           parquet = nothing, offset = nothing, autoplay::Bool = false)
    VS = VisualisationServer; FO = FloodA5Output; FA = FloodA5Analysis
    run = FA.load_run(h5; parquet)
    m = run.mesh
    isempty(m.polygons) &&
        error("$h5 has no cell polygons: a format-1 file needs --mesh FILE.parquet")
    isempty(run.t) && error("$h5 has no frames yet")
    base = VS.depth_datum(run.flow_model, m.elevation, m.static)
    payload = VS.encode_mesh(m.polygons, m.ids, m.elevation, base; lon = m.lon, lat = m.lat)
    f = h5open(h5, "r")
    vars = [v for v in _WEB_REPLAY_VARS if FO.has_var(f, v)]
    "water_depth" in vars || (close(f); error("$h5 has no water_depth frames"))
    iolock = ReentrantLock()                       # HDF5.jl is not thread-safe
    nobed = findall(isnan, m.elevation)            # cells without a bed: shown dry (no_bed_mask!)
    readvar = (k, v) -> no_bed_mask!(lock(() -> Float32.(FO.read_frame(f, v, k)), iolock), v, nobed)
    ri = FO.run_info(h5)
    info = Dict{String,Any}("label" => run.label, "flow_model" => run.flow_model,
                            "source" => abspath(h5), "id_scheme" => m.id_scheme,
                            "flooda5_version" => string(get(ri, "flooda5_version", "")))
    # the date and time of t = 0 (--start-time, UTC), as stored: the viewer's dates and sun
    st = get(ri, "start_time", nothing)
    st isa AbstractString && !isempty(st) && (info["start_time"] = String(st))
    isempty(nobed) || (info["no_bed_cells"] = length(nobed))
    config = Dict{String,Any}("autoplay" => autoplay)
    offset === nothing || (config["vertical_offset"] = Float64(offset))
    vis = try
        VS.start(; port = Int(port), viewer = String(viewer), info, config)
    catch
        close(f); rethrow()
    end
    VS.set_mesh!(vis, payload)
    nobedset = Set(nobed)
    readseries = (v, c) -> begin
        x = lock(() -> Float32.(FO.read_series(f, v, c)), iolock)
        (c in nobedset && v in _NO_BED_ZERO) ? fill!(x, 0f0) : x
    end
    filestats = lock(() -> FO.read_statistics(f), iolock)    # the model's /statistics (0.8.13), or nothing
    if filestats !== nothing && !isempty(nobed)               # per-cell statistics: none without a bed
        for x in values(filestats[1])
            length(x) == length(m.elevation) && (x[nobed] .= NaN32)
        end
    end
    VS.set_replay!(vis, run.t, vars, readvar; series = readseries, stats = filestats)
    # static layers (Manning's n, the mesh's own columns: /mesh), read when first asked for
    statics = lock(() -> FO.format_version(f) >= 2 ? VS.static_layer_names(FO.mesh_vars(f)) : String[], iolock)
    VS.set_static!(vis, statics, v -> lock(() -> Float32.(FO.read_mesh_var(f, v)), iolock);
                   cell = (v, k) -> lock(() -> f["mesh"][v][k], iolock))
    rec = lock(() -> FO.run_record(f), iolock)
    rec["file"] = abspath(h5)
    rec["label"] = run.label
    VS.set_run!(vis, rec)
    VS.set_inputs!(vis, lock(() -> FO.inputs_json(f), iolock))     # /api/inputs (/inputs, or derived)
    return vis, f
end

"""
    web_replay_empty(; port = 8080, viewer = "cesium") → server

Start a `VisualisationServer` with no run: the viewer opens with a prompt to
open an output file from the user's computer (read in the browser).
"""
web_replay_empty(; port::Integer = 8080, viewer::AbstractString = "cesium") =
    VisualisationServer.start(; port = Int(port), viewer = String(viewer),
                              info = Dict{String,Any}("label" => ""),
                              config = Dict{String,Any}("no_data" => true))

function _web_replay_usage(code::Int)
    println("""
Usage: julia --project=. visualisation/web_replay.jl [RUN.h5] [options]

Without RUN.h5 the viewer starts with no run and opens files from your
computer in the browser (nothing is uploaded).

  --viewer V           cesium (default) or giro3d
  --port N             HTTP port (default 8080)
  --mesh FILE.parquet  the run's GeoParquet mesh (format-1 files only)
  --offset M           vertical offset (m) to ellipsoidal heights (Google 3D
                       tiles); estimated from the basemap when not given
  --autoplay           start playing when the page opens
  --open               open the viewer in the default browser
  --tiles NAME=FOLDER  a local 3D tileset (a folder with tileset.json), shown
                       as a basemap; repeat for several
""")
    code == 0 || exit(code)
    return nothing
end

_open_browser(url) = VisualisationServer.open_browser(url)

"""
    web_replay_main(args) → nothing

The command line of visualisation/web_replay.jl (also `FloodModel.jl
--replay FILE --vis cesium|giro3d`). Blocks until interrupted.
"""
function web_replay_main(args::Vector{String})
    ("--help" in args || "-h" in args) && return _web_replay_usage(0)
    args = copy(args)
    opt(flag) = (i = findfirst(==(flag), args);
                 i === nothing ? nothing :
                 (i == length(args) ? error("$flag needs a value") :
                  (v = args[i+1]; deleteat!(args, [i, i+1]); v)))
    flag(fl) = (i = findfirst(==(fl), args); i === nothing ? false : (deleteat!(args, i); true))
    viewer = something(opt("--viewer"), "cesium")
    p1 = opt("--port"); p2 = opt("--vis-port")
    port = parse(Int, something(p1, p2, "8080"))
    mesh = opt("--mesh")
    off = opt("--offset")
    open_it = flag("--open")
    autoplay = flag("--autoplay")
    tiles = String[]
    while (v = opt("--tiles")) !== nothing
        push!(tiles, v)
    end
    isempty(tiles) || (ENV["FLOODA5_VIS_TILES"] = join(filter(!isempty, [get(ENV, "FLOODA5_VIS_TILES", ""); tiles]), ";"))
    files = filter(a -> !startswith(a, "--"), args)
    length(files) <= 1 || (println("ERROR: give at most one output file"); return _web_replay_usage(1))
    length(args) == length(files) || error("unknown option(s): $(join(filter(startswith("--"), args), " "))")
    vis, f = if isempty(files)
        (mesh === nothing && off === nothing) ||
            error("--mesh and --offset need an output file")
        (web_replay_empty(; port, viewer), nothing)
    else
        web_replay_server(files[1]; port, viewer, parquet = mesh,
                          offset = off === nothing ? nothing : parse(Float64, off), autoplay)
    end
    url = "http://localhost:$port/"
    @info (f === nothing ? "Viewer ($viewer, no run: open a file from the page)" : "Replay ($viewer)") *
          ": open $url in a browser (Ctrl-C to stop)"
    open_it && _open_browser(url)
    try
        wait(vis.shutdown)
    catch e
        e isa InterruptException || rethrow()
    finally
        VisualisationServer.stop(vis)
        f === nothing || close(f)
    end
    return nothing
end

if abspath(PROGRAM_FILE) == @__FILE__
    web_replay_main(copy(ARGS))
end
