# test/vis_large_fixture.jl — a synthetic large output file for the globe
# viewers' large-mesh work (projectinstructions/FloodA5_LargeMesh_Viewers_2026-12.md,
# stage 0): a square grid of N cells (~10 m, Cartesian-like, closed rings as
# CartesianGrid writes them) with a few frames of a valley filling up, written
# through FloodA5Output. Not a model run: values are made up, only the shape
# of the data matters.
#
#   julia --project=. test/vis_large_fixture.jl N [--frames F] [--out FILE.h5]
#                     [--bench] [--payload FILE.bin]
#
#   N           number of cells (e.g. 1000000, 4680000, 10600000)
#   --frames F  frames (default 4)
#   --out       the file (default test/case_runs/vis_large/vis_large_N.h5; git-ignored)
#   --bench     after writing (or on an existing file: --bench only re-reads it),
#               time FA.load_run and VisualisationServer.encode_mesh and print
#               the payload size
#   --payload   with --bench: write the /api/mesh payload to FILE.bin (input
#               for visualisation/viewer-common/tools/bench_geometry.mjs)
#
# Serve it with
#   FLOODA5_NO_VIS=1 julia --project=. visualisation/web_replay.jl test/case_runs/vis_large/vis_large_N.h5 --port 8161
# and check it with visualisation/viewer-common/tools/smoke.mjs (docs/GLOBE_VIEWERS.md
# "Measurements"). Memory: ~150 B per cell while writing (N = 10.6M: ~2 GB).

isdefined(Main, :FloodA5Output) || include(joinpath(@__DIR__, "..", "io", "FloodA5Output.jl"))
using HDF5, Printf
isdefined(Main, :FO) || (const FO = FloodA5Output)

const VIS_LARGE_DIR = joinpath(@__DIR__, "case_runs", "vis_large")

"""
Cell polygons of a square grid without storing them: cell i's closed ring
(5 vertices, as CartesianGrid writes them) is made on access. `_write_mesh!`
only needs `length` and iteration of each ring's `(lon, lat)` points.
"""
struct _SquareRings <: AbstractVector{NTuple{5,NTuple{2,Float64}}}
    n::Int; nx::Int; lon0::Float64; lat0::Float64; dlon::Float64; dlat::Float64
end
Base.size(g::_SquareRings) = (g.n,)
function Base.getindex(g::_SquareRings, i::Int)
    r, c = divrem(i - 1, g.nx)
    x0 = g.lon0 + c * g.dlon; y0 = g.lat0 + r * g.dlat
    x1 = g.lon0 + (c + 1) * g.dlon; y1 = g.lat0 + (r + 1) * g.dlat
    return ((x0, y0), (x1, y0), (x1, y1), (x0, y1), (x0, y0))
end

"""
    write_vis_large(path, n; frames = 4, dx = 10.0) → path

A square grid of `n` cells of about `dx` metres (row-major from the
south-west, rows of constant latitude, as the Alzette Cartesian files), a
valley along x whose water rises over `frames` frames (water_depth,
velocity). Elevations are a valley with a gentle slope and some roughness.
"""
function write_vis_large(path::AbstractString, n::Integer; frames::Integer = 4, dx::Real = 10.0)
    n > 0 || error("n must be positive")
    nx = ceil(Int, sqrt(n)); ny = cld(n, nx)
    lat0 = 49.55; lon0 = 6.05
    dlat = dx / 111_320.0; dlon = dx / (111_320.0 * cosd(lat0 + ny * dlat / 2))
    W = nx * dx; H = ny * dx
    xm = Vector{Float64}(undef, n); ym = Vector{Float64}(undef, n)
    clon = Vector{Float64}(undef, n); clat = Vector{Float64}(undef, n)
    z = Vector{Float64}(undef, n)
    for i in 1:n
        r, c = divrem(i - 1, nx)
        x = (c + 0.5) * dx; y = (r + 0.5) * dx
        xm[i] = x; ym[i] = y
        clon[i] = lon0 + (c + 0.5) * dlon; clat[i] = lat0 + (r + 0.5) * dlat
        z[i] = 200.0 + 20.0 * abs(2y / H - 1)^1.5 + 5.0 * (1 - x / W) +
               0.3 * sin(x / 37) * cos(y / 53)
    end
    ids = [string("r", (i - 1) ÷ nx, "c", (i - 1) % nx) for i in 1:n]
    cells = (ids = ids, center_lons = clon, center_lats = clat, elevations = z,
             static_vars = Dict{String,Vector{Float64}}(), id_scheme = "cartesian",
             cell_area = fill(Float64(dx)^2, n),
             polygons = _SquareRings(n, nx, lon0, lat0, dlon, dlat),
             mesh_meta = Dict{String,Any}("mesh_family" => "vis_large_fixture", "target_dx_m" => Float64(dx)))
    run = Dict{String,Any}("argv" => ["--flow-model", "standard"],
                           "options" => Dict{String,Any}("flow_model" => "standard"),
                           "flow_model" => "standard", "backend" => "synthetic")
    mkpath(dirname(abspath(path)))
    FO.create_output(path; flooda5_version = "vis-large-fixture", cells, run)
    d = Vector{Float64}(undef, n); v = Vector{Float64}(undef, n)
    for k in 1:frames
        h = 9.0 * k / frames                       # the level rises: more of the valley wet each frame
        for i in 1:n
            lvl = 200.0 + 5.0 * (1 - xm[i] / W) + h
            d[i] = max(0.0, lvl - z[i])
            v[i] = d[i] > 0 ? 0.4 + 0.3 * sin(xm[i] / 113 + k) * cos(ym[i] / 97) + 0.1 * d[i] : 0.0
        end
        FO.append_frame!(path, 600.0 * (k - 1), ["water_depth" => d, "velocity" => v])
    end
    FO.write_summary!(path, Dict{String,Any}("completed" => true, "n_frames" => frames))
    return path
end

"Time `FA.load_run` and `encode_mesh` on `path`; write the payload to `payload` if given."
function bench_vis_large(path::AbstractString; payload = nothing)
    isdefined(Main, :VisualisationServer) || error("include visualisation/web_replay.jl first")
    FA = Main.FloodA5Analysis; VS = Main.VisualisationServer
    GC.gc()
    t = @elapsed run = FA.load_run(path)
    m = run.mesh
    base = VS.depth_datum(run.flow_model, m.elevation, m.static)
    VS.encode_mesh(m.polygons[1:min(end, 10)], m.ids[1:min(end, 10)], m.elevation[1:min(end, 10)],
                   base[1:min(end, 10)])                                  # (compile)
    GC.gc()
    stats = @timed VS.encode_mesh(m.polygons, m.ids, m.elevation, base; lon = m.lon, lat = m.lat)
    p = stats.value
    @printf("cells %d  load_run %.2f s  encode_mesh %.2f s (allocated %.0f MB)  payload %.1f MB (%.1f B/cell)\n",
            p.n_cells, t, stats.time, stats.bytes / 2^20, length(p.bytes) / 1e6, length(p.bytes) / p.n_cells)
    payload === nothing || (write(payload, p.bytes); println("payload: ", payload))
    return p
end

# (FA and VisualisationServer for --bench: included at top level, before they are used)
if abspath(PROGRAM_FILE) == (@__FILE__) && "--bench" in ARGS && !isdefined(Main, :VisualisationServer)
    include(joinpath(@__DIR__, "..", "visualisation", "web_replay.jl"))
end

if abspath(PROGRAM_FILE) == @__FILE__
    args = copy(ARGS)
    opt(name, d) = (i = findfirst(==(name), args); i === nothing ? d : args[i + 1])
    isempty(args) && (println("usage: julia --project=. test/vis_large_fixture.jl N [--frames F] [--out FILE.h5] [--bench] [--payload FILE.bin]"); exit(2))
    n = parse(Int, args[1])
    frames = parse(Int, opt("--frames", "4"))
    out = opt("--out", joinpath(VIS_LARGE_DIR, "vis_large_$(n).h5"))
    if !("--bench" in args) || !isfile(out)
        t = @elapsed write_vis_large(out, n; frames)
        @printf("wrote %s: %d cells, %d frames, %.0f MB, %.1f s\n", out, n, frames, filesize(out) / 1e6, t)
    end
    "--bench" in args && bench_vis_large(out; payload = opt("--payload", nothing))
end
