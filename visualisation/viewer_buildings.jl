# viewer_buildings.jl — flooded buildings for the globe viewers (included in
# module VisualisationServer).
#
# A local 3D tileset with a GeoParquet companion layer of its features
# (3DGeo-Tiles: `metadata/features.parquet`, one row per feature with its 2D
# footprint) gets a building view: each building's footprint is matched to the
# mesh cells under it once (`building_cells`), and the depth at the building —
# the largest water depth over those cells — is read from every frame
# (`building_depths`). `GET /api/buildings/{tileset}` serves both; the viewer
# colours the buildings of the tiles by it (their EXT_structural_metadata
# `feature_id`) and plots the number flooded over the event.
#
# The footprints are read by `buildings_io.py` (pyarrow, pyproj, shapely) as a
# subprocess with the model's Python (as mesh/mesh_io.py; no PyCall in the server).

const BUILDINGS_SCRIPT = joinpath(@__DIR__, "buildings_io.py")
"The companion layer of a tileset folder (3DGeo-Tiles)."
const FEATURES_FILE = joinpath("metadata", "features.parquet")

"""
Building footprints in longitude/latitude (`read_footprints`): attributes per
building, exterior rings as CSR (`ring_off`, 1-based: ring r's points are
`ring_off[r]:ring_off[r+1]-1`; `ring_bldg[r]` its building, 1-based), and a
point inside each footprint (`clon`, `clat`; NaN if it has no geometry).
"""
struct Footprints
    feature_id :: Vector{String}
    name       :: Vector{String}
    class      :: Vector{String}
    height     :: Vector{Float64}
    ground     :: Vector{Float64}
    area       :: Vector{Float64}
    ring_bldg  :: Vector{Int}
    ring_off   :: Vector{Int}
    lon        :: Vector{Float64}
    lat        :: Vector{Float64}
    clon       :: Vector{Float64}
    clat       :: Vector{Float64}
    crs        :: String
end

_fnum(v) = v === nothing ? NaN : Float64(v)

"""
    read_footprints(json) → Footprints

The JSON `buildings_io.py` writes (a path, or the parsed object).
"""
read_footprints(path::AbstractString) = read_footprints(JSON3.read(read(path, String)))
function read_footprints(j)
    n = Int(j[:n])
    fp = Footprints(String.(j[:feature_id]), String.(j[:name]), String.(j[:class]),
                    _fnum.(j[:height_m]), _fnum.(j[:ground_elev_m]), _fnum.(j[:area_m2]),
                    Int.(j[:ring_building]) .+ 1, Int.(j[:ring_offsets]) .+ 1,
                    Float64.(j[:lon]), Float64.(j[:lat]), _fnum.(j[:clon]), _fnum.(j[:clat]), String(j[:crs]))
    all(v -> length(v) == n, (fp.feature_id, fp.height, fp.clon)) || error("buildings: inconsistent lengths")
    length(fp.ring_off) == length(fp.ring_bldg) + 1 || error("buildings: inconsistent rings")
    return fp
end

"""
    buildings_python() → path

The Python for `buildings_io.py`: `FLOODA5_PYTHON`, else PyCall's configured
interpreter (read from its deps.jl, PyCall not loaded), else `python`.
"""
function buildings_python()
    p = get(ENV, "FLOODA5_PYTHON", "")
    isempty(p) || return p
    pkg = Base.find_package("PyCall")
    if pkg !== nothing
        deps = joinpath(dirname(dirname(pkg)), "deps", "deps.jl")
        if isfile(deps)
            m = match(r"const python = \"((?:[^\"\\]|\\.)*)\"", read(deps, String))
            m === nothing || return unescape_string(m[1])
        end
    end
    return Sys.iswindows() ? "python" : "python3"
end

# a conda Python needs its DLL folders on PATH (Windows)
function _python_cmd(py::AbstractString, args...)
    d = dirname(py)
    extra = filter(isdir, [d, joinpath(d, "Library", "bin"), joinpath(d, "Scripts")])
    path = join(vcat(extra, get(ENV, "PATH", "")), Sys.iswindows() ? ';' : ':')
    return addenv(`$py $args`, "PATH" => path)
end

"""
    load_footprints(folder) → Footprints or nothing

The buildings of a tileset folder's companion layer (`metadata/features.parquet`),
or nothing without one. Read with `buildings_io.py` once; the result is kept
in a cache file beside it (`metadata/.flooda5-buildings.json`, rewritten when
the parquet file is newer), or in the temporary folder if the tileset's is
read-only.
"""
function load_footprints(folder::AbstractString)
    src = joinpath(folder, FEATURES_FILE)
    isfile(src) || return nothing
    cache = joinpath(dirname(src), ".flooda5-buildings.json")
    alt = joinpath(tempdir(), "flooda5-buildings-" * string(hash(abspath(src)); base = 16) * ".json")
    for c in (cache, alt)
        isfile(c) && mtime(c) >= mtime(src) && return read_footprints(c)
    end
    errbuf = IOBuffer()
    for c in (cache, alt)
        try
            run(pipeline(_python_cmd(buildings_python(), BUILDINGS_SCRIPT, src, c); stdout = devnull, stderr = errbuf))
            return read_footprints(c)
        catch e
            e isa InterruptException && rethrow()
            msg = String(take!(errbuf))
            c == alt && error("buildings: reading $src failed: $(isempty(msg) ? sprint(showerror, e) : msg)")
        end
    end
end

"""
    building_cells(fp, lon, lat; reach = nothing) → (offsets, cells)

The cells of each building (CSR, 1-based: building b's cells are
`cells[offsets[b]:offsets[b+1]-1]`, indices into the cell centres
`lon`, `lat`): those whose centre lies inside one of its footprint rings or
within `reach` metres of its outline (default: half the mean spacing of the
cells around the buildings: the median distance to the nearest centre), else the one nearest the point inside it if that
is within 1.5 spacings. A building away from the mesh gets none.
"""
function building_cells(fp::Footprints, lon::AbstractVector, lat::AbstractVector; reach = nothing)
    nb = length(fp.feature_id)
    isempty(fp.lon) && return (ones(Int, nb + 1), Int[])
    w, e = extrema(fp.lon); s, n = extrema(fp.lat)
    lon0 = (w + e) / 2; lat0 = (s + n) / 2
    ky = 6_371_000.0 * π / 180; kx = ky * cosd(lat0)
    margin = 200.0
    W = w - margin / kx; E = e + margin / kx; S = s - margin / ky; N = n + margin / ky
    cand = Int[]
    @inbounds for i in eachindex(lon)
        (W <= lon[i] <= E && S <= lat[i] <= N) && push!(cand, i)
    end
    isempty(cand) && return (ones(Int, nb + 1), Int[])
    cx = [(lon[i] - lon0) * kx for i in cand]; cy = [(lat[i] - lat0) * ky for i in cand]
    h = _spacing(cx, cy)                                         # the cells' spacing around the buildings
    r = reach === nothing ? h / 2 : Float64(reach)
    g = max(h, 2.0)                                              # hash cells (m)
    grid = Dict{Tuple{Int,Int},Vector{Int}}()
    for k in eachindex(cx)
        push!(get!(grid, (floor(Int, cx[k] / g), floor(Int, cy[k] / g)), Int[]), k)
    end
    sets = [Int[] for _ in 1:nb]
    for ring in eachindex(fp.ring_bldg)
        a, z = fp.ring_off[ring], fp.ring_off[ring+1] - 1
        z - a >= 2 || continue
        xs = [(fp.lon[j] - lon0) * kx for j in a:z]; ys = [(fp.lat[j] - lat0) * ky for j in a:z]
        x1, x2 = extrema(xs); y1, y2 = extrema(ys)
        b = fp.ring_bldg[ring]
        for gx in floor(Int, (x1 - r) / g):floor(Int, (x2 + r) / g), gy in floor(Int, (y1 - r) / g):floor(Int, (y2 + r) / g)
            for k in get(grid, (gx, gy), Int[])
                px, py = cx[k], cy[k]
                (x1 - r <= px <= x2 + r && y1 - r <= py <= y2 + r) || continue
                (_inside(xs, ys, px, py) || _near(xs, ys, px, py, r)) && push!(sets[b], cand[k])
            end
        end
    end
    for b in 1:nb
        (isempty(sets[b]) && isfinite(fp.clon[b])) || continue
        px = (fp.clon[b] - lon0) * kx; py = (fp.clat[b] - lat0) * ky
        best = 0; bd = 1.5h
        for gx in floor(Int, (px - bd) / g):floor(Int, (px + bd) / g), gy in floor(Int, (py - bd) / g):floor(Int, (py + bd) / g)
            for k in get(grid, (gx, gy), Int[])
                d = hypot(cx[k] - px, cy[k] - py)
                d < bd && (bd = d; best = cand[k])
            end
        end
        best > 0 && push!(sets[b], best)
    end
    offs = ones(Int, nb + 1)
    for b in 1:nb
        unique!(sort!(sets[b]))
        offs[b+1] = offs[b] + length(sets[b])
    end
    return offs, reduce(vcat, sets; init = Int[])
end

# the median distance from a centre to its nearest neighbour (up to 300 centres, against all)
function _spacing(cx, cy)
    n = length(cx)
    n < 2 && return 10.0
    step = max(1, n ÷ 300); d = Float64[]
    for k in 1:step:n
        m = Inf
        @inbounds for j in 1:n
            j == k && continue
            v = (cx[j] - cx[k])^2 + (cy[j] - cy[k])^2
            v > 0 && v < m && (m = v)
        end
        isfinite(m) && push!(d, sqrt(m))
    end
    return isempty(d) ? 10.0 : sort!(d)[(length(d) + 1) ÷ 2]
end

# even-odd point in polygon (ring closed or not)
function _inside(xs, ys, px, py)
    c = false; m = length(xs); j = m
    @inbounds for i in 1:m
        if (ys[i] > py) != (ys[j] > py) && px < (xs[j] - xs[i]) * (py - ys[i]) / (ys[j] - ys[i]) + xs[i]
            c = !c
        end
        j = i
    end
    return c
end

# within r of the ring's outline
function _near(xs, ys, px, py, r)
    m = length(xs)
    @inbounds for i in 1:m
        j = i == m ? 1 : i + 1
        dx = xs[j] - xs[i]; dy = ys[j] - ys[i]; L2 = dx * dx + dy * dy
        t = L2 > 0 ? clamp(((px - xs[i]) * dx + (py - ys[i]) * dy) / L2, 0.0, 1.0) : 0.0
        hypot(px - xs[i] - t * dx, py - ys[i] - t * dy) <= r && return true
    end
    return false
end

"""
    building_depths(frame, nframes, offsets, cells) → Matrix{Float32} (n_buildings × nframes)

The depth at each building in each frame: the largest finite water depth over
its cells (`frame(k)` returns frame k's depths in mesh order); NaN for a
building without cells or values.
"""
function building_depths(frame::Function, nframes::Integer, offs::AbstractVector{Int}, cells::AbstractVector{Int})
    nb = length(offs) - 1
    D = fill(NaN32, nb, nframes)
    for k in 1:nframes
        d = frame(k)
        d === nothing && continue
        @inbounds for b in 1:nb
            m = -Inf32
            for j in offs[b]:offs[b+1]-1
                v = Float32(d[cells[j]])
                isfinite(v) && v > m && (m = v)
            end
            isfinite(m) && (D[b, k] = m)
        end
    end
    return D
end

"""
    run_buildings(s, name) → Dict (the /api/buildings/{name} answer) or nothing

The buildings of local tileset `name` and their depths over the run: computed
once per tileset and frame count (a task; "computing" until it is done), then
kept. Nothing if the tileset has no companion layer.
"""
function run_buildings(s::VisServer, name::AbstractString)
    folder = get(s.tiles, name, nothing)
    (folder === nothing || s.mesh === nothing) && return nothing
    isfile(joinpath(folder, FEATURES_FILE)) || return nothing
    t = lock(s.lock) do
        f = s.frames
        stamp = f isa LiveFrames ? f.next : 0
        key = (String(name), stamp)
        task = get(s.buildings, key, nothing)
        if task === nothing
            m = s.mesh
            if f isa LiveFrames
                times = copy(f.t); data = [get(d, "water_depth", nothing) for d in f.data]
                frame = k -> data[k]
            else
                times = f.t; rd = f.read
                frame = k -> rd(k, "water_depth")
            end
            task = Threads.@spawn _buildings_answer(folder, m.lon, m.lat, times, frame)
            filter!(kv -> kv[1][1] != key[1] || kv[1][2] == stamp, s.buildings)     # older live states
            s.buildings[key] = task
        end
        task
    end
    istaskdone(t) || return Dict{String,Any}("status" => "computing")
    try
        return fetch(t)
    catch e
        lock(s.lock) do; filter!(kv -> kv[2] !== t, s.buildings); end
        return Dict{String,Any}("status" => "failed", "error" => sprint(showerror, e isa TaskFailedException ? e.task.exception : e))
    end
end

function _buildings_answer(folder, lon, lat, times, frame)
    fp = load_footprints(folder)
    offs, cells = building_cells(fp, lon, lat)
    D = building_depths(frame, length(times), offs, cells)
    return _buildings_dict(fp, offs, D, times)
end

# the answer's buildings and depths (status "ready"); also OpenStreetMap buildings' (viewer_osm.jl)
function _buildings_dict(fp::Footprints, offs, D, times)
    r3(v) = isfinite(v) ? round(Float64(v); digits = 3) : nothing
    return Dict{String,Any}(
        "status" => "ready", "n" => length(fp.feature_id), "crs" => fp.crs,
        "feature_id" => fp.feature_id, "name" => fp.name, "class" => fp.class,
        "height_m" => r3.(fp.height), "ground_elev_m" => r3.(fp.ground), "area_m2" => r3.(fp.area),
        "lon" => [isfinite(v) ? round(v; digits = 7) : nothing for v in fp.clon],
        "lat" => [isfinite(v) ? round(v; digits = 7) : nothing for v in fp.clat],
        "n_cells" => diff(offs), "t" => Float64.(times),
        # frame-major: depth[k * n + b] (0-based), m
        "depth" => [r3(D[b, k]) for b in axes(D, 1), k in axes(D, 2)] |> vec)
end
