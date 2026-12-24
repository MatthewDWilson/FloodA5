"""
    FloodA5Output

The FloodA5 HDF5 output format: writer and reader in one place. Format
version 2 (FloodA5 0.4.0) is self-describing, so that a run can be
reproduced exactly from its output file (`FloodModel.jl --rerun out.h5`) and
replayed or analysed without the original mesh file.

Layout (format_version 2)
-------------------------
    /                     attrs: format, format_version, flooda5_version, created_utc
    /run                  attrs: git_commit, git_dirty, julia_version, hostname, cwd,
                                 backend, threads, cell_order, flow_model, started_utc,
                                 start_time (--start-time: the date and time of t = 0, UTC)
      argv                JSON array: the command line (empty if not run from the CLI)
      options             JSON object: every option after the --scheme defaults
      git_diff            the uncommitted patch (only if the working tree was dirty)
      project, manifest   Project.toml / Manifest.toml text of the active environment
      inputs/NN           one group per input file: attrs role, flag, argv_value,
                          original_path, sha256, size, embedded (, state_id: a
                          restart's checkpoint); dataset `bytes`
      restart/            a run continued from a checkpoint (--restart): attrs
                          checkpoint, state_id, t0, step0, frame_count0, mode, …;
                          datasets overrides, parent_run (JSON) — `restart_info`
    /mesh                 static data, written once
      cell_ids, center_lons, center_lats, elevations, <static vars>   (as in format 1)
      cell_area           plan area (m²)
      manning_n           Manning's n each cell uses (0.12.0: the friction raster or the
                          mesh's friction column, else --manning-n)
      polygon_offsets     CSR offsets (n_cells+1, 0-based) into polygon_lon/lat
      polygon_lon, polygon_lat   cell polygon vertices, as stored in the mesh file
      neighbours          (n_cells × max_nb in C order) neighbour indices, 0-based, -1 = none
      edge_cells          (n_edges × 2) file-order cells of each edge (only with flux_Q)
      source/             the mesh file: attrs embedded ("full"|"geometry"), kind,
                          original_path, sha256, size; datasets `parquet` (bytes, full
                          only) and `prj`
    /results              time series, one dataset per variable
      t                   (n_frames,) simulation time (s)
      <var>               (n_frames × n_cells in C order; n_cells × n_frames in Julia)
                          water_depth, volume, saturation, velocity, vel_u, vel_v;
                          flux_Q (n_edges) only for SGS R-A runs
    /initial              the initial state, when the run did not start dry
                          (--start-depth): volume, water_depth (n_cells) and attrs
                          (source, raster, vol_initial_m3, …); a restarted run's
                          state at t0 (source = restart, t)
    /inputs               the resolved inputs (layout 1): sources/, rainfall/, boundaries/
                          (written when the run starts) and applied/ (a row per frame:
                          the volumes applied over the interval) — io/FloodA5Inputs.jl
    /summary              attrs, written when the run ends: completed, n_steps, …

Chunks are one frame × up to 4096 cells (deflate 4, as format 1): a frame is a
contiguous read, a cell's time series one small read per frame.

Checkpoint files (format "FloodA5 checkpoint" 1: the state a run carries from
step to step) are written and read here too: io/FloodA5Checkpoint.jl,
`write_checkpoint`, `read_checkpoint`, `checkpoint_info` (DATA_FORMATS §2b).

Format 1 (FloodA5 ≤ 0.3.x: one `/frames/NNNNNN` group per output time, no
`/run`, no geometry) is still readable through the same functions.

Indices returned by the reader are 1-based Julia indices; the file stores
0-based indices (`start_index` attribute) so that Python readers need no
conversion.
"""
module FloodA5Output

using HDF5
using JSON3
using SHA
using Dates
import TOML

const FORMAT_NAME    = "FloodA5 output"
const FORMAT_VERSION = 2
const CELL_CHUNK     = 4096
const EMBED_MAX_BYTES = 64 * 1024^2     # larger input files are referenced, not embedded

_filters() = [HDF5.Filters.Deflate(4)]   # as format 1; shuffle made Carlisle outputs 11% larger
_nowutc()  = Dates.format(Dates.now(Dates.UTC), "yyyy-mm-ddTHH:MM:SS") * "Z"
sha256_file(path::AbstractString) = bytes2hex(open(SHA.sha256, path))

# ═══════════════════════════════════════════════════════════════════════════
# Provenance
# ═══════════════════════════════════════════════════════════════════════════

function _git(repo::AbstractString, args::Vector{String})
    try
        return read(pipeline(Cmd(vcat(["git", "-C", repo], args)); stderr = devnull), String)
    catch
        return nothing
    end
end

"""
    provenance(repo_dir) → Dict

Code and environment identity: git commit, whether the working tree had
uncommitted changes (and the patch), Julia version, host, and the active
environment's Project.toml/Manifest.toml.
"""
function provenance(repo_dir::AbstractString)
    d = Dict{String,Any}()
    commit = _git(repo_dir, ["rev-parse", "HEAD"])
    d["git_commit"] = commit === nothing ? "unknown" : strip(commit)
    status = _git(repo_dir, ["status", "--porcelain", "--untracked-files=no", "--ignore-submodules"])
    d["git_dirty"] = status === nothing ? false : !isempty(strip(status))
    if d["git_dirty"]
        diff = _git(repo_dir, ["diff", "HEAD", "--ignore-submodules"])
        diff !== nothing && (d["git_diff"] = diff)
    end
    d["julia_version"] = string(VERSION)
    d["hostname"]      = gethostname()
    proj = Base.active_project()
    if proj !== nothing && isfile(proj)
        d["project"] = read(proj, String)
        man = joinpath(dirname(proj), "Manifest.toml")
        isfile(man) && (d["manifest"] = read(man, String))
    end
    return d
end

# ═══════════════════════════════════════════════════════════════════════════
# Writer
# ═══════════════════════════════════════════════════════════════════════════

"""
    create_output(path; flooda5_version, cells, run, inputs, mesh_source)

Create a format-2 output file (overwriting `path`) with its static parts.

- `cells`: NamedTuple with `ids`, `center_lons`, `center_lats`, `elevations`,
  `static_vars` (Dict name → vector), `id_scheme`, and optionally `cell_area`,
  `manning_n` (the n each cell uses, 0.12.0),
  `polygons` (per cell a vector of `[lon, lat]` vertices) — or the same as
  flat arrays, `polygon_offsets` (n + 1, 0-based), `polygon_lon`,
  `polygon_lat` — and `neighbours` (max_nb × n_cells, 1-based, 0 = none) —
  all in the mesh file's cell order. The static variables and the metadata
  are written in the order of their names.
- `run`: Dict of run metadata (see the module docstring); `argv` (vector of
  strings) and `options` (Dict) are stored as JSON, `git_diff`, `project`,
  `manifest` as text, everything else scalar as attributes.
- `inputs`: vector of NamedTuples `(role, flag, argv_value, path)`.
- `mesh_source`: `nothing` or NamedTuple `(embed, path, original_path, kind)`;
  `embed` is `:full` (store the file's bytes) or `:geometry` (checksum only).
"""
function create_output(path::AbstractString; flooda5_version::AbstractString = "unknown",
                       cells, run::AbstractDict = Dict{String,Any}(),
                       inputs = NamedTuple[], mesh_source = nothing,
                       embed_max_bytes::Integer = EMBED_MAX_BYTES)
    h5open(path, "w") do f
        a = attributes(f)
        a["format"] = FORMAT_NAME
        a["format_version"] = FORMAT_VERSION
        a["flooda5_version"] = String(flooda5_version)
        a["created_utc"] = _nowutc()
        _write_run!(f, run, inputs, embed_max_bytes)
        _write_mesh!(f, cells, mesh_source)
        r = create_group(f, "results")
        create_dataset(r, "t", Float64, dataspace((0,); max_dims = (-1,)); chunk = (1024,))
    end
    return path
end

function _write_run!(f, run::AbstractDict, inputs, embed_max_bytes)
    g = create_group(f, "run")
    g["argv"]    = JSON3.write(get(run, "argv", String[]); allow_inf = true)
    g["options"] = JSON3.write(get(run, "options", Dict{String,Any}()); allow_inf = true)
    for k in ("git_diff", "project", "manifest")
        v = get(run, k, "")
        isempty(v) || (g[k] = String(v))
    end
    for (k, v) in run
        k in ("argv", "options", "git_diff", "project", "manifest") && continue
        attributes(g)[String(k)] = v isa Union{Symbol,AbstractString} ? String(v) : v
    end
    gi = create_group(g, "inputs")
    for (i, inp) in enumerate(inputs)
        gk = create_group(gi, lpad(string(i), 2, '0'))
        a = attributes(gk)
        a["role"] = String(inp.role); a["flag"] = String(inp.flag)
        a["argv_value"] = String(inp.argv_value)
        a["original_path"] = abspath(inp.path)
        if isfile(inp.path)
            # (`input_records`: size and checksum worked out once, for checkpoints)
            sz = hasproperty(inp, :size) ? inp.size : filesize(inp.path)
            a["size"] = sz
            a["sha256"] = hasproperty(inp, :sha256) ? inp.sha256 : sha256_file(inp.path)
            # (a restart's checkpoint: referenced by its state_id, never embedded)
            emb = sz <= embed_max_bytes && (!hasproperty(inp, :embed) || inp.embed)
            a["embedded"] = emb
            emb && sz > 0 && (gk["bytes"] = read(inp.path))
        else
            a["size"] = -1; a["sha256"] = ""; a["embedded"] = false
        end
        hasproperty(inp, :state_id) && (a["state_id"] = String(inp.state_id))
    end
end

function _write_mesh!(f, c, mesh_source)
    g = create_group(f, "mesh")
    n = length(c.ids)
    g["cell_ids"] = c.ids
    attributes(g)["id_scheme"] = c.id_scheme
    # The mesh file's other metadata (0.8.1; docs/DATA_FORMATS.md §2): scalar
    # values as attributes of /mesh (DGGS: mesh_family, dggs_level, …)
    if haskey(c, :mesh_meta) && c.mesh_meta !== nothing
        # (by name: the file does not depend on the Dict's order)
        for k in sort!(collect(keys(c.mesh_meta)))
            v = c.mesh_meta[k]
            k in ("id_scheme", "a5_id_scheme") && continue
            if v isa Bool
                attributes(g)[k] = Int8(v)            # HDF5 has no boolean attributes
            elseif v isa Union{Integer,AbstractFloat,AbstractString}
                attributes(g)[k] = v isa AbstractString ? String(v) : v
            end
        end
    end
    g["center_lons"] = c.center_lons
    g["center_lats"] = c.center_lats
    g["elevations"]  = c.elevations
    reserved = ("cell_ids", "center_lons", "center_lats", "elevations", "cell_area",
                "polygon_offsets", "polygon_lon", "polygon_lat", "neighbours",
                "edge_cells", "source", "manning_n")
    for name in sort!(collect(keys(c.static_vars)))
        (name == "elevation" || name in reserved) && continue
        g[name] = c.static_vars[name]
    end
    if haskey(c, :cell_area) && c.cell_area !== nothing
        g["cell_area"] = c.cell_area
    end
    # 0.12.0: the Manning's n each cell uses (after the fallback to --manning-n)
    if haskey(c, :manning_n) && c.manning_n !== nothing
        g["manning_n"] = collect(Float64, c.manning_n)
    end
    flat = haskey(c, :polygon_offsets) && c.polygon_offsets !== nothing
    if flat || (haskey(c, :polygons) && c.polygons !== nothing)
        offs, lon, lat = if flat
            length(c.polygon_offsets) == n + 1 ||
                throw(DimensionMismatch("polygon_offsets: $(length(c.polygon_offsets)) for $n cells"))
            (Vector{Int64}(c.polygon_offsets), Vector{Float64}(c.polygon_lon), Vector{Float64}(c.polygon_lat))
        else
            o = Vector{Int64}(undef, n + 1); o[1] = 0
            for i in 1:n
                o[i+1] = o[i] + length(c.polygons[i])
            end
            x = Vector{Float64}(undef, o[end]); y = Vector{Float64}(undef, o[end])
            for i in 1:n, (j, v) in enumerate(c.polygons[i])
                x[o[i] + j] = v[1]; y[o[i] + j] = v[2]
            end
            (o, x, y)
        end
        nv = offs[end]
        g["polygon_offsets"] = offs
        attributes(g["polygon_offsets"])["start_index"] = 0
        if nv > 0
            ch = (min(nv, 4 * CELL_CHUNK),)
            write(create_dataset(g, "polygon_lon", Float64, (nv,); chunk = ch, filters = _filters()), lon)
            write(create_dataset(g, "polygon_lat", Float64, (nv,); chunk = ch, filters = _filters()), lat)
        end
    end
    if haskey(c, :neighbours) && c.neighbours !== nothing
        nb = Int32.(c.neighbours) .- Int32(1)        # 0 → -1 (none), k → k-1
        g["neighbours"] = nb
        attributes(g["neighbours"])["start_index"] = 0
        attributes(g["neighbours"])["fill_value"] = -1
    end
    mesh_source === nothing && return
    s = create_group(g, "source")
    a = attributes(s)
    a["embedded"] = String(mesh_source.embed)
    a["kind"] = String(mesh_source.kind)
    a["original_path"] = mesh_source.original_path === nothing ? "" : abspath(mesh_source.original_path)
    p = mesh_source.path
    if p !== nothing && isfile(p)
        # (a checksum the run already computed for this file: its prepared mesh's, fast start-up stage C)
        sha = haskey(mesh_source, :sha256) ? mesh_source.sha256 : nothing
        a["sha256"] = sha === nothing ? sha256_file(p) : String(sha)
        a["size"] = filesize(p)
        mesh_source.embed === :full && (s["parquet"] = read(p))
        prj = splitext(p)[1] * ".prj"
        isfile(prj) && (s["prj"] = read(prj, String))
    else
        a["sha256"] = ""; a["size"] = -1
    end
end

function _create_series(r, name::AbstractString, n::Integer, k0::Integer)
    create_dataset(r, name, Float64, dataspace((n, k0); max_dims = (n, -1));
                   chunk = (min(max(n, 1), CELL_CHUNK), 1), filters = _filters())
end

"""
    append_frame!(path, t, vars; edge_vars = (), edge_cells = nothing)

Append one output time: `vars` and `edge_vars` are iterables of
`name => vector` (per cell in file order, per edge). An edge variable
(flux_Q) is created at its first appearance; earlier frames read as 0.
`edge_cells` (n_edges × 2 file-order cells, 1-based) is written once, with
the first edge variable. `inputs_row`: the frame's row of `/inputs/applied`
(io/FloodA5Inputs.jl; skipped if the file has none).
"""
function append_frame!(path::AbstractString, t::Real, vars; edge_vars = (), edge_cells = nothing,
                       inputs_row = nothing)
    h5open(path, "r+") do f
        inputs_row === nothing || _append_inputs_row!(f, inputs_row)
        r = f["results"]
        dt = r["t"]
        k = length(dt) + 1
        HDF5.set_extent_dims(dt, (k,))
        dt[k:k] = [Float64(t)]
        for (name, data) in Iterators.flatten((vars, edge_vars))
            n = length(data)
            ds = haskey(r, name) ? r[name] : _create_series(r, name, n, k - 1)
            HDF5.set_extent_dims(ds, (n, k))
            ds[:, k] = data
        end
        if !isempty(edge_vars) && edge_cells !== nothing && !haskey(f["mesh"], "edge_cells")
            f["mesh"]["edge_cells"] = Int32.(permutedims(edge_cells)) .- Int32(1)
            attributes(f["mesh"]["edge_cells"])["start_index"] = 0
        end
    end
    return nothing
end

"""
    write_summary!(path, summary::AbstractDict)

Write the end-of-run summary (`/summary` attributes). A file without
`/summary` belongs to a run that did not finish.
"""
function write_summary!(path::AbstractString, summary::AbstractDict)
    h5open(path, "r+") do f
        haskey(f, "summary") && delete_object(f, "summary")
        g = create_group(f, "summary")
        attributes(g)["finished_utc"] = _nowutc()
        for (k, v) in summary
            attributes(g)[String(k)] = v isa Symbol ? String(v) : v
        end
    end
    return nothing
end

"""
    write_initial!(path, vars, attrs::AbstractDict)

Write the run's initial state (`/initial`, a run that does not start dry:
`--start-depth`): `vars` is an iterable of `name => vector` (per cell, file
order; FloodModel.jl writes `volume`, m³, and `water_depth`, m), `attrs`
say where it came from and its totals. Read with `read_initial`, or
`read_var(f, "initial_<name>")`.
"""
function write_initial!(path::AbstractString, vars, attrs::AbstractDict)
    h5open(path, "r+") do f
        haskey(f, "initial") && delete_object(f, "initial")
        g = create_group(f, "initial")
        for (k, v) in attrs
            attributes(g)[String(k)] = v isa Symbol ? String(v) : v
        end
        for (name, data) in vars
            n = length(data)
            write(create_dataset(g, String(name), Float64, (n,); chunk = (min(max(n, 1), CELL_CHUNK),),
                                 filters = _filters()), collect(Float64, data))
        end
    end
    return nothing
end

"""
    write_restart!(path, attrs; overrides, parent_run, changes)

Record that the run continues a checkpoint (`--restart`; DATA_FORMATS §2):
`/run/restart` with `attrs` (checkpoint, state_id, t0, step0,
frame_count0, mode, the segment's start values, …; `nothing` values
skipped) and three JSON datasets, `overrides` (the flags given with
`--restart`), `parent_run` (the checkpoint's run record, `run_record`:
without the long texts) and `changes` (a branch's changed options and
input files: `key`, `class`, `parent`, `child`, `physics`). Read with
`restart_info`.
"""
function write_restart!(path::AbstractString, attrs::AbstractDict; overrides::AbstractVector = String[],
                        parent_run::AbstractDict = Dict{String,Any}(), changes::AbstractVector = Any[])
    h5open(path, "r+") do f
        haskey(f["run"], "restart") && delete_object(f["run"], "restart")
        g = create_group(f["run"], "restart")
        for (k, v) in attrs
            v === nothing && continue
            attributes(g)[String(k)] = v isa Union{Symbol,AbstractString} ? String(v) : v isa Bool ? Int(v) : v
        end
        g["overrides"] = JSON3.write(String.(overrides))
        g["parent_run"] = JSON3.write(_plain(parent_run); allow_inf = true)
        g["changes"] = JSON3.write(changes; allow_inf = true)
    end
    return nothing
end

"""
    restart_info(f) → Dict

`/run/restart` of a run continued from a checkpoint (`write_restart!`): its
attributes, `overrides` (Vector{String}), `parent_run` (Dict) and `changes`
(a Vector of Dicts; empty for a continuation and before 0.16.2); an empty
Dict for any other file. `run_info` includes it as `restart`.
"""
function restart_info(f::HDF5.File)
    (haskey(f, "run") && haskey(f["run"], "restart")) || return Dict{String,Any}()
    g = f["run/restart"]
    d = attrs_dict(g)
    d["overrides"] = String.(JSON3.read(read(g["overrides"])))
    d["parent_run"] = _plain(copy(JSON3.read(read(g["parent_run"]); allow_inf = true)))
    d["changes"] = haskey(g, "changes") ?
        Any[_plain(copy(c)) for c in JSON3.read(read(g["changes"]); allow_inf = true)] : Any[]
    return d
end

"""
    write_statistics!(path, stats::AbstractDict, attrs::AbstractDict)

Write the statistics over the run that the model gathers while it runs
(`/statistics`, since 0.8.13): one Float32 dataset per statistic
(`max_water_depth`, `time_max_water_depth`, …; n_cells, file order) and
attributes saying how they were gathered (`cadence`, `interval_s`,
`flood_depth`, `n_states`, `t_last`). The model rewrites
them with every output frame, so a run that stops early keeps the
statistics of its frames. The datasets are contiguous and overwritten in
place (a rewritten compressed dataset would leave its old space unused).
"""
function write_statistics!(path::AbstractString, stats::AbstractDict, attrs::AbstractDict)
    h5open(path, "r+") do f
        g = haskey(f, "statistics") ? f["statistics"] : create_group(f, "statistics")
        a = attributes(g)
        for k in collect(keys(a))
            delete_attribute(g, k)
        end
        for (k, v) in attrs
            a[String(k)] = v isa Symbol ? String(v) : v
        end
        for (k, v) in stats
            name = String(k)
            if haskey(g, name) && length(g[name]) != length(v)
                delete_object(g, name)
            end
            ds = haskey(g, name) ? g[name] : create_dataset(g, name, Float32, (length(v),))
            ds[:] = Vector{Float32}(v)
        end
    end
    return nothing
end

# ═══════════════════════════════════════════════════════════════════════════
# Reader (format 2 and format 1)
# ═══════════════════════════════════════════════════════════════════════════

_reader(fn, path::AbstractString) = h5open(fn, path, "r")

"""`format_version(f)` → 2 (this format) or 1 (FloodA5 ≤ 0.3.x)."""
format_version(f::HDF5.File) =
    haskey(f, "results") ? Int(read(attributes(f)["format_version"])) :
    haskey(f, "frames")  ? 1 : error("$(HDF5.filename(f)) is not a FloodA5 output file")

_v1_keys(f) = sort(collect(keys(f["frames"])), by = x -> parse(Int, x))

"""Number of output frames."""
n_frames(f::HDF5.File) = format_version(f) >= 2 ? length(f["results/t"]) : length(keys(f["frames"]))

"""Simulation time (s) of every frame."""
frame_times(f::HDF5.File) = format_version(f) >= 2 ? read(f["results/t"]) :
    Float64[read(f["frames"][k]["t"]) for k in _v1_keys(f)]

"""Index of the frame closest to simulation time `t` (s)."""
frame_at(f::HDF5.File, t::Real) = argmin(abs.(frame_times(f) .- t))

"""Names of the per-frame variables (`t` excluded)."""
function frame_vars(f::HDF5.File)
    if format_version(f) >= 2
        return sort([k for k in keys(f["results"]) if k != "t"])
    end
    ks = _v1_keys(f)
    isempty(ks) && return String[]
    return sort([k for k in keys(f["frames"][ks[end]]) if k != "t"])
end

has_var(f::HDF5.File, var::AbstractString) = var in frame_vars(f)

"""
    read_frame(f, var, k = n_frames(f)) → Vector{Float64}

Variable `var` at frame `k` (1-based; default the last frame), in the mesh
file's cell order (edge order for flux_Q). A format-1 frame without flux_Q
reads as zeros.
"""
function read_frame(f::HDF5.File, var::AbstractString, k::Integer = n_frames(f))
    nf = n_frames(f)
    1 <= k <= nf || throw(BoundsError("frame $k of $nf"))
    if format_version(f) >= 2
        return f["results"][var][:, k]
    end
    g = f["frames"][_v1_keys(f)[k]]
    haskey(g, var) && return read(g[var])
    var == "flux_Q" && return zeros(Float64, size(f["mesh/edge_cells"], 2))
    error("frame $k has no variable '$var'")
end

"""
    read_var(f, var) → Matrix{Float64}   (n_cells × n_frames)

All frames of `var` at once. `initial_<name>` (e.g. `initial_volume`) reads
the initial state's `<name>` (`read_initial`) as an n_cells × 1 matrix, and
a static per-cell variable of `/mesh` (`mesh_vars`, e.g. `manning_n`) reads
the same way.
"""
function read_var(f::HDF5.File, var::AbstractString)
    if startswith(var, "initial_") && !(format_version(f) >= 2 && haskey(f["results"], var))
        v = read_initial(f, var[9:end])
        v === nothing && error("$(HDF5.filename(f)) has no initial $(var[9:end]) (the run started dry)")
        return reshape(v, :, 1)
    end
    if format_version(f) >= 2 && !haskey(f["results"], var) && var in mesh_vars(f)
        return reshape(read_mesh_var(f, var), :, 1)        # a static per-cell variable
    end
    format_version(f) >= 2 && return read(f["results"][var])
    ks = _v1_keys(f)
    return reduce(hcat, (read(f["frames"][k][var]) for k in ks))
end

"""
    read_series(f, var, cells) → Matrix{Float64}   (n_frames × length(cells))

Time series of `var` at the given cells (1-based, file order).
"""
function read_series(f::HDF5.File, var::AbstractString, cells::AbstractVector{<:Integer})
    if format_version(f) >= 2
        ds = f["results"][var]
        return reduce(hcat, (vec(ds[c, :]) for c in cells))
    end
    return permutedims(read_var(f, var)[cells, :])
end
read_series(f::HDF5.File, var::AbstractString, cell::Integer) = vec(read_series(f, var, [cell]))

"""
    read_initial(f, var = "volume") → Vector{Float64} or nothing

The run's initial state (`/initial`, `--start-depth`): `volume` (m³) or
`water_depth` (m) per cell, file order; `nothing` if the run started dry.
`initial_info(f)` gives its attributes (source, raster, `vol_initial_m3`,
`vol_raster_m3`, `vol_outside_mesh_m3`, `vol_dropped_m3`, …; empty if none).
"""
function read_initial(f::HDF5.File, var::AbstractString = "volume")
    (haskey(f, "initial") && haskey(f["initial"], var)) || return nothing
    return read(f["initial"][var])
end
initial_info(f::HDF5.File) = haskey(f, "initial") ? attrs_dict(f["initial"]) : Dict{String,Any}()

# /mesh datasets that are not per-cell scalar variables
const _MESH_NOT_VARS = ("cell_ids", "polygon_offsets", "polygon_lon", "polygon_lat",
                        "neighbours", "edge_cells", "source")

"""
    mesh_vars(f) → Vector{String}

The static per-cell variables in `/mesh` (one value per cell, file order):
`elevations`, `cell_area`, `manning_n` (0.12.0), the mesh's own columns
(`friction`, `sgs_z_min`, …), `center_lons` / `center_lats`. Read one with
`read_mesh_var` (or `read_var`, as an n_cells × 1 matrix).
"""
function mesh_vars(f::HDF5.File)
    haskey(f, "mesh") || return String[]
    g = f["mesh"]; n = length(g["cell_ids"])
    out = String[]
    for k in keys(g)
        k in _MESH_NOT_VARS && continue
        o = g[k]
        o isa HDF5.Dataset || continue
        sz = size(o)
        (length(sz) == 1 && sz[1] == n && eltype(o) <: Real) && push!(out, k)
    end
    return sort(out)
end

"""
    read_mesh_var(f, var) → Vector{Float64}

A static per-cell variable of `/mesh` (`mesh_vars`), file order.
"""
function read_mesh_var(f::HDF5.File, var::AbstractString)
    var in mesh_vars(f) || error("$(HDF5.filename(f)) has no per-cell /mesh variable '$var'")
    return collect(Float64, read(f["mesh"][var]))
end

"""
    manning_n(f) → Vector{Float64} or nothing

The Manning's n each cell used (`/mesh/manning_n`, file order; since 0.12.0
— `nothing` for earlier files).
"""
manning_n(f::HDF5.File) = (haskey(f, "mesh") && haskey(f["mesh"], "manning_n")) ?
                          read_mesh_var(f, "manning_n") : nothing

"""`cell_table(f)` → (ids, lon, lat, elevation), file order."""
cell_table(f::HDF5.File) = (ids = read(f["mesh/cell_ids"]), lon = read(f["mesh/center_lons"]),
                            lat = read(f["mesh/center_lats"]), elevation = read(f["mesh/elevations"]))

"""
    mesh_info(f) → Dict

The attributes of `/mesh`: `id_scheme` (all files that record it) and,
since 0.8.1, the mesh file's other metadata — for DGGS meshes
`mesh_family`, `dggs_library`, `dggs_level`, `dggs_refinement_ratio`,
`dggs_equal_area` (0/1), `dggs_system`, `dggs_interior_valence`,
`target_dx_m`; for planar families `mesh_family` (docs/DATA_FORMATS.md §2).
"""
mesh_info(f::HDF5.File) = attrs_dict(f["mesh"])

"""`cell_area(f)` → plan area (m²) per cell (format 2)."""
cell_area(f::HDF5.File) = (_need_v2(f, "cell areas"); read(f["mesh/cell_area"]))

"""
    cell_polygons(f) → Vector{Matrix{Float64}}

Polygon of every cell as a 2 × n_vertices matrix (row 1 lon, row 2 lat),
vertices as stored in the mesh file (format 2).
"""
function cell_polygons(f::HDF5.File)
    _need_v2(f, "cell polygons")
    offs = read(f["mesh/polygon_offsets"])
    lon = read(f["mesh/polygon_lon"]); lat = read(f["mesh/polygon_lat"])
    return [permutedims(hcat(lon[offs[i]+1:offs[i+1]], lat[offs[i]+1:offs[i+1]]))
            for i in 1:length(offs)-1]
end

"""`cell_neighbours(f)` → max_nb × n_cells, 1-based, 0 = none (format 2)."""
function cell_neighbours(f::HDF5.File)
    _need_v2(f, "neighbour lists")
    return Int.(read(f["mesh/neighbours"])) .+ 1
end

_need_v2(f, what) = format_version(f) >= 2 ||
    error("$(HDF5.filename(f)) is a format-1 file (FloodA5 ≤ 0.3.x): it has no $what — re-run it")

"""
    run_info(f) → Dict

Everything the file records about its run: version, git, environment,
command line (`argv`), resolved `options`, `inputs`, the mesh `source`, and
the `summary` (empty if the run did not finish). Format 1 files give only
`format_version`.
"""
function run_info(f::HDF5.File)
    d = Dict{String,Any}("format_version" => format_version(f))
    d["format_version"] >= 2 || return d
    for (k, v) in attrs_dict(f) ; d[k] = v; end
    merge!(d, _run_dict(f["run"]))
    d["mesh_source"] = haskey(f["mesh"], "source") ? attrs_dict(f["mesh/source"]) : Dict{String,Any}()
    d["summary"] = haskey(f, "summary") ? attrs_dict(f["summary"]) : Dict{String,Any}()
    haskey(f, "statistics") && (d["statistics"] = attrs_dict(f["statistics"]))
    haskey(f, "initial") && (d["initial"] = attrs_dict(f["initial"]))
    haskey(f["run"], "restart") && (d["restart"] = restart_info(f))
    return d
end

attrs_dict(obj) = Dict{String,Any}(k => read(attributes(obj)[k]) for k in keys(attributes(obj)))

"""
    read_statistics(f) → (stats, attrs) or nothing

The statistics the model gathered during the run (`/statistics`, since
0.8.13; `write_statistics!`): `stats` maps each statistic to its values
(Float32, file order), `attrs` says how they were gathered. `nothing` for
files without them (earlier versions, runs without output frames yet).
"""
function read_statistics(f::HDF5.File)
    haskey(f, "statistics") || return nothing
    g = f["statistics"]
    stats = Dict{String,Vector{Float32}}(k => Vector{Float32}(read(g[k])) for k in keys(g))
    return (stats, attrs_dict(g))
end

# ── The simulation's calendar start (--start-time; GlobeViewer plan B2) ─────

const _START_TIME_RE = r"^\s*(\d{4})-(\d{2})-(\d{2})(?:[T ](\d{2}):(\d{2})(?::(\d{2})(?:[.,](\d{1,9}))?)?\s*(Z|z|UTC|[+-]\d{2}(?::?\d{2})?)?)?\s*$"

"""
    parse_start_time(s) → DateTime (UTC)

The date and time of a `--start-time` argument (ISO 8601), in UTC: a date
and time with its zone — `Z` (or `UTC`) or an offset (`+01:00`, `+0100`,
`-05`) — or a date alone (midnight UTC). Seconds and their fraction are
optional (to the millisecond). A time without a zone is refused
(`ArgumentError`): model data is always UTC, and a local time would be
ambiguous. `2005-01-07T01:00+01:00` is `2005-01-07T00:00:00Z`.
"""
function parse_start_time(s::AbstractString)
    m = match(_START_TIME_RE, s)
    bad(why) = throw(ArgumentError("--start-time: $why (got \"$s\"; e.g. 2005-01-07T00:00Z or 2005-01-07T01:00+01:00)"))
    m === nothing && bad("not an ISO 8601 date and time")
    y, mo, d = parse(Int, m[1]), parse(Int, m[2]), parse(Int, m[3])
    hh = m[4] === nothing ? 0 : parse(Int, m[4])
    mi = m[5] === nothing ? 0 : parse(Int, m[5])
    ss = m[6] === nothing ? 0 : parse(Int, m[6])
    ms = m[7] === nothing ? 0 : round(Int, parse(Float64, "0." * m[7]) * 1000)
    m[4] !== nothing && m[8] === nothing && bad("give the time zone: Z for UTC, or an offset such as +01:00")
    (1 <= mo <= 12 && 1 <= d <= Dates.daysinmonth(y, mo) && hh <= 23 && mi <= 59 && ss <= 59) ||
        bad("no such date or time")
    off = 0
    z = m[8]
    if z !== nothing && !(uppercase(z) in ("Z", "UTC"))
        digits = replace(z[2:end], ":" => "")
        oh = parse(Int, digits[1:2]); om = length(digits) >= 4 ? parse(Int, digits[3:4]) : 0
        (oh <= 14 && om <= 59) || bad("no such offset from UTC")
        off = (z[1] == '-' ? -1 : 1) * (60oh + om)
    end
    # (ms = 1000 from a fraction rounded up: DateTime carries it into the next second)
    return DateTime(y, mo, d, hh, mi, ss) + Millisecond(ms) - Minute(off)
end
parse_start_time(t::DateTime) = t

"The stored form of a start time: `yyyy-mm-ddTHH:MM:SS[.sss]Z` (UTC)."
function format_start_time(t::DateTime)
    ms = Dates.millisecond(t)
    return Dates.format(t, "yyyy-mm-ddTHH:MM:SS") * (ms == 0 ? "" : "." * lpad(ms, 3, '0')) * "Z"
end

"""
    start_time(f) → DateTime or nothing
    start_time(info::AbstractDict) → DateTime or nothing

The simulation's start date and time (UTC; `--start-time`): the `/run`
attribute `start_time`, as a `DateTime` in UTC; `nothing` when the run was
given none (and for files from before the flag). `info` is a `run_info` /
`run_record` dictionary. Simulation time t (s) is then at
`start_time + Millisecond(round(Int, 1000t))`.
"""
function start_time(info::AbstractDict)
    v = get(info, "start_time", nothing)
    return v isa AbstractString && !isempty(v) ? parse_start_time(v) : nothing
end
function start_time(f::HDF5.File)
    (haskey(f, "run") && haskey(attributes(f["run"]), "start_time")) || return nothing
    v = read(attributes(f["run"])["start_time"])
    return v isa AbstractString && !isempty(v) ? parse_start_time(v) : nothing
end

"""
    run_record(f) → Dict
    run_record(info; mesh = Dict(), n_cells = nothing, cell_area = nothing, times = nothing) → Dict

A run's description for display (the globe viewers' *Run* tab, plot
captions): `run_info` without the long texts (`project`, `manifest`,
`git_diff`; `git_diff_lines` counts the diff), with `mesh` (`mesh_info`
plus `n_cells` and the cell-area range) and `frames` (`n`, `t_first`,
`t_last`). Plain data only: non-finite numbers become strings and symbols
strings, so it can be written as JSON. The second form builds it for a run
in progress from the same parts (FloodModel.jl, `--vis cesium|giro3d`).
"""
function run_record(info::AbstractDict; mesh::AbstractDict = Dict{String,Any}(), n_cells = nothing,
                    cell_area = nothing, times = nothing)
    r = Dict{String,Any}()
    for (k, v) in info
        k = String(k)
        k in ("project", "manifest", "git_diff") && continue
        r[k] = v
    end
    gd = get(info, "git_diff", "")
    gd isa AbstractString && !isempty(gd) && (r["git_diff_lines"] = count(==('\n'), gd))
    m = Dict{String,Any}(String(k) => v for (k, v) in mesh)
    n_cells === nothing || (m["n_cells"] = n_cells)
    if cell_area !== nothing
        a = filter(isfinite, collect(Float64, cell_area))
        if !isempty(a)
            m["cell_area_min_m2"] = minimum(a); m["cell_area_max_m2"] = maximum(a)
            m["cell_area_mean_m2"] = sum(a) / length(a)
        end
    end
    r["mesh"] = m
    if times !== nothing
        r["frames"] = Dict{String,Any}("n" => length(times),
                                       "t_first" => isempty(times) ? nothing : Float64(first(times)),
                                       "t_last" => isempty(times) ? nothing : Float64(last(times)))
    end
    return _plain(r)
end

function run_record(f::HDF5.File)
    v2 = format_version(f) >= 2
    mesh = haskey(f, "mesh") ? mesh_info(f) : Dict{String,Any}()
    n = haskey(f, "mesh/cell_ids") ? length(f["mesh/cell_ids"]) : nothing
    area = v2 && haskey(f, "mesh/cell_area") ? cell_area(f) : nothing
    return run_record(run_info(f); mesh, n_cells = n, cell_area = area, times = frame_times(f))
end

# JSON-safe plain data: Inf/NaN → "Inf"/"NaN", Symbol → String, containers recursively
_plain(x::AbstractFloat) = isfinite(x) ? x : string(x)
_plain(x::Symbol) = String(x)
_plain(x::AbstractString) = String(x)
_plain(x::AbstractDict) = Dict{String,Any}(string(k) => _plain(v) for (k, v) in x)
_plain(x::Union{AbstractVector,Tuple}) = Any[_plain(v) for v in x]
_plain(x) = x

const _VARIABLES_TOML = joinpath(@__DIR__, "variables.toml")
const _VARIABLE_DOCS = Ref{Any}(nothing)

"""
    variable_docs() → Dict

The descriptions of the output's variables and of what the viewers derive
from them (`io/variables.toml`): per variable `label`, `unit`, `definition`
and optionally `notes`, `viewer`, `references`; `topics` holds general notes
(colour range, vertical offset, …). One source for the globe viewers'
*About* tab (`/api/about`), the static plots' captions and the notebooks.
"""
function variable_docs()
    d = _VARIABLE_DOCS[]
    d === nothing || return d
    return (_VARIABLE_DOCS[] = TOML.parsefile(_VARIABLES_TOML))
end

for fn in (:format_version, :n_frames, :frame_times, :frame_at, :frame_vars, :has_var,
           :read_frame, :read_var, :read_series, :cell_table, :cell_area, :cell_polygons,
           :cell_neighbours, :run_info, :mesh_info, :run_record, :read_statistics,
           :read_initial, :initial_info, :mesh_vars, :read_mesh_var, :manning_n, :restart_info,
           :start_time)
    @eval $fn(path::AbstractString, args...) = _reader(f -> $fn(f, args...), path)
end

# ═══════════════════════════════════════════════════════════════════════════
# Reproduction
# ═══════════════════════════════════════════════════════════════════════════

"""
    extract_mesh(f, dir) → path

Write the run's mesh file into `dir` (with its .prj) and return its path.
For a `geometry`-only file, return the original mesh path after checking
that it still has the recorded checksum.
"""
function extract_mesh(f::HDF5.File, dir::AbstractString)
    _need_v2(f, "embedded mesh")
    haskey(f["mesh"], "source") || error("$(HDF5.filename(f)) records no mesh source")
    s = f["mesh/source"]; a = attrs_dict(s)
    if haskey(s, "parquet")
        mkpath(dir)
        p = joinpath(dir, "mesh.parquet")
        write(p, read(s["parquet"]))
        haskey(s, "prj") && write(joinpath(dir, "mesh.prj"), read(s["prj"]))
        sha256_file(p) == a["sha256"] || error("embedded mesh fails its checksum")
        return p
    end
    p = a["original_path"]
    isempty(a["sha256"]) &&
        error("the mesh was not embedded (--embed-mesh geometry) and was never saved to a file")
    isfile(p) || error("the mesh was not embedded (--embed-mesh geometry) and $p no longer exists")
    sha256_file(p) == a["sha256"] ||
        error("the mesh was not embedded (--embed-mesh geometry) and $p has changed since the run")
    return p
end
extract_mesh(path::AbstractString, dir::AbstractString) = _reader(f -> extract_mesh(f, dir), path)

# CLI flags (FloodModel.jl main) that rerun_argv must know about.
const _BOOL_FLAGS = Set(["--closed-boundaries", "--dem-strict", "--limiter-stats", "--mesh-only",
                         "--keep-nodata", "--no-prep", "--prep-rebuild", "--open"])
# Mesh-generation and output flags: dropped (the rerun loads the embedded mesh).
# The checkpoint flags too: a rerun writes no checkpoints (give them again to).
const _DROP_FLAGS = Set(["--meshgen", "--meshres", "--meshgen-cartesian", "--dx",
                         "--meshgen-dggs", "--dggs",
                         "--cartesian-lat-ref", "--keep-nodata", "--meshout", "--meshload", "--dem",
                         "--dem-method", "--dem-samples", "--dem-seed", "--dem-strict",
                         "--sgs-bins", "--sgs-samples", "--sgs-connectivity", "--sgs-sampling", "--dem-perturb", "--mesh-only", "--output",
                         "--vis-port", "--open", "--embed-mesh",
                         "--checkpoint-every", "--checkpoint-at", "--checkpoint-path",
                         # the prepared mesh (stage C): a rerun prepares its mesh afresh
                         "--prep", "--no-prep", "--prep-rebuild", "--prep-file"])
const _VIS_MODES = Set(["cesium", "giro3d", "makie"])
# Flags whose value is FILE[:NAME] (0.11.2): the input file is FILE
const _FILE_SPEC_FLAGS = Set(["--rainfall-series", "--rainfall-grid"])

"""
    split_file_spec(s) → (path, name_or_nothing)

Split a `FILE[:NAME]` argument (`--rainfall-series`, `--rainfall-grid`) at its
last colon, if what follows is a name (non-empty, no path separator) and what
precedes is more than a drive letter: `D:/rain.bdy` is a path,
`D:/rain.bdy:S1` the series `S1` of it. Syntax only (the same answer whether
or not the file exists, so that `--rerun` reads an argument as the run did).
"""
function split_file_spec(s::AbstractString)
    k = findlast(==(':'), s)
    k === nothing && return (String(s), nothing)
    name = s[nextind(s, k):end]; path = s[1:prevind(s, k)]
    (isempty(name) || occursin('/', name) || occursin('\\', name) || length(path) <= 1) &&
        return (String(s), nothing)
    return (String(path), String(name))
end

# Split argv into (flag, values) items; `--vis` takes an optional mode.
function _argv_items(argv::Vector{String})
    items = Tuple{String,Vector{String}}[]
    i = 1
    while i <= length(argv)
        a = argv[i]
        if a == "--vis"
            nxt = get(argv, i + 1, "")
            if nxt in _VIS_MODES
                push!(items, (a, [nxt])); i += 2
            else
                push!(items, (a, String[])); i += 1
            end
        elseif a in _BOOL_FLAGS || !startswith(a, "--")
            push!(items, (a, String[])); i += 1
        else
            push!(items, (a, i < length(argv) ? [argv[i+1]] : String[])); i += 2
        end
    end
    return items
end

# The stored command line without the flags in `drop` (and --vis) or given
# again in `over`, its input files' argument values replaced through `remap`
function _argv_remapped(argv::Vector{String}, remap::AbstractDict, over, drop)
    out = String[]
    for (flag, vals) in _argv_items(argv)
        (flag in drop || flag == "--vis" || flag in over) && continue
        if flag == "--inflow-point" && !isempty(vals)
            parts = split(vals[1], ","; limit = 4)
            length(parts) >= 3 && (parts[3] = get(remap, strip(parts[3]), parts[3]))
            vals = [join(parts, ",")]
        elseif flag == "--source-area" && !isempty(vals) && occursin('=', vals[1])
            lab, v = split(vals[1], "="; limit = 2)     # LABEL=FILE: the file remapped
            vals = [string(lab, "=", get(remap, strip(v), v))]
        elseif flag in _FILE_SPEC_FLAGS && !isempty(vals)
            p, name = split_file_spec(vals[1])
            p = get(remap, p, p)
            vals = [name === nothing ? p : string(p, ":", name)]
        elseif !isempty(vals)
            vals = [get(remap, vals[1], vals[1])]
        end
        push!(out, flag); append!(out, vals)
    end
    return out
end

# Defaults change between versions (0.5.0: --flow-model sgs → standard):
# pin the recorded flow model and scheme when the command line left them
# to the default, so that the rerun is the recorded run; the same for
# the rain's interpolation in time (0.11.2, resolved from the file's unit).
function _argv_pin_defaults!(out::Vector{String}, info::AbstractDict, given, over)
    opts = get(info, "options", Dict{String,Any}())
    for (flag, val) in (("--flow-model", get(info, "flow_model", get(opts, "flow_model", nothing))),
                        ("--scheme", get(opts, "scheme", nothing)),
                        ("--rainfall-interp", get(opts, "rainfall_interp", nothing)))
        (val === nothing || isempty(string(val)) || flag in given || flag in over) && continue
        append!(out, [flag, string(val)])
    end
    # Numerics whose default changed: the recorded value, or (a file from before
    # the option) the behaviour every run had then — --dt-floor (0.25.0: none),
    # --dt-source (0.28.0: on), --source-order (0.29.0: mid; before 0.9.0, pre).
    for (flag, key, before) in (("--dt-floor", "dt_floor", "legacy"), ("--dt-source", "dt_source", "off"),
                                ("--source-order", "source_order", "pre"))
        (flag in given || flag in over) && continue
        val = get(opts, key, nothing)
        append!(out, [flag, val === nothing || isempty(string(val)) ? before : string(val)])
    end
    return out
end

"""
    rerun_argv(h5path; output, workdir, overrides = String[]) → Vector{String}

Command line that reproduces the run recorded in `h5path`: its stored
arguments with the mesh replaced by the embedded mesh (`--meshload`), every
input file replaced by its embedded copy (extracted into `workdir`), no
viewer, and `--output output`. `overrides` (further CLI arguments) are
appended and replace the stored value of any flag they repeat.
"""
function rerun_argv(h5path::AbstractString; output::AbstractString,
                    workdir::AbstractString = mktempdir(), overrides::Vector{String} = String[])
    h5open(h5path, "r") do f
        _need_v2(f, "run record")
        info = run_info(f)
        argv = info["argv"]
        isempty(argv) && error("$h5path was not written by a command-line run: no argv to rerun")
        mesh = extract_mesh(f, joinpath(workdir, "mesh"))
        # Input files: original argv value → path to use now
        remap = Dict{String,String}()
        extra = String[]
        gi = f["run/inputs"]
        for k in sort(collect(keys(gi)))
            g = gi[k]; a = attrs_dict(g)
            new = if a["embedded"]
                d = joinpath(workdir, "inputs", k); mkpath(d)
                p = joinpath(d, basename(a["original_path"]))
                write(p, haskey(g, "bytes") ? read(g["bytes"]) : UInt8[])
                p
            else
                p = a["original_path"]
                isfile(p) || error("input $(a["role"]) was not embedded and $p no longer exists")
                sha256_file(p) == a["sha256"] ||
                    @warn "input $(a["role"]) was not embedded and $p has changed since the run"
                p
            end
            if isempty(a["argv_value"])      # used implicitly (e.g. the .bdy next to a .bci)
                a["flag"] == "--inflow-bdy" && append!(extra, ["--inflow-bdy", new])
            else
                remap[a["argv_value"]] = new
            end
        end
        over = Set(first.(_argv_items(overrides)))
        out = _argv_remapped(argv, remap, over, _DROP_FLAGS)
        given = Set(first.(_argv_items(argv)))
        opts = get(info, "options", Dict{String,Any}())
        _argv_pin_defaults!(out, info, given, over)
        # 0.12.0 changed the friction defaults (harmonic sampling, harmonic face
        # n): a file from before records neither — pin the rules it ran with.
        if !haskey(opts, "friction_face")
            "--friction-face" in given || "--friction-face" in over ||
                append!(out, ["--friction-face", "legacy"])
            "--friction" in given && !("--friction-sampling" in given || "--friction-sampling" in over) &&
                append!(out, ["--friction-sampling", "centroid"])
        end
        append!(out, extra)
        append!(out, ["--meshload", mesh])
        "--output" in over || append!(out, ["--output", output])
        append!(out, overrides)
        return out
    end
end

# Checkpoint files (format "FloodA5 checkpoint"; DATA_FORMATS §2b)
include(joinpath(@__DIR__, "FloodA5Checkpoint.jl"))
# The resolved inputs (/inputs; DATA_FORMATS §2)
include(joinpath(@__DIR__, "FloodA5Inputs.jl"))

end # module
