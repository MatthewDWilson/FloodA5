# io/FloodA5Checkpoint.jl
# -----------------------
# Checkpoint files (format "FloodA5 checkpoint", version 1): the state a run
# carries from one step to the next, written so that a restart continues the
# run bit for bit (projectinstructions/FloodA5_Checkpoint_Design_2026-12.md §2;
# docs/DATA_FORMATS.md §2b). Included by io/FloodA5Output.jl, inside the
# module: FO stays free of FlowState — FloodModel.jl passes the snapshot
# (`_snapshot_state`, a NamedTuple of plain arrays and scalars).
#
#   write_checkpoint(path, snap; …) → (path, state_id, renamed, bytes)
#   read_checkpoint(path)           → snap (the snapshot's own field names)
#   checkpoint_info(path)           → Dict (attributes, /run, /mesh_ref, …)
#   restart_argv(info; overrides)   → the command line of a run continued from it
#   checkpoint_ghost_bc(path)       → the boundary conditions it was written with
#
# Every array is a dataset with its CRC32c (of its stored bytes) in an
# attribute; an all-zero array is not written (attribute zero = 1, the
# dataset keeps its type and length). `state_id` = SHA-256 over the datasets'
# names, types, lengths and CRCs, t, step, vol_applied and vol_removed: it
# identifies the state, not the file's bytes. `complete = 1` is set last; the
# file is written to `path * ".partial"` and renamed over `path`.

using CRC32c

const CKPT_FORMAT_NAME    = "FloodA5 checkpoint"
const CKPT_FORMAT_VERSION = 1
const CKPT_KINDS = ("interval", "at", "end", "stop")
# why a "stop" checkpoint was written (the divergence guard, audit WP B), and
# the reasons whose state a run can continue from: one between two steps, all
# of it finite
const CKPT_STOP_REASONS = ("nonfinite", "dt_min", "swe_substeps")
const CKPT_STOP_RESTARTABLE = ("dt_min",)

"A checkpoint the reader refuses (incomplete, another format version, damaged)."
struct CheckpointError <: Exception
    msg :: String
end
Base.showerror(io::IO, e::CheckpointError) = print(io, "CheckpointError: ", e.msg)

# ── CRC32c and identities ──────────────────────────────────────────────────

"""
    crc32c_array(v, crc = 0) → UInt32

CRC32c of the bytes of a dense array of plain values (as stored: native,
little-endian), continuing from `crc`. Strings: `crc32c_string`.
"""
function crc32c_array(v::Union{Array,SubArray}, crc::UInt32 = 0x00000000)
    isbitstype(eltype(v)) || throw(ArgumentError("crc32c_array: $(eltype(v)) is not a plain type"))
    v isa Array || Base.iscontiguous(v) || (v = collect(v))
    nb = length(v) * sizeof(eltype(v))
    nb == 0 && return crc
    return GC.@preserve v CRC32c.crc32c(unsafe_wrap(Array, Ptr{UInt8}(pointer(v)), nb), crc)
end
crc32c_array(v::BitVector, crc::UInt32 = 0x00000000) = crc32c_array(Vector{UInt8}(v), crc)
crc32c_array(x::Real, crc::UInt32 = 0x00000000) = crc32c_array([x], crc)
crc32c_string(s::AbstractString, crc::UInt32 = 0x00000000) = CRC32c.crc32c(String(s), crc)
crc_hex(c::UInt32) = string(c; base = 16, pad = 8)

# ── writer ─────────────────────────────────────────────────────────────────

# The arrays held in the solver's precision (Float32 when the run is Float32
# and every value is exactly a Float32 — always after a step; the host's
# Float64 values before the first step usually are not, and stay Float64)
const _CKPT_SOLVER_T = (:water_depth, :qvec_u, :qvec_v, :flux, :flux_Q, :face_A, :ghost_flux_prev,
                        :wet_cx, :wet_cy, :face_Astar)
# the state's datasets, in the snapshot's field order (per flow model, the
# ones the snapshot has)
const _CKPT_STATE = (:volume, :water_depth, :qvec_u, :qvec_v, :ghost_flux_prev, :ghost_is_Q,
                     :flux, :flux_Q, :face_A, :wet_cx, :wet_cy, :face_Astar, :clamp_vol)
const _CKPT_MODEL = Dict(:standard => (:flux,), :sgs => (:flux_Q, :face_A, :wet_cx, :wet_cy, :face_Astar),
                         :swe => (:clamp_vol,))
# datasets a snapshot of its flow model may lack (0.22.0: SGS's wet centroids, in
# an --sgs-momentum advection run only); written and read when present
# and 0.23.0's face_Astar, in a run with --sgs-mom-dt area only
const _CKPT_OPTIONAL = (:wet_cx, :wet_cy, :face_Astar)
const _CKPT_PER_MODEL = (:flux, :flux_Q, :face_A, :wet_cx, :wet_cy, :face_Astar, :clamp_vol)
const _CKPT_STATS_F32 = (:md, :tmax, :tfirst, :mv, :mdv, :mar, :mhr, :mhd)
# the flood durations: a Float64 sum (Float32 in checkpoints up to 0.26.0,
# read as they are — a Float32 is exact in Float64)
const _CKPT_STATS_F64 = (:dur,)
# the /inputs/applied ledger's scalars (FloodModel.jl `_ledger_raw`), attributes of /output/inputs
const _CKPT_LEDGER_SCALARS = (:rain, :other, :cum_rain, :cum_other, :t_last, :removed_last, :domain_last,
                              :clamp_last, :input_last)

_exact_f32(v::AbstractVector{<:Real}) = all(x -> isequal(Float64(Float32(x)), Float64(x)), v)

function _ckpt_store_type(name::Symbol, v::AbstractVector, precision)
    eltype(v) === Bool && return UInt8
    name in _CKPT_SOLVER_T && precision === Float32 && _exact_f32(v) && return Float32
    return eltype(v) <: AbstractFloat ? Float64 : eltype(v)
end

# one dataset: the values (or nothing for an all-zero array) and its CRC
function _ckpt_dataset!(g, entries, prefix::String, name::Symbol, v::AbstractVector, ::Type{T}) where {T}
    x = T === UInt8 && eltype(v) === Bool ? Vector{UInt8}(v) : Vector{T}(v)
    crc = crc32c_array(x)
    allzero = all(y -> y === zero_bits(T), x)
    if allzero                                             # not written: the type and length stay
        d = create_dataset(g, String(name), datatype(T), dataspace((length(x),)))
        attributes(d)["zero"] = 1
    else
        g[String(name)] = x
        d = g[String(name)]
    end
    attributes(d)["crc32c"] = crc
    push!(entries, (prefix * String(name), string(T), length(x), crc))
    return d
end
zero_bits(::Type{T}) where {T} = zero(T)               # +0.0 only: −0.0 === 0.0 is false

# state_id: SHA-256 over the datasets (sorted by path), t, step and the
# carried sums
function _state_id(entries, t::Float64, step::Integer, vol_applied::Float64, vol_removed::Float64)
    ctx = SHA.SHA256_CTX()
    for (p, T, n, crc) in sort(entries; by = first)
        SHA.update!(ctx, codeunits("$p $T $n $(crc_hex(crc))\n"))
    end
    for (k, x) in (("t", t), ("vol_applied", vol_applied), ("vol_removed", vol_removed))
        SHA.update!(ctx, codeunits("$k $(string(reinterpret(UInt64, x); base = 16, pad = 16))\n"))
    end
    SHA.update!(ctx, codeunits("step $(Int(step))\n"))
    return bytes2hex(SHA.digest!(ctx))
end

_attr_value(v) = v isa Union{Symbol,AbstractString} ? String(v) : v isa Bool ? Int(v) : v

function _set_attrs!(obj, d)
    for (k, v) in d
        v === nothing && continue
        attributes(obj)[String(k)] = _attr_value(v)
    end
end

"""
    input_records(inputs) → Vector{NamedTuple}

`inputs` (`(role, flag, argv_value, path)`, as `create_output` takes) with
each file's `size` and `sha256` worked out now — so that a run writing many
checkpoints hashes its input files once (`write_checkpoint(…; inputs)`).
"""
input_records(inputs) =
    [hasproperty(i, :sha256) && hasproperty(i, :size) ? i :       # (hashed already; other fields kept)
     merge(i, (size = isfile(i.path) ? filesize(i.path) : -1,
               sha256 = isfile(i.path) ? sha256_file(i.path) : "")) for i in inputs]

"""
    write_checkpoint(path, snap; kind = :interval, sequence = 1, t_requested = NaN,
                     run = Dict(), inputs = [], mesh_ref = Dict(), output_path = "",
                     accounting = Dict(), sources = Dict(), flooda5_version = "unknown",
                     run_uuid = "", parent_state_id = "", levels = "", ghost_bc = UInt8[])
        → (path, state_id, renamed, bytes)

Write the snapshot `snap` (FloodModel.jl `_snapshot_state`: `t`, `step`,
`vol_applied`, `vol_initial`, `flow_model`, `precision`, `vol_removed`, the
cell and edge arrays in simulation order, `output`) as a checkpoint file
(format "FloodA5 checkpoint" 1; docs/DATA_FORMATS.md §2b).

- `kind`: `:interval` (every N of wall-clock time; one file, overwritten),
  `:at` (at a requested simulation time `t_requested`; a file each),
  `:end` (after the last step, before the end-of-run frame) or `:stop` (the
  state the divergence guard stopped the run at; `stop` says why).
- `stop`: for `:stop`, the root attributes `stop_reason` (one of
  `CKPT_STOP_REASONS`; required), `stop_message`, `stop_cell`, … — a
  `nonfinite` state is kept as it is (NaN and Inf are stored), for
  inspection; only the reasons of `CKPT_STOP_RESTARTABLE` can be restarted.
- `sequence`: the write's number (for `:interval`, counts the overwrites).
- `run`, `inputs`: the run record as `create_output` takes them (inputs are
  referenced, not embedded; pass `input_records(inputs)` to hash them once).
- `mesh_ref`: the mesh's identity (FloodModel.jl `_ckpt_mesh_ref`: kind,
  path, sha256, n_cells, n_edges, n_ghost, cell_order, perm_crc,
  geometry_id, …), attributes of `/mesh_ref`.
- `output_path`: the run's output file (the parent of a restarted output).
- `accounting`: more `/accounting` attributes (`vol_added` at t, …);
  `sources`: information only, per source label its cumulative volume at t.
- `ghost_bc`: the ghost edges' boundary conditions (FloodModel.jl `BCType`
  codes, simulation order), `/boundaries/ghost_bc` — not part of the state
  (`state_id`): a restart that changes the boundaries (a branch) resets the
  momentum of the ghost edges whose condition changed
  (`checkpoint_ghost_bc`).

Atomic: the file is written to `path * ".partial"` (an old one is removed
first), `complete = 1` is set last, and then it is renamed over `path`
(`Base.Filesystem.rename`: `MoveFileExW(REPLACE_EXISTING)` on Windows, never
delete-then-move). If the rename fails (Windows: `path` open in a viewer),
the previous checkpoint is kept, the new one stays in `.partial`, a warning
is logged and `renamed = false` — the run carries on. An error while
writing propagates (the previous checkpoint is untouched).
"""
function write_checkpoint(path::AbstractString, snap::NamedTuple;
                          kind = :interval, sequence::Integer = 1, t_requested::Real = NaN,
                          run::AbstractDict = Dict{String,Any}(), inputs = NamedTuple[],
                          mesh_ref = Dict{String,Any}(), output_path::AbstractString = "",
                          accounting = Dict{String,Any}(), sources = Dict{String,Any}(),
                          flooda5_version::AbstractString = "unknown", run_uuid::AbstractString = "",
                          parent_state_id::AbstractString = "", levels::AbstractString = "",
                          ghost_bc::AbstractVector{<:Integer} = UInt8[],
                          stop::AbstractDict = Dict{String,Any}(),
                          rename = Base.Filesystem.rename, _hook = nothing)
    kind = String(kind)
    kind in CKPT_KINDS || throw(ArgumentError("checkpoint kind \"$kind\": one of $(join(CKPT_KINDS, ", "))"))
    if kind == "stop"
        string(get(stop, "stop_reason", "")) in CKPT_STOP_REASONS ||
            throw(ArgumentError("a stop checkpoint needs stop[\"stop_reason\"]: one of " *
                                join(CKPT_STOP_REASONS, ", ")))
        all(k -> startswith(String(k), "stop_"), keys(stop)) ||
            throw(ArgumentError("a stop checkpoint's attributes are named stop_…"))
    else
        isempty(stop) || throw(ArgumentError("stop attributes belong to a checkpoint of kind \"stop\""))
    end
    fm = snap.flow_model
    haskey(_CKPT_MODEL, fm) || throw(ArgumentError("unknown flow model :$fm"))
    prec = snap.precision
    prec in (Float64, Float32) || throw(ArgumentError("checkpoint precision $prec"))
    path = String(path)
    tmp = path * ".partial"
    isfile(tmp) && rm(tmp)
    entries = Tuple{String,String,Int,UInt32}[]
    state_id = ""
    h5open(tmp, "w") do f
        a = attributes(f)
        a["format"] = CKPT_FORMAT_NAME
        a["format_version"] = CKPT_FORMAT_VERSION
        a["complete"] = 0                               # set to 1 last
        a["flooda5_version"] = String(flooda5_version)
        a["created_utc"] = _nowutc()
        a["kind"] = kind
        a["sequence"] = Int(sequence)
        a["t"] = Float64(snap.t)
        a["step"] = Int(snap.step)
        kind == "at" && (a["t_requested"] = Float64(t_requested))
        _set_attrs!(f, stop)                            # (kind "stop": stop_reason, …)
        a["run_uuid"] = String(run_uuid)
        isempty(parent_state_id) || (a["parent_state_id"] = String(parent_state_id))
        # /run: inputs referenced (sha256), never embedded
        _write_run!(f, run, inputs, 0)
        gm = create_group(f, "mesh_ref")
        _set_attrs!(gm, mesh_ref)
        # /state, simulation order
        gs = create_group(f, "state")
        _set_attrs!(gs, Dict("flow_model" => String(fm), "precision" => string(prec),
                             "vol_removed" => Float64(snap.vol_removed)))
        isempty(levels) || (attributes(gs)["levels"] = String(levels))
        for name in _CKPT_STATE
            name in _CKPT_PER_MODEL && !(name in _CKPT_MODEL[fm]) && continue
            name in _CKPT_OPTIONAL && !hasproperty(snap, name) && continue
            v = getfield(snap, name)
            _ckpt_dataset!(gs, entries, "state/", name, v, _ckpt_store_type(name, v, prec))
        end
        _hook === nothing || _hook(:state)
        # /accounting
        ga = create_group(f, "accounting")
        acc = Dict{String,Any}("vol_applied" => Float64(snap.vol_applied),
                               "vol_removed" => Float64(snap.vol_removed),
                               "vol_domain" => sum(snap.volume),
                               "initial_volume" => Float64(snap.vol_initial))
        fm === :swe && (acc["clamp_total"] = sum(snap.clamp_vol))
        for (k, v) in accounting; acc[String(k)] = v; end
        _set_attrs!(ga, acc)
        # /output: the output's position and the raw statistics (file order)
        o = snap.output
        if o !== nothing
            go = create_group(f, "output")
            _set_attrs!(go, Dict("parent_output" => String(output_path),
                                 "output_interval" => Float64(o.output_interval),
                                 "frame_count" => Int(o.frame_count), "last_write_t" => Float64(o.last_write_t),
                                 "edge_series" => Bool(o.edge_series),
                                 "stats_interval" => Float64(o.stats_interval),
                                 "flood_depth" => Float64(o.flood_depth),
                                 "last_stats_t" => Float64(o.last_stats_t), "stats" => o.stats !== nothing))
            st = o.stats
            if st !== nothing
                gst = create_group(go, "stats")
                _set_attrs!(gst, Dict("n" => Int(st.n), "hazards" => Bool(st.hazards),
                                      "flood_depth" => Float64(st.flood_depth), "nf" => Int(st.nf),
                                      "t1" => Float64(st.t1), "t2" => Float64(st.t2),
                                      "have_v" => Bool(st.have_v)))
                _ckpt_dataset!(gst, entries, "output/stats/", :pending, st.pending, UInt8)
                for name in _CKPT_STATS_F32
                    _ckpt_dataset!(gst, entries, "output/stats/", name, getfield(st, name), Float32)
                end
                for name in _CKPT_STATS_F64
                    _ckpt_dataset!(gst, entries, "output/stats/", name, getfield(st, name), Float64)
                end
            end
            # the ledger of the output's /inputs/applied (FloodModel.jl `_ledger_raw`)
            li = get(o, :inputs, nothing)
            if li !== nothing
                gl = create_group(go, "inputs")
                _set_attrs!(gl, Dict(String(k) => Float64(getfield(li, k)) for k in _CKPT_LEDGER_SCALARS))
                attributes(gl)["n_sources"] = length(li.sources)
                isempty(li.keys) || (gl["keys"] = Vector{String}(li.keys))
                _ckpt_dataset!(gl, entries, "output/inputs/", :sources, li.sources, Float64)
                _ckpt_dataset!(gl, entries, "output/inputs/", :cum_sources, li.cum_sources, Float64)
            end
        end
        # /sources: information only
        gq = create_group(f, "sources")
        _set_attrs!(gq, sources)
        # /boundaries: the ghost edges' boundary conditions (set-up, not state:
        # outside state_id) — a branch zeroes the momentum where they change
        if !isempty(ghost_bc)
            gb = create_group(f, "boundaries")
            x = Vector{UInt8}(ghost_bc)
            gb["ghost_bc"] = x
            attributes(gb["ghost_bc"])["crc32c"] = crc32c_array(x)
            attributes(gb)["codes"] = GHOST_BC_CODES
        end
        _hook === nothing || _hook(:written)
        state_id = _state_id(entries, Float64(snap.t), snap.step, Float64(snap.vol_applied),
                             Float64(snap.vol_removed))
        a["state_id"] = state_id
        delete_attribute(f, "complete")
        a["complete"] = 1
    end
    bytes = filesize(tmp)
    _hook === nothing || _hook(:closed)
    renamed = try
        rename(tmp, path)
        true
    catch e
        @warn "Checkpoint: cannot replace $path (open in another program?); the previous " *
              "checkpoint is kept, this one is in $tmp" exception = e
        false
    end
    return (path = renamed ? path : tmp, state_id = state_id, renamed = renamed, bytes = bytes)
end

# ── reader ─────────────────────────────────────────────────────────────────

function _ckpt_open(fn, path::AbstractString)
    isfile(path) || throw(CheckpointError("$path: no such file"))
    h5open(path, "r") do f
        a = attributes(f)
        fmt = haskey(a, "format") ? read(a["format"]) : ""
        fmt == CKPT_FORMAT_NAME || throw(CheckpointError("$path is not a FloodA5 checkpoint (format \"$fmt\")"))
        v = read(a["format_version"])
        v == CKPT_FORMAT_VERSION ||
            throw(CheckpointError("$path: checkpoint format version $v; this FloodA5 reads version $CKPT_FORMAT_VERSION"))
        c = haskey(a, "complete") ? read(a["complete"]) : 0
        c == 1 || throw(CheckpointError("$path is incomplete (complete = $c): the write did not finish"))
        return fn(f)
    end
end

# a dataset's values, its CRC checked; the stored type, and its entry for state_id
function _ckpt_read_dataset(d, path::String, entries)
    T = eltype(d)
    n = length(d)
    ad = attributes(d)
    x = haskey(ad, "zero") && read(ad["zero"]) == 1 ? zeros(T, n) : Vector{T}(read(d))
    crc = UInt32(read(ad["crc32c"]))
    c = crc32c_array(x)
    c == crc || throw(CheckpointError("$path: dataset $(HDF5.name(d)) is damaged (CRC32c $(crc_hex(c)), " *
                                      "recorded $(crc_hex(crc)))"))
    push!(entries, (lstrip(HDF5.name(d), '/'), string(T), n, crc))
    return x
end

_f64(x::AbstractVector) = Vector{Float64}(x)

"""
    read_checkpoint(path) → NamedTuple

The snapshot a checkpoint holds, with the field names (and order) of
FloodModel.jl's `_snapshot_state` — ready for `_restore_state!`: `t`,
`step`, `vol_applied`, `vol_initial`, `flow_model` (Symbol), `precision`
(Float64 or Float32: the solver's), `vol_removed`, `volume`, `water_depth`,
`qvec_u`, `qvec_v`, `ghost_flux_prev` (Vector{Float64}: Float32 datasets
are widened exactly), `ghost_is_Q` (Vector{Bool}), per flow model `flux` |
`flux_Q`, `face_A` (and `wet_cx`, `wet_cy` when the file has them: an SGS
advection run, 0.22.0; and `face_Astar`: one with `--sgs-mom-dt area`, 0.23.0)
| `clamp_vol`, and `output` (`nothing`, or the output
position with `stats` = `nothing` or the raw accumulator, `pending` a
BitVector, the rest Float32 in file order (`dur`, the durations' sum,
Float64); and `inputs` = `nothing` or the
ledger of the output's `/inputs/applied`, `/output/inputs`: since 0.19.x).

Refuses (`CheckpointError`) another format or format version, a file whose
write did not finish (`complete ≠ 1`), a damaged dataset (CRC32c), a
`state_id` that does not match its datasets and one of the wet centroids
without the other (`wet_cx` without `wet_cy`, or the reverse). The identity of the mesh and
the run are in `checkpoint_info`.
"""
function read_checkpoint(path::AbstractString)
    path = String(path)
    return _ckpt_open(path) do f
        a = attributes(f)
        entries = Tuple{String,String,Int,UInt32}[]
        gs = f["state"]
        fm = Symbol(read(attributes(gs)["flow_model"]))
        haskey(_CKPT_MODEL, fm) || throw(CheckpointError("$path: unknown flow model :$fm"))
        ps = read(attributes(gs)["precision"])
        prec = ps == "Float32" ? Float32 : ps == "Float64" ? Float64 :
               throw(CheckpointError("$path: precision \"$ps\""))
        arr = Dict{Symbol,Any}()
        for name in _CKPT_STATE
            name in _CKPT_PER_MODEL && !(name in _CKPT_MODEL[fm]) && continue
            name in _CKPT_OPTIONAL && !haskey(gs, String(name)) && continue
            haskey(gs, String(name)) || throw(CheckpointError("$path: /state/$name is missing"))
            x = _ckpt_read_dataset(gs[String(name)], path, entries)
            arr[name] = name === :ghost_is_Q ? Vector{Bool}(x .!= 0) : _f64(x)
        end
        ga = attributes(f["accounting"])
        t = Float64(read(a["t"])); step = Int(read(a["step"]))
        vol_applied = Float64(read(ga["vol_applied"]))
        vol_removed = Float64(read(attributes(gs)["vol_removed"]))
        out = nothing
        if haskey(f, "output")
            go = f["output"]; ao = attributes(go)
            stats = nothing
            if haskey(go, "stats")
                gst = go["stats"]; as = attributes(gst)
                pend = _ckpt_read_dataset(gst["pending"], path, entries)
                v = Dict(name => Vector{Float32}(_ckpt_read_dataset(gst[String(name)], path, entries))
                         for name in _CKPT_STATS_F32)
                dur = _f64(_ckpt_read_dataset(gst["dur"], path, entries))
                stats = (n = Int(read(as["n"])), hazards = read(as["hazards"]) != 0,
                         flood_depth = Float64(read(as["flood_depth"])), nf = Int(read(as["nf"])),
                         t1 = Float64(read(as["t1"])), t2 = Float64(read(as["t2"])),
                         pending = BitVector(pend .!= 0), md = v[:md], tmax = v[:tmax], tfirst = v[:tfirst],
                         dur = dur, have_v = read(as["have_v"]) != 0, mv = v[:mv], mdv = v[:mdv],
                         mar = v[:mar], mhr = v[:mhr], mhd = v[:mhd])
            end
            # the /inputs/applied ledger (none in checkpoints before it: the rows start at t0)
            inp = nothing
            if haskey(go, "inputs")
                gl = go["inputs"]; al = attributes(gl)
                sc = Dict(k => Float64(read(al[String(k)])) for k in _CKPT_LEDGER_SCALARS)
                inp = (keys = haskey(gl, "keys") ? Vector{String}(read(gl["keys"])) : String[],
                       rain = sc[:rain], sources = _f64(_ckpt_read_dataset(gl["sources"], path, entries)),
                       other = sc[:other], cum_rain = sc[:cum_rain],
                       cum_sources = _f64(_ckpt_read_dataset(gl["cum_sources"], path, entries)),
                       cum_other = sc[:cum_other], t_last = sc[:t_last], removed_last = sc[:removed_last],
                       domain_last = sc[:domain_last], clamp_last = sc[:clamp_last], input_last = sc[:input_last])
            end
            out = (frame_count = Int(read(ao["frame_count"])), last_write_t = Float64(read(ao["last_write_t"])),
                   edge_series = read(ao["edge_series"]) != 0, last_stats_t = Float64(read(ao["last_stats_t"])),
                   output_interval = Float64(read(ao["output_interval"])),
                   stats_interval = Float64(read(ao["stats_interval"])),
                   flood_depth = Float64(read(ao["flood_depth"])), stats = stats, inputs = inp)
        end
        sid = _state_id(entries, t, step, vol_applied, vol_removed)
        sid == read(a["state_id"]) ||
            throw(CheckpointError("$path: state_id does not match its datasets (damaged or edited)"))
        common = (t = t, step = step, vol_applied = vol_applied,
                  vol_initial = Float64(read(ga["initial_volume"])), flow_model = fm, precision = prec,
                  vol_removed = vol_removed, volume = arr[:volume], water_depth = arr[:water_depth],
                  qvec_u = arr[:qvec_u], qvec_v = arr[:qvec_v], ghost_flux_prev = arr[:ghost_flux_prev],
                  ghost_is_Q = arr[:ghost_is_Q])
        haskey(arr, :wet_cx) == haskey(arr, :wet_cy) ||
            throw(CheckpointError("$path: /state/$(haskey(arr, :wet_cx) ? "wet_cy" : "wet_cx") is missing " *
                                  "(the wet centroids come in pairs)"))
        wet = haskey(arr, :wet_cx) ? (wet_cx = arr[:wet_cx], wet_cy = arr[:wet_cy]) : (;)
        haskey(arr, :face_Astar) && (wet = merge(wet, (face_Astar = arr[:face_Astar],)))
        model = fm === :standard ? (flux = arr[:flux],) :
                fm === :sgs ? merge((flux_Q = arr[:flux_Q], face_A = arr[:face_A]), wet) :
                (clamp_vol = arr[:clamp_vol],)
        return merge(common, model, (output = out,))
    end
end

# the /run group as run_info reads it
function _run_dict(g)
    d = attrs_dict(g)
    d["argv"] = String.(JSON3.read(read(g["argv"])))
    d["options"] = Dict{String,Any}(String(k) => v for (k, v) in JSON3.read(read(g["options"]); allow_inf = true))
    for k in ("git_diff", "project", "manifest")
        d[k] = haskey(g, k) ? read(g[k]) : ""
    end
    d["inputs"] = [attrs_dict(g["inputs"][k]) for k in sort(collect(keys(g["inputs"])))]
    return d
end

"""
    checkpoint_info(path) → Dict

What a checkpoint records besides the state: the root attributes (`kind`,
`sequence`, `t`, `step`, `t_requested`, `state_id`, `run_uuid`,
`parent_state_id`, `flooda5_version`, …), `run` (argv, options, git,
inputs — as `run_info`), `mesh_ref`, `state` (flow model, precision, …),
`accounting`, `output` (position; `{}` without an output) and `sources`.
Refuses the files `read_checkpoint` refuses, except that the datasets are
not read (no CRC check).
"""
function checkpoint_info(path::AbstractString)
    return _ckpt_open(String(path)) do f
        d = attrs_dict(f)
        d["run"] = _run_dict(f["run"])
        for g in ("mesh_ref", "state", "accounting", "output", "sources")
            d[g] = haskey(f, g) ? attrs_dict(f[g]) : Dict{String,Any}()
        end
        return d
    end
end

"The `BCType` codes of `/boundaries/ghost_bc` (FloodModel.jl's enum order)."
const GHOST_BC_CODES = "0 Closed, 1 ZeroGradient, 2 Critical, 3 FixedWSE, 4 FixedQ"

"""
    checkpoint_ghost_bc(path) → Vector{UInt8} or nothing

The ghost edges' boundary conditions when the checkpoint was written
(`/boundaries/ghost_bc`, `BCType` codes in simulation order; its CRC32c
checked), or `nothing` for a checkpoint without them (written before they
were recorded).
"""
function checkpoint_ghost_bc(path::AbstractString)
    return _ckpt_open(String(path)) do f
        (haskey(f, "boundaries") && haskey(f["boundaries"], "ghost_bc")) || return nothing
        d = f["boundaries/ghost_bc"]
        x = Vector{UInt8}(read(d))
        crc = UInt32(read(attributes(d)["crc32c"]))
        crc32c_array(x) == crc || throw(CheckpointError("$path: dataset /boundaries/ghost_bc is damaged"))
        return x
    end
end

# ── restart: the command line of a continued run ───────────────────────────

# Flags of the checkpoint's command line a restart does not pass on (besides
# _DROP_FLAGS: mesh generation, output, checkpoints, prepared mesh): the start
# depth (the checkpoint's state replaces it) and a restart's own source.
const _RESTART_DROP_FLAGS = union(_DROP_FLAGS, Set(["--start-depth", "--start-depth-epsg", "--restart"]))

"""
    RESTART_FLAG_GROUPS

The flags a restart replaces together (checkpoint design §3.1, the group
rule): giving any `trigger` flag of a group after `--restart FILE` (or
naming the group in `--restart-clear`) drops every stored flag of the group
(`trigger` and `also`), so the overrides are the group's whole new set —
the rain (one of uniform, series, grid, and how a series is read), the
point sources (repeatable: one given replaces all) and the boundaries
(`.bci`/`.bdy`, GeoJSON file, closed boundaries). The `also` flags alone
(`--rainfall-interp`, `--inflow-bdy`, `--bc-epsg`) replace only themselves.
"""
const RESTART_FLAG_GROUPS = (
    rain       = (trigger = ("--rainfall", "--rainfall-series", "--rainfall-grid"),
                  also    = ("--rainfall-units", "--rainfall-interp")),
    sources    = (trigger = ("--injection-point", "--rainpoint", "--inflow-point"),
                  also    = ("--source-spread", "--source-area")),
    boundaries = (trigger = ("--bc-file", "--inflow-bci", "--closed-boundaries"),
                  also    = ("--inflow-bdy", "--bc-epsg")))

"""
    restart_replaced_flags(overrides; clear = String[]) → (Set{String}, Vector{String})

The stored flags a restart's `overrides` replace: those given, and every
flag of a `RESTART_FLAG_GROUPS` group one of whose trigger flags is given or
which `clear` names; and the groups so replaced (sorted).
"""
function restart_replaced_flags(overrides::Vector{String}; clear = String[])
    over = Set(first.(_argv_items(overrides)))
    bad = setdiff(String.(clear), String.(collect(keys(RESTART_FLAG_GROUPS))))
    isempty(bad) || throw(ArgumentError("--restart-clear: unknown group $(join(bad, ", ")) " *
                                        "(groups: $(join(keys(RESTART_FLAG_GROUPS), ", ")))"))
    out = copy(over)
    groups = String[]
    for (name, g) in pairs(RESTART_FLAG_GROUPS)
        if String(name) in clear || any(in(over), g.trigger)
            union!(out, g.trigger, g.also)
            push!(groups, String(name))
        end
    end
    return out, sort!(groups)
end

"""
    restart_argv(info; overrides = String[], workdir = mktempdir(), clear = String[]) → Vector{String}

The command line of a run continued from a checkpoint (`--restart FILE
[overrides…]`; checkpoint design §3.1): `info` is its `checkpoint_info`.
The checkpoint run's command line (`argv_effective` when that run was itself
a restart — the line that ran — else `argv`) without the mesh-generation,
output, checkpoint, prepared-mesh and start-depth flags and the viewer;
its input files by their recorded absolute paths (they must still exist —
a flag given again in `overrides` replaces its file); the recorded flow
model, scheme and rain interpolation pinned as `rerun_argv` does; the mesh
`--meshload` from `/mesh_ref` (`kind` parquet: its file; output: extracted
from the parent output into `workdir`) unless `overrides` give one; then
`overrides`, which replace the stored value of any flag they repeat — and,
for the rain, point sources and boundaries, the whole stored group
(`RESTART_FLAG_GROUPS`; `clear` names groups dropped without a
replacement: `--restart-clear`).
"""
function restart_argv(info::AbstractDict; overrides::Vector{String} = String[],
                      workdir::AbstractString = mktempdir(), clear = String[])
    run = info["run"]
    eff = get(run, "argv_effective", "")
    argv = eff isa AbstractString && !isempty(eff) ? String.(JSON3.read(eff)) : String.(run["argv"])
    isempty(argv) &&
        throw(ArgumentError("--restart: the checkpoint's run was not started from the command line " *
                            "(no argv): continue it with run_flood_model(; restart = path, …) instead"))
    over, _ = restart_replaced_flags(overrides; clear)
    remap = Dict{String,String}()
    extra = String[]
    for a in run["inputs"]
        a["flag"] in ("--start-depth", "--restart") && continue
        p = String(a["original_path"])
        a["flag"] in over || isfile(p) ||
            throw(ArgumentError("--restart: the checkpoint run's $(a["role"]) $p no longer exists " *
                                "(give $(a["flag"]) with the file's new place)"))
        if isempty(a["argv_value"])      # used implicitly (the .bdy next to a .bci)
            a["flag"] == "--inflow-bdy" && !("--inflow-bdy" in over) && append!(extra, ["--inflow-bdy", p])
        else
            remap[a["argv_value"]] = p
        end
    end
    out = _argv_remapped(argv, remap, over, _RESTART_DROP_FLAGS)
    _argv_pin_defaults!(out, run, Set(first.(_argv_items(argv))), over)
    append!(out, extra)
    if !("--meshload" in over)
        mr = info["mesh_ref"]
        kind = get(mr, "kind", "")
        mesh = if kind == "parquet"
            isfile(mr["path"]) ||
                throw(ArgumentError("--restart: the checkpoint's mesh $(mr["path"]) no longer exists " *
                                    "(give --meshload FILE: a mesh with the same geometry)"))
            String(mr["path"])
        elseif kind == "output"
            isfile(mr["path"]) ||
                throw(ArgumentError("--restart: the checkpoint's mesh is embedded in its run's output " *
                                    "$(mr["path"]), which no longer exists (give --meshload FILE)"))
            extract_mesh(mr["path"], joinpath(workdir, "mesh"))
        else
            throw(ArgumentError("--restart: the checkpoint names no mesh file (mesh_ref kind \"$kind\"): " *
                                "give --meshload FILE"))
        end
        append!(out, ["--meshload", mesh])
    end
    append!(out, overrides)
    return out
end
