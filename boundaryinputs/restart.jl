# boundaryinputs/restart.jl
# -------------------------
# --restart FILE [overrides…]: continue a run from a checkpoint
# (projectinstructions/FloodA5_Checkpoint_Design_2026-12.md §3; USER_GUIDE
# §4.6a; DATA_FORMATS §2 /run/restart). Included by FloodModel.jl after the
# checkpoint code (`_restore_state!`, `_geometry_id`, `_CheckpointPlan`).
#
# A restart is a normal set-up (the mesh from the checkpoint's /mesh_ref, the
# options from its run record plus the overrides) whose initial state is the
# checkpoint's instead of a dry domain or a start depth. This file holds what
# differs:
#
#   _RestartSpec, _restart_spec      the checkpoint, its record, the command lines
#   RESTART_OPTION_CLASSES           what a restart may change (design §3.3) — the
#                                    one table; RESTART_MODE_CLASSES per mode
#   _restart_prelude                 checks before any work (paths, end time, the
#                                    options known at once, code version); reads
#                                    and verifies the state
#   _restart_check_mesh              identity of the mesh as set up (design §2.2)
#   _restart_check_run               every resolved option and input file, by class
#   _restart_record!                 /run/restart and /initial (the state at t0)
#   _restart_restore!                the state, the output's position, statistics
#
# Only continuations (mode `continuation`): the scenario, numerics and
# statistics must be the checkpoint run's. Branches (`--restart-mode branch`:
# changed sources or boundaries, piecewise vol_added, statistics restarted)
# extend RESTART_MODE_CLASSES and `_restart_check_run` (design §5 item 5).

"""
    _RestartSpec

A `--restart`: `path` the checkpoint (absolute), `argv_value` the path as
given (the run record's input, for `--rerun`), `info` its `checkpoint_info`,
`state_id` its state's id, `overrides` the flags given with `--restart`,
`argv` the command line as given (`--restart FILE overrides…`: the output's
`argv`, what `--rerun` repeats), `argv_effective` the command line that runs
(`FO.restart_argv`: the checkpoint run's, with the overrides), `mesh_override`
whether `--meshload` was given (then the mesh file's checksum is not
compared: its geometry is), `expect_state_id` the state a `--rerun` of a
restarted output recorded (`""`: any) and `mode` (`:continuation`).
"""
struct _RestartSpec
    path            :: String
    argv_value      :: String
    info            :: Dict{String,Any}
    state_id        :: String
    overrides       :: Vector{String}
    argv            :: Vector{String}
    argv_effective  :: Vector{String}
    mesh_override   :: Bool
    expect_state_id :: String
    mode            :: Symbol
end

"""
    _restart_spec(path; overrides = String[], argv = String[], expect_state_id = "",
                  expand = true) → _RestartSpec

Read a checkpoint's record (`FO.checkpoint_info`: refuses another format
version and an incomplete file) and, with `expand`, build the command line
of its continuation (`FO.restart_argv`). Julia callers of
`run_flood_model(; restart = path)` give the options themselves (`expand =
false`).
"""
function _restart_spec(path::AbstractString; overrides::Vector{String} = String[],
                       argv::Vector{String} = String[], expect_state_id::AbstractString = "",
                       expand::Bool = true)
    p = abspath(path)
    info = FO.checkpoint_info(p)
    eff = expand ? FO.restart_argv(info; overrides, workdir = mktempdir()) : String[]
    over = Set(first.(FO._argv_items(overrides)))
    return _RestartSpec(p, String(path), info, String(info["state_id"]), copy(overrides), copy(argv), eff,
                        "--meshload" in over, String(expect_state_id), :continuation)
end

# --restart through main(): the spec the inner main() call runs (set and
# cleared by main's --restart handler); --rerun of a restarted output: the
# state its record names (a checkpoint with another state is refused)
const _RESTART = Ref{Union{_RestartSpec,Nothing}}(nothing)
const _RERUN_STATE_ID = Ref{String}("")

"""
    RESTART_OPTION_CLASSES

The resolved options (`/run/options`) by what a restart may change
(checkpoint design §3.3). One table: `_restart_check_run` compares every
option of the restarted run with the checkpoint run's and refuses a change
its mode does not allow (`RESTART_MODE_CLASSES`). An option in no class is
treated as `:scheme` (refused), and `test/test_restart.jl` checks that a
run's options are all classified — a new option goes in here.

- `:scheme` — the flow model, the scheme and its resolved options, the SGS
  and SWE options, the cell order, the precision, the coordinate
  operations: refused in any restart.
- `:mesh` — how the mesh was made (DEM, sampling, SGS tables): not compared
  by value; the mesh as set up is compared by its `geometry_id`.
- `:numerics` — Courant number, Δt cap, source order.
- `:scenario` — rain, point sources, inflows, boundary conditions,
  friction. The file-valued ones (`RESTART_BY_CONTENT`) are compared through
  the input files' SHA-256, not their paths.
- `:statistics` — the statistics' interval and flooded depth.
- `:initial` — the start depth: the checkpoint's state replaces it.
- `:free` — end time, output, frame interval, backend (exact between
  Float64 CPU and `ka_cpu`), log, diagnostics, checkpoints, mesh embedding.
"""
const RESTART_OPTION_CLASSES = Dict{Symbol,Vector{String}}(
    :scheme => ["flow_model", "scheme", "gradient_correction", "gradient_correction_alpha", "momentum_model",
                "face_flux_method", "friction_model", "limiter", "cfl_mode", "q_centre_mode", "q_centre_theta",
                "eta_filter", "momentum_damping", "momentum_damping_scale", "open_boundary", "boundary_limiter",
                "sgs_conveyance", "sgs_path", "sgs_critical", "swe_order", "swe_viscosity", "cell_order",
                "precision", "crs_op"],
    :mesh => ["mesh_source", "dem", "dem_method", "dem_samples", "halton_seed", "sgs_bins", "sgs_samples"],
    :numerics => ["courant", "dt_max", "source_order"],
    :scenario => ["manning_n", "friction", "friction_sampling", "friction_epsg", "friction_face",
                  "rainfall_rate_m_per_s", "rainfall_series", "rainfall_series_name", "rainfall_grid",
                  "rainfall_grid_var", "rainfall_units", "rainfall_quantity", "rainfall_interp",
                  "injection_points", "rainpoints", "inflow_points", "inflow_bci", "inflow_bdy", "bc_file",
                  "closed_boundaries", "bc_epsg"],
    :statistics => ["stats_interval", "flood_depth"],
    :initial => ["start_depth", "start_depth_epsg"],
    :free => ["sim_duration", "output_interval", "backend", "limiter_stats", "info_steps",
              "checkpoint_every_s", "checkpoint_at_s", "checkpoint_path", "embed_mesh"])

"The classes of `RESTART_OPTION_CLASSES` each restart mode may change."
const RESTART_MODE_CLASSES = Dict{Symbol,Tuple{Vararg{Symbol}}}(:continuation => (:mesh, :initial, :free))

"Options whose value is a file (or holds one): compared by the input files' content, not the path."
const RESTART_BY_CONTENT = ("friction", "rainfall_series", "rainfall_grid", "inflow_bci", "inflow_bdy", "bc_file")

const _RESTART_CLASS_OF = Dict(k => c for (c, ks) in RESTART_OPTION_CLASSES for k in ks)

"The class of option `key` (`RESTART_OPTION_CLASSES`; `:scheme` when it has none)."
_restart_option_class(key::AbstractString) = get(_RESTART_CLASS_OF, String(key), :scheme)

# an option's value as compared: through JSON (as the run record stores it); a
# file-valued one only by whether it is given, an inflow point without its file
function _restart_option_value(key::AbstractString, v)
    key in RESTART_BY_CONTENT && return v !== nothing
    if key == "inflow_points" && v isa AbstractVector
        return [[x for (k, x) in enumerate(p) if k != 3] for p in v]
    end
    return v
end
_restart_json(x) = JSON3.read(JSON3.write(x; allow_inf = true); allow_inf = true)

"""
    _restart_option_changes(parent, child) → Vector{NamedTuple}

The options that differ between the checkpoint's run (`parent`, as its run
record stores them) and the restarted run (`child`, resolved): `(key,
class, parent, child)` per option, in key order; an option one side does not
record differs (`nothing` on that side) unless its class is `:free`.
"""
function _restart_option_changes(parent::AbstractDict, child::AbstractDict)
    p = Dict{String,Any}(String(k) => v for (k, v) in parent)
    c = Dict{String,Any}(String(k) => v for (k, v) in _restart_json(child))
    changes = NamedTuple[]
    for k in sort!(collect(union(keys(p), keys(c))))
        pv = get(p, k, nothing); cv = get(c, k, nothing)
        isequal(_restart_option_value(k, pv), _restart_option_value(k, cv)) && continue
        push!(changes, (key = k, class = _restart_option_class(k), parent = pv, child = cv))
    end
    return changes
end

_restart_show(v) = v === nothing ? "(none)" : v isa AbstractString ? v : JSON3.write(v; allow_inf = true)

"""
    _restart_prelude(rs; output_path, sim_duration, start_depth_source, flow_method,
                     cell_order, precision, mesh_source) → snapshot

The checks a restart makes before any work (checkpoint design §2.2, §3.1),
then the checkpoint's state (`FO.read_checkpoint`: CRC32c of every dataset
and the `state_id`). Refuses (`ArgumentError`): no `--output`, an output
that is the checkpoint or its run's output, a start depth, an end time not
after the checkpoint's t, a change of flow model, cell order or precision
(the full comparison, `_restart_check_run`, needs the set-up), a mesh that is
not loaded from a file, a mesh file whose SHA-256 is not the checkpoint's
(unless `--meshload` was given: then its geometry decides), and — `--rerun`
of a restarted output — a checkpoint whose `state_id` is not the one
recorded. Warns when the code (version, commit, uncommitted changes)
differs from the checkpoint run's.
"""
function _restart_prelude(rs::_RestartSpec; output_path, sim_duration::Float64, start_depth_source,
                          flow_method::Symbol, cell_order::Symbol, precision::Symbol, mesh_source::Tuple)
    info = rs.info
    t0 = Float64(info["t"])
    key(p) = Sys.iswindows() ? lowercase(normpath(abspath(p))) : normpath(abspath(p))
    output_path === nothing &&
        throw(ArgumentError("--restart needs --output (a new file: the restarted run's frames are those after " *
                            "the checkpoint, t > $t0 s)"))
    key(output_path) == key(rs.path) && throw(ArgumentError("--restart: --output is the checkpoint $(rs.path)"))
    parent_out = String(get(info["output"], "parent_output", ""))
    isempty(parent_out) || key(output_path) != key(parent_out) ||
        throw(ArgumentError("--restart: --output $output_path is the checkpoint run's output; give a new file " *
                            "(appending to it is not supported)"))
    start_depth_source === nothing ||
        throw(ArgumentError("--restart: --start-depth is not used (the checkpoint's state is the initial state)"))
    sim_duration > t0 ||
        throw(ArgumentError("--restart: --sim-duration is the event's end time and must be after the " *
                            "checkpoint's t = $t0 s (got $sim_duration s)"))
    # the options known before any work (the rest after the set-up: _restart_check_run)
    opts = info["run"]["options"]
    for (k, v) in (("flow_model", flow_method), ("cell_order", cell_order), ("precision", precision))
        pv = get(opts, k, nothing)
        pv === nothing || string(pv) == string(v) ||
            throw(ArgumentError("--restart: $k $v, the checkpoint's run used $pv — a restart continues the " *
                                "same model (flow model, scheme, cell order, precision must match)"))
    end
    # the mesh: from a file whose content is the checkpoint's (or --meshload given: its geometry decides)
    mesh_source[1] === :load ||
        throw(ArgumentError("--restart loads its mesh (--meshload, by default the checkpoint's): " *
                            "mesh generation is not used"))
    mr = info["mesh_ref"]
    if !rs.mesh_override && haskey(mr, "sha256") && !isempty(mr["sha256"])
        sha = FO.sha256_file(mesh_source[2])
        sha == mr["sha256"] ||
            throw(ArgumentError("--restart: the mesh file $(mesh_source[2]) has changed since the checkpoint " *
                                "was written (SHA-256 $(sha[1:12])…, recorded $(mr["sha256"][1:12])…); " *
                                "give --meshload FILE to use a mesh with the same geometry"))
    end
    rs.mesh_override &&
        @info "Restart: the mesh given with --meshload is compared with the checkpoint's by its geometry " *
              "(geometry_id); columns outside it (a friction column) are not compared"
    # the code
    here = FO.provenance(dirname(@__DIR__))
    r = info["run"]
    if get(info, "flooda5_version", "") != FLOODA5_VERSION || get(r, "git_commit", "") != here["git_commit"] ||
       get(r, "git_dirty", false) || here["git_dirty"]
        @warn "Restarting with different code: the continuation may not be bit-identical to the run that " *
              "wrote the checkpoint" checkpoint_version = get(info, "flooda5_version", "?") checkpoint_commit =
              get(r, "git_commit", "?") checkpoint_dirty = get(r, "git_dirty", false) current_version =
              FLOODA5_VERSION current_commit = here["git_commit"] current_dirty = here["git_dirty"]
    end
    # the state (CRCs, state_id)
    snap = FO.read_checkpoint(rs.path)
    isempty(rs.expect_state_id) || rs.state_id == rs.expect_state_id ||
        throw(ArgumentError("--rerun: the checkpoint $(rs.path) holds another state than the one the run " *
                            "continued (state_id $(rs.state_id[1:16])…, recorded $(rs.expect_state_id[1:16])…)"))
    info["kind"] == "end" &&
        @info "Restart from an end-of-run checkpoint: its last step may have been shortened to end at the " *
              "run's --sim-duration, so this continuation can differ from a run that was longer from the start"
    @info "Restart: continuing from $(rs.path) at t = $t0 s, step $(snap.step) (state $(rs.state_id[1:16])…) " *
          "to t = $sim_duration s"
    return snap
end

"""
    _restart_check_mesh(rs, state, cell_perm)

The mesh as set up against the checkpoint's `/mesh_ref` (checkpoint design
§2.2): cell, edge and ghost-edge counts, cell order and permutation
(`perm_crc`), and `geometry_id` (cell ids, beds, areas, edges, sills, SGS
tables). Refuses (`ArgumentError`) any difference.
"""
function _restart_check_mesh(rs::_RestartSpec, state::FlowState, cell_perm::AbstractVector{<:Integer})
    mr = rs.info["mesh_ref"]
    g = _geometry_id(state)
    now = Dict{String,Any}("n_cells" => length(state.cell_ids), "n_edges" => state.edges.n_edges,
                           "n_ghost" => length(state.ghost_edges),
                           "cell_order" => isempty(cell_perm) ? "file" : "spatial",
                           "perm_crc" => FO.crc_hex(FO.crc32c_array(Vector{Int64}(cell_perm))),
                           "geometry_id" => g.geometry_id)
    bad = [k for k in ("n_cells", "n_edges", "n_ghost", "cell_order", "perm_crc", "geometry_id")
           if haskey(mr, k) && string(mr[k]) != string(now[k])]
    isempty(bad) && return nothing
    throw(ArgumentError("--restart: the mesh is not the checkpoint's: " *
                        join(["$k $(now[k]) (checkpoint: $(mr[k]))" for k in bad], ", ") *
                        (("geometry_id" in bad && g.sgs_tables_crc != get(mr, "sgs_tables_crc", "")) ?
                         " — the SGS tables differ too" : "")))
end

"""
    _restart_check_run(rs, options, inputs)

Every resolved option of the restarted run against the checkpoint run's, by
class (`RESTART_OPTION_CLASSES`), and the input files by content (SHA-256 of
each `(flag, file)`; the start depth and the restart's own checkpoint left
out). Refuses (`ArgumentError`) the changes the mode (`rs.mode`) does not
allow, all listed; a continuation allows the `:free` class only (`:mesh` is
decided by `geometry_id`, `:initial` by the checkpoint).
"""
function _restart_check_run(rs::_RestartSpec, options::AbstractDict, inputs)
    allowed = RESTART_MODE_CLASSES[rs.mode]
    bad = filter(c -> !(c.class in allowed), _restart_option_changes(rs.info["run"]["options"], options))
    msgs = ["$(c.key) ($(c.class)): $(_restart_show(c.parent)) → $(_restart_show(c.child))" for c in bad]
    skip = ("--start-depth", "--restart")
    pin = sort([(String(a["flag"]), String(a["sha256"])) for a in rs.info["run"]["inputs"] if !(a["flag"] in skip)])
    cin = sort([(String(i.flag), String(i.sha256)) for i in inputs if !(i.flag in skip)])
    if pin != cin
        for (f, s) in setdiff(pin, cin)
            push!(msgs, "input $f (SHA-256 $(isempty(s) ? "(missing)" : s[1:12] * "…")): not this run's")
        end
        for (f, s) in setdiff(cin, pin)
            push!(msgs, "input $f (SHA-256 $(isempty(s) ? "(missing)" : s[1:12] * "…")): not the checkpoint run's")
        end
    end
    isempty(msgs) && return nothing
    scen = any(c -> c.class in (:scenario, :numerics, :statistics), bad) || pin != cin
    throw(ArgumentError("--restart: a continuation runs the checkpoint's run on: these differ from it —\n  " *
                        join(msgs, "\n  ") *
                        (scen ? "\nRestarts that change the scenario, numerics or statistics (branches) come " *
                                "in a later version." : "")))
end

"""
    _restart_record!(output, rs, snap)

The restarted output's record of where it starts: `/run/restart`
(`FO.write_restart!`: the checkpoint and its `state_id`, the parent run's
`run_uuid`, t0, step0, `frame_count0` — the frames of the parent's output up
to t0 —, the mode, the start values of the segment, the overrides and the
parent's run record) and `/initial`, the state at t0 in file order (`source =
restart`, attribute `t`).
"""
function _restart_record!(output::SimOutput, rs::_RestartSpec, snap::NamedTuple)
    info = rs.info
    acc = info["accounting"]
    o = _restart_parent_output(rs, snap) ? snap.output : nothing
    attrs = Dict{String,Any}(
        "checkpoint" => rs.path, "state_id" => rs.state_id, "kind" => info["kind"],
        "sequence" => info["sequence"], "t_requested" => get(info, "t_requested", nothing),
        "parent_run_uuid" => get(info, "run_uuid", ""), "parent_state_id" => get(info, "parent_state_id", ""),
        "parent_output" => get(info["output"], "parent_output", ""),
        "parent_flooda5_version" => get(info, "flooda5_version", ""),
        "parent_git_commit" => get(info["run"], "git_commit", ""),
        "mode" => String(rs.mode), "t0" => snap.t, "step0" => snap.step,
        "frame_count0" => o === nothing ? 0 : o.frame_count,
        "last_write_t0" => o === nothing ? nothing : o.last_write_t,
        "statistics" => o === nothing ? "from t0" : "continued",
        # the segment's start values (the event's totals at t0)
        "vol_initial_m3" => snap.vol_initial, "vol_domain0_m3" => sum(snap.volume),
        "vol_applied0_m3" => snap.vol_applied, "vol_removed0_m3" => snap.vol_removed,
        "vol_added0_m3" => get(acc, "vol_added", nothing),
        "clamp_total0_m3" => get(acc, "clamp_total", nothing))
    FO.write_restart!(output.path, attrs; overrides = rs.overrides,
                      parent_run = FO.run_record(info["run"]))
    FO.write_initial!(output.path,
        ("volume" => _to_file_order(output, snap.volume), "water_depth" => _to_file_order(output, snap.water_depth)),
        Dict{String,Any}("source" => "restart", "t" => snap.t, "step" => snap.step, "checkpoint" => rs.path,
                         "state_id" => rs.state_id, "vol_m3" => sum(snap.volume),
                         "n_wet_cells" => count(>(0.0), snap.volume)))
    return nothing
end

# whether the checkpoint's run wrote an output (a run without one snapshots
# its disabled SimOutput: no frame schedule, no statistics)
_restart_parent_output(rs::_RestartSpec, snap::NamedTuple) =
    snap.output !== nothing && !isempty(String(get(rs.info["output"], "parent_output", "")))

"""
    _restart_restore!(rs, snap, state, output, method) → resume

Put the checkpoint's state into `state` and the output's position and
statistics into `output` (`_restore_state!`), for `run_simulation!(…;
resume)`. The output is a new file: its frame count starts at 0 (the
parent's is `/run/restart` `frame_count0`); frames follow the parent's
schedule (`last_write_t`), so the restarted output's frames are the
uninterrupted run's after t0. A checkpoint from a run without output has no
schedule or statistics: frames then fall `output_interval` after t0, and
the statistics start with the state at t0.
"""
function _restart_restore!(rs::_RestartSpec, snap::NamedTuple, state::FlowState, output::SimOutput,
                           method::FlowMethod)
    resume = _restore_state!(state, output, snap)
    output.frame_count = 0
    if !_restart_parent_output(rs, snap)
        output.last_write_t = snap.t
        output.last_stats_t = -Inf
        output.stats = nothing
        method isa SWEFlow ? _swe_velocity!(state) : _compute_velocity!(state)
        _stats_update!(output, state, snap.t)
    end
    return resume
end
