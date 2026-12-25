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
#   _restart_cli                     --restart-mode, --restart-stats, --restart-clear
#   _restart_check_run               every resolved option and input file, by class;
#                                    a branch's changes (warnings for numerics, friction)
#   _restart_input_offset            vol_added across the restart (piecewise in a branch)
#   _restart_ghost_reset             a branch's ghost edges whose boundary changed
#   _restart_restore!                the state, the output's position, statistics
#   _restart_record!                 /run/restart and /initial (the state at t0)
#
# Two modes (`--restart-mode`, design §3.1): `continuation` (the default) is
# the checkpoint's run, on — only the `:free` options may change; `branch` a
# scenario branch from the checkpoint's state — the numerics (a warning), the
# scenario (rain, sources, boundaries, friction) and the statistics may change
# too; its `vol_added` is piecewise (`_restart_input_offset`), a ghost edge
# whose boundary condition changes starts with no momentum
# (`_restart_ghost_reset`), and changed statistics options start the
# statistics at t0.

"""
    _RestartSpec

A `--restart`: `path` the checkpoint (absolute), `argv_value` the path as
given (the run record's input, for `--rerun`), `info` its `checkpoint_info`,
`state_id` its state's id, `overrides` the flags given with `--restart`
(without the restart's own: `--restart-mode`, `--restart-stats`,
`--restart-clear`), `argv` the command line as given (`--restart FILE
overrides…`: the output's `argv`, what `--rerun` repeats), `argv_effective`
the command line that runs (`FO.restart_argv`: the checkpoint run's, with
the overrides and the group rule), `mesh_override` whether `--meshload` was
given (then the mesh file's checksum is not compared: its geometry is),
`expect_state_id` the state a `--rerun` of a restarted output recorded
(`""`: any), `mode` (`:continuation` or `:branch`), `stats` (`:continue`,
or `:reset`: the statistics start at t0), `clear` the groups
`--restart-clear` drops, `groups` the groups the overrides replaced, and
`applied` what the set-up decided (the changes, the statistics, the ghost
edges reset, the input offset) for the record.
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
    stats           :: Symbol
    clear           :: Vector{String}
    groups          :: Vector{String}
    applied         :: Dict{String,Any}
end

const RESTART_MODES = (:continuation, :branch)

"""
    _restart_spec(path; overrides = String[], argv = String[], expect_state_id = "",
                  expand = true, mode = :continuation, stats = :continue,
                  clear = String[]) → _RestartSpec

Read a checkpoint's record (`FO.checkpoint_info`: refuses another format
version and an incomplete file) and, with `expand`, build the command line
of its continuation (`FO.restart_argv`). Julia callers of
`run_flood_model(; restart = path)` give the options themselves (`expand =
false`; a branch: pass `_restart_spec(path; expand = false, mode = :branch)`).
"""
function _restart_spec(path::AbstractString; overrides::Vector{String} = String[],
                       argv::Vector{String} = String[], expect_state_id::AbstractString = "",
                       expand::Bool = true, mode::Symbol = :continuation, stats::Symbol = :continue,
                       clear = String[])
    mode in RESTART_MODES ||
        throw(ArgumentError("--restart-mode must be continuation or branch (got $mode)"))
    stats in (:continue, :reset) ||
        throw(ArgumentError("--restart-stats must be continue or reset (got $stats)"))
    p = abspath(path)
    info = FO.checkpoint_info(p)
    _, groups = FO.restart_replaced_flags(overrides; clear)
    eff = expand ? FO.restart_argv(info; overrides, workdir = mktempdir(), clear) : String[]
    over = Set(first.(FO._argv_items(overrides)))
    return _RestartSpec(p, String(path), info, String(info["state_id"]), copy(overrides), copy(argv), eff,
                        "--meshload" in over, String(expect_state_id), mode, stats, String.(clear), groups,
                        Dict{String,Any}())
end

"""
    _restart_cli(overrides) → (overrides, mode, stats, clear)

The restart's own flags, taken out of the flags given after `--restart FILE`:
`--restart-mode continuation|branch`, `--restart-stats continue|reset` and
`--restart-clear GROUP[,GROUP…]` (`rain`, `sources`, `boundaries`).
"""
function _restart_cli(overrides::Vector{String})
    mode_val, overrides = _pop_flag(overrides, "--restart-mode")
    stats_val, overrides = _pop_flag(overrides, "--restart-stats")
    clear_val, overrides = _pop_flag(overrides, "--restart-clear")
    mode = Symbol(something(mode_val, "continuation"))
    mode in RESTART_MODES ||
        throw(ArgumentError("--restart-mode must be continuation or branch (got $(something(mode_val, "")))"))
    stats = Symbol(something(stats_val, "continue"))
    stats in (:continue, :reset) ||
        throw(ArgumentError("--restart-stats must be continue or reset (got $(something(stats_val, "")))"))
    clear = clear_val === nothing ? String[] : String.(filter!(!isempty, strip.(split(clear_val, ","))))
    clear_val === nothing || !isempty(clear) ||
        throw(ArgumentError("--restart-clear needs one or more of rain, sources, boundaries"))
    for f in ("--restart-mode", "--restart-stats", "--restart-clear")
        f in overrides && throw(ArgumentError("$f is given more than once"))
    end
    return overrides, mode, stats, clear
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
- `:clock` — the date and time of t = 0 (`--start-time`): the event's
  clock, kept by any restart (refused if changed, as `:scheme`). A
  checkpoint from before the option has none (`_restart_option_value`).
- `:free` — end time, output, frame interval, backend (exact between
  Float64 CPU and `ka_cpu`), log, diagnostics, checkpoints, mesh embedding,
  the divergence guard's limits (`--dt-min`, `--swe-max-substeps`).
"""
const RESTART_OPTION_CLASSES = Dict{Symbol,Vector{String}}(
    :scheme => ["flow_model", "scheme", "gradient_correction", "gradient_correction_alpha", "momentum_model",
                "face_flux_method", "friction_model", "limiter", "cfl_mode", "q_centre_mode", "q_centre_theta",
                "eta_filter", "momentum_damping", "momentum_damping_scale", "open_boundary", "boundary_limiter",
                "sgs_conveyance", "sgs_path", "sgs_critical", "sgs_momentum", "sgs_mom_inflow", "sgs_mom_dt",
                "sgs_mom_residence", "swe_order", "swe_viscosity", "cell_order",
                "precision", "crs_op", "crs_eval"],
    :mesh => ["mesh_source", "dem", "dem_method", "dem_samples", "halton_seed", "sgs_bins", "sgs_samples",
              "dem_perturb"],
    :numerics => ["courant", "dt_max", "dt_floor", "dt_source", "source_order"],
    :scenario => ["manning_n", "friction", "friction_sampling", "friction_epsg", "friction_face",
                  "rainfall_rate_m_per_s", "rainfall_series", "rainfall_series_name", "rainfall_grid",
                  "rainfall_grid_var", "rainfall_units", "rainfall_quantity", "rainfall_interp",
                  "injection_points", "rainpoints", "inflow_points", "source_spread", "source_areas",
                  "inflow_bci", "inflow_bdy", "bc_file",
                  "closed_boundaries", "bc_epsg"],
    :statistics => ["stats_interval", "flood_depth"],
    :initial => ["start_depth", "start_depth_epsg"],
    :clock => ["start_time"],
    :free => ["sim_duration", "output_interval", "backend", "limiter_stats", "info_steps",
              "checkpoint_every_s", "checkpoint_at_s", "checkpoint_path", "embed_mesh",
              # the divergence guard (audit WP B): it stops a run, never changes one
              "dt_min", "swe_max_substeps"])

"""
The classes of `RESTART_OPTION_CLASSES` each restart mode may change: a
continuation only the `:free` ones (`:mesh` is decided by the mesh's
`geometry_id`, `:initial` by the checkpoint); a branch also the numerics
(with a warning), the scenario and the statistics (restarted at t0). The
`:scheme` class is refused in either (v1).
"""
const RESTART_MODE_CLASSES = Dict{Symbol,Tuple{Vararg{Symbol}}}(
    :continuation => (:mesh, :initial, :free),
    :branch       => (:mesh, :initial, :free, :numerics, :scenario, :statistics))

"The scenario options that change the physics of the flow (friction): flagged in a branch's log and record."
const RESTART_PHYSICS = ("manning_n", "friction", "friction_sampling", "friction_epsg", "friction_face")

"The boundary-condition options: a change resets the momentum of the ghost edges whose condition changed."
const RESTART_BOUNDARY = ("inflow_bci", "inflow_bdy", "bc_file", "closed_boundaries", "bc_epsg")

# the option an input file's flag belongs to (its class: the option's)
const _RESTART_INPUT_OPTION = Dict("--friction" => "friction", "--rainfall-series" => "rainfall_series",
                                   "--rainfall-grid" => "rainfall_grid", "--inflow-point" => "inflow_points",
                                   "--inflow-bci" => "inflow_bci", "--inflow-bdy" => "inflow_bdy",
                                   "--bc-file" => "bc_file")

"Options whose value is a file (or holds one): compared by the input files' content, not the path."
const RESTART_BY_CONTENT = ("friction", "rainfall_series", "rainfall_grid", "inflow_bci", "inflow_bdy", "bc_file")

const _RESTART_CLASS_OF = Dict(k => c for (c, ks) in RESTART_OPTION_CLASSES for k in ks)

"The class of option `key` (`RESTART_OPTION_CLASSES`; `:scheme` when it has none)."
_restart_option_class(key::AbstractString) = get(_RESTART_CLASS_OF, String(key), :scheme)

# an option's value as compared: through JSON (as the run record stores it); a
# file-valued one only by whether it is given, an inflow point without its file
function _restart_option_value(key::AbstractString, v)
    # a .bdy found next to the .bci is an input of the run but not the option;
    # restart_argv names it (--inflow-bdy): compared by its content only (the inputs)
    key == "inflow_bdy" && return nothing
    key in RESTART_BY_CONTENT && return v !== nothing
    # sgs_path was true/false before 0.17.0: true is the "cell" geometry
    key == "sgs_path" && v isa Bool && return v ? "cell" : "off"
    # and crs_eval not recorded: PROJ evaluated the operations
    key == "crs_eval" && v === nothing && return "proj"
    # and start_time not recorded (before --start-time): no start time
    key == "start_time" && (v === nothing || v == "") && return nothing
    # and the fixes of --sgs-momentum advection not recorded (before 0.23.0;
    # recorded as nothing by a run of another flow model): their defaults
    key == "sgs_mom_inflow" && v === nothing && return "projection"
    key == "sgs_mom_dt" && v === nothing && return "legacy"
    key == "sgs_mom_residence" && v === nothing && return 0.0
    # and dt_floor not recorded (before 0.25.0): the floor every run had
    key == "dt_floor" && v === nothing && return "legacy"
    # and dt_source not recorded (before 0.28.0): no source-aware bound
    key == "dt_source" && v === nothing && return "off"
    # and source_order not recorded (before 0.9.0): every run added its sources before the step
    key == "source_order" && v === nothing && return "pre"
    # and the point sources' footprints not recorded (before --source-spread): one cell each
    key == "source_spread" && v === nothing && return 1
    key == "source_areas" && return v === nothing ? Any[] : [string.(collect(a)) for a in v]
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
    # a checkpoint of the divergence guard (kind "stop"): one between two steps
    # with a finite state continues; the others are records of a broken state
    if get(info, "kind", "") == "stop"
        why = String(get(info, "stop_reason", ""))
        why in FO.CKPT_STOP_RESTARTABLE ||
            throw(ArgumentError("--restart: $(rs.path) holds the state a run was stopped at ($why: " *
                                "$(get(info, "stop_message", "no message"))) — kept for inspection, it cannot " *
                                "be continued; restart from an earlier checkpoint"))
        @info "Restart from a checkpoint written when the run was stopped ($why): give the options that " *
              "let it go on (a lower --dt-min, or none)"
    end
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
    _restart_check_mesh(rs, state, cell_perm; prepared_mesh_id = nothing)

The mesh as set up against the checkpoint's `/mesh_ref` (checkpoint design
§2.2): cell, edge and ghost-edge counts, cell order and permutation
(`perm_crc`), and `geometry_id` (cell ids, beds, areas, edges, sills, SGS
tables). Refuses (`ArgumentError`) any difference. A prepared mesh
(`_prepared_mesh_id`) other than the checkpoint run's is a warning only: the
geometry has been compared.
"""
function _restart_check_mesh(rs::_RestartSpec, state::FlowState, cell_perm::AbstractVector{<:Integer};
                             prepared_mesh_id = nothing)
    mr = rs.info["mesh_ref"]
    g = _geometry_id(state)
    now = Dict{String,Any}("n_cells" => length(state.cell_ids), "n_edges" => state.edges.n_edges,
                           "n_ghost" => length(state.ghost_edges),
                           "cell_order" => isempty(cell_perm) ? "file" : "spatial",
                           "perm_crc" => FO.crc_hex(FO.crc32c_array(Vector{Int64}(cell_perm))),
                           "geometry_id" => g.geometry_id)
    bad = [k for k in ("n_cells", "n_edges", "n_ghost", "cell_order", "perm_crc", "geometry_id")
           if haskey(mr, k) && string(mr[k]) != string(now[k])]
    if isempty(bad)
        pid = String(get(mr, "prepared_mesh_id", ""))
        isempty(pid) || prepared_mesh_id === nothing || pid == prepared_mesh_id ||
            @warn "Restart: the prepared mesh is not the checkpoint run's (prepared_mesh_id " *
                  "$(prepared_mesh_id[1:16])…, checkpoint $(pid[1:min(16, end)])…); the geometry is the same " *
                  "(geometry_id), so the continuation is expected to be unchanged"
        return nothing
    end
    throw(ArgumentError("--restart: the mesh is not the checkpoint's: " *
                        join(["$k $(now[k]) (checkpoint: $(mr[k]))" for k in bad], ", ") *
                        (("geometry_id" in bad && g.sgs_tables_crc != get(mr, "sgs_tables_crc", "")) ?
                         " — the SGS tables differ too" : "")))
end

"""
    _restart_check_run(rs, options, inputs) → Vector{Dict}

Every resolved option of the restarted run against the checkpoint run's, by
class (`RESTART_OPTION_CLASSES`), and the input files by content (SHA-256 of
each file, per flag; the start depth and the restart's own checkpoint left
out; an input file's class is its option's). Refuses (`ArgumentError`) the
changes the mode (`rs.mode`) does not allow, all listed: a continuation
allows the `:free` class only (`:mesh` is decided by `geometry_id`,
`:initial` by the checkpoint) and names `--restart-mode branch` when a
branch would allow the rest; a branch also allows `:numerics` (a warning),
`:scenario` (friction flagged as a physics change: a warning) and
`:statistics` (they restart at t0). Returns the allowed changes outside
`:free`, `:mesh` and `:initial` (`key`, `class`, `parent`, `child`,
`physics`), also kept in `rs.applied["changes"]` for the record.
"""
function _restart_check_run(rs::_RestartSpec, options::AbstractDict, inputs)
    allowed = RESTART_MODE_CLASSES[rs.mode]
    changes = _restart_option_changes(rs.info["run"]["options"], options)
    # the input files, per flag (a file-valued option's content)
    skip = ("--start-depth", "--restart")
    function per_flag(v)
        d = Dict{String,Vector{String}}()
        for (f, h) in v
            push!(get!(d, f, String[]), h)
        end
        foreach(sort!, values(d))
        return d
    end
    pin = per_flag([(String(a["flag"]), String(a["sha256"])) for a in rs.info["run"]["inputs"] if !(a["flag"] in skip)])
    cin = per_flag([(String(i.flag), String(i.sha256)) for i in inputs if !(i.flag in skip)])
    short(h) = isempty(h) ? "(missing)" : h[1:min(12, end)] * "…"
    for f in sort!(collect(union(keys(pin), keys(cin))))
        p = get(pin, f, String[]); c = get(cin, f, String[])
        p == c && continue
        push!(changes, (key = "input $f", class = _restart_option_class(get(_RESTART_INPUT_OPTION, f, "")),
                        parent = isempty(p) ? nothing : short.(p), child = isempty(c) ? nothing : short.(c)))
    end
    bad = filter(c -> !(c.class in allowed), changes)
    if !isempty(bad)
        msgs = ["$(c.key) ($(c.class)): $(_restart_show(c.parent)) → $(_restart_show(c.child))" for c in bad]
        branchable = rs.mode === :continuation &&
                     all(c -> c.class in RESTART_MODE_CLASSES[:branch], bad)
        some_branch = any(c -> c.class in (:scenario, :numerics, :statistics), bad)
        throw(ArgumentError(
            (rs.mode === :branch ?
                "--restart: a branch changes the scenario, numerics or statistics, not the model or mesh: " *
                "these differ from the checkpoint's run —\n  " :
                "--restart: a continuation runs the checkpoint's run on: these differ from it —\n  ") *
            join(msgs, "\n  ") *
            (branchable ? "\nTo run a scenario branch from the checkpoint (numerics, rain, sources, boundaries, " *
                          "friction or statistics changed), add --restart-mode branch." :
             some_branch && rs.mode === :continuation ?
                "\n(--restart-mode branch allows the scenario, numerics and statistics changes, not the others.)" :
                "")))
    end
    kept = filter(c -> !(c.class in (:free, :mesh, :initial)), changes)
    out = [Dict{String,Any}("key" => c.key, "class" => String(c.class), "parent" => c.parent,
                            "child" => c.child,
                            "physics" => c.key in RESTART_PHYSICS || c.key == "input --friction") for c in kept]
    rs.applied["changes"] = out
    rs.mode === :branch || return out
    show(c) = "$(c["key"]): $(_restart_show(c["parent"])) → $(_restart_show(c["child"]))"
    isempty(out) && @info "Restart (branch): no option or input differs from the checkpoint's run — the same as " *
                          "a continuation"
    num = filter(c -> c["class"] == "numerics", out)
    isempty(num) ||
        @warn "Restart (branch): numerics changed — the steps differ from the checkpoint run's from t0: " *
              join(show.(num), "; ")
    phy = filter(c -> c["physics"], out)
    isempty(phy) ||
        @warn "Restart (branch): friction changed (a physics change) from t0: " * join(show.(phy), "; ")
    scen = filter(c -> c["class"] == "scenario" && !c["physics"], out)
    isempty(scen) || @info "Restart (branch): scenario changed from t0: " * join(show.(scen), "; ")
    st = filter(c -> c["class"] == "statistics", out)
    isempty(st) ||
        @info "Restart (branch): statistics options changed — the statistics start again at t0: " *
              join(show.(st), "; ")
    return out
end

"""
    _restart_stats_reason(rs, snap) → String

Why the restarted output's statistics start at t0 (`""`: they continue the
parent's): the checkpoint's run wrote no output, a branch changed the
statistics options, or `--restart-stats reset`.
"""
function _restart_stats_reason(rs::_RestartSpec, snap::NamedTuple)
    _restart_parent_output(rs, snap) || return "no parent output"
    any(c -> c["class"] == "statistics", get(rs.applied, "changes", Any[])) &&
        return "statistics options changed"
    rs.stats === :reset && return "--restart-stats reset"
    return ""
end

"""
    _restart_input_offset(rs, sources, rainfall_rate, cell_area, rainfall) → Float64

The exact input of the event across a restart (checkpoint design §3.6):
`vol_added(t) = vol_added(t0) + I(t) − I(t0)` — the checkpoint's total at
t0, then the restarted run's sources since t0 (their clock the event's).
Returns the offset `vol_added(t0) − I(t0)` that `run_simulation!(…;
vol_added_offset)` adds to `I(t)`: exactly 0 in a continuation of a run
from t = 0 (the same sources give the same `I(t0)`), the difference of the
sources in a branch, and carried on by a continuation of a branch (its
checkpoint's `vol_added` holds it). A checkpoint without `vol_added`: 0 in a
continuation; in a branch the volume its steps applied stands in (a
warning).
"""
function _restart_input_offset(rs::_RestartSpec, sources, rainfall_rate::Float64, cell_area, rainfall)
    t0 = Float64(rs.info["t"])
    acc = rs.info["accounting"]
    v0 = get(acc, "vol_added", nothing)
    off = if v0 === nothing && rs.mode === :continuation
        0.0
    else
        if v0 === nothing
            @warn "Restart (branch): the checkpoint records no vol_added; the volume its steps applied " *
                  "(vol_applied) stands in for the input up to t0"
            v0 = acc["vol_applied"]
        end
        Float64(v0) - total_cumulative_input(sources, rainfall_rate, cell_area, t0; rainfall)
    end
    rs.applied["vol_added_offset"] = off
    return off
end

"""
    _restart_ghost_reset(rs, state) → Vector{Int}

The ghost edges whose boundary condition differs from the checkpoint's
(`FO.checkpoint_ghost_bc`): in a branch they start from t0 with no momentum
(`flux_prev` and `is_Q_flux` as a fresh set-up gives them). A checkpoint
without the record (before 0.16.2): every ghost edge, when the branch
changed a boundary option or file (a warning), else none. Always none in a
continuation.
"""
function _restart_ghost_reset(rs::_RestartSpec, state::FlowState)
    rs.mode === :branch || return Int[]
    bc = FO.checkpoint_ghost_bc(rs.path)
    n = length(state.ghost_edges)
    if bc === nothing
        changed = any(c -> c["key"] in RESTART_BOUNDARY ||
                           c["key"] in ("input --inflow-bci", "input --inflow-bdy", "input --bc-file"),
                      get(rs.applied, "changes", Any[]))
        changed &&
            @warn "Restart (branch): the checkpoint does not record its boundary conditions; the boundaries " *
                  "changed, so every ghost edge starts with no momentum"
        return changed ? collect(1:n) : Int[]
    end
    length(bc) == n ||
        throw(ArgumentError("--restart: the checkpoint records $(length(bc)) ghost edges' boundary conditions, " *
                            "the mesh has $n"))
    return [k for k in 1:n if bc[k] != UInt8(Int(state.ghost_cell_bc[k]))]
end

"""
    _restart_record!(output, rs, snap)

The restarted output's record of where it starts: `/run/restart`
(`FO.write_restart!`: the checkpoint and its `state_id`, the parent run's
`run_uuid`, t0, step0, `frame_count0` — the frames of the parent's output up
to t0 —, the mode, the statistics' start, the start values of the segment,
the overrides, a branch's changes (`changes`, `changed_classes`, the
ghost edges reset, the input offset) and the parent's run record) and
`/initial`, the state at t0 in file order (`source = restart`, attribute
`t`). After `_restart_restore!` (which decides the statistics and the ghost
edges).
"""
function _restart_record!(output::SimOutput, rs::_RestartSpec, snap::NamedTuple)
    info = rs.info
    acc = info["accounting"]
    o = _restart_parent_output(rs, snap) ? snap.output : nothing
    ap = rs.applied
    changes = get(ap, "changes", Any[])
    reason = get(ap, "statistics_reason", "")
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
        "statistics" => isempty(reason) ? "continued" : "from t0",
        "statistics_reason" => isempty(reason) ? nothing : reason,
        "restart_stats" => String(rs.stats),
        "changed_classes" => join(sort!(unique(String[c["class"] for c in changes])), ","),
        "physics_changed" => any(c -> c["physics"], changes),
        "groups_replaced" => join(rs.groups, ","),
        "groups_cleared" => join(rs.clear, ","),
        # the segment's start values (the event's totals at t0)
        "vol_initial_m3" => snap.vol_initial, "vol_domain0_m3" => sum(snap.volume),
        "vol_applied0_m3" => snap.vol_applied, "vol_removed0_m3" => snap.vol_removed,
        "vol_added0_m3" => get(acc, "vol_added", nothing),
        "clamp_total0_m3" => get(acc, "clamp_total", nothing))
    attrs["vol_added_offset_m3"] = get(ap, "vol_added_offset", 0.0)
    if rs.mode === :branch
        attrs["ghost_bc_changed"] = get(ap, "ghost_bc_changed", 0)
        attrs["ghost_momentum_zeroed"] = get(ap, "ghost_momentum_zeroed", 0)
    end
    FO.write_restart!(output.path, attrs; overrides = rs.overrides,
                      parent_run = FO.run_record(info["run"]), changes = FO._plain(changes))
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
schedule: frames then fall on the multiples of `output_interval` after t0
(`_interval_due`). The statistics start
with the state at t0 when `_restart_stats_reason` gives a reason (no parent
output, a branch's changed statistics options, `--restart-stats reset`).
A branch: the ghost edges whose boundary condition changed
(`_restart_ghost_reset`) keep the momentum of the fresh set-up (none).
"""
function _restart_restore!(rs::_RestartSpec, snap::NamedTuple, state::FlowState, output::SimOutput,
                           method::FlowMethod)
    reset = _restart_ghost_reset(rs, state)
    fresh = [(state.ghost_edges[k].flux_prev, state.ghost_edges[k].is_Q_flux) for k in reset]
    reason = _restart_stats_reason(rs, snap)
    rs.applied["statistics_reason"] = reason
    # statistics that start at t0: the checkpoint's are not restored (their
    # flood depth may not be this run's)
    snap_r = isempty(reason) || snap.output === nothing ? snap :
             merge(snap, (output = merge(snap.output, (stats = nothing,)),))
    resume = _restore_state!(state, output, snap_r)
    nz = 0
    for (k, (fp, q)) in zip(reset, fresh)
        g = state.ghost_edges[k]
        nz += g.flux_prev != 0.0
        g.flux_prev = fp
        g.is_Q_flux = q
    end
    if rs.mode === :branch
        rs.applied["ghost_bc_changed"] = length(reset)
        rs.applied["ghost_momentum_zeroed"] = nz
        isempty(reset) ||
            @info "Restart (branch): $(length(reset)) ghost edges have another boundary condition; they start " *
                  "with no momentum ($nz had some)"
    end
    output.frame_count = 0
    _restart_parent_output(rs, snap) || (output.last_write_t = snap.t)
    if !isempty(reason)
        output.last_stats_t = -Inf
        output.stats = nothing
        method isa SWEFlow ? _swe_velocity!(state) : _compute_velocity!(state)
        _stats_update!(output, state, snap.t)
        reason == "no parent output" || @info "Restart: the statistics start at t0 = $(snap.t) s ($reason)"
    end
    return resume
end
