# mesh/prepare/prepared_mesh.jl
# -----------------------------
# Fast start-up, stage B (2026-12): `initialise_flow_model` split in two.
#
#   prepare_mesh(mesh; …) → PreparedMesh      everything that depends on the
#                                             mesh alone (one cell order)
#   assemble_state(pm, method; …) → FlowState the run options: cheap O(n) /
#                                             O(edges) passes
#
# `initialise_flow_model(mesh, method; …)` is `assemble_state(prepare_mesh(…), …)`
# and gives the same state bit for bit as before the split (the frozen copy:
# surfacewater/reference_init.jl; test/test_prepare_mesh.jl). A PreparedMesh is
# plain arrays (one Dict: `adjacency`; the diamond table holds another), so
# that stage C can keep it in a file beside the mesh
# (projectinstructions/FloodA5_FastStartup_Design_2026-12.md §2).
#
# Included by FloodModel.jl after FlowState; the builders it calls live where
# they were (FloodModel.jl, boundaryinputs/boundary_conditions.jl,
# mesh/DiamondFlux.jl, surfacewater/swe_reference.jl).

"""
    PreparedMesh

The part of a model's initial state that depends on the mesh alone, in one
cell order (`prepare_mesh`; `assemble_state` makes the `FlowState`). Cells
are in the order of the mesh it was prepared from; `perm` records that
order's permutation of the file's cells (empty: the file's order, or not
known).

Cells: `cell_ids` (normalised IDs), `elevation` and `friction` (the mesh's
columns; `friction` empty if it has none), `cell_area`, `cell_lons`,
`cell_lats`, `cell_length` (ℓ = 4A/P, CFL), `boundary_mask`, `adj_matrix`
(max_neighbours × n), `wlsq_weights`, `cell_edge_index`, `mom_weights`,
`component` (connected-component label). `adjacency` is the normalised
`Dict` of neighbour IDs that `FlowState.adjacency` holds (the only Dict).

Edges (`edge_*`, EdgeList order, `cell_i < cell_j`): the geometry of
`EdgeList` without sills or fluxes; `edge_collinear_i/j` not oriented.

Ghost edges (`ghost_*`, in the order of the state's `ghost_edges`): cell,
width, L, outward normal and midpoint offset, the interior neighbour and its
distance under both `--open-boundary` rules (`_in`: normal, `_leg`: legacy),
`ghost_nodata` (the side faced a dropped nodata pixel: starts Closed), and
when the mesh has SGS face tables (`has_sgs`) the SGS slot, outflow slope and
sill (NaN: the cell's bed).

Optional parts (`prepare_mesh` keywords): `diamond_table` (`nothing` if not
built) and the SWE interior-face geometry `swe_*` (`has_swe`).
"""
struct PreparedMesh
    n_cells         :: Int
    max_neighbours  :: Int
    perm            :: Vector{Int}
    cell_ids        :: Vector{String}
    adjacency       :: Dict{String,Vector{String}}
    elevation       :: Vector{Float64}
    friction        :: Vector{Float64}
    cell_area       :: Vector{Float64}
    cell_lons       :: Vector{Float64}
    cell_lats       :: Vector{Float64}
    cell_length     :: Vector{Float64}
    boundary_mask   :: BitVector
    adj_matrix      :: Matrix{Int}
    wlsq_weights    :: Matrix{Float64}
    cell_edge_index :: Matrix{Int}
    mom_weights     :: Matrix{Float64}
    component       :: Vector{Int}
    # edges
    n_edges          :: Int
    edge_cell_i      :: Vector{Int}
    edge_cell_j      :: Vector{Int}
    edge_width       :: Vector{Float64}
    edge_L           :: Vector{Float64}
    edge_cos_theta   :: Vector{Float64}
    edge_collinear_i :: Vector{Int}
    edge_collinear_j :: Vector{Int}
    edge_skew_x      :: Vector{Float64}
    edge_skew_y      :: Vector{Float64}
    edge_dx_m        :: Vector{Float64}
    edge_dy_m        :: Vector{Float64}
    edge_nf_x        :: Vector{Float64}
    edge_nf_y        :: Vector{Float64}
    # ghost edges
    n_boundary      :: Int
    ghost_cell      :: Vector{Int}
    ghost_width     :: Vector{Float64}
    ghost_L         :: Vector{Float64}
    ghost_nx        :: Vector{Float64}
    ghost_ny        :: Vector{Float64}
    ghost_rx        :: Vector{Float64}
    ghost_ry        :: Vector{Float64}
    ghost_nb_in     :: Vector{Int}
    ghost_L_in      :: Vector{Float64}
    ghost_nb_leg    :: Vector{Int}
    ghost_L_leg     :: Vector{Float64}
    ghost_nodata    :: Vector{Bool}
    has_sgs         :: Bool
    ghost_sgs_slot  :: Vector{Int}
    ghost_sgs_slope :: Vector{Float64}
    ghost_sgs_sill  :: Vector{Float64}
    # optional
    diamond_table   :: Union{Nothing,DiamondFluxTable}
    has_swe         :: Bool
    swe_nx          :: Vector{Float64}
    swe_ny          :: Vector{Float64}
    swe_rxi         :: Vector{Float64}
    swe_ryi         :: Vector{Float64}
    swe_rxj         :: Vector{Float64}
    swe_ryj         :: Vector{Float64}
end

Base.length(pm::PreparedMesh) = pm.n_cells

# the ghost geometry in the layout `_assemble_ghost_edges` reads
_ghost_view(pm::PreparedMesh) =
    (cell = pm.ghost_cell, width = pm.ghost_width, L = pm.ghost_L, nx = pm.ghost_nx, ny = pm.ghost_ny,
     rx = pm.ghost_rx, ry = pm.ghost_ry, nb_in = pm.ghost_nb_in, L_in = pm.ghost_L_in,
     nb_leg = pm.ghost_nb_leg, L_leg = pm.ghost_L_leg, nodata = pm.ghost_nodata,
     sgs = pm.has_sgs, sgs_slot = pm.ghost_sgs_slot, sgs_slope = pm.ghost_sgs_slope,
     sgs_sill = pm.ghost_sgs_sill)

"""
    prepare_mesh(mesh; perm = Int[], diamond = true, swe = true) → PreparedMesh

Everything of the initial state that depends on `mesh` alone, in its cell
order (see `PreparedMesh`): cell IDs, areas (and, as before, the mesh's
`sgs_cell_area` column when it has none), adjacency, the edge and ghost-edge
geometry, connectivity, WLSQ and momentum weights, the per-cell CFL length;
the SGS ghost data when the mesh has face tables; the diamond face-flux table
(`diamond`) and the SWE face geometry (`swe`) when asked for. `perm` is
recorded as the permutation of the file's cells (`spatial_cell_order`).
"""
function prepare_mesh(mesh::A5Mesh; perm::Vector{Int} = Int[], diamond::Bool = true,
                      swe::Bool = true)::PreparedMesh
    n       = length(mesh)
    # Normalise cell IDs to 16-char zero-padded hex throughout — ensures
    # consistency between parquet-stored IDs (via pya5 u64_to_hex, may omit
    # leading zeros) and IDs returned by grid_disk_neighbours (always 16 chars).
    ids     = [_norm_cell_id(c.id) for c in mesh.cells]
    id_idx  = Dict{String,Int}(ids[i] => i for i in 1:n)

    # ── Elevation ──────────────────────────────────────────────────────────
    elevations = if haskey(mesh.static_vars, "elevation")
        copy(mesh.static_vars["elevation"])
    else
        @warn "No elevation data — all cells at z=0. Use --dem before running."
        zeros(Float64, n)
    end
    nan_elev_idx = findall(isnan, elevations)
    if !isempty(nan_elev_idx)
        @warn "$(length(nan_elev_idx)) cells have NaN elevation and will be hydraulically inert (no flux on any adjacent edge). Indices: $(nan_elev_idx[1:min(10,end)])"
    end
    friction = haskey(mesh.static_vars, "friction") ? copy(mesh.static_vars["friction"]) : Float64[]

    # ── Cell areas ─────────────────────────────────────────────────────────
    # Always recomputed from the polygons rather than trusting the parquet
    # value (the Python bridge's "cell_area" column may be approximate); SGS
    # builds store "sgs_cell_area" computed the same way in build_sgs_tables!,
    # consistent with the tables, and that is kept.
    areas = if haskey(mesh.static_vars, "sgs_cell_area")
        copy(mesh.static_vars["sgs_cell_area"])
    else
        [_polygon_area_m2(c.boundary) for c in mesh.cells]
    end
    # Persist cell areas into static_vars so they are written into the parquet
    # on --meshout and available without recomputation on --meshload.
    # "sgs_cell_area" is the canonical key; for non-SGS meshes we write it
    # here so downstream tools (and the parquet) always have a cell_area column.
    if !haskey(mesh.static_vars, "sgs_cell_area")
        mesh.static_vars["sgs_cell_area"] = copy(areas)
    end
    n_nan_area = count(isnan, areas)
    n_zero_area = count(a -> a <= 0.0, areas)
    @info "Cell areas: min=$(round(minimum(areas), sigdigits=4)) max=$(round(maximum(areas), sigdigits=4)) " *
          "mean=$(round(sum(areas)/length(areas), sigdigits=4)) NaN=$n_nan_area zero/small=$n_zero_area"
    if n_nan_area > 0 || n_zero_area > 0
        @warn "Cell area problems detected — NaN or near-zero areas will cause NaN/Inf volumes"
    end

    # ── Adjacency ───────────────────────────────────────────────────────────
    # Prefer adjacency pre-computed during mesh generation and stored in the
    # parquet (mesh.adjacency). If absent (old parquets), fall back to the
    # shared-vertex method computed from boundary geometry.
    t0  = time()
    adj = if !isempty(mesh.adjacency)
        @info "Using pre-computed adjacency from mesh parquet..."
        norm = _norm_cell_id
        Dict{String,Vector{String}}(
            norm(k) => [norm(nb) for nb in v]
            for (k, v) in mesh.adjacency
        )
    else
        @info "No adjacency in parquet — computing via shared-vertex detection..."
        _build_adjacency_shared_vertices(mesh)
    end
    @info "  Adjacency ready in $(round(time()-t0, digits=1))s ($(length(adj)) cells)"

    # max_nb: the maximum number of neighbours any cell in this mesh has — a
    # storage CEILING (sizes adj_matrix/wlsq_weights/mom_weights/
    # cell_edge_index), not a claim every cell has this many neighbours;
    # cells with fewer leave the extra slots zero. See FlowState.max_neighbours.
    max_nb     = isempty(adj) ? N_SIDES : maximum(length(v) for v in values(adj))
    adj_matrix = zeros(Int, max_nb, n)
    _build_adjacency_matrix!(adj_matrix, mesh.cells, id_idx, adj)

    # ── Edges ───────────────────────────────────────────────────────────────
    @info "Building edge list..."
    t1 = time()
    edges = _build_edge_geometry(mesh.cells, id_idx, adj, areas)
    @info "  Edge list built in $(round(time()-t1, digits=1))s"
    component = _check_mesh_connectivity(edges, n)

    # ── Ghost edges (domain boundary) ───────────────────────────────────────
    # The sides a raster-aligned Cartesian mesh records as having faced a
    # dropped nodata pixel (0.11.0, static_vars["nodata_sides"]) start Closed.
    @info "Building ghost edges (boundary geometry)..."
    t_ghost = time()
    g = _build_ghost_geometry(mesh.cells, adj, id_idx, edges, _ghost_sgs_arrays(mesh);
                              nodata_sides = get(mesh.static_vars, "nodata_sides", nothing))
    @info "  Ghost edges built in $(round(time() - t_ghost, digits = 1))s"

    lons = [c.center_lon for c in mesh.cells]
    lats = [c.center_lat for c in mesh.cells]

    # ── WLSQ gradient weights (static geometry, one 2×2 solve per cell) ─────
    wlsq_weights = zeros(Float64, 2*max_nb, n)
    t_wlsq = time()
    _build_wlsq_weights!(wlsq_weights, adj_matrix, lons, lats)
    n_degenerate = count(i -> all(==(0.0), view(wlsq_weights, :, i)), 1:n)
    n_valid = n - n_degenerate
    @info "WLSQ gradient weights built in $(round(time()-t_wlsq, digits=3))s — " *
          "$n_valid/$n cells with a valid 2D gradient stencil" *
          (n_degenerate > 0 ?
           "; $n_degenerate cells underdetermined or geometrically degenerate (gradient correction is a no-op there)" :
           "")

    # ── Cell-vector momentum: slot → edge index and projection weights ─────
    cell_edge_index = zeros(Int, max_nb, n)
    mom_weights     = zeros(Float64, 2*max_nb, n)
    t_mom = time()
    _build_cell_edge_index!(cell_edge_index, adj_matrix, edges, n)
    _build_mom_weights!(mom_weights, cell_edge_index, edges, n)
    n_mom_degen = count(i -> all(==(0.0), view(mom_weights, :, i)), 1:n)
    @info "Cell-vector momentum weights built in $(round(time()-t_mom, digits=3))s — " *
          "$(n - n_mom_degen)/$n cells with a valid 2D momentum stencil"

    # ── Per-cell CFL length ℓ_i = 4A_i/P_i (WP2, cfl_mode = :local) ───────
    # P_i sums the cell's interior faces and its ghost (domain-edge) faces.
    perimeter = zeros(Float64, n)
    for e in 1:edges.n_edges
        w = edges.width[e]
        isfinite(w) || continue
        perimeter[edges.cell_i[e]] += w
        perimeter[edges.cell_j[e]] += w
    end
    for k in eachindex(g.cell)
        w = g.width[k]
        isfinite(w) && (perimeter[g.cell[k]] += w)
    end
    cell_length = [perimeter[i] > 0.0 ? 4.0 * areas[i] / perimeter[i] : sqrt(areas[i])
                   for i in 1:n]

    # ── Diamond face-flux table (Phase C; mesh/DiamondFlux.jl) ─────────────
    diamond_table = if diamond
        t_dia = time()
        dt_table = build_diamond_flux_table(mesh.cells, edges)
        @info "Diamond flux table built in $(round(time()-t_dia, digits=3))s"
        dt_table
    else
        nothing
    end

    # ── SWE interior-face geometry (R1, surfacewater/swe_reference.jl) ─────
    sf = swe ? _swe_face_geometry(mesh.cells, edges) :
               (nx = Float64[], ny = Float64[], rxi = Float64[], ryi = Float64[], rxj = Float64[], ryj = Float64[])

    return PreparedMesh(n, max_nb, perm, ids, adj, elevations, friction, areas, lons, lats,
                        cell_length, g.boundary_mask, adj_matrix, wlsq_weights, cell_edge_index,
                        mom_weights, component,
                        edges.n_edges, edges.cell_i, edges.cell_j, edges.width, edges.L,
                        edges.cos_theta, edges.collinear_i, edges.collinear_j, edges.skew_x,
                        edges.skew_y, edges.dx_m, edges.dy_m, edges.nf_x, edges.nf_y,
                        g.n_boundary, g.cell, g.width, g.L, g.nx, g.ny, g.rx, g.ry,
                        g.nb_in, g.L_in, g.nb_leg, g.L_leg, g.nodata,
                        g.sgs, g.sgs_slot, g.sgs_slope, g.sgs_sill,
                        diamond_table, swe, sf.nx, sf.ny, sf.rxi, sf.ryi, sf.rxj, sf.ryj)
end

"""
    _check_init_options(method; options…)

The argument checks of `initialise_flow_model` / `assemble_state`
(ArgumentError on a bad option or combination).
"""
function _check_init_options(method::FlowMethod; q_centre_mode::Symbol, momentum_model::Symbol,
                             face_flux_method::Symbol, friction_model::Symbol, limiter::Symbol,
                             cfl_mode::Symbol, eta_filter::Float64, momentum_damping::Float64,
                             momentum_damping_scale::Symbol, gradient_correction::Bool,
                             open_boundary::Symbol, friction_face::Symbol)
    friction_face in (:harmonic, :legacy) ||
        throw(ArgumentError("friction_face must be :harmonic or :legacy (got :$friction_face)"))
    friction_model in (:component, :vector) ||
        throw(ArgumentError("friction_model must be :component or :vector (got :$friction_model)"))
    momentum_model in (:edge, :cell, :blend) ||
        throw(ArgumentError("momentum_model must be :edge, :cell or :blend (got :$momentum_model)"))
    limiter in (:legacy, :positivity, :hybrid) ||
        throw(ArgumentError("limiter must be :legacy, :positivity or :hybrid (got :$limiter)"))
    cfl_mode in (:legacy, :local) ||
        throw(ArgumentError("cfl_mode must be :legacy or :local (got :$cfl_mode)"))
    q_centre_mode in (:legacy, :oriented, :consistent) ||
        throw(ArgumentError("q_centre_mode must be :legacy, :oriented or :consistent (got :$q_centre_mode)"))
    open_boundary in (:normal, :legacy) ||
        throw(ArgumentError("open_boundary must be :normal or :legacy (got :$open_boundary)"))
    (isfinite(eta_filter) && eta_filter >= 0.0) ||
        throw(ArgumentError("eta_filter must be ≥ 0 (got $eta_filter)"))
    eta_filter > 0.0 && method isa SGSFlow &&
        throw(ArgumentError("the η filter (--eta-filter) is implemented for standard flow only"))
    (isfinite(momentum_damping) && momentum_damping >= 0.0) ||
        throw(ArgumentError("momentum_damping must be ≥ 0 (got $momentum_damping)"))
    momentum_damping_scale in (:wave, :flow) ||
        throw(ArgumentError("momentum_damping_scale must be :wave or :flow (got :$momentum_damping_scale)"))
    if momentum_damping > 0.0
        method isa SGSFlow &&
            throw(ArgumentError("momentum damping (--momentum-damping) is implemented for standard flow only"))
        (gradient_correction && face_flux_method in (:diamond, :diamond_wetdry)) ||
            throw(ArgumentError("momentum damping needs the diamond face gradient " *
                                "(--gradient-correction on --face-flux-method diamond|diamond-wetdry)"))
        momentum_model === :edge ||
            throw(ArgumentError("momentum damping acts on edge momentum (--momentum-model edge)"))
        friction_model === :vector ||
            throw(ArgumentError("momentum damping needs --friction-model vector (cell vectors every step)"))
    end
    face_flux_method in (:legacy, :diamond, :diamond_wetdry) ||
        throw(ArgumentError("face_flux_method must be :legacy, :diamond or :diamond_wetdry (got :$face_flux_method)"))
    return nothing
end

"""
    _check_sgs_layout(mesh)

Error unless the mesh holds SGS tables of layout 4 (0.8.0) or 5 (crossing
points, which only `--sgs-mom-inflow crossing` reads: `_check_sgs_crossing_mesh`).
"""
function _check_sgs_layout(mesh::AnyMesh)
    haskey(mesh.array_vars, "sgs_elev_bins") ||
        error("SGS tables not found in mesh — call build_sgs_tables! first.")
    # WP3 (2026-10): tables built before the fix store edge curves and
    # sills in grid_disk order, which does not match the neighbour list
    # for most cells (wrong neighbour's sill/R-A curve). Refuse them.
    # Layout 3 (0.7.0): one face table per face (flow area, wetted width,
    # conveyance integral on the face's own levels). Older tables hold
    # per-cell edge curves that stop at the cell's highest DEM sample
    # (layout 2) or are in the wrong slot order (no layout): refused.
    # Layout 4 (0.8.0): DEM sampled at pixel centres (layout 3 tables are
    # half a pixel off) and the critical integral face_C. Refused below 4.
    layout = haskey(mesh.static_vars, "sgs_layout") ? Float64(first(mesh.static_vars["sgs_layout"])) : 1.0
    if layout < 4 || !haskey(mesh.array_vars, "sgs_face_C")
        error("This mesh's SGS tables are layout $(round(Int, layout)); FloodA5 ≥ 0.8.0 " *
              "needs layout 4 (DEM sampled at pixel centres; critical-flow tables). " *
              "Rebuild the SGS tables: --meshgen … --flow-model sgs --mesh-only " *
              "(or build_sgs_tables!). Results of older tables: tags v0.6.0 / v0.7.1, " *
              "cases/expected/v0.6.0/ and v0.7.1/.")
    end
    return nothing
end

"""
    sgs_flow_tables(mesh, pm) → (Vector{SGSTable}, sill_matrix)

The SGS tables of every cell of `mesh` (in its cell order, that of `pm`) and
the face sills by adjacency slot (`sgs_edge_sills`; without it, the lower of
the two cells' lowest ground, with a warning) — what `assemble_state` takes
for an `SGSFlow` state. Refuses tables older than layout 4.
"""
function sgs_flow_tables(mesh::AnyMesh, pm::PreparedMesh)
    _check_sgs_layout(mesh)
    @info "Loading SGS tables from mesh array_vars..."
    n = pm.n_cells
    tables = [sgs_table(mesh, i) for i in 1:n]
    sill_matrix = if haskey(mesh.array_vars, "sgs_edge_sills")
        copy(mesh.array_vars["sgs_edge_sills"])
    else
        @warn "sgs_edge_sills not found — using cell z_min fallback."
        z_mins = get(mesh.static_vars, "sgs_z_min", pm.elevation)
        max_nb = pm.max_neighbours
        sm = fill(NaN, max_nb, n)
        for i in 1:n, slot in 1:max_nb
            j = pm.adj_matrix[slot, i]
            j == 0 && continue
            sm[slot, i] = min(z_mins[i], z_mins[j])
        end
        sm
    end
    return tables, sill_matrix
end

"""
    _cell_manning_n(friction, n, manning_n) → Vector{Float64}

`cell_manning_n` on a friction column (`nothing` or empty: none).
"""
function _cell_manning_n(fr::Union{Nothing,AbstractVector}, n::Int, manning_n::Float64)
    n_vec = fill(manning_n, n)
    (fr === nothing || isempty(fr)) && return n_vec
    for i in eachindex(n_vec)
        isfinite(fr[i]) && fr[i] > 0.0 && (n_vec[i] = fr[i])
    end
    return n_vec
end

"""
    assemble_state(pm, method = StandardFlow(); manning_n = 0.03, friction = pm.friction,
                   sgs_tables = SGSTable[], sgs_edge_sills = nothing, share = false,
                   options…) → FlowState

The model's initial state from a `PreparedMesh`: the passes that depend on
the run's options, each O(n) or O(edges) — Manning's n per cell (the
`friction` column where finite and > 0, else `manning_n`), the edge sills
(bed or, for `SGSFlow`, `sgs_edge_sills` by slot), the Q-centring partners'
orientation (`q_centre_mode ≠ :legacy`), the ghost edges (sills, the
interior neighbour of `open_boundary`, SGS slots and slopes, BCs: ZeroGradient,
Closed where a side faced dropped nodata), the diamond table when
`face_flux_method` needs it, the SWE arrays for `SWEFlow`, the SGS momentum
arrays for `sgs_momentum` ≠ `:none` (`SGSFlow` only; the mesh prepared with
`swe = true` for its face geometry), zeros for the
water and the fluxes. The options are `initialise_flow_model`'s (same
defaults), without the friction raster (sample it onto the mesh before
`prepare_mesh`, or pass the column as `friction`).

`SGSFlow` needs `sgs_tables` and `sgs_edge_sills` (`sgs_flow_tables`) and a
mesh prepared with its SGS tables.

With `share = true` the state takes `pm`'s arrays over rather than copies
of them (`pm` must not be used again; `initialise_flow_model` does this).
"""
function assemble_state(pm::PreparedMesh,
                        method::FlowMethod = StandardFlow();
                        manning_n                 :: Float64 = 0.03,
                        friction                  :: Union{Nothing,AbstractVector} = pm.friction,
                        sgs_tables                :: Vector{SGSTable} = SGSTable[],
                        sgs_edge_sills            :: Union{Nothing,Matrix{Float64}} = nothing,
                        q_centre_theta            :: Float64 = 0.9,
                        q_centre_mode             :: Symbol  = :legacy,
                        gradient_correction       :: Bool    = false,
                        gradient_correction_alpha :: Float64 = 1.0,
                        momentum_model            :: Symbol  = :edge,
                        face_flux_method          :: Symbol  = :legacy,
                        friction_model            :: Symbol  = :component,
                        limiter                   :: Symbol  = :legacy,
                        cfl_mode                  :: Symbol  = :legacy,
                        eta_filter                :: Float64 = 0.0,
                        momentum_damping          :: Float64 = 0.0,
                        momentum_damping_scale    :: Symbol  = :wave,
                        swe_order                 :: Int     = 2,
                        swe_viscosity             :: Float64 = 0.0,
                        swe_open_inflow           :: Bool    = false,
                        open_boundary             :: Symbol  = :legacy,
                        friction_face             :: Symbol  = :legacy,
                        sgs_momentum              :: Symbol  = :none,
                        share                     :: Bool    = false)::FlowState
    _check_init_options(method; q_centre_mode, momentum_model, face_flux_method, friction_model,
                        limiter, cfl_mode, eta_filter, momentum_damping, momentum_damping_scale,
                        gradient_correction, open_boundary, friction_face)
    method isa SWEFlow && _check_swe_options(swe_order, swe_viscosity)
    _check_sgs_momentum(sgs_momentum)
    sgs_momentum === :none || method isa SGSFlow ||
        throw(ArgumentError("sgs_momentum :$sgs_momentum needs the SGS flow model (--flow-model sgs)"))
    sgs_momentum === :none || pm.has_swe ||
        error("sgs_momentum :$sgs_momentum needs the face geometry: prepare_mesh(…; swe = true)")
    cp(x) = share ? x : copy(x)
    n      = pm.n_cells
    max_nb = pm.max_neighbours
    use_diamond = face_flux_method in (:diamond, :diamond_wetdry)
    use_diamond && pm.diamond_table === nothing &&
        error("face_flux_method :$face_flux_method needs the diamond table: prepare_mesh(…; diamond = true)")
    method isa SWEFlow && !pm.has_swe &&
        error("SWEFlow needs the SWE face geometry: prepare_mesh(…; swe = true)")

    elevations = copy(pm.elevation)
    n_vec      = _cell_manning_n(friction, n, manning_n)

    # ── SGS tables ─────────────────────────────────────────────────────────
    sill_matrix = nothing
    if method isa SGSFlow
        isempty(sgs_tables) &&
            error("SGS tables not found in mesh — call build_sgs_tables! first.")
        length(sgs_tables) == n ||
            error("$(length(sgs_tables)) SGS tables for $n cells")
        sill_matrix = sgs_edge_sills
    else
        sgs_tables = SGSTable[]
    end

    # ── Edge list: the prepared geometry, the sills, zero fluxes ───────────
    ne    = pm.n_edges
    sills = _edge_sills(pm.edge_cell_i, pm.edge_cell_j, pm.adj_matrix, sill_matrix, elevations)
    edges = EdgeList(ne, cp(pm.edge_cell_i), cp(pm.edge_cell_j), cp(pm.edge_width), cp(pm.edge_L),
                     cp(pm.edge_cos_theta), sills, zeros(Float64, ne), zeros(Float64, ne),
                     copy(pm.edge_collinear_i), copy(pm.edge_collinear_j),   # oriented below
                     cp(pm.edge_skew_x), cp(pm.edge_skew_y), cp(pm.edge_dx_m), cp(pm.edge_dy_m),
                     cp(pm.edge_nf_x), cp(pm.edge_nf_y))
    if q_centre_mode !== :legacy
        n_rev = _orient_collinear!(edges)
        @info "  Q-centring partners oriented: $(n_rev) reversed"
    end
    adj_matrix = cp(pm.adj_matrix)

    # ── WP0 (2026-10): SGS slot-table consistency check ─────────────────────
    # step_sgs! looks up each edge's SGS face table by adjacency slot; fail
    # loudly here rather than compute with the wrong table at run time.
    if method isa SGSFlow
        n_slot_cols = length(sgs_tables[1].face_z0)
        if max_nb > n_slot_cols
            error("SGS tables have $n_slot_cols edge-slot columns but this mesh " *
                  "has cells with up to $max_nb neighbours. SGS is not yet " *
                  "generalised beyond $n_slot_cols neighbours (see " *
                  "build_sgs_tables!); use --flow-model standard on this mesh.")
        end
        n_missing = 0
        for e in 1:ne
            ci = edges.cell_i[e]; cj = edges.cell_j[e]
            found_i = any(s -> adj_matrix[s, ci] == cj, 1:max_nb)
            found_j = any(s -> adj_matrix[s, cj] == ci, 1:max_nb)
            (found_i && found_j) || (n_missing += 1)
        end
        n_missing > 0 &&
            @warn "SGS: $n_missing edge(s) have no matching adjacency slot on one " *
                  "side — those edges will use slot 1's SGS edge curve. This " *
                  "indicates an asymmetric adjacency list; check the mesh."
    end

    # ── Ghost edges: sills, the open-boundary rule's neighbour, BCs ────────
    # default BC ZeroGradient (open outflow) unless overridden by the caller
    # (--closed-boundaries, --bc-file); nodata-facing sides Closed (0.11.0).
    ghost_edges, ghost_cell_bc =
        _assemble_ghost_edges(_ghost_view(pm), elevations, method isa SGSFlow, ZeroGradient;
                              inward = open_boundary === :normal, n_boundary = pm.n_boundary)

    diamond_table = use_diamond ? (share ? pm.diamond_table : _copy_fields(pm.diamond_table)) : nothing

    state = FlowState(
        cp(pm.cell_ids),
        zeros(Float64, n),
        zeros(Float64, n),         # volume
        zeros(Float64, n),
        zeros(Float64, n),
        zeros(Float64, n),
        elevations,
        n_vec,
        cp(pm.cell_area),
        cp(pm.cell_lons),
        cp(pm.cell_lats),
        share ? pm.adjacency : _copy_adjacency(pm.adjacency),
        adj_matrix,
        edges,
        sgs_tables,
        cp(pm.boundary_mask),
        ghost_edges,
        ghost_cell_bc,
        0.0,       # vol_removed
        zeros(Float64, 2, n),      # grad_wse (recomputed every step)
        cp(pm.wlsq_weights),
        q_centre_theta,
        gradient_correction,
        gradient_correction_alpha,
        zeros(Float64, n),         # qvec_u
        zeros(Float64, n),         # qvec_v
        cp(pm.cell_edge_index),
        cp(pm.mom_weights),
        momentum_model,
        face_flux_method,
        diamond_table,
        max_nb,    # max_neighbours — mesh-derived, see this field's docstring
        friction_model,
        limiter,
        cfl_mode,
        cp(pm.cell_length),
        q_centre_mode,
        StepWorkspace(),
        eta_filter,
        momentum_damping,
        momentum_damping_scale,
        nothing,
        open_boundary,
        friction_face,
    )
    # R1: the shallow-water reference solver's geometry and work arrays
    if method isa SWEFlow
        faces = (nx = cp(pm.swe_nx), ny = cp(pm.swe_ny), rxi = cp(pm.swe_rxi), ryi = cp(pm.swe_ryi),
                 rxj = cp(pm.swe_rxj), ryj = cp(pm.swe_ryj))
        state.swe = _swe_work(faces, state; order = swe_order, visc_ce = swe_viscosity,
                              open_inflow = swe_open_inflow)
    end
    # Track M: the SGS momentum terms (surfacewater/sgs_momentum.jl)
    if sgs_momentum !== :none
        faces = (nx = cp(pm.swe_nx), ny = cp(pm.swe_ny), rxi = cp(pm.swe_rxi), ryi = cp(pm.swe_ryi),
                 rxj = cp(pm.swe_rxj), ryj = cp(pm.swe_ryj))
        state.sgs_mom = _sgs_mom_work(faces, state, sgs_momentum)
    end
    return state
end

# Copies that keep a Dict's iteration order (`deepcopy` re-inserts the keys,
# which can reorder them; the state digests compare Dicts in iteration order)
function _copy_adjacency(d::Dict{String,Vector{String}})
    c = copy(d)
    for (k, v) in d
        c[k] = copy(v)
    end
    return c
end
# a struct with each field copied (one level: a DiamondFluxTable's arrays and
# its vertex Dict; the immutable VertexRecords are shared)
_copy_fields(x::T) where {T} = T((copy(getfield(x, f)) for f in fieldnames(T))...)
