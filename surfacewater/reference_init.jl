# surfacewater/reference_init.jl
# -------------------------------
# Frozen copy of `initialise_flow_model` as it was before the split into
# `prepare_mesh` / `assemble_state` (fast start-up stage B, 2026-12; main @
# 91ac3bb, 0.13.3), with the builders the split changed: `_build_edge_list`
# (sills now computed apart from the geometry), `_build_ghost_edges` (geometry
# apart from sills and BCs) and `_build_swe_work` (face geometry apart from
# the boundary arrays), and `cell_manning_n`. Kept as the reference that the
# live start-up must match bit for bit — see test/test_prepare_mesh.jl. Do not
# optimise these; change them only together with a deliberate, documented
# change of the initial state. The builders the split did not change
# (adjacency matrix, WLSQ and momentum weights, cell → edge index, the diamond
# table, the SGS boundary slopes, …) are called live.

"""
    reference_initialise_flow_model(mesh, method; kwargs...) → FlowState

The frozen `initialise_flow_model` (see the file header): same keywords.
"""
function reference_initialise_flow_model(mesh::A5Mesh,
                                method::FlowMethod = StandardFlow();
                                manning_n::Float64 = 0.03,
                                friction_raster    = nothing,
                                q_centre_theta            :: Float64 = 0.9,
                                q_centre_mode      :: Symbol  = :legacy,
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
                                friction_sampling         :: Symbol  = :centroid,
                                friction_epsg             :: Union{Integer,Nothing} = nothing,
                                friction_face             :: Symbol  = :legacy)::FlowState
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
    n       = length(mesh)
    # Normalise cell IDs to 16-char zero-padded hex throughout — ensures
    # consistency between parquet-stored IDs (via pya5 u64_to_hex, may omit
    # leading zeros) and IDs returned by grid_disk_neighbours (always 16 chars).
    _norm_id(id) = _norm_cell_id(id)
    ids     = [_norm_id(c.id) for c in mesh.cells]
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

    # ── Manning's n ────────────────────────────────────────────────────────
    # A friction raster (sampled now, into the mesh's `friction` column) or
    # the mesh's own column; where neither gives a finite n > 0, the global n.
    if friction_raster !== nothing
        sample_friction!(mesh, friction_raster; sampling = friction_sampling, epsg = friction_epsg)
    end
    n_vec = _ref_cell_manning_n(mesh, manning_n)

    # ── Cell areas ─────────────────────────────────────────────────────────
    # Always recompute cell areas from polygon boundaries rather than trusting
    # the parquet value. The Python bridge stores a "cell_area" column but it
    # may reflect a total-AOI or approximate value rather than the exact geodetic
    # area of each individual pentagon. _polygon_area_m2 is fast (< 1ms for
    # typical mesh sizes) and guarantees correctness.
    # SGS builds store "sgs_cell_area" computed the same way during build_sgs_tables!
    # so we keep that path as it is already correct and consistent with the tables.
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

    # ── Debug: cell area sanity check ──────────────────────────────────────
    n_nan_area = count(isnan, areas)
    n_zero_area = count(a -> a <= 0.0, areas)
    @info "Cell areas: min=$(round(minimum(areas), sigdigits=4)) max=$(round(maximum(areas), sigdigits=4)) " *
          "mean=$(round(sum(areas)/length(areas), sigdigits=4)) NaN=$n_nan_area zero/small=$n_zero_area"
    if n_nan_area > 0 || n_zero_area > 0
        @warn "Cell area problems detected — NaN or near-zero areas will cause NaN/Inf volumes"
    end

    # ── Adjacency ───────────────────────────────────────────────────────────
    # Prefer adjacency pre-computed during mesh generation and stored in the
    # parquet (mesh.adjacency).  If absent (old parquets), fall back to the
    # shared-vertex method computed from boundary geometry — which is
    # geometrically exact and does not call pya5 at all.
    t0  = time()
    adj = if !isempty(mesh.adjacency)
        @info "Using pre-computed adjacency from mesh parquet..."
        # Normalise keys to match ids (16-char zero-padded hex)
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
    # cell_edge_index below), not a claim every cell has this many
    # neighbours. Historically hardcoded to 5 (A5's pentagon valence); now
    # derived directly from the adjacency just computed above, so a
    # non-pentagonal backend (Cartesian: max 4; a future mixed hex/pentagon
    # or hex/quad tiling such as IGEO7/HEALPix: max 6+) sizes everything
    # correctly with no change to this function. Cells with fewer
    # neighbours (boundary cells, or genuine lower-valence interior cells on
    # a mixed tiling) simply leave the extra slots zero-padded — exactly as
    # A5 boundary cells already do today. See FlowState.max_neighbours.
    max_nb     = isempty(adj) ? N_SIDES : maximum(length(v) for v in values(adj))
    adj_matrix = zeros(Int, max_nb, n)

    _build_adjacency_matrix!(adj_matrix, mesh.cells, id_idx, adj)

    # ── SGS tables ─────────────────────────────────────────────────────────
    sgs_tables  = SGSTable[]
    sill_matrix = nothing   # will be set below for SGS runs

    if method isa SGSFlow
        haskey(mesh.array_vars, "sgs_elev_bins") ||
            error("SGS tables not found in mesh — call build_sgs_tables! first.")
        @info "Loading SGS tables from mesh array_vars..."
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
        sgs_tables = [sgs_table(mesh, i) for i in 1:n]

        if haskey(mesh.array_vars, "sgs_edge_sills")
            sill_matrix = copy(mesh.array_vars["sgs_edge_sills"])
        else
            @warn "sgs_edge_sills not found — using cell z_min fallback."
            z_mins = get(mesh.static_vars, "sgs_z_min", elevations)
            sill_matrix = fill(NaN, max_nb, n)
            for i in 1:n, slot in 1:max_nb
                j = adj_matrix[slot, i]
                j == 0 && continue
                sill_matrix[slot, i] = min(z_mins[i], z_mins[j])
            end
        end
    end

    # ── Edge list ───────────────────────────────────────────────────────────
    @info "Building edge list..."
    t1 = time()
    edges = _ref_build_edge_list(mesh.cells, id_idx, adj, areas,
                              sill_matrix, elevations)
    @info "  Edge list built in $(round(time()-t1, digits=1))s"
    if q_centre_mode !== :legacy
        n_rev = _orient_collinear!(edges)
        @info "  Q-centring partners oriented: $(n_rev) reversed"
    end

    # Check graph connectivity -- warn if mesh has isolated components
    _check_mesh_connectivity(edges, n)

    # ── WP0 (2026-10): SGS slot-table consistency check ─────────────────────
    # step_sgs! looks up each edge's SGS edge curve by adjacency slot. The
    # per-cell SGS edge curves currently have a fixed number of slot columns
    # (5, A5-specific — see build_sgs_tables!), and _adjacency_slot used to
    # return slot 1 silently when a neighbour was not found. Fail loudly here
    # instead of computing with the wrong curve at run time.
    if method isa SGSFlow && !isempty(sgs_tables)
        n_slot_cols = length(sgs_tables[1].face_z0)
        if max_nb > n_slot_cols
            error("SGS tables have $n_slot_cols edge-slot columns but this mesh " *
                  "has cells with up to $max_nb neighbours. SGS is not yet " *
                  "generalised beyond $n_slot_cols neighbours (see " *
                  "build_sgs_tables!); use --flow-model standard on this mesh.")
        end
        n_missing = 0
        for e in 1:edges.n_edges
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

    # ── Ghost edges for open/closed boundary conditions ─────────────────────
    # Boundary cells are those with fewer than max_nb neighbours.  Ghost edges
    # are pre-computed once here so the per-step Phase E boundary flux loop
    # has all geometry ready without recomputation.
    # default_bc is ZeroGradient (open outflow) unless overridden by the caller
    # (e.g. via --closed-boundaries or a --bc-file). The sides a raster-aligned
    # Cartesian mesh records as having faced a dropped nodata pixel (0.11.0,
    # static_vars["nodata_sides"]) start Closed.
    # The boundary inputs includes are loaded after InjectionPoint/RainPoint
    # are defined; _build_ghost_edges is defined in boundary_conditions.jl.
    @info "Building ghost edges (boundary BCs)..."
    t_ghost = time()
    boundary_mask, ghost_edges, ghost_cell_bc =
        _ref_build_ghost_edges(mesh.cells, adj, id_idx, edges,
                           elevations, sgs_tables, max_nb, ZeroGradient;
                           inward = open_boundary === :normal,
                           nodata_sides = get(mesh.static_vars, "nodata_sides", nothing))
    @info "  Ghost edges built in $(round(time() - t_ghost, digits = 1))s"

    volumes = zeros(Float64, n)

    lons = [c.center_lon for c in mesh.cells]
    lats = [c.center_lat for c in mesh.cells]

    # ── Non-orthogonal gradient correction scratch storage ───────────────────
    # grad_wse is recomputed every step by _compute_wse_gradients!.
    # Allocated here as a zero placeholder; safe on the first step because
    # step_standard!/step_sgs! call _compute_wse_gradients! before the flux
    # loop, so the placeholder is overwritten before any edge reads it.
    # gradient_correction defaults to true (validated on Carlisle res-16/18,
    # 2026-06-29 — see FloodA5_NonOrthogonal_Correction_Plan.md §10.7).
    # Use --gradient-correction off to revert to the legacy uncorrected kernel
    # for benchmarking or comparison.
    #
    # wlsq_weights is static mesh geometry — computed once, here, by
    # _build_wlsq_weights! (Step 3/4), and never mutated again for the
    # lifetime of this mesh. Computing it unconditionally (regardless of
    # gradient_correction) keeps the cost trivial (§5.1: O(n_cells), one
    # 2×2 solve per cell) and means switching gradient_correction on
    # mid-session (if that's ever wired up) doesn't require re-running
    # mesh init.
    grad_wse     = zeros(Float64, 2, n)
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

    # ── Cell-vector momentum infrastructure (Step 2.2, cell-momentum branch) ──
    qvec_u          = zeros(Float64, n)
    qvec_v          = zeros(Float64, n)
    cell_edge_index = zeros(Int, max_nb, n)
    mom_weights     = zeros(Float64, 2*max_nb, n)
    t_mom = time()
    _build_cell_edge_index!(cell_edge_index, adj_matrix, edges, n)
    _build_mom_weights!(mom_weights, cell_edge_index, edges, n)
    n_mom_degen = count(i -> all(==(0.0), view(mom_weights, :, i)), 1:n)
    @info "Cell-vector momentum weights built in $(round(time()-t_mom, digits=3))s — " *
          "$(n - n_mom_degen)/$n cells with a valid 2D momentum stencil" *
          " (momentum_model=$momentum_model, friction_model=$friction_model)"

    # ── Per-cell CFL length ℓ_i = 4A_i/P_i (WP2, cfl_mode = :local) ───────
    # P_i sums the cell's interior faces and its ghost (domain-edge) faces.
    perimeter = zeros(Float64, n)
    for e in 1:edges.n_edges
        w = edges.width[e]
        isfinite(w) || continue
        perimeter[edges.cell_i[e]] += w
        perimeter[edges.cell_j[e]] += w
    end
    for ge in ghost_edges
        isfinite(ge.width) && (perimeter[ge.cell_index] += ge.width)
    end
    cell_length = [perimeter[i] > 0.0 ? 4.0 * areas[i] / perimeter[i] : sqrt(areas[i])
                   for i in 1:n]

    # ── Diamond face-flux table (Phase C, directional-bias-reformulation) ──
    # Built only when explicitly requested — unlike wlsq_weights, this is
    # not cheap enough (vertex-table Dict construction) to build
    # unconditionally on every run. `nothing` when face_flux_method ==
    # :legacy, matching the existing "safe placeholder when unused" pattern.
    # See mesh/DiamondFlux.jl and FloodA5_PhaseB_Complete_PhaseC_Handoff.md.
    face_flux_method in (:legacy, :diamond, :diamond_wetdry) ||
        throw(ArgumentError("face_flux_method must be :legacy, :diamond or :diamond_wetdry (got :$face_flux_method)"))
    diamond_table = if face_flux_method in (:diamond, :diamond_wetdry)
        t_dia = time()
        dt_table = build_diamond_flux_table(mesh.cells, edges)
        @info "Diamond flux table built in $(round(time()-t_dia, digits=3))s"
        dt_table
    else
        nothing
    end

    state = FlowState(
        ids,
        zeros(Float64, n),
        volumes,
        zeros(Float64, n),
        zeros(Float64, n),
        zeros(Float64, n),
        elevations,
        n_vec,
        areas,
        lons,
        lats,
        adj,
        adj_matrix,
        edges,
        sgs_tables,
        boundary_mask,
        ghost_edges,
        ghost_cell_bc,
        0.0,       # vol_removed
        grad_wse,
        wlsq_weights,
        q_centre_theta,
        gradient_correction,
        gradient_correction_alpha,
        qvec_u,
        qvec_v,
        cell_edge_index,
        mom_weights,
        momentum_model,
        face_flux_method,
        diamond_table,
        max_nb,    # max_neighbours — mesh-derived, see this field's docstring
        friction_model,
        limiter,
        cfl_mode,
        cell_length,
        q_centre_mode,
        StepWorkspace(),
        eta_filter,
        momentum_damping,
        momentum_damping_scale,
        nothing,
        open_boundary,
        friction_face,
    )
    # R1: the shallow-water reference solver's geometry (needs the polygons)
    method isa SWEFlow &&
        (state.swe = _ref_build_swe_work(mesh, state; order = swe_order, visc_ce = swe_viscosity,
                                     open_inflow = swe_open_inflow))
    return state
end

# frozen `cell_manning_n`
function _ref_cell_manning_n(mesh::A5Mesh, manning_n::Float64)
    n_vec = fill(manning_n, length(mesh.cells))
    fr = get(mesh.static_vars, "friction", nothing)
    fr === nothing && return n_vec
    for i in eachindex(n_vec)
        isfinite(fr[i]) && fr[i] > 0.0 && (n_vec[i] = fr[i])
    end
    return n_vec
end

# frozen `_build_edge_list`
function _ref_build_edge_list(cells       :: Vector{A5Cell},
                           id_idx      :: Dict{String,Int},
                           adj         :: Dict{String,Vector{String}},
                           areas       :: Vector{Float64},
                           sill_matrix :: Union{Matrix{Float64}, Nothing} = nothing,
                           elevations  :: Union{Vector{Float64}, Nothing} = nothing)::EdgeList
    n    = length(cells)
    _norm(id) = _norm_cell_id(id)
    ids  = [_norm(c.id) for c in cells]
    # each cell's vertices rounded once for the shared-edge search (0.10.0)
    rnd  = [A5Grid._rounded_boundary(c.boundary) for c in cells]

    # Pre-size to worst case (5 edges per pentagon, each shared once = 5n/2)
    # +10% margin for boundary effects.  We compact at the end.
    max_e = n * 3   # conservative upper bound: 5n/2 rounded up with margin
    ci    = Vector{Int}(undef, max_e)
    cj    = Vector{Int}(undef, max_e)
    ws    = Vector{Float64}(undef, max_e)
    Ls    = Vector{Float64}(undef, max_e)
    cts   = Vector{Float64}(undef, max_e)
    sls   = Vector{Float64}(undef, max_e)
    skew_xs = Vector{Float64}(undef, max_e)   # skewness vector x-component (m)
    skew_ys = Vector{Float64}(undef, max_e)   # skewness vector y-component (m)
    dx_ms   = Vector{Float64}(undef, max_e)   # d_vec_m x: cj−ci (local metres)
    dy_ms   = Vector{Float64}(undef, max_e)   # d_vec_m y: cj−ci (local metres)
    nf_xs   = Vector{Float64}(undef, max_e)   # face normal x: cos_theta*dx/L + skew_x
    nf_ys   = Vector{Float64}(undef, max_e)   # face normal y: cos_theta*dy/L + skew_y

    e = 0   # edge counter
    seen = Set{Tuple{Int,Int}}()   # (min,max) pairs already added

    for i in 1:n
        cell_i = cells[i]
        nbrs   = get(adj, ids[i], String[])
        for nb_id in nbrs
            j = get(id_idx, nb_id, 0)
            j == 0 && continue           # external / out-of-mesh neighbour

            lo, hi = minmax(i, j)
            (lo, hi) in seen && continue # edge already recorded
            push!(seen, (lo, hi))

            e += 1
            if e > max_e                 # grow if needed (shouldn't happen)
                append!(ci,  zeros(Int, n))
                append!(cj,  zeros(Int, n))
                append!(ws,  zeros(Float64, n))
                append!(Ls,  zeros(Float64, n))
                append!(cts, zeros(Float64, n))
                append!(sls, zeros(Float64, n))
                append!(skew_xs, zeros(Float64, n))
                append!(skew_ys, zeros(Float64, n))
                append!(dx_ms,   zeros(Float64, n))
                append!(dy_ms,   zeros(Float64, n))
                append!(nf_xs,   zeros(Float64, n))
                append!(nf_ys,   zeros(Float64, n))
                max_e += n
            end

            cell_j = cells[j]
            ci[e] = lo
            cj[e] = hi

            # ── Edge width ────────────────────────────────────────────────
            shared = A5Grid._shared_edge(cell_i.boundary, rnd[i], cell_j.boundary, rnd[j])
            w = _edge_length_m(shared)
            ws[e] = isnan(w) ? sqrt(areas[i]) : w

            # ── Centre-to-centre distance ─────────────────────────────────
            Ls[e] = A5Grid._haversine_m(
                cell_i.center_lon, cell_i.center_lat,
                cell_j.center_lon, cell_j.center_lat)

            # ── Non-orthogonality correction + skewness vector ─────────────
            # Combined into a single call: both quantities share the same
            # local equirectangular projection setup, so computing them
            # together avoids running it twice per edge.  See
            # FloodA5_NonOrthogonal_Correction_Plan.md §5.1.
            ct, skx, sky = A5Grid._edge_geometry(
                shared,
                cell_i.center_lon, cell_i.center_lat,
                cell_j.center_lon, cell_j.center_lat)
            cts[e]     = isnan(ct) ? 1.0 : ct
            skew_xs[e] = isnan(ct) ? 0.0 : skx  # zero skewness on degenerate geometry
            skew_ys[e] = isnan(ct) ? 0.0 : sky

            # ── d_vec_m: ci→cj in local equirectangular metres ────────────
            # Centred on cell_i (lo), using cos_lat0 = cosd(lat_i) — same
            # per-cell latitude convention as _build_wlsq_weights!, ensuring
            # grad_wse and d_vec_m are in the same coordinate frame.
            # Used in the n̂_f projection: ∇WSE_f · n̂_f = c·(∇·d̂) + (∇·V̂)
            cos_lat_i = cosd(cells[lo].center_lat)
            dx_ms[e]  = deg2rad(cells[hi].center_lon - cells[lo].center_lon) *
                        A5Grid._EARTH_R * cos_lat_i
            dy_ms[e]  = deg2rad(cells[hi].center_lat - cells[lo].center_lat) *
                        A5Grid._EARTH_R

            # ── Unit face normal n̂_f = c·d̂ + V̂ ──────────────────────────
            # Derived entirely from already-computed fields; no new geometry.
            # For degenerate edges (isnan(ct)): nf = (0,0), skipped in WLSQ.
            if isnan(ct) || Ls[e] < _DEGENERATE_REL * sqrt(min(areas[lo], areas[hi]))
                nf_xs[e] = 0.0
                nf_ys[e] = 0.0
            else
                inv_L     = 1.0 / Ls[e]
                nf_xs[e]  = cts[e] * dx_ms[e] * inv_L + skew_xs[e]
                nf_ys[e]  = cts[e] * dy_ms[e] * inv_L + skew_ys[e]
            end

            # ── Sill elevation ────────────────────────────────────────────
            # Prefer SGS pre-computed sill; fall back to max(elev_i, elev_j).
            # The caller is responsible for passing the correct sill_matrix
            # for SGS runs; for standard runs this defaults to bed elevation.
            #
            # SGS sill lookup: sill_matrix[slot, cell] stores the minimum
            # DEM elevation along the shared edge, indexed by adjacency slot
            # = position in the cell's neighbour list (the same order as
            # `adj` here, since the WP3 fix to build_sgs_tables!; older
            # tables are refused at load). Try the lo-cell side, then hi.
            sls[e] = if sill_matrix !== nothing
                s = NaN
                # Try lo → hi
                lo_nbrs = get(adj, ids[lo], String[])
                for (slot, nb_id2) in enumerate(lo_nbrs)
                    slot > size(sill_matrix, 1) && break
                    if get(id_idx, nb_id2, 0) == hi
                        s = sill_matrix[slot, lo]
                        break
                    end
                end
                # If lo lookup failed, try hi → lo
                if isnan(s)
                    hi_nbrs = get(adj, ids[hi], String[])
                    for (slot, nb_id2) in enumerate(hi_nbrs)
                        slot > size(sill_matrix, 1) && break
                        if get(id_idx, nb_id2, 0) == lo
                            s = sill_matrix[slot, hi]
                            break
                        end
                    end
                end
                isnan(s) ? (elevations !== nothing ?
                    (isnan(elevations[lo]) || isnan(elevations[hi]) ? NaN :
                    max(elevations[lo], elevations[hi])) : 0.0) : s
            else
                elevations !== nothing ?
                    (isnan(elevations[lo]) || isnan(elevations[hi]) ? NaN :
                    max(elevations[lo], elevations[hi])) : 0.0
            end
        end
    end

    n_edges = e
    @info "Edge list built: $n_edges edges for $n cells ($(round(n_edges/max(n,1), digits=2)) edges/cell)"
                   
    valid_ct = filter(isfinite, cts[1:n_edges])
    if !isempty(valid_ct)
        @info "Edge non-orthogonality (cos θ):  min=$(round(minimum(valid_ct),digits=3))  mean=$(round(mean(valid_ct),digits=3))  max=$(round(maximum(valid_ct),digits=3))"

        # ── Diagnostic for flow-direction-fixes planning (pre-implementation) ──
        # Convert to angle θ (degrees) between the centre-to-centre vector and
        # the face normal.  cos θ = 1.0 → θ = 0° (orthogonal).  Used to judge
        # whether the WLSQ gradient correction (planned) needs the "limited"
        # variant: OpenFOAM guidance treats the plain corrected scheme as safe
        # up to θ ≈ 70°, with limiting required above that and instability risk
        # above θ ≈ 85°.  See FloodA5_NonOrthogonal_Correction_Plan.md §9.
        thetas_deg = acosd.(clamp.(valid_ct, -1.0, 1.0))
        @info "Edge non-orthogonality (θ, degrees):  " *
              "min=$(round(minimum(thetas_deg), digits=1))°  " *
              "mean=$(round(mean(thetas_deg), digits=1))°  " *
              "p95=$(round(quantile(thetas_deg, 0.95), digits=1))°  " *
              "max=$(round(maximum(thetas_deg), digits=1))°  " *
              "(OpenFOAM: corrected-scheme-safe ≤70°, limiting advised above)"

        # ── WLSQ correction-vector diagnostic (flow-direction-fixes) ────
        # ⚠️  REVISION NOTE (2026-06-24): skew_x/skew_y now hold a
        # *directional* correction vector V̂ = n̂ - c·d̂ (see EdgeList's
        # field comment and _edge_geometry's docstring in A5Grid.jl for the
        # full account), not a positional offset — so normalising by edge
        # width (the previous diagnostic) is no longer geometrically
        # meaningful. |V̂| is provably equal to sin θ (verified analytically
        # and numerically during the T-NOC5b investigation), so it is
        # already a dimensionless quantity bounded in [0, 1] and directly
        # comparable to the θ diagnostic above — no normalisation needed.
        # |V̂| = 0 means no correction needed (orthogonal edge); |V̂| → 1
        # means the correction term's magnitude approaches that of the
        # direct WSE-difference term itself.
        corr_mags = sqrt.(skew_xs[1:n_edges].^2 .+ skew_ys[1:n_edges].^2)
        valid_corr = filter(isfinite, corr_mags)
        if !isempty(valid_corr)
            @info "Edge WLSQ correction vector |V̂| (= sin θ):  " *
                  "mean=$(round(mean(valid_corr), digits=3))  " *
                  "max=$(round(maximum(valid_corr), digits=3))  " *
                  "(0 = orthogonal/no correction, bounded in [0,1])"
        end
    end

    if sill_matrix !== nothing
        # Diagnostic: count how many edges used the SGS sill vs the fallback.
        # Any edge where sls[e] == max(elev_lo, elev_hi) AND elevations are valid
        # may have fallen back.  We count NaN sills (geometry fallback) separately.
        n_nan_sill  = count(isnan,  sls[1:n_edges])
        n_sgs_sill  = n_edges - n_nan_sill   # all finite sills came from somewhere
        # Warn if a significant fraction are NaN — indicates sill lookup failures
        if n_nan_sill > 0
            @warn "SGS edge sills: $n_nan_sill / $n_edges edges have NaN sill " *
                  "(no DEM data along edge). These edges will have no flux. " *
                  "Check DEM coverage."
        else
            @info "SGS edge sills: all $n_edges edges have valid sill elevations ✓"
        end
    end

    # ── Q-centred collinear edge lookup ──────────────────────────────────────
    # For each edge e = (ci, cj), find the edge of ci most collinear with e
    # (i.e. whose direction from ci is most opposite to the ci→cj direction),
    # and similarly the edge of cj most collinear with e from cj's perspective.
    # These are stored as collinear_i[e] and collinear_j[e] (edge indices, 0=none).
    #
    # "Most collinear" = the other edge of that cell whose far endpoint is most
    # directly opposite — i.e. the dot product of the two edge direction vectors
    # from the shared cell centre is most negative (closest to -1.0).
    #
    # We work in a local equirectangular frame centred at each cell for efficiency.
    # All geometry uses already-computed cell centres (lon/lat in degrees).

    collinear_i_vec = zeros(Int, n_edges)
    collinear_j_vec = zeros(Int, n_edges)

    # Build a cell → list of (edge_index, far_cell_index) lookup
    cell_edges = [Tuple{Int,Int}[] for _ in 1:n]
    for e2 in 1:n_edges
        push!(cell_edges[ci[e2]], (e2, cj[e2]))
        push!(cell_edges[cj[e2]], (e2, ci[e2]))
    end

    cos_lat_deg = 111_320.0   # metres per degree latitude (approximate)

    for e2 in 1:n_edges
        c_i = ci[e2]
        c_j = cj[e2]
        lon_i = cells[c_i].center_lon;  lat_i = cells[c_i].center_lat
        lon_j = cells[c_j].center_lon;  lat_j = cells[c_j].center_lat
        clat  = cosd(0.5 * (lat_i + lat_j))

        # Unit vector from ci to cj (equirectangular)
        dx_ij = (lon_j - lon_i) * clat * cos_lat_deg
        dy_ij = (lat_j - lat_i) * cos_lat_deg
        len_ij = sqrt(dx_ij^2 + dy_ij^2)
        len_ij < _DEGENERATE_REL * sqrt(min(areas[c_i], areas[c_j])) && continue
        ux = dx_ij / len_ij;  uy = dy_ij / len_ij

        # For ci: find the other edge of ci whose direction (ci → far_cell)
        # has the most negative dot with (ci → cj), i.e. most opposite.
        best_dot_i = -0.5   # threshold: must be at least moderately opposite
        best_e_i   = 0
        for (e3, far) in cell_edges[c_i]
            e3 == e2 && continue
            lon_f = cells[far].center_lon;  lat_f = cells[far].center_lat
            dx_f  = (lon_f - lon_i) * clat * cos_lat_deg
            dy_f  = (lat_f - lat_i) * cos_lat_deg
            len_f = sqrt(dx_f^2 + dy_f^2)
            len_f < _DEGENERATE_REL * sqrt(areas[c_i]) && continue
            dot = (dx_f * ux + dy_f * uy) / len_f   # negative = opposite direction
            if dot < best_dot_i
                best_dot_i = dot
                best_e_i   = e3
            end
        end
        collinear_i_vec[e2] = best_e_i

        # For cj: find the other edge of cj most opposite to (cj → ci)
        best_dot_j = -0.5
        best_e_j   = 0
        for (e3, far) in cell_edges[c_j]
            e3 == e2 && continue
            lon_f = cells[far].center_lon;  lat_f = cells[far].center_lat
            dx_f  = (lon_f - lon_j) * clat * cos_lat_deg
            dy_f  = (lat_f - lat_j) * cos_lat_deg
            len_f = sqrt(dx_f^2 + dy_f^2)
            len_f < _DEGENERATE_REL * sqrt(areas[c_j]) && continue
            # Direction from cj perspective: opposite of ux,uy
            dot = -(dx_f * ux + dy_f * uy) / len_f
            if dot < best_dot_j
                best_dot_j = dot
                best_e_j   = e3
            end
        end
        collinear_j_vec[e2] = best_e_j
    end

    n_col_i = count(>(0), collinear_i_vec)
    n_col_j = count(>(0), collinear_j_vec)
    @info "Q-centred collinear edges: ci=$(n_col_i)/$(n_edges)  cj=$(n_col_j)/$(n_edges) found"

    return EdgeList(
        n_edges,
        ci[1:n_edges],
        cj[1:n_edges],
        ws[1:n_edges],
        Ls[1:n_edges],
        cts[1:n_edges],
        sls[1:n_edges],
        zeros(Float64, n_edges),   # flux  (m²/s) — standard flow and SGS Bates
        zeros(Float64, n_edges),   # flux_Q (m³/s) — SGS R-A kernel only
        collinear_i_vec,
        collinear_j_vec,
        skew_xs[1:n_edges],
        skew_ys[1:n_edges],
        dx_ms[1:n_edges],
        dy_ms[1:n_edges],
        nf_xs[1:n_edges],
        nf_ys[1:n_edges],
    )
end

# frozen `_build_ghost_edges` (boundaryinputs/boundary_conditions.jl)
function _ref_build_ghost_edges(cells       :: Vector{A5Grid.A5Cell},
                              adj         :: Dict{String,Vector{String}},
                              id_idx      :: Dict{String,Int},
                              edges_list  :: EdgeList,
                              elevations  :: Vector{Float64},
                              sgs_tables  :: AbstractVector,
                              n_sides     :: Int,
                              default_bc  :: BCType;
                              inward      :: Bool = false,
                              nodata_sides :: Union{AbstractVector,Nothing} = nothing
                              )::Tuple{BitVector, Vector{GhostEdge}, Vector{BCType}}
    n             = length(cells)
    use_sgs       = !isempty(sgs_tables)
    zlow_sgs      = use_sgs ? Float64[t === nothing ? NaN : t.z_min for t in sgs_tables] : Float64[]
    # _norm_cell_id (FloodModel.jl) falls back to the raw ID for any backend
    # whose cell IDs aren't hex-parseable A5 IDs — see its docstring.
    _norm(id)     = _norm_cell_id(id)

    # Count actual neighbours per cell from EdgeList
    n_neighbours  = zeros(Int, n)
    for e in 1:edges_list.n_edges
        n_neighbours[edges_list.cell_i[e]] += 1
        n_neighbours[edges_list.cell_j[e]] += 1
    end

    # A cell is on the domain boundary if its polygon has more sides than it
    # has neighbours (some side is not shared). WP3 (2026-10): this used to be
    # `n_neighbours < n_sides` (the mesh's maximum valence), which is the same
    # thing on A5 and Cartesian meshes, where every interior cell has the full
    # count, but on a mixed-valence mesh (Voronoi, imported polygons) it gave a
    # max-valence cell on the domain edge no ghost edge at all, and flagged
    # interior cells with fewer neighbours (harmless: no unshared side found).
    _poly_sides(c) = (nv = length(c.boundary);
                      nv >= 2 && c.boundary[nv][1] ≈ c.boundary[1][1] &&
                                 c.boundary[nv][2] ≈ c.boundary[1][2] ? nv - 1 : nv)
    boundary_mask = BitVector(n_neighbours[i] < _poly_sides(cells[i]) for i in 1:n)
    n_boundary    = count(boundary_mask)
    sgs_slopes    = use_sgs ? _sgs_boundary_slopes(cells, boundary_mask, zlow_sgs, adj, id_idx) : Float64[]
    n_boundary == 0 && @info "No boundary cells found (fully enclosed domain)."
    n_boundary  > 0 && @info "Boundary cells: $n_boundary / $n ($(round(100n_boundary/n, digits=1))%)"

    ghost_edges   = GhostEdge[]
    ghost_cell_bc = BCType[]
    n_nodata      = 0

    # The boundary cells' face widths, in edge order: one pass (0.10.0; was a
    # scan of every edge per boundary cell, minutes on a raster mesh whose
    # data edge has 15 000 cells)
    bnd_widths = Dict{Int,Vector{Float64}}()
    for e in 1:edges_list.n_edges
        for c in (edges_list.cell_i[e], edges_list.cell_j[e])
            boundary_mask[c] && push!(get!(bnd_widths, c, Float64[]), edges_list.width[e])
        end
    end

    # For each boundary cell, find which polygon sides are not shared with
    # any mesh neighbour and create a GhostEdge for each such side.
    for i in 1:n
        boundary_mask[i] || continue
        cell  = cells[i]
        bnd   = cell.boundary

        # Collect shared vertex pairs from all actual neighbours
        nid     = _norm(cell.id)
        nbr_ids = get(adj, nid, String[])
        shared_pairs = Set{Tuple{Float64,Float64,Float64,Float64}}()
        for nb_id in nbr_ids
            j = get(id_idx, nb_id, 0)
            j == 0 && continue
            edge = A5Grid._shared_edge(bnd, cells[j].boundary)
            edge === nothing && continue
            # Stored as returned; matched below in both orientations. (WP2 fix,
            # 2026-10: the key used to be ordered by longitude only, so a side
            # with lon1 == lon2 — every north–south side of a Cartesian cell —
            # kept whatever vertex order each polygon listed, and a shared side
            # could fail to match and become a phantom ghost edge.)
            push!(shared_pairs, Tuple(edge))
        end

        # Pentagon sides: check each side against shared_pairs
        sides      = _ghost_edge_sides(bnd)
        # SGS (0.7.0): the b-th boundary side's face table is in the b-th
        # table slot without an in-mesh neighbour (A5Grid.boundary_side_slots)
        free_slots = (use_sgs && i <= length(sgs_tables) && sgs_tables[i] !== nothing) ?
            A5Grid.boundary_side_slots(length(sgs_tables[i].face_z0),
                                       Bool[get(id_idx, nb, 0) != 0 for nb in nbr_ids]) : Int[]
        n_bside    = 0
        reg = use_sgs ? sgs_slopes[i] : NaN        # SGS: the local valley floor's slope
        nv         = length(bnd)
        n_actual   = length(bnd) - (nv >= 2 &&
                                    bnd[nv][1] ≈ bnd[1][1] &&
                                    bnd[nv][2] ≈ bnd[1][2] ? 1 : 0)

        # Mean edge width fallback (in case polygon analysis misidentifies sides)
        existing_widths = get(bnd_widths, i, Float64[])
        mean_width = isempty(existing_widths) ? sqrt(A5Grid._polygon_area_m2(bnd)) :
                                                sum(existing_widths) / length(existing_widths)

        cell_lon = cell.center_lon
        cell_lat = cell.center_lat

        for (v1_idx, v2_idx) in sides
            v1 = bnd[v1_idx]
            v2 = bnd[v2_idx]

            # Check whether this side is shared with a neighbour (either
            # vertex order — see the shared_pairs comment above)
            _near(a, b) = abs(a - b) < 1e-8
            is_shared = false
            for sp in shared_pairs
                fwd = _near(sp[1], v1[1]) && _near(sp[2], v1[2]) &&
                      _near(sp[3], v2[1]) && _near(sp[4], v2[2])
                rev = _near(sp[1], v2[1]) && _near(sp[2], v2[2]) &&
                      _near(sp[3], v1[1]) && _near(sp[4], v1[2])
                if fwd || rev
                    is_shared = true
                    break
                end
            end
            is_shared && continue
            n_bside += 1

            # This side is a ghost edge — compute geometry
            width = A5Grid._haversine_m(v1[1], v1[2], v2[1], v2[2])
            # only a degenerate side takes the mean width (0.10.0: was any side under 1 m, Q3)
            isnan(width) || width < _DEGENERATE_REL * mean_width && (width = mean_width)

            # Ghost cell centre approximation: 2× distance from cell centre to edge midpoint
            mid_lon = 0.5 * (v1[1] + v2[1])
            mid_lat = 0.5 * (v1[2] + v2[2])
            d_to_mid = A5Grid._haversine_m(cell_lon, cell_lat, mid_lon, mid_lat)
            L = 2.0 * max(d_to_mid, width)

            # Sill elevation
            elev_ci = isnan(elevations[i]) ? 0.0 : elevations[i]
            sill = if use_sgs && i <= length(sgs_tables) && sgs_tables[i] !== nothing
                tbl = sgs_tables[i]
                isnan(tbl.z_min) ? elev_ci : tbl.z_min
            else
                elev_ci
            end
            # SGS: the side's face table, if the mesh has one (its sill = the
            # lowest point of the side's DEM profile)
            g_slot = 0
            if n_bside <= length(free_slots)
                sl = free_slots[n_bside]; tbl = sgs_tables[i]
                if isfinite(tbl.face_z0[sl]) && tbl.face_P[end, sl] > 0.0
                    g_slot = sl; sill = tbl.face_z0[sl]
                end
            end

            # Find the interior neighbour most aligned with the outward normal of
            # this ghost edge.  The outward normal points from cell_centre toward
            # edge midpoint.  We pick the real neighbour whose direction from ci
            # is most *opposite* to the outward normal (i.e. most inward-facing),
            # which is the cell most directly "upstream" of this boundary edge.
            # This neighbour's WSE is used for gradient extrapolation at runtime.
            #
            # outward unit vector (equirectangular, sufficient for small distances):
            cos_lat  = cosd(cell_lat)
            out_dx   = (mid_lon - cell_lon) * cos_lat
            out_dy   = mid_lat - cell_lat
            out_len  = sqrt(out_dx^2 + out_dy^2)
            out_dx  /= max(out_len, 1e-12)
            out_dy  /= max(out_len, 1e-12)

            # The neighbour for the ZeroGradient extrapolation should be the
            # most inward one (most negative cosine with the outward normal).
            # Before 0.3.0 the comparison picked the most OUTWARD neighbour —
            # one along the boundary — so the extrapolated slope ran along the
            # edge. `inward = true` (--open-boundary normal, the default
            # scheme from 0.3.0) selects as intended; `false` keeps the old
            # choice (--open-boundary legacy: --scheme v0.2 and legacy).
            best_nb_idx = 0
            best_nb_L   = L       # fallback: use ghost L as interior distance
            best_dot    = inward ? Inf : -Inf
            for nb_id in nbr_ids
                j = get(id_idx, nb_id, 0)
                j == 0 && continue
                nb  = cells[j]
                ndx = (nb.center_lon - cell_lon) * cos_lat
                ndy = nb.center_lat - cell_lat
                nlen = sqrt(ndx^2 + ndy^2)
                nlen < 1e-12 && continue
                dot = (ndx * out_dx + ndy * out_dy) / nlen   # cosine of angle with outward
                if inward ? dot < best_dot : dot > best_dot
                    best_dot    = dot
                    best_nb_idx = j
                    best_nb_L   = A5Grid._haversine_m(cell_lon, cell_lat,
                                                       nb.center_lon, nb.center_lat)
                end
            end
            # No clearly inward neighbour (a corner, or a sliver of domain):
            # flat extrapolation (ghost WSE = cell WSE).
            if inward
                best_dot > -INWARD_NB_COS && (best_nb_idx = 0)
            else
                best_dot > 0.5 && (best_nb_idx = 0)   # (the old test, on the old choice)
            end

            # R1: geometric outward normal of the side and its midpoint offset
            # (local metric frame at the cell centre)
            Rm  = A5Grid._EARTH_R
            tx  = deg2rad(v2[1] - v1[1]) * Rm * cos_lat; ty = deg2rad(v2[2] - v1[2]) * Rm
            tl  = max(hypot(tx, ty), 1e-12)
            gnx, gny = ty / tl, -tx / tl
            rx  = deg2rad(mid_lon - cell_lon) * Rm * cos_lat; ry = deg2rad(mid_lat - cell_lat) * Rm
            gnx * rx + gny * ry < 0.0 && (gnx = -gnx; gny = -gny)
            g_slope = reg
            push!(ghost_edges,   GhostEdge(i, width, L, sill, 0.0, use_sgs,
                                            best_nb_idx, best_nb_L, gnx, gny, rx, ry, g_slot, g_slope))
            # 0.11.0: a side that faced a dropped nodata pixel stays a wall
            if _nodata_side_closed(nodata_sides, i, v1_idx)
                push!(ghost_cell_bc, Closed); n_nodata += 1
            else
                push!(ghost_cell_bc, default_bc)
            end
        end
    end

    n_ghost = length(ghost_edges)
    @info "Ghost edges: $n_ghost created for $n_boundary boundary cells " *
          "(default BC: $default_bc)" *
          (n_nodata > 0 ? "; $n_nodata of them Closed: they faced dropped nodata pixels" : "")

    return boundary_mask, ghost_edges, ghost_cell_bc
end

# frozen `_build_swe_work` (surfacewater/swe_reference.jl)
function _ref_build_swe_work(mesh::A5Mesh, state::FlowState; order::Int = 2, visc_ce::Float64 = 0.0,
                         open_inflow::Bool = false)
    order in (1, 2) || throw(ArgumentError("swe order must be 1 or 2 (got $order)"))
    (isfinite(visc_ce) && visc_ce >= 0.0) || throw(ArgumentError("swe viscosity C_E must be ≥ 0"))
    E = state.edges; ne = E.n_edges; n = length(state.cell_ids); R = A5Grid._EARTH_R
    lon = state.cell_lons; lat = state.cell_lats
    nx = zeros(ne); ny = zeros(ne); rxi = zeros(ne); ryi = zeros(ne); rxj = zeros(ne); ryj = zeros(ne)
    loc(lo, la, i) = (deg2rad(lo - lon[i]) * R * cosd(lat[i]), deg2rad(la - lat[i]) * R)
    nfallback = 0
    rnd = [A5Grid._rounded_boundary(c.boundary) for c in mesh.cells]   # rounded once (0.10.0)
    for e in 1:ne
        i = E.cell_i[e]; j = E.cell_j[e]
        dx = E.dx_m[e]; dy = E.dy_m[e]; dl = hypot(dx, dy)
        sh = A5Grid._shared_edge(mesh.cells[i].boundary, rnd[i], mesh.cells[j].boundary, rnd[j])
        degenerate = sh === nothing || !(dl > 0.0)
        if !degenerate
            lo1, la1, lo2, la2 = sh
            degenerate = !(hypot(deg2rad(lo2 - lo1) * R * cosd(la1), deg2rad(la2 - la1) * R) > 1e-3)
        end
        if degenerate                                  # no (or a vanishing) shared side
            nfallback += 1
            nx[e] = dl > 0.0 ? dx / dl : 1.0; ny[e] = dl > 0.0 ? dy / dl : 0.0
            mlo = 0.5 * (lon[i] + lon[j]); mla = 0.5 * (lat[i] + lat[j])
        else
            lo1, la1, lo2, la2 = sh
            mlo = 0.5 * (lo1 + lo2); mla = 0.5 * (la1 + la2)
            tx = deg2rad(lo2 - lo1) * R * cosd(mla); ty = deg2rad(la2 - la1) * R
            tl = hypot(tx, ty)
            a, b = ty / tl, -tx / tl
            a * dx + b * dy < 0.0 && (a = -a; b = -b)           # orient cell_i → cell_j
            nx[e] = a; ny[e] = b
        end
        rxi[e], ryi[e] = loc(mlo, mla, i)
        rxj[e], ryj[e] = loc(mlo, mla, j)
    end
    nfallback > 0 && @info "SWE: $nfallback faces without a usable shared polygon side — centre-line normal used"
    ng = length(state.ghost_edges)
    gcell = [g.cell_index for g in state.ghost_edges]
    gnx = [g.nx for g in state.ghost_edges]; gny = [g.ny for g in state.ghost_edges]
    gw = [g.width for g in state.ghost_edges]; gz = [g.sill for g in state.ghost_edges]
    grx = [g.rx for g in state.ghost_edges]; gry = [g.ry for g in state.ghost_edges]
    gbc = Int8[_swe_bc_code(b) for b in state.ghost_cell_bc]
    cnt = zeros(Int, n)
    for c in gcell; cnt[c] += 1; end
    gptr = Vector{Int}(undef, n + 1); gptr[1] = 1
    for i in 1:n; gptr[i + 1] = gptr[i] + cnt[i]; end
    gface = zeros(Int, ng); fill!(cnt, 0)
    for (k, c) in enumerate(gcell); gface[gptr[c] + cnt[c]] = k; cnt[c] += 1; end
    perim = zeros(n)
    for e in 1:ne; perim[E.cell_i[e]] += E.width[e]; perim[E.cell_j[e]] += E.width[e]; end
    for k in 1:ng; perim[gcell[k]] += gw[k]; end
    z(k) = zeros(k)
    return SWEWork(order, visc_ce, open_inflow, nx, ny, rxi, ryi, rxj, ryj,
                   gcell, gnx, gny, gw, gz, grx, gry, gbc, gptr, gface, perim,
                   z(n), z(n), z(n), z(n), z(n), z(n), z(n), z(n), z(n), z(n), z(n), z(n),
                   z(ne), z(ne), z(ne), z(ne), z(ne), z(ne), z(ne),
                   z(ng), z(ng), z(ng), z(n), z(n), z(n), z(n))
end
