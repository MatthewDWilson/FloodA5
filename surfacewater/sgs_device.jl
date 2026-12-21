# surfacewater/sgs_device.jl
# --------------------------
# WP5 stage 3 (2026-10): the SGS (sub-grid, R–A kernel) step on any compute
# backend. As std_device.jl for the standard step: kernel bodies shared with
# the CPU path where the CPU loops are per cell (WSE, gather), the device
# driver `_sgs_step!` in `step_sgs!`'s phase order, and Phase D in
# dependency levels (std_device.jl, `_ghost_schedule`).
#
# The per-cell hypsometric tables (`Vector{SGSTable}`, each holding its own
# arrays) cannot go to a device as they are. `_sgs_flat` packs them into
# padded arrays (bins × cells, bins × slots × cells), and `_tab(tables, i)`
# returns cell i's table — the SGSTable itself on the CPU, a NamedTuple of
# views with the same field names on a device — so the A5Grid lookups
# (wse_from_volume, face_apk) and the face kernel run unchanged.
#
# 0.21.0: `--precision float32` (surfacewater/precision.jl). The bodies are
# written for any float type (`@fp`, T from one of their arrays) and both
# level formulations. In Float32 the tables, the levels, the fluxes and the
# face state are Float32; the volume, the outflow totals and the rain areas
# stay Float64. No absolute level is formed in Float32: with RelLevels each
# cell's table is packed relative to the cell's own datum d (its z_min, 0 for
# a table without ground) — `elev_bins`, `z_min`, `z_max` and the faces'
# sills `face_z0` less d, differenced in Float64 before they are rounded
# (the face tables' A, P, K, C are functions of the height above the sill
# already; the volume and area curves and the wet centroids have no level
# in them). A cell's level (`wse`) is then its height above its own lowest
# ground, and its depth the same number (wse − z_min with z_min = 0). Where
# two cells meet (a face, the WSE gradient, a boundary side and its
# interior neighbour) the kernel moves one cell's levels into the other's
# datum with the bed offsets of `_sgs_rel_offsets`; the flow path at the
# face's level (`--sgs-path face`) reads cell j's table at the face level in
# j's datum, and the critical limit reads the face table at the upstream
# level in cell i's — the same numbers as with absolute levels, to
# round-off. AbsLevels (Float64 runs) is the original arithmetic.
#
# 0.22.0: `--sgs-momentum advection` on the device too: its passes A0–A2, its
# Phase A kernel and its time-step speed are the CPU's bodies
# (surfacewater/sgs_momentum.jl), on the arrays of `_sgs_mom_device_arrays`.

_tab(T::AbstractVector, i) = @inbounds T[i]
@inline function _tab(T::NamedTuple, i)
    @inbounds nb = T.nbins[i]
    return (elev_bins = view(T.elev, 1:nb, i), vol_curve = view(T.vol, 1:nb, i),
            area_curve = view(T.area, 1:nb, i), cell_area = (@inbounds T.ca[i]),
            z_min = (@inbounds T.zmin[i]), z_max = (@inbounds T.zmax[i]),
            face_z0 = view(T.fz0, :, i), face_zr = view(T.fzr, :, i),
            face_A = view(T.fA, :, :, i), face_P = view(T.fP, :, :, i), face_K = view(T.fK, :, :, i),
            face_C = view(T.fC, :, :, i),
            wet_cx = view(T.wcx, 1:nb, i), wet_cy = view(T.wcy, 1:nb, i),
            face_X = view(T.fX, :, :, i), face_tx = view(T.ftx, :, i), face_ty = view(T.fty, :, i))
end

"""
    _sgs_datum(t) → Float64

The datum of a cell's levels under RelLevels: its lowest ground `z_min`, or
0 for a table without ground (NaN `z_min`: the cell stays NaN-flagged).
"""
_sgs_datum(t) = isnan(t.z_min) ? 0.0 : t.z_min

"""
    _sgs_flat(tables; rel = false)

Pack the SGS tables into padded arrays (see the file header). `rel`: the
levels relative to each cell's datum (`_sgs_datum`), differenced in Float64.
"""
function _sgs_flat(tables; rel::Bool = false)
    n = length(tables)
    nb = maximum((length(t.elev_bins) for t in tables); init = 0)
    ns = maximum((length(t.face_z0) for t in tables); init = 0)
    nf = maximum((size(t.face_A, 1) for t in tables); init = 0)
    elev = zeros(nb, n); vol = zeros(nb, n); area = zeros(nb, n)
    wcx = zeros(nb, n); wcy = zeros(nb, n)
    fz0 = fill(NaN, ns, n); fzr = zeros(ns, n)
    fA = zeros(nf, ns, n); fP = zeros(nf, ns, n); fK = zeros(nf, ns, n); fC = zeros(nf, ns, n)
    fX = zeros(nf, ns, n); ftx = zeros(ns, n); fty = zeros(ns, n)     # layout 5: crossing points
    nbins = zeros(Int, n); ca = zeros(n); zmin = zeros(n); zmax = zeros(n)
    for (i, t) in enumerate(tables)
        d = rel ? _sgs_datum(t) : 0.0
        k = length(t.elev_bins); nbins[i] = k
        vol[1:k, i] .= t.vol_curve; area[1:k, i] .= t.area_curve
        wcx[1:k, i] .= t.wet_cx; wcy[1:k, i] .= t.wet_cy
        s = length(t.face_z0)
        size(t.face_A, 1) == nf || error("SGS face tables of different lengths cannot be packed")
        fzr[1:s, i] .= t.face_zr
        fA[:, 1:s, i] .= t.face_A; fP[:, 1:s, i] .= t.face_P; fK[:, 1:s, i] .= t.face_K
        fC[:, 1:s, i] .= t.face_C
        fX[:, 1:s, i] .= t.face_X; ftx[1:s, i] .= t.face_tx; fty[1:s, i] .= t.face_ty
        ca[i] = t.cell_area
        if rel
            elev[1:k, i] .= t.elev_bins .- d; fz0[1:s, i] .= t.face_z0 .- d
            zmin[i] = t.z_min - d; zmax[i] = t.z_max - d
        else                                   # (the original values, untouched)
            elev[1:k, i] .= t.elev_bins; fz0[1:s, i] .= t.face_z0
            zmin[i] = t.z_min; zmax[i] = t.z_max
        end
    end
    return (elev = elev, vol = vol, area = area, wcx = wcx, wcy = wcy,
            fz0 = fz0, fzr = fzr, fA = fA, fP = fP, fK = fK, fC = fC,
            fX = fX, ftx = ftx, fty = fty,
            nbins = nbins,
            ca = ca, zmin = zmin, zmax = zmax)
end

# ── Kernel bodies ───────────────────────────────────────────────────────────

@inline function _sgs_wse_k!(i, a)
    T = eltype(a.wse)
    @fp T @inbounds begin
        t = _tab(a.tables, i)
        w = wse_from_volume(t, a.volume[i])
        a.wse[i] = w
        a.wcx[i], a.wcy[i] = isnan(t.z_min) ? (0.0, 0.0) : wet_centroid(t, w)
        a.wfrac[i] = isnan(t.z_min) ? 1.0 : wetted_area_from_wse(t, w) / t.cell_area
    end
    return nothing
end

# Phases B + C (as _gather_apply!, SGS): no cell-area guard; depth from the table.
# The sum is taken in the volume's type (Float64 at any working precision), as
# _gather_std_k!: each edge volume enters its two cells as the same number
@inline function _gather_sgs_k!(i, a)
    T = eltype(a.water_depth)
    s = zero(eltype(a.volume))
    @inbounds for k in a.cptr[i]:a.cptr[i + 1] - 1
        e = a.cedge[k]; ev = a.edge_vol[e]
        iszero(ev) && continue
        s = a.ci[e] == i ? s + ev : s - ev
    end
    @fp T @inbounds begin
        a.volume[i] = max(zero(s), a.volume[i] + s)
        t = _tab(a.tables, i)
        a.water_depth[i] = isnan(t.z_min) ? 0.0 :
                           max(0.0, wse_from_volume(t, a.volume[i]) - t.z_min)
    end
    return nothing
end

# The depth from the volume alone (after the sources under --source-order post)
@inline function _depth_sgs_k!(i, a)
    T = eltype(a.water_depth)
    @fp T @inbounds begin
        t = _tab(a.tables, i)
        a.water_depth[i] = isnan(t.z_min) ? 0.0 :
                           max(0.0, wse_from_volume(t, a.volume[i]) - t.z_min)
    end
    return nothing
end

# Levels at a boundary side (0.21.0). AbsLevels: the tables' own levels and the
# cells' beds. RelLevels: in the boundary cell's datum — the side's sill
# (g_sill_r = sill − d_c), the interior neighbour's level moved by
# g_dnb = d_nb − d_c, the two cells' beds (`_open_nb_wse`) as g_zc = z_c − d_c
# and g_znb = z_nb − d_c.
@inline _sgs_gsill(::AbsLevels, a, k) = @inbounds a.g_sill[k]
@inline _sgs_gsill(::RelLevels, a, k) = @inbounds a.g_sill_r[k]
@inline _sgs_gnb(::AbsLevels, a, k, w) = w
@inline _sgs_gnb(::RelLevels, a, k, w) = @inbounds w + a.g_dnb[k]
@inline _sgs_gz(::AbsLevels, a, k, ci, nb) = @inbounds (a.elevation[ci], a.elevation[nb])
@inline _sgs_gz(::RelLevels, a, k, ci, nb) = @inbounds (a.g_zc[k], a.g_znb[k])

# Phase D for ghost edge k (as _apply_ghost_fluxes_sgs!), level by level
@inline function _ghost_sgs_k!(k, a, dt_in)
    T = eltype(a.g_fprev); dt = convert(T, dt_in); lev = _lev(a)
    @fp T @inbounds begin
        a.g_dv[k] = 0.0
        bc = a.g_bc[k]
        bc === Closed && return nothing
        ci = a.g_cell[k]
        tbl = _tab(a.tables, ci)
        isnan(tbl.z_min) && return nothing
        wse_ci = wse_from_volume(tbl, a.volume[ci])
        isnan(wse_ci) && return nothing
        nb = a.g_nb[k]
        wse_nb = nb > 0 && nb <= a.n ? _sgs_gnb(lev, a, k, wse_from_volume(_tab(a.tables, nb), a.volume[nb])) :
                 NaN
        nbL = a.g_nbL[k]
        if a.obnormal
            if isfinite(a.g_slope[k])          # the valley floor's slope (0.7.0)
                wse_nb = wse_ci + a.g_slope[k] * a.g_L[k]; nbL = a.g_L[k]
            elseif nb > 0
                z_ci, z_nb = _sgs_gz(lev, a, k, ci, nb)
                wse_nb = _open_nb_wse(wse_ci, z_ci, z_nb)
            end
        end
        sill = _sgs_gsill(lev, a, k)
        wse_ghost = _ghost_wse(wse_ci, sill, bc, wse_nb, nbL, a.g_L[k])
        wse_ghost == -Inf && return nothing
        if a.g_isQ[k]
            A_ge, R_ge = _sgs_ghost_area_radius(tbl, a.g_slot[k], wse_ci, sill, a.g_width[k], a.k2d)
            Q_out, q_stored = _manning_ghost_flux(a.g_fprev[k], wse_ci, wse_ghost, sill,
                                                  A_ge, R_ge, a.g_L[k], a.manning_n[ci], dt)
            if a.crit                          # critical outflow (0.8.0)
                Q_c = _sgs_ghost_crit_q(tbl, a.g_slot[k], wse_ci, sill, a.g_width[k])
                Q_out > Q_c && (Q_out = Q_c; q_stored = Q_c)
            end
        else
            Q_out, q_stored = _bates_ghost_flux(a.g_fprev[k], wse_ci, wse_ghost, sill,
                                                a.g_width[k], a.g_L[k], a.manning_n[ci], dt,
                                                a.bpos ? 0.0 : a.water_depth[ci])
        end
        dV = convert(eltype(a.volume), Q_out * dt)
        dV = min(dV, a.bpos ? a.volume[ci] : a.volume[ci] / a.donor_div)
        dV = max(dV, 0.0)
        a.volume[ci] = max(0.0, a.volume[ci] - dV)
        a.water_depth[ci] = max(0.0, wse_from_volume(tbl, a.volume[ci]) - tbl.z_min)
        a.g_dv[k] = dV
        a.g_fprev[k] = q_stored
    end
    return nothing
end

# local CFL rate (as _cfl_dt_local, SGS: the hydraulic depth, _sgs_cfl_depth;
# --sgs-momentum advection: the flow speed added to the wave speed, 0.22.0;
# --sgs-mom-residence: the residence-time rate, 0.23.0)
@inline function _cfl_rate_sgs_k!(i, a)
    T = eltype(a.cfl)
    @fp T @inbounds begin
        r = 0.0
        h = a.water_depth[i]
        if h > 1e-4
            ub = 0.0; rr = 0.0
            t = _tab(a.tables, i)
            if !isnan(t.z_min)
                awt = wetted_area_from_wse(t, t.z_min + h)
                aw = max(awt, SGS_CFL_AREA_FLOOR * t.cell_area)
                r = _sgs_face_rate(i, a.cptr, a.cedge, a.face_A, a.L, aw)
                rr = _sgs_cfl_res(a.opts, i, a, aw, awt)
                ub = _sgs_cfl_speed(a.opts, i, a, aw)
                h = _sgs_cfl_depth(t, a.volume[i], h)
            end
            if h > 1e-4
                ℓ = a.cell_length[i]
                ℓ > 0.0 && (r = max(r, _sgs_cfl_wave(a.opts, ub, sqrt(_G * h), ℓ)))
            end
            # the residence rate (0 when off) at most SGS_RES_CAP times the cell's own rate r
            rr = min(rr, SGS_RES_CAP * r); rr > r && (r = rr)
        end
        a.cfl[i] = r
    end
    return nothing
end

# ── Device arrays and driver ────────────────────────────────────────────────

"""
    _sgs_rel_offsets(state) → NamedTuple

The datum offsets RelLevels needs for SGS (see the file header), differenced
in Float64 from the cells' datums d (`_sgs_datum`): per edge `dzji` = d_j − d_i
and `sill_r` = sill − d_i; per adjacency slot `dzadj` = d_j − d_i (the WSE
gradient); per boundary side, with c its cell and nb its interior neighbour,
`g_sill_r` = sill − d_c, `g_dnb` = d_nb − d_c, `g_zc` = z_c − d_c and
`g_znb` = z_nb − d_c (beds: `_open_nb_wse`).
"""
function _sgs_rel_offsets(state::FlowState)
    E = state.edges; z = state.elevation; n = length(z); adj = state.adj_matrix
    G = state.ghost_edges
    d = [_sgs_datum(t) for t in state.sgs_tables]
    dnb(g) = g.interior_nb_idx > 0 && g.interior_nb_idx <= n ? d[g.interior_nb_idx] : 0.0
    return (dzji = [d[E.cell_j[e]] - d[E.cell_i[e]] for e in 1:E.n_edges],
            sill_r = [E.sill[e] - d[E.cell_i[e]] for e in 1:E.n_edges],
            dzadj = [adj[s, i] > 0 ? d[adj[s, i]] - d[i] : 0.0 for s in 1:size(adj, 1), i in 1:n],
            g_sill_r = [g.sill - d[g.cell_index] for g in G],
            g_dnb = [dnb(g) - d[g.cell_index] for g in G],
            g_zc = [z[g.cell_index] - d[g.cell_index] for g in G],
            g_znb = [g.interior_nb_idx > 0 ? z[g.interior_nb_idx] - d[g.cell_index] : NaN for g in G])
end

# the arrays the WSE gradient reads (`_grad_wse_k!`). RelLevels: the cells'
# relative levels stand in for its depths (`_dlev`: the level difference is
# the difference of the two plus `dzadj`) and mark the usable cells (`_lev_ok`)
_sgs_grad_args(::AbsLevels, a) = a
_sgs_grad_args(::RelLevels, a) = merge(a, (water_depth = a.wse, elevation = a.wse))

"""
    _sgs_device_args(state; lev = AbsLevels()) → NamedTuple

Everything `_sgs_step!` reads or writes (host references and scalars, with the
tables packed by `_sgs_flat`); `to_device` copies it to the device.
`lev = RelLevels()` packs the tables relative to each cell's datum and adds
the offsets (`_sgs_rel_offsets`). Under `--sgs-momentum advection` (0.22.0)
the momentum terms' arrays too (`_sgs_mom_device_arrays`).
"""
function _sgs_device_args(state::FlowState; lev = AbsLevels())
    ws = _edge_slots!(state, _workspace!(state)); E = state.edges
    cptr, cedge = _cell_csr!(state, ws)
    G = state.ghost_edges
    M = _sgs_arrays(state, ws)
    rel = lev isa RelLevels
    mom = state.sgs_mom === nothing ? (;) : _sgs_mom_device_arrays(state, state.sgs_mom)
    return merge(M, rel ? _sgs_rel_offsets(state) : (;), mom, (lev = lev,
        tables = _sgs_flat(state.sgs_tables; rel = rel), stats = false, lflag = UInt8[], lhf = Float64[],
        pos_out = ws.out, cptr = cptr, cedge = cedge,       # (positivity totals: Float64, _pos_out_k!)
        adj = state.adj_matrix, W = state.wlsq_weights, nbmax = size(state.adj_matrix, 1),
        cei = state.cell_edge_index, mom_weights = state.mom_weights, maxnb = state.max_neighbours,
        water_depth = state.water_depth, cell_area = state.cell_area,
        cell_length = length(state.cell_length) == length(state.cell_ids) ? state.cell_length :
                      sqrt.(state.cell_area),
        cfl = zeros(length(state.cell_ids)),
        g_cell = [g.cell_index for g in G], g_width = [g.width for g in G], g_L = [g.L for g in G],
        g_sill = [g.sill for g in G], g_fprev = [g.flux_prev for g in G],
        g_slot = [g.slot for g in G], k2d = SGS_CONVEYANCE[] === :twod, crit = SGS_CRITICAL[],
        g_slope = [g.slope for g in G],
        g_isQ = [g.is_Q_flux for g in G],
        g_nb = [g.interior_nb_idx for g in G], g_nbL = [g.interior_nb_L for g in G],
        g_bc = BCType[b for b in state.ghost_cell_bc], removed = [state.vol_removed],
        g_dv = zeros(length(G)), g_order = _ghost_schedule([g.cell_index for g in G],
                                                            [g.interior_nb_idx for g in G],
                                                            state.ghost_cell_bc)[1],
        obnormal = state.open_boundary === :normal, bpos = BOUNDARY_POSITIVITY[],
        n = length(state.cell_ids), ne = E.n_edges, ng = length(G),
        opts = SGSOpts(state), gc = state.gradient_correction,
        positivity = state.limiter !== :legacy,
        need_qvec = state.friction_model === :vector || state.q_centre_mode === :consistent))
end

"One SGS step on the arrays `a` (any backend), in `step_sgs!`'s phase order."
function _sgs_step!(be::ComputeBackend, a, dt::Float64, glptr::Vector{Int})
    foreach_index!(be, a.n, _sgs_wse_k!, a)
    a.gc && foreach_index!(be, a.n, _grad_wse_k!, _sgs_grad_args(_lev(a), a))
    copyto!(a.flux_Q_prev, a.flux_Q)
    _sgs_mom_passes!(be, a, a.n, a.ne, a.opts)        # --sgs-momentum advection: A0–A2 (sgs_momentum.jl)
    foreach_index!(be, a.ne, _face_flux_sgs!, a.opts, a, dt)
    if a.positivity                    # scales flux_Q (Fix C); the alias is made on the
        p = merge(a, (flux = a.flux_Q, out = a.pos_out))  # device arrays, so both names are one array
        foreach_index!(be, a.n, _pos_out_k!, p)
        foreach_index!(be, a.ne, _pos_scale_k!, p)
    end
    foreach_index!(be, a.n, _gather_sgs_k!, a)
    a.ng > 0 && _ghost_pass!(be, _ghost_sgs_k!, a, glptr, dt)
    a.need_qvec && foreach_index!(be, a.n, _qvec_k!, a, Val(true))
    return nothing
end

"Local-CFL Δt on the arrays `a` (as `_cfl_dt_local`, SGS)."
function _sgs_cfl(be::ComputeBackend, a, courant::Float64)
    foreach_index!(be, a.n, _cfl_rate_sgs_k!, a)
    r = _maximum(a.cfl)
    return r > 0.0 ? courant / r : 60.0
end
