# surfacewater/kernels.jl
# -----------------------
# WP4 stage 2 (2026-10): the time-step phases as kernels — one function per
# edge or per cell, taking flat arrays (a NamedTuple) and the solver options as
# type parameters, so the option branches are resolved at compile time and the
# same bodies can later be launched on a GPU (WP5). Each kernel must give
# exactly the result of the frozen reference (surfacewater/reference_steps.jl);
# see test/test_wp4_stage2.jl.

# ── Face Manning's n (0.12.0; FlowState.friction_face) ─────────────────────
# `harm` (M.fharm) true: the harmonic mean of the two cells' n, the n of
# uniform flow through the two halves of the face path in series — exactly
# n_i when n_i == n_j, so that uniform-n runs are bit-identical to the legacy
# rules (2/(2/n) is not always n in floating point). false: the rules before
# 0.12.0, min(n_i, n_j) in standard flow (`_face_n_std`) and the arithmetic
# mean in SGS and SWE's eddy viscosity (`_face_n_mean`). Generic in the
# float type (literals in the arguments' type).
@inline _face_n_harmonic(a, b) = a == b ? a : 2 / (1 / a + 1 / b)
@inline _face_n_std(harm::Bool, a, b) = harm ? _face_n_harmonic(a, b) : min(a, b)
@inline _face_n_mean(harm::Bool, a, b) = harm ? _face_n_harmonic(a, b) : oftype(a, 0.5) * (a + b)

"""
    StdOpts{GC, FF, MOM, QC, VF, POS, FIXB}

Standard-flow options as type parameters: gradient correction (Bool), face
gradient (:none, :diamond, :diamond_wetdry — :none when no diamond table is in
use), momentum model (:edge, :cell, :blend), Q-centring mode (:legacy,
:oriented, :consistent), vector friction (Bool), positivity limiting (Bool),
per-edge volume limiter Fix B (Bool).
"""
struct StdOpts{GC, FF, MOM, QC, VF, POS, FIXB} end

function StdOpts(state::FlowState)
    use_diamond = state.gradient_correction && state.diamond_table !== nothing &&
                  state.face_flux_method in (:diamond, :diamond_wetdry)
    ff = use_diamond ? state.face_flux_method : :none
    return StdOpts{state.gradient_correction, ff, state.momentum_model, state.q_centre_mode,
                   state.friction_model === :vector, state.limiter !== :legacy,
                   state.limiter !== :positivity}()
end

"""
    _edge_view(E) / _dtab_view(table)

The edge-list and diamond-table arrays the face kernels read, as NamedTuples
(WP5): plain arrays that `to_device` can move to a GPU. `nothing` without a
diamond table.
"""
_edge_view(E::EdgeList) = (width = E.width, nf_x = E.nf_x, nf_y = E.nf_y,
                           collinear_i = E.collinear_i, collinear_j = E.collinear_j,
                           cell_i = E.cell_i, cell_j = E.cell_j)
_dtab_view(::Nothing) = nothing
_dtab_view(T) = (valid = T.valid, va_idx = T.va_idx, vb_idx = T.vb_idx,
                 c_i = T.c_i, c_va = T.c_va, c_j = T.c_j, c_vb = T.c_vb)

"""
    _std_arrays(state, ws, flux_prev) → NamedTuple

The arrays and scalars `_face_flux_std!` reads or writes, gathered once per step
(references, not copies).
"""
function _std_arrays(state::FlowState, ws::StepWorkspace, flux_prev)
    E = state.edges
    return (ci = E.cell_i, cj = E.cell_j, width = E.width, L = E.L, cos_theta = E.cos_theta,
            sill = E.sill, nf_x = E.nf_x, nf_y = E.nf_y, skew_x = E.skew_x, skew_y = E.skew_y,
            col_i = E.collinear_i, col_j = E.collinear_j, edges = _edge_view(E),
            elevation = state.elevation, volume = state.volume, cell_area = state.cell_area,
            water_depth = state.water_depth, manning_n = state.manning_n,
            fharm = state.friction_face === :harmonic,
            qvec_u = state.qvec_u, qvec_v = state.qvec_v, grad_wse = state.grad_wse,
            flux = E.flux, flux_prev = flux_prev, edge_vol = ws.edge_vol,
            veta = ws.veta, vwet = ws.vwet, dtab = _dtab_view(state.diamond_table),
            theta = state.q_centre_theta, alpha = state.gradient_correction_alpha,
            max_nb = Float64(state.max_neighbours), donor_div = _donor_edge_divisor(state),
            stats = LIMITER_STATS[], lflag = _lf_flag(), lhf = _lf_hf())   # D1b (--limiter-stats)
end

# Water levels of an edge's two cells and its sill (0.6.0, surfacewater/precision.jl).
# AbsLevels: z + V/A, as always. RelLevels: relative to the sill, from the
# offsets zsi = z_i − sill, zsj = z_j − sill and the cell depths.
@inline function _edge_levels(::AbsLevels, M, e, ci, cj)
    @inbounds begin
        wse_ci = M.elevation[ci] + M.volume[ci] / _area_or_one(M.cell_area[ci])
        wse_cj = M.elevation[cj] + M.volume[cj] / _area_or_one(M.cell_area[cj])
        return wse_ci, wse_cj, M.sill[e]
    end
end
@inline _edge_levels(::RelLevels, M, e, ci, cj) =
    @inbounds (M.zsi[e] + M.water_depth[ci], M.zsj[e] + M.water_depth[cj], zero(eltype(M.zsi)))

# Diamond face-normal head. RelLevels: M.veta holds Σ w·h at the vertices and
# zva/zvb the vertices' interpolated bed relative to the sill (the four
# coefficients sum to zero, so the datum drops out).
@inline _diamond_dn(::AbsLevels, M, e, wse_ci, wse_cj) =
    @inbounds diamond_dWSE_n_v(M.dtab, e, wse_ci, wse_cj, M.veta, M.L[e])
@inline function _diamond_dn(::RelLevels, M, e, wse_ci::T, wse_cj::T) where {T}
    @inbounds begin
        t = M.dtab
        t.valid[e] || return convert(T, NaN)
        ha = M.veta[t.va_idx[e]]; hb = M.veta[t.vb_idx[e]]
        (isnan(ha) || isnan(hb)) && return convert(T, NaN)
        dn = t.c_i[e] * wse_ci + t.c_va[e] * (M.zva[e] + ha) +
             t.c_j[e] * wse_cj + t.c_vb[e] * (M.zvb[e] + hb)
        return -M.L[e] * dn
    end
end

"""
    _face_flux_std!(e, opts, M, dt)

Phase A of `step_standard!` for edge `e`: face discharge (stored in M.flux[e],
Fix C) and signed edge volume after the per-edge donor cap (M.edge_vol[e]).
Transcribed from the stage-1 loop body; bit-identical to it. Written for any
float type (0.6.0, surfacewater/precision.jl): T is M.flux's.
"""
@inline function _face_flux_std!(e::Int, ::StdOpts{GC, FF, MOM, QC, VF, POS, FIXB}, M,
                                 dt_in) where {GC, FF, MOM, QC, VF, POS, FIXB}
    T = eltype(M.flux); dt = convert(T, dt_in); lev = _lev(M)
    @fp T @inbounds begin
        ci = M.ci[e]; cj = M.cj[e]
        # Degenerate edge guard (NaN in geometry or elevation)
        if (isnan(M.width[e])        || isnan(M.L[e])            ||
            isnan(M.cos_theta[e])    || isnan(M.sill[e])         ||
            isnan(M.elevation[ci])   || isnan(M.elevation[cj]))
            M.edge_vol[e] = 0.0
            M.flux[e] = 0.0
            M.stats && (M.lflag[e] = 0x00)
            return nothing
        end
        wse_ci, wse_cj, sill = _edge_levels(lev, M, e, ci, cj)
        # Dry edge: both kernels return (0, 0)
        if max(wse_ci, wse_cj) - sill <= HFLOW_THRESHOLD
            M.flux[e] = 0.0
            M.edge_vol[e] = 0.0
            M.stats && (M.lflag[e] = 0x00)
            return nothing
        end
        depth_donor = !FIXB ? 0.0 :
                      wse_ci >= wse_cj ? M.water_depth[ci] : M.water_depth[cj]
        q_proj = MOM === :edge ? 0.0 :
                 -0.5 * ((M.qvec_u[ci] + M.qvec_u[cj]) * M.nf_x[e] +
                         (M.qvec_v[ci] + M.qvec_v[cj]) * M.nf_y[e])
        q_prev_eff = if MOM === :cell
            q_proj
        elseif MOM === :blend
            M.theta * M.flux_prev[e] + (1.0 - M.theta) * q_proj
        elseif QC === :consistent
            _q_centred_consistent(M.flux_prev, e, M.edges, M.qvec_u, M.qvec_v, M.theta)
        else
            _q_centred(M.flux_prev, e, M.col_i[e], M.col_j[e], M.theta)
        end
        q_t = VF ? 0.5 * ((M.qvec_v[ci] + M.qvec_v[cj]) * M.nf_x[e] -
                          (M.qvec_u[ci] + M.qvec_u[cj]) * M.nf_y[e]) : 0.0
        if GC
            dWSE_n = NaN
            if FF === :diamond
                dWSE_n = _diamond_dn(lev, M, e, wse_ci, wse_cj)
            elseif FF === :diamond_wetdry
                dWSE_n = diamond_stencil_wet_v(M.dtab, e, M.vwet) ?
                         _diamond_dn(lev, M, e, wse_ci, wse_cj) :
                         M.cos_theta[e] * (wse_ci - wse_cj)
            end
            if isnan(dWSE_n)
                gx_f = 0.5 * (M.grad_wse[1, ci] + M.grad_wse[1, cj])
                gy_f = 0.5 * (M.grad_wse[2, ci] + M.grad_wse[2, cj])
                Vhat_dot = gx_f * M.skew_x[e] + gy_f * M.skew_y[e]
                dWSE_n   = M.cos_theta[e] * (wse_ci - wse_cj) - M.alpha * M.L[e] * Vhat_dot
            end
            h_flow = max(wse_ci, wse_cj) - sill
            Q, q_stored = _bates_flux_limited_corrected(
                q_prev_eff, h_flow, dWSE_n, M.width[e], M.L[e],
                _face_n_std(M.fharm, M.manning_n[ci], M.manning_n[cj]), dt, depth_donor;
                vol_limit_divisor = M.max_nb, q_t = q_t, vector_friction = VF)
        else
            Q, q_stored = _bates_flux_limited(
                q_prev_eff, wse_ci, wse_cj, sill, M.width[e], M.L[e], M.cos_theta[e],
                _face_n_std(M.fharm, M.manning_n[ci], M.manning_n[cj]), dt, depth_donor;
                vol_limit_divisor = M.max_nb, q_t = q_t, vector_friction = VF)
        end
        M.flux[e] = q_stored                   # Fix C
        ev = Q * dt
        ev_raw = ev
        if !POS && !iszero(ev)                 # per-edge donor cap
            ev = ev > 0.0 ? min(ev,  T(M.volume[cj] / M.donor_div)) :
                            max(ev, T(-M.volume[ci] / M.donor_div))
        end
        M.edge_vol[e] = ev
        if M.stats                             # D1b: which limiters bound (no effect on results)
            hs = max(max(wse_ci, wse_cj) - sill, 1e-6)
            fl = LF_WET
            qmax = hs * sqrt(_G * hs) * FROUDE_LIMIT
            if VF
                hypot(q_stored, q_t) >= qmax * (1 - 1e-12) && (fl |= LF_FROUDE)
            else
                abs(q_stored) == qmax && (fl |= LF_FROUDE)
            end
            depth_donor > 0.0 &&
                abs(q_stored) == (depth_donor * M.width[e]) / (M.max_nb * dt) && (fl |= LF_FIXB)
            ev != ev_raw && (fl |= LF_DONOR)
            GC && FF === :diamond_wetdry && !diamond_stencil_wet_v(M.dtab, e, M.vwet) && (fl |= LF_WD)
            M.lflag[e] = fl; M.lhf[e] = hs
        end
    end
    return nothing
end

# Launch over all edges with the options as compile-time constants (function
# barrier: `opts` is concrete inside).
function _face_flux_std_all!(opts::StdOpts, M, ne::Int, dt::Float64)   # CPU step: Float64
    @batch per=core for e in 1:ne
        _face_flux_std!(e, opts, M, dt)
    end
    return nothing
end

# Active-edge list mode (WP4 stage 3): the same kernel over act[1:n_act].
function _face_flux_std_list!(opts::StdOpts, M, act::Vector{Int}, n_act::Int, dt::Float64)
    @batch per=core for j in 1:n_act
        _face_flux_std!(act[j], opts, M, dt)
    end
    return nothing
end

"""
    SGSOpts{GC, QCC, VF, POS, K2D, PG, CR, MOM}

SGS (R–A kernel) options as type parameters: gradient correction (Bool),
consistent Q-centring (Bool; otherwise `_q_centred` with whatever partner
signs the edge list holds), vector friction (Bool), positivity limiting (Bool),
2-D conveyance (Bool; `SGS_CONVEYANCE[]`, see `_sgs_radius`), flow-path geometry
(`:off`, `:cell` or `:face`; `SGS_PATH[]`, `SGS_PATH_LEVEL[]`, see `_sgs_path`), critical-flow limit (Bool;
`SGS_CRITICAL[]`, see `_sgs_critical_q`; 0.8.0), momentum terms (Symbol,
`:none | :advection`; `--sgs-momentum`, Track M: the state's
`sgs_mom.mode`, surfacewater/sgs_momentum.jl). `_face_flux_sgs!` below is the
`:none` kernel; the other is in sgs_momentum.jl.
"""
struct SGSOpts{GC, QCC, VF, POS, K2D, PG, CR, MOM} end

SGSOpts(state::FlowState) =
    SGSOpts{state.gradient_correction, state.q_centre_mode === :consistent,
            state.friction_model === :vector, state.limiter !== :legacy,
            SGS_CONVEYANCE[] === :twod, SGS_PATH[] ? SGS_PATH_LEVEL[] : :off, SGS_CRITICAL[],
            state.sgs_mom === nothing ? :none : state.sgs_mom.mode}()

function _sgs_arrays(state::FlowState, ws::StepWorkspace)
    E = state.edges
    return (ci = E.cell_i, cj = E.cell_j, width = E.width, L = E.L, cos_theta = E.cos_theta,
            sill = E.sill, nf_x = E.nf_x, nf_y = E.nf_y, skew_x = E.skew_x, skew_y = E.skew_y,
            col_i = E.collinear_i, col_j = E.collinear_j, edges = _edge_view(E),
            elevation = state.elevation, volume = state.volume, manning_n = state.manning_n,
            fharm = state.friction_face === :harmonic,
            qvec_u = state.qvec_u, qvec_v = state.qvec_v, grad_wse = state.grad_wse,
            tables = state.sgs_tables, slot_i = ws.slot_i, slot_j = ws.slot_j, wse = ws.wse,
            flux_Q = E.flux_Q, flux_Q_prev = ws.flux_prev, edge_vol = ws.edge_vol,
            face_A = ws.face_A, wcx = ws.wcx, wcy = ws.wcy, wfrac = ws.wfrac,
            e_dx = ws.e_dx, e_dy = ws.e_dy,
            theta = state.q_centre_theta, alpha = state.gradient_correction_alpha,
            donor_div = _donor_edge_divisor(state),
            stats = LIMITER_STATS[], lflag = _lf_flag(), lhf = _lf_hf())   # D1b (--limiter-stats)
end

# Levels of an SGS face (0.21.0, surfacewater/precision.jl, sgs_device.jl).
# AbsLevels: the tables' own absolute levels, as always. RelLevels: each
# cell's table (`_sgs_flat(…; rel = true)`) and level (`M.wse`) are relative
# to the cell's datum d (its z_min); a face works in cell i's datum, from the
# offsets differenced in Float64 when the arrays are built: dzji = d_j − d_i
# (cell j's levels → cell i's) and sill_r = sill − d_i.
@inline _sgs_sill(::AbsLevels, M, e) = @inbounds M.sill[e]
@inline _sgs_sill(::RelLevels, M, e) = @inbounds M.sill_r[e]
@inline _sgs_j2i(::AbsLevels, M, e, x) = x
@inline _sgs_j2i(::RelLevels, M, e, x) = @inbounds x + M.dzji[e]
@inline _sgs_i2j(::AbsLevels, M, e, x) = x
@inline _sgs_i2j(::RelLevels, M, e, x) = @inbounds x - M.dzji[e]

"""
    _face_flux_sgs!(e, opts, M, dt)

Phase A of `step_sgs!` for edge `e` (R–A kernel; Q in M.flux_Q[e], edge volume
after the donor cap with Fix C back-propagation in M.edge_vol[e]). Transcribed
from the stage-1 loop body; bit-identical to it. Written for any float type
and both level formulations (0.21.0; `_sgs_sill`, `_sgs_j2i`): T is
M.flux_Q's.
"""
@inline function _face_flux_sgs!(e::Int, ::SGSOpts{GC, QCC, VF, POS, K2D, PG, CR, :none}, M,
                                 dt_in) where {GC, QCC, VF, POS, K2D, PG, CR}
    T = eltype(M.flux_Q); dt = convert(T, dt_in); lev = _lev(M)
    @fp T @inbounds begin
        ci = M.ci[e]; cj = M.cj[e]
        M.face_A[e] = 0.0                      # set below if the face is wet
        if isnan(M.elevation[ci]) || isnan(M.elevation[cj])
            M.edge_vol[e] = 0.0                # flux_Q left as is (as before)
            M.stats && (M.lflag[e] = 0x00)
            return nothing
        end
        ti = _tab(M.tables, ci); tj = _tab(M.tables, cj)   # SGSTable, or views on a device (WP5)
        z_sill = _sgs_sill(lev, M, e)                      # levels in cell i's datum from here on
        zmin_j = _sgs_j2i(lev, M, e, tj.z_min)
        isnan(z_sill) && (z_sill = min(ti.z_min, zmin_j))
        if isnan(M.width[e]) || isnan(M.L[e]) || isnan(M.cos_theta[e])
            M.edge_vol[e] = 0.0
            M.stats && (M.lflag[e] = 0x00)
            return nothing
        end
        # Bug 48/49: a dry cell's effective WSE clears the sill and its own floor
        wse_ci_eff = M.volume[ci] > 0.0 ? M.wse[ci] : max(z_sill, ti.z_min)
        wse_cj_eff = M.volume[cj] > 0.0 ? _sgs_j2i(lev, M, e, M.wse[cj]) : max(z_sill, zmin_j)
        if M.volume[ci] <= 0.0 && M.volume[cj] <= 0.0
            M.edge_vol[e] = 0.0
            M.flux_Q[e] = 0.0
            M.stats && (M.lflag[e] = 0x00)
            return nothing
        end
        wse_flow = max(wse_ci_eff, wse_cj_eff)
        # One table per face (layout 3); both cells hold the same one.
        A_edge, P_edge, K_edge = A5Grid.face_apk(ti, M.slot_i[e], wse_flow)
        R_edge = _sgs_radius(A_edge, P_edge, K_edge, K2D)
        L_e = M.L[e]; ct_e = M.cos_theta[e]
        a_p = 1.0
        if PG === :face                        # flow path of partly wet cells, at the face's level (0.17.0)
            wse_flow_j = _sgs_i2j(lev, M, e, wse_flow)     # (cell j's table: in its datum)
            cxi, cyi = wet_centroid(ti, wse_flow); cxj, cyj = wet_centroid(tj, wse_flow_j)
            a_p, L_g = _sgs_path(M.e_dx[e], M.e_dy[e], M.nf_x[e], M.nf_y[e], L_e, ct_e, cxi, cyi, cxj, cyj,
                                 wetted_area_from_wse(ti, wse_flow) / ti.cell_area,
                                 wetted_area_from_wse(tj, wse_flow_j) / tj.cell_area)
        elseif PG === :cell                    # … at each cell's own level (0.7.0–0.16.x)
            a_p, L_g = _sgs_path(M.e_dx[e], M.e_dy[e], M.nf_x[e], M.nf_y[e], L_e, ct_e,
                                 M.wcx[ci], M.wcy[ci], M.wcx[cj], M.wcy[cj], M.wfrac[ci], M.wfrac[cj])
        end
        if PG !== :off
            A_edge *= a_p
            # the flux functions take the centre distance (× cos θ in the uncorrected one)
            L_e = L_g
            GC || (ct_e = 1.0)
        end
        # (for the time-step limit, which divides by the centre distance)
        M.face_A[e] = wse_flow - z_sill > HFLOW_THRESHOLD ? A_edge * M.L[e] / L_e : 0.0
        Q_prev_eff = QCC ?
            _q_centred_consistent(M.flux_Q_prev, e, M.edges, M.qvec_u, M.qvec_v, M.theta;
                                  volumetric = true) :
            _q_centred(M.flux_Q_prev, e, M.col_i[e], M.col_j[e], M.theta)
        Q_t = VF ? 0.5 * ((M.qvec_v[ci] + M.qvec_v[cj]) * M.nf_x[e] -
                          (M.qvec_u[ci] + M.qvec_u[cj]) * M.nf_y[e]) * M.width[e] : 0.0
        Q_new = if GC
            gx_f = 0.5 * (M.grad_wse[1, ci] + M.grad_wse[1, cj])
            gy_f = 0.5 * (M.grad_wse[2, ci] + M.grad_wse[2, cj])
            Vhat_dot = gx_f * M.skew_x[e] + gy_f * M.skew_y[e]
            dWSE_n   = M.cos_theta[e] * (wse_ci_eff - wse_cj_eff) - M.alpha * M.L[e] * Vhat_dot
            h_flow = wse_flow - z_sill
            _manning_flux_ra_corrected(Q_prev_eff, h_flow, A_edge, R_edge, dWSE_n, L_e,
                                       _face_n_mean(M.fharm, M.manning_n[ci], M.manning_n[cj]),
                                       dt; Q_t = Q_t, vector_friction = VF)
        else
            _manning_flux_ra(Q_prev_eff, wse_ci_eff, wse_cj_eff, z_sill, A_edge, R_edge,
                             L_e, ct_e,
                             _face_n_mean(M.fharm, M.manning_n[ci], M.manning_n[cj]),
                             dt; Q_t = Q_t, vector_friction = VF)
        end
        crit = false
        if CR && Q_new != 0.0                  # critical-flow limit (0.8.0)
            # Q > 0 runs from j to i: the energy level is the upstream cell's
            E_up = Q_new > 0.0 ? wse_cj_eff : wse_ci_eff
            Q_c = _sgs_critical_q(A5Grid.face_crit(ti, M.slot_i[e], E_up)) * a_p
            if abs(Q_new) > Q_c
                Q_new = copysign(Q_c, Q_new); crit = true
            end
        end
        M.flux_Q[e] = Q_new
        ev = Q_new * dt
        ev_raw = ev
        if !POS && !iszero(ev)                 # donor cap, Fix C back-propagation
            if ev > 0.0
                ev_capped = min(ev, T(M.volume[cj] / M.donor_div))
                ev_capped < ev && (M.flux_Q[e] = ev_capped / dt)
            else
                ev_capped = max(ev, T(-M.volume[ci] / M.donor_div))
                ev_capped > ev && (M.flux_Q[e] = ev_capped / dt)
            end
            ev = ev_capped
        end
        M.edge_vol[e] = ev
        if M.stats                             # D1b (no effect on results)
            hs = wse_flow - z_sill
            M.lflag[e] = (hs > HFLOW_THRESHOLD && A_edge > 1e-6 ? LF_WET : 0x00) |
                         (ev != ev_raw ? LF_DONOR : 0x00) | (crit ? LF_FROUDE : 0x00)
            M.lhf[e] = hs
        end
    end
    return nothing
end

function _face_flux_sgs_all!(opts::SGSOpts, M, ne::Int, dt::Float64)
    @batch per=core for e in 1:ne
        _face_flux_sgs!(e, opts, M, dt)
    end
    return nothing
end

function _face_flux_sgs_list!(opts::SGSOpts, M, act::Vector{Int}, n_act::Int, dt::Float64)
    @batch per=core for j in 1:n_act
        _face_flux_sgs!(act[j], opts, M, dt)
    end
    return nothing
end
