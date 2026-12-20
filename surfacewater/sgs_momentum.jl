# surfacewater/sgs_momentum.jl
# ----------------------------
# Track M: momentum terms on SGS faces, `--sgs-momentum advection`
# (docs/HYDRAULICS.md §9.8; design: projectinstructions/
# FloodA5_SGS_Momentum_Design_2026-12.md). The default `none` does not come
# here: its kernel is `_face_flux_sgs!(…, ::SGSOpts{…, :none}, …)` in
# kernels.jl, unchanged.
#
# Per step, before Phase A (`step_sgs!`), three passes, each writing only its
# own index (face or cell) and reading what the previous pass wrote:
#   A0 faces  `_sgs_mom_face_k!`    the kernel's flow area A* and length L* at
#                                   this step's levels, the face velocity
#                                   u = U/A* (U = −Q, along the normal i → j)
#   A1 cells  `_sgs_mom_perot_k!`   the cell velocity ū (Perot, volume weighted)
#   A2 cells  `_sgs_mom_inflow_k!`  what flows into each cell: Φ = Σ|Q|, the
#                                   momentum M = Σ|Q|·v and kinetic energy
#                                   Σ|Q|·|v|²/2 at its inflow faces
# then Phase A with the face terms (`_face_flux_sgs!` for MOM ≠ :none, below).
# Everything is a function of the start-of-step discharges and volumes: there
# is no state of its own. The time step (`_sgs_mom_speed_k`) reads the wet
# centroids of the last step's start (`ws.wcx`, `ws.wcy`), so a checkpoint of
# an advection run holds them (0.22.0).
#
# 0.22.0: the same kernel bodies run on the device backends (sgs_device.jl
# `_sgs_step!`, `_cfl_rate_sgs_k!`), as the R–A step's do. They are written for
# any float type (`@fp`, T from one of their arrays; volumes stay Float64 and
# are rounded to T where they enter) and both level formulations
# (`_sgs_sill`, `_sgs_j2i`, `_sgs_i2j`: the identity under AbsLevels, so the
# CPU's Float64 arithmetic is the 0.19.0 one). The boundary sides come from
# `state.ghost_edges` on the CPU and from flat arrays on a device
# (`_sgs_mom_side`).

"The values of `--sgs-momentum`."
const SGS_MOMENTUM_MODES = (:none, :advection)

"Face flow depth (m) over which the momentum terms ramp in (ω = clamp(h/0.05, 0, 1))."
const SGS_ADV_DEPTH = 0.05

"Depth (m) below which face and cell velocities are desingularised (as SWE_HVEL)."
const SGS_VEL_DEPTH = 0.01

"Width of the blend between the momentum and the energy form, in |u|/w − 1."
const SGS_ADV_BAND = 0.1

function _check_sgs_momentum(mode::Symbol)
    # `loss` (a form-loss-only variant) was in unreleased builds of Track M only
    mode === :loss &&
        throw(ArgumentError("--sgs-momentum loss was removed before release (HYDRAULICS §9.8); " *
                            "use none or advection (a run, checkpoint or output that names it " *
                            "came from an unreleased build)"))
    mode in SGS_MOMENTUM_MODES ||
        throw(ArgumentError("sgs_momentum must be :none or :advection (got :$mode)"))
    return nothing
end

"""
    _sgs_mom_work(faces, state, mode) → SGSMomWork

The momentum terms' arrays for `state` (`SGSMomWork`): `faces` is the
interior faces' polygon geometry (`_swe_face_geometry`: normals, midpoint
offsets; its arrays are used, not copied), the ghost CSR from
`state.ghost_edges`, and zeroed scratch.
"""
function _sgs_mom_work(faces, state::FlowState, mode::Symbol)::SGSMomWork
    _check_sgs_momentum(mode)
    mode === :none && throw(ArgumentError("no SGS momentum work under :none"))
    E = state.edges; ne = E.n_edges; n = length(state.cell_ids)
    length(faces.nx) == ne || error("SGS momentum: face geometry has $(length(faces.nx)) faces; the state has $ne")
    alpha = Vector{Float64}(undef, ne)
    @inbounds for e in 1:ne
        nx = faces.nx[e]; ny = faces.ny[e]
        li = faces.rxi[e] * nx + faces.ryi[e] * ny        # centre i → face, along the normal
        lj = -(faces.rxj[e] * nx + faces.ryj[e] * ny)     # face → centre j
        li = li > 0.0 ? li : 0.0; lj = lj > 0.0 ? lj : 0.0   # (NaN → 0)
        alpha[e] = li + lj > 0.0 ? li / (li + lj) : 0.5
    end
    G = state.ghost_edges; ng = length(G)
    cnt = zeros(Int, n)
    for g in G; cnt[g.cell_index] += 1; end
    gptr = Vector{Int}(undef, n + 1); gptr[1] = 1
    for i in 1:n; gptr[i + 1] = gptr[i] + cnt[i]; end
    gface = zeros(Int, ng); fill!(cnt, 0)
    for (k, g) in enumerate(G)
        c = g.cell_index; gface[gptr[c] + cnt[c]] = k; cnt[c] += 1
    end
    z(k) = zeros(k)
    return SGSMomWork(mode, faces.nx, faces.ny, faces.rxi, faces.ryi, faces.rxj, faces.ryj, alpha,
                      gptr, gface, z(ne), z(ne), z(ne),
                      z(n), z(n), z(n), z(n), z(n), z(n))
end

"The arrays the momentum passes and kernel read, merged into the SGS kernel's (`_sgs_arrays`)."
function _sgs_mom_arrays(state::FlowState, ws::StepWorkspace, sm::SGSMomWork)
    cptr, cedge = _cell_csr!(state, ws)
    return merge(_sgs_arrays(state, ws),
                 (mnx = sm.nx, mny = sm.ny, rxi = sm.rxi, ryi = sm.ryi, rxj = sm.rxj, ryj = sm.ryj,
                  alpha_i = sm.alpha_i, gptr = sm.gptr, gface = sm.gface, ghosts = state.ghost_edges,
                  Astar = sm.Astar, Lstar = sm.Lstar, ustar = sm.ustar, ubx = sm.ubx, uby = sm.uby,
                  Phi = sm.Phi, Mx = sm.Mx, My = sm.My, Ein = sm.Ein,
                  cptr = cptr, cedge = cedge))
end

"""
    _sgs_mom_device_arrays(state, sm) → NamedTuple

The momentum terms' arrays for a device (`_sgs_device_args`; 0.22.0): those of
`_sgs_mom_arrays` less the CPU's ghost-edge structs, with the boundary sides'
geometry as flat arrays (`g_nx`, `g_ny`, `g_rx`, `g_ry`; their discharges are
the device's `g_fprev`, `g_isQ`, `g_width`).
"""
function _sgs_mom_device_arrays(state::FlowState, sm::SGSMomWork)
    G = state.ghost_edges
    return (mnx = sm.nx, mny = sm.ny, rxi = sm.rxi, ryi = sm.ryi, rxj = sm.rxj, ryj = sm.ryj,
            alpha_i = sm.alpha_i, gptr = sm.gptr, gface = sm.gface,
            Astar = sm.Astar, Lstar = sm.Lstar, ustar = sm.ustar, ubx = sm.ubx, uby = sm.uby,
            Phi = sm.Phi, Mx = sm.Mx, My = sm.My, Ein = sm.Ein,
            g_nx = Float64[g.nx for g in G], g_ny = Float64[g.ny for g in G],
            g_rx = Float64[g.rx for g in G], g_ry = Float64[g.ry for g in G])
end

"""
    _sgs_mom_side(a, g) → (q, nx, ny, rx, ry)

Boundary side g (a ghost edge) of the momentum passes: its discharge out of
the cell q (m³/s; `flux_prev`, × width for a q-flux) and its outward normal
and midpoint offset. The CPU's arrays hold the ghost-edge structs
(`ghosts`); a device's the flat arrays of `_sgs_mom_device_arrays`.
"""
@inline function _sgs_mom_side(a::NamedTuple{names}, g::Int) where {names}
    @inbounds if Base.sym_in(:g_nx, names)
        fp = a.g_fprev[g]
        return (a.g_isQ[g] ? fp : fp * a.g_width[g]), a.g_nx[g], a.g_ny[g], a.g_rx[g], a.g_ry[g]
    else
        ge = a.ghosts[g]
        return (ge.is_Q_flux ? ge.flux_prev : ge.flux_prev * ge.width), ge.nx, ge.ny, ge.rx, ge.ry
    end
end

# ── Shared geometry: the R–A kernel's flow area and lengths ─────────────────

"""
    _sgs_mom_geom(e, ti, tj, ci, cj, wse_flow, PG, GC, K2D, M) → (A, R, L, ct, a_p, Lstar)

The flow area (after the flow-path factor `a_p`), hydraulic radius, the
length and cosine the flux function takes, and `Lstar`, the length the
pressure term acts over (L·max(ct, 0.1) for the two-point gradient; L for
the corrected one) — exactly as `_face_flux_sgs!` computes them (`PG`, the
flow-path option: `:face`, `:cell` or `:off`). `wse_flow` is in cell i's
datum (RelLevels: cell j's table is read at it moved into j's, `_sgs_i2j`).
"""
@inline function _sgs_mom_geom(e::Int, ti, tj, ci::Int, cj::Int, wse_flow,
                               ::Val{PG}, ::Val{GC}, ::Val{K2D}, M) where {PG, GC, K2D}
    T = typeof(wse_flow); lev = _lev(M)
    @fp T @inbounds begin
        A_edge, P_edge, K_edge = A5Grid.face_apk(ti, M.slot_i[e], wse_flow)
        R_edge = _sgs_radius(A_edge, P_edge, K_edge, K2D)
        L_e = M.L[e]; ct_e = M.cos_theta[e]
        a_p = 1.0
        if PG === :face
            wse_flow_j = _sgs_i2j(lev, M, e, wse_flow)
            cxi, cyi = wet_centroid(ti, wse_flow); cxj, cyj = wet_centroid(tj, wse_flow_j)
            a_p, L_g = _sgs_path(M.e_dx[e], M.e_dy[e], M.nf_x[e], M.nf_y[e], L_e, ct_e, cxi, cyi, cxj, cyj,
                                 wetted_area_from_wse(ti, wse_flow) / ti.cell_area,
                                 wetted_area_from_wse(tj, wse_flow_j) / tj.cell_area)
        elseif PG === :cell
            a_p, L_g = _sgs_path(M.e_dx[e], M.e_dy[e], M.nf_x[e], M.nf_y[e], L_e, ct_e,
                                 M.wcx[ci], M.wcy[ci], M.wcx[cj], M.wcy[cj], M.wfrac[ci], M.wfrac[cj])
        end
        if PG !== :off
            A_edge *= a_p
            L_e = L_g
            GC || (ct_e = 1.0)
        end
        Lstar = GC ? L_e : L_e * max(ct_e, 0.1)
        return A_edge, R_edge, L_e, ct_e, a_p, Lstar
    end
end

"Face velocity U·A/max(A², (w·h_ε)²) (desingularised, as SWE_HVEL)."
@inline function _sgs_mom_vel(U, A, w)
    T = typeof(U)
    return @fp T U * A / max(A * A, (w * SGS_VEL_DEPTH)^2)
end

# ── A0: faces ────────────────────────────────────────────────────────────────

@inline function _sgs_mom_face_k!(e::Int, ::SGSOpts{GC, QCC, VF, POS, K2D, PG, CR, MOM},
                                  M) where {GC, QCC, VF, POS, K2D, PG, CR, MOM}
    T = eltype(M.ustar); lev = _lev(M)
    @fp T @inbounds begin
        M.Astar[e] = 0.0; M.Lstar[e] = M.L[e]; M.ustar[e] = 0.0
        ci = M.ci[e]; cj = M.cj[e]
        (isnan(M.elevation[ci]) || isnan(M.elevation[cj])) && return nothing
        ti = _tab(M.tables, ci); tj = _tab(M.tables, cj)
        z_sill = _sgs_sill(lev, M, e)                      # levels in cell i's datum (kernels.jl)
        zmin_j = _sgs_j2i(lev, M, e, tj.z_min)
        isnan(z_sill) && (z_sill = min(ti.z_min, zmin_j))
        (isnan(M.width[e]) || isnan(M.L[e]) || isnan(M.cos_theta[e])) && return nothing
        (M.volume[ci] <= 0.0 && M.volume[cj] <= 0.0) && return nothing
        wse_ci_eff = M.volume[ci] > 0.0 ? M.wse[ci] : max(z_sill, ti.z_min)
        wse_cj_eff = M.volume[cj] > 0.0 ? _sgs_j2i(lev, M, e, M.wse[cj]) : max(z_sill, zmin_j)
        wse_flow = max(wse_ci_eff, wse_cj_eff)
        A, _, L_e, _, _, Lstar = _sgs_mom_geom(e, ti, tj, ci, cj, wse_flow, Val(PG), Val(GC), Val(K2D), M)
        (wse_flow - z_sill > HFLOW_THRESHOLD && A > 1e-6) || return nothing
        M.Astar[e] = A; M.Lstar[e] = Lstar
        # the face velocity: the stored Q over the area it was computed with
        # (the last step's, as `_sgs_mom_rescale`)
        A_u = M.face_A[e] * L_e / M.L[e]
        M.ustar[e] = _sgs_mom_vel(-M.flux_Q[e], A_u, M.width[e])
    end
    return nothing
end

# ── A1: cell velocity (Perot, volume weighted) ───────────────────────────────

"""
    _sgs_mom_perot_k!(i, a)

ū_i = P·V/max(V², (a_wet·h_ε)²), P = Σ_k r_k Q_k^out over the cell's sides
(interior faces and open boundary sides): exact for uniform flow on any
planar polygon (∮ x (u·n) ds = A u), and the volume mean of the velocity
where the flow is divergence-free in the cell. r_k is the side's midpoint
less the centre, moved along the side by the wetted area's offset δ (its
centroid less the centre): r_k − (n̂_k·δ)n̂_k, the point the side's flow
crosses taken level with the wet centroid. Without the move, a partly wet
cell (water in a strip beside a wall) overstates its velocity across the
strip several times over, and the advection of that velocity downstream
grows a cross-channel oscillation (channel_constriction, 25 m blocks). Capped at twice the fastest of its faces' normal velocities (a convex
polygon has a side whose normal is within 60° of any direction, so uniform
flow is never capped; the cap bounds nearly empty cells).
"""
@inline function _sgs_mom_perot_k!(i::Int, a)
    T = eltype(a.ubx)
    @fp T @inbounds begin
        Px = 0.0; Py = 0.0; umax = 0.0
        dx = a.wcx[i]; dy = a.wcy[i]           # wetted area's centroid − centre
        for k in a.cptr[i]:a.cptr[i + 1] - 1
            e = a.cedge[k]; Q = a.flux_Q[e]
            nx = a.mnx[e]; ny = a.mny[e]; dn = nx * dx + ny * dy
            if a.ci[e] == i                    # outward = along n̂ = −Q
                Px -= (a.rxi[e] - dn * nx) * Q; Py -= (a.ryi[e] - dn * ny) * Q
            else
                Px += (a.rxj[e] - dn * nx) * Q; Py += (a.ryj[e] - dn * ny) * Q
            end
            u = abs(a.ustar[e]); u > umax && (umax = u)
        end
        for k in a.gptr[i]:a.gptr[i + 1] - 1
            q, gnx, gny, grx, gry = _sgs_mom_side(a, a.gface[k])
            q > 0.0 || continue
            dn = gnx * dx + gny * dy
            Px += (grx - dn * gnx) * q; Py += (gry - dn * gny) * q
        end
        V = T(a.volume[i])                     # (Float64 at any precision: rounded once)
        aw = a.wfrac[i] * _tab(a.tables, i).cell_area
        den = max(V * V, (aw * SGS_VEL_DEPTH)^2)
        ux = 0.0; uy = 0.0
        if V > 0.0 && den > 0.0
            ux = Px * V / den; uy = Py * V / den
            s = sqrt(ux * ux + uy * uy)
            if s > 2.0 * umax
                f = s > 0.0 ? 2.0 * umax / s : 0.0
                ux *= f; uy *= f
            end
        end
        a.ubx[i] = ux; a.uby[i] = uy
    end
    return nothing
end

# ── A2: what flows into each cell ────────────────────────────────────────────

"""
    _sgs_mom_inflow_k!(i, a, Val(mode))

Over the faces through which water enters cell i (from cell b): Φ = Σ|Q|,
M = Σ|Q|·v, Ein = Σ|Q|·|v|²/2, with v the velocity at the face — its own
normal velocity u_k and the tangential part of the upstream cell's vector,
v = ū_b + (u_k − ū_b·n̂)n̂ (= u in uniform flow).
Open boundary sides are outflow only; sources are not counted.
"""
@inline function _sgs_mom_inflow_k!(i::Int, a, ::Val{MOM}) where {MOM}
    T = eltype(a.Phi)
    @fp T @inbounds begin
        Phi = 0.0; Mx = 0.0; My = 0.0; Ein = 0.0
        for k in a.cptr[i]:a.cptr[i + 1] - 1
            e = a.cedge[k]; Q = a.flux_Q[e]
            if a.ci[e] == i
                qo = -Q; b = a.cj[e]
            else
                qo = Q; b = a.ci[e]
            end
            if qo < 0.0
                q = -qo
                Phi += q
                nx = a.mnx[e]; ny = a.mny[e]
                bx = a.ubx[b]; by = a.uby[b]
                dn = a.ustar[e] - (bx * nx + by * ny)
                vx = bx + dn * nx; vy = by + dn * ny
                Mx += q * vx; My += q * vy
                Ein += q * 0.5 * (vx * vx + vy * vy)
            end
        end
        a.Phi[i] = Phi; a.Mx[i] = Mx; a.My[i] = My; a.Ein[i] = Ein
    end
    return nothing
end

"""
    _sgs_mom_passes!(be, a, n, ne, opts)

Passes A0–A2 on backend `be` over the arrays `a` (`n` cells, `ne` faces);
nothing under `:none`. Shared by the CPU step (`_sgs_mom_prepass!`) and the
device step (`_sgs_step!`).
"""
_sgs_mom_passes!(be::ComputeBackend, a, n::Int, ne::Int, ::SGSOpts{GC, QCC, VF, POS, K2D, PG, CR, :none}) where
    {GC, QCC, VF, POS, K2D, PG, CR} = nothing
function _sgs_mom_passes!(be::ComputeBackend, a, n::Int, ne::Int,
                          opts::SGSOpts{GC, QCC, VF, POS, K2D, PG, CR, MOM}) where {GC, QCC, VF, POS, K2D, PG, CR, MOM}
    foreach_index!(be, ne, _sgs_mom_face_k!, opts, a)
    foreach_index!(be, n, _sgs_mom_perot_k!, a)
    foreach_index!(be, n, _sgs_mom_inflow_k!, a, Val(MOM))
    return nothing
end

"""
    _sgs_mom_prepass!(state, ws, sm) → NamedTuple

Passes A0–A2 for this step (after Step 0 and the gradients, before Phase A);
returns the arrays Phase A reads (`_sgs_mom_arrays`).
"""
function _sgs_mom_prepass!(state::FlowState, ws::StepWorkspace, sm::SGSMomWork)
    a = _sgs_mom_arrays(state, ws, sm)
    n = length(state.cell_ids); ne = state.edges.n_edges
    _sgs_mom_passes!(CPUThreads(), a, n, ne, SGSOpts(state))
    return a
end

# ── Phase A with the momentum terms ──────────────────────────────────────────

"""
    _manning_flux_ra_mom(Q_prev, wse_i, wse_j, z_sill, A, R, L, ct, n, dt, num_add, den_add; Q_t, vector_friction)

`_manning_flux_ra` with the momentum terms added to its numerator and
denominator (a separate function, so that the `none` path keeps its own
arithmetic).
"""
@inline function _manning_flux_ra_mom(Q_prev::T, wse_i::T, wse_j::T, z_sill::T,
                                      A::T, R::T, L::T, cos_theta::T,
                                      n_mann::T, dt::T, num_add::T, den_add::T;
                                      Q_t::T = zero(T), vector_friction::Bool = false)::T where {T<:AbstractFloat}
    @fp T begin                       # 0.22.0: any float type (as _manning_flux_ra)
    h_flow = max(wse_i, wse_j) - z_sill
    (h_flow <= HFLOW_THRESHOLD || A <= 1e-6) && return 0.0
    R = max(R, 1e-4)
    dWSE  = wse_i - wse_j
    L_eff = L * max(cos_theta, 0.1)
    numerator   = Q_prev - _G * A * dt * dWSE / L_eff + num_add
    denominator = 1.0 + _G * dt * n_mann^2 *
                  _friction_q(Q_prev, Q_t, vector_friction) / (R^(4.0/3.0) * A) + den_add
    return numerator / denominator
    end
end

"`_manning_flux_ra_corrected` with the momentum terms (see `_manning_flux_ra_mom`)."
@inline function _manning_flux_ra_corrected_mom(Q_prev::T, h_flow::T, A::T, R::T,
                                                dWSE_n::T, L::T, n_mann::T, dt::T,
                                                num_add::T, den_add::T;
                                                Q_t::T = zero(T), vector_friction::Bool = false)::T where {T<:AbstractFloat}
    @fp T begin                       # 0.22.0: any float type
    (h_flow <= HFLOW_THRESHOLD || A <= 1e-6) && return 0.0
    R_safe = max(R, 1e-4)
    numerator   = Q_prev - _G * A * dt * dWSE_n / L + num_add
    denominator = 1.0 + _G * dt * n_mann^2 *
                  _friction_q(Q_prev, Q_t, vector_friction) / (R_safe^(4.0/3.0) * A) + den_add
    return numerator / denominator
    end
end

"""
    _sgs_mom_terms(e, ci, cj, Qn, A, Lstar, h_flow, dt, Val(MOM), M) → (num_add, den_add)

The momentum terms of face e for the R–A update (stored convention: Q > 0
from j to i). With s = sign(Qn), c the upstream cell, u = |u_f| (A0),
ω = clamp(h_flow/0.05, 0, 1):

w = max(0, (M_c·d̂)/Φ_c), d̂ = −s·n̂ the flow direction: the
inflow velocity of the upstream cell along the face. Momentum form
(expansion, uniform flow; Stelling & Duinmeijer 2003 in the face-velocity
upwind form): V_u du/dt = Φ_c (w − u), implicit in u, V_u = α_i V_i + α_j V_j.
Energy form (contraction, u > w): du/dt = −(u·u_f − w²)/(2 L*). Blended by
β = clamp((u/w − 1)/0.1, 0, 1).
"""
@inline function _sgs_mom_terms(e::Int, ci::Int, cj::Int, Qn, A, Lstar,
                                h_flow, dt, ::Val{MOM}, M) where {MOM}
    T = typeof(Qn)
    @fp T @inbounds begin
        (Qn != 0.0 && h_flow > HFLOW_THRESHOLD && A > 1e-6 && Lstar > 0.0) || return 0.0, 0.0
        om = min(h_flow / SGS_ADV_DEPTH, 1.0)
        c = Qn > 0.0 ? cj : ci                 # Q > 0 runs from j to i
        uf = abs(M.ustar[e])
        s = Qn > 0.0 ? 1.0 : -1.0
        Phi = M.Phi[c]
        w = 0.0
        if Phi > 0.0
            w = -s * (M.Mx[c] * M.mnx[e] + M.My[c] * M.mny[e]) / Phi
            w = w > 0.0 ? w : 0.0
        end
        beta = w > 0.0 ? clamp((uf / w - 1.0) / SGS_ADV_BAND, 0.0, 1.0) : 1.0
        ai = M.alpha_i[e]
        Vu = T(ai * M.volume[ci] + (1.0 - ai) * M.volume[cj])   # (volumes Float64: rounded once)
        rm = Vu > 0.0 ? Phi / Vu : 0.0
        num = dt * om * s * A * ((1.0 - beta) * rm * w + beta * w * w / (2.0 * Lstar))
        den = dt * om * ((1.0 - beta) * rm + beta * uf / (2.0 * Lstar))
        return num, den
    end
end

"""
    _sgs_mom_rescale(Q, A, A_old, w, h_flow) → Q·A/A_old (desingularised, ramped)

The R–A update carries the discharge Q from step to step. In Q the
shallow-water momentum equation is Q_t = A u_t + u A_t: besides the advection
terms (A u ∂u/∂x, `_sgs_mom_terms`) it has u ∂A/∂t. Taking the stored Q as
A_old·u (A_old the face's flow area of the last step, `face_A`) and starting
the update from A·u (its flow area now) puts that term in, so the update is
u's: u_new = u − Δt (g ∂η/∂x + u ∂u/∂x + friction), Q_new = A·u_new. u is
desingularised as `_sgs_mom_vel` and the term ramped in with
ω = min(h_flow/0.05, 1). Without it a bore runs slow: the depth rising at a
face does not carry the discharge up with it.
"""
@inline function _sgs_mom_rescale(Q, A, A_old, w, h_flow)
    T = typeof(Q)
    @fp T begin
    (Q != 0.0 && A > 0.0) || return Q
    u = _sgs_mom_vel(Q, A_old, w)
    om = min(h_flow / SGS_ADV_DEPTH, 1.0)
    return Q + om * (A * u - Q)
    end
end

"""
    _face_flux_sgs!(e, ::SGSOpts{…, :advection}, M, dt)

Phase A of `step_sgs!` with the momentum terms (`_sgs_mom_terms`): the
`:none` kernel (kernels.jl) with the terms added to the R–A update, the
stored discharge carried as a velocity (`_sgs_mom_rescale`), and the
velocity head added to the critical-flow limit's energy level. Reads the arrays of the passes A0–A2.
Written for any float type and both level formulations, as the `:none`
kernel (0.22.0): T is M.flux_Q's.
"""
@inline function _face_flux_sgs!(e::Int, ::SGSOpts{GC, QCC, VF, POS, K2D, PG, CR, :advection}, M,
                                 dt_in) where {GC, QCC, VF, POS, K2D, PG, CR}
    T = eltype(M.flux_Q); dt = convert(T, dt_in); lev = _lev(M)
    @fp T @inbounds begin
        ci = M.ci[e]; cj = M.cj[e]
        fA_old = M.face_A[e]                   # the last step's flow area (×L/L_e; this face's own slot)
        M.face_A[e] = 0.0
        if isnan(M.elevation[ci]) || isnan(M.elevation[cj])
            M.edge_vol[e] = 0.0
            M.stats && (M.lflag[e] = 0x00)
            return nothing
        end
        ti = _tab(M.tables, ci); tj = _tab(M.tables, cj)
        z_sill = _sgs_sill(lev, M, e)                      # levels in cell i's datum (kernels.jl)
        zmin_j = _sgs_j2i(lev, M, e, tj.z_min)
        isnan(z_sill) && (z_sill = min(ti.z_min, zmin_j))
        if isnan(M.width[e]) || isnan(M.L[e]) || isnan(M.cos_theta[e])
            M.edge_vol[e] = 0.0
            M.stats && (M.lflag[e] = 0x00)
            return nothing
        end
        wse_ci_eff = M.volume[ci] > 0.0 ? M.wse[ci] : max(z_sill, ti.z_min)
        wse_cj_eff = M.volume[cj] > 0.0 ? _sgs_j2i(lev, M, e, M.wse[cj]) : max(z_sill, zmin_j)
        if M.volume[ci] <= 0.0 && M.volume[cj] <= 0.0
            M.edge_vol[e] = 0.0
            M.flux_Q[e] = 0.0
            M.stats && (M.lflag[e] = 0x00)
            return nothing
        end
        wse_flow = max(wse_ci_eff, wse_cj_eff)
        A_edge, R_edge, L_e, ct_e, a_p, Lstar =
            _sgs_mom_geom(e, ti, tj, ci, cj, wse_flow, Val(PG), Val(GC), Val(K2D), M)
        M.face_A[e] = wse_flow - z_sill > HFLOW_THRESHOLD ? A_edge * M.L[e] / L_e : 0.0
        Q_prev_eff = QCC ?
            _q_centred_consistent(M.flux_Q_prev, e, M.edges, M.qvec_u, M.qvec_v, M.theta;
                                  volumetric = true) :
            _q_centred(M.flux_Q_prev, e, M.col_i[e], M.col_j[e], M.theta)
        Q_t = VF ? 0.5 * ((M.qvec_v[ci] + M.qvec_v[cj]) * M.nf_x[e] -
                          (M.qvec_u[ci] + M.qvec_u[cj]) * M.nf_y[e]) * M.width[e] : 0.0
        h_flow = wse_flow - z_sill
        # the velocity form: Q_prev → A·u_prev
        Q_prev_eff = _sgs_mom_rescale(Q_prev_eff, A_edge, fA_old * L_e / M.L[e], M.width[e], h_flow)
        num_add, den_add = _sgs_mom_terms(e, ci, cj, M.flux_Q_prev[e], A_edge, Lstar, h_flow, dt,
                                          Val(:advection), M)
        Q_new = if GC
            gx_f = 0.5 * (M.grad_wse[1, ci] + M.grad_wse[1, cj])
            gy_f = 0.5 * (M.grad_wse[2, ci] + M.grad_wse[2, cj])
            Vhat_dot = gx_f * M.skew_x[e] + gy_f * M.skew_y[e]
            dWSE_n   = M.cos_theta[e] * (wse_ci_eff - wse_cj_eff) - M.alpha * M.L[e] * Vhat_dot
            _manning_flux_ra_corrected_mom(Q_prev_eff, h_flow, A_edge, R_edge, dWSE_n, L_e,
                                           _face_n_mean(M.fharm, M.manning_n[ci], M.manning_n[cj]),
                                           dt, num_add, den_add; Q_t = Q_t, vector_friction = VF)
        else
            _manning_flux_ra_mom(Q_prev_eff, wse_ci_eff, wse_cj_eff, z_sill, A_edge, R_edge,
                                 L_e, ct_e, _face_n_mean(M.fharm, M.manning_n[ci], M.manning_n[cj]),
                                 dt, num_add, den_add; Q_t = Q_t, vector_friction = VF)
        end
        crit = false
        if CR && Q_new != 0.0                  # critical-flow limit (0.8.0)
            up = Q_new > 0.0 ? cj : ci
            E_up = Q_new > 0.0 ? wse_cj_eff : wse_ci_eff
            # the velocity head — of the water entering the upstream cell (the
            # approach) or of the face's own flow, the larger (where the flow
            # speeds up, a supercritical face keeps its energy)
            kin = M.Phi[up] > 0.0 ? M.Ein[up] / M.Phi[up] : 0.0
            kf = 0.5 * M.ustar[e]^2
            E_up += (kf > kin ? kf : kin) / _G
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
            M.lflag[e] = (h_flow > HFLOW_THRESHOLD && A_edge > 1e-6 ? LF_WET : 0x00) |
                         (ev != ev_raw ? LF_DONOR : 0x00) | (crit ? LF_FROUDE : 0x00)
            M.lhf[e] = h_flow
        end
    end
    return nothing
end

# ── Time step ────────────────────────────────────────────────────────────────

"""
    _sgs_mom_speed_k(i, a, aw) → |ū_i|

|ū_i| for the time step under `advection` (`_cfl_dt_local`, the device's
`_cfl_rate_sgs_k!`): the Perot velocity of cell i from the stored discharges
and volume (`aw` its wetted area, floored as in `_cfl_dt_local`), capped at
twice the fastest face velocity |Q|/A with the face areas of the last step
(`face_A`), as the step's cap. A function of the state alone (what a
checkpoint holds: the wet centroids `wcx`, `wcy` are those of the last
step's start). `a`: the arrays of `_sgs_mom_arrays` or a device's.
"""
@inline function _sgs_mom_speed_k(i::Int, a, aw)
    T = typeof(aw)
    @fp T @inbounds begin
        Px = 0.0; Py = 0.0; umax = 0.0
        dx = a.wcx[i]; dy = a.wcy[i]                    # (as `_sgs_mom_perot_k!`)
        for k in a.cptr[i]:a.cptr[i + 1] - 1
            e = a.cedge[k]; Q = a.flux_Q[e]
            nx = a.mnx[e]; ny = a.mny[e]; dn = nx * dx + ny * dy
            if a.ci[e] == i
                Px -= (a.rxi[e] - dn * nx) * Q; Py -= (a.ryi[e] - dn * ny) * Q
            else
                Px += (a.rxj[e] - dn * nx) * Q; Py += (a.ryj[e] - dn * ny) * Q
            end
            A = a.face_A[e]
            if A > 0.0
                u = abs(_sgs_mom_vel(Q, A, a.width[e])); u > umax && (umax = u)
            end
        end
        for k in a.gptr[i]:a.gptr[i + 1] - 1
            q, gnx, gny, grx, gry = _sgs_mom_side(a, a.gface[k])
            q > 0.0 || continue
            dn = gnx * dx + gny * dy
            Px += (grx - dn * gnx) * q; Py += (gry - dn * gny) * q
        end
        V = T(a.volume[i])
        den = max(V * V, (aw * SGS_VEL_DEPTH)^2)
        (V > 0.0 && den > 0.0) || return 0.0
        u = sqrt(Px * Px + Py * Py) * V / den
        return min(u, 2.0 * umax)
    end
end

"""
    _sgs_mom_speed(state, ws, sm, i, aw) → Float64

`_sgs_mom_speed_k` on the CPU state (`_cfl_dt_local`).
"""
_sgs_mom_speed(state::FlowState, ws::StepWorkspace, sm::SGSMomWork, i::Int, aw::Float64)::Float64 =
    _sgs_mom_speed_k(i, (wcx = ws.wcx, wcy = ws.wcy, cptr = ws.cptr, cedge = ws.cedge,
                         flux_Q = state.edges.flux_Q, ci = state.edges.cell_i, width = state.edges.width,
                         face_A = ws.face_A, mnx = sm.nx, mny = sm.ny, rxi = sm.rxi, ryi = sm.ryi,
                         rxj = sm.rxj, ryj = sm.ryj, gptr = sm.gptr, gface = sm.gface,
                         ghosts = state.ghost_edges, volume = state.volume), aw)

# The time step's flow speed and wave rate of a device cell (`_cfl_rate_sgs_k!`):
# |ū| (`_sgs_mom_speed_k`) and (|ū| + c)/ℓ under advection; 0 and c/ℓ under none
@inline _sgs_cfl_speed(::SGSOpts{GC, QCC, VF, POS, K2D, PG, CR, :advection}, i, a, aw) where
    {GC, QCC, VF, POS, K2D, PG, CR} = _sgs_mom_speed_k(i, a, aw)
@inline _sgs_cfl_speed(::SGSOpts, i, a, aw) = zero(aw)
@inline _sgs_cfl_wave(::SGSOpts{GC, QCC, VF, POS, K2D, PG, CR, :advection}, ub, c, l) where
    {GC, QCC, VF, POS, K2D, PG, CR} = (ub + c) / l
@inline _sgs_cfl_wave(::SGSOpts, ub, c, l) = c / l

"""
    _check_sgs_momentum_run(mode, flow_method, backend, q_centre_theta)

`run_flood_model`'s checks of `--sgs-momentum`: SGS only, and a warning with
Q-centring (θ < 1: a second smoothing of the face momentum). Any backend
(0.22.0: the device backends too, in Float64 and Float32; `backend` is no
longer checked).
"""
function _check_sgs_momentum_run(mode::Symbol, flow_method::Symbol, backend::Symbol, theta)
    _check_sgs_momentum(mode)
    mode === :none && return nothing
    flow_method === :sgs ||
        throw(ArgumentError("--sgs-momentum $mode needs --flow-model sgs (got $flow_method)"))
    theta isa Real && theta < 1.0 &&
        @warn "--sgs-momentum $mode with --q-centre-theta $theta < 1: Q-centring smooths the face " *
              "momentum a second time (not validated)"
    return nothing
end
