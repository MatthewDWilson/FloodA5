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
# an advection run holds them (0.22.0); under `--sgs-mom-dt area` it reads the
# faces' flow areas A* of the last step's A0 too (`Astar`, 0.23.0).
#
# 0.23.0: three opt-in fixes (docs/notes/SGS_Momentum_Diagnosis_2026-12.md §6;
# HYDRAULICS §9.8), each a run-time switch in the kernels' arrays, so that
# with all three off the arithmetic is the 0.22.0 one:
#   --sgs-mom-inflow speedcap   on sub-grid channel faces (flow-path blend
#       s < 1) the inflow velocity w is lifted towards the inflow faces' own
#       speeds, up to the face's velocity: w = max(w_proj, min(w_speed, u_f))
#       blended by 1 − s (`mom_cap`; `Sin`, `sface`). A turn of the staircase
#       a channel takes across the cells then costs no velocity head.
#   --sgs-mom-dt area           the time step's face velocity |Q|/A* with the
#       kernel's own flow area, not the rate area `face_A` = A*·L/L_e
#       (`mom_dtA`; `_sgs_mom_speed_k`).
#   --sgs-mom-residence F       Δt ≤ F·courant·V/min(I, O) on wet cells with
#       throughflow (`mom_res`; `_sgs_mom_res_rate_k`): the positivity
#       limiter is then idle in a steady throughflow and never sets its depth.
#       The callers cap each cell's residence rate at SGS_RES_CAP times its
#       own CFL rate, so the limit shortens Δt at most that many times.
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

"""
The residence-time limit (`--sgs-mom-residence`, 0.23.0) shortens a cell's step
at most this many times below the cell's own CFL step (its face and wave
rates): it may move the limiter's margin, never collapse the global Δt.
"""
const SGS_RES_CAP = 2.0

"The values of `--sgs-mom-inflow` (0.23.0; `crossing`: table layout 5)."
const SGS_MOM_INFLOWS = (:projection, :speedcap, :crossing)
"The values of `--sgs-mom-dt` (0.23.0)."
const SGS_MOM_DTS = (:legacy, :area)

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
                      z(n), z(n), z(n), z(n), z(n), z(n),
                      :projection, false, 0.0, z(n), ones(ne), z(ne), z(ne), z(ne), z(ne), 0, z(n), z(n))
end

"""
    _sgs_mom_options!(sm; inflow = :projection, dt = :legacy, residence = 0.0) → sm

Set the options of the 0.23.0 fixes on `sm` (an `SGSMomWork`; `nothing`
passes through when every option is at its default): `inflow`
(`--sgs-mom-inflow`, `SGS_MOM_INFLOWS`), `dt` (`--sgs-mom-dt`,
`SGS_MOM_DTS`) and `residence` (`--sgs-mom-residence`; 0 = off, else the
factor F > 0). The defaults are the 0.19.0–0.22.0 scheme, bit for bit. Call
it before the state goes to a device (`DeviceRun`) or takes a step.
"""
function _sgs_mom_options!(sm::Union{Nothing,SGSMomWork}; inflow::Symbol = :projection,
                           dt::Symbol = :legacy, residence::Real = 0.0)
    _check_sgs_mom_options(inflow, dt, residence)
    if sm === nothing
        (inflow === :projection && dt === :legacy && residence == 0) ||
            throw(ArgumentError("--sgs-mom-inflow, --sgs-mom-dt and --sgs-mom-residence need " *
                                "--sgs-momentum advection"))
        return nothing
    end
    sm.inflow = inflow; sm.dt_area = dt === :area; sm.residence = Float64(residence)
    sm.proto = inflow in (:speedcap, :crossing) ? _sgs_mom_proto() : 0
    # (prototype 256 keeps the last step's flow area in `xcx`, which crossing uses)
    (inflow === :crossing && (sm.proto & 256) != 0) &&
        throw(ArgumentError("FLOODA5_SGS_MOM_PROTO bit 256 is for --sgs-mom-inflow speedcap only"))
    return sm
end

function _check_sgs_mom_options(inflow::Symbol, dt::Symbol, residence::Real)
    inflow in SGS_MOM_INFLOWS ||
        throw(ArgumentError("--sgs-mom-inflow takes $(join(SGS_MOM_INFLOWS, " or ")) (got $inflow)"))
    dt in SGS_MOM_DTS || throw(ArgumentError("--sgs-mom-dt takes $(join(SGS_MOM_DTS, " or ")) (got $dt)"))
    (isfinite(residence) && residence >= 0) ||
        throw(ArgumentError("--sgs-mom-residence takes off or a factor > 0 (got $residence)"))
    return nothing
end

# The switches in a kernel's arguments (hand-made argument tuples without
# them: off, as `_lev`)
@inline _mom_cap(a::NamedTuple{names}) where {names} = Base.sym_in(:mom_cap, names) ? a.mom_cap : false
@inline _mom_dtA(a::NamedTuple{names}) where {names} = Base.sym_in(:mom_dtA, names) ? a.mom_dtA : false
@inline _mom_res(a::NamedTuple{names}) where {names} = Base.sym_in(:mom_res, names) ? a.mom_res : 0.0
@inline _mom_xc(a::NamedTuple{names}) where {names} = Base.sym_in(:mom_xc, names) ? a.mom_xc : false
@inline _mom_proto(a::NamedTuple{names}) where {names} = Base.sym_in(:mom_proto, names) ? a.mom_proto : 0

"""
    _sgs_mom_proto() → Int

The prototype bit mask of `--sgs-mom-inflow crossing` (`SGSMomWork.proto`;
docs/notes/SGS_Crossing_Point_Discussion_2026-12.md), from the environment
variable `FLOODA5_SGS_MOM_PROTO` (0 when unset). Not an option: it is not
recorded in the output, and `--rerun` and `--restart` do not see it.
"""
function _sgs_mom_proto()
    p = parse(Int, get(ENV, "FLOODA5_SGS_MOM_PROTO", "0"))
    (0 <= p <= 1023) || throw(ArgumentError("FLOODA5_SGS_MOM_PROTO takes a bit mask 0–1023 (got $p)"))
    p != 0 && @warn "SGS momentum prototype FLOODA5_SGS_MOM_PROTO = $p (not recorded in the output)"
    return p
end

# the prototype's one-frame inflow momentum (`Mpx`, `Mpy`; present only with `proto` ≠ 0)
@inline _mp_set!(a::NamedTuple{names}, i, x, y) where {names} =
    Base.sym_in(:Mpx, names) ? (a.Mpx[i] = x; a.Mpy[i] = y; nothing) : nothing
@inline _mp_get(a::NamedTuple{names}, c) where {names} =
    Base.sym_in(:Mpx, names) ? (a.Mpx[c], a.Mpy[c]) : (a.Mx[c], a.My[c])

"The prototype switch and its arrays in a kernel's arguments: none unless `proto` is set (`_mom_proto` 0)."
_sgs_mom_proto_args(sm::SGSMomWork) = sm.proto == 0 ? (;) : (mom_proto = sm.proto, Mpx = sm.Mpx, Mpy = sm.Mpy)

"The options of `sm` as the kernels read them: run-time switches (isbits)."
_sgs_mom_switches(sm::SGSMomWork) = (mom_cap = sm.inflow in (:speedcap, :crossing), mom_dtA = sm.dt_area,
                                     mom_res = sm.residence, mom_xc = sm.inflow === :crossing)

"The arrays the momentum passes and kernel read, merged into the SGS kernel's (`_sgs_arrays`)."
function _sgs_mom_arrays(state::FlowState, ws::StepWorkspace, sm::SGSMomWork)
    cptr, cedge = _cell_csr!(state, ws)
    return merge(_sgs_arrays(state, ws),
                 (mnx = sm.nx, mny = sm.ny, rxi = sm.rxi, ryi = sm.ryi, rxj = sm.rxj, ryj = sm.ryj,
                  alpha_i = sm.alpha_i, gptr = sm.gptr, gface = sm.gface, ghosts = state.ghost_edges,
                  Astar = sm.Astar, Lstar = sm.Lstar, ustar = sm.ustar, ubx = sm.ubx, uby = sm.uby,
                  Phi = sm.Phi, Mx = sm.Mx, My = sm.My, Ein = sm.Ein, Sin = sm.Sin, sface = sm.sface,
                  xcx = sm.xcx, xcy = sm.xcy, pdx = sm.pdx, pdy = sm.pdy, cptr = cptr, cedge = cedge),
                 _sgs_mom_switches(sm), _sgs_mom_proto_args(sm))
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
            Phi = sm.Phi, Mx = sm.Mx, My = sm.My, Ein = sm.Ein, Sin = sm.Sin, sface = sm.sface,
            xcx = sm.xcx, xcy = sm.xcy, pdx = sm.pdx, pdy = sm.pdy,
            g_nx = Float64[g.nx for g in G], g_ny = Float64[g.ny for g in G],
            g_rx = Float64[g.rx for g in G], g_ry = Float64[g.ry for g in G],
            _sgs_mom_switches(sm)..., _sgs_mom_proto_args(sm)...)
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
    _sgs_mom_geom(e, ti, tj, ci, cj, wse_flow, PG, GC, K2D, M) → (A, R, L, ct, a_p, Lstar, sb)

The flow area (after the flow-path factor `a_p`), hydraulic radius, the
length and cosine the flux function takes, and `Lstar`, the length the
pressure term acts over (L·max(ct, 0.1) for the two-point gradient; L for
the corrected one) — exactly as `_face_flux_sgs!` computes them (`PG`, the
flow-path option: `:face`, `:cell` or `:off`). `sb` is the flow-path blend s
of `_sgs_path` (0 a sub-grid channel, 1 fully wet; 1 under `:off`, and
wherever `_sgs_path` keeps the kernel's geometry: `_sgs_path_blend`), which
`--sgs-mom-inflow speedcap` reads (0.23.0). `wse_flow` is in cell i's
datum (RelLevels: cell j's table is read at it moved into j's, `_sgs_i2j`).
"""
@inline function _sgs_mom_geom(e::Int, ti, tj, ci::Int, cj::Int, wse_flow,
                               ::Val{PG}, ::Val{GC}, ::Val{K2D}, M) where {PG, GC, K2D}
    T = typeof(wse_flow); lev = _lev(M)
    @fp T @inbounds begin
        A_edge, P_edge, K_edge = A5Grid.face_apk(ti, M.slot_i[e], wse_flow)
        R_edge = _sgs_radius(A_edge, P_edge, K_edge, K2D)
        L_e = M.L[e]; ct_e = M.cos_theta[e]
        a_p = 1.0; sb = 1.0
        px = 0.0; py = 0.0                     # the flow path i → j (`_sgs_path`'s u; 0: none)
        if PG === :face
            wse_flow_j = _sgs_i2j(lev, M, e, wse_flow)
            cxi, cyi = wet_centroid(ti, wse_flow); cxj, cyj = wet_centroid(tj, wse_flow_j)
            wfi = wetted_area_from_wse(ti, wse_flow) / ti.cell_area
            wfj = wetted_area_from_wse(tj, wse_flow_j) / tj.cell_area
            a_p, L_g = _sgs_path(M.e_dx[e], M.e_dy[e], M.nf_x[e], M.nf_y[e], L_e, ct_e, cxi, cyi, cxj, cyj,
                                 wfi, wfj)
            sb = _sgs_path_blend(M.e_dx[e], M.e_dy[e], cxi, cyi, cxj, cyj, wfi, wfj)
            px = M.e_dx[e] + cxj - cxi; py = M.e_dy[e] + cyj - cyi
        elseif PG === :cell
            a_p, L_g = _sgs_path(M.e_dx[e], M.e_dy[e], M.nf_x[e], M.nf_y[e], L_e, ct_e,
                                 M.wcx[ci], M.wcy[ci], M.wcx[cj], M.wcy[cj], M.wfrac[ci], M.wfrac[cj])
            sb = _sgs_path_blend(M.e_dx[e], M.e_dy[e], M.wcx[ci], M.wcy[ci], M.wcx[cj], M.wcy[cj],
                                 M.wfrac[ci], M.wfrac[cj])
            px = M.e_dx[e] + M.wcx[cj] - M.wcx[ci]; py = M.e_dy[e] + M.wcy[cj] - M.wcy[ci]
        end
        if PG !== :off
            A_edge *= a_p
            L_e = L_g
            GC || (ct_e = 1.0)
        end
        Lstar = GC ? L_e : L_e * max(ct_e, 0.1)
        return A_edge, R_edge, L_e, ct_e, a_p, Lstar, sb, px, py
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
        # prototype 256: the last step's flow area itself. `face_A` holds it as
        # A·L/L_e with the last step's L_e, which is the last pass A0's `Lstar`
        # (= L_e under a flow-path option); kept in `xcx` (unused off crossing)
        p256 = (_mom_proto(M) & 256) != 0
        if p256
            Lo = M.Lstar[e]
            M.xcx[e] = PG === :off ? M.face_A[e] : (Lo > 0.0 ? M.face_A[e] * Lo / M.L[e] : -1.0)
        end
        M.Astar[e] = 0.0; M.Lstar[e] = M.L[e]; M.ustar[e] = 0.0
        (_mom_cap(M) || _mom_xc(M)) && (M.sface[e] = 1.0)
        _mom_xc(M) && (M.xcx[e] = 0.0; M.xcy[e] = 0.0; M.pdx[e] = M.mnx[e]; M.pdy[e] = M.mny[e])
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
        A, _, L_e, _, _, Lstar, sb, px, py = _sgs_mom_geom(e, ti, tj, ci, cj, wse_flow, Val(PG), Val(GC), Val(K2D), M)
        (wse_flow - z_sill > HFLOW_THRESHOLD && A > 1e-6) || return nothing
        M.Astar[e] = A; M.Lstar[e] = Lstar
        (_mom_cap(M) || _mom_xc(M)) && (M.sface[e] = sb)     # --sgs-mom-inflow speedcap (0.23.0), crossing
        if _mom_xc(M)                                       # --sgs-mom-inflow crossing (layout 5)
            sl = M.slot_i[e]                                # the crossing point, cell i's copy of the table
            sg = A5Grid.face_cross(ti, sl, wse_flow)
            M.xcx[e] = sg * ti.face_tx[sl]; M.xcy[e] = sg * ti.face_ty[sl]
            pl = sqrt(px * px + py * py)                    # the flow path's direction i → j (n̂ without one)
            if pl > 1e-9
                M.pdx[e] = px / pl; M.pdy[e] = py / pl
            else
                M.pdx[e] = M.mnx[e]; M.pdy[e] = M.mny[e]
            end
        end
        # the face velocity: the stored Q over the area it was computed with
        # (the last step's, as `_sgs_mom_rescale`)
        A_u = (p256 && M.xcx[e] >= 0.0) ? M.xcx[e] : M.face_A[e] * L_e / M.L[e]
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

Under `--sgs-mom-inflow crossing` r_k is the side's crossing point less the
centre (its midpoint moved by σ_k along the side, `A5Grid.face_cross`, A0;
table layout 5): the point the side's flow crosses taken where the profile
conveys, in place of the wet centroid's level.
"""
@inline function _sgs_mom_perot_k!(i::Int, a)
    T = eltype(a.ubx)
    @fp T @inbounds begin
        Px = 0.0; Py = 0.0; umax = 0.0
        xc = _mom_xc(a) && (_mom_proto(a) & 1) == 0   # crossing: the faces' crossing points (prototype 1: not)
        dx = xc ? 0.0 : a.wcx[i]; dy = xc ? 0.0 : a.wcy[i]   # wetted area's centroid − centre
        for k in a.cptr[i]:a.cptr[i + 1] - 1
            e = a.cedge[k]; Q = a.flux_Q[e]
            nx = a.mnx[e]; ny = a.mny[e]; dn = nx * dx + ny * dy
            if xc
                if a.ci[e] == i
                    Px -= (a.rxi[e] + a.xcx[e]) * Q; Py -= (a.ryi[e] + a.xcy[e]) * Q
                else
                    Px += (a.rxj[e] + a.xcx[e]) * Q; Py += (a.ryj[e] + a.xcy[e]) * Q
                end
            elseif a.ci[e] == i                # outward = along n̂ = −Q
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
            cf = (_mom_proto(a) & 32) != 0 ? 1.0 : 2.0   # prototype 32: the fastest face, not twice it
            if (_mom_proto(a) & 512) != 0              # prototype 512: so only in partly wet cells
                wf = a.wfrac[i]                        # (1 at wet fraction ≤ 0.25, 2 from 0.6)
                cf = wf >= 0.6 ? 2.0 : (wf <= 0.25 ? 1.0 : 1.0 + (wf - 0.25) / 0.35)
            end
            if s > cf * umax
                f = s > 0.0 ? cf * umax / s : 0.0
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
v = ū_b + (u_k − ū_b·n̂)n̂ (= u in uniform flow); under `--sgs-mom-inflow
speedcap` also Sin = Σ|Q|·|u_k|, the inflow faces' own speeds (0.23.0).
Open boundary sides are outflow only; sources are not counted.
"""
@inline function _sgs_mom_inflow_k!(i::Int, a, ::Val{MOM}) where {MOM}
    T = eltype(a.Phi)
    @fp T @inbounds begin
        Phi = 0.0; Mx = 0.0; My = 0.0; Ein = 0.0; Sin = 0.0
        pr4 = _mom_xc(a) && (_mom_proto(a) & 4) != 0; pr8 = _mom_xc(a) && (_mom_proto(a) & 8) != 0
        Mpx = 0.0; Mpy = 0.0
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
                _mom_cap(a) && (Sin += q * abs(a.ustar[e]))
                if pr4                         # prototype 4: the upstream cell's velocity alone
                    Mpx += q * bx; Mpy += q * by
                elseif pr8                     # prototype 8: the face's own speed along its flow path
                    sg = a.ci[e] == i ? -1.0 : 1.0     # (into i: along −p̂ when i is the face's cell i)
                    Mpx += q * abs(a.ustar[e]) * sg * a.pdx[e]; Mpy += q * abs(a.ustar[e]) * sg * a.pdy[e]
                end
            end
        end
        a.Phi[i] = Phi; a.Mx[i] = Mx; a.My[i] = My; a.Ein[i] = Ein
        _mom_cap(a) && (a.Sin[i] = Sin)
        (pr4 || pr8) && _mp_set!(a, i, Mpx, Mpy)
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

`--sgs-mom-inflow speedcap` (0.23.0): on faces whose flow path is a sub-grid
channel (blend s < 1, `sface`) w = s·w + (1 − s)·max(w, min(Sin_c/Φ_c, u)) —
the inflow faces' own speeds instead of their projection on this face's
normal, but never above the face's own velocity: a channel crossing the cells
obliquely turns at every face of its staircase, a turn its straight sub-grid
course does not take; an expansion (u < w) keeps the momentum form (Borda).

`--sgs-mom-inflow crossing` (table layout 5; docs/notes/SGS_Crossing_Point_2026-12.md):
on those faces w = s·w + (1 − s)·max(w_p, min(Sin_c/Φ_c, u)), w_p = max(0,
−s·(M_c·p̂)/Φ_c) the inflow momentum projected on the flow path p̂ (the
line between the two cells' wet centroids, `pdx`/`pdy` from A0) and not
capped at the face's velocity: the channel's own speed along its course,
which the momentum form pulls a slow face towards. The cell velocities it
reads are taken at the faces' crossing points (A1).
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
            if _mom_xc(M)                        # --sgs-mom-inflow crossing: projected on the flow path
                sb = M.sface[e]
                pr = _mom_proto(M)
                if (pr & 2) != 0                 # prototype 2: speedcap's inflow velocity
                    w = sb * w + (1.0 - sb) * max(w, min(M.Sin[c] / Phi, uf))
                else
                    mx, my = (pr & 12) != 0 ? _mp_get(M, c) : (M.Mx[c], M.My[c])   # prototypes 4, 8
                    wp = -s * (mx * M.pdx[e] + my * M.pdy[e]) / Phi
                    wp = wp > 0.0 ? wp : 0.0
                    w = sb * w + (1.0 - sb) * max(wp, min(M.Sin[c] / Phi, uf))
                end
            elseif _mom_cap(M)                   # --sgs-mom-inflow speedcap (0.23.0)
                sb = M.sface[e]
                w = sb * w + (1.0 - sb) * max(w, min(M.Sin[c] / Phi, uf))
            end
        end
        beta = w > 0.0 ? clamp((uf / w - 1.0) / SGS_ADV_BAND, 0.0, 1.0) : 1.0
        ai = M.alpha_i[e]
        Vu = T(ai * M.volume[ci] + (1.0 - ai) * M.volume[cj])   # (volumes Float64: rounded once)
        rm = Vu > 0.0 ? Phi / Vu : 0.0
        # prototype 128: the momentum form's rate at most Bernoulli's, (w + u)/(2L*)
        # (Φ/V_u (w − u) ≤ (w² − u²)/(2L*)): a level-pool V_u smaller than the
        # water conveying the flow cannot recover more head than an energy balance
        if (_mom_proto(M) & 128) != 0
            rb = (w + uf) / (2.0 * Lstar)
            rm = rm < rb ? rm : rb
        end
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
        A_edge, R_edge, L_e, ct_e, a_p, Lstar, _, _, _ =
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
        A_old = fA_old * L_e / M.L[e]
        ((_mom_proto(M) & 256) != 0 && M.xcx[e] >= 0.0) && (A_old = M.xcx[e])   # prototype 256 (A0)
        Q_prev_eff = _sgs_mom_rescale(Q_prev_eff, A_edge, A_old, M.width[e], h_flow)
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
            # (prototype 16: the still-water level alone, as under `none`; 64: the
            # approach velocity head alone, not the face's own)
            pc = _mom_proto(M)
            (pc & 16) == 0 && (E_up += ((pc & 64) != 0 ? kin : (kf > kin ? kf : kin)) / _G)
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
(`face_A`, the rate area A*·L/L_e; under `--sgs-mom-dt area` the kernel's
flow area A*, `Astar`, 0.23.0), as the step's cap. A function of the state
alone (what a checkpoint holds: the wet centroids `wcx`, `wcy` are those of
the last step's start, and so is `Astar`). `a`: the arrays of
`_sgs_mom_arrays` or a device's.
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
            A = _mom_dtA(a) ? a.Astar[e] : a.face_A[e]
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
                         ghosts = state.ghost_edges, volume = state.volume, Astar = sm.Astar,
                         mom_dtA = sm.dt_area), aw)

"""
    _sgs_mom_res_rate_k(i, a, aw, awt) → rate (s⁻¹)

The residence-time limit of `--sgs-mom-residence F` (0.23.0) for cell i:
Δt ≤ F·courant·V/min(I, O), as a rate min(I, O)/(F·V) (Δt = courant/rate),
with I and O the discharges into and out of the cell over its faces and
boundary sides (the stored discharges, `flux_Q`; sources not counted) and V
its volume. The positivity limiter scales a cell's outflow so that it loses at
most V in a step; with this limit a cell through which water passes keeps a
margin of (1 − F·courant)·V, so the limiter is idle in a steady throughflow
and does not set its depth (the 5% chute of `channel_jump`: an SGS block holds
about one time step's throughflow). min(I, O): a cell that only fills or only
drains is not limited (a draining cell may run dry — that is what the
limiter is for). Nearly empty cells are left out: a cell whose hydraulic
depth V/a_wet (`awt` its own wetted area) is below the depth over which the
momentum terms ramp in (`SGS_ADV_DEPTH`, 5 cm) carries a film — a wetting
front, or the thin level-pool water of a block a fast sheet crosses — whose
volume the limiter sets at any Δt (it holds about I·Δt), so a limit on V/I
there would only shorten Δt step after step. A sliver of a cell counts with
the volume it would hold with the time step's wetted-area floor (`aw`,
floored: `SGS_CFL_AREA_FLOOR`), as the face rate does. The callers
(`_cfl_dt_local`, `_cfl_rate_sgs_k!`) cap the rate at `SGS_RES_CAP` times the
cell's own CFL rate (face and wave rates): a cell whose level-pool volume is
small against its throughflow (a sub-grid stream across a sloping cell, as
at Carlisle) would otherwise hold the global Δt at a fraction of a second.
A function of the state alone. `a`: the arrays of `_sgs_mom_speed` or a device's.
"""
@inline function _sgs_mom_res_rate_k(i::Int, a, aw, awt)
    T = typeof(aw)
    @fp T @inbounds begin
        I = 0.0; O = 0.0
        for k in a.cptr[i]:a.cptr[i + 1] - 1
            e = a.cedge[k]; Q = a.flux_Q[e]
            qo = a.ci[e] == i ? -Q : Q                      # out of cell i (Q > 0 runs j → i)
            if qo > 0.0
                O += qo
            else
                I -= qo
            end
        end
        for k in a.gptr[i]:a.gptr[i + 1] - 1
            q, _, _, _, _ = _sgs_mom_side(a, a.gface[k])
            if q > 0.0
                O += q
            else
                I -= q
            end
        end
        th = min(I, O)
        V = T(a.volume[i])
        (th > 0.0 && awt > 0.0 && V >= SGS_ADV_DEPTH * awt) || return 0.0   # (a film: not limited)
        Ve = aw > awt ? V * (aw / awt) : V
        return th / (T(_mom_res(a)) * Ve)
    end
end

"`_sgs_mom_res_rate_k` on the CPU state (`_cfl_dt_local`): `aw` floored, `awt` the cell's own wetted area."
_sgs_mom_res_rate(state::FlowState, ws::StepWorkspace, sm::SGSMomWork, i::Int, aw::Float64, awt::Float64)::Float64 =
    _sgs_mom_res_rate_k(i, (cptr = ws.cptr, cedge = ws.cedge, flux_Q = state.edges.flux_Q,
                            ci = state.edges.cell_i, gptr = sm.gptr, gface = sm.gface,
                            ghosts = state.ghost_edges, volume = state.volume, mom_res = sm.residence),
                        aw, awt)

# The time step's flow speed and wave rate of a device cell (`_cfl_rate_sgs_k!`):
# |ū| (`_sgs_mom_speed_k`) and (|ū| + c)/ℓ under advection; 0 and c/ℓ under none
@inline _sgs_cfl_speed(::SGSOpts{GC, QCC, VF, POS, K2D, PG, CR, :advection}, i, a, aw) where
    {GC, QCC, VF, POS, K2D, PG, CR} = _sgs_mom_speed_k(i, a, aw)
@inline _sgs_cfl_speed(::SGSOpts, i, a, aw) = zero(aw)
@inline _sgs_cfl_wave(::SGSOpts{GC, QCC, VF, POS, K2D, PG, CR, :advection}, ub, c, l) where
    {GC, QCC, VF, POS, K2D, PG, CR} = (ub + c) / l
@inline _sgs_cfl_wave(::SGSOpts, ub, c, l) = c / l
# and its residence-time rate (`--sgs-mom-residence`, 0.23.0; 0 when off)
@inline _sgs_cfl_res(::SGSOpts{GC, QCC, VF, POS, K2D, PG, CR, :advection}, i, a, aw, awt) where
    {GC, QCC, VF, POS, K2D, PG, CR} = _mom_res(a) > zero(_mom_res(a)) ? _sgs_mom_res_rate_k(i, a, aw, awt) : zero(aw)
@inline _sgs_cfl_res(::SGSOpts, i, a, aw, awt) = zero(aw)

"""
    _check_sgs_crossing_mesh(mesh)

`--sgs-mom-inflow crossing` reads the faces' crossing points (`A5Grid.face_cross`),
which SGS tables hold from layout 5: refuse a mesh whose tables are older,
saying how to rebuild them (layout-4 meshes run every other option as before).
"""
function _check_sgs_crossing_mesh(mesh)
    haskey(mesh.array_vars, "sgs_face_X") && haskey(mesh.array_vars, "sgs_face_tx") && return nothing
    layout = haskey(mesh.static_vars, "sgs_layout") ? round(Int, first(mesh.static_vars["sgs_layout"])) : 1
    throw(ArgumentError("--sgs-mom-inflow crossing needs the faces' crossing points, which SGS tables " *
                        "hold from layout 5; this mesh's tables are layout $layout. Rebuild them " *
                        "(--meshgen … --flow-model sgs --mesh-only, with the mesh's own --sgs-sampling; " *
                        "a case: cases/run.jl prep CASE --force), or run with --sgs-mom-inflow " *
                        "projection|speedcap, which layout 4 serves as before."))
end

"""
    _check_sgs_momentum_run(mode, flow_method, backend, q_centre_theta; inflow, dt, residence, cfl_mode)

`run_flood_model`'s checks of `--sgs-momentum`: SGS only, and a warning with
Q-centring (θ < 1: a second smoothing of the face momentum). Any backend
(0.22.0: the device backends too, in Float64 and Float32; `backend` is no
longer checked). The fixes of 0.23.0 (`--sgs-mom-inflow`, `--sgs-mom-dt`,
`--sgs-mom-residence`) need `advection`; `--sgs-mom-dt area` and the
residence limit act in the per-cell time step and so need `--cfl-mode local`
(under `legacy` they would do nothing: refused).
"""
function _check_sgs_momentum_run(mode::Symbol, flow_method::Symbol, backend::Symbol, theta;
                                 inflow::Symbol = :projection, dt::Symbol = :legacy, residence::Real = 0.0,
                                 cfl_mode::Symbol = :local)
    _check_sgs_momentum(mode)
    _check_sgs_mom_options(inflow, dt, residence)
    mode === :advection || (inflow === :projection && dt === :legacy && residence == 0) ||
        throw(ArgumentError("--sgs-mom-inflow, --sgs-mom-dt and --sgs-mom-residence need " *
                            "--sgs-momentum advection"))
    cfl_mode === :legacy && (dt === :area || residence > 0) &&
        throw(ArgumentError("--sgs-mom-dt area and --sgs-mom-residence act in the per-cell time " *
                            "step and need --cfl-mode local (got --cfl-mode legacy, where they " *
                            "would do nothing)"))
    mode === :none && return nothing
    flow_method === :sgs ||
        throw(ArgumentError("--sgs-momentum $mode needs --flow-model sgs (got $flow_method)"))
    theta isa Real && theta < 1.0 &&
        @warn "--sgs-momentum $mode with --q-centre-theta $theta < 1: Q-centring smooths the face " *
              "momentum a second time (not validated)"
    return nothing
end
