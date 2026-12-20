# test/diag_sgs_mom_lib.jl
# ------------------------
# Helpers of the SGS momentum diagnostics (wps10, plan P3 items 1–2;
# docs/notes/SGS_Momentum_Diagnosis_2026-12.md): run a model in process and
# take apart the face update of `--sgs-momentum advection` at the final state,
# term by term. Included by `test/diag_sgs_mom_oblique.jl` and
# `test/diag_sgs_mom_chute.jl`; it includes FloodModel.jl (solver internals),
# so it is a test-side helper, not part of `analysis/`.
#
# Nothing here changes the solver: `face_budget` re-evaluates Phase A's
# arithmetic of `_face_flux_sgs!(…, :advection)` (surfacewater/sgs_momentum.jl)
# without writing any state the next step would read.

ENV["FLOODA5_NO_VIS"] = "1"
isdefined(Main, :run_flood_model) || include(joinpath(@__DIR__, "..", "FloodModel.jl"))
using Printf, Logging

"Run FloodModel's command line `argv` in process → (mesh, state) at the end of the run."
function diag_run(argv::Vector{String}; quiet = true)
    f = () -> main(argv)
    return quiet ? with_logger(f, SimpleLogger(stderr, Logging.Warn)) : f()
end

_sgs_params(::SGSOpts{GC, QCC, VF, POS, K2D, PG, CR, MOM}) where {GC, QCC, VF, POS, K2D, PG, CR, MOM} =
    (GC = GC, QCC = QCC, VF = VF, POS = POS, K2D = K2D, PG = PG, CR = CR, MOM = MOM)

"""
    ensure_mom!(mesh, state) → SGSMomWork

The state's momentum work, or (a `none` run) one built for it so that the
advection terms can be evaluated on a `none` steady state.
"""
function ensure_mom!(mesh, state)
    state.sgs_mom === nothing || return state.sgs_mom
    return _sgs_mom_work(_swe_face_geometry(collect(mesh.cells), state.edges), state, :advection)
end

"""
    face_budget(mesh, state; pg = nothing, dirmode = :normal) → NamedTuple of per-face vectors

Phase A of the advection kernel at `state` (the start of the next step), term
by term, per unit time (m³/s²), in the stored convention turned to the flow:
every force is positive when it drives the face's flow (sign s = sign(Q)).

- `grav`  g A Δη / L_eff (the pressure gradient)
- `fric`  − g n² |Q| Q / (R^{4/3} A) (as the R–A denominator applies it)
- `mom`   (num − den·Q)/Δt of `_sgs_mom_terms` (the advection terms; split into
          `mom_m` momentum form and `mom_e` energy form by β)
- `resc`  (Q′ − Q)/Δt of `_sgs_mom_rescale` is not a force at steady state; reported as `resc_rel`
- head equivalents: each force × L_eff/(g A) (m of head over the face)

`pg` overrides the flow-path option (`:face`, `:cell`, `:off`) for the
geometry only (the run's state is the run's). Everything else as the run.
"""
function face_budget(mesh, state; pg = nothing)
    ws = _edge_slots!(state, _workspace!(state))
    n = length(state.cell_ids); E = state.edges; ne = E.n_edges
    foreach_index!(CPUThreads(), n, _sgs_wse_k!, (wse = ws.wse, tables = state.sgs_tables,
                                                  volume = state.volume, wcx = ws.wcx, wcy = ws.wcy,
                                                  wfrac = ws.wfrac))
    copyto!(ws.flux_prev, E.flux_Q)
    sm = ensure_mom!(mesh, state)
    opts = SGSOpts(state); P = _sgs_params(opts)
    PG = pg === nothing ? P.PG : pg
    M = _sgs_mom_prepass!(state, ws, sm)
    z() = fill(NaN, ne)
    out = (Q = copy(E.flux_Q), A = z(), Aface = z(), a_p = z(), L = z(), Lstar = z(), h = z(), dEta = z(),
           uf = z(), w = z(), beta = z(), grav = z(), fric = z(), mom = z(), mom_m = z(), mom_e = z(),
           head_grav = z(), head_fric = z(), head_mom = z(), head_mom_m = z(), head_mom_e = z(),
           resc_rel = z(), Qc = z(), up = zeros(Int, ne), wfi = z(), wfj = z())
    dt = 1.0
    @inbounds for e in 1:ne
        ci = M.ci[e]; cj = M.cj[e]
        (isnan(M.elevation[ci]) || isnan(M.elevation[cj])) && continue
        (M.volume[ci] <= 0.0 && M.volume[cj] <= 0.0) && continue
        ti = _tab(M.tables, ci); tj = _tab(M.tables, cj)
        z_sill = M.sill[e]; isnan(z_sill) && (z_sill = min(ti.z_min, tj.z_min))
        wi = M.volume[ci] > 0.0 ? M.wse[ci] : max(z_sill, ti.z_min)
        wj = M.volume[cj] > 0.0 ? M.wse[cj] : max(z_sill, tj.z_min)
        wf = max(wi, wj)
        h = wf - z_sill
        A0, _, _ = A5Grid.face_apk(ti, M.slot_i[e], wf)
        A, R, Le, ct, a_p, Lstar = _sgs_mom_geom(e, ti, tj, ci, cj, wf, Val(PG), Val(P.GC), Val(P.K2D), M)
        (h > HFLOW_THRESHOLD && A > 1e-6) || continue
        Q = M.flux_Q_prev[e]
        s = Q >= 0.0 ? 1.0 : -1.0
        Leff = Le * max(ct, 0.1)
        out.Aface[e] = A0; out.A[e] = A; out.a_p[e] = a_p; out.L[e] = Leff; out.Lstar[e] = Lstar; out.h[e] = h
        out.dEta[e] = s * (wj - wi)                         # head drop along the flow (Q > 0: j → i)
        out.wfi[e] = wetted_area_from_wse(ti, wf) / ti.cell_area
        out.wfj[e] = wetted_area_from_wse(tj, wf) / tj.cell_area
        g = _G
        out.grav[e] = s * (-g * A * (wi - wj) / Leff)       # the R–A numerator's gravity term, along the flow
        nn = _face_n_mean(M.fharm, M.manning_n[ci], M.manning_n[cj])
        Q_t = P.VF ? 0.5 * ((M.qvec_v[ci] + M.qvec_v[cj]) * M.nf_x[e] -
                            (M.qvec_u[ci] + M.qvec_u[cj]) * M.nf_y[e]) * M.width[e] : 0.0
        fq = _friction_q(Q, Q_t, P.VF)
        out.fric[e] = -s * g * nn^2 * fq * Q / (max(R, 1e-4)^(4.0 / 3.0) * A)
        num, den = _sgs_mom_terms(e, ci, cj, Q, A, Lstar, h, dt, Val(:advection), M)
        out.mom[e] = s * (num - den * Q) / dt
        # split by β (recompute as _sgs_mom_terms)
        c = Q > 0.0 ? cj : ci; out.up[e] = c
        uf = abs(M.ustar[e]); Phi = M.Phi[c]
        w = 0.0
        if Phi > 0.0
            w = -s * (M.Mx[c] * M.mnx[e] + M.My[c] * M.mny[e]) / Phi
            w = max(w, 0.0)
            if SGS_MOM_PROTO_SPEED[]              # prototype `speed` (as `_sgs_mom_terms`)
                w = M.sface[e] * w + (1.0 - M.sface[e]) * (M.Sin[c] / Phi)
            elseif SGS_MOM_PROTO_SPEEDCAP[]
                w = M.sface[e] * w + (1.0 - M.sface[e]) * max(w, min(M.Sin[c] / Phi, abs(M.ustar[e])))
            elseif SGS_MOM_PROTO_SPEEDSHARE[]
                wsp = M.Sin[c] / Phi; r = min(abs(Q) / Phi, 1.0)
                w = M.sface[e] * w + (1.0 - M.sface[e]) * (r * wsp + (1.0 - r) * max(w, min(wsp, abs(M.ustar[e]))))
            end
        end
        beta = w > 0.0 ? clamp((uf / w - 1.0) / SGS_ADV_BAND, 0.0, 1.0) : 1.0
        out.uf[e] = uf; out.w[e] = w; out.beta[e] = beta
        om = min(h / SGS_ADV_DEPTH, 1.0)
        ai = M.alpha_i[e]; Vu = ai * M.volume[ci] + (1.0 - ai) * M.volume[cj]
        rm = Vu > 0.0 ? Phi / Vu : 0.0
        # momentum form: om·A·rm·(w − u)·(1−β); energy form: om·A·(w² − u|u|)/(2L*)·β  (u = Q/A along the flow)
        u = abs(Q) / A
        out.mom_m[e] = om * (1.0 - beta) * A * rm * (w - u)
        out.mom_e[e] = om * beta * A * (w * w - u * uf) / (2.0 * Lstar)
        k = Leff / (g * A)
        out.head_grav[e] = out.grav[e] * k; out.head_fric[e] = out.fric[e] * k
        out.head_mom[e] = out.mom[e] * k; out.head_mom_m[e] = out.mom_m[e] * k; out.head_mom_e[e] = out.mom_e[e] * k
        Qr = _sgs_mom_rescale(Q, A, M.face_A[e] * Le / M.L[e], M.width[e], h)
        out.resc_rel[e] = Q != 0.0 ? Qr / Q - 1.0 : 0.0
        if P.CR
            up = Q > 0.0 ? cj : ci
            Eu = Q > 0.0 ? wj : wi
            kin = M.Phi[up] > 0.0 ? M.Ein[up] / M.Phi[up] : 0.0
            kf = 0.5 * M.ustar[e]^2
            Eu += max(kf, kin) / g
            out.Qc[e] = _sgs_critical_q(A5Grid.face_crit(ti, M.slot_i[e], Eu)) * a_p
        end
    end
    return out, M
end

"Cell centres in metres in the frame of a case's params (lon0, lat0, m_per_deg_lon/lat)."
function cell_xy(mesh, p)
    x = [(c.center_lon - Float64(p["lon0"])) * Float64(p["m_per_deg_lon"]) for c in mesh.cells]
    y = [(c.center_lat - Float64(p["lat0"])) * Float64(p["m_per_deg_lat"]) for c in mesh.cells]
    return x, y
end

"Face midpoints (m, case frame): cell i's centre plus the face geometry's offset."
function face_xy(x, y, state, sm)
    E = state.edges
    return [x[E.cell_i[e]] + sm.rxi[e] for e in 1:E.n_edges], [y[E.cell_i[e]] + sm.ryi[e] for e in 1:E.n_edges]
end

read_params(path) = FO.JSON3.read(read(path, String), Dict{String,Any})

"Sum of a column over the faces in `sel` (NaN-skipping)."
_nsum(v, sel) = sum((x for x in view(v, sel) if isfinite(x)); init = 0.0)
_nmean(v, sel) = (xs = [x for x in view(v, sel) if isfinite(x)]; isempty(xs) ? NaN : sum(xs) / length(xs))

"""
    step_probe(state, faces; nsteps = 20, courant = 0.5, dt_max = 2.0) → Vector of NamedTuples

Advance `state` `nsteps` steps with the solver's own time step (`_cfl_dt`,
≤ `dt_max`; no sources: use it far from inflows and only for a few steps) and
record per step, for the faces `faces`: Δt, the stored discharge after the
step, and whether the positivity limiter (LF_POS) or the critical-flow limit
(LF_FROUDE) bound (`--limiter-stats` flags, which do not change results).
"""
function step_probe(state, faces::Vector{Int}; nsteps = 20, courant = 0.5, dt_max = 2.0)
    LIMITER_STATS[] = true
    _lstats_reset!(state.edges.n_edges)
    rec = NamedTuple[]
    try
        for k in 1:nsteps
            dt = min(_cfl_dt(state, SGSFlow(); courant = courant), dt_max)
            step_sgs!(state, dt)
            f = _LSTATS[].flag
            push!(rec, (dt = dt, Q = state.edges.flux_Q[faces], pos = [(f[e] & LF_POS) != 0 for e in faces],
                        crit = [(f[e] & LF_FROUDE) != 0 for e in faces], vol = copy(state.volume)))
        end
    finally
        LIMITER_STATS[] = false
    end
    return rec
end

"""
    alt_w(state, M, B) → Dict(name => per-face inflow velocity w)

Candidate inflow velocities for the face term, all from the same pass A0–A2
arrays (`M`) at the state of `face_budget` (`B`): `proj` the kernel's
(M_c·d̂)/Φ_c; `absM` |M_c|/Φ_c (direction dropped); `ke` √(2 E_c/Φ_c) (the
inflow's mean kinetic energy); `speed` Σ|Q_k|·|u_k|/Φ_c (the inflow faces' own
speeds, no cell vector at all).
"""
function alt_w(state, M, B)
    E = state.edges; ne = E.n_edges; n = length(state.cell_ids)
    S = zeros(n)
    for e in 1:ne
        Q = M.flux_Q[e]; Q == 0.0 && continue
        dn = Q > 0.0 ? E.cell_i[e] : E.cell_j[e]          # Q > 0 runs j → i
        S[dn] += abs(Q) * abs(M.ustar[e])
    end
    out = Dict{String,Vector{Float64}}(k => fill(NaN, ne) for k in ("proj", "absM", "ke", "speed"))
    for e in 1:ne
        isfinite(B.w[e]) || continue
        c = B.up[e]; Phi = M.Phi[c]
        out["proj"][e] = B.w[e]
        Phi > 0.0 || (out["absM"][e] = out["ke"][e] = out["speed"][e] = 0.0; continue)
        out["absM"][e] = hypot(M.Mx[c], M.My[c]) / Phi
        out["ke"][e] = sqrt(2.0 * M.Ein[c] / Phi)
        out["speed"][e] = S[c] / Phi
    end
    return out
end

"""
    mom_head(B, M, state, w) → per-face head (m) of the momentum terms with inflow velocity `w`

As `face_budget`'s `head_mom_m + head_mom_e`, with the branch (β) and both
forms evaluated with `w` in place of the kernel's.
"""
function mom_head(B, M, state, w)
    E = state.edges; ne = E.n_edges
    hd = fill(NaN, ne)
    for e in 1:ne
        (isfinite(B.w[e]) && isfinite(w[e])) || continue
        Q = B.Q[e]; A = B.A[e]; uf = B.uf[e]; u = abs(Q) / A
        we = w[e]
        beta = we > 0.0 ? clamp((uf / we - 1.0) / SGS_ADV_BAND, 0.0, 1.0) : 1.0
        om = min(B.h[e] / SGS_ADV_DEPTH, 1.0)
        ci = E.cell_i[e]; cj = E.cell_j[e]; c = B.up[e]
        ai = M.alpha_i[e]; Vu = ai * M.volume[ci] + (1.0 - ai) * M.volume[cj]
        rm = Vu > 0.0 ? M.Phi[c] / Vu : 0.0
        f = om * (1.0 - beta) * A * rm * (we - u) + om * beta * A * (we * we - u * uf) / (2.0 * B.Lstar[e])
        hd[e] = f * B.L[e] / (_G * A)
    end
    return hd
end
