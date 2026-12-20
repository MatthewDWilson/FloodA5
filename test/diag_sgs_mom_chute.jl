# test/diag_sgs_mom_chute.jl
# --------------------------
# P3 item 2 (wps10): why `channel_jump`'s chute (TEST_CASES §2i) stands deeper
# with `--sgs-momentum advection` under `--sgs-path face` (0.343 m) than under
# `--sgs-path cell` (0.313 m; normal depth 0.300 m). Runs the case's SGS job
# (25 m blocks, pixel tables) in process with each path option, then takes
# Phase A apart at the final state face by face along the chute
# (`face_budget`, test/diag_sgs_mom_lib.jl): flow depth, path factor and
# length, the inflow velocity w, the branch, and the head each term spends.
#
#   FLOODA5_NO_VIS=1 julia --project=. -t 4 test/diag_sgs_mom_chute.jl [PATHS] [MODE] [-- extra flags]
#     PATHS  comma list of face, cell, off (default face,cell)
#     MODE   none or advection (default advection)
#   env DIAG_CASE_DIR  the case's inputs (default test/case_runs/channel_jump;
#                      `cases/run.jl prep channel_jump` makes them)
#   env DIAG_OUT, DIAG_T, DIAG_TAG  as test/diag_sgs_mom_oblique.jl (DIAG_T default 7200)

include(joinpath(@__DIR__, "diag_sgs_mom_lib.jl"))

const CJ_REPO = normpath(joinpath(@__DIR__, ".."))
const CJ_DIR = get(ENV, "DIAG_CASE_DIR", joinpath(CJ_REPO, "test", "case_runs", "channel_jump"))
const CJ_OUT = get(ENV, "DIAG_OUT", joinpath(CJ_REPO, "test", "wp1_runs", "wps10", "chute"))
const CJ_T = parse(Float64, get(ENV, "DIAG_T", "7200"))

function _cj_inflow_pt(; P = 5.0, s_in = 20.0, OY = 15.0)   # as cases/registry/channel_jump.jl
    mlon = 6_371_000.0 * cosd(51.0) * π / 180; mlat = 6_371_000.0 * π / 180
    return (round(51.0 + OY / mlat; digits = 9), round((P / 2 + s_in) / mlon; digits = 9))
end

function cj_run(path::String, mode::String, extra::Vector{String}; tag = "")
    p = read_params(joinpath(CJ_DIR, "params.json"))
    lat, lon = _cj_inflow_pt()
    mkpath(CJ_OUT)
    out = joinpath(CJ_OUT, "sgs25_$(mode)_path$(path)$(tag).h5")
    argv = ["--meshload", joinpath(CJ_DIR, "m25_sgs_px.parquet"), "--flow-model", "sgs",
            "--inflow-point", "$lat,$lon,$(joinpath(CJ_DIR, "inflow.csv"))", "--manning-n", "0.015",
            "--sim-duration", string(round(Int, CJ_T)), "--dt-max", "2", "--output-interval", "900",
            "--sgs-momentum", mode, "--sgs-path", path, "--no-prep", extra..., "--output", out]
    t0 = time()
    mesh, st = diag_run(argv)
    @printf("\n=== channel_jump SGS 25 m, %s, --sgs-path %s %s  (%.0f s wall)\n", mode, path, join(extra, " "), time() - t0)
    println("  cmd: julia --project=. --threads 4 FloodModel.jl ", join(argv, " "))
    k = findfirst(==("--courant"), extra)
    return cj_analyse(mesh, st, p; courant = k === nothing ? 0.5 : parse(Float64, extra[k+1]))
end

function cj_analyse(mesh, st, p; courant = 0.5)
    x, y = cell_xy(mesh, p)
    W = Float64(p["W_raster"])
    n = length(x)
    wse = [wse_from_volume(st.sgs_tables[i], st.volume[i]) for i in 1:n]
    zmin = [st.sgs_tables[i].z_min for i in 1:n]
    chan = [i for i in 1:n if abs(y[i]) < W / 2]
    sort!(chan; by = i -> x[i])
    d = wse .- zmin
    cs = [i for i in chan if 300 <= x[i] <= 390]
    @printf("  chute depth (level − lowest bed, s 300–390 m): %.3f m over %d cells\n", sum(d[cs]) / length(cs), length(cs))
    B, M = face_budget(mesh, st)
    sm = ensure_mom!(mesh, st)
    fx, fy = face_xy(x, y, st, sm)
    E = st.edges
    fc = [e for e in 1:E.n_edges if abs(fy[e]) < W / 2 && 150 <= fx[e] <= 475 && abs(sm.nx[e]) > 0.9 && isfinite(B.grav[e])]
    sort!(fc; by = e -> fx[e])
    println("  cells: s, level − z_min, volume, wet fraction, wet centroid (x, y) offset")
    for i in chan
        150 <= x[i] <= 475 || continue
        t = st.sgs_tables[i]
        cx, cy = wet_centroid(t, wse[i])
        @printf("    %6.1f  d %.3f  V %7.1f  wf %.3f  c (%+.2f, %+.2f)\n", x[i], d[i], st.volume[i],
                wetted_area_from_wse(t, wse[i]) / t.cell_area, cx, cy)
    end
    println("  faces along the channel (x-normal): s, h_flow, Q, A_face, a_p, L_eff, L*, Δη, u_f, w, β, wf_i, wf_j, heads (grav, fric, mom), Q_c")
    for e in fc
        @printf("    %6.1f  h %.3f  Q %6.2f  A %6.3f  a %.3f  L %5.2f  L* %5.2f  dη %+.3f  u %.3f  w %.3f  β %.2f  wf %.2f/%.2f  hg %+.3f hf %+.3f hm %+.3f  Qc %.1f\n",
                fx[e], B.h[e], B.Q[e], B.Aface[e], B.a_p[e], B.L[e], B.Lstar[e], B.dEta[e], B.uf[e], B.w[e], B.beta[e],
                B.wfi[e], B.wfj[e], B.head_grav[e], B.head_fric[e], B.head_mom[e], B.Qc[e])
    end
    # what sets Δt (`_cfl_dt_local`, rates in s⁻¹; Δt = courant / max rate):
    # (ii) the face rate, (i) (|ū| + √(g h))/ℓ with |ū| from `_sgs_mom_speed`
    # (capped at twice the fastest |Q|/face_A — face_A is A·L/L_e, the area
    # scaled for the face rate), against the true face velocity |Q|/A_e
    ws = st.ws; sm2 = st.sgs_mom
    println("  Δt limits per cell: rate_face, |ū| (time step), √(g h_cfl), rate_vel, max |Q|/face_A, max |Q|/A_e")
    rmax = 0.0
    for i in chan
        150 <= x[i] <= 475 || continue
        t = st.sgs_tables[i]; h = st.water_depth[i]; h > 1e-4 || continue
        aw = max(wetted_area_from_wse(t, t.z_min + h), SGS_CFL_AREA_FLOOR * t.cell_area)
        rf = _sgs_face_rate(i, ws.cptr, ws.cedge, ws.face_A, st.edges.L, aw)
        ub = sm2 === nothing ? 0.0 : _sgs_mom_speed(st, ws, sm2, i, aw)
        hc = _sgs_cfl_depth(t, st.volume[i], h)
        ℓ = length(st.cell_length) == n ? st.cell_length[i] : sqrt(st.cell_area[i])
        rv = (ub + sqrt(_G * hc)) / ℓ
        uA = 0.0; uT = 0.0
        for k in ws.cptr[i]:ws.cptr[i+1]-1
            e = ws.cedge[k]; ws.face_A[e] > 0 || continue
            uA = max(uA, abs(st.edges.flux_Q[e]) / ws.face_A[e])
            isfinite(B.A[e]) && B.A[e] > 0 && (uT = max(uT, abs(st.edges.flux_Q[e]) / B.A[e]))
        end
        rmax = max(rmax, rf, rv)
        @printf("    %6.1f  %.3f  %6.3f  %.3f  %.3f  %6.3f  %6.3f\n", x[i], rf, ub, sqrt(_G * hc), rv, uA, uT)
    end
    @printf("  → Δt = %.2f / %.3f = %.3f s (these cells)\n", courant, rmax, courant / rmax)
    # a few more steps with the solver's own Δt: does a limiter bind on the chute?
    chf = [e for e in fc if 200 <= fx[e] <= 400]
    rec = step_probe(st, chf; nsteps = 10, courant = courant)
    println("  10 more steps (no sources): Δt, and per chute face (s ", join(round.(Int, fx[chf]), " "),
            ") the discharge after the step, * = positivity limiter bound, c = critical limit bound")
    for r in rec
        @printf("    Δt %.3f s  %s\n", r.dt,
                join([@sprintf("%6.2f%s%s", abs(r.Q[k]), r.pos[k] ? "*" : " ", r.crit[k] ? "c" : " ") for k in eachindex(chf)], " "))
    end
    # the chute cells' outflow per step against their volume
    ci = [i for i in chan if 200 <= x[i] <= 400]
    r = rec[end]
    @printf("  last step: chute cells' volume %s m³; outflow per step |Q|·Δt ≈ %.1f m³\n",
            join([@sprintf("%.1f", r.vol[i]) for i in ci], " "), abs(r.Q[end]) * r.dt)
    return (; d, B, fc, fx, chan, x)
end

if abspath(PROGRAM_FILE) == @__FILE__
    args = copy(ARGS)
    k = findfirst(==("--"), args)
    extra = k === nothing ? String[] : args[k+1:end]
    k === nothing || (args = args[1:k-1])
    paths = length(args) >= 1 ? split(args[1], ",") : ["face", "cell"]
    mode = length(args) >= 2 ? String(args[2]) : "advection"
    tag = get(ENV, "DIAG_TAG", "")
    for pth in paths
        cj_run(String(pth), mode, extra; tag)
    end
end
