# test/diag_sgs_mom_oblique.jl
# ----------------------------
# P3 item 1 (wps10): where `--sgs-momentum advection` loses head on a channel
# oblique to the cells (`oblique_channel`, TEST_CASES §2f). Runs the case's
# SGS job (25 m blocks, pixel tables) in process for each angle and mode, then
# takes Phase A apart at the final (steady) state, face by face
# (`face_budget`, test/diag_sgs_mom_lib.jl): the head each term spends per
# face crossing, flux-weighted over the measuring reach s = 400–1000 m, by
# face orientation and by the branch (momentum / energy form) that acts.
#
#   FLOODA5_NO_VIS=1 julia --project=. -t 4 test/diag_sgs_mom_oblique.jl [ANGLES] [MODES] [-- extra flags]
#     ANGLES  comma list of 0, 26.565, 45 (default all)
#     MODES   comma list of none, advection (default both)
#     extra   passed to every run (e.g. --sgs-path cell)
#   env DIAG_CASE_DIR  the case's inputs (default test/case_runs/oblique_channel;
#                      `cases/run.jl prep oblique_channel` makes them)
#   env DIAG_OUT       where run outputs go (default test/wp1_runs/wps11/oblique)
#   env DIAG_T         simulated seconds (default 10800, the case's)
#
# Prints per run: the case metric (mean level − analytic over the reach) and
# the head budget; writes a CSV of every face in the reach next to the outputs.

include(joinpath(@__DIR__, "diag_sgs_mom_lib.jl"))

const OC_REPO = normpath(joinpath(@__DIR__, ".."))
const OC_DIR = get(ENV, "DIAG_CASE_DIR", joinpath(OC_REPO, "test", "case_runs", "oblique_channel"))
const OC_OUT = get(ENV, "DIAG_OUT", joinpath(OC_REPO, "test", "wp1_runs", "wps11", "oblique"))
const OC_T = parse(Float64, get(ENV, "DIAG_T", "10800"))
const OC_REACH = (400.0, 1000.0)

function _oc_inflow_pt(θ; P = 5.0, s_in = 20.0)       # as cases/registry/oblique_channel.jl
    mlon = 6_371_000.0 * cosd(51.0) * π / 180; mlat = 6_371_000.0 * π / 180
    x = P / 2 + s_in * cosd(θ); y = P / 2 - s_in * sind(θ)
    return (round(51.0 + y / mlat; digits = 9), round(x / mlon; digits = 9))
end

function oc_run(a::String, mode::String, extra::Vector{String}; tag = "")
    D = joinpath(OC_DIR, "a$a")
    p = read_params(joinpath(D, "params.json"))
    θ = Float64(p["angle_deg"])
    lat, lon = _oc_inflow_pt(θ)
    mkpath(OC_OUT)
    out = joinpath(OC_OUT, "sgs25_a$(a)_$(mode)$(tag).h5")
    argv = ["--meshload", joinpath(D, "m25_sgs_px.parquet"), "--flow-model", "sgs",
            "--inflow-point", "$lat,$lon,$(joinpath(D, "inflow.csv"))", "--manning-n", "0.035",
            "--sim-duration", string(round(Int, OC_T)), "--dt-max", "2", "--output-interval", "600",
            "--sgs-momentum", mode, "--no-prep", extra..., "--output", out]
    t0 = time()
    mesh, st = diag_run(argv)
    @printf("\n=== angle %s°, %s %s  (%.0f s wall)\n", a, mode, join(extra, " "), time() - t0)
    println("  cmd: julia --project=. --threads 4 FloodModel.jl ", join(argv, " "))
    return oc_analyse(mesh, st, p, a, mode, extra; out)
end

function oc_analyse(mesh, st, p, a, mode, extra; out = "")
    θ = Float64(p["angle_deg"]); d = (cosd(θ), -sind(θ)); nrm = (sind(θ), cosd(θ))
    x, y = cell_xy(mesh, p)
    s = x .* d[1] .+ y .* d[2]; nn = x .* nrm[1] .+ y .* nrm[2]
    hn = Float64(p["h_normal"]); S = Float64(p["S"]); Z0 = Float64(p["Z0"])
    wse = [wse_from_volume(st.sgs_tables[i], st.volume[i]) for i in eachindex(s)]
    sel = [i for i in eachindex(s) if OC_REACH[1] <= s[i] <= OC_REACH[2] && abs(nn[i]) < 12.5 && st.volume[i] > 0]
    err = [wse[i] - (Z0 - S * s[i] + hn) for i in sel]
    stored = sum(st.volume)
    @printf("  mean level − analytic over the reach: %+.3f m (min %+.3f, max %+.3f; %d cells); stored %.0f m³\n",
            sum(err) / length(err), minimum(err), maximum(err), length(err), stored)

    B, M = face_budget(mesh, st)
    sm = ensure_mom!(mesh, st)
    fx, fy = face_xy(x, y, st, sm)
    fs = fx .* d[1] .+ fy .* d[2]; fn = fx .* nrm[1] .+ fy .* nrm[2]
    E = st.edges
    faces = [e for e in 1:E.n_edges if OC_REACH[1] <= fs[e] <= OC_REACH[2] && isfinite(B.grav[e]) && abs(B.Q[e]) > 1e-6]
    Qtot = Float64(p["Q"])
    # face orientation: x-normal ("E/W" sides) or y-normal ("N/S" sides)
    isx(e) = abs(sm.nx[e]) > abs(sm.ny[e])
    # the angle between the flow (along the channel) and each face normal
    @printf("  %d wet faces in the reach carry Σ|Q| = %.1f m³/s (%.2f × the inflow)\n",
            length(faces), sum(abs(B.Q[e]) for e in faces), sum(abs(B.Q[e]) for e in faces) / Qtot)
    L = OC_REACH[2] - OC_REACH[1]
    println("  head spent per face crossing, flux-weighted over the reach (Σ|Q|·head/Q_in), m [and per m of reach]:")
    for (lab, grp) in (("all", faces), ("x-normal", filter(isx, faces)), ("y-normal", filter(!isx, faces)))
        isempty(grp) && continue
        fw(v) = sum(abs(B.Q[e]) * v[e] for e in grp) / Qtot
        @printf("    %-9s n=%3d  grav %+.3f  fric %+.3f  mom %+.3f (mom-form %+.3f, energy-form %+.3f)   [S_mom %.2e]\n",
                lab, length(grp), fw(B.head_grav), fw(B.head_fric), fw(B.head_mom), fw(B.head_mom_m), fw(B.head_mom_e),
                fw(B.head_mom) / L)
    end
    # the branch that acts, flux weighted
    qw(f) = sum(abs(B.Q[e]) for e in faces if f(e); init = 0.0) / sum(abs(B.Q[e]) for e in faces)
    @printf("  flux share: energy form (β=1) %.2f, momentum form (β=0) %.2f, blend %.2f; w=0 %.2f\n",
            qw(e -> B.beta[e] >= 1.0), qw(e -> B.beta[e] <= 0.0), qw(e -> 0 < B.beta[e] < 1), qw(e -> B.w[e] <= 0))
    @printf("  flux-weighted u_f / w: x-normal %.3f, y-normal %.3f; a_p: x %.3f, y %.3f\n",
            _fwr(B, faces, isx, e -> B.uf[e] / max(B.w[e], 1e-9)), _fwr(B, faces, e -> !isx(e), e -> B.uf[e] / max(B.w[e], 1e-9)),
            _fwr(B, faces, isx, e -> B.a_p[e]), _fwr(B, faces, e -> !isx(e), e -> B.a_p[e]))
    # the same terms with other inflow velocities w (offline, this state)
    W = alt_w(st, M, B)
    print("  momentum-term head over the reach with other w (offline, this state):")
    for k in ("proj", "absM", "ke", "speed")
        hd = mom_head(B, M, st, W[k])
        @printf("  %s %+.3f", k, sum(abs(B.Q[e]) * (isfinite(hd[e]) ? hd[e] : 0.0) for e in faces) / Qtot)
    end
    println(" m")
    # a sample of faces near the middle of the reach
    mid = sort(filter(e -> 600 <= fs[e] <= 700, faces); by = e -> fs[e])
    println("  faces with s in 600–700 m:")
    println("      s      n   nrm   Q(m3/s)   a_p    u_f    w     β    h_grav  h_fric  h_mom   wf_i  wf_j")
    for e in mid
        @printf("    %6.1f %6.1f  %s %8.3f  %5.3f  %5.3f %5.3f  %4.2f  %+.4f %+.4f %+.4f  %4.2f  %4.2f\n",
                fs[e], fn[e], isx(e) ? " x " : " y ", B.Q[e], B.a_p[e], B.uf[e], B.w[e], B.beta[e],
                B.head_grav[e], B.head_fric[e], B.head_mom[e], B.wfi[e], B.wfj[e])
    end
    # cells near the middle of the reach: the Perot vector and the inflow
    # velocity M/Φ in the channel frame (along, across), against the channel
    # velocity Q/(W_r·h) at the cell's own depth over the channel bed
    println("  cells with s in 600–700 m (ū and M/Φ: along / across the channel, m/s):")
    println("      s      n    wf    δx     δy     ū_al   ū_cr   (M/Φ)_al (M/Φ)_cr  Φ(m3/s)  U_chan  sides in → out")
    Wr = Float64(p["W_raster"])
    cptr, cedge = _cell_csr!(st, st.ws)
    for i in sort([i for i in eachindex(s) if 600 <= s[i] <= 700 && abs(nn[i]) < 30 && st.volume[i] > 0]; by = i -> s[i])
        t = st.sgs_tables[i]
        ua = M.ubx[i] * d[1] + M.uby[i] * d[2]; uc = M.ubx[i] * nrm[1] + M.uby[i] * nrm[2]
        Ph = M.Phi[i]
        ma = Ph > 0 ? (M.Mx[i] * d[1] + M.My[i] * d[2]) / Ph : NaN
        mc = Ph > 0 ? (M.Mx[i] * nrm[1] + M.My[i] * nrm[2]) / Ph : NaN
        hch = wse[i] - (Z0 - S * s[i])                 # depth over the channel bed at the cell's centre line
        sides = String[]
        for k in cptr[i]:cptr[i+1]-1
            e = cedge[k]; Q = E.flux_Q[e]; abs(Q) > 1e-3 || continue
            qo = E.cell_i[e] == i ? -Q : Q              # outflow from i
            nx = E.cell_i[e] == i ? sm.nx[e] : -sm.nx[e]; ny = E.cell_i[e] == i ? sm.ny[e] : -sm.ny[e]
            side = abs(nx) > abs(ny) ? (nx > 0 ? "E" : "W") : (ny > 0 ? "N" : "S")
            push!(sides, @sprintf("%s%+.1f", side, qo))
        end
        @printf("    %6.1f %6.1f  %4.2f %+6.2f %+6.2f  %+6.3f %+6.3f  %+7.3f %+7.3f  %7.2f  %6.3f  %s\n",
                s[i], nn[i], st.ws.wfrac[i], st.ws.wcx[i], st.ws.wcy[i], ua, uc, ma, mc, Ph,
                Float64(p["Q"]) / (Wr * hch), join(sides, " "))
    end
    if !isempty(out)
        csv = replace(out, ".h5" => "_faces.csv")
        open(csv, "w") do io
            println(io, "e,s,n,xnormal,Q,A,a_p,L,Lstar,h,uf,w,beta,head_grav,head_fric,head_mom,head_mom_m,head_mom_e,wfi,wfj")
            for e in faces
                println(io, join((e, fs[e], fn[e], isx(e), B.Q[e], B.A[e], B.a_p[e], B.L[e], B.Lstar[e], B.h[e], B.uf[e],
                                  B.w[e], B.beta[e], B.head_grav[e], B.head_fric[e], B.head_mom[e], B.head_mom_m[e],
                                  B.head_mom_e[e], B.wfi[e], B.wfj[e]), ","))
            end
        end
    end
    return (; err_mean = sum(err) / length(err), stored, B, faces, fs, fn)
end

_fwr(B, faces, f, v) = (g = filter(f, faces); isempty(g) ? NaN : sum(abs(B.Q[e]) * v(e) for e in g) / sum(abs(B.Q[e]) for e in g))

if abspath(PROGRAM_FILE) == @__FILE__
    args = copy(ARGS)
    k = findfirst(==("--"), args)
    extra = k === nothing ? String[] : args[k+1:end]
    k === nothing || (args = args[1:k-1])
    angles = length(args) >= 1 ? split(args[1], ",") : ["0", "26.565", "45"]
    modes = length(args) >= 2 ? split(args[2], ",") : ["none", "advection"]
    tag = get(ENV, "DIAG_TAG", "")
    for a in angles, m in modes
        oc_run(String(a), String(m), extra; tag)
    end
end
