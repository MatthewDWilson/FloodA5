# cases/registry/channel_jump.jl — a stationary hydraulic jump on the apron
# below a chute, held by a sill (docs/TEST_CASES.md §2i; HYDRAULICS §9.8).
#
# Why: a model with the momentum of the flow carries the supercritical flow
# off the chute and puts the jump where the momentum balance (Bélanger) puts
# it. Local-inertial models cannot carry Froude numbers near 4 (standard flow
# caps the Froude number at 0.8; SGS limits each face to critical flow), so
# their flow down the chute is near critical depth and they have no jump.
#
# Terrain (cases/scripts/channel_jump_dem.jl): a channel 20 m wide, n = 0.015,
# 40 m³/s (q = 2 m²/s): a pool, a chute at 0.05 from s = 200 to 400 m (normal
# depth 0.30 m, Fr 3.9), a horizontal apron to s = 1000 m, a sill 0.20 m
# high, then a steep outlet. 2 h (steady after about 1 h).
#
# Runs: standard flow and SWE on the 5 m pixels; SGS on the exact 25 m blocks
# (`--sgs-sampling pixels`) without and with `--sgs-momentum advection`, and
# (0.23.0) with advection and the chute's time-step fixes (`--sgs-mom-dt area
# --sgs-mom-residence on`) at Courant 0.5 and 0.35.
# Metrics at 2 h, from each column's depth (cells' level less their lowest
# bed — for an SGS block on the chute, the depth at its downstream end, which
# is what its faces carry; a sloping block's level-pool volume is not the
# sheet's): the chute depth over s = 300–390 m, the toe (where the depth first
# passes the mean of the two sequent depths, s ≥ 300 m), the depth 50–150 m
# below the toe less the 1-D subcritical profile and against the sequent
# depth of the 1-D supercritical depth at the run's own toe (Bélanger)
# (cases/scripts/channel_jump_1d.jl).

include(joinpath(@__DIR__, "..", "scripts", "channel_jump_1d.jl"))

const _CJ_T = 7200.0
# The chute's fixes (0.23.0, HYDRAULICS §9.8): the time step's face speed from the
# kernel's flow area and the residence-time limit, so that the positivity limiter
# never sets the chute's depth.
const _CJ_FIX = ["--sgs-mom-dt", "area", "--sgs-mom-residence", "on"]
const _CJ_JOBS = ("li5" => ("m5", "standard", String[]), "swe5" => ("m5", "swe", String[]),
                  "sgs25" => ("m25_sgs_px", "sgs", String[]),
                  "sgs25_adv" => ("m25_sgs_px", "sgs", ["--sgs-momentum", "advection"]),
                  "sgs25_adv_fix" => ("m25_sgs_px", "sgs", vcat(["--sgs-momentum", "advection"], _CJ_FIX)),
                  "sgs25_adv_fix_c035" => ("m25_sgs_px", "sgs", vcat(["--sgs-momentum", "advection"], _CJ_FIX,
                                                                     ["--courant", "0.35"])))

"The generator's inflow point (lat, lon): s = 20 m on the axis (15 m north of the origin)."
function _cj_inflow(; P = 5.0, s_in = 20.0, OY = 15.0)
    mlon = 6_371_000.0 * cosd(51.0) * π / 180; mlat = 6_371_000.0 * π / 180
    return (round(51.0 + OY / mlat; digits = 9), round((P / 2 + s_in) / mlon; digits = 9))
end

"The 1-D answer for the raster's terrain."
_cj_answer(p) = cj_answer(; q = Float64(p["Q"]) / Float64(p["W_raster"]), n = Float64(p["n"]),
                          S1 = Float64(p["S1"]), s_brink = Float64(p["s_brink_raster"]),
                          s_apron = Float64(p["s_apron_raster"]), s_sill = Float64(p["s_sill_raster"]),
                          p = Float64(p["p_sill"]))

"Column depths: the mean depth of each column's (by cell centre s) channel cells → (s, d, Δs)."
function _cj_sections(s, n, h, W)
    cols = Dict{Float64,Tuple{Float64,Int}}()
    for i in eachindex(s)
        abs(n[i]) < W / 2 || continue
        v = isfinite(h[i]) ? h[i] : 0.0
        k = round(s[i]; digits = 3); (a, c) = get(cols, k, (0.0, 0)); cols[k] = (a + v, c + 1)
    end
    ss = sort!(collect(keys(cols)))
    ds = length(ss) > 1 ? minimum(diff(ss)) : 1.0
    return ss, [cols[x][1] / cols[x][2] for x in ss], ds
end

function _cj_metrics(ctx)
    p = FA.FO.JSON3.read(read(joinpath(ctx.dir, "params.json"), String), Dict{String,Any})
    W = Float64(p["W_raster"]); q = Float64(p["Q"]) / W
    a = _cj_answer(p)
    mid = (a.h1 + a.h2) / 2
    lat_j, lon_j = _cj_inflow()
    out = Dict{String,Dict{String,Float64}}()
    for (name, r) in ctx.runs
        s = (r.mesh.lon .- Float64(p["lon0"])) .* Float64(p["m_per_deg_lon"])
        nn = (r.mesh.lat .- Float64(p["lat0"])) .* Float64(p["m_per_deg_lat"])
        k = FA.frame_at(r, _CJ_T; tol = 300.0)
        ss, d, ds = _cj_sections(s, nn, FA.depth(r, k), W)
        mean_in(lo, hi) = (ix = findall(x -> lo <= x <= hi, ss); isempty(ix) ? NaN : sum(d[ix]) / length(ix))
        chute = mean_in(300.0, 390.0)
        j = findfirst(x -> ss[x] >= 300.0 && d[x] > mid, eachindex(ss))
        toe = j === nothing || j == 1 || d[j-1] > mid ? NaN : ss[j-1] + (mid - d[j-1]) / (d[j] - d[j-1]) * (ss[j] - ss[j-1])
        dd = Dict{String,Float64}("chute_depth" => chute, "chute_depth_1d" => a.h_normal,
                                  "toe" => toe, "toe_1d" => a.toe, "h1_1d" => a.h1, "h2_1d" => a.h2,
                                  "stored_m3" => FA.storage(r, k),
                                  "inflow_mismatch_deg" => max(abs(Float64(p["inflow_lat"]) - lat_j),
                                                               abs(Float64(p["inflow_lon"]) - lon_j)))
        dd["down_minus_1d"] = NaN; dd["h_down"] = NaN; dd["sequent_ratio"] = NaN; dd["M_ratio"] = NaN
        if isfinite(toe)
            ix = findall(x -> toe + 50 <= x <= toe + 150, ss)
            isempty(ix) || (dd["down_minus_1d"] = sum(d[x] - cj_interp(a.sub..., ss[x]) for x in ix) / length(ix))
            h_dn = mean_in(toe + 50, toe + 150); dd["h_down"] = h_dn
            # Bélanger at the run's own toe: the sequent of the 1-D supercritical depth there
            h1t = cj_interp(a.sup..., toe)
            dd["sequent_ratio"] = h_dn / cj_sequent(q, h1t)
            # the momentum function: below the toe against the chute's (the supercritical inflow)
            dd["M_ratio"] = cj_M(q, h_dn) / cj_M(q, chute)
        end
        out[name] = dd
    end
    return out
end

_cjm(m, j, k) = get(get(m, j, Dict{String,Float64}()), k, NaN)
_cj_r(x) = round(x; digits = 3)
_cj_detail(j) = m -> "$j: chute depth $(_cj_r(_cjm(m, j, "chute_depth"))) m (1-D $(_cj_r(_cjm(m, j, "chute_depth_1d")))), " *
                     "toe $(round(_cjm(m, j, "toe"); digits = 1)) m (1-D $(round(_cjm(m, j, "toe_1d"); digits = 1))), " *
                     "depth below the toe / Bélanger's $(_cj_r(_cjm(m, j, "sequent_ratio"))), less the 1-D profile " *
                     "$(_cj_r(_cjm(m, j, "down_minus_1d"))) m"
_cj_chute_ok(m, j) = abs(_cjm(m, j, "chute_depth") / _cjm(m, j, "chute_depth_1d") - 1) < 0.10
_cj_toe_ok(m, j) = abs(_cjm(m, j, "toe") - _cjm(m, j, "toe_1d")) < 25.0
_cj_down_ok(m, j) = abs(_cjm(m, j, "down_minus_1d")) < 0.10
const _CJ_LI_XFAIL = "local-inertial: the Froude cap (standard flow) and the critical-flow limit (SGS) " *
                     "keep the chute near critical depth, so there is no supercritical flow to jump"
# 0.17.0's flow path at the face's level (`--sgs-path face`) deepens SGS advection's chute: 0.343 m
# (+14%) against 0.313 m with `--sgs-path cell` (the toe 399.0 m against 425.7 m). The cause (0.23.0):
# the time step read the face speed from the rate area, so Q·Δt passed a chute block's volume and the
# positivity limiter set the depth. Fixed by `--sgs-mom-dt area --sgs-mom-residence on` (the
# `sgs25_adv_fix*` runs, which must pass); plain advection keeps the expected failure.
const _CJ_ADV_XFAIL = "SGS advection without the chute's time-step fixes (--sgs-mom-dt legacy, no residence " *
                      "limit): with --sgs-path face Q·Δt passes a chute block's volume and the positivity " *
                      "limiter sets the depth, 14% deep (0.343 m); fixed by --sgs-mom-dt area " *
                      "--sgs-mom-residence on (HYDRAULICS §9.8)"

let
    D = "{case}"
    dem5 = "$D/dem5.tif"; dem25 = "$D/dem25.tif"; mesh(n) = "$D/$n.parquet"
    prep = [Prep("dem", :julia, ["{repo}/cases/scripts/channel_jump_dem.jl", D];
                 outputs = [dem5, "$D/params.json", "$D/inflow.csv"]),
            Prep("dem25", :julia, ["{repo}/cases/scripts/block_dem.jl", dem5, dem25, "5"]; outputs = [dem25]),
            Prep("m5", :floodmodel, ["--meshgen-cartesian", dem5, "--meshout", mesh("m5"),
                                     "--flow-model", "standard", "--mesh-only"]; outputs = [mesh("m5")]),
            Prep("m25_sgs_px", :floodmodel, ["--meshgen-cartesian", dem25, "--dem", dem5, "--meshout", mesh("m25_sgs_px"),
                                             "--flow-model", "sgs", "--sgs-sampling", "pixels", "--mesh-only"];
                 outputs = [mesh("m25_sgs_px")])]
    lat, lon = _cj_inflow()
    jobs = [Job(name, ["--meshload", mesh(m), "--flow-model", fm, "--inflow-point", "$lat,$lon,$D/inflow.csv",
                       "--manning-n", "0.015", "--sim-duration", string(round(Int, _CJ_T)), "--dt-max", "2",
                       "--output-interval", "900", extra...]; threads = 2, model = name)
            for (name, (m, fm, extra)) in _CJ_JOBS]
    checks = [
        Check("each run's inflow point is the generator's", m -> all(_cjm(m, j, "inflow_mismatch_deg") < 1e-8 for j in keys(m))),
        Check("mass conserved in every run (|error| < 1e-6 of the volume added)",
              m -> all(_cjm(m, j, "mass_balance_rel") < 1e-6 for j in keys(m))),
    ]
    for (j, who) in (("swe5", "SWE (5 m)"), ("sgs25_adv", "SGS advection (25 m)"),
                     ("sgs25_adv_fix", "SGS advection with the chute's fixes (25 m)"),
                     ("sgs25_adv_fix_c035", "SGS advection with the chute's fixes, Courant 0.35 (25 m)"))
        push!(checks, Check("$who: the chute depth within 10% of normal depth (0.30 m)", m -> _cj_chute_ok(m, j);
                            detail = _cj_detail(j), xfail = j == "sgs25_adv" ? _CJ_ADV_XFAIL : ""))
        push!(checks, Check("$who: the toe within 25 m of the 1-D answer (405 m)", m -> _cj_toe_ok(m, j);
                            detail = _cj_detail(j)))
        push!(checks, Check("$who: the depth 50–150 m below the toe within 10 cm of the 1-D subcritical profile", m -> _cj_down_ok(m, j);
                            detail = _cj_detail(j)))
    end
    for (j, who) in (("li5", "standard flow (5 m)"), ("sgs25", "SGS none (25 m)"))
        push!(checks, Check("$who: the chute depth within 10% of normal depth (0.30 m)", m -> _cj_chute_ok(m, j);
                            detail = _cj_detail(j), xfail = _CJ_LI_XFAIL))
    end
    register!(Case(
        name = "channel_jump", tier = :standard,
        title = "A stationary hydraulic jump below a chute (Bélanger)",
        doc = "docs/TEST_CASES.md §2i",
        description = """
        A channel 20 m wide (n = 0.015, 40 m³/s): a pool, a chute at 0.05
        (normal depth 0.30 m, Froude 3.9), a horizontal apron and a sill 0.20 m
        high. The 1-D answer (H3 down the chute and apron, H2 up from the sill,
        the toe where the sequent depth meets the subcritical profile) puts the
        toe at 404.5 m (h₁ 0.32 m, h₂ 1.43 m). Runs: standard flow and SWE on the
        5 m pixels; SGS on the exact 25 m blocks, without and with
        --sgs-momentum advection, and with advection and the chute's
        time-step fixes (--sgs-mom-dt area --sgs-mom-residence on) at
        Courant 0.5 and 0.35. About 15 min.""",
        prep = prep, jobs = jobs, analyse = _cj_metrics, checks = checks,
        rtol = Dict("*" => 1e-6), atol = Dict("*" => 1e-9),
    ))
end
