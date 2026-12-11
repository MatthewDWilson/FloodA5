# cases/registry/channel_transition.jl — a gradual (stepped) contraction and
# expansion in a channel aligned with the grid: the water surface draws down
# into the throat and recovers after it, losing little head (docs/TEST_CASES.md
# §2h; HYDRAULICS §9.8).
#
# Why: where the width changes gradually, the shallow-water equations lose
# (almost) no head, but the level drops by the change in velocity head in the
# narrow reach. Local-inertial models have no convective acceleration, so they
# show neither the drawdown nor (by construction) any loss; SGS with
# `--sgs-momentum advection` should give the energy answer.
#
# Terrain (cases/scripts/channel_transition_dem.jl): `channel_constriction`'s
# channel (65 m, S = 0.0005, n = 0.03, 300 m³/s, a sill at s = 3500 m holding
# normal depth 2.99 m) with its walls stepping in one pixel each side at
# s = 1800, 1830, 1860 m (to 35 m), a throat to 2000 m, and out again at 2000,
# 2100, 2200 m. 4 h (steady after about 2 h).
#
# Runs: standard flow and SWE on the 5 m pixels; SGS on the exact 25 m blocks
# (`--sgs-sampling pixels`) without and with each momentum formulation.
# Metrics, per run, from the channel cells' levels at 4 h: the mean level above
# the transition (s = 1300–1750 m) and in the throat (s = 1900–1975 m) less
# normal depth (`afflux_up`, `throat`), the drawdown `throat − up`; and the
# same from 1-D answers started at the run's own level at s = 2700 m (so the
# downstream control drops out): local-inertial, lossless energy, energy with
# a Borda–Carnot loss at each widening step (`err_*_up`: the run less the
# answer above the transition; `drawdown_*`: the answer's drawdown).

const _CT_T = 14400.0
const _CT_SD = 2700.0
const _CT_UP = (1300.0, 1750.0)
const _CT_TH = (1900.0, 1975.0)
const _CT_JOBS = ("li5" => ("m5", "standard", String[]), "swe5" => ("m5", "swe", String[]),
                  "sgs25" => ("m25_sgs_px", "sgs", String[]),
                  "sgs25_loss" => ("m25_sgs_px", "sgs", ["--sgs-momentum", "loss"]),
                  "sgs25_adv" => ("m25_sgs_px", "sgs", ["--sgs-momentum", "advection"]))

"The generator's inflow point (lat, lon), s = 20 m on the axis."
function _ct_inflow(; P = 5.0, s_in = 20.0)
    mlon = 6_371_000.0 * cosd(51.0) * π / 180; mlat = 6_371_000.0 * π / 180
    return (round(51.0 + (P / 2) / mlat; digits = 9), round((P / 2 + s_in) / mlon; digits = 9))
end

"The 1-D answers above the transition and in the throat, from level ηd at s_d."
function _ct_1d(model, ηd, p)
    Q, n, S, Z0 = Float64(p["Q"]), Float64(p["n"]), Float64(p["S"]), Float64(p["Z0"])
    ss_ = Float64.(p["steps_s"]); ws_ = Float64.(p["steps_w"]); W1 = Float64(p["W1_raster"])
    W(s) = (w = W1; for k in eachindex(ss_); s >= ss_[k] && (w = ws_[k]); end; w)
    zb(s) = Z0 - S * s
    ss, ηs = cc_profile(model, ηd, _CT_SD, _CT_UP[1] - 100; Q, n, W, zb, edges = Tuple(reverse(ss_)))
    η1(sv) = (j = findfirst(<=(sv), ss); j == 1 ? ηs[1] : ηs[j] + (sv - ss[j]) / (ss[j-1] - ss[j]) * (ηs[j-1] - ηs[j]))
    return η1
end

function _ct_metrics(ctx)
    p = FA.FO.JSON3.read(read(joinpath(ctx.dir, "params.json"), String), Dict{String,Any})
    Q, n, S, Z0 = Float64(p["Q"]), Float64(p["n"]), Float64(p["S"]), Float64(p["Z0"])
    W1r = Float64(p["W1_raster"])
    zb(s) = Z0 - S * s
    hn = (Q * n / (W1r * sqrt(S)))^(3 / 5)
    lat_j, lon_j = _ct_inflow()
    out = Dict{String,Dict{String,Float64}}()
    for (name, r) in ctx.runs
        s = (r.mesh.lon .- Float64(p["lon0"])) .* Float64(p["m_per_deg_lon"])
        nn = (r.mesh.lat .- Float64(p["lat0"])) .* Float64(p["m_per_deg_lat"])
        k = FA.frame_at(r, _CT_T; tol = 300.0); η = FA.wse(r, k); h = FA.depth(r, k)
        inch(i) = isfinite(η[i]) && h[i] > 0 && abs(nn[i]) < Float64(p["W1"]) / 2
        dn = [η[i] for i in eachindex(s) if inch(i) && abs(s[i] - _CT_SD) <= 30]
        ηd = sum(dn) / length(dn)
        up = [i for i in eachindex(s) if inch(i) && _CT_UP[1] <= s[i] <= _CT_UP[2]]
        th = [i for i in eachindex(s) if inch(i) && _CT_TH[1] <= s[i] <= _CT_TH[2]]
        mean_above(ix) = sum(η[i] - (zb(s[i]) + hn) for i in ix) / length(ix)
        a_up = mean_above(up); a_th = mean_above(th)
        dd = Dict{String,Float64}("level_sd_minus_normal" => ηd - (zb(_CT_SD) + hn), "n_cells_up" => length(up),
                                  "n_cells_throat" => length(th), "afflux_up" => a_up, "throat" => a_th,
                                  "drawdown" => a_th - a_up, "stored_m3" => FA.storage(r, k),
                                  "inflow_mismatch_deg" => max(abs(Float64(p["inflow_lat"]) - lat_j),
                                                               abs(Float64(p["inflow_lon"]) - lon_j)))
        for m in (:li, :energy, :borda)
            dd["err_$(m)_up"], dd["drawdown_$m"] = try
                η1 = _ct_1d(m, ηd, p)
                (sum(η[i] - η1(s[i]) for i in up) / length(up),
                 sum(η1(s[i]) - zb(s[i]) - hn for i in th) / length(th) - sum(η1(s[i]) - zb(s[i]) - hn for i in up) / length(up))
            catch
                (NaN, NaN)
            end
        end
        out[name] = dd
    end
    return out
end

_ctm(m, j, k) = get(get(m, j, Dict{String,Float64}()), k, NaN)
_ct_r(x) = round(x; digits = 3)
_ct_detail(j) = m -> "$j: afflux $(_ct_r(_ctm(m, j, "afflux_up"))), drawdown $(_ct_r(_ctm(m, j, "drawdown"))) m " *
                     "(1-D from its own level: energy $(_ct_r(_ctm(m, j, "drawdown_energy"))), Borda " *
                     "$(_ct_r(_ctm(m, j, "drawdown_borda"))), local-inertial $(_ct_r(_ctm(m, j, "drawdown_li")))); " *
                     "level above less 1-D: energy $(_ct_r(_ctm(m, j, "err_energy_up"))), Borda " *
                     "$(_ct_r(_ctm(m, j, "err_borda_up"))), local-inertial $(_ct_r(_ctm(m, j, "err_li_up"))) m"
# within ±tol of the band between the energy and the Borda answers, above the transition
_ct_in_band(m, j, tol) = min(_ctm(m, j, "err_energy_up"), _ctm(m, j, "err_borda_up")) < tol &&
                         max(_ctm(m, j, "err_energy_up"), _ctm(m, j, "err_borda_up")) > -tol
_ct_draw_ok(m, j, tol) = abs(_ctm(m, j, "drawdown") - _ctm(m, j, "drawdown_energy")) < tol

let
    D = "{case}"
    dem5 = "$D/dem5.tif"; dem25 = "$D/dem25.tif"; mesh(n) = "$D/$n.parquet"
    prep = [Prep("dem", :julia, ["{repo}/cases/scripts/channel_transition_dem.jl", D];
                 outputs = [dem5, "$D/params.json", "$D/inflow.csv"]),
            Prep("dem25", :julia, ["{repo}/cases/scripts/block_dem.jl", dem5, dem25, "5"]; outputs = [dem25]),
            Prep("m5", :floodmodel, ["--meshgen-cartesian", dem5, "--meshout", mesh("m5"),
                                     "--flow-model", "standard", "--mesh-only"]; outputs = [mesh("m5")]),
            Prep("m25_sgs_px", :floodmodel, ["--meshgen-cartesian", dem25, "--dem", dem5, "--meshout", mesh("m25_sgs_px"),
                                             "--flow-model", "sgs", "--sgs-sampling", "pixels", "--mesh-only"];
                 outputs = [mesh("m25_sgs_px")])]
    lat, lon = _ct_inflow()
    jobs = [Job(name, ["--meshload", mesh(m), "--flow-model", fm, "--inflow-point", "$lat,$lon,$D/inflow.csv",
                       "--manning-n", "0.03", "--sim-duration", string(round(Int, _CT_T)), "--dt-max", "2",
                       "--output-interval", "900", extra...]; threads = 2, model = name)
            for (name, (m, fm, extra)) in _CT_JOBS]
    register!(Case(
        name = "channel_transition", tier = :standard,
        title = "A gradual contraction and expansion in a channel: the drawdown into the throat and the head lost",
        doc = "docs/TEST_CASES.md §2h",
        description = """
        channel_constriction's channel (65 m, slope 0.0005, 300 m³/s, n = 0.03,
        normal depth 2.99 m held by a sill downstream) narrowing in three
        one-pixel steps over 60 m to a throat 35 m wide and 140 m long, then
        widening in three steps over 200 m. The shallow-water equations draw
        the water surface down by about 0.44 m into the throat (energy) and
        lose little head; local-inertial models show neither. Runs: standard
        flow and SWE on the 5 m pixels; SGS on the exact 25 m blocks, without
        and with --sgs-momentum loss and advection. About 25 min.""",
        prep = prep, jobs = jobs,
        analyse = _ct_metrics,
        checks = [
            Check("each run's inflow point is the generator's", m -> all(_ctm(m, j, "inflow_mismatch_deg") < 1e-8 for j in keys(m))),
            Check("mass conserved in every run (|error| < 1e-6 of the volume added)",
                  m -> all(_ctm(m, j, "mass_balance_rel") < 1e-6 for j in keys(m))),
            # (Track M: 5 m SWE loses 0.11 m more than Borda — separation at the one-pixel
            # corners of the steps, as at channel_constriction’s opening)
            Check("SWE (5 m): the level above the transition at least the Borda answer (−5 cm)",
                  m -> _ctm(m, "swe5", "err_borda_up") > -0.05; detail = _ct_detail("swe5")),
            Check("SWE (5 m): the drawdown into the throat is the energy answer's (±5 cm)",
                  m -> _ct_draw_ok(m, "swe5", 0.05); detail = _ct_detail("swe5")),
            Check("SGS advection (25 m): the level above the transition between the energy and the Borda answers (±5 cm)",
                  m -> _ct_in_band(m, "sgs25_adv", 0.05); detail = _ct_detail("sgs25_adv")),
            Check("SGS advection (25 m): the drawdown into the throat is the energy answer's (±5 cm)",
                  m -> _ct_draw_ok(m, "sgs25_adv", 0.05); detail = _ct_detail("sgs25_adv")),
            Check("local-inertial (standard flow 5 m, SGS none and loss) have no drawdown (< 0.10 m): the gap advection closes",
                  m -> all(abs(_ctm(m, j, "drawdown")) < 0.10 for j in ("li5", "sgs25", "sgs25_loss"));
                  detail = m -> join((_ct_detail(j)(m) for j in ("li5", "sgs25", "sgs25_loss")), "; ")),
        ],
        rtol = Dict("*" => 1e-6), atol = Dict("*" => 1e-9),
    ))
end
