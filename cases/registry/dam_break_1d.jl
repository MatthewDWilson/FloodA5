# cases/registry/dam_break_1d.jl — Stoker (wet bed) and Ritter (dry bed) dam
# breaks on a flat, frictionless strip (docs/TEST_CASES.md §2j; HYDRAULICS §9.8).
#
# Why: the exact answers (cases/scripts/dam_break_1d.jl; SWASHES §4.1) test
# the momentum of the flow where it matters most: a rarefaction, a moving
# bore and a wet/dry front, with no friction to hide behind. The
# shallow-water equations give them; local-inertial models are slower
# (de Almeida & Bates 2013, doi:10.1002/wrcr.20366), bounded here by the
# Froude cap (standard flow) and the critical-flow limit (SGS).
#
# Terrain (cases/scripts/dam_break_dem.jl): a flat strip 3000 m × 25 m on
# 5 m pixels, every side closed, n = 0; the dam at x = 1000 m (a 25 m block
# edge); 2 m above it, 0.5 m (Stoker) or nothing (Ritter) below, from a
# depth raster (`--start-depth`). 120 s: nothing reaches an end of the strip.
#
# Runs, per dam break: standard flow and SWE on the 5 m pixels; SGS on the
# exact 25 m blocks without and with each momentum formulation. Metrics at 30,
# 60, 90 and 120 s from section depths (each column's volume over the strip's
# width and the column's length): the mean absolute depth error against the
# exact answer (`L1_t`); Stoker: the plateau depth (over the exact plateau
# less a cell each end) and the bore (where the depth crosses the mean of the
# plateau and the downstream depth); Ritter: the 0.1 m and 0.01 m fronts;
# the volume change (the strip is closed).

include(joinpath(@__DIR__, "..", "scripts", "dam_break_1d.jl"))

const _DB_TIMES = (30.0, 60.0, 90.0, 120.0)
const _DB_MODELS = ("li5" => ("m5", "standard", String[]), "swe5" => ("m5", "swe", String[]),
                    "sgs25" => ("m25_sgs_px", "sgs", String[]),
                    "sgs25_loss" => ("m25_sgs_px", "sgs", ["--sgs-momentum", "loss"]),
                    "sgs25_adv" => ("m25_sgs_px", "sgs", ["--sgs-momentum", "advection"]))

"Section depths along the strip: (x of column centres, depth, Δx)."
function _db_sections(x, vol, LY)
    cols = Dict{Float64,Float64}()
    for i in eachindex(x)
        v = vol[i]; isfinite(v) || continue
        k = round(x[i]; digits = 3); cols[k] = get(cols, k, 0.0) + v
    end
    xs = sort!(collect(keys(cols)))
    dx = length(xs) > 1 ? minimum(diff(xs)) : 1.0
    return xs, [cols[c] / (LY * dx) for c in xs], dx
end

"The x where the profile last exceeds `thr` (scanning downstream), interpolated; NaN if nowhere."
function _db_front(xs, d, thr)
    j = findlast(>(thr), d)
    (j === nothing || j == length(xs)) && return NaN
    return xs[j] + (d[j] - thr) / (d[j] - d[j+1]) * (xs[j+1] - xs[j])
end

function _db_metrics(ctx)
    p = FA.FO.JSON3.read(read(joinpath(ctx.dir, "params.json"), String), Dict{String,Any})
    x0, hL, LY = Float64(p["x0"]), Float64(p["hL"]), Float64(p["LY"])
    out = Dict{String,Dict{String,Float64}}()
    for (name, r) in ctx.runs
        hR = startswith(name, "stoker") ? Float64(p["hR_stoker"]) : 0.0
        st = dam_break_state(hL, hR)
        x = (r.mesh.lon .- Float64(p["lon0"])) .* Float64(p["m_per_deg_lon"])
        V0 = FA.stored_volume(r, 1)
        dd = Dict{String,Float64}("dt_first_frame" => FA.times(r)[1])
        worst = 0.0
        for tq in _DB_TIMES
            k = FA.frame_at(r, tq; tol = 5.0); t = FA.times(r)[k]   # (the exact answer at the frame's own time)
            xs, d, dx = _db_sections(x, FA.volume(r, k), LY)
            ex = [dam_break_h(c - x0, t, hL, hR) for c in xs]
            T = round(Int, tq)
            dd["L1_$T"] = sum(abs.(d .- ex)) / length(d)
            worst = max(worst, abs(FA.stored_volume(r, k) - V0) / V0)
            if hR > 0
                xb = x0 + (st.u_m - st.c_m) * t; xc = x0 + st.σ * t
                ix = findall(c -> xb + dx <= c <= xc - dx, xs)
                dd["plateau_$T"] = isempty(ix) ? NaN : sum(d[ix]) / length(ix)
                dd["bore_$T"] = _db_front(xs, d, (st.h_m + hR) / 2) - x0
                dd["bore_exact_$T"] = st.σ * t
            else
                for (thr, key) in ((0.1, "front01"), (0.01, "front001"))
                    dd["$(key)_$T"] = _db_front(xs, d, thr) - x0
                    dd["$(key)_exact_$T"] = (2 * sqrt(9.81 * hL) - sqrt(9 * 9.81 * thr)) * t
                end
            end
        end
        dd["plateau_exact"] = st.h_m
        dd["volume_change_rel"] = worst
        out[name] = dd
    end
    return out
end

_dbm(m, j, k) = get(get(m, j, Dict{String,Float64}()), k, NaN)
_db_r(x) = round(x; digits = 3)
_db_detail(j) = m -> begin
    s = "stoker_$j: L1 $(_db_r(_dbm(m, "stoker_$j", "L1_120"))) m, plateau $(_db_r(_dbm(m, "stoker_$j", "plateau_120"))) " *
        "(exact $(_db_r(_dbm(m, "stoker_$j", "plateau_exact")))), bore $(round(_dbm(m, "stoker_$j", "bore_120"); digits = 1)) m " *
        "(exact $(round(_dbm(m, "stoker_$j", "bore_exact_120"); digits = 1))); "
    s * "ritter_$j: L1 $(_db_r(_dbm(m, "ritter_$j", "L1_120"))) m, 0.1 m front $(round(_dbm(m, "ritter_$j", "front01_120"); digits = 1)) m " *
        "(exact $(round(_dbm(m, "ritter_$j", "front01_exact_120"); digits = 1))) — at 120 s"
end
_db_plateau_ok(m, j) = abs(_dbm(m, "stoker_$j", "plateau_120") / _dbm(m, "stoker_$j", "plateau_exact") - 1) < 0.03
_db_bore_ok(m, j) = abs(_dbm(m, "stoker_$j", "bore_120") - _dbm(m, "stoker_$j", "bore_exact_120")) < 25.0
_db_front_ok(m, j) = abs(_dbm(m, "ritter_$j", "front01_120") / _dbm(m, "ritter_$j", "front01_exact_120") - 1) < 0.10
const _DB_LI_XFAIL = "local-inertial: no advection of momentum; the Froude cap (standard flow) and the " *
                     "critical-flow limit (SGS) hold the flow back"

let
    D = "{case}"
    dem5 = "$D/dem5.tif"; dem25 = "$D/dem25.tif"; mesh(n) = "$D/$n.parquet"
    prep = [Prep("dem", :julia, ["{repo}/cases/scripts/dam_break_dem.jl", D];
                 outputs = [dem5, "$D/depth_stoker.tif", "$D/depth_ritter.tif", "$D/params.json"]),
            Prep("dem25", :julia, ["{repo}/cases/scripts/block_dem.jl", dem5, dem25, "5"]; outputs = [dem25]),
            Prep("m5", :floodmodel, ["--meshgen-cartesian", dem5, "--meshout", mesh("m5"),
                                     "--flow-model", "standard", "--mesh-only"]; outputs = [mesh("m5")]),
            Prep("m25_sgs_px", :floodmodel, ["--meshgen-cartesian", dem25, "--dem", dem5, "--meshout", mesh("m25_sgs_px"),
                                             "--flow-model", "sgs", "--sgs-sampling", "pixels", "--mesh-only"];
                 outputs = [mesh("m25_sgs_px")])]
    jobs = [Job("$(db)_$name", ["--meshload", mesh(m), "--flow-model", fm, "--start-depth", "$D/depth_$db.tif",
                                "--closed-boundaries", "--manning-n", "0", "--sim-duration", "120",
                                "--dt-max", "2", "--output-interval", "30", extra...]; threads = 1, model = name, dam = db)
            for db in ("stoker", "ritter") for (name, (m, fm, extra)) in _DB_MODELS]
    checks = [
        Check("the strip keeps its water (closed: volume change < 1e-9 of the volume)",
              m -> all(_dbm(m, j, "volume_change_rel") < 1e-9 for j in keys(m))),
        Check("SWE (5 m): mean depth error < 0.02 m at 120 s, both dam breaks",
              m -> _dbm(m, "stoker_swe5", "L1_120") < 0.02 && _dbm(m, "ritter_swe5", "L1_120") < 0.02;
              detail = _db_detail("swe5")),
        Check("SGS advection (25 m): mean depth error < 0.05 m at 120 s, both dam breaks",
              m -> _dbm(m, "stoker_sgs25_adv", "L1_120") < 0.05 && _dbm(m, "ritter_sgs25_adv", "L1_120") < 0.05;
              detail = _db_detail("sgs25_adv")),
        Check("SGS advection (25 m): the Stoker plateau within 3%", m -> _db_plateau_ok(m, "sgs25_adv");
              detail = _db_detail("sgs25_adv")),
        Check("SGS advection (25 m): the Stoker bore within 25 m", m -> _db_bore_ok(m, "sgs25_adv");
              detail = _db_detail("sgs25_adv")),
        Check("SGS advection (25 m): the Ritter 0.1 m front within 10%", m -> _db_front_ok(m, "sgs25_adv");
              detail = _db_detail("sgs25_adv"),
              xfail = "the front over a dry bed runs 18% short: the momentum terms ramp in over the first " *
                      "5 cm of face depth and the critical-flow limit holds the thin front (−13% with " *
                      "--sgs-critical off; 25 m SWE −2%)"),
    ]
    for (j, who) in (("li5", "standard flow (5 m)"), ("sgs25", "SGS none (25 m)"), ("sgs25_loss", "SGS loss (25 m)"))
        push!(checks, Check("$who: the Stoker bore within 25 m", m -> _db_bore_ok(m, j);
                            detail = _db_detail(j), xfail = _DB_LI_XFAIL))
    end
    register!(Case(
        name = "dam_break_1d", tier = :standard,
        title = "Stoker and Ritter dam breaks on a flat frictionless strip",
        doc = "docs/TEST_CASES.md §2j",
        description = """
        A flat strip 3000 m × 25 m, closed, frictionless; the dam at 1000 m;
        2 m of water above it and 0.5 m (Stoker) or none (Ritter) below. The
        exact answers (SWASHES §4.1): Stoker's plateau 1.1035 m behind a bore
        at 4.166 m/s, Ritter's front at 2√(g h) = 8.86 m/s. Runs, per dam
        break: standard flow and SWE on the 5 m pixels; SGS on the exact 25 m
        blocks, without and with --sgs-momentum loss and advection. About
        2 min.""",
        prep = prep, jobs = jobs, analyse = _db_metrics, checks = checks,
        rtol = Dict("*" => 1e-6), atol = Dict("*" => 1e-9),
    ))
end
