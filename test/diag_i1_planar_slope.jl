# test/diag_i1_planar_slope.jl — Paper 1 open issue I1: the planar-slope N/S
# asymmetry under the current default (TEST_CASES §2b: +0.088 at res 18)
# against the +0.050 that HYDRAULICS §1 / LEGACY §H15.1 cite for the 0.2.0
# configuration, and whether it decreases with refinement.
#
#   FLOODA5_NO_VIS=1 julia --project=. test/diag_i1_planar_slope.jl prep
#   FLOODA5_NO_VIS=1 julia --project=. test/diag_i1_planar_slope.jl run [-P N] [-T N] [--only REGEX] [--dry-run]
#   FLOODA5_NO_VIS=1 julia --project=. test/diag_i1_planar_slope.jl analyse
#
# Runs in $FLOODA5_CASES_DIR/i1_planar_slope (default test/case_runs/…); the
# case's own inputs are regenerated there (never shared with planar_slope).
# Same set-up as the `planar_slope` case (0.1 m³/s point source on a 0.1%
# plane, closed, 20 h, Δt ≤ 2 s), except output every 900 s and:
#   - meshes: A5 res 16, 18, 20 (+ the 25 m Cartesian control);
#   - configurations: legacy; "e3" = the WP1 run behind the cited +0.050
#     (v0.2 with the legacy, unoriented Q-centring: WP2c's consistent mode
#     came after it); v0.2; the 2×2×2 factorial from v0.2 towards
#     recommended (θ 0.9 → 1, limiter hybrid → positivity, η filter 0 →
#     0.05); recommended (= f10_pos_5 plus the open-boundary options, which
#     a closed domain should not see: checked bit for bit);
#   - source positions: p0 the case's (x = 400 m, centre line); p1 the WP1
#     runs' (51.0001, −0.0434); p2/p3 4 and 9 m north of p0 (inside the res-18
#     source cell); p4/p5 100 and 250 m east of p0 — for e3, v0.2 and recommended;
#   - "old": the WP1 E3 runs repeated on today's code with their own meshes
#     (test/planar_embankment/planar_mesh{16,18}_std.parquet) and source.
# `analyse` writes i1_metrics.csv (one row per run × frame: asym, A2,
# deflection, band fraction, wetted area, front position) and also
# re-measures the archived WP1 outputs (test/wp1_runs/planar_res{16,18}_E3.h5)
# with today's metric.
include(joinpath(@__DIR__, "..", "cases", "FloodA5Cases.jl"))
const FC = FloodA5Cases
const FA = FC.FA
using Printf

const NAME = "i1_planar_slope"
const Q, T_END, BAND = 0.1, 72000.0, FC.PLANAR_SLOPE_BAND
const RES = (16, 18, 20)
const M_LAT = 111320.0
const M_LON = 111320.0 * cosd(51.0)

const P0 = FC.planar_point()
const POS = Dict(
    "p0" => P0,
    "p1" => (51.0001, -0.0434),
    "p2" => (P0[1] + 4 / M_LAT, P0[2]),
    "p3" => (P0[1] + 9 / M_LAT, P0[2]),
    "p4" => (P0[1], P0[2] + 100 / M_LON),
    "p5" => (P0[1], P0[2] + 250 / M_LON))

const CONFIGS = Dict(
    "legacy" => ["--scheme", "legacy"],
    "e3"     => ["--scheme", "v0.2", "--q-centre-mode", "legacy"],
    "v02"    => ["--scheme", "v0.2"],
    "rec"    => ["--scheme", "recommended"])
for θ in ("09", "10"), lim in ("hyb", "pos"), ef in ("0", "5")
    (θ, lim, ef) == ("09", "hyb", "0") && continue      # = v02
    CONFIGS["f$(θ)_$(lim)_$(ef)"] = ["--scheme", "v0.2", "--q-centre-theta", θ == "09" ? "0.9" : "1.0",
                                     "--limiter", lim == "hyb" ? "hybrid" : "positivity",
                                     "--eta-filter", ef == "0" ? "0" : "0.05"]
end

common(pos) = ["--flow-model", "standard",
               "--injection-point", @sprintf("%.9f,%.9f,%g", POS[pos]..., Q), "--closed-boundaries",
               "--sim-duration", string(round(Int, T_END)), "--dt-max", "2", "--output-interval", "900"]

const OLD_MESH = Dict(r => joinpath(FC.REPO, "..", "FloodA5", "test", "planar_embankment", "planar_mesh$(r)_std.parquet")
                      for r in (16, 18))

function jobs()
    js = FC.Job[]
    add(name, mesh, cfg, pos; kw...) =
        push!(js, FC.Job(name, vcat(["--meshload", mesh], common(pos), CONFIGS[cfg]); threads = 2,
                         cfg = cfg, pos = pos, kw...))
    for r in RES
        mesh = "{case}/a5_res$r.parquet"
        for cfg in keys(CONFIGS)
            add("a5r$(r)_$(cfg)_p0", mesh, cfg, "p0"; mesh = "a5", res = r)
        end
        for pos in ("p1", "p2", "p3", "p4", "p5"), cfg in ("e3", "v02", "rec")
            add("a5r$(r)_$(cfg)_$(pos)", mesh, cfg, pos; mesh = "a5", res = r)
        end
    end
    for cfg in ("legacy", "e3", "v02", "rec")
        add("cart25_$(cfg)_p0", "{case}/cart_dx25.parquet", cfg, "p0"; mesh = "cartesian", res = 0)
    end
    for r in (16, 18), cfg in ("e3", "rec")
        isfile(OLD_MESH[r]) && add("old$(r)_$(cfg)_p1", OLD_MESH[r], cfg, "p1"; mesh = "a5_old", res = r)
    end
    return sort!(js; by = j -> (get(j.tags, :res, 0) == 20, j.name))   # res 20 last
end

function prep()
    aoi, dem = "{case}/planar_embankment_aoi.geojson", "{case}/planar_embankment_dem.tif"
    ps = [FC.Prep("dem", :python,
                  ["{repo}/test/planar_embankment/generate_planar_embankment_dem.py", "--out", "{case}",
                   "--emb-height", "0", "--emb-width", "0"];
                  outputs = ["{case}/planar_embankment_dem.tif", "{case}/planar_embankment_params.json",
                             "{case}/planar_embankment_aoi.geojson"])]
    for r in RES
        push!(ps, FC.Prep("a5_res$r", :floodmodel,
                          ["--meshgen", aoi, "--meshres", "$r", "--dem", dem,
                           "--meshout", "{case}/a5_res$r.parquet", "--flow-model", "standard", "--mesh-only"];
                          outputs = ["{case}/a5_res$r.parquet"]))
    end
    push!(ps, FC.Prep("cart_dx25", :floodmodel,
                      ["--meshgen-cartesian", aoi, "--dx", "25", "--dem", dem,
                       "--meshout", "{case}/cart_dx25.parquet", "--mesh-only"];
                      outputs = ["{case}/cart_dx25.parquet"]))
    return ps
end

const CASE = FC.Case(name = NAME, title = "I1: planar-slope asymmetry diagnosis", prep = prep(), jobs = jobs())

# ── analysis ──────────────────────────────────────────────────────────────
"Per-frame metrics of one run about source (lat0, lon0)."
function frame_rows(r, lat0, lon0)
    rows = NamedTuple[]
    x, _ = FA.shape_xy(r.mesh, lon0, lat0)
    for k in 1:FA.nframes(r)
        r.t[k] > 0 || continue
        pm = FA.planar_metrics(r, k; lon0, lat0, band = BAND)
        h = replace(FA.depth(r, k), NaN => 0.0)
        wet = h .> 0.001       # the plume is thin (≤ 2.5 cm): the 1 cm core stops growing after ~2 h
        push!(rows, (t = r.t[k], asym = pm.asym, A2 = pm.A2, deflection = pm.deflection,
                     band_frac = pm.V_band / max(pm.V_band + pm.V_ns, eps()),
                     wet_area = sum(r.mesh.area[wet]), x_front = any(wet) ? maximum(x[wet]) : 0.0,
                     stored = sum(replace(FA.volume(r, k), NaN => 0.0))))
    end
    return rows
end

function analyse()
    out = joinpath(FC.case_dir(CASE), "i1_metrics.csv")
    io = open(out, "w")
    println(io, "job,mesh,res,config,pos,t,asym,A2,deflection,band_frac,wet_area,x_front,stored,mass_balance_rel")
    emit(job, mesh, res, cfg, pos, rows, mb) = for q in rows
        @printf(io, "%s,%s,%d,%s,%s,%.1f,%.6g,%.6g,%.6g,%.6g,%.6g,%.6g,%.6g,%.3g\n",
                job, mesh, res, cfg, pos, q.t, q.asym, q.A2, q.deflection, q.band_frac, q.wet_area, q.x_front, q.stored, mb)
    end
    for j in CASE.jobs
        FC.job_status(CASE, j) === :done || (println("  skip $(j.name): not done"); continue)
        r = FA.load_run(FC.job_output(CASE, j))
        s = get(r.info, "summary", Dict())
        mb = abs(Float64(get(s, "conservation_error_m3", NaN))) / max(Float64(get(s, "vol_applied_m3", NaN)), eps())
        lat0, lon0 = POS[j.tags[:pos]]
        emit(j.name, j.tags[:mesh], j.tags[:res], j.tags[:cfg], j.tags[:pos], frame_rows(r, lat0, lon0), mb)
    end
    for r in (16, 18)      # the archived WP1 E3 outputs, today's metric
        p = joinpath(FC.REPO, "..", "FloodA5", "test", "wp1_runs", "planar_res$(r)_E3.h5")
        isfile(p) || continue
        run = FA.load_run(p; parquet = replace(OLD_MESH[r], ".parquet" => "_a5v0.parquet"))   # pre-migration (a5-v0) ids
        emit("wp1_res$(r)_E3", "a5_wp1", r, "e3_archived", "p1", frame_rows(run, POS["p1"]...), NaN)
    end
    close(io)
    println("wrote $out")
end

function main(args)
    cmd = isempty(args) ? "run" : args[1]
    opt(flag, d) = (i = findfirst(==(flag), args); i === nothing ? d : args[i+1])
    if cmd == "prep"
        FC.prepare(CASE)
    elseif cmd == "run"
        FC.prepare(CASE)
        re = opt("--only", nothing)
        sel = re === nothing ? nothing : (j -> occursin(Regex(re), j.name))
        ok = FC.run_jobs(CASE; select = sel, parallel = parse(Int, opt("-P", "2")),
                         threads = parse(Int, opt("-T", "2")), dry_run = "--dry-run" in args)
        ok || exit(1)
    elseif cmd == "analyse"
        analyse()
    elseif cmd == "list"
        foreach(j -> println(j.name), CASE.jobs)
    else
        error("unknown command $cmd")
    end
end
main(ARGS)
