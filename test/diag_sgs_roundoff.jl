# test/diag_sgs_roundoff.jl — SGS on rHEALPix (~22 m, Carlisle) is smooth or
# checkerboarded depending on round-off in the bed (0.10.0 finding; write-up in
# projectinstructions/FloodA5_SGS_rHEALPix_Roundoff_2026-12.md; HYDRAULICS
# §9.7). Each job builds the
# SGS mesh exactly as `mesh_families_carlisle` does, with uniform noise of
# amplitude ε (seeded) on the 5 m Carlisle DEM as it is sampled (the mesh
# generator's `--dem-perturb ε,seed`, 0.15.0), runs the case's job (to 55.5 h)
# and measures the checkerboard as the case's checks do.
#
#   FLOODA5_NO_VIS=1 julia --project=. test/diag_sgs_roundoff.jl run [--dir DIR] [-P N] [-T N] [--jobs SPEC] [--raw-dir D]
#                                                                [--run-args "FLAGS"] [--tag T] [--duration S]
#   FLOODA5_NO_VIS=1 julia --project=. test/diag_sgs_roundoff.jl analyse [--dir DIR] [EXTRA.h5 …]
#
# SPEC: comma-separated family:ε:seed, any `mesh_families_carlisle` family: cart
# and the DGGS families are generated; the planar ones (hex, rotcart, voronoi, …)
# start from the case's <fam>_raw.parquet in D (default the case's directory:
# `cases/run.jl prep mesh_families_carlisle` first);
# ε = 0 is the unperturbed DEM (the case itself, on this machine). Default:
# rhealpix 0; 1e-10 × seeds 1–6; 1e-3 × seeds 1–2; hex 1e-10 × seeds 1–2.
# DIR defaults to $FLOODA5_CASES_DIR/sgs_roundoff (or test/case_runs/…).
# A job whose output exists and completed is skipped (resume by re-running).
# --run-args adds flags to every run (e.g. "--sgs-path smooth" or
# "--courant 0.4"); --tag T names the runs <job>_T.h5 (the meshes are shared
# between tags); --duration S ends the runs at S seconds (default 199800,
# 55.5 h; the checkerboard is established by 12 h, 43200; `analyse` then
# measures the last frame).
# `analyse` writes DIR/sgs_roundoff.csv: per run the storage drop on the rising
# limb (40–55.5 h, relative), the fraction of wet cells that are local level
# extrema and the rms level residual at 55.5 h (FA.noise_metrics), the storage
# at 55.5 h and the first time storage falls (h). The case's check is
# storage_drop_rel == 0 and extrema < 0.05.
include(joinpath(@__DIR__, "..", "cases", "FloodA5Cases.jl"))
const FC = FloodA5Cases
const FA = FC.FA
using Printf

opt(args, flag, d) = (i = findfirst(==(flag), args); i === nothing ? d : args[i+1])

const CARL = joinpath(FC.REPO, "test", "carlisle")
const DEM = joinpath(CARL, "Carlisle_LiDAR_5m_mean.tif")
const AOI = joinpath(CARL, "Carlisle_domain.geojson")
const BCI = joinpath(CARL, "carlisle_wgs84.bci")
const DEFAULT_JOBS = "rhealpix:0:0," * join(("rhealpix:1e-10:$s" for s in 1:6), ",") * "," *
                     join(("rhealpix:1e-3:$s" for s in 1:2), ",") * "," * join(("hex:1e-10:$s" for s in 1:2), ",")

jobname(fam, ε, seed) = ε == 0 ? "$(fam)_sgs_e0" : "$(fam)_sgs_e$(@sprintf("%.0e", ε))_s$seed"

julia(args...; threads) = `$(Base.julia_cmd()) --project=$(FC.REPO) --threads $threads $(joinpath(FC.REPO, "FloodModel.jl")) $args`

const DGGS = ("h3", "igeo7", "isea3h", "healpix", "rhealpix")
const RAW_DIR = Ref(joinpath(FC.case_root(), "mesh_families_carlisle"))

"Mesh-generation command of family `fam` (as `mesh_families_carlisle` builds its SGS mesh) with DEM `dem`."
function prep_cmd(fam, ε, seed, mesh)
    tail = ("--dem", DEM, (ε == 0 ? () : ("--dem-perturb", "$ε,$seed"))..., "--meshout", mesh, "--flow-model", "sgs", "--mesh-only")
    fam in DGGS && return julia("--meshgen-dggs", AOI, "--dggs", fam, "--dx", "22.2", tail...; threads = 1)
    fam == "cart" && return julia("--meshgen-cartesian", AOI, "--dx", "22.2", tail...; threads = 1)
    # planar families (hex, rotcart, voronoi, …) start from the case's raw mesh
    raw = joinpath(RAW_DIR[], fam * "_raw.parquet")
    isfile(raw) || error("$raw missing: run `cases/run.jl prep mesh_families_carlisle` first (or pass --raw-dir)")
    return julia("--meshload", raw, tail...; threads = 1)
end

const RUN_ARGS = String[]; const TAG = Ref(""); const DURATION = Ref("199800")

run_cmd(mesh, out; threads) = julia("--meshload", mesh, "--flow-model", "sgs", "--inflow-bci", BCI,
                                    "--sim-duration", DURATION[], "--dt-max", "10", "--output-interval", "1800",
                                    RUN_ARGS..., "--output", out; threads)

completed(h5) = isfile(h5) && get(get(FA.FO.run_info(h5), "summary", Dict()), "completed", false) == true

function do_job(dir, fam, ε, seed, T)
    mname = jobname(fam, ε, seed)
    name = isempty(TAG[]) ? mname : mname * "_" * TAG[]
    h5, log = joinpath(dir, name * ".h5"), joinpath(dir, name * ".log")
    completed(h5) && (println("  $name: done before"); return)
    mesh = joinpath(dir, mname * ".parquet")
    t0 = time()
    withenv("FLOODA5_NO_VIS" => "1") do
        isfile(mesh) || run(pipeline(prep_cmd(fam, ε, seed, mesh); stdout = joinpath(dir, mname * "_prep.log"), stderr = joinpath(dir, mname * "_prep.log")))
        run(pipeline(run_cmd(mesh, h5; threads = T); stdout = log, stderr = log))
    end
    @printf("  %s: done (%.0f s)\n", name, time() - t0)
end

function metrics(h5)
    r = FA.load_run(h5)
    t_end = r.t[end]                       # (a shorter run: the whole run, and its last frame)
    ks = t_end < 55.5 * 3600 - 1 ? collect(1:FA.nframes(r)) : [k for k in 1:FA.nframes(r) if r.t[k] >= 40 * 3600 - 1]
    S = [FA.stored_volume(r, k) for k in ks]
    drop = sum(max(0.0, S[i-1] - S[i]) for i in 2:length(S)) / S[end]
    Sall = [FA.stored_volume(r, k) for k in 1:FA.nframes(r)]
    i = findfirst(i -> Sall[i] < Sall[i-1], 2:length(Sall))
    nm = FA.noise_metrics(r, FA.frame_at(r, min(55.5 * 3600, t_end); tol = 1.0))
    return (; drop, extrema = nm.extrema, r_rms_mm = nm.r_rms, storage = S[end],
            first_fall_h = i === nothing ? NaN : r.t[i+1] / 3600)
end

function main(args)
    cmd = isempty(args) ? "" : args[1]
    dir = opt(args, "--dir", joinpath(FC.case_root(), "sgs_roundoff"))
    mkpath(dir)
    RAW_DIR[] = opt(args, "--raw-dir", RAW_DIR[])
    append!(RUN_ARGS, split(opt(args, "--run-args", "")))
    TAG[] = opt(args, "--tag", ""); DURATION[] = opt(args, "--duration", DURATION[])
    if cmd == "run"
        P, T = parse(Int, opt(args, "-P", "4")), parse(Int, opt(args, "-T", "4"))
        jobs = [(s[1], parse(Float64, s[2]), parse(Int, s[3])) for s in split.(split(opt(args, "--jobs", DEFAULT_JOBS), ","), ":")]
        asyncmap(j -> do_job(dir, j..., T), jobs; ntasks = P)
    elseif cmd == "analyse"
        files = sort(filter(f -> endswith(f, ".h5"), readdir(dir; join = true)))
        append!(files, filter(f -> endswith(f, ".h5"), args[2:end]))
        open(joinpath(dir, "sgs_roundoff.csv"), "w") do io
            println(io, "run,storage_drop_rel,extrema,r_rms_mm,storage_m3,first_fall_h,check")
            @printf("%-28s %8s %8s %9s %12s %9s  %s\n", "run", "drop", "extrema", "r_rms mm", "storage m3", "fall h", "check")
            for f in files
                completed(f) || (println(rpad(basename(f), 28), " (incomplete)"); continue)
                m = metrics(f)
                ok = m.drop == 0 && m.extrema < 0.05
                @printf("%-28s %8.4f %8.4f %9.1f %12.6e %9.2f  %s\n", basename(f), m.drop, m.extrema, m.r_rms_mm, m.storage, m.first_fall_h, ok ? "smooth" : "CHECKERBOARD")
                println(io, join((f, m.drop, m.extrema, m.r_rms_mm, m.storage, m.first_fall_h, ok ? "smooth" : "checkerboard"), ","))
            end
        end
    else
        println("usage: diag_sgs_roundoff.jl run|analyse [--dir DIR] [-P N] [-T N] [--jobs SPEC] [EXTRA.h5 …]")
    end
end

main(ARGS)
