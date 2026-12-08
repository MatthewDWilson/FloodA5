# test/diag_i2_channel.jl — Paper 1 open issue I2: in the straight-channel
# series every edge is open and the inflow is 100 m from the upstream edge;
# how much of the inflow leaves upstream, and does it change Δη (HYDRAULICS
# §15.12, case mesh_families_channel)?
#
#   FLOODA5_NO_VIS=1 julia --project=. test/diag_i2_channel.jl run [-P N] [-T N] [--variants base,wall,moved] [--res 17,18,19,20] [--families a5,cart] [--angles 0,45] [--only REGEX]
#   FLOODA5_NO_VIS=1 julia --project=. test/diag_i2_channel.jl analyse [--variants …] [RUNDIR MESHDIR]
#
# Variants (make_channel_meshes.jl options), each in its own directory
# $FLOODA5_CASES_DIR/i2_channel_<variant>[_<families>]:
#   base   the series as it is (inflow at s = −0.45 L, all edges open)
#   wall   the valley closed upstream of the inflow (--upstream-wall −0.475:
#          bed +10 m for s < −0.475 L), so no water can reach the upstream edge
#   moved  the inflow at s = −0.35 L (300 m from the upstream edge at 0°;
#          100 m above the measurement reach, which starts at −0.3 L)
# Subset: res 17–20, angles 0° and 45°, offset 0, A5 and Cartesian (or
# --families), SWE and local-inertial. `analyse` writes per variant:
#   channel_metrics.csv   FA.channel_series_metrics (Δη, spill, unsteady, outflow)
#   outflow.csv           per frame: outflow per boundary group (up / down /
#                         lateral: side midpoint s < −L/4, > L/4, between),
#                         estimated with FA.boundary_outflow, and the log's
#                         total; plus the discharge through the sections
#                         s = −0.25 L, −0.1 L, 0 (FA.channel_discharge) —
#                         all as fractions of the inflow Q.
# `analyse RUNDIR MESHDIR` does the outflow table for any existing series
# (e.g. the `channel` case's runs).
include(joinpath(@__DIR__, "..", "cases", "FloodA5Cases.jl"))
const FC = FloodA5Cases
const FA = FC.FA
using Printf

const VARIANTS = Dict("base" => String[], "wall" => ["--upstream-wall", "-0.475"], "moved" => ["--inflow-s", "-0.35"])

opt(args, flag, d) = (i = findfirst(==(flag), args); i === nothing ? d : args[i+1])

function variant_case(v, res, fams, angles = "0,45")
    name = "i2_channel_$v" * (fams == "a5,cart" ? "" : "_" * replace(fams, "," => "-")) *
           (angles == "0,45" ? "" : "_a" * replace(angles, "," => "-"))
    dir = joinpath(FC.case_root(), name)
    prep = [FC.Prep("meshes", :julia,
                    vcat(["{repo}/test/channel_bench/make_channel_meshes.jl", "{case}", "--res", res,
                          "--angles", angles, "--offsets", "0", "--families", fams], VARIANTS[v]);
                    outputs = ["{case}/manifest.csv", "{case}/jobs.txt", "{case}/q20.csv"])]
    jobs = FC.Job[]
    jf = joinpath(dir, "jobs.txt")
    if isfile(jf)
        for l in eachline(jf)
            n, a = split(l, '|'; limit = 2)
            r = parse(Int, match(r"_r(\d+)_", n)[1])
            push!(jobs, FC.Job(n, split(a); threads = 2, res = r, swe = endswith(n, "_swe")))
        end
        sort!(jobs; by = j -> (j.tags[:res], j.tags[:swe], j.name))     # small and fast first
    end
    return FC.Case(name = name, title = "I2 channel ($v)", prep = prep, jobs = jobs)
end

function outflow_table(rundir, meshdir, out)
    man = FA.read_channel_manifest(joinpath(meshdir, "manifest.csv"))
    C = FA.CHANNEL; Q, L = C.Q, C.L
    io = open(out, "w")
    println(io, "job,case,mesh,res,angle,solver,t,up,down,lateral,total_est,log_total,q_sec_m25,q_sec_m10,q_sec_0")
    for row in man, solver in ("li", "swe")
        job = "chan_$(row.case)_$(solver)"
        h5 = joinpath(rundir, job * ".h5"); lg = joinpath(rundir, job * ".log")
        isfile(h5) || continue
        r = FA.load_run(h5)
        sides = FA.boundary_sides(r.mesh; lon0 = C.LON0, lat0 = C.LAT0)
        cs, sn = cosd(row.angle), sind(row.angle)
        grp = (xm, ym, nx, ny) -> (s = xm * cs + ym * sn; s < -L / 4 ? "up" : s > L / 4 ? "down" : "lateral")
        b = 3 * row.cell
        for k in 2:FA.nframes(r)
            q = FA.boundary_outflow(r, k; lon0 = C.LON0, lat0 = C.LAT0, sides, group = grp)
            lt = isfile(lg) ? FA.log_outflow(lg, r.t[k-1], r.t[k]) : NaN
            h, u, v = FA.depth(r, k), FA.field(r, "vel_u", k), FA.field(r, "vel_v", k)
            sec = [FA.channel_discharge(r.mesh, h, u, v; angle = row.angle, offset = row.offset, s0 = f * L, b) / Q
                   for f in (-0.25, -0.1, 0.0)]
            @printf(io, "%s,%s,%s,%d,%g,%s,%.1f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f\n", job, row.case, row.mesh,
                    row.res, row.angle, solver, r.t[k], get(q, "up", 0.0) / Q, get(q, "down", 0.0) / Q,
                    get(q, "lateral", 0.0) / Q, q["total"] / Q, lt, sec...)
        end
    end
    close(io)
    println("wrote $out")
end

function main(args)
    cmd = isempty(args) ? "run" : args[1]
    vs = split(opt(args, "--variants", "base,wall,moved"), ",")
    res = opt(args, "--res", "17,18,19,20"); fams = opt(args, "--families", "a5,cart"); angs = opt(args, "--angles", "0,45")
    if cmd == "run"
        ok = true
        for v in vs                                   # prepare every variant first
            FC.prepare(variant_case(v, res, fams, angs))
        end
        re = opt(args, "--only", nothing)
        sel = re === nothing ? nothing : (j -> occursin(Regex(re), j.name))
        @sync for v in vs                             # the variants side by side, -P runs each
            c = variant_case(v, res, fams, angs)
            @async (ok &= FC.run_jobs(c; select = sel, parallel = parse(Int, opt(args, "-P", "1")),
                                      threads = parse(Int, opt(args, "-T", "2")), dry_run = "--dry-run" in args))
        end
        ok || exit(1)
    elseif cmd == "analyse"
        pos = filter(a -> !startswith(a, "-") && a != "analyse" && !(a in vs) && a != res && a != fams && a != angs, args)
        if length(pos) >= 2
            outflow_table(pos[1], pos[2], joinpath(pos[1], "i2_outflow.csv"))
        else
            for v in vs
                c = variant_case(v, res, fams, angs); d = FC.case_dir(c)
                FA.channel_series_metrics(d, joinpath(d, "runs"); solvers = ("swe", "li"),
                                          csv = joinpath(d, "channel_metrics.csv"), io = stdout)
                outflow_table(joinpath(d, "runs"), d, joinpath(d, "outflow.csv"))
            end
        end
    else
        error("unknown command $cmd")
    end
end
main(ARGS)
