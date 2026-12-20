# test/diag_sgs_mom_ladder.jl
# ---------------------------
# wps10 (plan P3 items 1–2): the SGS advection runs of the validation ladder
# and the oblique channel, with extra flags (a prototype, another path option),
# scored by each case's own metrics (its `analyse`, cases/registry/*.jl).
#
#   FLOODA5_NO_VIS=1 julia --project=. test/diag_sgs_mom_ladder.jl TAG CASES [-- extra flags]
#     TAG    names the outputs (test/wp1_runs/$DIAG_DIR/ladder/<case>/<job>_<TAG>.h5;
#            DIAG_DIR default wps11)
#     CASES  comma list of channel_constriction, channel_transition, channel_jump,
#            dam_break_1d, oblique_channel, sgs_strip, sgs_pool
#     extra  added to every run, e.g. --sgs-mom-inflow speedcap --sgs-mom-dt area
#            (the wps10 prototypes `speedcap`, `dtarea`: 0.23.0 options)
#   env DIAG_P  runs in parallel (default 2), DIAG_T threads per run (default 2)
#
# Runs each case's `sgs25_adv` jobs (dam_break_1d: every `*_sgs25_adv`;
# oblique_channel: its `sgs25_a*` jobs, sgs_strip: `a5r18_sgs_q3` and
# `cart20_sgs_q3`, sgs_pool: `c25_sgs_px`, `c25_sgs_bl` (its metrics also read
# the case's own `px5_li` run: `cases/run.jl run sgs_pool --jobs px5_li`), with
# `--sgs-momentum advection` added),
# as the case runner would (its argument list, `--info-steps 50`), in
# subprocesses, then prints the case's metrics for them. The case's inputs must
# exist (`cases/run.jl prep CASE`). Runs are skipped when their output exists
# (delete it, by name, to rerun).

using Printf
include(joinpath(@__DIR__, "..", "cases", "FloodA5Cases.jl"))
const FC = FloodA5Cases
const FA = FC.FA

const LAD_REPO = normpath(joinpath(@__DIR__, ".."))
const LAD_OUT = joinpath(LAD_REPO, "test", "wp1_runs", get(ENV, "DIAG_DIR", "wps11"), "ladder")

function lad_jobs(c)
    c.name == "oblique_channel" && return [j for j in c.jobs if startswith(j.name, "sgs25_a")]
    c.name == "sgs_strip" && return [j for j in c.jobs if j.name in ("a5r18_sgs_q3", "cart20_sgs_q3")]
    c.name == "sgs_pool" && return [j for j in c.jobs if j.name in ("c25_sgs_px", "c25_sgs_bl")]
    return [j for j in c.jobs if endswith(j.name, "sgs25_adv")]
end

function lad_run(cases, tag, extra; P = 2, T = 2)
    todo = Tuple{Any,Any,String,Vector{String}}[]
    for c in cases, j in lad_jobs(c)
        out = joinpath(LAD_OUT, c.name, "$(j.name)_$(tag).h5")
        a = FC._subst(j.args, c)
        c.name in ("oblique_channel", "sgs_strip", "sgs_pool") && !("--sgs-momentum" in extra) &&
            (a = vcat(a, ["--sgs-momentum", "advection"]))   # extra may name another (none, loss)
        a = vcat(a, ["--info-steps", "50"], extra, ["--output", out])
        push!(todo, (c, j, out, a))
    end
    jl = Base.julia_cmd()
    asyncmap(todo; ntasks = P) do (c, j, out, a)
        isfile(out) && return nothing
        mkpath(dirname(out))
        cmd = Cmd(`$jl --project=$LAD_REPO --threads $T $(joinpath(LAD_REPO, "FloodModel.jl")) $a`; dir = LAD_REPO)
        log = replace(out, ".h5" => ".log")
        println("run $(c.name)/$(j.name) [$tag]: julia --project=. --threads $T FloodModel.jl ", join(a, " "))
        ok = success(pipeline(addenv(cmd, "FLOODA5_NO_VIS" => "1"); stdout = log, stderr = log))
        ok || println("  FAILED, see $log")
        return nothing
    end
    for c in cases
        runs = Dict{String,Any}()
        for j in lad_jobs(c)
            out = joinpath(LAD_OUT, c.name, "$(j.name)_$(tag).h5")
            isfile(out) && (runs[j.name] = FA.load_run(out))
        end
        if c.name == "sgs_pool"     # its analysis needs the case's own 5 m reference run
            jr = c.jobs[findfirst(j -> j.name == "px5_li", c.jobs)]
            o = FC.job_output(c, jr)
            isfile(o) ? (runs["px5_li"] = FA.load_run(o)) :
                @warn "sgs_pool: run its reference first: cases/run.jl run sgs_pool --jobs px5_li"
        end
        ctx = (; dir = FC.case_dir(c), runs, jobs = Dict(j.name => j for j in c.jobs), case = c)
        m = try
            c.analyse(ctx)
        catch err
            # sgs_strip's analysis needs its other runs (the A5 strip's width
            # from the standard-flow run): the per-run metrics alone
            c.name == "sgs_strip" || rethrow()
            p = FC._ss_params_file(ctx.dir)
            Dict(name => FC._ss_run_metrics(r, p, Float64(ctx.jobs[name].tags[:Q])) for (name, r) in runs)
        end
        println("\n== $(c.name) [$tag] ", join(extra, " "))
        for job in sort(collect(keys(m)))
            d = m[job]
            println("  ", job, ": ", join(("$k=$(round(v; sigdigits = 4))" for (k, v) in sort(collect(d)) if v isa Real), "  "))
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    args = copy(ARGS)
    k = findfirst(==("--"), args)
    extra = k === nothing ? String[] : String.(args[k+1:end])
    k === nothing || (args = args[1:k-1])
    tag = args[1]
    cases = [FC.case(String(n)) for n in split(args[2], ",")]
    lad_run(cases, tag, extra; P = parse(Int, get(ENV, "DIAG_P", "2")), T = parse(Int, get(ENV, "DIAG_T", "2")))
end
