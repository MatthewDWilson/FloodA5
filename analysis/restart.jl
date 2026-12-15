# analysis/restart.jl — a restarted run's frames joined to its parent's.
#
# A run continued from a checkpoint (`--restart`, USER_GUIDE §4.6a) writes a
# new output with the frames after the checkpoint's time t0 only; its parent's
# output holds those up to t0 (`/run/restart` frame_count0 of them, on the same
# schedule). Together they are the uninterrupted run's series.

export restart_frames, stitch_restart, stitch_restart_applied

"""
    restart_frames(t_parent, t_child, t0; frame_count0 = nothing) → (parent, child)

Which frames make the uninterrupted series of a run restarted at `t0`: the
parent's frames with t ≤ t0 (`parent`, a range) and all the child's
(`child`), whose times must all be after t0 and after the parent's kept
ones. `frame_count0` (the child's `/run/restart`), if given, must be the
number of parent frames kept — a parent output that went on past the
checkpoint is fine, one cut short before it is not.
"""
function restart_frames(tp::AbstractVector{<:Real}, tc::AbstractVector{<:Real}, t0::Real;
                        frame_count0 = nothing)
    issorted(tp) && issorted(tc) || throw(ArgumentError("frame times are not ascending"))
    k = searchsortedlast(tp, t0)
    all(>(t0), tc) || throw(ArgumentError("the restarted run has frames at or before t0 = $t0 s"))
    frame_count0 === nothing || k == frame_count0 ||
        throw(ArgumentError("the parent output has $k frames up to t0 = $t0 s; the restart recorded " *
                            "$frame_count0 (another parent output?)"))
    return (parent = 1:k, child = eachindex(tc))
end

"""
    stitch_restart(parent, child, var) → (t, values)

The series of `var` (a frame variable, e.g. `"water_depth"`) of a run and
its continuation from a checkpoint, joined: the parent output's frames up
to the child's t0 and then the child's (`restart_frames`, checked against
the child's `frame_count0`). `values` is n_cells × n_frames (file order, as
`FO.read_var`). `parent`, `child`: output file paths; `child` must be a
restarted output (`FO.restart_info`).
"""
function stitch_restart(parent::AbstractString, child::AbstractString, var::AbstractString)
    rs = FO.restart_info(child)
    isempty(rs) && throw(ArgumentError("$child is not a restarted run's output (no /run/restart)"))
    tp = FO.frame_times(parent); tc = FO.frame_times(child)
    fr = restart_frames(tp, tc, rs["t0"]; frame_count0 = rs["frame_count0"])
    return (t = vcat(tp[fr.parent], tc),
            values = hcat(FO.read_var(parent, var)[:, fr.parent], FO.read_var(child, var)))
end

"""
    stitch_restart_applied(parent, child) → Dict or nothing

`/inputs/applied` (DATA_FORMATS §2) of a run and its continuation from a
checkpoint, joined as `stitch_restart` joins the frames: the parent's rows
up to t0, then the child's. The child's first row covers the interval from
the parent's last frame up to its own first frame (the parent's steps up to
t0 and its own after), so the joined rows are the uninterrupted run's (a
continuation) and the domain's water changes by what they apply, row by row.
Gives the per-frame series of `FO.read_inputs_applied` (`t`, `t_start`,
`rain_m3`, `other_m3`, `boundary_out_m3`, `clamp_m3`, `domain_m3`,
`exact_input_m3`), `sources_total_m3` (the sources' sum per row: a branch may
have other sources than its parent), `sources_m3` (n_sources × n_frames) when
both files have the same sources, and `attrs`, the parent's totals before its
first row. `nothing` if either file has no `/inputs/applied`.
"""
function stitch_restart_applied(parent::AbstractString, child::AbstractString)
    rs = FO.restart_info(child)
    isempty(rs) && throw(ArgumentError("$child is not a restarted run's output (no /run/restart)"))
    ap = FO.read_inputs_applied(parent); ac = FO.read_inputs_applied(child)
    (ap === nothing || ac === nothing) && return nothing
    fr = restart_frames(ap["t"], ac["t"], rs["t0"]; frame_count0 = rs["frame_count0"])
    out = Dict{String,Any}("attrs" => ap["attrs"])
    for k in FO.APPLIED_SERIES
        out[k] = vcat(ap[k][fr.parent], ac[k])
    end
    tot(a, r) = size(a["sources_m3"], 1) == 0 ? zeros(length(r)) : vec(sum(a["sources_m3"][:, r]; dims = 1))
    out["sources_total_m3"] = vcat(tot(ap, fr.parent), tot(ac, fr.child))
    size(ap["sources_m3"], 1) == size(ac["sources_m3"], 1) &&
        (out["sources_m3"] = hcat(ap["sources_m3"][:, fr.parent], ac["sources_m3"]))
    return out
end
