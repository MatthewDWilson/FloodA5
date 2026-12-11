# analysis/restart.jl — a restarted run's frames joined to its parent's.
#
# A run continued from a checkpoint (`--restart`, USER_GUIDE §4.6a) writes a
# new output with the frames after the checkpoint's time t0 only; its parent's
# output holds those up to t0 (`/run/restart` frame_count0 of them, on the same
# schedule). Together they are the uninterrupted run's series.

export restart_frames, stitch_restart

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
