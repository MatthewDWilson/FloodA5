# analysis/front.jl — the planar-front test (Paper 1 test N2): the analytic
# solution of Hunter et al. (2005), as used by Bates et al. (2010, Test 1,
# eq. 15), and the error metrics of a modelled front against it. Pure
# functions of per-cell and per-face arrays; the harness that runs the solver
# is test/planar_front_lib.jl.
#
# The solution is for a wave advancing at a constant velocity u over a flat,
# frictional plane, in the direction ê_α = (cos α, sin α):
#
#   h(x′, t) = [7/3 (C − n² u² (x′ − u t))]^{3/7},   x′ = x cos α + y sin α,
#
# zero where the bracket is ≤ 0 (with C = 0, beyond x′ = u t). It neglects
# the local acceleration (u is constant), so it is not an exact solution of
# the local-inertial equations either; Bates et al. (2010) note that a model
# should approach it closely but need not converge to it.

"""
    planar_front_depth(xp, t; n, u = 1.0, C = 0.0) → depth (m)

The analytic depth at distance `xp` (m) along the direction of travel at time
`t` (s), Manning's `n`, velocity `u` (m/s), integration constant `C`.
"""
function planar_front_depth(xp::Real, t::Real; n::Real, u::Real = 1.0, C::Real = 0.0)
    s = 7 / 3 * (C - n^2 * u^2 * (xp - u * t))
    return s > 0 ? s^(3 / 7) : 0.0
end

"""
    planar_front_position(t; n, u = 1.0, C = 0.0, h_front = 0.01) → x′ (m)

Where the analytic depth is `h_front` at time `t`:
x′ = u t + [C − (3/7) h_front^{7/3}] / (n² u²).
"""
planar_front_position(t::Real; n::Real, u::Real = 1.0, C::Real = 0.0, h_front::Real = 0.01) =
    u * t + (C - 3 / 7 * h_front^(7 / 3)) / (n^2 * u^2)

"""
    front_metrics(x, y, h, area, mask, ei, ej; alpha_deg, t, n, u = 1.0, C = 0.0,
                  h_front = 0.01, xp0 = 0.0) → NamedTuple

A modelled planar front against the analytic one. `x`, `y` (m) the cell
centres, `h` the modelled depths, `area` the cell areas, `mask` the cells to
measure (the harness's interior); `ei`, `ej` the two cells of every face.
Distance along the direction of travel is x′ = x cos α + y sin α − `xp0`.

Returns:
- `l1`, `l2` (area-weighted mean |error| and rms, m) and `linf` (m) of the depth
  over `mask`, and `h_max` (the largest analytic depth there, for scale);
- the front, where the depth crosses `h_front` along a face between two
  `mask` cells (linear between the centres): `front_n` (crossings),
  `front_pos` (their mean x′), `front_pos_exact`, `front_pos_err` (m, + ahead),
  `front_spread` (their rms distance from a fitted line, m) and `angle_err`
  (degrees, the fitted line's normal against α, in (−90°, 90°]; NaN with
  fewer than three crossings).
"""
function front_metrics(x::AbstractVector, y::AbstractVector, h::AbstractVector,
                       area::AbstractVector, mask::AbstractVector{Bool},
                       ei::AbstractVector{<:Integer}, ej::AbstractVector{<:Integer};
                       alpha_deg::Real, t::Real, n::Real, u::Real = 1.0, C::Real = 0.0,
                       h_front::Real = 0.01, xp0::Real = 0.0)
    ca, sa = cosd(alpha_deg), sind(alpha_deg)
    xp(k) = x[k] * ca + y[k] * sa - xp0
    s1 = 0.0; s2 = 0.0; sa_ = 0.0; linf = 0.0; hmax = 0.0
    for k in eachindex(h)
        mask[k] || continue
        he = planar_front_depth(xp(k), t; n, u, C)
        e = h[k] - he
        s1 += abs(e) * area[k]; s2 += e^2 * area[k]; sa_ += area[k]
        linf = max(linf, abs(e)); hmax = max(hmax, he)
    end
    px = Float64[]; py = Float64[]
    for f in eachindex(ei)
        a, b = ei[f], ej[f]
        (mask[a] && mask[b]) || continue
        da = h[a] - h_front; db = h[b] - h_front
        (da < 0) == (db < 0) && continue
        s = da / (da - db)
        push!(px, x[a] + s * (x[b] - x[a])); push!(py, y[a] + s * (y[b] - y[a]))
    end
    nf = length(px)
    xe = planar_front_position(t; n, u, C, h_front)
    pos = nf == 0 ? NaN : sum(px .* ca .+ py .* sa) / nf - xp0
    spread = NaN; ang = NaN
    if nf >= 3
        mx = sum(px) / nf; my = sum(py) / nf
        sxx = sum((px .- mx) .^ 2); syy = sum((py .- my) .^ 2); sxy = sum((px .- mx) .* (py .- my))
        # the line's direction is the principal axis; its normal the other one
        φ = 0.5 * atan(2sxy, sxx - syy)                       # direction of the line
        nx, ny = -sin(φ), cos(φ)
        ang = rad2deg(atan(ny, nx)) - alpha_deg
        ang = mod(ang + 90, 180) - 90                         # (−90°, 90°], sign of the normal irrelevant
        ang == -90 && (ang = 90.0)
        spread = sqrt(sum(((px .- mx) .* nx .+ (py .- my) .* ny) .^ 2) / nf)
    end
    return (l1 = s1 / sa_, l2 = sqrt(s2 / sa_), linf = linf, h_max = hmax,
            front_n = nf, front_pos = pos, front_pos_exact = xe, front_pos_err = pos - xe,
            front_spread = spread, angle_err = ang)
end
