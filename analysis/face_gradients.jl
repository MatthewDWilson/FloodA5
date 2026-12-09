# analysis/face_gradients.jl — accuracy of face-normal water-surface gradients
# (Paper 1 test T1). Pure functions of per-face arrays: the gradients come
# from the solver (test/face_gradient_lib.jl gives the two-point, WLSQ-skew
# and diamond values on any mesh), the exact values from the manufactured
# field.

"""
    gradient_errors(g, g_exact; mask = nothing, theta = nothing,
                    theta_bins = [0, 5, 10, 20, 30, 45, 90]) → NamedTuple

Errors `e = g − g_exact` of a face-normal gradient over the faces in `mask`
(all faces by default) where `g` is finite.

Returns `n`, `max_abs`, `rms`, `mean_abs`, `median_abs`, `wrms` (the rms
weighted by `weights`, e.g. the face widths, which is what a face's flux
error scales with; the plain rms without them), and `rel_max` and `rel_rms`
(each divided by the largest `|g_exact|` over those faces, so a field's scale
drops out). With `theta` (the faces' non-orthogonality angles, degrees), also
`by_theta`: a vector of `(lo, hi, n, rms, max_abs)` per bin `[lo, hi)`, the
last bin closed.

On meshes with near-degenerate faces (a jittered Voronoi mesh without
relaxation has faces of a few centimetres) the diamond's error on a curved
field grows as h²/w on those faces: they dominate `max_abs` and `rms` but
carry little flux, so `wrms` and `median_abs` measure convergence.
"""
function gradient_errors(g::AbstractVector, g_exact::AbstractVector;
                         mask = nothing, theta = nothing, weights = nothing,
                         theta_bins = [0.0, 5.0, 10.0, 20.0, 30.0, 45.0, 90.0])
    length(g) == length(g_exact) || throw(DimensionMismatch("g and g_exact differ in length"))
    sel = [isfinite(g[k]) && isfinite(g_exact[k]) && (mask === nothing || mask[k]) for k in eachindex(g)]
    e = g[sel] .- g_exact[sel]
    n = length(e)
    scale = n == 0 ? NaN : maximum(abs, g_exact[sel])
    max_abs = n == 0 ? NaN : maximum(abs, e)
    rms = n == 0 ? NaN : sqrt(sum(abs2, e) / n)
    mean_abs = n == 0 ? NaN : sum(abs, e) / n
    median_abs = if n == 0
        NaN
    else
        a = sort(abs.(e)); isodd(n) ? a[(n + 1) ÷ 2] : 0.5 * (a[n ÷ 2] + a[n ÷ 2 + 1])
    end
    wrms = if weights === nothing || n == 0
        rms
    else
        w = Float64.(weights[sel]); sqrt(sum(w .* abs2.(e)) / sum(w))
    end
    by_theta = NamedTuple{(:lo, :hi, :n, :rms, :max_abs),NTuple{5,Float64}}[]
    if theta !== nothing
        th = theta[sel]
        for b in 1:length(theta_bins)-1
            lo, hi = theta_bins[b], theta_bins[b+1]
            last = b == length(theta_bins) - 1
            k = findall(t -> t >= lo && (last ? t <= hi : t < hi), th)
            push!(by_theta, (lo = Float64(lo), hi = Float64(hi), n = Float64(length(k)),
                             rms = isempty(k) ? NaN : sqrt(sum(abs2, e[k]) / length(k)),
                             max_abs = isempty(k) ? NaN : maximum(abs, e[k])))
        end
    end
    return (n = n, max_abs = max_abs, rms = rms, mean_abs = mean_abs, median_abs = median_abs,
            wrms = wrms, rel_max = max_abs / scale, rel_rms = rms / scale, by_theta = by_theta)
end

"""
    observed_order(h, err) → (order, pairwise)

Observed order of accuracy of an error `err` against a mesh size `h`: the
least-squares slope of log(err) on log(h) over the points with positive,
finite values (`order`), and the slopes between successive sizes, finest
last (`pairwise`). `NaN` and an empty vector with fewer than two points.
"""
function observed_order(h::AbstractVector, err::AbstractVector)
    k = [i for i in eachindex(h, err) if h[i] > 0 && err[i] > 0 && isfinite(h[i]) && isfinite(err[i])]
    length(k) >= 2 || return (order = NaN, pairwise = Float64[])
    x = log.(Float64.(h[k])); y = log.(Float64.(err[k]))
    p = sortperm(x; rev = true); x, y = x[p], y[p]
    xm, ym = sum(x) / length(x), sum(y) / length(y)
    slope = sum((x .- xm) .* (y .- ym)) / sum(abs2, x .- xm)
    return (order = slope, pairwise = [(y[i+1] - y[i]) / (x[i+1] - x[i]) for i in 1:length(x)-1])
end
