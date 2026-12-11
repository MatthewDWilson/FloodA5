# test/reduction_bates_lib.jl — FloodA5 against the stand-alone Bates et al.
# (2010) reference (bates2010_reference.jl) on a Cartesian mesh, step by step
# (Paper 1 T11; used by test/test_reduction_bates.jl and the paper's driver).
#
# Requires FloodModel.jl and bates2010_reference.jl to be included already.

using Statistics, Logging

_q(f) = with_logger(f, SimpleLogger(stderr, Logging.Error))

"Cell centres in metres about the mean, and each cell's grid column and row."
function _grid_index(st)
    R = A5Grid._EARTH_R; lon0 = mean(st.cell_lons); lat0 = mean(st.cell_lats)
    x = deg2rad.(st.cell_lons .- lon0) .* R .* cosd(lat0); y = deg2rad.(st.cell_lats .- lat0) .* R
    xs = sort(unique(round.(x; digits = 2))); ys = sort(unique(round.(y; digits = 2)))
    ix = [searchsortedfirst(xs, round(v; digits = 2)) for v in x]
    iy = [searchsortedfirst(ys, round(v; digits = 2)) for v in y]
    return x, y, ix, iy, length(xs), length(ys)
end

"""
The problem on FloodA5's Cartesian mesh and on the reference grid: a bed with
a slope and bumps (0.3–1.0 m), a level of 2 m with a 0.3 m mound off centre,
n = 0.03, every wall closed. Returns (state, reference arrays, edge map).
"""
function _bates_setup(mesh, θ; limiter = :legacy)
    st0 = _q(() -> initialise_flow_model(mesh, StandardFlow()))
    x, y, ix, iy, nx, ny = _grid_index(st0)
    z = @. 0.6 + 2e-4 * x - 1e-4 * y + 0.15 * sin(x / 90) * cos(y / 70)
    η0 = @. 2.0 + 0.3 * exp(-((x - 200)^2 + (y + 150)^2) / 150^2)
    mesh.static_vars["elevation"] = z
    st = _q(() -> initialise_flow_model(mesh, StandardFlow();
                                       merge(scheme_options(:legacy, :standard), (q_centre_theta = θ, limiter = limiter))...))
    delete!(mesh.static_vars, "elevation")
    for k in eachindex(st.ghost_cell_bc); st.ghost_cell_bc[k] = Closed; end
    fill!(st.manning_n, 0.03)
    for i in eachindex(st.volume)
        st.water_depth[i] = η0[i] - st.elevation[i]; st.volume[i] = st.water_depth[i] * st.cell_area[i]
    end
    E = st.edges
    A = zeros(nx, ny); zr = zeros(nx, ny); h = zeros(nx, ny)
    Lx = fill(NaN, nx + 1, ny); Wx = zeros(nx + 1, ny); Ly = fill(NaN, nx, ny + 1); Wy = zeros(nx, ny + 1)
    for c in eachindex(ix)
        A[ix[c], iy[c]] = st.cell_area[c]; zr[ix[c], iy[c]] = st.elevation[c]; h[ix[c], iy[c]] = st.water_depth[c]
    end
    emap = Tuple{Symbol,Int,Int,Float64}[]          # (:x | :y, i, j, sign: q_ref = sign · flux)
    for e in 1:E.n_edges
        a, b = E.cell_i[e], E.cell_j[e]
        if iy[a] == iy[b] && abs(ix[a] - ix[b]) == 1
            i = max(ix[a], ix[b]); j = iy[a]
            Lx[i, j] = E.L[e] * E.cos_theta[e]; Wx[i, j] = E.width[e]
            push!(emap, (:x, i, j, ix[a] < ix[b] ? -1.0 : 1.0))   # flux > 0 is cell_j → cell_i
        elseif ix[a] == ix[b] && abs(iy[a] - iy[b]) == 1
            i = ix[a]; j = max(iy[a], iy[b])
            Ly[i, j] = E.L[e] * E.cos_theta[e]; Wy[i, j] = E.width[e]
            push!(emap, (:y, i, j, iy[a] < iy[b] ? -1.0 : 1.0))
        else
            error("edge $e is not between grid neighbours")
        end
    end
    geom = (A = A, Lx = Lx, Wx = Wx, Ly = Ly, Wy = Wy)
    return st, (h = h, z = zr, qx = zeros(nx + 1, ny), qy = zeros(nx, ny + 1), geom = geom), emap, ix, iy
end

"Run both for `steps` steps of `dt`; the largest differences in depth (m) and discharge (m²/s), and the scales."
function _bates_compare(mesh; θ = 1.0, steps = 500, dt = 2.0, friction_q = :own, limiter = :legacy)
    st, r, emap, ix, iy = _bates_setup(mesh, θ; limiter)
    dh = 0.0; dq = 0.0; qscale = 0.0
    for _ in 1:steps
        _q(() -> step_standard!(st, dt))
        bates2010_step!(r.h, r.qx, r.qy, r.z, 0.03, dt, r.geom; θ, friction_q)
        for c in eachindex(ix)
            dh = max(dh, abs(st.volume[c] / st.cell_area[c] - r.h[ix[c], iy[c]]))
        end
        for (e, (k, i, j, s)) in enumerate(emap)
            qr = k === :x ? r.qx[i, j] : r.qy[i, j]
            dq = max(dq, abs(s * st.edges.flux[e] - qr)); qscale = max(qscale, abs(qr))
        end
    end
    return (dh = dh, dq = dq, qscale = qscale, hmin = minimum(r.h))
end
