# test/test_reduction_bates.jl
# ----------------------------
# Paper 1 T11: FloodA5 reduces to Bates et al. (2010) on a square grid.
#
#   a  On orthogonal Cartesian meshes (axis-aligned and rotated 30°) the
#      diamond stencil is the two-point one: its vertex coefficients are 0
#      and c_i = −c_j (exactly when axis-aligned, to ≤ 1e-8 of c_i when rotated).
#      For an arbitrary (pseudo-random) η the diamond derivative equals the
#      two-point (η_j − η_i)/L to 1e-8 relative: the diamond measures the
#      centre distance in the frame about the mesh centre and L is the
#      great-circle distance, which differ by O((domain / R)²) (HYDRAULICS §7.2).
#   b  A stand-alone implementation of Bates et al. (2010) eq. 9
#      (test/bates2010_reference.jl: component friction, θ = 1, the Froude cap
#      and the 1 mm face-depth threshold, nothing else) and FloodA5 with
#
#          --scheme legacy --q-centre-theta 1 --limiter positivity
#
#      (two-point gradient over L cos θ = L, component friction, edge
#      momentum, no η filter; positivity scaling acts only on a cell that
#      would go negative, where eq. 9 says nothing) give the same depths and
#      discharges to round-off over 500 steps of a wet, sloshing 38 × 38
#      problem. So does `--limiter legacy` here, but only because its
#      per-face donor caps do not bind: they do on a fast front (N2,
#      test/test_planar_front.jl), and Bates et al. have no such cap. Δt is
#      fixed and the same in both (FloodA5's `--cfl-mode legacy` differs from
#      Bates et al.'s eq. 12 in its depth: the 99th percentile, not the maximum).
#   c  θ = 0.9 (`--scheme legacy`) against de Almeida et al. (2012, eq. 7):
#      FloodA5's friction term uses the centred discharge |q_c|, the paper
#      the face's own |q|, and after 500 steps the depths differ by ~4e-5 m.
#      With the reference's friction on |q_c| too they agree to round-off, so
#      that is the only difference.
#
#   FLOODA5_NO_VIS=1 julia --project=. test/test_reduction_bates.jl

ENV["FLOODMODEL_INCLUDE_ONLY"] = "1"
include(joinpath(@__DIR__, "..", "FloodModel.jl"))
ENV["FLOODMODEL_INCLUDE_ONLY"] = ""
include(joinpath(@__DIR__, "bates2010_reference.jl"))
include(joinpath(@__DIR__, "face_gradient_lib.jl"))
include(joinpath(@__DIR__, "family_meshes_lib.jl"))

using Test, Statistics, Logging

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

@testset "T11 reduction to Bates et al. (2010)" begin
    @testset "a: diamond = two-point on orthogonal Cartesian ($name)" for name in ("cart", "rotcart")
        mesh = family_mesh(name)
        st = _q(() -> initialise_flow_model(mesh, StandardFlow(); gradient_correction = true,
                                            face_flux_method = :diamond))
        T = st.diamond_table; v = findall(T.valid[1:st.edges.n_edges])
        @test length(v) == st.edges.n_edges
        cv = maximum(e -> max(abs(T.c_va[e]), abs(T.c_vb[e])) / abs(T.c_i[e]), v)
        name == "cart" ? (@test cv == 0) : (@test cv < 1e-7)
        ci_cj = maximum(e -> abs(T.c_i[e] + T.c_j[e]) / abs(T.c_i[e]), v)
        name == "cart" ? (@test ci_cj == 0) : (@test ci_cj < 1e-7)
        h(x, y) = (s = sin(12.9898 * x + 78.233 * y) * 43758.5453; s - floor(s))   # pseudo-random in [0, 1)
        fg = _q(() -> face_gradients(mesh, h, (x, y) -> (0.0, 0.0)))
        ok = isfinite.(fg.g_diamond)
        @test count(ok) == st.edges.n_edges
        @test maximum(abs, fg.g_diamond[ok] .- fg.g_two_point[ok]) < 1e-7 * maximum(abs, fg.g_two_point[ok])
    end
    mesh = family_mesh("cart")
    @testset "b: Bates et al. (2010) eq. 9, θ = 1" begin
        c = _bates_compare(mesh)
        @info "T11b" c
        @test c.hmin > 0.5                       # wet throughout
        @test c.qscale > 0.1                     # real flow
        @test c.dh < 1e-12
        @test c.dq < 1e-12 * c.qscale
        p = _bates_compare(mesh; limiter = :positivity)   # the recommended reduction flags
        @test p.dh < 1e-12
        @test p.dq < 1e-12 * p.qscale
    end
    @testset "c: θ = 0.9 against de Almeida et al. (2012)" begin
        c = _bates_compare(mesh; θ = 0.9)                         # friction on the face's own |q|
        cc = _bates_compare(mesh; θ = 0.9, friction_q = :centred) # friction on |q_c|, as FloodA5
        @info "T11c" c cc
        @test 1e-6 < c.dh < 1e-3
        @test cc.dh < 1e-12
        @test cc.dq < 1e-12 * cc.qscale
    end
end
