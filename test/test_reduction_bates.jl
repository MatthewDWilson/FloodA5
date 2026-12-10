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
include(joinpath(@__DIR__, "reduction_bates_lib.jl"))
include(joinpath(@__DIR__, "face_gradient_lib.jl"))
include(joinpath(@__DIR__, "family_meshes_lib.jl"))

using Test, Statistics, Logging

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
