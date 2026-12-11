# test/test_face_gradient_families.jl
# ------------------------------------
# Paper 1 T1 (CI part): face-normal water-surface gradients on every mesh
# family against a linear field. Meshes of ~40 m cells over the 1.5 km square
# at (0°, 0°) — at the equator the solver's per-edge and per-mesh local frames
# agree to O((domain/R)²) ≈ 1e-8, so "exact" can be checked tightly.
#
#   D  diamond (the recommended scheme): exact to round-off on interior faces
#      (relative error < 1e-8; observed 4e-14 – 1e-10), no fallback vertices
#   W  WLSQ-skew (legacy with gradient correction): exact to the frames'
#      consistency (< 1e-6; observed 3e-9 – 1e-8)
#   P  two-point c_f(η_j − η_i)/L: exact on orthogonal meshes (< 1e-6); on the
#      others its error is −∇η·V̂ with |V̂| = sin θ_f, so |e| ≤ |∇η| sin θ_f
#      on every face, and it is not exact (> 1e-3)
#
# The convergence runs on quadratic fields (observed order, 3–4 resolutions
# per family) are Paper 1 drivers, not CI. Families whose library (pya5, h3,
# dggal) is not installed are skipped with a message.
#
#   FLOODA5_NO_VIS=1 julia --project=. test/test_face_gradient_families.jl

ENV["FLOODMODEL_INCLUDE_ONLY"] = "1"
include(joinpath(@__DIR__, "..", "FloodModel.jl"))
ENV["FLOODMODEL_INCLUDE_ONLY"] = ""
include(joinpath(@__DIR__, "..", "analysis", "FloodA5Analysis.jl"))
const FA = FloodA5Analysis
include(joinpath(@__DIR__, "face_gradient_lib.jl"))
include(joinpath(@__DIR__, "family_meshes_lib.jl"))

using Test, Logging

const F, GF = linear_field()
const GMAG = hypot(GF(0.0, 0.0)...)

@testset "T1 face gradients, linear field" begin
    for (name, _) in FAMILY_MESHES
        family_available(name) || continue
        orthogonal = family_orthogonal(name)
        @testset "$name" begin
            r = _fam_quiet(() -> face_gradients(family_mesh(name), F, GF))
            m = r.interior .& isfinite.(r.g_exact)
            @test count(m) > 100
            d = FA.gradient_errors(r.g_diamond, r.g_exact; mask = m)
            w = FA.gradient_errors(r.g_wlsq, r.g_exact; mask = m)
            p = FA.gradient_errors(r.g_two_point, r.g_exact; mask = m)
            # D: every interior face has a diamond record, none from a fallback vertex
            @test d.n == count(m)
            @test count(r.fallback .& m) == 0
            @test d.rel_max < 1e-8
            # W
            @test w.rel_max < 1e-6
            # P
            if orthogonal
                @test p.rel_max < 1e-6
            else
                @test p.rel_max > 1e-3
            end
            e = abs.(r.g_two_point[m] .- r.g_exact[m])
            @test all(e .<= GMAG .* sind.(r.theta[m]) .+ 1e-6 * GMAG)
            @info "T1 $name" faces = count(m) θmax = maximum(r.theta[m]) diamond = d.rel_max wlsq = w.rel_max two_point = p.rel_max
        end
    end
end
