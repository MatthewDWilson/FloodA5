# test/test_frozen_isotropy_families.jl
# --------------------------------------
# Paper 1 T2 (CI part): the frozen-coefficient friction-limit isotropy test
# (test/frozen_isotropy_lib.jl) on every mesh family (test/family_meshes_lib.jl:
# ~40 m cells over 1.5 km at the equator), bearings 0°–75° every 15°.
#
#   R  --scheme recommended (diamond face gradient, vector friction, θ = 1):
#      isotropic on every family — steady flow along −∇η (mean deflection
#      < 0.01°, per-cell rms < 0.05°; observed ≤ 0.001° and ≤ 0.009°) and the
#      same conductance at every bearing (ratio < 1.001; observed 1.0000)
#   L  --scheme legacy (two-point gradient, component friction, θ = 0.9):
#      biased on every family (mean deflection > 2°; observed 5.2° on hexagons
#      to 25° on equilateral triangles) — the contrast the test exists to show
#
# The Paper 1 driver runs the full matrix (gradient × friction × momentum,
# bearings 0°–85° every 5°, the N3 meshes too).
#
#   FLOODA5_NO_VIS=1 julia --project=. test/test_frozen_isotropy_families.jl

ENV["FLOODMODEL_INCLUDE_ONLY"] = "1"
include(joinpath(@__DIR__, "..", "FloodModel.jl"))
ENV["FLOODMODEL_INCLUDE_ONLY"] = ""
include(joinpath(@__DIR__, "frozen_isotropy_lib.jl"))
include(joinpath(@__DIR__, "family_meshes_lib.jl"))

using Test

const ANGLES = 0:15:75

@testset "T2 frozen isotropy" begin
    for (name, _) in FAMILY_MESHES
        family_available(name) || continue
        @testset "$name" begin
            mesh = family_mesh(name)
            r = _fam_quiet(() -> frozen_isotropy(mesh; angles_deg = ANGLES, scheme_options(:recommended, :standard)...))
            l = _fam_quiet(() -> frozen_isotropy(mesh; angles_deg = ANGLES, scheme_options(:legacy, :standard)...))
            @test r.n_interior > 200
            @test r.max_abs_mean_defl < 0.01
            @test maximum(r.rms_defl) < 0.05
            @test r.cond_ratio < 1.001
            @test l.max_abs_mean_defl > 2.0
            @info "T2 $name" interior = r.n_interior recommended = (r.max_abs_mean_defl, r.cond_ratio) legacy = (l.max_abs_mean_defl, l.cond_ratio)
        end
    end
end
