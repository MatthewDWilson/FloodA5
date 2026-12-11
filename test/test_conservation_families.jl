# test/test_conservation_families.jl
# ----------------------------------
# Paper 1 T3 (CI part): lake at rest with a dry island and closed-domain mass
# (test/conservation_lib.jl) on every mesh family (test/family_meshes_lib.jl:
# ~40 m cells over 1.5 km at the equator), standard flow, Courant 0.7 (the
# default), every boundary closed.
#
#   M  every scheme (legacy, v0.2, recommended), every family: the stored
#      volume is unchanged to round-off (< 1e-13 relative; observed ≤ 7e-16)
#      in the lake and in 500 steps of sloshing, and no cell goes negative
#   R  --scheme recommended: the lake stays at rest — level < 1e-12 m and face
#      discharge < 1e-9 m²/s after 200 steps (observed ≤ 7e-15 m and
#      ≤ 9e-11 m²/s), the island (4–13 cells above η₀) stays dry
#   L  --scheme legacy on triangles: its Δt (√area, 99th-percentile depth) is
#      above the stability limit at Courant 0.7 (√area is 1.14–1.21 times a
#      triangle's hydraulic diameter), so round-off grows until the lake moves by > 0.1 m
#      (observed 0.7–0.9 m); at Courant 0.3 it holds (< 1e-12 m)
#
# The Paper 1 driver writes the full table (conservation_rows, Table 5).
#
#   FLOODA5_NO_VIS=1 julia --project=. test/test_conservation_families.jl

ENV["FLOODMODEL_INCLUDE_ONLY"] = "1"
include(joinpath(@__DIR__, "..", "FloodModel.jl"))
ENV["FLOODMODEL_INCLUDE_ONLY"] = ""
include(joinpath(@__DIR__, "conservation_lib.jl"))
include(joinpath(@__DIR__, "family_meshes_lib.jl"))

using Test

_quiet(f) = with_logger(f, SimpleLogger(stderr, Logging.Error))

@testset "T3 lake at rest and mass" begin
    for (name, _) in FAMILY_MESHES
        family_available(name) || (@info "T3: $name skipped (library missing)"; continue)
        mesh = family_mesh(name)
        rows = Dict(r.scheme => r for r in conservation_rows([name => mesh]))
        @testset "$name" begin
            for (s, r) in rows
                @test r.lar_mass_rel < 1e-13
                @test r.slosh_mass_rel < 1e-13
                @test r.slosh_min_volume >= 0
            end
            r = rows["recommended"]
            @test r.n_island >= 4
            @test r.lar_max_dlevel < 1e-12
            @test r.lar_max_flux < 1e-9
            @test r.lar_island_depth == 0
            @test r.slosh_max_flux > 1e-3          # the sloshing is real flow
            if startswith(name, "tri_") && name != "tri_delaunay"
                @test rows["legacy"].lar_max_dlevel > 0.1
                l3 = _quiet(() -> lake_at_rest(mesh; scheme = :legacy, courant = 0.3))
                @test l3.max_dlevel < 1e-12
            end
        end
    end
end
