# test/test_mesh_families_n3.jl
# -----------------------------
# Paper 1 N3: graded and mixed-resolution Voronoi meshes
# (mesh/mesh_families.py voronoi --dx-fine F [--refine-bbox …] [--grade-width W]).
# The four meshes of test/family_meshes_lib.jl: 60 m cells with the central
# third of the 1.5 km box at 30 m or 15 m (r = 2, 4), graded over 200 m with
# density-weighted Lloyd (vor_grade2/4) or abrupt (vor_step2/4). T1, T2 and T3
# run on them in their own tests (they are in FAMILY_MESHES); here:
#
#   G  the generator: the fine and coarse cells have the requested sizes (√area
#      within 10% of 30/15 m and 60 m; observed 2.00–4.01 ratio), every cell has
#      neighbours, and bad options are refused (--dx-fine on hex, a non-integer
#      ratio without grading, --dx-fine ≥ --dx)
#   S  a planar slope (test/planar_slope_lib.jl: 1% eastward, 2 m³/s at the west,
#      1 h, the plume runs through the refined patch): its centroid within 2° of
#      east, the mean discharge vector within 1.5°, north/south volume within
#      ±0.1 (observed ≤ 0.8°, ≤ 0.6°, ≤ 0.07; uniform jittered Voronoi 1.0°,
#      0.5°, 0.02)
#   F  the planar front (N2 harness) across the patch at 0° and 45°: mean depth
#      error < 2 cm, the front within two coarse cells, its angle within 2.5°,
#      its spread under half a coarse cell (observed ≤ 1.4 cm, ≤ 77 m, ≤ 1.9°,
#      ≤ 28 m: rougher than on a uniform mesh where it meets a 4:1 interface)
#
#   FLOODA5_NO_VIS=1 julia --project=. test/test_mesh_families_n3.jl

ENV["FLOODMODEL_INCLUDE_ONLY"] = "1"
include(joinpath(@__DIR__, "..", "FloodModel.jl"))
ENV["FLOODMODEL_INCLUDE_ONLY"] = ""
include(joinpath(@__DIR__, "..", "analysis", "FloodA5Analysis.jl"))
const FA = FloodA5Analysis
include(joinpath(@__DIR__, "family_meshes_lib.jl"))
include(joinpath(@__DIR__, "planar_front_lib.jl"))
include(joinpath(@__DIR__, "planar_slope_lib.jl"))

using Test, Statistics

const N3 = ("vor_grade2" => 30.0, "vor_grade4" => 15.0, "vor_step2" => 30.0, "vor_step4" => 15.0)

_gen_fails(args...) = !success(pipeline(Cmd([A5Grid.PYTHON_CMD[], FAM_GEN, args..., "--bbox", FAM_BBOX,
                                             "--out", joinpath(FAM_DIR, "bad.parquet")]);
                                         stdout = devnull, stderr = devnull))

@testset "N3 graded and mixed-resolution Voronoi" begin
    @testset "G generator ($name)" for (name, dxf) in N3
        m = family_mesh(name)
        st = _fam_quiet(() -> initialise_flow_model(m, StandardFlow()))
        a = st.cell_area; lon = st.cell_lons; lat = st.cell_lats
        fine = (0.005 .< lon .< 0.0085) .& (0.005 .< lat .< 0.0085)     # well inside the patch
        coarse = (lon .< 0.0025) .| (lon .> 0.011)                       # well outside it
        @test isapprox(sqrt(median(a[fine])), dxf; rtol = 0.1)
        @test isapprox(sqrt(median(a[coarse])), 60.0; rtol = 0.1)
        nb = zeros(Int, length(a))
        for e in 1:st.edges.n_edges; nb[st.edges.cell_i[e]] += 1; nb[st.edges.cell_j[e]] += 1; end
        @test minimum(nb) >= 2
    end
    @testset "G refused options" begin
        @test _gen_fails("hex", "--dx", "60", "--dx-fine", "30")
        @test _gen_fails("voronoi", "--dx", "60", "--dx-fine", "25")                  # 60/25 not an integer
        @test _gen_fails("voronoi", "--dx", "60", "--dx-fine", "60")
        @test !_gen_fails("voronoi", "--dx", "60", "--dx-fine", "25", "--grade-width", "100")
    end
    @testset "S planar slope ($name)" for (name, _) in N3
        p = planar_slope(family_mesh(name))
        @test p.length > 400                       # the plume reaches the patch
        @test abs(p.direction) < 2.0
        @test abs(p.flow_direction) < 1.5
        @test abs(p.asymmetry) < 0.1
        @test abs(p.volume - p.inflow) < 1e-10 * p.inflow
    end
    @testset "F planar front ($name, α=$α)" for (name, _) in N3, α in (0.0, 45.0)
        r = planar_front(family_mesh(name); alpha_deg = α)
        for q in r.samples[[2, 4]]
            @test q.l1 < 0.02
            @test abs(q.front_pos_err) < 2 * 60
            @test abs(q.angle_err) < 2.5
            @test q.front_spread < 0.5 * 60
        end
    end
end
