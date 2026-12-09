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

using Test, Logging

const AOI  = joinpath(@__DIR__, "square", "square_domain.geojson")   # 1.5 km square at (0, 0)
const BBOX = "0.0,0.0,0.0135,0.0135"
const GEN  = joinpath(@__DIR__, "..", "mesh", "mesh_families.py")
const DIR  = mktempdir()
_quiet(f) = with_logger(f, SimpleLogger(stderr, Logging.Error))

A5Grid._find_python()
_py(code) = success(pipeline(Cmd([A5Grid.PYTHON_CMD[], "-c", code]); stdout = devnull, stderr = devnull))
const DGGS_GEN = joinpath(@__DIR__, "..", "mesh", "dggs_families.py")
const HAVE = Dict(
    "a5"    => _py("import a5"),
    "h3"    => _py("import h3"),
    "dggal" => _py("import sys; sys.path.insert(0, r'$(dirname(DGGS_GEN))'); import dggs_families as d; d._dggal()"),
)

function _pyfamily(name, args...)
    out = joinpath(DIR, "$name.parquet")
    run(pipeline(Cmd([A5Grid.PYTHON_CMD[], GEN, args..., "--bbox", BBOX, "--out", out]); stdout = devnull))
    return _quiet(() -> load_mesh_geoparquet(out))
end

# name, builder, library needed, orthogonal
const FAMILIES = [
    ("cart",         () -> _quiet(() -> generate_cartesian_mesh(AOI, 40.0)),                        nothing, true),
    ("rotcart",      () -> _pyfamily("rotcart", "rotcart", "--dx", "40", "--angle", "30"),           nothing, true),
    ("hex",          () -> _pyfamily("hex", "hex", "--dx", "40"),                                     nothing, true),
    ("voronoi",      () -> _pyfamily("voronoi", "voronoi", "--dx", "40", "--jitter", "0.3", "--lloyd", "5"), nothing, true),
    ("voronoi_jit",  () -> _pyfamily("voronoi_jit", "voronoi", "--dx", "40", "--jitter", "0.45", "--centre", "centroid"), nothing, false),
    ("a5",           () -> _quiet(() -> mesh_for_aoi(AOI, 17)),                                      "a5",    false),
    ("h3",           () -> _quiet(() -> dggs_generate("h3", AOI; target_dx = 40)),                   "h3",    false),
    ("igeo7",        () -> _quiet(() -> dggs_generate("igeo7", AOI; target_dx = 40)),                "dggal", false),
    ("isea3h",       () -> _quiet(() -> dggs_generate("isea3h", AOI; target_dx = 40)),               "dggal", false),
    ("healpix",      () -> _quiet(() -> dggs_generate("healpix", AOI; target_dx = 40)),              "dggal", false),
    ("rhealpix",     () -> _quiet(() -> dggs_generate("rhealpix", AOI; target_dx = 40)),             "dggal", true),
    ("tri_delaunay", () -> _pyfamily("tri_delaunay", "tri-delaunay", "--dx", "40", "--jitter", "0.3", "--lloyd", "5"), nothing, false),
    ("tri_right",    () -> _pyfamily("tri_right", "tri-right", "--dx", "40"),                         nothing, false),
    ("tri_equi",     () -> _pyfamily("tri_equi", "tri-equi", "--dx", "40"),                           nothing, true),
]

const F, GF = linear_field()
const GMAG = hypot(GF(0.0, 0.0)...)

@testset "T1 face gradients, linear field" begin
    for (name, build, lib, orthogonal) in FAMILIES
        if lib !== nothing && !HAVE[lib]
            @info "T1: $name skipped ($lib not installed)"
            continue
        end
        @testset "$name" begin
            r = _quiet(() -> face_gradients(build(), F, GF))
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
