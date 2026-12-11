# test/family_meshes_lib.jl — small meshes of every family for the Paper 1
# Phase 2 CI tests (T1 face gradients, T2 frozen isotropy): ~40 m cells over
# the 1.5 km square at (0°, 0°), where the solver's local frames agree to
# O((domain/R)²). The 12 families of the mesh-family cases plus tri-right and
# tri-equi, and the four graded and mixed-resolution Voronoi meshes of N3. A
# family whose Python library (pya5, h3, dggal) is not installed is reported
# by `family_available` and should be skipped.
#
# Requires FloodModel.jl to be included already (FLOODMODEL_INCLUDE_ONLY).

using Logging

const FAM_AOI  = joinpath(@__DIR__, "square", "square_domain.geojson")
const FAM_BBOX = "0.0,0.0,0.0135,0.0135"
const FAM_GEN  = joinpath(@__DIR__, "..", "mesh", "mesh_families.py")
const FAM_DGGS = joinpath(@__DIR__, "..", "mesh", "dggs_families.py")
const FAM_DIR  = mktempdir()
_fam_quiet(f) = with_logger(f, SimpleLogger(stderr, Logging.Error))

A5Grid._find_python()
_fam_py(code) = success(pipeline(Cmd([A5Grid.PYTHON_CMD[], "-c", code]); stdout = devnull, stderr = devnull))
const FAM_HAVE = Dict(
    "a5"    => _fam_py("import a5"),
    "h3"    => _fam_py("import h3"),
    "dggal" => _fam_py("import sys; sys.path.insert(0, r'$(dirname(FAM_DGGS))'); import dggs_families as d; d._dggal()"),
)

function _fam_python(name, args...)
    out = joinpath(FAM_DIR, "$name.parquet")
    isfile(out) || run(pipeline(Cmd([A5Grid.PYTHON_CMD[], FAM_GEN, args..., "--bbox", FAM_BBOX, "--out", out]);
                                stdout = devnull))
    return _fam_quiet(() -> load_mesh_geoparquet(out))
end

const _N3_ARGS = ["voronoi", "--dx", "60", "--refine-bbox", "0.0045,0.0045,0.009,0.009", "--jitter", "0.3"]

# name => (builder, library needed or nothing, orthogonal)
const FAMILY_MESHES = [
    "cart"         => (() -> _fam_quiet(() -> generate_cartesian_mesh(FAM_AOI, 40.0)), nothing, true),
    "rotcart"      => (() -> _fam_python("rotcart", "rotcart", "--dx", "40", "--angle", "30"), nothing, true),
    "hex"          => (() -> _fam_python("hex", "hex", "--dx", "40"), nothing, true),
    "voronoi"      => (() -> _fam_python("voronoi", "voronoi", "--dx", "40", "--jitter", "0.3", "--lloyd", "5"), nothing, true),
    "voronoi_jit"  => (() -> _fam_python("voronoi_jit", "voronoi", "--dx", "40", "--jitter", "0.45", "--centre", "centroid"), nothing, false),
    "a5"           => (() -> _fam_quiet(() -> mesh_for_aoi(FAM_AOI, 17)), "a5", false),
    "h3"           => (() -> _fam_quiet(() -> dggs_generate("h3", FAM_AOI; target_dx = 40)), "h3", false),
    "igeo7"        => (() -> _fam_quiet(() -> dggs_generate("igeo7", FAM_AOI; target_dx = 40)), "dggal", false),
    "isea3h"       => (() -> _fam_quiet(() -> dggs_generate("isea3h", FAM_AOI; target_dx = 40)), "dggal", false),
    "healpix"      => (() -> _fam_quiet(() -> dggs_generate("healpix", FAM_AOI; target_dx = 40)), "dggal", false),
    "rhealpix"     => (() -> _fam_quiet(() -> dggs_generate("rhealpix", FAM_AOI; target_dx = 40)), "dggal", true),
    "tri_delaunay" => (() -> _fam_python("tri_delaunay", "tri-delaunay", "--dx", "40", "--jitter", "0.3", "--lloyd", "5"), nothing, false),
    "tri_right"    => (() -> _fam_python("tri_right", "tri-right", "--dx", "40"), nothing, false),
    "tri_equi"     => (() -> _fam_python("tri_equi", "tri-equi", "--dx", "40"), nothing, true),
    # N3: Voronoi with a fine central third (the box's middle 500 m), 60 m outside;
    # graded over 200 m (density-weighted Lloyd) or abrupt (two lattices)
    "vor_grade2"   => (() -> _fam_python("vor_grade2", _N3_ARGS..., "--dx-fine", "30", "--grade-width", "200", "--lloyd", "8"), nothing, true),
    "vor_grade4"   => (() -> _fam_python("vor_grade4", _N3_ARGS..., "--dx-fine", "15", "--grade-width", "200", "--lloyd", "8"), nothing, true),
    "vor_step2"    => (() -> _fam_python("vor_step2", _N3_ARGS..., "--dx-fine", "30", "--lloyd", "5"), nothing, true),
    "vor_step4"    => (() -> _fam_python("vor_step4", _N3_ARGS..., "--dx-fine", "15", "--lloyd", "5"), nothing, true),
]

"Whether a family's library is installed (`@info` and false when not)."
function family_available(name)
    lib = Dict(FAMILY_MESHES)[name][2]
    ok = lib === nothing || FAM_HAVE[lib]
    ok || @info "$name skipped ($lib not installed)"
    return ok
end

const _FAM_CACHE = Dict{String,Any}()
"The family's mesh, built once per session."
family_mesh(name) = get!(() -> Dict(FAMILY_MESHES)[name][1](), _FAM_CACHE, name)
family_orthogonal(name) = Dict(FAMILY_MESHES)[name][3]
