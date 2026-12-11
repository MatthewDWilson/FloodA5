# test/test_prepared_file.jl
# --------------------------
# Fast start-up stage C (2026-12): the prepared-mesh file (X.parquet →
# X.prep.h5; io/FloodA5Prep.jl, mesh/prepare/prepared_file.jl), through the
# command line.
#
#   T2  a run without the file (--no-prep), the run that builds it (cold) and
#       the run that reads it (warm) give the same frames and statistics bit
#       for bit — standard flow (spatial cell order), SWE (the file's order:
#       a second group in the same file) and SGS (a mesh generated with its
#       tables and its prepared file, --mesh-only); --rerun reproduces a warm
#       run (and prepares afresh); mesh generation to a .parquet file and
#       --meshload … --mesh-only write the file; the run record (prep_*).
#   T3  invalidation: a changed mesh file, another builder digest, another
#       checksum, a truncated file, an unwritable location (a missing folder;
#       a read-only folder off Windows), a file held open while it is
#       rewritten, two runs rebuilding it at once (two processes); the
#       builder digest follows code edits (a synthetic code base); --rerun
#       drops the prep flags.
#
#   FLOODA5_NO_VIS=1 julia --project=. test/test_prepared_file.jl

ENV["FLOODA5_NO_VIS"] = "1"
include(joinpath(@__DIR__, "..", "FloodModel.jl"))
using Test, HDF5, Logging, ArchGDAL

const DIR = mktempdir()
const R = A5Grid._EARTH_R
const AOI = joinpath(DIR, "aoi.geojson")
write(AOI, """{"type":"FeatureCollection","features":[{"type":"Feature","properties":{},
  "geometry":{"type":"Polygon","coordinates":[[[0.0,0.0],[0.0027,0.0],[0.0027,0.0027],[0.0,0.0027],[0.0,0.0]]]}}]}""")
const HYD = joinpath(DIR, "hydro.csv")
write(HYD, "t_s,Q\n0,0\n300,2\n600,1\n")

# a DEM sloping to the east with a ridge (EPSG:4326, 2 m pixels)
const DEM = let path = joinpath(DIR, "dem.tif"), px = rad2deg(2.0 / R), nx = 170, ny = 170
    lon0 = -0.0002; lat1 = 0.0029
    f(lon, lat) = 5.0 - 2e-3 * lon * R * π / 180 + 0.3 * sin(lat * 2e3) +
                  (abs(lon * R * π / 180 - 150.0) < 6.0 && abs(lat * R * π / 180 - 150.0) > 40.0 ? 0.8 : 0.0)
    z = Float64[f(lon0 + (i - 0.5) * px, lat1 - (j - 0.5) * px) for i in 1:nx, j in 1:ny]
    ArchGDAL.create(path; driver = ArchGDAL.getdriver("GTiff"), width = nx, height = ny,
                    nbands = 1, dtype = Float64) do ds
        ArchGDAL.setgeotransform!(ds, [lon0, px, 0.0, lat1, 0.0, -px])
        ArchGDAL.setproj!(ds, ArchGDAL.toWKT(ArchGDAL.importEPSG(4326)))
        ArchGDAL.write!(ds, z, 1)
    end
    path
end

_run(args) = with_logger(NullLogger()) do
    redirect_stdout(devnull) do
        main(copy(args))
    end
end
_same_results(a, b) = FO.frame_times(a) == FO.frame_times(b) &&
    FO.frame_vars(a) == FO.frame_vars(b) &&
    all(v -> isequal(FO.read_var(a, v), FO.read_var(b, v)), FO.frame_vars(a)) &&
    isequal(FO.read_statistics(a)[1], FO.read_statistics(b)[1]) &&
    FO.run_info(a)["summary"]["n_steps"] == FO.run_info(b)["summary"]["n_steps"]
_prep(h5) = (ri = FO.run_info(h5); (status = ri["prep_status"], reason = ri["prep_reason"],
                                    path = ri["prep_path"], variant = ri["prep_variant"],
                                    sha = ri["prep_mesh_sha256"], digest = ri["prep_builder_digest"],
                                    layout = ri["prep_layout"]))
_out(name) = joinpath(DIR, name * ".h5")
_runargs(mesh, out; extra = String[]) =
    ["--meshload", mesh, "--rainfall", "40", "--inflow-point", "0.00135,0.0004,$HYD",
     "--sim-duration", "600", "--output", out, "--output-interval", "120", extra...]

const M = joinpath(DIR, "m.parquet")
const P = PREP.prep_path(M)
_run(["--meshgen-cartesian", AOI, "--dx", "25", "--dem", DEM, "--meshout", M, "--mesh-only", "--no-prep"])

@testset "T2 — no file, cold, warm: the same run" begin
    @test isfile(M) && !isfile(P)                         # --no-prep: no file at generation
    _run(_runargs(M, _out("a"); extra = ["--no-prep"]))
    @test !isfile(P) && _prep(_out("a")).status == "off"
    _run(_runargs(M, _out("b")))                          # cold: builds and writes it
    pb = _prep(_out("b"))
    @test isfile(P) && pb.status == "built" && pb.reason == "no prepared file" && pb.variant == "spatial"
    @test pb.path == abspath(P) && pb.sha == FO.sha256_file(M) && pb.layout == PREP.PREP_LAYOUT
    @test pb.digest == prep_builder_digest()
    @test FO.run_info(_out("b"))["mesh_source"]["sha256"] == pb.sha    # shared with /mesh/source
    _run(_runargs(M, _out("c")))                          # warm: reads it
    @test _prep(_out("c")).status == "hit"
    @test _same_results(_out("a"), _out("b")) && _same_results(_out("a"), _out("c"))
    info = PREP.file_info(P)
    @test info["variants"] == ["spatial"] && info["format"] == PREP.FORMAT_NAME &&
          info["mesh_sha256"] == pb.sha && info["builder_digest"] == pb.digest
    # SWE keeps the file's cell order: a second group in the same file
    _run(_runargs(M, _out("swe_a"); extra = ["--flow-model", "swe", "--no-prep"]))
    _run(_runargs(M, _out("swe_b"); extra = ["--flow-model", "swe"]))
    _run(_runargs(M, _out("swe_c"); extra = ["--flow-model", "swe"]))
    @test _prep(_out("swe_b")).status == "built" && _prep(_out("swe_b")).variant == "file"
    @test _prep(_out("swe_b")).reason == "no file cell order in the file"
    @test _prep(_out("swe_c")).status == "hit"
    @test PREP.file_info(P)["variants"] == ["spatial", "file"]
    @test _same_results(_out("swe_a"), _out("swe_b")) && _same_results(_out("swe_a"), _out("swe_c"))
    _run(_runargs(M, _out("c2")))                         # the spatial group was carried over
    @test _prep(_out("c2")).status == "hit" && _same_results(_out("a"), _out("c2"))
    # --rerun of a warm run: the same frames; the extracted mesh is prepared afresh
    _run(["--rerun", _out("c"), "--output", _out("c_rerun")])
    @test _same_results(_out("c"), _out("c_rerun"))
    @test _prep(_out("c_rerun")).status == "built" && _prep(_out("c_rerun")).sha == pb.sha
    # --prep-file elsewhere; --prep-rebuild
    alt = joinpath(DIR, "elsewhere.prep.h5")
    _run(_runargs(M, _out("alt"); extra = ["--prep-file", alt]))
    @test isfile(alt) && _prep(_out("alt")).status == "built" && _prep(_out("alt")).path == abspath(alt)
    _run(_runargs(M, _out("reb"); extra = ["--prep-rebuild"]))
    @test _prep(_out("reb")).status == "built" && _prep(_out("reb")).reason == "--prep-rebuild"
    @test _same_results(_out("a"), _out("alt")) && _same_results(_out("a"), _out("reb"))
end

@testset "T2 — mesh generation and --mesh-only write the file" begin
    m2 = joinpath(DIR, "m2.parquet"); p2 = PREP.prep_path(m2)
    _run(["--meshgen-cartesian", AOI, "--dx", "25", "--dem", DEM, "--meshout", m2, "--mesh-only"])
    @test isfile(p2) && PREP.file_info(p2)["variants"] == ["spatial"]
    _run(["--meshload", m2, "--mesh-only", "--cell-order", "file"])          # refresh: adds an order
    @test PREP.file_info(p2)["variants"] == ["spatial", "file"]
    _run(_runargs(m2, _out("m2")))
    @test _prep(_out("m2")).status == "hit" && _same_results(_out("a"), _out("m2"))
    # a mesh generated in the run and saved: prepared from memory, written, then read
    m3 = joinpath(DIR, "m3.parquet")
    _run(["--meshgen-cartesian", AOI, "--dx", "25", "--dem", DEM, "--meshout", m3,
          "--rainfall", "40", "--inflow-point", "0.00135,0.0004,$HYD", "--sim-duration", "600",
          "--output", _out("m3_gen"), "--output-interval", "120"])
    @test _prep(_out("m3_gen")).status == "built"
    _run(_runargs(m3, _out("m3_load")))
    @test _prep(_out("m3_load")).status == "hit"
    @test _same_results(_out("a"), _out("m3_gen")) && _same_results(_out("a"), _out("m3_load"))
    # a generated mesh not saved as GeoParquet: in memory only
    _run(["--meshgen-cartesian", AOI, "--dx", "25", "--dem", DEM,
          "--rainfall", "40", "--inflow-point", "0.00135,0.0004,$HYD", "--sim-duration", "600",
          "--output", _out("unsaved"), "--output-interval", "120"])
    @test _prep(_out("unsaved")).status == "memory" && _prep(_out("unsaved")).path == ""
    @test _same_results(_out("a"), _out("unsaved"))
end

@testset "T2 — SGS: a mesh generated with its tables and its prepared file" begin
    ms = joinpath(DIR, "ms.parquet"); ps = PREP.prep_path(ms)
    _run(["--meshgen-cartesian", AOI, "--dx", "25", "--dem", DEM, "--flow-model", "sgs",
          "--sgs-bins", "20", "--sgs-samples", "64", "--meshout", ms, "--mesh-only"])
    @test isfile(ps)
    _run(_runargs(ms, _out("sgs_a"); extra = ["--flow-model", "sgs", "--no-prep"]))
    _run(_runargs(ms, _out("sgs_b"); extra = ["--flow-model", "sgs"]))
    @test _prep(_out("sgs_b")).status == "hit"
    @test _same_results(_out("sgs_a"), _out("sgs_b"))
end

_set_attr(p, k, v) = h5open(f -> (delete_attribute(f, k); write_attribute(f, k, v)), p, "r+")

# a copy of M with its own prepared file, for the invalidation tests
function _fresh(name)
    m = joinpath(DIR, "$name.parquet"); cp(M, m; force = true)
    isfile(PREP.prep_path(m)) && rm(PREP.prep_path(m))
    _run(_runargs(m, _out("$(name)_0")))
    @test _prep(_out("$(name)_0")).status == "built"
    return m, PREP.prep_path(m)
end

@testset "T3 — invalidation" begin
    # the mesh file changed (one elevation): rebuilt, and the new results are the new mesh's
    m, p = _fresh("changed")
    mm = load_mesh_geoparquet(m)
    mm.static_vars["elevation"][7] += 0.25
    save_mesh_geoparquet(mm, m)
    _run(_runargs(m, _out("changed_1")))
    @test _prep(_out("changed_1")).status == "built" && _prep(_out("changed_1")).reason == "the mesh file has changed"
    _run(_runargs(m, _out("changed_2"); extra = ["--no-prep"]))
    @test _same_results(_out("changed_1"), _out("changed_2")) && !_same_results(_out("a"), _out("changed_1"))

    # another builder digest (the code changed), another checksum: rebuilt
    m, p = _fresh("tampered")
    _set_attr(p, "builder_digest", "0" ^ 64)
    _run(_runargs(m, _out("tampered_1")))
    @test _prep(_out("tampered_1")).status == "built"
    @test _prep(_out("tampered_1")).reason == "the code that prepares meshes has changed"
    _set_attr(p, "mesh_sha256", "f" ^ 64)
    _run(_runargs(m, _out("tampered_2")))
    @test _prep(_out("tampered_2")).status == "built" && _prep(_out("tampered_2")).reason == "the mesh file has changed"
    _set_attr(p, "layout", PREP.PREP_LAYOUT + 1)
    _run(_runargs(m, _out("tampered_3")))
    @test _prep(_out("tampered_3")).status == "built" && startswith(_prep(_out("tampered_3")).reason, "layout")
    @test PREP.check(p, PREP.PrepKey(FO.sha256_file(m), 0, m, prep_builder_digest()), "spatial")[1]
    @test all(k -> _same_results(_out("a"), _out("tampered_$k")), 1:3)

    # a truncated file: unreadable, rebuilt
    m, p = _fresh("truncated")
    b = read(p); write(p, b[1:div(length(b), 2)])
    _run(_runargs(m, _out("truncated_1")))
    @test _prep(_out("truncated_1")).status == "built"
    @test startswith(_prep(_out("truncated_1")).reason, "unreadable")
    _run(_runargs(m, _out("truncated_2")))
    @test _prep(_out("truncated_2")).status == "hit"
    @test _same_results(_out("a"), _out("truncated_1")) && _same_results(_out("a"), _out("truncated_2"))
    # not a prepared file at all
    write(p, "not HDF5")
    _run(_runargs(m, _out("truncated_3")))
    @test _prep(_out("truncated_3")).status == "built" && _same_results(_out("a"), _out("truncated_3"))

    # cannot write: a missing folder (and a read-only one where permissions say so)
    _run(_runargs(M, _out("nowrite_1"); extra = ["--prep-file", joinpath(DIR, "missing", "x.prep.h5")]))
    @test _prep(_out("nowrite_1")).status == "memory"
    @test startswith(_prep(_out("nowrite_1")).reason, "cannot write")
    @test _same_results(_out("a"), _out("nowrite_1"))
    @test isempty(filter(f -> occursin(".tmp-", f), readdir(DIR)))     # no temporary file left
    if !Sys.iswindows()
        ro = mkpath(joinpath(DIR, "readonly"))
        chmod(ro, 0o555)
        if !isfile(joinpath(ro, "probe")) && (try touch(joinpath(ro, "probe")); false catch; true end)
            _run(_runargs(M, _out("nowrite_2"); extra = ["--prep-file", joinpath(ro, "x.prep.h5")]))
            @test _prep(_out("nowrite_2")).status == "memory" && _same_results(_out("a"), _out("nowrite_2"))
        end
        chmod(ro, 0o755)
    end

    # the file held open by a reader while a run rewrites it (Windows refuses the
    # rename: the run goes on in memory; elsewhere it replaces the file)
    m, p = _fresh("held")
    h5open(p, "r") do f
        _run(_runargs(m, _out("held_1"); extra = ["--prep-rebuild"]))
    end
    @test _prep(_out("held_1")).status in ("built", "memory")
    @test _same_results(_out("a"), _out("held_1"))
    @test PREP.check(p, PREP.PrepKey(FO.sha256_file(m), 0, m, prep_builder_digest()), "spatial")[1]
    @test isempty(filter(f -> occursin(".tmp-", f), readdir(DIR)))
end

@testset "T3 — two runs rebuilding the file at once (two processes)" begin
    m, p = _fresh("twice")
    julia = joinpath(Sys.BINDIR, Base.julia_exename())
    proj = dirname(Base.active_project())
    fm = joinpath(@__DIR__, "..", "FloodModel.jl")
    procs = map(1:2) do k
        cmd = Cmd(`$julia --project=$proj -t 1 $fm $(_runargs(m, _out("twice_$k"); extra = ["--prep-rebuild"]))`;
                  env = merge(ENV, Dict("FLOODA5_NO_VIS" => "1")))
        run(pipeline(cmd; stdout = devnull, stderr = joinpath(DIR, "twice_$k.log")); wait = false)
    end
    foreach(wait, procs)
    @test all(success, procs)
    @test all(k -> _prep(_out("twice_$k")).status in ("built", "memory"), 1:2)
    @test _same_results(_out("a"), _out("twice_1")) && _same_results(_out("a"), _out("twice_2"))
    @test PREP.check(p, PREP.PrepKey(FO.sha256_file(m), 0, m, prep_builder_digest()), "spatial")[1]
    _run(_runargs(m, _out("twice_3")))
    @test _prep(_out("twice_3")).status == "hit" && _same_results(_out("a"), _out("twice_3"))
end

@testset "T3 — the builder digest follows the code" begin
    d, covered = prep_builder_digest(; covered = true)
    @test length(d) == 64 && d == prep_builder_digest()
    # the builders outside mesh/prepare/ are covered
    for f in ("prepare_mesh", "_build_edge_geometry", "_build_ghost_geometry", "_build_wlsq_weights!",
              "_build_mom_weights!", "_build_cell_edge_index!", "_build_adjacency_matrix!",
              "_check_mesh_connectivity", "_sgs_boundary_slopes", "_build_diamond_flux_table",
              "_swe_face_geometry", "_shared_edge", "_edge_geometry", "_polygon_area_m2", "_norm_cell_id",
              "DiamondFluxTable", "PreparedMesh", "_prepared_record", "_prepared_from_record")
        @test any(c -> endswith(c, " " * f), covered)
    end
    @test any(startswith("const DIAMOND_DEGENERATE_REL = "), covered)
    # a synthetic code base: an edit to a function reached (directly, through a
    # closure, a keyword body, a constructor, `Module.f`), or to a constant it
    # reads, changes the digest; an edit elsewhere does not
    root = mkpath(joinpath(DIR, "codebase"))
    nmod = Ref(0)
    function digest_of(src)
        mod = Core.eval(Main, Expr(:module, true, Symbol("PrepDigestTest", nmod[] += 1), Expr(:block)))
        file = joinpath(root, "code_$(hash(src)).jl")
        write(file, src)
        Base.include(mod, file)
        # (in the latest world: the code was defined after this function was)
        return Base.invokelatest(() -> PREP.builder_digest((getglobal(mod, :root),); root_dir = root)[1])
    end
    base = """
    const K = 2.0
    module Inner
    helper(x) = x + 1
    end
    struct Box; v::Float64; end
    Box(a, b) = Box(a + b)
    leaf(x) = 3x
    kw(x; s = 1) = s * leaf(x)
    other(x) = 7x
    root(x) = (f = y -> kw(y; s = 2); Box(f(x), Inner.helper(x)).v * K)
    """
    d0 = digest_of(base)
    @test d0 == digest_of(base)
    @test d0 == digest_of(replace(base, "other(x) = 7x" => "other(x) = 8x"))      # not reached
    for (a, b) in (("leaf(x) = 3x", "leaf(x) = 4x"), ("helper(x) = x + 1", "helper(x) = x + 2"),
                   ("Box(a + b)", "Box(a - b)"), ("const K = 2.0", "const K = 3.0"),
                   ("s * leaf(x)", "s + leaf(x)"))
        @test d0 != digest_of(replace(base, a => b))
    end
end

@testset "T3 — --rerun drops the prep flags; bad values" begin
    _run(_runargs(M, _out("flags"); extra = ["--prep-file", joinpath(DIR, "flags.prep.h5")]))
    rv = FO.rerun_argv(_out("flags"); output = joinpath(DIR, "r.h5"), workdir = mktempdir())
    @test !any(in(("--prep", "--no-prep", "--prep-rebuild", "--prep-file")), rv)
    @test !any(occursin("flags.prep.h5"), rv)
    @test_throws ArgumentError with_logger(NullLogger()) do
        run_flood_model(; mesh_source = (:load, M, nothing), rainfall_rate = 1e-5, sim_duration = 1.0,
                        prep = :bogus)
    end
end
