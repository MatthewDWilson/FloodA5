# test/test_warm_mesh.jl
# ----------------------
# Fast start-up stage E (2026-12): a run on a mesh prepared before reads the
# mesh from its prepared file (`/mesh`, PREP_LAYOUT 2) as a `MeshData` — no
# GeoParquet load, no `A5Mesh` — and gives what the run without the file
# (--no-prep, an `A5Mesh`) gives, bit for bit.
#
#   W1  MeshData ↔ A5Mesh: /mesh holds the mesh file's columns (the A5Mesh
#       built from them is the loaded one, adjacency included); the cells'
#       fields, the permutation, the spatial order, the summary, the extent,
#       the nearest cell, the viewer's mesh payload are the same
#   W2  through the command line, --no-prep vs the run that builds the file
#       (cold) vs the run that reads it (warm; no A5Mesh built): the same
#       frames, statistics, initial state and output /mesh (every dataset and
#       attribute) — standard flow with a .bci file (point and edge entries),
#       a start depth, a friction raster and a checkpoint (its /mesh_ref);
#       standard flow with --bc-file and gridded rain; SWE (the file's cell
#       order); SGS; a raster Cartesian mesh with nodata dropped
#   W3  the A5Mesh where it is still needed: a variant that cannot be read
#       (the mesh is loaded to prepare it; the same results), --mesh-only on
#       a valid file (nothing built), a friction raster re-saved into the mesh
#       (--meshout: the mesh file changes, the GeoParquet path); a layout-1
#       file is rebuilt; the live globe viewer on a warm run
#
#   FLOODA5_NO_VIS=1 julia --project=. test/test_warm_mesh.jl

ENV["FLOODA5_NO_VIS"] = "1"
include(joinpath(@__DIR__, "..", "FloodModel.jl"))
using Test, HDF5, Logging, ArchGDAL, HTTP
import NCDatasets

const DIR = mktempdir()
const R = A5Grid._EARTH_R
const AOI = joinpath(DIR, "aoi.geojson")
write(AOI, """{"type":"FeatureCollection","features":[{"type":"Feature","properties":{},
  "geometry":{"type":"Polygon","coordinates":[[[0.0,0.0],[0.0027,0.0],[0.0027,0.0027],[0.0,0.0027],[0.0,0.0]]]}}]}""")
const HYD = joinpath(DIR, "hydro.csv")
write(HYD, "t_s,Q\n0,0\n300,2\n600,1\n")

# a lon/lat raster (EPSG:4326) of `f(lon, lat)`, pixels of `pm` metres over the AOI and around it
function _raster(path, f; pm = 2.0, n = 170, dtype = Float64)
    px = rad2deg(pm / R); lon0 = -0.0002; lat1 = 0.0029
    z = dtype[f(lon0 + (i - 0.5) * px, lat1 - (j - 0.5) * px) for i in 1:n, j in 1:n]
    ArchGDAL.create(path; driver = ArchGDAL.getdriver("GTiff"), width = n, height = n,
                    nbands = 1, dtype = dtype) do ds
        ArchGDAL.setgeotransform!(ds, [lon0, px, 0.0, lat1, 0.0, -px])
        ArchGDAL.setproj!(ds, ArchGDAL.toWKT(ArchGDAL.importEPSG(4326)))
        ArchGDAL.write!(ds, z, 1)
    end
    return path
end
const DEM = _raster(joinpath(DIR, "dem.tif"), (lon, lat) -> 5.0 - 2e-3 * lon * R * π / 180 + 0.3 * sin(lat * 2e3) +
    (abs(lon * R * π / 180 - 150.0) < 6.0 && abs(lat * R * π / 180 - 150.0) > 40.0 ? 0.8 : 0.0))
const FRICTION = _raster(joinpath(DIR, "n.tif"), (lon, lat) -> lat < 0.0012 ? 0.05 : 0.025; pm = 10.0, n = 36)
const DEPTH = _raster(joinpath(DIR, "depth.tif"), (lon, lat) -> lon < 0.0006 ? 0.4 : 0.0; pm = 10.0, n = 36)
# .bci: point (QFIX, FREE) and edge entries (W QFIX per unit width, E FREE, N CLOSED), lon/lat
const BCI = joinpath(DIR, "b.bci")
write(BCI, "P 0.0004 0.00135 QFIX 0.3\nP 0.0027 0.0013 FREE\nW 0.0 0.0027 QFIX 0.002\n" *
           "E 0.0 0.0027 FREE\nN 0.0 0.0027 CLOSED\n")
# --bc-file: the south edge closed
const BCF = joinpath(DIR, "bc.geojson")
write(BCF, """{"type":"FeatureCollection","features":[{"type":"Feature","properties":{"bc_type":"Closed","label":"south"},
  "geometry":{"type":"LineString","coordinates":[[0.0,0.0],[0.0027,0.0]]}}]}""")
# gridded rain on a UTM 31N grid of 10 m pixels over the mesh (mm per interval)
const RAIN = let path = joinpath(DIR, "rain.nc"), nx = 40, ny = 40, x0 = 165_990.0, y0 = 330.0
    NCDatasets.NCDataset(path, "c") do ds
        ds.attrib["crs"] = "EPSG:32631"
        NCDatasets.defVar(ds, "time", [0.0, 0.05, 0.1], ("time",); attrib = ["units" => "hours"])
        NCDatasets.defVar(ds, "x", [x0 + 10.0 * (i - 1) for i in 1:nx], ("x",); attrib = ["units" => "m"])
        NCDatasets.defVar(ds, "y", [y0 - 10.0 * (j - 1) for j in 1:ny], ("y",); attrib = ["units" => "m"])
        NCDatasets.defVar(ds, "rain", Float32[mod(3i + 7j + 5k, 11) / 4 for i in 1:nx, j in 1:ny, k in 1:3],
                          ("x", "y", "time"); attrib = ["units" => "mm"])
    end
    path
end

_run(args) = with_logger(NullLogger()) do
    redirect_stdout(devnull) do
        main(copy(args))
    end
end
# a run, and how many A5Meshes it built
function _built(args)
    b0 = A5Grid.A5MESH_BUILDS[]
    _run(args)
    return A5Grid.A5MESH_BUILDS[] - b0
end
_same_results(a, b) = FO.frame_times(a) == FO.frame_times(b) &&
    FO.frame_vars(a) == FO.frame_vars(b) &&
    all(v -> isequal(FO.read_var(a, v), FO.read_var(b, v)), FO.frame_vars(a)) &&
    isequal(FO.read_statistics(a)[1], FO.read_statistics(b)[1]) &&
    FO.run_info(a)["summary"]["n_steps"] == FO.run_info(b)["summary"]["n_steps"]
_status(h5) = FO.run_info(h5)["prep_status"]
_out(name) = joinpath(DIR, name * ".h5")

# every dataset and attribute under `grp` (name → value)
function _h5tree(path, grp)
    d = Dict{String,Any}()
    h5open(path, "r") do f
        g0 = f[grp]
        for a in keys(attributes(g0)); d["@" * a] = read_attribute(g0, a); end
        function walk(g, pre)
            for k in keys(g)
                o = g[k]
                for a in keys(attributes(o)); d[pre * k * "@" * a] = read_attribute(o, a); end
                o isa HDF5.Group ? walk(o, pre * k * "/") : (d[pre * k] = read(o))
            end
        end
        walk(g0, "")
    end
    return d
end
_same_group(a, b, grp) = isequal(_h5tree(a, grp), _h5tree(b, grp))

const M = joinpath(DIR, "m.parquet")
_run(["--meshgen-cartesian", AOI, "--dx", "25", "--dem", DEM, "--meshout", M, "--mesh-only", "--no-prep"])
# a copy of a mesh file without a prepared file (a cold run of its own)
_copy(src, name) = (m = joinpath(DIR, "$name.parquet"); cp(src, m; force = true); m)

@testset "W1 — MeshData and A5Mesh" begin
    a = load_mesh_geoparquet(M)
    mc = A5Grid.load_mesh_columns(M)
    p = joinpath(DIR, "w1.prep.h5")
    key = PREP.PrepKey(PREP.mesh_sha256(M), filesize(M), M, prep_builder_digest())
    PREP.write_variant(p, key, "file", _prepared_record(prepare_mesh(load_mesh_geoparquet(M)));
                       mesh = _mesh_record(mc))
    @test PREP.check(p, key, "file") == (true, "valid")
    @test PREP.file_info(p)["layout"] == 2
    # /mesh: the file's columns; the A5Mesh made from them is the loaded one
    full = A5Grid.mesh_from_columns(_mesh_columns_from_record(PREP.read_mesh(p; neighbours = true)); source = M)
    @test full.adjacency == a.adjacency && collect(keys(full.adjacency)) == collect(keys(a.adjacency))
    @test isequal(full.static_vars, a.static_vars) && full.meta == a.meta && full.id_scheme == a.id_scheme
    @test all(i -> full.cells[i].id == a.cells[i].id && full.cells[i].boundary == a.cells[i].boundary, eachindex(a.cells))
    r = PREP.read_mesh(p)
    @test !haskey(r, "nb_index")                            # a run does not read the neighbour lists
    md = MeshData(_mesh_columns_from_record(r); source = M)
    @test length(md) == length(a) && md.has_adjacency && md.resolution == a.resolution
    same_cells(x, y) = all(i -> x.cells[i].id == y.cells[i].id && x.cells[i].resolution == y.cells[i].resolution &&
                                x.cells[i].center_lon === y.cells[i].center_lon &&
                                x.cells[i].center_lat === y.cells[i].center_lat &&
                                x.cells[i].boundary == y.cells[i].boundary &&
                                isequal(x.cells[i].elevation, y.cells[i].elevation), eachindex(y.cells))
    @test same_cells(md, a) && same_cells(MeshData(a), a) && same_cells(A5Mesh(md), a)
    @test isequal(md.static_vars, a.static_vars) && collect(keys(md.static_vars)) == collect(keys(a.static_vars))
    @test md.meta == a.meta && md.id_scheme == a.id_scheme
    @test collect(cell_ring(md, 5)) == [(v[1], v[2]) for v in a.cells[5].boundary]
    perm = spatial_cell_order(md)
    @test perm == spatial_cell_order(a) && !issorted(perm)
    pa = permute_mesh(a, perm); pd = permute_mesh(md, perm)
    @test same_cells(pd, pa) && isequal(pd.static_vars, pa.static_vars)
    @test mesh_summary(pd) == mesh_summary(pa)
    @test A5Grid.mesh_lonlat_box(pd) === A5Grid.mesh_lonlat_box(pa)
    @test _find_nearest_cell(pd, 0.0011, 0.0017) == _find_nearest_cell(pa, 0.0011, 0.0017)
    v1 = _web_vis_mesh(pa, :standard); v2 = _web_vis_mesh(pd, :standard)
    @test v1.bytes == v2.bytes && v1.ids == v2.ids && v1.lon == v2.lon && v1.lat == v2.lat
    W1 = with_logger(NullLogger()) do
        (A5Grid.raster_cell_weights(pa, FRICTION), A5Grid.raster_cell_weights(pd, FRICTION))
    end
    @test W1[1].ptr == W1[2].ptr && W1[1].pix == W1[2].pix && W1[1].w == W1[2].w
end

const BCI_ARGS = ["--inflow-bci", BCI, "--start-depth", DEPTH, "--friction", FRICTION]
_args(mesh, out; extra = String[]) =
    ["--meshload", mesh, "--rainfall", "40", "--inflow-point", "0.00135,0.0004,$HYD",
     "--sim-duration", "600", "--output", out, "--output-interval", "120", extra...]

# --no-prep, cold, warm on a copy of `src`: the same run; the warm one builds no A5Mesh
function _three(name, src; extra = String[], args = _args)
    m = _copy(src, name)
    b = [_built(args(m, _out("$(name)_$k"); extra = [extra; k == "noprep" ? ["--no-prep"] : String[]]))
         for k in ("noprep", "cold", "warm")]
    o = _out.(["$(name)_noprep", "$(name)_cold", "$(name)_warm"])
    @test _status.(o) == ["off", "built", "hit"]
    @test b[1] >= 1 && b[2] >= 1 && b[3] == 0            # the warm run: no A5Mesh
    @test _same_results(o[1], o[2]) && _same_results(o[1], o[3])
    @test _same_group(o[1], o[2], "mesh") && _same_group(o[1], o[3], "mesh")
    return m, o
end

@testset "W2 — no file, cold, warm: standard, .bci, start depth, friction raster, checkpoint" begin
    m, o = _three("std", M; extra = [BCI_ARGS; "--checkpoint-at"; "300"])
    @test _same_group(o[1], o[3], "initial") && _same_group(o[2], o[3], "initial")
    ck(k) = FO.checkpoint_info(joinpath(DIR, "std_$(k)_t000300s.ckpt.h5"))["mesh_ref"]
    # the same mesh reference; the prepared mesh's ID (0.16.2) only where a
    # prepared file was used, the same one cold and warm
    @test ck("cold") == ck("warm") && haskey(ck("warm"), "prepared_mesh_id")
    @test !haskey(ck("noprep"), "prepared_mesh_id")
    @test ck("noprep") == delete!(ck("warm"), "prepared_mesh_id")
    @test ck("warm")["kind"] == "parquet" && ck("warm")["sha256"] == FO.sha256_file(m)
    # the friction raster reached the warm run's cells (and its record)
    @test FO.read_var(o[3], "manning_n") == FO.read_var(o[1], "manning_n")
    lo, hi = extrema(FO.read_var(o[3], "manning_n"))
    @test isapprox(lo, 0.025; rtol = 1e-9) && isapprox(hi, 0.05; rtol = 1e-9)
    @test h5open(f -> read_attribute(f["mesh"], "friction_source"), o[3]) == "n.tif"
end

@testset "W2 — no file, cold, warm: --bc-file, gridded rain" begin
    rain_args(mesh, out; extra = String[]) =
        ["--meshload", mesh, "--rainfall-grid", RAIN, "--bc-file", BCF, "--inflow-point", "0.00135,0.0004,$HYD",
         "--sim-duration", "600", "--output", out, "--output-interval", "120", extra...]
    _three("bcf", M; args = rain_args)
end

@testset "W2 — no file, cold, warm: SWE (the file's cell order)" begin
    _, o = _three("swe", M; extra = ["--flow-model", "swe", "--inflow-bci", BCI])
    @test FO.run_info(o[3])["prep_variant"] == "file"
end

@testset "W2 — no file, cold, warm: SGS" begin
    ms = joinpath(DIR, "ms.parquet")
    _run(["--meshgen-cartesian", AOI, "--dx", "25", "--dem", DEM, "--flow-model", "sgs",
          "--sgs-bins", "20", "--sgs-samples", "64", "--meshout", ms, "--mesh-only", "--no-prep"])
    _three("sgs", ms; extra = ["--flow-model", "sgs", "--start-depth", DEPTH])
end

@testset "W2 — no file, cold, warm: a raster Cartesian mesh with nodata dropped" begin
    # 10 m pixels in UTM 31N with a nodata notch in the north-east and a hole
    tif = joinpath(DIR, "nd.tif"); nx, ny = 24, 20
    z = Float32[(i > 18 && j < 6) || (8 <= i <= 9 && 10 <= j <= 11) ? -9999f0 : 5f0 - 0.05f0 * i + 0.02f0 * j
                for i in 1:nx, j in 1:ny]
    ArchGDAL.create(tif; driver = ArchGDAL.getdriver("GTiff"), width = nx, height = ny,
                    nbands = 1, dtype = Float32) do ds
        ArchGDAL.setgeotransform!(ds, [166_000.0, 10.0, 0.0, 400.0, 0.0, -10.0])
        ArchGDAL.setproj!(ds, ArchGDAL.toWKT(ArchGDAL.importEPSG(32631)))
        ArchGDAL.setnodatavalue!(ArchGDAL.getband(ds, 1), -9999.0)
        ArchGDAL.write!(ds, z, 1)
    end
    mn = joinpath(DIR, "mn.parquet")
    _run(["--meshgen-cartesian", tif, "--meshout", mn, "--mesh-only", "--no-prep"])
    @test haskey(load_mesh_geoparquet(mn).static_vars, "nodata_sides")
    nd_args(mesh, out; extra = String[]) =
        ["--meshload", mesh, "--rainfall", "60", "--sim-duration", "600", "--output", out,
         "--output-interval", "120", extra...]
    _, o = _three("nodata", mn; args = nd_args)
    @test FO.run_info(o[3])["prep_status"] == "hit"
end

@testset "W3 — the builder digest does not depend on the environment" begin
    # (code reached from the roots reads ENV — the mesh reader — and ENV is a
    # constant whose repr is the whole environment: a run in another process
    # must still find the file valid)
    d0 = prep_builder_digest()
    ENV["FLOODA5_DIGEST_PROBE"] = string(rand(UInt64))
    try
        _PREP_DIGEST[] = nothing
        @test prep_builder_digest() == d0
    finally
        delete!(ENV, "FLOODA5_DIGEST_PROBE"); _PREP_DIGEST[] = nothing
    end
    @test !any(l -> startswith(l, "const ENV"), prep_builder_digest(; covered = true)[2])
end

@testset "W3 — the A5Mesh where it is still needed; layout 1; the live viewer" begin
    m, o = _three("lazy", M)
    p = PREP.prep_path(m)
    # a variant that cannot be read: the mesh is read from the file, then loaded to prepare it
    h5open(f -> delete_object(f, "order_spatial/edge_L"), p, "r+")
    @test _built(_args(m, _out("lazy_unreadable"))) == 1
    @test _status(_out("lazy_unreadable")) == "built"
    @test startswith(FO.run_info(_out("lazy_unreadable"))["prep_reason"], "unreadable")
    @test _same_results(o[1], _out("lazy_unreadable")) && _same_group(o[1], _out("lazy_unreadable"), "mesh")
    @test _built(_args(m, _out("lazy_again"))) == 0 && _status(_out("lazy_again")) == "hit"
    # --mesh-only on a valid file: nothing built, the file left as it is
    mt = mtime(p)
    @test _built(["--meshload", m, "--mesh-only"]) == 0 && mtime(p) == mt
    # a friction raster re-saved into the mesh (--meshout): the GeoParquet path, a new file
    m2 = joinpath(DIR, "lazy_n.parquet")
    @test _built(_args(m, _out("lazy_resave"); extra = ["--friction", FRICTION, "--meshout", m2])) >= 1
    @test isfile(m2) && _status(_out("lazy_resave")) == "built"
    @test _built(_args(m2, _out("lazy_resave_warm"))) == 0
    @test _same_results(_out("lazy_resave"), _out("lazy_resave_warm"))
    # a layout-1 file (stage C, no /mesh) is rebuilt
    h5open(f -> (delete_attribute(f, "layout"); write_attribute(f, "layout", 1)), p, "r+")
    @test _built(_args(m, _out("lazy_layout1"))) == 1
    @test _status(_out("lazy_layout1")) == "built"
    @test FO.run_info(_out("lazy_layout1"))["prep_reason"] == "layout 1 (this version reads 2)"
    @test _same_results(o[1], _out("lazy_layout1")) && PREP.file_info(p)["layout"] == 2
    # a file without /mesh (layout 2 claimed) is a miss too
    @test PREP.check(p, PREP.PrepKey(FO.sha256_file(m), 0, m, prep_builder_digest()), "spatial")[1]
    h5open(f -> delete_object(f, "mesh"), p, "r+")
    @test PREP.check(p, PREP.PrepKey(FO.sha256_file(m), 0, m, prep_builder_digest()), "spatial") ==
          (false, "no mesh in the file")
    @test _built(_args(m, _out("lazy_nomesh"))) == 1 && _same_results(o[1], _out("lazy_nomesh"))

    # the live globe viewer on a warm run: the server's mesh from the MeshData
    port = let s = HTTP.Sockets.listen(HTTP.Sockets.IPv4("127.0.0.1"), 0)
        q = Int(HTTP.Sockets.getsockname(s)[2]); close(s); q
    end
    withenv("FLOODA5_VIS_LINGER" => "0") do
        logger = Test.TestLogger(; min_level = Logging.Warn)
        b0 = A5Grid.A5MESH_BUILDS[]
        with_logger(logger) do
            redirect_stdout(devnull) do
                main(_args(m, _out("lazy_vis"); extra = ["--vis", "giro3d", "--vis-port", string(port)]))
            end
        end
        @test A5Grid.A5MESH_BUILDS[] == b0
        @test !any(r -> occursin("cannot encode the mesh", string(r.message)), logger.logs)
    end
    @test _status(_out("lazy_vis")) == "hit" && _same_results(o[1], _out("lazy_vis"))
end
