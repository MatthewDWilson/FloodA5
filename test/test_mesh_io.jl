# test/test_mesh_io.jl
# --------------------
# The columnar GeoParquet mesh reader and writer (mesh/mesh_io.py,
# `load_mesh_columns`, `mesh_from_columns`, `_save_mesh_geoparquet_columnar`)
# against the JSON path they replace, kept as the reference
# (`io = :legacy`) — exact equality, no tolerances:
#
#   R1  load: the columnar loader gives the A5Mesh the legacy loader gives,
#       field by field (cell order, ids, resolutions, centres, boundary
#       vertices bit for bit, static and array variables bit for bit,
#       neighbour lists slot for slot, ID scheme, metadata; the Dicts in the
#       same iteration order); also with the rings read by shapely instead of
#       from the WKB bytes
#   R2  save: the columnar writer writes the table the legacy writer writes
#       (columns, Arrow types, values and nulls, GeoParquet and flooda5
#       metadata), and save → load gives the mesh back
#   R3  the initialised model state from either loader is the same
#       (test/state_digest.jl)
#   R4  odd files: neighbour ids that are not cells of the file, a null and an
#       empty neighbour list, ids of different lengths, no ID scheme (guessed
#       with a warning), an "a5-v0" mesh (refused by both); an SGS mesh of
#       layout 3 is still refused at initialisation
#
# Meshes: Cartesian from a raster with nodata pixels (NaN cells), with an SGS
# variant (tables from the pixels); A5 res 14; the planar families'
# centroidal Voronoi (rings of mixed length) and Delaunay triangles; H3 and
# IGEO7 from mesh/dggs_families.py when their libraries import.
#
#   FLOODA5_NO_VIS=1 julia --project=. test/test_mesh_io.jl

ENV["FLOODMODEL_INCLUDE_ONLY"] = "1"
include(joinpath(@__DIR__, "..", "FloodModel.jl"))
ENV["FLOODMODEL_INCLUDE_ONLY"] = ""
include(joinpath(@__DIR__, "state_digest.jl"))

using Test, Logging, ArchGDAL, Random

_quiet(f) = with_logger(f, SimpleLogger(stderr, Logging.Error))
A5Grid._find_python()
const PY  = A5Grid.PYTHON_CMD[]
const DIR = mktempdir()
_py(code) = success(pipeline(Cmd([PY, "-c", code]); stdout = devnull, stderr = devnull))

_bits(v) = reinterpret(UInt64, collect(Float64, vec(v)))

"Fields of two meshes that differ (empty: identical)."
function mesh_diffs(a::A5Mesh, b::A5Mesh; order::Bool = true)
    d = String[]
    for f in (:resolution, :aoi_geojson, :id_scheme, :meta)
        isequal(getfield(a, f), getfield(b, f)) || push!(d, string(f))
    end
    length(a.cells) == length(b.cells) || return push!(d, "number of cells")
    for i in eachindex(a.cells)
        x = a.cells[i]; y = b.cells[i]
        ok = x.id == y.id && x.resolution === y.resolution && x.center_lon === y.center_lon &&
             x.center_lat === y.center_lat && x.elevation === y.elevation &&
             length(x.boundary) == length(y.boundary) &&
             all(k -> _bits(x.boundary[k]) == _bits(y.boundary[k]), eachindex(x.boundary))
        ok || (push!(d, "cell $i"); break)
    end
    for f in (:static_vars, :array_vars)
        x = getfield(a, f); y = getfield(b, f)
        keys(x) == keys(y) || (push!(d, "$f names"); continue)
        for k in keys(x)
            (size(x[k]) == size(y[k]) && _bits(x[k]) == _bits(y[k])) || push!(d, "$f[$k]")
        end
    end
    isequal(a.adjacency, b.adjacency) || push!(d, "adjacency")
    # Dicts iterate in the same order (state digests and anything that loops
    # over them see the same sequence)
    order && for f in (:static_vars, :array_vars, :adjacency, :meta)
        collect(keys(getfield(a, f))) == collect(keys(getfield(b, f))) || push!(d, "$f order")
    end
    return d
end

_load(p, io; shapely = false) = withenv("FLOODA5_MESH_IO_SHAPELY" => (shapely ? "1" : nothing)) do
    _quiet(() -> load_mesh_geoparquet(p; io = io))
end
_save(m, p, io; shapely = false) = withenv("FLOODA5_MESH_IO_SHAPELY" => (shapely ? "1" : nothing)) do
    _quiet(() -> save_mesh_geoparquet(m, p; io = io))
end

# The two files' tables: column names, Arrow types, values (nulls included)
# and the geo / flooda5 metadata. Prints what differs; "SAME" if nothing.
const TABLE_CMP = raw"""
import sys, json, pyarrow.parquet as pq
a = pq.read_table(sys.argv[1]); b = pq.read_table(sys.argv[2])
bad = []
if sorted(a.column_names) != sorted(b.column_names): bad.append("columns %s %s" % (a.column_names, b.column_names))
for c in a.column_names:
    if c not in b.column_names: continue
    x = a.column(c).combine_chunks(); y = b.column(c).combine_chunks()
    if x.type != y.type: bad.append("type %s %s %s" % (c, x.type, y.type))
    elif not x.equals(y): bad.append("values " + c)
ma = a.schema.metadata; mb = b.schema.metadata
for k in (b"geo", b"flooda5"):
    if json.loads(ma[k]) != json.loads(mb[k]): bad.append("metadata " + k.decode())
print("SAME" if not bad else "; ".join(bad))
"""
table_cmp(p, q) = strip(read(Cmd([PY, "-c", TABLE_CMP, p, q]), String))

# ── meshes ──────────────────────────────────────────────────────────────────
function write_tif(path, z, x0, y0, px; nodata = nothing)
    ArchGDAL.create(path; driver = ArchGDAL.getdriver("GTiff"), width = size(z, 1), height = size(z, 2),
                    nbands = 1, dtype = Float64) do ds
        ArchGDAL.setgeotransform!(ds, [x0, px, 0.0, y0, 0.0, -px])
        ArchGDAL.setproj!(ds, ArchGDAL.toWKT(ArchGDAL.importEPSG(27700)))
        nodata === nothing || ArchGDAL.setnodatavalue!(ArchGDAL.getband(ds, 1), nodata)
        ArchGDAL.write!(ds, z, 1)
    end
    return path
end

function _raster_meshes()
    rng = MersenneTwister(5)
    z = [10.0 + 0.03 * c - 0.02 * r + rand(rng) for c in 0:13, r in 0:9]
    z[1:3, 1] .= -9999.0; z[7, 5] = -9999.0; z[14, 10] = NaN
    coarse = write_tif(joinpath(DIR, "coarse.tif"), z, 338500.0, 557800.0, 10.0; nodata = -9999.0)
    zf = [10.0 + 0.006 * c - 0.004 * r + 0.3 * rand(rng) for c in 0:69, r in 0:49]
    fine = write_tif(joinpath(DIR, "fine.tif"), zf, 338500.0, 557800.0, 2.0)
    # nodata kept as NaN cells (--keep-nodata, the mesh before 0.11.0)
    m = _quiet(() -> generate_cartesian_mesh_raster(coarse; keep_nodata = true))
    m.static_vars["friction"] = [isodd(i) ? 0.03 : Inf for i in eachindex(m.cells)]
    # nodata dropped (the default since 0.11.0): the nodata_sides column (UInt8)
    md = _quiet(() -> generate_cartesian_mesh_raster(coarse))
    ms = _quiet(() -> generate_cartesian_mesh_raster(coarse))
    _quiet(() -> build_sgs_tables!(ms, FileDEM(fine); sampling = :pixels, n_bins = 8))
    return m, md, ms
end

const AOI = """{"type": "Feature", "properties": {}, "geometry": {"type": "Polygon",
  "coordinates": [[[172.610, -43.515], [172.640, -43.515], [172.640, -43.495],
                   [172.610, -43.495], [172.610, -43.515]]]}}"""

function _planar(name, args...)
    out = joinpath(DIR, "$name.parquet")
    run(pipeline(Cmd([PY, joinpath(@__DIR__, "..", "mesh", "mesh_families.py"),
                      args..., "--bbox", "0.0,0.0,0.004,0.004", "--out", out]); stdout = devnull))
    return out
end

function _dggs(name)
    out = joinpath(DIR, "$name.parquet")
    gen = joinpath(@__DIR__, "..", "mesh", "dggs_families.py")
    run(pipeline(Cmd([PY, gen, name, "--bbox=-2.905,54.897,-2.900,54.900", "--target-dx", "40",
                      "--out", out]); stdout = devnull, stderr = devnull))
    return out
end

const FILES = Pair{String,String}[]
let (m, md, ms) = _raster_meshes()
    for (name, mm) in (("cartesian_nan", m), ("cartesian_dropped", md), ("cartesian_sgs", ms))
        f = joinpath(DIR, "$name.parquet")
        _save(mm, f, :legacy)                       # written as before this change
        push!(FILES, name => f)
    end
end
let f = joinpath(DIR, "a5.parquet")
    _save(_quiet(() -> A5Grid.mesh_for_aoi(AOI, 14)), f, :legacy)
    push!(FILES, "a5" => f)
end
push!(FILES, "voronoi" => _planar("voronoi", "voronoi", "--dx", "40", "--jitter", "0.3", "--lloyd", "3"))
push!(FILES, "tri_delaunay" => _planar("tri", "tri-delaunay", "--dx", "40", "--jitter", "0.3", "--lloyd", "3"))
const HAVE_H3    = _py("import h3")
const HAVE_DGGAL = _py("import sys; sys.path.insert(0, r'$(joinpath(@__DIR__, "..", "mesh"))'); import dggs_families as d; d._dggal()")
HAVE_H3    ? push!(FILES, "h3" => _dggs("h3"))       : @warn "test_mesh_io: h3 not importable — skipped"
HAVE_DGGAL ? push!(FILES, "igeo7" => _dggs("igeo7")) : @warn "test_mesh_io: dggal not importable — skipped"

# ── R1, R2 ──────────────────────────────────────────────────────────────────
@testset "R1/R2 — $name" for (name, f) in FILES
    ref = _load(f, :legacy)
    @test length(ref.cells) > 0
    name == "cartesian_nan" && @test count(isnan, ref.static_vars["elevation"]) >= 4
    name == "cartesian_dropped" && @test !any(isnan, ref.static_vars["elevation"]) &&
                                         any(!iszero, ref.static_vars["nodata_sides"])
    name == "cartesian_sgs" && @test haskey(ref.array_vars, "sgs_elev_bins")
    name == "voronoi" && @test length(unique(length(c.boundary) for c in ref.cells)) > 1
    # R1: load
    @test isempty(mesh_diffs(_load(f, :columnar), ref))
    @test isempty(mesh_diffs(_load(f, :columnar; shapely = true), ref))
    # R2: save — the same table as the legacy writer, and the mesh back
    old = joinpath(DIR, "$(name)_old.parquet"); new = joinpath(DIR, "$(name)_new.parquet")
    _save(ref, old, :legacy)
    _save(ref, new, :columnar)
    @test table_cmp(old, new) == "SAME"
    @test isempty(mesh_diffs(_load(new, :columnar), _load(old, :legacy)))   # as the legacy round trip
    @test isempty(mesh_diffs(_load(new, :legacy), ref; order = false))     # the mesh back (a re-save
    @test isempty(mesh_diffs(_load(new, :columnar), ref; order = false))   # writes meta in its Dict order)
end

@testset "R2 — non-finite values and a generated mesh" begin
    m, _ = _raster_meshes()
    old = joinpath(DIR, "gen_old.parquet"); new = joinpath(DIR, "gen_new.parquet")
    _save(m, old, :legacy); _save(m, new, :columnar)
    @test table_cmp(old, new) == "SAME"
    back = _load(new, :columnar)
    @test isempty(mesh_diffs(back, _load(old, :legacy)))
    @test all(isnan, back.static_vars["friction"][2:2:end])          # Inf → null → NaN, as before
    @test isempty(mesh_diffs(_load(old, :columnar), _load(old, :legacy)))
    # polygons by shapely (the writer's fallback), and rings without their
    # closing vertex (shapely closes them, as the legacy writer's did)
    new_s = joinpath(DIR, "gen_new_shapely.parquet")
    _save(m, new_s, :columnar; shapely = true)
    @test table_cmp(old, new_s) == "SAME"
    for (i, c) in enumerate(m.cells)
        m.cells[i] = A5Cell(c.id, c.resolution, c.center_lon, c.center_lat, c.boundary[1:end-1], c.elevation)
    end
    _save(m, old, :legacy); _save(m, new, :columnar)
    @test table_cmp(old, new) == "SAME"
    @test length(_load(new, :columnar).cells[1].boundary) == 5
end

# ── R3 ──────────────────────────────────────────────────────────────────────
@testset "R3 — initialised state ($name)" for name in ("cartesian_nan", "voronoi")
    f = Dict(FILES)[name]
    st(io) = _quiet(() -> state_digests(initialise_flow_model(_load(f, io), StandardFlow();
                                                              scheme_options(:recommended, :standard)...)))
    a = st(:legacy); b = st(:columnar)
    @test length(a) > 20
    @test a == b
end

# ── R4 ──────────────────────────────────────────────────────────────────────
# A file written straight with pyarrow (not by FloodA5): ids of three lengths
# (one with a non-ASCII character), a neighbour that is not a cell, a null and
# an empty neighbour list; and its variants without an ID scheme and as an
# "a5-v0" mesh.
const ODD = raw"""
import sys, json, pyarrow as pa, pyarrow.parquet as pq, geopandas as gpd, shapely
out, scheme = sys.argv[1], sys.argv[2]
ids = ["c1", "cell_22", "é333", "c4"]
nb = [["cell_22", "zz_outside"], ["c1", "é333", "c1"], None, []]
sq = lambda x: shapely.Polygon([(x, 0), (x + 1e-4, 0), (x + 1e-4, 1e-4), (x, 1e-4), (x, 0)])
g = gpd.GeoDataFrame({"cell_id": ids, "resolution": [0] * 4,
                      "center_lon": [0.5e-4 + k * 1e-4 for k in range(4)], "center_lat": [0.5e-4] * 4,
                      "elevation": [1.0, None, float("inf"), 2.5]},
                     geometry=[sq(k * 1e-4) for k in range(4)], crs="EPSG:4326")
from geopandas.io.arrow import _geopandas_to_arrow
t = _geopandas_to_arrow(g, index=False)
t = t.append_column("neighbours", pa.array(nb, type=pa.list_(pa.string())))
md = dict(t.schema.metadata or {})
if scheme != "none":
    md[b"flooda5"] = json.dumps({"a5_id_scheme": scheme, "pya5_version": "1.0.0", "mesh_family": "odd"}).encode()
pq.write_table(t.replace_schema_metadata(md), out)
"""
function _odd(scheme)
    f = joinpath(DIR, "odd_$scheme.parquet")
    run(pipeline(Cmd([PY, "-c", ODD, f, scheme]); stdout = devnull))
    return f
end

@testset "R4 — odd files" begin
    f = _odd("polygon")
    ref = _load(f, :legacy)
    m = _load(f, :columnar)
    @test isempty(mesh_diffs(m, ref))
    @test [c.id for c in m.cells] == ["c1", "cell_22", "é333", "c4"]
    @test m.adjacency["c1"] == ["cell_22", "zz_outside"]
    @test m.adjacency["cell_22"] == ["c1", "é333", "c1"]
    @test !haskey(m.adjacency, "é333")                    # null list: no entry
    @test m.adjacency["c4"] == String[]
    @test m.static_vars["elevation"][3] == Inf             # scalars keep ±Inf
    @test isnan(m.static_vars["elevation"][2])
    @test m.meta == Dict{String,Any}("mesh_family" => "odd")
    mc = A5Grid.load_mesh_columns(f)
    @test mc.nb_count == [2, 3, -1, 0]
    @test mc.nb_index == [2, -1, 1, 3, 1]
    @test mc.nb_extras == ["zz_outside"]
    # save and back: the ids as they were (the legacy writer read its JSON in
    # the locale's encoding and garbled "é333" on Windows; not compared here)
    new = joinpath(DIR, "odd_new.parquet")
    _save(ref, new, :columnar)
    back = _load(new, :columnar)
    @test isempty(mesh_diffs(back, _load(new, :legacy)))
    @test [c.id for c in back.cells] == [c.id for c in ref.cells]
    @test back.adjacency == merge(ref.adjacency, Dict("é333" => String[]))   # no list → []
    @test isequal(back.static_vars["elevation"], [1.0, NaN, NaN, 2.5])      # Inf → null on save

    # no ID scheme: guessed ("cartesian": resolution 0), with a warning, by both
    fn = _odd("none")
    for io in (:legacy, :columnar)
        mm = @test_logs (:warn, r"records no cell-ID scheme") match_mode = :any load_mesh_geoparquet(fn; io = io)
        @test mm.id_scheme == "cartesian"
    end
    # an "a5-v0" mesh is refused by both (pya5 1.x installed)
    if A5Grid.a5_id_scheme() == "a5-v1"
        f0 = _odd("a5-v0")
        for io in (:legacy, :columnar)
            @test_throws ErrorException _quiet(() -> load_mesh_geoparquet(f0; io = io))
        end
    end
    # the mode switch
    @test withenv(() -> A5Grid.mesh_io_mode(), "FLOODA5_MESH_IO" => "legacy") === :legacy
    @test withenv(() -> A5Grid.mesh_io_mode(), "FLOODA5_MESH_IO" => nothing) === :columnar
    @test_throws ArgumentError withenv(() -> A5Grid.mesh_io_mode(), "FLOODA5_MESH_IO" => "json")
end

@testset "R4 — SGS tables of layout 3 still refused" begin
    f = Dict(FILES)["cartesian_sgs"]
    m = _load(f, :columnar)
    m.static_vars["sgs_layout"] .= 3.0
    p = joinpath(DIR, "sgs_layout3.parquet")
    _save(m, p, :columnar)
    for io in (:legacy, :columnar)
        mm = _load(p, io)
        @test all(==(3.0), mm.static_vars["sgs_layout"])
        @test_throws ErrorException _quiet(() -> initialise_flow_model(mm, SGSFlow();
                                                    scheme_options(:recommended, :sgs)...))
    end
end

# 0.22.1: mesh files are copied into place in pieces (`A5Grid._copy_file`):
# `Base.cp` fails on Windows for files of 4 GiB or more (one sendfile call)
@testset "R5 — chunked copy of a written mesh file" begin
    src = joinpath(DIR, "copy_src.bin"); dst = joinpath(DIR, "copy_dst.bin")
    data = rand(MersenneTwister(5), UInt8, 10_000)
    write(src, data)
    write(dst, "an older file")
    @test A5Grid._copy_file(src, dst; chunk = 4096) == dst       # three pieces, the last one short
    @test read(dst) == data
    @test !any(startswith("copy_dst.bin.tmp"), readdir(DIR))
    write(src, UInt8[])
    A5Grid._copy_file(src, dst)
    @test isempty(read(dst))
end
