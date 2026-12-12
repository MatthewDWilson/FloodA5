# test/test_prepare_mesh.jl
# -------------------------
# Fast start-up stage B (2026-12): `initialise_flow_model` split into
# `prepare_mesh` (the mesh's part, `PreparedMesh`) and `assemble_state` (the
# run options' part). The states must be those of the code before the split,
# bit for bit: the frozen copy `reference_initialise_flow_model`
# (surfacewater/reference_init.jl) is the reference.
#
#   T1  reference vs `initialise_flow_model` vs `assemble_state` of ONE
#       `prepare_mesh` per mesh and cell order (reused for every option set,
#       so assembling must not change it): recursive bitwise comparison of
#       the whole FlowState (test/state_digest.jl) and of the mesh after
#       initialisation (its `sgs_cell_area` and friction side effects).
#       Meshes: Cartesian with NaN cells; a raster mesh with nodata pixels
#       dropped (Closed sides) and kept; A5 res 14; centroidal Voronoi and
#       Delaunay triangles (mixed valence); SGS tables built on a Cartesian
#       mesh (DEM covering part of it: NaN tables) and on the Voronoi mesh.
#       Each in its file order and in spatial order. Options: the schemes'
#       (recommended, v02, legacy) for standard flow with every Q-centring
#       mode, both open-boundary rules, diamond / legacy face gradients, cell
#       momentum, both face friction rules, a friction column and a friction
#       raster; SWE (both orders, viscosity, open inflow); SGS (each scheme).
#       Stage C (the prepared file): the same `PreparedMesh` written to a
#       prepared file and read back (`_prepared_record` → `PREP.write_variant`
#       → `PREP.read_variant` → `_prepared_from_record`) is the one prepared,
#       and every state assembled from it is the reference's — bit for bit,
#       the Dicts (adjacency, diamond vertex table) by contents
#       (`state_digests_unordered`: a rebuilt Dict need not iterate in the
#       same order; nothing reads that order).
#   T2  the builders the split changed, called as before (tests and scripts
#       use them): `_build_edge_list` with and without SGS sills,
#       `_build_ghost_edges` with and without SGS tables, `_build_swe_work`
#       — equal to their frozen copies.
#   T3  what `assemble_state` refuses: SGS without tables, the diamond
#       gradient or SWE on a mesh prepared without them; bad options as
#       `initialise_flow_model` does.
#
#   FLOODA5_NO_VIS=1 julia --project=. test/test_prepare_mesh.jl

ENV["FLOODMODEL_INCLUDE_ONLY"] = "1"
include(joinpath(@__DIR__, "..", "FloodModel.jl"))
ENV["FLOODMODEL_INCLUDE_ONLY"] = ""
include(joinpath(@__DIR__, "state_digest.jl"))

using Test, Logging, Random, ArchGDAL

_quiet(f) = with_logger(f, SimpleLogger(stderr, Logging.Error))
const DIR = mktempdir()
const R = A5Grid._EARTH_R

# ── meshes ──────────────────────────────────────────────────────────────────
function _cart(; nx = 24, ny = 18, nan = true)
    dx = 20.0; dd = rad2deg(dx / R)
    m = generate_cartesian_mesh_bounds(0.0, 0.0, (nx - 0.5) * dd, (ny - 0.5) * dd, dx; lat_ref = 0.0)
    n = length(m.cells)
    e = [0.001 * (m.cells[i].center_lon / dd) * dx + 0.002 * sin(1.3 * i) for i in 1:n]
    nan && (e[1:17:n] .= NaN)
    m.static_vars["elevation"] = e
    return m
end

# a raster in British National Grid with nodata pixels (dropped / kept, 0.11.0)
function _nodata_tif()
    nx, ny, px = 14, 10, 10.0; nd = -9999.0
    z = fill(nd, nx, ny)
    for r in 1:ny, c in 1:nx
        x = (c - 0.5) / nx; y = (r - 0.5) / ny
        (((x - 0.5) / 0.45)^2 + ((y - 0.55) / 0.5)^2 < 1.0 || y > 0.85) || continue
        (c in 8:9 && r in 4:5) && continue                       # a hole
        z[c, r] = 10.0 - 0.5 * y + 0.2 * abs(x - 0.5) + 0.01 * sin(7c + 3r)
    end
    path = joinpath(DIR, "nodata.tif")
    ArchGDAL.create(path; driver = ArchGDAL.getdriver("GTiff"), width = nx, height = ny,
                    nbands = 1, dtype = Float64) do ds
        ArchGDAL.setgeotransform!(ds, [340_000.0, px, 0.0, 556_100.0, 0.0, -px])
        ArchGDAL.setproj!(ds, ArchGDAL.toWKT(ArchGDAL.importEPSG(27700)))
        ArchGDAL.setnodatavalue!(ArchGDAL.getband(ds, 1), nd)
        ArchGDAL.write!(ds, z, 1)
    end
    return path
end

const _AOI = """{"type": "Feature", "properties": {}, "geometry": {"type": "Polygon",
  "coordinates": [[[172.610, -43.515], [172.640, -43.515], [172.640, -43.495],
                   [172.610, -43.495], [172.610, -43.515]]]}}"""
function _planar(name, args...)
    A5Grid._find_python()
    out = joinpath(DIR, "$name.parquet")
    run(pipeline(Cmd([A5Grid.PYTHON_CMD[], joinpath(@__DIR__, "..", "mesh", "mesh_families.py"),
                      args..., "--bbox", "0.0,0.0,0.004,0.004", "--out", out]); stdout = devnull))
    m = load_mesh_geoparquet(out)
    n = length(m.cells)
    m.static_vars["elevation"] = [deg2rad(m.cells[i].center_lon) * R * 1e-3 + 0.002 * sin(1.3 * i)
                                  for i in 1:n]
    return m
end

# EPSG:4326 GeoTIFF over [lon0, lon0 + nx·px] × [lat1 − ny·px, lat1]
function _tif(path, f, lon0, lat1, px, nx, ny)
    z = Float64[f(lon0 + (i - 0.5) * px, lat1 - (j - 0.5) * px) for i in 1:nx, j in 1:ny]
    ArchGDAL.create(path; driver = ArchGDAL.getdriver("GTiff"), width = nx, height = ny,
                    nbands = 1, dtype = Float64) do ds
        ArchGDAL.setgeotransform!(ds, [lon0, px, 0.0, lat1, 0.0, -px])
        ArchGDAL.setproj!(ds, ArchGDAL.toWKT(ArchGDAL.importEPSG(4326)))
        ArchGDAL.write!(ds, z, 1)
    end
    return path
end

# DEM with a ridge and a notch (SGS tables vary from face to face)
_dem_z(lon, lat) = 2e-3 * lon * R * π / 180 + 0.05 * sin(lat * 9e4) * cos(lon * 6e4) +
                   (abs(lon * R * π / 180 - 180.0) < 8.0 && abs(lat * R * π / 180 - 150.0) > 25.0 ? 1.0 : 0.0)

function _sgs(m, dem)
    sample_dem!(m, dem)
    build_sgs_tables!(m, dem; n_bins = 20, n_samples = 64)
    return m
end

const MESHES = _quiet() do
    nd = _nodata_tif()
    px = rad2deg(2.0 / R)
    # DEM over the west 3/4 of the SGS Cartesian mesh only: the rest get NaN tables
    dem_part = _tif(joinpath(DIR, "dem_part.tif"), _dem_z, -0.0002, rad2deg(200.0 / R), px, 120, 110)
    dem_full = _tif(joinpath(DIR, "dem_full.tif"), _dem_z, -0.0002, 0.0042, px, 250, 250)
    vor = _planar("voronoi", "voronoi", "--dx", "40", "--jitter", "0.3", "--lloyd", "5")
    [("cartesian_nan", _cart()),
     ("raster_nodata_dropped", generate_cartesian_mesh_raster(nd)),
     ("raster_nodata_kept", generate_cartesian_mesh_raster(nd; keep_nodata = true)),
     ("a5_res14", A5Grid.mesh_for_aoi(_AOI, 14)),
     ("voronoi", vor),
     ("tri_delaunay", _planar("tri", "tri-delaunay", "--dx", "40", "--jitter", "0.3", "--lloyd", "5")),
     ("cartesian_sgs", _sgs(_cart(; nx = 14, ny = 10, nan = false), dem_part)),
     ("voronoi_sgs", _sgs(deepcopy(vor), dem_full))]
end

# a friction column (some cells without a usable n) and a friction raster
function _with_friction(m)
    m = deepcopy(m); n = length(m.cells)
    m.static_vars["friction"] = [i % 7 == 0 ? NaN : i % 11 == 0 ? -1.0 : 0.02 + 0.03 * (i % 5) / 5 for i in 1:n]
    return m
end
const FRICTION_TIF = _tif(joinpath(DIR, "n.tif"), (lon, lat) -> 0.025 + 0.02 * sin(lon * 3e4) * cos(lat * 2e4),
                          -0.0005, 0.0045, rad2deg(5.0 / R), 120, 120)

# ── options ─────────────────────────────────────────────────────────────────
_so(s, f) = scheme_options(s, f)
function _configs(m)
    std = Tuple{String,FlowMethod,NamedTuple,Symbol}[]   # (name, method, options, friction)
    for s in (:recommended, :v02, :legacy)
        push!(std, ("std_$s", StandardFlow(), _so(s, :standard), :none))
    end
    rec = _so(:recommended, :standard); v02 = _so(:v02, :standard); leg = _so(:legacy, :standard)
    append!(std, [
        ("std_rec_obl", StandardFlow(), merge(rec, (open_boundary = :legacy,)), :none),
        ("std_leg_obn", StandardFlow(), merge(leg, (open_boundary = :normal,)), :none),
        ("std_leg_oriented", StandardFlow(), merge(leg, (q_centre_mode = :oriented,)), :none),
        ("std_v02_legacyqc", StandardFlow(), merge(v02, (q_centre_mode = :legacy,)), :none),
        ("std_diamond_cell", StandardFlow(), merge(v02, (face_flux_method = :diamond, momentum_model = :cell,
                                                         q_centre_mode = :oriented)), :none),
        ("std_wlsq_blend", StandardFlow(), merge(leg, (gradient_correction = true, momentum_model = :blend,
                                                       manning_n = 0.045)), :none),
        ("std_damping", StandardFlow(), merge(rec, (momentum_damping = 0.1, momentum_damping_scale = :flow)), :none),
        ("std_friction_column", StandardFlow(), merge(rec, (friction_face = :harmonic,)), :column),
        ("std_friction_raster", StandardFlow(), merge(rec, (friction_face = :harmonic,
                                                            friction_sampling = :harmonic)), :raster),
        ("std_friction_raster_centroid", StandardFlow(), leg, :raster),
        ("swe", SWEFlow(), _so(:recommended, :swe), :none),
        ("swe_normal_o1", SWEFlow(), merge(_so(:recommended, :swe), (open_boundary = :normal, swe_order = 1)), :none),
        ("swe_visc_inflow", SWEFlow(), merge(_so(:recommended, :swe), (swe_viscosity = 0.5, swe_open_inflow = true,
                                                                       friction_face = :harmonic)), :column)])
    if haskey(m.array_vars, "sgs_elev_bins")
        for s in (:recommended, :v02, :legacy)
            push!(std, ("sgs_$s", SGSFlow(), _so(s, :sgs), :none))
        end
        push!(std, ("sgs_rec_oriented", SGSFlow(), merge(_so(:recommended, :sgs),
                                                          (q_centre_theta = 0.9, q_centre_mode = :oriented)), :column))
    end
    return std
end

# the options `assemble_state` takes (no friction raster or its sampling)
const _ASSEMBLE_KEYS = (:manning_n, :q_centre_theta, :q_centre_mode, :gradient_correction,
                        :gradient_correction_alpha, :momentum_model, :face_flux_method, :friction_model,
                        :limiter, :cfl_mode, :eta_filter, :momentum_damping, :momentum_damping_scale,
                        :swe_order, :swe_viscosity, :swe_open_inflow, :open_boundary, :friction_face)
_assemble_opts(o) = NamedTuple(k => o[k] for k in keys(o) if k in _ASSEMBLE_KEYS)

_mesh_in(m, order) = order === :file ? deepcopy(m) : permute_mesh(deepcopy(m), spatial_cell_order(m))

# ── T1 ──────────────────────────────────────────────────────────────────────
const N_STATES = Ref(0)
@testset "T1 — reference vs prepare/assemble ($name, $order order)" for (name, m0) in MESHES,
                                                                     order in (:file, :spatial)
    base = _mesh_in(m0, order)
    # one prepared mesh per mesh and order, reused below
    pm_mesh = deepcopy(base)
    pm = _quiet(() -> prepare_mesh(pm_mesh))
    pm_digest = state_digests(pm; path = "pm")
    # stage C: through a prepared file (both cell orders in one file)
    pfile = joinpath(DIR, "$name.prep.h5")
    key = PREP.PrepKey("sha-$name", 0, "$name.parquet", "digest")
    variant = order === :file ? "file" : "spatial"
    # (layout 2: a file holds its mesh's columns too; these meshes have no
    # file, so a stand-in record — not read here)
    PREP.write_variant(pfile, key, variant, _prepared_record(pm);
                       mesh = Pair{String,Any}["n_cells" => length(base.cells)])
    @test PREP.check(pfile, key, variant) == (true, "valid")
    @test PREP.file_info(pfile)["variants"] == (order === :file ? ["file"] : ["spatial", "file"])
    pm_rt = _prepared_from_record(PREP.read_variant(pfile, variant))
    @test state_digests_unordered(pm_rt; path = "pm") == state_digests_unordered(pm; path = "pm")
    @test pm.n_cells == length(base.cells) && pm.n_edges == length(pm.edge_cell_i)
    @test length(pm.ghost_cell) == length(pm.ghost_nb_in) == length(pm.ghost_nodata)
    @test pm.has_sgs == haskey(base.array_vars, "sgs_elev_bins")
    sgs_inputs = pm.has_sgs ? _quiet(() -> sgs_flow_tables(pm_mesh, pm)) : nothing
    for (cname, method, opts, fric) in _configs(base)
        # siblings: deepcopy re-inserts Dict keys, so a copy of a copy can
        # iterate its adjacency in another order (digests compare that order)
        mesh_r = fric === :column ? _with_friction(base) : deepcopy(base)
        mesh_n = fric === :column ? _with_friction(base) : deepcopy(base)
        kw = fric === :raster ? merge(opts, (friction_raster = FRICTION_TIF,)) : opts
        ref = _quiet(() -> reference_initialise_flow_model(mesh_r, method; kw...))
        new = _quiet(() -> initialise_flow_model(mesh_n, method; kw...))
        dr = state_digests(ref); dn = state_digests(new)
        ok = dr == dn
        ok || @info "$name/$order/$cname: initialise_flow_model differs" digest_diff(dr, dn)
        @test ok
        # the mesh after initialisation (sgs_cell_area, friction columns)
        @test state_digests(mesh_r; path = "mesh") == state_digests(mesh_n; path = "mesh")
        # assemble_state from the shared prepared mesh: the friction column as
        # the run would give it (the raster sampled onto the mesh)
        fr = get(mesh_n.static_vars, "friction", nothing)
        sg = method isa SGSFlow ? (sgs_tables = sgs_inputs[1], sgs_edge_sills = sgs_inputs[2]) : (;)
        asm = _quiet(() -> assemble_state(pm, method; _assemble_opts(opts)..., friction = fr, sg...))
        da = state_digests(asm)
        oka = dr == da
        oka || @info "$name/$order/$cname: assemble_state differs" digest_diff(dr, da)
        @test oka
        # … and from the prepared mesh read back from its file
        drr = state_digests_unordered(ref)
        dar = state_digests_unordered(_quiet(() -> assemble_state(pm_rt, method; _assemble_opts(opts)...,
                                                                  friction = fr, sg...)))
        okr = drr == dar
        okr || @info "$name/$order/$cname: assemble_state of the prepared file differs" digest_diff(drr, dar)
        @test okr
        N_STATES[] += 1
    end
    @test state_digests(pm; path = "pm") == pm_digest       # assembling left it as it was
    # the prepared mesh's own cells are the state's (sanity)
    st = _quiet(() -> assemble_state(pm))
    @test st.cell_ids == pm.cell_ids && st.adj_matrix == pm.adj_matrix && st.adj_matrix !== pm.adj_matrix
end
@info "T1: $(N_STATES[]) states compared"

# ── T2 ──────────────────────────────────────────────────────────────────────
@testset "T2 — the changed builders as callers use them ($name)" for (name, m) in MESHES
    st   = _quiet(() -> initialise_flow_model(deepcopy(m), StandardFlow()))
    ids  = st.cell_ids; n = length(ids)
    id_idx = Dict(ids[i] => i for i in 1:n)
    adj  = st.adjacency; elev = st.elevation; areas = st.cell_area
    # sills: bed rule, none, and an SGS-like matrix by slot (NaN entries: fallback)
    rng = MersenneTwister(5)
    sm  = [rand(rng) < 0.1 ? NaN : rand(rng) for _ in 1:st.max_neighbours + 1, _ in 1:n]
    for (sill, z) in ((nothing, elev), (nothing, nothing), (sm, elev), (sm[1:end-2, :], elev))
        a = _quiet(() -> _build_edge_list(m.cells, id_idx, adj, areas, sill, z))
        b = _quiet(() -> _ref_build_edge_list(m.cells, id_idx, adj, areas, sill, z))
        @test state_digests(a) == state_digests(b)
    end
    tables = haskey(m.array_vars, "sgs_elev_bins") ? [A5Grid.sgs_table(m, i) for i in 1:n] : SGSTable[]
    nds = get(m.static_vars, "nodata_sides", nothing)
    for tb in unique([SGSTable[], tables]), inward in (true, false)
        a = _quiet(() -> _build_ghost_edges(m.cells, adj, id_idx, st.edges, elev, tb, st.max_neighbours,
                                            ZeroGradient; inward, nodata_sides = nds))
        b = _quiet(() -> _ref_build_ghost_edges(m.cells, adj, id_idx, st.edges, elev, tb, st.max_neighbours,
                                                ZeroGradient; inward, nodata_sides = nds))
        @test state_digests(a) == state_digests(b)
    end
    for (o, v) in ((2, 0.0), (1, 0.3))
        @test state_digests(_quiet(() -> _build_swe_work(m, st; order = o, visc_ce = v))) ==
              state_digests(_quiet(() -> _ref_build_swe_work(m, st; order = o, visc_ce = v)))
    end
    @test cell_manning_n(_with_friction(m), 0.035) == _ref_cell_manning_n(_with_friction(m), 0.035)
end

# ── T3 ──────────────────────────────────────────────────────────────────────
@testset "T3 — what assemble_state refuses" begin
    m  = deepcopy(MESHES[1][2])
    pm = _quiet(() -> prepare_mesh(m; diamond = false, swe = false))
    @test pm.diamond_table === nothing && !pm.has_swe && !pm.has_sgs
    @test_throws ErrorException assemble_state(pm, StandardFlow(); face_flux_method = :diamond)
    @test_throws ErrorException assemble_state(pm, SWEFlow())
    @test_throws ErrorException _quiet(() -> assemble_state(pm, SGSFlow()))
    @test_throws ArgumentError assemble_state(pm; limiter = :nope)
    @test_throws ArgumentError assemble_state(pm; open_boundary = :nope)
    @test_throws ArgumentError assemble_state(pm; face_flux_method = :nope)
    @test_throws ArgumentError assemble_state(pm, SWEFlow(); swe_order = 3)
    @test_throws ArgumentError initialise_flow_model(deepcopy(m); face_flux_method = :nope)
    @test_throws ErrorException _quiet(() -> initialise_flow_model(deepcopy(m), SGSFlow()))
    # an SGS mesh prepared and assembled for standard flow: no SGS in the state
    ms = deepcopy(MESHES[end][2])
    pms = _quiet(() -> prepare_mesh(ms; diamond = false, swe = false))
    st = _quiet(() -> assemble_state(pms))
    @test pms.has_sgs && isempty(st.sgs_tables) && all(g -> g.slot == 0 && !g.is_Q_flux, st.ghost_edges)
end
