# test/test_friction.jl — Manning's n per cell and per face (0.12.0)
#
#   F1  Wilson & Atkinson (2007) eq. 5 on hand-made cases: a cell half over
#       n = 0.02 and half over n = 0.1 gets 1/(0.5/0.02 + 0.5/0.1) = 1/30;
#       nodata, NaN and n ≤ 0 pixels drop out of the sum and the area; a
#       partly covered cell averages over its covered part; a cell with no
#       valid pixel falls back to --manning-n; a cell over one value gets it
#       exactly
#   F2  --friction-sampling centroid reproduces the old sampling
#       (sample_dem_centroid!) bit for bit; an ESRI ASCII grid without a CRS
#       needs --friction-epsg for harmonic sampling
#   F3  mesh families (Cartesian, hexagons, right triangles, Voronoi, A5):
#       eq. 5 from the exact overlap weights, between the extremes, below the
#       arithmetic mean, exact on a uniform raster
#   F4  the face rule: _face_n_harmonic passes n through exactly; with
#       uniform n, --friction-face harmonic and legacy give bit-identical runs
#       (standard, SGS, SWE with eddy viscosity; CPU and KADevice, Float64 and
#       Float32); with varying n, legacy == the frozen reference steps
#       (min / mean) and harmonic differs; CPU == KADevice for harmonic
#   F5  the CLI: /mesh/manning_n is the n each cell used (file order, after
#       the fallback); the mesh-generation round trip (friction column and
#       its source saved, then used, and --friction replacing it); --rerun
#       reproduces the run; a file from before 0.12.0 reruns with the legacy
#       rules
#
#   FLOODA5_NO_VIS=1 julia --project=. test/test_friction.jl

ENV["FLOODMODEL_INCLUDE_ONLY"] = "1"
include(joinpath(@__DIR__, "..", "FloodModel.jl"))
ENV["FLOODMODEL_INCLUDE_ONLY"] = ""

# the frozen reference steps have the SGS flow-path geometry of 0.7.0–0.14.x
# (each cell at its own level): compare the live step in that mode (0.15.0)
SGS_PATH_LEVEL[] = :cell

using Test, HDF5, Logging, ArchGDAL, JSON3

_quiet(f) = with_logger(f, SimpleLogger(stderr, Logging.Error))
const DIR = mktempdir()
_run(args) = with_logger(NullLogger()) do
    redirect_stdout(devnull) do
        main(copy(args))
    end
end
_same_results(a, b) = FO.frame_times(a) == FO.frame_times(b) &&
    all(v -> isequal(FO.read_var(a, v), FO.read_var(b, v)), FO.frame_vars(a))

function write_tif(path, z, gt; epsg = 4326, nodata = nothing)
    ArchGDAL.create(path; driver = ArchGDAL.getdriver("GTiff"), width = size(z, 1), height = size(z, 2),
                    nbands = 1, dtype = Float64) do ds
        ArchGDAL.setgeotransform!(ds, Float64.(gt))
        epsg === nothing || ArchGDAL.setproj!(ds, ArchGDAL.toWKT(ArchGDAL.importEPSG(epsg)))
        nodata === nothing || ArchGDAL.setnodatavalue!(ArchGDAL.getband(ds, 1), nodata)
        ArchGDAL.write!(ds, z, 1)
    end
    return path
end

# ── a lon/lat Cartesian grid of 20 m cells and a raster of half-cell pixels ───
const LON0, LAT0 = 0.0, 0.0
const M = _quiet(() -> generate_cartesian_mesh_bounds(LON0, LAT0, 0.0018, 0.0018, 20.0))
const NC = round(Int, sqrt(length(M.cells)))
@assert NC^2 == length(M.cells)
const DLON = M.cells[1].boundary[2][1] - M.cells[1].boundary[1][1]
const DLAT = M.cells[1].boundary[3][2] - M.cells[1].boundary[2][2]
cell_rc(c) = (round(Int, (c.center_lat - LAT0) / DLAT - 0.5), round(Int, (c.center_lon - LON0) / DLON - 0.5))
const ND = -9999.0
const NX, NY = 2NC - 1, 2NC                     # one pixel column short of the mesh in the east
const GT = [LON0, DLON / 2, 0.0, LAT0 + NC * DLAT, 0.0, -DLAT / 2]
# pixel (c, r), 0-based from the north-west → the cell (row from the south, column) and its quarter
function n_pixel(c, r)
    cc = c ÷ 2; rr = NC - 1 - r ÷ 2
    q = (c % 2, r % 2)                          # (east half, south half)
    (rr, cc) == (0, 0) && return ND             # no valid pixel → --manning-n
    (rr, cc) == (1, 1) && q[1] == 0 && return ND  # west half nodata → the east half's 0.1
    if (rr, cc) == (2, 2)                       # 0.02, 0.1, 0.05 and one n ≤ 0
        return q == (0, 0) ? 0.02 : q == (1, 0) ? 0.1 : q == (0, 1) ? 0.05 : -1.0
    end
    (rr, cc) == (3, 3) && q == (1, 1) && return NaN
    (rr, cc) == (4, 4) && return 0.045          # one value: exactly it
    return q[1] == 0 ? 0.02 : 0.1               # west half 0.02, east half 0.1
end
const NBAND = [n_pixel(c, r) for c in 0:(NX - 1), r in 0:(NY - 1)]
const TIF = write_tif(joinpath(DIR, "n.tif"), NBAND, GT; nodata = ND)
const N_GLOBAL = 0.035

function expected_n(rr, cc)
    (rr, cc) == (0, 0) && return NaN
    (rr, cc) == (1, 1) && return 0.1
    (rr, cc) == (2, 2) && return 0.75 / (0.25 / 0.02 + 0.25 / 0.1 + 0.25 / 0.05)   # 0.0375
    (rr, cc) == (3, 3) && return 0.75 / (0.5 / 0.02 + 0.25 / 0.1)                   # NaN pixel out
    (rr, cc) == (4, 4) && return 0.045
    cc == NC - 1 && return 0.02                 # the east half outside the raster
    return 1 / (0.5 / 0.02 + 0.5 / 0.1)         # 1/30
end

@testset "F1 — eq. 5 on hand-made cases" begin
    n = _quiet(() -> friction_cells(M, TIF))
    for (i, c) in enumerate(M.cells)
        rr, cc = cell_rc(c)
        e = expected_n(rr, cc)
        isnan(e) ? (@test isnan(n[i])) : (@test n[i] ≈ e rtol = 1e-9)
    end
    @test count(isnan, n) == 1
    i44 = findfirst(c -> cell_rc(c) == (4, 4), M.cells)
    @test n[i44] == 0.045                       # exact on one value
    # the n each cell uses: the fallback where there is none
    m = deepcopy(M)
    _quiet(() -> sample_friction!(m, TIF))
    nv = cell_manning_n(m, N_GLOBAL)
    @test nv[findfirst(c -> cell_rc(c) == (0, 0), M.cells)] == N_GLOBAL
    @test isequal(m.static_vars["friction"], n)
    @test m.meta["friction_source"] == "n.tif" && m.meta["friction_sampling"] == "harmonic"
    # the flow state takes it
    s = _quiet(() -> initialise_flow_model(deepcopy(M), StandardFlow(); manning_n = N_GLOBAL,
                                           friction_raster = TIF, friction_sampling = :harmonic))
    @test s.manning_n == nv
    # the harmonic mean of the weights' raster directly
    W = _quiet(() -> raster_cell_weights(M, TIF))
    @test isequal(cell_harmonic_means(W, NBAND; nodata = ND), n)
end

@testset "F2 — centroid sampling as before; a raster without a CRS" begin
    old = _quiet(() -> sample_dem_centroid!(deepcopy(M), FileDEM(TIF); var_name = "friction")).static_vars["friction"]
    new = _quiet(() -> friction_cells(M, TIF; sampling = :centroid))
    @test isequal(reinterpret(UInt64, new), reinterpret(UInt64, old))      # bit for bit, NaNs included
    s_old = let m = deepcopy(M)                  # the n before 0.12.0: sampled, then the fallback
        fr = _quiet(() -> sample_dem_centroid!(m, FileDEM(TIF); var_name = "friction")).static_vars["friction"]
        [isfinite(v) && v > 0 ? v : N_GLOBAL for v in fr]
    end
    s = _quiet(() -> initialise_flow_model(deepcopy(M), StandardFlow(); manning_n = N_GLOBAL, friction_raster = TIF))
    @test s.manning_n == s_old                   # initialise_flow_model's default: centroid
    # ESRI ASCII grid, no .prj: harmonic needs the EPSG code
    asc = joinpath(DIR, "n.asc")
    open(asc, "w") do io
        println(io, "ncols $NX\nnrows $NY\nxllcorner $(GT[1])\nyllcorner $(GT[4] + NY * GT[6])")
        println(io, "dx $(GT[2])\ndy $(-GT[6])\nNODATA_value $(ND)")
        for r in 0:(NY - 1)                      # (the NaN pixel as nodata: it drops out either way)
            println(io, join((repr(isnan(v) ? ND : v) for v in NBAND[:, r + 1]), " "))
        end
    end
    err = try _quiet(() -> friction_cells(M, asc)); "" catch e; sprint(showerror, e) end
    @test occursin("no coordinate reference system", err) && occursin("--friction-epsg", err)
    n_asc = _quiet(() -> friction_cells(M, asc; epsg = 4326))
    n_tif = _quiet(() -> friction_cells(M, TIF))
    @test isequal(isnan.(n_asc), isnan.(n_tif))
    @test isapprox(n_asc, n_tif; rtol = 1e-6, nans = true)    # (GDAL reads ASCII grids as Float32)
end

# ── mesh families ────────────────────────────────────────────────────────────
A5Grid._find_python()
const GEN = joinpath(@__DIR__, "..", "mesh", "mesh_families.py")
function family(name, args...)
    out = joinpath(DIR, "$name.parquet")
    run(pipeline(Cmd([A5Grid.PYTHON_CMD[], GEN, args..., "--bbox", "0.0,0.0,0.004,0.004", "--out", out]);
                 stdout = devnull))
    return _quiet(() -> load_mesh_geoparquet(out))
end
const AOI = """{"type":"Feature","properties":{},"geometry":{"type":"Polygon",
  "coordinates":[[[0.0005,0.0005],[0.0035,0.0005],[0.0035,0.0035],[0.0005,0.0035],[0.0005,0.0005]]]}}"""
const FAMILIES = [("Cartesian", _quiet(() -> generate_cartesian_mesh_bounds(0.0, 0.0, 0.004, 0.004, 25.0))),
                  ("hexagons", family("hex", "hex", "--dx", "30")),
                  ("right triangles", family("tri", "tri-right", "--dx", "40")),
                  ("Voronoi", family("vor", "voronoi", "--dx", "40", "--jitter", "0.3", "--lloyd", "3")),
                  ("A5", _quiet(() -> A5Grid.mesh_for_aoi(AOI, 17)))]

@testset "F3 — eq. 5 on any mesh ($name)" for (name, mesh) in FAMILIES
    px = 0.004 / 61                               # pixels unrelated to the cells
    nx = ny = 62
    gt = [-px / 2, px, 0.0, 0.004 + px / 2, 0.0, -px]
    band = [0.02 + 0.08 * (0.5 + 0.5 * sin(0.9 * c) * cos(0.6 * r)) for c in 0:(nx - 1), r in 0:(ny - 1)]
    tif = write_tif(joinpath(DIR, "f3.tif"), band, gt)
    n = _quiet(() -> friction_cells(mesh, tif))
    W = _quiet(() -> raster_cell_weights(mesh, tif))
    for i in eachindex(n)
        k = W.ptr[i]:(W.ptr[i + 1] - 1)
        @test n[i] ≈ sum(W.w[k]) / sum(W.w[k] ./ band[W.pix[k]]) rtol = 1e-12
        @test minimum(band[W.pix[k]]) * (1 - 1e-12) <= n[i] <= maximum(band[W.pix[k]]) * (1 + 1e-12)
    end
    avg = cell_integrals(W, band) ./ (W.cell_area .- W.outside_area)   # over the covered part
    @test all(n .<= avg .* (1 + 1e-12))           # harmonic ≤ arithmetic
    @test count(n .< avg .* (1 - 1e-6)) > 0
    # a uniform raster: exactly its value
    tif_u = write_tif(joinpath(DIR, "f3u.tif"), fill(0.045, nx, ny), gt)
    @test all(==(0.045), _quiet(() -> friction_cells(mesh, tif_u)))
end

# ── the face rule ────────────────────────────────────────────────────────────
@testset "F4a — the harmonic face n" begin
    @test _face_n_harmonic(0.02, 0.1) ≈ 1 / 30 rtol = 1e-15
    @test _face_n_harmonic(0.02, 0.1) == _face_n_harmonic(0.1, 0.02)
    # pass-through where 2/(2/n) is not n
    bad = [x for x in 0.01:0.0001:0.2 if 2 / (1 / x + 1 / x) != x]
    @test !isempty(bad)
    @test all(x -> _face_n_harmonic(x, x) === x, bad)
    @test _face_n_harmonic(0.03f0, 0.03f0) === 0.03f0
    @test _face_n_harmonic(0.02f0, 0.1f0) isa Float32
    @test _face_n_std(false, 0.02, 0.1) == 0.02 && _face_n_mean(false, 0.02, 0.1) == 0.5 * (0.02 + 0.1)
end

const KACPU = KADevice(KernelAbstractions.CPU())
const KA32 = KADevice(KernelAbstractions.CPU(); precision = Float32)
const MC = _quiet(() -> generate_cartesian_mesh_bounds(0.0, 0.0, 30.5 * rad2deg(25.0 / A5Grid._EARTH_R),
                                                      30.5 * rad2deg(25.0 / A5Grid._EARTH_R), 25.0; lat_ref = 0.0))
_xn(m) = (x = [c.center_lon for c in m.cells]; y = [c.center_lat for c in m.cells];
          ((x .- minimum(x)) ./ (maximum(x) - minimum(x)), (y .- minimum(y)) ./ (maximum(y) - minimum(y))))

# a sloping bed with a bump, water in the lower half, a point source upslope
# (as test/test_backend.jl); `vary`: n from 0.02 to 0.1 in patches
function fstate(method, face; vary = false, kw...)
    m = deepcopy(MC); xm, ym = _xn(m)
    m.static_vars["elevation"] = 2.0 .* (1 .- xm) .+ 0.5 .* exp.(-((xm .- 0.4) .^ 2 .+ (ym .- 0.5) .^ 2) ./ 0.01)
    m0 = method isa SGSFlow ? StandardFlow() : method
    s = _quiet(() -> initialise_flow_model(m, m0; manning_n = 0.03, friction_face = face, kw...))
    vary && (s.manning_n .= 0.02 .+ 0.08 .* (sin.(9 .* xm) .* cos.(7 .* ym) .> 0) .+ 0.01 .* xm)
    fill!(s.ghost_cell_bc, ZeroGradient)
    s.volume .= max.(1.0 .- s.elevation, 0.0) .* s.cell_area
    s.water_depth .= s.volume ./ s.cell_area
    if method isa SGSFlow                          # synthetic prismatic tables (test_backend.jl)
        nb = 8; nsl = s.max_neighbours
        s.sgs_tables = [begin
            z = s.elevation[i]; A = s.cell_area[i]
            eb = collect(range(z, z + 2.0; length = nb))
            SGSTable(eb, A .* (eb .- z) .* (1 .+ 0.1 .* (eb .- z)), fill(A, nb), A, z, z + 2.0,
                     repeat(10.0 .* (eb .- z) .+ 0.5, 1, nsl), repeat(10.0 .+ 2.0 .* (eb .- z), 1, nsl))
        end for i in eachindex(s.cell_ids)]
    end
    k = argmin(abs.(xm .- 0.8) .+ abs.(ym .- 0.5))
    src = InjectionPoint(k, s.cell_ids[k], 5.0, m.cells[k].center_lon, m.cells[k].center_lat)
    return m, s, src
end
function frun!(m, s, src, method, backend; T = 200.0)
    _quiet(() -> run_simulation!(s, m, T, 10.0, nothing, :none; method = method, rainfall_rate = 20e-3 / 3600,
                                 all_sources = AbstractSource[src], backend = backend,
                                 courant = method isa SGSFlow ? 0.5 : 0.7))
    return s
end
same_state(a, b) = a.volume == b.volume && a.qvec_u == b.qvec_u && a.qvec_v == b.qvec_v &&
                   a.edges.flux == b.edges.flux && a.edges.flux_Q == b.edges.flux_Q &&
                   a.vol_removed == b.vol_removed

const CASES = [("standard", StandardFlow(), scheme_options(:recommended, :standard)),
               ("SGS", SGSFlow(), scheme_options(:recommended, :sgs)),
               ("SWE (C_E 0.3)", SWEFlow(), (; swe_viscosity = 0.3))]

# (Float32 on the device: standard flow and SWE only)
const F4B = [(lab, method, kw, bname, be) for (lab, method, kw) in CASES
             for (bname, be) in (("CPU", CPUThreads()), ("KADevice", KACPU), ("KADevice Float32", KA32))
             if !(method isa SGSFlow && be === KA32)]
@testset "F4b — uniform n: harmonic == legacy, bit for bit ($lab, $bname)" for (lab, method, kw, bname, be) in F4B
    m, a, src = fstate(method, :harmonic; kw...)
    _, b, _ = fstate(method, :legacy; kw...)
    @test a.friction_face === :harmonic && b.friction_face === :legacy
    frun!(m, a, src, method, be); frun!(m, b, src, method, be)
    @test a.vol_removed > 0.0
    @test same_state(a, b)
end

@testset "F4c — varying n: legacy == the frozen reference, harmonic differs ($lab)" for (lab, method, kw) in (
        ("standard", StandardFlow(), scheme_options(:v02, :standard)), ("SGS", SGSFlow(), scheme_options(:v02, :sgs)))
    sgs = method isa SGSFlow
    _, a, _ = fstate(method, :legacy; vary = true, kw...)
    _, b, _ = fstate(method, :legacy; vary = true, kw...)
    _, c, _ = fstate(method, :harmonic; vary = true, kw...)
    for s in (a, b, c)                            # a surface out of level, as test_wp4_stage2.jl
        s.water_depth .+= 0.02 .* (eachindex(s.volume) .% 5 .== 0)
        s.volume .= s.water_depth .* s.cell_area
    end
    @test length(unique(a.manning_n)) > 10
    for k in 1:60
        dt = 0.8 + 0.05 * (k % 5)
        sgs ? step_sgs!(a, dt) : step_standard!(a, dt)
        sgs ? step_sgs_reference!(b, dt) : step_standard_reference!(b, dt)
        sgs ? step_sgs!(c, dt) : step_standard!(c, dt)
    end
    @test sum(abs, a.edges.flux) + sum(abs, a.edges.flux_Q) > 0
    @test a.volume == b.volume && a.edges.flux == b.edges.flux && a.edges.flux_Q == b.edges.flux_Q
    @test a.qvec_u == b.qvec_u && a.vol_removed == b.vol_removed
    @test a.volume != c.volume
end

@testset "F4d — varying n: the face rule moves the results (SWE: the eddy viscosity); CPU == KADevice ($lab)" for (lab, method, kw) in CASES
    m, a, src = fstate(method, :harmonic; vary = true, kw...)
    _, b, _ = fstate(method, :harmonic; vary = true, kw...)
    _, c, _ = fstate(method, :legacy; vary = true, kw...)
    frun!(m, a, src, method, CPUThreads()); frun!(m, b, src, method, KACPU); frun!(m, c, src, method, CPUThreads())
    @test same_state(a, b)
    @test a.volume != c.volume
end

# ── the command line ────────────────────────────────────────────────────────
const MESH = joinpath(DIR, "grid.parquet")
let m = deepcopy(M)
    xm, _ = _xn(m)
    m.static_vars["elevation"] = 1.0 .* (1 .- xm)
    save_mesh_geoparquet(m, MESH)
end
run_args(out; extra = String[]) = ["--meshload", MESH, "--rainfall", "50", "--manning-n", string(N_GLOBAL),
                                   "--sim-duration", "300", "--output", out, "--output-interval", "100", extra...]

@testset "F5a — /mesh/manning_n is the n used; --rerun" begin
    p = joinpath(DIR, "f5a.h5")
    _run(run_args(p; extra = ["--friction", TIF]))
    n_used = cell_manning_n(_quiet(() -> sample_friction!(deepcopy(M), TIF)), N_GLOBAL)
    @test FO.manning_n(p) == n_used               # file order (the run used spatial order)
    @test FO.read_var(p, "manning_n") == reshape(n_used, :, 1)
    @test "manning_n" in FO.mesh_vars(p) && "friction" in FO.mesh_vars(p)
    @test isequal(FO.read_mesh_var(p, "friction"), _quiet(() -> friction_cells(M, TIF)))
    o = FO.run_info(p)["options"]
    @test o["friction_sampling"] == "harmonic" && o["friction_face"] == "harmonic"
    # the face rule matters here: legacy differs
    q = joinpath(DIR, "f5a_legacy.h5")
    _run(run_args(q; extra = ["--friction", TIF, "--friction-face", "legacy"]))
    @test FO.manning_n(q) == n_used
    @test FO.read_var(p, "volume") != FO.read_var(q, "volume")
    # centroid: the old n
    r = joinpath(DIR, "f5a_centroid.h5")
    _run(run_args(r; extra = ["--friction", TIF, "--friction-sampling", "centroid"]))
    old = _quiet(() -> sample_dem_centroid!(deepcopy(M), FileDEM(TIF); var_name = "friction")).static_vars["friction"]
    @test FO.manning_n(r) == [isfinite(v) && v > 0 ? v : N_GLOBAL for v in old]
    # uniform n: written too
    u = joinpath(DIR, "f5a_uniform.h5")
    _run(run_args(u))
    @test FO.manning_n(u) == fill(N_GLOBAL, NC^2)
    # --rerun reproduces it, the raster from the file
    R = joinpath(DIR, "f5a_rerun.h5")
    mv(TIF, TIF * ".away")
    try
        _run(["--rerun", p, "--output", R])
    finally
        mv(TIF * ".away", TIF)
    end
    @test _same_results(p, R) && FO.manning_n(R) == FO.manning_n(p)
end

@testset "F5b — a file from before 0.12.0 reruns with the legacy rules" begin
    p = joinpath(DIR, "f5b.h5")
    _run(run_args(p; extra = ["--friction", TIF]))
    h5open(p, "r+") do f
        o = JSON3.read(read(f["run/options"]), Dict{String,Any})
        delete!(o, "friction_face"); delete!(o, "friction_sampling"); delete!(o, "friction_epsg")
        delete_object(f, "run/options")
        f["run/options"] = JSON3.write(o)
    end
    argv = FO.rerun_argv(p; output = joinpath(DIR, "f5b_rerun.h5"))
    i = findfirst(==("--friction-face"), argv)
    @test i !== nothing && argv[i + 1] == "legacy"
    j = findfirst(==("--friction-sampling"), argv)
    @test j !== nothing && argv[j + 1] == "centroid"
    # a current file: nothing pinned
    q = joinpath(DIR, "f5a.h5")
    @test !("--friction-face" in FO.rerun_argv(q; output = joinpath(DIR, "x.h5")))
end

@testset "F5c — friction saved into the mesh at generation, then used" begin
    aoi = joinpath(DIR, "aoi.geojson")
    e = NC * DLON
    write(aoi, """{"type":"FeatureCollection","features":[{"type":"Feature","properties":{},
      "geometry":{"type":"Polygon","coordinates":[[[0.0,0.0],[$e,0.0],[$e,$e],[0.0,$e],[0.0,0.0]]]}}]}""")
    mout = joinpath(DIR, "gen.parquet")
    _run(["--meshgen-cartesian", aoi, "--dx", "20", "--friction", TIF, "--mesh-only", "--meshout", mout])
    g = _quiet(() -> load_mesh_geoparquet(mout))
    @test haskey(g.static_vars, "friction")
    @test isequal(g.static_vars["friction"], _quiet(() -> friction_cells(g, TIF)))
    @test g.meta["friction_source"] == "n.tif" && g.meta["friction_sampling"] == "harmonic"
    # a run on it, without --friction: the mesh's column
    p = joinpath(DIR, "f5c.h5")
    _run(["--meshload", mout, "--rainfall", "50", "--manning-n", "0.05", "--sim-duration", "120",
          "--output", p, "--output-interval", "60"])
    @test FO.manning_n(p) == cell_manning_n(g, 0.05)
    @test FO.mesh_info(p)["friction_source"] == "n.tif"
    # --friction replaces it (a uniform raster)
    tif_u = write_tif(joinpath(DIR, "u.tif"), fill(0.07, NX, NY), GT)
    q = joinpath(DIR, "f5c_u.h5")
    _run(["--meshload", mout, "--rainfall", "50", "--manning-n", "0.05", "--friction", tif_u,
          "--sim-duration", "120", "--output", q, "--output-interval", "60"])
    nq = FO.manning_n(q)
    @test count(==(0.07), nq) == count(isfinite, _quiet(() -> friction_cells(g, tif_u)))
    @test all(v -> v == 0.07 || v == 0.05, nq)
    @test FO.mesh_info(q)["friction_source"] == "u.tif"
    # the mesh file itself is not changed by a run that loads it
    @test isequal(_quiet(() -> load_mesh_geoparquet(mout)).static_vars["friction"], g.static_vars["friction"])
end

println("\nFriction tests complete.")
