# test/test_start_depth.jl — the initial water depth from a raster (--start-depth)
#
#   S1  standard flow, a lake at rest over a stepped bed from a depth raster
#       (GeoTIFF, lon/lat) one pixel wider than the mesh, with one NaN-bed
#       cell: the start volume is what the raster holds over the mesh less
#       what falls on the NaN cell (reported); the lake stays at rest; the
#       mass balance closes including the initial volume; the output holds
#       the initial state (/initial, FO.read_initial / read_var "initial_…"),
#       a frame at t = 0 and first flooding at t = 0; --rerun reproduces it
#   S2  SWE and the KernelAbstractions device backend (Float64 and Float32)
#       start from the same state and stay at rest
#   S3  an ESRI ASCII grid without a CRS: refused without --start-depth-epsg,
#       the same start as the GeoTIFF with it
#   S4  SGS: the volume is the raster's, the depth through the level–volume
#       table (a still level close to the raster's), the mass balance closes
#   S5  without the flag: no /initial, no frame at t = 0, vol_initial_m3 = 0
#
#   FLOODA5_NO_VIS=1 julia --project=. test/test_start_depth.jl

ENV["FLOODA5_NO_VIS"] = "1"
include(joinpath(@__DIR__, "..", "FloodModel.jl"))
using Test, HDF5, Logging, ArchGDAL

const DIR = mktempdir()
_run(args) = with_logger(NullLogger()) do
    redirect_stdout(devnull) do
        main(copy(args))
    end
end
_same_results(a, b) = FO.frame_times(a) == FO.frame_times(b) &&
    all(v -> isequal(FO.read_var(a, v), FO.read_var(b, v)), FO.frame_vars(a))

# ── the mesh: a lon/lat Cartesian grid of 20 m cells, a stepped bed, one NaN cell
const LON0, LAT0 = 0.0, 0.0
const M = with_logger(NullLogger()) do
    generate_cartesian_mesh_bounds(LON0, LAT0, 0.0018, 0.0018, 20.0)
end
const NC = round(Int, sqrt(length(M.cells)))                  # NC × NC cells
@assert NC^2 == length(M.cells)
const DLON = M.cells[1].boundary[2][1] - M.cells[1].boundary[1][1]
const DLAT = M.cells[1].boundary[3][2] - M.cells[1].boundary[2][2]
const ETA = 2.0                                               # the lake's level
zbed(r, c) = 0.25 * (c % 3) + 0.1 * r                         # cell row r (south = 0), column c
const NAN_CELL = (3, 4)
const Z = [((r, c) == NAN_CELL ? NaN : zbed(r, c)) for r in 0:(NC - 1) for c in 0:(NC - 1)]   # idx = r·NC + c + 1
M.static_vars["elevation"] = Z
const MESH = joinpath(DIR, "lake.parquet")
save_mesh_geoparquet(M, MESH)

# ── the depth raster: pixels of half a cell, one pixel beyond the mesh on every side
const PX, PY = DLON / 2, DLAT / 2
const NX, NY = 2NC + 2, 2NC + 2
const GT = [LON0 - PX, PX, 0.0, LAT0 + NC * DLAT + PY, 0.0, -PY]
function depth_at(c, r)                                       # pixel (c, r), 0-based from the north-west
    lon = GT[1] + (c + 0.5) * PX; lat = GT[4] - (r + 0.5) * PY
    cc = floor(Int, (lon - LON0) / DLON); rr = floor(Int, (lat - LAT0) / DLAT)
    (0 <= cc < NC && 0 <= rr < NC) || return 0.37             # outside the mesh: 0.37 m
    (rr, cc) == NAN_CELL && return 1.37
    return ETA - zbed(rr, cc)
end
const D = [depth_at(c, r) for c in 0:(NX - 1), r in 0:(NY - 1)]
const PIXA = [A5Grid._EARTH_R^2 * deg2rad(PX) * abs(sind(GT[4] - r * PY) - sind(GT[4] - (r + 1) * PY))
              for c in 0:(NX - 1), r in 0:(NY - 1)]           # spherical pixel areas
const VOL_RASTER = sum(D .* PIXA)
const VOL_OUT = sum(PIXA[D .== 0.37]) * 0.37
const VOL_NAN = sum(PIXA[D .== 1.37]) * 1.37
const TIF = joinpath(DIR, "depth.tif")
ArchGDAL.create(TIF; driver = ArchGDAL.getdriver("GTiff"), width = NX, height = NY, nbands = 1,
                dtype = Float64) do ds
    ArchGDAL.setgeotransform!(ds, GT)
    ArchGDAL.setproj!(ds, ArchGDAL.toWKT(ArchGDAL.importEPSG(4326)))
    ArchGDAL.write!(ds, D, 1)
end

lake_args(out; flow = "standard", extra = String[]) = ["--meshload", MESH, "--flow-model", flow, "--closed-boundaries",
                                     "--start-depth", TIF, "--sim-duration", "300", "--output", out,
                                     "--output-interval", "100", extra...]
level(p, k) = FO.cell_table(p).elevation .+ FO.read_frame(p, "water_depth", k)

const S1 = joinpath(DIR, "s1.h5")
@testset "S1 — standard flow: a lake at rest from a depth raster" begin
    _run(lake_args(S1))
    ok = isfinite.(Z)
    # the initial state
    V0 = FO.read_initial(S1, "volume")
    @test length(V0) == NC^2 && V0[.!ok] == [0.0]
    @test FO.read_var(S1, "initial_volume") == reshape(V0, :, 1)
    @test FO.read_initial(S1, "water_depth") == FO.read_var(S1, "initial_water_depth")[:, 1]
    info = FO.initial_info(S1)
    @test info["vol_raster_m3"] ≈ VOL_RASTER rtol = 1e-12
    @test info["vol_outside_mesh_m3"] ≈ VOL_OUT rtol = 1e-9
    @test info["vol_dropped_m3"] ≈ VOL_NAN rtol = 1e-12
    @test info["n_dropped_cells"] == 1
    @test info["vol_initial_m3"] ≈ VOL_RASTER - VOL_OUT - VOL_NAN rtol = 1e-12
    @test sum(V0) ≈ info["vol_initial_m3"] rtol = 1e-13   # the model sums in its cell order, the file is in file order
    @test FO.run_info(S1)["initial"]["vol_initial_m3"] == info["vol_initial_m3"]
    # depth = V/A: the lake's level everywhere (cell areas: spherical vs the model's)
    @test maximum(abs.(level(S1, 1)[ok] .- ETA)) < 1e-6
    # a frame at t = 0 holds it
    t = FO.frame_times(S1)
    @test t[1] == 0.0 && t[end] == 300.0
    @test FO.read_frame(S1, "volume", 1) == V0
    # the lake stays at rest
    @test maximum(abs.(level(S1, length(t))[ok] .- ETA)) < 1e-6
    @test maximum(abs.(FO.read_frame(S1, "velocity")[ok])) < 1e-5
    # the mass balance closes, counting the initial volume
    s = FO.run_info(S1)["summary"]
    @test s["vol_initial_m3"] == info["vol_initial_m3"] && s["vol_added_m3"] == 0.0
    @test abs(s["mass_balance_error_m3"]) < 1e-9 * s["vol_initial_m3"]
    @test abs(s["conservation_error_m3"]) < 1e-9 * s["vol_initial_m3"]
    @test s["vol_domain_m3"] ≈ sum(FO.read_frame(S1, "volume")) rtol = 1e-12
    # statistics: wet from the start, flooded from t = 0
    st, _ = FO.read_statistics(S1)
    @test all(st["time_first_flooded"][ok] .== 0)
    @test all(isnan, st["time_first_flooded"][.!ok])
    # the run record: the raster is an input, embedded; --rerun reproduces the run
    ri = FO.run_info(S1)
    @test ri["options"]["start_depth"] == TIF
    @test any(i -> i["flag"] == "--start-depth" && i["embedded"], ri["inputs"])
    R1 = joinpath(DIR, "s1_rerun.h5")
    mv(TIF, TIF * ".away")
    try
        _run(["--rerun", S1, "--output", R1])
    finally
        mv(TIF * ".away", TIF)
    end
    @test _same_results(S1, R1)
    @test FO.read_initial(R1) == V0
end

@testset "S2 — SWE and the device backend start from the same state ($(name))" for (name, extra) in (
        ("swe", String[]),
        ("ka_cpu Float64", ["--backend", "ka_cpu"]),
        ("ka_cpu Float32", ["--backend", "ka_cpu", "--precision", "float32"]))
    p = joinpath(DIR, "s2_$(replace(name, ' ' => '_')).h5")
    _run(lake_args(p; flow = name == "swe" ? "swe" : "standard", extra))
    ok = isfinite.(Z)
    @test FO.read_initial(p) == FO.read_initial(S1)
    @test FO.read_frame(p, "volume", 1) == FO.read_frame(S1, "volume", 1)
    f32 = occursin("32", name)
    @test maximum(abs.(level(p, FO.n_frames(p))[ok] .- ETA)) < (f32 ? 1e-4 : 1e-6)
    s = FO.run_info(p)["summary"]
    @test abs(s["mass_balance_error_m3"]) < (f32 ? 1e-6 : 1e-9) * s["vol_initial_m3"]
end

@testset "S3 — an ESRI ASCII grid needs its CRS" begin
    asc = joinpath(DIR, "depth.wd")                           # LISFLOOD-FP style, no .prj
    open(asc, "w") do io
        println(io, "ncols $NX\nnrows $NY\nxllcorner $(GT[1])\nyllcorner $(GT[4] - NY * PY)")
        println(io, "dx $PX\ndy $PY\nNODATA_value -9999")
        for r in 0:(NY - 1)
            println(io, join((repr(D[c + 1, r + 1]) for c in 0:(NX - 1)), " "))
        end
    end
    with_asc(a) = (a[findfirst(==("--start-depth"), a) + 1] = asc; a)
    err = try _run(with_asc(lake_args(joinpath(DIR, "s3a.h5")))); "" catch e; sprint(showerror, e) end
    @test occursin("no coordinate reference system", err) && occursin("EPSG", err)
    p = joinpath(DIR, "s3.h5")
    _run(with_asc(lake_args(p; extra = ["--start-depth-epsg", "4326"])))
    @test FO.read_initial(p) ≈ FO.read_initial(S1) rtol = 1e-6       # (GDAL reads ASCII grids as Float32)
    @test FO.run_info(p)["options"]["start_depth_epsg"] == 4326
end

@testset "S4 — SGS: the level–volume table" begin
    # a DEM (2 m pixels) with a channel, SGS tables on a 20 m grid; depth = (η − z)⁺ per pixel
    px = rad2deg(2.0 / A5Grid._EARTH_R)
    nx = ny = 100
    gt = [LON0, px, 0.0, LAT0 + ny * px, 0.0, -px]
    zdem = [1.0 + 0.004 * c + (abs(r - 50) < 6 ? -0.8 : 0.0) for c in 0:(nx - 1), r in 0:(ny - 1)]
    eta = 1.5
    for (name, a) in (("dem.tif", zdem), ("dsgs.tif", max.(eta .- zdem, 0.0)))
        ArchGDAL.create(joinpath(DIR, name); driver = ArchGDAL.getdriver("GTiff"), width = nx, height = ny,
                        nbands = 1, dtype = Float64) do ds
            ArchGDAL.setgeotransform!(ds, gt)
            ArchGDAL.setproj!(ds, ArchGDAL.toWKT(ArchGDAL.importEPSG(4326)))
            ArchGDAL.write!(ds, a, 1)
        end
    end
    aoi = joinpath(DIR, "aoi.geojson")
    e = 0.9 * nx * px
    write(aoi, """{"type":"FeatureCollection","features":[{"type":"Feature","properties":{},
      "geometry":{"type":"Polygon","coordinates":[[[0.0,0.0],[$e,0.0],[$e,$e],[0.0,$e],[0.0,0.0]]]}}]}""")
    msgs = joinpath(DIR, "sgs.parquet")
    _run(["--meshgen-cartesian", aoi, "--dx", "20", "--dem", joinpath(DIR, "dem.tif"), "--flow-model", "sgs",
          "--mesh-only", "--meshout", msgs])
    p = joinpath(DIR, "s4.h5")
    _run(["--meshload", msgs, "--flow-model", "sgs", "--closed-boundaries", "--start-depth", joinpath(DIR, "dsgs.tif"),
          "--sim-duration", "120", "--output", p, "--output-interval", "60"])
    info = FO.initial_info(p)
    @test info["vol_outside_mesh_m3"] >= 0 && info["vol_dropped_m3"] == 0
    @test info["vol_initial_m3"] > 0
    V0 = FO.read_initial(p)
    @test FO.read_frame(p, "volume", 1) == V0
    # the start level from each cell's table is close to the raster's (the tables
    # come from bilinear samples of the DEM, the volume from its pixels)
    zmin = with_logger(NullLogger()) do
        load_mesh_geoparquet(msgs).static_vars["sgs_z_min"]   # (the output is in the file's cell order)
    end
    lev = zmin .+ FO.read_frame(p, "water_depth", 1)
    wet = V0 .> 0
    @test maximum(abs.(lev[wet] .- eta)) < 0.05
    s = FO.run_info(p)["summary"]
    @test abs(s["mass_balance_error_m3"]) < 1e-9 * s["vol_initial_m3"]
end

@testset "S5 — without --start-depth nothing changes" begin
    p = joinpath(DIR, "s5.h5")
    _run(["--meshload", MESH, "--flow-model", "standard", "--rainfall", "20", "--sim-duration", "300",
          "--output", p, "--output-interval", "100"])
    @test FO.read_initial(p) === nothing && isempty(FO.initial_info(p))
    @test !haskey(FO.run_info(p), "initial")
    @test FO.frame_times(p)[1] > 0
    s = FO.run_info(p)["summary"]
    @test s["vol_initial_m3"] == 0.0
    @test s["conservation_error_m3"] == s["vol_applied_m3"] - s["vol_domain_m3"] - s["vol_removed_m3"]
    @test s["mass_balance_error_m3"] == s["vol_added_m3"] - s["vol_domain_m3"] - s["vol_removed_m3"]
    @test_throws ErrorException FO.read_var(p, "initial_volume")
end
