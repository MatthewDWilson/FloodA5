# test/test_raster_cells.jl — the conservative raster → cell operator
# (mesh/RasterCells.jl: raster_cell_weights, cell_integrals, cell_averages)
#
#   K1  blocks: a raster-aligned projected Cartesian mesh whose cells are 3×3
#       blocks of a finer raster's pixels — each cell gets exactly its nine
#       pixels, whole
#   K2  conservation on a lon/lat Cartesian mesh and a hexagon mesh, raster
#       projected (UTM) or geographic, cells smaller and larger than the
#       pixels: every pixel inside the mesh is covered exactly once
#       (Σ_i |cell_i ∩ pixel_p| = |pixel_p|), the cells' areas sum to the
#       covered area, and Σ_i avg_i·|cell_i| = Σ_p v_p·|pixel_p ∩ mesh| =
#       Σ_p v_p·|pixel_p| for a raster inside the mesh
#   K3  a non-convex (L-shaped) cell: its exact area per pixel
#   K4  nodata and NaN pixels count as 0; chunking and threads do not change
#       the weights
#   K5  a raster without a CRS (ESRI ASCII grid, no .prj) is refused unless
#       its EPSG code is given
#
# Run:  julia --project=. test/test_raster_cells.jl
include(joinpath(@__DIR__, "..", "mesh", "A5Grid.jl"))
include(joinpath(@__DIR__, "..", "mesh", "CartesianGrid.jl"))
using .A5Grid
using Test, ArchGDAL, Logging

_quiet(f) = with_logger(f, SimpleLogger(stderr, Logging.Warn))
const DIR = mktempdir()

function write_tif(path, z, gt, epsg; nodata = nothing)
    ArchGDAL.create(path; driver = ArchGDAL.getdriver("GTiff"), width = size(z, 1), height = size(z, 2),
                    nbands = 1, dtype = Float64) do ds
        ArchGDAL.setgeotransform!(ds, Float64.(gt))
        epsg === nothing || ArchGDAL.setproj!(ds, ArchGDAL.toWKT(ArchGDAL.importEPSG(epsg)))
        nodata === nothing || ArchGDAL.setnodatavalue!(ArchGDAL.getband(ds, 1), nodata)
        ArchGDAL.write!(ds, z, 1)
    end
    return path
end

function to_crs(lons, lats, epsg)
    xs = copy(lons); ys = copy(lats)
    ArchGDAL.createcoordtrans(A5Grid._crs_gis(4326), A5Grid._crs_gis(epsg)) do t
        ArchGDAL.transform!(xs, ys, zeros(length(xs)), t)
    end
    return xs, ys
end

# a positive field varying from pixel to pixel
field_raster(gt, nx, ny) = [1.0 + 0.5 * sin(0.7 * c) * cos(0.45 * r) for c in 0:(nx - 1), r in 0:(ny - 1)]

# the mesh's extent in lon/lat
function mesh_bbox(mesh)
    lons = [v[1] for c in mesh.cells for v in c.boundary]; lats = [v[2] for c in mesh.cells for v in c.boundary]
    return extrema(lons), extrema(lats)
end

"""
Check the conservation properties of weights W of `mesh` (its extent in the
raster's CRS `ext` = (x0, x1, y0, y1), its boundary within `margin` of it).
"""
function check_conservation(W, mesh, band, ext, margin; inside::Bool)
    cov = pixel_coverage(W)
    A = [W.row_area[r + 1] for c in 0:(W.nx - 1), r in 0:(W.ny - 1)]
    @test all(cov .<= A .* (1 + 1e-12))                       # no pixel covered more than once
    # pixels the mesh covers whole: more than `margin` inside its extent
    gt = W.gt
    inx(c) = ext[1] + margin <= gt[1] + c * gt[2] && gt[1] + (c + 1) * gt[2] <= ext[2] - margin
    iny(r) = ext[3] + margin <= gt[4] + (r + 1) * gt[6] && gt[4] + r * gt[6] <= ext[4] - margin
    full = [inx(c) && iny(r) for c in 0:(W.nx - 1), r in 0:(W.ny - 1)]
    @test count(full) > 0
    @test maximum(abs.(cov[full] ./ A[full] .- 1)) < 1e-11
    # the cells' areas: in the raster + outside it; their sum the covered area (+ outside)
    inr = [sum(@view W.w[W.ptr[i]:(W.ptr[i + 1] - 1)]; init = 0.0) for i in eachindex(W.cell_area)]
    @test maximum(abs.(inr .+ W.outside_area .- W.cell_area) ./ W.cell_area) < 1e-12
    @test sum(cov) ≈ sum(W.cell_area) - sum(W.outside_area) rtol = 1e-12
    # the cells' areas against the model's (equirectangular) polygon areas
    amod = [A5Grid._polygon_area_m2(c.boundary) for c in mesh.cells]
    @test maximum(abs.(W.cell_area ./ amod .- 1)) < 5e-3     # (UTM scale factor 3° from its meridian)
    # conservation: Σ_i avg_i |cell_i| = Σ_i I_i = Σ_p v_p |pixel_p ∩ mesh|
    I = cell_integrals(W, band); avg = cell_averages(W, band)
    @test sum(avg .* W.cell_area) ≈ sum(I) rtol = 1e-13
    @test sum(I) ≈ sum(band .* cov) rtol = 1e-12
    if inside                                                # the raster lies inside the mesh
        @test sum(I) ≈ raster_integral(W, band) rtol = 1e-12
        @test sum(cov) ≈ sum(A) rtol = 1e-12
    end
    return cov
end

@testset "K1 cells that are blocks of pixels" begin
    # coarse raster (30 m) → raster-aligned Cartesian mesh; fine raster (10 m) on the same corner
    x0, y0 = 500_000.0, 10_000.0      # UTM 31N (WGS 84: no datum shift on the way to lon/lat)
    coarse = write_tif(joinpath(DIR, "coarse.tif"), zeros(6, 5), [x0, 30.0, 0, y0, 0, -30.0], 32631)
    mesh = _quiet(() -> generate_cartesian_mesh_raster(coarse; elevation = false))
    gt = [x0, 10.0, 0, y0, 0, -10.0]
    band = Float64[c + 100r for c in 0:17, r in 0:14]
    path = write_tif(joinpath(DIR, "fine.tif"), band, gt, 32631)
    W = raster_cell_weights(mesh, path)
    @test W.nx == 18 && W.ny == 15 && !W.geographic
    # nine pixels per cell, each whole (100 m²); the cells' corners went to lon/lat and
    # back, so slivers of round-off size of the next pixels may appear
    big = W.w .> 1e-6
    @test all(i -> count(big[W.ptr[i]:(W.ptr[i + 1] - 1)]) == 9, eachindex(W.cell_area))
    @test all(abs.(W.w[big] .- 100.0) .< 1e-6)
    @test all(abs.(W.cell_area .- 900.0) .< 1e-6) && all(W.outside_area .< 1e-6)
    # the cell's average is the mean of its nine pixels
    avg = cell_averages(W, band)
    for (i, cell) in enumerate(mesh.cells)
        rw, cc = parse(UInt64, cell.id; base = 16) >> 32, parse(UInt64, cell.id; base = 16) & 0xffffffff
        r = 4 - Int(rw)                                       # row 0 = south in the mesh, north in the raster
        @test avg[i] ≈ sum(band[3cc+1:3cc+3, 3r+1:3r+3]) / 9 rtol = 1e-9
    end
    @test sum(cell_integrals(W, band)) ≈ raster_integral(W, band) rtol = 1e-9
end

A5Grid._find_python()
const GEN = joinpath(@__DIR__, "..", "mesh", "mesh_families.py")
function hex_mesh(dx)
    out = joinpath(DIR, "hex$(dx).parquet")
    run(pipeline(Cmd([A5Grid.PYTHON_CMD[], GEN, "hex", "--dx", string(dx), "--bbox", "0.0,0.0,0.004,0.004",
                      "--out", out]); stdout = devnull))
    return _quiet(() -> load_mesh_geoparquet(out))
end

const MESHES = (("Cartesian 12 m", 12.0, _quiet(() -> generate_cartesian_mesh_bounds(0.0, 0.0, 0.004, 0.004, 12.0))),
                 ("hexagons 25 m", 25.0, hex_mesh(25)),
                 ("hexagons 6 m", 6.0, hex_mesh(6)))

@testset "K2 conservation: $(name), raster $(crs == 4326 ? "lon/lat" : "UTM"), pixel $(px) m" for
        (name, dx, mesh) in MESHES, crs in (32631, 4326), px in (4.0, 37.0)
    lons = [v[1] for c in mesh.cells for v in c.boundary]; lats = [v[2] for c in mesh.cells for v in c.boundary]
    m2u = crs == 4326 ? 1 / 111_320.0 : 1.0                   # metres → raster CRS units (about)
    xs, ys = crs == 4326 ? (lons, lats) : to_crs(lons, lats, crs)
    xa, xb = extrema(xs); ya, yb = extrema(ys)
    d = px * m2u
    ext = (xa, xb, ya, yb); margin = 2 * dx * m2u
    # a raster reaching past the mesh on every side (not aligned with it) …
    gtb = [xa - 2.3d, d, 0.0, yb + 1.7d, 0.0, -d]
    nxb = ceil(Int, (xb - xa) / d + 5); nyb = ceil(Int, (yb - ya) / d + 5)
    bandb = field_raster(gtb, nxb, nyb)
    Wb = raster_cell_weights(mesh, write_tif(joinpath(DIR, "big.tif"), bandb, gtb, crs))
    @test Wb.geographic == (crs == 4326)
    @test all(Wb.outside_area .== 0)
    check_conservation(Wb, mesh, bandb, ext, margin; inside = false)
    # … covers the whole mesh: Σ_i |cell_i| is what the pixels hold of it
    @test sum(pixel_coverage(Wb)) ≈ sum(Wb.cell_area) rtol = 1e-12
    @test all(a -> isapprox(a, 1.0; atol = 1e-12) || a == 0.0,
              cell_averages(Wb, ones(nxb, nyb)))              # a constant field: its value
    # … and a raster inside the mesh: everything it holds goes to the cells
    w = (xb - xa) / 2; h = (yb - ya) / 2
    gts = [xa + 0.3w, d, 0.0, yb - 0.4h, 0.0, -d]
    nxs = max(2, floor(Int, w / d)); nys = max(2, floor(Int, h / d))
    bands = field_raster(gts, nxs, nys)
    Ws = raster_cell_weights(mesh, write_tif(joinpath(DIR, "small.tif"), bands, gts, crs))
    @test any(>(0), Ws.outside_area)
    check_conservation(Ws, mesh, bands, ext, margin; inside = true)
end

@testset "K3 a non-convex cell" begin
    # an L-shaped cell in lon/lat on a lon/lat raster of 1e-4° pixels:
    # the 3×3-pixel square at (0, 0) less its north-east 2×2 corner
    p = 1e-4
    L = [[0.0, 0.0], [3p, 0.0], [3p, p], [p, p], [p, 3p], [0.0, 3p], [0.0, 0.0]]
    mesh = A5Mesh(0, "", [A5Cell("0", 0, 0.5p, 0.5p, L)])
    gt = [-p, p, 0.0, 4p, 0.0, -p]                            # 6 × 6 pixels from (−p, 4p)
    W = raster_cell_weights(mesh, gt, 6, 6, ArchGDAL.toWKT(ArchGDAL.importEPSG(4326)))
    cov = pixel_coverage(W)
    A = [W.row_area[r + 1] for c in 0:5, r in 0:5]
    frac = cov ./ A
    # pixel (c, r): column c from lon −p, row r from lat 4p down; the L covers
    # columns 1–3 of row 3 (lat 0–p) and column 1 of rows 1–2
    want = zeros(6, 6); want[2:4, 4] .= 1; want[2, 2:3] .= 1
    @test maximum(abs.(frac .- want)) < 1e-9
    @test W.cell_area[1] ≈ sum(want .* A) rtol = 1e-12
    # with its vertices in the other order (clockwise) the same areas
    mesh2 = A5Mesh(0, "", [A5Cell("0", 0, 0.5p, 0.5p, reverse(L))])
    W2 = raster_cell_weights(mesh2, gt, 6, 6, ArchGDAL.toWKT(ArchGDAL.importEPSG(4326)))
    @test pixel_coverage(W2) ≈ cov rtol = 1e-12
end

@testset "K4 nodata, NaN; chunks and threads" begin
    mesh = hex_mesh(25)
    (lo0, lo1), (la0, la1) = mesh_bbox(mesh)
    xs, ys = to_crs([lo0, lo1], [la0, la1], 32631)
    gt = [minimum(xs) - 10, 7.0, 0.0, maximum(ys) + 10, 0.0, -7.0]
    nx = ceil(Int, (maximum(xs) - minimum(xs) + 20) / 7); ny = ceil(Int, (maximum(ys) - minimum(ys) + 20) / 7)
    band = field_raster(gt, nx, ny)
    band[10, 12] = -9999.0; band[20, 5] = NaN; band[30, 30] = -9999.0
    path = write_tif(joinpath(DIR, "nd.tif"), band, gt, 32631; nodata = -9999.0)
    r = load_raster(path)
    @test r.nodata_val == -9999.0
    W = raster_cell_weights(mesh, path)
    I = cell_integrals(W, r.band; nodata = r.nodata_val)
    b0 = copy(band); b0[[CartesianIndex(10, 12), CartesianIndex(20, 5), CartesianIndex(30, 30)]] .= 0.0
    @test I ≈ cell_integrals(W, b0) rtol = 1e-14
    @test all(isfinite, I)
    @test raster_integral(W, r.band; nodata = r.nodata_val) ≈ raster_integral(W, b0) rtol = 1e-14
    # the weights do not depend on the chunking (nor, block by block, on the threads)
    W7 = raster_cell_weights(mesh, path; chunk = 7)
    @test W7.ptr == W.ptr && W7.pix == W.pix && W7.w == W.w && W7.cell_area == W.cell_area
    # a view of one layer of a stack is a band too
    stack = cat(band, 2 .* b0; dims = 3)
    @test cell_integrals(W, view(stack, :, :, 2); nodata = -9999.0) ≈ 2 .* I rtol = 1e-14
end

@testset "K5 a raster without a CRS needs its EPSG code" begin
    # an ESRI ASCII grid (LISFLOOD-FP .wd style), no .prj
    p = joinpath(DIR, "start.wd")
    open(p, "w") do io
        println(io, "ncols 4\nnrows 3\nxllcorner 400000\nyllcorner 300000\ncellsize 10\nNODATA_value -9999")
        println(io, "0 0.5 1 -9999\n0 0 2 1\n1 1 1 1")
    end
    @test_throws ErrorException raster_grid(p)
    @test occursin("EPSG", try raster_grid(p); "" catch e; sprint(showerror, e) end)
    g = raster_grid(p; epsg = 32631)
    @test g.nx == 4 && g.ny == 3 && g.nodata == -9999.0 && g.gt[1] == 400_000.0 && g.gt[4] == 300_030.0
    r = load_raster(p; epsg = 32631)
    @test r.band[3, 2] == 2.0 && r.band[4, 1] == -9999.0
    # a projected Cartesian mesh on that grid: each cell its own pixel
    mesh = _quiet(() -> generate_cartesian_mesh_raster(write_tif(joinpath(DIR, "g.tif"), zeros(4, 3),
                                                                 g.gt, 32631); elevation = false))
    W = raster_cell_weights(mesh, g.gt, g.nx, g.ny, g.proj)
    I = cell_integrals(W, r.band; nodata = r.nodata_val)
    @test sum(I) ≈ 100.0 * (0.5 + 1 + 2 + 1 + 4) rtol = 1e-9
    # a GeoTIFF with its own CRS: given EPSG overrides it (with a warning)
    t = write_tif(joinpath(DIR, "crs.tif"), zeros(2, 2), [0.0, 1, 0, 0, 0, -1], 27700)
    @test occursin("27700", raster_grid(t).proj)
    @test_logs (:warn, r"own CRS") raster_grid(t; epsg = 32631)
end
