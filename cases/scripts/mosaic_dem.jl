# cases/scripts/mosaic_dem.jl — mosaic DEM tiles on one pixel grid and crop them.
#
#   julia --project=. cases/scripts/mosaic_dem.jl OUT.tif XMIN YMIN XMAX YMAX [--crs-from REF.tif] IN…
#
# Writes the pixels of the inputs (GeoTIFFs, or folders whose *.tif are all
# taken) inside the box XMIN–XMAX × YMIN–YMAX (the inputs' CRS units) to OUT,
# as Float32 with nodata −9999. Nothing is resampled: every input must have
# the same north-up pixel size, the box's edges must lie on the inputs' pixel
# edges, and so must every input's origin. Where inputs overlap, the first
# valid pixel (in the order given) is kept; pixels no input covers are nodata.
# `--crs-from REF.tif` writes REF's CRS (e.g. the compound BNG + ODN height of
# the 5 m Carlisle DEM, so that meshes from both use the same coordinate
# operation); by default the first input's. Used for the Environment Agency
# 1 m tiles of `test/carlisle/ea_dtm_1m/` (docs/TEST_CASES.md §3).

using ArchGDAL

function _mosaic_main(args)
    args = copy(args)
    crs_from = nothing
    i = findfirst(==("--crs-from"), args)
    if i !== nothing
        crs_from = args[i + 1]
        deleteat!(args, i:i+1)
    end
    length(args) >= 6 ||
        error("usage: julia --project=. cases/scripts/mosaic_dem.jl OUT.tif XMIN YMIN XMAX YMAX [--crs-from REF.tif] IN…")
    dest = args[1]
    x0, y0, x1, y1 = parse.(Float64, args[2:5])
    (x1 > x0 && y1 > y0) || error("mosaic_dem: empty box")
    ins = String[]
    for a in args[6:end]
        if isdir(a)
            append!(ins, sort(filter(f -> endswith(lowercase(f), ".tif"), readdir(a; join = true))))
        else
            push!(ins, a)
        end
    end
    isempty(ins) && error("mosaic_dem: no input rasters")
    for f in ins
        isfile(f) || error("mosaic_dem: $f does not exist (the EA 1 m tiles: cases/scripts/fetch_ea_dtm.py; " *
                           "test/carlisle/ea_dtm_1m/README.md)")
    end

    on(v, o, d) = abs((v - o) / d - round((v - o) / d)) < 1e-9      # v on the grid o + k·d
    dx = dy = NaN; proj = ""
    nx = ny = 0
    out = Float32[]
    const_nd = -9999.0f0
    for (k, f) in enumerate(ins)
        ArchGDAL.read(f) do ds
            gt = ArchGDAL.getgeotransform(ds)
            (gt[3] == 0.0 && gt[5] == 0.0 && gt[6] < 0) || error("mosaic_dem: $f is not north-up")
            if k == 1
                dx, dy = gt[2], -gt[6]
                proj = ArchGDAL.getproj(ds)
                (on(x0, gt[1], dx) && on(x1, gt[1], dx) && on(y0, gt[4], dy) && on(y1, gt[4], dy)) ||
                    error("mosaic_dem: the box is not on the pixel edges of $f")
                nx = round(Int, (x1 - x0) / dx); ny = round(Int, (y1 - y0) / dy)
                out = fill(const_nd, nx, ny)
            end
            (gt[2] == dx && -gt[6] == dy) || error("mosaic_dem: $f has another pixel size ($(gt[2]) × $(-gt[6]))")
            (on(gt[1], x0, dx) && on(gt[4], y1, dy)) || error("mosaic_dem: $f is not on the first input's grid")
            w, h = ArchGDAL.width(ds), ArchGDAL.height(ds)
            # the input's pixel columns/rows inside the box (0-based, input frame)
            c0 = max(0, round(Int, (x0 - gt[1]) / dx)); c1 = min(w, round(Int, (x1 - gt[1]) / dx))
            r0 = max(0, round(Int, (gt[4] - y1) / dy)); r1 = min(h, round(Int, (gt[4] - y0) / dy))
            (c1 > c0 && r1 > r0) || return
            b = ArchGDAL.getband(ds, 1)
            nd = ArchGDAL.getnodatavalue(b)
            z = ArchGDAL.read(b, r0 + 1:r1, c0 + 1:c1)        # (columns, rows)
            oc = round(Int, (gt[1] - x0) / dx) + c0        # output column of input column c0
            or = round(Int, (y1 - gt[4]) / dy) + r0
            n = 0
            for r in 1:(r1 - r0), c in 1:(c1 - c0)
                v = z[c, r]
                (isfinite(v) && !(nd !== nothing && v == nd) && v > -1e30) || continue
                o = out[oc + c, or + r]
                o == const_nd || continue
                out[oc + c, or + r] = Float32(v); n += 1
            end
            println(basename(f), ": ", n, " pixels")
        end
    end
    if crs_from !== nothing
        proj = ArchGDAL.read(ArchGDAL.getproj, crs_from)
    end
    mkpath(dirname(abspath(dest)))
    ArchGDAL.create(dest; driver = ArchGDAL.getdriver("GTiff"), width = nx, height = ny, nbands = 1,
                    dtype = Float32, options = ["COMPRESS=DEFLATE", "PREDICTOR=3", "TILED=YES", "BIGTIFF=IF_SAFER"]) do ds
        ArchGDAL.setgeotransform!(ds, [x0, dx, 0.0, y1, 0.0, -dy])
        isempty(proj) || ArchGDAL.setproj!(ds, proj)
        ArchGDAL.setnodatavalue!(ArchGDAL.getband(ds, 1), Float64(const_nd))
        ArchGDAL.write!(ds, out, 1)
    end
    nodata = count(==(const_nd), out)
    println(dest, ": ", nx, " x ", ny, " pixels of ", dx, " m, ", nodata, " nodata")
end

_mosaic_main(ARGS)
