# cases/scripts/burn_channels.jl — put a coarse DEM's river channels into a fine DTM.
#
#   julia --project=. cases/scripts/burn_channels.jl FINE.tif REF.tif OUT.tif [MIN_DIFF [MIN_CELLS]]
#
# A LiDAR DTM has the water surface of the day it was flown in its river
# channels; a model DEM built for an event often has the channel bed burnt in
# (Carlisle: the 5 m DEM's Eden bed is ~2 m below the 2022 EA composite's
# water surface; docs/TEST_CASES.md §3). REF's pixels must be whole K × K
# blocks of FINE's (same CRS, origins on FINE's pixel edges). For each REF
# pixel whose block lies inside FINE, d = (mean of the block's FINE pixels) −
# REF. The channel cells are the 8-connected groups of REF pixels with
# d > MIN_DIFF (default 0.25 m) of at least MIN_CELLS pixels (default 1000:
# long features, not the scattered differences of buildings and earthworks);
# every FINE pixel of a channel cell is lowered by its cell's d. So the
# block mean of OUT equals REF in the channel cells and FINE's everywhere
# else, and the shape inside each channel cell is FINE's (flat water surface:
# REF's bed at REF's resolution). Writes Float32, nodata −9999, FINE's grid
# and CRS; prints the cells and volume burnt and writes OUT's channel mask
# (REF's grid, 1 = burnt) beside it as `<OUT>_mask.tif`.

using ArchGDAL

function _burn_main(args)
    (3 <= length(args) <= 5) ||
        error("usage: julia --project=. cases/scripts/burn_channels.jl FINE.tif REF.tif OUT.tif [MIN_DIFF [MIN_CELLS]]")
    fine, ref, dest = args[1:3]
    min_diff = length(args) >= 4 ? parse(Float64, args[4]) : 0.25
    min_cells = length(args) >= 5 ? parse(Int, args[5]) : 1000
    gf, proj, z, ndf = ArchGDAL.read(fine) do ds
        b = ArchGDAL.getband(ds, 1); nd = ArchGDAL.getnodatavalue(b)
        ArchGDAL.getgeotransform(ds), ArchGDAL.getproj(ds), Float32.(ArchGDAL.read(ds, 1)), nd === nothing ? NaN : nd
    end
    gr, zr, ndr = ArchGDAL.read(ref) do ds
        b = ArchGDAL.getband(ds, 1); nd = ArchGDAL.getnodatavalue(b)
        ArchGDAL.getgeotransform(ds), Float64.(ArchGDAL.read(ds, 1)), nd === nothing ? NaN : nd
    end
    (gf[3] == gf[5] == gr[3] == gr[5] == 0.0) || error("burn_channels: rotated rasters are not supported")
    K = round(Int, gr[2] / gf[2])
    (K >= 1 && abs(gr[2] - K * gf[2]) < 1e-9 && abs(gr[6] - K * gf[6]) < 1e-9) ||
        error("burn_channels: REF's pixels are not whole blocks of FINE's")
    oc = (gr[1] - gf[1]) / gf[2]; orow = (gf[4] - gr[4]) / -gf[6]
    (abs(oc - round(oc)) < 1e-9 && abs(orow - round(orow)) < 1e-9) ||
        error("burn_channels: REF's origin is not on FINE's pixel edges")
    oc = round(Int, oc); orow = round(Int, orow)
    nxf, nyf = size(z); nxr, nyr = size(zr)
    okf(v) = isfinite(v) && v != ndf && v > -1e30
    okr(v) = isfinite(v) && v != ndr && v > -1e30
    d = fill(NaN, nxr, nyr)
    for r in 1:nyr, c in 1:nxr
        okr(zr[c, r]) || continue
        c0 = oc + K * (c - 1); r0 = orow + K * (r - 1)
        (c0 >= 0 && r0 >= 0 && c0 + K <= nxf && r0 + K <= nyf) || continue
        s = 0.0; n = 0
        for rr in r0+1:r0+K, cc in c0+1:c0+K
            v = z[cc, rr]; okf(v) || continue
            s += v; n += 1
        end
        n == K * K && (d[c, r] = s / n - zr[c, r])
    end
    cand = [isfinite(d[c, r]) && d[c, r] > min_diff for c in 1:nxr, r in 1:nyr]
    mask = falses(nxr, nyr); seen = falses(nxr, nyr)
    ncomp = 0
    for r in 1:nyr, c in 1:nxr
        (cand[c, r] && !seen[c, r]) || continue
        stack = [(c, r)]; seen[c, r] = true; comp = Tuple{Int,Int}[]
        while !isempty(stack)
            (a, b) = pop!(stack); push!(comp, (a, b))
            for db in -1:1, da in -1:1
                a2, b2 = a + da, b + db
                (1 <= a2 <= nxr && 1 <= b2 <= nyr && cand[a2, b2] && !seen[a2, b2]) || continue
                seen[a2, b2] = true; push!(stack, (a2, b2))
            end
        end
        length(comp) >= min_cells || continue
        ncomp += 1
        for (a, b) in comp; mask[a, b] = true; end
    end
    out = map(v -> okf(v) ? v : -9999.0f0, z)
    vol = 0.0
    for r in 1:nyr, c in 1:nxr
        mask[c, r] || continue
        c0 = oc + K * (c - 1); r0 = orow + K * (r - 1)
        for rr in r0+1:r0+K, cc in c0+1:c0+K
            out[cc, rr] = Float32(z[cc, rr] - d[c, r])
        end
        vol += d[c, r] * abs(gr[2] * gr[6])
    end
    mkpath(dirname(abspath(dest)))
    ArchGDAL.create(dest; driver = ArchGDAL.getdriver("GTiff"), width = nxf, height = nyf, nbands = 1,
                    dtype = Float32, options = ["COMPRESS=DEFLATE", "PREDICTOR=3", "TILED=YES", "BIGTIFF=IF_SAFER"]) do ds
        ArchGDAL.setgeotransform!(ds, collect(gf))
        isempty(proj) || ArchGDAL.setproj!(ds, proj)
        ArchGDAL.setnodatavalue!(ArchGDAL.getband(ds, 1), -9999.0)
        ArchGDAL.write!(ds, out, 1)
    end
    mpath = replace(dest, r"\.tiff?$" => "") * "_mask.tif"
    ArchGDAL.create(mpath; driver = ArchGDAL.getdriver("GTiff"), width = nxr, height = nyr, nbands = 1,
                    dtype = UInt8, options = ["COMPRESS=DEFLATE"]) do ds
        ArchGDAL.setgeotransform!(ds, collect(gr))
        isempty(proj) || ArchGDAL.setproj!(ds, proj)
        ArchGDAL.write!(ds, UInt8.(mask), 1)
    end
    println(dest, ": burnt ", count(mask), " cells of ", K, " x ", K, " pixels in ", ncomp,
            " channel groups (d > ", min_diff, " m, >= ", min_cells, " cells), ",
            round(vol; digits = 0), " m³ below FINE's surface; mask ", mpath)
end

_burn_main(ARGS)
