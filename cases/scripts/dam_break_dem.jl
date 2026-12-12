# cases/scripts/dam_break_dem.jl — a flat strip and the initial depths of two
# dam breaks on it (case `dam_break_1d`).
#
#   julia --project=. cases/scripts/dam_break_dem.jl OUTDIR
#
# Writes OUTDIR/dem5.tif (EPSG:4326, 5 m pixels at 51°N: a flat bed at 10 m,
# 3000 m × 25 m, one 25 m block across), OUTDIR/depth_stoker.tif and
# OUTDIR/depth_ritter.tif (the same grid: 2 m above the dam at x = 1000 m,
# a 25 m block edge; 0.5 m or nothing below it) and OUTDIR/params.json.

using ArchGDAL, JSON3

length(ARGS) == 1 || error("usage: julia --project=. cases/scripts/dam_break_dem.jl OUTDIR")
const OUT = ARGS[1]
const P = 5.0
const LX, LY, X0, Z = 3000.0, 25.0, 1000.0, 10.0
const HL, HR_STOKER = 2.0, 0.5
const LAT0, LON0, R = 51.0, 0.0, 6_371_000.0

nx = round(Int, LX / P); ny = round(Int, LY / P)
mlon = R * cosd(LAT0) * π / 180; mlat = R * π / 180
lon(x) = LON0 + x / mlon; lat(y) = LAT0 + y / mlat
mkpath(OUT)
function _write(name, f)
    a = [f(((c + 0.5) * P)) for c in 0:(nx-1), r in 0:(ny-1)]
    ArchGDAL.create(joinpath(OUT, name); driver = ArchGDAL.getdriver("GTiff"), width = nx, height = ny,
                    nbands = 1, dtype = Float64) do ds
        ArchGDAL.setgeotransform!(ds, [lon(0.0), P / mlon, 0.0, lat(LY), 0.0, -P / mlat])
        ArchGDAL.setproj!(ds, ArchGDAL.toWKT(ArchGDAL.importEPSG(4326)))
        ArchGDAL.write!(ds, a, 1)
    end
end
_write("dem5.tif", x -> Z)
_write("depth_stoker.tif", x -> x < X0 ? HL : HR_STOKER)
_write("depth_ritter.tif", x -> x < X0 ? HL : 0.0)
open(joinpath(OUT, "params.json"), "w") do io
    JSON3.write(io, Dict("pixel_m" => P, "LX" => LX, "LY" => LY, "x0" => X0, "z" => Z, "hL" => HL,
                         "hR_stoker" => HR_STOKER, "lat0" => LAT0, "lon0" => LON0,
                         "m_per_deg_lon" => mlon, "m_per_deg_lat" => mlat, "nx" => nx, "ny" => ny))
end
println("$(joinpath(OUT, "dem5.tif")): $nx x $ny pixels, the dam at x = $X0 m")
