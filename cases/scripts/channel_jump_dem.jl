# cases/scripts/channel_jump_dem.jl — a chute, a horizontal apron and a sill
# in a straight channel on 5 m pixels (case `channel_jump`): a stationary
# hydraulic jump.
#
#   julia --project=. cases/scripts/channel_jump_dem.jl OUTDIR
#
# Writes OUTDIR/dem5.tif (EPSG:4326, 5 m at 51°N, the origin on a whole 25 m
# block), OUTDIR/params.json and OUTDIR/inflow.csv.
#
# A channel 20 m wide (four pixels) between walls +10 m, along s (east):
#   s =    0–200 m  a flat pool, bed 10 m (the inflow at s = 20 m, ramped
#                   over 10 minutes to 40 m³/s, q = 2 m²/s);
#   s =  200–400 m  a chute at 0.05 (bed 10 → 0 m), the brink the control;
#   s =  400–1000 m a horizontal apron at 0 m;
#   s = 1000–1050 m a broad-crested sill, crest 0.20 m;
#   then 0.05 down to the raster's edge (s = 1150 m), open there.
# The channel's four pixel rows lie in one 25 m block row (with one row of
# wall), so 25 m SGS blocks hold the whole section. Pixel centres lie on whole
# multiples of 5 m of s, so each break of the bed is half a pixel upstream of
# its nominal position; params.json gives the raster's (`*_raster`), which the
# 1-D answer (cases/scripts/channel_jump_1d.jl) uses.

using ArchGDAL, JSON3

length(ARGS) == 1 || error("usage: julia --project=. cases/scripts/channel_jump_dem.jl OUTDIR")
const OUT = ARGS[1]
const P = 5.0
const W = 20.0
const S1, Z_POOL, S_BRINK, S_APRON, S_SILL, L_SILL, P_SILL, S2, L, WALL = 0.05, 10.0, 200.0, 400.0, 1000.0,
                                                                         50.0, 0.20, 0.05, 1150.0, 10.0
const Q, NMAN = 40.0, 0.015
const LAT0, LON0, R = 51.0, 0.0, 6_371_000.0
const S_IN = 20.0
const OX, OY = P / 2, 15.0                           # pixel centres at s = 5k; the channel in block row 0–25 m

zaxis(s) = s < S_BRINK ? Z_POOL : s < S_APRON ? Z_POOL - S1 * (s - S_BRINK) : s < S_SILL ? 0.0 :
           s < S_SILL + L_SILL ? P_SILL : -S2 * (s - S_SILL - L_SILL)
function ground(x, y)
    s = x - OX; n = y - OY
    s > L && return zaxis(s)
    (s < 0 || abs(n) >= W / 2) && return zaxis(max(s, 0.0)) + WALL
    return zaxis(s)
end
xmin = 25 * floor((OX - 30.0) / 25); xmax = 25 * ceil((OX + L + 50.0) / 25)
ymin = 25 * floor((OY - W / 2 - 20) / 25); ymax = 25 * ceil((OY + W / 2 + 20) / 25)
nx = round(Int, (xmax - xmin) / P); ny = round(Int, (ymax - ymin) / P)
z = [ground(xmin + (c + 0.5) * P, ymax - (r + 0.5) * P) for c in 0:(nx-1), r in 0:(ny-1)]
Wr = P * count(r -> abs(ymax - (r + 0.5) * P - OY) < W / 2, 0:(ny-1))
mlon = R * cosd(LAT0) * π / 180; mlat = R * π / 180
lon(x) = LON0 + x / mlon; lat(y) = LAT0 + y / mlat
mkpath(OUT)
ArchGDAL.create(joinpath(OUT, "dem5.tif"); driver = ArchGDAL.getdriver("GTiff"), width = nx, height = ny,
                nbands = 1, dtype = Float64) do ds
    ArchGDAL.setgeotransform!(ds, [lon(xmin), P / mlon, 0.0, lat(ymax), 0.0, -P / mlat])
    ArchGDAL.setproj!(ds, ArchGDAL.toWKT(ArchGDAL.importEPSG(4326)))
    ArchGDAL.write!(ds, z, 1)
end
xi, yi = OX + S_IN, OY
open(joinpath(OUT, "params.json"), "w") do io
    JSON3.write(io, Dict("angle_deg" => 0.0, "pixel_m" => P, "W" => W, "W_raster" => Wr,
                         "S1" => S1, "Z_pool" => Z_POOL, "p_sill" => P_SILL, "S2" => S2, "L" => L,
                         "s_brink" => S_BRINK, "s_apron" => S_APRON, "s_sill" => S_SILL, "L_sill" => L_SILL,
                         # the raster's breaks: half a pixel upstream of the nominal ones
                         "s_brink_raster" => S_BRINK - P / 2, "s_apron_raster" => S_APRON - P / 2,
                         "s_sill_raster" => S_SILL - P / 2,
                         "Q" => Q, "n" => NMAN, "lat0" => lat(OY), "lon0" => lon(OX),
                         "m_per_deg_lon" => mlon, "m_per_deg_lat" => mlat,
                         "inflow_lat" => lat(yi), "inflow_lon" => lon(xi), "nx" => nx, "ny" => ny))
end
open(joinpath(OUT, "inflow.csv"), "w") do io
    print(io, "t_s,Q_m3s\n0,0\n600,$Q\n1000000,$Q\n")
end
println("$(joinpath(OUT, "dem5.tif")): $nx x $ny pixels; channel $(Wr) m; " *
        "inflow at $(round(lat(yi); digits = 9)),$(round(lon(xi); digits = 9))")
