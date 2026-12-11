# cases/scripts/channel_transition_dem.jl — a straight channel with a gradual,
# stepped contraction and expansion, on 5 m pixels (case `channel_transition`).
#
#   julia --project=. cases/scripts/channel_transition_dem.jl OUTDIR
#
# Writes OUTDIR/dem5.tif (EPSG:4326, 5 m at 51°N, the origin on a whole 25 m
# block), OUTDIR/params.json and OUTDIR/inflow.csv.
#
# The channel of `channel_constriction` (65 m between vertical walls +10 m,
# bed slope 0.0005, n = 0.03, 300 m³/s, a broad-crested sill at s = 3500 m
# holding normal depth 2.99 m above it), aligned with the grid, with its
# walls stepping in by one pixel on each side at s = 1800, 1830 and 1860 m
# (widths 55, 45, 35 m: a contraction over 60 m, about 9.5° per side), a
# throat 35 m wide to s = 2000 m, and stepping out again at s = 2000, 2100
# and 2200 m (45, 55, 65 m: an expansion over 200 m, about 2.9° per side).
# Pixel centres lie on whole multiples of 5 m of s, so each step is half a
# pixel upstream of its nominal position: params.json lists the raster's own
# step positions (`steps`: s and the width above… below it), which the 1-D
# answers (cases/scripts/channel_constriction_1d.jl) use.

using ArchGDAL, JSON3

length(ARGS) == 1 || error("usage: julia --project=. cases/scripts/channel_transition_dem.jl OUTDIR")
const OUT = ARGS[1]
const P = 5.0
const W1 = 65.0
# nominal step positions and the width from each on (downstream)
const STEPS = [(1800.0, 55.0), (1830.0, 45.0), (1860.0, 35.0), (2000.0, 45.0), (2100.0, 55.0), (2200.0, 65.0)]
const S, S2, XS, LS, L, WALL, Z0 = 0.0005, 0.02, 3500.0, 50.0, 3800.0, 10.0, 40.0
const Q, NMAN = 300.0, 0.03
const HN = (Q * NMAN / (W1 * sqrt(S)))^(3 / 5)
const HC = ((Q / W1)^2 / 9.81)^(1 / 3)
const PSILL = HN + (Q / (W1 * HN))^2 / (2 * 9.81) - 1.5 * HC
const LAT0, LON0, R = 51.0, 0.0, 6_371_000.0
const S_IN = 20.0
const OX, OY = P / 2, P / 2                          # the axis through a pixel centre

zaxis(s) = s < XS ? Z0 - S * s : s < XS + LS ? Z0 - S * XS + PSILL : Z0 - S * XS - S2 * (s - XS - LS)
function width(s)
    w = W1
    for (s0, w0) in STEPS
        s >= s0 && (w = w0)
    end
    return w
end
function ground(x, y)
    x -= OX; y -= OY
    s = x; n = y
    s > L && return zaxis(s)
    (s < 0 || abs(n) >= width(s) / 2) && return zaxis(max(s, 0.0)) + WALL
    return zaxis(s)
end
xmin = 25 * floor((OX - 30.0) / 25); xmax = 25 * ceil((OX + L + 150.0) / 25)
ymin = 25 * floor((OY - W1 / 2 - 20) / 25); ymax = 25 * ceil((OY + W1 / 2 + 20) / 25)
nx = round(Int, (xmax - xmin) / P); ny = round(Int, (ymax - ymin) / P)
z = [ground(xmin + (c + 0.5) * P, ymax - (r + 0.5) * P) for c in 0:(nx-1), r in 0:(ny-1)]
# the raster's channel width in each pixel column (by s of the column's centre)
colw(s) = P * count(r -> abs(ymax - (r + 0.5) * P - OY) < width(s) / 2, 0:(ny-1))
# the raster's steps: where a column's width differs from the previous column's
steps = Tuple{Float64,Float64}[]
let prev = colw(0.0)
    for c in 1:round(Int, L / P)
        s = c * P; w = colw(s)
        w != prev && push!(steps, (s - P / 2, w))
        prev = w
    end
end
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
    JSON3.write(io, Dict("angle_deg" => 0.0, "pixel_m" => P, "W1" => W1, "W1_raster" => colw(500.0),
                         "steps_s" => first.(steps), "steps_w" => last.(steps),
                         "S" => S, "S2" => S2, "XS" => XS, "LS" => LS, "p_sill" => PSILL, "h_normal" => HN, "L" => L,
                         "Z0" => Z0, "Q" => Q, "n" => NMAN, "lat0" => lat(OY), "lon0" => lon(OX),
                         "m_per_deg_lon" => mlon, "m_per_deg_lat" => mlat,
                         "inflow_lat" => lat(yi), "inflow_lon" => lon(xi), "nx" => nx, "ny" => ny))
end
open(joinpath(OUT, "inflow.csv"), "w") do io
    print(io, "t_s,Q_m3s\n0,0\n900,$Q\n1000000,$Q\n")
end
println("$(joinpath(OUT, "dem5.tif")): $nx x $ny pixels; steps (s, width below): $steps; " *
        "inflow at $(round(lat(yi); digits = 9)),$(round(lon(xi); digits = 9))")
