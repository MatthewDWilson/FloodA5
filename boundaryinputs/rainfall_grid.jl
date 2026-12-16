# boundaryinputs/rainfall_grid.jl
# -------------------------------
# Gridded rain (0.11.2): --rainfall-grid FILE.nc[:VARIABLE].
#
# Two layers:
#
#  1. A *source* (`AbstractRainGridSource`) turns a file into "a rain-rate
#     field (m/s, per pixel) for each time interval": its pixel grid
#     (`rain_grid_geometry`), the start times of its intervals
#     (`rain_grid_starts`) and the rate field of interval k
#     (`rain_grid_rates(src, k)`). How a file's values become rates is its
#     `RainConvention` (quantity, unit, time stamps), taken from the file's
#     metadata or given (--rainfall-units; the conventions are in
#     boundaryinputs/rainfall.jl). Implemented: netCDF (`NetCDFRainSource`)
#     with depths per interval — LISFLOOD-FP's dynamic rain convention (layer
#     k = the depth over [t_k, t_k+1), applied as the constant rate
#     depth_k / (t_k+1 − t_k); the last layer at the rate over the last
#     interval's length, held after it; nothing before the first time) — or
#     rates (layer k = the rate at t_k).
#     Hooks, not implemented: accumulations since a reference time
#     (`:depth_since_reference`, ERA5-Land `tp`: difference consecutive
#     layers, restarting at each reference time) and time stamps at the end of
#     the interval (`:interval_end`); other file types (AIFS GRIB) are further
#     sources with the same three functions.
#
#  2. `RainfallGrid` (an `AbstractRainfall`, boundaryinputs/rainfall.jl) maps
#     the fields onto the cells with the conservative raster → cell weights of
#     mesh/RasterCells.jl (`A5Grid.raster_cell_weights`, computed once, sparse):
#     cell i gets the rate r_i = Σ_p r_p·|cell_i ∩ pixel_p| / A_i (A_i its
#     area in the model), so Σ_i r_i·A_i is the raster's rain over the mesh
#     exactly; pixels outside the raster or on nodata give 0, and so do inert
#     cells (0.20.0: A_i = 0, `rain_cell_area`; their rain is not counted). The per-cell
#     rates of a layer are computed when a step first needs that layer (a
#     pure function of t: the layer is found by a lookup; two layers are
#     cached), and on a device backend uploaded at the first step of every
#     run and whenever the layers change.
#       step (depths; rates with --rainfall-interp step): a step [t, t + dt]
#     adds Σ_k r_ik·|[t, t+dt] ∩ interval k|·A_i to cell i;
#       linear (rates, the default): the cell's rate at t is the linear blend
#     of the two bracketing layers' cell rates (the mapping is linear, so
#     blending after it is blending the pixels), and a step adds its exact
#     integral, Σ (r_ik·sa + r_i,k+1·sb)·A_i over the pieces of [t, t + dt]
#     between layer times (`_foreach_linear`).
#     The input up to t is the same sum with Q_k = Σ_i r_ik·A_i (m³/s) for
#     r_ik, computed for every layer at start-up — analytic in t.

# ---------------------------------------------------------------------------
# Sources
# ---------------------------------------------------------------------------

abstract type AbstractRainGridSource end

# Interface:
#   rain_grid_geometry(src) → (; gt, nx, ny, proj)   pixel grid (GDAL geotransform, size, WKT)
#   rain_grid_starts(src)   → Vector{Float64}        interval start times (s from the run's start)
#   rain_grid_rates(src, k) → Array (nx × ny)        rates (m/s) of layer k (over its interval,
#                                                    or at its time); NaN = nodata
#   rain_grid_quantity(src) → Symbol                 :rate | :depth_per_interval (what the file holds)
# Pixel order as ArchGDAL reads a band: column c (west → east), row r (north →
# south), 0-based, at linear index c + 1 + r·nx (mesh/RasterCells.jl).

"""
    NetCDFRainSource(path; variable = nothing, units = nothing, quantity = nothing,
                     time_stamp = :interval_start, crs = nothing)

Gridded rain in a netCDF file: a variable over (x, y, time) — any order of
the three dimensions; `x`/`lon`/`longitude`/`easting`, `y`/`lat`/`latitude`/
`northing`, `time`/`t`; cell-centre coordinates, evenly spaced, `y` either
way. `variable` defaults to the file's only 3-D variable. Unit (`units`, which
overrides the `units` attribute: --rainfall-units), the CRS (the global or the variable's `crs` /
`spatial_ref` attribute, a CF `grid_mapping` variable's `crs_wkt` /
`spatial_ref`, the coordinate variables' `spatial_ref`, or `crs`; WGS 84 for
lon/lat coordinates) and the time unit (the `time` variable's `units`:
seconds | minutes | hours | days [since …]; hours if absent, as LISFLOOD-FP)
from the file. The time values are the interval starts in seconds from the
start of the run (as LISFLOOD-FP: the reference date of `… since` is not used).
"""
struct NetCDFRainSource <: AbstractRainGridSource
    path       :: String
    variable   :: String
    conv       :: RainConvention
    units      :: String
    starts     :: Vector{Float64}       # interval starts (s)
    lengths    :: Vector{Float64}       # interval lengths (s)
    gt         :: Vector{Float64}
    nx         :: Int
    ny         :: Int
    proj       :: String                # WKT
    dims       :: NTuple{3,Int}         # positions of x, y, time in the variable's dimensions
    flip_y     :: Bool                  # y ascending in the file: rows reversed on reading
end

function _ncdatasets()
    if !isdefined(Main, :NCDatasets)
        try
            @eval Main import NCDatasets
        catch err
            error("--rainfall-grid needs NCDatasets.jl (in the project environment): $err")
        end
    end
    return Base.invokelatest(getglobal, Main, :NCDatasets)     # (a binding newer than this world)
end

const _X_NAMES = ("x", "lon", "longitude", "easting", "projection_x_coordinate")
const _Y_NAMES = ("y", "lat", "latitude", "northing", "projection_y_coordinate")
const _T_NAMES = ("time", "t")

function _crs_wkt(s::AbstractString)
    s = strip(s)
    startswith(uppercase(s), "EPSG:") && return ArchGDAL.toWKT(ArchGDAL.importEPSG(parse(Int, s[6:end])))
    startswith(s, "+") && return ArchGDAL.toWKT(ArchGDAL.importPROJ4(String(s)))
    return ArchGDAL.toWKT(ArchGDAL.importWKT(String(s)))            # (checks it parses)
end

function NetCDFRainSource(path::AbstractString; variable::Union{AbstractString,Nothing} = nothing,
                          units::Union{AbstractString,Nothing} = nothing,
                          quantity::Union{Symbol,Nothing} = nothing,
                          time_stamp::Symbol = :interval_start,
                          crs::Union{AbstractString,Nothing} = nothing)
    isfile(path) || error("rainfall grid not found: $path")
    m = Base.invokelatest(_nc_meta, _ncdatasets(), String(path), variable)
    u = something(units, m.units, "")
    isempty(u) && error("gridded rain $path: variable '$(m.variable)' has no units attribute; " *
                        "give them with --rainfall-units (e.g. mm for depths per interval, mm/h for rates)")
    conv = rain_convention(u; quantity, time_stamp)
    proj = if crs !== nothing
        _crs_wkt(crs)
    elseif m.crs !== nothing
        _crs_wkt(m.crs)
    elseif lowercase(m.xname) in ("lon", "longitude")
        ArchGDAL.toWKT(ArchGDAL.importEPSG(4326))
    else
        error("gridded rain $path: no CRS in the file (crs / spatial_ref / grid_mapping attributes); give one")
    end
    x, y = m.x, m.y
    nx, ny = length(x), length(y)
    (nx >= 2 && ny >= 2) || error("gridded rain $path: needs at least 2 × 2 pixels")
    dx = (x[end] - x[1]) / (nx - 1); dy = (y[end] - y[1]) / (ny - 1)
    tol = 1e-6 * max(abs(dx), abs(dy))
    (all(k -> abs(x[k+1] - x[k] - dx) <= tol, 1:nx-1) && all(k -> abs(y[k+1] - y[k] - dy) <= tol, 1:ny-1)) ||
        error("gridded rain $path: x and y must be evenly spaced")
    dx > 0 || error("gridded rain $path: x must increase")
    flip = dy > 0                               # rows north → south as GDAL
    ytop = flip ? y[end] : y[1]
    gt = [x[1] - dx / 2, dx, 0.0, ytop + abs(dy) / 2, 0.0, -abs(dy)]
    st = m.times .* m.t_mult
    issorted(st; lt = <=) || error("gridded rain $path: times must be strictly increasing")
    length(st) >= 2 || conv.quantity === :rate ||
        error("gridded rain $path: one layer of depths has no interval length")
    return NetCDFRainSource(String(path), m.variable, conv, u, st, rain_interval_lengths(st),
                            gt, nx, ny, proj, m.dims, flip)
end

function _nc_attr(v, names)
    for n in names
        haskey(v.attrib, n) && return string(v.attrib[n])
    end
    return nothing
end

function _nc_meta(NC, path::String, variable)
    NC.NCDataset(path, "r") do ds
        var = if variable !== nothing
            haskey(ds, variable) || error("gridded rain $path: no variable '$variable' (variables: $(join(keys(ds), ", ")))")
            String(variable)
        else
            c = [k for k in keys(ds) if ndims(ds[k]) == 3]
            length(c) == 1 || error("gridded rain $path: $(length(c)) three-dimensional variables " *
                                    "($(join(c, ", "))); choose one with FILE:VARIABLE")
            c[1]
        end
        v = ds[var]
        dn = collect(NC.dimnames(v))
        length(dn) == 3 || error("gridded rain $path: '$var' must have three dimensions (x, y, time)")
        find(names) = findfirst(d -> lowercase(d) in names, dn)
        ix, iy, it = find(_X_NAMES), find(_Y_NAMES), find(_T_NAMES)
        (ix === nothing || iy === nothing || it === nothing) &&
            error("gridded rain $path: cannot tell x, y and time apart in the dimensions $(dn) of '$var'")
        coord(d) = haskey(ds, d) ? Float64.(collect(ds[d][:])) : error("gridded rain $path: no coordinate variable '$d'")
        x = coord(dn[ix]); y = coord(dn[iy])
        tv = haskey(ds, dn[it]) ? ds[dn[it]] : error("gridded rain $path: no time variable '$(dn[it])'")
        # raw time values (no CF date decoding: offsets from the run's start)
        times = Float64.(collect(tv.var[:]))
        tu = lowercase(something(_nc_attr(tv, ("units",)), "hours"))
        t_mult = startswith(tu, "s") ? 1.0 : startswith(tu, "min") ? 60.0 :
                 startswith(tu, "h") ? 3600.0 : startswith(tu, "d") ? 86400.0 :
                 error("gridded rain $path: unknown time unit '$tu'")
        crs = _nc_attr(v, ("crs", "spatial_ref", "crs_wkt"))
        if crs === nothing && haskey(v.attrib, "grid_mapping") && haskey(ds, string(v.attrib["grid_mapping"]))
            crs = _nc_attr(ds[string(v.attrib["grid_mapping"])], ("crs_wkt", "spatial_ref"))
        end
        crs === nothing && (crs = _nc_attr(ds, ("crs", "spatial_ref", "crs_wkt")))
        crs === nothing && haskey(ds, dn[ix]) && (crs = _nc_attr(ds[dn[ix]], ("spatial_ref", "crs")))
        (; variable = var, units = _nc_attr(v, ("units",)), x, y, times, t_mult, crs,
           xname = dn[ix], dims = (ix, iy, it))
    end
end

function _nc_layer(NC, src::NetCDFRainSource, k::Int)
    NC.NCDataset(src.path, "r") do ds
        v = ds[src.variable]
        ix, iy, it = src.dims
        idx = ntuple(d -> d == it ? k : Colon(), 3)
        a = v[idx...]                                   # CF scale/offset/fill applied (missing)
        ix > iy && (a = permutedims(a, (2, 1)))         # → x × y
        b = Array{Float64}(undef, size(a))
        @inbounds for j in axes(a, 2), i in axes(a, 1)
            z = a[i, src.flip_y ? size(a, 2) + 1 - j : j]
            b[i, j] = z === missing ? NaN : Float64(z)
        end
        b
    end
end

rain_grid_geometry(s::NetCDFRainSource) = (; gt = s.gt, nx = s.nx, ny = s.ny, proj = s.proj)
rain_grid_starts(s::NetCDFRainSource) = s.starts
rain_grid_quantity(s::NetCDFRainSource) = s.conv.quantity

function rain_grid_rates(s::NetCDFRainSource, k::Int)
    a = Base.invokelatest(_nc_layer, _ncdatasets(), s, k)
    f = s.conv.quantity === :rate ? s.conv.to_si : s.conv.to_si / s.lengths[k]   # depth over the interval → rate
    a .*= f
    return a
end

# ---------------------------------------------------------------------------
# Rain on the cells
# ---------------------------------------------------------------------------

"""
    RainfallGrid(src, mesh, cell_area; path = "", interp = nothing) → RainfallGrid

Gridded rain from `src` (an `AbstractRainGridSource`) on the cells of `mesh`
(in the simulation's cell order; `cell_area` the model's cell areas): the
pixel → cell weights are computed here, once, and the input rate of every
layer (`Q`, m³/s) for the mass balance. `interp` (`:linear`, `:step`;
default linear for rates, step for depths per interval: `rain_interp`): how
the layers vary in time.
"""
mutable struct RainfallGrid{S<:AbstractRainGridSource, W} <: AbstractRainfall
    src       :: S
    W         :: W                  # A5Grid.RasterCellWeights
    area      :: Vector{Float64}    # the model's cell areas
    starts    :: Vector{Float64}    # layer times (s); step: interval k = [starts[k], starts[k+1]) (the last: open)
    Q         :: Vector{Float64}    # Σ_i r_ik·A_i per layer (m³/s)
    interp    :: Symbol             # :linear | :step
    rate      :: Vector{Vector{Float64}}  # cache: the cells' rates (m/s) of layers `k_host` (two slots)
    k_host    :: Vector{Int}        # 0 = none
    dev_rate  :: Vector{Any}        # device copies of the rates (device backends), layers `k_dev`
    k_dev     :: Vector{Int}
    path      :: String
    n_dry     :: Int                # cells without rain data (outside the raster / nodata)
end

function RainfallGrid(src::AbstractRainGridSource, mesh, cell_area::AbstractVector{Float64}; path = "",
                      interp::Union{Symbol,Nothing} = nothing)
    how = rain_interp(rain_grid_quantity(src), interp; what = "the rain grid $path")
    g = rain_grid_geometry(src)
    W = A5Grid.raster_cell_weights(mesh, g.gt, g.nx, g.ny, g.proj)
    st = rain_grid_starts(src)
    nc = length(cell_area)
    r = RainfallGrid(src, W, Vector{Float64}(cell_area), Vector{Float64}(st), zeros(length(st)), how,
                     [zeros(nc), zeros(nc)], [0, 0], Any[nothing, nothing], [0, 0], String(path), 0)
    n_part = 0
    for k in eachindex(st)
        rk = _rain_cells!(r, k)
        r.Q[k] = _rain_layer_Q(r, rk)
        if k == 1                                   # cells the raster does not cover (first layer)
            pix = rain_grid_rates(src, 1)
            for i in eachindex(cell_area)
                rng = W.ptr[i]:(W.ptr[i+1] - 1)
                covered = sum(j -> isfinite(pix[W.pix[j]]) ? W.w[j] : 0.0, rng; init = 0.0)
                covered <= 1e-9 * W.cell_area[i] ? (r.n_dry += 1) :
                    covered < (1 - 1e-6) * W.cell_area[i] && (n_part += 1)
            end
        end
    end
    r.n_dry > 0 && @warn "Gridded rain: $(r.n_dry) of $(length(cell_area)) cells lie outside the " *
                         "rain raster or on its nodata pixels: they get no rain"
    n_part > 0 && @warn "Gridded rain: $n_part cells are only partly covered by the rain raster " *
                        "(or partly on nodata): they get the rain of the covered part, spread over the cell"
    return r
end

_rain_layer_Q(r::RainfallGrid, rk::Vector{Float64}) = sum(i -> rk[i] * r.area[i], eachindex(rk); init = 0.0)

# 0.20.0: no rain on inert cells. run_flood_model builds the grid on
# `rain_cell_area` already (a no-op here); a grid built on the plain cell areas
# gets the inert cells' areas set to 0 and its layer inputs Q recomputed.
function rain_mask!(r::RainfallGrid, A::AbstractVector{Float64})
    length(A) == length(r.area) || throw(DimensionMismatch("rain areas: $(length(A)) cells, grid $(length(r.area))"))
    any(i -> A[i] == 0.0 && r.area[i] != 0.0, eachindex(A)) || return nothing
    @inbounds for i in eachindex(A)
        A[i] == 0.0 && (r.area[i] = 0.0)
    end
    fill!(r.k_host, 0); rain_reset!(r)
    for k in eachindex(r.starts)
        r.Q[k] = _rain_layer_Q(r, _rain_cells!(r, k))
    end
    return nothing
end

# Two-slot cache (host and device): the slot holding layer k, and whether it
# must be filled; a new layer goes in the slot that does not hold `keep`.
function _rain_slot(ks::Vector{Int}, k::Int, keep::Int)
    ks[1] == k && return 1, false
    ks[2] == k && return 2, false
    return (ks[1] == keep && keep != 0 ? 2 : 1), true
end

# the cells' rates of layer k: r_i = Σ_p r_p·w_ip / A_i (kept unless `keep` needs the slot)
function _rain_cells!(r::RainfallGrid, k::Int; keep::Int = 0)
    j, load = _rain_slot(r.k_host, k, keep)
    load || return r.rate[j]
    rate = r.rate[j]
    I = A5Grid.cell_integrals(r.W, rain_grid_rates(r.src, k))
    @inbounds for i in eachindex(rate)
        rate[i] = r.area[i] > 0.0 ? I[i] / r.area[i] : 0.0
    end
    r.k_host[j] = k
    return rate
end

"The layer at or before time t (0: before the first) — a pure function of t."
rain_interval(r::RainfallGrid, t::Float64) = searchsortedlast(r.starts, t)

_foreach_interval(f, r::RainfallGrid, a::Float64, b::Float64) = _foreach_interval(f, r.starts, a, b)

# the input over [a, b] (m³): Σ_i of the cells' integrals (analytic in a, b)
function _rain_volume(r::RainfallGrid, a::Float64, b::Float64)
    v = Ref(0.0)
    if r.interp === :step
        _foreach_interval((k, s) -> (v[] += r.Q[k] * s), r, a, b)
    else
        _foreach_linear(r.starts, a, b) do k, sa, k2, sb
            v[] += k2 == 0 ? r.Q[k] * sa : r.Q[k] * sa + r.Q[k2] * sb
        end
    end
    return v[]
end

rain_step_volume(r::RainfallGrid, t::Float64, dt::Float64, area_total::Float64) = _rain_volume(r, t, t + dt)

rain_cumulative_volume(r::RainfallGrid, cell_areas::AbstractVector{Float64}, t::Float64) = _rain_volume(r, 0.0, t)

function _apply_rain!(state::FlowState, r::RainfallGrid, t::Float64, dt::Float64,
                      A::AbstractVector{Float64} = state.cell_area)
    if r.interp === :step
        _foreach_interval(r, t, t + dt) do k, s
            rate = _rain_cells!(r, k)
            @inbounds for i in eachindex(state.cell_ids)
                state.volume[i] += rate[i] * s * A[i]
            end
        end
        return nothing
    end
    _foreach_linear(r.starts, t, t + dt) do k, sa, k2, sb
        ra = _rain_cells!(r, k; keep = k2)
        if k2 == 0
            @inbounds for i in eachindex(state.cell_ids)
                state.volume[i] += ra[i] * sa * A[i]
            end
        else
            rb = _rain_cells!(r, k2; keep = k)
            @inbounds for i in eachindex(state.cell_ids)
                state.volume[i] += (ra[i] * sa + rb[i] * sb) * A[i]
            end
        end
    end
    return nothing
end

"Forget the device copies (a new run uploads the rates at its first step)."
rain_reset!(r::RainfallGrid) = (fill!(r.dev_rate, nothing); fill!(r.k_dev, 0); nothing)

function rain_describe(r::RainfallGrid)
    n = length(r.starts)
    tot = _rain_volume(r, r.starts[1], r.starts[end])
    how = r.interp === :linear ? "rates linear in time between the layers, the first held before and the last after" :
          rain_grid_quantity(r.src) === :rate ? "rates constant over each interval, the last held" :
          "depths per interval, each spread over its interval, the last at the rate over the previous interval, held"
    return "rainfall grid $(r.path): $(n) layers from t = $(r.starts[1]) s ($how), " *
           "$(r.W.nx)×$(r.W.ny) pixels, $(length(r.W.w)) cell ∩ pixel weights; " *
           "$(round(tot, sigdigits = 6)) m³ on the mesh up to t = $(r.starts[end]) s" *
           (r.Q[end] > 0 ? ", then $(round(r.Q[end], sigdigits = 4)) m³/s held" : "")
end
