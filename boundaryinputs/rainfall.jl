# boundaryinputs/rainfall.jl
# --------------------------
# Time-varying rainfall over the whole domain (0.11.2).
#
#   RainfallSeries — spatially uniform rain from a time series
#                    (--rainfall-series FILE[:SERIES]): LISFLOOD-FP .rain or
#                    .bdy file, or a two-column CSV; mm/h against time by
#                    default, linear between the knots, flat outside them (the
#                    convention of LISFLOOD-FP's `rainfall` keyword).
#   RainfallGrid   — gridded rain (--rainfall-grid FILE.nc[:VARIABLE]):
#                    boundaryinputs/rainfall_grid.jl.
#
# What the values are (both inputs; --rainfall-units overrides the file):
#   - a *rate* (mm/h, mm/s, kg m-2 s-1, m/s): with --rainfall-interp linear
#     (the default for rates) the rate at the instant of each time stamp,
#     linear between them, the first value held before the first time and the
#     last after the last; with `step` the rate over [t_k, t_k+1), constant;
#   - a *depth per interval* (mm, m, kg m-2; LISFLOOD-FP's dynamic rain): the
#     depth that fell over [t_k, t_k+1), spread at a constant rate — always
#     `step`. The last value: the rate over the previous interval's length.
#   With `step` (rates or depths) there is no rain before the first time and
#   the last rate is held after the last.
#
# Both apply over a step [t, t + dt] the exact integral of their rate over
# that interval (rain_depth / the grid's interval overlaps), so the volume
# the stepping adds (`vol_applied`) and the cumulative input
# (`rain_cumulative_volume`, in `total_cumulative_input`) agree to round-off.
# The constant `--rainfall R` keeps its own code path (bit-identical results).
#
# Interface of an `AbstractRainfall` (used by run_simulation!):
#   _apply_rain!(state, rain, t, dt[, A])           CPU: add the step's volume to every cell
#   _device_rain!(dev, rain, t, dt)                 device backends (device_run.jl)
#   rain_step_volume(rain, t, dt, area_total) → m³  accounting: the volume of the step
#   rain_cumulative_volume(rain, cell_areas, t) → m³  the exact input over [0, t]
#   rain_describe(rain) → String                    one line for the log
#   rain_reset!(rain)                               at the start of each run (device copies)
#   rain_mask!(rain, A)                             the rain areas of the run (inert cells: 0)
#
# Inert cells get no rain (0.20.0): every kind of rain (constant, series,
# grid) falls on `rain_cell_area(state, sgs)` — the cell areas with 0 on the
# cells that carry no flux (a NaN bed: a raster's nodata pixels kept as cells,
# DGGS cells beyond the DEM), and the accounting counts the same areas. Before
# 0.20.0 such cells filled up without end and their rain was counted as input.

abstract type AbstractRainfall end

"Called at the start of every run: drop state kept between steps (device copies)."
rain_reset!(::AbstractRainfall) = nothing

"Make the rain's own record of the cell areas (if any) agree with `A` (`rain_cell_area`)."
rain_mask!(::AbstractRainfall, A::AbstractVector{Float64}) = nothing

"""
    cell_inert(state, i, sgs) → Bool

Cell `i` is inert: no flux crosses its faces and it holds no water — a NaN
bed (a raster's nodata pixel kept as a cell, `--keep-nodata`; a DGGS cell
beyond the DEM), no positive area, or (`sgs`: an SGS run) a table without DEM
pixels. The criterion of `apply_start_depth!` (boundaryinputs/start_depth.jl).
"""
@inline cell_inert(state::FlowState, i::Int, sgs::Bool) =
    @inbounds isnan(state.elevation[i]) || !(state.cell_area[i] > 0.0) ||
              (sgs && !isempty(state.sgs_tables) && isnan(state.sgs_tables[i].z_min))

"""
    rain_cell_area(state, sgs) → Vector{Float64}

The area each cell takes rain over (0.20.0): its plan area, and 0 on an
inert cell (`cell_inert`). On a mesh without inert cells this is
`state.cell_area` itself — the same object, so the rain and its accounting
are bit for bit those of the cell areas.
"""
function rain_cell_area(state::FlowState, sgs::Bool)
    n = length(state.cell_area)
    any(i -> cell_inert(state, i, sgs), 1:n) || return state.cell_area
    return Float64[cell_inert(state, i, sgs) ? 0.0 : state.cell_area[i] for i in 1:n]
end

"A warning at set-up for point sources (inflows, injections, rain points) on inert cells: their water stays there."
function _warn_inert_sources(state::FlowState, sources, sgs::Bool)
    bad = [s for s in sources if hasproperty(s, :cell_index) && 1 <= s.cell_index <= length(state.cell_area) &&
                                  cell_inert(state, s.cell_index, sgs)]
    isempty(bad) && return nothing
    names = join(("$(applicable(source_label, s) ? source_label(s) : nameof(typeof(s))) (cell $(s.cell_index))"
                  for s in first(bad, 5)), ", ")
    @warn "$(length(bad)) point source(s) on inert cells (NaN bed or no area: no flux leaves them), " *
          "their water stays there: $names$(length(bad) > 5 ? ", …" : "")"
    return nothing
end

# ---------------------------------------------------------------------------
# Conventions (series and grids): what a value is, how it varies in time
# ---------------------------------------------------------------------------

"""
    RainConvention(quantity, to_si, time_stamp, per)

How rain values become rain rates:
  - `quantity`: `:depth_per_interval` (the depth that fell over the
    interval, e.g. mm in 6 h), `:rate` (a rate), or `:depth_since_reference`
    (accumulated since a reference time — ERA5-Land `tp`; not implemented);
  - `to_si`: factor to m (depths) or m/s (rates), `1 / per`;
  - `time_stamp`: `:interval_start` (a value's time is the start of its
    interval: LISFLOOD-FP) or `:interval_end` (not implemented);
  - `per`: the divisor to m or m/s (value / per; series use it, so mm/h is
    divided by 3 600 000 as before 0.11.2).
"""
struct RainConvention
    quantity   :: Symbol
    to_si      :: Float64
    time_stamp :: Symbol
    per        :: Float64
end
const RainGridConvention = RainConvention

const _RAIN_UNITS = Dict(                          # unit → (quantity, divisor to m or m/s)
    "mm" => (:depth_per_interval, 1000.0), "m" => (:depth_per_interval, 1.0),
    "kg m-2" => (:depth_per_interval, 1000.0), "kg/m2" => (:depth_per_interval, 1000.0),
    "mm/h" => (:rate, 3_600_000.0), "mm h-1" => (:rate, 3_600_000.0),
    "mm/hr" => (:rate, 3_600_000.0), "mm hr-1" => (:rate, 3_600_000.0),
    "mm/s" => (:rate, 1000.0), "mm s-1" => (:rate, 1000.0),
    "kg m-2 s-1" => (:rate, 1000.0), "kg/m2/s" => (:rate, 1000.0),
    "m/s" => (:rate, 1.0), "m s-1" => (:rate, 1.0))

"The rain units understood (sorted), for messages and --help."
rain_units_known() = sort(collect(keys(_RAIN_UNITS)))

"""
    rain_convention(units; quantity = nothing, time_stamp = :interval_start) → RainConvention

The convention for values in `units` (mm, m, kg m-2: depths per interval;
mm/h, mm/s, kg m-2 s-1, m/s: rates). `quantity` overrides what the unit
implies (`:depth_since_reference` for accumulations since a reference time).
"""
function rain_convention(units::AbstractString; quantity::Union{Symbol,Nothing} = nothing,
                         time_stamp::Symbol = :interval_start)
    u = lowercase(strip(replace(units, r"\s+" => " ")))
    haskey(_RAIN_UNITS, u) ||
        error("rain: unknown unit '$units' (known: $(join(rain_units_known(), ", ")))")
    q, per = _RAIN_UNITS[u]
    q = something(quantity, q)
    q in (:depth_per_interval, :rate, :depth_since_reference) ||
        throw(ArgumentError("rain: unknown quantity :$q"))
    q === :depth_since_reference &&
        error("rain: accumulations since a reference time (e.g. ERA5-Land tp) are not " *
              "implemented yet — difference the layers first (depth per interval)")
    time_stamp === :interval_start ||
        error("rain: time stamps at the end of the intervals are not implemented yet " *
              "(LISFLOOD-FP's convention: the start)")
    return RainConvention(q, 1 / per, time_stamp, per)
end

"""
    rain_interp(quantity, interp; what = "rain") → :linear | :step

The interpolation in time for values of `quantity`: `interp` (`:linear`,
`:step`) or, when `nothing`, the default — `:linear` for rates, `:step` for
depths per interval. Depths per interval with `:linear` are an error: a depth
over an interval has no value at an instant to interpolate.
"""
function rain_interp(quantity::Symbol, interp::Union{Symbol,Nothing}; what::AbstractString = "rain")
    interp === nothing && return quantity === :rate ? :linear : :step
    interp in (:linear, :step) ||
        throw(ArgumentError("--rainfall-interp must be 'linear' or 'step' (got '$interp')"))
    interp === :linear && quantity !== :rate &&
        throw(ArgumentError("--rainfall-interp linear: $what holds depths per interval (the rain " *
                            "over [t_k, t_k+1)), which have no value at an instant to interpolate " *
                            "between; they are spread at a constant rate over their interval " *
                            "('step', their default). If the values are rates, give their unit " *
                            "with --rainfall-units (e.g. mm/h)."))
    return interp
end

"""
    rain_interval_lengths(starts) → Vector{Float64}

The length of each interval: t_k+1 − t_k, and for the last value the length of
the one before (LISFLOOD-FP: its depth is spread at that rate, held after it).
"""
function rain_interval_lengths(starts::AbstractVector{Float64})
    n = length(starts)
    n >= 2 && return [starts[min(k + 1, n)] - starts[k - (k == n)] for k in 1:n]
    return [NaN]
end

# Σ over the intervals [ts[k], ts[k+1]) (the last open) that overlap [a, b] of
# f(k, overlap length); nothing before ts[1]. Step rain (series and grids).
function _foreach_interval(f, ts::AbstractVector{Float64}, a::Float64, b::Float64)
    b > a || return nothing
    n = length(ts)
    k = max(searchsortedlast(ts, a), 1)
    while k <= n
        lo = max(a, ts[k]); hi = k < n ? min(b, ts[k+1]) : b
        hi > lo && f(k, hi - lo)
        (k < n && ts[k+1] < b) || break
        k += 1
    end
    return nothing
end

# Linear rain between the times ts, the first value held before them and the
# last after: calls f(k, sa, k2, sb) for each piece of [a, b] between two
# times, so that the piece's integral of the values v is v[k]·sa + v[k2]·sb
# exactly (k2 = 0: one value held, sb = 0). Gridded linear rates.
function _foreach_linear(f, ts::AbstractVector{Float64}, a::Float64, b::Float64)
    b > a || return nothing
    n = length(ts)
    p = a
    if p < ts[1]                                       # before the first time: the first value
        hi = min(b, ts[1])
        f(1, hi - p, 0, 0.0)
        p = hi
        p >= b && return nothing
    end
    k = searchsortedlast(ts, p)                        # ts[k] ≤ p
    while p < b
        if k >= n                                      # after the last time: the last value
            f(n, b - p, 0, 0.0)
            break
        end
        hi = min(b, ts[k+1])
        L = ts[k+1] - ts[k]
        s = hi - p
        # ∫ of (1 − θ) and θ over [p, hi], θ = (τ − ts[k]) / L
        sb = s * 0.5 * ((p - ts[k]) + (hi - ts[k])) / L
        sa = s * 0.5 * ((ts[k+1] - p) + (ts[k+1] - hi)) / L
        f(k, sa, k + 1, sb)
        p = hi
        k += 1
    end
    return nothing
end

# ---------------------------------------------------------------------------
# Spatially uniform series
# ---------------------------------------------------------------------------

"""
    RainfallSeries(t_s, rate_m_per_s; path = "", name = "", interp = :linear,
                   quantity = :rate)

A spatially uniform rain rate given at knots `t_s` (seconds from the start of
the run, strictly increasing).

`interp = :linear` (the default): the rate at each knot, linear between the
knots, the first and last value held before and after them — LISFLOOD-FP's
convention for its uniform time-varying rainfall (`rainfall` keyword: the
series interpolated linearly in time, the end values held). LISFLOOD-FP
samples the rate at the start of each step; FloodA5 applies the exact
integral of the rate over the step.

`interp = :step`: `rate[k]` over [t_k, t_k+1), the last held after t_n, no rain
before t_1 (as the gridded rain). `quantity` (`:rate` or `:depth_per_interval`)
only says what the file held — for depths `rate[k]` is the depth over the
interval divided by its length (`read_rainfall_series`); they need `:step`.
"""
struct RainfallSeries <: AbstractRainfall
    t_s      :: Vector{Float64}   # knot times (s from the start of the run), strictly increasing
    rate     :: Vector{Float64}   # rate at the knots (linear) or over the intervals (step), m/s, ≥ 0
    path     :: String            # source file (for the log)
    name     :: String            # series name (.bdy) or file stem
    interp   :: Symbol            # :linear | :step
    quantity :: Symbol            # :rate | :depth_per_interval (what the file held)
    function RainfallSeries(t_s::AbstractVector{<:Real}, rate::AbstractVector{<:Real};
                            path::AbstractString = "", name::AbstractString = "",
                            interp::Symbol = :linear, quantity::Symbol = :rate)
        length(t_s) == length(rate) ||
            throw(ArgumentError("rainfall series: $(length(t_s)) times but $(length(rate)) values"))
        isempty(t_s) && throw(ArgumentError("rainfall series $path: no values"))
        all(isfinite, t_s) && all(isfinite, rate) ||
            throw(ArgumentError("rainfall series $path: non-finite time or value"))
        all(>=(0.0), rate) ||
            throw(ArgumentError("rainfall series $path: negative rain rates are not allowed"))
        all(k -> t_s[k+1] > t_s[k], 1:length(t_s)-1) ||
            throw(ArgumentError("rainfall series $path: times must be strictly increasing"))
        quantity in (:rate, :depth_per_interval) ||
            throw(ArgumentError("rainfall series $path: unknown quantity :$quantity"))
        rain_interp(quantity, interp; what = "rainfall series $path")       # (checks the pair)
        new(Float64.(t_s), Float64.(rate), String(path), String(name), interp, quantity)
    end
end

"The rain rate (m/s) at time `t`."
function rain_rate(r::RainfallSeries, t::Real)
    r.interp === :linear && return _interp_hydrograph(r.t_s, r.rate, Float64(t))
    k = searchsortedlast(r.t_s, Float64(t))
    return k == 0 ? 0.0 : r.rate[k]
end

"""
    rain_depth(r::RainfallSeries, a, b) → Float64

The exact integral of the rate over [a, b] (m of water; 0 if b ≤ a): linear,
the series is piecewise linear, so each piece between knots integrates exactly
as its length × the mean of its end rates; step, Σ rate × overlap.
"""
function rain_depth(r::RainfallSeries, a::Float64, b::Float64)
    b > a || return 0.0
    if r.interp === :step
        d = Ref(0.0)
        _foreach_interval((k, s) -> (d[] += r.rate[k] * s), r.t_s, a, b)
        return d[]
    end
    ts, q = r.t_s, r.rate
    n = length(ts)
    d = 0.0
    p = a
    # before the first knot: the first rate, held
    if p < ts[1]
        q1 = min(b, ts[1])
        d += q[1] * (q1 - p)
        p = q1
        p >= b && return d
    end
    k = searchsortedlast(ts, p)          # ts[k] ≤ p
    while p < b
        if k >= n                        # after the last knot: the last rate, held
            d += q[n] * (b - p)
            break
        end
        q1 = min(b, ts[k+1])
        d += (q1 - p) * 0.5 * (rain_rate(r, p) + rain_rate(r, q1))
        p = q1
        k += 1
    end
    return d
end

rain_step_volume(r::RainfallSeries, t::Float64, dt::Float64, area_total::Float64) =
    rain_depth(r, t, t + dt) * area_total

rain_cumulative_volume(r::RainfallSeries, cell_areas::AbstractVector{Float64}, t::Float64) =
    rain_depth(r, 0.0, t) * sum(a for a in cell_areas if a > 0.0; init = 0.0)

function _apply_rain!(state::FlowState, r::RainfallSeries, t::Float64, dt::Float64,
                      A::AbstractVector{Float64} = state.cell_area)
    d = rain_depth(r, t, t + dt)
    d > 0.0 || return nothing
    # V[i] += d·A[i], on the CPU threads (the device's body; audit WP C)
    foreach_index!(CPUThreads(), length(state.volume), _rain_k!, state.volume, A, d)
    return nothing
end

function rain_describe(r::RainfallSeries)
    tot = rain_depth(r, r.t_s[1], r.t_s[end]) * 1000
    how = r.interp === :linear ? "rates linear in time; the end rates held outside" :
          r.quantity === :rate ? "rates constant over each interval; none before the first time, the last held" :
          "depths per interval, each spread over its interval; none before the first time, " *
          "the last at the rate over the previous interval, held"
    return "rainfall series '$(r.name)' from $(r.path): $(length(r.t_s)) knots, " *
           "t = $(r.t_s[1])…$(r.t_s[end]) s, peak $(round(maximum(r.rate) * 3.6e6, sigdigits = 4)) mm/h, " *
           "$(round(tot, sigdigits = 4)) mm between the first and last knot ($how)"
end

# ---------------------------------------------------------------------------
# Reading a series: --rainfall-series FILE[:SERIES]
# ---------------------------------------------------------------------------

"""
    read_rainfall_series(path; series = nothing, units = nothing, interp = nothing) → RainfallSeries

Rain against time — rates in mm/h unless `units` says otherwise (any unit of
`rain_convention`: `mm` for depths per interval, LISFLOOD-FP's dynamic-rain
convention) — interpolated as `interp` (`:linear`, `:step`; by default
linear for rates, step for depths: `rain_interp`), from
  - a LISFLOOD-FP `.rain` file (its `rainfall` keyword's format): a first line
    that is skipped, a line `N UNIT` (UNIT seconds | minutes | hours | days),
    then N lines `RATE TIME`;
  - a LISFLOOD-FP `.bdy` file: one or more named series (`NAME`, `N UNIT`,
    N lines `RATE TIME`); `series` picks one (required if there are several);
  - anything else: a two-column CSV / whitespace table `TIME_S, RATE_MM_H`
    (time in seconds; a header line is skipped).
"""
function read_rainfall_series(path::AbstractString; series::Union{AbstractString,Nothing} = nothing,
                              units::Union{AbstractString,Nothing} = nothing,
                              interp::Union{Symbol,Nothing} = nothing)
    isfile(path) || error("rainfall series file not found: $path")
    u = something(units, "mm/h")
    conv = rain_convention(u)
    how = rain_interp(conv.quantity, interp; what = "rainfall series $path (units '$u')")
    ext = lowercase(last(splitext(path)))
    t, v, name = if ext == ".rain"
        series === nothing || @warn "rainfall series: $path holds one series; ':$series' ignored"
        (_read_lisflood_rain(path)..., splitext(basename(path))[1])
    elseif ext == ".bdy"
        all = read_timeseries(LisfloodBDYReader(String(path)))
        key = if series !== nothing
            haskey(all, series) ||
                error("rainfall series '$series' not in $path (series: $(join(sort(collect(keys(all))), ", ")))")
            String(series)
        elseif length(all) == 1
            first(keys(all))
        else
            error("$path holds $(length(all)) series ($(join(sort(collect(keys(all))), ", "))): " *
                  "choose one with --rainfall-series $path:NAME")
        end
        (all[key]..., key)
    else
        series === nothing || @warn "rainfall series: $path holds one series; ':$series' ignored"
        d = read_timeseries(TwoColumnCSVReader(String(path)))
        (first(values(d))..., first(keys(d)))
    end
    rate = v ./ conv.per                                     # → m/s (rates) or m (depths)
    if conv.quantity === :depth_per_interval
        length(t) >= 2 || error("rainfall series $path: one depth has no interval length (needs two times)")
        rate = rate ./ rain_interval_lengths(Float64.(t))    # depth over the interval → rate
    end
    return RainfallSeries(t, rate; path = String(path), name = name, interp = how,
                          quantity = conv.quantity)
end

# LISFLOOD-FP .rain (LoadRain → LoadTimeSeries with the first line skipped):
# then `N UNIT` and N rows `VALUE TIME`; blank and '#' lines ignored.
function _read_lisflood_rain(path::AbstractString)
    lines = [strip(l) for l in readlines(path)[2:end]]
    lines = filter(l -> !isempty(l) && !startswith(l, '#'), lines)
    isempty(lines) && error("rainfall series $path: no 'N UNIT' line after the first line")
    hdr = split(lines[1])
    n = tryparse(Int, hdr[1])
    n === nothing && error("rainfall series $path: expected 'N UNIT' on the second line, got '$(lines[1])'")
    unit = length(hdr) >= 2 ? lowercase(hdr[2]) : "seconds"
    mult = unit in ("second", "seconds") ? 1.0 : unit in ("minute", "minutes") ? 60.0 :
           unit in ("hour", "hours") ? 3600.0 : unit in ("day", "days") ? 86400.0 :
           (@warn "rainfall series $path: unknown time unit '$unit' (taken as seconds)"; 1.0)
    length(lines) - 1 >= n || error("rainfall series $path: $n rows announced, $(length(lines) - 1) found")
    v = Vector{Float64}(undef, n); t = Vector{Float64}(undef, n)
    for k in 1:n
        p = split(lines[k+1])
        length(p) >= 2 || error("rainfall series $path: row $k is not 'RATE TIME': '$(lines[k+1])'")
        v[k] = parse(Float64, p[1]); t[k] = parse(Float64, p[2]) * mult
    end
    return t, v
end
