# boundaryinputs/source_dt.jl
# ---------------------------
# The source-aware time step (0.26.0, `--dt-source on|off`, default on).
#
# The run loop chooses Δt from the state at the start of a step, before the
# step's sources are added (`--source-order pre`) or with them still to come
# (`post`). A dry cell sets no limit, so on a dry domain the step is `--dt-max`
# long (60 s by default): an inflow of 100 m³/s then puts 6000 m³ into one
# cell before any face has seen it — 15 m of water on a 20 m cell, 6 km on a
# 1 m cell — and the step that routes it was never sized for it.
#
# The bound here needs no state. A source that adds depth at the rate
# ρ (m/s; Q/A for a point source of discharge Q in a cell of plan area A, the
# rain rate for rain) leaves h = ρ·Δt in a dry cell after one step; the CFL
# step of that film, Δt ≤ C·ℓ/√(g·h) with the cell's CFL length ℓ, holds for
# the step that made it when
#
#     Δt³ ≤ C²·ℓ² / (g·ρ)          (point source: C²·ℓ²·A / (g·Q))
#
# ℓ is the length of the model's own Δt rule: 4A/P (`state.cell_length`) for
# standard flow and SGS, A/P for SWE (its Δt is C·A/Σ_f w_f·s_f). Sources in
# the same cell add up, and rain falling on a source's cell adds its rate.
# Rain alone: the smallest ℓ of the cells it falls on and its largest rate
# over the step — a thin film on a fine mesh (100 mm/h on 1 m cells: 12 s).
#
# It is evaluated on the host from the sources alone, so it is the same for
# every flow model and backend (CPU, GPU; a device run needs no sync for it),
# and it is not state: nothing of it goes into a checkpoint. It bounds the
# step by what the sources add in it; water already in the cell is the CFL
# step's business (the two together keep √(g·h)·Δt/ℓ of a source's cell under
# √2·C at worst). SGS: A is the cell's plan area — water entering a sub-grid
# channel stands deeper than Q·Δt/A, and its Δt rule sees that the step after.

"""
    source_dt(ρ, ℓ, courant) → Float64

The longest step whose own dose keeps the CFL condition: Δt = ∛(C²·ℓ²/(g·ρ))
for a source adding depth at the rate `ρ` (m/s) to a cell of CFL length `ℓ`
(m). `Inf` without a source (ρ ≤ 0) or a length.
"""
@inline source_dt(ρ::Float64, ℓ::Float64, courant::Float64) =
    ρ > 0.0 && ℓ > 0.0 && isfinite(ρ) ? cbrt(courant^2 * ℓ^2 / (_G * ρ)) : Inf

"`source_dt` of a point source of discharge `Q` (m³/s) in a cell of plan area `A` (m²)."
@inline source_dt(Q::Float64, A::Float64, ℓ::Float64, courant::Float64) =
    A > 0.0 ? source_dt(Q / A, ℓ, courant) : Inf

"The CFL length of cell `i`: 4A/P (standard flow, SGS; √A without `cell_length`), A/P for SWE."
function _source_cfl_length(state::FlowState, i::Int, swe::Bool)
    A = state.cell_area[i]
    A > 0.0 || return 0.0
    if swe
        sw = state.swe
        return sw !== nothing && sw.perim[i] > 0.0 ? A / sw.perim[i] : 0.25 * sqrt(A)
    end
    ℓ = length(state.cell_length) == length(state.cell_area) ? state.cell_length[i] : sqrt(A)
    return isfinite(ℓ) && ℓ > 0.0 ? ℓ : sqrt(A)
end

"""
    SourceDtBound(state, method, sources, rain_area, rainfall_rate, rainfall)

What `source_dt_bound` needs of a run, gathered once: the cells of the point
sources (one slot per cell, so several sources in a cell add up) with their
CFL length and plan area, the smallest CFL length of the cells rain falls on
(`rain_area` > 0), and for gridded rain the largest cell rate of every layer.
"""
struct SourceDtBound
    slot      :: Vector{Int}       # per source: its cell's slot (0: no cell, or an inert one)
    len       :: Vector{Float64}   # per slot: CFL length ℓ (m)
    area      :: Vector{Float64}   # per slot: plan area (m²)
    rained    :: Vector{Bool}      # per slot: rain falls on the cell
    q         :: Vector{Float64}   # per slot: the discharge of this step (scratch)
    rain_len  :: Float64           # smallest ℓ of the cells rain falls on (Inf: no rain)
    layer_max :: Vector{Float64}   # gridded rain: the largest cell rate of each layer (m/s)
end

function SourceDtBound(state::FlowState, method::FlowMethod, sources, rain_area::AbstractVector{Float64},
                       rainfall_rate::Float64, rainfall)
    swe = method isa SWEFlow
    n = length(state.cell_area)
    rain = rainfall_rate > 0.0 || rainfall !== nothing
    slot = zeros(Int, length(sources))
    len = Float64[]; area = Float64[]; rained = Bool[]
    of_cell = Dict{Int,Int}()
    for (k, s) in enumerate(sources)
        hasproperty(s, :cell_index) || continue
        i = s.cell_index
        1 <= i <= n || continue
        ℓ = _source_cfl_length(state, i, swe)
        ℓ > 0.0 || continue
        slot[k] = get!(of_cell, i) do
            push!(len, ℓ); push!(area, state.cell_area[i]); push!(rained, rain && rain_area[i] > 0.0)
            length(len)
        end
    end
    rain_len = Inf
    if rain
        for i in 1:n
            rain_area[i] > 0.0 || continue
            ℓ = _source_cfl_length(state, i, swe)
            0.0 < ℓ < rain_len && (rain_len = ℓ)
        end
    end
    return SourceDtBound(slot, len, area, rained, zeros(length(len)), rain_len, _rain_layer_max(rainfall))
end

_rain_layer_max(::Any) = Float64[]
_rain_layer_max(r::RainfallGrid) = [maximum(_rain_cells!(r, k); init = 0.0) for k in eachindex(r.starts)]

"""
    rain_rate_max(rain, a, b, layer_max) → Float64

An upper bound of the rain rate (m/s) at any cell over [a, b]: the largest
rate of a series there (its end values and the knots between), the largest
cell rate of the layers of a grid that overlap it (`layer_max`). 0 for a kind
of rain without a method (no bound from it).
"""
rain_rate_max(::Any, a::Float64, b::Float64, layer_max) = 0.0

function rain_rate_max(r::RainfallSeries, a::Float64, b::Float64, layer_max = nothing)
    ts = r.t_s
    if r.interp === :linear
        m = max(rain_rate(r, a), rain_rate(r, b))
        for k in searchsortedfirst(ts, a):searchsortedlast(ts, b)
            m = max(m, r.rate[k])
        end
        return m
    end
    return _step_rate_max(ts, r.rate, a, b)
end

# step values: v[k] over [ts[k], ts[k+1]), the last held, nothing before ts[1]
function _step_rate_max(ts::Vector{Float64}, v::Vector{Float64}, a::Float64, b::Float64)
    m = 0.0
    for k in max(searchsortedlast(ts, a), 1):length(ts)
        (ts[k] < b || ts[k] <= a) || break
        m = max(m, v[k])
    end
    return m
end

function rain_rate_max(r::RainfallGrid, a::Float64, b::Float64, layer_max)
    st = r.starts; n = length(st)
    length(layer_max) == n || return 0.0
    r.interp === :step && return _step_rate_max(st, layer_max, a, b)
    m = 0.0                               # linear: between two layers no cell is above both
    for k in clamp(searchsortedlast(st, a), 1, n):clamp(searchsortedfirst(st, b), 1, n)
        m = max(m, layer_max[k])
    end
    return m
end

"""
    source_dt_bound(b, sources, rainfall_rate, rainfall, t, dt, courant) → Float64

The source-aware bound on the step that starts at `t` and would be `dt` long:
the smallest `source_dt` over the cells of the point sources (their
discharges as the step applies them, `_src_volume`; rain on the cell added)
and over the rain (its largest rate over [t, t + dt], the smallest CFL length
it falls on). `Inf` when nothing adds water.
"""
function source_dt_bound(b::SourceDtBound, sources, rainfall_rate::Float64, rainfall,
                         t::Float64, dt::Float64, courant::Float64)
    r = rainfall_rate > 0.0 ? rainfall_rate : 0.0
    rainfall === nothing || (r += rain_rate_max(rainfall, t, t + dt, b.layer_max))
    best = isfinite(b.rain_len) ? source_dt(r, b.rain_len, courant) : Inf
    isempty(b.len) && return best
    fill!(b.q, 0.0)
    for (k, s) in enumerate(sources)
        j = b.slot[k]
        j == 0 && continue
        v = _src_volume(s, t, 1.0)        # m³ per second of the step, as it is applied
        v === nothing || (b.q[j] += v)
    end
    @inbounds for j in eachindex(b.q)
        ρ = b.q[j] / b.area[j] + (b.rained[j] ? r : 0.0)
        best = min(best, source_dt(ρ, b.len[j], courant))
    end
    return best
end
