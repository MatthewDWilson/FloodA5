# boundaryinputs/source_dt.jl
# ---------------------------
# The source-aware time step (0.26.0, `--dt-source on|strict|off`, default on).
#
# The run loop chooses Δt from the state at the start of a step, before the
# step's sources are added (`--source-order pre`) or with them still to come
# (`post`). A dry cell sets no limit, so on a dry domain the step is `--dt-max`
# long (60 s by default): an inflow of 100 m³/s then puts 6000 m³ into one
# cell before any face has seen it — 15 m of water on a 20 m cell, 6 km on a
# 1 m cell — and the step that routes it was never sized for it.
#
# A source that adds depth at the rate ρ (m/s; Q/A for a point source of
# discharge Q in a cell of plan area A, the rain rate for rain) to a cell
# holding the depth h₀ leaves h₀ + ρ·Δt there; the CFL step of that water,
# Δt ≤ C·ℓ/√(g·h) with the cell's CFL length ℓ, holds for the step that
# added it when
#
#     g·Δt²·(h₀ + ρ·Δt) ≤ C²·ℓ²                                    (1)
#
# In a dry cell (h₀ = 0) this is
#
#     Δt³ ≤ C²·ℓ² / (g·ρ)          (point source: C²·ℓ²·A / (g·Q))   (2)
#
# (1) is never longer than (2), and never longer than the cell's own CFL
# step C·ℓ/√(g·h₀). And the cell of a strong point source is dry at the start
# of nearly every step, all through an event: with `--source-order pre` the
# step that fills it also empties it (the dose stands metres above the cells
# around, and the positivity limit shares it out among them), so h₀ = 0 and
# (1) is (2) — 300 m³/s into one 5 m cell in 3 m of water: 0.47 s by either
# against a CFL step of 0.65 s, in every step. What tells a dry start from
# such a cell is the water around it: after a dose the neighbours hold it,
# the CFL step sees them, and the step that follows is sized by the dose
# before it (it settles near ∛4 of (2) on squares in shallow water, or at
# the CFL step of the water around when that is deeper).
#
#   `on` (the default)  (2) for a source whose cell and its face neighbours
#       are all dry for the Δt rule (mean depth V/A ≤ `dry`: 0.1 mm; SWE: its
#       own 1e-6 m) — a dry start, a source that starts on dry ground. Where
#       there is water around the cell the CFL step is left alone: a wet
#       domain's step is the step without the bound. (A film just above `dry`
#       around the cell counts as water: the CFL step's alone, as before
#       0.26.0.)
#   `strict`            (1) in every source cell, with the depth it holds:
#       the dose never takes the cell above the Courant number. Shorter steps
#       all through an event wherever a source's cell limits Δt.
#   `off`               no bound (the step before 0.26.0).
#
# ℓ is the length of the model's own Δt rule: 4A/P (`state.cell_length`) for
# standard flow and SGS, A/P for SWE (its Δt is C·A/Σ_f w_f·s_f). Sources in
# the same cell add up, and rain falling on a source's cell adds its rate.
# Rain alone: the smallest ℓ of the cells it falls on, its largest rate over
# the step and the smallest depth of those cells (a thin film on a fine mesh:
# 100 mm/h on dry 1 m cells: 12 s) — `on`: while one of them is dry.
#
# The depths are mean depths V/A, read from the volume at the start of the
# step: on the host from `state.volume`, on a device gathered from the
# device's volume (Float64 at any working precision) at the sources' cells
# and their neighbours — a few values per source and step, and for rain one
# min-reduction over the cells — so a CPU run and a Float64 device run take
# the same steps. `on` reads them only in a step the bound could shorten.
# The bound keeps nothing from step to step: nothing of it goes into a
# checkpoint. SGS: A is the cell's plan area — water in a sub-grid channel
# stands deeper than V/A, which its Δt rule sees.

"""
    source_dt(ρ, ℓ, courant) → Float64

The longest step whose own dose keeps the CFL condition in a dry cell:
Δt = ∛(C²·ℓ²/(g·ρ)) for a source adding depth at the rate `ρ` (m/s) to a
cell of CFL length `ℓ` (m). `Inf` without a source (ρ ≤ 0) or a length.
"""
@inline source_dt(ρ::Float64, ℓ::Float64, courant::Float64) =
    ρ > 0.0 && ℓ > 0.0 && isfinite(ρ) ? cbrt(courant^2 * ℓ^2 / (_G * ρ)) : Inf

"`source_dt` of a point source of discharge `Q` (m³/s) in a cell of plan area `A` (m²)."
@inline source_dt(Q::Float64, A::Float64, ℓ::Float64, courant::Float64) =
    A > 0.0 ? source_dt(Q / A, ℓ, courant) : Inf

"""
    source_dt_wet(ρ, ℓ, courant, h0) → Float64

The longest step whose dose, on top of the depth `h0` (m) the cell holds,
keeps the CFL condition: the root of g·Δt²·(h0 + ρ·Δt) = C²·ℓ². `h0` ≤ 0
(or NaN) gives `source_dt(ρ, ℓ, courant)` itself; `Inf` without a source.
Newton's method from the smaller of the dry bound and the CFL step of `h0`
(both at or above the root; the function is increasing and convex there, so
the iterates fall to the root and stop when they no longer do).
"""
function source_dt_wet(ρ::Float64, ℓ::Float64, courant::Float64, h0::Float64)
    d0 = source_dt(ρ, ℓ, courant)
    (isfinite(d0) && h0 > 0.0 && isfinite(h0)) || return d0
    c2 = courant^2 * ℓ^2
    x = min(d0, courant * ℓ / sqrt(_G * h0))
    for _ in 1:60
        f  = _G * x * x * (h0 + ρ * x) - c2
        fp = _G * x * (2.0 * h0 + 3.0 * ρ * x)
        xn = x - f / fp
        (0.0 < xn < x) || break
        x = xn
    end
    return x
end

"`dt_source` as a mode: `:on` (or `true`), `:strict`, `:off` (or `false`)."
function _dt_source_mode(x::Union{Bool,Symbol})
    x isa Bool && return x ? :on : :off
    x in (:on, :strict, :off) || throw(ArgumentError("dt_source must be :on, :strict or :off (got :$x)"))
    return x
end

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
    SourceDtBound(state, method, sources, rain_area, rainfall_rate, rainfall; mode = :on)

What `source_dt_bound` needs of a run, gathered once: the cells of the point
sources (one slot per cell, so several sources in a cell add up) with their
CFL length and plan area, each one's face neighbours (`state.edges`), the
smallest CFL length of the cells rain falls on (`rain_area` > 0), and for
gridded rain the largest cell rate of every layer. `mode`: `:on` (the
dry-cell bound, where the cell and its neighbours are dry) or `:strict` (the
depth-aware bound in every source cell); `dry`: the depth at or below which
the model's Δt rule does not see a cell.
"""
struct SourceDtBound
    slot      :: Vector{Int}       # per source: its cell's slot (0: no cell, or an inert one)
    len       :: Vector{Float64}   # per slot: CFL length ℓ (m)
    area      :: Vector{Float64}   # per slot: plan area (m²)
    rained    :: Vector{Bool}      # per slot: rain falls on the cell
    q         :: Vector{Float64}   # per slot: the discharge of this step, then its depth rate ρ (scratch)
    rain_len  :: Float64           # smallest ℓ of the cells rain falls on (Inf: no rain)
    layer_max :: Vector{Float64}   # gridded rain: the largest cell rate of each layer (m/s)
    ptr       :: Vector{Int}       # per slot: its cells are cell[ptr[j]:ptr[j+1]-1], the source's cell first
    cell      :: Vector{Int}       # the cells whose depths the bound reads (sources' cells, their neighbours)
    cell_area :: Vector{Float64}   # their plan areas (m²)
    depth     :: Vector{Float64}   # their mean depths at the start of this step (scratch)
    mode      :: Symbol            # :on | :strict
    dry       :: Float64           # a cell at or below this depth is dry for the Δt rule (m)
end

function SourceDtBound(state::FlowState, method::FlowMethod, sources, rain_area::AbstractVector{Float64},
                       rainfall_rate::Float64, rainfall; mode::Symbol = :on)
    mode in (:on, :strict) || throw(ArgumentError("SourceDtBound: mode must be :on or :strict (got :$mode)"))
    swe = method isa SWEFlow
    n = length(state.cell_area)
    rain = rainfall_rate > 0.0 || rainfall !== nothing
    slot = zeros(Int, length(sources))
    len = Float64[]; area = Float64[]; rained = Bool[]; own = Int[]
    of_cell = Dict{Int,Int}()
    for (k, s) in enumerate(sources)
        hasproperty(s, :cell_index) || continue
        i = s.cell_index
        1 <= i <= n || continue
        ℓ = _source_cfl_length(state, i, swe)
        ℓ > 0.0 || continue
        slot[k] = get!(of_cell, i) do
            push!(len, ℓ); push!(area, state.cell_area[i]); push!(rained, rain && rain_area[i] > 0.0)
            push!(own, i)
            length(len)
        end
    end
    # each source cell's face neighbours (cells of positive area), in edge order
    nbs = [Int[] for _ in own]
    if !isempty(own)
        ed = state.edges
        @inbounds for e in 1:min(ed.n_edges, length(ed.cell_i), length(ed.cell_j))
            i = ed.cell_i[e]; j = ed.cell_j[e]
            (1 <= i <= n && 1 <= j <= n) || continue
            si = get(of_cell, i, 0); sj = get(of_cell, j, 0)
            si > 0 && state.cell_area[j] > 0.0 && !(j in nbs[si]) && push!(nbs[si], j)
            sj > 0 && state.cell_area[i] > 0.0 && !(i in nbs[sj]) && push!(nbs[sj], i)
        end
    end
    ptr = Int[1]; cell = Int[]
    for (j, i) in enumerate(own)
        push!(cell, i); append!(cell, nbs[j]); push!(ptr, length(cell) + 1)
    end
    rain_len = Inf
    if rain
        for i in 1:n
            rain_area[i] > 0.0 || continue
            ℓ = _source_cfl_length(state, i, swe)
            0.0 < ℓ < rain_len && (rain_len = ℓ)
        end
    end
    return SourceDtBound(slot, len, area, rained, zeros(length(len)), rain_len, _rain_layer_max(rainfall),
                         ptr, cell, state.cell_area[cell], zeros(length(cell)), mode, swe ? SWE_HDRY : 1e-4)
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

# ── The depths the bound reads (the state at the start of the step) ─────────

"""
    SourceDepths(V, A, rain_A, cell)

Where `source_dt_bound` reads the depths of a step from: the volume `V`, the
cell areas `A` and the areas rain falls on `rain_A`, on the host or on a
device, and `cell`, the bound's cells (`SourceDtBound.cell`) in the same
memory as `V`. Read when the bound needs them, not before.
"""
struct SourceDepths{VV, VA, VR, VI}
    V      :: VV
    A      :: VA
    rain_A :: VR
    cell   :: VI
end

# the volumes of the cells `cell`: a loop on host arrays, one gather on a device
function _gather_volume!(v::Vector{Float64}, V::Array, cell::Array)
    @inbounds for k in eachindex(v)
        v[k] = V[cell[k]]
    end
    return v
end
_gather_volume!(v::Vector{Float64}, V::AbstractArray, cell::AbstractArray) = copyto!(v, Array(V[cell]))

"The mean depths V/A of the bound's cells into `b.depth` (0 without depths: every cell dry)."
function _source_depths!(b::SourceDtBound, d)
    if d === nothing
        fill!(b.depth, 0.0)
    else
        _gather_volume!(b.depth, d.V, d.cell)
        @inbounds for k in eachindex(b.depth)
            b.depth[k] /= b.cell_area[k]
        end
    end
    return b.depth
end

"Slot `j`: the depth of the source's cell."
@inline _own_depth(b::SourceDtBound, j::Int) = @inbounds b.depth[b.ptr[j]]
"Slot `j`: is there water (deeper than `b.dry`) in the source's cell or in a neighbour of it?"
@inline function _water_around(b::SourceDtBound, j::Int)
    @inbounds for k in b.ptr[j]:b.ptr[j+1]-1
        b.depth[k] > b.dry && return true
    end
    return false
end

"The smallest mean depth V/A of the cells rain falls on (`Inf`: none; 0 without depths)."
_rain_min_depth(::Nothing) = 0.0
_rain_min_depth(d::SourceDepths) = _min_depth(d.V, d.A, d.rain_A)
function _min_depth(V::Array, A::Array, rA::Array)
    m = Inf
    @inbounds for i in eachindex(V)
        rA[i] > 0 || continue
        h = Float64(V[i]) / Float64(A[i])
        h < m && (m = h)
    end
    return m
end
_min_depth(V::AbstractArray, A::AbstractArray, rA::AbstractArray) =
    mapreduce((v, a, r) -> r > 0 ? Float64(v) / Float64(a) : Inf, min, V, A, rA; init = Inf)

"""
    source_dt_bound(b, sources, rainfall_rate, rainfall, t, dt, courant, depths = nothing) → Float64

The source-aware bound on the step that starts at `t` and would be `dt` long.
Per cell with point sources: its depth rate ρ (the discharges as the step
applies them, `_src_volume`; rain on the cell added), its CFL length and the
depths now of the cell and its neighbours (`depths`, a `SourceDepths`;
without it every cell is dry). `b.mode === :on`: `source_dt(ρ, ℓ, C)` where
the cell and its neighbours are all dry (depth ≤ `b.dry`), nothing where
there is water; `:strict`: `source_dt_wet(ρ, ℓ, C, h₀)` with the cell's own
depth, in every source cell. Rain: its largest rate over [t, t + dt], the
smallest CFL length and the smallest depth of the cells it falls on, the
same way. `Inf` when nothing bounds the step. (`:on` reads the depths only
when a dry-cell bound is under `dt`, and returns `Inf` otherwise.)
"""
function source_dt_bound(b::SourceDtBound, sources, rainfall_rate::Float64, rainfall,
                         t::Float64, dt::Float64, courant::Float64, depths = nothing)
    strict = b.mode === :strict
    r = rainfall_rate > 0.0 ? rainfall_rate : 0.0
    rainfall === nothing || (r += rain_rate_max(rainfall, t, t + dt, b.layer_max))
    best = Inf
    if isfinite(b.rain_len) && r > 0.0
        d0 = source_dt(r, b.rain_len, courant)
        if strict
            best = source_dt_wet(r, b.rain_len, courant, _rain_min_depth(depths))
        elseif d0 < dt && _rain_min_depth(depths) <= b.dry      # a cell it falls on is dry
            best = d0
        end
    end
    isempty(b.len) && return best
    fill!(b.q, 0.0)
    for (k, s) in enumerate(sources)
        j = b.slot[k]
        j == 0 && continue
        v = _src_volume(s, t, 1.0)        # m³ per second of the step, as it is applied
        v === nothing || (b.q[j] += v)
    end
    low = Inf                             # the smallest dry-cell bound of the cells
    @inbounds for j in eachindex(b.q)
        b.q[j] = b.q[j] / b.area[j] + (b.rained[j] ? r : 0.0)
        low = min(low, source_dt(b.q[j], b.len[j], courant))
    end
    isfinite(low) || return best          # nothing is added
    (strict || low < min(dt, best)) || return best
    _source_depths!(b, depths)
    @inbounds for j in eachindex(b.q)
        if strict
            best = min(best, source_dt_wet(b.q[j], b.len[j], courant, _own_depth(b, j)))
        elseif !_water_around(b, j)
            best = min(best, source_dt(b.q[j], b.len[j], courant))
        end
    end
    return best
end
