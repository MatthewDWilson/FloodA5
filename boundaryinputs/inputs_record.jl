# boundaryinputs/inputs_record.jl
# --------------------------------
# The resolved inputs of a run, for the output's `/inputs` (layout 1;
# io/FloodA5Inputs.jl, docs/DATA_FORMATS.md §2 "/inputs"): what the model
# applies, taken from the objects it applies them from — the point sources
# (`AbstractSource`), the rain (`rainfall_rate`, `AbstractRainfall`) and the
# boundary sides (`state.ghost_edges`, `state.ghost_cell_bc`) — and, with
# each output frame, what it applied over the interval (`_InputLedger`, in
# FloodModel.jl next to `SimOutput`).
#
# Output only: nothing here changes the state or Δt. The ledger is carried
# state of the output (`_snapshot_state` / `_restore_state!`), so a
# continued run writes the rows the uninterrupted one would have.

# what each source is, in /inputs/sources `kind`
_source_kind(::InflowPoint)    = "inflow"
_source_kind(::InjectionPoint) = "injection"
_source_kind(::RainPoint)      = "rain_point"
_source_kind(s::AbstractSource) = lowercase(string(nameof(typeof(s))))

# the series a source applies: (t (s), Q (m³/s), interpolation)
_source_series(s::InflowPoint) = (s.t_s, s.Q_m3s, "linear")
_source_series(s::Union{InjectionPoint,RainPoint}) = ([0.0], [s.rate_m3s], "constant")
_source_series(::AbstractSource) = (Float64[], Float64[], "unknown")

# a source's identity (kind, cell, label and its series): a branch that
# replaces the sources is seen by a change of these
function _source_key(s::AbstractSource)
    t, q, _ = _source_series(s)
    crc = FO.crc32c_array(Vector{Float64}(q), FO.crc32c_array(Vector{Float64}(t)))
    cell = hasproperty(s, :cell_index) ? s.cell_index : 0
    return "$(_source_kind(s)) $cell $(source_label(s)) $(string(crc; base = 16, pad = 8))"
end
_source_keys(sources) = String[_source_key(s) for s in sources]

_domain_volume(state::FlowState) = sum(v for v in state.volume if isfinite(v); init = 0.0)
_clamp_total(state::FlowState) = state.swe === nothing ? 0.0 : sum(state.swe.clamp_vol)

# the ledger's carried part, as plain data (the snapshot's `output.inputs`)
_ledger_raw(::Nothing) = nothing
_ledger_raw(L::_InputLedger) =
    (keys = copy(L.keys), rain = L.rain, sources = copy(L.sources), other = L.other, cum_rain = L.cum_rain,
     cum_sources = copy(L.cum_sources), cum_other = L.cum_other, t_last = L.t_last,
     removed_last = L.removed_last, domain_last = L.domain_last, clamp_last = L.clamp_last,
     input_last = L.input_last)

_ledger_from_raw(::Nothing) = nothing
_ledger_from_raw(r::NamedTuple) =
    _InputLedger(Vector{String}(r.keys), Float64(r.rain), Vector{Float64}(r.sources), Float64(r.other),
                 Float64(r.cum_rain), Vector{Float64}(r.cum_sources), Float64(r.cum_other), Float64(r.t_last),
                 Float64(r.removed_last), Float64(r.domain_last), Float64(r.clamp_last), Float64(r.input_last),
                 AbstractSource[], 0.0, nothing, 0.0, Float64[])

"""
    _ledger_setup!(output, state, sources, rainfall_rate, rainfall, offset, t, resume; rain_area) → String

The ledger of `/inputs/applied` for this run: a new one at the start of a
run (`resume === nothing`), or the one `_restore_state!` put into `output`
(a continued run: its rows go on from the checkpoint's last frame). A
restart from a checkpoint without one (before /inputs, or a run without
output) starts the rows at t0 and counts what was applied before as
`other` (its kinds are not known). A branch that replaced the sources
(`--restart-mode branch`) moves what the checkpoint's sources applied into
`other` (since the last frame and in total). Sets the set-up fields (the
exact input's sources, `offset`: the branch's `vol_added_offset`, `rain_area`:
the areas rain falls on, `rain_cell_area`). Returns
where the rows start: `start`, `checkpoint`, `checkpoint, sources replaced`
or `t0`.
"""
function _ledger_setup!(output::SimOutput, state::FlowState, sources, rainfall_rate::Float64, rainfall,
                        offset::Float64, t::Float64, resume; rain_area::Vector{Float64} = state.cell_area)
    keys = _source_keys(sources)
    n = length(sources)
    L = resume === nothing ? nothing : output.ledger
    from = "checkpoint"
    if L === nothing
        I = total_cumulative_input(sources, rainfall_rate, rain_area, t; rainfall) + offset
        before = resume === nothing ? 0.0 : Float64(resume.vol_applied)
        L = _InputLedger(keys, 0.0, zeros(n), 0.0, 0.0, zeros(n), before, t, state.vol_removed,
                         _domain_volume(state), _clamp_total(state), I, AbstractSource[], 0.0, nothing, 0.0,
                         rain_area)
        from = resume === nothing ? "start" : "t0"
    elseif L.keys != keys
        L.other += sum(L.sources; init = 0.0)
        L.cum_other += sum(L.cum_sources; init = 0.0)
        L.keys = keys
        L.sources = zeros(n)
        L.cum_sources = zeros(n)
        from = "checkpoint, sources replaced"
    end
    L.src = AbstractSource[sources...]
    L.rainfall_rate = rainfall_rate
    L.rainfall = rainfall
    L.offset = offset
    L.rain_area = rain_area
    output.ledger = L
    return from
end

"""
    _ledger_row!(L, state, t) → NamedTuple

The row of `/inputs/applied` for the frame at `t` (FO `APPLIED_SERIES` and
`sources_m3`): the volumes applied since the last frame, the change of the
boundary outflow, of the SWE clamping and of the exact input, and the water
in the domain at `t` — then the ledger starts the next interval. The host
state must be current (frames are written from it).
"""
function _ledger_row!(L::_InputLedger, state::FlowState, t::Float64)
    d = _domain_volume(state)
    c = _clamp_total(state)
    I = total_cumulative_input(L.src, L.rainfall_rate, L.rain_area, t; rainfall = L.rainfall) + L.offset
    row = (t = t, t_start = L.t_last, rain_m3 = L.rain, sources_m3 = copy(L.sources), other_m3 = L.other,
           boundary_out_m3 = state.vol_removed - L.removed_last, clamp_m3 = c - L.clamp_last,
           domain_m3 = d, exact_input_m3 = I - L.input_last)
    L.cum_rain += L.rain
    L.cum_sources .+= L.sources
    L.cum_other += L.other
    L.rain = 0.0
    fill!(L.sources, 0.0)
    L.other = 0.0
    L.t_last = t
    L.removed_last = state.vol_removed
    L.domain_last = d
    L.clamp_last = c
    L.input_last = I
    return row
end

# BCType → /inputs/boundaries `type`
const _BC_NAMES = Dict(Closed => "closed", ZeroGradient => "open", Critical => "critical",
                       FixedWSE => "fixed_level", FixedQ => "fixed_q")

"""
    _inputs_record(state, mesh, sources, rainfall_rate, rainfall, perm, t; meta, ledger, rows_from,
                   rain_area) → Dict

The `/inputs` record (`FO.write_inputs!`; DATA_FORMATS §2): the sources in
the order the model applies them (kind, origin, label, cell, the point, the
series applied), the rain, the boundary sides (cell, condition, width, end
points, the .bci edge inflow through them) and, with a `ledger`, the totals
before the first row of `/inputs/applied`. Cells are 0-based in `perm`'s
order (the file's; empty: the simulation's). `meta` (run_flood_model):
`origin` and `width` per source, `side_source` per boundary side (1-based
source, 0 none), `default_bc`, `rain_units`; `nothing` from a direct call.
`rain_area`: the areas rain falls on (`rain_cell_area`: 0 on inert cells).
"""
function _inputs_record(state::FlowState, mesh, sources, rainfall_rate::Float64, rainfall,
                        perm::AbstractVector{<:Integer}, t::Float64; meta = nothing, ledger = nothing,
                        rows_from::AbstractString = "", rain_area::AbstractVector{Float64} = state.cell_area)
    cell0(i) = (isempty(perm) ? i : perm[i]) - 1
    n = length(sources)
    mget(f, k, d) = meta !== nothing && hasproperty(meta, f) && k <= length(getproperty(meta, f)) ?
                    getproperty(meta, f)[k] : d
    offs = Int[0]; st = Float64[]; sq = Float64[]; interp = String[]
    for s in sources
        ts, q, how = _source_series(s)
        append!(st, ts); append!(sq, q); push!(offs, length(st)); push!(interp, how)
    end
    src = Dict{String,Any}(
        "attrs"   => Dict{String,Any}("n" => n),
        "kind"    => String[_source_kind(s) for s in sources],
        "origin"  => String[String(mget(:origin, k, "")) for k in 1:n],
        "label"   => String[String(source_label(s)) for s in sources],
        "cell"    => Int[hasproperty(s, :cell_index) ? cell0(s.cell_index) : -1 for s in sources],
        "cell_id" => String[hasproperty(s, :cell_id) ? String(s.cell_id) : "" for s in sources],
        "lon"     => Float64[hasproperty(s, :lon) ? s.lon : NaN for s in sources],
        "lat"     => Float64[hasproperty(s, :lat) ? s.lat : NaN for s in sources],
        "width_m" => Float64[Float64(mget(:width, k, NaN)) for k in 1:n],
        "interp"  => interp, "series_offsets" => offs, "series_t" => st, "series_q" => sq)

    area = sum(rain_area)              # (what run_simulation! spreads uniform rain over: no inert cells)
    ra = Dict{String,Any}("constant_rate_m_s" => rainfall_rate, "area_m2" => area,
                          "units_given" => meta !== nothing && hasproperty(meta, :rain_units) ?
                                           something(meta.rain_units, "") : "")
    rt, rr, rq = Float64[], Float64[], Float64[]
    if rainfall isa RainfallSeries
        merge!(ra, Dict{String,Any}("kind" => "series", "interp" => String(rainfall.interp),
                                    "quantity" => String(rainfall.quantity), "path" => rainfall.path,
                                    "name" => rainfall.name, "input_flag" => "--rainfall-series"))
        rt = copy(rainfall.t_s); rr = copy(rainfall.rate); rq = rainfall.rate .* area
    elseif rainfall isa RainfallGrid
        merge!(ra, Dict{String,Any}("kind" => "grid", "interp" => String(rainfall.interp),
                                    "quantity" => String(rain_grid_quantity(rainfall.src)), "path" => rainfall.path,
                                    "n_dry_cells" => rainfall.n_dry, "input_flag" => "--rainfall-grid"))
        hasproperty(rainfall.src, :variable) && (ra["variable"] = String(rainfall.src.variable))
        hasproperty(rainfall.src, :units) && (ra["units_file"] = String(rainfall.src.units))
        rt = copy(rainfall.starts); rq = copy(rainfall.Q); rr = rq ./ area
    elseif rainfall !== nothing
        ra["kind"] = lowercase(string(nameof(typeof(rainfall))))
    elseif rainfall_rate > 0.0
        merge!(ra, Dict{String,Any}("kind" => "constant", "interp" => "constant"))
        rt = [0.0]; rr = [rainfall_rate]; rq = [rainfall_rate * area]
    else
        ra["kind"] = "none"
    end
    rain = Dict{String,Any}("attrs" => ra, "t" => rt, "rate_m_s" => rr, "volume_rate_m3_s" => rq)

    G = state.ghost_edges
    m = length(G)
    geo = try
        m == 0 ? nothing : bci_side_geometry(G, mesh.cells)
    catch e
        @warn "/inputs: the boundary sides' end points could not be worked out (written as NaN)" exception = e
        nothing
    end
    nanv = fill(NaN, m)
    ss = meta !== nothing && hasproperty(meta, :side_source) && length(meta.side_source) == m ?
         meta.side_source : zeros(Int, m)
    bc = state.ghost_cell_bc
    bnd = Dict{String,Any}(
        "attrs"   => Dict{String,Any}("n" => m, "n_open" => count(b -> b !== Closed, bc),
                                      "default_type" => meta !== nothing && hasproperty(meta, :default_bc) ?
                                                        String(meta.default_bc) : "",
                                      "levels" => "none"),
        "cell"    => Int[cell0(g.cell_index) for g in G],
        "type"    => String[_BC_NAMES[b] for b in bc],
        "source"  => Int[k - 1 for k in ss],
        "width_m" => Float64[g.width for g in G],
        "lon_a"   => geo === nothing ? nanv : geo.xa, "lat_a" => geo === nothing ? nanv : geo.ya,
        "lon_b"   => geo === nothing ? nanv : geo.xb, "lat_b" => geo === nothing ? nanv : geo.yb)

    rec = Dict{String,Any}(
        "attrs" => Dict{String,Any}("flooda5_version" => FLOODA5_VERSION, "t_start" => t,
                                    "manning_n" => "/mesh/manning_n", "cell_order" => isempty(perm) ?
                                                                                    "simulation" : "file"),
        "sources" => src, "rainfall" => rain, "boundaries" => bnd)
    if ledger !== nothing
        L = ledger
        rec["applied"] = Dict{String,Any}(
            "n_sources" => n, "sources_before_m3" => copy(L.cum_sources),
            "attrs" => Dict{String,Any}("rows_from" => rows_from, "t_before" => L.t_last,
                                        "rain_before_m3" => L.cum_rain, "other_before_m3" => L.cum_other,
                                        "boundary_out_before_m3" => L.removed_last,
                                        "clamp_before_m3" => L.clamp_last, "input_before_m3" => L.input_last,
                                        "domain_before_m3" => L.domain_last))
    end
    return rec
end

"""
    _inputs_start!(output, state, mesh, vis, vis_mode, sources, rainfall_rate, rainfall, offset, t, resume, meta;
                   rain_area)

At the start of `run_simulation!`: the ledger of `/inputs/applied`
(`_ledger_setup!`), `/inputs` in the output file unless it has one (a
direct caller continuing in the same file), and the inputs for the web
viewer's `/api/inputs` (simulation cell order, without `applied`).
"""
function _inputs_start!(output::SimOutput, state::FlowState, mesh, vis, vis_mode::Symbol, sources,
                        rainfall_rate::Float64, rainfall, offset::Float64, t::Float64, resume, meta;
                        rain_area::Vector{Float64} = state.cell_area)
    if output.enabled
        from = _ledger_setup!(output, state, sources, rainfall_rate, rainfall, offset, t, resume; rain_area)
        has = isfile(output.path) && h5open(f -> haskey(f, "inputs"), output.path, "r")
        has || FO.write_inputs!(output.path,
                                _inputs_record(state, mesh, sources, rainfall_rate, rainfall, output.perm, t;
                                               meta, ledger = output.ledger, rows_from = from, rain_area))
    end
    if vis !== nothing && _web_vis(vis_mode) && isdefined(VisualisationServer, :set_inputs!)
        VisualisationServer.set_inputs!(vis, FO.inputs_json(
            _inputs_record(state, mesh, sources, rainfall_rate, rainfall, Int[], t; meta, rain_area)))
    end
    return nothing
end
