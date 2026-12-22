# io/FloodA5Inputs.jl
# -------------------
# The resolved inputs of a run (`/inputs`, layout 1; docs/DATA_FORMATS.md §2,
# "/inputs"): what the model applies — point sources with their series,
# rainfall, the boundary sides with their conditions — written when the run
# starts, and one row per output frame of what was applied over the interval
# that ends at the frame (`/inputs/applied`), so the mass balance can be
# checked frame by frame. Included by io/FloodA5Output.jl, inside the module:
# FloodModel.jl builds the record (boundaryinputs/inputs_record.jl) as plain
# arrays and scalars.
#
#   write_inputs!(path, rec)           /inputs from a record (FloodModel.jl `_inputs_record`)
#   append_frame!(…; inputs_row)       a row of /inputs/applied, with its frame
#   read_inputs(f)                     everything, 1-based indices (Julia)
#   read_input_sources(f), read_input_rainfall(f), read_input_boundaries(f),
#   read_inputs_applied(f)             the parts
#   inputs_mass_check(f)               the applied volumes against the frames and /summary
#   inputs_json(f)                     the file's layout as JSON-able data (/api/inputs)
#
# Files written before /inputs existed: what their options give (the points,
# constant rates and uniform rain), marked `derived` with a note.

const INPUTS_LAYOUT = 1
const INPUT_GROUPS = ("sources", "rainfall", "boundaries")
# /inputs/applied: one value per output frame (the interval that ends at it)
const APPLIED_SERIES = ("t", "t_start", "rain_m3", "other_m3", "boundary_out_m3", "clamp_m3", "domain_m3",
                        "exact_input_m3")
# datasets holding 0-based indices in the file (attribute start_index = 0)
const _INPUT_INDEX_SETS = ("cell", "source", "series_offsets")

_input_attr(v) = v isa Union{Symbol,AbstractString} ? String(v) : v isa Bool ? Int(v) : v

function _set_input_attrs!(obj, d)
    for (k, v) in d
        v === nothing && continue
        attributes(obj)[String(k)] = _input_attr(v)
    end
end

function _write_input_set!(g, name::AbstractString, v::AbstractVector)
    if eltype(v) <: AbstractString || (isempty(v) && eltype(v) === Any)
        g[name] = String[String(x) for x in v]
    elseif eltype(v) <: Integer
        g[name] = Vector{Int64}(v)
        name in _INPUT_INDEX_SETS && (attributes(g[name])["start_index"] = 0)
    else
        g[name] = Vector{Float64}(v)
    end
    return nothing
end

# the /run/inputs entry of a flag (its embedded file), "" if none
function _run_input_path(f, flag::AbstractString)
    (haskey(f, "run") && haskey(f["run"], "inputs")) || return ""
    gi = f["run/inputs"]
    for k in sort(collect(keys(gi)))
        a = attributes(gi[k])
        haskey(a, "flag") && read(a["flag"]) == flag && return "/run/inputs/$k"
    end
    return ""
end

"""
    write_inputs!(path, rec)

Write `/inputs` (layout 1) from `rec`, a Dict: `"attrs"` (the group's
attributes), `"sources"`, `"rainfall"`, `"boundaries"` (each a Dict of
equal-length vectors, the datasets, and `"attrs"`; indices 0-based) and
`"applied"` (`"attrs"`: the totals before the first row; `"sources_before_m3"`;
`"n_sources"`) — the extendible datasets of `/inputs/applied` are created
empty, and `append_frame!(…; inputs_row)` adds a row with each frame. A
group attribute `input_flag` is resolved to `input`, the `/run/inputs/NN`
entry of that flag (its embedded file). Replaces an existing `/inputs`.
"""
function write_inputs!(path::AbstractString, rec::AbstractDict)
    h5open(path, "r+") do f
        haskey(f, "inputs") && delete_object(f, "inputs")
        g = create_group(f, "inputs")
        _set_input_attrs!(g, merge(Dict{String,Any}("layout_version" => INPUTS_LAYOUT),
                                   Dict{String,Any}(String(k) => v for (k, v) in get(rec, "attrs", Dict()))))
        for name in INPUT_GROUPS
            sec = get(rec, name, nothing)
            sec === nothing && continue
            sg = create_group(g, name)
            a = Dict{String,Any}(String(k) => v for (k, v) in get(sec, "attrs", Dict()))
            if haskey(a, "input_flag")
                p = _run_input_path(f, a["input_flag"])
                isempty(p) || (a["input"] = p)
            end
            _set_input_attrs!(sg, a)
            for (k, v) in sec
                k == "attrs" && continue
                _write_input_set!(sg, String(k), v)
            end
        end
        ap = get(rec, "applied", nothing)
        if ap !== nothing
            n = Int(ap["n_sources"])
            ga = create_group(g, "applied")
            _set_input_attrs!(ga, get(ap, "attrs", Dict()))
            for k in APPLIED_SERIES
                create_dataset(ga, k, Float64, dataspace((0,); max_dims = (-1,)); chunk = (256,))
            end
            # (n_sources, n_frames) in Julia: (n_frames, n_sources) in C order
            create_dataset(ga, "sources_m3", Float64, dataspace((n, 0); max_dims = (-1, -1));
                           chunk = (min(max(n, 1), CELL_CHUNK), 16))
            ga["sources_before_m3"] = Vector{Float64}(get(ap, "sources_before_m3", zeros(n)))
        end
    end
    return nothing
end

# one row of /inputs/applied (append_frame!'s `inputs_row`: a NamedTuple with
# APPLIED_SERIES and `sources_m3`); nothing if the file has no /inputs/applied
function _append_inputs_row!(f, row)
    haskey(f, "inputs") && haskey(f["inputs"], "applied") || return nothing
    ga = f["inputs/applied"]
    k = length(ga["t"]) + 1
    for name in APPLIED_SERIES
        ds = ga[name]
        HDF5.set_extent_dims(ds, (k,))
        ds[k:k] = [Float64(getproperty(row, Symbol(name)))]
    end
    s = row.sources_m3
    ds = ga["sources_m3"]
    n = length(s)
    HDF5.set_extent_dims(ds, (n, k))
    n > 0 && (ds[:, k] = Vector{Float64}(s))
    return nothing
end

# ─── reader ────────────────────────────────────────────────────────────────

const _DERIVED_NOTE =
    "derived from the run's options: this file was written before /inputs existed (FloodA5 ≤ 0.19.0). " *
    "It gives the points (--injection-point, --rainpoint, --inflow-point), their constant rates and uniform " *
    "rainfall (--rainfall); not the hydrographs, .bci entries, time-varying or gridded rain values, the " *
    "boundary sides or the volumes applied. Cells are the nearest cell centres to the points (as the model " *
    "finds them, in the file's cell order)."

"""
    inputs_raw(f) → Dict or nothing

`/inputs` as stored (0-based indices, `sources_m3` n_sources × n_frames in
Julia), with `"available"`, `"derived"` and `"note"`; for a format-2 file
without it, what its options give (`derived = true`); `nothing` for a
format-1 file. `read_inputs` and `inputs_json` build on it.
"""
function inputs_raw(f::HDF5.File)
    format_version(f) >= 2 || return nothing
    haskey(f, "inputs") || return _inputs_derived(f)
    g = f["inputs"]
    d = Dict{String,Any}("available" => true, "derived" => false, "note" => "", "attrs" => attrs_dict(g))
    for name in (INPUT_GROUPS..., "applied")
        haskey(g, name) || continue
        sg = g[name]
        sd = Dict{String,Any}("attrs" => attrs_dict(sg))
        for k in keys(sg)
            sd[k] = read(sg[k])
        end
        d[name] = sd
    end
    return d
end

# nearest cell centre in plain degrees, 0-based: FloodModel.jl's
# `_find_nearest_cell` as it was when the files this is for were written
# (outputs without /inputs, before 0.19.6; cos(lat) came after 0.25.2)
function _nearest_cell0(lon::Real, lat::Real, clon, clat)
    (isfinite(lon) && isfinite(lat) && !isempty(clon)) || return -1
    best = 1; bd = Inf
    for i in eachindex(clon)
        d = sqrt((clon[i] - lon)^2 + (clat[i] - lat)^2)
        d < bd && (bd = d; best = i)
    end
    return best - 1
end

_optnum(x) = x === nothing ? NaN : x isa Real ? Float64(x) : something(tryparse(Float64, string(x)), NaN)

function _inputs_derived(f::HDF5.File)
    opts = haskey(f, "run") && haskey(f["run"], "options") ?
           JSON3.read(read(f["run/options"]); allow_inf = true) : Dict{Symbol,Any}()
    opt(k) = get(opts, Symbol(k), nothing)
    clon = haskey(f, "mesh/center_lons") ? read(f["mesh/center_lons"]) : Float64[]
    clat = haskey(f, "mesh/center_lats") ? read(f["mesh/center_lats"]) : Float64[]
    ids  = haskey(f, "mesh/cell_ids") ? read(f["mesh/cell_ids"]) : String[]
    area = haskey(f, "mesh/cell_area") ? read(f["mesh/cell_area"]) : Float64[]
    S = Dict{String,Any}(k => Any[] for k in ("kind", "origin", "label", "cell", "cell_id", "lon", "lat",
                                              "width_m", "interp"))
    offs = Int[0]; st = Float64[]; sq = Float64[]
    function add!(kind, origin, label, lon, lat, interp, t, q)
        c = _nearest_cell0(lon, lat, clon, clat)
        push!(S["kind"], kind); push!(S["origin"], origin)
        push!(S["label"], label === nothing ? (c >= 0 ? "$kind @ $(ids[c+1])" : kind) : label)
        push!(S["cell"], c); push!(S["cell_id"], c >= 0 ? ids[c+1] : "")
        push!(S["lon"], Float64(lon)); push!(S["lat"], Float64(lat)); push!(S["width_m"], NaN)
        push!(S["interp"], interp)
        append!(st, t); append!(sq, q); push!(offs, length(st))
        return c
    end
    for p in something(opt("injection_points"), Any[])
        lon, lat, q = _optnum(p[1]), _optnum(p[2]), _optnum(p[3])
        c = _nearest_cell0(lon, lat, clon, clat)
        add!("injection", "injection-point", c >= 0 ? "injection @ $(ids[c+1])" : nothing, lon, lat,
             "constant", [0.0], [q])
    end
    for p in something(opt("rainpoints"), Any[])
        lon, lat, mmh = _optnum(p[1]), _optnum(p[2]), _optnum(p[3])
        c = _nearest_cell0(lon, lat, clon, clat)
        q = c >= 0 && !isempty(area) ? (mmh / 3_600_000.0) * area[c+1] : NaN
        add!("rain_point", "rainpoint", c >= 0 ? "rainpoint @ $(ids[c+1])" : nothing, lon, lat,
             "constant", [0.0], [q])
    end
    projected = opt("bc_epsg") !== nothing
    for p in something(opt("inflow_points"), Any[])
        lat, lon = _optnum(p[1]), _optnum(p[2])
        projected && (lat = NaN; lon = NaN)            # (projected coordinates: not converted here)
        label = length(p) >= 4 ? string(p[4]) : splitext(basename(string(p[3])))[1]
        add!("inflow", "inflow-point", label, lon, lat, "linear", Float64[], Float64[])
    end
    sources = Dict{String,Any}(k => v for (k, v) in S)
    sources["kind"] = String.(S["kind"]); sources["origin"] = String.(S["origin"])
    sources["label"] = String.(S["label"]); sources["cell_id"] = String.(S["cell_id"])
    sources["interp"] = String.(S["interp"]); sources["cell"] = Int64.(S["cell"])
    for k in ("lon", "lat", "width_m"); sources[k] = Float64.(S[k]); end
    sources["series_offsets"] = offs; sources["series_t"] = st; sources["series_q"] = sq
    sources["attrs"] = Dict{String,Any}("n" => length(offs) - 1,
                                        "note" => (projected ? "--bc-epsg: the inflow points' coordinates are " *
                                                   "projected and not converted here; " : "") *
                                                  "hydrograph series not available")
    r = _optnum(opt("rainfall_rate_m_per_s")); r = isfinite(r) ? r : 0.0
    a_tot = isempty(area) ? NaN : sum(x for x in area if isfinite(x); init = 0.0)
    kind = opt("rainfall_grid") !== nothing ? "grid" : opt("rainfall_series") !== nothing ? "series" :
           r > 0 ? "constant" : "none"
    rain = Dict{String,Any}("attrs" => Dict{String,Any}("kind" => kind, "constant_rate_m_s" => r,
                                                        "area_m2" => a_tot,
                                                        "interp" => kind == "constant" ? "constant" :
                                                                    something(opt("rainfall_interp"), ""),
                                                        "path" => something(opt("rainfall_grid"),
                                                                            opt("rainfall_series"), "")),
                            "t" => kind == "constant" ? [0.0] : Float64[],
                            "rate_m_s" => kind == "constant" ? [r] : Float64[],
                            "volume_rate_m3_s" => kind == "constant" ? [r * a_tot] : Float64[])
    kind in ("series", "grid") && (rain["attrs"]["note"] = "the rain's values are not available (derived)")
    return Dict{String,Any}("available" => true, "derived" => true, "note" => _DERIVED_NOTE,
                            "attrs" => Dict{String,Any}("layout_version" => 0, "manning_n" =>
                                                        haskey(f, "mesh/manning_n") ? "/mesh/manning_n" : ""),
                            "sources" => sources, "rainfall" => rain)
end

_plus1(v) = [x < 0 ? 0 : Int(x) + 1 for x in v]

# the Julia form of the sources: 1-based cells, a series per source
function _jl_sources(s::AbstractDict)
    d = Dict{String,Any}(k => v for (k, v) in s if !(k in ("series_offsets", "series_t", "series_q")))
    haskey(s, "cell") && (d["cell"] = _plus1(s["cell"]))
    o = get(s, "series_offsets", Int[0]); st = get(s, "series_t", Float64[]); sq = get(s, "series_q", Float64[])
    d["series"] = [(t = Vector{Float64}(st[o[i]+1:o[i+1]]), q = Vector{Float64}(sq[o[i]+1:o[i+1]]))
                   for i in 1:length(o)-1]
    return d
end

function _jl_boundaries(b::AbstractDict)
    d = Dict{String,Any}(k => v for (k, v) in b)
    haskey(b, "cell") && (d["cell"] = _plus1(b["cell"]))
    haskey(b, "source") && (d["source"] = _plus1(b["source"]))
    return d
end

"""
    read_inputs(f) → Dict or nothing

The run's resolved inputs (`/inputs`, DATA_FORMATS §2): `"sources"`,
`"rainfall"`, `"boundaries"`, `"applied"` (each a Dict, below, or absent),
`"attrs"` (`/inputs`' attributes: `layout_version`, `t_start`, `manning_n`
= `"/mesh/manning_n"`, …), `"derived"` and `"note"`. Indices are 1-based:
`sources["cell"]` and `boundaries["cell"]` (file order), `boundaries["source"]`
(the row of `sources`, 0 = none); `sources["series"]` is a vector of
`(t, q)` (s, m³/s); `applied` holds the per-frame vectors and
`sources_m3` as n_sources × n_frames. A file written before /inputs
existed gives what its options give (`derived = true`: points, constant
rates, uniform rain; see `note`); a format-1 file `nothing`.
"""
function read_inputs(f::HDF5.File)
    raw = inputs_raw(f)
    raw === nothing && return nothing
    d = Dict{String,Any}("derived" => raw["derived"], "note" => raw["note"], "attrs" => raw["attrs"])
    haskey(raw, "sources") && (d["sources"] = _jl_sources(raw["sources"]))
    haskey(raw, "rainfall") && (d["rainfall"] = raw["rainfall"])
    haskey(raw, "boundaries") && (d["boundaries"] = _jl_boundaries(raw["boundaries"]))
    haskey(raw, "applied") && (d["applied"] = raw["applied"])
    return d
end

"`read_inputs(f)[\"sources\"]`: the point inputs, or `nothing`."
read_input_sources(f::HDF5.File) = (d = read_inputs(f); d === nothing ? nothing : get(d, "sources", nothing))
"`read_inputs(f)[\"rainfall\"]`: the rain (`attrs`, `t`, `rate_m_s`, `volume_rate_m3_s`), or `nothing`."
read_input_rainfall(f::HDF5.File) = (d = read_inputs(f); d === nothing ? nothing : get(d, "rainfall", nothing))
"`read_inputs(f)[\"boundaries\"]`: the boundary sides, or `nothing` (also for files before /inputs)."
read_input_boundaries(f::HDF5.File) = (d = read_inputs(f); d === nothing ? nothing : get(d, "boundaries", nothing))

"""
    read_inputs_applied(f) → Dict or nothing

`/inputs/applied`: per output frame the volumes applied over the interval
(`t_start`, `t`] (m³: `rain_m3`, `sources_m3` n_sources × n_frames,
`other_m3`, `boundary_out_m3`, `clamp_m3`, `exact_input_m3`) and the water
in the domain at `t` (`domain_m3`); `attrs` hold the totals before the first
row (`*_before_m3`, `t_before`, `rows_from`) and `sources_before_m3` the
sources' totals. `nothing` for files without it.
"""
function read_inputs_applied(f::HDF5.File)
    (haskey(f, "inputs") && haskey(f["inputs"], "applied")) || return nothing
    return inputs_raw(f)["applied"]
end

"""
    inputs_mass_check(f) → NamedTuple or nothing

The mass balance from `/inputs/applied`, frame by frame and in total:
`residual` per frame, the change of the water in the domain over the
interval less (rain + sources + other − boundary out + clamp) — round-off
only; `scale` (the largest of the volumes involved: compare the residuals
with it); the totals at the last frame (`applied`, `removed`, `added` = the
exact input, `domain`, `clamp`; the totals before the first row included)
and the run's `/summary` values (`summary_applied`, `summary_removed`,
`summary_added`, `summary_domain`; NaN if the run did not finish). `nothing`
without `/inputs/applied` or frames.
"""
function inputs_mass_check(f::HDF5.File)
    ap = read_inputs_applied(f)
    (ap === nothing || isempty(ap["t"])) && return nothing
    a = ap["attrs"]
    n = length(ap["t"])
    S = ap["sources_m3"]
    src = size(S, 1) == 0 ? zeros(n) : vec(sum(S; dims = 1))
    added = ap["rain_m3"] .+ src .+ ap["other_m3"]
    dom = ap["domain_m3"]
    prev = [Float64(a["domain_before_m3"]); dom[1:end-1]]
    residual = (dom .- prev) .- (added .- ap["boundary_out_m3"] .+ ap["clamp_m3"])
    sb = ap["sources_before_m3"]
    applied = Float64(a["rain_before_m3"]) + sum(sb; init = 0.0) + Float64(a["other_before_m3"]) + sum(added)
    removed = Float64(a["boundary_out_before_m3"]) + sum(ap["boundary_out_m3"])
    exact = Float64(a["input_before_m3"]) + sum(ap["exact_input_m3"])
    clamp = Float64(a["clamp_before_m3"]) + sum(ap["clamp_m3"])
    sm = haskey(f, "summary") ? attrs_dict(f["summary"]) : Dict{String,Any}()
    g(k) = Float64(get(sm, k, NaN))
    scale = maximum(abs, [dom; prev; applied; removed; 1.0])
    return (residual = residual, max_residual = maximum(abs, residual), scale = scale, t = ap["t"],
            applied = applied, removed = removed, added = exact, domain = dom[end], clamp = clamp,
            summary_applied = g("vol_applied_m3"), summary_removed = g("vol_removed_m3"),
            summary_added = g("vol_added_m3"), summary_domain = g("vol_domain_m3"))
end

# JSON-able: non-finite numbers → nothing (null), matrices → rows (C order)
_json_safe(x::AbstractFloat) = isfinite(x) ? Float64(x) : nothing
_json_safe(x::Integer) = x isa Bool ? x : Int(x)
_json_safe(x::AbstractString) = String(x)
_json_safe(x::Symbol) = String(x)
_json_safe(x::AbstractDict) = Dict{String,Any}(String(k) => _json_safe(v) for (k, v) in x)
_json_safe(x::AbstractVector) = Any[_json_safe(v) for v in x]
_json_safe(x::AbstractMatrix) = Any[_json_safe(x[:, k]) for k in axes(x, 2)]    # Julia (n, m) = C (m, n): rows
_json_safe(x::Tuple) = Any[_json_safe(v) for v in x]
_json_safe(x::Nothing) = nothing
_json_safe(x) = x

"""
    inputs_json(f) → Dict

`/inputs` for the web viewers (`/api/inputs`, DATA_FORMATS §6): the file's
layout as plain data — one object per group, `attrs` and every dataset as
an array, indices 0-based as stored, `applied.sources_m3` as one array per
frame, non-finite numbers `null` — plus `available`, `derived` and `note`.
A file without inputs: `{"available": false, "note": …}`. Also takes the
record `write_inputs!` writes (a run in progress, without `applied`).
"""
function inputs_json(f::HDF5.File)
    raw = inputs_raw(f)
    raw === nothing && return Dict{String,Any}("available" => false, "derived" => false,
                                               "note" => "a format-1 file (FloodA5 ≤ 0.3.x): no inputs record")
    return _json_safe(raw)
end

function inputs_json(rec::AbstractDict)
    d = Dict{String,Any}("available" => true, "derived" => false, "note" => "")
    d["attrs"] = merge(Dict{String,Any}("layout_version" => INPUTS_LAYOUT),
                       Dict{String,Any}(String(k) => v for (k, v) in get(rec, "attrs", Dict())))
    for name in INPUT_GROUPS
        haskey(rec, name) && (d[name] = rec[name])
    end
    return _json_safe(d)
end

for fn in (:inputs_raw, :read_inputs, :read_input_sources, :read_input_rainfall, :read_input_boundaries,
           :read_inputs_applied, :inputs_mass_check, :inputs_json)
    @eval $fn(path::AbstractString) = h5open($fn, path, "r")
end
