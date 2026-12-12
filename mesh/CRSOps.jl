# mesh/CRSOps.jl — one coordinate operation per CRS (included in module A5Grid)
#
# FloodA5 works in lon/lat (WGS 84, EPSG:4326) and reads rasters in their own
# CRS. Transforming between a CRS and WGS 84 needs a datum transformation
# when the CRS's datum is not WGS 84, and PROJ (GDAL's default) chooses one
# *per point*, by area of use: for EPSG:2169 (LUREF / Luxembourg TM) the LUREF
# → WGS 84 transformations cover lat 49.44–50.19 only, so south of 49.44°N it
# falls back to a "ballpark" transformation with no datum shift, ~150 m away.
# A raster straddling 49.44°N then gives a mesh with a seam of stretched cells
# and everything south of it shifted (0.13.0; docs/MESHES.md "Coordinate
# transformations").
#
# Here one operation is chosen per CRS — PROJ's best available operation for
# the extent it is first needed for (the mesh's, or the raster's when the
# mesh is made from it) — and used for every point and both directions
# (CRS → lon/lat, and back with that operation's inverse as PROJ writes it,
# so that where PROJ would choose the same operation the results are its own
# to the bit), so a round trip comes back to within the inverse's own
# approximation (~0.3 mm for LUREF's) and there is no seam. The choice is a
# pair of PROJ pipeline strings; it is recorded in the mesh's metadata (`crs_operations`) and the
# run record, and a loaded mesh's recorded operations are reused. A warning
# says when the extent goes beyond the operation's area of use.
#
# `--crs-op per-point` (or FLOODA5_CRS_OP=per-point) keeps the behaviour
# before 0.13.0: GDAL's per-point choice (ArchGDAL.createcoordtrans).
#
# Transforms go straight through PROJ (the library GDAL uses, PROJ_jll), with
# the pipeline normalised to x = easting/longitude, y = northing/latitude.

const _PROJ = ArchGDAL.GDAL.PROJ_jll

const _PJ_FWD = Int32(1)
const _PJ_INV = Int32(-1)
const _PJ_TYPE_COMPOUND_CRS = UInt32(16)
const _PJ_COMP_EQUIVALENT = UInt32(1)
const _PJ_WKT2_2019 = UInt32(2)
const _PJ_PROJ_5 = UInt32(0)
const _PROJ_SPATIAL_PARTIAL_INTERSECTION = UInt32(1)
const _PROJ_GRID_DISCARD_IF_MISSING = UInt32(1)

"""
    CRSOp

The operation chosen for one CRS ↔ WGS 84: the CRS (its horizontal part,
axes normalised to easting/northing, as WKT2), PROJ's name of the operation,
its pipelines (CRS → lon/lat, and its inverse as PROJ writes it),
PROJ's stated accuracy (m; -1 unknown), its area of use and the extent
(lon/lat W, S, E, N) it was chosen for.
"""
mutable struct CRSOp
    crs_wkt::String
    crs_name::String
    name::String
    pipeline::String
    pipeline_inverse::String
    accuracy::Float64
    area::NTuple{4,Float64}
    aoi::NTuple{4,Float64}
    reported_km::Float64          # how far beyond the area of use a warning already said
end

const _CRS_LOCK = ReentrantLock()
const _CRS_OPS = CRSOp[]                       # the registry (this process / run)
const _CRS_PJS = Ptr{Cvoid}[]                  # each entry's CRS, in _REG_CTX
const _CRS_KEYS = Dict{String,Int}()           # CRS string as given → entry (0: WGS 84 itself)
const _REG_CTX = Ref{Ptr{Cvoid}}(C_NULL)       # PROJ context for the registry (under the lock)
const _WGS84_PJ = Ref{Ptr{Cvoid}}(C_NULL)
const _CRS_GEN = Ref{Int}(0)                   # bumped by reset_crs_ops! (task-local caches)
const _UNRECORDED_MESH = Ref(false)           # a mesh loaded since the reset records none (pre-0.13.0)
const _CRS_MODE = Ref{String}("")              # "" = from ENV["FLOODA5_CRS_OP"], default "pinned"

"""
    crs_op_mode() → "pinned" | "per-point"

How coordinates are transformed between a CRS and WGS 84: `"pinned"` (the
default since 0.13.0) — one operation per CRS, `CRSOp`; `"per-point"` —
GDAL's own choice per point, the behaviour before 0.13.0. Set with
`set_crs_op_mode!` (`--crs-op`) or the environment variable FLOODA5_CRS_OP.
"""
function crs_op_mode()
    m = isempty(_CRS_MODE[]) ? get(ENV, "FLOODA5_CRS_OP", "pinned") : _CRS_MODE[]
    m in ("pinned", "per-point") ||
        error("FLOODA5_CRS_OP / --crs-op must be pinned or per-point (got \"$m\")")
    return m
end

"""
    set_crs_op_mode!(mode)

`"pinned"`, `"per-point"` or `""` (back to FLOODA5_CRS_OP / the default).
"""
function set_crs_op_mode!(mode::AbstractString)
    mode in ("", "pinned", "per-point") ||
        throw(ArgumentError("--crs-op must be pinned or per-point (got \"$mode\")"))
    _CRS_MODE[] = String(mode)
    return crs_op_mode()
end

# ── PROJ calls ───────────────────────────────────────────────────────────────

function _proj_context()
    ctx = ccall((:proj_context_create, _PROJ.libproj), Ptr{Cvoid}, ())
    ctx == C_NULL && error("PROJ: could not create a context")
    paths = [ArchGDAL.GDAL.PROJ_LIB[]]
    ccall((:proj_context_set_search_paths, _PROJ.libproj), Cvoid,
          (Ptr{Cvoid}, Cint, Ptr{Cstring}), ctx, 1, paths)
    return ctx
end

_proj_errstr(ctx) = (e = ccall((:proj_context_errno, _PROJ.libproj), Cint, (Ptr{Cvoid},), ctx);
                     e == 0 ? "" : unsafe_string(ccall((:proj_context_errno_string, _PROJ.libproj),
                                                       Cstring, (Ptr{Cvoid}, Cint), ctx, e)))

function _proj_create(ctx, def::AbstractString)
    P = ccall((:proj_create, _PROJ.libproj), Ptr{Cvoid}, (Ptr{Cvoid}, Cstring), ctx, def)
    P == C_NULL && error("PROJ could not read the CRS or pipeline " *
                         "\"$(first(def, 120))$(length(def) > 120 ? "…" : "")\": $(_proj_errstr(ctx))")
    return P
end

_proj_destroy(P) = (P == C_NULL || ccall((:proj_destroy, _PROJ.libproj), Ptr{Cvoid}, (Ptr{Cvoid},), P); nothing)

_proj_str(p::Cstring) = p == C_NULL ? "" : unsafe_string(p)
_proj_name(P) = _proj_str(ccall((:proj_get_name, _PROJ.libproj), Cstring, (Ptr{Cvoid},), P))

function _proj_normalize(ctx, P)
    Q = ccall((:proj_normalize_for_visualization, _PROJ.libproj), Ptr{Cvoid},
              (Ptr{Cvoid}, Ptr{Cvoid}), ctx, P)
    Q == C_NULL && error("PROJ: could not normalise the axis order: $(_proj_errstr(ctx))")
    return Q
end

function _proj_area(ctx, P)
    w = Ref(0.0); s = Ref(0.0); e = Ref(0.0); n = Ref(0.0); nm = Ref{Cstring}(C_NULL)
    ok = ccall((:proj_get_area_of_use, _PROJ.libproj), Cint,
               (Ptr{Cvoid}, Ptr{Cvoid}, Ref{Float64}, Ref{Float64}, Ref{Float64}, Ref{Float64}, Ref{Cstring}),
               ctx, P, w, s, e, n, nm)
    return (ok != 0 && w[] > -1000) ? (w[], s[], e[], n[]) : (-180.0, -90.0, 180.0, 90.0)
end

_proj_equivalent(ctx, A, B) =
    ccall((:proj_is_equivalent_to_with_ctx, _PROJ.libproj), Cint,
          (Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, UInt32), ctx, A, B, _PJ_COMP_EQUIVALENT) != 0

# The CRS a string names (WKT, EPSG:n, PROJ string): its horizontal part,
# axes normalised (easting, northing / lon, lat). A new object of ctx.
function _horizontal_crs(ctx, def::AbstractString)
    P = _proj_create(ctx, def)
    if ccall((:proj_get_type, _PROJ.libproj), UInt32, (Ptr{Cvoid},), P) == _PJ_TYPE_COMPOUND_CRS
        H = ccall((:proj_crs_get_sub_crs, _PROJ.libproj), Ptr{Cvoid}, (Ptr{Cvoid}, Ptr{Cvoid}, Cint), ctx, P, 0)
        _proj_destroy(P)
        H == C_NULL && error("PROJ: compound CRS without a horizontal part: $(_proj_errstr(ctx))")
        P = H
    end
    Q = _proj_normalize(ctx, P)
    _proj_destroy(P)
    return Q
end

function _registry_ctx()
    if _REG_CTX[] == C_NULL
        _REG_CTX[] = _proj_context()
        _WGS84_PJ[] = _horizontal_crs(_REG_CTX[], "EPSG:4326")
    end
    return _REG_CTX[]
end

# lon/lat bounds of a box in the CRS (to choose an operation for it)
function _crs_box_lonlat(ctx, crs, x0, y0, x1, y1)
    P = ccall((:proj_create_crs_to_crs_from_pj, _PROJ.libproj), Ptr{Cvoid},
              (Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cstring}),
              ctx, crs, _WGS84_PJ[], C_NULL, C_NULL)
    P == C_NULL && error("PROJ: no transformation to WGS 84: $(_proj_errstr(ctx))")
    w = Ref(0.0); s = Ref(0.0); e = Ref(0.0); n = Ref(0.0)
    ok = ccall((:proj_trans_bounds, _PROJ.libproj), Cint,
               (Ptr{Cvoid}, Ptr{Cvoid}, Int32, Float64, Float64, Float64, Float64,
                Ref{Float64}, Ref{Float64}, Ref{Float64}, Ref{Float64}, Cint),
               ctx, P, _PJ_FWD, x0, y0, x1, y1, w, s, e, n, 21)
    _proj_destroy(P)
    ok != 0 || error("PROJ: could not transform the extent ($x0, $y0, $x1, $y1) to lon/lat")
    return (w[], s[], e[], n[])
end

# PROJ's operations crs → WGS 84 (operations whose grids are missing
# discarded), in PROJ's order of preference: for the lon/lat extent aoi
# (area of use meeting it), or for anywhere (aoi === nothing). New objects of
# ctx, to destroy.
function _operations(ctx, crs, aoi)
    fctx = ccall((:proj_create_operation_factory_context, _PROJ.libproj), Ptr{Cvoid},
                 (Ptr{Cvoid}, Ptr{Cchar}), ctx, C_NULL)
    ccall((:proj_operation_factory_context_set_spatial_criterion, _PROJ.libproj), Cvoid,
          (Ptr{Cvoid}, Ptr{Cvoid}, UInt32), ctx, fctx, _PROJ_SPATIAL_PARTIAL_INTERSECTION)
    ccall((:proj_operation_factory_context_set_grid_availability_use, _PROJ.libproj), Cvoid,
          (Ptr{Cvoid}, Ptr{Cvoid}, UInt32), ctx, fctx, _PROJ_GRID_DISCARD_IF_MISSING)
    aoi === nothing ||
        ccall((:proj_operation_factory_context_set_area_of_interest, _PROJ.libproj), Cvoid,
              (Ptr{Cvoid}, Ptr{Cvoid}, Float64, Float64, Float64, Float64), ctx, fctx,
              aoi[1], aoi[2], aoi[3], aoi[4])
    ops = ccall((:proj_create_operations, _PROJ.libproj), Ptr{Cvoid},
                (Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}), ctx, crs, _WGS84_PJ[], fctx)
    ccall((:proj_operation_factory_context_destroy, _PROJ.libproj), Cvoid, (Ptr{Cvoid},), fctx)
    ops == C_NULL && error("PROJ: no coordinate operation to WGS 84: $(_proj_errstr(ctx))")
    n = ccall((:proj_list_get_count, _PROJ.libproj), Cint, (Ptr{Cvoid},), ops)
    out = [ccall((:proj_list_get, _PROJ.libproj), Ptr{Cvoid}, (Ptr{Cvoid}, Ptr{Cvoid}, Cint), ctx, ops, k)
           for k in 0:(n - 1)]
    ccall((:proj_list_destroy, _PROJ.libproj), Cvoid, (Ptr{Cvoid},), ops)
    return out
end

_is_ballpark(name) = occursin(r"(?i)ballpark", name)
_uses_grid(pipeline) = occursin(r"grid|deformation", pipeline)

# The operation for crs → WGS 84 over the lon/lat extent aoi: PROJ's first
# choice for that extent (`pyproj.transformer.TransformerGroup(...,
# area_of_interest).transformers[0]`) — unless that is a ballpark (no datum
# shift) because the extent lies wholly outside every datum shift's area of
# use: then the grid-free datum shift whose area is nearest the extent,
# extrapolated (a warning follows), rather than ~100 m errors. mesh/crs_ops.py
# makes the same choice.
function _choose_operation(ctx, crs, aoi)
    ops = _operations(ctx, crs, aoi)
    isempty(ops) && error("PROJ: no coordinate operation to WGS 84 for this CRS")
    op0 = ops[1]
    if _is_ballpark(_proj_name(op0))
        alt = _operations(ctx, crs, nothing)
        best = nothing; dbest = Inf
        for op in alt
            (_is_ballpark(_proj_name(op)) || _uses_grid(_op_pipeline(ctx, op))) && continue
            d = maximum(values(_beyond_km(_proj_area(ctx, op), NTuple{4,Float64}(aoi))))
            d < dbest && (best = op; dbest = d)
        end
        if best !== nothing
            op0 = best
            @info "Coordinate transformation: PROJ offers only \"$(_proj_name(ops[1]))\" (no datum shift) for " *
                  "$(_fmt_box(aoi)); using the nearest datum shift, \"$(_proj_name(op0))\", extrapolated"
        end
        foreach(op -> op === op0 || _proj_destroy(op), alt)
    end
    foreach(op -> op === op0 || _proj_destroy(op), ops)
    name = _proj_name(op0)
    acc = ccall((:proj_coordoperation_get_accuracy, _PROJ.libproj), Float64, (Ptr{Cvoid}, Ptr{Cvoid}), ctx, op0)
    area = _proj_area(ctx, op0)
    pipe = _op_pipeline(ctx, op0)
    # the inverse as PROJ writes it (lon/lat → CRS): the steps PROJ itself runs
    # for WGS 84 → CRS, so that results are those of its own choice, to the bit
    inv = ccall((:proj_coordoperation_create_inverse, _PROJ.libproj), Ptr{Cvoid},
                (Ptr{Cvoid}, Ptr{Cvoid}), ctx, op0)
    inv == C_NULL && error("PROJ: operation \"$name\" has no inverse: $(_proj_errstr(ctx))")
    pipe_inv = _op_pipeline(ctx, inv)
    _proj_destroy(inv); _proj_destroy(op0)
    return (; name, pipeline = pipe, pipeline_inverse = pipe_inv, accuracy = acc, area)
end

function _op_pipeline(ctx, op0)
    op = _proj_normalize(ctx, op0)
    pipe = _proj_str(ccall((:proj_as_proj_string, _PROJ.libproj), Cstring,
                           (Ptr{Cvoid}, Ptr{Cvoid}, UInt32, Ptr{Cstring}), ctx, op, _PJ_PROJ_5, C_NULL))
    _proj_destroy(op)
    isempty(pipe) && error("PROJ: operation \"$(_proj_name(op0))\" has no PROJ pipeline: $(_proj_errstr(ctx))")
    return pipe
end

_crs_wkt2(ctx, P) = _proj_str(ccall((:proj_as_wkt, _PROJ.libproj), Cstring,
                                    (Ptr{Cvoid}, Ptr{Cvoid}, UInt32, Ptr{Cstring}), ctx, P, _PJ_WKT2_2019, C_NULL))

# ── The registry ─────────────────────────────────────────────────────────────

"""
    reset_crs_ops!()

Forget the operations chosen so far (the start of a run: `run_flood_model`;
the mesh's recorded ones are then registered again from its metadata).
"""
function reset_crs_ops!()
    lock(_CRS_LOCK) do
        empty!(_CRS_OPS); empty!(_CRS_KEYS)
        foreach(_proj_destroy, _CRS_PJS); empty!(_CRS_PJS)
        _CRS_GEN[] += 1
        _UNRECORDED_MESH[] = false
    end
    return nothing
end

"""
    crs_ops() → Vector{CRSOp}

The operations chosen (or registered from a mesh) in this run, in order.
"""
crs_ops() = lock(() -> copy(_CRS_OPS), _CRS_LOCK)

_km_lon(lat) = 111.32 * cosd(lat)
const _KM_LAT = 110.57

# How far (km) the lon/lat box b reaches beyond area a, and on which sides.
function _beyond_km(a::NTuple{4,Float64}, b::NTuple{4,Float64})
    lat = 0.5 * (b[2] + b[4])
    d = (west = max(0.0, a[1] - b[1]) * _km_lon(lat), south = max(0.0, a[2] - b[2]) * _KM_LAT,
         east = max(0.0, b[3] - a[3]) * _km_lon(lat), north = max(0.0, b[4] - a[4]) * _KM_LAT)
    return d
end

_fmt_deg(x) = string(round(x; digits = 3))
_fmt_box(b) = "lon $(_fmt_deg(b[1]))–$(_fmt_deg(b[3])), lat $(_fmt_deg(b[2]))–$(_fmt_deg(b[4]))"

function _check_area!(e::CRSOp, box::NTuple{4,Float64}, what::AbstractString)
    d = _beyond_km(e.area, box)
    worst = maximum(values(d))
    worst > max(0.05, e.reported_km + 0.5) || return nothing       # (50 m: area-of-use round-off)
    e.reported_km = worst
    sides = join(["$(round(v; digits = 1)) km $(k)" for (k, v) in pairs(d) if v > 0.05], ", ")
    acc = e.accuracy > 0 ? "$(e.accuracy) m" : "unknown"
    @warn "Coordinate transformation $(e.crs_name) ↔ WGS 84: $what ($(_fmt_box(box))) reaches " *
          "beyond the area of use of the operation chosen for it, \"$(e.name)\" " *
          "($(_fmt_box(e.area)); accuracy $acc inside it), by $sides. No single accurate operation " *
          "covers it all; the operation is used there too, extrapolated: its error grows with the " *
          "distance from that area (for a Helmert-type datum shift, typically well under a metre within " *
          "~10 km; not guaranteed). `--crs-op per-point` instead switches to PROJ's fallback there " *
          "(often a ballpark transformation with no datum shift: ~100 m off for many datums)." *
          (_UNRECORDED_MESH[] ?
           " The loaded mesh records no coordinate operations (made before 0.13.0?): if it was made from " *
           "or sampled from a raster in this CRS, it was placed or sampled there with PROJ's per-point " *
           "choice, which may differ from this operation by ~100 m beyond its area — rebuild the mesh, " *
           "or run with --crs-op per-point." : "")
    return nothing
end

# The registry entry for the CRS `def` (0: WGS 84 itself — no transformation),
# chosen for the lon/lat extent `aoi` if new. `aoi === nothing`: from
# `pts = (xs, ys, in_crs)` (the points about to be transformed; in_crs: they
# are in the CRS, not lon/lat).
function _crs_entry(def::AbstractString; aoi = nothing, pts = nothing, what = "the extent")
    lock(_CRS_LOCK) do
        k = get(_CRS_KEYS, def, -1)
        k >= 0 && return k
        ctx = _registry_ctx()
        H = _horizontal_crs(ctx, def)
        if _proj_equivalent(ctx, H, _WGS84_PJ[])
            _proj_destroy(H); _CRS_KEYS[String(def)] = 0
            return 0
        end
        for (i, P) in enumerate(_CRS_PJS)
            if _proj_equivalent(ctx, H, P)
                _proj_destroy(H); _CRS_KEYS[String(def)] = i
                return i
            end
        end
        box = if aoi !== nothing
            NTuple{4,Float64}(aoi)
        elseif pts !== nothing && !isempty(pts[1])
            xs, ys, in_crs = pts
            x0, x1 = _finite_extrema(xs); y0, y1 = _finite_extrema(ys)
            in_crs ? _crs_box_lonlat(ctx, H, x0, y0, x1, y1) : (x0, y0, x1, y1)
        else
            _proj_area(ctx, H)
        end
        c = _choose_operation(ctx, H, box)
        e = CRSOp(_crs_wkt2(ctx, H), _proj_name(H), c.name, c.pipeline, c.pipeline_inverse,
                  c.accuracy, c.area, box, 0.0)
        push!(_CRS_OPS, e); push!(_CRS_PJS, H)
        i = length(_CRS_OPS); _CRS_KEYS[String(def)] = i
        @info "Coordinate transformation $(e.crs_name) ↔ WGS 84: \"$(e.name)\" " *
              "(accuracy $(e.accuracy > 0 ? "$(e.accuracy) m" : "unknown"), area of use $(_fmt_box(e.area))), " *
              "one operation for every point (chosen for $(_fmt_box(box)))"
        occursin(r"(?i)ballpark", e.name) &&
            @warn "Coordinate transformation $(e.crs_name) ↔ WGS 84: PROJ knows no datum transformation " *
                  "for $(_fmt_box(box)); \"$(e.name)\" applies no datum shift (errors up to ~100 m or more, " *
                  "depending on the datum)"
        _check_area!(e, box, what)
        return i
    end
end

function _finite_extrema(v)
    lo = Inf; hi = -Inf
    @inbounds for x in v
        isfinite(x) || continue
        lo = min(lo, x); hi = max(hi, x)
    end
    return lo, hi
end

"""
    pin_crs_op!(crs, lonlat_box; what = "the mesh") → CRSOp or nothing

Choose the operation for `crs` (WKT, "EPSG:n", …) ↔ WGS 84 now, for the
lon/lat extent `lonlat_box = (west, south, east, north)` — unless one is
already chosen or registered for that CRS, which is then checked against the
extent (a warning if it reaches beyond the operation's area of use).
`nothing` for WGS 84 itself and in `"per-point"` mode.
"""
function pin_crs_op!(crs::AbstractString, box; what::AbstractString = "the mesh")
    (isempty(crs) || crs_op_mode() == "per-point") && return nothing
    i = _crs_entry(crs; aoi = box, what)
    i == 0 && return nothing
    e = lock(() -> _CRS_OPS[i], _CRS_LOCK)
    lock(() -> _check_area!(e, NTuple{4,Float64}(box), what), _CRS_LOCK)
    return e
end

"""
    mesh_lonlat_box(mesh) → (west, south, east, north)

The lon/lat extent of the mesh's cell polygons.
"""
function mesh_lonlat_box(mesh)
    w = Inf; s = Inf; e = -Inf; n = -Inf
    for i in 1:length(mesh.cells)
        b = cell_ring(mesh, i)
        for v in b
            x = Float64(v[1]); y = Float64(v[2])
            w = min(w, x); e = max(e, x); s = min(s, y); n = max(n, y)
        end
        if isempty(b)
            c = mesh.cells[i]
            w = min(w, c.center_lon); e = max(e, c.center_lon)
            s = min(s, c.center_lat); n = max(n, c.center_lat)
        end
    end
    return (w, s, e, n)
end

pin_crs_op!(crs::AbstractString, mesh::AnyMesh; what::AbstractString = "the mesh") =
    (isempty(crs) || crs_op_mode() == "per-point") ? nothing :
    pin_crs_op!(crs, mesh_lonlat_box(mesh); what)

# ── Transforming ─────────────────────────────────────────────────────────────

# This task's PROJ context and pipeline objects (PROJ objects are not
# thread-safe; a task does not migrate during a ccall). Freed with the task.
mutable struct _TaskProj
    gen::Int
    ctx::Ptr{Cvoid}
    pj::Dict{Int,Ptr{Cvoid}}                  # ±entry (−: the inverse pipeline)
    function _TaskProj(gen)
        t = new(gen, _proj_context(), Dict{Int,Ptr{Cvoid}}())
        finalizer(t) do t
            foreach(_proj_destroy, values(t.pj))
            ccall((:proj_context_destroy, _PROJ.libproj), Cvoid, (Ptr{Cvoid},), t.ctx)
        end
    end
end

function _task_pj(i::Int)
    tls = task_local_storage()
    gen = _CRS_GEN[]
    tp = get(tls, :flooda5_proj, nothing)
    if !(tp isa _TaskProj) || tp.gen != gen
        tp = _TaskProj(gen); tls[:flooda5_proj] = tp
    end
    return get!(tp.pj, i) do
        e = lock(() -> _CRS_OPS[abs(i)], _CRS_LOCK)
        _proj_create(tp.ctx, (i > 0 || isempty(e.pipeline_inverse)) ? e.pipeline : e.pipeline_inverse)
    end
end

const _PIPE_EVAL = Dict{String,Any}()        # pipeline string → PipelineEval, or nothing (PROJ)

# The pipeline's Julia evaluator (CRSEval.jl), or nothing: PROJ evaluates it
# (a warning, once per pipeline, in "julia" mode)
function _pipeline_eval(pipe::AbstractString, opname::AbstractString)
    lock(_CRS_LOCK) do
        get!(_PIPE_EVAL, pipe) do
            P = parse_pipeline(pipe)
            P === nothing && @warn "Coordinate transformation \"$opname\": a step of its pipeline is not " *
                                   "one FloodA5 evaluates (mesh/CRSEval.jl), so PROJ evaluates it — with the " *
                                   "platform's maths library, so a mesh built from it can differ in the last " *
                                   "bits from one built on another CPU. Pipeline: $pipe"
            P
        end
    end
end

"""
    crs_evaluator(e::CRSOp) → "julia" | "proj"

Who evaluates operation `e` in this run: Julia (`PipelineEval`) when the
mode is `"julia"` and every step of both its pipelines is one CRSEval.jl
knows, PROJ otherwise.
"""
function crs_evaluator(e::CRSOp)
    crs_eval_mode() == "julia" || return "proj"
    _pipeline_eval(e.pipeline, e.name) === nothing && return "proj"
    isempty(e.pipeline_inverse) || _pipeline_eval(e.pipeline_inverse, e.name) !== nothing || return "proj"
    return "julia"
end

function _pinned_trans!(xs::Vector{Float64}, ys::Vector{Float64}, i::Int, dir::Int32)
    n = length(xs)
    n == 0 && return nothing
    e = lock(() -> _CRS_OPS[i], _CRS_LOCK)
    if crs_evaluator(e) == "julia"
        inv_given = dir == _PJ_FWD || !isempty(e.pipeline_inverse)
        P = _pipeline_eval(dir == _PJ_FWD || !inv_given ? e.pipeline : e.pipeline_inverse, e.name)
        eval_pipeline!(P, xs, ys, zeros(n); inverse = !inv_given)
        bad = count(k -> !(isfinite(xs[k]) && isfinite(ys[k]) && abs(xs[k]) < 1e30), 1:n)
        bad > 0 && error("Coordinate transformation $(e.crs_name) ↔ WGS 84 with \"$(e.name)\" failed for " *
                         "$bad of $n point(s) (outside the projection's domain?)")
        return nothing
    end
    # each direction its own pipeline, run forward (a record without an
    # inverse pipeline, e.g. from mesh/crs_ops.py: the pipeline inverted)
    P = _task_pj(dir == _PJ_FWD ? i : -i)
    inv_given = dir == _PJ_FWD || !isempty(lock(() -> _CRS_OPS[i].pipeline_inverse, _CRS_LOCK))
    zs = zeros(n)
    GC.@preserve xs ys zs begin
        ccall((:proj_trans_generic, _PROJ.libproj), Csize_t,
              (Ptr{Cvoid}, Int32, Ptr{Float64}, Csize_t, Csize_t, Ptr{Float64}, Csize_t, Csize_t,
               Ptr{Float64}, Csize_t, Csize_t, Ptr{Float64}, Csize_t, Csize_t),
              P, inv_given ? _PJ_FWD : _PJ_INV, xs, 8, n, ys, 8, n, zs, 8, n, C_NULL, 0, 0)
    end
    bad = count(k -> !(isfinite(xs[k]) && isfinite(ys[k]) && abs(xs[k]) < 1e30), 1:n)
    if bad > 0
        e = lock(() -> _CRS_OPS[i], _CRS_LOCK)
        error("Coordinate transformation $(e.crs_name) ↔ WGS 84 with \"$(e.name)\" failed for $bad of $n " *
              "point(s) (outside the operation's grid?). Use --crs-op per-point (FLOODA5_CRS_OP=per-point) " *
              "for PROJ's per-point choice.")
    end
    return nothing
end

# Before 0.13.0 (--crs-op per-point): GDAL's per-point choice.
function _gdal_crs(def::AbstractString)
    s = strip(def)
    if startswith(uppercase(s), "EPSG:")
        return _crs_gis(parse(Int, s[6:end]))
    end
    return _crs_gis(String(def))
end

function _gdal_trans!(xs, ys, src, dst)
    zs = zeros(length(xs))
    ArchGDAL.createcoordtrans(src, dst) do xform
        ArchGDAL.transform!(xs, ys, zs, xform)
    end
    return nothing
end

"""
    to_wgs84!(xs, ys, crs; what = "the extent") → (xs, ys)

Transform coordinates in `crs` (WKT, "EPSG:n", …; x = easting, y = northing
whatever the CRS's own axis order) to lon/lat (WGS 84), in place, with the
CRS's one operation (`CRSOp`; chosen now for the points' extent if the CRS
has none yet). An empty `crs` leaves them (taken as lon/lat already).
"""
function to_wgs84!(xs::Vector{Float64}, ys::Vector{Float64}, crs::AbstractString;
                   what::AbstractString = "the extent")
    isempty(crs) && return xs, ys
    if crs_op_mode() == "per-point"
        _gdal_trans!(xs, ys, _gdal_crs(crs), _crs_gis(4326))
        return xs, ys
    end
    i = _crs_entry(crs; pts = (xs, ys, true), what)
    i == 0 && return xs, ys
    _pinned_trans!(xs, ys, i, _PJ_FWD)
    return xs, ys
end

"""
    from_wgs84!(lons, lats, crs; what = "the extent") → (xs, ys)

The inverse of `to_wgs84!`: lon/lat to `crs` (x = easting, y = northing), in
place, with the same operation inverted.
"""
function from_wgs84!(xs::Vector{Float64}, ys::Vector{Float64}, crs::AbstractString;
                     what::AbstractString = "the extent")
    isempty(crs) && return xs, ys
    if crs_op_mode() == "per-point"
        _gdal_trans!(xs, ys, _crs_gis(4326), _gdal_crs(crs))
        return xs, ys
    end
    i = _crs_entry(crs; pts = (xs, ys, false), what)
    i == 0 && return xs, ys
    _pinned_trans!(xs, ys, i, _PJ_INV)
    return xs, ys
end

# ── Records (mesh metadata `crs_operations`, the run record) ───────────────

_crs_op_dict(e::CRSOp) = Dict{String,Any}(
    "crs" => e.crs_name, "crs_wkt" => e.crs_wkt, "operation" => e.name, "pipeline" => e.pipeline,
    "pipeline_inverse" => e.pipeline_inverse,
    "accuracy_m" => e.accuracy, "area_of_use" => collect(e.area), "chosen_for" => collect(e.aoi),
    "evaluator" => crs_evaluator(e))

"""
    crs_ops_json(ops = crs_ops()) → String

The operations as a JSON array (one object per CRS: `crs`, `crs_wkt`,
`operation`, `pipeline`, `pipeline_inverse`, `accuracy_m`, `area_of_use`, `chosen_for`) — the
`crs_operations` value in mesh metadata and the run record
(docs/DATA_FORMATS.md). "[]" for none.
"""
crs_ops_json(ops::AbstractVector{CRSOp} = crs_ops()) = JSON3.write([_crs_op_dict(e) for e in ops])

"""
    register_crs_ops!(json) → Int

Register recorded operations (a `crs_operations` JSON array, e.g. a loaded
mesh's) so that this run uses them for their CRSs. A recorded operation
replaces one chosen in this process for the same CRS. Returns the number
registered; nothing in `"per-point"` mode.
"""
function register_crs_ops!(json::AbstractString)
    (isempty(json) || crs_op_mode() == "per-point") && return 0
    recs = JSON3.read(json)
    n = 0
    lock(_CRS_LOCK) do
        ctx = _registry_ctx()
        for r in recs
            H = _horizontal_crs(ctx, String(r["crs_wkt"]))
            a = Float64.(collect(r["area_of_use"])); b = Float64.(collect(get(r, "chosen_for", r["area_of_use"])))
            e = CRSOp(String(r["crs_wkt"]), String(r["crs"]), String(r["operation"]), String(r["pipeline"]),
                      String(get(r, "pipeline_inverse", "")), Float64(r["accuracy_m"]), Tuple(a), Tuple(b), 0.0)
            j = findfirst(P -> _proj_equivalent(ctx, H, P), _CRS_PJS)
            if j === nothing
                push!(_CRS_OPS, e); push!(_CRS_PJS, H)
            else
                _CRS_OPS[j].pipeline == e.pipeline ||
                    @info "Coordinate transformation $(e.crs_name) ↔ WGS 84: using the mesh's recorded " *
                          "\"$(e.name)\" (in place of \"$(_CRS_OPS[j].name)\")"
                _CRS_OPS[j] = e; _proj_destroy(_CRS_PJS[j]); _CRS_PJS[j] = H
            end
            n += 1
        end
        empty!(_CRS_KEYS)                  # (string → entry: entries may have changed)
        _CRS_GEN[] += 1                    # (task caches hold the old pipelines)
    end
    return n
end

"""
    record_crs_ops!(mesh) → mesh

Put the operations of this run (`crs_ops()`, merged with those the mesh
already records) in `mesh.meta["crs_operations"]`, so that the mesh file and
the run's output keep them (a loaded mesh's are registered again:
`register_crs_ops!`). Nothing in `"per-point"` mode or when there are none.
"""
function record_crs_ops!(mesh::AnyMesh)
    crs_op_mode() == "per-point" && return mesh
    return _record_ops!(mesh, crs_ops())
end

"""
    record_crs_ops!(mesh, crs) → mesh

The same for the one operation of `crs` (the CRS of a raster sampled onto the
mesh); nothing for WGS 84 itself or an empty `crs`.
"""
function record_crs_ops!(mesh::AnyMesh, crs::AbstractString)
    (isempty(crs) || crs_op_mode() == "per-point") && return mesh
    i = _crs_entry(crs; aoi = mesh_lonlat_box(mesh), what = "the mesh")
    i == 0 && return mesh
    return _record_ops!(mesh, [lock(() -> _CRS_OPS[i], _CRS_LOCK)])
end

function _record_ops!(mesh::AnyMesh, ops::AbstractVector{CRSOp})
    isempty(ops) && return mesh
    recs = Any[_crs_op_dict(e) for e in ops]
    old = get(mesh.meta, "crs_operations", "")
    if old isa AbstractString && !isempty(old)
        for r in JSON3.read(old)
            any(q -> q["crs_wkt"] == r["crs_wkt"], recs) || push!(recs, Dict{String,Any}(String(k) => v for (k, v) in r))
        end
    end
    mesh.meta["crs_operations"] = JSON3.write(recs)
    return mesh
end

# A loaded mesh's `crs_operations` (load_mesh_geoparquet)
function _register_mesh_crs_ops!(meta::AbstractDict)
    v = get(meta, "crs_operations", nothing)
    _UNRECORDED_MESH[] = !(v isa AbstractString && !isempty(v))
    _UNRECORDED_MESH[] && return 0
    n = register_crs_ops!(v)
    n > 0 && @info "Coordinate transformations: $n recorded in the mesh, used for this run"
    return n
end
