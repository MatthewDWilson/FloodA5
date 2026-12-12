"""
    FloodA5Prep

The prepared-mesh file (fast start-up stage C, 2026-12): what `prepare_mesh`
computes from a mesh — everything of a model's initial state that depends on
the mesh alone — kept in an HDF5 file beside the mesh, so that a later run on
the same mesh skips the preparation. This module is the file: its layout, its
key, reading and writing. What goes in it (the `PreparedMesh` fields) is
`mesh/prepare/prepared_file.jl`.

Layout (format "flooda5-prepared-mesh", `PREP_LAYOUT` 2)
--------------------------------------------------------
    /                 attrs: format, layout, flooda5_version, created_utc,
                             mesh_sha256, mesh_size, mesh_path, builder_digest,
                             julia_version, blas, cpu
    /mesh             the mesh file's columns as the GeoParquet reader returns
                      them (layout 2, stage E): ids, resolutions, centres,
                      polygons, the scalar and array columns, the neighbour
                      lists, the ID scheme, the metadata — a run reads the
                      mesh from here, not from the GeoParquet file. A record
                      as below (its `fields` attribute).
    /order_spatial    one group per cell order ("variant"): the mesh prepared
    /order_file       in spatial (Morton) order or in the file's order
      attrs           variant, built_utc, build_seconds, and `fields`: one
                      line per field (name, kind, storage, dims or the
                      scalar's value; see "Values ↔ datasets" below)
      <field>         one 1-D dataset per array field, contiguous, uncompressed
                      (Int stored int32 when it fits; Bool/BitArray uint8;
                      String fixed-width bytes)
      <field>/        a subgroup for a structured field (adjacency, diamond table)

The key: the file is used only if `format`, `layout`, `mesh_sha256` (SHA-256 of
the mesh file's bytes), `builder_digest` (SHA-256 of the source of the code
that prepares a mesh, `builder_digest`) and `julia_version` all match, and
`/mesh` and the variant's group are there. Anything else — another mesh, edited builder code,
another Julia, a damaged file — is a miss: the caller prepares the mesh and
writes the file again (`write_variant`: a temporary file, renamed over the old
one; the other variant is carried over when the old file was valid).
docs/DATA_FORMATS.md §8.
"""
module FloodA5Prep

using HDF5
using SHA
using Dates
using LinearAlgebra: BLAS

const FORMAT_NAME = "flooda5-prepared-mesh"
const PREP_LAYOUT = 2           # 2 (stage E, 2026-12): /mesh
const VARIANTS    = ("spatial", "file")
const MESH_GROUP  = "mesh"

_nowutc() = Dates.format(Dates.now(Dates.UTC), "yyyy-mm-ddTHH:MM:SS") * "Z"

"""
    prep_path(mesh_path) → String

The prepared file of a mesh file: `X.parquet` → `X.prep.h5` beside it.
"""
prep_path(mesh_path::AbstractString) = splitext(String(mesh_path))[1] * ".prep.h5"

"SHA-256 (hex) of a file's bytes."
mesh_sha256(path::AbstractString) = bytes2hex(open(SHA.sha256, path))

_group(variant::AbstractString) = "order_" * variant

"""
    PrepKey(mesh_sha256, mesh_size, mesh_path, builder_digest; julia_version)

What a prepared file must match to be used (see the module docstring);
`mesh_size` and `mesh_path` are recorded, not compared.
"""
struct PrepKey
    mesh_sha256    :: String
    mesh_size      :: Int
    mesh_path      :: String
    builder_digest :: String
    julia_version  :: String
end
PrepKey(sha, size, path, digest; julia_version = string(VERSION)) =
    PrepKey(String(sha), Int(size), String(path), String(digest), String(julia_version))

"""
    check(path, key, variant) → (ok::Bool, reason::String)

Whether `path` is a prepared file for `key` holding `/mesh` and `variant`
(`nothing`: any or none); if not, why (for the log). Never throws: an
unreadable file is a reason.
"""
function check(path::AbstractString, key::PrepKey, variant::Union{Nothing,AbstractString})
    isfile(path) || return (false, "no prepared file")
    try
        h5open(path, "r") do f
            a = attributes(f)
            _attr(a, "format", "") == FORMAT_NAME || return (false, "not a prepared-mesh file")
            _attr(a, "layout", -1) == PREP_LAYOUT ||
                return (false, "layout $(_attr(a, "layout", "?")) (this version reads $PREP_LAYOUT)")
            _attr(a, "mesh_sha256", "") == key.mesh_sha256 || return (false, "the mesh file has changed")
            _attr(a, "builder_digest", "") == key.builder_digest ||
                return (false, "the code that prepares meshes has changed")
            _attr(a, "julia_version", "") == key.julia_version ||
                return (false, "made by Julia $(_attr(a, "julia_version", "?"))")
            haskey(f, MESH_GROUP) || return (false, "no mesh in the file")
            variant === nothing || haskey(f, _group(variant)) ||
                return (false, "no $variant cell order in the file")
            return (true, "valid")
        end
    catch e
        return (false, "unreadable ($(sprint(showerror, e; context = :limit => true) |> _first_line))")
    end
end

_first_line(s) = first(split(s, '\n'))
_attr(a, k, default) = haskey(a, k) ? read(a[k]) : default

"""
    file_info(path) → Dict

The root attributes and the variants held (`"variants"`), for reports and
tests.
"""
function file_info(path::AbstractString)
    h5open(path, "r") do f
        d = Dict{String,Any}(k => read(attributes(f)[k]) for k in keys(attributes(f)))
        d["variants"] = [v for v in VARIANTS if haskey(f, _group(v))]
        return d
    end
end

# ═══════════════════════════════════════════════════════════════════════════
# Values ↔ datasets
# ═══════════════════════════════════════════════════════════════════════════
# A record is an ordered list of `name => value`; names with a '/' go into
# subgroups. Its table of contents is the group attribute `fields`, one line
# per value: `name TAB kind TAB storage TAB dims-or-value`. Arrays are 1-D
# datasets (the array in Julia's column-major order) of `storage` (float64,
# int32, int64, uint8) with their dims (`8x472681`; strings: `width x n`
# bytes, zero-padded); scalars are in the line itself (storage `scalar`).
# `kind` is how to read the value back: Float64, Int, Bool, BitArray,
# String, Symbol, UInt8. One attribute and one plain read per array: reading
# compiles little (the run that reads the file pays that compilation).

const _I32 = (typemin(Int32), typemax(Int32))
_fits32(x) = isempty(x) || (_I32[1] <= minimum(x) && maximum(x) <= _I32[2])
const _STORAGE = Dict("float64" => Float64, "int32" => Int32, "int64" => Int64, "uint8" => UInt8)
_storage_name(::Type{Float64}) = "float64"
_storage_name(::Type{Int32}) = "int32"
_storage_name(::Type{Int64}) = "int64"
_storage_name(::Type{UInt8}) = "uint8"

# the line of `fields` for `name => v`, writing v's dataset into g
function _put!(g, name::AbstractString, v)
    if v isa Union{Bool,Int,Float64,String,Symbol}
        txt = v isa Float64 ? repr(v) : string(v)
        any(c -> c == '\t' || c == '\n', txt) && throw(ArgumentError("$name: a tab or newline in a scalar"))
        kind = v isa Bool ? "Bool" : v isa Int ? "Int" : v isa Float64 ? "Float64" : v isa Symbol ? "Symbol" : "String"
        return string(name, '\t', kind, "\tscalar\t", txt)
    end
    kind, data, dims = if v isa BitArray || (v isa AbstractArray && eltype(v) === Bool)
        (v isa BitArray ? "BitArray" : "Bool"), UInt8.(vec(v)), size(v)
    elseif v isa AbstractArray{Int}
        "Int", (_fits32(v) ? Int32.(vec(v)) : collect(Int64, vec(v))), size(v)
    elseif v isa AbstractArray{Float64}
        "Float64", collect(Float64, vec(v)), size(v)
    elseif v isa AbstractArray{UInt8}
        "UInt8", collect(UInt8, vec(v)), size(v)
    elseif v isa AbstractVector{String}
        w = isempty(v) ? 1 : max(1, maximum(ncodeunits, v))
        buf = zeros(UInt8, w * length(v))
        for (j, s) in enumerate(v)
            any(==(0x00), codeunits(s)) && throw(ArgumentError("$name: a string with a NUL byte"))
            copyto!(buf, (j - 1) * w + 1, codeunits(s), 1, ncodeunits(s))
        end
        "String", buf, (w, length(v))
    else
        throw(ArgumentError("prepared file: cannot store $name::$(typeof(v))"))
    end
    parts = split(name, '/')
    h = g
    for p in parts[1:end-1]
        h = haskey(h, p) ? h[p] : create_group(h, p)
    end
    h[parts[end]] = data
    return string(name, '\t', kind, '\t', _storage_name(eltype(data)), '\t', join(dims, 'x'))
end

function _read_flat(d::HDF5.Dataset, ::Type{T}, n::Int) where {T}
    buf = Vector{T}(undef, n)
    n == 0 || HDF5.API.h5d_read(d, HDF5.datatype(T), HDF5.API.H5S_ALL, HDF5.API.H5S_ALL,
                                HDF5.API.H5P_DEFAULT, buf)
    return buf
end

function _get(g, name::AbstractString, kind::AbstractString, storage::AbstractString, spec::AbstractString)
    if storage == "scalar"
        return kind == "Int" ? parse(Int, spec) : kind == "Float64" ? parse(Float64, spec) :
               kind == "Bool" ? parse(Bool, spec) : kind == "Symbol" ? Symbol(spec) : String(spec)
    end
    dims = Tuple(parse(Int, x) for x in split(spec, 'x'))
    n = prod(dims; init = 1)
    d = g[name]
    T = _STORAGE[storage]
    x = T === Float64 ? _read_flat(d, Float64, n) : T === Int32 ? _read_flat(d, Int32, n) :
        T === Int64 ? _read_flat(d, Int64, n) : _read_flat(d, UInt8, n)
    close(d)
    return kind == "Float64" ? reshape(x, dims) : kind == "Int" ? reshape(_to_int(x), dims) :
           kind == "Bool" ? reshape(_to_bool(x), dims) : kind == "BitArray" ? BitArray(reshape(_to_bool(x), dims)) :
           kind == "String" ? _to_strings(x, dims[1], dims[2]) : reshape(x, dims)
end

# (small typed helpers: the decoding loops compile once per array type)
_to_int(x::Vector{Int}) = x
_to_int(x::Vector{Int32}) = convert(Vector{Int}, x)
_to_int(x::Vector) = convert(Vector{Int}, x)
function _to_bool(x::Vector{UInt8})
    y = Vector{Bool}(undef, length(x))
    @inbounds for i in eachindex(x)
        y[i] = x[i] != 0x00
    end
    return y
end
_to_bool(x::Vector) = _to_bool(convert(Vector{UInt8}, x))
function _to_strings(x::Vector{UInt8}, w::Int, n::Int)
    out = Vector{String}(undef, n)
    GC.@preserve x for j in 1:n
        o = (j - 1) * w
        k = 0
        @inbounds while k < w && x[o + k + 1] != 0x00
            k += 1
        end
        out[j] = unsafe_string(pointer(x, o + 1), k)
    end
    return out
end
_to_strings(x::Vector, w::Int, n::Int) = _to_strings(convert(Vector{UInt8}, x), w, n)

"""
    read_record(group; skip = nothing) → Dict{String,Any}

Every value stored in a variant's group (its `fields` table), typed back
(`Int` indices, `Bool`, `BitVector`, `String` vectors, the arrays in their
shapes); names with a '/' as nested Dicts. `skip(name)` true: not read.
"""
function read_record(g; skip = nothing)::Dict{String,Any}
    r = Dict{String,Any}()
    for line in split(read_attribute(g, "fields")::String, '\n'; keepempty = false)
        name, kind, storage, spec = split(line, '\t'; limit = 4)
        skip === nothing || !skip(name) || continue
        v = _get(g, name, kind, storage, spec)
        parts = split(name, '/')
        h = r
        for p in parts[1:end-1]
            h = get!(() -> Dict{String,Any}(), h, String(p))::Dict{String,Any}
        end
        h[String(parts[end])] = v
    end
    return r
end

"""
    read_variant(path, variant) → Dict{String,Any}

The record of one variant (`read_record`). Errors if the file or the group
cannot be read; check the key first (`check`).
"""
read_variant(path::AbstractString, variant::AbstractString) =
    h5open(f -> read_record(f[_group(variant)]), path, "r")

"""
    read_mesh(path; neighbours = false) → Dict{String,Any}

The record of `/mesh` (`read_record`); the neighbour lists' entries
(`nb_index`, `nb_extras`) only with `neighbours = true` (a run needs only
their lengths, `nb_count`). Errors if it cannot be
read; check the key first (`check`).
"""
read_mesh(path::AbstractString; neighbours::Bool = false) =
    h5open(f -> read_record(f[MESH_GROUP]; skip = neighbours ? nothing : n -> n == "nb_index" || n == "nb_extras"),
           path, "r")

function _write_record!(g, record)
    lines = String[]
    for (name, v) in record
        push!(lines, _put!(g, name, v))
    end
    attributes(g)["fields"] = join(lines, '\n')
    return nothing
end

"""
    write_variant(path, key, variant, record; mesh = nothing, attrs = Dict(), flooda5_version = "")

Write `record` (ordered `name => value` pairs) as the `variant` group of the
prepared file `path` for `key`, and `mesh` (a record) as its `/mesh` —
`nothing`: the `/mesh` of the file there, which must be valid for `key`.
Atomic: the file is written as `path.tmp-<pid>` and renamed over `path`; a
valid file for the same key keeps its other variant (copied into the new
file). Throws if the file cannot be written or renamed (the caller warns and
goes on without it); the temporary file is removed then.
"""
function write_variant(path::AbstractString, key::PrepKey, variant::AbstractString, record;
                       mesh = nothing, attrs::AbstractDict = Dict{String,Any}(),
                       flooda5_version::AbstractString = "")
    variant in VARIANTS || throw(ArgumentError("variant must be one of $VARIANTS (got $variant)"))
    old_ok = check(path, key, nothing)[1]
    mesh === nothing && !old_ok && throw(ArgumentError("write_variant: no mesh record and no valid /mesh to keep"))
    others = old_ok ? [v for v in VARIANTS if v != variant && check(path, key, v)[1]] : String[]
    tmp = string(path, ".tmp-", getpid())
    try
        h5open(tmp, "w") do f
            a = attributes(f)
            a["format"] = FORMAT_NAME
            a["layout"] = PREP_LAYOUT
            a["flooda5_version"] = String(flooda5_version)
            a["created_utc"] = _nowutc()
            a["mesh_sha256"] = key.mesh_sha256
            a["mesh_size"] = key.mesh_size
            a["mesh_path"] = key.mesh_path
            a["builder_digest"] = key.builder_digest
            a["julia_version"] = key.julia_version
            a["blas"] = string(BLAS.get_config())        # recorded, not compared
            a["cpu"] = Sys.CPU_NAME
            if !isempty(others) || mesh === nothing
                h5open(path, "r") do src
                    mesh === nothing && HDF5.copy_object(src[MESH_GROUP], f, MESH_GROUP)
                    for v in others
                        HDF5.copy_object(src[_group(v)], f, _group(v))
                    end
                end
            end
            if mesh !== nothing
                gm = create_group(f, MESH_GROUP)
                attributes(gm)["mesh_sha256"] = key.mesh_sha256
                _write_record!(gm, mesh)
            end
            g = create_group(f, _group(variant))
            attributes(g)["variant"] = String(variant)
            attributes(g)["built_utc"] = _nowutc()
            for (k, v) in attrs
                attributes(g)[String(k)] = v
            end
            _write_record!(g, record)
        end
        Base.Filesystem.rename(tmp, path)       # atomic replace (MoveFileEx on Windows)
    catch
        isfile(tmp) && try rm(tmp; force = true) catch end
        rethrow()
    end
    return path
end

# ═══════════════════════════════════════════════════════════════════════════
# Builder digest: the source of the code that prepares a mesh
# ═══════════════════════════════════════════════════════════════════════════
# Starting from the root functions (`prepare_mesh` and the file's own
# encoder/decoder), every function it calls that belongs to this code base
# (its module is Main or a module inside Main, and its methods are defined in
# files under `root_dir`) is followed through its lowered code — closures,
# keyword-argument bodies, constructors of the repository's types and
# `Module.f` calls included. The digest is the SHA-256 of the source text of
# every method reached (the whole top-level expression at its definition
# line, comments included) and of the values of the plain constants they
# read. So an edit to any of that code makes every prepared file a miss.
# Not followed: methods the code base adds to functions of Base or of
# packages (e.g. `Base.length(::PreparedMesh)`) — keep builder code in the
# code base's own functions (CLAUDE.md).

# (every function has a type of its own: the walker's helpers take their
# arguments @nospecialize and compare with ===, or each function reached would
# compile them anew — seconds per run)
_inroot(file, root) = startswith(lowercase(normpath(string(file))), lowercase(normpath(root)))

_in_main(m::Module) = Base.moduleroot(m) === Main

function _owner_module(@nospecialize x)
    x isa Function && return parentmodule(typeof(x))
    x isa DataType && return parentmodule(x)
    x isa UnionAll && return parentmodule(Base.unwrap_unionall(x))
    return nothing
end

function _methods_of(@nospecialize x)
    ms = Method[]
    try
        if x isa Function
            for m in methods(x); push!(ms, m); end
        elseif x isa Union{DataType,UnionAll}
            T = Base.unwrap_unionall(x)
            if T isa DataType && T <: Function && !isabstracttype(T)
                # a closure type (captures variables): the methods of its instances
                for mm in Base._methods_by_ftype(Tuple{T,Vararg{Any}}, -1, Base.get_world_counter())
                    push!(ms, mm.method)
                end
            else
                for m in methods(x); push!(ms, m); end
            end
        end
    catch
    end
    return ms
end

# the values a lowered method body refers to (GlobalRefs and `M.name`)
function _refs(m::Method)
    out = Pair{GlobalRef,Any}[]
    ci = try
        Base.uncompressed_ast(m)
    catch
        return out
    end
    ssamod = Dict{Int,Module}()
    resolve(x) = x isa GlobalRef ? (isdefined(x.mod, x.name) ? getglobal(x.mod, x.name) : nothing) :
                 x isa Core.SSAValue ? get(ssamod, x.id, nothing) : nothing
    function scan(x)
        if x isa GlobalRef
            v = resolve(x)
            v === nothing || push!(out, Pair{GlobalRef,Any}(x, v))
        elseif x isa Expr
            r = x.head === :call && length(x.args) == 3 ? resolve(x.args[1]) : nothing
            if r === getproperty || r === getfield
                mod = resolve(x.args[2]); s = x.args[3]
                s isa QuoteNode && (s = s.value)
                if mod isa Module && s isa Symbol && isdefined(mod, s)
                    push!(out, Pair{GlobalRef,Any}(GlobalRef(mod, s), getglobal(mod, s)))
                end
            end
            foreach(scan, x.args)
        elseif x isa Core.ReturnNode
            isdefined(x, :val) && scan(x.val)
        elseif x isa Core.GotoIfNot
            scan(x.cond)
        end
    end
    for (i, st) in enumerate(ci.code)
        if st isa GlobalRef
            v = resolve(st)
            v isa Module && (ssamod[i] = v)
        end
        scan(st)
    end
    return out
end

const _SRC_CACHE = Dict{String,String}()

# the top-level expression that starts at `line` of `file`, as text
function _source_at(file::AbstractString, line::Integer)
    text = get!(_SRC_CACHE, file) do
        isfile(file) ? read(file, String) : ""
    end
    isempty(text) && return "<no source: $(basename(file)):$line>"
    pos = 1
    for _ in 2:line
        k = findnext('\n', text, pos)
        k === nothing && return "<line $line beyond $(basename(file))>"
        pos = k + 1
    end
    ex, nxt = try
        Meta.parse(text, pos; greedy = true, raise = false)
    catch
        (nothing, pos)
    end
    stop = nxt > pos ? prevind(text, nxt) : something(findnext('\n', text, pos), lastindex(text))
    return rstrip(text[pos:stop])
end

"""
    builder_digest(roots; root_dir) → (digest::String, covered::Vector{String})

The digest of the code reached from the functions `roots` (see above), and
what it covers (`file:line name` of each method, then `const name = value`),
for tests and reports.
"""
function builder_digest(roots; root_dir::AbstractString)
    seen = Set{Method}()
    texts = Dict{Tuple{String,Int},String}()      # (file, line) → source
    names = Dict{Tuple{String,Int},String}()
    consts = Dict{String,String}()
    queue = Any[roots...]
    visited = IdDict{Any,Nothing}()
    while !isempty(queue)
        x = popfirst!(queue)
        haskey(visited, x) && continue
        visited[x] = nothing
        mod = _owner_module(x)
        (mod === nothing || !_in_main(mod)) && continue
        for m in _methods_of(x)
            _inroot(m.file, root_dir) || continue
            m in seen && continue
            push!(seen, m)
            file = string(m.file)
            # closures and keyword bodies (#…) are in their parent's text
            if !startswith(string(m.name), "#")
                k = (file, Int(m.line))
                haskey(texts, k) || (texts[k] = _source_at(file, m.line);
                                     names[k] = string(m.name))
            end
            for p in _refs(m)
                ref = p.first; v = p.second
                if v isa Union{Function,DataType,UnionAll}
                    haskey(visited, v) || push!(queue, v)
                elseif _in_main(ref.mod) && isconst(ref.mod, ref.name) &&
                       (isbits(v) || v isa Union{String,Symbol}) && !Base.issingletontype(typeof(v))
                    # (singletons hold no value: `ENV` is one, and its repr is
                    # the process's environment)
                    consts[string(ref.mod, ".", ref.name)] = repr(v)
                end
            end
        end
    end
    ctx = SHA.SHA256_CTX()
    srcs = sort!(collect(values(texts)))
    for s in srcs
        SHA.update!(ctx, Vector{UInt8}(codeunits(s))); SHA.update!(ctx, UInt8[0x00])
    end
    cl = sort!(["const $(split(k, '.')[end]) = $v" for (k, v) in consts])
    for s in cl
        SHA.update!(ctx, Vector{UInt8}(codeunits(s))); SHA.update!(ctx, UInt8[0x00])
    end
    covered = sort!(["$(relpath(k[1], root_dir)):$(k[2]) $(names[k])" for k in keys(texts)])
    return bytes2hex(SHA.digest!(ctx)), vcat(covered, cl)
end

end # module
