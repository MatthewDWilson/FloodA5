# mesh/prepare/prepared_file.jl
# -----------------------------
# Fast start-up, stage C (2026-12): the prepared mesh kept in a file beside
# the mesh (`X.parquet` → `X.prep.h5`), so that a run on a mesh prepared
# before skips `prepare_mesh`. The file format and its key are
# io/FloodA5Prep.jl (`PREP`); here: a `PreparedMesh` as a record of named
# arrays and back, and the run's use of the file (`prepared_mesh_for_run`).
# projectinstructions/FloodA5_FastStartup_Design_2026-12.md §2;
# docs/DATA_FORMATS.md §8.
#
# The builder digest (the file's code key) covers `prepare_mesh` and
# everything it calls in this code base, and the record functions below:
# editing any of them makes old files misses (rebuilt on the next run).
#
# Stage E (2026-12): the file also holds the mesh itself (`/mesh`: the
# GeoParquet file's columns as `A5Grid.load_mesh_columns` reads them), so that
# a run on a mesh prepared before reads a `MeshData` from it — no GeoParquet
# load, no `A5Mesh` (`prepared_mesh_data`); the run path takes either.

if !isdefined(Main, :FloodA5Prep)
    include(joinpath(@__DIR__, "..", "..", "io", "FloodA5Prep.jl"))
end
const PREP = FloodA5Prep

const _REPO_DIR = normpath(joinpath(@__DIR__, "..", ".."))
const _FALLBACK_CODES = (:none, :distance_avg, :single, :degenerate)   # stored as 0…3

# ── PreparedMesh ↔ record ─────────────────────────────────────────────────
"""
    _prepared_record(pm) → Vector{Pair{String,Any}}

`pm` as named values for the file: every field under its own name; the
adjacency `Dict` as cell indices in its iteration order (`adjacency/keys`,
`offsets`, `values`; IDs that are not cells of the mesh, by negative index,
in `adjacency/extra`); the diamond table under `diamond_table/` (its vertex
Dict as the vertex keys in the order of its vertices (`DIAMOND_VERTEX_ORDER`) with each record's condition number and
fallback code — the cell indices and weights are its CSR arrays — and each
edge's vertex keys as indices into them).
"""
function _prepared_record(pm::PreparedMesh)
    rec = Pair{String,Any}[]
    for f in fieldnames(PreparedMesh)
        v = getfield(pm, f)
        if f === :adjacency
            append!(rec, _adjacency_record(v, pm.cell_ids))
        elseif f === :diamond_table
            push!(rec, "has_diamond" => v !== nothing)
            v === nothing || append!(rec, _diamond_record(v))
        else
            push!(rec, String(f) => v)
        end
    end
    return rec
end

function _adjacency_record(adj::Dict{String,Vector{String}}, ids::Vector{String})
    id_idx = Dict{String,Int}(ids[i] => i for i in eachindex(ids))
    extra = String[]; extra_idx = Dict{String,Int}()
    code(s) = (i = get(id_idx, s, 0); i > 0 ? i : -get!(() -> (push!(extra, s); length(extra)), extra_idx, s))
    ks = Vector{Int}(undef, length(adj))
    offs = Vector{Int}(undef, length(adj) + 1); offs[1] = 0
    vals = Int[]
    for (j, (k, v)) in enumerate(adj)
        ks[j] = code(k)
        for s in v
            push!(vals, code(s))
        end
        offs[j + 1] = length(vals)
    end
    return Pair{String,Any}["adjacency/keys" => ks, "adjacency/offsets" => offs, "adjacency/values" => vals,
            "adjacency/extra" => extra]
end

_adjacency_from_record(r::AbstractDict, ids::Vector{String}) =
    _adjacency_build(r["keys"], r["offsets"], r["values"], ids, r["extra"])

function _adjacency_build(ks::Vector{Int}, offs::Vector{Int}, vals::Vector{Int}, ids::Vector{String},
                          extra::Vector{String})
    adj = Dict{String,Vector{String}}()
    sizehint!(adj, length(ks))
    @inbounds for j in eachindex(ks)
        v = Vector{String}(undef, offs[j+1] - offs[j])
        for (a, k) in enumerate(offs[j]+1:offs[j+1])
            c = vals[k]
            v[a] = c > 0 ? ids[c] : extra[-c]
        end
        c = ks[j]
        adj[c > 0 ? ids[c] : extra[-c]] = v
    end
    return adj
end

function _diamond_record(T::DiamondFluxTable)
    rec = Pair{String,Any}[]
    # the vertex keys in the order of T.vertices (any numbering, DIAMOND_VERTEX_ORDER):
    # the key of each record, matched by identity (each key has its own record)
    nv = length(T.vertex_table)
    nv == length(T.vertices) || error("diamond table: $(nv) vertex keys, $(length(T.vertices)) records")
    vnum = IdDict{Any,Int}(r => v for (v, r) in enumerate(T.vertices))
    keys_v = Vector{Tuple{Float64,Float64}}(undef, nv); found = falses(nv)
    for (k, r) in T.vertex_table
        v = get(vnum, r, 0)
        (v == 0 || found[v]) && error("diamond table: the vertex records do not match the vertex keys")
        keys_v[v] = k; found[v] = true
    end
    pos = Dict(k => v for (v, k) in enumerate(keys_v))
    push!(rec, "diamond_table/vkey_lon" => first.(keys_v))
    push!(rec, "diamond_table/vkey_lat" => last.(keys_v))
    push!(rec, "diamond_table/vcond" => [r.cond_number for r in T.vertices])
    push!(rec, "diamond_table/vfallback" =>
          [UInt8(findfirst(==(r.fallback), _FALLBACK_CODES) - 1) for r in T.vertices])
    for (name, ks) in (("va", T.va_key), ("vb", T.vb_key))
        idx = zeros(Int, length(ks)); miss = Int[]; mlon = Float64[]; mlat = Float64[]
        for e in eachindex(ks)
            k = get(pos, ks[e], 0)
            if k > 0
                idx[e] = k
            else
                push!(miss, e); push!(mlon, ks[e][1]); push!(mlat, ks[e][2])
            end
        end
        append!(rec, Pair{String,Any}["diamond_table/$(name)_key" => idx, "diamond_table/$(name)_key_missing" => miss,
                      "diamond_table/$(name)_key_missing_lon" => mlon,
                      "diamond_table/$(name)_key_missing_lat" => mlat])
    end
    for f in fieldnames(DiamondFluxTable)
        f in (:vertex_table, :va_key, :vb_key, :vertices) && continue
        push!(rec, "diamond_table/$f" => getfield(T, f))
    end
    return rec
end

function _diamond_from_record(r::AbstractDict)
    lon = r["vkey_lon"]; lat = r["vkey_lat"]
    vertices, vertex_table = _diamond_vertices(lon, lat, r["vptr"], r["vcell"], r["vw"], r["vcond"],
                                               r["vfallback"])
    vals = Dict{Symbol,Any}(:vertex_table => vertex_table, :vertices => vertices,
                            :va_key => _diamond_keys(r["va_key"], lon, lat, r["va_key_missing"],
                                                     r["va_key_missing_lon"], r["va_key_missing_lat"]),
                            :vb_key => _diamond_keys(r["vb_key"], lon, lat, r["vb_key_missing"],
                                                     r["vb_key_missing_lon"], r["vb_key_missing_lat"]))
    for f in fieldnames(DiamondFluxTable)
        haskey(vals, f) || (vals[f] = r[String(f)])
    end
    return DiamondFluxTable((vals[f] for f in fieldnames(DiamondFluxTable))...)
end

function _diamond_vertices(lon::Vector{Float64}, lat::Vector{Float64}, vptr::Vector{Int}, vcell::Vector{Int},
                           vw::Vector{Float64}, vcond::Vector{Float64}, vfb::Vector{UInt8})
    nv = length(lon)
    vertices = Vector{VertexRecord}(undef, nv)
    vertex_table = Dict{Tuple{Float64,Float64},VertexRecord}()
    sizehint!(vertex_table, nv)
    @inbounds for v in 1:nv
        rg = vptr[v]:vptr[v+1]-1
        rec = VertexRecord(vcell[rg], vw[rg], vcond[v], _FALLBACK_CODES[vfb[v] + 1])
        vertices[v] = rec
        vertex_table[(lon[v], lat[v])] = rec
    end
    return vertices, vertex_table
end

function _diamond_keys(idx::Vector{Int}, lon::Vector{Float64}, lat::Vector{Float64}, miss::Vector{Int},
                       mlon::Vector{Float64}, mlat::Vector{Float64})
    ks = Vector{Tuple{Float64,Float64}}(undef, length(idx))
    @inbounds for e in eachindex(idx)
        i = idx[e]
        ks[e] = i > 0 ? (lon[i], lat[i]) : (0.0, 0.0)
    end
    for (e, a, b) in zip(miss, mlon, mlat)
        ks[e] = (a, b)
    end
    return ks
end

"""
    _prepared_from_record(r) → PreparedMesh

The `PreparedMesh` of a record read from a prepared file
(`PREP.read_variant`): the inverse of `_prepared_record`, bit for bit
(test/test_prepare_mesh.jl T1).
"""
function _prepared_from_record(r::AbstractDict)
    vals = Dict{Symbol,Any}()
    for f in fieldnames(PreparedMesh)
        T = fieldtype(PreparedMesh, f)
        vals[f] = if f === :adjacency
            _adjacency_from_record(r["adjacency"], r["cell_ids"])
        elseif f === :diamond_table
            r["has_diamond"] ? _diamond_from_record(r["diamond_table"]) : nothing
        else
            convert(T, r[String(f)])
        end
    end
    return PreparedMesh((vals[f] for f in fieldnames(PreparedMesh))...)
end

# ── the mesh itself (/mesh, stage E) ─────────────────────────────────────
"""
    _mesh_record(mc::MeshColumns) → Vector{Pair{String,Any}}

A mesh file's columns (`A5Grid.load_mesh_columns`) as named values for the
prepared file's `/mesh`: `cell_id`, `resolution`, `center`, `ring_start`,
`coords`, the scalar columns (`scalar_cols`; `static/k` the k-th) and the
array columns (`array_cols`, `array_lens`; `array/k`), the neighbour lists
(`has_neighbours`, `nb_count`, `nb_index`, `nb_extras`), the ID scheme
(`has_id_scheme`, `id_scheme`) and the metadata as JSON (`meta_json`, bytes).
"""
function _mesh_record(mc::A5Grid.MeshColumns)
    rec = Pair{String,Any}["cell_id" => mc.cell_id, "resolution" => mc.resolution, "center" => mc.center,
                           "ring_start" => mc.ring_start, "coords" => mc.coords,
                           "scalar_cols" => mc.scalar_cols, "array_cols" => mc.array_cols,
                           "array_lens" => mc.array_lens,
                           "has_id_scheme" => mc.id_scheme !== nothing,
                           "id_scheme" => something(mc.id_scheme, ""),
                           "meta_json" => Vector{UInt8}(codeunits(JSON3.write(mc.meta)))]
    for (k, col) in enumerate(mc.scalar_cols)
        push!(rec, "static/$k" => mc.static_vars[col])
    end
    for (k, col) in enumerate(mc.array_cols)
        mc.array_lens[k] > 0 && push!(rec, "array/$k" => mc.array_vars[col])
    end
    push!(rec, "has_neighbours" => mc.has_neighbours)
    if mc.has_neighbours
        append!(rec, Pair{String,Any}["nb_count" => mc.nb_count, "nb_index" => mc.nb_index,
                                      "nb_extras" => mc.nb_extras])
    end
    return rec
end

"""
    _mesh_columns_from_record(r) → MeshColumns

The inverse of `_mesh_record`, as `A5Grid.load_mesh_columns` builds it (the
neighbour lists' entries empty when `r` was read without them:
`PREP.read_mesh`; their lengths `nb_count` are always there).
"""
function _mesh_columns_from_record(r::AbstractDict)
    scalar_cols = r["scalar_cols"]::Vector{String}
    array_cols  = r["array_cols"]::Vector{String}
    array_lens  = r["array_lens"]::Vector{Int}
    st = get(r, "static", Dict{String,Any}()); ar = get(r, "array", Dict{String,Any}())
    static_vars = Dict{String,Vector{Float64}}(
        col => st[string(k)]::Vector{Float64} for (k, col) in enumerate(scalar_cols))
    array_vars = Dict{String,Matrix{Float64}}(
        col => ar[string(k)]::Matrix{Float64} for (k, col) in enumerate(array_cols) if array_lens[k] > 0)
    n = length(r["cell_id"])
    has_nb = r["has_neighbours"]::Bool
    nb_count = has_nb ? r["nb_count"]::Vector{Int} : Int[]
    nb_start = zeros(Int, has_nb ? n + 1 : 0)
    for i in 1:(has_nb ? n : 0)
        nb_start[i+1] = nb_start[i] + max(nb_count[i], 0)
    end
    has_nb &= haskey(r, "nb_index")
    return A5Grid.MeshColumns(r["cell_id"], r["resolution"], r["center"], r["ring_start"], r["coords"],
                              scalar_cols, static_vars, array_cols, array_lens, array_vars,
                              r["has_neighbours"]::Bool, nb_count, nb_start,
                              has_nb ? r["nb_index"]::Vector{Int} : Int[],
                              has_nb ? r["nb_extras"]::Vector{String} : String[],
                              r["has_id_scheme"]::Bool ? String(r["id_scheme"]) : nothing,
                              JSON3.read(String(copy(r["meta_json"])), Dict))
end

# the /mesh record of the GeoParquet file at `mesh_path` (its columns, read now)
_mesh_record_of_file(mesh_path::AbstractString) =
    _mesh_record(A5Grid.load_mesh_columns(String(mesh_path)))

"""
    prepared_mesh_data(mesh_path; prep_file = nothing, variant) → (md, info)

The mesh of `mesh_path` (a GeoParquet file) read from its prepared file
(default `X.prep.h5` beside it) as a `MeshData` — no GeoParquet load, no
`A5Mesh` — if the file's key matches (`PREP.check`: the mesh file's
SHA-256, the builder digest, Julia, the layout) and it holds `variant` (the
cell order the run will use); otherwise `md = nothing`. `info`: `reason`
(why not), `sha256` (the mesh file's checksum, computed here; the caller
passes it on to `prepared_mesh_for_run`), `path`, `seconds`.
"""
function prepared_mesh_data(mesh_path::AbstractString; prep_file::Union{AbstractString,Nothing} = nothing,
                            variant::AbstractString)
    t0 = time()
    path = abspath(something(prep_file, PREP.prep_path(mesh_path)))
    sha = PREP.mesh_sha256(mesh_path)
    key = PREP.PrepKey(sha, filesize(mesh_path), abspath(mesh_path), prep_builder_digest())
    ok, reason = PREP.check(path, key, variant)
    ok || return nothing, (reason = reason, sha256 = sha, path = path, seconds = time() - t0)
    mc = try
        _mesh_columns_from_record(PREP.read_mesh(path))
    catch e
        return nothing, (reason = "unreadable ($(first(split(sprint(showerror, e), '\n'))))", sha256 = sha,
                         path = path, seconds = time() - t0)
    end
    md = MeshData(mc; source = String(mesh_path))      # (the ID-scheme check, the CRS operations)
    @info "Mesh read from its prepared file in $(round(time() - t0; digits = 2)) s: $path"
    return md, (reason = "valid", sha256 = sha, path = path, seconds = time() - t0)
end

# ── the code key ──────────────────────────────────────────────────────────
const _PREP_DIGEST = Ref{Union{Nothing,Tuple{String,Vector{String}}}}(nothing)

"""
    prep_builder_digest(; covered = false) → String (or (digest, covered))

The builder digest of this code (`PREP.builder_digest` from `prepare_mesh`
and the record functions), computed once per session.
"""
function prep_builder_digest(; covered::Bool = false)
    if _PREP_DIGEST[] === nothing
        _PREP_DIGEST[] = PREP.builder_digest((prepare_mesh, _prepared_record, _prepared_from_record,
                                              _mesh_record_of_file, _mesh_columns_from_record, MeshData);
                                             root_dir = _REPO_DIR)
    end
    d, c = _PREP_DIGEST[]
    return covered ? (d, c) : d
end

# ── the run's use of the file ─────────────────────────────────────────────
"""
    prep_variant(cell_perm) → "spatial" | "file"

The cell order a prepared mesh is for: "file" for the file's order (no
permutation), else "spatial".
"""
prep_variant(perm::AbstractVector{<:Integer}) = isempty(perm) ? "file" : "spatial"

"""
    prepared_mesh_for_run(mesh, mesh_path; perm, mode = :auto, prep_file = nothing,
                          diamond = true, swe = true) → (pm::PreparedMesh, record::Dict)

The `PreparedMesh` of `mesh` (in the run's cell order; `perm` its
permutation of the file's cells, empty for the file's order) through its
prepared file:

- `mode = :auto`: read `prep_file` (default `X.prep.h5` beside `mesh_path`)
  if its key matches (mesh bytes, builder digest, Julia, layout, the cell
  order) and its cells are those of `mesh`; otherwise prepare the mesh and
  write the file.
- `mode = :rebuild`: prepare and write, whatever the file holds.

`mesh_path` is the GeoParquet file that holds exactly `mesh` (before the
permutation); `nothing` — a mesh that has no such file — prepares in memory
only, as does a file that cannot be written (with a warning). In memory only
the diamond table and the SWE geometry are prepared when `diamond` / `swe`
ask for them; a file always holds them (one file serves every run).

`record` describes what happened, for the run record (`run/prep`):
`status` ("hit" | "built" | "memory"), `path`, `mesh_sha256`,
`builder_digest`, `layout`, `variant`, `reason`, `seconds`.

`mesh` may be a `MeshData` (read from the prepared file:
`prepared_mesh_data`); preparing it then needs the `A5Mesh` that
`load_a5()` returns (the same mesh, in the same cell order). `sha256`: the
mesh file's checksum if the caller has it.
"""
function prepared_mesh_for_run(mesh::AnyMesh, mesh_path::Union{AbstractString,Nothing};
                               perm::Vector{Int} = Int[], mode::Symbol = :auto,
                               prep_file::Union{AbstractString,Nothing} = nothing,
                               diamond::Bool = true, swe::Bool = true, load_a5 = nothing,
                               sha256::Union{AbstractString,Nothing} = nothing)
    mode in (:auto, :rebuild) || throw(ArgumentError("prep mode must be :auto or :rebuild (got :$mode)"))
    t0 = time()
    variant = prep_variant(perm)
    rec = Dict{String,Any}("variant" => variant, "layout" => PREP.PREP_LAYOUT, "path" => "",
                           "mesh_sha256" => "", "builder_digest" => "")
    # prepare_mesh needs an A5Mesh; the cell areas go to `mesh` as prepare_mesh
    # puts them into the mesh it prepares (SGS builds, re-saves, the output)
    function prepared(; diamond, swe)
        m = mesh isa A5Mesh ? mesh :
            load_a5 === nothing ? error("prepared_mesh_for_run: a MeshData needs load_a5 to be prepared") :
            load_a5()::A5Mesh
        pm = prepare_mesh(m; perm, diamond, swe)
        haskey(mesh.static_vars, "sgs_cell_area") || (mesh.static_vars["sgs_cell_area"] = copy(pm.cell_area))
        return pm
    end
    # (the preparing paths are called dynamically, `invokelatest`: a warm run
    # then compiles none of prepare_mesh, the GeoParquet reader or the A5Mesh
    # loader — seconds of compilation for code it does not run)
    function in_memory(reason)
        @info "Prepared mesh: in memory only ($reason)"
        pm = Base.invokelatest(prepared; diamond, swe)::PreparedMesh
        merge!(rec, Dict("status" => "memory", "reason" => reason, "seconds" => time() - t0))
        return pm, rec
    end
    if mesh_path === nothing || !isfile(mesh_path)
        prep_file === nothing || @warn "--prep-file ignored: the mesh has no GeoParquet file to key it on"
        return in_memory("the mesh has no GeoParquet file")
    end
    path = abspath(something(prep_file, PREP.prep_path(mesh_path)))
    t_sha = time()
    sha = something(sha256, PREP.mesh_sha256(mesh_path))
    key = PREP.PrepKey(sha, filesize(mesh_path), abspath(mesh_path), prep_builder_digest())
    merge!(rec, Dict("path" => path, "mesh_path" => abspath(mesh_path), "mesh_sha256" => sha,
                     "builder_digest" => key.builder_digest, "sha_seconds" => time() - t_sha))
    reason = "--prep-rebuild"
    writable = true
    if mode === :auto
        ok, reason = PREP.check(path, key, variant)
        if ok
            pm = try
                _prepared_from_record(PREP.read_variant(path, variant))
            catch e
                reason = "unreadable ($(first(split(sprint(showerror, e), '\n'))))"
                nothing
            end
            if pm !== nothing
                bad = _prepared_mismatch(pm, mesh, perm)
                if bad === nothing
                    # as prepare_mesh: the mesh gets its cell areas (SGS builds, re-saves)
                    haskey(mesh.static_vars, "sgs_cell_area") ||
                        (mesh.static_vars["sgs_cell_area"] = copy(pm.cell_area))
                    merge!(rec, Dict("status" => "hit", "reason" => "valid", "seconds" => time() - t0))
                    @info "Prepared mesh: read $path ($variant cell order) in $(round(time() - t0; digits = 2)) s"
                    return pm, rec
                end
                reason = "its cells differ from the mesh in memory ($bad)"
                writable = false     # the mesh in memory is not its file's: do not overwrite
            end
        end
    end
    writable || return in_memory(reason)
    @info "Prepared mesh: building ($reason) → $path"
    pm = Base.invokelatest(prepared; diamond = true, swe = true)::PreparedMesh
    t_build = time() - t0
    try
        t_w = time()
        # /mesh: kept from the file there if it is this mesh's, else the mesh file's columns
        mrec = PREP.check(path, key, nothing)[1] ? nothing : Base.invokelatest(_mesh_record_of_file, mesh_path)
        PREP.write_variant(path, key, variant, _prepared_record(pm); mesh = mrec,
                           attrs = Dict("build_seconds" => t_build), flooda5_version = FLOODA5_VERSION)
        @info "Prepared mesh written in $(round(time() - t_w; digits = 2)) s: $path " *
              "($(round(filesize(path) / 2^20; digits = 1)) MiB)"
        merge!(rec, Dict("status" => "built", "reason" => reason, "seconds" => time() - t0))
    catch e
        @warn "Prepared mesh: cannot write $path — going on without it" exception = (e, catch_backtrace())
        merge!(rec, Dict("status" => "memory", "reason" => "cannot write the file ($(first(split(sprint(showerror, e), '\n'))))",
                         "seconds" => time() - t0))
    end
    return pm, rec
end

"""
    _prep_run_attrs(record) → Dict

The prepared mesh's part of the run record (`/run` attributes `prep_status`
— "hit" | "built" | "memory" | "off" —, `prep_path`, `prep_mesh_sha256`,
`prep_builder_digest`, `prep_layout`, `prep_variant`, `prep_reason`,
`prep_seconds`; docs/DATA_FORMATS.md §2).
"""
function _prep_run_attrs(rec::AbstractDict)
    d = Dict{String,Any}("prep_status" => String(rec["status"]), "prep_layout" => PREP.PREP_LAYOUT)
    for k in ("path", "mesh_sha256", "builder_digest", "variant", "reason")
        d["prep_" * k] = String(get(rec, k, ""))
    end
    d["prep_seconds"] = Float64(get(rec, "seconds", 0.0))
    return d
end

# `nothing` if `pm`'s cells are `mesh`'s (count, permutation, centres, bed),
# else what differs — a check that the file is this mesh's, beyond its key
function _prepared_mismatch(pm::PreparedMesh, mesh::AnyMesh, perm::Vector{Int})
    n = length(mesh.cells)
    pm.n_cells == n || return "$(pm.n_cells) cells, the mesh has $n"
    pm.perm == perm || return "cell order"
    all(i -> isequal(pm.cell_lons[i], mesh.cells[i].center_lon) &&
             isequal(pm.cell_lats[i], mesh.cells[i].center_lat), 1:n) || return "cell centres"
    z = get(mesh.static_vars, "elevation", nothing)
    (z === nothing ? all(iszero, pm.elevation) : isequal(pm.elevation, z)) || return "elevations"
    return nothing
end
