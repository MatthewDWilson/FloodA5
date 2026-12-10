# test/state_digest.jl
# --------------------
# Bitwise digests of an initialised model state (0.10.0, start-up work).
#
# `state_digests(x)` walks a value recursively — a FlowState and everything in
# it (EdgeList, GhostEdge, DiamondFluxTable, SWEWork, SGSTable, …) — and
# returns an ordered list of `path => SHA-256` pairs, one per leaf: a field
# that is not a struct, or one field across all elements of a vector of
# structs (`ghost_edges[].width`). Floating-point values are hashed by their
# bits, so equal digests mean `===` element by element (NaN payloads and
# signed zeros included); Dicts are hashed in iteration order, so equal
# digests also mean the same iteration order (`state_digests_unordered`: in
# sorted key order).
#
# Used by test/startup_snapshot.jl (a state built by one version of the code
# against another) and test/test_startup_equivalence.jl. Pure Julia: needs
# only SHA.

using SHA

_feed!(ctx, ::Nothing) = SHA.update!(ctx, UInt8[0x4e])
_feed!(ctx, x::Symbol) = _feed!(ctx, String(x))
_feed!(ctx, x::AbstractString) = (_feed!(ctx, ncodeunits(x)); SHA.update!(ctx, Vector{UInt8}(codeunits(String(x)))))
_feed!(ctx, x::Enum) = _feed!(ctx, Int(x))
_feed!(ctx, x::Function) = _feed!(ctx, string(nameof(x)))
_feed!(ctx, x::Union{Tuple,NamedTuple}) = foreach(v -> _feed!(ctx, v), x)
# (`state_digests_unordered`: Dicts in sorted key order — the same contents
# whatever their iteration order)
const _SORTED_DICTS = Ref(false)
function _feed!(ctx, x::AbstractDict)
    _feed!(ctx, length(x))
    for k in (_SORTED_DICTS[] ? sort!(collect(keys(x))) : keys(x))
        _feed!(ctx, k); _feed!(ctx, x[k])
    end
end
_feed!(ctx, x::BitArray) = (_feed!(ctx, size(x)); _feed!(ctx, collect(x)))
function _feed!(ctx, x::AbstractArray)
    _feed!(ctx, size(x))
    T = eltype(x)
    if isprimitivetype(T) && isconcretetype(T) && x isa Array
        SHA.update!(ctx, copy(reinterpret(UInt8, vec(x))))
    else
        for v in x
            _feed!(ctx, v)
        end
    end
end
function _feed!(ctx, x)
    T = typeof(x)
    if isprimitivetype(T)
        SHA.update!(ctx, copy(reinterpret(UInt8, [x])))
    else
        for f in fieldnames(T)
            _feed!(ctx, f)
            isdefined(x, f) ? _feed!(ctx, getfield(x, f)) : _feed!(ctx, :__undef__)
        end
    end
end

_digest(x) = (ctx = SHA.SHA256_CTX(); _feed!(ctx, x); bytes2hex(SHA.digest!(ctx)))

# a struct to descend into (not a leaf): not a primitive, string, symbol,
# array, dict, tuple or function
_is_node(x) = !(x isa Union{Nothing,Symbol,AbstractString,AbstractArray,AbstractDict,
                            Tuple,NamedTuple,Function,Enum,Number}) &&
              !isprimitivetype(typeof(x)) && fieldcount(typeof(x)) > 0

"""
    state_digests(x; path = "state") -> Vector{Pair{String,String}}

Ordered `path => digest` leaves of `x` (see the file header).
"""
function state_digests(x; path::String = "state")
    out = Pair{String,String}[]
    _walk!(out, x, path)
    return out
end

function _walk!(out, x, path)
    if _is_node(x)
        for f in fieldnames(typeof(x))
            p = "$path.$f"
            isdefined(x, f) ? _walk!(out, getfield(x, f), p) : push!(out, p => "undef")
        end
    elseif x isa AbstractVector && !isempty(x) && all(_is_node, x) &&
           isconcretetype(eltype(x))
        push!(out, "$path.length" => _digest(length(x)))
        for f in fieldnames(eltype(x))
            ctx = SHA.SHA256_CTX()
            for v in x
                isdefined(v, f) ? _feed!(ctx, getfield(v, f)) : _feed!(ctx, :__undef__)
            end
            push!(out, "$path[].$f" => bytes2hex(SHA.digest!(ctx)))
        end
    else
        push!(out, path => _digest(x))
    end
    return out
end

"""
    state_digests_unordered(x; path = "state")

`state_digests` with every Dict hashed in sorted key order: equal digests
mean equal contents bit for bit, whatever order the Dicts iterate in (a
prepared file rebuilds its Dicts — the adjacency, the diamond vertex table —
with the same entries, not always in the same order; no step reads that
order).
"""
function state_digests_unordered(x; path::String = "state")
    _SORTED_DICTS[] = true
    try
        return state_digests(x; path)
    finally
        _SORTED_DICTS[] = false
    end
end

"Paths whose digests differ between two `state_digests` lists (and paths in only one)."
function digest_diff(a, b)
    da = Dict(a); db = Dict(b)
    bad = String[]
    for (k, v) in a
        get(db, k, nothing) == v || push!(bad, k)
    end
    for (k, _) in b
        haskey(da, k) || push!(bad, k)
    end
    return bad
end
