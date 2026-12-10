# test/vis_encode_ref.jl — the viewer's mesh encoder as it was before 0.10.2
# (per-cell vectors written into an IOBuffer), kept for the tests:
# VisualisationServer.encode_mesh (CSR arrays into one preallocated buffer)
# must give the same bytes and centres (test_vis_server.jl, test_vis_local.jl).

function _ref_ring(b::AbstractVector{<:AbstractVector})
    return _ref_open(Float64[p[1] for p in b], Float64[p[2] for p in b])
end
_ref_ring(m::AbstractMatrix) = size(m, 1) == 2 ? _ref_open(Float64.(m[1, :]), Float64.(m[2, :])) :
                                                 _ref_open(Float64.(m[:, 1]), Float64.(m[:, 2]))
function _ref_open(lon::Vector{Float64}, lat::Vector{Float64})
    n = length(lon)
    (n > 1 && lon[1] == lon[n] && lat[1] == lat[n]) && (n -= 1)
    return lon[1:n], lat[1:n]
end
function ref_encode_mesh(rings, elevation, base)
    rs = [_ref_ring(r) for r in rings]
    nv = sum(r -> length(r[1]), rs)
    olon = (minimum(r -> minimum(r[1]), rs) + maximum(r -> maximum(r[1]), rs)) / 2
    olat = (minimum(r -> minimum(r[2]), rs) + maximum(r -> maximum(r[2]), rs)) / 2
    io = IOBuffer()
    write(io, b"FA5M", htol(UInt32(1)), htol(UInt32(length(rs))), htol(UInt32(nv)), htol(Float64(olon)), htol(Float64(olat)))
    off = UInt32(0); write(io, htol(off))
    for r in rs; off += UInt32(length(r[1])); write(io, htol(off)); end
    for r in rs, x in r[1]; write(io, htol(Float32(x - olon))); end
    for r in rs, y in r[2]; write(io, htol(Float32(y - olat))); end
    for v in Float32.(elevation); write(io, htol(v)); end
    for v in Float32.(base); write(io, htol(v)); end
    return take!(io), [sum(r[1]) / length(r[1]) for r in rs], [sum(r[2]) / length(r[2]) for r in rs]
end

