# test/test_vertex_match.jl
# -------------------------
# Vertex matching between neighbouring cells (0.16.0, Paper 1 F2).
#
# A5 and DGGS polygons are computed per cell, so two cells' copies of a vertex
# can differ by round-off. Vertices were matched by their coordinates rounded
# to 9 decimals; copies that straddle a rounding half-point got different keys.
# The edge was then found with one vertex, and when that vertex was first in
# the polygon its closing repeat matched again: a face of zero width, a wall
# between neighbours; and the diamond stencil split the vertex into two
# fallback records. Now a repeat is not a second vertex, and copies within
# A5Grid._VERTEX_TOL (1e-12°) in neighbouring bins match.
#
#   V1  _shared_edge: copies straddling a half-point match (both methods agree),
#       also with the key-matched vertex first (the closing-repeat case);
#       vertices 2e-9° apart do not; one shared vertex is no edge
#   V2  a Cartesian mesh with one copy of an interior vertex across a half-point:
#       the same face widths, lengths and normals, and the same diamond table
#       (vertex count, fallbacks, valid faces), as the mesh without it
#
#   FLOODA5_NO_VIS=1 julia --project=. test/test_vertex_match.jl

ENV["FLOODA5_NO_VIS"] = "1"
ENV["FLOODMODEL_INCLUDE_ONLY"] = "1"
include(joinpath(@__DIR__, "..", "FloodModel.jl"))
ENV["FLOODMODEL_INCLUDE_ONLY"] = ""

using Test, Logging

_quiet(f) = with_logger(f, SimpleLogger(stderr, Logging.Error))

# the half-point between two rounding bins nearest x, and copies either side of it
_half(x) = (floor(x * 1e9) + 0.5) / 1e9
const _EPS = 1e-13

_both(a, b) = (A5Grid._shared_edge(a, b),
               A5Grid._shared_edge(a, A5Grid._rounded_boundary(a), b, A5Grid._rounded_boundary(b)))

@testset "V1 — _shared_edge with copies across a rounding half-point" begin
    h = _half(0.0016251985)
    lo, hi = h - _EPS, h + _EPS
    @test round(lo, digits = 9) != round(hi, digits = 9)     # the old keys differ
    # both copies of the edge straddle
    a = [[0.0, 0.0], [lo, 0.0], [lo, 1e-4], [0.0, 1e-4], [0.0, 0.0]]
    b = [[hi, 0.0], [2e-3, 0.0], [2e-3, 1e-4], [hi, 1e-4], [hi, 0.0]]
    e2, e4 = _both(a, b)
    @test e2 == e4 == (lo, 0.0, lo, 1e-4)                     # cell a's own copies
    # one vertex matched by key and first in a: its closing repeat is not the second
    q = [0.001, 1e-4]
    a = [q, [0.0, 1e-4], [0.0, 0.0], [lo, 0.0], q]
    b = [[hi, 0.0], [2e-3, 0.0], [2e-3, 1e-4], q, [hi, 0.0]]
    e2, e4 = _both(a, b)
    @test e2 == e4 == (q[1], q[2], lo, 0.0)
    # 2e-9° apart (≈ 0.2 mm) is two vertices, not one
    a = [[0.0, 0.0], [lo, 0.0], [lo, 1e-4], [0.0, 1e-4], [0.0, 0.0]]
    c = [[lo + 2e-9, 0.0], [2e-3, 0.0], [2e-3, 1e-4], [lo + 2e-9, 1e-4], [lo + 2e-9, 0.0]]
    @test _both(a, c) == (nothing, nothing)
    # a single shared vertex (first in both polygons) is not an edge
    p = [lo, 0.0]
    a = [p, [0.0, 1e-4], [0.0, 0.0], p]
    d = [p, [2e-3, 0.0], [2e-3, -1e-4], p]
    @test _both(a, d) == (nothing, nothing)
end

# A 4 × 4 Cartesian mesh of 10 m cells shifted so that the interior vertex
# shared by cells i1..i4 lies on a rounding half-point of longitude; `perturb`
# moves cell `which`'s copy to h - ε and the others' to h + ε.
function _mesh_on_half(; perturb::Bool, which::Int = 1)
    m = _quiet(() -> generate_cartesian_mesh_bounds(0.001, 0.001, 0.00135, 0.00135, 10.0))
    m.static_vars["elevation"] = zeros(length(m.cells))
    # an interior vertex: the most common corner
    cnt = Dict{NTuple{2,Float64},Vector{Int}}()
    for (i, c) in enumerate(m.cells), p in c.boundary[1:end-1]
        push!(get!(cnt, (p[1], p[2]), Int[]), i)
    end
    v, owners = first(sort!([(k, o) for (k, o) in cnt if length(o) == 4]; by = first))
    h = _half(v[1])
    shift = h - v[1]
    cells = map(enumerate(m.cells)) do (i, c)
        bnd = map(c.boundary) do p
            lon = p[1] + shift
            if p[1] == v[1] && p[2] == v[2]
                lon = !perturb ? h : (i == owners[which] ? h - _EPS : h + _EPS)
            end
            [lon, p[2]]
        end
        A5Cell(c.id, c.resolution, c.center_lon + shift, c.center_lat, bnd, c.elevation)
    end
    m.cells = cells
    return m, owners
end

@testset "V2 — a mesh with one vertex copy across a half-point" begin
    m0, owners = _mesh_on_half(perturb = false)
    m1, _      = _mesh_on_half(perturb = true)
    # the old rounding splits the vertex in m1
    k = Set(round(p[1], digits = 9) for i in owners for p in m1.cells[i].boundary
            if abs(p[1] - _half(p[1])) < 1e-12)
    @test length(k) == 2
    opts = scheme_options(:recommended, :standard)
    s0 = _quiet(() -> initialise_flow_model(m0, StandardFlow(); opts...))
    s1 = _quiet(() -> initialise_flow_model(m1, StandardFlow(); opts...))
    E0, E1 = s0.edges, s1.edges
    @test E1.n_edges == E0.n_edges
    @test count(==(0.0), E1.width) == 0
    @test maximum(abs.(E1.width .- E0.width)) < 1e-6
    @test maximum(abs.(E1.L .- E0.L)) < 1e-6
    @test maximum(abs.(E1.nf_x .- E0.nf_x)) < 1e-7 && maximum(abs.(E1.nf_y .- E0.nf_y)) < 1e-7   # the copy moved 1e-13° on a 9e-5° side
    T0, T1 = s0.diamond_table, s1.diamond_table
    @test length(T1.vertices) == length(T0.vertices)
    @test count(r -> r.fallback !== :none, T1.vertices) == count(r -> r.fallback !== :none, T0.vertices)
    @test T1.valid == T0.valid
    @test maximum(abs.(T1.c_va .- T0.c_va)) < 1e-6 && maximum(abs.(T1.c_vb .- T0.c_vb)) < 1e-6
    # the four cells share one vertex record
    @test any(r -> sort(r.cell_indices) == sort(owners), T1.vertices)
    @test length(s1.ghost_edges) == length(s0.ghost_edges)
end
