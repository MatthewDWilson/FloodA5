# mesh/DiamondFlux.jl
# ------------------
# Phase C, Level 0-2: production implementation of the diamond
# face-normal derivative (B3) and its vertex-reconstruction input (B2).
#
# See:
#   FloodA5_PhaseB_B1_FaceFluxEquation.md   -- proves dWSE_n = -L*(g_n) is
#                                              exact for ANY gradient source,
#                                              so this file needs no new flux
#                                              kernel: it plugs directly into
#                                              the existing
#                                              _bates_flux_limited_corrected.
#   FloodA5_PhaseB_B2_VertexReconstruction.md -- vertex reconstruction proof.
#   FloodA5_PhaseB_B3_DiamondGradient.md      -- diamond gradient proof.
#
# Selected via --face-flux-method diamond (default: legacy). When legacy,
# this file's functions are loaded but never called -- zero behavioural
# change to existing runs.
#
# Deliberately NOT touching EdgeList: all diamond geometry lives in the new
# DiamondFluxTable struct below, keyed 1:n_edges identically to EdgeList,
# rather than adding more fields to an already-large, widely-constructed
# struct. FlowState gains two new fields (face_flux_method, diamond_table)
# to hold this; see FloodModel.jl's FlowState struct and
# initialise_flow_model for the wiring.

using LinearAlgebra

const VERTEX_COND_DEGENERATE_THRESHOLD  = 1.0e11   # B2 §3.4 real-mesh finding
const DIAMOND_DEGENERATE_AREA_THRESHOLD = 1.0      # m^2; matches B3 audit-script guard
# Relative degeneracy guard (0.10.0, F1): a diamond is degenerate when its area is
# below this fraction of |x_j − x_i|·|x_vb − x_va| (twice the area of a square
# diamond), so the guard scales with the mesh. The effective threshold is the
# smaller of the two, so diamonds of ≥ 1 m² are judged as before.
const DIAMOND_DEGENERATE_REL = 1.0e-6

"""
    _with_blas_threads(f, n)

`f()` with BLAS on `n` threads, the previous count restored afterwards
(0.10.0). The start-up builders `build_diamond_flux_table` and
`_build_wlsq_weights!` make one tiny dense solve per vertex or cell; through
multi-threaded OpenBLAS each call paid for the thread hand-off, which made
them several to 40 times slower than on one thread, with the same results (a
2×2 or 3×3 LAPACK solve is not split across threads). Nothing else in the
model uses BLAS.
"""
function _with_blas_threads(f, n::Int)
    n0 = LinearAlgebra.BLAS.get_num_threads()
    n0 == n && return f()
    LinearAlgebra.BLAS.set_num_threads(n)
    try
        return f()
    finally
        LinearAlgebra.BLAS.set_num_threads(n0)
    end
end

"""
    VertexRecord

One mesh vertex's B2 reconstruction data: η_v = dot(weights, η[cell_indices]).

  fallback ∈ (:none, :distance_avg, :single, :degenerate)
    :none          k>=3, well-conditioned WLS solve (the normal case)
    :distance_avg  k==2, underdetermined for a full 2D fit -- distance-
                   weighted average instead (NOT exact for a general
                   linear field, only along the line through the two cells)
    :single        k<=1 -- trivial passthrough, exact only for constant fields
    :degenerate    k>=3 but condition number too high -- weights zeroed,
                   same safe-fallback convention as _build_wlsq_weights!
"""
struct VertexRecord
    cell_indices :: Vector{Int}
    weights      :: Vector{Float64}
    cond_number  :: Float64
    fallback     :: Symbol
end

"""
    eta_at_vertex(rec, eta_cell) -> Float64

η_v = dot(weights, η[cell_indices]). NaN for an empty record (k=0; should
not occur for a genuine mesh vertex).
"""
@inline function eta_at_vertex(rec::VertexRecord, eta_cell::Vector{Float64})::Float64
    isempty(rec.cell_indices) && return NaN
    # WP0 fix (2026-10): a :degenerate (ill-conditioned) record stores
    # zeros(k) weights, so dot() returned 0.0 m — a spurious WSE that the
    # caller could not detect. Return NaN so diamond_dWSE_n falls back to the
    # legacy construction for that edge, as its docstring already promised.
    rec.fallback === :degenerate && return NaN
    # Explicit loop (WP4): the same summation order as LinearAlgebra's generic
    # dot (s = 0; s += w_k·η_k in order), without the view — bit-identical.
    s = 0.0
    @inbounds for k in eachindex(rec.weights)
        s += rec.weights[k] * eta_cell[rec.cell_indices[k]]
    end
    return s
end

"""
    _vertex_weights(dx, w) -> (weights, cond)

WLS constant-term weight vector for a k>=3 vertex stencil.
FloodA5_PhaseB_B2_VertexReconstruction.md §2.1.
"""
function _vertex_weights(dx::Matrix{Float64}, w::Vector{Float64})::Tuple{Vector{Float64},Float64}
    k    = size(dx, 1)
    Wd   = Diagonal(w)
    Amat = hcat(ones(k), dx)      # k x 3   [1, dx, dy]
    M    = Amat' * Wd * Amat       # 3 x 3
    Rm   = Amat' * Wd              # 3 x k
    sol  = M \ Rm                  # 3 x k
    return sol[1, :], cond(M)
end

"""
    _build_vertex_record(cell_indices, dx_centred) -> VertexRecord

`dx_centred[row, :]` is the row-th contributing cell's position MINUS the
vertex position (already vertex-centred by the caller). Implements the
k>=3 / k==2 / k<=1 fallback ladder, B2 §4.
"""
function _build_vertex_record(cell_indices::Vector{Int},
                               dx_centred::Matrix{Float64})::VertexRecord
    k = length(cell_indices)

    if k <= 1
        w = k == 1 ? [1.0] : Float64[]
        return VertexRecord(cell_indices, w, NaN, :single)
    end

    # floor for a centre on the vertex: relative to the stencil (0.10.0; was 1e-6 m²)
    d2floor = DIAMOND_DEGENERATE_REL^2 * maximum(dx_centred[r,1]^2 + dx_centred[r,2]^2 for r in 1:k)
    if k == 2
        d2_1 = dx_centred[1,1]^2 + dx_centred[1,2]^2
        d2_2 = dx_centred[2,1]^2 + dx_centred[2,2]^2
        w1 = 1.0 / max(d2_1, d2floor)
        w2 = 1.0 / max(d2_2, d2floor)
        wsum = w1 + w2
        return VertexRecord(cell_indices, [w1/wsum, w2/wsum], NaN, :distance_avg)
    end

    ws = Vector{Float64}(undef, k)
    for row in 1:k
        d2 = dx_centred[row,1]^2 + dx_centred[row,2]^2
        ws[row] = 1.0 / max(d2, d2floor)
    end
    weights, cnum = _vertex_weights(dx_centred, ws)

    if !isfinite(cnum) || cnum > VERTEX_COND_DEGENERATE_THRESHOLD
        return VertexRecord(cell_indices, zeros(k), cnum, :degenerate)
    end
    return VertexRecord(cell_indices, weights, cnum, :none)
end

"""
    _diamond_normal_coeffs(x_i, x_va, x_j, x_vb, n_hat) -> (c_i, c_va, c_j, c_vb, area)

Static geometry coefficients such that, for any η at the four diamond
vertices in order (x_i, x_va, x_j, x_vb):

    (∂η/∂n)_e = c_i*η_i + c_va*η_va + c_j*η_j + c_vb*η_vb

FloodA5_PhaseB_B3_DiamondGradient.md §2-3. `n_hat` must be the SAME
oriented face normal already stored as (edges.nf_x[e], edges.nf_y[e]) --
not recomputed independently (see EdgeList's own field docs on why two
orientation conventions must never be allowed to drift apart).

Provably invariant to (x_i,x_va,x_j,x_vb) traversal winding direction
(B3 §3.3) -- no orientation enforcement needed on the raw `_shared_edge`
vertex order.
"""
function _diamond_normal_coeffs(x_i::Tuple{Float64,Float64}, x_va::Tuple{Float64,Float64},
                                 x_j::Tuple{Float64,Float64}, x_vb::Tuple{Float64,Float64},
                                 n_hat::Tuple{Float64,Float64})
    P = (x_i, x_va, x_j, x_vb)
    nx, ny = n_hat

    area2 = 0.0
    for a in 1:4
        b = a % 4 + 1
        xa, ya = P[a]; xb, yb = P[b]
        area2 += xa*yb - xb*ya
    end
    area = area2 / 2.0

    coeffs = zeros(4)
    for a in 1:4
        b = a % 4 + 1
        xa, ya = P[a]; xb, yb = P[b]
        dxe, dye = xb - xa, yb - ya
        # rot90(dxe,dye) = (dye,-dxe); dotted with n_hat and split 0.5/0.5
        # onto the two endpoints (trapezoidal boundary average)
        contrib = 0.5 * (nx*dye - ny*dxe)
        coeffs[a] += contrib
        coeffs[b] += contrib
    end
    coeffs ./= area

    return coeffs[1], coeffs[2], coeffs[3], coeffs[4], area
end

"""
    DiamondFluxTable

Precomputed, mesh-build-time diamond geometry, one record per EdgeList
edge (same 1:n_edges indexing as `edges.cell_i`/`edges.cell_j`).

`va_key`/`vb_key` are (round(lon,9), round(lat,9)) lookup keys into
`vertex_table`, matching `A5Grid._shared_edge`'s own tolerance
convention exactly (do not change the rounding digits independently of
`_shared_edge`). Copies of a vertex within `A5Grid._VERTEX_TOL` in
neighbouring rounding bins share the key of the first seen (0.16.0,
`_vertex_canon`).

`valid[e] == false` means this edge's diamond could not be built (no
shared edge found, degenerate face normal, or degenerate diamond area --
all expected to be extremely rare: the B3 real-mesh audit found 1
degenerate edge out of 74,130 on the Carlisle mesh). The caller MUST
check `valid[e]` and fall back to the legacy WLSQ+skew `dWSE_n`
construction for any edge where it is false -- there is no dedicated
kernel fallback inside this file.
"""
struct DiamondFluxTable
    vertex_table :: Dict{Tuple{Float64,Float64}, VertexRecord}
    va_key       :: Vector{Tuple{Float64,Float64}}
    vb_key       :: Vector{Tuple{Float64,Float64}}
    c_i          :: Vector{Float64}
    c_va         :: Vector{Float64}
    c_j          :: Vector{Float64}
    c_vb         :: Vector{Float64}
    valid        :: BitVector
    # WP4 (2026-10): the vertex records as a vector, and each edge's two
    # vertices as indices into it (0 where the edge has no valid record), so
    # the solver can evaluate every vertex once per step instead of two Dict
    # lookups per edge per use. Built by the 8-argument constructor below.
    vertices     :: Vector{VertexRecord}
    va_idx       :: Vector{Int}
    vb_idx       :: Vector{Int}
    # The same records flattened (CSR) for the per-step vertex pass: vertex v
    # uses vcell/vw[vptr[v]:vptr[v+1]-1]; vnan[v] marks records whose η is
    # NaN (empty, or :degenerate) — see eta_at_vertex.
    vptr         :: Vector{Int}
    vcell        :: Vector{Int}
    vw           :: Vector{Float64}
    vnan         :: Vector{Bool}
end

"""
    DIAMOND_VERTEX_ORDER[] :: Symbol

How the 8-argument `DiamondFluxTable` constructor numbers the vertices
(wps13, 2026-12): `:edges` (default) in the order the edge list first uses
them — the edges follow the cell order, so with `--cell-order spatial` the
per-step vertex pass and the face loop's `veta[va_idx[e]]` reads stay local
in memory —, or `:sorted`, by vertex key (lon, lat): before wps13, a sweep in
longitude that scatters every vertex read on meshes whose vertices do not sit
on grid columns (A5, Voronoi, Delaunay). Only the numbering changes: every
vertex value and every result is bit-identical.
"""
const DIAMOND_VERTEX_ORDER = Ref(:edges)

"""
    _diamond_vertex_keys(vertex_table, va_key, vb_key, valid; order) → keys

The vertex keys in the numbering `order` (`DIAMOND_VERTEX_ORDER`): `:edges`
— first use by the valid edges `e = 1, 2, …` (`va_key[e]`, then `vb_key[e]`),
then the vertices no valid edge uses, sorted; `:sorted` — all sorted.
"""
function _diamond_vertex_keys(vertex_table, va_key, vb_key, valid; order::Symbol = DIAMOND_VERTEX_ORDER[])
    order in (:edges, :sorted) || throw(ArgumentError("DIAMOND_VERTEX_ORDER must be :edges or :sorted (got :$order)"))
    order === :sorted && return sort!(collect(keys(vertex_table)))
    ks = Tuple{Float64,Float64}[]; sizehint!(ks, length(vertex_table))
    seen = Set{Tuple{Float64,Float64}}(); sizehint!(seen, length(vertex_table))
    for e in eachindex(valid)
        valid[e] || continue
        for k in (va_key[e], vb_key[e])
            k in seen && continue
            push!(seen, k); push!(ks, k)
        end
    end
    length(ks) < length(vertex_table) &&
        append!(ks, sort!([k for k in keys(vertex_table) if !(k in seen)]))
    return ks
end

function DiamondFluxTable(vertex_table, va_key, vb_key, c_i, c_va, c_j, c_vb, valid)
    keys_v = _diamond_vertex_keys(vertex_table, va_key, vb_key, valid)
    pos = Dict(k => v for (v, k) in enumerate(keys_v))
    vertices = [vertex_table[k] for k in keys_v]
    ne = length(valid)
    va_idx = zeros(Int, ne); vb_idx = zeros(Int, ne)
    for e in 1:ne
        valid[e] || continue
        va_idx[e] = pos[va_key[e]]; vb_idx[e] = pos[vb_key[e]]
    end
    vptr = Vector{Int}(undef, length(vertices) + 1); vptr[1] = 1
    for (v, r) in enumerate(vertices); vptr[v + 1] = vptr[v] + length(r.cell_indices); end
    # filled in place: reduce(vcat, generator) folds pairwise and is quadratic
    vcell = Vector{Int}(undef, vptr[end] - 1); vw = Vector{Float64}(undef, vptr[end] - 1)
    for (v, r) in enumerate(vertices)
        copyto!(vcell, vptr[v], r.cell_indices); copyto!(vw, vptr[v], r.weights)
    end
    vnan  = [isempty(r.cell_indices) || r.fallback === :degenerate for r in vertices]
    return DiamondFluxTable(vertex_table, va_key, vb_key, c_i, c_va, c_j, c_vb, valid,
                            vertices, va_idx, vb_idx, vptr, vcell, vw, vnan)
end

"""
    build_diamond_flux_table(cells, edges) -> DiamondFluxTable

Mesh-build-time construction, called once from `initialise_flow_model`
when `face_flux_method == :diamond`.

  cells  mesh.cells :: Vector{A5Cell}
  edges  the already-built EdgeList (reuses `edges.nf_x`/`nf_y` -- the
         production oriented face normal -- and `edges.cell_i`/`cell_j`;
         does not recompute orientation independently)

Uses a single global local-equirectangular frame for the whole mesh,
centred on the mean of all cell centres. This matches the convention
already validated to ~1e-8 m/m absolute precision on real meshes up to
Carlisle's full extent in the B2/B3 audit scripts (audit_vertex_valence.jl,
audit_diamond_gradient.jl) -- simpler than EdgeList's own per-edge moving
frame (`dx_m`/`dy_m`), and that per-edge choice was made for EdgeList's
different purpose (Q-centred / cell-momentum geometry), not because a
single global frame is inadequate for this one.
"""
build_diamond_flux_table(cells::Vector{A5Cell}, edges::EdgeList)::DiamondFluxTable =
    _with_blas_threads(() -> _build_diamond_flux_table(cells, edges), 1)   # 0.10.0

"""
    _vertex_canon(canon, vertex_pos, k, pt) → key

The vertex key for a copy `pt` of a vertex whose rounded key `k` is new: the
key of a vertex already seen in a neighbouring rounding bin (±1e-9° in each
coordinate) whose position is within `A5Grid._VERTEX_TOL` of `pt` in each
coordinate, else `k` (0.16.0, Paper 1 F2). Keys within the tolerance are at
most one bin apart; the neighbours are tried in a fixed order.
"""
function _vertex_canon(canon, vertex_pos, k::Tuple{Float64,Float64}, pt)
    tol = A5Grid._VERTEX_TOL
    for dlon in (-1, 0, 1), dlat in (-1, 0, 1)
        (dlon == 0 && dlat == 0) && continue
        nk = (round(k[1] + dlon * 1e-9, digits=9), round(k[2] + dlat * 1e-9, digits=9))
        root = get(canon, nk, nothing)
        root === nothing && continue
        p = vertex_pos[root]
        abs(p[1] - pt[1]) <= tol && abs(p[2] - pt[2]) <= tol && return root
    end
    return k
end

function _build_diamond_flux_table(cells::Vector{A5Cell}, edges::EdgeList)::DiamondFluxTable
    n = length(cells)
    lon0 = mean(c.center_lon for c in cells)
    lat0 = mean(c.center_lat for c in cells)
    cos_lat0 = cosd(lat0)
    R = A5Grid._EARTH_R
    to_xy(lon, lat) = (deg2rad(lon - lon0) * R * cos_lat0, deg2rad(lat - lat0) * R)
    _key(lon, lat) = (round(lon, digits=9), round(lat, digits=9))

    cell_xy = [to_xy(c.center_lon, c.center_lat) for c in cells]

    # ── vertex table (Layer 1, B2) ────────────────────────────────────
    vertex_cells = Dict{Tuple{Float64,Float64}, Vector{Int}}()
    # A vertex's position: its first occurrence's coordinates, not its key. The key is
    # rounded to 1e-9° (≈ 0.1 mm) to identify the vertex; until 0.10.0 the rounded key
    # was also its position, an error of ~1e-4 of a 10 cm cell (F1/Q3).
    vertex_pos = Dict{Tuple{Float64,Float64}, Tuple{Float64,Float64}}()
    # each cell's vertices rounded once: the keys here, `_shared_edge` below (0.10.0)
    rnd = [A5Grid._rounded_boundary(c.boundary) for c in cells]
    # A key's vertex: the key itself, or (0.16.0, Paper 1 F2) the key of a copy seen
    # earlier within `_VERTEX_TOL` in the next rounding bin — copies of one vertex that
    # differ by round-off and straddle a rounding half-point, as `_shared_edge` matches them.
    canon = Dict{Tuple{Float64,Float64}, Tuple{Float64,Float64}}()
    for i in 1:n
        for (a, pt) in enumerate(cells[i].boundary)
            k = rnd[i][a]                       # = _key(pt[1], pt[2])
            if haskey(canon, k)
                k = canon[k]
            else
                root = _vertex_canon(canon, vertex_pos, k, pt)
                canon[k] = root
                k = root
            end
            haskey(vertex_pos, k) || (vertex_pos[k] = (pt[1], pt[2]))
            push!(get!(Vector{Int}, vertex_cells, k), i)
        end
    end
    for (k, v) in vertex_cells
        vertex_cells[k] = unique(v)
    end

    vertex_table = Dict{Tuple{Float64,Float64}, VertexRecord}()
    for (vkey, cidx) in vertex_cells
        vx, vy = to_xy(vertex_pos[vkey]...)
        k = length(cidx)
        dx = Matrix{Float64}(undef, k, 2)
        for (row, ci) in enumerate(cidx)
            cx, cy = cell_xy[ci]
            dx[row, 1] = cx - vx
            dx[row, 2] = cy - vy
        end
        vertex_table[vkey] = _build_vertex_record(cidx, dx)
    end

    n_deg = count(r -> r.fallback == :degenerate,    values(vertex_table))
    n_k1  = count(r -> r.fallback == :single,         values(vertex_table))
    n_k2  = count(r -> r.fallback == :distance_avg,   values(vertex_table))
    @info "Diamond flux: vertex table built — $(length(vertex_table)) vertices " *
          "($n_k2 k=2 fallback, $n_k1 k<=1 fallback, $n_deg ill-conditioned)"

    # ── per-edge diamond records (Layer 2, B3) ────────────────────────
    ne = edges.n_edges
    va_keys = Vector{Tuple{Float64,Float64}}(undef, ne)
    vb_keys = Vector{Tuple{Float64,Float64}}(undef, ne)
    c_is  = zeros(Float64, ne)
    c_vas = zeros(Float64, ne)
    c_js  = zeros(Float64, ne)
    c_vbs = zeros(Float64, ne)
    valid = falses(ne)

    n_no_shared_edge    = 0
    n_degenerate_normal = 0
    n_degenerate_area   = 0

    for e in 1:ne
        ci = edges.cell_i[e]
        cj = edges.cell_j[e]

        shared = _shared_edge(cells[ci].boundary, rnd[ci], cells[cj].boundary, rnd[cj])
        if shared === nothing
            va_keys[e] = (0.0, 0.0)
            vb_keys[e] = (0.0, 0.0)
            n_no_shared_edge += 1
            continue
        end
        valon, valat, vblon, vblat = shared
        va_keys[e] = canon[_key(valon, valat)]   # the vertex of cell ci, seen above
        vb_keys[e] = canon[_key(vblon, vblat)]

        nx, ny = edges.nf_x[e], edges.nf_y[e]
        if nx == 0.0 && ny == 0.0
            n_degenerate_normal += 1
            continue   # valid[e] stays false
        end

        x_i  = cell_xy[ci]
        x_j  = cell_xy[cj]
        x_va = to_xy(valon, valat)
        x_vb = to_xy(vblon, vblat)

        c_i, c_va, c_j, c_vb, area = _diamond_normal_coeffs(x_i, x_va, x_j, x_vb, (nx, ny))
        d_ij = hypot(x_j[1] - x_i[1], x_j[2] - x_i[2])
        d_ab = hypot(x_vb[1] - x_va[1], x_vb[2] - x_va[2])
        if abs(area) < min(DIAMOND_DEGENERATE_AREA_THRESHOLD, DIAMOND_DEGENERATE_REL * d_ij * d_ab)
            n_degenerate_area += 1
            continue
        end

        c_is[e]  = c_i
        c_vas[e] = c_va
        c_js[e]  = c_j
        c_vbs[e] = c_vb
        valid[e] = true
    end

    n_valid = count(valid)
    @info "Diamond flux: $n_valid/$ne edges have a valid diamond record " *
          "($n_no_shared_edge no shared edge, $n_degenerate_normal degenerate normal, " *
          "$n_degenerate_area degenerate area — these fall back to the legacy " *
          "gradient-correction path automatically)"

    return DiamondFluxTable(vertex_table, va_keys, vb_keys, c_is, c_vas, c_js, c_vbs, valid)
end

"""
    diamond_dWSE_n(table, e, wse_ci, wse_cj, wse_all, L_e) -> Float64

Runtime evaluation of `dWSE_n` for edge `e`, for direct use as the
`dWSE_n` argument to the EXISTING `_bates_flux_corrected` /
`_bates_flux_limited_corrected` kernels — no new flux kernel is needed.
See FloodA5_PhaseB_B1_FaceFluxEquation.md §3.3: `dWSE_n = -L·g_n` is
exact for any exact gradient source, including this one.

`wse_all` is the full per-cell WSE array (already materialised by the
caller for the legacy gradient-correction path — reused here, not
recomputed).

Returns NaN if `table.valid[e]` is false, or if either vertex's
reconstruction hit the `:degenerate` (ill-conditioned) fallback — the
caller must check for NaN and use the legacy `dWSE_n` construction for
that one edge in that case.
"""
@inline function diamond_dWSE_n(table::DiamondFluxTable, e::Int,
                                 wse_ci::Float64, wse_cj::Float64,
                                 wse_all::Vector{Float64}, L_e::Float64)::Float64
    table.valid[e] || return NaN
    eta_va = eta_at_vertex(table.vertex_table[table.va_key[e]], wse_all)
    eta_vb = eta_at_vertex(table.vertex_table[table.vb_key[e]], wse_all)
    (isnan(eta_va) || isnan(eta_vb)) && return NaN
    dn = table.c_i[e]*wse_ci + table.c_va[e]*eta_va +
         table.c_j[e]*wse_cj + table.c_vb[e]*eta_vb
    return -L_e * dn
end

"""
    diamond_vertex_eta!(veta, table, wse_all) -> veta

η at every vertex for this step (`eta_at_vertex` of each record; NaN where
it is undefined). Threaded; writes only `veta[v]`. WP4 (2026-10).
"""
function diamond_vertex_eta!(veta::Vector{Float64}, table::DiamondFluxTable,
                             wse_all::Vector{Float64})
    nv = length(table.vertices)
    length(veta) == nv || resize!(veta, nv)
    vptr = table.vptr; vcell = table.vcell; vw = table.vw; vnan = table.vnan
    @batch per=core for v in 1:nv
        @inbounds if vnan[v]
            veta[v] = NaN
        else
            s = 0.0                          # same order as eta_at_vertex
            for k in vptr[v]:vptr[v + 1] - 1
                s += vw[k] * wse_all[vcell[k]]
            end
            veta[v] = s
        end
    end
    return veta
end

"""
    diamond_vertex_wet!(vwet, table, depth, h_dry) -> vwet

`vwet[v]` = every cell of vertex v's stencil has depth > `h_dry`. Threaded;
WP4 (2026-10).
"""
function diamond_vertex_wet!(vwet::Vector{Bool}, table::DiamondFluxTable,
                             depth::Vector{Float64}, h_dry::Float64)
    nv = length(table.vertices)
    length(vwet) == nv || resize!(vwet, nv)
    vptr = table.vptr; vcell = table.vcell
    @batch per=core for v in 1:nv
        w = true
        @inbounds for k in vptr[v]:vptr[v + 1] - 1
            depth[vcell[k]] > h_dry || (w = false; break)
        end
        @inbounds vwet[v] = w
    end
    return vwet
end

"""
    diamond_vertex_eta_list!(veta, table, wse_all, vlist, nv)
    diamond_vertex_wet_list!(vwet, table, depth, h_dry, vlist, nv)

`diamond_vertex_eta!`/`_wet!` for the vertices `vlist[1:nv]` only (WP4 stage
3: the vertices of the active edges). Other entries are left as they are and
must not be read.
"""
function diamond_vertex_eta_list!(veta::Vector{Float64}, table::DiamondFluxTable,
                                  wse_all::Vector{Float64}, vlist::Vector{Int}, nv::Int)
    length(veta) == length(table.vertices) || resize!(veta, length(table.vertices))
    vptr = table.vptr; vcell = table.vcell; vw = table.vw; vnan = table.vnan
    @batch per=core for j in 1:nv
        @inbounds begin
            v = vlist[j]
            if vnan[v]
                veta[v] = NaN
            else
                s = 0.0                          # same order as eta_at_vertex
                for k in vptr[v]:vptr[v + 1] - 1
                    s += vw[k] * wse_all[vcell[k]]
                end
                veta[v] = s
            end
        end
    end
    return veta
end

function diamond_vertex_wet_list!(vwet::Vector{Bool}, table::DiamondFluxTable,
                                  depth::Vector{Float64}, h_dry::Float64,
                                  vlist::Vector{Int}, nv::Int)
    length(vwet) == length(table.vertices) || resize!(vwet, length(table.vertices))
    vptr = table.vptr; vcell = table.vcell
    @batch per=core for j in 1:nv
        @inbounds begin
            v = vlist[j]
            w = true
            for k in vptr[v]:vptr[v + 1] - 1
                depth[vcell[k]] > h_dry || (w = false; break)
            end
            vwet[v] = w
        end
    end
    return vwet
end

"""
    diamond_dWSE_n_v(table, e, wse_ci, wse_cj, veta, L_e) -> Float64

`diamond_dWSE_n` with the vertex values precomputed by `diamond_vertex_eta!`
(bit-identical: the same `eta_at_vertex` results, the same arithmetic).
"""
@inline function diamond_dWSE_n_v(table, e::Int,              # DiamondFluxTable or its view
                                  wse_ci::Float64, wse_cj::Float64,
                                  veta::AbstractVector{Float64}, L_e::Float64)::Float64
    @inbounds begin
        table.valid[e] || return NaN
        eta_va = veta[table.va_idx[e]]
        eta_vb = veta[table.vb_idx[e]]
        (isnan(eta_va) || isnan(eta_vb)) && return NaN
        dn = table.c_i[e]*wse_ci + table.c_va[e]*eta_va +
             table.c_j[e]*wse_cj + table.c_vb[e]*eta_vb
        return -L_e * dn
    end
end

"""
    diamond_stencil_wet_v(table, e, vwet) -> Bool

`diamond_stencil_wet` with the per-vertex flags from `diamond_vertex_wet!`.
"""
@inline function diamond_stencil_wet_v(table, e::Int,         # DiamondFluxTable or its view
                                       vwet::AbstractVector{Bool})::Bool
    @inbounds table.valid[e] || return false
    @inbounds return vwet[table.va_idx[e]] && vwet[table.vb_idx[e]]
end

"""
    diamond_stencil_wet(table, e, depth, h_dry) -> Bool

True if every cell contributing to edge `e`'s two vertex reconstructions has
depth > `h_dry`. (WP2, 2026-10.) A dry cell's "WSE" is its bed elevation, so a
vertex stencil that includes dry higher ground (a bank, a hillslope under
rain) overestimates the vertex water level and gives the wet face a spurious
gradient — the main source of the extra noise seen with the diamond method on
the Carlisle DEM. Callers use the two-point face gradient where this is false.
"""
@inline function diamond_stencil_wet(table::DiamondFluxTable, e::Int,
                                     depth::Vector{Float64}, h_dry::Float64)::Bool
    table.valid[e] || return false
    for key in (table.va_key[e], table.vb_key[e])
        for c in table.vertex_table[key].cell_indices
            depth[c] > h_dry || return false
        end
    end
    return true
end
