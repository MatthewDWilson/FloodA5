# boundaryinputs/boundary_conditions.jl
# ---------------------------------------
# Open/closed outflow boundary conditions for domain-edge cells.
#
# Design
# ------
# Boundary cells are mesh cells with fewer neighbours than the mesh's own
# maximum (5 for A5 pentagons, 4 for a Cartesian grid, passed in as
# `n_sides` below and derived per-mesh in initialise_flow_model — see
# FlowState.max_neighbours). Their "missing" edges face the exterior of the
# domain.
# Currently these are implicit closed walls.  This module makes the BC
# type explicit per ghost edge, defaulting to ZeroGradient (open outflow).
#
# Ghost edges are pre-computed at initialise_flow_model time and stored in
# FlowState.  Each step, Phase E (boundary outflow) applies a flux kernel
# across each non-Closed ghost edge and accumulates vol_removed.
#
# BCType hierarchy
# ----------------
#   Closed       — no flux (--closed-boundaries, or per segment from --bc-file)
#   ZeroGradient — open outflow (the default): with --open-boundary normal a
#                  free outflow at normal depth; see docs/HYDRAULICS.md §11.2
#   Critical     — critical-depth outflow: ghost WSE = sill + (2/3)(WSE − sill)
#   FixedWSE     — fixed water surface (tide); not implemented (skipped with
#                  a warning)
#   FixedQ       — prescribed outflow discharge; not implemented (likewise)
#
# Unsupported .bci boundary types
# --------------------------------
# N/E/S/W (rectangular edge boundaries): these require an axis-aligned
#   rectangular domain.  FloodA5 supports arbitrary polygon domains, so
#   cardinal-direction edge BCs have no natural mapping.  If encountered in
#   a .bci file, a helpful message is logged directing the user to specify
#   boundaries using a GeoJSON --bc-file instead.  See PROJECT_STATE.md.
#
# F (sub-grid channel internal free boundary): LISFLOOD-FP uses this for
#   internal channel boundaries in the SGC solver.  FloodA5 has no direct
#   equivalent in the current architecture.  Parsed without error; logged as
#   unsupported.  See PROJECT_STATE.md for planned reconsideration.
#
# GeoJSON boundary file
# ---------------------
# --bc-file GEOJSON  specifies BC types per geographic segment (LineString or
# Polygon).  Each feature's "bc_type" property overrides the default for
# boundary cells whose centres fall within 1.5× the cell diameter of the
# feature geometry.

# ---------------------------------------------------------------------------
# BCType enum
# ---------------------------------------------------------------------------

"""
    BCType

Boundary condition type for domain-edge (ghost) edges.

  Closed       — no flux through this boundary edge (--closed-boundaries, or
                 per segment from --bc-file).
  ZeroGradient — open outflow, the default. With --open-boundary normal
                 (the default since 0.3.0) a free outflow at normal depth: the
                 ghost continues the bed slope from the inward neighbour at the
                 boundary cell's depth; with legacy, it extrapolates the water-
                 surface slope from a neighbour (`_ghost_wse`; docs/HYDRAULICS.md
                 §11.2).
  Critical     — critical-depth outflow: the ghost WSE is
                 sill + (2/3)(WSE − sill) (`_ghost_wse`).
  FixedWSE     — prescribed water surface elevation (tide / downstream stage).
                 Not implemented: skipped with a warning.
  FixedQ       — prescribed outflow discharge. Not implemented: skipped with
                 a warning.
"""
# ---------------------------------------------------------------------------
# BCType and GhostEdge are defined in FloodModel.jl (before FlowState) so
# that FlowState can reference them in its field declarations.
# This file uses them but does not redefine them.
# ---------------------------------------------------------------------------

function BCType_from_string(s::AbstractString)::BCType
    u = uppercase(strip(s))
    u == "CLOSED"        && return Closed
    u == "ZEROGRADIENT"  && return ZeroGradient
    u == "ZERO_GRADIENT" && return ZeroGradient
    u == "FREE"          && return ZeroGradient   # .bci FREE → ZeroGradient
    u == "CRITICAL"      && return Critical
    u == "FIXEDWSE"      && return FixedWSE
    u == "FIXED_WSE"     && return FixedWSE
    u == "HFIX"          && return FixedWSE       # LISFLOOD-FP code
    u == "FIXEDQ"        && return FixedQ
    u == "FIXED_Q"       && return FixedQ
    error("Unknown BCType string: '$s'. " *
          "Valid values: Closed, ZeroGradient, Critical, FixedWSE, FixedQ")
end

# ---------------------------------------------------------------------------
# GhostEdge — one virtual edge per missing neighbour slot on a boundary cell
# ---------------------------------------------------------------------------

# GhostEdge is defined in FloodModel.jl — see preamble above EdgeList.

# ---------------------------------------------------------------------------
# BoundarySegment — associates a BCType with a set of boundary cells
# ---------------------------------------------------------------------------

"""
    BoundarySegment

Associates a BC type with a set of boundary cell indices, typically loaded
from a GeoJSON --bc-file or from .bci FREE entries.

`wse_series` is used for FixedWSE (tide) BCs; it holds (t_seconds, wse_m).
It is `nothing` for all currently implemented BC types.
"""
struct BoundarySegment
    cell_indices :: Vector{Int}
    bc_type      :: BCType
    label        :: String
    wse_series   :: Union{Tuple{Vector{Float64},Vector{Float64}}, Nothing}
end
BoundarySegment(idxs, bc, lbl) = BoundarySegment(idxs, bc, lbl, nothing)

# ---------------------------------------------------------------------------
# Ghost-cell WSE selector
# ---------------------------------------------------------------------------

"""
    _ghost_wse(wse_ci, sill, bc, wse_nb, L_ci_nb, L_ghost) → Float64

Water surface elevation to assign to the virtual ghost cell.

  ZeroGradient — linear extrapolation of the interior WSE gradient:
                   wse_ghost = wse_ci + (wse_ci - wse_nb) * L_ghost / L_ci_nb
                 This gives a non-zero dWSE across the ghost edge whenever the
                 interior is flowing toward the boundary, producing immediate
                 outflow from the first timestep without needing accumulated
                 momentum.  Clamped so wse_ghost ≥ sill (no negative depth).
                 Falls back to wse_ci (true zero-gradient) when no interior
                 neighbour is available (wse_nb = NaN or L_ci_nb ≤ 0).

  Critical      — critical-depth: wse_ghost = sill + (2/3)·max(0, wse_ci - sill)

  Closed        — returns -Inf (sentinel; caller skips the edge)
"""
@inline function _ghost_wse(wse_ci   :: T,
                              sill     :: T,
                              bc       :: BCType,
                              wse_nb   :: T = convert(T, NaN),
                              L_ci_nb  :: T = zero(T),
                              L_ghost  :: T = zero(T))::T where {T<:AbstractFloat}
    @fp T begin                       # 0.6.0: any float type (surfacewater/precision.jl)
    bc === Closed   && return -Inf
    bc === Critical && return sill + (2.0/3.0) * max(0.0, wse_ci - sill)

    if bc === ZeroGradient
        # Gradient extrapolation when an interior neighbour is available.
        # 0.25.0: L_ci_nb > 0 (was > 1 m, a fixed length scale that 0.10.0
        # missed: on a mesh whose centres are 1 m apart or closer every open
        # side fell back to the flat level below, which gives no outflow at all)
        if !isnan(wse_nb) && L_ci_nb > 0.0 && L_ghost > 0.0
            slope      = (wse_ci - wse_nb) / L_ci_nb
            wse_extrap = wse_ci + slope * L_ghost
            # Clamp: ghost WSE must be ≥ sill (no below-bed ghost cell)
            # but we do NOT clamp wse_extrap < wse_ci — if the interior slope
            # is falling (wse_nb > wse_ci), the extrapolated ghost WSE will be
            # below wse_ci, which correctly reduces the flux for decelerating flow.
            return max(wse_extrap, sill)
        else
            # Fallback: true zero-gradient (flat extrapolation)
            return wse_ci
        end
    end

    # FixedWSE / FixedQ: caller must inject the correct value.
    return wse_ci   # safe fallback
    end
end

# ---------------------------------------------------------------------------
# Ghost edge geometry: build from cell polygon
# ---------------------------------------------------------------------------

"""
    _ghost_edge_sides(boundary) → Vector{Tuple{Int,Int}}

Return the (v1_idx, v2_idx) index pairs for each side of a cell polygon.
Works for any polygon vertex count (5 for A5 pentagons, 4 for a Cartesian
cell, etc.) — `nv` is read from `boundary` itself, nothing here assumes a
pentagon. Boundaries are stored as `nv` vertices + optional closing repeat
(the repeat, if present, is stripped below). Returns `nv` side pairs (the
closing side connects the last vertex back to the first).
"""
function _ghost_edge_sides(boundary::Vector{Vector{Float64}})
    nv = length(boundary)
    # Remove closing vertex if present (same as first)
    n  = (nv >= 2 &&
          boundary[nv][1] ≈ boundary[1][1] &&
          boundary[nv][2] ≈ boundary[1][2]) ? nv - 1 : nv
    return [(k, mod1(k+1, n)) for k in 1:n]
end

"""
    _build_ghost_edges(cells, adj, id_idx, edges, elevations, sgs_tables,
                        n_sides, default_bc) → (BitVector, Vector{GhostEdge}, Vector{BCType})

Identify all domain-edge (boundary) cells and pre-compute a GhostEdge for
each missing neighbour slot.

Returns:
  boundary_mask  :: BitVector         — true for each domain-edge cell
  ghost_edges    :: Vector{GhostEdge} — flat list of all ghost edges
  ghost_cell_bc  :: Vector{BCType}    — BC type per ghost edge: default_bc, but
                                        Closed on the sides flagged in `nodata_sides`

`nodata_sides` (keyword, 0.11.0): the mesh's per-cell bit mask of the sides
that faced a dropped nodata pixel (`static_vars["nodata_sides"]` of a
raster-aligned Cartesian mesh; `_nodata_side_closed`), or `nothing`. Those
ghost edges start Closed; the explicit boundary inputs applied after this
(.bci FREE entries, --bc-file) can still open them, and --closed-boundaries
closes every ghost edge.

Ghost edge geometry:
  width — haversine length of the actual missing polygon side, identified by
          checking which cell polygon sides are not shared with any mesh neighbour.
          Falls back to mean of existing edge widths if polygon analysis fails.
  L     — haversine distance from cell centre to the midpoint of the ghost edge,
          doubled (to approximate ghost cell centre-to-cell-centre distance).
  sill  — elevation[ci] for standard flow; sgs_tables[ci].z_min for SGS.

Called once from initialise_flow_model after _build_edge_list.
"""
# an inward neighbour must lie within acos(INWARD_NB_COS) of the inward normal
const INWARD_NB_COS = 0.5

"""
    _nodata_side_closed(nodata_sides, i, k) → Bool

Side `k` of cell `i` (from `boundary[k]` to `boundary[k+1]`) faced a nodata
pixel that `generate_cartesian_mesh_raster` dropped (0.11.0): bit `k-1` of
`nodata_sides[i]`, the mesh's `static_vars["nodata_sides"]` (`nothing`: no
side flagged). `_build_ghost_edges` closes these sides, so that they stay the
walls that the nodata cells' inert faces were.
"""
_nodata_side_closed(::Nothing, i::Integer, k::Integer) = false
function _nodata_side_closed(nodata_sides::AbstractVector, i::Integer, k::Integer)
    v = nodata_sides[i]
    (isfinite(v) && 1 <= k <= 52) || return false
    return isodd(round(Int, v) >> (k - 1))
end

"""
    _thalweg_slope(i, cells, zlow, adj, id_idx; nsteps = 20) → Float64

The bed slope of the lowest ground leading to boundary cell i (m/m, ≥ 0: 0
where it falls away from the boundary; NaN if it cannot be found): from i,
step `nsteps` times to the neighbour with the lowest ground (`zlow`: the
cells' lowest elevations) among those farther from i than the current cell,
and fit a line to that ground against the distance from i.
"""
function _thalweg_slope(i::Int, cells, zlow::Vector{Float64}, adj, id_idx; nsteps::Int = 20)
    isfinite(zlow[i]) || return NaN
    lon0 = cells[i].center_lon; lat0 = cells[i].center_lat
    dist(j) = A5Grid._haversine_m(lon0, lat0, cells[j].center_lon, cells[j].center_lat)
    ds = Float64[0.0]; zs = Float64[zlow[i]]
    cur = i; dcur = 0.0
    for _ in 1:nsteps
        best = 0; zb = Inf; db = 0.0
        for nb_id in get(adj, _norm_cell_id(cells[cur].id), String[])
            j = get(id_idx, nb_id, 0)
            (j == 0 || !isfinite(zlow[j])) && continue
            d = dist(j)
            d > dcur + 1e-6 || continue
            zlow[j] < zb && (best = j; zb = zlow[j]; db = d)
        end
        best == 0 && break
        cur = best; dcur = db
        push!(ds, db); push!(zs, zb)
    end
    n = length(ds)
    n >= 5 || return NaN
    dm = sum(ds) / n; zm = sum(zs) / n
    den = sum((d - dm)^2 for d in ds)
    den > 0.0 || return NaN
    return max(0.0, sum((ds[k] - dm) * (zs[k] - zm) for k in 1:n) / den)
end

"""
    _sgs_boundary_slopes(cells, boundary_mask, zlow, adj, id_idx) → Vector{Float64}

The bed slope of the SGS normal-depth outflow of each boundary cell (NaN for
other cells and where none is found), 0.7.0.

The outflow needs a bed slope. The difference of two neighbouring cells'
mean elevations — what standard flow uses — is dominated by sub-grid relief
where the terrain has any: a channel cell and the bank cell behind it differ
by metres over 20 m (21% at the Eden's outlet from the Carlisle domain), and
SGS, which conveys the channel's true depth, turns such a slope into a
drawdown of metres. Instead: water leaves along the local valley floor. Each
boundary cell takes the slope of the lowest ground leading to
(`_thalweg_slope`) the lowest boundary cell within five cell sizes of it —
at a river's outlet, the river's own slope for the river cells and for the
bank cells beside them. At least 1e-4.
"""
function _sgs_boundary_slopes(cells, boundary_mask, zlow::Vector{Float64}, adj, id_idx)
    n = length(cells)
    own = fill(NaN, n)
    bidx = [i for i in 1:n if boundary_mask[i] && isfinite(zlow[i])]
    for i in bidx
        own[i] = _thalweg_slope(i, cells, zlow, adj, id_idx)
    end
    out = fill(NaN, n)
    d2m = A5Grid._EARTH_R * π / 180.0
    # 0.10.0: the candidates j come from a grid of buckets over the boundary
    # cells (was every boundary cell for every i: O(boundary²), minutes on a
    # ragged catchment outline). The test on each candidate is the same, and
    # so is the choice: the lowest zlow, the smallest index among equals (the
    # first in bidx order, as the scan over bidx took it).
    cand  = [j for j in bidx if isfinite(own[j])]
    radii = [5.0 * sqrt(_area_or_one(A5Grid._polygon_area_m2(cells[i].boundary))) for i in bidx]
    grid  = _bucket_grid(cells, cand, isempty(radii) ? NaN : _median(radii) / d2m)
    for (k, i) in enumerate(bidx)
        r = radii[k]
        lat0 = cells[i].center_lat; lon0 = cells[i].center_lon; mx = d2m * cosd(lat0)
        best = 0; zb = Inf
        rows, cols = grid === nothing ? (1:0, 1:0) : _bucket_range(grid, lon0, lat0, r / mx, r / d2m)
        if grid === nothing || length(rows) * length(cols) > length(cand)
            for j in cand                                  # the plain scan
                hypot((cells[j].center_lon - lon0) * mx, (cells[j].center_lat - lat0) * d2m) <= r || continue
                zlow[j] < zb && (best = j; zb = zlow[j])
            end
        else
            for rw in rows, cl in cols
                for j in get(grid.buckets, (rw, cl), _NO_CELLS)
                    hypot((cells[j].center_lon - lon0) * mx, (cells[j].center_lat - lat0) * d2m) <= r || continue
                    z = zlow[j]
                    (z < zb || (z == zb && j < best)) && (best = j; zb = z)
                end
            end
        end
        best == 0 || (out[i] = max(own[best], 1e-4))
    end
    return out
end

const _NO_CELLS = Int[]

_median(v) = (s = sort(v); m = length(s); isodd(m) ? s[(m + 1) ÷ 2] : 0.5 * (s[m ÷ 2] + s[m ÷ 2 + 1]))

"""
    _bucket_grid(cells, idx, Δ) → (; Δ, buckets) or nothing

Cells `idx` (in that order) by square buckets of `Δ` degrees of their centre
(`buckets[(row, col)]`, row from the latitude, col from the longitude).
`nothing` if `Δ` or a centre is not usable (callers then scan every cell).
"""
function _bucket_grid(cells, idx::Vector{Int}, Δ::Float64)
    (isfinite(Δ) && Δ > 1e-12) || return nothing
    buckets = Dict{Tuple{Int,Int},Vector{Int}}()
    for j in idx
        lon = cells[j].center_lon; lat = cells[j].center_lat
        (isfinite(lon) && isfinite(lat)) || return nothing
        push!(get!(Vector{Int}, buckets, (floor(Int, lat / Δ), floor(Int, lon / Δ))), j)
    end
    return (; Δ, buckets)
end

"""
    _bucket_range(grid, lon0, lat0, dlon, dlat) → (rows, cols)

The buckets that hold every centre within `dlon`, `dlat` degrees of
(lon0, lat0), with one bucket to spare on each side (rounding).
"""
function _bucket_range(grid, lon0, lat0, dlon, dlat)
    Δ = grid.Δ
    ok = isfinite(dlon) && isfinite(dlat) && isfinite(lon0) && isfinite(lat0) &&
         abs(lon0) + dlon < 1e9 * Δ && abs(lat0) + dlat < 1e9 * Δ
    ok || return (1:typemax(Int) ÷ 2, 1:1)          # too many: the caller scans
    return (floor(Int, (lat0 - dlat) / Δ) - 1):(floor(Int, (lat0 + dlat) / Δ) + 1),
           (floor(Int, (lon0 - dlon) / Δ) - 1):(floor(Int, (lon0 + dlon) / Δ) + 1)
end

# ── SGS data of the ghost edges (fast start-up stage B) ─────────────────────
# The ghost geometry reads four things of a cell's SGS tables: its lowest
# ground (z_min), the number of face slots, and per slot the face's sill
# (face_z0) and full wetted width (face_P[end, slot]). They come either from
# `SGSTable`s (`_build_ghost_edges`) or straight from a mesh's SGS arrays
# (`prepare_mesh`, `_ghost_sgs_arrays`: no tables built), the same numbers.
_gs_zlow(t::AbstractVector) = Float64[x === nothing ? NaN : x.z_min for x in t]
_gs_has(t::AbstractVector, i) = i <= length(t) && t[i] !== nothing
_gs_nslots(t::AbstractVector, i) = length(t[i].face_z0)
_gs_face(t::AbstractVector, i, sl) = (t[i].face_z0[sl], t[i].face_P[end, sl])
_gs_zlow(a::NamedTuple) = a.zmin
_gs_has(a::NamedTuple, i) = true
_gs_nslots(a::NamedTuple, i) = size(a.z0, 1)
_gs_face(a::NamedTuple, i, sl) = (a.z0[sl, i], a.P[sl * a.nf, i])   # face_P[nf, sl] of the (nf × slots) column

"""
    _ghost_sgs_arrays(mesh) → NamedTuple or nothing

What the ghost edges need of the mesh's SGS tables (see `_gs_face`), read
from its arrays as `A5Grid.sgs_table` reads them: `zmin` (sgs_z_min, NaN if
absent), `z0` (sgs_edge_sills = each table's face_z0), `P` (sgs_face_P) and
`nf` (levels per face). `nothing` if the mesh has no face tables.
"""
function _ghost_sgs_arrays(mesh)
    av = mesh.array_vars
    all(k -> haskey(av, k), ("sgs_elev_bins", "sgs_edge_sills", "sgs_face_A", "sgs_face_P")) ||
        return nothing
    n  = length(mesh.cells)
    zmin = haskey(mesh.static_vars, "sgs_z_min") ?
        Float64[Float64(x) for x in mesh.static_vars["sgs_z_min"]] : fill(NaN, n)
    z0 = av["sgs_edge_sills"]
    return (zmin = zmin, z0 = z0, P = av["sgs_face_P"], nf = size(av["sgs_face_A"], 1) ÷ size(z0, 1))
end

"""
    _ghost_side_width(width, mean_width) → width

The width of a boundary side (m): `mean_width`, the mean of its cell's sides,
for a degenerate one — a width that is NaN or under `_DEGENERATE_REL` of the
mean. (Until 0.25.2 the test read `isnan(width) || width < … && (width = …)`:
`&&` binds before `||`, so a NaN width was kept and only the short side was
replaced.)
"""
_ghost_side_width(width::Float64, mean_width::Float64) =
    (isnan(width) || width < _DEGENERATE_REL * mean_width) ? mean_width : width

"""
    _build_ghost_geometry(cells, adj, id_idx, edges, sgs; nodata_sides) → NamedTuple

The part of the ghost edges that depends on the mesh alone (fast start-up
stage B, `prepare_mesh`): which cells are on the domain boundary and, per
ghost edge in the order `_build_ghost_edges` creates them, its cell, width,
L, outward normal and midpoint offset, the interior neighbour for both
`--open-boundary` rules (`nb_in`/`L_in`: the most inward one, `normal`;
`nb_leg`/`L_leg`: the old choice, `legacy`), whether its side faced a dropped
nodata pixel (`nodata`), and — when `sgs` is not `nothing` — its SGS face slot,
outflow slope and sill (`sgs_slot`, `sgs_slope`, `sgs_sill`: NaN where the
cell's own bed is taken). `_assemble_ghost_edges` makes the `GhostEdge`s.
"""
function _build_ghost_geometry(cells       :: Vector{A5Grid.A5Cell},
                               adj         :: Dict{String,Vector{String}},
                               id_idx      :: Dict{String,Int},
                               edges_list  :: EdgeList,
                               sgs;
                               nodata_sides :: Union{AbstractVector,Nothing} = nothing)
    n             = length(cells)
    use_sgs       = sgs !== nothing
    zlow_sgs      = use_sgs ? _gs_zlow(sgs) : Float64[]
    # _norm_cell_id (FloodModel.jl) falls back to the raw ID for any backend
    # whose cell IDs aren't hex-parseable A5 IDs — see its docstring.
    _norm(id)     = _norm_cell_id(id)

    # Count actual neighbours per cell from EdgeList
    n_neighbours  = zeros(Int, n)
    for e in 1:edges_list.n_edges
        n_neighbours[edges_list.cell_i[e]] += 1
        n_neighbours[edges_list.cell_j[e]] += 1
    end

    # A cell is on the domain boundary if its polygon has more sides than it
    # has neighbours (some side is not shared). WP3 (2026-10): this used to be
    # `n_neighbours < n_sides` (the mesh's maximum valence), which is the same
    # thing on A5 and Cartesian meshes, where every interior cell has the full
    # count, but on a mixed-valence mesh (Voronoi, imported polygons) it gave a
    # max-valence cell on the domain edge no ghost edge at all, and flagged
    # interior cells with fewer neighbours (harmless: no unshared side found).
    _poly_sides(c) = (nv = length(c.boundary);
                      nv >= 2 && c.boundary[nv][1] ≈ c.boundary[1][1] &&
                                 c.boundary[nv][2] ≈ c.boundary[1][2] ? nv - 1 : nv)
    boundary_mask = BitVector(n_neighbours[i] < _poly_sides(cells[i]) for i in 1:n)
    n_boundary    = count(boundary_mask)
    sgs_slopes    = use_sgs ? _sgs_boundary_slopes(cells, boundary_mask, zlow_sgs, adj, id_idx) : Float64[]
    n_boundary == 0 && @info "No boundary cells found (fully enclosed domain)."
    n_boundary  > 0 && @info "Boundary cells: $n_boundary / $n ($(round(100n_boundary/n, digits=1))%)"

    g_cell = Int[]; g_width = Float64[]; g_L = Float64[]
    g_nx = Float64[]; g_ny = Float64[]; g_rx = Float64[]; g_ry = Float64[]
    g_nb_in = Int[]; g_L_in = Float64[]; g_nb_leg = Int[]; g_L_leg = Float64[]
    g_nodata = Bool[]
    g_slot = Int[]; g_slope = Float64[]; g_sill = Float64[]

    # The boundary cells' face widths, in edge order: one pass (0.10.0; was a
    # scan of every edge per boundary cell, minutes on a raster mesh whose
    # data edge has 15 000 cells)
    bnd_widths = Dict{Int,Vector{Float64}}()
    for e in 1:edges_list.n_edges
        for c in (edges_list.cell_i[e], edges_list.cell_j[e])
            boundary_mask[c] && push!(get!(bnd_widths, c, Float64[]), edges_list.width[e])
        end
    end

    # For each boundary cell, find which polygon sides are not shared with
    # any mesh neighbour and create a GhostEdge for each such side.
    for i in 1:n
        boundary_mask[i] || continue
        cell  = cells[i]
        bnd   = cell.boundary

        # Collect shared vertex pairs from all actual neighbours
        nid     = _norm(cell.id)
        nbr_ids = get(adj, nid, String[])
        shared_pairs = Set{Tuple{Float64,Float64,Float64,Float64}}()
        for nb_id in nbr_ids
            j = get(id_idx, nb_id, 0)
            j == 0 && continue
            edge = A5Grid._shared_edge(bnd, cells[j].boundary)
            edge === nothing && continue
            # Stored as returned; matched below in both orientations. (WP2 fix,
            # 2026-10: the key used to be ordered by longitude only, so a side
            # with lon1 == lon2 — every north–south side of a Cartesian cell —
            # kept whatever vertex order each polygon listed, and a shared side
            # could fail to match and become a phantom ghost edge.)
            push!(shared_pairs, Tuple(edge))
        end

        # Pentagon sides: check each side against shared_pairs
        sides      = _ghost_edge_sides(bnd)
        # SGS (0.7.0): the b-th boundary side's face table is in the b-th
        # table slot without an in-mesh neighbour (A5Grid.boundary_side_slots)
        has_tbl    = use_sgs && _gs_has(sgs, i)
        free_slots = has_tbl ?
            A5Grid.boundary_side_slots(_gs_nslots(sgs, i),
                                       Bool[get(id_idx, nb, 0) != 0 for nb in nbr_ids]) : Int[]
        n_bside    = 0
        reg = use_sgs ? sgs_slopes[i] : NaN        # SGS: the local valley floor's slope
        nv         = length(bnd)

        # Mean edge width fallback (in case polygon analysis misidentifies sides)
        existing_widths = get(bnd_widths, i, Float64[])
        mean_width = isempty(existing_widths) ? sqrt(A5Grid._polygon_area_m2(bnd)) :
                                                sum(existing_widths) / length(existing_widths)

        cell_lon = cell.center_lon
        cell_lat = cell.center_lat

        for (v1_idx, v2_idx) in sides
            v1 = bnd[v1_idx]
            v2 = bnd[v2_idx]

            # Check whether this side is shared with a neighbour (either
            # vertex order — see the shared_pairs comment above)
            _near(a, b) = abs(a - b) < 1e-8
            is_shared = false
            for sp in shared_pairs
                fwd = _near(sp[1], v1[1]) && _near(sp[2], v1[2]) &&
                      _near(sp[3], v2[1]) && _near(sp[4], v2[2])
                rev = _near(sp[1], v2[1]) && _near(sp[2], v2[2]) &&
                      _near(sp[3], v1[1]) && _near(sp[4], v1[2])
                if fwd || rev
                    is_shared = true
                    break
                end
            end
            is_shared && continue
            n_bside += 1

            # This side is a ghost edge — compute geometry
            width = A5Grid._haversine_m(v1[1], v1[2], v2[1], v2[2])
            # only a degenerate side takes the mean width (0.10.0: was any side under 1 m, Q3)
            width = _ghost_side_width(width, mean_width)

            # Ghost cell centre approximation: 2× distance from cell centre to edge midpoint
            mid_lon = 0.5 * (v1[1] + v2[1])
            mid_lat = 0.5 * (v1[2] + v2[2])
            d_to_mid = A5Grid._haversine_m(cell_lon, cell_lat, mid_lon, mid_lat)
            L = 2.0 * max(d_to_mid, width)

            # SGS sill (the bed at this side when it is NaN): the cell's lowest
            # ground, or the side's face table if the mesh has one (its sill =
            # the lowest point of the side's DEM profile)
            sill = has_tbl ? zlow_sgs[i] : NaN
            slot = 0
            if n_bside <= length(free_slots)
                sl = free_slots[n_bside]
                z0, Pend = _gs_face(sgs, i, sl)
                if isfinite(z0) && Pend > 0.0
                    slot = sl; sill = z0
                end
            end

            # Find the interior neighbour most aligned with the outward normal of
            # this ghost edge.  The outward normal points from cell_centre toward
            # edge midpoint.  We pick the real neighbour whose direction from ci
            # is most *opposite* to the outward normal (i.e. most inward-facing),
            # which is the cell most directly "upstream" of this boundary edge.
            # This neighbour's WSE is used for gradient extrapolation at runtime.
            #
            # outward unit vector (equirectangular, sufficient for small distances):
            cos_lat  = cosd(cell_lat)
            out_dx   = (mid_lon - cell_lon) * cos_lat
            out_dy   = mid_lat - cell_lat
            out_len  = sqrt(out_dx^2 + out_dy^2)
            out_dx  /= max(out_len, 1e-12)
            out_dy  /= max(out_len, 1e-12)

            # The neighbour for the ZeroGradient extrapolation should be the
            # most inward one (most negative cosine with the outward normal).
            # Before 0.3.0 the comparison picked the most OUTWARD neighbour —
            # one along the boundary — so the extrapolated slope ran along the
            # edge. The inward choice (--open-boundary normal, the default
            # scheme from 0.3.0) selects as intended; the legacy one keeps the
            # old choice (--open-boundary legacy: --scheme v0.2 and legacy).
            # Both are kept; `_assemble_ghost_edges` takes one.
            for inward in (true, false)
                best_nb_idx = 0
                best_nb_L   = L       # fallback: use ghost L as interior distance
                best_dot    = inward ? Inf : -Inf
                for nb_id in nbr_ids
                    j = get(id_idx, nb_id, 0)
                    j == 0 && continue
                    nb  = cells[j]
                    ndx = (nb.center_lon - cell_lon) * cos_lat
                    ndy = nb.center_lat - cell_lat
                    nlen = sqrt(ndx^2 + ndy^2)
                    nlen < 1e-12 && continue
                    dot = (ndx * out_dx + ndy * out_dy) / nlen   # cosine of angle with outward
                    if inward ? dot < best_dot : dot > best_dot
                        best_dot    = dot
                        best_nb_idx = j
                        best_nb_L   = A5Grid._haversine_m(cell_lon, cell_lat,
                                                           nb.center_lon, nb.center_lat)
                    end
                end
                # No clearly inward neighbour (a corner, or a sliver of domain):
                # flat extrapolation (ghost WSE = cell WSE).
                if inward
                    best_dot > -INWARD_NB_COS && (best_nb_idx = 0)
                    push!(g_nb_in, best_nb_idx); push!(g_L_in, best_nb_L)
                else
                    best_dot > 0.5 && (best_nb_idx = 0)   # (the old test, on the old choice)
                    push!(g_nb_leg, best_nb_idx); push!(g_L_leg, best_nb_L)
                end
            end

            # R1: geometric outward normal of the side and its midpoint offset
            # (local metric frame at the cell centre)
            Rm  = A5Grid._EARTH_R
            tx  = deg2rad(v2[1] - v1[1]) * Rm * cos_lat; ty = deg2rad(v2[2] - v1[2]) * Rm
            tl  = max(hypot(tx, ty), 1e-12)
            gnx, gny = ty / tl, -tx / tl
            rx  = deg2rad(mid_lon - cell_lon) * Rm * cos_lat; ry = deg2rad(mid_lat - cell_lat) * Rm
            gnx * rx + gny * ry < 0.0 && (gnx = -gnx; gny = -gny)
            push!(g_cell, i); push!(g_width, width); push!(g_L, L)
            push!(g_nx, gnx); push!(g_ny, gny); push!(g_rx, rx); push!(g_ry, ry)
            push!(g_slot, slot); push!(g_slope, reg); push!(g_sill, sill)
            # 0.11.0: a side that faced a dropped nodata pixel stays a wall
            push!(g_nodata, _nodata_side_closed(nodata_sides, i, v1_idx))
        end
    end

    return (boundary_mask = boundary_mask, n_boundary = n_boundary,
            cell = g_cell, width = g_width, L = g_L, nx = g_nx, ny = g_ny, rx = g_rx, ry = g_ry,
            nb_in = g_nb_in, L_in = g_L_in, nb_leg = g_nb_leg, L_leg = g_L_leg,
            nodata = g_nodata, sgs = use_sgs, sgs_slot = g_slot, sgs_slope = g_slope, sgs_sill = g_sill)
end

"""
    _assemble_ghost_edges(g, elevations, use_sgs, default_bc; inward) → (ghost_edges, ghost_cell_bc)

The `GhostEdge`s from their geometry `g` (`_build_ghost_geometry`, or the
`ghost_*` fields of a `PreparedMesh` in the same layout): the sill (the
cell's bed, NaN → 0; SGS: the cell's lowest ground or the side's face sill),
the interior neighbour of the `--open-boundary` rule (`inward`), the SGS
slot and slope when `use_sgs`, and the BC: `default_bc`, Closed on sides
that faced a dropped nodata pixel.
"""
function _assemble_ghost_edges(g, elevations::AbstractVector{Float64}, use_sgs::Bool,
                               default_bc::BCType; inward::Bool = false, n_boundary::Int = -1)
    use_sgs && !g.sgs &&
        error("SGS ghost edges need the mesh's SGS tables (prepared without them)")
    ng = length(g.cell)
    ghost_edges   = Vector{GhostEdge}(undef, ng)
    ghost_cell_bc = Vector{BCType}(undef, ng)
    nb = inward ? g.nb_in : g.nb_leg
    Lb = inward ? g.L_in  : g.L_leg
    n_nodata = 0
    for k in 1:ng
        i = g.cell[k]
        elev_ci = isnan(elevations[i]) ? 0.0 : elevations[i]
        sill = use_sgs && !isnan(g.sgs_sill[k]) ? g.sgs_sill[k] : elev_ci
        ghost_edges[k] = GhostEdge(i, g.width[k], g.L[k], sill, 0.0, use_sgs, nb[k], Lb[k],
                                   g.nx[k], g.ny[k], g.rx[k], g.ry[k],
                                   use_sgs ? g.sgs_slot[k] : 0, use_sgs ? g.sgs_slope[k] : NaN)
        if g.nodata[k]
            ghost_cell_bc[k] = Closed; n_nodata += 1
        else
            ghost_cell_bc[k] = default_bc
        end
    end
    nbc = n_boundary >= 0 ? n_boundary : length(unique(g.cell))
    @info "Ghost edges: $ng created for $nbc boundary cells " *
          "(default BC: $default_bc)" *
          (n_nodata > 0 ? "; $n_nodata of them Closed: they faced dropped nodata pixels" : "")
    return ghost_edges, ghost_cell_bc
end

"""
    _build_ghost_edges(cells, adj, id_idx, edges, elevations, sgs_tables,
                       n_sides, default_bc; inward, nodata_sides)

`_build_ghost_geometry` then `_assemble_ghost_edges` (SGS when `sgs_tables`
is not empty): returns `(boundary_mask, ghost_edges, ghost_cell_bc)` as
described above. `n_sides` is not used (kept for the callers).
"""
function _build_ghost_edges(cells       :: Vector{A5Grid.A5Cell},
                              adj         :: Dict{String,Vector{String}},
                              id_idx      :: Dict{String,Int},
                              edges_list  :: EdgeList,
                              elevations  :: Vector{Float64},
                              sgs_tables  :: AbstractVector,
                              n_sides     :: Int,
                              default_bc  :: BCType;
                              inward      :: Bool = false,
                              nodata_sides :: Union{AbstractVector,Nothing} = nothing
                              )::Tuple{BitVector, Vector{GhostEdge}, Vector{BCType}}
    use_sgs = !isempty(sgs_tables)
    g = _build_ghost_geometry(cells, adj, id_idx, edges_list, use_sgs ? sgs_tables : nothing;
                              nodata_sides = nodata_sides)
    ghost_edges, ghost_cell_bc = _assemble_ghost_edges(g, elevations, use_sgs, default_bc;
                                                       inward = inward, n_boundary = g.n_boundary)
    return g.boundary_mask, ghost_edges, ghost_cell_bc
end

# ---------------------------------------------------------------------------
# GeoJSON boundary file parser
# ---------------------------------------------------------------------------

"""
    load_bc_file(path, cells, boundary_mask, ghost_edges, ghost_cell_bc,
                  default_bc) → Vector{BCType}

Parse a GeoJSON boundary-condition file and return an updated ghost_cell_bc
vector.  Each GeoJSON feature with a "bc_type" property overrides the BC type
for boundary cells whose centres fall within 1.5× the cell diameter of the
feature geometry (LineString or Polygon perimeter).

Valid `bc_type` property values: "Closed", "ZeroGradient", "Critical".
"FixedWSE" and "FixedQ" are parsed but log a not-yet-implemented warning.
Cells not matched by any feature retain `default_bc`.
"""
function load_bc_file(path          :: String,
                       cells         :: AbstractVector,          # A5Cells or a MeshData's cells
                       boundary_mask :: BitVector,
                       ghost_edges   :: AbstractVector,
                       ghost_cell_bc :: AbstractVector,
                       default_bc    :: BCType)::Vector{BCType}
    isfile(path) || error("BC GeoJSON file not found: $path")

    updated_bc = copy(ghost_cell_bc)

    # Parse GeoJSON manually (no additional deps required; we only need
    # feature geometries and properties)
    raw = JSON3.read(read(path, String))
    features = if haskey(raw, :features)
        raw.features
    elseif haskey(raw, :type) && raw[:type] == "Feature"
        [raw]
    else
        error("BC file '$path' is not a GeoJSON Feature or FeatureCollection.")
    end

    for feat in features
        props = get(feat, :properties, nothing)
        props === nothing && continue
        bc_str = get(props, :bc_type, nothing)
        bc_str === nothing && (bc_str = get(props, :BCType, nothing))
        bc_str === nothing && continue

        # Warn on unimplemented types but continue (don't crash)
        bc_type = try
            BCType_from_string(string(bc_str))
        catch e
            @warn "BC file: unrecognised bc_type '$bc_str'. Skipping feature."
            continue
        end
        if bc_type in (FixedWSE, FixedQ)
            label = get(props, :label, "unnamed")
            @warn "BC type '$bc_type' (feature: '$label') is not yet implemented. " *
                  "Skipping. It will be available in a future session."
            continue
        end

        label = string(get(props, :label, "segment"))
        geom  = get(feat, :geometry, nothing)
        geom  === nothing && continue

        # Extract coordinate ring(s) for distance testing
        coord_rings = _extract_geojson_coords(geom)
        isempty(coord_rings) && continue

        # Estimate a per-cell tolerance: 1.5 × cell diameter
        # Cell diameter ≈ 2 × sqrt(area/π)
        n_matched = 0
        for (ge_idx, ge) in enumerate(ghost_edges)
            ci     = ge.cell_index
            c      = cells[ci]
            diam   = 2.0 * sqrt(A5Grid._polygon_area_m2(c.boundary) / π)
            tol    = 1.5 * diam

            # Distance from cell centre to nearest point on any coord ring
            min_d = Inf
            for ring in coord_rings
                for k in 1:length(ring)-1
                    lon1, lat1 = ring[k][1], ring[k][2]
                    lon2, lat2 = ring[k+1][1], ring[k+1][2]
                    d = _point_to_segment_dist(c.center_lon, c.center_lat,
                                               lon1, lat1, lon2, lat2)
                    d < min_d && (min_d = d)
                end
                # Also check last-to-first closing segment for polygons
                if length(ring) >= 2
                    lon1, lat1 = ring[end][1], ring[end][2]
                    lon2, lat2 = ring[1][1], ring[1][2]
                    d = _point_to_segment_dist(c.center_lon, c.center_lat,
                                               lon1, lat1, lon2, lat2)
                    d < min_d && (min_d = d)
                end
            end

            if min_d <= tol
                updated_bc[ge_idx] = bc_type
                n_matched += 1
            end
        end
        @info "BC file: feature '$label' ($bc_type) matched $n_matched ghost edges"
    end

    return updated_bc
end

# Helper: extract coordinate rings from a GeoJSON geometry object
function _extract_geojson_coords(geom)::Vector{Vector{Vector{Float64}}}
    gtype = string(get(geom, :type, ""))
    coords = get(geom, :coordinates, nothing)
    coords === nothing && return Vector{Vector{Vector{Float64}}}()

    if gtype == "LineString"
        ring = [[Float64(pt[1]), Float64(pt[2])] for pt in coords]
        return [ring]
    elseif gtype == "Polygon"
        # Outer ring only (index 1); inner rings (holes) ignored
        ring = [[Float64(pt[1]), Float64(pt[2])] for pt in coords[1]]
        return [ring]
    elseif gtype == "MultiLineString"
        return [[[Float64(pt[1]), Float64(pt[2])] for pt in seg] for seg in coords]
    elseif gtype == "MultiPolygon"
        return [[[Float64(pt[1]), Float64(pt[2])] for pt in poly[1]] for poly in coords]
    else
        @warn "BC file: unsupported geometry type '$gtype'. Supported: LineString, Polygon, MultiLineString, MultiPolygon."
        return Vector{Vector{Vector{Float64}}}()
    end
end

# Helper: approximate haversine distance from point (plon, plat) to segment
# (lon1,lat1)→(lon2,lat2), in metres.
function _point_to_segment_dist(plon :: Float64, plat :: Float64,
                                  lon1 :: Float64, lat1 :: Float64,
                                  lon2 :: Float64, lat2 :: Float64)::Float64
    # Project onto equirectangular plane centred at segment midpoint
    mlon = 0.5*(lon1+lon2)
    mlat = 0.5*(lat1+lat2)
    cos_lat = cosd(mlat)

    dx(a, b) = (a - b) * cos_lat * 111_320.0
    dy(a, b) = (a - b) * 111_320.0

    ax, ay = dx(lon1, mlon), dy(lat1, mlat)
    bx, by = dx(lon2, mlon), dy(lat2, mlat)
    px, py = dx(plon, mlon), dy(plat, mlat)

    abx, aby = bx - ax, by - ay
    len2 = abx^2 + aby^2
    if len2 < 1e-6
        return sqrt((px-ax)^2 + (py-ay)^2)
    end
    t = clamp(((px-ax)*abx + (py-ay)*aby) / len2, 0.0, 1.0)
    cx, cy = ax + t*abx, ay + t*aby
    return sqrt((px-cx)^2 + (py-cy)^2)
end

# ---------------------------------------------------------------------------
# BCIEntry — parsed record from a LISFLOOD-FP .bci file
# ---------------------------------------------------------------------------
# Defined here (rather than timeseries_io.jl) so that boundary_conditions.jl
# can reference it in apply_bci_free_entries! without a forward-include
# dependency.  timeseries_io.jl uses BCIEntry but does not define it.

"""
    BCIEntry

Parsed record from a LISFLOOD-FP .bci file.

Fields match the .bci column specification:
  boundary_type : one of 'N','E','S','W','P','F'
  x1, y1        : P (and F): the point (lon/easting, lat/northing).
                  N/S: x1 = the range's start (x), y1 = NaN; E/W: y1 = the
                  range's start (y), x1 = NaN (`bci_edge_range`)
  x2, y2        : P: equal to x1, y1. N/S: x2 = the range's end, y2 = NaN;
                  E/W: y2 = the range's end, x2 = NaN
  bc_code       : "QVAR", "QFIX", "FREE", "HFIX", etc.
  bc_value      : series name (QVAR), numeric rate (QFIX/HFIX), or "" (FREE)
"""
struct BCIEntry
    boundary_type :: Char      # N, E, S, W, P, F
    x1            :: Float64   # start lon / easting
    y1            :: Float64   # start lat / northing
    x2            :: Float64   # end lon (= x1 for P entries)
    y2            :: Float64   # end lat (= y1 for P entries)
    bc_code       :: String    # QVAR, QFIX, FREE, HFIX, HVAR, ...
    bc_value      :: String    # series name, numeric string, or ""
end

# ---------------------------------------------------------------------------
# .bci edge entries (N/E/S/W): the boundary sides they select
# ---------------------------------------------------------------------------
#
# LISFLOOD-FP: `N x1 x2 TYPE VALUE` applies TYPE to the raster's north edge
# from x = x1 to x = x2 (S likewise; E/W: from y = y1 to y = y2); QFIX/QVAR
# values on an edge are per unit width (m²/s). FloodA5's domain is any
# polygon mesh, so an entry selects the boundary sides (ghost edges, the
# unshared polygon sides) that
#   1. face its direction: the outward normal within 80° of it — the outline
#      as seen from that direction, less the sides almost parallel to it
#      (the walls of a raster staircase, also when the CRS's grid is a few
#      degrees off the mesh's). Not 45°: the edge of a triangle mesh is a
#      sawtooth of sides 60° off, with no side within 45° of the direction.
#      A side near a corner of the domain can face two directions,
#   2. lie in its range: the side's extent along the axis (x for N/S, y for
#      E/W) overlaps [min, max] of the two values by a positive length (a
#      range narrower than a side selects the side that holds it), and
#   3. are on the domain's outer edge in that direction: no other boundary
#      side lies beyond the side's midpoint in that direction (a ray from it
#      to the north for N meets no other part of the domain). A side facing
#      north under an overhang (a bay the domain closes over to the north)
#      or on a nodata hole is not selected; the bottom of a notch open to
#      the north is. On a raster mesh this is, column by column, the first
#      cell with data from the raster's edge.
# All in the coordinates of the .bci file: the --bc-epsg CRS (the sides'
# points through `from_wgs84!`, the CRS's one operation, mesh/CRSOps.jl), or
# lon/lat (x = longitude, y = latitude; normals in the local metric frame).
# A side's weight is the length of its extent along the axis inside the
# range (in the CRS's units, metres for a projected CRS; lon/lat: metres on
# the sphere): q (m²/s) × the weights is the edge's inflow, q × the covered
# length on any mesh (on a raster mesh with the range on pixel edges,
# LISFLOOD-FP's q × dx per cell).

"""
    bci_edge_range(entry) → (lo, hi)

The range along its side of a cardinal (N/E/S/W) .bci entry — x for N/S, y
for E/W — in increasing order (a file may give either end first).
"""
function bci_edge_range(e::BCIEntry)
    a, b = e.boundary_type in ('N', 'S') ? (e.x1, e.x2) : (e.y1, e.y2)
    return minmax(a, b)
end

# the direction an entry's sides face, (east, north)
const _BCI_DIRECTIONS = Dict('N' => (0.0, 1.0), 'S' => (0.0, -1.0),
                             'E' => (1.0, 0.0), 'W' => (-1.0, 0.0))
const _BCI_FACING_COS = cosd(80.0)             # outward normal within 80° (rule 1 above)

"""
    bci_side_geometry(ghost_edges, cells; crs = "") → NamedTuple

The boundary sides (ghost edges) in the frame of the .bci coordinates: end
points `xa, ya, xb, yb` (the cell polygon's vertices), midpoint `xm, ym` and
unit outward normal `nx, ny`; `width` (m). `crs` is the --bc-epsg CRS
("EPSG:n"; points through `from_wgs84!`), or "" for lon/lat (x = longitude,
y = latitude in degrees; the normal in the local east/north frame).
"""
function bci_side_geometry(ghost_edges::AbstractVector, cells::AbstractVector; crs::AbstractString = "")
    n  = length(ghost_edges)
    Rm = A5Grid._EARTH_R
    lon = Vector{Float64}(undef, 3n); lat = similar(lon)       # per side: a, b, normal probe
    for (k, g) in enumerate(ghost_edges)
        c  = cells[g.cell_index]
        cl = cosd(c.center_lat)
        mlon = c.center_lon + rad2deg(g.rx / (Rm * cl)); mlat = c.center_lat + rad2deg(g.ry / Rm)
        # the end points: the cell's polygon side whose midpoint is the ghost edge's
        bnd = c.boundary; best = (1, 1); dbest = Inf
        for (p, q) in _ghost_edge_sides(bnd)
            d = abs(0.5 * (bnd[p][1] + bnd[q][1]) - mlon) * cl + abs(0.5 * (bnd[p][2] + bnd[q][2]) - mlat)
            d < dbest && (dbest = d; best = (p, q))
        end
        p, q = best
        lon[3k - 2], lat[3k - 2] = bnd[p][1], bnd[p][2]
        lon[3k - 1], lat[3k - 1] = bnd[q][1], bnd[q][2]
        h = 0.5 * g.width
        lon[3k] = mlon + rad2deg(h * g.nx / (Rm * cl)); lat[3k] = mlat + rad2deg(h * g.ny / Rm)
    end
    x, y = isempty(crs) ? (lon, lat) :
           A5Grid.from_wgs84!(copy(lon), copy(lat), String(crs); what = "the boundary sides")
    xa = x[1:3:end]; ya = y[1:3:end]; xb = x[2:3:end]; yb = y[2:3:end]
    xm = 0.5 .* (xa .+ xb); ym = 0.5 .* (ya .+ yb)
    nx = Vector{Float64}(undef, n); ny = similar(nx)
    for (k, g) in enumerate(ghost_edges)
        if isempty(crs)
            nx[k], ny[k] = g.nx, g.ny                 # the local east/north frame
        else                                          # ⟂ the side, towards the probe
            sx, sy = xb[k] - xa[k], yb[k] - ya[k]
            l = max(hypot(sx, sy), floatmin(Float64))
            nx[k], ny[k] = sy / l, -sx / l
            nx[k] * (x[3k] - xm[k]) + ny[k] * (y[3k] - ym[k]) < 0.0 && (nx[k] = -nx[k]; ny[k] = -ny[k])
        end
    end
    return (; xa, ya, xb, yb, xm, ym, nx, ny,
              width = Float64[g.width for g in ghost_edges], crs = String(crs))
end

"""
    select_bci_edge(entry, geo) → (; sides, weights, n_hidden)

The boundary sides a cardinal .bci entry selects (indices into the ghost
edges, increasing), their weights (the length of the side's extent along the
entry's axis that lies inside the range: in the CRS's units — metres for a
projected CRS — or in metres on the sphere for lon/lat) and the number of
sides that face the direction in the range but are not on the domain's
outer edge (rule 3).
`geo` is `bci_side_geometry`'s. The rule: the comment above `bci_edge_range`.
"""
function select_bci_edge(e::BCIEntry, geo)
    dx, dy = _BCI_DIRECTIONS[e.boundary_type]
    ns = e.boundary_type in ('N', 'S')
    lo, hi = bci_edge_range(e)
    n = length(geo.xm)
    # along the axis (u) and along the direction (v)
    ua = ns ? geo.xa : geo.ya;  ub = ns ? geo.xb : geo.yb;  um = ns ? geo.xm : geo.ym
    v(x, y) = dx * x + dy * y
    # tolerances: a thousandth of a side (the sides' points come through a
    # coordinate transformation; an overlap or overhang that small is none)
    cand = Int[]; ovl = Float64[]
    for k in 1:n
        geo.nx[k] * dx + geo.ny[k] * dy >= _BCI_FACING_COS || continue
        a, b = minmax(ua[k], ub[k])
        b > a || continue
        ov  = min(b, hi) - max(a, lo)
        tol = 1e-3 * (b - a)
        (ov > tol || (hi - lo <= tol && a - tol <= lo <= b + tol)) || continue
        push!(cand, k); push!(ovl, clamp(ov, 0.0, b - a))
    end
    # rule 3: no boundary side beyond the midpoint (a side spanning its u, farther along v)
    sides = Int[]; weights = Float64[]
    for (c, k) in enumerate(cand)
        u0 = um[k]; v0 = v(geo.xm[k], geo.ym[k])
        tolv = 1e-3 * abs(ub[k] - ua[k])
        hidden = false
        for j in 1:n
            j == k && continue
            a, b = ua[j], ub[j]
            va, vb = v(geo.xa[j], geo.ya[j]), v(geo.xb[j], geo.yb[j])
            a > b && ((a, b, va, vb) = (b, a, vb, va))
            tolu = 1e-3 * (b - a)
            (a + tolu < u0 < b - tolu) || continue
            if va + (vb - va) * (u0 - a) / (b - a) > v0 + tolv
                hidden = true
                break
            end
        end
        hidden && continue
        push!(sides, k)
        # the overlap's length: in the CRS's units (m), or degrees to m on the sphere
        push!(weights, !isempty(geo.crs) ? ovl[c] :
                       deg2rad(ovl[c]) * A5Grid._EARTH_R * (ns ? cosd(geo.ym[k]) : 1.0))
    end
    return (; sides, weights, n_hidden = length(cand) - length(sides))
end

"""
    apply_bci_edge_entries!(ghost_edges, ghost_cell_bc, cells, bci_entries; crs = "", series = nothing)
        → Vector{Tuple{BCIEntry, NamedTuple}}

The cardinal (N/E/S/W) entries of a parsed .bci file: each selects boundary
sides (`select_bci_edge`; logged: the number of sides and cells, their
width, their extent) and sets their type — FREE: open (ZeroGradient, as a
point FREE entry); CLOSED: Closed; QFIX/QVAR: Closed (the inflow is the
flux through those sides; the caller adds it as sources in their cells,
from the returned (entry, selection) pairs). HFIX/HVAR (fixed or varying
water level) are not implemented: warned and skipped. An entry that selects
no side is warned, and so is one whose QFIX value does not parse or whose
QVAR series is not in `series` (the .bdy series, when given): those change
nothing. Later entries override earlier ones on a side they share.
`crs`: the --bc-epsg CRS ("EPSG:n"), "" for lon/lat.
"""
function apply_bci_edge_entries!(ghost_edges   :: AbstractVector,
                                 ghost_cell_bc :: AbstractVector,
                                 cells         :: AbstractVector,
                                 bci_entries   :: Vector{BCIEntry};
                                 crs           :: AbstractString = "",
                                 series        = nothing)
    inflows = Tuple{BCIEntry,NamedTuple}[]
    edge = [e for e in bci_entries if e.boundary_type in ('N', 'E', 'S', 'W')]
    isempty(edge) && return inflows
    if isempty(ghost_edges)
        @warn "BCI N/E/S/W entries: the domain has no boundary sides. Skipping them."
        return inflows
    end
    geo = bci_side_geometry(ghost_edges, cells; crs)
    frame = isempty(crs) ? "lon/lat" : crs
    for e in edge
        lo, hi = bci_edge_range(e)
        ax = e.boundary_type in ('N', 'S') ? "x" : "y"
        what = "BCI $(e.boundary_type) $(ax) $(lo)–$(hi) ($frame) $(e.bc_code)" *
               (isempty(e.bc_value) ? "" : " $(e.bc_value)")
        if e.bc_code in ("HFIX", "HVAR")
            @warn "$what: fixed or varying water levels (HFIX/HVAR) are not implemented " *
                  "(FloodA5's boundary types are static). Skipping."
            continue
        end
        if !(e.bc_code in ("FREE", "CLOSED", "QFIX", "QVAR"))
            @warn "$what: unknown boundary condition type '$(e.bc_code)'. Skipping."
            continue
        end
        if e.bc_code == "QFIX" && tryparse(Float64, e.bc_value) === nothing
            @warn "$what: cannot parse q '$(e.bc_value)' (m²/s per unit width). Skipping."
            continue
        end
        if e.bc_code == "QVAR" && series !== nothing && !haskey(series, e.bc_value)
            @warn "$what: series '$(e.bc_value)' not found. Skipping."
            continue
        end
        sel = select_bci_edge(e, geo)
        if isempty(sel.sides)
            @warn "$what selects no boundary side" *
                  (sel.n_hidden > 0 ? " on the domain's outer edge ($(sel.n_hidden) facing " *
                                      "$(e.boundary_type) in the range lie behind other parts of it)" :
                                      " (none faces $(e.boundary_type) within the range)") * ". Skipping."
            continue
        end
        ks = sel.sides
        ncell = length(unique(ghost_edges[k].cell_index for k in ks))
        xs = vcat(geo.xa[ks], geo.xb[ks]); ys = vcat(geo.ya[ks], geo.yb[ks])
        rd(v) = round(v; sigdigits = 9)
        @info "$what: $(length(ks)) sides of $ncell cells, width $(round(sum(geo.width[ks]); sigdigits = 6)) m " *
              "($(round(sum(sel.weights); sigdigits = 6)) m along $ax in the range), " *
              "x $(rd(minimum(xs)))–$(rd(maximum(xs))), y $(rd(minimum(ys)))–$(rd(maximum(ys)))" *
              (sel.n_hidden > 0 ? "; $(sel.n_hidden) more facing $(e.boundary_type) not on the outer edge" : "")
        bc = e.bc_code == "FREE" ? ZeroGradient : Closed
        for k in ks
            ghost_cell_bc[k] = bc
        end
        e.bc_code in ("QFIX", "QVAR") && push!(inflows, (e, sel))
    end
    return inflows
end

"""
    bci_edge_cell_widths(ghost_edges, sel) → (cells, widths)

An edge selection's weights summed per cell (cells increasing): the width
(m) by which a QFIX/QVAR value per unit width (m²/s) becomes the cell's
inflow (m³/s).
"""
function bci_edge_cell_widths(ghost_edges::AbstractVector, sel)
    w = Dict{Int,Float64}()
    for (k, wk) in zip(sel.sides, sel.weights)
        i = ghost_edges[k].cell_index
        w[i] = get(w, i, 0.0) + wk
    end
    cs = sort!(collect(keys(w)))
    return cs, Float64[w[i] for i in cs]
end

# ---------------------------------------------------------------------------
# Apply .bci FREE point entries to ghost_cell_bc
# ---------------------------------------------------------------------------

"""
    apply_bci_free_entries!(ghost_edges, ghost_cell_bc, cells, bci_entries)

For each FREE point (P) entry in a parsed .bci file, open the boundary ghost
edge of the boundary cell nearest to it (ZeroGradient). Called after
_build_ghost_edges when a --inflow-bci file is loaded; the points in lon/lat.

N/E/S/W entries are `apply_bci_edge_entries!`'s (skipped here). F (internal
free boundary) entries are logged as unsupported.
"""
function apply_bci_free_entries!(ghost_edges   :: AbstractVector,
                                  ghost_cell_bc :: AbstractVector,
                                  cells         :: AbstractVector,       # A5Cells or a MeshData's cells
                                  bci_entries   :: Vector{BCIEntry})
    warned_F        = false

    for entry in bci_entries
        entry.boundary_type in ('N', 'E', 'S', 'W') && continue   # apply_bci_edge_entries!

        if entry.boundary_type == 'F'
            if !warned_F
                @warn "BCI file contains 'F' (internal free boundary) entries. " *
                      "This boundary type is not yet supported in FloodA5 " *
                      "(no direct equivalent to the LISFLOOD-FP SGC internal boundary). " *
                      "These entries will be ignored. See PROJECT_STATE.md for " *
                      "planned reconsideration."
                warned_F = true
            end
            continue
        end

        # P entries: only FREE bc_code applies here; QVAR/QFIX handled elsewhere
        entry.bc_code != "FREE" && continue

        # Find the nearest boundary ghost edge to this point
        best_ge_idx = 0
        best_d      = Inf
        for (ge_idx, ge) in enumerate(ghost_edges)
            ci = ge.cell_index
            d  = A5Grid._haversine_m(entry.x1, entry.y1,
                                      cells[ci].center_lon, cells[ci].center_lat)
            d < best_d && (best_d = d; best_ge_idx = ge_idx)
        end

        best_ge_idx == 0 && continue
        best_d > 5000.0 && @warn "BCI FREE entry at ($(entry.x1), $(entry.y1)) " *
                                  "nearest boundary cell is $(round(best_d/1000, digits=1)) km away."

        ghost_cell_bc[best_ge_idx] = ZeroGradient
    end
end
