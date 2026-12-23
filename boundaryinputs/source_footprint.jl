# boundaryinputs/source_footprint.jl
# ----------------------------------
# The cells a point source's water enters: its footprint (--source-spread N,
# --source-area LABEL=GEOJSON). A point inflow added to one small cell has to
# leave that cell through its few sides within the step; the footprint shares
# it over several cells, in proportion to their areas (USER_GUIDE §4.4).

"""
    source_footprint(mesh, state, lon, lat; spread = 1, area = nothing, sgs = false)
        → (cells::Vector{Int}, weights::Vector{Float64})

The cells a point source at (`lon`, `lat`) enters and the share of its
discharge each takes (by cell area; the shares sum to 1).

- `area` (a GeoJSON Polygon, MultiPolygon, Feature or FeatureCollection, as
  text or a file path; coordinates longitude, latitude in WGS 84): the cells
  whose centres lie inside it. An area with no active cell inside is an error.
- otherwise the `spread` cells nearest the point (by centre, as
  `_find_nearest_cell`), inert cells (`cell_inert`) left out. `spread = 1`
  is the nearest cell, inert or not, as before the option: weights `[1.0]`.
"""
function source_footprint(mesh, state::FlowState, lon::Float64, lat::Float64;
                          spread::Int = 1, area = nothing, sgs::Bool = false)
    spread >= 1 || throw(ArgumentError("--source-spread must be ≥ 1 (got $spread)"))
    if area !== nothing
        geom = A5Grid._aoi_geometry(JSON3.read(A5Grid.load_aoi(String(area)), Dict))
        cells = [i for (i, c) in enumerate(mesh.cells)
                 if !cell_inert(state, i, sgs) && A5Grid._point_in_geometry(c.center_lon, c.center_lat, geom)]
        isempty(cells) && throw(ArgumentError("source area: no active cell has its centre inside the polygon"))
    elseif spread == 1
        return [_find_nearest_cell(mesh, lon, lat)[1]], [1.0]
    else
        c2 = cosd(lat)^2
        d2 = [(c.center_lon - lon)^2 * c2 + (c.center_lat - lat)^2 for c in mesh.cells]
        cells = Int[]
        for i in sortperm(d2)
            cell_inert(state, i, sgs) && continue
            push!(cells, i)
            length(cells) == spread && break
        end
        isempty(cells) && throw(ArgumentError("source footprint: the mesh has no active cell"))
    end
    a = state.cell_area[cells]
    return cells, a ./ sum(a)
end

"""
    footprint_perimeter(state, cells) → Float64

The length (m) of the faces between the footprint `cells` and the cells
around them: the width through which the source's water leaves it.
"""
function footprint_perimeter(state::FlowState, cells::AbstractVector{Int})
    inside = falses(length(state.cell_area)); inside[cells] .= true
    e = state.edges
    return sum((e.width[k] for k in 1:e.n_edges if inside[e.cell_i[k]] != inside[e.cell_j[k]]); init = 0.0)
end

"""
    froude_depth(Q, P) → Float64

The depth (m) at which a discharge `Q` (m³/s) passes through faces `P` m
wide at the Froude limit of the face fluxes (`FROUDE_LIMIT`):
q = Fr √g h^{3/2}. A footprint shallower than this cannot pass `Q`, and the
water piles up in it; Inf when `P` is 0.
"""
froude_depth(Q::Real, P::Real) = P > 0 ? (Q / (FROUDE_LIMIT * sqrt(9.81) * P))^(2 / 3) : Inf

"""
    log_source_footprint(state, label, cells, Qpeak; spread, area) → nothing

Log a source's footprint, and warn (`--source-spread`, `--source-area`) when
one cell takes a strong source: the depth it needs at the Froude limit to
pass the peak discharge exceeds `SOURCE_DEPTH_WARN`.
"""
function log_source_footprint(state::FlowState, label::AbstractString, cells, Qpeak::Real;
                              spread::Int = 1, area = nothing)
    A = sum(state.cell_area[cells]); P = footprint_perimeter(state, cells)
    h = froude_depth(Qpeak, P)
    length(cells) > 1 &&
        @info "  source '$label': $(length(cells)) cells ($(area === nothing ? "--source-spread $spread" : "--source-area")), " *
              "$(round(A; sigdigits = 4)) m², faces around them $(round(P; sigdigits = 4)) m"
    if h > SOURCE_DEPTH_WARN[]
        @warn "source '$label': $(round(Qpeak; sigdigits = 4)) m³/s through $(round(P; sigdigits = 4)) m of faces needs " *
              "$(round(h; sigdigits = 3)) m of depth at the Froude limit ($(FROUDE_LIMIT)) in its " *
              "$(length(cells) == 1 ? "cell" : "$(length(cells)) cells"); the water piles up there. " *
              "Share it over more cells: --source-spread N, or --source-area '$label=POLYGON' (USER_GUIDE §4.4)."
    end
    return nothing
end

"The depth (m) at the Froude limit above which `log_source_footprint` warns."
const SOURCE_DEPTH_WARN = Ref(1.0)
