# boundaryinputs/start_depth.jl — the initial water depth from a raster (--start-depth)
#
# The run starts from the water a depth raster holds instead of a dry domain:
# each cell's volume is V_i = Σ_p d_p·|cell_i ∩ pixel_p| (m³, areas in the
# raster's CRS; A5Grid.raster_cell_weights), so the start volume is what the
# raster holds over the mesh, the same on any mesh that covers the same
# ground. Volume is the state; the depth follows from it as in a step
# (standard flow and SWE: V/A; SGS: the cell's level–volume table). Included
# by FloodModel.jl after the flow state and the volume helpers.

"""
    start_depth_volumes(mesh, path; epsg = nothing) → NamedTuple

Map a depth raster (m; GeoTIFF, ESRI ASCII grid, … — anything GDAL opens) to
cell volumes (m³) on `mesh`: `volume[i]` = Σ_p d_p·|cell_i ∩ pixel_p|.
Nodata, non-finite and negative depths count as 0. `epsg` gives the raster's
CRS (required when the file has none). Returns `volume`, `vol_raster` (what
the whole raster holds, m³), `vol_mesh` (Σ volume: what it holds over the
mesh), `n_negative` (negative pixels set to 0), `n_entries` (weights) and
`seconds` (the mapping's wall time).
"""
function start_depth_volumes(mesh::AnyMesh, path::AbstractString; epsg::Union{Integer,Nothing} = nothing)
    t0 = time()
    r = load_raster(path; epsg)
    band = r.band
    n_neg = 0
    @inbounds for k in eachindex(band)
        v = band[k]
        if !(isfinite(v) && !(isfinite(r.nodata_val) && v == r.nodata_val))
            band[k] = 0.0
        elseif v < 0
            band[k] = 0.0; n_neg += 1
        end
    end
    W = raster_cell_weights(mesh, r.gt, r.nx, r.ny, r.proj)
    vol = cell_integrals(W, band)
    vol_raster = raster_integral(W, band)
    return (volume = vol, vol_raster = vol_raster, vol_mesh = sum(vol), n_negative = n_neg,
            n_entries = length(W.w), seconds = time() - t0)
end

"""
    apply_start_depth!(state, mesh, method, path; epsg = nothing) → NamedTuple

Set the initial state from a depth raster (`start_depth_volumes`): the
cells' volumes, and their depths from them (standard flow and SWE: V/A; SGS:
the level–volume table); discharges and momentum stay zero. Cells that
cannot hold water — NaN elevation (SGS: no table), zero area — stay dry, and
the volume the raster puts on them is reported (`vol_dropped`). `state` must
be freshly initialised (dry), and `mesh` the mesh it was built on (same cell
order). Returns the report of `start_depth_volumes` plus `vol_dropped`,
`n_dropped` (cells), `vol_initial` (Σ state.volume) and `n_wet` (cells with
water).
"""
function apply_start_depth!(state::FlowState, mesh::AnyMesh, method::FlowMethod, path::AbstractString;
                            epsg::Union{Integer,Nothing} = nothing)
    n = length(state.volume)
    length(mesh.cells) == n || throw(DimensionMismatch("mesh and state differ in cell count"))
    all(iszero, state.volume) || throw(ArgumentError("apply_start_depth!: the state already holds water"))
    m = start_depth_volumes(mesh, path; epsg)
    V = m.volume
    vol_dropped = 0.0; n_dropped = 0
    for i in 1:n
        V[i] > 0 || continue
        inert = isnan(state.elevation[i]) || !(state.cell_area[i] > 0) ||
                (method isa SGSFlow && isnan(state.sgs_tables[i].z_min))
        if inert
            vol_dropped += V[i]; n_dropped += 1; V[i] = 0.0
        end
    end
    # volume is the state; the depth from it as the step helpers do (volume = 0 + V exactly)
    method isa SGSFlow ? _apply_dV_sgs!(state, V) : _apply_dV_standard!(state, V)
    vol_initial = sum(state.volume)
    r = merge(m, (vol_dropped = vol_dropped, n_dropped = n_dropped, vol_initial = vol_initial,
                  n_wet = count(>(0.0), state.volume)))
    @info "Start depth: $(basename(path)) → $(r.n_wet) wet cells, $(round(vol_initial, sigdigits = 7)) m³ " *
          "(raster $(round(r.vol_raster, sigdigits = 7)) m³; outside the mesh " *
          "$(round(r.vol_raster - r.vol_mesh, sigdigits = 4)) m³; on cells that cannot hold water " *
          "$(round(vol_dropped, sigdigits = 4)) m³ in $n_dropped cells) in $(round(r.seconds, digits = 2)) s"
    r.n_negative > 0 && @warn "Start depth: $(r.n_negative) negative pixel(s) set to 0"
    return r
end
