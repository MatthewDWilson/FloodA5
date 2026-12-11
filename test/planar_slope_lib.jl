# test/planar_slope_lib.jl — a CI-sized planar slope on any mesh (Paper 1 N3:
# flow across a change of resolution). A bed falling eastwards at `slope`, a
# point inflow Q near the western edge, a dry start, every boundary closed;
# after `t_end` the plume should run due east and be symmetric about the
# source's latitude, whatever the mesh does on the way.
#
# Requires FloodModel.jl to be included already (FLOODMODEL_INCLUDE_ONLY).

using Statistics, Logging

"""
    planar_slope(mesh; slope = 1e-2, Q = 2.0, t_end = 3600.0, n = 0.03,
                 scheme = :recommended, options = (;), courant = 0.7, src_frac = 0.2)
        → NamedTuple

`direction` (degrees from east: the volume-weighted centroid of the water
seen from the source), `flow_direction` (degrees: the volume-weighted mean of
the cell discharge vectors), `asymmetry` ((V_north − V_south)/V about the
source's y), `length` (m, the centroid's distance from the source), `volume`
(m³, stored) and `inflow` (m³, added), `n_wet`. The source is the cell
nearest the point `src_frac` of the way across from the western edge, on the
centre line; the inflow is added before each step (`--source-order pre`).
"""
function planar_slope(mesh; slope::Real = 1e-2, Q::Real = 2.0, t_end::Real = 3600.0, n::Real = 0.03,
                      scheme::Symbol = :recommended, options = NamedTuple(), courant::Real = 0.7,
                      src_frac::Real = 0.2)
    R = A5Grid._EARTH_R
    lon = [c.center_lon for c in mesh.cells]; lat = [c.center_lat for c in mesh.cells]
    lon0, lat0 = mean(lon), mean(lat)
    x = deg2rad.(lon .- lon0) .* R .* cosd(lat0); y = deg2rad.(lat .- lat0) .* R
    old = get(mesh.static_vars, "elevation", nothing)
    mesh.static_vars["elevation"] = 5.0 .- slope .* x
    st = try
        with_logger(SimpleLogger(stderr, Logging.Error)) do
            initialise_flow_model(mesh, StandardFlow(); merge(scheme_options(scheme, :standard), options)...)
        end
    finally
        old === nothing ? delete!(mesh.static_vars, "elevation") : (mesh.static_vars["elevation"] = old)
    end
    for k in eachindex(st.ghost_cell_bc); st.ghost_cell_bc[k] = Closed; end
    fill!(st.manning_n, n)
    xs_target = minimum(x) + src_frac * (maximum(x) - minimum(x))
    src = argmin(@. hypot(x - xs_target, y))
    xs, ys = x[src], y[src]
    t = 0.0; added = 0.0
    while t < t_end - 1e-9
        dt = min(_cfl_dt(st, StandardFlow(); courant = Float64(courant)), 30.0, t_end - t)
        st.volume[src] += Q * dt; added += Q * dt
        st.water_depth[src] = st.volume[src] / st.cell_area[src]
        with_logger(() -> step_standard!(st, dt), SimpleLogger(stderr, Logging.Error))
        t += dt
    end
    V = st.volume; Vt = sum(V)
    cx = sum(V .* x) / Vt; cy = sum(V .* y) / Vt
    vn = sum(V[y .> ys]); vs = sum(V[y .< ys])
    fu = sum(V .* st.qvec_u); fv = sum(V .* st.qvec_v)
    return (direction = atand(cy - ys, cx - xs), flow_direction = atand(fv, fu),
            asymmetry = (vn - vs) / Vt, length = hypot(cx - xs, cy - ys),
            volume = Vt, inflow = added, n_wet = count(>(1e-3), V ./ st.cell_area))
end
