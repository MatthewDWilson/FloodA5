# test/planar_front_lib.jl — the planar-front harness (Paper 1 test N2):
# Hunter et al. (2005)'s wave over a flat plane (Bates et al. 2010, Test 1)
# at any angle on any mesh, with the solver's own step.
#
# The analytic solution (analysis/front.jl, `FA.planar_front_depth`) is
# imposed at t₀ everywhere and, after every step, on a frame of cells along
# the whole domain edge (`frame_layers` layers, ≥ the diamond stencil):
# their volumes are set to the analytic depth, and every face touching the
# frame gets the analytic stored discharge u h_f (ê_α · n̂) — in FloodA5's
# convention flux > 0 is cell_j → cell_i, n̂ points i → j, so the stored value
# is −u h_f (ê_α · n̂), h_f the analytic depth at the midpoint of the centres.
# The cell discharge vectors are then rebuilt from the stored discharges
# (`_reconstruct_qvec!`, the step's own Phase F). The metrics
# (`FA.front_metrics`) are taken only on the cells inside the frame. No solver
# code changes; the frame replaces boundary conditions.
#
# Requires FloodModel.jl and analysis/FloodA5Analysis.jl (as `FA`) to be
# included already.

using Statistics, Logging

"x, y (m) of the cell centres about the mesh's mean centre (the diamond table's frame)."
function _pf_xy(st)
    R = A5Grid._EARTH_R; lon0 = mean(st.cell_lons); lat0 = mean(st.cell_lats)
    return deg2rad.(st.cell_lons .- lon0) .* R .* cosd(lat0), deg2rad.(st.cell_lats .- lat0) .* R
end

"The cells within `layers` face-neighbour steps of the domain boundary (boundary cells are layer 1)."
function frame_cells(st, layers::Int)
    fr = copy(st.boundary_mask); E = st.edges
    for _ in 2:layers
        nxt = copy(fr)
        for e in 1:E.n_edges
            a, b = E.cell_i[e], E.cell_j[e]
            (fr[a] || fr[b]) && (nxt[a] = true; nxt[b] = true)
        end
        fr = nxt
    end
    return fr
end

"""
    planar_front(mesh; alpha_deg = 0, n = 0.03, u = 1.0, scheme = :recommended,
                 options = (;), courant = 0.7, frame_layers = 3, h_front = 0.01,
                 t0 = nothing, t_end = nothing, n_samples = 4) → NamedTuple

Runs the planar front from `t0` to `t_end` (s; by default the times when the
front is at 1/4 and 3/4 of the domain along the direction of travel, x′ = 0 at
its upstream corner). `options` are merged over `scheme_options(scheme, :standard)`
(e.g. `(friction_model = :component,)`). Returns `samples` (one
`FA.front_metrics` NamedTuple per sample time, with `t`), `n_cells`,
`n_interior`, `h` (√ mean cell area, m), `steps`, and the final depths `depth`
with the `interior` mask and centres `x`, `y` (m).
"""
function planar_front(mesh; alpha_deg::Real = 0.0, n::Real = 0.03, u::Real = 1.0,
                      scheme::Symbol = :recommended, options = NamedTuple(), courant::Real = 0.7,
                      frame_layers::Int = 3, h_front::Real = 0.01,
                      t0 = nothing, t_end = nothing, n_samples::Int = 4)
    old = get(mesh.static_vars, "elevation", nothing)
    mesh.static_vars["elevation"] = zeros(length(mesh.cells))
    st = try
        with_logger(SimpleLogger(stderr, Logging.Error)) do
            initialise_flow_model(mesh, StandardFlow(); merge(scheme_options(scheme, :standard), options)...)
        end
    finally
        old === nothing ? delete!(mesh.static_vars, "elevation") : (mesh.static_vars["elevation"] = old)
    end
    for k in eachindex(st.ghost_cell_bc); st.ghost_cell_bc[k] = Closed; end
    fill!(st.manning_n, n)
    E = st.edges; ne = E.n_edges
    x, y = _pf_xy(st)
    ca, sa = cosd(alpha_deg), sind(alpha_deg)
    xp_raw = x .* ca .+ y .* sa
    xp0 = minimum(xp_raw); D = maximum(xp_raw) - xp0
    xp = xp_raw .- xp0
    ta = t0 === nothing ? 0.25 * D / u : Float64(t0)
    tb = t_end === nothing ? 0.75 * D / u : Float64(t_end)
    frame = frame_cells(st, frame_layers)
    fface = [frame[E.cell_i[e]] || frame[E.cell_j[e]] for e in 1:ne]
    xpm = [0.5 * (xp[E.cell_i[e]] + xp[E.cell_j[e]]) for e in 1:ne]
    endot = [ca * E.nf_x[e] + sa * E.nf_y[e] for e in 1:ne]
    hx(ξ, t) = FA.planar_front_depth(ξ, t; n, u)
    function impose!(t, cells, faces)
        for i in eachindex(st.volume)
            cells[i] || continue
            d = hx(xp[i], t)
            st.water_depth[i] = d; st.volume[i] = d * st.cell_area[i]
        end
        for e in 1:ne
            faces[e] || continue
            E.flux[e] = -u * hx(xpm[e], t) * endot[e]
        end
        _reconstruct_qvec!(st, false)
    end
    impose!(ta, trues(length(st.volume)), trues(ne))
    interior = .!frame
    times = collect(range(ta, tb; length = n_samples + 1))[2:end]
    samples = NamedTuple[]
    t = ta; steps = 0; k = 1
    while k <= length(times)
        dt = min(_cfl_dt(st, StandardFlow(); courant = Float64(courant)), times[k] - t)
        with_logger(() -> step_standard!(st, dt), SimpleLogger(stderr, Logging.Error))
        t = abs(t + dt - times[k]) < 1e-9 ? times[k] : t + dt
        steps += 1
        impose!(t, frame, fface)
        if t == times[k]
            h = st.volume ./ st.cell_area
            m = FA.front_metrics(x, y, h, st.cell_area, interior, view(E.cell_i, 1:ne), view(E.cell_j, 1:ne);
                                 alpha_deg, t, n, u, h_front, xp0)
            push!(samples, merge((t = t,), m)); k += 1
        end
    end
    return (samples = samples, n_cells = length(st.volume), n_interior = count(interior),
            h = sqrt(mean(st.cell_area)), steps = steps, depth = st.volume ./ st.cell_area,
            interior = interior, x = x, y = y)
end
