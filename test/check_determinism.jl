# test/check_determinism.jl
# -------------------------
# Thread-count determinism check (WP0, 2026-10).
#
# Runs a short fixed point-source simulation on an in-process Cartesian mesh
# for several solver configurations and prints one fingerprint line per
# configuration (a hash of the final volume and momentum arrays). Run it with
# different thread counts and compare the output: the lines must be
# IDENTICAL. Before the WP0 race fix, the edge-momentum (Q-centred)
# configurations were not deterministic across thread counts.
#
#   FLOODA5_NO_VIS=1 julia --project=. -t 1 test/check_determinism.jl > det_t1.txt
#   FLOODA5_NO_VIS=1 julia --project=. -t 4 test/check_determinism.jl > det_t4.txt
#   diff det_t1.txt det_t4.txt        # (PowerShell: Compare-Object (gc det_t1.txt) (gc det_t4.txt))
#
# Only lines starting with "FINGERPRINT" are meant for comparison (log lines
# also go to stderr).

ENV["FLOODMODEL_INCLUDE_ONLY"] = "1"
include(joinpath(@__DIR__, "..", "FloodModel.jl"))
ENV["FLOODMODEL_INCLUDE_ONLY"] = ""

using Logging

function _det_case(; nsteps::Int = 300, kwargs...)
    R    = A5Grid._EARTH_R
    dx   = 20.0
    dd   = rad2deg(dx / R)
    nrc  = 41
    mesh = generate_cartesian_mesh_bounds(0.0, 0.0, (nrc - 0.5) * dd, (nrc - 0.5) * dd,
                                          dx; lat_ref = 0.0)
    n = length(mesh.cells)
    # Gentle tilted bed with a small deterministic roughness pattern, so the
    # flow is genuinely 2-D and touches every code path.
    mesh.static_vars["elevation"] =
        [0.001 * (mesh.cells[i].center_lon / dd) * dx + 0.002 * sin(1.3 * i) for i in 1:n]
    state = initialise_flow_model(mesh, StandardFlow(); kwargs...)
    for k in eachindex(state.ghost_cell_bc)
        state.ghost_cell_bc[k] = Closed
    end
    src = div(n, 2) + 1                       # centre cell
    for _ in 1:nsteps
        dt = 0.5
        state.volume[src] += 2.0 * dt         # 2 m³/s
        for i in 1:n
            state.water_depth[i] = state.volume[i] / state.cell_area[i]
        end
        step_standard!(state, dt)
    end
    return hash((state.volume, state.edges.flux, state.qvec_u, state.qvec_v))
end

configs = [
    ("edge_theta0.9",        (;)),
    ("edge_theta1.0",        (; q_centre_theta = 1.0)),
    ("qc_consistent",        (; q_centre_mode = :consistent)),
    ("wlsq_edge",            (; gradient_correction = true)),
    ("diamond_cell",         (; gradient_correction = true, face_flux_method = :diamond,
                                momentum_model = :cell)),
    # WP1: vector friction runs the threaded Phase F reconstruction every step
    ("vector_edge",          (; friction_model = :vector)),
    ("vector_diamond_cell",  (; friction_model = :vector, gradient_correction = true,
                                face_flux_method = :diamond, momentum_model = :cell)),
    # WP2: blend momentum, positivity limiter (serial donor scaling in Phase B)
    ("wp2_blend_positivity", (; friction_model = :vector, momentum_model = :blend,
                                limiter = :positivity, gradient_correction = true,
                                face_flux_method = :diamond)),
    # D4: η filter (threaded per-cell residual fit, per-edge exchange, CSR gathers)
    ("d4_eta_filter",        (; friction_model = :vector, limiter = :positivity,
                                gradient_correction = true, face_flux_method = :diamond_wetdry,
                                q_centre_theta = 1.0, eta_filter = 0.05)),
    # D6′: divergence-free momentum damping (threaded per-edge / per-vertex passes)
    ("d6_momentum_damping",  (; friction_model = :vector, limiter = :positivity,
                                gradient_correction = true, face_flux_method = :diamond_wetdry,
                                q_centre_theta = 1.0, eta_filter = 0.05, momentum_damping = 0.2)),
]

# R1: the shallow-water reference solver (threaded face/cell passes, RK2)
function _det_swe(; nsteps::Int = 300, kwargs...)
    R = A5Grid._EARTH_R; dx = 20.0; dd = rad2deg(dx / R); nrc = 41
    mesh = generate_cartesian_mesh_bounds(0.0, 0.0, (nrc - 0.5) * dd, (nrc - 0.5) * dd, dx; lat_ref = 0.0)
    n = length(mesh.cells)
    mesh.static_vars["elevation"] =
        [0.001 * (mesh.cells[i].center_lon / dd) * dx + 0.002 * sin(1.3 * i) for i in 1:n]
    state = initialise_flow_model(mesh, SWEFlow(); kwargs...)
    fill!(state.ghost_cell_bc, Closed)
    src = div(n, 2) + 1
    for _ in 1:nsteps
        state.volume[src] += 2.0 * 0.5
        step_swe!(state, 0.5)
    end
    return hash((state.volume, state.qvec_u, state.qvec_v))
end

# Whole runs through the time loop (run_simulation!: adaptive Δt, the
# source-aware bound, sources mid and pre, the divergence guard's tests): a
# sloping bed half under water, an injection upslope, rain, open sides
function _det_run(method, source_order::Symbol)
    R = A5Grid._EARTH_R; dx = 25.0; dd = rad2deg(dx / R); nrc = 31
    mesh = generate_cartesian_mesh_bounds(0.0, 0.0, (nrc - 0.5) * dd, (nrc - 0.5) * dd, dx; lat_ref = 0.0)
    x = [c.center_lon for c in mesh.cells]; y = [c.center_lat for c in mesh.cells]
    xm = (x .- minimum(x)) ./ (maximum(x) - minimum(x)); ym = (y .- minimum(y)) ./ (maximum(y) - minimum(y))
    mesh.static_vars["elevation"] = 2.0 .* (1 .- xm) .+ 0.5 .* exp.(-((xm .- 0.4) .^ 2 .+ (ym .- 0.5) .^ 2) ./ 0.01)
    kw = method isa SWEFlow ? (;) : scheme_options(:recommended, method isa SGSFlow ? :sgs : :standard)
    s = initialise_flow_model(mesh, method isa SGSFlow ? StandardFlow() : method; manning_n = 0.03, kw...)
    fill!(s.ghost_cell_bc, ZeroGradient)
    s.volume .= max.(1.0 .- s.elevation, 0.0) .* s.cell_area
    s.water_depth .= s.volume ./ s.cell_area
    if method isa SGSFlow                    # synthetic prismatic tables
        nb = 8; nsl = s.max_neighbours
        s.sgs_tables = [begin
            z = s.elevation[i]; A = s.cell_area[i]; eb = collect(range(z, z + 2.0; length = nb))
            SGSTable(eb, A .* (eb .- z) .* (1 .+ 0.1 .* (eb .- z)), fill(A, nb), A, z, z + 2.0,
                     repeat(10.0 .* (eb .- z) .+ 0.5, 1, nsl), repeat(10.0 .+ 2.0 .* (eb .- z), 1, nsl))
        end for i in eachindex(s.cell_ids)]
    end
    k = argmin(abs.(xm .- 0.8) .+ abs.(ym .- 0.5))
    src = InjectionPoint(k, s.cell_ids[k], 5.0, mesh.cells[k].center_lon, mesh.cells[k].center_lat)
    run_simulation!(s, mesh, 300.0, 10.0, nothing, :none, SimOutput(); method, rainfall_rate = 20e-3 / 3600,
                    all_sources = AbstractSource[src], source_order)
    return hash((s.volume, s.water_depth, s.qvec_u, s.qvec_v, s.edges.flux, s.edges.flux_Q, s.vol_removed))
end

with_logger(ConsoleLogger(stderr, Logging.Warn)) do
    for (label, kw) in configs
        h = _det_case(; kw...)
        println("FINGERPRINT $label $(string(h, base = 16))")
    end
    for (label, kw) in (("r1_swe_order2", (;)), ("r1_swe_order1_visc", (; swe_order = 1, swe_viscosity = 1.0)))
        h = _det_swe(; kw...)
        println("FINGERPRINT $label $(string(h, base = 16))")
    end
    for (label, method) in (("standard", StandardFlow()), ("sgs", SGSFlow()), ("swe", SWEFlow())),
            order in (:mid, :pre)
        h = _det_run(method, order)
        println("FINGERPRINT run_$(label)_$order $(string(h, base = 16))")
    end
end
println(stderr, "threads = $(Threads.nthreads())")
