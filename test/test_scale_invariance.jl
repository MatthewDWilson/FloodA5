# test/test_scale_invariance.jl
# -----------------------------
# Small cells (finding F1, 0.9.10). Until 0.9.10 the model had fixed one-metre
# guards (cells under 1 m² skipped or floored, centre distances floored at 1 m,
# diamonds under 1 m² dropped), so a mesh of sub-metre cells lost mass and gave
# wrong depths. A frictionless dam break depends only on x/t: the same mesh
# shrunk by a factor s, run with steps s·Δt, must give the same depths.
#
#   S1  face fluxes without the diamond (WLSQ gradient correction): shrunk
#       ×1/40 and ×1/400 (cells ≈ 0.4 m² and 40 cm²), depths match the 40 m
#       run to round-off, mass is conserved, depth = V/A
#   S2  recommended (diamond face fluxes): ×1/40 matches to 2e-4 m; ×1/400 runs
#       with exact mass
#
# Fixed scales that remain (open, F1 in the paper notes; changing them moves
# results on the case meshes): the diamond vertex table places vertices at
# their keys, rounded to 1e-9° (≈ 0.1 mm; relative error ~1e-4 at 10 cm
# cells); the cell-vector momentum weights floor face widths at 1 m
# (`_build_mom_weights!`; vector friction — component friction here); a ghost
# side under 1 m takes the cell's mean face width (`_build_ghost_edges`: ℓ and
# so Δt on cells with such sides).
#
#   FLOODA5_NO_VIS=1 julia --project=. test/test_scale_invariance.jl

ENV["FLOODMODEL_INCLUDE_ONLY"] = "1"
include(joinpath(@__DIR__, "..", "FloodModel.jl"))
ENV["FLOODMODEL_INCLUDE_ONLY"] = ""

using Test, Logging

const GEN = joinpath(@__DIR__, "..", "mesh", "mesh_families.py")
_quiet(f) = with_logger(f, SimpleLogger(stderr, Logging.Warn))

A5Grid._find_python()
const MESH40 = let out = joinpath(mktempdir(), "tri.parquet")
    run(pipeline(Cmd([A5Grid.PYTHON_CMD[], GEN, "tri-delaunay", "--dx", "40", "--jitter", "0.3",
                      "--lloyd", "5", "--bbox", "0.0,0.0,0.012,0.003", "--out", out]); stdout = devnull))
    _quiet(() -> load_mesh_geoparquet(out))
end

# The mesh shrunk by s about (0, 0): lon/lat × s (the bbox is at the equator)
function _shrunk(mesh, s)
    m = deepcopy(mesh)
    m.cells = [A5Grid.A5Cell(c.id, c.resolution, s * c.center_lon, s * c.center_lat,
                             [s .* v for v in c.boundary], c.elevation) for c in mesh.cells]
    return m
end

function _dambreak(mesh, s; face_flux_method = :diamond_wetdry)
    so = scheme_options(:recommended, :standard)
    mesh.static_vars["elevation"] = zeros(length(mesh.cells))
    st = _quiet() do
        initialise_flow_model(mesh, StandardFlow(); manning_n = 0.0,
            gradient_correction = so.gradient_correction, face_flux_method = face_flux_method,
            friction_model = :component, limiter = so.limiter, cfl_mode = so.cfl_mode,
            momentum_model = so.momentum_model, q_centre_mode = so.q_centre_mode,
            q_centre_theta = so.q_centre_theta, eta_filter = so.eta_filter,
            momentum_damping = so.momentum_damping, momentum_damping_scale = so.momentum_damping_scale,
            open_boundary = so.open_boundary)
    end
    for k in eachindex(st.ghost_cell_bc); st.ghost_cell_bc[k] = Closed; end
    xdam = s * deg2rad(0.006) * A5Grid._EARTH_R
    for (i, c) in enumerate(mesh.cells)
        h = deg2rad(c.center_lon) * A5Grid._EARTH_R < xdam ? 10.0 : 5.0
        st.water_depth[i] = h; st.volume[i] = h * st.cell_area[i]
    end
    return st
end

const NSTEPS = 40

function _run!(st, dts)
    _quiet() do
        for dt in dts; step_standard!(st, dt); end
    end
    return st
end

function _reference(ff)
    st = _dambreak(deepcopy(MESH40), 1.0; face_flux_method = ff)
    v0 = sum(st.volume); dts = Float64[]
    _quiet() do
        for _ in 1:NSTEPS
            dt = _cfl_dt(st, StandardFlow(); courant = 0.7)
            push!(dts, dt); step_standard!(st, dt)
        end
    end
    return (h = copy(st.water_depth), dts = dts, mass = sum(st.volume) / v0 - 1)
end

function _checks(st, v0, s)
    @test minimum(st.cell_area) < (s > 1e-2 ? 1.0 : 0.01)
    @test abs(sum(st.volume) / v0 - 1) < 1e-13
    @test maximum(abs.(st.water_depth .- st.volume ./ st.cell_area)) < 1e-12
    @test all(isfinite, st.water_depth) && maximum(st.water_depth) < 11.0
    @test maximum(abs.(st.vel_u)) > 1.0                           # the flow moves
end

# The first CFL step scales with the mesh (to 10%: ghost sides under 1 m, see the header)
_dt1_ok(st, ref, s) = isapprox(_cfl_dt(st, StandardFlow(); courant = 0.7), s * ref.dts[1]; rtol = 0.1)

@testset "S1 — WLSQ face fluxes, shrunk ×$s" for s in (1 / 40, 1 / 400)
    ref = _reference(:legacy)
    @test abs(ref.mass) < 1e-13
    st = _dambreak(_shrunk(MESH40, s), s; face_flux_method = :legacy)
    @test _dt1_ok(st, ref, s)
    v0 = sum(st.volume)
    _run!(st, s .* ref.dts)
    @test maximum(abs.(st.water_depth .- ref.h)) < 1e-7
    _checks(st, v0, s)
end

@testset "S2 — recommended (diamond), shrunk ×$s" for s in (1 / 40, 1 / 400)
    ref = _reference(:diamond_wetdry)
    st = _dambreak(_shrunk(MESH40, s), s)
    @test _dt1_ok(st, ref, s)
    v0 = sum(st.volume)
    _run!(st, s .* ref.dts)
    s > 1e-2 && @test maximum(abs.(st.water_depth .- ref.h)) < 2e-4
    _checks(st, v0, s)
end
