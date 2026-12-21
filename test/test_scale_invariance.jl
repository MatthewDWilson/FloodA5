# test/test_scale_invariance.jl
# -----------------------------
# Small cells (Paper 1 findings F1 and Q3, 0.10.0). Until 0.10.0 the model had
# fixed one-metre guards (cells under 1 m² skipped or floored, centre distances
# floored at 1 m, diamonds under 1 m² dropped, face widths floored at 1 m in the
# cell-vector momentum weights, ghost sides under 1 m replaced, diamond vertices
# at keys rounded to 1e-9°), so a mesh of sub-metre cells lost mass and gave
# wrong depths. A frictionless dam break depends only on x/t: the same mesh
# shrunk by a factor s, run with steps s·Δt, must give the same depths.
#
#   S  shrunk ×1/40 and ×1/400 (cells ≈ 0.4 m² and 40 cm²), under recommended
#      and with the WLSQ correction instead of the diamond: the CFL step scales
#      by s, depths match the 40 m run to round-off, mass is conserved,
#      depth = V/A
#   D  (0.24.0) the device path on cells under 1 m², against the CPU: see below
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

function _dambreak(mesh, s, ff)
    so = scheme_options(:recommended, :standard)
    mesh.static_vars["elevation"] = zeros(length(mesh.cells))
    st = _quiet() do
        initialise_flow_model(mesh, StandardFlow(); manning_n = 0.0,
            gradient_correction = so.gradient_correction, face_flux_method = ff,
            friction_model = so.friction_model, limiter = so.limiter, cfl_mode = so.cfl_mode,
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

function _reference(ff)
    st = _dambreak(deepcopy(MESH40), 1.0, ff)
    v0 = sum(st.volume); dts = Float64[]
    _quiet() do
        for _ in 1:NSTEPS
            dt = _cfl_dt(st, StandardFlow(); courant = 0.7)
            push!(dts, dt); step_standard!(st, dt)
        end
    end
    return (h = copy(st.water_depth), dts = dts, mass = sum(st.volume) / v0 - 1)
end

@testset "S — $ff, shrunk ×$s" for ff in (:diamond_wetdry, :legacy), s in (1 / 40, 1 / 400)
    ref = _reference(ff)
    @test abs(ref.mass) < 1e-13
    st = _dambreak(_shrunk(MESH40, s), s, ff)
    @test minimum(st.cell_area) < (s > 1e-2 ? 1.0 : 0.01)
    v0 = sum(st.volume)
    _quiet() do
        for k in 1:NSTEPS
            @test isapprox(_cfl_dt(st, StandardFlow(); courant = 0.7), s * ref.dts[k]; rtol = 1e-6)
            step_standard!(st, s * ref.dts[k])
        end
    end
    @test maximum(abs.(st.water_depth .- ref.h)) < 1e-7          # 1e-8 of the 10 m depth
    @test abs(sum(st.volume) / v0 - 1) < 1e-13
    @test maximum(abs.(st.water_depth .- st.volume ./ st.cell_area)) < 1e-12
    @test maximum(abs.(st.vel_u)) > 1.0                           # the flow moves
end

# D (0.24.0): the device path on cells under 1 m². The device's depth sync
# after the sources (`_depth_std_k!`, `_swe_depth_k!`) skipped cells under
# 1 m² until 0.24.0 (`cell_area >= 1`; the CPU run loop: > 0), so on such a
# mesh a source cell's depth lagged its volume by a step: standard flow read
# it in the diamond's wetness test (Float64) and in every level (Float32,
# RelLevels: 5 mm at the source on 0.95 m squares), and SWE's depth output
# was never updated. The device path on the CPU (ka-cpu) against the CPU
# threads on the triangles shrunk ×1/60 (all cells under 1 m²), a point source on a
# slope: Float64 bit for bit, Float32 to its round-off.
#
#   D  standard (recommended) Float64 and Float32, SWE Float64: device = CPU;
#      depth = V/A after the run
function _src_case(method; opts...)
    m = _shrunk(MESH40, 1 / 60)
    x = [c.center_lon for c in m.cells]; y = [c.center_lat for c in m.cells]
    xn = (x .- minimum(x)) ./ (maximum(x) - minimum(x)); yn = (y .- minimum(y)) ./ (maximum(y) - minimum(y))
    m.static_vars["elevation"] = 10.0 .+ 0.3 .* (1 .- xn)
    st = _quiet(() -> initialise_flow_model(m, method; manning_n = 0.03, opts...))
    for k in eachindex(st.ghost_cell_bc); st.ghost_cell_bc[k] = Closed; end
    k = argmin(abs.(xn .- 0.8) .+ abs.(yn .- 0.5))
    src = InjectionPoint(k, st.cell_ids[k], 0.02, m.cells[k].center_lon, m.cells[k].center_lat)
    return m, st, src
end
function _src_run(m, st, src, method, backend)
    s = deepcopy(st)
    _quiet(() -> run_simulation!(s, m, 20.0, 0.5, nothing, :none; method = method,
                                 all_sources = AbstractSource[src], backend = backend))
    return s
end

@testset "D — device = CPU on cells under 1 m² ($name)" for (name, method, T) in
        (("standard, Float64", StandardFlow(), Float64), ("standard, Float32", StandardFlow(), Float32),
         ("SWE, Float64", SWEFlow(), Float64))
    opts = method isa StandardFlow ? scheme_options(:recommended, :standard) : (;)
    m, st, src = _src_case(method; opts...)
    @test maximum(st.cell_area) < 1.0
    cpu = _src_run(m, st, src, method, CPUThreads())
    dev = _src_run(m, st, src, method, KADevice(KernelAbstractions.CPU(); precision = T))
    @test count(>(1e-3), cpu.water_depth) > 10                    # the source spreads
    if T === Float64
        @test dev.volume == cpu.volume
        @test dev.water_depth == cpu.water_depth
    else                                                           # Float32 round-off: 1e-8 m
        @test maximum(abs.(dev.water_depth .- cpu.water_depth)) < 1e-6
    end
    @test maximum(abs.(cpu.water_depth .- cpu.volume ./ cpu.cell_area)) < 1e-12
    @test maximum(abs.(dev.water_depth .- dev.volume ./ dev.cell_area)) < (T === Float64 ? 1e-12 : 1e-6)
end
