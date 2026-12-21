# test/test_dt_floor.jl
# ---------------------
# The Δt floor (0.25.0, `--dt-floor`). The run loop held Δt at 0.1 s (scaled
# down in proportion when the smallest cell is under 1 m) even where the CFL
# step was shorter: on cells of 1 m or less, in water deeper than about 5 m
# at Courant 0.7. The local-inertial step is then above its stability limit
# (0.707 on squares, about 0.87 with the η filter; HYDRAULICS §5): the 2Δx
# checkerboard grows by a factor of about 2 per step. The 1 m Carlisle mesh
# (0.998 m squares, a domain that filled because its open sides let no water
# out, fixed in the same release) ran at Courant 0.93 for hours and broke
# into a checkerboard of 100 m and 0 m at its main inflow (HYDRAULICS §15.18).
#
#   F1  a lake at rest, 10 m deep on 0.5 m squares (CFL step 0.035 s, floor
#       0.05 s: Courant 0.99), a 1 µm checkerboard: under `legacy` it grows
#       to metres within 2 s (and the run warns); under `none` it stays at
#       round-off
#   F2  the floor only where it binds: 1 m deep (CFL step 0.11 s > floor),
#       `legacy` and `none` take the same steps, bit for bit
#   F3  the default is `none` (Matthew's decision, 2026-12-21)
#
#   FLOODA5_NO_VIS=1 julia --project=. test/test_dt_floor.jl

ENV["FLOODMODEL_INCLUDE_ONLY"] = "1"
include(joinpath(@__DIR__, "..", "FloodModel.jl"))
ENV["FLOODMODEL_INCLUDE_ONLY"] = ""

using Test, Logging

_quiet(f) = with_logger(f, SimpleLogger(stderr, Logging.Error))

function _lake(H; dx = 0.5, n = 16, amp = 1e-6)
    d = rad2deg(dx / A5Grid._EARTH_R)
    mesh = _quiet(() -> generate_cartesian_mesh_bounds(0.0, 0.0, (n - 0.5) * d, (n - 0.5) * d, dx; lat_ref = 0.0))
    mesh.static_vars["elevation"] = zeros(length(mesh.cells))
    st = _quiet(() -> initialise_flow_model(mesh, StandardFlow(); scheme_options(:recommended, :standard)...))
    fill!(st.ghost_cell_bc, Closed)
    ix = floor.(Int, [c.center_lon for c in mesh.cells] ./ d); iy = floor.(Int, [c.center_lat for c in mesh.cells] ./ d)
    st.water_depth .= H .+ amp .* (-1.0) .^ (ix .+ iy)
    st.volume .= st.water_depth .* st.cell_area
    return mesh, st
end

function _run!(mesh, st, T, floor)
    run_simulation!(st, mesh, T, 1.0, nothing; method = StandardFlow(), courant = 0.7, dt_floor = floor,
                    info_steps = 10^9)
    return maximum(abs.(st.water_depth .- sum(st.volume) / sum(st.cell_area)))
end

@testset "F1 — deep lake on 0.5 m squares: the floor's checkerboard" begin
    mesh, st = _lake(10.0)
    @test minimum(st.cell_length) ≈ 0.5 rtol = 1e-6
    @test _cfl_dt(st, StandardFlow(); courant = 0.7) < 0.05                 # the floor binds
    v0 = sum(st.volume)
    dev = Ref(0.0)
    @test_logs (:warn, r"Δt held at its floor") (:warn, r"Δt was held at its floor") match_mode = :any begin
        dev[] = _run!(mesh, st, 2.0, :legacy)
    end
    @test dev[] > 1.0                                  # 1 µm → metres: a checkerboard
    @test isapprox(sum(st.volume), v0; rtol = 1e-12)   # mass is conserved (it was, in Carlisle too)

    mesh, st = _lake(10.0)
    dn = _quiet(() -> _run!(mesh, st, 2.0, :none))
    @test dn < 1e-5                                    # the CFL step: stable
end

@testset "F2 — where the floor does not bind, legacy = none" begin
    m1, s1 = _lake(1.0; amp = 1e-3); m2, s2 = _lake(1.0; amp = 1e-3)
    @test _cfl_dt(s1, StandardFlow(); courant = 0.7) > 0.05
    _quiet(() -> _run!(m1, s1, 3.0, :legacy)); _quiet(() -> _run!(m2, s2, 3.0, :none))
    @test s1.volume == s2.volume && s1.edges.flux == s2.edges.flux
end

@testset "F3 — the default is `none` (0.25.0)" begin
    # the deep lake, where the floor binds: a run without dt_floor takes the
    # CFL step, bit for bit as :none (and unlike :legacy)
    m1, s1 = _lake(10.0); m2, s2 = _lake(10.0)
    _quiet(() -> run_simulation!(s1, m1, 2.0, 1.0, nothing; method = StandardFlow(), courant = 0.7, info_steps = 10^9))
    _quiet(() -> _run!(m2, s2, 2.0, :none))
    @test s1.volume == s2.volume && s1.edges.flux == s2.edges.flux
    m3, s3 = _lake(10.0)
    _quiet(() -> _run!(m3, s3, 2.0, :legacy))
    @test s3.volume != s1.volume
end

@info "test_dt_floor.jl: all tests complete"
