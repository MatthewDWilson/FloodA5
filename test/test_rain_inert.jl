# test/test_rain_inert.jl — no rain on inert cells (0.20.0)
#
# Cells with a NaN bed (a raster's nodata pixels kept as cells, DGGS cells
# beyond the DEM) carry no flux. Until 0.19.x every kind of rain was still
# added to them (they filled up without end) and counted as input.
#
#   R1  `rain_cell_area`: the cell areas with 0 on inert cells; on a mesh
#       without them the cell-area array itself (same object: bit-identical
#       runs); `rain_mask!` zeroes a grid built on the plain areas and its
#       layer inputs are then those of the other cells; a point source on an
#       inert cell is warned about
#   R2  runs on an 11 × 11 lon/lat grid with an L of NaN cells — uniform
#       (standard, SWE), series and gridded rain, sources before and after the
#       fluxes, on the CPU and the device path on the CPU (ka-cpu, bit for bit
#       with the CPU): the NaN cells stay at zero volume in every frame; the
#       input (/summary vol_added, /inputs applied rain) is the rain over the
#       other cells' area; the volume the steps add is that input; the mass
#       balance closes
#   R3  a checkpoint and a continuation (--restart): the continued run's frames
#       and /inputs rows after t0 are the uninterrupted run's, bit for bit
#
#   FLOODA5_NO_VIS=1 julia --project=. test/test_rain_inert.jl

ENV["FLOODA5_NO_VIS"] = "1"
include(joinpath(@__DIR__, "..", "FloodModel.jl"))
using Test, HDF5, Logging
import NCDatasets

const DIR = mktempdir()
_run(args) = with_logger(NullLogger()) do
    redirect_stdout(devnull) do
        main(copy(args))
    end
end
_quiet(f) = with_logger(f, SimpleLogger(stderr, Logging.Error))
_same_results(a, b) = FO.frame_times(a) == FO.frame_times(b) &&
    all(v -> isequal(FO.read_var(a, v), FO.read_var(b, v)), FO.frame_vars(a))

# ── the mesh: 11 × 11 cells of 20 m, a bed sloping west, an L of NaN cells
# (the east column and one interior cell)
const M = with_logger(NullLogger()) do
    generate_cartesian_mesh_bounds(0.0, 0.0, 0.0018, 0.0018, 20.0)
end
const NC = round(Int, sqrt(length(M.cells)))
@assert NC^2 == length(M.cells)
const NAN_CELLS = Set([[(r, NC - 1) for r in 0:(NC - 1)]; [(4, 5)]])      # (row from the south, column)
const Z = [((r, c) in NAN_CELLS ? NaN : 0.02 * c + 0.05 * sin(1.7r + 0.9c)) for r in 0:(NC - 1) for c in 0:(NC - 1)]
M.static_vars["elevation"] = Z
const INERT = isnan.(Z)                                   # (file order = mesh order)
const MESH = joinpath(DIR, "l.parquet")
save_mesh_geoparquet(M, MESH)

const T_END = 600.0
const BASE = ["--meshload", MESH, "--closed-boundaries", "--sim-duration", string(T_END), "--dt-max", "5",
              "--output-interval", "120"]
const RAIN = joinpath(DIR, "rain.csv"); write(RAIN, "t_s,mm_h\n0,0\n200,60\n400,60\n600,0\n")
const RAIN_DEPTH = (0.5 * 60 * 200 + 60 * 200 + 0.5 * 60 * 200) / 3.6e6     # m over the run

# gridded rain on lon/lat pixels of half a cell, beyond the mesh on every side
function _write_lonlat_nc(path; nx = 24, ny = 24, times = [0.0, 0.05, 0.1])
    dlon = 0.0018 / 20; lon0 = -0.0001; lat0 = 0.0019              # cell centres; y north → south
    data = Float32[(5.0 + 3.0 * sin(0.7i + 1.3j + k)) for i in 1:nx, j in 1:ny, k in eachindex(times)]
    NCDatasets.NCDataset(path, "c") do ds
        NCDatasets.defVar(ds, "time", Float64.(times), ("time",); attrib = ["units" => "hours"])
        NCDatasets.defVar(ds, "lon", [lon0 + dlon * (i - 1) for i in 1:nx], ("lon",))
        NCDatasets.defVar(ds, "lat", [lat0 - dlon * (j - 1) for j in 1:ny], ("lat",))
        NCDatasets.defVar(ds, "rain", data, ("lon", "lat", "time"); attrib = ["units" => "mm"])
    end
    return path
end
const NC_RAIN = _write_lonlat_nc(joinpath(DIR, "rain.nc"))

# ── R1 ───────────────────────────────────────────────────────────────────────
@testset "R1 — rain areas, grid mask, point sources on inert cells" begin
    s = _quiet(() -> initialise_flow_model(M, StandardFlow()))
    @test isequal(isnan.(s.elevation), INERT)
    A = rain_cell_area(s, false)
    @test A !== s.cell_area && A[INERT] == zeros(count(INERT)) && A[.!INERT] == s.cell_area[.!INERT]
    @test all(i -> cell_inert(s, i, false) == INERT[i], eachindex(INERT))
    # a mesh without inert cells: the cell areas themselves
    M2 = with_logger(NullLogger()) do
        generate_cartesian_mesh_bounds(0.0, 0.0, 0.0018, 0.0018, 20.0)
    end
    M2.static_vars["elevation"] = [0.01 * k for k in 1:length(M2.cells)]
    s2 = _quiet(() -> initialise_flow_model(M2, StandardFlow()))
    @test rain_cell_area(s2, false) === s2.cell_area
    # a grid built on the plain areas: masked at the start of a run
    g = _quiet(() -> RainfallGrid(NetCDFRainSource(NC_RAIN), M, s.cell_area))
    full = [copy(_rain_cells!(g, k)) for k in 1:3]
    @test all(k -> g.Q[k] ≈ sum(full[k] .* s.cell_area), 1:3)
    rain_mask!(g, A)
    for k in 1:3
        r = _rain_cells!(g, k)
        @test all(iszero, r[INERT]) && r[.!INERT] == full[k][.!INERT]
        @test g.Q[k] ≈ sum(full[k][i] * s.cell_area[i] for i in eachindex(A) if !INERT[i]) rtol = 1e-14
    end
    gm = _quiet(() -> RainfallGrid(NetCDFRainSource(NC_RAIN), M, A))    # as run_flood_model builds it
    @test gm.Q == g.Q
    Q0 = copy(g.Q); rain_mask!(g, A); @test g.Q == Q0                  # (again: nothing to do)
    # the CPU application adds nothing to inert cells
    fill!(s.volume, 0.0)
    _apply_rain!(s, g, 0.0, 300.0, A)
    _apply_rain!(s, RainfallSeries([0.0], [1e-5]), 0.0, 10.0, A)
    @test all(iszero, s.volume[INERT]) && all(>(0), s.volume[.!INERT])
    # a point source on an inert cell: a warning (its behaviour is unchanged)
    k = findfirst(INERT)
    src = AbstractSource[InjectionPoint(k, s.cell_ids[k], 0.1, 0.0, 0.0)]
    @test_logs (:warn, r"1 point source\(s\) on inert cells") _warn_inert_sources(s, src, false)
    @test_logs _warn_inert_sources(s, AbstractSource[InjectionPoint(1, s.cell_ids[1], 0.1, 0.0, 0.0)], false)
end

# ── R2 ───────────────────────────────────────────────────────────────────────
const S0 = joinpath(DIR, "u_std.h5")
_run([BASE; ["--flow-model", "standard", "--rainfall", "36", "--output", S0]])
const AREA = FO.cell_area(S0)                            # the model's areas, file order
const A_OK = sum(AREA[.!INERT])

function _check_run(p; vol_expected = nothing, rtol_mass = 1e-11, rows_from_start = true)
    sm = FO.run_info(p)["summary"]
    for k in eachindex(FO.frame_times(p))
        @test all(iszero, FO.read_frame(p, "volume", k)[INERT])
    end
    @test all(iszero, FO.read_frame(p, "water_depth")[INERT])
    va = sm["vol_added_m3"]
    vol_expected === nothing || @test va ≈ vol_expected rtol = 1e-10
    @test abs(sm["vol_applied_m3"] - va) < 1e-11 * va
    @test abs(sm["mass_balance_error_m3"]) < rtol_mass * va
    @test abs(sm["conservation_error_m3"]) < rtol_mass * va
    a = FO.read_inputs_applied(p)
    rain_rows = sum(a["rain_m3"]) + (rows_from_start ? 0.0 : a["attrs"]["rain_before_m3"])
    @test rain_rows ≈ va rtol = 1e-11
    @test FO.read_input_rainfall(p)["attrs"]["area_m2"] ≈ A_OK rtol = 1e-12
    m = FO.inputs_mass_check(p)
    @test m.max_residual <= 1e-11 * m.scale
    return va
end

@testset "R2 — runs: uniform, series and gridded rain, CPU and device" begin
    @test count(INERT) == NC + 1 && A_OK < sum(AREA)
    @test _check_run(S0; vol_expected = 36 / 3.6e6 * T_END * A_OK) > 0
    outs = Dict{String,String}()
    for (lab, rain) in (("uniform", ["--rainfall", "36"]), ("series", ["--rainfall-series", RAIN]),
                        ("grid", ["--rainfall-grid", "$NC_RAIN:rain"]))
        for (blab, extra) in (("cpu", String[]), ("post", ["--source-order", "post"]),
                              ("ka", ["--backend", "ka-cpu"]))
            o = joinpath(DIR, "$(lab)_$blab.h5"); outs["$(lab)_$blab"] = o
            _run([BASE; ["--flow-model", "standard"]; rain; extra; ["--output", o]])
            @testset "$lab, $blab" begin
                ve = lab == "uniform" ? 36 / 3.6e6 * T_END * A_OK : lab == "series" ? RAIN_DEPTH * A_OK : nothing
                _check_run(o; vol_expected = ve)
            end
        end
        @test _same_results(outs["$(lab)_cpu"], outs["$(lab)_ka"])        # the device path, bit for bit
        @test FO.run_info(outs["$(lab)_cpu"])["summary"]["vol_added_m3"] ==
              FO.run_info(outs["$(lab)_post"])["summary"]["vol_added_m3"]
    end
    @test _same_results(S0, outs["uniform_cpu"])
    # gridded: the input is the grid's rain on the other cells (the cells' rates × their areas)
    s = _quiet(() -> initialise_flow_model(M, StandardFlow()))
    g = _quiet(() -> RainfallGrid(NetCDFRainSource(NC_RAIN), M, rain_cell_area(s, false)))
    @test FO.run_info(outs["grid_cpu"])["summary"]["vol_added_m3"] ≈
          rain_cumulative_volume(g, rain_cell_area(s, false), T_END) rtol = 1e-12
    # SWE, uniform rain
    o = joinpath(DIR, "u_swe.h5")
    _run([BASE; ["--flow-model", "swe", "--rainfall", "36", "--output", o]])
    _check_run(o; vol_expected = 36 / 3.6e6 * T_END * A_OK, rtol_mass = 1e-9)
end

# ── R3 ───────────────────────────────────────────────────────────────────────
@testset "R3 — checkpoint and continuation" begin
    o = joinpath(DIR, "ck_parent.h5")
    _run([BASE; ["--flow-model", "standard", "--rainfall-series", RAIN, "--output", o, "--checkpoint-at", "250"]])
    ck = joinpath(DIR, "ck_parent_t000250s.ckpt.h5")
    @test isfile(ck)
    acc = FO.checkpoint_info(ck)["accounting"]
    t0 = FO.checkpoint_info(ck)["t"]
    @test acc["vol_added"] ≈ rain_depth(read_rainfall_series(RAIN), 0.0, t0) * A_OK rtol = 1e-10
    c = joinpath(DIR, "ck_cont.h5")
    _run(["--restart", ck, "--output", c])
    tp, tc = FO.frame_times(o), FO.frame_times(c)
    k0 = count(<=(t0), tp)
    @test tc == tp[k0+1:end]
    for v in FO.frame_vars(c)
        @test isequal(FO.read_var(c, v), FO.read_var(o, v)[:, k0+1:end])
    end
    sp, sc = FO.run_info(o)["summary"], FO.run_info(c)["summary"]
    @test sc["vol_added_m3"] == sp["vol_added_m3"] && sc["vol_domain_m3"] == sp["vol_domain_m3"]
    ap, ac = FO.read_inputs_applied(o), FO.read_inputs_applied(c)
    @test isequal(ac["rain_m3"], ap["rain_m3"][k0+1:end])
    _check_run(c; rows_from_start = false)
end
