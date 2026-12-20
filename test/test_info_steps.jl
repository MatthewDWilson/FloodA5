# test/test_info_steps.jl
# -----------------------
# --info-steps N: steps between the progress lines in the log (default 1000;
# was 50 for the mass-balance line and 500 for the source check).
#
#   I1  the progress line comes every info_steps steps, and not at all when the
#       run is shorter than that (the default)
#   I2  log only: the results are bit-identical for any info_steps, on the CPU
#       and on the device path (KADevice on the CPU, which syncs the host for
#       each line)
#   I3  info_steps < 1 is refused
#
#   FLOODA5_NO_VIS=1 julia --project=. test/test_info_steps.jl

ENV["FLOODMODEL_INCLUDE_ONLY"] = "1"
include(joinpath(@__DIR__, "..", "FloodModel.jl"))
ENV["FLOODMODEL_INCLUDE_ONLY"] = ""

using Test, Logging

_quiet(f) = with_logger(f, SimpleLogger(stderr, Logging.Error))
const _R = A5Grid._EARTH_R
_deg(m) = rad2deg(m / _R)
const _MESH = _quiet(() -> generate_cartesian_mesh_bounds(0.0, 0.0, 12.5 * _deg(25.0),
                                                          12.5 * _deg(25.0), 25.0; lat_ref = 0.0))

# a sloping bed, water in the lower part, rain
function _state()
    m = deepcopy(_MESH)
    x = [c.center_lon for c in m.cells]; xm = (x .- minimum(x)) ./ (maximum(x) - minimum(x))
    m.static_vars["elevation"] = 2.0 .* (1 .- xm)
    s = _quiet(() -> initialise_flow_model(m, StandardFlow(); manning_n = 0.03,
                                           scheme_options(:recommended, :standard)...))
    fill!(s.ghost_cell_bc, ZeroGradient)
    s.volume .= max.(1.0 .- s.elevation, 0.0) .* s.cell_area
    s.water_depth .= s.volume ./ s.cell_area
    return m, s
end

BOUNDARY_POSITIVITY[] = scheme_boundary_limiter(:recommended, :standard) === :positivity

# run, returning the state and the number of progress lines logged
function _run(; backend = CPUThreads(), kw...)
    m, s = _state()
    log = Test.TestLogger(min_level = Logging.Info)
    with_logger(log) do
        run_simulation!(s, m, 120.0, 2.0, nothing, :none; method = StandardFlow(),
                        rainfall_rate = 50e-3 / 3600, backend = backend, kw...)
    end
    n = count(r -> occursin("step=", string(r.message)), log.logs)
    return s, n
end

const KACPU = KADevice(KernelAbstractions.CPU())

@testset "I1 — the progress line every info_steps steps" begin
    s1, n1 = _run(; info_steps = 1)
    @test n1 >= 60                               # one per step: at least 120 s / dt_max 2 s
    _, n7 = _run(; info_steps = 7)
    @test n7 == n1 ÷ 7
    _, nd = _run()                               # default 1000: none in a run this short
    @test nd == 0
end

@testset "I2 — log only: results bit-identical ($lab)" for (lab, be) in (("CPU", CPUThreads()),
                                                                         ("KADevice CPU", KACPU))
    a, _ = _run(; backend = be, info_steps = 1)
    b, _ = _run(; backend = be)
    @test a.volume == b.volume
    @test a.water_depth == b.water_depth
    @test a.edges.flux == b.edges.flux
    @test a.vol_removed == b.vol_removed
end

@testset "I3 — info_steps < 1 refused" begin
    m, s = _state()
    @test_throws ArgumentError _quiet(() -> run_simulation!(s, m, 10.0, 2.0, nothing, :none;
                                                            info_steps = 0))
end

@testset "I4 — mass-balance table: powers of ten, not prefixes on m³" begin
    @test _si_fmt(12.5, "m³") == "12.5 m³"
    @test _si_fmt(4000.0, "m³") == "4.0 × 10³ m³"          # was "4.0 km³"
    @test _si_fmt(287_980.0, "m³") == "287.98 × 10³ m³"
    @test _si_fmt(2.5e7, "m³") == "25.0 × 10⁶ m³"
    @test _si_fmt(3.0e9, "m³") == "3.0 × 10⁹ m³"
    @test _si_fmt(-4000.0, "m³") == "-4.0 × 10³ m³"
end

@testset "I5 — mass-balance table: the values line up (0.23.0)" begin
    tl = TimingLog()
    tl.vol_added = 287_980.0; tl.vol_removed = 256_590.0; tl.vol_domain = 19_380.0; tl.mb_err = 32.24
    tl.vol_initial = 1250.0; tl.total = 1.0
    path, fio = mktemp()
    redirect_stdout(fio) do
        _print_timing_summary(tl, 10, 60.0)
    end
    close(fio)
    out = read(path, String)
    rm(path)
    lines = split(out, '\n')
    i = findfirst(l -> startswith(l, "Mass Balance"), lines)
    @test i !== nothing
    rows = filter(l -> occursin("m³", l), lines[i:end])
    @test length(rows) == 5
    @test startswith(rows[1], "Initial volume") && startswith(rows[2], "Volume added")
    # each value ends in the same column (the error row then has its percentage)
    ends = [textwidth(first(split(r, "m³"))) for r in rows]
    @test all(==(ends[1]), ends)
    @test occursin("287.98 × 10³ m³", rows[2]) && !occursin("km³", out)
    @test occursin("(0.0111%)", rows[5])
    @test _mb_row(4, "a", 1.0, "m³") == "a     " * lpad("1.0 m³", 12)
end
