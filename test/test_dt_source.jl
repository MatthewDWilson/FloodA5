# test/test_dt_source.jl
# ----------------------
# The source-aware time step (0.26.0, `--dt-source on|off`, default on;
# boundaryinputs/source_dt.jl). The run loop chooses Δt before the step's
# sources are added, and a dry cell sets no limit: on a dry domain the first
# step was --dt-max long (60 s by default), so an inflow of 100 m³/s put
# 6000 m³ into one cell — 15 m of water on a 20 m cell — before any face saw
# it, and the step that routed it ran at a Courant number of tens. The bound
# Δt³ ≤ C²·ℓ²·A/(g·Q) per source cell (C²·ℓ²/(g·r) for rain) needs no state
# and is applied on the host for every flow model and backend.
#
#   U1  the bound: the step whose own dose meets the CFL condition
#   U2  sources in one cell add up; rain on a source's cell adds its rate;
#       rain alone takes the smallest cell; the CFL length is the model's
#   U3  the rate of the step: a hydrograph as it is applied, a rain series'
#       largest rate over the step (linear and step)
#   D1  a dry start at the default --dt-max, 100 m³/s into one 20 m cell:
#       the first step is the bound (60 s without it), no step's source cell
#       is above Courant √2·C, mass is conserved
#   D2  the same first step on every flow model and backend (standard, SGS,
#       SWE; CPU threads and the device path, Float64 and Float32)
#   D3  where the bound does not bind (a wet start, a small source) the run
#       is bit for bit the run without it
#   D4  the default is on (`run_simulation!`, the CLI's `--dt-source`)
#   D5  100 m³/s into one 1 m cell, Float32: finite at the default --dt-max
#
#   FLOODA5_NO_VIS=1 julia --project=. test/test_dt_source.jl

ENV["FLOODMODEL_INCLUDE_ONLY"] = "1"
include(joinpath(@__DIR__, "..", "FloodModel.jl"))
ENV["FLOODMODEL_INCLUDE_ONLY"] = ""

using Test, Logging

_quiet(f) = with_logger(f, SimpleLogger(stderr, Logging.Error))
const _R = A5Grid._EARTH_R
_deg(m) = rad2deg(m / _R)
const _C = 0.7
const KA = KernelAbstractions.CPU()

# a flat, dry, closed square of n × n cells of dx metres; the middle cell
function _flat(method; dx = 20.0, n = 21, depth = 0.0, kw...)
    mesh = _quiet(() -> generate_cartesian_mesh_bounds(0.0, 0.0, (n - 0.5) * _deg(dx), (n - 0.5) * _deg(dx), dx;
                                                       lat_ref = 0.0))
    mesh.static_vars["elevation"] = zeros(length(mesh.cells))
    st = _quiet(() -> initialise_flow_model(mesh, method; manning_n = 0.03, kw...))
    fill!(st.ghost_cell_bc, Closed)
    st.water_depth .= depth; st.volume .= depth .* st.cell_area
    x = [c.center_lon for c in mesh.cells]; y = [c.center_lat for c in mesh.cells]
    k = argmin(abs.(x .- (minimum(x) + maximum(x)) / 2) .+ abs.(y .- (minimum(y) + maximum(y)) / 2))
    return mesh, st, k
end
_std(; kw...) = _flat(StandardFlow(); scheme_options(:recommended, :standard)..., kw...)
# SGS: the standard state with prismatic tables (as test_backend.jl)
function _sgs(; kw...)
    m, s, k = _flat(StandardFlow(); scheme_options(:recommended, :sgs)..., kw...)
    nb = 8; nsl = s.max_neighbours
    s.sgs_tables = [begin
        z = s.elevation[i]; A = s.cell_area[i]
        eb = collect(range(z, z + 20.0; length = nb))
        SGSTable(eb, A .* (eb .- z), fill(A, nb), A, z, z + 20.0,
                 repeat(10.0 .* (eb .- z) .+ 0.5, 1, nsl), repeat(10.0 .+ 2.0 .* (eb .- z), 1, nsl))
    end for i in eachindex(s.cell_ids)]
    return m, s, k
end
_inj(m, s, k, Q) = InjectionPoint(k, s.cell_ids[k], Q, m.cells[k].center_lon, m.cells[k].center_lat)

# run; the time at the end of every step and the source cell's depth there
function _steps!(m, s, srcs, T; method = StandardFlow(), cell = 0, dt_max = 60.0, kw...)
    ts = Float64[]; hs = Float64[]
    rec = (info, take) -> (info.final || (push!(ts, info.t); cell > 0 && push!(hs, s.water_depth[cell])); nothing)
    _quiet(() -> run_simulation!(s, m, T, dt_max, nothing, :none; method = method, courant = _C,
                                 all_sources = AbstractSource[srcs...], info_steps = 10^9, checkpoint = rec, kw...))
    return ts, hs
end

@testset "U1 — the bound: the step whose own dose meets the CFL condition" begin
    Q, A, ℓ = 100.0, 400.0, 20.0
    dt = source_dt(Q, A, ℓ, _C)
    @test dt^3 ≈ _C^2 * ℓ^2 * A / (_G * Q)
    @test dt ≈ 4.3073 rtol = 1e-4                           # (60 s before: 15 m in the cell)
    h = Q * dt / A                                           # the film the step leaves in a dry cell
    @test _C * ℓ / sqrt(_G * h) ≈ dt                         # its CFL step is the step itself
    @test source_dt(Q / A, ℓ, _C) == dt                      # as a depth rate (rain)
    @test source_dt(100.0, 1.0, 1.0, _C) ≈ 0.0793 rtol = 1e-3   # one 1 m cell (Carlisle at 1 m)
    @test source_dt(8Q, A, ℓ, _C) ≈ dt / 2                   # Δt ∝ Q^(-1/3)
    @test source_dt(Q, A, 2ℓ, 0.5 * _C) ≈ dt                 # ∝ (C·ℓ)^(2/3)
    @test source_dt(0.0, A, ℓ, _C) == Inf && source_dt(-5.0, A, ℓ, _C) == Inf
    @test source_dt(Q, 0.0, ℓ, _C) == Inf && source_dt(Q, A, 0.0, _C) == Inf
    @test source_dt(NaN, ℓ, _C) == Inf && source_dt(Inf, ℓ, _C) == Inf
    # rain: 100 mm/h on 1 m cells 12 s, on 20 m cells longer than the default cap
    @test source_dt(100e-3 / 3600, 1.0, _C) ≈ 12.16 rtol = 1e-3
    @test source_dt(100e-3 / 3600, 20.0, _C) > 60.0
end

@testset "U2 — cells, rain and the model's CFL length" begin
    m, s, k = _std()
    A, ℓ = s.cell_area[k], s.cell_length[k]
    @test ℓ ≈ 20.0 rtol = 1e-3
    one = AbstractSource[_inj(m, s, k, 100.0)]
    b = SourceDtBound(s, StandardFlow(), one, s.cell_area, 0.0, nothing)
    @test source_dt_bound(b, one, 0.0, nothing, 0.0, 60.0, _C) == source_dt(100.0, A, ℓ, _C)
    @test b.rain_len == Inf
    # two sources in the cell add up; another cell has its own bound
    two = AbstractSource[_inj(m, s, k, 60.0), _inj(m, s, k, 40.0), _inj(m, s, k + 1, 10.0)]
    b2 = SourceDtBound(s, StandardFlow(), two, s.cell_area, 0.0, nothing)
    @test length(b2.len) == 2 && b2.slot == [1, 1, 2]
    @test source_dt_bound(b2, two, 0.0, nothing, 0.0, 60.0, _C) ≈ source_dt(100.0, A, ℓ, _C)
    # an abstraction takes from the cell's inflow
    net = AbstractSource[_inj(m, s, k, 100.0), _inj(m, s, k, -100.0)]
    bn = SourceDtBound(s, StandardFlow(), net, s.cell_area, 0.0, nothing)
    @test source_dt_bound(bn, net, 0.0, nothing, 0.0, 60.0, _C) == Inf
    # rain alone: its rate on the smallest cell; with a source, added in its cell
    r = 3600e-3 / 3600                                       # 1 mm/s
    br = SourceDtBound(s, StandardFlow(), AbstractSource[], s.cell_area, r, nothing)
    @test br.rain_len == minimum(s.cell_length)
    @test source_dt_bound(br, AbstractSource[], r, nothing, 0.0, 60.0, _C) == source_dt(r, br.rain_len, _C)
    bb = SourceDtBound(s, StandardFlow(), one, s.cell_area, r, nothing)
    @test source_dt_bound(bb, one, r, nothing, 0.0, 60.0, _C) ≈ source_dt(100.0 / A + r, ℓ, _C)
    # no rain on inert cells (rain area 0): they do not set the rain's length
    rA = copy(s.cell_area); rA[argmin(s.cell_length)] = 0.0
    @test SourceDtBound(s, StandardFlow(), AbstractSource[], rA, r, nothing).rain_len >= br.rain_len
    @test SourceDtBound(s, StandardFlow(), AbstractSource[], zeros(length(rA)), r, nothing).rain_len == Inf
    # nothing adds water: no bound
    b0 = SourceDtBound(s, StandardFlow(), AbstractSource[], s.cell_area, 0.0, nothing)
    @test source_dt_bound(b0, AbstractSource[], 0.0, nothing, 0.0, 60.0, _C) == Inf
    # SWE: Δt = C·A/Σ w·s, so its length is A/P (a quarter of 4A/P)
    mw, sw, kw = _flat(SWEFlow())
    bw = SourceDtBound(sw, SWEFlow(), AbstractSource[_inj(mw, sw, kw, 100.0)], sw.cell_area, 0.0, nothing)
    @test bw.len[1] ≈ sw.cell_area[kw] / sw.swe.perim[kw]
    @test bw.len[1] ≈ ℓ / 4 rtol = 1e-3
end

@testset "U3 — the rate of the step" begin
    m, s, k = _std()
    A, ℓ = s.cell_area[k], s.cell_length[k]
    # a hydrograph: the discharge at the start of the step, as apply_source! adds it
    hyd = InflowPoint(k, s.cell_ids[k], 0.0, 0.0, [0.0, 100.0, 200.0], [0.0, 50.0, 200.0], "gauge")
    src = AbstractSource[hyd]
    b = SourceDtBound(s, StandardFlow(), src, s.cell_area, 0.0, nothing)
    @test source_dt_bound(b, src, 0.0, nothing, 0.0, 60.0, _C) == Inf            # Q(0) = 0: nothing is added
    @test source_dt_bound(b, src, 0.0, nothing, 100.0, 60.0, _C) == source_dt(50.0, A, ℓ, _C)
    @test source_dt_bound(b, src, 0.0, nothing, 150.0, 60.0, _C) == source_dt(125.0, A, ℓ, _C)
    @test source_dt_bound(b, src, 0.0, nothing, 500.0, 60.0, _C) == source_dt(200.0, A, ℓ, _C)
    # a rain series: the largest rate over [a, b]
    lin = RainfallSeries([0.0, 100.0, 200.0], [0.0, 4e-5, 1e-5])
    @test rain_rate_max(lin, 0.0, 50.0, nothing) ≈ 2e-5       # rising: the end of the step
    @test rain_rate_max(lin, 50.0, 150.0, nothing) == 4e-5    # the knot between
    @test rain_rate_max(lin, 120.0, 150.0, nothing) ≈ 3.4e-5  # falling: the start
    @test rain_rate_max(lin, 300.0, 400.0, nothing) == 1e-5   # the last rate, held
    stp = RainfallSeries([10.0, 100.0, 200.0], [1e-5, 4e-5, 2e-5]; interp = :step)
    @test rain_rate_max(stp, 0.0, 5.0, nothing) == 0.0        # none before the first time
    @test rain_rate_max(stp, 0.0, 50.0, nothing) == 1e-5
    @test rain_rate_max(stp, 50.0, 100.0, nothing) == 1e-5    # [10, 100): the next not reached
    @test rain_rate_max(stp, 50.0, 100.5, nothing) == 4e-5
    @test rain_rate_max(stp, 150.0, 400.0, nothing) == 4e-5
    @test rain_rate_max(stp, 250.0, 400.0, nothing) == 2e-5
    # in the bound: with the constant rate, and as a constant series, the same step
    bs = SourceDtBound(s, StandardFlow(), AbstractSource[], s.cell_area, 0.0, lin)
    @test source_dt_bound(bs, AbstractSource[], 0.0, lin, 50.0, 100.0, 1.0) == source_dt(4e-5, bs.rain_len, 1.0)
    con = RainfallSeries([0.0, 100.0], [4e-5, 4e-5])
    bc = SourceDtBound(s, StandardFlow(), AbstractSource[], s.cell_area, 4e-5, nothing)
    @test source_dt_bound(bs, AbstractSource[], 0.0, con, 0.0, 60.0, 1.0) ==
          source_dt_bound(bc, AbstractSource[], 4e-5, nothing, 0.0, 60.0, 1.0)
end

@testset "D1 — dry start, 100 m³/s into one 20 m cell, default --dt-max" begin
    Q, T = 100.0, 600.0
    # Courant number of the source's cell as the step's faces see it (sources before the fluxes)
    function courant(ts, hs, A, ℓ)
        dts = diff([0.0; ts]); h0 = [0.0; hs[1:end-1]]
        return [sqrt(_G * (h0[i] + Q * dts[i] / A)) * dts[i] / ℓ for i in eachindex(dts)]
    end
    m, s, k = _std()
    A, ℓ = s.cell_area[k], s.cell_length[k]
    ts, hs = _steps!(m, s, [_inj(m, s, k, Q)], T; cell = k)
    @test ts[1] == source_dt(Q, A, ℓ, _C)                    # the first step: the bound (4.3 s)
    @test Q * ts[1] / A < 1.1                                # 1.1 m into the cell, not 15 m
    cn = courant(ts, hs, A, ℓ)
    @test cn[1] ≈ _C
    @test maximum(cn) <= sqrt(2) * _C * (1 + 1e-12)          # with the CFL step: √2·C at worst
    @test all(isfinite, s.volume) && all(>=(0.0), s.volume)
    @test isapprox(sum(s.volume), Q * T; rtol = 1e-12)
    @test ts[end] == T

    m0, s0, k0 = _std()
    t0, h0 = _steps!(m0, s0, [_inj(m0, s0, k0, Q)], T; cell = k0, dt_source = false)
    @test t0[1] == 60.0                                      # before: --dt-max, 6000 m³ at once
    @test courant(t0, h0, A, ℓ)[1] > 30.0                    # routed at Courant 36
    @test isapprox(sum(s0.volume), Q * T; rtol = 1e-12)
    @test s0.volume != s.volume
end

@testset "D2 — the same bound on every flow model and backend ($name)" for (name, method, mk, order) in (
        ("standard", StandardFlow(), _std, :pre), ("standard, sources post", StandardFlow(), _std, :post),
        ("SGS", SGSFlow(), _sgs, :post), ("SGS, sources pre", SGSFlow(), _sgs, :pre),
        ("SWE", SWEFlow(), () -> _flat(SWEFlow()), :pre))
    Q = 100.0
    first_dt = Float64[]
    for be in (CPUThreads(), KADevice(KA), KADevice(KA; precision = Float32))
        m, s, k = mk()
        ℓ = method isa SWEFlow ? s.cell_area[k] / s.swe.perim[k] : s.cell_length[k]
        ts, _ = _steps!(m, s, [_inj(m, s, k, Q)], 120.0; method = method, backend = be, source_order = order)
        @test ts[1] == source_dt(Q, s.cell_area[k], ℓ, _C)
        @test all(isfinite, s.volume)
        @test isapprox(sum(s.volume), Q * 120.0; rtol = be isa KADevice && _precision(be) === Float32 ? 1e-5 : 1e-10)
        push!(first_dt, ts[1])
        # without it the first step is --dt-max
        m, s, k = mk()
        t0, _ = _steps!(m, s, [_inj(m, s, k, Q)], 120.0; method = method, backend = be, source_order = order,
                        dt_source = false)
        @test t0[1] == 60.0
    end
    @test all(==(first_dt[1]), first_dt)
end

@testset "D3 — where the bound does not bind, the run is the run without it" begin
    # a wet start: the CFL step (2 m of water on 20 m cells: 2.2 s) is under the bound of 5 m³/s (11.7 s)
    for (lab, mk, method) in (("standard", () -> _std(; depth = 2.0), StandardFlow()),
                              ("SWE", () -> _flat(SWEFlow(); depth = 2.0), SWEFlow()))
        m1, s1, k = mk(); m2, s2, _ = mk()
        @test _cfl_dt(s1, method; courant = _C) < source_dt(5.0, s1.cell_area[k], s1.cell_length[k] / 4, _C)
        t1, _ = _steps!(m1, s1, [_inj(m1, s1, k, 5.0)], 60.0; method = method)
        t2, _ = _steps!(m2, s2, [_inj(m2, s2, k, 5.0)], 60.0; method = method, dt_source = false)
        @test t1 == t2 && s1.volume == s2.volume && s1.qvec_u == s2.qvec_u
        method isa StandardFlow && @test s1.edges.flux == s2.edges.flux
    end
    # a small source under a short --dt-max (as the registry's cases: --dt-max 2)
    m1, s1, k = _std(); m2, s2, _ = _std()
    @test source_dt(1.0, s1.cell_area[k], s1.cell_length[k], _C) > 2.0
    t1, _ = _steps!(m1, s1, [_inj(m1, s1, k, 1.0)], 120.0; dt_max = 2.0)
    t2, _ = _steps!(m2, s2, [_inj(m2, s2, k, 1.0)], 120.0; dt_max = 2.0, dt_source = false)
    @test t1 == t2 && s1.volume == s2.volume && s1.edges.flux == s2.edges.flux
end

@testset "D4 — the default is on; the log says how often the bound set the step" begin
    m1, s1, k = _std(); m2, s2, _ = _std()
    t1, _ = _steps!(m1, s1, [_inj(m1, s1, k, 100.0)], 120.0)
    t2, _ = _steps!(m2, s2, [_inj(m2, s2, k, 100.0)], 120.0; dt_source = true)
    @test t1 == t2 && s1.volume == s2.volume
    m3, s3, _ = _std()
    log = Test.TestLogger(min_level = Logging.Info)
    with_logger(log) do
        run_simulation!(s3, m3, 120.0, 60.0, nothing, :none; method = StandardFlow(), courant = _C,
                        all_sources = AbstractSource[_inj(m3, s3, k, 100.0)], info_steps = 10^9)
    end
    msg = [string(r.message) for r in log.logs if occursin("Source-aware Δt", string(r.message))]
    @test length(msg) == 1
    n = parse(Int, match(r"the bound set (\d+) of", msg[1]).captures[1])
    @test 1 <= n <= length(t1)
    @test occursin("smallest 4.307 s", msg[1])
    # restart: the option is a numerics option (a continuation keeps it; before 0.26.0: off)
    @test _restart_option_class("dt_source") === :numerics
    @test _restart_option_value("dt_source", nothing) == "off"
    @test _restart_option_value("dt_source", "on") == "on"
end

@testset "D5 — 100 m³/s into one 1 m cell, Float32, default --dt-max: finite" begin
    for be in (CPUThreads(), KADevice(KA; precision = Float32))
        m, s, k = _std(; dx = 1.0, n = 41)
        ts, _ = _steps!(m, s, [_inj(m, s, k, 100.0)], 20.0; backend = be)
        @test ts[1] == source_dt(100.0, s.cell_area[k], s.cell_length[k], _C)   # 0.08 s (60 s: 6 km of water)
        @test all(isfinite, s.volume) && all(isfinite, s.water_depth)
        @test isapprox(sum(s.volume), 2000.0; rtol = 1e-5)
    end
end

@info "test_dt_source.jl: all tests complete"
