# test/test_precision.jl
# ----------------------
# 0.6.0 (2026-11): `--precision float32` on the device backends
# (surfacewater/precision.jl): Float32 fluxes and momentum, Float64 volume,
# water levels relative to a local datum (RelLevels). Run on the device code
# path on the CPU (KADevice(KernelAbstractions.CPU())), so CI needs no GPU.
#
#   P1  `@fp` and `_to_precision`: literals and named constants take the
#       kernel's float type; Float64 arguments are passed through untouched
#       and the volume arrays stay Float64 in a Float32 tuple
#   P2  RelLevels in Float64 = the original arithmetic (AbsLevels) to
#       round-off: SWE, and standard flow on the Cartesian mesh. On A5 the
#       standard solver amplifies round-off (HYDRAULICS.md §15.5), so the
#       two agree there only as two Float64 runs with different round-off do
#   P3  Float32 against the Float64 CPU run, plan of record §7.3: max |Δh| <
#       1e-4 m, wet-extent CSI > 0.99 (SWE both meshes and orders; standard
#       flow, recommended and v0.2, Cartesian); on A5 standard flow: CSI, and
#       depth within the bound of two Float64 runs. Mass: relative error <
#       1e-12, as a Float64 run (WP D; the plan's bar, and the test's until
#       then, was 1e-6 — the rain fell on Float32 areas, 2e-12 to 9e-11 here)
#   P4  the result does not depend on the datum: the same case 1000 m higher
#       gives the same Float32 depths (it would not with levels z + h, which
#       Float32 resolves to 6e-5 m there)
#   P5  a lake at rest over an uneven bed at z ≈ 1000 m stays at rest in
#       Float32 (SWE, and standard flow with the diamond gradient and the η
#       filter)
#   P6  refusals: Float32 with AbsLevels, on the CPU-thread backend
#   P7  the command line: --precision float32 --backend ka-cpu is recorded in
#       the output and --rerun reproduces it bit for bit; float32 without a
#       device backend is refused
#   P8  (FLOODA5_TEST_GPU=1 only) the GPU in Float32 against the Float64 CPU
#       run, as P3 (and as P10, P13 for SGS), and P15's runs
#   P14 the η filter's fit at a cell holding a film of 3e-29 m stays finite
#       in Float32 (its determinant underflows to 0: NaN before the fix,
#       wps14); that cell's values from the 1 m Carlisle run, and a Float32
#       step on a flat bed with a film in one cell
#   P15 (WP D) Float32 limiters create no water, standard flow and SWE: the
#       positivity limiter and the η filter's on one donor cell whose Float32
#       outflows exceed its volume (the scaled outflows never add up to more
#       than it holds; with Float32 totals and no margin, as standard flow
#       had, they do in a quarter of the trials), and runs that drive them —
#       columns of water on one cell in four of a rough dry slope, where every
#       face of a column is limited (mass error before: up to 2e-8 standard
#       recommended, 3e-9 v0.2, 3e-7 with a strong η filter; now < 1e-12)
#
# SGS (0.21.0): tables from the pixels of a 5 m DEM (`--sgs-sampling pixels`)
# on a 25 m Cartesian mesh, at datums of 0 and 500 m: a pool on rough ground
# filled from a point (closed), and a valley with a channel oblique to the
# cells fed at its upper end, with rain (open boundaries). (Rain on the pool's
# rough slopes makes it sensitive to round-off: a 1e-13 change of the rain
# moves single levels by 2 mm in Float64 — so the pool has none here.)
#   P6  (SGS) a device run takes --sgs-momentum advection (0.22.0; refused
#       before)
#   P9  SGS RelLevels in Float64 = the original arithmetic to round-off
#   P10 SGS Float32 against the Float64 CPU run: mass conserved to Float64
#       round-off (volumes, the positivity totals, rain and sources in
#       Float64); levels within 1 cm (the bar; the largest difference is
#       2 mm, in a cell 4% wet, the median 1e-8 m), within 1e-4 m where
#       deeper than 0.1 m; storage within 1e-5 (bar: 0.1%)
#   P11 SGS Float32 does not depend on the datum (0 m against 500 m)
#   P12 SGS Float32: a lake at rest over the rough ground at z ≈ 1000 m stays
#       at rest
#   P13 (0.22.0) SGS with --sgs-momentum advection, P9–P12 again: RelLevels in
#       Float64 = AbsLevels to round-off; Float32 against the Float64 CPU run
#       (mass to Float64 round-off; levels within 1 cm, within 1e-4 m where
#       deeper than 0.1 m; storage within 1e-5); the datum (0 m against
#       500 m); a lake at rest at z ≈ 1000 m
#
#   FLOODA5_NO_VIS=1 julia --project=. test/test_precision.jl

ENV["FLOODA5_NO_VIS"] = "1"
include(joinpath(@__DIR__, "..", "FloodModel.jl"))

using Test, Logging, Random, ArchGDAL

_quiet(f) = with_logger(f, SimpleLogger(stderr, Logging.Error))
const _R = A5Grid._EARTH_R
_deg(m) = rad2deg(m / _R)
const _AOI = """{"type":"Feature","properties":{},"geometry":{"type":"Polygon",
  "coordinates":[[[172.610,-43.515],[172.630,-43.515],[172.630,-43.500],[172.610,-43.500],[172.610,-43.515]]]}}"""
const _MESHES = [("A5", _quiet(() -> A5Grid.mesh_for_aoi(_AOI, 16))),
                 ("Cartesian", _quiet(() -> generate_cartesian_mesh_bounds(0.0, 0.0, 30.5 * _deg(25.0),
                                                                         30.5 * _deg(25.0), 25.0; lat_ref = 0.0)))]

_xn(m) = (x = [c.center_lon for c in m.cells]; y = [c.center_lat for c in m.cells];
          ((x .- minimum(x)) ./ (maximum(x) - minimum(x)), (y .- minimum(y)) ./ (maximum(y) - minimum(y))))

# a sloping bed with a bump at datum z0, water in the lower half, a point source upslope
function _state(mesh, method; z0 = 0.0, kw...)
    m = deepcopy(mesh); xm, ym = _xn(m)
    m.static_vars["elevation"] = z0 .+ 2.0 .* (1 .- xm) .+ 0.5 .* exp.(-((xm .- 0.4) .^ 2 .+ (ym .- 0.5) .^ 2) ./ 0.01)
    s = _quiet(() -> initialise_flow_model(m, method; manning_n = 0.03, kw...))
    fill!(s.ghost_cell_bc, ZeroGradient)
    s.volume .= max.(z0 + 1.0 .- s.elevation, 0.0) .* s.cell_area
    s.water_depth .= s.volume ./ s.cell_area
    k = argmin(abs.(xm .- 0.8) .+ abs.(ym .- 0.5))
    src = InjectionPoint(k, s.cell_ids[k], 5.0, m.cells[k].center_lon, m.cells[k].center_lat)
    return m, s, src
end

const RAIN = 20e-3 / 3600
function _run!(m, s, src, method, backend; T = 300.0)
    _quiet(() -> run_simulation!(s, m, T, 10.0, nothing, :none; method = method, rainfall_rate = RAIN,
                                 all_sources = AbstractSource[src], backend = backend))
    return s
end
# conservation: what was there, the source and the rain, against what is stored and what left
_mass_err(s, v0, T) = abs(sum(s.volume) + s.vol_removed - v0 - 5.0 * T - RAIN * T * sum(s.cell_area)) /
                      (v0 + 5.0 * T + RAIN * T * sum(s.cell_area))
_dh(a, b) = maximum(abs.(a.water_depth .- b.water_depth))
function _csi(a, b; h = 0.01)
    wa = a.water_depth .> h; wb = b.water_depth .> h
    return count(wa .& wb) / max(count(wa .| wb), 1)
end

const KA = KernelAbstractions.CPU()
const REL64 = KADevice(KA; levels = RelLevels())
const F32 = KADevice(KA; precision = Float32)

_std(sch) = (StandardFlow(), scheme_options(sch, :standard), scheme_boundary_limiter(sch, :standard) === :positivity)
const _CONFIGS = [("SWE order 2", SWEFlow(), (;), false), ("SWE order 1", SWEFlow(), (swe_order = 1,), false),
                  ("standard recommended", _std(:recommended)...), ("standard v0.2", _std(:v02)...)]

# CPU-thread reference and a device run of the same case
function _pair(mesh, method, opts, bpos, backend; z0 = 0.0, T = 300.0)
    BOUNDARY_POSITIVITY[] = bpos
    try
        m, s0, src = _state(mesh, method; z0 = z0, opts...)
        v0 = sum(s0.volume)
        ref = _run!(m, deepcopy(s0), src, method, CPUThreads(); T = T)
        dev = _run!(m, deepcopy(s0), src, method, backend; T = T)
        return ref, dev, v0
    finally
        BOUNDARY_POSITIVITY[] = false
    end
end

@testset "P1 — @fp and _to_precision" begin
    f(x::T) where {T} = @fp T (0.5 * x + _G * 1e-3)
    @test f(2.0f0) isa Float32 && f(2.0) isa Float64
    @test f(2.0) === 0.5 * 2.0 + _G * 1e-3
    @test f(2.0f0) === 0.5f0 * 2.0f0 + Float32(_G) * 1f-3
    g(x::T) where {T} = @fp T (isnan(x) ? NaN : x > HFLOW_THRESHOLD ? Inf : 0.0)
    @test g(1.0f0) === Inf32 && g(0.0f0) === 0.0f0 && g(NaN32) === NaN32 && g(1.0) === Inf
    # the rewrite touches Float64 literals and the listed constants only
    ex = macroexpand(Main, :(@fp T (a.NaN + 2 * x^2 + 1.5 + f(y; k = 0.25))))
    @test ex == :(a.NaN + 2 * x^2 + convert(T, 1.5) + f(y; k = convert(T, 0.25)))

    V = [1.0, 2.0]; z = [0.5, 0.25]
    a = (volume = V, z = z, n = 2, theta = 0.9, flags = Bool[true], idx = [1, 2],
         nested = (w = [1.0 2.0; 3.0 4.0],), lev = RelLevels())
    @test _to_precision(Float64, a) === a
    b = _to_precision(Float32, a)
    @test b.volume === V                                     # the volume stays Float64, and shared
    @test b.z isa Vector{Float32} && b.z == Float32.(z)
    @test b.theta === 0.9f0 && b.n === 2 && b.idx === a.idx && b.flags === a.flags
    @test b.nested.w isa Matrix{Float32} && b.lev === RelLevels()
    @test _precision(CPUThreads()) === Float64 && _precision(F32) === Float32
    @test _levels(KADevice(KA)) === AbsLevels() && _levels(F32) === RelLevels() && _levels(REL64) === RelLevels()
end

@testset "P2 — RelLevels in Float64 = AbsLevels to round-off ($lab, $name)" for (lab, mesh) in _MESHES,
        (name, method, opts, bpos) in _CONFIGS
    ref, dev, v0 = _pair(mesh, method, opts, bpos, REL64)
    amplifies = lab == "A5" && method isa StandardFlow      # HYDRAULICS.md §15.5
    @test _dh(ref, dev) < (amplifies ? 1e-3 : 1e-10)
    @test _mass_err(dev, v0, 300.0) < 1e-12
    @test abs(dev.vol_removed - ref.vol_removed) <= (amplifies ? 1e-3 : 1e-9) * ref.vol_removed
    @test ref.vol_removed > 0.0
end

@testset "P3 — Float32 against Float64, §7.3 tolerances ($lab, $name)" for (lab, mesh) in _MESHES,
        (name, method, opts, bpos) in _CONFIGS
    ref, dev, v0 = _pair(mesh, method, opts, bpos, F32)
    amplifies = lab == "A5" && method isa StandardFlow
    d = _dh(ref, dev)
    @info "$lab, $name: Float32 vs Float64 max |Δh| = $d m, mass error $(_mass_err(dev, v0, 300.0)), CSI $(_csi(ref, dev))"
    @test d < (amplifies ? 1e-3 : 1e-4)
    @test _mass_err(ref, v0, 300.0) < 1e-12
    @test _mass_err(dev, v0, 300.0) < 1e-12                 # as the Float64 run (rain on Float64 areas, WP D)
    @test _csi(ref, dev) > 0.99
    @test all(isfinite, dev.volume) && all(>=(0.0), dev.volume)
end

@testset "P4 — Float32 does not depend on the datum ($lab, $name)" for (lab, mesh) in _MESHES,
        (name, method, opts, bpos) in _CONFIGS[[1, 3]]
    _, lo, _ = _pair(mesh, method, opts, bpos, F32; z0 = 0.0, T = 120.0)
    _, hi, _ = _pair(mesh, method, opts, bpos, F32; z0 = 1000.0, T = 120.0)
    # the bed offsets are differenced in Float64 before they are rounded, so they carry
    # the datum only through Float64 round-off (1e-13 m at 1000 m)
    @test _dh(lo, hi) < (lab == "A5" && method isa StandardFlow ? 1e-4 : 1e-6)
end

@testset "P5 — Float32 lake at rest at z ≈ 1000 m ($lab, $name)" for (lab, mesh) in _MESHES,
        (name, method, opts, bpos) in _CONFIGS[[1, 3]]
    m = deepcopy(mesh); xm, ym = _xn(m)
    m.static_vars["elevation"] = 1000.0 .+ 0.4 .* sin.(7 .* xm) .* cos.(5 .* ym) .+ 0.3 .* xm
    s = _quiet(() -> initialise_flow_model(m, method; manning_n = 0.03, opts...))
    fill!(s.ghost_cell_bc, Closed)
    s.volume .= (1001.5 .- s.elevation) .* s.cell_area       # level surface, 0.8–1.9 m deep
    s.water_depth .= s.volume ./ s.cell_area
    h0 = copy(s.water_depth); v0 = sum(s.volume)
    _quiet(() -> run_simulation!(s, m, 300.0, 10.0, nothing, :none; method = method, backend = F32))
    @test maximum(abs.(s.water_depth .- h0)) < 2e-6           # round-off of a 1–2 m depth in Float32
    @test abs(sum(s.volume) - v0) < 1e-12 * v0
    q = method isa SWEFlow ? max(maximum(abs, s.qvec_u), maximum(abs, s.qvec_v)) : maximum(abs, s.edges.flux)
    # Float32 round-off of the heads (1e-7 m on a 1–2 m depth) drives discharges of
    # order 1e-5 m²/s on A5 — velocities of 1e-5 m/s; Float64 gives exactly none
    @test q < 1e-4
end

# The η filter's fit at a cell holding a film of ~1e-29 m (the residue that
# positivity-limited drainage leaves in Float32): the neighbours' weights are
# ∝ the face depth, the normal matrix's determinant ∝ its square (≈ 1e-55)
# underflows Float32 to 0, and the fit gave 0/0 = NaN — the first non-finite
# value of the 1 m Carlisle run in Float32 (wps14: cell 13894262, step 2562,
# t = 432.6 s; the values below are that cell's and its neighbours').
function _film_cell(::Type{T}) where {T}
    a = (volume = [3.155443583268228e-29, 0.0, 5.603979465803463e-14, 1.3005905576371162, 0.0],
         water_depth = T[3.167604f-29, 0, 5.625576f-14, 1.3056029f0, 0],
         adj = reshape([2, 3, 4, 5, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0], 4, 5),
         cei = reshape([1, 2, 3, 4, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0], 4, 5),
         ci = [2, 1, 4, 1], zsi = T[0, 0, -1.304719f0, 0], zsj = T[0, 0, 0, -0.00399971f0],
         dzadj = T[0 0 0 0 0; 0 0 0 0 0; -1.304719f0 0 0 0 0; -0.00399971f0 0 0 0 0],
         f_dx = T[0.012761273f0 0 0 0 0; -0.012761281f0 0 0 0 0; -0.9968872f0 0 0 0 0; 0.9968872f0 0 0 0 0],
         f_dy = T[-0.9991077f0 0 0 0 0; 0.9991077f0 0 0 0 0; -0.012789812f0 0 0 0 0; 0.012789591f0 0 0 0 0],
         f_r = zeros(T, 5))
    return a
end

@testset "P14 — Float32 η filter at a film of water: finite (wps14)" begin
    r32 = _eta_residual(RelLevels(), 1, _film_cell(Float32))
    @test isfinite(r32) && r32 == 0.0f0                       # NaN before the fix
    r64 = _eta_residual(RelLevels(), 1, _film_cell(Float64))  # Float64 resolves it: unchanged
    @test isfinite(r64) && abs(r64) < 1e-30
    # a whole step: a flat bed under a 0.5 mm sheet (dry faces: below
    # HFLOW_THRESHOLD, so only the filter acts) with one cell at 3e-29 m
    method, opts, bpos = _std(:recommended)
    m = deepcopy(_MESHES[2][2]); xm, ym = _xn(m)
    m.static_vars["elevation"] = fill(10.0, length(m.cells))
    s = _quiet(() -> initialise_flow_model(m, method; manning_n = 0.03, opts...))
    @test s.eta_filter_cs > 0.0
    fill!(s.ghost_cell_bc, Closed)
    k = argmin(abs.(xm .- 0.5) .+ abs.(ym .- 0.5))
    s.water_depth .= 5e-4; s.water_depth[k] = 3e-29
    s.volume .= s.water_depth .* s.cell_area
    v0 = sum(s.volume)
    _quiet(() -> run_simulation!(s, m, 30.0, 10.0, nothing, :none; method = method, backend = F32))
    @test all(isfinite, s.volume) && all(isfinite, s.water_depth)   # NaN everywhere before the fix
    @test abs(sum(s.volume) - v0) < 1e-12 * v0
end

# ── Float32 limiters (WP D) ─────────────────────────────────────────────────

# One donor (cell 1) among N receivers: edge e joins cells 1 and e + 1, stored
# either way round (flux > 0 runs j → i), and carries a Float32 outflow of the
# donor. Half the trials: outflows of 0.2–1.2 of the donor's volume V each;
# the other half: every face at V/N to Float32 round-off — what the per-face
# volume limiter (Fix B, --limiter hybrid) leaves of a column of water, the
# total within round-off of V
function _star(N, rng)
    flip = rand(rng, Bool, N)
    ci = [flip[e] ? e + 1 : 1 for e in 1:N]; cj = [flip[e] ? 1 : e + 1 for e in 1:N]
    V = 10.0^(6 * rand(rng) - 3) * (1 + rand(rng))
    mag = Float32.(V .* (rand(rng, Bool) ? 0.2 .+ rand(rng, N) : (1 .+ 1e-7 .* randn(rng, N)) ./ N))
    f = [cj[e] == 1 ? mag[e] : -mag[e] for e in 1:N]
    return (cptr = vcat([1, N + 1], N + 1 .+ (1:N)), cedge = vcat(1:N, 1:N), ci = ci, cj = cj,
            volume = vcat(V, zeros(N)), cell_area = ones(Float32, N + 1), water_depth = zeros(Float32, N + 1)), f, V
end
# what the donor would be left with, exactly (< 0: the update's clamp at zero makes water),
# and the total volume after the update against V
function _star_limit(N, rng, ::Type{TO}, filter::Bool) where {TO}
    g, f, V = _star(N, rng)
    if filter
        a = merge(g, (f_flux = f, f_out = zeros(Float32, N + 1)))
        for i in 1:N + 1; _ef_out_k!(i, a); end
        for e in 1:N; _ef_scale_k!(e, a); end
        for i in 1:N + 1; _ef_apply_k!(i, a); end
    else
        a = merge(g, (edge_vol = f, flux = copy(f), out = zeros(TO, N + 1), stats = false, lflag = UInt8[]))
        for i in 1:N + 1; _pos_out_k!(i, a); end
        for e in 1:N; _pos_scale_k!(e, a); end
        for i in 1:N + 1; _gather_std_k!(i, a); end
    end
    return big(V) - sum(big.(abs.(f))), Float64(abs(sum(big.(g.volume)) - V) / V)
end

@testset "P15 — Float32 limiters never over-draw a cell (N = $N)" for N in (3, 4, 5, 7)
    rng = Random.MersenneTwister(15 + N); nt = 4000
    for (lab, filter) in (("positivity", false), ("η filter", true))
        r = [_star_limit(N, rng, Float64, filter) for _ in 1:nt]
        @test all(x -> x[1] >= 0, r)                         # the scaled outflows ≤ the donor's volume, exactly
        @test maximum(x -> x[2], r) < 1e-14                  # so the update conserves, to Float64 round-off
    end
    # Float32 totals and no margin (`_pos_margin(Float32, Float32)` = 1; standard flow until
    # WP D): the rounded outflows exceed the volume in a quarter of the trials, and the clamp
    # makes up the difference — a few 1e-8 of the cell each time
    old = [_star_limit(N, rng, Float32, false) for _ in 1:nt]
    @test count(x -> x[1] < 0, old) > nt ÷ 10
    @test maximum(x -> x[2], old) > 1e-9
end

# Runs that drive the limiters: a rough slope, dry but for columns of water
# 1–2 m deep on one cell in four. At the first steps every face of a column
# carries all it may; later the cells of the dry ground fill and empty.
const _EF_STRONG = ("standard, η filter 2.0", StandardFlow(),
                    merge(scheme_options(:recommended, :standard), (eta_filter = 2.0,)), true)
function _columns(mesh, method, opts, bpos, backend; closed::Bool, T = 600.0)
    BOUNDARY_POSITIVITY[] = bpos
    try
        m = deepcopy(mesh); xm, ym = _xn(m)
        m.static_vars["elevation"] = 3.0 .* (1 .- xm) .+ 0.15 .* sin.(23 .* xm) .* cos.(17 .* ym)
        s = _quiet(() -> initialise_flow_model(m, method; manning_n = 0.03, opts...))
        fill!(s.ghost_cell_bc, closed ? Closed : ZeroGradient)
        s.water_depth .= [(i * 2654435761) % 4 == 0 ? 1.0 + (i % 7) / 7 : 0.0 for i in eachindex(s.volume)]
        s.volume .= s.water_depth .* s.cell_area
        v0 = sum(s.volume)
        _quiet(() -> run_simulation!(s, m, T, 10.0, nothing, :none; method = method, backend = backend))
        return s, abs(sum(s.volume) + s.vol_removed - v0) / v0
    finally
        BOUNDARY_POSITIVITY[] = false
    end
end

@testset "P15 — Float32 limiters in a run: mass as Float64 ($lab, $name)" for (lab, mesh) in _MESHES,
        (name, method, opts, bpos) in vcat(_CONFIGS, [_EF_STRONG])
    for closed in (false, true)
        s64, e64 = _columns(mesh, method, opts, bpos, CPUThreads(); closed)
        s32, e32 = _columns(mesh, method, opts, bpos, F32; closed)
        @info "$lab, $name, $(closed ? "closed" : "open"): columns, mass error Float32 $e32 (Float64 $e64)"
        @test e64 < 1e-12 && e32 < 1e-12
        @test all(isfinite, s32.volume) && all(>=(0.0), s32.volume)
        @test closed ? s32.vol_removed == 0.0 : s32.vol_removed > 0.0
        @test abs(sum(s32.volume) / sum(s64.volume) - 1) < (name == _EF_STRONG[1] ? 0.05 : 0.01)   # the same flood
    end
end

@testset "P6 — refusals" begin
    @test_throws ArgumentError KADevice(KA; precision = Float32, levels = AbsLevels())
    @test_throws ArgumentError KADevice(KA; precision = Float16)
    @test _check_precision(:float64, :cpu, :sgs) === Float64
    @test _check_precision(:float32, :gpu, :standard) === Float32
    @test _check_precision(:float32, :ka_cpu, :swe) === Float32
    @test _check_precision(:float32, :gpu, :sgs) === Float32       # 0.21.0
    @test_throws ArgumentError _check_precision(:float32, :cpu, :standard)
    @test_throws ArgumentError _check_precision(:float32, :cpu, :sgs)
    @test_throws ArgumentError _check_precision(:float16, :gpu, :standard)
end

@testset "P7 — command line: recorded, and --rerun reproduces it" begin
    dir = mktempdir()
    aoi = joinpath(dir, "aoi.geojson")
    write(aoi, """{"type":"FeatureCollection","features":[{"type":"Feature","properties":{},
      "geometry":{"type":"Polygon","coordinates":[[[0.0,0.0],[0.0027,0.0],[0.0027,0.0027],[0.0,0.0027],[0.0,0.0]]]}}]}""")
    run_cli(args) = with_logger(NullLogger()) do
        redirect_stdout(devnull) do
            main(copy(args))
        end
    end
    same(a, b) = FO.frame_times(a) == FO.frame_times(b) &&
                 all(v -> isequal(FO.read_var(a, v), FO.read_var(b, v)), FO.frame_vars(a))
    base = ["--meshgen-cartesian", aoi, "--dx", "25", "--meshout", joinpath(dir, "m.parquet"),
            "--flow-model", "standard", "--rainfall", "40", "--sim-duration", "300", "--output-interval", "60"]
    o32 = joinpath(dir, "f32.h5"); o64 = joinpath(dir, "f64.h5"); r32 = joinpath(dir, "r32.h5")
    run_cli(vcat(base, ["--backend", "ka-cpu", "--precision", "float32", "--output", o32]))
    run_cli(vcat(base, ["--backend", "ka-cpu", "--output", o64]))
    ri = FO.run_info(o32)
    @test ri["precision"] == "float32" && ri["options"]["precision"] == "float32"
    @test FO.run_info(o64)["precision"] == "float64"
    @test ri["summary"]["completed"] == true && ri["summary"]["wall_first5_steps_s"] > 0
    @test abs(ri["summary"]["conservation_error_m3"]) < 1e-12 * ri["summary"]["vol_applied_m3"]
    h32 = FO.read_frame(o32, "water_depth"); h64 = FO.read_frame(o64, "water_depth")
    @test eltype(h32) == Float64                             # output files are Float64
    @test h32 != h64 && maximum(abs.(h32 .- h64)) < 1e-4
    run_cli(["--rerun", o32, "--output", r32])
    @test same(o32, r32) && FO.run_info(r32)["precision"] == "float32"
    # float32 without a device backend is refused before any work is done
    @test_throws ArgumentError run_flood_model(; mesh_source = (:load, joinpath(dir, "m.parquet"), nothing),
                                               flow_method = :standard, precision = :float32,
                                               sim_duration = 10.0)
end

# ── SGS (0.21.0) ────────────────────────────────────────────────────────────

const _SDIR = mktempdir()
const _SP, _SK = 5.0, 5                                   # 5 m pixels, 25 m cells
function _tif(path, z, px)
    ArchGDAL.create(path; driver = ArchGDAL.getdriver("GTiff"), width = size(z, 1), height = size(z, 2),
                    nbands = 1, dtype = Float64) do ds
        ArchGDAL.setgeotransform!(ds, [338500.0, px, 0.0, 557750.0, 0.0, -px])
        ArchGDAL.setproj!(ds, ArchGDAL.toWKT(ArchGDAL.importEPSG(27700)))
        ArchGDAL.write!(ds, z, 1)
    end
    return path
end
_blocks(z) = [sum(z[_SK*c+1:_SK*c+_SK, _SK*r+1:_SK*r+_SK]) / _SK^2
              for c in 0:(size(z, 1) ÷ _SK - 1), r in 0:(size(z, 2) ÷ _SK - 1)]

# the 5 m ground at datum z0 (800 × 600 m): `:pool` a rough bowl, `:channel` a
# valley falling along x with a 20 m channel 1.5 m deep at 14° to the cells
function _sgs_ground(kind, z0)
    rng = Random.MersenneTwister(11)
    z = zeros(160, 120)
    for c in axes(z, 1), r in axes(z, 2)
        x = (c - 0.5) * _SP; y = (r - 0.5) * _SP
        z[c, r] = if kind === :pool
            z0 + 4.0 * (((x - 400) / 300)^2 + ((y - 300) / 220)^2) + 0.6 * sin(x / 37) * cos(y / 23) + 0.4 * rand(rng)
        else
            dn = abs(y - 300 - 0.25 * (x - 400))
            z0 + 3.0 - 0.004 * x + 0.01 * dn + (dn < 10 ? -1.5 : 0.0) + 0.3 * rand(rng)
        end
    end
    return z
end

# the mesh with its SGS tables from the pixels, the state, the point source
function _sgs_case(kind, z0)
    zf = _sgs_ground(kind, z0)
    fine = _tif(joinpath(_SDIR, "$(kind)_$(z0)_5.tif"), zf, _SP)
    coarse = _tif(joinpath(_SDIR, "$(kind)_$(z0)_25.tif"), _blocks(zf), _SK * _SP)
    m = _quiet(() -> generate_cartesian_mesh_raster(coarse))
    _quiet(() -> build_sgs_tables!(m, fine; sampling = :pixels))
    s = _quiet(() -> initialise_flow_model(m, SGSFlow(); manning_n = 0.035, scheme_options(:recommended, :sgs)...))
    fill!(s.ghost_cell_bc, kind === :pool ? Closed : ZeroGradient)
    x = [c.center_lon for c in m.cells]; y = [c.center_lat for c in m.cells]
    k = kind === :pool ? argmin((x .- sum(x) / length(x)) .^ 2 .+ (y .- sum(y) / length(y)) .^ 2) :
                         argmin(s.elevation .+ 1e3 .* (x .- minimum(x)))   # the channel's upper end
    Q = kind === :pool ? 20.0 : 15.0
    return m, s, InjectionPoint(k, s.cell_ids[k], Q, m.cells[k].center_lon, m.cells[k].center_lat), Q
end
_sgs_rain(kind) = kind === :pool ? 0.0 : RAIN
const _SGS_CASES = Dict((k, z0) => _sgs_case(k, z0) for k in (:pool, :channel), z0 in (0.0, 500.0))

const _ST = 1800.0
function _sgs_run(kind, z0, backend; mom = :none)
    m, s0, src, _ = _SGS_CASES[(kind, z0)]
    s = deepcopy(s0)
    mom === :none || (s.sgs_mom = _sgs_mom_work(_swe_face_geometry(m.cells, s.edges), s, mom))
    BOUNDARY_POSITIVITY[] = true                            # (the SGS default, --scheme recommended)
    try
        _quiet(() -> run_simulation!(s, m, _ST, 10.0, nothing, :none; method = SGSFlow(), courant = 0.5,
                                     source_order = :post, rainfall_rate = _sgs_rain(kind),
                                     all_sources = AbstractSource[src], backend = backend))
    finally
        BOUNDARY_POSITIVITY[] = false
    end
    return s
end
_sgs_wse(s) = [s.volume[i] > 0.0 ? wse_from_volume(s.sgs_tables[i], s.volume[i]) : NaN for i in eachindex(s.volume)]
function _sgs_mass_err(kind, z0, s)
    _, s0, _, Q = _SGS_CASES[(kind, z0)]
    vin = sum(s0.volume) + Q * _ST + _sgs_rain(kind) * _ST * sum(s0.cell_area)
    return abs(sum(s.volume) + s.vol_removed - vin) / vin
end
# max |Δη| where both runs are wet (> `h` m), the relative storage difference, the wet cells
function _sgs_diff(ref, s; h = 0.01)
    wet = (ref.water_depth .> h) .& (s.water_depth .> h)
    return maximum(abs.(_sgs_wse(s)[wet] .- _sgs_wse(ref)[wet]); init = 0.0), sum(s.volume) / sum(ref.volume) - 1,
           count(wet)
end
const _SGS_REF = Dict(c => _sgs_run(c..., CPUThreads()) for c in keys(_SGS_CASES))

@testset "P6 — SGS on a device: none and advection (0.22.0) taken" begin
    m, s0, src, _ = _SGS_CASES[(:pool, 0.0)]
    @test DeviceRun(deepcopy(s0), SGSFlow(), F32, AbstractSource[src]) isa DeviceRun{:sgs}
    s = deepcopy(s0)
    s.sgs_mom = _sgs_mom_work(_swe_face_geometry(m.cells, s.edges), s, :advection)
    d = DeviceRun(s, SGSFlow(), F32, AbstractSource[src])
    @test d isa DeviceRun{:sgs} && eltype(d.a.ustar) === Float32 && eltype(d.a.g_nx) === Float32
    @test eltype(d.a.volume) === Float64
    @test DeviceRun(deepcopy(s), SGSFlow(), KADevice(KA), AbstractSource[src]) isa DeviceRun{:sgs}
end

@testset "P9 — SGS: RelLevels in Float64 = AbsLevels to round-off ($kind, z0 = $z0)" for kind in (:pool, :channel),
        z0 in (0.0, 500.0)
    ref = _SGS_REF[(kind, z0)]
    dev = _sgs_run(kind, z0, REL64)
    dη, ds, nwet = _sgs_diff(ref, dev)
    @info "SGS $kind, z0 = $z0 m: RelLevels vs AbsLevels (Float64) max |Δη| = $dη m over $nwet wet cells, " *
          "storage $ds, max |Δh| $(_dh(ref, dev)) m"
    @test nwet > 50
    @test dη < 1e-10 && abs(ds) < 1e-12
    @test _sgs_mass_err(kind, z0, dev) < 1e-12
    @test kind === :pool || abs(dev.vol_removed - ref.vol_removed) <= 1e-9 * ref.vol_removed
end

@testset "P10 — SGS: Float32 against Float64 ($kind, z0 = $z0)" for kind in (:pool, :channel), z0 in (0.0, 500.0)
    ref = _SGS_REF[(kind, z0)]
    dev = _sgs_run(kind, z0, F32)
    dη, ds, nwet = _sgs_diff(ref, dev)
    dη_deep, _, ndeep = _sgs_diff(ref, dev; h = 0.1)
    me = _sgs_mass_err(kind, z0, dev)
    @info "SGS $kind, z0 = $z0 m: Float32 vs Float64 max |Δη| = $dη m over $nwet wet cells " *
          "($dη_deep m over $ndeep deeper than 0.1 m), storage $ds, mass error $me " *
          "(Float64 run: $(_sgs_mass_err(kind, z0, ref)))"
    @test _sgs_mass_err(kind, z0, ref) < 1e-12
    @test me < 1e-12                                       # volume, positivity totals, rain, sources in Float64
    @test dη < 0.01 && dη_deep < 1e-4 && abs(ds) < 1e-5   # (proposed bar: 1 cm, 0.1 %)
    @test _csi(ref, dev) > 0.99
    @test all(isfinite, dev.volume) && all(>=(0.0), dev.volume)
    @test kind === :pool || (dev.vol_removed > 0.0 && abs(dev.vol_removed / ref.vol_removed - 1) < 1e-4)
end

@testset "P11 — SGS: Float32 does not depend on the datum ($kind)" for kind in (:pool, :channel)
    lo = _sgs_run(kind, 0.0, F32); hi = _sgs_run(kind, 500.0, F32)
    # the tables are differenced in Float64 before they are rounded: the datum enters
    # only through Float64 round-off of the ground (1e-13 m at 500 m)
    @test _dh(lo, hi) < 1e-5
end

@testset "P12 — SGS: Float32 lake at rest at z ≈ 1000 m" begin
    zf = _sgs_ground(:pool, 1000.0)
    fine = _tif(joinpath(_SDIR, "lake_5.tif"), zf, _SP)
    m = _quiet(() -> generate_cartesian_mesh_raster(_tif(joinpath(_SDIR, "lake_25.tif"), _blocks(zf), _SK * _SP)))
    _quiet(() -> build_sgs_tables!(m, fine; sampling = :pixels))
    s = _quiet(() -> initialise_flow_model(m, SGSFlow(); manning_n = 0.035, scheme_options(:recommended, :sgs)...))
    fill!(s.ghost_cell_bc, Closed)
    η = 1002.5                                              # partly wet cells around a deep middle
    for (i, t) in enumerate(s.sgs_tables)                   # volume at η (the inverse of wse_from_volume)
        s.volume[i] = η <= t.z_min ? 0.0 : η >= t.z_max ? t.vol_curve[end] + (η - t.z_max) * t.cell_area :
            (k = clamp(searchsortedlast(t.elev_bins, η), 1, length(t.elev_bins) - 1);
             t.vol_curve[k] + (η - t.elev_bins[k]) / (t.elev_bins[k+1] - t.elev_bins[k]) * (t.vol_curve[k+1] - t.vol_curve[k]))
        s.water_depth[i] = s.volume[i] > 0.0 ? wse_from_volume(t, s.volume[i]) - t.z_min : 0.0
    end
    v0 = sum(s.volume); wet = s.volume .> 0.0
    @test 50 < count(wet) < length(wet)
    _quiet(() -> run_simulation!(s, m, 300.0, 10.0, nothing, :none; method = SGSFlow(), courant = 0.5,
                                 source_order = :post, backend = F32))
    w = _sgs_wse(s)
    @test maximum(abs.(w[wet] .- η)) < 1e-5                 # round-off of the tables' levels in Float32
    @test abs(sum(s.volume) - v0) < 1e-12 * v0
    @test maximum(abs, s.edges.flux_Q) < 1e-3               # m³/s through 25 m faces: speeds < 1e-5 m/s
end

# ── SGS with --sgs-momentum advection (0.22.0) ─────────────────────────────

const _ADV_REF = Dict(c => _sgs_run(c..., CPUThreads(); mom = :advection) for c in keys(_SGS_CASES))

@testset "P13 — SGS advection: RelLevels in Float64 = AbsLevels to round-off ($kind, z0 = $z0)" for
        kind in (:pool, :channel), z0 in (0.0, 500.0)
    ref = _ADV_REF[(kind, z0)]
    dev = _sgs_run(kind, z0, REL64; mom = :advection)
    dη, ds, nwet = _sgs_diff(ref, dev)
    @info "SGS advection $kind, z0 = $z0 m: RelLevels vs AbsLevels (Float64) max |Δη| = $dη m over $nwet wet " *
          "cells, storage $ds, max |Δh| $(_dh(ref, dev)) m"
    @test nwet > 50
    @test dη < 1e-9 && abs(ds) < 1e-12
    @test _sgs_mass_err(kind, z0, dev) < 1e-12
    @test kind === :pool || abs(dev.vol_removed - ref.vol_removed) <= 1e-9 * ref.vol_removed
end

@testset "P13 — SGS advection: Float32 against Float64 ($kind, z0 = $z0)" for kind in (:pool, :channel),
        z0 in (0.0, 500.0)
    ref = _ADV_REF[(kind, z0)]
    dev = _sgs_run(kind, z0, F32; mom = :advection)
    dη, ds, nwet = _sgs_diff(ref, dev)
    dη_deep, _, ndeep = _sgs_diff(ref, dev; h = 0.1)
    me = _sgs_mass_err(kind, z0, dev)
    @info "SGS advection $kind, z0 = $z0 m: Float32 vs Float64 max |Δη| = $dη m over $nwet wet cells " *
          "($dη_deep m over $ndeep deeper than 0.1 m), storage $ds, mass error $me " *
          "(Float64 run: $(_sgs_mass_err(kind, z0, ref)))"
    @test _sgs_mass_err(kind, z0, ref) < 1e-12
    @test me < 1e-12
    @test dη < 0.01 && dη_deep < 1e-4 && abs(ds) < 1e-5   # (the bar of P10)
    @test _csi(ref, dev) > 0.99
    @test all(isfinite, dev.volume) && all(>=(0.0), dev.volume) && all(isfinite, dev.edges.flux_Q)
    @test kind === :pool || (dev.vol_removed > 0.0 && abs(dev.vol_removed / ref.vol_removed - 1) < 1e-4)
end

@testset "P13 — SGS advection: Float32 does not depend on the datum ($kind)" for kind in (:pool, :channel)
    lo = _sgs_run(kind, 0.0, F32; mom = :advection); hi = _sgs_run(kind, 500.0, F32; mom = :advection)
    @test _dh(lo, hi) < 1e-5
end

@testset "P13 — SGS advection: Float32 lake at rest at z ≈ 1000 m" begin
    zf = _sgs_ground(:pool, 1000.0)
    fine = _tif(joinpath(_SDIR, "lake_adv_5.tif"), zf, _SP)
    m = _quiet(() -> generate_cartesian_mesh_raster(_tif(joinpath(_SDIR, "lake_adv_25.tif"), _blocks(zf), _SK * _SP)))
    _quiet(() -> build_sgs_tables!(m, fine; sampling = :pixels))
    s = _quiet(() -> initialise_flow_model(m, SGSFlow(); manning_n = 0.035, scheme_options(:recommended, :sgs)...,
                                           sgs_momentum = :advection))
    fill!(s.ghost_cell_bc, Closed)
    η = 1002.5
    for (i, t) in enumerate(s.sgs_tables)
        s.volume[i] = η <= t.z_min ? 0.0 : η >= t.z_max ? t.vol_curve[end] + (η - t.z_max) * t.cell_area :
            (k = clamp(searchsortedlast(t.elev_bins, η), 1, length(t.elev_bins) - 1);
             t.vol_curve[k] + (η - t.elev_bins[k]) / (t.elev_bins[k+1] - t.elev_bins[k]) * (t.vol_curve[k+1] - t.vol_curve[k]))
        s.water_depth[i] = s.volume[i] > 0.0 ? wse_from_volume(t, s.volume[i]) - t.z_min : 0.0
    end
    v0 = sum(s.volume); wet = s.volume .> 0.0
    @test 50 < count(wet) < length(wet)
    _quiet(() -> run_simulation!(s, m, 300.0, 10.0, nothing, :none; method = SGSFlow(), courant = 0.5,
                                 source_order = :post, backend = F32))
    w = _sgs_wse(s)
    @test maximum(abs.(w[wet] .- η)) < 1e-5
    @test abs(sum(s.volume) - v0) < 1e-12 * v0
    @test maximum(abs, s.edges.flux_Q) < 1e-3
end

if get(ENV, "FLOODA5_TEST_GPU", "") == "1"
    gpu32 = _cuda_backend(; precision = Float32)
    @testset "P8 — GPU Float32 against Float64 CPU ($lab, $name)" for (lab, mesh) in _MESHES,
            (name, method, opts, bpos) in _CONFIGS[[1, 3]]
        ref, dev, v0 = Base.invokelatest(_pair, mesh, method, opts, bpos, gpu32)
        amplifies = lab == "A5" && method isa StandardFlow
        @info "$lab, $name: GPU Float32 vs CPU Float64 max |Δh| = $(_dh(ref, dev)) m"
        @test _dh(ref, dev) < (amplifies ? 1e-3 : 1e-4)
        @test _mass_err(dev, v0, 300.0) < 1e-12
        @test _csi(ref, dev) > 0.99
    end
    @testset "P8 — GPU Float32 limiters in a run: mass as Float64 ($lab, $name)" for (lab, mesh) in _MESHES,
            (name, method, opts, bpos) in vcat(_CONFIGS[[1, 3, 4]], [_EF_STRONG])
        s32, e32 = Base.invokelatest(_columns, mesh, method, opts, bpos, gpu32; closed = false)
        @info "$lab, $name: GPU Float32 columns, mass error $e32"
        @test e32 < 1e-12 && all(isfinite, s32.volume) && all(>=(0.0), s32.volume)
    end
    @testset "P8 — GPU Float32 against Float64 CPU (SGS $kind, z0 = 500)" for kind in (:pool, :channel)
        dev = Base.invokelatest(_sgs_run, kind, 500.0, gpu32)
        dη, ds, _ = _sgs_diff(_SGS_REF[(kind, 500.0)], dev)
        dη_deep, _, _ = _sgs_diff(_SGS_REF[(kind, 500.0)], dev; h = 0.1)
        @info "SGS $kind: GPU Float32 vs CPU Float64 max |Δη| = $dη m ($dη_deep deeper than 0.1 m), storage $ds"
        @test _sgs_mass_err(kind, 500.0, dev) < 1e-12
        @test dη < 0.01 && dη_deep < 1e-4 && abs(ds) < 1e-5
    end
    @testset "P8 — GPU Float32 against Float64 CPU (SGS advection $kind, z0 = 500)" for kind in (:pool, :channel)
        dev = Base.invokelatest(_sgs_run, kind, 500.0, gpu32; mom = :advection)
        dη, ds, _ = _sgs_diff(_ADV_REF[(kind, 500.0)], dev)
        dη_deep, _, _ = _sgs_diff(_ADV_REF[(kind, 500.0)], dev; h = 0.1)
        @info "SGS advection $kind: GPU Float32 vs CPU Float64 max |Δη| = $dη m ($dη_deep deeper than 0.1 m), storage $ds"
        @test _sgs_mass_err(kind, 500.0, dev) < 1e-12
        @test dη < 0.01 && dη_deep < 1e-4 && abs(ds) < 1e-5
    end
end

println("\nPrecision tests complete.")
