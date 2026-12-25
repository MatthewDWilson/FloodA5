# test/test_threaded_passes.jl
# ----------------------------
# Audit WP C (2026-12): the per-step CPU passes outside the flux kernels run on
# the CPU threads, bit for bit as the serial loops they replaced (frozen here).
#
#   P1  `_cfl_dt_local` == the serial loop of 0.29.0 (`===`): standard flow
#       (with and without `cell_length`, a NaN depth), SGS before the first
#       step (no faces yet) and after it, SGS `--sgs-momentum advection`, and
#       with the 0.23.0 fixes (the residence-time rate)
#   P2  the sources' passes: `_apply_sources_post!` (uniform rain, a rain
#       series; standard and SGS depth sync), `_add_sources!` (uniform rain,
#       a series) and the run loop's depth sync `_sync_depths!` == serial
#   P3  `_count_wet` == `count(!=(0), v)` (NaN counts) and `_rate_max` == the
#       serial `>` maximum (NaN ignored), across chunk bounds
#   P4  the geometry-version counter: after `geometry_changed!` the active-edge
#       set restarts from a full pass, and a run whose bed changes mid-run in
#       list mode equals the frozen reference step
#
#   FLOODA5_NO_VIS=1 julia --project=. -t 4 test/test_threaded_passes.jl

ENV["FLOODMODEL_INCLUDE_ONLY"] = "1"
include(joinpath(@__DIR__, "..", "FloodModel.jl"))
ENV["FLOODMODEL_INCLUDE_ONLY"] = ""

using Test, Logging

_quiet(f) = with_logger(f, SimpleLogger(stderr, Logging.Error))
const _R = A5Grid._EARTH_R
_deg(m) = rad2deg(m / _R)

# ── the serial loops of 0.29.0 (frozen) ────────────────────────────────────

function _cfl_dt_local_serial(state::FlowState, method::FlowMethod, courant::Float64)::Float64
    is_sgs   = method isa SGSFlow && !isempty(state.sgs_tables)
    has_len  = length(state.cell_length) == length(state.cell_ids)
    rate_max = 0.0
    ws = state.ws
    faces = is_sgs && length(ws.face_A) == state.edges.n_edges &&
            length(ws.cptr) == length(state.cell_ids) + 1
    sm = is_sgs ? state.sgs_mom : nothing
    adv = sm !== nothing && sm.mode === :advection && faces
    res = adv && sm.residence > 0.0
    for i in eachindex(state.cell_ids)
        h = state.water_depth[i]
        h > 1e-4 || continue
        ub = 0.0
        rf = 0.0; rr = 0.0
        if is_sgs
            tbl = state.sgs_tables[i]
            if !isnan(tbl.z_min)
                if faces
                    awt = wetted_area_from_wse(tbl, tbl.z_min + h)
                    aw = max(awt, SGS_CFL_AREA_FLOOR * tbl.cell_area)
                    r = _sgs_face_rate(i, ws.cptr, ws.cedge, ws.face_A, state.edges.L, aw)
                    r > rate_max && (rate_max = r)
                    rf = r
                    adv && (ub = _sgs_mom_speed(state, ws, sm, i, aw))
                    res && (rr = _sgs_mom_res_rate(state, ws, sm, i, aw, awt))
                end
                h = _sgs_cfl_depth(tbl, state.volume[i], h)
            end
            if !(h > 1e-4)
                res && (rr = min(rr, SGS_RES_CAP * rf); rr > rate_max && (rate_max = rr))
                continue
            end
        end
        ℓ = has_len ? state.cell_length[i] : sqrt(state.cell_area[i])
        if !(ℓ > 0.0)
            res && (rr = min(rr, SGS_RES_CAP * rf); rr > rate_max && (rate_max = rr))
            continue
        end
        rate = adv ? (ub + sqrt(_G * h)) / ℓ : sqrt(_G * h) / ℓ
        rate > rate_max && (rate_max = rate)
        res && (rr = min(rr, SGS_RES_CAP * max(rf, rate)); rr > rate_max && (rate_max = rr))
    end
    rate_max > 0.0 || return 60.0
    return courant / rate_max
end

function _sync_serial!(state, i, sgs)
    if sgs
        tbl = state.sgs_tables[i]
        state.water_depth[i] = isnan(tbl.z_min) ? 0.0 :
                               max(0.0, wse_from_volume(tbl, state.volume[i]) - tbl.z_min)
    else
        A = state.cell_area[i]
        A > 0.0 && (state.water_depth[i] = state.volume[i] / A)
    end
end

function _sources_post_serial!(state, rainfall_rate, sources, t, dt, sgs; rainfall = nothing,
                               rain_area = state.cell_area)
    if rainfall_rate > 0.0
        for i in eachindex(state.cell_ids)
            state.volume[i] += rainfall_rate * dt * rain_area[i]
            _sync_serial!(state, i, sgs)
        end
    end
    if rainfall !== nothing
        d = rain_depth(rainfall, t, t + dt)         # (a RainfallSeries)
        if d > 0.0
            for i in eachindex(state.cell_ids)
                state.volume[i] += d * rain_area[i]
            end
        end
        for i in eachindex(state.cell_ids)
            _sync_serial!(state, i, sgs)
        end
    end
    for src in sources
        apply_source!(state, src, t, dt)
        hasproperty(src, :cell_index) && _sync_serial!(state, src.cell_index, sgs)
    end
    return nothing
end

# ── fixtures ───────────────────────────────────────────────────────────────

# a Cartesian grid of k × k cells, 25 m: a sloping bed with a bump, a lake
# where the bed is below 0.5 m, open boundaries (as test_checkpoint.jl)
function _state(k; kw...)
    m = _quiet(() -> generate_cartesian_mesh_bounds(0.0, 0.0, (k + 0.5) * _deg(25.0),
                                                    (k + 0.5) * _deg(25.0), 25.0; lat_ref = 0.0))
    x = [c.center_lon for c in m.cells]; y = [c.center_lat for c in m.cells]
    xm = (x .- minimum(x)) ./ (maximum(x) - minimum(x)); ym = (y .- minimum(y)) ./ (maximum(y) - minimum(y))
    m.static_vars["elevation"] = 2.0 .* (1 .- xm) .+ 0.5 .* exp.(-((xm .- 0.4) .^ 2 .+ (ym .- 0.5) .^ 2) ./ 0.01)
    s = _quiet(() -> initialise_flow_model(m, StandardFlow(); manning_n = 0.03, kw...))
    fill!(s.ghost_cell_bc, ZeroGradient)
    s.volume .= max.(0.5 .- s.elevation, 0.0) .* s.cell_area
    s.water_depth .= s.volume ./ s.cell_area
    return m, s
end

function _sgs!(s; fA = 10.0)
    nb = 8; nsl = s.max_neighbours
    s.sgs_tables = [begin
        z = s.elevation[i]; A = s.cell_area[i]
        eb = collect(range(z, z + 2.0; length = nb))
        SGSTable(eb, A .* (eb .- z) .* (1 .+ 0.1 .* (eb .- z)), fill(A, nb), A, z, z + 2.0,
                 repeat(fA .* (eb .- z) .+ 0.5, 1, nsl), repeat(10.0 .+ 2.0 .* (eb .- z), 1, nsl))
    end for i in eachindex(s.cell_ids)]
    for i in eachindex(s.cell_ids); _sync_serial!(s, i, true); end
    return s
end

function _adv!(m, s; fixes = false)
    for (i, t) in enumerate(s.sgs_tables)
        f = (t.z_max .- t.elev_bins) ./ (t.z_max - t.z_min)
        t.wet_cx .= (3.0 + sin(i)) .* f; t.wet_cy .= -2.0 .* cos(0.7i) .* f
    end
    s.sgs_mom = _sgs_mom_work(_swe_face_geometry(m.cells, s.edges), s, :advection)
    fixes && _sgs_mom_options!(s.sgs_mom; inflow = :speedcap, dt = :area, residence = 1.0)
    return s
end

_std_opts = scheme_options(:recommended, :standard)
_sgs_opts = scheme_options(:recommended, :sgs)

# an inflow upslope so that water moves (and partly wet cells appear)
function _run!(s, sgs, nstep)
    k = argmax(s.elevation .* (s.elevation .< 1.2))
    for _ in 1:nstep
        s.volume[k] += 3.0 * 0.5
        if sgs
            _sync_serial!(s, k, true)
            step_sgs!(s, 0.5; velocity = false)
        else
            for i in eachindex(s.volume); _sync_serial!(s, i, false); end
            step_standard!(s, 0.5; velocity = false)
        end
    end
    return s
end

# ── P1 ─────────────────────────────────────────────────────────────────────

@testset "P1 — threaded _cfl_dt_local == serial ($lab)" for lab in
        ("standard", "standard no cell_length", "sgs first step", "sgs", "sgs advection", "sgs advection fixes")
    sgs = startswith(lab, "sgs")
    m, s = _state(40; (sgs ? _sgs_opts : _std_opts)...)
    method = sgs ? SGSFlow() : StandardFlow()
    sgs && _sgs!(s)
    startswith(lab, "sgs advection") && _adv!(m, s; fixes = lab == "sgs advection fixes")
    lab == "sgs first step" || _run!(s, sgs, 40)
    lab == "standard no cell_length" && empty!(s.cell_length)    # (ℓ = √A)
    sgs || (s.water_depth[7] = NaN)                  # skipped by both
    if sgs && lab != "sgs first step"
        @test length(s.ws.cptr) == length(s.cell_ids) + 1   # the faces are read
    end
    for c in (0.5, 0.7)
        a = _cfl_dt_local(s, method, c); b = _cfl_dt_local_serial(s, method, c)
        @test a === b
        @test a < 60.0
    end
    # all dry: the safe default
    s2 = deepcopy(s); fill!(s2.water_depth, 0.0); fill!(s2.volume, 0.0)
    @test _cfl_dt_local(s2, method, 0.5) === _cfl_dt_local_serial(s2, method, 0.5) === 60.0
end

# ── P2 ─────────────────────────────────────────────────────────────────────

@testset "P2 — sources' passes == serial (sgs = $sgs)" for sgs in (false, true)
    m, s = _state(40; (sgs ? _sgs_opts : _std_opts)...)
    sgs && _sgs!(s)
    _run!(s, sgs, 10)
    k = argmax(s.elevation)
    srcs = AbstractSource[InjectionPoint(k, s.cell_ids[k], 5.0, m.cells[k].center_lon, m.cells[k].center_lat)]
    rs = RainfallSeries([0.0, 100.0, 300.0], [10.0, 40.0, 5.0] ./ 3.6e6)
    area = copy(s.cell_area); area[3] = 0.0           # an inert cell
    for (rate, rain) in ((12.0 / 3.6e6, nothing), (0.0, rs), (7.0 / 3.6e6, rs))
        a = deepcopy(s); b = deepcopy(s)
        _apply_sources_post!(a, rate, srcs, 50.0, 0.7, sgs; rainfall = rain, rain_area = area)
        _sources_post_serial!(b, rate, srcs, 50.0, 0.7, sgs; rainfall = rain, rain_area = area)
        @test a.volume == b.volume && a.water_depth == b.water_depth
        @test a.volume != s.volume
        a = deepcopy(s); b = deepcopy(s)
        _add_sources!(a, rate, srcs, 50.0, 0.7; rainfall = rain, rain_area = area)
        _sources_post_serial!(b, rate, srcs, 50.0, 0.7, sgs; rainfall = rain, rain_area = area)
        @test a.volume == b.volume
    end
    if !sgs                                           # the run loop's depth sync
        a = deepcopy(s); b = deepcopy(s)
        a.volume .*= 1.37; b.volume .*= 1.37; a.cell_area[5] = 0.0; b.cell_area[5] = 0.0
        _sync_depths!(a, false)
        for i in eachindex(b.volume); _sync_serial!(b, i, false); end
        @test a.water_depth == b.water_depth
    end
end

# ── P3 ─────────────────────────────────────────────────────────────────────

function _max_serial(v)
    m = 0.0
    for x in v; x > m && (m = x); end
    return m
end

@testset "P3 — threaded wet-cell count and rate maximum" begin
    ws = StepWorkspace()
    C = _CELL_CHUNK
    for n in (1, 100, C - 1, C, C + 1, 5C + 17)
        v = zeros(n)
        v[1:3:end] .= 1.0; n >= 10 && (v[10] = NaN); v[end] = -0.0
        @test _count_wet(v, ws) == count(x -> x != 0.0, v)
        r = abs.(sin.(1:n)) .* 1e-3
        n >= 10 && (r[10] = NaN); n >= 20 && (r[20] = 0.0)
        @test _rate_max(r, ws) === _max_serial(r)
        r[end] = 7.0                                  # in the last (short) chunk
        @test _rate_max(r, ws) === 7.0
        @test _rate_max(fill(NaN, n), ws) === 0.0 && _rate_max(zeros(n), ws) === 0.0
    end
end

# ── P4 ─────────────────────────────────────────────────────────────────────

@testset "P4 — geometry-version counter" begin
    _, a = _state(40; scheme_options(:v02, :standard)...)
    _, b = _state(40; scheme_options(:v02, :standard)...)
    ACTIVE_MAX_FRACTION[] = 1.0                       # list mode whenever possible
    try
        k = argmax(a.elevation .* (a.elevation .< 1.2))
        bump = findall(x -> 0.9 < x < 1.0, a.elevation)
        n_list = 0
        for step in 1:120
            if step == 60          # the bed changes mid-run (raised above the sills: dry-live faces)
                for s in (a, b); s.elevation[bump] .+= 0.05; end
                v = a.ws.geo_version
                geometry_changed!(a)
                @test a.ws.geo_version == v + 1
            end
            for s in (a, b)
                s.volume[k] += 3.0 * 0.5
                s.water_depth .= s.volume ./ s.cell_area
            end
            step_standard!(a, 0.5); step_standard_reference!(b, 0.5)
            step == 60 && @test a.ws.n_act == 0 && a.ws.geo_seen == a.ws.geo_version   # a full pass
            a.ws.n_act > 0 && (n_list += 1)
        end
        @test n_list > 50                              # list mode was exercised
        @test a.volume == b.volume && a.edges.flux == b.edges.flux && a.vol_removed == b.vol_removed
    finally
        ACTIVE_MAX_FRACTION[] = 0.5
    end
end

println("\nThreaded-passes tests complete (threads = $(Threads.nthreads())).")
