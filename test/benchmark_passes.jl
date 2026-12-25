# test/benchmark_passes.jl
# ------------------------
# Audit WP C (2026-12): the per-step CPU passes outside the flux kernels —
# the local CFL rate, rain with the depth sync, the run loop's depth sync and
# the active set's geometry key + wet count — as the serial loops of 0.29.0
# (frozen copies below) against the threaded passes, on the same states in
# one process; and the step itself. Median of repeats, ms per call.
#
#   FLOODA5_NO_VIS=1 julia --project=. -t 16 test/benchmark_passes.jl

ENV["FLOODMODEL_INCLUDE_ONLY"] = "1"
include(joinpath(@__DIR__, "..", "FloodModel.jl"))
ENV["FLOODMODEL_INCLUDE_ONLY"] = ""
using Logging, Printf, Statistics
_quiet(f) = with_logger(f, SimpleLogger(stderr, Logging.Error))

function _cfl_serial(state::FlowState, method::FlowMethod, courant::Float64)::Float64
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
function _rain_serial!(state, rate, dt, sgs, area = state.cell_area)
    for i in eachindex(state.cell_ids)
        state.volume[i] += rate * dt * area[i]
        _sync_serial!(state, i, sgs)
    end
end
_depth_serial!(s) = for i in eachindex(s.cell_ids)
    s.cell_area[i] > 0.0 && (s.water_depth[i] = s.volume[i] / s.cell_area[i])
end
function _key_count_serial(s)       # 0.29.0's per-step geometry key and wet count
    E = s.edges
    key = sum(s.elevation) + sum(view(E.sill, 1:E.n_edges)) + sum(s.cell_area)
    return key, count(v -> v != 0.0, s.volume)
end

# a square grid of 10 m cells on a slope, wet up to `wet_frac` of its width;
# SGS: synthetic prismatic tables (as test_wp4_stage2.jl)
function grid_state(n; wet_frac = 1.0, sgs = false)
    DX = 10.0; d = rad2deg(DX / A5Grid._EARTH_R)
    mesh = _quiet(() -> generate_cartesian_mesh_bounds(0.0, 0.0, (n - 0.5) * d, (n - 0.5) * d, DX; lat_ref = 0.0))
    x = [c.center_lon for c in mesh.cells] ./ ((n - 0.5) * d)
    z = 0.5 .* (1 .- x)
    mesh.static_vars["elevation"] = z
    kw = sgs ? scheme_options(:recommended, :sgs) : scheme_options(:recommended, :standard)
    s = _quiet(() -> initialise_flow_model(mesh, StandardFlow(); manning_n = 0.03, kw...))
    fill!(s.ghost_cell_bc, ZeroGradient)
    s.volume .= max.([xi < wet_frac ? (1.0 + 0.5 * (1 - xi) - z[i]) : 0.0 for (i, xi) in enumerate(x)], 0.0) .* s.cell_area
    s.water_depth .= s.volume ./ s.cell_area
    if sgs
        nb = 6; nsl = s.max_neighbours
        s.sgs_tables = [begin
            zi = z[i]; A = s.cell_area[i]; eb = collect(range(zi, zi + 3.0; length = nb))
            SGSTable(eb, A .* (eb .- zi) .* (1 .+ 0.1 .* (eb .- zi)), fill(A, nb), A, zi, zi + 3.0,
                     repeat(10.0 .* (eb .- zi) .+ 0.5, 1, nsl), repeat(10.0 .+ 2.0 .* (eb .- zi), 1, nsl))
        end for i in eachindex(s.cell_ids)]
        for i in eachindex(s.cell_ids); _sync_serial!(s, i, true); end
    end
    return s
end

med(f; reps = 30) = (f(); f(); 1e3 * median([@elapsed(f()) for _ in 1:reps]))

println("threads = $(Threads.nthreads())")
BOUNDARY_POSITIVITY[] = true
@printf("%-18s %8s | %17s | %17s | %17s | %17s | %8s\n", "state", "cells", "CFL ser/thr ms",
        "rain+sync ser/thr", "depth sync ser/thr", "key+count ser/thr", "step ms")
for (lab, n, wf, sgs) in [("std 1024² wet", 1024, 1.0, false), ("std 1024² 30%", 1024, 0.3, false),
                          ("sgs 512² wet", 512, 1.0, true), ("sgs 512² 30%", 512, 0.3, true)]
    s = grid_state(n; wet_frac = wf, sgs)
    m = sgs ? SGSFlow() : StandardFlow()
    step!(s) = sgs ? step_sgs!(s, 0.05; velocity = false) : step_standard!(s, 0.05; velocity = false)
    _quiet(() -> step!(s))
    _cfl_dt_local(s, m, 0.5) === _cfl_serial(s, m, 0.5) || error("CFL step differs from the serial loop")
    c_s = med(() -> _cfl_serial(s, m, 0.5)); c_t = med(() -> _cfl_dt_local(s, m, 0.5))
    r_s = med(() -> _rain_serial!(s, 1e-9, 0.05, sgs))
    r_t = med(() -> _apply_sources_post!(s, 1e-9, AbstractSource[], 0.0, 0.05, sgs))
    d_s = med(() -> _depth_serial!(s)); d_t = med(() -> _sync_depths!(s, false))
    k_s = med(() -> _key_count_serial(s)); k_t = med(() -> _count_wet(s.volume, s.ws))
    t_step = _quiet(() -> med(() -> step!(s); reps = 20))
    @printf("%-18s %8d | %8.3f %8.3f | %8.3f %8.3f | %8.3f %8.3f | %8.3f %8.3f | %8.2f\n", lab, length(s.volume),
            c_s, c_t, r_s, r_t, d_s, d_t, k_s, k_t, t_step)
end
