# surfacewater/device_run.jl
# --------------------------
# WP5 (2026-10): the time loop's per-step work on a compute device
# (`run_simulation!(…; backend = KADevice(…))`, `--backend gpu`).
#
# The solver state lives on the device for the whole run: Δt, rainfall,
# point sources, the depth sync and the step itself are device kernels. The
# host keeps the FlowState for I/O and copies the state back only when it
# needs it (output frames, the visualiser, the log lines; `_device_sync!`).
# Point-source volumes are evaluated on the host each step (hydrograph
# interpolation) and added on the device in source order by a one-thread
# kernel, so cells fed by several sources get the same sum as on the CPU.
#
# Solvers: `--flow-model swe` (stage 1), `standard` (stage 2; the options
# listed in surfacewater/std_device.jl) and `sgs` (stage 3, local CFL).
# Not on a device: --limiter-stats, legacy CFL, cell/blend momentum.
#
# 0.6.0: the backend's working precision (`--precision`, precision.jl). In
# Float32 the device arrays are Float32 copies, the volume and the outflow
# totals Float64; the host FlowState stays Float64. 0.21.0: SGS too (its
# tables relative to each cell's datum, sgs_device.jl), with its rain areas
# kept in Float64. 0.22.0: SGS with `--sgs-momentum advection` (its kernel
# bodies shared with the CPU, surfacewater/sgs_momentum.jl). WP D (2026-12):
# rain areas and gridded rain rates in Float64 for standard flow and SWE too.

struct DeviceRun{K, B<:ComputeBackend, AT, VI, VF, VA}
    be         :: B
    a          :: AT                      # the solver's arrays on the device
    src_cell   :: VI                      # point sources: cell index (0 = nothing this step)
    src_inc    :: VF                      # point sources: volume added this step (m³)
    src_cell_h :: Vector{Int}             # host staging for the two above
    src_inc_h  :: Vector{Float64}
    removed    :: Base.RefValue{Float64}  # SWE: boundary outflow so far (state.vol_removed)
    glptr      :: Vector{Int}             # standard/SGS: Phase D level bounds (host)
    rain_A     :: VA                      # the areas rain falls on (rain_cell_area): the solver's
                                          # own cell areas unless the mesh has inert cells
end

"""
    DeviceRun(state, method, backend, sources; rain_area = state.cell_area) → DeviceRun

Copy the solver's arrays to the device. `SWEFlow`, `StandardFlow` (edge
momentum, local CFL) and `SGSFlow` (local CFL; `--sgs-momentum` none or
advection) are supported. `rain_area`
(`rain_cell_area`): the areas rain falls on; a copy goes to the device only
when it is not `state.cell_area` itself (a mesh with inert cells) or the
working precision is Float32 (the rain areas stay Float64).
"""
function DeviceRun(state::FlowState, method::FlowMethod, be::ComputeBackend, sources;
                   rain_area::AbstractVector{Float64} = state.cell_area)
    for s in sources
        s isa Union{InflowPoint, InjectionPoint, RainPoint} ||
            throw(ArgumentError("source type $(typeof(s)) is not supported on a device backend"))
    end
    ns = length(sources)
    T = _precision(be); lev = _levels(be)
    prep(a) = to_device(be, _to_precision(T, a))
    function stage(K, a)
        # The rain areas in Float64 at any precision: rain then adds what the host's
        # accounting counts (SGS since 0.21.0; standard flow and SWE since WP D —
        # their Float32 areas, each off by up to 6e-8 of itself, left the mass
        # balance open by ~1e-8 of the rain). Float64 runs use the solver's own
        # areas, as before, unless the mesh has inert cells
        rA = rain_area === state.cell_area && T === Float64 ?
             (K === :swe ? a.A : a.cell_area) : to_device(be, rain_area)
        return DeviceRun{K, typeof(be), typeof(a), typeof(to_device(be, zeros(Int, 0))),
                         typeof(to_device(be, zeros(0))), typeof(rA)}(
            be, a, to_device(be, zeros(Int, ns)), to_device(be, zeros(ns)),
            zeros(Int, ns), zeros(ns), Ref(state.vol_removed),
            method isa SWEFlow ? Int[1] :
            _ghost_schedule([g.cell_index for g in state.ghost_edges],
                            [g.interior_nb_idx for g in state.ghost_edges], state.ghost_cell_bc)[2],
            rA)
    end
    if method isa SWEFlow
        sw = state.swe
        @inbounds for k in eachindex(sw.gbc); sw.gbc[k] = _swe_bc_code(state.ghost_cell_bc[k]); end
        return stage(:swe, prep(_swe_args(state; lev = lev)))
    elseif method isa StandardFlow
        state.momentum_model === :edge ||
            throw(ArgumentError("a device backend supports --momentum-model edge only"))
        state.cfl_mode === :local ||
            throw(ArgumentError("a device backend supports --cfl-mode local only"))
        return stage(:std, prep(_std_device_args(state; lev = lev)))
    elseif method isa SGSFlow
        state.cfl_mode === :local ||
            throw(ArgumentError("a device backend supports --cfl-mode local only"))
        return stage(:sgs, prep(_sgs_device_args(state; lev = lev)))
    end
    throw(ArgumentError("flow method $(typeof(method)) is not supported on a device backend"))
end

_dev_V(dev::DeviceRun{:swe}) = dev.a.V
_dev_V(dev::DeviceRun) = dev.a.volume
_dev_A(dev::DeviceRun{:swe}) = dev.a.A
_dev_A(dev::DeviceRun) = dev.a.cell_area
_dev_rain_A(dev::DeviceRun) = dev.rain_A        # the areas rain falls on (0.20.0: 0 on inert cells)

@inline function _rain_k!(i, V, A, r)
    @inbounds V[i] += r * A[i]
    return nothing
end

@inline function _point_src_k!(k, V, cell, inc)
    @inbounds begin
        c = cell[k]
        c > 0 && (V[c] += inc[k])
    end
    return nothing
end

# 0.11.2: time-varying rain (boundaryinputs/rainfall.jl). A uniform series adds
# the step's depth (the exact integral of its rate) times the area, as --rainfall.
function _device_rain!(dev::DeviceRun, r::RainfallSeries, t::Float64, dt::Float64; V = _dev_V(dev))
    d = rain_depth(r, t, t + dt)
    d > 0.0 && foreach_index!(dev.be, length(V), _rain_k!, V, _dev_rain_A(dev), d)
    return nothing
end

# Gridded rain: the cells' rates of a layer, in Float64 at any working
# precision (as the rain areas: the host's accounting integrates these numbers),
# uploaded at a run's first step (rain_reset! at its start) and whenever the
# layers change (two device slots, as the host cache). Step: a step adds
# r_i·s·A_i for each interval it overlaps by s; linear: (r_ik·sa + r_ik2·sb)·A_i
# for each piece between layer times (boundaryinputs/rainfall_grid.jl).
@inline function _rain_field_k!(i, V, A, r, s)
    @inbounds V[i] += r[i] * s * A[i]
    return nothing
end
@inline function _rain_field2_k!(i, V, A, ra, sa, rb, sb)
    @inbounds V[i] += (ra[i] * sa + rb[i] * sb) * A[i]
    return nothing
end
_rain_type(dev::DeviceRun) = Float64              # (rain in Float64 at any precision, as its areas)
function _dev_rain_layer!(dev::DeviceRun, r::RainfallGrid, k::Int, keep::Int)
    j, load = _rain_slot(r.k_dev, k, keep)
    if load
        h = _rain_type(dev).(_rain_cells!(r, k; keep))
        r.dev_rate[j] === nothing ? (r.dev_rate[j] = to_device(dev.be, h)) : copyto!(r.dev_rate[j], h)
        r.k_dev[j] = k
    end
    return r.dev_rate[j]
end
function _device_rain!(dev::DeviceRun, r::RainfallGrid, t::Float64, dt::Float64; V = _dev_V(dev))
    if r.interp === :step
        _foreach_interval(r, t, t + dt) do k, s
            foreach_index!(dev.be, length(V), _rain_field_k!, V, _dev_rain_A(dev), _dev_rain_layer!(dev, r, k, 0), s)
        end
        return nothing
    end
    _foreach_linear(r.starts, t, t + dt) do k, sa, k2, sb
        ra = _dev_rain_layer!(dev, r, k, k2)
        if k2 == 0
            foreach_index!(dev.be, length(V), _rain_field_k!, V, _dev_rain_A(dev), ra, sa)
        else
            rb = _dev_rain_layer!(dev, r, k2, k)
            foreach_index!(dev.be, length(V), _rain_field2_k!, V, _dev_rain_A(dev), ra, sa, rb, sb)
        end
    end
    return nothing
end

# the volume a point source adds over [t, t + dt], or nothing (as apply_source!)
_src_volume(s::InflowPoint, t, dt) = (Q = _interp_hydrograph(s.t_s, s.Q_m3s, t); Q > 0.0 ? Q * dt : nothing)
_src_volume(s::Union{InjectionPoint, RainPoint}, t, dt) = s.rate_m3s * dt

"Uniform rainfall, time-varying rain (`rainfall`) and point sources over [t, t + dt], as in run_simulation!."
function _device_sources!(dev::DeviceRun, rainfall_rate::Float64, sources, t::Float64, dt::Float64;
                          rainfall = nothing, V = _dev_V(dev))
    rainfall_rate > 0.0 && foreach_index!(dev.be, length(V), _rain_k!, V, _dev_rain_A(dev), rainfall_rate * dt)
    rainfall === nothing || _device_rain!(dev, rainfall, t, dt; V)
    isempty(sources) && return nothing
    for (k, s) in enumerate(sources)
        v = _src_volume(s, t, dt)
        dev.src_cell_h[k] = v === nothing ? 0 : s.cell_index
        dev.src_inc_h[k]  = v === nothing ? 0.0 : v
    end
    copyto!(dev.src_cell, dev.src_cell_h); copyto!(dev.src_inc, dev.src_inc_h)
    on_host_order!(dev.be, length(sources), _point_src_k!, V, dev.src_cell, dev.src_inc)
    return nothing
end

_device_cfl(dev::DeviceRun{:swe}, courant::Float64) = _swe_cfl(dev.be, dev.a, courant)
_device_cfl(dev::DeviceRun{:std}, courant::Float64) = _std_cfl(dev.be, dev.a, courant)
_device_cfl(dev::DeviceRun{:sgs}, courant::Float64) = _sgs_cfl(dev.be, dev.a, courant)
_device_depth!(dev::DeviceRun{:swe}) = foreach_index!(dev.be, dev.a.n, _swe_depth_k!, dev.a)
_device_depth!(dev::DeviceRun{:std}) = foreach_index!(dev.be, dev.a.n, _depth_std_k!, dev.a)
_device_depth!(dev::DeviceRun{:sgs}) = nothing        # step_sgs! keeps the depth in sync itself
# --source-order post: the depth after the sources, which follow the step's gather
_device_source_depth!(dev::DeviceRun{:std}) = _device_depth!(dev)
_device_source_depth!(dev::DeviceRun{:sgs}) = foreach_index!(dev.be, dev.a.n, _depth_sgs_k!, dev.a)
# --source-order mid: `sources` (standard, SGS) adds the step's sources after the
# face fluxes; `dose` (SWE) is their volume per cell, entered with the sub-steps
# (SWE: → the step's number of sub-steps; `max_substeps`: `_swe_advance!`'s cap)
_device_step!(dev::DeviceRun{:swe}, dt::Float64, courant::Float64; dose = nothing, sources = nothing,
              max_substeps::Int = typemax(Int)) =
    _swe_advance!(dev.be, dev.a, dt, courant, dev.removed; dose, max_substeps)
_device_step!(dev::DeviceRun{:std}, dt::Float64, courant::Float64; dose = nothing, sources = nothing,
              max_substeps::Int = typemax(Int)) =
    _std_step!(dev.be, dev.a, dt, dev.glptr; sources)
_device_step!(dev::DeviceRun{:sgs}, dt::Float64, courant::Float64; dose = nothing, sources = nothing,
              max_substeps::Int = typemax(Int)) =
    _sgs_step!(dev.be, dev.a, dt, dev.glptr; sources)

# device array → host array (the host's is Float64 at any working precision)
_pull!(dst::Array{T}, src::AbstractArray{T}) where {T} = dst === src ? dst : copyto!(dst, src)
_pull!(dst::Array, src::AbstractArray) = copyto!(dst, Array(src))

"Copy the state the host reads back (volume, depth, discharges, outflow)."
function _device_sync!(dev::DeviceRun{:swe}, state::FlowState)
    synchronize!(dev.be)
    a = dev.a
    _pull!(state.volume, a.V); _pull!(state.water_depth, a.d)
    _pull!(state.qvec_u, a.qx); _pull!(state.qvec_v, a.qy)
    _pull!(state.swe.clamp_vol, a.clamp)
    state.vol_removed = dev.removed[]
    return nothing
end
function _device_sync!(dev::DeviceRun{K}, state::FlowState) where {K}   # :std, :sgs
    synchronize!(dev.be)
    a = dev.a
    _pull!(state.volume, a.volume); _pull!(state.water_depth, a.water_depth)
    K === :sgs ? _pull!(state.edges.flux_Q, a.flux_Q) : _pull!(state.edges.flux, a.flux)
    _pull!(state.qvec_u, a.qvec_u); _pull!(state.qvec_v, a.qvec_v)
    state.vol_removed = Array(a.removed)[1]
    gf = Array(a.g_fprev)                     # ghost-edge momentum, for a later CPU step
    for (k, g) in enumerate(state.ghost_edges)
        g.flux_prev = gf[k]
        K === :std && (g.is_Q_flux = false)
    end
    return nothing
end

"""
    _device_sync_vis!(dev, state, stage)

What the live web viewer reads, and no more (0.15.1): the depth and the
discharges the cell speeds come from (`_compute_velocity!`: the edge flux,
SGS `flux_Q`; `_swe_velocity!`: the cell discharges). A Float32 device array
goes through a host buffer of its own type kept in `stage` (a Dict, reused
from frame to frame) rather than a new `Array` each time. The rest of the
host state (volume, outflow, ghost edges) is left as it was: every other
reader of it syncs with `_device_sync!` first, and nothing on the device
changes — results are untouched.
"""
function _device_sync_vis!(dev::DeviceRun{:swe}, state::FlowState, stage::AbstractDict)
    synchronize!(dev.be)
    a = dev.a
    _pull_staged!(state.water_depth, a.d, stage, :d)
    _pull_staged!(state.qvec_u, a.qx, stage, :qx); _pull_staged!(state.qvec_v, a.qy, stage, :qy)
    return nothing
end
function _device_sync_vis!(dev::DeviceRun{K}, state::FlowState, stage::AbstractDict) where {K}   # :std, :sgs
    synchronize!(dev.be)
    a = dev.a
    _pull_staged!(state.water_depth, a.water_depth, stage, :d)
    K === :sgs ? _pull_staged!(state.edges.flux_Q, a.flux_Q, stage, :flux_Q) :
                 _pull_staged!(state.edges.flux, a.flux, stage, :flux)
    return nothing
end

# `_pull!` through a reused host buffer of the device array's own element type
_pull_staged!(dst::Array{T}, src::AbstractArray{T}, stage, key) where {T} = _pull!(dst, src)
function _pull_staged!(dst::Array, src::AbstractArray, stage, key)
    buf = get!(() -> Vector{eltype(src)}(undef, length(src)), stage, key)::Vector{eltype(src)}
    copyto!(buf, src)
    dst .= buf
    return dst
end

"""
    _device_sync_ckpt!(dev, state)

`_device_sync!` plus the device state only a checkpoint needs
(`_snapshot_state`): SGS's face flow areas of the last step (`ws.face_A`),
which set the next Δt (`_cfl_rate_sgs_k!`) and are otherwise never read back;
under `--sgs-momentum advection` also the wet centroids of the last step's
start (`ws.wcx`, `ws.wcy`), which its Δt reads too (`_sgs_mom_speed_k`; 0.22.0),
and under `--sgs-mom-dt area` the faces' flow areas of the last step's pass A0
(`sgs_mom.Astar`; 0.23.0).
"""
_device_sync_ckpt!(dev::DeviceRun, state::FlowState) = _device_sync!(dev, state)
function _device_sync_ckpt!(dev::DeviceRun{:sgs}, state::FlowState)
    _device_sync!(dev, state)
    _pull!(state.ws.face_A, dev.a.face_A)    # (ws sized by _sgs_device_args)
    if state.sgs_mom !== nothing
        _pull!(state.ws.wcx, dev.a.wcx); _pull!(state.ws.wcy, dev.a.wcy)
        state.sgs_mom.dt_area && _pull!(state.sgs_mom.Astar, dev.a.Astar)
    end
    return nothing
end
