# test/vis_live_large.jl — the live globe viewer on a large mesh, without the model
# (projectinstructions/FloodA5_LargeMesh_Viewers_2026-12.md §4, item 1)
#
#   FLOODA5_NO_VIS=1 julia --project=. -t 4 test/vis_live_large.jl N [options]
#
# A VisualisationServer with a synthetic square grid of N cells (~10 m, as
# test/vis_large_fixture.jl; no file written) and a main task that behaves
# as FloodModel.jl's: a set-up that never yields, then a time loop of busy
# steps that pushes live frames — with a stand-in for a device run's sync
# (Float32 "device" arrays copied into the Float64 host state) and for the
# cell speeds. Reports when the server first answered, the /api/info latency
# during the loop, the frames pushed, the viewer's share of the loop's wall
# time and memory; with --smoke, the browser's time to the first frame and
# its memory (visualisation/viewer-common/tools/smoke.mjs --mem).
#
# Options:
#   --port P        server port (default 8162)
#   --setup S       seconds of set-up without a yield (default 20)
#   --step-ms X     milliseconds of work per time step (default 50)
#   --duration S    seconds of time loop (default 60; with --smoke the loop
#                   ends when smoke.mjs does, or after S seconds)
#   --client K      none (default without --smoke): no viewer; ws: a WebSocket (node)
#                   client that fetches each new frame's depth and speed (as
#                   the page does); smoke: the browser (--smoke)
#   --smoke "ARGS"  run smoke.mjs --url URL --mem ARGS (e.g. "--timeout 600
#                   --settle 20") as soon as the address is printed
#   --legacy        the live path before 0.15.1: the server listening (and
#                   the address printed) before set-up, one yield per step, a
#                   full sync and five variables per frame, no pacing; use it
#                   with --server for the old server
#   --server FILE   include this VisualisationServer.jl (in visualisation/;
#                   e.g. `git show v0.14.2:visualisation/VisualisationServer.jl
#                   > visualisation/VisualisationServer_base.jl`, not committed)
#   --probe S       GET /api/info every S seconds once the address is printed
#                   (default 1)
#
# Numbers: docs/GLOBE_VIEWERS.md "Measurements" (live). The CI test of the
# same behaviour on a small mesh is test/test_vis_live_pacing.jl.

using HTTP, JSON3, Printf, Statistics

const ARGS_ = copy(ARGS)
_opt(name, d) = (i = findfirst(==(name), ARGS_); i === nothing ? d : ARGS_[i + 1])
_flag(name) = name in ARGS_
isempty(ARGS_) && (println("usage: julia --project=. -t 4 test/vis_live_large.jl N [options] (see the file)"); exit(2))

const SERVER_FILE = abspath(_opt("--server", joinpath(@__DIR__, "..", "visualisation", "VisualisationServer.jl")))
include(SERVER_FILE)
const VS = VisualisationServer

const N        = parse(Int, ARGS_[1])
const PORT     = parse(Int, _opt("--port", "8162"))
const SETUP    = parse(Float64, _opt("--setup", "20"))
const STEP     = parse(Float64, _opt("--step-ms", "50")) / 1000
const DURATION = parse(Float64, _opt("--duration", "60"))
const LEGACY   = _flag("--legacy")
const SMOKE    = _opt("--smoke", nothing)
const CLIENT   = _opt("--client", SMOKE === nothing ? "none" : "smoke")
const PROBE    = parse(Float64, _opt("--probe", "1"))
const URL      = "http://localhost:$PORT/"
const PAGE     = _opt("--page", "viz/giro3d/index.html?basemap=osm")

"Busy for `s` seconds without yielding (GC safepoints, as model code reaches them)."
function busy(s)
    t_end = time() + s
    while time() < t_end
        GC.safepoint()
    end
end

"The /api/mesh payload of an nx × ny square grid (~10 m cells at 49.6° N), centres, bed."
function square_payload(n; dx = 10.0)
    nx = ceil(Int, sqrt(n)); ny = cld(n, nx)
    lat0 = 49.55; lon0 = 6.05
    dlat = dx / 111_320.0; dlon = dx / (111_320.0 * cosd(lat0 + ny * dlat / 2))
    offsets = collect(0:4:4n)
    vlon = Vector{Float64}(undef, 4n); vlat = Vector{Float64}(undef, 4n)
    clon = Vector{Float64}(undef, n); clat = Vector{Float64}(undef, n); z = Vector{Float64}(undef, n)
    H = ny * dx
    for i in 1:n
        r, c = divrem(i - 1, nx)
        x0 = lon0 + c * dlon; y0 = lat0 + r * dlat
        k = 4(i - 1)
        vlon[k+1] = x0; vlon[k+2] = x0 + dlon; vlon[k+3] = x0 + dlon; vlon[k+4] = x0
        vlat[k+1] = y0; vlat[k+2] = y0; vlat[k+3] = y0 + dlat; vlat[k+4] = y0 + dlat
        clon[i] = x0 + dlon / 2; clat[i] = y0 + dlat / 2
        y = (r + 0.5) * dx
        z[i] = 200.0 + 20.0 * abs(2y / H - 1)^1.5 + 0.3 * sin(c / 3.7)
    end
    ids = [string("r", (i - 1) ÷ nx, "c", (i - 1) % nx) for i in 1:n]
    return VS.encode_mesh_csr(offsets, vlon, vlat, ids, z, z; lon = clon, lat = clat), z
end

# The run's state: Float32 "device" arrays (depth, volume, edge flux ~2 per
# cell on squares, cell discharges) and the Float64 host state they sync into.
struct LiveState
    d_dev::Vector{Float32}; v_dev::Vector{Float32}; q_dev::Vector{Float32}
    qu_dev::Vector{Float32}; qv_dev::Vector{Float32}
    depth::Vector{Float64}; volume::Vector{Float64}; flux::Vector{Float64}
    qu::Vector{Float64}; qv::Vector{Float64}
    vel::Vector{Float64}; vu::Vector{Float64}; vv::Vector{Float64}
    stage::Dict{Symbol,Any}
end
function LiveState(z)
    n = length(z)
    d = Float32[max(0.0, 205.0 - z[i]) for i in 1:n]
    LiveState(d, d .* 100f0, rand(Float32, 2n), rand(Float32, n), rand(Float32, n),
              zeros(n), zeros(n), zeros(2n), zeros(n), zeros(n), zeros(n), zeros(n), zeros(n),
              Dict{Symbol,Any}())
end
_pull!(dst, src) = copyto!(dst, Array(src))                       # as device_run.jl's _pull!
function _pull_staged!(dst, src, stage, key)                       # as _device_sync_vis!
    buf = get!(() -> similar(src), stage, key)
    copyto!(buf, src); dst .= buf
end
"The water rises a little each step (the values change between frames)."
function advance!(s::LiveState, k)
    @inbounds for i in 1:1000:length(s.d_dev)
        s.d_dev[i] += 0.001f0 * (k % 7)
    end
end
function speeds!(s::LiveState)                                     # stand-in for _compute_velocity!
    Threads.@threads for i in eachindex(s.depth)
        h = s.depth[i]
        if h < 0.01
            s.vu[i] = s.vv[i] = s.vel[i] = 0.0
        else
            u = (s.flux[2i - 1] - s.flux[2i]) / h; v = 0.5 * s.flux[2i] / h
            s.vu[i] = u; s.vv[i] = v; s.vel[i] = sqrt(u * u + v * v)
        end
    end
end

function main()
    t_start = time()
    announced = Ref(NaN)
    probes = Tuple{Float64,Float64}[]          # (time since start, latency)
    first_answer = Ref(NaN)
    ws_frames = Ref(0); ws_bytes = Ref(0)
    smoke_out = Ref{String}(""); smoke_task = Ref{Any}(nothing)
    stop_flag = Threads.Atomic{Bool}(false)

    probe_file = joinpath(tempdir(), "vis_live_large_probe_$(PORT).txt")
    probe_proc = Ref{Any}(nothing)
    ws_file = joinpath(tempdir(), "vis_live_large_ws_$(PORT).txt")
    ws_proc = Ref{Any}(nothing)
    rm(probe_file; force = true); rm(ws_file; force = true)        # (from an earlier run)
    announce!(vis) = begin
        announced[] = time()
        @printf("ADDRESS %s  (%.1f s after start)\n", URL, announced[] - t_start)
        # the probe: GET /api/info from another process (node), so that only the
        # server's side waits for this process's turns; lines "end-time latency"
        js = "const u=process.argv[1],p=+process.argv[2]*1000;(async()=>{for(;;){const t=performance.now();" *
             "try{const r=await fetch(u);await r.text();console.log((Date.now()/1000).toFixed(3)," *
             "((performance.now()-t)/1000).toFixed(4))}catch(e){}await new Promise(r=>setTimeout(r,p))}})()"
        probe_proc[] = run(pipeline(`node -e $js $(URL * "api/info") $PROBE`; stdout = probe_file); wait = false)
        if CLIENT == "smoke"
            smoke = joinpath(@__DIR__, "..", "visualisation", "viewer-common", "tools", "smoke.mjs")
            extra = split(something(SMOKE, ""))
            out = joinpath(tempdir(), "vis_live_large_$(PORT).png")
            cmd = `node $smoke --url $(URL * PAGE) --mem --out $out $extra`
            smoke_task[] = Threads.@spawn (smoke_out[] = read(ignorestatus(cmd), String))
        elseif CLIENT == "ws"
            # a page without a browser (node ≥ 22: WebSocket and fetch): on each
            # "frame" it fetches the frame's depth and speed; lines "frames bytes"
            js = "const b=process.argv[1];let n=0,by=0;const ws=new WebSocket(b.replace('http','ws')+'api/live');" *
                 "ws.onmessage=async e=>{const m=JSON.parse(e.data);if(m.type!=='frame')return;" *
                 "for(const v of ['water_depth','velocity']){const r=await fetch(b+'api/frames/'+m.id+'/'+v);" *
                 "by+=(await r.arrayBuffer()).byteLength}n++;console.log(n,by)}"
            ws_proc[] = run(pipeline(`node -e $js $URL`; stdout = ws_file); wait = false)
        end
    end

    info = Dict("label" => "vis_live_large $N", "flow_model" => "standard")
    vis = LEGACY ? VS.start(; port = PORT, viewer = "giro3d", info) :
                   VS.start(; port = PORT, viewer = "giro3d", info, listen = false)
    LEGACY && announce!(vis)                    # (before 0.15.1: printed at start)

    # set-up: the mesh, then work that never yields (mesh load, adjacency, edges, device)
    t0 = time()
    payload, z = square_payload(N)
    VS.set_mesh!(vis, payload)
    state = LiveState(z)
    t_mesh = time() - t0
    busy(SETUP)
    t_setup = time() - t_start
    if !LEGACY
        VS.listen!(vis)
        announce!(vis)
    end

    # the time loop
    t_loop0 = time(); steps = 0; pushes = 0; vis_time = 0.0; costs = Float64[]; tsteps = Float64[]
    while true
        busy(STEP)
        advance!(state, steps)
        steps += 1; push!(tsteps, time())
        LEGACY ? yield() : VS.pump!(vis)
        if VS.wants_frame(vis)
            c0 = time()
            if LEGACY       # full sync (volume, depth, flux, discharges), Float32 → new Array → Float64
                _pull!(state.volume, state.v_dev); _pull!(state.depth, state.d_dev)
                _pull!(state.flux, state.q_dev); _pull!(state.qu, state.qu_dev); _pull!(state.qv, state.qv_dev)
                speeds!(state)
                sat = Float64[h > 1e-4 ? 1.0 : 0.0 for h in state.depth]
                VS.push_frame!(vis, steps * 10.0, Dict("water_depth" => state.depth, "velocity" => state.vel,
                                                       "vel_u" => state.vu, "vel_v" => state.vv, "saturation" => sat))
            else            # _device_sync_vis!: depth and flux through reused Float32 buffers
                _pull_staged!(state.depth, state.d_dev, state.stage, :d)
                _pull_staged!(state.flux, state.q_dev, state.stage, :flux)
                speeds!(state)
                all = Dict("water_depth" => state.depth, "velocity" => state.vel,
                           "vel_u" => state.vu, "vel_v" => state.vv)
                VS.push_frame!(vis, steps * 10.0, Dict(k => all[k] for k in VS.live_vars(vis) if haskey(all, k)))
            end
            c = time() - c0
            LEGACY || VS.frame_cost!(vis, c)
            pushes += 1; vis_time += c; push!(costs, c)
        end
        el = time() - t_loop0
        done = CLIENT == "smoke" ? (smoke_task[] !== nothing && istaskdone(smoke_task[])) || el > DURATION :
                                   el > DURATION
        done && break
    end
    wall = time() - t_loop0
    stop_flag[] = true
    probe_proc[] === nothing || (kill(probe_proc[]); wait(probe_proc[]))
    ws_proc[] === nothing || (kill(ws_proc[]); wait(ws_proc[]))
    for l in (isfile(ws_file) ? readlines(ws_file) : String[])
        p = split(l); length(p) == 2 && (ws_frames[] = parse(Int, p[1]); ws_bytes[] = parse(Int, p[2]))
    end
    for l in (isfile(probe_file) ? readlines(probe_file) : String[])
        p = split(l); length(p) == 2 || continue
        te, dt = parse(Float64, p[1]), parse(Float64, p[2])
        push!(probes, (te - dt - t_start, dt))
        isnan(first_answer[]) && (first_answer[] = te - announced[])
    end
    f = vis.frames
    lat = [p[2] for p in probes if p[1] > t_setup + 1]            # during the loop
    pre = [p[2] for p in probes if p[1] <= t_setup]
    println("RESULT ", JSON3.write((
        n_cells = N, legacy = LEGACY, server = basename(SERVER_FILE), client = CLIENT,
        setup_s = round(t_setup; digits = 2), mesh_s = round(t_mesh; digits = 2),
        payload_mb = round(length(payload.bytes) / 1e6; digits = 1),
        address_after_s = round(announced[] - t_start; digits = 2),
        first_answer_after_address_s = round(first_answer[]; digits = 2),
        loop_s = round(wall; digits = 1), steps = steps, step_ms = STEP * 1000,
        pushes = pushes, frames_kept = length(f.ids), frames_mb = round(f.bytes / 2^20; digits = 1),
        frame_cost_s = isempty(costs) ? nothing : round(median(costs); digits = 3),
        frame_cost_max_s = isempty(costs) ? nothing : round(maximum(costs); digits = 3),
        interval_s = hasproperty(vis, :interval) ? round(vis.interval; digits = 2) : vis.min_interval,
        vis_share = round(vis_time / wall; digits = 4),
        loop_overhead = round(1 - steps * STEP / wall; digits = 4),     # all but the steps' own work
        loop_overhead_2nd_half = (h = searchsortedfirst(tsteps, t_loop0 + wall / 2);
                                  round(1 - (steps - h) * STEP / (tsteps[end] - tsteps[h]); digits = 4)),
        info_latency_median_s = isempty(lat) ? nothing : round(median(lat); digits = 3),
        info_latency_max_s = isempty(lat) ? nothing : round(maximum(lat); digits = 3),
        info_latency_in_steps = isempty(lat) ? nothing : round(median(lat) / STEP; digits = 2),
        info_latency_setup_max_s = isempty(pre) ? nothing : round(maximum(pre); digits = 2),
        ws_frames = ws_frames[], ws_mb = round(ws_bytes[] / 1e6; digits = 1),
        julia_maxrss_mb = round(Sys.maxrss() / 2^20))))
    if smoke_task[] !== nothing
        wait(smoke_task[])
        println("SMOKE ", strip(smoke_out[]))
    end
    VS.stop(vis)
    return nothing
end

main()
