# test/test_vis_live_pacing.jl — live frames of the web viewer's server on a
# busy run (0.14.3; projectinstructions/FloodA5_LargeMesh_Viewers_2026-12.md §4)
#
#   julia --project=ci -t 2 test/test_vis_live_pacing.jl
#
#   L1  no viewer connected → no frames (but the first); a viewer that
#       connects gets one at once; none again when it leaves
#   L2  the interval adapts to the reported cost (a fake cost function):
#       max(min_interval, cost / max_overhead), logged; the first frame's
#       cost is ignored
#   L3  the frame budget keeps at least min_frames (warned once), drops the
#       interior frame with the closest neighbours, first and last kept
#   L4  live_vars: all five below LIVE_ALL_VARS_CELLS, depth and speed above;
#       FLOODA5_VIS_VARS decides
#   L5  start(; listen = false) answers nothing until listen!
#   L6  latency: a main task busy in 50 ms steps that calls pump! between
#       them answers /api/info (from another process: node) within 2 step
#       lengths (one yield a step took about 4); skipped without node
#
# The same on a synthetic 4.68M-cell mesh with a browser: test/vis_live_large.jl.

using Test
using HTTP, JSON3, Logging

isdefined(Main, :VisualisationServer) ||
    include(joinpath(@__DIR__, "..", "visualisation", "VisualisationServer.jl"))
const VS = VisualisationServer

free_port() = (s = HTTP.Sockets.listen(HTTP.Sockets.IPv4("127.0.0.1"), 0);
               p = Int(HTTP.Sockets.getsockname(s)[2]); close(s); p)
get_(port, path) = HTTP.get("http://127.0.0.1:$port$path"; status_exception = false, retry = false,
                            connect_timeout = 2, readtimeout = 10)
tiny_mesh() = VS.encode_mesh(Any[[[0.0, 0.0], [1e-3, 0.0], [1e-3, 1e-3]], [[1e-3, 0.0], [2e-3, 0.0], [2e-3, 1e-3]]],
                             ["a", "b"], [1.0, 2.0], [1.0, 2.0])
frame(x) = Dict("water_depth" => [x, x], "velocity" => [0.0, x])

"Busy for `s` seconds without yielding (GC safepoints, as model code)."
busy(s) = (t = time() + s; while time() < t; GC.safepoint(); end)

@testset "live frames: gating and pacing" begin
    @testset "L1 frames only with a viewer" begin
        port = free_port()
        vis = VS.start(; port, min_interval = 0.0)
        try
            VS.set_mesh!(vis, tiny_mesh())
            @test VS.wants_frame(vis)                       # the first frame, viewer or not
            VS.push_frame!(vis, 0.0, frame(0.1))
            @test !VS.wants_frame(vis)                      # nobody watching: nothing to sync
            msgs = Channel{Any}(64)
            ws = Threads.@spawn HTTP.WebSockets.open("ws://127.0.0.1:$port/api/live") do ws
                for m in ws
                    put!(msgs, JSON3.read(m))
                end
            end
            @test take!(msgs).type == "hello"
            t0 = time()
            while vis.n_clients == 0 && time() - t0 < 10; sleep(0.01); end
            @test vis.n_clients == 1
            @test vis.want_now && VS.wants_frame(vis)       # one at once for the new viewer
            VS.push_frame!(vis, 10.0, frame(0.2))
            @test !vis.want_now
            @test take!(msgs).type == "frame"
            @test VS.wants_frame(vis)                       # (min_interval 0)
            VS.stop(vis)                                    # closes the client
            wait(ws)
            @test vis.n_clients == 0 && !VS.wants_frame(vis)
            @test length(vis.frames.ids) == 2
        finally
            VS.stop(vis)
        end
    end

    @testset "L2 the interval follows the cost" begin
        vis = VS.start(; port = free_port(), min_interval = 0.05, max_overhead = 0.05, listen = false)
        VS.set_mesh!(vis, tiny_mesh())
        vis.n_clients = 1                                   # (as if a viewer were connected)
        VS.push_frame!(vis, 0.0, frame(0.1))
        @test VS.frame_cost!(vis, 5.0) == 0.05              # the first frame compiles: ignored
        VS.push_frame!(vis, 1.0, frame(0.2))
        iv = @test_logs (:info, r"a live frame every 0.2 s") VS.frame_cost!(vis, 0.01)
        @test iv ≈ 0.2 && vis.interval ≈ 0.2                # 20 × the cost (≤ 5 % of wall time)
        VS.push_frame!(vis, 2.0, frame(0.3))
        @test !VS.wants_frame(vis)
        sleep(0.1);  @test !VS.wants_frame(vis)
        sleep(0.15); @test VS.wants_frame(vis)
        @test_logs VS.frame_cost!(vis, 0.012)               # within half of the logged one: quiet
        @test_logs for _ in 1:20                            # cheaper frames: down to min_interval, quietly
            VS.frame_cost!(vis, 0.0001)                     # (a fall is logged a minute after the last line)
        end
        @test vis.interval == 0.05                          # never below min_interval
        @test_logs (:info, r"every 2(\.0)? s") VS.frame_cost!(vis, 0.1)
        @test VS._info(vis)["frame_interval"] ≈ 2.0
        @test VS.frame_cost!(vis, 0.01) ≈ 1.1               # one dear frame: half of its cost carries over
        @test VS.frame_cost!(vis, 0.01) ≈ 0.65
        # what a busy loop does with it: frames ~ cost / max_overhead apart
        vis2 = VS.start(; port = free_port(), min_interval = 0.0, max_overhead = 0.1, listen = false)
        VS.set_mesh!(vis2, tiny_mesh()); vis2.n_clients = 1
        n = 0; spent = 0.0; t0 = time()
        with_logger(NullLogger()) do
            while time() - t0 < 2.0
                busy(0.005)
                if VS.wants_frame(vis2)
                    c0 = time(); busy(0.02); VS.push_frame!(vis2, time(), frame(0.1))   # "sync + push": 20 ms
                    VS.frame_cost!(vis2, time() - c0); n += 1; spent += time() - c0
                end
            end
        end
        @test 0.05 < spent / (time() - t0) < 0.2            # ≈ 10 % (max_overhead 0.1)
        @test 5 <= n <= 20                                  # ≈ 2 s / 0.2 s (+ the first two)
    end

    @testset "L3 the frame budget and its floor" begin
        f = VS.LiveFrames(3 * 12, 5)                        # 3 frames of 3 Float32 fit; 5 kept anyway
        @test_logs (:warn, r"FLOODA5_VIS_BUDGET_MB") for k in 1:40
            push!(f.ids, k); push!(f.t, 10.0k); push!(f.data, Dict("h" => Float32[k, k, k]))
            f.bytes += 12
            VS._decimate!(f)
            @test length(f.ids) == min(k, 5)
            @test f.ids[1] == 1 && f.ids[end] == k && issorted(f.ids)
        end
        @test f.bytes == 5 * 12
        gaps = diff(f.t)
        @test maximum(gaps) <= 2.5 * minimum(gaps[1:end-1])   # spread over the run (older ones thin first)
        g = VS.LiveFrames(10 * 12)                          # the default floor: 2
        for k in 1:25
            push!(g.ids, k); push!(g.t, k); push!(g.data, Dict("h" => Float32[k, k, k])); g.bytes += 12
            VS._decimate!(g)
            @test g.bytes <= g.budget
        end
        vis = VS.start(; port = free_port(), listen = false)
        @test vis.frames.min_frames == 16                   # (FLOODA5_VIS_MIN_FRAMES)
    end

    @testset "L4 live variables" begin
        vis = VS.start(; port = free_port(), listen = false)
        VS.set_mesh!(vis, tiny_mesh())
        @test VS.live_vars(vis) == collect(VS.LIVE_VARS)
        big = VS.MeshPayload(UInt8[], VS.LIVE_ALL_VARS_CELLS + 1, String[], Float64[], Float64[], Float32[], Float32[])
        VS.set_mesh!(vis, big)
        @test VS.live_vars(vis) == ["water_depth", "velocity"]
        for (v, want) in (("all", collect(VS.LIVE_VARS)), ("hazard", ["water_depth", "velocity"]))
            withenv("FLOODA5_VIS_VARS" => v) do
                w = VS.start(; port = free_port(), listen = false)
                VS.set_mesh!(w, tiny_mesh())
                @test VS.live_vars(w) == want
            end
        end
    end

    @testset "L5 listening when asked" begin
        port = free_port()
        vis = VS.start(; port, listen = false)
        @test !VS.listening(vis)
        @test_throws Exception HTTP.get("http://127.0.0.1:$port/api/info"; retry = false, connect_timeout = 2)
        VS.listen!(vis)
        try
            @test VS.listening(vis) && get_(port, "/api/info").status == 200
            VS.listen!(vis)                                  # (a no-op)
        finally
            VS.stop(vis)
        end
    end

    @testset "L6 latency on a busy loop" begin
        node = Sys.which("node")
        if node === nothing
            @info "L6 skipped: node not found"
        else
            port = free_port()
            vis = VS.start(; port, listen = false)
            VS.set_mesh!(vis, tiny_mesh())
            VS.listen!(vis)
            out = tempname()
            js = "const u=process.argv[1];(async()=>{for(let i=0;i<40;i++){const t=performance.now();" *
                 "try{const r=await fetch(u);await r.text();console.log(((performance.now()-t)/1000).toFixed(4))}" *
                 "catch(e){}await new Promise(r=>setTimeout(r,100))}})()"
            proc = run(pipeline(`$node -e $js http://127.0.0.1:$port/api/info`; stdout = out); wait = false)
            step = 0.05
            try
                t0 = time()
                while process_running(proc) && time() - t0 < 60
                    busy(step)                                # a time step that never yields
                    VS.pump!(vis)
                end
            finally
                process_running(proc) && kill(proc)
                VS.stop(vis)
            end
            lat = parse.(Float64, filter(!isempty, readlines(out)))
            @test length(lat) >= 30
            if length(lat) >= 30
                s = sort(lat[6:end])                          # (the first ones compile the server's code)
                med = s[cld(length(s), 2)]
                @info "L6: /api/info latency on 50 ms steps: median $(round(med; digits = 3)) s, " *
                      "max $(round(maximum(s); digits = 3)) s"
                @test med < 2 * step
            end
        end
    end
end
