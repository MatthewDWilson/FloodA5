# test/test_vis_server.jl — the web viewer's server (visualisation/VisualisationServer.jl)
#
#   julia --project=ci test/test_vis_server.jl
#
# Protocol 2 (docs/DATA_FORMATS.md §6): binary mesh layout, frame list and
# Float32 frames, the WebSocket hello (a client that connects after the run
# ended learns that it is complete), live-frame thinning and the memory
# budget, replay sources, static-file path checks, the Host-header guard and
# the viewer configuration. Also checks that the mesh encoding matches the
# fixture the JavaScript tests decode (visualisation/viewer-common/test/fixtures).

using Test
using HTTP, JSON3

isdefined(Main, :VisualisationServer) ||
    include(joinpath(@__DIR__, "..", "visualisation", "VisualisationServer.jl"))
const VS = VisualisationServer

const FIXTURE = joinpath(@__DIR__, "..", "visualisation", "viewer-common", "test", "fixtures", "mesh_small.bin")

# Three cells: a closed square ring (vector of points), an open triangle, and a
# pentagon given as a 2×k matrix (the HDF5 polygon layout).
small_mesh() = VS.encode_mesh(small_mesh_rings(), ["c1", "c2", "c3"], [10.0, 11.5, NaN], [9.5, 11.5, 12.0])
function small_mesh_rings()
    return Any[
        [[172.0, -43.0], [172.001, -43.0], [172.001, -42.999], [172.0, -42.999], [172.0, -43.0]],
        [[172.001, -43.0], [172.002, -43.0], [172.0015, -42.999]],
        [172.002 172.003 172.0035 172.0025 172.0015;
         -43.0  -43.0   -42.9995 -42.999   -42.9995],
    ]
end

# the encoder before 0.10.2, for comparison
include(joinpath(@__DIR__, "vis_encode_ref.jl"))

# Random rings: points or matrices (2×k, k×2), open or closed, some of ≥ 16 vertices
function random_rings(n; seed = 1)
    st = Ref(UInt64(seed))                          # (an LCG: no Random in the CI environment)
    rnd() = (st[] = st[] * 0x5851f42d4c957f2d + 0x14057b7ef767814f; (st[] >> 11) / 2.0^53)
    rings = Any[]
    for i in 1:n
        k = (3, 4, 5, 6, 7, 17, 23)[1 + floor(Int, 7 * rnd())]; x0 = 6 + rnd(); y0 = 49 + rnd()
        x = [x0 + 1e-3 * cos(2π * j / k) + 1e-9 * rnd() for j in 0:k-1]
        y = [y0 + 1e-3 * sin(2π * j / k) for j in 0:k-1]
        rnd() < 0.5 && (push!(x, x[1]); push!(y, y[1]))
        f = 1 + floor(Int, 3 * rnd())
        push!(rings, f == 1 ? [[x[j], y[j]] for j in eachindex(x)] : f == 2 ? permutedims(hcat(x, y)) : hcat(x, y))
    end
    return rings
end

# Little-endian readers over the payload
r32(b, o) = ltoh(reinterpret(UInt32, b[o+1:o+4])[1])
f32(b, o) = ltoh(reinterpret(Float32, b[o+1:o+4])[1])
f64(b, o) = ltoh(reinterpret(Float64, b[o+1:o+8])[1])

free_port() = (s = HTTP.Sockets.listen(HTTP.Sockets.IPv4("127.0.0.1"), 0);
               p = Int(HTTP.Sockets.getsockname(s)[2]); close(s); p)
get_(port, path; headers = []) = HTTP.get("http://127.0.0.1:$port$path", headers;
                                         status_exception = false, retry = false)
json_(port, path) = JSON3.read(String(get_(port, path).body))

@testset "VisualisationServer" begin

    @testset "mesh encoding" begin
        m = small_mesh()
        b = m.bytes
        @test b[1:4] == b"FA5M"
        @test r32(b, 4) == 1 && r32(b, 8) == 3
        nv = r32(b, 12)
        @test nv == 4 + 3 + 5                       # closing repeat dropped
        olon = f64(b, 16); olat = f64(b, 24)
        @test olon ≈ (172.0 + 172.0035) / 2 && olat ≈ (-43.0 - 42.999) / 2
        offs = [r32(b, 32 + 4i) for i in 0:3]
        @test offs == [0, 4, 7, 12]
        o_dlon = 32 + 4 * 4; o_dlat = o_dlon + 4nv; o_elev = o_dlat + 4nv; o_base = o_elev + 4 * 3
        @test length(b) == o_base + 4 * 3
        @test olon + f32(b, o_dlon) ≈ 172.0 atol = 1e-7
        @test olat + f32(b, o_dlat + 4 * 6) ≈ -42.999 atol = 1e-7     # triangle apex
        @test f32(b, o_elev) == 10.0f0 && isnan(f32(b, o_elev + 8))
        @test f32(b, o_base + 4) == 11.5f0
        @test m.ids == ["c1", "c2", "c3"] && m.lon[1] ≈ 172.0005
        # the JavaScript tests decode this fixture: keep the two sides in step
        if get(ENV, "FLOODA5_UPDATE_FIXTURES", "") == "1"
            mkpath(dirname(FIXTURE)); write(FIXTURE, b)
        end
        @test isfile(FIXTURE) && read(FIXTURE) == b
        @test_throws ErrorException VS.encode_mesh([[[0.0, 0.0], [1.0, 0.0]]], ["x"], [0.0], [0.0])
        @test_throws ErrorException VS.encode_mesh([[[0.0, 0.0], [1.0, 0.0], [1.0, 1.0]]], ["x", "y"], [0.0], [0.0])
        @test_throws ErrorException VS.encode_mesh([[[0.0, 0.0], [1.0, 0.0], [0.0, 0.0]]], ["x"], [0.0], [0.0])   # closed: 2
        @test_throws ErrorException VS.encode_mesh(Any[], String[], Float64[], Float64[])
    end

    @testset "mesh encoding: the bytes and centres of the encoder before 0.10.2 (CSR, one buffer)" begin
        rings = small_mesh_rings()
        want, wl, wa = ref_encode_mesh(rings, [10.0, 11.5, NaN], [9.5, 11.5, 12.0])
        m = small_mesh()
        @test m.bytes == want && m.lon == wl && m.lat == wa
        for seed in 1:5
            rings = random_rings(300; seed)
            n = length(rings)
            elev = [isodd(i) ? 100 + i / 7 : (i % 10 == 0 ? NaN : 90 - i / 3) for i in 1:n]
            base = elev .- 0.5
            want, wl, wa = ref_encode_mesh(rings, elev, base)
            m = VS.encode_mesh(rings, string.(1:n), elev, base)
            @test m.bytes == want
            @test m.lon == wl && m.lat == wa                 # (bit for bit: the same sums)
            @test all(i -> m.elevation[i] === Float32(elev[i]), 1:n)
            # straight from CSR arrays (the output file's layout), centres given
            offs = cumsum([0; [VS._ring_length(r) for r in rings]])
            pts = [VS._ring_point(r, j) for r in rings for j in 1:VS._ring_length(r)]
            m2 = VS.encode_mesh_csr(offs, first.(pts), last.(pts), string.(1:n), elev, base; lon = wl, lat = wa)
            @test m2.bytes == want && m2.lon == wl
        end
    end

    @testset "depth datum" begin
        e = [1.0, 2.0, 3.0]
        @test VS.depth_datum(:standard, e, Dict()) == e
        @test VS.depth_datum("sgs", e, Dict("sgs_z_min" => [0.5, NaN, 2.0])) == [0.5, 2.0, 2.0]
        @test VS.depth_datum(:swe, e, Dict("sgs_z_min" => [0.0, 0.0, 0.0])) == e
    end

    @testset "frame budget" begin
        f = VS.LiveFrames(10 * 3 * 4)               # room for 10 frames of 3 Float32
        for k in 1:25
            push!(f.ids, k); push!(f.t, k); push!(f.data, Dict("h" => Float32[k, k, k]))
            f.bytes += 12
            VS._decimate!(f)
            @test f.bytes <= f.budget
            @test f.ids[1] == 1 && f.ids[end] == k  # first and latest always kept
            @test issorted(f.ids)
        end
    end

    @testset "live server" begin
        port = free_port()
        vis = VS.start(; port, min_interval = 0.2, info = Dict("label" => "test", "flow_model" => "standard"),
                       config = Dict("vertical_offset" => 1.5))
        try
            @test json_(port, "/api/info")["mesh_ready"] == false
            @test get_(port, "/api/mesh").status == 204
            m = small_mesh()
            VS.set_mesh!(vis, m)
            r = get_(port, "/api/mesh")
            @test r.status == 200 && r.body == m.bytes

            @test VS.wants_frame(vis)
            id1 = VS.push_frame!(vis, 10.0, Dict("water_depth" => [0.0, 0.5, 1.0], "velocity" => [0.0, 0.1, 0.2]))
            @test !VS.wants_frame(vis)              # thinned until min_interval has passed
            sleep(0.25)
            @test !VS.wants_frame(vis)              # … and no viewer connected (0.15.1)
            vis.n_clients = 1                       # (as if one were; test/test_vis_live_pacing.jl: a real one)
            @test VS.wants_frame(vis)
            id2 = VS.push_frame!(vis, 20.0, Dict("water_depth" => [0.0, 0.6, 1.1], "velocity" => [0.0, 0.1, 0.3]))
            fl = json_(port, "/api/frames")
            @test fl["complete"] == false
            @test [x["id"] for x in fl["frames"]] == [id1, id2] && fl["frames"][2]["t"] == 20.0
            d = get_(port, "/api/frames/$id2/water_depth")
            @test d.status == 200 && reinterpret(Float32, d.body) == Float32[0.0, 0.6, 1.1]
            @test get_(port, "/api/frames/$id2/nonesuch").status == 404
            @test get_(port, "/api/frames/999/water_depth").status == 404
            @test get_(port, "/api/frames/x/water_depth").status == 400
            info = json_(port, "/api/info")
            @test info["protocol"] == 2 && info["mode"] == "live" && info["frames"] == 2
            @test sort(String.(info["vars"])) == ["velocity", "water_depth"] && info["n_cells"] == 3
            c = json_(port, "/api/cell/1?frame=$id2")
            @test c["id"] == "c2" && c["values"]["water_depth"] ≈ 0.6 && c["base"] == 11.5
            @test json_(port, "/api/cell/2")["elevation"] === nothing      # NaN → null
            @test get_(port, "/api/cell/3").status == 404
            cfg = json_(port, "/api/config")
            @test cfg["protocol"] == 2 && cfg["vertical_offset"] == 1.5
            @test endswith(cfg["cesium_url"], "/") && haskey(cfg, "ion_token")
            @test occursin("chart.js@", cfg["chartjs_url"])
            # the viewer shows the FloodA5 version (0.9.1): the repository's VERSION file
            @test cfg["version"] == strip(read(joinpath(@__DIR__, "..", "VERSION"), String))

            # a cell's series over the live frames (time-series plots)
            sr = json_(port, "/api/series/1?var=water_depth")
            @test sr["index"] == 1 && sr["id"] == "c2" && sr["var"] == "water_depth"
            @test sr["frames"] == [id1, id2] && sr["t"] == [10.0, 20.0]
            @test Float32.(sr["values"]) == Float32[0.5, 0.6]
            @test Float32.(json_(port, "/api/series/2?var=velocity")["values"]) == Float32[0.2, 0.3]
            @test json_(port, "/api/series/0")["var"] == "water_depth"           # the default variable
            @test get_(port, "/api/series/1?var=nonesuch").status == 404
            @test get_(port, "/api/series/3").status == 404
            @test get_(port, "/api/series/x").status == 404

            # the run record (Run tab) and the variable descriptions (About tab)
            @test isempty(json_(port, "/api/run"))                       # none set yet
            VS.set_run!(vis, Dict("flow_model" => "standard", "argv" => ["--dx", "25"],
                                  "mesh" => Dict("n_cells" => 3)))
            rec = json_(port, "/api/run")
            @test rec["flow_model"] == "standard" && rec["argv"] == ["--dx", "25"] && rec["mesh"]["n_cells"] == 3
            ab = json_(port, "/api/about")
            for v in ("water_depth", "level", "velocity", "saturation", "elevation")
                @test !isempty(ab["variables"][v]["label"]) && !isempty(ab["variables"][v]["definition"])
            end
            @test haskey(ab["topics"], "colour_range") && haskey(ab["topics"], "vertical_offset")

            # colour ranges over the run: wet cells (depth ≥ wet) of every frame so far
            rr = json_(port, "/api/ranges?wet=0.05")
            @test rr["complete"] == false && rr["frames"] == 2 && rr["of"] == 2 && rr["wet"] == 0.05
            dr = rr["vars"]["water_depth"]                      # wet depths 0.5, 1.0, 0.6, 1.1
            @test dr["n"] == 4 && isapprox(dr["min"], 0.5; atol = 1e-6) && isapprox(dr["max"], 1.1; atol = 1e-6)
            @test isapprox(dr["p02"], 0.506; atol = 1e-5) && isapprox(dr["p98"], 1.094; atol = 1e-5)
            @test rr["vars"]["velocity"]["n"] == 4 && isapprox(rr["vars"]["velocity"]["max"], 0.3; atol = 1e-6)
            lv = rr["vars"]["level"]                            # base + depth (cell 2: 11.5 + 0.5, …)
            @test lv["n"] == 4 && isapprox(lv["min"], 12.0; atol = 1e-5)
            @test json_(port, "/api/ranges?wet=0.55")["vars"]["water_depth"]["n"] == 3
            @test json_(port, "/api/ranges?wet=nonsense")["wet"] == 0.05
            @test json_(port, "/api/ranges?wet=0")["vars"]["water_depth"]["n"] == 6

            # WebSocket: frame and complete messages to a connected client …
            msgs = Channel{Any}(32)
            ws_task = @async HTTP.WebSockets.open("ws://127.0.0.1:$port/api/live") do ws
                for m in ws
                    put!(msgs, JSON3.read(m))
                    JSON3.read(m)["type"] == "complete" && break
                end
            end
            hello = take!(msgs)
            @test hello["type"] == "hello" && hello["complete"] == false && hello["frames"] == 2 &&
                  hello["mesh_ready"] == true
            sleep(0.25)
            id3 = VS.push_frame!(vis, 30.0, Dict("water_depth" => [0.1, 0.7, 1.2], "velocity" => [0.0, 0.2, 0.3]))
            fm = take!(msgs)
            @test fm["type"] == "frame" && fm["id"] == id3 && fm["t"] == 30.0
            VS.notify_complete!(vis)
            @test take!(msgs)["type"] == "complete"
            wait(ws_task)
            # … and a client that connects after the end is told so in its hello
            lateref = Ref{Any}(nothing)
            HTTP.WebSockets.open("ws://127.0.0.1:$port/api/live") do ws
                lateref[] = JSON3.read(HTTP.WebSockets.receive(ws))
            end
            late = lateref[]
            @test late["type"] == "hello"
            @test late["complete"] == true
            @test late["frames"] == 3
            @test json_(port, "/api/frames")["complete"] == true
            # the ranges follow the new frame (not the cached two-frame answer)
            rr = json_(port, "/api/ranges?wet=0.05")
            @test rr["complete"] == true && rr["frames"] == 3 && rr["vars"]["water_depth"]["n"] == 7

            # static files, path checks, Host guard
            for v in ("cesium", "giro3d")                 # both viewers are served
                r = get_(port, "/viz/$v/index.html")
                @test r.status == 200 && occursin("text/html", HTTP.header(r, "Content-Type"))
                @test get_(port, "/viz/$v/js/main.js").status == 200
            end
            r = get_(port, "/viz/viewer-common/js/app.js")
            @test r.status == 200 && occursin("javascript", HTTP.header(r, "Content-Type"))
            # boat mode (0.9.4; boat v2: the RIB is built in code, no model files): the boat's modules
            for f in ("giro3d/js/boat.js", "giro3d/js/rib.js", "giro3d/js/wake.js", "viewer-common/js/boat-physics.js",
                      "viewer-common/js/boat-geometry.js", "viewer-common/js/boat-effects.js", "viewer-common/js/boat-sound.js")
                r = get_(port, "/viz/$f")
                @test r.status == 200 && occursin("javascript", HTTP.header(r, "Content-Type"))
            end
            # flow particles: the shared modules and each engine's trail layer; the offset diagnostics
            for f in ("viewer-common/js/flow.js", "viewer-common/js/flowctl.js",
                      "giro3d/js/flowlayer.js", "cesium/js/flowlayer.js", "viewer-common/js/offset.js")
                @test get_(port, "/viz/$f").status == 200
            end
            @test get_(port, "/").status == 200           # redirected to the viewer
            r = HTTP.get("http://127.0.0.1:$port/?basemap=osm"; redirect = false, status_exception = false)
            @test r.status == 302 && HTTP.header(r, "Location") == "/viz/cesium/index.html?basemap=osm"
            @test get_(port, "/viz/VisualisationServer.jl").status == 404     # only the viewer directories
            @test get_(port, "/viz/plots/makie.jl").status == 404
            @test get_(port, "/viz/../FloodModel.jl").status in (403, 404)
            @test get_(port, "/viz/cesium/../../FloodModel.jl").status in (403, 404)
            @test get_(port, "/viz/cesium/%2e%2e/%2e%2e/FloodModel.jl").status in (403, 404)
            @test get_(port, "/viz/cesium/..%5C..%5CFloodModel.jl").status in (403, 404)
            @test get_(port, "/viz/viewer-common/config.json").status == 404
            @test get_(port, "/viz/viewer-common/config.example.json").status == 200
            @test get_(port, "/viz/cesium/nonesuch.js").status == 404
            @test get_(port, "/api/info"; headers = ["Host" => "evil.example:$port"]).status == 403
            @test get_(port, "/api/info"; headers = ["Host" => "localhost:$port"]).status == 200
            @test HTTP.post("http://127.0.0.1:$port/api/info"; status_exception = false).status == 405

            # The server answers while this (main) task computes, as the time
            # loop does: in Julia 1.12 the main task runs on interactive thread 1,
            # the pool the server uses, so the loop yields once per "step"
            # (FloodModel.jl run_simulation! does the same with --vis cesium).
            t0 = time(); lat = Ref(NaN)
            probe = Threads.@spawn begin
                t1 = time(); get_(port, "/api/info"); lat[] = time() - t1
            end
            x = 0.0
            while time() - t0 < 2.0
                t_step = time()
                while time() - t_step < 0.01     # a 10 ms step without yielding
                    x += sin(x)
                end
                yield()
            end
            wait(probe)
            @test lat[] < 0.5
        finally
            VS.stop(vis)
        end
        sleep(0.2)
        @test VS._port_free("127.0.0.1", port)
    end

    @testset "replay server" begin
        port = free_port()
        vis = VS.start(; port)
        try
            VS.set_mesh!(vis, small_mesh())
            reads = Ref(0)
            VS.set_replay!(vis, [0.0, 60.0, 120.0], ["water_depth"],
                           (k, v) -> (reads[] += 1; Float32[k, k + 1, k + 2]))
            @test !VS.wants_frame(vis)
            @test_throws ErrorException VS.push_frame!(vis, 1.0, Dict("water_depth" => [0.0, 0, 0]))
            fl = json_(port, "/api/frames")
            @test fl["complete"] == true && [x["t"] for x in fl["frames"]] == [0.0, 60.0, 120.0]
            @test reinterpret(Float32, get_(port, "/api/frames/2/water_depth").body) == Float32[2, 3, 4]
            get_(port, "/api/frames/2/water_depth")
            @test reads[] == 1                       # cached
            @test get_(port, "/api/frames/4/water_depth").status == 404
            # frames are answered from the cached array itself (no copy)
            @test parent(VS._le_bytes(VS._frame_data(vis, 2, "water_depth"))) === vis.cache[(2, "water_depth")]
            @test json_(port, "/api/info")["mode"] == "replay"
            # series without a series reader: frame by frame (k, k+1, k+2 at cell 2 → k+1)
            sr = json_(port, "/api/series/1?var=water_depth")
            @test sr["frames"] == [1, 2, 3] && sr["t"] == [0.0, 60.0, 120.0] && sr["values"] == [2, 3, 4]
            @test get_(port, "/api/series/1?var=velocity").status == 404
            # ranges over a replay: frames k = 1, 2, 3 hold k, k+1, k+2
            rr = json_(port, "/api/ranges")
            @test rr["complete"] == true && rr["frames"] == 3 && rr["wet"] == 0.05
            @test rr["vars"]["water_depth"]["n"] == 9 && rr["vars"]["water_depth"]["min"] == 1 &&
                  rr["vars"]["water_depth"]["max"] == 5
            n_reads = reads[]
            json_(port, "/api/ranges")
            @test reads[] == n_reads                  # cached
            @test VS.run_ranges(vis; max_frames = 2).frames == 2      # frames spread over the run
            @test VS.run_ranges(vis; max_values = 3).vars["water_depth"].n == 3   # cells subsampled
            # stop() releases connected clients (their read loops end)
            n_seen = Ref(0)
            client = @async try
                HTTP.WebSockets.open("ws://127.0.0.1:$port/api/live") do ws
                    for _ in ws
                        n_seen[] += 1
                    end
                end
            catch
            end
            t0 = time(); while n_seen[] == 0 && time() - t0 < 10; sleep(0.05); end
            @test n_seen[] >= 1                       # the hello
            VS.stop(vis)
            t0 = time(); while !istaskdone(client) && time() - t0 < 10; sleep(0.05); end
            @test istaskdone(client)
        finally
            VS.stop(vis)
        end
    end

    @testset "static layers (Manning's n, …): /api/static, info, ranges, cell" begin
        @test VS.static_layer_names(["sgs_z_min", "manning_n", "elevations", "cell_area", "friction", "center_lons",
                                     "center_lats", "dem_registration", "cell_size_m", "landcover"]) ==
              ["friction", "landcover", "manning_n"]
        port = free_port()
        vis = VS.start(; port)
        try
            VS.set_mesh!(vis, small_mesh())
            VS.set_replay!(vis, [0.0, 60.0], ["water_depth"], (k, v) -> Float32[0.2, 0.0, 1.0])
            @test json_(port, "/api/info")["static"] == []
            @test get_(port, "/api/static/manning_n").status == 404
            # replay: read when first asked for, then kept; one cell read alone until then
            reads = Ref(0); cells = Ref(0)
            src = Dict("manning_n" => [0.035, 0.1, NaN], "landcover" => [1, 2, 3])
            VS.set_static!(vis, ["landcover", "manning_n"], v -> (reads[] += 1; src[v]);
                           cell = (v, k) -> (cells[] += 1; src[v][k]))
            @test json_(port, "/api/info")["static"] == ["landcover", "manning_n"]
            c = json_(port, "/api/cell/0")
            @test c["values"]["manning_n"] ≈ 0.035 && c["values"]["landcover"] == 1
            @test cells[] == 2 && reads[] == 0
            @test json_(port, "/api/cell/2")["values"]["manning_n"] === nothing          # NaN → null
            @test isequal(collect(reinterpret(Float32, get_(port, "/api/static/manning_n").body)), Float32[0.035, 0.1, NaN])
            get_(port, "/api/static/manning_n")
            @test reads[] == 1                                                         # kept
            n0 = cells[]; json_(port, "/api/cell/1?frame=1"); @test cells[] == n0 + 1   # (landcover not read yet)
            c = json_(port, "/api/cell/1?frame=1")
            @test c["values"]["manning_n"] ≈ 0.1 && c["values"]["water_depth"] ≈ 0.0
            for p in ("/api/static/nonesuch", "/api/static/water_depth", "/api/static", "/api/series/0?var=manning_n")
                @test get_(port, p).status == 404
            end
            # ranges: every cell with a value (no wet threshold), computed once
            rr = json_(port, "/api/ranges?wet=0.5")["vars"]
            @test rr["manning_n"]["n"] == 2 && rr["manning_n"]["min"] ≈ 0.035 && rr["manning_n"]["max"] ≈ 0.1
            @test rr["landcover"]["n"] == 3 && rr["landcover"]["p02"] ≈ 1.04
            @test rr["water_depth"]["n"] == 2                                          # (frames: wet cells)
            n1 = reads[]; json_(port, "/api/ranges?wet=0"); @test reads[] == n1
            @test VS.static_ranges(vis; max_values = 2)["manning_n"].n == 2            # (computed once: kept)
            # a field of the wrong length is not served
            VS.set_static!(vis, ["manning_n"], v -> [1.0, 2.0])
            @test get_(port, "/api/static/manning_n").status == 404
            # live: the values given (mesh order), added to those served
            VS.set_static!(vis, "manning_n", [0.03, 0.04, 0.05])
            VS.set_static!(vis, "porosity", [0.5, 0.6, 0.7])
            @test json_(port, "/api/info")["static"] == ["manning_n", "porosity"]
            @test reinterpret(Float32, get_(port, "/api/static/porosity").body) == Float32[0.5, 0.6, 0.7]
            @test json_(port, "/api/ranges")["vars"]["manning_n"]["max"] ≈ 0.05
            @test_throws ErrorException VS.set_static!(vis, "manning_n", [0.03, 0.04])
            # a new mesh drops them
            VS.set_mesh!(vis, small_mesh())
            @test json_(port, "/api/info")["static"] == []
            @test get_(port, "/api/static/porosity").status == 404
        finally
            VS.stop(vis)
        end
    end

    @testset "inputs (/api/inputs): none until set, then as given; a copy each time" begin
        port = free_port()
        vis = VS.start(; port)
        try
            a = json_(port, "/api/inputs")
            @test a["available"] == false && occursin("no inputs record", a["note"])
            rec = Dict{String,Any}("available" => true, "derived" => false, "note" => "",
                                   "attrs" => Dict{String,Any}("layout_version" => 1, "cell_order" => "simulation"),
                                   "sources" => Dict{String,Any}("kind" => ["inflow"], "cell" => [2], "lon" => [172.0015],
                                                                 "lat" => [-42.9995], "series_offsets" => [0, 2],
                                                                 "series_t" => [0.0, 60.0], "series_q" => [1.0, nothing],
                                                                 "attrs" => Dict{String,Any}("n" => 1)))
            VS.set_inputs!(vis, rec)
            b = json_(port, "/api/inputs")
            @test b["available"] == true && b["attrs"]["cell_order"] == "simulation"
            @test b["sources"]["kind"] == ["inflow"] && b["sources"]["series_q"][2] === nothing
            @test !haskey(b, :applied)                                   # (a live run: no volumes per frame)
            rec["note"] = "changed after"                                # (the server keeps its own copy)
            @test json_(port, "/api/inputs")["note"] == ""
            @test get_(port, "/api/inputs/x").status == 404
        finally
            VS.stop(vis)
        end
    end

    @testset "replay cache: bounded in bytes" begin
        port = free_port()
        vis = VS.start(; port, cache_budget_mb = 3 * 1000 * 4 / 2^20)      # three frames of 1000 cells
        try
            @test vis.cache_budget == 12000 && vis.cache_size == 48
            reads = Ref(0)
            VS.set_replay!(vis, collect(0.0:60.0:600.0), ["water_depth", "velocity"],
                           (k, v) -> (reads[] += 1; fill(Float32(k), 1000)))
            for k in 1:11, v in ("water_depth", "velocity")
                @test VS._frame_data(vis, k, v) == fill(Float32(k), 1000)
                @test vis.cache_bytes == sum(sizeof, values(vis.cache)) <= 12000
                @test length(vis.cache) == length(vis.cache_order) <= 3
            end
            @test length(vis.cache) == 3
            @test vis.cache_order == [(10, "velocity"), (11, "water_depth"), (11, "velocity")]
            n = reads[]; VS._frame_data(vis, 11, "water_depth"); @test reads[] == n        # still cached
            VS._frame_data(vis, 1, "water_depth"); @test reads[] == n + 1                    # read again
            tiny = VS.start(; port = free_port(), cache_budget_mb = 1e-6)                  # smaller than a frame: two kept
            try
                VS.set_replay!(tiny, [0.0, 1.0, 2.0], ["water_depth"], (k, v) -> fill(Float32(k), 1000))
                for k in 1:3; VS._frame_data(tiny, k, "water_depth"); end
                @test tiny.cache_order == [(2, "water_depth"), (3, "water_depth")] && tiny.cache_bytes == 8000
                VS.set_replay!(tiny, [0.0], ["water_depth"], (k, v) -> Float32[1])
                @test tiny.cache_bytes == 0 && isempty(tiny.cache)
            finally
                VS.stop(tiny)
            end
            withenv("FLOODA5_VIS_CACHE_MB" => "2") do
                v2 = VS.start(; port = free_port())
                @test v2.cache_budget == 2 * 2^20
                VS.stop(v2)
            end
        finally
            VS.stop(vis)
        end
    end

    @testset "hazard variables and statistics" begin
        port = free_port()
        vis = VS.start(; port)
        try
            VS.set_mesh!(vis, small_mesh())
            # depth and speed over three frames (cells 1–3)
            D = Float32[0.0 0.3 1.0; 0.2 0.5 0.0; 0.4 2.0 NaN]       # frame k = column k
            V = Float32[0.0 1.0 2.5; 0.5 0.5 0.0; 0.1 0.5 0.0]
            VS.set_replay!(vis, [0.0, 60.0, 120.0], ["water_depth", "velocity"],
                           (k, v) -> v == "water_depth" ? D[:, k] : V[:, k])
            info = json_(port, "/api/info")
            @test sort(String.(info["derived"])) == ["depth_velocity", "hazard_class_arr", "hazard_degree", "hazard_rating"]
            @test String.(info["stats"]) == collect(VS.STAT_VARS)
            f32b(r) = reinterpret(Float32, r.body)
            dv = f32b(get_(port, "/api/frames/2/depth_velocity"))
            @test dv ≈ Float32[0.3, 0.25, 1.0]
            # Defra HR with the land use from the query (urban: DF 0 / 1 / 1)
            hr = f32b(get_(port, "/api/frames/2/hazard_rating?landuse=urban"))
            @test hr ≈ Float32[0.3 * 1.5 + 1, 0.5 * 1.0 + 1, 2.0 * 1.0 + 1]
            @test f32b(get_(port, "/api/frames/2/hazard_rating"))[1] ≈ 0.3 * 1.5 + 1      # fd2320
            @test f32b(get_(port, "/api/frames/2/hazard_rating?landuse=pasture"))[1] ≈ 0.45
            # the same code as FloodA5Analysis would run: analysis/hazard.jl
            p = VS.HazardParams(mass = 50.0, height = 1.6)
            hd = f32b(get_(port, "/api/frames/2/hazard_degree?mass=50&height=1.6"))
            @test hd ≈ VS.derive_hazard("hazard_degree", D[:, 2], V[:, 2], p)
            @test f32b(get_(port, "/api/frames/1/hazard_class_arr")) == Float32[0, 1, 2]
            @test isnan(f32b(get_(port, "/api/frames/3/depth_velocity"))[3])
            # a cell's series derives the same way as a frame (any length)
            @test VS.derived_values("depth_velocity", n -> n == "water_depth" ? D[1, :] : V[1, :], p) ≈ Float32[0, 0.3, 2.5]
            @test VS.derived_values("depth_velocity", n -> nothing, p) === nothing
            # … and over HTTP: /api/series of a hazard variable, with the parameters
            sr = json_(port, "/api/series/0?var=hazard_rating&landuse=urban")
            @test sr["t"] == [0.0, 60.0, 120.0]
            @test Float32.(something.(sr["values"], NaN)) ≈
                  VS.derive_hazard("hazard_rating", D[1, :], V[1, :], VS.HazardParams(landuse = "urban")) nans = true
            @test Float32.(sr["values"][2:3]) ≈ Float32[0.3 * 1.5 + 1, 1.0 * 3.0 + 1]
            @test Float32.(json_(port, "/api/series/0?var=depth_velocity")["values"]) ≈ Float32[0, 0.3, 2.5]
            @test Float32.(json_(port, "/api/series/1?var=hazard_degree&mass=50&height=1.6")["values"]) ≈
                  VS.derive_hazard("hazard_degree", D[2, :], V[2, :], p)
            @test get_(port, "/api/series/0?var=max_water_depth").status == 404          # statistics: no series
            c = json_(port, "/api/cell/0?frame=2&landuse=urban")
            @test c["values"]["hazard_rating"] ≈ 1.45 && c["values"]["depth_velocity"] ≈ 0.3
            # ranges include the hazard variables (with the parameters)
            rr = json_(port, "/api/ranges?wet=0.05&landuse=none")
            @test rr["vars"]["depth_velocity"]["max"] ≈ 2.5 && rr["vars"]["hazard_rating"]["max"] ≈ 3.0
            @test json_(port, "/api/ranges?wet=0.05&landuse=urban")["vars"]["hazard_rating"]["max"] ≈ 4.0
            # statistics over the run
            st(name, q = "") = f32b(get_(port, "/api/stats/$name$q"))
            @test st("max_water_depth") == Float32[1.0, 0.5, 2.0]
            @test st("max_velocity") == Float32[2.5, 0.5, 0.5]
            @test st("max_depth_velocity") ≈ Float32[2.5, 0.25, 1.0]
            t1 = st("time_first_flooded", "?flood_depth=0.25")
            @test t1[1:2] == Float32[60, 60] && t1[3] == 0
            @test st("flood_duration", "?flood_depth=0.25") == Float32[90, 60, 90]  # weights 30, 60, 30
            @test isnan(st("time_first_flooded", "?flood_depth=5")[1])
            @test get_(port, "/api/stats/nonesuch").status == 404
            @test length(vis.stats) == 3                                   # one entry per parameter set
            st("max_water_depth", "?flood_depth=0.25")
            @test length(vis.stats) == 3                                   # cached
        finally
            VS.stop(vis)
        end
        # live: statistics over the frames kept so far, recomputed as frames arrive
        port = free_port()
        vis = VS.start(; port, min_interval = 0.0)
        try
            VS.set_mesh!(vis, small_mesh())
            VS.push_frame!(vis, 0.0, Dict("water_depth" => [0.0, 0.2, 0.4]))
            @test isempty(json_(port, "/api/info")["derived"])            # no velocity: no hazard
            @test String.(json_(port, "/api/info")["stats"]) == ["max_water_depth", "time_max_water_depth", "time_first_flooded", "flood_duration"]
            @test reinterpret(Float32, get_(port, "/api/stats/max_water_depth").body) == Float32[0, 0.2, 0.4]
            @test get_(port, "/api/stats/max_velocity").status == 404
            VS.push_frame!(vis, 10.0, Dict("water_depth" => [0.5, 0.1, 0.4]))
            @test reinterpret(Float32, get_(port, "/api/stats/max_water_depth").body) == Float32[0.5, 0.2, 0.4]
        finally
            VS.stop(vis)
        end
    end

    @testset "port in use" begin
        port = free_port()
        vis = VS.start(; port)
        try
            @test_throws ErrorException VS.start(; port)
        finally
            VS.stop(vis)
        end
    end

    @testset "shared palettes (palettes.json)" begin
        good = Dict("flooda5_palettes" => 1,
                    "palettes" => [Dict("name" => " Team depth ",
                                        "stops" => [Dict("pos" => 0, "color" => "#C6EBFF"),
                                                    Dict("pos" => 1, "color" => "#0a1964")])])
        ps, err = VS.validate_palettes(JSON3.read(JSON3.write(good)))
        @test err === nothing && length(ps) == 1
        @test ps[1]["name"] == "Team depth" && ps[1]["stops"][1]["color"] == "#c6ebff"
        stops = good["palettes"][1]["stops"]
        bad_palettes = Any[
            Dict("name" => "x"),                                             # no stops
            Dict("name" => "x", "stops" => stops, "extra" => 1),             # unknown key
            Dict("name" => "", "stops" => stops),
            Dict("name" => "x"^41, "stops" => stops),
            Dict("name" => "a" * Char(7) * "b", "stops" => stops),           # control character
            Dict("name" => 42, "stops" => stops),
            Dict("name" => "x", "stops" => stops[1:1]),
            Dict("name" => "x", "stops" => [Dict("pos" => i / 32, "color" => "#000000") for i in 0:32]),
            Dict("name" => "x", "stops" => reverse(stops)),                  # unsorted
            Dict("name" => "x", "stops" => [stops[1], Dict("pos" => 1.5, "color" => "#000000")]),
            Dict("name" => "x", "stops" => [stops[1], Dict("pos" => "1", "color" => "#000000")]),
            Dict("name" => "x", "stops" => [stops[1], Dict("pos" => true, "color" => "#000000")]),
            Dict("name" => "x", "stops" => [stops[1], Dict("pos" => 1, "color" => "blue")]),
            Dict("name" => "x", "stops" => [stops[1], Dict("pos" => 1, "color" => "#fff")]),
            Dict("name" => "x", "stops" => [stops[1], Dict("pos" => 1, "color" => "#000000", "a" => 1)]),
        ]
        for p in bad_palettes
            d = Dict("flooda5_palettes" => 1, "palettes" => [p])
            @test VS.validate_palettes(JSON3.read(JSON3.write(d)))[1] === nothing
        end
        for d in Any[[], Dict("palettes" => [good["palettes"][1]]),
                     Dict("flooda5_palettes" => 2, "palettes" => good["palettes"]),
                     Dict("flooda5_palettes" => 1, "palettes" => good["palettes"], "x" => 1),
                     Dict("flooda5_palettes" => 1, "palettes" => []),
                     Dict("flooda5_palettes" => 1, "palettes" => [Dict("name" => "p$i", "stops" => stops) for i in 1:65]),
                     Dict("flooda5_palettes" => 1, "palettes" => [Dict("name" => "A", "stops" => stops),
                                                                  Dict("name" => "a", "stops" => stops)])]
            @test VS.validate_palettes(JSON3.read(JSON3.write(d)))[1] === nothing
        end

        # Over HTTP, from a viewer directory with palettes.json beside config.json
        viz = mktempdir()
        common = joinpath(viz, "viewer-common")
        mkpath(common)
        write(joinpath(common, "app.js"), "// app")
        write(joinpath(common, "config.json"), JSON3.write(Dict("cesium_ion_token" => "SECRET-CONFIG")))
        write(joinpath(common, "keys.json"), JSON3.write(Dict("FLOODA5_CESIUM_ION_TOKEN" => "SECRET-KEYS")))
        pal = joinpath(common, "palettes.json")
        port = free_port()
        vis = VS.start(; port, viz_dir = viz)
        try
            r = json_(port, "/api/palettes")                      # absent: nothing offered, no error
            @test r["flooda5_palettes"] == 1 && isempty(r["palettes"]) && !haskey(r, "error")
            write(pal, JSON3.write(good))
            r = json_(port, "/api/palettes")                      # read on each request
            @test length(r["palettes"]) == 1 && r["palettes"][1]["name"] == "Team depth" && !haskey(r, "error")
            @test r["palettes"][1]["stops"][2]["pos"] == 1
            write(pal, "{ not json")
            r = json_(port, "/api/palettes")
            @test isempty(r["palettes"]) && occursin("palettes.json", r["error"])
            write(pal, JSON3.write(Dict("flooda5_palettes" => 1, "palettes" => [bad_palettes[9]])))
            r = json_(port, "/api/palettes")
            @test isempty(r["palettes"]) && occursin("sorted", r["error"])
            big = Dict("flooda5_palettes" => 1, "palettes" => [Dict("name" => "x", "stops" => stops)])
            write(pal, JSON3.write(big) * " "^(300 * 1024))      # valid JSON, but over the size limit
            r = json_(port, "/api/palettes")
            @test isempty(r["palettes"]) && occursin("256 KiB", r["error"])
            write(pal, JSON3.write(good))
            # palettes.json only through /api/palettes; config.json and keys.json never
            @test get_(port, "/viz/viewer-common/app.js").status == 200
            for f in ("palettes.json", "config.json", "keys.json")
                r = get_(port, "/viz/viewer-common/$f")
                @test r.status == 404
                @test !occursin("SECRET", String(r.body))
            end
            @test !occursin("SECRET", String(get_(port, "/api/palettes").body))
            @test get_(port, "/viz/viewer-common/../viewer-common/keys.json").status in (403, 404)
        finally
            VS.stop(vis)
        end
    end

    @testset "basemaps (basemaps.json, /api/basemaps)" begin
        common_dir = joinpath(@__DIR__, "..", "visualisation", "viewer-common")
        # the shipped files pass, the ready-made basemaps need no key, the examples name keys only
        for f in ("basemaps.json", "basemaps.example.json")
            bs, err = VS.validate_basemaps(JSON3.read(read(joinpath(common_dir, f), String)))
            @test err === nothing
            @test bs !== nothing && all(b -> !isempty(b["attribution"]), bs)
            f == "basemaps.json" && @test all(b -> !haskey(b, "key"), bs)
            f == "basemaps.example.json" && @test count(b -> haskey(b, "key"), bs) >= 8
        end
        xyz = Dict("id" => "my-map", "label" => " My map ", "kind" => "xyz",
                   "url" => "https://tiles.example.org/{z}/{x}/{y}.png", "attribution" => "© Example")
        b, err = VS.validate_basemap(xyz)
        @test err === nothing && b["label"] == "My map" && b["projection"] == "EPSG:3857" &&
              b["tileSize"] == 256 && b["minZoom"] == 0 && b["maxZoom"] == 19
        @test VS.validate_basemap(merge(xyz, Dict("kind" => "terrarium")))[1]["heights"] == "geoid"
        w = VS.validate_basemap(merge(xyz, Dict("kind" => "wms", "url" => "https://x.org/wms", "layers" => "a,b")))[1]
        @test w["version"] == "1.3.0" && w["format"] == "image/png" && w["styles"] == ""
        @test VS.validate_basemap(merge(xyz, Dict("url" => "https://x.org/{k}/{z}/{x}/{y}", "key" => "FLOODA5_K")))[1] === nothing
        @test VS.validate_basemap(merge(xyz, Dict("url" => "https://x.org/{key}/{z}/{x}/{y}",
                                                  "key" => "FLOODA5_K")))[1]["keyPlacement"] == "path"
        bad = Any[Dict("id" => "Upper"), Dict("id" => "google3d"), Dict("id" => "terrain"), Dict("kind" => "arcgis"),
                  Dict("colour" => "red"), Dict("layers" => "a"), Dict("heights" => "geoid"), Dict("label" => ""),
                  Dict("attribution" => "  "), Dict("attributionUrl" => "javascript:x"),
                  Dict("url" => "ftp://x.org/{z}/{x}/{y}"), Dict("url" => "/tiles/{z}/{x}/{y}.png"),
                  Dict("url" => "https://x.org/{z}/{x}/{y}.png\"x"), Dict("url" => "https://x.org/{z}/{x}.png"),
                  Dict("url" => "https://x.org/{z}/{x}/{y}/{bbox}"), Dict("url" => "https://{s}.x.org/{z}/{x}/{y}"),
                  Dict("subdomains" => ["a"]), Dict("projection" => "EPSG:27700"), Dict("tileSize" => 300),
                  Dict("maxZoom" => 25), Dict("maxZoom" => 2.5), Dict("minZoom" => 10, "maxZoom" => 5),
                  Dict("bounds" => [10, 0, 5, 1]), Dict("bounds" => [0, 0, 1]),
                  Dict("key" => "AWS_SECRET_ACCESS_KEY", "keyPlacement" => "query:k"),
                  Dict("key" => "FLOODA5_X"), Dict("keyPlacement" => "query:k"),
                  Dict("key" => "FLOODA5_X", "keyPlacement" => "query:a&b"), Dict("key" => "FLOODA5_X", "keyPlacement" => "path"),
                  Dict("url" => "https://x.org/{key}/{z}/{x}/{y}"),
                  Dict("kind" => "terrarium", "projection" => "EPSG:4326"),
                  Dict("kind" => "wms", "url" => "https://x.org/wms"),
                  Dict("kind" => "wms", "url" => "https://x.org/wms", "layers" => "a b"),
                  Dict("kind" => "wmts", "url" => "https://x.org/{TileMatrix}/{TileRow}", "layer" => "l", "tileMatrixSet" => "s")]
        for d in bad
            @test VS.validate_basemap(merge(xyz, d))[1] === nothing
        end
        @test VS.validate_basemaps(Dict("flooda5_basemaps" => 1, "basemaps" => [xyz, xyz]))[1] === nothing
        @test VS.validate_basemaps(Dict("flooda5_basemaps" => 1, "basemaps" => [], "x" => 1))[1] === nothing
        @test VS.validate_basemaps(Dict("flooda5_basemaps" => 2, "basemaps" => []))[1] === nothing
        @test VS.validate_basemaps(Dict("flooda5_basemaps" => 1, "basemaps" => []))[1] == Any[]

        # Over HTTP: the key comes from the environment (a fake one), is put in
        # the url, and never shows in basemaps.json, a static file or the log
        fake_name = "FLOODA5_TEST_BASEMAP_KEY"
        fake = "fake-" * string(rand(UInt64); base = 16)
        missing_name = "FLOODA5_TEST_MISSING_KEY"
        old = get(ENV, fake_name, nothing)
        ENV[fake_name] = fake
        delete!(ENV, missing_name)
        viz = mktempdir()
        common = joinpath(viz, "viewer-common")
        mkpath(common)
        bmf = joinpath(common, "basemaps.json")
        keyed = Dict("id" => "keyed", "label" => "Keyed", "kind" => "xyz", "attribution" => "© K",
                     "url" => "https://k.example.org/{z}/{x}/{y}.png?style=a",
                     "key" => fake_name, "keyPlacement" => "query:apikey")
        pathkey = Dict("id" => "pathkey", "label" => "Path key", "kind" => "terrain-rgb", "attribution" => "© P",
                       "url" => "https://p.example.org/{key}/{z}/{x}/{y}.png", "key" => fake_name)
        nokey = Dict("id" => "nokey", "label" => "No key", "kind" => "xyz", "attribution" => "© N",
                     "url" => "https://n.example.org/{z}/{x}/{y}.png", "key" => missing_name, "keyPlacement" => "query:key")
        logger = Test.TestLogger(min_level = Base.CoreLogging.Info)   # (HTTP.jl's own debug messages echo bodies)
        port = free_port()
        vis = Base.CoreLogging.with_logger(() -> VS.start(; port, viz_dir = viz), logger)
        try
            Base.CoreLogging.with_logger(logger) do
                r = json_(port, "/api/basemaps")                   # absent: nothing offered, no error
                @test r["flooda5_basemaps"] == 1 && isempty(r["basemaps"]) && !haskey(r, "error")
                write(bmf, JSON3.write(Dict("flooda5_basemaps" => 1, "basemaps" => [xyz, keyed, pathkey, nokey])))
                r = json_(port, "/api/basemaps")
                @test !haskey(r, "error")
                @test [b["id"] for b in r["basemaps"]] == ["my-map", "keyed", "pathkey", "nokey"]
                byid = Dict(String(b["id"]) => b for b in r["basemaps"])
                @test byid["my-map"]["available"] == true && byid["my-map"]["url"] == xyz["url"]
                @test byid["keyed"]["available"] == true
                @test byid["keyed"]["url"] == "https://k.example.org/{z}/{x}/{y}.png?style=a&apikey=$fake"
                @test byid["keyed"]["key"] == fake_name && !haskey(byid["keyed"], "keyPlacement")
                @test byid["pathkey"]["url"] == "https://p.example.org/$fake/{z}/{x}/{y}.png"
                @test byid["nokey"]["available"] == false && occursin(missing_name, byid["nokey"]["reason"])
                @test !occursin("key=", byid["nokey"]["url"])
                # the served form passes the served-form checks
                @test all(b -> VS.validate_basemap(b; served = true)[2] === nothing, r["basemaps"])
                # the key is in the answer only: not in the file, and the files are not served
                @test !occursin(fake, read(bmf, String))
                write(joinpath(common, "basemaps.local.json"), "{}")
                for f in ("basemaps.json", "basemaps.local.json")
                    rr = get_(port, "/viz/viewer-common/$f")
                    @test rr.status == 404 && !occursin(fake, String(rr.body))
                end
                # the user's basemaps.local.json: its own group by default; an id taken → left out, with an error
                mine = Dict("id" => "mine", "label" => "Mine", "kind" => "xyz", "attribution" => "© me",
                            "url" => "https://m.example.org/{z}/{x}/{y}.png")
                write(joinpath(common, "basemaps.local.json"), JSON3.write(Dict("flooda5_basemaps" => 1, "basemaps" => [mine])))
                r = json_(port, "/api/basemaps")
                @test r["basemaps"][end]["id"] == "mine" && r["basemaps"][end]["group"] == "Your basemaps"
                @test !haskey(r, "error")
                write(joinpath(common, "basemaps.local.json"), JSON3.write(Dict("flooda5_basemaps" => 1, "basemaps" => [xyz])))
                r = json_(port, "/api/basemaps")
                @test length(r["basemaps"]) == 4 && occursin("basemaps.local.json", r["error"]) &&
                      occursin("already defined", r["error"])
                # invalid files: nothing of them offered, the error says why (never a key)
                write(bmf, JSON3.write(Dict("flooda5_basemaps" => 1, "basemaps" => [merge(keyed, Dict("kind" => "nope"))])))
                r = json_(port, "/api/basemaps")
                @test !any(b -> b["id"] == "keyed", r["basemaps"]) && occursin("kind", r["error"])
                write(bmf, "{ not json")
                @test occursin("basemaps.json", json_(port, "/api/basemaps")["error"])
                write(bmf, JSON3.write(Dict("flooda5_basemaps" => 1, "basemaps" => [xyz])) * " "^(70 * 1024))
                @test occursin("64 KiB", json_(port, "/api/basemaps")["error"])
            end
        finally
            VS.stop(vis)
            old === nothing ? delete!(ENV, fake_name) : (ENV[fake_name] = old)
        end
        # nothing logged holds the key
        logged = join((string(l.message, " ", l.kwargs) for l in logger.logs), "\n")
        @test any(l -> occursin("basemaps", string(l.message)), logger.logs)   # (the warnings about the bad files)
        @test !occursin(fake, logged)
    end

    @testset "local 3D tilesets (--tiles, kind 3dtiles)" begin
        # the entry checks, as the viewer's (viewer-common/test/basemaps.test.js)
        t = Dict("id" => "lux", "label" => "Luxembourg 3D", "kind" => "3dtiles",
                 "url" => "/tiles/luxembourg-central/tileset.json", "attribution" => "© ACT Luxembourg")
        e, err = VS.validate_basemap(t)
        @test err === nothing && e["heights"] == "ellipsoid" && !haskey(e, "minZoom") && !haskey(e, "projection")
        @test VS.validate_basemap(merge(t, Dict("url" => "https://t.example.org/a/tileset.json", "heights" => "geoid",
                                                "base" => "osm")))[1]["base"] == "osm"
        for d in (Dict("url" => "/tiles/../keys.json"), Dict("url" => "/viz/viewer-common/defaults.json"),
                  Dict("url" => "/tiles/lux/tileset.glb"), Dict("url" => "file:///C:/tiles/tileset.json"),
                  Dict("maxZoom" => 15), Dict("projection" => "EPSG:3857"), Dict("heights" => "msl"),
                  Dict("base" => "lux"), Dict("base" => "Not An Id"), Dict("url" => "/tiles/lux/{z}.json"),
                  Dict("url" => "https://t.example.org/{z}/tileset.json"))
            @test VS.validate_basemap(merge(t, d))[1] === nothing
        end
        @test VS.validate_basemap(merge(t, Dict("available" => true)); served = true)[2] === nothing

        # FLOODA5_VIS_TILES / --tiles: name=FOLDER; unusable entries left out
        dir = mktempdir()
        lux = joinpath(dir, "lux"); mkpath(joinpath(lux, "layers"))
        write(joinpath(lux, "tileset.json"), """{"asset": {"version": "1.1"}, "geometricError": 100}""")
        write(joinpath(lux, "layers", "a.glb"), UInt8[0x67, 0x6c, 0x54, 0x46])
        write(joinpath(lux, "ATTRIBUTION.md"), "# Attribution\n\nBuildings: [ACT Luxembourg](https://act.lu), *CC BY 4.0*\n")
        empty_dir = joinpath(dir, "empty"); mkpath(empty_dir)
        tl = Base.CoreLogging.with_logger(Test.TestLogger()) do
            VS.local_tilesets("lux=$lux; Bad Name=$lux;empty=$empty_dir;noequals;lux=$empty_dir")
        end
        @test tl == Dict("lux" => abspath(lux))
        @test isempty(VS.local_tilesets(""))
        b = VS.tileset_basemap("lux", lux)
        @test b["id"] == "tiles-lux" && b["url"] == "/tiles/lux/tileset.json" && b["kind"] == "3dtiles"
        @test b["attribution"] == "Buildings: ACT Luxembourg, CC BY 4.0"
        @test VS.validate_basemap(b)[2] === nothing
        @test VS.tileset_basemap("x", empty_dir)["attribution"] == "3D tiles: x"
        # a "Licence:" line is not the attribution
        lic = mktempdir(); write(joinpath(lic, "ATTRIBUTION.md"), "# Attribution\n\n## src\n\n- Licence: CC0-1.0\n- LiDAR 2024 © ACT, CC0\n")
        @test VS.tileset_basemap("l", lic)["attribution"] == "- LiDAR 2024 © ACT, CC0"
        # attribution.json (3DGeo-Tiles): products grouped by holder, a text that only starts another dropped
        write(joinpath(lic, "attribution.json"), """{"sources": [
            {"attribution": "LiDAR 2024 © ACT, Luxembourg, CC0"}, {"attribution": "Orthophoto 2025 © ACT, Luxembourg, CC0"},
            {"attribution": "© OpenStreetMap contributors (ODbL)"}, {"attribution": "© OpenStreetMap contributors (ODbL). Esri (CC BY 4.0)."},
            {"attribution": "© OpenStreetMap contributors (ODbL)"}, {"licence": "x"}]}""")
        @test VS.tileset_basemap("l", lic)["attribution"] ==
              "LiDAR 2024, Orthophoto 2025 © ACT, Luxembourg, CC0; © OpenStreetMap contributors (ODbL). Esri (CC BY 4.0)"
        write(joinpath(lic, "attribution.json"), """{"sources": [{"attribution": "$(repeat("a", 400)) © A"}, {"attribution": "B © C"}]}""")
        @test VS._tileset_attribution(joinpath(lic, "attribution.json")) == "B © C"        # the long one does not fit
        write(joinpath(lic, "attribution.json"), "not json")
        @test VS.tileset_basemap("l", lic)["attribution"] == "- LiDAR 2024 © ACT, CC0"

        # served at /tiles/<name>/, inside the folder only; offered in /api/basemaps
        viz = mktempdir(); common = joinpath(viz, "viewer-common"); mkpath(common)
        port = free_port()
        vis = VS.start(; port, viz_dir = viz, tiles = tl)
        try
            r = get_(port, "/tiles/lux/tileset.json")
            @test r.status == 200 && HTTP.header(r, "Content-Type") == "application/json" &&
                  occursin("geometricError", String(r.body))
            r = get_(port, "/tiles/lux/layers/a.glb")
            @test r.status == 200 && HTTP.header(r, "Content-Type") == "model/gltf-binary" && length(r.body) == 4
            @test get_(port, "/tiles/nope/tileset.json").status == 404
            @test get_(port, "/tiles/lux/missing.glb").status == 404
            @test get_(port, "/tiles/lux/%2e%2e/empty").status in (403, 404)
            @test get_(port, "/tiles/lux/.hidden").status == 403
            @test get_(port, "/tiles/lux").status == 404
            bm = json_(port, "/api/basemaps")
            mine = only(filter(x -> x["id"] == "tiles-lux", bm["basemaps"]))
            @test mine["url"] == "/tiles/lux/tileset.json" && mine["group"] == "Local 3D tiles" && mine["available"] == true
            @test VS.validate_basemap(mine; served = true)[2] === nothing
            # an entry of basemaps.local.json with the same url replaces it (its own label and base)
            own = merge(t, Dict("id" => "lux-own", "url" => "/tiles/lux/tileset.json", "base" => "osm"))
            write(joinpath(common, "basemaps.local.json"), JSON3.write(Dict("flooda5_basemaps" => 1, "basemaps" => [own])))
            ids = [x["id"] for x in json_(port, "/api/basemaps")["basemaps"]]
            @test "lux-own" in ids && !("tiles-lux" in ids)
        finally
            VS.stop(vis)
        end
        # without tiles nothing is served there
        port = free_port()
        vis = VS.start(; port, viz_dir = viz, tiles = Dict{String,String}())
        try
            @test get_(port, "/tiles/lux/tileset.json").status == 404
        finally
            VS.stop(vis)
        end
    end

    @testset "viewer choice" begin
        port = free_port()
        vis = VS.start(; port, viewer = "giro3d")
        try
            r = HTTP.get("http://127.0.0.1:$port/"; redirect = false, status_exception = false)
            @test r.status == 302 && HTTP.header(r, "Location") == "/viz/giro3d/index.html"
            @test json_(port, "/api/info")["viewer"] == "giro3d"
            # the Giro3D page pins its packages in an import map, and the
            # engine's version constant matches the pinned Giro3D
            html = String(get_(port, "/viz/giro3d/index.html").body)
            @test occursin("\"importmap\"", html)
            pinned = match(r"@giro3d/giro3d@([0-9.]+)/", html)
            eng = String(get_(port, "/viz/giro3d/js/engine.js").body)
            @test pinned !== nothing && occursin("GIRO3D_VERSION = '$(pinned[1])'", eng)
            @test occursin("three@0.180.0", html)
        finally
            VS.stop(vis)
        end
        @test_throws ErrorException VS.start(; port = free_port(), viewer = "nonesuch")
    end
end
