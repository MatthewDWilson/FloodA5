# test/test_vis_local.jl — the globe viewer's local files (0.8.10): an output
# file read in the browser must give what the server gives.
#
#   julia --project=ci test/test_vis_local.jl
#
# - The committed fixture (visualisation/viewer-common/test/fixtures/
#   local_run.json, from test/vis_local_fixture.jl) is still what the server
#   answers: regenerated and compared (the run's creation time and file paths
#   aside). If the server's answers changed on purpose, rerun
#   `julia --project=ci test/vis_local_fixture.jl --write` and update the
#   JavaScript port (viewer-common/js/local/).
# - The JavaScript port answers a freshly generated fixture as the server
#   (node, when installed: viewer-common/test/local.test.js).
# - The viewer without a server: about.json is io/variables.toml, defaults.json
#   is what the server's /api/config starts from (h5wasm_url, FLOODA5_H5WASM_URL).
# - web_replay.jl without a file: a server with no run (config no_data).
# - The mesh payload of output files (the fixture runs, a synthetic square
#   grid of test/vis_large_fixture.jl) is byte for byte the one of the encoder
#   before 0.10.2 (test/vis_encode_ref.jl).

ENV["FLOODA5_NO_VIS"] = "1"
using Test, HTTP, JSON3, Logging, Base64
import TOML
include(joinpath(@__DIR__, "vis_local_fixture.jl"))
include(joinpath(@__DIR__, "vis_large_fixture.jl"))
include(joinpath(@__DIR__, "vis_encode_ref.jl"))
const VS = VisualisationServer
const VC = joinpath(@__DIR__, "..", "visualisation", "viewer-common")

# plain, order-independent data: dicts as sorted pairs, numbers as Float64
_canon(x::AbstractDict) = [String(k) => _canon(v) for (k, v) in sort!(collect(pairs(x)); by = p -> String(p[1]))]
_canon(x::AbstractVector) = Any[_canon(v) for v in x]
_canon(x::Real) = x isa Bool ? x : Float64(x)
_canon(x::AbstractString) = String(x)
_canon(x) = x

# what changes from one generation to the next: the times written, where the files were, the
# Overpass server (FLOODA5_OVERPASS_URL) of OpenStreetMap buildings
const _VOLATILE = ("created_utc", "finished_utc", "file", "source", "osm_buildings")
_strip(x::AbstractDict) = Dict{String,Any}(String(k) => _strip(v) for (k, v) in x if !(String(k) in _VOLATILE))
_strip(x::AbstractVector) = Any[_strip(v) for v in x]
_strip(x) = x

free_port_() = (s = HTTP.Sockets.listen(HTTP.Sockets.IPv4("127.0.0.1"), 0);
                p = Int(HTTP.Sockets.getsockname(s)[2]); close(s); p)

@testset "viewer: local files" begin
    dir = mktempdir()
    fresh = make_local_fixture(dir)

    @testset "committed fixture is current" begin
        @test isfile(LOCAL_FIXTURE)
        old = JSON3.read(read(LOCAL_FIXTURE, String))
        new = JSON3.read(JSON3.write(fresh))
        @test _canon(_strip(old["picks"])) == _canon(_strip(new["picks"]))
        @test length(old["runs"]) == length(new["runs"])
        for (a, b) in zip(old["runs"], new["runs"])
            @test a["name"] == b["name"]
            same = _canon(_strip(a["h5"])) == _canon(_strip(b["h5"]))
            same || @warn "fixture contents changed: $(a["name"]) — regenerate with test/vis_local_fixture.jl --write"
            @test same
            @test length(a["requests"]) == length(b["requests"])
            for (qa, qb) in zip(a["requests"], b["requests"])
                ok = _canon(_strip(qa)) == _canon(_strip(qb))
                ok || @warn "fixture answer changed: $(qa["path"]) — regenerate with test/vis_local_fixture.jl --write"
                @test ok
            end
        end
    end

    # cells without a bed elevation (cell 5 of the SGS fixture): outside the domain, shown dry
    # (web_replay.jl no_bed_mask!): until 0.20.0 the model rained on them and they kept it
    @testset "cells without a bed read dry" begin
        run = fresh["runs"][1]
        q(path) = run["requests"][findfirst(r -> r["path"] == path, run["requests"])]
        @test q("/api/info")["json"]["no_bed_cells"] == 1
        f32(r) = reinterpret(Float32, base64decode(r["base64"]))
        others = false              # (the file's velocity at cell 5 is ≥ 1.9 in every frame)
        for k in 1:7, v in ("water_depth", "velocity")
            x = f32(q("/api/frames/$k/$v"))
            @test x[5] == 0f0
            others |= any(>(0), x[[1, 2, 3, 4]])
        end
        @test others
        @test all(==(0), q("/api/series/4?var=velocity&$_HZ")["json"]["values"])     # (0-based)
        x = Float32[1, 2, 3, 4]
        @test no_bed_mask!(copy(x), "water_depth", [2, 4]) == Float32[1, 0, 3, 0]
        @test no_bed_mask!(copy(x), "saturation", [2, 4]) == x
        @test no_bed_mask!(copy(x), "velocity", Int[]) == x
    end

    @testset "the JavaScript port answers as the server (node)" begin
        node = Sys.which("node")
        if node === nothing
            @info "node not found: JavaScript check skipped"
        else
            fx = joinpath(dir, "local_run.json")
            write(fx, JSON3.write(fresh))
            cmd = Cmd(`$node --test test/local.test.js`; dir = VC)
            ok = success(pipeline(addenv(cmd, "FLOODA5_LOCAL_FIXTURE" => fx); stdout = devnull, stderr = devnull))
            ok || run(ignorestatus(addenv(cmd, "FLOODA5_LOCAL_FIXTURE" => fx)))    # show the failures
            @test ok
        end
    end

    @testset "the inputs record (/api/inputs): stored and derived, as the server answers them" begin
        ans(run) = only(q for q in run["requests"] if q["path"] == "/api/inputs")["json"]
        sgs, dep = fresh["runs"][1], fresh["runs"][2]
        a = ans(sgs)
        @test a["available"] == true && a["derived"] == false
        @test a["sources"]["kind"] == ["inflow", "injection", "inflow"] && a["sources"]["series_offsets"] == [0, 3, 4, 6]
        @test a["sources"]["width_m"][1] === nothing && a["sources"]["width_m"][3] == 12.5      # NaN → null
        @test a["rainfall"]["attrs"]["interp"] == "step" && a["rainfall"]["attrs"]["missing"] === nothing
        @test a["boundaries"]["source"] == [-1, -1, -1, 2]
        ap = a["applied"]
        @test length(ap["t"]) == 7 && length(ap["sources_m3"]) == 7 && all(length(r) == 3 for r in ap["sources_m3"])
        @test ap["sources_m3"][2] == [30.0, 15.0, 6.0]                          # one array per frame
        @test ap["exact_input_m3"][4] === nothing
        @test _canon(a) == _canon(FloodA5Output.inputs_json(joinpath(dir, "sgs_fixture.h5")))
        d = ans(dep)
        @test d["derived"] == true && d["attrs"]["layout_version"] == 0 && !haskey(d, :boundaries) && !haskey(d, :applied)
        @test d["sources"]["kind"] == ["injection", "rain_point", "inflow", "inflow", "inflow"]
        @test d["sources"]["label"][3:5] == ["hydro", "north", "y"] && d["sources"]["cell"][5] == -1
        @test d["rainfall"]["attrs"]["kind"] == "constant" && d["rainfall"]["volume_rate_m3_s"][1] ≈ 2.0e-6 * 24000
        # the JavaScript side draws and plots from these answers (viewer-common/test/inputs.test.js)
        node = Sys.which("node")
        if node !== nothing
            fx = joinpath(dir, "local_run.json")
            isfile(fx) || write(fx, JSON3.write(fresh))
            cmd = Cmd(`$node --test test/inputs.test.js`; dir = VC)
            @test success(pipeline(addenv(cmd, "FLOODA5_LOCAL_FIXTURE" => fx); stdout = devnull, stderr = devnull))
        end
    end

    @testset "mesh payload of output files: the encoder before 0.10.2's bytes" begin
        large = write_vis_large(joinpath(dir, "vis_large_20000.h5"), 20_000; frames = 2)
        for p in (joinpath(dir, "sgs_fixture.h5"), joinpath(dir, "depth_fixture.h5"), large)
            run = FloodA5Analysis.load_run(p)
            m = run.mesh
            base = VS.depth_datum(run.flow_model, m.elevation, m.static)
            want, _, _ = ref_encode_mesh(m.polygons, m.elevation, base)
            got = VS.encode_mesh(m.polygons, m.ids, m.elevation, base; lon = m.lon, lat = m.lat)
            @test got.bytes == want
            @test got.n_cells == length(m.ids) && got.lon == m.lon
        end
        @test filesize(large) > 0 && FloodA5Output.run_info(large)["flooda5_version"] == "vis-large-fixture"
    end

    @testset "no server: about.json and defaults.json" begin
        toml = TOML.parsefile(joinpath(@__DIR__, "..", "io", "variables.toml"))
        about = JSON3.read(read(joinpath(VC, "about.json"), String))
        same = _canon(about) == _canon(toml)
        same || @warn "about.json is out of date: julia --project=. visualisation/viewer-common/tools/make_about.jl"
        @test same
        d = JSON3.read(read(joinpath(VC, "defaults.json"), String))
        @test VS.DEFAULT_CESIUM_URL == d["cesium_url"]
        @test VS.DEFAULT_CHARTJS_URL == d["chartjs_url"]
        @test VS.DEFAULT_H5WASM_URL == d["h5wasm_url"]
        @test occursin("h5wasm@", d["h5wasm_url"]) && endswith(d["h5wasm_url"], ".js")
        @test occursin("tz-lookup@", d["tzlookup_url"])             # local time at the run (B2)
    end

    @testset "web_replay without a file; h5wasm_url" begin
        port = free_port_()
        withenv("FLOODA5_H5WASM_URL" => nothing) do
            vis = with_logger(NullLogger()) do
                web_replay_empty(; port, viewer = "giro3d")
            end
            try
                g(p) = HTTP.get("http://127.0.0.1:$port$p"; status_exception = false, retry = false)
                cfg = JSON3.read(String(g("/api/config").body))
                @test cfg["no_data"] == true
                @test cfg["h5wasm_url"] == VS.DEFAULT_H5WASM_URL
                @test g("/api/mesh").status == 204
                info = JSON3.read(String(g("/api/info").body))
                @test info["mesh_ready"] == false && info["frames"] == 0
                for f in ("defaults.json", "about.json", "js/local/worker.js", "js/local/localrun.js",
                          "img/GoogleMaps_Logo_WithDarkOutline.svg")       # (0.8.16: Giro3D's Google credit)
                    r = g("/viz/viewer-common/$f")
                    @test r.status == 200
                end
                @test startswith(HTTP.header(g("/viz/viewer-common/js/local/worker.js"), "Content-Type"), "text/javascript")
                @test HTTP.header(g("/viz/viewer-common/img/GoogleMaps_Logo_WithDarkOutline.svg"), "Content-Type") == "image/svg+xml"
                withenv("FLOODA5_H5WASM_URL" => "/viz/viewer-common/vendor/hdf5_hl.js") do
                    @test JSON3.read(String(g("/api/config").body))["h5wasm_url"] == "/viz/viewer-common/vendor/hdf5_hl.js"
                end
                @test HTTP.get("http://127.0.0.1:$port/"; redirect = false, status_exception = false, retry = false).status == 302
            finally
                VS.stop(vis)
            end
        end
    end
end
