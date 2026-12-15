# test/analysis/test_restart.jl — restart_frames (analysis/restart.jl); the
# stitch of real outputs is tested end to end in test/test_restart.jl.

@testset "restart_frames" begin
    tp = [60.0, 120.0, 180.0, 240.0, 300.0]
    fr = FA.restart_frames(tp, [242.0, 302.0], 241.5)
    @test fr.parent == 1:4 && fr.child == 1:2
    @test FA.restart_frames(tp, [241.0], 240.0; frame_count0 = 4).parent == 1:4
    @test FA.restart_frames(Float64[], [10.0], 5.0).parent == 1:0          # no parent frames yet
    @test_throws ArgumentError FA.restart_frames(tp, [240.0, 300.0], 240.0)   # a child frame at t0
    @test_throws ArgumentError FA.restart_frames(tp, [250.0], 241.0; frame_count0 = 3)
    @test_throws ArgumentError FA.restart_frames([2.0, 1.0], [3.0], 2.5)
    @test_throws ArgumentError FA.stitch_restart(FIX_H5, FIX_H5, "volume")    # not a restarted output
end

@testset "stitch_restart_applied" begin
    # two synthetic outputs: a parent with frames at 60, 120, 180 s and a child
    # restarted at t0 = 150 s (frame_count0 = 2) with frames at 180 and 240 s
    sq = [[[0.0, 0.0], [0.001, 0.0], [0.001, 0.001], [0.0, 0.001]]]
    cells = (ids = ["a"], center_lons = [0.0005], center_lats = [0.0005], elevations = [0.0],
             static_vars = Dict{String,Any}(), id_scheme = "cartesian", polygons = sq)
    function mk(path, ts, n_src; restart = false)
        FO.create_output(path; cells, run = Dict{String,Any}("argv" => String[]))
        FO.write_inputs!(path, Dict{String,Any}("applied" => Dict{String,Any}(
            "n_sources" => n_src, "attrs" => Dict{String,Any}("domain_before_m3" => 0.0))))
        for (k, t) in enumerate(ts)
            row = (t = t, t_start = t - 60, rain_m3 = 1.0k, sources_m3 = fill(0.5k, n_src), other_m3 = 0.0,
                   boundary_out_m3 = 0.0, clamp_m3 = 0.0, domain_m3 = 10.0k, exact_input_m3 = 1.0k)
            FO.append_frame!(path, t, ["water_depth" => [0.1k]]; inputs_row = row)
        end
        restart && FO.write_restart!(path, Dict{String,Any}("t0" => 150.0, "frame_count0" => 2, "mode" => "continuation"))
        return path
    end
    pp = mk(joinpath(FIX_DIR, "stitch_p.h5"), [60.0, 120.0, 180.0], 2)
    pc = mk(joinpath(FIX_DIR, "stitch_c.h5"), [180.0, 240.0], 2; restart = true)
    st = FA.stitch_restart_applied(pp, pc)
    @test st["t"] == [60.0, 120.0, 180.0, 240.0] && st["rain_m3"] == [1.0, 2.0, 1.0, 2.0]
    @test st["sources_total_m3"] == [1.0, 2.0, 1.0, 2.0] && size(st["sources_m3"]) == (2, 4)
    pb = mk(joinpath(FIX_DIR, "stitch_b.h5"), [180.0, 240.0], 3; restart = true)   # other sources (a branch)
    sb = FA.stitch_restart_applied(pp, pb)
    @test !haskey(sb, "sources_m3") && sb["sources_total_m3"] == [1.0, 2.0, 1.5, 3.0]
    @test_throws ArgumentError FA.stitch_restart_applied(pp, pp)        # not a restarted output
end
