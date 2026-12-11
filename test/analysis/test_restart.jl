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
