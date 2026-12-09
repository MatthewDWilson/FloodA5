# Face-gradient error statistics and observed order (analysis/face_gradients.jl;
# Paper 1 T1), on arrays with known answers.

@testset "face_gradients" begin
    @testset "gradient_errors" begin
        g_exact = [1.0, -2.0, 0.5, 4.0, NaN]
        g       = [1.1, -2.0, 0.5, 3.6, 1.0]
        theta   = [2.0, 12.0, 25.0, 50.0, 0.0]
        r = FA.gradient_errors(g, g_exact; theta = theta)
        @test r.n == 4                                  # the NaN exact value drops out
        @test r.max_abs ≈ 0.4
        @test r.rms ≈ sqrt((0.01 + 0.16) / 4)
        @test r.mean_abs ≈ 0.5 / 4
        @test r.rel_max ≈ 0.1                           # 0.4 / max |g_exact| = 4
        @test r.median_abs ≈ 0.05 && r.wrms ≈ r.rms
        @test FA.gradient_errors(g, g_exact; weights = [1.0, 1.0, 1.0, 0.0, 1.0]).wrms ≈ sqrt(0.01 / 3)
        @test [b.n for b in r.by_theta] == [1, 0, 1, 1, 0, 1]
        @test r.by_theta[1].max_abs ≈ 0.1 && isnan(r.by_theta[2].rms)
        @test r.by_theta[end].max_abs ≈ 0.4             # last bin closed at 90°
        m = [true, true, true, false, true]
        @test FA.gradient_errors(g, g_exact; mask = m).max_abs ≈ 0.1
        @test FA.gradient_errors(fill(NaN, 3), [1.0, 2.0, 3.0]).n == 0
        @test_throws DimensionMismatch FA.gradient_errors([1.0], [1.0, 2.0])
    end
    @testset "observed_order" begin
        h = [40.0, 20.0, 10.0, 5.0]
        o = FA.observed_order(h, 3.0 .* h .^ 2)
        @test o.order ≈ 2.0
        @test all(p -> p ≈ 2.0, o.pairwise) && length(o.pairwise) == 3
        @test FA.observed_order(reverse(h), 3.0 .* reverse(h)).order ≈ 1.0   # order of input irrelevant
        @test FA.observed_order([10.0, 5.0], [0.0, 1.0]).order |> isnan     # zero errors drop out
    end
end
