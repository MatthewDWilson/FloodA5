# The planar-front solution and metrics (analysis/front.jl; Paper 1 N2), on
# arrays with known answers.

@testset "front" begin
    @testset "planar_front_depth" begin
        n, u, t = 0.03, 1.0, 1000.0
        @test FA.planar_front_depth(1000.0, t; n) == 0.0           # at the front
        @test FA.planar_front_depth(1500.0, t; n) == 0.0           # beyond it
        @test FA.planar_front_depth(0.0, t; n) ≈ (7 / 3 * n^2 * 1000)^(3 / 7)
        @test FA.planar_front_depth(0.0, t; n, C = 0.1) ≈ (7 / 3 * (0.1 + n^2 * 1000))^(3 / 7)
        xf = FA.planar_front_position(t; n, h_front = 0.01)
        @test xf < u * t
        @test FA.planar_front_depth(xf, t; n) ≈ 0.01
        # the depth satisfies the diffusive-wave balance u = h^{2/3} S^{1/2} / n (S = −∂h/∂x′)
        x, dx = 400.0, 1e-3
        h = FA.planar_front_depth(x, t; n)
        S = -(FA.planar_front_depth(x + dx, t; n) - FA.planar_front_depth(x - dx, t; n)) / 2dx
        @test h^(2 / 3) * sqrt(S) / n ≈ u rtol = 1e-6
    end
    @testset "front_metrics" begin
        # a 2 m square lattice, the exact depth on it, a front at 30° through it
        n, t, α = 0.03, 300.0, 30.0
        g = 0:2.0:400
        pts = [(x, y) for y in g for x in g]; x = first.(pts); y = last.(pts)
        nx = length(g); id(i, j) = (j - 1) * nx + i
        ei = Int[]; ej = Int[]
        for j in 1:nx, i in 1:nx
            i < nx && (push!(ei, id(i, j)); push!(ej, id(i + 1, j)))
            j < nx && (push!(ei, id(i, j)); push!(ej, id(i, j + 1)))
        end
        h = [FA.planar_front_depth(x[k] * cosd(α) + y[k] * sind(α), t; n) for k in eachindex(x)]
        area = fill(4.0, length(x)); mask = trues(length(x))
        m = FA.front_metrics(x, y, h, area, mask, ei, ej; alpha_deg = α, t, n)
        @test m.l1 == 0 && m.l2 == 0 && m.linf == 0
        @test m.front_n > 50
        @test abs(m.front_pos_err) < 0.5          # linear between centres on a steep tip
        @test abs(m.angle_err) < 0.05
        @test m.front_spread < 0.5
        # a uniform 0.1 m excess: the depth errors, and a front pushed ahead
        m2 = FA.front_metrics(x, y, h .+ 0.1, area, mask, ei, ej; alpha_deg = α, t, n)
        @test m2.l1 ≈ 0.1 && m2.l2 ≈ 0.1 && m2.linf ≈ 0.1
        @test m2.front_n == 0 && isnan(m2.front_pos) && isnan(m2.angle_err)   # no crossing left
        # the x′ origin (the same front 50 m further on) and the mask
        h3 = [FA.planar_front_depth(x[k] * cosd(α) + y[k] * sind(α) - 50, t; n) for k in eachindex(x)]
        m3 = FA.front_metrics(x, y, h3, area, x .> 100, ei, ej; alpha_deg = α, t, n, xp0 = 50.0)
        @test m3.l1 == 0 && m3.front_n < m.front_n
        @test abs(m3.front_pos_err) < 0.5 && abs(m3.angle_err) < 0.05
        # the sign of the normal does not matter: α + 180° fronts give the same angle error
        h4 = [FA.planar_front_depth(-(x[k] * cosd(α) + y[k] * sind(α)) + 400, t; n) for k in eachindex(x)]
        m4 = FA.front_metrics(x, y, h4, area, mask, ei, ej; alpha_deg = α + 180, t, n, xp0 = -400.0)
        @test abs(m4.angle_err) < 0.05
    end
end
