# test/test_sridharan2021.jl — the stand-alone Sridharan et al. (2021) stepper
# (test/sridharan2021_lib.jl, Paper 1 item N9). Pure Julia; does not load FloodModel.jl.
#
#   S1  eqs. 15–20: for a uniform discharge field q_f = Q·t_f, q̃_L = q̃_R = q_f on
#       every interior face (every test mesh, structured and jittered)
#   S2  lake at rest over an uneven bed stays at rest
#   S3  closed-domain mass: conserved to round-off while no depth goes negative
#   S4  §5.1 frictionless dam break on a wet bed, alternating right triangles:
#       the star state and the error against the analytic local-inertial solution
#   S5  analytic solutions: dam-break star states (wet, dry) and the §5.2 wave's
#       fronts at 9000 s as in the paper's Fig. 5
#   S6  triangles only
#   S7  frozen-coefficient isotropy driver runs (T2 harness)

using Test
include(joinpath(@__DIR__, "sridharan2021_lib.jl"))
using .Sridharan2021

const MESHES = Dict(
    "alternate" => sr_mesh(tri_strip(60.0, 40.0, 4.0; kind = :alternate)),
    "uniform"   => sr_mesh(tri_strip(60.0, 40.0, 4.0; kind = :uniform)),
    "jittered"  => sr_mesh(tri_strip(60.0, 40.0, 4.0; kind = :alternate, jitter = 0.25)),
)

@testset "S1 — neighbouring fluxes reproduce a uniform field (eqs. 15–20)" begin
    for (name, m) in MESHES, Q in ((1.0, 0.0), (0.3, -0.7))
        q = [Q[1] * m.ftx[f] + Q[2] * m.fty[f] for f in eachindex(m.fa)]
        qL, qR = sr_qtilde(m, q)
        int = .!m.ftheta1
        @test count(int) > 0
        @test maximum(abs, qL[int] .- q[int]) < 1e-12
        @test maximum(abs, qR[int] .- q[int]) < 1e-12
    end
    # C1: faces next to a wall are the θ = 1 faces; with C1' (walls = :zero) none are
    m0 = sr_mesh(tri_strip(60.0, 40.0, 4.0); walls = :zero)
    @test !any(m0.ftheta1)
end

@testset "S2 — lake at rest" begin
    for (name, m) in MESHES
        n = length(m.area)
        z = [0.3 * sin(m.cx[i] / 7) + 0.2 * cos(m.cy[i] / 5) for i in 1:n]
        s = sr_state(m, z, 1.0 .- z; friction = :manning, coef = 0.03)
        sr_run!(s, 200.0)
        @test maximum(abs, s.h .+ s.z .- 1.0) < 1e-12
        @test maximum(abs, s.q) < 1e-12
    end
end

@testset "S3 — closed-domain mass" begin
    for (name, m) in MESHES
        n = length(m.area)
        h0 = [1.0 + 0.2 * exp(-((m.cx[i] - 30)^2 + (m.cy[i] - 20)^2) / 50) for i in 1:n]
        s = sr_state(m, zeros(n), h0; friction = :manning, coef = 0.03)
        v0 = sr_volume(s)
        sr_run!(s, 100.0)
        @test s.vol_clamp == 0 && s.vol_redistributed == 0
        @test abs(sr_volume(s) - v0) / v0 < 1e-12
    end
end

@testset "S4 — §5.1 dam break, wet bed (alternating right triangles)" begin
    # the paper's strip (10 m × 1200 m, ~12 000 triangles, dam at 600 m, 10 m | 5 m, t = 50 s)
    m = sr_mesh(tri_strip(1200.0, 10.0, 10 / 7; kind = :alternate))
    n = length(m.area)
    s = sr_state(m, zeros(n), [m.cx[i] < 600 ? 10.0 : 5.0 for i in 1:n]; friction = :none)
    v0 = sr_volume(s)
    sr_run!(s, 50.0)
    @test abs(sr_volume(s) - v0) / v0 < 1e-12
    Qx, _ = sr_cell_discharge(s)
    star = [i for i in 1:n if 300 < m.cx[i] < 900]
    hs, us = dambreak_li(600.0, 50.0; xdam = 600.0, hL = 10.0, hR = 5.0)
    @test abs(sum(s.h[star]) / length(star) - hs) < 0.05
    @test abs(sum(Qx[star]) / sum(s.h[star]) - us) < 0.1
    eh = [s.h[i] - dambreak_li(m.cx[i], 50.0; xdam = 600.0, hL = 10.0, hR = 5.0)[1] for i in 1:n]
    @test sqrt(sum(abs2, eh) / n) < 0.25          # 0.197 m when written (paper's Table 1: 0.10 m)
    @test 0.95 < s.theta_sum / s.theta_n < 1.0    # θ adapts (eqs. 21–22)
end

@testset "S5 — analytic solutions" begin
    # p-system star states: wet 10|5 → h* ≈ 7.71 m, u* ≈ 2.77 m/s; dry 10|0 → h* = 0.6178 hL
    h, u = dambreak_li(600.0, 50.0; xdam = 600.0, hL = 10.0, hR = 5.0)
    @test isapprox(h, 7.706; atol = 0.005) && isapprox(u, 2.772; atol = 0.005)
    h, u = dambreak_li(600.0, 50.0; xdam = 600.0, hL = 10.0, hR = 0.0)
    @test isapprox(h, 6.178; atol = 0.005) && isapprox(u, sqrt(9.81 * h / 2); rtol = 1e-9)
    @test dambreak_li(0.0, 50.0; xdam = 600.0, hL = 10.0, hR = 0.0) == (10.0, 0.0)
    # §5.2 fronts at 9000 s (Fig. 5c, d: ≈ 3750 m and ≈ 5980 m); h(0, 0) = h_B
    front(hB, u0, C) = (x0 = C^2 * hB^2 / (2u0^2); x0 * (1 - 2u0^2 / (9.81hB)) + 9000u0)
    @test isapprox(front(0.1, 0.40, 85.0), 3752; atol = 2)
    @test isapprox(front(0.2, 0.55, 150.0), 5979; atol = 2)
    @test wave_li(0.0, 0.0; hB = 0.1, u0 = 0.40, C = 85.0) ≈ 0.1
    @test isapprox(wave_li(0.0, 9000.0; hB = 0.1, u0 = 0.40, C = 85.0), 0.424; atol = 0.002)   # Fig. 5a
    @test wave_li(3760.0, 9000.0; hB = 0.1, u0 = 0.40, C = 85.0) == 0.0
end

@testset "S6 — triangles only" begin
    @test_throws ErrorException sr_mesh([[(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)]])
end

@testset "S7 — frozen-coefficient isotropy driver" begin
    m = sr_mesh(tri_strip(200.0, 200.0, 10.0; kind = :alternate))
    r = sr_frozen_isotropy(m; angles_deg = 0:45:45, iters = 100)
    @test r.n_interior > 100
    @test all(isfinite, r.mean_defl) && all(>(0), r.cond)
end
