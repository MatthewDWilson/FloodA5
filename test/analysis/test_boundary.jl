# test/analysis/test_boundary.jl — FA.boundary_sides / FA.boundary_outflow
# (analysis/boundary.jl), on a hand-built 3 × 2 grid of square cells and on
# the shared fixture run (closed boundaries: no outflow).

@testset "boundary sides and outflow" begin
    # 3 × 2 cells of d degrees at the equator (local metres: d·R·π/180)
    d = 0.001
    polys = Matrix{Float64}[]
    lon = Float64[]; lat = Float64[]
    for j in 0:1, i in 0:2
        x0, y0 = i * d, j * d
        push!(polys, [x0 x0+d x0+d x0 x0; y0 y0 y0+d y0+d y0])   # closed ring, CCW
        push!(lon, x0 + d / 2); push!(lat, y0 + d / 2)
    end
    n = length(polys)
    mesh = FA.MeshGeom(string.(1:n), lon, lat, zeros(n), ones(n), polys, zeros(Int32, n, 4),
                       Dict{String,Vector{Float64}}(), "test")
    s = FA.boundary_sides(mesh; lon0 = 0.0, lat0 = 0.0)
    m = d * FA.R_EARTH * π / 180
    @test length(s.cell) == 10                       # 2·(3 + 2) unit sides
    @test sum(s.len) ≈ 10m rtol = 1e-6
    @test count(==("E"), FA.compass_side.(s.nx, s.ny)) == 2
    @test count(==("N"), FA.compass_side.(s.nx, s.ny)) == 3
    # uniform flow east, depth 0.5 m: out through E, in through W, nothing N/S
    h = fill(0.5, n); u = fill(2.0, n); v = zeros(n)
    q = FA.boundary_outflow(s, h, u, v)
    @test q["E"] ≈ 0.5 * 2.0 * 2m rtol = 1e-6
    @test q["W"] ≈ -q["E"] rtol = 1e-9
    @test abs(q["N"]) < 1e-9 && abs(q["S"]) < 1e-9
    @test abs(q["total"]) < 1e-6 * q["E"]
    # NaN (inactive cell) reads as zero; custom grouping
    h[3] = NaN
    q2 = FA.boundary_outflow(s, h, u, v; group = (xm, ym, nx, ny) -> xm > 1.5m ? "right" : "left")
    @test q2["right"] ≈ 0.5 * 2.0 * m rtol = 1e-6   # only the upper-right cell's E side left
    # the fixture run has closed boundaries
    r = FA.load_run(FIX_H5)
    qf = FA.boundary_outflow(r, FA.nframes(r); lon0 = FIX_SRC[1], lat0 = FIX_SRC[2])
    @test haskey(qf, "total") && isfinite(qf["total"])
end
