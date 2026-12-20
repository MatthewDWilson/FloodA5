# Runs: loading, frames, fields (format 2 fixture).
@testset "A-runs — load_run on a format-2 file" begin
    r = FA.load_run(FIX_H5)
    @test r.format == 2 && r.flow_model == "standard"
    @test FA.nframes(r) == FO.n_frames(FIX_H5) && FA.times(r)[end] == 600.0
    n = length(r.mesh)
    @test length(r.mesh.area) == n && length(r.mesh.polygons) == n && size(r.mesh.neighbours, 2) == n
    @test FA.frame_at(r, r.t[4] - 5.0) == 4
    @test_throws ErrorException FA.frame_at(r, 10_000.0; tol = 60)
    @test FA.matched_frames(r, r) == [(k, k) for k in 1:FA.nframes(r)]
    h = FA.depth(r)
    @test isequal(FA.wse(r), r.mesh.elevation .+ h)
    @test FA.storage(r) ≈ FA.stored_volume(r) rtol = 1e-9
    @test FA.storage(r) ≈ 2.0 * 600.0 rtol = 0.01               # closed domain, 2 m³/s × 600 s
    i = FA.source_cell(r.mesh, FIX_SRC...)
    x, y = FA.local_xy(r.mesh, r.mesh.lon[i], r.mesh.lat[i])
    V1 = replace(FA.volume(r, FA.frame_at(r, 60.0)), NaN => 0.0)
    @test hypot(sum(V1 .* x), sum(V1 .* y)) / sum(V1) < 12.5   # early volume centroid in the source cell
    @test x[i] == 0.0 && y[i] == 0.0
end

@testset "A-runs — mass_balance_rel (0.23.0: the initial water counts)" begin
    @test FA.mass_balance_rel(2.0, 100.0, 0.0) == 0.02
    @test FA.mass_balance_rel(-2.0, 100.0, 100.0) == 0.01             # |err| / (applied + initial)
    @test FA.mass_balance_rel(1e-12, 0.0, 5000.0) == 1e-12 / 5000.0      # a start depth, no inputs (dam_break_1d)
    @test FA.mass_balance_rel(0.0, 0.0, 0.0) == 0.0 && FA.mass_balance_rel(1.0, 0.0, 0.0) == Inf
    @test isnan(FA.mass_balance_rel(NaN, 1.0, 0.0)) && isnan(FA.mass_balance_rel(1.0, NaN, 0.0))
    @test FA.mass_balance_rel(1.0, 10.0, NaN) == 0.1                   # no initial recorded: none
    @test FA.mass_balance_rel(Dict("conservation_error_m3" => -3e-12, "vol_applied_m3" => 0.0,
                                   "vol_initial_m3" => 3000.0)) ≈ 1e-15
    @test FA.mass_balance_rel(Dict("conservation_error_m3" => 1.0, "vol_applied_m3" => 4.0)) == 0.25
    @test isnan(FA.mass_balance_rel(Dict{String,Any}()))
    s = FO.run_info(FIX_H5)["summary"]                                 # a run's own summary
    @test FA.mass_balance_rel(s) == abs(s["conservation_error_m3"]) / s["vol_applied_m3"]
end

@testset "A-runs — storage of SGS runs is Σ volume" begin
    r = FA.load_run(FIX_H5)
    s = FA.Run(r.path, r.label, r.format, r.t, r.mesh, r.info, "sgs")   # the same file, read as SGS
    @test FA.storage(s) == FA.stored_volume(s)
    @test FA.compare(s, s).storage_ratio == 1.0 && FA.compare(r, s).storage == FA.stored_volume(s)
end

@testset "A-runs — point_cells, point_value, point_series" begin
    # 5 m squares, centres at 2.5 + 5i m east and north of (0°, 51°)
    mlon = FA.R_EARTH * cosd(51.0) * π / 180; mlat = FA.R_EARTH * π / 180
    xs = [2.5 + 5i for i in 0:9 for _ in 0:9]; ys = [2.5 + 5j for _ in 0:9 for j in 0:9]
    n = length(xs)
    m = FA.MeshGeom(string.(1:n), xs ./ mlon, 51.0 .+ ys ./ mlat, zeros(n), fill(25.0, n),
                    Matrix{Float64}[], zeros(Int32, 0, n), Dict{String,Vector{Float64}}(), "")
    at(x, y) = FA.point_cells(m, x / mlon, 51.0 + y / mlat)
    @test sort(collect(zip(xs[at(20, 20)], ys[at(20, 20)]))) ==
          [(17.5, 17.5), (17.5, 22.5), (22.5, 17.5), (22.5, 22.5)]      # a corner: its four cells
    @test at(22.5, 22.5) == findall((xs .== 22.5) .& (ys .== 22.5))    # a centre: that cell alone
    @test length(at(20, 22.5)) == 2                                     # a side: its two cells
    @test at(500, 500) == [n]                                           # far off: the nearest
    @test length(FA.point_cells(m, 20 / mlon, 51.0 + 20 / mlat; radius = 8.0)) == 12
    @test FA.point_value([1.0, NaN, 3.0], [1, 2, 3]) == 2.0
    @test isnan(FA.point_value([NaN], [1]))
    r = FA.load_run(FIX_H5)
    c = FA.point_cells(r.mesh, FIX_SRC...)
    @test FA.point_series(r, "water_depth", c) ≈
          [FA.point_value(FA.depth(r, k), c) for k in 1:FA.nframes(r)]
    @test FA.point_series(r, "speed", c)[end] == FA.point_value(FA.speed(r), c)
end
