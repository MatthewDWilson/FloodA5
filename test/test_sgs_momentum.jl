# test/test_sgs_momentum.jl
# -------------------------
# SGS momentum terms, `--sgs-momentum loss|advection` (Track M;
# surfacewater/sgs_momentum.jl, docs/HYDRAULICS.md §9.8).
#
#   M1  Perot cell velocities are exact for uniform flow on hexagonal,
#       Voronoi, triangle and rotated-square meshes (interior cells)
#   M2  in uniform flow the advection terms vanish (the momentum and energy
#       forms both balance) and the loss coefficient is 0, on the same meshes
#   M3  the implicit update is bounded: without pressure and friction the
#       face velocity stays between 0 and max(|u|, w) with its sign, the
#       momentum form a convex combination of u and the inflow velocity,
#       however small the momentum volume
#   M4  a lake at rest on rough ground stays at rest (as `none` does), with
#       both formulations; a point source conserves mass; the time step
#       carries the flow speed under advection
#   M5  `none` is the kernel of 0.14 (no work arrays, MOM = :none); the
#       options are checked (SGS only, CPU only, known values)
#   M6  a CLI run records `--sgs-momentum` and `--rerun` reproduces it bit
#       for bit
#
#   FLOODA5_NO_VIS=1 julia --project=. test/test_sgs_momentum.jl

ENV["FLOODA5_NO_VIS"] = "1"
include(joinpath(@__DIR__, "..", "FloodModel.jl"))

using Test, Logging, Random

const DIR = mktempdir()
_quiet(f) = with_logger(f, SimpleLogger(stderr, Logging.Warn))

A5Grid._find_python()
_family_mesh(fam, extra = String[]) = begin
    p = joinpath(DIR, "$fam.parquet")
    run(pipeline(Cmd([A5Grid.PYTHON_CMD[], joinpath(@__DIR__, "..", "mesh", "mesh_families.py"),
                      fam, "--dx", "30", "--bbox", "0.0,0.0,0.003,0.003", extra..., "--out", p]); stdout = devnull))
    p
end
const FAMILIES = ["hex" => String[], "voronoi" => ["--lloyd", "2"], "tri-equi" => String[],
                  "rotcart" => ["--angle", "30"]]
const MESHFILES = Dict(f => _family_mesh(f, x) for (f, x) in FAMILIES)

# Rough DEM (EPSG:4326, 2 m pixels): slope, a ridge with a notch, waves
const DEM = joinpath(DIR, "dem.tif")
let px = rad2deg(2.0 / A5Grid._EARTH_R), nx = 200, ny = 200
    z = Float32[0.002 * (2.0 * i) + (abs(2.0 * i - 180.0) < 6.0 && abs(2.0 * j - 200.0) > 20.0 ? 1.0 : 0.0) +
                0.05 * sin(0.13 * i) * cos(0.07 * j) for i in 0:(nx-1), j in 0:(ny-1)]
    ArchGDAL.create(DEM; driver = ArchGDAL.getdriver("GTiff"), width = nx, height = ny,
                    nbands = 1, dtype = Float32) do ds
        ArchGDAL.setgeotransform!(ds, [-0.0001, px, 0.0, 0.0031, 0.0, -px])
        ArchGDAL.setproj!(ds, ArchGDAL.toWKT(ArchGDAL.importEPSG(4326)))
        ArchGDAL.write!(ds, z, 1)
    end
end

# ── uniform flow set by hand on a mesh's geometry ───────────────────────────

const U0 = (0.7, -0.4); const H0 = 1.3

"A state on `file` with uniform flow U0 at depth H0 set by hand, and the momentum arrays."
function _uniform(file, mode)
    mesh = _quiet(() -> load_mesh_geoparquet(file))
    st = _quiet(() -> initialise_flow_model(mesh, StandardFlow()))
    faces = _swe_face_geometry(mesh.cells, st.edges)
    sm = _sgs_mom_work(faces, st, mode)
    ws = _workspace!(st)
    E = st.edges
    for e in 1:E.n_edges
        un = U0[1] * sm.nx[e] + U0[2] * sm.ny[e]
        E.flux_Q[e] = -un * E.width[e] * H0            # stored: > 0 from j to i
        sm.Astar[e] = E.width[e] * H0
        sm.ustar[e] = un
    end
    st.volume .= st.cell_area .* H0
    a = merge(_sgs_mom_arrays(st, ws, sm),
              (tables = [(cell_area = c,) for c in st.cell_area], wfrac = ones(length(st.cell_ids))))
    return st, sm, a
end

"Cells with no boundary side, and those whose neighbours have none either."
function _interior(st, sm)
    n = length(st.cell_ids)
    bnd = [sm.gptr[i + 1] > sm.gptr[i] for i in 1:n]
    in1 = .!bnd
    cptr, cedge = _cell_csr!(st, st.ws)
    in2 = [in1[i] && all(k -> (e = cedge[k]; in1[st.edges.cell_i[e]] && in1[st.edges.cell_j[e]]),
                         cptr[i]:cptr[i + 1] - 1) for i in 1:n]
    return in1, in2
end

@testset "M1 — Perot velocities exact for uniform flow ($fam)" for (fam, _) in FAMILIES
    st, sm, a = _uniform(MESHFILES[fam], :advection)
    n = length(st.cell_ids)
    foreach(i -> _sgs_mom_perot_k!(i, a), 1:n)
    in1, _ = _interior(st, sm)
    @test count(in1) > 20
    err = maximum(i -> hypot(sm.ubx[i] - U0[1], sm.uby[i] - U0[2]), findall(in1))
    @test err < 2e-3 * hypot(U0...)                 # planar polygons on a sphere: ~1e-4
end

@testset "M1b — Perot in a partly wet cell (a strip beside a wall)" begin
    # One square cell (side L) wet only in a strip of width b along its north
    # side; Q enters at the west, q leaves through the north side, Q − q at the
    # east. The true volume mean: ū = ((Q − q/2)/(b h), q/(2 L h)).
    L = 25.0; b = 5.0; h = 2.0; Q = 3.0; q = 0.8
    # sides E, N, W, S; normals out of cell 1 (= i on every edge)
    nrm = [(1.0, 0.0), (0.0, 1.0), (-1.0, 0.0), (0.0, -1.0)]
    Qout = [Q - q, q, -Q, 0.0]
    a = (cptr = [1, 5, 5, 5, 5, 5], cedge = [1, 2, 3, 4], ci = fill(1, 4), cj = [2, 3, 4, 5],
         flux_Q = -Qout,                                  # stored: > 0 from j to i
         rxi = [L / 2 * n[1] for n in nrm], ryi = [L / 2 * n[2] for n in nrm],
         rxj = zeros(4), ryj = zeros(4), mnx = first.(nrm), mny = last.(nrm),
         ustar = [Qout[1] / (b * h), q / (L * h), Qout[3] / (b * h), 0.0],
         gptr = ones(Int, 6), gface = Int[], ghosts = [],
         volume = [L * b * h, 0.0, 0.0, 0.0, 0.0], wfrac = [b / L, 1, 1, 1, 1],
         tables = [(cell_area = L * L,) for _ in 1:5],
         wcx = [0.0, 0, 0, 0, 0], wcy = [(L - b) / 2, 0, 0, 0, 0], ubx = zeros(5), uby = zeros(5))
    _sgs_mom_perot_k!(1, a)
    @test a.ubx[1] ≈ (Q - q / 2) / (b * h)
    @test a.uby[1] ≈ q / (2 * L * h)
    # without the wet centroid (the cell's own centre) the cross velocity is L/b times too big
    a2 = merge(a, (wcy = zeros(5), ubx = zeros(5), uby = zeros(5)))
    _sgs_mom_perot_k!(1, a2)
    @test a2.uby[1] > 2 * q / (2 * L * h)
end

@testset "M2 — no advection and no loss in uniform flow ($fam)" for (fam, _) in FAMILIES
    st, sm, a = _uniform(MESHFILES[fam], :advection)
    n = length(st.cell_ids); E = st.edges
    foreach(i -> _sgs_mom_perot_k!(i, a), 1:n)
    # the cell vectors exact: isolate the terms from M1's spherical residue
    sm.ubx .= U0[1]; sm.uby .= U0[2]
    foreach(i -> _sgs_mom_inflow_k!(i, a, Val(:advection)), 1:n)
    in1, _ = _interior(st, sm)
    nchk = 0; worst = 0.0
    for e in 1:E.n_edges
        (in1[E.cell_i[e]] && in1[E.cell_j[e]]) || continue
        Qn = E.flux_Q[e]; abs(Qn) > 1e-9 || continue
        A = sm.Astar[e]
        num, den = _sgs_mom_terms(e, E.cell_i[e], E.cell_j[e], Qn, A, E.L[e], H0, 1.0, Val(:advection), a)
        # the update leaves Q as it is: (Q + num)/(1 + den) = Q
        worst = max(worst, abs(num - den * Qn) / (den * abs(Qn)))
        nchk += 1
    end
    @test nchk > 20
    @test worst < 1e-10
    # loss: ρ = 1 on every closed polygon
    foreach(i -> _sgs_mom_inflow_k!(i, a, Val(:loss)), 1:n)
    @test maximum(i -> sm.xi[i], findall(in1)) < 1e-20
end

@testset "M3 — bounded implicit update" begin
    rng = MersenneTwister(7)
    nviol = 0
    for trial in 1:2000
        A = 10.0 * rand(rng) + 0.1; L = 5.0 + 30.0 * rand(rng)
        s = rand(rng, (-1.0, 1.0)); un = 3.0 * rand(rng)              # |u^n|
        w = 3.0 * rand(rng); Phi = 50.0 * rand(rng)
        V = 10.0^(-12 + 15 * rand(rng)); dt = 10.0 * rand(rng)
        Qn = s * un * A
        # cell 2 upstream for Q > 0 (j → i), cell 1 for Q < 0; the face normal is +x
        c = Qn > 0 ? 2 : 1
        M = (ustar = [-Qn / A], Phi = [Phi, Phi], Mx = [-s * w * Phi, -s * w * Phi], My = [0.0, 0.0],
             mnx = [1.0], mny = [0.0], alpha_i = [0.5], volume = [V, V], xi = [0.0, 0.0])
        num, den = _sgs_mom_terms(1, 1, 2, Qn, A, L, 1.0, dt, Val(:advection), M)
        u1 = (Qn + num) / (1.0 + den) / A
        ok = sign(u1) * s >= 0 && abs(u1) <= max(un, w) * (1 + 1e-12)
        un <= w && (ok &= abs(u1) >= un * (1 - 1e-12))   # the momentum form: between u and w
        ok || (nviol += 1)
    end
    @test nviol == 0
    # V → 0, momentum form: the face takes the inflow velocity
    M = (ustar = [0.5], Phi = [2.0, 2.0], Mx = [2.0 * 1.5, 0.0], My = [0.0, 0.0], mnx = [1.0], mny = [0.0],
         alpha_i = [0.5], volume = [1e-14, 1e-14], xi = [0.0, 0.0])
    num, den = _sgs_mom_terms(1, 1, 2, -0.5, 1.0, 10.0, 1.0, 1.0, Val(:advection), M)
    @test (-0.5 + num) / (1 + den) ≈ -1.5 rtol = 1e-9
    # the terms ramp in over the first 5 cm of face depth, and vanish without flow
    @test _sgs_mom_terms(1, 1, 2, -0.5, 1.0, 10.0, 0.0005, 1.0, Val(:advection), M) == (0.0, 0.0)
    @test _sgs_mom_terms(1, 1, 2, 0.0, 1.0, 10.0, 1.0, 1.0, Val(:advection), M) == (0.0, 0.0)
    n1, d1 = _sgs_mom_terms(1, 1, 2, -0.5, 1.0, 10.0, 0.025, 1.0, Val(:advection), M)
    @test n1 ≈ num / 2 && d1 ≈ den / 2
    # loss: a pure brake
    Ml = merge(M, (xi = [0.3, 0.3],))
    nl, dl = _sgs_mom_terms(1, 1, 2, -0.5, 1.0, 10.0, 1.0, 1.0, Val(:loss), Ml)
    @test nl == 0.0 && dl ≈ 0.3 * 0.5 / 20.0
    # the velocity form (u ∂A/∂t): the stored Q is A_old·u, the update starts from A·u
    @test _sgs_mom_rescale(6.0, 9.0, 3.0, 2.0, 1.0) ≈ 18.0            # u = 2 m/s kept
    @test _sgs_mom_rescale(6.0, 3.0, 3.0, 2.0, 1.0) == 6.0             # steady: unchanged
    @test _sgs_mom_rescale(0.0, 9.0, 3.0, 2.0, 1.0) == 0.0             # at rest
    @test _sgs_mom_rescale(6.0, 9.0, 3.0, 2.0, 0.025) ≈ 12.0           # ramped in over 5 cm
    # a face that was dry: u = Q·A_old/(w h_ε)² stays bounded
    @test _sgs_mom_rescale(6.0, 9.0, 0.0, 2.0, 1.0) == 0.0
    @test isfinite(_sgs_mom_rescale(6.0, 9.0, 1e-9, 2.0, 1.0))
end

# ── SGS runs on the rough DEM ──────────────────────────────────────────────

const SGSMESH = _quiet() do
    m = load_mesh_geoparquet(MESHFILES["hex"])
    sample_dem!(m, DEM)
    build_sgs_tables!(m, DEM; n_bins = 40, n_samples = 256)
    m
end

function _sgs_state(mode)
    st = _quiet(() -> initialise_flow_model(SGSMESH, SGSFlow(); limiter = :positivity,
                                            friction_model = :vector, cfl_mode = :local,
                                            q_centre_theta = 1.0, sgs_momentum = mode))
    for k in eachindex(st.ghost_cell_bc); st.ghost_cell_bc[k] = Closed; end
    return st
end

"Volume of a table at level η (linear between the bins; the full area above)."
function _vol_at(t, η)
    η <= t.elev_bins[1] && return 0.0
    η >= t.elev_bins[end] && return t.vol_curve[end] + t.cell_area * (η - t.elev_bins[end])
    k = searchsortedlast(t.elev_bins, η)
    f = (η - t.elev_bins[k]) / (t.elev_bins[k + 1] - t.elev_bins[k])
    return t.vol_curve[k] + f * (t.vol_curve[k + 1] - t.vol_curve[k])
end

@testset "M4 — rest, mass, time step" begin
    for level in (3.0, 0.45)                                   # submerged; a pond on rough ground
        res = Dict{Symbol,Tuple{Float64,Float64}}()
        for mode in (:none, :loss, :advection)
            st = _sgs_state(mode)
            for i in eachindex(st.volume); st.volume[i] = _vol_at(st.sgs_tables[i], level); end
            v0 = copy(st.volume)
            _quiet() do; for _ in 1:300; step_sgs!(st, 0.5); end; end
            res[mode] = (maximum(abs, st.edges.flux_Q), maximum(abs, st.volume .- v0))
        end
        for mode in (:loss, :advection)
            @test res[mode][1] <= 10 * res[:none][1] + 1e-12   # as still as local-inertial
            @test res[mode][2] <= 10 * res[:none][2] + 1e-9
        end
        @test res[:none][1] < 1e-6
    end
    for mode in (:loss, :advection)
        st = _sgs_state(mode); n = length(st.cell_ids)
        src = div(n, 2); added = 0.0
        dts = Float64[]
        _quiet() do
            for k in 1:400
                st.volume[src] += 4.0; added += 4.0
                step_sgs!(st, 0.5)
                push!(dts, _cfl_dt(st, SGSFlow(); courant = 0.5))
            end
        end
        @test isapprox(sum(st.volume), added; rtol = 1e-10)
        @test minimum(st.volume) >= 0.0 && all(isfinite, st.edges.flux_Q)
        @test count(>(0.0), st.volume) >= 6
        if mode === :advection                                 # the speed is in the time step
            sm = st.sgs_mom; st.sgs_mom = nothing
            dt0 = _cfl_dt(st, SGSFlow(); courant = 0.5); st.sgs_mom = sm
            @test dts[end] <= dt0 && dts[end] > 0
        end
    end
end

@testset "M5 — none untouched; option checks" begin
    st = _sgs_state(:none)
    @test st.sgs_mom === nothing
    @test SGSOpts(st) isa SGSOpts{false, false, true, true, true, true, true, :none}
    @test SGSOpts(_sgs_state(:advection)) isa SGSOpts{false, false, true, true, true, true, true, :advection}
    @test _sgs_state(:loss).sgs_mom.mode === :loss
    @test_throws ArgumentError _quiet(() -> initialise_flow_model(SGSMESH, SGSFlow(); sgs_momentum = :bogus))
    @test_throws ArgumentError _quiet(() -> initialise_flow_model(SGSMESH, StandardFlow(); sgs_momentum = :advection))
    @test_throws ArgumentError _check_sgs_momentum_run(:advection, :standard, :cpu, 1.0)
    @test_throws ArgumentError _check_sgs_momentum_run(:advection, :sgs, :gpu, 1.0)
    @test_throws ArgumentError _check_sgs_momentum_run(:loss, :sgs, :ka_cpu, 1.0)
    @test _check_sgs_momentum_run(:none, :sgs, :gpu, 1.0) === nothing
    @test _check_sgs_momentum_run(:advection, :sgs, :cpu, 1.0) === nothing
    # 44 positional fields still construct (0.14 call sites); field 45 is nothing
    args = [getfield(st, f) for f in fieldnames(FlowState)][1:44]
    @test FlowState(args...).sgs_mom === nothing
end

@testset "M7 — the face geometry follows either form of the flow-path option" begin
    # Bool (this version) and Symbol (:cell / :face / :off): :cell = true, :off = false;
    # :face takes the wetted fractions and centroids at the face's level, which for
    # submerged cells are their own.
    st = _sgs_state(:advection)
    for i in eachindex(st.volume); st.volume[i] = _vol_at(st.sgs_tables[i], 3.0); end
    _quiet(() -> step_sgs!(st, 0.1))
    M = _sgs_arrays(st, st.ws)
    E = st.edges; n_ok = 0
    for e in 1:E.n_edges
        ci, cj = E.cell_i[e], E.cell_j[e]
        (ci == cj || ci > length(st.sgs_tables) || cj > length(st.sgs_tables) ||
         isnan(E.sill[e]) || isnan(E.width[e]) || isnan(E.L[e])) && continue
        ti = st.sgs_tables[ci]; tj = st.sgs_tables[cj]
        g(pg) = _sgs_mom_geom(e, ti, tj, ci, cj, 3.0, Val(pg), Val(false), Val(true), M)
        @test g(:cell) === g(true)
        @test g(:off) === g(false)
        @test all(isapprox.(g(:face), g(true); rtol = 1e-9))
        n_ok += 1
    end
    @test n_ok > 20
end

@testset "M6 — recorded; --rerun and --restart bit for bit" begin
    _run(args) = with_logger(NullLogger()) do
        redirect_stdout(devnull) do
            main(copy(args))
        end
    end
    aoi = joinpath(DIR, "aoi.geojson")
    write(aoi, """{"type":"FeatureCollection","features":[{"type":"Feature","properties":{},
      "geometry":{"type":"Polygon","coordinates":[[[0.0,0.0],[0.0027,0.0],[0.0027,0.0027],[0.0,0.0027],[0.0,0.0]]]}}]}""")
    hyd = joinpath(DIR, "hydro.csv"); write(hyd, "t_s,Q\n0,0\n300,3\n600,2\n")
    o1 = joinpath(DIR, "m6a.h5"); o2 = joinpath(DIR, "m6b.h5")
    args = ["--meshgen-cartesian", aoi, "--dx", "25", "--dem", DEM, "--meshout", joinpath(DIR, "m6.parquet"),
            "--flow-model", "sgs", "--sgs-momentum", "advection", "--inflow-point", "0.00135,0.00135,$hyd",
            "--sim-duration", "600", "--output", o1, "--output-interval", "120"]
    _run(args)
    ri = FO.run_info(o1)
    @test ri["options"]["sgs_momentum"] == "advection"
    @test ri["summary"]["completed"] == true
    @test sum(FO.read_frame(o1, "volume")) > 0
    _run(["--rerun", o1, "--output", o2])
    @test FO.frame_times(o1) == FO.frame_times(o2)
    @test all(v -> isequal(FO.read_var(o1, v), FO.read_var(o2, v)), FO.frame_vars(o1))
    # a checkpoint and --restart continue the advection run bit for bit (the terms
    # carry no state of their own: flux_Q and face_A are in the checkpoint)
    o3 = joinpath(DIR, "m6c.h5"); o4 = joinpath(DIR, "m6d.h5")
    base = ["--meshload", joinpath(DIR, "m6.parquet"), "--flow-model", "sgs", "--sgs-momentum", "advection",
            "--inflow-point", "0.00135,0.00135,$hyd", "--sim-duration", "600", "--output-interval", "120"]
    _run([base; "--output"; o3; "--checkpoint-at"; "300"])
    ck = joinpath(DIR, "m6c_t000300s.ckpt.h5")
    t0 = FO.checkpoint_info(ck)["t"]
    _run(["--restart", ck, "--output", o4])
    after = FO.frame_times(o3) .> t0
    @test count(after) > 0 && FO.frame_times(o4) == FO.frame_times(o3)[after]
    @test all(v -> isequal(FO.read_var(o4, v), FO.read_var(o3, v)[:, after]), FO.frame_vars(o3))
    # the formulation is a scheme option: a restart may not change it
    @test_throws ArgumentError _run(["--restart", ck, "--output", joinpath(DIR, "m6e.h5"),
                                     "--sgs-momentum", "none"])
end
