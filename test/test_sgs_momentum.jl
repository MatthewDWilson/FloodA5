# test/test_sgs_momentum.jl
# -------------------------
# SGS momentum terms, `--sgs-momentum advection` (Track M;
# surfacewater/sgs_momentum.jl, docs/HYDRAULICS.md §9.8).
#
#   M1  Perot cell velocities are exact for uniform flow on hexagonal,
#       Voronoi, triangle and rotated-square meshes (interior cells)
#   M2  in uniform flow the advection terms vanish (the momentum and energy
#       forms both balance), on the same meshes
#   M3  the implicit update is bounded: without pressure and friction the
#       face velocity stays between 0 and max(|u|, w) with its sign, the
#       momentum form a convex combination of u and the inflow velocity,
#       however small the momentum volume
#   M4  a lake at rest on rough ground stays at rest (as `none` does); a point source conserves mass; the time step
#       carries the flow speed under advection
#   M5  `none` is the kernel of 0.14 (no work arrays, MOM = :none); the
#       options are checked (SGS only, known values; any backend since 0.22.0)
#   M6  a CLI run records `--sgs-momentum` and `--rerun` reproduces it bit
#       for bit
#   M8  (0.22.0) the device path on the CPU (`--backend ka-cpu`, Float64) is
#       bit-identical to the CPU threads: the kernel bodies are shared and the
#       device runs them in the CPU's order of operations (point source, rain,
#       open and closed boundaries; flow path at the face's and at the cells'
#       level; the time step's flow speed); a CLI run on ka-cpu equals the CPU
#       run frame for frame; and (FLOODA5_TEST_GPU=1 only) the GPU agrees with
#       the CPU to 1e-9 (relative volume; FMA and the order of the device's
#       reductions differ)
#   M9  (0.23.0) the fixes' options and kernels by hand: `--sgs-mom-inflow
#       speedcap` makes a turn of a sub-grid channel's staircase cost nothing
#       and leaves fully wet faces and expansions alone; `--sgs-mom-dt area`
#       caps the time step's speed with |Q|/A*; the residence-time rate
#       min(I, O)/(F·V), with the wetted-area floor, and none for a cell that
#       only fills or only drains; dt area and residence refused under
#       --cfl-mode legacy; speedcap's blend is 1 wherever `_sgs_path` keeps the
#       kernel's geometry (a degenerate cell with a NaN wetted fraction, no
#       flow line), so no NaN reaches the face
#   M10 (0.23.0) with every fix on, ka-cpu = the CPU threads bit for bit; the
#       inflow speed and the residence limit change the run (and with all
#       three off it is advection as before); the residence limit shortens Δt so that no cell with
#       throughflow passes more than F·courant of its volume a step; a CLI
#       run records the options, `--rerun` and `--restart` reproduce it, and a
#       restart may not change them (a branch switching one on is refused before
#       any state is restored); --cfl-mode legacy with dt area or residence refused
#   M11 crossing points (table layout 5, `--sgs-mom-inflow crossing`;
#       docs/notes/SGS_Crossing_Point_2026-12.md): the column by hand; on a
#       synthetic oblique channel across a hexagon mesh the crossing points lie
#       on the channel's axis; off, a layout-5 mesh runs as the same mesh
#       without the column, bit for bit; on, ka-cpu = CPU threads bit for bit
#       (GPU to 1e-9 with FLOODA5_TEST_GPU=1); recorded, --rerun and --restart
#       bit for bit, float32; a layout-4 mesh refused with how to rebuild; the
#       case's 26.565° oblique channel within its 0.10 m check
#   M12 the crossing prototype switch (FLOODA5_SGS_MOM_PROTO; the discussion
#       note): 0 by default and absent from the kernels' arguments, crossing
#       only, out of range refused; 3 is speedcap bit for bit; 4 changes the
#       run, conserves, ka-cpu = CPU threads; 16 (critical limit at the
#       still-water level) conserves, ka-cpu = CPU, and is a no-op with the
#       limit off (64, the approach velocity head only, likewise); 32 (the
#       cell velocity capped at its fastest face) conserves, ka-cpu = CPU
#   M13 the evidence prototypes under speedcap (the note §11): 128 (the
#       momentum form at most Bernoulli), 256 (the last step's true flow area),
#       512 (the cap of 32 in partly wet cells only) conserve and run alike on
#       ka-cpu; by hand, 128 keeps uniform flow balanced and bounds a slow face's
#       gain behind a fast inflow by Bernoulli, 32 caps uniform flow off the
#       face normals (F5), 512 does not in wet cells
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

@testset "M2 — no advection terms in uniform flow ($fam)" for (fam, _) in FAMILIES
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
             mnx = [1.0], mny = [0.0], alpha_i = [0.5], volume = [V, V])
        num, den = _sgs_mom_terms(1, 1, 2, Qn, A, L, 1.0, dt, Val(:advection), M)
        u1 = (Qn + num) / (1.0 + den) / A
        ok = sign(u1) * s >= 0 && abs(u1) <= max(un, w) * (1 + 1e-12)
        un <= w && (ok &= abs(u1) >= un * (1 - 1e-12))   # the momentum form: between u and w
        ok || (nviol += 1)
    end
    @test nviol == 0
    # V → 0, momentum form: the face takes the inflow velocity
    M = (ustar = [0.5], Phi = [2.0, 2.0], Mx = [2.0 * 1.5, 0.0], My = [0.0, 0.0], mnx = [1.0], mny = [0.0],
         alpha_i = [0.5], volume = [1e-14, 1e-14])
    num, den = _sgs_mom_terms(1, 1, 2, -0.5, 1.0, 10.0, 1.0, 1.0, Val(:advection), M)
    @test (-0.5 + num) / (1 + den) ≈ -1.5 rtol = 1e-9
    # the terms ramp in over the first 5 cm of face depth, and vanish without flow
    @test _sgs_mom_terms(1, 1, 2, -0.5, 1.0, 10.0, 0.0005, 1.0, Val(:advection), M) == (0.0, 0.0)
    @test _sgs_mom_terms(1, 1, 2, 0.0, 1.0, 10.0, 1.0, 1.0, Val(:advection), M) == (0.0, 0.0)
    n1, d1 = _sgs_mom_terms(1, 1, 2, -0.5, 1.0, 10.0, 0.025, 1.0, Val(:advection), M)
    @test n1 ≈ num / 2 && d1 ≈ den / 2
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

function _sgs_state(mode; mesh = SGSMESH)
    st = _quiet(() -> initialise_flow_model(mesh, SGSFlow(); limiter = :positivity,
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
        for mode in (:none, :advection)
            st = _sgs_state(mode)
            for i in eachindex(st.volume); st.volume[i] = _vol_at(st.sgs_tables[i], level); end
            v0 = copy(st.volume)
            _quiet() do; for _ in 1:300; step_sgs!(st, 0.5); end; end
            res[mode] = (maximum(abs, st.edges.flux_Q), maximum(abs, st.volume .- v0))
        end
        for mode in (:advection,)
            @test res[mode][1] <= 10 * res[:none][1] + 1e-12   # as still as local-inertial
            @test res[mode][2] <= 10 * res[:none][2] + 1e-9
        end
        @test res[:none][1] < 1e-6
    end
    for mode in (:advection,)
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
    @test SGSOpts(st) isa SGSOpts{false, false, true, true, true, :face, true, :none}
    @test SGSOpts(_sgs_state(:advection)) isa SGSOpts{false, false, true, true, true, :face, true, :advection}
    # `loss` (unreleased builds only) is refused with its reason
    err = try _sgs_state(:loss); nothing catch e; e end
    @test err isa ArgumentError && occursin("removed before release", err.msg)
    @test_throws ArgumentError _quiet(() -> initialise_flow_model(SGSMESH, SGSFlow(); sgs_momentum = :bogus))
    @test_throws ArgumentError _quiet(() -> initialise_flow_model(SGSMESH, StandardFlow(); sgs_momentum = :advection))
    @test_throws ArgumentError _check_sgs_momentum_run(:advection, :standard, :cpu, 1.0)
    @test_throws ArgumentError _check_sgs_momentum_run(:advection, :standard, :gpu, 1.0)
    @test_throws ArgumentError _check_sgs_momentum_run(:loss, :sgs, :cpu, 1.0)
    @test _check_sgs_momentum_run(:none, :sgs, :gpu, 1.0) === nothing
    @test _check_sgs_momentum_run(:advection, :sgs, :cpu, 1.0) === nothing
    @test _check_sgs_momentum_run(:advection, :sgs, :gpu, 1.0) === nothing      # 0.22.0
    @test _check_sgs_momentum_run(:advection, :sgs, :ka_cpu, 1.0) === nothing
    # 44 positional fields still construct (0.14 call sites); field 45 is nothing
    args = [getfield(st, f) for f in fieldnames(FlowState)][1:44]
    @test FlowState(args...).sgs_mom === nothing
end

@testset "M7 — the face geometry follows the flow-path option" begin
    # :face takes the wetted fractions and centroids at the face's level, which for
    # submerged cells are their own (:cell); :off has no path factor.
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
        @test all(isapprox.(g(:face), g(:cell); rtol = 1e-9))
        @test g(:off)[5] == 1.0 && g(:off)[1] >= g(:cell)[1] * (1 - 1e-12)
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
    # `loss` (unreleased builds only): a command line, --rerun or --restart naming it is refused
    err = try _run([replace(base, "advection" => "loss"); "--output"; joinpath(DIR, "m6f.h5")]); nothing catch e; e end
    @test err isa ArgumentError && occursin("removed before release", err.msg)
end

# ── M8: the device path (0.22.0) ─────────────────────────────────────────────

const KACPU = KADevice(KernelAbstractions.CPU())

"""
A pond at level 0.45 m on the rough DEM with a point source upslope and rain,
`open`: the boundary sides open (zero gradient: the pond drains), `pl` the
flow path's level (`SGS_PATH_LEVEL`); run for `T` s on `backend`.
"""
function _m8_run(backend; open = true, pl = :face, T = 600.0, fix = (;), timing = TimingLog(), mesh = SGSMESH,
                 mode = :advection)
    st = _sgs_state(mode; mesh)
    _sgs_mom_options!(st.sgs_mom; fix...)                      # the fixes of 0.23.0 (M10)
    open && fill!(st.ghost_cell_bc, ZeroGradient)
    for i in eachindex(st.volume); st.volume[i] = _vol_at(st.sgs_tables[i], 0.45); end
    m = mesh; xs = [c.center_lon for c in m.cells]
    k = argmax(xs .- 0.4 .* abs.([c.center_lat for c in m.cells] .- 0.0015))   # upslope (+x), mid-y
    src = InjectionPoint(k, st.cell_ids[k], 3.0, m.cells[k].center_lon, m.cells[k].center_lat)
    old = SGS_PATH_LEVEL[]; SGS_PATH_LEVEL[] = pl
    tl = timing
    try
        _quiet(() -> run_simulation!(st, m, T, 10.0, nothing, :none; method = SGSFlow(), courant = 0.5,
                                     source_order = :post, rainfall_rate = 20e-3 / 3600,
                                     all_sources = AbstractSource[src], backend, timing = tl))
    finally
        SGS_PATH_LEVEL[] = old
    end
    return st, tl
end

@testset "M8 — ka-cpu = CPU threads, bit for bit (boundaries $bc, flow path at the $pl level)" for
        bc in (:open, :closed), pl in (:face, :cell)
    s1, t1 = _m8_run(CPUThreads(); open = bc === :open, pl)
    s2, t2 = _m8_run(KACPU; open = bc === :open, pl)
    @test t1.n_steps == t2.n_steps && t1.n_steps > 50
    @test s1.volume == s2.volume && s1.edges.flux_Q == s2.edges.flux_Q
    @test s1.water_depth == s2.water_depth && s1.qvec_u == s2.qvec_u && s1.qvec_v == s2.qvec_v
    @test s1.vol_removed == s2.vol_removed
    @test [g.flux_prev for g in s1.ghost_edges] == [g.flux_prev for g in s2.ghost_edges]
    @test (bc === :open) == (s1.vol_removed > 0.0)
    @test maximum(abs, s1.edges.flux_Q) > 0.1
end

@testset "M8b — the momentum work arrays on a device; the time step carries the speed there too" begin
    st = _sgs_state(:advection)
    for i in eachindex(st.volume); st.volume[i] = _vol_at(st.sgs_tables[i], 0.45); end
    dev = DeviceRun(st, SGSFlow(), KACPU, AbstractSource[])
    @test dev isa DeviceRun{:sgs} && haskey(dev.a, :ustar) && haskey(dev.a, :g_nx)
    @test !haskey(dev.a, :ghosts)                           # (the CPU's structs stay on the host)
    @test !haskey(DeviceRun(_sgs_state(:none), SGSFlow(), KACPU, AbstractSource[]).a, :ustar)
    # after some flow: the device's Δt = the CPU's, and smaller than without the speed
    s1, _ = _m8_run(CPUThreads(); T = 120.0); s2 = deepcopy(s1)
    d2 = DeviceRun(s2, SGSFlow(), KACPU, AbstractSource[])
    @test _device_cfl(d2, 0.5) == _cfl_dt(s1, SGSFlow(); courant = 0.5)
    sm = s1.sgs_mom; s1.sgs_mom = nothing
    dt_none = _cfl_dt(s1, SGSFlow(); courant = 0.5); s1.sgs_mom = sm
    @test _device_cfl(d2, 0.5) < dt_none
end

@testset "M8c — command line: --backend ka-cpu equals the CPU run frame for frame; float32 runs" begin
    _run(args) = with_logger(NullLogger()) do
        redirect_stdout(devnull) do
            main(copy(args))
        end
    end
    hyd = joinpath(DIR, "hydro.csv")
    base = ["--meshload", joinpath(DIR, "m6.parquet"), "--flow-model", "sgs", "--sgs-momentum", "advection",
            "--inflow-point", "0.00135,0.00135,$hyd", "--sim-duration", "600", "--output-interval", "120"]
    o3 = joinpath(DIR, "m6c.h5")                            # M6's CPU run
    o5 = joinpath(DIR, "m8c_ka.h5"); o6 = joinpath(DIR, "m8c_f32.h5")
    _run([base; "--output"; o5; "--backend"; "ka-cpu"])
    @test FO.run_info(o5)["options"]["sgs_momentum"] == "advection"
    @test FO.frame_times(o5) == FO.frame_times(o3)
    @test all(v -> isequal(FO.read_var(o5, v), FO.read_var(o3, v)), FO.frame_vars(o3))
    _run([base; "--output"; o6; "--backend"; "ka-cpu"; "--precision"; "float32"])
    ri = FO.run_info(o6)
    @test ri["summary"]["completed"] == true
    @test abs(ri["summary"]["conservation_error_m3"]) < 1e-9 * ri["summary"]["vol_added_m3"]
    v32 = FO.read_frame(o6, "volume"); v64 = FO.read_frame(o3, "volume")
    @test isapprox(sum(v32), sum(v64); rtol = 1e-6)
end

if get(ENV, "FLOODA5_TEST_GPU", "") == "1"
    gpu = _cuda_backend()
    @testset "M8d — GPU agrees with the CPU (boundaries $bc)" for bc in (:open, :closed)
        s1, _ = _m8_run(CPUThreads(); open = bc === :open, T = 60.0)
        s2, _ = Base.invokelatest(_m8_run, gpu; open = bc === :open, T = 60.0)
        rel = maximum(abs.(s1.volume .- s2.volume) ./ max.(s1.volume, 1.0))
        @info "SGS advection ($bc): max relative volume difference GPU vs CPU $rel"
        @test rel < 1e-9
    end
end

# ── M9, M10: the fixes of 0.23.0 ─────────────────────────────────────────────

@testset "M9 — the fixes of 0.23.0 by hand: options, inflow speed, time-step area, residence rate" begin
    st = _sgs_state(:advection); sm = st.sgs_mom
    @test sm.inflow === :projection && !sm.dt_area && sm.residence == 0.0    # the 0.22.0 scheme
    @test _sgs_mom_switches(sm) == (mom_cap = false, mom_dtA = false, mom_res = 0.0, mom_xc = false)
    @test _sgs_mom_options!(sm; inflow = :speedcap, dt = :area, residence = 0.7) === sm
    @test _sgs_mom_switches(sm) == (mom_cap = true, mom_dtA = true, mom_res = 0.7, mom_xc = false)
    @test haskey(_sgs_mom_arrays(st, _workspace!(st), sm), :mom_cap)
    @test_throws ArgumentError _sgs_mom_options!(sm; inflow = :speed)
    @test_throws ArgumentError _sgs_mom_options!(sm; dt = :rate)
    @test_throws ArgumentError _sgs_mom_options!(sm; residence = -1.0)
    @test_throws ArgumentError _sgs_mom_options!(sm; residence = Inf)
    @test_throws ArgumentError _sgs_mom_options!(nothing; inflow = :speedcap)   # none: no work arrays
    @test _sgs_mom_options!(nothing) === nothing
    @test_throws ArgumentError _check_sgs_momentum_run(:none, :sgs, :cpu, 1.0; dt = :area)
    @test_throws ArgumentError _check_sgs_momentum_run(:none, :sgs, :cpu, 1.0; residence = 1.0)
    @test _check_sgs_momentum_run(:advection, :sgs, :gpu, 1.0; inflow = :speedcap, dt = :area,
                                  residence = 1.0) === nothing
    @test _parse_sgs_residence(nothing) == 0.0 && _parse_sgs_residence("off") == 0.0
    @test _parse_sgs_residence("on") == 1.0 && _parse_sgs_residence("0.5") == 0.5
    @test all(v -> _parse_sgs_residence(v) === nothing, ("0", "-1", "Inf", "NaN", "x"))
    # speedcap. One face, normal +x (cell 1 → cell 2); Q > 0 runs from cell 2 to 1, so
    # cell 2 is upstream and the flow is along −x. Into cell 2 water entered along −y
    # (a turn of the staircase): its projection on the face is 0, its speed 1 m/s.
    A = 2.0; uf = 0.8; Q = A * uf; L = 25.0
    M(; cap, sface, Mx = 0.0, Sin = 3.0) =
        (ustar = [-uf], Phi = [3.0, 3.0], Mx = [0.0, Mx], My = [0.0, -3.0], mnx = [1.0], mny = [0.0],
         alpha_i = [0.5], volume = [40.0, 40.0], mom_cap = cap, sface = [sface], Sin = [0.0, Sin])
    force(m) = ((n, d) = _sgs_mom_terms(1, 1, 2, Q, A, L, 1.0, 1.0, Val(:advection), m); n - d * Q)
    @test force(M(cap = false, sface = 0.0)) < -1e-3                 # projection: w = 0, the energy form charges u²/2
    @test abs(force(M(cap = true, sface = 0.0))) < 1e-12              # speedcap: w = u, a turn costs nothing
    @test force(M(cap = true, sface = 1.0)) == force(M(cap = false, sface = 1.0))   # fully wet: unchanged
    f5 = force(M(cap = true, sface = 0.5))
    @test force(M(cap = false, sface = 0.0)) < f5 < 0.0               # blended by the flow-path s
    # an expansion (w_proj = 1.2 m/s > u): the momentum form, as before
    @test force(M(cap = true, sface = 0.0, Mx = -3.0 * 1.2)) == force(M(cap = false, sface = 0.0, Mx = -3.0 * 1.2))
    # w is never lifted above the face's own velocity (inflow speed 2 m/s > u)
    @test abs(force(M(cap = true, sface = 0.0, Sin = 6.0))) < 1e-12
    # dt area. One cell, one face out along +x (Q = 2 m³/s), V = 1 m³: the Perot speed
    # (10 m/s) is capped at twice the face velocity, |Q|/face_A (2) or |Q|/A* (4)
    a = (cptr = [1, 2], cedge = [1], ci = [1], flux_Q = [-2.0], mnx = [1.0], mny = [0.0],
         rxi = [5.0], ryi = [0.0], rxj = [0.0], ryj = [0.0], gptr = [1, 1], gface = Int[], ghosts = [],
         volume = [1.0], wcx = [0.0], wcy = [0.0], face_A = [1.0], Astar = [0.5], width = [10.0])
    @test _sgs_mom_speed_k(1, a, 1.0) == 4.0
    @test _sgs_mom_speed_k(1, merge(a, (mom_dtA = false,)), 1.0) == 4.0
    @test _sgs_mom_speed_k(1, merge(a, (mom_dtA = true,)), 1.0) == 8.0
    # residence. Cell 1: 3 m³/s in and 2 out over faces, 0.5 out over a boundary side; V = 5 m³
    g = (is_Q_flux = true, flux_prev = 0.5, width = 1.0, nx = 0.0, ny = 1.0, rx = 0.0, ry = 5.0)
    r = (cptr = [1, 3], cedge = [1, 2], ci = [1, 1], flux_Q = [3.0, -2.0], gptr = [1, 2], gface = [1],
         ghosts = [g], volume = [5.0], mom_res = 0.5)
    @test _sgs_mom_res_rate_k(1, r, 1.0, 1.0) == 2.5 / (0.5 * 5.0)          # min(3, 2.5)/(F V)
    @test _sgs_mom_res_rate_k(1, r, 2.0, 1.0) == 2.5 / (0.5 * 10.0)         # wetted-area floor: V as if 2× wet
    @test _sgs_mom_res_rate_k(1, merge(r, (flux_Q = [3.0, 0.0], ghosts = [merge(g, (flux_prev = 0.0,))])),
                              1.0, 1.0) == 0.0                              # only fills
    @test _sgs_mom_res_rate_k(1, merge(r, (flux_Q = [-3.0, -2.0],)), 1.0, 1.0) == 0.0   # only drains
    @test _sgs_mom_res_rate_k(1, merge(r, (volume = [0.0],)), 1.0, 1.0) == 0.0
    @test _sgs_mom_res_rate_k(1, merge(r, (volume = [0.04],)), 1.0, 1.0) == 0.0    # a film (V/a_wet < 5 cm)
    @test _sgs_mom_res_rate_k(1, merge(r, (volume = [0.05],)), 1.0, 1.0) == 2.5 / (0.5 * 0.05)
    @test _sgs_cfl_res(SGSOpts(st), 1, r, 1.0, 1.0) == 1.0 && _sgs_cfl_res(SGSOpts(st), 1, merge(r, (mom_res = 0.0,)), 1.0, 1.0) == 0.0
    @test _sgs_cfl_res(SGSOpts(_sgs_state(:none)), 1, r, 1.0, 1.0) == 0.0
    # dt area and the residence limit act in the per-cell time step: refused under --cfl-mode legacy
    @test_throws ArgumentError _check_sgs_momentum_run(:advection, :sgs, :cpu, 1.0; dt = :area, cfl_mode = :legacy)
    @test_throws ArgumentError _check_sgs_momentum_run(:advection, :sgs, :cpu, 1.0; residence = 1.0,
                                                       cfl_mode = :legacy)
    @test _check_sgs_momentum_run(:advection, :sgs, :cpu, 1.0; inflow = :speedcap, cfl_mode = :legacy) === nothing
    @test _check_sgs_momentum_run(:advection, :sgs, :cpu, 1.0; cfl_mode = :legacy) === nothing
    # speedcap's blend is _sgs_path's: 1 wherever _sgs_path keeps the kernel's geometry —
    # a degenerate cell (a table with no area: wetted fraction 0/0 = NaN) or no flow line
    @test _sgs_path_blend(25.0, 0.0, 1.0, 0.0, -2.0, 0.0, 0.3, 0.4) == 0.0
    @test _sgs_path_blend(25.0, 0.0, 1.0, 0.0, -2.0, 0.0, 0.8, 0.7) == 0.5
    @test _sgs_path_blend(25.0, 0.0, 1.0, 0.0, -2.0, 0.0, NaN, 0.4) == 1.0
    @test _sgs_path_blend(25.0, 0.0, 1.0, 0.0, -2.0, 0.0, Inf, 0.4) == 1.0
    @test _sgs_path_blend(25.0, 10.0, 3.0, 1.0, -22.0, -9.0, 0.3, 0.4) == 1.0      # |u| = 0
    for T in (Float64, Float32)
        @test _sgs_path_blend(T(25), T(0), T(0), T(0), T(0), T(0), T(NaN), T(0.2)) === one(T)
    end
    for (wi, wj, cxj) in ((NaN, 0.4, -2.0), (0.3, 0.4, -24.0), (0.3, 0.4, -2.0), (0.9, 0.8, 5.0))
        a_p, _ = _sgs_path(25.0, 0.0, 0.8, 0.6, 25.0, 1.0, 1.0, 0.0, cxj, 0.0, wi, wj)
        s = _sgs_path_blend(25.0, 0.0, 1.0, 0.0, cxj, 0.0, wi, wj)
        @test isfinite(s) && (s == 1.0) == (a_p == 1.0)
    end
    @test isnan(force(M(cap = true, sface = NaN)))                   # what a NaN blend did to the face
    sN = _sgs_path_blend(25.0, 0.0, 1.0, 0.0, -2.0, 0.0, NaN, 0.4)
    @test force(M(cap = true, sface = sN)) == force(M(cap = false, sface = sN))
    # the same through the kernel's geometry, on a real face (flow path at the cells' level)
    st2 = _sgs_state(:advection); _sgs_mom_options!(st2.sgs_mom; inflow = :speedcap)
    for i in eachindex(st2.volume); st2.volume[i] = _vol_at(st2.sgs_tables[i], 0.45); end
    _quiet() do; step_sgs!(st2, 0.5); end
    Mg = _sgs_mom_arrays(st2, _workspace!(st2), st2.sgs_mom)
    e = findfirst(k -> Mg.cj[k] > 0 && !isnan(Mg.elevation[Mg.ci[k]]) && !isnan(Mg.elevation[Mg.cj[k]]),
                  eachindex(Mg.ci))
    ci, cj = Mg.ci[e], Mg.cj[e]; ti = _tab(Mg.tables, ci); tj = _tab(Mg.tables, cj)
    wse = Mg.wse[ci] + 0.1
    geom() = _sgs_mom_geom(e, ti, tj, ci, cj, wse, Val(:cell), Val(true), Val(false), Mg)
    Mg.wfrac[ci] = 0.3; Mg.wfrac[cj] = 0.4
    @test geom()[7] == 0.0                                         # a sub-grid channel
    Mg.wfrac[ci] = NaN
    @test geom()[7] == 1.0 && geom()[5] == 1.0                     # a degenerate cell: fully wet in both
    Mg.wfrac[ci] = 0.3
    Mg.wcx[cj] = Mg.wcx[ci] - Mg.e_dx[e]; Mg.wcy[cj] = Mg.wcy[ci] - Mg.e_dy[e]
    @test geom()[7] == 1.0 && geom()[5] == 1.0                     # no flow line: the kernel's geometry
end

const _FIXES = (inflow = :speedcap, dt = :area, residence = 1.0)

# (residence 0.05: the limit binds, and its cap at SGS_RES_CAP times a cell's own rate too)
@testset "M10 — every fix on: ka-cpu = CPU threads bit for bit (flow path at the $pl level, residence $F)" for
        pl in (:face, :cell), F in (1.0, 0.05)
    fix = merge(_FIXES, (residence = F,))
    s1, t1 = _m8_run(CPUThreads(); pl, fix)
    s2, t2 = _m8_run(KACPU; pl, fix)
    @test t1.n_steps == t2.n_steps && t1.n_steps > 50
    @test s1.volume == s2.volume && s1.edges.flux_Q == s2.edges.flux_Q
    @test s1.water_depth == s2.water_depth && s1.vol_removed == s2.vol_removed
end

@testset "M10 — each fix changes the run; off is advection as before; the residence limit holds" begin
    s0, t0 = _m8_run(CPUThreads(); T = 300.0)
    soff, toff = _m8_run(CPUThreads(); T = 300.0, fix = (inflow = :projection, dt = :legacy, residence = 0.0))
    @test s0.volume == soff.volume && s0.edges.flux_Q == soff.edges.flux_Q && t0.n_steps == toff.n_steps
    # (F = 0.05: on this short, gentle run the limit binds only well below F = 1)
    for fix in ((inflow = :speedcap,), (dt = :area,), (residence = 0.05,))
        s, t = _m8_run(CPUThreads(); T = 300.0, fix)
        # (dt area: on these nearly square, mostly wet blocks L_e = L, so A* = face_A and
        # nothing moves; M9 checks the kernel, channel_jump the run)
        haskey(fix, :dt) || @test s.volume != s0.volume
        @test sum(s.volume) + s.vol_removed ≈ sum(s0.volume) + s0.vol_removed rtol = 1e-9   # the same input
        haskey(fix, :residence) && @test t.n_steps > t0.n_steps                  # a shorter Δt
    end
    # at every step: the limit shortens Δt, and at most SGS_RES_CAP times (each cell's
    # residence rate is capped at that multiple of its own CFL rate); where a cell's own
    # rate does not cap it, it passes at most F·courant of its volume (films, V below 5 cm
    # over the wetted area, are left to the positivity limiter)
    F = 0.05
    let be = CPUThreads()
        st, _ = _m8_run(be; T = 120.0, fix = (residence = F,))
        nshort = 0; ok = true; worst = 0.0; nchk = 0
        _quiet() do
            for _ in 1:40
                dt = _cfl_dt(st, SGSFlow(); courant = 0.5)
                st.sgs_mom.residence = 0.0
                dt0 = _cfl_dt(st, SGSFlow(); courant = 0.5)
                st.sgs_mom.residence = F
                ok &= dt0 / SGS_RES_CAP * (1 - 1e-12) <= dt <= dt0
                nshort += dt < dt0
                dt = min(dt, 10.0)
                begin
                    ws = st.ws; E = st.edges
                    for i in eachindex(st.volume)
                        st.water_depth[i] > 1e-4 || continue
                        I = 0.0; O = 0.0
                        for k in ws.cptr[i]:ws.cptr[i + 1] - 1
                            e = ws.cedge[k]; qo = E.cell_i[e] == i ? -E.flux_Q[e] : E.flux_Q[e]
                            qo > 0 ? (O += qo) : (I -= qo)
                        end
                        t = st.sgs_tables[i]            # (V counted with the wetted-area floor, as the CFL)
                        awt = wetted_area_from_wse(t, t.z_min + st.water_depth[i])
                        aw = max(awt, SGS_CFL_AREA_FLOOR * t.cell_area)
                        st.volume[i] >= SGS_ADV_DEPTH * awt || continue
                        Ve = awt > 0 && aw > awt ? st.volume[i] * aw / awt : st.volume[i]
                        (Ve > 0 && min(I, O) > 0) || continue
                        # uncapped where the cell's face rate alone is above rate/SGS_RES_CAP
                        rf = _sgs_face_rate(i, ws.cptr, ws.cedge, ws.face_A, st.edges.L, aw)
                        min(I, O) / (F * Ve) <= SGS_RES_CAP * rf || continue
                        worst = max(worst, min(I, O) * dt / Ve); nchk += 1
                    end
                end
                step_sgs!(st, dt)
            end
        end
        @test ok
        @test nshort > 10
        @test nchk > 50 && 0.0 < worst <= F * 0.5 * (1 + 1e-12)
    end
end

@testset "M10 — command line: the fixes recorded; --rerun, --restart bit for bit; scheme options" begin
    _run(args) = with_logger(NullLogger()) do
        redirect_stdout(devnull) do
            main(copy(args))
        end
    end
    hyd = joinpath(DIR, "hydro.csv")
    fl = ["--sgs-mom-inflow", "speedcap", "--sgs-mom-dt", "area", "--sgs-mom-residence", "on"]
    base = ["--meshload", joinpath(DIR, "m6.parquet"), "--flow-model", "sgs", "--sgs-momentum", "advection",
            "--inflow-point", "0.00135,0.00135,$hyd", "--sim-duration", "600", "--output-interval", "120"]
    o1 = joinpath(DIR, "m10a.h5"); o2 = joinpath(DIR, "m10b.h5"); o3 = joinpath(DIR, "m10c.h5")
    _run([base; fl; "--output"; o1; "--checkpoint-at"; "300"])
    ri = FO.run_info(o1)
    @test ri["options"]["sgs_mom_inflow"] == "speedcap" && ri["options"]["sgs_mom_dt"] == "area"
    @test ri["options"]["sgs_mom_residence"] == 1.0
    @test FO.run_info(joinpath(DIR, "m6c.h5"))["options"]["sgs_mom_dt"] == "legacy"   # M6: the defaults
    @test !all(v -> isequal(FO.read_var(o1, v), FO.read_var(joinpath(DIR, "m6c.h5"), v)), FO.frame_vars(o1))
    _run(["--rerun", o1, "--output", o2])
    @test all(v -> isequal(FO.read_var(o1, v), FO.read_var(o2, v)), FO.frame_vars(o1))
    ck = joinpath(DIR, "m10a_t000300s.ckpt.h5")
    @test haskey(FO.read_checkpoint(ck), :face_Astar)
    t0 = FO.checkpoint_info(ck)["t"]
    _run(["--restart", ck, "--output", o3])
    after = FO.frame_times(o1) .> t0
    @test count(after) > 0 && FO.frame_times(o3) == FO.frame_times(o1)[after]
    @test all(v -> isequal(FO.read_var(o3, v), FO.read_var(o1, v)[:, after]), FO.frame_vars(o1))
    for (k, v) in (("--sgs-mom-inflow", "projection"), ("--sgs-mom-dt", "legacy"), ("--sgs-mom-residence", "off"))
        @test_throws ArgumentError _run(["--restart", ck, "--output", joinpath(DIR, "m10d.h5"), k, v])
    end
    # an older checkpoint (no options recorded) restarts as the defaults
    @test _restart_option_value("sgs_mom_inflow", nothing) == "projection"
    @test _restart_option_value("sgs_mom_dt", nothing) == "legacy"
    @test _restart_option_value("sgs_mom_residence", nothing) == 0.0
    # the fixes need advection
    @test_throws ArgumentError _run([replace(base, "advection" => "none"); "--sgs-mom-dt"; "area";
                                     "--output"; joinpath(DIR, "m10e.h5")])
    # dt area and the residence limit need --cfl-mode local (under legacy they would do nothing)
    for f in (["--sgs-mom-dt", "area"], ["--sgs-mom-residence", "on"])
        err = try _run([base; f; "--cfl-mode"; "legacy"; "--output"; joinpath(DIR, "m10f.h5")]); nothing
              catch ex; ex end
        @test err isa ArgumentError && occursin("--cfl-mode local", sprint(showerror, err))
    end
    # a branch may not switch them on from a checkpoint without them (M6's): refused before any
    # state is restored, as a scheme option
    ck6 = joinpath(DIR, "m6c_t000300s.ckpt.h5")
    for f in (["--sgs-mom-dt", "area"], ["--sgs-mom-residence", "on"], ["--sgs-mom-inflow", "speedcap"])
        err = try _run(["--restart", ck6, "--restart-mode", "branch", f..., "--output", joinpath(DIR, "m10g.h5")])
                  nothing
              catch ex; ex end
        msg = err === nothing ? "" : sprint(showerror, err)
        @test err isa ArgumentError && occursin(replace(f[1][3:end], "-" => "_"), msg) &&
              !occursin("face_Astar", msg)
        @test !isfile(joinpath(DIR, "m10g.h5"))
    end
end

# ── M11: crossing points (table layout 5, `--sgs-mom-inflow crossing`) ───────

@testset "M11 — the crossing-point column by hand: face_table_from_profile, face_cross" begin
    # four points 1 m apart, the second the lowest: only it conveys at first
    z = [1.0, 0.0, 1.0, 1.0]
    z0, zr, A, P, K, C, X = face_table_from_profile(z, 1.0; nf = 8)
    @test z0 == 0.0 && X[1] == 0.0 && K[1] == 0.0
    lv(k) = k == 8 ? z0 + zr : z0 + zr * ((k - 1) / 7)^2
    pos = [-1.5, -0.5, 0.5, 1.5]                          # the default offsets: about the middle
    for k in 2:8
        h = max.(lv(k) .- z, 0.0)
        @test X[k] ≈ sum(pos .* h .^ (5 / 3)) && K[k] ≈ sum(h .^ (5 / 3))
    end
    # the other outputs do not depend on the offsets
    @test face_table_from_profile(z, 1.0; nf = 8, pos = [3.0, 1.0, -2.0, 7.0])[1:6] == (z0, zr, A, P, K, C)
    t = (face_z0 = [z0], face_zr = [zr], face_K = reshape(K, :, 1), face_X = reshape(X, :, 1))
    @test face_cross(t, 1, 0.3) ≈ -0.5                    # one point wet: its offset
    @test face_cross(t, 1, 0.0) == 0.0 && face_cross(t, 1, -1.0) == 0.0   # at or below the sill
    @test face_cross(t, 1, lv(5)) ≈ X[5] / K[5]           # at a level: X/K exactly
    @test face_cross(t, 1, z0 + zr + 3.0) ≈ X[8] / K[8]   # above the top: the top level's
    @test -0.5 < face_cross(t, 1, z0 + zr + 3.0) < 0.0    # wet across: between the deep point and the middle
    # a symmetric profile crosses at its middle
    s = face_table_from_profile([1.0, 0.0, 0.0, 1.0], 1.0; nf = 8)
    @test all(abs.(s[7]) .< 1e-12)
    # tables without the column (layouts ≤ 4: the 14-argument form) cross at the midpoint
    tb = sgs_table(SGSMESH, 1)
    t4 = SGSTable(tb.elev_bins, tb.vol_curve, tb.area_curve, tb.cell_area, tb.z_min, tb.z_max, tb.face_z0,
                  tb.face_zr, tb.face_A, tb.face_P, tb.face_K, tb.wet_cx, tb.wet_cy, tb.face_C)
    @test all(iszero, t4.face_X) && all(iszero, t4.face_tx)
    @test all(face_cross(t4, s, tb.z_max + 1.0) == 0.0 for s in eachindex(tb.face_z0))
    @test SGSMESH.static_vars["sgs_layout"][1] == 5.0
end

# A channel 6 m wide and 2 m deep at 26.565° to east (1:2) across the hex mesh
const CHDEM = joinpath(DIR, "dem_channel.tif")
const CH_ANGLE = 26.565
const CH_C = (0.0015, 0.0015)                              # a point of the axis (lon, lat)
const D2M = A5Grid._EARTH_R * π / 180
_xy(lon, lat) = (lon * D2M, lat * D2M)                     # (lat ≈ 0: cos = 1 to 3e-10)
_axisdist(x, y) = let (cx, cy) = _xy(CH_C...); abs(-(x - cx) * sind(CH_ANGLE) + (y - cy) * cosd(CH_ANGLE)) end
let px = rad2deg(2.0 / A5Grid._EARTH_R), nx = 200, ny = 200
    z = Float32[_axisdist(_xy(-0.0001 + (i + 0.5) * px, 0.0031 - (j + 0.5) * px)...) <= 3.0 ? 8.0 : 10.0
                for i in 0:(nx-1), j in 0:(ny-1)]
    ArchGDAL.create(CHDEM; driver = ArchGDAL.getdriver("GTiff"), width = nx, height = ny,
                    nbands = 1, dtype = Float32) do ds
        ArchGDAL.setgeotransform!(ds, [-0.0001, px, 0.0, 0.0031, 0.0, -px])
        ArchGDAL.setproj!(ds, ArchGDAL.toWKT(ArchGDAL.importEPSG(4326)))
        ArchGDAL.write!(ds, z, 1)
    end
end

@testset "M11 — crossing points on a synthetic oblique channel (hex mesh): at the channel's axis" begin
    m = _quiet() do
        m = load_mesh_geoparquet(MESHFILES["hex"])
        sample_dem!(m, CHDEM)
        build_sgs_tables!(m, CHDEM; n_bins = 40, n_samples = 256)
        m
    end
    st = _quiet(() -> initialise_flow_model(m, SGSFlow(); sgs_momentum = :advection))
    ws = _edge_slots!(st, _workspace!(st)); E = st.edges
    rnd = [A5Grid._rounded_boundary(c.boundary) for c in m.cells]
    d = (cosd(CH_ANGLE), sind(CH_ANGLE)); c0 = _xy(CH_C...)
    n_on = 0; n_off = 0; worst = 0.0; same = true; along = true; dry = true
    for e in 1:E.n_edges
        i = E.cell_i[e]; j = E.cell_j[e]
        ti = st.sgs_tables[i]; tj = st.sgs_tables[j]; si = ws.slot_i[e]; sj = ws.slot_j[e]
        same &= ti.face_X[:, si] == tj.face_X[:, sj] && ti.face_tx[si] == tj.face_tx[sj] &&
                ti.face_ty[si] == tj.face_ty[sj]
        sh = A5Grid._shared_edge(m.cells[i].boundary, rnd[i], m.cells[j].boundary, rnd[j])
        sh === nothing && continue
        a = _xy(sh[1], sh[2]); b = _xy(sh[3], sh[4])
        mid = 0.5 .* (a .+ b); half = 0.5 * hypot((b .- a)...)
        t = (ti.face_tx[si], ti.face_ty[si])
        along &= abs(abs(t[1] * (b[1] - a[1]) + t[2] * (b[2] - a[2])) / (2half) - 1.0) < 1e-6   # along the side
        # where the axis meets the face's line: mid + τ t̂ = c0 + λ d
        den = t[1] * d[2] - t[2] * d[1]
        abs(den) > 0.2 || continue
        τ = ((c0[1] - mid[1]) * d[2] - (c0[2] - mid[2]) * d[1]) / den
        reach = 3.0 / abs(den)                             # the channel's half-width along the face
        σ = face_cross(ti, si, 9.0)                         # banks dry: only the channel conveys
        if abs(τ) + reach < half && ti.face_z0[si] < 8.5      # crossed whole, at the channel's bed (not a sill connectivity raised)
            n_on += 1; worst = max(worst, abs(σ - τ))
        elseif abs(τ) - reach > half + 2.0
            n_off += 1
            dry &= σ == 0.0 && face_apk(ti, si, 9.0)[3] == 0.0
        end
    end
    @test same                                             # both cells of a face hold one table
    @test along                                            # the tangent runs along the side
    @test dry                                              # faces the channel misses: no flow, σ = 0
    @test n_on >= 4 && n_off > 50
    @test worst < 1.0                                      # within half a pixel of the axis (2 m pixels)
end

# the layout-4 tables of SGSMESH: the crossing column removed
const SGSMESH4 = let m = deepcopy(SGSMESH)
    foreach(k -> delete!(m.array_vars, k), ("sgs_face_X", "sgs_face_tx", "sgs_face_ty"))
    m.static_vars["sgs_layout"] = fill(4.0, length(m.cells))
    m
end

@testset "M11 — off, the column changes nothing: layout 5 = layout 4 bit for bit ($(isempty(fix) ? mode : fix.inflow))" for
        (mode, fix) in ((:none, (;)), (:advection, (;)), (:advection, _FIXES))
    s5, t5 = _m8_run(CPUThreads(); T = 300.0, mode, fix)
    s4, t4 = _m8_run(CPUThreads(); T = 300.0, mode, fix, mesh = SGSMESH4)
    @test t5.n_steps == t4.n_steps && t5.n_steps > 20
    @test s5.volume == s4.volume && s5.edges.flux_Q == s4.edges.flux_Q && s5.vol_removed == s4.vol_removed
end

const _XFIX = merge(_FIXES, (inflow = :crossing,))

@testset "M11 — crossing: ka-cpu = CPU threads bit for bit (flow path at the $pl level)" for pl in (:face, :cell)
    s1, t1 = _m8_run(CPUThreads(); pl, fix = _XFIX)
    s2, t2 = _m8_run(KACPU; pl, fix = _XFIX)
    @test t1.n_steps == t2.n_steps && t1.n_steps > 50
    @test s1.volume == s2.volume && s1.edges.flux_Q == s2.edges.flux_Q
    @test s1.water_depth == s2.water_depth && s1.vol_removed == s2.vol_removed
end

@testset "M11 — crossing changes the run, conserves mass; the switches; scratch only" begin
    st = _sgs_state(:advection); sm = st.sgs_mom
    _sgs_mom_options!(sm; inflow = :crossing)
    @test _sgs_mom_switches(sm) == (mom_cap = true, mom_dtA = false, mom_res = 0.0, mom_xc = true)
    s0, _ = _m8_run(CPUThreads(); T = 300.0, fix = _FIXES)
    s1, _ = _m8_run(CPUThreads(); T = 300.0, fix = _XFIX)
    @test s1.volume != s0.volume
    @test sum(s1.volume) + s1.vol_removed ≈ sum(s0.volume) + s0.vol_removed rtol = 1e-9
    @test any(!iszero, s1.sgs_mom.xcx) && all(isfinite, s1.sgs_mom.xcx) && all(isfinite, s1.sgs_mom.pdx)
    # the path directions are unit vectors; the crossing points lie on their faces
    @test all(e -> abs(hypot(s1.sgs_mom.pdx[e], s1.sgs_mom.pdy[e]) - 1.0) < 1e-9, eachindex(s1.sgs_mom.pdx))
    @test maximum(e -> hypot(s1.sgs_mom.xcx[e], s1.sgs_mom.xcy[e]) / s1.edges.width[e],
                  eachindex(s1.sgs_mom.xcx)) <= 0.5 + 1e-9
end

if get(ENV, "FLOODA5_TEST_GPU", "") == "1"
    @testset "M11 — crossing: the GPU agrees with the CPU" begin
        gpu = _cuda_backend()
        s1, _ = _m8_run(CPUThreads(); T = 60.0, fix = _XFIX)
        s2, _ = Base.invokelatest(_m8_run, gpu; T = 60.0, fix = _XFIX)
        rel = maximum(abs.(s1.volume .- s2.volume) ./ max.(s1.volume, 1.0))
        @info "SGS advection, crossing: max relative volume difference GPU vs CPU $rel"
        @test rel < 1e-9
    end
end

@testset "M11 — command line: recorded, --rerun and --restart bit for bit, float32; a layout-4 mesh refused" begin
    _run(args) = with_logger(NullLogger()) do
        redirect_stdout(devnull) do
            main(copy(args))
        end
    end
    hyd = joinpath(DIR, "hydro.csv")
    fl = ["--sgs-mom-inflow", "crossing", "--sgs-mom-dt", "area", "--sgs-mom-residence", "on"]
    base = ["--meshload", joinpath(DIR, "m6.parquet"), "--flow-model", "sgs", "--sgs-momentum", "advection",
            "--inflow-point", "0.00135,0.00135,$hyd", "--sim-duration", "600", "--output-interval", "120"]
    o1 = joinpath(DIR, "m11a.h5"); o2 = joinpath(DIR, "m11b.h5"); o3 = joinpath(DIR, "m11c.h5")
    _run([base; fl; "--output"; o1; "--checkpoint-at"; "300"])
    ri = FO.run_info(o1)
    @test ri["options"]["sgs_mom_inflow"] == "crossing" && ri["summary"]["completed"] == true
    @test !all(v -> isequal(FO.read_var(o1, v), FO.read_var(joinpath(DIR, "m10a.h5"), v)), FO.frame_vars(o1))
    _run(["--rerun", o1, "--output", o2])
    @test all(v -> isequal(FO.read_var(o1, v), FO.read_var(o2, v)), FO.frame_vars(o1))
    ck = joinpath(DIR, "m11a_t000300s.ckpt.h5")
    t0 = FO.checkpoint_info(ck)["t"]
    _run(["--restart", ck, "--output", o3])
    after = FO.frame_times(o1) .> t0
    @test count(after) > 0 && FO.frame_times(o3) == FO.frame_times(o1)[after]
    @test all(v -> isequal(FO.read_var(o3, v), FO.read_var(o1, v)[:, after]), FO.frame_vars(o1))
    @test_throws ArgumentError _run(["--restart", ck, "--output", joinpath(DIR, "m11d.h5"),
                                     "--sgs-mom-inflow", "speedcap"])
    # ka-cpu equals the CPU frame for frame; float32 runs and conserves
    o5 = joinpath(DIR, "m11e.h5"); o6 = joinpath(DIR, "m11f.h5")
    _run([base; fl; "--output"; o5; "--backend"; "ka-cpu"])
    @test all(v -> isequal(FO.read_var(o5, v), FO.read_var(o1, v)), FO.frame_vars(o1))
    _run([base; fl; "--output"; o6; "--backend"; "ka-cpu"; "--precision"; "float32"])
    r6 = FO.run_info(o6)
    @test r6["summary"]["completed"] == true
    @test abs(r6["summary"]["conservation_error_m3"]) < 1e-9 * r6["summary"]["vol_added_m3"]
    @test isapprox(sum(FO.read_frame(o6, "volume")), sum(FO.read_frame(o1, "volume")); rtol = 1e-5)
    # a mesh with layout-4 tables: crossing refused, saying how to rebuild; the other options run
    m4 = _quiet(() -> load_mesh_geoparquet(joinpath(DIR, "m6.parquet")))
    @test haskey(m4.array_vars, "sgs_face_X") && m4.static_vars["sgs_layout"][1] == 5.0
    foreach(k -> delete!(m4.array_vars, k), ("sgs_face_X", "sgs_face_tx", "sgs_face_ty"))
    m4.static_vars["sgs_layout"] = fill(4.0, length(m4.cells))
    p4 = joinpath(DIR, "m11_layout4.parquet")
    _quiet(() -> save_mesh_geoparquet(m4, p4))
    b4 = replace(base, joinpath(DIR, "m6.parquet") => p4)
    err = try _run([b4; fl; "--output"; joinpath(DIR, "m11g.h5")]); nothing catch ex; ex end
    @test err isa ArgumentError && occursin("layout 4", err.msg) && occursin("Rebuild", err.msg)
    @test !isfile(joinpath(DIR, "m11g.h5"))
    o8 = joinpath(DIR, "m11h.h5")
    _run([b4; "--sgs-mom-inflow"; "speedcap"; "--sgs-mom-dt"; "area"; "--sgs-mom-residence"; "on"; "--output"; o8])
    @test all(v -> isequal(FO.read_var(o8, v), FO.read_var(joinpath(DIR, "m10a.h5"), v)), FO.frame_vars(o8))
end

@testset "M11 — oblique_channel at 26.565°: crossing within the case's 10 cm check" begin
    # the case's 26.565° channel (cases/registry/oblique_channel.jl), SGS on the 25 m
    # blocks with tables from the pixels, advection with every fix and crossing
    D = joinpath(DIR, "oblique"); mkpath(D)
    for (script, args) in (("oblique_channel_dem.jl", [D, "26.565"]),
                           ("block_dem.jl", [joinpath(D, "dem5.tif"), joinpath(D, "dem25.tif"), "5"]))
        empty!(ARGS); append!(ARGS, args)
        redirect_stdout(devnull) do
            Base.include(Module(), joinpath(@__DIR__, "..", "cases", "scripts", script))
        end
    end
    empty!(ARGS)
    _run(args) = with_logger(NullLogger()) do
        redirect_stdout(devnull) do
            main(copy(args))
        end
    end
    mp = joinpath(D, "m25_sgs_px.parquet")
    _run(["--meshgen-cartesian", joinpath(D, "dem25.tif"), "--dem", joinpath(D, "dem5.tif"), "--meshout", mp,
          "--flow-model", "sgs", "--sgs-sampling", "pixels", "--mesh-only"])
    p = FO.JSON3.read(read(joinpath(D, "params.json"), String), Dict{String,Any})
    θ = Float64(p["angle_deg"])
    out = joinpath(D, "oc.h5")
    _run(["--meshload", mp, "--flow-model", "sgs",
          "--inflow-point", "$(p["inflow_lat"]),$(p["inflow_lon"]),$(joinpath(D, "inflow.csv"))",
          "--manning-n", "0.035", "--sim-duration", "5400", "--dt-max", "2", "--output-interval", "1800",
          "--sgs-momentum", "advection", "--sgs-mom-inflow", "crossing", "--sgs-mom-dt", "area",
          "--sgs-mom-residence", "on", "--output", out])
    mesh = _quiet(() -> load_mesh_geoparquet(mp))
    v = FO.read_frame(out, "volume")
    x = ([c.center_lon for c in mesh.cells] .- Float64(p["lon0"])) .* Float64(p["m_per_deg_lon"])
    y = ([c.center_lat for c in mesh.cells] .- Float64(p["lat0"])) .* Float64(p["m_per_deg_lat"])
    s = x .* cosd(θ) .- y .* sind(θ); n = x .* sind(θ) .+ y .* cosd(θ)
    hn = Float64(p["h_normal"]); S = Float64(p["S"]); Z0 = Float64(p["Z0"])
    err = [wse_from_volume(sgs_table(mesh, i), v[i]) - (Z0 - S * s[i] + hn)
           for i in eachindex(s) if 400 <= s[i] <= 1000 && abs(n[i]) < 12.5 && v[i] > 0]
    @info "oblique_channel 26.565°, crossing (5400 s): mean level − analytic $(sum(err) / length(err)) m"
    @test length(err) > 15
    @test abs(sum(err) / length(err)) < 0.10
end

@testset "M12 — the crossing prototype switch (FLOODA5_SGS_MOM_PROTO): off by default; 3 is speedcap" begin
    # docs/notes/SGS_Crossing_Point_Discussion_2026-12.md: a bit mask read under
    # --sgs-mom-inflow crossing only, absent from the kernels' arguments when 0
    st = _sgs_state(:advection); sm = st.sgs_mom
    withenv("FLOODA5_SGS_MOM_PROTO" => nothing) do
        _sgs_mom_options!(sm; inflow = :crossing)
        @test sm.proto == 0 && isempty(_sgs_mom_proto_args(sm))
    end
    withenv("FLOODA5_SGS_MOM_PROTO" => "5") do
        _quiet(() -> _sgs_mom_options!(sm; inflow = :crossing)); @test sm.proto == 5
        @test keys(_sgs_mom_proto_args(sm)) == (:mom_proto, :Mpx, :Mpy)
        _quiet(() -> _sgs_mom_options!(sm; inflow = :speedcap)); @test sm.proto == 5   # (since M13)
        _sgs_mom_options!(sm; inflow = :projection); @test sm.proto == 0  # crossing and speedcap only
    end
    withenv("FLOODA5_SGS_MOM_PROTO" => "1024") do
        @test_throws ArgumentError _sgs_mom_options!(sm; inflow = :crossing)
    end
    withenv("FLOODA5_SGS_MOM_PROTO" => "256") do               # speedcap only (it uses xcx)
        @test_throws ArgumentError _quiet(() -> _sgs_mom_options!(sm; inflow = :crossing))
    end
    # 3: the 0.23.0 lever arms and speedcap's inflow — speedcap, bit for bit
    s0, t0 = _m8_run(CPUThreads(); T = 300.0, fix = _FIXES)
    s3, t3 = withenv("FLOODA5_SGS_MOM_PROTO" => "3") do
        _quiet(() -> _m8_run(CPUThreads(); T = 300.0, fix = _XFIX))
    end
    @test t3.n_steps == t0.n_steps && s3.volume == s0.volume && s3.edges.flux_Q == s0.edges.flux_Q
    # 4 (one frame): changes the run; ka-cpu = CPU threads
    s4, _ = withenv("FLOODA5_SGS_MOM_PROTO" => "4") do
        _quiet(() -> _m8_run(CPUThreads(); T = 300.0, fix = _XFIX))
    end
    s4k, _ = withenv("FLOODA5_SGS_MOM_PROTO" => "4") do
        _quiet(() -> _m8_run(KACPU; T = 300.0, fix = _XFIX))
    end
    sx, _ = _m8_run(CPUThreads(); T = 300.0, fix = _XFIX)
    @test s4.volume != sx.volume && s4.volume == s4k.volume
    @test sum(s4.volume) + s4.vol_removed ≈ sum(sx.volume) + sx.vol_removed rtol = 1e-9
    # 16 (the critical-flow limit at the still-water level): ka-cpu = CPU threads,
    # mass kept; with the limit off it changes nothing, bit for bit
    p16(be) = withenv("FLOODA5_SGS_MOM_PROTO" => "16") do
        _quiet(() -> _m8_run(be; T = 300.0, fix = _XFIX))
    end
    s16, _ = p16(CPUThreads()); s16k, _ = p16(KACPU)
    @test s16.volume == s16k.volume
    @test sum(s16.volume) + s16.vol_removed ≈ sum(sx.volume) + sx.vol_removed rtol = 1e-9
    crit0 = SGS_CRITICAL[]
    try
        SGS_CRITICAL[] = false
        a, ta = _m8_run(CPUThreads(); T = 300.0, fix = _XFIX); b, tb = p16(CPUThreads())
        @test ta.n_steps == tb.n_steps && a.volume == b.volume && a.edges.flux_Q == b.edges.flux_Q
        c, tc = withenv("FLOODA5_SGS_MOM_PROTO" => "64") do        # 64 likewise
            _quiet(() -> _m8_run(CPUThreads(); T = 300.0, fix = _XFIX))
        end
        @test ta.n_steps == tc.n_steps && a.volume == c.volume && a.edges.flux_Q == c.edges.flux_Q
    finally
        SGS_CRITICAL[] = crit0
    end
    # 32 (the cell velocity capped at its fastest face, not twice it): ka-cpu = CPU
    # threads, mass kept
    p32(be) = withenv("FLOODA5_SGS_MOM_PROTO" => "32") do
        _quiet(() -> _m8_run(be; T = 300.0, fix = _XFIX))
    end
    s32, _ = p32(CPUThreads()); s32k, _ = p32(KACPU)
    @test s32.volume == s32k.volume
    @test sum(s32.volume) + s32.vol_removed ≈ sum(sx.volume) + sx.vol_removed rtol = 1e-9
end

@testset "M13 — the evidence prototypes (128 energy bound, 256 last area, 512 cap when partly wet)" begin
    # docs/notes/SGS_Crossing_Point_Discussion_2026-12.md §11: under speedcap,
    # each conserves mass and runs alike on ka-cpu; 0 is speedcap bit for bit
    s0, t0 = _m8_run(CPUThreads(); T = 300.0, fix = _FIXES)
    z, tz = withenv("FLOODA5_SGS_MOM_PROTO" => "0") do
        _m8_run(CPUThreads(); T = 300.0, fix = _FIXES)
    end
    @test tz.n_steps == t0.n_steps && z.volume == s0.volume && z.edges.flux_Q == s0.edges.flux_Q
    for b in ("128", "256", "512", "896")
        pb(be) = withenv("FLOODA5_SGS_MOM_PROTO" => b) do
            _quiet(() -> _m8_run(be; T = 300.0, fix = _FIXES))
        end
        sb, _ = pb(CPUThreads()); sk, _ = pb(KACPU)
        @test sb.volume == sk.volume
        @test sum(sb.volume) + sb.vol_removed ≈ sum(s0.volume) + s0.vol_removed rtol = 1e-9
    end
    # uniform flow by hand (M1, M2): 128 leaves the balance; 32 caps a uniform
    # velocity that is not along a face normal (the review's F5), 512 does not
    # where the cells are wet
    for (fam, _) in FAMILIES
        st, sm, a = _uniform(MESHFILES[fam], :advection)
        n = length(st.cell_ids); E = st.edges
        in1, _ = _interior(st, sm)
        err(b) = (sm.ubx .= 0.0; sm.uby .= 0.0;
                  foreach(i -> _sgs_mom_perot_k!(i, merge(a, (mom_proto = b,))), 1:n);
                  maximum(i -> hypot(sm.ubx[i] - U0[1], sm.uby[i] - U0[2]), findall(in1)) / hypot(U0...))
        @test err(512) < 2e-3
        e512 = err(512); e32 = err(32)
        @test e32 >= e512 - 1e-12
        fam == "rotcart" && @test e32 > 0.05          # squares at 30° to the flow: 1 − cos 30°
        sm.ubx .= U0[1]; sm.uby .= U0[2]
        a128 = merge(a, (mom_proto = 128,))
        foreach(i -> _sgs_mom_inflow_k!(i, a128, Val(:advection)), 1:n)
        worst = 0.0
        for e in 1:E.n_edges
            (in1[E.cell_i[e]] && in1[E.cell_j[e]]) || continue
            Qn = E.flux_Q[e]; abs(Qn) > 1e-9 || continue
            num, den = _sgs_mom_terms(e, E.cell_i[e], E.cell_j[e], Qn, sm.Astar[e], E.L[e], H0, 1.0,
                                      Val(:advection), a128)
            worst = max(worst, abs(num - den * Qn) / (den * abs(Qn)))
        end
        @test worst < 1e-10
    end
    # 128 by hand: a slow face behind a fast inflow (w > u) with a small momentum
    # volume gains at most Bernoulli's (w² − u²)/(2L*) a second
    st, sm, a = _uniform(MESHFILES["hex"], :advection)
    E = st.edges; n = length(st.cell_ids); in1, _ = _interior(st, sm)
    sm.ubx .= 3 * U0[1]; sm.uby .= 3 * U0[2]               # the upstream cells three times as fast
    st.volume .*= 1e-3                                      # a small momentum volume
    foreach(i -> _sgs_mom_inflow_k!(i, a, Val(:advection)), 1:n)
    winf(e) = (Qn = E.flux_Q[e]; c = Qn > 0.0 ? E.cell_j[e] : E.cell_i[e]; s = Qn > 0.0 ? 1.0 : -1.0;
               -s * (sm.Mx[c] * sm.nx[e] + sm.My[c] * sm.ny[e]) / sm.Phi[c])
    e = findfirst(k -> in1[E.cell_i[k]] && in1[E.cell_j[k]] && abs(E.flux_Q[k]) > 1e-6 &&
                       winf(k) > 1.5 * abs(sm.ustar[k]), 1:E.n_edges)
    @test e !== nothing
    u = abs(sm.ustar[e]); w = winf(e); Qn = E.flux_Q[e]; A = sm.Astar[e]; Ls = E.L[e]; dt = 1e-2
    bern = (w^2 - u^2) / (2 * Ls)
    for b in (0, 128)
        num, den = _sgs_mom_terms(e, E.cell_i[e], E.cell_j[e], Qn, A, Ls, H0, dt, Val(:advection),
                                  merge(a, (mom_proto = b,)))
        du = (abs((Qn + num) / (1 + den)) - abs(Qn)) / A / dt   # the term's acceleration
        b == 0 ? (@test du > 2 * bern) : (@test 0.0 < du <= bern * (1 + 1e-9))
    end
end
