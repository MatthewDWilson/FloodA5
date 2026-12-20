# cases/registry/carlisle_1m.jl — Carlisle on the Environment Agency's 1 m
# LiDAR (docs/TEST_CASES.md §3a): the `carlisle_peak` event (55.5 h, river
# inflow only) on 1 m and 2 m Cartesian grids (the fine references, GPU) and
# SGS with tables from the 1 m pixels on 5, 10 and 20 m cells against
# cell-mean standard flow on the same cells (the large-mesh benchmark for GPU
# and SGS testing; decided 2026-12-21).
#
# DEM. `test/carlisle/ea_dtm_1m/` holds the EA LIDAR Composite DTM 2022 at 1 m
# (four OS 5 km tiles, all from the National LIDAR Programme flight of
# Feb–Mar 2020 here; Open Government Licence; README there) and their mosaic
# with a ~500 m margin. Each case cuts its own 1 m DEM from it on the 5 m
# DEM's grid, 5 m wider to the east (338495–343255 × 554700–557760 m BNG:
# 4760 × 3060 pixels, whole 2, 5, 10 and 20 m blocks) in the 5 m DEM's CRS.
# The DTM has the Eden's water surface of 2020 in its channel, ~2 m above the
# bed burnt into `Carlisle_LiDAR_5m_mean.tif` (the rest agrees to a few cm):
# `burn_channels.jl` lowers each 1 m pixel of the 5 m cells of the Eden
# channel (with the mouths of the Caldew and Petteril) by its cell's
# difference, so that the 1 m DEM's 5 m block means equal the 5 m DEM there
# and the two DEMs carry the same channel (0.86 Mm³ below the DTM).
# The data are not in the repository: `cases/scripts/fetch_ea_dtm.py` fetches
# them (test/carlisle/ea_dtm_1m/README.md). `FLOODA5_EA_DTM_1M` points to the
# mosaic elsewhere (e.g. the main checkout's, from a `git worktree`).

const _C1M_DTM = get(ENV, "FLOODA5_EA_DTM_1M", "$_CARL/ea_dtm_1m/Carlisle_EA_DTM_1m_2022.tif")
const _C1M_BOX = ["338495", "554700", "343255", "557760"]
const _C1M_SIZES = (5, 10, 20)                       # SGS / cell-mean cell sizes (m)
# Output every 1.5 h (frames at 49.5, 52.5 and 55.5 h; a 1 m frame is up to 0.7 GB,
# less where dry: frames are compressed; the cell polygons and statistics ~2.6 GB)
# for the fine references; every 30 min for the coarse runs, as carlisle_peak.
# The K m references take the inflows over the area they enter on the 5 m grid:
# each point inflow is spread over the K m cells that overlap the 5 m DEM pixel
# holding it, by overlap (`spread_inflows.jl`; 25 cells at 1 m, 9 at 2 m), from
# the BNG copy of the .bci (`--bc-epsg 27700`). In one 1 m cell the Eden's inflow
# (100 m³/s at t = 0, 1273 at the peak) leaves through 4 m of faces: its depth
# swings by metres from step to step and Float32 standard flow goes to NaN from
# there within 100 s (Float64 lasted the 40 s tried; 2026-12-21). With the
# inflows spread, Float32 standard flow at 1 m still goes to NaN between t = 340
# and 500 s (RTX PRO 6000 pilot, 2026-12-21; Float64 and 2 m Float32 stay
# finite), so the 1 m reference runs in Float64 (14.8 GB of GPU memory).
# --dt-max 0.25·K s: on the dry domain the first step is --dt-max long (10 s of
# the inflows at once); 0.25·K s binds only while the deepest wet cell is under
# ~0.8 m (Courant 0.7), i.e. on that first step.
_c1m_inflows(K) = Prep("inflows$(K)m", :julia, ["{repo}/cases/scripts/spread_inflows.jl", "$_CARL/carlisle.bci",
                                               "{case}/carlisle_inflows_$(K)m.bci", string(K), "338495", "554700"];
                       outputs = ["{case}/carlisle_inflows_$(K)m.bci", "{case}/carlisle_inflows_$(K)m.bdy"])
function _c1m_run_fine(K)
    a = copy(_CARL_PEAK_RUN)
    a[findfirst(==("--inflow-bci"), a) + 1] = "{case}/carlisle_inflows_$(K)m.bci"
    a[findfirst(==("--output-interval"), a) + 1] = "5400"
    a[findfirst(==("--dt-max"), a) + 1] = string(0.25 * K)
    return vcat(a, ["--bc-epsg", "27700"])
end
const _C1M_CKPT = ["--checkpoint-at", string(Int(_CARL_PEAK_WINDOW[1]))]   # 49.5 h: GPU timing windows restart here
# A GPU run copies its state to the host for each log line, here every 50 steps
# (the runner's, as every case; a few per cent at 1 m): a timing window restarted
# from the checkpoint can pass `--info-steps 1000`. The outputs keep the cell
# polygons and the mesh file's checksum, not a copy of the mesh (1.2 GB at 1 m;
# 4.1 GB for the 5 m SGS tables); the analysis reads the SGS tables from the mesh
# file (`FA.sgs_tables`).
_c1m_gpu(prec) = ["--backend", "gpu", "--precision", prec, "--embed-mesh", "geometry"]

"The 1 m DEM of a case (DTM cut, channels burnt) and its block means (K m), in `{case}`."
function _c1m_dem_preps()
    dtm, dem = "{case}/carlisle_dtm1m_2022.tif", "{case}/carlisle_dem1m.tif"
    p = [Prep("dtm1m", :julia, vcat(["{repo}/cases/scripts/mosaic_dem.jl", dtm], _C1M_BOX,
                                    ["--crs-from", "$_CARL/Carlisle_LiDAR_5m_mean.tif", _C1M_DTM]);
              outputs = [dtm]),
         Prep("dem1m", :julia, ["{repo}/cases/scripts/burn_channels.jl", dtm,
                                "$_CARL/Carlisle_LiDAR_5m_mean.tif", dem, "0.25", "1000"];
              outputs = [dem])]
    return p, dem
end
_c1m_block(K) = Prep("dem$(K)m", :julia, ["{repo}/cases/scripts/block_dem.jl", "{case}/carlisle_dem1m.tif",
                                          "{case}/carlisle_dem$(K)m.tif", string(K)];
                     outputs = ["{case}/carlisle_dem$(K)m.tif"])
"Cartesian mesh on the K m block means: cell-mean (`sgs = false`) or SGS from the 1 m pixels."
function _c1m_mesh(K; sgs = false)
    out = "{case}/carlisle_cart$(K)$(sgs ? "_sgs" : "").parquet"
    src = K == 1 ? "{case}/carlisle_dem1m.tif" : "{case}/carlisle_dem$(K)m.tif"
    args = sgs ? ["--meshgen-cartesian", src, "--dem", "{case}/carlisle_dem1m.tif", "--meshout", out,
                  "--flow-model", "sgs", "--sgs-sampling", "pixels", "--mesh-only"] :
                 ["--meshgen-cartesian", src, "--meshout", out, "--flow-model", "standard", "--mesh-only"]
    return Prep("cart$(K)$(sgs ? "_sgs" : "")", :floodmodel, args; outputs = [out]), out
end

# A run of another case, read as a reference: it must have completed (a run
# made from another checkout, whose `{repo}` paths differ, is accepted with a
# warning); it is only read, never re-run from here.
function _c1m_ref_run(c, j)
    st = job_status(c, j)
    st === :done && return job_output(c, j)
    if st === :changed && get(get(FO.run_info(job_output(c, j)), "summary", Dict()), "completed", false) == true
        @warn "$(c.name)/$(j.name) was made with another command line (another checkout?); using it as the reference"
        return job_output(c, j)
    end
    error("$(c.name)/$(j.name) is not complete ($st) — run that case first")
end

const _C1M_TIMES = (("w0", _CARL_PEAK_WINDOW[1]), ("wmid", sum(_CARL_PEAK_WINDOW) / 2), ("w1", _CARL_PEAK_WINDOW[2]))

"""
Each run (`runs`: name → run, `tables`: name → SGS tables or nothing) against
the fine runs `refs` (tag → run) aggregated onto its cells
(`FA.compare_to_fine`) at 49.5, 52.5 and 55.5 h: storage ratio, median and
rms water-level difference where both are at least half wet, CSI at 0.1 m
(`<tag>_<metric>_<w0|wmid|w1>`); also each run's storage, area wetter than
0.1 m (SGS: from its tables), cell size and count. `times`: (tag, t) pairs. The
owner map of a Cartesian mesh of cell size L uses buckets of 2L.
"""
function _c1m_compare(runs, tables, refs; times = _C1M_TIMES)
    out = Dict{String,Dict{String,Float64}}()
    for (name, r) in runs
        L = sqrt(sum(r.mesh.area) / length(r.mesh.area))
        d = Dict{String,Float64}("t_end" => r.t[end], "cell_size_m" => L, "n_cells" => length(r.mesh.area))
        tab = get(tables, name, nothing)
        for (tag, t) in times
            k = FA.frame_at(r, t; tol = _CARL_PEAK_TOL)
            d["storage_$(tag)_m3"] = FA.stored_volume(r, k)
            fr = FA.wetted_fraction(r, k; wet = 0.1, tables = tab)
            d["wet_area_0p1_$(tag)_km2"] = sum(r.mesh.area[i] * fr[i] for i in eachindex(fr) if isfinite(fr[i]); init = 0.0) / 1e6
        end
        for (fname, f) in refs
            f === r && continue
            owner = FA.assign_to_cells(f.mesh, r.mesh; bucket = 2L)
            for (tag, t) in times
                c = FA.compare_to_fine(f, r, t; tol = _CARL_PEAK_TOL, owner, tables = tab)
                d["$(fname)_storage_ratio_$tag"] = c.storage_ratio
                d["$(fname)_level_median_$tag"] = c.level_median
                d["$(fname)_level_rms_$tag"] = c.level_rms
                d["$(fname)_csi_$tag"] = c.csi
            end
        end
        out[name] = d
    end
    return out
end

const _C1M_MASS = Check("mass conserved (|conservation error| < 1e-6 of the volume applied)",
                        m -> all(d["mass_balance_rel"] < 1e-6 for (_, d) in m if haskey(d, "mass_balance_rel"));
                        detail = m -> _carl_list(m, "mass_balance_rel", sort([k for (k, d) in m if haskey(d, "mass_balance_rel")])))
# the inputs are the hydrograph integral (157.63 Mm³); the step-start evaluation of the
# rates is first order, ∝ Δt (carlisle_peak: < 1e-5; mesh_families_carlisle: < 2e-5)
const _C1M_INPUT = Check("volume added = the hydrographs' integral (|input error| < 2e-5)",
                         m -> all(abs(d["input_error_rel"]) < 2e-5 for (_, d) in m if haskey(d, "input_error_rel"));
                         detail = m -> _carl_list(m, "input_error_rel", sort([k for (k, d) in m if haskey(d, "input_error_rel")])))

# ── carlisle_peak_1m: the 1 m and 2 m references (GPU) ──────────────────────
let
    p, dem = _c1m_dem_preps()
    m1p, m1 = _c1m_mesh(1); m2p, m2 = _c1m_mesh(2); m5p, m5 = _c1m_mesh(5)
    prep = vcat(p, [_c1m_block(2), _c1m_block(5), m1p, m2p, m5p, _c1m_inflows(1), _c1m_inflows(2)])
    register!(Case(
        name = "carlisle_peak_1m", tier = :full,
        title = "Carlisle to the Eden peak on the EA 1 m LiDAR: standard flow at 1 m and 2 m, SWE at 5 m (GPU)",
        doc = "docs/TEST_CASES.md §3a",
        description = """
        The `carlisle_peak` event (55.5 h, the three inflow hydrographs, no
        rain, open boundaries, river initially dry) on the Environment
        Agency LIDAR Composite DTM 2022 at 1 m (the 5 m DEM's Eden channel
        burnt in; §3a): standard flow on the 1 m pixels (14 565 600 cells)
        and on 2 m block means (3 641 400 cells), both Float64, and SWE on
        5 m block means (582 624 cells, Float32) — the SWE counterpart of
        `carlisle_peak_fine` on the new DEM. On the 1 m and 2 m grids each
        inflow enters over the 5 m pixel that holds it, as on the 5 m grid
        (25 and 9 cells), and `--dt-max` is 0.25 and 0.5 s, which caps only
        the first, dry step (§3a). Output every 1.5 h; the 1 m and
        2 m runs write a checkpoint at 49.5 h, from which GPU timing windows
        restart (`--restart … --sim-duration`). The 2 m and 5 m runs are
        compared with the 1 m run on their own cells at 49.5, 52.5 and 55.5 h.
        Needs a CUDA GPU with ≥ 16 GB (the 1 m run holds 14.8 GB); estimated
        ~7 h (1 m) and ~2 h (2 m) on an RTX PRO 6000 Blackwell, ~3 days (1 m)
        and ~10 h (2 m) on an RTX 4000 SFF Ada; ~4 h (5 m SWE). Mesh
        preparation ~1 h. Float32 standard flow goes to NaN at 1 m (§3a).""",
        prep = prep,
        jobs = [Job("cart1_li", vcat(["--meshload", m1, "--flow-model", "standard"], _c1m_run_fine(1), _C1M_CKPT, _c1m_gpu("float64"));
                    threads = 2, mesh = "cart1", solver = "li"),
                Job("cart2_li", vcat(["--meshload", m2, "--flow-model", "standard"], _c1m_run_fine(2), _C1M_CKPT, _c1m_gpu("float64"));
                    threads = 2, mesh = "cart2", solver = "li"),
                Job("cart5_swe", vcat(["--meshload", m5, "--flow-model", "swe"], _CARL_PEAK_RUN, _c1m_gpu("float32"));
                    threads = 2, mesh = "cart5", solver = "swe")],
        analyse = ctx -> _c1m_compare(ctx.runs, Dict{String,Any}(), Dict("li1" => ctx.runs["cart1_li"])),
        checks = [_C1M_MASS, _C1M_INPUT],
        rtol = Dict("*" => 1e-6), atol = Dict("*" => 1e-9),
    ))
end

# ── carlisle_peak_1m_sgs: SGS from the 1 m pixels at 5, 10, 20 m ───────────
let
    p, dem = _c1m_dem_preps()
    prep = copy(p); jobs = Job[]
    for K in _C1M_SIZES
        push!(prep, _c1m_block(K))
        lp, lm = _c1m_mesh(K); sp, sm = _c1m_mesh(K; sgs = true)
        push!(prep, lp, sp)
        push!(jobs, Job("cart$(K)_li", vcat(["--meshload", lm, "--flow-model", "standard"], _CARL_PEAK_RUN, _c1m_gpu("float64"));
                        threads = 2, mesh = "cart$K", solver = "li"))
        push!(jobs, Job("cart$(K)_sgs", vcat(["--meshload", sm, "--flow-model", "sgs"], _CARL_PEAK_RUN, _c1m_gpu("float64"));
                        threads = 2, mesh = "cart$K", solver = "sgs"))
        push!(jobs, Job("cart$(K)_sgs_adv", vcat(["--meshload", sm, "--flow-model", "sgs", "--sgs-momentum", "advection"],
                                                 _CARL_PEAK_RUN, _c1m_gpu("float64"));
                        threads = 2, mesh = "cart$K", solver = "sgs", momentum = "advection"))
    end
    # every run against carlisle_peak_1m's 1 m and 2 m standard-flow runs and its 5 m SWE run
    function _c1m_sgs_metrics(ctx)
        ref = case("carlisle_peak_1m")
        refs = Dict{String,Any}()
        for (tag, job) in (("li1", "cart1_li"), ("li2", "cart2_li"), ("swe5", "cart5_swe"))
            refs[tag] = FA.load_run(_c1m_ref_run(ref, only(filter(x -> x.name == job, ref.jobs))))
        end
        tables = Dict{String,Any}(n => FA.sgs_tables(ctx.runs[n]) for (n, j) in ctx.jobs if get(j.tags, :solver, "") == "sgs")
        return _c1m_compare(ctx.runs, tables, refs)
    end
    register!(Case(
        name = "carlisle_peak_1m_sgs", tier = :full,
        title = "Carlisle to the Eden peak: SGS from the EA 1 m pixels at 5, 10, 20 m against the 1 m reference (GPU)",
        doc = "docs/TEST_CASES.md §3a",
        description = """
        The `carlisle_peak` event (55.5 h, river inflow only) on Cartesian
        grids of whole blocks of the 1 m DEM of `carlisle_peak_1m` (§3a) at 5,
        10 and 20 m (582 624, 145 656 and 36 414 cells): SGS with tables from
        the 1 m pixels (`--sgs-sampling pixels`: each cell stores exactly what
        its pixels store), without and with `--sgs-momentum advection`, and
        cell-mean standard flow on the block means — the SGS bar at three
        cell sizes. Each run is compared with the 1 m and 2 m standard-flow
        runs and the 5 m SWE run of `carlisle_peak_1m` (run that first) on its
        own cells at 49.5, 52.5 and 55.5 h: storage ratio, median and rms
        water-level difference, CSI at 0.1 m (`li1_*`, `li2_*`, `swe5_*`).
        GPU, Float64 (runs of 0.5–4 h each, estimated). Mesh and table
        preparation ~1 h.""",
        prep = prep, jobs = jobs,
        analyse = _c1m_sgs_metrics,
        checks = [_C1M_MASS, _C1M_INPUT],
        rtol = Dict("*" => 1e-6), atol = Dict("*" => 1e-9),
    ))
end
