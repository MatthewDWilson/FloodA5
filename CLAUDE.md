# CLAUDE.md — working notes for AI-assisted sessions on FloodA5

This file is read automatically by Claude Code (CLI or VS Code extension) when
it is started in this repository. Keep it short and current.

## What this is
FloodA5: a 2-D local-inertial (Bates et al. 2010) flood model in Julia on the
A5 pentagonal DGGS (plus a Cartesian backend). The core is a flat script,
`FloodModel.jl` (not a package/module), which `include`s `mesh/`,
`surfacewater/`, `boundaryinputs/` and `visualisation/`.

Physics plan of record: `projectinstructions/FloodA5_Review_and_ForwardPlan_2026-10.md`
(work packages WP0–WP7). Branch per work package (CI runs on pushes to `main`
and on pull requests, once per push; a branch without a PR runs on request,
`gh workflow run ci.yml --ref BRANCH` — push a PR branch in few steps, a run is
two jobs of ~80 min); every merged PR bumps the version and is tagged
(`VERSIONING.md`). Status (2026-12-25): 0.29.0 — the default engine is
`--flow-model standard` (SGS opt-in; `swe` a full option). Before: WP0–WP5, the SWE engine, the
Δt-consistent 0.3.0 scheme, CPU/GPU backends, the channel series, output
format 2 (0.4.0). The **consolidation** phase
is complete: reproducible self-describing HDF5 output (0.4.0, below), one
analysis module (0.4.1, `analysis/`), a test-case registry and runner
(0.4.2, `cases/`), HDF5 replay in the GLMakie viewer and static plots
(0.4.3, `visualisation/replay.jl`, `FloodA5Plots`), Jupyter notebooks
(0.4.4, `notebooks/`; commit them stripped: `notebooks/nbtools.jl strip`).
0.6.0: `--precision float32` on the device backends (standard, swe) and the
benchmark suite (`benchmarks/`, `notebooks/05_performance.ipynb`).
0.7.0: SGS conveyance rework (one table per face, connectivity, positivity,
Courant 0.5; `docs/HYDRAULICS.md` §9, §15.13); 5 m Carlisle references
(`carlisle_peak_fine`, GPU). 0.7.1: DGGS mesh families (Phase A).
0.8.0: DEM sampled at pixel centres (was half a pixel off; every case
re-recorded, old values in `cases/expected/v0.7.1/`), SGS critical-flow
limit (`--sgs-critical`), the 5 m SWE run is the Carlisle benchmark
(HYDRAULICS §15.14). SGS = the elevation representation; hydraulic
formulations on it are to be pluggable. 0.8.1: DGGS mesh families
(Phase B): `--meshgen-dggs`, mesh metadata kept into the output, the
benchmarks on eleven mesh families (`docs/TEST_CASES.md` §8). 0.8.2:
notebook 06 (mesh families; §8 = the SGS checkerboard per mesh — re-run it
with `RERUN_SGS = true` after SGS changes; until 0.9.0 SGS checkerboarded
on most of them). 0.8.3: the web globe
viewer rebuilt (`--vis cesium`, `visualisation/cesium_replay.jl`; USER_GUIDE
§6.2, DATA_FORMATS §6; Oxygen dropped, server on HTTP.jl; a bare `--vis` is
Makie). 0.8.4: the same viewer on Giro3D (`--vis giro3d`); both share
`visualisation/viewer-common/` (app, UI, protocol, surface GLSL; engines
are thin adapters); replay is `visualisation/web_replay.jl`. Choosing
between them: docs/GLOBE_VIEWERS.md. 0.8.5: access keys (Cesium ion token,
…) through `io/FloodA5Keys.jl` — environment first, then git-ignored
`keys.json` / `~/.flooda5/keys.json` (template `keys.example.json`); never
print a key's value (use `key_source`). 0.8.6: viewer fixes (offset per
basemap, run colour ranges `/api/ranges`, palettes, cell borders, depth
bias for coarse 3D tiles); the viewer plan (decisions 2026-11-25, Chen et
al. 2019 equations in appendix B):
`projectinstructions/FloodA5_GlobeViewer_Plan_2026-11.md`. 0.8.7 (plan
step 1): Run/About tabs (`/api/run`, `/api/about`), bed colours, brown
flood water palette; variable descriptions in one place, `io/variables.toml`
(`FO.variable_docs`), the display record `FO.run_record` — both also give
the static plots' captions (`caption = false` / `FP.CAPTIONS[]`).
0.8.8 (step 2): time series at cells (right-click → Add to plot; Chart.js,
`viewer-common/js/plot.js`; `/api/series`).
0.8.9 (plan step 3): hazard variables (D·V, Defra HR, ARR H1–H6, Chen et al.
hazard degree) and statistics over the run (maxima, first flooding,
duration) in `analysis/hazard.jl` — pure, included by both FA and the
viewers' server (exports only in FloodA5Analysis.jl); `/api/stats`,
hazard parameters in the query; classed palettes (`viewer-common/js/classes.js`).
0.8.10 (plan step 4): local files read in the browser (h5wasm in a worker,
`viewer-common/js/local/`: a JavaScript port of the replay server's /api and
of `analysis/hazard.jl` — change both together: `test/test_vis_local.jl`
checks them against each other, fixture from `test/vis_local_fixture.jl
--write`); the pages also run without a server (`defaults.json`, `about.json`
— regenerate it after editing `io/variables.toml`: `viewer-common/tools/make_about.jl`).
0.8.12: viewer fixes (parameters per layer, time of maximum depth). 0.8.13:
`/statistics` in the output, gathered by the model (`--stats-interval`,
`--flood-depth`) with `analysis/hazard.jl`'s `StatsAccumulator` — the same
code as the viewers' statistics; keep `run_statistics` a loop over it.
0.8.14: smooth water/bed surfaces (`geometry.js` `cornerIndex` /
`cornerValues`, corner texture; CesiumJS rebuilds its model with a corner
attribute once). 0.8.15: `?file=URL` (files on a web server, read by
range requests: `js/local/rangefile.js`); `palettes.json` is tracked.
0.8.11 (plan step 5, palettes): cmocean and Crameri maps as fixed tables
(`viewer-common/colormaps.json`, from `tools/make_palettes.jl`), user
palettes (OKLab stops, editor, JSON export/import; `js/palettes.js`,
`js/palette-editor.js`) and a group's shared `palettes.json` (`/api/palettes`).
0.9.0: the SGS checkerboard fixed — sources (rain, inflows) enter after the
step's flux update (`--source-order post`, the SGS default; standard and SWE
keep `pre`, bit-identical). Added before, an inflow lifted its cell by
Q·Δt/a just before the faces saw it, and the adaptive Δt and those levels
drove each other (HYDRAULICS §15.15). SGS cases re-recorded (old values in
`cases/expected/v0.8.16/`); SGS is smooth on all eleven families and stores
0.70–0.79 of 5 m SWE — the remaining gap is the hydraulics.
0.9.2 (HYDRAULICS §15.16): SGS tables from the DEM's pixels on a mesh of whole
blocks of them (`--sgs-sampling pixels`, `cases/scripts/block_dem.jl`) — exact
volumes; cases `sgs_pool` (volume right), `oblique_channel` (5 m SWE's
staircase banks cost head on oblique channels), `channel_constriction` (SWE
loses physical head at an opening; standard flow and SGS, local-inertial,
lose none). 5 m **standard flow** is the like-for-like reference for SGS
(second bar in `carlisle_peak_fine`); the 5 m runs move with the grid's
alignment (Nguyen et al. 2025, doi:10.1029/2024WR038919). Next for SGS:
momentum (convective terms / form losses).
0.9.3: viewer smooth playback (frames blended on the GPU, two texture slots;
pacer in `viewer-common/js/interp.js`) and smooth-surface shading from
per-vertex slopes (`geometry.js` `surfaceGradients`; *Shading* box).
0.9.4: boat mode, Giro3D only (the three.js test, plan F1–F2): engines declare
`capabilities`; physics pure in `viewer-common/js/boat-physics.js` (reads the
drawn surface, blend included; never changes the flow), three.js and camera in
`giro3d/js/boat.js`, the CC0 Kenney model in `giro3d/models/`.
0.9.5: basemaps and terrain from `viewer-common/basemaps.json` (+ git-ignored
`basemaps.local.json`; checks in `js/basemaps.js` and `viewer_basemaps.jl`,
`/api/basemaps` puts in keys named `FLOODA5_*` — never values in the files).
0.9.6: the public docs rewritten current-first and multi-mesh; earlier
formulations and the HYDRAULICS §15 record in full in `docs/LEGACY.md`
(convention under "Conventions" below).
0.9.8: code follow-ups to the docs rewrite — `--help` current (SGS defaults,
any mesh family), `run_flood_model` from Julia defaults as the CLI (standard;
Courant 0.5 for SGS), stale docstrings fixed (`EdgeList`: flux > 0 is j → i).
0.10.0 (Paper 1 findings): no fixed length scales in the solver (cells under
1 m² work; `test/test_scale_invariance.jl`), triangle meshes (`tri-right`,
`tri-equi`, `tri-delaunay`; wet fronts on right triangles: `--q-centre-theta 0.95`,
HYDRAULICS §14), the channel cases close the valley upstream. Every case is
re-recorded on the Ryzen 9 9950X3D (old values in `cases/expected/v0.9.9/`);
another machine can differ ~1e-5 relative on long runs. (SGS on rHEALPix
was smooth or checkerboarded by round-off until 0.17.0.)
0.10.1: `--info-steps N` (progress lines every 1000 steps by default).
0.10.2: faster start-up, bit-identical (IGEO7 Alzette init 198 → 28 s; `test/test_startup_equivalence.jl`, `test/state_digest.jl`).
0.11.0: a raster's nodata pixels are dropped from Cartesian meshes (sides facing them start closed, `nodata_sides`); `--keep-nodata` keeps them (LEGACY §G2). Results move only on meshes from rasters with nodata (no case).
0.11.1: `--start-depth FILE` (initial depth from a raster through the conservative raster → cell operator `mesh/RasterCells.jl`; `/initial` in the output, the initial volume in the mass balance).
0.11.2: rain varying in time — `--rainfall-series` (uniform) and `--rainfall-grid` (netCDF, through the raster → cell operator); `--rainfall-units` (depths per interval as LISFLOOD-FP, or rates) and `--rainfall-interp linear|step`; exact integral per step.
0.12.0 (friction): Manning's n per cell from a raster as the area-weighted harmonic mean (Wilson & Atkinson 2007, eq. 5; `--friction-sampling harmonic|centroid`), the harmonic mean of the two cells on every face (`--friction-face harmonic|legacy`; equal n passes through, so uniform-n runs are unchanged), the n used in `/mesh/manning_n`, and the n saved into the mesh at generation.
0.12.1: mesh GeoParquet load and save without JSON (columnar, `mesh/mesh_io.py`; `FLOODA5_MESH_IO=legacy` the old path), bit-identical meshes; Alzette 4.68M cells load 140 → 48 s.
0.12.2: the case runner passes `--info-steps 50` (log-based case metrics were recorded with a line every 50 steps).
0.13.0: one coordinate operation per CRS ↔ WGS 84 for a whole mesh or run (`mesh/CRSOps.jl`, `mesh/crs_ops.py`; `--crs-op pinned|per-point`); recorded in the mesh (`crs_operations`) and the run. Fixes the Alzette seam (PROJ chose per point for an unidentified LUREF CRS: ~150 m off south of 49.44°N); rebuild such meshes.
0.13.1: globe viewers on large meshes (LargeMesh plan stages 0–1): shared/lazy surfaces, typed-array geometry, byte-bounded frame caches (`?cachemb=`, `FLOODA5_VIS_CACHE_MB`), CSR mesh encoding, local files read in slices, bed off above 3M cells; benchmark kit `test/vis_large_fixture.jl`, `tools/bench_geometry.mjs`, `smoke.mjs --mem`.
0.13.2: boat v2 (Giro3D): a rescue RIB built in code (`viewer-common/js/boat-geometry.js`, `giro3d/js/rib.js`; Kenney model removed), water hidden inside the hull, outboard/trim/heel (`boat-effects.js`), wake (`giro3d/js/wake.js`), engine sound off by default (`boat-sound.js`); afloat in SGS sub-grid channels at their own level.
0.13.3: flow particles on both globe viewers (*Flow* box; `viewer-common/js/flow.js`, `flowctl.js`, `<engine>/js/flowlayer.js`): particles moved on the CPU in the current view, white trails in a texture read by the water shader; CesiumJS trail passes use its private renderer API.
0.14.0: LISFLOOD-FP `.bci` edge entries (N/E/S/W ranges) on any mesh — boundary sides facing the direction, in range, on the outer edge (`apply_bci_edge_entries!`); FREE/CLOSED/QFIX/QVAR (q per unit width); results change for `.bci` files with edge entries.
0.14.1: fast start-up stage B — `initialise_flow_model` = `prepare_mesh` (mesh-only `PreparedMesh`, plain arrays; `mesh/prepare/prepared_mesh.jl`) + `assemble_state` (options); frozen `surfacewater/reference_init.jl`, `test/test_prepare_mesh.jl`; bit-identical.
0.14.2: checkpoint/restart step 1 — `_snapshot_state` / `_restore_state!` (all carried state, SGS `face_A` with the `_workspace!`/`_cell_csr!` traps, output schedule, raw statistics), `run_simulation!` `resume`/`checkpoint`/`clock`, `_device_sync_ckpt!`; `test/test_checkpoint.jl`; bit-identical, no file or flag yet.
0.14.3: checkpoint/restart step 2 — the checkpoint file in FO (`io/FloodA5Checkpoint.jl`; `FO.write_checkpoint` / `read_checkpoint` / `checkpoint_info`; CRC32c per dataset, `state_id`, `complete`, atomic rename; `_geometry_id`, `_ckpt_mesh_ref`; DATA_FORMATS §2b); no flags yet.
0.14.4: checkpoint/restart step 3 — `--checkpoint-every DUR` (wall clock; one file overwritten + `kind = end`), `--checkpoint-at T1,…` (a file per time, `<stem>_t<T>s.ckpt.h5`), `--checkpoint-path`; `_CheckpointPlan`; USER_GUIDE §4.6a; off by default, bit-identical.
0.15.0: fast start-up stage C — the prepared mesh in `X.prep.h5` beside a GeoParquet mesh (`io/FloodA5Prep.jl`, `mesh/prepare/prepared_file.jl`; key: mesh sha256, layout, Julia version, cell order, builder digest from a call-graph walk); `--prep auto|off|rebuild`, `--prep-file`; written by meshgen and `--mesh-only`; DATA_FORMATS §8; results unchanged.
0.15.1: the live globe viewer on large meshes (LargeMesh §4) — the address printed once the server can answer (`listen!`, `--open`), frames only with a client and paced by their cost (`wants_frame`, `frame_cost!`, ≤ 5 %), depth and velocity only above 1M cells, partial device sync (`_device_sync_vis!`), a frame budget with a 16-frame floor; bit-identical.
0.15.2 (Paper 1 Phase 2, tests only — no default result changes): mesh-family tests T1–T3 (`test/test_{face_gradient,frozen_isotropy,conservation}_families.jl`, meshes in `test/family_meshes_lib.jl`), reduction to Bates 2010 (`test/bates2010_reference.jl`; flags `--scheme legacy --q-centre-theta 1 --limiter positivity`), planar-front harness (`analysis/front.jl`, `test/planar_front_lib.jl`), graded Voronoi (`mesh_families.py voronoi --dx-fine`), `FA.quality_row`, gauges (`FA.point_cells`), case `ea_test4` (TEST_CASES §9; family meshes via `cases/registry/_mesh_common.jl`).
0.16.0 (⚠ Paper 1 F2): vertex matching — `A5Grid._shared_edge` no longer takes a polygon's closing repeat for a second vertex, and matches copies in neighbouring rounding bins within `_VERTEX_TOL` = 1e-12° (A5 copies differ by ≤ 1.1e-13°); the diamond table merges them the same way (`DiamondFlux._vertex_canon`). Results change only on meshes with such copies (some A5 meshes); `test/test_vertex_match.jl`.
0.16.1: checkpoint/restart step 4 — `--restart CK` continues a run bit for bit (stored argv + overrides, mesh from `/mesh_ref`, identity and option-class checks in `boundaryinputs/restart.jl` `RESTART_OPTION_CLASSES`, `/run/restart`, frames t > t0, event-wide summary, `FA.stitch_restart`); branches later.
0.16.2: checkpoint/restart step 5 — scenario branches (`--restart-mode branch`: numerics warned, scenario and statistics allowed, friction flagged; groups rain/sources/boundaries replaced as a whole, `--restart-clear`, `--restart-stats`); piecewise `vol_added`; changed boundaries zero their ghost momentum (`/boundaries/ghost_bc`); `prepared_mesh_id` in `/mesh_ref`.
0.17.0 (Track S): SGS flow path at the face's flow level (`--sgs-path face|cell|off`; `cell` = the 0.7.0–0.16.x geometry, bit-identical) — a nearly empty pit no longer swings the global Δt; rHEALPix SGS smooth on every perturbed bed, back in the `mesh_families_carlisle` check (HYDRAULICS §15.17). Pinned CRS pipelines evaluated in pure Julia (`mesh/CRSEval.jl`, `--crs-eval julia|proj`): meshes build bit-identically on any CPU. `--dem-perturb E,SEED` for round-off ensembles (`test/diag_sgs_roundoff.jl`). SGS cases and Carlisle re-recorded (old values `cases/expected/v0.14.2/`).
0.17.1: CI runs once per change — pushes to `main` and pull requests (a branch without a PR on request, `gh workflow run ci.yml --ref BRANCH`); no code or results change.
0.18.0: ⚠ `--closed-boundaries` is applied first (the default for every side); `.bci` FREE entries and open `--bc-file` features open sides over it, as in LISFLOOD-FP (LEGACY §U3.5).
0.18.1: fast start-up stage E — a warm run reads the mesh from the prepared file (`/mesh`, `PREP_LAYOUT` 2) into a `MeshData` (`mesh/A5Grid.jl`, flat arrays; `AnyMesh`) and builds no `A5Mesh`; the builder digest skips singletons (`ENV`); bit-identical.
0.19.0 (Track M): SGS momentum, opt-in — `--sgs-momentum none|advection` (default `none`, bit-identical; HYDRAULICS §9.8): convective momentum on SGS faces (momentum form where flow slows, energy form where it speeds up). `channel_constriction` matches Borda (±5 cm); cases `channel_transition`, `channel_jump`, `dam_break_1d`. Carlisle storage 0.85 of 5 m SWE (`none` 0.74), 2.6× the step cost. Open: head lost on channels oblique to the cells (`oblique_channel`, `sgs_strip`), the `channel_jump` chute under `--sgs-path face` (xfail), the GPU port.
0.19.1: viewer offset diagnostics — *From view* (the offset from the cells on screen, camera unmoved), ground-trend plane and tile-detail groups in the log (`viewer-common/js/offset.js`), *Samples CSV*.
0.19.2: local 3D tilesets as basemaps (kind `3dtiles`, `web_replay.jl --tiles NAME=FOLDER`, served at `/tiles/NAME/`; 2 GB tile cache, `?tilesmb=`); offset estimate on a tileset's bare-earth layer and finest tiles (3DGeo-Tiles Alzette: 48.0 m automatic on ≤ 4 m tiles, 47.9 m close up = the pipeline's anchor).
0.19.3: static layers in the globe viewers — Manning's n and the mesh's other per-cell columns as maps under an *Inputs* group (`/api/static/{name}`, layer kind `static`).
0.19.4: flooded buildings on a local 3D tileset with `metadata/features.parquet` — coloured by depth, counts and plots over the run, CSV (`/api/buildings/{tileset}`, `visualisation/viewer_buildings.jl`, `buildings_io.py`); the counts include rain ponded around buildings (no urban drainage in the model yet).
0.19.5: `--start-time` (the date of t = 0: `/run` `start_time`, `FO.start_time`; restart class `:clock`; results unchanged) and the viewers' *Date and sun* box (`viewer-common/js/sun.js`, `simtime.js`).
0.19.6: `/inputs` in the output — the resolved sources, rain and boundaries and the volumes applied per frame (`FO.read_inputs`, derived for older files; checkpoints carry the ledger; bit-identical) — and the viewers' *Inputs* box (`/api/inputs`, `inputsctl.js`).
0.19.7: the layers of a local 3D tileset (3DGeo-Tiles: buildings, vegetation, …) switched on and off in the Basemap box (`viewer-common/js/tilelayers.js`).
0.19.8: the globe viewers' panel sections open and close by their titles, the state kept in the browser (`viewer-common/js/fold.js`).
0.21.0: `--precision float32` for SGS on the device backends (SGS/GPU plan P1) — each cell's tables packed relative to its own datum (its z_min: `_sgs_flat(…; rel = true)`), faces in cell i's datum through `dzji`/`sill_r` (`_sgs_rel_offsets`, helpers `_sgs_sill`/`_sgs_j2i`/`_sgs_i2j`, ghost `_sgs_gsill`/`_sgs_gnb`/`_sgs_gz`); the A5Grid lookups and the SGS flux helpers generic in the float type; positivity totals `pos_out` and rain in Float64 (mass to Float64 round-off); Float64 bit-identical. `--sgs-momentum advection` stays CPU only (P2).
0.22.0: `--sgs-momentum advection` on the device backends, Float64 and Float32 (SGS/GPU plan P2) — the CPU's kernel bodies shared (`surfacewater/sgs_momentum.jl`: passes A0–A2 `_sgs_mom_passes!`, the `:advection` Phase A kernel, the Δt speed `_sgs_mom_speed_k`), generic in the float type and on P1's relative levels; device arrays `_sgs_mom_device_arrays` (boundary sides as flat arrays, `_sgs_mom_side`); ka-cpu Float64 bit-identical to the CPU, CPU results unchanged. An advection checkpoint holds the wet centroids (`wet_cx`, `wet_cy`; its Δt reads them).
0.23.0: SGS momentum fixes, opt-in flags of `advection` on every backend (plan P3) — `--sgs-mom-inflow speedcap` (oblique channels: no projection on sub-grid channel faces), `--sgs-mom-dt area` (Δt face speed from the kernel's flow area; `face_Astar` in checkpoints), `--sgs-mom-residence on|C` (Δt ≤ C·courant·V/min(I,O), films < 5 cm exempt, capped at 2× a cell's own CFL rate `SGS_RES_CAP`); the `channel_jump` chute passes with the last two (`sgs25_adv_fix*`); flags off bit-identical. Also `mass_balance_rel` over applied + initial volume, the mass-balance table aligned, a lone `wet_cx` a `CheckpointError`.
0.23.1: Carlisle on the EA 1 m LiDAR (`carlisle_peak_1m`, `carlisle_peak_1m_sgs`; `cases/registry/carlisle_1m.jl`, TEST_CASES §3a; 1 m reference in Float64), mesh files ≥ 4 GiB saved on Windows, and Float32 standard flow finite at a film of water (`_eta_residual` returns 0 when the fit's det underflows to 0; finite runs bit-identical).
0.24.0: ⚠ the device depth sync (`_depth_std_k!`, `_swe_depth_k!`) takes every cell of positive area, as the CPU (was `>= 1`: cells under 1 m² skipped — the 1 m Carlisle mesh is 0.99616 m²); results change only on meshes under 1 m² (standard on a device, SWE depth output on any backend); `test/test_scale_invariance.jl` D.
0.25.0: ⚠ open sides drain on cells 1 m apart or closer (`_ghost_wse`: L > 0, was > 1 m — the 1 m Carlisle mesh let no water out); ⚠ `--dt-floor none` the default (the 0.1·min(1, ℓ_min) s floor on Δt overrode the CFL step in water deeper than ~5 m on 1 m cells and checkerboarded; `legacy` keeps it, warns and counts floored steps; HYDRAULICS §15.18).
0.25.1: diamond face-gradient vertices numbered by first use in the edge list (`DIAMOND_VERTEX_ORDER[] = :edges`, `mesh/DiamondFlux.jl`; `:sorted` the old key order) — bit-identical, A5 standard step 8–15 % faster; prepared files rebuilt once (builder digest).
0.25.2: `carlisle_peak_1m` expected values recorded (0.25.0 on the RTX PRO 6000; 1 m 10.3 h, 2 m 1.4 h, 5 m SWE 1.2 h) — no code change.
0.28.0: ⚠ the source-aware time step, `--dt-source on` the default (audit WP A): Δt³ ≤ C²·ℓ²·A/(g·Q) for a source whose cell and its face neighbours are dry, C²·ℓ²/(g·r) for rain while a cell it falls on is dry — the step whose own dose keeps the CFL condition (a dry start no longer takes a whole `--dt-max` of the sources; a wet domain's step is unchanged); `strict`: g·Δt²·(h₀ + ρ·Δt) ≤ C²·ℓ² in every source cell (it sets every step of an event: a strong source's cell is emptied by the step that fills it, so h₀ = 0); `off` = before. On the host, depths from the volume (gathered on a device: `SourceDepths`), every flow model and backend, not state (`boundaryinputs/source_dt.jl`, HYDRAULICS §5, `test/test_dt_source.jl`). A new kind of source or rain needs its rate there (`_src_volume`, `rain_rate_max`). No case re-recorded: the cases the bound moves are listed in CHANGELOG 0.26.0 "Results" (their `check` fails until the re-record on the reference machine).
0.28.1: point sources' footprints (WP S, hub #43) — `--source-spread N` (the N nearest cells, by area; inert cells left out) and `--source-area LABEL=GEOJSON` (the cells whose centres lie inside); a warning when a source needs > 1 m of depth at the Froude limit to pass its peak (`boundaryinputs/source_footprint.jl`, USER_GUIDE §4.4); `/inputs` lists such a source once per cell; restart group `sources`, class `:scenario`; default 1 cell, bit-identical. `test/test_source_footprint.jl`.
0.29.0: ⚠ `--source-order mid`, the default for every flow model (WP S, hub #43): rain and point sources enter after the face fluxes and before the positivity limit, as in LISFLOOD-FP 8.3 (`step_standard!`/`step_sgs!`/`_std_step!`/`_sgs_step!` `sources` hook, `_MidSources`; SWE: `step_swe!` `dose` over the sub-steps). Was `pre` (standard, SWE; a strong source's cell emptied every step) and `post` (SGS). `--rerun`/`--restart` pin the recorded `--source-order`, `--dt-floor`, `--dt-source` (`FO._argv_pin_defaults!`). HYDRAULICS §11.3, LEGACY §H11.3; `point_spread_smoke` re-recorded (old `cases/expected/v0.28.1/`); other cases next.
0.27.0: ⚠ audit WPs E+F — E1 a NaN boundary side width takes the mean width; E2 `flood_duration` summed in Float64 (Julia, JS port, checkpoint `dur`); ⚠ E3 point sources' cells nearest with cos(lat) (`_find_nearest_cell`, as `FA.source_cell`; replay: `_coslat_sources`, runs after 0.26.0); ⚠ E4 SWE order-2 `clamp_vol` half per stage; E5 a trailing flag without a value is an error, numeric flags range-checked (`_flag_number`); E6 inflow hydrographs with negative Q or times out of order refused (`check_hydrograph`); ⚠ F1 frames and `--stats-interval` on the multiples of the interval (`_interval_due`; were drifting late). Final states bit-identical where no source cell moves.
0.26.0: ⚠ Float32 mass conservation in standard flow and SWE (audit WP D): positivity and η-filter limiter totals in Float64 with `_pos_margin` (as SGS), rain areas and gridded rates in Float64 on the device; Float64 bit-identical (fingerprints, digests); Float32 standard flow, and SWE with rain, change at round-off; `test_precision.jl` holds every flow model to 1e-12.
0.20.3: OpenStreetMap buildings fixes — a download only with the viewer's header `X-FloodA5: 1` (`osm_fetch_allowed`; a link on another site starts nothing), one job at a time (kept, told to stop, over a new mesh), kept per `wet` (live runs: found while frames arrive; the viewer reads the depths again as frames arrive, by time — `fetch=update`, cache only), splits only on Overpass timeouts, ≤ 40 requests and 30 min a job, `wet` ≥ 0.001, cache entries renamed into place (Windows), unreadable or malformed cache entries downloaded again, absurd height tags ignored, CSV cells guarded against formulas (`buildings.js` `csvText`).
0.20.2: OpenStreetMap buildings for *Flooded buildings* over basemaps without their own (experimental): fetched from Overpass only on request (`/api/osm-buildings`, `visualisation/viewer_osm.jl`; cache `~/.flooda5/cache/osm/`, generic User-Agent), matched as a tileset's buildings, drawn extruded (`viewer-common/js/osm-buildings.js`, `<engine>/js/osmbuildings.js`).
0.20.1: the globe viewers' feature popup — a left click on a feature of a local 3D tileset shows its metadata (`viewer-common/js/featureinfo.js`, pure; `featurepopup.js`; engines `pickFeature(x, y)` with `capabilities.featureInfo`).
0.20.0: ⚠ no rain on inert cells (NaN bed: DGGS cells beyond the DEM, `--keep-nodata`) — every kind of rain falls on `rain_cell_area(state, sgs)` (`boundaryinputs/rainfall.jl`; `cell_inert`, the `--start-depth` criterion), and vol_added, `/inputs` and checkpoints count only those cells; on meshes without inert cells it is `state.cell_area` itself (bit-identical). The globe viewers show cells without a bed dry (`web_replay.jl` `no_bed_mask!`, `no_bed_cells` in `/api/info`): runs before 0.20.0 rained on them.
Next and open findings: `projectinstructions/PROJECT_STATE.md`
"Pending Work → Current plan". Physics results: `docs/HYDRAULICS.md` §15
(§15.11 the 0.3.0 defaults, §15.12 channel series, §15.13–15.17 SGS). SGS meshes
built before 0.8.0 (table layout < 4) are refused until rebuilt. Edge orientation (`cell_i < cell_j`)
is not geometric on A5: never combine stored edge fluxes of different edges
without `_orient_collinear!`-style signs.

## Running things
- Always run from the repo root with `--project=.` (full stack) or
  `--project=ci` (minimal headless stack, fast to load).
- Set `FLOODA5_NO_VIS=1` for anything that doesn't need a visualiser — it
  stubs GLMakie and cuts load time substantially. The globe viewers' server
  (`--vis cesium|giro3d`, plain HTTP.jl) still works; viewer JS tests: `cd
  visualisation/viewer-common && node --test test/*.test.js`, browser check
  (both engines): `visualisation/viewer-common/tools/smoke.mjs`.
- Unit/regression suite (same as CI):
  `bash ci/run_tests.sh .`  (Git Bash) — or run single files:
  `julia --project=. test/test_wp0_regressions.jl`
- Thread determinism: `julia --project=. -t 1 test/check_determinism.jl` vs `-t 4`;
  compare the `FINGERPRINT` lines.
- Step benchmark: `julia --project=. -t 8 test/benchmark_baseline.jl`; CPU/GPU,
  Float64/Float32 and whole runs, per machine: `julia --project=. benchmarks/run.jl`
  (results in `benchmarks/results/<machine>.json`, committed).
- Kernel bodies (`surfacewater/kernels.jl`, `*_device.jl`, `swe_reference.jl`)
  are generic in the float type: write literals inside `@fp T …`, never form
  z + h except through the level helpers (`_edge_levels`, `_swe_face_z`, …),
  and keep volume sums in `eltype(volume)` (`surfacewater/precision.jl`).
  A limiter that scales a cell's outflows takes their total in the volume's
  type and multiplies its factor by `_pos_margin` (× 1 in Float64), or
  Float32 rounding reaches the update's clamp at zero and makes water.
  Float64 results must stay bit-identical; Float32: `test/test_precision.jl`
  (mass to 1e-12 for every flow model).
  Performance changes must keep results bit-identical unless stated: compare
  determinism fingerprints and Carlisle outputs frame by frame against `main`
  (use `--cell-order file`; spatial order changes round-off, and the standard
  solver amplifies it — HYDRAULICS.md §15.5). `surfacewater/reference_steps.jl`
  is frozen: the live steps must match it (`test/test_wp4_stage2.jl`).
  Phase A skips edges via the active set (`_active_edges!`): any new state an
  edge kernel reads must be covered by the skip condition there (an edge may
  be skipped only if visiting it would change nothing).
  Any new state that carries from one step to the next (a new solver array,
  a running sum, workspace contents a later step reads, output/statistics
  position) goes into `_snapshot_state` / `_restore_state!` (and, on a device,
  `_device_sync_ckpt!`); `test/test_checkpoint.jl` checks the round trip.
  `--restart` (`boundaryinputs/restart.jl`) is a normal set-up from the
  checkpoint run's command line (`FO.restart_argv`) with the restored state:
  a new resolved option goes into `RESTART_OPTION_CLASSES` (unclassified =
  refused; `test/test_restart.jl` checks the table covers every option), a new
  flag that only generates the mesh or writes output into `FO._DROP_FLAGS`, and
  a new set-up step that would change the state at t = 0 must be skipped on a
  restart (as `--start-depth` is). A restarted output's frames are t > t0 only;
  its `/summary` volumes and steps are the event's. A new rain, point-source or
  boundary flag goes into its group in `FO.RESTART_FLAG_GROUPS` (a branch
  replaces a group as a whole); set-up that is not state but matters to a
  branch (as the ghost edges' boundary conditions) is recorded in the
  checkpoint outside `state_id`.
- Prepared mesh (`X.prep.h5` beside `X.parquet`; `io/FloodA5Prep.jl`,
  `mesh/prepare/prepared_file.jl`, DATA_FORMATS §8): runs read it when its
  key matches — the mesh file's SHA-256, `PREP_LAYOUT`, Julia, the cell
  order and the *builder digest*, the source of every code-base function
  reached from `prepare_mesh` (and the record functions) through lowered
  code. Code that produces prepared data but is reached otherwise (a method
  added to a Base/package function, a function held in a global, Python)
  escapes the digest: an edit to it leaves stale files valid. Keep builder
  code in the code base's own functions called from `prepare_mesh`; if that
  is impossible, bump `PREP_LAYOUT` with the change. A new `PreparedMesh`
  field needs nothing else (stored by name; T1 in `test/test_prepare_mesh.jl`
  round-trips it) if `_put!` can store its type. `--no-prep` is the
  reference path; file behaviour is tested in `test/test_prepared_file.jl`.
- Full simulations: `julia --project=. --threads auto FloodModel.jl --help`.
  Mesh *generation* (`--meshgen`) should use `--threads 1` (PyCall/GDAL hazard).
- Large data lives in `test/carlisle`, `test/planar_embankment`, `test/square`
  (git-ignored: `*.h5`, `*.parquet`, `*.tif`). Don't commit outputs; experiment
  runs go in `test/wp1_runs/` (git-ignored). Run matrices: `test/run_jobs.sh`.
- Test cases: `julia --project=. cases/run.jl list|show|run|check CASE`
  (`docs/TEST_CASES.md`). Cases generate their own inputs in
  `test/case_runs/<case>/`; never share a derived input (DEM, mesh) between
  cases. After a code change that can move results, run the affected cases
  with `--fresh` and `check`; re-record expected values (`baseline`) only for
  a deliberate change, and say so in the CHANGELOG. Old run scripts are in
  `test/archive/` and rely on pre-0.3.0 defaults.
- Python: FloodA5 uses PyCall's Python (Julia's Conda.jl Python,
  `~/.julia/conda/3`), not other conda envs; it needs conda's `Library\bin` on
  PATH, so call it from Julia rather than straight from Git Bash. pya5 is 1.x
  locally; meshes carry an ID scheme (`a5-v0`/`a5-v1`) and old ones are refused —
  migrate with `julia setup.jl --migrate-meshes`. To test against another pya5
  without touching that env, put a venv's `site-packages` first on `PYTHONPATH`.
- Long runs / parallel work: use `git worktree` so code edits can't change jobs
  that have not started yet. Case runs made in one worktree are reused from
  another (the runner maps repository paths); the runner does not see code
  changes — rerun with `--fresh` (or a notebook's rerun flag) after them.
  On Windows, stopping a background shell can leave its `julia.exe`/`xargs`
  children running — check and stop them explicitly.

## Julia gotchas that have bitten this project
1. `@printf` needs a literal format string — no `"a" * "b"`; put dynamic text
   in a separate `println`.
2. Never write `\"` inside a `$(...)` interpolation — it is a ParseError for
   the whole file.
3. `FlowState` / `EdgeList` positional constructors are called from many test
   fixtures. When adding a field: append it last and add a backward-compatible
   outer constructor (see `FlowState.max_neighbours`). Check every call site's
   argument count.
4. Don't read `N_SIDES` in production code — use `state.max_neighbours`.
5. Threaded loops (`Threads.@threads`) must only write per-iteration slots and
   must not read arrays that the same loop writes (see the WP0 Q-centring race).
   A closure must not capture a local that is assigned only in one branch
   (it gets boxed and every access becomes type-unstable — bind it first).
   Step loops use Polyester `@batch per=core` (never plain `@batch`: it spins
   on all logical cores); functions called inside must take `AbstractVector`.
6. Use `x isa SomeType`, not `x == SomeType`, for type tests.
7. Non-A5 polygon meshes have mixed valence: don't infer "boundary cell" from
   neighbour count vs the maximum (use unshared polygon sides), and don't use
   fixed 1 m geometric guards.

## Output files (format 2, since 0.4.0)
- The HDF5 format lives in `io/FloodA5Output.jl` (`FO` in `FloodModel.jl`):
  read output only through `FO.read_frame` / `read_var` / `read_series` /
  `frame_times` / `run_info` (they also read ≤ 0.3.x files), never by
  dataset path. Layout: `docs/DATA_FORMATS.md` §2.
- Each output records its run (argv, resolved options, git, inputs, the mesh)
  and `--rerun out.h5` must reproduce it bit for bit
  (`test/test_output_format.jl`). A new CLI flag that reads a file must be
  added to `_run_inputs` (FloodModel.jl); a new mesh-generation flag to
  `FO._DROP_FLAGS`; a new boolean flag to `FO._BOOL_FLAGS`.
- Experiment provenance: the command is in the file (`FO.run_info(p)["argv"]`),
  so a run's `.h5` is enough to report it.
- Analysis goes in `analysis/` (`FloodA5Analysis`, `FA`; tests in
  `test/analysis/`, run by `test/test_analysis.jl`): pure Julia, never
  include `FloodModel.jl` there. New metrics belong in the module, as pure
  functions of arrays plus a `Run`-level wrapper; scripts in `test/` should
  stay thin CLI wrappers over it.

## Conventions
- Physics changes: keep the old behaviour behind a flag until validated; update
  `CHANGELOG.md` `[Unreleased]`, and mark result-changing fixes with ⚠.
- Every behaviour change needs a test in `test/` that CI runs (`ci/run_tests.sh`).
  A new `test/test_*.jl` goes into its `TESTS`, or into `NOT_IN_CI` with the
  reason (a script over hand-made runs); the runner fails on a file in neither.
- Report numbers with the run command that produced them; compare at matched
  simulation times.
- Public docs (README, `docs/*.md`) describe the current version only; FloodA5
  is presented as a multi-mesh model (A5 is one family). When a formulation,
  default or layout is superseded, move its full description to
  `docs/LEGACY.md` under an ID with its document's letter (H HYDRAULICS,
  M METHODS, G MESHES, Q A5_QUIRKS, U USER_GUIDE, A ARCHITECTURE, T TEST_CASES,
  D DATA_FORMATS, V GLOBE_VIEWERS, R README; e.g. §H15.4), keep one line with
  its versions and `LEGACY.md §…` in the document, and keep cited section
  numbers stable (code cites e.g. HYDRAULICS §15.12, TEST_CASES §2c).
- Notation in the docs is GitHub math (0.9.9): inline `` $`…`$ `` (never bare
  `$…$`), display ```` ```math ```` blocks (never `$$`), `\lvert x \rvert` for
  absolute values (a `|` inside math splits table cells), no math in headings;
  code, flags and units stay as text. Check a file with GitHub's renderer
  (`gh api markdown -f mode=gfm -F text=@FILE`: no `` $` `` left in the HTML).
