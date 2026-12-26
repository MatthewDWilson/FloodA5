# FloodA5 — Architecture

This document is for developers who want to understand how FloodA5 is
structured, where to find things, and how to extend it. It describes the code
as of version 0.9.8. For the equations see [METHODS.md](METHODS.md) and
[HYDRAULICS.md](HYDRAULICS.md); for running the model see
[USER_GUIDE.md](USER_GUIDE.md); for the mesh contract see
[MESHES.md](MESHES.md); for file layouts see [DATA_FORMATS.md](DATA_FORMATS.md).
Earlier designs are summarised in the History table at the end, with the full
text in `LEGACY.md` §A.

---

## 1. Overview

FloodA5 is a Julia application. `FloodModel.jl` is a flat script, not a
package: it `include`s the mesh layer (`mesh/`), the solvers
(`surfacewater/`), the sources and boundary conditions (`boundaryinputs/`),
the output format (`io/`) and the visualisers (`visualisation/`), and is run
directly (`julia --project=. FloodModel.jl …`) or included by tests and scripts
with `ENV["FLOODMODEL_INCLUDE_ONLY"] = "1"` (definitions only, no `main()`).
The analysis module, the test-case registry, the static plots and the web
replay are separate modules that read output files and never include
`FloodModel.jl`.

Python is used for mesh generation only (and for A5 cell queries): A5 meshes
come from pya5, the DGGS families from h3 and DGGAL, the planar families from
shapely/geopandas. FloodA5 always uses PyCall's Python (Julia's Conda.jl
Python). `mesh/A5Grid.jl` imports pya5 when it loads, so pya5 must be
importable for any run, whatever the mesh family.

### 1.1 Repository map

| Path | What it holds |
|---|---|
| `FloodModel.jl` | Entry point: CLI (`main`, `print_help`), `run_flood_model`, `initialise_flow_model`, `run_simulation!`, the step functions `step_standard!` / `step_sgs!`, and the core types (`FlowState`, `EdgeList`, `GhostEdge`, `BCType`, sources, `FlowMethod`) |
| `mesh/A5Grid.jl` | Module `A5Grid`: the mesh types (`A5Mesh`/`A5Cell`, aliases `PolyMesh`/`PolyCell`), GeoParquet load/save, DEM sampling, SGS table building and lookups, polygon geometry (`_edge_geometry`, areas, shared sides), A5 cell queries through PyCall |
| `mesh/CartesianGrid.jl` | Cartesian grids (lon/lat grid over an AOI's bounding box, or aligned cell-for-cell with a raster), pure Julia |
| `mesh/DGGSGrid.jl` | `--meshgen-dggs`: runs `mesh/dggs_families.py` and loads its mesh |
| `mesh/DiamondFlux.jl` | The diamond face-normal gradient (`DiamondFluxTable`, vertex records) |
| `mesh/prepare/prepared_mesh.jl` | The model's start-up in two parts: `prepare_mesh` (mesh-only arrays, `PreparedMesh`) and `assemble_state` (the run options' part) |
| `mesh/prepare/prepared_file.jl` | The prepared mesh kept in a file beside the mesh (`X.prep.h5`): `PreparedMesh` ↔ named arrays, `prepared_mesh_for_run` (read if valid, else prepare and write), the builder digest |
| `mesh/a5_bridge.py` | A5 mesh generation with pya5 (0.x and 1.x), run as a subprocess |
| `mesh/dggs_families.py` | H3, IGEO7, ISEA3H, HEALPix, rHEALPix meshes |
| `mesh/mesh_families.py` | Planar meshes: hexagons, rotated Cartesian, Voronoi (jittered, centroidal), imported polygons |
| `mesh/migrate_mesh_ids.py` | A5 meshes from pya5 0.x IDs to 1.x IDs (`julia setup.jl --migrate-meshes`) |
| `surfacewater/` | Physics and kernels: see §2 |
| `boundaryinputs/` | Sources (`sources.jl`), boundary conditions (`boundary_conditions.jl`), hydrograph readers (`timeseries_io.jl`), rain varying in time (`rainfall.jl`, `rainfall_grid.jl`), the initial depth raster (`start_depth.jl`) |
| `io/FloodA5Output.jl` | Module `FloodA5Output` (`FO`): HDF5 output format 2, writer and reader, run record, `--rerun` |
| `io/FloodA5Keys.jl` | Access keys (Cesium ion, Google tiles) from the environment or `keys.json` |
| `io/variables.toml` | Descriptions of the output and viewer variables (one source for the viewers, plots, notebooks) |
| `analysis/` | Module `FloodA5Analysis` (`FA`): loading runs, metrics, hazard and run statistics |
| `cases/` | Module `FloodA5Cases` (`FC`): the test-case registry and runner (`cases/run.jl`) |
| `visualisation/` | GLMakie viewer (live and replay), the web globe viewers' server and pages (CesiumJS, Giro3D), static plots (`FloodA5Plots`, `FP`) |
| `benchmarks/` | Performance suite (`benchmarks/run.jl`, results per machine) |
| `notebooks/` | Jupyter notebooks over the cases (committed without outputs) |
| `test/`, `ci/` | Unit and regression tests, diagnostics; the CI test list and environment (§7) |
| `setup.jl` | Environment setup (Python, packages), mesh migration |

### 1.2 The mesh layer: one contract, many generators

The solvers see a mesh only through the contract in MESHES.md §1: a
GeoParquet file, one row per cell, with the cell polygon (corner vertices),
centre, ID and the IDs of the cells that share a side. Every family is loaded
into the same in-memory type (`A5Mesh`, alias `PolyMesh`; §3), and everything
downstream of mesh acquisition — DEM sampling, SGS tables, the edge list,
ghost edges, all solvers and backends — is family-independent. The name
`A5Mesh` is historical.

| Family | Generator | Language | Command line | ID scheme (`A5Mesh.id_scheme`) |
|---|---|---|---|---|
| A5 | `A5Grid.mesh_for_aoi` → `mesh/a5_bridge.py` (subprocess) | Julia + Python | `--meshgen AOI --meshres N`, or `--meshgen-dggs AOI --dggs a5` | `a5-v1` (pya5 1.x), `a5-v0` (0.x) |
| Cartesian | `generate_cartesian_mesh`, `generate_cartesian_mesh_raster` | Julia | `--meshgen-cartesian AOI --dx M`, or `--meshgen-cartesian raster.tif` | `cartesian` |
| H3, IGEO7, ISEA3H, HEALPix, rHEALPix | `dggs_generate` → `mesh/dggs_families.py` (subprocess) | Julia + Python | `--meshgen-dggs AOI --dggs FAMILY (--meshres N \| --dx M)` | the family name |
| hexagons, rotated Cartesian, Voronoi, imported polygons | `mesh/mesh_families.py` | Python | run separately, then `--meshload` | `polygon` |
| any of the above, saved | `A5Grid.load_mesh_geoparquet` | Julia | `--meshload mesh.parquet` | as stored |

The per-family geometry (valence, orthogonality, equal-area) is in MESHES.md
§2–§4; A5's own quirks (dual sublattice, ID padding, pya5 versions) in
A5_QUIRKS.md. Rules that follow from the contract and bite in code: valence
varies within a mesh (boundary cells, Voronoi), so size arrays by
`state.max_neighbours` and find boundary cells from unshared polygon sides,
never from a neighbour count; the edge orientation `cell_i < cell_j` follows
cell index order and is not geometric (§3, `EdgeList`).

### 1.3 How a run flows

`main()` (FloodModel.jl) handles `--help`, `--version`, `--replay` and
`--rerun` first, then pops every flag (`_pop_flag`, `_pop_bool`), resolves the
command-line defaults (`--flow-model standard`; Courant 0.7, or 0.5 for
`sgs`), builds a `mesh_source` tuple (`:generate`, `:generate_cartesian`,
`:generate_dggs` or `:load`) and calls `run_flood_model(; …)`, which runs:

1. **Options.** `scheme_options(scheme, flow_method)` fills every numerical
   option the caller left unset (`--scheme recommended` by default;
   HYDRAULICS.md §15.11); `scheme_boundary_limiter` the open-boundary limiter.
   `_check_precision` refuses an impossible `--precision` before any work.
   With `--vis cesium|giro3d` the viewer's server starts now.
2. **Mesh.** Generated (`mesh_for_aoi`, `generate_cartesian_mesh[_raster]`,
   `dggs_generate`) or loaded (`load_mesh_geoparquet`, which refuses an A5
   mesh whose ID scheme differs from the installed pya5's). A loaded mesh
   that the run does not change (no `--dem`; no friction raster re-saved
   with `--meshout`) is read from its prepared file instead when that is
   valid (`prepared_mesh_data`; step 6): a `MeshData` (§3), flat arrays, no
   GeoParquet load and no `A5Cell`s. Every later step takes either.
3. **DEM.** `check_dem_coverage`, then `sample_dem_mean!` (default: the mean
   of 256 Halton points per cell) or `sample_dem_centroid!`; elevations are
   sampled at pixel centres (0.8.0). The mesh is re-saved to `--meshout`.
4. **SGS tables** (`--flow-model sgs` only, if the mesh has none):
   `build_sgs_tables!` (hypsometric curve per cell, one face table per face,
   connectivity, `--sgs-sampling bilinear|pixels`), re-saved. `--mesh-only`
   stops here.
5. **Cell order.** `spatial_cell_order` + `permute_mesh` put the cells in
   Morton order (`--cell-order spatial`, the default), except under legacy
   Q-centring with $`\theta < 1`$, which depends on the file's order (§6). Output is
   written back in the file's order (`SimOutput.perm`).
6. **Flow state.** `initialise_flow_model(mesh, method; …)` builds the
   `FlowState` (§3): elevation, Manning's n (uniform or a raster), cell areas
   from the polygons, adjacency (the mesh's `neighbours`, or shared vertices),
   `adj_matrix` and `max_neighbours`, the SGS tables (layout 4 required), the
   `EdgeList` (`_build_edge_list`, `_orient_collinear!`), a connectivity
   check, ghost edges (`_build_ghost_edges`), WLSQ gradient and cell-vector
   weights, the CFL length $`\ell = 4A/P`$, the diamond table (if the face gradient
   is diamond or diamond-wetdry) and, for `swe`, `SWEWork`. It runs in two
   parts (`mesh/prepare/prepared_mesh.jl`): `prepare_mesh(mesh)` computes
   everything that depends on the mesh alone, for its cell order, into a
   `PreparedMesh` of plain arrays — cell IDs, areas, adjacency, `adj_matrix`,
   the edge geometry (unoriented Q-centring partners, no sills), the ghost-edge
   geometry with the interior neighbour of both `--open-boundary` rules and,
   when the mesh has SGS tables, the ghost faces' SGS slots, slopes and sills,
   connectivity, the WLSQ and cell-vector weights, the CFL length, the diamond
   table and the SWE face geometry (these two when asked for); then
   `assemble_state(pm, method; options…)` makes the `FlowState` in O(n) and
   O(edges) passes: Manning's n, the edge sills (bed or SGS by slot), the
   partners' orientation, the ghost edges' sills, neighbour rule and BCs, the
   SGS tables (`sgs_flow_tables`), `SWEWork`'s boundary arrays, zero water and
   fluxes. A `PreparedMesh` can be assembled with any options; the same state
   as the code before the split, bit for bit (frozen copy
   `surfacewater/reference_init.jl`, `test/test_prepare_mesh.jl`).
   The `PreparedMesh` comes from the mesh's prepared file when that is valid
   (`prepared_mesh_for_run`, `mesh/prepare/prepared_file.jl`; the file
   `X.prep.h5` beside `X.parquet`, `io/FloodA5Prep.jl`, DATA_FORMATS §8):
   keyed on the mesh file's SHA-256, the builder digest (the source of
   `prepare_mesh` and all it calls), the Julia version and the cell order;
   otherwise it is prepared (all optional parts included) and the file
   written, atomically. Then `assemble_state` as above. `--no-prep` calls
   `initialise_flow_model` instead. On a `MeshData` (step 2) the viewers,
   sources, boundary files, start depth, gridded rain, friction raster,
   output metadata, checkpoints and SGS tables read the flat arrays; only
   preparing the mesh (a variant missing or unreadable) loads the `A5Mesh`
   (`_mesh_loader`). DEM sampling, SGS table builds and re-saves need an
   `A5Mesh`, and such runs load the mesh file.
7. **Sources and boundaries.** Point sources are resolved to their nearest
   cells (`InjectionPoint`, `RainPoint`, `InflowPoint`; `.bci` `QVAR`/`QFIX`
   entries; `.bci` edge `QVAR`/`QFIX` per selected cell), then boundary
   types are applied: `.bci` edge entries, `.bci` `FREE` points,
   `--bc-file` (`load_bc_file`), `--closed-boundaries`. The GLMakie window
   opens here (`--vis makie`).
8. **Output.** `SimOutput`, the run record (options after the scheme
   defaults, argv, provenance, input files from `_run_inputs`) and
   `FO.create_output` (through `_write_mesh_metadata!`), so a run can be
   reproduced with `--rerun` (DATA_FORMATS.md §2).
9. **Time loop.** Run-level switches are set (`LIMITER_STATS`,
   `BOUNDARY_POSITIVITY`, `SGS_CONVEYANCE`, `SGS_PATH`, `SGS_CRITICAL`; §3),
   the compute backend is chosen (§6a) and `run_simulation!` runs (through
   `Base.invokelatest`, so a GPU run sees CUDA.jl's methods).
10. **End.** `FO.write_summary!` (mass balance, timings), the viewer is told
    the run is complete, the timing summary is printed.

**One step of `run_simulation!`:**

1. $`\Delta t = \min`$(CFL limit, `--dt-max`, time left); at least 0.1 s for the
   local-inertial models (0.1 s × ℓ/1 m on a mesh whose smallest ℓ = 4A/P is under 1 m). The CFL limit is `_cfl_dt` (host) or `_device_cfl`.
   With `--dt-source on` (the default from 0.28.0) or `strict` also the
   source-aware bound, `source_dt_bound` (`boundaryinputs/source_dt.jl`): on
   the host, from the sources and the depths at their cells (`SourceDepths`:
   read from the volume, gathered on a device), for every flow model and
   backend.
2. With `--source-order pre`: rainfall and every source's `apply_source!`
   add volume (`_add_sources!`). With `mid` (the default from 0.29.0) the
   run loop instead hands the step a callable, `_MidSources` (host) or
   `_MidDeviceSources`, that the step calls after Phase A and before Phase B
   (`sources` keyword of `step_standard!`, `step_sgs!`, `_std_step!`,
   `_sgs_step!`); for SWE it forms the step's dose per cell (`dose` of
   `step_swe!`: added over the sub-steps in proportion to their length).
3. Depth sync (standard flow: $`h = V/A`$; SGS keeps its depth in step).
4. The step: `step_standard!`, `step_sgs!`, `step_swe!`, or `_device_step!`
   on a device.
5. With `--source-order post` (SGS's default 0.9.0–0.28.x):
   `_apply_sources_post!` adds the sources after the flux update and re-syncs
   the depth of the cells they touch. Not available for SWE.
6. Velocities are computed only when something reads them (an output frame,
   the viewer, the statistics); statistics (`--stats-interval`), viewer frames
   and HDF5 frames (`_write_frame!`) follow; every `--info-steps` steps
   (default 1000) a mass-balance log line.

**Inside a step.** The local-inertial steps are sequences of passes; each is
a kernel over faces or cells (§6, §6a):

| Phase | `step_standard!` | `step_sgs!` |
|---|---|---|
| 0 | WSE per cell; WSE gradients (with gradient correction); diamond vertex values; active-edge set; start-of-step momentum snapshot | WSE, wetted centroid and wetted fraction per cell from the tables (`_sgs_wse_k!`); active-edge set |
| A | Face fluxes `_face_flux_std!` (`kernels.jl`): Bates (2010) local-inertial flux with the face gradient, friction, Froude cap and limiters; writes `edges.flux[e]` and the face's volume `edge_vol[e]` | Face fluxes `_face_flux_sgs!`: the same equation in discharge form on the face tables (flow area, 2-D conveyance), with the flow-path geometry and critical-flow limit; writes `edges.flux_Q[e]`. With `--sgs-momentum advection`, three passes before it (faces, cell velocities, inflow momentum; `sgs_momentum.jl`) and the convective terms in the face update |
| B | Positivity: one scale factor per donor cell (`_positivity_scale_gather!`) | same |
| B+C | Per-cell gather of the face volumes and volume update (`_gather_apply!`) | same, depth from the tables |
| D | Open-boundary outflow (`_apply_ghost_fluxes_standard!`) | `_apply_ghost_fluxes_sgs!` |
| D2 | η filter (`--eta-filter`; `eta_filter.jl`) | — |
| E | Velocity (`_compute_velocity!`), only when requested | same |
| F | Cell discharge vectors (`_reconstruct_qvec!`) for vector friction, cell/blend momentum or consistent Q-centring | for vector friction or consistent Q-centring |
| G | Momentum damping (`--momentum-damping`; off by default) | — |

`step_swe!` (`swe_reference.jl`) sub-steps under its own CFL limit: per stage,
primitives, limited gradients (MUSCL), HLLC face fluxes with hydrostatic
reconstruction, boundary faces, update; order 2 is SSP-RK2. Its conserved
state is `state.volume` and the cell discharge `state.qvec_u`/`qvec_v`.

### 1.4 Include order

`FloodModel.jl` includes, in this order: `mesh/A5Grid.jl` (module),
`visualisation/VisualisationServer.jl` and `MakieVisualiser.jl` (stubbed by
`FLOODA5_NO_VIS=1`), `mesh/CartesianGrid.jl`, `mesh/DGGSGrid.jl`,
`io/FloodA5Output.jl`, `analysis/hazard.jl` (as module `FloodA5Stats`, `HZ`);
then the types `FlowMethod`, `EdgeList`; `mesh/DiamondFlux.jl`,
`surfacewater/swe_types.jl`, `precision.jl`, `backend.jl`; `StepWorkspace`,
`BCType`, `GhostEdge`, the source types, `FlowState`; the mesh-geometry and
initialisation functions (with `mesh/prepare/prepared_mesh.jl` and
`prepared_file.jl`, which includes `io/FloodA5Prep.jl`);
`surfacewater/flow2d.jl`;
`boundaryinputs/boundary_conditions.jl`, `sources.jl`, `timeseries_io.jl`,
`rainfall.jl`, `rainfall_grid.jl`, `start_depth.jl`;
the step functions; then `surfacewater/reference_steps.jl`,
`limiter_stats.jl`, `kernels.jl`, `eta_filter.jl`, `momentum_damping.jl`,
`swe_reference.jl`, `reference_init.jl`, `std_device.jl`, `sgs_device.jl`,
`device_run.jl`.

Types must precede their use in struct fields, which is why `DiamondFluxTable`,
`SWEWork`, `BCType`, `GhostEdge` and the source types are defined before
`FlowState`. Methods may be defined later than their callers (Julia resolves
calls at run time), so the kernel files come after the step functions that
call them. The mesh files and the output module are guarded with
`isdefined(Main, …)` so that test harnesses can include them first or stub
them.

---

## 2. Module Responsibilities

### `FloodModel.jl`

- **Types** — `FlowMethod` (`StandardFlow`, `SGSFlow`, `SWEFlow`), `EdgeList`,
  `StepWorkspace`, `BCType`, `GhostEdge`, `AbstractSource` with
  `InjectionPoint` and `RainPoint`, `FlowState`, `SimOutput`, `TimingLog`.
  Positional `FlowState` constructors for every earlier field count are kept
  for test fixtures (§3).
- **CLI** — `main()`, `_pop_flag`/`_pop_bool`, `print_help()` (the
  command-line reference text; the defaults themselves are resolved in code,
  in `main()` and `scheme_options`).
- **Run orchestration** — `run_flood_model` (§1.3), `scheme_options`,
  `scheme_boundary_limiter`, `_check_precision`, `spatial_cell_order`,
  `permute_mesh`, the run record helpers (`_run_inputs`, `_run_mesh_source`,
  `_mesh_save_path`, `_vis_run_record`).
- **Flow initialisation** — `initialise_flow_model` (= `prepare_mesh` then
  `assemble_state`, in `mesh/prepare/prepared_mesh.jl`),
  `_build_edge_geometry`, `_edge_sills`, `_build_edge_list` (the two together),
  `_build_adjacency_matrix!`, `_build_adjacency_shared_vertices`,
  `_build_wlsq_weights!`, `_build_cell_edge_index!`, `_build_mom_weights!`,
  `_orient_collinear!`, `_check_mesh_connectivity`.
- **Time loop and steps** — `run_simulation!`, `step_standard!`,
  `step_sgs!`, `_gather_apply!`, `_positivity_scale_gather!`,
  `_active_edges!`, the ghost-edge passes, `_compute_velocity!`,
  `_reconstruct_qvec!`, `_apply_sources_post!`.
- **Output** — `_write_mesh_metadata!`, `_write_frame!`, the run statistics
  (`_stats_update!`, `_write_statistics!`, through `HZ.StatsAccumulator`).

### `mesh/`

**`A5Grid.jl`** (module `A5Grid`). Despite the name, the mesh layer for every
family:

- **Types** — `A5Cell`, `A5Mesh`, `MeshData` (`AnyMesh` = either; §3),
  `DEMSource`/`FileDEM`, `SGSTable`.
- **I/O** — `load_mesh_geoparquet`, `save_mesh_geoparquet` (keeps the
  `flooda5` schema metadata, `mesh.meta`), `save_mesh_geojson`,
  `mesh_summary`; ID-scheme checks (`a5_id_scheme`, `check_id_scheme`).
  GeoParquet goes through `mesh/mesh_io.py` as raw arrays:
  `load_mesh_columns` → `MeshColumns` (flat arrays in file order, neighbour
  IDs as row numbers, IDs not in the file kept as text) → `mesh_from_columns`
  → `A5Mesh`; saving is the reverse (`_save_mesh_geoparquet_columnar`). The
  previous JSON path stays as the reference (`io = :legacy`,
  `FLOODA5_MESH_IO=legacy`; `test/test_mesh_io.jl`).
- **DEM sampling** — `check_dem_coverage`, `sample_dem_mean!` (Halton points
  in each polygon), `sample_dem_centroid!`, bilinear interpolation through
  pixel centres (ArchGDAL; query points reprojected to the DEM's CRS).
- **Coordinate operations** (`mesh/CRSOps.jl`, included in the module;
  0.13.0) — `to_wgs84!` / `from_wgs84!`, the one path between a CRS and
  WGS 84 for every caller above and below (and `CartesianGrid.jl`, `--bc-epsg`):
  one PROJ operation per CRS for the run (`CRSOp`, a process registry under a
  lock, chosen for the mesh's or raster's extent: `pin_crs_op!`), evaluated in
  pure Julia from the operation's PROJ pipeline string (`mesh/CRSEval.jl`:
  `parse_pipeline` / `eval_pipeline!`, 0.17.0; same bits on every machine,
  unlike PROJ through the platform libm) or, for a pipeline it cannot parse
  or with `--crs-eval proj`, through PROJ directly (PROJ_jll; a context and
  pipeline object per task), recorded
  in `mesh.meta["crs_operations"]` (`record_crs_ops!`) and registered from a
  loaded mesh or a `--rerun` (`register_crs_ops!`); `reset_crs_ops!` at the
  start of `run_flood_model`. `--crs-op per-point` uses GDAL's per-point
  choice instead (`MESHES.md` §2 "Coordinate transformations").
- **Raster → cells** (`mesh/RasterCells.jl`, included in the module) —
  `raster_cell_weights`: the exact areas of every cell ∩ pixel in the
  raster's CRS (sparse CSR weights; polygons clipped per pixel row, sides
  integrated per column), applied to any layer by `cell_integrals` /
  `cell_averages`, conservative on any mesh; `raster_grid` / `load_raster`
  (EPSG code for rasters without a CRS). Used by `--start-depth`; and by
  `--friction` through `cell_harmonic_means` / `friction_cells` (Manning's
  n per cell, the area-weighted harmonic mean, or `:centroid`).
- **Geometry** — `_polygon_area_m2`, `_shared_edge`, `_edge_geometry` (face
  width, centre distance, oriented $`\cos\theta`$, face normal, in an equirectangular
  frame about the face), `_polygon_sides`, `boundary_side_slots`.
- **SGS tables** — `build_sgs_tables!` (per cell: a working grid of DEM
  samples, the volume and wetted-area curves, wetted centroids, connectivity;
  per face: the profile along the face and its table, `face_table_from_profile`;
  `sampling = :pixels` reads whole-pixel blocks on a matching Cartesian mesh),
  `sgs_table` (one cell's `SGSTable` from `mesh.array_vars`), and the
  run-time lookups `wse_from_volume`, `wetted_area_from_wse`, `wet_centroid`,
  `face_apk` (flow area, wetted width, conveyance integral) and `face_crit`
  (critical integral). The lookups accept an `SGSTable` or a NamedTuple of
  views of one, so the device path uses them unchanged.
- **A5 only** — `mesh_for_aoi` (point-in-polygon sampling on CPU threads or
  CUDA, then `a5_bridge.py`), `lonlat_to_cell`, `cell_to_boundary`,
  `grid_disk_neighbours`, … through PyCall under a `ReentrantLock`.

**`CartesianGrid.jl`** (plain include). `generate_cartesian_mesh(aoi, dx)`:
a full rectangle over the AOI's bounding box in lon/lat, square in metres at
one reference latitude (`--cartesian-lat-ref`); `generate_cartesian_mesh_raster`:
one cell per pixel of a raster in its own projected CRS, with the raster as
the bed elevation. Adjacency is written from (row, column) arithmetic. Cells
outside the DEM get NaN elevation and act as walls.

**`DGGSGrid.jl`** (plain include). `dggs_generate(family, aoi; level |
target_dx)` runs `mesh/dggs_families.py` in FloodA5's Python, loads the
result and records family, library, level, refinement ratio and equal-area
flag in `mesh.meta`. `--dggs a5` is routed to the A5 generator
(`a5_level_for_dx`).

**`DiamondFlux.jl`** (plain include, before `FlowState`). The diamond
face-normal gradient (HYDRAULICS.md §7.2): per face, the two cell centres and
the face's two end vertices; vertex values are area-weighted cell values
(`VertexRecord`, `eta_at_vertex`). `build_diamond_flux_table(cells, edges)`
builds the `DiamondFluxTable` (one entry per edge, plus a flattened vertex
CSR for the once-per-vertex pass). Built only when the face gradient is
`diamond` or `diamond-wetdry` (the default under `--scheme recommended`).

**`prepare/prepared_mesh.jl`** (plain include, after `FlowState`). The two
parts of `initialise_flow_model` (§1.3 step 6): `PreparedMesh` (one cell
order's mesh-only arrays; its only Dicts are `adjacency` and the diamond
table's vertex table), `prepare_mesh`, `assemble_state`, `sgs_flow_tables`,
`_check_init_options`. The builders it calls stay in their files; the
ghost-edge builder is split the same way (`_build_ghost_geometry`,
`_assemble_ghost_edges` in `boundaryinputs/boundary_conditions.jl`), and so
is SWE's (`_swe_face_geometry`, `_swe_work`).

**`prepare/prepared_file.jl`** (plain include, after `prepared_mesh.jl`).
The prepared mesh in a file: `_prepared_record` / `_prepared_from_record`
(a `PreparedMesh` as named arrays — the adjacency Dict as cell indices,
the diamond vertex table as sorted keys plus the CSR arrays — and back, bit
for bit; the Dicts get the same entries, not necessarily the same iteration
order, which nothing reads), `prep_builder_digest` (the file's code key:
`FloodA5Prep.builder_digest` from `prepare_mesh` and these two functions,
once per session), `prepared_mesh_for_run` (read if valid and its cells are
the mesh's, else prepare and write; in memory only for a mesh without a
GeoParquet file or a file that cannot be written; it takes a `MeshData` too,
with a loader for the `A5Mesh` it then prepares) and `_prep_run_attrs`
(the run record's `prep_*`). The file's `/mesh` (stage E): `_mesh_record` /
`_mesh_columns_from_record` (the mesh file's `MeshColumns` and back; written
from `load_mesh_columns` of the file, or kept from the old file when it is
this mesh's) and `prepared_mesh_data` (the `MeshData` of a valid file; both
are covered by the digest). **Rule:** code that produces prepared data must
be reached from `prepare_mesh` through functions of the code base (not
through methods added to Base or package functions, globals holding
functions, or Python), or it escapes the digest and an edit to it leaves old
files valid; if that cannot be avoided, bump `PREP_LAYOUT`.

**Python generators.** `a5_bridge.py` (`mesh_for_aoi`, `check`),
`dggs_families.py`, `mesh_families.py` and `migrate_mesh_ids.py` write
GeoParquet meshes in the contract; `a5_cell_geometry.py` and
`a5_mesh_diagnostic.py` are standalone A5 diagnostics. See §5.

### `surfacewater/`

| File | Responsibility |
|---|---|
| `flow2d.jl` | Scalar physics: constants (`_G`, `HFLOW_THRESHOLD = 0.001 m`, `FROUDE_LIMIT = 0.8`), the Bates flux kernels (`_bates_flux_limited`, `_bates_flux_limited_corrected`), the R–A discharge kernels for SGS (`_manning_flux_ra[_corrected]`), friction (`_friction_q`, component or vector), the Froude cap, Q-centring (`_q_centred`), the SGS face helpers (`_sgs_radius`, `_sgs_path`, `_sgs_critical_q`, `_sgs_face_rate`), the CFL limits (`_cfl_dt`, `_cfl_dt_local`), `_positivity_scale!`, the ghost-face fluxes, and the SGS run-level switches and defaults (`SGS_CONVEYANCE`, `SGS_PATH`, `SGS_CRITICAL`, `SGS_DEFAULT_COURANT = 0.5`, `SGS_DEFAULT_SOURCE_ORDER = :post`) |
| `kernels.jl` | The face-flux passes as kernels: `StdOpts{…}` / `SGSOpts{…}` (options as type parameters), `_std_arrays` / `_sgs_arrays` (the arrays a pass reads, as a NamedTuple), `_face_flux_std!` / `_face_flux_sgs!` and their full-pass and active-list launchers, the level helpers (`_edge_levels`, `_diamond_dn`) |
| `std_device.jl` | Every other standard-flow pass as a kernel body (WSE, gradients, diamond vertices, positivity, gather, η filter, cell vectors, momentum damping, ghost faces, CFL rate, depth), the device argument builder `_std_device_args` and driver `_std_step!`, the ghost-face dependency levels `_ghost_schedule` |
| `sgs_device.jl` | The same for SGS: packed tables (`_sgs_flat`, `_tab`), `_sgs_wse_k!`, `_gather_sgs_k!`, `_ghost_sgs_k!`, `_sgs_device_args`, `_sgs_step!` |
| `sgs_momentum.jl` | SGS momentum (`--sgs-momentum advection`, HYDRAULICS §9.8): the passes before Phase A (`_sgs_mom_passes!`: faces `_sgs_mom_face_k!`, cell velocities `_sgs_mom_perot_k!`, inflow momentum `_sgs_mom_inflow_k!`), the `:advection` method of `_face_flux_sgs!`, the flow speed in the time step (`_sgs_mom_speed_k`), the device arrays `_sgs_mom_device_arrays`; one set of bodies for every backend |
| `swe_reference.jl`, `swe_types.jl` | The full shallow-water solver (`--flow-model swe`): `SWEWork`, `_build_swe_work`, HLLC (`_swe_hllc`), the stage kernels, `step_swe!`, `_swe_velocity!` |
| `eta_filter.jl` | Conservative free-surface high-pass filter, `--eta-filter C_s` (standard flow; 0.05 under `--scheme recommended`) |
| `momentum_damping.jl` | Divergence-free damping of circulating face discharges, `--momentum-damping C_m` (standard flow; off by default) |
| `backend.jl` | `ComputeBackend`, `CPUThreads`, `KADevice`, `foreach_index!`, `on_host_order!`, ordered reductions, `_cuda_backend` (§6a) |
| `device_run.jl` | `DeviceRun{K}`: the time loop's per-step work on a device, `_device_sources!`, `_device_sync!` |
| `precision.jl` | `--precision`: `@fp T …`, `AbsLevels`/`RelLevels`, `_to_precision` (§6a) |
| `limiter_stats.jl` | `--limiter-stats` instrumentation (flags per face and step; results unchanged), `BOUNDARY_POSITIVITY` |
| `reference_steps.jl` | Frozen copies of `step_standard!`/`step_sgs!` (`step_*_reference!`) that the live steps must match bit for bit (`test/test_wp4_stage2.jl`). Do not edit except with a deliberate, documented physics change |
| `reference_init.jl` | Frozen copy of `initialise_flow_model` from before the prepare/assemble split (`reference_initialise_flow_model`, with `_ref_build_edge_list`, `_ref_build_ghost_edges`, `_ref_build_swe_work`), the state the live start-up must match bit for bit (`test/test_prepare_mesh.jl`). Same rule |

### `boundaryinputs/`

- **`sources.jl`** — `InflowPoint` (a hydrograph at a cell, linear
  interpolation `_interp_hydrograph`), and for every source type
  `apply_source!(state, src, t, dt)`, `cumulative_volume(src, t)` and
  `source_label`; `total_cumulative_input` (mass balance).
  `InjectionPoint` and `RainPoint` are defined in `FloodModel.jl`.
- **`boundary_conditions.jl`** — `BCType_from_string`, `BoundarySegment`,
  `_ghost_wse` (the ghost level per type), `_build_ghost_edges` (one ghost
  edge per unshared polygon side of a boundary cell; inward neighbour and
  thalweg slope for normal-depth outflow), `load_bc_file` (GeoJSON
  `--bc-file`), the `.bci` boundary entries (`BCIEntry`,
  `apply_bci_free_entries!` for points; `apply_bci_edge_entries!`,
  `select_bci_edge`, `bci_side_geometry` for `N`/`E`/`S`/`W`). `BCType` and `GhostEdge` are defined in
  `FloodModel.jl`.
- **`timeseries_io.jl`** — `AbstractTimeSeriesReader`, `LisfloodBDYReader`,
  `TwoColumnCSVReader`, `auto_timeseries_reader`, `read_timeseries`,
  `parse_bci_file` (DATA_FORMATS.md §3).
- **`rainfall.jl`** — rain varying in time: `AbstractRainfall` (applied by
  `run_simulation!` through `_apply_rain!`, `_device_rain!`, accounted by
  `rain_step_volume` and `rain_cumulative_volume`, the exact integrals);
  the conventions shared by series and grids (`RainConvention`,
  `rain_convention`: a unit → depth per interval or rate; `rain_interp`:
  linear or step, `--rainfall-units`, `--rainfall-interp`);
  `RainfallSeries` (`--rainfall-series`, `read_rainfall_series`).
- **`rainfall_grid.jl`** — gridded rain (`--rainfall-grid`): sources that
  give a rate field per layer (`AbstractRainGridSource`, `NetCDFRainSource`)
  and `RainfallGrid`, which maps them onto the cells with
  `A5Grid.raster_cell_weights` and applies them stepwise or blended linearly
  in time (DATA_FORMATS.md §3.5).
- **`start_depth.jl`** — `--start-depth`: `start_depth_volumes` (cell
  volumes from a depth raster through `raster_cell_weights`) and
  `apply_start_depth!` (sets `state.volume` and the depth from it; cells
  that cannot hold water stay dry and are reported).

### `io/`

**`FloodA5Output.jl`** (module `FloodA5Output`, `FO` in `FloodModel.jl`): the
HDF5 output format 2 (since 0.4.0; layout in DATA_FORMATS.md §2), writer and
reader in one place. It depends only on HDF5, JSON3, SHA and Dates, so
analysis code and notebooks can load it without `FloodModel.jl`.

- **Writer** — `create_output` (run record, mesh, empty `/results`),
  `append_frame!`, `write_summary!`, `write_statistics!`, `provenance` (git,
  environment).
- **Reader** — `n_frames`, `frame_times`, `frame_at`, `frame_vars`,
  `read_frame`, `read_var`, `read_series`, `read_statistics`, `cell_table`,
  `cell_area`, `cell_polygons`, `cell_neighbours`, `run_info`, `run_record`
  (the display record of the viewers and plots), `variable_docs` (reads
  `variables.toml`). Each takes a path or an open `HDF5.File` and also reads
  format 1 (≤ 0.3.x). Read output only through these, never by dataset path.
- **Reproduction** — `extract_mesh`, `rerun_argv` (used by `--rerun`), with
  the flag sets `_BOOL_FLAGS` and `_DROP_FLAGS` (§4).

**`FloodA5Prep.jl`** (module `FloodA5Prep`, `PREP` in `FloodModel.jl`): the
prepared-mesh file (layout in DATA_FORMATS.md §8): `prep_path`, `PrepKey`,
`check` (is a file valid for a key and cell order, and if not why),
`read_variant` / `write_variant` (named arrays ↔ one group; atomic write
through a temporary file and a rename, the other cell order carried over),
`builder_digest` (the source of the code reached from given functions,
followed through their lowered code). What goes in the file is
`mesh/prepare/prepared_file.jl`; depends only on HDF5, SHA, Dates.

**`FloodA5Keys.jl`** (module `FloodA5Keys`): `flooda5_key(name)` looks a key
up in the environment, then `$FLOODA5_KEYS`, `keys.json` in the repository
(git-ignored) and `~/.flooda5/keys.json`; `key_source` says where it came
from. Never print a key's value.

**`variables.toml`**: label, unit, definition and notes of every output and
viewer variable. Read by `FO.variable_docs`; regenerate
`visualisation/viewer-common/about.json` after editing it
(`viewer-common/tools/make_about.jl`).

### `analysis/` — `FloodA5Analysis` (`FA`)

Loading runs and computing metrics, for scripts, cases and notebooks. Pure
Julia: it does not include `FloodModel.jl` and needs no Python. It reads
output only through `FO`. Format-2 files carry the mesh geometry; for
format-1 files, pass the mesh's GeoParquet (`load_run(p; parquet = …)`).

| File | Contents |
|---|---|
| `runs.jl` | `Run`, `MeshGeom` (cells in the output file's order), `load_run`, `frame_at`, `matched_frames`, `field`/`depth`/`speed`/`wse` (SGS-aware), `storage`, `local_xy`, `source_cell`, `check_frame` |
| `parquet_mesh.jl` | `load_mesh_parquet` for format-1 runs (GDAL's Parquet driver through ArchGDAL, with `GDAL_NUM_THREADS=1` while reading), `polygon_area_m2` |
| `compare.jl` | Run against a reference (storage, rms Δh, CSI, bias, deep-water speed); twin-run divergence and its e-folding time |
| `shape.jl` | Point-spread and planar-slope shape and direction metrics |
| `noise.jl` | Checkerboard and velocity-noise metrics (`noise_metrics`, `wse_residual`) |
| `channel.jl` | Straight-channel series metrics |
| `sgs_audit.jl` | SGS table audit (hypsometry against terrain samples, sub-basins, Courant exposure) |
| `aggregate.jl` | A fine run on a coarse mesh's cells, for like-for-like comparison across resolutions and with SGS |
| `mesh_quality.jl` | Valence, orthogonality, skewness, area uniformity, face orientation of a mesh |
| `hazard.jl` | Hazard to people (D·V, Defra hazard rating, ARR H1–H6, Chen et al. 2019 hazard degree) and statistics over a run (`StatsAccumulator`, `run_statistics`): pure, no dependencies, also included by the model (as `HZ`) and the viewers' server |
| `hazard_run.jl` | The same on a loaded `Run` |

New metrics go here as pure functions of arrays plus a `Run`-level wrapper;
scripts in `test/` stay thin command-line wrappers over `FA`. Tests:
`test/analysis/test_*.jl`, run by `test/test_analysis.jl`.

### `cases/` — test-case registry `FloodA5Cases` (`FC`)

Named, runnable test cases (TEST_CASES.md, "The test-case registry").
`cases/FloodA5Cases.jl` defines the types and the runner; `cases/registry/*.jl`
the cases (included in name order into one module, so helpers are prefixed
per case; `_planar_common.jl` holds shared ones); `cases/run.jl` the command
line (`list`, `show`, `prep`, `run`, `check`, `baseline`);
`cases/expected/<case>.toml` the recorded metrics (older records in
`cases/expected/v0.6.0/`, `v0.7.1/`, `v0.8.16/`); `cases/scripts/` helper
scripts of the preparation steps.

- A `Case` is data: `Prep` steps (`:floodmodel`, `:julia`, `:python`,
  `:write`), skipped when their outputs exist; `Job`s, each a
  `FloodModel.jl` argument list (the runner appends `--output
  {runs}/<job>.h5`); `analyse(ctx)` with `FA`; `Check`s (with `xfail` for a
  documented defect); tolerances. Placeholders `{case}`, `{runs}`, `{repo}`;
  runs go to `test/case_runs/<case>/` (or `$FLOODA5_CASES_DIR`).
- Runs are separate Julia processes (`-P` at a time, `-T` threads each) in
  the active project. A run is reused if its output's run record has the
  same argv and completed; the runner does not see code changes (`--fresh`
  after a code change).
- `analyse` adds `mass_balance_rel` and `input_error_rel` to every job;
  `check` runs the physical checks, then compares with the expected values
  ($`\lvert\Delta\rvert \le \text{atol} + \text{rtol} \cdot \lvert\text{expected}\rvert`$).
- The `smoke` tier runs end to end in CI (`test/test_cases.jl`); `standard`
  and `full` are run by hand. Expected values are recorded on one platform
  (Windows); the smoke case's tolerance allows for Linux round-off.

### `visualisation/`

| File | Description |
|---|---|
| `MakieVisualiser.jl` | GLMakie desktop window. `start`/`push_frame!` (live, `--vis makie`) and `replay` (an output file, with frame and speed sliders). Stubbed by `FLOODA5_NO_VIS=1` |
| `replay_data.jl`, `replay.jl` | Module `FloodA5Replay`: the Makie-free half of replay (mesh adaptor, whole-run series rebuilt from the run record, frames on demand); the replay command line (`replay.jl RUN.h5`, also `FloodModel.jl --replay`) |
| `VisualisationServer.jl` | Server of the web globe viewers (plain HTTP.jl; protocol 2, DATA_FORMATS.md §6): live runs (`set_mesh!`, `wants_frame`/`push_frame!`, frames thinned by wall-clock time) and replays (`set_replay!`); endpoints for frames, ranges, statistics, cell series, run record, variable docs, palettes. Includes `io/FloodA5Keys.jl` and `analysis/hazard.jl`. Runs on the interactive thread pool; the time loop yields once per step. Always loaded (light), also under `FLOODA5_NO_VIS=1` |
| `web_replay.jl` | An output file in a globe viewer (`web_replay.jl RUN.h5 [--viewer giro3d]`, also `FloodModel.jl --replay RUN.h5 --vis cesium\|giro3d`); without a file, the viewer opens local files itself |
| `viewer-common/` | Everything the two globe viewers share (no build step): `js/app.js` (the viewer, driving an *engine*; the variable list `VARS`), `ui.js`, `surface.js` (surface model and the GLSL both engines use), `geometry.js`, `protocol.js`, `colormaps.js`, `classes.js`, `palettes.js`/`palette-editor.js`, `plot.js` (cell time series, Chart.js), `interp.js` (temporal interpolation), `info.js`, `hazard.js`; `js/local/` (an output file read in the browser with h5wasm in a worker, or from a URL by range requests: a JavaScript port of the server's `/api` and of `analysis/hazard.jl`); `defaults.json`, `about.json`, `colormaps.json`, `palettes.json`; `test/` (`node --test`, in CI), `tools/` (`smoke.mjs` headless-browser check, `make_about.jl`, `make_palettes.jl`) |
| `cesium/` | The CesiumJS engine (`js/engine.js`, `js/water.js`; CesiumJS 1.147 loaded at run time) |
| `giro3d/` | The Giro3D engine (`js/engine.js`, `js/water.js`, `js/terrarium.js`; Giro3D 2.0.7, three.js 0.180 through the import map in `index.html`) |
| `FloodA5Plots.jl`, `plots/` | Module `FloodA5Plots` (`FP`): static figures with CairoMakie (USER_GUIDE.md §6.5). `plots/core.jl` is Makie-free (tested in CI); `plots/makie.jl` loads only with CairoMakie |
| `view_h5_output.jl`, `FloodViewer.jl`, `visualise_mesh.jl` | Standalone post-processing viewers and mesh/SGS figures |

How the two globe engines differ and which to use: GLOBE_VIEWERS.md.

### `benchmarks/` and `notebooks/`

`benchmarks/run.jl` (with `BenchSuite.jl`) runs the sections `step` (step
throughput on square Cartesian grids), `threads` (CPU scaling) and
`carlisle` (whole runs), and keeps one result file per machine in
`benchmarks/results/` (committed; `benchmarks/README.md`).
`notebooks/01_…06_*.ipynb` are worked accounts of the cases (run through the
registry, analysed with `FA`, drawn with `FP`); `notebooks/nbtools.jl`
strips, checks and executes them (commit them stripped).

---

## 3. Key Data Structures

### `A5Mesh` / `A5Cell` (any mesh family)

```julia
struct A5Cell                 # alias PolyCell
    id         :: String      # cell ID (16 hex digits where the family has a 64-bit ID)
    resolution :: Int         # family level; 0 for Cartesian and planar meshes
    center_lon :: Float64     # the centre the solvers use (degrees)
    center_lat :: Float64
    boundary   :: Vector{Vector{Float64}}   # polygon corner vertices [lon, lat]
    elevation  :: Float64     # convenience copy of static_vars["elevation"]; NaN if unsampled
end

mutable struct A5Mesh         # alias PolyMesh
    resolution  :: Int
    aoi_geojson :: String
    cells       :: Vector{A5Cell}
    static_vars :: Dict{String, Vector{Float64}}   # per cell: "elevation", "sgs_z_min", …
    array_vars  :: Dict{String, Matrix{Float64}}   # per cell columns: SGS curves and face tables
    adjacency   :: Dict{String, Vector{String}}    # cell ID → neighbour IDs (sharing a side)
    id_scheme   :: String     # "a5-v1", "a5-v0", "cartesian", "polygon", or a DGGS family
    meta        :: Dict{String,Any}   # the file's other `flooda5` metadata (DGGS family, level, …)
end
```

`static_vars` and `array_vars` are persisted as GeoParquet columns
(DATA_FORMATS.md §1), so a loaded mesh keeps its elevation and SGS tables.

### `MeshData` (a mesh without per-cell objects)

```julia
struct MeshData
    resolution, aoi_geojson                  # as A5Mesh
    cell_id         :: Vector{String}        # as stored
    cell_resolution :: Vector{Int}
    center          :: Matrix{Float64}       # 2 × n (lon; lat)
    ring_start      :: Vector{Int}           # n + 1, 0-based: cell i = coords[:, ring_start[i]+1:ring_start[i+1]]
    coords          :: Matrix{Float64}       # 2 × n_vertices, as stored (closing vertex included)
    static_vars, array_vars, id_scheme, meta # as A5Mesh
    has_adjacency   :: Bool                  # the file has neighbour lists (not held)
end
```

What a run reads from the prepared file (`/mesh`, DATA_FORMATS §8) instead of
the GeoParquet file (fast start-up stage E): about 150 B per cell of
geometry and IDs, against about 560 B for the `A5Cell`s and twice that for
the adjacency Dicts of an `A5Mesh`. It stands in for an `A5Mesh` wherever a run
only reads the mesh: `mesh.cells` is a view (`MeshDataCells`) whose elements
have an `A5Cell`'s fields, computed on access (`boundary` is a new
`Vector{Vector{Float64}}` each time; `cell_ring(mesh, i)` gives the vertices
without a copy, for loops over every cell: the raster → cell operator, the
lon/lat extent). `MeshData(::A5Mesh)` and `A5Mesh(::MeshData)` (no
adjacency) convert; `A5Grid.A5MESH_BUILDS[]` counts the `A5Mesh`es loaded or
built (a warm run builds none; `test/test_warm_mesh.jl`).

### `FlowState`

The central mutable struct, built by `initialise_flow_model` and passed
through the whole run. Arrays are in the simulation's cell order (Morton
unless `--cell-order file`). All 44 fields, in order (the positional
constructor's argument order; FloodModel.jl carries the full comments):

```julia
mutable struct FlowState
    # ── cells ───────────────────────────────────────────────────────────────
    cell_ids    :: Vector{String}
    water_depth :: Vector{Float64}   # m; diagnostic, derived from volume (SGS: above the cell's lowest ground)
    volume      :: Vector{Float64}   # m³; THE state variable
    velocity    :: Vector{Float64}   # m/s magnitude; diagnostic, computed when read
    vel_u, vel_v :: Vector{Float64}  # m/s east / north
    elevation   :: Vector{Float64}   # bed (cell mean) m
    manning_n   :: Vector{Float64}
    cell_area   :: Vector{Float64}   # m², from the polygons (SGS: the tables' area)
    cell_lons, cell_lats :: Vector{Float64}
    adjacency   :: Dict{String, Vector{String}}
    adj_matrix  :: Matrix{Int}       # (max_neighbours × n): neighbour index per slot, 0 = none
    edges       :: EdgeList
    sgs_tables  :: Vector{SGSTable}  # SGS only; empty otherwise
    # ── boundaries ──────────────────────────────────────────────────────────
    boundary_mask :: BitVector       # cells with an unshared polygon side
    ghost_edges   :: Vector{GhostEdge}
    ghost_cell_bc :: Vector{BCType}  # one per ghost edge
    vol_removed   :: Float64         # cumulative outflow (m³)
    # ── face gradient and momentum options (fields 20–31) ───────────────────
    grad_wse        :: Matrix{Float64}   # (2 × n) WSE gradient, recomputed each step
    wlsq_weights    :: Matrix{Float64}   # (2·max_neighbours × n), built once
    q_centre_theta  :: Float64           # θ of Q-centring; 1 = off
    gradient_correction       :: Bool
    gradient_correction_alpha :: Float64
    qvec_u, qvec_v  :: Vector{Float64}   # cell discharge vectors (m²/s); SWE: its discharge state
    cell_edge_index :: Matrix{Int}       # (slot, cell) → edge
    mom_weights     :: Matrix{Float64}   # (2·max_neighbours × n), built once
    momentum_model  :: Symbol            # :edge | :cell | :blend
    face_flux_method :: Symbol           # :legacy | :diamond | :diamond_wetdry
    diamond_table   :: Union{Nothing,DiamondFluxTable}
    # ── mesh, friction, limiter, CFL (32–37) ────────────────────────────────
    max_neighbours :: Int                # the mesh's largest valence: a storage ceiling
    friction_model :: Symbol             # :component | :vector
    limiter        :: Symbol             # :legacy | :positivity | :hybrid
    cfl_mode       :: Symbol             # :legacy | :local
    cell_length    :: Vector{Float64}    # ℓ = 4A/P (m), for :local
    q_centre_mode  :: Symbol             # :legacy | :oriented | :consistent
    # ── work arrays and further options (38–44) ─────────────────────────────
    ws                :: StepWorkspace   # per-step scratch, sized lazily
    eta_filter_cs     :: Float64         # η filter C_s; 0 = off
    mom_damping_cs    :: Float64         # momentum damping C_m; 0 = off
    mom_damping_scale :: Symbol          # :wave | :flow
    swe               :: Union{Nothing,SWEWork}   # SWE geometry and work arrays
    open_boundary     :: Symbol          # :normal | :legacy
    friction_face     :: Symbol          # :harmonic | :legacy (face Manning's n; 0.12.0)
end
```

Under the default `--scheme recommended` (standard flow) the options are
`gradient_correction = true`, `face_flux_method = :diamond_wetdry`,
`friction_model = :vector`, `limiter = :positivity`, `cfl_mode = :local`,
`momentum_model = :edge`, `q_centre_theta = 1.0`, `eta_filter_cs = 0.05`,
`mom_damping_cs = 0`, `open_boundary = :normal` (and, from `run_flood_model`,
`friction_face = :harmonic`); for SGS see
`scheme_options`. `initialise_flow_model`'s own keyword defaults, and the
backward-compatible constructors, are the legacy values (test fixtures rely
on them).

**Adding a field:** append it last and add an outer constructor taking the
previous argument count that supplies its old default (as each of the
existing ones does); then check every positional call site in `test/`.

### `EdgeList`

Every interior face once, from the lower cell index: `cell_i < cell_j`.

```julia
struct EdgeList
    n_edges     :: Int
    cell_i      :: Vector{Int}       # lower cell index
    cell_j      :: Vector{Int}       # higher cell index
    width       :: Vector{Float64}   # face length (m)
    L           :: Vector{Float64}   # centre-to-centre distance (m, haversine)
    cos_theta   :: Vector{Float64}   # c = d̂·n̂ ∈ [0, 1] (n̂ oriented so that c ≥ 0)
    sill        :: Vector{Float64}   # face bed: max(z_i, z_j), or the SGS face table's lowest level
    flux        :: Vector{Float64}   # q (m²/s), standard flow's momentum state
    flux_Q      :: Vector{Float64}   # Q (m³/s), SGS's momentum state; zero otherwise
    collinear_i :: Vector{Int}       # Q-centring partner on cell_i's side (sign = orientation)
    collinear_j :: Vector{Int}       # … on cell_j's side
    skew_x, skew_y :: Vector{Float64}   # V̂ = n̂ − c·d̂ (dimensionless, |V̂| = sin θ), not an offset
    dx_m, dy_m  :: Vector{Float64}   # cell_i → cell_j in local metres (diagnostic)
    nf_x, nf_y  :: Vector{Float64}   # unit face normal, pointing from cell_i towards cell_j
end
```

**Sign convention:** `flux > 0` (and `flux_Q > 0`) is flow from `cell_j` to
`cell_i`. The face kernels form dWSE_n = WSE_i − WSE_j, so WSE_i > WSE_j gives
q < 0, a negative face volume `edge_vol[e]`, and the gather subtracts it from
cell i.

**Orientation is not geometric.** `cell_i < cell_j` follows the cell order,
which on A5 (and in Morton order on any mesh) is not aligned with any
direction. Never combine the stored fluxes of different edges without the
signs `_orient_collinear!` computes (it stores them in the sign of
`collinear_i`/`collinear_j`).

### `SGSTable`

Built by `build_sgs_tables!`, stored as columns of `mesh.array_vars`, read
per cell by `sgs_table`. Layout 4 (since 0.8.0): tables of an older layout
are refused by `initialise_flow_model` until rebuilt.

```julia
struct SGSTable
    elev_bins  :: Vector{Float64}   # level knots (n_bins)
    vol_curve  :: Vector{Float64}   # stored volume at each level (m³)
    area_curve :: Vector{Float64}   # wetted plan area at each level (m²)
    cell_area  :: Float64
    z_min      :: Float64           # lowest ground in the cell (the depth datum)
    z_max      :: Float64
    # one face table per adjacency slot, the same in both cells of the face;
    # row k at the level face_z0 + face_zr·((k−1)/(NF−1))², NF = SGS_FACE_LEVELS = 64
    face_z0    :: Vector{Float64}   # (n_slots) the face's sill = lowest activation level (m)
    face_zr    :: Vector{Float64}   # (n_slots) height of the tabulated range (m)
    face_A     :: Matrix{Float64}   # (NF × n_slots) flow area Σ dx·h (m²)
    face_P     :: Matrix{Float64}   # (NF × n_slots) wetted width (m)
    face_K     :: Matrix{Float64}   # (NF × n_slots) conveyance integral Σ dx·h^(5/3) (m^(8/3))
    wet_cx, wet_cy :: Vector{Float64}   # (n_bins) wetted-area centroid (m from the centre)
    face_C     :: Matrix{Float64}   # (NF × n_slots) critical integral Σ dx·h^(3/2) (m^(5/2))
end
```

Above the top level `face_apk` and `face_crit` continue the face tables
analytically with the full face width. The table's columns are adjacency
slots; a mesh whose valence exceeds the tables' slot count is refused for
SGS.

### Other structures

| Type | Where | What |
|---|---|---|
| `GhostEdge` | FloodModel.jl | One per unshared polygon side of a boundary cell: cell, width, distance, sill, momentum, inward neighbour, outward normal and midpoint offset (SWE), face-table slot and thalweg slope (SGS) |
| `BCType` | FloodModel.jl | `Closed`, `ZeroGradient` (open; normal-depth outflow under `--open-boundary normal`), `Critical`, `FixedWSE`, `FixedQ` (the last two reserved: they fall back to the cell's level) |
| `StepWorkspace` | FloodModel.jl | Per-step scratch reused across steps: face volumes, the momentum snapshot, the cell → edge CSR (`cptr`/`cedge`), the active-edge set, η-filter and momentum-damping arrays, SGS slots and flow-path arrays |
| `SWEWork` | swe_types.jl | SWE face geometry, boundary-face CSR, stage scratch and fluxes (struct of arrays) |
| `DiamondFluxTable` | DiamondFlux.jl | Per face: vertex indices and the four diamond coefficients; vertex records as a CSR |
| `SimOutput` | FloodModel.jl | Output path, interval, cell permutation, frame counter, statistics accumulator |
| `DeviceRun{K}` | device_run.jl | The device arrays of a run (`K` = `:std`, `:sgs`, `:swe`) |

**Run-level switches.** A few options are global `Ref`s set by
`run_flood_model` rather than `FlowState` fields: `SGS_CONVEYANCE`,
`SGS_PATH`, `SGS_CRITICAL` (`flow2d.jl`; read by `SGSOpts`),
`BOUNDARY_POSITIVITY` and `LIMITER_STATS` (`limiter_stats.jl`), and
`ACTIVE_MAX_FRACTION` (tests). A process therefore runs one configuration at
a time; tests that call the step functions directly must set them.

---

## 4. Extension Points

Every behaviour change needs a test that CI runs (§7), a CHANGELOG entry, and,
for a physics change, the old behaviour behind a flag until it is validated.

### Adding a mesh family

1. Write a generator that produces a GeoParquet file in the mesh contract
   (MESHES.md §1): corner-only polygons with bitwise-identical shared
   vertices, a `neighbours` column, the `flooda5` schema metadata with an ID
   scheme and `mesh_family`. Python generators follow `mesh_families.py`
   (`write_mesh`) or `dggs_families.py` (`VertexSnapper`); a Julia generator
   returns an `A5Mesh` as `CartesianGrid.jl` does.
2. That is enough for `--meshload`. To generate it in a run, add a
   `mesh_source` tag: parse the flags in `main()`, add a branch to
   `run_flood_model`'s mesh acquisition and to `_mesh_save_path`, list the
   new mesh-generation flags in `FO._DROP_FLAGS` (a rerun loads the embedded
   mesh) and document them in `print_help`.
3. Test it like `test/test_mesh_families.jl` / `test/test_dggs_meshes.jl`
   (adjacency against the library, geometry, a short run under each flow
   model) and add it to the `mesh_families_*` cases and to MESHES.md §2.

### Adding a flow formulation or a kernel option

A new option of an existing solver:

1. Add the state it needs to `FlowState` (appended, with a compatibility
   constructor; §3) or, for a run-level switch, a `Ref` as `SGS_PATH`. Add it
   to `initialise_flow_model`, `run_flood_model`, `scheme_options` (if a
   scheme should set it), `main()` (the flag), `print_help`, and the run
   record's `options`.
2. Put the arithmetic in `flow2d.jl` (scalar, `@inline`) and branch on it in
   the kernel through a type parameter of `StdOpts`/`SGSOpts`, never on a
   runtime value inside the kernel.
3. Keep the default bit-identical: `test/test_wp4_stage2.jl` compares the live
   steps with the frozen `reference_steps.jl`, `test/check_determinism.jl`
   across thread counts.
4. Make it run on the device path too (§6a, "Adding a pass"), or refuse it
   there in `DeviceRun` with an error.
5. If the kernel reads new state, extend `_active_edges!`'s skip condition: a
   face may be skipped only if visiting it would change nothing.

A new flow model (as `--flow-model swe` was added): a `FlowMethod` subtype,
its geometry and work arrays (built in `initialise_flow_model`, as
`SWEWork`), a step function called from `run_simulation!`, a `_cfl_dt`
method, velocities for output, a `DeviceRun` kind for the device path, and an
entry in `scheme_options` (SWE takes the legacy values: none of the
local-inertial options applies).

### Adding a water source type

1. Define a struct `<: AbstractSource` with a `cell_index` field in
   `boundaryinputs/sources.jl`.
2. Implement `apply_source!(state, src, t, dt)` (add volume to
   `state.volume[src.cell_index]`), `cumulative_volume(src, t)` (for the mass
   balance), `source_label(src)` and `_src_volume(src, t, dt)` (the volume
   over the step, `surfacewater/device_run.jl`: used for the conservation
   accounting and by the device path).
3. Construct it in `run_flood_model` from a new CLI flag; if the flag reads a
   file, add it to `_run_inputs`.
4. `DeviceRun` accepts only the known source types: add the new one there.

### Adding a boundary condition type

1. Add a value to `BCType` (FloodModel.jl) and its names to
   `BCType_from_string` (`--bc-file`, `.bci`).
2. Give it a ghost level in `_ghost_wse` (all float types: inside `@fp T`).
   The ghost-face kernels (`_ghost_std_k!`, `_ghost_sgs_k!` and the CPU
   passes) call it; change them only if the flux itself differs.
3. Map it to an SWE boundary code in `_swe_bc_code` (or add a code to
   `swe_types.jl` and handle it in `_swe_bnd_k!`).
4. Test it in `test/test_open_boundary.jl`.

`FixedWSE` and `FixedQ` exist as values but have no time-series input yet:
`_ghost_wse` returns the cell's own level for them.

### Adding a time-series format

Define a struct `<: AbstractTimeSeriesReader` in
`boundaryinputs/timeseries_io.jl`, implement `read_timeseries(reader) →
Dict{String, Tuple{Vector{Float64}, Vector{Float64}}}` (series name →
(t in s, Q in m³/s)) and recognise it in `auto_timeseries_reader`.
`InflowPoint` construction and `parse_bci_file` then use it unchanged.

### Adding a command-line flag

Flags are popped in `main()`; leftovers are an error. For `--rerun` to
reproduce a run: a boolean flag goes in `FO._BOOL_FLAGS`; a mesh-generation
or output flag in `FO._DROP_FLAGS`; a flag that reads a file in `_run_inputs`
(so the file is embedded in the output). `test/test_output_format.jl` checks
that a rerun is bit-identical. Flags that only change how the run gets to
the same state (the prepared mesh's `--prep*`) go in `FO._DROP_FLAGS` too.

### Adding an output variable

1. Compute it on `FlowState` (or from it) and add it to `_write_frame!`
   (cell vectors go through `_to_file_order`). On a device backend, make sure
   `_device_sync!` brings back what it is computed from.
2. Describe it in `io/variables.toml` (and regenerate the viewers'
   `about.json`).
3. Readers need no change (`FO.read_frame`/`read_var` take any variable
   name); add it to DATA_FORMATS.md §2.

### Adding a viewer variable

The globe viewers draw frame variables (from the output or a live run),
derived hazard variables and statistics over the run:

- **A frame variable**: add it to `_web_vis_frame` (live, FloodModel.jl),
  `_WEB_REPLAY_VARS` (`web_replay.jl`) and `WEB_VARS`
  (`viewer-common/js/local/localrun.js`), then an entry in `VARS`
  (`viewer-common/js/app.js`: label, unit, source, colour mode, palette,
  `kind: 'frame'`). Both engines pick it up.
- **A derived (hazard) variable or a statistic**: add it to
  `analysis/hazard.jl` (`HAZARD_VARS`, `STAT_VARS`) **and** its JavaScript
  port `viewer-common/js/local/hazardcalc.js`, then to `VARS`.
  `test/test_vis_local.jl` checks the two against each other (regenerate its
  fixture with `test/vis_local_fixture.jl --write`).
- Describe it in `io/variables.toml` and regenerate `about.json`. Test the
  JavaScript with `node --test` (`viewer-common/test/`).

### Adding a test case

Add a `Case` in a new `cases/registry/<name>.jl` (helpers prefixed with the
case's abbreviation): preparation steps that generate the case's own inputs
under `{case}` (never share a derived DEM or mesh between cases), jobs,
`analyse`, physical checks, tolerances and a `doc` reference into
TEST_CASES.md. Record its expected values with `cases/run.jl baseline CASE`
(and say so in the CHANGELOG); give it the `smoke` tier only if it runs in
seconds, since the smoke tier runs in CI.

### Superseded extension point

Until 0.2.x this section described adding a directional-bias correction (a
new face gradient or momentum representation in `step_standard!`). Since
0.3.0 the `--scheme recommended` combination is the default and new
hydraulics are kernel options as above: `LEGACY.md` §A1.

---

## 5. Python Components

All Python runs in PyCall's Python (Julia's Conda.jl environment, with its
`Library\bin` on PATH; `A5Grid._find_python`, `A5Grid.PYTHON_CMD[]`). Call
it from Julia, not straight from a shell. Mesh generation runs Python as a
subprocess that writes a GeoParquet file, which Julia then loads; single A5
cell queries go through PyCall.

| Script | Run by | Libraries | Output |
|---|---|---|---|
| `mesh/a5_bridge.py` | `A5Grid.mesh_for_aoi` (`mesh_for_aoi`, `check`) | pya5 0.x or 1.x (one code path per major version), shapely, geopandas, pyarrow | A5 mesh, with neighbour lists and the ID scheme in the metadata |
| `mesh/dggs_families.py` | `DGGSGrid.dggs_generate` | h3; dggal (IGEO7, ISEA3H, HEALPix, rHEALPix) | DGGS mesh; adjacency checked against the library's own |
| `mesh/mesh_families.py` | the user, then `--meshload` | shapely, geopandas | planar meshes (`hex`, `rotcart`, `voronoi`, `import`) |
| `mesh/crs_ops.py` | `mesh_families.py import` | pyproj, shapely | one coordinate operation to WGS 84 for a file's whole extent, as `mesh/CRSOps.jl` chooses it (0.13.0) |
| `mesh/migrate_mesh_ids.py` | `julia setup.jl --migrate-meshes` | pya5 1.x | the same mesh with pya5 1.x IDs |
| `mesh/mesh_io.py` | `A5Grid.load_mesh_columns` (`read`), `save_mesh_geoparquet` (`write`) | pyarrow, numpy; shapely and geopandas for polygons outside the fast paths and the GeoParquet metadata | a mesh's columns as raw arrays in a temporary directory, or the GeoParquet file from them |

A5-specific conventions (16-digit zero-padded hex IDs and `_norm_cell_id`,
the dual sublattice, compact `grid_disk` results, pya5 0.x and 1.x) are in
A5_QUIRKS.md §1–§3 and §11. The bridge details formerly given here, written
for pya5 0.x: `LEGACY.md` §A3.

---

## 6. Thread Safety and Determinism

- **Simulation steps** are safe under any thread count and give the same
  results at any thread count (since 0.2.0). Every pass is either a per-face
  kernel that writes only its own face's slots, or a per-cell gather over the
  cell → edge CSR in edge order (volume update, positivity totals,
  velocities, cell vectors), so there are no shared writes, no atomics, and
  sums are taken in the order of a serial loop. Q-centring reads a
  start-of-step snapshot of the momentum array. Loops use Polyester
  `@batch per=core` (non-allocating; `per=core` avoids spinning on every
  logical core); functions called inside must accept `AbstractVector`
  (Polyester passes `PtrArray`s), and a closure must not capture a variable
  assigned in only one branch (it is boxed and every access becomes
  type-unstable). `test/check_determinism.jl` (1 against 4 threads in CI)
  and `test/test_wp4_stage2.jl` (the live steps against
  `reference_steps.jl`) check this.
- **Active edges** — Phase A visits only the faces that can change: those of
  cells holding water, last step's set (so a face that has just dried is
  visited once more and zeroed by the kernel) and faces that can carry flow
  while dry (none on normally built meshes). A full pass runs on the first
  step, when elevations, sills or areas change, and while more than half the
  cells hold water. The gather still covers every face, so the result is that
  of a full pass. See `_active_edges!`; any new state a face kernel reads must
  be covered by its skip condition. Geometry changes are counted, not
  detected: code that changes the beds, sills or cell areas of a state that
  has already stepped calls `geometry_changed!(state)` (a version counter in
  the workspace; until 0.29.0 a key of three array sums, taken every step).
- **Per-cell passes outside the step** — the local CFL rate
  (`_cfl_dt_local`: `_cfl_rate_k!` for standard flow, the per-cell body
  `_cfl_cell_rate` for SGS; the maximum taken over chunks, order-free), the
  depth sync of the run loop and of the sources (`_sync_depths!`:
  `_depth_std_k!`, `_depth_sgs_k!`), rain (`_rain_k!`, `_rain_field_k!`) and
  the wet-cell count of the active set (`_count_wet`, integer sums) run on the
  CPU threads with the device's kernel bodies; point sources stay serial
  (their order matters where two share a cell).
- **Cell order** — cells are permuted into Morton order before the flow
  model is built (`--cell-order spatial`, the default; output in file
  order). This changes round-off, and the local-inertial solvers amplify
  round-off at wet/dry thresholds (HYDRAULICS.md §15.5): to compare results
  bit for bit across code changes use `--cell-order file`. Legacy Q-centring
  (`--q-centre-mode legacy`, $`\theta < 1`$) depends on the edge orientation, so the
  file's order is kept for it.
- **Open boundaries (Phase D)** run serially on the CPU in ghost-edge order;
  the order is part of the result (§6a).
- **Mesh generation and DEM sampling** — use `--threads 1`. With
  `--crs-op per-point`, `sample_dem_mean!` and `build_sgs_tables!` create GDAL
  coordinate transformations (`ArchGDAL.createcoordtrans`) inside
  `Threads.@threads` loops while PyCall is loaded (since 0.13.0 the default
  runs the pinned pipelines, in Julia or through PROJ objects made once per task, `mesh/CRSOps.jl`), and a garbage collection on a non-main thread during such a call
  has crashed with a low-level fault (`EXCEPTION_ACCESS_VIOLATION` from a
  PyCall finaliser). Two such loops were made serial (`_shared_edge`, the SGS
  edge-sill loop); the two above still run threaded and usually succeed with
  `--threads auto`, but not always: if mesh generation crashes with a fault
  rather than a Julia error, rerun it with `--threads 1`.
- **A5 cell queries** (`lonlat_to_cell`, …) take a `ReentrantLock` around
  PyCall.
- **The web viewer's server** runs on Julia's interactive thread pool; the
  time loop yields once per step so requests are served between steps.
- **Compute backends** — §6a.

## 6a. Compute Backends (CPU threads and GPUs)

Every flow model (`standard`, `sgs`, `swe`) runs on the CPU or on an NVIDIA
GPU from one code base (`--backend cpu|gpu|ka-cpu`; `run_flood_model(...;
backend = :cpu | :gpu | :ka_cpu)`), since 0.3.1.

**Kernel bodies and launchers** (`surfacewater/backend.jl`). Each per-step
pass is an `@inline` body `body(i, args...)` for one cell, face, boundary
face or mesh vertex, writing only the slots that index owns. `args` is a
`NamedTuple` of arrays and scalars. `foreach_index!(backend, n, body,
args...)` launches it:

| Backend | What runs | Used for |
|---|---|---|
| `CPUThreads()` | Polyester `@batch per=core` | the default; the reference path |
| `KADevice(CUDABackend())` | a KernelAbstractions kernel on the GPU | `--backend gpu` |
| `KADevice(KernelAbstractions.CPU())` | the device code path on the CPU | `--backend ka-cpu`; tests without a GPU |

`on_host_order!` runs a short loop whose order matters (point sources, open
boundaries) on one device thread. Reductions (`_minimum`, `_maximum`,
`_dot_sum`) keep the serial order on host arrays and use the device's own
reductions on GPU arrays. CUDA.jl is loaded only for `--backend gpu`
(`_cuda_backend()`), and the GPU run is entered through `Base.invokelatest`
so that it sees CUDA.jl's methods; CPU runs and CI need neither CUDA nor a
GPU.

**Data on the device.** `_swe_args`, `_std_device_args` and
`_sgs_device_args` gather everything a solver's passes touch into one
NamedTuple; `to_device` adapts it (CuArrays on a GPU; the same Arrays on the
CPU backends). Structures a GPU cannot hold are converted first: the edge
list and diamond table become NamedTuples of arrays (`_edge_view`,
`_dtab_view`), `BitVector`s become `Vector{Bool}`, ghost edges become
struct-of-arrays, and the per-cell SGS tables are packed into padded
arrays, read through `_tab(tables, i)` (the `SGSTable` on the CPU, a
NamedTuple of views on a device), so the A5Grid lookups run unchanged.
Never put the same array into a device NamedTuple under two names: `Adapt`
would make two device copies. Alias after the transfer instead (see
`_sgs_step!`).

**The run loop on a device** (`surfacewater/device_run.jl`). `DeviceRun{K}`
(K = `:swe`, `:std`, `:sgs`) holds the device arrays for the whole run. Each
step computes Δt, rainfall, point sources, the depth sync and the step on
the device. The host `FlowState` is brought up to date
(`_device_sync!`) only where it is read: output frames, statistics, the
visualiser, the every-50-steps log line, the debug lines and the end of the
run.

**Supported on a device:** the options of `--scheme recommended` and `v0.2`
(and `legacy` with `--cfl-mode local`): edge momentum, the local CFL, any
Q-centring mode and face gradient; η filter, momentum damping, positivity
at boundaries; the three source types (`InjectionPoint`, `RainPoint`,
`InflowPoint`); open, closed and critical boundaries; both source orders;
SGS momentum (`--sgs-momentum advection`, 0.22.0: the CPU's bodies, with the
boundary sides as flat arrays read through `_sgs_mom_side`).
Refused with an error: `--momentum-model cell|blend`, `--cfl-mode legacy`
(it needs a sort), `--limiter-stats`, other source types.

**Order-dependent passes.** Point sources are added on one device thread,
in source order. Open-boundary outflow (Phase D) on the CPU walks the ghost
edges in order and reads a neighbour's volume after earlier ghost edges have
changed it, so the order is part of the result. The device runs it in
dependency levels (`_ghost_schedule`): each edge one level after the latest
earlier edge that touched its cell or its interior neighbour, the levels in
order, the edges of a level in parallel, and the outflow volumes summed in
edge order — which reproduces the CPU loop exactly. With
`--open-boundary normal` (inward neighbours) there are a handful of levels
(4 on a $`360 \times 360`$ grid); with `legacy` the neighbours run along the boundary
and the levels approach one per edge.

**Throughput** (`benchmarks/run.jl --sections step`, measured with 0.6.0:
all cells wet, Cartesian $`n \times n`$, at least $`10^{8}`$ cell-steps timed per grid;
million cell-steps per second; Xeon E-2278G, 8 cores / 16 threads, against
an RTX 4000 SFF Ada, whose FP64 rate is 1/64 of FP32; GPU columns
Float64 / Float32; `benchmarks/results/c002it-windows.json`):

| cells | standard CPU | standard GPU 64 / 32 | SWE CPU | SWE GPU 64 / 32 |
|---|---|---|---|---|
| 65 536 | 10.5 | 25 / 27 | 3.3 | 18 / 26 |
| 262 144 | 9.6 | 64 / 60 | 3.4 | 27 / 54 |
| 1 048 576 | 8.7 | 81 / 203 | 3.5 | 32 / 70 |
| 4 194 304 | 8.3 | 113 / 214 | 3.4 | 36 / 83 |

Float32 doubles the GPU rate from about $`10^{6}`$ cells (standard) and $`2.5 \cdot 10^{5}`$
cells (SWE); on smaller grids the fixed cost per step dominates and the
precision makes little difference. Repeated runs vary by about 15%
(standard, $`1024^2`$, GPU Float64: 81–97). Timings of fewer than about $`10^{7}`$
cell-steps on the GPU are unreliable (hence `--min-cellsteps`). CPU thread
scaling at $`1024^2`$ (section `threads`): standard 3.1, 5.1, 7.7, 8.7, 9.3
Mc·s/s at 1, 2, 4, 8, 16 threads; SWE 0.85, 1.4, 2.3, 3.1, 3.1.

In a continuous run the GPU overtakes the CPU at about $`10^{5}`$ cells; below that,
launch latency (about 20 launches per standard step with the default
options) dominates. Dry cells cost nothing on the CPU (active-edge set, §6)
but are still visited on the GPU, so a mostly dry domain moves the crossover
upward. Rerun the suite on your own hardware (`benchmarks/`,
`notebooks/05_performance.ipynb`): FP64 throughput varies a lot between GPUs.

**Float32** (`--precision float32`, 0.6.0, SGS since 0.21.0;
`surfacewater/precision.jl`). For every solver on a device backend
(`KADevice(ka; precision = Float32)`; SGS momentum included since 0.22.0);
the CPU-thread path is always Float64. The kernel bodies are generic in the float type: literals and
physical constants inside `@fp T …` are converted to `T`, which is the
identity for Float64, so the Float64 code is unchanged. Three things keep
Float32 usable:

- *Levels relative to a local datum* (`RelLevels`). A water level z + h at
  100 m elevation has $`10^{-5}`$ m resolution in Float32, more than the level
  differences that drive flow. The bodies therefore never form z + h: they
  take level differences as (bed difference) + (depth difference), with the
  bed differences (`zsi`, `zsj`, `dzadj`, `zva`, `zvb`, … from
  `_rel_offsets`; `dzadj`, `dzji`, `dsill`, `gdz` for SWE) computed once in
  Float64 and then stored in Float32. Results do not depend on the
  elevation datum (`test/test_precision.jl` P4, P11). Float64 keeps the original
  arithmetic (`AbsLevels`); all level arithmetic goes through helpers that
  dispatch on the mode (`_edge_levels`, `_diamond_dn`, `_swe_face_z`, …).
  SGS (`sgs_device.jl`): each cell's tables are packed relative to its own
  datum $`d`$, its lowest ground `z_min` (`_sgs_flat(…; rel = true)`:
  `elev_bins`, `z_min`, `z_max` and the faces' sills `face_z0` less $`d`$, in
  Float64; the face tables' A, P, K, C are already functions of the height
  above the sill, and the volume and area curves hold no level), so a
  cell's level is its height above its lowest ground. A face works in cell
  i's datum, with `dzji` $`= d_j - d_i`$ and `sill_r` $`=`$ sill $`- d_i`$; the WSE
  gradient with `dzadj` $`= d_j - d_i`$; a boundary side with `g_sill_r`,
  `g_dnb`, `g_zc`, `g_znb` (`_sgs_rel_offsets`; helpers `_sgs_sill`,
  `_sgs_j2i`, `_sgs_i2j`, `_sgs_gsill`, `_sgs_gnb`, `_sgs_gz`). The flow path
  at the face's level reads cell j's table at that level in j's datum, the
  critical limit the face table at the upstream level. The table lookups
  (`wse_from_volume`, `face_apk`, `face_crit`, `wet_centroid`,
  `wetted_area_from_wse`) work in the table's float type and datum. The SGS
  momentum passes (`sgs_momentum.jl`) use the same helpers: the flow path's
  level in cell j's datum through `_sgs_i2j`, the sill and j's lowest ground
  in i's datum through `_sgs_sill` and `_sgs_j2i`; their velocities, inflow
  momentum and lever arms are Float32, the cell volumes they divide by
  Float64 converted at the read.
- *Volumes and mass totals in Float64.* `_to_precision` converts the device
  arguments but keeps `volume`, the SWE stage volumes and the boundary and
  clamp totals (`_KEEP_F64`); sums run in `eltype(volume)`. Rain falls on
  the Float64 cell areas at Float64 rates (`DeviceRun`: the numbers the
  host's accounting uses). The positivity limiter's outflow totals (`out`;
  SGS `pos_out`) are Float64 too — the exact sum of a cell's Float32
  outflows — and in Float32 the limiter multiplies its scale by
  $`1 - 8\,\varepsilon_{32}`$ (`_pos_margin`), so a flux rounded up cannot draw a cell
  below zero (the gather's clamp would then add volume); the η filter's own
  limiter (`_ef_out_k!`) does the same. Float32 runs of every flow model
  therefore conserve mass to Float64 round-off ($`10^{-14}`$ relative;
  `test/test_precision.jl` P3, P10, P15). (Standard flow and SWE in
  0.6.0–0.25.2: $`10^{-12}`$–$`10^{-8}`$, LEGACY.md §A8.)
- *Round-off-scaled thresholds* where Float64 used $`10^{-10}`$
  (`_ghost_above`, `_fit_reg`).

Output files are Float64 in either precision.

**Precision and agreement.** The device path run on the CPU in Float64 is
bit-identical to `CPUThreads` for all three solvers (`test/test_backend.jl`,
in CI). On the GPU, single steps agree to round-off ($`10^{-15}`$ relative); over a
run the local-inertial solvers amplify round-off at wet/dry thresholds (depth
rms $`10^{-8}`$–$`10^{-6}`$ m on a rained plane over 1 h, shrinking with time), as they do
between thread counts with a different cell order (HYDRAULICS.md §15.5).
Carlisle res 18, 6 h (`--cell-order file`; measured with 0.3.x): on the
Cartesian 20 m mesh the GPU run matches the CPU to $`3 \cdot 10^{-11}`$ m in every frame;
on A5 the two agree to $`10^{-9}`$ m for 30 min, then diverge locally by up to
1–2 m — exactly as a CPU run in Morton cell order diverges from one in file
order, in the same cells and at the same times — while total storage stays
within $`3 \cdot 10^{-4}`$ (CPU reordering: $`5 \cdot 10^{-4}`$). At this size (30 000 cells) the GPU
is slower than 16 CPU threads for standard flow (115 vs 41 s, 50 s of it
compilation) and faster for SWE (191 vs 583 s). (The 0.3.x SGS timing:
`LEGACY.md` §A7.)

Float32 against Float64, whole runs (`benchmarks/run.jl`, section
`carlisle`, measured with 0.6.0; forcing of the `carlisle` case; differences
at the end of the run, against the CPU run unless stated):

| mesh, duration | model | config | wall s | storage ratio − 1 | CSI (0.1 m) | rms Δh wet, m | max Δh, m | conservation |
|---|---|---|---|---|---|---|---|---|
| A5 res 18, 6 h | standard | GPU Float64 | 115 | $`-9 \cdot 10^{-5}`$ | 0.9981 | $`2.5 \cdot 10^{-2}`$ | 0.74 | $`2 \cdot 10^{-14}`$ |
| | | GPU Float32 | 121 | $`-1.4 \cdot 10^{-4}`$ | 0.9969 | $`2.7 \cdot 10^{-2}`$ | 0.75 | $`1 \cdot 10^{-11}`$ |
| A5 res 18, 6 h | SWE | GPU Float64 | 191 | $`-9 \cdot 10^{-13}`$ | 1.0000 | $`3 \cdot 10^{-5}`$ | $`2 \cdot 10^{-3}`$ | $`5 \cdot 10^{-16}`$ |
| | | GPU Float32 | 171 | $`2 \cdot 10^{-8}`$ | 1.0000 | $`3 \cdot 10^{-4}`$ | $`2 \cdot 10^{-2}`$ | $`2 \cdot 10^{-12}`$ |
| Cartesian 20 m, 6 h | standard | GPU Float64 | 89 | $`2 \cdot 10^{-15}`$ | 1.0000 | $`4 \cdot 10^{-13}`$ | $`3 \cdot 10^{-11}`$ | $`3 \cdot 10^{-14}`$ |
| | | GPU Float32 | 92 | $`2 \cdot 10^{-7}`$ | 1.0000 | $`5 \cdot 10^{-5}`$ | $`3 \cdot 10^{-3}`$ | $`9 \cdot 10^{-12}`$ |
| Cartesian 20 m, 6 h | SWE | GPU Float64 | 232 | $`-3 \cdot 10^{-10}`$ | 1.0000 | $`2 \cdot 10^{-5}`$ | $`1 \cdot 10^{-3}`$ | $`1 \cdot 10^{-14}`$ |
| | | GPU Float32 | 221 | $`1 \cdot 10^{-5}`$ | 0.9999 | $`8 \cdot 10^{-4}`$ | $`4 \cdot 10^{-2}`$ | $`9 \cdot 10^{-13}`$ |
| Cartesian 5 m, 1 h | standard | GPU Float64 | 103 | $`2 \cdot 10^{-14}`$ | 1.0000 | $`2 \cdot 10^{-11}`$ | $`6 \cdot 10^{-9}`$ | $`4 \cdot 10^{-15}`$ |
| (582 012 cells; CPU 328 s) | | GPU Float32 | 94 | $`-2 \cdot 10^{-8}`$ | 0.9999 | $`9 \cdot 10^{-6}`$ | $`5 \cdot 10^{-4}`$ | $`1 \cdot 10^{-8}`$ |
| Cartesian 5 m, 1 h | SWE | GPU Float64 | 893 | (reference) | | | | $`2 \cdot 10^{-14}`$ |
| | | GPU Float32 | 388 | $`-9 \cdot 10^{-9}`$ | 0.9999 | $`2 \cdot 10^{-4}`$ | $`5 \cdot 10^{-2}`$ | $`9 \cdot 10^{-13}`$ |
| A5 res 18 (SGS tables), 6 h | SGS | GPU Float64 | 127–149 | $`5 \cdot 10^{-6}`$ | 0.9911 | $`6.8 \cdot 10^{-3}`$ | 0.55 | $`1 \cdot 10^{-13}`$ |
| (CPU, 4 threads: 752 s) | | GPU Float32 | 127 | $`-3 \cdot 10^{-7}`$ | 0.9905 | $`7.7 \cdot 10^{-3}`$ | 0.58 | $`1 \cdot 10^{-12}`$ |
| A5 res 18 (SGS tables), 6 h | SGS `advection` | GPU Float64 | 201 | $`2 \cdot 10^{-5}`$ | 0.9880 | $`9.7 \cdot 10^{-3}`$ | 0.66 | $`2 \cdot 10^{-13}`$ |
| (CPU, 16 threads: 899 s) | | GPU Float32 | 195 | $`3 \cdot 10^{-5}`$ | 0.9918 | $`8.3 \cdot 10^{-3}`$ | 0.48 | $`1 \cdot 10^{-12}`$ |

Float32 changes storage by at most $`10^{-5}`$ where the Float64 GPU run itself
reproduces the CPU (Cartesian meshes, SWE), with depth differences of
millimetres to a few centimetres at single cells and no more than 0.05% of
cells differing by over 1 cm. On A5 with the standard solver the Float32
run differs from the CPU run as much as the Float64 GPU run does (4% of
cells by over 1 cm, in both): there the round-off amplification, not the
precision, sets the difference. Each GPU process spends 40–50 s compiling
kernels (`wall_first5_steps_s` in the run summary), which is most of the
wall time of the small runs above; FP64 throughput varies a lot between GPUs
(1/64 of FP32 on most workstation and consumer cards), so the Float32 gain
should be measured per machine. The conservation column of the standard and
SWE Float32 rows is 0.6.0's, with the rain on Float32 areas and standard
flow's limiter totals in Float32 (`LEGACY.md` §A8); those rows have not been
measured again since, and the tests of the present arrangement give
$`10^{-15}`$ (`test/test_precision.jl` P3, P15).

The SGS rows were measured with 0.21.0 on another machine (RTX 4000 SFF Ada,
`carlisle_a5_res18_sgs.parquet`, `--inflow-bci carlisle_wgs84.bci --rainfall 10
--sim-duration 21600 --dt-max 10`; the GPU Float64 wall time over three
runs, with other jobs on the machine). SGS behaves as standard flow on A5: the Float32 run differs from the
CPU run as much as the Float64 GPU run does (2.5% and 2.1% of cells by over
1 cm, at most 0.58 and 0.55 m at single cells), and from the Float64 GPU run
by as much again. On the cases `sgs_pool` (6 h) and `channel_constriction`
(4 h) on the GPU, where Float64 GPU and CPU agree to $`10^{-13}`$ m, Float32 is
within $`3 \cdot 10^{-6}`$ and $`5 \cdot 10^{-6}`$ m of them, storage within $`10^{-6}`$. At
30 000 cells the GPU steps are bound by kernel launches, so Float32 gains no
time; the Float64 GPU run of 0.21.0 is bit-identical to that of 0.20.3.

The SGS `advection` rows (`--sgs-momentum advection`, the same command
otherwise) were measured with 0.22.0 on the Xeon E-2278G and RTX 4000 SFF
Ada, with other jobs on the machine (the CPU time most affected). The flow
speed in the time step adds 3% steps (19 207 against 18 595). Compilation
aside, the three extra passes and the longer face kernel take the GPU about
1.5 times as long as without momentum: 141 against 88 s in Float64, 138
against 94 s in Float32 (CPU, 16 threads: 895 against 587 s). Compilation
takes 57–60 s against 45–48 s. As without momentum, Float32 and Float64 on
the GPU differ from the CPU run by round-off amplified on A5, about equally
(2.9% and 3.0% of cells by over 1 cm, storage within $`3 \cdot 10^{-5}`$). On the cases `channel_constriction`, `channel_transition`,
`channel_jump` and `dam_break_1d` the GPU in Float64 matches the CPU to
$`3 \cdot 10^{-11}`$ m in depth in every frame. In Float32 the channels' mean levels
move by at most $`3 \cdot 10^{-6}`$ m (single cells by up to $`2 \cdot 10^{-4}`$ m). Stoker's bore moves by 0.9 m on 25 m cells and its
plateau by up to 1.4 mm. Every check passes or fails as on the CPU
(HYDRAULICS §9.8).

**Adding a pass** (or a phase to an existing solver): write the body in the
solver's `*_device.jl` (or `kernels.jl`), make the CPU function call it
through `foreach_index!(CPUThreads(), ...)`, add its arrays to the solver's
device-args builder, and call it from the device driver (`_std_step!`,
`_sgs_step!`, `_swe_stage!`) in the same place as in the CPU step. Bodies
must not allocate, call `@info`/`error` with interpolated strings, read
global `Ref`s, or dispatch on runtime values (use `Val` or type parameters).
Write literals inside `@fp T …`, form levels only through the level helpers,
and keep volume sums in `eltype(volume)`. `test/test_backend.jl` must stay
bit-identical on `KADevice(CPU())`, `test/test_precision.jl` must pass, and
so must the frozen-reference test.

---

## 7. Testing and CI

**Running tests.** From the repository root, with `FLOODA5_NO_VIS=1` (stubs
GLMakie) and either the full project (`--project=.`) or the minimal headless
one (`--project=ci`, fast to load):

```bash
bash ci/run_tests.sh .                                  # the CI set (Git Bash); default project: ci
FLOODA5_NO_VIS=1 julia --project=. test/test_wp0_regressions.jl   # one file
julia --project=. -t 1 test/check_determinism.jl        # compare FINGERPRINT lines with -t 4
(cd visualisation/viewer-common && node --test test/*.test.js)    # viewer JavaScript
julia --project=. cases/run.jl run point_spread_smoke && julia --project=. cases/run.jl check point_spread_smoke
```

Tests include `FloodModel.jl` with `ENV["FLOODMODEL_INCLUDE_ONLY"] = "1"` and
build small meshes in-process (mostly Cartesian), so most need no data files
or mesh generation; pya5 must still be importable.

**CI** (`.github/workflows/ci.yml`, on pushes to `main` and on pull requests,
once per push; other branches on request with `gh workflow run ci.yml --ref
BRANCH`): Ubuntu, Julia 1.12, a matrix over pya5 0.7.3 and
1.0.0, Python packages from `ci/python-requirements.txt` (with h3 and DGGAL;
`FLOODA5_REQUIRE_DGGS=1` makes a missing DGGS library a failure). It runs
`ci/run_tests.sh ci`, which runs every file below even if one fails, then
the viewer's `node --test`, and then the thread-determinism check (1 against
4 threads; the `FINGERPRINT` lines must be identical).

| Area | Files (all in `test/`) |
|---|---|
| Version, regressions | `test_version.jl` (version string in VERSION, FloodModel.jl, README badge, CHANGELOG), `test_wp0_regressions.jl` (correctness fixes, lake at rest under every flux/momentum option) |
| Meshes and DEM | `test_pya5_compat.jl` (pya5 0.x/1.x, ID schemes), `test_mesh_families.jl` (planar families), `test_dggs_meshes.jl` (DGGS families), `test_dem_registration.jl` (pixel-centre sampling), `test_edge_geometry.jl` (`_edge_geometry`) |
| SGS | `test_sgs_general.jl` (tables on a hexagonal mesh, slot order), `test_sgs_pixels.jl` (`--sgs-sampling pixels`), `test_sgs_unit.jl` (lookups, a 5-cell chain), `test_sgs_edge_ra_tables.jl` (face tables, critical-flow limit), `test_sgs_connectivity.jl` (connectivity, flow-path geometry) |
| Scheme and hydraulic options | `test_default_scheme.jl` (`--scheme`), `test_qcentre.jl` (Q-centring orientation), `test_wp1_vector_friction.jl`, `test_wp2_momentum_limiters.jl`, `test_limiter_stats.jl`, `test_eta_filter.jl`, `test_momentum_damping.jl`, `test_noc_correction.jl` (WLSQ gradient), `test_gradient_direction.jl`, `test_mirror_symmetry.jl`, `test_cell_momentum.jl` |
| Solvers and backends | `test_swe_reference.jl` (SWE), `test_wp4_equivalence.jl` (fast paths `===` the code they replaced), `test_wp4_stage2.jl` (live steps against `reference_steps.jl`, cell order, active edges), `test_threaded_passes.jl` (the threaded CFL, depth-sync, rain and wet-count passes against the serial loops; the geometry-version counter), `test_startup_equivalence.jl` (start-up builders against the code they replaced), `test_prepare_mesh.jl` (`prepare_mesh` + `assemble_state` against `reference_init.jl`, also through a prepared file), `test_prepared_file.jl` (prepared file: no file, cold, warm runs identical; invalidation; builder digest), `test_warm_mesh.jl` (the mesh from the prepared file: `MeshData` against `A5Mesh`, warm runs without an `A5Mesh` identical, output `/mesh` included), `test_backend.jl` (device path on the CPU bit-identical), `test_precision.jl` (Float32) |
| Sources and boundaries | `test_inflow_point.jl` (hydrographs, `.bdy`/`.bci`), `test_open_boundary.jl` (ghost edges, BC types, outflow, mass balance) |
| Output and analysis | `test_output_format.jl` (format 2, run record, `--rerun` bit-identical, format-1 reader), `test_run_statistics.jl` (`/statistics`), `test_analysis.jl` (runs `test/analysis/test_*.jl`) |
| Visualisation | `test_replay.jl` (replay data), `test_vis_server.jl` (protocol 2), `test_keys.jl`, `test_vis_live.jl` (a live run with the server), `test_vis_local.jl` (browser-side reader against the server), `test_plots.jl` (FP without CairoMakie) |
| Cases and notebooks | `test_cases.jl` (registry well formed; the smoke tier end to end against its expected values), `test_notebooks.jl` (notebooks committed stripped, `nbtools.jl`) |

**Not in CI** (run by hand): the `standard` and `full` case tiers (after a
change that can move results: `cases/run.jl run CASE --fresh`, then `check`);
`test/test_plots_render.jl` (CairoMakie); `visualisation/viewer-common/tools/smoke.mjs`
(both engines in a headless browser); `test/benchmark_baseline.jl` and
`benchmarks/run.jl`; and the diagnostic and audit scripts in `test/`
(`audit_*.jl`, `diag_*.jl`, `diagnose_*.jl`, `wp1_metrics.jl`,
`wp2_checkerboard.jl`, `test_point_spread.jl`, `test_planar_symmetry.jl`,
`test_octagonal_anisotropy.jl`, `check_boundary_proximity.jl`, …), most of
them thin wrappers over `FA`. Pre-0.3.0 run scripts are in `test/archive/`
and rely on the defaults of that time. The former test table and the history
of the diagnostic scripts: `LEGACY.md` §A5.

**Results that must not move.** Performance and refactoring changes must keep
Float64 results bit-identical: compare determinism fingerprints, and compare
Carlisle outputs frame by frame against `main` with `--cell-order file`.

---

## History

| Version | Change | LEGACY.md § |
|---|---|---|
| 0.1.0–0.2.x | Directional-bias corrections (gradient correction, diamond face gradient, cell-vector momentum) as the main extension point; superseded as the default path by `--scheme recommended` (0.3.0) | §A1 |
| ≤ 0.2.x | Step phases with a serial `dV` scatter, a short include list, per-edge SGS curves (`flow_area_from_wse`, …); replaced by kernels and per-cell gathers (0.2.0), face tables (0.7.0–0.8.0) | §A2 |
| 0.1.0–0.9.3 | A5 bridge details written for pya5 0.x (now A5_QUIRKS.md) | §A3 |
| ≤ 0.9.3 | `FlowState` listing grouped around the directional-bias work, ending at field 36 | §A4 |
| 0.1.x–0.4.x | Test table and the directional-bias and Cartesian-branch diagnostic scripts | §A5 |
| 0.4.1 | `test/` analysis scripts moved onto `FA` | §A6 |
| 0.3.x | GPU against CPU timing for SGS on Carlisle (SGS reworked in 0.7.0) | §A7 |
