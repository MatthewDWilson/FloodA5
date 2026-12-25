# FloodA5 — Data Formats

The files FloodA5 reads and writes, as of version 0.9.8: the GeoParquet mesh
file (§1), the HDF5 simulation output (§2) and checkpoint (§2b), the hydrograph and boundary
inputs (§3–§5), the protocol and configuration of the web globe viewers
(§6–§7), and the prepared-mesh file kept beside a mesh (§8). Earlier layouts are listed at the end of each section, with the
full detail in `LEGACY.md` §D.

---

## 1. GeoParquet Mesh File

One file format for every mesh family — A5, the other discrete global grids
(H3, IGEO7, ISEA3H, HEALPix, rHEALPix), Cartesian grids (including grids
aligned cell for cell with a DEM raster) and the planar families (hexagons,
rotated Cartesian, Voronoi, imported polygons). The rules a mesh must follow
— shared vertices, one side per face, the `neighbours` column — are the
mesh contract, `MESHES.md` §1; this section lists the columns. Extension
`.parquet`, one row per cell.

| Written by | Family |
|---|---|
| `--meshgen AOI --meshres N` (pya5 through `mesh/a5_bridge.py`) | A5 |
| `--meshgen-dggs AOI --dggs FAMILY (--meshres N \| --dx M)` (`mesh/dggs_families.py`; `a5` goes to the A5 generator) | H3, IGEO7, ISEA3H, HEALPix, rHEALPix, A5 |
| `--meshgen-cartesian AOI --dx M`, `--meshgen-cartesian raster.tif` (`mesh/CartesianGrid.jl`, pure Julia geometry) | Cartesian; raster-aligned Cartesian |
| `python mesh/mesh_families.py hex\|rotcart\|voronoi\|import …` | planar families |

The model saves a mesh with `--meshout FILE.parquet`, and re-saves that file
after DEM sampling (`--dem`) and after building SGS tables; every save goes
through the same writer (`mesh/mesh_io.py`: the columns as arrays, one pyarrow
table; WKB and the GeoParquet metadata as geopandas writes them) and writes a
WGS 84 `.prj` file beside the `.parquet`. `--meshload FILE.parquet` reads any
family with the same script (pyarrow; the columns go to Julia as raw arrays,
neighbour IDs as row numbers); everything after loading is the same for all
of them. `FLOODA5_MESH_IO=legacy` selects the previous reader and writer
(per-cell JSON), kept as the reference the columnar ones are tested against
(`test/test_mesh_io.jl`).

### Geometry column

| Property | Value |
|---|---|
| Column name | `geometry` |
| Encoding | WKB (2-D, little-endian), GeoParquet `geo` metadata as geopandas writes it |
| CRS | EPSG:4326 (WGS 84, longitude/latitude) — for every family, including raster-aligned Cartesian meshes (their corners are transformed from the raster's CRS) |
| Shape | Exterior ring of the cell's corner vertices, closed (first vertex repeated). A5: pentagons (5 + 1 coordinate pairs); Cartesian: squares (4 + 1, counter-clockwise); hexagons, Voronoi cells and DGGS cells: as many corners as the cell has. Orientation is free (`MESHES.md` §1). |

### Required scalar columns

| Column | dtype | Description |
|---|---|---|
| `cell_id` | string | 16-character zero-padded hex ID. A5: the A5 cell ID, e.g. `08a2a1072b59ffff`. Other DGGS: the family's 64-bit cell index. Cartesian: `(row << 32) \| col`, so row 40 col 6 is `0000002800000006`. Planar families: the row index. The loader normalises hex IDs to 16 digits (`A5_QUIRKS.md` §2); a non-hex ID passes through unchanged. |
| `center_lon` | float64 | Cell centre longitude (degrees): the centre the solver uses |
| `center_lat` | float64 | Cell centre latitude (degrees) |
| `resolution` | int32 | A5 resolution or DGGS level; `0` for Cartesian and planar meshes. Only displayed and logged, never branched on. |

### Adjacency column

| Column | dtype | Description |
|---|---|---|
| `neighbours` | list of string | IDs of the cells that share a side with this one. Variable length: a boundary cell has a shorter list (no empty placeholders). Written by every generator and required for every non-A5 mesh (`MESHES.md` §1). Without it the model finds faces by matching polygon vertices, and an SGS build falls back to pya5's `grid_disk` (A5 only). IDs are normalised as `cell_id`. |

### Static variable columns

One float64 value per cell; `NaN` where not defined.

| Column | Added by | Description |
|---|---|---|
| `cell_area` | DGGS and planar generators | Plan area (m²). Informational: the model computes areas from the polygons (or takes `sgs_cell_area`). |
| `cell_size_m` | Cartesian generator | Cell edge length used to generate the mesh (m); for a raster-aligned mesh, the pixel size in the raster's CRS units. |
| `elevation` | `--dem` (or the raster, raster-aligned meshes) | Cell bed elevation (m); `NaN` outside the DEM. |
| `nodata_sides` | raster-aligned Cartesian generator (0.11.0) | The polygon sides that faced one of the raster's nodata pixels, which the generator dropped: a bit mask, bit k−1 set for side k (from vertex k to k+1 of the ring: 1 south, 2 east, 3 north, 4 west). The model closes these sides; a `--bc-file` feature, a `.bci` FREE point or edge entry can open them (`MESHES.md` §2). Written only when some side is flagged. |
| `dem_registration` | `--dem` (0.8.0) | 1: the elevations were sampled at the DEM's pixel centres, or are the raster's own pixels. A mesh with elevations but no such column was sampled half a pixel off (before 0.8.0): a warning is printed on `--meshload` — `LEGACY.md` §D2. |
| `friction` | `--friction RASTER` with mesh generation (0.12.0), or a mesh supplied with it | Manning's n per cell from a raster of n (§5b): the area-weighted harmonic mean of the pixels the cell covers, or with `--friction-sampling centroid` the value at the cell centre; `NaN` where the raster gives none. A run uses it where finite and positive, else `--manning-n`; `--friction` at run time replaces it (in memory and in the output; a loaded file is rewritten only to an explicit `--meshout`). |
| `sgs_cell_area` | SGS build | Geodetic plan area of the cell polygon (m²) |
| `sgs_z_min` | SGS build | Lowest ground of the cell, over its working grid and the profiles of its sides (m); the depth datum of SGS runs |
| `sgs_z_max` | SGS build | Highest ground of the cell, likewise (m) |
| `sgs_n_bins` | SGS build | Number of hypsometric levels (same for all cells) |
| `sgs_layout` | SGS build | Table layout: **4** (since 0.8.0). Older layouts are refused: rebuild the tables (`LEGACY.md` §D1) |
| `sgs_connectivity` | SGS build | 1: face activation levels from connectivity (`--sgs-connectivity on`, the default); 0: off |
| `sgs_n_grid` | SGS build | Working-grid points used for the cell |
| `sgs_sampling` | SGS build (0.9.2) | 0: tables sampled from a bilinear surface through the DEM's pixel centres (`--sgs-sampling bilinear`, the default); 1: from the DEM's pixels themselves (`--sgs-sampling pixels`, Cartesian meshes of whole pixel blocks only). Absent in tables built before 0.9.2 (bilinear). |

### SGS array columns (layout 4)

Stored as Apache Arrow list columns, one 1-D array per row (cell). Built by
`build_sgs_tables!` (`mesh/A5Grid.jl`); the formulation is in
`HYDRAULICS.md` §9. `n_bins`: hypsometric levels (`--sgs-bins`, default
100; with pixel sampling raised to the pixels per block + 2 if smaller).
`n_slots`: the longest neighbour list of the mesh (5 on A5, 4 on Cartesian,
6 on hexagons…); slot k of a cell is the k-th entry of its neighbour list,
and its boundary sides take the slots without a mesh neighbour, in
polygon-side order. `NF` = 64 levels per face table
(`A5Grid.SGS_FACE_LEVELS`).

| Column | Length | Description |
|---|---|---|
| `sgs_elev_bins` | n_bins | Levels of the cell's curves (m). Bilinear sampling: uniform from `sgs_z_min` to `sgs_z_max`. Pixel sampling: every pixel elevation of the block (the volume is linear between them), filled out to `n_bins` |
| `sgs_vol_curve` | n_bins | Stored volume at each level (m³), level pool over the whole cell |
| `sgs_area_curve` | n_bins | Wetted plan area at each level (m²) |
| `sgs_wet_cx`, `sgs_wet_cy` | n_bins | Centroid of the wetted area at each level, m east / north of the cell centre (of the ground connected to the cell's main basin) |
| `sgs_edge_sills` | n_slots | Sill of the face in each slot (m): the lowest level of its table, i.e. its lowest activation level. NaN: no face |
| `sgs_face_zr` | n_slots | Height of the tabulated range above the sill (m) |
| `sgs_face_A` | NF × n_slots | Flow area of the face (m²) at level $`\text{sill} + z_r \left(\frac{k-1}{N_F-1}\right)^2`$, $`k = 1 \ldots N_F`$; flat, level fastest |
| `sgs_face_P` | NF × n_slots | Wetted width of the face (m), same layout |
| `sgs_face_K` | NF × n_slots | Conveyance integral $`\sum \mathrm{d}x \, h^{5/3}`$ of the face ($`\mathrm{m}^{8/3}`$), same layout |
| `sgs_face_C` | NF × n_slots | Critical integral $`\sum \mathrm{d}x \, h^{3/2}`$ of the face ($`\mathrm{m}^{5/2}`$), same layout (`--sgs-critical`, `HYDRAULICS.md` §9.2) |
| `sgs_face_raise` | n_slots | Sill minus the lowest point of the face's profile (m): what connectivity added (0 with `--sgs-connectivity off`) |

The two cells of a face hold the same table. Above the top level the lookup
(`A5Grid.face_apk`) continues A with the full width `sgs_face_P[NF]`, and K as
$`P (d + c)^{5/3}`$ with $`c = (K_{N_F}/P_{N_F})^{3/5}`$; C likewise as
$`P (d + c)^{3/2}`$ with $`c = (C_{N_F}/P_{N_F})^{2/3}`$ (`A5Grid.face_crit`).

### Mesh metadata

The Parquet schema metadata carries a `flooda5` key with a JSON object:

| Key | Present | Meaning |
|---|---|---|
| `a5_id_scheme` | always | The cell-ID scheme (despite the name, for every family): `a5-v1` (A5, pya5 1.x), `cartesian`, `polygon` (planar families), or the DGGS family (`h3`, `igeo7`, `isea3h`, `healpix`, `rhealpix`). `a5-v0` marks A5 meshes of pya5 0.x, which FloodA5 refuses with pya5 1.x — `LEGACY.md` §D3 |
| `pya5_version` | always | The pya5 installed when the file was written (rewritten on every save) |
| `mesh_family` | meshes of `mesh/dggs_families.py` and `mesh/mesh_families.py` | `h3`, `igeo7`, `isea3h`, `healpix`, `rhealpix`; `hex`, `rotcart`, `voronoi`, `import` |
| `dggs_library`, `dggs_level`, `dggs_refinement_ratio`, `dggs_equal_area`, `dggs_system`, `dggs_interior_valence` | DGGS meshes other than A5 | The generating library, level, refinement ratio, equal-area flag, grid system and interior valence (`MESHES.md` §2) |
| `target_dx_m` | the same, generated with `--dx` | The requested cell size (m) |
| `dx_m`, `angle_deg`, `jitter`, `lloyd`, `seed`, `centre`, `clip`; `source` | planar families (as generated); `import` | The generator's parameters; the imported file's name |
| `friction_source`, `friction_sampling`, `friction_epsg` | meshes saved with a `friction` column from `--friction` (0.12.0) | The raster's file name, the sampling (`harmonic` or `centroid`) and the EPSG code given for it (absent if the file had its own CRS) |
| `crs_operations` | meshes made from or sampled from a raster in a CRS other than WGS 84 (0.13.0), and `mesh_families.py import` of a projected file | A JSON array (a string), one object per CRS: `crs` (its name), `crs_wkt` (its horizontal part as WKT2, axes easting/northing), `operation` (PROJ's name), `pipeline` (PROJ string, CRS → lon/lat, x = easting, y = northing), `pipeline_inverse` (lon/lat → CRS as PROJ writes it; empty: `pipeline` inverted), `accuracy_m` (−1 unknown), `area_of_use` and `chosen_for` (lon/lat west, south, east, north), `evaluator` (0.17.0: `julia` — FloodA5's evaluation of the pipeline, the same on every CPU — or `proj`; absent before 0.17.0, when PROJ evaluated every pipeline). A run that loads the mesh uses these operations for those CRSs (`MESHES.md` §2 "Coordinate transformations"). Absent with `--crs-op per-point` |
| `dem_perturb` | meshes sampled with `--dem-perturb E,SEED` (0.17.0) | `"E,SEED"`: the DEM had uniform noise in [−E, E] m on every valid pixel (SplitMix64 stream from SEED, the raster's column-major order) when the elevations and SGS tables were sampled — a round-off sensitivity ensemble member, not the DEM itself |

Since 0.8.1 FloodA5 keeps these keys when it re-saves a mesh (after DEM
sampling, SGS tables) and writes them to the output's `/mesh` attributes
(§2). A file without the `flooda5` key is taken as `cartesian` if every cell
has resolution 0, else as `a5-v0`, with a warning — a DGGS mesh stripped of
its metadata would be misread.

### Reading in Python

```python
import geopandas as gpd
import pyarrow.parquet as pq

# Geometry and scalar columns
gdf = gpd.read_parquet("mesh.parquet")

# All columns including array columns
tbl = pq.read_table("mesh.parquet")
sgs_vol = tbl["sgs_vol_curve"].to_pylist()   # list of lists (one per cell)
```

### Reading in Julia

```julia
mesh = A5Grid.load_mesh_geoparquet("mesh.parquet")   # the model's loader (uses FloodA5's Python)
mc   = A5Grid.load_mesh_columns("mesh.parquet")      # the same file as flat arrays (MeshColumns):
# ids, centres, ring coordinates and offsets, the columns, neighbour rows
# mesh.static_vars["elevation"]          → Vector{Float64}
# mesh.array_vars["sgs_vol_curve"]       → Matrix{Float64} (n_bins × n_cells)

g = FA.load_mesh_parquet("mesh.parquet")     # analysis module: pure Julia (GDAL), no list columns
t = FA.load_sgs_tables("mesh.parquet")       # the SGS volume/area tables
```

### History

| Version | Change | LEGACY.md |
|---|---|---|
| ≤ 0.7.1 | SGS table layouts 1–3 (per-cell edge curves; face tables without `sgs_face_C`); refused since 0.8.0 | §D1 |
| ≤ 0.7.1 | Elevations sampled half a pixel off; no `dem_registration` column | §D2 |
| 0.2.0 | Cell-ID scheme recorded in the metadata (`a5-v0` → `a5-v1` with pya5 1.x; migration) | §D3 |
| 0.8.1 | Mesh metadata kept through re-saves and written to the output | — |
| 0.9.2 | `sgs_sampling` (pixel tables) | — |
| 0.11.0 | `nodata_sides` (a raster's nodata pixels dropped); a `neighbours` list may be empty in any row, the first included | — |
| 0.12.0 | `friction` saved at mesh generation (`--friction`), by the area-weighted harmonic mean; metadata `friction_source`, `friction_sampling`, `friction_epsg` | — |
| 0.13.0 | `crs_operations`: the coordinate operation of each CRS the mesh was made or sampled with (one per CRS; before, PROJ chose per point) | §G3 |
| 0.17.0 | `crs_operations` objects name their `evaluator`; `dem_perturb` | §G4 |

---

## 2. HDF5 Simulation Output

Written by `--output`. Extension: `.h5` or `.hdf5`. The file is **format 2**
(since 0.4.0): it records everything needed to reproduce the run
(`--rerun FILE.h5`) and to replay or analyse it without the original mesh
file. The writer and the reader live in one module, `io/FloodA5Output.jl`
(`FO` in `FloodModel.jl`); read files through it (`FO.read_frame`,
`FO.read_var`, `FO.read_series`, `FO.frame_times`, `FO.run_info`, …, below)
rather than by dataset path, so scripts keep working across format versions.
Files of FloodA5 ≤ 0.3.x (format 1) are read by the same functions
(`LEGACY.md` §D4).

```
/                 attrs: format = "FloodA5 output", format_version = 2,
                         flooda5_version, created_utc
/run              the run record
/mesh             static mesh data, including the mesh file itself
/results          the time series: one dataset per variable
/statistics       statistics over the run (since 0.8.13)
/initial          the initial state, when the run does not start dry (--start-depth),
                  or a restarted run's state at its start (--restart)
/inputs           the inputs as the model applies them, and what it applied per frame
/summary          attrs written when the run ends (absent if it did not finish)
```

### `/run` — run record

| Item | Kind | Description |
|---|---|---|
| `argv` | dataset, JSON array | The command line, as given (empty for runs not started from the CLI) |
| `options` | dataset, JSON object | Every option after the `--scheme` defaults are applied (flow model, scheme, limiter, Courant number, η filter, open boundary, source order, …) |
| `git_commit`, `git_dirty` | attrs | Code version; `git_dirty` = uncommitted changes to tracked files |
| `git_diff` | dataset, text | The uncommitted patch (only when `git_dirty`) |
| `project`, `manifest` | datasets, text | `Project.toml` and `Manifest.toml` of the active environment (exact package versions) |
| `julia_version`, `hostname`, `cwd`, `backend`, `precision` (since 0.6.0), `threads`, `cell_order`, `flow_model`, `started_utc` | attrs | Environment and run settings |
| `start_time` | attr, text | The date and time of t = 0 (`--start-time`; since 0.19.5), in UTC: `yyyy-mm-ddTHH:MM:SS[.sss]Z` (`FO.start_time` gives a `DateTime`, `nothing` without it). Absent when the run was given none; also in `options` (`null` there). Simulation time t is at `start_time` + t seconds. The globe viewers show dates and place the sun by it |
| `prep_status`, `prep_path`, `prep_variant`, `prep_reason`, `prep_seconds`, `prep_mesh_sha256`, `prep_builder_digest`, `prep_layout` | attrs | The prepared mesh (§8): `hit` (read from `prep_path`), `built` (prepared and written there), `memory` (prepared, not written: no GeoParquet file, or the file could not be written — `prep_reason`) or `off` (`--no-prep`); the cell order (`spatial` or `file`), why it was built, the time taken (s), and the file's key |
| `crs_operations` | attr, JSON array | The coordinate operations the run used, one per CRS (since 0.13.0; the objects of the mesh metadata `crs_operations`, §1; `[]` for none or with `--crs-op per-point`). `--rerun` registers them before it loads the mesh; the mesh's own (in `/mesh`) are registered too |
| `inputs/NN/` | groups | One per input file the run read (`--friction`, `--inflow-point` hydrographs, `--inflow-bci` and its `.bdy`, `--bc-file`, `--rainfall-series`, `--rainfall-grid`, `--start-depth`, `--restart`). Attrs `role`, `flag`, `argv_value` (as written in `argv`; empty for a `.bdy` found next to the `.bci`; the FILE part of a `FILE:NAME` argument), `original_path`, `sha256`, `size`, `embedded`; dataset `bytes` (the file) when `embedded`. Files over 64 MB are referenced by path and checksum only. A restart's checkpoint is never embedded; it has the attr `state_id` (`--rerun` refuses a checkpoint that holds another state). |
| `argv_effective` | attr, JSON array | A restarted run's (`--restart`): the command line that ran — the checkpoint run's, with the flags given after `--restart FILE` (`argv` is the line as given). A checkpoint of this run records it too, so that it can be restarted in turn |
| `restart/` | group | A run continued from a checkpoint (`--restart`), below |

The DEM is not stored: the mesh (below) already holds what the simulation
used from it (cell elevations, SGS tables).

#### `/run/restart` — a run continued from a checkpoint

Written by `--restart` (USER_GUIDE §4.6a; checkpoint files §2b). The output
holds the frames after the checkpoint's time `t0` only, on the uninterrupted
run's schedule: the parent output's first `frame_count0` frames followed by
them are the uninterrupted series (`FA.stitch_restart`, `analysis/restart.jl`).
Read with `FO.restart_info(f)` (`run_info` includes it as `restart`).

| Item | Kind | Description |
|---|---|---|
| `checkpoint`, `state_id`, `kind`, `sequence`, `t_requested` | attrs | The checkpoint (absolute path) and what it records |
| `mode` | attr | `continuation`: the same run, on; `branch`: a scenario branch from the checkpoint's state (`--restart-mode branch`) |
| `changes` | dataset, JSON array | A branch's changed options and input files, one object each: `key` (the `options` key, or `input --flag` for an input file's content), `class` (`numerics`, `scenario`, `statistics`; `RESTART_OPTION_CLASSES`), `parent`, `child` (values; for files the SHA-256 prefixes), `physics` (true for friction). Empty for a continuation |
| `changed_classes` | attr | The classes in `changes`, comma-separated (empty: none) |
| `physics_changed` | attr | 1 when a friction option or file changed |
| `groups_replaced`, `groups_cleared` | attrs | The flag groups (`rain`, `sources`, `boundaries`) the overrides replaced and `--restart-clear` dropped |
| `restart_stats` | attr | `continue` or `reset` (`--restart-stats`) |
| `vol_added_offset_m3` | attr | $`V_{added}(t_0) - I(t_0)`$, added to the run's exact input $`I(t)`$: 0 in a continuation of a run from $`t = 0`$; a branch's piecewise input (USER_GUIDE §4.6a) |
| `ghost_bc_changed`, `ghost_momentum_zeroed` | attrs | A branch: the boundary edges whose condition differs from the checkpoint's (they start with no momentum), and how many of them had momentum |
| `t0`, `step0` | attrs | The time and step the run continues from |
| `frame_count0`, `last_write_t0` | attrs | The parent output's frames up to `t0`, and the time of the last of them (the next frame is due `output_interval` after it); 0 and absent for a checkpoint of a run without output |
| `statistics`, `statistics_reason` | attrs | `continued` (the parent's `/statistics`, carried on: equal to the uninterrupted run's) or `from t0` (from the state at `t0`), with the reason: `no parent output`, `statistics options changed` (a branch) or `--restart-stats reset` |
| `parent_run_uuid`, `parent_state_id`, `parent_output`, `parent_flooda5_version`, `parent_git_commit` | attrs | The run that wrote the checkpoint: its `run_uuid`, the state it had itself restarted from (if it did), its output and code |
| `vol_initial_m3`, `vol_domain0_m3`, `vol_applied0_m3`, `vol_removed0_m3`, `vol_added0_m3`, `clamp_total0_m3` | attrs | The event's totals at `t0`: the water at $`t = 0`$, in the domain, applied by the steps, removed at open boundaries, the exact input, and (SWE) added by clamping |
| `overrides` | dataset, JSON array | The flags given after `--restart FILE` |
| `parent_run` | dataset, JSON object | The checkpoint run's record (`FO.run_record`: argv, options, code, inputs; no long texts) |

### `/mesh` — static data

| Dataset | Shape (C order) | dtype | Description |
|---|---|---|---|
| `cell_ids` | (n_cells,) | string | Cell IDs. Group attr `id_scheme` (§1); since 0.8.1 also the mesh file's other metadata as group attributes (`mesh_family`, `dggs_level`, …; booleans as 0/1) — `FO.mesh_info` |
| `center_lons`, `center_lats` | (n_cells,) | float64 | Cell centre (degrees) |
| `elevations` | (n_cells,) | float64 | Bed elevation (m); `NaN` if not sampled |
| _static variables_ | (n_cells,) | float64 | The mesh's other per-cell scalars, e.g. `friction` (the raster's values, gaps as `NaN`), `sgs_z_min` |
| `cell_area` | (n_cells,) | float64 | Plan area (m²) |
| `manning_n` | (n_cells,) | float64 | Manning's n each cell used ($`\text{s}/\text{m}^{1/3}`$; since 0.12.0, written for every run, uniform n included): the friction raster's or the mesh's `friction` value where finite and positive, else `--manning-n`. Faces combine the two cells' values (`HYDRAULICS.md` §11.5). `FO.manning_n` |
| `polygon_offsets` | (n_cells+1,) | int64 | Cell *i*'s vertices are `polygon_lon/lat[offsets[i]:offsets[i+1]]` (0-based, CSR) |
| `polygon_lon`, `polygon_lat` | (n_vertices,) | float64 | Polygon vertices as stored in the mesh file (degrees) |
| `neighbours` | (n_cells, max_nb) | int32 | Neighbour cells in neighbour-list order, 0-based, `-1` = none |
| `edge_cells` | (n_edges, 2) | int32 | The two cells of each edge, 0-based (only with `flux_Q`) |
| `source/` | group | | The mesh file. Attrs `embedded` (`full` or `geometry`), `kind` (`file`: the loaded or `--meshout` file; `resaved`: a mesh generated in the run and not saved, saved for the output), `original_path`, `sha256`, `size`; datasets `parquet` (the GeoParquet file's bytes; `full` only) and `prj` |

All cell arrays are in the **mesh file's cell order** (the simulation may
reorder cells internally, `--cell-order spatial`; output is written back in
file order). Datasets with indices carry an attribute `start_index` = 0.
`--embed-mesh geometry` leaves out `source/parquet` — for sweeps on one
large SGS mesh, where the copy would dominate the file — and `--rerun` then
uses the original mesh file after checking its checksum.

### `/results` — time series

| Dataset | Shape (C order) | dtype | Description |
|---|---|---|---|
| `t` | (n_frames,) | float64 | Simulation time (s) |
| `water_depth` | (n_frames, n_cells) | float64 | Depth above the cell's depth datum (m): the cell elevation, or `sgs_z_min` for SGS runs |
| `volume` | (n_frames, n_cells) | float64 | Stored water volume (m³) — the primary state variable |
| `saturation` | (n_frames, n_cells) | float64 | Wetted fraction 0–1 (SGS: wetted area over cell area, from the hypsometric curve; other flow models: 1 where the depth exceeds 0.1 mm, else 0) |
| `velocity` | (n_frames, n_cells) | float64 | Speed (m/s): the WLSQ cell-vector reconstruction of the face discharges divided by the depth |
| `vel_u`, `vel_v` | (n_frames, n_cells) | float64 | Eastward / northward velocity (m/s) |
| `flux_Q` | (n_frames, n_edges) | float64 | Discharge per edge (m³/s), SGS runs only (the SGS solver's face discharges, `HYDRAULICS.md` §9); frames before its first non-zero value read as 0 |

The variables are described for display in `io/variables.toml`
(`FO.variable_docs()`; the viewers' *About* tab). In Julia the shapes read
transposed: `(n_cells, n_frames)`. Datasets grow by one frame per output
time (`--output-interval`, default 60 s: the first step to end at or after
each multiple of it, besides the run's first step and its end; `/results/t`
holds the times); chunks are one frame × up to 4096
cells, deflate level 4. A whole frame is one contiguous read, and a cell's
time series one small read per frame.

### `/statistics` (since 0.8.13)

Statistics over the run, gathered by the model while it runs
(`--stats-interval`, `--flood-depth`) and rewritten with every output
frame — a run that stops early keeps those of its frames. One Float32
dataset per statistic, (n_cells,), file order, contiguous (overwritten in
place): `max_water_depth` (m), `time_max_water_depth` (s; the first time
with the maximum, NaN if never wet), `max_velocity` (m/s),
`max_depth_velocity` (m²/s), `max_hazard_class_arr` (0–6),
`time_first_flooded` (s; NaN if never) and `flood_duration` (s). The
definitions are `analysis/hazard.jl`'s (`run_statistics`,
`StatsAccumulator`), on the depth and cell speed as Float32: at the default
cadence the values equal those derived from the frames bit for bit. Attrs:
`cadence` (`output`: at the output frames, the default; `step`; `interval`),
`interval_s`, `flood_depth` (m), `n_states` (states added), `t_last` (s),
`flooda5_version`. `FA.write_run_statistics!(path)` adds them to a file
written before 0.8.13, from its frames (attr `added_by` instead of
`flooda5_version`). Read with `FO.read_statistics(f)` → `(stats, attrs)` or
`nothing`; `run_info` includes the attrs as `statistics`.

### `/initial`

A run that does not start dry (`--start-depth`, `USER_GUIDE.md` §3.3a)
records its initial state once, per cell (n_cells,), file order, float64:
`volume` (m³) and `water_depth` (m), as the model set them — the volume
$`V_i = \sum_p d_p \, \lvert \text{cell}_i \cap \text{pixel}_p \rvert`$ from the depth raster,
the depth from it. The run's first frame (at $`t = 0`$) holds the same state, so cells
wet from the start have `time_first_flooded` 0 in `/statistics`. Attrs:
`source` (`start_depth`), `raster` (path), `epsg` (the `--start-depth-epsg`
given, −1 if none), `vol_initial_m3` (the start volume, $`\sum_i V_i`$),
`vol_raster_m3` (what the whole raster holds, depth × pixel area),
`vol_outside_mesh_m3` (the part of it outside the mesh), `vol_dropped_m3` and
`n_dropped_cells` (what fell on cells that cannot hold water — NaN bed
elevation, or no SGS table — and is not added), `n_wet_cells`. Read with
`FO.read_initial(f, "volume")` (`nothing` for a run that started dry),
`FO.read_var(f, "initial_volume")` (the same as an n_cells × 1 matrix) and
`FO.initial_info(f)` (the attrs; `run_info` includes them as `initial`).

A restarted run (`--restart`) records its state at the start instead — the
checkpoint's, at $`t = t_0`$, not 0 — and writes no frame at $`t_0`$ (the
parent's output has it, or the state just before). Attrs: `source`
(`restart`), `t` ($`t_0`$), `step`, `checkpoint`, `state_id`, `vol_m3`
(the volume at $`t_0`$), `n_wet_cells`. The water at $`t = 0`$ of the event
is `/summary` `vol_initial_m3`.

### `/inputs`

The inputs as the model applies them — taken from the objects it applies
them from, after units, interpolation, nearest cells and the `.bci` edge
selection are resolved — and, with every frame, the volumes it applied over
the interval that ends at the frame, so the mass balance can be checked
frame by frame. Written when the run starts (layout 1); a restarted run
(`--restart`, a continuation or a branch) writes its own, from its own
set-up. Read with `FO.read_inputs(f)` (below); the web viewers read it as
`/api/inputs` (§6). Manning's n is not repeated: it is `/mesh/manning_n`
(the attribute `manning_n` names it).

```
/inputs          attrs: layout_version = 1, flooda5_version, t_start (s: 0, or a
                        restarted run's t0), manning_n = "/mesh/manning_n",
                        cell_order = "file"
  sources/       the point inputs, in the order the model applies them (n_sources)
  rainfall/      the rain over the domain
  boundaries/    the boundary sides (n_sides)
  applied/       per output frame (n_frames): the volumes applied, the water in the domain
```

Indices (`cell`, `source`, `series_offsets`) are 0-based (attribute
`start_index = 0`), cells in the mesh file's order, as everywhere in the
output. Strings are variable-length UTF-8; numbers float64 or int64. Every
dataset of a group is present, possibly empty (0 sources, no rain knots).

#### `/inputs/sources`

One row per point input (attr `n` = n_sources). A `.bci` edge entry (N/E/S/W
QFIX/QVAR) is one row per cell it enters through.

| Dataset | Shape | dtype | Description |
|---|---|---|---|
| `kind` | (n_sources,) | string | `inflow` (a hydrograph), `injection` (a constant discharge), `rain_point` (`--rainpoint`: a constant discharge, mm/h × the cell's area) |
| `origin` | (n_sources,) | string | Where it comes from: `injection-point`, `rainpoint`, `inflow-point`, `bci-point` (a `.bci` P QFIX/QVAR entry), `bci-edge` (a `.bci` N/E/S/W QFIX/QVAR entry); empty if not known (a direct call of `run_simulation!`) |
| `label` | (n_sources,) | string | The name in the log and the checkpoint's `/sources`: the hydrograph's label or `.bdy` series name; `injection @ ID`, `rainpoint @ ID` |
| `cell` | (n_sources,) | int64 | The cell it enters (0-based, file order) |
| `cell_id` | (n_sources,) | string | That cell's ID |
| `lon`, `lat` | (n_sources,) | float64 | The point as given (degrees; `--bc-epsg` coordinates converted); a `bci-edge` row: its cell's centre |
| `width_m` | (n_sources,) | float64 | `bci-edge`: the width (m) its q per unit width (m²/s) is multiplied by — the length of the cell's sides along the entry's axis inside its range; NaN otherwise |
| `interp` | (n_sources,) | string | How the series is read: `linear` (linear between the knots, the first and last value held before and after them; a negative value adds nothing) or `constant` (one value for the whole run) |
| `series_offsets` | (n_sources+1,) | int64 | Source *k*'s series is `series_t/series_q[offsets[k]:offsets[k+1]]` (CSR) |
| `series_t` | (n_knots,) | float64 | Knot times (s from the start of the run, the event's clock; `constant`: one knot at 0) |
| `series_q` | (n_knots,) | float64 | Discharge (m³/s) at the knots, as applied (a `bci-edge` row: q × `width_m`) |

#### `/inputs/rainfall`

Attributes: `kind` — `none`, `constant` (`--rainfall`), `series`
(`--rainfall-series`) or `grid` (`--rainfall-grid`); `constant_rate_m_s`
(the `--rainfall` rate, 0 if none; it adds to a series or grid); `area_m2`
(Σ cell areas, what uniform rain falls on: inert cells — a NaN bed — not
counted, since 0.20.0); `interp` (`constant`, `linear`:
linear between the knots, the end rates held; `step`: `rate[k]` over
[t_k, t_k+1), none before the first, the last held — §3.6);
`quantity` (`rate` or `depth_per_interval`: what the file held; the rates
here are rates either way); `path`, `name` (series) or `variable`,
`units_file`, `n_dry_cells` (grid: cells the raster does not cover);
`units_given` (`--rainfall-units`, empty if not given); `input_flag` and
`input` — the `/run/inputs/NN` entry holding the file (a grid larger than
64 MB is referenced there, not embedded).

| Dataset | Shape | dtype | Description |
|---|---|---|---|
| `t` | (n_knots,) | float64 | Knot times (s): a series' times, a grid's layer starts, `[0]` for `constant`; empty for `none` |
| `rate_m_s` | (n_knots,) | float64 | The rain rate (m/s) at the knots; a grid: the domain mean, `volume_rate_m3_s / area_m2` |
| `volume_rate_m3_s` | (n_knots,) | float64 | The rate into the whole domain (m³/s): rate × `area_m2`; a grid: $`\sum_i r_{ik} A_i`$ over the cells |

A grid's field per cell is not stored: it is the netCDF file (`input`)
through the raster → cell weights (`mesh/RasterCells.jl`). The rain the
steps added, interval by interval, is `applied/rain_m3`.

#### `/inputs/boundaries`

The boundary sides (the cells' polygon sides on the domain's outline, the
model's ghost edges; attr `n` = n_sides), with the condition the run uses
on each — after `--closed-boundaries`, the `.bci` FREE and edge entries and
`--bc-file`, in that order. Attributes: `n_open` (sides not closed),
`default_type` (`closed` with `--closed-boundaries`, else `open`), `levels`
(`none`: fixed or varying water levels, HFIX/HVAR, are not implemented).

| Dataset | Shape | dtype | Description |
|---|---|---|---|
| `cell` | (n_sides,) | int64 | The boundary cell (0-based, file order) |
| `type` | (n_sides,) | string | `closed`, `open` (free outflow, normal depth or the water-surface slope: `--open-boundary`), `critical`; `fixed_level`, `fixed_q` (not implemented) |
| `source` | (n_sides,) | int64 | The `/inputs/sources` row of the `.bci` edge inflow (QFIX/QVAR) that enters through this side's cell, −1 for none. Such sides are `closed`: the inflow is a source in the cell |
| `width_m` | (n_sides,) | float64 | The side's length (m) |
| `lon_a`, `lat_a`, `lon_b`, `lat_b` | (n_sides,) | float64 | The side's end points (degrees; the cell polygon's vertices) |

#### `/inputs/applied`

One row per output frame, in step with `/results/t`: the interval
(`t_start`, `t`] from the previous frame to this one. The first row starts
at the run's start, or — a restarted run — at the parent output's last
frame before t0 (`attrs` `t_before`): its first row covers the parent's
steps up to t0 and its own after them, so the parent's rows up to t0
followed by the child's are the uninterrupted run's (`FA.stitch_restart_applied`).
Extendible datasets (chunks of 256 rows; `sources_m3` 16).

| Dataset | Shape (C order) | dtype | Description |
|---|---|---|---|
| `t` | (n_frames,) | float64 | The frame's time (s), the end of the interval |
| `t_start` | (n_frames,) | float64 | The start of the interval (s) |
| `rain_m3` | (n_frames,) | float64 | Rain the steps added (m³: uniform, series and grid) |
| `sources_m3` | (n_frames, n_sources) | float64 | Each source's volume (m³), as the steps added it (rate at the step's start × Δt) |
| `other_m3` | (n_frames,) | float64 | Volume added by sources this file does not list (m³): a branch that replaced the sources (`--restart-mode branch`), their part before t0 in its first row; 0 otherwise |
| `boundary_out_m3` | (n_frames,) | float64 | Net volume out through the open boundary sides (m³; negative: in) |
| `clamp_m3` | (n_frames,) | float64 | SWE: volume added by clamping negative depths (m³); 0 for the other flow models |
| `domain_m3` | (n_frames,) | float64 | The water in the domain at `t` (m³; Σ of the cells' volumes) |
| `exact_input_m3` | (n_frames,) | float64 | The exact time integral of the inputs over the interval (m³; `/summary` `vol_added_m3` is their total) |
| `sources_before_m3` | (n_sources,) | float64 | Each source's volume before the first row (0 in a run from t = 0) |

Attributes (the totals before the first row; all 0, `domain_before_m3` the
water at the start, in a run from t = 0): `t_before`, `rows_from` (`start`;
`checkpoint`: a continued run whose rows go on from its checkpoint's;
`checkpoint, sources replaced`: a branch with other sources — their totals
are in `other_before_m3`; `t0`: a restart from a checkpoint that holds no
record of them — rows from t0, everything applied before it in
`other_before_m3`), `rain_before_m3`, `other_before_m3`,
`boundary_out_before_m3`, `clamp_before_m3`, `input_before_m3` (the exact
input), `domain_before_m3`.

Mass checks (`FO.inputs_mass_check(f)`):

- frame by frame, to round-off: with $`D_0`$ = `domain_before_m3`,
  $`D_k - D_{k-1} = R_k + \sum_s S_{sk} + O_k - B_k + C_k`$ (rain, sources,
  other, boundary out, clamp of row *k*);
- in total: the totals before the first row plus the rows' sums are the
  run's `/summary` — `vol_applied_m3` (rain + sources + other),
  `vol_removed_m3` (boundary out), `vol_added_m3` (exact input) — and
  `domain_m3` at the last frame is `vol_domain_m3`. Rain is integrated
  exactly over each step, so `rain_m3` is its exact integral too; a
  hydrograph's applied volume differs from its exact integral by the
  first-order time stepping (`/summary`).

### `/summary`

Attrs `completed`, `n_frames`, `n_steps`, `wall_simulation_s`,
`wall_first5_steps_s` (since 0.6.0: device set-up and the first five steps —
on a GPU mostly kernel compilation), `wall_since_start_s`, `vol_initial_m3`
(the water at $`t = 0`$; 0 for a run that starts dry), `vol_added_m3`,
`vol_removed_m3`, `vol_domain_m3`, `mass_balance_error_m3`,
`vol_applied_m3`, `conservation_error_m3`, `finished_utc`.

- `vol_added_m3`: the exact time integral of the inputs (rainfall,
  hydrographs, point sources); `vol_applied_m3`: what the time stepping
  actually added ($`\sum \text{rate} \cdot \Delta t`$, rates evaluated at the start of each step).
  They differ by the sources' first-order time integration (a few % on a
  steep 10-minute hydrograph ramp; negligible for constant rates).
- `conservation_error_m3` = initial + applied − in domain − removed:
  conservation alone (round-off). `mass_balance_error_m3` = initial + added −
  in domain − removed, as in the run log, includes the time-integration
  difference.
- A restarted run (`--restart`): `n_steps` and the volumes are the whole
  event's (from $`t = 0`$, so the mass balance is the uninterrupted run's;
  `vol_initial_m3` is the water at $`t = 0`$, the start depth's), `n_frames`
  and the wall times this file's; `restart_t0` and `n_steps_segment` (the
  steps this run took).
- A run that wrote checkpoints (`--checkpoint-every`, `--checkpoint-at`;
  USER_GUIDE §4.6a, §2b below) also has `checkpoint_writes`,
  `checkpoint_failures`, `checkpoint_run_uuid` and `checkpoints`: a JSON
  list of the checkpoint files as last written — `path`, `written_to` (the
  `.partial` if the rename failed), `kind`, `sequence`, `t`, `step`,
  `t_requested` (kind `at`), `state_id`, `bytes`, `wall_s`. Its `/run` has
  the attribute `run_uuid` (the checkpoints' `run_uuid`) and the options
  `checkpoint_every_s`, `checkpoint_at_s`, `checkpoint_path`.
- A run the divergence guard stopped (USER_GUIDE §4.6b): `completed` is
  false, and instead of the volumes the summary has `stopped` (the reason:
  `nonfinite`, `dt_min` or `swe_substeps`), `stop_message` (the error's
  text), `stop_step` (the steps completed), `stop_t`, `stop_dt` (the step
  that failed or was refused), `stop_cell` (the first cell named, 1-based
  in the file's cell order; 0 for none), `stop_cell_id`, `stop_n_cells`,
  `stop_frame` (the state is the last frame, which `/statistics` leave
  out) and `stop_checkpoint` (the checkpoint of the state, §2b; empty for
  none).

### Reading in Julia

```julia
include("io/FloodA5Output.jl"); const FO = FloodA5Output   # (FloodModel.jl defines FO)

nf    = FO.n_frames("sim.h5");  t = FO.frame_times("sim.h5")
h_end = FO.read_frame("sim.h5", "water_depth")             # last frame; or (…, k)
h     = FO.read_var("sim.h5", "water_depth")               # n_cells × n_frames
ts    = FO.read_series("sim.h5", "water_depth", [12, 40])  # n_frames × 2
k     = FO.frame_at("sim.h5", 3600.0)                      # frame nearest t = 1 h
cells = FO.cell_table("sim.h5")                            # ids, lon, lat, elevation
polys = FO.cell_polygons("sim.h5")                         # 2 × n_vertices per cell
info  = FO.run_info("sim.h5")                              # argv, options, git, inputs, summary
st    = FO.read_statistics("sim.h5")                       # (stats, attrs) or nothing
v0    = FO.read_initial("sim.h5", "volume")                # initial state (--start-depth) or nothing
n     = FO.manning_n("sim.h5")                             # Manning's n per cell (0.12.0) or nothing
inp   = FO.read_inputs("sim.h5")                           # /inputs: sources, rainfall, boundaries, applied
ap    = FO.read_inputs_applied("sim.h5")                   # per frame: rain_m3, sources_m3, domain_m3, …
mc    = FO.inputs_mass_check("sim.h5")                     # frame-by-frame residuals, totals vs /summary
FO.mesh_vars("sim.h5")                                     # static per-cell /mesh variables
z     = FO.read_mesh_var("sim.h5", "elevations")           # one of them; read_var(…, "manning_n")
                                                           #   gives it as n_cells × 1
```

Every function also takes an open `HDF5.File`. Indices are 1-based. For
analysis (metrics, comparisons, hazard), load a run with `FA.load_run`
(`analysis/`).

### Reproducing a run

```
julia --project=. FloodModel.jl --rerun sim.h5                   # → sim_rerun.h5
julia --project=. FloodModel.jl --rerun sim.h5 --output b.h5 --backend gpu
```

The recorded command line is run again with the embedded mesh
(`--meshload`) and the embedded input files; mesh-generation flags and the
viewer are dropped, and the recorded flow model and scheme are given
explicitly when the command line had left them to the defaults (so a
changed default does not change the rerun). Any flag given with `--rerun`
replaces the recorded one. With the same code (commit) and backend the
frames are bit-identical (`test/test_output_format.jl` O2–O4); a warning is
printed when the code differs from the recorded commit. A restarted output
(`/run/restart`) is rerun from the same checkpoint (`test/test_restart.jl`).

### Reading in Python

```python
import h5py, json
import numpy as np

with h5py.File("sim.h5") as f:
    t      = f["results/t"][:]
    depth  = f["results/water_depth"]            # (n_frames, n_cells)
    final  = depth[-1, :]                        # one frame
    gauge  = depth[:, 1234]                      # one cell's time series
    lons   = f["mesh/center_lons"][:]
    lats   = f["mesh/center_lats"][:]
    offs   = f["mesh/polygon_offsets"][:]
    plon, plat = f["mesh/polygon_lon"][:], f["mesh/polygon_lat"][:]
    poly0  = np.column_stack([plon[offs[0]:offs[1]], plat[offs[0]:offs[1]]])
    argv   = json.loads(f["run/argv"][()])
    opts   = json.loads(f["run/options"][()])
    hmax   = f["statistics/max_water_depth"][:] if "statistics" in f else None
```

With xarray:

```python
import xarray as xr
with h5py.File("sim.h5") as f:
    ds = xr.Dataset(
        {"water_depth": (["time", "cell"], f["results/water_depth"][:])},
        coords={"time": f["results/t"][:],
                "lon": ("cell", f["mesh/center_lons"][:]),
                "lat": ("cell", f["mesh/center_lats"][:])})
```

### History

| Version | Change | LEGACY.md |
|---|---|---|
| ≤ 0.3.x | Format 1: one `/frames/NNNNNN` group per output time; no run record, geometry or summary. Still readable through `FO` | §D4 |
| 0.2.0 | `velocity`, `vel_u`, `vel_v` in m/s (before: s⁻¹) | §D5 |
| 0.4.0 | Format 2, `--rerun` | §D4 |
| 0.4.2 | `/summary` volume attributes filled in (before: 0) | §D5 |
| 0.6.0 | `/run` attr `precision`; `/summary` attr `wall_first5_steps_s` | — |
| 0.8.1 | Mesh metadata as `/mesh` attributes | — |
| 0.8.13 | `/statistics` | — |
| 0.9.0 | `options` include `source_order` | — |
| 0.11.1 | `/initial` (`--start-depth`); `/summary` attr `vol_initial_m3`, counted in the two errors | — |
| 0.12.0 | `/mesh/manning_n`; `options` include `friction_sampling`, `friction_epsg`, `friction_face`. `--rerun` of a file without `friction_face` adds `--friction-face legacy` (and `--friction-sampling centroid` with `--friction`), the rules it ran with | — |
| 0.13.0 | `/run` attr `crs_operations`; `options` include `crs_op` (`pinned` or `per-point`); the mesh metadata `crs_operations` among the `/mesh` attributes | §G3 |
| 0.16.1 | `--restart`: `/run/restart`, `/run` attr `argv_effective`, the input attr `state_id`, `/initial` with `source = restart`, `/summary` attrs `restart_t0`, `n_steps_segment` | — |
| 0.16.2 | Scenario branches (`--restart-mode branch`): `/run/restart` `mode = branch`, dataset `changes`, attrs `changed_classes`, `physics_changed`, `groups_replaced`, `groups_cleared`, `restart_stats`, `statistics_reason`, `vol_added_offset_m3`, `ghost_bc_changed`, `ghost_momentum_zeroed`; checkpoints: `/boundaries/ghost_bc`, `/mesh_ref` `prepared_mesh_id` written | — |
| 0.17.0 | `options` include `crs_eval` (`julia` or `proj`) and `dem_perturb` (`[E, SEED]` or null); `sgs_path` is `face`, `cell` or `off` (was true/false; true was `cell`) | §G4, §H15.17 |
| 0.19.6 | `/inputs` (layout 1): the resolved sources, rainfall and boundaries, and per frame the volumes applied (`/inputs/applied`). Files before it: `FO.read_inputs` derives the points, constant rates and uniform rain from `options` (`derived`, with a note) | — |

---

## 2b. HDF5 Checkpoint File

The state a run carries from one step to the next, so that a restart
continues it bit for bit (on the same backend and precision). Format
`"FloodA5 checkpoint"`, version 1. Written and read by `io/FloodA5Checkpoint.jl`
(part of `FO`): `FO.write_checkpoint`, `FO.read_checkpoint`,
`FO.checkpoint_info`. The state is in **simulation cell order** (after
`--cell-order spatial`; `/mesh_ref` records the permutation) — unlike the
output, which is in the mesh file's order. The mesh is referenced, not
copied. Written by a run with `--checkpoint-every` (one file, overwritten:
`kind = interval`, `sequence` counting the writes, and `kind = end` after
the last step) and `--checkpoint-at` (a file per requested time:
`kind = at`, `t_requested`); names, defaults and refusals in
[USER_GUIDE.md](USER_GUIDE.md) §4.6a. A run the divergence guard stops
(USER_GUIDE §4.6b) writes the state it stopped at as `kind = stop`
(`<stem>_stop.ckpt.h5`), with or without those flags. A run's checkpoints and its output
share `run_uuid`; `/accounting` has `vol_added` (the exact input up to t)
and `/sources` the volume each source label has given by t (rain as
`rainfall`; at most 200 labels, the rest summed as `other sources`).

```
/            attrs: format = "FloodA5 checkpoint", format_version = 1,
                    flooda5_version, created_utc, kind (interval | at | end | stop),
                    sequence, t, step, t_requested (kind = at), run_uuid,
                    state_id, parent_state_id (a restarted run's), complete;
                    kind = stop: stop_reason (nonfinite | dt_min | swe_substeps),
                    stop_message, stop_cell (simulation order; 0 for none),
                    stop_cell_id, stop_n_cells, stop_dt
/run         the run record, as in the output (§2 /run); input files are
             referenced (sha256, size), never embedded
/mesh_ref    attrs: kind (parquet | output | unsaved), path, sha256 (parquet),
             prepared_mesh_id (when there is one), id_scheme, n_cells,
             n_edges, n_ghost, cell_order, perm_crc, geometry_id, sgs_tables_crc
/state       datasets (simulation order): volume (float64), water_depth,
             qvec_u, qvec_v, ghost_flux_prev, ghost_is_Q (uint8); standard flow
             flux; SGS flux_Q, face_A, and with --sgs-momentum advection
             wet_cx, wet_cy (0.22.0), and with --sgs-mom-dt area also
             face_Astar (0.23.0); SWE clamp_vol (float64)
             attrs: flow_model, precision (Float64 | Float32), vol_removed, levels
/accounting  attrs: vol_applied, vol_removed, vol_domain, initial_volume,
             clamp_total (SWE), vol_added (when the writer gives it)
/output      attrs: parent_output, output_interval, frame_count, last_write_t,
             edge_series, stats_interval, flood_depth, last_stats_t, stats
  stats/     the raw statistics accumulator — attrs n, hazards, flood_depth,
             nf, t1, t2, have_v; datasets pending (uint8), md, tmax, tfirst,
             mv, mdv, mar, mhr, mhd (float32, file order) and dur (float64:
             the flood durations' running sum; float32 in files up to 0.26.0,
             which are read as they are)
  inputs/    the ledger of the output's /inputs/applied (§2) — attrs rain, other
             (m³ since the last frame), cum_rain, cum_other (up to it), t_last,
             removed_last, domain_last, clamp_last, input_last (at it), n_sources;
             datasets sources, cum_sources (float64, per source; in state_id),
             keys (string: the sources' identities — a branch with other
             sources moves their volumes to `other`)
/sources     attrs (information only): per source, its cumulative volume at t
/boundaries  dataset ghost_bc (uint8, simulation order; attr crc32c): the ghost
             edges' boundary conditions (attr codes: 0 Closed, 1 ZeroGradient,
             2 Critical, 3 FixedWSE, 4 FixedQ) — set-up, not state (outside
             state_id); a branch resets the momentum where they change
```

- **What is saved.** Exactly the snapshot of `_snapshot_state`
  (FloodModel.jl): everything that carries from step to step — the cell
  volumes and depths (Δt is computed from the end-of-step depth, which is
  not always V/A), the edge momentum (standard `flux` m²/s, SGS `flux_Q`
  m³/s), the SGS faces' flow areas of the last step `face_A` (they set the
  next Δt) and, under `--sgs-momentum advection`, the cells' wet centroids
  at the last step's start `wet_cx`, `wet_cy` (m from the cell centre: the
  flow speed in its Δt is taken from them; since 0.22.0 — an advection
  checkpoint of 0.19.0–0.21.0 has none, and its restart may take a
  different first Δt), with `--sgs-mom-dt area` also the faces' flow areas
  `face_Astar` of the last step (the time step's face speed; since 0.23.0, a
  restart refuses a file without them), the cells' discharge vectors, the ghost edges' momentum and
  kind, the outflow and SWE clamping totals, t (the exact sum of the steps),
  the step count, the applied source volume and the output's position
  (`frame_count`, `last_write_t`: the next frame is due `output_interval`
  after it), and the volumes applied since the last frame with the totals up
  to it (`/output/inputs`, for the rows of `/inputs/applied`: a continued
  run writes the uninterrupted run's rows). The statistics are saved raw: the latest frame's duration
  weight is not known yet, so `/statistics` of the output cannot rebuild
  them. `initial_volume` is the water at t = 0 (a start depth), for the
  mass balance of a restarted run. Non-finite values (`last_write_t = −Inf`
  before the first frame, `stats_interval = NaN`, NaN statistics) are stored
  as they are.
- **A stop checkpoint** (`kind = stop`) is the state the divergence guard
  stopped the run at: with `stop_reason = nonfinite` its arrays hold the NaN
  and infinite values as they were (`vol_domain` too); with `swe_substeps`
  the state part-way through a step. `--restart` refuses both. With
  `dt_min` it is the state between two steps, as any checkpoint, and
  `--restart` continues it. The output position is that before the frame of
  the stop.
- **Precision.** `volume` and `clamp_vol` are float64 at any precision. In a
  Float32 run (`precision = Float32`) the solver's arrays (`water_depth`,
  `qvec_u`, `qvec_v`, `flux`, `ghost_flux_prev`, and `flux_Q`, `face_A`,
  `wet_cx`, `wet_cy`) are
  float32 when every value is exactly a Float32 — always after a step; a
  checkpoint before the first step holds the host's float64 depths V/A and
  keeps them float64. The reader returns float64 arrays (exact) and the
  `precision` attribute.
- **Checks.** Each dataset has a `crc32c` attribute (CRC32c of its stored
  bytes). An array that is all zeros (+0.0) is not written: the dataset
  keeps its type and length and has the attribute `zero = 1`. `state_id` is
  the SHA-256 (hex) over the datasets' paths, types, lengths and CRCs, t,
  step, `vol_applied` and `vol_removed` — it names the state, not the file's
  bytes (two writes of one state have the same `state_id`).
  `FO.read_checkpoint` refuses (`FO.CheckpointError`) another format or
  format version, `complete ≠ 1`, a CRC that does not match and a
  `state_id` that does not match the datasets.
- **The mesh.** `geometry_id` is the CRC32c (8 hex digits) over the cell ids,
  bed elevations and areas, the edges' cells, widths, lengths and sills, the
  ghost edges' cells and sills, and the SGS tables (`sgs_tables_crc`), all in
  simulation order (`_geometry_id`); `perm_crc` the CRC32c of the
  simulation → file permutation (int64; empty for file order). `kind =
  parquet`: `path` is a GeoParquet mesh holding exactly the run's mesh, with
  its `sha256`; `output`: the run's output, which embeds the mesh.
  `prepared_mesh_id`: the SHA-256 of the prepared mesh's key (the mesh
  file's SHA-256, builder digest and variant; `/run` `prep_*`) when the run
  used one — a restart with another prepared mesh warns (the geometry is
  compared by `geometry_id`).
- **Atomic overwrite.** The file is written to `PATH.partial`, `complete` is
  set to 1 last, and the file is then renamed over `PATH`
  (`Base.Filesystem.rename`: on Windows `MoveFileExW` with
  `REPLACE_EXISTING`, never delete-then-move). A write that fails leaves the
  previous checkpoint and a `.partial` the reader refuses. If the rename
  fails (on Windows: the old file is open in another program), the previous
  checkpoint is kept, the new one stays complete in `PATH.partial`, and a
  warning is logged.
- **Size** (uncompressed, contiguous). Per cell: volume 8 bytes, depth and
  discharge vector 3 × 8 (Float32: 3 × 4), the momentum 8 (4) per edge — SGS
  16 (flux_Q, face_A), SWE none but clamp_vol 8 per cell — about 2 edges
  per cell on squares, 2.5 on A5 pentagons, 3 on hexagons; with statistics
  another 37 (9 float32 + 1). All-zero arrays take
  nothing. A 961-cell square grid (1 860 edges), with statistics: standard
  Float64 90 kB, SGS 106 kB, SWE Float32 64 kB; about 0.3–0.8 GB at 10.6M
  cells (design §2.5).

```julia
snap = FO.read_checkpoint("run.ckpt.h5")       # the snapshot (simulation order)
FO.checkpoint_info("run.ckpt.h5")              # attrs, /run, /mesh_ref, /accounting, /output, …
```

### History

| Version | Change | LEGACY.md |
|---|---|---|
| 0.14.3 | Checkpoint format version 1 | — |
| 0.19.6 | `/output/inputs`, the `/inputs/applied` ledger: its arrays (`sources`, `cum_sources`, with CRC32c) are in `state_id`, its scalars (attributes) and `keys` are not, as the statistics' scalars. Checkpoints without it restart with rows from t0 (`rows_from = t0`) | — |
| Unreleased | `kind = stop` and the `stop_*` root attributes: the divergence guard's checkpoint (audit WP B) | — |

---

## 3. Hydrograph and Rain Input Formats

A hydrograph is interpolated linearly between its knots and held at its
first and last values outside them (`boundaryinputs/sources.jl`).

### 3.1 Two-column CSV

The simplest format for `--inflow-point LAT,LON,FILE[,LABEL]`. Two columns:
simulation time in seconds and discharge in m³/s. Delimiter: commas and/or
whitespace. A first row that is not numeric is taken as a header and
skipped; lines starting with `#` or `!` and blank lines are ignored.

```
t_s,Q_m3s
0,0.0
3600,5.2
7200,18.1
10800,42.7
```

Plain (no header):

```
0    0.0
3600 5.2
```

### 3.2 LISFLOOD-FP `.bdy` file

One or more named time series in one file, as in the LISFLOOD-FP manual
(§3.2.5; `boundaryinputs/timeseries_io.jl`, `LisfloodBDYReader`):

- Line 1 is a free-text header (comment) and is skipped.
- Each series: a line with its name; a line with the number of rows and
  the time unit (`seconds`, `minutes`, `hours` or `days`; singular forms
  and `mins` too); then one row per time step, **value first, then time**
  (discharge in m³/s, time in the declared unit). FloodA5 converts times
  to seconds.
- Lines starting with `#` or `!` and blank lines are ignored.

```
Carlisle test case: 2005 flood event
main
241    hours
100.843    0
113.665    0.5
125.169    1
...
cummersdale
241    hours
...
```

(`test/carlisle/carlisle.bdy`.) With `--inflow-point`, LABEL selects a
series by name (default: the file name's stem; if no series has that name,
the first series is used, with a warning). `--inflow-bci` `QVAR` entries
name their series.

### 3.3 LISFLOOD-FP `.bci` file

Boundary condition entries for `--inflow-bci FILE`, one per line,
whitespace-separated (`parse_bci_file`); lines starting with `#`, `!` or
`//` are comments.

| Col | Description |
|---|---|
| 1 | Entry type: `P` (point), `N`/`E`/`S`/`W` (a stretch of the boundary facing north, east, south, west), `F` (recognised, not supported — below) |
| 2 | `P`: longitude (or easting with `--bc-epsg CODE`). `N`/`S`: x at one end of the range; `E`/`W`: y |
| 3 | `P`: latitude (or northing). `N`/`S`: x at the other end; `E`/`W`: y |
| 4 | BC code: `QVAR`, `QFIX`, `FREE`, `CLOSED` (edges); `HFIX`/`HVAR` recognised, not implemented |
| 5 | `QVAR`: series name in the companion `.bdy` file. `QFIX`: discharge, m³/s for `P`, m²/s (per unit width) for an edge. |

What each `P` entry does, at the cell nearest to its point:

- `QVAR`: an inflow hydrograph from the named `.bdy` series.
- `QFIX`: a constant inflow (m³/s).
- `FREE`: the nearest boundary side becomes open (`ZeroGradient`, §4).
- `HFIX`/`HVAR` (fixed / time-varying water level — tide-style
  boundaries): logged with a warning and skipped; not implemented.

```
P   -2.8957   54.9090   QVAR   main
P   -2.9372   54.8838   QVAR   cummersdale
P   -2.9146   54.8843   QFIX   1.5
```

FloodA5 reads the `.bdy` file with the `.bci` file's name stem in the same
directory (`.bdy` or `.BDY`); `--inflow-bdy FILE` names another. A `.bci`
with only `QFIX` entries needs no `.bdy`.

`N`, `E`, `S`, `W` (edge entries) apply to a stretch of the boundary, as
on a LISFLOOD-FP raster's edge: columns 2–3 are the range (x for `N`/`S`,
y for `E`/`W`, either order, inclusive). FloodA5 domains can be any
polygon mesh, so an entry selects the boundary sides (polygon sides no
neighbour shares; `apply_bci_edge_entries!`) that

1. face its direction: the outward normal within 80° of it — the outline
   as seen from that direction, without the sides almost parallel to it
   (a raster staircase's walls, also when the CRS's grid is a few degrees
   off the mesh's). The edge of a triangle mesh is a sawtooth of sides 60°
   off its direction; a side near a corner of the domain can face two
   directions, as a corner cell of a raster belongs to two of its edges,
2. overlap the range: the side's extent along the axis overlaps it by a
   positive length (a range narrower than a side selects that side), and
3. are on the domain's outer edge in that direction: no boundary side lies
   beyond the side's midpoint in that direction. A side facing north at the
   bottom of a bay that the domain overhangs, or on a nodata hole, is not
   selected; the bottom of a notch open to the north is. On a raster mesh
   this is, column by column, the first cell with data from the raster's
   edge.

All in the `.bci` file's coordinates: the `--bc-epsg` CRS (the sides'
points transformed with the CRS's one operation, the same as the point
entries'), or longitude/latitude. What each edge entry does on its sides:

- `FREE`: open (`ZeroGradient`, as a `FREE` point).
- `CLOSED`: closed.
- `QFIX` (q in m²/s) / `QVAR` (a `.bdy` series of q): closed, and an
  inflow of q × w into each of their cells, w the length (m) of the cell's
  sides projected on the axis, the part inside the range — LISFLOOD-FP's
  discharge per unit width times the cell width on a raster; the total is
  q × the covered length on any mesh.
- `HFIX`/`HVAR`: skipped with a warning, as for points.

Each entry's selection is logged (sides, cells, width, extent); an entry
that selects nothing is warned. Edge entries are applied before the `FREE`
points, and a later entry overrides an earlier one on a side both select.

```
N   75641   75666   FREE
W   556040  556120  QFIX   0.05
```

`F` (LISFLOOD-FP's internal sub-grid channel boundary) has no equivalent
and is skipped with a warning.

### 3.4 Rain series (`--rainfall-series FILE[:SERIES]`)

Rain for the whole domain against time (`boundaryinputs/rainfall.jl`,
`read_rainfall_series`): rates in **mm/h** unless `--rainfall-units` gives
another unit (§3.6; `--rainfall-units mm` for depths per interval). The
format follows the file's extension:

- `.rain` — LISFLOOD-FP's `rainfall` file: line 1 is skipped (a comment);
  the next line holds the number of rows and the time unit (`seconds`,
  `minutes`, `hours`, `days`); then one row per time, **rate first, then
  time**. Blank lines and lines starting with `#` are ignored.

  ```
  # storm of 14 July
  4 minutes
  0   0
  36  5
  36  10
  0   20
  ```

- `.bdy` — the format of §3.2; `:SERIES` selects a series by name (required
  when the file holds several).
- anything else — two columns as in §3.1: time in seconds, then the value.

By default (rates, `--rainfall-interp linear`) the rate is linear between
the times and held at the first and last values before and after them, as
LISFLOOD-FP's `rainfall` keyword; the other forms are in §3.6. Over a step
$`[t, t + \Delta t]`$ every cell receives the exact integral of the rate
times its area (LISFLOOD-FP takes the rate at the start of the step instead).
Values must be ≥ 0 and the times strictly increasing.

The argument is split at its last colon when what follows has no path
separator and what precedes is more than a drive letter: `D:/rain.bdy` is a
file, `D:/rain.bdy:heavy` its series `heavy`.

### 3.5 Rain grids (`--rainfall-grid FILE.nc[:VARIABLE]`)

Gridded rain in a netCDF file (`boundaryinputs/rainfall_grid.jl`,
`NetCDFRainSource`):

- **Variable**: VARIABLE, or the file's only three-dimensional variable,
  over an x dimension (`x`, `lon`, `longitude`, `easting`,
  `projection_x_coordinate`), a y dimension (`y`, `lat`, `latitude`,
  `northing`, `projection_y_coordinate`) and `time` (or `t`), in any order.
  CF packing (`scale_factor`, `add_offset`) and `_FillValue` are applied;
  missing and non-finite values are nodata.
- **Coordinates**: x and y variables with the pixel centres, evenly spaced;
  x increasing, y either way.
- **CRS**: the variable's `crs` / `spatial_ref` / `crs_wkt` attribute, a CF
  `grid_mapping` variable's `crs_wkt` / `spatial_ref`, the global `crs` /
  `spatial_ref` / `crs_wkt` attribute, or the x variable's `spatial_ref`, as
  `EPSG:n`, a PROJ string or WKT; WGS 84 when x is `lon`/`longitude` and none
  is given.
- **Units** (the variable's `units`, or `--rainfall-units`, which overrides
  it): `mm`, `m`, `kg m-2` — the depth that fell over the layer's interval;
  `mm/h` (`mm h-1`, `mm hr-1`), `mm/s`, `kg m-2 s-1`, `m/s` — a rate (§3.6).
- **Time**: the time variable's values in its `units` (`seconds`,
  `minutes`, `hours`, `days`, with or without `since …`; hours when absent,
  as LISFLOOD-FP), taken as seconds from the start of the run (the reference
  date of `since` is not used).

How the layers vary in time is §3.6: depths per interval follow
LISFLOOD-FP's dynamic rain (a layer stamped $`t_k`$, the start of its
interval, is the rain over $`[t_k, t_{k+1})`$); rates are by default the
rate at $`t_k`$, blended linearly between layers. A file whose last layer
closes the series should make it zero.

The pixels are mapped onto the cells once, with the exact areas
$`w_{ip} = \lvert \text{cell}_i \cap \text{pixel}_p \rvert`$ in the raster's
CRS (`mesh/RasterCells.jl`): cell $`i`$ (model area $`A_i`$) gets the rate

```math
r_i = \frac{1}{A_i} \sum_p r_p \, w_{ip},
```

so $`\sum_i r_i A_i`$ is the rain the raster puts on the mesh, exactly; the
parts of a cell outside the raster or on nodata pixels get none. Pixels may
be smaller or larger than the cells; cells are in longitude/latitude and the
raster in its own CRS. With linear rates, the rate of cell $`i`$ at time
$`t`$ between layers $`k`$ and $`k+1`$ is
$`(1 - \theta) r_{ik} + \theta r_{i,k+1}`$, $`\theta = (t - t_k) / (t_{k+1} - t_k)`$:
the mapping is linear, so this is the mapping of the blended pixels. Not
implemented yet (the reader's hooks): values accumulated since a reference
time (ERA5-Land `tp`), time stamps at the end of the interval, GRIB files.

### 3.6 Rain units and interpolation in time (`--rainfall-units`, `--rainfall-interp`)

Both rain inputs (§3.4 series, §3.5 grids) hold values $`v_k`$ at times
$`t_1 < \dots < t_n`$, and both take either form below. The unit says which:
the netCDF `units` attribute for a grid, mm/h for a series, or
`--rainfall-units U`, which overrides either.

| Units | Quantity | `--rainfall-interp` | Rate $`r(t)`$ |
|---|---|---|---|
| `mm/h` (`mm h-1`, `mm hr-1`), `mm/s`, `kg m-2 s-1`, `m/s` | rate | `linear` (default) | $`v_k`$ at $`t_k`$, linear between; $`v_1`$ before $`t_1`$, $`v_n`$ after $`t_n`$ |
| same | rate | `step` | $`v_k`$ on $`[t_k, t_{k+1})`$; none before $`t_1`$; $`v_n`$ after $`t_n`$ |
| `mm`, `m`, `kg m-2` | depth per interval | `step` (always) | $`v_k / (t_{k+1} - t_k)`$ on $`[t_k, t_{k+1})`$; none before $`t_1`$; after $`t_n`$, $`v_n / (t_n - t_{n-1})`$ |

- **Depths per interval** are LISFLOOD-FP's dynamic rain (its netCDF rain
  files): use them, with the same file, to **benchmark against
  LISFLOOD-FP**. A depth belongs to its interval and has no value at an
  instant, so `--rainfall-interp linear` with depths is refused. A series of
  depths needs at least two times.
- **Rates in mm/h with linear interpolation are recommended** otherwise:
  the rate does not jump at the time stamps, and the values mean the same
  whatever the spacing of the times.
- `--rainfall-units` and `--rainfall-interp` need `--rainfall-series` or
  `--rainfall-grid`. Both are kept in the run record (`options`:
  `rainfall_units` as given, `rainfall_quantity` and `rainfall_interp` as
  resolved), and `--rerun` pins the resolved interpolation.

Each step $`[t, t + \Delta t]`$ adds the exact integral of $`r`$ over the
step (with linear rates the trapezoid between times, split at the times),
so the volume the steps add equals the analytic input of the mass balance.
The default series (mm/h, linear) is as before; grids of rates were applied
as `step` before `--rainfall-interp` (0.11.2).

**Check the unit before a run.** The same values read as 6-hour depths
(mm) or as rates (mm/h) give totals that differ by a factor of 3 to 6. For
example, `rain_wrf1p3_24h_from_14jul18.nc` (the Alzette test of
LISFLOOD-FP 8.3; five layers 6 h apart, `units = "mm"`) holds 6-hour
depths, as LISFLOOD-FP reads it: on the Alzette mesh (470 km²) 24.6 mm in
the first 6 h and 25.3 mm over 24 h. The README beside the local copy calls
the values mm/h and the total about 37 mm; read as mm/h
(`--rainfall-units mm/h`) the same file gives 78.4 mm over 24 h (linear) or
152.0 mm (`--rainfall-interp step`), and 37 mm is close to the largest
first-layer pixel (37.3 mm).

---

## 4. GeoJSON Boundary Condition File (`--bc-file`)

A GeoJSON `FeatureCollection` (or a single `Feature`) in EPSG:4326
longitude/latitude. Each feature's geometry (`LineString`, `Polygon`, or
their `Multi…` forms; a polygon's outer ring only) marks a stretch of the
domain boundary, and its `bc_type` sets the type of every boundary side
whose cell centre lies within 1.5× the cell diameter ($`2\sqrt{\text{area}/\pi}`$) of the
geometry (`load_bc_file`, `boundaryinputs/boundary_conditions.jl`).

| Property | Value | Description |
|---|---|---|
| `bc_type` (or `BCType`) | `Closed`, `ZeroGradient` (also `FREE`), `Critical` | BC type of the matched boundary sides |
| `label` | any string (optional) | Used in log output for traceability |

- `Closed`: no flow through the side.
- `ZeroGradient`: open (free outflow); how the ghost cell is set is
  `--open-boundary` (`normal`, normal depth from the bed slope, under
  `--scheme recommended`; `HYDRAULICS.md`).
- `Critical`: free outfall at critical depth (the ghost level is the sill
  plus $`\tfrac{2}{3}`$ of the cell's water above it, `_ghost_wse`; the SWE solver keeps
  the outflow at least at critical speed).
- `FixedWSE` / `HFIX`, `FixedQ`: parsed, not implemented — the feature is
  skipped with a warning. An unknown `bc_type` is skipped with a warning.

```json
{
  "type": "FeatureCollection",
  "features": [
    {
      "type": "Feature",
      "geometry": {
        "type": "LineString",
        "coordinates": [[172.55, -43.60], [172.60, -43.60]]
      },
      "properties": {
        "bc_type": "Closed",
        "label": "Northern levee"
      }
    },
    {
      "type": "Feature",
      "geometry": {
        "type": "LineString",
        "coordinates": [[172.70, -43.55], [172.75, -43.55]]
      },
      "properties": {
        "bc_type": "ZeroGradient",
        "label": "Eastern outlet"
      }
    }
  ]
}
```

Boundary sides not matched by any feature keep the default, `ZeroGradient`
(open), or `Closed` with `--closed-boundaries`: the file's features are
applied over that default (USER_GUIDE.md §3.5).

---

## 5. AOI GeoJSON Input

The area of interest for mesh generation: `--meshgen`, `--meshgen-dggs`,
`--meshgen-cartesian` and `mesh/mesh_families.py --aoi`. A GeoJSON
`Feature`, a `FeatureCollection` (its polygons are combined) or a bare
`Polygon` / `MultiPolygon` geometry, in EPSG:4326: coordinates are
`[longitude, latitude]` in decimal degrees, rings closed (first and last
pair identical).

```json
{
  "type": "Feature",
  "properties": {},
  "geometry": {
    "type": "Polygon",
    "coordinates": [[
      [172.55, -43.60],
      [172.75, -43.60],
      [172.75, -43.45],
      [172.55, -43.45],
      [172.55, -43.60]
    ]]
  }
}
```

A5 and the other discrete global grids keep every cell that intersects the
AOI; a Cartesian mesh covers the AOI's bounding box; the planar families
cover the bounding box, or with `--clip` keep the cells that intersect the
AOI (`MESHES.md` §2). An AOI must not cross the antimeridian or contain a
pole (`MESHES.md` §1).

---

## 5a. Start depth raster (`--start-depth`)

The water depth at $`t = 0`$, in metres, as a single-band raster GDAL
reads: a GeoTIFF or an ESRI ASCII grid (a LISFLOOD-FP `.wd` file is one:
header `ncols`, `nrows`, `xllcorner`, `yllcorner`, `cellsize`,
`NODATA_value`, then the rows from north to south). Its CRS is the file's
(GeoTIFF, or a `.prj` next to an ASCII grid) or `--start-depth-epsg`; a
raster with neither is refused. Any CRS: projected (areas in its linear
unit, converted to m²) or geographic (north-up; spherical pixel areas).
Nodata, NaN and negative values count as 0; the raster need not cover the
mesh, nor the mesh the raster (the output reports the volume outside the
mesh). GDAL reads ASCII grids with decimals as Float32.

The volumes are computed by `A5Grid.raster_cell_weights` /
`cell_integrals` (`mesh/RasterCells.jl`): exact polygon ∩ pixel areas, for
any mesh family, reusable for any per-pixel quantity on a pixel grid.

## 5b. Friction raster (`--friction`)

Manning's $`n`$ ($`\text{s}/\text{m}^{1/3}`$) as a single-band raster GDAL reads (GeoTIFF, ESRI ASCII
grid, …), in any CRS; a file without one needs `--friction-epsg`
(`--friction-sampling harmonic`; `centroid` then takes the coordinates as
lon/lat, as before 0.12.0). Nodata, NaN and values ≤ 0 give no value. With
`harmonic` (default) a cell's $`n`$ is $`A_i / \sum_p (a_{ip} / n_p)`$ over its valid pixels, from
the same exact cell ∩ pixel areas as §5a (`A5Grid.friction_cells`,
`cell_harmonic_means`; Wilson and Atkinson 2007, eq. 5). The raster is an
input of the run (embedded in the output, used by `--rerun`).

---

## 6. Web viewer protocol (version 2)

`visualisation/VisualisationServer.jl` serves the globe viewers — CesiumJS
(`visualisation/cesium/`) and Giro3D (`visualisation/giro3d/`), which share
`visualisation/viewer-common/` (`GLOBE_VIEWERS.md`) — over HTTP and a
WebSocket, for a running simulation (`--vis cesium|giro3d`) or a recorded
one (`visualisation/web_replay.jl`, or `FloodModel.jl --replay RUN.h5 --vis
cesium|giro3d`); usage in `USER_GUIDE.md` §6.2. The protocol does not depend
on the rendering engine: a binary mesh once, then one variable of one frame
at a time, as raw Float32, on demand. The server listens on 127.0.0.1 and
refuses requests whose `Host` header is not `localhost`, `127.0.0.1` or
`[::1]` (403). Only `GET` and `HEAD` are served.

### HTTP endpoints

| Endpoint | Response | Description |
|---|---|---|
| `GET /` | 302 | → `/viz/{viewer}/index.html` (query kept), `viewer` = the server's (`cesium` default, `giro3d`) |
| `GET /viz/{dir}/{path}` | file | Viewer files; `dir` is `cesium`, `giro3d` or `viewer-common` (`..`, hidden files, `config.json`, `keys.json`, `palettes.json`, `basemaps.json` and `basemaps.local.json` refused) |
| `GET /tiles/{name}/{path}` | file | A local 3D tileset (`web_replay.jl --tiles name=FOLDER`, `FLOODA5_VIS_TILES`): the files of its folder only (`..`, hidden files refused); cached for an hour |
| `GET /api/config` | JSON | The viewer configuration — §7 |
| `GET /api/info` | JSON | `{protocol, viewer, mode: "live"\|"replay", complete, frames, vars, derived, stats, static, mesh_ready, n_cells, label, flow_model, flooda5_version, …}` (`derived`, `stats`: the hazard variables and statistics the run supports; `static`: its static layers, below; `buildings`: the local 3D tilesets with a buildings table; a replay adds `source`, `id_scheme`; a live run `frame_interval`, the seconds between its frames now; `start_time`: the run's `--start-time`, UTC, as stored in `/run` — absent or `null` without one; `no_bed_cells`: a replay's number of cells without a bed elevation, absent when none — their depth and velocities are served as 0 and their per-cell statistics as NaN, as they are outside the domain) |
| `GET /api/mesh` | binary | The mesh (below); 204 until it is set |
| `GET /api/frames` | JSON | `{complete, frames: [{id, t}, …]}` in time order |
| `GET /api/frames/{id}/{var}` | binary | Float32 LE, `n_cells` values in mesh order; 404 if absent. `var` may be a hazard variable, with the hazard parameters in the query — below |
| `GET /api/ranges?wet=0.05` | JSON | Colour ranges over the run: `{wet, frames, of, complete, vars: {var: {p02, p98, min, max, n}}}` — below; hazard variables too (with the hazard parameters), and the static layers |
| `GET /api/stats/{name}` | binary | A statistic over the run, Float32 LE in mesh order, with the hazard parameters in the query; 404 if the run lacks its inputs — below |
| `GET /api/static/{name}` | binary | A static layer (`/api/info` `static`), Float32 LE in mesh order (NaN where a cell has no value); 404 if the run has no such layer — below |
| `GET /api/cell/{i}?frame={id}` | JSON | Cell `i` (0-based): `{index, id, lon, lat, elevation, base, frame, values: {var: v}}` (`values`: the static layers' values, and with `frame` the frame variables and the hazard variables at that frame, same query parameters) |
| `GET /api/series/{i}?var=V` | JSON | Cell `i` (0-based) over the frames kept (`var` default `water_depth`; hazard variables with the hazard parameters in the query, as for frames; not the statistics or the static layers): `{index, id, var, frames: [id], t: [s], values: [v or null]}`; 404 if the cell or variable is absent |
| `GET /api/buildings/{tileset}` | JSON | The buildings of local 3D tileset `tileset` (`/api/info` `buildings`) and the depth at each in every frame; `{status: "computing"}` while it is worked out, `{status: "failed", error}`; 404 if the tileset has no buildings table — below |
| `GET /api/osm-buildings?fetch=1` | JSON | OpenStreetMap buildings of the run's flooded area, downloaded from the Overpass API only when asked (`fetch=1`, with the header `X-FloodA5: 1` — else HTTP 403, `"refused"`; `fetch=refresh` ignores the cache; `fetch=update`: a live run's new frames, matched from the cache only — tiles no cached answer covers are counted in `tiles_missing`, not downloaded; `wet`: the depth, m, a cell must have reached, default 0.05, at least 0.001): the answer of `/api/buildings/{tileset}` plus their outlines; without `fetch` `{status: "idle"}` until asked, then `"computing"` with `progress`, `"ready"`, or `"failed"` with `error` (asking again retries) — below |
| `GET /api/run` | JSON | The run record (`{}` until set) — below |
| `GET /api/inputs` | JSON | The run's resolved inputs (`/inputs`, §2) — below; `{available: false, note}` until set or for a file without them |
| `GET /api/about` | JSON | Variable descriptions: `io/variables.toml` as JSON, `{variables: {name: {label, unit, definition, notes?, viewer?, references?}}, topics: {name: {title, text}}}` |
| `GET /api/palettes` | JSON | A group's shared palettes: `viewer-common/palettes.json` after the checks below, `{flooda5_palettes: 1, palettes: [...], error?}`; `palettes` is empty when the file is absent or fails (then `error` says why) |
| `GET /api/basemaps` | JSON | Basemaps and terrain: the entries of `viewer-common/basemaps.json` and `basemaps.local.json` after the checks below, keys put in, `{flooda5_basemaps: 1, basemaps: [...], error?}` — basemap files, below |
| `WS /api/live` | JSON messages | Notifications (below) |

Frame variables use the output file's names: `water_depth`, `velocity`,
`vel_u`, `vel_v`, `saturation` (a replay serves those present in the file).
Water level = `base + water_depth`. Frame ids are stable: a replay's are
the frame numbers (1-based); live frames thinned by the memory budget
disappear from `/api/frames` (a `reindex` message says so). Non-finite
values in JSON are `null`.

`/api/ranges` (`VisualisationServer.run_ranges`): for each frame variable and
`level` (`base + water_depth`), the 2nd and 98th percentiles, minimum,
maximum and count of the values in wet cells (`water_depth ≥ wet`, default
0.05 m) over up to 24 frames spread evenly over the run (`frames` of `of`);
cells are subsampled evenly beyond 4 million values. A live run's ranges
cover the frames so far (`complete` false). The static layers' entries are
over every cell with a finite value (no wet threshold; subsampled beyond 4
million cells) and do not depend on `wet`. Cached until the mesh, the static
layers or the frames change.

Hazard variables and statistics (`analysis/hazard.jl`, the same functions
as `FloodA5Analysis`). Derived from `water_depth` and `velocity` (both
needed): `depth_velocity`, `hazard_rating` (Defra FD2321),
`hazard_class_arr` (ARR H1–H6 as 1–6; 0 dry) and `hazard_degree` (Chen et
al. 2019). Statistics (`run_statistics`, over every replay frame or the
live frames kept): `max_water_depth`, `max_velocity`,
`max_depth_velocity`, `max_hazard_rating`, `max_hazard_degree`,
`max_hazard_class_arr`, `time_max_water_depth` (s; the first frame with the
maximum depth, NaN if never wet), `time_first_flooded` (s; NaN if never)
and `flood_duration` (s); without velocity only the four depth statistics.
The query parameters (`hazard_params`; missing or invalid ones take the
defaults, numbers are clamped): `landuse` (`fd2320` default, `pasture`,
`woodland`, `urban`, `none`), `mass` (kg, 75.1), `height` (m, 1.77),
`theta` (°, 75), `alpha` (3.064), `beta` (0.303), `flood_depth` (m, 0.1).
Statistics are computed once per parameter set and set of frames; a replay
whose file has `/statistics` (§2) serves those that depend on no hazard
parameter — and the time of first flooding and the duration when
`flood_depth` is the file's — from the file instead.

Static layers (`VisualisationServer.set_static!`): per-cell values without
time that the run used — inputs such as Manning's n. A replay offers every
per-cell variable of the file's `/mesh` (`FloodA5Output.mesh_vars`, §2)
except the cell centres (`center_lons`, `center_lats`), the bed
(`elevations`: the mesh's `elevation`), the cells' geometry (`cell_area`,
`cell_size_m`, `dem_registration`) and the sub-grid tables' columns
(`sgs_*`) — `VisualisationServer.static_layer_names`: `manning_n` (since
0.12.0), and the mesh's own columns (`friction`, land cover, …). Each is
read from the file when first asked for and kept (one field, 4 bytes a
cell); `/api/cell` reads one cell's value alone until then. A live run
serves `manning_n`, the n each cell uses (in the simulation's cell order,
as its mesh). Names sorted; values Float32, NaN where a cell has none.

Buildings (`viewer_buildings.jl`): a local 3D tileset (`--tiles`) with
`metadata/features.parquet` — GeoParquet, a row per feature with
`feature_id` (as the tiles' EXT_structural_metadata property `feature_id`),
`feature_type` (`building` rows are used), `name`, `class`, `height_m`,
`ground_elev_m`, `area_m2` and a Polygon or MultiPolygon `geometry` in the
CRS of its `geo` metadata. `visualisation/buildings_io.py` reads it
(pyarrow, shapely, pyproj) into WGS 84 exterior rings, cached as
`metadata/.flooda5-buildings.json` (or in the temporary folder). The
answer, once `status` is `ready`: `n`, per building `feature_id`,
`name`, `class`, `height_m`, `ground_elev_m`, `area_m2`, `lon`, `lat` (a
point inside it), `n_cells` (its cells; 0: off the mesh); `t` (the frames'
times, s) and `depth`, frame-major (`depth[k*n + b]`, m, rounded to mm,
`null` where unknown): the deepest of the building's cells in frame k. Its
cells: centre inside the footprint (even–odd) or within half the cell
spacing (median nearest-neighbour distance of the centres) of its outline;
none such — the centre nearest the point inside within 1.5 spacings. Worked
out once per run and tileset, in a task (the first request starts it).

OpenStreetMap buildings (`viewer_osm.jl`, `/api/osm-buildings`; `/api/info`
`osm_buildings`: the Overpass server's host). Nothing is sent anywhere until
the viewer asks with `fetch=1` and the header `X-FloodA5: 1`, which a page of
another site cannot add to a request to the local server (the server grants
no CORS preflight; a `Sec-Fetch-Site` of `cross-site` or `same-site` is
refused too): a link or image elsewhere starts nothing. One job runs at a
time (a `fetch` for another `wet` meanwhile is `"failed"`, busy; a new mesh or
replay tells a running job to stop before its next request, and it holds the
lock until it has); a job is kept per `wet` — in a live run not per frame, so
it is found while frames arrive, and a `fetch` after new frames starts it
again for them. The viewer asks `fetch=update` after new frames (at most
every 15 s, and when the run completes): the buildings matched to the frames
now from the cache only, tiles no cached answer covers counted
(`tiles_missing`), never downloaded; a later `fetch=1` downloads them. The area: a global grid of 0.01° tiles
(tile (ix, iy): longitudes [0.01·ix, 0.01·(ix+1)), latitudes likewise), those
within 100 m of a cell centre whose largest depth over the run (the file's
`/statistics`, else the frames) is at least `wet`; more than 800 tiles is
refused. Each row's runs of tiles are one box of the Overpass QL query
`way["building"]["building"!="no"](box); relation["building"]["type"="multipolygon"](box)`
(`out tags geom` for the ways, `out body geom` for the relations), 64 tiles a
request, POSTed to `overpass_url` (§7) with the User-Agent `FloodA5-viewer`;
HTTP 429/502/503/504 are retried after 15, 30, 60 s (or `Retry-After`), a
query that runs out of time or memory (the answer's `remark`; not an HTTP
error, 504 included) is split in two. A job makes at most 40 requests
(retries and splits included) and spends at most 30 min: beyond either it
ends `"failed"` with the reason (what was downloaded stays cached). Each answer is kept as received in the cache folder (`FLOODA5_OSM_CACHE`,
default `~/.flooda5/cache/osm/`: `<key>.json` and `<key>.meta.json` with
its tiles, fetch time, Overpass URL and the data's `timestamp_osm_base`) and
used for 30 days; a request downloads only the tiles no cached answer covers.
A cached answer that cannot be read (cut short, corrupted, an element whose
geometry is not a list of `{lat, lon}` numbers) is deleted and its tiles
downloaded again; each file is written through a temporary file of its own
and renamed over the entry in one step (on Windows too; if that keeps failing
while another writer replaces the same entry, its copy is used). An answer
that cannot be cached is read from a temporary file, deleted once read.
Parsing: ways tagged `building` (not `no`) with a closed outline,
multipolygon relations tagged `building` with their member ways joined into
outer and inner rings (each inner ring with the outer ring around it);
`feature_id` `osm:way/N` or `osm:relation/N`, `name` (`name`, else house number
and street), `class` (the `building` value), `height_m` (`height` — metres,
feet, `'`/`"` —, else `building:levels` × 3 m, else 7 m; a height over
1000 m or more than 200 storeys counts as missing), `area_m2` (outer
minus inner rings). The buildings kept: a point inside in one of the tiles
and cells matched as for a tileset (outer rings; courtyards count as part
of the building) with a bed elevation; `ground_elev_m` is the lowest bed
elevation of those cells (the model's datum). The answer, once `ready`,
is `/api/buildings/{tileset}`'s (`crs` `EPSG:4326`) plus `source` (`"osm"`),
`attribution` (`"© OpenStreetMap contributors"`), `license` (`"ODbL 1.0"`),
`overpass` (the host), `fetched` (the oldest answer used, UTC), `osm_base`
(its data's time), `tiles`, `tile_deg`, `area_km2`, `wet_depth_m`, `requests`
(made now), `cached_parts`, `tiles_missing` (`fetch=update`: tiles not cached,
not downloaded; else 0), `height_source` per building (`height`, `levels`,
`default`) and `rings`: `{building, offsets, inner, lon, lat}` — CSR, 0-based
(ring r's points `offsets[r]` … `offsets[r+1]−1`, closed; `building[r]` its
building), each outer ring followed by its inner rings (`inner` true). The
browser-only reader (no server) answers `{status: "unavailable", error}`
and its `/api/info` has `osm_buildings: null`.

`/api/run` (`VisualisationServer.set_run!`, the viewer's *Run* tab):
`FloodA5Output.run_record` — `run_info` (§2: version, git, environment,
`argv`, `options`, `inputs`, `mesh_source`, `summary`) without `project`,
`manifest` and `git_diff` (`git_diff_lines` counts it), plus `mesh`
(`mesh_info`, `n_cells`, `cell_area_min_m2`, `cell_area_max_m2`,
`cell_area_mean_m2`) and `frames` (`n`, `t_first`, `t_last`). Non-finite
numbers are strings (`"Inf"`). A replay adds `file` and `label`; a live run
builds it from the record its output file gets (`output`: that file's path;
inputs without checksums).

`/api/inputs` (`VisualisationServer.set_inputs!`, `FloodA5Output.inputs_json`):
`/inputs` (§2) as plain JSON, one object per group, so that a reader of the
file in the browser can build the same answer:

```
{available: true, derived: false, note: "",
 attrs:      {layout_version: 1, t_start, manning_n: "/mesh/manning_n", cell_order, flooda5_version},
 sources:    {attrs: {n}, kind: [..], origin: [..], label: [..], cell: [..], cell_id: [..],
              lon: [..], lat: [..], width_m: [..], interp: [..],
              series_offsets: [..], series_t: [..], series_q: [..]},
 rainfall:   {attrs: {kind, interp, quantity, constant_rate_m_s, area_m2, path, input, …},
              t: [..], rate_m_s: [..], volume_rate_m3_s: [..]},
 boundaries: {attrs: {n, n_open, default_type, levels}, cell: [..], type: [..], source: [..],
              width_m: [..], lon_a: [..], lat_a: [..], lon_b: [..], lat_b: [..]},
 applied:    {attrs: {rows_from, t_before, rain_before_m3, …}, t: [..], t_start: [..],
              rain_m3: [..], sources_m3: [[per source] per frame], other_m3: [..],
              boundary_out_m3: [..], clamp_m3: [..], domain_m3: [..], exact_input_m3: [..],
              sources_before_m3: [..]}}
```

Every attribute and dataset of the group, under its name; indices 0-based
as stored; `sources_m3` one array per frame (the dataset's C-order rows);
non-finite numbers `null` (`width_m` is NaN except for `.bci` edge rows).
Groups the file lacks are absent. A file written before `/inputs` (format
2): `derived: true`, a `note`, and what the options give — `sources` (the
`--injection-point`, `--rainpoint` and `--inflow-point` points, the nearest
cell centre by Euclidean distance in degrees, as the model found them
when such files were written (LEGACY.md §U4.4);
constant rates as one knot at 0, hydrographs with no knots) and `rainfall`
(`constant` with its rate; `series`/`grid` with no knots), `attrs`
`{layout_version: 0, manning_n}`; no `boundaries` or `applied`. A format-1
file: `{available: false, derived: false, note}`. A live run serves its
sources, rainfall and boundaries from its set-up, with cells in the live
mesh's (simulation) order and `attrs.cell_order = "simulation"`, no
`applied` (it is in the output file). The browser's own reader of a file
(below) gives the same answer, the derived record included.

### The same API in the browser

A viewer page can open an output file from the user's computer itself
(`viewer-common/js/local/`): h5wasm (HDF5 in WebAssembly) in a module
worker reads the file through Emscripten's WORKERFS — in place, a frame or a
cell's series at a time, never uploaded — and `localrun.js` answers
`/api/info`, `/api/mesh`, `/api/frames`, `/api/ranges`, `/api/stats`,
`/api/static`, `/api/cell`, `/api/series`, `/api/run` and `/api/inputs` as the replay
server does for the same file (a JavaScript port of `web_replay.jl`, `encode_mesh`,
`run_ranges`, `run_record`, `inputs_json` and `analysis/hazard.jl`; `/api/info` adds
`local: true`, and `label`, `source` and the run record's `file` are the
file's name). Change the two together: `test/test_vis_local.jl` and
`viewer-common/test/local.test.js` check them against each other on the
fixture `viewer-common/test/fixtures/local_run.json` (from
`test/vis_local_fixture.jl --write`): binary answers equal to the last bit
(`hazard_degree` within $`10^{-6}`$: `Math.pow` vs Julia's `^`), JSON equal, the
mesh byte for byte.

Without a server (the pages on a static web host) `/api/config` falls back
to `viewer-common/defaults.json`, `/api/about` to `viewer-common/about.json`
(generated from `io/variables.toml` by `viewer-common/tools/make_about.jl`;
regenerate it after editing the TOML) and `/api/palettes` to
`viewer-common/palettes.json`; there is no WebSocket.

The file can also be on a web server (`?file=URL`, absolute or relative to
the page, or a link in the *Open* panel): a range request for its first
bytes decides how it is read — 206: in 64 KiB blocks fetched on demand
(`js/local/rangefile.js` `RangeCache`; synchronous range requests in the
worker, adjacent blocks in one request, at most 256 MiB cached), the size
from `Content-Range` or a HEAD request's `Content-Length`; 200: the whole
file, downloaded into the worker's memory. `/api/info` then has `source` =
the URL and `remote` = `{url, ranged, size}`.

### Palette files

One JSON format for the palettes a user exports from the viewer's editor
(and imports), and for a group's shared palettes,
`visualisation/viewer-common/palettes.json` (beside `config.json`; in the
repository):

```json
{
  "flooda5_palettes": 1,
  "palettes": [
    { "name": "Shallow to deep",
      "stops": [ { "pos": 0, "color": "#e6f5d0" },
                 { "pos": 0.6, "color": "#2c7fb8" },
                 { "pos": 1, "color": "#253494" } ] }
  ]
}
```

Checks (the viewer, `viewer-common/js/palettes.js` `validatePaletteFile`,
and the server, `VisualisationServer.validate_palettes`, apply the same
rules; a file that fails any of them is refused as a whole):
`flooda5_palettes` is 1; no other keys at any level; 1–64 palettes; `name`
is text of 1–40 characters after trimming, without control characters,
unique within the file ignoring case; 2–32 `stops`; `pos` a number from 0
to 1, the stops in non-decreasing order (two stops at the same position make
a hard step); `color` `"#rrggbb"`; the file at most 256 KiB. Colours between
stops are interpolated in OKLab (Ottosson 2020) into the viewer's 256-entry
colour table; before the first stop and after the last the end colours
hold. Names are only ever shown as text.

The user's palettes are kept in the browser's local storage
(`flooda5.palettes.user`: `{next, palettes: [{id: "user:N", name, stops}]}`;
entries that fail the checks are dropped on loading). Palette choices are
stored per variable (`flooda5.palette.<var>`) and for the bed
(`flooda5.palette.bed`) by id: a built-in name (`depth`, `brown`, `viridis`,
…, `terrain`), `cmocean:<map>`, `crameri:<map>`, `shared:<name>` or
`user:N`; an id that is no longer available falls back to the default.

The scientific colour maps are fixed tables in
`visualisation/viewer-common/colormaps.json` (served with the viewer;
regenerate with `julia --project=. visualisation/viewer-common/tools/make_palettes.jl`,
from ColorSchemes.jl's data files, without loading the package):
`{format: 1, generated_from, families: {cmocean | crameri: {title, version,
url, reference, source, licence, copyright, licence_text, maps: {name:
"rrggbb" × 256}}}}`.

| Family | Maps | Version | Licence |
|---|---|---|---|
| `cmocean` | deep, dense, turbid, haline, speed, amp, tempo, thermal, ice, rain | as in ColorSchemes.jl 3.31.0 (its data file states no cmocean version) | MIT, © 2015 Kristen M. Thyng (`data/cmoceanlicense.txt`) |
| `crameri` (Scientific colour maps) | batlow, oslo, devon, lajolla, davos, imola, lapaz, hawaii, roma, vik | 8.0.0 | MIT, © 2023 Fabio Crameri (`data/scientificcolormaps.txt`) |

All twenty have 256 entries in ColorSchemes.jl (no resampling); values are
rounded to 8 bits.

### Basemap files

The basemaps and terrain the viewers offer, beyond each engine's built-ins
(Google Photorealistic 3D tiles; *None*; flat terrain; Cesium World Terrain
on CesiumJS), are entries of `visualisation/viewer-common/basemaps.json`
(in the repository: the ready-made, keyless, worldwide ones) and of an
optional `basemaps.local.json` beside it (git-ignored: your own; listed
under *Your basemaps* unless an entry names a `group`).
`viewer-common/basemaps.example.json` has examples that need keys (MapTiler,
Thunderforest, Mapbox, CARTO, Stadia, LINZ, Esri) and a WMS. The checks are
in `viewer-common/js/basemaps.js` (`validateBasemapFile`) and the server's
`validate_basemaps` (`visualisation/viewer_basemaps.jl`), with the same rules.
A file that fails any of them is ignored as a whole, with the reason in
the viewer's log.

```json
{
  "flooda5_basemaps": 1,
  "basemaps": [
    { "id": "osm", "label": "OpenStreetMap", "group": "Maps", "kind": "xyz",
      "url": "https://tile.openstreetmap.org/{z}/{x}/{y}.png", "maxZoom": 19,
      "attribution": "© OpenStreetMap contributors",
      "attributionUrl": "https://www.openstreetmap.org/copyright" },
    { "id": "maptiler-satellite", "label": "MapTiler Satellite", "kind": "xyz",
      "url": "https://api.maptiler.com/maps/satellite-v4/{z}/{x}/{y}.jpg", "tileSize": 512,
      "key": "FLOODA5_MAPTILER_KEY", "keyPlacement": "query:key",
      "attribution": "© MapTiler © OpenStreetMap contributors" }
  ]
}
```

| Field | Kinds | Required / default | Meaning |
|---|---|---|---|
| `id` | all | required | 1–40 of `a–z 0–9 _ . -`, starting with a letter or digit; unique. `google3d`, `none`, `flat`, `terrain` and `cesium-world-terrain` are reserved for the built-ins |
| `label` | all | required | Menu text, 1–60 characters |
| `kind` | — | required | Imagery: `xyz`, `wmts`, `wms`. Terrain: `terrarium`, `terrain-rgb` (the Mapbox/MapTiler encoding), `quantized-mesh`. A 3D tileset: `3dtiles` (chosen in the imagery menu; below) |
| `url` | all | required | http(s), at most 2048 characters, no spaces or quotes. `xyz`, `terrarium`, `terrain-rgb`: `{z}`, `{x}` and `{y}` (or `{-y}`, rows from the south), optionally `{s}` and `{key}`. `wmts`: RESTful with `{TileMatrix}`, `{TileRow}`, `{TileCol}` (optionally `{TileMatrixSet}`, `{Style}`, `{s}`), or a KVP endpoint without them. `wms`: the GetMap endpoint. `quantized-mesh`: the tileset's base (where `layer.json` is). `3dtiles`: its `tileset.json`, or `/tiles/<name>/…json` (a folder the replay server serves). `wms`, `quantized-mesh` and `3dtiles` allow only `{key}` |
| `attribution` | all | required | Plain text, 1–400 characters, shown with the map (CesiumJS's credits; the Giro3D viewer's credit line) |
| `attributionUrl` | all | — | http(s) link of the attribution |
| `group` | all | `Basemaps` (`Your basemaps` in basemaps.local.json) | Menu group (1–40 characters) |
| `subdomains` | xyz, wmts, terrain tiles | needed with `{s}` | 1–10 names, e.g. `["a", "b", "c"]` |
| `projection` | not quantized-mesh, 3dtiles | `EPSG:3857` | Tile grid: `EPSG:3857` (GoogleMapsCompatible: one tile at zoom 0) or `EPSG:4326` (WorldCRS84Quad: 2 × 1 tiles at zoom 0); terrain tiles only `EPSG:3857` |
| `tileSize` | not quantized-mesh, 3dtiles | 256 | 256 or 512 |
| `minZoom`, `maxZoom` | not 3dtiles | 0; 19 (imagery), 15 (terrain) | Zoom levels with tiles (0–24); beyond `maxZoom` the last level is enlarged |
| `bounds` | all | — | `[west, south, east, north]` in degrees: no tiles requested outside |
| `layer`, `tileMatrixSet` | wmts | required | WMTS layer and tile matrix set |
| `style`, `format`, `matrixIdPrefix` | wmts | `default`, `image/png`, `""` | Matrix ids are `matrixIdPrefix` + zoom (e.g. `EPSG:3857:` + 5) |
| `layers` | wms | required | WMS `LAYERS` |
| `styles`, `format`, `version` | wms | `""`, `image/png`, `1.3.0` | `version` is `1.1.1` or `1.3.0` |
| `heights` | terrain, 3dtiles | `geoid` (terrarium, terrain-rgb), `ellipsoid` (quantized-mesh, 3dtiles) | What the terrain's heights are above, for the vertical offset (USER_GUIDE §6.2) |
| `base` | 3dtiles | — | The id of an imagery entry draped on the globe around and under the tileset |
| `key` | all | — | The **name** of a key — `FLOODA5_` then capitals, digits, `_` — never a value: looked up like the Cesium ion token (`io/FloodA5Keys.jl`: the environment, `FLOODA5_KEYS`, `keys.json`, `~/.flooda5/keys.json`) |
| `keyPlacement` | all | `path` if the url has `{key}` | `path` (the key replaces `{key}`) or `query:<param>` (appended as `param=key`) |

No other fields are accepted (a field of another kind is refused too).
The text fields of `wmts` and `wms` have no spaces, quotes or `& ? # { }`.
Limits: 0–64 entries, 64 KiB. The files never hold key values: the
server puts each key in its url (`/api/basemaps`, URL-encoded), and an
entry whose key is not set comes back with `available: false` and a
`reason` naming the key; the menu shows it disabled, with the reason as its
tooltip. The served form has `available` and `reason` and no
`keyPlacement`. An engine can also refuse an entry: Giro3D has no
quantized-mesh terrain. Without a server (a static host) the viewer reads
`basemaps.json` and `basemaps.local.json` itself, with keys only from the
host's `config.json` (`basemap_keys`, §7).

A `3dtiles` entry (OGC 3D Tiles 1.0/1.1; Draco, meshopt, KTX2 and implicit
tiling decoded) is drawn over the globe, which keeps its `base` imagery and
the terrain chosen; its heights are its own, so the vertical offset is
saved under its id and estimated from the tileset alone (the Giro3D viewer;
CesiumJS's `sampleHeight` also sees the globe around it). A folder the
replay server serves (`--tiles name=FOLDER`) is offered without a file as
`tiles-<name>` (group *Local 3D tiles*, heights `ellipsoid`, attribution
the first line of text of the folder's `ATTRIBUTION.md` or `README.md`);
an entry with the same `url` in a basemap file replaces it.

Terrain on CesiumJS: `quantized-mesh` through `CesiumTerrainProvider`;
`terrarium` and `terrain-rgb` through the viewer's own heightmap provider
(`cesium/js/layers.js`: each tile decoded to 65 × 65 heights). On Giro3D:
`terrarium` (`giro3d/js/terrarium.js`) and `terrain-rgb` (Giro3D's
`MapboxTerrainFormat`) in an `ElevationLayer`. A basemap shown is imagery
on terrain, named `imagery+terrain` (`osm+mapterhorn`; `osm` on flat
terrain; `google3d`), as in `?basemap=`.

### Binary mesh (`/api/mesh`)

Little-endian; every section 4-byte aligned.

| Offset | Type | Content |
|---|---|---|
| 0 | 4 bytes | `"FA5M"` |
| 4 | UInt32 | version (1) |
| 8 | UInt32 | `n_cells` |
| 12 | UInt32 | `n_vertices` (ring vertices; the closing repeat is dropped) |
| 16 | Float64 | `origin_lon` (degrees; bounding-box centre) |
| 24 | Float64 | `origin_lat` |
| 32 | UInt32 × (n_cells+1) | `offsets`: cell i has vertices `offsets[i] … offsets[i+1]-1` |
| … | Float32 × n_vertices | `dlon` = vertex lon − origin_lon (degrees) |
| … | Float32 × n_vertices | `dlat` = vertex lat − origin_lat |
| … | Float32 × n_cells | `elevation` (m; NaN where unknown) |
| … | Float32 × n_cells | `base`: depth datum (m) — `sgs_z_min` for SGS runs, else the elevation |

Offsets from the origin in Float32 keep vertices to about 1 mm over a few
tens of kilometres. Cell order: a live run's simulation order (the frames
use the same order); a replay's file order. The fixture
`visualisation/viewer-common/test/fixtures/mesh_small.bin` is written by
`test/test_vis_server.jl` (`FLOODA5_UPDATE_FIXTURES=1`) and decoded by the
JavaScript tests, so both sides follow this table.

### WebSocket messages

| `type` | Payload | Sent |
|---|---|---|
| `hello` | `{protocol, mode, complete, frames, mesh_ready}` | First, on connect (a client that connects after the run ended learns it here) |
| `mesh` | `{n_cells}` | The mesh was set or replaced |
| `frame` | `{id, t, frames}` | A live frame was stored |
| `reindex` | — | The frame list changed other than by appending: re-read `/api/frames` |
| `complete` | `{frames}` | The run ended (no more frames) |

Messages carry no data: the client fetches what it displays.

A live run takes frames only while at least one client is connected (and
one at once when a client connects): a page that only polls `/api/frames`
sees nothing new until it opens the WebSocket.

### History

| Version | Change | LEGACY.md |
|---|---|---|
| ≤ 0.8.2 | Protocol version 1: GeoJSON mesh, `/mesh`, `/frames/count`, `WS /live`; CesiumJS only | §D6 |
| 0.8.3 | Protocol version 2 (this section); 0.8.4 the Giro3D viewer on the same protocol | — |
| 0.8.6 | `/api/ranges` | — |
| 0.8.7 | `/api/run`, `/api/about` | — |
| 0.8.8 | `/api/series` | — |
| 0.8.9 | Hazard variables, `/api/stats` (0.8.12: `time_max_water_depth`) | — |
| 0.8.10 | Local files read in the browser | — |
| 0.8.11 | Palette files, `/api/palettes` | — |
| 0.8.13 | Replays serve the file's `/statistics` | — |
| 0.8.15 | `?file=URL` (range requests); `palettes.json` in the repository (before: git-ignored, template `palettes.example.json`) | — |
| 0.9.5 | Basemap files (`basemaps.json`, `basemaps.local.json`), `/api/basemaps`; configuration `default_terrain`, `basemap_keys`, and `default_basemap` as `imagery+terrain` | — |
| 0.15.1 | Live: frames only while a WebSocket client is connected, paced by their cost; `frame_interval` in `/api/info`; on meshes above 1M cells `water_depth` and `velocity` only | — |
| 0.19.3 | Static layers: `/api/static/{name}`, `static` in `/api/info`, their ranges in `/api/ranges` and values in `/api/cell` | — |
| 0.19.4 | `/api/buildings/{tileset}`, `buildings` in `/api/info` | — |
| 0.19.5 | `start_time` in `/api/info` | — |
| 0.19.6 | `/api/inputs` (the server and the browser's local reader) | — |
| 0.20.0 | `no_bed_cells` in `/api/info`; a replay reads cells without a bed elevation as dry (depth and velocities 0, statistics NaN) | — |
| 0.20.2 | `/api/osm-buildings` (OpenStreetMap buildings on request), `osm_buildings` in `/api/info`; configuration `overpass_url` | — |
| 0.20.3 | `/api/osm-buildings`: a `fetch` needs the header `X-FloodA5: 1` (else 403 `"refused"`); one job at a time; `wet` at least 0.001; live jobs kept per `wet`; `fetch=update` and `tiles_missing`; at most 40 requests and 30 min a job; `height` over 1000 m or `building:levels` over 200 ignored | — |

---

## 7. Web viewer configuration

`GET /api/config` merges, in order: the defaults
(`visualisation/viewer-common/defaults.json`, which the viewer also reads
when there is no server), `visualisation/viewer-common/config.json`
(optional, git-ignored; template `config.example.json`), the server's own
settings (e.g. `web_replay.jl --offset`, `--autoplay`), then the keys
(environment or key file, below), `FLOODA5_CESIUM_URL`,
`FLOODA5_CHARTJS_URL`, `FLOODA5_H5WASM_URL`, `FLOODA5_TZLOOKUP_URL` and
`FLOODA5_OVERPASS_URL`.

| Key | Environment / key file | Default | Description |
|---|---|---|---|
| `protocol` | — | 2 | The server's protocol version (§6); the viewer logs a warning if it differs from its own |
| `version` | — | the repository's `VERSION` file | The FloodA5 version shown after the logo (since 0.9.1); a static host may put `version` in `defaults.json` |
| `ion_token` (`cesium_ion_token` in config.json) | `FLOODA5_CESIUM_ION_TOKEN` | `""` | Cesium ion token: Google Photorealistic 3D Tiles, Cesium World Terrain |
| `google_key` | `FLOODA5_GOOGLE_TILES_KEY` | `""` | Google Map Tiles API key (the other route to the Google tiles) |
| `cesium_url` | `FLOODA5_CESIUM_URL` | the CesiumJS 1.147 release on cesium.com | Base URL of a CesiumJS build (`…/Build/Cesium/`; a local copy for offline use) |
| `chartjs_url` | `FLOODA5_CHARTJS_URL` | Chart.js 4.5.1 from jsDelivr (`…/chart.js@4.5.1/+esm`) | The Chart.js ES module for the time-series plots (an ES module or the UMD build, e.g. a local copy for offline use) |
| `h5wasm_url` | `FLOODA5_H5WASM_URL` | h5wasm 0.10.3 from jsDelivr (`…/h5wasm@0.10.3/dist/esm/hdf5_hl.js`) | The h5wasm ES module the viewer reads local files with (`hdf5_util.js` must sit beside it — for offline use, a copy in `viewer-common/vendor/`, git-ignored, as `/viz/viewer-common/vendor/hdf5_hl.js`) |
| `tzlookup_url` | `FLOODA5_TZLOOKUP_URL` | tz-lookup 6.1.25 from jsDelivr (`…/tz-lookup@6.1.25/+esm`, CC0) | The ES module that gives the IANA time zone at a longitude and latitude (default export `(lat, lon) → zone`), loaded when *Show dates in → local time at the run* is first chosen; without it the viewer uses the longitude's offset (0.19.5) |
| `overpass_url` | `FLOODA5_OVERPASS_URL` | `https://overpass-api.de/api/interpreter` | The Overpass API interpreter the server asks for OpenStreetMap buildings (`/api/osm-buildings`, §6; used by the server, not the browser, which shows its host). Another public instance, or your own for heavy use (0.20.2) |
| `no_data` | — | `false` | The server has no run: the viewer opens with a prompt to open a file (`web_replay.jl` without a file) |
| `default_basemap` | — | `google3d` with a token or key, else `osm` | `google3d`, `none` or an imagery id of basemaps.json, optionally with `+terrain` (`osm+mapterhorn`); `terrain` (terrain + OpenStreetMap, the form before 0.9.5) still works (the page's `?basemap=` overrides) |
| `default_terrain` | — | `flat` | A terrain id (`flat`, `cesium-world-terrain`, or one of basemaps.json) under the default basemap (the page's `?terrain=` overrides) |
| `basemap_keys` | — | none | **Static hosts only**: `{"FLOODA5_…": "key"}` for the basemaps that need keys, read from the host's `viewer-common/config.json` when there is no server (with `default_basemap` and `default_terrain`; nothing else of it). These keys reach every visitor's browser: use keys restricted to the site's address (referrer or origin) where the provider allows it. The local server ignores it: it takes keys from the key files |
| `vertical_offset` | — | none | Offset (m) from model heights to ellipsoidal heights, used on basemaps with ellipsoidal heights (`web_replay.jl --offset`); without it the viewer estimates one per basemap and remembers it (`USER_GUIDE.md` §6.2) |
| `autoplay` | — | `false` | Start playing a replay when the page opens (`web_replay.jl --autoplay`; the page's `?autoplay=1` overrides) |

The page's own query parameters: `?basemap=`, `?autoplay=`, `?file=URL`
(§6), `?cachemb=N` (the frames the page, and its local-file worker,
keep: MB, default 512) and `?tilesmb=N` (the tiles of a local 3D tileset
the page keeps: MB, default 2048).

The two keys are looked up (`io/FloodA5Keys.jl`) in the environment
variable of that name, then in JSON key files: the file named by
`FLOODA5_KEYS`, `keys.json` in the repository root, `~/.flooda5/keys.json`
(template `keys.example.json`; `keys.json` is git-ignored and never served).

`visualisation/viewer-common/palettes.json`: a group's shared palettes,
offered by `/api/palettes` (§6, palette files); the server does not serve
it as a file, a static host does (the viewer then reads it directly).

Server tuning (environment only): `FLOODA5_VIS_INTERVAL` (s of wall-clock
time between kept live frames at least, default 1; live frames are taken
only while a WebSocket client is connected, besides the first and the last),
`FLOODA5_VIS_OVERHEAD` (the largest share of the run's wall time a live
frame's sync and push may take, default 0.05: the interval is at least
their cost divided by it; `/api/info` reports it as `frame_interval`),
`FLOODA5_VIS_BUDGET_MB` (memory for live frames, default 1024; beyond it the
interior frame closest in time to its neighbours is dropped, keeping the
first and the last) and `FLOODA5_VIS_MIN_FRAMES` (live frames kept whatever
the budget, default 16), `FLOODA5_VIS_VARS` (`auto`: the five frame
variables up to 1M cells, `water_depth` and `velocity` above; `all`;
`hazard`: the two), `FLOODA5_VIS_CACHE_MB` (memory for the
frames a replay has read from its file, default 1024, at most 48 frame ×
variable arrays), `FLOODA5_VIS_LINGER` (stop serving this
many seconds after a run instead of waiting for Ctrl-C).

---

## 8. Prepared mesh file (`X.prep.h5`)

What the model derives from a mesh before it runs — cell areas, the edge
list and its geometry, the boundary (ghost) edges, connectivity, the
gradient and momentum weights, the per-cell CFL length, the diamond
face-gradient table and the SWE face geometry: everything of the initial
state that depends on the mesh alone (`prepare_mesh`, `PreparedMesh`) —
kept beside the mesh file so that a later run on the same mesh reads it
instead of computing it (fast start-up). `X.parquet` →
`X.prep.h5` (`--prep-file` names another); written by the run that first
needs it, by mesh generation to a `.parquet` file and by
`--meshload X --mesh-only` (`USER_GUIDE.md` §2.4). It also holds the mesh
itself (`/mesh`), so that such a run reads neither the mesh file nor makes
per-cell objects: the mesh as flat arrays (`MeshData`). Results are the same
with or without it, bit for bit, output included. The reader and writer are
`io/FloodA5Prep.jl` (`PREP` in `FloodModel.jl`); which fields go in it,
`mesh/prepare/prepared_file.jl`. A cache: delete it at will.

```
/                 attrs: format = "flooda5-prepared-mesh", layout = 2,
                         flooda5_version, created_utc, mesh_sha256, mesh_size,
                         mesh_path, builder_digest, julia_version, blas, cpu
/mesh             the mesh file's columns, in its cell order (attr mesh_sha256)
/order_spatial    the mesh prepared in spatial (Morton) cell order
/order_file       … in the mesh file's cell order
```

`/mesh` holds what the GeoParquet reader returns for the mesh file
(`A5Grid.load_mesh_columns`; §1), as a record like a variant's (below):

| Item | Description |
|---|---|
| `cell_id`, `resolution` | Per cell, as stored |
| `center` | 2 × n: centre longitude; latitude (degrees) |
| `ring_start`, `coords` | The polygons: cell *i*'s vertices are `coords[:, ring_start[i]+1 : ring_start[i+1]]` (2 × n_vertices, lon; lat; as stored, closing vertex included) |
| `scalar_cols`, `static/k` | The scalar columns' names, in the file's order, and the k-th column's values (`NaN` for nulls) |
| `array_cols`, `array_lens`, `array/k` | The list columns' names, lengths and the k-th as a matrix (length × n; none when all its lists are empty) |
| `has_neighbours`, `nb_count`, `nb_index`, `nb_extras` | The neighbour lists, slot for slot: per cell the list's length (-1: none) and its entries as rows (1-based) or, negative, indices into `nb_extras` (IDs that are not cells of the file). A run reads only the lengths |
| `has_id_scheme`, `id_scheme` | The recorded cell-ID scheme (§1) |
| `meta_json` | The file's other `flooda5` metadata, JSON (bytes) |

Each order ("variant") is a group, written when a run first needs it (a
run keeps the file's order with `--cell-order file` and with unoriented
Q-centring, θ < 1 — SWE and `--scheme legacy`); a file can hold both. In a
group, one dataset per `PreparedMesh` field, named as the field: 1-D,
contiguous and uncompressed, the array in Julia's column-major order. The
group attribute `fields` is the table of contents, one line per field —
`name`, `kind`, `storage`, `dims` separated by tabs: `kind` is how to read
it back (`Float64`; `Int`, 1-based indices, 0 = none, as in Julia; `Bool`,
`BitArray`; `String`; `UInt8`), `storage` the dataset's type (`float64`,
`int32` — indices that fit —, `int64`, `uint8`) and `dims` its Julia shape
(`8x472681`; strings `width x n`, fixed-width bytes, zero-padded). Scalar
fields (`n_cells`, `max_neighbours`, `n_edges`, `n_boundary`, `has_sgs`,
`has_swe`, `has_diamond`) have storage `scalar` and their value in place of
`dims`. Other group attributes: `variant`, `built_utc`, `build_seconds`.

| Item | Description |
|---|---|
| `perm` | The cell order's permutation of the mesh file's cells (empty: the file's order) |
| `cell_ids`, `elevation`, `friction`, `cell_area`, `cell_lons`, `cell_lats`, `cell_length`, `boundary_mask`, `component` | Per cell, in the variant's order: normalised IDs, the mesh's columns (`friction` empty if none), plan area, centre, CFL length $`4A/P`$, boundary flag, connected-component label |
| `adj_matrix`, `wlsq_weights`, `cell_edge_index`, `mom_weights` | Per cell and neighbour slot (max_neighbours × n, or 2·max_neighbours × n) |
| `edge_*` | The edge list (`cell_i < cell_j`): cells, width, `L`, `cos_theta`, the Q-centring partners (not oriented), skew, `dx_m`/`dy_m`, the face normal |
| `ghost_*` | The boundary sides: cell, width, `L`, outward normal, midpoint offset, the interior neighbour and its distance under both `--open-boundary` rules (`_in`, `_leg`), `nodata` (faced a dropped nodata pixel), SGS slot, outflow slope and sill (meshes with SGS tables) |
| `swe_*` | The SWE interior-face geometry |
| `adjacency/` | The neighbour lists by cell ID: `keys` and `values` (CSR, `offsets` 0-based) as cell indices; IDs that are not cells of the mesh as negative indices into `extra` |
| `diamond_table/` | The diamond face-gradient table: its vertices (`vkey_lon`, `vkey_lat`, in the solver's vertex numbering, `DIAMOND_VERTEX_ORDER`: first use by the edges; their stencils `vptr`/`vcell`/`vw`, `vcond`, `vfallback` 0–3 = none, distance_avg, single, degenerate) and per edge `c_i`, `c_va`, `c_j`, `c_vb`, `valid`, `va_idx`/`vb_idx`, the vertex keys `va_key`/`vb_key` as vertex indices (`*_key_missing*`: the few that are not vertices) |

**When it is used.** Only if all of these match; otherwise the run prepares
the mesh, logs why (`prep_reason` in the output's run record) and writes
the file again:

- `format` and `layout` (this version's `PREP_LAYOUT`);
- `mesh_sha256`, the SHA-256 of the mesh file's bytes (no time-stamp
  shortcut; computed once per run and shared with the output's
  `/mesh/source`);
- `builder_digest`, the SHA-256 of the source text of the code that
  prepares a mesh — `prepare_mesh` and every function of the code base it
  reaches, followed through the compiled code (closures, keyword bodies,
  constructors, `Module.f` calls), with the plain constants they read, and
  the file's own record functions (`FloodA5Prep.builder_digest`) — so a
  change to that code makes every older file a miss;
- `julia_version` (the BLAS library and CPU are recorded, not compared);
- `/mesh` and the variant's group.

A run on a loaded mesh that it does not change (no `--dem`; no `--friction`
re-saved into it with `--meshout`) reads `/mesh` instead of the mesh file
when the key matches and the variant is there; otherwise it loads the mesh
file. A run also checks that the file's cells are the mesh's (count, cell order,
centres, elevations) and prepares in memory if not. Writing is atomic: the
file is written as `X.prep.h5.tmp-<pid>` and renamed over the old one,
carrying over the old file's other variant when that was valid. If the file
cannot be written or renamed (a read-only folder; on Windows, another
process reading it), the run warns and goes on with the mesh prepared in
memory. A mesh the run changes (DEM sampled, SGS tables built) is re-saved
first and so has a new checksum; a generated mesh not saved as GeoParquet
is prepared in memory only. `--rerun` prepares its extracted mesh afresh
(the recorded `--prep*` flags are dropped).

Size: about 0.9–1 KB per cell per cell order, plus about 180 B per cell of
`/mesh` (Carlisle res-20, 472,681 cells: 388 MiB in one order and 83 MiB of
`/mesh` beside a 68 MB mesh file; uncompressed, so that it reads fast).

```julia
P = FloodA5Prep
P.file_info("m.prep.h5")                     # root attributes and "variants"
r = P.read_variant("m.prep.h5", "spatial")   # every field, typed back (Dict)
pm = _prepared_from_record(r)                # the PreparedMesh (FloodModel.jl)
md = MeshData(_mesh_columns_from_record(P.read_mesh("m.prep.h5")))   # the mesh
```

### History

| Layout | Version | Change |
|---|---|---|
| 1 | 0.15.0 | The first (fast start-up stage C) |
| 2 | 0.18.1 | `/mesh`: the mesh file's columns, read by a run instead of the mesh file (stage E); layout-1 files are rebuilt |
