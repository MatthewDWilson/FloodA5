# FloodA5 — Data Formats

This document specifies all file formats used by FloodA5: GeoParquet mesh schema,
HDF5 simulation output, hydrograph input formats, and the CesiumJS binary wire
protocol.

---

## 1. GeoParquet Mesh File

Produced by `--meshout` — via `mesh/a5_bridge.py` for A5 meshes (`--meshgen`),
or via the pure-Julia generator `mesh/CartesianGrid.jl` for Cartesian meshes
(`--meshgen-cartesian`, `cartesian-formulation` branch; the final GeoParquet
*write* still goes through the same existing Python-side serialiser in both
cases — "no Python bridge" for the Cartesian backend means no Python is needed
to *generate* the geometry, not that file I/O avoids Python). Loaded by
`--meshload`, which doesn't distinguish between backends — everything
downstream of load is identical. Extension: `.parquet`.

### Geometry column

| Property | Value |
|---|---|
| Column name | `geometry` |
| Encoding | WKB via geopandas |
| CRS | EPSG:4326 (WGS 84, longitude/latitude) |
| Shape | A5: pentagon polygon — 5 vertices + closing repeat (6 coordinate pairs). Cartesian: square polygon — 4 vertices + closing repeat (5 coordinate pairs), counter-clockwise. |

### Required scalar columns

| Column | dtype | Description |
|---|---|---|
| `cell_id` | string | 16-character zero-padded hex ID. A5: the real A5 cell ID, e.g. `08a2a1072b59ffff`. Cartesian: same *shape* but a different meaning — `(row << 32) \| col`, hex-encoded, so e.g. row 40 col 6 is `0000002800000006`; trivially invertible, not a real A5 cell. The loader normalises both identically (see `A5_QUIRKS.md` §2); a non-hex ID from some future backend would also pass through unmodified rather than failing, since the normalisation falls back to the raw string. |
| `center_lon` | float64 | Cell centre longitude (degrees) |
| `center_lat` | float64 | Cell centre latitude (degrees) |
| `resolution` | int32 | A5 resolution level. `0` for Cartesian meshes (the concept doesn't apply — see the `cell_size_m` static column below for the actual cell size; `.resolution` is only ever read for display/logging, never branched on) |

### Static variable columns (added by FloodA5)

| Column | dtype | Added by | Description |
|---|---|---|---|
| `elevation` | float64 | `--dem` | Mean cell bed elevation (m). `NaN` if outside DEM extent. |
| `dem_registration` | float64 | `--dem` (0.8.0) | 1: the elevations were sampled at the DEM's pixel centres (GDAL pixel-is-area), or are the raster's own pixels (raster-aligned Cartesian meshes). Absent: sampled before 0.8.0 — half a pixel east and south of their positions (`mesh/A5Grid.jl` `_bilinear`); a warning is printed on `--meshload` |
| `sgs_cell_area` | float64 | SGS build | Geodetic plan area of cell polygon (m²) |
| `sgs_z_min` | float64 | SGS build | Lowest ground of the cell: over its working grid and the profiles of its sides (m) |
| `sgs_z_max` | float64 | SGS build | Highest ground of the cell, likewise (m) |
| `sgs_n_bins` | float64 | SGS build | Number of hypsometric levels (same for all cells) |
| `sgs_layout` | float64 | SGS build | Table layout: **4** since 0.8.0 (DEM sampled at pixel centres; `sgs_face_C`). Layouts 1–3 (≤ 0.7.1) are refused: rebuild the tables |
| `sgs_connectivity` | float64 | SGS build | 1: face activation levels from connectivity (`--sgs-connectivity on`, the default); 0: off |
| `sgs_n_grid` | float64 | SGS build | Working-grid points used for the cell |
| `cell_size_m` | float64 | Cartesian generator | Nominal cell edge length (m) used to generate the mesh — present only on Cartesian meshes. Constant across all cells in a given mesh, stored per-cell for consistency with how every other per-cell scalar is stored. |

### SGS array columns (layout 4, since 0.8.0; 3 in 0.7.x without `sgs_face_C`)

Stored as Apache Arrow list columns, one 1-D array per row (cell). `n_bins`:
hypsometric levels (default 100). `n_slots`: the longest neighbour list of
the mesh (5 on A5, 4 on Cartesian, 6 on hex…); slot k of a cell is the k-th
entry of its neighbour list, and its boundary sides take the slots without a
mesh neighbour, in polygon-side order. `NF` = 64 levels per face table.
Built by `build_sgs_tables!` (`mesh/A5Grid.jl`); formulation in
`HYDRAULICS.md` §9.

| Column | Length | Description |
|---|---|---|
| `sgs_elev_bins` | n_bins | Levels of the cell's curves (m), uniform from `sgs_z_min` to `sgs_z_max` |
| `sgs_vol_curve` | n_bins | Stored volume at each level (m³), level pool over the whole cell |
| `sgs_area_curve` | n_bins | Wetted plan area at each level (m²) |
| `sgs_wet_cx`, `sgs_wet_cy` | n_bins | Centroid of the wetted area at each level, m east / north of the cell centre (of the ground connected to the cell's main basin) |
| `sgs_edge_sills` | n_slots | Sill of the face in each slot (m): the lowest level of its table, i.e. its lowest activation level. NaN: no face |
| `sgs_face_zr` | n_slots | Height of the tabulated range above the sill (m) |
| `sgs_face_A` | NF × n_slots | Flow area of the face (m²) at level `sill + zr·((k−1)/(NF−1))²`, k = 1…NF; flat, level fastest |
| `sgs_face_P` | NF × n_slots | Wetted width of the face (m), same layout |
| `sgs_face_K` | NF × n_slots | Conveyance integral Σ dx·h^(5/3) of the face (m^(8/3)), same layout |
| `sgs_face_C` | NF × n_slots | Critical integral Σ dx·h^(3/2) of the face (m^(5/2)), same layout (0.8.0; `--sgs-critical`, HYDRAULICS §9.2) |
| `sgs_face_raise` | n_slots | Sill minus the lowest point of the face's profile (m): what connectivity added (0 with `--sgs-connectivity off`) |

The two cells of a face hold the same table. Above the top level the lookup
(`A5Grid.face_apk`) continues A with the full width `sgs_face_P[NF]`, and K as
`P·(d + c)^(5/3)` with `c = (K[NF]/P[NF])^(3/5)`; C likewise as
`P·(d + c)^(3/2)` with `c = (C[NF]/P[NF])^(2/3)` (`A5Grid.face_crit`).

Until 0.6.0 (layout 2) the face geometry was two per-cell columns,
`sgs_edge_area_curve` and `sgs_edge_perim_curve`, on the cell's own levels;
they are no longer written or read.

### Cell-ID scheme metadata (WP-M1)

The Parquet schema metadata carries a `flooda5` key with a JSON object, e.g.
`{"a5_id_scheme": "a5-v1", "pya5_version": "1.0.0"}` (plus `migrated_from` /
`migrated_by` after `mesh/migrate_mesh_ids.py`). `a5_id_scheme` is `a5-v0`
(pya5 0.x cell IDs), `a5-v1` (pya5 1.x), `cartesian`, `polygon` (the planar
families of `mesh/mesh_families.py`) or a DGGS family (`h3`, `igeo7`, `isea3h`,
`healpix`, `rhealpix`). Generated meshes add `mesh_family` and family keys —
for DGGS meshes `dggs_library`, `dggs_level`, `dggs_refinement_ratio`,
`dggs_equal_area`, `dggs_system`, `dggs_interior_valence` and, with a target
size, `target_dx_m` (`docs/MESHES.md` §1). Since 0.8.1 FloodA5 keeps these keys
when it re-saves a mesh (after DEM sampling, SGS tables) and writes them to
the output's `/mesh` attributes. Files without the key were written before
WP-M1 by pya5 0.7.x (or by other software): they are taken as `cartesian` if
every cell has resolution 0, else `a5-v0`, with a warning. The same cell has
different IDs in the two A5 schemes, so FloodA5 refuses to load a mesh of the
other scheme — see `A5_QUIRKS.md` §11.

### Adjacency column

| Column | dtype | Description |
|---|---|---|
| `neighbours` | list of string | Neighbour cell IDs (edge-sharing adjacency, up to 5 on A5 or 4 on Cartesian — i.e. up to the mesh's own `max_neighbours`). Variable-length — boundary cells with fewer neighbours than the mesh's maximum simply have a shorter list, rather than a fixed 5-slot layout with empty placeholders. Cell ID normalisation (16-char zero-padded hex) is applied on load; see `A5_QUIRKS.md` §2. |

### Reading in Python

```python
import geopandas as gpd
import pyarrow.parquet as pq

# Geometry and scalar columns
gdf = gpd.read_file("mesh.parquet")

# All columns including array columns
tbl = pq.read_table("mesh.parquet")
sgs_vol = tbl["sgs_vol_curve"].to_pylist()   # list of lists (one per cell)
```

### Reading in Julia

```julia
mesh = A5Grid.load_mesh_geoparquet("mesh.parquet")
# mesh.static_vars["elevation"]          → Vector{Float64}
# mesh.array_vars["sgs_vol_curve"]       → Matrix{Float64} (n_bins × n_cells)
```

---

## 2. HDF5 Simulation Output

Written by `--output`. Extension: `.h5` or `.hdf5`. Since 0.4.0 the file is
**format 2**: it records everything needed to reproduce the run
(`--rerun FILE.h5`) and to replay or analyse it without the original mesh
file. The writer and the reader live in one module, `io/FloodA5Output.jl`;
read files through it (`FO.read_frame`, `FO.read_var`, …, below) rather than
by dataset path, so scripts keep working across format versions. Files from
FloodA5 ≤ 0.3.x (format 1, `/frames/NNNNNN` groups, no run record or
geometry) are still readable through the same functions.

```
/                 attrs: format = "FloodA5 output", format_version = 2,
                         flooda5_version, created_utc
/run              the run record
/mesh             static mesh data, including the mesh file itself
/results          the time series: one dataset per variable
/summary          attrs written when the run ends (absent if it did not finish)
```

### `/run` — run record

| Item | Kind | Description |
|---|---|---|
| `argv` | dataset, JSON array | The command line, as given (empty for runs not started from the CLI) |
| `options` | dataset, JSON object | Every option after the `--scheme` defaults are applied (flow model, scheme, limiter, Courant number, η filter, open boundary, sources, …) |
| `git_commit`, `git_dirty` | attrs | Code version; `git_dirty` = uncommitted changes to tracked files |
| `git_diff` | dataset, text | The uncommitted patch (only when `git_dirty`) |
| `project`, `manifest` | datasets, text | `Project.toml` and `Manifest.toml` of the active environment (exact package versions) |
| `julia_version`, `hostname`, `cwd`, `backend`, `precision` (since 0.6.0), `threads`, `cell_order`, `flow_model`, `started_utc` | attrs | Environment and run settings |
| `inputs/NN/` | groups | One per input file the run read (`--friction`, `--inflow-point` hydrographs, `--inflow-bci` and its `.bdy`, `--bc-file`). Attrs `role`, `flag`, `argv_value` (as written in `argv`; empty for a `.bdy` found next to the `.bci`), `original_path`, `sha256`, `size`, `embedded`; dataset `bytes` (the file) when `embedded`. Files over 64 MB are referenced by path and checksum only. |

The DEM is not stored: the mesh (below) already holds what the simulation
used from it (cell elevations, SGS tables).

### `/mesh` — static data

| Dataset | Shape (C order) | dtype | Description |
|---|---|---|---|
| `cell_ids` | (n_cells,) | string | Cell IDs. Group attr `id_scheme` (`a5-v0`, `a5-v1`, `cartesian`, `polygon` or a DGGS family); since 0.8.1 also the mesh file's other metadata as group attributes (`mesh_family`, `dggs_level`, …; booleans as 0/1) — `FO.mesh_info` |
| `center_lons`, `center_lats` | (n_cells,) | float64 | Cell centre (degrees) |
| `elevations` | (n_cells,) | float64 | Bed elevation (m); `NaN` if not sampled |
| _static variables_ | (n_cells,) | float64 | The mesh's other per-cell scalars, e.g. `friction`, `sgs_z_min` |
| `cell_area` | (n_cells,) | float64 | Plan area (m²) |
| `polygon_offsets` | (n_cells+1,) | int64 | Cell *i*'s vertices are `polygon_lon/lat[offsets[i]:offsets[i+1]]` (0-based, CSR) |
| `polygon_lon`, `polygon_lat` | (n_vertices,) | float64 | Polygon vertices as stored in the mesh file (degrees) |
| `neighbours` | (n_cells, max_nb) | int32 | Neighbour cells in neighbour-list order, 0-based, `-1` = none |
| `edge_cells` | (n_edges, 2) | int32 | The two cells of each edge, 0-based (only with `flux_Q`) |
| `source/` | group | | The mesh file. Attrs `embedded` (`full` or `geometry`), `kind` (`file`: the loaded or `--meshout` file; `resaved`: a mesh generated in the run and not saved, saved for the output), `original_path`, `sha256`, `size`; datasets `parquet` (the GeoParquet file's bytes; `full` only) and `prj` |

All cell arrays are in the **mesh file's cell order** (the simulation may
reorder cells internally, `--cell-order spatial`; output is written back in
file order). `--embed-mesh geometry` leaves out `source/parquet` — for
sweeps on one large SGS mesh, where the copy would dominate the file — and
`--rerun` then uses the original mesh file after checking its checksum.

### `/results` — time series

| Dataset | Shape (C order) | dtype | Description |
|---|---|---|---|
| `t` | (n_frames,) | float64 | Simulation time (s) |
| `water_depth` | (n_frames, n_cells) | float64 | Depth above local bed (m) |
| `volume` | (n_frames, n_cells) | float64 | Stored water volume (m³) — primary state variable |
| `saturation` | (n_frames, n_cells) | float64 | Wetted fraction 0–1 (SGS: meaningful; standard: binary) |
| `velocity` | (n_frames, n_cells) | float64 | Velocity magnitude (m/s): WLSQ cell-vector reconstruction of face discharges divided by depth (since WP0, 2026-10; earlier files were not in m/s) |
| `vel_u`, `vel_v` | (n_frames, n_cells) | float64 | Eastward / northward velocity (m/s) |
| `flux_Q` | (n_frames, n_edges) | float64 | Flux per edge (m³/s), SGS runs with the R-A kernel only (`HYDRAULICS.md` §9.3); frames before its first non-zero value read as 0 |

In Julia the shapes read transposed: `(n_cells, n_frames)`. Datasets grow
by one frame per output time; chunks are one frame × up to 4096 cells,
deflate level 4. A whole frame is one contiguous read, and a cell's time
series one small read per frame. Against format 1 on existing runs
(`test/bench_output_format.jl`): time series 2–30× and whole-variable reads
3–6× faster; files within 3% of the size, or several times smaller with many
frames; writing 4–11% slower (tens of ms per frame).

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
`flooda5_version` (`FA.write_run_statistics!`, which adds them to an
earlier file from its frames, writes `added_by` instead). Read with
`FO.read_statistics(f)` → `(stats, attrs)` or `nothing`; `run_info`
includes the attrs as `statistics`.

### `/summary`

Attrs `completed`, `n_frames`, `n_steps`, `wall_simulation_s`,
`wall_first5_steps_s` (since 0.6.0: device set-up and the first five steps —
on a GPU mostly kernel compilation), `wall_since_start_s`, `vol_added_m3`, `vol_removed_m3`, `vol_domain_m3`,
`mass_balance_error_m3`, `vol_applied_m3`, `conservation_error_m3`,
`finished_utc`.

- `vol_added_m3`: the exact time integral of the inputs (rainfall,
  hydrographs, point sources); `vol_applied_m3`: what the time stepping
  actually added (Σ rate·Δt, rates evaluated at the start of each step).
  They differ by the sources' first-order time integration (a few % on a
  steep 10-minute hydrograph ramp; negligible for constant rates).
- `conservation_error_m3` = applied − in domain − removed: conservation
  alone (round-off). `mass_balance_error_m3` = added − in domain − removed,
  as in the run log, includes the time-integration difference.
- Before 0.4.2 the volume attrs and the mass-balance error were written as 0.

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
```

Every function also takes an open `HDF5.File`. Indices are 1-based.

### Reproducing a run

```
julia --project=. FloodModel.jl --rerun sim.h5                   # → sim_rerun.h5
julia --project=. FloodModel.jl --rerun sim.h5 --output b.h5 --backend gpu
```

The recorded command line is run again with the embedded mesh
(`--meshload`) and the embedded input files; mesh-generation flags are
dropped, and any flag given with `--rerun` replaces the recorded one. With
the same code (commit) and backend the frames are bit-identical
(`test/test_output_format.jl` O2–O4); a warning is printed when the code
differs from the recorded commit.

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

### Format 1 (FloodA5 ≤ 0.3.x)

`/mesh` with `cell_ids`, `elevations`, `center_lons`, `center_lats` (and
static variables); one group per output time, `/frames/000001/`, …, each
holding `t` and the per-cell variables above as `(n_cells,)` datasets
(`flux_Q` only in frames where it was non-zero). No run record, geometry or
summary. `io/FloodA5Output.jl` reads it; re-run such runs with 0.4.0 to get
a format-2 file.

---

## 3. Hydrograph Input Formats

### 3.1 Two-column CSV

The simplest format for `--inflow-point`. Two columns: simulation time in seconds
and discharge in m³/s. An optional header row is auto-detected (if the first row
is non-numeric, it is skipped).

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

Delimiter: comma or whitespace, auto-detected.

### 3.2 LISFLOOD-FP `.bdy` file

One or more named time series in a single file. Each series begins with a name line,
followed by a count, a time unit, and then paired rows of time and discharge. Time
units are `seconds`, `hours`, or `days`; FloodA5 converts all to seconds on read.
Comments (lines beginning `#` or `!`) and blank lines are ignored.

```
UPSTREAM_GAUGE
241
hours
0.0    0.0
1.0    5.2
2.0    18.1
...

TRIBUTARY
48
hours
0.0    0.0
1.0    0.8
...
```

When multiple series are present in a `.bdy` file, use the LABEL argument to
`--inflow-point` to select the desired series by name. `--inflow-bci` with `QVAR`
entries references series by name automatically.

### 3.3 LISFLOOD-FP `.bci` file

Specifies boundary condition entries for the domain. FloodA5 supports `P`-type
(point source) entries and `FREE` entries. Column layout:

| Col | Description |
|---|---|
| 1 | Entry type: `P` (point source), `N/E/S/W` (unsupported — see below), `F` (unsupported) |
| 2 | Longitude (or easting if `--bc-epsg` is set) |
| 3 | Latitude (or northing) |
| 4 | BC code: `QVAR`, `QFIX`, `FREE`, or `HFIX`/`HVAR` (see below) |
| 5 | For `QVAR`: series name in the companion `.bdy` file. For `QFIX`: discharge in m³/s. |

**`HFIX`/`HVAR` (fixed/time-varying water surface elevation — tide-style
boundary) entries are recognised by the parser but not yet implemented.**
They are logged with a warning and skipped rather than silently ignored or
misapplied. This is planned future work (see the roadmap in the top-level
`README.md`).

Example:

```
P   -2.8957   54.9090   QVAR   main
P   -2.9372   54.8838   QVAR   cummersdale
P   -2.9146   54.8843   QFIX   1.5
```

FloodA5 looks for a `.bdy` file with the same name stem as the `.bci` file in the
same directory. Use `--inflow-bdy` to specify a different path.

`N`, `E`, `S`, `W` (cardinal edge boundaries) are not supported, because FloodA5
domains can be arbitrary polygons with no axis-aligned boundaries. A helpful warning
is logged if these are encountered, directing the user to use `--bc-file` (GeoJSON)
instead.

---

## 4. GeoJSON Boundary Condition File (`--bc-file`)

A GeoJSON `FeatureCollection` where each feature is a `LineString` or `Polygon`
that marks a boundary segment. Boundary cells whose centres fall within 1.5× the
cell diameter of each feature geometry are assigned the specified BC type.

| Property | Value | Description |
|---|---|---|
| `bc_type` | `Closed`, `ZeroGradient`, or `Critical` | BC type to apply to matched cells |
| `label` | any string (optional) | Used in log output for traceability |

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

Cells not matched by any feature use the default BC type (`ZeroGradient` unless
`--closed-boundaries` is set).

---

## 5. AOI GeoJSON Input

Used with `--meshgen`. Must be a valid GeoJSON `Feature` or `FeatureCollection`
with a `Polygon` geometry in EPSG:4326.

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

The polygon must be closed (first and last coordinate pair identical). Coordinates
are `[longitude, latitude]` in decimal degrees (GeoJSON convention). Multi-polygon
AOIs are not currently supported.

---

## 6. Web viewer protocol (version 2, since 0.8.3)

`visualisation/VisualisationServer.jl` serves the globe viewers — CesiumJS
(`visualisation/cesium/`) and Giro3D (`visualisation/giro3d/`), which share
`visualisation/viewer-common/` (0.8.4) — over HTTP and a WebSocket, for a
running simulation (`--vis cesium|giro3d`) or a recorded one
(`visualisation/web_replay.jl`). The
protocol does not depend on the rendering engine: a binary mesh once, then one
variable of one frame at a time, as raw Float32, on demand. The server listens
on 127.0.0.1 and refuses requests whose `Host` header is not `localhost`,
`127.0.0.1` or `[::1]` (403). Version 1 (GeoJSON mesh, `/frames/count`, …,
≤ 0.8.2) is gone.

### HTTP endpoints

| Endpoint | Response | Description |
|---|---|---|
| `GET /` | 302 | → `/viz/{viewer}/index.html` (query kept), `viewer` = the server's (`cesium` default, `giro3d`) |
| `GET /viz/{dir}/{path}` | file | Viewer files; `dir` is `cesium`, `giro3d` or `viewer-common` (`..`, hidden files, `config.json`, `keys.json`, `palettes.json`, `basemaps.json` and `basemaps.local.json` refused) |
| `GET /api/config` | JSON | `{protocol, cesium_url, ion_token, google_key, …}` — §7 |
| `GET /api/info` | JSON | `{protocol, viewer, mode: "live"\|"replay", complete, frames, vars, derived, stats, mesh_ready, n_cells, label, flow_model, …}` (`derived`, `stats`: the hazard variables and statistics the run supports, since 0.8.9) |
| `GET /api/mesh` | binary | The mesh (below); 204 until it is set |
| `GET /api/frames` | JSON | `{complete, frames: [{id, t}, …]}` in time order |
| `GET /api/frames/{id}/{var}` | binary | Float32 LE, `n_cells` values in mesh order; 404 if absent. `var` may be a hazard variable (since 0.8.9), with the hazard parameters in the query — below |
| `GET /api/ranges?wet=0.05` | JSON | Colour ranges over the run (since 0.8.6): `{wet, frames, of, complete, vars: {var: {p02, p98, min, max, n}}}` — below; hazard variables too (with the hazard parameters, since 0.8.9) |
| `GET /api/stats/{name}` | binary | A statistic over the run (since 0.8.9), Float32 LE in mesh order, with the hazard parameters in the query; 404 if the run lacks its inputs — below |
| `GET /api/cell/{i}?frame={id}` | JSON | Cell `i` (0-based): `{id, lon, lat, elevation, base, values: {var: v}}` |
| `GET /api/series/{i}?var=V` | JSON | Cell `i` (0-based) over the frames kept (since 0.8.8; `var` default `water_depth`; hazard variables since 0.8.9, with the hazard parameters in the query as for frames; not the statistics): `{index, id, var, frames: [id], t: [s], values: [v or null]}`; 404 if the cell or variable is absent |
| `GET /api/run` | JSON | The run record (since 0.8.7; `{}` until set) — below |
| `GET /api/about` | JSON | Variable descriptions (since 0.8.7): `io/variables.toml` as JSON, `{variables: {name: {label, unit, definition, notes?, viewer?, references?}}, topics: {name: {title, text}}}` |
| `GET /api/palettes` | JSON | A group's shared palettes (since 0.8.11): `viewer-common/palettes.json` after the checks below, `{flooda5_palettes: 1, palettes: [...], error?}`; `palettes` is empty when the file is absent or fails (then `error` says why) |
| `GET /api/basemaps` | JSON | Basemaps and terrain (since 0.9.4): the entries of `viewer-common/basemaps.json` and `basemaps.local.json` after the checks below, keys put in, `{flooda5_basemaps: 1, basemaps: [...], error?}` — basemap files, below |
| `WS /api/live` | JSON messages | Notifications (below) |

Frame variables use the output file's names: `water_depth`, `velocity`,
`vel_u`, `vel_v`, `saturation` (a replay serves those present in the file).
Water level = `base + water_depth`. Frame ids are stable; live frames thinned
by the memory budget disappear from `/api/frames` (a `reindex` message says
so). Non-finite values in JSON are `null`.

`/api/ranges` (`VisualisationServer.run_ranges`): for each frame variable and
`level` (`base + water_depth`), the 2nd and 98th percentiles, minimum,
maximum and count of the values in wet cells (`water_depth ≥ wet`, default
0.05 m) over up to 24 frames spread evenly over the run (`frames` of `of`);
cells are subsampled evenly beyond 4 million values. A live run's ranges
cover the frames so far (`complete` false). Cached until the mesh or the
frames change.

Hazard variables and statistics (since 0.8.9; `analysis/hazard.jl`, the
same functions as `FloodA5Analysis`). Derived from `water_depth` and
`velocity` (both needed): `depth_velocity`, `hazard_rating` (Defra
FD2321), `hazard_class_arr` (ARR H1–H6 as 1–6; 0 dry) and `hazard_degree`
(Chen et al. 2019). Statistics (`run_statistics`, over every replay frame
or the live frames kept): `max_water_depth`, `max_velocity`,
`max_depth_velocity`, `max_hazard_rating`, `max_hazard_degree`,
`max_hazard_class_arr`, `time_max_water_depth` (s; the first frame with the
maximum depth, NaN if never wet; since 0.8.12), `time_first_flooded` (s; NaN
if never) and `flood_duration` (s); without velocity only the four depth
statistics. The
query parameters (`hazard_params`; missing or invalid ones take the
defaults, numbers are clamped): `landuse` (`fd2320` default, `pasture`,
`woodland`, `urban`, `none`), `mass` (kg, 75.1), `height` (m, 1.77),
`theta` (°, 75), `alpha` (3.064), `beta` (0.303), `flood_depth` (m, 0.1).
Statistics are computed once per parameter set and set of frames; a replay
whose file has `/statistics` (§2, 0.8.13) serves those that depend on no
hazard parameter — and the time of first flooding and the duration when
`flood_depth` is the file's — from the file instead. `/api/cell`
adds the hazard variables at `frame` (same query parameters).

`/api/run` (`VisualisationServer.set_run!`, the viewer's *Run* tab):
`FloodA5Output.run_record` — `run_info` (§2: version, git, environment,
`argv`, `options`, `inputs`, `mesh_source`, `summary`) without `project`,
`manifest` and `git_diff` (`git_diff_lines` counts it), plus `mesh`
(`mesh_info`, `n_cells`, `cell_area_min_m2`, `cell_area_max_m2`,
`cell_area_mean_m2`) and `frames` (`n`, `t_first`, `t_last`). Non-finite
numbers are strings (`"Inf"`). A replay adds `file` and `label`; a live run
builds it from the record its output file gets (`output`: that file's path;
inputs without checksums).

**The same API in the browser** (local files, since 0.8.10). A viewer page
can open an output file from the user's computer itself
(`viewer-common/js/local/`): h5wasm (HDF5 in WebAssembly) in a module
worker reads the file through Emscripten's WORKERFS — in place, a frame or a
cell's series at a time, never uploaded — and `localrun.js` answers
`/api/info`, `/api/mesh`, `/api/frames`, `/api/ranges`, `/api/stats`,
`/api/cell`, `/api/series` and `/api/run` as the replay server does for
the same file (a JavaScript port of `web_replay.jl`, `encode_mesh`,
`run_ranges`, `run_record` and `analysis/hazard.jl`; `/api/info` adds
`local: true`, and `label`, `source` and the run record's `file` are the
file's name). `test/test_vis_local.jl` and
`viewer-common/test/local.test.js` check the two against each other on the
fixture `viewer-common/test/fixtures/local_run.json` (from
`test/vis_local_fixture.jl`): binary answers equal to the last bit
(`hazard_degree` within 10⁻⁶: `Math.pow` vs Julia's `^`), JSON equal, the
mesh byte for byte. Without a server (a static web host) `/api/config`
falls back to `viewer-common/defaults.json`, `/api/about` to
`viewer-common/about.json` (generated from `io/variables.toml` by
`viewer-common/tools/make_about.jl`) and `/api/palettes` to
`viewer-common/palettes.json` (0.8.15); there is no WebSocket. Since 0.8.15
the file can also be on a web server (`?file=URL`, or a link in the *Open*
panel): a range request for its first bytes decides how it is read — 206:
in 64 KiB blocks fetched on demand (`js/local/rangefile.js` `RangeCache`;
synchronous range requests in the worker, adjacent blocks in one request,
at most 256 MiB cached), the size from `Content-Range` or a HEAD request's
`Content-Length`; 200: the whole file, downloaded into the worker's memory.
`/api/info` then has `source` = the URL and `remote` = {url, ranged, size}.
### Palette files (since 0.8.11)

One JSON format for the palettes a user exports from the viewer's editor
(and imports), and for a group's shared `palettes.json`
(`visualisation/viewer-common/palettes.json`, beside `config.json`; in the
repository since 0.8.15 — it was git-ignored, with a template
`palettes.example.json`, before):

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

### Basemap files (since 0.9.4)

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
| `kind` | — | required | Imagery: `xyz`, `wmts`, `wms`. Terrain: `terrarium`, `terrain-rgb` (the Mapbox/MapTiler encoding), `quantized-mesh` |
| `url` | all | required | http(s), at most 2048 characters, no spaces or quotes. `xyz`, `terrarium`, `terrain-rgb`: `{z}`, `{x}` and `{y}` (or `{-y}`, rows from the south), optionally `{s}` and `{key}`. `wmts`: RESTful with `{TileMatrix}`, `{TileRow}`, `{TileCol}` (optionally `{TileMatrixSet}`, `{Style}`, `{s}`), or a KVP endpoint without them. `wms`: the GetMap endpoint. `quantized-mesh`: the tileset's base (where `layer.json` is). `wms` and `quantized-mesh` allow only `{key}` |
| `attribution` | all | required | Plain text, 1–400 characters, shown with the map (CesiumJS's credits; the Giro3D viewer's credit line) |
| `attributionUrl` | all | — | http(s) link of the attribution |
| `group` | all | `Basemaps` (`Your basemaps` in basemaps.local.json) | Menu group (1–40 characters) |
| `subdomains` | xyz, wmts, terrain tiles | needed with `{s}` | 1–10 names, e.g. `["a", "b", "c"]` |
| `projection` | not quantized-mesh | `EPSG:3857` | Tile grid: `EPSG:3857` (GoogleMapsCompatible: one tile at zoom 0) or `EPSG:4326` (WorldCRS84Quad: 2 × 1 tiles at zoom 0); terrain tiles only `EPSG:3857` |
| `tileSize` | not quantized-mesh | 256 | 256 or 512 |
| `minZoom`, `maxZoom` | all | 0; 19 (imagery), 15 (terrain) | Zoom levels with tiles (0–24); beyond `maxZoom` the last level is enlarged |
| `bounds` | all | — | `[west, south, east, north]` in degrees: no tiles requested outside |
| `layer`, `tileMatrixSet` | wmts | required | WMTS layer and tile matrix set |
| `style`, `format`, `matrixIdPrefix` | wmts | `default`, `image/png`, `""` | Matrix ids are `matrixIdPrefix` + zoom (e.g. `EPSG:3857:` + 5) |
| `layers` | wms | required | WMS `LAYERS` |
| `styles`, `format`, `version` | wms | `""`, `image/png`, `1.3.0` | `version` is `1.1.1` or `1.3.0` |
| `heights` | terrain | `geoid` (terrarium, terrain-rgb), `ellipsoid` (quantized-mesh) | What the terrain's heights are above, for the vertical offset (USER_GUIDE §6.2) |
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

Cell order: a live run's simulation order (the frames use the same order);
a replay's file order. The fixture `visualisation/viewer-common/test/fixtures/mesh_small.bin`
is written by `test/test_vis_server.jl` (`FLOODA5_UPDATE_FIXTURES=1`) and decoded
by the JavaScript tests, so both sides follow this table.

### WebSocket messages

| `type` | Payload | Sent |
|---|---|---|
| `hello` | `{protocol, mode, complete, frames, mesh_ready}` | First, on connect (a client that connects after the run ended learns it here) |
| `mesh` | `{n_cells}` | The mesh was set or replaced |
| `frame` | `{id, t, frames}` | A live frame was stored |
| `reindex` | — | The frame list changed other than by appending: re-read `/api/frames` |
| `complete` | `{frames}` | The run ended (no more frames) |

Messages carry no data: the client fetches what it displays.

---

## 7. Web viewer configuration

`GET /api/config` merges, in order: `visualisation/viewer-common/config.json`
(optional, git-ignored; template `config.example.json`), the server's own
settings (e.g. `web_replay.jl --offset`), then the keys (environment or key
file, below), `FLOODA5_CESIUM_URL`, `FLOODA5_CHARTJS_URL` and
`FLOODA5_H5WASM_URL`. The defaults of the library URLs are in
`visualisation/viewer-common/defaults.json` (since 0.8.10), which the viewer
also reads when there is no server.

| Key | Environment / key file | Default | Description |
|---|---|---|---|
| `ion_token` (`cesium_ion_token` in config.json) | `FLOODA5_CESIUM_ION_TOKEN` | `""` | Cesium ion token: Google Photorealistic 3D Tiles, Cesium World Terrain |
| `google_key` | `FLOODA5_GOOGLE_TILES_KEY` | `""` | Google Map Tiles API key (the other route to the Google tiles) |
| `cesium_url` | `FLOODA5_CESIUM_URL` | the CesiumJS 1.147 release on cesium.com | Base URL of a CesiumJS build (`…/Build/Cesium/`; a local copy for offline use) |
| `chartjs_url` | `FLOODA5_CHARTJS_URL` | Chart.js 4.5.1 from jsDelivr (`…/chart.js@4.5.1/+esm`) | The Chart.js ES module for the time-series plots (since 0.8.8; an ES module or the UMD build, e.g. a local copy for offline use) |
| `h5wasm_url` | `FLOODA5_H5WASM_URL` | h5wasm 0.10.3 from jsDelivr (`…/h5wasm@0.10.3/dist/esm/hdf5_hl.js`) | The h5wasm ES module the viewer reads local files with (since 0.8.10; `hdf5_util.js` must sit beside it — for offline use, a copy in `viewer-common/vendor/`, git-ignored, as `/viz/viewer-common/vendor/hdf5_hl.js`) |
| `no_data` | — | `false` | The server has no run: the viewer opens with a prompt to open a file (`web_replay.jl` without a file, since 0.8.10) |
| `default_basemap` | — | `google3d` with a token, else `osm` | `google3d`, `none` or an imagery id of basemaps.json, optionally with `+terrain` (`osm+mapterhorn`); `terrain` (terrain + OpenStreetMap, as before 0.9.4) still works (the page's `?basemap=` overrides) |
| `default_terrain` | — | `flat` | A terrain id (`flat`, `cesium-world-terrain`, or one of basemaps.json) under the default basemap (since 0.9.4; the page's `?terrain=` overrides) |
| `basemap_keys` | — | none | **Static hosts only** (since 0.9.4): `{"FLOODA5_…": "key"}` for the basemaps that need keys, read from the host's `viewer-common/config.json` when there is no server (with `default_basemap` and `default_terrain`; nothing else of it). These keys reach every visitor's browser: use keys restricted to the site's address (referrer or origin) where the provider allows it. The local server ignores it: it takes keys from the key files |
| `vertical_offset` | — | none | Offset (m) from model heights to ellipsoidal heights, used on basemaps with ellipsoidal heights (`web_replay.jl --offset`); without it the viewer estimates one per basemap and remembers it (USER_GUIDE §6.2) |
| `autoplay` | — | `false` | Start playing a replay when the page opens (`web_replay.jl --autoplay`; the page's `?autoplay=1` overrides) |

The two keys are looked up (`io/FloodA5Keys.jl`, since 0.8.5) in the
environment variable of that name, then in JSON key files: the file named by
`FLOODA5_KEYS`, `keys.json` in the repository root, `~/.flooda5/keys.json`
(template `keys.example.json`; `keys.json` is git-ignored and never served).

`visualisation/viewer-common/palettes.json` (since 0.8.11; in the
repository since 0.8.15): a group's shared palettes, offered by
`/api/palettes` (§6, palette files); the server does not serve it as a
file, a static host does (the viewer then reads it directly).

Server tuning (environment only): `FLOODA5_VIS_INTERVAL` (s of wall-clock
time between kept live frames, default 1), `FLOODA5_VIS_BUDGET_MB` (memory
for live frames, default 1024), `FLOODA5_VIS_LINGER` (stop serving this many
seconds after a run instead of waiting for Ctrl-C).
