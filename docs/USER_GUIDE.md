# FloodA5 — User Guide

This guide is for running FloodA5 0.9.8: installation, the modelling
workflow, the choices that matter (mesh family, flow model, compute
backend), a complete CLI reference, worked examples, visualisation, and
reading and analysing the output. For the underlying physics see
[METHODS.md](METHODS.md) and [HYDRAULICS.md](HYDRAULICS.md); for the meshes
[MESHES.md](MESHES.md); for file formats [DATA_FORMATS.md](DATA_FORMATS.md);
for the test cases [TEST_CASES.md](TEST_CASES.md).

FloodA5 is a 2-D flood inundation model that runs on unstructured polygon
meshes of any family: discrete global grids (A5 — where the project started,
hence the name — H3, IGEO7, ISEA3H, HEALPix, rHEALPix) and planar meshes
(Cartesian grids, including grids aligned cell-for-cell with a DEM raster,
hexagons, Voronoi meshes, rotated Cartesian grids, or your own polygons).
Every flow model and option works on every family.

**The recommended path in one paragraph.** Build a mesh once (any family)
with the DEM sampled into it and save it; then run the default flow model,
`--flow-model standard` (local-inertial, with the `--scheme recommended`
numerical options), on CPU threads or, for meshes of roughly $`10^{5}`$ cells and
more, on an NVIDIA GPU (`--backend gpu`). Write an output file (`--output`):
it records the whole run, can be re-run bit for bit, replayed in the viewers
and analysed. Choose `--flow-model sgs` (sub-grid) or `--flow-model swe`
(full shallow-water equations) for the cases in §2.2. You do not need to set
any of the advanced numerical flags (§4.3a).

---

## 1. Installation

### 1.1 Prerequisites

**Julia 1.12 or later.** Download from [julialang.org](https://julialang.org/downloads/).
Install the binary for your platform; no compilation is required.

**Python 3.10 or later** for mesh generation (A5 and the other discrete
global grids, the planar mesh families) and coordinate handling. The setup
script (§1.2) installs the packages into the Python that Julia's PyCall uses:

```
pya5  geopandas  pyarrow  shapely  numpy  h3  dggal==0.0.6  ecrt==0.0.6  healpix-geo
```

(`h3` and `dggal` generate the H3, IGEO7, ISEA3H, HEALPix and rHEALPix
meshes; `healpix-geo` is used only by the tests.) FloodA5 uses PyCall's
Python (by default Julia's own Conda.jl Python, `~/.julia/conda/3`), not any
other conda environment; `julia setup.jl --python PATH` switches it.

**pya5 versions (A5 meshes only).** FloodA5 works with pya5 0.7.3 and 1.x.
pya5 1.0 changed the cell-ID encoding, so an A5 mesh written with 0.7.x is
refused under 1.x until you migrate it, using the Python that has pya5 1.x:

```bash
python mesh/migrate_mesh_ids.py test/carlisle/carlisle_mesh18_standard.parquet test/carlisle/carlisle_mesh18_standard_a5v1.parquet
```

The migrated mesh gives bit-identical results (`A5_QUIRKS.md` §11). To
upgrade an existing installation, `julia setup.jl --upgrade` installs pya5
1.x (re-running `setup.jl` without it does not upgrade an installed pya5)
and lists meshes under `test/` that still use 0.x IDs; `julia setup.jl
--migrate-meshes` migrates them in place, keeping each original as
`*_a5v0.parquet`. `--pya5 "pya5==0.7.3"` rolls back.

**CUDA (optional).** An NVIDIA GPU with CUDA.jl runs the simulation's time
steps (`--backend gpu`, every flow model; §2.3) and speeds up the
point-in-polygon step of DEM sampling. Without a functional GPU, FloodA5 uses
CPU threads.

### 1.2 Setup

Clone the repository and run the setup script from the project root:

```bash
git clone https://github.com/<your-org>/FloodA5.git
cd FloodA5
julia setup.jl
```

The setup script:
1. Activates the Julia project environment and installs all Julia packages
   (`Pkg.instantiate`), then the optional CUDA, GLMakie and BenchmarkTools.
2. Installs the Python packages above into PyCall's Python.
3. Runs a smoke test of the Python bridge (`mesh/a5_bridge.py`).
4. Checks for a functional CUDA GPU and reports whether GPU acceleration is available.

If any step fails, the script reports the error and continues. Failures in the
optional GPU step do not prevent the model from running. Options:
`julia setup.jl --help` (and the header of `setup.jl`).

**Two environments.** Run everything from the repository root with
`--project=.` (the full stack: GLMakie, CUDA, …). `--project=ci` is a minimal
headless environment that loads much faster (`julia --project=ci -e 'using
Pkg; Pkg.instantiate()'`); use it with `FLOODA5_NO_VIS=1`, which stubs out
GLMakie (the web globe viewers still work). The GPU backend and the GLMakie
viewer need the full environment.

### 1.3 Platform notes

FloodA5 is developed and tested on Windows; the continuous-integration tests
run on Linux. macOS is expected to work but has received limited testing.

**Linux / macOS:** The `.CondaPkg/` directory in the repository is a Windows artefact
from the CondaPkg.jl package manager. It can be safely ignored. The setup script
uses PyCall's bundled Conda on all platforms, so no separate Conda installation is
needed.

**Linux:** If `pya5` fails to install via pip (some distributions require a Rust
toolchain), try:

```bash
curl --proto '=https' --tlsv1.2 -sSf https://sh.rustup.rs | sh
# then re-run julia setup.jl
```

**macOS Apple Silicon:** CUDA is not available. Time steps and DEM sampling
run on CPU threads.

**Windows:** the Conda Python needs its `Library\bin` directory on `PATH`,
so call the Python mesh scripts from Julia (or with that directory on
`PATH`) rather than directly from Git Bash.

### 1.4 Verify the installation

```bash
julia --project=. FloodModel.jl --version
julia --project=. FloodModel.jl --help
```

The first prints `FloodA5 v0.9.8`, the second the full CLI reference. If
either errors, check that `setup.jl` completed without fatal errors and that
`python mesh/a5_bridge.py check` prints `pya5 OK`. The quickest end-to-end
check is the smallest test case (§5.11):

```bash
julia --project=. cases/run.jl run point_spread_smoke
julia --project=. cases/run.jl check point_spread_smoke
```

---

## 2. Workflow Overview

A typical FloodA5 run has three stages:

```
1. MESH GENERATION    AOI GeoJSON (or a raster) + cell size  →  .parquet mesh file
2. DEM SAMPLING       GeoTIFF DEM  →  cell elevations (+ SGS tables for --flow-model sgs)
3. SIMULATION         sources + BCs + duration  →  .h5 output (+ live viewer)
```

Stages 1 and 2 produce a reusable `.parquet` mesh; run them once, with
`--mesh-only`. Stage 3 can be re-run with different sources, roughness,
flow model (standard or SWE on any mesh with elevations; SGS needs the
tables) or duration without regenerating the mesh.

```bash
# Stages 1+2: generate the mesh, sample the DEM, save (any family; §2.1)
julia --project=. --threads 1 FloodModel.jl \
    --meshgen-dggs my_aoi.geojson --dggs a5 --dx 20 \
    --dem my_dem.tif --meshout my_mesh.parquet --mesh-only

# Stage 3: simulate on the saved mesh (default: standard flow, CPU threads)
julia --project=. --threads auto FloodModel.jl \
    --meshload my_mesh.parquet \
    --rainfall 30 --sim-duration 7200 \
    --output my_sim.h5 --output-interval 300
```

**Threads.** Simulations use `--threads auto`. For mesh generation
`--threads 1` is the recommended default: DEM sampling calls the
Python/GDAL bridge from a threaded loop, and if mesh generation crashes with
a low-level fault (e.g. `EXCEPTION_ACCESS_VIOLATION`) rather than a Julia
error, `--threads 1` has always resolved it (background: `LEGACY.md §U2`).

### 2.1 Choosing a mesh family

All solvers depend on the mesh only through its cell and face geometry and
its neighbour lists (the mesh contract, `MESHES.md` §1), so the families are
interchangeable from `--meshload` onward. What differs is the cell shape,
whether cells are equal in area, how the mesh covers the area of interest,
and how features such as channels line up with the faces.

| Family | Generate with | Cells | Covers |
|---|---|---|---|
| A5 | `--meshgen AOI --meshres N` (or `--meshgen-dggs AOI --dggs a5`) | pentagons, equal area, $`\times 4`$ per level | cells meeting the AOI polygon |
| H3, IGEO7, ISEA3H, HEALPix, rHEALPix | `--meshgen-dggs AOI --dggs FAMILY (--meshres N \| --dx M)` | hexagons (H3, IGEO7, ISEA3H) or quadrilaterals (HEALPix, rHEALPix); all but H3 equal area | cells meeting the AOI polygon |
| Cartesian (lon/lat) | `--meshgen-cartesian AOI --dx M` | squares of $`\approx M`$ metres | the AOI's bounding box |
| Cartesian, raster-aligned | `--meshgen-cartesian raster.tif` | one cell per pixel, in the raster's projected CRS; the raster is the bed | the raster's pixels with data (nodata pixels dropped, the sides facing them closed; `--keep-nodata` keeps them as inert cells) |
| Hexagons, rotated Cartesian, Voronoi (centroidal or jittered), imported polygons | `python mesh/mesh_families.py hex\|rotcart\|voronoi\|import …`, then `--meshload` | planar polygons | the bounding box, or the AOI with `--clip` |
| Your own | any GeoParquet that meets `MESHES.md` §1 | any simple polygons sharing whole sides | — |

Guidance:

- **Discrete global grids** (A5 and the `--meshgen-dggs` families) give
  globally consistent cell IDs and, except H3, equal-area cells. Their
  levels are discrete ($`\times 3`$ to $`\times 9`$ in area per level), so a target cell size is
  matched only roughly: `--dx M` picks the level whose mean cell area is
  nearest $`M^2`$, and the log line and the mesh metadata give the level chosen.
  `python mesh/dggs_families.py FAMILY --aoi FILE --list-levels` lists the
  cell size of every level over your AOI; `MESHES.md` §2 lists the levels
  near flood-model sizes (A5 level 18 ≈ 22 m at Carlisle).
- **Raster-aligned Cartesian** meshes reproduce a raster model's grid
  exactly, for comparisons with raster models such as LISFLOOD-FP and for
  SGS tables built from the pixels themselves (`--sgs-sampling pixels`,
  §5.3). To model on a coarser grid of exact pixel blocks, make a block-mean
  raster first: `julia --project=. cases/scripts/block_dem.jl dem.tif dem25.tif 5`.
- **Planar families** are for comparisons and for meshes of your own
  making; `mesh_families.py import` turns any polygon GeoParquet/GeoJSON into
  a FloodA5 mesh.
- Channels narrower than a cell are represented differently on different
  families (`HYDRAULICS.md` §15.12); the same benchmarks have been run on
  eleven families at about 22 m (`TEST_CASES.md` §8,
  `notebooks/06_mesh_families.ipynb`), which is the place to compare them.

### 2.2 Choosing a flow model

| `--flow-model` | What it solves | Use it for |
|---|---|---|
| `standard` (default) | Local-inertial equations (Bates et al. 2010) on cell-mean elevations, with the `--scheme recommended` numerical options | Most flood-inundation modelling. Fast. The closest local-inertial configuration to the full shallow-water reference on A5 and Cartesian meshes, and resolution-convergent (`HYDRAULICS.md` §15.10–15.11). |
| `sgs` (opt-in) | Local-inertial hydraulics on sub-grid geometry: each cell's volume–level table and one conveyance table per face, built from the DEM | Cells much larger than the DEM's pixels, where storage and conveyance inside a cell matter (partly wet cells, sub-cell channels, walls inside cells). Its geometry is exact (it stores what the pixels store); with local-inertial hydraulics it matches fine-grid standard flow closely, but at the Carlisle peak it stores 0.70–0.79 of the 5 m full-SWE benchmark: the head lost at constrictions needs momentum terms it does not have yet (`HYDRAULICS.md` §15.13–15.16). Needs a mesh built with `--flow-model sgs`. |
| `swe` | Full shallow-water equations: HLLC fluxes, hydrostatic reconstruction, MUSCL + SSP-RK2 (second order), cell-mean elevations | Flows where inertia and advection matter — dam breaks, rapidly varying or supercritical flow, flow around obstacles, head losses at constrictions — and as the reference for the local-inertial engines (`HYDRAULICS.md` §15.10). Typically 5–$`10\times`$ the time steps of `standard`. |

The default changed from `sgs` to `standard` in 0.5.0 (see §10).

### 2.3 Choosing a backend and precision

| Option | When |
|---|---|
| `--backend cpu` (default) | CPU threads (`julia --threads auto`). The Float64 reference; thread-deterministic. |
| `--backend gpu` | An NVIDIA GPU through CUDA.jl (full environment, `--project=.`), every flow model. The state stays on the GPU and is copied back for output and log lines; results agree with the CPU to round-off. In a continuous run the GPU overtakes the CPU at about $`10^{5}`$ cells (`ARCHITECTURE.md` §6a; `benchmarks/`, `notebooks/05_performance.ipynb`). Standard flow on a GPU needs edge momentum and the local CFL rule — the defaults. |
| `--precision float32` | With `--backend gpu`, for every flow model (`sgs` since 0.21.0, with `--sgs-momentum advection` since 0.22.0): fluxes, momentum and the SGS tables in single precision, volumes and mass totals in double, so mass is conserved as in Float64 and depths agree with it to about $`10^{-6}`$ m over short runs. About twice the Float64 rate on GPUs with slow double-precision arithmetic, from about $`10^{6}`$ cells (standard) and $`2.5 \cdot 10^{5}`$ cells (SWE) (`ARCHITECTURE.md` §6a). Output files stay Float64. |
| `--backend ka-cpu` | The GPU code path on the CPU, for testing. |

### 2.4 The prepared mesh (`X.prep.h5`)

Before it runs, the model derives what it needs from the mesh alone: cell
areas, the edge list and its geometry, the boundary edges, the gradient and
momentum weights, the diamond face-gradient table. On a large mesh that
takes minutes. The first run on a mesh (or mesh generation to a `.parquet`
file, or `--meshload X.parquet --mesh-only`) writes it to `X.prep.h5`
beside the mesh file; later runs on the same mesh read it in seconds.
Results are the same either way, bit for bit.

The file is used only if it matches the mesh file's bytes (its SHA-256),
the code that prepares meshes, the Julia version and the cell order of the
run (spatial, or the file's for SWE, `--scheme legacy` and
`--cell-order file`; a file holds both once both have been used).
Otherwise the run prepares the mesh again, says why in the log and writes
the file anew — so after updating FloodA5 the first run on each mesh may
take longer. It is a cache: delete it at will. The output's run record says
what happened (`prep_status`: `hit`, `built`, `memory`, `off`;
`DATA_FORMATS.md` §8).

| Flag | Effect |
|---|---|
| `--prep auto` (default) | Use the file when it matches, else prepare and write it |
| `--no-prep` (`--prep off`) | Prepare in memory; no file read or written |
| `--prep-rebuild` (`--prep rebuild`) | Prepare and write the file whatever it holds |
| `--prep-file FILE` | Use FILE instead of `X.prep.h5` beside the mesh (e.g. on a faster or writable disk) |

To prepare a mesh ahead of its runs (e.g. on a cluster's login node):
`julia --project=. FloodModel.jl --meshload X.parquet --mesh-only`. The
file takes about as much disk as the mesh file or more (0.7–1 KB per cell
per cell order). If it cannot be written (a read-only folder), the run warns
and goes on without it.

---

## 3. Preparing Your Inputs

### 3.1 Area of interest (AOI)

The AOI is a GeoJSON `Feature`, `FeatureCollection` or bare geometry with
`Polygon` or `MultiPolygon` geometry in EPSG:4326 (decimal degrees,
`[longitude, latitude]` — GeoJSON convention); a collection of several
features is taken as their union. Rings must be closed (first and last
coordinate pair identical). The AOI must not cross the antimeridian or
contain a pole (`MESHES.md` §1).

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
AOI polygon. `--meshgen-cartesian` and `mesh_families.py` cover the AOI's
bounding box (`mesh_families.py --clip` keeps the cells that meet the
polygon instead). A raster-aligned Cartesian mesh takes a raster in place of
the AOI.

Two AOIs come with the repository: `test/square/square_domain.geojson`, a
1.5 km square centred at 0° N, 0° E (the flat test cases), and
`examples/example_aoi.geojson`, a 0.25° × 0.15° box over the Thames at Oxford.

### 3.2 DEM

FloodA5 accepts any GDAL-readable raster format (GeoTIFF recommended). The DEM can
be in any projected or geographic CRS — FloodA5 reprojects sample coordinates into
the DEM's native CRS automatically using ArchGDAL. Elevations are sampled
with the DEM's values at its pixel centres (since 0.8.0; a mesh sampled
earlier loads with a warning — regenerate it).

The DEM should be finer than the cells: `--dem-method mean` (the default)
averages 256 points per cell. For `--flow-model sgs` the DEM is what the
sub-grid tables are built from, so SGS adds information only where the
pixels are much smaller than the cells (the Carlisle cases use a 5 m DEM
under 22–25 m cells).

Cells whose centres fall outside the DEM extent receive `NaN` elevation. These cells
are hydraulically inert (walls: no flux). Use `--dem-strict` to treat out-of-bounds cells
as an error if this is not acceptable.

### 3.3 Friction raster

A raster of Manning's $`n`$ (`--friction`; GeoTIFF, ESRI ASCII grid or any raster
GDAL reads) gives each cell the area-weighted harmonic mean of the pixels it
covers, $`n_i = A_i / \sum_p (a_{ip} / n_p)`$ with $`a_{ip}`$ the area of pixel $`p`$ inside the cell
(Wilson and Atkinson 2007, eq. 5, *Hydrological Processes* 21, 3576–3586,
doi:10.1002/hyp.6584; `HYDRAULICS.md` §11.5). Pixels that are nodata, NaN or
not positive are left out, so a cell the raster covers in part takes the mean
of its covered part; cells with no valid pixel (outside the raster, or all
nodata) use the global `--manning-n` (default 0.03 $`\text{s}/\text{m}^{1/3}`$).
`--friction-sampling centroid` takes the raster at the cell centre instead
(the rule before 0.12.0). A raster without a CRS (an ESRI ASCII grid without
a `.prj`) needs `--friction-epsg CODE`.

Given with mesh generation (`--meshgen…` and `--meshout`, with or without
`--mesh-only`), the raster is sampled once and saved in the mesh's `friction`
column, with its file name and the sampling in the mesh's metadata; later
runs on that mesh use it without the raster. At run time `--friction`
replaces the mesh's own column (the log says so).

Each face takes the harmonic mean of its two cells' $`n`$ (`--friction-face
harmonic`); `--friction-face legacy` keeps the rules before 0.12.0. The $`n`$ each
cell used is written to the output, `/mesh/manning_n`.

### 3.3a Start depth raster

A run starts dry unless `--start-depth FILE` gives the water depth (m) at
$`t = 0`$ as a raster: a GeoTIFF, an ESRI ASCII grid (e.g. a LISFLOOD-FP
`.wd` file) or anything else GDAL reads. Each cell gets the volume the
raster holds over it,

```math
V_i = \sum_p d_p \, \lvert \text{cell}_i \cap \text{pixel}_p \rvert ,
```

with the areas of the cell polygons' overlaps with the pixels measured
exactly in the raster's own coordinate reference system (the polygons'
vertices are transformed to it). The start volume is therefore what the
raster holds over the mesh, the same on any mesh that covers the same
ground; the cells' depths follow from their volumes as in the run (volume
over cell area; SGS: the level of the cell's elevation–volume table).
Nodata, NaN and negative depths count as 0; cells without a bed elevation
stay dry. The log and the output (`/initial`, [DATA_FORMATS.md](DATA_FORMATS.md) §2)
report what the raster holds in all, what lies outside the mesh and what
fell on dry-only cells.

A raster without a coordinate reference system (an ASCII grid without a
`.prj`) needs `--start-depth-epsg CODE` and is refused without it. The
model's cell areas are on a sphere, so where they differ from the areas in
the raster's CRS (about 0.3% at 50° latitude, the ellipsoid) the start
depths differ by as much while the volume is the raster's.

### 3.4 Hydrograph files

Time-varying inflows are specified as two-column CSV files (`t_s, Q_m3s`) or
LISFLOOD-FP `.bdy` files, placed with `--inflow-point` or through a
LISFLOOD-FP `.bci` file. See §4.4, §5.6–5.7 and [DATA_FORMATS.md](DATA_FORMATS.md) §3.
A hydrograph a run uses must have its times in order (equal times make a
step) and discharges ≥ 0, all finite; otherwise the run stops at set-up with
the series, the row and the value.
Rain varying in time is a series (`--rainfall-series`: `.rain`, `.bdy` or CSV,
mm/h by default) or a netCDF grid (`--rainfall-grid`), each either rates or
depths per interval (`--rainfall-units`): §4.4, DATA_FORMATS.md §3.4–3.6.

### 3.5 Boundary conditions

By default every boundary cell is open (`ZeroGradient`): under the default
scheme a free outflow at normal depth (`--open-boundary normal`), outflow
only. `--closed-boundaries` makes them all walls; a GeoJSON `--bc-file`
assigns `Closed`, `ZeroGradient` or `Critical` to boundary segments (§4.5,
DATA_FORMATS.md §4). Boundary cells are those with a polygon side that no
neighbour shares. On a raster-aligned Cartesian mesh the sides that faced the
raster's nodata pixels start closed. In order, the types are set by: the
default (open, or all closed with `--closed-boundaries`), those nodata sides
closed, `.bci` edge entries (`N`/`E`/`S`/`W`), `.bci` FREE points, and last
`--bc-file` features. So in a closed domain the `.bci` and `--bc-file`
entries open the sides they name, as in LISFLOOD-FP (closed by default, the
`.bci` opens). Before 0.18.0 `--closed-boundaries` came last and closed
those too (LEGACY.md §U3.5).

---

## 4. CLI Reference

All arguments are named flags; position does not matter. Run from the
repository root: `julia --project=. --threads auto FloodModel.jl [flags]`.
`--help` prints the reference, `--version` the version. A flag that takes a
value and is given last, with nothing after it, is an error, and so is a
number outside its flag's range (a negative `--sim-duration`, `--rainfall`
or `--manning-n`, `--dt-max 0`, a latitude beyond ±90°, …): the run stops
with an `ArgumentError` naming the flag before any mesh is read.

### 4.1 Mesh options

Exactly one of `--meshgen`, `--meshgen-cartesian`, `--meshgen-dggs` and
`--meshload`.

| Flag | Description |
|---|---|
| `--meshgen FILE` | GeoJSON AOI. Generates an A5 (pentagon) mesh through pya5: every cell that intersects the AOI. Requires `--meshres`. |
| `--meshres N` | The grid's level: required with `--meshgen` (A5 resolution; `A5_QUIRKS.md` §5), or one of `--meshres`/`--dx` with `--meshgen-dggs`. |
| `--meshgen-dggs FILE` | GeoJSON AOI. Generates a mesh of the discrete global grid named by `--dggs`: every cell that intersects the AOI (`mesh/DGGSGrid.jl` over `mesh/dggs_families.py`; `MESHES.md`). Requires `--dggs` and exactly one of `--meshres` or `--dx`. |
| `--dggs FAMILY` | `h3`, `igeo7`, `isea3h`, `healpix`, `rhealpix` (libraries h3 and DGGAL, installed by `setup.jl`), or `a5` (the `--meshgen` generator). With `--meshres N` the grid's level N; with `--dx M` the level whose mean cell area is nearest $`M^2`$ — the levels are discrete ($`\times 3`$ to $`\times 9`$ in area), so the cells are only roughly M across: the log line and the mesh file's metadata give the level. `python mesh/dggs_families.py FAMILY --aoi FILE --list-levels` lists the cell size of every level over an AOI. |
| `--meshgen-cartesian FILE` | Cartesian (4-connected, square-cell) mesh, pure Julia (`mesh/CartesianGrid.jl`). Given a GeoJSON AOI: a lon/lat grid over the AOI's **bounding box** (not its polygon), cell size `--dx`. Given a raster (`.tif`, `.tiff`, `.asc`): one cell per pixel, aligned cell-for-cell with the raster in its own (projected) CRS, with the raster as bed elevation; `--dx` is ignored and no `--dem` is needed. The raster's nodata pixels are left out and the sides that faced them are closed walls (a `--bc-file` feature, a `.bci` FREE point near them or a `.bci` edge entry opens them; `MESHES.md` §2). Rotated rasters are refused. |
| `--keep-nodata` | With `--meshgen-cartesian` on a raster: keep the nodata pixels as cells with a NaN elevation, which are inert (their faces walls) — the mesh before 0.11.0. |
| `--crs-op MODE` | How coordinates are transformed between a raster's CRS (and `--bc-epsg`) and WGS 84, for mesh generation and every raster a run reads: `pinned` (default) — one operation per CRS, PROJ's best for the mesh's (or the raster's) extent, logged with its accuracy and area of use, a warning when the extent reaches beyond that area, recorded in the mesh and the output; `per-point` — PROJ's choice per point, the behaviour before 0.13.0 (`MESHES.md` §2 "Coordinate transformations"; `LEGACY.md §G3`). Also `FLOODA5_CRS_OP`. |
| `--crs-eval julia\|proj` | Who evaluates a pinned operation: `julia` (default) — FloodA5's own evaluator of the operation's PROJ pipeline (`mesh/CRSEval.jl`; Transverse Mercator, geocentric conversions, Helmert and Molodensky–Badekas shifts, unit conversions, axis swaps), within $`10^{-8}`$ m of PROJ and the same to the bit on every machine; an operation it cannot evaluate (grid shifts, other projections) goes to PROJ with a warning. `proj` — PROJ itself, whose results move by a few units in the last place between CPUs (0.13.0–0.16.x; `LEGACY.md §G4`). The evaluator is recorded with each operation in the mesh and the output. Also `FLOODA5_CRS_EVAL`. |
| `--dx METRES` | Cell size: required with `--meshgen-cartesian` on an AOI; with `--meshgen-dggs`, the target cell size (see `--dggs`). |
| `--cartesian-lat-ref DEG` | Reference latitude for the `--dx` metres→degrees conversion of a lon/lat Cartesian grid (default: the AOI bounding box's mid-latitude). Cells are exactly square in metres only at this latitude. Only with `--meshgen-cartesian`. |
| `--meshout FILE` | Save the mesh to `.parquet` (GeoParquet, recommended) or `.geojson` (`--meshgen-dggs`: `.parquet` only). With `--meshload`, a mesh that the run changes (DEM sampled, SGS tables built) is saved here — or, without `--meshout`, back into the loaded file. |
| `--meshload FILE` | Load a saved GeoParquet mesh of any family — A5, Cartesian, DGGS, the planar families of `mesh/mesh_families.py`, or your own (`MESHES.md` §1). The mesh's metadata (family, DGGS level, …) is kept when it is re-saved and is written to the output (`/mesh` attributes). |
| `--mesh-only` | Generate (or load), sample the DEM, build SGS tables if `--flow-model sgs`, save, write the prepared mesh (§2.4) of a mesh saved as GeoParquet, and exit without simulating. |
| `--prep auto\|off\|rebuild`, `--no-prep`, `--prep-rebuild`, `--prep-file FILE` | The prepared mesh `X.prep.h5` beside the mesh file (§2.4): used when it matches, else written (`auto`, default); not used (`off`); written again (`rebuild`); kept elsewhere (`--prep-file`). |

Planar families are generated outside `FloodModel.jl`, with FloodA5's Python:

```bash
python mesh/mesh_families.py hex     --aoi AOI.geojson --dx 25 --clip --out hex.parquet
python mesh/mesh_families.py voronoi --aoi AOI.geojson --dx 25 --jitter 0.3 --lloyd 5 --seed 1 --out vor.parquet
python mesh/mesh_families.py rotcart --aoi AOI.geojson --dx 25 --angle 30 --out rot.parquet
python mesh/mesh_families.py import  --input polygons.gpkg --out mine.parquet
```

`--lloyd N` relaxes the Voronoi cells towards a centroidal tessellation
(`--lloyd 0`: jittered); `--centre centroid` uses polygon centroids as cell
centres (a non-orthogonal mesh). Then add the DEM with `--meshload … --dem`
(§5.2). Details: the header of `mesh/mesh_families.py`, `MESHES.md` §2.

### 4.2 DEM options

| Flag | Default | Description |
|---|---|---|
| `--dem FILE` | — | GDAL-readable elevation raster. Samples it onto the mesh and stores the elevations in the mesh file. On `--meshload`, an error if the mesh already has elevations (no silent overwrites); exception: with `--flow-model sgs --sgs-sampling pixels` the mesh keeps its elevations and `--dem` is used for the SGS tables only. |
| `--dem-strict` | off | Error if any cell falls outside the DEM extent. Default: assign NaN and continue with a warning. |
| `--dem-method mean\|centroid` | `mean` | `mean`: arithmetic mean of Halton-distributed points within the cell polygon. `centroid`: one bilinear sample at the cell centre (fast). |
| `--dem-samples N` | 256 | Halton candidate points per cell for `mean` sampling. |
| `--dem-seed N` | 0 | Halton sequence offset. Use different values for independent Monte Carlo uncertainty estimates. |
| `--dem-perturb E,SEED` | — | Adds to every valid DEM pixel, as it is read, a deterministic uniform perturbation in $`[-E, E]`$ m from the seed (SplitMix64), for sensitivity and round-off studies (`test/diag_sgs_roundoff.jl`). Recorded in the mesh's metadata (`dem_perturb`) and the output. |

### 4.3 Flow model, time step and backend

| Flag | Default | Description |
|---|---|---|
| `--flow-model standard\|sgs\|swe` | `standard` | The hydraulic engine (§2.2). |
| `--scheme recommended\|v0.2\|legacy` | `recommended` | The set of numerical options of the local-inertial engines (§4.3a). Leave it at the default. |
| `--backend cpu\|gpu\|ka-cpu` | `cpu` | Where the time steps run (§2.3). |
| `--precision float64\|float32` | `float64` | Working precision of the time steps; `float32` needs `--backend gpu` (or `ka-cpu`) (§2.3). |
| `--manning-n N` | 0.03 | Global Manning's roughness coefficient ($`\text{s}/\text{m}^{1/3}`$). |
| `--friction FILE` | — | Raster of Manning's n (§3.3): each cell the area-weighted harmonic mean of its pixels (Wilson and Atkinson 2007, eq. 5); `--manning-n` where it gives none. With mesh generation the n is saved in the mesh; at run time it replaces the mesh's own. |
| `--friction-sampling harmonic\|centroid` | `harmonic` | How a cell gets its n from the raster: `harmonic`, the area-weighted harmonic mean over the exact cell ∩ pixel areas; `centroid`, the raster interpolated at the cell centre (before 0.12.0). |
| `--friction-epsg CODE` | the file's | EPSG code of the `--friction` raster's CRS, for a file that has none (an ESRI ASCII grid without a `.prj`). |
| `--friction-face harmonic\|legacy` | `harmonic` | Manning's n of a face: the harmonic mean of the two cells', $`2/(1/n_i + 1/n_j)`$, in every flow model; `legacy`, the rules before 0.12.0 (the smaller of the two in standard flow, the mean in SGS and the SWE eddy viscosity). The same with uniform n. |
| `--sim-duration S` | 3600 | Simulation duration in seconds. With `--restart` (§4.6a): the event's end time, after the checkpoint's time. |
| `--dt-max S` | 60 | Upper bound of the adaptive time step (s). The step itself follows from the CFL rule; the test cases use `--dt-max 10` (Carlisle) and `--dt-max 2` (small planar domains). |
| `--courant C` | 0.7 (`sgs`: 0.5) | Courant number of the adaptive time step, in (0, 1]. SGS defaults to 0.5: at 0.7 its water surface in deep, fast channel flow breaks into cell-scale oscillations (0.7.0). |
| `--dt-source on\|strict\|off` | `on` | The source-aware bound on the time step (the default from 0.28.0). The step is chosen before its sources are added and a dry cell sets no limit, so on a dry domain the first step was `--dt-max` long (100 m³/s: 6000 m³ into one cell in 60 s). `on`: $`\Delta t^3 \le C^2 \ell^2 A / (g Q)`$ for a cell with point sources ($`Q`$ their discharge, $`A`$ the cell's area, $`\ell`$ its CFL length) that is dry with dry neighbours, and $`C^2 \ell^2 / (g r)`$ for rain of rate $`r`$ while a cell it falls on is dry — 4.3 s for 100 m³/s into a 20 m cell; a wet domain's step is unchanged. `strict`: every source cell, with the dose on top of the water it holds, $`g \Delta t^2 (h_0 + Q \Delta t / A) \le C^2 \ell^2`$ — shorter steps all through an event wherever a point inflow enters a small cell. For every flow model and backend; the log says how many steps the bound set (`HYDRAULICS.md` §5). `off`: the step before 0.28.0. |
| `--dt-floor none\|legacy` | `none` | The smallest adaptive step of standard flow and SGS. `none`: the CFL step only (the default from 0.25.0). `legacy`: the floor before 0.25.0, 0.1 s, scaled down in proportion when the smallest cell is under 1 m; it overrides the CFL step in water deeper than about 5 m on cells of 1 m or less (Courant 0.7), above the scheme's stability limit, and the run warns when it does (`HYDRAULICS.md` §5, §15.18). SWE has no floor. |
| `--dt-min S` | 0 (off) | The divergence guard (§4.6b): a step chosen shorter than S seconds stops the run before it is taken, with a frame and a checkpoint of the state, which `--restart` continues (with a lower `--dt-min`, or 0). The last step, shortened to end at `--sim-duration`, is exempt. At most `--dt-max`. |
| `--swe-max-substeps N` | 1000 | `swe` only. The divergence guard (§4.6b): a step that needs more than N sub-steps stops the run part-way through it (frame and checkpoint for inspection; not restartable). A step sub-steps only when water it was not sized for enters before its faces see it (`--source-order pre`); under `mid` the first sub-step is the whole step. |
| `--source-order mid\|pre\|post` | `mid` | When rainfall and point sources enter a step. `mid` (the default from 0.29.0, every flow model): after the face fluxes are computed and before the positivity limit and the volume update, as in LISFLOOD-FP 8.3; under `swe` the step's dose enters over its sub-steps. `pre`: before the face fluxes — a large inflow into a small cell then lifts the level its faces see by $`Q \cdot \Delta t / \text{area}`$, and the cell is emptied every step (the default for standard flow and SWE before 0.29.0). `post`: after the flux update (the SGS default 0.9.0–0.28.x; not for `swe`). Volumes and mass balance are the same in every order. Over shallow water a strong source's cell can still swing under `mid`; spread it with `--source-spread` or `--source-area` (§4.4; `HYDRAULICS.md` §11.3). |
| `--cell-order spatial\|file` | `spatial` | Order of the cells in memory during the run: along a Morton curve (faster) or the mesh file's order. Results agree to round-off (`HYDRAULICS.md` §15.5); output is in the file's order either way. |

**SGS options.** The first four act when the SGS tables are built (mesh
generation, or `--meshload … --dem` with `--flow-model sgs` on a mesh without
elevations); the last three
at run time.

| Flag | Default | Description |
|---|---|---|
| `--sgs-bins N` | 100 | Elevation bins of each cell's volume–level table. |
| `--sgs-samples N` | 1600 | Working-grid points per cell (its bounding box) for the tables; the grid is never coarser than the DEM's pixels allow, nor finer than a pixel. |
| `--sgs-connectivity on\|off` | `on` | A point of a face conveys only from the level at which it is connected, below the water, to the main basins of both cells: a barrier inside a cell closes the faces behind it up to its crest (or the sill of a gap through it). `off`: every face point conveys from its own elevation. |
| `--sgs-sampling bilinear\|pixels` | `bilinear` | `bilinear`: the tables sample a bilinear surface through the DEM's pixel centres. `pixels`: for a Cartesian mesh whose cells are whole blocks of the DEM's pixels (a raster-aligned mesh from a block-mean raster, `cases/scripts/block_dem.jl`), the tables are the pixels themselves — a cell stores exactly what its pixels store at each level, and a face's bed is, per pixel pair across it, the higher of the two. The mesh keeps its block-mean elevation. Any other mesh is refused (`HYDRAULICS.md` §15.16). |
| `--sgs-conveyance 2d\|lumped` | `2d` | How a face turns its DEM profile into conveyance. `2d`: $`K = \sum h^{5/3}`$ over the profile — each strip of the face carries its own Manning flow. `lumped`: one hydraulic radius $`A/P`$ for the whole face (kept for comparison). |
| `--sgs-path face\|cell\|off` | `face` | The slope across a face is taken over the distance between the wetted areas of the two cells, and the face's flow area projected on that direction, so a channel crossing cells obliquely keeps its own length and width. `face`: both cells' wetted areas are taken at the face's flow level (the higher of the two water levels). `cell` (also `on`): each cell's at its own level — the geometry of 0.7.0–0.16.x, which lets a nearly empty cell's fluctuating level drive the time step and checkerboard some meshes (`HYDRAULICS.md` §15.17). `off`: centre-to-centre distance and the face's full cut. |
| `--sgs-critical on\|off` | `on` | No face passes more than critical flow: each strip of the face at its own critical depth below the upstream cell's level (a weir or notch passes at most its weir discharge; outflow boundaries too). `off`: the local-inertial flux alone. |
| `--sgs-momentum none\|advection` | `none` | Momentum terms on the faces (any backend, Float64 or Float32, since 0.22.0; `HYDRAULICS.md` §9.8). `none`: local-inertial. `advection`: the flow's momentum carried upwind from face to face, so SGS loses head where a channel widens abruptly, draws the water surface down into a narrowing, carries supercritical flow and forms hydraulic jumps; the critical-flow limit counts the velocity head, and the time step the flow speed. Known limitation: it loses head where a channel crosses the cells obliquely (§9.8; `--sgs-mom-inflow speedcap` removes most of it). |
| `--sgs-mom-inflow projection\|speedcap` | `projection` | With `--sgs-momentum advection` (0.23.0, `HYDRAULICS.md` §9.8): the velocity the face term takes for the water entering the upstream cell. `projection`: its inflow momentum projected on the face's normal. `speedcap`: on faces that a sub-grid channel crosses (the flow path's blend below 1) the face may also take the inflow's speed, up to its own — a channel that leaves a cell through a face at an angle to its course is not charged the velocity head of a turn it does not make. Faces of a fully wet cell pair are unchanged. |
| `--sgs-mom-dt legacy\|area` | `legacy` | With `--sgs-momentum advection` (0.23.0): the area the time step's face speed $`\lvert Q \rvert / A`$ is read from. `legacy`: the rate area of the faces' flow limit (`face_A`, scaled by the flow-path length $`L/L_e`$), which understates the speed where the flow path is shorter than the cells' spacing (on a chute: 0.74 of it). `area`: the kernel's own flow area. Its last values are carried in checkpoints. Needs `--cfl-mode local` (the default). |
| `--sgs-mom-residence off\|on\|C` | `off` | With `--sgs-momentum advection` (0.23.0): a residence-time limit on the time step, $`\Delta t \le C \cdot \text{courant} \cdot V_i / \min(I_i, O_i)`$ over the cells ($`I`$, $`O`$ the discharges into and out of the cell, $`V`$ its volume), so that a cell the flow passes through is never emptied in one step and the positivity limiter does not set its depth. `on` is $`C = 1`$; a cell that only fills or only drains is not limited. Cells with less than 5 cm of water over their wetted area are left to the positivity limiter, and no cell's step is shortened more than twice below its own CFL step, so the run costs at most twice the steps. Needs `--cfl-mode local` (the default). |

**SWE options.**

| Flag | Default | Description |
|---|---|---|
| `--swe-order 1\|2` | 2 | Second order (MUSCL reconstruction, Barth–Jespersen limiter, SSP-RK2) or first order (Euler). |
| `--swe-viscosity C_E` | 0 | Eddy viscosity $`\nu_t = C_E \cdot h \cdot u_*`$ ($`u_*`$ the friction velocity from Manning); 0 = off. Typical river values $`C_E \approx 0.1`$–0.6. |

SWE's open boundaries are transmissive for outflow and a wall where the flow
points inwards; the `--scheme` options of §4.3a do not apply to it.

### 4.3a Advanced numerical options

**Most users never set these.** Each flag below that you do not give takes
its value from `--scheme` for the flow model you run (`scheme_options` in
`FloodModel.jl`); a flag you give always wins. The default,
`--scheme recommended` (since 0.3.0), gives:

- **standard** — gradient correction on with the `diamond-wetdry` face
  gradient; vector friction; positivity limiter, also at open boundaries;
  local CFL rule; edge momentum without Q-centring ($`\theta = 1`$); $`\eta`$ filter
  $`C_s = 0.05`$; open boundaries at normal depth; no momentum damping. The
  evidence: `HYDRAULICS.md` §15.10–15.11.
- **sgs** — vector friction; positivity limiter, also at open boundaries;
  local CFL rule; edge momentum without Q-centring; open boundaries at normal
  depth; no gradient correction, no $`\eta`$ filter. SGS's own options
  (`--sgs-conveyance 2d`, `--sgs-path face`, `--sgs-critical on`, Courant 0.5,
  sources after the flux update) are in §4.3.
- **swe** — none of these options applies.

| Flag | Values | `recommended`: standard | `recommended`: sgs | What it sets |
|---|---|---|---|---|
| `--gradient-correction` | `on\|off` (a value is required) | `on` | `off` | Non-orthogonal correction of the face-normal water-surface gradient (weighted least squares), instead of the two-point difference scaled by $`\cos\theta`$. |
| `--face-flux-method` | `legacy\|diamond\|diamond-wetdry` | `diamond-wetdry` | (does not apply) | How the corrected gradient is built: `diamond`, a face-local reconstruction from the two cell centres and the face's two vertices (exact for linear fields); `diamond-wetdry`, the same with the two-point gradient where the stencil includes a dry cell; `legacy`, a cell-centred gradient averaged onto the face. |
| `--gradient-correction-alpha` | 0–1 | 1.0 (no effect) | 1.0 (no effect) | Weight of the tangential term, only with `--face-flux-method legacy`. |
| `--friction-model` | `component\|vector` | `vector` | `vector` | Discharge magnitude in the friction term and Froude limiter: the full $`\sqrt{q_n^2 + q_t^2}`$ (`vector`, rotationally consistent) or the face-normal component only (`component`, Bates 2010 / LISFLOOD-FP, orientation-dependent). |
| `--limiter` | `legacy\|positivity\|hybrid` | `positivity` | `positivity` | Wet–dry / overdraft limiting: one scale factor per donor cell, $`s = \min(1, V / \text{total outflow})`$ (`positivity`); per-edge volume limiter and donor cap (`legacy`); the volume limiter with positivity scaling (`hybrid`). |
| `--boundary-limiter` | `legacy\|positivity` | `positivity` | `positivity` | Open-boundary outflow limited only by what the boundary cell holds (`positivity`), or also by the $`1/\Delta t`$ volume limiter and donor cap (`legacy`). |
| `--cfl-mode` | `legacy\|local` | `local` | `local` | Time step $`C \cdot \min`$ over wet cells of $`\ell/\sqrt{g h}`$, $`\ell = 4 \cdot \text{area}/\text{perimeter}`$ (`local`), or from the smallest cell area and the 99th-percentile depth (`legacy`). The GPU backend needs `local`. |
| `--momentum-model` | `edge\|cell\|blend` | `edge` | `edge` | Stored momentum per face (`edge`), a reconstructed vector per cell (`cell`), or a blend of the two weighted by $`\theta`$ (`blend`). `cell`/`blend`: standard flow on the CPU only. |
| `--q-centre-theta` | 0–1 | 1 (off) | 1 (off) | Q-centring weight $`\theta`$ (LISFLOOD-FP uses 0.9); 1 disables it. |
| `--q-centre-mode` | `legacy\|oriented\|consistent` | `consistent` (no effect at $`\theta = 1`$) | `legacy` (no effect at $`\theta = 1`$) | How Q-centring uses its collinear partner faces, where $`\theta < 1`$ (`HYDRAULICS.md` §15.4). |
| `--eta-filter` | $`C_s \ge 0`$ | 0.05 | 0 | Conservative free-surface filter against cell-scale noise, at a rate $`C_s \cdot \sqrt{g h}/\ell`$ independent of $`\Delta t`$; standard flow (`HYDRAULICS.md` §15.8). |
| `--open-boundary` | `normal\|legacy` | `normal` | `normal` | Open boundaries as a free outflow at normal depth (bed slope from the inward neighbour), or the water slope from the most outward neighbour (`legacy`, which held water back at outlets). |
| `--momentum-damping` | $`C_m \ge 0`$ | 0 | 0 | Divergence-free damping of circulating face discharges, an eddy viscosity $`\nu = C_m \cdot V \cdot \ell`$ at each vertex; standard flow with the diamond gradient. Reduces velocity noise in deep channels at some cost in conveyance; moves results away from the SWE reference (`HYDRAULICS.md` §15.9–15.10). |
| `--momentum-damping-scale` | `wave\|flow` | `wave` | `wave` | $`V = \sqrt{g h}`$ or the local speed $`\lvert u \rvert`$. |
| `--limiter-stats` | flag | off | off | Diagnostic: record how often each limiter and switch binds, by depth band (hourly log line, end-of-run table). Results unchanged. |

Under `--flow-model sgs`, `--gradient-correction on` applies an older,
unvalidated cell-centred correction (a warning is printed), and
`--face-flux-method diamond*` and `--momentum-model cell|blend` have no
effect (warnings).

**Earlier schemes.** `--scheme v0.2` reproduces the 0.2.x default exactly
(standard: hybrid limiter, consistent Q-centring at $`\theta = 0.9`$, no $`\eta`$ filter,
legacy open boundaries; it stored 60–80% more on the Carlisle test and did
not converge with resolution, `HYDRAULICS.md` §15.11). `--scheme legacy`
reproduces the 0.1.x behaviour, before the 2026-10 corrections (component friction,
legacy limiter and CFL, unoriented Q-centring at $`\theta = 0.9`$, which on A5 acts
as a $`\Delta t`$-dependent resistance, §15.4). The option-by-option description
written while these flags were research options: `LEGACY.md §U4.3a`.

### 4.4 Water source options

`--injection-point`, `--rainpoint` and `--inflow-point` are repeatable;
sources in the same cell are summed. Point sources go to the cell whose
centre is nearest the given point (up to 0.26.0 nearest in plain degrees,
which on meshes other than squares could be a neighbour: `LEGACY.md §U4.4`).
`--rainfall`, `--rainfall-series` and
`--rainfall-grid` exclude each other; with the last two each step adds the
exact integral of the rain over the step, so the volume added and the mass
balance's input agree (DATA_FORMATS.md §2 `/summary`). No rain falls on
inert cells (a NaN bed: outside the DEM, or nodata kept with `--keep-nodata`),
and none is counted there; a point source on one gets a warning.

**Footprints.** A point source enters one cell unless `--source-spread N` or
`--source-area` gives it more. In one small cell a strong source can only
leave through that cell's few faces within the step: the face fluxes are
capped at the Froude limit (0.8), so the cell must stand deep enough for
them to carry the discharge (300 m³/s out of one 5 m square needs about
3.3 m), and the explicit step can leave the cell itself empty or spiked
while its neighbours fill. The log warns when a source needs more than 1 m of
depth at the Froude limit to pass its peak discharge through the faces
around its cells. `--source-spread N` shares every point source over the N
cells nearest its point (in proportion to their areas; inert cells left
out); `--source-area LABEL=GEOJSON` gives one source the cells whose centres
lie inside a polygon. The sources then appear once per cell in `/inputs`,
under the same label.

Rain varying in time comes in one of two forms (DATA_FORMATS.md §3.6):

- **Rates** (mm/h, mm/s, kg m-2 s-1, m/s) — **recommended**. With
  `--rainfall-interp linear` (the default for rates) each value is the rate
  at its time, linear between the times, the first and last held before and
  after them. `--rainfall-interp step` holds each rate constant until the
  next time.
- **Depths per interval** (mm, m, kg m-2) — LISFLOOD-FP's dynamic rain:
  each value is the depth that fell between its time and the next, spread at
  a constant rate over that interval; the last at the rate over the previous
  interval, held. Always `step` (`linear` is refused). **Use this to
  benchmark against LISFLOOD-FP** with the same file.

The unit comes from the file (the netCDF `units` attribute; mm/h for a
series) unless `--rainfall-units` gives it. Check it: the same values read
as depths per 6 h or as mm/h differ by a factor of 6 or more. A file's
README is not its metadata — for example
`rain_wrf1p3_24h_from_14jul18.nc` (Alzette, LISFLOOD-FP 8.3 test data) holds
6-hour depths in mm (`units = "mm"`, about 25 mm over 24 h on average), not
rates in mm/h.

| Flag | Description |
|---|---|
| `--rainfall R` | Uniform rainfall rate in mm/hr applied to every cell that is not inert (default 0). |
| `--rainfall-series FILE[:SERIES]` | Uniform rainfall varying in time: values against time from a LISFLOOD-FP `.rain` file, a `.bdy` file (SERIES selects one of several) or a two-column CSV (time in s, value) — DATA_FORMATS.md §3.4. Rates in mm/h unless `--rainfall-units` says otherwise; by default linear between the times, the first and last rates held before and after them (as LISFLOOD-FP's `rainfall` keyword). |
| `--rainfall-grid FILE.nc[:VARIABLE]` | Gridded rainfall varying in time, from a netCDF file (DATA_FORMATS.md §3.5): VARIABLE (default: the file's only 3-D variable) over x, y and time, in the unit of its `units` attribute (or `--rainfall-units`): depths per interval (LISFLOOD-FP's dynamic rain) or rates. Mapped onto the cells once, conserving the raster's rain over the mesh; cells outside the raster or on its nodata get none (a warning gives how many). |
| `--rainfall-units U` | What the values of `--rainfall-series` / `--rainfall-grid` are, overriding the file: `mm`, `m`, `kg m-2` — depths per interval; `mm/h` (`mm h-1`, `mm hr-1`), `mm/s`, `kg m-2 s-1`, `m/s` — rates. Series default `mm/h`; grids default to their `units` attribute. |
| `--rainfall-interp linear\|step` | How the values vary between their times: `linear` (default for rates) or `step` (the value holds until the next time; the only choice for depths per interval, and the default for them). DATA_FORMATS.md §3.6. |
| `--rainpoint LAT,LON,RATE` | Localised rainfall at the nearest cell (mm/hr), applied to that cell's area only. Useful for point-source tests. |
| `--injection-point LAT,LON,RATE` | Constant volumetric injection at the nearest cell. RATE in m³/s. |
| `--inflow-point LAT,LON,FILE[,LABEL]` | Time-varying hydrograph at the nearest cell. FILE is a two-column CSV (`t_s, Q_m3s`) or a LISFLOOD-FP `.bdy` file. LABEL selects a named series from a multi-series `.bdy` file; defaults to the filename stem. |
| `--source-spread N` | Share every point source (`--injection-point`, `--inflow-point`, a `.bci` `P` entry) over the N cells nearest its point, in proportion to their areas; inert cells are left out. Default 1: the nearest cell. |
| `--source-area LABEL=GEOJSON` | The cells of the source LABEL (an `--inflow-point`'s LABEL, a `.bci` `QVAR` entry's series): those whose centres lie inside the polygon, sharing it by area; `--source-spread` does not apply to it. GEOJSON is a file or the GeoJSON text (Polygon, MultiPolygon, Feature or FeatureCollection; longitude, latitude in WGS 84). A label no source has, or a polygon without an active cell inside, is refused. Repeatable. |
| `--inflow-bci FILE` | Inflows and boundary types from a LISFLOOD-FP `.bci` file (DATA_FORMATS.md §3.3). Point (`P`) entries: `QVAR` an inflow hydrograph from a companion `.bdy` time-series file (same directory, same stem as the `.bci` by default), `QFIX` a constant inflow (m³/s), `FREE` open outflow at the nearest boundary side. Edge entries (`N`/`E`/`S`/`W` and a range of x or y): the boundary sides facing that way within the range, on the domain's outer edge — `FREE` opens them, `CLOSED` closes them, `QFIX`/`QVAR` (per unit width, m²/s) closes them and adds q × their width as inflow; each entry's selection is logged. `HFIX`/`HVAR` and `F` entries are not supported (logged). If given more than once, only the last is used. |
| `--inflow-bdy FILE` | Explicit path to the `.bdy` file for `QVAR` entries in `--inflow-bci`. Use when the `.bdy` and `.bci` files have different names or are in different directories. |

### 4.5 Boundary condition options

| Flag | Default | Description |
|---|---|---|
| `--bc-file FILE` | — | GeoJSON file assigning BC types to boundary segments. Each feature must have a `"bc_type"` property: `Closed`, `ZeroGradient`, or `Critical`. Boundary cells within $`1.5\times`$ the cell diameter of each feature are assigned the specified type. Cells not covered stay `ZeroGradient` (open), or closed where they faced a raster's nodata pixels (§3.5). |
| `--closed-boundaries` | off | Every boundary side starts closed (no outflow); `.bci` and `--bc-file` entries then open the sides they name (§3.5). Useful for mass-balance benchmarking. |
| `--bc-epsg CODE` | WGS 84 | Treat coordinates in `--inflow-bci` files as projected (easting/northing) in the given EPSG code: points are converted to longitude/latitude, and `N`/`E`/`S`/`W` ranges are matched against the boundary sides transformed into the CRS. Example: `--bc-epsg 27700` for British National Grid. |

### 4.5a Initial state options

| Flag | Default | Description |
|---|---|---|
| `--start-depth FILE` | dry | Start from the water depth (m) in a raster (§3.3a): each cell gets the volume of depth × area of its overlap with each pixel, so the start volume is the raster's over the mesh on any mesh. The initial state is the output's first frame (at $`t = 0`$, so cells wet from the start have their first flooding at 0) and its `/initial` group; the mass balance counts it. |
| `--start-depth-epsg CODE` | the file's | EPSG code of the `--start-depth` raster's CRS, for a file that has none (an ESRI ASCII grid without a `.prj`). Example: `--start-depth-epsg 2169` (LUREF, Luxembourg). |

### 4.6 Output options

| Flag | Default | Description |
|---|---|---|
| `--output FILE` | off | Write HDF5 simulation output (`.h5` / `.hdf5`, format 2). The file also records the version, git commit, command line, resolved options, input files and the mesh, so the run can be reproduced with `--rerun` and replayed or analysed without the mesh file ([DATA_FORMATS.md](DATA_FORMATS.md) §2). |
| `--output-interval S` | 60 | Seconds of simulation time between output snapshots. The snapshots are the run's first step, the first step to end at or after each multiple of S, and the end of the run; a snapshot is later than its multiple by less than a time step, and the lateness does not add up (up to 0.26.0 each interval was counted from the snapshot before: `LEGACY.md §U4.6`). 0 writes every step. |
| `--stats-interval S` | (the snapshots) | Statistics over the run in the output (`/statistics`): maximum depth and its time, maximum speed and $`D \cdot V`$, the ARR hazard class, time of first flooding and duration of flooding, gathered at the multiples of S seconds of simulation time, as the snapshots are (0 = every step). By default at the output snapshots, at no extra cost; a shorter interval catches peaks between snapshots, at the cost of computing cell speeds (and, on a GPU, copying the state to the host) that often. The globe viewers read them instead of deriving them from the frames. |
| `--flood-depth M` | 0.1 | Flooded threshold (m) of the time of first flooding and the duration in `/statistics`. |
| `--info-steps N` | 1000 | Steps between the progress lines in the log (time, Δt, wet cells, maximum depth, mass balance) and the source check. Log only: results do not change; a GPU run copies its state to the host for each line, so fewer lines are also faster. `--infosteps` is accepted too. |
| `--start-time T` | — | The date and time of t = 0, ISO 8601 with its zone: `2005-01-07T00:00Z`, `2005-01-07T01:00+01:00`, `2005-01-06T19:00-05` (a date alone is midnight UTC; a time without a zone is refused). Stored in UTC in the output (`/run` attribute `start_time`, read with `FO.start_time`) and shown in the *Run* tab; the globe viewers show dates and place the sun by it (§6.2). Results do not change. A restart keeps the checkpoint run's start time (another is refused, in a branch too). |
| `--embed-mesh full\|geometry` | `full` | `full`: store a copy of the mesh file (GeoParquet) in the output. `geometry`: store only the cell polygons, neighbours and the mesh file's checksum — for sweeps on one large SGS mesh, whose tables would otherwise dominate every output (Carlisle res-18 SGS: 179 MB). `--rerun` then needs the original mesh file, unchanged. |
| `--rerun FILE.h5` | — | Run again exactly the simulation recorded in `FILE.h5`, from its embedded mesh and input files (output `FILE_rerun.h5` unless `--output` is given). Any other flag given with it replaces the recorded one, e.g. `--rerun a.h5 --backend gpu`. With the same code and backend the frames are bit-identical; a warning is printed if the code differs from the recorded commit. |

The log prints a line per output snapshot (step, time, $`\Delta t`$, wet cells,
maximum depth, domain volume, volume removed, `mb_err` in m³) and, at the
end, a timing report and the mass balance (initial volume with
`--start-depth`, volume added, removed, in the domain, and the error in m³
and as a percentage of the initial and added volume).

### 4.6a Checkpoint options

A checkpoint is the model state at the end of a step — everything the next
step needs, so that the run can be continued from it bit for bit — in an
HDF5 file of its own ([DATA_FORMATS.md](DATA_FORMATS.md) §2b). Checkpoints are
off unless one of these flags is given.

| Flag | Default | Description |
|---|---|---|
| `--checkpoint-every DUR` | off | Save the state every DUR of wall-clock time (`N`, `Ns`, `Nm` or `Nh` — e.g. `30m`), to one file that each write replaces, and once more after the last step (`kind = end`). The interval runs from the end of the previous write (from the start of the time stepping for the first). |
| `--checkpoint-at T1,T2,…` | off | Save the state at simulation times (`N`, `Ns`, `Nm`, `Nh` or `Nd` — e.g. `1h,6h,1d`): at the end of the first step with $`t \ge T_k`$, a file each. The step is not shortened to land on $`T_k`$, so the checkpoint's `t` is at or just after it. Times after `--sim-duration` are not reached (a warning). |
| `--checkpoint-path P` | `<output>.ckpt.h5` | The `--checkpoint-every` file, and the stem of the `--checkpoint-at` files: `P` without `.ckpt.h5`. Required without `--output`. |
| `--restart FILE [flags…]` | — | Continue the run the checkpoint `FILE` was taken from, from its state, exactly as it would have gone on (below). `--output` is required; `--sim-duration` is the end time. |
| `--restart-mode MODE` | `continuation` | With `--restart`: `continuation` (the run, on) or `branch` (a scenario branch from the checkpoint's state: rain, sources, boundaries, friction, numerics or statistics options changed; below). |
| `--restart-clear GROUPS` | — | With `--restart`: drop the stored `rain`, `sources` and/or `boundaries` group (comma-separated) without a replacement — a branch. |
| `--restart-stats continue\|reset` | `continue` | With `--restart`: carry on the parent's statistics, or start them again with the state at `t0`. |

- **Names.** `--checkpoint-every`: `P`, by default the output's name with
  `.ckpt.h5` (`--output run.h5` → `run.ckpt.h5`). `--checkpoint-at`:
  `<stem>_t<T>s.ckpt.h5` with the *requested* time in seconds, zero-padded to
  six digits (`--checkpoint-at 1h` → `run_t003600s.ckpt.h5`; a fraction is
  kept: `run_t000090.5s.ckpt.h5`), so scripts can predict it; the actual
  time is in the file (`FO.checkpoint_info(p)["t"]`). Both flags can be given
  together.
- **A checkpoint never changes the run.** The frames, statistics and mass
  balance of a run with checkpoints are bit-identical to those without.
- **The end-of-run checkpoint** is taken after the last step and before the
  end-of-run frame and statistics. That last step was shortened to end at
  `--sim-duration`, so a run extended from it differs from a run that was
  longer from the start; a `--checkpoint-at` time before the end gives a
  state on the uninterrupted run's own steps.
- **Safe overwrite.** Each write goes to `P.partial` and then replaces `P`
  in one rename, so a crash mid-write leaves the previous checkpoint intact.
  On Windows the rename fails while another program has `P` open; the
  previous checkpoint is then kept, the new one stays in `P.partial`, and a
  warning is logged.
- **Failures.** A configuration error is refused before any work: a
  checkpoint path equal to the output or to an input file (the mesh, the DEM,
  …), no `--output` and no `--checkpoint-path`, `--checkpoint-path` alone, a
  malformed time, or a mesh
  the checkpoint cannot point to — a checkpoint refers to the mesh rather
  than copying it, so a mesh the run generates must be saved
  (`--meshout FILE.parquet`) or embedded in the output (`--output` with the
  default `--embed-mesh full`). A write that fails during the run (disk
  full, a directory removed) is a warning, and the run carries on.
- **The record.** The output's `/run` has the checkpoint options and the
  run's `run_uuid` (also in every checkpoint); its `/summary` the number of
  writes and failures and `checkpoints`, a JSON list of the files as they
  were last written (path, kind, t, step, `state_id`, bytes, seconds taken).
  `--rerun` drops the checkpoint flags: a rerun writes none unless they are
  given again.

Each write is logged with its kind, time, step, file, size and the seconds
it took, e.g.

```
[ Info: Checkpoints: every 1800.0 s of wall-clock time and at the end → D:\runs\run.ckpt.h5 (overwritten)
[ Info: Checkpoints: at t ≥ 3600.0, 21600.0 s → run_t003600s.ckpt.h5, run_t021600s.ckpt.h5 in D:\runs
[ Info: Checkpoint (at, requested t = 3600.0 s): t = 3601.37 s, step 5120 → D:\runs\run_t003600s.ckpt.h5  (612.4 MiB in 1.21 s)
[ Info: Checkpoint (interval, #1): t = 4012.9 s, step 5702 → D:\runs\run.ckpt.h5  (612.4 MiB in 1.18 s)
…
[ Info: Checkpoint (end of run, #14): t = 86400.0 s, step 120410 → D:\runs\run.ckpt.h5  (612.4 MiB in 1.2 s)
[ Info:   (an end-of-run checkpoint: its last step may have been shortened to end at --sim-duration, so a run extended from it can differ from a longer run)
[ Info: Checkpoints: 16 written
```

A checkpoint is read with `FO.read_checkpoint` (the state, in the
simulation's cell order) and `FO.checkpoint_info` (its run record, mesh
reference and accounting); DATA_FORMATS §2b. Sizes: 0.3–0.8 GB at 10 million
cells, about a second to write on an NVMe disk.

#### Restarting from a checkpoint (`--restart`)

```bash
# a day of rain, with a checkpoint at 6 h …
julia --project=. --threads auto FloodModel.jl --meshload mesh.parquet --rainfall-series rain.bdy \
    --sim-duration 86400 --output run.h5 --checkpoint-at 6h
# … continued from it (after a crash, or on another machine) to the end of the day
julia --project=. --threads auto FloodModel.jl --restart run_t021600s.ckpt.h5 --output run_b.h5
# … or further: the end time is the event's (a run extended past its first end)
julia --project=. --threads auto FloodModel.jl --restart run_t021600s.ckpt.h5 --output run_c.h5 \
    --sim-duration 172800 --backend ka-cpu
```

- **What runs.** The checkpoint records its run's command line and mesh.
  `--restart FILE` runs that command line again — the mesh from the
  checkpoint (`--meshload` of its GeoParquet file, or extracted from the
  output that embeds it), its input files from where they were, without its
  mesh-generation, output, checkpoint and start-depth flags — with the
  flags given after `FILE` replacing their stored values, and with the
  checkpoint's state as the initial state. The continuation is bit-identical
  to the run that wrote the checkpoint, on the same backend and precision
  (Float64 CPU threads and `ka_cpu` can be mixed).
- **Times.** `--sim-duration` is the event's end time, not the length of the
  continuation: by default the checkpoint run's own end; it must be after
  the checkpoint's `t`. A continuation from a `--checkpoint-at` (or
  interval) checkpoint is the uninterrupted run; one from an end-of-run
  checkpoint continues a run whose last step was shortened, so it can differ
  from a run that was longer from the start (§4.6a above).
- **The output.** `--output` is required and must be a new file (not the
  checkpoint's run's output, which is never appended to). It holds the
  frames after the checkpoint's time `t0` only, on the uninterrupted run's
  schedule: the parent output's frames up to `t0` followed by them are the
  uninterrupted series (`FA.stitch_restart(parent, child, var)`,
  `analysis/restart.jl`). `/statistics` continue the parent's (equal to the
  uninterrupted run's; a checkpoint from a run without an output starts them
  with the state at `t0`), `/summary` has the whole event's step count and
  volumes (mass balance included) but this file's frame count and wall
  times, `/initial` holds the state at `t0`, and `/run/restart` the
  checkpoint, its `state_id`, `t0` and the parent run's record (DATA_FORMATS
  §2). Checkpoints written by the continuation name the source as their
  parent (`parent_state_id`), and can be restarted in turn.
- **What may change.** A continuation is the same run: of the resolved
  options, only the end time, output, frame interval, backend, log
  (`--info-steps`, `--limiter-stats`), checkpoints, mesh embedding and the
  viewer may change. Another flow model, scheme or scheme option, precision,
  cell order, Courant number, Δt cap, source order, rain, source, inflow,
  boundary condition, friction (or input file content) or statistics option
  is refused, all differences listed (one table of option classes,
  `RESTART_OPTION_CLASSES` in `boundaryinputs/restart.jl`), with a pointer
  to `--restart-mode branch` when a branch would allow them (below).
  The start time (`--start-time`) is the event's clock: a restart keeps
  it (the same instant in another zone is no change; another is refused,
  in a branch too); a checkpoint from before the option has none.
- **Checks.** Before any work: the checkpoint's format version, that its
  write finished, the CRC32c of every dataset and its `state_id`
  (`FO.CheckpointError` otherwise); the output, end time, flow model, cell
  order and precision; and the mesh file's SHA-256 against the checkpoint's.
  After the set-up, the mesh as the solver sees it (`geometry_id`, counts of
  cells, edges and boundary edges, cell order and permutation) and every
  option and input file. `--meshload FILE` given with `--restart` replaces
  the recorded mesh; it is accepted if its geometry is the checkpoint's
  (other columns, such as friction, are then not compared). Different code
  (version, commit, uncommitted changes) is a warning, as with `--rerun`.
- **Reproducing.** The output records the command line as given
  (`--restart FILE …`) and the line that ran (`argv_effective`). `--rerun` of
  it restarts from the same checkpoint, which is an input referenced by its
  `state_id` (never embedded): it must still exist and hold that state.
- **Statistics.** `--restart-stats reset` starts the output's `/statistics`
  again with the state at `t0` (maxima, first flooding and duration over the
  restarted part only) instead of continuing the parent's; the flow is not
  affected.

#### Scenario branches (`--restart-mode branch`)

A branch runs a different scenario from a checkpoint's state: the event as
it was up to `t0`, then — for example — more rain, an inflow that stops, a
breach closed off, other roughness. Several branches from one checkpoint
share the expensive part of the run.

```bash
# the event up to 6 h, with a checkpoint there
julia --project=. --threads auto FloodModel.jl --meshload mesh.parquet --rainfall 10 \
    --inflow-point 54.90,-2.93,eden.csv --sim-duration 86400 --output base.h5 --checkpoint-at 6h
# branch A: the rain doubles from 6 h (the inflow carries on: another group)
julia --project=. --threads auto FloodModel.jl --restart base_t021600s.ckpt.h5 \
    --restart-mode branch --rainfall 20 --output rain20.h5
# branch B: the same rain, the inflow follows another hydrograph from 6 h (on the event's clock)
julia --project=. --threads auto FloodModel.jl --restart base_t021600s.ckpt.h5 \
    --restart-mode branch --inflow-point 54.90,-2.93,eden_high.csv --output eden_high.h5
# branch C: no inflow from 6 h, and closed boundaries
julia --project=. --threads auto FloodModel.jl --restart base_t021600s.ckpt.h5 \
    --restart-mode branch --restart-clear sources --closed-boundaries --output closed.h5
```

- **What may change.** The scenario — rain (uniform, series, grid), point
  sources, rain points, inflows, `.bci`/`.bdy` files, the boundary-condition
  file, closed boundaries, Manning's n and the friction raster —, the
  numerics (Courant number, Δt cap, source order) and the statistics options
  (`--flood-depth`, `--stats-interval`), besides what a continuation may
  change. The flow model, scheme and its options, precision, cell order and
  mesh may not (all differences are listed). Without `--restart-mode branch`
  any of these changes is refused, so a continuation cannot become a branch
  by accident; a branch that changes nothing is the continuation, bit for
  bit.
- **Groups.** The flags of the rain (`--rainfall`, `--rainfall-series`,
  `--rainfall-grid`, with `--rainfall-units`, `--rainfall-interp`), the
  point sources (`--injection-point`, `--rainpoint`, `--inflow-point`, with
  `--source-spread`, `--source-area`) and
  the boundaries (`--bc-file`, `--inflow-bci`, `--closed-boundaries`, with
  `--inflow-bdy`, `--bc-epsg`) are replaced as a group: giving one of them
  drops every stored flag of its group, so the flags given are the group's
  whole new set (give the inflows you keep again). `--restart-clear
  rain,sources,boundaries` drops a group with nothing in its place (open
  boundaries, no point sources, no rain). `--rainfall-interp`,
  `--inflow-bdy` or `--bc-epsg` alone replace only themselves.
- **Time.** The sources keep the event's clock: a hydrograph or rain series
  is read at the event's time — at `t0` the branch takes the series' value
  for `t0`, not its first row.
- **What happens at `t0`.** The water, momentum and output position are the
  checkpoint's. A boundary edge whose condition changes (open → closed, a
  `.bci` or GeoJSON segment) starts with no momentum; the others keep
  theirs. Changed statistics options start the statistics at `t0` (as
  `--restart-stats reset`). A friction change is logged as a physics change
  (a warning), a numerics change likewise — the branch's steps differ from
  the parent's from `t0` even where the water does not.
- **Mass balance.** The exact input across the branch is piecewise:
  `vol_added(t) = vol_added(t0) + I(t) − I(t0)`, the parent's input up to
  `t0` and the branch's sources since; `/summary` volumes are the event's
  (conservation and mass balance hold to round-off). A checkpoint of a
  branch carries this on, so it can be continued (or branched) in turn.
- **The record.** `/run/restart` has `mode = branch`, the changed options
  and input files with their class (`changes`; `physics` marks friction),
  `changed_classes`, the groups replaced or cleared, the ghost edges whose
  boundary changed, the input offset and how the statistics started
  (DATA_FORMATS §2). The parent's frames up to `t0` followed by the
  branch's are the branch's whole event (`FA.stitch_restart`).

### 4.6b When a run diverges

A run whose numbers stop being numbers is stopped at once (the divergence
guard). At the end of every step the volumes are tested (on any backend; the
test only reads, so a run it does not stop is bit for bit the run without
it). The first step that ends with a volume that is NaN or infinite ends the
run with an error that names the step, the time, the step's length and the
first such cell:

```
ERROR: DivergenceError: the volume of 3 cells is not finite after step 5121 (t = 3601.37 s, Δt = 0.7031 s);
the first is cell 48213 (id 12_3077_1840, lon -2.934512, lat 54.897203; cell 51377 of the output file):
volume NaN m³, depth NaN m, bed 12.41 m, area 99.6 m². A frame of this state is the last of D:\runs\run.h5
(frame 61). Checkpoint of this state: D:\runs\run_stop.ckpt.h5 (for inspection; it cannot be restarted).
```

Two limits, off or far away by default, stop a run that is heading that way:

- **`--dt-min S`**: the step chosen (CFL, `--dt-source`, `--dt-floor`) is
  shorter than S seconds. The run stops *before* the step, with the state
  of the step before — finite, so its checkpoint can be continued:
  `--restart run_stop.ckpt.h5 --dt-min 0` goes on bit for bit as the run
  without `--dt-min` would have. The last step, shortened to end at
  `--sim-duration`, is exempt.
- **`--swe-max-substeps N`** (`swe`, default 1000): a step that needs more
  than N sub-steps. The run stops part-way through the step; its checkpoint
  is for inspection only. Under `--source-order mid` (the default) an SWE
  step's first sub-step is the whole step, so the cap acts only under `pre`.

In each case:

- **The frame.** The state the run stopped at is the output's last frame, so
  a viewer shows where it broke; it is left out of `/statistics`. The
  output's `/summary` has `completed` false and `stopped` (`nonfinite`,
  `dt_min` or `swe_substeps`), `stop_step`, `stop_t`, `stop_cell` (as the
  output numbers its cells), `stop_cell_id`, `stop_checkpoint`
  ([DATA_FORMATS.md](DATA_FORMATS.md) §2).
- **The checkpoint.** `<stem>_stop.ckpt.h5`, the stem that of
  `--checkpoint-path` or else of the output — written also by a run without
  checkpoint flags (no output and no `--checkpoint-path`: none). It holds
  the whole state as it is (momentum, NaN and all; `FO.read_checkpoint`),
  with `kind = stop`, `stop_reason` and `stop_message`. `--restart` refuses
  it unless the reason is `dt_min`: restart from an earlier checkpoint
  (`--checkpoint-at`, `--checkpoint-every`) with other options.
- **The exit status** is 1; from Julia, `run_flood_model` throws a
  `DivergenceError` (`reason`, `step`, `t`, `dt`, `cell`, `cell_id`,
  `n_bad`, `frame`, `checkpoint`).

### 4.7 Visualisation options

| Flag | Default | Description |
|---|---|---|
| `--vis [MODE]` | off | Live visualisation. `makie` (the GLMakie window; also a bare `--vis`), `cesium` or `giro3d` (the web globe viewers, §6.2). |
| `--vis-port PORT` | 8080 | HTTP port of the globe viewers' server. Ignored for `--vis makie`. |
| `--open` | off | With `--vis cesium\|giro3d`: open the viewer in the default browser once the run is set up and the server listens. |
| `--replay FILE.h5` | — | Replay a recorded run instead of simulating: in the GLMakie window (options `--fps N`, `--var depth\|saturation\|volume\|velocity\|ring`, `--from T`, `--paused`, `--png OUT.png`, `--mesh FILE.parquet` for format-1 files), or with `--vis cesium\|giro3d [--vis-port P]` in a globe viewer (also `--offset M`, `--autoplay`, `--open`). §6.1, §6.2. |

---

## 5. Worked Examples

All commands run from the repository root. File names such as `my_aoi.geojson`
and `my_dem.tif` stand for your own inputs.

### 5.1 First run: a point source on a flat square

The quickest check that everything works — no DEM, a 50 m Cartesian grid
over the 1.5 km test square, 2 m³/s injected at its centre with closed
boundaries (the `point_spread_smoke` test case):

```bash
# mesh (no DEM: flat, all elevations zero)
julia --project=. --threads 1 FloodModel.jl \
    --meshgen-cartesian test/square/square_domain.geojson --dx 50 \
    --meshout square_dx50.parquet --mesh-only

# run, watching it in the GLMakie window
julia --project=. --threads auto FloodModel.jl \
    --meshload square_dx50.parquet \
    --injection-point 0.0,0.0,2.0 --closed-boundaries \
    --sim-duration 1200 --dt-max 10 --output-interval 300 \
    --output square.h5 --vis
```

The same on A5 pentagons: `--meshgen test/square/square_domain.geojson
--meshres 16` in place of `--meshgen-cartesian … --dx 50`. At the end the
log's mass-balance error is at round-off (the test case checks $`< 10^{-9}`$ of the
volume added) and the domain holds $`2\ \text{m}^3/\text{s} \times 1200\ \text{s} = 2400\ \text{m}^3`$.

### 5.2 A domain with a DEM: standard flow on any mesh family

Build the mesh once with the DEM sampled into it, then run (standard flow
and the recommended scheme are the defaults; nothing else to set):

```bash
# A5 at ~22 m (level 18; or --meshgen my_aoi.geojson --meshres 18)
julia --project=. --threads 1 FloodModel.jl --meshgen-dggs my_aoi.geojson --dggs a5 --dx 22 \
    --dem my_dem.tif --meshout a5.parquet --mesh-only

# another discrete global grid: IGEO7 hexagons at the level nearest 25 m
julia --project=. --threads 1 FloodModel.jl --meshgen-dggs my_aoi.geojson --dggs igeo7 --dx 25 \
    --dem my_dem.tif --meshout igeo7.parquet --mesh-only

# Cartesian 20 m over the AOI's bounding box
julia --project=. --threads 1 FloodModel.jl --meshgen-cartesian my_aoi.geojson --dx 20 \
    --dem my_dem.tif --meshout cart20.parquet --mesh-only

# Cartesian aligned with a (projected) raster: one cell per pixel, the raster is the bed
julia --project=. cases/scripts/block_dem.jl my_dem.tif my_dem_20m.tif 4    # e.g. 5 m → 20 m blocks
julia --project=. --threads 1 FloodModel.jl --meshgen-cartesian my_dem_20m.tif \
    --meshout cart20_aligned.parquet --mesh-only

# a planar family: hexagons from mesh_families.py, then the DEM
python mesh/mesh_families.py hex --aoi my_aoi.geojson --dx 15 --clip --out hex_raw.parquet
julia --project=. --threads 1 FloodModel.jl --meshload hex_raw.parquet \
    --dem my_dem.tif --meshout hex.parquet --mesh-only

# the simulation is the same on any of them
julia --project=. --threads auto FloodModel.jl --meshload a5.parquet \
    --rainfall 30 --sim-duration 7200 \
    --output a5_rain.h5 --output-interval 300
```

(For hexagons `--dx` is the side: `--dx 15` gives cells of 585 m², the area
of a 24 m square. The mesh-family cases choose each family's parameters for
equal mean cell area, `cases/registry/mesh_families.jl`.)

### 5.3 SGS (sub-grid) run

SGS needs its tables in the mesh, built with `--flow-model sgs` at mesh
generation (or when a mesh without elevations, such as a raw
`mesh_families.py` mesh, is loaded with `--dem`). A mesh with
tables also runs standard flow and SWE (the tables are then ignored).

```bash
# mesh + elevations + SGS tables (any family; this is A5 level 18)
julia --project=. --threads 1 FloodModel.jl \
    --meshgen my_aoi.geojson --meshres 18 \
    --dem my_dem.tif --flow-model sgs \
    --meshout a5_sgs.parquet --mesh-only

# run (Courant 0.5 and sources after the flux update are SGS's defaults)
julia --project=. --threads auto FloodModel.jl \
    --meshload a5_sgs.parquet --flow-model sgs \
    --rainfall 30 --sim-duration 7200 \
    --output a5_sgs.h5 --output-interval 300
```

Exact tables from the pixels, on a Cartesian mesh of whole pixel blocks
(`--sgs-sampling pixels`; the mesh keeps its block-mean bed, the fine DEM
gives the tables):

```bash
julia --project=. cases/scripts/block_dem.jl dem5.tif dem25.tif 5
julia --project=. --threads 1 FloodModel.jl --meshgen-cartesian dem25.tif --dem dem5.tif \
    --flow-model sgs --sgs-sampling pixels --meshout m25_sgs_px.parquet --mesh-only
```

SGS meshes built before 0.8.0 (table layout < 4) are refused: rebuild them.

### 5.4 Full shallow-water (SWE) run

The same mesh as standard flow; no tables needed:

```bash
julia --project=. --threads auto FloodModel.jl \
    --meshload a5.parquet --flow-model swe \
    --rainfall 30 --sim-duration 7200 \
    --output a5_swe.h5 --output-interval 300
```

Compare it with a standard-flow run at matched times with
`FA.compare` (§7) or `FP.difference_map` / `FP.extent_map` (§6.5).

### 5.5 GPU run and Float32

```bash
julia --project=. FloodModel.jl \
    --meshload cart5.parquet --backend gpu \
    --inflow-bci my_domain.bci --sim-duration 21600 --dt-max 10 \
    --output gpu.h5 --output-interval 900

# single precision on the GPU (any flow model)
julia --project=. FloodModel.jl --meshload cart5.parquet --flow-model swe \
    --backend gpu --precision float32 \
    --inflow-bci my_domain.bci --sim-duration 21600 --dt-max 10 --output swe32.h5
```

The GPU pays off from about $`10^{5}`$ cells (§2.3). The benchmark suite measures
your machine: `julia --project=. benchmarks/run.jl` (results in
`benchmarks/results/`, figures in `notebooks/05_performance.ipynb`).

### 5.6 Upstream hydrograph via LISFLOOD-FP files

```bash
julia --project=. --threads auto FloodModel.jl \
    --meshload my_mesh.parquet \
    --inflow-bci my_domain.bci \
    --sim-duration 432000 \
    --dt-max 30 \
    --output event.h5 --output-interval 3600
```

If the `.bci` file uses projected coordinates (e.g. British National Grid):

```bash
    --inflow-bci my_domain.bci --bc-epsg 27700
```

Edge entries open, close or feed a stretch of the domain's boundary, as in
LISFLOOD-FP: `N 75641 75666 FREE` opens the boundary sides that face north
between x = 75641 and 75666 (in the `--bc-epsg` CRS, or longitude without
it). On any mesh, an entry selects the sides whose outward normal is within
80° of its direction (the outline seen from that direction), whose extent along the axis (x for `N`/`S`, y for
`E`/`W`) overlaps the range, and that are on the domain's outer edge in that
direction (nothing of the domain lies beyond them — on a ragged catchment
outline, the first side met coming from that direction; not the bottom of a
bay that the domain overhangs, nor a nodata hole). A range narrower than a
side selects the side that holds it. The log line of each entry gives the
number of sides and cells, their width and their extent: check it. `QFIX`
and `QVAR` values on an edge are per unit width (m²/s): each cell gets q ×
the width its sides cover along the range (the total is q × the covered
length, on any mesh), and the sides are closed (the inflow is their flux).

### 5.7 Two-column CSV hydrograph

```bash
julia --project=. --threads auto FloodModel.jl \
    --meshload my_mesh.parquet \
    --inflow-point -43.386,172.648,river_inflow.csv,Upstream \
    --sim-duration 86400 \
    --output daily_sim.h5
```

`river_inflow.csv` format (header optional, auto-detected):

```
t_s,Q_m3s
0,0.0
3600,5.2
7200,18.1
10800,42.7
```

### 5.8 Closed-boundary mass balance check

Use `--closed-boundaries` to verify that no volume is lost during a simulation —
useful when validating a new domain or DEM.

```bash
julia --project=. --threads auto FloodModel.jl \
    --meshload my_mesh.parquet \
    --rainfall 50 --sim-duration 3600 \
    --closed-boundaries \
    --output closed_test.h5
```

The `mb_err` column of the log lines (m³) and the end-of-run mass-balance
error (m³ and % of the volume added) should stay at round-off level.
The output also records what each input applied between frames
(`/inputs/applied`, DATA_FORMATS.md §2): `FO.inputs_mass_check("closed_test.h5")`
checks the balance frame by frame and against `/summary`.

### 5.9 Custom friction raster

```bash
julia --project=. --threads auto FloodModel.jl \
    --meshload my_mesh.parquet \
    --friction land_cover_manning.tif \
    --rainfall 30 --sim-duration 7200 \
    --output friction_test.h5
```

The friction raster should contain Manning's n values (§3.3). Cells outside
the raster extent, or where it has no valid value, use the global
`--manning-n` value. To keep the n with the mesh, give the raster when the
mesh is generated:

```bash
julia --project=. --threads 1 FloodModel.jl \
    --meshgen-dggs my_aoi.geojson --dggs igeo7 --dx 20 --dem my_dem.tif \
    --friction land_cover_manning.tif --mesh-only --meshout my_mesh.parquet
```

Runs with `--meshload my_mesh.parquet` then use the saved n. Map the n a run
used with the output's `manning_n` (`FO.manning_n(path)`, or
`FO.read_var(path, "manning_n")`).

### 5.10 Reproduce, replay and view a run

```bash
# run again exactly what a file records (here on the GPU instead)
julia --project=. FloodModel.jl --rerun a5_rain.h5 --backend gpu --output a5_rain_gpu.h5

# replay in the GLMakie window, or in a globe viewer in the browser
julia --project=. --threads auto FloodModel.jl --replay a5_rain.h5
julia --project=. visualisation/web_replay.jl a5_rain.h5 --viewer giro3d --open

# the command that produced a file
julia --project=. -e 'include("io/FloodA5Output.jl"); println(FloodA5Output.run_info("a5_rain.h5")["argv"])'
```

### 5.11 Test cases

The test-case registry runs the project's benchmarks end to end — it
prepares their inputs, runs the simulations, analyses them and checks the
results (`TEST_CASES.md`):

```bash
julia --project=. cases/run.jl list                       # every case, its tier and status
julia --project=. cases/run.jl show channel               # what a case runs (the exact commands)
julia --project=. cases/run.jl run channel -P 2           # prepare and run (2 runs in parallel)
julia --project=. cases/run.jl check channel              # analyse and check against the expected values
julia --project=. cases/run.jl run smoke                  # a whole tier: smoke, standard, full
```

Inputs and outputs go to `test/case_runs/<case>/`; completed runs are reused
(`--fresh` re-runs them). The `carlisle*` cases need the Carlisle data in
`test/carlisle/`. The notebooks in `notebooks/` are worked accounts of the
cases, run through the same registry.

---

## 6. Visualisation

### 6.1 GLMakie viewer (`--vis makie` or `--vis`)

A native desktop window — no browser, no Cesium ion token, no configuration
required. Needs the full environment (`--project=.`, `FLOODA5_NO_VIS` unset).

- Mesh cells (any family) coloured by the selected variable
- Dropdown: depth · saturation · volume · velocity
- Colorbar with auto-scaling
- Diagnostics sidebar: step, time, wet cells, max depth, mass balance error

```bash
julia --project=. --threads auto FloodModel.jl \
    --meshload my_mesh.parquet \
    --rainfall 30 --sim-duration 3600 \
    --vis makie
```

**Replay of an output file.** The same window replays any run from its HDF5
output — whether or not it was visualised live, and while it is still
running (frames written so far):

```bash
julia --project=. --threads auto visualisation/replay.jl sim.h5
julia --project=. --threads auto visualisation/replay.jl sim.h5 --var velocity --from 3600 --fps 8
julia --project=. --threads auto FloodModel.jl --replay sim.h5          # the same
julia --project=. visualisation/replay.jl sim.h5 --from 7200 --png t2h.png   # one frame to PNG, no window
```

A frame slider scrubs to any output time, a speed slider sets the playback
rate (output frames per second) and Pause/Play drives playback; the display
menu and flow arrows work on the shown frame. The time-series strip shows
the whole run with a dotted marker at the shown frame:

- *Domain* volume and wet cells: read from the file (every frame).
- *Added*: rebuilt from the run record (rainfall, point sources and the
  embedded hydrograph / `.bci` / `.bdy` files, integrated as the model's
  mass balance) and checked against the recorded end-of-run total; not
  shown if it cannot be rebuilt or does not match, and never for format-1
  files.
- *Removed*: the file stores outflow only at the end of the run. Closed
  boundaries remove nothing; for open boundaries the strip shows
  added − domain (= removed + mass-balance error, labelled so) and the
  recorded end-of-run removed volume and error as ◆ markers.

Options: `--fps N`, `--var depth|saturation|volume|velocity|ring`, `--from T`
(s), `--paused`, `--png FILE`, `--mesh FILE.parquet` (format-1 files only:
they carry no mesh geometry). In Julia: `rd = FloodA5Replay.open_replay("sim.h5")`
(`visualisation/replay_data.jl`), then `MakieVisualiser.replay(rd)`.

### 6.2 Globe viewers: CesiumJS (`--vis cesium`) and Giro3D (`--vis giro3d`)

A web viewer on a 3D globe: the water surface is drawn at its height, so
with Google Photorealistic 3D Tiles flooded buildings stand out of the water.
It follows a running simulation live, or replays an output file, or opens
output files in the browser with no server run at all. There are two, with
the same controls and behaviour on two rendering engines —
**CesiumJS 1.147** and **Giro3D 2.0.7** (three.js); how to choose between
them: docs/GLOBE_VIEWERS.md. The server always offers both:
`/viz/cesium/index.html` and `/viz/giro3d/index.html`; `--vis` picks the one
`/` opens. Open the printed URL (default `http://localhost:8080`) in a
browser with WebGL 2 (any current Chrome, Edge or Firefox); `--open` opens it
for you. A live run prints it once the run is set up, just before the time
loop: nothing could be served while the mesh is loaded and the model set up
(minutes on meshes of millions of cells).

```bash
# live: the viewer follows the run; after the run it keeps serving until Ctrl-C
julia --project=. --threads auto FloodModel.jl --meshload mesh.parquet \
    --rainfall 30 --sim-duration 3600 --output run.h5 --vis cesium [--vis-port 8091] [--open]
#   … --vis giro3d                                       (the Giro3D viewer)

# replay an output file (format 2: the mesh is in the file)
julia --project=. visualisation/web_replay.jl run.h5 [--viewer giro3d] [--port 8091] [--offset 53.2] [--autoplay] [--open]
#   … --tiles lux=D:/tiles/luxembourg-central   (a local 3D tileset as a basemap; repeat for more)
julia --project=. FloodModel.jl --replay run.h5 --vis cesium|giro3d [--vis-port 8091]   # the same

# no run: open output files from this computer in the page (read in the browser)
julia --project=. visualisation/web_replay.jl [--viewer giro3d] [--port 8091] [--open]
```

A replay opens at the first frame and waits for *Play*; `--autoplay` (or
`?autoplay=1` in the URL) starts playing when the page opens.

**What is drawn.** One surface for the whole mesh, each cell flat at its
water level: `datum + depth`, where the datum is the cell elevation (standard,
SWE) or the cell's lowest sub-grid elevation (SGS). Cells shallower than the
*wet if depth ≥* threshold (default 5 cm) are not drawn. The surface is translucent and
depth-tested, so the photorealistic tiles (or terrain) hide it where the
ground or a building is higher — wet cells partly under buildings show as
water between them. *Depth × exaggeration* draws $`\text{bed} + \text{depth} \times N`$ instead
(for flat basemaps). *Bed surface* draws the mesh elevations, coloured by
height: the default on the flat basemaps, where there is no terrain (except
on meshes above 3 million cells: the page then warns of the memory a surface
takes, and the bed waits until you show it; GLOBE_VIEWERS.md "Measurements"). It has
its own colours: click its colour bar for a palette (default *terrain*),
a range (*auto*: 1st–99th percentiles of the bed elevations, or *fixed*)
and an opacity (below 1 the bed is translucent).
*Cell borders* draws each cell's outline as a white hairline (off by
default; faded out where cells are smaller than about 8 pixels). Hover over
a cell for its depth, level, bed and id.

*Smooth surface* (off by default) joins the cells at their corners:
each corner at the mean level of the wet cells sharing it, each cell's
centre at its own level, so the surface follows the water slope instead of
stepping from cell to cell. Colours blend across the cells (not with
classed palettes) and the surface is shaded by its slope (exaggerated 20
times for the shading, lit from the north-west). It is for viewing: the
flat cells show the model's values; smoothing interpolates between them and
blurs real jumps. *Smooth* under *Bed surface* does the same for the bed
(shading exaggerated 3 times). The corners are found when smoothing is
first switched on (0.9 s for the 582 000-cell 5 m Carlisle mesh; CesiumJS
then rebuilds the surface once, about 1 s); a frame then costs about
25 ms more on the CPU (90 ms in all with the texture upload on CesiumJS) at
that size, nothing noticeable for the 30 000-cell A5 mesh. Both choices
are remembered in the browser.

*Shading* (under *Smooth surface* and under the bed's *Smooth*; on by
default) shades the smooth surface by its slope. The slope is worked out
at each vertex (the area-weighted mean of the triangles that meet there),
then blended across each triangle, so the triangle fans do not show as
facets (since 0.9.3; 0.8.14 shaded each triangle by its own slope). For *depth ×
exaggeration* the shading slope is the bed's plus the exaggerated slope of
level minus bed, which is exact unless the depth datum differs from the bed
(SGS). On the 5 m mesh the corners and slopes cost about 35 ms of CPU per
frame.

*Smooth playback* (the *smooth* box beside the playback speed; on by
default; 0.9.3) plays continuously between output frames. The two frames either
side of the playback time are blended on the GPU. Depths blend linearly,
so a cell turns wet when its blended depth reaches *Wet if depth ≥*. That
is its crossing time, and fronts advance cell by cell instead of a thin
film fading in ahead of them. Class colours take the nearer frame. The
viewer measures its drawing rate and how long frames take to arrive. It
blends once per animation frame (at most 60 a second, every other frame
when drawing falls below 30 fps), and falls back to frame-by-frame
playback when frames arrive too slowly (slow links, files on the web) or
too few steps fit between frames. The step buttons, the slider and pausing
always show whole frames. On the 5 m Carlisle mesh it blends at 60 fps on
both engines (55–57 fps with the smooth surface on).

*Flow* (its own box in the *Layers* panel, off by default; both engines)
traces the flow with particles that leave fading white streaks on the
water surface, over whatever colours are shown, as in animated wind maps.
The particles move with the cells' velocities (`vel_u`, `vel_v`, bilinear
between neighbouring wet cells; while playing smoothly, blended like the
depths), start at random places in the water on screen, live about three
seconds and start again elsewhere on screen when they leave the water or
the view. Zoomed in, the same number of particles covers a smaller area, so
the streaks are denser (up to 64 times the density of the whole-domain
view). Slow water gives fainter streaks. *Density* scales the number of
particles (1× is about 80 000 if all of the view were wet, in proportion
to the wet area in view; at most 250 000);
*Speed-up* is how many times faster than the water the particles move
(chosen so that water at the run's typical speed, its 98th percentile,
crosses a fortieth of the domain in a second; the slider scales it,
0.05–20×); *Trail* is how long a streak takes to fade (0.2–8 s, default
1.5 s). The box and the three sliders are remembered in the browser: with
*Flow* left on, it is on again for the next run that has velocities. It works when
paused, during playback, while following a running model and with local
files. The box is disabled (the tooltip says why) when the run has no
velocities or a statistic over the run or an input is shown. The streaks are drawn
into a texture laid over the domain (4096 texels along its longer side),
so close up they are blurred. The particles are moved on the CPU: at the
default density (19 000 particles on the 30 000-cell A5 Carlisle run at
its peak in the whole-domain view, 27–31 000 in a close-up of the river)
this costs 1.4–2 ms per drawn frame, plus about 1 ms to draw the streaks;
70 000 particles cost 5–8 ms (measurements:
docs/GLOBE_VIEWERS.md). Scripts: `window.__flooda5api.flow.set({ on, density,
speed, trail })` and `.flow.state()`.

When zoomed out, 3D tiles and terrain are drawn from coarse levels of
detail that stand metres above the ground they simplify; the water is
therefore drawn slightly nearer the camera than it is — up to 1.5 % of its
distance, from 800 m away (nothing closer, so close views keep exact
occlusion) — so that shallow water is not hidden in large triangles. Terrain
basemaps (Cesium World Terrain, Terrarium) are coarse at middle distances
too, so there the shift comes in from 30 m and is full from 600 m.
An offset estimate beyond $`\pm 120`$ m (no geoid height is) means the basemap was
too coarse at that view — e.g. switching basemap while zoomed out to the
whole globe — and is neither used nor saved: zoom in to the domain
and press *Estimate*.

The Giro3D viewer draws a sky near the ground (pale blue at the horizon to
deeper blue overhead) and the atmosphere's halo around the globe from space.

**Colours.** Colour by water depth, water level, speed or (SGS) wetted
fraction. The range is, by default, fixed for the whole run: the 2nd to
98th percentiles over the wet cells of up to 24 frames spread over the run
(the server's `/api/ranges`; a live run's are updated as it goes). *frame*
uses the 1st–99th percentiles of the frame shown, *fixed* your own limits.
Click the colour bar to choose a palette: water (blue), brown flood water
(a narrow range around the colour of open brown floodwater in aerial
photographs), viridis, cividis, magma, turbo, blues, greys. The choice is
remembered per variable in the browser.

**Palettes** (since 0.8.11). The palette menus (water and bed) are grouped:
*Built-in* (the palettes above; *terrain* for the bed), *cmocean* (deep,
dense, turbid — a brown sediment map —, haline, speed, amp, tempo, thermal,
ice, rain), *Crameri* (Scientific colour maps 8.0.0: batlow, oslo, devon,
lajolla, davos, imola, lapaz, hawaii, roma, vik), *Shared* and *Your
palettes*. The scientific maps are fixed 256-entry tables shipped with the
viewer (`visualisation/viewer-common/colormaps.json`, generated from
ColorSchemes.jl 3.31.0 by `viewer-common/tools/make_palettes.jl`); both
families are under the MIT licence — cmocean © 2015 Kristen M. Thyng
(Thyng et al. 2016, *Oceanography* 29(3)), the Scientific colour maps
© 2023 Fabio Crameri (Crameri 2018, doi:10.5281/zenodo.1243862); the
licence texts are in the JSON file. Hover over a group's heading for its
source.

*Edit palettes…* at the end of a menu opens the editor of your own
palettes: a name, a list of colour stops (a colour and a position from 0 to
1; *Add stop* splits the widest gap, ✕ removes one, 2–32 stops), *Reverse*,
*Even* (space the stops evenly), *Start from* (7 samples of any palette, to
adjust), a preview, and *Save*, *Use for water* or *Use for bed*. Colours
between stops are interpolated in OKLab (perceptually more even than RGB).
Your palettes are kept in this browser (with the other viewer settings);
*Export…* downloads them as a JSON file and *Import…* adds the palettes of
such a file (read in the browser, nothing is uploaded; a name in use gets
"(2)"). The file format is in DATA_FORMATS.md §6 (palette files); a file
that fails any check is refused as a whole. Editing a palette that is in
use recolours the map when it is saved.

A group can share palettes: `visualisation/viewer-common/palettes.json`
(in the repository, with two palettes to start from; edit it
and commit it). The server checks it on each page load (same rules, at most
256 KiB) and offers its palettes as the read-only *Shared* group
(`/api/palettes`); a file that fails is ignored, with a warning in the
viewer's log. Without a server (a static host) the viewer reads the file
itself, with the same checks.

**Hazard variables** (since 0.8.9; runs with depth and speed). The variable
menu also offers, for each frame: *Depth × velocity* (m²/s); the Defra/EA
*Hazard rating* $`\mathrm{HR} = d\,(v + 0.5) + \mathrm{DF}`$ (FD2321, with a debris factor $`\mathrm{DF}`$ by
depth, velocity and land use); the *Hazard class (ARR H1–H6)* of the
Australian combined hazard curves; and the *Hazard degree* of Chen et al.
(2019): speed over the critical speed at which a person of a given mass and
height is toppled (0–1; 1 = swept off their feet). The viewer's server
computes them from each frame's depth and speed with the same code as
`FloodA5Analysis` (`analysis/hazard.jl`: `FA.hazard_rating`,
`FA.hazard_degree`, …). *Parameters* (in the Layers tab, kept in the
browser; only those of the layer shown and of the plot's
variable appear) set the land use for the debris factor (hazard rating) —
one for the whole run:
*any* (FD2320's precautionary 0.5 / 1, the default), *pasture/arable*,
*woodland*, *urban* (FD2321 Table 3.1) or *no debris*; a land-use map is a
later development — the person (adult 75.1 kg, 1.77 m; child 25.5 kg,
1.26 m; or your own) and the calibration of Chen et al. ($`\theta = 75^\circ`$,
$`\alpha = 3.064`$, $`\beta = 0.303`$ recommended) for the hazard degree, and the depth from
which a cell counts as flooded (default 0.1 m) for the time of first
flooding and the duration. The *About* tab gives the definitions, classes,
references and limitations (Chen et al.: toppling only).

**Classes.** Water depth, $`D \cdot V`$ and the hazard rating can be drawn in classes
(*Classes*; the hazard rating is classed by default, the ARR class always):
depth bands 0.15 / 0.3 / 0.6 / 1.2 m; $`D \cdot V`$ 0.3 / 0.6 / 1.0 / 4.0 m²/s (the
ARR curves' $`D \cdot V`$ limits); $`\mathrm{HR}`$ 0.75 / 1.25 / 2.0 (FD2320: low, danger for
some, for most, for all). The legend then lists the classes; the breaks can
be edited (*Reset* restores them) and are remembered in the browser.

**Statistics over the run.** *Maximum depth*, *maximum speed*,
the maximum of each hazard variable, the *time of maximum depth*,
the *time of first flooding* and the
*duration of flooding* (depth $`\ge`$ the flooded threshold) are maps over the
whole run: while one is shown the time slider and playback are off, and the
water is drawn at each cell's maximum depth (cells never flooded are left
out). The model gathers the main ones while it runs and writes them to the
output (`/statistics`; `--stats-interval`, `--flood-depth`): the viewers
read the maximum depth and its time, maximum speed and $`D \cdot V`$, the ARR class
and (at the file's flooded threshold) the time of first flooding and the
duration from there — at the `--stats-interval` resolution, which can be
finer than the output frames. The others (and all of them for a file
without `/statistics`, or a live run) are computed from the output frames,
so at frame resolution — peaks between frames are missed. The *Run* tab
says how they were gathered. For a file written before 0.8.13,
`FA.write_run_statistics!("run.h5")` adds them from its frames once (it
changes the file). In Julia: `FA.statistics_maps(run; params)`
(`FA.run_statistics` over arrays; `FA.StatsAccumulator` frame by frame). With SGS the depth is that of the
cell's lowest part, so depth-based hazards describe the deepest part of a
cell.

**Inputs.** The layer menu's *Inputs* group holds per-cell values the run
used that have no time: *Manning's n* (the n each cell used, from
`--friction`, the mesh's friction column or `--manning-n`; files since
0.12.0, and live runs), and the mesh's own columns written to the output
(*Manning's n from the friction raster*, land cover, …; DATA_FORMATS.md
§6). Every cell with a value is drawn just above the bed (the wet threshold
plus 5 cm), whether wet or not; the time slider and playback are off, the
plot keeps its own variable (an input has no time series) and hovering
shows the cell's value. Colours span the 2nd–98th percentiles of the
layer over all cells (a sequential palette, *viridis*; any other from the
palette menu); *Classes* groups n by typical land covers — 0.025 / 0.035 /
0.05 / 0.075 / 0.1 / 0.15 (after Chow 1959: paved, channels and short
grass, tall grass and crops, scattered brush, dense brush, woodland, dense
woodland and buildings), breaks you can edit. A layer is fetched once
(4 bytes a cell).

The *Inputs* box (Layers) shows the run's inputs as the model applied
them (`/inputs` in the output, DATA_FORMATS.md §2; `/api/inputs`):

- *Point sources*: a symbol at each point by kind — inflow ▼ (green; a
  hydrograph, a `.bci` point or edge entry), injection ■ (amber), rain
  point ● (blue) — drawn over the surfaces. Hovering one shows its label,
  kind, where it comes from (`--inflow-point`, a `.bci` entry, …), its
  cell and the discharge at the time shown; clicking it adds its q(t) to
  the plot (up to eight sources, each in its own colour).
- *Boundary sides*: the sides on the domain's outline coloured by their
  condition — open (free outflow), critical, closed — and, in the inflow's
  green, the sides a `.bci` edge inflow enters through (hover: the
  condition, the cell, the length, the inflow; click: its discharge). On by
  default up to 20 000 sides, off above that (a large mesh's outline has
  many: tick it to draw them).
- *Rainfall* plots the rain rate over the run (mm/h, the domain mean: as
  interpolated between the series' times — linear, step or constant — and
  with a `--rainfall` rate that adds to a series or grid); *Volumes*
  plots cumulative volumes in m³ on one axis — rain, sources, out through
  the boundary, the water in the domain, and *start + in − out*, which lies
  on the domain line when the books balance (a mass-balance view; files
  with `applied`, not a live run).

The plot's variable menu lists these under *Inputs (not per cell)*:
choosing a cell variable again brings the cells' lines back. The *Run*
tab sums the inputs up (sources by kind, the rain and its total, the sides
by condition). A file written before `/inputs` gives what its options
say (the points, constant rates and uniform rain; no sides or volumes),
and the box says so. Local files are read the same way in the browser.

**The panel's sections** open and close with a click on their title
(▸ closed, ▾ open), so the panel takes only the room of the ones in use.
On *Layers*, *Variable* and *Parameters* start open and the rest closed; a
closed title shows a short status where there is one (the variable, the
basemap, the date of the time shown, the buildings flooded now). For a
title with a checkbox (*Flow*, *Bed surface*, *Flooded buildings*) the
checkbox switches the feature and the title text opens or closes the
section. The *Run* and *About* tabs' sections work the same way. The
browser remembers which sections you opened or closed.

**Run and About.** The panel's *Run* tab shows what the run records: the
FloodA5 version and commit, flow model, backend, the command line (*copy*
puts it on the clipboard), the mesh, frames, input files, all options and
the end-of-run summary (a replay: from the file; a live run: the record its
output file gets). *About* describes each variable and the colour range,
vertical offset, wet threshold and depth bias. The descriptions are in
`io/variables.toml`, which the static figures' captions (§6.5) also use.

**Time series at cells.** Right-click a cell on the map (a click — dragging
with the right button still turns or zooms the view) and choose *Add cell N
to plot*. A plot opens at the bottom of the window (⇆ docks it on the
right instead); each further cell adds a line, up to eight, with a numbered
marker of the same colour on the map. The plot has its own variable (depth,
water level — drawn only where the cell is wet —, speed, wetted fraction,
or a hazard variable, with the hazard parameters; not the statistics or the inputs)
and shows the whole run, with a dashed line at the frame on the map; click
the plot to go to that time. ✕ in the legend removes a line; *CSV*
downloads the lines (time in seconds, one column per cell). In a live run
the lines grow as frames arrive (the frames the viewer keeps: thinned in
long runs). The plots use Chart.js, loaded from jsDelivr when the first
plot opens; for offline use point `FLOODA5_CHARTJS_URL` at a local copy of
`chart.umd.min.js` (from the `chart.js` package, served by any local web server).

**Files from this computer** (since 0.8.10). *Open…* (top bar) → *Choose a file…*, or a
file dropped anywhere on the page, opens a FloodA5 output file (format 2:
FloodA5 0.4 or later) from your computer in this page. The browser reads it
itself — HDF5 compiled to WebAssembly (h5wasm 0.10.3) in a background worker,
reading only the parts needed (a frame, a cell's series) — and nothing is
uploaded, so a viewer hosted elsewhere never sees the data. Everything works
as in a replay, with the same results (the server's code ported to
JavaScript; `test/test_vis_local.jl` checks them against each other): the
variables, hazard variables, statistics over the run, colour ranges, the
time-series plot and the *Run* tab. The file replaces the run in this page
only (other pages, and the server, are not affected; reload the page to go
back to the server's run). `web_replay.jl` without a file starts a server
with no run that opens with a prompt to choose a file, and the viewer pages
also work **without a server** — e.g. the `visualisation/` directory on a
static web host (the settings then come from
`viewer-common/defaults.json`, the *About* text from
`viewer-common/about.json`; there is no live view and no Cesium ion token,
so the basemaps are those of `basemaps.json` that need no key, unless the host's
`config.json` has `basemap_keys`).
Opening the 400 MB, 30 000-cell Carlisle run takes 3–8 s (h5wasm, about 4 MB, is
loaded from jsDelivr the first time; for offline use copy `hdf5_hl.js` and
`hdf5_util.js` from the h5wasm package's `dist/esm/` to
`visualisation/viewer-common/vendor/` (git-ignored) and set
`FLOODA5_H5WASM_URL=/viz/viewer-common/vendor/hdf5_hl.js`);
a statistic over its 112 frames about half a second. Format-1 files (≤ 0.3.x)
have no cell polygons: replay them with `web_replay.jl --mesh`.

**Files on the web** (since 0.8.15). *Open…* → *or from a link* (an
http(s) URL, or a path relative to the page), or a link to the page with
`?file=URL` — e.g. `…/viz/giro3d/index.html?file=https://example.org/runs/event.h5`
or, with the viewer and the outputs on one static web host,
`?file=../../data/event.h5` — opens an output file on a web server in the
same way: read in this browser, from that server. Where the server answers
HTTP range requests (most do: static hosts, object stores) only the parts
needed are fetched — the 400 MB Carlisle run opened with 17 MB, and its
maximum-depth map over all 112 frames needed 33 MB in all; a server that
does not gets the whole file downloaded first. A server on another site
must allow the page to read the file (CORS: `Access-Control-Allow-Origin`);
the file's size is read from `Content-Range` or, where the browser hides
that header from other sites, from a HEAD request. Once open, the page's
address carries `?file=…`, so it can be shared as a link to that run; a
link that fails leaves the *Open* panel up with the link to correct. The
viewer needs no server of its own for this (a static host of
`visualisation/`; above).

**Vertical offset.** Model heights are in the DEM's datum (usually mean sea
level: a geoid); Google tiles and Cesium World Terrain use heights above the
WGS84 ellipsoid. The *vertical offset* is added to every model height to
convert: there, the geoid height — between about −107 and +86 m worldwide
(look it up for your area, e.g. with PROJ and the national geoid grid).
Each basemap has its own offset, since their heights need not share a datum
(since 0.9.5 it is kept per height source: the 3D tiles, or the terrain
whatever the imagery over it):
at Carlisle the Google tiles need +52.2 m, Cesium World Terrain about
+52.9 m, Giro3D's Terrarium terrain (above mean sea level) about 0 m. The
viewer uses, in order:

1. `--offset` (replay) or `vertical_offset` in `config.json`, for a basemap
   with ellipsoidal heights (Google tiles, Cesium World Terrain);
2. the value saved in this browser for this domain and basemap (set by hand
   or estimated before);
3. on flat terrain (any imagery, or none): minus the 2nd percentile of the
   bed elevations, so the model's lowest ground sits on the map;
4. otherwise an estimate from the basemap, made when the basemap is first
   shown and then saved.

*Estimate* redoes the estimate: it compares the cell elevations with the
basemap's heights at about 300 cells (Google tiles: the 30th percentile,
since buildings and trees only raise them; terrain: the median) and reports
the spread. The panel says where the current value came from. In Giro3D the
Google tiles are read as loaded for a view of the whole domain: on a large
domain they are coarse, and coarse tiles sag below the ground. *From view*
estimates from the cells on screen and the tiles as loaded for the current
view, without moving the camera: zoom in on the area that matters first.

Each estimate writes diagnostics to the log: the spread of basemap − bed,
a plane through the ground (the 30th percentile in 4 × 4 blocks: its slope
and how much it changes across the samples, and the spread left without it),
and, in Giro3D, the samples grouped by the detail of the 3D tile they came
from (its geometric error). *Samples CSV* saves the last estimate's samples
(cell, lon, lat, bed, basemap height, difference, tile detail).

**Live frames.** A live run takes frames for the viewer only while a page is
connected (the first frame always, and one at once when a page connects or
reloads; frames from before are not made up). It takes at most one per second
of wall-clock time (`FLOODA5_VIS_INTERVAL`, seconds), and fewer when a frame
costs more: the time to copy the state (from the GPU) and send it is
measured, and frames are spaced so that the viewer takes at most 5 % of the
run's wall time (`FLOODA5_VIS_OVERHEAD`, a fraction); the log says when the
spacing grows. Frames are kept within 1 GB (`FLOODA5_VIS_BUDGET_MB`), but at
least 16 of them whatever their size (`FLOODA5_VIS_MIN_FRAMES`; a warning
when they exceed the budget): when it is reached, the frame closest in time
to its neighbours is dropped, so the whole run stays viewable at a coarser
time step. On meshes of more than a million cells live frames carry depth
and speed only (the hazard variables are derived from them; no flow
particles, no wetted fraction): `FLOODA5_VIS_VARS=all` keeps all five,
`hazard` keeps the two on any mesh. The end state is always sent. The HDF5
output keeps every output interval; replay it for the full record. A page
opened after the run ended, or reloaded, shows the complete run.
`FLOODA5_VIS_LINGER=S` stops serving S seconds after the run instead of
waiting for Ctrl-C (scripted runs).

**Controls.** Timeline slider; first / previous / play / next / last
(keys: space, ←, →); playback speed in frames per second or simulation time
per second (default 1 h/s; up to 24 h/s), including *real time (1:1)*, where
the time shown ticks like a clock; *LIVE* follows the newest frame while the run goes on. A replay,
or a run that has finished, opens at the first frame. The pointer's latitude and
longitude show at the bottom-right edge of the map, and the top bar gives the
viewer's FloodA5 version.

**Date and sun** (since 0.19.5). A run with a start time (`--start-time`,
§4.6) shows the date and time of the frame on the timeline (then `t`), the
dates of the first and last frames in the *Run* tab, and the start there. The
panel's *Date and sun* box sets or corrects the start for a run without one
(*Start, UTC*): it is kept for that file in this browser (*Reset* forgets
it), and `?start=2005-01-07T00:00Z` in the page address sets it too (UTC
unless it gives an offset). Dates are in UTC by default; *Show dates in →
local time at the run* shows them in the time zone at the domain's centre
(its IANA zone, from the free tz-lookup module loaded when first chosen,
with daylight saving; `FLOODA5_TZLOOKUP_URL` for a local copy — without it,
the offset of the longitude, 15° an hour, said in the log). *Sun*: *at the
simulation time* (the default: the sun moves as the run plays, a few
times a second at most), *at a fixed date and time* (UTC), or *default
light* (as before: CesiumJS's sun at the time the page opened, the globe
unlit; Giro3D's 45° up in the south-west). The position (NOAA's solar
calculator formulas, about 0.01°) is worked out at the domain's centre and
shown under the box. CesiumJS lights the globe, the sky and 3D tilesets by
it (night is dimmer; the Google tiles are unlit); Giro3D moves the
atmosphere's sun and the light of a local 3D tileset, and darkens the sky
through twilight. The water and bed surfaces keep their own shading (lit
from the north-west). The choices are kept in this browser.

**Boat mode** (Giro3D only, since 0.9.4; boat v2 since 0.13.2: the rescue
RIB). *Boat* (beside *Home view*; shown only by engines that offer it) puts
a 5.5 m rescue RIB on the water of the frame shown — at the wet cell with at
least 0.5 m of water nearest the centre of the view — and a camera behind
and above it at ground level:

| Key / mouse | |
|---|---|
| W, ↑ / S, ↓ | throttle ahead / astern (top speed through still water 8 m/s; the read-out shows *ahead* / *astern*) |
| A, ← / D, → | steer to port / starboard |
| M (or *engine sound* in the read-out) | engine sound on / off (off at the start) |
| drag | look around the boat (double-click: behind it again) |
| wheel | camera distance (4–400 m) |
| Esc (or *Boat* again) | leave: the camera and the globe controls as they were |
| space | play / pause, as always (the arrows steer while the boat is out) |

The boat floats at the height the water surface is drawn (the water level,
or with *depth × exaggeration* the exaggerated surface; with *Smooth
surface* the smooth one; while playing smoothly, the blend of two frames), pitched and rolled with the plane through the
water under its bow, stern and sides, and drifts with the cell's velocity
(`vel_u`, `vel_v`: the run must have them; blended like the depths) plus its own thrust — over two
seconds it takes up the current's speed. It stays on cells that are wet
(depth $`\ge`$ *Wet if depth ≥*); on a sub-grid (SGS) cell whose water
level is below the cell's mean bed (a channel narrower than the cell) it
floats at that level, under the bed surface where that is shown. At the
edge of the water it stops, or slides along the bank, and the read-out says
*aground*. Left dry by falling water it waits for the water, or can be
poled into a wet neighbour. It works while the run plays (the flow changes
with the frames) and when paused. The boat only reads the flow: nothing it
does changes the run.

The RIB is built in code (no model files): a deep-V hull, the orange
inflatable collar, a centre console with windscreen and wheel, a seat, an
A-frame with a blue light and an outboard engine. The water is kept out of
the hull up to the collar's top (on a coarse, stepped water surface a
higher neighbouring cell can still show over the deck). The outboard turns
with the helm (up to 30°), trims out at speed and tilts up in water under
0.6 m or aground; the propeller turns with the throttle; the hull rises bow
up as it speeds up (most at about 3.5 m/s through the water, less once
planing) and heels into turns. Behind it a wake lies on the drawn water: a
band of foam from the stern that widens and fades over 20 s, and at speed
(from 2.5 m/s through the water) the two arms of a Kelvin wake, 19.5° to
either side; the wake drifts with the current and follows the water level
as the frames change. The engine sound is synthesised in the browser (Web
Audio), higher and louder with the throttle; it starts only when switched
on. Not yet: the camera can end up behind trees and
buildings of the 3D tiles.

**Basemaps and terrain** (since 0.9.5). The *Basemap* menu chooses the
imagery and *Terrain* the ground under it (3D tiles bring their own, so
*Terrain* is off with them). Built in: *Google Photorealistic 3D*, *None*,
flat terrain and, on CesiumJS, *Cesium World Terrain*. The others come from
`visualisation/viewer-common/basemaps.json`; ready-made there are only
worldwide sources that need no key and whose terms allow it:

| Basemap | Kind | Source and terms |
|---|---|---|
| OpenStreetMap | imagery (xyz) | OSMF tile usage policy (operations.osmfoundation.org/policies/tiles); light use, attribution "© OpenStreetMap contributors" |
| OpenTopoMap | imagery (xyz, to zoom 17) | opentopomap.org/about; CC-BY-SA, no mass downloads |
| Sentinel-2 cloudless 2016 (EOX) | imagery (WMTS) | cloudless.eox.at: the 2016 mosaic is CC BY 4.0 (2018 onwards: non-commercial only, not included) |
| Blue Marble relief (NASA GIBS) | imagery (WMS, to zoom 8) | NASA GIBS, no fees or constraints; acknowledgement requested |
| Terrarium (AWS Open Data) | terrain | Mapzen/Tilezen terrain tiles (registry.opendata.aws/terrain-tiles), to zoom 15; attribution per source (tilezen/joerd attribution.md) |
| Mapterhorn | terrain | mapterhorn.com: open Terrarium-encoded tiles (WebP, 512 px), commercial use allowed; to zoom 12 worldwide (finer regionally: raise `maxZoom` in your own entry) |

Each viewer shows the attribution of what is on screen (CesiumJS in its
credits, Giro3D in the credit line). Not ready-made, because they need an
account or a key: Esri World Imagery (its terms assume an ArcGIS account;
"Powered by Esri"), CARTO (a key since 2026), Stadia/Stamen (keyless only on
localhost), MapTiler, Thunderforest, Mapbox, LINZ —
`viewer-common/basemaps.example.json` has entries for them. The list of
GeoLibre (github.com/opengeos/geolibre, MIT) was a starting point; the terms
were checked at each provider (2026-11-27).

*Adding a basemap.* Put your own entries in
`visualisation/viewer-common/basemaps.local.json` (git-ignored; the same
format, listed under *Your basemaps*), or edit `basemaps.json` to share them
with the repository. The format and its checks are in DATA_FORMATS.md §6
(basemap files): `kind` `xyz`, `wmts` or `wms` for imagery, `terrarium`,
`terrain-rgb` or `quantized-mesh` for terrain (Giro3D has no
quantized-mesh: there it is listed as unavailable), a `url` template, an
`attribution` (required), and for a provider that needs a key the key's
**name** — never its value:

```json
{ "flooda5_basemaps": 1,
  "basemaps": [
    { "id": "maptiler-satellite", "label": "MapTiler Satellite", "kind": "xyz",
      "url": "https://api.maptiler.com/maps/satellite-v4/{z}/{x}/{y}.jpg", "tileSize": 512,
      "key": "FLOODA5_MAPTILER_KEY", "keyPlacement": "query:key",
      "attribution": "© MapTiler © OpenStreetMap contributors" } ] }
```

*A local 3D tileset* (a folder with `tileset.json`, e.g. from a LiDAR and
buildings pipeline): give it to the replay server with `--tiles NAME=FOLDER`
(or `FLOODA5_VIS_TILES="NAME=FOLDER;…"`, also for live runs). It is served
at `/tiles/NAME/` and listed under *Local 3D tiles*; the globe stays around
it, on the terrain you choose. Its heights are taken as ellipsoidal, as 3D
Tiles are placed on the globe; a tileset built from the same LiDAR as the
DEM then needs an offset equal to the geoid height there, the same across
the tileset (*From view* over it checks this: a spread of several metres
or a trend points to a datum problem). For another label, its attribution
or imagery around it (`base`), add a `3dtiles` entry with
`"url": "/tiles/NAME/tileset.json"` to `basemaps.local.json`. A textured
city tileset needs memory: the page keeps up to 2 GB of its tiles
(`?tilesmb=N`); with less, the finest levels (textured walls and roofs)
stop loading once it is full and the coarse ones stay.

*Cells without a bed elevation* (a raster's nodata kept as cells, or cells
outside the DEM) are outside the domain: a replay shows them dry (depth and
velocity 0, no statistics) and says how many there are in the log. Runs
before 0.20.0 rained on them, and the rain stayed (a depth rising steadily
outside the catchment); the files are unchanged, only their display. A tileset made of
layers (its root's children each a tileset of one kind, as 3DGeo-Tiles
writes them: barriers, buildings, terrain, transport, vegetation, water)
gets a *Layers* row in the Basemap box: untick one to hide it, for example
the trees over a flooded street (kept in this browser, per basemap).

**Flooded buildings.** A local 3D tileset whose folder has a buildings
table, `metadata/features.parquet` (GeoParquet with `feature_id`,
`feature_type` and footprints, as 3DGeo-Tiles writes it; the ids are those
of the tiles' `feature_id` property), adds a *Flooded buildings* box when
it is the basemap (both engines). The server matches each building to the
cells under it once per run and tileset (Alzette, 10.6M cells, 97 frames,
2982 buildings: 23 s): the cells whose centre is inside the footprint or
within half a cell spacing of its outline (the median distance between
neighbouring centres), or for a building smaller than that the cell
nearest it. A building's depth in a frame is the deepest of those cells, so
water in a street beside it counts. Ticked, buildings at or above *Flooded
if ≥* (default 0.1 m) take the colour of their depth class — 0.3 / 0.6 / 1
/ 2 m, pink to purple — over their own, at the time shown; *Lighten dry
ones* draws the others on the mesh light grey (buildings off the mesh keep
their own colours). The status line counts the buildings flooded now and
at any time. *Plots* opens the number flooded over the run (click it to go
to that time) and the buildings by depth class at the time shown; *CSV*
saves one row per building (id, name, class, height, ground level, cells,
depth now, maximum depth). Reading the table needs Python with pyarrow,
shapely and pyproj (the model's own; `FLOODA5_PYTHON` for another); the
result is kept beside it as `metadata/.flooda5-buildings.json`.
*Limitation:* the model has no urban drainage (sewers, gullies) and no
infiltration yet, so in a run driven by heavy rain every drop stays on the
surface: water ponds in streets and yards where drains would take much of
it, and that ponding counts at the buildings beside it. Such a run's count of
flooded buildings is an upper bound; a higher *Flooded if ≥* looks past
shallow ponding. The box says so under its count.

**Feature properties.** A left click (not a drag, which moves the view) on
a feature of a local 3D tileset that carries metadata — a building, a tree,
a road of a 3DGeo-Tiles tileset (EXT_structural_metadata, or a batch table
in CesiumJS) — opens a small popup beside the pointer with its properties
(both engines): the layer it belongs to, then each property that has a
value, with a readable label (`height_m` → *Height (m)*; hover over a row
for the raw key and the schema's description) and numbers rounded for
reading. For a building of the *Flooded buildings* box it adds the depth
at the time shown (following the time slider) and the maximum over the run
with its time, in the box's pink where at or above its *Flooded if ≥*.
*Copy* puts the properties on the clipboard as JSON (all of them, as the
tiles hold them). ✕, Esc or a click elsewhere closes it. A click where
there is no feature with metadata does nothing, and Google's
photorealistic tiles have none to show. Hidden layers are not picked.

**OpenStreetMap buildings** (experimental). Over a basemap without buildings
of its own — the Google 3D tiles (whose buildings cannot be coloured one by
one), imagery on terrain, the flat maps — the *Flooded buildings* box offers
*OpenStreetMap buildings* instead. Nothing is downloaded until you press it:
the server then asks the Overpass API (`overpass-api.de` by default;
`FLOODA5_OVERPASS_URL` for another instance) for the building outlines
around the cells that were ever at least 5 cm deep — or *Flooded if ≥*
when that is lower, but at least 1 mm (tiles of 0.01°, about 1 × 0.6 km,
within 100 m of such a cell; it sends those boxes, nothing else). If you
later set *Flooded if ≥* below the depth they were fetched for, the box says
that buildings by shallower water are not included; press the button again
to fetch them. The public server takes about a minute a request (Carlisle,
24 km²: one request, 9387 buildings, 5.5 MB); the box shows the progress,
and a busy server is asked again after a pause — at most 40 requests and
30 minutes a download, after which it stops with a message (what was
downloaded is kept: asking again later continues). The answer is kept in
`~/.flooda5/cache/osm/` (`FLOODA5_OSM_CACHE`) for 30 days, so opening the run
again, or another run over the same tiles, downloads nothing (*Download
again* ignores that copy). The buildings are matched to the cells as a
tileset's and drawn extruded from the ground — the lowest bed of their cells
plus the vertical offset, as the water — to their height: the `height` tag,
else `building:levels` × 3 m, else 7 m (the CSV's `height_source` says
which; most buildings in OpenStreetMap have neither tag, so most are 7 m;
a height over 1000 m or more than 200 storeys is taken as a mistake and
ignored). Only the viewer's own button starts a download (a link on another
web site cannot), one at a time. In a live run the depths at the buildings
(OpenStreetMap or a tileset's) are read again as frames arrive — at most
every 15 s, and once more when the run completes — OpenStreetMap ones from
the server's copy only: if the flooded area grows beyond the buildings
downloaded, the box says so and the button fetches the rest.
They take the depth classes' colours, semi-transparent (*Opacity*) so that
the Google buildings and the water show through; *Show dry ones* draws the
others light grey (off: only the flooded ones). Counts, *Plots* and *CSV*
work as above. "© OpenStreetMap contributors" (ODbL) is shown while they are
drawn. A flooded area over 800 tiles (~550 km² at 55° N) is refused; a file
opened in the browser (no server) cannot fetch them.

and the value in your key file (`"FLOODA5_MAPTILER_KEY": "…"` in
`~/.flooda5/keys.json`, below) or the environment. The server reads both
files on each page load, puts the key in the url it gives the viewer, and
lists an entry whose key is not set as unavailable (hover over it for the
key it needs). A file that fails a check is ignored, with the reason in the
viewer's log. Like the ion token, a basemap key reaches the browser:
restrict it to `http://localhost:*` (and your site) where the provider
allows it. On a static host (no server) the viewer reads the two files
itself and takes keys only from the host's own `viewer-common/config.json`
(`"basemap_keys": {"FLOODA5_MAPTILER_KEY": "…"}`); every visitor gets those
keys, so use keys restricted to that site. `?basemap=osm&terrain=mapterhorn`
(or `?basemap=osm+mapterhorn`) opens a page with a basemap; the old names
`osm`, `none`, `google3d` and `terrain` (terrain + OpenStreetMap) still work.

**The Cesium ion token.** *Google Photorealistic 3D* and
*Cesium World Terrain* need a (free) Cesium ion access token
(ion.cesium.com → Access Tokens). Put it in a **keys file** (since 0.8.5):
the same on every OS, read by every new run, never committed:

```bash
# per user, shared by every clone and worktree (recommended)
mkdir ~/.flooda5            # PowerShell: mkdir $HOME\.flooda5
cp keys.example.json ~/.flooda5/keys.json
# …or in the repository root:  cp keys.example.json keys.json   (git-ignored)
# then edit the file: "FLOODA5_CESIUM_ION_TOKEN": "eyJ…"
```

Keys are looked up in this order (`io/FloodA5Keys.jl`): the environment
variable of the same name (for CI and servers), the file named by
`FLOODA5_KEYS`, `keys.json` in the repository root, `~/.flooda5/keys.json`.
The viewer's server logs where its token came from (never the value), or
that there is none. Environment variables work too, but on Windows a value
set with `setx` reaches only processes started afterwards from Explorer — a
VS Code that was already running (even after closing its windows, if a
`Code.exe` stayed alive) keeps the old environment. The token is passed to
the browser, so keep it scoped (below).

Scope the token to `assets:read` and restrict its allowed URLs to
`http://localhost:*` in the ion dashboard. A Google Map Tiles API key
(`FLOODA5_GOOGLE_TILES_KEY`) is the other route to the Google tiles.
Without either, the viewer uses OpenStreetMap on a flat globe. Google's
terms: the Google Maps logo (both viewers; the official
outlined logo from Google's attribution assets, `viewer-common/img/`) and the
data attributions are shown; Google tiles must not be combined with
Bing imagery (the viewers use none).
Optional settings go in `visualisation/viewer-common/config.json`
(git-ignored; see `config.example.json` and docs/DATA_FORMATS.md §7). Both
viewers load their engine from a CDN (CesiumJS from cesium.com; Giro3D,
three.js and OpenLayers as ES modules from esm.sh, pinned in
`visualisation/giro3d/index.html`). For offline use of the CesiumJS viewer,
point `FLOODA5_CESIUM_URL` at a local CesiumJS build (`…/Build/Cesium/`).

The server listens on 127.0.0.1 only and answers only requests addressed to
localhost.

### 6.3 Post-processing viewer

After a simulation, view stored output interactively (for the full viewer,
replay the run: §6.1). Format-2 files (0.4.0+) carry the mesh, so
`--animate` and `visualisation/FloodViewer.jl sim.h5` need no mesh file;
format-1 files need it (`--animate --mesh mesh.parquet`,
`FloodViewer.jl mesh.parquet sim.h5`).

```bash
# Map at final frame, time series for a specific cell (its cell_id)
julia --project=. visualisation/view_h5_output.jl sim.h5 \
    --cell 6345ddac19800000

# Map snapshot at t=7200s, volume variable
julia --project=. visualisation/view_h5_output.jl sim.h5 \
    --time 7200 --var volume
```

To find the cell at a point (any mesh family; the cell where a point source
at that location goes):

```julia
include("analysis/FloodA5Analysis.jl"); const FA = FloodA5Analysis
run = FA.load_run("sim.h5")
i = FA.source_cell(run.mesh, -2.895, 54.909)      # index, in the file's cell order
run.mesh.ids[i]                                    # its cell_id
```

### 6.4 Publication figures

```bash
# Wire-frame mesh, SGS cross-section, hypsometric curve for a cell
julia --project=. visualisation/visualise_mesh.jl \
    --mesh my_mesh_sgs.parquet 6345f2518e800000

# Save SVG + PNG to a directory without opening windows
julia --project=. visualisation/visualise_mesh.jl \
    --mesh my_mesh_sgs.parquet 6345f2518e800000 \
    --outdir figures/ --headless
```

### 6.5 Static figures from output files (CairoMakie)

`visualisation/FloodA5Plots.jl` (`FP`) draws maps, comparisons and time
series of finished runs for notebooks and papers. It needs only the output
files (format 2 carries the mesh; for ≤ 0.3.x files load runs with
`parquet = …`) and the analysis module — not `FloodModel.jl` or Python.

```julia
include("visualisation/FloodA5Plots.jl"); const FP = FloodA5Plots; const FA = FP.FA
using CairoMakie
li  = FA.load_run("test/case_runs/carlisle/runs/a5_li.h5")
swe = FA.load_run("test/case_runs/carlisle/runs/a5_swe.h5")

FP.fieldmap(li; t = 4 * 3600)                    # depth map at 4 h (also var = :speed, :wse, …)
FP.fieldmaps([li, swe], [2, 4, 6] .* 3600)       # runs × times, one colour range
FP.difference_map(swe, li; t = 6 * 3600)         # Δh = li − swe on cells wet in either
FP.extent_map(swe, li; t = 6 * 3600)             # hits / misses / false alarms, CSI
FP.storage_plot([li, swe])                       # storage against time
FP.mass_balance_plot(li)                         # Σ volume, dS/dt, summary check
FP.timeseries([li, swe], [(lon = -2.925, lat = 54.897, label = "floodplain")])
save("maps.png", FP.fieldmaps([li, swe], [7200.0]); px_per_unit = 2)

# any per-cell values, on a window of cells; or a mesh drawn by its outlines
res = FA.wse_residual(li, FA.nframes(li))       # η − mean of neighbours (a checkerboard measure)
FP.cellmap(li, res.r; cells = FP.cells_within(li, -2.912, 54.898, 500), origin = (-2.912, 54.898))
FP.cellmap(li.mesh; outline = true, cells = FP.cells_within(li, -2.912, 54.898, 150))
```

- Each function returning a `Figure` has a `…!(fig[i, j], …)` form for
  composing panels; map panels return a `MapPanel` whose `coords` and
  `range` can be passed to the next panel, and `FP.mark_points!(panel,
  points; labels)` adds gauges or labels. `FP.activate!()` applies the house
  style to figures you lay out yourself.
- Maps draw the mesh polygons: `coords = :lonlat` (degrees, drawn to scale)
  or `:local` (metres about `origin = :centre`, `:source` or `(lon, lat)`).
  `fieldmap` takes a vector of per-cell values as `var`; `cellmap` draws any
  values (diverging colours by default) on a subset of cells
  (`FP.cells_within(run, lon, lat, halfwidth_m)`), or the cells alone.
  Cells with depth $`\le`$ `dry_threshold` (0.01 m) show the `basemap`
  (`:elevation` greys, `:grey`, `:none`). Colour ranges default to the
  rounded 98th percentile of the wet values (symmetric for differences).
- Times are matched to each run's nearest frame (within 60 % of the frame
  interval); titles give the time as hh:mm.
- Line plots style runs by mesh and solver when that identifies them (A5
  blue, Cartesian orange; local-inertial solid, SWE dashed, SGS dotted),
  otherwise by series colour (`style = :series`).
- Captions: under each figure, one line per run (label, flow
  model, mesh, FloodA5 version and commit, from the file's run record) and
  the variable's definition (`io/variables.toml`, as the globe viewers'
  *About* tab). `caption = false` leaves them out of one figure (for
  export or publication); `FP.CAPTIONS[] = false` everywhere.
  `FP.figure_caption(runs, var)` gives the text alone.
- Speed: ~1 s per Carlisle-size map (30k cells) after the first call
  (~20 s of compilation); ~6 s for $`5 \times 10^{5}`$ cells.

---

## 7. Reading Output

In Julia, read output through `io/FloodA5Output.jl` (it reads both the
current format and files from FloodA5 ≤ 0.3.x):

```julia
include("io/FloodA5Output.jl"); const FO = FloodA5Output
t     = FO.frame_times("sim.h5")
h     = FO.read_var("sim.h5", "water_depth")      # n_cells × n_frames
h_end = FO.read_frame("sim.h5", "water_depth")    # last frame
FO.run_info("sim.h5")["argv"]                     # the command that produced it
inp   = FO.read_inputs("sim.h5")                  # the inputs as applied: sources, rainfall, boundaries
inp["applied"]["rain_m3"]                         # rain added between frames (m³), one value per frame
```

The inputs (`/inputs`, DATA_FORMATS.md §2) are those the model applied,
after units, interpolation and nearest cells are resolved: each point
source with its cell and series (m³/s), the rain (m/s and m³/s over the
domain), each boundary side with its condition, and per frame the volume
each input added, what left through the boundaries and the water in the
domain. For files written before them, `FO.read_inputs` gives what the
run's options say (the points, constant rates and uniform rain; `derived`).

For analysis, use `analysis/FloodA5Analysis.jl`. It loads a run together with
its mesh geometry and computes the project's metrics, in pure Julia (no model,
no Python):

```julia
include("analysis/FloodA5Analysis.jl"); const FA = FloodA5Analysis
ref = FA.load_run("swe.h5"); run = FA.load_run("li.h5")
FA.compare(ref, run)                      # storage ratio, rms Δh, CSI, bias at the last common time
k = FA.frame_at(run, 3600.0)              # frame nearest t = 1 h
FA.wse(run, k)                            # water surface (SGS-aware)
FA.statistics_maps(run)                   # maxima, time of first flooding, duration, hazard maxima
# files from FloodA5 ≤ 0.3.x: pass the mesh for areas, polygons and neighbours
old = FA.load_run("old.h5"; parquet = "mesh.parquet")
```

In Python:

```python
import h5py
import numpy as np
import xarray as xr

with h5py.File("sim.h5") as f:
    cell_ids = f["mesh/cell_ids"][:].astype(str)
    lons     = f["mesh/center_lons"][:]
    lats     = f["mesh/center_lats"][:]
    times    = f["results/t"][:]
    depths   = f["results/water_depth"][:]        # (n_frames, n_cells)

ds = xr.Dataset(
    {"water_depth": (["time", "cell"], depths)},
    coords={"time": times, "lon": ("cell", lons), "lat": ("cell", lats)}
)
print(depths[-1].max())   # maximum depth in the final frame
```

See [DATA_FORMATS.md](DATA_FORMATS.md) §2 for the complete HDF5 schema (run
record, cell polygons, embedded mesh, statistics, format 1) and §1 for the
GeoParquet columns.

---

## 8. Performance Notes

**Mesh generation** is the slowest stage and only needs to be run once per
domain/resolution/DEM combination. Always save the mesh with `--meshout` and
use `--meshload` for subsequent runs. Building SGS tables adds to it (a
working grid of `--sgs-samples` points per cell, and a table per face).

**Time step.** The adaptive step follows the local CFL rule (Courant 0.7,
SGS 0.5) over the wet cells, so it shrinks with cell size and depth;
`--dt-max` only caps it. Full SWE takes typically 5–$`10\times`$ as many steps as
standard flow.

**Threads.** `julia --threads auto` for simulations: each time step is
multi-threaded, cells are kept in spatial (Morton) order (`--cell-order
spatial`, the default), and dry areas cost little on the CPU. Results are
independent of the thread count. For mesh generation use `--threads 1`
(§2).

**GPU.** `--backend gpu` from about $`10^{5}`$ cells; `--precision float32` doubles
the GPU rate from about $`10^{6}`$ cells (standard) and $`2.5 \cdot 10^{5}`$ (SWE)
(`ARCHITECTURE.md` §6a). On the GPU dry cells are still visited, so a mostly
dry domain moves the crossover upward. Measure your own machine with
`benchmarks/run.jl` (§5.5).

Notes written for earlier versions (SGS table timings before 0.7.0, a
`--dt-max` table by A5 level): `LEGACY.md §U8`.

---

## 9. Troubleshooting

**`pya5` not found after setup.** Check that `setup.jl` completed the Python
package installation step without errors. Manually verify:

```bash
julia --project=. -e "using PyCall; pyimport(\"a5\")"
```

If this fails, try installing pya5 manually into PyCall's Python:

```julia
using PyCall
run(`$(PyCall.python) -m pip install pya5`)
```

**An A5 mesh is refused (`a5-v0` ID scheme).** It was written with pya5
0.x and you have 1.x: migrate it (§1.1, `julia setup.jl --migrate-meshes`).

**Zero edges in an A5 mesh.** The mesh was likely generated with a single A5
sublattice (a known issue with older `pya5` versions; `A5_QUIRKS.md` §1).
Regenerate the mesh with the current `a5_bridge.py`. Check
`mesh_summary(mesh)` — a well-formed A5 mesh has approximately
$`2.5 \times`$ `n_cells` edges.

**"Mesh … has no SGS hypsometric tables, but --flow-model sgs was
requested."** The mesh was built without `--flow-model sgs`. Rebuild it with
`--flow-model sgs --mesh-only` (§5.3). (`--meshload … --dem dem.tif
--flow-model sgs` adds tables only to a mesh without elevations, such as a
raw `mesh_families.py` mesh: `--dem` does not overwrite elevations.) An SGS
mesh from before 0.8.0 (table layout < 4) is refused: rebuild it.

**"The loaded mesh already contains elevation data."** `--dem` on
`--meshload` does not overwrite elevations; generate the mesh again with
the new DEM.

**The run simulates an empty domain.** With open boundaries (the default)
a run without any water source still runs to `--sim-duration`. Add
`--rainfall`, `--rainpoint`, `--injection-point`, `--inflow-point` or
`--inflow-bci`, or use `--mesh-only` when you only want the mesh. (With
`--closed-boundaries` and no source the run stops after loading the mesh;
the entry this replaces: `LEGACY.md §U9`.)

**`--backend gpu needs CUDA.jl`.** Use the full environment
(`--project=.`), and check `julia setup.jl`'s GPU step (or `nvidia-smi`).
`--precision float32` needs a device backend; standard flow on a GPU needs `--momentum-model edge` and `--cfl-mode
local` (the defaults).

**`DomainError` or NaN in output.** Usually caused by very large initial fluxes
on a steep DEM. Reduce `--dt-max` (try `--dt-max 5`) and check that the DEM
covers the full AOI extent (`--dem-strict` will report cells outside the DEM).

**Mesh generation crashes with a low-level fault (e.g.
`EXCEPTION_ACCESS_VIOLATION`), rather than a normal Julia error.** Retry
with `--threads 1` (§2; background `LEGACY.md §U2`).

---

## 10. History of the defaults

What changed for users, by version (details: `CHANGELOG.md`).

| Version | Change | Where |
|---|---|---|
| 0.3.0 | `--scheme recommended` becomes the default: the $`\Delta t`$-consistent local-inertial scheme (positivity limiter, no Q-centring, $`\eta`$ filter 0.05), open boundaries at normal depth. `--scheme v0.2` keeps the 0.2.x default. | §4.3a; `LEGACY.md §U4.3a` |
| 0.4.0 | Output format 2: self-describing HDF5 with the run record; `--rerun`. | §4.6 |
| 0.5.0 | Default flow model `standard` (was `sgs`): examples written before then build and run SGS without saying so. | §2.2; `LEGACY.md §U5` |
| 0.6.0 | `--precision float32` on the GPU (standard, SWE). | §2.3 |
| 0.7.0 | SGS reworked (one conveyance table per face, 2-D conveyance, positivity limiting, Courant 0.5, `--sgs-samples` 1600 working-grid points instead of 512 Halton points); older SGS meshes refused. | §4.3; `LEGACY.md §U8` |
| 0.8.0 | DEM sampled at pixel centres (was half a pixel off); SGS critical-flow limit (`--sgs-critical`); SGS table layout 4. | §3.2, §4.3 |
| 0.8.1 | Discrete global grid meshes (`--meshgen-dggs`); SGS tables for loaded meshes from `--dem`. | §2.1, §4.1 |
| 0.8.3 | A bare `--vis` opens GLMakie (was the CesiumJS viewer); globe viewers rebuilt (CesiumJS, then Giro3D in 0.8.4). | §6 |
| 0.8.13 | Statistics over the run in the output (`--stats-interval`, `--flood-depth`). | §4.6 |
| 0.9.0 | SGS adds sources after the flux update (`--source-order post`). | §4.3 |
| 0.9.2 | Exact SGS tables from the pixels (`--sgs-sampling pixels`). | §4.3, §5.3 |
| 0.9.3 | Globe viewers: smooth playback, shading without facets. | §6.2 |
| 0.9.4 | Globe viewer (Giro3D): boat mode. | §6.2 |
| 0.9.5 | Globe viewers: basemaps and terrain from `basemaps.json` and your own `basemaps.local.json`; keys by name. | §6.2 |
| 0.11.0 | `--meshgen-cartesian raster.tif` leaves out the raster's nodata pixels and closes the sides that faced them (`--keep-nodata`: the former mesh). | §2.1, §3.5, §4.1; `LEGACY.md §G2` |
| 0.12.0 | A friction raster gives each cell the area-weighted harmonic mean of its pixels (was: the value at the cell centre; `--friction-sampling centroid`), each face the harmonic mean of its two cells (was: per model; `--friction-face legacy`); saved in a generated mesh; the n used in the output (`/mesh/manning_n`). | §3.3, §4.3; `LEGACY.md §U3.3` |
| 0.13.0 | One coordinate operation per CRS ↔ WGS 84 (`--crs-op pinned`; was per point: meshes of rasters whose CRS's datum shifts cover only part of them had a seam and a ~150 m shift — rebuild them). | §4.1; `LEGACY.md §G3` |
| 0.17.0 | The pinned operations are evaluated in Julia (`--crs-eval julia`; was PROJ: meshes moved by round-off between machines); SGS flow paths at the face's flow level (`--sgs-path face`; was each cell's level, `cell`); `--dem-perturb`. | §4.1, §4.2, §4.3; `LEGACY.md §G4`, `§H15.17` |
| 0.21.0 | `--precision float32` for `sgs` too. | §2.3 |
| 0.29.0 | Sources enter after the face fluxes and before the positivity limit in every flow model (`--source-order mid`; was `pre`, SGS `post`). A strong point source's cell holds water instead of emptying every step. | §4.3; `HYDRAULICS.md` §11.3, `LEGACY.md §H11.3` |
