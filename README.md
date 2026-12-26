![Status: In Development](https://img.shields.io/badge/Status-In_Development-green)
![Version 0.29.0](https://img.shields.io/badge/Version-0.29.0-lightgrey)
![Julia 1.12+](https://img.shields.io/badge/Julia-1.12%2B-blue)
![License: Apache 2.0](https://img.shields.io/badge/License-Apache_2.0-blue)

# FloodA5

A two-dimensional flood inundation model, written in Julia, that runs on
**unstructured polygon meshes of any family**: discrete global grids — A5
pentagons, H3, IGEO7, ISEA3H, HEALPix and rHEALPix — and planar meshes —
Cartesian grids (including grids aligned cell-for-cell with a DEM),
hexagons and Voronoi tessellations. The same solvers run on all of them.
FloodA5 began on the [A5 pentagonal discrete global grid](https://a5geo.org),
hence the name; A5 is now one mesh family among several.

> **Status:** FloodA5 is research software under active development. It is not
> yet intended for operational use.

What it offers:

- **Three hydraulic engines on the same meshes, beds, sources and boundaries.**
  - `standard` (the default): the local-inertial equations (Bates et al. 2010),
    with corrections that make them work on non-orthogonal polygon meshes.
  - `swe`: the full shallow-water equations, used as the reference.
  - `sgs`: a sub-grid model whose cells and faces carry tables built from a
    fine DEM, so channels, walls and notches narrower than a cell are
    represented.
- **Any mesh family** through one mesh contract (GeoParquet cells with
  neighbour lists). Meshes can be generated from an area of interest or a
  raster, or imported.
- **CPU threads or an NVIDIA GPU** for every engine, in Float64 or Float32.
  Results are deterministic across thread counts.
- **Reproducible output.** Each HDF5 file records the version, commit, command
  line, resolved options, inputs and the mesh, and `--rerun` reproduces the run
  bit for bit. Statistics over the run (maximum depth, hazard classes, first
  flooding, duration) are recorded too.
- **Visualisation**, live during a run or replayed from a file: a GLMakie
  desktop window and a web globe viewer (CesiumJS or Giro3D) that draws the
  water at its height over photorealistic 3D tiles.
- **A registry of named test cases** with physical checks and recorded results
  (`cases/run.jl`), an analysis module and Jupyter notebooks.
- **LISFLOOD-FP-compatible inputs**: `.bci`/`.bdy` boundary and hydrograph files.

---

## Choosing a mesh

| Family | Generate with | Notes |
|---|---|---|
| A5 (pentagons) | `--meshgen AOI --meshres N` | Equal-area global grid; five neighbours per interior cell |
| H3, IGEO7, ISEA3H, HEALPix, rHEALPix | `--meshgen-dggs AOI --dggs FAMILY (--meshres N \| --dx M)` | Other discrete global grids (h3, DGGAL) |
| Cartesian | `--meshgen-cartesian AOI --dx M` | Squares in metres about a reference latitude |
| Cartesian, raster-aligned | `--meshgen-cartesian dem.tif` | One cell per pixel, in the raster's own CRS; for comparisons with raster models |
| Hexagons, Voronoi, jittered Voronoi, rotated Cartesian, imported polygons | `python mesh/mesh_families.py …`, then `--meshload … --dem` | Planar families |

Meshes are saved as GeoParquet (`--meshout mesh.parquet`) and reloaded with
`--meshload`, from which point every family is handled alike. How the families
differ in geometry, which levels give which cell sizes, and the mesh contract
are in [docs/MESHES.md](docs/MESHES.md).

## Choosing a hydraulic engine

| `--flow-model` | Equations and bed | Use it for | Status |
|---|---|---|---|
| `standard` (default) | Local-inertial on cell-mean elevations, `--scheme recommended` | General flood inundation: fast, robust, close to the full equations on most floodplains | Mature: the default since 0.5.0, its numerical scheme since 0.3.0 |
| `swe` | Full shallow-water equations (HLLC fluxes, hydrostatic reconstruction, second order in space and time) on cell-mean elevations | Flows where inertia and advection matter — dam breaks, rapidly varying or supercritical flow, flow through constrictions and around obstacles — and as a reference | Mature; typically 5–10× the time steps of `standard` |
| `sgs` | Local-inertial on sub-grid tables: each cell's stored volume and wetted area against level, each face's flow area and conveyance, from the DEM | Coarse cells over fine terrain: sub-cell channels, embankments and walls | Opt-in. Its geometry is exact, and it matches fine-grid local-inertial runs closely. Without momentum (the default) it loses none of the head that constrictions cost the full equations; `--sgs-momentum advection` (opt-in, every backend) adds convective momentum on its faces and recovers that loss (HYDRAULICS §9.8) |

The numerical options of each engine default from `--scheme recommended` and
are set individually only for research. The full description of each engine,
its options and the evidence behind its defaults is in
[docs/HYDRAULICS.md](docs/HYDRAULICS.md).

---

## Quick start

### 1. Prerequisites

- **Julia 1.12 or later** ([julialang.org](https://julialang.org/downloads/)).
- **Python 3.10 or later** with `pya5` and supporting packages, installed into
  PyCall's own Python by the setup script. Both pya5 0.7.x and 1.x are
  supported. pya5 1.0 changed the A5 cell IDs, so meshes record their ID
  scheme; migrate old A5 meshes with `julia setup.jl --migrate-meshes`
  ([docs/A5_QUIRKS.md §11](docs/A5_QUIRKS.md)).
- Optional: an NVIDIA GPU with CUDA for `--backend gpu`.

### 2. Install

```bash
git clone https://github.com/MatthewDWilson/FloodA5.git
cd FloodA5
julia setup.jl
```

`setup.jl` instantiates the Julia environment, installs the Python packages,
tests the Python bridge and reports whether a GPU is available.
Platform notes are in [docs/USER_GUIDE.md §1](docs/USER_GUIDE.md).

### 3. Run

```bash
# A mesh over the area of interest, with elevations from a DEM (generated once, reused)
julia --project=. --threads 1 FloodModel.jl \
    --meshgen-cartesian examples/example_aoi.geojson --dx 20 \
    --dem your_dem.tif --meshout mesh.parquet --mesh-only

# One hour of 30 mm/h rainfall with the default engine, written to HDF5 and shown live
julia --project=. --threads auto FloodModel.jl \
    --meshload mesh.parquet --rainfall 30 --sim-duration 3600 \
    --output sim.h5 --vis

# The same mesh family with sub-grid tables (needs a mesh built for SGS)
julia --project=. --threads 1 FloodModel.jl \
    --meshgen-cartesian examples/example_aoi.geojson --dx 20 \
    --dem your_dem.tif --flow-model sgs --meshout mesh_sgs.parquet --mesh-only
julia --project=. --threads auto FloodModel.jl \
    --meshload mesh_sgs.parquet --flow-model sgs --rainfall 30 --output sim_sgs.h5
```

Replace `--meshgen-cartesian … --dx 20` with `--meshgen AOI --meshres 18`
(A5) or `--meshgen-dggs AOI --dggs h3 --dx 20` for another family. Use
`--threads 1` for mesh generation and as many threads as you like for
simulation (see [docs/ARCHITECTURE.md §6](docs/ARCHITECTURE.md)). Add
`--backend gpu` to run the time steps on a GPU. Every option is in
[docs/USER_GUIDE.md](docs/USER_GUIDE.md) and in
`julia --project=. FloodModel.jl --help`.

---

## Documentation

| Document | Contents |
|---|---|
| [docs/USER_GUIDE.md](docs/USER_GUIDE.md) | Installation, workflow, the full command-line reference, worked examples, visualisation |
| [docs/METHODS.md](docs/METHODS.md) | The model in brief: meshes, DEM sampling, the three engines, boundary conditions, time stepping |
| [docs/HYDRAULICS.md](docs/HYDRAULICS.md) | The hydraulic engines in full — equations, discretisation on polygon meshes, limiters, time step, sub-grid tables — and the evidence for the current defaults |
| [docs/MESHES.md](docs/MESHES.md) | The mesh contract, every mesh family, how to generate each and how they differ |
| [docs/A5_QUIRKS.md](docs/A5_QUIRKS.md) | Particulars of the A5 family: dual sublattice, cell IDs, pya5 versions |
| [docs/TEST_CASES.md](docs/TEST_CASES.md) | The test-case registry: synthetic cases with analytic answers, mesh-family benchmarks, the Carlisle 2005 flood |
| [docs/DATA_FORMATS.md](docs/DATA_FORMATS.md) | Mesh GeoParquet schema, HDF5 output layout, input formats, the web viewer protocol |
| [docs/ARCHITECTURE.md](docs/ARCHITECTURE.md) | The code: module map, data structures, compute backends, extension points, testing |
| [docs/GLOBE_VIEWERS.md](docs/GLOBE_VIEWERS.md) | The two web globe viewers (CesiumJS, Giro3D) compared |
| [docs/LEGACY.md](docs/LEGACY.md) | Earlier formulations and the full development record, moved out of the documents above |
| [CHANGELOG.md](CHANGELOG.md) | Every version: what changed, and which changes moved results (⚠) |
| [VERSIONING.md](VERSIONING.md) | The versioning policy |

The documents describe the current version. Earlier formulations are
summarised in a line or two, with the versions they applied to, and described
in full in [docs/LEGACY.md](docs/LEGACY.md).

---

## Visualisation

**GLMakie** (`--vis`, or `--vis makie`): a desktop window that updates during
the run and replays any output file, with a frame slider:

```bash
julia --project=. FloodModel.jl --replay sim.h5        # or visualisation/replay.jl sim.h5
```

**Globe viewers** (`--vis cesium`, `--vis giro3d`): a web viewer on a 3D
globe, on two engines with the same controls. The water surface is drawn at its
height, so over Google Photorealistic 3D Tiles buildings and trees stand out of
the flood. It shows hazard variables, statistics over the run and time series at
cells. It can replay a file from the server, from the local disk in the browser,
or from a web address. Google tiles need a free Cesium ion token
([docs/USER_GUIDE.md §6.2](docs/USER_GUIDE.md)).

```bash
julia --project=. FloodModel.jl --replay sim.h5 --vis giro3d   # or visualisation/web_replay.jl sim.h5 --open
```

Static figures for reports and notebooks come from
`visualisation/FloodA5Plots.jl`.

## Output and analysis

Output is HDF5 (format 2): depth, volume and velocity through time,
statistics over the run, and the run's full record and mesh.

```bash
julia --project=. FloodModel.jl --rerun sim.h5       # → sim_rerun.h5, bit-identical
```

Read it in Julia through `io/FloodA5Output.jl` (`FO.read_frame`, `FO.read_var`,
`FO.read_series`, `FO.run_info`), or in Python with `h5py`. The analysis module
(`analysis/`, `FloodA5Analysis`) loads runs with their mesh geometry and
computes comparisons, hazard variables and the test cases' metrics. Layout:
[docs/DATA_FORMATS.md](docs/DATA_FORMATS.md).

## Testing and test cases

```bash
FLOODA5_NO_VIS=1 bash ci/run_tests.sh .                     # the CI set (Git Bash, Linux, macOS)
FLOODA5_NO_VIS=1 julia --project=. cases/run.jl list        # the test cases
FLOODA5_NO_VIS=1 julia --project=. cases/run.jl run sgs_pool
```

CI (GitHub Actions, Linux, pya5 0.7.3 and 1.0.0) runs the unit and regression
set in `ci/run_tests.sh` on every push. The named test cases each generate
their inputs, run, and check physical expectations and recorded values. They
include:

- synthetic cases with analytic answers: a pool at rest, normal flow in a
  sub-grid channel, a channel at an angle to the grid, a constriction, walls
  and notches;
- the benchmarks on every mesh family;
- the Carlisle 2005 flood against 5 m reference runs.

See [docs/TEST_CASES.md](docs/TEST_CASES.md). `FLOODA5_NO_VIS=1` skips loading
the visualisers in tests and batch runs.

## Performance

Each time step is multi-threaded (`julia --threads auto`) or runs on an NVIDIA
GPU (`--backend gpu`, worthwhile from about $`10^5`$ cells;
[docs/ARCHITECTURE.md §6a](docs/ARCHITECTURE.md)). On the GPU,
`--precision float32` (every engine) roughly doubles the step rate of large
meshes, with volumes and mass totals kept in Float64. As a guide, a
580 000-cell 5 m mesh of the Carlisle domain runs one simulated hour in about
330 s on 16 CPU threads and about 100 s on a workstation GPU.
`julia --project=. benchmarks/run.jl` measures a machine and keeps its results
([benchmarks/README.md](benchmarks/README.md));
`notebooks/05_performance.ipynb` compares machines.

---

## Repository layout

```
FloodA5/
├── FloodModel.jl          # entry point: CLI, set-up, the simulation loop
├── setup.jl               # installation
├── mesh/                  # mesh families: A5Grid.jl (mesh type, I/O, SGS tables, A5 via pya5),
│                          #   CartesianGrid.jl, DGGSGrid.jl + dggs_families.py, mesh_families.py,
│                          #   DiamondFlux.jl (face-normal gradient), the pya5 bridge
├── surfacewater/          # the engines: flow2d.jl and kernels.jl (standard, SGS), swe_reference.jl,
│                          #   GPU paths (backend, device_run, std_device, sgs_device), η filter, precision
├── boundaryinputs/        # sources, boundary conditions, hydrograph readers (CSV, .bdy, .bci)
├── io/                    # FloodA5Output.jl (HDF5 output, --rerun), variables.toml, FloodA5Keys.jl
├── analysis/              # FloodA5Analysis: runs, comparisons, hazard, mesh quality
├── cases/                 # the test-case registry, runner, scripts and expected values
├── visualisation/         # GLMakie viewer and replay, globe viewers (viewer-common, cesium, giro3d),
│                          #   FloodA5Plots.jl static figures
├── notebooks/             # the test cases end to end (planar, channel, Carlisle, SGS strip,
│                          #   performance, mesh families)
├── benchmarks/            # the benchmark suite and results per machine
├── test/                  # unit, regression and diagnostic scripts; test data folders
├── ci/                    # the CI environment and test runner
├── examples/              # example area of interest
└── docs/                  # documentation
```

---

## Roadmap

The next developments, roughly in order (not a commitment):

- **Momentum in the sub-grid engine: validation.** `--sgs-momentum advection`
  (opt-in since 0.19.0, every backend since 0.22.0) carries convective
  momentum on the SGS faces and closes most of the gap to the full equations
  at constrictions (`channel_constriction` within 2 cm of Borda; Carlisle
  0.85 of 5 m SWE). Open before it can be the default: head lost on channels
  oblique to the cells (`oblique_channel`; `--sgs-mom-inflow speedcap`, 0.23.0,
  removes most of it) and the choice among the 0.23.0 fix flags
  (HYDRAULICS §9.8).
- **Grid-alignment uncertainty.** Fixed-grid results depend on how the grid
  is aligned with the terrain (Nguyen et al. 2025). Ensembles of alignments as a
  measure of it, and the sub-grid model as a way to reduce it.
- **Velocity noise in deep channels** under the default scheme
  (`--momentum-damping` reduces it at some cost in conveyance), and the
  open-boundary flux made consistent with the interior options.
- **Benchmarks against other models**: LISFLOOD-FP on matched raster-aligned
  grids, and D-Flow FM; the Thacker (1981) analytic oscillation.
- **Performance**: a Julia package with precompilation (start-up now dominates
  short runs).
- **Visualisation**: velocity arrows; geoid grids for the globe viewers'
  vertical offset.
- **Longer term**: adaptive multi-resolution meshes; water-level (tidal)
  boundaries (the `.bci` `HFIX`/`HVAR` codes are parsed but not yet applied);
  urban drainage (sewers and gullies, e.g. coupled to a 1-D pipe network:
  without it, rain-driven urban runs keep all the rain on the surface, which
  overstates ponding and the buildings it reaches); infiltration and
  evaporation; NetCDF/UGRID
  output; ensemble and calibration tooling.

What has been done, version by version, is in [CHANGELOG.md](CHANGELOG.md).

---

## Acknowledgements

FloodA5's development has been a close collaboration between the project's
lead developer and Claude (Anthropic), used throughout as a coding and
research assistant — including implementation, debugging, code review, test
design, and the technical documentation in this repository. In the interests
of transparency, this is noted here explicitly rather than left unstated.
Scientific and engineering judgement, direction, and validation of results
against real-world data and domain knowledge remain the responsibility of
the project's human author(s).

## Platform notes

FloodA5 is developed on Windows. Linux and macOS should work, and CI runs on
Linux, but they have had less use; please open an issue if you meet
platform-specific problems. The `.CondaPkg/` directory is a Windows-only
artefact of CondaPkg.jl and can be ignored elsewhere.

## Licence

Apache 2.0, matching the A5 DGGS library's licence.

## Citation

If you use FloodA5 in research, please cite the accompanying paper (in
preparation). Details will be added here on publication.

## References

- Bates, P.D., Horritt, M.S., Fewtrell, T.J. (2010). A simple inertial formulation
  of the shallow water equations for efficient two-dimensional flood inundation
  modelling. *Journal of Hydrology* 387(1–2), 33–45.
- Neal, J.C. et al. (2012). How much physical complexity is needed to model flood
  inundation? *Hydrological Processes* 26(15), 2264–2282.
- Nguyen, M., Wilson, M.D., Lane, E.M., Brasington, J., Pearson, R.A. (2025).
  Quantifying uncertainty in flood predictions in fixed Cartesian flood model
  due to arbitrary conventions in grid alignment. *Water Resources Research*
  61(5), e2024WR038919. https://doi.org/10.1029/2024WR038919
- Thacker, W.C. (1981). Some exact solutions to the nonlinear shallow-water
  wave equations. *Journal of Fluid Mechanics* 107, 499–508.
- A5 DGGS: [a5geo.org](https://a5geo.org)
