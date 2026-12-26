# FloodA5 — Methods

FloodA5 is a two-dimensional flood inundation model written in Julia. It
solves the shallow-water equations, in local-inertial or full form, by finite
volumes on **unstructured polygon meshes of any family**: discrete global
grids (A5, H3, IGEO7, ISEA3H, HEALPix, rHEALPix) and planar meshes
(Cartesian grids, including grids aligned cell for cell with a DEM raster,
hexagons, Voronoi tessellations, rotated grids, imported polygons). A5, the
pentagonal grid the project started on, gives the model its name; it is one
family among several.

This document is the overview of the methods of the current version
(0.9.8): what the model computes and with which numerical choices. It is
written to be cited from. The detail and the evidence behind each choice are
in [HYDRAULICS.md](HYDRAULICS.md) (cited below by section number); the mesh
families in [MESHES.md](MESHES.md); running the model in
[USER_GUIDE.md](USER_GUIDE.md); file formats in
[DATA_FORMATS.md](DATA_FORMATS.md). Earlier formulations are listed in §10
and described in full in LEGACY.md.

---

## 1. Meshes

### 1.1 The mesh abstraction

The solvers see a mesh only through per-cell and per-face geometry and the
neighbour lists. A mesh is a GeoParquet file with one row per cell: an ID, a
centre, the cell polygon (its corner vertices, one straight side per face)
and the IDs of the cells that share a side with it. Any polygon mesh that
satisfies this contract runs under every flow model and option, whatever its
cell shapes and however many neighbours each cell has. The contract and its
geometric rules (shared vertices bitwise identical, no hanging nodes) are in
MESHES §1.

On loading, FloodA5 computes the geometry it needs from the polygons, on a
sphere of radius 6 371 km, in the same way for every family:

| Quantity | How it is computed |
|---|---|
| Cell area $`A`$ | Shoelace formula on an equirectangular projection about the polygon's mean latitude |
| Face width $`w`$ | Great-circle (haversine) length of the shared side |
| Centre distance $`L`$ | Great-circle distance between the two declared cell centres |
| Face normal $`\hat{\mathbf{n}}`$, non-orthogonality | In an equirectangular projection about the face's mid-latitude: $`\hat{\mathbf{n}}`$ is oriented from cell $`i`$ to cell $`j`$; $`\cos\theta = \hat{\mathbf{d}} \cdot \hat{\mathbf{n}}`$ with $`\hat{\mathbf{d}}`$ the unit centre-to-centre vector |
| Correction vector $`\hat{\mathbf{V}}`$ | $`\hat{\mathbf{V}} = \hat{\mathbf{n}} - (\hat{\mathbf{d}} \cdot \hat{\mathbf{n}})\,\hat{\mathbf{d}}`$, the part of the face normal not along $`\hat{\mathbf{d}}`$ ($`\lvert \hat{\mathbf{V}} \rvert = \sin\theta`$), used by the gradient correction (§3.2) |
| Cell length $`\ell`$ | $`\ell = 4A/P`$, $`P`$ the perimeter (equal to the side of a square cell); used by the time step (§4) |
| Boundary sides | Polygon sides not shared with another cell of the mesh; each becomes a boundary face (§6) |

Faces that are not orthogonal to the centre-to-centre line are the norm, not
the exception: in FloodA5's metric at 55° N the median non-orthogonality is
20° on A5 (maximum 37°), 5–16° on the hexagonal global grids and 33° on
HEALPix (MESHES §3). The standard flow model corrects for it (§3.2). On a
sphere the face normals of a cell close only to $`O(L/R \cdot \tan\varphi)`$ (about 1e-5 for
40 m cells at 55° N); the full shallow-water solver balances the lake at rest
face by face regardless (HYDRAULICS §15.10).

Edges are stored once, with `cell_i < cell_j` in the simulation's cell
order. That orientation is not geometric, so code that combines stored
fluxes of different edges must orient them first.

### 1.2 Families

| Kind | Family | Cells | Generator |
|---|---|---|---|
| Discrete global grid | A5 | pentagons, 5 neighbours, equal-area, aperture 4 | pya5 (`--meshgen`, or `--meshgen-dggs --dggs a5`) |
| | H3 | hexagons (12 pentagons on the globe), not equal-area, aperture 7 | h3 (`--meshgen-dggs --dggs h3`) |
| | IGEO7, ISEA3H | equal-area hexagons, aperture 7 / 3 | DGGAL (`--dggs igeo7`, `isea3h`) |
| | HEALPix, rHEALPix | equal-area quadrilaterals, aperture 4 / 9 | DGGAL (`--dggs healpix`, `rhealpix`) |
| Planar | Cartesian | squares in degrees about a reference latitude | `--meshgen-cartesian AOI --dx M` |
| | Raster-aligned Cartesian | one cell per pixel of a raster, squares in its projected CRS | `--meshgen-cartesian raster.tif` |
| | Hexagons, rotated Cartesian, Voronoi (centroidal or jittered), imported polygons | as named | `mesh/mesh_families.py` |

Which family to use for which job, how to make each mesh, the levels of the
global grids near flood-model cell sizes, and each family's measured
geometry are in MESHES §2–§4. On a real event at matched cell size the
family matters little for the default local-inertial model (the Carlisle
peak on eleven meshes; on those of ≈ 22 m cells storage 0.92–0.97 of the 5 m
SWE benchmark, level rms 0.25–0.30 m; TEST_CASES §8); it matters more for channels about one cell
wide, where conveyance depends on how the faces line up with the channel
(TEST_CASES §8, HYDRAULICS §15.12).

### 1.3 Generating and loading meshes

A mesh is generated from a GeoJSON area of interest (AOI) or a raster, or
loaded from a GeoParquet file (`--meshload`). The global-grid generators keep
every cell whose polygon intersects the AOI; the Cartesian generator covers
the AOI's bounding box; the planar generators cover the bounding box or, with
`--clip`, the cells that meet the AOI polygon. Every generator writes the
neighbour lists and records the mesh's ID scheme (and, for the planar and
DGGS families, the family and its parameters) in the file's metadata, which
FloodA5 carries into the output. A5 meshes are generated by a Python
subprocess (`mesh/a5_bridge.py`), DGGS meshes by `mesh/dggs_families.py`,
planar families by `mesh/mesh_families.py`; the Cartesian generators are pure
Julia (`mesh/CartesianGrid.jl`). Mesh generation should run with `--threads 1`.

A mesh is generated once and reused: DEM elevations and the SGS tables are
written into the mesh file (`--meshout`), so a later `--meshload` needs no
re-sampling. A friction raster given with the generation (`--friction`) is
saved the same way, as the mesh's `friction` column; given at run time it is
sampled then, and replaces the mesh's own.

A5-specific behaviour — cell IDs, the pya5 0.x/1.x ID schemes and their
migration, the resolution table — is in [A5_QUIRKS.md](A5_QUIRKS.md).

---

## 2. Terrain: DEM ingestion

### 2.1 Cell elevations

The bed elevation of a cell is sampled from a GeoTIFF DEM (`--dem`) when the
mesh is built. Two methods are available (`--dem-method`):

- **mean** (default): the arithmetic mean of the DEM at quasi-random points
  in the cell. A 2-D Halton sequence (bases 2 and 3) places `--dem-samples`
  candidates (default 256) in the cell's bounding box; those inside the
  polygon are sampled and the valid values averaged. `--dem-seed` offsets
  the sequence, for independent sample sets.
- **centroid**: a single sample at the cell centre. Fast, but sensitive to
  where the centre falls; for exploratory runs.

Sample points are reprojected from WGS 84 into the DEM's CRS (GDAL); the
raster itself is never warped. The DEM is interpolated bilinearly **between
pixel centres**: a pixel's value is its value at its centre (GDAL's
pixel-is-area convention), and within half a pixel of the raster's edge the
value is the nearest centre's. Where one of the four surrounding pixels is
nodata, the value of the pixel containing the point is used. Cells with no
valid sample get a NaN elevation and are hydraulically inert: their faces
are walls (`--dem-strict` makes that an error). Since 0.8.0 meshes carry a
`dem_registration` column; a mesh without it, if sampled by FloodA5 from a
DEM, was sampled half a pixel off (§10).

**Raster-aligned Cartesian meshes** (`--meshgen-cartesian raster.tif`) take
the raster's pixels themselves as the bed: each pixel is one cell, and its
value is the cell's elevation (nodata pixels become inert cells; they can be
removed with `cases/scripts/drop_nodata_cells.jl`). No sampling is involved,
so a FloodA5 run and a raster model on the same DEM (LISFLOOD-FP, for
example) share exactly the same cells and beds.

### 2.2 Friction

Manning's $`n`$ is uniform (`--manning-n`, default 0.03 $`\mathrm{s\,m^{-1/3}}`$) or comes from a raster
of $`n`$ (`--friction`, any raster GDAL reads). Each cell takes the
area-weighted harmonic mean of the pixels it covers (Wilson and Atkinson
2007, eq. 5), $`n_i = A_i / \sum_p (a_{ip} / n_p)`$, with $`a_{ip}`$ the exact area of pixel $`p`$
inside the cell (the raster → cell operator of `mesh/RasterCells.jl`) and
$`A_i = \sum_p a_{ip}`$; nodata, NaN and non-positive pixels are left out of both sums,
and a cell with no valid pixel takes `--manning-n`. `--friction-sampling
centroid` takes the raster at the cell centre instead. A face takes the
harmonic mean of its two cells' values, $`n_f = 2/(1/n_i + 1/n_j)`$ (exactly $`n_i`$
when they are equal), in every flow model (`--friction-face`); a boundary
face takes its cell's. The $`n`$ each cell used is in the output
(`/mesh/manning_n`). `HYDRAULICS.md` §11.5 gives the reasoning.

### 2.3 Sub-grid tables (SGS meshes)

For the SGS flow model (§3.3) the mesh also stores, per cell, a hypsometric
table (stored volume and wetted area against water level) and, per face, a
conveyance table, all built from the DEM when the mesh is generated with
`--flow-model sgs` (or when a loaded mesh without tables is given `--dem`).
Two sampling modes exist (`--sgs-sampling`):

- **bilinear** (default): each cell is covered by a regular working grid in
  a local metric frame (`--sgs-samples`, default 1600 points over the cell's
  bounding box; spacing never coarser than a DEM pixel), sampled on the same
  bilinear surface through the pixel centres as §2.1; each polygon side is
  sampled every half pixel.
- **pixels** (0.9.2): for a raster-aligned Cartesian mesh whose cells are
  whole $`k \times k`$ blocks of the DEM's pixels (made from a block average of the
  DEM, `cases/scripts/block_dem.jl`), the tables are the pixels themselves.
  A cell then stores, at every level, exactly what its pixels store, and a
  face's bed is, per pixel pair across it, the higher of the two — what a
  model on the DEM's own grid has. Any other mesh is refused.

Tables can be built on every mesh family. Their construction (working grid,
connectivity, the 64-level face tables) is in HYDRAULICS §9.1 and §9.3;
their layout in the mesh file in DATA_FORMATS §1. Meshes built before 0.8.0
(table layout < 4) are refused until rebuilt.

---

## 3. Flow models

### 3.1 Common form

Every flow model is a finite-volume scheme on the cells. The state is the
water volume $`V`$ of each cell (the primary variable, so mass is conserved to
round-off) and a discharge per face (local-inertial models) or a discharge
vector per cell (SWE). A face flux $`Q`$ moves $`Q \cdot \Delta t`$ between its two cells; open
boundary faces only remove water (§6). Water level $`\eta`$ and depth $`h`$ follow from
$`V`$: $`\eta = z + V/A`$ on a cell-mean bed, or the inverse of the cell's hypsometric
table under SGS. The sign convention, the dry-face threshold and the sill
of each model are in HYDRAULICS §1–§4.

Three models are selected with `--flow-model`:

| Model | Equations | Bed | Use it for | Detail |
|---|---|---|---|---|
| `standard` (default) | local inertial (Bates et al. 2010) | cell mean | most flood inundation; the fastest | §3.2; HYDRAULICS §1, §6–§8, §15 |
| `sgs` (opt-in) | local inertial | sub-grid tables from the DEM | sub-cell channels, embankments and partial wetting on coarse cells | §3.3; HYDRAULICS §9, §15.13–§15.16 |
| `swe` | full shallow water | cell mean | inertia and advection: dam breaks, rapidly varying or supercritical flow, flow round obstacles; the reference for the others | §3.4; HYDRAULICS §15.10 |

### 3.2 Standard: local-inertial flow on cell-mean elevations

The discharge per unit width $`q`$ across each face follows the local-inertial
momentum equation of Bates et al. (2010), semi-implicit in friction:

```math
q \leftarrow \frac{q - g h_f \Delta t \, \partial\eta/\partial n}{1 + g h_f \Delta t \, n^2 \lvert q \rvert / h_f^{10/3}}
```

with $`h_f = \max(\eta_i, \eta_j) - z_{\text{sill}}`$ the flow depth over the face's sill,
$`z_{\text{sill}} = \max(z_i, z_j)`$, and $`n`$ the harmonic mean of the two cells' Manning values (§2.2).
A face whose $`h_f`$ is at most 1 mm is dry (its flux and stored momentum are
zeroed), and $`\lvert q \rvert`$ is capped at Froude number 0.8. The face flux is $`Q = q \cdot w`$.

The default numerical scheme, `--scheme recommended` (default since 0.3.0),
makes this mesh-general:

| Choice | Default | Flag |
|---|---|---|
| Face-normal water-surface gradient $`\partial\eta/\partial n`$ | gradient correction on, diamond reconstruction from the face's two cells and two vertices; the two-point difference where the vertex stencil touches a dry cell | `--gradient-correction on --face-flux-method diamond-wetdry` |
| Friction magnitude $`\lvert q \rvert`$ | vector: $`\sqrt{q_n^2 + q_t^2}`$, $`q_t`$ from cell discharge vectors reconstructed every step | `--friction-model vector` |
| Wet/dry limiting | positivity: one scale factor per donor cell, $`s = \min(1, V/\text{outflow})`$, applied to all its outflows and to their stored momentum; also at open boundaries | `--limiter positivity --boundary-limiter positivity` |
| Momentum | one discharge per face, no Q-centring ($`\theta = 1`$) | `--momentum-model edge --q-centre-theta 1` |
| Free-surface filter | $`\eta`$ filter, $`C_s = 0.05`$: a conservative exchange across wet faces in proportion to the jump in the water-level residual from a local planar fit, at a rate $`C_s \sqrt{g h}/\ell`$ independent of $`\Delta t`$ | `--eta-filter 0.05` |
| Momentum damping | off | `--momentum-damping 0` |
| Open boundaries | free outflow at normal depth | `--open-boundary normal` |
| Sources | added after the face fluxes, before the positivity limit (0.29.0) | `--source-order mid` |
| Time step | local CFL, Courant 0.7 | `--cfl-mode local` (§4) |

Any flag given explicitly overrides the scheme's value. The previous default
schemes stay selectable for reproducing earlier results: `--scheme v0.2`
(the 0.2.x default) and `--scheme legacy` (0.1.0 numerics). Why each choice
was made, and what it was measured against, is in HYDRAULICS §15
(§15.11 for the defaults as a whole: on Carlisle against the full
shallow-water reference, 0.99× its 6 h storage on a Cartesian mesh and
1.25× on A5; within 4% at 40, 20 and 10 m Cartesian resolution).

### 3.3 SGS: local-inertial flow on sub-grid tables

Sub-grid sampling replaces the cell-mean bed by the DEM's own geometry (§2.3).
A cell's water level comes from its hypsometric table, so a partly wet cell
holds water only in its low ground; a face conveys through the DEM profile
along it, so channels, ditches, notches and walls narrower than a cell keep
their effect. The face discharge follows the R–A form of the local-inertial
equation used by LISFLOOD-FP's sub-grid channel model (Neal et al. 2012b):

```math
Q \leftarrow \frac{Q - g A \Delta t \, \Delta\eta / L}{1 + g \Delta t \, n^2 \lvert Q \rvert / (R^{4/3} A)}
```

with the flow area $`A`$ and radius $`R`$ from the face's table at the higher of the
two levels, and $`n`$ the harmonic mean of the two cells' values (§2.2). Under
`--scheme recommended` SGS uses vector friction, the positivity limiter
(interior and open boundaries), normal-depth open boundaries, no Q-centring
and no gradient correction, plus options of its own, all on by default:

| Choice | Default | Flag |
|---|---|---|
| Conveyance | 2-D: $`K = \sum dx \cdot h^{5/3}`$ over the face profile, $`R = (K/A)^{3/2}`$ — every strip of the face carries its own Manning flow | `--sgs-conveyance 2d` |
| Flow path of partly wet cells | the head difference over the distance between the cells' wetted-area centroids, both at the face's flow level, and the face's flow area projected on that direction | `--sgs-path face` |
| Critical-flow limit | no face (or open boundary side) passes more than critical flow, strip by strip, with the upstream level as head (0.8.0) | `--sgs-critical on` |
| Connectivity | a face point conveys only from the level at which it is connected, below the water, to the main basins of both cells (set at mesh generation) | `--sgs-connectivity on` |
| Sources | added after the face fluxes, before the positivity limit (0.29.0) | `--source-order mid` |
| Time step | local CFL including a face-based limit, Courant 0.5 | §4 |

**State of validation (0.9.2–0.23.0; HYDRAULICS §9.8, §15.13–§15.16).** SGS's geometry is
exact: with pixel tables a pool at rest reaches the exact level to 0.1 mm
(case `sgs_pool`). With local-inertial hydraulics SGS matches 5 m
local-inertial runs closely — on Carlisle on an aligned 25 m grid it stores
0.89 of 5 m standard flow — but it stores 0.70–0.79 of the 5 m SWE benchmark
on every mesh family, with levels 0.4–0.55 m low (HYDRAULICS §15.15): the
head SWE loses at the river's constrictions needs convective momentum, which
local-inertial hydraulics do not have. `--sgs-momentum advection` (0.19.0,
opt-in, every backend since 0.22.0; HYDRAULICS §9.8) adds it on the same
tables: `channel_constriction` within 2 cm of Borda's afflux, Carlisle
storage 0.85 of 5 m SWE (0.74 without; HYDRAULICS §9.8 has the evidence).
Head lost on channels oblique to the cells is mostly removed by the opt-in
`--sgs-mom-inflow speedcap` (0.23.0). SGS remains opt-in, with
`--sgs-momentum none` its default.

### 3.4 SWE: the full shallow-water equations

`--flow-model swe` solves the full 2-D shallow-water equations on cell-mean
beds, with a discharge vector per cell:

- HLLC fluxes in each face's normal frame (Toro et al. 1994);
- hydrostatic reconstruction at the face bed (Audusse et al. 2004), so a
  lake at rest is exact and depths stay non-negative at wet/dry fronts;
- second order by default (`--swe-order 2`): MUSCL reconstruction with WLSQ
  gradients and a Barth–Jespersen limiter, SSP-RK2 time stepping;
- Manning friction semi-implicit in each stage, with the cell's own $`n`$;
- optional eddy viscosity $`\nu_t = C_E \, h \, u_*`$ (`--swe-viscosity C_E`, off by
  default).

It typically takes 5–10 times the time steps of the standard model. It is
the reference against which the local-inertial choices were made, and at
5 m it is the Carlisle benchmark (HYDRAULICS §15.10, §15.14).

---

## 4. Time step

The step is adaptive, bounded above by `--dt-max` (default 60 s), and the
last step is cut to end exactly at `--sim-duration`. If no cell is wet and
nothing adds water the step is `dt_max`.

The step is chosen before its sources are added, and a dry cell sets no
limit, so the first dose on dry ground is bounded by what it adds
(`--dt-source on`, the default from 0.28.0): for every cell with point
sources of total discharge $`Q`$, plan area $`A`$ and CFL length $`\ell`$ that
is dry and has only dry neighbours,

```math
\Delta t^3 \le \frac{C^2 \ell^2 A}{g \, Q}
```

the step whose own dose, $`h = Q \Delta t / A`$ in a dry cell, meets the CFL
condition $`\Delta t \le C \ell / \sqrt{g h}`$; and $`\Delta t^3 \le C^2 \ell^2 / (g r)`$ for rain of rate
$`r`$ on the smallest cell it falls on, while one of those cells is dry. The
same for every flow model and backend ($`\ell = 4A/P`$; $`A/P`$ for SWE). It sets
the step on a dry start — 4.3 s instead of 60 s for 100 m³/s into a 20 m
cell — and leaves a wet domain's step alone: once there is water around a
source the CFL step sees it. `--dt-source strict` bounds every source cell
by its dose on top of the water it holds, at the price of shorter steps all
through an event (HYDRAULICS §5). `--dt-source off` gives the step before
0.28.0.

- **Standard flow** (`--cfl-mode local`): $`\Delta t = C \cdot \min`$ over wet cells
  ($`h > 0.1`$ mm) of $`\ell_i/\sqrt{g h_i}`$, with $`\ell = 4A/P`$ and $`C`$ = `--courant` (default
  0.7, the LISFLOOD-FP value).
- **SGS**: the same, with the cell's hydraulic depth, together with a limit
  from its faces: a cell whose faces convey $`\sum A_f/L_f`$ has levels that
  oscillate at $`\omega = \sqrt{g \sum (A_f/L_f) / A_{\text{wet}}}`$, and $`\Delta t \le 2C/\omega`$ (wetted area floored
  at 2% of the cell). This matters for a cell that holds only a sliver of a
  channel its faces carry. The default Courant number is 0.5.
- **SWE**: $`\Delta t = C \cdot \min A_i / \sum_f w_f s_f`$, with $`s_f`$ the larger of the two
  cells' $`\lvert u \rvert + \sqrt{g h}`$ (the first-order positivity condition), plus the
  explicit limit of the eddy viscosity. The solver re-checks this within
  each step and sub-steps as needed, so a large inflow into a dry cell is
  always stable.

There is no lower bound on the step (`--dt-floor none`, the default from
0.25.0): the 0.1 s floor before it overrode the CFL step in deep water on
cells of a metre or less and checkerboarded (`--dt-floor legacy` keeps it;
HYDRAULICS §5, §15.18). The legacy
rule (smallest cell with the 99th-percentile depth, `--cfl-mode legacy`)
remains selectable (§10).

---

## 5. Water sources

| Source | Flag | Applied to |
|---|---|---|
| Uniform rainfall (mm/h) | `--rainfall` | every cell that is not inert: $`\Delta V = \text{rate} \cdot \Delta t \cdot A`$ |
| Local rainfall (mm/h) | `--rainpoint LAT,LON,RATE` | the cell nearest the point |
| Constant injection (m³/s) | `--injection-point LAT,LON,RATE` | the cell nearest the point |
| Inflow hydrograph (m³/s) | `--inflow-point LAT,LON,FILE[,LABEL]` (two-column CSV or LISFLOOD-FP `.bdy`) | the cell nearest the point |
| LISFLOOD-FP boundary file | `--inflow-bci FILE` (`--inflow-bdy`, `--bc-epsg` for projected coordinates) | `P QVAR` (hydrograph), `P QFIX` (constant), `P FREE` (open outflow at that cell); `N`/`E`/`S`/`W` edge entries (`QVAR`/`QFIX` per unit width into the cells of the selected boundary sides) |

Rain of every kind (`--rainfall`, `--rainfall-series`, `--rainfall-grid`)
falls only on cells that are not inert — a NaN bed (outside the DEM, or a
raster's nodata pixel kept as a cell) or no area — and the mass balance's
input counts only those cells (MESHES.md §1). A point source on an inert
cell is warned about at set-up: its water stays in that cell.

Hydrographs are interpolated linearly between their points and held flat
before the first and after the last. Sources can be combined; sources in the
same cell add. Edge `.bci` entries (`N`, `E`, `S`, `W` and a range) select
the boundary sides facing that way within the range on the domain's outer
edge, on any mesh (DATA_FORMATS.md §3.3); a `QFIX`/`QVAR` value there is per
unit width (m²/s), and each of their cells receives q × the width its sides
cover along the range.

**When sources enter a step** (`--source-order`). `mid`, the default for every
flow model since 0.29.0, adds them after the face fluxes are computed and
before the positivity limit and the volume update: the faces' discharges come
from the start-of-step levels, and the limit sees the dose in the cell. It is
the order of LISFLOOD-FP 8.3. Under SWE the step's dose enters over its
sub-steps, each taking the share of its length. `pre` adds them before the
face fluxes (the default for standard flow and SWE before 0.29.0): a large
inflow into a small cell then raises the level its faces see by
$`Q \, \Delta t / A`$, the faces drive it out with overshooting momentum and the
positivity limit empties the cell every step. `post` adds them after the flux
update (the SGS default 0.9.0–0.28.x, HYDRAULICS §15.15; not for SWE).
HYDRAULICS §11.3 compares the three.

---

## 6. Boundary conditions

Every polygon side not shared with another mesh cell is a boundary face, with
its own width, sill and (under SGS) conveyance table. Boundaries are found
from unshared sides, not from neighbour counts, so they work on meshes of
mixed valence. Three types are implemented:

| Type | Behaviour |
|---|---|
| `ZeroGradient` (open, the default) | Free outflow. Under `--open-boundary normal` (default since 0.3.0) the ghost cell continues the **bed** slope from the inward neighbour at the boundary cell's own depth: outflow at normal depth. Under SGS the slope is the valley floor's. |
| `Closed` | No flux: a wall. |
| `Critical` | Free overfall: $`\text{ghost level} = \text{sill} + \tfrac{2}{3}(\eta - \text{sill})`$. |

Open boundaries only remove water; a ghost level above the cell's never
draws water into the domain. SWE uses the equivalent conditions (a
reflecting wall; a transmissive outflow that is a wall for inward flow;
outflow at least at critical speed). `--closed-boundaries` closes every
boundary except the sides a `.bci` or `--bc-file` entry opens; a GeoJSON file (`--bc-file`, DATA_FORMATS §4) assigns a type to
the boundary cells within 1.5 cell diameters of each of its features, e.g. to
close a levee while leaving a river outlet open.

**Mass balance.** Outflow is accumulated in `vol_removed`; the model logs
`mb_err` = cumulative input − (stored volume + `vol_removed`) every
`--info-steps` steps (default 1000)
and records the final balance in the output's summary.

---

## 7. Coordinates

Mesh geometry is stored in EPSG:4326 (WGS 84 longitude/latitude); there is no
projected CRS at the mesh level, and §1.1's metric is computed on a 6 371 km
sphere (FloodA5's areas are 0.3–0.5% below the libraries' ellipsoidal areas
at 55° N; MESHES §3). Global grids come in geographic coordinates; the
planar families are built in a local equirectangular plane about the AOI's
centre; a raster-aligned Cartesian mesh's corners and centres are
transformed from the raster's CRS, so its cells are exact squares in that CRS.
DEM and friction samples are reprojected into the raster's CRS (§2.1).
Projected coordinates in `.bci` files are converted with `--bc-epsg`.
Antimeridian-crossing and polar AOIs are not supported (MESHES §1).

---

## 8. Computation

- **Backends** (`--backend`): CPU threads (default; Polyester, one task per
  core), an NVIDIA GPU (`gpu`, through KernelAbstractions and CUDA.jl; every
  flow model), or the GPU code path on the CPU (`ka-cpu`, for testing). The
  per-step passes are written once as kernels over cells, faces, boundary
  faces and vertices (ARCHITECTURE §6a).
- **Precision** (`--precision`): Float64 by default. `float32` runs every
  flow model in single precision on the device backends (standard and SWE
  since 0.6.0, SGS since 0.21.0), with cell volumes and mass totals in double
  precision and levels relative to a local datum (SGS: each cell's tables
  relative to its lowest ground); mass is conserved as in Float64.
- **Cell order** (`--cell-order`): cells are sorted along a Morton curve for
  the simulation (default `spatial`), which changes results only at
  round-off; output is written in the mesh file's order.
- **Reproducibility**: results do not depend on the number of CPU threads
  (`test/check_determinism.jl`), and an output file reproduces its own run
  bit for bit (`--rerun`, §9).

---

## 9. Outputs

`--output run.h5` writes a self-describing HDF5 file (format 2, since
0.4.0; DATA_FORMATS §2): the run record (command line, resolved options,
code version, input files and the mesh itself, so `--rerun run.h5`
reproduces the run), the mesh's static data, and frames every
`--output-interval` of water depth, volume, wetted fraction and cell
velocity (magnitude and east/north components, from a weighted
least-squares reconstruction of the face discharges divided by depth;
HYDRAULICS §12). Statistics over the run — maximum depth and its time,
maximum speed and depth × velocity, hazard class, time of first flooding,
flood duration — are gathered while the model runs (`/statistics`, 0.8.13;
`--stats-interval`, `--flood-depth`). Hazard variables and statistics are
defined once in `analysis/hazard.jl` and shared by the model, the analysis
module (`analysis/`) and the viewers. Visualisation (GLMakie, the CesiumJS
and Giro3D globe viewers, static plots) is described in USER_GUIDE §6.

---

## 10. History

Earlier formulations, the versions they applied to, and where their full
description now lives.

| Version | Change | LEGACY.md |
|---|---|---|
| ≤ 0.7.0 | This document described FloodA5 as a model of the A5 grid; from 0.7.1 (DGGS families) and 0.8.1 (`--meshgen-dggs`) the solvers are presented as mesh-general | §M1 |
| ≤ 0.8.x | A5 mesh generation described as "cells whose centres fall inside the AOI"; the generator keeps every cell whose polygon intersects the AOI | §M2 |
| ≤ 0.6.0 | SGS tables from 512 Halton points per cell, 100 quantile bins, per-cell edge curves averaged between the two cells; replaced in 0.7.0 by the working grid and one conveyance table per face | §M3 |
| 0.1.x | Flux equations with $`L_{\text{eff}} = L \cos\theta`$, uncorrected gradient, component friction; SGS R–A flux with $`A`$ and $`R`$ averaged over the two cells (to 0.6.0) | §M4 |
| 0.1.x | Stability measures: legacy CFL rule (smallest cell, 99th-percentile depth), per-edge volume limiter and $`V/10`$ donor cap, Q-centring $`\theta = 0.9`$; superseded in 0.2.0–0.3.0 (local CFL, positivity limiter, no Q-centring) | §M5 |
| 0.1.x–0.2.0 | Directional-bias corrections as opt-in options with the uncorrected kernel as default; the corrections became the default in 0.2.0 | §M6 |
| ≤ 0.2.x | Open boundaries described as zero-gradient ($`\Delta\text{WSE} = 0`$); normal-depth outflow from 0.3.0 | §M7 |
| ≤ 0.7.1 | DEM sampled half a pixel east and south of each point; at pixel centres from 0.8.0 (every elevation moved) | HYDRAULICS §15.14 |
| ≤ 0.8.x | SGS sources added before the fluxes; with the flux update from 0.9.0 | HYDRAULICS §15.15 |
| ≤ 0.9.1 | SGS tables only from the bilinear surface; pixel tables from 0.9.2 | HYDRAULICS §15.16 |
| — | A statement that face Manning's $`n`$ is the mean of the two cells' values (true for SGS; standard flow uses the smaller value) | §M8 |
| ≤ 0.11.x | Friction raster sampled at the cell centres at the start of each run; face $`n`$ the smaller of the two cells' in standard flow, the mean in SGS and the SWE eddy viscosity; from 0.12.0 the harmonic means (Wilson and Atkinson 2007) | §M9, §H11.5 |

---

## 11. References

- Audusse, E., Bouchut, F., Bristeau, M.-O., Klein, R., Perthame, B. (2004).
  A fast and stable well-balanced scheme with hydrostatic reconstruction for
  shallow water flows. *SIAM Journal on Scientific Computing* 25(6),
  2050–2065.
- Barth, T.J., Jespersen, D.C. (1989). The design and application of upwind
  schemes on unstructured meshes. AIAA paper 89-0366.
- Bates, P.D., Horritt, M.S., Fewtrell, T.J. (2010). A simple inertial formulation
  of the shallow water equations for efficient two-dimensional flood inundation
  modelling. *Journal of Hydrology* 387(1–2), 33–45.
  https://doi.org/10.1016/j.jhydrol.2010.03.027
- Jasak, H. (1996). Error analysis and estimation for the finite volume method
  with applications to fluid flows. PhD thesis, Imperial College London. *(WLSQ
  gradient reconstruction for non-orthogonal meshes.)*
- Moukalled, F., Mangani, L., Darwish, M. (2016). *The Finite Volume Method in
  Computational Fluid Dynamics.* Springer. Chapter 8: Gradient computation on
  unstructured meshes.
- Neal, J.C. et al. (2012a). How much physical complexity is needed to model flood
  inundation? *Hydrological Processes* 26(15), 2264–2282.
- Neal, J., Schumann, G., Bates, P. (2012b). A subgrid channel model for
  simulating river hydraulics and floodplain inundation over large and data
  sparse areas. *Water Resources Research* 48, W11506.
- Nguyen, M., Wilson, M.D., Lane, E.M., Brasington, J., Pearson, R.A. (2025).
  Quantifying uncertainty in flood predictions in fixed Cartesian flood model due
  to arbitrary conventions in grid alignment. *Water Resources Research* 61(5),
  e2024WR038919. https://doi.org/10.1029/2024WR038919
- Perot, B. (2000). Conservation properties of unstructured staggered mesh
  schemes. *Journal of Computational Physics* 159(1), 58–89. *(Cell vectors
  from face fluxes.)*
- Thacker, W.C. (1981). Some exact solutions to the nonlinear shallow-water wave
  equations. *Journal of Fluid Mechanics* 107, 499–508.
- Toro, E.F., Spruce, M., Speares, W. (1994). Restoration of the contact
  surface in the HLL-Riemann solver. *Shock Waves* 4, 25–34. *(HLLC.)*
- Weller, H. (2014). Non-orthogonal version of the arbitrary polygonal C-grid and
  a new diamond grid. *Geoscientific Model Development* 7, 779–797.
- Wilson, M.D., Atkinson, P.M. (2007). The use of remotely sensed land cover to
  derive floodplain friction coefficients for flood inundation modelling.
  *Hydrological Processes* 21, 3576–3586. https://doi.org/10.1002/hyp.6584
- Mesh libraries: A5 DGGS, [a5geo.org](https://a5geo.org) (Python package
  `pya5`); H3 (Python package `h3` 4.x); DGGAL (Python package `dggal` 0.0.6)
  for IGEO7, ISEA3H, HEALPix and rHEALPix.
