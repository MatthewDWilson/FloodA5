# FloodA5 — Meshes: the mesh contract, the families, and how to choose and make a mesh

FloodA5's solvers depend on the mesh only through per-cell and per-face
geometry (areas, centres, face widths, normals, centre distances, vertex
stencils) and the neighbour lists. Any polygon mesh that satisfies the
contract below runs under every flow model and option, the sub-grid (SGS)
tables included. This document defines that contract (§1), lists the
families that produce it, says which to choose and how to make each (§2),
records what is known about each family's geometry (§3, §4) and lists the
tests (§5). What the solvers do with a mesh is in METHODS.md §1;
A5-specific behaviour (ID schemes, pya5 versions, the resolution table) is
in `A5_QUIRKS.md`.

## 1. The mesh contract

A FloodA5 mesh is a GeoParquet file (one row per cell, CRS EPSG:4326).
It is read by `A5Grid.load_mesh_geoparquet` (the model, `--meshload`) and by
`FA.load_mesh_parquet` (analysis, pure Julia).

| Column | Type | Meaning |
|---|---|---|
| `cell_id` | string | Unique cell ID. A 64-bit integer as 16 hex digits wherever the family has one (FloodA5 normalises hex IDs to 16 digits, `_norm_cell_id`). |
| `resolution` | int | The family's level (A5 resolution, DGGS level); 0 for Cartesian and the planar families. |
| `center_lon`, `center_lat` | float | The cell centre the solver uses (degrees, WGS84). |
| `geometry` | polygon | The cell: exterior ring of its **corner vertices only**, one straight side per face. |
| `neighbours` | list of string | IDs of the cells that share a **side** (not only a corner). Required for every non-A5 mesh: without it the model finds faces by matching vertices (1 cm rounding), and building SGS tables falls back to pya5's `grid_disk`, which is A5-only — for any other mesh `build_sgs_tables!` refuses it (0.8.1). Every FloodA5 generator writes it. |
| `cell_area` | float | Informational. The model recomputes areas from the polygons (`A5Grid._polygon_area_m2`). |
| `elevation`, SGS columns, … | | Added by DEM sampling (`--dem`) and SGS builds; see `DATA_FORMATS.md` §1. A raster-aligned Cartesian mesh has `elevation` from its raster and `cell_size_m` (the pixel size). |

Schema metadata `flooda5` (JSON) holds `a5_id_scheme` (the ID scheme, despite
the name: `a5-v0`, `a5-v1`, `cartesian`, `polygon`, `h3`, `igeo7`, `isea3h`,
`healpix`, `rhealpix`), plus `mesh_family` and family-specific keys (for DGGS
meshes: `dggs_library`, `dggs_level`, `dggs_refinement_ratio`,
`dggs_equal_area`, `dggs_system`, `dggs_interior_valence`). Only `a5-*`
schemes are checked against the installed pya5. FloodA5 keeps the metadata
through re-saves and writes it to the output's `/mesh` attributes
(`FO.mesh_info`; 0.8.1). A file without it is taken for a pre-2026-10 A5 or
Cartesian mesh, with a warning — a DGGS mesh stripped of its metadata would be
misread (and, with pya5 1.x, refused as an `a5-v0` mesh).

Geometric rules:

1. A vertex shared by several cells is **bitwise identical** in each of them.
   FloodA5 finds faces by matching vertices rounded to 1e-9°, and copies in
   neighbouring rounding bins within 1e-12° (~0.1 µm) of each other
   (`A5Grid._shared_edge`, `_VERTEX_TOL`); copies further apart are different
   vertices. Generators snap vertices to one canonical copy
   (`mesh_families.write_mesh`, `dggs_families.VertexSnapper`); the
   raster-aligned Cartesian generator transforms each pixel corner once and
   shares it between the cells. A5 meshes are not snapped: their copies
   differ by round-off (≤ 1.1e-13° measured), which the tolerance covers.
2. Two neighbouring cells share exactly one side (two vertices). No hanging
   nodes (T-junctions): a cell side split by a neighbour's vertex is not a face.
3. Rings are simple polygons. Orientation is free (FloodA5 orients faces
   itself).
4. No AOI across the antimeridian or containing a pole.

What FloodA5 does with a mesh on load (any family): faces from shared sides;
geometry per face in an equirectangular projection about the face's
mid-latitude (`A5Grid._edge_geometry`); cell areas and the cell length
$`4 \cdot \text{area} / \text{perimeter}`$ used by the time step; boundary cells are those with an
unshared polygon side, which get ghost edges for open/closed boundaries
(METHODS.md §1.1, §6); sides listed in a mesh's `nodata_sides` column are
closed (raster-aligned Cartesian, §2). Cells with a NaN elevation (outside
the DEM, or a raster's nodata kept with `--keep-nodata`) are inert: their
faces are walls, and they receive no rain of any kind (since 0.20.0; the
mass balance's input counts only the other cells). One consequence of the
sphere: $`\sum w \, \hat{\mathbf{n}}`$ over a cell closes only to $`O(L/R \cdot \tan\varphi)`$ ($`L`$ the cell size,
$`\varphi`$ the latitude) — about 1e-5 for 40 m cells at 55° N, and exact at the
equator.

## 2. Families

| Family | Generator | Cell | Interior valence | Equal-area | Refinement | ID scheme |
|---|---|---|---|---|---|---|
| A5 | `FloodModel.jl --meshgen AOI --meshres N` (pya5), or `--meshgen-dggs AOI --dggs a5` | pentagon | 5 | yes | ×4 | `a5-v1` (`a5-v0`) |
| Cartesian | `--meshgen-cartesian AOI --dx M` | square in metres at `--cartesian-lat-ref` (a lon/lat grid) | 4 | no | — | `cartesian` |
| Raster-aligned Cartesian | `--meshgen-cartesian raster.tif` (`.tif`, `.tiff`, `.asc`) | one pixel, square in the raster's projected CRS | 4 | yes (in the raster's CRS) | — | `cartesian` |
| hex, rotated Cartesian, Voronoi, triangles, import | `mesh/mesh_families.py` | planar polygon | 6 / 4 / mixed / 3 / any | locally | — | `polygon` |
| H3 | `--meshgen-dggs AOI --dggs h3` (h3) | hexagon | 6 | no | ×7 | `h3` |
| IGEO7 (ISEA7H, Z7 index) | `--dggs igeo7` (DGGAL) | hexagon | 6 | yes | ×7 | `igeo7` |
| ISEA3H | `--dggs isea3h` (DGGAL) | hexagon | 6 | yes | ×3 | `isea3h` |
| HEALPix (nested) | `--dggs healpix` (DGGAL) | quadrilateral | 4 | yes | ×4 | `healpix` |
| rHEALPix | `--dggs rhealpix` (DGGAL) | quadrilateral | 4 | yes | ×9 | `rhealpix` |

### Choosing a mesh

What is known (TEST_CASES §8, eleven meshes at ≈ 22 m; HYDRAULICS §15.12,
§15.16):

- **On a real event the family matters little at matched cell size.** At the
  Carlisle peak the default local-inertial model stores 0.92–0.97 of the 5 m
  SWE benchmark, with level rms 0.25–0.30 m and CSI 0.82–0.85, on every
  ≈ 22 m mesh; SGS stores 0.70–0.79 on every mesh. Choose the cell size
  first: it matters more than the family.
- **Channels about one cell wide** lose conveyance on every mesh, least
  where the faces line up with the channel. The regular meshes (Cartesian,
  rotated Cartesian, rHEALPix, IGEO7, hexagons) vary by 0.5–1.0 m with the
  channel's orientation; A5 and HEALPix by 0.07–0.10 m, but at about the
  Cartesian mean error. Resolve important channels with several cells, or
  use SGS.
- **Directional bias on a slope** (north/south volume asymmetry) is nil on
  meshes mirror-symmetric about the flow (Cartesian, hexagons), ≤ 0.024 on
  Voronoi meshes, 0.04–0.13 on the global grids, and largest on HEALPix at
  mid and high latitudes (0.27 at 51° N), whose polar-region rhombi are 33°
  non-orthogonal (§3).
- **Right-triangle meshes (`tri-right`) and strong wet fronts:** under the
  default scheme a wet-bed shock leaves a grid-scale overshoot (up to 2.4× the
  depth in a dam break). Equilateral and Delaunay triangles do not show it.
  Prefer them, or use `--q-centre-theta 0.95` on `tri-right` (HYDRAULICS §14).
- **Small cells:** any size works; nothing in the solver assumes a cell of
  1 m or more (0.10.0). The time step scales with the smallest cell length ℓ.

Which mesh for which job:

| Job | Mesh |
|---|---|
| Comparison with a raster model (LISFLOOD-FP and others), or a DEM in a projected CRS used as it is | Raster-aligned Cartesian: the same cells and beds as the raster |
| SGS with tables that store exactly what the DEM's pixels store | Raster-aligned Cartesian on whole $`k \times k`$ pixel blocks, `--sgs-sampling pixels` (below) |
| Sensitivity to grid orientation | Raster-aligned Cartesian on a rotated DEM (`cases/scripts/rotate_dem.jl`), or `mesh_families.py rotcart` |
| Large, multi-site or global work in one geographic index, equal-area cells anywhere | A global grid: A5, IGEO7, ISEA3H (finest choice of cell sizes, ×3 per level) or rHEALPix; HEALPix near the equator |
| Irregular or user-made meshes (local refinement, imported polygons) | `mesh_families.py voronoi` or `import` |

### Making a mesh

Mesh generation should use `--threads 1` (Python bridges). `--mesh-only`
saves the mesh and exits; with `--flow-model sgs` it first builds and saves
the SGS tables. Elevations (`--dem`, METHODS.md §2.1) and SGS tables are
written into the mesh file, so later runs `--meshload` it.

**A5** (pya5):

```bash
julia --project=. --threads 1 FloodModel.jl --meshgen AOI.geojson --meshres 18 \
      --dem dem.tif --meshout a5.parquet --mesh-only
```

**Other global grids** (0.8.1), like any other mesh:

```bash
julia --project=. --threads 1 FloodModel.jl --meshgen-dggs AOI.geojson --dggs igeo7 --dx 25 \
      --dem dem.tif --meshout m.parquet --mesh-only                # or --meshres 13
julia --project=. --threads auto FloodModel.jl --meshload m.parquet ...
```

`--dggs a5` goes to the A5 generator (`--dx` then picks the nearest A5
resolution: 18 for 22 m). The generator itself can be run directly, in
FloodA5's Python (Julia's Conda.jl Python with its `Library\bin` on PATH;
from Julia, `A5Grid.PYTHON_CMD[]`):

```bash
python mesh/dggs_families.py igeo7 --aoi AOI.geojson --list-levels        # cell size per level
python mesh/dggs_families.py igeo7 --aoi AOI.geojson --target-dx 25 --out m.parquet
```

`--dx`/`--target-dx M` picks the level whose cell area at the AOI centre is
closest to $`M^2`$ (in log terms); `--meshres`/`--res N` sets it directly. Cells
are those whose polygon intersects the AOI (A5's rule). The generator checks
its shared-side adjacency against the library's own neighbour list and
refuses a mesh where they differ, or where two neighbours share other than
two vertices.

**Cartesian on an AOI**: `--meshgen-cartesian AOI.geojson --dx 20`. Pure
Julia. The grid covers the AOI's **bounding box** (it is not clipped to the
polygon), with cells `--dx` metres square at `--cartesian-lat-ref` (default:
the box's mid-latitude) and slightly off-square north and south of it.

**Raster-aligned Cartesian** (`--meshgen-cartesian raster.tif`; `--dx` is
ignored): one cell per pixel of a north-up raster (no rotation terms; pixels
may be non-square), corners and centres transformed from the raster's CRS, so
the cells are exact squares in that CRS, and the pixel values are the bed
elevations — no `--dem` needed. For a coarser grid, average the DEM first:

```bash
julia --project=. cases/scripts/average_dem.jl dem5.tif dem20.tif 20   # GDAL average, grid snapped to multiples of 20 m
julia --project=. --threads 1 FloodModel.jl --meshgen-cartesian dem20.tif --meshout cart20.parquet --mesh-only
```

The raster's nodata pixels are not made into cells (0.11.0): the domain ends
at the data, as an AOI-clipped mesh does, and a catchment DEM with a wide
nodata margin costs only its data (Alzette, 10 m: 4.68 M of 10.64 M pixels).
The sides that faced a nodata pixel are recorded per cell (`nodata_sides`,
DATA_FORMATS §1) and are **closed** boundaries — walls, as the inert cells
were — while the raster's outer sides keep the default (open unless
`--closed-boundaries`). Explicit boundary inputs come after: a `--bc-file`
feature, a `.bci` FREE point near such a side or a `.bci` edge entry
(`N 75641 75666 FREE`) opens it (e.g. LISFLOOD-FP FREE points along a
catchment edge), and `--closed-boundaries` closes every
side. To open the whole data edge instead:

```bash
julia --project=. cases/scripts/drop_nodata_cells.jl cart20.parquet cart20_data.parquet
```

`--keep-nodata` keeps the nodata pixels as cells with a NaN elevation, inert
(the mesh before 0.11.0; LEGACY.md §G2). Results on the cells with data are
the same either way up to the scheme's treatment of a wall: some stencils
counted an inert neighbour's zero-flux face where a dropped one is a closed
boundary like any other (the cell-velocity fit of vector friction and the
output velocities, Q-centring with `--q-centre-theta` below 1, the WLSQ and
diamond gradients next to the wall; the diamond's projection centre, the mean
of all cell centres; SWE's wall reflection). On a synthetic catchment (5 m,
37% nodata, 1 h of point inflow, standard and SWE) the stored volume moved by
1–2e-3 and depths by under 4 cm in 10–15 cells next to the edge; with those
options off the runs are bit-identical (`test/test_cartesian_nodata.jl`).

**Pixel blocks for exact SGS tables** (0.9.2). `cases/scripts/block_dem.jl`
averages exact $`k \times k`$ blocks counted from the raster's own origin (pixels past
the last whole block are dropped; unlike `average_dem.jl` nothing is
resampled), so a raster-aligned mesh from it lines up with the fine DEM's
pixels. With `--sgs-sampling pixels` the SGS tables are then the pixels
themselves (HYDRAULICS §15.16); the mesh keeps the block means as its
elevations, and `--dem` is used for the tables only:

```bash
julia --project=. cases/scripts/block_dem.jl dem5.tif dem25.tif 5
julia --project=. --threads 1 FloodModel.jl --meshgen-cartesian dem25.tif --dem dem5.tif \
      --flow-model sgs --sgs-sampling pixels --meshout blocks25_sgs.parquet --mesh-only
```

A mesh whose cells are not quadrilaterals with their corners on the DEM's
pixel corners (to 1e-3 pixel) is refused.

**A rotated grid** (a reference whose grid meets the channels at other
angles): `cases/scripts/rotate_dem.jl IN.tif OUT.tif ANGLE_DEG [PIXEL_M]`
resamples the DEM (bilinear) onto an oblique Mercator grid turned by
ANGLE_DEG, north-up in its own CRS, so `--meshgen-cartesian OUT.tif` runs on
it; drop its nodata margin with `drop_nodata_cells.jl`. Bilinear resampling
smooths features one or two pixels wide: compare runs on OUT with each
other, not with runs on IN.

**Planar families** (`mesh/mesh_families.py`, in FloodA5's Python): regular
hexagons (side `--dx`), rotated Cartesian (`--angle`), Voronoi cells of
jittered lattice points (`--jitter`; `--lloyd N` relaxes them towards a
centroidal tessellation; `--centre generator` makes every face orthogonal to
its centre line, `centroid` does not), three triangle families, and `import` of any polygon
GeoParquet/GeoJSON/GeoPackage (reprojected to EPSG:4326 with one operation,
"Coordinate transformations" below). They cover the AOI's
bounding box (or `--bbox`) in a local plane; `--clip` (with `--aoi`) keeps the
cells that meet the AOI polygon instead, as the global grids do — for an AOI
that is not a lon/lat box, such as a projected rectangle whose bounding box
reaches past the DEM. Elevations and SGS tables are then added by
FloodModel.jl.

The triangle families take `--dx` as the nominal size, so their mean cell
area is about $`dx^2`$, as for the others:
- `tri-right`: each square of a Cartesian grid (side $`dx\sqrt{2}`$, fitted to
  the box) split by one diagonal: `--diagonal uniform` (every square the same
  way) or `alternate` (a checkerboard), the usual TIN from a raster. With
  centroid centres, alternating diagonals give a mesh whose faces are all
  orthogonal to the centre lines (each neighbour is the mirror image across the
  shared side); uniform diagonals are 26.6° off on the two legs.
- `tri-equi`: equilateral triangles, the dual of `hex`.
- `tri-delaunay`: the Delaunay triangles of the `voronoi` generator points at
  spacing $`dx\sqrt{2}`$ (same `--jitter`, `--lloyd`, `--seed`), plus points along
  the box boundary so that the triangles fill it. Away from the boundary it is
  the dual of `voronoi --dx` $`dx\sqrt{2}`$; along the boundary its triangles
  are smaller.

Triangle centres are centroids (`--centre centroid`, the default) or
circumcentres (`--centre circumcentre`), which are refused unless every
triangle is strictly acute: a right or obtuse triangle's circumcentre lies on
or outside it.

**Mixed resolution** (`voronoi --dx-fine F`): cells of spacing F inside
`--refine-bbox LON0,LAT0,LON1,LAT1` (default: the western half of the box)
and `--dx` elsewhere, with no hanging nodes (every face is shared whole).
- `--grade-width W` > 0: the spacing grades from F to `--dx` over W metres
  outside the region (a smoothstep). The generators are a jittered lattice at
  spacing F thinned to the density $`1/dx^2`$; `--lloyd N` then relaxes them
  with that density as the weight, which keeps the gradation.
- `--grade-width 0` (the default): an abrupt change. Two square lattices,
  `--dx` and F (`--dx`/F must be an integer), the region snapped to the coarse
  lattice's lines, meet along the region's edge; `--jitter` is a fraction of the
  local spacing, and `--lloyd` uses the same density weight.

The spacings, grade width and region (in the local plane, metres) are kept
in the mesh's metadata. On these meshes the face gradients, isotropy, lake
at rest and mass behave as on uniform meshes, and a plume or planar front
crosses a 4:1 change without turning by more than 2°
(`test/test_mesh_families_n3.jl`).

Example:

```bash
python mesh/mesh_families.py hex --aoi AOI.geojson --dx 15 --clip --out hex.parquet
julia --project=. --threads 1 FloodModel.jl --meshload hex.parquet --dem dem.tif \
      --meshout hex_dem.parquet --mesh-only                     # add --flow-model sgs for the tables
```

**SGS tables on any family** (0.8.1). Generate the mesh with `--flow-model
sgs`, or load a mesh that has no elevations yet with `--meshload m.parquet
--dem dem.tif --flow-model sgs --mesh-only --meshout m_sgs.parquet`, which
samples the elevations and builds the tables in one pass. A loaded mesh that
already has elevations refuses `--dem` (no silent overwrite), so start from
the mesh as generated. The default tables sample a bilinear surface through
the DEM's pixel centres on a working grid per cell (HYDRAULICS §9.1).

### Coordinate transformations

Meshes are in longitude/latitude (WGS 84); rasters (DEM, friction, start
depth, rain grids) and `--bc-epsg` points are in their own CRS. Between a CRS
and WGS 84 FloodA5 uses **one coordinate operation per CRS** for a whole mesh
or run (0.13.0; `mesh/CRSOps.jl`, `A5Grid.to_wgs84!` / `from_wgs84!`):

- the operation is PROJ's first choice for the extent it is first needed
  for — the mesh's (its cell polygons' lon/lat box), or the raster's when the
  mesh is made from it (`--meshgen-cartesian raster.tif`): the first of
  `proj_create_operations` for that area of interest, operations whose grids
  are not installed left out. It is the operation of
  `pyproj.transformer.TransformerGroup(crs, "EPSG:4326", always_xy=True,
  area_of_interest=…).transformers[0]`;
- if that is a *ballpark* transformation (no datum shift) because the extent
  lies wholly outside every datum shift's area of use, the grid-free datum
  shift whose area is nearest is used instead, extrapolated;
- lon/lat → CRS uses that operation's inverse as PROJ writes it;
- every point of every raster in that CRS goes through the same operation;
  a CRS given in another form (`EPSG:2169` for `--bc-epsg`, the DEM's own WKT)
  is matched to it when PROJ finds the two equivalent.

The log names the operation, its accuracy and area of use. **A warning** says
when the mesh or raster reaches beyond that area, by how many km on which
side: no single accurate operation covers it, and the chosen one is
extrapolated there (for a Helmert-type datum shift the error grows slowly with
the distance, typically well under a metre within ~10 km; not guaranteed). An
operation based on a grid fails outside its grid: the run stops and says so.

Why (0.13.0): PROJ, and GDAL with it, otherwise chooses the operation **per
point** by area of use. For LUREF / Luxembourg TM (EPSG:2169) the datum shifts
to WGS 84 cover lat 49.44–50.19 only; when PROJ cannot identify the raster's
CRS with EPSG:2169 (a GeoTIFF whose CRS is named "LUREF / Luxembourg TM + NG95
height", as the Alzette LiDAR DEM's), points south of 49.44° N got a ballpark
transformation, ~150 m (105 m W, 117 m S) from the datum-shifted ones. A
raster-aligned mesh of such a raster had a row of stretched cells at 49.44° N
and everything south of it shifted; a lon/lat mesh sampled the raster ~150 m
off there. **Meshes built from rasters in such a CRS before 0.13.0 should be
rebuilt.** `--crs-op per-point` (or `FLOODA5_CRS_OP=per-point`) restores the
per-point choice (`LEGACY.md §G3`).

**Evaluated in Julia** (0.17.0; `mesh/CRSEval.jl`, `--crs-eval julia`, the
default). The chosen operation is a PROJ pipeline — for British National Grid
`inv tmerc` (Airy), `cart`, a 7-parameter `helmert`, `inv cart` (WGS 84), with
`push`/`pop` and `unitconvert`. FloodA5 evaluates those steps itself, as PROJ
defines them: `tmerc`/`utm` with PROJ's default exact algorithm
(Poder/Engsager: the Krüger series of order 6 through the Gaussian latitude),
`cart` with PROJ's Bowring inverse, `helmert` and `molobadekas` with the
small-angle rotation matrix, `unitconvert`, `axisswap`, `push`/`pop`. The result
agrees with PROJ's to ≤ 3.6e-9 m on the ground for British National Grid,
LUREF (Alzette), UTM 31N and NZTM, a few ulps of the geocentric coordinates the
datum shift works in (`test/test_crs_eval.jl`), and it is **the same bits on
every CPU**: Julia's maths functions are written in Julia, whereas PROJ uses the
platform's C library. With PROJ, the same pipeline gave coordinates up to
7 ulps (8e-10 m) apart on an Intel Xeon and an AMD Ryzen 9, and through the
DEM's slopes cell elevations up to 2e-12 m apart — enough to decide whether an
SGS run on rHEALPix checkerboarded before 0.17.0 (HYDRAULICS §15.17). A
pipeline with any other step (an oblique Mercator, a grid shift, `+approx`)
is left to PROJ, with a warning. `--crs-eval proj` (or
`FLOODA5_CRS_EVAL=proj`) uses PROJ for every pipeline, as before 0.17.0
(`LEGACY.md §G4`). The geometry of the planar families imported by
`mesh/mesh_families.py` from a projected file is still transformed by pyproj
(PROJ).

The operation is recorded: in the mesh's metadata (`crs_operations`,
DATA_FORMATS §1), which a run that loads the mesh registers and uses for the
same CRS, and in the output's run record (DATA_FORMATS §2), which `--rerun`
registers. `mesh/mesh_families.py import` transforms the polygons of a file in
a projected CRS by the same rule (`mesh/crs_ops.py`; `--crs-op per-point`
there too) and records the operation in the mesh.

### Levels near flood-model cell sizes (at 54.9° N, −2.9° E)

Cell size = $`\sqrt{\text{cell area}}`$ from the library, at the point:

| Family | Levels (cell size) |
|---|---|
| A5 | 17 (44 m), **18 (22 m)**, 19 (11 m) |
| H3 | 10 (115 m), **11 (43 m)**, **12 (16 m)**, 13 (6 m) |
| IGEO7 | 12 (61 m), **13 (23 m)**, 14 (9 m) |
| ISEA3H | 21 (70 m), 22 (40 m), **23 (23 m)**, 24 (13 m) |
| HEALPix | 16 (100 m), 17 (50 m), **18 (25 m)**, 19 (12 m) |
| rHEALPix | 11 (52 m), **12 (17 m)** |

Families with large refinement ratios (H3, IGEO7 ×7; rHEALPix ×9) cannot
match a target size closely: a comparison "at matched resolution" across
families has to state the actual mean areas. The full A5 resolution table is
A5_QUIRKS §5.

## 3. Geometry of each family at Carlisle

`FA.mesh_quality` (`analysis/mesh_quality.jl`) on meshes over the same
≈ 640 × 670 m box (`--bbox=-2.905,54.897,-2.895,54.903 --target-dx 30`), and
on the whole Carlisle A5 res-18 mesh (`test/carlisle/carlisle_mesh18_standard.parquet`).
Interior cells and their faces; non-orthogonality = angle between the face
normal and the centre-to-centre line, as the model computes it; skew = where
that line crosses the face, from its midpoint, / face length; centre offset =
declared centre to polygon centroid / $`\sqrt{\text{area}}`$; vertex valence = cells
meeting at a vertex, over vertices whose cells are all interior; $`m_k = \lvert \sum w \, e^{ik\varphi} \rvert / \sum w`$ over
face-normal azimuths $`\varphi`$ ($`m_4 = 1`$: four face directions; $`m_6 = 1`$: six).
It also gives the valence's mean and range, each cell's $`\ell = 4A/P`$ (the time
step's length, HYDRAULICS §5; smallest, median, largest) and the shape factor
$`\ell/\sqrt{A}`$ (1 square, 1.075 regular hexagon, 0.877 equilateral triangle),
and the 95th-percentile skew (a Voronoi face a few centimetres wide makes the
maximum large); `FA.quality_row` flattens one mesh into a table row.

| Mesh | Mean area (m²) | Area CV | Non-orth. median / max (°) | Skew median / max | Centre offset max | m2 / m4 / m6 | Vertex valence |
|---|---|---|---|---|---|---|---|
| A5 res 18 | 493 | 1.9e-6 | 20.0 / 37.2 | 0.09 / 0.24 | 0.014 | 0.38 / 0.19 / 0.56 | 3 and 4 |
| planar hex (`mesh_families.py`, 15 m side) | 585 | 4.2e-5 | 0.0 / 0.0 | 0 / 0 | 0.000 | 0.00 / 0.00 / 1.00 | 3 |
| H3 level 11 | 1885 | 4.6e-5 | 4.7 / 5.7 | 0 / 0 | 0.000 | 0.09 / 0.08 / 0.98 | 3 |
| IGEO7 level 13 | 524 | 4.0e-7 | 9.6 / 15.7 | 0 / 0 | 0.000 | 0.21 / 0.20 / 0.84 | 3 |
| ISEA3H level 23 | 539 | 4.3e-7 | 13.5 / 14.0 | 0 / 0 | 0.000 | 0.20 / 0.23 / 0.84 | 3 |
| HEALPix level 18 | 616 | 4.1e-7 | 33.3 / 33.3 | 0 / 0 | 0.000 | 0.60 / 0.47 / 0.99 | 4 |
| rHEALPix level 12 | 300 | 3.9e-7 | 7.1 / 7.1 | 0 / 0 | 0.000 | 0.22 / 0.97 / 0.40 | 4 |

Reading the table:

- The equal-area DGGS stay uniform in FloodA5's own area measure (CV ≈ 4e-7);
  H3 and the planar meshes vary by 4e-5 over the box (H3 cells are not
  equal-area; the planar families are equal-area in their local plane, not
  on the sphere). FloodA5's areas are 0.3–0.5% below the libraries'
  ellipsoidal areas at this latitude, the same offset as against British
  National Grid pixels (0.38%, CHANGELOG 0.2.0): FloodA5 measures on a
  6371 km sphere.
- None of the DGGS is orthogonal in FloodA5's metric at 55° N, though every
  one has zero skew and exact centres (the faces are crossed at their
  midpoints by the centre line). Projection distortion makes the cells
  irregular: hexagons at 5–16°, HEALPix rhombi at 33°. HEALPix is in its
  polar region above 41.8° (authalic) latitude, where its cells are skewed
  rhombi; near the equator they are close to squares. Non-orthogonality is
  what the diamond face gradient (`--face-flux-method diamond-wetdry`, the
  standard-flow default) corrects; A5's 20–37° is larger still.
- The face-direction moments show each family's preferred directions: H3
  and the planar hexagons six (m6 ≈ 1), rHEALPix four (m4 ≈ 1), HEALPix
  two pairs of skewed directions (m2 = 0.6). A5's are spread (m6 = 0.56),
  but A5 is not direction-free either (HYDRAULICS §15.12).
- Cartesian grids (not in the table) are orthogonal, with zero skew and four
  face directions; a lon/lat Cartesian grid's cells are square only at its
  reference latitude, a raster-aligned grid's in the raster's CRS.

## 4. Family notes

**A5** (pya5). Equal-area pentagons, five neighbours in the interior, three
or four cells at a vertex, aperture 4 ($`60 \cdot 4^{r-1}`$ cells over the globe at
resolution $`r`$). Cell IDs, the pya5 0.x/1.x ID schemes and their migration, and
the resolution table: `A5_QUIRKS.md`.

**Cartesian** (`mesh/CartesianGrid.jl`). Pure Julia. IDs are
`(row << 32) | col` as 16 hex digits, row 0 the southernmost; adjacency is
written from row/column arithmetic, not found geometrically. The AOI
generator works in degrees (squares in metres at one latitude only); the
raster-aligned generator works in the raster's CRS and is the one to use
with a projected DEM.

**Planar families** (`mesh/mesh_families.py`). Built in an equirectangular
plane about the AOI centre (equal-area in that plane, not on the sphere).
IDs are the 16-hex-digit row index. Adjacency comes from shared polygon
sides (vertex pairs matched after rounding), so imported meshes must not
have hanging nodes.

**H3** (`h3` 4.x). Not equal-area: cell area varies by up to about 2× over the
globe, smoothly. Aperture 7, so each level is rotated about 19° against the
one above, and children do not tile their parent exactly. Twelve pentagons
on the globe (at icosahedron vertices, mostly in oceans); a mesh containing
one has a 5-valent cell. Near icosahedron edges some H3 cells carry extra
"distortion" vertices; the generator refuses a mesh where such a vertex splits
a face (choose another AOI or level). IDs are H3's 15-hex-digit index,
zero-padded to 16.

**IGEO7** (DGGAL `ISEA7H_Z7`). Equal-area (ISEA projection on the WGS84
authalic sphere) hexagons, aperture 7, indexed with Z7. Shapes vary with
position on the icosahedron face (non-orthogonality 9.6–15.7° within the
640 m box). DGGAL also has `ISEA7H` (other indexing), and IVEA/RTEA
variants of each grid (not exposed).

**ISEA3H** (DGGAL). Equal-area hexagons, aperture 3: the finest choice of
levels (×3 area per level); orientation alternates between levels.

**HEALPix** (DGGAL `HEALPix`, nested). Equal-area quadrilaterals on the WGS84
authalic sphere: identical to `healpix-geo` with `ellipsoid="WGS84"` (corners
agree to < 1e-9°, `test/test_dggs_meshes.jl` X); `healpix-geo`'s default
`"sphere"` places cells differently. Only the four side-sharing neighbours
are faces; HEALPix's corner-only neighbours are not. Polar region above
41.8°: skewed rhombi (see §3).

**rHEALPix** (DGGAL). Equal-area quadrilaterals, aperture 9 (few usable
levels: 52 m and 17 m around Carlisle), close to a north-aligned square
lattice at mid-latitudes (m4 = 0.97).

**DGGAL on Windows.** `dggal` 0.0.7's Windows wheel crashes in
`pydggal_setup` (access violation): its Python extension loads the eC runtime
as `ecrt-<hash>.dll`, while `dggal.dll` loads `ecrt.dll`, so two copies of
the runtime end up in the process. 0.0.6 (pinned in `setup.jl` and
`ci/python-requirements.txt`) works; the generator refuses 0.0.7 on Windows.

## 5. Tests

- `test/test_mesh_families.jl` — planar families, at the equator (geometry
  and closure, lake at rest under four solver options, mass conservation,
  import round trip), and the raster-aligned Cartesian grid on a British
  National Grid GeoTIFF (R).
- `test/test_cartesian_nodata.jl` — a raster's nodata pixels: dropped by
  default and kept with `keep_nodata`, the `nodata_sides` flags, closed
  sides and unchanged outer sides, the GeoParquet round trip, a run
  bit-identical on the cells with data, explicit inputs opening a side.
- `test/test_dggs_meshes.jl` — DGGS families near Carlisle: generator (level
  choice, vertex snapping, reproducibility), geometry and closure, lake at
  rest under four solver options, mass conservation, HEALPix against
  healpix-geo; the command line (`--meshgen-dggs` with `--dx` and
  `--meshres`, metadata through a re-save into the output, `--rerun`). A
  family whose library is missing is skipped, except in CI
  (`FLOODA5_REQUIRE_DGGS=1`).
- `test/test_sgs_general.jl` S8 — SGS tables and SGS flow on H3, IGEO7 and
  HEALPix meshes (slot order, one table per face, lake at rest, mass balance,
  open-boundary drain); S9 — `--meshload … --dem --flow-model sgs` builds the
  tables.
- `test/test_sgs_pixels.jl` — `block_dem.jl` blocks, exact pixel tables for
  cells and faces, a mesh not aligned with the DEM refused.
- `test/test_a5grid.jl` (A5Grid basics) and `test/test_pya5_compat.jl` (the
  pya5 0.x/1.x ID schemes, run in CI against both).
- `test/analysis/test_mesh_quality.jl` — `FA.mesh_quality` on meshes with
  known answers (squares, regular hexagons, 60° rhombi).
- Benchmarks on eleven meshes (point spread, planar slope, channel,
  Carlisle): TEST_CASES §8 and notebook `06_mesh_families.ipynb`.

## 6. History

| Version | Change | LEGACY.md |
|---|---|---|
| 0.2.0 | Cartesian and raster-aligned Cartesian grids, the planar families (`mesh_families.py`); the solvers on any number of neighbours | — |
| 0.7.1 | DGGS families (`mesh/dggs_families.py`), this document, `FA.mesh_quality` | §G1 |
| 0.8.1 | `--meshgen-dggs`; mesh metadata kept into the output; SGS tables on DGGS meshes and from `--meshload … --dem`; `mesh_families.py --clip` | — |
| 0.8.2 | Benchmarks on eleven meshes (TEST_CASES §8, notebook 06) | — |
| 0.9.2 | Pixel blocks for exact SGS tables (`block_dem.jl`, `--sgs-sampling pixels`), rotated DEMs (`rotate_dem.jl`), `drop_nodata_cells.jl` | — |
| 0.11.0 | Raster-aligned Cartesian: nodata pixels dropped, the sides that faced them closed (`nodata_sides`); `--keep-nodata` for the former mesh | §G2 |
| 0.13.0 | One coordinate operation per CRS ↔ WGS 84 (was: PROJ's choice per point, which put a seam in meshes of rasters whose CRS's datum shifts cover part of their extent); `crs_operations` in the mesh; `--crs-op per-point` for the former | §G3 |
| 0.17.0 | The pinned operations evaluated in Julia (`--crs-eval julia`): a mesh builds the same on every CPU (was: PROJ, whose results differ in the last bits between CPUs); `--dem-perturb` | §G4 |
