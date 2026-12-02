# FloodA5 — A5 Grid Quirks Reference

_This document covers the **A5 mesh family only**: behaviour of the A5 DGGS and of its Python library, pya5, that has caused bugs or needs non-obvious handling. Read it before touching A5 mesh generation, A5 adjacency or code that processes A5 cell IDs. FloodA5 runs on many mesh families; the mesh contract they all satisfy, the other families (Cartesian, raster-aligned Cartesian, planar hexagons and Voronoi meshes, H3, IGEO7, ISEA3H, HEALPix, rHEALPix) and how to choose between them are in [MESHES.md](MESHES.md). None of the quirks below applies to them._

_Section numbers are cited from the code and the CLI help (e.g. "A5_QUIRKS §5"); they are kept stable. Superseded material is in LEGACY.md §Q._

---

## 1. Cell Coverage and the Dual-Sublattice Pitfall

**What the generator does (`mesh/a5_bridge.py`, `generate_mesh`).** A mesh holds every A5 cell of the chosen resolution whose **polygon intersects the AOI** (the "overlapping" rule, which the DGGS generators share; MESHES §2). It is built in two passes:

1. **Seed cells**: pya5 1.x `polygon_to_cells(rings, resolution, {"containment": "overlapping"})` (native, fast), or pya5 0.x `a5.geometry.fill_polygon`, each followed by `uncompact` to the target resolution. If neither is available, a sample grid over the buffered bounding box is indexed with `lonlat_to_cell`.
2. **Expansion**: the `grid_disk(cell, 1)` neighbours of the current set are added if they are at the target resolution and their polygon intersects the AOI, repeated until nothing changes; a final filter drops any cell whose polygon does not intersect the AOI.

Adjacency is then found geometrically — two cells are neighbours if their boundaries share exactly two vertices — and written to the mesh's `neighbours` column, so a simulation never needs `grid_disk` (§3, §6).

**Why the expansion pass exists.** pya5 0.x's `fill_polygon` + `uncompact` was found to return cells of only one of two interleaved classes of A5 cells (a "sublattice"): at resolution 14 over the test AOI, IDs beginning `9e…` but not their `8e…` neighbours. A mesh built from those cells alone had no edges — no cell had a neighbour in the mesh — and the model moved no water. The expansion pass makes the cell set complete whatever the seed returns, for both pya5 versions.

**What "sublattice" does not mean.** The two classes are not a two-colouring of the adjacency graph: three A5 cells meet at many vertices (vertex valence 3 and 4, MESHES §3), so neighbouring cells can be in the same class, and a real mesh's adjacency graph is not bipartite (`test/audit_vertex_winding.jl`). Nor is the leading hex digit a reliable class marker: on the res-14 square test mesh all 27 cells share the leading digit `4`. Use pya5 for all topology (§8).

**Old meshes.** A5 meshes generated before this fix (2026-03-31) have missing cells and must be regenerated with `--meshgen`. (Such files also predate the ID-scheme metadata, §11.)

---

## 2. Cell ID Padding — `u64_to_hex` vs `_to_hex`

pya5's `u64_to_hex` function may omit leading zeros from cell IDs:
- `u64_to_hex(0x08a2a1072b59ffff)` → `"8a2a1072b59ffff"` (15 chars)

Julia's internal `A5Grid._to_hex` always pads to 16 characters:
- `_to_hex(0x08a2a1072b59ffff)` → `"08a2a1072b59ffff"` (16 chars)

If you compare IDs from parquet (15-char) with IDs from `grid_disk_neighbours` (16-char), no matches are found and the adjacency dict is empty — zero edges, no flux.

**Fix:** Normalise every cell ID to 16-character zero-padded hex at the earliest opportunity:

```julia
# FloodModel.jl — the single canonical helper
_norm_cell_id(id) = try A5Grid._to_hex(parse(UInt64, id, base=16)) catch; String(id) end
```

The `try/catch` fallback is deliberate: the hex round-trip is an A5/`pya5`
quirk workaround, **not** a general requirement of the pipeline. A cell ID
from any other family must not crash mesh loading: the Cartesian generator's
`(row<<32)|col` hex IDs and the DGGS generators' 16-digit IDs survive the
round-trip unchanged, and a non-hex ID passes through as the raw string.
`mesh/A5Grid.jl` has the equivalent `_to_hex_safe` for its own call sites
(that module is included before `FloodModel.jl`'s definitions exist, so it
can't share the helper).

This normalisation is applied:
- At the start of `initialise_flow_model` for all IDs from `mesh.cells`
- Inside `_build_adjacency_shared_vertices`, `_build_adjacency_matrix!`, `_build_edge_list`, and `_build_ghost_edges` (the last is on the unconditional mesh-init path)
- In Python: `a5_bridge.py`'s `_cell_int_to_hex()` helper (`f"{int(cell_id) & 0xFFFFFFFFFFFFFFFF:016x}"`) formats every cell ID this way before it's written to the mesh output

**Rule:** Never compare cell IDs without normalising both sides first.

---

## 3. `grid_disk` Returns Compact Mixed-Resolution Results

`grid_disk(cell, 1)` returns a **compact** result — a mix of cells at different resolution levels. For a cell at resolution 14, the disk may include cells at coarser resolutions. Filtering it against the mesh's IDs at the target resolution then finds too few neighbours, or none.

**Fix:** always expand the disk to the target resolution and drop anything else:

- pya5 0.x: `uncompact(grid_disk(cell, 1), target_resolution)`.
- pya5 1.x: `uncompact` takes no resolution argument, and a compact set carries a **compaction marker**: `uncompact(grid_disk(cell, 1))`, then drop markers (`is_compaction_marker`) and cells whose `get_resolution` differs from the target.

Both paths are in `A5Grid.grid_disk_neighbours` (Julia, PyCall) and `a5_bridge._grid_disk_ring1` / the generator's expansion pass (Python). Since adjacency is stored in every mesh file (§6), `grid_disk_neighbours` is needed only for an A5 mesh without a `neighbours` column, e.g. when building SGS tables on an old file (`build_sgs_tables!`); for any other family that case is an error.

---

## 4. Longitude Normalisation

pya5 returns cell centre and vertex longitudes that can fall outside $`[-180, 180]`$ for cells near the antimeridian.

`a5_bridge.py` normalises every longitude before writing the mesh (`_wrap_lon`, `_norm_coords_np`):

```python
lon = ((lon + 180) % 360) - 180
```

There is no Julia counterpart: Julia code reads the normalised values from the mesh file. If you add a coordinate path that takes longitudes from pya5 directly, normalise them the same way before storing or comparing them. AOIs that cross the antimeridian are not supported by any FloodA5 generator (MESHES §1).

---

## 5. Resolution Level Conventions

A5 resolution levels increase with finer cell size (higher number = smaller cells, more cells). Resolution $`r \ge 1`$ has $`60 \cdot 4^{r-1}`$ cells over the globe (aperture 4; `a5_level_for_dx` in `mesh/DGGSGrid.jl`), so each level has a quarter of the cell area of the one above. The relationship between level and cell area is approximately:

| Level | Approx. cell area | Cell spacing ($`\approx\sqrt{\text{area}}`$) | Typical use |
|-------|-------------------|----------------------|-------------|
| 5  | ~33,100 km²  | ~182 km    | Continental |
| 6  | ~8,295 km²   | ~91 km     | Sub-continental |
| 7  | ~2,071 km²   | ~45.5 km   | Regional |
| 8  | ~518 km²     | ~22.8 km   | Large catchment |
| 9  | ~129 km²     | ~11.4 km   | Medium-large catchment |
| 10 | ~32.4 km²    | ~5.7 km    | Medium catchment |
| 11 | ~8.09 km²    | ~2.84 km   | Small-medium catchment |
| 12 | ~2.02 km²    | ~1.42 km   | Small catchment |
| 13 | ~50.6 ha     | ~711 m     | Sub-catchment |
| 14 | ~12.6 ha     | ~356 m     | Urban / detailed |
| 15 | ~3.16 ha     | ~178 m     | Fine urban |
| 16 | ~7,902 m²    | ~89 m      | High-res urban |
| 17 | ~1,976 m²    | ~44 m      | LiDAR-scale |
| 18 | ~494 m²      | ~22 m      | High-res channel |
| 19 | ~124 m²      | ~11 m      | Very high-res |
| 20 | ~30.9 m²     | ~5.6 m     | Ultra high-res |

A5 cell areas are equal for all cells at a given resolution — the equal-area property is a design characteristic of the A5 DGGS and holds globally regardless of latitude. The values above were measured at lon=172.636°, lat=−43.531° (Christchurch, NZ) but apply everywhere. In FloodA5's own spherical metric (`_polygon_area_m2`) the area varies by a coefficient of variation of 1.9e-6 over the Carlisle res-18 mesh (MESHES §3).

`--meshgen-dggs AOI --dggs a5 --dx M` picks the resolution whose mean cell area is nearest $`M^2`$ in log terms (18 for 22 m); `--meshgen AOI --meshres N` sets it directly.

---

## 6. Adjacency: 5 Neighbours for Interior Cells, Fewer for Boundary Cells

Interior A5 cells have exactly 5 edge-sharing neighbours; three or four cells meet at each vertex. Cells near the boundary of the AOI may have fewer neighbours (some neighbours fall outside the AOI and are excluded from the mesh).

Adjacency is computed at generation from shared boundary vertices (§1) and stored in the mesh's `neighbours` column. A mesh without that column has it rebuilt at load by vertex matching (`_build_adjacency_shared_vertices`, coordinates rounded to 1e-7°). The adjacency matrix is sized by the mesh's own maximum neighbour count (`state.max_neighbours`, 5 on A5), with empty slots 0; the edge list is built only from filled slots.

**In the flux loop:** never assume 5 neighbours per cell, and never decide "boundary cell" from a neighbour count: boundary cells are those with a polygon side not shared with another mesh cell, which is what the ghost edges are built from (this also works on families of mixed valence, MESHES §1).

---

## 7. Parent–Child Relationship

At adjacent resolution levels each A5 cell has **four** children (aperture 4: pya5 1.0 `cell_to_children(c, r+1)` returns 4 cells, `cell_to_children(c, r+2)` 16). `A5Grid.cell_to_children` and `cell_to_parent` wrap the pya5 functions. FloodA5 runs on one resolution at a time; plans for adaptive refinement on the A5 hierarchy are in LEGACY.md §Q2.

---

## 8. A5 Cell ID Structure

A5 cell IDs are 64-bit unsigned integers, represented as 16-character hex strings. The bit structure encodes:
- Resolution level (high bits)
- Hierarchical position (remaining bits)

The encoding differs between pya5 0.x and 1.x (§11). Do not rely on specific bit patterns — the leading hex digit, in particular, does not identify a sublattice (§1) — and use `pya5` functions for all topological operations (`grid_disk`, `uncompact`, `get_resolution`, `cell_to_boundary`).

**Serialisation:** Always use `_to_hex` / `_cell_int_to_hex` with 16-char padding. Never use Python's `hex()` or pya5's `u64_to_hex` without padding — they omit leading zeros (§2).

---

## 9. Coordinate Reference System

All coordinates are in **EPSG:4326** (WGS84 geographic, lon/lat in degrees). There is no CRS reprojection in the A5 grid layer — pya5 works natively in geographic coordinates.

Area and distance computations use spherical formulas on a 6 371 km sphere, the same for every mesh family (METHODS.md §1.1):
- `_haversine_m(lon1, lat1, lon2, lat2)` — great-circle distance
- `_polygon_area_m2(boundary)` — Shoelace formula on an equirectangular projection centred on the polygon's mean latitude (< 0.1% error at A5 res 14)
- `_edge_geometry` — local equirectangular projection centred on the shared edge, computing both the non-orthogonality cosine and the tangential correction vector in a single pass (< 0.05% error at res 14; see `HYDRAULICS.md` §7.1 for what these quantities are used for)

This avoids the need for projected CRS selection, which would introduce distortion over large or high-latitude domains.

---

## 10. Multi-Resolution Design Notes

Moved: the design notes for a multi-resolution (adaptive refinement) A5 mesh are in LEGACY.md §Q2. Nothing in the current code depends on them.

---

## 11. pya5 0.x vs 1.x — Cell IDs Changed (FloodA5 0.2.0)

pya5 1.0 is a breaking release. FloodA5 supports both major versions, with one
code path per version (`A5_MAJOR` in `mesh/a5_bridge.py`, `A5Grid._A5_MAJOR`):

| | pya5 0.7.x | pya5 1.x |
|---|---|---|
| Cell-ID encoding (`a5_id_scheme`) | `a5-v0` | `a5-v1` — **same cells and geometry, different 64-bit IDs** |
| Old → new ID | — | `a5.migrate(old_id)` |
| `uncompact` | `uncompact(cells, target_resolution)` | `uncompact(cells)`; a compact set carries a compaction marker |
| `grid_disk(c, 1)` | the cell and its 5 neighbours | the same 6 cells plus one compaction marker (`is_compaction_marker`) |
| AOI → cells | `a5.geometry.fill_polygon` + `uncompact` | `polygon_to_cells(..., {"containment": "overlapping"})` + `uncompact` (native Rust, ~13× faster on Carlisle res-18) |

**The hazard.** A 0.x ID is still a *valid* 1.x cell ID (`is_valid_cell` is
true), just for a different cell: Carlisle's `6345f24758800000` resolves to
(−2.93°, 54.90°) under 0.7.3 and to (−8.00°, 51.21°), in Ireland, under 1.0.
Mixing versions therefore fails silently. FloodA5 guards against this:

- Every GeoParquet mesh records its scheme in the schema metadata (key
  `flooda5`, see `DATA_FORMATS.md` §1). Files without it predate pya5 1.x
  support (October 2026) and are taken to be `a5-v0` (or `cartesian` if every
  cell has resolution 0), with a warning.
- `load_mesh_geoparquet` refuses a mesh whose A5 scheme differs from the
  installed pya5's (`A5Grid.check_id_scheme`). Set
  `FLOODA5_ALLOW_ID_SCHEME_MISMATCH=1` to downgrade this to a warning (for
  inspecting a file — a simulation itself does not call pya5 with cell IDs,
  but mesh generation, DEM re-sampling and `grid_disk` adjacency do).
- `mesh/migrate_mesh_ids.py IN.parquet OUT.parquet` (needs pya5 ≥ 1.0)
  rewrites `cell_id` and `neighbours` with `a5.migrate`, checks every migrated
  centre against the stored one, keeps everything else (elevation, SGS
  tables, row order), and records `a5_id_scheme = a5-v1`. `julia setup.jl
  --migrate-meshes` migrates every `a5-v0` mesh under `test/` in place
  (originals kept as `*_a5v0.parquet`). A simulation on the
  migrated mesh is bit-identical to one on the original (checked on Carlisle
  res-18), and a mesh generated afresh under 1.x matches the migrated 0.7.3
  mesh (same 29,902 cells and adjacency graph; centroids within 1e-13°, areas
  within 6e-10 relative). Only the row order differs between the two.
