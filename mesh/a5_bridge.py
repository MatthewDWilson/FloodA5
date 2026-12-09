"""
a5_bridge.py
------------
Python bridge for A5 DGGS mesh generation and geospatial operations.

Performance architecture
------------------------
The mesh generation pipeline has three distinct phases, each optimised:

Phase 1 — Point sampling & PIP
  Julia handles this (GPU or multi-threaded CPU). The bridge receives the
  AOI GeoJSON and runs its own sampling only when called standalone.
  When called from Julia, the AOI has already been filtered to a dense
  sample grid; the bridge re-samples it but more coarsely (it only needs
  enough points to hit each cell at least once, not pixel-perfect coverage).

  If Shapely is available, PIP uses shapely.contains_xy() — a vectorised
  C implementation, ~50–100× faster than pure Python ray-casting loops.
  Falls back to pure Python if Shapely is unavailable.

Phase 2 — Cell indexing (pya5)
  lonlat_to_cell() is called once per *unique sample point* (up to ~147K).
  After deduplication, typically only ~3K unique cells remain at res 14.
  The deduplication happens as a set — O(1) per insert.

Phase 3 — Boundary/centre fetch + GeoParquet write
  Only called for unique cells (~3K at res 14, not 147K).
  Boundaries fetched once per cell. Shapely Polygon objects constructed
  using the vectorised shapely.polygons() C API (avoids per-object Python
  overhead). Coordinate normalisation done with NumPy broadcasting.

Commands
--------
    mesh_for_aoi  <geojson_path> <resolution> <output_path> [geoparquet|geojson]
    check

Output: one JSON line per status update; final line is always the result.

pya5 versions (WP-M1, 2026-10)
------------------------------
pya5 1.0 changed the 64-bit cell-ID encoding (same geometry, different IDs;
`a5.migrate(old_id)` maps 0.x IDs to 1.x IDs, and an old ID still passes
`is_valid_cell` but names a different cell), dropped `uncompact`'s
`target_resolution` argument, made `grid_disk` return a compaction marker, and
removed `a5.geometry.fill_polygon` in favour of `polygon_to_cells`. This file
has one code path per major version (`A5_MAJOR`), and every GeoParquet mesh it
writes records the ID scheme in its schema metadata (key `flooda5`:
`{"a5_id_scheme": "a5-v0" | "a5-v1" | "cartesian", "pya5_version": ...}`).
Meshes without that key were written by 0.7.x and use `a5-v0` IDs. Convert
them with mesh/migrate_mesh_ids.py.
"""

import sys
import json
import os
from typing import List, Set, Optional, Tuple

# ── Core imports ───────────────────────────────────────────────────────────

def _fail(msg):
    print(json.dumps({"error": msg}), flush=True)
    sys.exit(1)

try:
    from a5 import (
        lonlat_to_cell,
        cell_to_lonlat,
        cell_to_boundary,
        u64_to_hex,
    )
except ImportError as e:
    _fail(f"pya5 not available: {e}. Run: pip install pya5")

# ── pya5 version and cell-ID scheme ────────────────────────────────────────
# `a5` has no __version__; read the distribution metadata. `a5.migrate` is
# new in 1.0, so it also distinguishes the two if the metadata is missing.
import a5 as _a5
try:
    import importlib.metadata as _md
    PYA5_VERSION = _md.version("pya5")
except Exception:
    PYA5_VERSION = "unknown"
try:
    A5_MAJOR = int(PYA5_VERSION.split(".")[0])
except ValueError:
    A5_MAJOR = 1 if hasattr(_a5, "migrate") else 0
A5_ID_SCHEME = "a5-v1" if A5_MAJOR >= 1 else "a5-v0"
_U64 = 0xFFFFFFFFFFFFFFFF


def _uncompact_to(cells, resolution: int) -> list:
    """Expand a compact cell set to `resolution` (either pya5 major version)."""
    from a5 import uncompact, get_resolution
    if A5_MAJOR >= 1:
        from a5 import is_compaction_marker
        return [c for c in uncompact(list(cells))
                if not is_compaction_marker(c) and int(get_resolution(c)) == resolution]
    return list(uncompact(list(cells), resolution))


def _grid_disk_ring1(cell) -> list:
    """`grid_disk(cell, 1)` without 1.x compaction markers. May still contain
    coarser compacted cells; callers filter by resolution."""
    from a5 import grid_disk
    disk = grid_disk(cell, 1)
    if A5_MAJOR >= 1:
        from a5 import is_compaction_marker
        disk = [c for c in disk if not is_compaction_marker(c)]
    return list(disk)


def write_id_scheme_metadata(path: str, id_scheme: Optional[str] = None, **extra):
    """Record the cell-ID scheme in a GeoParquet file's schema metadata."""
    import pyarrow.parquet as pq
    tbl = pq.read_table(path)
    md = dict(tbl.schema.metadata or {})
    info = {"a5_id_scheme": id_scheme or A5_ID_SCHEME, "pya5_version": PYA5_VERSION}
    info.update(extra)
    md[b"flooda5"] = json.dumps(info).encode()
    pq.write_table(tbl.replace_schema_metadata(md), path)


def read_id_scheme(path: str) -> Optional[str]:
    """The `a5_id_scheme` recorded in a GeoParquet file, or None if absent
    (files written before WP-M1, i.e. by pya5 0.7.x)."""
    import pyarrow.parquet as pq
    md = pq.read_schema(path).metadata or {}
    raw = md.get(b"flooda5")
    if raw is None:
        return None
    return json.loads(raw.decode()).get("a5_id_scheme")

# ── Optional accelerated dependencies ─────────────────────────────────────

def _try_import(pkg):
    try:
        __import__(pkg)
        return True
    except ImportError:
        return False

def _ensure_geopandas():
    """
    Import geopandas, auto-installing if missing using sys.executable.
    This guarantees the package lands in the right environment regardless
    of which pip/python the user ran from their shell.
    """
    missing = [p for p in ("geopandas", "pyarrow", "shapely") if not _try_import(p)]
    if missing:
        import subprocess
        print(json.dumps({
            "status": "installing",
            "message": f"Auto-installing into {sys.executable}: {missing}"
        }), flush=True)
        subprocess.check_call(
            [sys.executable, "-m", "pip", "install", "--quiet"] + missing
        )
    import geopandas as gpd
    from shapely.geometry import Polygon
    return gpd, Polygon

# Eager import attempt
try:
    import geopandas as gpd
    from shapely.geometry import Polygon
    import shapely
    import numpy as np
    _gpd_available   = True
    _numpy_available = True
    # Shapely ≥ 2.0 exposes vectorised C APIs
    _shapely_vec = hasattr(shapely, "contains_xy")
except ImportError:
    _gpd_available   = False
    _numpy_available = False
    _shapely_vec     = False

try:
    import numpy as np
    _numpy_available = True
except ImportError:
    _numpy_available = False

# ── Coordinate normalisation ───────────────────────────────────────────────

def _wrap_lon(lon: float) -> float:
    """Normalise longitude to [-180, 180]. pya5 may return values outside this range."""
    return ((lon + 180.0) % 360.0) - 180.0

def _norm_coords(boundary: list) -> list:
    """Normalise all [lon, lat] pairs in a boundary ring."""
    return [[_wrap_lon(v[0]), max(-90.0, min(90.0, v[1]))] for v in boundary]

def _norm_coords_np(boundaries: list) -> list:
    """
    Normalise a list of boundary rings using NumPy broadcasting.
    ~20× faster than calling _norm_coords() in a loop.
    Returns the same structure (list of list of [lon, lat]).
    """
    if not _numpy_available:
        return [_norm_coords(b) for b in boundaries]
    import numpy as np
    result = []
    for b in boundaries:
        arr = np.array(b, dtype=np.float64)         # (N, 2)
        arr[:, 0] = ((arr[:, 0] + 180.0) % 360.0) - 180.0
        arr[:, 1] = np.clip(arr[:, 1], -90.0, 90.0)
        result.append(arr.tolist())
    return result

# ── PIP implementations ─────────────────────────────────────────────────────

def _point_in_ring_py(lon, lat, ring) -> bool:
    """Pure Python ray-casting PIP."""
    inside = False
    n = len(ring)
    j = n - 1
    for i in range(n):
        xi, yi = ring[i][0], ring[i][1]
        xj, yj = ring[j][0], ring[j][1]
        if ((yi > lat) != (yj > lat)) and (
            lon < (xj - xi) * (lat - yi) / ((yj - yi) or 1e-15) + xi
        ):
            inside = not inside
        j = i
    return inside

def _point_in_polygon_py(lon, lat, coordinates) -> bool:
    if not _point_in_ring_py(lon, lat, coordinates[0]):
        return False
    return not any(_point_in_ring_py(lon, lat, h) for h in coordinates[1:])

def _point_in_geometry_py(lon, lat, geometry) -> bool:
    t = geometry["type"]
    if t == "Polygon":
        return _point_in_polygon_py(lon, lat, geometry["coordinates"])
    if t == "MultiPolygon":
        return any(_point_in_polygon_py(lon, lat, p) for p in geometry["coordinates"])
    raise ValueError(f"Unsupported geometry type: {t}")

def _make_shapely_geom(geometry):
    """Convert GeoJSON geometry dict to a Shapely geometry object."""
    from shapely.geometry import shape
    return shape(geometry)

def _pip_batch(lons: list, lats: list, geometry: dict) -> list:
    """
    Vectorised batch PIP for a list of (lon, lat) pairs.

    Uses shapely.contains_xy() if Shapely ≥ 2.0 is available — this calls
    GEOS directly via a C extension, vectorised over all points in one call.
    Falls back to pure Python ray-casting otherwise.

    Returns a list of bool.
    """
    if _shapely_vec:
        import shapely
        import numpy as np
        shp_geom = _make_shapely_geom(geometry)
        return shapely.contains_xy(shp_geom, lons, lats).tolist()
    else:
        return [_point_in_geometry_py(lon, lat, geometry)
                for lon, lat in zip(lons, lats)]

# ── Geometry helpers ────────────────────────────────────────────────────────

def _geometry_bbox(geometry):
    t = geometry["type"]
    rings = geometry["coordinates"] if t == "Polygon" else \
            [r for poly in geometry["coordinates"] for r in poly]
    coords = [c for ring in rings for c in ring]
    return (min(c[0] for c in coords), min(c[1] for c in coords),
            max(c[0] for c in coords), max(c[1] for c in coords))

def _aoi_geometry(geojson):
    t = geojson["type"]
    if t == "Feature":
        return geojson["geometry"]
    if t == "FeatureCollection":
        feats = geojson["features"]
        if len(feats) == 1:
            return feats[0]["geometry"]
        polys = []
        for f in feats:
            g = f["geometry"]
            if g["type"] == "Polygon":
                polys.append(g["coordinates"])
            elif g["type"] == "MultiPolygon":
                polys.extend(g["coordinates"])
        return {"type": "MultiPolygon", "coordinates": polys}
    if t in ("Polygon", "MultiPolygon"):
        return geojson
    raise ValueError(f"Cannot extract polygon geometry from type: {t}")

# ── Core mesh generation ────────────────────────────────────────────────────

def _cell_int_to_hex(cell_id) -> str:
    """Convert any pya5 integer cell ID to zero-padded 16-char hex string."""
    return f"{int(cell_id) & 0xFFFFFFFFFFFFFFFF:016x}"

def _build_adjacency_shared_vertices(
        cell_ints: list, boundaries: list, precision: int = 7
) -> dict:
    """
    Build exact edge-sharing adjacency from cell boundary vertices.

    Two cells are edge-sharing neighbours iff their boundaries share
    exactly 2 vertices (the two endpoints of the shared edge).
    Uses a vertex -> cell_index index for O(n) performance.

    Returns: dict mapping hex_id -> [list of neighbour hex_ids]
    """
    from collections import defaultdict
    hex_ids = [_cell_int_to_hex(c) for c in cell_ints]

    # Build rounded-vertex -> list-of-cell-indices index
    vertex_to_cells = defaultdict(list)
    for i, bnd in enumerate(boundaries):
        # Exclude closing vertex (duplicate of first)
        verts = bnd[:-1] if (len(bnd) > 1 and bnd[0] == bnd[-1]) else bnd
        for v in verts:
            key = (round(float(v[0]), precision), round(float(v[1]), precision))
            vertex_to_cells[key].append(i)

    # For each cell, count shared vertices with every other cell
    adj = {h: [] for h in hex_ids}
    for i, bnd in enumerate(boundaries):
        verts = bnd[:-1] if (len(bnd) > 1 and bnd[0] == bnd[-1]) else bnd
        shared_count = defaultdict(int)
        for v in verts:
            key = (round(float(v[0]), precision), round(float(v[1]), precision))
            for j in vertex_to_cells[key]:
                if j != i:
                    shared_count[j] += 1
        # Edge-sharing neighbours share exactly 2 vertices
        adj[hex_ids[i]] = [hex_ids[j] for j, cnt in shared_count.items() if cnt == 2]

    return adj


def generate_mesh(geojson_path: str, resolution: int) -> List[dict]:
    """
    Generate A5 pentagon mesh cells covering the AOI with adjacency.

    Cell generation — two-pass approach:
      Pass 1: fill_polygon+uncompact (if available) or sample-grid with
              buffered AOI, producing an initial seed cell set.
      Pass 2: grid_disk(cell,1) expansion — iteratively add neighbours
              whose polygon intersects the AOI (shapely.intersects /
              ST_Intersects equivalent). Candidates at wrong resolution
              (pya5 compaction artefacts) are filtered by get_resolution.
              Repeat until convergence.

    Adjacency — shared-vertex detection (NOT grid_disk):
      Two cells are edge-sharing neighbours iff they share exactly 2
      boundary vertices. This is geometrically exact and avoids pya5
      grid_disk compaction artefacts which cause some cells to return
      fewer than 5 neighbours. The adjacency is stored as a "neighbours"
      column (list of hex ID strings) in the output parquet, eliminating
      the need for grid_disk calls during Julia model initialisation.
    """
    with open(geojson_path, "r", encoding="utf-8") as f:
        geojson = json.load(f)

    geometry = _aoi_geometry(geojson)

    # ── Build Shapely AOI for ST_Intersects test ──────────────────────────
    try:
        import shapely as _shapely
        from shapely.geometry import shape as _shape
        aoi_shp = _shapely.from_geojson(json.dumps(geometry))
    except Exception:
        from shapely.geometry import shape as _shape
        aoi_shp = _shape(geometry)

    def _intersects_aoi(bnd: list) -> bool:
        try:
            from shapely.geometry import Polygon as _Poly
            poly = _Poly([(v[0], v[1]) for v in bnd])
            return bool(aoi_shp.intersects(poly))
        except Exception:
            return True  # conservative fallback: include the cell

    # ── Approximate cell width for buffer distance ────────────────────────
    import math
    cell_deg = 90.0 / (2 ** (resolution * 1.16))
    buf      = cell_deg * 1.5

    min_lon, min_lat, max_lon, max_lat = _geometry_bbox(geometry)

    # ── Pass 1: seed cell set ─────────────────────────────────────────────
    # pya5 1.x: polygon_to_cells (native Rust) with "overlapping" containment,
    # i.e. every cell whose polygon overlaps the AOI — the same membership
    # rule as Pass 2's shapely test. pya5 0.x: fill_polygon + uncompact.
    # Pass 2 below then makes the final set identical for both versions.
    try:
        if A5_MAJOR >= 1:
            from a5 import polygon_to_cells
            polys = ([geometry["coordinates"]] if geometry["type"] == "Polygon"
                     else geometry["coordinates"])
            compact_cells = []
            for poly in polys:
                rings = [[(float(p[0]), float(p[1])) for p in ring] for ring in poly]
                compact_cells += polygon_to_cells(rings, resolution,
                                                  {"containment": "overlapping"})
            method = "polygon_to_cells"
        else:
            from a5 import geometry as a5_geometry
            geojson_coords = _geojson_to_coord_list(geometry)
            compact_cells  = a5_geometry.fill_polygon(geojson_coords, resolution)
            method = "fill_polygon"
        cell_set = set(int(c) & _U64 for c in _uncompact_to(compact_cells, resolution))
        print(json.dumps({"status": "info", "message": f"{method} + uncompact: {len(cell_set)} seed cells"}), flush=True)
    except Exception:
        # Sample-grid fallback using buffered bbox
        compact_cells = _sample_grid_coverage_bbox(
            min_lon - buf, min_lat - buf, max_lon + buf, max_lat + buf,
            geometry, resolution)
        try:
            cell_set = set(int(c) & _U64 for c in _uncompact_to(compact_cells, resolution))
        except Exception:
            cell_set = set(int(c) & _U64 for c in compact_cells)

    # ── Pass 2: grid_disk expansion + ST_Intersects filter ────────────────
    try:
        from a5 import get_resolution as _a5_get_res
        rounds = 0
        while True:
            candidates = set()
            for c in cell_set:
                try:
                    for nb in _grid_disk_ring1(c):
                        nb_id = int(nb) & 0xFFFFFFFFFFFFFFFF
                        if nb_id != c and nb_id not in cell_set:
                            candidates.add(nb_id)
                except Exception:
                    pass

            new_cells = set()
            for cid in candidates:
                try:
                    if int(_a5_get_res(cid)) != resolution:
                        continue  # wrong resolution — compaction artefact
                    bnd = cell_to_boundary(cid)
                    bnd_norm = [[_wrap_lon(v[0]), v[1]] for v in bnd]
                    if _intersects_aoi(bnd_norm):
                        new_cells.add(cid)
                except Exception:
                    pass

            if not new_cells:
                break
            cell_set |= new_cells
            rounds += 1

        # Final filter: remove any cell whose polygon doesn't intersect AOI
        cell_set = {c for c in cell_set
                    if _intersects_aoi([[_wrap_lon(v[0]), v[1]]
                                        for v in cell_to_boundary(c)])}
    except ImportError:
        pass  # grid_disk unavailable — use seed cells only

    # ── Phase 2: fetch boundaries and centres for all cells ───────────────
    cell_ids   = list(cell_set)
    hex_ids    = [_cell_int_to_hex(c) for c in cell_ids]
    centres    = [cell_to_lonlat(c)   for c in cell_ids]
    boundaries = [cell_to_boundary(c) for c in cell_ids]

    norm_boundaries = _norm_coords_np(boundaries)
    norm_lon = [_wrap_lon(c[0]) for c in centres]
    norm_lat = [max(-90.0, min(90.0, c[1])) for c in centres]

    # ── Phase 3: shared-vertex adjacency ─────────────────────────────────
    adj = _build_adjacency_shared_vertices(cell_ids, norm_boundaries)

    # ── Phase 4: cell area in m² ─────────────────────────────────────────
    # Computed from boundary geometry using the shoelace formula on an
    # equirectangular projection centred on each cell's centroid.
    # Accurate to ~0.1% for typical A5 cell sizes (matches Julia _polygon_area_m2).
    import math as _math
    _EARTH_R = 6_371_000.0

    def _polygon_area_m2(boundary):
        n = len(boundary)
        if n < 3:
            return 0.0
        lat0 = sum(v[1] for v in boundary) / n
        cos_lat = _math.cos(_math.radians(lat0))
        area = 0.0
        j = n - 1
        for i in range(n):
            xi = _math.radians(boundary[i][0]) * _EARTH_R * cos_lat
            yi = _math.radians(boundary[i][1]) * _EARTH_R
            xj = _math.radians(boundary[j][0]) * _EARTH_R * cos_lat
            yj = _math.radians(boundary[j][1]) * _EARTH_R
            area += (xj + xi) * (yj - yi)
            j = i
        return abs(area) / 2.0

    cell_areas = [_polygon_area_m2(norm_boundaries[i]) for i in range(len(cell_ids))]

    return [
        {
            "cell_id":      hex_ids[i],
            "resolution":   resolution,
            "center_lon":   norm_lon[i],
            "center_lat":   norm_lat[i],
            "boundary":     norm_boundaries[i],
            "neighbours":   adj[hex_ids[i]],
            "cell_area":     cell_areas[i],
        }
        for i in range(len(cell_ids))
    ]




def _geojson_to_coord_list(geometry: dict):
    """
    Convert a GeoJSON geometry to the coordinate format expected by
    a5.geometry.fill_polygon — a list of [lon, lat] pairs forming the
    outer ring of the polygon.
    """
    t = geometry["type"]
    if t == "Polygon":
        return geometry["coordinates"][0]
    elif t == "MultiPolygon":
        # Use the largest polygon by vertex count
        return max(geometry["coordinates"], key=lambda p: len(p[0]))[0]
    raise ValueError(f"Unsupported geometry type for fill_polygon: {t}")


def _sample_grid_coverage_bbox(min_lon, min_lat, max_lon, max_lat,
                               geometry: dict, resolution: int) -> list:
    """
    Sample-grid coverage over an explicit bounding box (may be buffered).
    Uses geometry PIP to keep only cells whose seed point is inside the AOI.
    Returns a list of raw cell IDs (ints).
    """
    approx_cell_deg = max(0.0001, 90.0 / (2 ** (resolution * 1.16)))
    sample_step     = approx_cell_deg * 0.45

    sample_lons, sample_lats = [], []
    lat = min_lat
    while lat <= max_lat + sample_step:
        lon = min_lon
        while lon <= max_lon + sample_step:
            sample_lons.append(max(-179.9, min(lon, 179.9)))
            sample_lats.append(min(lat, 89.9))
            lon += sample_step
        lat += sample_step

    inside_mask = _pip_batch(sample_lons, sample_lats, geometry)
    cell_ids = set()
    for lo, la, ok in zip(sample_lons, sample_lats, inside_mask):
        if ok:
            try:    cell_ids.add(lonlat_to_cell(lo, la, resolution))
            except TypeError: cell_ids.add(lonlat_to_cell([lo, la], resolution))
    return list(cell_ids)


def _sample_grid_coverage(geometry: dict, resolution: int) -> list:
    """
    Fallback coverage using sample-grid + lonlat_to_cell when fill_polygon
    is unavailable. Returns a list of raw cell IDs (ints).
    """
    min_lon, min_lat, max_lon, max_lat = _geometry_bbox(geometry)
    approx_cell_deg = max(0.0001, 90.0 / (2 ** (resolution * 1.16)))
    sample_step     = approx_cell_deg * 0.45

    sample_lons, sample_lats = [], []
    lat = min_lat
    while lat <= max_lat + sample_step:
        lon = min_lon
        while lon <= max_lon + sample_step:
            sample_lons.append(max(-179.9, min(lon, 179.9)))
            sample_lats.append(min(lat, 89.9))
            lon += sample_step
        lat += sample_step

    inside_mask = _pip_batch(sample_lons, sample_lats, geometry)
    cell_ids = set()
    for lo, la, ok in zip(sample_lons, sample_lats, inside_mask):
        if ok:
            cell_ids.add(lonlat_to_cell([lo, la], resolution))
    return list(cell_ids)


def mesh_to_geoparquet(cells: List[dict], output_path: str,
                       id_scheme: Optional[str] = None, **extra_md):
    """
    Write cells to GeoParquet using geopandas.

    `id_scheme` ("a5-v0", "a5-v1", "cartesian", "polygon", a DGGS family) is
    recorded in the schema metadata (see the module docstring); default: the
    installed pya5's scheme, which is right for meshes generated in this
    process. Re-saves of a loaded mesh must pass the mesh's own scheme, and
    its other metadata as `extra_md` (DGGS family, level, …).

    Geometry column built with shapely.polygons() vectorised C API when
    Shapely ≥ 2.0 is available — avoids per-object Python overhead for the
    Polygon() constructor loop.

    Static variable columns (elevation, etc.) are included if present on
    cell dicts. Any key beyond the base set is written as an extra column.
    Scalar values are written as Float64 columns; list/array values are
    written as Arrow list<float64> columns (supported by GeoParquet/Arrow).
    This allows SGS hypsometric curves and edge sills to be stored per-cell.
    """
    gpd, Polygon = _ensure_geopandas()
    import numpy as np

    boundaries = [c["boundary"] for c in cells]

    # Vectorised geometry construction (Shapely ≥ 2.0)
    # The vectorised path needs every ring to have the same vertex count (true
    # for A5 pentagons and Cartesian squares). WP3 fix (2026-10): it used to
    # pad shorter rings with (0, 0) vertices — a spike to the origin in every
    # cell of a mixed-valence mesh (Voronoi, imported polygons) — and to
    # overwrite an unclosed ring's last vertex. Ragged meshes now build each
    # polygon individually; shapely closes unclosed rings itself.
    try:
        import shapely
        if hasattr(shapely, "polygons") and len({len(b) for b in boundaries}) == 1:
            geometries = shapely.polygons(np.array(boundaries, dtype=np.float64))
        else:
            raise AttributeError
    except (AttributeError, Exception):
        geometries = [Polygon(b) for b in boundaries]

    # Base columns always present
    base_keys = {"cell_id", "resolution", "center_lon", "center_lat", "boundary"}
    data = {
        "cell_id":    [c["cell_id"]    for c in cells],
        "resolution": [c["resolution"] for c in cells],
        "center_lon": [c["center_lon"] for c in cells],
        "center_lat": [c["center_lat"] for c in cells],
    }

    # Extra columns: detect scalar vs list/array
    extra_keys = [k for k in cells[0].keys() if k not in base_keys] if cells else []
    for key in extra_keys:
        sample = cells[0].get(key)
        if isinstance(sample, (list, tuple)) or (
                hasattr(sample, '__len__') and not isinstance(sample, str)):
            # Detect string-list columns (e.g. neighbours) vs numeric lists.
            # `neighbours` is always one: the first cell may have none (a
            # cell cut off by dropped nodata pixels, 0.11.0).
            if key == "neighbours" or (sample and isinstance(sample[0], str)):
                # String list column — store as-is (Arrow: list<string>)
                data[key] = [list(c.get(key, [])) for c in cells]
            else:
                # Numeric list column — store as list<float64>
                data[key] = [
                    [float(x) if x is not None else float("nan")
                     for x in c.get(key, [])]
                    for c in cells
                ]
        else:
            # Scalar column
            data[key] = [c.get(key, float("nan")) for c in cells]

    gdf = gpd.GeoDataFrame(data, geometry=geometries, crs="EPSG:4326")
    gdf.to_parquet(output_path, index=False)
    write_id_scheme_metadata(output_path, id_scheme, **extra_md)


def mesh_to_geojson(cells: List[dict], output_path: str):
    # Base properties only (geometry file format; static vars go in parquet)
    features = [
        {
            "type": "Feature",
            "geometry": {"type": "Polygon", "coordinates": [c["boundary"]]},
            "properties": {
                "cell_id":    c["cell_id"],
                "resolution": c["resolution"],
                "center_lon": c["center_lon"],
                "center_lat": c["center_lat"],
            },
        }
        for c in cells
    ]
    fc = {
        "type":     "FeatureCollection",
        "features": features,
        "properties": {
            "resolution": cells[0]["resolution"] if cells else 0,
            "cell_count": len(cells),
            "a5_id_scheme": A5_ID_SCHEME,
        },
    }
    with open(output_path, "w", encoding="utf-8") as f:
        json.dump(fc, f)


# ── CLI dispatcher ──────────────────────────────────────────────────────────

def cmd_check():
    gpd_ok    = _try_import("geopandas")
    np_ok     = _try_import("numpy")
    shp_ok    = _try_import("shapely")
    shp_vec   = False
    gpd_loc   = None
    if gpd_ok:
        import geopandas as _g
        gpd_loc = getattr(_g, "__file__", None)
    if shp_ok:
        import shapely as _s
        shp_vec = hasattr(_s, "contains_xy")
    print(json.dumps({
        "status":             "ok",
        "python":             sys.executable,
        "pya5":               True,
        "pya5_version":       PYA5_VERSION,
        "a5_id_scheme":       A5_ID_SCHEME,
        "geopandas":          gpd_ok,
        "geopandas_location": gpd_loc,
        "numpy":              np_ok,
        "shapely":            shp_ok,
        "shapely_vectorised": shp_vec,
        "functions":          [n for n in dir(sys.modules["a5"]) if not n.startswith("_")],
    }), flush=True)


def cmd_mesh_for_aoi(geojson_path, resolution, output_path, fmt):
    cells = generate_mesh(geojson_path, int(resolution))
    if fmt == "geoparquet":
        mesh_to_geoparquet(cells, output_path)
    else:
        mesh_to_geojson(cells, output_path)
    print(json.dumps({
        "status":      "ok",
        "cell_count":  len(cells),
        "output":      output_path,
        "format":      fmt,
        "pip_backend":  "shapely_vectorised" if _shapely_vec else "python_raycasting",
        "geom_backend": "shapely_polygons_vectorised" if (_gpd_available and _shapely_vec) else "polygon_loop",
        "coverage":     ("polygon_to_cells" if A5_MAJOR >= 1 else "fill_polygon") + "+uncompact",
        "a5_id_scheme": A5_ID_SCHEME,
        "pya5_version": PYA5_VERSION,
    }), flush=True)


def main():
    args = sys.argv[1:]
    if not args:
        _fail("No command given. Usage: a5_bridge.py <command> [args...]")
    cmd = args[0]
    try:
        if cmd == "check":
            cmd_check()
        elif cmd == "mesh_for_aoi":
            if len(args) < 4:
                _fail("Usage: mesh_for_aoi <geojson_path> <resolution> <output_path> [geoparquet|geojson]")
            fmt = args[4] if len(args) > 4 else "geoparquet"
            cmd_mesh_for_aoi(args[1], args[2], args[3], fmt)
        else:
            _fail(f"Unknown command: {cmd}")
    except Exception as e:
        import traceback
        _fail(f"{e}\n{traceback.format_exc()}")


if __name__ == "__main__":
    main()
