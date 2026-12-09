"""
crs_ops.py
----------
One coordinate operation per CRS -> WGS 84 (FloodA5 0.13.0): the Python side
of mesh/CRSOps.jl, for the mesh tools that transform geometry themselves
(mesh_families.py ``import``).

PROJ (and so geopandas' ``to_crs``) chooses the operation *per point* by
area of use. Where a CRS's datum shifts to WGS 84 do not cover the whole
extent (EPSG:2169, LUREF: lat 49.44-50.19), points outside fall back to a
ballpark transformation with no datum shift, ~150 m away, and a mesh gets a
seam. Here PROJ's best available operation for the whole extent is chosen
once -- ``TransformerGroup(...).transformers[0]``, the operation FloodA5's
Julia side chooses too (test/test_crs_ops.jl, C4) -- and used for every
point. A warning says how far the extent reaches beyond its area of use.

    to_wgs84(gdf, mode="pinned") -> (gdf in EPSG:4326, record or None)

``mode="per-point"`` is ``gdf.to_crs(4326)``, the behaviour before 0.13.0.
The record (a dict: crs, crs_wkt, operation, pipeline, pipeline_inverse,
accuracy_m, area_of_use, chosen_for) goes into the mesh's ``crs_operations``
metadata (a JSON array, docs/DATA_FORMATS.md), which FloodModel.jl registers
when it loads the mesh.
"""

import warnings

import numpy as np

_KM_LAT = 110.57


def _km_lon(lat):
    return 111.32 * np.cos(np.radians(lat))


def lonlat_bounds(crs, bounds):
    """The lon/lat box (west, south, east, north) of a box in ``crs``."""
    from pyproj import Transformer
    t = Transformer.from_crs(crs, "EPSG:4326", always_xy=True)
    return tuple(t.transform_bounds(*bounds, densify_pts=21))


def _is_ballpark(t):
    return "ballpark" in t.description.lower()


def _uses_grid(t):
    p = t.to_proj4() or ""
    return "grid" in p or "deformation" in p


def best_transformer(crs, box):
    """PROJ's best available operation ``crs`` -> WGS 84 (x = easting/lon,
    y = northing/lat) for the lon/lat box ``box`` -- unless that is a ballpark
    (no datum shift) because the box lies wholly outside every datum shift's
    area of use: then the grid-free datum shift whose area is nearest the box,
    extrapolated (as mesh/CRSOps.jl)."""
    from pyproj.aoi import AreaOfInterest
    from pyproj.transformer import TransformerGroup
    tg = TransformerGroup(crs, "EPSG:4326", always_xy=True,
                          area_of_interest=AreaOfInterest(*box))
    if not tg.transformers:
        raise ValueError(f"no available coordinate operation {crs} -> WGS 84 "
                         f"(missing grids: {[str(t) for t in tg.unavailable_operations]})")
    t0 = tg.transformers[0]
    if not _is_ballpark(t0):
        return t0
    best, dbest = None, float("inf")
    for t in TransformerGroup(crs, "EPSG:4326", always_xy=True).transformers:
        if _is_ballpark(t) or _uses_grid(t):
            continue
        a = t.area_of_use
        area = [a.west, a.south, a.east, a.north] if a is not None else [-180.0, -90.0, 180.0, 90.0]
        d = max(beyond_km(area, box).values())
        if d < dbest:
            best, dbest = t, d
    return best if best is not None else t0


def beyond_km(area, box):
    """How far (km) the lon/lat box reaches beyond ``area``, per side."""
    lat = 0.5 * (box[1] + box[3])
    return {"west": max(0.0, area[0] - box[0]) * _km_lon(lat),
            "south": max(0.0, area[1] - box[1]) * _KM_LAT,
            "east": max(0.0, box[2] - area[2]) * _km_lon(lat),
            "north": max(0.0, box[3] - area[3]) * _KM_LAT}


def record(crs, t, box):
    """The ``crs_operations`` entry for transformer ``t`` (from ``best_transformer``)."""
    from pyproj import CRS
    c = CRS.from_user_input(crs)
    if c.is_compound:
        c = c.sub_crs_list[0]
    a = t.area_of_use
    area = [a.west, a.south, a.east, a.north] if a is not None else [-180.0, -90.0, 180.0, 90.0]
    acc = t.accuracy if t.accuracy is not None else -1.0
    return {"crs": c.name, "crs_wkt": c.to_wkt("WKT2_2019"), "operation": t.description,
            "pipeline": t.to_proj4(), "pipeline_inverse": "",   # "": the pipeline inverted
            "accuracy_m": float(acc), "area_of_use": area, "chosen_for": list(box)}


def to_wgs84(gdf, mode="pinned"):
    """``gdf`` in EPSG:4326 with one operation for every vertex (see the module
    docstring); returns (gdf, record), record None if nothing was transformed
    or ``mode == "per-point"``."""
    if mode not in ("pinned", "per-point"):
        raise ValueError(f"--crs-op must be pinned or per-point (got {mode!r})")
    if gdf.crs is None or gdf.crs.to_epsg() == 4326:
        return gdf, None
    if mode == "per-point":
        return gdf.to_crs(4326), None
    import shapely
    box = lonlat_bounds(gdf.crs, gdf.total_bounds)
    t = best_transformer(gdf.crs, box)
    rec = record(gdf.crs, t, box)
    d = beyond_km(rec["area_of_use"], box)
    worst = max(d.values())
    if worst > 0.05:
        sides = ", ".join(f"{v:.1f} km {k}" for k, v in d.items() if v > 0.05)
        acc = f"{rec['accuracy_m']} m" if rec["accuracy_m"] > 0 else "unknown"
        warnings.warn(
            f"Coordinate transformation {rec['crs']} -> WGS 84: the polygons reach beyond the area of "
            f"use of the operation chosen for them, \"{rec['operation']}\" (accuracy {acc} inside it), "
            f"by {sides}; it is extrapolated there (its error grows with the distance from that area). "
            f"--crs-op per-point instead switches to PROJ's fallback there (often a ballpark "
            f"transformation with no datum shift: ~100 m off for many datums).", stacklevel=2)

    def _xy(xy):
        x, y = t.transform(xy[:, 0], xy[:, 1])
        return np.column_stack([x, y])

    geoms = shapely.transform(np.asarray(gdf.geometry.values), _xy)
    out = gdf.set_geometry(list(geoms), crs="EPSG:4326")
    return out, rec
