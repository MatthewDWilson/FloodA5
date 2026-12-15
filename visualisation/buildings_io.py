"""
buildings_io.py — building footprints from a 3D tileset's GeoParquet companion
layer, for the globe viewers' flooded-buildings view (viewer_buildings.jl).

    python buildings_io.py <features.parquet> <out.json>

Reads the rows with feature_type == "building" (3DGeo-Tiles
`metadata/features.parquet`; FIELDS.md there), transforms their footprints
from the file's CRS (GeoParquet `geo` metadata; none = OGC:CRS84, as the
GeoParquet specification says) to longitude/latitude (WGS 84, PROJ's best
available operation, always_xy) and writes one JSON file:

    {"crs": "<source CRS>", "n": N,
     "feature_id": [...], "name": [...], "class": [...],      (strings, "" if null)
     "height_m": [...], "ground_elev_m": [...], "area_m2": [...],   (null → NaN as null)
     "ring_building": [...],   the building (0-based) of each exterior ring
     "ring_offsets": [...],    ring r's points are lon/lat[ring_offsets[r]:ring_offsets[r+1]]
     "lon": [...], "lat": [...],         ring points (degrees, 1e-7)
     "clon": [...], "clat": [...]}       a point inside each footprint (shapely point_on_surface)

Holes are left out (a courtyard counts as part of the building). Run with the
Python that has pyarrow, pyproj and shapely (Julia's Conda Python, as mesh_io.py).
"""
import json
import math
import sys

import pyarrow.compute as pc
import pyarrow.parquet as pq
import shapely
from pyproj import CRS, Transformer


def _num(v):
    return None if v is None or (isinstance(v, float) and not math.isfinite(v)) else float(v)


def read_buildings(path):
    pf = pq.ParquetFile(path)
    md = pf.schema_arrow.metadata or {}
    geo = json.loads(md.get(b"geo", b"{}") or b"{}")
    col = geo.get("primary_column", "geometry")
    crs = geo.get("columns", {}).get(col, {}).get("crs", "OGC:CRS84")
    src = CRS.from_user_input(crs) if crs is not None else CRS.from_user_input("OGC:CRS84")
    names = set(pf.schema_arrow.names)
    want = [c for c in ("feature_id", "feature_type", "name", "class", "height_m", "ground_elev_m", "area_m2")
            if c in names] + [col]
    t = pq.read_table(path, columns=want)
    if "feature_type" in names:
        t = t.filter(pc.equal(t["feature_type"], "building"))
    geoms = shapely.from_wkb(t[col].to_numpy(zero_copy_only=False))
    tr = Transformer.from_crs(src, CRS.from_epsg(4326), always_xy=True)

    def strs(c):
        return [s or "" for s in t[c].to_pylist()] if c in names else [""] * t.num_rows

    def nums(c):
        return [_num(v) for v in t[c].to_pylist()] if c in names else [None] * t.num_rows

    out = {"crs": src.to_string(), "n": t.num_rows,
           "feature_id": strs("feature_id"), "name": strs("name"), "class": strs("class"),
           "height_m": nums("height_m"), "ground_elev_m": nums("ground_elev_m"), "area_m2": nums("area_m2"),
           "ring_building": [], "ring_offsets": [0], "lon": [], "lat": [], "clon": [], "clat": []}
    for b, g in enumerate(geoms):
        parts = [] if g is None or g.is_empty else (list(g.geoms) if g.geom_type == "MultiPolygon" else [g])
        for p in parts:
            if p.geom_type != "Polygon":
                continue
            xs, ys = p.exterior.coords.xy
            lon, lat = tr.transform(list(xs), list(ys))
            out["lon"] += [round(v, 7) for v in lon]
            out["lat"] += [round(v, 7) for v in lat]
            out["ring_building"].append(b)
            out["ring_offsets"].append(len(out["lon"]))
        if g is None or g.is_empty:
            out["clon"].append(None); out["clat"].append(None)
        else:
            q = g.point_on_surface()
            x, y = tr.transform(q.x, q.y)
            out["clon"].append(round(x, 7)); out["clat"].append(round(y, 7))
    return out


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    with open(sys.argv[2], "w", encoding="utf-8") as f:
        json.dump(read_buildings(sys.argv[1]), f, separators=(",", ":"), allow_nan=False)
