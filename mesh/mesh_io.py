"""
mesh_io.py — columnar GeoParquet mesh I/O for FloodA5 (A5Grid.jl).

    python mesh_io.py read  <mesh.parquet> <dir>    columns → raw files in <dir>
    python mesh_io.py write <dir> <mesh.parquet>    raw files in <dir> → GeoParquet

The mesh crosses between Python and Julia as raw little-endian arrays (one
file per column) plus a small `manifest.json` (column names, sizes, the
file's `flooda5` metadata) — no per-cell Python objects, no JSON of cells.
The files are read and written by A5Grid.jl's `load_mesh_columns` and
`_save_mesh_geoparquet_columnar`.

read: the values are those geopandas gave the previous loader (A5Grid.jl's
`_load_from_geoparquet_legacy`, kept as the reference): scalar columns as
float64 (null → NaN, ±Inf kept), numeric list columns as an n × L float64
matrix (L = the longest list; missing entries and non-finite values NaN),
polygon exterior rings as coordinates and per-cell counts (read from the WKB
bytes for plain polygons, else by shapely; FLOODA5_MESH_IO_SHAPELY=1 forces
shapely, for the tests). Cell ids go to Julia at a fixed width (the longest
id, NUL-padded, with their lengths). Each neighbour id becomes the row of the
cell with that id (1-based, pyarrow's hash lookup `index_in`); an id that is
not a cell of the file is kept as text ("extras", negative index), so the
neighbour lists come back exactly as stored, slot for slot.

write: the reverse, as one pyarrow table written once, with the GeoParquet
`geo` metadata from geopandas and the `flooda5` metadata (ID scheme, pya5
version, the mesh's other metadata) in the same write.
"""
import json
import os
import sys

import numpy as np
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq

BASE_COLS = ("cell_id", "resolution", "center_lon", "center_lat", "geometry")
_CHUNK = 1 << 20


def _wr(out, name, a, dtype=np.float64):
    np.ascontiguousarray(a, dtype=dtype).tofile(os.path.join(out, name))


def _rd(d, name, dtype, count=-1):
    p = os.path.join(d, name)
    return np.fromfile(p, dtype=dtype, count=count)


def _is_list(t):
    return pa.types.is_list(t) or pa.types.is_large_list(t) or pa.types.is_fixed_size_list(t)


def _is_str(t):
    return pa.types.is_string(t) or pa.types.is_large_string(t)


def _as_text(col):
    """A column's values as a pyarrow large_string array, as the previous
    loader's `str(x)` gave them (None → "None"; integers in decimal)."""
    a = col.combine_chunks() if isinstance(col, pa.ChunkedArray) else col
    if _is_str(a.type):
        pass
    elif pa.types.is_integer(a.type):
        a = pc.cast(a, pa.string())
    else:
        a = pa.array([str(x) for x in a.to_pylist()], type=pa.string())
    if a.null_count:
        a = pc.fill_null(a, "None")
    return pc.cast(a, pa.large_string())


def _offsets_data(a):
    """offsets (n+1, int64, from 0) and data bytes of a large_string or
    large_binary array."""
    n = len(a)
    bufs = a.buffers()
    offs = np.frombuffer(bufs[1], dtype=np.int64)[a.offset:a.offset + n + 1]
    data = np.frombuffer(bufs[2], dtype=np.uint8) if bufs[2] is not None else np.zeros(0, np.uint8)
    data = data[offs[0]:offs[-1]]
    return offs - offs[0], data


def _fixed(offs, data):
    """The strings at a fixed width w (their longest), NUL-padded: an n × w
    uint8 array, and their byte lengths."""
    n = len(offs) - 1
    lens = np.diff(offs)
    w = max(int(lens.max()) if n else 0, 1)
    if n and (lens == w).all():                  # all the same length: the bytes as they are
        return data.reshape(n, w), lens
    out = np.zeros((n, w), np.uint8)
    ar = np.arange(w)
    for s in range(0, n, _CHUNK):                # chunked: bounded memory
        e = min(n, s + _CHUNK)
        mask = ar[None, :] < lens[s:e, None]
        src = offs[s:e, None] + ar[None, :]
        blk = out[s:e]
        blk[mask] = data[src[mask]]
    return out, lens


def _u32(data, at):
    """little-endian uint32 at byte offsets `at`"""
    b = data[at[:, None] + np.arange(4)].astype(np.uint32)
    return b[:, 0] | (b[:, 1] << 8) | (b[:, 2] << 16) | (b[:, 3] << 24)


def _wkb_rings(col, n):
    """Exterior rings of a WKB column of 2-D little-endian single-ring
    polygons, straight from the bytes (the doubles as stored, which is what
    shapely gives): (coords n_coords × 2, counts), or None for anything else
    (multipolygons, holes, Z, big-endian, nulls), which shapely then reads."""
    a = col.combine_chunks() if isinstance(col, pa.ChunkedArray) else col
    if n == 0 or a.null_count:
        return None
    offs, data = _offsets_data(pc.cast(a, pa.large_binary()))
    st = offs[:-1]
    if (np.diff(offs) < 13).any() or not (data[st] == 1).all():
        return None
    if not ((_u32(data, st + 1) == 3).all() and (_u32(data, st + 5) == 1).all()):
        return None
    counts = _u32(data, st + 9).astype(np.int64)
    if not (np.diff(offs) == 13 + 16 * counts).all():
        return None
    keep = np.ones(len(data), bool)              # drop the 13-byte headers
    hdr = np.arange(13)
    for s in range(0, n, _CHUNK):
        keep[(st[s:s + _CHUNK, None] + hdr[None, :]).ravel()] = False
    coords = data[keep].view("<f8").reshape(-1, 2)
    return coords, counts


def read(path, out):
    pf = pq.ParquetFile(path)
    md = pf.schema_arrow.metadata or {}
    raw_md = md.get(b"flooda5")
    mesh_meta = json.loads(raw_md.decode()) if raw_md else {}
    id_scheme = mesh_meta.get("a5_id_scheme")
    if b"geo" not in md:
        raise ValueError("Missing geo metadata in Parquet/Arrow schema: not a GeoParquet file")
    geo = json.loads(md[b"geo"].decode())
    gcol = geo.get("primary_column", "geometry")
    index_cols = set()                           # pandas index columns (not cells' data)
    if b"pandas" in md:
        try:
            index_cols = {c for c in json.loads(md[b"pandas"].decode()).get("index_columns", [])
                          if isinstance(c, str)}
        except Exception:
            index_cols = set()

    tbl = pf.read()
    n = tbl.num_rows

    # ── cell ids (fixed width), resolution, centres ─────────────────────────
    ids = _as_text(tbl.column("cell_id"))
    fw, id_len = _fixed(*_offsets_data(ids))
    _wr(out, "ids.bin", fw, np.uint8)
    _wr(out, "id_len.bin", id_len, np.int64)
    w = fw.shape[1]
    del fw
    _wr(out, "resolution.bin", pc.cast(tbl.column("resolution"), pa.int64()).to_numpy(zero_copy_only=False), np.int64)
    clon = pc.cast(tbl.column("center_lon"), pa.float64()).to_numpy(zero_copy_only=False)
    clat = pc.cast(tbl.column("center_lat"), pa.float64()).to_numpy(zero_copy_only=False)
    _wr(out, "center.bin", np.column_stack([clon, clat]))

    # ── exterior rings ──────────────────────────────────────────────────────
    gc = tbl.column(gcol)
    enc = str(geo.get("columns", {}).get(gcol, {}).get("encoding", "WKB")).upper()
    wkb = enc == "WKB" and (pa.types.is_binary(gc.type) or pa.types.is_large_binary(gc.type))
    rings = _wkb_rings(gc, n) if (wkb and os.environ.get("FLOODA5_MESH_IO_SHAPELY") != "1") else None
    if rings is None:
        import shapely
        if wkb:
            geoms = shapely.from_wkb(gc.to_numpy(zero_copy_only=False))
        else:   # GeoArrow encodings: let geopandas decode
            import geopandas as gpd
            geoms = gpd.read_parquet(path, columns=[gcol]).geometry.values
        coords, idx = shapely.get_coordinates(shapely.get_exterior_ring(geoms), return_index=True)
        rings = (coords, np.bincount(idx, minlength=n))
        del geoms, idx
    _wr(out, "coords.bin", rings[0])
    _wr(out, "counts.bin", rings[1], np.int64)
    n_coords = len(rings[0])
    del rings, gc
    tbl = tbl.drop_columns([gcol])

    # ── extra columns ───────────────────────────────────────────────────────
    # (types from the schema; the legacy loader looked at the first row)
    extra = [c for c in tbl.column_names if c not in BASE_COLS and c not in index_cols]
    scalar_cols, array_cols, array_lens, strlist_cols = [], [], [], []
    for c in extra:
        t = tbl.schema.field(c).type
        if _is_list(t):
            (strlist_cols if _is_str(t.value_type) else array_cols).append(c)
        else:
            scalar_cols.append(c)
    for k, c in enumerate(scalar_cols):
        v = pc.cast(tbl.column(c), pa.float64()).to_numpy(zero_copy_only=False)   # null → NaN
        _wr(out, "s%d.bin" % k, v)
    for k, c in enumerate(array_cols):
        a = tbl.column(c).combine_chunks()
        if pa.types.is_fixed_size_list(a.type):
            a = pc.cast(a, pa.list_(a.type.value_type))
        lens = pc.fill_null(pc.list_value_length(a), 0).to_numpy(zero_copy_only=False).astype(np.int64)
        L = int(lens.max()) if n else 0
        array_lens.append(L)
        if L == 0:
            continue
        vals = pc.cast(a.flatten(), pa.float64()).to_numpy(zero_copy_only=False)   # null → NaN
        parent = np.repeat(np.arange(n), lens)
        pos = np.arange(len(vals)) - (np.cumsum(lens) - lens)[parent]
        m = np.full((n, L), np.nan)
        m[parent, pos] = vals
        m[~np.isfinite(m)] = np.nan
        _wr(out, "a%d.bin" % k, m)
        del vals, parent, pos, m

    # ── neighbour lists → rows ──────────────────────────────────────────────
    has_nbrs = "neighbours" in strlist_cols
    n_extras = 0
    if has_nbrs:
        a = tbl.column("neighbours").combine_chunks()
        valid = a.is_valid().to_numpy(zero_copy_only=False)
        lens = pc.fill_null(pc.list_value_length(a), 0).to_numpy(zero_copy_only=False).astype(np.int64)
        _wr(out, "nb_count.bin", np.where(valid, lens, -1), np.int64)
        vals = _as_text(a.flatten())
        pos = pc.index_in(vals, value_set=ids)   # first row with that id, or null
        found = pos.is_valid().to_numpy(zero_copy_only=False)
        nbi = pc.fill_null(pos, -1).to_numpy(zero_copy_only=False).astype(np.int64) + 1
        if not found.all():                     # ids that are not cells: kept as text
            miss = pc.filter(vals, pa.array(~found))
            ex = pc.unique(miss)
            nbi[~found] = -(pc.index_in(miss, value_set=ex).to_numpy(zero_copy_only=False).astype(np.int64) + 1)
            n_extras = len(ex)
            exfw, exlen = _fixed(*_offsets_data(ex))
            _wr(out, "extras.bin", exfw, np.uint8)
            _wr(out, "extras_len.bin", exlen, np.int64)
            ew = exfw.shape[1]
        _wr(out, "nb_index.bin", nbi, np.int64)
        del vals, pos, nbi

    with open(os.path.join(out, "manifest.json"), "w") as f:
        json.dump({"n": n, "id_width": w,
                   "scalar_cols": scalar_cols, "array_cols": array_cols,
                   "array_lens": array_lens, "neighbours": has_nbrs,
                   "n_extras": n_extras, "extras_width": ew if n_extras else 0,
                   "n_coords": n_coords,
                   "id_scheme": id_scheme, "meta": mesh_meta}, f)


def _strings(d, stem, n):
    """large_string array from `<stem>_off.bin` (n+1 int64) and `<stem>_data.bin`."""
    offs = _rd(d, stem + "_off.bin", np.int64)
    data = _rd(d, stem + "_data.bin", np.uint8)
    assert len(offs) == n + 1
    a = pa.LargeStringArray.from_buffers(n, pa.py_buffer(offs), pa.py_buffer(data))
    a.validate(full=True)
    return a


def _narrow(a):
    """string (int32 offsets) when it fits, as pandas wrote before; else large_string."""
    return pc.cast(a, pa.string()) if a.nbytes < (1 << 31) - 1 else a


def _wkb_polygons(coords, counts):
    """2-D little-endian WKB polygons of one ring each, from the coordinates
    and the per-cell counts — the bytes shapely writes for them — as a
    chunked binary array; None unless every ring has ≥ 4 vertices and is
    closed (shapely would add the closing vertex)."""
    n = len(counts)
    if n == 0 or (counts < 4).any():
        return None
    ends = np.cumsum(counts)
    starts = ends - counts
    if not (coords[starts] == coords[ends - 1]).all():
        return None
    chunks = []
    for s in range(0, n, _CHUNK):
        e = min(n, s + _CHUNK)
        c = counts[s:e]
        size = 13 + 16 * c
        offs = np.zeros(e - s + 1, np.int64)
        np.cumsum(size, out=offs[1:])
        buf = np.empty(int(offs[-1]), np.uint8)
        hdr = np.zeros((e - s, 13), np.uint8)
        hdr[:, 0] = 1                                       # little-endian
        hdr[:, 1] = 3                                       # Polygon
        hdr[:, 5] = 1                                       # one ring
        hdr[:, 9:13] = c.astype("<u4").view(np.uint8).reshape(-1, 4)
        isdata = np.ones(len(buf), bool)
        hpos = (offs[:-1, None] + np.arange(13)[None, :]).ravel()
        isdata[hpos] = False
        buf[hpos] = hdr.ravel()
        buf[isdata] = coords[starts[s]:ends[e - 1]].astype("<f8").view(np.uint8).ravel()
        chunks.append(pa.Array.from_buffers(pa.binary(), e - s,
                                            [None, pa.py_buffer(offs.astype(np.int32)), pa.py_buffer(buf)]))
    return pa.chunked_array(chunks, type=pa.binary())


def write(d, path):
    import shapely
    with open(os.path.join(d, "manifest.json")) as f:
        man = json.load(f)
    n = int(man["n"])

    cols, names = [], []
    def add(name, arr):
        names.append(name); cols.append(arr)

    add("cell_id", pc.cast(_strings(d, "ids", n), pa.large_string()))
    add("resolution", pa.array(_rd(d, "resolution.bin", np.int64), type=pa.int64()))
    cen = _rd(d, "center.bin", np.float64).reshape(n, 2) if n else np.zeros((0, 2))
    add("center_lon", pa.array(cen[:, 0], from_pandas=True))
    add("center_lat", pa.array(cen[:, 1], from_pandas=True))
    for k, c in enumerate(man["scalar_cols"]):
        add(c, pa.array(_rd(d, "s%d.bin" % k, np.float64), from_pandas=True))
    for k, (c, L) in enumerate(zip(man["array_cols"], man["array_lens"])):
        v = _rd(d, "a%d.bin" % k, np.float64) if L > 0 else np.zeros(0)
        offs = np.arange(n + 1, dtype=np.int64) * L
        vals = pa.array(v, from_pandas=True)   # NaN → null, as pandas wrote the lists
        add(c, pa.LargeListArray.from_arrays(pa.array(offs), vals).cast(pa.list_(pa.float64())))
    if man["neighbours"]:
        cnt = _rd(d, "nb_count.bin", np.int64)
        offs = np.zeros(n + 1, np.int64); np.cumsum(cnt, out=offs[1:])
        vals = _narrow(_strings(d, "nb", int(offs[-1])))
        if offs[-1] < (1 << 31) - 1:
            arr = pa.ListArray.from_arrays(pa.array(offs.astype(np.int32)), vals)
        else:
            arr = pa.LargeListArray.from_arrays(pa.array(offs), vals)
        add("neighbours", arr)

    # geometry: WKB polygons, written from the rings' bytes when every ring is
    # closed (what shapely's polygons give, byte for byte); else by shapely,
    # which closes an unclosed ring (a5_bridge.mesh_to_geoparquet). The
    # GeoParquet metadata comes from geopandas (to_parquet's own code).
    import geopandas as gpd
    from geopandas.io.arrow import _geopandas_to_arrow   # what GeoDataFrame.to_parquet calls
    counts = _rd(d, "counts.bin", np.int64)
    coords = _rd(d, "coords.bin", np.float64).reshape(-1, 2)
    wkb = _wkb_polygons(coords, counts) if os.environ.get("FLOODA5_MESH_IO_SHAPELY") != "1" else None
    if wkb is not None:
        one = gpd.GeoDataFrame(geometry=gpd.GeoSeries(shapely.from_wkb([wkb.chunk(0)[0].as_py()]),
                                                      crs="EPSG:4326"))
        geo = json.loads(_geopandas_to_arrow(one, index=False).schema.metadata[b"geo"])
        geo["columns"]["geometry"]["bbox"] = [float(np.nanmin(coords[:, 0])), float(np.nanmin(coords[:, 1])),
                                              float(np.nanmax(coords[:, 0])), float(np.nanmax(coords[:, 1]))]
        geo_md = json.dumps(geo).encode("utf-8")   # as geopandas' _encode_metadata
        add("geometry", wkb)
        del coords
    else:
        if n and len(np.unique(counts)) == 1:
            polys = shapely.polygons(coords.reshape(n, int(counts[0]), 2))
        else:
            polys = shapely.polygons(shapely.linearrings(coords, indices=np.repeat(np.arange(n), counts)))
        del coords
        gdf = gpd.GeoDataFrame(geometry=gpd.GeoSeries(polys, crs="EPSG:4326"))
        gt = _geopandas_to_arrow(gdf, index=False)
        del gdf, polys
        add("geometry", gt.column("geometry"))
        geo_md = gt.schema.metadata[b"geo"]

    md = {b"geo": geo_md}
    try:   # pandas' own metadata, as DataFrame.to_parquet writes it (types from a few rows)
        head = pa.table(cols, names=names).slice(0, min(n, 16)).to_pandas()
        md[b"pandas"] = pa.Table.from_pandas(head, preserve_index=False).schema.metadata[b"pandas"]
    except Exception:
        pass
    from a5_bridge import PYA5_VERSION, A5_ID_SCHEME   # as a5_bridge.write_id_scheme_metadata
    info = {"a5_id_scheme": man["id_scheme"] or A5_ID_SCHEME, "pya5_version": PYA5_VERSION}
    info.update(man.get("meta") or {})
    md[b"flooda5"] = json.dumps(info).encode()
    table = pa.table(cols, names=names).replace_schema_metadata(md)
    pq.write_table(table, path, compression="snappy")


if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd == "read":
        read(sys.argv[2], sys.argv[3])
    elif cmd == "write":
        write(sys.argv[2], sys.argv[3])
    else:
        raise SystemExit("usage: mesh_io.py read|write ...")
    print("ok")
