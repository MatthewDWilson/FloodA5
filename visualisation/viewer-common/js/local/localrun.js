// localrun.js — the viewer's /api endpoints for a FloodA5 output file read in
// the browser (a local file: nothing is uploaded). The client-side twin of
// the server's replay path (visualisation/web_replay.jl +
// VisualisationServer.jl): the same responses, computed from the file
// through a `reader` (h5reader.js wraps h5wasm; the tests use a fixture).
// Keep the two in step — test/test_vis_local.jl compares them on a
// generated run. Pure (no DOM, no worker globals).
//
// Reader interface (synchronous; paths absolute, e.g. "/results/t"):
//   has(path) → bool               isDataset(path) → bool
//   keys(path) → [names]           attrs(path) → {name: value}
//   shape(path) → [dims]           read(path) → typed array | array | string | number
//   row(path, k) → frame k (0-based) of an (n_frames, n_cells) dataset
//   col(path, c) → column c of it (all frames)
//   slice(path, a, b) → elements a … b-1 (0-based) of a one-dimensional dataset
//
// Large files (0.10.2): the mesh is read in slices (never a whole polygon
// dataset at once) and encoded once, its buffer handed over with the first
// /api/mesh answer (not kept); cell ids and centres are read one at a time
// when asked for; frames are cached within a byte budget.

import {
  hazardParams, hazardKey, isDerived, HAZARD_NAMES, DERIVED_INPUTS, deriveHazard, STAT_VARS, runStatistics,
} from './hazardcalc.js';

export const PROTOCOL = 2;

/** The frame variables the viewer serves (web_replay.jl _WEB_REPLAY_VARS), in that order. */
export const WEB_VARS = ['water_depth', 'velocity', 'vel_u', 'vel_v', 'saturation'];
/**
 * web_replay.jl _NO_BED_ZERO: read as 0 on cells without a bed elevation (outside the domain;
 * until 0.20.0 the model rained on them), the per-cell statistics NaN there.
 */
export const NO_BED_ZERO = ['water_depth', 'velocity', 'vel_u', 'vel_v'];

/** /mesh datasets that are not per-cell variables (FloodA5Output._MESH_NOT_VARS). */
const MESH_NOT_VARS = ['cell_ids', 'polygon_offsets', 'polygon_lon', 'polygon_lat', 'neighbours', 'edge_cells', 'source'];

/**
 * /mesh variables that are no static layer (VisualisationServer.STATIC_SKIP):
 * the centres, the bed, the cells' geometry; also every `sgs_*` column.
 */
export const STATIC_SKIP = ['center_lons', 'center_lats', 'elevations', 'cell_area', 'cell_size_m', 'dem_registration'];

/** Julia's string order (by code point; the same as by code unit for such names). */
const byCodeUnits = (a, b) => (a < b ? -1 : a > b ? 1 : 0);

/** static_layer_names: per-cell /mesh variables without those that are no static layer, sorted. */
export const staticLayerNames = names =>
  names.map(String).filter(v => !STATIC_SKIP.includes(v) && !v.startsWith('sgs_')).sort(byCodeUnits);


const FRAME_CACHE = 48;          // frames × variables kept (as the server's cache_size)…
export const FRAME_CACHE_BYTES = 512 * 2 ** 20;     // …within this many bytes (the 2 most recent always kept)

/** Cells per slice when the mesh is read and encoded (their vertices: ~5 per cell, 8 B each per coordinate). */
const MESH_SLICE_CELLS = 1 << 18;
const LITTLE = new Uint8Array(new Uint16Array([1]).buffer)[0] === 1;

// ---------------------------------------------------------------------------
// Helpers
// ---------------------------------------------------------------------------

/** A Float32 value as the shortest decimal that reads back as the same Float32 (as JSON3 writes it). */
export function f32short(x) {
  if (!Number.isFinite(x)) return x;
  const f = Math.fround(x);
  for (let p = 1; p <= 9; p++) {
    const y = Number(f.toPrecision(p));
    if (Math.fround(y) === f) return y;
  }
  return f;
}

const fl = x => (Number.isFinite(x) ? x : null);              // JSON has no NaN
const fl32 = x => (Number.isFinite(x) ? f32short(x) : null);

/**
 * JSON as JSON3 writes it with allow_inf (bare NaN, Infinity, -Infinity),
 * non-finite numbers given as the strings run_record uses ("NaN", "Inf", "-Inf").
 */
export function parseJsonInf(text) {
  const s = String(text).replace(/"(?:[^"\\]|\\.)*"|-?Infinity|NaN/g,
    m => (m[0] === '"' ? m : m === 'NaN' ? '"NaN"' : m[0] === '-' ? '"-Inf"' : '"Inf"'));
  return JSON.parse(s);
}

/** Julia's round(Int, x) on 1 + num/den (ties to even), exactly. */
function roundRational(num, den) {
  let q = Math.floor(num / den);
  const r = num - q * den;
  if (2 * r > den || (2 * r === den && (1 + q) % 2 === 1)) q += 1;   // 1 + q + r/den, ties to the even integer
  return 1 + q;
}

/** Frame ids (1-based) of up to `m` frames spread evenly over n (Julia: unique(round.(Int, range(1, n; length = m)))). */
export function pickFrames(n, m) {
  if (n <= m) return Array.from({ length: n }, (_, i) => i + 1);
  const out = [];
  for (let j = 0; j < m; j++) {
    const k = m === 1 ? 1 : roundRational(j * (n - 1), m - 1);
    if (out[out.length - 1] !== k && !out.includes(k)) out.push(k);
  }
  return out;
}

/** q-quantile of sorted values, as the server's _sorted_quantile (NaN if empty). */
export function sortedQuantile(a, q) {
  if (!a.length) return NaN;
  const h = (a.length - 1) * q + 1;
  const lo = Math.floor(h), hi = Math.min(lo + 1, a.length);
  return a[lo - 1] + (h - lo) * (a[hi - 1] - a[lo - 1]);
}

/** _range_entry: a variable's /api/ranges entry from its sorted values. */
const rangeEntry = a => ({ p02: fl(sortedQuantile(a, 0.02)), p98: fl(sortedQuantile(a, 0.98)),
                           min: a.length ? fl(a[0]) : null, max: a.length ? fl(a[a.length - 1]) : null, n: a.length });

/** JSON-safe plain data as FO._plain: non-finite numbers → "Inf" / "-Inf" / "NaN". */
function plain(x) {
  if (typeof x === 'number') return Number.isFinite(x) ? x : Number.isNaN(x) ? 'NaN' : x > 0 ? 'Inf' : '-Inf';
  if (typeof x === 'bigint') return Number(x);
  if (Array.isArray(x) || ArrayBuffer.isView(x)) return Array.from(x, plain);
  if (x && typeof x === 'object') {
    const o = {};
    for (const [k, v] of Object.entries(x)) o[k] = plain(v);
    return o;
  }
  return x;
}

/** FO._json_safe: plain data with non-finite numbers null, integers as numbers. */
function jsonSafe(x) {
  if (typeof x === 'number') return Number.isFinite(x) ? x : null;
  if (typeof x === 'bigint') return Number(x);
  if (Array.isArray(x) || ArrayBuffer.isView(x)) return Array.from(x, jsonSafe);
  if (x && typeof x === 'object') {
    const o = {};
    for (const [k, v] of Object.entries(x)) o[k] = jsonSafe(v);
    return o;
  }
  return x;
}

/** FO._optnum: an option's number (a string as Julia's tryparse(Float64, …) reads it; none: NaN). */
function optNum(x) {
  if (x === null || x === undefined) return NaN;
  if (typeof x === 'number') return x;
  if (typeof x === 'bigint') return Number(x);
  if (typeof x === 'boolean') return x ? 1 : 0;
  const s = String(x).trim();
  if (/^[+-]?(inf|infinity)$/i.test(s)) return s[0] === '-' ? -Infinity : Infinity;
  if (/^[+-]?nan$/i.test(s)) return NaN;
  return s !== '' && /^[+-]?(\d+\.?\d*|\.\d+)([eE][+-]?\d+)?$/.test(s) ? Number(s) : NaN;
}

/** FO._DERIVED_NOTE (io/FloodA5Inputs.jl): what a record derived from the options holds. */
export const DERIVED_NOTE =
  'derived from the run\'s options: this file was written before /inputs existed (FloodA5 ≤ 0.19.0). ' +
  'It gives the points (--injection-point, --rainpoint, --inflow-point), their constant rates and uniform ' +
  'rainfall (--rainfall); not the hydrographs, .bci entries, time-varying or gridded rain values, the ' +
  'boundary sides or the volumes applied. Cells are the nearest cell centres to the points (as the model ' +
  'finds them, in the file\'s cell order).';

/** /inputs' groups as inputs_raw reads them (FO.INPUT_GROUPS and applied). */
const INPUT_GROUPS = ['sources', 'rainfall', 'boundaries', 'applied'];

/** FO._nearest_cell0: the nearest cell centre in plain degrees (0-based; −1 without a point or centres) —
 *  as the model found it when the files this is for were written (outputs without /inputs). */
function nearestCell0(lon, lat, clon, clat) {
  if (!(Number.isFinite(lon) && Number.isFinite(lat) && clon.length)) return -1;
  let best = 0, bd = Infinity;
  for (let i = 0; i < clon.length; i++) {
    const dx = clon[i] - lon, dy = clat[i] - lat, d = Math.sqrt(dx * dx + dy * dy);
    if (d < bd) { bd = d; best = i; }
  }
  return best;
}

/** Julia's splitext(basename(p))[1] (a leading dot is no extension). */
function stem(p) {
  const b = String(p).split(/[\\/]/).pop();
  const i = b.lastIndexOf('.');
  return i > 0 ? b.slice(0, i) : b;
}

const toF32 = a => (a instanceof Float32Array ? a : Float32Array.from(a));
const toNum = a => (ArrayBuffer.isView(a) && !(a instanceof BigInt64Array) && !(a instanceof BigUint64Array)
  ? a : Array.from(a, Number));

// ---------------------------------------------------------------------------
// Mesh (VisualisationServer.encode_mesh, depth_datum)
// ---------------------------------------------------------------------------

/**
 * The binary mesh (protocol 2, `/api/mesh`) from CSR polygons read in
 * slices: cell i's vertices are lon/lat[offsets[i] … offsets[i+1]); a
 * closing repeat of the first vertex is dropped. Byte-identical to the
 * server's encode_mesh. Two passes over the polygons (the origin, which
 * every offset is taken from, is the centre of all the vertices' box), each
 * `sliceCells` cells at a time, so a whole polygon dataset is never in memory.
 *   src = {n, offsets(a, b), lon(a, b), lat(a, b)}: elements a … b-1 of the
 *   CSR offsets (n + 1 of them) and of the vertex coordinates
 */
export function encodeMeshSliced(src, elevation, base, sliceCells = MESH_SLICE_CELLS) {
  const n = src.n;
  if (!(n > 0)) throw new Error('encode_mesh: empty mesh');
  if (elevation.length !== n || base.length !== n) throw new Error('encode_mesh: lengths differ');
  // the cells c0 … c1-1 with their vertices: (offsets relative to the slice's first vertex)
  const slices = function* () {
    for (let c0 = 0; c0 < n; c0 += sliceCells) {
      const c1 = Math.min(n, c0 + sliceCells), offs = src.offsets(c0, c1 + 1);
      const v0 = Number(offs[0]), v1 = Number(offs[c1 - c0]);
      yield { c0, c1, offs, v0, lon: src.lon(v0, v1), lat: src.lat(v0, v1) };
    }
  };
  const outOff = new Uint32Array(n + 1);              // the payload's offsets (closing repeats dropped)
  let nv = 0, loMin = Infinity, loMax = -Infinity, laMin = Infinity, laMax = -Infinity;
  for (const { c0, c1, offs, v0, lon, lat } of slices()) {
    for (let i = c0; i < c1; i++) {
      const a = Number(offs[i - c0]) - v0, b = Number(offs[i - c0 + 1]) - v0;
      let m = b - a;
      if (m > 1 && lon[a] === lon[b - 1] && lat[a] === lat[b - 1]) m -= 1;
      if (m < 3) throw new Error('encode_mesh: a cell has fewer than 3 vertices');
      nv += m; outOff[i + 1] = nv;
      for (let j = a; j < a + m; j++) {
        const x = lon[j], y = lat[j];
        if (x < loMin) loMin = x; if (x > loMax) loMax = x;
        if (y < laMin) laMin = y; if (y > laMax) laMax = y;
      }
    }
  }
  const olon = (loMin + loMax) / 2, olat = (laMin + laMax) / 2;
  const buf = new ArrayBuffer(32 + 4 * (n + 1) + 8 * nv + 8 * n);
  const dv = new DataView(buf);
  [70, 65, 53, 77].forEach((c, i) => dv.setUint8(i, c));               // "FA5M"
  dv.setUint32(4, 1, true); dv.setUint32(8, n, true); dv.setUint32(12, nv, true);
  dv.setFloat64(16, olon, true); dv.setFloat64(24, olat, true);
  const oOff = 32, oLon = oOff + 4 * (n + 1), oLat = oLon + 4 * nv, oElev = oLat + 4 * nv, oBase = oElev + 4 * n;
  if (LITTLE) {
    new Uint32Array(buf, oOff, n + 1).set(outOff);
    const dl = new Float32Array(buf, oLon, nv), da = new Float32Array(buf, oLat, nv);
    for (const { c0, c1, offs, v0, lon, lat } of slices()) {
      for (let i = c0; i < c1; i++) {
        const a = Number(offs[i - c0]) - v0;
        for (let j = a, o = outOff[i]; o < outOff[i + 1]; j++, o++) { dl[o] = lon[j] - olon; da[o] = lat[j] - olat; }
      }
    }
    const fe = new Float32Array(buf, oElev, n), fb = new Float32Array(buf, oBase, n);
    for (let i = 0; i < n; i++) { fe[i] = elevation[i]; fb[i] = base[i]; }
  } else {
    for (let i = 0; i <= n; i++) dv.setUint32(oOff + 4 * i, outOff[i], true);
    for (const { c0, c1, offs, v0, lon, lat } of slices()) {
      for (let i = c0; i < c1; i++) {
        const a = Number(offs[i - c0]) - v0;
        for (let j = a, o = outOff[i]; o < outOff[i + 1]; j++, o++) {
          dv.setFloat32(oLon + 4 * o, lon[j] - olon, true); dv.setFloat32(oLat + 4 * o, lat[j] - olat, true);
        }
      }
    }
    for (let i = 0; i < n; i++) { dv.setFloat32(oElev + 4 * i, elevation[i], true); dv.setFloat32(oBase + 4 * i, base[i], true); }
  }
  return buf;
}

/** encodeMeshSliced on CSR polygons in memory (arrays or typed arrays; offsets may be BigInt-free numbers). */
export function encodeMesh(offsets, plon, plat, elevation, base, sliceCells = MESH_SLICE_CELLS) {
  const part = a => (i, j) => (ArrayBuffer.isView(a) ? a.subarray(i, j) : a.slice(i, j));
  return encodeMeshSliced({ n: offsets.length - 1, offsets: part(offsets), lon: part(plon), lat: part(plat) },
                          elevation, base, sliceCells);
}

/** depth_datum: SGS depth is above sgs_z_min (where finite), the other models' above the cell elevation. */
export function depthDatum(flowModel, elevation, stat) {
  const z = String(flowModel) === 'sgs' ? stat.sgs_z_min : null;
  return Array.from(elevation, (e, i) => (z && Number.isFinite(z[i]) ? z[i] : e));
}

// ---------------------------------------------------------------------------
// The run
// ---------------------------------------------------------------------------

export class LocalRun {
  /**
   * @param reader  the file (see the header)
   * @param name    the file's name (label)
   * @param source  where it is (default: the name; a URL for a file on a web server)
   * @param viewer  the viewer page ("cesium" / "giro3d"), as the server's info
   */
  constructor(reader, { name = 'run.h5', viewer = 'cesium', source = null, cacheBytes = FRAME_CACHE_BYTES } = {}) {
    this.r = reader;
    this.name = name;
    this.source = source || name;       // where the file is (a URL for a file on a web server)
    this.viewer = viewer;
    const r = reader;
    if (!r.has('/results')) {
      if (r.has('/frames')) throw new Error(`${name} is a format-1 file (FloodA5 ≤ 0.3.x): it has no cell polygons — open it with web_replay.jl --mesh`);
      throw new Error(`${name} is not a FloodA5 output file`);
    }
    this.rootAttrs = r.attrs('/');
    this.formatVersion = Number(this.rootAttrs.format_version ?? 2);
    this.t = Array.from(r.read('/results/t'), Number);
    if (!this.t.length) throw new Error(`${name} has no frames yet`);
    const res = new Set(r.keys('/results'));
    this.vars = WEB_VARS.filter(v => res.has(v));
    if (!this.vars.includes('water_depth')) throw new Error(`${name} has no water_depth frames`);
    if (!r.has('/mesh/polygon_offsets')) throw new Error(`${name} has no cell polygons`);
    // the mesh (FA.mesh_geometry, format 2); ids and centres are read when asked for (cellId, centre)
    const n = this.nCells = r.shape('/mesh/cell_ids')[0];
    const elev = toNum(r.read('/mesh/elevations'));
    const runAttrs = r.has('/run') ? r.attrs('/run') : {};
    let fm = runAttrs.flow_model;
    if (fm === undefined && r.has('/run/options')) fm = parseJsonInf(r.read('/run/options')).flow_model;
    this.flowModel = fm === undefined ? '' : String(fm);
    // the date and time of t = 0 (--start-time, UTC), as stored (web_replay.jl: info start_time)
    this.startTime = typeof runAttrs.start_time === 'string' && runAttrs.start_time.length ? runAttrs.start_time : null;
    // the per-cell static variables depth_datum reads (only SGS's sgs_z_min)
    const stat = {};
    const z = '/mesh/sgs_z_min';
    if (this.flowModel === 'sgs' && r.isDataset(z)) {
      const sh = r.shape(z);
      if (sh.length === 1 && sh[0] === n) {
        const v = r.read(z);
        if (ArrayBuffer.isView(v) || (Array.isArray(v) && typeof v[0] === 'number')) stat.sgs_z_min = toNum(v);
      }
    }
    this.elevation = Float32Array.from(elev);
    const nobed = [];
    for (let i = 0; i < n; i++) if (Number.isNaN(this.elevation[i])) nobed.push(i);
    this.noBed = Int32Array.from(nobed);
    this.noBedSet = nobed.length ? new Set(nobed) : null;
    this.base = Float32Array.from(depthDatum(this.flowModel, elev, stat));
    this.meshBytes = this.encodeMesh();          // (checks the polygons now; handed over with the first /api/mesh)
    this.idScheme = r.attrs('/mesh').id_scheme ?? '';
    this.cache = new Map();
    this.cacheBytes = cacheBytes; this.cached = 0;
    this.stats = new Map();
    this.ranges = new Map();
    // the model's statistics over the run (/statistics, 0.8.13), when the file has them
    this.fileStats = null;
    if (r.has('/statistics')) {
      const st = {};
      for (const k of r.keys('/statistics')) {
        if (r.isDataset(`/statistics/${k}`)) st[k] = toF32(r.read(`/statistics/${k}`));
        if (st[k]?.length === n) for (const i of this.noBed) st[k][i] = NaN;
      }
      this.fileStats = { stats: st, attrs: r.attrs('/statistics') };
    }
    // static layers (Manning's n, the mesh's own columns): listed now, read when first asked for
    this.staticNames = staticLayerNames(this.meshVars());
    this.staticFields = new Map();
    this.staticRangeMap = new Map();
  }

  /** FO.mesh_vars: the per-cell numeric datasets of /mesh (one value per cell). */
  meshVars() {
    const r = this.r, n = this.nCells, out = [];
    if (!r.has('/mesh')) return out;
    for (const k of r.keys('/mesh')) {
      const p = `/mesh/${k}`;
      if (MESH_NOT_VARS.includes(k) || !r.isDataset(p)) continue;
      const sh = r.shape(p);
      if (sh.length !== 1 || sh[0] !== n) continue;
      const x = r.slice(p, 0, 1)[0];                      // (numbers, not text)
      if (typeof x === 'number' || typeof x === 'bigint') out.push(k);
    }
    return out.sort(byCodeUnits);
  }

  /** static_data: static layer `name` as Float32 (read once and kept), or null. */
  staticData(name) {
    if (!this.staticNames.includes(name)) return null;
    let v = this.staticFields.get(name);
    if (!v) {
      v = toF32(this.r.read(`/mesh/${name}`));
      if (v.length !== this.nCells) return null;
      this.staticFields.set(name, v);
    }
    return v;
  }

  /** static_value: layer `name` at cell i (0-based), from the field if kept, else read alone. */
  staticValue(name, i) {
    const v = this.staticFields.get(name);
    if (v) return v[i];
    return Math.fround(Number(this.r.slice(`/mesh/${name}`, i, i + 1)[0]));
  }

  /** static_ranges: each static layer's range over its finite values on every cell (computed once). */
  staticRanges(maxValues = 4_000_000) {
    const out = {};
    for (const name of this.staticNames) {
      let e = this.staticRangeMap.get(name);
      if (!e) {
        const v = this.staticData(name);
        if (!v) continue;
        const stride = Math.max(1, Math.ceil(v.length / maxValues)), list = [];
        for (let i = 0; i < v.length; i += stride) if (Number.isFinite(v[i])) list.push(v[i]);
        e = rangeEntry(Float32Array.from(list).sort());
        this.staticRangeMap.set(name, e);
      }
      out[name] = e;
    }
    return out;
  }

  /** The /api/mesh payload, encoded from the file's polygons read in slices. */
  encodeMesh() {
    const r = this.r, sl = p => (a, b) => toNum(r.slice(p, a, b));
    return encodeMeshSliced({ n: this.nCells, offsets: sl('/mesh/polygon_offsets'), lon: sl('/mesh/polygon_lon'),
                              lat: sl('/mesh/polygon_lat') }, this.elevation, this.base);
  }

  /** The payload for /api/mesh: the one encoded at opening, given away (then encoded again if asked again). */
  takeMesh() {
    const b = this.meshBytes || this.encodeMesh();
    this.meshBytes = null;
    return b;
  }

  /** Cell i's id (0-based; read from the file). */
  cellId(i) { return String(this.r.slice('/mesh/cell_ids', i, i + 1)[0]); }

  /** Cell i's centre [lon, lat] as the file has it. */
  centre(i) {
    return [toNum(this.r.slice('/mesh/center_lons', i, i + 1))[0], toNum(this.r.slice('/mesh/center_lats', i, i + 1))[0]];
  }

  /** file_stat: a statistic from the file when it answers the request (see VisualisationServer.file_stat). */
  fileStat(name, p) {
    const fs = this.fileStats;
    const v = fs?.stats[name];
    if (!v || v.length !== this.nCells) return null;
    if ((name === 'time_first_flooded' || name === 'flood_duration') && Number(fs.attrs.flood_depth) !== p.flood_depth) return null;
    return v;
  }

  get nFrames() { return this.t.length; }
  get hasDerived() { return DERIVED_INPUTS.every(v => this.vars.includes(v)); }
  derivedNames() { return this.hasDerived ? HAZARD_NAMES.slice() : []; }
  statNames() {
    return this.hasDerived ? STAT_VARS.slice()
      : this.vars.includes('water_depth') ? ['max_water_depth', 'time_max_water_depth', 'time_first_flooded', 'flood_duration'] : [];
  }

  /** Frame `id` (1-based) of frame variable `v` as Float32 (cached), or null. */
  read(id, v) {
    if (!(id >= 1 && id <= this.t.length) || !this.vars.includes(v)) return null;
    const key = `${id}/${v}`;
    let a = this.cache.get(key);
    if (a) { this.cache.delete(key); this.cache.set(key, a); return a; }
    a = this.row(id - 1, v);
    this.cache.set(key, a); this.cached += a.byteLength;
    while (this.cache.size > FRAME_CACHE || (this.cached > this.cacheBytes && this.cache.size > 2)) {
      const k = this.cache.keys().next().value;
      this.cached -= this.cache.get(k).byteLength;
      this.cache.delete(k);
    }
    return a;
  }

  /** Frame k (0-based) of variable v as read, cells without a bed at 0 for NO_BED_ZERO. */
  row(k, v) {
    const a = toF32(this.r.row(`/results/${v}`, k));
    if (this.noBed.length && NO_BED_ZERO.includes(v)) for (const i of this.noBed) a[i] = 0;
    return a;
  }

  /** _frame_data: a frame variable or a hazard variable, Float32, or null. */
  frameData(id, v, p) {
    if (isDerived(v)) {
      const d = this.read(id, 'water_depth'), u = this.read(id, 'velocity');
      return d && u ? deriveHazard(v, d, u, p) : null;
    }
    return this.read(id, v);
  }

  /** series_data: one cell's (0-based) values over the frames, Float32, or null. */
  series(cell, v, p) {
    if (isDerived(v)) {
      const d = this.series(cell, 'water_depth', p), u = this.series(cell, 'velocity', p);
      return d && u ? deriveHazard(v, d, u, p) : null;
    }
    if (!this.vars.includes(v)) return null;
    const s = toF32(this.r.col(`/results/${v}`, cell));
    return this.noBedSet?.has(cell) && NO_BED_ZERO.includes(v) ? s.fill(0) : s;
  }

  info() {
    return {
      label: this.name, flow_model: this.flowModel, source: this.source, id_scheme: this.idScheme,
      flooda5_version: String(this.rootAttrs.flooda5_version ?? ''), viewer: this.viewer,
      protocol: PROTOCOL, mode: 'replay', complete: true, frames: this.t.length, vars: this.vars.slice(),
      derived: this.derivedNames(), stats: this.statNames(), static: this.staticNames.slice(),
      buildings: [],                    // (a local 3D tileset's buildings need the server)
      osm_buildings: null,              // (so do OpenStreetMap buildings: /api/osm-buildings below)
      mesh_ready: true, n_cells: this.nCells,
      local: true, ...(this.startTime ? { start_time: this.startTime } : {}),
      ...(this.noBed.length ? { no_bed_cells: this.noBed.length } : {}),
    };
  }

  frameList() {
    return { complete: true, frames: this.t.map((t, i) => ({ id: i + 1, t })) };
  }

  /** run_ranges (replay): 2nd/98th percentiles over wet cells of up to 24 frames. */
  runRanges(wet = 0.05, p = hazardParams({}), { maxFrames = 24, maxValues = 4_000_000 } = {}) {
    const key = `${wet}|${hazardKey(p)}`;
    if (this.ranges.has(key)) return this.ranges.get(key);
    const n = this.t.length, nc = this.nCells;
    const picks = pickFrames(n, maxFrames);
    const names = this.vars, derived = this.derivedNames();
    const vals = {};
    for (const v of [...names, ...derived, 'level']) vals[v] = [];
    const stride = Math.max(1, Math.ceil(nc * Math.max(picks.length, 1) / maxValues));
    const base = this.base;
    for (const k of picks) {
      const d = this.read(k, 'water_depth');
      if (!d) continue;
      const idx = [];
      for (let i = 0; i < Math.min(d.length, nc); i += stride) if (d[i] >= wet) idx.push(i);
      let vel = null;
      for (const v of names) {
        const x = v === 'water_depth' ? d : this.read(k, v);
        if (v === 'velocity') vel = x;
        if (x) for (const i of idx) if (Number.isFinite(x[i])) vals[v].push(x[i]);
      }
      if (derived.length && vel) {
        const dw = Float32Array.from(idx, i => d[i]), vw = Float32Array.from(idx, i => vel[i]);
        for (const v of derived) for (const y of deriveHazard(v, dw, vw, p)) if (Number.isFinite(y)) vals[v].push(y);
      }
      for (const i of idx) { const y = Math.fround(base[i] + d[i]); if (Number.isFinite(y)) vals.level.push(y); }
    }
    const out = {};
    for (const [v, list] of Object.entries(vals)) out[v] = rangeEntry(Float32Array.from(list).sort());
    Object.assign(out, this.staticRanges(maxValues));       // (static layers: every cell, no wet threshold)
    const r = { wet, frames: picks.length, of: n, complete: true, vars: out };
    this.ranges.set(key, r);
    return r;
  }

  /** run_stats: statistics over every frame (cached per parameter set). */
  runStats(p) {
    const key = hazardKey(p);
    if (this.stats.has(key)) return this.stats.get(key);
    const hv = this.vars.includes('velocity');
    // read each frame once, bypassing the cache (a run can be longer than it)
    const rd = (k, v) => this.row(k, v);
    const st = runStatistics(this.t, k => [rd(k, 'water_depth'), hv ? rd(k, 'velocity') : null], this.nCells, p);
    if (this.stats.size >= 4) this.stats.clear();
    this.stats.set(key, st);
    return st;
  }

  cell(i, q) {
    if (!(Number.isInteger(i) && i >= 0 && i < this.nCells)) return null;
    const vals = {};
    for (const v of this.staticNames) vals[v] = fl32(this.staticValue(v, i));
    const fid = parseIntStrict(q.frame);
    if (fid !== null) {
      for (const v of this.vars) {
        const d = this.read(fid, v);
        if (d) vals[v] = fl32(d[i]);
      }
      const p = hazardParams(q);
      for (const v of this.derivedNames()) {
        const d = this.read(fid, 'water_depth'), u = this.read(fid, 'velocity');
        if (d && u) vals[v] = fl32(deriveHazard(v, d.subarray(i, i + 1), u.subarray(i, i + 1), p)[0]);
      }
    }
    const [lon, lat] = this.centre(i);
    return { index: i, id: this.cellId(i), lon, lat, elevation: fl32(this.elevation[i]),
             base: fl32(this.base[i]), frame: fid, values: vals };
  }

  /**
   * FO.inputs_json(f): /inputs as plain data (every group's attributes and
   * datasets; applied.sources_m3 one array per frame; non-finite numbers
   * null); a file written before /inputs: what its options give (derived).
   */
  inputs() {
    const r = this.r;
    if (this.formatVersion < 2) return { available: false, derived: false, note: 'a format-1 file (FloodA5 ≤ 0.3.x): no inputs record' };
    if (!r.has('/inputs')) return this.inputsDerived();
    const out = { available: true, derived: false, note: '', attrs: jsonSafe(r.attrs('/inputs')) };
    for (const name of INPUT_GROUPS) {
      const p = `/inputs/${name}`;
      if (!r.has(p)) continue;
      const g = { attrs: jsonSafe(r.attrs(p)) };
      for (const k of r.keys(p)) {
        const q = `${p}/${k}`;
        if (r.isDataset(q)) g[k] = this.inputSet(q);
      }
      out[name] = g;
    }
    return out;
  }

  /** One /inputs dataset as JSON: a vector as an array, an (n_frames, n) matrix as one array per frame. */
  inputSet(q) {
    const r = this.r, sh = r.shape(q);
    if (!sh.length) return jsonSafe(r.read(q));
    if (sh.length === 2) {
      const [nf, n] = sh;
      if (!nf) return [];
      if (!n) return Array.from({ length: nf }, () => []);
      const d = r.read(q);
      return Array.from({ length: nf }, (_, k) => jsonSafe(Array.from(d.slice(k * n, (k + 1) * n))));
    }
    if (sh.some(x => x === 0)) return [];
    return jsonSafe(Array.from(r.read(q)));
  }

  /** FO._inputs_derived: the points, constant rates and uniform rain the run's options give. */
  inputsDerived() {
    const r = this.r;
    const opts = r.has('/run/options') ? parseJsonInf(r.read('/run/options')) : {};
    const opt = k => opts[k] ?? null;
    const clon = r.has('/mesh/center_lons') ? Array.from(r.read('/mesh/center_lons'), Number) : [];
    const clat = r.has('/mesh/center_lats') ? Array.from(r.read('/mesh/center_lats'), Number) : [];
    const area = r.has('/mesh/cell_area') ? Array.from(r.read('/mesh/cell_area'), Number) : [];
    const S = { kind: [], origin: [], label: [], cell: [], cell_id: [], lon: [], lat: [], width_m: [], interp: [] };
    const offs = [0], st = [], sq = [];
    const add = (kind, origin, label, lon, lat, interp, t, q) => {
      const c = nearestCell0(lon, lat, clon, clat);
      S.kind.push(kind); S.origin.push(origin);
      S.label.push(label === null ? (c >= 0 ? `${kind} @ ${this.cellId(c)}` : kind) : label);
      S.cell.push(c); S.cell_id.push(c >= 0 ? this.cellId(c) : '');
      S.lon.push(lon); S.lat.push(lat); S.width_m.push(NaN); S.interp.push(interp);
      st.push(...t); sq.push(...q); offs.push(st.length);
    };
    for (const p of opt('injection_points') || []) {
      const lon = optNum(p[0]), lat = optNum(p[1]), q = optNum(p[2]);
      const c = nearestCell0(lon, lat, clon, clat);
      add('injection', 'injection-point', c >= 0 ? `injection @ ${this.cellId(c)}` : null, lon, lat, 'constant', [0], [q]);
    }
    for (const p of opt('rainpoints') || []) {
      const lon = optNum(p[0]), lat = optNum(p[1]), mmh = optNum(p[2]);
      const c = nearestCell0(lon, lat, clon, clat);
      const q = c >= 0 && area.length ? (mmh / 3600000) * area[c] : NaN;
      add('rain_point', 'rainpoint', c >= 0 ? `rainpoint @ ${this.cellId(c)}` : null, lon, lat, 'constant', [0], [q]);
    }
    const projected = opt('bc_epsg') !== null;
    for (const p of opt('inflow_points') || []) {
      let lat = optNum(p[0]), lon = optNum(p[1]);
      if (projected) { lat = NaN; lon = NaN; }            // (projected coordinates: not converted here)
      const label = p.length >= 4 ? String(p[3]) : stem(p[2]);
      add('inflow', 'inflow-point', label, lon, lat, 'linear', [], []);
    }
    const sources = { ...S, series_offsets: offs, series_t: st, series_q: sq,
                      attrs: { n: offs.length - 1,
                               note: `${projected ? '--bc-epsg: the inflow points\' coordinates are projected and not converted here; ' : ''}hydrograph series not available` } };
    let rate = optNum(opt('rainfall_rate_m_per_s'));
    if (!Number.isFinite(rate)) rate = 0;
    const aTot = area.length ? area.reduce((s, x) => (Number.isFinite(x) ? s + x : s), 0) : NaN;
    const kind = opt('rainfall_grid') !== null ? 'grid' : opt('rainfall_series') !== null ? 'series' : rate > 0 ? 'constant' : 'none';
    const rain = {
      attrs: { kind, constant_rate_m_s: rate, area_m2: aTot,
               interp: kind === 'constant' ? 'constant' : opt('rainfall_interp') ?? '',
               path: opt('rainfall_grid') ?? opt('rainfall_series') ?? '' },
      t: kind === 'constant' ? [0] : [], rate_m_s: kind === 'constant' ? [rate] : [],
      volume_rate_m3_s: kind === 'constant' ? [rate * aTot] : [],
    };
    if (kind === 'series' || kind === 'grid') rain.attrs.note = 'the rain\'s values are not available (derived)';
    return jsonSafe({ available: true, derived: true, note: DERIVED_NOTE,
                      attrs: { layout_version: 0, manning_n: r.has('/mesh/manning_n') ? '/mesh/manning_n' : '' },
                      sources, rainfall: rain });
  }

  /** FO.run_record(f) plus the file and label (web_replay.jl). */
  runRecord() {
    const r = this.r;
    const info = { format_version: this.formatVersion };
    Object.assign(info, this.rootAttrs);
    if (r.has('/run')) {
      Object.assign(info, r.attrs('/run'));
      info.argv = r.has('/run/argv') ? parseJsonInf(r.read('/run/argv')).map(String) : [];
      info.options = r.has('/run/options') ? parseJsonInf(r.read('/run/options')) : {};
      for (const k of ['git_diff', 'project', 'manifest']) info[k] = r.has(`/run/${k}`) ? String(r.read(`/run/${k}`)) : '';
      info.inputs = r.has('/run/inputs') ? r.keys('/run/inputs').slice().sort().map(k => r.attrs(`/run/inputs/${k}`)) : [];
    }
    info.mesh_source = r.has('/mesh/source') ? r.attrs('/mesh/source') : {};
    info.summary = r.has('/summary') ? r.attrs('/summary') : {};
    if (r.has('/statistics')) info.statistics = r.attrs('/statistics');
    if (r.has('/initial')) info.initial = r.attrs('/initial');    // --start-depth
    // run_record(info; mesh, n_cells, cell_area, times)
    const rec = {};
    for (const [k, v] of Object.entries(info)) if (!['project', 'manifest', 'git_diff'].includes(k)) rec[k] = v;
    const gd = info.git_diff;
    if (typeof gd === 'string' && gd.length) rec.git_diff_lines = (gd.match(/\n/g) || []).length;
    const mesh = { ...r.attrs('/mesh'), n_cells: this.nCells };
    if (r.has('/mesh/cell_area')) {
      const a = toNum(r.read('/mesh/cell_area'));
      let s = 0, lo = Infinity, hi = -Infinity, k = 0;
      for (let i = 0; i < a.length; i++) {
        const x = a[i];
        if (!Number.isFinite(x)) continue;
        k++; s += x; if (x < lo) lo = x; if (x > hi) hi = x;
      }
      if (k) { mesh.cell_area_min_m2 = lo; mesh.cell_area_max_m2 = hi; mesh.cell_area_mean_m2 = s / k; }
    }
    rec.mesh = mesh;
    rec.frames = { n: this.t.length, t_first: this.t[0] ?? null, t_last: this.t[this.t.length - 1] ?? null };
    const out = plain(rec);
    out.file = this.source;
    out.label = this.name;
    return out;
  }

  /**
   * One request, as the server answers it: `path` with its query
   * ("/api/frames/3/water_depth?landuse=urban"). → {status, json} |
   * {status, bytes: ArrayBuffer} | {status, text}.
   */
  handle(path) {
    const u = new URL(path, 'http://local/');
    const parts = u.pathname.split('/').filter(Boolean).map(decodeURIComponent);
    const q = Object.fromEntries(u.searchParams);
    const json = x => ({ status: 200, json: x });
    const text = (status, t) => ({ status, text: t });
    // (the bytes are handed over to the page: a copy, unless the array is a fresh one of its own)
    const bin = (a, fresh = false) => {
      const b = a instanceof Float32Array ? a : Float32Array.from(a);
      const own = (fresh || b !== a) && b.byteOffset === 0 && b.byteLength === b.buffer.byteLength;
      return { status: 200, bytes: own ? b.buffer : b.buffer.slice(b.byteOffset, b.byteOffset + b.byteLength) };
    };
    if (parts[0] !== 'api' || parts.length < 2) return text(404, 'Not found');
    const a = parts[1];
    if (a === 'info' && parts.length === 2) return json(this.info());
    if (a === 'run' && parts.length === 2) return json(this.runRecord());
    if (a === 'inputs' && parts.length === 2) return json(this.inputs());
    if (a === 'mesh' && parts.length === 2) return { status: 200, bytes: this.takeMesh() };
    if (a === 'frames') {
      if (parts.length === 2) return json(this.frameList());
      if (parts.length === 4) {
        const id = parseIntStrict(parts[2]);
        if (id === null) return text(400, 'Bad frame id');
        const v = this.frameData(id, parts[3], hazardParams(q));
        return v ? bin(v, isDerived(parts[3])) : text(404, `No frame ${id} variable ${parts[3]}`);     // (hazard variables: derived anew)
      }
    }
    if (a === 'ranges' && parts.length === 2) {
      let w = q.wet === undefined || q.wet === '' ? null : Number(q.wet);
      if (w === null || Number.isNaN(w)) w = 0.05;
      w = Number.isFinite(w) ? Math.max(w, 0) : 0.05;
      return json(this.runRanges(w, hazardParams(q)));
    }
    if (a === 'stats' && parts.length === 3) {
      const name = parts[2];
      if (!STAT_VARS.includes(name)) return text(404, `No statistic ${name}`);
      const p = hazardParams(q);
      const v = this.fileStat(name, p) || this.runStats(p)[name];
      return v ? bin(v) : text(404, `No statistic ${name} for this run`);
    }
    if (a === 'static' && parts.length === 3) {
      const v = this.staticData(parts[2]);
      return v ? bin(v) : text(404, `No static layer ${parts[2]}`);
    }
    if (a === 'osm-buildings' && parts.length === 2) {
      // (the server downloads them from the Overpass API: a file read in the browser has no server)
      return json({ status: 'unavailable', source: 'osm',
                    error: 'OpenStreetMap buildings need the FloodA5 server (web_replay.jl): not available for a file read in the browser' });
    }
    if (a === 'cell' && parts.length === 3) {
      const c = this.cell(parseIntStrict(parts[2]), q);
      return c ? json(c) : text(404, 'No such cell');
    }
    if (a === 'series' && parts.length === 3) {
      const i = parseIntStrict(parts[2]);
      if (!(i !== null && i >= 0 && i < this.nCells)) return text(404, 'No such cell');
      const v = q.var ?? 'water_depth';
      const s = this.series(i, v, hazardParams(q));
      if (!s) return text(404, `No variable ${v}`);
      return json({ index: i, id: this.cellId(i), var: v, frames: this.t.map((_, k) => k + 1), t: this.t.slice(),
                    values: Array.from(s, fl32) });
    }
    return text(404, 'Not found');
  }
}

// Julia's tryparse(Int, s): an optional sign and digits only
function parseIntStrict(s) {
  if (s === undefined || s === null || !/^[+-]?\d+$/.test(String(s))) return null;
  return Number(s);
}
