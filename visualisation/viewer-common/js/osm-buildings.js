// osm-buildings.js — OpenStreetMap buildings for the *Flooded buildings* box
// when the basemap has none of its own (the answer of /api/osm-buildings,
// visualisation/viewer_osm.jl): their outlines extruded from the ground to
// their height as one mesh for the engines (giro3d/js/osmbuildings.js,
// cesium/js/osmbuildings.js), and each building's colour by the depth at it
// (buildings.js classes, semi-transparent). Pure (no DOM, no engine):
// test/osm-buildings.test.js.
//
// Heights: a building stands on `ground_elev_m` (the lowest bed of its cells,
// the model's datum) + the viewer's vertical offset — the same conversion as
// the water surface, so buildings sit on the bed and in the water.

import { DEPTH_CLASSES, DRY, depthClass } from './buildings.js';
import { geodeticToEcef } from './geometry.js';

/** The attribution shown while OpenStreetMap buildings are drawn (ODbL). */
export const OSM_ATTRIBUTION_HTML =
  'Buildings © <a href="https://www.openstreetmap.org/copyright" target="_blank" rel="noopener">OpenStreetMap</a> contributors';
/** The default opacity of the buildings (0–1). */
export const DEFAULT_OPACITY = 0.7;
/** How much of the opacity a dry building gets (lighter than flooded ones). */
export const DRY_OPACITY = 0.45;

/** The depth (m) a cell must have reached for the server to fetch buildings around it (viewer_osm.jl OSM_WET_DEPTH). */
export const OSM_WET = 0.05;
/** The least depth asked for (viewer_osm.jl OSM_MIN_WET): 0 would mark every cell, dry ones too. */
export const OSM_MIN_WET = 0.001;
/**
 * The header that lets a request start a download (viewer_osm.jl osm_fetch_allowed): a page of
 * another site cannot add it to a request to the local server, so a link elsewhere starts nothing.
 */
export const OSM_FETCH_HEADERS = Object.freeze({ 'X-FloodA5': '1' });

/** The depth the server is asked to mark tiles with, for the box's *Flooded if ≥* `threshold`. */
export function osmWetDepth(threshold) {
  const t = Number(threshold);
  return Number.isFinite(t) ? Math.max(OSM_MIN_WET, Math.min(OSM_WET, t)) : OSM_WET;
}

/**
 * The request for /api/osm-buildings: `fetch` (start the work; `refresh`: download again;
 * `update`: a live run's new frames — matched again from the server's cache, nothing
 * downloaded) or only look at it. → {path, init} for fetch(path, init); a fetch carries
 * OSM_FETCH_HEADERS.
 */
export function osmRequest({ fetch = false, refresh = false, update = false, threshold = OSM_WET } = {}) {
  const wet = osmWetDepth(threshold), q = [];
  if (fetch) q.push(`fetch=${refresh ? 'refresh' : update ? 'update' : '1'}`);
  if (wet !== OSM_WET) q.push(`wet=${wet}`);
  return { path: `/api/osm-buildings${q.length ? `?${q.join('&')}` : ''}`,
           init: fetch ? { headers: { ...OSM_FETCH_HEADERS } } : {} };
}

/**
 * A note for the box when the buildings shown may leave some out, or '': `threshold` (*Flooded
 * if ≥*) below the depth `a` (the answer) was fetched for — buildings by water only shallower
 * than that are not included — or tiles of a live run's grown area not downloaded yet
 * (`a.tiles_missing`, after an update from the cache).
 */
export function osmNote(a, threshold) {
  if (!a) return '';
  const notes = [];
  const wet = Number(a.wet_depth_m);
  if (Number.isFinite(wet) && osmWetDepth(threshold) < wet - 1e-9) {
    notes.push(`These buildings were fetched around cells ever at least ${wet} m deep: buildings by shallower water ` +
               'are not included — press OpenStreetMap buildings to fetch them for this threshold.');
  }
  if (a.tiles_missing > 0) {
    notes.push(`The flooded area has grown beyond the buildings downloaded (${a.tiles_missing} tile${a.tiles_missing > 1 ? 's' : ''} ` +
               'not included): press OpenStreetMap buildings to fetch them.');
  }
  return notes.join(' ');
}

/** Whether two answers have the same buildings and outlines (a live run's depths read again): the mesh can stay. */
export function sameOutlines(a, b) {
  if (!a || !b || a.n !== b.n || a.feature_id?.length !== b.feature_id?.length) return false;
  for (let i = 0; i < a.feature_id.length; i++) if (a.feature_id[i] !== b.feature_id[i]) return false;
  const ra = a.rings, rb = b.rings;
  if (!ra || !rb || ra.lon.length !== rb.lon.length || ra.offsets.length !== rb.offsets.length) return false;
  for (let i = 0; i < a.n; i++) if (a.ground_elev_m[i] !== b.ground_elev_m[i] || a.height_m[i] !== b.height_m[i]) return false;
  return true;
}

const DEG = Math.PI / 180;
const KY = 6371000 * DEG;               // m per degree of latitude (spherical: local shapes only)

// ---------------------------------------------------------------------------
// Triangulation: a polygon with holes (flat [x0, y0, x1, y1, …] rings)
// ---------------------------------------------------------------------------

/** Signed area of a flat ring (> 0: counter-clockwise; closed or not). */
export function ringArea(r) {
  let a = 0;
  const n = r.length >> 1;
  for (let i = 0, j = n - 1; i < n; j = i++) a += r[2 * j] * r[2 * i + 1] - r[2 * i] * r[2 * j + 1];
  return a / 2;
}

// (q − p) × (r − p): > 0 when r is left of p → q
const orient = (ax, ay, bx, by, cx, cy) => (bx - ax) * (cy - ay) - (by - ay) * (cx - ax);

/**
 * Triangles covering a polygon: `rings[0]` its outline, the others holes
 * (flat [x, y, …] arrays, either orientation, a closing repeat allowed).
 * Indices into the rings' points concatenated (each ring as given, closing
 * repeat included in the count if present). Holes are joined to the outline
 * by bridges (to the nearest visible outline vertex), then ears are clipped;
 * a polygon the clipping cannot finish is completed as a fan.
 */
export function triangulate(rings) {
  const xs = [], ys = [];
  const loops = [];
  let base = 0;
  for (let r = 0; r < rings.length; r++) {
    const ring = rings[r], n = ring.length >> 1;
    const loop = [];
    for (let k = 0; k < n; k++) {
      xs.push(ring[2 * k]); ys.push(ring[2 * k + 1]);
      const i = base + k;
      const last = loop.length ? loop[loop.length - 1] : -1;
      if (last >= 0 && xs[last] === xs[i] && ys[last] === ys[i]) continue;      // repeated point
      loop.push(i);
    }
    base += n;
    while (loop.length > 1 && xs[loop[0]] === xs[loop[loop.length - 1]] && ys[loop[0]] === ys[loop[loop.length - 1]]) loop.pop();
    if (loop.length < 3) { if (r === 0) return new Uint32Array(0); continue; }
    let a = 0;
    for (let i = 0, j = loop.length - 1; i < loop.length; j = i++) a += xs[loop[j]] * ys[loop[i]] - xs[loop[i]] * ys[loop[j]];
    if ((r === 0) !== (a > 0)) loop.reverse();                                  // outline CCW, holes CW
    loops.push(loop);
  }
  if (!loops.length) return new Uint32Array(0);
  let poly = loops[0];
  const holes = loops.slice(1).sort((p, q) => maxX(q, xs) - maxX(p, xs));
  for (let h = 0; h < holes.length; h++) poly = bridge(poly, holes[h], holes.slice(h + 1), xs, ys);
  return Uint32Array.from(clipEars(poly, xs, ys));
}

function maxX(loop, xs) { let m = -Infinity; for (const i of loop) if (xs[i] > m) m = xs[i]; return m; }

// does segment (a, b) cross edge (c, d) at a point inside both?
function crosses(ax, ay, bx, by, cx, cy, dx, dy) {
  const o1 = orient(ax, ay, bx, by, cx, cy), o2 = orient(ax, ay, bx, by, dx, dy);
  const o3 = orient(cx, cy, dx, dy, ax, ay), o4 = orient(cx, cy, dx, dy, bx, by);
  return ((o1 > 0 && o2 < 0) || (o1 < 0 && o2 > 0)) && ((o3 > 0 && o4 < 0) || (o3 < 0 && o4 > 0));
}

// is (x, y) on segment (a, b), between its ends?
function onSegment(ax, ay, bx, by, x, y) {
  if (orient(ax, ay, bx, by, x, y) !== 0) return false;
  return Math.min(ax, bx) <= x && x <= Math.max(ax, bx) && Math.min(ay, by) <= y && y <= Math.max(ay, by);
}

// join hole `hole` (CW) into `poly` (CCW) by a bridge from its rightmost vertex
function bridge(poly, hole, later, xs, ys) {
  let mi = 0;
  for (let k = 1; k < hole.length; k++) if (xs[hole[k]] > xs[hole[mi]]) mi = k;
  const M = hole[mi], mx = xs[M], my = ys[M];
  const same = (i, j) => xs[i] === xs[j] && ys[i] === ys[j];
  const loopsToCheck = [poly, hole, ...later];
  const order = poly.map((_, i) => i)
    .sort((a, b) => (xs[poly[a]] - mx) ** 2 + (ys[poly[a]] - my) ** 2 - (xs[poly[b]] - mx) ** 2 - (ys[poly[b]] - my) ** 2);
  let pick = order[0];
  for (const i of order) {
    const P = poly[i], px = xs[P], py = ys[P];
    // inside the outline's angle at P
    const A = poly[(i + poly.length - 1) % poly.length], B = poly[(i + 1) % poly.length];
    const l1 = orient(xs[A], ys[A], px, py, mx, my), l2 = orient(px, py, xs[B], ys[B], mx, my);
    const convex = orient(xs[A], ys[A], px, py, xs[B], ys[B]) >= 0;
    if (convex ? !(l1 >= 0 && l2 >= 0) : (l1 < 0 && l2 < 0)) continue;
    let ok = true;
    for (const L of loopsToCheck) {
      for (let k = 0; ok && k < L.length; k++) {
        const c = L[k], d = L[(k + 1) % L.length];
        if (!same(c, P) && !same(c, M) && onSegment(px, py, mx, my, xs[c], ys[c])) ok = false;   // through a vertex
        if (same(c, P) || same(d, P) || same(c, M) || same(d, M)) continue;
        if (crosses(px, py, mx, my, xs[c], ys[c], xs[d], ys[d])) ok = false;
      }
      if (!ok) break;
    }
    if (ok) { pick = i; break; }
  }
  const P = poly[pick];
  return [...poly.slice(0, pick + 1), ...hole.slice(mi), ...hole.slice(0, mi), M, P, ...poly.slice(pick + 1)];
}

function clipEars(poly, xs, ys) {
  const out = [];
  const V = poly.slice();
  let scale = 0;
  for (const i of V) scale = Math.max(scale, Math.abs(xs[i] - xs[V[0]]), Math.abs(ys[i] - ys[V[0]]));
  const eps = 1e-12 * scale * scale;
  let i = 0, misses = 0;
  while (V.length > 3) {
    const n = V.length;
    i %= n;
    const a = V[(i + n - 1) % n], b = V[i], c = V[(i + 1) % n];
    const o = orient(xs[a], ys[a], xs[b], ys[b], xs[c], ys[c]);
    if (Math.abs(o) <= eps) { V.splice(i, 1); misses = 0; continue; }          // no area: drop the vertex
    if (o > 0 && !anyInside(a, b, c, V, xs, ys)) {
      out.push(a, b, c); V.splice(i, 1); misses = 0; continue;
    }
    i++;
    if (++misses > n) {                                                          // stuck: fan the rest
      for (let k = 1; k + 1 < V.length; k++) out.push(V[0], V[k], V[k + 1]);
      return out;
    }
  }
  if (V.length === 3 && orient(xs[V[0]], ys[V[0]], xs[V[1]], ys[V[1]], xs[V[2]], ys[V[2]]) > eps) out.push(V[0], V[1], V[2]);
  return out;
}

// is a vertex of V (other than the corners and their copies) inside or on triangle a b c (CCW)?
function anyInside(a, b, c, V, xs, ys) {
  const ax = xs[a], ay = ys[a], bx = xs[b], by = ys[b], cx = xs[c], cy = ys[c];
  for (const v of V) {
    const x = xs[v], y = ys[v];
    if ((x === ax && y === ay) || (x === bx && y === by) || (x === cx && y === cy)) continue;
    if (orient(ax, ay, bx, by, x, y) >= 0 && orient(bx, by, cx, cy, x, y) >= 0 && orient(cx, cy, ax, ay, x, y) >= 0) return true;
  }
  return false;
}

// ---------------------------------------------------------------------------
// Buildings as one extruded mesh
// ---------------------------------------------------------------------------

/**
 * Each building's polygons from the answer's `rings` (0-based CSR, each outer
 * ring followed by its inner rings): an array per building of
 * [{outer: [lon, lat, …], holes: [[lon, lat, …], …]}] (closing repeats dropped).
 */
export function buildingPolygons(a) {
  const R = a.rings, out = Array.from({ length: a.n }, () => []);
  if (!R) return out;
  for (let r = 0; r + 1 < R.offsets.length; r++) {
    const b = R.building[r], s = R.offsets[r];
    let e = R.offsets[r + 1];
    if (e - s >= 2 && R.lon[s] === R.lon[e - 1] && R.lat[s] === R.lat[e - 1]) e--;
    const ring = new Array(2 * (e - s));
    for (let k = s; k < e; k++) { ring[2 * (k - s)] = R.lon[k]; ring[2 * (k - s) + 1] = R.lat[k]; }
    const list = out[b];
    if (!list) continue;
    if (R.inner[r]) { if (list.length) list[list.length - 1].holes.push(ring); }
    else list.push({ outer: ring, holes: [] });
  }
  return out;
}

/**
 * The buildings extruded from their ground (`ground_elev_m` + `offset`) to
 * `height_m` above it: roofs (triangulated, holes kept) and walls (outlines
 * and courtyards), no floors. Flat normals; positions in ECEF metres relative
 * to `origin` (a point among the buildings: float32 in the engines stays
 * precise to a millimetre). Building b's vertices are
 * vertexStart[b] … vertexStart[b+1]−1, its indices indexStart[b] … indexStart[b+1]−1
 * (vertex numbers counted from 0 for the whole mesh). A building without a
 * finite ground or height, or without outlines, gets none.
 * → {n, origin: [x, y, z], positions: Float64Array, normals: Float32Array,
 *    indices: Uint32Array, vertexStart: Uint32Array, indexStart: Uint32Array}
 */
export function extrudeBuildings(a, { offset = 0 } = {}) {
  const polys = buildingPolygons(a);
  const n = a.n;
  // the origin: the buildings' mean position at their median ground
  let sl = 0, sp = 0, m = 0;
  const gs = [];
  for (let b = 0; b < n; b++) {
    const g = a.ground_elev_m[b];
    if (Number.isFinite(a.lon[b]) && Number.isFinite(a.lat[b])) { sl += a.lon[b]; sp += a.lat[b]; m++; }
    if (Number.isFinite(g)) gs.push(g);
  }
  gs.sort((x, y) => x - y);
  const g0 = gs.length ? gs[gs.length >> 1] : 0;
  const origin = m ? geodeticToEcef(sl / m, sp / m, g0 + offset) : [0, 0, 0];
  const pos = [], nor = [], idx = [];
  const vertexStart = new Uint32Array(n + 1), indexStart = new Uint32Array(n + 1);
  const put = (lon, lat, h, nx, ny, nz) => {
    const p = geodeticToEcef(lon, lat, h);
    pos.push(p[0] - origin[0], p[1] - origin[1], p[2] - origin[2]);
    nor.push(nx, ny, nz);
  };
  for (let b = 0; b < n; b++) {
    vertexStart[b] = pos.length / 3; indexStart[b] = idx.length;
    const g = a.ground_elev_m[b], H = a.height_m[b];
    if (!(Number.isFinite(g) && Number.isFinite(H) && H > 0) || !polys[b].length) continue;
    const z0 = g + offset, z1 = z0 + H;
    const lon0 = polys[b][0].outer[0], lat0 = polys[b][0].outer[1];
    const kx = KY * Math.cos(lat0 * DEG);
    // east, north, up at the building
    const lo = lon0 * DEG, la = lat0 * DEG, sl0 = Math.sin(lo), cl0 = Math.cos(lo), sp0 = Math.sin(la), cp0 = Math.cos(la);
    const E = [-sl0, cl0, 0], N = [-sp0 * cl0, -sp0 * sl0, cp0], U = [cp0 * cl0, cp0 * sl0, sp0];
    for (const poly of polys[b]) {
      // rings in local metres, oriented: the outline counter-clockwise, holes clockwise
      const ll = [poly.outer, ...poly.holes].map((r, k) => {
        const loc = new Array(r.length);
        for (let q = 0; q < r.length; q += 2) { loc[q] = (r[q] - lon0) * kx; loc[q + 1] = (r[q + 1] - lat0) * KY; }
        const ccw = ringArea(loc) > 0;
        return (k === 0) !== ccw ? { geo: reversePairs(r), loc: reversePairs(loc) } : { geo: r, loc };
      });
      // roof
      const tri = triangulate(ll.map(r => r.loc));
      const v0 = pos.length / 3;
      for (const r of ll) for (let q = 0; q < r.geo.length; q += 2) put(r.geo[q], r.geo[q + 1], z1, U[0], U[1], U[2]);
      for (let t = 0; t < tri.length; t++) idx.push(v0 + tri[t]);
      // walls: a quad per side, facing out of the building
      for (const r of ll) {
        const k = r.geo.length >> 1;
        for (let q = 0; q < k; q++) {
          const q2 = (q + 1) % k;
          const dx = r.loc[2 * q2] - r.loc[2 * q], dy = r.loc[2 * q2 + 1] - r.loc[2 * q + 1];
          const L = Math.hypot(dx, dy);
          if (!(L > 0)) continue;
          const ex = dy / L, ny = -dx / L;                       // outward (the building on the left)
          const nx = E[0] * ex + N[0] * ny, nyy = E[1] * ex + N[1] * ny, nz = E[2] * ex + N[2] * ny;
          const w = pos.length / 3;
          const x1 = r.geo[2 * q], y1 = r.geo[2 * q + 1], x2 = r.geo[2 * q2], y2 = r.geo[2 * q2 + 1];
          put(x1, y1, z0, nx, nyy, nz); put(x2, y2, z0, nx, nyy, nz); put(x2, y2, z1, nx, nyy, nz); put(x1, y1, z1, nx, nyy, nz);
          idx.push(w, w + 1, w + 2, w, w + 2, w + 3);
        }
      }
    }
  }
  vertexStart[n] = pos.length / 3; indexStart[n] = idx.length;
  return { n, origin, positions: Float64Array.from(pos), normals: Float32Array.from(nor),
           indices: Uint32Array.from(idx), vertexStart, indexStart };
}

function reversePairs(r) {
  const out = new Array(r.length), k = r.length >> 1;
  for (let q = 0; q < k; q++) { out[2 * q] = r[2 * (k - 1 - q)]; out[2 * q + 1] = r[2 * (k - 1 - q) + 1]; }
  return out;
}

// ---------------------------------------------------------------------------
// Colours
// ---------------------------------------------------------------------------

const hexRgb = h => [1, 3, 5].map(i => parseInt(h.slice(i, i + 2), 16));
const CLASS_RGB = DEPTH_CLASSES.map(c => hexRgb(c.color));
const DRY_RGB = hexRgb(DRY.color);

/**
 * Each building's colour in frame k (Buildings of buildings.js): its depth
 * class's at `opacity` (0–1) if at least `threshold` deep, else light grey at
 * DRY_OPACITY × opacity (`dry`; otherwise not drawn), and not drawn (alpha 0)
 * where the depth is unknown or k < 0. → Uint8Array, RGBA per building.
 */
export function buildingColours(B, k, threshold, { dry = true, opacity = DEFAULT_OPACITY } = {}) {
  const out = new Uint8Array(4 * B.n);
  if (k < 0) return out;
  const kk = Math.min(k, B.nFrames - 1);
  const af = Math.round(255 * Math.min(Math.max(opacity, 0), 1)), ad = Math.round(af * DRY_OPACITY);
  for (let b = 0; b < B.n; b++) {
    const d = B.depthAt(b, kk);
    if (!Number.isFinite(d)) continue;
    const c = depthClass(d, threshold);
    const rgb = c >= 0 ? CLASS_RGB[c] : dry ? DRY_RGB : null;
    if (!rgb) continue;
    out.set([rgb[0], rgb[1], rgb[2], c >= 0 ? af : ad], 4 * b);
  }
  return out;
}

/** Per-building RGBA spread to the vertices (`vertexStart` of extrudeBuildings) → `out` (Uint8Array, 4 a vertex). */
export function vertexColours(rgba, vertexStart, out = new Uint8Array(4 * vertexStart[vertexStart.length - 1])) {
  const n = vertexStart.length - 1;
  for (let b = 0; b < n; b++) {
    const r = rgba[4 * b], g = rgba[4 * b + 1], bl = rgba[4 * b + 2], al = rgba[4 * b + 3];
    for (let v = vertexStart[b]; v < vertexStart[b + 1]; v++) {
      out[4 * v] = r; out[4 * v + 1] = g; out[4 * v + 2] = bl; out[4 * v + 3] = al;
    }
  }
  return out;
}

/** Where the heights came from: "12 tagged, 392 from storeys, 5213 assumed 7 m" (height_source of the answer). */
export function heightSummary(a, defaultHeight = 7) {
  const c = { height: 0, levels: 0, default: 0 };
  for (const s of a.height_source || []) if (s in c) c[s]++;
  const parts = [];
  if (c.height) parts.push(`${c.height} tagged`);
  if (c.levels) parts.push(`${c.levels} from storeys (3 m each)`);
  if (c.default) parts.push(`${c.default} assumed ${defaultHeight} m`);
  return parts.join(', ');
}
