// flow.js — flow tracing (particles on the water, as wind maps draw wind):
// the engine-independent part. Pure: no DOM, no engine; unit-tested with
// `node --test` (test/flow.test.js).
//
// How it is drawn. Particles move in the frame's velocity (vel_u east, vel_v
// north, cell-centred; blended between two frames during smooth playback,
// interp.js). Each animation frame every particle draws the short segment it
// moved along into a *trail texture* that covers the domain, after that
// texture has been faded a little: a mark left t seconds ago has the
// brightness exp(−t/τ), so each particle leaves a streak that fades behind it
// (the trail). Wind maps fade a texture in screen space; here the texture is
// in map space (a plane tangent to the ellipsoid at the mesh origin), so the
// streaks stay where they are when the camera moves. The water shader reads
// the texture at each fragment and blends white into its colour (surface.js
// conventions; FLOW_GLSL below): the streaks are drawn on the water surface as
// it is drawn — level, offset, exaggeration, smooth surface and depth bias
// included — over the colours shown, hidden by terrain and 3D tiles in front
// and nowhere outside the water.
//
// Coordinates. The plane: x east, y north (metres) of the mesh origin, a
// point's x = E·(P − C), y = N·(P − C) with P its ECEF position at height h0
// and C the origin's (E, N: the unit vectors east and north there). The
// surfaces' vertices are ECEF − C at h0 (geometry.js buildSurface), so the
// shader forms the same x, y from them exactly (dot products). Cells are
// rasterised on a regular grid in this plane (pixels about half a cell
// across): the cell under each pixel centre, −1 outside the mesh. Velocity
// at a point: bilinear between the four nearest pixel centres, over the wet
// ones only; a particle is in the water where the pixel it is in is wet.
//
// Particles: spawned at random wet places (uniform over the wet area: a
// random wet pixel, then a random point in it), they move by p += v·dt·k (k:
// the visual speed-up), and are spawned again when their life ends, when
// they leave the water or the mesh. A segment's brightness fades in at the
// start and out at the end of the life, and with the speed (still water
// draws nothing).

import { geodeticToEcef } from './geometry.js';

const DEG = Math.PI / 180;

/** Defaults of the user's controls and of the particle system. */
export const FLOW_DEFAULTS = {
  density: 1,          // × FLOW_REF_COUNT particles over a fully wet domain (rectangle)
  speed: 1,            // × the automatic speed-up (flowSpeedup)
  trail: 1.5,          // s: a mark fades to 5 % in this time (τ = trail / 3)
  life: 3,             // s: mean particle life (each 0.5–1.5 ×)
  maxParticles: 250000,
  linePx: 1.5,         // streak width (screen pixels, at the domain centre)
  texSize: 4096,       // trail texture: texels along the domain's longer side
};

/** Particles over a fully wet domain at density 1 (the bounding rectangle). */
export const FLOW_REF_COUNT = 80000;

/** Slider ranges (log scale): density, speed, trail. */
export const FLOW_RANGES = { density: [0.05, 10], speed: [0.05, 20], trail: [0.2, 8] };

/** A log-scale slider: position t in [0, 1] → value in [lo, hi], and back. */
export const sliderValue = (t, [lo, hi]) => lo * (hi / lo) ** Math.min(Math.max(t, 0), 1);
export const sliderPos = (v, [lo, hi]) => Math.min(Math.max(Math.log(v / lo) / Math.log(hi / lo), 0), 1);

/** A small, fast, seedable random generator (mulberry32): () → [0, 1). */
export function rng(seed = 1) {
  let a = seed >>> 0;
  return () => {
    a = (a + 0x6D2B79F5) >>> 0;
    let t = a;
    t = Math.imul(t ^ (t >>> 15), t | 1);
    t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}

/**
 * The plane tangent to the ellipsoid at (lon0, lat0) and height h0: its
 * origin C (ECEF), and the unit vectors E (east) and N (north) there.
 */
export function tangentFrame(lon0, lat0, h0 = 0) {
  const lo = lon0 * DEG, la = lat0 * DEG;
  const sl = Math.sin(la), cl = Math.cos(la), so = Math.sin(lo), co = Math.cos(lo);
  return { lon0, lat0, h0, C: geodeticToEcef(lon0, lat0, h0), E: [-so, co, 0], N: [-sl * co, -sl * so, cl] };
}

/** (lon, lat) → [x, y] in the plane of `frame` (metres; the point taken at the frame's height h0). */
export function planeXY(frame, lon, lat) {
  const p = geodeticToEcef(lon, lat, frame.h0), { C, E, N } = frame;
  const dx = p[0] - C[0], dy = p[1] - C[1], dz = p[2] - C[2];
  return [E[0] * dx + E[1] * dy + E[2] * dz, N[0] * dx + N[1] * dy + N[2] * dz];
}

/**
 * The cells on a regular grid in the plane of `frame`: pixels about
 * 1/√pixelsPerCell of a mean cell across, at most maxPixels of them.
 * @returns {{x0, y0, dx, dy, nx, ny, cell: Int32Array, frame, ms}} cell[j·nx + i]:
 *   the cell under pixel (i, j)'s centre (x0 + (i + ½)·dx, y0 + (j + ½)·dy), −1 outside.
 */
export function rasterizeCells(mesh, frame, { pixelsPerCell = 4, maxPixels = 4e6 } = {}) {
  const t0 = typeof performance !== 'undefined' ? performance.now() : Date.now();
  const nv = mesh.nVertices, vx = new Float64Array(nv), vy = new Float64Array(nv);
  let x0 = Infinity, y0 = Infinity, x1 = -Infinity, y1 = -Infinity;
  for (let v = 0; v < nv; v++) {
    const [x, y] = planeXY(frame, mesh.originLon + mesh.dlon[v], mesh.originLat + mesh.dlat[v]);
    vx[v] = x; vy[v] = y;
    if (x < x0) x0 = x; if (x > x1) x1 = x;
    if (y < y0) y0 = y; if (y > y1) y1 = y;
  }
  const w = Math.max(x1 - x0, 1e-6), h = Math.max(y1 - y0, 1e-6);
  // the cells' total area (shoelace) gives the mean cell size: rectangles of long, thin domains are mostly outside
  let area = 0;
  for (let c = 0; c < mesh.nCells; c++) area += Math.abs(polyArea(mesh.offsets[c], mesh.offsets[c + 1], vx, vy));
  const cellA = Math.max(area / Math.max(mesh.nCells, 1), 1e-12);
  let d = Math.sqrt(cellA / pixelsPerCell);
  d = Math.max(d, Math.sqrt((w * h) / maxPixels));
  const nx = Math.max(1, Math.ceil(w / d)), ny = Math.max(1, Math.ceil(h / d));
  const cell = new Int32Array(nx * ny).fill(-1);
  for (let c = 0; c < mesh.nCells; c++) {
    const a = mesh.offsets[c], b = mesh.offsets[c + 1];
    let cx0 = Infinity, cx1 = -Infinity, cy0 = Infinity, cy1 = -Infinity;
    for (let v = a; v < b; v++) {
      if (vx[v] < cx0) cx0 = vx[v]; if (vx[v] > cx1) cx1 = vx[v];
      if (vy[v] < cy0) cy0 = vy[v]; if (vy[v] > cy1) cy1 = vy[v];
    }
    // pixels whose centres can be inside: (i + ½)·d in [cx0 − x0, cx1 − x0]
    const i0 = Math.max(0, Math.ceil((cx0 - x0) / d - 0.5)), i1 = Math.min(nx - 1, Math.floor((cx1 - x0) / d - 0.5));
    const j0 = Math.max(0, Math.ceil((cy0 - y0) / d - 0.5)), j1 = Math.min(ny - 1, Math.floor((cy1 - y0) / d - 0.5));
    for (let j = j0; j <= j1; j++) {
      const py = y0 + (j + 0.5) * d;
      for (let i = i0; i <= i1; i++) {
        const px = x0 + (i + 0.5) * d;
        if (insidePoly(a, b, vx, vy, px, py)) cell[j * nx + i] = c;
      }
    }
  }
  const ms = (typeof performance !== 'undefined' ? performance.now() : Date.now()) - t0;
  return { x0, y0, dx: d, dy: d, nx, ny, cell, frame, width: nx * d, height: ny * d, cellArea: cellA, ms };
}

function polyArea(a, b, vx, vy) {
  let s = 0;
  for (let v = a, u = b - 1; v < b; u = v++) s += vx[u] * vy[v] - vx[v] * vy[u];
  return s / 2;
}

function insidePoly(a, b, vx, vy, x, y) {
  let inside = false;
  for (let v = a, u = b - 1; v < b; u = v++) {
    const yv = vy[v], yu = vy[u];
    if ((yv > y) !== (yu > y) && x < ((vx[u] - vx[v]) * (y - yv)) / (yu - yv) + vx[v]) inside = !inside;
  }
  return inside;
}

/**
 * A typical speed of the frame's flow: the q-quantile of the speeds of the
 * wet cells (at most `samples` of them, evenly spread); 0 if none.
 */
export function typicalSpeed(u, v, depth, wet, q = 0.9, samples = 20000) {
  if (!u || !v || !depth) return 0;
  const n = depth.length, step = Math.max(1, Math.floor(n / samples)), s = [];
  for (let i = 0; i < n; i += step) {
    if (!(depth[i] >= wet)) continue;
    const m = Math.hypot(u[i], v[i]);
    if (Number.isFinite(m)) s.push(m);
  }
  if (!s.length) return 0;
  s.sort((a, b) => a - b);
  return s[Math.min(s.length - 1, Math.floor(q * (s.length - 1) + 0.5))];
}

/**
 * The automatic speed-up: a particle at the typical speed vTyp crosses
 * 1/40 of the domain's diagonal per second (the user's factor multiplies it).
 */
export function flowSpeedup(raster, vTyp) {
  const diag = Math.hypot(raster.width, raster.height);
  return diag / 40 / Math.max(vTyp, 0.01);
}

/**
 * The smallest share of the raster that counts as the visible area in
 * targetCount: zoomed in further, the particles stop getting denser (at most
 * 1/FLOW_VIEW_MIN = 64 times the density of the whole-domain view).
 */
export const FLOW_VIEW_MIN = 1 / 64;

/**
 * Particles wanted: density × FLOW_REF_COUNT × the wet fraction of the
 * visible area (wetPixels: the wet pixels in view; visiblePixels: the pixels
 * in view, the whole raster by default, at least FLOW_VIEW_MIN of it), capped.
 */
export function targetCount(raster, wetPixels, density, maxParticles = FLOW_DEFAULTS.maxParticles, visiblePixels = null) {
  const all = Math.max(raster.nx * raster.ny, 1);
  const vis = visiblePixels === null ? all : Math.min(all, Math.max(visiblePixels, all * FLOW_VIEW_MIN, 1));
  const frac = Math.min(wetPixels / vis, 1);
  return Math.max(0, Math.min(maxParticles, Math.round(density * FLOW_REF_COUNT * frac)));
}

/**
 * (x, y) in the plane of `frame` → [lon, lat] (degrees; local radii of
 * curvature at the frame's origin: for telling what is on screen, not exact).
 */
export function planeLonLat(frame, x, y) {
  const a = 6378137, e2 = 6.69437999014e-3, s = Math.sin(frame.lat0 * DEG), w = 1 - e2 * s * s;
  const rn = a / Math.sqrt(w), rm = a * (1 - e2) / (w * Math.sqrt(w));
  return [frame.lon0 + x / ((rn + frame.h0) * Math.cos(frame.lat0 * DEG)) / DEG, frame.lat0 + y / (rm + frame.h0) / DEG];
}

/**
 * Which blocks of the raster are on screen: blocks of `bs` pixels (about
 * `blocks` along the longer side), each visible when the screen box of its
 * projected corners meets the viewport (w × h; corners off the globe or
 * behind the camera left out). `project(x, y)` → {x, y} screen pixels or
 * null, for a point of the plane. Conservative: a block partly in view, or
 * containing the whole view, counts.
 * @returns {{bs, bx, by, mask: Uint8Array, nVisible, pixels, all}} mask[by·bx + bi];
 *   pixels: raster pixels in visible blocks; all: every block visible.
 */
export function viewBlocks(raster, project, w, h, blocks = 48) {
  const { nx, ny, x0, y0, dx, dy } = raster;
  const bs = Math.max(1, Math.ceil(Math.max(nx, ny) / blocks));
  const bx = Math.ceil(nx / bs), by = Math.ceil(ny / bs);
  const cx = new Float64Array((bx + 1) * (by + 1)), cy = new Float64Array(cx.length), ok = new Uint8Array(cx.length);
  for (let j = 0; j <= by; j++) {
    for (let i = 0; i <= bx; i++) {
      const q = j * (bx + 1) + i, p = project(x0 + Math.min(i * bs, nx) * dx, y0 + Math.min(j * bs, ny) * dy);
      if (p && Number.isFinite(p.x) && Number.isFinite(p.y)) { cx[q] = p.x; cy[q] = p.y; ok[q] = 1; }
    }
  }
  const mask = new Uint8Array(bx * by);
  let nVisible = 0, pixels = 0;
  for (let j = 0; j < by; j++) {
    for (let i = 0; i < bx; i++) {
      let xa = Infinity, xb = -Infinity, ya = Infinity, yb = -Infinity, k = 0;
      for (const q of [j * (bx + 1) + i, j * (bx + 1) + i + 1, (j + 1) * (bx + 1) + i, (j + 1) * (bx + 1) + i + 1]) {
        if (!ok[q]) continue;
        k++;
        if (cx[q] < xa) xa = cx[q]; if (cx[q] > xb) xb = cx[q];
        if (cy[q] < ya) ya = cy[q]; if (cy[q] > yb) yb = cy[q];
      }
      if (k && xb >= 0 && xa <= w && yb >= 0 && ya <= h) {
        mask[j * bx + i] = 1; nVisible++;
        pixels += (Math.min((i + 1) * bs, nx) - i * bs) * (Math.min((j + 1) * bs, ny) - j * bs);
      }
    }
  }
  return { bs, bx, by, mask, nVisible, pixels, all: nVisible === bx * by };
}

/** Fade of a mark per step of dt seconds for a trail of `trail` seconds (5 % left after it). */
export const fadeFactor = (dt, trail) => Math.exp(-3 * Math.max(dt, 0) / Math.max(trail, 1e-3));

/**
 * The particles and the step: CPU, typed arrays. Velocities and depths come
 * per cell (setField); setField's blended per-cell arrays are formed once
 * per change (frames, weight, threshold), not per particle.
 */
export class FlowParticles {
  /**
   * @param raster  rasterizeCells' result
   * @param opts    {seed, maxParticles, life}
   */
  constructor(raster, { seed = 12345, maxParticles = FLOW_DEFAULTS.maxParticles, life = FLOW_DEFAULTS.life } = {}) {
    this.r = raster;
    this.random = rng(seed);
    this.cap = maxParticles;
    this.x = new Float64Array(0); this.y = new Float64Array(0);
    this.age = new Float32Array(0); this.life = new Float32Array(0);
    this.n = 0;
    this.target = 0;
    this.lifeMean = life;
    this.vTyp = 1;
    this.nCells = 0;
    this.ub = null; this.vb = null; this.wetb = null;     // blended per cell
    this.grid = null;                                     // blended per pixel (setField)
    this.wetList = new Int32Array(0); this.nWet = 0;      // wet pixels (in view)
    this.view = null;                                     // viewBlocks' result (null: all in view)
    this.dead = new Int32Array(0);
    this.steps = 0; this.nDead = 0;
    // Run the step's loop once with no particles, so that V8 has seen the code after it: compiled while
    // the first long loop is running (OSR), it would otherwise leave the optimised code at the loop's end
    // every step and run the next step's loop unoptimised until it is compiled again (2–3× slower).
    advect(this, 0, 0, EMPTY);
    this.fieldKey = null;
    this.stats = { spawned: 0, died: 0, segments: 0 };
  }

  /**
   * The flow to move in: f = {depth, u, v (slot of the frame shown), depth1,
   * u1, v1 (the second frame of a blend; or null), w (its weight), wet (m)}.
   * Velocities missing (null): the particles stand still (and draw nothing).
   * Returns whether anything changed.
   */
  setField(f) {
    const w = f.depth1 && f.w > 0 ? Math.min(f.w, 1) : 0;
    const key = [f.depth, f.u, f.v, w ? f.depth1 : null, w ? f.u1 : null, w ? f.v1 : null, w, f.wet];
    if (this.fieldKey && key.every((k, i) => k === this.fieldKey[i])) return false;
    const wetChanged = !this.fieldKey || key[0] !== this.fieldKey[0] || key[3] !== this.fieldKey[3] || f.wet !== this.fieldKey[7];
    this.fieldKey = key;
    const n = f.depth.length;
    if (this.nCells !== n) {
      this.nCells = n;
      this.ub = new Float32Array(n); this.vb = new Float32Array(n); this.wetb = new Uint8Array(n);
    }
    const { ub, vb, wetb } = this, d0 = f.depth, d1 = f.depth1, wet = f.wet;
    const u0 = f.u, v0 = f.v, u1 = w && f.u1 ? f.u1 : null, v1 = w && f.v1 ? f.v1 : null;
    for (let c = 0; c < n; c++) {
      const d = w ? d0[c] + (d1[c] - d0[c]) * w : d0[c];
      wetb[c] = d >= wet ? 1 : 0;
      let a = u0 ? u0[c] : 0, b = v0 ? v0[c] : 0;
      if (u1 && v1) { a += (u1[c] - a) * w; b += (v1[c] - b) * w; }
      ub[c] = Number.isFinite(a) ? a : 0; vb[c] = Number.isFinite(b) ? b : 0;
    }
    this._fillGrid();
    if (wetChanged) this._wetPixels();
    return true;
  }

  /**
   * The part of the raster in view (viewBlocks' result; null: all of it).
   * Particles start only there, and those that leave it start again inside
   * (out of view reads as dry). Returns whether anything changed.
   */
  setView(view) {
    if (view && view.all) view = null;
    const a = this.view;
    if (a === view || (a && view && a.bs === view.bs && a.bx === view.bx && a.by === view.by &&
        a.mask.every((m, i) => m === view.mask[i]))) return false;
    this.view = view;
    if (this.fieldKey) { this._fillGrid(); this._wetPixels(); }
    return true;
  }

  /** Raster pixels in view (for targetCount). */
  visiblePixelCount() { return this.view ? this.view.pixels : this.r.nx * this.r.ny; }

  /** A mask per raster pixel of the view (null: all in view). */
  _pixelView() {
    const V = this.view;
    if (!V) return null;
    const { nx, ny } = this.r, m = nx * ny;
    if (!this.pixView || this.pixView.length !== m) this.pixView = new Uint8Array(m);
    const pv = this.pixView, bs = V.bs;
    for (let j = 0; j < ny; j++) {
      const row = Math.floor(j / bs) * V.bx;
      for (let i = 0; i < nx; i++) pv[j * nx + i] = V.mask[row + Math.floor(i / bs)];
    }
    return pv;
  }

  // per pixel (u, v), interleaved; u NaN where dry, outside or out of view: what the step reads (memory in
  // the order of the places, two cache lines a particle — reading the per-cell arrays at random was 3–4× slower)
  _fillGrid() {
    const cell = this.r.cell, m = cell.length, { ub, vb, wetb } = this, pv = this._pixelView();
    if (!this.grid || this.grid.length !== 2 * m) this.grid = new Float32Array(2 * m);
    const g = this.grid;
    for (let q = 0; q < m; q++) {
      const c = cell[q];
      if (c >= 0 && wetb[c] && (!pv || pv[q])) { g[2 * q] = ub[c]; g[2 * q + 1] = vb[c]; } else { g[2 * q] = NaN; g[2 * q + 1] = 0; }
    }
  }

  /** The pixels in view wet in either frame (spawn candidates; checked again when used). */
  _wetPixels() {
    const { cell } = this.r, m = cell.length, K = this.fieldKey, d0 = K[0], d1 = K[3], wet = K[7];
    const pv = this.view ? this.pixView : null;
    if (this.wetList.length !== m) this.wetList = new Int32Array(m);
    let k = 0;
    for (let p = 0; p < m; p++) {
      const c = cell[p];
      if (c >= 0 && (!pv || pv[p]) && (d0[c] >= wet || (d1 && d1[c] >= wet))) this.wetList[k++] = p;
    }
    this.nWet = k;
  }

  /** Wet pixels in view now (either frame of a blend): for the particle count. */
  wetPixelCount() { return this.nWet; }

  /** The number of particles wanted (they are added or dropped in step). */
  setTarget(n) { this.target = Math.max(0, Math.min(this.cap, Math.round(n))); }

  _grow(n) {
    if (this.x.length >= n) return;
    const m = Math.min(this.cap, Math.max(n, Math.ceil(this.x.length * 1.5), 1024));
    const g = (A, B) => { const a = new A(m); a.set(B); return a; };
    this.x = g(Float64Array, this.x); this.y = g(Float64Array, this.y);
    this.age = g(Float32Array, this.age); this.life = g(Float32Array, this.life);
  }

  /**
   * The particles in the order of the raster's rows (a counting sort, O(n)):
   * the step then reads the pixels nearly in memory order. Particles move and
   * respawn at random, so this is redone every few steps.
   */
  _sortByRow() {
    const n = this.n, r = this.r, ny = r.ny;
    if (n < 2) return;
    if (!this.sortKey || this.sortKey.length < n) {
      this.sortKey = new Int32Array(this.x.length); this.sortTmp = new Float64Array(this.x.length);
      this.sortTmp32 = new Float32Array(this.x.length); this.sortCount = null;
    }
    if (!this.sortCount || this.sortCount.length !== ny + 2) this.sortCount = new Int32Array(ny + 2);
    const key = this.sortKey, cnt = this.sortCount.fill(0), Y = this.y, idy = 1 / r.dy;
    for (let i = 0; i < n; i++) {
      let j = Math.floor((Y[i] - r.y0) * idy) + 1;
      j = j < 0 ? 0 : j > ny + 1 ? ny + 1 : j;
      key[i] = j; cnt[j]++;
    }
    for (let j = 0, at = 0; j < cnt.length; j++) { const c = cnt[j]; cnt[j] = at; at += c; }
    const dest = this.sortDest && this.sortDest.length >= n ? this.sortDest : (this.sortDest = new Int32Array(this.x.length));
    for (let i = 0; i < n; i++) dest[i] = cnt[key[i]]++;
    const perm = (a, tmp) => { for (let i = 0; i < n; i++) tmp[dest[i]] = a[i]; a.set(tmp.subarray(0, n)); };
    perm(this.x, this.sortTmp); perm(this.y, this.sortTmp); perm(this.age, this.sortTmp32); perm(this.life, this.sortTmp32);
  }

  /** Particle i to a random wet place (age 0, or random within its life: the first ones). Returns false if nothing is wet. */
  spawn(i, randomAge = false) {
    const r = this.r, rand = this.random;
    for (let tries = 0; tries < 8 && this.nWet > 0; tries++) {
      const p = this.wetList[Math.floor(rand() * this.nWet)];
      if (!this.wetb[r.cell[p]]) continue;                  // (dry in the blend now)
      const j = Math.floor(p / r.nx), ii = p - j * r.nx;
      this.x[i] = r.x0 + (ii + rand()) * r.dx;
      this.y[i] = r.y0 + (j + rand()) * r.dy;
      const life = this.lifeMean * (0.5 + rand());
      this.life[i] = life;
      this.age[i] = randomAge ? rand() * life : 0;
      this.stats.spawned++;
      return true;
    }
    return false;
  }

  /**
   * The velocity and wetness at (x, y) into `out` [u, v, wet (0|1)]: bilinear
   * over the wet ones of the four nearest pixel centres; wet where the pixel
   * containing the point is wet.
   */
  sample(x, y, out = [0, 0, 0]) {
    const r = this.r, g = this.grid, nx = r.nx, ny = r.ny;
    out[0] = 0; out[1] = 0; out[2] = 0;
    if (!g) return out;
    const fx = (x - r.x0) / r.dx - 0.5, fy = (y - r.y0) / r.dy - 0.5;
    const i0 = Math.floor(fx), j0 = Math.floor(fy), tx = fx - i0, ty = fy - j0;
    const ic = tx >= 0.5 ? i0 + 1 : i0, jc = ty >= 0.5 ? j0 + 1 : j0;
    if (ic < 0 || jc < 0 || ic >= nx || jc >= ny) return out;
    const pc = jc * nx + ic;
    if (!(g[2 * pc] === g[2 * pc])) return out;               // (NaN: dry)
    let su = 0, sv = 0, sw = 0;
    for (let k = 0; k < 4; k++) {
      const i = i0 + (k & 1), j = j0 + (k >> 1);
      if (i < 0 || j < 0 || i >= nx || j >= ny) continue;
      const q = j * nx + i, gu = g[2 * q];
      if (!(gu === gu)) continue;
      const wt = ((k & 1) ? tx : 1 - tx) * ((k >> 1) ? ty : 1 - ty);
      su += wt * gu; sv += wt * g[2 * q + 1]; sw += wt;
    }
    out[0] = su / sw; out[1] = sv / sw; out[2] = 1;
    return out;
  }

  /**
   * Move every particle by dt seconds at speed-up k and write the segments
   * they moved along into `out` (5 floats each: u0, v0, u1, v1 in the
   * raster's [0, 1]² — the trail texture's coordinates — and the brightness).
   * Particles out of the water or at the end of their life are spawned again
   * (no segment this step). Returns the number of segments.
   */
  step(dt, k, out) {
    if (!this.ub) return 0;
    dt = Math.min(Math.max(dt, 0), 0.1);
    // the population follows the target: new ones spread over their lives
    if (this.target > this.n) {
      this._grow(this.target);
      const add = this.n === 0 ? this.target : Math.min(this.target - this.n, Math.max(500, Math.ceil(this.target / 20)));
      for (let q = 0; q < add; q++) { if (!this.spawn(this.n, true)) break; this.n++; }
    } else if (this.target < this.n) {
      // fewer: drop ones at random (the last ones are the northern rows, after _sortByRow)
      const X = this.x, Y = this.y, A = this.age, L = this.life, rand = this.random;
      while (this.n > this.target) {
        const i = Math.floor(rand() * this.n), j = --this.n;
        X[i] = X[j]; Y[i] = Y[j]; A[i] = A[j]; L[i] = L[j];
      }
    }
    if (++this.steps % 20 === 1) this._sortByRow();
    const m = advect(this, dt, k, out || EMPTY);
    // (here, not at the end of advect: code there that a step may not reach kept V8 deoptimising it)
    const dead = this.dead, A = this.age, L = this.life;
    for (let q = 0; q < this.nDead; q++) { const i = dead[q]; if (!this.spawn(i, false)) A[i] = L[i]; }   // (nothing wet: wait)
    this.stats.died += this.nDead;
    this.stats.segments = m;
    return m;
  }
}

const EMPTY = new Float32Array(0);

/** FlowParticles.step's loop (a plain function of local arrays: V8 optimises it better than a method). */
function advect(P, dt, k, out) {
    const r = P.r, sx = 1 / r.width, sy = 1 / r.height, x0 = r.x0, y0 = r.y0;
    const X = P.x, Y = P.y, A = P.age, L = P.life, n = P.n;
    const g = P.grid, nx = r.nx | 0, ny = r.ny | 0, idx = 1 / r.dx, idy = 1 / r.dy;
    const vSlow2 = (0.1 * Math.max(P.vTyp, 1e-6)) ** 2;          // (slower than 1/10 of the typical speed: fainter)
    const cap = Math.floor(out.length / 5);
    const dk = dt * k;
    if (P.dead.length < n) P.dead = new Int32Array(P.x.length);
    const dead = P.dead;
    let m = 0, died = 0;
    for (let i = 0; i < n; i++) {
      const x = X[i], y = Y[i];
      // (sample(), inlined: the velocity, bilinear over the wet pixels, and the water)
      const fx = (x - x0) * idx - 0.5, fy = (y - y0) * idy - 0.5;
      const i0 = Math.floor(fx), j0 = Math.floor(fy), tx = fx - i0, ty = fy - j0;
      const ic = tx >= 0.5 ? i0 + 1 : i0, jc = ty >= 0.5 ? j0 + 1 : j0;
      let gc = NaN;
      if (ic >= 0 && jc >= 0 && ic < nx && jc < ny) gc = g[2 * (jc * nx + ic)];
      if (!(gc === gc) || A[i] >= L[i]) {               // (NaN: out of the water)
        dead[died++] = i;                               // (spawned again after the loop)
        continue;
      }
      let su = 0, sv = 0, sw = 0;
      if (i0 >= 0 && j0 >= 0 && i0 + 1 < nx && j0 + 1 < ny) {
        const q0 = 2 * (j0 * nx + i0), q1 = q0 + 2 * nx;
        const a00 = g[q0], a10 = g[q0 + 2], a01 = g[q1], a11 = g[q1 + 2];
        const wx0 = 1 - tx, wy0 = 1 - ty;
        if (a00 === a00) { const w = wx0 * wy0; su += w * a00; sv += w * g[q0 + 1]; sw += w; }
        if (a10 === a10) { const w = tx * wy0; su += w * a10; sv += w * g[q0 + 3]; sw += w; }
        if (a01 === a01) { const w = wx0 * ty; su += w * a01; sv += w * g[q1 + 1]; sw += w; }
        if (a11 === a11) { const w = tx * ty; su += w * a11; sv += w * g[q1 + 3]; sw += w; }
      }
      let u, v;
      if (sw > 0) { u = su / sw; v = sv / sw; } else { const pc = 2 * (jc * nx + ic); u = gc; v = g[pc + 1]; }
      const x1 = x + u * dk, y1 = y + v * dk;
      X[i] = x1; Y[i] = y1;
      const a = A[i], l = L[i];
      A[i] = a + dt;
      if (m >= cap) continue;
      let bright = a < 0.3 ? a / 0.3 : 1;
      const end = (l - a) / 0.6;
      if (end < bright) bright = end;
      const s2 = u * u + v * v;
      if (s2 < vSlow2) bright *= Math.sqrt(s2 / vSlow2);
      if (!(bright > 0.01)) continue;
      const o = 5 * m++;
      out[o] = (x - x0) * sx; out[o + 1] = (y - y0) * sy;
      out[o + 2] = (x1 - x0) * sx; out[o + 3] = (y1 - y0) * sy;
      out[o + 4] = bright;
    }
    P.nDead = died;
    return m;
}

/**
 * The trail texture's size for a raster: `longest` texels along its longer
 * side (within the GPU's limit), the other in proportion.
 */
export function trailTextureSize(raster, longest = FLOW_DEFAULTS.texSize, maxTex = 4096) {
  const L = Math.max(64, Math.min(longest, maxTex));
  const a = raster.width / raster.height;
  return a >= 1 ? [L, Math.max(1, Math.round(L / a))] : [Math.max(1, Math.round(L * a)), L];
}

// ---------------------------------------------------------------------------
// GLSL (ES 3.0) shared by the engines: the trail passes and the water's read
// of the trail texture. Engines declare the attributes, uniforms and outputs
// (names below) and wrap these bodies (giro3d/js/flowlayer.js,
// cesium/js/flowlayer.js; the water: */js/water.js).
// ---------------------------------------------------------------------------

export const FLOW_GLSL = {
  /**
   * Segment quads, vertex shader body. In: vec2 corner (x: 0 start, 1 end;
   * y: −1 / +1 the side), vec4 seg (u0, v0, u1, v1), float bright; uniforms
   * vec2 texSize, float halfWidth (texels). Out: vAcross, vBright.
   */
  segmentVertex: (texSize, halfWidth) => `
  vec2 p0 = seg.xy * ${texSize}, p1 = seg.zw * ${texSize};
  vec2 d = p1 - p0;
  float len = length(d);
  vec2 t = len > 1e-4 ? d / len : vec2(1.0, 0.0);
  vec2 nrm = vec2(-t.y, t.x);
  vec2 p = mix(p0, p1, corner.x) + t * (corner.x * 2.0 - 1.0) * ${halfWidth} + nrm * corner.y * ${halfWidth};
  vAcross = corner.y;
  vBright = bright;
  gl_Position = vec4(p / ${texSize} * 2.0 - 1.0, 0.0, 1.0);
`,
  /** Segment quads, fragment: the brightness, soft at the sides (blended with MAX into the trail texture). */
  segmentFragment: () => 'vBright * (1.0 - smoothstep(0.5, 1.0, abs(vAcross)))',
  /**
   * The fade pass, fragment: the previous trail texture at uv (remapped:
   * uv · remap.xy + remap.zw, for an extent that moved) faded by `decay`,
   * less a floor that takes 8-bit values down to 0.
   */
  fadeFragment: (prev, uv, decay, floor, remap) => `
  vec2 fa5q = ${uv} * ${remap}.xy + ${remap}.zw;
  float fa5v = (fa5q.x < 0.0 || fa5q.y < 0.0 || fa5q.x > 1.0 || fa5q.y > 1.0) ? 0.0 : texture(${prev}, fa5q).r;
  float fa5o = max(fa5v * ${decay} - ${floor}, 0.0);
`,
  /** The water's vertex shader: the trail texture coordinate of model position `pos` (ECEF − C at h0). */
  waterVertex: (pos, E, N, box) => `vec2((dot(${E}, ${pos}) - ${box}.x) * ${box}.z, (dot(${N}, ${pos}) - ${box}.y) * ${box}.w)`,
  /** The water's fragment shader: helpers (the streak strength at a trail-texture coordinate). */
  waterHelpers: () => `
float fa5FlowAt(sampler2D tex, vec2 uv, float on) {
  if (on < 0.5 || uv.x < 0.0 || uv.y < 0.0 || uv.x > 1.0 || uv.y > 1.0) return 0.0;
  return clamp(texture(tex, uv).r, 0.0, 1.0);
}
`,
};

/** Floor subtracted by the fade pass (8-bit trail textures: values reach 0). */
export const FADE_FLOOR = 1 / 255;
