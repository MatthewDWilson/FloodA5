// buildings.js — flooded buildings: the answer of /api/buildings/{tileset}
// (viewer_buildings.jl) and what the viewer shows of it — the buildings
// flooded in a frame, how many over the event, the depths at a time in
// classes, and each building's colour. Pure (no DOM): test/buildings.test.js.

/**
 * Depth classes at a building (m; the flood threshold is their lower edge):
 * a sequential pink–purple ramp (ColorBrewer RdPu, its darker steps), light to
 * dark with depth — a hue neither the blue water nor roofs have (an orange ramp's
 * light steps looked like tiled roofs). A building below the threshold is drawn
 * lighter (DRY), one off the mesh keeps its own colours.
 */
export const DEPTH_CLASSES = [
  { upTo: 0.3, color: '#fa9fb5' },
  { upTo: 0.6, color: '#f768a1' },
  { upTo: 1.0, color: '#dd3497' },
  { upTo: 2.0, color: '#ae017e' },
  { upTo: Infinity, color: '#7a0177' },
];
/** A building on the mesh below the threshold: mixed half-way to light grey, so the flooded ones stand out. */
export const DRY = { color: '#e6e6e6', alpha: 128 };
/** How much of a depth class's colour is mixed over a flooded building's own (0–255). */
export const FLOODED_ALPHA = 235;

/** The class (0-based) of a depth at or above `threshold`; -1 below it or unknown. */
export function depthClass(d, threshold) {
  if (!(Number.isFinite(d) && d >= threshold)) return -1;
  for (let c = 0; c < DEPTH_CLASSES.length; c++) if (d < DEPTH_CLASSES[c].upTo) return c;
  return DEPTH_CLASSES.length - 1;
}

/** The classes' labels for a threshold: "0.10–0.30 m", …, "> 2 m" (a class below the threshold is left out). */
export function classLabels(threshold) {
  const f = v => (v < 1 ? v.toFixed(2) : String(v));
  const out = [];
  let lo = threshold;
  for (const c of DEPTH_CLASSES) {
    if (c.upTo <= threshold) continue;
    out.push(Number.isFinite(c.upTo) ? `${f(lo)}–${f(c.upTo)} m` : `≥ ${f(lo)} m`);
    lo = c.upTo;
  }
  return out;
}

/**
 * A text field of the buildings' CSV, quoted; a value a spreadsheet would read as a formula
 * (starting with = + - @, a tab or a carriage return: names and ids come from OpenStreetMap
 * or a tileset, which anyone may have edited) gets a leading ' so it stays text.
 */
export function csvText(s) {
  let t = String(s ?? '');
  if (/^[=+\-@\t\r]/.test(t)) t = `'${t}`;
  return `"${t.replace(/"/g, '""')}"`;
}

/**
 * The frame of `times` (ascending, s) to show at time `t`: the last at or before it (the state
 * the buildings' depths were read for), the first if `t` is earlier; -1 without frames or time.
 * By time, not by index: a live run's frame list changes (interior frames dropped, new ones
 * after the buildings were read), so the viewer's frame k is not the buildings' frame k.
 */
export function frameAtTime(times, t) {
  const n = times?.length ?? 0;
  if (!n || !Number.isFinite(t)) return -1;
  const tol = 1e-6 * Math.max(1, Math.abs(t));
  let lo = 0, hi = n - 1;
  if (t < times[0] - tol) return 0;
  while (lo < hi) {                                   // the last index with times[i] ≤ t (+ tol)
    const mid = (lo + hi + 1) >> 1;
    if (times[mid] <= t + tol) lo = mid; else hi = mid - 1;
  }
  return lo;
}

const hexRgb = h => [1, 3, 5].map(i => parseInt(h.slice(i, i + 2), 16));
const DRY_RGBA = [...hexRgb(DRY.color), DRY.alpha];

export class Buildings {
  /** @param a the /api/buildings answer (status "ready") */
  constructor(a) {
    this.n = a.n;
    this.t = Float64Array.from(a.t);
    this.nFrames = this.t.length;
    this.depth = Float32Array.from(a.depth, v => (v === null ? NaN : v));     // frame-major
    if (this.depth.length !== this.n * this.nFrames) throw new Error('buildings: depth has the wrong length');
    this.featureId = a.feature_id;
    this.name = a.name; this.cls = a.class;
    this.height = a.height_m; this.ground = a.ground_elev_m; this.area = a.area_m2;
    this.lon = a.lon; this.lat = a.lat; this.nCells = a.n_cells;
    this.index = new Map(a.feature_id.map((id, b) => [id, b]));
    this.rgba = DEPTH_CLASSES.map(c => [...hexRgb(c.color), FLOODED_ALPHA]);
  }

  /** The frame (of these data) to show at time `t` (s): `frameAtTime`. */
  frameAt(t) { return frameAtTime(this.t, t); }

  /** Depth at building b (0-based) in frame k; NaN if unknown. */
  depthAt(b, k) { return this.depth[k * this.n + b]; }

  /** The largest depth at building b over the run. */
  maxDepth(b) {
    let m = -Infinity;
    for (let k = 0; k < this.nFrames; k++) { const d = this.depthAt(b, k); if (d > m) m = d; }
    return m === -Infinity ? NaN : m;
  }

  /** How many buildings are flooded (depth ≥ threshold) in each frame: Int32Array(nFrames). */
  floodedCounts(threshold) {
    const out = new Int32Array(this.nFrames);
    for (let k = 0; k < this.nFrames; k++) {
      let c = 0;
      const o = k * this.n;
      for (let b = 0; b < this.n; b++) if (this.depth[o + b] >= threshold) c++;
      out[k] = c;
    }
    return out;
  }

  /** How many are flooded at some frame. */
  everFlooded(threshold) {
    let c = 0;
    for (let b = 0; b < this.n; b++) {
      for (let k = 0; k < this.nFrames; k++) if (this.depth[k * this.n + b] >= threshold) { c++; break; }
    }
    return c;
  }

  /** Buildings per depth class in frame k (classes as `classLabels(threshold)`). */
  histogram(k, threshold) {
    const labels = classLabels(threshold), first = DEPTH_CLASSES.length - labels.length;
    const out = new Array(labels.length).fill(0);
    const o = k * this.n;
    for (let b = 0; b < this.n; b++) {
      const c = depthClass(this.depth[o + b], threshold);
      if (c >= 0) out[Math.max(c - first, 0)]++;
    }
    return out;
  }

  /** How many buildings have any cells (are on the mesh). */
  onMesh() { let c = 0; for (const v of this.nCells) if (v > 0) c++; return c; }

  /**
   * A colouring for the engines: feature id → [r, g, b, a] (0–255; a = how much is
   * mixed over the building's own colours) of its depth class in frame k, DRY below
   * the threshold, or null (its own colours: off the mesh, depth unknown, or not a
   * building of this layer). `dry = false`: dry buildings keep their own colours.
   */
  colouring(k, threshold, { dry = true } = {}) {
    const kk = Math.max(0, Math.min(this.nFrames - 1, k));
    return id => {
      const b = this.index.get(id);
      if (b === undefined) return null;
      const d = this.depthAt(b, kk);
      if (!Number.isFinite(d)) return null;
      const c = depthClass(d, threshold);
      return c >= 0 ? this.rgba[c] : dry ? DRY_RGBA : null;
    };
  }
}
