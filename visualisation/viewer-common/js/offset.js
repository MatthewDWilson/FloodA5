// offset.js — diagnostics of the vertical offset between the model's heights and
// a basemap's (pure: no engine, no DOM; tested in test/offset.test.js).
//
// The viewer adds one offset to every height (app.js "Vertical offset"); it is
// estimated as a quantile of (basemap height − cell bed) at sample cells. These
// diagnostics say whether one number can be right for a domain: a plane fitted
// to the samples (a trend: geoid slope, a datum tilt), the spread left around
// it (trees, buildings, banks), and the samples grouped by the detail of the 3D
// tiles they came from (coarse tiles sag below the surface).

const DEG = Math.PI / 180;
const R_EARTH = 6371000;

/** Local east/north metres of (lon, lat) from (lon0, lat0) (equirectangular; fine for a domain). */
export function localXY(lon, lat, lon0, lat0) {
  return { x: (lon - lon0) * DEG * R_EARTH * Math.cos(lat0 * DEG), y: (lat - lat0) * DEG * R_EARTH };
}

/** Quantile q of the finite values (linear interpolation; NaN if none). */
export function quantile(values, q) {
  const v = Array.from(values).filter(Number.isFinite).sort((a, b) => a - b);
  if (!v.length) return NaN;
  const p = Math.min(Math.max(q, 0), 1) * (v.length - 1), i = Math.floor(p), f = p - i;
  return i + 1 < v.length ? v[i] * (1 - f) + v[i + 1] * f : v[i];
}

/**
 * Least-squares plane z = a + b·x + c·y through points [{x, y, z}] (weights w,
 * default 1). Returns {a, b, c, n} or null (fewer than 3 points, or collinear).
 */
export function fitPlane(pts) {
  let S = 0, Sx = 0, Sy = 0, Sz = 0, Sxx = 0, Sxy = 0, Syy = 0, Sxz = 0, Syz = 0, n = 0;
  for (const p of pts) {
    if (!(Number.isFinite(p.x) && Number.isFinite(p.y) && Number.isFinite(p.z))) continue;
    const w = p.w ?? 1;
    S += w; Sx += w * p.x; Sy += w * p.y; Sz += w * p.z;
    Sxx += w * p.x * p.x; Sxy += w * p.x * p.y; Syy += w * p.y * p.y; Sxz += w * p.x * p.z; Syz += w * p.y * p.z;
    n++;
  }
  if (n < 3) return null;
  // centred normal equations
  const mx = Sx / S, my = Sy / S, mz = Sz / S;
  const cxx = Sxx / S - mx * mx, cxy = Sxy / S - mx * my, cyy = Syy / S - my * my;
  const cxz = Sxz / S - mx * mz, cyz = Syz / S - my * mz;
  const det = cxx * cyy - cxy * cxy;
  if (!(Math.abs(det) > 1e-12 * Math.max(cxx * cyy, 1e-300))) return null;
  const b = (cxz * cyy - cyz * cxy) / det, c = (cyz * cxx - cxz * cxy) / det;
  return { a: mz - b * mx - c * my, b, c, n };
}

/** The plane's value at (x, y). */
export const planeAt = (pl, x, y) => pl.a + pl.b * x + pl.c * y;

/**
 * Samples split into nb × nb blocks over their extent; per block the q-quantile
 * of z (the ground under trees and buildings, for q < 0.5) at the block's mean
 * position. Blocks with fewer than minN samples are left out.
 */
export function blockQuantiles(pts, { nb = 4, q = 0.3, minN = 5 } = {}) {
  const ok = pts.filter(p => Number.isFinite(p.x) && Number.isFinite(p.y) && Number.isFinite(p.z));
  if (!ok.length) return [];
  let x0 = Infinity, x1 = -Infinity, y0 = Infinity, y1 = -Infinity;
  for (const p of ok) { x0 = Math.min(x0, p.x); x1 = Math.max(x1, p.x); y0 = Math.min(y0, p.y); y1 = Math.max(y1, p.y); }
  const wx = (x1 - x0) / nb || 1, wy = (y1 - y0) / nb || 1;
  const cells = new Map();
  for (const p of ok) {
    const i = Math.min(nb - 1, Math.floor((p.x - x0) / wx)), j = Math.min(nb - 1, Math.floor((p.y - y0) / wy));
    const k = j * nb + i;
    if (!cells.has(k)) cells.set(k, []);
    cells.get(k).push(p);
  }
  const out = [];
  for (const [k, list] of cells) {
    if (list.length < minN) continue;
    const sx = list.reduce((s, p) => s + p.x, 0), sy = list.reduce((s, p) => s + p.y, 0);
    out.push({ i: k % nb, j: Math.floor(k / nb), n: list.length, x: sx / list.length, y: sy / list.length,
               z: quantile(list.map(p => p.z), q) });
  }
  return out.sort((a, b) => a.j - b.j || a.i - b.i);
}

/** Tile-detail classes (geometric error, m) for grouping samples. */
export const DETAIL_BINS = [4, 16, 64];

/**
 * The samples on the finest 3D tiles hit, for the estimate: coarse tiles sag or
 * bulge by metres (Alzette, 3DGeo-Tiles: ≤ 4 m tiles 47.8 m, 4–16 m 46.0 m, all
 * 45.2 m against the pipeline's 47.9 m). Detail classes are added from the finest
 * until at least min(minN, half the samples with a known detail) are in; samples
 * without a detail (terrain, not 3D tiles) are all kept. Returns
 * {samples, maxDetail} (maxDetail: the coarsest class taken, Infinity = all).
 */
export function finestSamples(samples, { minN = 30 } = {}) {
  const good = samples.filter(s => Number.isFinite(s.h) && Number.isFinite(s.bed));
  const known = good.filter(s => Number.isFinite(s.detail));
  if (known.length < good.length || !known.length) return { samples: good, maxDetail: Infinity };
  const need = Math.min(minN, Math.ceil(known.length / 2));
  for (const b of DETAIL_BINS) {
    const sel = known.filter(s => s.detail <= b);
    if (sel.length >= need) return { samples: sel, maxDetail: b };
  }
  return { samples: good, maxDetail: Infinity };
}

function detailLabel(k) {
  const b = DETAIL_BINS;
  return k === 0 ? `≤ ${b[0]} m` : k === b.length ? `> ${b[b.length - 1]} m` : `${b[k - 1]}–${b[k]} m`;
}

/**
 * Diagnostics of offset samples [{lon, lat, bed, h, detail?}] (h = basemap
 * height, detail = the geometric error of the 3D tile hit, m; NaN unknown):
 *   n, the quantiles of d = h − bed (p10, p30, p50, p90),
 *   plane: fitted to the blocks' q-quantiles (the ground trend): slope (m/km),
 *     its direction (° clockwise from north, uphill), the change across the
 *     samples' extent, and the blocks;
 *   planeAll: the plane through every sample (least squares, for comparison);
 *   spread: p90 − p10 of d, and of d minus the ground plane;
 *   byDetail: [{label, n, p30, p50}] per tile-detail class (when known).
 */
export function offsetDiagnostics(samples, { q = 0.3, nb = 4 } = {}) {
  const good = samples.filter(s => Number.isFinite(s.h) && Number.isFinite(s.bed));
  const out = { n: good.length, of: samples.length, q };
  if (!good.length) return out;
  let lon0 = 0, lat0 = 0;
  for (const s of good) { lon0 += s.lon; lat0 += s.lat; }
  lon0 /= good.length; lat0 /= good.length;
  const pts = good.map(s => ({ ...localXY(s.lon, s.lat, lon0, lat0), z: s.h - s.bed, detail: s.detail }));
  const d = pts.map(p => p.z);
  Object.assign(out, { origin: { lon: lon0, lat: lat0 }, p10: quantile(d, 0.1), p30: quantile(d, 0.3),
                       p50: quantile(d, 0.5), p90: quantile(d, 0.9) });
  let x0 = Infinity, x1 = -Infinity, y0 = Infinity, y1 = -Infinity;
  for (const p of pts) { x0 = Math.min(x0, p.x); x1 = Math.max(x1, p.x); y0 = Math.min(y0, p.y); y1 = Math.max(y1, p.y); }
  out.extent = { ew: x1 - x0, ns: y1 - y0 };
  const describe = pl => {
    if (!pl) return null;
    const g = Math.hypot(pl.b, pl.c);
    const corners = [[x0, y0], [x1, y0], [x0, y1], [x1, y1]].map(([x, y]) => planeAt(pl, x, y));
    return { a: pl.a, b: pl.b, c: pl.c, slope: g * 1000, toward: (Math.atan2(pl.b, pl.c) / DEG + 360) % 360,
             change: Math.max(...corners) - Math.min(...corners), atCentre: pl.a };
  };
  const blocks = blockQuantiles(pts, { nb, q });
  out.blocks = blocks;
  const ground = blocks.length >= 3 ? fitPlane(blocks) : null;
  out.plane = describe(ground);
  out.planeAll = describe(fitPlane(pts));
  out.spread = { before: out.p90 - out.p10 };
  if (ground) {
    const r = pts.map(p => p.z - planeAt(ground, p.x, p.y));
    out.spread.after = quantile(r, 0.9) - quantile(r, 0.1);
  }
  if (pts.some(p => Number.isFinite(p.detail))) {
    const groups = DETAIL_BINS.map(() => []).concat([[]]);
    for (const p of pts) {
      if (!Number.isFinite(p.detail)) continue;
      let k = DETAIL_BINS.findIndex(b => p.detail <= b);
      if (k < 0) k = DETAIL_BINS.length;
      groups[k].push(p.z);
    }
    out.byDetail = groups.map((g, k) => ({ label: detailLabel(k), n: g.length, p30: quantile(g, 0.3), p50: quantile(g, 0.5) }))
      .filter(g => g.n);
  }
  return out;
}

const f1 = v => (Number.isFinite(v) ? v.toFixed(1) : '–');
const f2 = v => (Number.isFinite(v) ? v.toFixed(2) : '–');

/** The diagnostics as log lines. */
export function diagnosticsLines(dg) {
  if (!dg || !dg.n) return ['Offset diagnostics: no samples.'];
  const L = [];
  const km = v => (v / 1000).toFixed(1);
  L.push(`Offset diagnostics: ${dg.n} of ${dg.of} samples over ${km(dg.extent.ew)} × ${km(dg.extent.ns)} km; ` +
         `basemap − bed p10 ${f1(dg.p10)}, p30 ${f1(dg.p30)}, p50 ${f1(dg.p50)}, p90 ${f1(dg.p90)} m.`);
  if (dg.plane) {
    L.push(`Ground trend (plane through the q${Math.round(dg.q * 100)} of ${dg.blocks.length} blocks): ` +
           `${f2(dg.plane.slope)} m/km rising toward ${dg.plane.toward.toFixed(0)}°, ` +
           `${f1(dg.plane.change)} m across the samples; spread p10–p90 ${f1(dg.spread.before)} → ${f1(dg.spread.after)} m without it.`);
  } else L.push('Ground trend: too few blocks with samples for a plane.');
  if (dg.planeAll) L.push(`(Plane through all samples: ${f2(dg.planeAll.slope)} m/km toward ${dg.planeAll.toward.toFixed(0)}°.)`);
  if (dg.byDetail) {
    L.push('By tile detail (geometric error): ' +
           dg.byDetail.map(g => `${g.label}: ${g.n} samples, p30 ${f1(g.p30)}, p50 ${f1(g.p50)} m`).join('; ') + '.');
  }
  return L;
}

/** The samples as CSV (lon, lat, bed, basemap height, difference, tile detail). */
export function samplesCsv(samples, meta = {}) {
  const head = Object.entries(meta).map(([k, v]) => `# ${k}: ${v}`);
  const rows = samples.map(s => [s.cell ?? '', s.lon.toFixed(7), s.lat.toFixed(7), f2(s.bed), f2(s.h),
                                 f2(s.h - s.bed), Number.isFinite(s.detail) ? s.detail.toFixed(2) : ''].join(','));
  return [...head, 'cell,lon,lat,bed_m,basemap_m,basemap_minus_bed_m,tile_geometric_error_m', ...rows].join('\n') + '\n';
}
