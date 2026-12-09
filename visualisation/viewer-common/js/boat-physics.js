// boat-physics.js — boat mode's engine-independent part (0.9.4): the water
// surface under a hull, the plane fitted to it, and the boat's drift with the
// flow. Pure functions of the frame shown; no three.js, no DOM. The rendering
// and the controls are the engine's (giro3d/js/boat.js).
//
// Coordinates: longitude/latitude in degrees; local displacements in metres
// east (e) and north (n); a heading is radians clockwise from north. Heights
// are what the water shader draws (surface.js): mode 0 (water level) datum +
// depth, mode 1 (exaggerated) bed + depth × exag, plus the vertical offset;
// with the smooth surface, the cell's fan of triangles between its centre
// (its own level) and its corners (geometry.js cornerValues).
//
// The boat reads the flow (the frame's water depth, vel_u east, vel_v north)
// and never changes it.

import { WGS84_A, WGS84_E2 } from './geometry.js';

const DEG = Math.PI / 180;

/** Boat parameters (metres, seconds, radians). */
export const BOAT_DEFAULTS = {
  length: 5.5,          // overall length (the RIB, boat v2; was 4.4): the bow and stern samples, the model's size
  beam: 2.3,            // overall beam, the collar's included (was 1.9): the port and starboard samples
  thrust: 4.0,          // m/s² at full throttle (speed through the water → thrust × drag = 8 m/s, a rescue RIB;
                        // 0.9.7: was 3 m/s, too little to see against a 2 m/s current from the chase camera)
  reverse: 0.4,         // astern: this fraction of the thrust
  drag: 2.0,            // s: the time the boat takes to follow the current (and the thrust)
  turnRate: 0.8,        // rad/s at full helm
  maxTilt: 15 * DEG,    // pitch and roll limit
  heaveTau: 0.25,       // s: smoothing of the height (cell steps are abrupt)
  tiltTau: 0.4,         // s: smoothing of pitch and roll
  maxStep: 0.1,         // s: longest time step (slow frames are split)
  dryThrust: 0.3,       // the thrust left on a dry cell (poling off: only to reach the water)
};

/** Metres per degree of longitude and latitude at `lat` (WGS84). */
export function metresPerDegree(lat) {
  const s = Math.sin(lat * DEG), w = Math.sqrt(1 - WGS84_E2 * s * s);
  const N = WGS84_A / w, M = WGS84_A * (1 - WGS84_E2) / (w * w * w);
  return { mx: N * Math.cos(lat * DEG) * DEG, my: M * DEG };
}

/** The point `e` metres east and `n` metres north of (lon, lat). */
export function offsetLonLat(lon, lat, e, n) {
  const { mx, my } = metresPerDegree(lat);
  return { lon: lon + e / mx, lat: lat + n / my };
}

/** Unit vector of heading h in (east, north). */
export const headingVector = h => [Math.sin(h), Math.cos(h)];

/** Heading (radians clockwise from north) of an east/north vector. */
export const headingOf = (e, n) => Math.atan2(e, n);

/**
 * Barycentric weights of (lon, lat) in cell c's fan (the triangles from its
 * centre to each side, as geometry.js buildSurface draws them).
 * @returns {{a: number, b: number, w: number[]}} a, b: the side's mesh
 *   vertices; w: the weights of the centre, a and b (sum 1). null if the
 *   cell is degenerate.
 */
export function fanWeights(mesh, c, lon, lat) {
  const a0 = mesh.offsets[c], b0 = mesh.offsets[c + 1], k = b0 - a0;
  let cx = 0, cy = 0;
  for (let v = a0; v < b0; v++) { cx += mesh.dlon[v]; cy += mesh.dlat[v]; }
  cx /= k; cy /= k;
  const sx = Math.cos((mesh.originLat + cy) * DEG);          // (east and north on the same scale)
  const px = (lon - mesh.originLon - cx) * sx, py = lat - mesh.originLat - cy;
  let best = null, bestMin = -Infinity;
  for (let v = a0; v < b0; v++) {
    const u = v + 1 < b0 ? v + 1 : a0;
    const ax = (mesh.dlon[v] - cx) * sx, ay = mesh.dlat[v] - cy;
    const bx = (mesh.dlon[u] - cx) * sx, by = mesh.dlat[u] - cy;
    const det = ax * by - ay * bx;
    if (Math.abs(det) < 1e-30) continue;
    const wa = (px * by - py * bx) / det, wb = (ax * py - ay * px) / det, w0 = 1 - wa - wb;
    const m = Math.min(w0, wa, wb);
    if (m > bestMin) { bestMin = m; best = { a: v, b: u, w: [w0, wa, wb] }; }
    if (m >= 0) break;
  }
  return best;
}

/** Level of cell c as the shader draws it (no offset); NaN where it has none. */
export function cellLevel(view, c) {
  const d = depthOf(view, c);
  if (view.mode === 1) return bedOf(view, c) + d * (view.exag ?? 1);
  return view.mesh.base[c] + d;
}

/**
 * Depth of cell c as drawn: during smooth playback (interp.js) the shader
 * blends two frames linearly, view.blend = {w (the second frame's weight),
 * depth (the second frame's), values (its corner values, smooth surface)}.
 */
export function depthOf(view, c) {
  const d = view.depth ? view.depth[c] : NaN, b = view.blend;
  if (!b || !(b.w > 0) || !b.depth) return d;
  return b.w >= 1 ? b.depth[c] : d + (b.depth[c] - d) * b.w;
}

/** The bed of cell c (the elevation; the depth datum where that is missing). */
export function bedOf(view, c) {
  const e = view.mesh.elevation[c];
  return Number.isFinite(e) ? e : view.mesh.base[c];
}

/**
 * The water surface at (lon, lat) for `view`:
 *   view = {mesh, locator (geometry.js CellLocator), depth (the frame's),
 *           wet (threshold, m), mode (0|1), exag, offset,
 *           smooth: {corners (cornerIndex), values (cornerValues' data)} | null,
 *           blend: {w, depth, values} | null (smooth playback: depthOf)}
 * @returns {{cell, depth, wet, level, subgrid}} | null outside the mesh.
 *   Wet: depth ≥ the threshold. A dry cell's level is its bed (+ offset):
 *   where a grounded hull rests. Sub-grid (SGS) cells: the water level
 *   (datum + depth) can be below the cell's mean bed — water in a channel
 *   narrower than the cell, drawn under the bed surface. The boat floats
 *   there all the same, at the level drawn (subgrid: true), as decided
 *   2026-12-02 (0.9.4 refused such cells).
 */
export function waterLevelAt(view, lon, lat) {
  const c = view.locator.find(lon, lat);
  if (c < 0) return null;
  const d = depthOf(view, c);
  const off = view.offset || 0;
  if (!(d >= view.wet)) return { cell: c, depth: Number.isFinite(d) ? d : 0, wet: false, level: bedOf(view, c) + off };
  let level = cellLevel(view, c);
  const subgrid = view.mode !== 1 && level < bedOf(view, c);
  const sm = view.smooth;
  if (sm && sm.corners && sm.values) {
    const f = fanWeights(view.mesh, c, lon, lat);
    if (f) {
      const vc = sm.corners.vertexCorner;
      const ka = vc[f.a + c + 1], kb = vc[f.b + c + 1];      // (buildSurface: ring vertex v of cell c is v + c + 1)
      const b = view.blend && view.blend.w > 0 ? view.blend : null;
      const la = cornerLevel(view, sm.values, ka, b), lb = cornerLevel(view, sm.values, kb, b);
      if (Number.isFinite(la) && Number.isFinite(lb)) level = f.w[0] * level + f.w[1] * la + f.w[2] * lb;
    }
  }
  return { cell: c, depth: d, wet: true, level: level + off, subgrid };
}

function cornerLevel(view, values, k, blend) {
  if (!(k >= 0)) return NaN;
  const one = v => (view.mode === 1 ? v[4 * k + 1] + v[4 * k + 2] * (view.exag ?? 1) : v[4 * k]);
  const a = one(values);
  if (!blend || !blend.values) return a;
  if (blend.w >= 1) return one(blend.values);
  // as the shader (surface.js fa5Pick): blended where both frames have wet cells at the corner, else the wet one's
  const wetAt = v => v[4 * k] !== 0 || v[4 * k + 1] !== 0 || v[4 * k + 2] !== 0 || v[4 * k + 3] !== 0;
  const wetA = wetAt(values), wetB = wetAt(blend.values);
  if (wetA === wetB) return a + (one(blend.values) - a) * blend.w;
  return wetA ? a : one(blend.values);
}

/** The hull's sample points as east/north offsets (m): centre, bow, stern, port, starboard. */
export function hullPoints(heading, length = BOAT_DEFAULTS.length, beam = BOAT_DEFAULTS.beam) {
  const [fe, fn] = headingVector(heading), re = fn, rn = -fe;   // forward; starboard (right)
  const l = length / 2, b = beam / 2;
  return [[0, 0], [fe * l, fn * l], [-fe * l, -fn * l], [-re * b, -rn * b], [re * b, rn * b]];
}

/**
 * Least-squares plane z = z0 + gx·x + gy·y through points [x, y, z]
 * (x east, y north, m). Fewer than three points, or points on a line: flat
 * (gx = gy = 0) at their mean.
 */
export function fitPlane(pts) {
  const n = pts.length;
  if (!n) return null;
  let mx = 0, my = 0, mz = 0;
  for (const [x, y, z] of pts) { mx += x; my += y; mz += z; }
  mx /= n; my /= n; mz /= n;
  let sxx = 0, sxy = 0, syy = 0, sxz = 0, syz = 0;
  for (const [x0, y0, z0] of pts) {
    const x = x0 - mx, y = y0 - my, z = z0 - mz;
    sxx += x * x; sxy += x * y; syy += y * y; sxz += x * z; syz += y * z;
  }
  const det = sxx * syy - sxy * sxy;
  if (n < 3 || det <= 1e-9 * Math.max(sxx * syy, 1e-12)) return { z0: mz, gx: 0, gy: 0, mean: mz };
  const gx = (sxz * syy - syz * sxy) / det, gy = (syz * sxx - sxz * sxy) / det;
  return { z0: mz - gx * mx - gy * my, gx, gy, mean: mz };
}

/**
 * The water under a hull at (lon, lat) with `heading`: the level at its
 * centre from the fitted plane (or the mean), the slopes, and whether it
 * floats. Dry and outside samples are left out; afloat = the centre is wet.
 * @returns {{afloat, level, gx, gy, pitch, roll, cell, depth, nWet, subgrid}} | null outside the mesh
 */
export function sampleHull(view, lon, lat, heading, p = BOAT_DEFAULTS) {
  const centre = waterLevelAt(view, lon, lat);
  if (!centre) return null;
  const pts = [];
  for (const [e, n] of hullPoints(heading, p.length, p.beam)) {
    const q = offsetLonLat(lon, lat, e, n), s = waterLevelAt(view, q.lon, q.lat);
    if (s && s.wet && Number.isFinite(s.level)) pts.push([e, n, s.level]);
  }
  if (!centre.wet || pts.length === 0) {
    return { afloat: false, level: centre.level, gx: 0, gy: 0, pitch: 0, roll: 0,
             cell: centre.cell, depth: centre.depth, nWet: pts.length, subgrid: false };
  }
  const pl = fitPlane(pts);
  const { pitch, roll } = attitude(pl.gx, pl.gy, heading, p.maxTilt);
  return { afloat: true, level: pl.z0, gx: pl.gx, gy: pl.gy, pitch, roll,
           cell: centre.cell, depth: centre.depth, nWet: pts.length, subgrid: !!centre.subgrid };
}

/** Pitch (bow up +) and roll (starboard side up +) of a hull on the plane with slopes (gx, gy), clamped to ±maxTilt. */
export function attitude(gx, gy, heading, maxTilt = BOAT_DEFAULTS.maxTilt) {
  const [fe, fn] = headingVector(heading);
  const clamp = x => Math.max(-maxTilt, Math.min(maxTilt, x));
  return { pitch: clamp(Math.atan(gx * fe + gy * fn)), roll: clamp(Math.atan(gx * fn - gy * fe)) };
}

/** Exponential smoothing of x toward `target` over time constant tau (s). */
export function relax(x, target, dt, tau) {
  if (!Number.isFinite(x) || !(tau > 0)) return target;
  return target + (x - target) * Math.exp(-dt / tau);
}

/** A boat's state: position, heading, velocity over the ground (m/s east, north). */
export function newBoat(lon, lat, heading = 0) {
  return { lon, lat, heading, ve: 0, vn: 0, grounded: false };
}

/**
 * Advance `boat` by dt seconds (in steps of at most p.maxStep).
 *   input: {throttle −1…1, steer −1…1 (+ to starboard)}
 *   env:   {flowAt(lon, lat) → [u, v] (m/s east, north) | null,
 *           isWet(lon, lat) → bool, cellAt(lon, lat) → cell | −1 (optional)}
 * The boat's velocity relaxes over p.drag seconds toward the current plus
 * the thrust's contribution (dv/dt = (u − v)/drag + thrust·forward, integrated
 * exactly over each step). A move may stay in the boat's cell or enter a wet
 * one; into a dry cell or out of the mesh it is refused (the boat slides
 * along the bank if one component is free, else stops) and the boat grounds.
 * A boat left dry (the water receded) does not drift; it can be poled (a
 * fraction of the thrust) within its cell into a wet neighbour.
 * @returns the boat (mutated)
 */
export function stepBoat(boat, input, env, dt, p = BOAT_DEFAULTS) {
  if (!(dt > 0)) return boat;
  const nSteps = Math.ceil(dt / p.maxStep), h = dt / nSteps;
  for (let k = 0; k < nSteps; k++) step1(boat, input, env, h, p);
  return boat;
}

function step1(boat, input, env, dt, p) {
  const steer = clamp1(input.steer || 0), throttle = clamp1(input.throttle || 0);
  boat.heading = wrapAngle(boat.heading + steer * p.turnRate * dt);
  const hereWet = env.isWet(boat.lon, boat.lat);
  const flow = hereWet ? env.flowAt(boat.lon, boat.lat) : null;
  const u = flow && Number.isFinite(flow[0]) ? flow[0] : 0, v = flow && Number.isFinite(flow[1]) ? flow[1] : 0;
  const a = (throttle >= 0 ? throttle * p.thrust : throttle * p.thrust * p.reverse) * (hereWet ? 1 : p.dryThrust);
  const [fe, fn] = headingVector(boat.heading);
  // steady state: the current plus the thrust's speed through the water
  const te = u + a * p.drag * fe, tn = v + a * p.drag * fn;
  const f = Math.exp(-dt / p.drag);
  const ve0 = boat.ve, vn0 = boat.vn;
  const ve1 = te + (ve0 - te) * f, vn1 = tn + (vn0 - tn) * f;
  // displacement over the step: the exact integral of the relaxing velocity
  const g = p.drag * (1 - f);
  const de = te * dt + (ve0 - te) * g, dn = tn * dt + (vn0 - tn) * g;
  // a move may stay in the boat's cell, or enter a wet one
  const here = env.cellAt ? env.cellAt(boat.lon, boat.lat) : -2;
  const tryMove = (e, n) => {
    const q = offsetLonLat(boat.lon, boat.lat, e, n);
    if (here >= 0) {
      const c = env.cellAt(q.lon, q.lat);
      if (c === here) return q;
      if (c < 0) return null;
    }
    return env.isWet(q.lon, q.lat) ? q : null;
  };
  let q = tryMove(de, dn), ve = ve1, vn = vn1, blocked = false;
  if (!q) {
    // against a bank: keep the free component (slide along it), else stop
    blocked = true;
    const qe = de ? tryMove(de, 0) : null, qn = dn ? tryMove(0, dn) : null;
    if (qe && (!qn || Math.abs(de) >= Math.abs(dn))) { q = qe; vn = 0; }
    else if (qn) { q = qn; ve = 0; }
  }
  if (q) { boat.lon = q.lon; boat.lat = q.lat; boat.ve = ve; boat.vn = vn; }
  else { boat.ve = 0; boat.vn = 0; }
  // grounded: dry under the hull, or pressed against a bank within the last half second
  boat.contact = blocked ? 0.5 : Math.max((boat.contact || 0) - dt, 0);
  boat.grounded = boat.contact > 0 || !env.isWet(boat.lon, boat.lat);
  return boat;
}

const clamp1 = x => Math.max(-1, Math.min(1, x));

/** Angle wrapped to (−π, π]. */
export function wrapAngle(a) {
  a = (a + Math.PI) % (2 * Math.PI);
  if (a <= 0) a += 2 * Math.PI;
  return a - Math.PI;
}

/**
 * A cell to start in: the wet cell nearest (lon, lat) with at least
 * `prefer` metres of water and good(i) (optional), else the nearest wet
 * cell; else, with no
 * (lon, lat), the deepest. The cells' centres: geometry.js cellCentres.
 * @returns cell index, or −1 if nothing is wet
 */
export function startCell(depth, centres, wet, lon, lat, prefer = 0.5, good = null) {
  const n = depth.length;
  let deep = -1, dDeep = -Infinity, near = -1, dNear = Infinity, nearWet = -1, dNearWet = Infinity;
  const have = Number.isFinite(lon) && Number.isFinite(lat);
  const cx = have ? Math.cos(lat * DEG) : 1;
  for (let i = 0; i < n; i++) {
    const d = depth[i];
    if (!(d >= wet)) continue;
    if (d > dDeep) { dDeep = d; deep = i; }
    if (!have) continue;
    const x = (centres.lon[i] - lon) * cx, y = centres.lat[i] - lat, r = x * x + y * y;
    if (r < dNearWet) { dNearWet = r; nearWet = i; }
    if (d >= prefer && r < dNear && (!good || good(i))) { dNear = r; near = i; }
  }
  return near >= 0 ? near : nearWet >= 0 ? nearWet : deep;
}
