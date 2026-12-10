// boat-effects.js — boat mode's effects, engine-independent and pure (boat
// v2): the outboard's pose from the helm and throttle, the hull's trim and
// heel, the wake's history and its ribbons, and the engine sound's
// parameters. No three.js, no DOM, no Web Audio: the engine draws (giro3d/js/
// boat.js, wake.js), viewer-common/js/boat-sound.js plays. Node tests:
// test/boat-effects.test.js.
//
// Units as boat-physics.js: metres, seconds, radians; headings clockwise
// from north; positions longitude/latitude in degrees.

import { relax, offsetLonLat, metresPerDegree, headingVector } from './boat-physics.js';

const DEG = Math.PI / 180;
const clamp = (x, a, b) => Math.max(a, Math.min(b, x));
const smoothstep = (a, b, x) => { const t = clamp((x - a) / (b - a), 0, 1); return t * t * (3 - 2 * t); };

/** Effect parameters. */
export const EFFECT_DEFAULTS = {
  helmMax: 30 * DEG,    // the outboard's steering angle at full helm
  helmTau: 0.15,        // s: the engine follows the helm
  trimOut: 6 * DEG,     // engine trimmed out (lower unit raised a little) when planing
  tiltUp: 55 * DEG,     // raised clear where the water is too shallow, or aground
  shallow: 0.6,         // m of water under which the engine is raised
  tiltTau: 0.7,         // s
  idle: 0.12,           // the engine's speed at idle (fraction of full)
  rpmTau: 0.45,         // s: the engine's speed follows the throttle
  propRev: 9,           // propeller revolutions per second drawn at full speed (slow enough not to alias)
  bowUp: 7 * DEG,       // the hull's trim at the hump (bow up)
  hump: 3.5,            // m/s through the water: the hump speed (most bow-up)
  planing: 7,           // m/s: planing; the trim settles to planeTrim × bowUp
  planeTrim: 0.4,
  heelMax: 8 * DEG,     // heel into a turn at full helm …
  heelSpeed: 6,         // … from this speed through the water up
  rideTau: 0.6,         // s: trim and heel settle
};

/** The outboard's state: steering yaw, tilt, engine speed (0…1), propeller angle. */
export function newEngine(p = EFFECT_DEFAULTS) {
  return { yaw: 0, tilt: 0, rpm: p.idle, prop: 0 };
}

/**
 * Advance the outboard by dt: it turns with the helm (steer + = to
 * starboard: the engine turns so that its propeller swings to port; yaw is
 * about the boat's up axis, right-handed, so negative), trims out when
 * planing, is raised where the water is shallow or the boat aground; the
 * engine speed follows the throttle (idle at 0), the propeller turns with it
 * (astern: backwards).
 *   input: {throttle −1…1, steer −1…1}; ctx: {depth (m), grounded, speed (m/s through the water)}
 */
export function stepEngine(e, input, ctx, dt, p = EFFECT_DEFAULTS) {
  if (!(dt > 0)) return e;
  const thr = clamp(+input.throttle || 0, -1, 1), steer = clamp(+input.steer || 0, -1, 1);
  e.yaw = relax(e.yaw, -steer * p.helmMax, dt, p.helmTau);
  const shallow = ctx.grounded || (Number.isFinite(ctx.depth) && ctx.depth < p.shallow);
  const trim = thr > 0 ? p.trimOut * smoothstep(p.hump, p.planing, ctx.speed || 0) : 0;
  e.tilt = relax(e.tilt, shallow ? p.tiltUp : trim, dt, p.tiltTau);
  e.rpm = relax(e.rpm, p.idle + (1 - p.idle) * Math.abs(thr), dt, p.rpmTau);
  // the propeller turns only in gear: ahead or astern
  const dir = thr > 0.02 ? 1 : thr < -0.02 ? -1 : 0;
  e.prop = (e.prop + dir * e.rpm * p.propRev * 2 * Math.PI * dt) % (2 * Math.PI);
  return e;
}

/**
 * The hull's ride: trim (bow up +, rad) from the speed through the water — up
 * to bowUp at the hump, settling to planeTrim × bowUp once planing — and heel
 * (starboard side up +) into the turn: a turn to starboard (steer > 0) lowers
 * the starboard side, more with speed.
 */
export function rideAttitude(speed, steer, p = EFFECT_DEFAULTS) {
  const v = Math.max(0, speed || 0);
  const rise = smoothstep(0, p.hump, v), settle = smoothstep(p.hump, p.planing, v);
  const trim = p.bowUp * rise * (1 - (1 - p.planeTrim) * settle);
  const heel = -p.heelMax * clamp(steer || 0, -1, 1) * Math.min(v / p.heelSpeed, 1);
  return { trim, heel };
}

// ---------------------------------------------------------------------------
// The wake
// ---------------------------------------------------------------------------

/** Wake parameters. */
export const WAKE_DEFAULTS = {
  interval: 0.2,        // s between recorded points
  maxAge: 20,           // s of history kept (the wake is gone by then)
  washHalf: 0.45,       // the wash's half-width at the stern, × beam
  washGrow: 0.22,       // m/s: the wash widens with age
  washSpeed: [0.3, 3],  // m/s through the water: the wash fades in over this
  kelvin: Math.asin(1 / 3),   // the Kelvin wake's half-angle (19.47°)
  armHalf: 0.5,         // m: an arm's half-width when made …
  armGrow: 0.06,        // m/s: … and its widening
  armSpeed: [2.5, 5],   // m/s: the arms fade in over this (only at speed) …
  armLife: 7,           // s: … and die away with age, e^(−age / armLife), sooner than the wash
  armMax: 45,           // m: the arms' lateral reach
  stern: 0.45,          // the stern behind the boat's centre, × length
};

/** An empty wake: its recorded points, oldest first. */
export function newWake() { return { pts: [] }; }

/**
 * Record the stern's position at time t (s): a point every p.interval, the
 * ones older than p.maxAge dropped; at most maxAge / interval + 2 kept.
 *   s: {lon, lat, heading, speed (m/s through the water), throttle}
 */
export function recordWake(w, t, s, p = WAKE_DEFAULTS) {
  const last = w.pts.at(-1);
  if (!last || t - last.t >= p.interval) w.pts.push({ t, lon: s.lon, lat: s.lat, heading: s.heading, speed: s.speed, throttle: s.throttle });
  let k = 0;
  while (k < w.pts.length && t - w.pts[k].t > p.maxAge) k++;
  const cap = Math.ceil(p.maxAge / p.interval) + 2;
  k = Math.max(k, w.pts.length - cap);
  if (k > 0) w.pts.splice(0, k);
  return w;
}

/** The wake drifts with the water: each point moved by the current there (flowAt(lon, lat) → [u, v] | null) over dt. */
export function advectWake(w, flowAt, dt) {
  if (!(dt > 0)) return w;
  for (const q of w.pts) {
    const f = flowAt(q.lon, q.lat);
    if (!f || !Number.isFinite(f[0]) || !Number.isFinite(f[1])) continue;
    const r = offsetLonLat(q.lon, q.lat, f[0] * dt, f[1] * dt);
    q.lon = r.lon; q.lat = r.lat;
  }
  return w;
}

/** How much of the wake is left at an age (s): 1 new, 0 at p.maxAge, smooth. */
export function wakeFade(age, p = WAKE_DEFAULTS) {
  const x = clamp(age / p.maxAge, 0, 1);
  return (1 - x) * (1 - x) * (1 + 2 * x) * (1 - 0.35 * x);
}

/** The stern's position: `p.stern × length` behind (lon, lat) along the heading. */
export function sternOf(lon, lat, heading, length, p = WAKE_DEFAULTS) {
  const [fe, fn] = headingVector(heading), d = p.stern * length;
  return offsetLonLat(lon, lat, -fe * d, -fn * d);
}

/** Buffers for wakeRibbons with room for maxPts points (+ the head). */
export function allocWake(maxPts = Math.ceil(WAKE_DEFAULTS.maxAge / WAKE_DEFAULTS.interval) + 3) {
  const nV = 7 * maxPts, nI = 6 * 4 * maxPts;      // per point: 3 across the wash, 2 + 2 across the arms
  return {
    maxPts, nVert: 0, nIdx: 0,
    lon: new Float64Array(nV), lat: new Float64Array(nV),
    age: new Float32Array(nV), side: new Float32Array(nV), cross: new Float32Array(nV),
    along: new Float32Array(nV), strength: new Float32Array(nV), kind: new Float32Array(nV),
    index: new Uint32Array(nI),
  };
}

/**
 * The wake's ribbons on the water, as vertices (lon, lat; the engine puts
 * them on the drawn surface) and triangles:
 *   - the wash (kind 0): behind the stern along the path, half-width
 *     washHalf × beam growing by washGrow per second of age; three vertices
 *     across (side −1, 0, 1);
 *   - the two arms of the Kelvin wake (kind 1): the waves made at a point
 *     spread sideways at speed × tan(19.47°), so at age a an arm is
 *     speed · a · tan(19.47°) to each side of where it was made (a V of
 *     half-angle 19.47° behind a boat on a straight course, and right on a
 *     curve or after a stop); two vertices across each (side −1, 1).
 * Per vertex: age (s), side, cross (m from the centre of its ribbon's
 * track), along (m along the path from the stern), strength (0…1: the wash
 * with the speed and throttle when made; the arms only at speed, dying away
 * over armLife seconds).
 *   head: the stern now {lon, lat, heading, speed, throttle}; now: time (s)
 * @returns out (nVert, nIdx set)
 */
export function wakeRibbons(w, head, now, beam, out, p = WAKE_DEFAULTS) {
  const pts = [{ ...head, t: now }];
  for (let k = w.pts.length - 1; k >= 0 && pts.length < out.maxPts; k--) pts.push(w.pts[k]);
  const n = pts.length;
  out.nVert = 0; out.nIdx = 0;
  if (n < 2) return out;
  const { mx, my } = metresPerDegree(head.lat);
  // along-path distances and the sideways direction (to starboard) at each point
  const along = new Float64Array(n), re = new Float64Array(n), rn = new Float64Array(n);
  for (let k = 1; k < n; k++) {
    along[k] = along[k - 1] + Math.hypot((pts[k].lon - pts[k - 1].lon) * mx, (pts[k].lat - pts[k - 1].lat) * my);
  }
  for (let k = 0; k < n; k++) {
    // the path's direction of travel (toward newer points): older → newer
    const a = pts[Math.min(k + 1, n - 1)], b = pts[Math.max(k - 1, 0)];
    let te = (b.lon - a.lon) * mx, tn = (b.lat - a.lat) * my;
    const l = Math.hypot(te, tn);
    if (l > 1e-6) { te /= l; tn /= l; } else { [te, tn] = headingVector(pts[k].heading); }
    re[k] = tn; rn[k] = -te;                       // starboard of the direction of travel
  }
  const tanK = Math.tan(p.kelvin);
  let v = 0;
  const put = (k, side, cross, kind, strength) => {
    const q = pts[k], o = offsetLonLat(q.lon, q.lat, re[k] * cross, rn[k] * cross);
    out.lon[v] = o.lon; out.lat[v] = o.lat; out.age[v] = now - q.t; out.side[v] = side;
    out.cross[v] = cross; out.along[v] = along[k]; out.kind[v] = kind; out.strength[v] = strength;
    return v++;
  };
  const strip = (first, across) => {           // quads between consecutive points, `across` vertices each
    for (let k = 0; k + 1 < n; k++) for (let j = 0; j + 1 < across; j++) {
      const a = first + k * across + j, b = a + across;
      out.index.set([a, b, a + 1, a + 1, b, b + 1], out.nIdx);
      out.nIdx += 6;
    }
  };
  // the wash
  const w0 = v;
  for (let k = 0; k < n; k++) {
    const age = now - pts[k].t, half = p.washHalf * beam + p.washGrow * age;
    const s = Math.max(smoothstep(p.washSpeed[0], p.washSpeed[1], pts[k].speed || 0), 0.6 * Math.max(pts[k].throttle || 0, 0));
    for (const side of [-1, 0, 1]) put(k, side, side * half, 0, s);
  }
  strip(w0, 3);
  // the arms, port (−) and starboard (+)
  for (const sgn of [-1, 1]) {
    const a0 = v;
    for (let k = 0; k < n; k++) {
      const age = now - pts[k].t, spd = Math.max(pts[k].speed || 0, 0);
      const mid = Math.min(p.washHalf * beam + spd * age * tanK, p.armMax), half = p.armHalf + p.armGrow * age;
      const s = smoothstep(p.armSpeed[0], p.armSpeed[1], spd) * Math.exp(-age / p.armLife);
      for (const side of [-1, 1]) put(k, side, sgn * (mid + side * half), 1, s);
    }
    strip(a0, 2);
  }
  out.nVert = v;
  return out;
}

// ---------------------------------------------------------------------------
// Engine sound (synthesised: boat-sound.js)
// ---------------------------------------------------------------------------

/**
 * The engine note for an engine speed rpm (0…1) and load (|throttle|):
 * fundamental frequency (Hz), its loudness, the low-pass cut-off (Hz: brighter
 * with speed) and the water noise's loudness (with the boat's speed, m/s).
 */
export function engineSound(rpm, load, speed = 0) {
  const r = clamp(rpm || 0, 0, 1), l = clamp(Math.abs(load) || 0, 0, 1), v = clamp((speed || 0) / 8, 0, 1);
  return {
    freq: 38 + 120 * r,
    gain: 0.05 + 0.1 * r + 0.05 * l,
    cutoff: 350 + 2400 * r * (0.6 + 0.4 * l),
    noise: 0.015 + 0.05 * v,
  };
}
