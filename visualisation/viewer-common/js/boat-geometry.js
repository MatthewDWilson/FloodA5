// boat-geometry.js — boat mode's geometry, engine-independent: plain arrays
// (positions, normals, indices) that an engine turns into its own meshes
// (giro3d/js/rib.js). No three.js, no DOM: node tests check them
// (test/boat-geometry.test.js).
//
// The boat's frame: metres, +x to port, +y up, +z toward the bow (three.js's
// convention for the model in boat.js); y = 0 is the waterline, z = 0 the
// middle of the overall length.
//
// A mesh here: {positions: Float32Array (x, y, z), normals: Float32Array,
// indices: Uint32Array (triangles, counter-clockwise seen from outside)}.
// While being built, a part is "raw": {pos: number[], idx: number[]}.
//
// The model (0.10.x, boat v2): a rescue RIB built in code — a deep-V hull
// lofted from cross-sections, the inflatable collar swept along a U-shaped
// path, a rubbing strake, a centre console with a windscreen and a wheel, a
// jockey seat, an A-frame with a light, and an outboard engine (its own
// node, pivoting at the transom) with a propeller (its own node).

// ---------------------------------------------------------------------------
// Plan outline and flat polygons
// ---------------------------------------------------------------------------

/**
 * Half-width at z of the plan outline of planOutline: halfBeam up to
 * `bowStart` of the way from zAft to zBow, then a super-ellipse (exponent p)
 * to 0 at zBow.
 */
export function outlineHalfWidth(z, halfBeam, zAft, zBow, { bowStart = 0.55, p = 2 } = {}) {
  const zs = zAft + (zBow - zAft) * bowStart;
  if (z <= zs) return halfBeam;
  if (z >= zBow) return 0;
  const s = (z - zs) / (zBow - zs);
  return halfBeam * Math.pow(Math.max(0, 1 - Math.pow(s, p)), 1 / p);
}

/**
 * A hull's outline in plan: straight sides (half-width `halfBeam`) from the
 * transom (z = zAft) to `bowStart` of the way to the bow, then a
 * super-ellipse (exponent `p`; 2: an ellipse) to the stem at z = zBow.
 * @returns closed polygon [[x, z], …], clockwise seen from above
 *   (port side aft to bow, then starboard back), no point repeated.
 */
export function planOutline(halfBeam, zAft, zBow, { bowStart = 0.55, n = 24, p = 2 } = {}) {
  const zs = zAft + (zBow - zAft) * bowStart;
  const side = [];
  side.push([halfBeam, zAft]);
  for (let k = 0; k < n; k++) {
    // angle parameter: dense where the curvature is
    const a = (k / n) * Math.PI / 2;
    const z = zs + (zBow - zs) * Math.sin(a);
    const x = halfBeam * Math.pow(Math.max(0, 1 - Math.pow(Math.sin(a), p)), 1 / p);
    side.push([x, z]);
  }
  const out = side.map(([x, z]) => [x, z]);
  out.push([0, zBow]);
  for (let k = side.length - 1; k >= 0; k--) out.push([-side[k][0], side[k][1]]);
  return out;
}

/** A flat polygon at height y (a fan from its centroid; the outline must be star-shaped about it), normal +y. */
export function fanMesh(outline, y) {
  const n = outline.length;
  let cx = 0, cz = 0;
  for (const [x, z] of outline) { cx += x; cz += z; }
  cx /= n; cz /= n;
  const positions = new Float32Array(3 * (n + 1)), normals = new Float32Array(3 * (n + 1));
  positions.set([cx, y, cz], 0);
  outline.forEach(([x, z], k) => positions.set([x, y, z], 3 * (k + 1)));
  for (let k = 0; k <= n; k++) normals[3 * k + 1] = 1;
  const indices = new Uint32Array(3 * n);
  for (let k = 0; k < n; k++) {
    const a = 1 + k, b = 1 + (k + 1) % n;
    // seen from above (+y) with +x to port and +z forward, the outline turns clockwise: (centre, b, a) faces up
    indices.set([0, b, a], 3 * k);
  }
  return { positions, normals, indices };
}

// ---------------------------------------------------------------------------
// Small vector helpers and raw-mesh operations
// ---------------------------------------------------------------------------

const sub = (a, b) => [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
const add = (a, b) => [a[0] + b[0], a[1] + b[1], a[2] + b[2]];
const mul = (a, s) => [a[0] * s, a[1] * s, a[2] * s];
const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
const cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
const unit = a => { const l = Math.hypot(a[0], a[1], a[2]); return l > 0 ? mul(a, 1 / l) : [0, 0, 0]; };
const lerp = (a, b, t) => a + (b - a) * t;
const clamp01 = x => Math.max(0, Math.min(1, x));
const smoothstep = (a, b, x) => { const t = clamp01((x - a) / (b - a)); return t * t * (3 - 2 * t); };

/**
 * Quads between rows of points: rows[i][j] = [x, y, z]; closedJ joins the
 * last column to the first, closedI the last row to the first. Triangles
 * face along (row i → i+1) × (column j → j+1); flip reverses them.
 */
export function grid(rows, { closedI = false, closedJ = false, flip = false } = {}) {
  const ni = rows.length, nj = rows[0].length, pos = [], idx = [];
  for (const r of rows) for (const p of r) pos.push(p[0], p[1], p[2]);
  const I = closedI ? ni : ni - 1, J = closedJ ? nj : nj - 1;
  for (let i = 0; i < I; i++) {
    const i1 = (i + 1) % ni;
    for (let j = 0; j < J; j++) {
      const j1 = (j + 1) % nj;
      const a = i * nj + j, b = i1 * nj + j, c = i * nj + j1, d = i1 * nj + j1;
      if (flip) idx.push(a, c, b, b, c, d); else idx.push(a, b, c, b, d, c);
    }
  }
  return { pos, idx };
}

/** Raw parts into one. */
export function mergeRaw(parts) {
  const pos = [], idx = [];
  for (const p of parts) {
    const base = pos.length / 3;
    for (const v of p.pos) pos.push(v);
    for (const i of p.idx) idx.push(i + base);
  }
  return { pos, idx };
}

/** A raw part with every point mapped by f([x, y, z]) → [x, y, z] (a rigid motion or a mirror: see mirrorX). */
export function mapRaw(raw, f) {
  const pos = new Array(raw.pos.length);
  for (let k = 0; k < raw.pos.length; k += 3) {
    const q = f([raw.pos[k], raw.pos[k + 1], raw.pos[k + 2]]);
    pos[k] = q[0]; pos[k + 1] = q[1]; pos[k + 2] = q[2];
  }
  return { pos, idx: raw.idx.slice() };
}

export const translateRaw = (raw, t) => mapRaw(raw, p => add(p, t));

/** Rotation by `a` radians about the x (pitch), y (yaw) or z (roll) axis, right-handed. */
export function rotateRaw(raw, axis, a) {
  const c = Math.cos(a), s = Math.sin(a);
  if (axis === 'x') return mapRaw(raw, ([x, y, z]) => [x, y * c - z * s, y * s + z * c]);
  if (axis === 'y') return mapRaw(raw, ([x, y, z]) => [x * c + z * s, y, -x * s + z * c]);
  return mapRaw(raw, ([x, y, z]) => [x * c - y * s, x * s + y * c, z]);
}

/** The mirror image in the plane x = 0 (port ↔ starboard), triangles turned to keep facing out. */
export function mirrorX(raw) {
  const m = mapRaw(raw, ([x, y, z]) => [-x, y, z]);
  for (let t = 0; t < m.idx.length; t += 3) { const b = m.idx[t + 1]; m.idx[t + 1] = m.idx[t + 2]; m.idx[t + 2] = b; }
  return m;
}

/**
 * Turn every triangle to face away from ref(centroid) (a point inside the
 * solid near that triangle; for convex parts, the centre). Degenerate
 * triangles are left as they are.
 */
export function orientRaw(raw, ref) {
  const P = i => [raw.pos[3 * i], raw.pos[3 * i + 1], raw.pos[3 * i + 2]];
  for (let t = 0; t < raw.idx.length; t += 3) {
    const a = P(raw.idx[t]), b = P(raw.idx[t + 1]), c = P(raw.idx[t + 2]);
    const n = cross(sub(b, a), sub(c, a));
    const g = mul(add(add(a, b), c), 1 / 3);
    const r = typeof ref === 'function' ? ref(g) : ref;
    if (dot(n, sub(g, r)) < 0) { const x = raw.idx[t + 1]; raw.idx[t + 1] = raw.idx[t + 2]; raw.idx[t + 2] = x; }
  }
  return raw;
}

/** Vertex normals: the area-weighted mean of the faces around each vertex (unit; +y where there are none). */
export function computeNormals(positions, indices) {
  const n = new Float32Array(positions.length);
  for (let t = 0; t < indices.length; t += 3) {
    const ia = 3 * indices[t], ib = 3 * indices[t + 1], ic = 3 * indices[t + 2];
    const ux = positions[ib] - positions[ia], uy = positions[ib + 1] - positions[ia + 1], uz = positions[ib + 2] - positions[ia + 2];
    const vx = positions[ic] - positions[ia], vy = positions[ic + 1] - positions[ia + 1], vz = positions[ic + 2] - positions[ia + 2];
    const nx = uy * vz - uz * vy, ny = uz * vx - ux * vz, nz = ux * vy - uy * vx;
    for (const i of [ia, ib, ic]) { n[i] += nx; n[i + 1] += ny; n[i + 2] += nz; }
  }
  for (let i = 0; i < n.length; i += 3) {
    const l = Math.hypot(n[i], n[i + 1], n[i + 2]);
    if (l > 1e-12) { n[i] /= l; n[i + 1] /= l; n[i + 2] /= l; } else { n[i] = 0; n[i + 1] = 1; n[i + 2] = 0; }
  }
  return n;
}

/** A raw part as a mesh (typed arrays, smooth normals). */
export function toMesh(raw) {
  const positions = Float32Array.from(raw.pos), indices = Uint32Array.from(raw.idx);
  return { positions, normals: computeNormals(positions, indices), indices };
}

// ---------------------------------------------------------------------------
// Shapes
// ---------------------------------------------------------------------------

/**
 * A tube of radius radius(s) (s: 0…1 along the path; or a number) swept
 * along `path` ([[x, y, z], …]) with frames carried along the path
 * (parallel transport: no twist), `radial` sides. closed: the path is a
 * loop; caps: [start, end] closed with a rounded nose of `nose` × the radius.
 */
export function sweepTube(path, radius, radial = 16, { closed = false, caps = [false, false], nose = 0.5, up = [0, 1, 0] } = {}) {
  const n = path.length, rad = typeof radius === 'function' ? radius : () => radius;
  const T = path.map((p, i) => {
    const a = path[closed ? (i - 1 + n) % n : Math.max(i - 1, 0)], b = path[closed ? (i + 1) % n : Math.min(i + 1, n - 1)];
    return unit(sub(b, a));
  });
  let N = sub(up, mul(T[0], dot(up, T[0])));
  if (Math.hypot(...N) < 1e-6) N = sub([1, 0, 0], mul(T[0], T[0][0]));
  N = unit(N);
  const rows = [];
  for (let i = 0; i < n; i++) {
    if (i > 0) N = unit(sub(N, mul(T[i], dot(N, T[i]))));
    const B = cross(T[i], N), r = rad(n > 1 ? i / (n - 1) : 0), ring = [];
    for (let j = 0; j < radial; j++) {
      const th = (2 * Math.PI * j) / radial;
      ring.push(add(path[i], add(mul(N, r * Math.cos(th)), mul(B, r * Math.sin(th)))));
    }
    rows.push(ring);
  }
  // along × around points inward for this frame (T × (−sin N + cos B) = −radial): flip
  const raw = grid(rows, { closedI: closed, closedJ: true, flip: true });
  if (!closed) {
    for (const [end, on] of [[0, caps[0]], [1, caps[1]]]) {
      if (!on) continue;
      const i = end ? n - 1 : 0, dir = end ? T[i] : mul(T[i], -1);
      const apex = raw.pos.length / 3;
      const tip = add(path[i], mul(dir, rad(end) * nose));
      raw.pos.push(tip[0], tip[1], tip[2]);
      for (let j = 0; j < radial; j++) {
        const a = i * radial + j, b = i * radial + (j + 1) % radial;
        // the ring turns counter-clockwise seen from +T
        if (end) raw.idx.push(apex, a, b); else raw.idx.push(apex, b, a);
      }
    }
  }
  return raw;
}

/** A solid of revolution about the z axis: profile [[r, z], …] (r ≥ 0), `segments` around; faces outward. */
export function lathe(profile, segments = 16) {
  const rows = profile.map(([r, z]) => {
    const ring = [];
    for (let j = 0; j < segments; j++) {
      const th = (2 * Math.PI * j) / segments;
      ring.push([r * Math.cos(th), r * Math.sin(th), z]);
    }
    return ring;
  });
  // faces away from the axis at the profile's mean z (also right for flat end discs)
  const zm = profile.reduce((a, [, z]) => a + z, 0) / profile.length;
  return orientRaw(grid(rows, { closedJ: true }), [0, 0, zm]);
}

/**
 * A rounded box (a superellipsoid) of size w × h × d centred on the origin;
 * e: 1 an ellipsoid, toward 0 a box with sharper edges.
 */
export function roundedBox(w, h, d, e = 0.3, seg = 16) {
  const f = (x, k) => Math.sign(x) * Math.pow(Math.abs(x), k);
  const rows = [];
  for (let i = 0; i <= seg; i++) {
    const u = -Math.PI / 2 + (Math.PI * i) / seg, ring = [];
    for (let j = 0; j < 2 * seg; j++) {
      const v = -Math.PI + (Math.PI * j) / seg;
      ring.push([w / 2 * f(Math.cos(u), e) * f(Math.cos(v), e), h / 2 * f(Math.sin(u), e), d / 2 * f(Math.cos(u), e) * f(Math.sin(v), e)]);
    }
    rows.push(ring);
  }
  return orientRaw(grid(rows, { closedJ: true }), [0, 0, 0]);
}

/**
 * A prism: the convex polygon `profile` ([[z, y], …] in the boat's side
 * view) extruded across the boat, x from −w/2 to w/2; hard edges (each face
 * its own vertices).
 */
export function prism(profile, w) {
  const n = profile.length, parts = [];
  let cz = 0, cy = 0;
  for (const [z, y] of profile) { cz += z; cy += y; }
  cz /= n; cy /= n;
  for (const x of [-w / 2, w / 2]) {
    const pos = [x, cy, cz], idx = [];
    for (const [z, y] of profile) pos.push(x, y, z);
    for (let k = 0; k < n; k++) idx.push(0, 1 + k, 1 + (k + 1) % n);
    parts.push({ pos, idx });
  }
  for (let k = 0; k < n; k++) {
    const [z0, y0] = profile[k], [z1, y1] = profile[(k + 1) % n];
    parts.push({ pos: [-w / 2, y0, z0, w / 2, y0, z0, w / 2, y1, z1, -w / 2, y1, z1], idx: [0, 1, 2, 0, 2, 3] });
  }
  return orientRaw(mergeRaw(parts), [0, cy, cz]);
}

/** A box w × h × d centred on (x, y, z), hard edges. */
export const box = (w, h, d, [x, y, z] = [0, 0, 0]) =>
  translateRaw(prism([[-d / 2, -h / 2], [d / 2, -h / 2], [d / 2, h / 2], [-d / 2, h / 2]], w), [x, y, z]);

// ---------------------------------------------------------------------------
// The rescue RIB
// ---------------------------------------------------------------------------

/** The RIB's main dimensions (m) for an overall length L and beam B (collar included). */
export function ribDims(L = 5.5, B = 2.3) {
  const s = L / 5.5;                               // fittings scale with the length
  const r = 0.105 * B;                             // collar tube radius
  const hw = B / 2 - r;                            // collar centreline half-width
  const zA = -L / 2 + 0.5 * r, zT = L / 2 - r;     // collar ends: aft (the cones' bases) and the bow (centreline)
  const zTr = -L / 2 + 0.45 * s;                   // transom (the collars run on past it)
  const yDeck = 0.17 * s;                          // deck and sheer at the transom, above the waterline
  const keel = -0.36 * s;                          // keel at the transom: the draft
  const bowRise = 0.2 * s;                         // the sheer and the collar rise this much toward the bow
  const plan = { bowStart: 0.5, p: 2.2 };
  return { L, B, s, r, hw, zA, zT, zTr, yDeck, keel, bowRise, plan };
}

/** The collar's centreline half-width at z. */
const collarX = (D, z) => outlineHalfWidth(z, D.hw, D.zA, D.zT, D.plan);
/** The sheer's rise toward the bow at z (0 aft). */
const rise = (D, z) => D.bowRise * Math.pow(smoothstep(D.zA + (D.zT - D.zA) * 0.4, D.zT, z), 1.6);
/** The collar's centre height at z. */
const collarY = (D, z) => D.yDeck + 0.5 * D.r + rise(D, z);

/** The collar's centreline: a U from the port aft end round the bow to the starboard aft end. */
export function collarPath(D, nSide = 40, nBow = 36) {
  const zs = D.zA + (D.zT - D.zA) * D.plan.bowStart, port = [];
  for (let k = 0; k < nSide; k++) {
    const z = lerp(D.zA, zs, k / nSide);
    port.push([collarX(D, z), collarY(D, z), z]);
  }
  for (let k = 0; k < nBow; k++) {
    // the super-ellipse by angle: x = hw cos^(2/p), z = zs + (zT − zs) sin^(2/p)
    const a = (k / nBow) * Math.PI / 2, q = 2 / D.plan.p;
    const z = zs + (D.zT - zs) * Math.pow(Math.sin(a), q), x = D.hw * Math.pow(Math.cos(a), q);
    port.push([x, collarY(D, z), z]);
  }
  const tip = [0, collarY(D, D.zT), D.zT];
  return [...port, tip, ...port.slice().reverse().map(([x, y, z]) => [-x, y, z])];
}

/** Outward horizontal unit normal of a U path at point i (away from the centreline in plan). */
function outward(path, i) {
  const a = path[Math.max(i - 1, 0)], b = path[Math.min(i + 1, path.length - 1)];
  const t = unit([b[0] - a[0], 0, b[2] - a[2]]);
  return [t[2], 0, -t[0]];
}

/** The rigid hull: V bottom and topsides lofted from cross-sections, the transom and the deck (raw parts by material). */
function ribHull(D, nSt = 44, nBottom = 10, nSide = 4) {
  const r = D.r;
  const hb = z => Math.max(collarX(D, z) - 0.3 * r, 0);           // the sheer's half-width, under the collar
  // the stem: where the sheer closes
  let lo = D.zTr, hi = D.zT;
  for (let k = 0; k < 50; k++) { const m = (lo + hi) / 2; if (hb(m) > 1e-4) lo = m; else hi = m; }
  const zStem = lo;
  const ys = z => D.yDeck + rise(D, z);                            // sheer height
  const section = z => {
    const u = clamp01((z - D.zTr) / (zStem - D.zTr));
    const ySheer = ys(z), hs = hb(z);
    const yK = lerp(D.keel, ySheer - 0.06 * D.s, Math.pow(u, 2.4));                 // keel rises into the stem
    const beta = (21 + 34 * u * u) * Math.PI / 180;                                 // deadrise
    const hc = 0.8 * hs;
    const yC = Math.min(yK + hc * Math.tan(beta), ySheer - 0.05 * D.s);
    const bottom = [], side = [];
    for (let j = 0; j <= nBottom; j++) {
      const t = j / nBottom;
      bottom.push([hc * t, lerp(yK, yC, t) - 0.03 * D.s * Math.sin(Math.PI * t) * (1 - u), z]);   // slightly convex
    }
    for (let j = 0; j <= nSide; j++) {
      const t = j / nSide;
      side.push([lerp(hc, hs, t), lerp(yC, ySheer, t), z]);
    }
    return { bottom, side, ySheer, hs, yK };
  };
  // stations: denser toward the bow
  const secs = [];
  for (let i = 0; i <= nSt; i++) {
    const t = i / nSt, z = lerp(D.zTr, zStem, 1 - Math.pow(1 - t, 1.5));
    secs.push(section(z));
  }
  const inside = g => [0, ys(g[2]) + 0.5, g[2]];                  // above the deck: the hull faces away from it
  const bottomP = orientRaw(grid(secs.map(s => s.bottom)), inside);
  const sideP = orientRaw(grid(secs.map(s => s.side)), inside);
  const bottom = mergeRaw([bottomP, mirrorX(bottomP)]);
  const topsides = mergeRaw([sideP, mirrorX(sideP)]);
  // transom: the first section, closed across at the sheer
  const s0 = secs[0], ring = [...s0.side.slice().reverse(), ...s0.bottom.slice().reverse().slice(1)];
  const full = [...ring, ...ring.slice(0, -1).reverse().map(([x, y, z]) => [-x, y, z])];
  const tc = [0, (s0.ySheer + s0.yK) / 2, D.zTr];
  const tpos = [...tc], tidx = [];
  for (const p of full) tpos.push(p[0], p[1], p[2]);
  for (let k = 0; k < full.length; k++) tidx.push(0, 1 + k, 1 + (k + 1) % full.length);
  const transom = orientRaw({ pos: tpos, idx: tidx }, [0, tc[1], D.zTr + 1]);
  // deck: across the sheer at each station
  const deck = orientRaw(grid(secs.map(s => [[s.hs, s.ySheer, s.bottom[0][2]], [0, s.ySheer, s.bottom[0][2]], [-s.hs, s.ySheer, s.bottom[0][2]]])),
                         g => [0, g[1] - 1, g[2]]);
  return { bottom, topsides, transom, deck, zStem, ys };
}

/** The outboard engine about its pivot (steering and tilt axis, at the transom top): raw parts by material. */
function ribEngine(s) {
  const k = p => p.map(v => v * s);
  const cowl = translateRaw(roundedBox(0.46 * s, 0.6 * s, 0.68 * s, 0.32, 14), k([0, 0.4, -0.24]));
  const band = box(0.44 * s, 0.1 * s, 0.6 * s, k([0, 0.08, -0.22]));
  const mid = translateRaw(roundedBox(0.3 * s, 0.22 * s, 0.5 * s, 0.4, 10), k([0, -0.02, -0.2]));
  const shaft = translateRaw(roundedBox(0.14 * s, 0.6 * s, 0.26 * s, 0.35, 10), k([0, -0.3, -0.2]));
  const bracket = box(0.22 * s, 0.3 * s, 0.1 * s, k([0, -0.08, -0.02]));
  const plate = box(0.36 * s, 0.02 * s, 0.46 * s, k([0, -0.52, -0.25]));
  // gearcase: a torpedo along z
  const gear = translateRaw(lathe([[0, -0.3], [0.035, -0.29], [0.06, -0.25], [0.075, -0.15], [0.075, 0.05], [0.06, 0.16], [0.03, 0.22], [0, 0.23]]
    .map(([r, z]) => [r * s, z * s]), 14), k([0, -0.64, -0.2]));
  const skeg = translateRaw(prism([[-0.2, 0], [0.12, 0], [0.04, -0.16], [-0.18, -0.12]].map(([z, y]) => [z * s, y * s]), 0.02 * s),
                            k([0, -0.66, -0.22]));
  const strut = box(0.1 * s, 0.14 * s, 0.22 * s, k([0, -0.58, -0.2]));
  return {
    engine: mergeRaw([cowl, mid]),             // black cowling
    engineGrey: mergeRaw([band, shaft, bracket, plate, gear, skeg, strut]),
    prop: { at: k([0, -0.64, -0.43]) },
  };
}

/** The propeller about its hub (axis z, aft = −z): three blades and the hub. */
function ribProp(s) {
  const hub = lathe([[0, 0.06], [0.04, 0.05], [0.05, 0.0], [0.045, -0.06], [0.02, -0.1], [0, -0.11]].map(([r, z]) => [r * s, z * s]), 14);
  const blades = [];
  const nr = 7, nc = 6, r0 = 0.04, r1 = 0.17, chord = 0.1, pitch = 0.6;
  for (let b = 0; b < 3; b++) {
    const rows = [];
    for (let i = 0; i <= nr; i++) {
      const t = i / nr, rr = lerp(r0, r1, t), c = chord * (0.7 + 0.6 * Math.sin(Math.PI * Math.min(t * 0.85 + 0.1, 1)));
      const tw = Math.atan(pitch / (2 * Math.PI * rr));                         // the blade angle at this radius
      const row = [];
      for (let j = 0; j <= nc; j++) {
        const u = (j / nc - 0.5) * c, th = u * Math.cos(tw) / rr + (2 * Math.PI * b) / 3;
        row.push([rr * Math.cos(th) * s, rr * Math.sin(th) * s, -u * Math.sin(tw) * s]);
      }
      rows.push(row);
    }
    blades.push(grid(rows));
  }
  return { prop: mergeRaw([hub, ...blades]) };
}

/**
 * The rescue RIB: raw parts turned into meshes, by node and material.
 * @returns {{dims, hull: {material: mesh}, engine: {pivot, parts: {material: mesh}},
 *            prop: {at (from the pivot), parts}, mask: {mesh, y}, triangles}}
 *   Materials: bottom, hull, deck, collar, strake, console, glass, seat,
 *   cushion, steel, light, engine, engineGrey, prop.
 */
export function ribModel({ length = 5.5, beam = 2.3 } = {}) {
  const D = ribDims(length, beam), s = D.s, r = D.r;
  const H = ribHull(D);
  // the collar: aft ends taper into cones
  const path = collarPath(D);
  let plen = 0;
  const cum = [0];
  for (let i = 1; i < path.length; i++) { plen += Math.hypot(...sub(path[i], path[i - 1])); cum.push(plen); }
  const taper = 0.45 * s;
  const rAt = t => { const d = Math.min(t * plen, (1 - t) * plen); return r * (0.72 + 0.28 * smoothstep(0, taper, d)); };
  const radAt = t => {                                             // (by arc length, not by point index)
    const i = Math.min(Math.round(t * (path.length - 1)), path.length - 1);
    return rAt(cum[i] / plen);
  };
  const collar = sweepTube(path, radAt, 24, { caps: [true, true], nose: 0.6 });
  // rubbing strake: along the collar's lower outer side
  const strakePath = path.map((p, i) => add(add(p, mul(outward(path, i), 0.9 * radAt(i / (path.length - 1)))), [0, -0.4 * r, 0]));
  const strake = sweepTube(strakePath.slice(2, -2), 0.035 * s, 8, { caps: [true, true], nose: 0.8 });
  // centre console, windscreen, wheel
  const zc = 0.1 * s, yd = H.ys(zc);
  // (side view: an upright aft face, the dash sloping up toward the bow, the front sloping down)
  const consoleP = translateRaw(prism([[-0.34, 0], [0.34, 0], [0.34, 0.7], [0.1, 0.95], [-0.34, 0.78]].map(([z, y]) => [z * s, y * s]), 0.66 * s),
                                [0, yd, zc]);
  const screen = (() => {
    const w = 0.36 * s, y0 = yd + 0.95 * s, z0 = zc + 0.1 * s, y1 = yd + 1.32 * s, z1 = zc - 0.04 * s;
    const sw = 0.26 * s;                       // the wings run aft along the sides
    const pos = [-w, y0, z0, w, y0, z0, w, y1, z1, -w, y1, z1,
                 w, y0, z0, w, y0, z0 - sw, w, y1, z1, -w, y0, z0, -w, y0, z0 - sw, -w, y1, z1];
    return { pos, idx: [0, 1, 2, 0, 2, 3, 4, 5, 6, 7, 9, 8] };
  })();
  const wheel = (() => {
    const R = 0.17 * s, n = 32, ring = [];
    for (let k = 0; k < n; k++) { const a = (2 * Math.PI * k) / n; ring.push([R * Math.cos(a), R * Math.sin(a), 0]); }
    const rim = sweepTube(ring, 0.016 * s, 8, { closed: true });
    const spokes = [0, 1, 2].map(k => rotateRaw(box(0.02 * s, R, 0.02 * s, [0, R / 2, 0]), 'z', (2 * Math.PI * k) / 3));
    const hubW = lathe([[0, 0.03 * s], [0.035 * s, 0.03 * s], [0.035 * s, -0.03 * s], [0, -0.03 * s]], 12);
    // on the dash, facing the helmsman (aft and up)
    return translateRaw(rotateRaw(mergeRaw([rim, ...spokes, hubW]), 'x', -0.55), [0, yd + 0.99 * s, zc - 0.17 * s]);
  })();
  // jockey seat aft of the console
  const zs = zc - 0.78 * s, yss = H.ys(zs);
  const seatBase = box(0.5 * s, 0.58 * s, 0.5 * s, [0, yss + 0.29 * s, zs]);
  const cushion = translateRaw(roundedBox(0.56 * s, 0.16 * s, 0.62 * s, 0.35, 12), [0, yss + 0.66 * s, zs]);
  const bolster = translateRaw(roundedBox(0.5 * s, 0.32 * s, 0.14 * s, 0.35, 10), [0, yss + 0.86 * s, zs - 0.27 * s]);
  // A-frame at the stern with a light
  const za = D.zTr + 0.32 * s, ya = H.ys(za), xf = collarX(D, za) - 0.55 * r, top = ya + 1.75 * s, xt = 0.45 * s;
  const aPath = [];
  const legPts = (x0, x1) => {
    const pts = [];
    for (let k = 0; k <= 10; k++) { const t = k / 10; pts.push([lerp(x0, x1, t), lerp(ya, top - 0.12 * s, t), lerp(za - 0.12 * s, za + 0.06 * s, t)]); }
    return pts;
  };
  aPath.push(...legPts(-xf, -xt));
  for (let k = 1; k <= 8; k++) {                                  // the rounded corners and the top bar
    const a = (k / 8) * Math.PI / 2;
    aPath.push([-xt + 0.12 * s * (1 - Math.cos(a)) * 0.9, top - 0.12 * s * (1 - Math.sin(a)), za + 0.06 * s]);
  }
  for (let k = 1; k < 10; k++) aPath.push([lerp(-xt + 0.11 * s, xt - 0.11 * s, k / 10), top, za + 0.06 * s]);
  for (let k = 8; k >= 1; k--) {
    const a = (k / 8) * Math.PI / 2;
    aPath.push([xt - 0.12 * s * (1 - Math.cos(a)) * 0.9, top - 0.12 * s * (1 - Math.sin(a)), za + 0.06 * s]);
  }
  aPath.push(...legPts(xf, xt).reverse());
  const aframe = sweepTube(aPath, 0.032 * s, 12, { caps: [true, true], nose: 0.2 });
  const feet = mergeRaw([box(0.12 * s, 0.04 * s, 0.16 * s, [-xf, ya + 0.02 * s, za - 0.12 * s]),
                         box(0.12 * s, 0.04 * s, 0.16 * s, [xf, ya + 0.02 * s, za - 0.12 * s])]);
  const lightBar = box(0.56 * s, 0.07 * s, 0.14 * s, [0, top + 0.06 * s, za + 0.06 * s]);
  const beacon = translateRaw(rotateRaw(lathe([[0, 0], [0.07, 0], [0.07, 0.06], [0.06, 0.11], [0.035, 0.14], [0, 0.15]]
    .map(([rr, z]) => [rr * s, z * s]), 16), 'x', -Math.PI / 2), [0, top + 0.095 * s, za + 0.06 * s]);
  // the engine and the propeller
  const pivot = [0, D.yDeck + 0.12 * s, D.zTr - 0.06 * s];
  const E = ribEngine(s), P = ribProp(s);
  // the mask: the collar's inside at its top (the gunwale), from the transom to the bow
  const maskY = D.yDeck + 1.45 * r;
  const mask = fanMesh(planOutline(D.hw - 0.85 * r, D.zTr, D.zT - 0.8 * r, { ...D.plan, bowStart: (D.zA + (D.zT - D.zA) * D.plan.bowStart - D.zTr) / (D.zT - 0.8 * r - D.zTr), n: 24 }), maskY);
  const meshes = o => Object.fromEntries(Object.entries(o).map(([k, v]) => [k, toMesh(v)]));
  const hull = meshes({
    bottom: H.bottom, hull: mergeRaw([H.topsides, H.transom]), deck: H.deck, collar, strake,
    console: consoleP, glass: screen, seat: seatBase, cushion: mergeRaw([cushion, bolster, wheel]),
    steel: mergeRaw([aframe, feet]), engineGrey: lightBar, light: beacon,
  });
  const engine = { pivot, parts: meshes({ engine: E.engine, engineGrey: E.engineGrey }) };
  const prop = { at: E.prop.at, parts: meshes({ prop: P.prop }) };
  let triangles = 0;
  for (const g of [hull, engine.parts, prop.parts]) for (const m of Object.values(g)) triangles += m.indices.length / 3;
  return { dims: { ...D, zStem: H.zStem, maskY }, hull, engine, prop, mask: { mesh: mask, y: maskY }, triangles };
}
