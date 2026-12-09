import { test } from 'node:test';
import assert from 'node:assert/strict';
import {
  planOutline, fanMesh, outlineHalfWidth, sweepTube, lathe, roundedBox, prism, toMesh, ribModel, ribDims, collarPath,
} from '../js/boat-geometry.js';

const close = (a, b, tol, msg) => assert.ok(Math.abs(a - b) <= tol, `${msg ?? ''} ${a} vs ${b}`);

/** Signed area of a polygon [[x, z], …] in the (x, z) plane (> 0: counter-clockwise in x–z). */
function area(poly) {
  let s = 0;
  for (let k = 0; k < poly.length; k++) {
    const [x0, z0] = poly[k], [x1, z1] = poly[(k + 1) % poly.length];
    s += x0 * z1 - x1 * z0;
  }
  return s / 2;
}

test('planOutline: symmetric, within the beam, from the transom to the stem', () => {
  const o = planOutline(1, -2, 2, { bowStart: 0.5, n: 16 });
  assert.equal(o.length, 2 * 17 + 1);
  for (const [x, z] of o) {
    assert.ok(Math.abs(x) <= 1 + 1e-12 && z >= -2 && z <= 2);
    assert.ok(o.some(([x2, z2]) => Math.abs(x2 + x) < 1e-12 && Math.abs(z2 - z) < 1e-12), 'mirror point');
  }
  assert.deepEqual(o[17], [0, 2]);                       // the stem
  // area: a rectangle 2 × 2 plus a half ellipse (π · 1 · 2 / 2), less the polygon's chords
  close(Math.abs(area(o)), 4 + Math.PI, 0.05, 'area');
  // port (+x) aft to bow, then starboard back: with +x to port, clockwise seen from above
  assert.ok(area(o) > 0);
});

test('fanMesh: a flat polygon facing up, the outline as given', () => {
  const o = planOutline(0.8, -1.5, 1.4);
  const m = fanMesh(o, 0.9);
  assert.equal(m.positions.length, 3 * (o.length + 1));
  assert.equal(m.indices.length, 3 * o.length);
  for (let k = 1; k < m.positions.length; k += 3) assert.equal(m.positions[k], Math.fround(0.9));
  // every triangle's normal is +y (x right-handed: (b − a) × (c − a))
  const P = i => [m.positions[3 * i], m.positions[3 * i + 1], m.positions[3 * i + 2]];
  for (let t = 0; t < m.indices.length; t += 3) {
    const [a, b, c] = [P(m.indices[t]), P(m.indices[t + 1]), P(m.indices[t + 2])];
    const u = [b[0] - a[0], b[1] - a[1], b[2] - a[2]], v = [c[0] - a[0], c[1] - a[1], c[2] - a[2]];
    const ny = u[2] * v[0] - u[0] * v[2];
    assert.ok(ny > 0, `triangle ${t / 3} faces up`);
  }
});

// --- helpers -----------------------------------------------------------------

function finite(m) {
  for (const a of [m.positions, m.normals]) for (const v of a) if (!Number.isFinite(v)) return false;
  return true;
}

function bbox(meshes) {
  const lo = [Infinity, Infinity, Infinity], hi = [-Infinity, -Infinity, -Infinity];
  for (const m of meshes) for (let i = 0; i < m.positions.length; i += 3) for (let k = 0; k < 3; k++) {
    lo[k] = Math.min(lo[k], m.positions[i + k]); hi[k] = Math.max(hi[k], m.positions[i + k]);
  }
  return { lo, hi };
}

/** Closed and consistently oriented: every directed edge's reverse is used exactly once. */
function watertight(m) {
  const key = (a, b) => `${a},${b}`, count = new Map();
  for (let t = 0; t < m.indices.length; t += 3) {
    for (let k = 0; k < 3; k++) {
      const a = m.indices[t + k], b = m.indices[t + (k + 1) % 3];
      count.set(key(a, b), (count.get(key(a, b)) || 0) + 1);
    }
  }
  for (const [k, n] of count) {
    const [a, b] = k.split(',');
    if (n !== 1 || count.get(key(b, a)) !== 1) return false;
  }
  return true;
}

/** Signed volume (> 0: faces point out). */
function volume(m) {
  const p = m.positions, ix = m.indices;
  let v = 0;
  for (let t = 0; t < ix.length; t += 3) {
    const a = 3 * ix[t], b = 3 * ix[t + 1], c = 3 * ix[t + 2];
    v += (p[a] * (p[b + 1] * p[c + 2] - p[b + 2] * p[c + 1]) - p[a + 1] * (p[b] * p[c + 2] - p[b + 2] * p[c])
          + p[a + 2] * (p[b] * p[c + 1] - p[b + 1] * p[c])) / 6;
  }
  return v;
}

// --- shapes ------------------------------------------------------------------

test('sweepTube: a capped straight tube is closed, faces out, about the right volume', () => {
  const path = Array.from({ length: 11 }, (_, i) => [0, 0, i * 0.1]);
  const m = toMesh(sweepTube(path, 0.1, 24, { caps: [true, true], nose: 0.5 }));
  assert.ok(finite(m)); assert.ok(watertight(m));
  // cylinder π r² L plus two cones (π r² · 0.05 / 3 each), less the polygon's chords
  close(volume(m), Math.PI * 0.01 * 1 + 2 * Math.PI * 0.01 * 0.05 / 3, 0.002, 'volume');
  for (let i = 0; i < m.positions.length; i += 3) {
    const x = m.positions[i], y = m.positions[i + 1];
    if (Math.hypot(x, y) > 0.05) assert.ok(x * m.normals[i] + y * m.normals[i + 1] > 0, 'normal out');
  }
});

test('sweepTube: a loop (closed path) is a torus', () => {
  const ring = Array.from({ length: 32 }, (_, k) => [Math.cos(k * Math.PI / 16), Math.sin(k * Math.PI / 16), 0]);
  const m = toMesh(sweepTube(ring, 0.1, 12, { closed: true }));
  assert.ok(watertight(m));
  close(volume(m), 2 * Math.PI * Math.PI * 0.01 * (6 / Math.PI) * Math.sin(Math.PI / 6), 0.002, 'torus volume 2π²Rr² (12-gon section)');
});

test('lathe, roundedBox, prism: closed solids facing out', () => {
  const l = toMesh(lathe([[0, -1], [0.5, -1], [0.5, 1], [0, 1]], 32));
  close(volume(l), Math.PI * 0.25 * 2, 0.02, 'cylinder');
  const b = toMesh(roundedBox(1, 2, 3, 0.2, 16));
  assert.ok(volume(b) > 0.85 * 6 && volume(b) < 6, `rounded box ${volume(b)}`);
  const p = toMesh(prism([[0, 0], [1, 0], [1, 1], [0, 1]], 2));
  close(volume(p), 2, 1e-6, 'prism');
});

// --- the RIB -----------------------------------------------------------------

test('ribModel: 10–30k triangles, finite, unit normals, valid indices', () => {
  const m = ribModel();
  assert.ok(m.triangles >= 10000 && m.triangles <= 30000, `${m.triangles} triangles`);
  for (const group of [m.hull, m.engine.parts, m.prop.parts]) {
    for (const [name, x] of Object.entries(group)) {
      assert.ok(finite(x), name);
      const nv = x.positions.length / 3;
      for (const i of x.indices) assert.ok(i < nv, `${name}: index in range`);
      for (let i = 0; i < x.normals.length; i += 3) close(Math.hypot(x.normals[i], x.normals[i + 1], x.normals[i + 2]), 1, 1e-4, name);
    }
  }
  for (const k of ['bottom', 'hull', 'deck', 'collar', 'strake', 'console', 'glass', 'steel', 'light']) assert.ok(m.hull[k], k);
  assert.ok(m.engine.parts.engine && m.prop.parts.prop);
});

test('ribModel: overall length and beam as asked, scales with them', () => {
  for (const [L, B] of [[5.5, 2.3], [11, 4.6], [4.2, 1.9]]) {
    const m = ribModel({ length: L, beam: B });
    const { lo, hi } = bbox(Object.values(m.hull));
    close(hi[2] - lo[2], L, 0.02 * L, `length ${L}`);
    close(hi[0] - lo[0], B, 0.03 * B, `beam ${B}`);
    close(hi[0] + lo[0], 0, 1e-5, 'symmetric');
    assert.ok(lo[1] < -0.25 * L / 5.5 && lo[1] > -0.5 * L / 5.5, `draft ${lo[1]}`);
  }
});

test('ribModel: the collar is a closed tube along the U, facing out', () => {
  const m = ribModel(), D = m.dims;
  assert.ok(watertight(m.hull.collar));
  assert.ok(volume(m.hull.collar) > 0);
  // vertices are about a radius from the centreline, normals away from it
  const path = collarPath(D);
  const c = m.hull.collar;
  for (let i = 0; i < c.positions.length; i += 3 * 37) {
    const v = [c.positions[i], c.positions[i + 1], c.positions[i + 2]];
    let best = Infinity, q = null;
    for (const p of path) { const d = Math.hypot(v[0] - p[0], v[1] - p[1], v[2] - p[2]); if (d < best) { best = d; q = p; } }
    assert.ok(best < 1.1 * D.r, 'near the path');
    if (best > 0.5 * D.r) assert.ok((v[0] - q[0]) * c.normals[i] + (v[1] - q[1]) * c.normals[i + 1] + (v[2] - q[2]) * c.normals[i + 2] > 0);
  }
  // the U: open aft, the bow closed
  const ends = [path[0], path.at(-1)];
  assert.ok(ends[0][0] > 0 && ends[1][0] < 0 && ends[0][2] < -0.4 * D.L);
  assert.ok(Math.max(...path.map(p => p[2])) > 0.4 * D.L);
});

test('ribModel: hull faces out (bottom down and out, topsides out), deck up', () => {
  const m = ribModel();
  const b = m.hull.bottom;
  let down = 0;
  for (let i = 0; i < b.normals.length; i += 3) if (b.normals[i + 1] < 0.3) down++;
  assert.ok(down / (b.normals.length / 3) > 0.9, 'bottom normals point down');
  const d = m.hull.deck;
  for (let i = 1; i < d.normals.length; i += 3) assert.ok(d.normals[i] > 0.9, 'deck up');
});

test('ribModel: the mask covers the inside of the collar at the gunwale', () => {
  const m = ribModel(), D = m.dims, mk = m.mask.mesh;
  assert.ok(m.mask.y > D.yDeck + D.r && m.mask.y <= D.yDeck + 1.5 * D.r + 1e-9, 'at the collar top');
  for (let i = 0; i < mk.positions.length; i += 3) {
    const x = mk.positions[i], z = mk.positions[i + 2];
    assert.equal(mk.positions[i + 1], Math.fround(m.mask.y));
    assert.ok(Math.abs(x) <= outlineHalfWidth(z, D.hw, D.zA, D.zT, D.plan) + 1e-6, 'inside the collar centreline');
    assert.ok(z >= D.zTr - 1e-6 && z <= D.zT, 'from the transom to the bow');
  }
});

test('ribModel: the engine pivots at the transom, its lower unit and the propeller in the water', () => {
  const m = ribModel(), D = m.dims;
  const [, py, pz] = m.engine.pivot;
  assert.ok(pz < D.zTr && pz > D.zTr - 0.2, 'just aft of the transom');
  assert.ok(py > D.yDeck, 'above the deck');
  const { lo } = bbox(Object.values(m.engine.parts));
  assert.ok(py + lo[1] < D.keel + 0.05, 'the skeg about the keel or below');
  assert.ok(py + m.prop.at[1] < 0, 'propeller under the waterline');
  assert.ok(m.prop.at[2] < 0, 'propeller aft of the pivot');
  const pp = m.prop.parts.prop.positions;
  let rMax = 0;
  for (let i = 0; i < pp.length; i += 3) rMax = Math.max(rMax, Math.hypot(pp[i], pp[i + 1]));
  close(2 * rMax, 0.34, 0.01, 'propeller diameter');
});
