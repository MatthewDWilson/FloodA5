import { test } from 'node:test';
import assert from 'node:assert/strict';
import { planOutline, fanMesh } from '../js/boat-geometry.js';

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
