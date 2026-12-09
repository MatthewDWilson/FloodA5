import { test } from 'node:test';
import assert from 'node:assert/strict';
import { CellLocator, cellCentres, cornerIndex, cornerValues } from '../js/geometry.js';
import {
  BOAT_DEFAULTS, metresPerDegree, offsetLonLat, headingVector, headingOf, fanWeights, waterLevelAt,
  depthOf, hullPoints, fitPlane, sampleHull, attitude, relax, newBoat, stepBoat, wrapAngle, startCell,
} from '../js/boat-physics.js';

// A parsed-mesh-like grid of nx × ny cells, d degrees apart (as in geometry.test.js)
function gridMesh(nx, ny, lon0 = -2.95, lat0 = 54.88, d = 0.0001) {
  const nCells = nx * ny, nVertices = 4 * nCells;
  const originLon = lon0 + nx * d / 2, originLat = lat0 + ny * d / 2;
  const offsets = new Uint32Array(nCells + 1), dlon = new Float32Array(nVertices), dlat = new Float32Array(nVertices);
  let v = 0;
  for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++) {
    offsets[j * nx + i] = v;
    for (const [a, b] of [[0, 0], [1, 0], [1, 1], [0, 1]]) {
      dlon[v] = lon0 + (i + a) * d - originLon; dlat[v] = lat0 + (j + b) * d - originLat; v++;
    }
  }
  offsets[nCells] = v;
  return { nCells, nVertices, originLon, originLat, offsets, dlon, dlat, nx, ny, lon0, lat0, d,
           elevation: new Float32Array(nCells).fill(10), base: new Float32Array(nCells).fill(9) };
}
const centreOf = (m, i, j) => ({ lon: m.lon0 + (i + 0.5) * m.d, lat: m.lat0 + (j + 0.5) * m.d });
const close = (a, b, tol, msg) => assert.ok(Math.abs(a - b) <= tol, `${msg ?? ''} ${a} vs ${b}`);

function view(mesh, depth, extra = {}) {
  return { mesh, locator: new CellLocator(mesh), depth, wet: 0.05, mode: 0, exag: 10, offset: 0, smooth: null, ...extra };
}

test('metres per degree and offsets (WGS84)', () => {
  const { mx, my } = metresPerDegree(0);
  close(mx, 111319.49, 0.01, 'equator, longitude');
  close(my, 110574.28, 0.01, 'equator, latitude');
  const q = offsetLonLat(-2.9, 54.9, 100, -50);
  const m = metresPerDegree(54.9);
  close((q.lon + 2.9) * m.mx, 100, 1e-6); close((q.lat - 54.9) * m.my, -50, 1e-6);
});

test('headings: clockwise from north', () => {
  const [e, n] = headingVector(Math.PI / 2);
  close(e, 1, 1e-12); close(n, 0, 1e-12);
  close(headingOf(1, 0), Math.PI / 2, 1e-12);
  close(headingOf(0, -1), Math.PI, 1e-12);
  close(wrapAngle(3 * Math.PI / 2), -Math.PI / 2, 1e-12);
  close(wrapAngle(-3 * Math.PI), Math.PI, 1e-12);
});

test('hull points: bow ahead, starboard to the right', () => {
  const [c, bow, stern, port, stbd] = hullPoints(0, 4, 2);    // heading north
  assert.deepEqual(c, [0, 0]);
  close(bow[1], 2, 1e-12); close(stern[1], -2, 1e-12);
  close(port[0], -1, 1e-12); close(stbd[0], 1, 1e-12);
  const [, bowE, , , stbdE] = hullPoints(Math.PI / 2, 4, 2);  // heading east: starboard is south
  close(bowE[0], 2, 1e-12); close(stbdE[1], -1, 1e-12);
});

test('fitPlane: exact on a plane, flat when degenerate', () => {
  const pts = [[0, 0, 1], [2, 0, 1.2], [0, 3, 0.7], [-1, -1, 1 - 0.1 + 0.1], [4, 5, 1 + 0.4 - 0.5]];
  const p = fitPlane(pts);
  close(p.gx, 0.1, 1e-12); close(p.gy, -0.1, 1e-12); close(p.z0, 1, 1e-12);
  const flat = fitPlane([[0, 0, 2], [1, 1, 4]]);
  assert.equal(flat.gx, 0); assert.equal(flat.gy, 0); close(flat.z0, 3, 1e-12);
  const line = fitPlane([[0, 0, 1], [1, 0, 2], [2, 0, 3]]);
  assert.equal(line.gy, 0); assert.equal(line.gx, 0);
  assert.equal(fitPlane([]), null);
});

test('attitude: pitch along the heading, roll across it, clamped', () => {
  const a = attitude(0, 0.1, 0);                  // rising to the north, heading north: bow up
  close(a.pitch, Math.atan(0.1), 1e-12); close(a.roll, 0, 1e-12);
  const b = attitude(0.1, 0, 0);                  // rising to the east = starboard
  close(b.roll, Math.atan(0.1), 1e-12); close(b.pitch, 0, 1e-12);
  const c = attitude(0, 5, 0, 0.2);
  close(c.pitch, 0.2, 1e-12);
});

test('waterLevelAt: flat cells as the shader draws them (modes 0 and 1, offset, dry)', () => {
  const m = gridMesh(4, 3);
  const depth = new Float32Array(m.nCells).fill(0.5);
  depth[5] = 0.01;                                // dry (below the threshold)
  const v = view(m, depth, { offset: 3 });
  const p = centreOf(m, 2, 0);
  const s = waterLevelAt(v, p.lon, p.lat);
  assert.equal(s.cell, 2); assert.ok(s.wet); close(s.level, 9 + 0.5 + 3, 1e-6);
  const x = waterLevelAt({ ...v, mode: 1 }, p.lon, p.lat);
  close(x.level, 10 + 0.5 * 10 + 3, 1e-6);
  const dry = centreOf(m, 1, 1);                  // cell 5
  const sd = waterLevelAt(v, dry.lon, dry.lat);
  assert.equal(sd.cell, 5); assert.equal(sd.wet, false); close(sd.level, 10 + 3, 1e-6);   // the bed
  assert.equal(waterLevelAt(v, 0, 0), null);
  // SGS: a sub-grid channel cell whose level (9 + 0.5) is below its mean bed (10.2) is afloat at that level
  m.elevation[2] = 10.2;
  const sg = waterLevelAt(v, p.lon, p.lat);
  assert.equal(sg.wet, true); assert.equal(sg.subgrid, true); close(sg.level, 9 + 0.5 + 3, 1e-6);
  const sx = waterLevelAt({ ...v, mode: 1 }, p.lon, p.lat);           // exaggerated: drawn above the bed
  assert.equal(sx.wet, true); assert.ok(!sx.subgrid); close(sx.level, 10.2 + 0.5 * 10 + 3, 1e-6);
  m.elevation[2] = 10;
});

test('waterLevelAt: smooth surface interpolates the fan (centre: own level, corners: the corner means)', () => {
  const m = gridMesh(3, 3);
  const depth = new Float32Array(m.nCells).fill(1);
  depth[4] = 2;                                   // the middle cell is deeper (level 11, the others 10)
  const ci = cornerIndex(m);
  const values = cornerValues(ci, depth, m.base, m.elevation, null, 0.05).data;
  const v = view(m, depth, { smooth: { corners: ci, values } });
  const c = centreOf(m, 1, 1);
  close(waterLevelAt(v, c.lon, c.lat).level, 11, 1e-5, 'centre');
  // towards a corner the level falls to the corner mean (11 + 3 × 10) / 4 = 10.25
  const near = { lon: c.lon + 0.49 * m.d, lat: c.lat + 0.49 * m.d };
  close(waterLevelAt(v, near.lon, near.lat).level, 11 + (10.25 - 11) * 0.98, 1e-4, 'corner');
  // near the middle of the side toward cell 5: both of the side's corners are at 10.25
  const side = { lon: c.lon + 0.5 * m.d * 0.999, lat: c.lat };
  close(waterLevelAt(v, side.lon, side.lat).level, 11 + (10.25 - 11) * 0.999, 1e-4, 'side');
  const fw = fanWeights(m, 4, c.lon + 0.25 * m.d, c.lat);
  close(fw.w[0] + fw.w[1] + fw.w[2], 1, 1e-9);
  assert.ok(Math.min(...fw.w) >= -1e-9);
});

test('sampleHull: level and tilt from the plane through the wet samples', () => {
  // a tilted water surface: level rises 0.02 m per metre to the north
  const m = gridMesh(80, 80, -2.95, 54.88, 0.000005);     // ~0.3 × 0.55 m cells
  const cc = cellCentres(m), my = metresPerDegree(54.88).my;
  const depth = new Float32Array(m.nCells);
  for (let i = 0; i < m.nCells; i++) depth[i] = 1 + 0.02 * (cc.lat[i] - 54.88) * my;
  const v = view(m, depth);
  const p = centreOf(m, 40, 40);
  const s = sampleHull(v, p.lon, p.lat, 0, { ...BOAT_DEFAULTS, length: 6, beam: 3 });
  assert.ok(s.afloat); assert.equal(s.nWet, 5);
  close(s.gy, 0.02, 0.004, 'north slope'); close(s.gx, 0, 0.004, 'east slope');
  close(s.pitch, Math.atan(0.02), 0.004, 'bow up');
  close(s.level, 9 + depth[s.cell], 0.03, 'level at the centre');
  // centre on a dry cell: not afloat, resting on the bed
  depth[s.cell] = 0;
  const g = sampleHull(v, p.lon, p.lat, 0);
  assert.equal(g.afloat, false); close(g.level, 10, 1e-6);
});

test('relax: exponential approach', () => {
  close(relax(0, 1, 1, 1), 1 - Math.exp(-1), 1e-12);
  assert.equal(relax(NaN, 2, 0.1, 1), 2);
  assert.equal(relax(0, 2, 0.1, 0), 2);
});

// A uniform current over a strip of water (wet where j < 10 of 20 rows)
function strip() {
  const m = gridMesh(60, 20);
  const depth = new Float32Array(m.nCells);
  for (let j = 0; j < 20; j++) for (let i = 0; i < 60; i++) depth[j * 60 + i] = j < 10 ? 1 : 0;
  const v = view(m, depth);
  const env = (u, w) => ({
    isWet: (lon, lat) => { const s = waterLevelAt(v, lon, lat); return !!(s && s.wet); },
    flowAt: () => [u, w],
    cellAt: (lon, lat) => v.locator.find(lon, lat),
  });
  return { m, v, env };
}

test('stepBoat: drifts with the current (pos += u·dt once it has caught up)', () => {
  const { m, env } = strip();
  const p = centreOf(m, 10, 5);
  const b = newBoat(p.lon, p.lat, 0);
  stepBoat(b, {}, env(0.5, 0), 20);                 // ten drag times: at the current's speed
  close(b.ve, 0.5, 1e-3); close(b.vn, 0, 1e-9);
  const lon0 = b.lon;
  stepBoat(b, {}, env(0.5, 0), 4);
  close((b.lon - lon0) * metresPerDegree(b.lat).mx, 2, 0.01, 'east 2 m in 4 s');
  close(b.lat, p.lat, 1e-12);
  assert.equal(b.grounded, false);
});

test('stepBoat: displacement is the integral of the relaxing velocity', () => {
  const { m, env } = strip();
  const p = centreOf(m, 10, 5);
  const b = newBoat(p.lon, p.lat, 0), T = 2;
  stepBoat(b, {}, env(1, 0), T);                    // from rest: x = u (T − τ (1 − e^{−T/τ}))
  const tau = BOAT_DEFAULTS.drag, x = T - tau * (1 - Math.exp(-T / tau));
  close((b.lon - p.lon) * metresPerDegree(p.lat).mx, x, 1e-3);
});

test('stepBoat: thrust and helm', () => {
  const { m, env } = strip();
  const p = centreOf(m, 10, 5);
  const b = newBoat(p.lon, p.lat, Math.PI / 2);     // heading east
  stepBoat(b, { throttle: 1 }, env(0, 0), 30);
  close(b.ve, BOAT_DEFAULTS.thrust * BOAT_DEFAULTS.drag, 1e-3, 'top speed through still water');
  const h0 = b.heading;
  stepBoat(b, { steer: 1 }, env(0, 0), 0.5);
  close(wrapAngle(b.heading - h0), 0.5 * BOAT_DEFAULTS.turnRate, 1e-9, 'turns to starboard');
});

test('stepBoat: grounds at the edge of the water and slides along it', () => {
  const { m, v, env } = strip();
  const p = centreOf(m, 10, 5);
  const b = newBoat(p.lon, p.lat, 0);
  stepBoat(b, {}, env(0, 1), 60);                   // a current to the north, onto the bank
  assert.equal(b.grounded, true);
  const s = waterLevelAt(v, b.lon, b.lat);
  assert.ok(s.wet, 'still in a wet cell');
  assert.ok(b.lat < m.lat0 + 10 * m.d && b.lat > m.lat0 + 9 * m.d, 'at the last wet row');
  const lon0 = b.lon;
  stepBoat(b, {}, env(0.5, 1), 4);                  // obliquely onto the bank: slides east
  assert.ok(b.lon > lon0, 'slid along the bank');
  assert.ok(waterLevelAt(v, b.lon, b.lat).wet);
});

test('stepBoat: left dry it stays put; it can be driven back into the water', () => {
  const { m, env } = strip();
  const p = centreOf(m, 10, 10);                    // first dry row
  const b = newBoat(p.lon, p.lat, Math.PI);         // heading south, toward the water
  stepBoat(b, {}, env(1, 0), 5);
  assert.equal(b.grounded, true); assert.equal(b.lon, p.lon); assert.equal(b.lat, p.lat);
  stepBoat(b, { throttle: 1 }, env(0, 0), 1);
  assert.ok(b.lat < p.lat, 'poled south within its cell'); assert.equal(b.grounded, true);
  stepBoat(b, { throttle: 1 }, env(0, 0), 12);
  assert.ok(b.lat < m.lat0 + 10 * m.d, 'into the water'); assert.equal(b.grounded, false);
});

test('startCell: nearest deep enough wet cell, else nearest wet, else deepest', () => {
  const depth = Float32Array.from([0, 0.2, 0.8, 0, 1.5]);
  const centres = { lon: Float64Array.from([0, 1, 2, 3, 4]), lat: new Float64Array(5) };
  assert.equal(startCell(depth, centres, 0.05, 0.9, 0), 2);
  assert.equal(startCell(depth, centres, 0.05, 0.9, 0, 0.1), 1);
  assert.equal(startCell(depth, centres, 0.05, 0.9, 0, 5), 1);
  assert.equal(startCell(depth, centres, 0.05, NaN, NaN), 4);
  assert.equal(startCell(depth, centres, 0.05, 0.9, 0, 0.5, i => i !== 2), 4);
  assert.equal(startCell(new Float32Array(5), centres, 0.05, 0, 0), -1);
});

test('smooth playback: the boat follows the blend of two frames as the shader draws it', () => {
  const m = gridMesh(3, 3);
  const d0 = new Float32Array(m.nCells).fill(1), d1 = new Float32Array(m.nCells).fill(2);
  d0[0] = 0; d1[0] = 0.5;                         // cell 0 dry in the first frame, wet in the second
  const c = centreOf(m, 1, 1), c0 = centreOf(m, 0, 0);
  const v = view(m, d0, { blend: { w: 0.25, depth: d1 } });
  close(depthOf(v, 4), 1.25, 1e-6);
  close(waterLevelAt(v, c.lon, c.lat).level, 9 + 1.25, 1e-6);
  assert.equal(waterLevelAt(v, c0.lon, c0.lat).wet, true, 'blended depth 0.125 ≥ 0.05');
  assert.equal(waterLevelAt({ ...v, blend: { w: 0.05, depth: d1 } }, c0.lon, c0.lat).wet, false);
  assert.equal(depthOf({ ...v, blend: null }, 4), 1);
  close(depthOf({ ...v, blend: { w: 1, depth: d1 } }, 4), 2, 0);
  // smooth surface: corner values blended where both frames are wet there, else the wet frame's
  const ci = cornerIndex(m);
  const v0 = cornerValues(ci, d0, m.base, m.elevation, null, 0.05).data;
  const v1 = cornerValues(ci, d1, m.base, m.elevation, null, 0.05).data;
  const sv = { ...v, smooth: { corners: ci, values: v0 }, blend: { w: 0.5, depth: d1, values: v1 } };
  const sw = { lon: c.lon - 0.49 * m.d, lat: c.lat - 0.49 * m.d };    // corner of cells 0, 1, 3, 4: wet in both (10 and 10.625)
  close(waterLevelAt(sv, sw.lon, sw.lat).level, 0.02 * 10.5 + 0.98 * 10.3125, 1e-4);
  const out = { lon: c0.lon - 0.49 * m.d, lat: c0.lat - 0.49 * m.d };  // cell 0's outer corner: dry, then 9.5: the wet frame's
  close(waterLevelAt(sv, out.lon, out.lat).level, 0.02 * 9.25 + 0.98 * 9.5, 1e-4);
});

test('SGS: afloat in a sub-grid channel at the level drawn, and can drive along it', () => {
  // a 5 × 3 grid; the middle row is a channel: water level 9.6 (base 9 + 0.6) under a mean bed of 10.5
  const m = gridMesh(5, 3);
  const depth = new Float32Array(m.nCells);
  for (let i = 0; i < 5; i++) { depth[5 + i] = 0.6; m.elevation[5 + i] = 10.5; }
  const ci = cornerIndex(m);
  const values = cornerValues(ci, depth, m.base, m.elevation, null, 0.05).data;
  const v = view(m, depth, { smooth: { corners: ci, values } });
  const q = centreOf(m, 2, 1);
  const s = waterLevelAt(v, q.lon, q.lat);
  assert.equal(s.wet, true); assert.equal(s.subgrid, true); close(s.level, 9.6, 1e-6);
  // toward the bank the drawn (smooth) surface goes to the corner means: only the channel's cells are wet there
  const off = { lon: q.lon + 0.3 * m.d, lat: q.lat + 0.3 * m.d };
  close(waterLevelAt(v, off.lon, off.lat).level, 9.6, 1e-6);
  const h = sampleHull(v, q.lon, q.lat, Math.PI / 2, { ...BOAT_DEFAULTS, length: 4, beam: 2 });
  assert.equal(h.afloat, true); close(h.level, 9.6, 1e-6);
  // the start cell: the channel (0.6 m ≥ 0.5) — before 0.10.x it was refused
  const cc = cellCentres(m);
  assert.equal(startCell(depth, cc, 0.05, q.lon, q.lat), 7);
  // drive east along the channel: it moves, stays wet
  const b = newBoat(q.lon, q.lat, Math.PI / 2);
  const env = {
    isWet: (lon, lat) => { const w = waterLevelAt(v, lon, lat); return !!(w && w.wet); },
    cellAt: (lon, lat) => v.locator.find(lon, lat), flowAt: () => [0, 0],
  };
  stepBoat(b, { throttle: 1, steer: 0 }, env, 1, BOAT_DEFAULTS);
  assert.ok(b.lon > q.lon); assert.equal(b.grounded, false);
});
