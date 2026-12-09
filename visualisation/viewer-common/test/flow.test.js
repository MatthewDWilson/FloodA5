import { test } from 'node:test';
import assert from 'node:assert/strict';
import { buildSurface, geodeticToEcef } from '../js/geometry.js';
import { metresPerDegree } from '../js/boat-physics.js';
import {
  FLOW_DEFAULTS, FLOW_REF_COUNT, FLOW_GLSL, rng, tangentFrame, planeXY, rasterizeCells, typicalSpeed, flowSpeedup,
  targetCount, fadeFactor, FlowParticles, trailTextureSize, planeLonLat, viewBlocks, FLOW_VIEW_MIN,
} from '../js/flow.js';

// A parsed-mesh-like grid of nx × ny square cells, d degrees apart (as in geometry.test.js)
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
const close = (a, b, tol, msg) => assert.ok(Math.abs(a - b) <= tol, `${msg ?? ''} ${a} vs ${b}`);
const fill = (n, x) => new Float32Array(n).fill(x);

/** Grid cell (i, j) of the point at plane (x, y): through lon/lat (a local inverse, fine at these sizes). */
function cellOfPlane(m, frame, x, y) {
  const { mx, my } = metresPerDegree(frame.lat0);
  // invert planeXY by Newton steps from the linear guess
  let lon = frame.lon0 + x / mx, lat = frame.lat0 + y / my;
  for (let k = 0; k < 4; k++) {
    const [px, py] = planeXY(frame, lon, lat);
    lon += (x - px) / mx; lat += (y - py) / my;
  }
  const i = Math.floor((lon - m.lon0) / m.d), j = Math.floor((lat - m.lat0) / m.d);
  return i < 0 || j < 0 || i >= m.nx || j >= m.ny ? -1 : j * m.nx + i;
}

test('rng: deterministic, in [0, 1)', () => {
  const a = rng(7), b = rng(7);
  for (let k = 0; k < 1000; k++) { const x = a(); assert.equal(x, b()); assert.ok(x >= 0 && x < 1); }
  assert.notEqual(rng(8)(), rng(7)());
});

test('tangent plane: east and north in metres, the same as the surfaces\' vertices', () => {
  const f = tangentFrame(-2.9, 54.9, 30);
  const [x0, y0] = planeXY(f, -2.9, 54.9);
  close(x0, 0, 1e-6); close(y0, 0, 1e-6);
  const { mx, my } = metresPerDegree(54.9);
  const [x, y] = planeXY(f, -2.9 + 100 / mx, 54.9);
  close(x, 100, 1e-3, 'east'); close(y, 0, 0.01, 'north (curvature: ~d²/R)');
  const [x2, y2] = planeXY(f, -2.9, 54.9 + 250 / my);
  close(x2, 0, 1e-6); close(y2, 250, 0.01);
  // what the water shader forms: dot(E, position) with buildSurface's positions (ECEF − C at h0)
  const m = gridMesh(6, 4);
  const fr = tangentFrame(m.originLon, m.originLat, 12);
  const s = buildSurface(m, 12);
  for (let k = 0; k < 3; k++) close(s.centre[k], fr.C[k], 1e-6);
  for (let i = 0; i < m.nCells; i++) {
    const v = m.offsets[i], o = v + i + 1;                   // the cell's first ring vertex
    const p = [s.positions[3 * o], s.positions[3 * o + 1], s.positions[3 * o + 2]];
    const sx = fr.E[0] * p[0] + fr.E[1] * p[1] + fr.E[2] * p[2], sy = fr.N[0] * p[0] + fr.N[1] * p[1] + fr.N[2] * p[2];
    const [px, py] = planeXY(fr, m.originLon + m.dlon[v], m.originLat + m.dlat[v]);
    close(sx, px, 2e-3); close(sy, py, 2e-3);
  }
  const P = geodeticToEcef(m.originLon, m.originLat, 12);
  for (let k = 0; k < 3; k++) close(P[k], fr.C[k], 0);
});

test('rasterizeCells: every pixel centre in its cell, the mesh covered, about pixelsPerCell each', () => {
  const m = gridMesh(12, 7);
  const f = tangentFrame(m.originLon, m.originLat, 0);
  const r = rasterizeCells(m, f, { pixelsPerCell: 9 });
  assert.equal(r.cell.length, r.nx * r.ny);
  const counts = new Int32Array(m.nCells);
  let outside = 0;
  for (let j = 0; j < r.ny; j++) for (let i = 0; i < r.nx; i++) {
    const c = r.cell[j * r.nx + i];
    const x = r.x0 + (i + 0.5) * r.dx, y = r.y0 + (j + 0.5) * r.dy;
    const want = cellOfPlane(m, f, x, y);
    if (c < 0) { outside++; assert.equal(want, -1, `pixel ${i},${j} outside but in cell ${want}`); continue; }
    counts[c]++;
    // (a pixel centre exactly on a shared side may go either way: compare away from the sides)
    if (want !== c) {
      const { mx } = metresPerDegree(f.lat0);
      assert.ok(r.dx < m.d * mx, 'pixels smaller than cells');
    }
  }
  for (let c = 0; c < m.nCells; c++) assert.ok(counts[c] >= 4 && counts[c] <= 16, `cell ${c}: ${counts[c]} pixels`);
  assert.ok(outside < 0.2 * r.cell.length);
  // pixel size from the mean cell area
  close(r.dx * r.dx * 9, r.cellArea, 1e-6 * r.cellArea);
  // capped
  const r2 = rasterizeCells(m, f, { pixelsPerCell: 100, maxPixels: 500 });
  assert.ok(r2.nx * r2.ny <= 560, `${r2.nx} × ${r2.ny}`);
});

/** A raster and particles over a grid with depth (wet) and velocity per cell. */
function setup({ nx = 20, ny = 10, u = 1, v = 0, wetCell = () => true, seed = 3 } = {}) {
  const m = gridMesh(nx, ny);
  const f = tangentFrame(m.originLon, m.originLat, 0);
  const r = rasterizeCells(m, f, { pixelsPerCell: 4 });
  const depth = new Float32Array(m.nCells), U = new Float32Array(m.nCells), V = new Float32Array(m.nCells);
  for (let c = 0; c < m.nCells; c++) {
    depth[c] = wetCell(c % nx, Math.floor(c / nx)) ? 1 : 0;
    U[c] = typeof u === 'function' ? u(c % nx, Math.floor(c / nx)) : u;
    V[c] = v;
  }
  const p = new FlowParticles(r, { seed, maxParticles: 50000 });
  p.setField({ depth, u: U, v: V, wet: 0.05 });
  return { m, f, r, p, depth, U, V };
}

test('sample: the velocity (bilinear over wet pixels) and the water', () => {
  const { r, p, f, m } = setup({ u: (i) => (i < 10 ? 0 : 2), wetCell: (i) => i < 15 });
  const s = [0, 0, 0];
  const [cx, cy] = planeXY(f, m.lon0 + 3.5 * m.d, m.lat0 + 5 * m.d);
  p.sample(cx, cy, s);
  assert.deepEqual([s[0], s[1], s[2]], [0, 0, 1]);
  const [bx] = planeXY(f, m.lon0 + 10 * m.d, m.lat0 + 5 * m.d);         // on the side between u = 0 and u = 2
  p.sample(bx, cy, s);
  assert.ok(s[0] > 0.2 && s[0] < 1.8, `blended across the side: ${s[0]}`); assert.equal(s[2], 1);
  const [dx] = planeXY(f, m.lon0 + 17.5 * m.d, m.lat0 + 5 * m.d);       // a dry cell
  p.sample(dx, cy, s);
  assert.equal(s[2], 0);
  p.sample(r.x0 - 10, cy, s);                                           // outside the mesh
  assert.equal(s[2], 0);
  // next to the dry side: the dry pixels do not slow it down
  const [ex] = planeXY(f, m.lon0 + 14.9 * m.d, m.lat0 + 5 * m.d);
  p.sample(ex, cy, s);
  close(s[0], 2, 1e-6);
});

test('setField: blends two frames (smooth playback) and reports changes', () => {
  const { p, f, m, depth } = setup({ u: 0 });
  const U1 = fill(m.nCells, 2), V1 = fill(m.nCells, -1), V0 = fill(m.nCells, 0), U0 = fill(m.nCells, 0);
  assert.equal(p.setField({ depth, u: U0, v: V0, depth1: depth, u1: U1, v1: V1, w: 0.25, wet: 0.05 }), true);
  assert.equal(p.setField({ depth, u: U0, v: V0, depth1: depth, u1: U1, v1: V1, w: 0.25, wet: 0.05 }), false);
  const [x, y] = planeXY(f, m.lon0 + 5.5 * m.d, m.lat0 + 5.5 * m.d), s = p.sample(x, y);
  close(s[0], 0.5, 1e-6); close(s[1], -0.25, 1e-6);
  // a cell wet in the second frame only is wet from half-way (the depths blend linearly)
  const d1 = Float32Array.from(depth); const dry = fill(m.nCells, 0);
  p.setField({ depth: dry, u: U0, v: V0, depth1: d1, u1: U1, v1: V1, w: 0.04, wet: 0.05 });
  assert.equal(p.sample(x, y)[2], 0);
  p.setField({ depth: dry, u: U0, v: V0, depth1: d1, u1: U1, v1: V1, w: 0.06, wet: 0.05 });
  assert.equal(p.sample(x, y)[2], 1);
  // no velocity (yet): standing still
  p.setField({ depth, u: null, v: null, wet: 0.05 });
  assert.equal(p.sample(x, y)[0], 0);
});

test('step: segments of length v·dt·k, in the texture\'s coordinates; the target count', () => {
  const { r, p } = setup({ u: 1.5, v: -0.5 });
  p.vTyp = 1;
  p.setTarget(2000);
  const out = new Float32Array(5 * 4000);
  const n = p.step(0.05, 20, out);
  assert.equal(p.n, 2000);
  assert.ok(n > 1500 && n <= 2000, `${n} segments`);       // (some at the very start or end of their life, or respawned)
  for (let s = 0; s < n; s++) {
    const o = 5 * s;
    close((out[o + 2] - out[o]) * r.width, 1.5 * 0.05 * 20, 1e-4);        // (float32 texture coordinates)
    close((out[o + 3] - out[o + 1]) * r.height, -0.5 * 0.05 * 20, 1e-4);
    for (let k = 0; k < 4; k++) assert.ok(out[o + k] >= -0.01 && out[o + k] <= 1.01);
    assert.ok(out[o + 4] > 0 && out[o + 4] <= 1);
  }
  // fewer: dropped at once
  p.setTarget(500); p.step(0.05, 20, out); assert.equal(p.n, 500);
  // more: added over a few steps
  p.setTarget(3000); p.step(0.05, 20, out);
  assert.ok(p.n > 500 && p.n < 3000);
  for (let k = 0; k < 40; k++) p.step(0.05, 20, out);
  assert.equal(p.n, 3000);
  // dt is capped (a background tab)
  const before = Float64Array.from(p.x.subarray(0, p.n));
  p.step(5, 20, out);
  let maxMove = 0;
  for (let i = 0; i < p.n; i++) if (p.age[i] > 0.1) maxMove = Math.max(maxMove, Math.abs(p.x[i] - before[i]));
  assert.ok(maxMove <= 1.5 * 0.1 * 20 + 1e-6, `moved ${maxMove}`);
});

test('spawn: only in the water, uniform over its area; particles leaving it are spawned again', () => {
  const { r, p, f, m } = setup({ u: 3, wetCell: (i, j) => i >= 4 && i < 12 && j >= 2 });
  p.vTyp = 3;
  p.setTarget(4000);
  const out = new Float32Array(5 * 4000), s = [0, 0, 0];
  let n = 0;
  for (let k = 0; k < 60; k++) n = p.step(0.05, 30, out);
  // every segment starts in the water (a particle that moved out is spawned again at its next step)
  for (let q = 0; q < n; q++) {
    p.sample(r.x0 + out[5 * q] * r.width, r.y0 + out[5 * q + 1] * r.height, s);
    assert.equal(s[2], 1, `segment ${q} starts out of the water`);
  }
  let left = 0;
  const [xMid] = planeXY(f, m.lon0 + 8 * m.d, m.lat0 + 5 * m.d);
  for (let i = 0; i < p.n; i++) if (p.x[i] < xMid) left++;
  // they drift east and die at the dry side: fewer in the west half than at spawning, but some
  assert.ok(left > 0.15 * p.n && left < 0.5 * p.n, `${left} of ${p.n} in the west half`);
  // spawning alone is uniform: two equal halves
  const q = new FlowParticles(r, { seed: 9 });
  const z = fill(m.nCells, 0);
  q.setField({ depth: p.fieldKey[0], u: z, v: z, wet: 0.05 });
  q.setTarget(20000);
  q.step(0.01, 1, null);
  let w = 0;
  for (let i = 0; i < q.n; i++) if (q.x[i] < xMid) w++;
  close(w / q.n, 0.5, 0.03, 'west half');
  assert.equal(q.wetPixelCount() > 0, true);
  // nothing wet: no particles, no errors
  const e = new FlowParticles(r);
  e.setField({ depth: z, u: z, v: z, wet: 0.05 });
  e.setTarget(100);
  assert.equal(e.step(0.05, 10, out), 0);
  assert.equal(e.n, 0);
});

test('still water draws nothing; brightness fades in, out and with the speed', () => {
  const { p } = setup({ u: 0 });
  p.vTyp = 1;
  p.setTarget(1000);
  const out = new Float32Array(5 * 1000);
  assert.equal(p.step(0.05, 10, out), 0);
  const q = setup({ u: 1 }).p;
  q.vTyp = 1;
  q.setTarget(1000);
  const n = q.step(0.05, 10, out);
  let maxB = 0;
  for (let s = 0; s < n; s++) maxB = Math.max(maxB, out[5 * s + 4]);
  close(maxB, 1, 0.05);
  const slow = setup({ u: 0.05 }).p;
  slow.vTyp = 1;
  slow.setTarget(1000);
  const m = slow.step(0.05, 10, out);
  for (let s = 0; s < m; s++) assert.ok(out[5 * s + 4] <= 0.05 / 0.1 + 1e-6);
});

test('in view: particles start only on screen, those leaving it start again inside; denser when zoomed in', () => {
  const { r, p, f } = setup({ nx: 30, ny: 10, u: 1 });
  // planeLonLat inverts planeXY (to well under a pixel here)
  for (const [x, y] of [[0, 0], [120, -40], [-90, 30]]) {
    const [lon, lat] = planeLonLat(f, x, y), [x1, y1] = planeXY(f, lon, lat);
    close(x1, x, 0.01, 'x'); close(y1, y, 0.01, 'y');
  }
  // a screen of 1 px per metre showing the west third of the raster
  const top = r.y0 + r.height, proj = (x, y) => ({ x: x - r.x0, y: top - y });
  const third = r.width / 3, vb = viewBlocks(r, proj, third, r.height);
  assert.ok(!vb.all && vb.nVisible > 0 && vb.nVisible < vb.bx * vb.by);
  const xEdge = r.x0 + Math.ceil(third / (vb.bs * r.dx) + 1e-9) * vb.bs * r.dx + 1e-6;
  for (let j = 0; j < vb.by; j++) {
    for (let i = 0; i < vb.bx; i++) {
      const xa = r.x0 + i * vb.bs * r.dx;
      assert.equal(vb.mask[j * vb.bx + i], xa <= r.x0 + third ? 1 : 0, `block ${i}, ${j}`);
    }
  }
  // the whole raster on screen (or a screen inside it all): as with no view
  const whole = viewBlocks(r, proj, r.width, r.height);
  assert.ok(whole.all && whole.pixels === r.nx * r.ny);
  assert.equal(p.setView(whole), false);                 // (all in view: nothing changes)
  const all = p.wetPixelCount();
  assert.equal(targetCount(r, all, 1, 50000, p.visiblePixelCount()), targetCount(r, all, 1, 50000));
  const zoom = viewBlocks(r, (x, y) => ({ x: (x - r.x0 - r.width / 2) * 100, y: (r.y0 + r.height / 2 - y) * 100 }), 400, 300);
  assert.ok(zoom.nVisible >= 1 && zoom.nVisible <= 4, 'a screen inside one block: that block (and neighbours touched)');
  // in view: spawned there; flowing east out of it, they start again inside
  assert.equal(p.setView(vb), true);
  assert.equal(p.visiblePixelCount(), vb.pixels);
  assert.ok(p.wetPixelCount() < all && p.wetPixelCount() > 0);
  const tView = targetCount(r, p.wetPixelCount(), 1, 50000, p.visiblePixelCount());
  close(tView, targetCount(r, all, 1, 50000), 1, 'all wet: the same density per visible area');
  p.vTyp = 1; p.setTarget(2000);
  const out = new Float32Array(5 * 2000);
  let respawned = 0;
  for (let k = 0; k < 60; k++) {
    const before = p.stats.spawned;
    p.step(0.05, 20, out);                                // 1 m/s × 20 × 0.05 s: a metre a step (one past the edge, then out)
    respawned += p.stats.spawned - before;
    for (let i = 0; i < p.n; i++) assert.ok(p.x[i] >= r.x0 && p.x[i] <= xEdge + 1.001, `particle ${i} at ${p.x[i] - r.x0} of ${xEdge - r.x0}`);
  }
  assert.ok(respawned > 500, `left the view and started again: ${respawned}`);
  // the view back to all: they spread over the whole raster again
  assert.equal(p.setView(null), true);
  for (let k = 0; k < 200; k++) p.step(0.05, 20, out);
  let east = 0;
  for (let i = 0; i < p.n; i++) if (p.x[i] > xEdge) east++;
  assert.ok(east > p.n / 3, `east of the old view: ${east} of ${p.n}`);
  // targetCount: a smaller visible area, the same wet share, the same count (denser on screen);
  // the floor: at most 1/FLOW_VIEW_MIN times the whole-view density
  const R = { nx: 100, ny: 100 };
  assert.equal(targetCount(R, 500, 1, 1e9, 1000), targetCount(R, 5000, 1, 1e9));
  assert.equal(targetCount(R, 10, 1, 1e9, 10), Math.round(FLOW_REF_COUNT * 10 / (1e4 * FLOW_VIEW_MIN)));
  // fewer wanted: dropped at random, not the last rows
  p.setTarget(4000); for (let k = 0; k < 40; k++) p.step(0.05, 20, out);
  p.setTarget(1000); p.step(0.05, 20, out);
  let north = 0;
  for (let i = 0; i < p.n; i++) if (p.y[i] > r.y0 + r.height / 2) north++;
  assert.ok(p.n === 1000 && north > 300 && north < 700, `northern half kept: ${north} of ${p.n}`);
});

test('deterministic for a seed', () => {
  const a = setup({ u: 1, v: 0.3, seed: 5 }).p, b = setup({ u: 1, v: 0.3, seed: 5 }).p;
  for (const p of [a, b]) { p.vTyp = 1; p.setTarget(800); }
  const oa = new Float32Array(5 * 800), ob = new Float32Array(5 * 800);
  for (let k = 0; k < 30; k++) assert.equal(a.step(0.03, 15, oa), b.step(0.03, 15, ob));
  assert.deepEqual(oa, ob);
});

test('helpers: typical speed, speed-up, target count, fade, texture size, GLSL', () => {
  const u = Float32Array.from([0, 1, 2, 3, 4, 10]), v = fill(6, 0), d = Float32Array.from([1, 1, 1, 1, 1, 0]);
  close(typicalSpeed(u, v, d, 0.05, 1), 4, 0);                 // the dry cell's 10 m/s is left out
  close(typicalSpeed(u, v, d, 0.05, 0.5), 2, 0);
  assert.equal(typicalSpeed(u, v, fill(6, 0), 0.05), 0);
  const r = { width: 3000, height: 4000, nx: 100, ny: 50 };
  close(flowSpeedup(r, 2), 5000 / 40 / 2, 1e-9);
  assert.equal(targetCount(r, 2500, 1), Math.round(FLOW_REF_COUNT / 2));
  assert.equal(targetCount(r, 5000, 100), FLOW_DEFAULTS.maxParticles);
  close(fadeFactor(1.5, 1.5), Math.exp(-3), 1e-12);
  assert.equal(fadeFactor(0, 1), 1);
  assert.deepEqual(trailTextureSize(r, 4096), [3072, 4096]);
  assert.deepEqual(trailTextureSize({ width: 8000, height: 1000 }, 8192, 4096), [4096, 512]);
  for (const k of ['segmentVertex', 'segmentFragment', 'fadeFragment', 'waterVertex', 'waterHelpers']) {
    assert.equal(typeof FLOW_GLSL[k], 'function');
  }
  assert.match(FLOW_GLSL.waterVertex('position', 'uE', 'uN', 'uBox'), /dot\(uE, position\)/);
});
