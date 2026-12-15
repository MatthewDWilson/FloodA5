import { test } from 'node:test';
import assert from 'node:assert/strict';
import { localXY, quantile, fitPlane, planeAt, blockQuantiles, offsetDiagnostics, diagnosticsLines, samplesCsv, finestSamples }
  from '../js/offset.js';

const near = (a, b, tol, msg) => assert.ok(Math.abs(a - b) <= tol, `${msg ?? ''} ${a} vs ${b}`);

test('fitPlane recovers an exact plane; null for collinear points', () => {
  const pts = [];
  for (let i = 0; i < 5; i++) for (let j = 0; j < 4; j++) pts.push({ x: i * 1000, y: j * 700, z: 47 + 0.002 * i * 1000 - 0.001 * j * 700 });
  const pl = fitPlane(pts);
  near(pl.a, 47, 1e-9); near(pl.b, 0.002, 1e-12); near(pl.c, -0.001, 1e-12);
  near(planeAt(pl, 500, 500), 47 + 1 - 0.5, 1e-9);
  assert.equal(fitPlane([{ x: 0, y: 0, z: 1 }, { x: 1, y: 1, z: 2 }, { x: 2, y: 2, z: 3 }]), null);
  assert.equal(fitPlane([{ x: 0, y: 0, z: 1 }]), null);
});

test('quantile and localXY', () => {
  assert.equal(quantile([3, 1, 2, NaN], 0.5), 2);
  near(quantile([0, 10], 0.3), 3, 1e-12);
  assert.ok(Number.isNaN(quantile([], 0.5)));
  const p = localXY(6.1, 49.6, 6.0, 49.6);
  near(p.x, 0.1 * Math.PI / 180 * 6371000 * Math.cos(49.6 * Math.PI / 180), 1e-6); near(p.y, 0, 1e-9);
});

test('blockQuantiles: a lower quantile per block ignores raised samples (trees)', () => {
  const pts = [];
  for (let k = 0; k < 400; k++) {
    const x = (k % 20) * 100, y = Math.floor(k / 20) * 100;
    pts.push({ x, y, z: 48 + (k % 3 === 0 ? 15 : 0) });     // a third raised by 15 m
  }
  const b = blockQuantiles(pts, { nb: 2, q: 0.3 });
  assert.equal(b.length, 4);
  for (const blk of b) { assert.equal(blk.n, 100); near(blk.z, 48, 1e-9); }
});

// a synthetic domain: ground offset 48 m rising 1 m/km to the east, trees on a fifth
function synthetic({ slopeE = 0.001, sag = 0 } = {}) {
  const s = [];
  for (let i = 0; i < 300; i++) {
    const lon = 6.0 + (i % 20) * 0.02, lat = 49.5 + Math.floor(i / 20) * 0.02;
    const { x } = localXY(lon, lat, 6.19, 49.64);
    const bed = 250 + (i % 7);
    const coarse = i % 4 === 0;
    const h = bed + 48 + slopeE * x + (i % 5 === 0 ? 20 : 0) - (coarse ? sag : 0);
    s.push({ cell: i, lon, lat, bed, h, detail: coarse ? 100 : 2 });
  }
  return s;
}

test('offsetDiagnostics: the ground trend, the spread without it, the samples by tile detail', () => {
  const dg = offsetDiagnostics(synthetic(), { q: 0.3, nb: 4 });
  assert.equal(dg.n, 300);
  near(dg.plane.slope, 1, 0.05, 'slope m/km');
  near(dg.plane.toward, 90, 3, 'rising toward the east');
  near(dg.plane.change, dg.extent.ew / 1000, 1.5, 'change across');
  assert.ok(dg.spread.after < dg.spread.before);
  const flat = offsetDiagnostics(synthetic({ slopeE: 0 }));
  assert.ok(flat.plane.slope < 0.05, `no trend: ${flat.plane.slope}`);
  near(flat.p30, 48, 0.01);
  // coarse tiles sagging 10 m show as a lower quantile in their detail class
  const sag = offsetDiagnostics(synthetic({ slopeE: 0, sag: 10 }));
  const fine = sag.byDetail.find(g => g.label === '≤ 4 m'), coarse = sag.byDetail.find(g => g.label === '> 64 m');
  assert.equal(fine.n + coarse.n, 300);
  near(fine.p30, 48, 0.01); near(coarse.p30, 38, 0.01);
  const lines = diagnosticsLines(sag);
  assert.ok(lines.some(l => l.startsWith('By tile detail')));
  assert.ok(lines[0].startsWith('Offset diagnostics: 300 of 300'));
});

test('offsetDiagnostics: unknown heights and details', () => {
  const s = synthetic().map((x, i) => ({ ...x, h: i % 2 ? NaN : x.h, detail: NaN }));
  const dg = offsetDiagnostics(s);
  assert.equal(dg.n, 150); assert.equal(dg.of, 300);
  assert.equal(dg.byDetail, undefined);
  assert.deepEqual(diagnosticsLines(offsetDiagnostics([])), ['Offset diagnostics: no samples.']);
});

test('samplesCsv', () => {
  const csv = samplesCsv([{ cell: 7, lon: 6.1, lat: 49.6, bed: 250, h: 298.25, detail: NaN }], { basemap: 'google3d' });
  const L = csv.trim().split('\n');
  assert.equal(L[0], '# basemap: google3d');
  assert.equal(L[1], 'cell,lon,lat,bed_m,basemap_m,basemap_minus_bed_m,tile_geometric_error_m');
  assert.equal(L[2], '7,6.1000000,49.6000000,250.00,298.25,48.25,');
});

test('finestSamples: the finest tile classes with enough samples; all without details', () => {
  const mk = (detail, n, d) => Array.from({ length: n }, (_, i) => ({ lon: 6 + i * 1e-4, lat: 49.5, bed: 300, h: 300 + d, detail }));
  const s = [...mk(2, 40, 47.9), ...mk(8, 100, 46), ...mk(100, 10, 40)];
  let f = finestSamples(s);
  assert.equal(f.maxDetail, 4); assert.equal(f.samples.length, 40);
  f = finestSamples([...mk(2, 10, 47.9), ...mk(8, 100, 46)]);      // too few fine ones: add the next class
  assert.equal(f.maxDetail, 16); assert.equal(f.samples.length, 110);
  f = finestSamples([...mk(2, 8, 47.9), ...mk(100, 6, 40)]);        // small sets: half of them is enough
  assert.equal(f.maxDetail, 4); assert.equal(f.samples.length, 8);
  f = finestSamples(mk(NaN, 20, 47));                               // terrain: no tile detail
  assert.equal(f.maxDetail, Infinity); assert.equal(f.samples.length, 20);
  f = finestSamples([...mk(2, 5, 47.9), { lon: 6, lat: 49, bed: 300, h: NaN, detail: 2 }]);
  assert.equal(f.samples.length, 5);                                // misses dropped
});
