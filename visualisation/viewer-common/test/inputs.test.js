// The run's inputs (js/inputs.js): sources, boundary sides, the series as
// drawn, cumulative volumes and the Run tab's summary — on the server's
// /api/inputs answers of the local fixture (test/vis_local_fixture.jl: a
// stored record and one derived from a run's options; FLOODA5_LOCAL_FIXTURE:
// another fixture, as local.test.js).

import { test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import {
  displayKind, hasInputs, sourceList, kindCounts, kindStyle, sideCode, boundarySegments, SIDE_TYPES, seriesAt, seriesCurve,
  curveIntegral, rainCurve, cumulativeVolumes, volumeLines, rainTotal, inputsSummary, segmentDist2, fmtVolume,
  isInputPlot, INPUT_PLOTS,
} from '../js/inputs.js';
import { renderRun } from '../js/info.js';

const FIX = JSON.parse(readFileSync(process.env.FLOODA5_LOCAL_FIXTURE || new URL('./fixtures/local_run.json', import.meta.url), 'utf8'));
const answer = name => FIX.runs.find(r => r.name === name).requests.find(q => q.path === '/api/inputs').json;
const STORED = answer('sgs_fixture.h5'), DERIVED = answer('depth_fixture.h5');
const near = (a, b, e = 1e-9) => assert.ok(Math.abs(a - b) <= e * Math.max(1, Math.abs(b)), `${a} vs ${b}`);

test('hasInputs: a record with groups; none for unavailable or empty answers', () => {
  assert.ok(hasInputs(STORED) && hasInputs(DERIVED));
  assert.ok(!hasInputs(null));
  assert.ok(!hasInputs({ available: false, note: 'a format-1 file' }));
  assert.ok(!hasInputs({ available: true }));
});

test('sourceList: one entry per source, its series from the CSR offsets', () => {
  const s = sourceList(STORED);
  assert.equal(s.length, 3);
  assert.deepEqual(s.map(x => x.kind), ['inflow', 'injection', 'inflow']);
  assert.deepEqual(s[0].t, [0, 600, 1800]); assert.deepEqual(s[0].q, [0.5, 2, 1]);
  assert.deepEqual(s[1].t, [0]); assert.equal(s[1].interp, 'constant');
  assert.equal(s[2].origin, 'bci-edge'); assert.equal(s[2].width, 12.5); assert.ok(Number.isNaN(s[0].width));
  assert.equal(s[2].cell, 5); assert.equal(s[2].cellId, 'c6');
  assert.deepEqual(kindCounts(s), { inflow: 2, injection: 1 });
  // derived: inflows without series, a point without coordinates (null → NaN), its cell −1
  const d = sourceList(DERIVED);
  assert.equal(d.length, 5);
  assert.deepEqual(d.map(x => x.t.length), [1, 1, 0, 0, 0]);
  assert.ok(Number.isNaN(d[4].lat) && d[4].cell === -1);
  assert.ok(Number.isNaN(d[1].q[0]));                 // (rain point on a cell without an area: null)
  assert.equal(kindStyle('rain_point').shape, 'circle');
  assert.equal(kindStyle('mystery').label, 'mystery');
});

test('boundarySegments: codes by type, edge inflows apart, counts', () => {
  const b = boundarySegments(STORED);
  assert.equal(b.n, 4);
  assert.deepEqual(Array.from(b.code, c => SIDE_TYPES[c]), ['open', 'critical', 'closed', 'inflow']);
  assert.deepEqual(b.counts, { closed: 1, open: 1, critical: 1, inflow: 1, other: 0 });
  assert.equal(b.source[3], 2);
  assert.equal(sideCode('fixed_level', -1), 4);
  // sides without both end points are dropped
  const c = boundarySegments({ boundaries: { cell: [0, 1], type: ['open', 'open'], source: [-1, -1], width_m: [1, 1],
                                             lon_a: [0, null], lat_a: [0, 0], lon_b: [1, 1], lat_b: [0, 0] } });
  assert.equal(c.n, 1);
  assert.equal(boundarySegments(DERIVED).n, 0);       // (a derived record has no sides)
});

test('seriesAt and seriesCurve: linear holds the ends, step starts at its knots, constant is flat', () => {
  const t = [0, 600, 1800], y = [0.5, 2, 1];
  near(seriesAt(t, y, 'linear', 300), 1.25);
  assert.equal(seriesAt(t, y, 'linear', -5), 0.5); assert.equal(seriesAt(t, y, 'linear', 4000), 1);
  assert.equal(seriesAt(t, y, 'step', -1), 0); assert.equal(seriesAt(t, y, 'step', 600), 2); assert.equal(seriesAt(t, y, 'step', 599), 0.5);
  assert.equal(seriesAt([0], [3], 'constant', 99), 3);
  assert.ok(Number.isNaN(seriesAt([], [], 'linear', 0)));
  // the curve over [100, 1200]: the knot inside, the ends interpolated
  const c = seriesCurve(t, y, 'linear', 100, 1200);
  assert.deepEqual(c.t, [100, 600, 1200]);
  near(c.y[0], 0.75); near(c.y[2], 1.5);
  // a staircase over [0, 1000]
  const s = seriesCurve([0, 300, 900], [1, 2, 0], 'step', 0, 1000);
  assert.deepEqual(s.t, [0, 300, 300, 900, 900, 1000]);
  assert.deepEqual(s.y, [1, 1, 2, 2, 0, 0]);
  near(curveIntegral(s), 300 + 1200);
  assert.deepEqual(seriesCurve([0], [0.25], 'constant', 0, 1800), { t: [0, 1800], y: [0.25, 0.25] });
  assert.deepEqual(seriesCurve([], [], 'linear', 0, 10), { t: [], y: [] });
});

test('rainCurve and rainTotal: the stepped series (plus a constant rate), the constant rain', () => {
  const r = rainCurve(STORED, 0, 1800);
  assert.deepEqual(r.t, [0, 300, 300, 900, 900, 1800]);
  near(r.y[2], 2e-5);
  const plus = rainCurve({ ...STORED, rainfall: { ...STORED.rainfall, attrs: { ...STORED.rainfall.attrs, constant_rate_m_s: 1e-6 } } }, 0, 1800);
  near(plus.y[0], 1.1e-5);
  const d = rainCurve(DERIVED, 0, 90);
  assert.deepEqual(d.t, [0, 90]); near(d.y[1], 2e-6);
  // totals: applied rows when the run has them, else the hyetograph's integral
  const ta = rainTotal(STORED, 0, 1800);
  assert.equal(ta.from, 'applied'); near(ta.m3, 0.32 * 1800); near(ta.mm, (0.32 * 1800 / 32000) * 1000);
  const td = rainTotal(DERIVED, 0, 90);
  assert.equal(td.from, 'series'); near(td.mm, 2e-6 * 90 * 1000); near(td.m3, 2e-6 * 90 * 24000);
  assert.equal(rainCurve({ rainfall: { attrs: { kind: 'none', constant_rate_m_s: 0 }, t: [], rate_m_s: [] } }, 0, 1), null);
  assert.equal(rainCurve({ rainfall: { attrs: { kind: 'series', constant_rate_m_s: 0 }, t: [], rate_m_s: [] } }, 0, 1), null);
});

test('cumulativeVolumes: running totals, the balance on the domain line, a first point at t_before', () => {
  const v = cumulativeVolumes(STORED);
  assert.deepEqual(v.t, [0, 60, 120, 300, 600, 900, 1800]);
  near(v.rain[6], 0.32 * 1800); near(v.sources[6], 0.85 * 1800); near(v.boundary[6], 0.05 * 1800);
  near(v.domain[6], 1980);
  near(v.balance[6], (0.32 + 0.85 - 0.05) * 1800);
  const keys = volumeLines(v).map(l => l.key);
  assert.deepEqual(keys, ['rain', 'sources', 'boundary', 'domain', 'balance']);   // (other, clamp: all zero)
  // a restarted run: the totals before its rows
  const ap = { ...STORED.applied, attrs: { ...STORED.applied.attrs, t_before: -60, rain_before_m3: 10, domain_before_m3: 5 },
               sources_before_m3: [1, 2, null] };
  const w = cumulativeVolumes({ applied: ap });
  assert.equal(w.t[0], -60); assert.equal(w.rain[0], 10); assert.equal(w.sources[0], 3); assert.equal(w.domain[0], 5);
  assert.equal(cumulativeVolumes(DERIVED), null);
  assert.deepEqual(volumeLines(null), []);
});

test('inputsSummary: counts by kind, the rain and its total, the sides; a derived record says so', () => {
  const rows = Object.fromEntries(inputsSummary(STORED, { t0: 0, t1: 1800 }));
  assert.equal(rows['Point sources'], '3 (2 inflows, 1 injection)');
  assert.match(rows.Rainfall, /^a series \(step\): rain\.csv; 18 mm, 576 m³ applied$/);
  assert.equal(rows['Boundary sides'], '4 (1 open, 1 critical, 1 closed, 1 with an edge inflow)');
  assert.ok(!('Record' in rows));
  const d = Object.fromEntries(inputsSummary(DERIVED, { t0: 0, t1: 90 }));
  assert.match(d['Point sources'], /^5 \(3 inflows, 1 injection, 1 rain point\)$/);
  assert.match(d.Rainfall, /^uniform, 7\.2 mm\/h; 0\.18 mm, 4\.32 m³ over the run$/);
  assert.ok(!('Boundary sides' in d) && d.Record);
  assert.deepEqual(inputsSummary({ available: false }), []);
  // in the Run tab, before the input files
  const html = renderRun({ label: 'x', inputs: [{ role: 'rain', original_path: 'r.csv' }] }, null, inputsSummary(STORED, { t0: 0, t1: 1800 }));
  assert.match(html, /<h3>Inputs<\/h3><\/summary><dl><dt>Point sources<\/dt><dd>3 \(2 inflows, 1 injection\)/);
  assert.ok(html.indexOf('<h3>Inputs</h3>') < html.indexOf('<h3>Input files</h3>'));
  assert.ok(!renderRun({ label: 'x' }).includes('<h3>Inputs</h3>'));
});

test('helpers: segment distance, volumes as text, the input plots', () => {
  assert.equal(segmentDist2(5, 3, 0, 0, 10, 0), 9);
  assert.equal(segmentDist2(-4, 3, 0, 0, 10, 0), 25);
  assert.equal(segmentDist2(1, 1, 2, 2, 2, 2), 2);
  assert.equal(fmtVolume(1234.4), '1,234 m³');
  assert.equal(fmtVolume(4.321), '4.32 m³');
  assert.equal(fmtVolume(NaN), '–');
  assert.ok(isInputPlot('input_q') && !isInputPlot('depth') && !isInputPlot('toString'));
  assert.equal(INPUT_PLOTS.input_rain.unit, 'mm/h');
});

test('displayKind: .bci entries are inflows', () => {
  assert.equal(displayKind('injection', 'bci-edge'), 'inflow');
  assert.equal(displayKind('inflow', 'bci-point'), 'inflow');
  assert.equal(displayKind('injection', 'injection-point'), 'injection');
  assert.equal(displayKind('rain_point', 'rainpoint'), 'rain_point');
});
