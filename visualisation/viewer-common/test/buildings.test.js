import { test } from 'node:test';
import assert from 'node:assert/strict';
import { Buildings, DEPTH_CLASSES, DRY, FLOODED_ALPHA, depthClass, classLabels } from '../js/buildings.js';

// 3 buildings × 3 frames (frame-major), as /api/buildings answers
const answer = {
  status: 'ready', n: 3, t: [0, 60, 120],
  feature_id: ['a', 'b', 'c'], name: ['', 'Mairie', ''], class: ['house', 'civic', 'house'],
  height_m: [8, 12, null], ground_elev_m: [300, 301, 302], area_m2: [100, 200, 50],
  lon: [6.1, 6.11, null], lat: [49.5, 49.51, null], n_cells: [4, 6, 0],
  depth: [0, 0, null,   0.05, 0.4, null,   0.7, 2.5, null],
};

test('depthClass and classLabels', () => {
  assert.equal(depthClass(0.05, 0.1), -1);
  assert.equal(depthClass(NaN, 0.1), -1);
  assert.equal(depthClass(0.1, 0.1), 0);
  assert.equal(depthClass(0.3, 0.1), 1);
  assert.equal(depthClass(5, 0.1), DEPTH_CLASSES.length - 1);
  assert.deepEqual(classLabels(0.1), ['0.10–0.30 m', '0.30–0.60 m', '0.60–1.0 m'.replace('1.0', '1'), '1–2 m', '≥ 2 m']);
  assert.deepEqual(classLabels(0.5), ['0.50–0.60 m', '0.60–1 m', '1–2 m', '≥ 2 m']);
});

test('Buildings: counts, histogram, colouring', () => {
  const B = new Buildings(answer);
  assert.equal(B.depthAt(1, 1), 0.4000000059604645);       // Float32
  assert.ok(Number.isNaN(B.depthAt(2, 0)));
  assert.deepEqual([...B.floodedCounts(0.1)], [0, 1, 2]);
  assert.deepEqual([...B.floodedCounts(0.5)], [0, 0, 2]);
  assert.equal(B.everFlooded(0.1), 2);
  assert.equal(B.everFlooded(3), 0);
  assert.ok(Math.abs(B.maxDepth(1) - 2.5) < 1e-6);
  assert.ok(Number.isNaN(B.maxDepth(2)));
  assert.deepEqual(B.histogram(2, 0.1), [0, 0, 1, 0, 1]);    // 0.7 → 0.6–1, 2.5 → ≥ 2
  assert.deepEqual(B.histogram(2, 0.5), [0, 1, 0, 1]);
  assert.equal(B.onMesh(), 2);
  const col = B.colouring(2, 0.1);
  assert.deepEqual(col('a'), [0xdd, 0x34, 0x97, FLOODED_ALPHA]);
  assert.deepEqual(col('b'), [0x7a, 0x01, 0x77, FLOODED_ALPHA]);
  assert.equal(col('c'), null);                              // no depth
  assert.equal(col('zzz'), null);                            // not a building of this layer
  assert.deepEqual(B.colouring(0, 0.1)('a'), [0xe6, 0xe6, 0xe6, DRY.alpha]);   // dry: lighter
  assert.equal(B.colouring(0, 0.1, { dry: false })('a'), null);               // dry: its own colours
  assert.deepEqual(B.colouring(99, 0.1)('a'), [0xdd, 0x34, 0x97, FLOODED_ALPHA]);   // clamped to the last frame
  assert.throws(() => new Buildings({ ...answer, depth: [0] }));
});

test('csvText: quoted, and a formula-like value kept as text', async () => {
  const { csvText } = await import('../js/buildings.js');
  assert.equal(csvText('Town Hall'), '"Town Hall"');
  assert.equal(csvText('say "hi"'), '"say ""hi"""');
  assert.equal(csvText(null), '""');
  assert.equal(csvText('=HYPERLINK("http://x","y")'), '"\'=HYPERLINK(""http://x"",""y"")"');
  for (const c of ['+', '-', '@', '\t', '\r']) assert.equal(csvText(`${c}1`), `"'${c}1"`);
  assert.equal(csvText('osm:way/1'), '"osm:way/1"');
  assert.equal(csvText('1-2 High St'), '"1-2 High St"');   // (only a leading character)
});

test('frameAtTime: the frame by time, not by index (a live run reindexed)', async () => {
  const { frameAtTime, Buildings } = await import('../js/buildings.js');
  const t = [0, 60, 120, 300];
  assert.equal(frameAtTime(t, 0), 0);
  assert.equal(frameAtTime(t, 120), 2);
  assert.equal(frameAtTime(t, 119.99999999), 2);            // (round-off)
  assert.equal(frameAtTime(t, 180), 2);                     // between: the last read before it
  assert.equal(frameAtTime(t, 900), 3);                     // after the last read: the last
  assert.equal(frameAtTime(t, -5), 0);
  assert.equal(frameAtTime([], 5), -1);
  assert.equal(frameAtTime(t, NaN), -1);
  // the viewer's frames [0, 120, 300, 360] after interior frames were dropped: its frame 1 (t = 120) is the buildings' 2
  const b = new Buildings({ n: 1, t, depth: [0, 0.1, 0.2, 0.3], feature_id: ['a'], name: [''], class: [''],
                            height_m: [1], ground_elev_m: [0], area_m2: [1], lon: [0], lat: [0], n_cells: [1] });
  assert.equal(b.frameAt(120), 2);
  assert.equal(b.depthAt(0, b.frameAt(120)), Math.fround(0.2));
});
