import { test } from 'node:test';
import assert from 'node:assert/strict';
import { ringArea, triangulate, buildingPolygons, extrudeBuildings, buildingColours, vertexColours, heightSummary,
         DEFAULT_OPACITY, DRY_OPACITY, OSM_ATTRIBUTION_HTML } from '../js/osm-buildings.js';
import { Buildings, DEPTH_CLASSES, DRY } from '../js/buildings.js';
import { ecefToGeodetic } from '../js/geometry.js';

// total area of triangles over flat rings (concatenated points)
function triArea(rings, idx) {
  const xs = [], ys = [];
  for (const r of rings) for (let k = 0; k < r.length; k += 2) { xs.push(r[k]); ys.push(r[k + 1]); }
  let a = 0;
  for (let t = 0; t < idx.length; t += 3) {
    const [i, j, k] = [idx[t], idx[t + 1], idx[t + 2]];
    const o = (xs[j] - xs[i]) * (ys[k] - ys[i]) - (ys[j] - ys[i]) * (xs[k] - xs[i]);
    assert.ok(o > 0, 'triangles counter-clockwise');
    a += o / 2;
  }
  return { a, xs, ys };
}
const insideTri = (idx, xs, ys, px, py) => {
  for (let t = 0; t < idx.length; t += 3) {
    const [i, j, k] = [idx[t], idx[t + 1], idx[t + 2]];
    const s = (a, b) => (xs[b] - xs[a]) * (py - ys[a]) - (ys[b] - ys[a]) * (px - xs[a]);
    if (s(i, j) > 0 && s(j, k) > 0 && s(k, i) > 0) return true;
  }
  return false;
};

test('ringArea', () => {
  assert.equal(ringArea([0, 0, 2, 0, 2, 3, 0, 3]), 6);
  assert.equal(ringArea([0, 0, 0, 3, 2, 3, 2, 0]), -6);
  assert.equal(ringArea([0, 0, 2, 0, 2, 3, 0, 3, 0, 0]), 6);          // closed
});

test('triangulate: simple, concave, either orientation, repeats', () => {
  const sq = [0, 0, 1, 0, 1, 1, 0, 1];
  let t = triangulate([sq]);
  assert.equal(t.length, 6);
  assert.equal(triArea([sq], t).a, 1);
  const cw = [0, 0, 0, 1, 1, 1, 1, 0, 0, 0];                            // clockwise, closed
  t = triangulate([cw]);
  assert.equal(t.length, 6);
  assert.ok(Math.max(...t) <= 3);                                       // (the closing repeat is not used)
  assert.equal(triArea([cw], t).a, 1);
  const L = [0, 0, 3, 0, 3, 1, 1, 1, 1, 3, 0, 3];                       // concave: area 5
  t = triangulate([L]);
  const r = triArea([L], t);
  assert.equal(r.a, 5);
  assert.ok(!insideTri(t, r.xs, r.ys, 2, 2));                           // not over the notch
  const rep = [0, 0, 2, 0, 2, 0, 2, 1, 1, 1, 0, 1];                     // a repeated point, a straight corner
  assert.equal(triArea([rep], triangulate([rep])).a, 2);
  assert.equal(triangulate([[0, 0, 1, 1]]).length, 0);                  // not a polygon
});

test('triangulate: holes', () => {
  const outer = [0, 0, 10, 0, 10, 10, 0, 10];
  const hole = [4, 4, 6, 4, 6, 6, 4, 6];                                // counter-clockwise too: reoriented
  let t = triangulate([outer, hole]);
  let r = triArea([outer, hole], t);
  assert.ok(Math.abs(r.a - 96) < 1e-9);
  assert.ok(!insideTri(t, r.xs, r.ys, 5, 5));
  assert.ok(insideTri(t, r.xs, r.ys, 1.1, 2.3) && insideTri(t, r.xs, r.ys, 8.2, 5.3));
  const h2 = [1, 1, 2, 1, 2, 2, 1, 2], h3 = [7, 7, 9, 7, 9, 9, 7, 9];
  t = triangulate([outer, hole, h2, h3]);
  r = triArea([outer, hole, h2, h3], t);
  assert.ok(Math.abs(r.a - (100 - 4 - 1 - 4)) < 1e-9);
  for (const [x, y] of [[5, 5], [1.5, 1.5], [8, 8]]) assert.ok(!insideTri(t, r.xs, r.ys, x, y));
  // a U-shaped outline whose hole sits in one arm (the bridge must not cross the notch)
  const U = [0, 0, 9, 0, 9, 9, 6, 9, 6, 3, 3, 3, 3, 9, 0, 9];
  const hU = [1, 5, 2, 5, 2, 7, 1, 7];
  t = triangulate([U, hU]);
  r = triArea([U, hU], t);
  assert.ok(Math.abs(r.a - (81 - 18 - 2)) < 1e-9);
  assert.ok(!insideTri(t, r.xs, r.ys, 4.5, 6));
});

// two buildings: a 10 m square (outer ring only) and one with a courtyard; a third without ground
const lon0 = -2.94, lat0 = 54.89, kx = 6371000 * Math.PI / 180 * Math.cos(lat0 * Math.PI / 180), ky = 6371000 * Math.PI / 180;
const P = (x, y) => [lon0 + x / kx, lat0 + y / ky];
function ringLL(pts) { const lon = [], lat = []; for (const [x, y] of pts) { const [a, b] = P(x, y); lon.push(a); lat.push(b); } return { lon, lat }; }
const r1 = ringLL([[0, 0], [10, 0], [10, 10], [0, 10], [0, 0]]);
const r2 = ringLL([[20, 0], [20, 20], [40, 20], [40, 0], [20, 0]]);                 // clockwise: reoriented
const r2h = ringLL([[25, 5], [35, 5], [35, 15], [25, 15], [25, 5]]);
const r3 = ringLL([[60, 0], [70, 0], [70, 10], [60, 0]]);
const cat = (...rs) => ({ lon: rs.flatMap(r => r.lon), lat: rs.flatMap(r => r.lat) });
const all = cat(r1, r2, r2h, r3);
const answer = {
  status: 'ready', source: 'osm', n: 3, t: [0, 60],
  feature_id: ['osm:way/1', 'osm:relation/2', 'osm:way/3'], name: ['', 'School', ''], class: ['house', 'school', 'yes'],
  height_m: [6, 12, 7], ground_elev_m: [20, 22, null], area_m2: [100, 300, 50],
  lon: [P(5, 5)[0], P(22, 10)[0], P(65, 3)[0]], lat: [P(5, 5)[1], P(22, 10)[1], P(65, 3)[1]], n_cells: [1, 4, 1],
  depth: [0.05, 0, null, 0.5, 1.5, null],
  height_source: ['levels', 'height', 'default'],
  rings: { building: [0, 1, 1, 2], offsets: [0, 5, 10, 15, 19], inner: [false, false, true, false], lon: all.lon, lat: all.lat },
};

test('buildingPolygons', () => {
  const p = buildingPolygons(answer);
  assert.equal(p.length, 3);
  assert.equal(p[0].length, 1);
  assert.equal(p[0][0].outer.length, 8);                                 // closing repeat dropped
  assert.equal(p[1][0].holes.length, 1);
  assert.equal(p[1][0].holes[0].length, 8);
});

test('extrudeBuildings: heights, counts, normals', () => {
  const offset = 50;
  const g = extrudeBuildings(answer, { offset });
  assert.equal(g.n, 3);
  // building 0: roof 4 vertices, 2 triangles; walls 4 quads
  assert.equal(g.vertexStart[1] - g.vertexStart[0], 4 + 16);
  assert.equal(g.indexStart[1] - g.indexStart[0], 6 + 24);
  // building 1: roof 8 vertices (outline + courtyard), walls 8 quads
  assert.equal(g.vertexStart[2] - g.vertexStart[1], 8 + 32);
  assert.equal(g.vertexStart[3], g.vertexStart[2]);                     // no ground: nothing
  assert.equal(g.indices.length, g.indexStart[3]);
  assert.ok(Math.max(...g.indices) < g.vertexStart[3]);
  const geo = v => ecefToGeodetic(g.positions[3 * v] + g.origin[0], g.positions[3 * v + 1] + g.origin[1], g.positions[3 * v + 2] + g.origin[2]);
  const hs = new Set();
  for (let v = 0; v < g.vertexStart[1]; v++) hs.add(Math.round(geo(v).h * 1000) / 1000);
  assert.deepEqual([...hs].sort((a, b) => a - b), [70, 76]);            // ground 20 + offset 50, + 6 m
  assert.ok(Math.abs(geo(g.vertexStart[1]).h - (22 + 50 + 12)) < 1e-3);  // building 1's roof first
  // normals: unit; roofs up; walls level and facing away from the building's centre
  const c1 = P(5, 5);
  for (let v = 0; v < g.vertexStart[1]; v++) {
    const n = [g.normals[3 * v], g.normals[3 * v + 1], g.normals[3 * v + 2]];
    assert.ok(Math.abs(Math.hypot(...n) - 1) < 1e-6);
    const p = geo(v);
    const lo = p.lon * Math.PI / 180, la = p.lat * Math.PI / 180;
    const up = [Math.cos(la) * Math.cos(lo), Math.cos(la) * Math.sin(lo), Math.sin(la)];
    const dotUp = n[0] * up[0] + n[1] * up[1] + n[2] * up[2];
    if (v < 4) assert.ok(dotUp > 0.999);
    else {
      assert.ok(Math.abs(dotUp) < 1e-3);
      const E = [-Math.sin(lo), Math.cos(lo), 0], N = [-Math.sin(la) * Math.cos(lo), -Math.sin(la) * Math.sin(lo), Math.cos(la)];
      const ne = n[0] * E[0] + n[1] * E[1] + n[2] * E[2], nn = n[0] * N[0] + n[1] * N[1] + n[2] * N[2];
      // the wall's mid-height point minus the centre, in metres east/north
      const dx = (p.lon - c1[0]) * kx, dy = (p.lat - c1[1]) * ky;
      assert.ok(ne * dx + nn * dy > 0, 'wall faces out');
    }
  }
  // the courtyard's walls face into it (towards the courtyard's centre)
  const cc = P(30, 10);
  let inner = 0;
  for (let v = g.vertexStart[1] + 8; v < g.vertexStart[2]; v += 4) {
    const p = geo(v), q = geo(v + 1);
    const mx = ((p.lon + q.lon) / 2 - cc[0]) * kx, my = ((p.lat + q.lat) / 2 - cc[1]) * ky;
    if (Math.hypot(mx, my) > 9) continue;                                // an outer wall
    const lo = p.lon * Math.PI / 180, la = p.lat * Math.PI / 180;
    const E = [-Math.sin(lo), Math.cos(lo), 0], N = [-Math.sin(la) * Math.cos(lo), -Math.sin(la) * Math.sin(lo), Math.cos(la)];
    const n = [g.normals[3 * v], g.normals[3 * v + 1], g.normals[3 * v + 2]];
    const ne = n[0] * E[0] + n[1] * E[1] + n[2] * E[2], nn = n[0] * N[0] + n[1] * N[1] + n[2] * N[2];
    assert.ok(ne * mx + nn * my < 0, 'courtyard wall faces into the courtyard');
    inner++;
  }
  assert.equal(inner, 4);
  // roofs are counter-clockwise seen from above (front faces up): the first roof triangle's normal is up
  const [i, j, k] = g.indices.slice(0, 3);
  const a = [0, 1, 2].map(d => g.positions[3 * j + d] - g.positions[3 * i + d]);
  const b = [0, 1, 2].map(d => g.positions[3 * k + d] - g.positions[3 * i + d]);
  const cr = [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
  assert.ok(cr[0] * g.normals[3 * i] + cr[1] * g.normals[3 * i + 1] + cr[2] * g.normals[3 * i + 2] > 0);
  // and a wall quad's first triangle faces its normal
  const w = g.indexStart[0] + 6;
  const [wi, wj, wk] = g.indices.slice(w, w + 3);
  const wa = [0, 1, 2].map(d => g.positions[3 * wj + d] - g.positions[3 * wi + d]);
  const wb = [0, 1, 2].map(d => g.positions[3 * wk + d] - g.positions[3 * wi + d]);
  const wc = [wa[1] * wb[2] - wa[2] * wb[1], wa[2] * wb[0] - wa[0] * wb[2], wa[0] * wb[1] - wa[1] * wb[0]];
  assert.ok(wc[0] * g.normals[3 * wi] + wc[1] * g.normals[3 * wi + 1] + wc[2] * g.normals[3 * wi + 2] > 0);
  // positions near the origin (float32-safe)
  assert.ok(Math.max(...g.positions.map(Math.abs)) < 1000);
});

test('buildingColours, vertexColours, heightSummary', () => {
  const B = new Buildings(answer);
  let c = buildingColours(B, 0, 0.1);
  const af = Math.round(255 * DEFAULT_OPACITY), ad = Math.round(af * DRY_OPACITY);
  const dry = [1, 3, 5].map(i => parseInt(DRY.color.slice(i, i + 2), 16));
  assert.deepEqual([...c.slice(0, 4)], [...dry, ad]);                   // 0.05 m: dry
  assert.deepEqual([...c.slice(8, 12)], [0, 0, 0, 0]);                  // unknown: not drawn
  c = buildingColours(B, 1, 0.1, { opacity: 1 });
  const cls = h => [1, 3, 5].map(i => parseInt(h.slice(i, i + 2), 16));
  assert.deepEqual([...c.slice(0, 4)], [...cls(DEPTH_CLASSES[1].color), 255]);   // 0.5 m
  assert.deepEqual([...c.slice(4, 8)], [...cls(DEPTH_CLASSES[3].color), 255]);   // 1.5 m
  c = buildingColours(B, 0, 0.1, { dry: false });
  assert.equal(c[3], 0);                                                 // dry ones hidden
  assert.ok(buildingColours(B, -1, 0.1).every(v => v === 0));
  const vs = new Uint32Array([0, 2, 5, 5]);
  const v = vertexColours(new Uint8Array([1, 2, 3, 4, 5, 6, 7, 8, 9, 9, 9, 9]), vs);
  assert.deepEqual([...v], [1, 2, 3, 4, 1, 2, 3, 4, 5, 6, 7, 8, 5, 6, 7, 8, 5, 6, 7, 8]);
  assert.equal(heightSummary(answer), '1 tagged, 1 from storeys (3 m each), 1 assumed 7 m');
  assert.match(OSM_ATTRIBUTION_HTML, /OpenStreetMap/);
});

test('osmRequest: the header only on the request that starts the work; wet at least OSM_MIN_WET', async () => {
  const { osmRequest, osmWetDepth, OSM_WET, OSM_MIN_WET, OSM_FETCH_HEADERS } = await import('../js/osm-buildings.js');
  assert.deepEqual(OSM_FETCH_HEADERS, { 'X-FloodA5': '1' });
  let r = osmRequest({ fetch: true, threshold: 0.1 });
  assert.equal(r.path, '/api/osm-buildings?fetch=1');
  assert.deepEqual(r.init, { headers: { 'X-FloodA5': '1' } });
  r = osmRequest({ fetch: true, refresh: true, threshold: 0.02 });
  assert.equal(r.path, '/api/osm-buildings?fetch=refresh&wet=0.02');
  assert.equal(r.init.headers['X-FloodA5'], '1');
  r = osmRequest({ threshold: 0.02 });                        // looking only: no header, the same wet
  assert.equal(r.path, '/api/osm-buildings?wet=0.02');
  assert.deepEqual(r.init, {});
  assert.equal(osmRequest().path, '/api/osm-buildings');
  // a threshold of 0 would mark every cell (the whole mesh): the least depth is asked instead
  assert.equal(osmWetDepth(0), OSM_MIN_WET);
  assert.equal(osmRequest({ fetch: true, threshold: 0 }).path, `/api/osm-buildings?fetch=1&wet=${OSM_MIN_WET}`);
  assert.equal(osmWetDepth(-1), OSM_MIN_WET);
  assert.equal(osmWetDepth(1), OSM_WET);
  assert.equal(osmWetDepth(NaN), OSM_WET);
});

test('osmRequest update: a live run read again from the cache, with the header', async () => {
  const { osmRequest } = await import('../js/osm-buildings.js');
  const r = osmRequest({ fetch: true, update: true, threshold: 0.02 });
  assert.equal(r.path, '/api/osm-buildings?fetch=update&wet=0.02');
  assert.deepEqual(r.init, { headers: { 'X-FloodA5': '1' } });
  assert.equal(osmRequest({ fetch: true, update: true }).path, '/api/osm-buildings?fetch=update');
  assert.equal(osmRequest({ update: true }).path, '/api/osm-buildings');           // (no fetch: only looks)
});

test('osmNote: a threshold below the depth fetched for, tiles of a grown area left out', async () => {
  const { osmNote } = await import('../js/osm-buildings.js');
  const a = { wet_depth_m: 0.05, tiles_missing: 0 };
  assert.equal(osmNote(a, 0.1), '');                     // (any threshold ≥ 5 cm asks for 5 cm)
  assert.equal(osmNote(a, 0.05), '');
  assert.match(osmNote(a, 0.02), /at least 0.05 m deep: buildings by shallower water are not included/);
  assert.equal(osmNote({ wet_depth_m: 0.02 }, 0.02), '');
  assert.match(osmNote({ wet_depth_m: 0.05, tiles_missing: 3 }, 0.1), /grown beyond the buildings downloaded \(3 tiles/);
  assert.equal(osmNote(null, 0.1), '');
});

test('sameOutlines: new depths of the same buildings keep the mesh', async () => {
  const { sameOutlines } = await import('../js/osm-buildings.js');
  const b = { ...answer, t: [0, 60, 120], depth: [...answer.depth, 0, 0, 0] };
  assert.ok(sameOutlines(answer, b));
  assert.ok(!sameOutlines(answer, { ...b, feature_id: ['osm:way/1', 'osm:relation/2', 'osm:way/4'] }));
  assert.ok(!sameOutlines(answer, { ...b, n: 2, feature_id: b.feature_id.slice(0, 2) }));
  assert.ok(!sameOutlines(answer, { ...b, ground_elev_m: [20, 23, null] }));
  assert.ok(!sameOutlines(answer, null));
});
