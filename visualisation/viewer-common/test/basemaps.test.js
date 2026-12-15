import { test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import {
  validateBasemap, validateBasemapFile, mergeBasemaps, resolveBasemaps, withKey, placeholders,
  expandSubdomains, cesiumTemplate, tileUrl, tileGrid, projectedBounds, decodeTerrarium, decodeTerrainRgb,
  tileOf, attributionHtml, parseSelection, selectionName, menuGroups, selectionDatum, heightSource,
  LIMITS, RESERVED_IDS,
} from '../js/basemaps.js';

const read = name => JSON.parse(readFileSync(new URL(`../${name}`, import.meta.url), 'utf8'));
const XYZ = { id: 'my-map', label: 'My map', kind: 'xyz', url: 'https://tiles.example.org/{z}/{x}/{y}.png',
              attribution: '© Example' };
const ok = e => { const r = validateBasemap(e); assert.ok(r.ok, r.error); return r.entry; };
const fails = (e, re, opts) => {
  const r = validateBasemap(e, opts);
  assert.equal(r.ok, false, `accepted: ${JSON.stringify(e)}`);
  if (re) assert.match(r.error, re);
};

test('the shipped basemaps.json and basemaps.example.json pass, and hold no key', () => {
  for (const f of ['basemaps.json', 'basemaps.example.json']) {
    const text = readFileSync(new URL(`../${f}`, import.meta.url), 'utf8');
    assert.ok(text.length < LIMITS.maxBytes);
    const r = validateBasemapFile(text);
    assert.ok(r.ok, `${f}: ${r.error}`);
    for (const b of r.basemaps) {
      assert.ok(b.attribution.length > 0);
      assert.ok(!/[?&](key|apikey|api_key|access_token|api|token)=/.test(b.url), `${f} ${b.id}: a key in the url`);
    }
  }
  const shipped = validateBasemapFile(read('basemaps.json')).basemaps;
  assert.ok(shipped.every(b => !b.key), 'the ready-made basemaps need no key');
  assert.ok(shipped.some(b => b.id === 'osm') && shipped.some(b => b.id === 'terrarium'));
  const example = validateBasemapFile(read('basemaps.example.json')).basemaps;
  assert.ok(example.filter(b => b.key).length >= 8, 'the examples show keys');
});

test('defaults are filled in', () => {
  const e = ok(XYZ);
  assert.deepEqual(e, { ...XYZ, projection: 'EPSG:3857', tileSize: 256, minZoom: 0, maxZoom: 19 });
  const t = ok({ ...XYZ, kind: 'terrarium' });
  assert.equal(t.heights, 'geoid');
  assert.equal(t.maxZoom, 15);
  const q = ok({ ...XYZ, kind: 'quantized-mesh', url: 'https://example.org/terrain/' });
  assert.equal(q.heights, 'ellipsoid');
  assert.equal(q.projection, undefined);
  const w = ok({ ...XYZ, kind: 'wms', url: 'https://example.org/wms?map=x', layers: 'a,b' });
  assert.deepEqual([w.version, w.format, w.styles], ['1.3.0', 'image/png', '']);
  const m = ok({ ...XYZ, kind: 'wmts', url: 'https://example.org/wmts', layer: 'l', tileMatrixSet: 'GoogleMapsCompatible' });
  assert.deepEqual([m.style, m.format, m.matrixIdPrefix], ['default', 'image/png', '']);
  assert.equal(ok({ ...XYZ, label: '  Spaced  ' }).label, 'Spaced');
});

test('strict checks of an entry', () => {
  fails(null, /object/);
  fails({ ...XYZ, id: 'Upper' }, /id/);
  fails({ ...XYZ, id: 'a+b' }, /id/);
  fails({ ...XYZ, id: 'x'.repeat(41) }, /id/);
  for (const id of RESERVED_IDS) fails({ ...XYZ, id }, /reserved/);
  fails({ ...XYZ, kind: 'arcgis' }, /kind/);
  fails({ ...XYZ, colour: 'red' }, /unknown.*colour/);
  fails({ ...XYZ, layers: 'a' }, /misplaced.*layers/);             // a WMS field on xyz
  fails({ ...XYZ, heights: 'geoid' }, /heights/);                  // terrain only
  fails({ ...XYZ, label: '' }, /label/);
  fails({ ...XYZ, label: 'a\nb' }, /label/);
  fails({ ...XYZ, attribution: undefined }, /attribution is required/);
  fails({ ...XYZ, attribution: '  ' }, /attribution/);
  fails({ ...XYZ, attributionUrl: 'javascript:alert(1)' }, /attributionUrl/);
  fails({ ...XYZ, url: 'ftp://x.org/{z}/{x}/{y}' }, /url/);
  fails({ ...XYZ, url: 'javascript:alert(1)//{z}/{x}/{y}' }, /url/);
  fails({ ...XYZ, url: '/tiles/{z}/{x}/{y}.png' }, /url/);
  fails({ ...XYZ, url: 'https://x.org/{z}/{x}/{y}.png"onload="x' }, /url/);
  fails({ ...XYZ, url: 'https://x.org/{z}/{x}.png' }, /needs \{z\}/);
  fails({ ...XYZ, url: 'https://x.org/{z}/{x}/{y}/{bbox}.png' }, /\{bbox\}/);
  fails({ ...XYZ, url: 'https://x.org/{z}/{x}/{y}}.png' }, /braces/);
  fails({ ...XYZ, url: 'https://{s}.x.org/{z}/{x}/{y}.png' }, /needs subdomains/);
  fails({ ...XYZ, subdomains: ['a'] }, /need \{s\}/);
  fails({ ...XYZ, url: 'https://{s}.x.org/{z}/{x}/{y}.png', subdomains: ['a.b'] }, /subdomains/);
  fails({ ...XYZ, projection: 'EPSG:27700' }, /projection/);
  fails({ ...XYZ, tileSize: 300 }, /tileSize/);
  fails({ ...XYZ, minZoom: -1 }, /minZoom/);
  fails({ ...XYZ, maxZoom: 25 }, /maxZoom/);
  fails({ ...XYZ, maxZoom: 2.5 }, /maxZoom/);
  fails({ ...XYZ, minZoom: 10, maxZoom: 5 }, /above/);
  fails({ ...XYZ, bounds: [10, 0, 5, 1] }, /bounds/);
  fails({ ...XYZ, bounds: [-200, 0, 5, 1] }, /bounds/);
  fails({ ...XYZ, bounds: [0, 0, 1] }, /bounds/);
  fails({ ...XYZ, kind: 'terrarium', projection: 'EPSG:4326' }, /EPSG:3857/);
  fails({ ...XYZ, kind: 'quantized-mesh', url: 'https://x.org/t/', heights: 'msl' }, /heights/);
  fails({ ...XYZ, kind: 'quantized-mesh' }, /\{z\}/);              // no tile placeholders there
  fails({ ...XYZ, kind: 'wms', url: 'https://x.org/wms' }, /layers is required/);
  fails({ ...XYZ, kind: 'wms', url: 'https://x.org/wms', layers: 'a b' }, /layers/);
  fails({ ...XYZ, kind: 'wms', url: 'https://x.org/wms', layers: 'a&b=c' }, /layers/);
  fails({ ...XYZ, kind: 'wms', url: 'https://x.org/wms', layers: 'a', version: '1.0' }, /version/);
  fails({ ...XYZ, kind: 'wmts', url: 'https://x.org/{TileMatrix}/{TileRow}.png', layer: 'l', tileMatrixSet: 's' }, /TileCol/);
  fails({ ...XYZ, kind: 'wmts', url: 'https://x.org/wmts', tileMatrixSet: 's' }, /layer is required/);
  ok({ ...XYZ, bounds: [-10, 49, 2, 61], minZoom: 3, maxZoom: 3, group: 'UK' });
  ok({ ...XYZ, url: 'https://x.org/{z}/{x}/{-y}.png' });
});

test('keys: names, placement, and the rules between them', () => {
  const path = ok({ ...XYZ, url: 'https://x.org/{key}/{z}/{x}/{y}.png', key: 'FLOODA5_X_KEY' });
  assert.equal(path.keyPlacement, 'path');            // implied by {key}
  const q = ok({ ...XYZ, key: 'FLOODA5_X_KEY', keyPlacement: 'query:api_key' });
  assert.equal(q.keyPlacement, 'query:api_key');
  fails({ ...XYZ, key: 'AWS_SECRET_ACCESS_KEY', keyPlacement: 'query:k' }, /key is the name/);
  fails({ ...XYZ, key: 'FLOODA5_lower', keyPlacement: 'query:k' }, /key is the name/);
  fails({ ...XYZ, key: 'FLOODA5_X' }, /needs keyPlacement/);
  fails({ ...XYZ, keyPlacement: 'query:k' }, /needs a key/);
  fails({ ...XYZ, key: 'FLOODA5_X', keyPlacement: 'header:x' }, /keyPlacement/);
  fails({ ...XYZ, key: 'FLOODA5_X', keyPlacement: 'query:a&b' }, /keyPlacement/);
  fails({ ...XYZ, key: 'FLOODA5_X', keyPlacement: 'path' }, /needs \{key\}/);
  fails({ ...XYZ, url: 'https://x.org/{key}/{z}/{x}/{y}.png' }, /\{key\} in the url needs a key/);
  fails({ ...XYZ, url: 'https://x.org/{key}/{z}/{x}/{y}.png', key: 'FLOODA5_X', keyPlacement: 'query:k' }, /\{key\}/);
});

test('key substitution: path and query, encoded; missing keys → unavailable', () => {
  const path = ok({ ...XYZ, url: 'https://x.org/v1/{key}/{z}/{x}/{y}.png', key: 'FLOODA5_A' });
  const q1 = ok({ ...XYZ, id: 'q1', key: 'FLOODA5_B', keyPlacement: 'query:apikey' });
  const q2 = ok({ ...XYZ, id: 'q2', url: 'https://x.org/{z}/{x}/{y}.png?style=dark', key: 'FLOODA5_B', keyPlacement: 'query:k' });
  assert.equal(withKey(path, 'a b/c'), 'https://x.org/v1/a%20b%2Fc/{z}/{x}/{y}.png');
  assert.equal(withKey(q1, 'v&1'), 'https://tiles.example.org/{z}/{x}/{y}.png?apikey=v%261');
  assert.equal(withKey(q2, 'v'), 'https://x.org/{z}/{x}/{y}.png?style=dark&k=v');
  const plain = ok({ ...XYZ, id: 'plain' });
  const served = resolveBasemaps([path, q1, q2, plain], { FLOODA5_A: 'secretA', FLOODA5_B: 'YOUR_KEY_HERE' });
  assert.equal(served[0].available, true);
  assert.equal(served[0].url, 'https://x.org/v1/secretA/{z}/{x}/{y}.png');
  assert.equal(served[0].key, 'FLOODA5_A');
  assert.equal(served[0].keyPlacement, undefined);
  for (const s of served.slice(1, 3)) {
    assert.equal(s.available, false);                // a template placeholder counts as unset
    assert.match(s.reason, /needs the key FLOODA5_B/);
    assert.ok(!s.url.includes('YOUR_'));
  }
  assert.equal(served[3].available, true);
  // the served form passes the browser's check
  const r = validateBasemapFile({ flooda5_basemaps: 1, basemaps: served, error: 'x' }, { served: true });
  assert.ok(r.ok, r.error);
  // … and a served entry may not keep its placement or an available {key}
  fails({ ...path, url: path.url }, /keyPlacement/, { served: true });
  fails({ ...XYZ, url: 'https://x.org/{key}/{z}/{x}/{y}.png', key: 'FLOODA5_A', available: true }, /\{key\}/, { served: true });
  ok({ ...XYZ });                                     // (not served: available is unknown there)
  fails({ ...XYZ, available: true }, /available/);
});

test('files: format key, size, duplicates, merging', () => {
  assert.equal(validateBasemapFile('not json').ok, false);
  assert.match(validateBasemapFile({ basemaps: [] }).error, /not a basemap file/);
  assert.match(validateBasemapFile({ flooda5_basemaps: 2, basemaps: [] }).error, /not a basemap file/);
  assert.match(validateBasemapFile({ flooda5_basemaps: 1, basemaps: [], extra: 1 }).error, /not a basemap file/);
  assert.match(validateBasemapFile({ flooda5_basemaps: 1, basemaps: [], error: 'x' }).error, /not a basemap file/);
  assert.ok(validateBasemapFile({ flooda5_basemaps: 1, basemaps: [] }).ok);
  assert.match(validateBasemapFile({ flooda5_basemaps: 1, basemaps: [XYZ, XYZ] }).error, /twice/);
  assert.match(validateBasemapFile({ flooda5_basemaps: 1,
    basemaps: Array.from({ length: 65 }, (_, i) => ({ ...XYZ, id: `m${i}` })) }).error, /0–64/);
  assert.match(validateBasemapFile(' '.repeat(LIMITS.maxBytes + 1)).error, /64 KiB/);
  const a = [ok(XYZ)], b = [ok({ ...XYZ, id: 'other' })];
  const m = mergeBasemaps([{ name: 'basemaps.json', basemaps: a }, { name: 'basemaps.local.json', basemaps: b, group: 'Yours' }]);
  assert.deepEqual(m.basemaps.map(x => [x.id, x.group]), [['my-map', undefined], ['other', 'Yours']]);
  const d = mergeBasemaps([{ name: 'basemaps.json', basemaps: a }, { name: 'basemaps.local.json', basemaps: a }]);
  assert.equal(d.basemaps.length, 1);
  assert.match(d.errors[0], /basemaps.local.json: "my-map" is already defined/);
});

test('URLs and tile grids', () => {
  assert.deepEqual(placeholders('https://{s}.x/{z}/{x}/{-y}'), ['s', 'z', 'x', '-y']);
  assert.deepEqual(expandSubdomains('https://{s}.x/{z}', ['a', 'b']), ['https://a.x/{z}', 'https://b.x/{z}']);
  assert.deepEqual(expandSubdomains('https://x/{z}', undefined), ['https://x/{z}']);
  assert.equal(cesiumTemplate('https://x/{z}/{x}/{-y}.png'), 'https://x/{z}/{x}/{reverseY}.png');
  const e = ok({ ...XYZ, url: 'https://{s}.x/{z}/{x}/{y}/{-y}.png', subdomains: ['a', 'b', 'c'] });
  assert.equal(tileUrl(e, 3, 2, 1, 4), 'https://b.x/3/2/1/6.png');
  const g = tileGrid({ ...e, maxZoom: 2 });
  assert.equal(g.resolutions.length, 3);
  assert.ok(Math.abs(g.resolutions[0] - 156543.03392804097) < 1e-6);
  assert.deepEqual(g.matrixIds, ['0', '1', '2']);
  const g4 = tileGrid({ projection: 'EPSG:4326', tileSize: 512, maxZoom: 1, matrixIdPrefix: 'EPSG:4326:' });
  assert.deepEqual(g4.origin, [-180, 90]);
  assert.equal(g4.resolutions[0] * 512, 180);       // 2 × 1 tiles at zoom 0
  assert.deepEqual(g4.matrixIds, ['EPSG:4326:0', 'EPSG:4326:1']);
  const pb = projectedBounds({ bounds: [-180, -85.05112878, 180, 85.05112878] });
  assert.ok(Math.abs(pb[2] - 20037508.342789244) < 1e-3 && Math.abs(pb[3] - 20037508.342789244) < 1);
  assert.deepEqual(projectedBounds({ projection: 'EPSG:4326', bounds: [1, 2, 3, 4] }), [1, 2, 3, 4]);
  assert.equal(projectedBounds({}), undefined);
});

test('terrain decoding and tile lookup', () => {
  assert.equal(decodeTerrarium(128, 0, 0), 0);
  assert.equal(decodeTerrarium(128, 100, 128), 100.5);
  assert.equal(decodeTerrarium(0, 0, 0), -32768);
  assert.ok(Math.abs(decodeTerrainRgb(1, 134, 160) - 0) < 1e-9);            // 100000 × 0.1 − 10000
  assert.ok(Math.abs(decodeTerrainRgb(1, 138, 136) - 100) < 1e-9);
  const t = tileOf(-2.93, 54.89, 14);
  assert.deepEqual([t.tx, t.ty], [8058, 5190]);
  assert.ok(t.fx >= 0 && t.fx < 1 && t.fy >= 0 && t.fy < 1);
});

test('attributions are escaped text, linked only to their url', () => {
  assert.equal(attributionHtml({ attribution: '<b>A & B</b>' }), '&lt;b&gt;A &amp; B&lt;/b&gt;');
  assert.equal(attributionHtml({ attribution: '© OSM', attributionUrl: 'https://osm.org/c?a=1&b="2"' }),
    '<a href="https://osm.org/c?a=1&amp;b=&quot;2&quot;" target="_blank" rel="noopener">© OSM</a>');
  assert.equal(attributionHtml(null), '');
});

test('selections, menus, datums and offset keys', () => {
  assert.deepEqual(parseSelection('osm+terrarium'), { imagery: 'osm', terrain: 'terrarium' });
  assert.deepEqual(parseSelection('osm'), { imagery: 'osm', terrain: 'flat' });
  assert.equal(selectionName({ imagery: 'osm', terrain: 'flat' }), 'osm');
  assert.equal(selectionName({ imagery: 'osm', terrain: 'mapterhorn' }), 'osm+mapterhorn');
  assert.equal(selectionName({ imagery: 'google3d', terrain: 'mapterhorn' }), 'google3d');
  const entries = resolveBasemaps([
    ok(XYZ), ok({ ...XYZ, id: 'keyed', key: 'FLOODA5_K', keyPlacement: 'query:k', group: 'Yours' }),
    ok({ ...XYZ, id: 'tr', kind: 'terrarium' }), ok({ ...XYZ, id: 'qm', kind: 'quantized-mesh', url: 'https://x.org/t/' }),
  ], {});
  const builtins = [{ role: 'imagery', value: 'google3d', label: 'Google', available: false, reason: 'needs a token' },
                    { role: 'imagery', value: 'none', label: 'None' },
                    { role: 'terrain', value: 'flat', label: 'Flat' }];
  const im = menuGroups('imagery', builtins, entries);
  assert.deepEqual(im.map(g => g.group), ['Built-in', 'Basemaps', 'Yours']);
  assert.deepEqual(im[0].items.map(i => [i.value, i.available]), [['google3d', false], ['none', true]]);
  assert.equal(im[2].items[0].available, false);
  assert.match(im[2].items[0].reason, /FLOODA5_K/);
  const te = menuGroups('terrain', builtins, entries, e => (e.kind === 'quantized-mesh' ? 'no quantized-mesh here' : ''));
  assert.deepEqual(te.flatMap(g => g.items.map(i => [i.value, i.available])), [['flat', true], ['tr', true], ['qm', false]]);
  const bd = id => ({ google3d: 'ellipsoid', 'cesium-world-terrain': 'ellipsoid' }[id]);
  assert.equal(selectionDatum('google3d', entries, bd), 'ellipsoid');
  assert.equal(selectionDatum('osm', entries, bd), 'flat');
  assert.equal(selectionDatum('osm+tr', entries, bd), 'geoid');
  assert.equal(selectionDatum('my-map+qm', entries, bd), 'ellipsoid');
  assert.equal(selectionDatum('osm+cesium-world-terrain', entries, bd), 'ellipsoid');
  assert.equal(heightSource('google3d', bd), 'google3d');
  assert.equal(heightSource('osm', bd), 'flat');
  assert.equal(heightSource('none', bd), 'flat');
  assert.equal(heightSource('osm+tr', bd), 'terrain:tr');
  assert.equal(heightSource('my-map+tr', bd), 'terrain:tr');     // imagery does not change heights
});

test('3D tilesets (kind 3dtiles): a tileset.json on the web or served locally, own heights, in the imagery menu', () => {
  const T = { id: 'lux', label: 'Luxembourg 3D', kind: '3dtiles', url: '/tiles/luxembourg-central/tileset.json',
              attribution: '© ACT Luxembourg' };
  const e = ok(T);
  assert.equal(e.heights, 'ellipsoid');
  assert.equal(e.minZoom, undefined);
  assert.equal(e.projection, undefined);
  assert.equal(ok({ ...T, url: 'https://tiles.example.org/a/tileset.json', heights: 'geoid', base: 'osm' }).base, 'osm');
  assert.equal(ok({ ...T, url: 'https://t.example.org/tileset.json', key: 'FLOODA5_T', keyPlacement: 'query:key' }).key,
               'FLOODA5_T');
  fails({ ...T, url: '/tiles/../keys.json' }, /tileset\.json/);
  fails({ ...T, url: '/viz/viewer-common/defaults.json' }, /tileset\.json/);
  fails({ ...T, url: '/tiles/lux/tileset.glb' });
  fails({ ...T, url: 'file:///C:/tiles/tileset.json' });
  fails({ ...T, maxZoom: 15 }, /does not apply/);
  fails({ ...T, projection: 'EPSG:3857' }, /unknown or misplaced/);
  fails({ ...T, heights: 'msl' }, /heights/);
  fails({ ...T, base: 'lux' }, /base/);
  fails({ ...T, base: 'Not An Id' }, /base/);
  fails({ ...T, url: '/tiles/lux/{z}.json' }, /tileset\.json/);
  fails({ ...T, url: 'https://t.example.org/{z}/tileset.json' }, /placeholder/);
  // served as it is (a local url keeps its path)
  assert.ok(validateBasemap({ ...e, available: true }, { served: true }).ok);
  // in the imagery menu, not the terrain menu
  const groups = role => menuGroups(role, [], [ok(XYZ), e]).flatMap(g => g.items.map(i => i.value));
  assert.deepEqual(groups('imagery'), ['my-map', 'lux']);
  assert.deepEqual(groups('terrain'), []);
  // a tileset keeps the terrain under it; its heights are its own (the engine's builtinDatum)
  assert.equal(selectionName({ imagery: 'lux', terrain: 'terrarium' }), 'lux+terrarium');
  const datum = id => (id === 'lux' ? 'ellipsoid' : undefined);
  assert.equal(selectionDatum('lux+terrarium', [e], datum), 'ellipsoid');
  assert.equal(heightSource('lux+terrarium', datum), 'lux');
});
