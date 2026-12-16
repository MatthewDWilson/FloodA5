import { test } from 'node:test';
import assert from 'node:assert/strict';
import { CLICK, propertyLabel, formatNumber, formatValue, featureId, featureRows, hasMetadata, featureTitle,
         featureSubtitle, propertiesJson, floodRows, floodHtml, popupHtml, popupPosition } from '../js/featureinfo.js';
import { Buildings } from '../js/buildings.js';
import { isClick } from '../js/plot.js';

// a building of the Alzette 3DGeo-Tiles tileset as the engines give it
const building = {
  source: '3D Tiles', layer: 'buildings', className: 'feature', index: 17,
  properties: {
    feature_id: 'bldg:overture:08b1fa', feature_type: 'building', name: '', class: 'house',
    source_provider: 'act_bd_l_bati3d', source_record_id: '  ', height_m: 12.300000190734863,
    height_confidence: NaN, height_source: 'lidar_roofer', lod: 'LoD2.2', synthetic_appearance: 1,
    style_profile: null,
  },
  descriptions: { height_m: 'Height above ground in metres (NaN if unknown)', lod: '  ' },
};

test('labels: units, acronyms, camel case, namespaces', () => {
  assert.equal(propertyLabel('height_m'), 'Height (m)');
  assert.equal(propertyLabel('feature_id'), 'Feature ID');
  assert.equal(propertyLabel('source_record_id'), 'Source record ID');
  assert.equal(propertyLabel('lod'), 'LoD');
  assert.equal(propertyLabel('area_m2'), 'Area (m²)');
  assert.equal(propertyLabel('height_confidence'), 'Height confidence');
  assert.equal(propertyLabel('measuredHeight'), 'Measured height');
  assert.equal(propertyLabel('bldg:storeysAboveGround'), 'Storeys above ground');
  assert.equal(propertyLabel('yearOfConstruction'), 'Year of construction');
  assert.equal(propertyLabel('m'), 'M');                 // (a lone unit word is a name)
  assert.equal(propertyLabel('EPSG_code'), 'EPSG code');
  assert.equal(propertyLabel(''), '');
});

test('numbers and values', () => {
  assert.equal(formatNumber(12.300000190734863), '12.3');
  assert.equal(formatNumber(0.85000002384), '0.85');
  assert.equal(formatNumber(1234.5678), '1234.6');
  assert.equal(formatNumber(42), '42');
  assert.equal(formatNumber(0.000012345), '0.0000123');
  assert.equal(formatNumber(NaN), null);
  assert.equal(formatValue('  '), null);
  assert.equal(formatValue(' x '), 'x');
  assert.equal(formatValue(null), null);
  assert.equal(formatValue(undefined), null);
  assert.equal(formatValue(true), 'yes');
  assert.equal(formatValue(10n), '10');
  assert.equal(formatValue([1.5, NaN, 2]), '1.5, 2');
  assert.equal(formatValue(new Float32Array([0.5, 0.25])), '0.5, 0.25');
  assert.equal(formatValue([]), null);
  assert.equal(formatValue({ x: 1, y: 2.5, z: 3 }), '(1, 2.5, 3)');
  assert.equal(formatValue({ a: 1 }), '{"a":1}');
  assert.equal(formatValue({}), null);
  assert.match(formatValue(Array.from({ length: 25 }, (_, i) => i)), /, … \(25\)$/);
});

test('rows: values only, in order, raw key and description on hover', () => {
  const rows = featureRows(building);
  assert.deepEqual(rows.map(r => r.key),
    ['feature_id', 'feature_type', 'class', 'source_provider', 'height_m', 'height_source', 'lod', 'synthetic_appearance']);
  const h = rows.find(r => r.key === 'height_m');
  assert.deepEqual(h, { key: 'height_m', label: 'Height (m)', value: '12.3',
                        title: 'height_m — Height above ground in metres (NaN if unknown)' });
  assert.equal(rows.find(r => r.key === 'lod').title, 'lod');
  assert.ok(hasMetadata(building));
  assert.ok(!hasMetadata({ properties: { a: '', b: NaN } }));
  assert.ok(!hasMetadata(null));
});

test('title, subtitle, id, JSON', () => {
  assert.equal(featureTitle(building), 'Building');
  assert.equal(featureTitle({ properties: { name: 'Mairie', feature_type: 'building' } }), 'Mairie');
  assert.equal(featureTitle({ properties: { feature_type: 'tree' } }), 'Tree');
  assert.equal(featureTitle({ properties: { x: 1 } }), 'Feature');
  assert.equal(featureSubtitle(building), 'Buildings layer · 3D Tiles');
  assert.equal(featureSubtitle({ source: 'CityJSON' }), 'CityJSON');
  assert.equal(featureId(building), 'bldg:overture:08b1fa');
  assert.equal(featureId({ id: 'B1', properties: { feature_id: 'x' } }), 'B1');
  assert.equal(featureId({ properties: { gml_id: 'GML_1' } }), 'GML_1');
  assert.equal(featureId({ properties: {} }), null);
  const j = JSON.parse(propertiesJson({ layer: 'buildings', properties: { a: 1, n: NaN, big: 5n } }));
  assert.deepEqual(j, { layer: 'buildings', properties: { a: 1, n: null, big: '5' } });
});

test('flood rows of a building of the Flooded buildings data', () => {
  const B = new Buildings({
    status: 'ready', n: 2, t: [0, 3600, 7200],
    feature_id: ['bldg:overture:08b1fa', 'bldg:x'], name: ['', ''], class: ['house', 'house'],
    height_m: [12, 8], ground_elev_m: [300, 301], area_m2: [100, 50], lon: [6.1, null], lat: [49.5, null],
    n_cells: [4, 0], depth: [0, null, 0.42, null, 0.2, null],
  });
  const r = floodRows(B, featureId(building), 1, 0.1);
  assert.deepEqual(r, [{ label: 'Depth at 1:00:00', value: '0.42 m', flooded: true },
                       { label: 'Maximum depth', value: '0.42 m at 1:00:00', flooded: true }]);
  const r2 = floodRows(B, 'bldg:overture:08b1fa', 2, 0.3);
  assert.deepEqual(r2.map(x => [x.value, x.flooded]), [['0.20 m', false], ['0.42 m at 1:00:00', true]]);
  assert.deepEqual(floodRows(B, 'bldg:overture:08b1fa', -1, 0.1).map(x => x.label), ['Maximum depth']);
  assert.deepEqual(floodRows(B, 'bldg:x', 1, 0.1), [{ label: 'Flood depth', value: 'not on the mesh', flooded: false }]);
  assert.deepEqual(floodRows(B, 'tree:1', 1, 0.1), []);
  assert.deepEqual(floodRows(null, 'bldg:x', 1, 0.1), []);
  const html = floodHtml(r, 0.1);
  assert.match(html, /^<tr class="fi-flood-title"[^>]*><th colspan="2">Flooded buildings<\/th><\/tr>/);
  assert.match(html, /<tr class="flooded"><th>Depth at 1:00:00<\/th><td>0.42 m<\/td><\/tr>/);
  assert.equal(floodHtml([], 0.1), '');
});

test('popup HTML is escaped and has the controls', () => {
  const html = popupHtml({ layer: 'buildings', source: '3D Tiles', properties: { name: '<b>A&B</b>', note: '"q"' } });
  assert.ok(html.includes('&lt;b&gt;A&amp;B&lt;/b&gt;'));
  assert.ok(!html.includes('<b>A'));
  assert.ok(html.includes('<td>&quot;q&quot;</td>'));
  for (const c of ['fi-close', 'fi-copy', 'fi-flood', 'fi-sub']) assert.ok(html.includes(c), c);
});

test('popup position stays in the window', () => {
  assert.deepEqual(popupPosition(100, 100, 200, 150, 1000, 800), { x: 112, y: 112 });
  assert.deepEqual(popupPosition(950, 100, 200, 150, 1000, 800), { x: 738, y: 112 });
  assert.deepEqual(popupPosition(100, 780, 200, 150, 1000, 800), { x: 112, y: 646 });
});

test('a click is short and still; a drag is not', () => {
  const d = { x: 0, y: 0, t: 0 };
  assert.ok(isClick(d, { x: 3, y: 0, t: 350 }, CLICK));
  assert.ok(!isClick(d, { x: 5, y: 0, t: 100 }, CLICK));
  assert.ok(!isClick(d, { x: 0, y: 0, t: 450 }, CLICK));
});
