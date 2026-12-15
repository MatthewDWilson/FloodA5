import { test } from 'node:test';
import assert from 'node:assert/strict';
import { layerLabel, layerId, tilesetLayers, layerOfTile, loadHidden, saveHidden, storageKey } from '../js/tilelayers.js';

// the root children of a 3DGeo-Tiles product (tileset.json), as the engines pass them
const children = [
  { extras: { layer: 'barriers' }, uri: 'layers/barriers/tileset.json' },
  { extras: { layer: 'buildings' }, uri: 'layers/buildings/tileset.json' },
  { extras: { layer: 'terrain' }, uri: 'layers/terrain/tileset.json' },
  { extras: undefined, uri: 'layers/vegetation/tileset.json' },
];

test('layer ids: extras.layer, else the folder of tileset.json, else the file name', () => {
  assert.equal(layerId({ layer: 'water' }, 'x/tileset.json'), 'water');
  assert.equal(layerId(undefined, 'layers/transport/tileset.json?v=2'), 'transport');
  assert.equal(layerId({}, 'trees.json'), 'trees');
  assert.equal(layerId(null, ''), null);
  assert.equal(layerLabel('street_furniture'), 'Street furniture');
});

test('tilesetLayers: in order, unique; [] for a tileset of one piece', () => {
  assert.deepEqual(tilesetLayers(children).map(l => l.id), ['barriers', 'buildings', 'terrain', 'vegetation']);
  assert.equal(tilesetLayers(children)[1].label, 'Buildings');
  assert.deepEqual(tilesetLayers([children[0], children[0]]), []);
  assert.deepEqual(tilesetLayers([{ uri: 'tiles/0/0.glb' }]), []);
  assert.deepEqual(tilesetLayers(undefined), []);
});

test('layerOfTile: the root child above a tile (through an external tileset)', () => {
  const root = { parent: null };
  const pointer = { parent: root, extras: { layer: 'buildings' }, content: { uri: 'layers/buildings/tileset.json' } };
  const extRoot = { parent: pointer }, leaf = { parent: { parent: extRoot } };
  const read = t => ({ extras: t.extras, uri: t.content?.uri });
  assert.equal(layerOfTile(leaf, root, read), 'buildings');
  assert.equal(layerOfTile(pointer, root, read), 'buildings');
  assert.equal(layerOfTile(root, root, read), null);
  assert.equal(layerOfTile({ parent: { parent: null } }, root, read), null);   // another tileset
});

test('hidden layers kept per basemap', () => {
  const m = new Map(), storage = { getItem: k => m.get(k) ?? null, setItem: (k, v) => m.set(k, v), removeItem: k => m.delete(k) };
  assert.equal(loadHidden(storage, 'alzette').size, 0);
  saveHidden(storage, 'alzette', new Set(['vegetation', 'buildings']));
  assert.equal(m.get(storageKey('alzette')), '["buildings","vegetation"]');
  assert.deepEqual([...loadHidden(storage, 'alzette')].sort(), ['buildings', 'vegetation']);
  assert.equal(loadHidden(storage, 'other').size, 0);
  saveHidden(storage, 'alzette', new Set());
  assert.equal(m.has(storageKey('alzette')), false);
  m.set(storageKey('bad'), '{not json');
  assert.equal(loadHidden(storage, 'bad').size, 0);
  assert.equal(loadHidden(null, 'x').size, 0);
});
