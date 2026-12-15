// tilelayers.js — the layers of a local 3D tileset, to switch on and off.
//
// A tileset made of layers (3DGeo-Tiles: buildings, terrain, transport, vegetation,
// water, barriers) has a root whose children each point at a layer's own tileset
// (content uri layers/<name>/tileset.json) and name it in their extras
// ({"layer": "buildings"}). A tile belongs to the layer of the root's child above it.
// Pure functions (engine-independent; the engines pass their tile objects, which
// both have .parent; extras and the content uri are read through `read`).

/** A layer's label: 'vegetation' → 'Vegetation'. */
export function layerLabel(id) {
  const s = String(id).replace(/[_-]+/g, ' ').trim();
  return s ? s[0].toUpperCase() + s.slice(1) : String(id);
}

/** A layer id from a root child: extras.layer, else its content's folder or file name. */
export function layerId(extras, uri) {
  if (extras && typeof extras.layer === 'string' && extras.layer) return extras.layer;
  if (typeof uri !== 'string' || !uri) return null;
  const parts = uri.split(/[?#]/)[0].split('/').filter(Boolean);
  if (!parts.length) return null;
  const last = parts[parts.length - 1];
  if (/^tileset\.json$/i.test(last) && parts.length > 1) return parts[parts.length - 2];
  return last.replace(/\.[^.]+$/, '');
}

/**
 * The layers of a tileset from its root's children ([{extras, uri}]): [{id, label}],
 * in order, ids unique; [] unless at least two children name distinct layers
 * (a tileset of one piece has nothing to switch).
 */
export function tilesetLayers(children) {
  const out = [], seen = new Set();
  for (const c of children || []) {
    const id = layerId(c?.extras, c?.uri);
    if (!id || seen.has(id)) continue;
    seen.add(id);
    out.push({ id, label: layerLabel(id) });
  }
  return out.length >= 2 ? out : [];
}

/**
 * The layer a tile belongs to: the id of the root's child above it (or the tile
 * itself when it is one); null for the root or a tile outside any layer.
 * `read(tile)` → {extras, uri} of a tile.
 */
export function layerOfTile(tile, root, read) {
  if (!tile || !root) return null;
  for (let t = tile; t && t.parent; t = t.parent) {
    if (t.parent === root) { const r = read(t); return layerId(r?.extras, r?.uri); }
  }
  return null;
}

/** localStorage key of a basemap's hidden layers. */
export const storageKey = basemap => `flooda5.tileLayers.${basemap}`;

/** The hidden layers stored for a basemap (a Set; empty when none or unreadable). */
export function loadHidden(storage, basemap) {
  try {
    const v = JSON.parse(storage?.getItem(storageKey(basemap)) ?? '[]');
    return new Set(Array.isArray(v) ? v.filter(x => typeof x === 'string') : []);
  } catch { return new Set(); }
}

export function saveHidden(storage, basemap, hidden) {
  try {
    if (hidden.size) storage?.setItem(storageKey(basemap), JSON.stringify([...hidden].sort()));
    else storage?.removeItem(storageKey(basemap));
  } catch { /* storage full or off: not kept */ }
}
