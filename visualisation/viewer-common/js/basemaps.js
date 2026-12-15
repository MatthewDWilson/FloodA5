// basemaps.js — basemaps and terrain from basemaps.json (0.9.5): the strict
// checks of a basemap file (the server's VisualisationServer.validate_basemaps
// applies the same rules), key placement, the URLs and tile grids the engine
// adapters need, the grouped menus, attributions, and the selection names
// ('osm', 'osm+terrarium', 'google3d'). Pure (no DOM): unit-tested with
// `node --test` (test/basemaps.test.js). The format: docs/DATA_FORMATS.md §6.
//
//   {"flooda5_basemaps": 1,
//    "basemaps": [{"id": "osm", "label": "OpenStreetMap", "kind": "xyz",
//                  "url": "https://tile.openstreetmap.org/{z}/{x}/{y}.png",
//                  "maxZoom": 19, "attribution": "© OpenStreetMap contributors",
//                  "attributionUrl": "https://www.openstreetmap.org/copyright"}]}
//
// A basemap shown is imagery (an entry of kind xyz, wmts or wms, or an
// engine's built-in: Google Photorealistic 3D tiles, none) on terrain (kind
// terrarium, terrain-rgb or quantized-mesh, a built-in such as Cesium World
// Terrain, or flat). A 3D tileset (kind 3dtiles: a tileset.json, on a web
// server or a local folder the replay server serves under /tiles/<name>/) is
// chosen like imagery and brings its own heights: drawn over the globe (with
// its `base` imagery and the chosen terrain), the vertical offset sampled from
// it alone. Keys: an entry names a key (`key`, a FLOODA5_* name
// looked up by the server like the ion token, io/FloodA5Keys.jl) and where it
// goes (`keyPlacement`: "path" — the url's {key} — or "query:<param>"). The
// file itself never holds a key: the server substitutes it (/api/basemaps),
// or, without a server, the host's own config.json (`basemap_keys`).

export const FORMAT_KEY = 'flooda5_basemaps';
export const FORMAT_VERSION = 1;

/** Limits of a basemap file. */
export const LIMITS = { maxEntries: 64, maxBytes: 64 * 1024, maxId: 40, maxLabel: 60, maxGroup: 40,
                        maxUrl: 2048, maxAttribution: 400, maxText: 200, maxZoom: 24 };

export const IMAGERY_KINDS = ['xyz', 'wmts', 'wms'];
export const TERRAIN_KINDS = ['terrarium', 'terrain-rgb', 'quantized-mesh'];
export const TILESET_KINDS = ['3dtiles'];
export const KINDS = [...IMAGERY_KINDS, ...TERRAIN_KINDS, ...TILESET_KINDS];
export const PROJECTIONS = ['EPSG:3857', 'EPSG:4326'];

/** Ids the engines use for their built-ins (and 'terrain', the name of terrain + OSM before 0.9.5). */
export const RESERVED_IDS = ['google3d', 'none', 'flat', 'terrain', 'cesium-world-terrain'];

const COMMON = ['id', 'label', 'kind', 'url', 'attribution', 'attributionUrl', 'group', 'key', 'keyPlacement',
                'minZoom', 'maxZoom', 'bounds'];
const PER_KIND = {
  xyz: ['subdomains', 'projection', 'tileSize'],
  wmts: ['subdomains', 'projection', 'tileSize', 'layer', 'style', 'tileMatrixSet', 'format', 'matrixIdPrefix'],
  wms: ['projection', 'tileSize', 'layers', 'styles', 'format', 'version'],
  terrarium: ['subdomains', 'projection', 'tileSize', 'heights'],
  'terrain-rgb': ['subdomains', 'projection', 'tileSize', 'heights'],
  'quantized-mesh': ['heights'],
  '3dtiles': ['heights', 'base'],
};
/** What the server adds to each entry of /api/basemaps. */
const SERVED = ['available', 'reason'];

const TILE_XYZ = ['z', 'x', 'y', '-y', 's', 'key'];
const PLACEHOLDERS = {
  xyz: TILE_XYZ, terrarium: TILE_XYZ, 'terrain-rgb': TILE_XYZ,
  wmts: ['TileMatrix', 'TileRow', 'TileCol', 'TileMatrixSet', 'Style', 's', 'key'],
  wms: ['key'], 'quantized-mesh': ['key'], '3dtiles': ['key'],
};

const DEFAULT_MAX_ZOOM = { xyz: 19, wmts: 19, wms: 19, terrarium: 15, 'terrain-rgb': 15, 'quantized-mesh': 15 };

const ID = /^[a-z0-9][a-z0-9_.-]{0,39}$/;
const KEY_NAME = /^FLOODA5_[A-Z0-9_]{1,60}$/;
const PARAM = /^[A-Za-z0-9_.-]{1,40}$/;
const SUBDOMAIN = /^[A-Za-z0-9-]{1,20}$/;
// eslint-disable-next-line no-control-regex
const CONTROL = /[\u0000-\u001f\u007f-\u009f]/;

const isObj = o => o !== null && typeof o === 'object' && !Array.isArray(o);
const isInt = (v, lo, hi) => Number.isInteger(v) && v >= lo && v <= hi;

export const isImagery = e => IMAGERY_KINDS.includes(e?.kind);
export const isTerrain = e => TERRAIN_KINDS.includes(e?.kind);
export const isTileset = e => TILESET_KINDS.includes(e?.kind);

/** A tileset served by the replay server: /tiles/<name>/… (a .json file). */
const LOCAL_TILES = /^\/tiles\/[a-z0-9][a-z0-9_.-]{0,39}\/[A-Za-z0-9_./-]*\.json$/;

/** Text of 1–max characters (trimmed), no control characters; or null. */
function cleanText(s, max) {
  if (typeof s !== 'string') return null;
  const t = s.trim();
  return t.length >= 1 && t.length <= max && !CONTROL.test(t) ? t : null;
}

/** An http(s) URL without spaces, quotes or angle brackets (template braces allowed); or null. */
function cleanUrl(s) {
  if (typeof s !== 'string' || s.length > LIMITS.maxUrl || !/^https?:\/\/[^\s/?#]+/i.test(s) ||
      /[\s"'<>\\`]/.test(s) || CONTROL.test(s)) return null;
  return s;
}

/** The {placeholders} of a URL template. */
export const placeholders = url => Array.from(String(url).matchAll(/\{([^{}]*)\}/g), m => m[1]);

/**
 * Check one entry strictly. `served`: an entry of /api/basemaps (it may carry
 * `available` and `reason`; its key is already in the url, so `keyPlacement`
 * is gone). → {ok: true, entry} (text trimmed, defaults filled in) or
 * {ok: false, error}.
 */
export function validateBasemap(e, { served = false } = {}) {
  if (!isObj(e)) return { ok: false, error: 'a basemap must be an object' };
  const id = typeof e.id === 'string' && ID.test(e.id) ? e.id : null;
  if (!id) return { ok: false, error: 'an id is 1–40 characters: a–z, 0–9, "_", ".", "-" (starting with a letter or digit)' };
  const bad = msg => ({ ok: false, error: `"${id}": ${msg}` });
  if (RESERVED_IDS.includes(id)) return bad('this id is reserved for a built-in basemap');
  if (!KINDS.includes(e.kind)) return bad(`kind must be one of ${KINDS.join(', ')}`);
  const kind = e.kind;
  const allowed = [...COMMON, ...PER_KIND[kind], ...(served ? SERVED : [])];
  const extra = Object.keys(e).filter(k => !allowed.includes(k));
  if (extra.length) return bad(`unknown or misplaced field "${extra[0]}" for kind ${kind}`);
  const label = cleanText(e.label, LIMITS.maxLabel);
  if (label === null) return bad(`label must be text of 1–${LIMITS.maxLabel} characters`);
  const attribution = cleanText(e.attribution, LIMITS.maxAttribution);
  if (attribution === null) return bad(`attribution is required: text of 1–${LIMITS.maxAttribution} characters`);
  const out = { id, label, kind, url: null, attribution };
  if (e.attributionUrl !== undefined) {
    if (!cleanUrl(e.attributionUrl) || placeholders(e.attributionUrl).length) return bad('attributionUrl must be an http(s) link');
    out.attributionUrl = e.attributionUrl;
  }
  if (e.group !== undefined) {
    const g = cleanText(e.group, LIMITS.maxGroup);
    if (g === null) return bad(`group must be text of 1–${LIMITS.maxGroup} characters`);
    out.group = g;
  }
  const url = cleanUrl(e.url) ?? (kind === '3dtiles' && typeof e.url === 'string' && LOCAL_TILES.test(e.url) &&
                                  !e.url.includes('..') ? e.url : null);
  if (!url) {
    return bad(kind === '3dtiles'
      ? 'url must be the http(s) URL of a tileset.json, or /tiles/<name>/…json (a folder the replay server serves)'
      : `url must be an http(s) URL of at most ${LIMITS.maxUrl} characters, without spaces or quotes`);
  }
  out.url = url;
  const ph = placeholders(url);
  const unknown = ph.find(p => !PLACEHOLDERS[kind].includes(p));
  if (unknown !== undefined) return bad(`{${unknown}} is not a placeholder of kind ${kind} (${PLACEHOLDERS[kind].map(p => `{${p}}`).join(' ')})`);
  if (/[{}]/.test(url.replace(/\{[^{}]*\}/g, ''))) return bad('unbalanced braces in url');
  // tile placeholders
  if (['xyz', 'terrarium', 'terrain-rgb'].includes(kind)) {
    if (!ph.includes('z') || !ph.includes('x') || !(ph.includes('y') || ph.includes('-y'))) return bad('url needs {z}, {x} and {y} (or {-y})');
  }
  if (kind === 'wmts') {
    const rest = ['TileMatrix', 'TileRow', 'TileCol'].filter(p => ph.includes(p)).length;
    if (rest !== 0 && rest !== 3) return bad('a RESTful WMTS url needs {TileMatrix}, {TileRow} and {TileCol} (or none of them: KVP)');
  }
  // subdomains
  if (e.subdomains !== undefined) {
    if (!Array.isArray(e.subdomains) || e.subdomains.length < 1 || e.subdomains.length > 10 ||
        !e.subdomains.every(s => typeof s === 'string' && SUBDOMAIN.test(s))) return bad('subdomains: 1–10 names (letters, digits, "-")');
    if (!ph.includes('s')) return bad('subdomains need {s} in the url');
    out.subdomains = e.subdomains.slice();
  } else if (ph.includes('s')) return bad('{s} needs subdomains');
  // a 3D tileset: no grid or zooms; its heights (ellipsoid: tiles placed on the globe) and the imagery under it
  if (kind === '3dtiles') {
    for (const z of ['minZoom', 'maxZoom']) if (e[z] !== undefined) return bad(`${z} does not apply to kind 3dtiles`);
    if (e.heights !== undefined && !['ellipsoid', 'geoid'].includes(e.heights)) return bad('heights must be "ellipsoid" or "geoid"');
    out.heights = e.heights ?? 'ellipsoid';
    if (e.base !== undefined) {
      if (typeof e.base !== 'string' || !ID.test(e.base) || e.base === id) return bad('base is the id of an imagery basemap');
      out.base = e.base;
    }
  }
  // grid
  if (e.projection !== undefined && !PROJECTIONS.includes(e.projection)) return bad(`projection must be ${PROJECTIONS.join(' or ')}`);
  if (kind !== '3dtiles') {
    if (kind !== 'quantized-mesh') out.projection = e.projection ?? 'EPSG:3857';
    if (e.tileSize !== undefined && ![256, 512].includes(e.tileSize)) return bad('tileSize must be 256 or 512');
    if (kind !== 'quantized-mesh') out.tileSize = e.tileSize ?? 256;
    for (const z of ['minZoom', 'maxZoom']) {
      if (e[z] !== undefined && !isInt(e[z], 0, LIMITS.maxZoom)) return bad(`${z} must be an integer from 0 to ${LIMITS.maxZoom}`);
    }
    out.minZoom = e.minZoom ?? 0;
    out.maxZoom = e.maxZoom ?? DEFAULT_MAX_ZOOM[kind];
    if (out.minZoom > out.maxZoom) return bad('minZoom is above maxZoom');
  }
  if (e.bounds !== undefined) {
    const b = e.bounds;
    if (!Array.isArray(b) || b.length !== 4 || !b.every(v => typeof v === 'number' && Number.isFinite(v)) ||
        b[0] < -180 || b[2] > 180 || b[1] < -90 || b[3] > 90 || !(b[0] < b[2]) || !(b[1] < b[3])) {
      return bad('bounds must be [west, south, east, north] in degrees, west < east, south < north');
    }
    out.bounds = b.slice();
  }
  // kind-specific fields
  const text = (name, required, dflt) => {
    if (e[name] === undefined) {
      if (required) return `${name} is required for kind ${kind}`;
      if (dflt !== undefined) out[name] = dflt;
      return null;
    }
    const t = typeof e[name] === 'string' && e[name].length <= LIMITS.maxText && !CONTROL.test(e[name]) &&
              !/[\s"'<>&?#{}]/.test(e[name]) ? e[name] : null;
    if (t === null || (required && !t)) return `${name} must be text of at most ${LIMITS.maxText} characters without spaces, quotes or & ? # { }`;
    out[name] = t;
    return null;
  };
  let err = null;
  if (kind === 'wmts') {
    err = text('layer', true) || text('style', false, 'default') || text('tileMatrixSet', true) ||
          text('format', false, 'image/png') || text('matrixIdPrefix', false, '');
  } else if (kind === 'wms') {
    err = text('layers', true) || text('styles', false, '') || text('format', false, 'image/png');
    if (!err && e.version !== undefined && !['1.1.1', '1.3.0'].includes(e.version)) err = 'version must be "1.1.1" or "1.3.0"';
    if (!err) out.version = e.version ?? '1.3.0';
  }
  if (err) return bad(err);
  if (['terrarium', 'terrain-rgb'].includes(kind) && out.projection !== 'EPSG:3857') return bad('terrain tiles are in EPSG:3857');
  if (isTerrain(out)) {
    if (e.heights !== undefined && !['ellipsoid', 'geoid'].includes(e.heights)) return bad('heights must be "ellipsoid" or "geoid"');
    out.heights = e.heights ?? (kind === 'quantized-mesh' ? 'ellipsoid' : 'geoid');
  }
  // key
  if (e.key !== undefined) {
    if (typeof e.key !== 'string' || !KEY_NAME.test(e.key)) return bad('key is the name of a key: FLOODA5_ and capitals, digits, "_"');
    out.key = e.key;
  }
  if (served) {
    if (e.keyPlacement !== undefined) return bad('a served entry has no keyPlacement');
    if (e.available !== undefined && typeof e.available !== 'boolean') return bad('available must be true or false');
    out.available = e.available !== false;
    if (e.reason !== undefined) {
      const r = cleanText(e.reason, LIMITS.maxText);
      if (r === null) return bad('reason must be text');
      out.reason = r;
    }
    if (out.available && ph.includes('key')) return bad('an available entry has no {key} left in its url');
    return { ok: true, entry: out };
  }
  if (e.keyPlacement !== undefined) {
    const kp = e.keyPlacement;
    if (typeof kp !== 'string' || !(kp === 'path' || (kp.startsWith('query:') && PARAM.test(kp.slice(6))))) {
      return bad('keyPlacement must be "path" or "query:<parameter>"');
    }
    if (out.key === undefined) return bad('keyPlacement needs a key');
    out.keyPlacement = kp;
  } else if (out.key !== undefined) out.keyPlacement = ph.includes('key') ? 'path' : null;
  if (out.key !== undefined && !out.keyPlacement) return bad('a key needs keyPlacement ("query:<parameter>") or {key} in the url');
  if (ph.includes('key') && out.keyPlacement !== 'path') return bad('{key} in the url needs a key with keyPlacement "path"');
  if (out.keyPlacement === 'path' && !ph.includes('key')) return bad('keyPlacement "path" needs {key} in the url');
  return { ok: true, entry: out };
}

/**
 * Check a basemap file (an object, or its JSON text): {"flooda5_basemaps": 1,
 * "basemaps": [0–64 entries]}, no other keys, ids unique; text at most 64
 * KiB. `served`: the answer of /api/basemaps (it may also have `error`).
 * → {ok: true, basemaps} or {ok: false, error}.
 */
export function validateBasemapFile(input, { served = false } = {}) {
  let doc = input;
  if (typeof input === 'string') {
    if (input.length > LIMITS.maxBytes) return { ok: false, error: 'the file is larger than 64 KiB' };
    try { doc = JSON.parse(input); } catch { return { ok: false, error: 'not JSON' }; }
  }
  const keys = [FORMAT_KEY, 'basemaps', ...(served ? ['error'] : [])];
  if (!isObj(doc) || !Object.keys(doc).every(k => keys.includes(k)) || doc[FORMAT_KEY] !== FORMAT_VERSION) {
    return { ok: false, error: `not a basemap file ({"${FORMAT_KEY}": ${FORMAT_VERSION}, "basemaps": […]})` };
  }
  const bs = doc.basemaps;
  if (!Array.isArray(bs) || bs.length > LIMITS.maxEntries) return { ok: false, error: `0–${LIMITS.maxEntries} basemaps are needed` };
  const out = [], seen = new Set();
  for (const b of bs) {
    const r = validateBasemap(b, { served });
    if (!r.ok) return r;
    if (seen.has(r.entry.id)) return { ok: false, error: `"${r.entry.id}" appears twice` };
    seen.add(r.entry.id);
    out.push(r.entry);
  }
  return { ok: true, basemaps: out };
}

/**
 * Merge the entries of several files (the shared basemaps.json, then the
 * user's basemaps.local.json): an id already taken is an error for the later
 * file. → {basemaps, errors: [text]}.
 */
export function mergeBasemaps(lists) {
  const out = [], errors = [], seen = new Set();
  for (const { name, basemaps, group } of lists) {
    const dup = basemaps.find(b => seen.has(b.id));
    if (dup) { errors.push(`${name}: "${dup.id}" is already defined: ignored`); continue; }
    for (const b of basemaps) { seen.add(b.id); out.push(group && !b.group ? { ...b, group } : b); }
  }
  return { basemaps: out, errors };
}

// ---------------------------------------------------------------------------
// Keys
// ---------------------------------------------------------------------------

/** The url of entry `e` with the key's value in its place (encoded). */
export function withKey(e, value) {
  if (!e.key) return e.url;
  const v = encodeURIComponent(value);
  if (e.keyPlacement === 'path') return e.url.split('{key}').join(v);
  const param = e.keyPlacement.slice(6);
  return `${e.url}${e.url.includes('?') ? (/[?&]$/.test(e.url) ? '' : '&') : '?'}${param}=${v}`;
}

/**
 * The served form of checked entries (as /api/basemaps): each key put in its
 * url from `keys` ({FLOODA5_…: value}), or the entry marked unavailable with
 * the reason. `keyPlacement` is dropped.
 */
export function resolveBasemaps(entries, keys = {}, { where = 'keys.json or the environment' } = {}) {
  return entries.map(e => {
    const { keyPlacement, ...out } = e;
    if (!e.key) return { ...out, available: true };
    const v = keys && typeof keys[e.key] === 'string' ? keys[e.key].trim() : '';
    if (!v || v.startsWith('YOUR_')) return { ...out, available: false, reason: `needs the key ${e.key} (${where})` };
    return { ...out, url: withKey(e, v), available: true };
  });
}

// ---------------------------------------------------------------------------
// URLs and tile grids for the adapters
// ---------------------------------------------------------------------------

/** A tile URL template with {s} expanded over the subdomains → [urls] (one if no {s}). */
export function expandSubdomains(url, subdomains) {
  return url.includes('{s}') && subdomains?.length ? subdomains.map(s => url.split('{s}').join(s)) : [url];
}

/** CesiumJS UrlTemplateImageryProvider template: {-y} → {reverseY}. */
export const cesiumTemplate = url => url.split('{-y}').join('{reverseY}');

/** The URL of tile (z, x, y) of an xyz-style template (XYZ rows from the north; {-y} from the south). */
export function tileUrl(e, z, x, y, s = 0) {
  const subs = e.subdomains || [];
  const n = 2 ** z;
  return e.url.replace(/\{([^{}]*)\}/g, (m, p) => (
    p === 'z' ? String(z) : p === 'x' ? String(x) : p === 'y' ? String(y) : p === '-y' ? String(n - 1 - y)
      : p === 's' ? subs[((s % subs.length) + subs.length) % subs.length] ?? '' : m));
}

/** Extent [w, s, e, n] of a projection, in its own units. */
export const PROJECTION_EXTENT = {
  'EPSG:3857': [-20037508.342789244, -20037508.342789244, 20037508.342789244, 20037508.342789244],
  'EPSG:4326': [-180, -90, 180, 90],
};

/**
 * The tile grid of an entry: Web Mercator (GoogleMapsCompatible: one tile at
 * zoom 0) or geographic (WorldCRS84Quad: 2 × 1 tiles at zoom 0, as CesiumJS's
 * GeographicTilingScheme). → {origin: [x, y] top-left, resolutions (units per
 * pixel, zoom 0 … maxZoom), matrixIds, tileSize, extent}.
 */
export function tileGrid(e) {
  const proj = e.projection || 'EPSG:3857', ts = e.tileSize || 256, ext = PROJECTION_EXTENT[proj];
  const r0 = proj === 'EPSG:4326' ? 180 / ts : (ext[2] - ext[0]) / ts;
  const resolutions = [], matrixIds = [];
  for (let z = 0; z <= e.maxZoom; z++) { resolutions.push(r0 / 2 ** z); matrixIds.push(`${e.matrixIdPrefix || ''}${z}`); }
  return { origin: [ext[0], ext[3]], resolutions, matrixIds, tileSize: ts, extent: ext.slice() };
}

/** Web Mercator x, y (m) of lon, lat (degrees). */
export function lonLatTo3857(lon, lat) {
  const R = 6378137, la = Math.max(Math.min(lat, 85.05112878), -85.05112878) * Math.PI / 180;
  return [R * lon * Math.PI / 180, R * Math.log(Math.tan(Math.PI / 4 + la / 2))];
}

/** The bounds of an entry in its projection (OpenLayers `extent`), or undefined. */
export function projectedBounds(e) {
  if (!e.bounds) return undefined;
  const [w, s, east, n] = e.bounds;
  if (e.projection === 'EPSG:4326') return [w, s, east, n];
  return [...lonLatTo3857(w, s), ...lonLatTo3857(east, n)];
}

// ---------------------------------------------------------------------------
// Terrain tiles: decoding
// ---------------------------------------------------------------------------

/** Terrarium (Mapzen/Tilezen): metres = R × 256 + G + B / 256 − 32768. */
export const decodeTerrarium = (r, g, b) => r * 256 + g + b / 256 - 32768;
/** Terrain-RGB (Mapbox, MapTiler): metres = −10000 + (R × 65536 + G × 256 + B) × 0.1. */
export const decodeTerrainRgb = (r, g, b) => -10000 + (r * 65536 + g * 256 + b) * 0.1;
export const terrainDecoder = kind => (kind === 'terrain-rgb' ? decodeTerrainRgb : decodeTerrarium);

/** Tile (x, y) at zoom z and the fraction within it, of lon/lat (Web Mercator XYZ). */
export function tileOf(lon, lat, z) {
  const n = 2 ** z, x = ((lon + 180) / 360) * n;
  const la = (lat * Math.PI) / 180;
  const y = ((1 - Math.log(Math.tan(la) + 1 / Math.cos(la)) / Math.PI) / 2) * n;
  return { tx: Math.floor(x), ty: Math.floor(y), fx: x - Math.floor(x), fy: y - Math.floor(y) };
}

// ---------------------------------------------------------------------------
// Attributions
// ---------------------------------------------------------------------------

export function escapeHtml(s) {
  return String(s).replace(/[&<>"']/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' }[c]));
}

/** An entry's attribution as HTML: its text, a link if it has attributionUrl. */
export function attributionHtml(e) {
  if (!e?.attribution) return '';
  const t = escapeHtml(e.attribution);
  return e.attributionUrl ? `<a href="${escapeHtml(e.attributionUrl)}" target="_blank" rel="noopener">${t}</a>` : t;
}

// ---------------------------------------------------------------------------
// Selections and menus
// ---------------------------------------------------------------------------

/** 'osm+terrarium' → {imagery: 'osm', terrain: 'terrarium'}; 'osm' → terrain 'flat'. */
export function parseSelection(name) {
  const [imagery = '', terrain = ''] = String(name || '').split('+');
  return { imagery, terrain: terrain || 'flat' };
}

/** {imagery, terrain} → 'osm+terrarium' ('osm' on flat terrain, 'google3d' whatever the terrain; a 3D tileset keeps its terrain). */
export function selectionName({ imagery, terrain }) {
  return imagery === 'google3d' || !terrain || terrain === 'flat' ? imagery : `${imagery}+${terrain}`;
}

/**
 * The menus: [{group, items: [{value, label, available, reason}]}] for
 * 'imagery' or 'terrain' — the engine's built-ins first (`builtins`: items
 * with `role` and `group`), then the entries by group (default "Basemaps").
 * `support(entry)` → '' or why the engine cannot show it.
 */
export function menuGroups(role, builtins, entries, support = () => '') {
  const groups = new Map();
  const add = (g, item) => { if (!groups.has(g)) groups.set(g, []); groups.get(g).push(item); };
  for (const b of builtins) if (b.role === role) add(b.group || 'Built-in', { value: b.value, label: b.label, available: b.available !== false, reason: b.reason || '' });
  for (const e of entries) {
    if ((role === 'imagery') !== (isImagery(e) || isTileset(e))) continue;
    const why = e.available === false ? (e.reason || 'unavailable') : support(e) || '';
    add(e.group || 'Basemaps', { value: e.id, label: e.label, available: !why, reason: why });
  }
  return Array.from(groups, ([group, items]) => ({ group, items }));
}

/**
 * The height datum of a selection: 'ellipsoid', 'geoid' or 'flat'.
 * `builtinDatum(id)` gives the engine's built-ins' (undefined: not a built-in).
 */
export function selectionDatum(name, entries, builtinDatum = () => undefined) {
  const { imagery, terrain } = parseSelection(name);
  const b = builtinDatum(imagery);
  if (b) return b;
  if (terrain === 'flat') return 'flat';
  return builtinDatum(terrain) || entries.find(e => e.id === terrain)?.heights || 'flat';
}

/** The key under which a selection's vertical offset is saved: its height source (imagery does not change heights). */
export function heightSource(name, builtinDatum = () => undefined) {
  const { imagery, terrain } = parseSelection(name);
  if (builtinDatum(imagery)) return imagery;           // 3D tiles: their own heights
  return terrain === 'flat' ? 'flat' : `terrain:${terrain}`;
}
