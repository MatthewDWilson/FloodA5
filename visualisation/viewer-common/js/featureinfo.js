// featureinfo.js — what a left click on a feature of a local 3D tileset shows: its
// properties (metadata) in a small popup. Pure (no DOM, no engine):
// test/featureinfo.test.js; the popup itself is featurepopup.js.
//
// An engine picks a feature (capabilities.featureInfo, pickFeature(x, y)) and gives a
// plain object, the same whatever the format (3D Tiles EXT_structural_metadata or a
// batch table today; CityJSON / CityGML attributes later):
//   { source: '3D Tiles', layer: 'buildings' | null, className: 'feature' | undefined,
//     id: … | undefined (the feature's own id, if the format has one outside its properties),
//     index: … (the feature's index in its tile, for information), properties: {key: value},
//     descriptions: {key: text} | undefined (the schema's descriptions) }
// and this module turns it into the popup's title and rows.

import { esc } from './info.js';
import { formatTime } from './protocol.js';
import { layerLabel } from './tilelayers.js';

/** A left click (not a drag: both engines move the view with a left drag) — pointer moved < 4 px, down < 400 ms. */
export const CLICK = { px: 4, ms: 400 };

/** Properties that name a feature's id, in order of preference (3DGeo-Tiles, CityJSON/CityGML, generic). */
export const ID_KEYS = ['feature_id', 'gml_id', 'gml:id', 'id', 'ID', 'fid', 'uuid'];
/** Properties that name a feature, for the popup's title. */
const NAME_KEYS = ['name', 'gml:name', 'Name', 'NAME'];
/** Properties that give its kind (when it has no name). */
const TYPE_KEYS = ['feature_type', 'type', 'class', 'function', 'usage'];

const WORDS = { id: 'ID', lod: 'LoD', osm: 'OSM', gml: 'GML', url: 'URL', uri: 'URI', gers: 'GERS', epsg: 'EPSG',
                crs: 'CRS', dem: 'DEM', dsm: 'DSM', dtm: 'DTM', uprn: 'UPRN', toid: 'TOID', qa: 'QA' };
/** Unit suffixes of property keys (`height_m`, `area_m2`, …) → the unit shown in the label. */
const UNITS = { m: 'm', cm: 'cm', mm: 'mm', km: 'km', m2: 'm²', km2: 'km²', m3: 'm³', ha: 'ha', s: 's', h: 'h',
                deg: '°', pct: '%', percent: '%', mps: 'm/s', m3s: 'm³/s', kg: 'kg', yr: 'years' };

/**
 * A readable label for a property key: `height_m` → "Height (m)", `source_record_id` →
 * "Source record ID", `lod` → "LoD", `measuredHeight` → "Measured height",
 * `bldg:storeysAboveGround` → "Storeys above ground" (a namespace prefix dropped).
 */
export function propertyLabel(key) {
  const raw = String(key ?? '');
  let s = raw.includes(':') ? raw.slice(raw.lastIndexOf(':') + 1) : raw;
  s = s.replace(/([a-z0-9])([A-Z])/g, '$1_$2').replace(/([A-Z]+)([A-Z][a-z])/g, '$1_$2');
  const words = s.split(/[\s_\-.]+/).filter(Boolean);
  if (!words.length) return raw;
  let unit = null;
  if (words.length > 1) {
    const u = UNITS[words[words.length - 1].toLowerCase()];
    if (u) { unit = u; words.pop(); }
  }
  const out = words.map((w, i) => {
    const lw = w.toLowerCase();
    if (WORDS[lw]) return WORDS[lw];
    if (w.length > 1 && w === w.toUpperCase() && /[A-Z]/.test(w)) return w;   // an acronym as given
    return i === 0 ? lw[0].toUpperCase() + lw.slice(1) : lw;
  });
  return out.join(' ') + (unit ? ` (${unit})` : '');
}

/** A number for reading: integers as they are, others to 3 significant digits below 1, else 2 (1 from 100) decimals. */
export function formatNumber(v) {
  if (!Number.isFinite(v)) return null;
  if (Number.isInteger(v)) return String(v);
  const a = Math.abs(v);
  if (a < 1) return String(Number(v.toPrecision(3)));
  return String(Number(v.toFixed(a >= 100 ? 1 : 2)));
}

const MAX_ITEMS = 20;

/**
 * A property's value as text, or null when it has none (null, empty text, NaN — the
 * "unknown" of a FLOAT property —, an empty list): such properties are left out.
 */
export function formatValue(v) {
  if (v === null || v === undefined) return null;
  if (typeof v === 'string') { const s = v.trim(); return s ? s : null; }
  if (typeof v === 'number') return formatNumber(v);
  if (typeof v === 'bigint') return String(v);
  if (typeof v === 'boolean') return v ? 'yes' : 'no';
  if (Array.isArray(v) || ArrayBuffer.isView(v)) {
    const items = Array.from(v, formatValue).filter(x => x !== null);
    if (!items.length) return null;
    return items.length > MAX_ITEMS ? `${items.slice(0, MAX_ITEMS).join(', ')}, … (${items.length})` : items.join(', ');
  }
  if (typeof v === 'object') {
    if (typeof v.x === 'number' && typeof v.y === 'number') {          // a vector (three.js, Cesium)
      return `(${['x', 'y', 'z', 'w'].filter(k => typeof v[k] === 'number').map(k => formatNumber(v[k]) ?? '–').join(', ')})`;
    }
    const s = toJson(v);
    return s === '{}' ? null : s;
  }
  return String(v);
}

/** JSON of a value (BigInt as text, NaN as null), `indent` as JSON.stringify's. */
function toJson(v, indent) {
  return JSON.stringify(v, (k, x) => (typeof x === 'bigint' ? String(x) : ArrayBuffer.isView(x) ? Array.from(x) : x), indent);
}

/** The feature's id: `info.id`, else the first of ID_KEYS among its properties with a value; null if none. */
export function featureId(info) {
  if (info?.id !== undefined && info.id !== null && info.id !== '') return info.id;
  const p = info?.properties || {};
  for (const k of ID_KEYS) if (formatValue(p[k]) !== null) return p[k];
  return null;
}

/**
 * The popup's rows: every property with a value, in the order given:
 * [{key, label, value, title}] (title: the raw key, and its schema description if any).
 */
export function featureRows(info) {
  const rows = [], p = info?.properties || {}, d = info?.descriptions || {};
  for (const key of Object.keys(p)) {
    const value = formatValue(p[key]);
    if (value === null) continue;
    const desc = typeof d[key] === 'string' && d[key].trim() ? d[key].trim() : '';
    rows.push({ key, label: propertyLabel(key), value, title: desc ? `${key} — ${desc}` : key });
  }
  return rows;
}

/** True when the feature has something to show (a click on it opens the popup). */
export const hasMetadata = info => featureRows(info).length > 0;

/** The popup's title: the feature's name, else its kind ("Building", "Tree"), else "Feature". */
export function featureTitle(info) {
  const p = info?.properties || {};
  for (const k of NAME_KEYS) { const v = formatValue(p[k]); if (v !== null) return v; }
  for (const k of TYPE_KEYS) { const v = formatValue(p[k]); if (v !== null) return layerLabel(v); }
  return 'Feature';
}

/** The line under the title: "Buildings layer · 3D Tiles". */
export function featureSubtitle(info) {
  const parts = [];
  if (info?.layer) parts.push(`${layerLabel(info.layer)} layer`);
  if (info?.source) parts.push(String(info.source));
  return parts.join(' · ');
}

/** The properties as JSON (all of them, as the tiles hold them; Copy): {layer?, properties}. */
export function propertiesJson(info) {
  const out = {};
  if (info?.layer) out.layer = info.layer;
  out.properties = info?.properties || {};
  return toJson(out, 2);
}

const depthText = d => (Number.isFinite(d) ? `${d.toFixed(2)} m` : '–');

/**
 * Flooded buildings (buildings.js): the rows for a feature that is a building of the
 * *Flooded buildings* data — its depth in frame k (the time shown) and its maximum over
 * the run, with the time of the maximum; `flooded` when at or above the threshold.
 * [] when the data have no building of that id (or no data).
 * @param data a Buildings (index, depthAt, nFrames, t, nCells)
 */
export function floodRows(data, id, k, threshold) {
  if (!data || id === null || id === undefined) return [];
  const b = data.index?.get(id);
  if (b === undefined) return [];
  if (data.nCells && !(data.nCells[b] > 0)) return [{ label: 'Flood depth', value: 'not on the mesh', flooded: false }];
  const rows = [];
  if (k >= 0 && k < data.nFrames) {
    const d = data.depthAt(b, k);
    rows.push({ label: `Depth at ${formatTime(data.t[k])}`, value: depthText(d), flooded: d >= threshold });
  }
  let m = -Infinity, km = -1;
  for (let j = 0; j < data.nFrames; j++) { const d = data.depthAt(b, j); if (d > m) { m = d; km = j; } }
  rows.push(km < 0 ? { label: 'Maximum depth', value: '–', flooded: false }
                   : { label: 'Maximum depth', value: `${depthText(m)} at ${formatTime(data.t[km])}`, flooded: m >= threshold });
  return rows;
}

/** The flood rows' HTML: table rows under a heading row, for the properties' table ('' for none). */
export function floodHtml(rows, threshold) {
  if (!rows?.length) return '';
  return `<tr class="fi-flood-title" title="Flooded if the depth is at least ${esc(threshold)} m (Flooded buildings box)">` +
    `<th colspan="2">Flooded buildings</th></tr>` +
    rows.map(r => `<tr${r.flooded ? ' class="flooded"' : ''}><th>${esc(r.label)}</th><td>${esc(r.value)}</td></tr>`).join('');
}

/** The popup's HTML (without the flood rows: the popup fills them in, tbody `.fi-flood`). */
export function popupHtml(info) {
  const sub = featureSubtitle(info);
  return `<div class="fi-head"><div class="fi-title">${esc(featureTitle(info))}</div>` +
    `<button type="button" class="icon-btn fi-close" title="Close (Esc)" aria-label="Close">✕</button></div>` +
    (sub ? `<div class="fi-sub">${esc(sub)}</div>` : '') +
    `<div class="fi-body"><table class="fi-props"><tbody>${featureRows(info).map(r =>
      `<tr title="${esc(r.title)}"><th>${esc(r.label)}</th><td>${esc(r.value)}</td></tr>`).join('')}</tbody>` +
    `<tbody class="fi-flood"></tbody></table></div>` +
    `<div class="fi-foot"><button type="button" class="btn fi-copy" title="Copy the properties as JSON">Copy</button></div>`;
}

/** Where the popup goes: beside the pointer (cx, cy), kept inside the window (w × h) for a popup of pw × ph. */
export function popupPosition(cx, cy, pw, ph, w, h, gap = 12) {
  let x = cx + gap, y = cy + gap;
  if (x + pw > w - 4) x = Math.max(4, cx - gap - pw);
  if (y + ph > h - 4) y = Math.max(4, h - 4 - ph);
  return { x, y };
}
