// basemap-ui.js — the basemap and terrain menus of the globe viewer (0.9.5):
// loading the basemaps (the server's /api/basemaps, or without a server
// basemaps.json and basemaps.local.json beside this directory, with keys
// from the host's config.json `basemap_keys`), the grouped menus with
// unavailable entries disabled and the reason as a tooltip, and the choice of
// a usable selection. The checks and URLs: basemaps.js.

import { validateBasemapFile, mergeBasemaps, resolveBasemaps, menuGroups, parseSelection, selectionName } from './basemaps.js';

const SHARED_URL = new URL('../basemaps.json', import.meta.url).href;
const LOCAL_URL = new URL('../basemaps.local.json', import.meta.url).href;

/**
 * The basemap entries in their served form (available, reason, keys in the
 * urls). A file that fails its checks is left out, with a warning in the log.
 */
export async function loadBasemaps({ standalone, cfg, fetchJson, log }) {
  if (!standalone) {
    try {
      const doc = await fetchJson('/api/basemaps');
      if (doc.error) log(`Basemaps: ${doc.error}`, 'warn');
      const r = validateBasemapFile(doc, { served: true });
      if (r.ok) return r.basemaps;
      log(`Basemaps from the server ignored: ${r.error}`, 'warn');
    } catch (e) {
      log(`Basemaps: ${e.message || e}`, 'warn');
    }
    return [];
  }
  // no server: the files themselves, keys only from the host's config.json
  const lists = [];
  for (const [name, url, group] of [['basemaps.json', SHARED_URL], ['basemaps.local.json', LOCAL_URL, 'Your basemaps']]) {
    let text;
    try {
      const r = await fetch(url, { cache: 'no-cache' });
      if (!r.ok) continue;                     // (basemaps.local.json is optional)
      text = await r.text();
    } catch { continue; }
    const v = validateBasemapFile(text);
    if (v.ok) lists.push({ name, basemaps: v.basemaps, group });
    else log(`${name} ignored: ${v.error}`, 'warn');
  }
  const m = mergeBasemaps(lists);
  m.errors.forEach(e => log(e, 'warn'));
  const keys = cfg.basemap_keys && typeof cfg.basemap_keys === 'object' ? cfg.basemap_keys : {};
  return resolveBasemaps(m.basemaps, keys, { where: 'basemap_keys in the host\'s config.json' });
}

/** Fill a <select> with grouped items; unavailable ones disabled, the reason in their tooltip. */
function fill(sel, groups) {
  const keep = sel.value;
  sel.innerHTML = '';
  for (const g of groups) {
    const og = document.createElement('optgroup');
    og.label = g.group;
    for (const it of g.items) {
      const o = document.createElement('option');
      o.value = it.value;
      o.textContent = it.label + (it.available ? '' : ` (${shortReason(it.reason)})`);
      o.disabled = !it.available;
      if (it.reason) o.title = it.reason;
      og.appendChild(o);
    }
    sel.appendChild(og);
  }
  if (keep) sel.value = keep;
}

const shortReason = r => (/needs the key|token/i.test(r) ? 'needs a key' : /cannot|not supported/i.test(r) ? 'not on this engine' : 'unavailable');

/** The menus of an engine for the entries: {imagery, terrain} → [{group, items}]. */
export function basemapMenus(engine, cfg, entries) {
  const builtins = engine.builtins(cfg);
  const support = e => engine.support(e);
  return { imagery: menuGroups('imagery', builtins, entries, support), terrain: menuGroups('terrain', builtins, entries, support) };
}

export function fillBasemapMenus(imagerySel, terrainSel, menus) {
  fill(imagerySel, menus.imagery);
  fill(terrainSel, menus.terrain);
}

const usable = (groups, id) => groups.some(g => g.items.some(i => i.value === id && i.available));
const firstUsable = groups => groups.flatMap(g => g.items).find(i => i.available)?.value;

/**
 * A selection the engine can show: `name` ('osm', 'osm+mapterhorn',
 * 'google3d', or 'terrain' — terrain + OpenStreetMap before 0.9.5 — with
 * `terrain` added if given), parts that are unavailable replaced by
 * OpenStreetMap (else the first available imagery) and flat terrain.
 */
export function usableSelection(name, menus, { defaultTerrain = 'flat', terrain } = {}) {
  let sel = name === 'terrain' ? { imagery: 'osm', terrain: defaultTerrain } : parseSelection(name);
  if (terrain) sel = { ...sel, terrain };
  if (!usable(menus.imagery, sel.imagery)) sel.imagery = usable(menus.imagery, 'osm') ? 'osm' : firstUsable(menus.imagery) || 'none';
  if (!usable(menus.terrain, sel.terrain)) sel.terrain = 'flat';
  return selectionName(sel);
}
