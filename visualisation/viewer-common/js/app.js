// app.js — the FloodA5 globe viewer, independent of the rendering engine:
// live view of a running simulation or replay of a recorded one, from
// visualisation/VisualisationServer.jl (protocol 2, docs/DATA_FORMATS.md §6),
// or of an output file on this computer read in the browser (local/: the
// same /api answered by a worker, nothing uploaded). Without a server (the
// pages on a static web host) it starts with no data and offers to open a file.
//
// An engine (cesium/js/engine.js, giro3d/js/engine.js) provides:
//   name                                   'CesiumJS 1.147', …
//   init(container, cfg, log)              create the 3D view
//   setCatalog(entries)                    the basemaps of basemaps.json (served form, basemaps.js)
//   builtins(cfg) → [{role: 'imagery'|'terrain', value, label, available, reason}]
//   support(entry) → '' | why the engine cannot show it
//   builtinDatum(id) → 'ellipsoid' | … | undefined   the heights of a built-in (3D tiles, terrain)
//   defaultBasemap(cfg), defaultTerrain(cfg) → id
//   setBasemap(name) → name actually set   name: imagery[+terrain] ('osm+mapterhorn'; basemaps.js)
//   photoreal(name) → bool                 basemap heights include buildings/trees
//   allowsTerrain?(name) → bool            terrain can be chosen under it (default: !photoreal)
//   basemapBounds?() → [w,s,e,n] | null    async: a local 3D tileset's area (the offset from the cells under it)
//   with tileLayers: tilesetLayers() → [{id, label}] (async; [] unless a local tileset of layers),
//     setTilesetLayers(hidden: Set of ids)   switch the layers of a local 3D tileset (tilelayers.js)
//   heightDatum(name) → 'ellipsoid' | 'geoid' | 'flat'   what the basemap's heights are
//   createSurface(mesh, {role, h0}) → surface {setDepth, setColorValues,
//                                      setStyle, show, destroy}
//   flyToBounds([w, s, e, n], height, duration)
//   flyTo(lon, lat, height, headingDeg, pitchDeg)
//   pickLonLat(x, y) → {lon, lat} | null   (canvas pixels)
//   project(lon, lat, h) → {x, y} | null   canvas pixels; null behind the globe or camera
//   sampleBasemapHeights([{lon, lat}], surfaces, {view}) → Float64Array (NaN: none); view: the
//     tiles of the current view, the camera unmoved; optional .detail (3D tiles' geometric
//     error per point, m) and .cameraHeight (m)
//   tilesLoaded() → bool
//   credits() → html (or '' when the engine shows its own)
//   webgl2 → bool
//   capabilities → {boat: bool, flow: bool, …}   optional features (absent: none); with boat:
//     startBoat(view), stopBoat(), boatState()   boat mode (giro3d/js/boat.js; view: boatView below)
//   with flow: createFlowLayer(water, {width, height, maxSegments}) → {draw, clear, destroy}
//     flow tracing (*/js/flowlayer.js, flowctl.js); the surfaces then have setFlow({…})
//   with inputs: setInputMarkers([{lon, lat, h, kind}] | null)   the point sources (inputsctl.js; kind:
//     inputs.js KIND_STYLES, symbols from markerCanvas), drawn over the surfaces;
//     setBoundaryLines({n, lonA, latA, lonB, latB, h (per side), code (Uint8Array), colors} | null)
//     the boundary sides as segments, coloured colors[code[k]] (inputs.js SIDE_TYPES)
//   with osmBuildings: setOsmBuildings(mesh | null)   OpenStreetMap buildings, extruded (osm-buildings.js
//     extrudeBuildings; buildingsctl.js), setOsmBuildingColours(Uint8Array RGBA per building | null)
//   setSunPosition?(sun)                  the sun for a date (sun.js): {date: Date, lon, lat, azimuth,
//     elevation} (degrees; apparent elevation, at the domain's centre), or null: the engine's default light
//   with featureInfo: pickFeature(x, y) → {source, layer, className, id?, index, properties, descriptions?}
//     | null (or a promise of it; canvas pixels): the feature of a local 3D tileset under a left click and
//     its metadata (featureinfo.js; featurepopup.js shows it; null where there is none)
//
// window.__flooda5 exposes the viewer's state and window.__flooda5api a small
// scripting interface (viewer-common/tools/smoke.mjs, the browser console).

import { parseMesh, decodeFloat32, FrameList, FrameCache, formatTime, PROTOCOL } from './protocol.js';
import { CellLocator, cellCentres, meshBounds, finiteMedian, finiteQuantile, surfaceBytes,
         cornerIndex, cornerValues, bedCornerValues, gradientSlots, surfaceGradients } from './geometry.js';
import { cssGradient, colormapKey, colormapLabel } from './colormaps.js';
import { initPalettes, isPalette, fillPaletteMenu, openPaletteEditor, paletteApi } from './palette-editor.js';
import { COLOR_MODE, DEPTH_BIAS_RANGE, SHADE } from './surface.js';
import { Pacer, parseSpeed, advancePosition, framePair, slotOf, slotWeight, frameWallMs, quantize,
         timeAtPosition } from './interp.js';
import { UI_HTML } from './ui.js';
import { renderRun, renderAbout, shellLine, esc } from './info.js';
import { TimePlot, SERIES_COLORS, MAX_SERIES, freeSlot, isClick, seriesValues, seriesCsv, nearestIndex } from './plot.js';
import { CLASS_SETS, classify, classOf, classLabels, classedName, classColors, parseBreaks } from './classes.js';
import { DEFAULT_HAZARD, LAND_USES, PERSON_PRESETS, normalizeHazard, hazardQuery, describeHazard } from './hazard.js';
import { LocalSource, ABOUT_URL, DEFAULTS_URL } from './local/source.js';
import { urlFileName, resolveRunUrl } from './local/rangefile.js';
import { parseSelection, heightSource } from './basemaps.js';
import { loadHidden, saveHidden } from './tilelayers.js';
import { loadBasemaps, basemapMenus, fillBasemapMenus, usableSelection } from './basemap-ui.js';
import { FlowController } from './flowctl.js';
import { BuildingsController } from './buildingsctl.js';
import { FeaturePopup } from './featurepopup.js';
import { CLICK as FEATURE_CLICK } from './featureinfo.js';
import { InputsController } from './inputsctl.js';
import { INPUT_PLOTS, isInputPlot, inputsSummary } from './inputs.js';
import { offsetDiagnostics, diagnosticsLines, samplesCsv, finestSamples } from './offset.js';
import { sunPosition, compassPoint } from './sun.js';
import { parseStartTime, isoUtc, inputValueUtc, formatDate, longitudeOffset, offsetLabel, validZone,
         dateAt } from './simtime.js';
import { restoreFolds, trackFolds, setFoldStatus } from './fold.js';

/** Largest plausible vertical offset (m): geoid heights are about −107 to +86 m worldwide. */
const MAX_OFFSET = 120;

/**
 * Meshes larger than this (cells) are large for a browser without level of detail
 * (projectinstructions/FloodA5_LargeMesh_Viewers_2026-12.md): a warning with the
 * memory they take, and the bed off by default (it is shown on request).
 */
const LARGE_MESH_CELLS = 3_000_000;
/** …and above this one it may not open on a smaller machine (no level of detail yet): said before loading. */
const HUGE_MESH_CELLS = 8_000_000;

/** The browser's frame cache, MB (?cachemb=N overrides): whole frames, 4 bytes a cell each. */
const FRAME_CACHE_MB = 512;
const frameCacheBytes = () => {
  const v = +new URLSearchParams(location.search).get('cachemb');
  return (v > 0 ? v : FRAME_CACHE_MB) * 2 ** 20;
};

/** A group's shared palettes without a server (the server offers them at /api/palettes). */
const PALETTES_URL = new URL('../palettes.json', import.meta.url).href;

// source: the variable read from the server; stat: its name in /api/ranges;
// colormap: the default palette; kind: 'frame' (a frame variable), 'derived'
// (a hazard variable the server derives from depth and speed, with the hazard
// parameters), 'stat' (a statistic over the run, /api/stats: no time) or
// 'static' (a static per-cell layer, an input such as Manning's n: no time;
// /api/static, added per run from /api/info "static": setStaticVars);
// group: its group in the layer menu (VAR_GROUPS; default: its kind);
// classes: its class set (classes.js), shown classed by default if
// classedDefault, always if classedOnly; time: values are times (s).
const T = COLOR_MODE.texture;

/** The hazard parameters each layer depends on (groups of the Parameters section). */
const VAR_PARAMS = { hr: ['landuse'], max_hr: ['landuse'], hd: ['person'], max_hd: ['person'],
                     t_first: ['flood'], duration: ['flood'] };
const VARS = {
  depth:      { label: 'Water depth',     unit: 'm',   source: 'water_depth', stat: 'water_depth', cmode: COLOR_MODE.depth, colormap: 'depth',   fixed: null, kind: 'frame', classes: 'depth' },
  level:      { label: 'Water level',     unit: 'm',   source: 'water_depth', stat: 'level',       cmode: COLOR_MODE.level, colormap: 'viridis', fixed: null, kind: 'frame' },
  speed:      { label: 'Speed',           unit: 'm/s', source: 'velocity',    stat: 'velocity',    cmode: T, colormap: 'magma',   fixed: null, kind: 'frame' },
  saturation: { label: 'Wetted fraction', unit: '',    source: 'saturation',  stat: 'saturation',  cmode: T, colormap: 'blues',   fixed: [0, 1], kind: 'frame' },
  dv:         { label: 'Depth × velocity', unit: 'm²/s', source: 'depth_velocity', stat: 'depth_velocity', cmode: T, colormap: 'magma', fixed: null, kind: 'derived', classes: 'depth_velocity' },
  hr:         { label: 'Hazard rating (Defra)', unit: '', source: 'hazard_rating', stat: 'hazard_rating', cmode: T, colormap: 'turbo', fixed: null, kind: 'derived', classes: 'hazard_rating', classedDefault: true },
  arr:        { label: 'Hazard class (ARR H1–H6)', unit: '', source: 'hazard_class_arr', stat: 'hazard_class_arr', cmode: T, colormap: 'turbo', fixed: null, kind: 'derived', classes: 'hazard_class_arr', classedOnly: true },
  hd:         { label: 'Hazard degree (Chen et al.)', unit: '', source: 'hazard_degree', stat: 'hazard_degree', cmode: T, colormap: 'magma', fixed: [0, 1], kind: 'derived' },
  max_depth:  { label: 'Maximum depth',   unit: 'm',   source: 'max_water_depth', cmode: T, colormap: 'depth', fixed: null, kind: 'stat', classes: 'depth' },
  max_speed:  { label: 'Maximum speed',   unit: 'm/s', source: 'max_velocity', cmode: T, colormap: 'magma', fixed: null, kind: 'stat' },
  max_dv:     { label: 'Maximum D·V',     unit: 'm²/s', source: 'max_depth_velocity', cmode: T, colormap: 'magma', fixed: null, kind: 'stat', classes: 'depth_velocity' },
  max_hr:     { label: 'Maximum hazard rating (Defra)', unit: '', source: 'max_hazard_rating', cmode: T, colormap: 'turbo', fixed: null, kind: 'stat', classes: 'hazard_rating', classedDefault: true },
  max_arr:    { label: 'Maximum hazard class (ARR)', unit: '', source: 'max_hazard_class_arr', cmode: T, colormap: 'turbo', fixed: null, kind: 'stat', classes: 'hazard_class_arr', classedOnly: true },
  max_hd:     { label: 'Maximum hazard degree (Chen et al.)', unit: '', source: 'max_hazard_degree', cmode: T, colormap: 'magma', fixed: [0, 1], kind: 'stat' },
  t_max:      { label: 'Time of maximum depth', unit: 's', source: 'time_max_water_depth', cmode: T, colormap: 'viridis', fixed: null, kind: 'stat', time: true },
  t_first:    { label: 'Time of first flooding', unit: 's', source: 'time_first_flooded', cmode: T, colormap: 'viridis', fixed: null, kind: 'stat', time: true },
  duration:   { label: 'Duration of flooding', unit: 's', source: 'flood_duration', cmode: T, colormap: 'viridis', fixed: null, kind: 'stat', time: true },
};
/** The layer menu's groups, in order: [group, title]. A layer is in group `v.group ?? v.kind`. */
const VAR_GROUPS = [['frame', 'Each frame'], ['derived', 'Hazard (each frame)'], ['stat', 'Over the run (no time)'],
                    ['inputs', 'Inputs']];
const groupOf = v => v.group ?? v.kind;
/** The layers without time — statistics over the run and static layers: no slider, no playback, no time series. */
const TIMELESS_KINDS = ['stat', 'static'];
const isTimeless = name => TIMELESS_KINDS.includes(VARS[name]?.kind);
const isInput = name => VARS[name]?.kind === 'static';

/** A value to 3 significant digits ("0.035", "12.3"; '–' if not finite): the static layers' read-outs and legend. */
const fmtSig = x => (Number.isFinite(x) ? String(+x.toPrecision(3)) : '–');

/** A colour range around one value (a static layer with the same value everywhere, e.g. one n): ±10 %. */
const aroundValue = x => { const w = Math.abs(x) * 0.1 || 0.1; return [x - w, x + w]; };

/** The layers every run may have; the static layers are added per run (setStaticVars). */
const BUILTIN_VARS = new Set(Object.keys(VARS));

/**
 * Static layers' looks by name (any other: STATIC_STYLE_DEFAULT): the default
 * palette (sequential) and the class set offered. Labels and units come from
 * the variable descriptions (io/variables.toml: /api/about), else the name.
 */
const STATIC_STYLES = {
  manning_n: { colormap: 'viridis', classes: 'manning_n' },
  friction: { colormap: 'viridis', classes: 'manning_n' },
};
const STATIC_STYLE_DEFAULT = { colormap: 'viridis' };

/**
 * The run's static layers (`names`: /api/info "static") into VARS, in the
 * group "Inputs", replacing the previous run's: keyed by name (`static:name`
 * if it is a built-in layer's), labelled from `docs` (about's variables).
 */
function setStaticVars(names, docs = {}) {
  for (const k of Object.keys(VARS)) if (!BUILTIN_VARS.has(k) && VARS[k].kind === 'static') delete VARS[k];
  for (const name of names) {
    const d = docs[name] || {}, st = STATIC_STYLES[name] || STATIC_STYLE_DEFAULT;
    VARS[BUILTIN_VARS.has(name) ? `static:${name}` : name] = {
      label: d.label || name, unit: d.unit || '', source: name, stat: name, cmode: T, colormap: st.colormap,
      fixed: null, kind: 'static', group: 'inputs', ...(st.classes ? { classes: st.classes } : {}),
    };
  }
}

/** The bed's default palette ('terrain': for the bed only; the palettes: palette-editor.js). */
const BED_DEFAULT_PALETTE = 'terrain';

/** localStorage, where available (private windows, blocked storage: no-ops). */
const store = {
  get(k) { try { return localStorage.getItem(k); } catch { return null; } },
  set(k, v) { try { localStorage.setItem(k, v); } catch { /* unavailable */ } },
};

const $ = id => document.getElementById(id);

/** Start the viewer with `engine` drawing into the element #viewer. */
export function startViewer(engine) {
  const status = (window.__flooda5 = {
    state: 'starting', errors: [], meshCells: 0, frames: 0, shownFrame: null, renders: 0,
    lastRenderMs: null, basemap: null, offset: 0, complete: false, mode: null, webgl2: null,
    calibration: null, engine: engine.name, offsetSource: null, ranges: null,
  });
  const app = {
    cfg: null, info: null, mesh: null, centres: null, locator: null,
    water: null, bed: null, basemap: null, bedUser: null,
    frames: new FrameList(), cache: new FrameCache(32, frameCacheBytes()), pending: new Map(),
    current: -1, target: -1, live: true, complete: false, mode: null, wsDown: false,
    playing: false, scrubbing: false, autoplay: false,
    varName: 'depth', range: { mode: 'run', min: 0, max: 1 }, runRanges: null, rangesAt: -Infinity,
    offset: 0, offsetJob: 0, bedRange: { mode: 'auto', min: 0, max: 1 }, tab: 'layers', about: null, run: null,
    depth: null, cvals: null, render: { busy: false, next: null, promise: null }, cellIds: new Map(),
    plot: { series: [], sources: [], varName: null, dock: 'bottom', chart: null, timer: null, ctxCell: -1 }, chartLib: null,
    hazard: loadHazard(), stats: new Map(), statsAt: -Infinity, classBuf: null, statics: new Map(),
    source: null, ws: null, standalone: false, gen: 0,   // local file (LocalSource); no server; run generation
    smooth: { water: false, bed: false }, corners: null,                                  // smooth surface (0.8.14)
    shade: { water: SHADE.smooth, bed: SHADE.smooth }, gslots: null,                       // its shading (0.9.2)
    // smooth playback (0.9.2, interp.js): frame k in texture slot k mod 2; a slot's key `${id}|${gen}`
    // (gen: bumped by every explicit render, so a style or variable change refills both slots)
    slots: [null, null], slotData: [null, null], slotGen: 0, cornerBuf: [null, null], gradBuf: [null, null],
    interp: { on: true, p: 0, i0: -1, w: 0, t: null, loading: null, drew: false }, pacer: new Pacer(),
    // date and sun (B2, B3): start (ms, UTC) from ?start=, this browser or the run; the zone dates are shown in
    cal: { fileStart: null, userStart: null, urlStart: null, start: null, source: 'none', zone: 'UTC',
           centre: null, zoneJob: 0, tzLookup: null },
    sun: { mode: 'sim', fixed: NaN, last: -Infinity, timer: null, applied: null },
  };

  /** The hazard parameters saved in this browser (defaults otherwise). */
  function loadHazard() {
    try { return normalizeHazard(JSON.parse(store.get('flooda5.hazard') || '{}')); } catch { return normalizeHazard({}); }
  }

  document.body.insertAdjacentHTML('beforeend', UI_HTML);
  // collapsible sections (fold.js): opened or closed as kept in this browser; the Run and About
  // tabs' sections are restored each time they are drawn (setPane)
  restoreFolds($('panel'), store);
  trackFolds($('panel'), store);

  // -------------------------------------------------------------------------
  // Logging and status
  // -------------------------------------------------------------------------

  function log(msg, level = 'info') {
    const el = document.createElement('div');
    if (level !== 'info') el.className = level;
    el.textContent = `${new Date().toLocaleTimeString([], { hour12: false })}  ${msg}`;
    $('log').appendChild(el);
    while ($('log').children.length > 60) $('log').firstChild.remove();
    $('log').scrollTop = $('log').scrollHeight;
    (level === 'err' ? console.error : level === 'warn' ? console.warn : console.info)(`[FloodA5] ${msg}`);
    if (level === 'err') status.errors.push(msg);
  }

  function fatal(msg) {
    status.state = 'error';
    log(msg, 'err');
    $('fatal').textContent = msg;
    $('fatal').hidden = false;
    setStatus('error', 'error');
  }

  function setStatus(cls, label) {
    $('status-dot').className = `dot ${cls}`;
    $('status-label').textContent = label;
  }

  function refreshStatus() {
    if (status.state === 'error') return;
    if (app.source) return setStatus('replay', app.sourceUrl ? 'web file' : 'local file');
    if (app.standalone || app.cfg?.no_data) return setStatus('', 'no data');
    if (app.wsDown) return setStatus('disconnected', app.mode === 'replay' || app.complete ? 'offline (cached)' : 'disconnected');
    if (app.mode === 'replay') return setStatus('replay', 'replay');
    if (app.complete) return setStatus('complete', 'run complete');
    return setStatus('live', 'running');
  }

  // -------------------------------------------------------------------------
  // Server access
  // -------------------------------------------------------------------------

  /**
   * fetch with retries on network errors (not HTTP errors): the browser can
   * drop a request to the local server — it cancelled the first one after
   * the long task building a large mesh's surfaces, before sending it, which
   * loadMesh now avoids by yielding a frame (0.8.16); kept for any other
   * transient failure. `init`: fetch's options (headers: osm-buildings.js osmRequest); a
   * local file's reader answers without them.
   */
  async function fetchRetry(path, tries = 4, init = {}) {
    // a local file answers the run's requests itself; without a server, About is a static file
    if (app.source && path.startsWith('/api/') && !path.startsWith('/api/config')) return app.source.fetch(path);
    if (app.standalone && path.startsWith('/api/about')) return fetch(ABOUT_URL, { cache: 'no-cache' });
    if (app.standalone && path.startsWith('/api/palettes')) return fetch(PALETTES_URL, { cache: 'no-cache' });
    for (let k = 0; ; k++) {
      try {
        return await fetch(path, { cache: 'no-store', ...init });
      } catch (e) {
        if (k + 1 >= tries) throw e;
        await new Promise(r => setTimeout(r, 250 * 2 ** k));
      }
    }
  }

  async function fetchJson(path, init) {
    const r = await fetchRetry(path, 4, init);
    if (!r.ok) throw new Error(`${path}: HTTP ${r.status}`);
    return r.json();
  }

  /** Is `name` (a server variable) a hazard variable, which needs the hazard parameters? */
  const isDerivedSource = name => Object.values(VARS).some(v => v.kind === 'derived' && v.source === name);

  /** Frame variable data (cached; concurrent requests share one fetch). */
  /** getVar's cache key (and URL path after /api/frames/). */
  const varKey = (id, name) => `${id}/${name}${isDerivedSource(name) ? `?${hazardQuery(app.hazard)}` : ''}`;

  async function getVar(id, name) {
    const key = varKey(id, name);
    const hit = app.cache.get(key);
    if (hit) return hit;
    if (app.pending.has(key)) return app.pending.get(key);
    const gen = app.gen;
    const p = (async () => {
      const r = await fetchRetry(`/api/frames/${key}`);
      if (!r.ok) {
        if (r.status === 404) return null;
        throw new Error(`frame ${id} ${name}: HTTP ${r.status}`);
      }
      const a = decodeFloat32(await r.arrayBuffer(), app.mesh.nCells);
      if (gen === app.gen) app.cache.set(key, a);       // (not a frame of the run before a file was opened)
      return a;
    })().finally(() => app.pending.delete(key));
    app.pending.set(key, p);
    return p;
  }

  /**
   * A statistic over the run (/api/stats/{name}, with the hazard parameters):
   * cached for the parameters and, live, until frames arrive.
   */
  async function getStat(name) {
    const key = `${name}?${hazardQuery(app.hazard)}`;
    if (app.stats.has(key)) return app.stats.get(key);
    const p = (async () => {
      const r = await fetchRetry(`/api/stats/${key}`);
      if (!r.ok) {
        if (r.status === 404) return null;
        throw new Error(`statistic ${name}: HTTP ${r.status}`);
      }
      return decodeFloat32(await r.arrayBuffer(), app.mesh.nCells);
    })();
    app.stats.set(key, p);
    p.catch(() => app.stats.delete(key));
    return p;
  }

  /**
   * A static layer (/api/static/{name}): fetched once per run and kept (one
   * field, 4 bytes a cell; it does not change).
   */
  async function getStatic(name) {
    if (app.statics.has(name)) return app.statics.get(name);
    const p = (async () => {
      const r = await fetchRetry(`/api/static/${encodeURIComponent(name)}`);
      if (!r.ok) {
        if (r.status === 404) return null;
        throw new Error(`static layer ${name}: HTTP ${r.status}`);
      }
      return decodeFloat32(await r.arrayBuffer(), app.mesh.nCells);
    })();
    app.statics.set(name, p);
    p.catch(() => app.statics.delete(name));
    return p;
  }

  // -------------------------------------------------------------------------
  // Basemaps
  // -------------------------------------------------------------------------

  // A basemap is imagery on terrain (basemaps.js): 'osm', 'osm+mapterhorn',
  // 'google3d' (3D tiles: their own heights). The menus list the engine's
  // built-ins and the entries of basemaps.json (basemap-ui.js).
  async function populateBasemaps() {
    app.basemapEntries = await loadBasemaps({ standalone: app.standalone, cfg: app.cfg, fetchJson, log });
    engine.setCatalog(app.basemapEntries);
    app.basemapMenus = basemapMenus(engine, app.cfg, app.basemapEntries);
    fillBasemapMenus($('basemap'), $('terrain'), app.basemapMenus);
    status.basemaps = app.basemapEntries.map(e => ({ id: e.id, kind: e.kind, available: e.available }));
  }

  async function setBasemap(name, terrain) {
    const asked = name;
    name = usableSelection(name, app.basemapMenus, { defaultTerrain: engine.defaultTerrain(app.cfg), terrain });
    let got;
    try {
      got = await engine.setBasemap(name);
    } catch (e) {
      log(`Basemap ${name} failed: ${e.message || e}`, 'err');
      got = name === 'osm' ? null : await engine.setBasemap('osm').catch(() => null);
    }
    if (!got) return;
    if (got !== asked && asked !== 'terrain') log(`${asked} is not available — using ${got}.`, 'warn');
    app.basemap = got; status.basemap = got;
    buildings?.setTileset(buildingsTileset(got));
    featurePopup?.close();
    updateTileLayers(got);
    const sel = parseSelection(got);
    $('basemap').value = sel.imagery;
    setFoldStatus($('basemap-status'), $('basemap').selectedOptions[0]?.textContent || sel.imagery);
    // the Google tiles bring their own heights everywhere; a 3D tileset of
    // basemaps.json covers its area only, over the chosen terrain
    const ownTerrain = engine.allowsTerrain ? !engine.allowsTerrain(got) : engine.photoreal(got);
    if (!ownTerrain) $('terrain').value = sel.terrain;
    $('terrain').disabled = ownTerrain;
    // the bed surface stands in for terrain on the flat basemaps
    if (app.bed && app.bedUser === null) setBed(heightDatum(got) === 'flat' && !largeMesh(), false);
    if (app.mesh) applyOffset();
    app.water?.setStyle(biasStyle(got));
    log(`Basemap: ${$('basemap').selectedOptions[0]?.textContent || sel.imagery}` +
        (ownTerrain || sel.terrain === 'flat' ? '' : `, terrain: ${$('terrain').selectedOptions[0]?.textContent || sel.terrain}`));
    updateCredits();
  }

  /**
   * The Basemap box's layer checkboxes for a local 3D tileset of layers (3DGeo-Tiles:
   * buildings, terrain, vegetation, …): the hidden ones kept in this browser per basemap.
   */
  async function updateTileLayers(name) {
    const row = $('tile-layers-row'), box = $('tile-layers');
    const job = app.tileLayersJob = (app.tileLayersJob ?? 0) + 1;
    row.hidden = true; box.textContent = '';
    status.tileLayers = null;
    if (!engine.capabilities?.tileLayers) return;
    const layers = await engine.tilesetLayers().catch(() => []);
    if (job !== app.tileLayersJob || !layers.length) return;
    const id = parseSelection(name).imagery;
    const hidden = loadHidden(window.localStorage, id);
    for (const h of [...hidden]) if (!layers.some(l => l.id === h)) hidden.delete(h);
    const apply = () => {
      engine.setTilesetLayers(hidden);
      status.tileLayers = { basemap: id, layers: layers.map(l => l.id), hidden: [...hidden] };
    };
    for (const l of layers) {
      const label = document.createElement('label'), cb = document.createElement('input');
      cb.type = 'checkbox'; cb.checked = !hidden.has(l.id); cb.dataset.layer = l.id;
      cb.onchange = () => {
        if (cb.checked) hidden.delete(l.id); else hidden.add(l.id);
        saveHidden(window.localStorage, id, hidden);
        apply();
      };
      label.append(cb, l.label);
      box.append(label);
    }
    apply();
    row.hidden = false;
  }

  /** The depth bias's distances for basemap `name` (surface.js DEPTH_BIAS_RANGE): terrain from nearer. */
  function biasStyle(name = app.basemap) {
    const terrain = name && heightDatum(name) !== 'flat' && !engine.photoreal(name);
    const [biasNear, biasFar] = terrain ? DEPTH_BIAS_RANGE.terrain : DEPTH_BIAS_RANGE.tiles;
    status.depthBiasRange = [biasNear, biasFar];
    return { biasNear, biasFar };
  }

  function updateCredits() {
    const osm = buildings?.credit() || '';                // OpenStreetMap buildings while drawn (ODbL)
    $('credits').innerHTML = [engine.credits ? engine.credits() : '', osm].filter(Boolean).join(' · ');
  }

  // -------------------------------------------------------------------------
  // Mesh and surfaces
  // -------------------------------------------------------------------------

  /** Whether the mesh is large (LARGE_MESH_CELLS): the bed is then off unless asked for. */
  const largeMesh = () => !!app.mesh && app.mesh.nCells > LARGE_MESH_CELLS;

  async function loadMesh() {
    const nInfo = +(app.info?.n_cells || 0);
    if (nInfo > LARGE_MESH_CELLS) {                      // say so before the long download and build
      log(`Loading a large mesh: ${nInfo.toLocaleString()} cells; the page is busy for a while` +
          (nInfo > HUGE_MESH_CELLS ? ' and needs about 6 GB of memory at 10M cells (a smaller machine may not open it: ' +
                                     'level of detail is not built yet)' : '') +
          '.', 'warn');
    }
    const r = await fetchRetry('/api/mesh');
    if (r.status === 204) { log('Waiting for the mesh…'); return false; }
    if (!r.ok) throw new Error(`/api/mesh: HTTP ${r.status}`);
    const t0 = performance.now();
    const mesh = parseMesh(await r.arrayBuffer());
    if (app.boat) await setBoat(false);
    flow?.reset();                                       // (built on the old mesh and water)
    app.water?.destroy(); app.bed?.destroy();
    app.water = app.bed = null;
    app.cache.clear(); app.cellIds.clear();
    app.mesh = mesh;
    app.centres = cellCentres(mesh);
    app.locator = new CellLocator(mesh);
    app.offset = resolveOffset().value;
    const h0 = (finiteMedian(mesh.base) || 0) + app.offset;
    app.corners = null; app.gslots = null; app.cornerBuf = [null, null]; app.gradBuf = [null, null];
    app.slots = [null, null]; app.slotData = [null, null];
    if (largeMesh()) {
      const mb = surfaceBytes(mesh) / 2 ** 20;
      status.largeMesh = { cells: mesh.nCells, surfaceMB: Math.round(mb) };
      log(`Large mesh: ${mesh.nCells.toLocaleString()} cells. A surface takes about ${(mb / 1024).toFixed(1)} GB ` +
          '(on the GPU, and as much again in the browser while it is built; CesiumJS: each surface shown); ' +
          'the bed is off unless you show it (Layers).', 'warn');
    } else status.largeMesh = null;
    const bedOn = app.bedUser ?? (heightDatum() === 'flat' && !largeMesh());
    app.water = await engine.createSurface(mesh, { role: 'water', h0 });
    app.bed = await engine.createSurface(mesh, { role: 'bed', h0, show: bedOn });     // (CesiumJS: built when first shown)
    for (const t of ['water', 'bed']) {
      s0(t).setStyle({ shade: app.shade[t] });
      if (app.smooth[t]) await setSmooth(t, true, false);
    }
    app.bed.setStyle({ offset: app.offset });
    applyBedStyle();
    app.water.setStyle(biasStyle());
    app.water.setStyle({ offset: app.offset, alpha: +$('opacity').value,
                         minDepth: Math.max(+$('min-depth').value || 0, 0),
                         mode: +$('display-mode').value, exag: +$('exag').value });
    const borders = $('show-borders').checked ? 1 : 0;
    app.water.setStyle({ borders }); app.bed.setStyle({ borders });
    setBed(bedOn, false);
    status.meshCells = mesh.nCells;
    status.meshLoadMs = performance.now() - t0;          // download excluded: decode + surfaces
    if (performance.memory) status.heapMB = Math.round(performance.memory.usedJSHeapSize / 2 ** 20);
    $('stat-cells').textContent = mesh.nCells.toLocaleString();
    applyVar();
    log(`Mesh: ${mesh.nCells.toLocaleString()} cells (${((performance.now() - t0) / 1000).toFixed(1)} s)`);
    const nobed = +(app.info?.no_bed_cells || 0);       // cells without a bed elevation: shown dry (web_replay.jl)
    if (nobed) log(`${nobed.toLocaleString()} cells have no bed elevation (nodata): outside the domain, shown dry. ` +
                   'Runs before 0.20.0 rained on them and they kept it.', 'warn');
    flyHome(0);
    setCalendarCentre();                                 // (the sun and local time: at the domain's centre)
    applyOffset();
    // Let the browser render (and upload the new surfaces) before the next request: a
    // request made at the end of the long task that builds a large mesh's surfaces
    // (seconds) was cancelled by the browser before it was sent (net::ERR_ABORTED; no
    // connection used; 0.8.16) — fetchRetry recovered, a second or so later.
    await new Promise(r => requestAnimationFrame(() => setTimeout(r, 0)));
    return true;
  }

  function flyHome(duration = 1.5) {
    if (!app.mesh) return;
    const h = (finiteMedian(app.mesh.base) || 0) + app.offset;
    engine.flyToBounds(meshBounds(app.mesh), h, duration);
  }

  function setBed(on, user = true) {
    if (user) app.bedUser = on;
    $('show-bed').checked = on;
    $('bed-controls').hidden = !on;
    if (app.bed) app.bed.show = on;
  }

  /** The bed's palette (chosen in its menu, else 'terrain'). */
  function bedPalette() {
    const p = store.get('flooda5.palette.bed');
    return isPalette(p, true) ? p : BED_DEFAULT_PALETTE;
  }

  /** Bed colours: palette, range (auto: 1st–99th percentiles of the elevations, or fixed), opacity. */
  function applyBedStyle() {
    const cmap = bedPalette(), r = app.bedRange;
    if (r.mode !== 'fixed' && app.mesh) {
      let lo = finiteQuantile(app.mesh.elevation, 0.01), hi = finiteQuantile(app.mesh.elevation, 0.99);
      if (!Number.isFinite(lo)) lo = 0;
      if (!(hi > lo)) hi = lo + 1;
      r.min = lo; r.max = hi;
    }
    const alpha = Math.min(Math.max(+$('bed-opacity').value || 1, 0.1), 1);
    app.bed?.setStyle({ colormap: colormapKey(cmap), cmin: r.min, cmax: r.max, alpha });
    $('bed-legend').style.background = cssGradient(cmap);
    $('bed-legend').title = `Bed colour palette: ${colormapLabel(cmap)} (click to change)`;
    const fmt = x => (Math.abs(x) >= 100 ? x.toFixed(0) : x.toFixed(1));
    $('bed-min').textContent = fmt(r.min); $('bed-max').textContent = fmt(r.max);
    $('bed-opacity-val').textContent = alpha.toFixed(2);
    status.bed = { palette: cmap, min: r.min, max: r.max, alpha, mode: r.mode };
  }

  // -------------------------------------------------------------------------
  // Vertical offset
  // -------------------------------------------------------------------------

  // Each basemap has its own offset: their heights need not share a datum
  // (Google tiles and Cesium World Terrain are ellipsoidal, Terrarium is above
  // mean sea level, a flat map is at height 0). The offset used is, in order:
  //   1. --offset (the server's vertical_offset), for an ellipsoidal basemap;
  //   2. the one saved in this browser for this basemap and place (set by
  //      hand or estimated earlier);
  //   3. a flat basemap: the lowest bed (2nd percentile) put at the map;
  //   4. otherwise estimated from the basemap's heights, now (then saved).

  function heightDatum(name = app.basemap) {
    return engine.heightDatum ? engine.heightDatum(name) : (name === 'osm' || name === 'none' ? 'flat' : 'ellipsoid');
  }

  function offsetKey(name = app.basemap) {
    const m = app.mesh;
    // per height source (0.9.5): imagery over the same terrain shares the offset
    const src = name ? heightSource(name, id => engine.builtinDatum(id)) : '';
    return `flooda5.offset.${src}.${m.originLon.toFixed(4)},${m.originLat.toFixed(4)}`;
  }

  function flatOffset() {
    const z = finiteQuantile(app.mesh.elevation, 0.02);
    return Number.isFinite(z) ? -Math.round(z * 10) / 10 : 0;
  }

  /** The offset for the current basemap: {value, source, estimate}. */
  function resolveOffset() {
    const datum = heightDatum();
    const cli = app.cfg.vertical_offset;
    if (datum === 'ellipsoid' && cli !== undefined && cli !== null && Number.isFinite(+cli)) {
      return { value: +cli, source: 'from the command line (--offset)', estimate: false };
    }
    const saved = store.get(offsetKey());
    // (a saved value beyond any geoid height came from a coarse view before 0.8.15: estimated again)
    if (saved !== null && saved !== '' && Number.isFinite(+saved) && Math.abs(+saved) <= MAX_OFFSET) {
      return { value: +saved, source: 'saved in this browser', estimate: false };
    }
    if (datum === 'flat') return { value: flatOffset(), source: 'flat basemap: lowest bed at the map', estimate: false };
    return { value: 0, source: 'estimating…', estimate: true };
  }

  /** Apply the current basemap's offset; estimate it if there is none yet. */
  function applyOffset() {
    const r = resolveOffset();
    setOffset(r.value, { save: false, source: r.source });
    if (r.estimate) calibrateOffset({ auto: true });
  }

  function setOffset(v, { save = true, source = 'set by hand' } = {}) {
    if (!Number.isFinite(v)) return;
    if (source === 'set by hand') {                     // an estimate running now is superseded
      app.offsetJob = (app.offsetJob ?? 0) + 1;
      $('calibrate').disabled = false; $('calibrate-view').disabled = false;
    }
    app.offset = v; status.offset = v; status.offsetSource = source;
    $('offset').value = Math.round(v * 100) / 100;
    $('offset-source').textContent = `Now: ${source}.`;
    app.water?.setStyle({ offset: v });
    app.bed?.setStyle({ offset: v });
    if (save && app.mesh) store.set(offsetKey(), String(v));
  }

  /**
   * Estimate the offset: basemap height − cell elevation at sample cells (on a
   * flat basemap: the lowest bed at the map). The result is used and saved
   * for this basemap unless the basemap changed meanwhile.
   */
  /** Up to maxN cells whose centres are on screen, spread over the view (the camera as it is). */
  function cellsInView(maxN = 300) {
    const m = app.mesh, n = m.nCells, r = engine.canvas.getBoundingClientRect(), W = r.width, H = r.height;
    const z = i => (Number.isFinite(m.elevation[i]) ? m.elevation[i] : 0) + app.offset;
    // a lon/lat box from the screen's edges, when they all show the ground (else every cell)
    const probes = [[0, 0], [W / 2, 0], [W, 0], [0, H / 2], [W / 2, H / 2], [W, H / 2], [0, H], [W / 2, H], [W, H]]
      .map(([x, y]) => { try { return engine.pickLonLat(x, y); } catch { return null; } });
    let inBox = () => true;
    if (probes.every(p => p && Number.isFinite(p.lon) && Number.isFinite(p.lat))) {
      const lons = probes.map(p => p.lon), lats = probes.map(p => p.lat);
      const pad = 0.1 * Math.max(Math.max(...lons) - Math.min(...lons), Math.max(...lats) - Math.min(...lats));
      const w = Math.min(...lons) - pad, e = Math.max(...lons) + pad, s = Math.min(...lats) - pad, nn = Math.max(...lats) + pad;
      inBox = i => { const lo = app.centres.lon[i], la = app.centres.lat[i]; return lo >= w && lo <= e && la >= s && la <= nn; };
    }
    const cand = [];
    for (let i = 0; i < n; i++) if (Number.isFinite(m.elevation[i]) && inBox(i)) cand.push(i);
    const step = Math.max(1, Math.floor(cand.length / 40000)), seen = [];
    for (let k = 0; k < cand.length; k += step) {
      const i = cand[k];
      let q = null;
      try { q = engine.project(app.centres.lon[i], app.centres.lat[i], z(i)); } catch { q = null; }
      if (q && q.x >= 0 && q.x <= W && q.y >= 0 && q.y <= H) seen.push(i);
    }
    const take = Math.max(1, seen.length / maxN), out = [];
    for (let k = 0; k < seen.length && out.length < maxN; k += take) out.push(seen[Math.floor(k)]);
    return out;
  }

  /**
   * Estimate the offset (see above). view: from the cells on screen and the
   * basemap's tiles as loaded for this view (the camera does not move); else
   * from about 300 cells over the whole mesh. The samples and their
   * diagnostics (offset.js) are kept for "Samples CSV" and status.calibration.
   */
  async function calibrateOffset({ auto = false, view = false } = {}) {
    if (!app.mesh) return null;
    const basemap = app.basemap, job = ++app.offsetJob;
    if (heightDatum(basemap) === 'flat') {
      setOffset(flatOffset(), { source: 'flat basemap: lowest bed at the map' });
      return null;
    }
    const m = app.mesh, n = m.nCells;
    let cells = [];
    // a local 3D tileset covers part of the mesh: the cells under it only
    const bb = !view && engine.basemapBounds ? await engine.basemapBounds() : null;
    if (app.basemap !== basemap || job !== app.offsetJob) return null;
    if (view) cells = cellsInView(300);
    else if (bb) {
      const inside = [], { lon, lat } = app.centres;
      for (let i = 0; i < n; i++) {
        if (lon[i] >= bb[0] && lon[i] <= bb[2] && lat[i] >= bb[1] && lat[i] <= bb[3] && Number.isFinite(m.elevation[i])) inside.push(i);
      }
      for (let k = 0, step = Math.max(1, Math.floor(inside.length / 300)); k < inside.length; k += step) cells.push(inside[k]);
    } else for (let i = 0, step = Math.max(1, Math.floor(n / 300)); i < n; i += step) if (Number.isFinite(m.elevation[i])) cells.push(i);
    if ((view || bb) && cells.length < 10) {
      log(view ? `Too few cells in view (${cells.length}) to estimate the offset: show more of the mesh.`
               : `Too few cells under the 3D tileset (${cells.length}) to estimate the offset: it hardly covers the mesh.`, 'warn');
      if (auto && !view) setOffset(app.offset, { save: false, source: 'not estimated (the tileset is outside the mesh)' });
      return null;
    }
    const scope = view ? ' in view' : bb ? ' under the 3D tileset' : '';
    const pts = cells.map(i => ({ lon: app.centres.lon[i], lat: app.centres.lat[i] }));
    $('calibrate').disabled = true; $('calibrate-view').disabled = true;
    log(`Estimating the vertical offset from ${cells.length} cells${scope}…`);
    try {
      const h = await engine.sampleBasemapHeights(pts, [app.water, app.bed].filter(Boolean), { view });
      if (app.basemap !== basemap || job !== app.offsetJob) return null;     // superseded
      const samples = cells.map((i, k) => ({ cell: i, lon: pts[k].lon, lat: pts[k].lat, bed: m.elevation[i], h: h[k],
                                             detail: h.detail ? h.detail[k] : NaN }));
      const d = [];
      for (let k = 0; k < cells.length; k++) if (Number.isFinite(h[k])) d.push(h[k] - m.elevation[cells[k]]);
      if (d.length < 10) {
        log(`Too few basemap heights (${d.length}) to estimate the offset.`, 'warn');
        if (auto) setOffset(app.offset, { save: false, source: 'not estimated (no basemap heights): Estimate to retry' });
        return null;
      }
      // Buildings and trees only raise photogrammetry above the bare-earth DEM:
      // a lower quantile is a better ground estimate than the median.
      // (a tileset's bare-earth layer alone, h.layer = 'terrain': the median)
      const q = engine.photoreal(basemap) && h.layer !== 'terrain' ? 0.3 : 0.5;
      // on 3D tiles, the finest ones hit (coarse tiles sag or bulge by metres)
      const fine = finestSamples(samples);
      const est = finiteQuantile(fine.samples.map(s => s.h - s.bed), q);
      const onFine = (h.layer ? ` (its ${h.layer} layer)` : '') +
                     (Number.isFinite(fine.maxDetail) ? `, on tiles ≤ ${fine.maxDetail} m: ${fine.samples.length} of them` : '');
      const dg = offsetDiagnostics(samples, { q });
      status.calibration = { n: d.length, of: cells.length, q, estimate: est, maxDetail: fine.maxDetail, nFine: fine.samples.length,
                             p10: finiteQuantile(d, 0.1),
                             p50: finiteQuantile(d, 0.5), p90: finiteQuantile(d, 0.9),
                             view, cameraHeight: h.cameraHeight ?? null, diagnostics: dg };
      app.offsetSamples = { samples, meta: { basemap, scope: view ? 'cells in view' : bb ? 'cells under the 3D tileset' : 'whole mesh',
                                             camera_height_m: Number.isFinite(h.cameraHeight) ? h.cameraHeight.toFixed(0) : 'unknown',
                                             quantile: q, estimate_m: est.toFixed(2), layer: h.layer ?? 'all',
                                             estimate_tiles: Number.isFinite(fine.maxDetail) ? `geometric error ≤ ${fine.maxDetail} m` : 'all' } };
      $('offset-csv').disabled = false;
      log(`Offset ≈ ${est.toFixed(2)} m from ${d.length} cells${scope}${onFine} ` +
          `(basemap − bed: p10 ${status.calibration.p10.toFixed(1)}, p50 ${status.calibration.p50.toFixed(1)}, ` +
          `p90 ${status.calibration.p90.toFixed(1)} m` +
          (Number.isFinite(h.cameraHeight) ? `; tiles as loaded from ${(h.cameraHeight / 1000).toFixed(1)} km up)` : ')'));
      for (const line of diagnosticsLines(dg)) log(line);
      // A geoid height is between about −107 and +86 m: anything else came from tiles too
      // coarse for the domain (the view far away, e.g. from space) — not saved
      if (!(Math.abs(est) <= MAX_OFFSET)) {
        log(`Offset estimate ${est.toFixed(0)} m is not a plausible geoid height (|offset| ≤ ${MAX_OFFSET} m): ` +
            'the basemap is too coarse at this view — zoom in to the domain and press Estimate.', 'warn');
        status.calibration.rejected = true;
        if (auto) setOffset(app.offset, { save: false, source: 'not estimated (view too far): zoom in and Estimate' });
        return null;
      }
      setOffset(Math.round(est * 10) / 10,
                { source: `estimated from the basemap (${d.length} cells${scope})` });
      return status.calibration;
    } catch (e) {
      log(`Offset estimate failed: ${e.message || e}`, 'err');
      return null;
    } finally {
      if (job === app.offsetJob) { $('calibrate').disabled = false; $('calibrate-view').disabled = false; }
    }
  }

  /** The last estimate's samples as a CSV download. */
  function saveOffsetSamples() {
    const s = app.offsetSamples;
    if (!s) return;
    const blob = new Blob([samplesCsv(s.samples, s.meta)], { type: 'text/csv' });
    const a = document.createElement('a');
    a.href = URL.createObjectURL(blob);
    a.download = `flooda5-offset-samples-${s.meta.basemap}.csv`.replace(/[^\w.+-]/g, '_');
    a.click();
    setTimeout(() => URL.revokeObjectURL(a.href), 1000);
  }

  // -------------------------------------------------------------------------
  // Frames
  // -------------------------------------------------------------------------

  async function refreshFrames() {
    const r = await fetchJson('/api/frames');
    app.frames.set(r.frames);
    app.complete = r.complete; status.complete = r.complete;
    status.frames = app.frames.length;
    updateTimeline();
    refreshStatus();
    refreshRanges();
    if (!app.mesh || app.frames.length === 0) return;
    if (app.live) return showFrame(app.frames.length - 1);
    // keep the shown frame; a replay (or a finished run) opens at the start
    const keep = app.current >= 0 ? app.frames.indexOfId(status.shownFrame) : -1;
    const n = app.frames.length;
    return showFrame(keep >= 0 ? keep : app.target >= 0 ? Math.min(app.target, n - 1) : 0);
  }

  /** Show frame index i (latest request wins while a render is in flight). */
  function showFrame(i) {
    if (i < 0 || i >= app.frames.length) return Promise.resolve();
    app.target = i;
    app.render.next = i;
    if (app.render.busy) return app.render.promise;
    app.render.busy = true;
    app.render.promise = (async () => {
      try {
        while (app.render.next !== null) {
          const k = app.render.next; app.render.next = null;
          await renderFrame(k);
        }
      } catch (e) {
        log(`Render failed: ${e.message || e}`, 'err');
      } finally {
        app.render.busy = false;
      }
    })();
    return app.render.promise;
  }

  /** The values the surface is coloured by: class indices when classed. */
  function colorValues(raw) {
    if (!raw || !classedNow()) return raw;
    const b = breaksOf(VARS[app.varName].classes);
    if (!app.classBuf || app.classBuf.length !== raw.length) app.classBuf = new Float32Array(raw.length);
    return classify(raw, b, app.classBuf);
  }

  async function renderFrame(i) {
    const f = app.frames.at(i);
    if (!f || !app.water) return;
    const v = VARS[app.varName];
    const t0 = performance.now();
    if (v.kind === 'stat') return renderStat(i, t0);
    if (v.kind === 'static') return renderInput(i, t0);
    const gen = ++app.slotGen;                               // (a pair being loaded for playback is dropped)
    const { depth, cv } = await frameData(f, v);
    if (app.frames.at(i)?.id !== f.id) {
      // live frames are dropped (memory budget) and the list renumbered while
      // one loads ("reindex"): find it again, or show the newest instead
      const j = app.frames.indexOfId(f.id);
      if (j < 0) {
        if (app.live && app.frames.length && app.render.next === null) app.render.next = app.frames.length - 1;
        return;
      }
      i = j;
    }
    if (!depth) { log(`Frame ${f.id} has no water depth`, 'warn'); return; }
    if (VARS[app.varName] !== v) return;                     // the variable changed meanwhile
    writeSlot(i, f, depth, cv, gen);
    app.slots[1 - slotOf(i)] = null;
    app.water.setBlend(slotOf(i));                           // this frame exactly
    app.interp.i0 = -1; app.interp.w = 0; app.interp.t = null;
    status.renders++; status.lastRenderMs = performance.now() - t0;
    if (app.playing) app.pacer.ready(status.lastRenderMs);
    frameShown(i);
    if (app.playing) prefetch(i + 1);
  }

  /** Frame f's depths and colour values (classed depth: coloured by its classes). */
  async function frameData(f, v = VARS[app.varName]) {
    const [depth, cv0] = await Promise.all([
      getVar(f.id, 'water_depth'),
      v.cmode === COLOR_MODE.texture ? getVar(f.id, v.source) : Promise.resolve(null),
    ]);
    return { depth, cv: cv0 ?? (classedNow() && depth ? depth : null) };
  }

  /** frameData from the cache only (null if not all there). */
  function cachedFrameData(f, v = VARS[app.varName]) {
    const depth = app.cache.get(varKey(f.id, 'water_depth'));
    if (!depth) return null;
    const cv0 = v.cmode === COLOR_MODE.texture ? app.cache.get(varKey(f.id, v.source)) : null;
    if (v.cmode === COLOR_MODE.texture && !cv0) return null;
    return { depth, cv: cv0 ?? (classedNow() ? depth : null) };
  }

  const slotKey = (f, gen) => `${f.id}|${gen}`;

  /**
   * Frame i's data into its texture slot (i mod 2): depths and colour values,
   * and for the smooth surface its corner values and slopes (0.9.2: the
   * slopes only while it is shaded).
   */
  function writeSlot(i, f, depth, cv, gen) {
    const s = slotOf(i), shown = cv ? colorValues(cv) : null;
    app.water.setDepth(depth, s);
    if (shown) app.water.setColorValues(shown, s);
    if (app.smooth.water && app.corners) {
      const t0 = performance.now(), md = minDepth();
      const p = cornerValues(app.corners, depth, app.mesh.base, app.mesh.elevation, shown, md, app.cornerBuf[s]);
      app.cornerBuf[s] = p.data;
      app.water.setCornerValues(p, s);
      if (app.shade.water === SHADE.smooth) {
        const g = surfaceGradients(app.mesh, app.corners, gradSlots(), p.data, depth, app.mesh.base,
                                   app.mesh.elevation, md, app.gradBuf[s]);
        app.gradBuf[s] = g.data;
        app.water.setGradients(g, s);
      }
      status.smoothFrameMs = Math.round((performance.now() - t0) * 10) / 10;   // (CPU: corner means, slopes, upload)
    }
    app.slots[s] = slotKey(f, gen);
    app.slotData[s] = { i, depth, cv };
  }

  /** The bookkeeping when frame i becomes the one shown (or, playing smoothly, the earlier of the two). */
  function frameShown(i) {
    const d = app.slotData[slotOf(i)], f = app.frames.at(i);
    app.depth = d.depth; app.cvals = d.cv;
    app.current = i;
    status.shownFrame = f.id;
    updateRange();
    updateStats();
    updateTimeline();
    app.plot.chart?.setCursor(f.t);
  }

  const minDepth = () => Math.max(+$('min-depth').value || 0, 0);

  /**
   * A statistic over the run: the surface at each cell's maximum depth (cells
   * without a value, e.g. never flooded, are left out), coloured by the
   * statistic. Frame index i is kept for when a frame variable is chosen again.
   */
  async function renderStat(i, t0) {
    const v = VARS[app.varName];
    const [hmax, cv] = await Promise.all([getStat('max_water_depth'), getStat(v.source)]);
    if (VARS[app.varName] !== v) return;
    if (!hmax || !cv) { log(`${v.label} is not available for this run`, 'warn'); return; }
    const depth = new Float32Array(hmax.length);
    for (let k = 0; k < depth.length; k++) depth[k] = Number.isFinite(cv[k]) ? hmax[k] : 0;
    showTimeless(i, t0, v, depth, cv);
  }

  /**
   * A static layer (an input such as Manning's n): every cell with a value,
   * drawn just above the bed (`inputDepth`), coloured by it. Frame index i is
   * kept for when a frame variable is chosen again.
   */
  async function renderInput(i, t0) {
    const v = VARS[app.varName];
    const cv = await getStatic(v.source);
    if (VARS[app.varName] !== v) return;
    if (!cv) { log(`${v.label} is not available for this run`, 'warn'); return; }
    showTimeless(i, t0, v, inputDepth(cv), cv);
  }

  /**
   * The depths that draw a static layer's cells (those with a value) just
   * above the bed: the wet threshold + 5 cm over the cell's elevation (with
   * SGS the depth datum is below it), so that no cell is left out as dry; in
   * the exaggerated display that much above the bed.
   */
  function inputDepth(cv) {
    const m = app.mesh, lift = minDepth() + 0.05, exag = +$('display-mode').value === 1;
    const d = new Float32Array(cv.length);
    for (let k = 0; k < d.length; k++) {
      if (!Number.isFinite(cv[k])) continue;
      const above = exag ? 0 : m.elevation[k] - m.base[k];
      d[k] = (above > 0 ? above : 0) + lift;
    }
    return d;
  }

  /** A layer without time (statistic or static layer) on the surface: `depth` and colour values `cv`. */
  function showTimeless(i, t0, v, depth, cv) {
    writeSlot(0, { id: 'static' }, depth, cv, ++app.slotGen);
    app.slots = [null, null];
    app.water.setBlend(0);
    app.interp.i0 = -1; app.interp.t = null;
    app.depth = depth; app.cvals = cv;
    if (i >= 0) app.current = i;
    status.shownFrame = null; status.static = v.source; status.renders++;
    status.lastRenderMs = performance.now() - t0;
    updateRange();
    updateStats();
    updateTimeline();
  }

  // -------------------------------------------------------------------------
  // Smooth surface (0.8.14): the cells joined at their corners
  // -------------------------------------------------------------------------

  /** The mesh's shared corners (geometry.js cornerIndex), found when first needed. */
  function corners() {
    if (!app.corners && app.mesh) {
      const t0 = performance.now();
      app.corners = cornerIndex(app.mesh);
      const ms = Math.round(performance.now() - t0);
      status.smoothCorners = { n: app.corners.nCorners, ms };
      log(`Smooth surface: ${app.corners.nCorners.toLocaleString()} corners (${ms} ms)`);
    }
    return app.corners;
  }

  /** The smooth surface's slope slots (geometry.js gradientSlots), with the corners. */
  function gradSlots() {
    if (!app.gslots && corners()) app.gslots = gradientSlots(app.mesh, app.corners);
    return app.gslots;
  }

  const s0 = target => (target === 'bed' ? app.bed : app.water);

  /** The bed's smooth surface: its corner values and (shaded) slopes; they do not change. */
  function bedCorners() {
    const ci = corners();
    if (!ci || !app.bed) return;
    const p = bedCornerValues(ci, app.mesh.elevation, app.mesh.base);
    app.bed.setCornerValues(p);
    if (app.shade.bed === SHADE.smooth) {
      app.bed.setGradients(surfaceGradients(app.mesh, ci, gradSlots(), p.data, null, app.mesh.base, app.mesh.elevation, 0));
    }
  }

  /**
   * Shading of the smooth surface of 'water' or 'bed' (0.9.2): SHADE.smooth
   * (slopes at the vertices), SHADE.facets (each triangle's own: the 0.8.14
   * shading, for comparison) or SHADE.off; remembered in the browser.
   */
  function setShade(target, mode, save = true) {
    mode = [SHADE.off, SHADE.smooth, SHADE.facets].includes(+mode) ? +mode : (mode ? SHADE.smooth : SHADE.off);
    const was = app.shade[target];
    app.shade[target] = mode;
    if (save) store.set(`flooda5.shade.${target}`, String(mode));
    $(`shade-${target}`).checked = mode !== SHADE.off;
    status.shade = { ...app.shade };
    const s = s0(target);
    if (!s) return;
    s.setStyle({ shade: mode });
    if (mode === SHADE.smooth && was !== SHADE.smooth && app.smooth[target]) {
      if (target === 'bed') bedCorners(); else rerender();          // (the slopes are computed while shaded only)
    }
  }

  /** Smooth surface on or off for 'water' or 'bed' (remembered in the browser). */
  async function setSmooth(target, on, save = true) {
    on = !!on;
    app.smooth[target] = on;
    if (save) store.set(`flooda5.smooth.${target}`, on ? '1' : '0');
    $(`smooth-${target}`).checked = on;
    $(`shade-${target}`).disabled = !on;
    status.smooth = { ...app.smooth };
    const s = s0(target);
    if (!s) return;
    if (on) {
      const ci = corners();
      if (!ci) return;
      await s.setCorners(ci);
      if (target === 'bed') bedCorners(); else rerender();
    }
    s.setStyle({ smooth: on ? 1 : 0 });
  }

  function prefetch(i) {
    const f = app.frames.at(i);
    if (f && cachedFrameData(f)) return;
    if (!f || isTimeless(app.varName)) return;
    getVar(f.id, 'water_depth').catch(() => {});
    const v = VARS[app.varName];
    if (v.cmode === COLOR_MODE.texture) getVar(f.id, v.source).catch(() => {});
  }

  // -------------------------------------------------------------------------
  // Variable, colour range, statistics
  // -------------------------------------------------------------------------

  function availableVars() {
    const i = app.info || {};
    const have = new Set([...(i.vars || []), ...(i.derived || []), ...(i.stats || []), ...(i.static || [])]);
    const known = (i.vars || []).length > 0;
    return Object.keys(VARS).filter(k => (VARS[k].kind === 'frame' && !known) || have.has(VARS[k].source));
  }

  function populateVars() {
    const sel = $('var'), cur = sel.value || app.varName;
    const avail = availableVars();
    sel.innerHTML = '';
    for (const [group, title] of VAR_GROUPS) {
      const ks = avail.filter(k => groupOf(VARS[k]) === group);
      if (!ks.length) continue;
      const g = document.createElement('optgroup');
      g.label = title;
      for (const k of ks) {
        const o = document.createElement('option');
        o.value = k; o.textContent = `${VARS[k].label}${VARS[k].unit && !VARS[k].time ? ` (${VARS[k].unit})` : ''}`;
        g.appendChild(o);
      }
      sel.appendChild(g);
    }
    sel.value = avail.includes(cur) ? cur : 'depth';
    app.varName = sel.value;
    updateParams();
  }

  /**
   * Show only the parameters the layer shown uses (and the plot's variable,
   * while the plot is open): land use for the hazard rating, the person for
   * the hazard degree, the flooded threshold for first flooding and duration.
   */
  function updateParams() {
    const names = [app.varName];
    if (!$('plot').hidden) names.push(plotVar());
    const want = new Set(names.flatMap(n => VAR_PARAMS[n] || []));
    for (const g of ['landuse', 'person', 'flood']) $(`hz-g-${g}`).hidden = !want.has(g);
    $('hazard-section').hidden = want.size === 0;
    setFoldStatus($('var-status'), $('var').selectedOptions[0]?.textContent || VARS[app.varName]?.label);
    $('hz-for').textContent = want.size ? `· ${[...new Set(names.filter(n => VAR_PARAMS[n]))].map(n => VARS[n].label).join(', ')}` : '';
    status.params = [...want];
  }

  // -------------------------------------------------------------------------
  // Classes and hazard parameters
  // -------------------------------------------------------------------------

  /** Whether the variable shown is drawn in classes. */
  function classedNow(name = app.varName) {
    const v = VARS[name];
    if (!v?.classes) return false;
    if (v.classedOnly) return true;
    const s = store.get(`flooda5.classed.${name}`);
    return s === null ? !!v.classedDefault : s === '1';
  }

  /** The breaks of class set `set` (the user's, else its defaults). */
  function breaksOf(set) {
    const cs = CLASS_SETS[set];
    if (!cs.editable) return cs.breaks;
    return parseBreaks(store.get(`flooda5.breaks.${set}`)) || cs.breaks;
  }

  /** Classed legend: one swatch and label per class. */
  function renderClassLegend() {
    const v = VARS[app.varName], on = classedNow();
    $('legend-classes').hidden = !on;
    $('class-row').hidden = !v.classes || !!v.classedOnly;
    $('show-classes').checked = on;
    const editable = on && CLASS_SETS[v.classes].editable;
    $('breaks-row').hidden = !editable;
    if (!on) return;
    const b = breaksOf(v.classes), labels = classLabels(v.classes, b), k = b.length + 1;
    const cols = classColors(CLASS_SETS[v.classes].ramp, k);
    const el = $('legend-classes');
    el.innerHTML = '';
    for (let i = k - 1; i >= 0; i--) {             // highest class first
      const row = document.createElement('div');
      row.className = 'class';
      const sw = document.createElement('span'); sw.className = 'swatch';
      sw.style.background = `rgb(${cols[i].join(',')})`;
      const lab = document.createElement('span'); lab.textContent = labels[i];
      row.append(sw, lab);
      el.appendChild(row);
    }
    if (editable && document.activeElement !== $('breaks')) $('breaks').value = b.join(', ');
  }

  function setClassed(on) {
    const v = VARS[app.varName];
    if (!v.classes || v.classedOnly) return;
    store.set(`flooda5.classed.${app.varName}`, on ? '1' : '0');
    applyVar();
    rerender();
  }

  function setBreaks(text) {
    const v = VARS[app.varName];
    if (!v.classes || !CLASS_SETS[v.classes].editable) return false;
    const b = text === null ? CLASS_SETS[v.classes].breaks : parseBreaks(text);
    if (!b) { log(`Breaks "${text}": give increasing numbers, e.g. 0.75, 1.25, 2`, 'warn'); return false; }
    store.set(`flooda5.breaks.${v.classes}`, b.join(', '));
    $('breaks').value = b.join(', ');
    applyVar();
    rerender();
    return true;
  }

  /** Show the shown frame (or statistic) again, e.g. after a style or parameter change. */
  function rerender() {
    if (app.current >= 0 || isTimeless(app.varName)) showFrame(Math.max(app.current, 0));
  }

  function populateHazard() {
    const lu = $('hz-landuse');
    lu.innerHTML = LAND_USES.map(([k, l]) => `<option value="${k}">${l}</option>`).join('');
    $('hz-person').innerHTML = [...Object.entries(PERSON_PRESETS).map(([k, p]) => `<option value="${k}">${p.label}</option>`),
                                '<option value="custom">your own</option>'].join('');
    showHazard();
  }

  function showHazard() {
    const h = app.hazard;
    $('hz-landuse').value = h.landuse; $('hz-person').value = h.person;
    for (const k of ['mass', 'height', 'theta', 'alpha', 'beta', 'flood_depth']) $(`hz-${k}`).value = String(h[k]);
    $('hz-mass').disabled = $('hz-height').disabled = h.person !== 'custom';
    status.hazard = { ...h };
  }

  /** Set hazard parameters (a partial object), save them and redraw what depends on them. */
  function setHazard(p) {
    const next = normalizeHazard({ ...app.hazard, ...p });
    if (JSON.stringify(next) === JSON.stringify(app.hazard)) { showHazard(); return; }
    app.hazard = next;
    store.set('flooda5.hazard', JSON.stringify(next));
    showHazard();
    log(`Hazard parameters: ${describeHazard(next)}`);
    app.stats.clear();
    if (['derived', 'stat'].includes(VARS[app.varName].kind)) { refreshRanges(true); rerender(); }
    else app.runRanges && refreshRanges(true);
    if (app.plot.series.length && VARS[plotVar()]?.kind === 'derived') reloadSeries();
  }

  /** The palette of variable `name` (chosen in the palette menu, else its default). */
  function paletteOf(name = app.varName) {
    const p = store.get(`flooda5.palette.${name}`);
    return isPalette(p) ? p : VARS[name].colormap;
  }

  function applyVar() {
    const v = VARS[app.varName], classed = classedNow();
    const cmap = classed ? classedName(v.classes, breaksOf(v.classes).length + 1) : paletteOf();
    $('legend-bar').style.background = cssGradient(cmap);
    $('legend-bar').title = classed ? `Classes: ${CLASS_SETS[v.classes].title}`
                                    : `Colour palette: ${colormapLabel(cmap)} (click to change)`;
    $('legend-bar').disabled = classed;
    $('legend-unit').textContent = v.time ? 'time' : v.unit;
    $('legend-labels').hidden = classed;
    $('range-row').hidden = classed;
    $('range-fixed').hidden = classed || app.range.mode !== 'fixed';
    app.water?.setStyle({ cmode: classed ? COLOR_MODE.texture : v.cmode, colormap: colormapKey(cmap),
                          blend: classed ? 0 : 1 });       // (blended class numbers would be classes of their own)
    status.palette = cmap; status.classed = classed;
    if (!isTimeless(app.varName)) status.static = null;
    renderClassLegend();
    updateParams();
    updateTimeline();
    flow?.refresh();                                     // (statistics: no flow)
  }

  function setPalette(name) {
    if (!isPalette(name) || classedNow()) return;
    store.set(`flooda5.palette.${app.varName}`, name);
    applyVar();
    closePaletteMenu();
  }

  function setBedPalette(name) {
    if (!isPalette(name, true)) return;
    store.set('flooda5.palette.bed', name);
    applyBedStyle();
    closePaletteMenu('bed');
  }

  const MENUS = {
    water: { menu: 'palette-menu', button: 'legend-bar' },
    bed: { menu: 'bed-palette-menu', button: 'bed-legend' },
  };

  function openPaletteMenu(target = 'water') {
    const bed = target === 'bed', ids = MENUS[target];
    const menu = $(ids.menu), cur = bed ? bedPalette() : paletteOf();
    const dflt = bed ? BED_DEFAULT_PALETTE : VARS[app.varName].colormap;
    fillPaletteMenu(menu, {
      bed, current: cur, dflt,
      onPick: name => (bed ? setBedPalette(name) : setPalette(name)),
      onEdit: () => { closePaletteMenu(target); openPaletteEditor({ target, current: cur }); },
    });
    menu.hidden = false;
    $(ids.button).setAttribute('aria-expanded', 'true');
    menu.querySelector('[aria-selected="true"]')?.focus();
  }

  function closePaletteMenu(target = 'water') {
    const ids = MENUS[target];
    $(ids.menu).hidden = true;
    $(ids.button).setAttribute('aria-expanded', 'false');
  }

  // -------------------------------------------------------------------------
  // Panel tabs: Layers, Run, About
  // -------------------------------------------------------------------------

  const TABS = ['layers', 'run', 'about'];

  async function showTab(name) {
    if (!TABS.includes(name)) return;
    app.tab = name; status.tab = name;
    for (const t of TABS) {
      $(`tab-${t}`).hidden = t !== name;
      $(`tab-btn-${t}`).setAttribute('aria-selected', String(t === name));
    }
    $('panel').classList.toggle('wide', name !== 'layers');
    try {
      if (name === 'run') {
        const rec = await fetchJson('/api/run');
        app.run = rec; status.run = rec;
        setPane('tab-run', renderRun(rec, runDates(), inputRows()));
      } else if (name === 'about') {
        app.about ??= await fetchJson('/api/about');
        setPane('tab-about', renderAbout(app.about, { engine: engine.name }));
      }
    } catch (e) {
      $(`tab-${name}`).innerHTML = '<p class="muted">Not available from this server.</p>';
      log(`${name}: ${e.message || e}`, 'warn');
    }
  }

  /** Draw a Run or About tab (`id`) from `html`, its sections opened or closed as kept in this browser. */
  function setPane(id, html) {
    const el = $(id);
    el.innerHTML = html;
    restoreFolds(el, store);
  }

  /** The Run tab's inputs summary (inputs.js inputsSummary; [] before /api/inputs answered). */
  function inputRows() {
    if (!inputs?.inp) return [];
    const [t0, t1] = inputs.range();
    return inputsSummary(inputs.inp, { t0, t1 });
  }

  async function copyArgv() {
    const text = `julia FloodModel.jl ${shellLine(app.run?.argv)}`;
    try {
      await navigator.clipboard.writeText(text);
      log('Command line copied.');
    } catch {
      log('Could not copy (clipboard not available): select the text instead.', 'warn');
    }
  }

  function sampleWet(fn) {
    const d = app.depth, n = d.length, out = [], step = Math.max(1, Math.floor(n / 60000));
    const th = +$('min-depth').value || 0;
    for (let i = 0; i < n; i += step) if (d[i] >= th) { const x = fn(i); if (Number.isFinite(x)) out.push(x); }
    return out;
  }

  /**
   * The run's colour ranges (2nd–98th percentiles over wet cells and frames,
   * /api/ranges). A finished run's are fetched once; a live run's are
   * refreshed at most every 10 s as frames arrive.
   */
  async function refreshRanges(force = false) {
    const now = performance.now();
    if (!force && app.runRanges?.complete) return;
    if (!force && now - app.rangesAt < 10000) return;
    app.rangesAt = now;
    try {
      const th = Math.max(+$('min-depth').value || 0, 0);
      const r = await fetchJson(`/api/ranges?wet=${th}&${hazardQuery(app.hazard)}`);
      app.runRanges = r; status.ranges = r;
      if (app.range.mode === 'run') updateRange();
    } catch (e) {
      app.runRanges = null;                     // (an older server: frame ranges instead)
    }
  }

  function updateRange() {
    const v = VARS[app.varName];
    if (classedNow()) {                     // class indices 0 … k−1
      const k = breaksOf(v.classes).length + 1;
      app.water?.setStyle({ cmin: -0.5, cmax: k - 0.5 });
      return;
    }
    let lo, hi;
    const run = v.stat ? app.runRanges?.vars?.[v.stat] : null;    // (a statistic: its own map is the run)
    if (v.fixed) [lo, hi] = v.fixed;
    else if (app.range.mode === 'fixed') { lo = app.range.min; hi = app.range.max; }
    else if (app.range.mode === 'run' && run && Number.isFinite(run.p02) && Number.isFinite(run.p98)) {
      lo = run.p02; hi = run.p98;
      if (!(hi > lo)) [lo, hi] = v.kind === 'static' ? aroundValue(lo) : [lo, lo + (app.varName === 'level' ? 1 : 0.1)];
      app.range.min = lo; app.range.max = hi;
    } else if (app.depth) {
      const base = app.mesh.base, d = app.depth, cv = app.cvals;
      const vals = app.varName === 'level' ? sampleWet(i => base[i] + d[i])
                 : app.varName === 'depth' ? sampleWet(i => d[i])
                 : cv ? sampleWet(i => cv[i]) : [];
      if (vals.length) {
        lo = app.varName === 'level' || v.time || v.kind === 'static' ? finiteQuantile(vals, 0.01) : 0;
        hi = finiteQuantile(vals, 0.99);
      } else { lo = 0; hi = 1; }
      if (!(hi > lo)) {
        [lo, hi] = v.kind === 'static' ? aroundValue(lo) : [lo, lo + (app.varName === 'level' ? 1 : v.time ? 60 : 0.1)];
      }
      app.range.min = lo; app.range.max = hi;
    } else return;
    app.water.setStyle({ cmin: lo, cmax: hi });
    const fmt = v.time ? formatTime : v.kind === 'static' ? fmtSig
      : x => (Math.abs(x) >= 100 ? x.toFixed(0) : Math.abs(x) >= 10 ? x.toFixed(1) : x.toFixed(2));
    $('legend-min').textContent = fmt(lo);
    $('legend-max').textContent = fmt(hi);
  }

  function updateStats() {
    const d = app.depth;
    if (!d) return;
    if (isInput(app.varName)) {          // (a static layer: its depths only lift it off the bed)
      $('stat-wet').textContent = '–'; $('stat-max').textContent = '–'; $('stat-time').textContent = 'no time';
      return;
    }
    const th = +$('min-depth').value || 0;
    let wet = 0, max = 0;
    for (let i = 0; i < d.length; i++) { const x = d[i]; if (x >= th) wet++; if (x > max) max = x; }
    $('stat-wet').textContent = wet.toLocaleString();
    $('stat-max').textContent = `${max.toFixed(2)} m`;
    const f = app.frames.at(app.current);
    $('stat-time').textContent = isTimeless(app.varName) ? 'whole run' : f ? formatTime(f.t) : '–';
  }

  function updateTimeline() {
    const n = app.frames.length, tl = $('timeline');
    tl.max = Math.max(n - 1, 0);
    // the frame asked for (renders lag behind it); not while the slider is
    // being dragged, or it would jump back under the pointer
    const at = app.target >= 0 ? app.target : app.current;
    if (at >= 0 && !app.scrubbing) tl.value = String(at);
    $('stat-frames').textContent = n.toLocaleString();
    const f = app.frames.at(app.current);
    const stat = isTimeless(app.varName);
    // dates (B2): with a start time, the date in the zone chosen (UTC by default), then t
    const dated = app.cal.start !== null;
    const span = (a, b) => (dated ? `${dateText(a)} – ${dateText(b)}` : `${formatTime(a)} – ${formatTime(b)}`);
    const ts = shownTime();
    $('time-label').textContent = isInput(app.varName) ? `${VARS[app.varName].label}: an input, the same at every time`
      : stat ? `over the run: ${n} frames${n ? `, ${span(app.frames.at(0).t, app.frames.last().t)}` : ''}`
      : f ? `${dated ? `${dateText(ts)} · ` : ''}t = ${formatTime(ts)}   frame ${app.current + 1}${app.interp.t !== null && app.interp.w > 0 ? '+' : ''} / ${n}` : `${n} frames`;
    $('stat-time').title = f && dated ? dateText(f.t, { seconds: true }) : '';
    const done = app.complete || app.mode === 'replay';
    // a statistic or a static layer has no time: no slider, no playback
    for (const id of ['timeline', 'btn-start', 'btn-back', 'btn-play', 'btn-fwd', 'btn-end', 'speed']) $(id).disabled = stat;
    $('playbar').classList.toggle('static', stat);
    $('btn-live').disabled = done || stat;
    $('btn-live').classList.toggle('active', app.live && !done);
    $('btn-live').textContent = done ? '■ END' : '● LIVE';
    sunUpdate();                                         // (the sun follows the time shown, a few times a second)
  }

  // -------------------------------------------------------------------------
  // Live updates and playback
  // -------------------------------------------------------------------------

  function connectWs() {
    const ws = app.ws = new WebSocket(`${location.protocol === 'https:' ? 'wss' : 'ws'}://${location.host}/api/live`);
    ws.onopen = () => { app.wsDown = false; refreshStatus(); };
    ws.onclose = () => {
      if (app.source || ws !== app.ws) return;       // a local file replaced the server's run
      if (!app.wsDown) log('Connection to the server closed — retrying', 'warn');
      app.wsDown = true; refreshStatus();
      setTimeout(connectWs, 3000);
    };
    ws.onmessage = ev => {
      if (app.source) return;
      let msg;
      try { msg = JSON.parse(ev.data); } catch { return; }
      handleMessage(msg).catch(e => log(`${msg.type}: ${e.message || e}`, 'err'));
    };
  }

  async function handleMessage(msg) {
    switch (msg.type) {
      case 'hello':
        if (msg.protocol !== PROTOCOL) log(`Server protocol ${msg.protocol}, viewer ${PROTOCOL}`, 'warn');
        app.mode = msg.mode; status.mode = msg.mode;
        app.complete = msg.complete;
        if (msg.mode === 'replay' || msg.complete) app.live = false;
        await refreshInfo();
        if (msg.mesh_ready && !app.mesh) await loadMesh();
        await refreshFrames();
        status.state = 'ready';
        status.readyMs ??= Math.round(performance.now());   // page start → first frame shown
        if (app.autoplay && !app.live && !app.playing) { app.autoplay = false; startPlay(); }
        break;
      case 'mesh':
        app.runRanges = null; app.statics.clear();
        closePlot();                       // cell indices refer to the old mesh
        await refreshInfo();
        await loadMesh();
        await refreshFrames();
        refreshRanges(true);
        break;
      case 'frame':
        if (app.frames.add(msg.id, msg.t)) {
          status.frames = app.frames.length;
          if (app.info && !(app.info.vars || []).length) await refreshInfo();
          updateTimeline();
          if (VARS[app.varName].kind === 'stat') refreshStatic();
          else app.stats.clear();                        // (a static layer does not change with the frames)
          if (!isTimeless(app.varName) && app.live && app.mesh) showFrame(app.frames.length - 1);
          refreshRanges();
          schedulePlotRefresh();
          buildings?.framesChanged();                    // (their depths read again, throttled)
          inputs?.maybeReload();                         // (a live run records its inputs as its steps start)
        }
        break;
      case 'reindex':
        app.stats.clear();
        await refreshFrames();
        schedulePlotRefresh(0);
        if (app.mode !== 'replay') buildings?.framesChanged();
        break;
      case 'complete':
        app.complete = true; status.complete = true;
        log(`Run complete: ${msg.frames} frames`);
        app.stats.clear();
        await refreshFrames();
        refreshRanges(true);
        schedulePlotRefresh(0);
        if (app.mode !== 'replay') buildings?.framesChanged({ complete: true });   // (the last frames' depths)
        break;
    }
    refreshStatus();
  }

  /**
   * The run's static layers into the layer menu (setStaticVars), labelled from
   * the variable descriptions (/api/about, fetched once; the names without it).
   */
  async function addStaticVars(names) {
    if (names.length && !app.about) {
      try { app.about = await fetchJson('/api/about'); } catch { /* labels: the names */ }
    }
    setStaticVars(names, app.about?.variables || {});
  }

  async function refreshInfo() {
    app.info = await fetchJson('/api/info');
    const i = app.info;
    $('run-label').textContent = [i.label, i.flow_model].filter(Boolean).join(' · ');
    $('run-label').title = i.label || '';
    await addStaticVars(i.static || []);
    populateVars();
    refreshCalendar();                                   // (the run's start_time, or the one set here)
    if (!$('plot').hidden) populatePlotVars();
    flow?.refresh();                                     // (has the run vel_u, vel_v?)
    buildings?.reset();                                  // (the run's depths at them)
    inputs?.reset();                                     // (the run's sources, rain, boundary sides)
  }

  /** The local tileset (its name under /tiles/) of basemap selection `name` if it has a buildings layer, else null. */
  function buildingsTileset(name = app.basemap) {
    const id = name ? parseSelection(name).imagery : null;
    const e = app.basemapEntries?.find(x => x.id === id);
    const m = e && e.kind === '3dtiles' && /^\/tiles\/([^/]+)\//.exec(e.url || '');
    return m && (app.info?.buildings || []).includes(m[1]) ? m[1] : null;
  }

  // -------------------------------------------------------------------------
  // Local files: an output file on this computer, read in the browser
  // -------------------------------------------------------------------------

  const viewerName = () => (/giro3d/i.test(engine.name) ? 'giro3d' : 'cesium');

  const mbText = bytes => (bytes >= 2 ** 20 ? `${(bytes / 2 ** 20).toFixed(0)} MB` : `${(bytes / 1024).toFixed(0)} kB`);

  /**
   * Open `what` in this page — a File from this computer, or the URL of a
   * file on a web server (0.8.15; read in pieces where the server allows) —
   * replacing the server's run here (other pages are not affected; reload
   * to return to the server's run).
   */
  async function openRun(what) {
    if (!what) return false;
    if (!app.cfg?.h5wasm_url) { log('Cannot open files: no h5wasm_url in the configuration', 'err'); return false; }
    const url = typeof what === 'string' ? what : null;
    const name = url ? urlFileName(url) : what.name;
    const src = app.source || new LocalSource({ h5wasmUrl: app.cfg.h5wasm_url, viewer: viewerName(), cacheBytes: frameCacheBytes(),
      onProgress: (loaded, total) => log(`${name}: ${mbText(loaded)}${total ? ` of ${mbText(total)}` : ''} downloaded…`) });
    log(url ? `Opening ${url} — read in this browser from its server…`
            : `Opening ${name} (${mbText(what.size)}) — read in this browser, not uploaded…`);
    status.local = { file: name, url, state: 'opening' };
    $('open-file').disabled = true;
    const t0 = performance.now();
    let fileMs, info;
    try {
      info = await src.open(what);
      fileMs = Math.round(performance.now() - t0);
    } catch (e) {
      if (!app.source) src.close();               // (else the file open before stays open)
      status.local = { file: name, url, state: 'error', error: String(e.message || e) };
      log(`Cannot open ${url || name}: ${e.message || e}`, 'err');
      if (url) $('open-url').value = url;           // (to correct it)
      return false;
    } finally {
      $('open-file').disabled = false;
    }
    app.sourceUrl = url;
    if (info.remote) {
      log(info.remote.ranged ? `${name}: ${mbText(info.remote.size)}, read in pieces (range requests)`
                             : `${name}: ${mbText(info.remote.size)} downloaded (the server does not serve ranges)`);
    }
    setFileParam(url);
    const first = !app.source;
    app.source = src;
    if (first && app.ws) { app.ws.onclose = null; app.ws.close(); app.ws = null; }
    // forget the previous run
    stopPlay(); closePlot();
    app.gen++;
    app.cache.clear(); app.pending.clear(); app.stats.clear(); app.cellIds.clear(); app.statics.clear();
    app.runRanges = null; app.run = null; app.current = -1; app.target = -1;
    status.shownFrame = null;
    app.mode = 'replay'; status.mode = 'replay'; app.complete = true; status.complete = true;
    app.live = false; app.wsDown = false;
    $('open-prompt').hidden = true;
    await refreshInfo();
    await loadMesh();
    await refreshFrames();
    refreshRanges(true);
    if (app.tab !== 'layers') showTab(app.tab);
    status.state = 'ready';
    status.local = { file: name, url, state: 'open', fileMs, openMs: Math.round(performance.now() - t0),
                     remote: info.remote || null };
    refreshStatus();
    log(`${url ? 'Web' : 'Local'} file: ${name}, ${app.frames.length} frames`);
    return true;
  }

  /** The page's address links to the file on the web (?file=…), or no longer does (a local file). */
  function setFileParam(url) {
    try {
      const u = new URL(location.href);
      if (url) u.searchParams.set('file', url); else u.searchParams.delete('file');
      history.replaceState(null, '', u.href);
    } catch { /* (an embedded page may refuse) */ }
  }

  function showOpenPrompt(on = true) {
    $('open-prompt').hidden = !on;
    $('open-prompt-close').hidden = !app.mesh;          // (nothing behind it to go back to without a run)
    if (on && !$('open-url').value) $('open-url').value = app.sourceUrl || '';
  }

  function openUrlText() {
    const u = resolveRunUrl($('open-url').value, location.href);
    if (!u) { log('Not a link to open: give an http(s) URL (or a path relative to this page).', 'warn'); return; }
    openRun(u);
  }

  function chooseFile() {
    showOpenPrompt(false);
    const inp = $('file-input');
    inp.value = '';
    inp.click();
  }

  /** Drop a file anywhere on the page to open it. */
  function setupDrop() {
    let depth = 0;
    const hasFiles = e => Array.from(e.dataTransfer?.types || []).includes('Files');
    window.addEventListener('dragenter', e => { if (!hasFiles(e)) return; e.preventDefault(); depth++; $('drop-hint').hidden = false; });
    window.addEventListener('dragover', e => { if (hasFiles(e)) e.preventDefault(); });
    window.addEventListener('dragleave', e => { if (!hasFiles(e)) return; if (--depth <= 0) { depth = 0; $('drop-hint').hidden = true; } });
    window.addEventListener('drop', e => {
      if (!hasFiles(e)) return;
      e.preventDefault(); depth = 0; $('drop-hint').hidden = true;
      const f = e.dataTransfer.files?.[0];
      if (f) openRun(f);
    });
  }

  /** The configuration without a server: viewer-common/defaults.json. */
  async function standaloneConfig() {
    let d = {};
    try { d = await (await fetch(DEFAULTS_URL, { cache: 'no-cache' })).json(); } catch { /* defaults below */ }
    delete d._comment;
    // the host's own config.json (optional): basemap keys (referrer-restricted: they reach every
    // browser) and the default basemap — nothing else of it is used here
    let h = {};
    try { const r = await fetch(new URL('../config.json', DEFAULTS_URL), { cache: 'no-cache' }); if (r.ok) h = await r.json(); } catch { /* none */ }
    const host = {};
    for (const k of ['basemap_keys', 'default_basemap', 'default_terrain']) if (h && h[k] !== undefined) host[k] = h[k];
    return { protocol: PROTOCOL, ion_token: '', google_key: '', ...d, ...host, standalone: true };
  }

  /** A live run's statistics are recomputed as frames arrive: at most every 10 s. */
  function refreshStatic() {
    const now = performance.now();
    if (now - app.statsAt < 10000) return;
    app.statsAt = now;
    app.stats.clear();
    rerender();
  }

  function setLive(on) {
    if (on && (app.complete || app.mode === 'replay')) on = false;
    app.live = on;
    if (on) { stopPlay(); showFrame(app.frames.length - 1); }
    updateTimeline();
  }

  function startPlay() {
    if (app.frames.length < 2 || isTimeless(app.varName)) return;
    setLive(false);
    if (app.target >= app.frames.length - 1) showFrame(0);
    app.playing = true;
    app.interp.p = Math.max(app.target, 0);
    app.pacer.reset();
    $('btn-play').textContent = '⏸';
  }

  /** Stop playing; a blend between frames gives way to the nearer frame (the scrubber and step buttons show frames). */
  function stopPlay() {
    const it = app.interp, blended = app.playing && it.i0 >= 0 && it.w > 0;
    app.playing = false;
    $('btn-play').textContent = '▶';
    if (blended) showFrame(Math.min(Math.round(it.i0 + it.w), app.frames.length - 1));
    it.t = null; it.clock = null; it.clockText = '';
    status.interp = interpStatus();
  }

  function step(delta) {
    setLive(false);
    const i = Math.min(Math.max((app.target < 0 ? 0 : app.target) + delta, 0), app.frames.length - 1);
    showFrame(i);
    return i;
  }

  let lastTick = performance.now();
  function tick(now) {
    const dtMs = now - lastTick, dt = Math.min(dtMs / 1000, 0.5);
    lastTick = now;
    if (app.playing && app.frames.length > 1) {
      app.pacer.tick(dtMs, app.interp.drew);
      app.interp.drew = false;
      playTick(dt);
    }
    if (app.plot.series.length) updateMarkers();
    inputs?.tick();
    flow?.tick(now);
    requestAnimationFrame(tick);
  }

  /**
   * One animation frame of playback (0.9.2): advance the play position by
   * the speed and show it — blended between the frames either side while the
   * pacer finds that smooth playback keeps up (interp.js), else frame by
   * frame as before.
   */
  function playTick(dt) {
    const it = app.interp, n = app.frames.length, sp = parseSpeed($('speed').value);
    const smooth = it.on && !isTimeless(app.varName);
    const plan = smooth ? app.pacer.plan(frameWallMs(app.frames, framePair(it.p, n).i0, sp)) : { mode: 'step', steps: 1 };
    if (app.render.busy || it.loading) return;            // wait for the frame (or pair) being made ready
    if (plan.mode === 'step') {
      it.p = advancePosition(app.frames, it.p, dt, sp);
      const k = framePair(it.p, n).i0;
      if (k !== app.target || it.i0 >= 0) showFrame(k);
      tickClock();
      if (it.p >= n - 1) stopPlay();
      status.interp = interpStatus();
      return;
    }
    const p = advancePosition(app.frames, it.p, dt, sp), pr = framePair(p, n);
    if (!loadPair(pr.i0, pr.i1)) return;                  // hold until the pair is in its slots
    it.p = p;
    const w = quantize(pr.w, plan.steps), moved = pr.i0 !== it.i0;
    if (moved || w !== it.w) {
      app.water.setBlend(slotWeight(pr.i0, w));
      it.i0 = pr.i0; it.w = w; it.drew = true;
      it.t = timeAtPosition(app.frames, pr.i0 + w);
      app.target = pr.i0;
      if (moved) { frameShown(pr.i0); prefetch(pr.i0 + 2); prefetch(pr.i0 + 3); } else updateTimeline();
    }
    tickClock();
    if (p >= n - 1) stopPlay();
    status.interp = interpStatus();
  }

  /**
   * The time label follows the play position like a clock (0.9.7): at slow
   * speeds (real time) a frame interval lasts minutes and the frames or blend
   * steps shown change too rarely to count the seconds by.
   */
  function tickClock() {
    const it = app.interp, n = app.frames.length;
    if (!n) return;
    const t = timeAtPosition(app.frames, Math.min(it.p, n - 1)), text = formatTime(t);
    it.clock = t;
    if (text !== it.clockText) { it.clockText = text; updateTimeline(); }
  }

  /** Frames i0 and i1 into their slots: true when they are there (now, from the cache); else they are fetched. */
  function loadPair(i0, i1) {
    const gen = app.slotGen, need = [];
    for (const k of i1 > i0 ? [i0, i1] : [i0]) {
      const f = app.frames.at(k);
      if (app.slots[slotOf(k)] !== slotKey(f, gen)) need.push([k, f]);
    }
    if (!need.length) return true;
    const t0 = performance.now(), v = VARS[app.varName];
    const cached = need.map(([, f]) => cachedFrameData(f, v));
    if (cached.every(Boolean)) {
      need.forEach(([k, f], j) => writeSlot(k, f, cached[j].depth, cached[j].cv, gen));
      app.pacer.ready(performance.now() - t0);
      return true;
    }
    app.interp.loading = (async () => {
      try {
        const data = await Promise.all(need.map(([, f]) => frameData(f, v)));
        if (gen !== app.slotGen || VARS[app.varName] !== v || !app.playing) return;
        if (data.some(d => !d.depth)) { stopPlay(); log('A frame has no water depth: playback stopped', 'warn'); return; }
        need.forEach(([k, f], j) => writeSlot(k, f, data[j].depth, data[j].cv, gen));
        app.pacer.ready(performance.now() - t0);
      } catch (e) {
        log(`Frame load failed: ${e.message || e}`, 'err');
        stopPlay();
      } finally {
        app.interp.loading = null;
      }
    })();
    return false;
  }

  /** window.__flooda5.interp: smooth playback's state and measurements. */
  function interpStatus() {
    const it = app.interp, pc = app.pacer, r = x => (Number.isFinite(x) ? Math.round(x * 10) / 10 : null);
    return { on: it.on, active: app.playing && it.i0 >= 0, mode: it.on ? pc.mode : 'off', why: it.on ? pc.why : '', steps: it.on ? pc.steps : 1,
             i0: it.i0, w: r(it.w * 1000) / 1000, t: it.t, fps: r(pc.fps), tickMs: r(pc.tickMs), readyMs: r(pc.readyMs) };
  }

  /**
   * Show position p (frames: 2.25 is a quarter of the way from frame 2 to 3)
   * blended as smooth playback shows it, paused (scripting and checks).
   */
  async function showBlend(p) {
    stopPlay(); setLive(false);
    const it = app.interp, pr = framePair(p, app.frames.length);
    if (pr.i0 < 0) return null;
    await showFrame(pr.i0);
    if (pr.i1 > pr.i0) {
      const v = VARS[app.varName], gen = app.slotGen, f = app.frames.at(pr.i1);
      const d = await frameData(f, v);
      if (gen !== app.slotGen || !d.depth) return null;
      writeSlot(pr.i1, f, d.depth, d.cv, gen);
    }
    app.water.setBlend(slotWeight(pr.i0, pr.w));
    it.i0 = pr.i0; it.w = pr.w; it.t = pr.w > 0 ? timeAtPosition(app.frames, p) : null;
    updateTimeline();
    return (status.interp = interpStatus());
  }

  /** Smooth playback on or off (remembered in the browser). */
  function setSmoothPlay(on, save = true) {
    app.interp.on = !!on;
    if (save) store.set('flooda5.smoothPlay', on ? '1' : '0');
    $('smooth-play').checked = !!on;
    status.interp = interpStatus();
  }

  // -------------------------------------------------------------------------
  // Hover read-out
  // -------------------------------------------------------------------------

  function setupPicking() {
    const canvas = engine.canvas;
    let last = 0;
    canvas.addEventListener('mousemove', ev => {
      const now = performance.now();
      if (now - last < 80) return;
      last = now;
      const r = canvas.getBoundingClientRect();
      pick(ev.clientX - r.left, ev.clientY - r.top, ev.clientX, ev.clientY);
    });
    canvas.addEventListener('mouseleave', () => { $('tooltip').hidden = true; $('cursor-pos').textContent = ''; });
    // a left *click* (not a drag, which moves the view) on a source or an edge-inflow side: plot its discharge;
    // elsewhere, on a feature of a local 3D tileset with metadata: its properties (featurepopup.js)
    const map = $('viewer');
    let down = null;
    map.addEventListener('pointerdown', e => { down = e.button === 0 ? { x: e.clientX, y: e.clientY, t: performance.now() } : null; }, true);
    map.addEventListener('pointerup', e => {
      const d = down, up = { x: e.clientX, y: e.clientY, t: performance.now() };
      down = null;
      if (e.button !== 0 || !d) return;
      const r = canvas.getBoundingClientRect(), x = e.clientX - r.left, y = e.clientY - r.top;
      if (isClick(d, up)) {
        const h = inputs?.hit(x, y);
        if (h?.source) return plotInput('source', h.source.index);
      }
      if (isClick(d, up, FEATURE_CLICK)) featurePopup?.click(e.clientX, e.clientY, x, y);
    }, true);
  }

  /** "54.89123° N  2.93124° W" (0.9.1: the readout at the bottom-right edge). */
  function formatLonLat(ll) {
    if (!ll || !Number.isFinite(ll.lon) || !Number.isFinite(ll.lat)) return '–';
    const ns = ll.lat >= 0 ? 'N' : 'S', ew = ll.lon >= 0 ? 'E' : 'W';
    return `${Math.abs(ll.lat).toFixed(5)}° ${ns}  ${Math.abs(ll.lon).toFixed(5)}° ${ew}`;
  }

  function pick(x, y, cx, cy) {
    const tip = $('tooltip');
    let ll = null;
    try { ll = engine.pickLonLat(x, y); } catch { ll = null; }
    $('cursor-pos').textContent = formatLonLat(ll);
    status.cursor = ll;
    if (!app.mesh || !$('ctx-menu').hidden) { tip.hidden = true; return; }
    const hit = inputs?.hit(x, y);
    if (hit) {
      const rows = inputs.tooltipRows(hit, app.frames.at(app.current)?.t ?? NaN);
      tip.innerHTML = rows.map(([k, val]) => `<div>${k ? `<span class="k">${esc(k)}</span> ` : ''}${esc(val)}</div>`).join('');
      tip.style.left = `${cx + 14}px`; tip.style.top = `${cy + 10}px`;
      tip.hidden = false;
      status.inputHover = hit.type === 'source' ? { source: hit.source.index } : { side: hit.k };
      return;
    }
    status.inputHover = null;
    const i = ll ? app.locator.find(ll.lon, ll.lat) : -1;
    if (i < 0) { tip.hidden = true; return; }
    const m = app.mesh, d = app.depth ? app.depth[i] : NaN;
    const f2 = v => (Number.isFinite(v) ? v.toFixed(2) : '–');
    const v = VARS[app.varName], input = v.kind === 'static';
    const rows = [
      ['Cell', `${i}${app.cellIds.has(i) ? ` (${app.cellIds.get(i)})` : ''}`],
      ...(input ? [] : [['Depth', `${f2(d)} m`], ['Level', `${f2(m.base[i] + d)} m`]]),   // (a static layer: no water)
      ['Bed', `${f2(m.elevation[i])} m`],
    ];
    if ((v.cmode === COLOR_MODE.texture || classedNow()) && app.cvals) {
      const x = app.cvals[i];
      let txt = v.time ? (Number.isFinite(x) ? formatTime(x) : 'never')
        : `${input ? fmtSig(x) : f2(x)}${v.unit ? ` ${v.unit}` : ''}`;
      if (classedNow()) {
        const c = classOf(x, breaksOf(v.classes));
        if (c >= 0) txt += ` · ${classLabels(v.classes, breaksOf(v.classes))[c]}`;
      }
      rows.push([v.label, txt]);
    }
    // (escaped: cell ids come from the file, which may be anyone's when opened locally)
    tip.innerHTML = rows.map(([k, val]) => `<div><span class="k">${esc(k)}</span> ${esc(val)}</div>`).join('');
    tip.style.left = `${cx + 14}px`; tip.style.top = `${cy + 10}px`;
    tip.hidden = false;
    if (!app.cellIds.has(i)) {
      app.cellIds.set(i, '…');
      fetchJson(`/api/cell/${i}`).then(r => app.cellIds.set(i, r.id)).catch(() => app.cellIds.delete(i));
    }
  }

  // -------------------------------------------------------------------------
  // Time series at cells (plot.js): right-click → Add to plot
  // -------------------------------------------------------------------------

  /** Chart.js (an ES module from cfg.chartjs_url), loaded when the first plot opens. */
  function loadChart() {
    app.chartLib ??= import(app.cfg.chartjs_url).then(m => {
      const Chart = m.Chart || m.default?.Chart || m.default || window.Chart;   // ES module, or the UMD build (sets window.Chart)
      if (m.registerables) Chart.register(...m.registerables);
      return Chart;
    }).catch(e => { app.chartLib = null; throw e; });
    return app.chartLib;
  }

  function plotVar() {
    const v = app.plot.varName || app.varName;
    if (isInputPlot(v)) return v;                  // (the inputs' own series: inputsctl.js)
    return isTimeless(v) ? 'depth' : v;            // statistics and static layers have no time series
  }

  /** The input plots this run has: a source's discharge, the rain rate, cumulative volumes. */
  function inputPlotVars() {
    if (!inputs?.inp) return [];
    return [inputs.sources.length && 'input_q', inputs.rainLine() && 'input_rain', inputs.vol && 'input_volume'].filter(Boolean);
  }

  /** The plot's variables: those with a value per frame (frame and hazard variables, not statistics or static layers). */
  function populatePlotVars() {
    const sel = $('plot-var'), cur = plotVar();
    const avail = availableVars().filter(k => !isTimeless(k));
    sel.innerHTML = '';
    for (const [group, title] of VAR_GROUPS) {
      const ks = avail.filter(k => groupOf(VARS[k]) === group);
      if (!ks.length) continue;
      const g = document.createElement('optgroup');
      g.label = title;
      for (const k of ks) {
        const o = document.createElement('option');
        o.value = k; o.textContent = `${VARS[k].label}${VARS[k].unit ? ` (${VARS[k].unit})` : ''}`;
        g.appendChild(o);
      }
      sel.appendChild(g);
    }
    const ins = inputPlotVars();
    if (ins.length) {
      const g = document.createElement('optgroup');
      g.label = 'Inputs (not per cell)';
      for (const k of ins) {
        const o = document.createElement('option');
        o.value = k; o.textContent = `${INPUT_PLOTS[k].label} (${INPUT_PLOTS[k].unit})`;
        g.appendChild(o);
      }
      sel.appendChild(g);
    }
    sel.value = avail.includes(cur) || ins.includes(cur) ? cur : 'depth';
    app.plot.varName = sel.value;
  }

  const seriesLabel = s => `cell ${s.cell}${s.id ? ` (${s.id})` : ''}`;

  /** The cell under canvas pixel (x, y), or -1. */
  function cellAt(x, y) {
    if (!app.mesh) return -1;
    let ll = null;
    try { ll = engine.pickLonLat(x, y); } catch { ll = null; }
    return ll ? app.locator.find(ll.lon, ll.lat) : -1;
  }

  async function addToPlot(i) {
    const p = app.plot;
    if (!app.mesh || !(i >= 0 && i < app.mesh.nCells)) return false;
    if (p.series.some(s => s.cell === i)) { log(`Cell ${i} is already in the plot.`); return false; }
    const slot = freeSlot(p.series.map(s => s.slot));
    if (slot < 0) { log(`At most ${MAX_SERIES} cells in the plot: remove one first.`, 'warn'); return false; }
    const s = { cell: i, slot, id: null, t: [], raw: [], source: null };
    p.series.push(s);
    const wasInput = isInputPlot(plotVar());
    if (wasInput) p.varName = null;                // (a cell: back to the cells' variable)
    renderMarkers();
    await openPlot();
    if (wasInput) populatePlotVars();
    try {
      await loadSeries(s);
    } catch (e) {
      log(`Series of cell ${i}: ${e.message || e}`, 'err');
    }
    drawPlot();
    return true;
  }

  function removeFromPlot(i) {
    const p = app.plot;
    p.series = p.series.filter(s => s.cell !== i);
    if (!p.series.length && !p.sources.length) return closePlot();
    if (!p.series.length && !isInputPlot(plotVar())) { p.varName = 'input_q'; populatePlotVars(); }
    drawPlot();
  }

  /**
   * An input's series in the plot (the Inputs box, a click on a source):
   * kind 'source' (adds source k to the discharge plot), 'rain' or 'volume'.
   */
  async function plotInput(kind, k) {
    const p = app.plot;
    if (!inputs?.inp) return false;
    if (kind === 'source') {
      if (!inputs.sources[k]) return false;
      if (!p.sources.some(s => s.index === k)) {
        const slot = freeSlot(p.sources.map(s => s.slot));
        if (slot < 0) log(`At most ${MAX_SERIES} sources in the plot: remove one first.`, 'warn');
        else p.sources.push({ index: k, slot });
      }
    }
    p.varName = kind === 'source' ? 'input_q' : kind === 'rain' ? 'input_rain' : 'input_volume';
    await openPlot();
    populatePlotVars();
    updateParams();
    drawPlot();
    return true;
  }

  function removeSource(k) {
    const p = app.plot;
    p.sources = p.sources.filter(s => s.index !== k);
    if (p.sources.length) return drawPlot();
    if (!p.series.length) return closePlot();
    p.varName = null; populatePlotVars(); reloadSeries();
  }

  function setPlotDock(dock) {
    const d = dock === 'right' ? 'right' : 'bottom';
    app.plot.dock = d;
    store.set('flooda5.plot.dock', d);
    $('plot').className = `dock-${d}`;
    const open = !$('plot').hidden;
    document.body.classList.toggle('plot-bottom', open && d === 'bottom');
    document.body.classList.toggle('plot-right', open && d === 'right');
  }

  async function openPlot() {
    $('plot').hidden = false;
    setPlotDock(app.plot.dock);
    if (app.plot.chart) return;
    populatePlotVars();
    updateParams();
    try {
      const Chart = await loadChart();
      app.plot.chart ??= new TimePlot($('plot-canvas'), Chart, { onPick: t => goToTime(t) });
    } catch (e) {
      log(`Chart.js did not load (${app.cfg.chartjs_url}): ${e.message || e}`, 'err');
    }
  }

  function closePlot() {
    const p = app.plot;
    p.series = []; p.sources = [];
    clearTimeout(p.timer); p.timer = null;
    $('plot').hidden = true;
    setPlotDock(p.dock);
    p.chart?.destroy(); p.chart = null;
    renderMarkers();
    status.plot = { cells: [], var: plotVar(), points: 0 };
    updateParams();
  }

  /** Show the frame nearest to time t (a click on the plot). */
  function goToTime(t) {
    const ts = app.frames.frames.map(f => f.t), i = nearestIndex(ts, t);
    if (i < 0) return;
    stopPlay(); setLive(false); showFrame(i);
  }

  async function loadSeries(s) {
    const src = VARS[plotVar()].source;
    const q = isDerivedSource(src) ? `&${hazardQuery(app.hazard)}` : '';
    const r = await fetchJson(`/api/series/${s.cell}?var=${encodeURIComponent(src)}${q}`);
    s.id = r.id; s.t = r.t; s.raw = r.values; s.source = src;
  }

  async function reloadSeries() {
    if (isInputPlot(plotVar())) return drawPlot();           // (from /api/inputs: nothing to fetch)
    await Promise.all(app.plot.series.map(s => loadSeries(s).catch(e => log(`Series of cell ${s.cell}: ${e.message || e}`, 'warn'))));
    drawPlot();
  }

  /** Re-read the plotted series (live frames arrive, frames reindexed): at most every 2 s. */
  function schedulePlotRefresh(ms = 2000) {
    const p = app.plot;
    if ((!p.series.length && !isInputPlot(plotVar())) || $('plot').hidden || p.timer) return;
    p.timer = setTimeout(() => { p.timer = null; reloadSeries(); }, ms);
  }

  function plotLines() {
    const name = plotVar(), wet = Math.max(+$('min-depth').value || 0, 0);
    return app.plot.series.map(s => ({
      key: s.cell, label: `${s.slot + 1} ${seriesLabel(s)}`, color: SERIES_COLORS[s.slot], t: s.t,
      y: seriesValues(name, s.raw, { base: app.mesh?.base[s.cell] ?? 0, wet }),
    }));
  }

  /** The lines of an input plot: [{key, label, color, t, y, dash?}]. */
  function inputPlotLines(name) {
    if (!inputs?.inp) return [];
    if (name === 'input_q') {
      return app.plot.sources.map(s => ({ key: `s${s.index}`, label: `${s.slot + 1} ${inputs.sources[s.index]?.label || `source ${s.index}`}`,
                                          color: SERIES_COLORS[s.slot], ...inputs.sourceLine(s.index) }));
    }
    if (name === 'input_rain') {
      const r = inputs.rainLine();
      return r ? [{ key: 'rain', label: 'Rain', color: SERIES_COLORS[0], t: r.t, y: r.y }] : [];
    }
    return inputs.volumeLines().map(l => ({ ...l, color: VOLUME_COLORS[l.key] || '#d2e3ec', dash: l.key === 'balance' ? [6, 4] : null }));
  }

  function drawInputPlot(name) {
    const p = app.plot, v = INPUT_PLOTS[name], lines = inputPlotLines(name);
    p.chart?.setSeries(lines, { label: v.label, unit: v.unit });
    const f = app.frames.at(app.current);
    p.chart?.setCursor(f ? f.t : null);
    const leg = $('plot-legend');
    leg.innerHTML = '';
    for (const l of lines) {
      const e = document.createElement('span');
      e.className = 'entry';
      const line = document.createElement('span'); line.className = 'line'; line.style.background = l.color;
      if (l.dash) line.style.background = `repeating-linear-gradient(90deg, ${l.color} 0 4px, transparent 4px 7px)`;
      const lab = document.createElement('span'); lab.textContent = l.label;
      e.append(line, lab);
      if (name === 'input_q') {
        const k = +l.key.slice(1), x = document.createElement('button');
        x.type = 'button'; x.textContent = '✕'; x.title = `Remove ${l.label}`; x.dataset.source = String(k);
        if (!l.t.length) lab.textContent += ' (series not in the record)';
        e.append(x);
      }
      leg.appendChild(e);
    }
    renderMarkers();
    status.plot = { cells: p.series.map(s => s.cell), sources: p.sources.map(s => s.index), var: name, dock: p.dock,
                    points: lines.reduce((n, l) => n + l.y.filter(y => y !== null && Number.isFinite(y)).length, 0) };
  }

  function drawPlot() {
    if (isInputPlot(plotVar())) return drawInputPlot(plotVar());
    const p = app.plot, name = plotVar(), v = VARS[name], lines = plotLines();
    p.chart?.setSeries(lines, { label: v.label, unit: v.unit });
    const f = app.frames.at(app.current);
    p.chart?.setCursor(f ? f.t : null);
    const leg = $('plot-legend');
    leg.innerHTML = '';
    for (const s of [...p.series].sort((a, b) => a.slot - b.slot)) {
      const e = document.createElement('span');
      e.className = 'entry';
      const line = document.createElement('span'); line.className = 'line'; line.style.background = SERIES_COLORS[s.slot];
      const num = document.createElement('span'); num.className = 'num'; num.textContent = String(s.slot + 1);
      const lab = document.createElement('span'); lab.textContent = `cell ${s.cell}`; lab.title = seriesLabel(s);
      const x = document.createElement('button');
      x.type = 'button'; x.textContent = '✕'; x.title = `Remove cell ${s.cell}`; x.dataset.cell = String(s.cell);
      e.append(line, num, lab, x);
      leg.appendChild(e);
    }
    renderMarkers();
    status.plot = { cells: p.series.map(s => s.cell), var: name, dock: p.dock,
                    points: lines.reduce((n, l) => n + l.y.filter(y => y !== null).length, 0) };
  }

  function plotCsv() {
    const name = plotVar();
    if (isInputPlot(name)) {
      return seriesCsv(inputPlotLines(name).map(l => ({ label: l.label, t: l.t, y: l.y })),
                       { variable: name, unit: INPUT_PLOTS[name].unit });
    }
    const lines = plotLines();
    return seriesCsv(lines.map((l, k) => ({ label: seriesLabel(app.plot.series[k]), t: l.t, y: l.y })),
                     { variable: plotVar(), unit: VARS[plotVar()].unit });
  }

  function downloadCsv() {
    if (!app.plot.series.length && !isInputPlot(plotVar())) return;
    const name = `${(app.info?.label || 'flooda5').replace(/[^\w.-]+/g, '_')}_${plotVar()}.csv`;
    const a = document.createElement('a');
    a.href = URL.createObjectURL(new Blob([plotCsv()], { type: 'text/csv' }));
    a.download = name;
    a.click();
    setTimeout(() => URL.revokeObjectURL(a.href), 1000);
  }

  // map markers: numbered circles at the plotted cells, placed every animation frame
  function renderMarkers() {
    const box = $('markers');
    box.innerHTML = '';
    if (isInputPlot(plotVar()) && !$('plot').hidden) return;       // (cells' markers: with the cells' plot)
    for (const s of app.plot.series) {
      const m = document.createElement('div');
      m.className = 'marker'; m.textContent = String(s.slot + 1);
      m.style.background = SERIES_COLORS[s.slot]; m.dataset.cell = String(s.cell);
      m.hidden = true;
      box.appendChild(m);
    }
    if (app.plot.series.length) updateMarkers();
  }

  function updateMarkers() {
    if (!app.mesh || !engine.project) return;
    const m = app.mesh, d = app.depth, th = Math.max(+$('min-depth').value || 0, 0);
    for (const el of $('markers').children) {
      const i = +el.dataset.cell;
      const wet = d && d[i] >= th;
      const z = (wet ? m.base[i] + d[i] : m.elevation[i]) + app.offset;
      let q = null;
      try { q = engine.project(app.centres.lon[i], app.centres.lat[i], Number.isFinite(z) ? z : app.offset); } catch { q = null; }
      el.hidden = !q;
      if (q) { el.style.left = `${q.x}px`; el.style.top = `${q.y}px`; }
    }
  }

  // the right-click menu
  function openCtxMenu(cx, cy, x, y) {
    const i = cellAt(x, y), menu = $('ctx-menu');
    if (i < 0) return closeCtxMenu();
    app.plot.ctxCell = i;
    const has = app.plot.series.some(s => s.cell === i);
    $('ctx-add').textContent = `Add cell ${i} to plot`;
    $('ctx-add').disabled = has;
    $('ctx-remove').hidden = !has;
    $('tooltip').hidden = true;                 // (it would sit on the menu)
    closePaletteMenu(); closePaletteMenu('bed');
    menu.hidden = false;
    menu.style.left = `${Math.min(cx, window.innerWidth - menu.offsetWidth - 4)}px`;
    menu.style.top = `${Math.min(cy, window.innerHeight - menu.offsetHeight - 4)}px`;
    $(has ? 'ctx-remove' : 'ctx-add').focus();
  }

  function closeCtxMenu() { $('ctx-menu').hidden = true; app.plot.ctxCell = -1; }

  function setupContextMenu() {
    const canvas = engine.canvas, map = $('viewer');
    let down = null;
    // right-drag turns or zooms the view in both engines: only a right *click* opens the menu.
    // The browser's own menu is suppressed over the whole map (engines put layers over the
    // canvas: credits, labels), or it would open on top of this one.
    map.addEventListener('contextmenu', e => e.preventDefault(), true);
    $('markers').addEventListener('contextmenu', e => e.preventDefault());
    $('ctx-menu').addEventListener('contextmenu', e => e.preventDefault());
    map.addEventListener('pointerdown', e => {
      down = e.button === 2 ? { x: e.clientX, y: e.clientY, t: performance.now() } : null;
      if (!$('ctx-menu').hidden) closeCtxMenu();
    }, true);
    map.addEventListener('pointerup', e => {
      if (e.button !== 2) return;
      const up = { x: e.clientX, y: e.clientY, t: performance.now() };
      if (isClick(down, up)) {
        const r = canvas.getBoundingClientRect();
        openCtxMenu(e.clientX, e.clientY, e.clientX - r.left, e.clientY - r.top);
      }
      down = null;
    }, true);
    $('ctx-add').onclick = () => { const i = app.plot.ctxCell; closeCtxMenu(); addToPlot(i); };
    $('ctx-remove').onclick = () => { const i = app.plot.ctxCell; closeCtxMenu(); removeFromPlot(i); };
    $('ctx-menu').addEventListener('keydown', e => { if (e.key === 'Escape') closeCtxMenu(); });
    document.addEventListener('pointerdown', e => { if (!$('ctx-menu').hidden && !e.target.closest('#ctx-menu')) closeCtxMenu(); });
  }

  // -------------------------------------------------------------------------
  // Controls
  // -------------------------------------------------------------------------

  function wireControls() {
    $('open-file').onclick = () => showOpenPrompt($('open-prompt').hidden);
    $('smooth-water').onchange = () => setSmooth('water', $('smooth-water').checked);
    $('smooth-bed').onchange = () => setSmooth('bed', $('smooth-bed').checked);
    $('shade-water').onchange = () => setShade('water', $('shade-water').checked);
    $('shade-bed').onchange = () => setShade('bed', $('shade-bed').checked);
    $('smooth-play').onchange = () => setSmoothPlay($('smooth-play').checked);
    $('open-prompt-btn').onclick = chooseFile;
    $('open-prompt-close').onclick = () => showOpenPrompt(false);
    $('open-url-btn').onclick = openUrlText;
    $('open-url').addEventListener('keydown', e => { if (e.key === 'Enter') openUrlText(); });
    $('file-input').onchange = () => { const f = $('file-input').files?.[0]; if (f) openRun(f); };
    setupDrop();
    $('panel-toggle').onclick = () => $('panel').classList.toggle('collapsed');
    $('var').onchange = () => {
      const was = isTimeless(app.varName);
      app.varName = $('var').value;
      if (isTimeless(app.varName)) { stopPlay(); setLive(false); }
      applyVar();
      if (app.current >= 0 || isTimeless(app.varName) || was) rerender();
    };
    $('show-classes').onchange = () => setClassed($('show-classes').checked);
    $('breaks').onchange = () => setBreaks($('breaks').value);
    $('breaks-reset').onclick = () => setBreaks(null);
    $('hz-landuse').onchange = () => setHazard({ landuse: $('hz-landuse').value });
    $('hz-person').onchange = () => setHazard({ person: $('hz-person').value });
    for (const k of ['mass', 'height', 'theta', 'alpha', 'beta', 'flood_depth']) {
      $(`hz-${k}`).onchange = () => setHazard({ [k]: +$(`hz-${k}`).value });
    }
    $('hz-reset').onclick = () => setHazard({ theta: DEFAULT_HAZARD.theta, alpha: DEFAULT_HAZARD.alpha, beta: DEFAULT_HAZARD.beta });
    $('range-mode').onchange = () => {
      app.range.mode = $('range-mode').value;
      $('range-fixed').hidden = app.range.mode !== 'fixed';
      $('range-min').value = +app.range.min.toFixed(3); $('range-max').value = +app.range.max.toFixed(3);
      updateRange();
    };
    const fixedRange = () => {
      const a = +$('range-min').value, b = +$('range-max').value;
      if (Number.isFinite(a) && Number.isFinite(b) && b > a) { app.range.min = a; app.range.max = b; updateRange(); }
    };
    $('range-min').onchange = fixedRange; $('range-max').onchange = fixedRange;
    $('display-mode').onchange = () => {
      const mode = +$('display-mode').value;
      $('exag-row').hidden = mode !== 1;
      app.water?.setStyle({ mode });
      if (isInput(app.varName)) rerender();            // (its height above the bed: inputDepth)
    };
    $('exag').oninput = () => {
      $('exag-val').textContent = `${$('exag').value}×`;
      app.water?.setStyle({ exag: +$('exag').value });
    };
    $('opacity').oninput = () => {
      $('opacity-val').textContent = (+$('opacity').value).toFixed(2);
      app.water?.setStyle({ alpha: +$('opacity').value });
    };
    $('min-depth').onchange = () => {
      app.water?.setStyle({ minDepth: Math.max(+$('min-depth').value || 0, 0) });
      // (the corner values and slopes depend on it; a static layer is drawn above it: inputDepth)
      if (app.smooth.water || isInput(app.varName)) rerender();
      updateStats(); updateRange();
      refreshRanges(true);
      if (app.plot.series.length && plotVar() === 'level') drawPlot();
    };
    $('plot-var').onchange = () => { app.plot.varName = $('plot-var').value; updateParams(); return reloadSeries(); };
    $('plot-dock').onclick = () => setPlotDock(app.plot.dock === 'bottom' ? 'right' : 'bottom');
    $('plot-close').onclick = () => closePlot();
    $('plot-csv').onclick = () => downloadCsv();
    $('plot-legend').addEventListener('click', e => {
      const b = e.target.closest('button[data-cell]');
      if (b) removeFromPlot(+b.dataset.cell);
      const bs = e.target.closest('button[data-source]');
      if (bs) removeSource(+bs.dataset.source);
    });
    $('show-bed').onchange = () => setBed($('show-bed').checked);
    $('bed-legend').onclick = () => ($('bed-palette-menu').hidden ? openPaletteMenu('bed') : closePaletteMenu('bed'));
    $('bed-range-mode').onchange = () => {
      app.bedRange.mode = $('bed-range-mode').value;
      $('bed-range-fixed').hidden = app.bedRange.mode !== 'fixed';
      $('bed-range-min').value = +app.bedRange.min.toFixed(2); $('bed-range-max').value = +app.bedRange.max.toFixed(2);
      applyBedStyle();
    };
    const bedFixed = () => {
      const a = +$('bed-range-min').value, b = +$('bed-range-max').value;
      if (Number.isFinite(a) && Number.isFinite(b) && b > a) { app.bedRange.min = a; app.bedRange.max = b; applyBedStyle(); }
    };
    $('bed-range-min').onchange = bedFixed; $('bed-range-max').onchange = bedFixed;
    $('bed-opacity').oninput = () => { applyBedStyle(); store.set('flooda5.bed.opacity', $('bed-opacity').value); };
    for (const b of document.querySelectorAll('#panel .tab')) b.onclick = () => showTab(b.dataset.tab);
    $('tab-run').addEventListener('click', e => { if (e.target.closest('[data-copy="argv"]')) copyArgv(); });
    $('show-borders').onchange = () => {
      const borders = $('show-borders').checked ? 1 : 0;
      app.water?.setStyle({ borders }); app.bed?.setStyle({ borders });
      store.set('flooda5.borders', String(borders));
    };
    $('legend-bar').onclick = () => ($('palette-menu').hidden ? openPaletteMenu() : closePaletteMenu());
    document.addEventListener('pointerdown', e => {
      for (const [target, ids] of Object.entries(MENUS)) {
        if (!$(ids.menu).hidden && !e.target.closest(`#${ids.menu}, #${ids.button}`)) closePaletteMenu(target);
      }
    });
    for (const [target, ids] of Object.entries(MENUS)) {
      $(ids.menu).addEventListener('keydown', e => {
        if (e.key === 'Escape') { closePaletteMenu(target); $(ids.button).focus(); }
      });
    }
    $('basemap').onchange = $('terrain').onchange = () => setBasemap($('basemap').value, $('terrain').value);
    $('offset').onchange = () => setOffset(+$('offset').value);
    $('calibrate').onclick = () => calibrateOffset();
    $('calibrate-view').onclick = () => calibrateOffset({ view: true });
    $('offset-csv').onclick = () => saveOffsetSamples();
    $('home').onclick = () => flyHome();
    const tl = $('timeline');
    tl.addEventListener('pointerdown', () => { app.scrubbing = true; });
    const endScrub = () => { if (app.scrubbing) { app.scrubbing = false; updateTimeline(); } };
    tl.addEventListener('pointerup', endScrub);
    tl.addEventListener('pointercancel', endScrub);
    tl.addEventListener('change', endScrub);
    tl.oninput = () => { stopPlay(); setLive(false); showFrame(+tl.value); };
    $('btn-start').onclick = () => { stopPlay(); setLive(false); showFrame(0); };
    $('btn-end').onclick = () => { stopPlay(); setLive(false); showFrame(app.frames.length - 1); };
    $('btn-back').onclick = () => { stopPlay(); step(-1); };
    $('btn-fwd').onclick = () => { stopPlay(); step(1); };
    $('btn-play').onclick = () => (app.playing ? stopPlay() : startPlay());
    $('btn-live').onclick = () => setLive(!app.live);
    window.addEventListener('keydown', e => {
      if (e.target instanceof HTMLInputElement || e.target instanceof HTMLSelectElement ||
          e.target.closest?.('.palette-menu, .palette-editor, .legend, .tabs, #plot, .ctx-menu, .open-prompt')) return;
      if (app.boat && e.key.startsWith('Arrow')) return;          // (boat mode: the arrows steer)
      if (e.key === ' ') { e.preventDefault(); app.playing ? stopPlay() : startPlay(); }
      else if (e.key === 'ArrowRight') { stopPlay(); step(1); }
      else if (e.key === 'ArrowLeft') { stopPlay(); step(-1); }
    });
    $('boat-btn').onclick = () => setBoat(!app.boat);
  }

  // -------------------------------------------------------------------------
  // Boat mode (0.9.4): an engine capability (Giro3D). The engine drives a boat
  // on the frame shown through this read-only view; it never changes the data.
  // -------------------------------------------------------------------------

  /** The texture slot of the depths shown (app.depth): frame i in slot i mod 2, a statistic in slot 0. */
  const shownSlot = () => (app.slotData[1] && app.slotData[1].depth === app.depth ? 1 : 0);

  const boatView = {
    get mesh() { return app.mesh; },
    get locator() { return app.locator; },
    get centres() { return app.centres; },
    get depth() { return app.depth; },
    get offset() { return app.offset; },
    get wet() { return Math.max(+$('min-depth').value || 0, 0); },
    get mode() { return +$('display-mode').value === 1 ? 1 : 0; },
    get exag() { return +$('exag').value; },
    get smooth() {
      const v = app.cornerBuf[shownSlot()];
      return app.smooth.water && app.corners && v ? { corners: app.corners, values: v } : null;
    },
    get frameId() { return isTimeless(app.varName) || app.current < 0 ? null : app.frames.at(app.current)?.id ?? null; },
    // smooth playback: the blend's second frame and its weight, as the shader draws them (null: one frame)
    get blend() {
      const it = app.interp;
      if (!(it.i0 >= 0 && it.w > 0) || isTimeless(app.varName)) return null;
      const s = slotOf(it.i0 + 1), d = app.slotData[s];
      if (!d || d.i !== it.i0 + 1) return null;
      return { w: it.w, depth: d.depth, values: app.smooth.water ? app.cornerBuf[s] : null,
               frameId: app.frames.at(it.i0 + 1)?.id ?? null };
    },
    frameVar: (name, id = boatView.frameId) => (id === null || id === undefined ? Promise.resolve(null) : getVar(id, name)),
    centre: () => { const r = engine.canvas.getBoundingClientRect(); return engine.pickLonLat(r.width / 2, r.height / 2); },
    exit: () => setBoat(false),
    log,
  };

  // -------------------------------------------------------------------------
  // Flow tracing: particles on the water (flowctl.js, flow.js; an engine capability)
  // -------------------------------------------------------------------------

  const flowView = Object.create(boatView, {
    water: { get: () => app.water },
    vars: { get: () => app.info?.vars || [] },
    isStatic: { get: () => isTimeless(app.varName) },
    runSpeed: { get: () => app.runRanges?.vars?.velocity?.p98 },
    // the domain's centre at the water, and degrees per metre there (for the streaks' width on screen)
    domainCentre: { get: () => {
      if (!app.mesh) return null;
      const [w, s, e, n] = meshBounds(app.mesh), lat = (s + n) / 2, k = 180 / Math.PI / 6371000;
      return { lon: (w + e) / 2, lat, h: (finiteMedian(app.mesh.base) || 0) + app.offset, dlon: k / Math.cos(lat * Math.PI / 180), dlat: k };
    } },
  });
  let flow = null;          // (created at boot, after the controls)
  let buildings = null;                  // flooded buildings (buildingsctl.js), after init
  let inputs = null;                     // the run's inputs (inputsctl.js), after init
  let featurePopup = null;               // a clicked feature's properties (featurepopup.js), after init
  /** Colours of the cumulative volume lines (the dataviz categorical steps of plot.js SERIES_COLORS). */
  const VOLUME_COLORS = { rain: '#3987e5', sources: '#199e70', boundary: '#d95926', other: '#9085e9', clamp: '#e66767',
                          domain: '#c98500', balance: '#d2e3ec' };

  async function setBoat(on) {
    on = !!on && !!engine.capabilities?.boat;
    if (on && !app.depth) { log('Boat mode: show a frame first.', 'warn'); on = false; }
    try {
      if (on) await engine.startBoat(boatView); else engine.stopBoat?.();
    } catch (e) {
      log(`Boat mode: ${e.message || e}`, 'err');
      engine.stopBoat?.(); on = false;
    }
    app.boat = on; status.boat = on;
    $('boat-btn').classList.toggle('active', on);
    $('boat-btn').setAttribute('aria-pressed', String(on));
    if (document.activeElement === $('boat-btn')) $('boat-btn').blur();     // (space would press it again)
    return on;
  }

  // -------------------------------------------------------------------------
  // Date and sun (GlobeViewer plan B2, B3): the run's start date and time
  // (--start-time, /api/info start_time, UTC) or one set here, dates in UTC or
  // the local time at the run, and the sun placed for the time shown
  // -------------------------------------------------------------------------

  /** How often the sun may move while playing (ms of wall time): cheap enough at 4 Hz. */
  const SUN_INTERVAL_MS = 250;

  const calKey = () => `flooda5.start:${app.info?.source || app.info?.label || ''}`;

  /** The start (ms) the page uses and where it comes from: ?start=, this browser, the run, or none. */
  function refreshCalendar() {
    const c = app.cal;
    c.fileStart = parseStartTime(app.info?.start_time ?? '');
    const saved = store.get(calKey());
    c.userStart = saved ? parseStartTime(saved) : null;
    c.start = c.urlStart ?? c.userStart ?? c.fileStart;
    c.source = c.start === null ? 'none' : c.urlStart !== null ? 'address' : c.userStart !== null ? 'browser' : 'run';
    status.calendar = { start: c.start === null ? null : isoUtc(c.start), source: c.source,
                        run: app.info?.start_time ?? null, zone: zoneName() };
    const inp = $('start-time');
    if (document.activeElement !== inp) inp.value = c.start === null ? '' : inputValueUtc(c.start);
    const el = $('start-source');
    el.classList.toggle('unset', c.start === null);
    el.textContent = {
      none: 'The run has no start time: set one to show dates and place the sun.',
      run: 'From the run (--start-time).',
      browser: c.fileStart === null ? 'Set in this browser for this file.' : `Set in this browser (the run's: ${formatDate(c.fileStart)}).`,
      address: 'From the page address (?start=).',
    }[c.source];
    $('start-reset').hidden = c.source !== 'browser' && c.source !== 'address';
    updateTimeline();
    refreshRunTab();
    sunUpdate(true);
  }

  /** The start set in the input (UTC), kept for this file in this browser; empty: forget it. */
  function setStart(text) {
    const c = app.cal;
    c.urlStart = null;                                   // (a choice here replaces ?start=)
    const ms = text ? parseStartTime(text, { assumeUtc: true }) : null;
    if (text && ms === null) { log(`Start: not a date and time (${text})`, 'warn'); refreshCalendar(); return false; }
    store.set(calKey(), ms === null || ms === c.fileStart ? '' : isoUtc(ms));
    refreshCalendar();
    return true;
  }

  /** The domain's centre (the sun and the local time zone are worked out there). */
  function setCalendarCentre() {
    if (!app.mesh) return;
    const [w, s, e, n] = meshBounds(app.mesh);
    app.cal.centre = { lon: (w + e) / 2, lat: (s + n) / 2 };
    app.sun.applied = null;                              // (another place: placed again)
    resolveZone();
    sunUpdate(true);
  }

  function zoneName() {
    const z = app.cal.zone;
    return z === 'UTC' ? 'UTC' : typeof z === 'object' ? z.label : z;
  }

  /**
   * The time zone dates are shown in: UTC, or the local time at the domain's
   * centre — its IANA zone (tz-lookup, loaded from cfg.tzlookup_url when first
   * asked for) shown through Intl.DateTimeFormat; without the lookup, the
   * longitude's offset (15° an hour, no daylight saving), said in the log.
   */
  async function resolveZone() {
    const c = app.cal, mode = $('time-zone').value;
    const job = ++c.zoneJob;
    let zone = 'UTC';
    if (mode === 'local' && c.centre) {
      const { lon, lat } = c.centre;
      try {
        if (!app.cfg?.tzlookup_url) throw new Error('no tzlookup_url in the configuration');
        c.tzLookup ??= import(app.cfg.tzlookup_url).then(m => m.default ?? m);
        const name = (await c.tzLookup)(lat, lon);
        if (!validZone(name)) throw new Error(`this browser does not know the zone ${name}`);
        zone = name;
      } catch (e) {
        c.tzLookup = null;
        const off = longitudeOffset(lon);
        zone = { offset: off, label: offsetLabel(off, { short: true }) };
        log(`Time zone lookup unavailable (${e.message || e}): local time is ${zone.label}, from the longitude`, 'warn');
      }
    }
    if (job !== c.zoneJob) return;
    c.zone = zone;
    $('time-zone').title = `Dates shown in ${zoneName()}`;
    if (status.calendar) status.calendar.zone = zoneName();
    updateTimeline();
    refreshRunTab();
    sunUpdate(true);
  }

  /** Date of simulation time t (s) in the zone shown, or null without a start. */
  function dateText(t, opts) {
    const ms = dateAt(app.cal.start, t);
    return ms === null ? null : formatDate(ms, app.cal.zone, opts);
  }

  function refreshRunTab() {
    if (app.tab === 'run' && app.run) setPane('tab-run', renderRun(app.run, runDates(), inputRows()));
  }

  /** The Run tab's dates (info.js renderRun). */
  function runDates() {
    const c = app.cal;
    return { start: c.start === null ? null : formatDate(c.start, c.zone, { seconds: true }),
             utc: c.start === null ? null : formatDate(c.start, 'UTC', { seconds: true }),
             source: c.source, at: t => dateText(t) };
  }

  /** The simulation time shown (s): the play clock while playing, else the frame (or blend) shown. */
  function shownTime() {
    const f = app.frames.at(app.current);
    if (!f) return null;
    if (isTimeless(app.varName)) return f.t;
    const it = app.interp;
    return app.playing && it.clock != null ? it.clock : it.t ?? f.t;
  }

  /** The sun's date (ms) for the mode: the time shown, a fixed date, or null (default light). */
  function sunDate() {
    const m = app.sun.mode;
    if (m === 'fixed') return Number.isFinite(app.sun.fixed) ? app.sun.fixed : null;
    if (m === 'sim') return dateAt(app.cal.start, shownTime());
    return null;
  }

  /** Place the sun (at most every SUN_INTERVAL_MS while the time moves; `force`: now). */
  function sunUpdate(force = false) {
    const s = app.sun, now = performance.now();
    if (!force && now - s.last < SUN_INTERVAL_MS) {
      s.timer ??= setTimeout(() => { s.timer = null; sunUpdate(true); }, SUN_INTERVAL_MS - (now - s.last));
      return;
    }
    if (s.timer) { clearTimeout(s.timer); s.timer = null; }
    s.last = now;
    const c = app.cal, ms = sunDate();
    let text;
    if (!engine.setSunPosition) text = 'This engine has no sun to place.';
    else if (!c.centre) text = '';                     // (no mesh yet: nothing to light, the engine may not be up)
    else if (ms === null) {
      if (s.applied !== 'default') { engine.setSunPosition(null); s.applied = 'default'; }
      text = s.mode === 'sim' && c.start === null ? 'Default lighting (no start time).' : 'Default lighting.';
      status.sun = { mode: s.mode, date: null };
    } else {
      const p = sunPosition(ms, c.centre.lon, c.centre.lat);
      if (s.applied !== ms) {
        engine.setSunPosition({ date: new Date(ms), lon: c.centre.lon, lat: c.centre.lat,
                                azimuth: p.azimuth, elevation: p.elevation });
        s.applied = ms;
      }
      text = `Sun ${p.elevation >= 0 ? `${p.elevation.toFixed(1)}° up` : `${(-p.elevation).toFixed(1)}° below the horizon`}, ` +
             `${compassPoint(p.azimuth)} (${p.azimuth.toFixed(0)}°) — ${formatDate(ms, c.zone)}`;
      status.sun = { mode: s.mode, date: isoUtc(ms), azimuth: p.azimuth, elevation: p.elevation,
                     lon: c.centre.lon, lat: c.centre.lat };
    }
    $('sun-info').textContent = text;
    // the closed section's title: the date of the time shown (or the start; none: said so)
    setFoldStatus($('time-status'), c.start === null ? 'no start time'
      : dateText(shownTime() ?? 0) ?? formatDate(c.start, c.zone));
  }

  /** The sun's mode ('sim' | 'fixed' | 'default') and fixed date (ms), kept in this browser. */
  function setSunMode(mode, fixed) {
    const s = app.sun;
    if (!['sim', 'fixed', 'default'].includes(mode)) mode = 'sim';
    if (fixed !== undefined && Number.isFinite(fixed)) s.fixed = fixed;
    if (mode === 'fixed' && !Number.isFinite(s.fixed)) s.fixed = sunDate() ?? app.cal.start ?? Math.round(Date.now() / 60000) * 60000;
    s.mode = mode;
    $('sun-mode').value = mode;
    $('sun-fixed-row').hidden = mode !== 'fixed';
    if (Number.isFinite(s.fixed) && document.activeElement !== $('sun-fixed')) $('sun-fixed').value = inputValueUtc(s.fixed);
    store.set('flooda5.sun', JSON.stringify({ mode, fixed: Number.isFinite(s.fixed) ? isoUtc(s.fixed) : null }));
    sunUpdate(true);
  }

  function wireCalendar() {
    const q = new URLSearchParams(location.search);
    const qs = q.get('start');
    if (qs) {
      app.cal.urlStart = parseStartTime(qs, { assumeUtc: true });
      if (app.cal.urlStart === null) log(`?start=: not a date and time (${qs})`, 'warn');
    }
    $('time-zone').value = store.get('flooda5.timezone') === 'local' ? 'local' : 'utc';
    let saved = {};
    try { saved = JSON.parse(store.get('flooda5.sun') || '{}') || {}; } catch { saved = {}; }
    const fixed = parseStartTime(saved.fixed ?? '');
    app.sun.fixed = fixed ?? NaN;
    app.sun.mode = ['sim', 'fixed', 'default'].includes(saved.mode) ? saved.mode : 'sim';
    $('sun-mode').value = app.sun.mode;
    $('sun-fixed-row').hidden = app.sun.mode !== 'fixed';
    if (fixed !== null) $('sun-fixed').value = inputValueUtc(fixed);
    $('start-time').onchange = () => setStart($('start-time').value);
    $('start-reset').onclick = () => { app.cal.urlStart = null; store.set(calKey(), ''); refreshCalendar(); };
    $('time-zone').onchange = () => { store.set('flooda5.timezone', $('time-zone').value); resolveZone(); };
    $('sun-mode').onchange = () => setSunMode($('sun-mode').value);
    $('sun-fixed').onchange = () => {
      const ms = parseStartTime($('sun-fixed').value, { assumeUtc: true });
      if (ms !== null) setSunMode('fixed', ms);
    };
  }

  // -------------------------------------------------------------------------
  // Scripting interface and boot
  // -------------------------------------------------------------------------

  window.__flooda5api = {
    engine,                    // for debugging from the console
    flyTo: (lon, lat, height, headingDeg = 0, pitchDeg = -35) => engine.flyTo(lon, lat, height, headingDeg, pitchDeg),
    home: () => flyHome(0),
    showFrame: i => { setLive(false); return showFrame(i < 0 ? app.frames.length + i : i); },
    setBasemap: name => setBasemap(name),
    setOffset: v => setOffset(v),
    calibrate: (opts) => calibrateOffset(opts),               // {view: true}: from the cells in view
    offsetSamples: () => app.offsetSamples ?? null,
    setVar: name => { $('var').value = name; $('var').onchange(); },
    setDisplay: (mode, exag) => {
      $('display-mode').value = String(mode); $('display-mode').onchange();
      if (exag) { $('exag').value = String(exag); $('exag').oninput(); }
    },
    setBed: on => setBed(on),
    setBorders: on => { $('show-borders').checked = !!on; $('show-borders').onchange(); },
    setPalette: name => setPalette(name),
    setBedPalette: name => setBedPalette(name),
    palettes: paletteApi,      // user palettes and the editor (palette-editor.js)
    setBedStyle: ({ mode, min, max, alpha } = {}) => {
      if (alpha !== undefined) $('bed-opacity').value = String(alpha);
      if (mode === 'fixed' && Number.isFinite(min) && Number.isFinite(max) && max > min) {
        app.bedRange = { mode, min, max }; $('bed-range-mode').value = 'fixed';
      } else if (mode === 'auto') { app.bedRange.mode = 'auto'; $('bed-range-mode').value = 'auto'; }
      applyBedStyle();
    },
    showTab: name => showTab(name),
    addToPlot: i => addToPlot(i),                       // cell index (0-based, mesh order)
    addToPlotAt: (lon, lat) => addToPlot(app.locator ? app.locator.find(lon, lat) : -1),
    removeFromPlot: i => removeFromPlot(i),
    closePlot: () => closePlot(),
    setPlotVar: name => { $('plot-var').value = name; return $('plot-var').onchange(); },
    setPlotDock: dock => setPlotDock(dock),
    plotCsv: () => plotCsv(),
    plotPick: t => goToTime(t),
    inputs: {                  // the run's inputs (inputsctl.js): the record, the markers on screen, a hit, plots
      record: () => inputs?.inp ?? null,
      markers: () => (inputs?.markers || []).map(m => ({ index: m.index, kind: m.kind, at: engine.project(m.lon, m.lat, m.h) })),
      hit: (x, y) => { const h = inputs?.hit(x, y); return h ? { type: h.type, source: h.source?.index ?? null, side: h.k ?? null } : null; },
      plot: (kind, k) => plotInput(kind, k),
      showSides: on => { $('in-sides').checked = !!on; return $('in-sides').onchange(); },
    },
    markers: () => Array.from($('markers').children, el => ({ cell: +el.dataset.cell, shown: !el.hidden,
                                                               x: parseFloat(el.style.left), y: parseFloat(el.style.top) })),
    rightClick: (x, y) => { const r = engine.canvas.getBoundingClientRect(); openCtxMenu(r.left + x, r.top + y, x, y); },
    setRangeMode: mode => { $('range-mode').value = mode; $('range-mode').onchange(); },
    setHazard: p => setHazard(p || {}),
    hover: (x, y) => { const r = engine.canvas.getBoundingClientRect(); pick(x, y, r.left + x, r.top + y); return $('cursor-pos').textContent; },
    setSmooth: (target, on) => setSmooth(target === 'bed' ? 'bed' : 'water', on),
    // shading of the smooth surface: true/false, or 0 off, 1 smooth (slopes at the vertices), 2 facets (0.8.14)
    setShading: (target, mode) => setShade(target === 'bed' ? 'bed' : 'water', mode),
    setSmoothPlayback: on => setSmoothPlay(on),
    showBlend: p => showBlend(p),            // a position between frames, blended, paused
    stop: () => stopPlay(),
    openFile: file => openRun(file),                      // a File (tests: from an <input type=file>)
    openUrl: url => openRun(resolveRunUrl(url, location.href)),
    remoteStats: () => (app.source ? app.source.stats() : null),
    localFetch: path => (app.source ? app.source.fetch(path).then(async r => ({ status: r.status,
                                       body: r.headers.get('Content-Type')?.startsWith('application/json') ? await r.json()
                                           : Array.from(new Uint8Array(await r.arrayBuffer())) })) : null),
    setClassed: on => setClassed(!!on),
    setBreaks: text => setBreaks(text),
    vars: () => availableVars(),
    setDepthBias: f => app.water?.setStyle({ depthBias: f }),
    play: () => startPlay(),
    flow: {                    // flow tracing (engines with capabilities.flow): set({on, density, speed, trail}), state()
      set: o => flow?.set(o || {}), state: () => flow?.state() ?? null, clear: () => flow?.api().clear(),
      layer: () => flow?.api().layer(),
    },
    boat: {                    // boat mode (engines with capabilities.boat)
      start: () => setBoat(true),
      stop: () => setBoat(false),
      state: () => engine.boatState?.() ?? null,
      input: inp => engine.boat?.setInput(inp),         // {throttle, steer}, or null for the keys
      camera: c => engine.boat?.setCamera(c || {}),      // {dist, pitch, yaw}
    },
    tilesLoaded: () => engine.tilesLoaded(),
    featureInfo: {             // a feature's metadata (engines with capabilities.featureInfo; canvas pixels)
      pick: (x, y) => engine.pickFeature?.(x, y) ?? null,
      click: (x, y) => { const r = engine.canvas.getBoundingClientRect(); return featurePopup?.click(r.left + x, r.top + y, x, y); },
      state: () => featurePopup?.state() ?? null,
      close: () => featurePopup?.close(),
    },
    calendar: {                // the start (ISO 8601; null: forget the one set here), the zone ('utc' | 'local')
      setStart: iso => setStart(iso ?? ''),
      setZone: z => { $('time-zone').value = z === 'local' ? 'local' : 'utc'; return $('time-zone').onchange(); },
      state: () => ({ ...status.calendar, label: $('time-label').textContent }),
    },
    sun: {                     // set({mode: 'sim' | 'fixed' | 'default', at: ISO 8601}), state()
      set: ({ mode, at } = {}) => setSunMode(mode ?? app.sun.mode, at ? parseStartTime(at, { assumeUtc: true }) ?? undefined : undefined),
      state: () => ({ ...status.sun, text: $('sun-info').textContent }),
    },
    wetCell: () => {           // the deepest cell, for pointing the camera
      if (!app.depth) return null;
      let best = -1, bd = -1;
      for (let i = 0; i < app.depth.length; i++) if (app.depth[i] > bd) { bd = app.depth[i]; best = i; }
      return best < 0 ? null : { index: best, depth: bd, lon: app.centres.lon[best], lat: app.centres.lat[best],
                                 level: app.mesh.base[best] + bd, bed: app.mesh.elevation[best] };
    },
  };

  window.addEventListener('error', e => status.errors.push(String(e.message || e)));
  window.addEventListener('unhandledrejection', e => status.errors.push(String(e.reason?.message || e.reason)));

  (async () => {
    wireControls();
    wireCalendar();
    populateHazard();
    $('show-borders').checked = store.get('flooda5.borders') === '1';
    for (const t of ['water', 'bed']) {
      app.smooth[t] = store.get(`flooda5.smooth.${t}`) === '1';
      $(`smooth-${t}`).checked = app.smooth[t];
      const sh = store.get(`flooda5.shade.${t}`);
      app.shade[t] = sh === null ? SHADE.smooth : +sh;
      $(`shade-${t}`).checked = app.shade[t] !== SHADE.off;
      $(`shade-${t}`).disabled = !app.smooth[t];
    }
    status.shade = { ...app.shade };
    setSmoothPlay(store.get('flooda5.smoothPlay') !== '0', false);
    app.plot.dock = store.get('flooda5.plot.dock') === 'right' ? 'right' : 'bottom';
    const bo = +store.get('flooda5.bed.opacity');
    if (bo >= 0.1 && bo <= 1) $('bed-opacity').value = String(bo);
    try {
      try {
        app.cfg = await fetchJson('/api/config');
      } catch (e) {
        // no server (a static web host): local files only
        app.cfg = await standaloneConfig();
        app.standalone = true; status.standalone = true;
      }
      if (app.cfg.version) $('app-version').textContent = String(app.cfg.version);
      const q = new URLSearchParams(location.search);
      app.autoplay = q.has('autoplay') ? !['0', 'false', 'no'].includes(q.get('autoplay')) : !!app.cfg.autoplay;
      if (app.cfg.protocol !== PROTOCOL) log(`Server protocol ${app.cfg.protocol}, viewer ${PROTOCOL}`, 'warn');
      await initPalettes({ store, fetchJson, log, onChange: () => { applyVar(); applyBedStyle(); },
                           onPick: (target, id) => (target === 'bed' ? setBedPalette(id) : setPalette(id)) });
      await engine.init($('viewer'), app.cfg, log);
      status.webgl2 = engine.webgl2;
      $('boat-btn').hidden = !engine.capabilities?.boat;
      flow = new FlowController(engine, flowView, { log, store });
      buildings = new BuildingsController({ engine, $, log, fetchJson, loadChart, goToTime,
                                            frameIndex: () => (app.target >= 0 ? app.target : app.current),
                                            frameTime: () => app.frames.at(app.target >= 0 ? app.target : app.current)?.t ?? NaN,
                                            tileset: () => buildingsTileset(),
                                            offset: () => app.offset, info: () => app.info });
      inputs = new InputsController({ engine, $, log, fetchJson, store,
        view: { mesh: () => app.mesh, centres: () => app.centres, offset: () => app.offset,
                times: () => app.frames.frames.map(f => f.t), live: () => app.mode !== 'replay' && !app.complete },
        onPlot: (kind, k) => plotInput(kind, k),
        onChange: () => {
          if (!$('plot').hidden) { populatePlotVars(); drawPlot(); }
          refreshRunTab();
        } });
      Object.defineProperty(status, 'inputs', { get: () => inputs?.status ?? null, enumerable: true });
      featurePopup = new FeaturePopup({ engine, anchor: $('ctx-menu'), buildings: () => buildings, log });
      status.engine = engine.name;          // with its version, once loaded
      $('engine-label').textContent = engine.name;
      log(engine.name);
      setupPicking();
      setupContextMenu();
      await populateBasemaps();
      const want = q.get('basemap') || app.cfg.default_basemap || engine.defaultBasemap(app.cfg);
      await setBasemap(want, q.get('terrain') || app.cfg.default_terrain || undefined);
      // ?file=URL: a file on a web server (0.8.15), instead of the server's run
      const fileParam = q.get('file');
      const fileUrl = fileParam ? resolveRunUrl(fileParam, location.href) : null;
      if (fileParam && !fileUrl) log(`?file=: not a link to open (${fileParam})`, 'warn');
      const opened = fileUrl ? await openRun(fileUrl) : false;
      if (!opened && (app.standalone || app.cfg.no_data)) {
        status.state = 'ready'; refreshStatus();
        $('run-label').textContent = 'no run open';
        showOpenPrompt(true);
        log(app.standalone ? 'No server: open a FloodA5 output file from this computer or a link.'
                           : 'Started without a run: open a FloodA5 output file from this computer or a link.');
      } else if (!opened) connectWs();
      requestAnimationFrame(tick);
      setInterval(updateCredits, 2000);
    } catch (e) {
      console.error(e);
      fatal(`The viewer could not start: ${e.message || e}`);
    }
  })();
}
