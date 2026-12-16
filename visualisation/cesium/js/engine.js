// engine.js — the CesiumJS engine for the globe viewer (the interface:
// viewer-common/js/app.js). CesiumJS is loaded at run time from the URL in
// /api/config (default: the pinned 1.147 release on cesium.com).

import { SurfaceLayer } from './water.js';
import { FlowLayer } from './flowlayer.js';
import { InputOverlay } from './inputs.js';
import { OsmBuildingsLayer } from './osmbuildings.js';
import { imageryProvider, terrainProvider } from './layers.js';
import { parseSelection, selectionName, selectionDatum, isImagery, isTileset, attributionHtml } from '../../viewer-common/js/basemaps.js';
import { tilesetLayers, layerOfTile } from '../../viewer-common/js/tilelayers.js';

// memory for a local 3D tileset's tiles, MB (?tilesmb=): a textured city tileset needs
// well over the libraries' defaults (3d-tiles-renderer ~430 MB, then it loads nothing
// finer, e.g. the buildings' textured walls and roofs; CesiumJS 512 + 512 MB)
const TILESET_CACHE_MB = Number(new URLSearchParams(location.search).get('tilesmb')) || 2048;
/**
 * Flooded buildings: how much of a building's colour (buildings.js) is mixed over its own
 * (Cesium3DTileColorBlendMode.MIX; one amount for the whole tileset, so a colour's alpha
 * is not used: a dry building's light grey is mixed as strongly as a flooded one's class).
 */
const FLOOD_MIX = 0.85;

function loadCesium(base) {
  window.CESIUM_BASE_URL = base;
  const css = document.createElement('link');
  css.rel = 'stylesheet'; css.href = `${base}Widgets/widgets.css`;
  document.head.appendChild(css);
  return new Promise((resolve, reject) => {
    const s = document.createElement('script');
    s.src = `${base}Cesium.js`;
    s.onload = () => (window.Cesium ? resolve(window.Cesium) : reject(new Error('Cesium did not load')));
    s.onerror = () => reject(new Error(`cannot load CesiumJS from ${base}`));
    document.head.appendChild(s);
  });
}

export class CesiumEngine {
  constructor() {
    this.name = 'CesiumJS';
    this.viewer = null;
    this.tileset = null;
    this.cfg = null;
    this.webgl2 = null;
    // flow tracing (./flowlayer.js); flooded buildings; the inputs' markers and sides (./inputs.js)
    this.capabilities = { flow: true, buildings: true, inputs: true, tileLayers: true, featureInfo: true, osmBuildings: true };
    this.inputs = null;
  }

  async init(container, cfg, log) {
    this.cfg = cfg; this.log = log;
    const C = await loadCesium(cfg.cesium_url);
    this.name = `CesiumJS ${C.VERSION}`;
    C.Ion.defaultAccessToken = cfg.ion_token || '';
    const viewer = new C.Viewer(container, {
      baseLayer: false,
      terrainProvider: new C.EllipsoidTerrainProvider(),
      baseLayerPicker: false, geocoder: false, homeButton: false, sceneModePicker: false,
      navigationHelpButton: false, animation: false, timeline: false, fullscreenButton: false,
      infoBox: false, selectionIndicator: false,
      contextOptions: { requestWebgl1: false },
    });
    const scene = viewer.scene;
    this.webgl2 = !!scene.context.webgl2;
    if (!this.webgl2) throw new Error('This viewer needs WebGL 2.');
    scene.globe.baseColor = C.Color.fromCssColorString('#1b2731');
    scene.pickTranslucentDepth = true;
    scene.screenSpaceCameraController.enableCollisionDetection = true;
    scene.debugShowFramesPerSecond = new URLSearchParams(location.search).has('fps');
    this.viewer = viewer;
    this.canvas = scene.canvas;
    // the default light (setSunPosition(null)): the clock at the page's opening, the globe unlit
    viewer.clock.shouldAnimate = false;
    const g = scene.globe;
    this._light0 = { time: C.JulianDate.clone(viewer.clock.currentTime), lighting: g.enableLighting,
                     fadeOut: g.lightingFadeOutDistance, fadeIn: g.lightingFadeInDistance };
  }

  /**
   * The sun for a date (app.js, viewer-common/js/sun.js): `{date, …}` or null
   * (the default light). CesiumJS places the sun itself from the scene's
   * clock (its sky, atmosphere and the light of 3D tilesets follow it): the
   * clock is set to the date, and the globe lit by it — near the ground too
   * (CesiumJS fades the globe's day/night shading out below 10 000 km by
   * default): night is dimmer, daylight full once the sun is a few degrees up.
   */
  setSunPosition(sun) {
    const C = window.Cesium, v = this.viewer;
    if (!v) return;
    const g = v.scene.globe, l0 = this._light0;
    if (sun) {
      v.clock.currentTime = C.JulianDate.fromDate(sun.date);
      g.enableLighting = true;
      g.lightingFadeOutDistance = 1; g.lightingFadeInDistance = 2;     // (shaded at every distance)
    } else {
      v.clock.currentTime = C.JulianDate.clone(l0.time);
      g.enableLighting = l0.lighting;
      g.lightingFadeOutDistance = l0.fadeOut; g.lightingFadeInDistance = l0.fadeIn;
    }
    v.clock.shouldAnimate = false;
    v.scene.requestRender();
  }

  _google() { return !!(this.cfg.ion_token || this.cfg.google_key); }

  // Basemaps (0.9.5): imagery from basemaps.json (or the Google 3D tiles) on
  // terrain from basemaps.json (or Cesium World Terrain, or flat).
  setCatalog(entries) { this.catalog = new Map(entries.map(e => [e.id, e])); }

  builtins(cfg) {
    const ion = !!cfg.ion_token, google = !!(cfg.ion_token || cfg.google_key);
    const why = 'needs a Cesium ion token (FLOODA5_CESIUM_ION_TOKEN)';
    return [
      { role: 'imagery', value: 'google3d', label: 'Google Photorealistic 3D', available: google,
        reason: google ? '' : `${why} or a Google key (FLOODA5_GOOGLE_TILES_KEY)`, group: '3D tiles' },
      { role: 'imagery', value: 'none', label: 'None', group: 'Built-in' },
      { role: 'terrain', value: 'flat', label: 'None (flat)', group: 'Built-in' },
      { role: 'terrain', value: 'cesium-world-terrain', label: 'Cesium World Terrain', available: ion,
        reason: ion ? '' : why, group: 'Built-in' },
    ];
  }

  support() { return ''; }        // every kind of basemaps.json (Terrarium, Terrain-RGB: layers.js)

  /** The heights of a built-in, or of a 3D tileset of basemaps.json (its own heights). */
  builtinDatum(id) {
    if (id === 'google3d' || id === 'cesium-world-terrain') return 'ellipsoid';
    const e = this.catalog?.get(id);
    return isTileset(e) ? e.heights : undefined;
  }

  defaultBasemap(cfg) { return cfg.ion_token || cfg.google_key ? 'google3d' : 'osm'; }

  /** The terrain of the old 'terrain' basemap (terrain + OSM, before 0.9.5). */
  defaultTerrain(cfg) { return cfg.ion_token ? 'cesium-world-terrain' : 'terrarium'; }

  /** Whether the basemap's heights are 3D tiles (buildings, trees): the Google tiles or a 3D tileset. */
  photoreal(name) {
    const { imagery } = parseSelection(name);
    return imagery === 'google3d' || isTileset(this.catalog?.get(imagery));
  }

  /** Whether terrain can be chosen under the basemap: not under the Google tiles (they cover the globe). */
  allowsTerrain(name) { return parseSelection(name).imagery !== 'google3d'; }

  /** The height reference of a basemap: 'ellipsoid' (heights above WGS84), 'geoid' or 'flat'. */
  heightDatum(name) { return selectionDatum(name, [...(this.catalog?.values() || [])], id => this.builtinDatum(id)); }

  /**
   * Basemap layers are created once and then shown or hidden, never removed:
   * destroying an imagery layer while CesiumJS still has work queued for it
   * (reprojection of its tiles) fails inside the render loop (seen switching
   * from OpenStreetMap to the Google tiles: "e._va is undefined").
   */
  async setBasemap(name) {
    const C = window.Cesium, viewer = this.viewer, scene = viewer.scene;
    let { imagery, terrain } = parseSelection(name);
    if (imagery === 'google3d' && !this._google()) imagery = 'osm';
    if (terrain === 'cesium-world-terrain' && !this.cfg.ion_token) terrain = 'flat';
    const entry = id => { const e = this.catalog?.get(id); return e && e.available !== false ? e : null; };
    if (imagery !== 'google3d' && imagery !== 'none' && !entry(imagery)) imagery = entry('osm') ? 'osm' : 'none';
    if (terrain !== 'flat' && terrain !== 'cesium-world-terrain' && !entry(terrain)) terrain = 'flat';
    // load what the new basemap needs before changing what is shown
    let tileset = null, terrainProv = null;
    this._terrains ??= new Map();
    this._tilesets ??= new Map();
    // a 3D tileset of basemaps.json: over the globe, with its base imagery and the chosen terrain
    const local = isTileset(entry(imagery)) ? entry(imagery) : null;
    const base = local?.base && isImagery(entry(local.base)) ? local.base : null;
    if (local) {
      if (!this._tilesets.has(imagery)) {
        const p = C.Cesium3DTileset.fromUrl(new URL(local.url, location.href).href,
          { enableCollision: true, cacheBytes: 0.75 * TILESET_CACHE_MB * 1e6, maximumCacheOverflowBytes: 0.25 * TILESET_CACHE_MB * 1e6 })
          .then(t => {
            t.show = false; scene.primitives.add(t);
            t.tileVisible.addEventListener(tile => this._colourTile(tile));   // flooded buildings, layers shown
            return t;
          });
        this._tilesets.set(imagery, p.catch(e => { this._tilesets.delete(imagery); throw e; }));
      }
      tileset = await this._tilesets.get(imagery);
    }
    if (imagery === 'google3d') {
      this._google3d ??= C.createGooglePhotorealistic3DTileset(
        this.cfg.google_key ? { key: this.cfg.google_key, onlyUsingWithGoogleGeocoder: true }
                            : { onlyUsingWithGoogleGeocoder: true },
        { enableCollision: true }).then(t => { t.show = false; scene.primitives.add(t); return t; })
        .catch(e => { this._google3d = null; throw e; });
      tileset = await this._google3d;
    }
    if (imagery !== 'google3d' && terrain !== 'flat') {
      if (!this._terrains.has(terrain)) {
        const p = terrain === 'cesium-world-terrain' ? C.createWorldTerrainAsync() : terrainProvider(C, entry(terrain));
        this._terrains.set(terrain, p.catch(e => { this._terrains.delete(terrain); throw e; }));
      }
      terrainProv = await this._terrains.get(terrain);
    }
    this._ellipsoid ??= new C.EllipsoidTerrainProvider();
    this._imagery ??= new Map();
    const drape = local ? base : imagery;           // the imagery on the globe
    if (drape && drape !== 'google3d' && drape !== 'none' && !this._imagery.has(drape)) {
      this._imagery.set(drape, viewer.imageryLayers.addImageryProvider(imageryProvider(C, entry(drape))));
    }
    const wantTerrain = terrainProv || this._ellipsoid;
    if (viewer.terrainProvider !== wantTerrain) viewer.terrainProvider = wantTerrain;
    for (const [id, layer] of this._imagery) layer.show = id === drape;
    scene.globe.show = imagery !== 'google3d';
    scene.globe.depthTestAgainstTerrain = !!terrainProv;
    this._google3d?.then(t => { t.show = imagery === 'google3d'; }).catch(() => {});
    for (const [id, p] of this._tilesets) p.then(t => { t.show = id === imagery; }).catch(() => {});
    this.tileset = tileset;
    this.localTileset = local ? tileset : null;
    // a local tileset's attribution (basemaps.json, or its attribution.json / ATTRIBUTION.md):
    // a credit on screen while it is shown (its glTF copyrights, if any, CesiumJS adds itself)
    const cd = viewer.creditDisplay;
    if (this._localCredit) { cd.removeStaticCredit(this._localCredit); this._localCredit = null; }
    if (local?.attribution) { this._localCredit = new C.Credit(attributionHtml(local), true); cd.addStaticCredit(this._localCredit); }
    this.terrainId = imagery === 'google3d' ? 'flat' : terrain;
    return selectionName({ imagery, terrain: this.terrainId });
  }

  credits() { return ''; }      // CesiumJS shows its own credits

  /**
   * Flooded buildings (buildings.js): `fn(featureId)` → [r, g, b, a] (0–255) or null for each
   * feature of a local tileset (its property `feature_id`, EXT_structural_metadata), mixed
   * over its own colours (FLOOD_MIX); null `fn`: their own colours again. Applied to each
   * tile as it is drawn next (tileVisible), once per colouring.
   */
  setBuildingColours(fn) {
    const C = window.Cesium;
    this._buildingFn = fn || null;
    this._buildingVersion = (this._buildingVersion ?? 0) + 1;
    for (const p of this._tilesets?.values() ?? []) {
      p.then(t => { t.colorBlendMode = C.Cesium3DTileColorBlendMode.MIX; t.colorBlendAmount = FLOOD_MIX; }).catch(() => {});
    }
    this.viewer.scene.requestRender();
  }

  /**
   * The layers of the local 3D tileset shown ([{id, label}], tilelayers.js); [] for
   * other basemaps or a tileset of one piece.
   */
  async tilesetLayers() {
    const t = this.localTileset;
    if (!t?.root) return [];
    return tilesetLayers((t.root.children || []).map(c => ({ extras: c.extras, uri: c._header?.content?.uri })));
  }

  /**
   * Hide the local tileset's layers in `hidden` (a Set of ids), show the others: the
   * features of each tile as it is drawn next (tileVisible), once per change.
   */
  setTilesetLayers(hidden) {
    this._hiddenLayers = new Set(hidden || []);
    this._layersVersion = (this._layersVersion ?? 0) + 1;
    this.viewer.scene.requestRender();
  }

  _colourTile(tile) {
    const c = tile.content;
    if (!c) return;
    const bv = this._buildingVersion ?? 0, lv = this._layersVersion ?? 0;
    if (c._flooda5Version !== bv) { c._flooda5Version = bv; this._colourContent(c); }
    if (c._flooda5Layers !== lv) {
      c._flooda5Layers = lv;
      const layer = layerOfTile(tile, tile.tileset?.root, t => ({ extras: t.extras, uri: t._header?.content?.uri }));
      this._showContent(c, !(layer && this._hiddenLayers?.has(layer)));
    }
  }

  /**
   * The feature of the local 3D tileset under canvas pixel (x, y) and its metadata
   * (featureinfo.js), or null: `scene.pick` (the surfaces are not pickable) → a
   * Cesium3DTileFeature of that tileset, shown (a hidden layer's are not), its properties
   * (EXT_structural_metadata or a batch table), its layer from its tile, the schema's
   * descriptions. Not Google's photorealistic tiles (no useful metadata).
   */
  pickFeature(x, y) {
    const C = window.Cesium, t = this.localTileset;
    if (!t?.show) return null;
    let f;
    try { f = this.viewer.scene.pick(new C.Cartesian2(x, y)); } catch { return null; }
    if (!(f instanceof C.Cesium3DTileFeature) || (f.tileset ?? f.primitive) !== t || f.show === false) return null;
    const properties = {};
    for (const id of f.getPropertyIds?.() ?? []) {
      try { properties[id] = f.getProperty(id); } catch { /* unreadable: left out */ }
    }
    const descriptions = {};
    for (const cls of Object.values(t.schema?.classes ?? {})) {
      for (const [key, p] of Object.entries(cls?.properties ?? {})) {
        if (p?.description && !(key in descriptions) && key in properties) descriptions[key] = p.description;
      }
    }
    const tile = f.content?.tile;
    const layer = tile ? layerOfTile(tile, t.root, u => ({ extras: u.extras, uri: u._header?.content?.uri })) : null;
    return { source: '3D Tiles', layer, index: f.featureId, properties, descriptions };
  }

  // a content's features (and a composite's inner contents') shown or hidden
  _showContent(c, show) {
    for (const inner of c.innerContents ?? []) this._showContent(inner, show);
    if ((c._flooda5Shown ?? true) === show) return;
    c._flooda5Shown = show;
    const n = c.featuresLength ?? 0;
    for (let f = 0; f < n; f++) c.getFeature(f).show = show;
  }

  // one content (and a composite's inner contents): its features' ids once, then their colours
  _colourContent(c) {
    const C = window.Cesium, fn = this._buildingFn;
    for (const inner of c.innerContents ?? []) this._colourContent(inner);
    const n = c.featuresLength ?? 0;
    if (!n) return;
    if (c._flooda5Ids === undefined) {
      const ids = new Array(n);
      let any = false;
      for (let f = 0; f < n; f++) {
        let id = null;
        try { id = c.getFeature(f).getProperty('feature_id'); } catch { id = null; }
        ids[f] = typeof id === 'string' ? id : null;
        any ||= ids[f] !== null && ids[f].startsWith('bldg');
      }
      c._flooda5Ids = any ? ids : null;                 // buildings only
    }
    const ids = c._flooda5Ids;
    if (!ids) return;
    for (let f = 0; f < n; f++) {
      const rgba = fn && ids[f] ? fn(ids[f]) : null;
      c.getFeature(f).color = rgba ? C.Color.fromBytes(rgba[0], rgba[1], rgba[2], 255) : C.Color.WHITE;
    }
  }

  createSurface(mesh, opts) { return SurfaceLayer.create(this.viewer, mesh, opts); }

  /** Flow tracing: the trail texture drawn on `water` (flowlayer.js; opts {width, height, maxSegments}). */
  createFlowLayer(water, opts) { return new FlowLayer(this, water, opts); }

  /** The point sources ([{lon, lat, h, kind}] or null: none; ./inputs.js). */
  setInputMarkers(list) { (this.inputs ??= new InputOverlay(this.viewer)).setMarkers(list); }

  /** The boundary sides ({n, lonA, latA, lonB, latB, h, code, colors} or null: none; ./inputs.js). */
  setBoundaryLines(seg) { (this.inputs ??= new InputOverlay(this.viewer)).setLines(seg); }

  /** OpenStreetMap buildings (viewer-common/js/osm-buildings.js extrudeBuildings, or null: none; ./osmbuildings.js). */
  setOsmBuildings(g) { (this.osmBuildings ??= new OsmBuildingsLayer(this.viewer)).set(g); }

  /** Their colours: RGBA per building (Uint8Array; alpha 0: not drawn), or null: all hidden. */
  setOsmBuildingColours(rgba) { this.osmBuildings?.setColours(rgba); }

  maxTextureSize() { return this.viewer.scene.context._gl.getParameter(this.viewer.scene.context._gl.MAX_TEXTURE_SIZE); }

  flyToBounds([w, s, e, n], h, duration = 1.5) {
    const C = window.Cesium;
    const pts = [[w, s], [e, s], [e, n], [w, n], [(w + e) / 2, (s + n) / 2]].map(([x, y]) => C.Cartesian3.fromDegrees(x, y, h));
    const sphere = C.BoundingSphere.fromPoints(pts);
    this.viewer.camera.flyToBoundingSphere(sphere, {
      offset: new C.HeadingPitchRange(0, C.Math.toRadians(-40), Math.max(sphere.radius * 2.2, 500)),
      duration,
    });
  }

  flyTo(lon, lat, height, headingDeg = 0, pitchDeg = -35) {
    const C = window.Cesium;
    this.viewer.camera.flyTo({
      destination: C.Cartesian3.fromDegrees(lon, lat, height),
      orientation: { heading: C.Math.toRadians(headingDeg), pitch: C.Math.toRadians(pitchDeg), roll: 0 },
      duration: 0,
    });
  }

  pickLonLat(x, y) {
    const C = window.Cesium, scene = this.viewer.scene;
    const pos = new C.Cartesian2(x, y);
    let p = scene.pickPositionSupported ? scene.pickPosition(pos) : undefined;
    if (!C.defined(p)) p = this.viewer.camera.pickEllipsoid(pos);
    if (!C.defined(p)) return null;
    const c = C.Cartographic.fromCartesian(p);
    return { lon: C.Math.toDegrees(c.longitude), lat: C.Math.toDegrees(c.latitude) };
  }

  /** Canvas pixels of (lon, lat, h), or null when behind the globe or the camera. */
  project(lon, lat, h) {
    const C = window.Cesium, scene = this.viewer.scene;
    const p = C.Cartesian3.fromDegrees(lon, lat, h);
    this._occluder ??= new C.EllipsoidalOccluder(C.Ellipsoid.WGS84);
    this._occluder.cameraPosition = scene.camera.positionWC;
    if (!this._occluder.isPointVisible(p)) return null;
    const toWindow = C.SceneTransforms.worldToWindowCoordinates || C.SceneTransforms.wgs84ToWindowCoordinates;
    const w = toWindow(scene, p);
    return w && Number.isFinite(w.x) && Number.isFinite(w.y) ? { x: w.x, y: w.y } : null;
  }

  /**
   * The area of a local 3D tileset, [west, south, east, north] in degrees (its
   * root's bounding region, else the corners of its box, else its bounding
   * sphere); null for other basemaps. The offset is estimated from the cells inside it.
   */
  async basemapBounds() {
    const C = window.Cesium, t = this.localTileset;
    if (!t) return null;
    const bv = t.root?.boundingVolume, D = C.Math.toDegrees;
    if (bv?.rectangle) { const r = bv.rectangle; return [D(r.west), D(r.south), D(r.east), D(r.north)]; }
    const obb = bv?.boundingVolume;
    if (obb instanceof C.OrientedBoundingBox && C.OrientedBoundingBox.computeCorners) {
      const b = [Infinity, Infinity, -Infinity, -Infinity];
      for (const p of C.OrientedBoundingBox.computeCorners(obb)) {
        const c = C.Cartographic.fromCartesian(p);
        if (!c) continue;
        b[0] = Math.min(b[0], D(c.longitude)); b[1] = Math.min(b[1], D(c.latitude));
        b[2] = Math.max(b[2], D(c.longitude)); b[3] = Math.max(b[3], D(c.latitude));
      }
      if (Number.isFinite(b[0])) return b;
    }
    const sp = t.boundingSphere, c = sp && C.Cartographic.fromCartesian(sp.center);
    if (!c || !(sp.radius > 0)) return null;
    const dlat = D(sp.radius / 6371000), dlon = dlat / Math.cos(c.latitude);
    return [D(c.longitude) - dlon, D(c.latitude) - dlat, D(c.longitude) + dlon, D(c.latitude) + dlat];
  }

  async sampleBasemapHeights(points, surfaces, { view = false } = {}) {
    const C = window.Cesium;
    // a local tileset: only points under it (elsewhere scene.sampleHeight hits the globe,
    // its terrain or the bare ellipsoid, and would mix those heights in)
    const bb = this.localTileset ? await this.basemapBounds() : null;
    const under = p => !bb || (p.lon >= bb[0] && p.lon <= bb[2] && p.lat >= bb[1] && p.lat <= bb[3]);
    const cartos = points.map(p => C.Cartographic.fromDegrees(p.lon, p.lat));
    const tp = this.viewer.terrainProvider, scene = this.viewer.scene;
    if (view) {
      // the tiles shown now, at their current detail (the camera does not move)
      const exclude = surfaces.map(s => s.model).filter(Boolean);
      const out = Float64Array.from(cartos, (c, k) => {
        if (!under(points[k])) return NaN;
        const h = this.tileset ? scene.sampleHeight(c, exclude) : scene.globe.getHeight(c);
        return Number.isFinite(h) ? h : NaN;
      });
      out.cameraHeight = scene.camera.positionCartographic.height;
      return out;
    }
    const res = this.tileset
      ? await this.viewer.scene.sampleHeightMostDetailed(cartos.map((c, k) => under(points[k]) ? c : C.Cartographic.fromDegrees(0, 0, NaN)),
                                                         surfaces.map(s => s.model).filter(Boolean))
      : tp.availability ? await C.sampleTerrainMostDetailed(tp, cartos)
        // (Terrarium, Terrain-RGB: no availability; their finest level, at most 14)
        : await C.sampleTerrain(tp, Math.min(this.catalog?.get(this.terrainId)?.maxZoom ?? 14, 14), cartos);
    return Float64Array.from(res, (c, k) => (under(points[k]) && c && Number.isFinite(c.height) ? c.height : NaN));
  }

  tilesLoaded() {
    return this.tileset ? this.tileset.tilesLoaded : this.viewer.scene.globe.tilesLoaded;
  }
}
