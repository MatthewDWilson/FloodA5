// engine.js — the CesiumJS engine for the globe viewer (the interface:
// viewer-common/js/app.js). CesiumJS is loaded at run time from the URL in
// /api/config (default: the pinned 1.147 release on cesium.com).

import { SurfaceLayer } from './water.js';
import { FlowLayer } from './flowlayer.js';
import { imageryProvider, terrainProvider } from './layers.js';
import { parseSelection, selectionName, selectionDatum } from '../../viewer-common/js/basemaps.js';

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
    this.capabilities = { flow: true };        // flow tracing (./flowlayer.js)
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

  builtinDatum(id) { return id === 'google3d' || id === 'cesium-world-terrain' ? 'ellipsoid' : undefined; }

  defaultBasemap(cfg) { return cfg.ion_token || cfg.google_key ? 'google3d' : 'osm'; }

  /** The terrain of the old 'terrain' basemap (terrain + OSM, before 0.9.5). */
  defaultTerrain(cfg) { return cfg.ion_token ? 'cesium-world-terrain' : 'terrarium'; }

  photoreal(name) { return parseSelection(name).imagery === 'google3d'; }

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
    if (imagery === 'google3d') {
      this._google3d ??= C.createGooglePhotorealistic3DTileset(
        this.cfg.google_key ? { key: this.cfg.google_key, onlyUsingWithGoogleGeocoder: true }
                            : { onlyUsingWithGoogleGeocoder: true },
        { enableCollision: true }).then(t => { t.show = false; scene.primitives.add(t); return t; })
        .catch(e => { this._google3d = null; throw e; });
      tileset = await this._google3d;
    } else if (terrain !== 'flat') {
      if (!this._terrains.has(terrain)) {
        const p = terrain === 'cesium-world-terrain' ? C.createWorldTerrainAsync() : terrainProvider(C, entry(terrain));
        this._terrains.set(terrain, p.catch(e => { this._terrains.delete(terrain); throw e; }));
      }
      terrainProv = await this._terrains.get(terrain);
    }
    this._ellipsoid ??= new C.EllipsoidTerrainProvider();
    this._imagery ??= new Map();
    if (imagery !== 'google3d' && imagery !== 'none' && !this._imagery.has(imagery)) {
      this._imagery.set(imagery, viewer.imageryLayers.addImageryProvider(imageryProvider(C, entry(imagery))));
    }
    const wantTerrain = terrainProv || this._ellipsoid;
    if (viewer.terrainProvider !== wantTerrain) viewer.terrainProvider = wantTerrain;
    for (const [id, layer] of this._imagery) layer.show = id === imagery;
    scene.globe.show = imagery !== 'google3d';
    scene.globe.depthTestAgainstTerrain = !!terrainProv;
    this._google3d?.then(t => { t.show = imagery === 'google3d'; }).catch(() => {});
    this.tileset = tileset;
    this.terrainId = imagery === 'google3d' ? 'flat' : terrain;
    return selectionName({ imagery, terrain: this.terrainId });
  }

  credits() { return ''; }      // CesiumJS shows its own credits

  createSurface(mesh, opts) { return SurfaceLayer.create(this.viewer, mesh, opts); }

  /** Flow tracing: the trail texture drawn on `water` (flowlayer.js; opts {width, height, maxSegments}). */
  createFlowLayer(water, opts) { return new FlowLayer(this, water, opts); }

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

  async sampleBasemapHeights(points, surfaces, { view = false } = {}) {
    const C = window.Cesium;
    const cartos = points.map(p => C.Cartographic.fromDegrees(p.lon, p.lat));
    const tp = this.viewer.terrainProvider, scene = this.viewer.scene;
    if (view) {
      // the tiles shown now, at their current detail (the camera does not move)
      const exclude = surfaces.map(s => s.model).filter(Boolean);
      const out = Float64Array.from(cartos, c => {
        const h = this.tileset ? scene.sampleHeight(c, exclude) : scene.globe.getHeight(c);
        return Number.isFinite(h) ? h : NaN;
      });
      out.cameraHeight = scene.camera.positionCartographic.height;
      return out;
    }
    const res = this.tileset
      ? await this.viewer.scene.sampleHeightMostDetailed(cartos, surfaces.map(s => s.model).filter(Boolean))
      : tp.availability ? await C.sampleTerrainMostDetailed(tp, cartos)
        // (Terrarium, Terrain-RGB: no availability; their finest level, at most 14)
        : await C.sampleTerrain(tp, Math.min(this.catalog?.get(this.terrainId)?.maxZoom ?? 14, 14), cartos);
    return Float64Array.from(res, c => (c && Number.isFinite(c.height) ? c.height : NaN));
  }

  tilesLoaded() {
    return this.tileset ? this.tileset.tilesLoaded : this.viewer.scene.globe.tilesLoaded;
  }
}
