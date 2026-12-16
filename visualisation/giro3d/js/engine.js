// engine.js — the Giro3D engine for the globe viewer (the interface:
// viewer-common/js/app.js). Giro3D 2.0.7 on three.js r180, loaded without a
// build step through the import map in ../index.html.
//
// Basemaps: Google Photorealistic 3D Tiles (a Tiles3D entity with the Cesium
// ion or Google auth plugin of 3d-tiles-renderer), or imagery and terrain
// from basemaps.json (0.9.5; layers.js) on a Giro3D Globe.

import * as THREE from 'three';
import Instance from '@giro3d/giro3d/core/Instance.js';
import CoordinateSystem from '@giro3d/giro3d/core/geographic/CoordinateSystem.js';
import Ellipsoid from '@giro3d/giro3d/core/geographic/Ellipsoid.js';
import Globe from '@giro3d/giro3d/entities/Globe.js';
import Atmosphere from '@giro3d/giro3d/entities/Atmosphere.js';
import Tiles3D from '@giro3d/giro3d/entities/Tiles3D.js';
import GlobeControls from '@giro3d/giro3d/controls/GlobeControls.js';
import { CesiumIonAuthPlugin, GoogleCloudAuthPlugin } from '3d-tiles-renderer/core/plugins';
import { sampleTerrainTiles } from './terrarium.js';
import { colorLayer, elevationLayer } from './layers.js';
import { SurfaceMesh } from './water.js';
import { FlowLayer } from './flowlayer.js';
import { InputOverlay } from './inputs.js';
import { OsmBuildingsLayer } from './osmbuildings.js';
import { parseSelection, selectionName, selectionDatum, attributionHtml, isImagery, isTileset } from '../../viewer-common/js/basemaps.js';
import { ecefToGeodetic, WGS84_A, WGS84_B } from '../../viewer-common/js/geometry.js';
import { sunVectorENU, daylight } from '../../viewer-common/js/sun.js';
import { tilesetLayers, layerOfTile } from '../../viewer-common/js/tilelayers.js';

/** The official Google Maps logo with a dark outline (Google's attribution assets: viewer-common/img). */
const GOOGLE_LOGO = new URL('../../viewer-common/img/GoogleMaps_Logo_WithDarkOutline.svg', import.meta.url).href;

const ELL_A2 = WGS84_A * WGS84_A, ELL_B2 = WGS84_B * WGS84_B;   // (the geodetic normal)

export const GIRO3D_VERSION = '2.0.7';         // keep in step with ../index.html
const GOOGLE_ION_ASSET = '2275207';
const ELL = Ellipsoid.WGS84;
const DEG = Math.PI / 180;
/** A 3D tileset's bare-earth layer: an external tileset in a folder named terrain (3DGeo-Tiles). */
const TERRAIN_LAYER = /(^|\/)terrain\/?$/i;

/** Whether an object and all its parents are visible (a hidden tileset layer: not). */
const shownInScene = o => { for (; o; o = o.parent) if (!o.visible) return false; return true; };
/**
 * A building mesh's material mixes in a per-vertex colour (attribute floodColor,
 * RGBA, alpha = how much) after its own colour and texture: flooded buildings.
 * Each tile has its own materials; patched once (the shader then reads the attribute).
 */
function patchFloodMaterial(mesh) {
  const mats = Array.isArray(mesh.material) ? mesh.material : [mesh.material];
  for (const m of mats) {
    if (!m || m.userData.floodPatched) continue;
    m.userData.floodPatched = true;
    const prev = m.onBeforeCompile;
    m.onBeforeCompile = (sh, r) => {
      prev?.call(m, sh, r);
      sh.vertexShader = sh.vertexShader
        .replace('#include <common>', '#include <common>\nattribute vec4 floodColor;\nvarying vec4 vFlood;')
        .replace('#include <begin_vertex>', '#include <begin_vertex>\nvFlood = floodColor;');
      sh.fragmentShader = sh.fragmentShader
        .replace('#include <common>', '#include <common>\nvarying vec4 vFlood;')
        .replace('#include <color_fragment>', '#include <color_fragment>\ndiffuseColor.rgb = mix(diffuseColor.rgb, vFlood.rgb, vFlood.a);');
    };
    const key = m.customProgramCacheKey?.bind(m);
    m.customProgramCacheKey = () => (key ? key() : '') + '|flood';
    m.needsUpdate = true;
  }
}

/** 3d-tiles-renderer's error target (px; default 8) while sampling a local tileset's heights. */
const SAMPLE_ERROR_TARGET = 1;
/** Sampling stops waiting for finer tiles once the median tile hit is this fine (geometric error, m). */
const SAMPLE_FINE_ENOUGH = 1;
// memory for a local 3D tileset's tiles, MB (?tilesmb=): a textured city tileset needs
// well over the libraries' defaults (3d-tiles-renderer ~430 MB, then it loads nothing
// finer, e.g. the buildings' textured walls and roofs; CesiumJS 512 + 512 MB)
const TILESET_CACHE_MB = Number(new URLSearchParams(location.search).get('tilesmb')) || 2048;

export class Giro3DEngine {
  constructor() {
    this.name = `Giro3D ${GIRO3D_VERSION} (three.js r${THREE.REVISION})`;
    this.instance = null;
    this.globe = null;
    this.tiles = null;
    this.layers = [];
    this.basemap = null;
    this.webgl2 = null;
    // boat mode (0.9.4, ./boat.js): Giro3D only; flow tracing (./flowlayer.js); the inputs' markers and sides (./inputs.js)
    this.capabilities = { boat: true, flow: true, buildings: true, inputs: true, tileLayers: true, featureInfo: true, osmBuildings: true };
    this.inputs = null;
    this.boat = null;
  }

  /** Boat mode on (view: app.js boatView); the module is loaded when first used. */
  async startBoat(view) {
    if (this.boat) return;
    const { BoatMode } = await import('./boat.js');
    const b = new BoatMode(this, view);
    await b.start();
    this.boat = b;
  }

  /** Boat mode off: the camera and the globe controls as they were. */
  stopBoat() {
    const b = this.boat;
    this.boat = null;
    b?.stop();
  }

  boatState() { return this.boat ? this.boat.state() : null; }

  async init(container, cfg, log) {
    this.cfg = cfg; this.log = log;
    const instance = new Instance({ target: container, crs: CoordinateSystem.epsg4978, backgroundColor: '#0b1116' });
    this.instance = instance;
    this.canvas = instance.renderer.domElement;
    this.webgl2 = instance.renderer.capabilities.isWebGL2 !== false &&
                  typeof WebGL2RenderingContext !== 'undefined' &&
                  instance.renderer.getContext() instanceof WebGL2RenderingContext;
    if (!this.webgl2) throw new Error('This viewer needs WebGL 2.');
    this.globe = new Globe({ backgroundColor: '#1b2731' });
    await instance.add(this.globe);
    // sky (0.8.15): the atmosphere's halo seen from afar, the sky dome near the ground
    this.atmosphere = new Atmosphere();
    this.atmosphere.inner.visible = false;     // (its veil over the globe washes the light basemaps out: the halo only)
    await instance.add(this.atmosphere);
    this.sky = skyGradient();
    await instance.add(this.sky);
    this.setSun(0, 30);
    const camera = instance.view.camera;
    camera.up.set(0, 0, 1);
    camera.position.set(2.5e7, 0, 0);
    camera.lookAt(0, 0, 0);
    this.controls = new GlobeControls({
      scene: instance.scene, camera, domElement: instance.domElement, enableDamping: true,
    });
    this.controls.addEventListener('change', () => instance.notifyChange(camera));
    const loop = () => {
      this.controls.update();
      const alt = ecefToGeodetic(camera.position.x, camera.position.y, camera.position.z).h;
      // (View.minNearPlane = NaN would make camera.near NaN — Math.max(near, NaN) — and Giro3D's
      // next update then warns "Invalid near plane distance: NaN": only finite values here)
      if (Number.isFinite(alt)) instance.view.minNearPlane = Math.min(Math.max(alt / 200, 0.5), 500);
      if (!Number.isFinite(camera.near)) camera.near = instance.view.minNearPlane;
      // the sky: the local vertical at the camera; gone above ~150 km (space: the atmosphere's halo)
      const u = this.sky.material.uniforms;
      u.uUp.value.set(camera.position.x / ELL_A2, camera.position.y / ELL_A2, camera.position.z / ELL_B2).normalize();
      u.uAlpha.value = 1 - THREE.MathUtils.smoothstep(alt, 30e3, 150e3);
      this.sky.visible = u.uAlpha.value > 0;
      // the atmosphere's halo is for views from space: inside its shell it would whiten the sky
      const space = alt > 120e3;
      if (this.atmosphere.visible !== space) { this.atmosphere.visible = space; instance.notifyChange(); }
      if (this.tiles) instance.notifyChange(this.tiles);    // keep tiles streaming
      requestAnimationFrame(loop);
    };
    requestAnimationFrame(loop);
  }

  // Basemaps (0.9.5): imagery from basemaps.json (or the Google 3D tiles) on
  // terrain from basemaps.json (Terrarium, Terrain-RGB) or flat.
  setCatalog(entries) { this.catalog = new Map(entries.map(e => [e.id, e])); }

  builtins(cfg) {
    const google = !!(cfg.ion_token || cfg.google_key);
    return [
      { role: 'imagery', value: 'google3d', label: 'Google Photorealistic 3D', available: google, group: '3D tiles',
        reason: google ? '' : 'needs a Cesium ion token (FLOODA5_CESIUM_ION_TOKEN) or a Google key (FLOODA5_GOOGLE_TILES_KEY)' },
      { role: 'imagery', value: 'none', label: 'None', group: 'Built-in' },
      { role: 'terrain', value: 'flat', label: 'None (flat)', group: 'Built-in' },
    ];
  }

  support(e) {
    return e.kind === 'quantized-mesh' ? 'Giro3D cannot read quantized-mesh terrain (the CesiumJS viewer can)' : '';
  }

  /** The heights of a basemap that brings its own: the Google tiles, a 3D tileset of basemaps.json. */
  builtinDatum(id) {
    if (id === 'google3d') return 'ellipsoid';
    const e = this.catalog?.get(id);
    return isTileset(e) ? e.heights : undefined;
  }

  defaultBasemap(cfg) { return cfg.ion_token || cfg.google_key ? 'google3d' : 'osm'; }

  /** The terrain of the old 'terrain' basemap (Terrarium + OSM, before 0.9.5). */
  defaultTerrain() { return 'terrarium'; }

  /** Whether the basemap's heights are 3D tiles (buildings, trees): the Google tiles or a 3D tileset. */
  photoreal(name) {
    const { imagery } = parseSelection(name);
    return imagery === 'google3d' || isTileset(this.catalog?.get(imagery));
  }

  /** Whether terrain can be chosen under the basemap: not under the Google tiles (they cover the globe). */
  allowsTerrain(name) { return parseSelection(name).imagery !== 'google3d'; }

  /**
   * The height reference of a basemap: 'ellipsoid' (Google tiles: heights
   * above WGS84), 'geoid' (Terrarium, Terrain-RGB: heights above mean sea
   * level, drawn as if above the ellipsoid) or 'flat'.
   */
  heightDatum(name) { return selectionDatum(name, [...(this.catalog?.values() || [])], id => this.builtinDatum(id)); }

  async setBasemap(name) {
    const inst = this.instance, cfg = this.cfg;
    let { imagery, terrain } = parseSelection(name);
    const entry = id => { const e = this.catalog?.get(id); return e && e.available !== false && !this.support(e) ? e : null; };
    if (imagery === 'google3d' && !(cfg.ion_token || cfg.google_key)) imagery = 'osm';
    if (imagery !== 'google3d' && imagery !== 'none' && !entry(imagery)) imagery = entry('osm') ? 'osm' : 'none';
    if (imagery === 'google3d' || (terrain !== 'flat' && !entry(terrain))) terrain = 'flat';
    if (this.tiles) { inst.remove(this.tiles); this.tiles = null; this.tilesKind = null; }
    this._hiddenLayers = new Set();
    for (const l of this.layers) this.globe.removeLayer(l, { disposeLayer: true });
    this.layers = [];
    this.globe.visible = imagery !== 'google3d';
    // a 3D tileset of basemaps.json: over the globe, with its base imagery and the chosen terrain
    const tileset = isTileset(entry(imagery)) ? entry(imagery) : null;
    const base = tileset?.base && isImagery(entry(tileset.base)) ? entry(tileset.base) : null;
    if (imagery === 'google3d') {
      const tiles = new Tiles3D({ enableFetchPlugin: false });
      tiles.tiles.registerPlugin(cfg.google_key
        ? new GoogleCloudAuthPlugin({ apiToken: cfg.google_key, autoRefreshToken: true })
        : new CesiumIonAuthPlugin({ apiToken: cfg.ion_token, assetId: GOOGLE_ION_ASSET, autoRefreshToken: true }));
      await inst.add(tiles);
      this.tiles = tiles; this.tilesKind = 'google3d';
    } else {
      if (terrain !== 'flat') await this._addLayer(elevationLayer(entry(terrain)));
      if (tileset) {
        if (base) await this._addLayer(colorLayer(base));
        // meshopt, Draco, KTX2 and implicit tiling: Giro3D's Tiles3D sets up their decoders
        const tiles = new Tiles3D({ url: new URL(tileset.url, location.href).href });
        await inst.add(tiles);
        const cache = tiles.tiles?.lruCache;
        if (cache) { cache.maxBytesSize = TILESET_CACHE_MB * 1e6; cache.minBytesSize = 0.75 * cache.maxBytesSize; }
        this.tiles = tiles; this.tilesKind = '3dtiles';
        // flooded buildings: colour each tile's buildings as it loads
        tiles.tiles?.addEventListener?.('load-model', ({ scene, tile }) => {
          this._colourScene(scene);
          if (this._hiddenLayers?.size) scene.visible = !this._hiddenLayers.has(this._layerOf(tile));
        });
        // a loaded tile out of view is out of the scene: coloured when it comes back
        tiles.tiles?.addEventListener?.('tile-visibility-change', ({ scene, visible }) => { if (visible && scene) this._colourScene(scene); });
      } else if (imagery !== 'none') await this._addLayer(colorLayer(entry(imagery)));
    }
    this._tilesetLights(this.tilesKind === '3dtiles');
    this.basemap = selectionName({ imagery, terrain });
    this.shown = { imagery: entry(imagery), terrain: entry(terrain), base };
    inst.notifyChange();
    return this.basemap;
  }

  async _addLayer(layer) {
    await this.globe.addLayer(layer);
    this.layers.push(layer);
  }

  credits() {
    const parts = [];
    if (this.tiles && this.tilesKind === 'google3d') {
      // Google's terms (Map Tiles API policies): the Google Maps logo — the official
      // outlined one, on a map — with the data providers of the displayed tiles
      // beside it, kept apart from other credits.
      const data = new Set();
      try {
        for (const a of this.tiles.tiles.getAttributions([])) {
          if (a.type === 'string') String(a.value).split(/[;,]/).map(s => s.trim()).filter(Boolean).forEach(s => data.add(s));
        }
      } catch { /* not loaded yet */ }
      data.delete('Google');
      parts.push(`<img class="gmaps" src="${GOOGLE_LOGO}" alt="Google Maps" aria-label="Google Maps">` +
                 (data.size ? ` ${escapeHtml(Array.from(data).sort().join(', '))}` : ''));
      if (!this.cfg.google_key) parts.push('Data via <a href="https://cesium.com/ion" target="_blank" rel="noopener">Cesium ion</a>');
    }
    // the attributions of basemaps.json (escaped text, linked to attributionUrl)
    for (const e of [this.shown?.imagery, this.shown?.base, this.shown?.terrain]) if (e) parts.push(attributionHtml(e));
    return parts.join(' · ');
  }

  createSurface(mesh, opts) { return SurfaceMesh.create(this.instance, mesh, opts); }

  /** Flow tracing: the trail texture drawn on `water` (flowlayer.js; opts {width, height, maxSegments}). */
  createFlowLayer(water, opts) { return new FlowLayer(this, water, opts); }

  /** The point sources ([{lon, lat, h, kind}] or null: none; ./inputs.js). */
  setInputMarkers(list) { (this.inputs ??= new InputOverlay(this)).setMarkers(list); }

  /** The boundary sides ({n, lonA, latA, lonB, latB, h, code, colors} or null: none; ./inputs.js). */
  setBoundaryLines(seg) { return (this.inputs ??= new InputOverlay(this)).setLines(seg); }

  /** OpenStreetMap buildings (viewer-common/js/osm-buildings.js extrudeBuildings, or null: none; ./osmbuildings.js). */
  setOsmBuildings(g) { (this.osmBuildings ??= new OsmBuildingsLayer(this)).set(g); }

  /** Their colours: RGBA per building (Uint8Array; alpha 0: not drawn), or null: all hidden. */
  setOsmBuildingColours(rgba) { this.osmBuildings?.setColours(rgba); }

  maxTextureSize() { return this.instance.renderer.capabilities.maxTextureSize; }

  /** Local east, north, up unit vectors at (lon, lat). */
  _enu(lon, lat) {
    const up = new THREE.Vector3(Math.cos(lat * DEG) * Math.cos(lon * DEG), Math.cos(lat * DEG) * Math.sin(lon * DEG),
                                 Math.sin(lat * DEG));
    const east = new THREE.Vector3(-Math.sin(lon * DEG), Math.cos(lon * DEG), 0);
    const north = new THREE.Vector3().crossVectors(up, east);
    return { east, north, up };
  }

  /**
   * Put the camera at pos looking at target. While a height sampling holds the camera
   * (_sampleHeights), a move asked for meanwhile (flyTo, the home view) is kept and made
   * when it ends, in place of putting the old view back.
   */
  _place(pos, target, up, { sampling = false } = {}) {
    if (this._holding && !sampling) { this._wanted = [pos.clone(), target.clone(), up.clone()]; return; }
    const cam = this.instance.view.camera;
    cam.position.copy(pos);
    cam.up.copy(up);
    cam.lookAt(target);
    cam.updateMatrixWorld(true);
    this.controls.resetState?.();
    this.instance.notifyChange(cam);
  }

  /**
   * The sun of the sky and the atmosphere over (lon, lat): by default 45° up
   * in the south-west (north-west in the southern hemisphere) — the light of
   * hill-shaded maps; with a sun for a date (`setSunPosition`), where that
   * sun is. The light of a local 3D tileset follows it, and the sky dome
   * darkens through twilight to night.
   */
  setSun(lon, lat) {
    this._sunAt = [lon, lat];
    const { east, north, up } = this._enu(lon, lat);
    const fix = this._sunFix;
    let dir;
    if (fix) {
      const [e, n, u] = sunVectorENU(fix.azimuth, fix.elevation);
      dir = east.clone().multiplyScalar(e).addScaledVector(north, n).addScaledVector(up, u).normalize();
    } else {
      const toward = north.clone().multiplyScalar(lat >= 0 ? -1 : 1);       // the equator side
      dir = up.clone().multiplyScalar(Math.SQRT1_2)
        .addScaledVector(toward, 0.5).addScaledVector(east, -0.5).normalize();
    }
    const sun = ELL.toCartesian(lat, lon, 0).addScaledVector(dir, 1.5e11);
    this.atmosphere?.setSunPosition(sun);
    this._sunDir = dir.clone();
    if (this.sky) this.sky.material.uniforms.uDay.value = fix ? daylight(fix.elevation) : 1;
    if (this._lights) this._lights.sun.position.copy(dir).multiplyScalar(1e7);
    this._lightLevels();
    this.instance.notifyChange();
  }

  /**
   * The sun for a date (app.js, viewer-common/js/sun.js): `{lon, lat,
   * azimuth, elevation}` (degrees; at the domain's centre), or null for the
   * default light. Cheap: a direction, two light levels and a uniform.
   */
  setSunPosition(sun) {
    this._sunFix = sun ? { azimuth: sun.azimuth, elevation: sun.elevation } : null;
    const [lon, lat] = sun ? [sun.lon, sun.lat] : this._sunAt ?? [0, 30];
    this.setSun(lon, lat);
  }

  /** The tileset lights' levels: full by default; for a date, the sun fades out at sunset, the ambient to a quarter. */
  _lightLevels() {
    if (!this._lights) return;
    const el = this._sunFix?.elevation;
    const sunUp = el === undefined ? 1 : THREE.MathUtils.smoothstep(el, -1, 8);
    this._lights.sun.intensity = 2.2 * sunUp;
    this._lights.ambient.intensity = 1.1 * (el === undefined ? 1 : 0.25 + 0.75 * daylight(el));
  }

  /**
   * Lights for a local 3D tileset: its glTF materials are lit (PBR), and the
   * scene has no lights otherwise (the Google tiles are unlit; the water is a
   * shader; the RIB is lit by its own environment map), so they are added only
   * while such a tileset is shown. The sun's direction is `setSun`'s.
   */
  _tilesetLights(on) {
    const scene = this.instance.scene;
    if (on && !this._lights) {
      const sun = new THREE.DirectionalLight(0xffffff, 2.2);
      sun.position.copy(this._sunDir ?? new THREE.Vector3(1, 0, 0)).multiplyScalar(1e7);
      sun.target.position.set(0, 0, 0);
      this._lights = { sun, ambient: new THREE.AmbientLight(0xffffff, 1.1) };
      this._lightLevels();
    }
    if (!this._lights) return;
    for (const l of [this._lights.sun, this._lights.sun.target, this._lights.ambient]) {
      if (on && !l.parent) scene.add(l);
      if (!on && l.parent) l.parent.remove(l);
    }
    this.instance.notifyChange();
  }

  flyToBounds([w, s, e, n], h) {
    const lon = (w + e) / 2, lat = (s + n) / 2;
    this.setSun(lon, lat);
    const dx = (e - w) * DEG * 6371000 * Math.cos(lat * DEG), dy = (n - s) * DEG * 6371000;
    const r = Math.hypot(dx, dy) / 2, dist = Math.max(r * 2.2, 500), pitch = 40 * DEG;
    const target = ELL.toCartesian(lat, lon, h);
    const { north, up } = this._enu(lon, lat);
    const pos = target.clone().addScaledVector(north, -dist * Math.cos(pitch)).addScaledVector(up, dist * Math.sin(pitch));
    this._place(pos, target, up);
  }

  flyTo(lon, lat, height, headingDeg = 0, pitchDeg = -35) {
    const pos = ELL.toCartesian(lat, lon, height);
    const { east, north, up } = this._enu(lon, lat);
    const hd = headingDeg * DEG, p = pitchDeg * DEG;
    const dir = east.clone().multiplyScalar(Math.sin(hd)).addScaledVector(north, Math.cos(hd))
      .multiplyScalar(Math.cos(p)).addScaledVector(up, Math.sin(p));
    this._place(pos, pos.clone().addScaledVector(dir, 1000), up);
  }

  // (not ELL.toGeodetic: wrong by ~130 m in height in Giro3D 2.0.7 — geometry.js)
  _toLonLat(p) { return ecefToGeodetic(p.x, p.y, p.z); }

  pickLonLat(x, y) {
    const where = [this.tiles || this.globe];
    const hits = this.instance.pickObjectsAt(new THREE.Vector2(x, y), { where, limit: 1 });
    if (hits.length && hits[0].point) return this._toLonLat(hits[0].point);
    // nothing under the cursor: intersect the ellipsoid
    const cam = this.instance.view.camera, rect = this.canvas.getBoundingClientRect();
    const ndc = new THREE.Vector2((x / rect.width) * 2 - 1, -(y / rect.height) * 2 + 1);
    const ray = new THREE.Raycaster(); ray.setFromCamera(ndc, cam);
    const q = rayEllipsoid(ray.ray);
    return q ? this._toLonLat(q) : null;
  }

  /**
   * The area of a local 3D tileset, [west, south, east, north] in degrees
   * (its root's bounding region, or its bounding sphere), once its root has
   * loaded (up to 15 s); null for other basemaps. The offset is estimated
   * from the cells inside it.
   */
  async basemapBounds() {
    if (this.tilesKind !== '3dtiles') return null;
    const r = this.tiles?.tiles;
    for (let t = 0; t < 15000 && r && !r.root?.boundingVolume; t += 250) await new Promise(ok => setTimeout(ok, 250));
    const bv = r?.root?.boundingVolume;
    if (!bv || this.tiles?.tiles !== r) return null;
    if (Array.isArray(bv.region)) { const [w, s, e, n] = bv.region; return [w / DEG, s / DEG, e / DEG, n / DEG]; }
    const sp = new THREE.Sphere();
    if (!r.getBoundingSphere?.(sp) || !(sp.radius > 0)) return null;
    sp.applyMatrix4(r.group.matrixWorld);
    const c = this._toLonLat(sp.center), dlat = sp.radius / 6371000 / DEG, dlon = dlat / Math.cos(c.lat * DEG);
    return [c.lon - dlon, c.lat - dlat, c.lon + dlon, c.lat + dlat];
  }

  /**
   * The layers of a local 3D tileset ([{id, label}], tilelayers.js) once its root has
   * loaded; [] for other basemaps or a tileset of one piece.
   */
  async tilesetLayers() {
    if (this.tilesKind !== '3dtiles') return [];
    const r = this.tiles?.tiles;
    for (let t = 0; t < 15000 && r && !r.root?.children; t += 250) await new Promise(ok => setTimeout(ok, 250));
    if (!r?.root || this.tiles?.tiles !== r) return [];
    return tilesetLayers((r.root.children || []).map(c => ({ extras: c.extras, uri: c.content?.uri })));
  }

  /** Hide the local tileset's layers in `hidden` (a Set of ids), show the others. */
  setTilesetLayers(hidden) {
    this._hiddenLayers = new Set(hidden || []);
    const r = this.tilesKind === '3dtiles' ? this.tiles?.tiles : null;
    r?.forEachLoadedModel?.((scene, tile) => { scene.visible = !this._hiddenLayers.has(this._layerOf(tile)); });
    this.instance.notifyChange(this.tiles);
  }

  _layerOf(tile) {
    const r = this.tiles?.tiles;
    return layerOfTile(tile, r?.root, t => ({ extras: t.extras, uri: t.content?.uri }));
  }

  /**
   * The feature of the local 3D tileset under canvas pixel (x, y) and its metadata
   * (featureinfo.js), or null: the first shown mesh a ray from the camera hits, its feature
   * id there (EXT_mesh_features: the `_feature_id_N` attribute at the triangle's nearest
   * vertex, or 3d-tiles-renderer's read of a feature id texture) and that feature's row of
   * its property table (EXT_structural_metadata). (Raycaster ignores `.visible`: hidden
   * layers' scenes are skipped by shownInScene.)
   */
  async pickFeature(x, y) {
    const group = this.tilesKind === '3dtiles' ? this.tiles?.tiles?.group : null;
    if (!group) return null;
    const cam = this.instance.view.camera, rect = this.canvas.getBoundingClientRect();
    const ndc = new THREE.Vector2((x / rect.width) * 2 - 1, -(y / rect.height) * 2 + 1);
    const rc = new THREE.Raycaster(); rc.setFromCamera(ndc, cam);
    const hit = rc.intersectObject(group, true).find(h => h.object.isMesh && shownInScene(h.object));
    if (!hit) return null;
    const mesh = hit.object, mf = mesh.userData.meshFeatures, sm = mesh.userData.structuralMetadata;
    const infos = mf?.getFeatureInfo?.() ?? [];
    const k = infos.findIndex(i => i.propertyTable !== null && i.propertyTable !== undefined);
    if (!sm || k < 0 || !hit.face) return null;
    const info = infos[k];
    let fid = null;
    if ('attribute' in info) {
      const attr = mesh.geometry.getAttribute(`_feature_id_${info.attribute}`);
      const { a, b, c } = hit.face, w = hit.barycoord;
      const v = !w ? a : w.x >= w.y && w.x >= w.z ? a : w.y >= w.z ? b : c;
      fid = attr ? attr.getX(v) : null;
    } else {
      try { fid = (await mf.getFeaturesAsync(hit.faceIndex, hit.barycoord ?? new THREE.Vector3(1, 0, 0)))[k]; } catch { fid = null; }
    }
    if (fid === null || fid === undefined || fid === info.nullFeatureId) return null;
    let properties, className;
    try {
      properties = { ...sm.getPropertyTableData(info.propertyTable, fid) };
      className = sm.getPropertyTableInfo(info.propertyTable)?.className;
    } catch { return null; }
    const descriptions = {};
    for (const [key, def] of Object.entries(sm.schema?.classes?.[className]?.properties ?? {})) {
      if (def?.description) descriptions[key] = def.description;
    }
    const tiles = this._tileIndex();
    let tile = null;
    for (let o = mesh; o && !tile; o = o.parent) tile = tiles.get(o) ?? null;
    return { source: '3D Tiles', layer: tile ? this._layerOf(tile) : null, className, index: fid, properties, descriptions };
  }

  /**
   * Flooded buildings (buildings.js): `fn(featureId)` → [r, g, b, a] (0–255) or null for
   * each feature of the local tileset's meshes (EXT_mesh_features + EXT_structural_metadata
   * `feature_id`, as 3d-tiles-renderer reads them), mixed over their own colours; null
   * `fn`: their own colours again. Applied to the tiles shown now, and to each tile as it loads
   * or comes back into view (3d-tiles-renderer keeps loaded tiles out of the scene while they
   * are not shown: e.g. the fine tiles the height estimate loaded); each colouring has a
   * version, and a mesh is coloured once per version.
   */
  setBuildingColours(fn) {
    this._buildingFn = fn || null;
    this._floodVersion = (this._floodVersion ?? 0) + 1;
    const g = this.tiles?.tiles?.group;
    if (g) this._colourScene(g);
    this.instance.notifyChange(this.tiles);
  }

  // the meshes of a scene not yet coloured by the current colouring (without one: only those
  // an earlier colouring reached, to clear them)
  _colourScene(scene) {
    const v = this._floodVersion ?? 0, fn = this._buildingFn;
    scene.traverse(o => {
      if (!o.isMesh || o.userData.floodVersion === v) return;
      if (fn || o.geometry?.getAttribute?.('floodColor')) this._colourMesh(o);
      o.userData.floodVersion = v;
    });
  }

  // one mesh: its features' ids once (userData.flood), then a per-vertex colour attribute
  _colourMesh(mesh) {
    const g = mesh.geometry, fn = this._buildingFn;
    let u = mesh.userData.flood;
    if (u === undefined) {
      u = mesh.userData.flood = null;
      const fid = g?.getAttribute?.('_feature_id_0'), sm = mesh.userData.structuralMetadata;
      const info = mesh.userData.meshFeatures?.getFeatureInfo?.()?.[0];
      if (!fid || !sm || !info || info.propertyTable == null) return;
      const nf = info.featureCount ?? 0, ids = new Array(nf);
      try {
        for (let f = 0; f < nf; f++) ids[f] = sm.getPropertyTableData(info.propertyTable, f)?.feature_id ?? null;
      } catch { return; }
      if (!ids.some(id => typeof id === 'string' && id.startsWith('bldg'))) return;   // buildings only
      u = mesh.userData.flood = { ids, fid };
    }
    if (u === null) return;
    if (!fn && !g.getAttribute('floodColor')) return;
    let attr = g.getAttribute('floodColor');
    if (!attr) {
      attr = new THREE.BufferAttribute(new Uint8Array(u.fid.count * 4), 4, true);
      g.setAttribute('floodColor', attr);
      patchFloodMaterial(mesh);
    }
    const per = u.ids.map(id => (fn && id ? fn(id) : null));
    const a = attr.array, fid = u.fid;
    for (let v = 0; v < fid.count; v++) {
      const c = per[fid.getX(v)];
      if (c) { a[4 * v] = c[0]; a[4 * v + 1] = c[1]; a[4 * v + 2] = c[2]; a[4 * v + 3] = c[3] ?? 230; }
      else a[4 * v + 3] = 0;
    }
    attr.needsUpdate = true;
  }

  /** Canvas pixels of (lon, lat, h), or null when behind the globe or the camera. */
  project(lon, lat, h) {
    const cam = this.instance.view.camera, rect = this.canvas.getBoundingClientRect();
    const p = ELL.toCartesian(lat, lon, h);
    // below the horizon (a sphere through the point): hidden by the globe
    if (cam.position.clone().sub(p).dot(p) < 0) return null;
    const v = p.clone().project(cam);
    if (!(v.z > -1 && v.z < 1)) return null;
    return { x: (v.x + 1) / 2 * rect.width, y: (1 - v.y) / 2 * rect.height };
  }

  /**
   * Basemap heights at points. Terrain: read from the Terrarium tiles. 3D
   * tiles: vertical rays onto the loaded tiles — so first look straight down
   * over the points and wait until the tiles for that view have loaded (coarse
   * tiles sag below the surface: a 70 km tile by about 90 m), then put the
   * camera back. With `view`, the tiles of the current view as they are (the
   * camera does not move). The result has `detail`: the geometric error (m) of
   * the 3D tile each ray hit (NaN: unknown), and `cameraHeight` (m).
   */
  /**
   * One sampling at a time: each moves the camera and restores it, so two at once (an
   * estimate still running when the basemap changes) leave each other the wrong tiles.
   */
  sampleBasemapHeights(points, surfaces, opts = {}) {
    const run = () => this._sampleHeights(points, surfaces, opts);
    const p = (this._sampling ?? Promise.resolve()).then(run, run);
    this._sampling = p.catch(() => {});
    return p;
  }

  async _sampleHeights(points, surfaces, { view = false } = {}) {
    if (this.shown?.terrain && !this.tiles) return sampleTerrainTiles(points, this.shown.terrain);
    const out = new Float64Array(points.length).fill(NaN);
    out.detail = new Float64Array(points.length).fill(NaN);
    if (!this.tiles || !points.length) return out;
    // the basemap changed since this sampling started (it waits in a queue, and for tiles):
    // stop, with no heights — the estimate is dropped, and the new basemap's own sampling,
    // queued behind this one, must not wait for it
    const tiles0 = this.tiles, stale = () => this.tiles !== tiles0;
    const cam = this.instance.view.camera;
    const saved = { pos: cam.position.clone(), quat: cam.quaternion.clone(), up: cam.up.clone() };
    let place = null, errorTarget = null;
    if (!view) {
      let w = Infinity, e = -Infinity, s = Infinity, n = -Infinity;
      for (const p of points) { w = Math.min(w, p.lon); e = Math.max(e, p.lon); s = Math.min(s, p.lat); n = Math.max(n, p.lat); }
      const lon = (w + e) / 2, lat = (s + n) / 2;
      const span = Math.max((e - w) * DEG * 6371000 * Math.cos(lat * DEG), (n - s) * DEG * 6371000);
      const { north, up } = this._enu(lon, lat);
      const target = ELL.toCartesian(lat, lon, 0);
      place = () => this._place(target.clone().addScaledVector(up, Math.max(span * 1.1, 1500)), target, north, { sampling: true });
      this._holding = true; this._wanted = null;
      place();
      // a local tileset: finer tiles than the view would load (its coarse levels sag or
      // bulge by metres: Alzette 3DGeo-Tiles terrain, 4–16 m tiles 45.9 m, ≤ 4 m 47.9 m)
      const r = this.tilesKind === '3dtiles' ? this.tiles?.tiles : null;
      if (r && Number.isFinite(r.errorTarget)) { errorTarget = r.errorTarget; r.errorTarget = SAMPLE_ERROR_TARGET; }
      this.instance.notifyChange(this.tiles);        // (an update now: the finer tiles are asked for before the wait)
    }
    try {
      await this._waitTiles(view ? 20000 : 60000);
      // something else moved the camera meanwhile (the page's own camera moves at start-up):
      // back over the points, and wait again, or the tiles are those of the other view
      for (let k = 0; place && k < 3 && !stale(); k++) {
        const placed = cam.position.clone();
        place();
        if (cam.position.distanceTo(placed) < 1) break;
        await this._waitTiles(60000);
      }
      out.cameraHeight = this._toLonLat(cam.position).h;
      if (stale() || !this.tiles?.tiles) return out;  // the basemap changed meanwhile: no heights (the estimate is dropped)
      const rc = new THREE.Raycaster();
      rc.firstHitOnly = true;
      const cast = () => {
        const group = this.tiles?.tiles?.group;
        if (!group || stale()) return -1;             // the basemap changed meanwhile
        const tileOf = this._tileIndex();
        // a tileset with a bare-earth layer (3DGeo-Tiles: layers/terrain/): that layer alone,
        // as the bed is bare earth too (buildings and trees would only raise it, and their
        // tiles are fine at every level, so the finest tiles hit would be roofs)
        const ground = [];
        for (const [scene, t] of tileOf) if (TERRAIN_LAYER.test(t.internal?.basePath ?? '')) ground.push(scene);
        out.layer = ground.length ? 'terrain' : null;
        out.fill(NaN); out.detail.fill(NaN);
        let hits = 0;
        points.forEach((p, k) => {
          const { up: u } = this._enu(p.lon, p.lat);
          rc.set(ELL.toCartesian(p.lat, p.lon, 3000), u.clone().negate());
          rc.far = 6000;
          const hit = ground.length ? rc.intersectObjects(ground, true)[0]
            : rc.intersectObject(group, true).find(h => shownInScene(h.object));
          if (!hit) return;
          hits++;
          out[k] = this._toLonLat(hit.point).h;
          for (let o = hit.object; o; o = o.parent) {
            const t = tileOf.get(o);
            if (t) { out.detail[k] = Number.isFinite(t.geometricError) ? t.geometricError : NaN; break; }
          }
        });
        return hits;
      };
      // nothing hit: the tiles had not started loading when the wait ended (a tileset just
      // shown) — wait again, a few times
      for (let k = 0; cast() === 0 && k < 3; k++) await this._waitTiles(view ? 20000 : 60000);
      // the wait can end between levels (the queue empty for a moment): while the tiles hit
      // still get finer, wait and cast again (Alzette: 4–16 m tiles at 45.9 m, ≤ 4 m at 48.0 m)
      const detail = () => {
        const d = Array.from(out.detail).filter(Number.isFinite).sort((a, b) => a - b);
        return d.length ? d[Math.floor(d.length / 2)] : Infinity;
      };
      for (let k = 0; !view && k < 4; k++) {
        const before = detail(), n = out.filter(Number.isFinite).length;
        if (before <= SAMPLE_FINE_ENOUGH || stale()) break;
        this.instance.notifyChange(this.tiles);
        await this._waitTiles(60000);
        if (cast() < 0) break;
        if (!(detail() < before) && out.filter(Number.isFinite).length <= n) break;
      }
    } finally {
      if (errorTarget !== null && !stale() && this.tiles?.tiles) this.tiles.tiles.errorTarget = errorTarget;
      if (!view) {
        const wanted = this._wanted;
        this._holding = false; this._wanted = null;
        if (wanted) this._place(...wanted);            // a move asked for meanwhile
        else {
          cam.position.copy(saved.pos); cam.quaternion.copy(saved.quat); cam.up.copy(saved.up);
          cam.updateMatrixWorld(true);
          this.controls.resetState?.();
          this.instance.notifyChange(cam);
        }
      }
    }
    return out;
  }

  /** The loaded 3D tiles by their scene object (3d-tiles-renderer; empty if its internals differ). */
  _tileIndex() {
    const m = new Map(), r = this.tiles?.tiles;
    try {
      for (const set of [r?.activeTiles, r?.visibleTiles]) {
        if (!set) continue;
        for (const t of set) {
          const scene = t?.engineData?.scene ?? t?.cached?.scene;      // (cached: before 0.4.x renamed it)
          if (scene) m.set(scene, t);
        }
      }
    } catch { /* not available: details unknown */ }
    return m;
  }

  /** Resolve when the basemap has stopped loading (at least 1.5 s, at most ms). */
  async _waitTiles(ms) {
    const t0 = performance.now();
    let quiet = 0;
    while (performance.now() - t0 < ms) {
      await new Promise(r => setTimeout(r, 250));
      this.instance.notifyChange(this.tiles || this.globe);
      quiet = this.tilesLoaded() ? quiet + 250 : 0;
      if (quiet >= 1500) return true;
    }
    return false;
  }

  tilesLoaded() {
    const e = this.tiles || this.globe;
    return e ? !e.loading : true;
  }
}

/** First intersection of a ray with the WGS84 ellipsoid (or null). */
function rayEllipsoid(ray) {
  const a = 6378137.0, b = 6356752.314245;
  const o = ray.origin, d = ray.direction;
  const ox = o.x / a, oy = o.y / a, oz = o.z / b, dx = d.x / a, dy = d.y / a, dz = d.z / b;
  const A = dx * dx + dy * dy + dz * dz, B = 2 * (ox * dx + oy * dy + oz * dz), C = ox * ox + oy * oy + oz * oz - 1;
  const disc = B * B - 4 * A * C;
  if (disc < 0) return null;
  const t = (-B - Math.sqrt(disc)) / (2 * A);
  return t > 0 ? o.clone().addScaledVector(d, t) : null;
}

function escapeHtml(s) {
  return s.replace(/[&<>"']/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' }[c]));
}

/**
 * A sky for views near the ground (0.8.15): pale blue at the horizon, deeper
 * blue overhead — a sphere around the camera, drawn first, the elevation of
 * each direction from the local vertical (uniform uUp, set every frame).
 * Giro3D's physical SkyDome renders almost white at the low angles an
 * oblique map view shows.
 */
function skyGradient() {
  const mesh = new THREE.Mesh(new THREE.SphereGeometry(1e5, 32, 16), new THREE.ShaderMaterial({
    side: THREE.BackSide, depthTest: false, depthWrite: false,      // opaque: drawn first (renderOrder)
    uniforms: { uUp: { value: new THREE.Vector3(0, 0, 1) }, uAlpha: { value: 1 }, uDay: { value: 1 } },
    vertexShader: `varying vec3 vDir;
void main() {
  vDir = position;
  gl_Position = projectionMatrix * viewMatrix * vec4(cameraPosition + position, 1.0);
}`,
    fragmentShader: `uniform vec3 uUp;
uniform float uAlpha;
uniform float uDay;                                       // daylight (sun.js daylight): 1 by day, 0 at night
varying vec3 vDir;
void main() {
  float e = dot(normalize(vDir), uUp);                    // sine of the elevation
  vec3 dusk = mix(vec3(0.05, 0.07, 0.12), vec3(0.86, 0.58, 0.44), smoothstep(0.0, 0.5, uDay));
  vec3 horizon = mix(dusk, vec3(0.74, 0.84, 0.93), smoothstep(0.5, 1.0, uDay));
  vec3 zenith = mix(vec3(0.01, 0.02, 0.05), vec3(0.20, 0.42, 0.74), smoothstep(0.1, 0.9, uDay));
  vec3 c = mix(horizon, zenith, pow(clamp(e, 0.0, 1.0), 0.5));
  gl_FragColor = vec4(mix(vec3(0.043, 0.067, 0.086), c, uAlpha), 1.0);   // (toward the background in space)
}`,
  }));
  mesh.name = 'flooda5-sky';
  mesh.frustumCulled = false;
  mesh.renderOrder = -10000;
  return mesh;
}
