// boat.js — boat mode for the Giro3D engine (0.9.4; the three.js test of the
// globe-viewer plan, item F1–F2): a boat on the water of the frame shown and
// a chase camera at ground level on the globe (EPSG:4978).
//
// The boat's physics are engine-independent (viewer-common/js/boat-physics.js):
// the water surface under the hull (the heights the water shader draws), the
// plane fitted to it (heave, pitch, roll) and the drift with the cell velocity
// (vel_u east, vel_v north) plus the user's thrust and helm. Here: the model
// (Kenney's Watercraft Kit, CC0: ../models/), its placement in east-north-up
// at the boat, the camera and the keys.
//
// The camera: up is the local geodetic normal every frame, its yaw is
// relative to local east-north-up, behind and above the boat (drag to look
// around, the wheel for the distance). Giro3D's FirstPersonControls assume a
// flat z-up map, so this is a small controller of its own; the GlobeControls
// are disabled while the boat is out, and the camera they had is restored on
// leaving (Esc).
//
// The boat reads the flow and never changes it.

import * as THREE from 'three';
import { GLTFLoader } from 'three/examples/jsm/loaders/GLTFLoader.js';
import { geodeticToEcef } from '../../viewer-common/js/geometry.js';
import { BOAT_DEFAULTS, newBoat, stepBoat, sampleHull, waterLevelAt, startCell, relax, headingOf }
  from '../../viewer-common/js/boat-physics.js';
import { planOutline, fanMesh } from '../../viewer-common/js/boat-geometry.js';

const BOAT_MODEL = new URL('../models/boat-speed-a.glb', import.meta.url).href;
const MODEL_LENGTH = 3.38;            // m, the model's (z extent)
const DRAFT = 0.4;                    // m of the hull below the waterline (the boat as drawn)
const DEG = Math.PI / 180;
// The water inside the hull is hidden by a depth-only mask at the gunwale
// (model units: the speedboat's deck outline and gunwale height).
const MASK = { halfBeam: 0.72, zAft: -1.5, zBow: 1.35, y: 0.88 };
/** renderOrder of the boat's parts and its mask: opaque, before the water (water.js: 2; three draws opaque before transparent). */
const ORDER = { boat: 0, mask: 1.5 };
const KEYS = {                        // code → [throttle, steer]
  KeyW: [1, 0], ArrowUp: [1, 0], KeyS: [-1, 0], ArrowDown: [-1, 0],
  KeyA: [0, -1], ArrowLeft: [0, -1], KeyD: [0, 1], ArrowRight: [0, 1],
};

let modelPromise = null;

/** The boat model, scaled to the hull length, shaded without lights (loaded once). */
function loadModel(length) {
  if (!modelPromise) {
    modelPromise = new GLTFLoader().loadAsync(BOAT_MODEL).then(gltf => {
      const root = gltf.scene;
      // Unlit, with a fixed shading baked into vertex colours: lights added to
      // the scene would also reach the other entities' lit materials.
      const light = new THREE.Vector3(-0.4, 1, 0.5).normalize();
      root.traverse(o => {
        if (!o.isMesh) return;
        const g = o.geometry;
        if (!g.getAttribute('normal')) g.computeVertexNormals();
        const nrm = g.getAttribute('normal'), col = new Float32Array(3 * nrm.count);
        for (let i = 0; i < nrm.count; i++) {
          const s = 0.55 + 0.45 * Math.max(0, nrm.getX(i) * light.x + nrm.getY(i) * light.y + nrm.getZ(i) * light.z);
          col[3 * i] = col[3 * i + 1] = col[3 * i + 2] = s;
        }
        g.setAttribute('color', new THREE.BufferAttribute(col, 3));
        const map = o.material.map || null;
        o.material = new THREE.MeshBasicMaterial({ map, vertexColors: true, color: map ? 0xffffff : o.material.color });
        o.renderOrder = ORDER.boat;
      });
      root.add(hullMask(planOutline(MASK.halfBeam, MASK.zAft, MASK.zBow, { bowStart: 0.4 }), MASK.y));
      return root;
    });
  }
  return modelPromise.then(root => {
    const m = root.clone(true);
    m.scale.setScalar(length / MODEL_LENGTH);
    return m;
  });
}

/**
 * The mask that keeps the water out of the hull: the deck's outline at the
 * gunwale, drawn into the depth buffer only (no colour), after the boat's own
 * parts (so they stay visible below it) and before the water, which is
 * transparent and so drawn after every opaque object: inside the hull the
 * water fails the depth test up to the gunwale. Water above the gunwale (a
 * swamped boat) still shows.
 */
function hullMask(outline, y) {
  const m = fanMesh(outline, y), g = new THREE.BufferGeometry();
  g.setAttribute('position', new THREE.BufferAttribute(m.positions, 3));
  g.setAttribute('normal', new THREE.BufferAttribute(m.normals, 3));
  g.setIndex(new THREE.BufferAttribute(m.indices, 1));
  g.computeBoundingSphere();
  const mesh = new THREE.Mesh(g, new THREE.MeshBasicMaterial({ colorWrite: false, side: THREE.DoubleSide }));
  mesh.name = 'flooda5-boat-mask';
  mesh.renderOrder = ORDER.mask;
  return mesh;
}

/** Local east, north, up (the geodetic normal) at (lon, lat), ECEF unit vectors. */
function enu(lon, lat) {
  const cl = Math.cos(lat * DEG), sl = Math.sin(lat * DEG), co = Math.cos(lon * DEG), so = Math.sin(lon * DEG);
  const up = new THREE.Vector3(cl * co, cl * so, sl);
  const east = new THREE.Vector3(-so, co, 0);
  return { east, north: new THREE.Vector3().crossVectors(up, east), up };
}

const ecef = (lon, lat, h) => new THREE.Vector3(...geodeticToEcef(lon, lat, h));

export class BoatMode {
  /**
   * @param engine  the Giro3D engine (engine.js)
   * @param view    the viewer's read-only view of the frame shown (app.js boatView)
   */
  constructor(engine, view, params = {}) {
    this.engine = engine; this.view = view;
    this.p = { ...BOAT_DEFAULTS, ...params };
    this.keys = new Set();
    this.cam = { dist: 16, pitch: 16 * DEG, yawOffset: 0, yaw: 0 };
    this.flows = new Map();      // frame id → {u, v} (vel_u, vel_v; null: none), or 'pending'
    this.lastFlow = null;        // the latest frame's velocity: used while the next one loads
    this.missing = false;
    this.fps = { ema: 0, n: 0, t0: 0 };
    this.smooth = { level: NaN, pitch: 0, roll: 0 };
    this.hull = null;
    this.running = false;
    this.forced = null;          // scripted input (tests): {throttle, steer}
  }

  async start() {
    const v = this.view;
    if (!v.depth || !v.mesh) throw new Error('no frame shown');
    const c = v.centre();
    // (sub-grid channels count: the boat floats at their level, boat-physics.js waterLevelAt)
    const cell = startCell(v.depth, v.centres, v.wet, c?.lon, c?.lat, 0.5);
    if (cell < 0) throw new Error('no wet cell in the frame shown');
    const lon = v.centres.lon[cell], lat = v.centres.lat[cell];
    const inst = this.engine.instance, camera = inst.view.camera;
    // heading: along the camera's view, turned with the current where there is one
    const { east, north } = enu(lon, lat);
    const dir = new THREE.Vector3(); camera.getWorldDirection(dir);
    let heading = headingOf(dir.dot(east), dir.dot(north));
    await this._fetchFlow(v.frameId);
    const f0 = this.flows.get(v.frameId);
    if (f0 && f0.u) {
      const u = f0.u[cell], w = f0.v[cell];
      if (Math.hypot(u, w) > 0.05) heading = headingOf(u, w);
    }
    this.boat = newBoat(lon, lat, heading);
    this.cam.yaw = heading;
    this.model = await loadModel(this.p.length);
    this.object = new THREE.Group();
    this.object.name = 'flooda5-boat';
    this.object.visible = false;        // until placed (_place): not at the earth's centre meanwhile
    this.object.add(this.model);
    await inst.add(this.object);
    // the globe controls hand over the camera
    this.saved = { pos: camera.position.clone(), quat: camera.quaternion.clone(), up: camera.up.clone() };
    this.engine.controls.enabled = false;
    this._listen();
    this._hud();
    this.running = true;
    this.last = performance.now();
    this.fps.t0 = this.last;
    const loop = now => {
      if (!this.running) return;
      this._frame(now);
      this.raf = requestAnimationFrame(loop);
    };
    this.raf = requestAnimationFrame(loop);
    v.log?.(`Boat mode: start at cell ${cell} (depth ${v.depth[cell].toFixed(2)} m). W/S throttle, A/D steer, Esc to leave.`);
  }

  stop() {
    if (!this.running) return;
    this.running = false;
    cancelAnimationFrame(this.raf);
    this._unlisten();
    this.hudEl?.remove();
    const inst = this.engine.instance, camera = inst.view.camera;
    inst.remove(this.object);
    camera.position.copy(this.saved.pos); camera.quaternion.copy(this.saved.quat); camera.up.copy(this.saved.up);
    camera.updateMatrixWorld(true);
    this.engine.controls.enabled = true;
    this.engine.controls.resetState?.();
    inst.notifyChange(camera);
  }

  /** The state for scripts and tests. */
  state() {
    const b = this.boat, h = this.hull;
    return b && {
      lon: b.lon, lat: b.lat, heading: b.heading / DEG, ve: b.ve, vn: b.vn, speed: Math.hypot(b.ve, b.vn),
      grounded: b.grounded, afloat: h?.afloat ?? null, cell: h?.cell ?? null, depth: h?.depth ?? null, subgrid: h?.subgrid ?? null,
      level: this.smooth.level, pitch: this.smooth.pitch / DEG, roll: this.smooth.roll / DEG,
      current: this._currentAt(b.lon, b.lat), flowFrame: this.lastFlow?.id ?? null, frame: this.view.frameId,
      blend: this.view.blend ? Math.round(this.view.blend.w * 1000) / 1000 : 0,
      fps: Math.round(this.fps.ema * 10) / 10, camera: { dist: this.cam.dist, pitch: this.cam.pitch / DEG },
    };
  }

  /** The chase camera (scripts): {dist (m), pitch (°), yaw (° from the boat's heading)}. */
  setCamera({ dist, pitch, yaw } = {}) {
    if (Number.isFinite(dist)) this.cam.dist = Math.min(400, Math.max(4, dist));
    if (Number.isFinite(pitch)) this.cam.pitch = Math.min(80, Math.max(3, pitch)) * DEG;
    if (Number.isFinite(yaw)) { this.cam.yawOffset = yaw * DEG; this.cam.yaw = this.boat.heading + this.cam.yawOffset; }
  }

  /** Scripted input (tests; null: the keys again). */
  setInput(input) { this.forced = input ? { throttle: +input.throttle || 0, steer: +input.steer || 0 } : null; }

  // -------------------------------------------------------------------------

  /** Frame id's velocity (vel_u, vel_v) into this.flows (a few frames kept). */
  async _fetchFlow(id) {
    if (id === null || id === undefined || this.flows.has(id)) return;
    this.flows.set(id, 'pending');
    try {
      const [u, v] = await Promise.all([this.view.frameVar('vel_u', id), this.view.frameVar('vel_v', id)]);
      if (!u || !v) {
        if (!this.missing) this.view.log?.('Boat mode: this run has no velocity (vel_u, vel_v): no drift.', 'warn');
        this.missing = true;
      }
      this.flows.set(id, { id, u, v });
      while (this.flows.size > 4) this.flows.delete(this.flows.keys().next().value);
    } catch (e) {
      this.flows.delete(id);
      this.view.log?.(`Boat mode: velocity of frame ${id}: ${e.message || e}`, 'warn');
    }
  }

  /** The current at a point: the cell's velocity in the frame shown — blended like the depths during smooth playback. */
  _currentAt(lon, lat) {
    const v = this.view, f0 = this.flows.get(v.frameId);
    if (f0 && f0 !== 'pending') this.lastFlow = f0;
    const f = this.lastFlow;
    if (!f || !f.u || !f.v) return null;
    const c = v.locator.find(lon, lat);
    if (c < 0) return null;
    const bl = v.blend, f1 = bl && f === f0 ? this.flows.get(bl.frameId) : null;
    if (!f1 || f1 === 'pending' || !f1.u || !f1.v) return [f.u[c], f.v[c]];
    return [f.u[c] + (f1.u[c] - f.u[c]) * bl.w, f.v[c] + (f1.v[c] - f.v[c]) * bl.w];
  }

  _sampleView() {
    const v = this.view;
    return { mesh: v.mesh, locator: v.locator, depth: v.depth, wet: v.wet, mode: v.mode, exag: v.exag,
             offset: v.offset, smooth: v.smooth, blend: v.blend };
  }

  _input() {
    if (this.forced) return this.forced;
    let throttle = 0, steer = 0;
    for (const k of this.keys) { const m = KEYS[k]; if (m) { throttle += m[0]; steer += m[1]; } }
    return { throttle: Math.max(-1, Math.min(1, throttle)), steer: Math.max(-1, Math.min(1, steer)) };
  }

  _frame(now) {
    const dt = Math.min((now - this.last) / 1000, 0.25);
    this.last = now;
    if (dt > 0) this.fps.ema = this.fps.ema ? this.fps.ema + (1 / dt - this.fps.ema) * 0.05 : 1 / dt;
    const v = this.view;
    if (!v.depth || !v.mesh) return;
    this._fetchFlow(v.frameId);
    if (v.blend) this._fetchFlow(v.blend.frameId);
    const sv = this._sampleView();
    const env = {
      isWet: (lon, lat) => { const s = waterLevelAt(sv, lon, lat); return !!(s && s.wet); },
      cellAt: (lon, lat) => sv.locator.find(lon, lat),
      flowAt: (lon, lat) => this._currentAt(lon, lat),
    };
    const b = this.boat;
    stepBoat(b, this._input(), env, dt, this.p);
    const h = this.hull = sampleHull(sv, b.lon, b.lat, b.heading, this.p);
    const s = this.smooth;
    if (h) {
      s.level = relax(s.level, h.level, dt, this.p.heaveTau);
      s.pitch = relax(s.pitch, h.afloat ? h.pitch : 0, dt, this.p.tiltTau);
      s.roll = relax(s.roll, h.afloat ? h.roll : 0, dt, this.p.tiltTau);
    }
    if (!Number.isFinite(s.level)) return;
    this._place(b, s);
    this._camera(b, s, dt);
    this.engine.instance.notifyChange(this.engine.instance.view.camera);
    if (now - (this.hudAt || 0) > 150) { this.hudAt = now; this._hudUpdate(); }
  }

  /** The model at the boat: bow along the heading, tilted by pitch and roll, DRAFT below the water. */
  _place(b, s) {
    const { east, north, up } = enu(b.lon, b.lat);
    const sh = Math.sin(b.heading), ch = Math.cos(b.heading);
    const f0 = east.clone().multiplyScalar(sh).addScaledVector(north, ch);       // forward
    const r0 = east.clone().multiplyScalar(ch).addScaledVector(north, -sh);      // starboard
    const cp = Math.cos(s.pitch), sp = Math.sin(s.pitch), cr = Math.cos(s.roll), sr = Math.sin(s.roll);
    const f = f0.clone().multiplyScalar(cp).addScaledVector(up, sp);
    const u1 = up.clone().multiplyScalar(cp).addScaledVector(f0, -sp);
    const r = r0.clone().multiplyScalar(cr).addScaledVector(u1, sr);
    const u = u1.clone().multiplyScalar(cr).addScaledVector(r0, -sr);
    // the model: +x to port, +y up, +z the bow
    const m = new THREE.Matrix4().makeBasis(r.clone().negate(), u, f);
    this.object.quaternion.setFromRotationMatrix(m);
    this.object.position.copy(ecef(b.lon, b.lat, s.level)).addScaledVector(u, -DRAFT);
    this.object.updateMatrixWorld(true);
    this.object.visible = true;
    this.frameAxes = { east, north, up };
  }

  /** The chase camera: behind the boat (its heading + the look-around offset), above it, up = the local vertical. */
  _camera(b, s, dt) {
    const c = this.cam, { east, north, up } = this.frameAxes;
    const want = b.heading + c.yawOffset;
    let d = want - c.yaw;
    d = Math.atan2(Math.sin(d), Math.cos(d));
    c.yaw += d * (1 - Math.exp(-dt / 0.6));
    const target = ecef(b.lon, b.lat, s.level + 1.2);
    const dir = east.clone().multiplyScalar(Math.sin(c.yaw)).addScaledVector(north, Math.cos(c.yaw));
    const pos = target.clone().addScaledVector(dir, -c.dist * Math.cos(c.pitch)).addScaledVector(up, c.dist * Math.sin(c.pitch));
    const camera = this.engine.instance.view.camera;
    if (!(Number.isFinite(pos.x) && Number.isFinite(pos.y) && Number.isFinite(pos.z))) return;
    camera.position.copy(pos);
    camera.up.copy(up);
    camera.lookAt(target);
    camera.updateMatrixWorld(true);
  }

  // -------------------------------------------------------------------------
  // Input and the read-out

  _listen() {
    const canvas = this.engine.canvas;
    this.on = {
      keydown: e => {
        if (e.target instanceof HTMLInputElement || e.target instanceof HTMLSelectElement) return;
        if (e.code === 'Escape' || e.key === 'Escape') { e.preventDefault(); e.stopImmediatePropagation(); this.view.exit(); return; }
        if (!KEYS[e.code]) return;
        e.preventDefault(); e.stopImmediatePropagation();     // (the arrows also step frames)
        this.keys.add(e.code);
      },
      keyup: e => { if (KEYS[e.code]) { this.keys.delete(e.code); e.stopImmediatePropagation(); } },
      blur: () => this.keys.clear(),
      wheel: e => {
        e.preventDefault();
        this.cam.dist = Math.min(400, Math.max(4, this.cam.dist * Math.exp(Math.sign(e.deltaY) * 0.12)));
      },
      pointerdown: e => { if (e.button === 0) { this.drag = { x: e.clientX, y: e.clientY }; canvas.setPointerCapture?.(e.pointerId); } },
      pointermove: e => {
        if (!this.drag) return;
        const dx = e.clientX - this.drag.x, dy = e.clientY - this.drag.y;
        this.drag = { x: e.clientX, y: e.clientY };
        this.cam.yawOffset += dx * 0.006;
        this.cam.pitch = Math.min(80 * DEG, Math.max(3 * DEG, this.cam.pitch + dy * 0.004));
      },
      pointerup: () => { this.drag = null; },
      dblclick: () => { this.cam.yawOffset = 0; },
    };
    window.addEventListener('keydown', this.on.keydown, true);
    window.addEventListener('keyup', this.on.keyup, true);
    window.addEventListener('blur', this.on.blur);
    canvas.addEventListener('wheel', this.on.wheel, { passive: false });
    for (const k of ['pointerdown', 'pointermove', 'pointerup', 'dblclick']) canvas.addEventListener(k, this.on[k]);
  }

  _unlisten() {
    const canvas = this.engine.canvas;
    window.removeEventListener('keydown', this.on.keydown, true);
    window.removeEventListener('keyup', this.on.keyup, true);
    window.removeEventListener('blur', this.on.blur);
    canvas.removeEventListener('wheel', this.on.wheel, { passive: false });
    for (const k of ['pointerdown', 'pointermove', 'pointerup', 'dblclick']) canvas.removeEventListener(k, this.on[k]);
  }

  _hud() {
    const el = this.hudEl = document.createElement('div');
    el.className = 'boat-hud';
    el.setAttribute('role', 'status');
    el.innerHTML = '<div class="boat-keys"><b>Boat</b> W/S or ↑/↓ throttle · A/D or ←/→ steer · drag to look · wheel: distance · Esc: leave</div>' +
                   '<div class="boat-read"></div>';
    document.body.appendChild(el);
  }

  _hudUpdate() {
    const st = this.state(), el = this.hudEl?.querySelector('.boat-read');
    if (!st || !el) return;
    const cur = st.current ? Math.hypot(st.current[0], st.current[1]) : null;
    const thr = this._input().throttle;
    el.innerHTML = `${thr > 0 ? '<b>ahead</b> · ' : thr < 0 ? '<b>astern</b> · ' : ''}speed ${st.speed.toFixed(2)} m/s · current ${cur === null ? '–' : cur.toFixed(2) + ' m/s'} · ` +
                   `depth ${st.depth === null ? '–' : st.depth.toFixed(2) + ' m'} · heading ${((st.heading + 360) % 360).toFixed(0)}°` +
                   (st.grounded ? ' · <span class="aground">aground</span>' : '');
  }
}
