// flowctl.js — flow tracing in the viewer: the Flow controls of the Layers
// panel and the per-animation-frame loop (the particles: flow.js; the trail
// texture: the engine's flow layer, giro3d/js/flowlayer.js and
// cesium/js/flowlayer.js; the streaks are drawn by the water shader).
//
// It reads the frame shown through a read-only view (app.js flowView: the
// boat's view plus the water surface and the run's state) and never changes
// the data. Velocities (vel_u, vel_v) are fetched per frame shown; during
// smooth playback the two frames are blended with the shader's weight, like
// the depths; paused, the particles keep moving in the frame shown.

import {
  FLOW_DEFAULTS, FLOW_RANGES, tangentFrame, rasterizeCells, FlowParticles, typicalSpeed, flowSpeedup,
  targetCount, fadeFactor, trailTextureSize, sliderValue, sliderPos, planeLonLat, viewBlocks,
} from './flow.js';

const $ = id => document.getElementById(id);
const SLIDERS = ['density', 'speed', 'trail'];

export class FlowController {
  /**
   * @param engine  the engine (capabilities.flow, createFlowLayer(water, {width, height, maxSegments}))
   * @param view    app.js flowView
   * @param opts    {log, store}
   */
  constructor(engine, view, { log, store }) {
    this.engine = engine; this.view = view; this.log = log; this.store = store;
    this.p = { ...FLOW_DEFAULTS };
    for (const k of SLIDERS) {
      const v = +store.get(`flooda5.flow.${k}`);
      if (v >= FLOW_RANGES[k][0] && v <= FLOW_RANGES[k][1]) this.p[k] = v;
    }
    this.on = false;
    this.wanted = store.get('flooda5.flow.on') === '1';   // (remembered; on once a run can show it)
    this.viewAt = -Infinity; this.viewMs = null;
    this.raster = null; this.particles = null; this.layer = null; this.layerFor = null;
    this.flows = new Map();          // frame id → {u, v} | 'pending'
    this.lastFlow = null;
    this.vTyp = null; this.k = 0; this.seg = null;
    this.mpp = null; this.mppAt = -Infinity;
    this.last = null;
    this.t = { stepMs: null, drawMs: null, fps: null, frameMs: null };
    this.why = 'starting';
    this.shown = false;
    this._wire();
    this.refresh();
  }

  // -------------------------------------------------------------------------
  // Controls

  _wire() {
    $('flow-on').onchange = () => this.set({ on: $('flow-on').checked });
    for (const k of SLIDERS) {
      const el = $(`flow-${k}`);
      el.value = String(Math.round(1000 * sliderPos(this.p[k], FLOW_RANGES[k])));
      el.oninput = () => this.set({ [k]: sliderValue(+el.value / 1000, FLOW_RANGES[k]) });
    }
    this._labels();
  }

  _labels() {
    const p = this.p;
    $('flow-density-val').textContent = `${p.density < 1 ? p.density.toFixed(2) : p.density.toFixed(1)}×`;
    $('flow-speed-val').textContent = this.k ? `×${fmtK(this.k)}` : `${p.speed.toFixed(2)}×`;
    $('flow-speed').title = `Speed-up over real time: the particles move ${this.k ? fmtK(this.k) : '…'} times faster than the water`;
    $('flow-trail-val').textContent = `${p.trail < 1 ? p.trail.toFixed(2) : p.trail.toFixed(1)} s`;
    const n = this.particles ? this.particles.n : 0;
    $('flow-density').title = `Particles: ${n.toLocaleString()} (more where more is wet)`;
  }

  /** Why flow tracing cannot be shown now ('' if it can). */
  unavailable() {
    const v = this.view;
    if (!this.engine.capabilities?.flow) return 'this engine cannot draw particles';
    if (!v.mesh) return 'no run open';
    const vars = v.vars;
    if (!vars || !vars.length) return 'waiting for the run\'s first frame';
    if (!vars.includes('vel_u') || !vars.includes('vel_v')) return 'this run has no velocity (vel_u, vel_v): no particles';
    if (v.isStatic) return 'this layer has no time (a statistic over the run or an input): choose a frame variable';
    return '';
  }

  /** The controls' state after the run, the variable or the mesh changed. */
  refresh() {
    this.why = this.unavailable();
    if (!this.why && this.wanted && !this.on) { this.on = true; this.log?.('Flow: particles on.'); }
    const box = $('flow-on');
    box.disabled = !!this.why;
    box.checked = this.on;
    $('flow-label').title = this.why ? `Flow (not available: ${this.why})`
      : 'Particles on the water, moving with the flow (vel_u, vel_v), leaving fading white streaks: the flow at a glance';
    $('flow-label').classList.toggle('disabled', !!this.why);
    $('flow-controls').hidden = !this.on;
    if (this.why) this._show(false);
  }

  /** Set any of {on, density, speed, trail, linePx, texSize}. */
  set(o = {}) {
    for (const k of SLIDERS) {
      if (o[k] === undefined || !(+o[k] > 0)) continue;
      const [lo, hi] = FLOW_RANGES[k];
      this.p[k] = Math.min(Math.max(+o[k], lo), hi);
      this.store.set(`flooda5.flow.${k}`, String(this.p[k]));
      $(`flow-${k}`).value = String(Math.round(1000 * sliderPos(this.p[k], FLOW_RANGES[k])));
    }
    if (o.linePx > 0) this.p.linePx = +o.linePx;
    if (o.texSize > 0 && o.texSize !== this.p.texSize) { this.p.texSize = +o.texSize; this._dropLayer(); }
    if (o.on !== undefined) {
      this.wanted = !!o.on;
      this.store.set('flooda5.flow.on', this.wanted ? '1' : '0');
      const on = this.wanted && !this.unavailable();
      if (on !== this.on) {
        this.on = on;
        if (on) this.log?.('Flow: particles on.');
        else { this._dropLayer(); this.particles = null; }
      }
      this.refresh();
    }
    this._labels();
    return this.state();
  }

  // -------------------------------------------------------------------------
  // Run, mesh and frame

  /** The mesh (and the water surface) is about to change: drop everything built on it. */
  reset() {
    this._dropLayer();
    this.raster = null; this.particles = null;
    this.flows.clear(); this.lastFlow = null; this.vTyp = null;
  }

  _dropLayer() {
    if (this.layer) { try { this.layer.destroy(); } catch { /* engine gone */ } }
    this.layer = null; this.layerFor = null; this.shown = false;
  }

  _show(on) {
    if (this.shown === on) return;
    this.shown = on;
    this.view.water?.setFlow?.({ on });
  }

  /** Frame id's velocities into this.flows (a few frames kept). */
  async _fetch(id) {
    if (id === null || id === undefined || this.flows.has(id)) return;
    this.flows.set(id, 'pending');
    try {
      const [u, v] = await Promise.all([this.view.frameVar('vel_u', id), this.view.frameVar('vel_v', id)]);
      this.flows.set(id, { id, u, v });
      while (this.flows.size > 6) this.flows.delete(this.flows.keys().next().value);
    } catch (e) {
      this.flows.delete(id);
      this.log?.(`Flow: velocity of frame ${id}: ${e.message || e}`, 'warn');
    }
  }

  _flow(id) {
    const f = this.flows.get(id);
    return f && f !== 'pending' && f.u && f.v ? f : null;
  }

  /** The raster and the particles for this mesh (built when first needed). */
  _build() {
    const v = this.view, water = v.water;
    if (this.raster && this.raster.mesh === v.mesh && this.raster.h0 === water.h0) return true;
    const t0 = performance.now();
    const frame = tangentFrame(v.mesh.originLon, v.mesh.originLat, water.h0);
    const r = rasterizeCells(v.mesh, frame);
    r.mesh = v.mesh; r.h0 = water.h0;
    this.raster = r;
    this.particles = null;
    this._dropLayer();
    this.log?.(`Flow: ${r.nx} × ${r.ny} raster of the cells (${Math.round(performance.now() - t0)} ms)`);
    return true;
  }

  _ensureLayer() {
    const water = this.view.water;
    if (this.layer && this.layerFor === water) return;
    this._dropLayer();
    const r = this.raster, [w, h] = trailTextureSize(r, this.p.texSize, this.engine.maxTextureSize?.() || 4096);
    this.layer = this.engine.createFlowLayer(water, { width: w, height: h, maxSegments: 1024 });
    this.layerFor = water;
    this.texSize = [w, h];
    water.setFlow({ box: [r.x0, r.y0, 1 / r.width, 1 / r.height], E: r.frame.E, N: r.frame.N, color: [1, 1, 1] });
    this.shown = false;
  }

  /**
   * The part of the raster on screen (viewBlocks, 4 times a second): the
   * particles start there and are counted against its wet area.
   */
  _updateView(now) {
    if (now - this.viewAt < 250) return;
    this.viewAt = now;
    const eng = this.engine, r = this.raster, P = this.particles, cv = eng.canvas;
    if (!eng.project || !cv || !P) return;
    const t0 = performance.now();
    try {
      const w = cv.clientWidth || cv.width, h = cv.clientHeight || cv.height;
      const vb = viewBlocks(r, (x, y) => { const [lon, lat] = planeLonLat(r.frame, x, y); return eng.project(lon, lat, r.h0); }, w, h);
      P.setView(vb.nVisible ? vb : null);      // (nothing found on screen: all, as with the whole domain)
    } catch { /* keep the last */ }
    this.viewMs = ema(this.viewMs, performance.now() - t0, 0.2);
  }

  /** Metres per screen pixel at the domain (from the engine's projection; refreshed 4 times a second). */
  _metresPerPixel(now) {
    if (now - this.mppAt < 250 && this.mpp) return this.mpp;
    this.mppAt = now;
    const v = this.view, c = v.domainCentre, eng = this.engine;
    if (!c || !eng.project) return this.mpp;
    try {
      const d = 50;                                       // m
      const p0 = eng.project(c.lon, c.lat, c.h), pe = eng.project(c.lon + c.dlon * d, c.lat, c.h),
            pn = eng.project(c.lon, c.lat + c.dlat * d, c.h);
      if (p0 && pe && pn) {
        const px = Math.max(Math.hypot(pe.x - p0.x, pe.y - p0.y), Math.hypot(pn.x - p0.x, pn.y - p0.y));
        if (px > 0) this.mpp = d / px;
      }
    } catch { /* keep the last */ }
    return this.mpp;
  }

  /** One animation frame (app.js tick). */
  tick(now) {
    const dt = this.last === null ? 0 : Math.min((now - this.last) / 1000, 0.25);
    this.last = now;
    if (!this.on) return;
    if (dt > 0) this.t.fps = ema(this.t.fps, 1 / dt, 0.05);
    const why = this.unavailable();
    if (why !== this.why) this.refresh();
    const v = this.view;
    if (why || !v.depth || !v.water) { this._show(false); return; }
    const t0 = performance.now();
    this._build();
    if (!this.particles) {
      this.particles = new FlowParticles(this.raster, { maxParticles: this.p.maxParticles, life: this.p.life });
      this.viewAt = -Infinity;
    }
    this._ensureLayer();
    // velocities of the frame(s) shown
    const id0 = v.frameId, bl = v.blend;
    this._fetch(id0);
    if (bl) this._fetch(bl.frameId);
    const f0 = this._flow(id0);
    if (f0) this.lastFlow = f0;
    const fa = f0 || this.lastFlow;
    const f1 = bl ? this._flow(bl.frameId) : null;
    const P = this.particles;
    P.setField({ depth: v.depth, u: fa?.u || null, v: fa?.v || null,
                 depth1: bl ? bl.depth : null, u1: f1 ? f1.u : fa?.u || null, v1: f1 ? f1.v : fa?.v || null,
                 w: bl ? bl.w : 0, wet: v.wet });
    if (this.vTyp === null && fa) {
      const run = v.runSpeed;                           // the run's 98th percentile (/api/ranges), if known
      this.vTyp = Number.isFinite(run) && run > 0 ? run : typicalSpeed(fa.u, fa.v, v.depth, v.wet, 0.95);
      if (!(this.vTyp > 0)) this.vTyp = null;
    }
    P.vTyp = this.vTyp || 1;
    const k = flowSpeedup(this.raster, P.vTyp) * this.p.speed;
    if (Math.abs(k - this.k) > 1e-6 * k) { this.k = k; this._labels(); }
    this._updateView(now);
    P.setTarget(fa ? targetCount(this.raster, P.wetPixelCount(), this.p.density, this.p.maxParticles, P.visiblePixelCount()) : 0);
    if (!this.seg || this.seg.length < 5 * P.target) this.seg = new Float32Array(5 * Math.max(P.target, 1024));
    const n = P.step(dt, k, this.seg);
    const t1 = performance.now();
    // streak width: linePx screen pixels, in texels of the trail texture
    const texM = this.raster.width / this.texSize[0];
    const mpp = this._metresPerPixel(now);
    const half = mpp ? Math.min(Math.max(0.5 * this.p.linePx * mpp / texM, 0.6), 12) : 1;
    this.layer.draw(this.seg, n, { decay: fadeFactor(dt, this.p.trail), halfWidth: half });
    this._show(true);
    const t2 = performance.now();
    this.t.stepMs = ema(this.t.stepMs, t1 - t0, 0.05);
    this.t.drawMs = ema(this.t.drawMs, t2 - t1, 0.05);
    this.halfWidth = half;
    if (now - (this.labelAt || 0) > 500) { this.labelAt = now; this._labels(); }
  }

  /** The state for scripts and tests (window.__flooda5api.flow.state()). */
  state() {
    const r = this.raster, P = this.particles, rd = x => (Number.isFinite(x) ? Math.round(x * 100) / 100 : null);
    return {
      on: this.on, available: !this.why, why: this.why, shown: this.shown,
      density: this.p.density, speed: this.p.speed, trail: this.p.trail, linePx: this.p.linePx,
      particles: P ? P.n : 0, target: P ? P.target : 0, segments: P ? P.stats.segments : 0,
      speedup: rd(this.k), vTyp: rd(this.vTyp), halfWidth: rd(this.halfWidth), metresPerPixel: rd(this.mpp),
      raster: r ? { nx: r.nx, ny: r.ny, pixel: rd(r.dx), ms: Math.round(r.ms) } : null,
      inView: P ? { blocks: P.view ? P.view.nVisible : null, of: P.view ? P.view.bx * P.view.by : null,
                    pixels: P.visiblePixelCount(), wetPixels: P.wetPixelCount() } : null,
      viewMs: rd(this.viewMs), remembered: this.wanted,
      texture: this.texSize || null, frame: this.view.frameId ?? null,
      velocityFrame: this.lastFlow?.id ?? null, blend: this.view.blend ? rd(this.view.blend.w) : 0,
      stepMs: rd(this.t.stepMs), drawMs: rd(this.t.drawMs), fps: rd(this.t.fps),
    };
  }

  /** The scripting interface (window.__flooda5api.flow). */
  api() {
    return { set: o => this.set(o || {}), state: () => this.state(), clear: () => this.layer?.clear(),
             layer: () => this.layer };      // (the engine's flow layer: for the console)
  }
}

const ema = (prev, x, a) => (prev === null || !Number.isFinite(prev) ? x : prev + a * (x - prev));
const fmtK = k => (k >= 100 ? Math.round(k).toLocaleString() : k >= 10 ? k.toFixed(0) : k.toFixed(1));
