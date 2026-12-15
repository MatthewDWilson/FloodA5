// inputsctl.js — the *Inputs* box and the inputs on the map: the run's point
// sources as markers (a symbol per kind) and its boundary sides as lines
// coloured by their condition, drawn by the engine (capabilities.inputs:
// setInputMarkers, setBoundaryLines); hover read-outs and clicks (app.js asks
// `hit`), and the series the plot panel draws for the *Inputs* variables
// (a source's discharge, the rain rate, cumulative volumes). The data:
// /api/inputs (inputs.js).

import {
  hasInputs, sourceList, boundarySegments, kindCounts, kindStyle, SIDE_TYPES, SIDE_STYLES, BOUNDARY_AUTO_MAX,
  markerCanvas, segmentDist2, seriesAt, seriesCurve, rainCurve, cumulativeVolumes, volumeLines,
} from './inputs.js';
import { finiteMedian } from './geometry.js';
import { esc } from './info.js';

const SIDES_KEY = 'flooda5.inputs.sides', SOURCES_KEY = 'flooda5.inputs.sources';
const HIT_PX = 9;                          // a marker or side within this many pixels is under the cursor
const MAX_HIT_SIDES = BOUNDARY_AUTO_MAX;   // sides tested for the hover read-out (more: markers only)
const LIFT = 1;                            // m above the bed (the overlays are drawn over everything anyway)

const ORIGINS = {
  'injection-point': '--injection-point', rainpoint: '--rainpoint', 'inflow-point': '--inflow-point',
  'bci-point': '.bci point entry (P)', 'bci-edge': '.bci edge entry (N/E/S/W)',
};

export class InputsController {
  /**
   * @param o { engine, $, log, fetchJson, store,
   *            view: { mesh(), centres(), offset(), times() → frame times, live() → bool },
   *            onPlot(kind, index) — kind 'source' (index: the source) | 'rain' | 'volume',
   *            onChange() — after /api/inputs answered }
   */
  constructor(o) {
    Object.assign(this, o);
    this.inp = null; this.sources = []; this.sides = null; this.placed = { mesh: null, offset: NaN };
    this.loading = null; this.lastTry = -Infinity;
    const $ = this.$;
    $('in-sources').checked = this.store.get(SOURCES_KEY) !== '0';
    $('in-sources').onchange = () => { this.store.set(SOURCES_KEY, $('in-sources').checked ? '1' : '0'); this.drawMarkers(); };
    $('in-sides').onchange = () => {
      this.store.set(SIDES_KEY, $('in-sides').checked ? '1' : '0');
      $('in-side-legend').hidden = !$('in-sides').checked;
      this.drawSides();
    };
    $('in-rain').onclick = () => this.onPlot('rain');
    $('in-volume').onclick = () => this.onPlot('volume');
  }

  /** Whether the engine draws the overlays. */
  get drawable() { return !!(this.engine.capabilities?.inputs && this.engine.setInputMarkers && this.engine.setBoundaryLines); }

  /** A new run (or its mesh): read /api/inputs again. */
  reset() {
    this.inp = null; this.sources = []; this.sides = null;
    this.placed = { mesh: null, offset: NaN };
    this.engine.setInputMarkers?.(null); this.engine.setBoundaryLines?.(null);
    this.$('inputs-section').hidden = true;
    this.status = { available: false };
    return this.load();
  }

  /** Read /api/inputs (a server or file without it: no inputs). */
  load() {
    this.lastTry = performance.now();
    this.loading ??= (async () => {
      let inp = null;
      try { inp = await this.fetchJson('/api/inputs'); } catch { inp = null; }
      this.set(inp);
    })().finally(() => { this.loading = null; });
    return this.loading;
  }

  /** A live run sets its inputs when its steps start: ask again (at most every 5 s) until it has them. */
  maybeReload() {
    if (!this.inp?.available && this.view.live() && performance.now() - this.lastTry > 5000) this.load();
  }

  set(inp) {
    const $ = this.$;
    this.inp = hasInputs(inp) ? inp : null;
    this.sources = this.inp ? sourceList(this.inp) : [];
    this.sides = this.inp?.boundaries ? boundarySegments(this.inp) : null;
    this.vol = this.inp ? cumulativeVolumes(this.inp) : null;
    $('inputs-section').hidden = !this.inp;
    this.status = { available: !!this.inp, derived: !!this.inp?.derived, sources: this.sources.length,
                    sides: this.sides?.n ?? 0, rain: this.inp?.rainfall?.attrs?.kind ?? null, applied: !!this.vol,
                    markers: 0, lines: 0 };
    if (!this.inp) { this.onChange?.(); return; }
    // the counts and legends
    const kc = kindCounts(this.sources);
    $('in-sources-n').textContent = `(${this.sources.length})`;
    $('in-sources').disabled = !this.sources.length;
    $('in-kinds').innerHTML = Object.entries(kc).map(([k, n]) => {
      let img = '';
      try { img = markerCanvas(k, 14, 2).toDataURL(); } catch { img = ''; }
      return `<span class="chip">${img ? `<img src="${img}" alt="">` : ''}${esc(kindStyle(k).label)} ${n}</span>`;
    }).join('');
    const s = this.sides;
    $('in-sides').disabled = !s?.n;
    $('in-sides-n').textContent = s ? `(${s.n.toLocaleString('en-GB')})` : '(not recorded)';
    $('in-side-legend').innerHTML = s ? SIDE_TYPES.filter(t => s.counts[t]).map(t =>
      `<span class="chip"><i class="side" style="background:${SIDE_STYLES[t].color}"></i>${esc(SIDE_STYLES[t].label)} ${s.counts[t].toLocaleString('en-GB')}</span>`).join('') : '';
    const pref = this.store.get(SIDES_KEY);
    $('in-sides').checked = !!s?.n && s.n <= BOUNDARY_AUTO_MAX && pref !== '0';
    $('in-side-legend').hidden = !$('in-sides').checked;
    const r = this.rainLine();
    $('in-rain').disabled = !r;
    $('in-volume').disabled = !this.vol;
    $('in-volume').title = this.vol ? 'Cumulative volumes: rain, sources, out through the boundary, and the water in the domain (a mass-balance view)'
      : 'The volumes applied per frame are not in this run\'s record (a file before /inputs, or a live run)';
    const notes = [];
    if (this.inp.derived) notes.push('Derived from the run\'s options (written before /inputs): constant rates and uniform rain only; no boundary sides or volumes.');
    if (s?.n > BOUNDARY_AUTO_MAX) notes.push(`${s.n.toLocaleString('en-GB')} boundary sides: off until ticked.`);
    if (!this.drawable) notes.push('This engine does not draw the inputs on the map.');
    $('in-note').textContent = notes.join(' ');
    this.place(true);
    this.onChange?.();
  }

  /** Re-place the overlays when the mesh or the vertical offset changed (every animation frame: cheap). */
  tick() {
    if (this.inp && (this.placed.mesh !== this.view.mesh() || this.placed.offset !== this.view.offset())) this.place();
  }

  place(force = false) {
    const mesh = this.view.mesh();
    if (!mesh && !force) return;
    this.placed = { mesh, offset: this.view.offset() };
    this.drawMarkers(); this.drawSides();
  }

  /** The height (m, the viewer's frame) of an overlay at cell i. */
  height(i) {
    const m = this.view.mesh(), off = this.view.offset();
    if (!m) return off;
    const z = i >= 0 && i < m.nCells ? m.elevation[i] : NaN;
    if (Number.isFinite(z)) return z + off + LIFT;
    this._median ??= new WeakMap();
    if (!this._median.has(m)) this._median.set(m, finiteMedian(m.base) || 0);
    return this._median.get(m) + off + LIFT;
  }

  /** Where source s is drawn: its point, else its cell's centre; null if neither is known. */
  where(s) {
    if (Number.isFinite(s.lon) && Number.isFinite(s.lat)) return { lon: s.lon, lat: s.lat };
    const c = this.view.centres(), m = this.view.mesh();
    if (c && m && s.cell >= 0 && s.cell < m.nCells) return { lon: c.lon[s.cell], lat: c.lat[s.cell] };
    return null;
  }

  drawMarkers() {
    if (!this.drawable) return;
    const on = this.inp && this.$('in-sources').checked && this.view.mesh();
    const list = [];
    if (on) {
      for (const s of this.sources) {
        const p = this.where(s);
        if (p) list.push({ lon: p.lon, lat: p.lat, h: this.height(s.cell), kind: s.kind, index: s.index });
      }
    }
    this.markers = list;
    this.engine.setInputMarkers(list.length ? list : null);
    if (this.status) this.status.markers = list.length;
  }

  drawSides() {
    if (!this.drawable) return;
    const s = this.sides, on = this.inp && s?.n && this.$('in-sides').checked && this.view.mesh();
    if (!on) {
      this.engine.setBoundaryLines(null);
      if (this.status) this.status.lines = 0;
      return;
    }
    const h = new Float64Array(s.n);
    for (let k = 0; k < s.n; k++) h[k] = this.height(s.cell[k]);
    this.engine.setBoundaryLines({ n: s.n, lonA: s.lonA, latA: s.latA, lonB: s.lonB, latB: s.latB, h, code: s.code,
                                   colors: SIDE_TYPES.map(t => SIDE_STYLES[t].color) });
    this.sideHeights = h;
    if (this.status) this.status.lines = s.n;
  }

  /**
   * What is under canvas pixel (x, y): {type: 'source', source} (the nearest
   * marker within HIT_PX), {type: 'side', k, source?} (a boundary side, when
   * drawn and not too many), or null.
   */
  hit(x, y) {
    if (!this.inp || !this.engine.project) return null;
    let best = null, bd = HIT_PX * HIT_PX;
    for (const m of this.markers || []) {
      let q = null;
      try { q = this.engine.project(m.lon, m.lat, m.h); } catch { q = null; }
      if (!q) continue;
      const d = (q.x - x) ** 2 + (q.y - y) ** 2;
      if (d <= bd) { bd = d; best = { type: 'source', source: this.sources[m.index] }; }
    }
    if (best) return best;
    const s = this.sides;
    if (!s?.n || !this.$('in-sides').checked || s.n > MAX_HIT_SIDES || !this.sideHeights) return null;
    bd = (HIT_PX * 0.7) ** 2;
    for (let k = 0; k < s.n; k++) {
      let a = null, b = null;
      try { a = this.engine.project(s.lonA[k], s.latA[k], this.sideHeights[k]); b = a && this.engine.project(s.lonB[k], s.latB[k], this.sideHeights[k]); } catch { a = null; }
      if (!a || !b) continue;
      const d = segmentDist2(x, y, a.x, a.y, b.x, b.y);
      if (d <= bd) { bd = d; best = { type: 'side', k, source: s.source[k] >= 0 ? this.sources[s.source[k]] ?? null : null }; }
    }
    return best;
  }

  /** The hover read-out of a hit at simulation time t: [[label, text]]. */
  tooltipRows(h, t) {
    const cell = (i, id) => (i >= 0 ? `${i}${id ? ` (${id})` : ''}` : '–');
    if (h.type === 'source') {
      const s = h.source, st = kindStyle(s.kind);
      const tt = Number.isFinite(t) ? t : this.range()[0];            // (no frame shown yet: the start)
      const q = seriesAt(s.t, s.q, s.interp, tt);
      return [
        [st.label, s.label || '–'],
        ['From', ORIGINS[s.origin] || s.origin || '–'],
        ['Cell', cell(s.cell, s.cellId)],
        ['Discharge', s.t.length ? `${Number.isFinite(q) ? +q.toPrecision(4) : '–'} m³/s ${Number.isFinite(t) ? 'now' : 'at the start'} (${s.interp})` : 'series not in the record'],
        ...(Number.isFinite(s.width) ? [['Width', `${+s.width.toPrecision(4)} m (q per unit width × it)`]] : []),
        ['', 'click: plot over time'],
      ];
    }
    const s = this.sides, k = h.k, type = SIDE_TYPES[s.code[k]];
    return [
      ['Boundary side', SIDE_STYLES[type].label],
      ['Cell', cell(s.cell[k], '')],
      ...(Number.isFinite(s.width[k]) ? [['Length', `${+s.width[k].toPrecision(4)} m`]] : []),
      ...(h.source ? [['Edge inflow', h.source.label || `source ${h.source.index}`], ['', 'click: plot its discharge']] : []),
    ];
  }

  /** The run's time range for the input plots: [t0, t1] (s). */
  range() {
    const ts = this.view.times();
    const ta = Number(this.inp?.attrs?.t_start);
    let t0 = Number.isFinite(ta) ? ta : 0;
    if (ts.length && ts[0] < t0) t0 = ts[0];
    let t1 = ts.length ? ts[ts.length - 1] : NaN;
    if (!(t1 > t0)) {
      const knots = [...this.sources.flatMap(s => s.t), ...(this.inp?.rainfall?.t || [])].filter(Number.isFinite);
      t1 = Math.max(t0 + 1, ...knots);
    }
    return [t0, t1];
  }

  /** Source k's discharge over the run (m³/s): {t, y}. */
  sourceLine(k) {
    const s = this.sources[k];
    if (!s) return { t: [], y: [] };
    const [t0, t1] = this.range();
    return seriesCurve(s.t, s.q, s.interp, t0, t1);
  }

  /** The rain rate over the run (mm/h): {t, y}, or null without rain values. */
  rainLine() {
    if (!this.inp) return null;
    const [t0, t1] = this.range();
    const c = rainCurve(this.inp, t0, t1);
    return c ? { t: c.t, y: c.y.map(v => (Number.isFinite(v) ? v * 3.6e6 : null)) } : null;
  }

  /** The cumulative volumes' lines: [{key, label, t, y}]. */
  volumeLines() {
    const v = this.vol;
    return v ? volumeLines(v).map(l => ({ key: l.key, label: l.label, t: v.t, y: l.values })) : [];
  }
}
