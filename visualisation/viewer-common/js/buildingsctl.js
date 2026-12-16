// buildingsctl.js — the *Flooded buildings* box and its plots: a local 3D
// tileset with a buildings layer (/api/info "buildings"; viewer_buildings.jl)
// gets its buildings coloured by the depth at each (engine.setBuildingColours),
// the number flooded now and over the event, and two plots: buildings flooded
// over time, and buildings by depth class at the time shown. The data are
// buildings.js; Chart.js comes from the app (loaded when the plots open).
//
// A basemap without buildings of its own (the Google tiles, imagery on
// terrain, flat maps) offers OpenStreetMap buildings instead, downloaded only
// when asked (*OpenStreetMap buildings*: /api/osm-buildings, viewer_osm.jl):
// they are drawn extruded and semi-transparent (osm-buildings.js;
// engine.setOsmBuildings, setOsmBuildingColours), with the same counts,
// plots and CSV.

import { Buildings, DEPTH_CLASSES, DRY, classLabels } from './buildings.js';
import { extrudeBuildings, buildingColours, heightSummary, DEFAULT_OPACITY, OSM_ATTRIBUTION_HTML } from './osm-buildings.js';
import { formatTime } from './protocol.js';
import { setFoldStatus } from './fold.js';

const TEXT = '#d2e3ec', DIM = '#6b8293', GRID = '#1f2d39', LINE = '#3987e5';
const THRESHOLD_KEY = 'flooda5.buildings.threshold', DRY_KEY = 'flooda5.buildings.lightenDry';
const OPACITY_KEY = 'flooda5.buildings.osmOpacity';
/** The depth (m) a cell must have reached for the server to fetch OpenStreetMap buildings around it (viewer_osm.jl OSM_WET_DEPTH). */
const OSM_WET = 0.05;
const DRY_LABEL = { tileset: ['Lighten dry ones', 'Draw the buildings on the mesh that are not flooded lighter, so the flooded ones stand out; off: their own colours'],
                    osm: ['Show dry ones', 'Draw the buildings that are not flooded too, light grey; off: only the flooded ones'] };

export class BuildingsController {
  /**
   * @param o { engine, $, log, fetchJson, loadChart, frameIndex: () => k, goToTime: t => …,
   *            tileset: () => the basemap's tileset with buildings, or null,
   *            offset: () => the vertical offset (m), info: () => /api/info }
   */
  constructor(o) {
    Object.assign(this, o);
    this.name = null; this.data = null; this.on = false; this.shown = { k: -1, thr: NaN, on: false };
    this.osm = false;                 // OpenStreetMap buildings mode (no buildings in the basemap)
    this.osmData = null;              // their Buildings, once downloaded (kept over basemap changes)
    this.osmJob = 0;
    this.osmWanted = false;           // asked for in this page: asked again for a new run
    this.osmDrawn = { data: null, offset: NaN };
    this.threshold = Number(localStorage.getItem(THRESHOLD_KEY)) || 0.1;
    this.dry = localStorage.getItem(DRY_KEY) !== '0';
    const op = Number(localStorage.getItem(OPACITY_KEY));
    this.opacity = op >= 0.1 && op <= 1 ? op : DEFAULT_OPACITY;
    const $ = this.$;
    $('bldg-thr').value = String(this.threshold);
    $('bldg-dry').checked = this.dry;
    $('bldg-opacity').value = String(this.opacity);
    $('bldg-opacity').oninput = () => {
      const v = Number($('bldg-opacity').value);
      if (v >= 0.1 && v <= 1) { this.opacity = v; localStorage.setItem(OPACITY_KEY, String(v)); this.tick(true); }
    };
    $('bldg-osm-load').onclick = () => this.loadOsm(false);
    $('bldg-osm-refresh').onclick = () => this.loadOsm(true);
    $('bldg-dry').onchange = () => {
      this.dry = $('bldg-dry').checked; localStorage.setItem(DRY_KEY, this.dry ? '1' : '0');
      this.legend(); this.tick(true);
    };
    $('bldg-on').onchange = () => {
      this.on = $('bldg-on').checked; $('bldg-controls').hidden = !this.on;
      if (this.osm && this.data) this.drawOsm(this.on ? this.data : null);
      this.tick(true);
    };
    $('bldg-thr').onchange = () => {
      const v = Number($('bldg-thr').value);
      if (Number.isFinite(v) && v >= 0) { this.threshold = v; localStorage.setItem(THRESHOLD_KEY, String(v)); }
      $('bldg-thr').value = String(this.threshold);
      this.tick(true);
    };
    $('bldg-plots').onclick = () => this.openPlots();
    $('bplot-close').onclick = () => { $('bplot').hidden = true; };
    $('bldg-csv').onclick = () => this.saveCsv();
    this.timer = setInterval(() => this.tick(false), 250);
  }

  /** Whether the engine can draw OpenStreetMap buildings. */
  get osmCapable() { return !!this.engine.capabilities?.osmBuildings; }

  /**
   * The basemap's tileset (its name under /tiles/) if it has buildings, else null
   * (then OpenStreetMap buildings are offered); called after every basemap change.
   */
  async setTileset(name) {
    const $ = this.$;
    const osm = !name && this.osmCapable;
    if (name === this.name && osm === this.osm) return;
    this.name = name; this.data = null; this.osm = osm;
    this.engine.setBuildingColours?.(null);
    this.shown = { k: -1, thr: NaN, on: false };
    $('bldg-section').hidden = !(osm || (name && this.engine.setBuildingColours));
    setFoldStatus($('bldg-fold-status'), '');
    $('bplot').hidden = true;
    this.showOsm();
    if (osm) return;
    if (!name || !this.engine.setBuildingColours) return;
    $('bldg-status').textContent = 'Matching the buildings to the mesh and reading their depths…';
    for (let tries = 0; this.name === name; tries++) {
      let a;
      try { a = await this.fetchJson(`/api/buildings/${encodeURIComponent(name)}`); }
      catch (e) { $('bldg-status').textContent = `Buildings not available: ${e.message || e}`; return; }
      if (this.name !== name) return;
      if (a.status === 'ready') {
        try { this.data = new Buildings(a); } catch (e) { $('bldg-status').textContent = `Buildings: ${e.message}`; return; }
        this.log(`Buildings of ${name}: ${this.data.n} (${this.data.onMesh()} on the mesh), depths over ${this.data.nFrames} frames.`);
        this.tick(true);
        return;
      }
      if (a.status === 'failed') { $('bldg-status').textContent = `Buildings: ${a.error}`; this.log(`Buildings: ${a.error}`, 'err'); return; }
      await new Promise(r => setTimeout(r, Math.min(1000 + 500 * tries, 5000)));
    }
  }

  /** A new run (mesh or frames): read the buildings again (OpenStreetMap ones only if they were asked for in this page). */
  reset() {
    this.name = undefined;
    this.osmData = null; this.osmJob++;
    this.drawOsm(null);
    this.setTileset(this.tileset());
    if (this.osm && this.osmWanted) this.loadOsm(false);
  }

  // -------------------------------------------------------------------------
  // OpenStreetMap buildings

  /** The box in OpenStreetMap mode: the button, or the buildings drawn; off in tileset mode. */
  showOsm() {
    const $ = this.$, osm = this.osm, info = this.info?.() || {};
    $('bldg-osm').hidden = !osm;
    const [label, title] = DRY_LABEL[osm ? 'osm' : 'tileset'];
    $('bldg-dry-label').textContent = label; $('bldg-dry-label').title = title;
    $('bldg-opacity-row').hidden = !osm;
    if (!osm) { this.drawOsm(null); return; }
    const host = info.osm_buildings;
    $('bldg-osm-load').disabled = !host;
    $('bldg-osm-host').textContent = host || 'Overpass';
    $('bldg-osm-ask').hidden = !!this.osmData;
    $('bldg-osm-refresh').hidden = !this.osmData;
    $('bldg-osm-credit').hidden = !this.osmData;
    if (!host) $('bldg-status').textContent = 'OpenStreetMap buildings need the FloodA5 server (web_replay.jl): ' +
                                              'not available for a file read in the browser.';
    else if (!this.osmData) $('bldg-status').textContent = '';
    if (this.osmData) { this.data = this.osmData; this.tick(true); }
  }

  /** Ask the server for the OpenStreetMap buildings of the flooded area (`refresh`: download again), then draw them. */
  async loadOsm(refresh) {
    const $ = this.$, job = ++this.osmJob;
    this.osmWanted = true;
    if (!this.on) { this.on = true; $('bldg-on').checked = true; $('bldg-controls').hidden = false; }
    $('bldg-osm-load').disabled = true; $('bldg-osm-refresh').disabled = true;
    const wet = Math.min(OSM_WET, this.threshold);
    const q = wet === OSM_WET ? '' : `&wet=${wet}`;
    const say = t => { if (job === this.osmJob) $('bldg-status').textContent = t; };
    say('Asking the server for OpenStreetMap buildings…');
    try {
      let a = await this.fetchJson(`/api/osm-buildings?fetch=${refresh ? 'refresh' : '1'}${q}`);
      for (let tries = 0; a.status === 'computing'; tries++) {
        say(`OpenStreetMap buildings: ${a.progress || 'working…'}`);
        await new Promise(r => setTimeout(r, Math.min(1000 + 250 * tries, 3000)));
        if (job !== this.osmJob) return;
        a = await this.fetchJson(`/api/osm-buildings${q ? `?${q.slice(1)}` : ''}`);
      }
      if (job !== this.osmJob) return;
      if (a.status !== 'ready') throw new Error(a.error || `status ${a.status}`);
      const d = new Buildings(a);
      d.osm = a;
      this.osmData = d;
      const from = a.requests ? `downloaded from ${a.overpass} (${a.requests} request${a.requests > 1 ? 's' : ''})` : 'from the cache';
      this.log(`OpenStreetMap buildings: ${d.n} on the mesh, ${from}, data of ${String(a.osm_base || a.fetched || '').slice(0, 10)}; ` +
               `area ${a.tiles} tiles (${a.area_km2} km²); heights: ${heightSummary(a)}.`);
      if (this.osm) { this.data = d; this.showOsm(); }
    } catch (e) {
      if (job !== this.osmJob) return;
      say(`OpenStreetMap buildings: ${e.message || e}`);
      this.log(`OpenStreetMap buildings: ${e.message || e}`, 'err');
    } finally {
      if (job === this.osmJob) { $('bldg-osm-load').disabled = !this.info?.()?.osm_buildings; $('bldg-osm-refresh').disabled = false; }
    }
  }

  /** Draw (or with null remove) the OpenStreetMap buildings' mesh; rebuilt when the vertical offset changes. */
  drawOsm(d) {
    const off = d ? this.offset() : NaN;
    if (d === this.osmDrawn.data && (!d || off === this.osmDrawn.offset)) return;
    this.osmDrawn = { data: d, offset: off };
    if (!this.osmCapable) return;
    this.engine.setOsmBuildings(d ? extrudeBuildings(d.osm, { offset: off }) : null);
    this.shown.k = -1;                                   // (colour the new mesh)
  }

  /** The attribution while OpenStreetMap buildings are drawn, else ''. */
  credit() { return this.osm && this.on && this.osmData ? OSM_ATTRIBUTION_HTML : ''; }

  frame() {
    const d = this.data;
    if (!d) return -1;
    const k = this.frameIndex();
    return k >= 0 ? Math.min(k, d.nFrames - 1) : -1;
  }

  /** Recolour and redraw when the frame, the threshold or the switch changed (or `force`). */
  tick(force) {
    const d = this.data, $ = this.$;
    if (!d) return;
    const osm = this.osm && d === this.osmData;
    if (osm) this.drawOsm(this.on ? d : null);           // (the offset may have changed)
    const k = this.frame(), thr = this.threshold, on = this.on;
    if (!force && k === this.shown.k && thr === this.shown.thr && on === this.shown.on) return;
    const thrChanged = thr !== this.shown.thr || this.counts?.length !== d.nFrames || this.countsOf !== d;
    this.shown = { k, thr, on };
    if (thrChanged || !this.counts) { this.counts = d.floodedCounts(thr); this.ever = d.everFlooded(thr); this.countsOf = d; }
    if (osm) this.engine.setOsmBuildingColours(on && k >= 0 ? buildingColours(d, k, thr, { dry: this.dry, opacity: this.opacity }) : null);
    else this.engine.setBuildingColours(on && k >= 0 ? d.colouring(k, thr, { dry: this.dry }) : null);
    const now = k >= 0 ? this.counts[k] : 0;
    $('bldg-status').textContent = k < 0 ? '' :
      `${now} of ${d.onMesh()} ${osm ? 'OpenStreetMap ' : ''}buildings on the mesh flooded at ${formatTime(d.t[k])} (≥ ${thr} m); ` +
      `${this.ever} at some time in the run.`;
    setFoldStatus($('bldg-fold-status'), k < 0 ? '' : `${now} flooded`);   // (the closed section's title)
    if (thrChanged || !$('bldg-legend').childElementCount) this.legend();
    if (!$('bplot').hidden) this.drawPlots();
  }

  legend() {
    const labels = classLabels(this.threshold), first = DEPTH_CLASSES.length - labels.length;
    this.$('bldg-legend').innerHTML = labels.map((l, i) =>
      `<span class="chip"><i style="background:${DEPTH_CLASSES[first + i].color}"></i>${l}</span>`).join('') +
      (this.dry ? `<span class="chip"><i style="background:${DRY.color}"></i>dry</span>` : '');
  }

  async openPlots() {
    const $ = this.$;
    $('bplot').hidden = false;
    let Chart;
    try { Chart = await this.loadChart(); } catch (e) { this.log(`Chart.js did not load: ${e.message || e}`, 'err'); return; }
    if (!this.lineChart) {
      const axes = (x, y) => ({
        x: { title: { display: true, text: x, color: DIM }, ticks: { color: DIM }, grid: { color: GRID } },
        y: { title: { display: true, text: y, color: DIM }, ticks: { color: DIM, precision: 0 }, grid: { color: GRID }, beginAtZero: true },
      });
      this.lineChart = new Chart($('bplot-count'), {
        type: 'line',
        data: { labels: [], datasets: [{ data: [], borderColor: LINE, borderWidth: 2, pointRadius: 0, tension: 0 },
                                         { data: [], borderColor: TEXT, borderWidth: 1, pointRadius: 4, pointBackgroundColor: TEXT, showLine: false }] },
        options: {
          animation: false, maintainAspectRatio: false, interaction: { mode: 'index', intersect: false },
          plugins: { legend: { display: false }, title: { display: true, text: 'Buildings flooded', color: TEXT },
                     tooltip: { filter: it => it.datasetIndex === 0, callbacks: { title: it => `t = ${it[0].label}` } } },
          scales: axes('time since the start', 'buildings'),
          onClick: (ev, els) => { if (els.length) this.goToTime(this.data.t[els[0].index]); },
        },
      });
      this.barChart = new Chart($('bplot-hist'), {
        type: 'bar',
        data: { labels: [], datasets: [{ data: [], backgroundColor: [], borderRadius: 4, borderSkipped: 'bottom' }] },
        options: {
          animation: false, maintainAspectRatio: false,
          plugins: { legend: { display: false }, title: { display: true, text: '', color: TEXT } },
          scales: axes('depth at the building', 'buildings'),
        },
      });
    }
    this.drawPlots();
  }

  drawPlots() {
    const d = this.data;
    if (!d || !this.lineChart) return;
    const k = this.frame(), thr = this.threshold;
    const L = this.lineChart, B = this.barChart;
    L.data.labels = Array.from(d.t, t => formatTime(t));
    L.data.datasets[0].data = Array.from(this.counts);
    L.data.datasets[1].data = Array.from(this.counts, (c, i) => (i === k ? c : null));
    L.options.plugins.title.text = `Buildings flooded (depth ≥ ${thr} m): ${this.ever} at some time`;
    L.update('none');
    const labels = classLabels(thr), first = DEPTH_CLASSES.length - labels.length;
    B.data.labels = labels;
    B.data.datasets[0].data = k >= 0 ? d.histogram(k, thr) : labels.map(() => 0);
    B.data.datasets[0].backgroundColor = labels.map((_, i) => DEPTH_CLASSES[first + i].color);
    B.options.plugins.title.text = k >= 0 ? `Flooded buildings by depth at ${formatTime(d.t[k])}` : '';
    B.update('none');
  }

  /** Per building: id, name, class, height, ground, cells, depth now, maximum depth. */
  saveCsv() {
    const d = this.data;
    if (!d) return;
    const k = this.frame(), q = s => `"${String(s ?? '').replace(/"/g, '""')}"`, f = v => (Number.isFinite(v) ? v.toFixed(3) : '');
    const o = d.osm;                                     // OpenStreetMap buildings: their source and the heights' origin
    const src = o ? `OpenStreetMap buildings (© OpenStreetMap contributors, ODbL; ${o.overpass}, data of ${o.osm_base || o.fetched})`
                  : `tileset ${this.name}`;
    const rows = [`# FloodA5 flooded buildings, ${src}, frame ${k + 1} (t = ${k >= 0 ? d.t[k] : ''} s)`,
                  'feature_id,name,class,height_m,ground_elev_m,n_cells,depth_now_m,max_depth_m' + (o ? ',height_source' : '')];
    for (let b = 0; b < d.n; b++) {
      rows.push([q(d.featureId[b]), q(d.name[b]), q(d.cls[b]), d.height[b] ?? '', d.ground[b] ?? '', d.nCells[b],
                 k >= 0 ? f(d.depthAt(b, k)) : '', f(d.maxDepth(b)), ...(o ? [o.height_source?.[b] ?? ''] : [])].join(','));
    }
    const a = document.createElement('a');
    a.href = URL.createObjectURL(new Blob([rows.join('\n') + '\n'], { type: 'text/csv' }));
    a.download = `flooda5-buildings-${o ? 'osm' : this.name}.csv`;
    a.click();
    setTimeout(() => URL.revokeObjectURL(a.href), 1000);
  }
}
