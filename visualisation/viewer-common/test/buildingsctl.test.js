// The Flooded buildings box in a live run (js/buildingsctl.js): the depths read again as frames
// arrive (throttled; at once when the run completes) — OpenStreetMap buildings with fetch=update
// and the viewer's header, never a new download — and the frame found by its time. DOM and
// engine stubbed.
import { test } from 'node:test';
import assert from 'node:assert/strict';

// (a stub: Node's own localStorage, where there is one, needs a file)
Object.defineProperty(globalThis, 'localStorage', { value: { getItem: () => null, setItem: () => {} }, configurable: true, writable: true });
const { BuildingsController, LIVE_REFRESH_MS } = await import('../js/buildingsctl.js');

const settle = () => new Promise(r => setTimeout(r, 30));
const lon0 = -2.94, lat0 = 54.89;
const sq = { lon: [lon0, lon0 + 1e-4, lon0 + 1e-4, lon0, lon0], lat: [lat0, lat0, lat0 + 1e-4, lat0 + 1e-4, lat0] };
function answer(t, extra = {}) {
  return { status: 'ready', source: 'osm', n: 1, t, depth: t.map((_, k) => 0.1 * k),
           feature_id: ['osm:way/1'], name: [''], class: ['house'], height_m: [6], ground_elev_m: [20], area_m2: [100],
           lon: [lon0 + 5e-5], lat: [lat0 + 5e-5], n_cells: [1], height_source: ['levels'],
           rings: { building: [0], offsets: [0, 5], inner: [false], ...sq },
           wet_depth_m: 0.05, tiles: 1, tiles_missing: 0, requests: 0, overpass: 'example.org', ...extra };
}
function setup({ tileset = null, respond }) {
  const els = {};
  const $ = id => (els[id] ??= { id, value: '', checked: false, hidden: id === 'bplot', textContent: '', disabled: false,
                                 childElementCount: 0, innerHTML: '', title: '' });
  const calls = [], meshes = [];
  const engine = { capabilities: { osmBuildings: true }, setOsmBuildings: m => meshes.push(m),
                   setOsmBuildingColours: () => {}, setBuildingColours: () => {} };
  const view = { k: 0, t: 0 };
  const ctl = new BuildingsController({
    engine, $, log: () => {}, loadChart: async () => null, goToTime: () => {},
    fetchJson: async (path, init) => { calls.push({ path, init }); return respond(path, calls.length); },
    frameIndex: () => view.k, frameTime: () => view.t, tileset: () => tileset, offset: () => 0,
    info: () => ({ osm_buildings: 'example.org' }) });
  return { ctl, $, calls, meshes, view, done: () => { clearInterval(ctl.timer); clearTimeout(ctl.live.timer); } };
}

test('OpenStreetMap buildings in a live run: read again from the cache (fetch=update, header), by time', async () => {
  let times = [0, 60];
  const s = setup({ respond: () => answer(times) });
  try {
    await s.ctl.setTileset(null);
    assert.ok(s.ctl.osm);
    await s.ctl.loadOsm(false);
    assert.equal(s.calls.length, 1);
    assert.equal(s.calls[0].path, '/api/osm-buildings?fetch=1');
    assert.equal(s.ctl.data.nFrames, 2);
    assert.equal(s.meshes.length, 1);
    // frames arrive: within LIVE_REFRESH_MS of the last read nothing is asked yet (throttled)…
    times = [0, 60, 120, 180];
    s.ctl.framesChanged();
    await settle();
    assert.equal(s.calls.length, 1);
    assert.ok(s.ctl.live.timer);
    // …after it, the depths are read again: fetch=update (the server's cache), with the viewer's header
    clearTimeout(s.ctl.live.timer); s.ctl.live.timer = null; s.ctl.live.at = Date.now() - LIVE_REFRESH_MS;
    s.ctl.framesChanged();
    await settle();
    assert.equal(s.calls.length, 2);
    assert.equal(s.calls[1].path, '/api/osm-buildings?fetch=update');
    assert.equal(s.calls[1].init.headers['X-FloodA5'], '1');
    assert.equal(s.ctl.data.nFrames, 4);
    assert.equal(s.meshes.length, 1);                                 // (the same buildings: the mesh kept)
    // the frame shown is found by its time: the viewer's list [0, 120, 180] (60 dropped), its frame 1 = t 120
    s.view.k = 1; s.view.t = 120;
    assert.equal(s.ctl.frame(), 2);
    s.view.k = 2; s.view.t = 240;                                     // a frame newer than the depths read
    assert.equal(s.ctl.frame(), 3);
    // the run completes: read at once (the last frames), still only from the cache
    times = [0, 60, 120, 180, 240];
    s.ctl.framesChanged();                                            // (throttled again…)
    s.ctl.framesChanged({ complete: true });                          // (…but complete does not wait)
    await settle();
    assert.equal(s.calls.length, 3);
    assert.equal(s.calls[2].path, '/api/osm-buildings?fetch=update');
    assert.equal(s.ctl.data.nFrames, 5);
    assert.ok(!s.calls.slice(1).some(c => /fetch=(1|refresh)/.test(c.path)));   // never a new download
  } finally { s.done(); }
});

test('OpenStreetMap buildings: a note when the area grew or the threshold is below the depth fetched for', async () => {
  const s = setup({ respond: () => answer([0, 60], { tiles_missing: 2 }) });
  try {
    await s.ctl.setTileset(null);
    await s.ctl.loadOsm(false);
    s.ctl.tick(true);
    assert.match(s.$('bldg-status').textContent, /grown beyond the buildings downloaded \(2 tiles/);
    s.ctl.threshold = 0.01; s.ctl.tick(true);
    assert.match(s.$('bldg-status').textContent, /buildings by shallower water are not included/);
  } finally { s.done(); }
});

test('tileset buildings in a live run: read again as frames arrive', async () => {
  let times = [0, 60];
  const s = setup({ tileset: 'city', respond: () => ({ ...answer(times), source: undefined }) });
  try {
    s.ctl.engine.capabilities = {};                                   // (a tileset: no OpenStreetMap mode)
    await s.ctl.setTileset('city');
    assert.equal(s.calls.length, 1);
    assert.equal(s.calls[0].path, '/api/buildings/city');
    assert.equal(s.ctl.data.nFrames, 2);
    times = [0, 60, 120];
    s.ctl.framesChanged({ complete: true });
    await settle();
    assert.equal(s.calls.length, 2);
    assert.equal(s.calls[1].path, '/api/buildings/city');
    assert.equal(s.ctl.data.nFrames, 3);
  } finally { s.done(); }
});
