import { test } from 'node:test';
import assert from 'node:assert/strict';
import { metresPerDegree, offsetLonLat } from '../js/boat-physics.js';
import {
  EFFECT_DEFAULTS, WAKE_DEFAULTS, newEngine, stepEngine, rideAttitude, newWake, recordWake, advectWake,
  wakeFade, sternOf, allocWake, wakeRibbons, engineSound,
} from '../js/boat-effects.js';

const DEG = Math.PI / 180;
const close = (a, b, tol, msg) => assert.ok(Math.abs(a - b) <= tol, `${msg ?? ''} ${a} vs ${b}`);
const run = (e, input, ctx, seconds, dt = 1 / 60) => { for (let t = 0; t < seconds; t += dt) stepEngine(e, input, ctx, dt); return e; };
const deep = { depth: 2, grounded: false, speed: 0 };

test('engine: turns with the helm (±30°, propeller to port when steering to starboard)', () => {
  const e = run(newEngine(), { throttle: 0, steer: 1 }, deep, 2);
  close(e.yaw, -30 * DEG, 1e-3, 'full starboard helm');
  // the lower unit (aft, −z) swings to port (+x) for a rotation by yaw about +y: x' = z sin(yaw)
  assert.ok(-1 * Math.sin(e.yaw) > 0);
  run(e, { throttle: 0, steer: -0.5 }, deep, 2);
  close(e.yaw, 15 * DEG, 1e-3, 'half port helm');
  run(e, { throttle: 0, steer: 0 }, deep, 2);
  close(e.yaw, 0, 1e-3, 'amidships');
});

test('engine: speed follows the throttle; the propeller turns in gear only, astern backwards', () => {
  const e = newEngine();
  run(e, { throttle: 0, steer: 0 }, deep, 3);
  close(e.rpm, EFFECT_DEFAULTS.idle, 1e-3, 'idle');
  const p0 = e.prop;
  run(e, { throttle: 0, steer: 0 }, deep, 1);
  assert.equal(e.prop, p0, 'neutral: still');
  run(e, { throttle: 1, steer: 0 }, deep, 3);
  close(e.rpm, 1, 2e-3, 'full');
  // full ahead: propRev revolutions a second
  const a = e.prop, dt = 1 / 60;
  stepEngine(e, { throttle: 1, steer: 0 }, deep, dt);
  close(((e.prop - a) + 2 * Math.PI) % (2 * Math.PI), EFFECT_DEFAULTS.propRev * 2 * Math.PI * dt, 1e-3, 'ahead');
  const b = e.prop;
  stepEngine(e, { throttle: -1, steer: 0 }, deep, dt);
  assert.ok(Math.sin(e.prop - b) < 0, 'astern turns it back');
});

test('engine: raised in shallow water or aground, trimmed out when planing', () => {
  const e = run(newEngine(), { throttle: 0.5, steer: 0 }, { depth: 0.3, grounded: false, speed: 1 }, 5);
  close(e.tilt, EFFECT_DEFAULTS.tiltUp, 1e-3, 'shallow');
  run(e, { throttle: 0.5, steer: 0 }, { depth: 2, grounded: true, speed: 0 }, 5);
  close(e.tilt, EFFECT_DEFAULTS.tiltUp, 1e-3, 'aground');
  run(e, { throttle: 1, steer: 0 }, { depth: 2, grounded: false, speed: 8 }, 6);
  close(e.tilt, EFFECT_DEFAULTS.trimOut, 1e-3, 'planing');
  run(e, { throttle: 0, steer: 0 }, { depth: 2, grounded: false, speed: 8 }, 6);
  close(e.tilt, 0, 1e-3, 'off the throttle: down');
});

test('ride: bow up most at the hump, settling when planing; heel into the turn with speed', () => {
  const p = EFFECT_DEFAULTS;
  close(rideAttitude(0, 0).trim, 0, 1e-12, 'at rest');
  close(rideAttitude(p.hump, 0).trim, p.bowUp, 1e-12, 'hump');
  close(rideAttitude(p.planing + 2, 0).trim, p.bowUp * p.planeTrim, 1e-12, 'planing');
  assert.ok(rideAttitude(1, 0).trim < rideAttitude(3, 0).trim);
  // to starboard (steer +): the starboard side goes down (roll < 0), more with speed, none at rest
  assert.ok(rideAttitude(6, 1).heel < 0 && rideAttitude(6, -1).heel > 0);
  close(rideAttitude(0, 1).heel, 0, 1e-12);
  assert.ok(Math.abs(rideAttitude(3, 1).heel) < Math.abs(rideAttitude(6, 1).heel));
  close(rideAttitude(20, 1).heel, -p.heelMax, 1e-12, 'limited');
});

// --- the wake -----------------------------------------------------------------

const LON = -2.93, LAT = 54.89;

/** A boat driving north at `speed` m/s for `seconds`, recorded at 60 frames/s; returns the wake and the head. */
function drive(speed, seconds, { heading = 0, throttle = 1 } = {}) {
  const w = newWake();
  let q = { lon: LON, lat: LAT };
  const dt = 1 / 60;
  let t = 0;
  for (; t < seconds; t += dt) {
    q = offsetLonLat(q.lon, q.lat, Math.sin(heading) * speed * dt, Math.cos(heading) * speed * dt);
    recordWake(w, t, { ...q, heading, speed, throttle });
  }
  return { w, head: { ...q, heading, speed, throttle }, now: t };
}

test('wake history: bounded to maxAge (and the point cap), oldest first', () => {
  const { w, now } = drive(5, 60);
  const p = WAKE_DEFAULTS;
  assert.ok(w.pts.length <= Math.ceil(p.maxAge / p.interval) + 2, `${w.pts.length} points`);
  assert.ok(w.pts.length >= p.maxAge / (p.interval + 1 / 60) - 2, 'about maxAge / interval');
  assert.ok(now - w.pts[0].t <= p.maxAge + 1e-9, 'nothing older than maxAge');
  for (let k = 1; k < w.pts.length; k++) assert.ok(w.pts[k].t - w.pts[k - 1].t >= p.interval - 1e-9, 'spaced');
  // a burst of frames at one time adds nothing
  const n = w.pts.length;
  recordWake(w, now, { lon: LON, lat: LAT, heading: 0, speed: 0, throttle: 0 });
  recordWake(w, now + 0.01, { lon: LON, lat: LAT, heading: 0, speed: 0, throttle: 0 });
  assert.ok(w.pts.length <= n + 1);
});

test('wake fade: 1 when new, 0 at maxAge, decreasing', () => {
  close(wakeFade(0), 1, 1e-12);
  close(wakeFade(WAKE_DEFAULTS.maxAge), 0, 1e-12);
  close(wakeFade(2 * WAKE_DEFAULTS.maxAge), 0, 1e-12);
  let last = 2;
  for (let a = 0; a <= WAKE_DEFAULTS.maxAge; a += 0.5) { const f = wakeFade(a); assert.ok(f <= last && f >= 0); last = f; }
});

test('wake drifts with the current', () => {
  const { w } = drive(5, 3);
  const before = w.pts.map(q => ({ ...q }));
  advectWake(w, () => [1, -0.5], 2);
  const { mx, my } = metresPerDegree(LAT);
  w.pts.forEach((q, k) => {
    close((q.lon - before[k].lon) * mx, 2, 1e-4); close((q.lat - before[k].lat) * my, -1, 1e-4);
  });
  advectWake(w, () => null, 2);                   // no current (dry, or none in the run): stays
  close((w.pts[0].lon - before[0].lon) * mx, 2, 1e-4);
});

test('wake ribbons: the wash widens with age; the Kelvin arms at speed · age · tan 19.47°', () => {
  const beam = 2.3, p = WAKE_DEFAULTS;
  const { w, head, now } = drive(6, 30);
  const out = wakeRibbons(w, head, now, beam, allocWake());
  const n = w.pts.length + 1;
  assert.equal(out.nVert, 7 * n);
  assert.equal(out.nIdx, 6 * (n - 1) * (2 + 1 + 1));
  for (let i = 0; i < out.nIdx; i++) assert.ok(out.index[i] < out.nVert);
  const { mx, my } = metresPerDegree(LAT);
  const dist = (a, b) => Math.hypot((out.lon[a] - out.lon[b]) * mx, (out.lat[a] - out.lat[b]) * my);
  // the wash: point k has vertices 3k (side −1), 3k + 1 (centre), 3k + 2 (side +1)
  const widthAt = k => dist(3 * k, 3 * k + 2);
  close(widthAt(0), 2 * p.washHalf * beam, 1e-3, 'at the stern');
  assert.ok(widthAt(50) > widthAt(10) && widthAt(10) > widthAt(0), 'widens');
  const k = 50, age = out.age[3 * k];
  close(widthAt(k), 2 * (p.washHalf * beam + p.washGrow * age), 1e-3, 'width at age');
  // going north, starboard is east: side +1 is east of the centre
  assert.ok(out.lon[3 * k + 2] > out.lon[3 * k + 1]);
  // the arms: point k's starboard arm (second arm block) centred speed·age·tan(19.47°) + washHalf·beam from the track
  const arm = 3 * n + 2 * n, s0 = arm + 2 * k;                   // starboard arm, point k: vertices s0 (inner), s0 + 1 (outer)
  const mid = ((out.cross[s0] + out.cross[s0 + 1]) / 2);
  close(mid, Math.min(p.washHalf * beam + 6 * age * Math.tan(p.kelvin), p.armMax), 1e-6, 'Kelvin');
  assert.equal(out.kind[s0], 1); assert.equal(out.kind[3 * k], 0);
  close(out.strength[s0], Math.exp(-age / p.armLife), 1e-6, 'arms at 6 m/s, dying away');
  close(out.strength[arm + 1], 1, 1e-6, 'new arm at full strength');
  // the V's half-angle behind a boat on a straight course: lateral / distance behind → tan 19.47°
  const behind = out.along[3 * k], lateral = out.cross[s0] + out.cross[s0 + 1];
  close(Math.atan((lateral / 2 - p.washHalf * beam) / behind), p.kelvin, 0.01, 'angle');
});

test('wake ribbons: no arms at low speed, the wash with the throttle', () => {
  const { w, head, now } = drive(1, 10, { throttle: 0.5 });
  const out = wakeRibbons(w, head, now, 2.3, allocWake());
  const n = w.pts.length + 1;
  for (let v = 3 * n; v < out.nVert; v++) assert.equal(out.strength[v], 0, 'arms off');
  assert.ok(out.strength[0] >= 0.3, 'the wash at half throttle');
  // a single point: nothing to draw
  assert.equal(wakeRibbons(newWake(), head, now, 2.3, allocWake()).nVert, 0);
});

test('stern: behind the centre along the heading', () => {
  const s = sternOf(LON, LAT, 90 * DEG, 5.5);
  const { mx } = metresPerDegree(LAT);
  close((s.lon - LON) * mx, -WAKE_DEFAULTS.stern * 5.5, 1e-6);
  close(s.lat, LAT, 1e-12);
});

test('engine sound: higher, louder and brighter with engine speed', () => {
  const lo = engineSound(0.12, 0), hi = engineSound(1, 1, 8);
  assert.ok(hi.freq > lo.freq && hi.gain > lo.gain && hi.cutoff > lo.cutoff && hi.noise > lo.noise);
  assert.ok(lo.freq > 20 && hi.freq < 400, 'an engine note');
  assert.ok(hi.gain <= 0.25, 'not loud');
  for (const v of Object.values(engineSound(NaN, NaN, NaN))) assert.ok(Number.isFinite(v), "finite");
});
