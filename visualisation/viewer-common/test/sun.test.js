import { test } from 'node:test';
import assert from 'node:assert/strict';
import { julianDay, solarCoordinates, refraction, sunPosition, sunVectorENU, daylight, compassPoint } from '../js/sun.js';

const close = (a, b, eps, what = '') => assert.ok(Math.abs(a - b) <= eps, `${what} ${a} vs ${b} (±${eps})`);
// the sun's highest point of a UTC day at (lon, lat), searched every 30 s
function noon(y, m, d, lon, lat) {
  let best = null;
  for (let k = 0; k < 2880; k++) {
    const ms = Date.UTC(y, m - 1, d) + k * 30000, p = sunPosition(ms, lon, lat);
    if (!best || p.elevation > best.elevation) best = { ...p, ms };
  }
  return best;
}

test('julianDay: the Unix epoch and J2000.0', () => {
  assert.equal(julianDay(0), 2440587.5);
  assert.equal(julianDay(Date.UTC(2000, 0, 1, 12)), 2451545.0);
  // Meeus, Astronomical Algorithms (2nd ed.), example 7.a: 1957 Oct 4.81 = JD 2436116.31
  close(julianDay(Date.UTC(1957, 9, 4) + 0.81 * 86400000), 2436116.31, 1e-6);
});

test('solarCoordinates: Meeus example 25.a (1992 Oct 13, 0h TD)', () => {
  // Meeus, Astronomical Algorithms (2nd ed.), example 25.a: apparent right
  // ascension 13h13m31.4s = 198.38083°, declination −7°47′01″ = −7.78507°,
  // apparent longitude 199.90895°; example 28.b: equation of time 13m42.7s.
  // (0h TD is about 59 s before 0h UT in 1992: below the tolerance)
  const c = solarCoordinates(Date.UTC(1992, 9, 13));
  close(c.rightAscension, 198.38083, 0.003, 'α');
  close(c.declination, -7.78507, 0.003, 'δ');
  close(c.longitude, 199.90895, 0.003, 'λ');
  close(c.equationOfTime, 13 + 42.7 / 60, 0.01, 'E (min)');
});

test('sunPosition: the NREL SPA example (Golden, Colorado, 2003-10-17 12:30:30 MST)', () => {
  // Reda & Andreas (2004), Solar position algorithm for solar radiation
  // applications, Solar Energy 76, 577–589, appendix A.5: 39.742476°N,
  // 105.1786°W, 2003-10-17 12:30:30 at UTC−7 → topocentric zenith 50.11162°,
  // azimuth 194.34024° (from north, eastward), equation of time 14.641503 min,
  // geocentric declination −9.31434°. (SPA's refraction is for 820 mbar and
  // 11 °C, NOAA's for the standard atmosphere: 0.003° apart here.)
  const p = sunPosition(Date.UTC(2003, 9, 17, 19, 30, 30), -105.1786, 39.742476);
  close(p.zenith, 50.11162, 0.02, 'zenith');
  close(p.azimuth, 194.34024, 0.02, 'azimuth');
  close(p.elevation, 90 - 50.11162, 0.02, 'elevation');
  close(p.equationOfTime, 14.641503, 0.02, 'E (min)');
  close(p.declination, -9.31434, 0.005, 'δ');
});

test('sunPosition: solar noon at the solstices (Carlisle, Christchurch, the equator)', () => {
  // At solar noon the sun is due south (north in the southern hemisphere) at
  // elevation 90° − |φ − δ|, δ = ±23.44° at the solstices (plus refraction,
  // under 0.01° that high).
  const c = noon(2005, 6, 21, -2.93, 54.89);                 // Carlisle, June solstice
  close(c.elevation, 90 - 54.89 + 23.44, 0.05, 'Carlisle elevation');
  close(c.azimuth, 180, 0.5, 'Carlisle azimuth');
  // solar noon there: 12:00 UTC + 2.93° × 4 min/° − E (E ≈ −1.6 min on 21 June) ≈ 12:13 UTC
  close((c.ms - Date.UTC(2005, 5, 21, 12)) / 60000, 2.93 * 4 + 1.6, 1.5, 'Carlisle solar noon (min after 12 UTC)');
  const n = noon(2005, 12, 21, 172.64, -43.53);              // Christchurch, December solstice
  close(n.elevation, 90 - 43.53 + 23.44, 0.05, 'Christchurch elevation');
  assert.ok(n.azimuth > 359.5 || n.azimuth < 0.5, `Christchurch azimuth ${n.azimuth} (north)`);
  const w = noon(2005, 12, 21, 172.64, 43.53);               // its mirror in the north: low in the south
  close(w.elevation, 90 - 43.53 - 23.44, 0.05, 'winter elevation');
  close(w.azimuth, 180, 0.5);
  const q = noon(2005, 3, 20, 0, 0);                          // the equator at the March equinox: overhead
  assert.ok(q.elevation > 89.5, `equinox elevation ${q.elevation}`);
});

test('sunPosition: morning in the east, evening in the west, night below the horizon', () => {
  const lon = -2.93, lat = 54.89;                             // Carlisle, 21 June (sunrise ~03:50, sunset ~20:40 UTC+1)
  const am = sunPosition(Date.UTC(2005, 5, 21, 6), lon, lat);
  const pm = sunPosition(Date.UTC(2005, 5, 21, 18), lon, lat);
  const night = sunPosition(Date.UTC(2005, 5, 21, 0, 15), lon, lat);
  assert.ok(am.azimuth > 45 && am.azimuth < 135 && am.elevation > 0, `morning ${am.azimuth} ${am.elevation}`);
  assert.ok(pm.azimuth > 225 && pm.azimuth < 315 && pm.elevation > 0, `evening ${pm.azimuth} ${pm.elevation}`);
  assert.ok(night.elevation < 0 && night.elevation > -18, `midnight ${night.elevation}`);
  // a midsummer night that far north stays above astronomical twilight: the sun is north
  assert.ok(Math.min(night.azimuth, 360 - night.azimuth) < 15, `midnight azimuth ${night.azimuth}`);
  close(night.elevation, -(90 - 54.89 - 23.44), 0.3, 'midnight elevation (solar midnight ≈ 00:13 UTC)');
  // geometric vs apparent: refraction lifts the sun most at the horizon (about 0.5°)
  const g = sunPosition(Date.UTC(2005, 5, 21, 6), lon, lat, { refract: false });
  close(am.elevation - g.elevation, refraction(g.elevation), 1e-12);
});

test('refraction: about 34′ at the horizon, 1′ at 45°, none at the zenith', () => {
  close(refraction(0), 1735 / 3600, 1e-12);
  close(refraction(45), 58.1 / 3600, 0.002);
  assert.equal(refraction(89), 0);
  assert.ok(refraction(-5) < 0.1 && refraction(-5) > 0);
});

test('sunVectorENU: unit vector, east at azimuth 90, up at elevation 90', () => {
  const v = sunVectorENU(213, 17);
  close(Math.hypot(...v), 1, 1e-12);
  const e = sunVectorENU(90, 0);
  close(e[0], 1, 1e-12); close(e[1], 0, 1e-12); close(e[2], 0, 1e-12);
  close(sunVectorENU(0, 90)[2], 1, 1e-12);
  const s = sunVectorENU(180, 30);
  close(s[1], -Math.cos(30 * Math.PI / 180), 1e-12);
});

test('daylight: 0 at night, 1 by day, smooth through twilight', () => {
  assert.equal(daylight(-20), 0);
  assert.equal(daylight(-6), 0);
  assert.equal(daylight(0), 0.5);
  assert.equal(daylight(6), 1);
  assert.equal(daylight(60), 1);
  assert.ok(daylight(-3) < daylight(3));
});

test('compassPoint', () => {
  assert.equal(compassPoint(0), 'N');
  assert.equal(compassPoint(359), 'N');
  assert.equal(compassPoint(194.3), 'SSW');
  assert.equal(compassPoint(90), 'E');
  assert.equal(compassPoint(-90), 'W');
});
