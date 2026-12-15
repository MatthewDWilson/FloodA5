// sun.js — where the sun is in the sky for a date, time and place: the
// solar position of NOAA's solar calculator (gml.noaa.gov/grad/solcalc;
// the low-accuracy formulas of Meeus, Astronomical Algorithms, 2nd ed.,
// ch. 25 and 28): about 0.01° from 1800 to 2100, plenty for lighting a
// scene. Pure (no DOM, no engine): the viewers place their sun with it
// (app.js → engine.setSunPosition), and test/sun.test.js checks it against
// published positions.
//
// Conventions: dates are milliseconds since 1970-01-01T00:00Z (UTC; Date.now()
// and Date.UTC() give them); longitudes east positive, latitudes north
// positive, degrees; azimuth in degrees clockwise from north (90 = east,
// 180 = south); elevation in degrees above the horizon, apparent (with the
// atmosphere's refraction, as NOAA's calculator) unless asked otherwise.

const DEG = Math.PI / 180;
const MS_PER_DAY = 86_400_000;
const UNIX_EPOCH_JD = 2440587.5;
const J2000_JD = 2451545.0;

const mod360 = x => ((x % 360) + 360) % 360;

/** Julian day (UT) of a date (ms since the Unix epoch). */
export function julianDay(ms) { return ms / MS_PER_DAY + UNIX_EPOCH_JD; }

/**
 * The sun's apparent equatorial position at a date (ms, UT used as TT: the
 * difference, about a minute, moves the sun by 0.0007°): declination,
 * right ascension (degrees), the equation of time (minutes; apparent minus
 * mean solar time) and the sun's apparent ecliptic longitude.
 */
export function solarCoordinates(ms) {
  const T = (julianDay(ms) - J2000_JD) / 36525;                       // Julian centuries from J2000.0
  const L0 = mod360(280.46646 + T * (36000.76983 + T * 0.0003032));    // geometric mean longitude
  const M = 357.52911 + T * (35999.05029 - 0.0001537 * T);             // mean anomaly
  const e = 0.016708634 - T * (0.000042037 + 0.0000001267 * T);        // eccentricity of Earth's orbit
  const C = Math.sin(M * DEG) * (1.914602 - T * (0.004817 + 0.000014 * T)) +
            Math.sin(2 * M * DEG) * (0.019993 - 0.000101 * T) + Math.sin(3 * M * DEG) * 0.000289;
  const omega = 125.04 - 1934.136 * T;
  const lambda = L0 + C - 0.00569 - 0.00478 * Math.sin(omega * DEG);   // apparent longitude
  const eps0 = 23 + (26 + (21.448 - T * (46.815 + T * (0.00059 - T * 0.001813))) / 60) / 60;
  const eps = eps0 + 0.00256 * Math.cos(omega * DEG);                  // obliquity, corrected
  const declination = Math.asin(Math.sin(eps * DEG) * Math.sin(lambda * DEG)) / DEG;
  const rightAscension = mod360(Math.atan2(Math.cos(eps * DEG) * Math.sin(lambda * DEG), Math.cos(lambda * DEG)) / DEG);
  const y = Math.tan(eps * DEG / 2) ** 2;
  const l0 = L0 * DEG, m = M * DEG;
  const eot = 4 / DEG * (y * Math.sin(2 * l0) - 2 * e * Math.sin(m) + 4 * e * y * Math.sin(m) * Math.cos(2 * l0) -
                         0.5 * y * y * Math.sin(4 * l0) - 1.25 * e * e * Math.sin(2 * m));
  return { declination, rightAscension, equationOfTime: eot, longitude: mod360(lambda) };
}

/**
 * Atmospheric refraction (degrees) at a geometric elevation (degrees), for
 * the standard atmosphere: NOAA's approximation (Bennett's formula above 5°,
 * a fit near the horizon), 0 above 85°.
 */
export function refraction(elevation) {
  const el = elevation;
  if (el > 85) return 0;
  const te = Math.tan(el * DEG);
  let arcsec;
  if (el > 5) arcsec = 58.1 / te - 0.07 / te ** 3 + 0.000086 / te ** 5;
  else if (el > -0.575) arcsec = 1735 + el * (-518.2 + el * (103.4 + el * (-12.79 + el * 0.711)));
  else arcsec = -20.774 / te;
  return arcsec / 3600;
}

/**
 * The sun seen from (lon, lat) at a date (ms): `{azimuth, elevation,
 * zenith, hourAngle, declination, equationOfTime}`, degrees (equation of
 * time in minutes). `refract` (default true): elevation and zenith apparent,
 * with the standard atmosphere's refraction; false: geometric.
 */
export function sunPosition(ms, lon, lat, { refract = true } = {}) {
  const { declination, equationOfTime } = solarCoordinates(ms);
  const minutes = ((ms % MS_PER_DAY) + MS_PER_DAY) % MS_PER_DAY / 60000;   // UT minutes of the day
  const trueSolar = minutes + equationOfTime + 4 * lon;
  let hourAngle = trueSolar / 4 - 180;
  hourAngle = mod360(hourAngle + 180) - 180;                            // [-180, 180): 0 at solar noon
  const phi = lat * DEG, delta = declination * DEG, H = hourAngle * DEG;
  const cosZ = Math.sin(phi) * Math.sin(delta) + Math.cos(phi) * Math.cos(delta) * Math.cos(H);
  const geometric = 90 - Math.acos(Math.min(1, Math.max(-1, cosZ))) / DEG;
  // from the south, westward (Meeus 13.5), turned to from the north, eastward
  const azimuth = mod360(Math.atan2(Math.sin(H), Math.cos(H) * Math.sin(phi) - Math.tan(delta) * Math.cos(phi)) / DEG + 180);
  const elevation = refract ? geometric + refraction(geometric) : geometric;
  return { azimuth, elevation, zenith: 90 - elevation, hourAngle, declination, equationOfTime };
}

/**
 * Unit vector toward the sun in the local east-north-up frame, from its
 * azimuth and elevation (degrees): [east, north, up].
 */
export function sunVectorENU(azimuth, elevation) {
  const a = azimuth * DEG, e = elevation * DEG;
  return [Math.sin(a) * Math.cos(e), Math.cos(a) * Math.cos(e), Math.sin(e)];
}

/**
 * How much daylight there is at a sun elevation (degrees): 0 at night (the
 * sun more than 6° below the horizon: civil twilight's end), 1 by day (6°
 * up), smooth between. For dimming a sky and lights.
 */
export function daylight(elevation) {
  const x = Math.min(1, Math.max(0, (elevation + 6) / 12));
  return x * x * (3 - 2 * x);
}

/** A compass point for an azimuth (degrees): 'N', 'NNE', … (16 points). */
export function compassPoint(azimuth) {
  const P = ['N', 'NNE', 'NE', 'ENE', 'E', 'ESE', 'SE', 'SSE', 'S', 'SSW', 'SW', 'WSW', 'W', 'WNW', 'NW', 'NNW'];
  return P[Math.round(mod360(azimuth) / 22.5) % 16];
}
