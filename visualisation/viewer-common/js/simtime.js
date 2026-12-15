// simtime.js — the simulation's calendar (GlobeViewer plan B2): the start
// date and time of a run (`--start-time`, the output's /run attribute
// start_time, always UTC) and the dates of its simulation times, shown in
// UTC or in a time zone. Pure (no DOM): app.js keeps the settings.
//
// Dates are milliseconds since 1970-01-01T00:00Z. A zone is an IANA name
// ('Europe/London'), shown through Intl.DateTimeFormat (daylight saving
// included), or a fixed offset from UTC in minutes (the fallback without a
// zone lookup: the offset of the run's longitude, 15° an hour).

const ISO_RE = /^\s*(\d{4})-(\d{2})-(\d{2})(?:[T ](\d{2}):(\d{2})(?::(\d{2})(?:[.,](\d{1,9}))?)?\s*(Z|z|UTC|[+-]\d{2}(?::?\d{2})?)?)?\s*$/;

const daysIn = (y, m) => new Date(Date.UTC(y, m, 0)).getUTCDate();      // m: 1–12
const p2 = n => String(n).padStart(2, '0');

/**
 * A start time (ISO 8601) → ms (UTC), or null if it is not one. As the
 * model's `--start-time` (FO.parse_start_time): a date and time with its zone
 * (Z, UTC, ±hh:mm, ±hhmm, ±hh) or a date alone (midnight UTC); seconds and
 * their fraction optional. `assumeUtc`: a time without a zone is UTC (the
 * viewer's own inputs, labelled UTC); otherwise it is refused (null).
 */
export function parseStartTime(s, { assumeUtc = false } = {}) {
  if (typeof s !== 'string') return null;
  const m = ISO_RE.exec(s);
  if (!m) return null;
  const [y, mo, d] = [+m[1], +m[2], +m[3]];
  const hh = m[4] === undefined ? 0 : +m[4], mi = m[5] === undefined ? 0 : +m[5], ss = m[6] === undefined ? 0 : +m[6];
  const ms = m[7] === undefined ? 0 : Math.round(Number(`0.${m[7]}`) * 1000);
  if (m[4] !== undefined && m[8] === undefined && !assumeUtc) return null;
  if (!(mo >= 1 && mo <= 12 && d >= 1 && d <= daysIn(y, mo) && hh <= 23 && mi <= 59 && ss <= 59)) return null;
  let off = 0;
  const z = m[8];
  if (z !== undefined && !['Z', 'UTC'].includes(z.toUpperCase())) {
    const digits = z.slice(1).replace(':', '');
    const oh = +digits.slice(0, 2), om = digits.length >= 4 ? +digits.slice(2, 4) : 0;
    if (oh > 14 || om > 59) return null;
    off = (z[0] === '-' ? -1 : 1) * (60 * oh + om);
  }
  const t = Date.UTC(y, mo - 1, d, hh, mi, ss) + ms - off * 60000;
  // (Date.UTC maps years 0–99 to 1900–1999)
  return y < 100 ? null : t;
}

/** The model's stored form (FO.format_start_time): 'yyyy-mm-ddTHH:MM:SS[.sss]Z'. */
export function isoUtc(ms) {
  const d = new Date(ms), f = d.getUTCMilliseconds();
  return `${d.getUTCFullYear()}-${p2(d.getUTCMonth() + 1)}-${p2(d.getUTCDate())}T${p2(d.getUTCHours())}:` +
         `${p2(d.getUTCMinutes())}:${p2(d.getUTCSeconds())}${f ? `.${String(f).padStart(3, '0')}` : ''}Z`;
}

/** The value of an <input type="datetime-local"> for a date, in UTC: 'yyyy-mm-ddTHH:MM', ':SS' added when not 0. */
export function inputValueUtc(ms) {
  const v = isoUtc(Math.round(ms / 1000) * 1000).slice(0, 19);
  return v.endsWith(':00') ? v.slice(0, 16) : v;
}

/** The offset (minutes) of the "longitude zone" at lon: 15° an hour, nautical time. */
export function longitudeOffset(lon) { return 60 * Math.round(lon / 15) || 0; }

/** '+01:00', '−05:30', '±00:00' style label of an offset in minutes ('UTC+1', …: `short`). */
export function offsetLabel(min, { short = false } = {}) {
  const sign = min < 0 ? '−' : '+', a = Math.abs(min), h = Math.floor(a / 60), m = a % 60;
  if (short) return `UTC${min === 0 ? '' : `${sign}${h}${m ? `:${p2(m)}` : ''}`}`;
  return `${sign}${p2(h)}:${p2(m)}`;
}

/**
 * Date and time of `ms` as 'yyyy-mm-dd HH:MM[:SS] ZONE' in `zone`: 'UTC'
 * (default), an IANA name, or {offset: minutes, label}. `seconds`: show them.
 */
export function formatDate(ms, zone = 'UTC', { seconds = false } = {}) {
  if (!Number.isFinite(ms)) return '–';
  const tail = s => (seconds ? s : '');
  if (zone === 'UTC' || zone == null) {
    const d = new Date(ms);
    return `${d.getUTCFullYear()}-${p2(d.getUTCMonth() + 1)}-${p2(d.getUTCDate())} ${p2(d.getUTCHours())}:` +
           `${p2(d.getUTCMinutes())}${tail(`:${p2(d.getUTCSeconds())}`)} UTC`;
  }
  if (typeof zone === 'object') {
    const d = new Date(ms + zone.offset * 60000);
    return `${d.getUTCFullYear()}-${p2(d.getUTCMonth() + 1)}-${p2(d.getUTCDate())} ${p2(d.getUTCHours())}:` +
           `${p2(d.getUTCMinutes())}${tail(`:${p2(d.getUTCSeconds())}`)} ${zone.label ?? offsetLabel(zone.offset, { short: true })}`;
  }
  const parts = Object.fromEntries(zoneFormatter(zone).formatToParts(new Date(ms)).map(p => [p.type, p.value]));
  const hour = parts.hour === '24' ? '00' : parts.hour;
  const name = parts.timeZoneName === 'GMT+0' ? 'GMT' : parts.timeZoneName;   // (Chromium's name for GMT itself)
  return `${parts.year}-${parts.month}-${parts.day} ${hour}:${parts.minute}${tail(`:${parts.second}`)} ${name}`;
}

const FORMATTERS = new Map();
function zoneFormatter(zone) {
  let f = FORMATTERS.get(zone);
  if (!f) {
    f = new Intl.DateTimeFormat('en-GB', { timeZone: zone, year: 'numeric', month: '2-digit', day: '2-digit',
                                           hour: '2-digit', minute: '2-digit', second: '2-digit', hourCycle: 'h23',
                                           timeZoneName: 'short' });
    FORMATTERS.set(zone, f);
  }
  return f;
}

/** Whether `zone` is an IANA time zone this browser knows. */
export function validZone(zone) {
  try { zoneFormatter(zone); return true; } catch { return false; }
}

/** The date of simulation time t (s) for a start (ms): null without a start. */
export function dateAt(start, t) { return Number.isFinite(start) && Number.isFinite(t) ? start + t * 1000 : null; }
