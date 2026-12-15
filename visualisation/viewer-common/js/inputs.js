// inputs.js — the run's resolved inputs (/api/inputs: FloodA5Output.inputs_json,
// docs/DATA_FORMATS.md §2 "/inputs", §6): point sources, rainfall, the
// boundary sides and the volumes applied per frame, as the viewer draws and
// plots them. Pure (no DOM except markerCanvas): test/inputs.test.js.
// The box, the map overlays and the plots: inputsctl.js.

/** The point sources' symbols, one per kind: colour and shape (identity is never colour alone). */
export const KIND_STYLES = {
  inflow: { label: 'Inflow', plural: 'inflows', color: '#36d399', shape: 'triangle' },
  injection: { label: 'Injection', plural: 'injections', color: '#f5a524', shape: 'square' },
  rain_point: { label: 'Rain point', plural: 'rain points', color: '#5aa9ff', shape: 'circle' },
};
const OTHER_KIND = { label: 'Source', plural: 'other sources', color: '#d9d9d9', shape: 'diamond' };
export const kindStyle = k => KIND_STYLES[k] || { ...OTHER_KIND, label: k || OTHER_KIND.label };

/**
 * Boundary sides by type (code = index): `inflow` is a side a `.bci` edge
 * inflow enters through (stored `closed`, with its source).
 */
export const SIDE_TYPES = ['closed', 'open', 'critical', 'inflow', 'other'];
export const SIDE_STYLES = {
  closed: { label: 'Closed', color: '#8d99a3' },
  open: { label: 'Open (free outflow)', color: '#3fb6ff' },
  critical: { label: 'Critical', color: '#ff7a45' },
  inflow: { label: 'Edge inflow', color: KIND_STYLES.inflow.color },
  other: { label: 'Other', color: '#d55181' },
};

/** Sides drawn by default up to this many (more: off until asked for; large meshes have long outlines). */
export const BOUNDARY_AUTO_MAX = 20000;

/** The plots of the inputs (the plot panel's *Inputs* variables). */
export const INPUT_PLOTS = {
  input_q: { label: 'Source discharge', unit: 'm³/s' },
  input_rain: { label: 'Rainfall rate (domain mean)', unit: 'mm/h' },
  input_volume: { label: 'Volume, cumulative', unit: 'm³' },
};
export const isInputPlot = name => Object.prototype.hasOwnProperty.call(INPUT_PLOTS, name);

const num = x => (x === null || x === undefined ? NaN : Number(x));
const arr = (g, k) => (g && Array.isArray(g[k]) ? g[k] : []);

/** Whether the answer holds inputs at all (a server without /api/inputs, a format-1 file: no). */
export const hasInputs = inp => !!(inp && inp.available && (inp.sources || inp.rainfall || inp.boundaries));

/**
 * The point sources: [{index, kind, origin, label, cell, cellId, lon, lat,
 * width, interp, t, q, recordedKind}] (cell −1: none; lon/lat NaN when unknown).
 * `kind` is what the source is to a user: a `.bci` entry (origin bci-point or
 * bci-edge) is an inflow whatever the model applies it as (/inputs records
 * QFIX/QVAR edge rows as injections); `recordedKind` is the record's.
 */
export const displayKind = (kind, origin) => (/^bci-/.test(origin) ? 'inflow' : kind);
export function sourceList(inp) {
  const s = inp?.sources;
  if (!s) return [];
  const kind = arr(s, 'kind'), offs = arr(s, 'series_offsets'), st = arr(s, 'series_t'), sq = arr(s, 'series_q');
  return kind.map((k, i) => {
    const a = offs.length > i + 1 ? num(offs[i]) : 0, b = offs.length > i + 1 ? num(offs[i + 1]) : 0;
    return {
      index: i, kind: displayKind(String(k), String(arr(s, 'origin')[i] ?? '')), recordedKind: String(k),
      origin: String(arr(s, 'origin')[i] ?? ''), label: String(arr(s, 'label')[i] ?? ''),
      cell: Number.isFinite(num(arr(s, 'cell')[i])) ? num(arr(s, 'cell')[i]) : -1,
      cellId: String(arr(s, 'cell_id')[i] ?? ''), lon: num(arr(s, 'lon')[i]), lat: num(arr(s, 'lat')[i]),
      width: num(arr(s, 'width_m')[i]), interp: String(arr(s, 'interp')[i] ?? 'linear'),
      t: st.slice(a, b).map(num), q: sq.slice(a, b).map(num),
    };
  });
}

/** Sources by kind: {inflow: 2, …} in KIND_STYLES order, then others. */
export function kindCounts(sources) {
  const c = {};
  for (const k of Object.keys(KIND_STYLES)) c[k] = 0;
  for (const s of sources) c[s.kind] = (c[s.kind] || 0) + 1;
  for (const k of Object.keys(c)) if (!c[k]) delete c[k];
  return c;
}

/** The code (SIDE_TYPES index) of a side of `type`, with its edge inflow `source` (≥ 0) or none. */
export function sideCode(type, source) {
  if (Number.isFinite(source) && source >= 0) return 3;
  const k = SIDE_TYPES.indexOf(type);
  return k >= 0 && k < 3 ? k : 4;
}

/**
 * The boundary sides as segments: {n, lonA, latA, lonB, latB (Float64Array),
 * code (Uint8Array: SIDE_TYPES), cell, source (Int32Array), width, counts
 * {closed, open, critical, inflow, other}}; sides without both end points dropped.
 */
export function boundarySegments(inp) {
  const b = inp?.boundaries;
  const cells = arr(b, 'cell'), m = cells.length;
  const out = { n: 0, lonA: new Float64Array(m), latA: new Float64Array(m), lonB: new Float64Array(m),
                latB: new Float64Array(m), code: new Uint8Array(m), cell: new Int32Array(m), source: new Int32Array(m),
                width: new Float64Array(m), counts: Object.fromEntries(SIDE_TYPES.map(t => [t, 0])) };
  const type = arr(b, 'type'), src = arr(b, 'source'), w = arr(b, 'width_m');
  const la = arr(b, 'lon_a'), pa = arr(b, 'lat_a'), lb = arr(b, 'lon_b'), pb = arr(b, 'lat_b');
  for (let i = 0; i < m; i++) {
    const x0 = num(la[i]), y0 = num(pa[i]), x1 = num(lb[i]), y1 = num(pb[i]);
    if (![x0, y0, x1, y1].every(Number.isFinite)) continue;
    const s = Number.isFinite(num(src[i])) ? num(src[i]) : -1, k = out.n++;
    out.lonA[k] = x0; out.latA[k] = y0; out.lonB[k] = x1; out.latB[k] = y1;
    out.code[k] = sideCode(String(type[i] ?? ''), s);
    out.cell[k] = Number.isFinite(num(cells[i])) ? num(cells[i]) : -1;
    out.source[k] = s; out.width[k] = num(w[i]);
    out.counts[SIDE_TYPES[out.code[k]]]++;
  }
  return out;
}

/**
 * The value of a series at time x: `linear` (between the knots, the end
 * values held), `step` (value k over [t_k, t_k+1), 0 before the first, the
 * last held) or `constant` (the first value). NaN without knots.
 */
export function seriesAt(t, y, interp, x) {
  const n = Math.min(t.length, y.length);
  if (!n) return NaN;
  if (interp === 'constant' || n === 1 && interp !== 'step') return y[0];
  if (interp === 'step') {
    if (x < t[0]) return 0;
    let k = 0;
    while (k + 1 < n && t[k + 1] <= x) k++;
    return y[k];
  }
  if (x <= t[0]) return y[0];
  if (x >= t[n - 1]) return y[n - 1];
  let k = 0;
  while (k + 1 < n && t[k + 1] <= x) k++;
  const w = (x - t[k]) / (t[k + 1] - t[k]);
  return w > 0 ? y[k] + w * (y[k + 1] - y[k]) : y[k];
}

/**
 * The series over [t0, t1] as the points of a polyline (Chart.js draws it
 * as is): `linear` its knots inside plus the ends, `step` a staircase,
 * `constant` a flat line. {t: [], y: []}; empty without knots.
 */
export function seriesCurve(t, y, interp, t0, t1) {
  const n = Math.min(t.length, y.length);
  if (!n || !(t1 >= t0)) return { t: [], y: [] };
  const T = [t0], Y = [seriesAt(t, y, interp, t0)];
  if (interp === 'step') {
    for (let k = 0; k < n; k++) {
      if (!(t[k] > t0 && t[k] <= t1)) continue;
      T.push(t[k], t[k]); Y.push(Y[Y.length - 1], y[k]);
    }
  } else if (interp !== 'constant' && n > 1) {
    for (let k = 0; k < n; k++) if (t[k] > t0 && t[k] < t1) { T.push(t[k]); Y.push(y[k]); }
  }
  if (t1 > T[T.length - 1] || T.length === 1) { T.push(t1); Y.push(seriesAt(t, y, interp, t1)); }
  return { t: T, y: Y };
}

/** ∫ y dt of a polyline (trapezoids: exact for the curves above). */
export function curveIntegral(c) {
  let s = 0;
  for (let k = 1; k < c.t.length; k++) s += 0.5 * (c.y[k] + c.y[k - 1]) * (c.t[k] - c.t[k - 1]);
  return s;
}

/** Add `c` to every value of a curve (null stays null). */
const shift = (c, d) => ({ t: c.t, y: c.y.map(v => (Number.isFinite(v) ? v + d : v)) });

/**
 * The rain rate over [t0, t1] (m/s, the domain mean): the series or grid
 * means plus the `--rainfall` rate that adds to them; the constant rate
 * alone; null without rain (kind `none`, or no values: a derived record).
 */
export function rainCurve(inp, t0, t1) {
  const r = inp?.rainfall;
  if (!r) return null;
  const a = r.attrs || {}, kind = a.kind || 'none';
  const t = arr(r, 't').map(num), y = arr(r, 'rate_m_s').map(num);
  const c0 = Number.isFinite(num(a.constant_rate_m_s)) ? num(a.constant_rate_m_s) : 0;
  if (kind === 'series' || kind === 'grid') {
    if (!t.length) return c0 > 0 ? seriesCurve([0], [c0], 'constant', t0, t1) : null;
    return shift(seriesCurve(t, y, a.interp || 'linear', t0, t1), c0);
  }
  if (!t.length) return c0 > 0 ? seriesCurve([0], [c0], 'constant', t0, t1) : null;
  return seriesCurve(t, y, 'constant', t0, t1);
}

/**
 * Cumulative volumes from `applied` (m³): {t, rain, sources, boundary,
 * domain, other, clamp, balance} — each the total before the first row plus
 * the rows so far, a first point at `t_before` when it is earlier than the
 * first row; `balance` = water at the start + rain + sources + other −
 * boundary out + clamp (on the domain line when the books balance). null
 * without rows.
 */
export function cumulativeVolumes(inp) {
  const ap = inp?.applied;
  const t = arr(ap, 't').map(num), n = t.length;
  if (!n) return null;
  const a = ap.attrs || {}, z = x => (Number.isFinite(num(x)) ? num(x) : 0);
  const rows = arr(ap, 'sources_m3');
  const srcBefore = arr(ap, 'sources_before_m3').reduce((s, x) => s + z(x), 0);
  const before = { rain: z(a.rain_before_m3), sources: srcBefore, boundary: z(a.boundary_out_before_m3),
                   other: z(a.other_before_m3), clamp: z(a.clamp_before_m3) };
  const d0 = num(a.domain_before_m3);
  const out = { t: [], rain: [], sources: [], boundary: [], domain: [], other: [], clamp: [], balance: [] };
  const push = (tt, c, d) => {
    out.t.push(tt);
    for (const k of ['rain', 'sources', 'boundary', 'other', 'clamp']) out[k].push(c[k]);
    out.domain.push(Number.isFinite(d) ? d : null);
    out.balance.push(Number.isFinite(d0) ? d0 + c.rain + c.sources + c.other - c.boundary + c.clamp : null);
  };
  const tb = num(a.t_before);
  const c = { ...before };
  if (Number.isFinite(tb) && tb < t[0]) push(tb, c, d0);
  const col = k => arr(ap, k).map(num);
  const rain = col('rain_m3'), bnd = col('boundary_out_m3'), oth = col('other_m3'), clp = col('clamp_m3'), dom = col('domain_m3');
  for (let k = 0; k < n; k++) {
    c.rain += z(rain[k]); c.boundary += z(bnd[k]); c.other += z(oth[k]); c.clamp += z(clp[k]);
    c.sources += (Array.isArray(rows[k]) ? rows[k] : []).reduce((s, x) => s + z(x), 0);
    push(t[k], c, dom[k]);
  }
  return out;
}

/** The volume lines to plot: [{key, label, values}] (other and clamp only when not all zero). */
export function volumeLines(v) {
  if (!v) return [];
  const any = a => a.some(x => x !== 0 && x !== null);
  const L = [['rain', 'Rain'], ['sources', 'Sources'], ['boundary', 'Out through the boundary'],
             ['other', 'Other sources'], ['clamp', 'Clamp (SWE)'], ['domain', 'In the domain'],
             ['balance', 'Start + in − out']];
  return L.filter(([k]) => !['other', 'clamp'].includes(k) || any(v[k]))
    .filter(([k]) => k !== 'balance' || v.balance.some(x => x !== null))
    .map(([key, label]) => ({ key, label, values: v[key] }));
}

/** m³ in a short form: "1 234 m³", "1.23e6 m³". */
export function fmtVolume(x) {
  if (!Number.isFinite(x)) return '–';
  const a = Math.abs(x);
  if (a >= 1e7) return `${x.toExponential(2)} m³`;
  return `${(a >= 100 ? Math.round(x) : +x.toPrecision(3)).toLocaleString('en-GB')} m³`;
}

/** The rain's total over [t0, t1] (m³ and mm): from `applied` when the run has it, else the hyetograph's integral. */
export function rainTotal(inp, t0, t1) {
  const v = cumulativeVolumes(inp);
  const area = num(inp?.rainfall?.attrs?.area_m2);
  if (v) {
    const m3 = v.rain[v.rain.length - 1];
    return { m3, mm: area > 0 ? (m3 / area) * 1000 : NaN, from: 'applied' };
  }
  const c = rainCurve(inp, t0, t1);
  if (!c) return null;
  const depth = curveIntegral(c);              // m
  return { m3: area > 0 ? depth * area : NaN, mm: depth * 1000, from: 'series' };
}

const plural = (n, one, many) => `${n.toLocaleString('en-GB')} ${n === 1 ? one : many}`;

/**
 * The Run tab's summary: [[label, text]] — sources by kind, the rain (kind,
 * interpolation, total), the boundary sides (open, critical, closed, edge
 * inflows), and a derived record's note. [] without inputs.
 */
export function inputsSummary(inp, { t0 = 0, t1 = NaN } = {}) {
  if (!hasInputs(inp)) return [];
  const rows = [];
  const src = sourceList(inp);
  if (inp.sources) {
    const c = kindCounts(src);
    const parts = Object.entries(c).map(([k, n]) => plural(n, kindStyle(k).label.toLowerCase(), kindStyle(k).plural));
    rows.push(['Point sources', src.length ? `${src.length.toLocaleString('en-GB')} (${parts.join(', ')})` : 'none']);
  }
  const r = inp.rainfall;
  if (r) {
    const a = r.attrs || {}, kind = a.kind || 'none';
    let txt = kind === 'none' ? 'none' : kind === 'constant' ? `uniform, ${+(num(a.constant_rate_m_s) * 3.6e6).toPrecision(4)} mm/h`
      : `${kind === 'grid' ? 'a grid' : 'a series'}${a.interp ? ` (${a.interp})` : ''}${a.path ? `: ${String(a.path).split(/[\\/]/).pop()}` : ''}`;
    if (kind !== 'none') {
      const tot = rainTotal(inp, t0, Number.isFinite(t1) ? t1 : t0);
      if (tot && Number.isFinite(tot.m3)) txt += `; ${+tot.mm.toPrecision(4)} mm, ${fmtVolume(tot.m3)} ${tot.from === 'applied' ? 'applied' : 'over the run'}`;
    }
    rows.push(['Rainfall', txt]);
  }
  if (inp.boundaries) {
    const s = boundarySegments(inp), c = s.counts;
    const parts = [['open', c.open], ['critical', c.critical], ['closed', c.closed], ['with an edge inflow', c.inflow], ['other', c.other]]
      .filter(([, n]) => n).map(([k, n]) => `${n.toLocaleString('en-GB')} ${k}`);
    rows.push(['Boundary sides', s.n ? `${s.n.toLocaleString('en-GB')} (${parts.join(', ')})` : 'none']);
  }
  if (inp.derived) rows.push(['Record', 'derived from the run\'s options (a file written before /inputs)']);
  return rows;
}

/** Squared distance from (x, y) to the segment a–b (screen pixels). */
export function segmentDist2(x, y, ax, ay, bx, by) {
  const dx = bx - ax, dy = by - ay, l2 = dx * dx + dy * dy;
  let u = l2 > 0 ? ((x - ax) * dx + (y - ay) * dy) / l2 : 0;
  u = Math.max(0, Math.min(1, u));
  const px = ax + u * dx - x, py = ay + u * dy - y;
  return px * px + py * py;
}

/**
 * A marker's symbol drawn on a canvas (size × size CSS pixels at `dpr`):
 * the kind's shape and colour with a dark outline and a light rim, legible
 * on light and dark basemaps. Browser only.
 */
export function markerCanvas(kind, size = 18, dpr = 1) {
  const st = kindStyle(kind), px = Math.round(size * dpr);
  const c = document.createElement('canvas');
  c.width = c.height = px;
  const g = c.getContext('2d');
  g.scale(dpr, dpr);
  const m = size / 2, r = size / 2 - 2.5;
  g.beginPath();
  if (st.shape === 'triangle') {          // pointing down: water entering here
    g.moveTo(m - r, m - r * 0.75); g.lineTo(m + r, m - r * 0.75); g.lineTo(m, m + r); g.closePath();
  } else if (st.shape === 'square') {
    g.rect(m - r * 0.8, m - r * 0.8, r * 1.6, r * 1.6);
  } else if (st.shape === 'diamond') {
    g.moveTo(m, m - r); g.lineTo(m + r, m); g.lineTo(m, m + r); g.lineTo(m - r, m); g.closePath();
  } else {
    g.arc(m, m, r * 0.85, 0, 2 * Math.PI);
  }
  g.fillStyle = st.color; g.fill();
  g.lineJoin = 'round';
  g.lineWidth = 2.5; g.strokeStyle = 'rgba(8,12,16,.9)'; g.stroke();
  g.lineWidth = 1; g.strokeStyle = 'rgba(255,255,255,.85)'; g.stroke();
  return c;
}
