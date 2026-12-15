import { test } from 'node:test';
import assert from 'node:assert/strict';
import { esc, shellLine, duration, area, bytes, renderRun, renderAbout } from '../js/info.js';

test('escaping and formatting', () => {
  assert.equal(esc(`<a href="x">'&'</a>`), '&lt;a href=&quot;x&quot;&gt;&#39;&amp;&#39;&lt;/a&gt;');
  assert.equal(esc(null), '');
  assert.equal(shellLine(['--dx', '25', '--output', 'out dir/r.h5', "it's"]),
               `--dx 25 --output 'out dir/r.h5' 'it'\\''s'`);
  assert.equal(shellLine(undefined), '');
  assert.equal(duration(45), '45 s');
  assert.equal(duration(750), '12 min 30 s');
  assert.equal(duration(3900), '1 h 05 min');
  assert.equal(duration(NaN), '–');
  assert.equal(area(25), '25.0 m²');
  assert.equal(area(2.5e6), '2.50 km²');
  assert.equal(bytes(512), '512 B');
  assert.equal(bytes(2048), '2.0 kB');
  assert.equal(bytes(-1), '–');
});

test('Run tab: the record, escaped; empty record', () => {
  assert.match(renderRun({}), /no run record/);
  const html = renderRun({
    label: 'r<1>.h5', started_utc: '2026-11-25T01:00:00Z', flooda5_version: '0.8.7', git_commit: '0123456789abcdef', git_dirty: true, git_diff_lines: 12,
    flow_model: 'standard', backend: 'cpu', precision: 'float64', threads: 8,
    argv: ['--mesh', 'a b.parquet', '--sim-duration', '600'],
    mesh: { n_cells: 12345, mesh_family: 'a5', dggs_level: 14, cell_area_mean_m2: 30, cell_area_min_m2: 28, cell_area_max_m2: 33 },
    frames: { n: 11, t_first: 0, t_last: 600 },
    inputs: [{ role: 'inflow hydrograph', original_path: '/x/q.csv', size: 2048, sha256: 'abcdef0123456789', embedded: true }],
    options: { manning_n: 0.035, dt_max: 'Inf', injection_points: [], dem: null },
    summary: { completed: true, n_steps: 1234, finished_utc: '2026-11-25T02:00:00Z' },
  });
  assert.match(html, /r&lt;1&gt;\.h5/);                     // escaped
  assert.ok(!html.includes('<1>'));
  assert.match(html, /0\.8\.7 · git 0123456789 \+ uncommitted changes \(12 diff lines\)/);
  assert.match(html, /cpu · float64 · 8 threads/);
  assert.match(html, /Started<\/dt><dd>2026-11-25T01:00:00Z<\/dd><dt>Finished<\/dt><dd>2026-11-25T02:00:00Z/);
  assert.match(html, /julia FloodModel\.jl --mesh &#39;a b\.parquet&#39; --sim-duration 600/);
  assert.match(html, /12,345|12 345|12 345/);
  assert.match(html, /30\.0 m² mean \(28\.0 m² – 33\.0 m²\)/);
  assert.match(html, /0 s – 10 min/);
  assert.match(html, /2\.0 kB · sha256 abcdef012345… · embedded/);
  assert.match(html, /Options \(2\)/);
  // collapsible sections (fold.js): Run and Command line open, the rest closed; the copy button outside the summary
  assert.match(html, /<details class="fold" data-fold="run\.run" open><summary><h3>Run<\/h3>/);
  assert.match(html, /<details class="fold" data-fold="run\.argv" open><summary><h3>Command line<\/h3><\/summary><div class="copy-row"><button/);
  assert.match(html, /<details class="fold" data-fold="run\.mesh"><summary>/);
  assert.match(html, /<details class="fold" data-fold="run\.options"><summary><h3>Options \(2\)<\/h3>/);                       // empty list and null left out
  assert.match(html, /manning_n<\/dt><dd>0\.035/);
  assert.match(html, /n_steps<\/dt><dd>1234/);
  assert.ok(!html.includes('Statistics over the run'));
  // the model's statistics (0.8.13)
  const h2 = renderRun({ label: 'x', statistics: { cadence: 'step', interval_s: 0, flood_depth: 0.05, n_states: 12345 } });
  assert.match(h2, /by the model, every time step \((12,345|12 345|12 345) states\)/);
  assert.match(h2, /depth ≥ 0\.05 m/);
  assert.match(renderRun({ label: 'x', statistics: { cadence: 'interval', interval_s: 30, flood_depth: 0.1, n_states: 5 } }), /every 30 s/);
});

test('About tab: variables in order, notes, topics', () => {
  const docs = {
    variables: {
      velocity: { label: 'Speed', unit: 'm/s', definition: 'Magnitude.', notes: ['Zero below 1 cm.'] },
      water_depth: { label: 'Water depth', unit: 'm', definition: 'Depth <above> datum.', viewer: 'Not drawn when dry.' },
      zeta: { label: 'Zeta', definition: 'Last.' },
    },
    topics: { colour_range: { title: 'Colour range', text: '2nd to 98th percentiles.' } },
  };
  const html = renderAbout(docs, { engine: 'CesiumJS 1.147' });
  assert.ok(html.indexOf('Water depth') < html.indexOf('Speed') && html.indexOf('Speed') < html.indexOf('Zeta'));
  assert.match(html, /Depth &lt;above&gt; datum\./);
  assert.match(html, /<li>Not drawn when dry\.<\/li>/);
  assert.match(html, /<details class="fold" data-fold="about\.colour_range"><summary><h3>Colour range<\/h3><\/summary><p>2nd to 98th percentiles\.<\/p><\/details>/);
  assert.match(html, /<summary><h3>Variables \(3\)<\/h3><\/summary>/);             // (collapsible, closed)
  assert.match(html, /FloodA5 globe viewer · CesiumJS 1\.147/);
  assert.match(renderAbout(null), /No descriptions/);
});

test('renderRun: the simulation start (--start-time) and the frames\' dates', () => {
  const rec = { label: 'x', start_time: '2005-01-07T00:00:00Z', frames: { n: 3, t_first: 0, t_last: 7200 } };
  assert.match(renderRun(rec), /Simulation start<\/dt><dd>2005-01-07T00:00:00Z \(--start-time\)/);
  assert.match(renderRun({ label: 'x' }), /Simulation start<\/dt><dd>not set \(--start-time\)/);
  const at = t => `D${t}`;
  const h = renderRun(rec, { start: '2005-01-07 00:00:00 GMT', utc: '2005-01-07 00:00:00 UTC', source: 'run', at });
  assert.match(h, /Simulation start<\/dt><dd>2005-01-07 00:00:00 GMT \(2005-01-07 00:00:00 UTC\)/);
  assert.match(h, /Dates<\/dt><dd>D0 – D7200/);
  const b = renderRun({ label: 'x', frames: rec.frames },
                      { start: '2005-01-08 00:00:00 UTC', utc: '2005-01-08 00:00:00 UTC', source: 'browser', at });
  assert.match(b, /2005-01-08 00:00:00 UTC, set in this browser; the run: none/);
  const n = renderRun({ label: 'x', frames: rec.frames }, { start: null, utc: null, source: 'none', at: () => null });
  assert.doesNotMatch(n, /Dates<\/dt>/);
});
