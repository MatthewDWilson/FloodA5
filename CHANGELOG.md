# Changelog

All notable changes to FloodA5 are recorded here. Format loosely follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/). Versioning follows
[Semantic Versioning](https://semver.org) — see `VERSIONING.md` for the
project's specific policy and the reasoning behind starting at 0.1.0.

## Historical development (pre-0.1.0)

FloodA5 was developed over many sessions before formal versioning began.
This is a brief prose summary of that trajectory, not a version-by-version
log — no version numbers are retrofitted to this period (see
`VERSIONING.md`). Full detail is retained in the project's internal
development history.

Development proceeded roughly through these phases: core A5 mesh
generation and the Bates (2010) inertial flow solver on a flat/synthetic
domain; sub-grid sampling (SGS) using hypsometric volume curves derived
from LiDAR, added to resolve sub-cell channel features the standard
solver's cell-mean elevation cannot see; a stability investigation
(prompted by checkerboard oscillation observed on the Carlisle domain)
that identified and fixed an inconsistent momentum-storage pattern and
added Froude/volume flux limiters, informed by a line-by-line comparison
against LISFLOOD-FP and CAESAR-Lisflood reference implementations; an
alternative hydraulic-radius (R-A) flux formulation for SGS edges; dynamic
fluvial inflows and open/closed boundary conditions with LISFLOOD-FP
`.bci`/`.bdy` format support; and — the most extensive single line of
work — a multi-session investigation into a systematic directional flow
bias on the A5 pentagonal mesh, producing three independent, opt-in
correction candidates (a WLSQ gradient correction, a face-local "diamond"
reconstruction, and a cell-vector momentum representation), none of which
fully resolves the bias on its own.

## [Unreleased]

The divergence guard (audit work package B, agent-hub #37). A run that stays
finite and within the limits is bit for bit what it was: the determinism
fingerprints at 1 and 4 threads (with new whole-run lines through
`run_simulation!`, `run_<model>_<order>`) and `test_divergence_guard.jl`'s 36
`RUNPRINT` lines (every flow model on CPU threads and the device path,
Float64 and Float32, sources `mid` and `pre`) are identical before and after.

### Changed

- ⚠ **A volume that is not finite stops the run.** Until now a NaN or
  infinite volume only put a ⚠ on the progress lines: the time step skips
  such cells (`_cfl_dt_local`), so the run went on to `--sim-duration`,
  wrote frames of NaN and finished with exit status 0. Now the volumes are
  tested at the end of every step, on every backend (`_all_finite`: one
  vectorised pass on the host, one reduction on a device; it only reads),
  and the first step that ends with one stops the run with a
  `DivergenceError` naming the step, the time, Δt and the first such cell
  (index, id, centre, its number in the output file) and how many there
  are. Before it stops, the run writes
  - a **frame** of that state, the output's last (kept out of
    `/statistics`, which hold the states before it), and a `/summary` with
    `completed` false, `stopped`, `stop_step`, `stop_t`, `stop_cell`,
    `stop_cell_id`, `stop_checkpoint`, … — the case runner counts such a run
    as failed;
  - a **checkpoint** of it, kind `stop`: `<stem>_stop.ckpt.h5` beside the
    output (the stem of `--checkpoint-path` when given), also in a run
    without checkpoint flags (the mesh file is hashed only then; no output
    and no checkpoint path: none). It records `stop_reason`,
    `stop_message`, `stop_cell`; `--restart` refuses it (the state is kept
    for inspection).

  From the command line the message is printed without a stack trace and
  the exit status is 1. USER_GUIDE §4.6b, DATA_FORMATS §2 `/summary`, §2b;
  `test/test_divergence_guard.jl` G0, G1.

### Added

- **`--dt-min S`** (default 0, off): a step chosen (CFL, `--dt-source`,
  `--dt-floor`) shorter than S seconds stops the run *before* the step, the
  same way (`stopped = dt_min`). The state is the previous step's, finite,
  so this stop checkpoint can be continued: `--restart X_stop.ckpt.h5
  --dt-min 0` ends bit for bit where the run without `--dt-min` ends. The
  last step, shortened to end at `--sim-duration`, is exempt; at most
  `--dt-max`. Restart class `:free`. `test_divergence_guard.jl` G2.
- **`--swe-max-substeps N`** (`swe`; default 1000): a step that needs more
  than N sub-steps stops the run part-way through it (`SWESubstepLimit` from
  `_swe_advance!`, `stopped = swe_substeps`; the checkpoint is for
  inspection). The log now ends an SWE run with its largest sub-step count.
  Under `--source-order mid` (the default since 0.29.0) the first sub-step
  is always the whole step (its CFL limit is the run loop's Δt, and the dose
  enters after it): every step of the standard tier's SWE runs took 1
  sub-step. Sub-steps arise under `pre`, where a source's dose is in its
  cell before the faces see it. Restart class `:free`.
  `test_divergence_guard.jl` G3.

## [0.29.0] — 2026-12-25

Sources enter in the middle of the step (MINOR: default results change;
audit work package S, agent-hub #43). Every run with rain or point sources
moves; the old order is a flag away, and `--rerun` / `--restart` of an older
output keep it.

### Changed
- ⚠ **`--source-order mid|pre|post`, default `mid` for every flow model**
  (Matthew's decision, agent-hub #43; HYDRAULICS §11.3, LEGACY §H11.3). Rain
  and point sources now enter after the face fluxes are computed and before
  the positivity limit and the volume update: the faces' discharges come from
  the levels at the start of the step, and the limit sees the step's dose in
  the cell. It is LISFLOOD-FP 8.3's order (`UpdateH` adds point sources after
  the flows, before the volume check). Before, standard flow and SWE added
  them before the face fluxes (`pre`) and SGS after the flux update (`post`).
  Under `pre` a strong point source's cell was empty in every frame: the
  faces saw the whole dose Q·Δt/A, drove it out with overshooting momentum,
  and the positivity limit drained the cell, every step (300 m³/s into a 5 m
  cell of `channel_constriction`: 0.000 m against 2.99 m around it; `mid`
  3.29 m, the Froude-limit head, ±0.31 m). Over shallow water the `mid` cell
  still swings (60 m³/s into a 10 m cell with 0.4 m around it: 0–1.2 m from
  frame to frame); `--source-spread` / `--source-area` remove that. SGS
  levels are within 1 mm of `post`. SWE: the step's dose enters over its
  sub-steps, each taking the share of its length (`step_swe!` `dose`;
  `post` is still refused for SWE). On the registry cases with point sources
  (point_spread, ea_test4, the mesh families) the anisotropy metrics move by
  ≤ 3 % and gauge maxima by < 0.1 %. Mass balance is unchanged in every
  order. All backends (CPU, `ka_cpu`, GPU; `_std_step!` / `_sgs_step!`
  `sources`, `_device_sources!` `V`).
- `--rerun` and `--restart` pin the recorded `--source-order`, `--dt-floor`
  and `--dt-source` of the output or checkpoint (`FO._argv_pin_defaults!`;
  files without them: `pre`, `legacy`, `off`), so every older run is
  reproduced under the new defaults.

### Added
- `test/test_source_order.jl` (O1–O4: the strong-source cell, mass balance
  per flow model, the defaults, the pinning); `mid` in test_backend K1/K2/K5
  and test_sgs_general S10.
- ⚠ `point_spread_smoke` (the CI case) re-recorded on W39X: A4 0.20154 → 0.20265;
  old values in `cases/expected/v0.28.1/`. The other cases are re-recorded
  after this release.

## [0.28.1] — 2026-12-24

### Added

- Point sources' footprints (WP S, agent-hub #43): `--source-spread N`
  shares every point source (`--injection-point`, `--inflow-point`, a `.bci`
  `P` entry) over the N cells nearest its point, in proportion to their
  areas (inert cells left out); `--source-area LABEL=GEOJSON` gives one
  source the cells whose centres lie inside a polygon (a file or the GeoJSON
  text). The log warns when a source needs more than 1 m of depth at the
  Froude limit to pass its peak through the faces around its cells
  (`boundaryinputs/source_footprint.jl`). The sources appear once per cell in
  `/inputs`; both flags are in the restart group of the point sources and
  are classed `:scenario`. Default 1 cell: results unchanged.
  `test/test_source_footprint.jl`.

## [0.28.0] — 2026-12-24

The source-aware time step (MINOR: default results change; audit work
package A, agent-hub #37, revised after review, #48). The first dose of a
source on dry ground is now bounded by what it adds, on by default
(`--dt-source on`; `off` gives the step before). Results change where the
bound sets a step: on a dry start with a point source or rain large enough
for its cell. A wet domain's step is unchanged.

### Changed
- ⚠ **`--dt-source on|strict|off`, default `on`** (Matthew's decision, agent-hub
  #42; HYDRAULICS §5, METHODS §4). The run loop chooses Δt from the state at
  the start of a step, before the step's sources are added, and a dry cell
  sets no limit: on a dry domain the step was `--dt-max` long (the all-dry
  fall-back of every flow model's Δt rule), so at the default 60 s an inflow
  of 100 m³/s put 6000 m³ into one cell before any face had seen it (15 m of
  water on a 20 m cell, routed at a Courant number of 36). Only SWE
  re-checked (`step_swe!` sub-steps); `carlisle_peak_1m` records a Float32
  NaN within 100 s from one 1 m cell, and the registry cases pass
  `--dt-max` 0.25–10 s. Now, for a cell with point sources (inflows,
  injections, rain points, `.bci` edge inflows) of total discharge Q that is
  dry and has only dry face neighbours,

      Δt³ ≤ C²·ℓ²·A / (g·Q)

  (A the cell's plan area, ℓ its CFL length, C the Courant number): the step
  whose own dose, h = Q·Δt/A in a dry cell, meets the CFL condition
  Δt ≤ C·ℓ/√(g·h). 100 m³/s into a 20 m cell: 4.3 s; into a 1 m cell:
  0.08 s. Rain: Δt³ ≤ C²·ℓ²/(g·r) with its largest rate over the step and
  the smallest ℓ of the cells it falls on (a thin film on a fine mesh:
  100 mm/h on 1 m cells 12 s; on 20 m cells above 60 s) while one of those
  cells is dry, and rain on a source's cell adds its rate there. ℓ is the
  length of the model's own rule: 4A/P for standard flow and SGS, A/P for
  SWE. "Dry" is dry for the Δt rule: a mean depth V/A of 0.1 mm or less
  (SWE: 1e-6 m). Once there is water around a source the CFL step sees it
  and is left alone — on a dry start the first step is the bound and the
  second the CFL step of the dose the first one spread (twice the bound on
  squares) — so a wet domain's step is the step without the bound. (A film
  just above 0.1 mm around the cell counts as water, as before 0.28.0.)
- **Why the neighbours, and `--dt-source strict`.** The review asked for the
  bound on top of the depth h₀ the source's cell holds,
  g·Δt²·(h₀ + (Q/A)·Δt) ≤ C²·ℓ² (h₀ = 0: the bound above). That is `strict`.
  It is never longer than the dry-cell bound, and the cell of a strong point
  source is dry at the start of nearly every step anyway: with sources
  entering before the fluxes, the step that fills it empties it (the dose
  stands metres above the cells around, and the positivity limit shares it
  out among them). So `strict` — as the first version of this bound, which
  treated every source cell as dry — sets the step all through an event
  wherever a point inflow enters a small cell (Results). The water around
  the cell is what tells a dry start from that, and `on` reads it.
- The depths are read on the host from the volume at the start of the step
  (`boundaryinputs/source_dt.jl`: `source_dt`, `source_dt_wet`,
  `SourceDtBound`, `SourceDepths`, `source_dt_bound`); on a device the
  volumes of the sources' cells and their neighbours are gathered (a few
  values per source and step; for rain one min-reduction over the cells),
  only in a step the bound could shorten under `on`. The same on every flow
  model and backend: a CPU run and a Float64 device run take the same
  steps. Nothing of the bound goes into a checkpoint. The log's last lines
  say how many steps the bound set and the smallest. Recorded as the option
  `dt_source` (`on`, `strict`, `off`; restart class `:numerics`; an output
  or checkpoint from before 0.28.0 is `off`, so a continuation of one needs
  `--dt-source off`). SGS takes the cell's plan area for A: water in a
  sub-grid channel stands deeper than V/A, which its Δt rule sees.
- `--dt-max` stays 60 s, and the registry cases keep their `--dt-max`
  (their recorded runs need it): it is no longer what keeps a dry start
  stable.

### Results
No case is re-recorded here (the reference machine records them). The log
line "Source-aware Δt (--dt-source …): the bound set N of M steps" says
where the bound acted; N = 0 is the run without it, bit for bit. Under `on`
N > 0 only where a source starts on dry ground with a bound under the step
(`--dt-max`, or the CFL step of water elsewhere): the first step or steps of
a dry start.

Runs of 2026-12-23 on this branch (CPU, Float64; `off`, `on` and `strict` of
the same command line):

| Run | `--dt-source` | Steps | Bound set | Smallest | Stored volume against `off` |
|---|---|---|---|---|---|
| `channel_constriction` li5, 4 h | `off` | 21661 | — | — | — |
| | `on` | 21661 | 0 of 21661 | — | bit-identical, all 17 frames |
| | `strict` | 30138 (+39.1 %) | 30131 of 30138 | 0.4704 s | +7.6e-5 at 4 h |
| Carlisle 5 m, standard flow, first hour | `off` | 5142 | — | — | — |
| | `on` | 5145 (+0.06 %) | 1 of 5145 | 0.6747 s | +7.1e-7 at 1 h |
| | `strict` | 5545 (+7.8 %) | 5544 of 5545 | 0.6279 s | +2.3e-5 at 1 h |

  li5 is the case's job with `--dt-source` added (`julia --project=.
  --threads 2 FloodModel.jl --meshload m5.parquet --flow-model standard
  --inflow-point 51.000022483,0.000321533,inflow.csv --manning-n 0.03
  --sim-duration 14400 --dt-max 2 --output-interval 900 --info-steps 50`).
  Carlisle is `carlisle_peak_fine`'s cart5_li command on the CPU, cut to
  an hour (`--threads 4 … --meshload carlisle_cart5.parquet --flow-model
  standard --inflow-bci test/carlisle/carlisle_wgs84.bci --sim-duration 3600
  --dt-max 10 --output-interval 1800 --info-steps 50`; the mesh from
  `--meshgen-cartesian test/carlisle/Carlisle_LiDAR_5m_mean.tif --mesh-only`):
  the Eden enters at 100 m³/s on dry ground, so `on` sets the first step
  (0.67 s instead of 10 s) and no other. `strict` on li5 takes the steps the
  review measured for the first version (30131 of 30138, +39 %): with the
  source's cell dry at the start of every step, the depth-aware bound is the
  dry-cell bound. The whole Carlisle event (inflows to 1273 m³/s) was not
  run.

- Moved by `on` (N > 0 on the dry start; their `check` fails until they are
  re-recorded): from the logs of this bound's first version, which set the
  same first step — `channel` (16 runs: 8.3–8.5 s on the 22 m meshes,
  3.3–3.4 s at 11 m; SWE 3.3–3.4 and 1.3 s, against `--dt-max` 10),
  `mesh_families_channel` (96 runs: 6.0–9.2 s standard, 2.4–3.7 s SWE) and
  the three 5 m SWE runs of `oblique_channel` (1.98 s against `--dt-max` 2);
  `channel_series` as `channel`. Not re-run with the rule as it is now.
  The Carlisle cases, by their first step (100 m³/s on dry ground: 0.67 s
  at 5 m, above; by the formula 4.9 s on a 22 m cell against `--dt-max` 10,
  0.08 s at 1 m against 0.25): the 5 m hour above moves the stored volume
  by 7e-7.
- Not moved (N = 0): `channel_constriction` li5 (above: its inflow rises
  from 0 over 900 s); `point_spread_smoke`, `point_spread`, the 25 m runs of
  `oblique_channel` and `planar_slope` (N = 0 with the first version, which
  bound more). The 5 m standard-flow runs of `oblique_channel` took 37–129
  bound steps of ~10 600 with the first version, in water: expected N = 0
  now, not re-run.
- Not run with any version: `channel_jump`, `channel_transition`,
  `dam_break_1d`, `mesh_families_point_spread`,
  `mesh_families_planar_slope`, `planar_embankment`, `planar_wall`,
  `sgs_pool`, `sgs_strip`, and the full tier apart from the first hour of
  the Carlisle 5 m run above.

### Tests
- `test/test_dt_source.jl` (in CI): the bounds (U1–U3: the dry-cell formula
  and the depth-aware one, cells with several sources, rain, the SWE
  length, the cells read — a source's cell and its face neighbours — and
  what `on` and `strict` make of their depths, host and device methods,
  hydrographs and rain series), a dry start at the default `--dt-max` with
  100 m³/s into one 20 m cell (D1: first step 4.31 s instead of 60 s, the
  cell emptied by the step, the second step the CFL step of the dose in the
  neighbours; `strict`: every source cell at Courant C at most, the dry-cell
  bound in nearly every step; mass to round-off), the same steps on
  standard flow, SGS and SWE on CPU threads and the device path (Float64
  step for step, Float32 the first) for `on` and `strict` (D2),
  bit-identical runs where the bound does not bind — under `on` also a wet
  start with 2000 m³/s into one cell, on every flow model, CPU and device
  (D3), the default, the modes and the log (D4), 100 m³/s into one 1 m cell
  in Float32 finite at the default `--dt-max` (D5), and rain on a dry 1 m
  mesh (D6: the first step only).

## [0.27.0] — 2026-12-24

Code audit, work packages E and F: seven small fixes, a test set each in
`test/test_audit_ef.jl`. Lines marked ⚠ change results; nothing is behind a
flag.

### Fixed
- A boundary side whose width comes out NaN takes its cell's mean side width,
  as a vanishing one does (`_ghost_side_width`,
  `boundaryinputs/boundary_conditions.jl`). The test read
  `isnan(width) || width < tol && (width = mean)`, and `&&` binds before
  `||`: a NaN width was kept. Results change only on a mesh with such a side
  (none known: a NaN width needs a NaN vertex); other meshes are
  bit-identical. Prepared mesh files are rebuilt once (builder digest). The
  frozen `surfacewater/reference_init.jl` keeps the old line.
- ⚠ `flood_duration` is summed in Float64 and rounded to Float32 once, when
  it is read or written (`StatsAccumulator.dur`, `analysis/hazard.jl`; the
  JavaScript port `viewer-common/js/local/hazardcalc.js` the same). Summed in
  Float32, every frame's weight was rounded into the sum, and a weight w was
  lost altogether once a cell's duration passed 2²⁴·w: 200 000 s of states
  0.1 s apart came to 197 025 s. `/statistics/flood_duration` and the
  viewers' statistic stay Float32; their values change where the Float32 sum
  had rounded (long runs, short `--stats-interval`), and are the same where
  every weight and partial sum is a Float32 (whole seconds below 2²⁴ s). A
  checkpoint holds the Float64 sum (`/output/stats/dur`, float64; float32 in
  checkpoints up to 0.26.0, which are read as they are — DATA_FORMATS §2b).
- ⚠ A point source (`--injection-point`, `--rainpoint`, `--inflow-point`, a
  `.bci` `P` entry) goes to the cell whose centre is nearest with the
  longitude difference scaled by cos(lat) (`_find_nearest_cell`), the cell
  `FA.source_cell` gives. The distance was in plain degrees, which stretches
  east–west distances by 1/cos(lat) (1.74 at 55°N). Squares along the
  parallels and meridians (`--meshgen-cartesian` from an AOI) get the same
  cell as before; on other meshes (A5 and the other DGGS families, triangles,
  Voronoi, grids in a projected CRS) a source can move to a neighbouring
  cell — on 89 m A5 cells at 55°N, 41 of 437 points on a regular grid did —
  and the run's results with it. The log's `dist=` is now in metres on the
  sphere. Outputs written before `/inputs` are still read with the old rule
  (`FO._nearest_cell0`), and the Makie replay uses it for runs up to 0.26.0
  (LEGACY.md §U4.4).
- ⚠ `--flow-model swe` at order 2 (the default): the volume counted as added
  by clamping negative cells is the water the clamp leaves in the cell —
  half of what each Heun stage adds, since the step's state is
  ½(V⁰ + V⁽²⁾) (`_swe_update_k!`, `surfacewater/swe_reference.jl`). Both
  stages were counted whole: twice the water. The flow state is
  bit-identical; what changes is the diagnostic wherever a clamp acted —
  the end-of-run log line, `/inputs/applied` `clamp_m3`, a checkpoint's
  `clamp_vol` and `clamp_total` — which now equals the volume the run gained
  (and −`mb_err` when nothing else is lost; the mass balance itself never
  included the clamp and is unchanged). Order 1 is unchanged.
- A flag that takes a value and is the last argument, with nothing after it,
  is an `ArgumentError` (`_pop_flag`). It was dropped without a word and the
  run went on with the flag's default: `… --output-interval` at the end of a
  command line gave frames every 60 s. (A flag followed by another flag
  still takes that flag as its value, as before; most such cases end in an
  "unexpected arguments" or a parse error.)
- Numeric flags are checked while the command line is read
  (`_flag_number`: an `ArgumentError` with the flag, its range and the value
  given, before any mesh is loaded): `--sim-duration` ≥ 0, `--dt-max` > 0
  (Inf allowed), `--rainfall` ≥ 0, `--manning-n` ≥ 0, `--output-interval`
  ≥ 0 (Inf allowed), `--swe-order` 1–2, `--swe-viscosity` ≥ 0, `--sgs-bins`
  ≥ 2, `--sgs-samples` and `--dem-samples` ≥ 1, `--dx` > 0, `--meshres` ≥ 0,
  `--cartesian-lat-ref` within ±90°, `--vis-port` 1–65535, the EPSG codes
  ≥ 1, `--injection-point` and `--rainpoint` latitudes within ±90° and
  longitudes within ±360°, a rain point's rate ≥ 0; NaN is refused
  everywhere, and a value that is not a number gets the same kind of
  message instead of Julia's parse error. Runs with valid values are
  unchanged. An injection point's rate may still be negative (an
  abstraction).
- An inflow hydrograph (`--inflow-point`, a `.bci` QVAR point or edge entry)
  with a time before the one above it, a negative discharge or a value that
  is not finite is refused at set-up (`check_hydrograph`,
  `boundaryinputs/timeseries_io.jl`: an `ArgumentError` with the series, the
  row and the value). The run used to go on: the `.bdy` reader only warned
  about times out of order (the CSV reader said nothing), and a negative
  discharge was left out of the water added but clipped knot by knot in the
  mass balance's input, so the two differed on a segment that changed sign.
  Validation only: a series that passes is used exactly as before (equal
  times are a step and are allowed), and what each step adds is untouched.
  The check is made on the series a run uses, when it is bound to its
  source — a `.bdy` may also hold series the run does not use, and water
  levels; the reader still reads those, with its warning. QFIX rates and
  rain series are not covered.
- ⚠ Output frames fall on the multiples of `--output-interval`: a frame is
  written at the end of the first step at or after each multiple
  (`_interval_due`; besides the run's first step and its end, as before).
  The test was `t − t_last ≥ interval`, each interval counted from the late
  time of the frame before, so the lateness added up: with 7 s steps and a
  60 s interval the frames came every 63 s, 1372 in a day instead of 1440,
  the last 68 min behind its multiple; now 1441, none a step late. Steps
  that divide the interval gave regular frames one step after the multiples
  (10, 70, 130 s, …) and now give them on the multiples (10, 60, 120 s, …).
  `--stats-interval S` follows the same rule. The flow is bit-identical
  (frames do not feed back); **every output's frame times change**, and with
  them whatever is read at frames: `/statistics` at the output cadence
  (maxima over frames, first flooding, duration), `/inputs/applied` rows,
  and case metrics taken at a frame "nearest t" or over all frames. A
  restart continues its parent's schedule bit for bit as before (the
  schedule needs only `last_write_t`; no new state); a restart from a
  checkpoint written by 0.26.0 or earlier goes on from that frame onto the
  multiples. A time within 10⁻⁹ of an interval below a multiple counts as on
  it (round-off of summed steps). LEGACY.md §U4.6.

## [0.26.0] — 2026-12-23

Float32 mass conservation in standard flow and SWE (audit work package D,
agent-hub #37). `--precision float32` runs of standard flow, and of SWE with
rain, change at round-off level and now conserve mass as a Float64 run does;
Float64 runs are bit-identical, and so are Float32 SWE runs without rain and
every SGS run.

### Fixed
- ⚠ **Float32 standard flow made water at its limiters.** The positivity
  limiter summed a cell's outflows in Float32 and scaled them by V/o with no
  margin, and the η filter's limiter did the same; where every face of a
  cell was limited, the rounded scaled outflows could add up to a few 1e-8
  more than the cell held, and the update's clamp at zero made up the
  difference. As SGS since 0.21.0, the outflow totals are now Float64 (`out`
  in `_KEEP_F64`; the η filter's total in the volume's type) — the exact sum
  of the Float32 outflows — and the scale factor carries `_pos_margin`
  (1 − 8 ε₃₂), which covers the rounding of the factor and of each scaled
  outflow, so the clamp is not reached. A limited cell keeps about 1e-6 of
  its volume instead of being emptied to round-off. Columns of water on one
  cell in four of a dry 25 m slope, 600 s, relative mass error: `--scheme
  recommended` 2.0e-8 → 3e-16 (Cartesian), 1.1e-10 → 0 (A5); `--scheme v0.2`
  3.4e-9 → 1e-16; the η filter's limiter alone (it does not bind in these
  runs at the default 0.05), `--eta-filter 2` 3.3e-7 → 3e-16 and
  `--eta-filter 10` 1.3e-6 → 3e-16 (above the old test tolerance). SWE has
  no limiter of this kind and was already at round-off. Device memory in
  Float32: 4 bytes per cell more (the totals).
- ⚠ **Float32 rain fell on Float32 cell areas** (standard flow and SWE:
  `--rainfall`, `--rainfall-series`, `--rainfall-grid`; gridded rates were
  Float32 too), while the mass balance integrates the Float64 numbers: the
  balance was open by about 1e-8 of the rain. The device now holds the rain
  areas and gridded rates in Float64 at any precision, as SGS (8 bytes per
  cell more on the device, plus 4 per cell and gridded layer held). The
  `test/test_precision.jl` P3 case (20 mm/h and a 5 m³/s source, 300 s):
  2.2e-12 (A5) and 1.6e-11 (Cartesian) → ≤ 7e-16; over 1800 s 8.6e-11 →
  ≤ 1.5e-14.

### Changed
- Tests: `test/test_precision.jl` holds Float32 standard flow and SWE to a
  relative mass error of 1e-12, the bar SGS already had (was 1e-6 in P3, P7
  and P8, 1e-9 in P5 and P14); the largest measured is 7e-16, as the Float64
  runs of the same cases. New P15: the limiter kernels on one donor cell
  with Float32 outflows above its volume (16 000 trials per limiter: never
  over-drawn; with Float32 totals and no margin, a quarter of them are), and
  the columns runs above for standard flow (recommended, v0.2, a strong η
  filter) and SWE on A5 and Cartesian meshes, open and closed; the same runs
  on the GPU in P8 (`FLOODA5_TEST_GPU=1`: passes, GPU Float32 mass errors
  ≤ 5e-16). `test/test_rainfall_dynamic.jl`: the Float32 bars 1e-6 → 1e-11
  (gridded) and 1e-12 (series).
- Float64 is bit-identical: the twelve `test/check_determinism.jl`
  fingerprints with the η filter's limiter as on 0.25.2 and as now; the P3
  runs (SWE orders 1 and 2, standard recommended and v0.2, A5 and Cartesian,
  CPU threads and the device path) against 0.25.2, 16 digests of volume,
  depth, discharges and outflow; and 36 digests of the columns runs with
  `--eta-filter` 0.05, 2 and 10, in which the filter's limiter scaled up to
  56 571 cell-steps. No new state, option or flag.
- Docs: ARCHITECTURE §6a (volumes and mass totals), LEGACY §A8 (the
  arrangement of 0.6.0–0.25.2).

## [0.25.2] — 2026-12-22

`carlisle_peak_1m` recorded (PATCH: expected values only; no code change).

### Added
- `cases/expected/carlisle_peak_1m.toml`: the case's first expected values,
  recorded with 0.25.0 (9293a43; 0.25.1 is bit-identical) on an RTX PRO 6000
  Blackwell from a fresh run of all three jobs. Both checks pass (mass
  conserved to 3e-12, inputs to 9e-7). The 2 m standard run stores 0.93–0.94
  of the 1 m run at 49.5–55.5 h (CSI 0.89–0.96); the 5 m SWE run 0.94–0.99
  (CSI 0.87–0.94). The 1 m run is clean through the peak (no checkerboard,
  the 0.25.0 fix): 2 083 150 steps, 10 h 19 min.
- TEST_CASES §3a and the case description give the recorded run times
  (1 m 10.3 h, 2 m 1.4 h, 5 m SWE 1.2 h).

## [0.25.1] — 2026-12-22

Faster diamond face gradients on A5 and other irregular meshes (PATCH: bit-identical).

### Changed
- Performance (wps13, bit-identical): the diamond face-gradient vertices are
  numbered in the order the edge list first uses them
  (`DIAMOND_VERTEX_ORDER[] = :edges`; `:sorted`, by vertex key, is the old
  numbering). The key order is a sweep in longitude, which scattered every
  vertex read on meshes whose vertices are not on grid columns (A5,
  Voronoi, Delaunay): on the 1.16M-cell A5 square in spatial cell order the
  vertex pass read cells a median 396 000 indices apart, now 1. The
  standard step on the A5 square (T12 state, 8 threads, Xeon E-2278G) is
  8–10 % faster at 1.16M cells (interleaved A/B) and ~15 % at 4.6M, 14 % on
  one thread; Cartesian and hexagonal meshes stay within ±4 %, the GPU
  within noise. Results are unchanged on every mesh, cell order and backend
  (`test/test_diamond_vertex_order.jl`); prepared files are rebuilt once (the
  builder digest changes) and store their vertex keys in the new numbering
  (DATA_FORMATS §8).

## [0.25.0] — 2026-12-21

The 1 m Carlisle checkerboard (MINOR: a result-changing fix and a new flag).
Open sides drain on meshes whose cells are 1 m apart or closer, and the
0.1 s floor on Δt is gone by default (`--dt-floor none`; `legacy`
keeps it). Results change only where an open side's cells are 1 m apart or
closer, or where the floor overrode the CFL step (water deeper than about
5 ℓ² m on cells of ℓ m, ℓ ≥ 1; 5 m on finer cells).

### Fixed
- ⚠ **Open sides drain on cells 1 m apart or closer** (HYDRAULICS §11.2,
  §15.18). The zero-gradient ghost level (`_ghost_wse`) extrapolated the
  interior slope only if the two centres were more than 1 m apart, a fixed
  length scale that 0.10.0 missed; on finer meshes every open side fell
  back to the flat level, which gives no outflow. The 1 m Carlisle mesh
  (0.998 m) let no water out in 9 h (`vol_removed` 0, 8.55e6 m³ held, water
  8.8 m deep at the west edge) and checkerboarded from 7.5 h (below). The
  guard is now L > 0. Results change only where an open side's interior
  centres are ≤ 1 m apart (no registered case; the 2 m and coarser runs
  are bit-identical). Test: T-BC13 in `test/test_open_boundary.jl`.

### Changed
- ⚠ **`--dt-floor none|legacy`, default `none`** (Matthew's decision,
  2026-12-21; HYDRAULICS §5, §15.18). The 0.1 s floor on Δt (`legacy`, the
  default before 0.25.0, scaled down on meshes under 1 m) overrides the CFL
  step in water deeper than ~5 m on cells of 1 m or less (20 m on
  2 m cells); the step then runs above the stability limit (Courant
  0.85–0.9 with the η filter) and deep water checkerboards. The run now
  warns the first time the floor overrides the CFL step and counts such
  steps at the end; `none` keeps the CFL step and is now the default.
  Restart class `:numerics`; a checkpoint written before 0.25.0 restores as
  `legacy` (the floor its run had). Results change only where the floor
  bound. Test: `test/test_dt_floor.jl`.

## [0.24.0] — 2026-12-21

The device backends on cells under 1 m² (MINOR: a result-changing fix).
Results on meshes whose cells are all at least 1 m² do not change: the
determinism fingerprints are identical to 0.23.0, and `test/test_backend.jl`
passes (K1–K5, and K4 on the GPU).

### Fixed
- ⚠ The device backends' depth sync skipped every cell under 1 m²: the
  depth after the sources (`_depth_std_k!`, standard flow) and after a step
  (`_swe_depth_k!`, SWE) was set only where `cell_area >= 1`, a fixed length
  scale that 0.10.0 removed everywhere else (the CPU run loop: `> 0`). Both
  now take every cell of positive area (NaN and zero areas are still
  skipped, as on the CPU). On a mesh under 1 m² — the 1 m Carlisle mesh,
  whose cells are 0.99616 m², included — a source cell's depth lagged its
  volume by a step. Standard flow read it in the diamond's wetness test
  (Float64; the device path then differed from the CPU on triangles) and,
  in Float32, in every level of the cell (RelLevels: 5 mm at the source on
  0.95 m squares in 60 s, 2.3 cm on the triangles of the test). SWE's
  dynamics do not read it, but its depth output (and velocities and
  statistics from it) stayed at the start of the step on any backend, CPU
  included, and was never updated on a device. Results change on such
  meshes only: standard flow on a device, SWE on every backend. No
  registered case has cells under 1 m² on a device (`carlisle_peak_fine`:
  5 m), so none is re-recorded. Test: D in `test/test_scale_invariance.jl`
  (a point source on triangles under 1 m²: the device path on the CPU
  against the CPU threads, standard flow in Float64 and Float32 and SWE;
  fails before the fix).

## [0.23.1] — 2026-12-21

Carlisle on the EA 1 m LiDAR (PATCH): the large-mesh GPU benchmark cases, and
Float32 standard flow kept finite at a film of water. No result changes for
runs that stayed finite.

### Added
- Carlisle on the Environment Agency's 1 m LiDAR (docs/TEST_CASES.md §3a,
  `cases/registry/carlisle_1m.jl`): the large-mesh benchmark for the GPU
  backends and SGS. `carlisle_peak_1m` runs the `carlisle_peak` event with
  standard flow on the 1 m pixels (14 565 600 cells) and 2 m blocks and SWE on
  5 m blocks; `carlisle_peak_1m_sgs` runs SGS with tables from the 1 m pixels
  (`--sgs-sampling pixels`), without and with `--sgs-momentum advection`, and
  cell-mean standard flow at 5, 10 and 20 m, against them. Data: the EA LIDAR
  Composite DTM 2022, fetched by `cases/scripts/fetch_ea_dtm.py` into
  `test/carlisle/ea_dtm_1m/` (README there; Open Government Licence) and cut
  and mosaicked by `cases/scripts/mosaic_dem.jl`; the 5 m DEM's Eden bed,
  ~2 m below the DTM's water surface, is burnt in by
  `cases/scripts/burn_channels.jl`. GPU runs; no expected values yet.
  On the 1 m and 2 m grids each inflow enters over the 5 m pixel that holds
  it, as on the 5 m grid (`cases/scripts/spread_inflows.jl`): the Eden's
  inflow in one 1 m cell sent Float32 standard flow to NaN within 100 s.
  Spread, it still did by t = 433 s (the η filter's fit at a film of water,
  under Fixed: finite now; 2 m Float32 stayed finite), and the 1 m
  reference runs in Float64 (14.8 GB on the GPU; ~7 h on an RTX PRO 6000).
  Their `--dt-max` (0.25 s per metre of cell) caps only the first, dry step.

### Fixed
- Mesh files of 4 GiB or more could not be saved on Windows: `Base.cp`
  copies with one `sendfile` call, whose byte count overflows (an IOError
  after the SGS tables of the 5 m Carlisle mesh from 1 m pixels, 4.1 GB, were
  built). The GeoParquet writers copy in pieces (`A5Grid._copy_file`).
  Meshes and results do not change.
- Standard flow in Float32 went to NaN on the 1 m Carlisle mesh (GPU,
  t ≈ 433 s, step 2562): the η filter's affine fit (`_eta_residual`) at a cell
  holding a film of 3e-29 m — what positivity-limited drainage leaves when the
  scaled outflows are rounded to Float32, each step about 1e-7 of the last.
  The neighbours' fit weights are ∝ the face depth (6e-28), the normal
  matrix's determinant ∝ their square (4e-55 in Float64), which is below
  Float32's smallest subnormal: det = 0, and 0/0 = NaN, which the filter's
  exchange carried to every cell. The fit now returns r = 0 when det = 0 (the
  limit as the neighbours' weights vanish). det = 0 gave a non-finite r in
  either precision, so every run that stayed finite is unchanged, bit for
  bit, Float32 included. The 1 m run (spread inflows, GPU Float32) is now
  finite to t = 1800 s, mass balance 0.00033 %. Test: P14 in
  `test/test_precision.jl` (that cell's values, and a Float32 step on a
  flat bed with a film in one cell).

## [0.23.0] — 2026-12-21

SGS momentum fixes (MINOR; plan P3, items 1–3 and 5, of the SGS GPU/momentum
plan). Three opt-in flags of `--sgs-momentum advection`, on every backend
(CPU, `ka-cpu`, GPU; Float64 and Float32) through the shared kernel
bodies. No default changes: with the new flags off, results are
bit-identical to 0.22.0 — determinism fingerprints at 1 and 4 threads,
and the ladder cases (`channel_constriction`, `channel_transition`,
`channel_jump`, `dam_break_1d`, `oblique_channel`, `sgs_strip`, `sgs_pool`)
frame by frame for `advection` in the default and in file cell order, and
for `none` in file cell order. Diagnosis:
`docs/notes/SGS_Momentum_Diagnosis_2026-12.md`; HYDRAULICS §9.8.

### Added
- **`--sgs-mom-dt legacy|area`** (the `channel_jump` chute). `area`: the
  time step's face speed |Q|/A* from the kernel's flow area of the
  last step, not the rate area `face_A` = A*·L/L_e. The face path
  (`--sgs-path face`) shortens L_e on the chute, so the rate area
  understated the speed by 0.74, Δt let Q·Δt pass a chute block's
  volume, and the positivity limiter set the chute's depth (0.343 m, 14%
  deep). With `area` the chute is 0.293 m at Courant 0.5 and 0.285 m at
  0.35 (1-D 0.300), the toe 425.7 m (1-D 404.5); 1.3 times the steps of
  `advection` there. The areas are carried from step to step, so a
  checkpoint of such a run holds them (`/state/face_Astar`, DATA_FORMATS
  §2b; `_snapshot_state`, `_device_sync_ckpt!`).
- **`--sgs-mom-residence off|on|C`** (the chute, independently of Δt): a
  residence-time limit Δt ≤ C·courant·V/min(I, O) on each cell, I and O
  its discharges in and out over faces and boundary sides, so the
  positivity limiter never sets a throughflow's depth. Cells that only fill
  or only drain are not limited, nor films (V below 5 cm over the wetted
  area: their volume is I·Δt at any Δt, and a limit there shortened Δt
  without end — 69 373 steps instead of 6 400 at `channel_jump` before the
  guard), and each cell's residence rate is capped at twice its own CFL
  rate (`SGS_RES_CAP`), so the limit costs at most twice the steps (at
  Carlisle, uncapped, sub-grid streams across sloping cells held Δt at its
  0.1 s floor: 11 times the steps). `on` is C = 1 (C = 2 leaves the chute
  at 0.342 m). The chute is 0.285 m at Courant 0.5 and 0.35 alike, for 2.1
  times the steps of `advection` on that case (0–8% more elsewhere in the
  ladder, 51% on the 45° oblique channel).
- **`--sgs-mom-inflow projection|speedcap`** (oblique channels). `speedcap`:
  on faces a sub-grid channel crosses (flow-path blend s < 1) the face
  term's inflow velocity may be the inflow's own speed, up to the face's
  (w = s·w_p + (1 − s)·max(w_p, min(w_s, |u_f|))), so a channel that leaves
  each cell through a face at an angle to its course is not charged the
  velocity head of a turn. `oblique_channel` (reach metric, ±0.10 m):
  26.565° +0.444 → +0.285 m (still fails), 45° +0.460 → +0.075 m; A5
  `sgs_strip` q3 δ −0.094 → −0.253 m (analytic −0.267), storage 4.46 →
  3.62 m²/m (3.57); 0°, the Cartesian strip, the constriction (Borda
  +0.016 → +0.018 m), the transition, the jump and the dam breaks within
  their marks. Its blend is the flow path's own (`_sgs_path_blend`): a face
  `_sgs_path` treats as fully wet — a cell whose table has no area (a NaN
  wetted fraction) or a pair with no flow line between their water — is
  fully wet here too, so no NaN reaches the face.
- The three run on every backend from the shared bodies (`_sgs_mom_terms`,
  `_sgs_mom_speed_k`, the new `_sgs_mom_res_rate_k` called from the CPU's
  `_cfl_dt_local` and the device's `_cfl_rate_sgs_k!` through
  `_sgs_cfl_res`), as run-time switches in the kernels' arrays
  (`_sgs_mom_switches`: `mom_cap`, `mom_dtA`, `mom_res`; read through
  accessors that take a missing switch as off). `run_flood_model`
  keywords `sgs_mom_inflow`, `sgs_mom_dt`, `sgs_mom_residence`; the options
  are recorded for SGS runs (`sgs_mom_inflow`, `sgs_mom_dt`,
  `sgs_mom_residence`) and are in the restart class `:scheme` (a restart
  that changes them is refused; outputs and checkpoints of earlier
  versions read as the defaults; a `--restart-mode branch` that switches
  one is refused before any state is restored). Without `advection` they
  are refused, and `--sgs-mom-dt area` and `--sgs-mom-residence` are
  refused with `--cfl-mode legacy` (they act in the per-cell time step,
  which the legacy one does not reach: they would do nothing).
- `channel_jump`: runs `sgs25_adv_fix` and `sgs25_adv_fix_c035`
  (`--sgs-mom-dt area --sgs-mom-residence on`, Courant 0.5 and 0.35), whose
  chute, toe and below-toe checks must pass; plain `sgs25_adv` keeps its
  expected failure (TEST_CASES §2i). Their expected values are recorded;
  the case's other runs did not move.
- The diagnosis note and its scripts (`test/diag_sgs_mom_{lib,oblique,chute,ladder}.jl`,
  from the wps10 diagnosis, on the 0.23.0 flags; the ladder also runs
  `sgs_pool`).
- Tests (CI): `test/test_sgs_momentum.jl` M9 (each switch by hand: the
  speedcap force, the dt area speed, the residence rate with its film
  guard and sliver floor) and M10 (every fix on: `ka-cpu` = CPU bit for bit
  on both flow paths; off is `advection`; each fix changes the run; the
  residence bound holds at every step; the CLI records them, `--rerun` and
  `--restart` bit for bit, a restart that changes one refused);
  `test/test_checkpoint.jl` and `test/test_checkpoint_file.jl` an
  `advection` run with every fix on the CPU, `ka-cpu` and Float32 through
  the snapshot and the file (`face_Astar`).
- Carlisle (`carlisle_peak` mesh, GPU, Float64; HYDRAULICS §9.8): stored
  volume ÷ 5 m SWE at 55.5 h `advection` 0.855, + `speedcap` 0.847,
  + `dt area` 0.854, + residence 0.857, all three 0.849 (`none` 0.735); the
  steps 1.09, 1.05, 1.80 and 2.41 times `advection`'s. Every difference is
  inside the grid-alignment envelope.

### Fixed
- `mass_balance_rel` (case metrics) divided the conservation error by
  `max(volume applied, eps())`, so a run with nothing applied
  (`dam_break_1d`: an initial volume, no inflow) gave 32768 for a round-off
  error and `cases/run.jl check dam_break_1d` failed 7 checks. It is now
  `FA.mass_balance_rel`: |error| / (applied + initial volume), 0 for no
  error and no volume (`test/analysis/test_runs.jl`). `dam_break_1d`'s
  expected `mass_balance_rel` values are re-recorded (`cases/expected/`);
  no run moved.
- A checkpoint file with `/state/wet_cx` but not `wet_cy` (or the other way
  round) raised a `KeyError`; it is a `CheckpointError` naming the missing
  dataset (`test/test_checkpoint_file.jl` C4).
- The run summary's mass-balance table lines its values up: a volume of
  "287.98 × 10³ m³" was wider than the column (plan item 5; the "km³"
  display of the plan was fixed in 0.15.2). `test/test_info_steps.jl` I5.

### Changed
- Docs: HYDRAULICS §9.8 says which metric it quotes for oblique channels —
  the reach (each case's own metric: mean level over the measuring reach
  less the analytic level): `advection` +0.444 m at 26.565° and +0.460 m at
  45° in `oblique_channel`, and δ −0.094 m (analytic −0.267) with storage
  +27% on the A5 strip. The 0.19.0 entry below (+0.16 / +0.22 m, +0.14 m,
  +23%) quoted the mean of η(`advection`) − η(`none`) over every cell wet in
  both runs, inflow pool and outlet included; it is history and is left as
  written (the runs have not changed; the note's §2.1a).
- `test/diag_sgs_mom_ladder.jl` reads `sgs_pool`'s own 5 m reference run.

## [0.22.0] — 2026-12-20

SGS momentum on the device backends (MINOR; plan P2 of the SGS GPU/momentum
plan). `--sgs-momentum none` (the default) does not change on any backend,
and CPU `advection` runs are bit-identical to 0.21.0 (determinism
fingerprints at 1 and 4 threads; the ladder cases frame by frame, in the
default and in file cell order).

### Added
- **`--sgs-momentum advection` on `--backend gpu` and `ka-cpu`**, in Float64
  and Float32 (it was refused). The CPU's kernel bodies are the device's
  (`surfacewater/sgs_momentum.jl`): the three passes before Phase A
  (`_sgs_mom_passes!`: faces, cell velocities, inflow momentum), the
  `:advection` method of `_face_flux_sgs!` and the flow speed in the time
  step (`_sgs_mom_speed_k`, called from the device CFL `_cfl_rate_sgs_k!`
  through `_sgs_cfl_speed`) run through `foreach_index!` on every backend.
  The device arrays come from `_sgs_mom_device_arrays` (merged into
  `_sgs_device_args`), with the boundary sides as flat arrays (`g_nx`,
  `g_ny`, `g_rx`, `g_ry`) read through `_sgs_mom_side`. The bodies are
  generic in the float type (`@fp T`; `SGS_ADV_DEPTH`, `SGS_VEL_DEPTH`,
  `SGS_ADV_BAND` in `_FP_NAMES`) and work on P1's relative levels (the flow
  path's level in cell j's datum through `_sgs_i2j`, the sill and j's lowest
  ground through `_sgs_sill`, `_sgs_j2i`); cell volumes stay Float64 and are
  converted where they are read. `ka-cpu` in Float64 is bit-identical to the
  CPU. On the GPU (RTX 4000 SFF Ada) in Float64, `channel_constriction`,
  `channel_transition`, `channel_jump` and `dam_break_1d` match the CPU to
  3e-11 m in depth in every frame. In Float32 their metrics move by at most
  3e-6 m, except Stoker's bore (0.9 m on 25 m cells). Every check passes or
  fails as on the CPU (the `channel_jump` chute under `--sgs-path face`
  stays an expected failure). Cost on Carlisle's A5 res-18 SGS mesh (30 000
  cells, 6 h): with compilation left out, the GPU takes about 1.5 times as
  long as without momentum — Float64 141 against 88 s, Float32 138 against
  94 s. Compilation takes 57–60 s against 45–48 s (ARCHITECTURE §6a,
  HYDRAULICS §9.8).
- Tests (CI, `ka-cpu`): `test/test_sgs_momentum.jl` M8 (ka-cpu = CPU bit for
  bit, open and closed boundaries, both flow paths; the device time step
  with the flow speed; the CLI on `ka-cpu` against the CPU's frames; a
  Float32 CLI run; on a GPU, `FLOODA5_TEST_GPU=1`, M8d);
  `test/test_precision.jl` P13 (advection on RelLevels against AbsLevels,
  Float32 against Float64, datum independence, a lake at rest);
  `test/test_checkpoint.jl` advection on the CPU, ka-cpu Float64 and
  Float32 in C1 and C2; `test/test_checkpoint_file.jl` a Float32 advection
  run through the file (F1) and its `wet_cx` datasets (C7).
- `benchmarks/run.jl --models sgs_adv`: the Carlisle SGS rows with
  `--sgs-momentum advection`. `benchmarks/results/c002it-windows.json` has
  the `sgs` and `sgs_adv` rows of this machine (measured with other jobs
  running).

### Fixed
- ⚠ A restart (or a restored snapshot) of an `advection` run took its first
  time step from wet centroids that were not in the checkpoint: the CFL's
  flow speed reads the cells' wet centroids (`ws.wcx`, `ws.wcy`), which the
  passes of the step before set, and a restart started from zeros, so its
  first Δt could differ from the uninterrupted run's (CPU too, since
  0.19.0). The snapshot and the checkpoint file now hold them (`wet_cx`,
  `wet_cy` in `/state`, advection runs only; `_device_sync_ckpt!` brings
  them from a device), and the continuation is bit-identical. Checkpoints
  without momentum do not change; an advection checkpoint written by 0.22.0
  is refused by earlier versions (its `state_id` covers the new datasets),
  and one written before 0.22.0 is read as before (without them).
- CHANGELOG: the 0.21.0 section's mis-encoded characters (—, §, …, −, ·).

### Changed
- `DeviceRun` and `run_flood_model` accept SGS momentum on the device
  backends (`_check_sgs_momentum_run` no longer refuses a backend; it is
  kept for the checks that remain). `--help` and USER_GUIDE §2.3, §4.3 and §9 say so.

## [0.21.0] — 2026-12-20

SGS in Float32 on the device backends (MINOR; plan P1 of the SGS GPU/momentum
plan). Float64 results do not change: SGS device runs (`ka-cpu`, `gpu`) are
bit-identical to 0.20.3 frame for frame, the CPU path is untouched, and the
determinism fingerprints are unchanged.

### Added
- **`--precision float32` with `--flow-model sgs`** on `--backend gpu` and
  `ka-cpu` (it was refused). The design is the one standard flow and SWE use
  since 0.6.0 (ARCHITECTURE.md §6a): depths, fluxes, the SGS tables'
  curves and face geometry are Float32; cell volumes, the rain and
  boundary volumes, the positivity totals and the mass sums stay Float64.
  Levels are relative: each cell's tables are stored about its own datum
  (`z_min`, subtracted in Float64 when the tables are packed,
  `_sgs_flat(…; rel = true)`), and a face sees cell j's levels in cell i's
  datum through a per-edge Float64 offset taken before the cast
  (`dzji`, `sill_r`; ghosts `g_sill_r`, `g_dnb`, `g_zc`, `g_znb`;
  `_sgs_rel_offsets`). The level helpers `_sgs_sill`, `_sgs_j2i`,
  `_sgs_i2j` (kernels.jl) and `_sgs_gsill`, `_sgs_gnb`, `_sgs_gz`
  (sgs_device.jl) are the identity under `AbsLevels`, so Float64 runs take
  the same arithmetic as before. The SGS face kernel, the table look-ups
  (`face_apk`, `face_crit`, `wse_from_volume`, `wet_centroid`,
  `wetted_area_from_wse` in `mesh/A5Grid.jl`) and the SGS helpers in
  `flow2d.jl` are generic in the float type (`@fp T`).
- Positivity on the device sums each cell's outflow in the volume's type
  (`_pos_out_k!`; `pos_out` stays Float64), and a Float32 run scales by
  `1 − 8·eps(Float32)` less (`_pos_margin`) so a Float32 flux rounded up
  cannot overdraw a cell; Float64 and standard-flow Float32 arithmetic are
  unchanged. Without it the gather's clamp at zero gained ~1e-11 of the
  volume per run.
- `test/test_precision.jl` (CI, `ka-cpu`): SGS on a rough pool and an oblique
  channel (25 m cells of 1 m pixels, `--sgs-sampling pixels`), at datum 0 and
  500 m — RelLevels in Float64 against AbsLevels (P9: levels to 1e-12 m),
  Float32 against Float64 (P10: mass to 1e-15 of the volume, levels within
  1 cm, storage within 1e-5), datum independence (P11) and a lake at rest
  at 1000 m (P12); P6 checks the refusals that remain. `test/test_checkpoint.jl`:
  Float32 SGS device runs in C1 (with and without positivity) and a
  grid-rain round trip in C3.
- `benchmarks/run.jl --models sgs` (re-runs only those Carlisle rows and keeps
  the others; per-row provenance); the Carlisle section has an SGS row on
  A5 res 18, the mesh with SGS tables; notebook 05 plots it.

### Changed
- `DeviceRun` itself refuses a state with SGS momentum (`--sgs-momentum
  advection`, CPU only since 0.19.0): `run_flood_model` refused it already,
  but a `DeviceRun` built directly ran the Float64 kernels without the terms.
  Their device port is plan P2.

## [0.20.3] — 2026-12-19

Globe viewers: OpenStreetMap buildings fixes (from a review of 0.20.2). Viewer only.

### Fixed
- OpenStreetMap buildings in a live run: loading never finished when frames arrived during the
  download (the job was kept per frame count, so the viewer's next look found nothing: "status idle").
  A job is now kept per `wet` (`run_osm_buildings`).
- Flooded buildings in a live run (OpenStreetMap and tileset ones): the depths at them were read once,
  at load, and later frames showed the last of those. The viewer now reads them again as frames
  arrive (at most every 15 s; at once when the run completes; `buildingsctl.js` `framesChanged`):
  a tileset's from `/api/buildings/{name}`, OpenStreetMap ones with `fetch=update` — matched to the
  frames from the server's cache only, never a new download; tiles of a grown flooded area that are
  not cached are counted (`tiles_missing`) and the box says to press the button for them. A frame is
  found in the buildings' data by its time, not its index (after a live reindex dropped interior
  frames, index k was another time; `buildings.js` `frameAtTime`). New depths of the same
  buildings keep the drawn mesh (`osm-buildings.js` `sameOutlines`).
- Overpass failures no longer multiply requests: a group is split only when the query ran out of time
  or memory (the answer's `remark`), not on an HTTP 504 or other errors (before, a 504 to the end split
  the group and both halves retried: hundreds of requests to the public server). A job makes at most
  40 requests and spends at most 30 min, then ends `failed` with the reason (what was downloaded stays
  cached).
- A new mesh or replay (`set_mesh!`, `set_replay!`) no longer forgets a running OpenStreetMap job,
  which kept downloading while a second could start: the job is told to stop before its next request
  and holds the one-job lock until it has (`osm_reset_jobs!`).
- A download starts only on the viewer's own request: `/api/osm-buildings?fetch=…` needs the header
  `X-FloodA5: 1` (`osm_fetch_allowed`; else HTTP 403, `"refused"`), which a page of another site cannot
  add to a request to the local server — before, a plain link or image anywhere could send the run's
  flooded area to Overpass. One OpenStreetMap job runs at a time (another `wet` meanwhile: busy).
  The viewer sends the header (`osm-buildings.js` `osmRequest`; `fetchJson(path, init)`).
- A *Flooded if ≥* of 0 asked for the whole mesh (every cell counted as wet): `wet` is at least 1 mm
  (server and viewer).
- The OpenStreetMap cache: each file is written through a temporary file of its own (two jobs or
  servers no longer share one) and renamed over the entry in one step (`Base.Filesystem.rename`;
  `mv(force = true)` failed on Windows when the entry existed, so nothing was cached); if that keeps
  failing while another writer replaces the same entry, its copy is used. An answer that cannot be
  cached is read from a temporary file and deleted. A cached answer that cannot be read — cut short,
  corrupted, or with an element of another shape (a point without `lon`: `osm_element_ok`; such
  elements are also skipped when parsing) — is deleted and downloaded again instead of failing every
  load for 30 days (`osm_gather`).
- *Flooded if ≥* below the depth OpenStreetMap buildings were fetched for: the box says that
  buildings by shallower water are not included (`osm-buildings.js` `osmNote`); USER_GUIDE §6.2 and
  the box's help give the area's depth as it is: 5 cm, or the threshold when lower, at least 1 mm.
- Absurd height tags (`height` over 1000 m, `building:levels` over 200: anyone can edit OSM) are
  ignored (7 m default) instead of extruding buildings kilometres high.
- The buildings' CSV keeps a name or id that starts like a spreadsheet formula (= + - @) as text
  (`buildings.js` `csvText`; tilesets too).
- Tests: `test/test_vis_osm.jl` (a live run with frames arriving during a held download, one job at a
  time, the header, `wet` = 0, concurrent cache writes, replacing an entry, unreadable and malformed
  answers, no split on HTTP errors, the request and time caps, cancelling, `fetch=update`, a new mesh
  during a download, height limits), `viewer-common/test/{osm-buildings,buildings,buildingsctl}.test.js`.
  DATA_FORMATS.md §6, USER_GUIDE.md §6.2.

## [0.20.2] — 2026-12-16

Globe viewers: OpenStreetMap buildings for *Flooded buildings* (experimental). Viewer only.

### Added
- Globe viewers, both engines (experimental): **OpenStreetMap buildings** for the *Flooded buildings*
  box when the basemap has no buildings of its own (the Google 3D tiles, imagery on terrain, flat
  maps). Only when asked (*OpenStreetMap buildings*), the server downloads the outlines of the
  buildings around the cells that were ever at least 5 cm deep from the Overpass API
  (`GET /api/osm-buildings?fetch=1`, `visualisation/viewer_osm.jl`; `overpass_url` in
  `viewer-common/defaults.json`, `FLOODA5_OVERPASS_URL`; generic User-Agent), on a global grid of
  0.01° tiles (rows of tiles as the query's boxes, 64 tiles a request: the public server takes about
  a minute a request whatever its size), keeps each answer for 30 days in `~/.flooda5/cache/osm/`
  (`FLOODA5_OSM_CACHE`; later requests download only the tiles not cached), reports progress and
  failures (busy server: retried with back-off; a query out of time or memory: split), and matches
  them to the cells as a tileset's buildings. Heights from `height`, else `building:levels` × 3 m,
  else 7 m (`height_source`); ground = the lowest bed of the building's cells. The viewer extrudes
  the outlines (courtyards kept: `js/osm-buildings.js`, pure, with its own triangulation), coloured
  by the depth classes, semi-transparent (*Opacity*), dry ones light grey or hidden (*Show dry
  ones*); counts, plots and CSV as for a tileset; "© OpenStreetMap contributors" shown while drawn.
  Carlisle (cart_li, 34 tiles, 24 km²): 9387 buildings downloaded in one request (5.5 MB, ~45 s),
  5138 on the mesh. A file read in the browser has no server: the local reader answers
  `unavailable`. `test/test_vis_osm.jl`, `viewer-common/test/osm-buildings.test.js`.

## [0.20.1] — 2026-12-16

Globe viewers: feature properties on a click. Viewer only.

### Added
- Globe viewers, both engines: a left click on a feature of a local 3D tileset that carries metadata
  opens a popup with its properties — its layer, every property with a value under a readable label
  (raw key and schema description on hover), for a building of the *Flooded buildings* box its depth at
  the time shown and its maximum over the run, and *Copy* (the properties as JSON); ✕, Esc or a click
  elsewhere closes it, a drag still moves the view and a click on nothing does nothing (USER_GUIDE §6.2).
  The popup and the formatting are engine-free (`viewer-common/js/featureinfo.js`, tested in
  `test/featureinfo.test.js`; `featurepopup.js`), ready for other formats (CityJSON, CityGML); an engine
  declares `capabilities.featureInfo` and picks with `pickFeature(x, y)` → `{source, layer, properties, …}`
  (Giro3D: a ray onto the tileset's shown meshes, EXT_mesh_features id → EXT_structural_metadata row;
  CesiumJS: `scene.pick` → `Cesium3DTileFeature`).

## [0.20.0] — 2026-12-16

⚠ No rain on inert cells (MINOR: results change on meshes with NaN-bed cells — DGGS meshes beyond the DEM,
`--keep-nodata` — when it rains; bit-identical on every other mesh). The globe viewers show such cells dry
(outputs before 0.20.0 rained on them).

### Added
- Globe viewers, both engines: cells without a bed elevation are shown dry in a replay — depth and
  velocities 0, their per-cell statistics NaN (`web_replay.jl` `no_bed_mask!`; the browser-only
  reader the same, `js/local/localrun.js` `row`), `no_bed_cells` in `/api/info` and a note in the log.
  Outputs before 0.20.0 have rain on them that never left (Alzette, 10.6M cells: 5.97M nodata cells
  at 60 mm after 24 h). `test/test_vis_local.jl` (fixture regenerated: its NaN-bed cell now reads 0).

### Fixed
- ⚠ **Rain on inert cells.** Cells with a NaN bed (a raster's nodata pixels kept as cells — `--keep-nodata`,
  and every raster-aligned Cartesian mesh built before 0.11.0 — and DGGS cells beyond the DEM) carry no flux
  on any face, but uniform rain (`--rainfall`), rain series (`--rainfall-series`) and gridded rain
  (`--rainfall-grid`) were still added to them, on the CPU and the device paths: their depth grew without
  end and their rain was counted as input (vol_added, `/inputs`, checkpoints). On a 10.6M-cell Alzette run
  (2.5 mm/h for 24 h) 5 965 836 NaN-bed cells each held 60 mm at the end, and about 3.6e7 m³ of the 6.4e7 m³
  reported as rain fell outside the domain. Now every kind of rain falls on `rain_cell_area(state, sgs)`
  (`boundaryinputs/rainfall.jl`): the cell areas, 0 on a cell that is inert by `cell_inert` — a NaN bed, no
  positive area, or (SGS) a table without DEM pixels, the criterion `--start-depth` already used
  (`apply_start_depth!` now calls it). The accounting counts the same areas: `total_cumulative_input`, the
  step's `vol_applied`, the `/inputs/applied` rain and the `/inputs/rainfall` `area_m2`, the checkpoint's
  `vol_added` and `/sources`, the restart input offset (`_restart_input_offset`), and the replay's rebuilt
  input for files from 0.20.0. A gridded rain built on the plain cell areas is masked at the start of a run
  (`rain_mask!`: the inert cells' rates set to 0 and the layer inputs `Q` recomputed); `run_flood_model`
  builds it on the masked areas. On a mesh without inert cells `rain_cell_area` is `state.cell_area` itself
  and the device keeps its own cell-area array (`DeviceRun.rain_A`), so those runs are bit-identical (the
  determinism fingerprints at 1 and 4 threads and 14 runs with every kind of rain — standard, SWE, SGS, CPU,
  ka-cpu Float64/Float32, continued from checkpoints — match 0.19.2 bit for bit). A point source (inflow,
  injection, rain point, `.bci` entry) on an inert cell keeps its behaviour, with a warning at set-up.
  Cases: only `carlisle` has rain on a mesh with inert cells (A5 res 18: 33 NaN-bed cells, 16 256 m²,
  which took 975 m³ of the 6 h test rain); its A5 runs are re-recorded (old values in
  `cases/expected/v0.19.2/`, with the details): storage at 6 h `a5_swe` −3.7e-4 and `a5_sgs` −1.6e-4 (the
  inert cells' water only — every other cell bit-identical; SGS also 694 m³ less boundary outflow), `a5_li`
  −1.8e-4 (the inert cells' depth had entered the CFL step: the step sequence drifts from t ≈ 1 750 s and the
  A5 standard solver amplifies it, rms Δh 2.8 cm). Every physical check passes; the Cartesian and no-rain
  runs do not move. TEST_CASES §3 table updated. `test/test_rain_inert.jl` (in `ci/run_tests.sh`).

## [0.19.8] — 2026-12-16

Globe viewers: collapsible panel sections. Viewer only.

### Changed
- Globe viewers, both engines: the side panel's sections open and close with a click on their title
  (native `<details>`, marker ▸/▾), to save vertical space. *Layers*: *Variable* and *Parameters* open by
  default, the rest closed; a closed title shows a short status where it is at hand (the variable, the
  basemap, the date of the time shown or "no start time", buildings flooded now). A title's switch
  (*Flow*, *Bed surface*, *Flooded buildings*) sits outside the `<summary>`, drawn on the title line: it
  switches the feature only, the title text opens and closes the section (mouse and keyboard). The *Run*
  tab's sections likewise (*Run* and *Command line* open; the copy button now above the command line)
  and the *About* tab's (all closed). A choice that differs from the default is kept in the browser
  (`flooda5.fold.NAME`). `viewer-common/js/fold.js`; `test/fold.test.js`; USER_GUIDE.md §6.2.

## [0.19.7] — 2026-12-16

Globe viewers: the layers of a local 3D tileset switched on and off. Viewer only.

### Added
- Globe viewers, both engines: the layers of a local 3D tileset switched on and off — a tileset whose
  root's children are layers of their own (3DGeo-Tiles: barriers, buildings, terrain, transport,
  vegetation, water; each child's `extras.layer`, else its folder) gets a *Layers* row of checkboxes
  in the Basemap box; the hidden ones are kept in this browser per basemap. A tile belongs to the
  layer of the root's child above it (`viewer-common/js/tilelayers.js`, pure; `test/tilelayers.test.js`).
  Giro3D hides the layer's tile scenes (and its rays for the offset estimate pass through them; the
  bare-earth layer is sampled whether shown or not), CesiumJS its tiles' features. Engines declare
  `capabilities.tileLayers` and provide `tilesetLayers()` / `setTilesetLayers(hidden)`. Hidden
  layers' tiles still load. USER_GUIDE.md §6.2.

## [0.19.6] — 2026-12-16

The inputs as the model applied them, in the output (`/inputs`; results bit-identical), and an inputs view in the globe viewers.

### Added
- `/inputs` in the output (layout 1; DATA_FORMATS §2): the inputs as the model applies them, written when
  the run starts — `sources` (kind, origin, label, file-order cell, the point, the series applied in m³/s;
  a `.bci` edge entry one row per cell, with its width), `rainfall` (constant, series or grid: the knots in
  m/s and m³/s over the domain, the embedded file referenced), `boundaries` (every boundary side: cell,
  final condition after `--closed-boundaries`, `.bci` and `--bc-file`, the `.bci` edge inflow through it,
  width, end points) — and `applied`, a row per output frame: the volume each input added over the
  interval, other, boundary outflow, SWE clamping, the exact input and the water in the domain. The rows
  close the mass balance frame by frame and add up to `/summary`. Readers `FO.read_inputs`,
  `read_input_sources`, `read_input_rainfall`, `read_input_boundaries`, `read_inputs_applied`,
  `inputs_mass_check`, `inputs_json`; files before it give what their options say (`derived`).
  `FA.stitch_restart_applied` joins a restarted run's rows to its parent's. Plan item D1
  (`FloodA5_GlobeViewer_Plan_Stage2_2026-11.md`).
- The replay server's `/api/inputs` (DATA_FORMATS §6); a live run serves its set-up's inputs.
- The inputs in both globe viewers (plan item D2): an *Inputs* box (Layers) draws the point sources as
  symbols by kind (inflow ▼, injection ■, rain point ●) and the boundary sides as lines by condition (open,
  critical, closed; a side a `.bci` edge inflow enters through in the inflow's colour) — the sides on by
  default up to 20 000 of them, off above (large meshes). Hovering one shows its label, kind, origin, cell
  and discharge now (a side: its condition, cell, length and edge inflow); clicking a source (or its edge
  side) plots its q(t) in the plot panel. The plot's variable menu gains *Inputs*: source discharge
  (m³/s), the rain rate (mm/h, the domain mean, as interpolated — linear, step or constant — plus a
  `--rainfall` rate that adds to a series or grid) and, where the run has `applied`, cumulative volumes
  on one m³ axis (rain, sources, out through the boundary, in the domain, and start + in − out: a
  mass-balance view); the frame shown marked, CSV as for cells. The *Run* tab sums the inputs up (sources
  by kind, the rain and its total, the sides by condition; input files now under *Input files*).
  Engines declare `capabilities.inputs` and draw `setInputMarkers` / `setBoundaryLines`
  (`giro3d/js/inputs.js`: points and LineSegments2; `cesium/js/inputs.js`: billboards and polylines);
  the data in `viewer-common/js/inputs.js` (pure), the box in `inputsctl.js`. The browser-only reader
  (`js/local/localrun.js`) answers `/api/inputs` from the file, the derived record included;
  `test/vis_local_fixture.jl` gains an `/inputs` record (sources, a stepped rain series, sides, applied
  rows) and a run whose record is derived, both checked against the server by `test/test_vis_local.jl`;
  `test/test_vis_server.jl` (`/api/inputs`), `viewer-common/test/inputs.test.js`; USER_GUIDE.md §6.2
  *Inputs*.
- Checkpoints carry the `/inputs/applied` ledger (`/output/inputs`; its arrays are in `state_id`): a
  continued run writes the uninterrupted run's rows; a branch that replaces the sources counts their
  volume before t0 as `other`. Results unchanged, bit-identical (output only).

### Fixed
- `--restart` of a run whose `.bdy` was found next to its `.bci` (no `--inflow-bdy`) was refused as a
  change of `inflow_bdy`: `restart_argv` names that file, so the option is now compared by the file's
  content only (as the run's inputs already were). `test/test_inputs_output.jl` I3.

## [0.19.5] — 2026-12-16

The simulation's date and time, `--start-time` (results unchanged), and the sun for it in the globe viewers.

### Added
- `--start-time T` (ISO 8601 with its zone: `2005-01-07T00:00Z`, `2005-01-07T01:00+01:00`; a date
  alone is midnight UTC; a time without a zone is refused): the date and time of t = 0, stored in
  UTC as the `/run` attribute `start_time` and the option `start_time` (DATA_FORMATS §2; `FO.start_time`
  → `DateTime` or `nothing`, `FO.parse_start_time`, `FO.format_start_time`), in the run record (the
  *Run* tab). Results do not change (bit for bit); `--rerun` keeps it. Restarts: a new option class
  `:clock` that no restart mode may change (a continuation or branch keeps the checkpoint run's start;
  the same instant in another zone is no change), and a checkpoint from before the option reads as
  none. `test/test_start_time.jl` (in `ci/run_tests.sh`).
- Globe viewers, both engines: `/api/info` gives the run's `start_time` (the replay server and the
  in-browser reader, `js/local/localrun.js`; the fixture has one); the timeline shows the frame's
  date and time, the *Run* tab the start and the frames' dates. A *Date and sun* box (Layers):
  *Start, UTC* sets or corrects the start for a file (kept per file in this browser; `?start=` in
  the address), dates in UTC or the local time at the domain's centre (IANA zone from the tz-lookup
  module, loaded when first chosen — `tzlookup_url`, `FLOODA5_TZLOOKUP_URL`; without it the
  longitude's offset), and the *Sun*: *at the simulation time* (default; it moves as the run
  plays, at most 4 times a second), *at a fixed date and time*, or the *default light* (kept in
  this browser). Solar azimuth and elevation from NOAA's solar calculator formulas in a pure module
  (`viewer-common/js/sun.js`; `test/sun.test.js` against Meeus's and the NREL SPA's published
  positions), dates in `js/simtime.js` (`test/simtime.test.js`). Engines may provide
  `setSunPosition({date, lon, lat, azimuth, elevation} | null)`: CesiumJS sets the scene clock to
  the date and lights the globe by it at every distance (its sky and 3D tilesets follow); Giro3D
  points `setSun` (the atmosphere, a local 3D tileset's light, faded out at night) at the sun and
  darkens its sky dome through twilight. `__flooda5api.calendar`, `__flooda5api.sun`,
  `status.calendar`, `status.sun`.

## [0.19.4] — 2026-12-16

Globe viewers: flooded buildings on a local 3D tileset. Viewer only; results unchanged.

### Added
- Flooded buildings in both globe viewers: a local 3D tileset (`--tiles`) with a buildings table
  (`metadata/features.parquet`, 3DGeo-Tiles) gets a *Flooded buildings* box — its buildings coloured
  by the depth at each at the time shown (classes 0.3 / 0.6 / 1 / 2 m, ColorBrewer RdPu; threshold
  default 0.1 m; dry ones on the mesh lighter, optional), the number flooded now and over the run, two
  plots (buildings flooded over time, buildings by depth class now) and a CSV. The server matches
  buildings to cells (`visualisation/viewer_buildings.jl`; footprints read by
  `visualisation/buildings_io.py` with the model's Python) and answers `GET /api/buildings/{tileset}`
  (DATA_FORMATS.md §6); Alzette, 10.6M cells × 97 frames, 2982 buildings: 23 s, 1.9 MB. Giro3D mixes
  the colours in the tiles' materials (a per-vertex attribute from EXT_mesh_features), CesiumJS sets
  feature colours (MIX). `viewer-common/js/buildings.js`, `buildingsctl.js`;
  `test/test_vis_buildings.jl`, `viewer-common/test/buildings.test.js`; USER_GUIDE.md §6.2. The box
  and the guide note the limitation: the model has no urban drainage yet, so rain ponded around a
  building counts (README roadmap: urban drainage).

## [0.19.3] — 2026-12-16

Globe viewers: static layers — Manning's n as a map. Viewer only; results unchanged.

### Added
- Static per-cell layers in both globe viewers: values without time that the run used, under a new
  *Inputs* group of the layer menu (layer kind `static`). A replay offers every per-cell `/mesh`
  variable of the file except the centres, the bed, the cell geometry and the `sgs_*` columns
  (`VisualisationServer.static_layer_names`): `manning_n` (0.12.0 files) and the mesh's own columns
  (`friction`, land cover, …), each read once when first shown; a live run serves its `manning_n`
  (`FloodModel.jl`: one `set_static!` call). Protocol (DATA_FORMATS.md §6): `GET /api/static/{name}`
  (Float32, mesh order), `static` in `/api/info`, their ranges in `/api/ranges` (every cell, no
  wet threshold) and values in `/api/cell` (always, with or without a frame); the browser-only
  reader (`js/local/localrun.js`) answers the same, checked against the server by
  `test/test_vis_local.jl` (fixture regenerated: a `manning_n` with a NaN, an integer column).
  The layer is drawn on every cell with a value, just above the bed (the wet threshold + 5 cm);
  slider, playback and particles are off; the plot keeps a variable with a time series; the
  read-out shows the value. Manning's n: palette *viridis* by default, classes by typical land
  cover (`classes.js` `manning_n`, YlGn: 0.025 / 0.035 / 0.05 / 0.075 / 0.1 / 0.15, after Chow
  1959). Labels and units from `io/variables.toml` (`manning_n` gains a viewer note and Chow
  1959; new `friction` entry; `about.json` regenerated). `test/test_vis_server.jl`,
  `viewer-common/test/{local,classes}.test.js`; USER_GUIDE.md §6.2 *Inputs*.

### Changed
- `app.js`: the statistics' layer kind is now `stat` (was `static`); menu groups come from a
  layer's `group` (default: its kind), so other input layers can join *Inputs*.

## [0.19.2] — 2026-12-15

Globe viewers: local 3D tilesets as basemaps. Viewer only.

### Added
- Basemap kind `3dtiles` (`basemaps.json` / `basemaps.local.json`; DATA_FORMATS.md §6): an OGC 3D
  tileset (its `tileset.json` on the web, or a folder the replay server serves) chosen in the
  *Basemap* menu, drawn over the globe with the terrain chosen and an optional `base` imagery;
  heights `ellipsoid` (default) or `geoid`; the vertical offset is saved under its id and, in
  Giro3D, estimated from the tileset alone. Both engines (Giro3D `Tiles3D`, CesiumJS
  `Cesium3DTileset`). Engines may declare `allowsTerrain(name)` (the Terrain menu stays enabled
  under a tileset; not under the Google tiles). A local tileset's tiles get up to 2 GB
  (`?tilesmb=N`): 3d-tiles-renderer's default ~430 MB filled up over Luxembourg City and its
  textured buildings never loaded (only the grey coarse level).
- The offset estimate on 3D tiles uses the finest tiles hit (`finestSamples` in `offset.js`): coarse
  tiles sag or bulge by metres (Alzette, 3DGeo-Tiles: all tiles 45.2 m, tiles ≤ 4 m 47.8 m, the
  pipeline's anchor 47.9 m).
- A local tileset's attribution comes from its `attribution.json` (3DGeo-Tiles: products grouped by
  holder), else the first line of `ATTRIBUTION.md` that is not a heading or a "Licence:" line.
- CesiumJS: `basemapBounds` for local tilesets, and its height samples only under the tileset (outside
  it `scene.sampleHeight` hit the globe).
- Giro3D offset estimate on a local tileset: a tileset with a bare-earth layer (an external tileset in
  a folder named `terrain`, as 3DGeo-Tiles writes) is sampled on that layer alone, with the median
  (the finest tiles hit were otherwise roofs: buildings have small geometric errors at every level);
  finer tiles are loaded while sampling (error target 1 px); samplings run one at a time (an estimate
  still running when the basemap changed moved the camera under the next one); a camera move asked
  for during a sampling (*Home view*, a fly-to) is made when it ends instead of the old view coming
  back, and an offset typed meanwhile stays (the estimate is dropped); the sampling waits again
  while nothing is hit (a tileset just shown) and while the tiles hit still get finer (the wait could
  end between levels); a sampling for a basemap no longer shown stops at once with no heights (it
  went on over the new tileset, and the new basemap's estimate waited behind it: choosing the
  Alzette tileset during the start-up estimate gave 45.9 m on 4–16 m tiles), and the finer error
  target takes effect before the wait. Alzette: 48.0 m automatic (on ≤ 4 m tiles, about 2 min;
  also when the tileset is chosen during the start-up estimate), 47.9–48.0 m *From view* close
  up, the pipeline's anchor 47.9 m (was 45.2 m).
- CesiumJS: a local tileset's attribution in its credits while it is shown.
- `web_replay.jl --tiles NAME=FOLDER` (repeatable; `FLOODA5_VIS_TILES` for any server): the folder
  served at `/tiles/NAME/` (inside the folder only) and offered as `tiles-NAME` under *Local 3D
  tiles*, its attribution from the folder's `ATTRIBUTION.md`. `test/test_vis_server.jl`,
  `viewer-common/test/basemaps.test.js`.

## [0.19.1] — 2026-12-15

Globe viewers: vertical-offset diagnostics. Viewer only.

### Added
- *From view* beside *Estimate*: the offset estimated from the cells on screen and
  the basemap's tiles as loaded for the current view, without moving the camera
  (Giro3D: rays onto the view's 3D tiles; CesiumJS: `sampleHeight`).
- Diagnostics in the log after every estimate (`viewer-common/js/offset.js`): the
  spread of basemap − bed, a plane through the ground (the 30th percentile in
  4 × 4 blocks; its slope, the change across the samples and the spread left
  without it) and, in Giro3D, the samples by the geometric error of the 3D tile
  they came from. *Samples CSV* saves the samples; `__flooda5api.calibrate({view})`,
  `__flooda5api.offsetSamples()`, `status.calibration.diagnostics`.

## [0.19.0] — 2026-12-13

SGS momentum (Track M): momentum terms on SGS faces, opt-in (MINOR; `--sgs-momentum`, default `none`: results unchanged, bit-identical).

### Added
- `--sgs-momentum none|advection` (SGS, CPU backend; HYDRAULICS §9.8). `advection`: the convective momentum of the flow on every SGS face — the inflow momentum carried by the upstream faces of the cell behind the face (Perot cell vectors with the lever arm from the cell's wet centroid; after Stelling & Duinmeijer 2003), a momentum branch where the flow decelerates and an energy branch where it accelerates, the stored discharge kept as a velocity when the face's flow area changes ($`u\,\partial A/\partial t`$), and the critical-flow limit counting the velocity head. Ramped in over the first 5 cm of face depth. At `channel_constriction` the afflux is +0.176 m against Borda's +0.160 (the case's pass mark: Borda ±5 cm). No new carried state (the terms read the stored discharge and last step's face areas, already in the checkpoint): a checkpoint and `--restart` continue an `advection` run bit for bit. For `--restart` it is a scheme option (`RESTART_OPTION_CLASSES`): a restart may not change it. A form-loss-only variant (`loss`) was tried during development and dropped before release (about a fifth of the Borda head, slower dam breaks, Carlisle levels ~1.2 m high); a run, checkpoint or output naming it is refused with a message.
  **Known limitation (open follow-up):** `advection` loses head where a channel crosses the cells obliquely — `sgs_strip` (A5 res 18, in bank) +0.14 m, `oblique_channel` (25 m blocks) +0.16 m at 26.565° and +0.22 m at 45° above the runs without it; it therefore stays opt-in. Also open: with the flow path at the face's level (`--sgs-path face`, 0.17.0's default) the `channel_jump` chute stands 0.343 m, 14% over normal depth (0.313 m with `--sgs-path cell`); that check is an expected failure (the toe, 399.0 m against 404.5 m, and the depth below it pass).
- Cases `channel_transition` (a gradual contraction and expansion: the drawdown into the throat; TEST_CASES §2h), `channel_jump` (a hydraulic jump below a chute against Bélanger; §2i) and `dam_break_1d` (Stoker and Ritter dam breaks against the exact answers; §2j); `channel_constriction` gains the SGS `advection` run (§2g; its check: the afflux within 5 cm of Borda's) and is re-recorded (its other runs did not move; the 0.9.9 values in `cases/expected/v0.16.0/`); `carlisle_peak` gains the same run, and `carlisle_peak_fine` compares it with the 5 m runs (two new checks). Expected values of the new cases recorded on the Ryzen 9 9950X3D.
- `test/test_sgs_momentum.jl` (in `ci/run_tests.sh`): `none` bit-identical, still water at rest, the inflow momentum and the Perot reconstruction on strips, the velocity form of the stored discharge, mass conservation, the dam-break and constriction answers on small domains; `test/test_checkpoint.jl` gains an SGS `advection` configuration.

### Fixed
- `cc_profile` (`cases/scripts/channel_constriction_1d.jl`): the energy answers march the energy head itself, so a width that changes gradually between abrupt steps neither gains nor loses head (before, the head was recomputed from the level with each sub-step's width). `channel_constriction`'s expected values still match (its width is constant between the steps).

### Changed
- `test/test_swe_reference.jl` takes the Stoker answer from the shared `cases/scripts/dam_break_1d.jl` (same arithmetic).

## [0.18.1] — 2026-12-13

Fast start-up stage E: warm runs without the mesh file (PATCH; results bit-identical; prepared files are rebuilt once, layout 2).

### Added
- Fast start-up, stage E: a warm run makes no per-cell `A5Mesh` objects.
  The prepared file (`X.prep.h5`, `PREP_LAYOUT` 2; DATA_FORMATS.md §8) now
  also holds the mesh file's columns (`/mesh`: cell IDs, resolutions,
  centres, the polygons as offsets and flat coordinates, the static and list
  columns, neighbour lists slot for slot, the ID scheme and the `flooda5`
  metadata), keyed and checked as before (the mesh file's SHA-256, no mtime
  shortcut). A run on a loaded mesh it does not change (no `--dem`; no
  `--friction` re-saved with `--meshout`) whose prepared file is valid and
  has its cell order reads `/mesh` into a **`MeshData`** (`mesh/A5Grid.jl`:
  flat arrays in file order, about 150 B per cell against about 560 B for
  the `A5Cell`s) instead of the mesh file, and runs on it: friction and
  start-depth rasters, rain grids (`RasterCells`), `.bci` point and edge
  entries, `--bc-file`, the CRS operations, the output's `/mesh`, the
  checkpoint's mesh reference, the live globe viewers (CSR encoding straight
  from the flat arrays) and Makie (by duck typing: `mesh.cells[i]` is a view
  with `id`, `center_lon`, `center_lat`, `boundary`, `resolution`,
  `elevation`; `cell_ring(mesh, i)` gives a copy-free ring). The `A5Mesh` is
  loaded lazily, only where it is still needed: preparing a cell order the
  file does not have (or cannot read), DEM sampling, SGS table builds, a
  friction raster re-saved into the mesh, mesh generation and re-saves, and
  `--no-prep` / `--prep-rebuild` runs. Results unchanged, bit for bit
  (cold, warm and without the file; the output's `/mesh` included).
  Layout-1 files are rebuilt on first use (reason `layout 1 (this version
  reads 2)`). The preparing paths (`prepare_mesh`, the GeoParquet reader,
  the `A5Mesh` loader) are called dynamically (`invokelatest`), so a warm
  run does not compile them. Warm start, `-t 4`, `--meshload X --rainfall 10
  --sim-duration 1 --prep-file F` (the timing table's mesh load + flow
  initialisation, a first run in a fresh process; then a second run in the
  same process, compiled; peak RSS of the process): Carlisle res-20
  (472,681 cells) 8.8 → 4.4 s, compiled 5.9 → 1.9 s, 2.5–2.6 → 2.3 GiB;
  IGEO7 Alzette (893,375 cells) 11.0 → 6.6 s, compiled 7.6 → 3.0 s,
  4.4–4.6 → 3.3–3.5 GiB (a shared machine: ±1–2 s). Files: `/mesh` adds
  83 MiB (Carlisle, 388 → 471 MiB) and 174 MiB (Alzette, 873 → 1046 MiB),
  about 180–200 B per cell; a cold run reads the mesh file's columns again
  to write it (Alzette: writing 6.0 → 11.9 s). Tests: new
  `test/test_warm_mesh.jl` (CI): `MeshData` against `A5Mesh` (the `/mesh` round trip, cells, permutation,
  summary, lon/lat box, nearest cell, viewer payload, raster weights); no
  file, cold and warm runs identical with no `A5Mesh` built on the warm one
  (`A5Grid.A5MESH_BUILDS`) for standard with a `.bci` (point and edge
  entries), start depth, friction raster and a checkpoint (same mesh
  reference), `--bc-file` with a rain grid, SWE, SGS, a Cartesian mesh from
  a raster with nodata; the lazy paths (an unreadable variant, `--mesh-only`,
  friction re-saved), a layout-1 file rebuilt, a file without `/mesh`, and a
  live `--vis giro3d` warm run; `test/test_prepare_mesh.jl` writes a
  stand-in `/mesh` (its meshes have no file).

### Changed
- The output's `/mesh` writes its static variables and metadata attributes
  in name order (was the Dict's order), so it does not depend on how the
  mesh was read; `FO._write_mesh!` also takes the polygons as offsets and
  flat coordinates.

### Fixed
- The prepared file's builder digest no longer hashes `ENV`: a constant the
  walker took for a plain value (a singleton, `isbits`) whose `repr` is the
  process's whole environment, so code that reads `ENV` (now reached: the
  mesh reader) gave every process with another environment another digest
  and a rebuilt file. Singleton constants are skipped
  (`FloodA5Prep.builder_digest`); test in `test/test_warm_mesh.jl`.

## [0.18.0] — 2026-12-13

Boundary inputs: `--closed-boundaries` is the default the `.bci` and `--bc-file` entries are applied over (MINOR; results change only for runs combining them).

### Changed
- ⚠ `--closed-boundaries` is applied first, as the default for every boundary
  side, and the `.bci` entries (FREE points, `N`/`E`/`S`/`W` FREE ranges) and
  `--bc-file` features are applied over it. A closed domain with a `.bci` FREE
  range therefore drains through that range, as in LISFLOOD-FP (closed by
  default, the `.bci` opens). Until now `--closed-boundaries` came last and
  closed those sides again. Results change only for runs that combine
  `--closed-boundaries` with `--inflow-bci` FREE entries or open `--bc-file`
  features (USER_GUIDE.md §3.5; the old order in LEGACY.md §U3.5;
  `test/test_bci_edges.jl` E7).

## [0.17.1] — 2026-12-12

CI runs once per change (PATCH; no code or results change).

### Changed
- `.github/workflows/ci.yml` runs on pushes to `main` and on pull requests only. Before, a push to a `wp*`/`maint-*` branch with an open PR started two identical workflow runs (push and pull_request), each two jobs of about 80 min. A branch without a PR runs on request: `gh workflow run ci.yml --ref BRANCH`. CLAUDE.md and ARCHITECTURE updated.

## [0.17.0] — 2026-12-12

SGS stability (Track S): the flow-path geometry at the face's flow level ends the round-off checkerboard on rHEALPix; coordinate operations evaluated in Julia, so a mesh is the same on every machine (MINOR; ⚠ SGS results change).

### Changed
- ⚠ SGS flow-path geometry at the face's flow level (`--sgs-path face`, the new
  default; HYDRAULICS §9.2, §15.17, `LEGACY.md §H15.17`). The wetted fraction
  and wetted-area centroid of both cells of a face are taken at the face's flow
  level (the higher water level, which also sets the flow area), not at each
  cell's own level. Under the old geometry (`--sgs-path cell`, also `on`;
  0.7.0–0.16.x) a nearly empty sub-grid pit whose level swings from step to
  step swung its faces' path factor and length, and so the face rate that sets
  the global time step: on the rHEALPix Carlisle mesh one such cell set Δt in
  60% of the steps over 8–10 h, Δt oscillated with its 3-step cycle (0.26–1.18 s),
  and that modulation pumped the weakly damped grid modes into a lasting
  checkerboard on 5 of 12 meshes with seeded noise of 1e-8–1e-4 m on the DEM
  and on the mesh as built on one of two CPUs. At the face's level Δt is
  steady there (s.d. 0.006 s against 0.167 s) and all eight rHEALPix beds
  tried, seven of which checkerboarded, are smooth to 55.5 h (extrema
  0.0045–0.0056, storage 6.39963–6.39971e6 m³, 0.05% below the old geometry's
  smooth runs); so are seeded ensembles (±1e-6 m, two seeds each) on Cartesian,
  rotated Cartesian, H3 and rHEALPix. `--sgs-path cell` (or `on`) is the old
  geometry bit for bit; `off` is unchanged. Standard flow and SWE are bit-identical.
- ⚠ Pinned coordinate operations (0.13.0) are evaluated in pure Julia from
  their PROJ pipeline (`mesh/CRSEval.jl`, `--crs-eval julia`, the default; also
  `FLOODA5_CRS_EVAL`): Transverse Mercator (Poder/Engsager, as PROJ's `tmerc`),
  geocentric conversions, Helmert (position vector and coordinate frame) and
  Molodensky–Badekas shifts, unit conversions, axis swaps, push/pop. Within
  4e-9 m of PROJ for British National Grid, LUREF, UTM and NZTM, and the same
  bits on every machine (PROJ goes through the platform's libm and differed
  by up to 7 units in the last place between a Xeon E-2278G and a Ryzen 9
  9950X3D: 1,336 of 48,871 cell elevations of the rHEALPix Carlisle mesh, by
  ≤ 2e-12 m). A pipeline it cannot evaluate (grid shifts, other projections)
  goes to PROJ with a warning; `--crs-eval proj` is the former behaviour
  (`LEGACY.md §G4`). Meshes and runs record the evaluator with each operation
  (`crs_operations[].evaluator`). Meshes built from projected rasters move by
  ~1e-9 m in their cell geometry and by round-off in their elevations and SGS
  tables; rebuild them to match. The rHEALPix Carlisle SGS mesh now builds
  the same on the Xeon and the 9950X3D in every column (per-column hashes).

### Added
- `--dem-perturb E,SEED`: a deterministic uniform perturbation of ±E m on
  every valid DEM pixel as it is read (SplitMix64 from the seed), for
  round-off and sensitivity studies; recorded in the mesh's metadata
  (`dem_perturb`) and the output's options. `test/diag_sgs_roundoff.jl` uses
  it (was: a perturbed copy of the DEM) and takes `--run-args`, `--tag`,
  `--duration`.
- Track S diagnostics (`test/diag_sgs_roundoff.jl` on any mesh family, the SGS
  step spectrum at a run's state).
- Tests: `test/test_crs_eval.jl` (Julia against PROJ, fallback, the evaluator
  recorded, a fixed digest of BNG coordinates), `test/test_sgs_path_level.jl`
  (in `face` mode a face's geometry does not move with the lower cell's level;
  level water gives the same faces in both modes; option parsing).
  `test/test_wp4_stage2.jl` and `test/test_friction.jl` compare against the
  frozen reference steps under `--sgs-path cell`, the geometry they froze.
- Restart (0.16.1): `crs_eval` is a `:scheme` option and `dem_perturb` a
  `:mesh` one (`RESTART_OPTION_CLASSES`); a checkpoint written before 0.17.0
  compares as `sgs_path = cell` (its `true`) and `crs_eval = proj`, so it
  continues under `--sgs-path cell --crs-eval proj` and is refused under the
  new defaults (`test/test_restart.jl`).

### Re-recorded
- ⚠ Expected values of every case with SGS runs (`oblique_channel`,
  `planar_embankment`, `planar_wall`, `sgs_pool`, `sgs_strip`, `carlisle`,
  `carlisle_peak`, `mesh_families_carlisle`) and of the Carlisle cases, whose
  meshes are sampled from the BNG DEM (local-inertial and SWE move by ≤ 5e-5
  relative); old values in `cases/expected/v0.14.2/`. Every physical check
  passes; SGS levels and storage move by ≤ 0.05% at the runs' ends (A5
  Carlisle at the peak: 6.2461e6 against 6.2496e6 m³). `mesh_families_carlisle`
  checks rHEALPix SGS for smoothness again (`_MF_CARL_SGS_ROUNDOFF` is empty).
  The other cases are unchanged (checked with `--fresh`).

### Explored
- Courant 0.7 for SGS (55.5 h): A5 res 18 stays smooth with either path
  geometry (storage 0.7% below Courant 0.5's), rHEALPix checkerboards with
  either (0.46 of the wet cells local extrema). 0.5 stays the SGS default.

## [0.16.2] — 2026-12-11

Checkpoint/restart step 5: scenario branches from a checkpoint, `--restart-mode branch` (PATCH; existing runs unchanged).

### Added
- Scenario branches (design §3.1, §3.3, §3.6, §5 item 5; `docs/USER_GUIDE.md` §4.6a):
  `--restart FILE --restart-mode branch [flags…]` runs another scenario from a
  checkpoint's state. `RESTART_MODE_CLASSES[:branch]` allows the `numerics` (Courant
  number, Δt cap, source order: a warning), `scenario` (rain, point sources, inflows,
  `.bci`/`.bdy`, `--bc-file`, closed boundaries, friction — friction flagged as a
  physics change, a warning) and `statistics` classes besides `free`; the `scheme`
  class and the mesh are refused as before. The default mode stays `continuation`:
  any non-free change is refused, the message now naming `--restart-mode branch`.
  A branch that changes nothing is the continuation, bit for bit.
- The group rule (`FO.RESTART_FLAG_GROUPS`, `FO.restart_replaced_flags`;
  `FO.restart_argv(…; clear)`): a rain flag (`--rainfall`, `--rainfall-series`,
  `--rainfall-grid`) replaces the stored rain with its modifiers, a point-source flag
  (`--injection-point`, `--rainpoint`, `--inflow-point`) all stored point sources, a
  boundary flag (`--bc-file`, `--inflow-bci`, `--closed-boundaries`) the stored
  boundaries with `--inflow-bdy`, `--bc-epsg`. `--restart-clear rain,sources,boundaries`
  drops a group without a replacement.
- Piecewise mass balance: `vol_added(t) = vol_added(t0) + I(t) − I(t0)`
  (`_restart_input_offset`; `run_simulation!(…; vol_added_offset)`, also in the
  checkpoints a branch writes, so that a branch can be continued or branched again).
  Sources keep the event's clock. A continuation's offset is exactly 0.
- A ghost edge whose boundary condition differs from the checkpoint's starts with no
  momentum. Checkpoints record the ghost edges' boundary conditions
  (`/boundaries/ghost_bc`, outside `state_id`; `FO.checkpoint_ghost_bc`); from a
  checkpoint without them (0.16.0–0.16.1), every ghost edge is reset when a boundary
  option or file changed (a warning).
- Statistics: changed statistics options (`--flood-depth`, `--stats-interval`) start
  the restarted output's statistics with the state at t0; `--restart-stats reset` does
  so in any restart.
- The record: `/run/restart` `mode = branch`, dataset `changes` (key, class, parent,
  child, physics per changed option or input file), attrs `changed_classes`,
  `physics_changed`, `groups_replaced`, `groups_cleared`, `restart_stats`,
  `statistics_reason`, `vol_added_offset_m3`, `ghost_bc_changed`,
  `ghost_momentum_zeroed` (DATA_FORMATS §2). `--rerun` of a branch reproduces it.
- Checkpoints' `/mesh_ref` has `prepared_mesh_id` (the SHA-256 of the prepared mesh's
  key) when the run used a prepared mesh; a restart whose prepared mesh differs warns.
- Tests: `test/test_restart.jl` B1–B6 (design §4 C6).

## [0.16.1] — 2026-12-11

Checkpoint/restart step 4: `--restart`, an exact continuation from a checkpoint (PATCH; results unchanged).

### Added
- Checkpoint/restart, step 4 (design §2.2, §3.1–3.6, §5 item 4; `docs/USER_GUIDE.md`
  §4.6a): `--restart FILE [flags…]` continues the run a checkpoint was taken from,
  bit for bit as it would have gone on (same backend and precision; Float64 CPU and
  `ka-cpu` mix). The command line is the checkpoint run's (`FO.restart_argv`: its
  `argv`, or `argv_effective` when it was itself a restart) without the
  mesh-generation, output, checkpoint, prepared-mesh and start-depth flags, its
  inputs at their recorded paths, the mesh from `/mesh_ref` (its GeoParquet file, or
  extracted from the output that embeds it), and the flags given replacing their stored
  values. `--output` is required and new (not the checkpoint or its run's output);
  `--sim-duration` is the event's end time (after the checkpoint's t). The normal
  set-up runs without the start depth; the checkpoint's state, output position and
  raw statistics are restored (`_restore_state!`), and `vol_initial` is the event's.
- Checks (refused before any work unless noted): the checkpoint (format version,
  `complete`, CRC32c, `state_id`), the output and end time, the flow model, cell order
  and precision, the mesh file's SHA-256 against `/mesh_ref`; after the set-up, the
  mesh as the solver sees it (`geometry_id`, cell/edge/boundary-edge counts, cell
  order, `perm_crc`) and every resolved option and input file (SHA-256) by class.
  `RESTART_OPTION_CLASSES` (`boundaryinputs/restart.jl`) is the one table: `scheme`
  (refused), `mesh` (by `geometry_id`), `numerics`, `scenario`, `statistics`,
  `initial`, `free`; a continuation changes `free` only (end time, output, frame
  interval, backend, log, checkpoints, mesh embedding, viewer) — the rest is refused
  with every difference listed and "branches come in a later version". `--meshload`
  given with `--restart` is accepted when its geometry matches. Different code warns.
- The restarted output: frames after t0 only, on the uninterrupted run's schedule;
  `/statistics` continued (from the state at t0 for a parent without output);
  `/summary` `n_steps` and volumes of the whole event (mass balance included),
  `n_frames` and wall times of this file, `restart_t0`, `n_steps_segment`; `/initial`
  the state at t0 (`source = restart`, attr `t`); `/run/restart` (checkpoint,
  `state_id`, the parent's `run_uuid`, t0, step0, `frame_count0`, mode, the segment's
  start values, the overrides, the parent's run record; `FO.write_restart!`,
  `FO.restart_info`, in `run_info` as `restart`); `/run` attr `argv_effective`. The
  checkpoint is an input (`--restart`, never embedded, attr `state_id`): `--rerun` of a
  restarted output restarts from it and refuses a checkpoint that holds another state.
  Checkpoints written by a restarted run have `parent_state_id`.
- `FA.restart_frames`, `FA.stitch_restart(parent, child, var)` (`analysis/restart.jl`):
  the parent's frames up to t0 and the child's — the uninterrupted series.
- `test/test_restart.jl` (CI; design C2, C5): the continuation equals the run after t0
  (standard and SWE; frames, statistics, summary), `--rerun` of it, a restart of a
  restart, damaged and edited checkpoints, the refusals, a code-version warning, a
  checkpoint of a run without output; `test/analysis/test_restart.jl`.
- `run_flood_model(; restart = path)` for Julia callers (the options are theirs to
  give; the same checks).

### Changed
- CI: the job time limit is 150 minutes (was 90); the suite takes 60–85 minutes.

## [0.16.0] — 2026-12-11

Vertex matching between neighbouring cells (MINOR, result-changing on meshes whose copies of a
vertex straddle a rounding half-point: some A5 meshes; every registered case and every DGGS,
planar and Cartesian mesh checked is bit-identical).

### Fixed
- ⚠ **A face between two neighbours could be a wall, or get the wrong width** (Paper 1 F2).
  - A5 polygons are computed per cell, so two cells' copies of a vertex differ by round-off
    (up to 1.1e-13° measured). Faces were found by matching vertices rounded to 1e-9°; copies
    on either side of a rounding half-point got different keys, and the face was found with
    one vertex.
  - When that vertex came first in the polygon, its closing repeat matched again: a face of
    zero length, a **wall between two neighbours** (width 0). Otherwise no face was found and
    the width fell back to √(cell area).
  - The diamond stencil split the vertex into two records with too few cells each (distance
    average fallback; 50% error on a linear field at that face).
  - Now a repeat of a matched vertex is not a second vertex, and when fewer than two
    vertices match by key, copies within `A5Grid._VERTEX_TOL` = 1e-12° match
    (`A5Grid._shared_edge`). The diamond's vertex table merges such copies the same way
    (`DiamondFlux._vertex_canon`). A face with two vertices matched by key is found as
    before.
  - Found by Paper 1's T1 on an 18 462-cell A5 mesh (res 19): two faces, one wall (8.76 m
    side) and one at 11.15 m instead of 9.37 m. About one affected vertex per 2·10⁴ A5
    cells; DGGS and planar generators snap copies to one, so their meshes are unaffected.
  - The model state built from 54 meshes is bit-identical except on that A5 mesh: A5,
    Cartesian, rotated Cartesian, hexagons, Voronoi (graded, stepped, jittered), triangles,
    H3, IGEO7, ISEA3H, HEALPix and rHEALPix at 10 and 22 m, the Carlisle A5, Cartesian and
    mesh-family meshes, and the channel-series meshes.
  - `test/test_vertex_match.jl` (CI): `_shared_edge` with copies across a half-point (also
    with the closing-repeat case), and a mesh with one copy moved across a half-point giving
    the same faces and diamond table as without.
  - The prepared-mesh file's builder digest covers this code: files written by 0.15.x are
    rebuilt on first use. MESHES §1 rule 1.

## [0.15.2] — 2026-12-11

Paper 1 Phase 2: tests, analysis and a benchmark case (PATCH: default results unchanged; every
registered case is bit-identical to its recorded values).

### Added
- **Face-gradient exactness on every mesh family** (Paper 1 T1):
  - `FA.gradient_errors` (errors of a face-normal gradient against exact values, by
    non-orthogonality angle) and `FA.observed_order` (`analysis/face_gradients.jl`).
  - `test/face_gradient_lib.jl`: the solver's two-point, WLSQ-skew and diamond face
    gradients on any mesh for a manufactured field.
  - `test/test_face_gradient_families.jl` (CI) checks a linear field on 14 families at the
    equator. The diamond is exact to round-off; WLSQ-skew is exact to the local frames'
    consistency (~1e-8); two-point is exact only on orthogonal meshes and is bounded by
    |∇η| sin θ_f elsewhere. HYDRAULICS §7.2.
- **Frozen-coefficient isotropy on every mesh family** (Paper 1 T2):
  `test/test_frozen_isotropy_families.jl` (CI) runs the test of `test/frozen_isotropy_lib.jl`
  on the same 14 meshes. `--scheme recommended` is isotropic on all of them (deflection
  ≤ 0.001°, conductance ratio 1.0000); `--scheme legacy` is biased by 5–25°. The meshes
  are shared through `test/family_meshes_lib.jl`. HYDRAULICS §7.4.
- **Lake at rest and closed-domain mass on every mesh family** (Paper 1 T3):
  - `test/conservation_lib.jl`: `lake_at_rest` (a still surface over an uneven bed with a
    dry island) and `closed_sloshing` (a tilted surface in a closed domain), with the
    solver's own step and Δt; `conservation_rows` gives one row per mesh × scheme.
  - `test/test_conservation_families.jl` (CI) runs them on the 14 meshes. Every scheme
    keeps the volume to round-off (≤ 7e-16 relative) and no cell goes negative. Under
    `--scheme recommended` the lake stays at rest (≤ 7e-15 m, ≤ 9e-11 m²/s) and the
    island stays dry.
  - `--cfl-mode legacy` (√area, used by `--scheme legacy`) is unstable on triangles at the
    default Courant 0.7: round-off grows until the lake moves by 0.7–0.9 m. It holds at 0.3.
    HYDRAULICS §5, §11.4.
- **Reduction to Bates et al. (2010)** (Paper 1 T11):
  - `test/bates2010_reference.jl`: a stand-alone implementation of Bates et al. (2010)
    eq. 9 on a rectangular grid (θ < 1: de Almeida et al. 2012), with no FloodA5 code.
  - `test/test_reduction_bates.jl` (CI; the comparison in `test/reduction_bates_lib.jl`): on
    orthogonal Cartesian meshes the diamond
    stencil is the two-point one. `--scheme legacy --q-centre-theta 1 --limiter positivity`
    matches the reference to 7e-15 m over 500 steps (so does `--limiter legacy` there,
    whose donor caps do not bind in that problem; they do on a fast front, N2).
  - With θ = 0.9, FloodA5's friction term uses the centred discharge where de Almeida
    et al. use the face's own: a 4e-5 m difference, round-off once the reference does
    the same. HYDRAULICS §1, §8.2.
- **Planar-front harness** (Paper 1 N2):
  - `FA.planar_front_depth`, `FA.planar_front_position` and `FA.front_metrics`
    (`analysis/front.jl`): the analytic wave of Hunter et al. (2005) (Bates et al. 2010,
    Test 1), depth errors and the 1 cm front's position, straightness and angle.
  - `test/planar_front_lib.jl`: the front at any angle on any mesh, with the analytic
    solution held on a frame of cells along the domain edge. No solver change.
  - `test/test_planar_front.jl` (CI): recommended on five families at 0°–45° (mean
    error ≤ 1.4 cm, front within 1.6 cells, angle ≤ 1°). Legacy lags by 1–6 cells at
    Courant 0.7 because its donor caps bind. HYDRAULICS §1.
- **Graded and mixed-resolution Voronoi meshes** (Paper 1 N3):
  - `mesh/mesh_families.py voronoi --dx-fine F [--refine-bbox …] [--grade-width W]`:
    a smooth gradation (generator density 1/dx², density-weighted Lloyd) or an abrupt
    change (two lattices meeting along a line). No hanging nodes; the options are kept
    in the mesh metadata. MESHES "Mixed resolution".
  - `test/family_meshes_lib.jl` gains four of them (r = 2 and 4, graded and abrupt), so
    T1, T2 and T3 run on them too, and all pass.
  - `test/planar_slope_lib.jl`: a CI-sized planar slope on any mesh.
  - `test/test_mesh_families_n3.jl` (CI) checks the generator, the planar slope (plume
    direction ≤ 0.8° across the patch) and the planar front across a 4:1 change
    (angle ≤ 1.9°).
- **Mesh quality for a table** (Paper 1 Table 2): `FA.mesh_quality` adds the valence's
  mean and range, ℓ = 4A/P (smallest, median, largest), the shape factor ℓ/√A and the
  95th-percentile skew. `FA.quality_row` gives one flat row per mesh. MESHES §3.
- **EA benchmark Test 4** (Paper 1 N8): the case `ea_test4` (full tier, TEST_CASES §9).
  - Néelz & Pender (2013, EA report SC120002): a flood spreading over a flat
    1 × 2 km floodplain from a 20 m³/s trapezoidal inflow. Run on the report's 5 m grid
    and on A5 res 20, hexagons, Voronoi and Delaunay triangles at that cell size.
  - Everything is taken from the report (the EA data files were not used: licence
    unchecked). It is checked against the range of the 17 published packages, read off
    the report's figures.
  - Levels at 4 h and speeds at 2 h are inside that range on every mesh, and the meshes
    agree within 6 mm. The flood reaches point 1 (50 m from the inflow) ~4 min earlier
    than the published curves; from 200 m on it arrives within their range.
  - `FA.point_cells`, `point_value`, `point_series`: values at a gauge (the cells
    within 0.75 cell sizes of it).
  - The mesh-family preparation `_mf_mesh` moved to `cases/registry/_mesh_common.jl`
    and takes a cell size.

### Fixed
- **The channel cases run with `--info-steps 50`** (`channel`, `channel_series`,
  `mesh_families_channel`).
  - Their `outflow` metric is read from the log's mass-balance lines (`FA.log_outflow`).
  - Since 0.10.1 the default is a line every 1000 steps, so the 900 s window often held no
    line (NaN) or different samples.
  - Found by checking 0.12.0's standard tier on the 9950X3D against the 0.10.0 values:
    every other metric of every case matched exactly.
  - Flow results are unchanged and the recorded values still hold.
- **The run summary's mass-balance table no longer prints "km³" for thousands of m³.**
  It printed 4000 m³ as "4.0 km³", which reads as cubic kilometres. Volumes of
  10³ m³ and more now read "4.0 × 10³ m³". Log text only (`test/test_info_steps.jl` I4).

## [0.15.1] — 2026-12-11

The live globe viewer on large meshes (PATCH; results unchanged).

The live globe viewer on large meshes (`--vis giro3d|cesium` during a run;
`projectinstructions/FloodA5_LargeMesh_Viewers_2026-12.md` §4, branch
`wpv-live-large`). Results unchanged (bit-identical: the viewer only reads
the state). Without the model (`test/vis_live_large.jl`, 50 ms steps): at
10.6M cells a frame's sync and push 0.38 → 0.14 s and frames paced to
2.6–3.3 s, the page's first frame 78 → 27 s after it is opened (it no
longer waits on a server that cannot answer), `/api/info` 2.7 → 0.7 step
lengths; at 4.68M the viewer's share of the loop 19 → 8 % with a page
connected and 21 → 3 % without one. Numbers in GLOBE_VIEWERS.md
"Measurements".

### Added
- `--open`: with `--vis cesium|giro3d`, open the viewer in the default
  browser once the server listens (as `web_replay.jl --open`; dropped by
  `--rerun`). `VisualisationServer.open_browser`.
- `test/vis_live_large.jl N`: the live viewer on a synthetic N-cell mesh
  without the model (a set-up that never yields, then busy steps that push
  frames; `--legacy` for the path before; `--smoke` runs `smoke.mjs --mem`
  against it). Numbers in GLOBE_VIEWERS.md "Measurements".
- `test/test_vis_live_pacing.jl` (CI): no frames without a viewer, the
  interval follows a (fake) cost, the budget's floor, the live variables,
  `listen!`, and `/api/info` latency on a busy loop (below 2 step lengths).

### Changed
- Live: the server is made at start (its port checked) but listens, and its
  address is printed, only once the run is set up, just before the time
  loop (`start(; listen = false)`, `listen!`): during set-up nothing could
  be served, so a page opened early waited minutes on large meshes. The
  handlers' code is compiled before it listens (`_warm_up`).
- Live frames only while a viewer is connected (a WebSocket client; the
  first frame always, one at once when a viewer connects), and paced by
  their cost: the run reports each frame's sync and push time
  (`frame_cost!`) and frames come at least cost / 5 % apart
  (`FLOODA5_VIS_OVERHEAD`), never more often than `FLOODA5_VIS_INTERVAL`;
  the log says when the spacing grows, `/api/info` gives `frame_interval`.
- On a device a live frame copies only what the viewer reads: the depth and
  the discharges the speeds come from (`_device_sync_vis!`: half the arrays
  of a full sync), through reused host buffers in Float32 runs; other
  readers of the host state sync fully as before.
- On meshes above 1M cells live frames carry depth and speed only (the
  hazard inputs; `FLOODA5_VIS_VARS=all|hazard` decides), and the wetted
  fraction is computed only when sent.
- The live frame budget keeps at least 16 frames (`FLOODA5_VIS_MIN_FRAMES`;
  warned once when they exceed `FLOODA5_VIS_BUDGET_MB`) and, when over it,
  drops the interior frame closest in time to its neighbours (was: every
  second frame).
- The time loop yields four times between steps (`pump!`; was once): a
  request now waits about one step instead of about four.
- Viewer: a frame dropped from a live run while it loads is skipped quietly
  (it gave "Render failed: … reading 'id'"); above 3M cells the page says
  it is loading a large mesh before the download (above 8M: the memory it
  needs, and that level of detail is not built yet).

## [0.15.0] — 2026-12-11

Fast start-up stage C: the prepared mesh kept in a file beside the mesh, `X.prep.h5` (MINOR: a new file, written by default next to GeoParquet meshes; results unchanged).

### Added
- Fast start-up, stage C: the **prepared mesh** kept in a file beside the
  mesh (`X.parquet` → `X.prep.h5`; `io/FloodA5Prep.jl`,
  `mesh/prepare/prepared_file.jl`; DATA_FORMATS.md §8, USER_GUIDE.md §2.4).
  What `prepare_mesh` computes — cell areas, the edge and ghost-edge
  geometry, connectivity, WLSQ and momentum weights, the CFL length, the
  diamond table and the SWE face geometry — is written by the first run on a
  mesh and read by later runs instead of being computed again; the options'
  part (`assemble_state`) runs as before. Results unchanged, bit for bit (with
  or without the file, cold or warm). **New files are written next to mesh
  files by default** (git-ignored: `*.prep.h5`): by a run on a mesh saved as
  GeoParquet, by mesh generation to a `.parquet` file and by
  `--meshload X --mesh-only` (which builds or refreshes it and exits). The
  file is used only when its key matches: the SHA-256 of the mesh file's
  bytes (shared with the output's `/mesh/source`), `PREP_LAYOUT`, the Julia
  version, the cell order (`spatial` or `file`, a group each, written when
  first needed) and a **builder digest** — the SHA-256 of the source of
  `prepare_mesh` and of every function of the code base it reaches, followed
  through the lowered code (closures, keyword bodies, constructors,
  `Module.f`), with the constants they read; any edit to that code makes
  older files misses. A run also checks that the file's cells are the mesh's.
  A miss is logged with its reason and the file rewritten atomically
  (`.tmp-<pid>` and a rename; the other cell order carried over); if it
  cannot be written or renamed (read-only folder; Windows, another process
  reading it), the run warns and goes on in memory. Flags `--prep auto`
  (default) `| off | rebuild`, `--no-prep`, `--prep-rebuild`,
  `--prep-file FILE`; `run_flood_model(; prep, prep_file)`. `--rerun` drops
  them (a rerun prepares its extracted mesh afresh). The run record gets
  `prep_status` (`hit`, `built`, `memory`, `off`), `prep_path`,
  `prep_variant`, `prep_reason`, `prep_seconds`, `prep_mesh_sha256`,
  `prep_builder_digest`, `prep_layout` (`/run` attributes). The run still
  loads the `A5Mesh` (stage E removes that). Flow initialisation, `-t 4`
  (`--meshload X --rainfall 10 --sim-duration 1`): Carlisle res-20
  (472,681 cells) 14.1 s without the file, 22.6 s cold (building and
  writing it, 4.8 s), 4.1 s warm (3.5 s of it reading the file, checksum and
  digest included); IGEO7 Alzette (893,375 cells) 36.0 / 46.2 / 6.7 s. Files:
  388 MiB and 873 MiB for one cell order (about 0.9–1 KB per cell, beside
  68 MB and 98 MB mesh files). Tests: `test/test_prepare_mesh.jl`
  T1 now also assembles every state from the prepared mesh written and read
  back (equal to the frozen reference bit for bit; the adjacency and diamond
  vertex Dicts by contents — `state_digests_unordered`, as a rebuilt Dict
  need not iterate in the same order, which nothing reads); new
  `test/test_prepared_file.jl` (CI): no file, cold and warm runs identical
  (standard, SWE, SGS, a mesh generated in the run, `--rerun`), mesh
  generation and `--mesh-only` writing it, invalidation (changed mesh file,
  digest, checksum, layout, a truncated or foreign file, an unwritable
  location, a file held open, two processes rebuilding it at once) and the
  digest following code edits.

## [0.14.4] — 2026-12-11

Checkpoint/restart step 3: the flags that write checkpoints, `--checkpoint-every` and `--checkpoint-at` (PATCH; off by default, results unchanged).

### Added
- Checkpoint/restart, step 3 (design §2.3, §2.4, §3.1, §5 item 3; `docs/USER_GUIDE.md`
  §4.6a): the flags that write checkpoints, off by default. `--checkpoint-every DUR`
  (wall clock, `N[s|m|h]`, counted from the end of the previous write): one file,
  replaced at each write (`kind = interval`, `sequence` 1, 2, …), and once more after
  the last step, before the end-of-run frame (`kind = end`). `--checkpoint-at T1,T2,…`
  (simulation times, `N[s|m|h|d]`): at the end of the first step with t ≥ Tₖ — the step
  is not shortened — a file each, `<stem>_t<Tₖ in s, zero-padded to 6 digits>s.ckpt.h5`.
  `--checkpoint-path P`: the `every` file and the `at` stem (default `<output>.ckpt.h5`;
  required without `--output`). Refused before any work: a checkpoint path equal to the
  output or an input file, no output and no path, `--checkpoint-path` alone, a malformed
  time, and a mesh generated by the run that is neither saved (`--meshout FILE.parquet`)
  nor embedded in the output. A write that fails is a warning and the run carries on. Each write is
  logged (kind, t, step, path, size, seconds). The output records the options and a
  `run_uuid` in `/run` (shared with its checkpoints) and the files written in
  `/summary` (`checkpoints`, `checkpoint_writes`, `checkpoint_failures`); `--rerun`
  drops the checkpoint flags (`FO._DROP_FLAGS`). Results are unchanged: a run with
  checkpoints is bit-identical to one without. `run_flood_model` keywords
  `checkpoint_every`, `checkpoint_at`, `checkpoint_path`, `checkpoint_clock`;
  `_CheckpointPlan` (the `run_simulation!` callback; `_checkpoint_start!` before the
  first step). `test/test_checkpoint_cli.jl` (design C3).

## [0.14.3] — 2026-12-11

Checkpoint/restart step 2: the checkpoint file format (PATCH; no flags yet, results unchanged).

### Added
- Checkpoint/restart, step 2 (`projectinstructions/FloodA5_Checkpoint_Design_2026-12.md`
  §2, §5 item 2; no flag yet, results unchanged): the checkpoint file, format
  "FloodA5 checkpoint" 1 (`io/FloodA5Checkpoint.jl`, part of `FO`; `docs/DATA_FORMATS.md`
  §2b). `FO.write_checkpoint(path, snap; kind, sequence, run, inputs, mesh_ref, …)`
  writes a `_snapshot_state` snapshot in simulation cell order — the solver's arrays
  in its precision (Float32 when exact), volume and clamping in Float64, the raw
  statistics, NaN/−Inf as they are — with a CRC32c per dataset, all-zero arrays
  left out (`zero = 1`), a `state_id` (SHA-256 over the datasets' CRCs, t, step and
  the carried sums) and `complete = 1` set last; it writes `PATH.partial` and renames
  it over `PATH` (a failed rename keeps the previous checkpoint and warns).
  `FO.read_checkpoint(path)` returns the snapshot for `_restore_state!` and refuses
  (`FO.CheckpointError`) incomplete files, another format version, a damaged dataset
  or a `state_id` that does not match; `FO.checkpoint_info(path)` gives the rest. The
  mesh is referenced (`/mesh_ref`): `_ckpt_mesh_ref` and `_geometry_id` (CRC32c over
  the cells, edges, ghost edges and SGS tables in simulation order) — recorded now,
  checked by `--restart` later. `test/test_checkpoint_file.jl`: through the file, a
  restart equals the uninterrupted run bit for bit (standard, SGS, SWE Float32), the
  atomic overwrite and the refusals, Float32 dataset types. `FO._write_run!` takes
  inputs with their size and sha256 already worked out (`FO.input_records`).
  New dependency: the CRC32c standard library.

## [0.14.2] — 2026-12-10

Checkpoint/restart step 1: the model state saved and restored in memory (PATCH, bit-identical; no file or flag yet).

### Added
- Checkpoint/restart, step 1 (`projectinstructions/FloodA5_Checkpoint_Design_2026-12.md`
  §5 item 1; no file and no flag yet, results unchanged): `_snapshot_state` gathers
  everything a run carries from one step to the next — t, step, the applied source
  volume, volume, depth, the edge momentum (standard `flux`, SGS `flux_Q` and the
  faces' flow areas `face_A`), the cell discharge vectors, the ghost edges' momentum,
  the outflow and SWE clamping totals, the output's frame schedule and the raw
  statistics accumulator — and `_restore_state!` puts it back into a freshly set-up
  state (SGS: the face areas after `_workspace!`, the cell → edge index built, so the
  first Δt is the one the run would have taken). `run_simulation!` takes `resume`
  (go on from a restored state), `checkpoint` (a callback at the end of every step,
  and once more before the end-of-run frame and statistics, with a function that
  takes the snapshot; a device run is synced for it, SGS face areas included:
  `_device_sync_ckpt!`) and `clock`. Rain (series and grids) is a pure function of
  t: nothing to save. `test/test_checkpoint.jl`: a run restored half-way equals the
  uninterrupted run bit for bit (standard, SGS, SWE; CPU, KernelAbstractions CPU in
  Float64 and Float32; sources before and after the fluxes; rain series, grids, a
  start depth).

## [0.14.1] — 2026-12-10

Fast start-up stage B: set-up split into a mesh-only part and an option-dependent part (PATCH, bit-identical).

### Changed
- Start-up (fast start-up plan, stage B): `initialise_flow_model` is now
  `prepare_mesh(mesh)` then `assemble_state(pm, method; options…)`
  (`mesh/prepare/prepared_mesh.jl`). `prepare_mesh` computes everything that
  depends on the mesh alone, for its cell order, as a `PreparedMesh` of plain
  arrays: cell IDs, areas, adjacency, the edge geometry, the ghost-edge
  geometry (with the interior neighbour of both `--open-boundary` rules, the
  nodata-closed sides and, on a mesh with SGS tables, the ghost faces' SGS
  slots, slopes and sills), connectivity, WLSQ and cell-vector weights, the
  CFL length, and the diamond table and SWE face geometry when the options
  use them. `assemble_state` does the option-dependent O(n)/O(edges) passes
  (Manning's n, sills, Q-centring orientation, ghost sills and BCs, SGS
  tables, SWE boundary arrays). One `PreparedMesh` can be assembled with any
  options; it is the content of the prepared-mesh file of stage C. The
  ghost-edge and SWE builders are split the same way (`_build_ghost_geometry`
  / `_assemble_ghost_edges`, `_swe_face_geometry` / `_swe_work`), the edge
  list into `_build_edge_geometry` and `_edge_sills`; the old entry points
  remain. Results bit-identical: the state equals that of a frozen copy of
  the previous code (`surfacewater/reference_init.jl`) bit for bit — new test
  `test/test_prepare_mesh.jl` (A5, Cartesian with NaN cells and with nodata
  dropped or kept, Voronoi, Delaunay triangles, SGS; every scheme, both cell
  orders, both open-boundary rules, every Q-centring mode, friction columns
  and rasters, SWE). Nothing changes on the command line.

## [0.14.0] — 2026-12-10

LISFLOOD-FP `.bci` edge entries on any mesh (MINOR: results change for `.bci` files with `N`/`E`/`S`/`W` entries, which were skipped before; every other run is bit-identical).

### Added
- ⚠ LISFLOOD-FP `.bci` edge entries (`N`/`E`/`S`/`W` with a range of x for
  N/S, y for E/W; `boundaryinputs/boundary_conditions.jl`
  `apply_bci_edge_entries!`). They were warned and skipped; a `.bci` file with
  such entries now changes the run's boundaries (e.g. `N 75641 75666 FREE`
  opens that stretch of a catchment's closed nodata outline). On any mesh an
  entry selects the boundary sides whose outward normal is within 80° of its
  direction, whose extent along the axis overlaps the range, and that are on
  the domain's outer edge in that direction (no boundary side beyond their
  midpoint: not a bay the domain overhangs, nor a nodata hole) — in the
  `--bc-epsg` CRS (the sides transformed with the CRS's one operation) or
  lon/lat. `FREE` opens them, `CLOSED` closes them, `QFIX`/`QVAR` (per unit
  width, m²/s, as LISFLOOD-FP) close them and add q × the length each cell's
  sides cover along the range as a source in that cell; `HFIX`/`HVAR` are
  warned and skipped as for points. Each entry's selection is logged (sides,
  cells, width, extent); an entry that selects nothing is warned
  (DATA_FORMATS.md §3.3, USER_GUIDE §5.6; `test/test_bci_edges.jl`).

### Changed
- `parse_bci_file`: an edge entry keeps its range as `x1`–`x2` (N/S) or
  `y1`–`y2` (E/W), the other coordinates NaN (was columns 2–3 as a point);
  `bci_edge_range`.
- The start-of-run source list and the per-step source log list the first
  20 / 8 sources (an edge inflow is a source per cell).
- Replay viewers: a run with edge inflows reports its inputs as not rebuilt
  (the inflow depends on the mesh's boundary sides).

## [0.13.3] — 2026-12-10

### Added
- Globe viewers (both engines): *Flow* in the Layers panel, particles moving with
  `vel_u`/`vel_v` that leave fading white streaks on the water surface. It is off by
  default, has *Density*, *Speed-up* and *Trail* sliders, and works paused, during smooth
  playback, live and with local files. It is disabled without velocities or for
  statistics. Particles start only in the view (density relative to the wet area in view,
  at most 64 times the whole-domain density), so close-ups get denser streaks. The box and
  the sliders are remembered in the browser. Shared logic in `viewer-common/js/flow.js` (CPU advection, tested in
  `test/flow.test.js`) and `js/flowctl.js`; one trail layer per engine
  (`*/js/flowlayer.js`). Scripts: `__flooda5api.flow.set/state`. USER_GUIDE §6.2;
  costs in GLOBE_VIEWERS "Measurements".

## [0.13.2] — 2026-12-10

Boat v2 (globe viewer, Giro3D boat mode; stage-3 plan R1–R4, decisions
2026-12-02 and 2026-12-09). Viewer only: runs and results unchanged.

### Added
- **The rescue RIB**, built in code, replaces the Kenney speedboat: a deep-V
  hull lofted from cross-sections, the safety-orange collar swept along a U,
  a black rubbing strake, centre console with windscreen and wheel, jockey
  seat, A-frame with a blue light, and an outboard engine and propeller as
  their own nodes; physically based materials lit by an environment map of
  their own (no scene lights); ~17.6k triangles, 5.5 m × 2.3 m
  (`BOAT_DEFAULTS` length and beam; were 4.4 m × 1.9 m, the hull's sample
  points too). Geometry in `viewer-common/js/boat-geometry.js` (pure,
  `test/boat-geometry.test.js`: size, closed collar, normals, mask), the
  three.js nodes in `giro3d/js/rib.js`. The Kenney files
  (`visualisation/giro3d/models/`) are removed.
- The water is kept out of the hull: a depth-only mask at the collar's top,
  drawn after the boat and before the (transparent) water.
- Effects (`viewer-common/js/boat-effects.js`, pure, `test/boat-effects.test.js`):
  the outboard turns with the helm (±30°), trims out when planing and tilts
  up in shallow water or aground; the propeller turns with the throttle; the
  hull trims bow-up with speed (most at the hump) and heels into turns; a
  wake on the drawn water (`giro3d/js/wake.js`) — a foam band from the stern
  widening and fading over 20 s, and at speed the two Kelvin arms (19.47°,
  placed at speed × age × tan 19.47° from where they were made) — that drifts
  with the current and follows the water level and smooth playback's blend.
- Engine sound, synthesised with Web Audio (`viewer-common/js/boat-sound.js`),
  pitch and loudness with the throttle; **off by default**, switched on in the
  boat read-out or with M (browsers start audio only from a user's gesture).

### Changed
- ⚠ Boat on SGS runs: where a sub-grid cell's water level is below its mean
  bed (a channel narrower than the cell), the boat now floats at that level
  (it was refused there: `aboveBed` is gone); the start cell is the nearest
  with 0.5 m of water, such channels included (decision 2026-12-02).

### Fixed
- Giro3D's "Invalid near plane distance: NaN" while the boat is out: the
  engine sets `View.minNearPlane` only from a finite camera altitude and
  resets a non-finite `camera.near` (a NaN there is kept by
  `Math.max(near, NaN)` and reported at the next update); the boat is hidden
  until first placed and never moves the camera to a non-finite position.
  (Not reproduced headless while fixing: the guards cover the only path to a
  NaN near plane we found.)

## [0.13.1] — 2026-12-10

Globe viewers on large meshes, clean-up (branch `wpv-large-1`; stages 0–1 of
`projectinstructions/FloodA5_LargeMesh_Viewers_2026-12.md`). Viewer and replay
server only: results, the protocol and every payload are unchanged
(byte-identical, tested). At 10.6M cells (Giro3D, replay): first frame
109 s → 27 s, browser memory 15.1 → 6.0 GB; numbers and commands in
GLOBE_VIEWERS.md "Measurements".

### Added
- `test/vis_large_fixture.jl N`: an output of N square cells for the viewers
  at scale (`--bench`: load and mesh-encoding times);
  `viewer-common/tools/bench_geometry.mjs`: the browser's mesh work in node;
  `smoke.mjs --mem`: page and browser-process memory.
- A size guard: above 3M cells the viewer warns of the memory a surface takes
  and starts with the bed off (shown on request).
- Frame caches bounded in bytes: the page and its local-file worker 512 MB
  (`?cachemb=N`), the replay server 1 GB (`FLOODA5_VIS_CACHE_MB`).

### Changed
- Giro3D: water and bed share one geometry; from 1M cells its CPU copies are
  dropped once on the GPU. CesiumJS: the bed's model is built when it is
  first shown, the surface straight into its GLB, given as bytes (no blob).
- Typed arrays and selection for the colour-range quantiles and the median;
  cell centres without per-vertex arrays; the cell locator (hover,
  right-click) a CSR grid built on the first pick. Same answers (tested
  against the code they replace).
- The replay server encodes the mesh from CSR arrays into one buffer
  (10.6M cells: 28 s and 10 GB allocated → 1.5 s and 1.7 GB) and answers
  frames and statistics without copies.
- Local files: the mesh is read in slices and handed to the page without a
  copy; cell ids and centres are read per cell when asked for.

## [0.13.0] — 2026-12-10

One coordinate operation per CRS for a whole mesh or run (MINOR, result-changing for meshes built or sampled from rasters whose CRS PROJ cannot identify, e.g. the Alzette GeoTIFFs; such meshes should be rebuilt. BNG/Carlisle and every registered case are bit-identical).

### Added
- **The operations are recorded**: mesh metadata `crs_operations` (a JSON array: CRS, WKT2,
  operation, PROJ pipelines both ways, accuracy, area of use, the extent chosen for; DATA_FORMATS
  §1), registered again when a mesh is loaded; the output's `/run` attr `crs_operations` and
  option `crs_op`, registered again by `--rerun`. `--crs-op pinned|per-point`.
- Tests: `test/test_crs_ops.jl` (CI): a seamless raster-aligned mesh from an EPSG:2169 raster
  straddling 49.44° N (row-to-row area change 4e-8; per point 5.9), round trip to the pixel
  centres, a lon/lat mesh sampling the right pixels, agreement with pyproj's best operation
  (< 1e-9°), BNG bit-identical both ways, records, save/load and `--rerun`.
  `test/diag_crs_seam.jl` (the Alzette numbers above).

### Changed
- ⚠ **One coordinate operation per CRS** (`mesh/CRSOps.jl`; `A5Grid.to_wgs84!`, `from_wgs84!`,
  `pin_crs_op!`, `CRSOp`). GDAL/PROJ chose the datum transformation *per point*, by area of use.
  For LUREF / Luxembourg TM (EPSG:2169) the transformations to WGS 84 cover lat 49.44–50.19; when
  PROJ does not identify the raster's CRS with EPSG:2169 (the Alzette LiDAR DEM's GeoTIFF names it
  "LUREF / Luxembourg TM + NG95 height"), points south of 49.44° N got a ballpark transformation
  with no datum shift, ~150 m (105 m W, 117 m S) away. Now every CRS ↔ WGS 84 transformation — DEM
  sampling (centroid and mean), SGS tables and pixel blocks, `raster_cell_weights` (friction, start
  depth, rain grids), the DEM coverage check, raster-aligned Cartesian meshes, `--bc-epsg` — uses
  one operation per CRS for the run: PROJ's first choice for the mesh's extent (the raster's for
  `--meshgen-cartesian raster.tif`), the operation of pyproj's
  `TransformerGroup(..., area_of_interest).transformers[0]`; lon/lat → CRS uses its inverse as
  PROJ writes it. A ballpark first choice (an extent wholly outside every datum shift's area) gives
  way to the nearest grid-free datum shift. The log names the operation, its accuracy and area of
  use; **a warning** says how far (km, per side) the mesh or raster reaches beyond that area, where
  the operation is extrapolated. Transforms run through PROJ directly (PROJ_jll, axes normalised,
  a context and pipeline per task), which also makes `sample_dem_mean!` much faster on projected
  DEMs (no GDAL transformation per cell: IGEO7 Alzette 402 s → 31 s).
  - **Alzette 10 m raster-aligned Cartesian** (4,677,444 cells, nodata dropped): per point, 1,080
    cells of 1,269 m² (pixels of 99.7 m²) in cell row 699 from the south and the 623,120 cells
    from there southwards shifted by up to 157 m; pinned, every cell 99.66–99.67 m², no seam. The
    elevations are the pixels' own either way (identical); the per-point mesh's centres also went
    back to their own pixels per point (round trip consistent), so rasters sampled onto it read
    the right pixels — its geometry and positions were wrong.
  - **Alzette IGEO7 20 m** (893,375 cells, mean sampling): resampled pinned, 115,973 cells change
    elevation — the 117,012 south of 49.44° N (mean |Δz| 4.87 m, median 2.97 m, p95 17.5 m, max
    60.3 m) and 247 straddling it; 94,630 cells by more than 1 m, 33,931 by more than 5 m; 1,268
    edge cells change between NaN and a value. Per point reproduces the file's elevations exactly.
  - **Meshes made before this from rasters in such a CRS should be rebuilt**; a loaded mesh without
    recorded operations gets a hint in the warning. `--crs-op per-point` (or
    `FLOODA5_CRS_OP=per-point`) keeps the former per-point choice (LEGACY §G3).
- `mesh/mesh_families.py import` transforms a projected file's polygons with one operation for
  its extent (`mesh/crs_ops.py`, the same choice; `--crs-op per-point`: geopandas' `to_crs`).

## [0.12.2] — 2026-12-10

### Fixed
- The test-case runner gives every run `--info-steps 50` (unless the job sets it). Since
  0.10.1 the log's progress lines came every 1000 steps instead of 50, and the metrics a
  case reads from the log moved: the mass balance at the last step line (`vol_added_m3`,
  `vol_removed_m3`, `mass_balance_log_rel`), arrival times and discharges from
  `vol_removed` between lines (e.g. `carlisle`: `vol_added` 5.49 Mm³ from the log against
  5.92 Mm³ in the summary). The logs are now as the expected values were recorded; results
  are unchanged (`--info-steps` changes the log only). Case runs made with 0.10.1–0.12.1
  count as changed and are rerun. `test/test_cases.jl` C1.

## [0.12.1] — 2026-12-10

### Performance
- **Mesh GeoParquet load and save without JSON** (`mesh/mesh_io.py`; `A5Grid.load_mesh_columns`,
  `mesh_from_columns`, `_save_mesh_geoparquet_columnar`), the loaded mesh identical (cells, values
  bit for bit, neighbour lists slot for slot, Dict iteration orders, ID-scheme checks): pyarrow
  columns go to Julia as raw arrays (IDs at a fixed width, neighbour IDs as row numbers from a hash
  lookup, IDs that are not cells kept as text, polygon rings read from and written as WKB bytes),
  no per-cell Python objects and no JSON of cells; a save is one pyarrow write (the metadata no
  longer rewrites the file). IGEO7 Alzette (893,375 cells): load 28–50 s → 5–9 s (Julia peak 2.06 → 1.53 GiB, Python
  1.8 → 0.8 GiB), save 73 s → 7 s (Python 3.4 → 1.1 GiB); a 4.68M-cell Cartesian mesh (Alzette,
  10 m, nodata dropped): load 140 s → 48 s (Python 7.7 → 2.9 GiB), save 21 s (Python 2.0 GiB); the
  10.6M-cell mesh with nodata kept: load 328 s → 62 s (Julia 12.9 → 10.4 GiB, Python 16.5 → 5.9 GiB).
  The previous path is kept
  as the reference (`io = :legacy`, `FLOODA5_MESH_IO=legacy`); `test/test_mesh_io.jl` (CI) checks
  the two field by field on Cartesian (NaN cells; SGS tables), A5, Voronoi, Delaunay, H3 and IGEO7
  meshes and odd files (IDs not in the file, null lists, no ID scheme, `a5-v0`), that both writers
  write the same table (types, values, nulls, metadata), and the same initialised state.
  Differences, all on files the legacy path mishandled: a list column is classified by its type
  (the legacy loader looked at the first row, so a `neighbours` column whose first list is empty
  lost the whole adjacency); numeric lists are padded to the longest list (the first row's length
  before); the `neighbours` column is written when any cell has a list (the first cell before); and
  non-ASCII cell IDs are written as they are (the legacy writer read its JSON in the locale's
  encoding and garbled them on Windows).

## [0.12.0] — 2026-12-09

Manning's n from a raster by Wilson & Atkinson (2007), eq. 5, and one face rule for every flow model (MINOR, result-changing for runs with a friction raster; runs with uniform n, so every registered case, are bit-identical).

### Added
- **The n each cell used in the output**: `/mesh/manning_n` (file order, after
  the fallback to `--manning-n`; every run, uniform n too); `FO.manning_n`,
  `FO.mesh_vars`, `FO.read_mesh_var`, and `FO.read_var(f, "manning_n")` for
  any static per-cell `/mesh` variable (n_cells × 1). `io/variables.toml`
  (`manning_n`) and `about.json`. The run's options record
  `friction_sampling`, `friction_epsg`, `friction_face`; `--rerun` of a file
  from before pins `--friction-face legacy` (and `--friction-sampling
  centroid`).
- **Friction saved into the mesh at generation**: `--friction` with
  `--meshgen…` / `--meshout` samples the raster once into the mesh's
  `friction` column, with `friction_source`, `friction_sampling` (and
  `friction_epsg`) in its metadata; later runs use it without the raster. At
  run time `--friction` replaces the mesh's own column (logged); a loaded mesh
  file is rewritten only to an explicit `--meshout`.
- Tests: `test/test_friction.jl` (CI).

### Changed
- ⚠ **Manning's n per cell from a raster: the area-weighted harmonic mean**
  (Wilson & Atkinson 2007, eq. 5, *Hydrological Processes* 21, 3576–3586,
  doi:10.1002/hyp.6584): $`n_i = A_i / \sum_p (a_{ip} / n_p)`$ over the exact cell ∩ pixel
  areas of `mesh/RasterCells.jl` (`A5Grid.friction_cells`,
  `cell_harmonic_means`). Nodata, NaN and $`n \le 0`$ pixels drop out of both
  sums (a partly covered cell averages over its covered part); a cell with no
  valid pixel keeps `--manning-n`; a cell over one value gets it exactly. Any
  raster GDAL reads; `--friction-epsg CODE` for one without a CRS.
  `--friction-sampling harmonic|centroid` (default `harmonic`; `centroid` is
  the earlier value at the cell centre, bit for bit). Results change for
  runs with `--friction`. HYDRAULICS §11.5; LEGACY §H11.5, §M9, §U3.3.
- ⚠ **One face rule for Manning's n in every flow model: the harmonic mean**
  $`2/(1/n_i + 1/n_j)`$, exactly $`n_i`$ when the two are equal — standard flow (was
  $`\min(n_i, n_j)`$), SGS (was the mean) and the SWE eddy viscosity (was the mean),
  on the CPU and the device backends (`_face_n_std` / `_face_n_mean`,
  `surfacewater/kernels.jl`). SWE friction stays per cell; boundary faces keep
  the cell's n. `--friction-face harmonic|legacy` (default `harmonic`;
  `FlowState.friction_face`, field 44, `:legacy` for the 43-argument
  constructor). Runs with uniform n are bit-identical (standard, SGS, SWE;
  CPU and KADevice, Float64 and Float32); results change where n varies.
  `initialise_flow_model` keeps its legacy keyword defaults
  (`friction_sampling = :centroid`, `friction_face = :legacy`);
  `run_flood_model` and the CLI default to `harmonic` for both.

## [0.11.2] — 2026-12-09

### Added
- **Rain varying in time** (`boundaryinputs/rainfall.jl`, `rainfall_grid.jl`):
  - `--rainfall-series FILE[:SERIES]`: uniform rain against time from a LISFLOOD-FP
    `.rain` file, a `.bdy` file (SERIES picks one of several) or a two-column CSV (time in
    s, value); by default rates in mm/h, linear between the times, the end rates held
    outside them, as LISFLOOD-FP's `rainfall` keyword. LISFLOOD-FP samples the rate at the
    start of a step; FloodA5 adds the exact integral over the step.
  - `--rainfall-grid FILE.nc[:VARIABLE]`: gridded rain from netCDF (x, y, time in any
    order; CRS, units and time unit from the file). Depths per interval (mm, m, kg m-2)
    follow LISFLOOD-FP's dynamic-rain convention: a layer stamped $`t_k`$ is the depth over
    $`[t_k, t_{k+1})`$, applied as a constant rate; the last layer at the rate over the
    previous interval's length, held after it; no rain before the first time. Rates
    (mm/h, mm/s, kg m-2 s-1, m/s) are by default the rate at $`t_k`$, the cells' rates
    blended linearly between layers (below). Mapped onto
    the cells once with the raster → cell operator ($`r_i = \sum_p r_p \lvert \text{cell}_i \cap \text{pixel}_p \rvert / A_i`$),
    so the cells receive the raster's rain over the mesh exactly; cells outside the raster
    or on nodata get none (a warning gives the count). The rates of an interval are computed
    when a step first needs it (a lookup on t, no forward-only state) and, on a device
    backend, uploaded in its precision at a run's first step and when the interval changes.
    Readers turn a file into rate fields per layer (`AbstractRainGridSource`,
    `RainConvention`); accumulations since a reference time (ERA5-Land `tp`) and GRIB
    (AIFS) are left as hooks.
  - **Rates or depths, for both inputs**: `--rainfall-units U` says what the values are,
    overriding the file (a grid's `units` attribute; mm/h for a series): `mm`, `m`,
    `kg m-2` — depths per interval, LISFLOOD-FP's dynamic rain (**use them to benchmark
    against LISFLOOD-FP**); `mm/h`, `mm/s`, `kg m-2 s-1`, `m/s` — rates (**recommended**
    otherwise). A series with `--rainfall-units mm` is a depth per interval like a grid layer
    (constant rate over $`[t_k, t_{k+1})`$, the last at the previous interval's rate, held).
  - **Interpolation in time**: `--rainfall-interp linear|step`. Rates default to `linear`:
    the rate at each time, linear between, the first and last held outside; for a grid the
    cell rate is the linear blend of the two bracketing layers' cell rates (cached; on the
    device two slots), and each step adds the exact integral (trapezoids split at the layer
    times). `step`: each rate held until the next time, none before the first. Depths per
    interval are always `step`; `linear` with depths is refused with a message saying why.
    Gridded rates were applied as `step` before this option: `--rainfall-interp step`
    reproduces that bit for bit (an unreleased change of default). The series default
    (mm/h, linear) is unchanged, bit for bit.
  - The run record keeps `rainfall_units` (as given), `rainfall_quantity` and
    `rainfall_interp` (as resolved); `--rerun` pins the resolved interpolation
    (DATA_FORMATS §3.6).
  - The units matter: `rain_wrf1p3_24h_from_14jul18.nc` (the LISFLOOD-FP 8.3 Alzette test)
    holds 6-hour depths in mm, about 25 mm over 24 h, as its metadata and LISFLOOD-FP read
    it; read as mm/h it would be about 3 to 6 times more (USER_GUIDE §4.4, DATA_FORMATS §3.6).
  - Both: every step adds the exact integral of the rain over the step, so the volume the
    steps add (`vol_applied`) equals the input the mass balance integrates analytically
    (`vol_added`); both `--source-order`s, all backends (Float32 included); in the run
    record (options, inputs; a netCDF file over 64 MB is referenced, not embedded) and
    reproduced by `--rerun`. With `--start-depth` the mass balance adds the initial
    volume. The three rain flags exclude each other; `--rainfall-units` and
    `--rainfall-interp` need one of the last two. Without them results
    are bit-identical. Tested by `test/test_rainfall_dynamic.jl` (CI; D7: the volume over a
    run is the analytic integral for series and grids in every mode); NCDatasets joins the
    CI environment (loaded only when `--rainfall-grid` is used).

## [0.11.1] — 2026-12-09

### Added
- **Conservative raster → cell operator** (`mesh/RasterCells.jl`, in `A5Grid`):
  `raster_cell_weights(mesh, raster)` gives the exact areas $`\lvert \text{cell} \cap \text{pixel} \rvert`$
  (m², in the raster's CRS) of every cell of any mesh family with every pixel, by clipping
  the cell polygons (vertices transformed to the raster's CRS) row by row and column by
  column; `cell_integrals` / `cell_averages` apply them to any layer on that pixel grid
  (nodata and NaN as 0), so the cells receive, to round-off, exactly what the raster holds
  over the mesh, whatever the mesh. Sparse (CSR) weights, built in chunks of cells and
  threaded by blocks (the same weights for any thread count); `raster_grid` / `load_raster`
  take an EPSG code for rasters without a CRS (ESRI ASCII grids without a `.prj`) and refuse
  them without one. Tested by `test/test_raster_cells.jl` (CI).
- **`--start-depth FILE`** (`--start-depth-epsg CODE` for a raster without a CRS, e.g. a
  LISFLOOD-FP `.wd` ASCII grid): start from the water depth in a raster instead of a dry
  domain. Each cell gets the volume the raster holds over it (the operator above), so the
  start volume is the same on any mesh covering the same ground; the depth follows from the
  volume (SGS: the level–volume table); cells with a NaN bed stay dry (the volume reported).
  Standard flow, SGS and SWE, CPU and device backends (Float32 too). The mass balance counts
  the initial volume: `/summary` attr `vol_initial_m3`, included in `mass_balance_error_m3`
  and `conservation_error_m3`, and the log's `mb_err` and end-of-run table. The output gets
  the initial state as a frame at $`t = 0`$ (so `time_first_flooded` is 0 where wet from the
  start) and as `/initial` (`volume`, `water_depth`, the totals; `FO.read_initial`,
  `FO.initial_info`, `FO.read_var(f, "initial_volume")`); descriptions in
  `io/variables.toml`. Without the flag, runs and outputs are unchanged (bit-identical).
  USER_GUIDE §3.3a, §4.5a; DATA_FORMATS §2, §5a. Tested by `test/test_start_depth.jl` (CI).

## [0.11.0] — 2026-12-09

Meshes from rasters end at the data (MINOR, result-changing on meshes built from a raster with
nodata pixels; no registered case is affected).

### Changed
- ⚠ **Mesh generation: a raster's nodata pixels are dropped** (`--meshgen-cartesian
  raster.tif`, `generate_cartesian_mesh_raster`). They were cells with a NaN elevation,
  hydraulically inert, which cost memory, run time, output and viewer payload for nothing
  (Alzette, 10 m: 5.97 M of 10.64 M cells). The domain now ends at the data, as an
  AOI-clipped mesh does. The sides that faced a nodata pixel are recorded per cell
  (`nodata_sides`, a bit mask of polygon sides; kept through GeoParquet and the output's
  embedded mesh) and start **closed**, so they stay walls; the raster's outer sides keep the
  default. Precedence: the default type, then those sides closed, then `.bci` FREE points and
  `--bc-file` features (which can open them, e.g. FREE points along a catchment edge), then
  `--closed-boundaries` (all closed). `--keep-nodata` builds the former mesh (LEGACY §G2);
  `cases/scripts/drop_nodata_cells.jl` now also removes the `nodata_sides` record, so its
  output has the data edge open, as before. A raster without nodata gives the same mesh as
  before. **Results on the cells with data are not bit-identical** to the kept mesh's: some
  stencils saw the inert neighbour as a zero-flux face where a dropped one is a closed side
  like any other (vector friction's velocity fit and the output velocities, Q-centring with
  θ < 1, the WLSQ and diamond gradients at the wall, the diamond's projection centre, the
  legacy CFL's smallest cell, the legacy open boundary's neighbour, SWE's wall reflection).
  On a synthetic 5 m catchment (37% nodata, 1 h of point inflow) the stored volume moved by
  1.0e-3 (standard), 1.8e-3 (SWE), 9e-5 (SGS 25 m) and depths by < 4 cm in 10–15 cells at
  the edge; with `--scheme legacy --q-centre-theta 1 --open-boundary normal` and a fixed Δt
  the depths and volumes are bit-identical (`test/test_cartesian_nodata.jl`, CI). No case
  is affected: no case raster has nodata. New flag `--keep-nodata` (a mesh-generation flag,
  dropped by `--rerun`).

### Fixed
- GeoParquet: a mesh whose first cell has no neighbours (possible once nodata is dropped)
  lost its whole `neighbours` column on save and load (the column type was guessed from the
  first row); `neighbours` is now always a string-list column.
- `.bci` FREE points were matched to boundary cells with unconverted coordinates under
  `--bc-epsg` (the inflow points of the same file were converted).
- The connectivity check counted each component's cells in a separate pass over all cells
  (quadratic in the number of components) and listed every component; it now counts in one
  pass and lists the ten largest when there are more than twenty.

## [0.10.2] — 2026-12-09

### Performance
- **Faster start-up** (`initialise_flow_model`), results bit-identical: the whole initialised
  state (every `FlowState` field, edge list, ghost edges, diamond table, SWE work arrays, SGS
  slopes) compared bit for bit with the previous code on A5, Cartesian (with NaN cells),
  Voronoi, Delaunay-triangle, H3, IGEO7 and SGS meshes under every scheme, SWE, both
  `--open-boundary` choices (`test/startup_snapshot.jl`). On the IGEO7 Alzette mesh (893k
  cells, 7,396 boundary cells; 4 threads on a shared machine, so ratios rather than seconds)
  `initialise_flow_model` takes 28 s instead of 198 s for standard flow (recommended scheme)
  and 10 s instead of 128 s for SWE. Builder by builder: ghost edges 54 → 0.2 s, WLSQ weights
  46 → 2.1 s, diamond table 75 → 19 s, edge list 12.5 → 4.6 s, adjacency normalisation
  6.8 → 0.4 s. Loading the mesh (28 s) is unchanged.
  - The WLSQ and diamond builders run BLAS on one thread (their tiny 2×2/3×3 solves paid
    OpenBLAS's thread hand-off on every call; the count is restored afterwards).
  - Ghost edges: the boundary cells' face widths gathered in one pass over the edges instead
    of a scan of every edge per boundary cell (O(boundary × edges) — 10–25 min expected on a
    ragged catchment outline; the same change as branch `wpi-nodata`, 62bcadf); the SGS
    boundary slopes search a grid of buckets instead of every pair of boundary cells.
  - Cell ids normalised without a `BigInt` (and without an exception per non-hex id).
  - Polygon vertices rounded once per cell for the shared-edge search (was twice per edge in
    the edge list, again in the SWE and diamond builders).
  - `test/test_startup_equivalence.jl` (CI) checks each against the code it replaced.

## [0.10.1] — 2026-12-09

### Added
- `--info-steps N` (also `--infosteps`): steps between the progress lines in the log, now
  1000 by default (the mass-balance line was every 50 steps, the source check every 500).
  Log only, results bit-identical; a GPU run copies its state to the host for each line, so
  long GPU runs also save that time (`test/test_info_steps.jl`).

## [0.10.0] — 2026-12-09

Paper 1 findings (MINOR, result-changing; branches `paper1-issues` and `paper1-tests`).
- The solver has no fixed length scales any more (F1, Q3), so cells under 1 m² work.
  Results change on meshes with faces or boundary sides under 1 m (A5, Voronoi and DGGS
  meshes, so most cases); Cartesian meshes are bit-identical.
- The channel cases close the valley upstream of the inflow (I2).
- Triangle meshes join the mesh families (N10).
- Every case is re-recorded, deliberately, on one machine (Ryzen 9 9950X3D); the previous
  values are kept in `cases/expected/v0.9.9/`.
- SGS on rHEALPix is a known limitation: round-off in the bed decides whether it
  checkerboards.

### Added
- `FA.boundary_outflow` (`analysis/boundary.jl`): outflow through a mesh's open
  boundary sides, in total and grouped (e.g. by compass side or position along a channel).
- `FA.channel_discharge`: discharge through a cross-section of a straight channel.
- `test/channel_bench/make_channel_meshes.jl`: `--inflow-s` (inflow position) and
  `--upstream-wall` (closes the valley upstream of the inflow); defaults unchanged.
- Diagnostics `test/diag_i1_planar_slope.jl` (planar-slope asymmetry: three A5
  resolutions, the steps from `v0.2` to `recommended`, six source positions) and
  `test/diag_i2_channel.jl` (channel-series variants with the upstream edge closed or
  the inflow moved).
- **Triangle meshes** (N10; `mesh/mesh_families.py`, MESHES.md): `tri-right` (each square
  of a Cartesian grid split by one diagonal, `--diagonal uniform|alternate`), `tri-equi`
  (equilateral, the dual of `hex`) and `tri-delaunay` (Delaunay triangles of the `voronoi`
  generators, plus points along the box boundary). `--dx` is the nominal size (mean cell
  area ≈ dx²); centres are centroids, or circumcentres with `--centre circumcentre` (strictly
  acute triangles only). The solver needed no change: geometry, lake-at-rest and
  mass-conservation tests pass on all of them (`test/test_mesh_families.jl`).
- `tri_delaunay` joins the mesh-family cases (`mesh_families_point_spread`, `_planar_slope`,
  `_channel`, `_carlisle`; now twelve families). The other families' runs and values are
  unchanged; the new family's expected values are recorded at 0.10.0.
- `test/sridharan2021_lib.jl` (N9): a stand-alone reference implementation of the
  local-inertial scheme of Sridharan et al. (2021) on triangle meshes (eqs. 10, 13–23 and
  the §3.3 wet/dry rules; the choices the paper leaves open are listed in its header), the
  analytic local-inertial dam break and the Chézy wave over a plane (eqs. 24–26), and a
  frozen-coefficient isotropy driver. A test asset: it shares no code with the solver.
  Tested by `test/test_sridharan2021.jl` (CI).
- `test/diag_sgs_roundoff.jl`: SGS on Carlisle (rHEALPix or hexagons, ~22 m) with the 5 m
  DEM perturbed by seeded uniform noise of amplitude ε, the mesh rebuilt as the case
  builds it; `run` / `analyse` (storage drop, level extrema, first storage fall).

### Changed
- ⚠ The channel cases (`channel`, `channel_series`, `mesh_families_channel`) close the valley
  upstream of the inflow (`make_channel_meshes.jl --upstream-wall -0.475`: bed 10 m higher for
  s < −0.475 L). With every edge open, 24–71 % of the inflow left through the upstream edge, so
  Δη was measured with less than the design discharge in the reach and biased low by
  0.1–0.7 m (Paper 1 issue I2). A case change, not a solver change.
  - Expected values moved to `cases/expected/v0.9.9/`; re-recorded at 0.10.0.
  - Checks: `channel`'s "Δη falls by ≥ 0.2 m from 22 to 11 m" becomes "Δη falls" (A5 SWE at
    0° falls 0.09 m with the valley closed). `channel_series` drops "rms Δη ≤ 0.2 m at 5.6 m"
    (A5 SWE at 0° is 0.95 m) and allows 2% (was 1%) on the outflow from 11 m.
  - `channel_series`' checks set on its first full closed-valley run (0.10.0, 224 runs). The
    outflow test (3% from 11 m, 15% at 44 and 22 m) applies to the runs whose stage moves
    less than 5 cm over the last 900 s. Eight SWE runs (seven at 22 m, one at 11 m) still
    oscillate at 3 h (up to 0.2 m; outflow/inflow 1.18 on Cartesian 22 m at 60°), and the
    check lists them. One
    11 m A5 SWE run still settling reads 2.6%. The SWE spill limit (10 m) applies from 22 m:
    at 44 m the cell across the bank floods with either solver (11.3 m both, A5 at 0°).
  - TEST_CASES §7–8, HYDRAULICS §1 and LEGACY §H15.12 note that their channel numbers were
    measured with the valley open.
- **Expected values re-recorded for every case** at 0.10.0, all on one machine (Ryzen 9
  9950X3D, RTX 4090, Julia 1.12.6). The changes behind them: the ⚠ entries above and below,
  and `tri_delaunay`'s first values. The previous values are in `cases/expected/v0.9.9/`
  (README there). Another machine's round-off can move a long run's metrics beyond the
  1e-6 tolerances (about 1e-5 relative on Carlisle): there, check the physics checks
  first. TEST_CASES §8's family tables show the new values, with `tri_delaunay` rows.
- `mesh_families_carlisle`'s "SGS smooth on every mesh" check leaves rHEALPix out (see
  Documented).

### Fixed
- **Cells under 1 m² now work** (Paper 1 finding F1). Degeneracy guards were fixed lengths, so
  on a mesh of sub-metre cells mass was lost and depths were wrong (a 1 m² triangle dam break
  lost 2% of its volume). There is no hydraulic reason for them; they are now relative to the
  cell size or test only for zero:
  - cells: a cell is skipped, and an area used as a divisor replaced by 1, only when its area
    is ≤ 0 (was < 1 m²; `_area_or_one`, standard, SGS sources, SWE, the η filter);
  - edges: zero-distance pairs are dropped when the edge list is built (centre distance below
    1e-6 √A, was 1 m), so the flux's `max(L·cos θ, 1 m)` and `max(L, 1 m)` floors are gone;
    the WLSQ stencil, collinear-partner, cos θ and diamond-area guards are relative;
  - the Δt floor of standard flow and SGS is 0.1 s × min(1, ℓ_min / 1 m) (was 0.1 s).

  **Results are bit-identical** on meshes whose cells are ≥ 1 m², whose centre distances and
  L·cos θ are ≥ 1 m and whose ℓ ≥ 1 m: every case mesh (smallest ℓ 2.5 m, L·cos θ 2.5 m),
  the twelve determinism fingerprints, and the CI suite. A frictionless dam break on a mesh
  shrunk ×1/40 and ×1/400 now gives the 40 m mesh's depths (`test/test_scale_invariance.jl`).
  The three fixed scales that moved case results are removed in the ⚠ entry below.
- ⚠ **The last fixed length scales removed** (Paper 1 finding Q3; **results change** on
  meshes with faces or boundary sides under 1 m: A5, Voronoi and DGGS meshes, so most cases):
  - diamond vertices are placed at their coordinates, not at their lookup keys rounded to
    1e-9° (≈ 0.1 mm); the inverse-distance floor in the vertex weights is relative;
  - the cell-vector momentum weights use the face width (was `max(width, 1 m)`), and their
    degeneracy test is relative;
  - a boundary side takes the cell's mean face width only when degenerate (was: under 1 m),
    so ℓ = 4A/P, and so Δt, are exact on such cells.

  Recommended is now scale-invariant to round-off: a dam break on a mesh shrunk ×1/40 and
  ×1/400 matches the 40 m mesh to 1e-7 m with Δt scaled exactly (`test/test_scale_invariance.jl`).
  Case expected values are re-recorded at 0.10.0 (old values in `cases/expected/v0.9.9/`).

### Documented
- **Known limitation: SGS on rHEALPix is smooth or checkerboarded by round-off**
  (HYDRAULICS §9.7, TEST_CASES §8).
  - On Carlisle at ~22 m the run stays smooth (extrema 0.004) or checkerboards from 9–10 h
    (0.32 at the peak, storage falling on the rising limb), depending on cell beds that
    differ by ≤ 2e-12 m.
  - A mesh built on the 9950X3D does the latter; one built on a Xeon E-2278G the former.
    The flow run is bit-identical across the two CPUs; only the sampled elevations differ.
  - Of eight round-off-sized versions of the bed, 2 checkerboard; neither of two with
    ±1 mm noise does, and the hexagonal mesh does not (`test/diag_sgs_roundoff.jl`).
  - Not yet understood; the case's expected values are the 9950X3D's.
- **Known limitation: right-triangle meshes and wet fronts** (Paper 1 finding Q2;
  HYDRAULICS §14, §8.2; MESHES "Choosing a mesh").
  - Under `--scheme recommended` a wet-bed shock on `tri-right` leaves a grid-scale face-flux
    mode: 13.7 m (uniform) and 23.6 m (alternating) instead of 10 m in a dam break.
  - It does not depend on Courant number, and neither the η filter nor momentum damping
    removes it.
  - `--q-centre-theta 0.95` cures it; the default is unchanged.
  - Follow-ups recorded in HYDRAULICS §14: per-family defaults, dynamic switching, and mesh
    analysis kept with meshes and outputs.
- `test/diag_step_spectrum.jl`: `--mesh-file` (any polygon mesh) and `--configs q2`, plus a
  column for the share of the most unstable mode's energy in boundary cells.

### Fixed (documentation)
- The A5 planar-slope asymmetry does **not** decrease with refinement under the default
  scheme: +0.089 / +0.088 / +0.131 at res 16 / 18 / 20, +0.09 to +0.25 with the source
  position (res 18). HYDRAULICS §1 cited +0.050 "decreasing with refinement"; that value
  was the 0.2.0 scheme (legacy Q-centring) at one source position on an earlier mesh, and
  the trend rested on two resolutions. HYDRAULICS §1, TEST_CASES §2b and a note in
  LEGACY §H15.1 corrected. The default scheme stays isotropic in the frozen-coefficient
  test on the same meshes.

## [0.9.9] — 2026-12-02

Mathematical notation in the documentation as LaTeX (branch `docs-math`; PATCH:
documentation only).

### Changed
- **Every formula and symbol in README.md and `docs/*.md` is written as GitHub math**,
  which GitHub renders with MathJax: about 1 250 formulas.
  - **Display equations** are ```` ```math ```` blocks: HYDRAULICS 17, LEGACY.md 12, METHODS 2.
  - **Inline math** uses the backtick form `` $`…`$ ``, which is safe with `_`, `*` and in tables.
  - **Absolute values** are written `\lvert … \rvert`, since a `|` inside math would split a table cell.
- **Left as written:** code, CLI flags, identifiers, file paths, pseudo-code blocks, units
  after numbers, and headings.
- **Checks:** every file rendered with GitHub's Markdown renderer (no unrendered formula) and
  parsed with MathJax's TeX parser (no errors).
- **Notation made consistent:**
  - HYDRAULICS §9.2 writes the critical integral with the positive part, as §9.1 does.
  - LEGACY.md §H15.15 writes the change in Δt as $`\Delta(\Delta t)`$.

## [0.9.8] — 2026-12-02

Code follow-ups to the documentation rewrite of 0.9.6 (branch
`maint-code-fixes`; PATCH). No change to the command line's results.

### Changed
- **`run_flood_model` called from Julia now defaults as the command line does**:
  `flow_method = :standard` (was `:sgs`) and `courant = nothing`, giving 0.5
  with `:sgs` and 0.7 otherwise (was 0.7 for every engine). The command line
  always passed both, so its runs are unchanged. Test: `test/test_default_scheme.jl` D3.

### Fixed
- **`--help`**:
  - SGS under `--scheme recommended` was described as "as v0.2", and `--limiter`
    as "legacy for SGS". Since 0.7.0 SGS uses the positivity limiter (also at open
    boundaries) and normal-depth open boundaries.
  - FloodA5 is presented as a model for any mesh family; `--meshload` takes any family.
  - `--mesh-only` is implied only when there is no water source *and* the
    boundaries are closed.
  - `--flow-model sgs` says how SGS tables are made, and that SGS loses no head at
    constrictions.
  - The `--q-centre-theta` note no longer warns of checkerboarding without
    Q-centring (the η filter damps the grid modes).
  - The examples use current commands (the old SGS example built no tables).
  - Branch names, plan-file names and work-package tags are gone; the entries cite
    `docs/HYDRAULICS.md` instead.
- **Docstrings and comments**:
  - `EdgeList`: a positive `flux` / `flux_Q` is flow from `cell_j` to `cell_i`
    (the docstring said the opposite; the code was right).
  - `run_flood_model`'s docstring was detached from the function and listed no
    SWE.
  - `initialise_flow_model`, `step_standard!`, `step_sgs!` (described the
    pre-0.7.0 Froude cap and volume limiter), `_bates_flux_corrected` and `_cfl_dt`
    (an SGS relief cap removed in 0.7.0).
  - `_apply_dV_standard!` / `_apply_dV_sgs!` (the positivity limiter);
    `write_statistics!` (no `t_first` attribute).
  - The boundary-condition types: `Critical` is implemented; `FixedWSE` and
    `FixedQ` are not.
  - The `--bc-file` warning lists the Multi* geometries it accepts.
- The start-up log line reads "=== FloodA5 ===". `main()` from the REPL changes to the
  repository's own folder (it changed to a hard-coded path).
- Unreachable code after `return` in `_gather_apply!` removed.
- `reference_steps.jl` names its test (`test/test_wp4_stage2.jl`).
- The Carlisle registry's comments and the `carlisle_peak_fine` description give the
  recorded areas and the measured GPU times.
- **CI and repository**: CI no longer triggers on the retired
  `cartesian-formulation` branch. The determinism check's output files
  (`det_t*.txt`) are no longer tracked; they are git-ignored.

## [0.9.7] — 2026-12-02

Globe viewer: playback fixes and boat throttle (branch `wpv-playback`; PATCH:
viewer only, results unchanged; decisions 2026-12-02 in
`projectinstructions/FloodA5_GlobeViewer_Plan_Stage2_2026-11.md`).

- Smooth playback no longer stays on frame-by-frame after one slow
  animation frame (as right after pressing play, or starting the boat):
  while stepping no blend is drawn, so the frame time was never measured
  again. The pacer now measures every animation frame while stepping, and
  goes back to blending only with room for 3 steps (hysteresis).
- The time label follows the play position like a clock: in real time (1:1)
  it counts the seconds (before: it changed only with a new frame or blend
  step, minutes apart).
- Playback speed: default 1 h/s (was 4 frames/s); added 2 h/s, 12 h/s, 24 h/s.
- Boat: the throttle worked but could hardly be seen — 3 m/s through the
  water against a 2 m/s current, the chase camera following. Top speed now
  8 m/s (a rescue RIB); the read-out shows *ahead* / *astern*.
- Known, not new: Giro3D logs "Invalid near plane distance: NaN" while the
  boat is out (also on 0.9.5).
- Tests: `test/interp.test.js` (the slow first frame).

## [0.9.6] — 2026-12-02

The public documentation rewritten for the current version (branch `docs-current`;
PATCH: documentation only, results unchanged; it describes 0.9.6, the model being
that of 0.9.3 — 0.9.4 and 0.9.5 changed the viewer only).

### Changed
- **FloodA5 presented as a model for any mesh family** (A5 among the discrete
  global grids, Cartesian including raster-aligned, the planar families), in
  README.md and every document.
- **Each document describes the current version in full** and earlier
  formulations in a line or two with their versions. The full earlier text is in
  the new **`docs/LEGACY.md`**, under IDs that name the document it came from
  (§H… HYDRAULICS, §T… TEST_CASES, …). Section numbers that code and documents
  cite are kept; sections that moved keep their number with a pointer.
- **HYDRAULICS.md** opens with the current formulation of each engine and its
  defaults under `--scheme recommended`. Standard flow (§1–§8), SGS (§9) and SWE
  (§10, new) are each described in one place, with their evidence. §15 is an index
  of the development record, whose full text is LEGACY.md §H15.1–§H15.16.
- **METHODS.md** rewritten as a methods overview; **MESHES.md** gains "Choosing a
  mesh" and recipes for every family (raster-aligned, pixel blocks, rotated
  grids); **A5_QUIRKS.md** scoped to the A5 family.
- **USER_GUIDE.md**:
  - choosing a mesh family, a flow model and a backend;
  - every option checked against the code;
  - the numerical flags as advanced options under their scheme defaults;
  - worked examples on the current defaults.
- **TEST_CASES.md** leads with the registry (all 18 cases, their expected
  failures); **ARCHITECTURE.md** maps the code as it is (run flow, all `FlowState`
  fields, extension points for mesh families, formulations, CLI flags, output
  and viewer variables, test cases); **DATA_FORMATS.md** and **GLOBE_VIEWERS.md**
  brought up to date.

### Fixed (documentation)
- **Manning's n at a face:** the documents said the mean of the two cells' values.
  Standard flow uses the smaller of the two; SGS uses the mean.
- **A5:**
  - A5 cells have four children, not five.
  - The "dual sublattice" is not a two-colouring of the adjacency graph.
  - A5 meshes keep every cell whose polygon intersects the AOI.
- **Input formats** (DATA_FORMATS):
  - The `.bdy` format is described as the reader parses it.
  - Multi-polygon AOIs are accepted.
  - `--closed-boundaries` overrides `--bc-file`.
- **Carlisle event** (TEST_CASES): the hydrograph peaks are given correctly (the Eden at 55.5 h).
- **Cozzolino et al. (2021)** cited in full (authors, title, volume, DOI), and the
  HYDRAULICS §7.4 text checked against the paper: what it shows (§2.1, §2.2)
  and what FloodA5 infers from it are stated separately.
- **GLOBE_VIEWERS**: boat mode (0.9.4, Giro3D only) and the basemap and terrain
  sources of 0.9.5 in the engine comparison.
- Two citations of HYDRAULICS sections updated to the new numbering: the SGS
  gradient-correction warning in `FloodModel.jl` and METHODS. The `point_spread`
  cases now cite TEST_CASES §1.

## [0.9.5] — 2026-12-02

Globe viewer: basemaps and terrain from a file (branch `wpv-basemaps`;
PATCH: viewer only, results unchanged;
`projectinstructions/FloodA5_GlobeViewer_Plan_Stage2_2026-11.md` E).

- **`viewer-common/basemaps.json`** (both engines): imagery (`xyz`, `wmts`,
  `wms`) and terrain (`terrarium`, `terrain-rgb`, `quantized-mesh`) as
  entries with a url template, tile grid (`EPSG:3857` or `EPSG:4326`, 256 or
  512 px), zooms, bounds, a required attribution and, for providers that
  need one, the *name* of a key (`FLOODA5_*`, looked up like the ion token
  by `io/FloodA5Keys.jl`) with its placement (`{key}` in the path or
  `query:<param>`). Strict checks in the browser (`js/basemaps.js`) and the
  server (`visualisation/viewer_basemaps.jl`, same rules; unknown fields
  refused, 64 entries, 64 KiB). Your own entries go in the git-ignored
  `basemaps.local.json` beside it (*Your basemaps*);
  `basemaps.example.json` shows keyed providers (MapTiler raster,
  Terrain-RGB and quantized-mesh, Thunderforest, Mapbox, CARTO, Stadia,
  LINZ, Esri) and a WMS. DATA_FORMATS §6 (basemap files), USER_GUIDE §6.2.
- Ready-made, keyless and worldwide, terms checked at each provider
  (2026-11-27; GeoLibre's list, MIT, as a starting point): OpenStreetMap,
  OpenTopoMap, EOX Sentinel-2 cloudless 2016 (CC BY 4.0; WMTS), NASA GIBS
  Blue Marble (WMS), Terrarium (AWS) and Mapterhorn terrain. Left out as
  defaults: Esri World Imagery (an ArcGIS account by its terms), CARTO (a
  key since 2026), Stadia (keyless only on localhost), EOX 2018+
  (non-commercial).
- **`GET /api/basemaps`**: both files after the checks, each key put into
  its url on the server (`basemaps.json` stays key-free; neither file is
  served as a static file; key values are never logged); an entry whose key
  is not set comes back `available: false` with the key's name as the
  reason. Without a server the viewer reads the files itself, with keys only
  from the host's `config.json` `basemap_keys` (they reach every visitor:
  referrer-restricted keys).
- **Menus**: *Basemap* (imagery; Google 3D tiles and *None* built in) and
  *Terrain* (flat, Cesium World Terrain on CesiumJS, the file's terrain),
  grouped; unavailable entries disabled with the reason as a tooltip.
  `?basemap=osm&terrain=mapterhorn` or `?basemap=osm+mapterhorn`;
  `default_terrain` in config.json; the old names (`osm`, `none`,
  `google3d`, `terrain` = terrain + OSM) still work.
- **Engines**: CesiumJS — `UrlTemplateImageryProvider`,
  `WebMapTileServiceImageryProvider`, `WebMapServiceImageryProvider`,
  `CesiumTerrainProvider` (quantized-mesh) and a heightmap provider of its
  own for Terrarium and Terrain-RGB tiles (`cesium/js/layers.js`); Giro3D —
  OpenLayers `XYZ`, `WMTS`, `TileWMS` sources in a `ColorLayer`, an
  `ElevationLayer` with our Terrarium format or Giro3D's
  `MapboxTerrainFormat` (`giro3d/js/layers.js`); quantized-mesh is listed
  as unavailable on Giro3D. Attributions: CesiumJS's credits; Giro3D's
  credit line from the entries.
- The vertical offset is kept per height source (the 3D tiles, or the
  terrain, whatever the imagery): offsets saved before for `terrain`, `osm`
  and `none` are estimated again once. The depth-bias range follows the
  height datum as before (terrain vs tiles/flat).

## [0.9.4] — 2026-12-02

Globe viewer: boat mode on Giro3D (branch `wpv-boat`; PATCH: viewer only,
results unchanged; `projectinstructions/FloodA5_GlobeViewer_Plan_Stage2_2026-11.md`
F1–F2, the test of what three.js makes possible, for the engine decision G).
Provisional number (0.9.4 is `wpv-basemaps`); renumbered at merge if needed.

- **Engine capabilities.** An engine may declare `capabilities` (`{boat: true}`
  in Giro3D; none in CesiumJS) and the UI offers a feature only where it is
  declared: the *Boat* button beside *Home view*.
- **Boat mode** (Giro3D): a low-poly speedboat (Kenney *Watercraft Kit*, CC0,
  `visualisation/giro3d/models/` with its licence and a README) on the water
  of the frame shown, starting at the wet cell nearest the view centre with
  ≥ 0.5 m of water drawn above the bed. Each animation frame it samples the
  water surface under its centre, bow, stern and sides — the heights the
  water shader draws: water level or exaggerated depth, the smooth surface's
  fans, the blend of two frames during smooth playback — and takes heave
  from a plane fitted to them, pitch and roll from its slopes (smoothed,
  ±15°). It drifts with the cell velocity (`vel_u`, `vel_v` of the frame
  shown, blended during smooth playback; it takes up the current's speed
  over 2 s) plus thrust and helm (W/S, A/D or the arrows: the arrows do not
  step frames while the boat is out). It stays in wet cells whose water is
  drawn above the bed and grounds (or slides along the bank) at the edge.
  It works while playing and paused, and only reads the flow.
- **Ground-level camera** on the EPSG:4978 globe: up is the geodetic normal
  each frame, yaw relative to local east-north-up, behind and above the
  boat; drag to look around, the wheel for the distance; Esc restores the
  camera and the globe controls (Giro3D's FirstPersonControls assume a flat
  z-up map). A read-out shows speed, current, depth, heading, *aground*.
- Shared, engine-independent physics in `viewer-common/js/boat-physics.js`
  (water sampling, plane fit, drift integration, grounding; 16 unit tests in
  `test/boat-physics.test.js`); three.js, camera and keys in
  `giro3d/js/boat.js`; scripting: `__flooda5api.boat.{start, stop, state,
  input, camera}`. `test_vis_server.jl` checks the model is served.
- Not yet (F3): water hidden inside the hull, wakes and foam, particles; the
  camera does not avoid 3D-tile trees and buildings; the hull's centre alone
  decides grounding (the bow can overhang a bank).

## [0.9.3] — 2026-11-29

Globe viewer: smooth playback and shading without facets (branch
`wpv-time`; PATCH: viewer only, results unchanged;
`projectinstructions/FloodA5_GlobeViewer_Plan_Stage2_2026-11.md` B1, A2).

- **Smooth playback** (B1, both engines): playback runs continuously between
  frames. The two frames either side are blended in the vertex shader (frame
  k in texture slot k mod 2, so moving on replaces one texture). Depths blend
  linearly, and a cell turns wet when the blended depth reaches the wet
  threshold, so fronts advance cell by cell with no film ahead of them. The
  smooth surface's corner values and slopes blend where both frames are wet
  and come from the wet frame otherwise. Class colours take the nearer frame.
  A pacer (`viewer-common/js/interp.js`, pure, `test/interp.test.js`)
  measures drawing and frame arrival. It blends once per animation frame (at
  most 60/s, every other frame below 30 fps), prefetches two frames ahead,
  and falls back to frame stepping when frames arrive slowly. *smooth* box
  in the playbar (on by default), `window.__flooda5.interp`, API
  `showBlend(p)`, `setSmoothPlayback`, `stop`. The step buttons, the slider
  and pausing show whole frames. Both speed kinds, including 1:1, work as
  before. Measured headless (Edge, smoke.mjs, 4 frames/s): 60 fps on the
  30k A5 mesh and on the 582k 5 m mesh, both engines; 55–57 fps with the
  smooth surface on the 582k mesh.
- **Shading without facets** (A2): slopes per vertex, the area-weighted mean
  of the fan triangles that meet there (`geometry.js` `gradientSlots`,
  `surfaceGradients`; a slope texture per frame slot), blended across each
  triangle. A *Shading* checkbox under *Smooth surface* and under the bed's
  *Smooth*, on by default because the facets are gone. API
  `setShading(target, 0|1|2)`: 2 = the 0.8.14 per-triangle shading, for
  comparison. Depth × exaggeration shades from bed + exag × (level − bed),
  exact unless the depth datum differs from the bed (SGS).
- Faster smooth surface: corners are numbered in the order cells first use
  them, for memory locality. On the 582k mesh, corner values went from
  ~22 to ~14 ms and corners plus slopes cost ~35 ms per frame.

## [0.9.2] — 2026-11-28

What separates SGS from the 5 m runs at Carlisle (branch
`wps5-sgs-hydraulics`; PATCH: no default result changes — the new table
sampling is opt-in, and existing cases are unchanged; HYDRAULICS §15.16).

### Added
- **SGS tables from the DEM's pixels** (`--sgs-sampling bilinear|pixels`,
  mesh generation; `build_sgs_tables!(…; sampling = :pixels)`). On a
  Cartesian mesh whose cells are whole k × k blocks of the DEM's pixels, a
  cell's table holds exactly the pixels' volume at every level (bins at every
  pixel elevation) and a face's bed is, per pixel pair, max(z_in, z_out); the
  mesh keeps its block-mean elevation (`--dem` is the fine DEM for the tables
  only). Any other mesh is refused. Recorded as `sgs_sampling` in the mesh.
  Test: `test/test_sgs_pixels.jl`.
- `cases/scripts/block_dem.jl` (exact k × k block means from a raster's own
  origin, whole blocks only), `rotate_dem.jl` (a DEM resampled onto a grid
  turned against its own: oblique Mercator on the DEM's datum),
  `drop_nodata_cells.jl` (a raster mesh without its nodata cells).
- `FA.sgs_volume` and the tables' `vol_curve` in `FA.load_sgs_tables`.
- Case **`sgs_pool`** (TEST_CASES §2e): a pool at rest on rough 5 m ground
  against the pixels' exact volume. SGS with pixel tables +0.1 mm, the
  default tables +2.3 mm, cell-mean beds +11.6 mm.
- Case **`oblique_channel`** (§2f): a channel at 0°, 26.565° and 45° to the
  grid against the analytic normal depth. Oblique, 5 m standard flow is
  +0.12–0.14 m, 25 m SGS +0.06–0.08 m, 5 m SWE +0.22–0.85 m (an expected
  failure: the rasterised banks' staircase).
- Case **`channel_constriction`** (§2g): an abrupt contraction and expansion,
  aligned with the grid, against 1-D answers. Standard flow and SGS follow
  the local-inertial answer (no head lost at the opening); SWE loses between
  the Borda–Carnot head and the abrupt-transition coefficients.
- `carlisle_peak_fine`: the SGS bar against the 5 m standard-flow run too, the
  like-for-like reference for SGS as it is (an expected failure by 0.01 in
  storage at 55.5 h; SGS closer in level and extent at every time).
- `test/test_version.jl` (CI): `VERSION`, `FLOODA5_VERSION`, the README
  badge (alt text and image) and the CHANGELOG entry agree; VERSIONING.md's
  bump step names the badge.

## [0.9.1] — 2026-11-27

Globe viewer, small items from the stage-2 plan (branch `wpv-small`; PATCH:
viewer only, results unchanged; `projectinstructions/FloodA5_GlobeViewer_Plan_Stage2_2026-11.md` A1, A3, A4).

- The FloodA5 version after the logo ("FloodA5 0.9.1"): `/api/config` gives
  `version`, read from the repository's `VERSION` (no file of the viewer's
  own to bump); a static host may put `version` in `defaults.json`.
- The pointer's position (latitude, longitude, 5 decimals) at the
  bottom-right edge of the map, from the same pick as the hover tooltip;
  "–" off the globe.
- *Real time (1:1)* playback speed: one second of simulation per second.
- Tests: `test/test_vis_server.jl` (the version in `/api/config`).

## [0.9.0] — 2026-11-27

The SGS checkerboard (MINOR, result-changing for SGS; branch
`wps4-sgs-stability`; HYDRAULICS §15.15). Every case with SGS runs is
re-recorded (deliberately); the previous values are kept in
`cases/expected/v0.8.16/`. Standard flow and SWE are unchanged (bit-identical).

### Fixed
- ⚠ **SGS: sources enter with the flux update** (`--source-order pre|post`;
  default `post` for `--flow-model sgs`, `pre` for standard flow, `pre` only
  for SWE). Sources were added to their cells before the face fluxes were
  computed, so a large inflow into one cell (the Eden at Carlisle: ≈ 2.4 m of
  level a step in a 22 m channel cell) lifted the level its faces see by
  Q·Δt/a, which moves with Δt; the adaptive Δt follows the same levels, and
  the two drove the cell's gravity mode until the water surface broke into
  cell-scale noise. This was the SGS checkerboard of notebook 06 §8 on
  Cartesian, rotated Cartesian, rHEALPix, H3, IGEO7, HEALPix, Voronoi and
  hexagons (36–42% of wet cells local extrema at the Eden's peak on the
  first three, maximum depths 11 m against 6.8 m); every onset was next to
  an inflow. With `post` the sources (rainfall too) are added after the step's
  flux update and the depth of the cells they touch is brought up to date
  (`_apply_sources_post!`; device backends `_device_source_depth!`): every
  mesh family is smooth through the peak (extrema ≤ 1.6%), and the families
  that were smooth (A5, ISEA3H, jittered Voronoi) are unchanged to the third
  decimal. Without the noise SGS stores 0.70–0.79 of the 5 m SWE benchmark on
  every family (levels 0.4–0.55 m low) — the hydraulic gap of §15.14; the
  noise had raised Cartesian to 1.06. Tests: `test/test_sgs_general.jl` S10
  (at steady state a source cell's level does not depend on Δt with `post`;
  with `pre` it moves by Q·ΔΔt/a), `test/test_backend.jl` K2/K5 with both
  orders (device path = CPU threads).
- The run record's options include `source_order`.

## [0.8.16] — 2026-11-27

Globe viewer maintenance (branch `maint-viewer`; PATCH: viewer only, results
unchanged).

- Giro3D: the Google Maps logo in the credits while the Google
  Photorealistic 3D Tiles are shown (the words "Google Maps" before), as the
  Map Tiles API policies ask: the official outlined logo, from Google's
  attribution assets (`visualisation/viewer-common/img/`, unmodified, with a
  README on its source and use), 18 px high with the specified clear space,
  labelled "Google Maps", the data providers beside it.
- Large meshes: the first request after the mesh was loaded was cancelled by
  the browser (net::ERR_ABORTED) and only the retry (0.3–1 s later) got
  through. Found: the request was made at the end of the long task that
  builds the surfaces (5 s for the 582 000-cell 5 m Carlisle mesh) and was
  cancelled before it was sent — no connection used (the server keeps idle
  connections: checked from Node with the same pattern). The viewer now
  yields a frame after building the surfaces; in three runs per engine on
  that mesh no request failed (before: every Giro3D run). The retries stay
  for other transient failures.
- Tests: `test/test_vis_local.jl` checks the logo is served (image/svg+xml).

## [0.8.15] — 2026-11-26

Output files on the web in the globe viewers; shared palettes in the
repository (branch `wpv-remote`; PATCH: viewer only, results unchanged).

- Files on a web server: `?file=URL` (absolute, or relative to the page:
  a static host with the viewer and the outputs) or *Open…* → *or from a
  link*. Read in the browser like a local file (0.8.10), through HTTP range
  requests where the server serves them: `js/local/rangefile.js`
  (`RangeCache`: 64 KiB blocks fetched on demand by synchronous range
  requests in the worker, adjacent blocks in one request, an LRU cache of at
  most 256 MiB) behind a read-only file in h5wasm's file system; otherwise
  the whole file is downloaded (with progress in the log). The 400 MB
  Carlisle A5 run opened from another origin with 17 MB fetched (1.7 s);
  the maximum depth over all 112 frames brought it to 33 MB. Errors name
  the cause (HTTP status; CORS/offline). The page's address then carries
  `?file=…` (a shareable link to the run); a failed link stays in the
  *Open* panel to be corrected. `/api/info` adds `remote`.
- The top bar's *Open…* shows the *Open* panel (file or link) instead of
  the file chooser directly.
- `visualisation/viewer-common/palettes.json` is in the repository (no
  longer git-ignored; the template `palettes.example.json` became it, with
  its two palettes); without a server the viewer reads it directly, so a
  static host offers the *Shared* palettes too.
- Fixes from testing 0.8.14:
  - CesiumJS (Firefox): "e._va is undefined" when opening a file — from
    CesiumJS's dynamic environment map, which every glTF model computes by
    default (image-based lighting) and whose clean-up can run twice when
    models are replaced; the surfaces are unlit: it is now off for them
    (`environmentMapOptions: { enabled: false }`), which also saves the work.
  - Terrain basemaps: water hidden at a few hundred metres — the depth bias
    (0.8.6) came in only from 800 m, for 3D tiles; terrain tiles are coarse
    at middle distances too: there it comes in from 30 m, full from 600 m
    (`surface.js` `DEPTH_BIAS_RANGE`, uniforms biasNear/biasFar, set per
    basemap).
  - Vertical offset: an estimate beyond ±120 m (from tiles too coarse at the
    view, e.g. a basemap switched while zoomed out) is refused, not saved;
    such a value saved before is ignored.
  - Giro3D: a sky — a gradient near the ground (Giro3D's physical SkyDome is
    almost white at the low angles of an oblique view, and takes the
    camera's up, which these controls keep on the Earth's axis), the
    Atmosphere entity's halo from space only (inside its shell it whitens
    the view; its veil washes out light basemaps and is off).
- Tests: `viewer-common/test/rangefile.test.js` (reads across blocks and at
  the end, one request for adjacent blocks, the request size limit, cache
  hits, the cache limit and LRU order, short answers and failures, file
  names from URLs, which links may be opened — http(s) and relative only).
  Browser smoke: a cross-origin range server, a server without ranges (full
  download), a 404, a static host with a relative link and the shared
  palettes.

## [0.8.14] — 2026-11-26

Smooth water and bed surfaces in the globe viewers (branch `wpv-smooth`;
PATCH: viewer only, results unchanged).

- *Smooth surface* (Display) and *Smooth* (Bed surface), off by default:
  each cell's ring corners are drawn at the mean level of the wet cells
  sharing them (the bed: the mean elevation), each centre at the cell's own
  level, so the surface follows the slope instead of stepping; colours
  blend (not with classed palettes), and the surface is shaded by its slope
  (exaggerated 20× for water, 3× for the bed, for the shading only; lit
  from the north-west). For viewing — the flat cells remain the exact view.
- How: `geometry.js` `cornerIndex` finds the shared corners by sorting
  (no hash map: affordable for millions of cells), once, when smoothing is
  first on; `cornerValues` / `bedCornerValues` give each corner's means
  (one RGBA32F texel per corner: level, bed, depth, colour value) for every
  frame; the shaders (`surface.js` `fa5Corner`, `fa5LevelC`,
  `fa5ColorValueC`, `fa5Shade`) read them for ring vertices. Giro3D adds a
  `corner` attribute; CesiumJS rebuilds the surface once with a
  `_FA5CORNER` glTF attribute (`buildGlb(surface, corner)`).
- Cost, measured: the 30 000-cell A5 Carlisle mesh — corners 57 ms, nothing
  noticeable per frame; the 582 000-cell 5 m mesh — corners 0.8–0.9 s
  (CesiumJS: 1.9 s with the rebuild), a frame 90–125 ms instead of 30–75 ms
  (23 ms of it the corner means on the CPU).
- About: a *Smooth surface* note (`io/variables.toml`).
- Tests: `viewer-common/test/geometry.test.js` (corners shared and welded
  within ~1 cm, centres −1, corner → cells; means over wet cells, missing
  colour values left out, dry corners zero; the bed's means; the glTF
  attribute). Browser smoke on both engines (flat vs smooth, water and bed,
  frames stepping).

## [0.8.13] — 2026-11-26

Statistics over the run written by the model (branch `wpv-stats`; PATCH:
results unchanged — frames bit-identical with and without them).

- The output gets `/statistics` (DATA_FORMATS §2): maximum depth and its
  time, maximum speed and D·V, the ARR class, time of first flooding and
  duration, gathered while the model runs and rewritten with every output
  frame. `--stats-interval S` sets how often (default: at the output frames,
  at no extra cost; `0` = every step, catching peaks between frames — cell
  speeds are then computed, and a GPU state copied to the host, that often);
  `--flood-depth M` the threshold (default 0.1 m). Hazard rating and degree
  maxima depend on the viewer's parameters and are not stored.
- One implementation: `analysis/hazard.jl`'s `run_statistics` is now a loop
  over `StatsAccumulator` (`accumulate_frame!`, `accumulated_statistics`;
  exported by FA), which the model uses during the run, on the same Float32
  values the viewers read — at the default cadence the model's statistics
  equal those derived from the frames bit for bit (tested), and
  `run_statistics` gives the same values as before (the local-file fixture
  is unchanged).
- Globe viewers: a replay (server, and a local file in the browser) serves
  those statistics from the file — on the 400 MB Carlisle SGS run the first
  *Maximum depth* took 2.5 s, now 0.4 s, with identical values; the hazard
  maxima are still derived. The *Run* tab says how the statistics were
  gathered.
- `FA.write_run_statistics!(path)` adds `/statistics` to an earlier file
  from its frames (18 s for that run; +0.8 MB).
- `FO.write_statistics!`, `FO.read_statistics`; `run_info` gains `statistics`.
- Tests: `test/test_run_statistics.jl` (new, in CI): default cadence equals
  the frames' statistics bit for bit; `--stats-interval 0` and
  `--flood-depth` change no frame (CPU and the ka-cpu device backend) and
  give maxima ≥ the frames'; the accumulator part-way and in one pass;
  `write_run_statistics!`; files without statistics. The local-file fixture
  has a `/statistics` group with values of its own (the answers show which
  source was used).

## [0.8.12] — 2026-11-26

Globe viewer fixes from testing 0.8.8–0.8.9 (branch `wpv-feedback`; PATCH:
viewer only, results unchanged).

- The right-click menu could be covered: the browser's own menu is now
  suppressed over the whole map (not only the engine's canvas, which other
  layers can cover), the right click is taken anywhere on the map, the
  hover tooltip and palette menus close while the menu is open, and the
  menu is above every other panel.
- *Parameters* (was *Hazard parameters*) shows only what the layer shown —
  and the plot's variable, while the plot is open — depends on: land use
  for the hazard rating, the person and Chen et al. calibration for the
  hazard degree, the flooded threshold for the time of first flooding and
  the duration; hidden for the other layers. The heading names the layers.
- New statistic *Time of maximum depth* (`time_max_water_depth`: the first
  output frame with the cell's largest depth; `run_statistics`, the
  server's `/api/stats` and the browser's port alike; `io/variables.toml`).
- A shorter side panel: the bed's controls show only while the bed is
  shown (its checkbox is in the heading); basemap and vertical offset in one
  section, the offset's explanation in a tooltip (ⓘ); tighter spacing; the
  panel ends higher, clear of the logos and credits.
- Tests: `test/analysis/test_hazard.jl` (time of the maximum),
  `test_vis_server.jl` (depth-only statistics), the local-file fixture
  regenerated (`test/vis_local_fixture.jl --write`), `local.test.js`.

## [0.8.11] — 2026-11-26

Palettes in the globe viewers: scientific colour maps, user-defined palettes
and a group's shared palettes (branch `wpv-palettes`; PATCH: viewer only,
results unchanged). Step 5 of the viewer plan
(`projectinstructions/FloodA5_GlobeViewer_Plan_2026-11.md` §4).

- Scientific colour maps as fixed 256-entry tables in
  `visualisation/viewer-common/colormaps.json` (35 KB, served with the
  viewer): cmocean *deep, dense, turbid, haline, speed, amp, tempo, thermal,
  ice, rain* and Crameri's Scientific colour maps 8.0.0 *batlow, oslo,
  devon, lajolla, davos, imola, lapaz, hawaii, roma, vik*. Generated by
  `viewer-common/tools/make_palettes.jl` from the data files of
  ColorSchemes.jl 3.31.0 (in the Manifest through Makie; read, not loaded —
  no dependency added). Both families are MIT-licensed (cmocean © 2015
  Kristen M. Thyng; Scientific colour maps © 2023 Fabio Crameri — checked in
  the package's `data/cmoceanlicense.txt` and `data/scientificcolormaps.txt`);
  the JSON carries each family's source, version, reference and licence
  text.
- The palette menus (water and bed) are grouped: built-in, cmocean,
  Crameri, shared, yours. The built-in palettes keep their names, so
  choices stored by earlier versions (`flooda5.palette.<var>`,
  `flooda5.palette.bed`) still apply.
- User-defined palettes (*Edit palettes…* in a palette menu): colour stops
  (colour and position, 2–32), add/remove, reverse, even spacing, start
  from any palette, live preview; colours interpolated in OKLab; saved in
  the browser, usable for the water and the bed; export to / import from a
  JSON file in the browser (nothing uploaded), checked strictly (types,
  2–32 stops, positions 0–1 sorted, `#rrggbb`, names 1–40 characters,
  unique, ≤ 64 palettes, ≤ 256 KiB; names shown only as text). Editing a
  palette in use recolours the map (each saved table gets a new key, so
  both engines upload it).
- Optional `visualisation/viewer-common/palettes.json` (git-ignored;
  template `palettes.example.json`): a group's shared palettes, validated
  by the server with the same rules (`VisualisationServer.validate_palettes`,
  `shared_palettes`) and offered read-only by `GET /api/palettes`; an
  invalid file is ignored with a warning. Never served as a file (nor are
  `config.json` and `keys.json`).
- Code: `js/palettes.js` (pure: OKLab, stops → table, file checks;
  `test/palettes.test.js`), `js/palette-editor.js` (loading, menu, editor;
  `window.__flooda5api.palettes` for scripting and the smoke test),
  `css/palettes.css`; `js/colormaps.js` registers run-time tables
  (`registerColormap`, `colormapKey`). Tests: `test/test_vis_server.jl`
  (palettes.json absent, valid, invalid, oversized; config/keys/palettes
  files not served). Docs: USER_GUIDE §6.2 *Palettes*, DATA_FORMATS §6
  *Palette files*.
## [0.8.10] — 2026-11-26

Output files from the user's own computer in the globe viewers, read in the
browser (branch `wpv-local`; PATCH: no solver change, results unchanged).
Step 4 of the viewer plan (`projectinstructions/FloodA5_GlobeViewer_Plan_2026-11.md`).

- *Open file…* (top bar), or a file dropped on the page, opens a FloodA5
  output (format 2) in this page. h5wasm 0.10.3 (HDF5 in WebAssembly) in a
  module worker reads it through Emscripten's WORKERFS — in place, a frame
  or a cell's series at a time, never uploaded — and
  `viewer-common/js/local/` answers the viewer's `/api` requests as the
  replay server does: `localrun.js` ports `web_replay.jl`, `encode_mesh`,
  `depth_datum`, `run_ranges` and `FO.run_record`, `hazardcalc.js` ports
  `analysis/hazard.jl` (hazard variables, `run_statistics`). Everything a
  replay offers works: variables, hazards, statistics, colour ranges, the
  time-series plot, the *Run* tab. On the Carlisle A5 SGS run (400 MB,
  29 902 cells, 112 frames) every answer equals the server's for the same
  file (binary to the last bit, JSON exactly; the mean cell area within
  rounding); the worker opens it in 0.2–1.3 s, a statistic takes about
  0.5 s. A file that cannot be opened (e.g. format 1, no cell polygons)
  leaves the one open before it in place; the file replaces the run in that
  page only.
- No server needed: the pages work from a static web host (`/api/config`
  missing → `viewer-common/defaults.json`; *About* from
  `viewer-common/about.json`, generated from `io/variables.toml` by
  `viewer-common/tools/make_about.jl`), starting with a prompt to open a
  file. `web_replay.jl` without a file starts a server with no run
  (`web_replay_empty`; config `no_data`) that does the same.
- Configuration: `h5wasm_url` (`FLOODA5_H5WASM_URL`; offline: a copy in
  the git-ignored `viewer-common/vendor/`). The library URLs' defaults
  (CesiumJS, Chart.js, h5wasm) moved to `viewer-common/defaults.json`, read
  by the server and by the viewer without one.
- Plan: the `--dir` fallback (a server-side file list) is not needed —
  WORKERFS reads large files without loading them — and was not built.
- Tests: `test/test_vis_local.jl` (new, in CI): two generated runs (SGS with
  NaNs, non-finite options, open and closed rings; depth-only standard)
  served by the replay server and recorded with their contents in
  `viewer-common/test/fixtures/local_run.json` (`test/vis_local_fixture.jl
  --write`); the committed fixture must still be what the server answers,
  and the JavaScript port must answer a fresh one alike (node);
  `about.json` = `variables.toml`; `defaults.json` = the server's
  defaults; the no-run server. JavaScript: `test/local.test.js` (the
  fixture's 168 answers, frame picks incl. Julia's round-half-even ties,
  JSON with Infinity/NaN, Float32 shortest decimals, mesh encoding, hazard
  edge cases). `viewer-common/tools/smoke.mjs --file RUN.h5 [--file …]`
  opens local files in the page in turn.

## [0.8.9] — 2026-11-25

Hazard to people, statistics over the run and classed palettes in the globe
viewers (branch `wpv-hazards`; PATCH: no solver change, results unchanged).
Step 3 of the viewer plan (`projectinstructions/FloodA5_GlobeViewer_Plan_2026-11.md`).

- `analysis/hazard.jl` (`FloodA5Analysis`; pure, also included by the
  viewers' server so both use one implementation): `depth_velocity` (D·V);
  `hazard_rating`, the Defra/EA HR = d (v + 0.5) + DF of FD2321/TR1 §3.5
  with the debris factor of its Table 3.1 by land use (`pasture`,
  `woodland`, `urban`), FD2320's precautionary 0.5 / 1 for any land use
  (`fd2320`, the default) or none; `arr_hazard_class`, the Australian
  combined hazard curves H1–H6 (AIDR Guideline 7-3 Table 2);
  `chen_critical_velocity` and `hazard_degree`, HD = min(1, v / U_c) with
  the incipient toppling velocity of Chen, Xia, Falconer & Guo (2019)
  eq. (10) (person mass and height, θ, α, β; checked against their Fig. 6
  and eq. (11) at θ = 90°); `derive_hazard` (elementwise, so a frame and a
  cell's series derive alike); `run_statistics` — per-cell maxima of depth,
  speed and each hazard, time of first flooding and duration of flooding
  (depth ≥ `flood_depth`, default 0.1 m), at frame resolution; `HazardParams`
  / `hazard_params`. On a run: `FA.hazard_field`, `FA.statistics_maps`.
  Sources: FD2321/TR1 Table 3.1 and 3.2, FD2321/TR2 Table 3.1, and the
  EA/HR Wallingford supplementary note of May 2008 (FD2320 thresholds
  0.75 / 1.25 / 2.0; FD2321 used 2.5 for the last) were read from the
  published PDFs; the ARR limits from AIDR Guideline 7-3 (2017). Reading of
  FD2321's "d > 0.75 m and/or v > 2": the third debris row applies above
  0.25 m when v > 2 m/s; shallower water keeps the first row.
- Viewer server: hazard variables served as frame variables
  (`/api/frames/{id}/hazard_rating?landuse=urban…`), in `/api/ranges` and
  `/api/cell`; statistics at `/api/stats/{name}` (computed once per parameter
  set off the server's thread; live runs: over the frames kept, recomputed
  as frames arrive); `/api/info` lists `derived` and `stats`
  (DATA_FORMATS §6). `/api/series` (0.8.8) gives hazard variables too,
  derived from the cell's depth and speed series with the same parameters.
- Viewers: the variable menu in groups (each frame / hazard / over the run);
  *Hazard parameters* (land use, person preset or own mass and height,
  Chen et al. calibration, flooded threshold), kept in the browser; a
  statistic disables the time slider and playback and draws the water at
  each cell's maximum depth. Classed palettes (`viewer-common/js/classes.js`)
  with a class legend: depth bands, D·V (ARR limits), HR (FD2320 classes;
  default for HR), ARR H1–H6 (always); editable breaks. The time-series
  plot (0.8.8) offers the hazard variables (not the statistics) and
  follows the hazard parameters.
- `io/variables.toml`: the new variables and statistics (definitions,
  classes, references, limitations — Chen et al. model toppling only, and
  sit above some urban low-depth/high-velocity data; a land-use raster is a
  later development), shown in *About* and in the static plots' captions;
  `FloodA5Plots` maps accept `:depth_velocity`, `:hazard_rating`,
  `:hazard_degree`, `:hazard_class_arr` (statistics: pass
  `FA.statistics_maps(r)[name]` as the values).

## [0.8.8] — 2026-11-25

Globe viewers: time series at cells (branch `wpv-series`; PATCH: no solver
change, results unchanged). Step 2 of the viewer plan
(`projectinstructions/FloodA5_GlobeViewer_Plan_2026-11.md`).

- Right-click on the map (a click: a right *drag* still turns or zooms the
  view) → *Add cell N to plot*. The first cell opens a plot panel docked at
  the bottom (⇆ moves it to the right; remembered); each further cell adds a
  line, up to eight, each in its own colour with a numbered marker on the
  map. The plot shows a variable over the whole run (its own selector:
  depth, level — where wet —, speed, wetted fraction), a dashed line at the
  frame shown; a click on the plot shows the nearest frame; ✕ in the legend
  removes a line (or the right-click menu on the cell); *CSV* downloads the
  lines (time in seconds, one column per cell). Live runs: the lines grow
  as frames arrive. Plots use Chart.js 4.5.1 (an ES module from jsDelivr,
  loaded when the first plot opens; `FLOODA5_CHARTJS_URL` for a local copy).
- Server: `GET /api/series/{i}?var=V` — one cell's values over the frames
  kept (`VisualisationServer.series_data`). A replay reads the cell's row
  from the file in one go (`set_replay!(…; series = (var, cell) -> …)`,
  `FO.read_series`); live runs read the frames in memory. `/api/config`
  gives `chartjs_url`. Engines gain `project(lon, lat, h)` (screen
  position of a point; the markers).

## [0.8.7] — 2026-11-25

Globe viewers: Run and About tabs, bed colours, *brown flood water*; run
and variable captions under the static plots (branch `wpv-run-about`;
PATCH: no solver change, default results unchanged). Step 1 of the viewer
plan (`projectinstructions/FloodA5_GlobeViewer_Plan_2026-11.md`, decisions
of 2026-11-25).

- The side panel has tabs: *Layers* (the controls), *Run* and *About*.
  *Run* shows what the run records — FloodA5 version and commit (and
  whether the tree was modified), flow model, backend, the command line
  (with a copy button), the mesh (family, DGGS level, cells, cell areas,
  file), frames, inputs with sizes and checksums, all options and the
  end-of-run summary — for a replay from the file, for a live run from the
  record its output file gets. *About* describes each variable (definition,
  unit, how the viewer derives or draws it) and the colour range, vertical
  offset, wet threshold and depth bias.
- One source for those descriptions: `io/variables.toml`
  (`FloodA5Output.variable_docs`); the run record for display:
  `FloodA5Output.run_record` (`run_info` without the long texts, plus mesh
  metadata, cell count and area range, frame times; JSON-safe). New
  endpoints `/api/run` and `/api/about`, `VisualisationServer.set_run!`
  (DATA_FORMATS §6).
- Static plots (`FloodA5Plots`): a caption under each figure — one line per
  run (label, flow model, mesh, FloodA5 version and commit) and the
  variable's definition, from the same sources (`run_caption`,
  `variable_caption`, `figure_caption`). Off for one figure with
  `caption = false` (export, publication), everywhere with
  `FP.CAPTIONS[] = false`.
- Bed surface: its own section with a palette menu (default *terrain*), a
  range (auto: 1st–99th percentiles of the bed, or fixed) and an opacity;
  below 1 the bed is drawn translucent (CesiumJS: the shader is rebuilt
  when that changes).
- *Sediment* is now **brown flood water** (no sediment variable yet): a
  narrow range around the colour of open brown floodwater in aerial
  photographs, ≈ rgb(112, 100, 92) at the middle. A palette chosen as
  *sediment* falls back to the default.
- `VERSION` had been left at 0.8.5 in 0.8.6; it is in step again.

## [0.8.6] — 2026-11-25

Globe viewers: fixes and small features from the first round of testing
(branch `wpv-fixes`; PATCH: no solver change). Larger requests are planned
in `projectinstructions/FloodA5_GlobeViewer_Plan_2026-11.md` (supplementary repository).

- Water no longer disappears when zoomed out over 3D tiles (both viewers):
  distant tiles are coarse and stand metres above the ground, hiding shallow
  water in large triangles. The water is drawn nearer the camera by up to
  1.5 % of its distance, only beyond 800 m (close views keep exact
  occlusion by buildings and trees).
- Vertical offset per basemap: `--offset` applies only to basemaps with
  ellipsoidal heights (Google tiles, Cesium World Terrain), no longer to
  Terrarium terrain or the flat maps (where it lifted the flood into the
  air). Without `--offset` the viewer estimates the offset from the basemap
  when it is first shown and saves it; a flat basemap puts the model's lowest
  ground on the map. The panel says where the value came from; its help text
  is no longer specific to Great Britain.
- Colour ranges fixed for the whole run by default: the 2nd–98th percentiles
  over wet cells and up to 24 frames (new endpoint `/api/ranges`,
  `VisualisationServer.run_ranges`; DATA_FORMATS §6); *frame* and *fixed*
  remain.
- Palettes: click the colour bar to choose one, remembered per variable;
  new *sediment* (light to dark brown), *cividis*, *greys*.
- *Cell borders*: white hairlines along the cells (off by default). The
  surfaces are now a fan from each cell's centre (one more vertex per cell).
- Timeline: a replay (or a finished run) opens at the first frame and plays
  only on *Play*; `web_replay.jl --autoplay` (or `?autoplay=1`) plays on
  opening. The slider follows the frame shown and no longer jumps back while
  it is dragged.
- CesiumJS: switching basemaps (e.g. OpenStreetMap → Google tiles) could
  fail in the render loop ("e._va is undefined"): basemap layers are now kept
  and shown or hidden, not destroyed and rebuilt.
- The opacity slider fits the panel.
- Tests: `/api/ranges` (live, replay, caching, sampling) in
  `test/test_vis_server.jl`; `--autoplay` and the ranges of a recorded run in
  `test/test_vis_live.jl`; the centre fan and the `_FA5EDGE` attribute in the
  viewer's JavaScript tests.

## [0.8.5] — 2026-11-25

Access keys from a key file (branch `maint-keys`; PATCH: no solver change).

- `io/FloodA5Keys.jl` (`flooda5_key`, `key_source`): a key such as
  `FLOODA5_CESIUM_ION_TOKEN` or `FLOODA5_GOOGLE_TILES_KEY` is taken from the
  environment variable of that name, then from JSON key files: the file
  named by `FLOODA5_KEYS`, `keys.json` in the repository root, and
  `~/.flooda5/keys.json` (one per user, shared by every clone and worktree).
  Template `keys.example.json`; `keys.json` is git-ignored everywhere and
  never served by the viewers' server. Same on every OS, and unlike a
  `setx` variable it does not depend on the environment a long-running
  VS Code was started with.
- The viewers' server uses it and logs where the Cesium ion token came from
  (never its value), or that there is none.
- `test/test_keys.jl` (CI): lookup order, placeholders, a malformed file,
  the template, the server's `/api/config`, `keys.json` not served and
  git-ignored.

## [0.8.4] — 2026-11-25

The globe viewer on a second engine, Giro3D (branch `wpv-giro3d`, on 0.8.3;
PATCH: no solver change, default results unchanged).

- **`--vis giro3d`**: the same viewer on Giro3D 2.0.7 / three.js r180, loaded
  as pinned ES modules from esm.sh through an import map (no build step).
  Google Photorealistic 3D Tiles through Cesium ion (or a Google key),
  Terrarium terrain + OSM (open AWS elevation tiles, no key), OSM, none.
  Comparison with the CesiumJS viewer, measurements and the problems found:
  docs/GLOBE_VIEWERS.md.
- The viewers share `visualisation/viewer-common/`: the app (controls, live
  and replay, playback, colour range, statistics, hover, offset estimate),
  the controls' markup, protocol, geometry, colour maps, and the surface
  model with the GLSL both engines use. `visualisation/cesium/` and
  `visualisation/giro3d/` are thin engine adapters. The JS tests, the smoke
  tool and `config.example.json` moved there; `config.json` is now
  `visualisation/viewer-common/config.json` (git-ignored).
- The server serves both viewers (`/viz/cesium/index.html`,
  `/viz/giro3d/index.html`) and only the viewer directories; `/` opens the
  one chosen (`start(; viewer)`, `/api/info` `viewer`).
- `visualisation/cesium_replay.jl` → `visualisation/web_replay.jl`
  (`--viewer cesium|giro3d`); `--replay RUN.h5 --vis giro3d`.
- The vertical offset is remembered per basemap (Google tiles are
  ellipsoidal, Terrarium is in the DEM's datum: 52.2 m vs ≈ 0 m at Carlisle).
- `geometry.ecefToGeodetic` (Giro3D 2.0.7's `Ellipsoid.toGeodetic` is ~130 m
  off in height); the viewers retry API requests on network errors;
  `smoke.mjs --profile N` and `--netlog`.

## [0.8.3] — 2026-11-24

The web globe viewer, rebuilt (branch `wpv-cesium`; PATCH: no solver change,
default results unchanged).

- **Globe viewer** (`--vis cesium`; visualisation/cesium/, CesiumJS 1.147,
  was 1.114): the water is one surface for the whole mesh, each cell flat at
  its water level (`datum + depth`: the cell elevation, or `sgs_z_min` for
  SGS), translucent and depth-tested — over Google Photorealistic 3D Tiles,
  buildings and trees stand out of the flood. A frame is one float-texture
  upload read by a custom shader (no per-cell entities, no geometry rebuild):
  the frame-update flash is gone, and a 582,012-cell mesh loads and changes
  frame in tens of milliseconds in the browser. Colour by depth, water
  level, speed or wetted fraction; per-frame or fixed range; depth ×
  exaggeration mode; the mesh's bed as a surface for the flat basemaps;
  hover read-out; time-based playback; LIVE follows a running simulation.
  Basemaps: Google Photorealistic 3D, Cesium World Terrain + OSM, OSM,
  none; no Bing imagery (it was loaded unseen before, against Cesium ion's
  terms when combined with Google tiles or OSM).
- **Vertical offset** from model heights (the DEM's datum) to ellipsoidal
  heights, with an *Estimate* from the basemap's heights: Carlisle (Google
  tiles) 52.2 m, 10th–50th percentile 52.0–52.6 m over 302 cells; remembered
  per domain in the browser.
- **Replay of output files in the globe viewer**:
  `visualisation/cesium_replay.jl RUN.h5` or `FloodModel.jl --replay RUN.h5
  --vis cesium` (frames read from the file on demand).
- **Server** (`visualisation/VisualisationServer.jl`) rewritten on plain
  HTTP.jl; **Oxygen.jl dropped** from the project. Protocol 2
  (docs/DATA_FORMATS.md §6): binary mesh, Float32 frames on demand, stable
  frame ids; a client that connects or reloads after the run learns that it
  is complete (before, it stayed "live"); the page's port follows
  `--vis-port` (it was fixed to 8080); requests must be addressed to
  localhost (DNS-rebinding guard; the ion token is served to the page);
  static paths are checked.
- ⚠ **Live frames thinned by wall-clock time** (default one per second,
  `FLOODA5_VIS_INTERVAL`) within a memory budget (1 GB,
  `FLOODA5_VIS_BUDGET_MB`; when full, every second frame is dropped). Before,
  every time step was stored in memory for the whole run (tens of GB on long
  runs) and, on the GPU backend, the device state was copied to the host
  every step. The end state is always sent. Diagnostics only: no result
  changes.
- With `--vis cesium` the time loop yields once per step: in Julia 1.12 the
  main task runs on interactive thread 1, the pool the server uses, and
  requests otherwise waited for the run (measured: 22 s per request on
  Carlisle; after: 0.09 s; solver speed unchanged, 44.4 steps/s).
- **A bare `--vis` now opens the GLMakie viewer** (it was the CesiumJS one).
- `FLOODA5_NO_VIS=1` stubs only GLMakie: the globe viewer works headless.
  `FLOODA5_VIS_LINGER=S` stops serving S s after a run (scripted runs).
- Cesium ion token from `FLOODA5_CESIUM_ION_TOKEN` (never in the
  repository); `visualisation/cesium/config.json` is now git-ignored.
- Tests: `test/test_vis_server.jl` (protocol, thinning, budget, late
  clients, shutdown, Host guard, paths), `test/test_vis_live.jl` (a live run
  followed over the WebSocket against its HDF5 output; replay; bare `--vis`),
  and the viewer's JavaScript (`cd visualisation/cesium && node --test test/*.test.js`,
  run by `ci/run_tests.sh`); a shared binary fixture keeps the Julia
  encoder and the JavaScript decoder in step. `ci/Project.toml` gains HTTP
  (1.x). Browser check (local): `visualisation/cesium/tools/smoke.mjs`.

## [0.8.2] — 2026-11-24

DGGS mesh families, Phase C (WP3 part 3, branch `wp3e-mesh-notebook`; PATCH:
default results unchanged, no solver change).

- Notebook `notebooks/06_mesh_families.ipynb`: the eleven meshes of the
  mesh-family cases — what they are and look like, their geometry as the
  solver sees it (`FA.mesh_quality`), isotropy, directional bias, orientation
  in a one-cell channel, Carlisle against the 5 m references, cost,
  advantages and disadvantages — and §8, the SGS checkerboard per mesh:
  provenance of the runs, per-mesh verdicts, the extrema through the event,
  residual maps, storage on the rising limb. `RERUN_SGS = true` runs the
  Carlisle SGS simulations again, as the check after SGS work.
- `mesh_families_carlisle` also runs Cartesian at 22.2 m, local-inertial
  and SGS (`carlisle_peak`'s is 20 m and local-inertial only); expected
  values re-recorded (the other runs' values unchanged).
- Finding: **SGS checkerboards on the Cartesian grid too** (41% of the wet
  cells local level extrema at the Eden peak, from about 46 h; the stored
  volume then runs away to 1.06 of the 5 m SWE benchmark). The open SGS
  finding of 0.8.1 is therefore not about non-A5 meshes: SGS is smooth only
  on A5, ISEA3H and jittered Voronoi (TEST_CASES §8; notebook 06 §8).
- `FA.wse_residual`: per cell, the water level minus its neighbours' mean and
  the local-extremum flag, which `FA.noise_metrics` aggregates (for maps).
- `FP.cellmap`/`cellmap!`: any per-cell values, or the cells alone (with
  outlines), on a subset of cells; `FP.cells_within(run, lon, lat, m)`
  picks a window; `FP.fieldmap(r; var = values)` takes a vector.
- Case runner: a run made in another checkout of the repository (a `git
  worktree`) is the same job — paths under the recording checkout (its `cwd`)
  are mapped onto this one before comparing commands, except those under the
  case root. Before, every run looked changed from another worktree and was
  run again.
- `notebooks/nbtools.jl execute`: `FLOODA5_NB_KERNEL` picks the kernel (e.g.
  one installed for a worktree).
- `FC` public names for the notebook: `MESH_FAMILIES`, `MESH_FAMILIES_DX`,
  `MESH_FAMILIES_CARLISLE`, `CHECKERBOARD_EXTREMA`, `CARLISLE_RISE`,
  `CARLISLE_PEAK_WINDOW`.
- Tests: `test/analysis/test_noise.jl` (`wse_residual` = `noise_metrics` per
  cell), `test/test_plots.jl` (vector values, `cells_within`),
  `test/test_cases.jl` C3 (worktree paths), `test/test_plots_render.jl`
  (`cellmap`).

## [0.8.1] — 2026-11-24

DGGS mesh families, Phase B (WP3 part 3, branch `wp3d-dggs-phaseb`; PATCH:
default results unchanged, no solver change).

- `--meshgen-dggs AOI --dggs FAMILY (--meshres N | --dx M)`: a mesh of H3,
  IGEO7, ISEA3H, HEALPix or rHEALPix in any run (`mesh/DGGSGrid.jl` over
  `mesh/dggs_families.py`); `--dx` picks the level whose mean cell area is
  nearest M². `--dggs a5` is the A5 generator (`--dx` → the nearest A5
  resolution). Both flags are mesh-generation flags for `--rerun`
  (`FO._DROP_FLAGS`).
- The mesh file's `flooda5` metadata (DGGS family, library, level, refinement
  ratio, equal-area flag, target size; the planar family) is kept on the mesh
  (`A5Mesh.meta`), through re-saves (DEM sampling, SGS tables — before, a
  re-save dropped it), and written to the output's `/mesh` attributes;
  `FO.mesh_info(path)` reads them.
- A mesh file that records no cell-ID scheme is still taken for an old A5 or
  Cartesian mesh, now with a warning. `build_sgs_tables!` refuses a non-A5
  mesh without neighbour lists (it used to call pya5's `grid_disk` with its
  IDs).
- `--meshload MESH --dem DEM --flow-model sgs` builds the SGS tables of a
  loaded mesh that has none (it used to refuse it): the command-line route
  to SGS on the planar families and imported meshes (with `--meshout …
  --mesh-only` to save them). Without `--dem` such a mesh is still refused.
- `PolyMesh`/`PolyCell`: neutral aliases of `A5Mesh`/`A5Cell`.
- `mesh/mesh_families.py --clip`: keep the cells that meet the AOI polygon
  (the A5/DGGS rule) instead of covering its bounding box.
  `test/channel_bench/make_channel_meshes.jl --families`: the channel series
  on other mesh families.
- Cases (`cases/registry/mesh_families.jl`, docs/TEST_CASES.md §8): point
  spread, planar slope, straight channel (0–45°) and Carlisle to the Eden peak
  (against the 5 m references) on eleven meshes at ~22 m — Cartesian, rotated
  Cartesian, hexagons, centroidal and jittered Voronoi, A5, H3, IGEO7,
  ISEA3H, HEALPix, rHEALPix.
- Finding (open): SGS checkerboards at Carlisle on most non-A5 meshes —
  rHEALPix and the rotated grid worst, with the storage oscillating;
  smooth on A5, ISEA3H and jittered Voronoi; local-inertial is smooth on
  every mesh (`mesh_families_carlisle`, an `xfail` check; TEST_CASES §8).
- Tests: `test/test_dggs_meshes.jl` C (command line, metadata, `--rerun`),
  `test/test_sgs_general.jl` S8 (SGS on H3, IGEO7, HEALPix), S9 (SGS tables
  for a loaded mesh from the command line).
- The compiled `a5_bridge` `.pyc` files are no longer tracked.

## [0.8.0] — 2026-11-23

DEM registration and the SGS critical-flow limit (MINOR, result-changing;
branch `wps3-dem-critical`; HYDRAULICS §15.14). **Breaking for SGS meshes**:
tables are layout 4; SGS meshes must be rebuilt. Meshes sampled from a DEM
before 0.8.0 load with a warning and should be regenerated. Every case whose
results moved is re-recorded (deliberately); the 0.7.1 values are kept in
`cases/expected/v0.7.1/` (and tag `v0.7.1`).

### Fixed
- ⚠ **DEM sampled at pixel centres.** GDAL rasters are pixel-is-area (the
  geotransform is the top-left pixel's corner; a value belongs at the pixel's
  centre). `_bilinear` used `_affine_to_pixel`'s corner-based coordinates as
  centre-based ones, so every DEM sample — cell means and centroids, SGS
  tables and face profiles, in every engine — was taken half a pixel east and
  south of its point. It now interpolates between pixel centres, holds the
  edge value within half a pixel of the raster's edge, and next to nodata
  takes the pixel containing the point. Meshes record `dem_registration`
  (`docs/DATA_FORMATS.md`); `--meshload` warns when it is missing.
  Raster-aligned Cartesian meshes (`--meshgen-cartesian dem.tif`) read the
  pixels directly and are unchanged. Test: `test/test_dem_registration.jl`.
- `cases/scripts/sgs_strip_dem.jl` writes the analytic terrain at pixel
  centres (it wrote it at the corners, matching the old sampling).

### Added
- ⚠ **SGS critical-flow limit** (`--sgs-critical on|off`, default on). A face
  passes at most √g·(2/3)^(3/2)·C(E) with C = Σ dx·(E − a_p)^(3/2), its
  critical integral at the upstream cell's level (each strip of the face at
  its own critical depth; for a rectangle the broad-crested-weir discharge
  1.705·W·H^1.5), times the flow-path factor; SGS open-boundary outflow is
  capped the same way. The local-inertial equations have no advection, so
  nothing limited the discharge where water falls away from a face: 0.7.x
  passed ≈ 9.8 m³/s through the 4 m notch of `planar_embankment` at 1.07 m of
  head (critical ≈ 7.5). C is tabulated per face (`sgs_face_C`, SGS layout 4,
  `A5Grid.face_crit`). The limit is an option of the hydraulics, not of the
  SGS geometry; `off` gives the 0.7.x flux. CPU, device and the frozen
  `reference_steps.jl` loop (a deliberate change). Tests: `test/test_sgs_general.jl`
  S7, `test/test_sgs_edge_ra_tables.jl` F9.
- Case `carlisle_peak`: job `a5_sgs_nocrit` (SGS with `--sgs-critical off`).
- Case `planar_embankment`: check that SGS passes no more than critical flow
  through the notch (metrics `q_down_5to6h`, `head_5to6h`).

### Changed
- **The 5 m SWE run is the Carlisle benchmark** (decided 2026-11-23).
  `carlisle_peak_fine` compares every 22 m run of `carlisle_peak` with both
  5 m runs (`vs5:<job>`) and holds the agreed SGS bar; `carlisle_peak` no
  longer checks SGS against the 22 m SWE run.
- `carlisle` 6 h: the A5 records are re-recorded (SWE 2.641 Mm³, arrival
  6 676 s; SGS 1.775 Mm³).

### Results
- Cartesian runs on raster-aligned meshes (Carlisle 20 m and 5 m) are
  bit-identical. A5 Carlisle: SWE 6 h storage −1.8%, at the peak +1.7%;
  local-inertial −0.1%. Synthetic cases move by the half-pixel shift
  (`planar_wall` thin ridge 5.36 → 5.39 m on A5); `sgs_strip` levels are
  unchanged to the millimetre, but SGS holds 1–2% more water over the whole
  strip: the critical-flow cap binds on its steep (2.1%, supercritical)
  outlet reach, since it neglects the velocity head.
- `planar_embankment`: SGS passes 8.24 m³/s at 1.38 m of head through the
  notch (weir 11.07); the pond stands 0.33 m higher and 26% less water is
  downstream at 6 h.
- Carlisle at the peak, against 5 m SWE: SGS stores 0.74 (0.71 without the
  limit; 22 m local-inertial 0.94, 22 m SWE 1.26); against 5 m local-inertial
  SGS is 0.87 with the lowest rms level error of any 22 m model (0.16 m;
  local-inertial 0.34 m). **The SGS bar fails** and is an expected failure:
  at 5 m the local-inertial equations themselves store 0.84 of SWE, so the
  gap is the hydraulics, not the SGS geometry.

### Known issues (found, not changed)
- The SGS gap to 5 m SWE needs a hydraulic formulation with momentum on the
  SGS geometry (PROJECT_STATE, "Next").
- A local-inertial run can overrun its end time by up to 0.1 s: the 0.1 s
  floor on Δt (`FloodModel.jl`, run loop) is applied after the clamp to the
  remaining time (`planar_wall` `a5_sgs_wide` ends at 21 600.086 s).
- Output files and expected values written by these reruns record version
  0.7.1 (dirty tree): `FLOODA5_VERSION` was bumped after them.

## [0.7.1] — 2026-11-23

DGGS mesh families (WP3 part 3, branch `wp3c-dggs-meshes`; PATCH: default
results unchanged, no solver change).

- `mesh/dggs_families.py`: FloodA5 GeoParquet meshes of five discrete
  global grids, loaded with `--meshload`: H3 (`h3`), and through DGGAL IGEO7
  (ISEA7H, Z7 index), ISEA3H, HEALPix and rHEALPix. Level by `--res` or
  `--target-dx`, `--list-levels`. Cells intersecting the AOI; corner vertices
  snapped to one copy per vertex; shared-side adjacency checked against the
  library's neighbour lists.
- `docs/MESHES.md`: the mesh contract (what any mesh must provide), the
  families, levels near flood-model cell sizes, and each family's geometry at
  Carlisle. None of the DGGS is orthogonal at 55° N in FloodA5's metric
  (H3 4.7°, rHEALPix 7°, IGEO7 10–16°, ISEA3H 13.5°, HEALPix 33°; A5 20–37°).
- `FA.mesh_quality` (`analysis/mesh_quality.jl`): valence, area uniformity,
  non-orthogonality, skew, centre offset, face-orientation moments, vertex
  valence of any mesh.
- Tests: `test/test_dggs_meshes.jl` (in CI: generator, geometry, lake at rest
  under four options, mass conservation, HEALPix against healpix-geo),
  `test/analysis/test_mesh_quality.jl`.
- Python packages: `h3`, `dggal==0.0.6`, `ecrt==0.0.6`, `healpix-geo`
  (`setup.jl`, `ci/python-requirements.txt`). dggal 0.0.7's Windows wheel
  crashes on setup (two copies of its eC runtime in one process).
- Replay: only A5 meshes get an A5 level in the diagnostics panel.
- Plan and findings: `docs/notes/MeshFamilies_DGGS_Plan_2026-11.md`.

## [0.7.0] — 2026-11-18

SGS conveyance (MINOR; plan: `projectinstructions/FloodA5_SGS_Conveyance_Fix_Plan_2026-11.md`).
**Breaking for SGS meshes**: tables are layout 3; SGS meshes must be rebuilt
(`--meshgen … --flow-model sgs --mesh-only`). Standard flow and SWE are
unchanged. The results of the old scheme are kept in `cases/expected/v0.6.0/`
(and tag `v0.6.0`).

### Changed
- ⚠ **SGS face tables (layout 3).** Each face has one table, built from the
  DEM profile along the face on the face's own levels and held identically by
  both cells: flow area A, wetted width P and the conveyance integral
  K = Σ dx·h^(5/3) at 64 levels (denser near the sill) that reach above the
  highest point of the profile, continued analytically above them with the
  full face width (`A5Grid.face_table_from_profile`, `face_apk`; mesh columns
  `sgs_face_A/P/K`, `sgs_face_zr`, with `sgs_edge_sills` their lowest level).
  They replace the per-cell edge curves (`sgs_edge_area_curve`,
  `sgs_edge_perim_curve`), which were tabulated on each cell's own levels and
  stopped growing at the cell's highest DEM sample, and the ½(A_i + A_j),
  ½(R_i + R_j) average in the kernel (case `sgs_strip`: faces carried 39% and
  2.5% of their flow area 0.4 m above the floodplain). `edge_area_radius`,
  `flow_area_from_wse`, `wetted_perim_from_wse`, `hydraulic_radius_from_wse`
  are removed. Layout ≤ 2 meshes are refused (`FLOODA5_ALLOW_OLD_SGS_LAYOUT`
  is gone); `--rerun` of an SGS output written by ≤ 0.6.0 stops with that
  message. The SGS loop of the frozen `surfacewater/reference_steps.jl` reads
  the face tables too (a deliberate change of that file).
- ⚠ **SGS conveyance form**: `--sgs-conveyance 2d` (default) uses
  R = (K/A)^(3/2), i.e. A·R^(2/3) = Σ h^(5/3) over the face profile — the
  uniform-flow limit of the 2-D equations. `lumped` keeps one hydraulic radius
  A/P per face (for the record: overbank it gives the level of a cell-mean
  grid, +0.04 m on the strip).
- ⚠ **SGS limiter**: `--scheme recommended` gives SGS `--limiter positivity`
  and `--boundary-limiter positivity` (were `legacy`). The legacy donor cap,
  V/(2N) per face per step, held in-bank channels brim-full.
- ⚠ **SGS time step**: the depth of an SGS cell for the time-step limit is
  the hydraulic depth V/A_wet (was: capped at the cell's relief
  z_max − z_min, which ignored all water above a cell's highest ground), and
  a second limit follows from the faces: rate ½√(g·Σ(A_f/L_f)/A_wet)
  (`_sgs_face_rate`), which for a fully wet square cell is the usual
  √(g h)/Δx and is larger for a cell that holds only a sliver of a channel
  its faces convey. Without it such cells oscillated and held the channel up
  by up to 0.5 m on the A5 strip. The wetted area is floored at 2% of the
  cell (`SGS_CFL_AREA_FLOOR`). The A5 strip in bank takes 24 300 steps (0.6.0: 5 650).

- ⚠ **SGS tables from a working grid.** `build_sgs_tables!` covers each cell
  with a regular grid in a local metric frame (`--sgs-samples`, default 1600
  points; was 512 Halton candidates whatever the cell or DEM) and takes the
  storage curve from four samples per grid cell. The cell's lowest and
  highest ground are taken over the grid and the profiles of its sides; faces
  are sampled at midpoints, half a pixel apart in metres (a geographic DEM's
  pixel was converted without cos φ). Volume tables on the strip: within 0.3%
  of the terrain on Cartesian (was 0.3%), 3% at worst on A5 (was 13%).
- ⚠ **SGS connectivity** (`--sgs-connectivity on|off` at mesh generation,
  default on). A point of a face conveys only from the level at which it is
  connected, below the water, to the main basins of both cells
  (`_cell_connectivity`: the first region of ground below a rising level to
  reach two sides of the cell). A barrier inside a cell closes the faces
  behind it up to its crest, or to the sill of a gap through it. Until now a
  wall narrower than a cell passed water as soon as the water reached it
  (case `planar_wall`: 58–64% of the inflow, 2.9 m below the crest); now
  nothing passes. `sgs_face_raise` in the mesh records the change per face.
- ⚠ **SGS flow-path geometry** (`--sgs-path on|off`, default on). For cells
  less than half wet the slope across a face is taken over the distance
  between the two cells' wetted-area centroids and the face's flow area is
  projected on that line (`_sgs_path`, `wet_centroid`; mesh columns
  `sgs_wet_cx/cy`); fully wet cells are unchanged. A channel crossing A5
  cells in a zig-zag was 0.054 m high in bank on the strip; now 0.010 m low.
- ⚠ **SGS open boundaries.** Polygon sides on the mesh boundary have face
  tables like any face (was: a rectangle of the side's width above the
  cell's lowest ground; still the fallback where the DEM does not reach).
  The bed slope of the normal-depth outflow is the slope of the local valley
  floor (`_sgs_boundary_slopes`), at least 1e-4 (was: the difference of two
  cells' mean elevations, 21% at the Eden's outlet from the Carlisle domain).
- ⚠ **SGS Courant number**: 0.5 by default with `--flow-model sgs` (0.7
  otherwise). At 0.7 the SGS water surface in deep, fast channel flow breaks
  into cell-scale oscillations (Carlisle at the peak); 0.5 and 0.35 agree.
- `mesh/repair_sgs_slot_order.py` is removed (it repaired tables to layout 2,
  which is now refused). `visualisation/visualise_mesh.jl` reads the face
  tables.
- Case runner: a run's identity no longer depends on the case of a Windows
  path or on its slash direction.

### Results
- `sgs_strip` (8 h; analytic 2-D level δ −0.267 / +0.372 m). Cartesian 20 m:
  in bank −0.279 m, storage 3.50 m²/m (3.57); overbank +0.362 m, 26.7
  (27.3). A5 res 18: in bank −0.277 m, 3.50; overbank +0.340 m (2-D for its
  own width +0.290, local-inertial on the same mesh +0.390). All steady.
  0.6.0: −0.008 m (brim-full), +4.75 m and still filling, out of bank on A5.
  All eight expected failures of the case now pass and are ordinary checks.
- `planar_wall`: nothing passes the 4 m wall (was 58–64% of the inflow); the
  pond reaches 7.07–7.14 m (level pool 7.12, crest 8.05). Its two expected
  failures are ordinary checks again.
- `planar_embankment`: water passes at the notch (first at 842 s, upstream
  level 5.25 m; sill 5.0, crest 7.0) and nowhere else.
- `carlisle` (6 h, rain): SGS stores 1.755 Mm³ (0.6.0: 4.30; local-inertial
  3.37, SWE 2.69). The regression pin is re-recorded.
- `carlisle_peak` (55.5 h): SGS stores 5.94 Mm³ (0.6.0: 26.7), 0.57 of the
  SWE reference where local-inertial stores 0.76; its water surface is a
  median 0.89 m below SWE (local-inertial 0.53 m). SGS is smooth and
  time-step converged but conveys more than local-inertial. **The check
  "SGS no further from SWE than local-inertial" fails** and is kept as an
  expected failure. Against 5 m references (case `carlisle_peak_fine`,
  plan §9.3a, HYDRAULICS §15.13) the 22 m SWE run stores 24% more than 5 m
  SWE, so it is not a reference; SGS is the 22 m model closest to the 5 m
  local-inertial solution (level −0.14 m median, rms 0.24 m), but
  local-inertial conveys more than SWE at 5 m, and against 5 m SWE SGS
  stores 0.70 (22 m local-inertial 0.94, by compensating errors).
- Checks changed where they referred to the old scheme: the strip's default
  run is compared with the 2-D analytic (was the lumped one), tolerances
  0.03 m / 5% overbank (were 0.10 m / 10%); its `--limiter positivity` jobs
  are replaced by `--sgs-conveyance lumped` jobs; its A5 overbank check
  compares SGS and local-inertial with the 2-D answer for the strip's own
  width. Expected values of `sgs_strip`, `planar_wall`, `planar_embankment`,
  `carlisle` and `carlisle_peak` are re-recorded.
- Cost: the A5 strip in bank takes 24 300 steps (5 650 in 0.6.0); Carlisle
  peak 181 000 (131 000).

### Known issues (found, not changed)
- DEM sampling is half a pixel off for pixel-is-area rasters, in every
  engine (`_affine_to_pixel` / `_bilinear`); see plan §9.4.
- Standard flow's open-boundary slope is taken from two cells' mean
  elevations, as SGS's was.
- The η filter is not implemented for SGS (hence its Courant 0.5).
- SGS faces have no critical-flow limit: `planar_embankment` passes ≈ 9.8 m³/s
  through the 4 m notch at ≈ 1.07 m of head, above critical flow (≈ 7.5 m³/s
  for a 4 m rectangle).

### Added
- `cases/expected/v0.6.0/`: the SGS metrics, table diagnostics and strip
  series of the scheme up to 0.6.0, for before/after comparison.
- **Case `carlisle_peak_fine`**: the `carlisle_peak` event on the 5 m
  Cartesian mesh (582 012 cells), local-inertial and SWE on the GPU — the
  fine reference for the 22 m runs (docs/TEST_CASES.md §3).
- `notebooks/04_sgs_strip.ipynb` rewritten as diagnosis, fix and result
  against the 0.6.0 record.
- `notebooks/01_planar.ipynb`: the `planar_wall` case (new section) and the
  embankment against the 0.6.0 record; `notebooks/03_carlisle.ipynb`: SGS
  compared like for like (storage, mean depth, level where both are wet,
  wetted area from its tables) and an optional section against the 5 m
  references.
- **Analysis: fine-to-coarse comparison** (`analysis/aggregate.jl`):
  `FA.assign_to_cells`, `aggregate_fine` / `aggregate_onto`, `compare_to_fine`
  (a fine run aggregated onto a coarse mesh's cells: volume, wetted fraction,
  level of the wet fine cells), and SGS tables read from the mesh GeoParquet
  without Python (`load_sgs_tables`, `sgs_tables`, `wetted_fraction`,
  `load_mesh_columns`). Tests in `test/analysis/test_aggregate.jl`.
- ⚠ `carlisle` / `carlisle_peak`: the SGS flooded area (`wet_area_0p1*`) is
  the area wetter than 0.1 m from its tables (was whole cells by SGS depth,
  measured from the lowest ground: 4.96 km² at 6 h, now 1.79). Re-recorded.

SGS conveyance fix, Phase 0 (measurement; no model change).

### Added
- **Registry case `planar_wall`** (`cases/registry/planar_wall.jl`,
  docs/TEST_CASES.md §2d): a 3 m wall with no notch across the planar slope —
  40 m wide, and 4 m wide (narrower than a cell, placed inside the cells of
  both meshes) — with an inflow that provably leaves the level-pool level
  0.84–0.93 m below the crest (wedge storage). SGS and standard flow on A5
  res 18 and Cartesian 20 m (8 runs). Checks state the correct behaviour (no
  water downstream of the wall). Result (0.6.0): the 40 m wall holds in every
  run; **SGS passes the 4 m wall as soon as the water reaches it** (A5: 722 s,
  124 660 m³ = 58.5% of the inflow downstream at 6 h; Cartesian: 962 s,
  136 972 m³ = 64.3%), 2.9 m below the crest, wherever the water touches the
  wall. Those two checks are expected failures (`xfail`: SGS conveys through
  faces from the DEM profile on the face line only; a barrier inside a cell
  is not seen) until SGS connectivity (fix plan, Phase 3). Standard flow on
  the thin wall is checked against the cell-mean ridge it sees (5.36 /
  5.63 m), which it overtops early. Expected values:
  `cases/expected/planar_wall.toml` (the six passing runs and the design).
- `planar_embankment`: metrics (no new checks) of where water crosses the
  embankment — the first-row cells downstream that hold water at the first
  crossing and through time, by distance from the notch, cells on the
  embankment's top, and downstream volume by band. Result: nothing crosses
  the 40 m embankment away from the notch in either run. The 61 existing
  expected values are unchanged; the new keys were added with `baseline`.
- `test/test_cases.jl` C5: `planar_wall` is registered, well formed, its
  design holds and its expected-failure marks are in place (no simulation).

### Fixed
- `generate_planar_embankment_dem.py --notch-width 0` now guarantees no
  notch (the `|y − y_c| ≤ w/2` test would open a pixel row whose centre lies
  on the centre line, i.e. with an odd number of rows). Output for existing
  arguments is unchanged.

### Known issues (found, not changed)
- DEM sampling is registered half a pixel off: `_affine_to_pixel`
  (`mesh/A5Grid.jl`) returns corner-based pixel coordinates and `_bilinear`
  treats them as centre-based, so every DEM sample (cell means, SGS tables,
  face profiles) is taken half a pixel east and south of its position
  (docs/TEST_CASES.md §2d, "A wall on a face").

## [0.6.0] — 2026-11-15

Float32 on the device backends and a benchmark suite (MINOR). Float64
results do not change: end states of every solver and scheme (CPU and
`ka-cpu`, A5 and Cartesian) and the determinism fingerprints are bit-identical
to 0.5.1.

### Added
- **`--precision float64|float32`** (default `float64`; `run_flood_model(…;
  precision = :float32)`), for `--backend gpu` and `ka-cpu` with
  `--flow-model standard` and `swe`. Refused with `--backend cpu` and with
  `--flow-model sgs` (SGS follows its review). Depths, fluxes and velocities
  are Float32; cell volumes and the mass totals stay Float64, and water
  levels are formed relative to a local datum from bed differences taken in
  Float64, so the result does not depend on the elevation datum
  (`surfacewater/precision.jl`: `@fp`, `AbsLevels` / `RelLevels`). Output
  files stay Float64; the precision is recorded in the run record and
  `--rerun` reproduces it. Design: review plan §7.3; ARCHITECTURE.md §6a.
- `test/test_precision.jl` (CI, on `ka-cpu`): Float32 against Float64 for
  SWE and standard flow on Cartesian and A5 meshes, mass conservation, lake
  at rest, datum independence, relative levels in Float64, the refusals and
  the run record.
- **Benchmark suite** `benchmarks/` (`julia --project=. benchmarks/run.jl`,
  `benchmarks/README.md`): step throughput on 256²–2048² grids, CPU thread
  scaling, and whole Carlisle runs (A5 res 18, Cartesian 20 m and 5 m;
  standard and SWE) on CPU, GPU Float64 and GPU Float32, each device run
  with its agreement with the reference (storage, extent CSI, depth
  differences) and its conservation error. Results are kept per machine in
  `benchmarks/results/<host>-<os>.json` (committed); first file:
  `c002it-windows.json`.
- **`notebooks/05_performance.ipynb`**: runs the sections the machine it is
  opened on has no results for, and compares all machines with results.
- `test/benchmark_backend.jl`: `--configs cpu,gpu64,gpu32[,kacpu64,kacpu32]`,
  `--json FILE`, accuracy and mass columns, and `--min-cellsteps N` (the
  suite times at least 10⁸ cell-steps per grid: 20 steps of a 512² grid take
  a GPU 0.1 s, and gave rates wrong by up to a factor of three).
- Run summary: `wall_first5_steps_s` (set-up and the first five steps; on a
  GPU this is kernel compilation, about 40–50 s per process).

### Changed
- Kernel bodies (`kernels.jl`, `std_device.jl`, `swe_reference.jl`,
  `eta_filter.jl`, the flux functions in `flow2d.jl`) are generic in the
  float type. `KADevice` carries the precision and the level mode.
- `test/benchmark_sim.jl` and `test/run_benchmarks.*` are superseded by the
  suite's `threads` section (they need a configuration file that is no
  longer in the repository).

### Measured (Xeon E-2278G, 16 threads; RTX 4000 SFF Ada; `benchmarks/run.jl --force`)
- Step throughput at 2048² (million cell-steps per second), CPU / GPU
  Float64 / GPU Float32: standard 8.3 / 113 / 214; SWE 3.4 / 36 / 83.
  Float32 differs from the CPU by 1·10⁻⁶ m there (26 steps) and by at most
  8·10⁻⁶ m on any grid (256², 1 528 steps). Below
  about 3·10⁵ cells Float32 gains little (standard, 512²: 64 / 60).
- Carlisle 5 m (582 012 cells, 1 h), SWE: GPU Float64 893 s, Float32 388 s;
  standard: CPU 328 s, GPU Float64 103 s, Float32 94 s (about 50 s of each
  GPU run is compilation). At 30 000 cells the GPU is slower than the CPU
  for standard flow in either precision.
- Float32 against Float64 at the end of the Carlisle runs: storage within
  1.4·10⁻⁴, extent CSI ≥ 0.997, conservation error ≤ 1·10⁻⁸. On A5 with the
  standard solver, the differences are those of GPU Float64 against the CPU
  (round-off amplification, HYDRAULICS.md §15.5), not of the precision.

## [0.5.1] — 2026-11-12

SGS diagnosis (PATCH): the model does not change.

### Added
- Registry checks can be marked as **expected failures**: `Check(…; xfail =
  "reason")` marks a check of the correct behaviour that the model is known to
  fail. It is reported as XFAIL (or XPASS once it passes) and does not fail
  the case. `sgs_strip` uses it for its eight SGS checks (`test/test_cases.jl`
  C4).
- **Case `sgs_strip`** (`cases/registry/sgs_strip.jl`, docs/TEST_CASES.md
  §2c) and **`notebooks/04_sgs_strip.ipynb`**: the SGS model on a synthetic
  4 km strip (0.1% slope, a 5 × 1 m channel a quarter of a 20 m cell wide) at
  3 m³/s (in bank) and 20 m³/s (overbank), against analytic normal levels,
  storage per metre and kinematic arrival times, and a 2.5 m reference.
  SGS, local-inertial and SWE on Cartesian 20 m, SGS and local-inertial on
  A5 res 18. The SGS tables are also checked against the terrain directly
  (`cases/scripts/sgs_strip_tables.jl`). DEM generator
  `cases/scripts/sgs_strip_dem.jl`; terrain and analytic hydraulics in
  `cases/scripts/sgs_strip_geometry.jl`; public names `FC.sgs_strip_*`.
  The model does not change.
- Findings (no fix yet; the case's SGS checks state the correct behaviour
  and fail): SGS storage is measured correctly (the tables' volumes match
  the terrain to 0.3%; overbank, the volume above the cell-mean bed equals
  the water volume), but SGS **conveyance** is wrong:
  - overbank, an edge's flow area stops growing once the water is above the
    cell's highest DEM sample (`build_sgs_tables!` tabulates edge curves on
    the cell's own z_min–z_max levels; `edge_area_radius` returns the top
    value above them), and face points above a cell's z_max never wet in its
    table. The 20 m strip's tables carry at most 4.9 m³/s at the bed slope,
    so at 20 m³/s SGS piles water up towards the inflow (δ 4.8 m above the
    floodplain against 0.37 m; still filling at 8 h). At the `carlisle_peak`
    SGS peak 85% of wet cells, holding 26.1 of 26.7 Mm³, are in this regime;
  - in bank, the legacy donor cap (SGS's default limiter) lets a cell pass
    at most V/(2N) per step, so a channel cell carries Q only once it holds
    2N·Q·Δt: at 3 m³/s the channel fills to the brim (storage 1.4× the true
    value). `--limiter positivity` gives the analytic level within 1 cm.

## [0.5.0] — 2026-11-12

Default engine change (MINOR): results change for runs that did not pass
`--flow-model`.

### Changed
- ⚠ **`--flow-model` defaults to `standard`** (local-inertial on cell-mean
  elevations with the `--scheme recommended` corrections); it was `sgs`. SGS
  becomes opt-in until its behaviour at high stage is understood: on
  Carlisle near the Eden peak (`carlisle_peak`, 0.4.4) it stores 2.5× the
  SWE reference, with the river about 3 m high (PROJECT_STATE). A synthetic
  test is in preparation. Pass `--flow-model sgs` to keep the old default.
  Every test and registry case already passes `--flow-model` explicitly.
- `--rerun` pins the recorded flow model and scheme when the original
  command left them to the default. A run made before 0.5.0 without
  `--flow-model` therefore reruns as SGS, as recorded, not as today's
  default (`test/test_output_format.jl` O7).
- **`--flow-model swe` is a full option**, not a benchmark only. It keeps
  inertia and advection, so it is the engine for dam breaks, rapidly varying
  or supercritical flow and flow around obstacles, and remains the reference
  for the local-inertial engines. It typically takes 5–10× the time steps of
  `standard`. Help text, README and USER_GUIDE updated.
- The `--flow-model` error message lists all three engines.

## [0.4.4] — 2026-11-11

Notebooks (PATCH). Neither the model nor the output format changes.

### Added
- **Jupyter notebooks** (`notebooks/`, Julia kernel "Julia FloodA5 1.12";
  setup in `notebooks/README.md`). Each describes every simulation, prints
  the exact commands from the case registry and documents the Python steps
  (DEM generator; A5 meshes through pya5). It runs the cases through the
  registry (reusing completed runs), checks them, and analyses and draws
  them with `FA`/`FP`:
  - `01_planar.ipynb`: `planar_slope`, `planar_embankment`
  - `02_channel.ipynb`: `channel`; the full series from its recorded
    metrics
  - `03_carlisle.ipynb`: `carlisle_peak` (the 6 h before the Eden peak)
    and `carlisle` (the recorded first-6 h window), each with where the
    local-inertial storage difference sits by depth class
- Committed without outputs. `notebooks/nbtools.jl` provides `strip` (writes
  JSON exactly as Jupyter does), `check` and `execute` (headless).
  `test/test_notebooks.jl` (in CI) checks the kernel, that there are no
  outputs, and that every code cell parses.
- Public registry names for notebooks and scripts (`FC.python_command`,
  `FC.planar_params`, `FC.log_mass_balance`, …), checked in
  `test/test_cases.jl`.
- **Case `carlisle_peak`**: the event from t = 0 to the River Eden's peak
  (1273 m³/s at 55.5 h), river inflow only. It compares the 6 h before the
  peak, local-inertial vs SWE on A5 res 18 and Cartesian 20 m, plus SGS.
  - At high flow the local-inertial default stores **less** than SWE: 0.76×
    on A5 and 0.85× on Cartesian at 55.5 h, with CSI 0.87 / 0.92. That is the
    opposite of the early window's 1.25× / 0.99×.
  - SGS stores 2.5× SWE, with the Eden about 3 m high. This is flagged for
    investigation and has no check.

### Changed
- Case `carlisle`: its 10 mm/h uniform rain is labelled as a test forcing (60
  mm in 6 h, not the event's rain). Two no-rain local-inertial runs show
  that the rain-on-grid sheet makes most of the 6 h flooded area: 3.06 vs
  1.25 km² on A5, 2.32 vs 0.95 km² on Cartesian. There is a new
  `wet_area_0p1_km2` metric and a check.

## [0.4.3] — 2026-11-11

Visualisation (PATCH). Simulation results and the output format do not change.

### Added
- **Static figures** (`visualisation/FloodA5Plots.jl`, module `FloodA5Plots`, `FP`;
  CairoMakie, from output files alone — no model, no Python): `fieldmap`/`fieldmaps`
  (maps at a frame or a runs × times grid, elevation basemap, sources from
  the run record), `difference_map`, `extent_map` (hits/misses/false alarms,
  CSI), `timeseries`, `storage_plot`, `mass_balance_plot`; `…!` forms compose
  panels for notebooks. A Carlisle res-18 map takes ~0.9 s. Makie-free parts
  (`visualisation/plots/core.jl`: colour ranges, frame matching, extent
  classes, projections) are tested in CI (`test/test_plots.jl`); every plot
  type is rendered by the local `test/test_plots_render.jl`.
  `test/channel_bench/plot_channel.jl` uses its house style (byte-identical
  PNGs).
- **Replay of an output file in the GLMakie viewer**: `visualisation/replay.jl
  RUN.h5` (or `FloodModel.jl --replay RUN.h5`) opens the `--vis makie` window
  on a recorded run, with a frame slider, a playback-speed slider and
  Pause/Play; `--fps`, `--var`, `--from`, `--paused`, `--png`, `--mesh`
  (format-1 files). The time-series strip shows the whole run: domain volume
  and wet cells from the file, input volume rebuilt from the run record and
  checked against `/summary`, removed volume per frame for closed boundaries
  only (open: added − domain plus the recorded end values). Data layer
  `visualisation/replay_data.jl` (`FloodA5Replay`, Makie-free, tested by
  `test/test_replay.jl` in CI); `MakieVisualiser.replay`, `replay_goto!`;
  `MakieVisualiser.start` gains `show_window`. The live path is unchanged
  (`push_frame!` now shares `_set_fields!`/`_update_ring_bars!` with replay).

### Changed
- `visualisation/FloodViewer.jl` reads the mesh in pure Julia (`FA`) — from
  the output file for format 2, so the parquet argument is optional — instead
  of through Python; its emoji button labels (which Makie 0.24 cannot render)
  are plain text; `main()` runs only from the command line.
- `visualisation/view_h5_output.jl --animate` uses the mesh embedded in a
  format-2 file; `--mesh` is needed only for format-1 files.

## [0.4.2] — 2026-11-11

Test-case registry (PATCH). Simulation results do not change. The output's
`/summary` gains two attributes, and its volumes are now filled in.

### Added
- **Test-case registry** (`cases/`, module `FloodA5Cases`; `docs/TEST_CASES.md`):
  - `julia --project=. cases/run.jl list | show | prep | run | check |
    baseline CASE`.
  - Each case generates its own inputs (DEM, meshes, hydrographs) in
    `test/case_runs/<case>/`, runs `FloodModel.jl` with explicit flags, and
    computes its metrics with `analysis/`.
  - It then checks physical expectations and compares with the expected
    values in `cases/expected/<case>.toml`, recorded with the version and
    commit that produced them.
  - A run is reused when its output records the same command line.
  - Cases:
    - `point_spread_smoke` (CI)
    - `point_spread`: A5 res 16/18, Cartesian 25/12.5 m
    - `planar_slope`: N/S symmetry on a 0.1% plane
    - `planar_embankment`: SGS passes water through a sub-cell notch near
      its sill, 1.8 m below the crest; standard flow only at its cell-mean
      crest
    - `channel`: 16 runs of the channel series
    - `channel_series`: the full 224 runs; its jobs and meshes reproduce
      the recorded series bit for bit
    - `carlisle`: 6 h, local-inertial / SWE storage 1.25 on A5 and 0.99 on
      Cartesian, as recorded in HYDRAULICS §15.11
  - `test/test_cases.jl` (in CI) runs the smoke tier end to end.
- `/summary` attributes `vol_applied_m3` (what the time stepping added) and
  `conservation_error_m3` (= applied − stored − removed).
  `mass_balance_error_m3` (= exact input − stored − removed, as the run log
  reports it) also contains the sources' first-order time integration: rates
  are evaluated at the start of each step. That is 4.7% on a 600 s triangular
  hydrograph at default Δt, and zero for constant rates.

### Fixed
- ⚠ The end-of-run mass balance was never computed. `/summary`'s
  `vol_added_m3`, `vol_removed_m3`, `vol_domain_m3` and
  `mass_balance_error_m3` were 0 in every 0.4.0/0.4.1 output, and the timing
  report's mass-balance table was never printed.
- `FA.storage` and `FA.compare` reported depth·area as storage for SGS runs.
  SGS depth is measured from the cell's lowest point, so the store was
  overstated (+24% on the embankment case); they now use the stored volume.
- Mesh generation used fixed temporary file names in `mesh/`, so two mesh
  generations in one checkout could corrupt each other. The names are now
  unique per process.

### Changed
- `test/planar_embankment/test_planar_embankment.jl` is removed, replaced by
  the `planar_embankment` case. It was broken by design: its DEM had been
  regenerated without the embankment for the planar-slope tests; it measured
  the upstream water level over dry cells too; and its source was too small
  for its depth check.
- Twelve superseded run scripts moved to `test/archive/` (with a README).
  They rely on the pre-0.3.0 defaults and no longer reproduce their recorded
  numbers; the README maps each to its registry case.

## [0.4.1] — 2026-11-11

Analysis tooling only (PATCH). Neither the model nor the output format changes.

### Added
- `analysis/FloodA5Analysis.jl` (module `FloodA5Analysis`, `FA`): one module
  for loading runs and computing metrics, in pure Julia. It does not include
  `FloodModel.jl` and needs no Python; it loads in about 3 s.
  - `Run` / `MeshGeom`: frame times, mesh geometry and run record; fields by
    frame (`depth`, `wse` SGS-aware, `speed`, …); frames at matched times;
    storage; local coordinates.
  - Format-1 (≤ 0.3.x) runs: geometry from the mesh's GeoParquet
    (`load_run(p; parquet = …)`), read through ArchGDAL's Parquet driver and
    matching the model's areas, ring convention and neighbour order. Runs on
    a re-labelled mesh copy are matched by row (`match = :row`).
  - Metrics: run vs reference (storage ratio, rms Δh, CSI, bias, deep-water
    speed) and twin-run divergence; point-spread and planar-slope shape and
    direction; checkerboard and velocity noise; straight-channel series.
- `test/test_analysis.jl` (in CI) with `test/analysis/test_*.jl`: the
  metrics checked on synthetic fields with known answers; the GeoParquet
  mesh checked against a format-2 file's mesh.

### Changed
- The analysis scripts are now thin command-line wrappers over `FA`, and
  none of them includes `FloodModel.jl` any more: `wp1_metrics.jl`,
  `diag_vs_reference.jl`, `diag_divergence.jl`, `wp2_checkerboard.jl`,
  `channel_bench/analyse_channel.jl`, `test_point_spread.jl`,
  `test_octagonal_anisotropy.jl`, `test_planar_slope.jl` and
  `test_planar_symmetry.jl`. Same flags, same printed output and CSVs on
  existing runs. The channel series' `metrics.csv` is byte-identical over
  all 336 runs, and the analysis takes 3m41 instead of 5m44. The mesh
  argument of `diag_vs_reference.jl` and `wp2_checkerboard.jl` is optional
  for format-2 runs.

## [0.4.0] — 2026-11-10

Output format change (MINOR). Simulation results are unchanged: every
time step is computed as in 0.3.3; only the HDF5 file layout and its
contents change.

### Changed
- ⚠ **HDF5 output format 2** (`docs/DATA_FORMATS.md` §2). Time series are
  one dataset per variable, `/results/<var>` (n_frames × n_cells in C
  order), instead of one `/frames/NNNNNN` group per output time. Against
  format 1 on existing runs (`test/bench_output_format.jl`):
  - time series of cells read 2.4–28× faster
  - whole variables read 3.0–5.8× faster
  - file size within +2.5% on 25-frame runs; 4.6× smaller with 241 frames
  - writing 4–11% slower, tens of ms per frame

  Scripts that read `/frames` directly no longer work on new files; read
  through `io/FloodA5Output.jl`, which reads both formats. Re-run earlier
  runs to get format-2 files.

### Added
- The output records how to reproduce its run:
  - `/run`: version, git commit (and the patch if the tree was dirty), the
    command line, every option after the `--scheme` defaults, backend,
    threads, cell order, and the environment's `Project.toml` and
    `Manifest.toml`
  - the input files (hydrographs, `.bci`/`.bdy`, `--bc-file`, friction
    raster; files over 64 MB by checksum only)
  - the mesh: its GeoParquet file (`/mesh/source`), cell polygons, neighbour
    lists and cell areas
  - `/summary` at the end: completed, steps, mass balance, wall time
- `--rerun FILE.h5 [flags…]`: runs the recorded simulation again from the
  embedded mesh and inputs. Flags given with it replace the recorded ones.
  Same code and backend: bit-identical frames.
- `--embed-mesh full|geometry` (default `full`): `geometry` stores the
  polygons and the mesh file's checksum but not the file, for sweeps on a
  large SGS mesh (Carlisle res-18 SGS: 179 MB).
- `io/FloodA5Output.jl` (module `FloodA5Output`, `FO`): writer, reader
  (`read_frame`, `read_var`, `read_series`, `frame_times`, `cell_polygons`,
  `run_info`, …) and reproduction (`extract_mesh`, `rerun_argv`), without
  depending on `FloodModel.jl`. All scripts that read output now use it.
- A mesh without elevation data is recorded with the z = 0 the model runs it
  at (format 1 wrote NaN).
- `run_simulation!` called directly (not through `run_flood_model`) creates
  its output file, with the mesh but no run record, replacing any file at
  that path. Format 1 needed the file to exist already and appended to it.
- `test/test_output_format.jl` (O1–O6, in CI): run record and geometry,
  `--rerun` bit-identical with the original mesh and inputs moved away (also
  for a mesh generated in the run, and with `--embed-mesh geometry`), the
  format-1 reader, and a direct `run_simulation!` call.
- `SHA` (standard library) as a dependency.

## [0.3.3] — 2026-11-10

Documentation and housekeeping only (PATCH); no code changes.

### Changed
- README "Development Roadmap": what was done in 0.2.1–0.3.2, and the next
  phase (consolidation: self-describing HDF5 output, an analysis module, a
  test-case registry, HDF5 replay in the GLMakie viewer, notebooks).
- `CLAUDE.md` status updated; `projectinstructions` (supplementary repo)
  updated to its 2026-11-10 `PROJECT_STATE.md` revision.

## [0.3.2] — 2026-11-02

Default results unchanged (PATCH): a benchmark series and documentation only.

### Added
- `test/channel_bench/`: the straight-channel representation series — a
  20 m channel at 7 orientations and 2 offsets on A5 (res 17–20) and
  equal-area Cartesian grids, with SWE and the local-inertial default
  (mesh and job generation, metrics, figures). `docs/TEST_CASES.md` §7.

### Findings (see `HYDRAULICS.md` §15.12, figures in `docs/figures/`)
- Both meshes lose conveyance in the same way as the channel narrows
  below a cell (stage error about 1.1 m at 44 m cells, ≤ 0.15 m at 5.6 m).
- A5 is not orientation-free. Cartesian is worst at 45°, A5 at 0–15° (at
  51° N, 0° E). The spread over orientations is as large on A5 or larger,
  and neither mesh is better overall. Locally, A5 faces lie in six fixed
  directions.
- On these in-bank cases the local-inertial default is as close to normal
  depth as SWE, or closer.

## [0.3.1] — 2026-11-02

Default results unchanged (PATCH): the CPU path is bit-identical to 0.3.0
(Carlisle 6 h, A5 and Cartesian standard flow and A5 SGS, `--cell-order
file`, every frame).

### Added
- `--backend cpu|gpu|ka-cpu` (WP5): every flow model (standard, SGS, SWE)
  runs its time steps on CPU threads or an NVIDIA GPU from one code base.
  Each pass is a kernel body launched by `foreach_index!` — Polyester on
  the CPU, KernelAbstractions on a device; the state stays on the device
  and is copied back for output and log lines. CUDA.jl loads only for
  `--backend gpu`; `ka-cpu` runs the device path on the CPU, for testing.
  The device path needs edge momentum and the local CFL (the defaults).
  Open-boundary outflow (Phase D) runs in dependency levels that reproduce
  the serial CPU order. `docs/ARCHITECTURE.md` §6a.
- GPU throughput against 16 CPU threads (all cells wet, 10⁶ cells): standard
  flow 93 vs 8.4, SWE 29 vs 2.7 million cell-steps per second; the GPU is
  faster from about 10⁵ cells (`test/benchmark_backend.jl`; per-phase
  timing in `test/profile_backend.jl`).
- `test/test_backend.jl` (K1–K5, in CI): the device path on the CPU is
  bit-identical to CPU threads for all three solvers; on a GPU
  (`FLOODA5_TEST_GPU=1`) single steps agree to 10⁻¹⁵. Over a 6 h Carlisle
  run the GPU matches the CPU to 3·10⁻¹¹ m on Cartesian; on A5 the
  solvers amplify round-off at wet/dry fronts, and the GPU run departs from
  the CPU run exactly as much as a CPU run in another cell order does
  (storage within 3·10⁻⁴).
- KernelAbstractions and Adapt as dependencies.

### Fixed
- Start-up time with the diamond face gradient (the default): building its
  vertex table was quadratic in the number of vertices (51 s for 65 000
  Cartesian cells, hours for 10⁶); now linear (4 s). Same table.

## [0.3.0] — 2026-10-30

⚠ Default results change for `--flow-model standard` (MINOR), and for
`--flow-model sgs` through its open boundaries. SWE is unchanged.

### Changed
- ⚠ `--scheme recommended` (the default) for standard flow is now the
  Δt-consistent scheme: positivity limiter (also at open boundaries), no
  Q-centring (θ = 1), η filter C_s = 0.05, with the diamond-wetdry face
  gradient, vector friction and local CFL as before. It is the
  local-inertial configuration closest to the full shallow-water reference
  on A5 and Cartesian meshes and converges with resolution; the 0.2.x
  default stored 60–80% more on the Carlisle test and did not converge
  (HYDRAULICS.md §15.11).
- `--boundary-limiter`, `--eta-filter`, `--momentum-damping` and
  `--momentum-damping-scale` take their defaults from `--scheme`
  (`scheme_options` gains `eta_filter`, `momentum_damping`,
  `momentum_damping_scale`; `scheme_boundary_limiter`). Momentum damping is
  off in every scheme.

### Fixed
- ⚠ Open (ZeroGradient) boundaries extrapolated the ghost water level from
  the most *outward* neighbour (a comparison with the wrong sign) — one
  along the boundary — so outlets held water back and narrow domains leaked
  through their sides. `--open-boundary normal` (the default for standard
  and SGS flow under `--scheme recommended`) extrapolates the bed slope
  from the inward neighbour at the boundary cell's depth: a free outflow at
  normal depth. `--open-boundary legacy` (and `--scheme v0.2`/`legacy`)
  keeps the old behaviour. FlowState field 43 `open_boundary`, with a
  42-argument constructor shim. Tests T-BC11/12.

### Added
- `--scheme v0.2`: the 0.2.x default, bit-identical to 0.2.5
  (`scheme_options(:v02, …)`).

### Known trade-off
- More velocity noise in deep channels than the 0.2.x default (dv_rms
  0.65 vs 0.24 m/s on A5 Carlisle); `--momentum-damping 0.05` reduces it.

## [0.2.6] — 2026-10-30

Default results unchanged (PATCH): only the opt-in `--flow-model swe` changes.

### Fixed
- ⚠ `--flow-model swe` (the R1 reference) on thin films over a slope
  (rain-on-grid). The second-order hydrostatic reconstruction used
  cell-centre beds at the faces, removing the bed step from every downstream
  face depth; it now reconstructs the face bed (z_L = η_L − h_L, with a
  limited depth gradient) with the centred bed source of Audusse et al.
  (2004, §4), and the thin-film depth bound is no longer needed. The
  semi-implicit Manning factor took |q| from the predicted state, which
  moved its fixed point and slowed a 2 cm sheet by 36–58%; it now uses |q|
  from the stage start. Carlisle 6 h storage with the reference falls from
  3.44 to 2.69 Mm³ (A5) and 2.63 to 2.33 Mm³ (Cartesian).

### Added
- `test/test_swe_reference.jl` S10: thin sheet flow at normal depth.

### Findings (see `HYDRAULICS.md` §15.10, rewritten)
- Against the corrected reference, every local-inertial scheme is more
  dissipative; the η filter alone is closest (Carlisle storage +5%
  Cartesian, +26% A5) and the momentum damping only adds to it. The 0.2.5
  conclusion that momentum damping 0.05 matched the reference does not hold.
- Resolution (Cartesian 40/20/10 m): the reference converges (3.15/2.33/2.11
  Mm³); the η-filter scheme converges alongside it, 4–8% above; the 0.2.x
  default does not converge (3.80 → 3.83 from 20 to 10 m).

## [0.2.5] — 2026-10-29

Default results unchanged (PATCH): the default-scheme Carlisle run is
bit-identical to 0.2.4 on A5 and Cartesian (`--cell-order file`, 4 h, every
frame).

### Added
- `--flow-model swe`: a full shallow-water reference solver (R1 of the
  deep-channel damping work) on any polygon mesh. HLLC fluxes with
  hydrostatic reconstruction (well-balanced, positivity-preserving); MUSCL
  with WLSQ gradients and the Barth–Jespersen limiter plus SSP-RK2
  (`--swe-order 2`, default; `1` for first order); point-implicit Manning
  friction; optional eddy viscosity `--swe-viscosity C_E`. It uses the same
  volume, sources, rainfall and boundary types as the other solvers; open
  boundaries are outflow-only, as in the standard solver. Struct-of-arrays
  per-face/per-cell kernels without atomics, as a GPU backend needs
  (`surfacewater/swe_reference.jl`, `swe_types.jl`). FlowState field 42
  `swe`, with a 41-argument constructor shim; GhostEdge gains the outward
  face normal and midpoint offset (8-argument constructor kept).
- `test/test_swe_reference.jl` (S1–S9): lake at rest, mass and positivity,
  Stoker and Ritter dam breaks, open-boundary mass balance, uniform Manning
  flow, eddy viscosity, HDF5 velocity. Determinism fingerprints
  `r1_swe_order2`, `r1_swe_order1_visc`.
- `test/bench_swe_dambreak.jl` (circular dam break, A5 vs Cartesian vs a
  fine grid) and `test/diag_vs_reference.jl` (storage, rms depth, extent CSI
  and deep-water speed of runs against a reference run on the same mesh).

### Findings (see `HYDRAULICS.md` §15.10)
- Carlisle, against the reference on the same mesh: the recommended scheme
  stores 42–44% more and moves deep water at less than half the speed. The
  Δt-consistent scheme with the η filter and weak momentum damping (0.05,
  wave) matches storage within 1–2% on A5 and Cartesian.
- The reference converges in Courant number and is insensitive to round-off
  and to a physical eddy viscosity, but not in resolution: 40/20/10 m
  Cartesian grids store 3.56/2.63/2.18 Mm³ at 6 h. A5 res-18 behaves like a
  28–37 m Cartesian grid on Carlisle's narrow channels; on a smooth dam break
  both meshes are equally accurate.

## [0.2.4] — 2026-10-28

Default results unchanged (PATCH).

### Added
- `--momentum-damping C_m` and `--momentum-damping-scale wave|flow`
  (experimental, standard flow with the diamond gradient and vector
  friction; D6′ of the deep-channel damping work). A divergence-free damping
  of the circulating part of the face discharges: the vertex circulation
  drives a streamfunction correction, so it moves no water, leaves the
  gravity-wave dynamics alone and vanishes for uniform flow. Eddy viscosity
  ν = C_m·(√(gh) or |u|)·ℓ, a rate in physical units
  (`surfacewater/momentum_damping.jl`). Default 0 (off). FlowState fields
  40–41, with a 39-argument constructor shim. `test/test_momentum_damping.jl`
  (M1–M5); determinism fingerprint `d6_momentum_damping`; configurations in
  `test/diag_step_spectrum.jl`.

### Findings (see `HYDRAULICS.md` §15.9)
- On the Δt-consistent baseline with the η filter, momentum damping removes
  the remaining velocity noise (A5 Carlisle dv_rms 0.65 → 0.18 m/s at wave
  0.2; recommended 0.24) and keeps the runs Δt-converged. Cartesian twin
  divergence falls to 10⁻¹⁰ m.
- It is an eddy viscosity: lateral momentum exchange slows the channels and
  raises 6 h storage by 2–25% depending on C_m, at ν one to two orders above
  physical values. On A5 it adds a small planar asymmetry (up to 0.03).
  Choosing C_m needs a full shallow-water reference.

## [0.2.3] — 2026-10-28

Default results unchanged (PATCH).

### Added
- `--eta-filter C_s` (experimental, standard flow; D4 of the deep-channel
  damping work). A conservative free-surface high-pass filter: after the
  volume update, water is exchanged across wet faces in proportion to the
  jump in each cell's residual from a local planar fit of the WSE, at a rate
  C_s·√(g h)/ℓ that does not depend on Δt (`surfacewater/eta_filter.jl`). It
  leaves a lake at rest and planar surfaces untouched, conserves volume,
  keeps volumes non-negative, and has no wet/dry switch. Default 0 (off).
  `test/test_eta_filter.jl` (E1–E6); a determinism fingerprint
  (`d4_eta_filter`); filter configurations in `test/diag_step_spectrum.jl`.

### Findings (see `HYDRAULICS.md` §15.8)
- Why the square grid needs damping: the forward–backward step is neutral
  for every resolved mode. At Courant 0.7 the Cartesian checkerboard sits at
  98% of its stability limit (C* = 1/√2). A5 has no checkerboard mode
  (C* = 0.876). Damping the discharge, as Q-centring does, lowers the limit
  (κ < 4 − 2β); damping the water surface raises it (κ < (4 − 2β)/(1 − β)).
- In steady uniform flow 3 m deep at Δt = 8 s, the recommended scheme loses
  11% of the Manning conveyance (8° deflection) to the volume limiter. The
  positivity limiter is exact, with or without the filter.
- With `--limiter positivity --q-centre-theta 1 --boundary-limiter positivity
  --eta-filter 0.05` on Carlisle:
  - A5 stays Δt-converged (3.381–3.386 Mm³) and reaches the recommended
    scheme's surface-extrema level.
  - Cartesian goes from chaotic (twin divergence 56 cm) to reproducible at
    round-off (2.3 µm).
  - The remaining gap is velocity noise in shallow sheet flow, which a
    surface filter cannot reach.

## [0.2.2] — 2026-10-25

Default results unchanged (PATCH).

### Added
- `--limiter-stats` (diagnostic, D1b of the deep-channel damping work): records
  per edge and step which limiter or switch was active (Froude cap, volume
  limiter, donor cap, positivity scaling, diamond wet/dry fallback). Prints an
  hourly log line and an end-of-run table by flow-depth band, including the
  rate at which edges toggle between them. Results are unchanged; with stats
  on, Phase A visits every edge (`test/test_limiter_stats.jl`, L1–L2).
- `--boundary-limiter legacy|positivity` (experimental): `positivity` removes
  the volume limiter and the per-step donor cap from open-boundary outflow,
  keeping only "no more than the cell holds". Default `legacy`
  (`test/test_limiter_stats.jl`, L3).

### Findings (see `HYDRAULICS.md` §15.7)
- The volume limiter binds in deep water on A5, 30–90 times more often at
  Courant 0.7 than at 0.35. SGS's donor cap binds on half of all wet
  edge-steps. Both scale with 1/Δt.
- With Q-centring off and both limits replaced by positivity scaling, in the
  interior and at the boundary, A5 and SGS converge in Δt: storage at 6 h is
  3.382 / 3.382 / 3.386 Mm³ at Courant 0.7 / 0.5 / 0.35 (A5), against
  +10% to −20% trends otherwise. The boundary limits were also a major noise
  source. The square grid without damping is chaotic.

## [0.2.1] — 2026-10-23

Default results unchanged (PATCH, under the updated `VERSIONING.md`).

### Added
- Damping diagnostics (D1 of the deep-channel damping work):
  `test/diag_step_spectrum.jl` (eigenvalues of the finite-difference Jacobian
  of the real step — gravity operator, friction, limiters and Q-centring
  together — at a lake at rest or a frozen sloping flow);
  `test/diag_operator_spectrum.jl` (the free-surface operator alone:
  two-point, diamond, blends and the symmetric part of the diamond operator,
  with growth factors and a linear-field consistency residual);
  `test/diag_divergence.jl` (frame-by-frame divergence of two runs: twin runs
  with a 1e-10 perturbation, cell orders, or Courant numbers) and
  `test/diag_d2_summary.sh`.

### Changed
- `VERSIONING.md`: PATCH now covers any change that leaves default results
  unchanged (opt-in options, diagnostics, documentation, bit-identical
  performance work); MINOR is reserved for changed defaults/results or output
  format and gets a GitHub release; every merged PR bumps the version in its
  final commit and is tagged.

### Findings (see `HYDRAULICS.md` §15.6)
- On a square grid, Q-centring θ = 0.9 at Courant 0.7 is linearly unstable in
  deep water (|μ| = 1.6 per step): its damping of the checkerboard mode lowers
  the forward–backward stability limit to κ ≤ 4 − 2β, below κ ≈ 3.92.
- Twin runs: the round-off sensitivity comes from discrete switches — the
  legacy CFL's 99th-percentile depth (Cartesian twin divergence 45 cm instead
  of 3 µm) and the diamond-wetdry stencil switch — plus the diamond operator's
  slow linear growth. With the two-point gradient and the local CFL, A5 is as
  reproducible as Cartesian (6×10⁻⁷ m after 6 h).
- The Courant sensitivity of storage (4–20% between Courant 0.7 and 0.35) is
  systematic and appears in every configuration, SGS included.

## [0.2.0] — 2026-10-23

The October 2026 work packages (WP0–WP4 of the internal forward plan, plus
the Cartesian formulation and pya5 1.x support). A MINOR release under
`VERSIONING.md`: new CLI options and **changed default behaviour**.

### Upgrading from 0.1.0 — read this first
- ⚠ **Results change.** The default numerical scheme is now
  `--scheme recommended` (diamond-wetdry face gradient, vector friction,
  hybrid limiter, local CFL and consistent Q-centring for standard flow;
  vector friction, local CFL and no Q-centring for SGS). `--scheme legacy`
  reproduces the 0.1.0 numerics.
- ⚠ **Two bugs affected 0.1.0 results.** On A5, Q-centring added most of its
  partner faces with the wrong sign and acted as an artificial, dt-dependent
  resistance (Carlisle stored about twice the water of a Cartesian reference);
  and SGS edge tables were attached to the wrong neighbour for most cells.
  SGS meshes built with 0.1.0 are refused until rebuilt or repaired
  (`mesh/repair_sgs_slot_order.py`).
- **pya5 1.x** changed the A5 cell-ID encoding: meshes record their ID scheme
  and old ones are refused; migrate with `julia setup.jl --upgrade` then
  `julia setup.jl --migrate-meshes`.
- **Cell order.** Simulations keep cells in a spatial (Morton) order
  (`--cell-order spatial`, default); output is still in the mesh file's order.
  This changes results at round-off level — but the standard solver
  amplifies round-off in deep, noisy channels (HYDRAULICS.md §15.5).
- **Known open issue:** grid-scale water-surface noise in deep channels with
  the standard solver, and the sensitivity of Carlisle results to the Courant
  number (HYDRAULICS.md §15.3–15.5). SGS is not affected in the same way.

### Highlights
- Directional bias explained and corrected (diamond face gradient + vector
  friction): planar-slope N/S asymmetry on A5 from 0.87 to ~0.05.
- Mesh-general solver: Cartesian (including raster-aligned grids for
  LISFLOOD-FP comparisons), hexagonal, rotated-Cartesian, Voronoi and imported
  polygon meshes; SGS on any number of neighbours.
- CPU performance (WP4): Carlisle res-18, inflows + rain, the same options,
  about 4–5× faster simulation than before WP4 (standard 57.9 → ~12 s,
  SGS 169 → ~40 s for 2 h at 8 threads); SGS mesh load 75 → 4.5 s;
  allocation per step from MB to under 2 KB; only the wet part of the domain
  is computed.
- Test infrastructure: GitHub Actions CI (pya5 0.7.3 and 1.0.0), determinism
  checks, frozen reference steps with bit-equality tests.

The per-work-package entries below give the details and evidence.

### WP4 stage 3: active-edge set (`wp4c-active`)

Results unchanged: bit-identical to the full pass (`test/test_wp4_stage2.jl`
R4: a partly wet domain that wets, drains and dries, against the frozen
reference, mass balance included; Carlisle runs identical to `main` frame by
frame; determinism fingerprints unchanged).

#### Changed
- Phase A visits only edges that can change: those of cells holding water,
  last step's set (an edge that has just dried is visited once more, so the
  kernel itself zeroes its flux and edge volume) and edges that can carry flux
  while dry (none on normally built meshes). A full pass runs on the first
  step, when elevations/sills/areas change, and while more than half the
  cells hold water (`ACTIVE_MAX_FRACTION`). The volume gather still covers
  every edge, so no transfer can be dropped. See `_active_edges!`.
- The diamond vertex pass covers only the vertices of the active edges; the
  WSE gradient (`_compute_wse_gradients!`) is threaded.

#### Performance (Carlisle res-18, `--threads auto`, against stage 2)
- River inflows only, 6 h (ends with 6.8k of 30k cells wet): standard
  simulation 24.4 → 17.7 s, SGS 37.7 → 29.2 s.
- Nearly dry domain: standard step 2.1 → 0.6 ms (8 threads).
- Fully wet domains (e.g. uniform rain) are unchanged — they take the full pass.

### WP4 stage 2: kernels, cell order, non-allocating threads (`wp4b-stage2`)

#### Changed
- ⚠ **Cells are kept in spatial (Morton) order during the simulation**
  (`--cell-order spatial`, the new default; `--cell-order file` keeps the
  mesh file's order). Neighbouring cells sit close together in memory, which
  makes a Carlisle res-18 step ~1.4–1.7× faster. HDF5 output is still written
  in the file's cell order. Results change at round-off level only — but see
  HYDRAULICS.md §15.5: with the default standard-flow options, round-off
  differences grow to centimetres in noisy deep-channel cells (SGS: 10⁻⁵ m).
  Not applied with legacy Q-centring (`--scheme legacy`), whose result depends
  on edge orientation and hence on cell order.
- Phases B and C (volume scatter and update) are one threaded per-cell gather
  over a cell→edge CSR in edge order; the per-edge donor cap moved into Phase
  A; the positivity limiter's totals are gathered too. Bit-identical.
- The edge flux loops are kernels (`surfacewater/kernels.jl`: `StdOpts`/
  `SGSOpts` options as type parameters, arrays passed explicitly) — the form
  the GPU backend (WP5) will launch. Bit-identical.
- Threaded loops in the time step use Polyester `@batch per=core` instead of
  `Threads.@threads`: no per-step allocation (0.7–2 KB/step, was 15–20 KB).
  `per=core` matters: Polyester's default spins on every logical core and,
  under `--threads auto`, made steps ~4× slower. Polyester is now a direct
  dependency (it was already in the Manifest).

#### Added
- `surfacewater/reference_steps.jl`: frozen copies of the stage-1
  `step_standard!`/`step_sgs!` (`step_*_reference!`); `test/test_wp4_stage2.jl`
  checks the restructured steps against them bit for bit, and the cell order.
- `--cell-order spatial|file`; `spatial_cell_order`, `permute_mesh`. With a
  spatial order, SGS HDF5 output also records `/mesh/edge_cells` (each edge's
  two cells, file-order indices) because `flux_Q` follows the internal edges.

#### Performance (Carlisle res-18, 8 threads, against stage 1)
- Step (wet state): standard 4.0 → 2.4–2.9 ms, SGS 17.8 → 9.9–10.7 ms.
- Inflows + rain, 2 h: standard simulation 14.5 → 11.5–13.5 s, SGS 57 → 39–41 s.
- WP0 point source (`--threads auto`, legacy scheme, file order): unchanged
  (standard 3.2 → 2.9 s, SGS 3.9 → 4.3 s); now dominated by start-up and
  first-call compilation.

### WP4 stage 1: CPU performance (`wp4-cpu-perf`)

Results are unchanged: determinism fingerprints identical (1 and 4 threads),
Carlisle res-18 standard and SGS outputs identical frame by frame
(max |Δ| = 0), `test/test_wp4_equivalence.jl` checks each fast path against
the code it replaces.

#### Changed
- `FlowState.sgs_tables`, `ghost_edges`, `ghost_cell_bc` and `diamond_table`
  are concretely typed (were `Any`; `mesh/DiamondFlux.jl` is now included
  before `FlowState`). Fixes per-edge dynamic dispatch, e.g. SGS CFL 12 → 0.1 ms.
- Per-step work arrays live in a reused `StepWorkspace` (new last `FlowState`
  field, backward-compatible constructor); SGS edge slots precomputed; one
  bracket search per side for the SGS area and radius
  (`A5Grid.edge_area_radius`); the unused SGS wetted-area pass removed.
- Diamond face gradient: vertex values computed once per vertex per step from
  a flat (CSR) vertex table (`diamond_vertex_eta!`/`_wet!`) instead of two
  Dict lookups per edge per use.
- Dry edges (max WSE − sill ≤ HFLOW_THRESHOLD, where both kernels return
  zero) skip the momentum and gradient work.
- Velocity is computed only for written or visualised steps
  (`step_standard!/step_sgs!(…; velocity = false)` from `run_simulation!`).
- Ghost edges updated in place; `_positivity_scale!` takes a work buffer.
- GeoParquet loading passes columns as binary arrays instead of JSON text:
  Carlisle res-18 SGS mesh load 75 → 4.5 s (identical mesh).
- CUDA is loaded on first GPU-sized point-in-polygon call, not at start-up
  (`FLOODA5_NO_CUDA=1` skips it): `include("FloodModel.jl")` 11.4 → 6.4 s.
- The per-10-step debug volume line is now printed every 500 steps.

#### Performance (Carlisle res-18, 8 threads, against `main` the same day)
- Inflows + rain, 2 h, `--scheme recommended`: standard simulation
  57.9 → 14.5 s (4.0×), SGS 169 → 57 s (3.0×); SGS total wall 4 m 7 s → 1 m 4 s.
- WP0 point-source benchmark (`--scheme legacy --gradient-correction off`,
  10 h): SGS total wall 1 m 48 s → 10.5 s (10.3×; simulation 8.0×);
  standard simulation 4.8 → 3.2 s (now dominated by first-call compilation
  and HDF5 output).
- Allocation per step 1.6–3.1 MB (standard) and 13.9 MB (SGS) → 12–24 KB at 8
  threads (task overhead of the threaded loops; 2–4 KB single-threaded).

### WP2c: Q-centring on A5 (`wp2c-qcentre`)

Evidence: `docs/HYDRAULICS.md` §15.4.

#### Changed
- ⚠ **`--scheme recommended` now uses consistent Q-centring for standard flow
  and no Q-centring (θ = 1) for SGS.** `--q-centre-theta` joins the options
  taken from the scheme. `--scheme legacy`, or `--q-centre-mode legacy
  --q-centre-theta 0.9`, restores the previous Q-centring. On Carlisle res-18
  this lowers the water stored at 12 h from 12.2 to 8.9 Mm³ (standard; 20 m
  Cartesian reference 6.1) and from 11.3 to 8.0 Mm³ (SGS). Local WSE extrema
  on Carlisle rise from 2.7% to 6.6% (standard; rms residual 61 → 41 mm) and
  fall from 1.2% to 0.4% (SGS).

#### Found
- ⚠ **Q-centring partners are sign-reversed on A5.** `_q_centred` adds the
  stored fluxes of each edge's two "most collinear" faces, but edges are
  oriented from the lower to the higher cell index and A5 cell order is not
  geometric, so 67–68% of partners have the opposite orientation (0% on
  Cartesian grids). On A5 the scheme therefore acts mostly as a resistance of
  order (1−θ)/dt: in the frozen-coefficient test steady sheet-flow conveyance
  is 16% (dt 1 s) and 26% (dt 5 s) of the Manning value; on Carlisle res-18
  the domain stores about twice the water of a 20 m Cartesian grid on the
  same DEM and forcing, and more as dt is reduced. This affects every A5 run
  with θ < 1 (the default 0.9), standard and SGS.

#### Added
- `--q-centre-mode legacy|oriented|consistent` (`q_centre_mode`, new last
  `FlowState` field with a backward-compatible constructor):
  `oriented` corrects the partner signs (`_orient_collinear!`; signed indices
  in `collinear_i/j`) — on pentagons the partners are not parallel and this
  deflects the flow by up to 57°; `consistent` also maps each partner onto the
  edge normal using the cell vectors (`_q_centred_consistent`): exact for
  uniform flow (frozen test: conveyance within 0.1%, deflection < 0.4°),
  identical to Q-centring on Cartesian grids, standard and SGS kernels.
- `--courant C` (default 0.7).
- `test/test_qcentre.jl` (in CI).

### WP2b: the recommended scheme becomes the default (`wp2b-default-scheme`)

#### Changed
- ⚠ **New CLI defaults** (`--scheme recommended`, `scheme_options`): unset
  options now take the recommended values for the flow model —
  standard flow: `--gradient-correction on --face-flux-method diamond-wetdry
  --friction-model vector --limiter hybrid --cfl-mode local`; SGS:
  `--friction-model vector --cfl-mode local`. **`--scheme legacy` restores the
  previous behaviour**; explicit flags always win. `run_flood_model` follows the
  same rule (its option keywords default to `nothing` = "from the scheme");
  `initialise_flow_model`'s own defaults stay legacy. The local CFL takes
  ~20–65% more steps. Checks behind the choice (HYDRAULICS.md §15.3): open
  boundaries (Carlisle inflows + rain; planar slope under rain), SGS on the
  repaired Carlisle tables and under rain. Known trade-off: the diamond face
  gradient adds interior velocity noise in shallow sheet flow (0.05 vs
  0.015 m/s on the rained planar slope) while making the water surface
  smoother and removing the directional bias.
- `test/test_default_scheme.jl` (in CI).

### WP3 (part 2): SGS on general meshes, and the SGS slot-order fix (`wp3b-sgs-general`)

#### Fixed
- ⚠ **SGS edge sills and R–A edge curves belonged to the wrong neighbour for
  most cells** (`build_sgs_tables!`). The tables stored slots in
  `grid_disk_neighbours` order (including cells outside the mesh), while the
  solver reads slot *k* as the *k*-th entry of the cell's stored neighbour
  list. Rebuilding the build-time order with pya5 0.7.3 showed the two differ
  for 90–96% of cells (Carlisle res-16: 1,757 of 1,958; planar res-18: 15,879
  of 16,567). Effect: wrong sills acted as phantom dams — on the synthetic
  notch DEM the upstream pond rose to 2.4 m, nearly 1 m above the 1.505 m
  embankment crest, before the fix, and fills to the notch and spills after
  it. Affects every SGS result to date.
  - Slots now follow the neighbour list, for any valence; tables carry
    `static_vars["sgs_layout"] = 2`. `initialise_flow_model` refuses older SGS
    tables (`FLOODA5_ALLOW_OLD_SGS_LAYOUT=1` overrides).
  - `mesh/repair_sgs_slot_order.py` repairs existing meshes without the DEM
    (needs pya5 0.x and the original 0.x mesh, e.g. `*_a5v0.parquet`); the
    repaired Carlisle res-16 tables are bit-identical to a rebuild with the
    fixed builder.
- `test/synthetic_dem/test_sgs_synthetic.jl` now closes the domain boundaries,
  as its assertions (and the T4 mass balance, which ignores outflow) assume;
  it predates the open-boundary default. T0–T4 pass with the fixed tables.

#### Added
- SGS on meshes with more than five neighbours (`n_slots` from the mesh).
  `test/test_sgs_general.jl` (in CI): SGS tables on a hexagonal mesh — sill
  symmetry across every edge, curves within edge lengths, lake at rest, mass
  balance, refusal of the old layout.

### WP2: mesh-general momentum, limiters and CFL (`wp2-momentum-limiters`)

Work package WP2 from `FloodA5_Review_and_ForwardPlan_2026-10.md` (§4.2, §9).
All options are opt-in; the defaults are bit-identical to before.

#### Added
- `--momentum-model blend`: q_prev = θ·q_face + (1−θ)·(face-normal projection
  of the averaged adjacent cell vectors), θ = `--q-centre-theta`. Replaces
  Q-centring's "most collinear face" average, which on pentagons mixes faces
  about 144° apart and by itself deflects the steady flow (WP1 finding).
  θ = 1 reproduces edge momentum without Q-centring and θ = 0 reproduces
  `cell` exactly (tested). Standard solver only.
- `--limiter positivity`: one positivity-preserving scale factor per donor
  cell, s = min(1, V / Σ outflow), applied to all of its outflows and written
  back to the stored momentum (`_positivity_scale!`), in place of the per-edge
  volume limiter (Fix B) and the per-edge donor cap. Mass-conservative and
  isotropic. Standard and SGS solvers. **Not stable on its own** on the
  Carlisle DEM (velocity noise up to 5 m/s): the per-edge volume limiter is
  doing real stabilising work.
- `--limiter hybrid`: keeps the per-edge volume limiter and uses the
  positivity scaling only in place of the per-edge donor cap. As smooth as
  `legacy` on Carlisle res-18 and removes the face-count-dependent cap.
- `--face-flux-method diamond-wetdry`: as `diamond`, but the two-point face
  gradient is used where an edge's vertex stencil includes a dry cell (whose
  bed elevation would otherwise be read as a water level). Bit-identical to
  `diamond` when every cell is wet. `diamond_stencil_wet` in `DiamondFlux.jl`.
- `--cfl-mode local`: dt = 0.7 · min over wet cells of ℓ_i/√(g h_i), with
  ℓ_i = 4A_i/P_i (`FlowState.cell_length`; equal to dx on a square cell),
  instead of √(min area) paired with the 99th-percentile depth. The SGS
  terrain-range depth cap still applies.
- `FlowState` fields 34–36 (`limiter`, `cfl_mode`, `cell_length`), with a
  backward-compatible 33-argument constructor.
- `test/test_wp2_momentum_limiters.jl` (in CI); a WP2 case in
  `test/check_determinism.jl`.

#### Fixed
- ⚠ **Phantom ghost edges on Cartesian meshes** (`_build_ghost_edges`). Shared
  polygon sides were matched with a key ordered by longitude only, so a
  north–south side (lon1 == lon2) could keep a different vertex order in the
  two polygons and fail to match, becoming an extra "missing" side. On the
  dx = 25 m square mesh this created 423 ghost edges instead of 244 (open
  boundary width 10.6 km instead of 6.1 km): open-boundary Cartesian runs had
  too much outflow width. Sides are now matched in both vertex orders.
  A5 meshes are unaffected (Carlisle res-18 and planar res-16 ghost edges
  identical before and after). Regression test G1.

### WP1: vector friction (`wp1-vector-friction`)

Work package WP1 from `FloodA5_Review_and_ForwardPlan_2026-10.md` (§3, §9).
Opt-in; the default (`component`) is bit-identical to the previous behaviour.

#### Added
- `--friction-model component|vector` (`FlowState.friction_model`, the 33rd
  field; backward-compatible 31- and 32-argument constructors default it to
  `:component`). `vector` uses the full discharge magnitude
  |q| = √(q_n² + q_t²) in the friction term of every Bates kernel and the SGS
  R–A kernels, with q_t the face-tangential component of the averaged
  adjacent cell vectors. The Froude limiter then scales q_n by
  min(1, q_max/|q|). Removes the orientation-dependent face conductance of
  Bates/LISFLOOD-FP component friction (2^¼ diagonal excess and up to 12.8°
  flow deflection on a Cartesian grid, independent of resolution).
- Phase F (cell-vector reconstruction) factored into `_reconstruct_qvec!`
  (threaded, deterministic) and run every step under vector friction, for
  both `step_standard!` and `step_sgs!`.
- `test/test_wp1_vector_friction.jl` (in CI): kernel tests, lake at rest, and
  a frozen-coefficient friction-limit isotropy test through `step_standard!`
  that reproduces the component-friction theory exactly (12.78°, 2^¼) and
  shows none under vector friction.
- `test/frozen_isotropy_lib.jl`, `test/wp1_frozen_isotropy_mesh.jl` (the same
  test on any GeoParquet mesh), `test/wp1_metrics.jl` (§3.4 metrics:
  harmonic anisotropy, sector radii, planar N/S asymmetry) and
  `test/run_wp1_matrix.sh` (the WP1 run matrix).
- `test/check_determinism.jl`: two vector-friction cases.

#### Known limitations
- Ghost (open-boundary) edges still use component friction.

### WP3 (part 1): mesh families and raster-aligned Cartesian grids (`wp3-mesh-families`)

Work package WP3 from `FloodA5_Review_and_ForwardPlan_2026-10.md` (§6.1, §9),
the parts that do not touch the solver: SGS generalisation (per-edge-side
curves) is left until WP1/WP2 are merged.

#### Added
- `mesh/mesh_families.py`: FloodA5 GeoParquet meshes of other families —
  regular hexagons, rotated Cartesian, Voronoi (jittered, optionally Lloyd-
  relaxed to centroidal; generator or centroid centres) — and an importer for
  any polygon GeoParquet/GeoJSON/GeoPackage (reprojected to EPSG:4326).
  Edge-based adjacency; ID scheme `polygon`.
- `generate_cartesian_mesh_raster` (`mesh/CartesianGrid.jl`) and
  `--meshgen-cartesian FILE.tif|.asc`: a Cartesian grid aligned cell-for-cell
  with a raster in its own (projected) CRS, with the raster as the bed
  elevation — for LISFLOOD-FP comparisons. Note: FloodA5 measures cell areas
  on its spherical metric, 0.38% below the British National Grid pixel area
  near Carlisle (uniform).
- `test/test_mesh_families.jl` (in CI): Tier 0 on every family — closure
  Σ w·n̂ = 0, valence, orthogonality where guaranteed, lake at rest under the
  legacy, WLSQ, diamond and cell-momentum options, exact mass balance, import
  round trip, raster-aligned grid.

#### Fixed
- `a5_bridge.mesh_to_geoparquet` padded polygons with fewer vertices than the
  longest with (0, 0) vertices (a spike to the origin) and overwrote an
  unclosed ring's last vertex. Only meshes with mixed vertex counts were
  affected (not A5 or Cartesian meshes).
- Domain-boundary detection (`_build_ghost_edges`): a cell is on the boundary
  if its polygon has more sides than neighbours. It was "fewer neighbours
  than the mesh maximum", which on a mixed-valence mesh gave a max-valence
  edge cell no ghost edge. Identical on A5 and Cartesian meshes (ghost
  edges unchanged on Carlisle res-18 and planar res-16).
- Degenerate-face guards in `A5Grid._edge_geometry`: 1 mm instead of 1 m.
  A 1 m face is normal on a Voronoi mesh (and on A5 at resolution ≥ 22); such
  faces got a zero normal. A5 edge geometry is bit-identical on the Carlisle
  and planar meshes.

### WP-M1: pya5 1.x support (`maint-pya5-1x`)

Work package WP-M1 from `FloodA5_Review_and_ForwardPlan_2026-10.md` (§9).
pya5 0.7.3 behaviour is unchanged; pya5 1.x is now supported.

#### Added
- One code path per pya5 major version in `mesh/a5_bridge.py` (`A5_MAJOR`,
  `_uncompact_to`, `_grid_disk_ring1`) and `mesh/A5Grid.jl`
  (`pya5_version()`, `a5_id_scheme()`, version-aware `grid_disk_neighbours`).
  Under 1.x the AOI seed set comes from `polygon_to_cells` (overlapping
  containment): Carlisle res-18 mesh generation 1 m 02 s vs 13 m 13 s.
- Cell-ID scheme recorded in every GeoParquet mesh (schema metadata key
  `flooda5`: `a5_id_scheme`, `pya5_version`) and in the HDF5 `/mesh`
  `id_scheme` attribute; new `A5Mesh.id_scheme` field (7th; the 6-argument
  constructor defaults it to the installed pya5's scheme; Cartesian meshes
  use `"cartesian"`).
- ⚠ `load_mesh_geoparquet` refuses a mesh whose A5 ID scheme differs from the
  installed pya5's (`check_id_scheme`; override with
  `FLOODA5_ALLOW_ID_SCHEME_MISMATCH=1`). Existing meshes are `a5-v0`, so under
  pya5 1.x they must be migrated first.
- `mesh/migrate_mesh_ids.py`: rewrites `cell_id`/`neighbours` with
  `a5.migrate`, verifying every centre. Verified on Carlisle res-18: a
  simulation on the migrated mesh is bit-identical to the original, and a
  mesh generated afresh under 1.x has the same cells and adjacency graph
  (centroids within 1e-13°, areas within 6e-10 relative).
- `A5Grid.migrate_cell_id`; `test/test_pya5_compat.jl` (in CI) with the fixture
  `test/fixtures/a5_id_schemes.csv`; CI matrix over pya5 0.7.3 and 1.0.0
  (pya5 removed from `ci/python-requirements.txt`); CI also runs on `maint-*`
  branches.

### WP0: correctness and test infrastructure (`wp0-correctness`)

Correctness and test-infrastructure work package WP0 from
`FloodA5_Review_and_ForwardPlan_2026-10.md` (§4.4, §9). **Some fixes change
numerical results** (marked ⚠); re-baseline any stored comparison outputs.

#### Fixed
- ⚠ **Data race in Q-centred momentum** (`step_standard!`, `step_sgs!`): the
  threaded edge loop read neighbouring edges' momentum from the same array it
  was overwriting. Q-centring now reads a start-of-step snapshot, giving a
  proper Jacobi update that is deterministic across thread counts. Affects
  every run with `--momentum-model edge` and `--q-centre-theta` < 1 (the
  defaults), standard and SGS.
- ⚠ **SGS CFL depth cap never applied** (`_cfl_dt`): `method == SGSFlow`
  compared an instance with a type (always false); now `method isa SGSFlow`.
  SGS runs with overfull channel cells will take larger, correctly capped
  timesteps.
- **`_adjacency_slot`** searched only 5 slots by default and returned slot 1
  silently when a neighbour was not found; it now searches the mesh's own
  neighbour ceiling, `step_sgs!` passes it explicitly, and
  `initialise_flow_model` verifies SGS slot consistency at start-up (and
  errors clearly if a mesh has more neighbours than the SGS tables support).
- **Diamond degenerate vertex** (`eta_at_vertex`) returned 0.0 m instead of
  NaN, defeating the documented per-edge fallback to the legacy gradient.
- **O(n²) allocation in SGS initialisation** (`A5Grid.sgs_table`): the
  `get(dict, key, fill(NaN, n))` default was evaluated eagerly for every cell.
- ⚠ (diagnostic output only) **Cell velocity** (`_compute_velocity!`) is now the
  depth-averaged velocity in m/s from the WLSQ cell-vector reconstruction.
  The previous scatter used degree-space directions with no cos(lat) factor
  and had units of s⁻¹. HDF5 `velocity`/`vel_u`/`vel_v` magnitudes change.
- Startup warning and docs wrongly said `--gradient-correction` has no effect
  under `--flow-model sgs`; it does (legacy WLSQ + V̂, unvalidated). New
  warning for `--face-flux-method diamond` under SGS.

#### Added
- `FLOODA5_NO_VIS=1` environment variable: stubs the visualisation modules so
  FloodModel.jl loads without GLMakie/Oxygen (headless, CI, AI-assisted runs).
- `test/test_wp0_regressions.jl`: regression tests for the fixes above, plus a
  lake-at-rest (well-balancing) test across all flux/momentum options.
- `test/check_determinism.jl`: thread-count determinism fingerprint.
- Continuous integration: `.github/workflows/ci.yml`, minimal `ci/Project.toml`
  environment, `ci/run_tests.sh`, `ci/python-requirements.txt`.

### Cartesian formulation (`cartesian-formulation`)

Full account: `HYDRAULICS.md` §14 and the project's internal development
history (available on request).

#### Added
- **Cartesian mesh backend** (`mesh/CartesianGrid.jl`): a rectangular,
  4-connected grid generator, pure Julia (no Python bridge for geometry
  generation). New CLI flags `--meshgen-cartesian FILE`, `--dx METRES`,
  `--cartesian-lat-ref DEG`. Covers the AOI's bounding box (not clipped to
  its polygon shape). Returns the existing `A5Mesh`/`A5Cell` types, so
  everything downstream of mesh acquisition is unchanged and
  backend-agnostic.
- Diagnostic scripts: `test/audit_cartesian_geometry.jl`,
  `test/test_octagonal_anisotropy.jl`, `test/check_boundary_proximity.jl`.

#### Changed
- **`N_SIDES` generalisation.** A new `FlowState.max_neighbours` field,
  derived from the loaded mesh's own adjacency, replaces hardcoded
  neighbour-count assumptions in matrix sizing (`adj_matrix`,
  `wlsq_weights`, `mom_weights`, `cell_edge_index`), the donor-edge safety
  divisor (`_donor_edge_divisor(state)`), the Fix B volume limiter (new
  `vol_limit_divisor` keyword on `_bates_flux_limited`/
  `_bates_flux_limited_corrected`, default `5.0` = unchanged A5 behaviour),
  and the ghost-edge boundary threshold. **No behavioural change on A5** —
  confirmed by the full existing regression suite. `N_SIDES`/
  `DONOR_EDGE_DIVISOR` remain as A5-only legacy constants for existing test
  fixtures. A backward-compatible 31-argument `FlowState` constructor keeps
  every existing call site working unmodified.
- **Cell-ID normalisation hardened.** Six previously-duplicated, unsafe
  inline `A5Grid._to_hex(parse(UInt64, id, base=16))` calls (which threw on
  any non-hex ID) now route through `_norm_cell_id` / `_to_hex_safe`, which
  fall back to the raw string — so a non-A5 backend's own ID scheme no
  longer crashes mesh loading.

#### Known issues / open
- A real, small, **resolution-independent** cardinal-vs-diagonal
  directional bias was found on the (provably exactly orthogonal)
  Cartesian backend; it got *worse* under grid refinement, ruling out
  ordinary truncation error. Leading hypothesis is the per-edge momentum
  representation; the confirming test (`--momentum-model cell`) has not
  been run. See `HYDRAULICS.md` §14.
- SGS (`--flow-model sgs`) is **not** generalised: `build_sgs_tables!` still
  hardcodes 5 neighbour slots, so a Cartesian mesh is unsupported with SGS.
  There is currently no guard preventing the combination.
- Projected-CRS support does not exist: the Cartesian generator works in
  decimal degrees via a single reference latitude, so exact raster
  alignment against a LISFLOOD-FP grid in its own projected CRS is not yet
  possible.

## [0.1.0] — 2026-08-26

First formally versioned release. Merges the `directional-bias-reformulation`
branch to `main` and brings the documentation set up to date with the
current state of the model.

### Added
- Diamond face-flux reconstruction (`--face-flux-method diamond`) — a
  face-local, polygon-native alternative to the cell-averaged WLSQ gradient
  correction, proven exact for linear WSE fields.
- Cell-vector momentum representation (`--momentum-model cell`) — a
  Perot-style reconstruction replacing five independent per-edge momentum
  scalars with one coherent 2D vector per cell.
- `--gradient-correction-alpha` — scaling factor for the tangential
  correction term in the legacy (WLSQ) gradient-correction method.
- A startup warning when `--momentum-model cell`, `--gradient-correction
  on`, `--face-flux-method`, or `--gradient-correction-alpha` are combined
  with `--flow-model sgs` (the default flow model), since none of them
  currently have any effect there.
- `--version`/`-v` CLI flag; version now printed in the startup banner and
  `--help` header.
- `VERSION`, `VERSIONING.md`, and this `CHANGELOG.md`.

### Fixed
- `gradient_correction`'s keyword default in `initialise_flow_model` and
  `run_flood_model` was `true`, contradicting the CLI's own default of
  `false`. CLI runs were unaffected (the CLI always passes an explicit
  value), but several test files calling `initialise_flow_model` directly
  without specifying this argument were silently using the corrected
  kernel rather than the intended uncorrected baseline. Both defaults
  corrected to `false`.
- `--help` was missing documentation for the (fully working)
  `--momentum-model` and `--gradient-correction-alpha` flags.
- The resolution-to-cell-area guidance shown in `--help` was incorrect by
  roughly 16× at resolution 14, and disagreed with the (correct, internally
  consistent) table in `docs/A5_QUIRKS.md`. Corrected to match.

### Documentation
- `docs/HYDRAULICS.md` rewritten in full — the previous version predated
  the stability-limiter fixes, the SGS R-A flux path, and all of the
  directional-bias correction work.
- `docs/METHODS.md` §5.4, `README.md`: corrected statements that the
  non-orthogonal gradient correction was enabled by default and had
  resolved the directional bias — neither is accurate; the correction is
  opt-in and the bias is reduced, not eliminated, even when enabled.
- `docs/USER_GUIDE.md`: added a complete CLI reference section for the
  five directional-bias-correction flags, previously undocumented.
- `docs/DATA_FORMATS.md`: corrected the documented mesh adjacency schema
  (a single variable-length `neighbours` column, not fixed `adj_0`..`adj_4`
  columns), added missing `vel_u`/`vel_v` HDF5 datasets, corrected
  `flux_Q`'s presence condition, fixed an off-by-one in the SGS elevation
  bins array length, and documented that `.bci` `HFIX`/`HVAR` entries are
  parsed but not yet implemented.
- `docs/ARCHITECTURE.md`: `FlowState`/`EdgeList` struct references updated
  to match the current code (both were missing roughly twenty fields added
  since the doc was last touched); added the `mesh/DiamondFlux.jl` module;
  corrected the simulation step-function phase descriptions; updated the
  test-file inventory; clarified the mesh-generation thread-safety guidance
  (see below).
- `docs/A5_QUIRKS.md`: corrected references to three functions
  (`_edge_cos_theta`, `_build_adjacency_grid_disk`) that no longer exist
  under those names, having been consolidated into `_edge_geometry` and
  `_build_adjacency_shared_vertices`/`_build_adjacency_matrix!`.
- `docs/TEST_CASES.md`: corrected the Square Domain test description to
  match the actual working test script (resolution and workflow had
  drifted from what's implemented) and removed references to two files
  that don't exist in the repository; added full documentation of the
  `test/planar_embankment/` test case, previously undocumented despite
  being the primary acceptance test for the directional-bias correction
  work.
- Mesh-generation thread-safety guidance (`--threads 1`) reworded across
  all docs to be evidence-based: two specific historical crash causes are
  confirmed fixed, but the same general hazard (a GDAL/PyCall coordinate
  transform called from inside a threaded loop) remains present in two
  other code paths (standard-flow DEM sampling and SGS hypsometric-curve
  building), so `--threads 1` remains the recommended default with an
  explicit fallback note rather than being removed.
- Added a "Development Roadmap" section and an "Acknowledgements" section
  to `README.md`; removed direct references to internal-only planning and
  handover documents from the public documentation set, replaced with
  general pointers to the project's internal development history
  (retained, not published, available on request).

[0.1.0]: https://github.com/ (tag pending)
