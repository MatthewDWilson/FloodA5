# FloodA5 — Test Cases

FloodA5's benchmarks, as of version 0.9.8: what each one tests, how to run it,
and the results it records. They test the three flow models — standard flow
(local-inertial, the default), SGS (sub-grid sampling) and the full
shallow-water equations (SWE) — on several mesh families: Cartesian grids
(including grids aligned with a DEM raster), A5 pentagons, and in §8 twelve
families at matched cell size (rotated Cartesian, hexagons, centroidal and
jittered Voronoi, H3, IGEO7, ISEA3H, HEALPix and rHEALPix besides). Many of
them have analytic or exact answers; the Carlisle 2005 event (§3) is the
real-world case, judged against a 5 m shallow-water benchmark.

Every benchmark is a case in the test-case registry and runs with one
command. Earlier benchmarks, run by hand with earlier schemes, are summarised
in the history table below; their full text is in LEGACY.md (§T…).

## The test-case registry (`cases/`)

The cases are registered in `cases/registry/*.jl` and run with
`cases/run.jl`. Each case generates its own inputs (DEM, mesh, hydrograph),
runs `FloodModel.jl` with every flag that matters given explicitly, computes
its metrics with the analysis module (`analysis/`, `FA`), and checks them:
physical checks first (mass conservation, the behaviour the case exists to
show), then regression against the expected values in
`cases/expected/<case>.toml`.

```bash
FLOODA5_NO_VIS=1 julia --project=. cases/run.jl list              # cases, tiers, runs done
FLOODA5_NO_VIS=1 julia --project=. cases/run.jl show CASE         # description and every command, to copy
FLOODA5_NO_VIS=1 julia --project=. cases/run.jl prep CASE         # inputs only (DEMs, meshes)
FLOODA5_NO_VIS=1 julia --project=. cases/run.jl run CASE -P 2 -T 4
FLOODA5_NO_VIS=1 julia --project=. cases/run.jl check CASE        # analyse existing runs, check
FLOODA5_NO_VIS=1 julia --project=. cases/run.jl baseline CASE     # record new expected values (after a deliberate change)
```

`-P` is the number of runs in parallel, `-T` the threads per run. Outputs go
to `test/case_runs/<case>/` (git-ignored; `$FLOODA5_CASES_DIR` moves it). A
run is reused when its output records the same command line and completed;
`--fresh` runs it again (e.g. after a code change). `run smoke`,
`run standard` and `run full` run a whole tier. Notebooks in `notebooks/`
draw the cases' results (01 planar cases, 02 channel, 03 Carlisle, 04
`sgs_strip`, 06 mesh families).

### The cases

Tiers: `smoke` (seconds to minutes; runs in CI through `test/test_cases.jl`),
`standard` (minutes), `full` (hours). Costs are wall time on a 16-core
workstation with the commands shown in each section.

| Case | Tier | § | Meshes | Flow models | What it tests | Runs | Cost |
|---|---|---|---|---|---|---|---|
| `point_spread_smoke` | smoke (CI) | 1 | Cartesian 50 m | standard | the runner end to end: a point source on 900 cells | 1 | ~2 min |
| `point_spread` | standard | 1 | A5 res 16, 18; Cartesian 25, 12.5 m | standard | isotropy: a point source on a flat bed should spread as a circle | 4 | ~8 min |
| `planar_slope` | standard | 2b | A5 res 16, 18; Cartesian 25 m | standard | directional bias: north/south symmetry of a plume on a 0.1% plane | 3 | ~10 min |
| `planar_embankment` | standard | 2a | A5 res 18 | SGS, standard | a 4 m notch in an embankment: SGS passes water at the sill, standard flow only at the crest | 2 | ~6 min |
| `sgs_strip` | standard | 2c | Cartesian 20 m and 2.5 m; A5 res 18 | SGS, standard, SWE | a sub-cell channel in a strip against analytic normal flow, storage and arrival | 16 | ~40 min |
| `planar_wall` | standard | 2d | A5 res 18; Cartesian 20 m | SGS, standard | a wall with no gap, wider or narrower than a cell, holds water below its crest | 8 | ~20 min |
| `sgs_pool` | standard | 2e | Cartesian 5 m and 25 m | SGS, standard | water at rest on rough ground against the pixels' exact volume | 4 | ~15 min |
| `oblique_channel` | standard | 2f | Cartesian 5 m and 25 m, channel at 0°, 26.6°, 45° | standard, SWE, SGS | a channel at an angle to the grid against the analytic normal depth | 12 | ~40 min |
| `channel_constriction` | standard | 2g | Cartesian 5 m and 25 m | standard, SWE, SGS (none, advection) | the head lost at an abrupt contraction and expansion, against 1-D answers | 5 | ~30 min |
| `channel_transition` | standard | 2h | Cartesian 5 m and 25 m | standard, SWE, SGS (none, advection) | a gradual contraction and expansion: the drawdown into the throat and the head lost | 4 | ~40 min |
| `channel_jump` | standard | 2i | Cartesian 5 m and 25 m | standard, SWE, SGS (none, advection) | a stationary hydraulic jump below a chute (Bélanger) | 4 | ~30 min |
| `dam_break_1d` | standard | 2j | Cartesian 5 m and 25 m | standard, SWE, SGS (none, advection) | Stoker and Ritter dam breaks on a flat frictionless strip, against the exact answers | 8 | ~10 min |
| `channel` | standard | 7 | A5 res 18, 19; Cartesian of equal cell area | standard, SWE | conveyance of a 20 m channel one or two cells wide, at 0° and 45° | 16 | ~15 min |
| `channel_series` | full | 7 | A5 res 17–20; Cartesian of equal cell area | standard, SWE | the whole series: 4 resolutions × 7 orientations × 2 offsets | 224 | hours |
| `mesh_families_point_spread` | standard | 8 | 12 families at ~22 m | standard | `point_spread` on every family | 12 | ~5 min |
| `mesh_families_planar_slope` | standard | 8 | 12 families at ~22 m | standard | `planar_slope` on every family | 12 | ~10 min |
| `mesh_families_channel` | standard | 8 | 12 families at ~22 m | standard, SWE | `channel` at 0–45° on every family: orientation dependence | 96 | ~45 min |
| `carlisle` | full | 3 | A5 res 18; Cartesian 20 m (raster-aligned) | standard, SWE, SGS | the first 6 h of the 2005 event, with a 10 mm/h test rain | 7 | ~1 h |
| `carlisle_peak` | full | 3 | A5 res 18; Cartesian 20 m | standard, SWE, SGS | the 6 h before the River Eden's peak, river inflow only | 8 | several hours (two SWE runs) |
| `carlisle_peak_fine` | full | 3 | Cartesian 5 m (GPU) | standard, SWE | the 5 m benchmark; compares every `carlisle_peak` run with it | 2 | ~5 h on a GPU |
| `carlisle_peak_1m` | full | 3a | Cartesian 1, 2, 5 m on the EA 1 m LiDAR (GPU) | standard, SWE | the 1 m reference (14.6 M cells) and its 2 m and 5 m SWE companions | 3 | ~2 days on a GPU |
| `carlisle_peak_1m_sgs` | full | 3a | Cartesian 5, 10, 20 m, SGS tables from the 1 m pixels (GPU) | standard, SGS (none, advection) | the SGS bar at three cell sizes against the 1 m reference | 9 | hours on a GPU |
| `mesh_families_carlisle` | full | 8 | 11 families at ~22 m (with `carlisle_peak`'s A5 and Cartesian runs) | standard, SGS | the Eden peak on every family against the 5 m runs | 22 | ~11 h |
| `ea_test4` | full | 9 | Cartesian 5 m; A5 res 20; hexagons, Voronoi, Delaunay triangles at 5 m | standard | EA benchmark Test 4: a flood spreading over a flat floodplain, against the 17 packages of Néelz & Pender (2013) | 5 | ~25 min |

### Expected failures

A check may state the correct behaviour that the model is known not to have
yet; it is then marked as an expected failure (XFAIL, with its reason in the
registry) and does not fail the case. In 0.9.8 there are three, all about the
difference between local-inertial and shallow-water hydraulics:

- `oblique_channel` (§2f): "SWE on the 5 m pixels is within 15 cm of the
  analytic level at every angle". The staircase of an oblique channel's
  rasterised banks costs SWE head (form drag at every step): a property of
  the 5 m SWE reference, not of the coarse models.
- `carlisle_peak_fine` (§3): SGS no further from the 5 m SWE benchmark than
  standard flow on the same mesh. The gap is the hydraulics (SGS is
  local-inertial on its tables), not the SGS geometry; closing it needs a
  hydraulic formulation with momentum on the SGS geometry.
- `carlisle_peak_fine` (§3): SGS no further from the 5 m standard-flow run
  than standard flow on the same mesh. It fails in storage only, at 55.5 h,
  by 0.01.

Earlier expected failures (eight in `sgs_strip` and two in `planar_wall`
until 0.7.0; SGS smoothness in `mesh_families_carlisle` until 0.9.0) pass
since the fixes named in their sections.

### Expected values and their versions

Each `cases/expected/<case>.toml` records the metrics of every run and a
`[meta]` table (version string, commit, platform, time). Results that moved
with a deliberate change were re-recorded, and the previous values kept:

| Directory | Values before | Change |
|---|---|---|
| `cases/expected/v0.6.0/` | 0.7.0 | SGS conveyance rework: one table per face, connectivity, positivity limiting |
| `cases/expected/v0.7.1/` | 0.8.0 | DEM sampled at pixel centres; SGS critical-flow limit |
| `cases/expected/v0.8.16/` | 0.9.0 | SGS sources added after the flux update (`--source-order post`) |
| `cases/expected/v0.9.9/` | 0.10.0 | Every case: no fixed length scales in the solver (cells under 1 m²); the channel cases close the valley upstream of the inflow |
| `cases/expected/v0.16.0/` | SGS momentum | `channel_constriction` only: one more run (`--sgs-momentum advection`) and a metric; the existing runs did not move |
| `cases/expected/v0.22.0/` | 0.23.0 | `channel_jump`: two more runs (`advection` with the chute's fixes, §2i); `dam_break_1d`: `mass_balance_rel` over the applied and initial volume (it divided by `eps()` when nothing was applied); no existing run moved |

The values in force were recorded at 0.10.0 or later on one machine (Ryzen 9
9950X3D with an RTX 4090; Julia 1.12.6). Another machine's round-off can
move a long run's metrics by more than the 1e-6 tolerances (about 1e-5
relative on Carlisle, from 0.9.9 to 0.10.0's machine); check the physics
checks first. The `[meta]` version string can name the release before
the one that recorded the values (they are recorded before the version is
bumped); the commit and time identify the code.

Besides the cases, the unit and regression suite (`bash ci/run_tests.sh .`,
the same as CI) tests the mesh contract on every family
(`test/test_mesh_families.jl`), SGS on general meshes
(`test/test_sgs_general.jl`) and the runner's smoke tier
(`test/test_cases.jl`); `docs/ARCHITECTURE.md` lists its files.

### History

| Version | Change | LEGACY.md § |
|---|---|---|
| before 0.1.0 (2026-06) | synthetic-DEM SGS notch test (`test/synthetic_dem/`) | T4 |
| 0.1.x (2026-08/09) | point-spread correction study and Carlisle 5-day runs by hand, with the 0.1.x numerics | T1.1–T1.3, T3.1–T3.3 |
| 2026-09, released in 0.2.0 | Cartesian backend validation (mesh audit, cardinal/diagonal isotropy, planar symmetry) | T5, T5.1–T5.4 |
| 0.2.0 | planar mesh families (`mesh/mesh_families.py`) | T6 |
| 0.3.2 | straight-channel series (§7), run by hand | — |
| 0.4.2 | the test-case registry; its cases replace the old run scripts (`test/archive/`, pre-0.3.0 defaults) | — |
| 0.4.4–0.5.1 | `carlisle_peak`; `sgs_strip` (SGS defects found) | T2.3, T3.4 |
| 0.7.0 | SGS rework re-records the SGS cases; `planar_wall`, `carlisle_peak_fine` | T2.1, T2.4, T3.4 |
| 0.8.0 | DEM sampled at pixel centres; SGS critical-flow limit; the 5 m SWE run becomes the Carlisle benchmark | T2.1, T2.4, T3.4 |
| 0.8.1 | the benchmarks on eleven mesh families (§8) | — |
| 0.9.0 | SGS source order: every SGS case re-recorded; SGS smooth on every mesh family | T8.1 |
| 0.9.2 | `sgs_pool`, `oblique_channel`, `channel_constriction` | — |

---

## 1. Square Domain: Point Spread on a Flat Bed

**Cases:** `point_spread`, `point_spread_smoke` (`cases/registry/point_spread.jl`);
on every mesh family: `mesh_families_point_spread` (§8).

**Question.** Water injected at one point of a flat, closed domain should
spread as a circle. How far each mesh departs from that measures its
directional bias.

**Domain.** A 0.01349° × 0.01349° square, about 1.5 × 1.5 km, centred at
0°N, 0°E (`test/square/square_domain.geojson`; its "3x3 km" label is wrong).
No DEM: every cell is at zero elevation. Closed boundaries.

**Runs.** `point_spread`: 10 m³/s injected at the centre for 1 h, standard
flow with the default scheme, on A5 res 16 and 18 and on Cartesian grids of
25 and 12.5 m. `point_spread_smoke`: 2 m³/s for 20 min on a 50 m Cartesian
grid of 900 cells, run in CI through the runner (prepare, run, analyse,
check).

**Metrics** at the last frame: $`A_4`$ and $`A_6`$, the depth-weighted four- and
six-fold angular harmonics about the source (0 for a circle); the
cardinal/diagonal front-radius ratio at 1 cm; the circularity of the wet
cells' hull ($`4\pi \cdot \text{area}/\text{perimeter}^2`$, 1 for a circle); the coefficient of
variation of the front radius over 8 bearings.

**Results** (expected values, 0.4.1):

| Mesh | wet cells | $`A_4`$ | $`A_6`$ | front ratio at 1 cm | circularity | radius CV |
|---|---|---|---|---|---|---|
| A5 res 16 | 126 | −0.011 | 0.0022 | 0.977 | 0.958 | 0.079 |
| A5 res 18 | 1 447 | −0.0015 | 0.00003 | 0.999 | 0.990 | 0.028 |
| Cartesian 25 m | 1 157 | 0.037 | 0 | 1.043 | 0.984 | 0.033 |
| Cartesian 12.5 m | 4 257 | 0.021 | 0 | 1.015 | 0.995 | 0.014 |
| *smoke:* Cartesian 50 m, 20 min | 57 | 0.20 | 0 | 1.061 | 0.927 | 0.072 |

Every mesh spreads nearly circularly. The Cartesian grids have a four-fold
term (the front reaches slightly further along the axes), which falls with
refinement; A5 has neither a four- nor a six-fold term to speak of.

**Checks:** mass conserved ($`< 10^{-9}`$ of the volume added); the stored volume
is the volume injected (smoke); hull circularity $`> 0.9`$ and $`\lvert A_4 \rvert < 0.1`$ on
every mesh.

The correction study that first used this domain (0.1.x, by hand, with
`test/test_point_spread.jl`), its expected results and the comparison with
rectangular grids are in LEGACY.md §T1.1–T1.3. `test/square/square.bci` and
`lisflood_square.par` are a LISFLOOD-FP configuration of the same domain, for
a comparison with LISFLOOD-FP itself that has not been made.

---

## 2. Planar Slope — Directional-Bias and SGS Test Domains

Synthetic terrain with known answers. The planar cases (2a, 2b, 2d) share a
terrain generator, `test/planar_embankment/generate_planar_embankment_dem.py`:
a west→east plane with an optional north–south embankment and a notch
through it (`--notch-width 0`: none); it writes `planar_embankment_dem.tif`,
`_params.json` and `_aoi.geojson` into `--out`. The other cases have their
own generators in `cases/scripts/`. Every case generates its own DEM and
meshes in `test/case_runs/<case>/`, so the cases cannot disturb each other
(the fixture in `test/planar_embankment/`, an `--emb-height 0` DEM, is used
only by older run scripts).

```bash
FLOODA5_NO_VIS=1 julia --project=. cases/run.jl show planar_embankment   # the commands, to copy
FLOODA5_NO_VIS=1 julia --project=. cases/run.jl run planar_embankment -P 2 -T 2
FLOODA5_NO_VIS=1 julia --project=. cases/run.jl run planar_slope -P 3 -T 2
FLOODA5_NO_VIS=1 julia --project=. cases/run.jl run planar_wall -P 2
```

### 2a. SGS sub-cell routing through a notch (`planar_embankment`)

A 2 × 0.5 km plane sloping 0.5% west→east (2 m DEM; 10 m at the west edge),
with a 40 m-wide, 2 m-high embankment across it at $`x = 1000`$ m (crest 7.0 m),
cut by a 4 m notch to the natural ground (sill 5.0 m) on the centre line — a
fifth of a res-18 A5 cell (~22 m). 10 m³/s enters at $`x = 200`$ m (an
`--inflow-point` hydrograph with a 10-minute ramp), closed boundaries, 6 h,
output every 2 min, on res-18 SGS and standard meshes (≈ 2 min per run
including start-up; the meshes ≈ 1.5 min each). The upstream storage to the
crest (a wedge against the embankment, $`1.8 \cdot 10^{5}`$ m³) is reached within the run.

Intent: standard flow (cell-mean elevations) holds the water until the
upstream water surface reaches the crest it sees; SGS sees the notch and passes
water at the sill level. Metrics per output time: the upstream WSE (the highest
WSE of the *wet* cells along the embankment's upstream foot) and the volume
stored east of the embankment; from them the time downstream water first
exceeds 1 m³ and the upstream WSE then. Results (0.9.0; the same to the
digits shown since 0.8.0):

| | first downstream water | upstream WSE then | WSE at 6 h | downstream at 6 h |
|---|---|---|---|---|
| SGS | 962 s | 5.26 m (sill 5.0) | 6.41 m | 114 800 m³ |
| standard | 16 442 s | 6.78 m (crest 7.0) | 7.00 m | 9 600 m³ |

Standard's crest is the lowest cell-mean route across the embankment, 6.74 m:
the notch lowers the means of the cells it crosses. Between 5 and 6 h SGS
passes 8.25 m³/s through the notch at 1.38 m of head, within the
broad-crested-weir discharge $`1.705 \cdot W \cdot H^{1.5}`$ of the 4 m notch (11.07 m³/s at
that head): SGS faces are limited to critical flow (`--sgs-critical`,
HYDRAULICS §9.2, §15.14).

Checks: mass balance and stored volume; standard passes no water until the
upstream WSE reaches its cell-mean crest, which lies within 0.5 m of the real
one; SGS passes water while the upstream WSE is $`\ge 0.5`$ m below the crest and
within 0.5 m of the sill; on the SGS mesh the lowest route through cell
minima is set by the ground at the embankment's foot, not by the embankment;
SGS passes no more than the weir discharge (+2%; `q_down_5to6h`,
`head_5to6h`); SGS has more water downstream at every output time before
standard overtops (129 of them).

The case also records where the water crosses (cells of the first row east
of the embankment, and downstream volume within / beyond 50 m of the notch
line, `v_down_notch_band_*`, `v_down_off_notch_*`): nothing crosses the 40 m
embankment away from the notch. SGS results up to 0.7.x (no critical-flow
limit; 0.6.0 before the conveyance rework) and the detailed crossing
analysis: LEGACY.md §T2.1.

### 2b. North/south volume-symmetry benchmark (`planar_slope`)

The generator with `--emb-height 0 --emb-width 0` gives a pure 0.1% plane
(4 × 2 km, 4 m relief) — a domain with no physical north/south distinction,
so any north/south asymmetry of a plume is a mesh/solver artefact. This is
the primary acceptance test of the directional-bias work (`docs/HYDRAULICS.md`
§7–§8, §15): the N/S volume split is an integrated quantity, far less noisy
than per-cell velocity directions. §8 runs it on twelve mesh families.

The case injects 0.1 m³/s at $`x = 400`$ m on the centre line (the generator's
injection point), closed boundaries, 72 000 s with $`\Delta t \le 2`$ s, standard flow and
the default scheme, on A5 res 16, 18 and a 25 m Cartesian grid (20–90 s of
simulation per run). Metrics (`FA.planar_metrics` about the source cell) at 5,
10, 15 and 20 h: `asym` = $`(V_N - V_S)/(V_N + V_S)`$ excluding a $`\pm 37.5`$ m band,
the lateral skew `A2`, the plume deflection, and flow-direction statistics at
20 h. Results (0.8.0; the same to the digits shown since 0.4.1; 20 h):

| | asym | deflection | mean flow direction |
|---|---|---|---|
| A5 res 16 | +0.089 | +1.9° | −3.4° |
| A5 res 18 | +0.088 | +0.8° | +2.4° |
| Cartesian 25 m | $`-1 \cdot 10^{-5}`$ | $`-5 \cdot 10^{-5}`$° | 0.0° |

Checks: mass balance and stored volume; Cartesian symmetric to $`10^{-3}`$ (its grid
is mirror-symmetric about the source row); A5 $`\lvert \text{asym} \rvert < 0.2`$ and deflection $`< 5`$°
at every time (before 0.2.0 the res-18 value was 0.87 with 14°); flow within 5°
of downslope, with $`\ge 90`$% of the moving cells within $`\pm 30^\circ`$ of it. The band is
37.5 m, not the historical 50 m: on the 25 m grid $`\pm 50`$ m falls on cell
centres, and rounding decides their side (asym −0.11 for a symmetric plume).
`test/test_planar_symmetry.jl` and `test/wp1_metrics.jl planar` compute the
same metrics for any output file. Results with older schemes and source
positions: LEGACY.md §T2.2.

Refinement and source position (`test/diag_i1_planar_slope.jl`: the same
set-up on A5 res 16, 18 and 20, six source positions). At 20 h the A5
asymmetry is +0.089, +0.088 and +0.131 at res 16, 18 and 20, and +0.09 to
+0.25 (res 18) or +0.10 to +0.14 (res 20) as the source moves by 4–250 m. It
does not decrease with refinement, and it does not fade as the plume grows
(res 20: +0.06 at 0.1 km² wetted, +0.12 at 1 km²), so it is not an
artefact of the plume's start in one cell. In the frozen-coefficient test the default scheme is
isotropic on the same meshes (deflection ≤ 0.001°, conductance ratio
1.0000). Of the scheme's options only $`\theta`$ moves it (0.9 → 1: +0.100 →
+0.089 at res 16); the limiter and the $`\eta`$ filter change it by < 0.003.

### 2c. SGS on a strip with known answers (`sgs_strip`)

A sub-cell channel in a sloping strip, where normal flow, storage and
arrival times are known analytically. (Written in 0.5.1 to ask whether SGS's
large storage at Carlisle then was a matter of measurement or of lost
conveyance; it found the conveyance defects that 0.7.0 fixed, LEGACY.md
§T2.3.) Notebook: `notebooks/04_sgs_strip.ipynb`.

```bash
FLOODA5_NO_VIS=1 julia --project=. cases/run.jl run sgs_strip -P 2     # ~40 min the first time
```

**Terrain** (`cases/scripts/sgs_strip_dem.jl`, 0.5 m DEM with the analytic
terrain at the pixel centres, EPSG:4326 in the
Cartesian generator's metric frame about 0°E 51°N; geometry and analytic
hydraulics in `cases/scripts/sgs_strip_geometry.jl`): a strip 4000 m long
and 60 m wide on a 0.1% slope, a 5 m × 1 m rectangular channel on its centre
line, Manning $`n = 0.03`$, no walls in the DEM (`--wall 0`); the mesh edges are
closed (`--bc-file`: a Closed line round the strip, a ZeroGradient line
across the downstream end). Below $`x = 3800`$ m the bed steepens to 2.1%, a
supercritical control that isolates the strip from each model's outflow
boundary (in a trial without it, the 2.5 m SWE run's transmissive outlet held
the water 0.86 m above normal depth at the outlet and was still filling at
6 h). Inflow 3 m³/s (in bank) or 20 m³/s (overbank) in the channel 31 m from
the upstream end, 10-minute ramp. Meshes: Cartesian 20 m (3 rows; the channel
a quarter of the middle row) with SGS tables or cell-mean beds; A5 res 18
likewise (every cell the AOI touches: a ragged strip 95 m wide on average); a
Cartesian 2.5 m reference. Runs (16): SGS (default, and `--sgs-conveyance
lumped`), standard flow (LI) and SWE on 20 m; SGS and LI on A5; LI and SWE on
2.5 m; 8 h (2.5 m: 4 h).

**Analytic answers** (level $`\delta`$ above the floodplain at uniform flow): 2-D
($`\sum_{\text{strips}} h^{5/3}`$, the fine-grid limit) −0.267 / +0.372 m with 3.57 /
27.34 m²/m of storage; 20 m cell-mean rows +0.045 / +0.409 m (7.71 /
29.52 m²/m); 20 m rows with their true section and one hydraulic radius
$`R = A/P`$ per face (`--sgs-conveyance lumped`) −0.254 / +0.409 m. The SGS
default sums $`h^{5/3}`$ over each face's profile and should give the 2-D level. Above the floodplain the volume above the cell-mean
bed *is* the water volume, so a cell-mean grid's storage differs from the
true volume only where cells are partly wet (in bank: $`2.2\times`$ here).
`cases/scripts/sgs_strip_tables.jl` (a preparation step) compares the SGS
tables with the terrain directly.

Results (0.9.0; the same to the digits shown since 0.7.0; measuring reach
x = 1000–2000 m, last frame; storage in m²/m):

| | 3 m³/s $`\delta`$ (m) | storage | 20 m³/s $`\delta`$ (m) | storage | $`\mathrm{d}S/\mathrm{d}t \div Q`$ at 20 m³/s |
|---|---|---|---|---|---|
| analytic 2-D | −0.267 | 3.57 | 0.372 | 27.34 | 0 |
| analytic, lumped 20 m rows | −0.254 | 3.64 | 0.409 | 29.52 | 0 |
| LI / SWE 2.5 m | −0.263 / −0.264 | 3.57 / 3.56 | 0.373 / 0.373 | 27.38 | 0 |
| LI / SWE 20 m | 0.045 | 7.70 | 0.408 | 29.52 | 0 |
| **SGS 20 m** | **−0.279** | **3.50** | **0.362** | **26.71** | 0 |
| SGS 20 m, `--sgs-conveyance lumped` | −0.271 | 3.55 | 0.399 | 28.91 | 0 |
| LI A5 res 18 | 0.095 | 14.09 | 0.390 | 42.05 | 0 |
| **SGS A5 res 18** | **−0.277** | **3.50** | **0.340** | **37.35** | 0 |

(The 2-D analytic level for the A5 strip's own mean width, 95 m, is +0.290 m
overbank; its ragged edges hold slack water in both A5 models.)

SGS on the 20 m grid, with the channel a quarter of a cell, holds the 2-D
level in and out of bank, as does SGS on A5 in bank. The SGS tables hold
the terrain's volume to 0.3% on the Cartesian grid and 3% at worst on A5;
face areas are within 1–2% and conveyance within 3% (HYDRAULICS §9).

Checks: the 2.5 m references against the analytic levels (0.03 m, 3%) and
in-bank arrival times (10%); the 20 m LI/SWE runs against the cell-mean
analytic; A5 LI steady and within 0.15 m overbank; the SGS tables against the
terrain (volume 1%; face areas and conveyance within 10% / 5%; 20 m³/s at the
bed slope); SGS 20 m at the 2-D level within 0.03 m and 5% in and out of
bank; the lumped runs at the lumped level; SGS arrival within 15% of the
2.5 m reference; A5 SGS within 0.05 m in bank, and overbank no further from
the 2-D answer for its width than A5 LI; the measurement identity; mass. All
pass since 0.7.0 (eight were expected failures before: LEGACY.md §T2.3).

### 2d. A wall with no gap: is a barrier inside a cell a barrier? (`planar_wall`)

A wall across the flow, with no gap, must hold the water back until it
overtops — also when the wall is narrower than a cell and crosses the cell's
inside. Standard flow sees such a wall only as a ridge in the cell-mean
beds. SGS sees it through connectivity (HYDRAULICS §9.3): a point of a face
conveys only from the level at which it is connected, below the water, to
the main basins of both cells, so the faces behind the wall are closed up to
its crest. `planar_embankment` cannot show this, because water may use the
notch.

```bash
FLOODA5_NO_VIS=1 julia --project=. cases/run.jl run planar_wall -P 2     # ~20 min the first time
```

**Terrain**: the §2a plane (2 × 0.5 km, 0.5% west→east, 2 m DEM) with a 3 m
wall across it and **no notch** (`--notch-width 0`), one DEM and four meshes
per wall in `test/case_runs/planar_wall/{wide,thin}/`:

| wall | extent | crest | against the mesh |
|---|---|---|---|
| `wide` | 40 m, $`x = 980`$–1020 m | 8.00 m | wider than a res-18 A5 cell (~22 m) and two Cartesian 20 m cells |
| `thin` | 4 m (2 pixels), $`x = 988`$–992 m | 8.05 m | narrower than any cell; inside the Cartesian column $`x = 981.1`$–1001.1 m |

**Design**: 10 m³/s (10-minute ramp) at $`x = 200`$ m on the centre line, closed
boundaries, 6 h: 213 000 m³. As a level pool against the wall's upstream face
that is a wedge, $`V(\eta) = 5 \cdot 10^{4}\,(\eta - z_w)^2`$ m³, so the level ends 2.06 m above
the ground at the face: 7.16 m (wide) and 7.12 m (thin), 0.84 and 0.93 m
below the crests. In a correct model no water passes. Runs: SGS and standard
flow, A5 res 18 and Cartesian 20 m, each wall (8; ~1 min each on 2 threads).

**Metrics** per run (cells sorted by polygon: entirely west of the wall,
entirely east, straddling): the volume east of the wall through time
(`v_down_*h`, `v_down_end`, `frac_down_end`), the time it first exceeds 1 m³,
the highest water level of the wet cells along the wall's upstream foot then
and at the end (`wse_up_*`), the highest level at the wall then including the
cells the wall crosses (`wse_wall_at_first_down`), and where the water
crossed: the cells of the first row east of the wall that hold water at that
time (`cross_n_cells`, `cross_y_min/max`), against the foot cells holding
water then (`touch_*`: the stretch of wall the water has reached), and the
fraction of the row holding water through time (`row_wet_frac_*`).

**Results** (0.9.0; the same to the digits shown since 0.8.0):

| run | downstream at 6 h | first downstream water | upstream level then | upstream level at 6 h |
|---|---|---|---|---|
| SGS, A5, wide | 0 | never | — | 7.08 m |
| standard, A5, wide | 0 | never | — | 7.06 m |
| SGS, Cartesian, wide | 0 | never | — | 7.15 m |
| standard, Cartesian, wide | 0 | never | — | 7.12 m |
| **SGS, A5, thin** | **0** | **never** | — | **7.06 m** |
| standard, A5, thin | 177 800 m³ (83.5%) | 2 882 s | 5.48 m (ridge 5.39) | 5.66 m |
| **SGS, Cartesian, thin** | **0** | **never** | — | **7.14 m** |
| standard, Cartesian, thin | 175 500 m³ (82.4%) | 3 842 s | 5.69 m (ridge 5.64) | 5.72 m |

(Level pool 7.16 m for the wide wall, 7.12 m for the thin one; crests 8.00
and 8.05 m.)

- **SGS holds both walls on both meshes**: the pond rises to within 0.08 m of
  the level-pool level and nothing passes. The wall may be
  moved by up to one cell (the faces that close are those of the cells it
  crosses).
- **The wide wall holds in every run**: every route across it passes a face
  that lies on the wall.
- **Standard flow overtops the thin wall early**, at the level of the ridge
  that the wall makes in the cell-mean beds (the lowest cell-mean route:
  5.39 m on A5, 5.64 m Cartesian, against a crest of 8.05 m). That is the
  known limit of cell-mean beds that SGS exists to remove.

Checks: mass balance and stored volume; the design (level-pool level $`\ge 0.5`$ m
below the crest; the upstream level stays below the crest and the level-pool
level in every run); no water downstream ($`< 1`$ m³ at 6 h) for the four wide
runs and the two SGS thin runs; the standard thin runs see the wall as a
ridge more than 1 m below its crest and pass no water until the upstream
level reaches it. All pass since 0.7.0.

Until 0.6.0 SGS passed the thin wall as soon as the water reached it (58–64%
of the inflow downstream at 6 h): it conveyed through each face with the DEM
profile on the face line only, so a barrier inside a cell was not seen.
Those results, the 0.7.0 fix, and a trial with the wall on a cell face that
exposed the half-pixel DEM registration of ≤ 0.7.1: LEGACY.md §T2.4.

### 2e. A pool at rest on rough ground: is the volume right? (`sgs_pool`)

*Question.* At the Carlisle peak SGS stores 0.70–0.79 of the 5 m SWE run.
Could part of that be the volume representation — a 25 m cell's table
against the 5 m pixels it stands for? Water at rest answers it, because its
level depends on the geometry alone (HYDRAULICS §15.16).

*Terrain* (`cases/scripts/sgs_pool_dem.jl`): 500 × 400 m of 5 m pixels in
British National Grid (north-west corner 338 495 E, 557 760 N, not on a
multiple of 25 m, like the Carlisle DEM): a bowl, a 0.2% tilt, ridges and
hollows of 25–80 m ($`\pm 0.35`$ m), pixel noise ($`\pm 0.15`$ m) and a one-pixel channel
1 m deep, with every depression filled to its spill level towards one sink
(4-connected, as the models connect cells), so that water at rest stands at
one level over exactly the pixels below it. The exact level for a volume $`V`$
is the $`\eta`$ with $`\sum_p a_p \max(\eta - z_p, 0) = V`$. The 25 m grid is the exact 5 × 5
block means (`cases/scripts/block_dem.jl`).

*Runs.* 52 866 m³ enters at the sink in 2 h; 4 h at rest; closed boundaries.
Standard flow on the 5 m pixels; on the 25 m grid SGS with tables from the
pixels (`--sgs-sampling pixels`), SGS with the default bilinear tables, and
standard flow on the block means. About a minute each.

*Results* (0.9.2; level at rest − exact level for the run's stored volume):

| run | level − exact | its own geometry − exact |
|---|---|---|
| standard flow, 5 m pixels | +0.0 mm | 0 |
| SGS 25 m, tables from the pixels | +0.1 mm | −0.0 mm |
| SGS 25 m, bilinear tables (default) | +2.3 mm | +2.3 mm |
| standard flow 25 m, block means | +11.6 mm | +11.6 mm |

"Its own geometry" is the level that run's tables (or cell-mean beds) give
for its volume at rest, so the second column is the representation's error
and the difference between the columns whether the run is at rest. The
default tables describe a bilinear surface through the pixel centres, which
is smoother than the pixels, so they store slightly less at a given level
(0.4% of the pool's volume here). Volume representation is not what
separates SGS from the 5 m runs at Carlisle.

Checks: the inflow point lies in the sink pixel; mass and stored volume;
every run at rest (levels within 5 mm of each other and within 1 mm of its
own geometry's level); the 5 m run at the exact level ($`\pm 1`$ mm); SGS with
pixel tables holding the pixels' volume exactly ($`\pm 0.1`$ mm) and at the exact
level ($`\pm 1`$ mm); SGS with bilinear tables within 1 cm.

### 2f. A channel at an angle to the grid (`oblique_channel`)

*Question.* On a Cartesian grid an oblique channel is a staircase of
pixels. Does a model convey it as the channel, or as the staircase?

*Terrain* (`cases/scripts/oblique_channel_dem.jl`): a rectangular channel
15 m wide (three 5 m pixels) and 2 m deep, bed slope 0.002, between
floodplains at the bank top, at 0°, 26.565° (1:2) and 45° to the grid;
walls beyond the floodplains and a steep drop past $`s = 1300`$ m (critical
control). 25 m³/s in bank, $`n = 0.035`$, 3 h. The analytic answer is the 2-D
normal depth (friction on the bed only) for the rasterised channel — its
pixels' area per metre, $`W_r = 15.0`$, 15.71 and 17.62 m — since every model
sees those pixels.

*Runs* per angle: standard flow and SWE on the 5 m pixels, SGS on the exact
25 m blocks (pixel tables), standard flow on the block means.

*Results* (0.9.2; mean level over the channel in $`s = 400`$–1000 m − analytic, m):

| run | 0° | 26.565° | 45° |
|---|---|---|---|
| standard flow, 5 m | −0.012 | +0.135 | +0.115 |
| SWE, 5 m | −0.007 | **+0.850** (floodplains flooded) | +0.220 |
| SGS 25 m (pixel tables) | −0.030 | +0.082 | +0.060 |
| standard flow 25 m (block means) | +0.77 | +1.10 | +1.25 |

Outside the case: on 2.5 m pixels standard flow is +0.063 / +0.058 m and SWE
+0.718 / +0.115 m (26.565° / 45°; SGS 25 m from those pixels −0.014 /
−0.006 m); SWE in Float32 on the GPU matches Float64 on the CPU to the
millimetre; for a channel 45 m wide (nine pixels) SWE is +0.342 m at 26.565°
and +0.095 m at 45°, standard flow +0.03 m. Aligned with the grid every model
holds the analytic level. Oblique, the staircase of the rasterised banks
costs SWE head — form drag at every step, which keeps its shape at any pixel
size, so it falls only slowly with resolution — far more than it costs
standard flow; SGS at 25 m is the least sensitive to the angle.

Checks: at 0° the 5 m runs and SGS within 5 cm of the analytic level; SGS
within 10 cm and 5 m standard flow within 15 cm at every angle; 5 m SWE
within 15 cm at every angle, an **expected failure** (a property of the 5 m
reference).

### 2g. An abrupt contraction and expansion (`channel_constriction`)

*Question.* At the Carlisle peak the 5 m SWE run stands 0.4–0.5 m above
5 m standard flow over the Eden's upstream floodplain, the step at the
constricted reach through the city (HYDRAULICS §15.16). The local-inertial
equations have no convective term, so they lose no head where the flow
contracts and expands; the shallow-water equations conserve momentum, so
they do. Here the channel is aligned with the grid, so there is no
staircase.

*Terrain* (`cases/scripts/channel_constriction_dem.jl`): a channel 65 m
wide between walls, bed slope 0.0005, narrowing abruptly to 35 m for 25 m
at $`s = 2000`$ m; a broad-crested sill at $`s = 3500`$ m, its crest set so that
critical flow over it needs the normal flow's energy, holds the channel
above it at normal depth (2.99 m for 300 m³/s, $`n = 0.03`$; Froude 0.29, about
0.65 in the opening). 4 h. Runs: standard flow and SWE on the 5 m pixels,
SGS on the exact 25 m blocks (pixel tables), standard flow on the block
means.

*Answers* (`cases/scripts/channel_constriction_1d.jl`), 1-D from each run's
own level at $`s = 2600`$ m (so the control drops out): local-inertial
($`\mathrm{d}\eta/\mathrm{d}s = -S_f`$, the level continuous through the opening), lossless energy,
energy with the Borda–Carnot loss $`(v_o - v_w)^2/2g`$ at the expansion, and the
step-backwater coefficients for abrupt transitions (0.6 of the change in
velocity head at the contraction, 0.8 at the expansion). For this design the
four give +0.03, +0.06, +0.18 and about +0.45 m of afflux above normal.

*Results* (0.9.2; mean level over $`s = 1500`$–1950 m − each answer, m):

| run | local-inertial | lossless | Borda | abrupt |
|---|---|---|---|---|
| standard flow, 5 m | **+0.016** | −0.020 | −0.129 | −0.440 |
| SGS 25 m (pixel tables) | **+0.022** | +0.003 | −0.096 | −0.386 |
| SWE, 5 m | +0.339 | +0.329 | +0.238 | **−0.033** |
| standard flow 25 m (block means) | +1.450 | +1.439 | +1.347 | +1.074 |

Standard flow and SGS follow the local-inertial answer; SWE loses more than
the Borda–Carnot head (flow separation at the opening's corners, a vena
contracta) and close to what the engineering coefficients give for a
sharp-cornered opening. So the head SWE loses at a constriction is physical,
and a model without the convective term does not have it. (On the 25 m block
means the opening, 35 m wide, is not resolved: the level stands about 1.4 m
above every answer.)

*Momentum on SGS faces* (`--sgs-momentum advection`, HYDRAULICS §9.8; one
more run on the 25 m blocks):

| run | local-inertial | lossless | Borda | abrupt |
|---|---|---|---|---|
| SGS 25 m, `advection` | +0.155 | +0.123 | **+0.016** | −0.292 |

On the normal-depth scale the afflux is +0.03 m (5 m standard flow), +0.06
(SGS `none`), +0.18 (`advection`; Borda +0.16) and +0.40 m
(5 m SWE; abrupt coefficients +0.45). `advection` loses the Borda–Carnot head
at the expansion (the momentum balance over a sudden widening is that loss)
but not the extra head of separated flow at sharp corners, which 25 m blocks
do not resolve. The pass mark for SGS is Borda's afflux (±5 cm); the
abrupt-transition coefficients and 5 m SWE are context, not targets
(HYDRAULICS §9.8).

Checks: 5 m standard flow and SGS within 5 cm of the local-inertial answer;
5 m SWE between the Borda–Carnot head and the abrupt-transition
coefficients ($`\pm 5`$ cm); SGS `advection` within 5 cm of the Borda–Carnot
answer.

### 2h. A gradual contraction and expansion (`channel_transition`)

*Question.* Where a channel narrows gradually the shallow-water equations
lose almost no head, but the level draws down into the narrow reach by the
change in velocity head. Local-inertial equations have neither the drawdown
nor the loss.

*Terrain* (`cases/scripts/channel_transition_dem.jl`): `channel_constriction`'s
channel (65 m, slope 0.0005, $`n = 0.03`$, 300 m³/s, the sill holding normal
depth 2.99 m), its walls stepping in one pixel each side at
$`s = 1800`$, 1830 and 1860 m (to 35 m), a throat to 2000 m, and out again at
2000, 2100 and 2200 m. 4 h. Runs: standard flow and SWE on the 5 m pixels;
SGS on the exact 25 m blocks with `--sgs-momentum none` and `advection`.

*Answers*: 1-D from each run's own level at $`s = 2700`$ m — local-inertial,
lossless energy, and energy with a Borda–Carnot loss at each widening step.
Metrics: the mean level over $`s = 1300`$–1750 m (above) and 1900–1975 m (the
throat), the drawdown (throat − above).

*Results* (4 h; drawdown, and the level above less the Borda answer, m):

| run | drawdown | 1-D energy drawdown | above − Borda |
|---|---|---|---|
| standard flow, 5 m | −0.074 | −0.474 | −0.138 |
| SGS 25 m, `none` | −0.036 | −0.398 | −0.110 |
| SGS 25 m, `advection` | **−0.406** | −0.455 | **−0.005** |
| SWE, 5 m | **−0.385** | −0.344 | +0.107 |

SGS with `advection` draws down into the throat as the energy answer does and
loses the Borda head; `none` has no drawdown. 5 m SWE loses 0.11 m
more than Borda (separation at the one-pixel corners of each step).

Checks: SWE and SGS `advection` drawdowns within 5 cm of the energy answer;
SGS `advection` between the energy and the Borda levels ($`\pm 5`$ cm); SWE at
least the Borda level (−5 cm); standard flow and SGS `none` with no drawdown
(< 0.10 m).

### 2i. A hydraulic jump below a chute (`channel_jump`)

*Question.* Does a model carry supercritical flow off a chute and put the
jump where the momentum balance puts it? Standard flow caps the Froude
number at 0.8 and SGS limits each face to critical flow, so without momentum
the flow down a chute stays near critical depth.

*Terrain* (`cases/scripts/channel_jump_dem.jl`): a channel 20 m wide,
$`n = 0.015`$, 40 m³/s ($`q = 2`$ m²/s): a pool, a chute at 0.05 from $`s = 200`$
to 400 m (normal depth 0.30 m, Froude 3.9), a horizontal apron to 1000 m, a
sill 0.20 m high, then a steep outlet. 2 h. Runs as §2h, and (0.23.0) SGS
`advection` with the chute's time-step fixes (`--sgs-mom-dt area
--sgs-mom-residence on`, HYDRAULICS §9.8) at Courant 0.5 (`sgs25_adv_fix`)
and 0.35 (`sgs25_adv_fix_c035`).

*Answer* (`cases/scripts/channel_jump_1d.jl`): the supercritical profile from
the brink and the subcritical profile from the sill meet where their
momentum functions are equal (Bélanger); toe at 404.5 m. Metrics at 2 h
from each column's depth (its cells' level less their lowest bed): the chute
depth over $`s = 300`$–390 m, the toe (where the depth first passes the mean
of the two sequent depths), the depth 50–150 m below the toe less the 1-D
subcritical profile. (An SGS block on the chute stores its level-pool volume,
not the sheet's; the depth at its lowest pixel is what its faces carry.)

*Results* (2 h):

| run | chute depth (m) | toe (m) | below the toe − 1-D (m) |
|---|---|---|---|
| 1-D answer | 0.30 | 404.5 | |
| standard flow, 5 m | 0.862 | (388.8) | (−0.058) |
| SGS 25 m, `none` | 1.148 | no jump | |
| SGS 25 m, `advection` | 0.343 | **399.0** | −0.069 |
| SGS 25 m, `advection` + fixes, Courant 0.5 | 0.285 | 426.0 | −0.071 |
| SGS 25 m, `advection` + fixes, Courant 0.35 | 0.285 | 426.1 | −0.071 |
| SWE, 5 m | 0.322 | 402.1 | +0.010 |

Standard flow leaves the chute near critical depth (0.86 m; critical 0.74 m),
so its rise at 389 m is not a jump. With `advection` SGS carries the
supercritical flow off the chute and jumps 5.5 m upstream of the answer; the depth
below the jump is 0.90 of Bélanger's sequent depth for its own toe. Its
chute stands 14% over normal depth with the flow path at the face's level
(`--sgs-path face`, the default since 0.17.0); with `--sgs-path cell` it is
0.313 m (toe 425.7 m, depth below 1.06 of Bélanger's). The cause is the
time step: the face path's shorter flow path made the time step's face
speed too low, $`Q\,\Delta t`$ passed a chute block's volume and the
positivity limiter set the depth. With the fixes the chute is 0.285 m (5%
under normal depth, the face path's shorter $`L`$ on the chute) at either
Courant number, and the toe 426 m (21.5 m downstream of the answer, as
with `--sgs-path cell`; the depth below it 1.06 of Bélanger's).
HYDRAULICS §9.8.

Checks: SWE, SGS `advection` and SGS `advection` with the fixes (both
Courant numbers): the chute depth within 10% of normal depth, the toe within
25 m of the 1-D answer and the depth below it within 10 cm of the 1-D
profile; standard flow and SGS `none` are expected to fail the chute depth
(xfail), and so is plain SGS `advection` (its time step, above).

### 2j. Dam breaks on a flat strip (`dam_break_1d`)

*Question.* The momentum of the flow with nothing to hide it: a rarefaction,
a moving bore and a wet/dry front on a frictionless bed, against exact
answers (Stoker for a wet bed, Ritter for a dry one; SWASHES §4.1,
`cases/scripts/dam_break_1d.jl`).

*Terrain* (`cases/scripts/dam_break_dem.jl`): a flat strip 3000 m × 25 m on
5 m pixels, closed, $`n = 0`$; the dam at $`x = 1000`$ m; 2 m above it and 0.5 m
(Stoker) or nothing (Ritter) below, from a depth raster (`--start-depth`).
120 s. Runs, per dam break: standard flow and SWE on the 5 m pixels; SGS on the
exact 25 m blocks with `--sgs-momentum none` and `advection`.

*Results* (120 s; exact: plateau 1.103 m, bore 500 m, Ritter 0.1 m front
706.5 m):

| run | Stoker L1 (m) | plateau (m) | bore (m) | Ritter L1 (m) | 0.1 m front (m) |
|---|---|---|---|---|---|
| standard flow, 5 m | 0.081 | 1.212 | 440.9 | 0.136 | 331.7 |
| SGS 25 m, `none` | 0.090 | 1.200 | 379.1 | 0.133 | 278.6 |
| SGS 25 m, `advection` | **0.012** | **1.115** | **496.6** | **0.032** | 576.3 |
| SWE, 5 m | 0.001 | 1.103 | 500.1 | 0.001 | 706.1 |

With `advection` the Stoker answer is matched to within a cell; the Ritter
front over the dry bed runs 18% short, because the momentum terms ramp in
over the first 5 cm of face depth and the critical-flow limit holds the thin
front (−13% with `--sgs-critical off`). Local-inertial runs are slow, as de Almeida & Bates (2013) found.

Checks: no volume change; SWE mean depth error < 0.02 m; SGS `advection`
mean depth error < 0.05 m, plateau within 3%, bore within 25 m; the Ritter
front within 10% is expected to fail (xfail), as is the Stoker bore for
standard flow and SGS `none`.

---

## 3. Carlisle 2005 Flood Event

**Location:** `test/carlisle/`
**Purpose:** test FloodA5 on a well-documented historical flood with real
LiDAR topography and measured river hydrographs, on several meshes and with
every flow model, against a 5 m shallow-water benchmark. The Carlisle 2005
event is a standard benchmark for 2-D flood models. Notebook:
`notebooks/03_carlisle.ipynb`; physics discussion: HYDRAULICS §15.10–15.16.

### Domain

A 4.75 km × 3.06 km section of the River Eden floodplain, Carlisle, UK
(`test/carlisle/Carlisle_domain.geojson`). The domain covers the confluence of
the Eden, Caldew, and Petteril rivers. Approximate extents:
54.88°N–54.91°N, 2.96°W–2.89°W.

**DEM:** `test/carlisle/Carlisle_LiDAR_5m_mean.tif` — 5 m resolution mean LiDAR,
in British National Grid, in the repository (about 4.6 MB).

### Boundary conditions

Three upstream inflow points (Rivers Eden, Caldew and Petteril) and one open
outflow boundary segment on the western edge, in LISFLOOD-FP format:

- `test/carlisle/carlisle_wgs84.bci` — boundary condition entry file
  (WGS 84 decimal degree coordinates)
- `test/carlisle/carlisle_wgs84.bdy` — companion hydrograph file

The `.bdy` file holds 241 values at 0.5 h intervals (0–120 h) per river. The
Eden peaks at 1 273 m³/s at 55.5 h, the Caldew at about 249 m³/s at 38.5 h
and the Petteril at about 83 m³/s at 44 h.

The `carlisle.bci` and `carlisle.bdy` variants use British National Grid (EPSG:27700)
projected coordinates and require `--bc-epsg 27700`.

### The cases

Six registry cases (`cases/registry/carlisle.jl`, `carlisle_1m.jl` (§3a) and
`mesh_families_carlisle` in §8) run the event. All start with the river dry,
open boundaries, and output every 15 or 30 min (the 1 m and 2 m runs every 1.5 h).

| Case | Window | Meshes | Runs |
|---|---|---|---|
| `carlisle` | 0–6 h, with a 10 mm/h test rain | A5 res 18; Cartesian 20 m | standard and SWE on each; SGS on A5; standard without rain on each |
| `carlisle_peak` | 0–55.5 h, compared at 49.5, 52.5, 55.5 h; river inflow only | the same meshes | standard and SWE on each; SGS on A5, with and without the critical-flow limit, and with `--sgs-momentum advection` |
| `carlisle_peak_fine` | as `carlisle_peak` | Cartesian 5 m (582 012 cells, GPU) | standard (Float64) and SWE (Float32): **the benchmark** |
| `carlisle_peak_1m` (§3a) | as `carlisle_peak` | Cartesian 1 m (14 565 600 cells), 2 m, 5 m on the EA 1 m LiDAR (GPU) | standard at 1 m and 2 m (Float64), SWE at 5 m (Float32) |
| `carlisle_peak_1m_sgs` (§3a) | as `carlisle_peak` | Cartesian 5, 10, 20 m blocks of the 1 m pixels (GPU) | standard (cell-mean) and SGS from the pixels, without and with `--sgs-momentum advection` |
| `mesh_families_carlisle` (§8) | as `carlisle_peak` | 11 more families at ~22 m | standard and SGS on each |

The A5 mesh is res 18 (~22 m cells). The 20 m Cartesian grid is aligned with
the LiDAR averaged to 20 m (`cases/scripts/average_dem.jl`: GDAL
`-tr 20 20 -r average -tap`, then `--meshgen-cartesian dem20.tif`), so it
takes the raster's pixels. The cases build their own meshes in
`test/case_runs/carlisle/` (~7 min); `carlisle_peak` reuses them (run
`cases/run.jl prep carlisle` first), and `carlisle_peak_fine` uses the 5 m
mesh of the benchmark suite (`julia --project=. benchmarks/run.jl` builds
it). To run the event over other windows by hand, take a case's commands
(`cases/run.jl show carlisle_peak`) and change `--sim-duration`.

```bash
FLOODA5_NO_VIS=1 julia --project=. cases/run.jl run carlisle -P 1 -T 4
FLOODA5_NO_VIS=1 julia --project=. cases/run.jl run carlisle_peak -P 2
FLOODA5_NO_VIS=1 julia --project=. cases/run.jl run carlisle_peak_fine -P 2       # needs a CUDA GPU
```

### `carlisle_peak_fine`: the 5 m benchmark

The `carlisle_peak` event on the 5 m Cartesian mesh (582 012 cells),
standard flow (local-inertial; GPU Float64, 1 h 10 min) and SWE (GPU
Float32, 3 h 51 min). **The 5 m SWE run is the benchmark** for the ~22 m
models (decided 2026-11-23); it stores 8.38 Mm³ at 55.5 h, the 5 m
local-inertial run 7.07 Mm³. The 5 m mesh takes the raster's pixels, so the
DEM registration fix of 0.8.0 does not change it. The case's analysis
compares every ~22 m run of `carlisle_peak` (run that first) with both 5 m
runs at 49.5, 52.5 and 55.5 h (`_carl_fine_metrics`, entries `vs5:<job>`):
5 m results aggregated onto each coarse cell; water level where at least
half the cell is wet; CSI of the extent at 0.1 m; SGS wetted area from its
tables.

At 55.5 h (0.9.0; the same to the digits shown since 0.8.0; HYDRAULICS §15.14):

| ~22 m model | vs 5 m SWE: storage | level median (rms) | CSI | vs 5 m LI: storage | level median (rms) | CSI |
|---|---|---|---|---|---|---|
| SWE, A5 | 1.26 | +0.39 (0.56) m | 0.81 | 1.49 | +0.82 (0.84) m | 0.78 |
| SWE, Cartesian | 1.12 | +0.15 (0.29) m | 0.85 | 1.33 | +0.55 (0.58) m | 0.82 |
| local-inertial, A5 | 0.94 | −0.18 (0.25) m | 0.85 | 1.12 | +0.24 (0.34) m | 0.84 |
| local-inertial, Cartesian | 0.95 | −0.22 (0.29) m | 0.85 | 1.12 | +0.20 (0.32) m | 0.85 |
| SGS, A5, no critical-flow limit | 0.71 | −0.49 (0.53) m | 0.77 | 0.84 | −0.14 (0.23) m | 0.81 |
| **SGS, A5** | **0.74** | **−0.47 (0.52) m** | **0.81** | **0.87** | **−0.12 (0.16) m** | **0.85** |
| **SGS, A5, `--sgs-momentum advection`** | **0.85** | **−0.27 (0.29) m** | **0.85** | **1.01** | **+0.11 (0.27) m** | **0.87** |

The ~22 m SWE runs store 12–26% more than 5 m SWE, so they are not
references. SGS reproduces the fine local-inertial solution best (level and
extent at all three times); but the local-inertial equations themselves store
0.84 of SWE's volume at 5 m, and ~22 m local-inertial lands close to 5 m SWE
through compensating errors (its smoothed beds store $`\sim 1.15\times`$ the 5 m
local-inertial run: 1.12–1.17 over the window).

Checks: mass; every ~22 m run compared; and the agreed SGS bar — SGS on A5
no further from the benchmark than standard flow on the same mesh in
storage, rms level and CSI at all three times — an **expected failure**: the
gap is the hydraulics (local-inertial), not the SGS geometry (`sgs_pool`,
§2e, shows the volumes are right; `channel_constriction`, §2g, shows the head
that the local-inertial equations do not lose). Closing it needs a hydraulic
formulation with momentum on the SGS geometry. Since 0.9.2 the same bar is
checked against the 5 m standard-flow run, the like-for-like reference for
SGS as it is: SGS is closer in level and extent at every time, and the check
is an expected failure only in storage at 55.5 h, by 0.01 ($`\lvert 0.872 - 1 \rvert`$
against $`\lvert 1.118 - 1 \rvert`$; the 5 m run's Petteril overtops into the city, a
threshold that moves with the grid's alignment, HYDRAULICS §15.16).

With `--sgs-momentum advection` (HYDRAULICS §9.8; the momentum rows were
run on the A5 mesh and tables of the SGS row) SGS stores 0.84–0.85 of 5 m SWE
through the window, its rms level difference falls from 0.47–0.52 m to
0.28–0.31 m, and its CSI is as good as standard flow's or better after
49.5 h; against the 5 m standard-flow run it stores 1.00–1.01. It is closer
to the benchmark than SGS without momentum at all three times (checked), but
the SGS bar is still an expected failure, in storage and rms (the cell-mean
run's 0.94–0.97 and 0.25–0.27 m come partly from compensating errors).

### `carlisle_peak`: the 6 h before the Eden's peak, river inflow only

It simulates the event from $`t = 0`$ to the Eden's peak (1 273 m³/s at 55.5 h;
the model has no start-time option) and compares the solvers on each mesh
at 49.5, 52.5 and 55.5 h. It has no rain and outputs every 1800 s. Its runs
are standard flow and SWE on each mesh, SGS on A5, and SGS without the
critical-flow limit (`a5_sgs_nocrit`, `--sgs-critical off`: the 0.7.x
hydraulics on the same tables), and SGS with `--sgs-momentum advection`
(`a5_sgs_adv`). The two SWE runs over 55.5 h take several
hours on CPU, at 6 threads each.

Results in the window (0.9.0; the same to the digits shown since 0.8.0;
49.5 / 52.5 / 55.5 h; each model against the ~22 m SWE run on its mesh):

| run | storage at 55.5 h (Mm³) | $`\div`$ SWE | rms $`\Delta h`$ | CSI | bias | area $`> 0.1`$ m at 55.5 h (km²) |
|---|---|---|---|---|---|---|
| A5 SWE | 10.68 | | | | | 5.21 |
| A5 local-inertial | 8.00 | 0.73 / 0.74 / 0.75 | 0.57–0.59 m | 0.86–0.88 | 0.87–0.89 | 4.63 |
| Cartesian SWE | 9.36 | | | | | 4.91 |
| Cartesian local-inertial | 7.92 | 0.86 / 0.86 / 0.85 | 0.29–0.34 m | 0.92–0.93 | 0.93–0.94 | 4.57 |
| A5 SGS | 6.25 | 0.55 / 0.57 / 0.58 | 0.99–1.01 m* | 0.68–0.71* | 0.70–0.73* | 3.55* |
| A5 SGS, no critical-flow limit | 5.99 | 0.53 / 0.55 / 0.56 | 1.00–1.03 m* | 0.64–0.67* | 0.66–0.69* | 3.36* |

\* SGS against SWE: mean depth $`V/A`$ for CSI and bias (wet $`\ge 0.1`$ m), water level
where both are wet for rms $`\Delta h`$ (`_carl_sgs_compare`): an SGS depth is measured
from the cell's lowest ground, so its depth field is not comparable with a
cell-mean model's.

Against its own mesh's SWE run, standard flow near the peak stores less
(in the first 6 h with the test rain it stores more):

- **It conveys more.** Its water is faster where the reference is $`\ge 3`$ m deep:
  $`1.34\times`$ on A5 and $`1.15\times`$ on Cartesian at 55.5 h. It lets more water out and stands
  0.3–0.6 m lower over the floodplain.
- **It is insensitive to the mesh.** The two local-inertial runs store 8.00 and
  7.92 Mm³; the two references differ by 14%.
- **SGS conveys more than local-inertial.** It stores 0.58 of the ~22 m SWE
  run (0.56 without the critical-flow limit) where local-inertial stores
  0.75. The ~22 m SWE run is not a sound reference (above): the SGS bar is
  checked against the 5 m benchmark in `carlisle_peak_fine`.

Checks: mass; volume added = the hydrographs' integral (157.63 Mm³; $`< 10^{-5}`$);
near the peak standard flow stores less than SWE on both meshes; extent
against SWE at 0.1 m with $`\mathrm{CSI} \ge 0.80`$ and bias in $`[0.80, 1.00]`$, rms $`\Delta h \le 0.65`$ m (A5) and $`\le 0.45`$ m (Cartesian); the two standard-flow runs store
within 5% of each other at 55.5 h.

Output frames are the first step at or after their nominal times (less than
one 10 s step late); frames are matched within 300 s, which also reads runs
made up to 0.26.0, whose frames drifted late by up to ~110 s at 55 h
(`LEGACY.md §U4.6`).

### `carlisle`: the first 6 h, with a test rain

It runs the comparison of HYDRAULICS §15.10–15.11: the first 6 h with
10 mm/h rain, on both meshes, each with standard flow and `--flow-model swe`,
plus SGS on A5. The runs take ~50 min on CPU, one 4-thread run at a time
(SWE 21 and 17 min).

Results at 6 h (A5 rows 0.20.0, Cartesian rows 0.9.0; recorded values in
brackets where they differ in the digits shown):

| run | storage (Mm³) | vs SWE: storage | rms $`\Delta h`$ | CSI | bias | arrival (s) |
|---|---|---|---|---|---|---|
| A5 SWE | 2.640 (2.641) | | | | | 6 676 |
| A5 local-inertial | 3.295 | 1.248 (1.25) | 0.28 m | 0.61 | 1.06 | 9 641 |
| Cartesian SWE | 2.331 | | | | | 5 727 (5 736) |
| Cartesian local-inertial | 2.302 | 0.988 (0.99) | 0.13 m | 0.69 | 0.85 | 5 989 |
| A5 SGS | 1.775 | | | | | 3 588 |

Arrival is the time 50 000 m³ has left the domain. The checks: SWE storage
and arrival within 1% and 2% of the record, local-inertial/SWE ratios within
$`\pm 0.05`$, the A5 ratio above the Cartesian one by $`> 0.15`$, $`\mathrm{CSI} \ge 0.55`$ and rms
$`\Delta h \le 0.35`$ m, SGS within 2% of its record, mass balance. Values before 0.8.0
(DEM registration) and SGS before 0.7.0: LEGACY.md §T3.4.

**The rain is a test forcing.** The 10 mm/h uniform rain comes from the damping
series (HYDRAULICS §15.6–15.11); it is not the 2005 event's rain. It puts 60 mm
(0.88 Mm³) on every cell in 6 h (not on the A5 mesh's 33 inert cells, 0.20.0), while the inflows are still low (Eden 100–230
m³/s). It is only 15% of the water added, but it makes most of the 6 h flooded
area. Two extra runs, `a5_li_norain` and `cart_li_norain`, repeat the
local-inertial runs without it. The area deeper than 0.1 m at 6 h is 3.02 km²
with rain and 1.19 km² without on A5, and 2.32 against 0.95 km² on Cartesian
(check: without rain $`< 60`$% of with rain). The 6 h maps of this case show mostly
rain-on-grid, not river flooding.

A5 results are sensitive to round-off in the bed: a regenerated A5 mesh that
differed from the recorded one by $`\le 3 \cdot 10^{-9}`$ m in elevation moved the
local-inertial storage by $`2 \cdot 10^{-4}`$ (rms $`\Delta h`$ 1.5 cm). The expected values hold
for the mesh they were recorded with; re-record after regenerating it on
another machine.

### 3a. The EA 1 m LiDAR: `carlisle_peak_1m`, `carlisle_peak_1m_sgs`

The large-mesh benchmark for the GPU backends and for SGS (2026-12-21): the
`carlisle_peak` event (0–55.5 h, the three inflow hydrographs, no rain,
every side open, the river initially dry; compared at 49.5, 52.5 and
55.5 h) on the Environment Agency's 1 m LiDAR. Registry:
`cases/registry/carlisle_1m.jl`.

**Data.** The EA LIDAR Composite DTM 2022 at 1 m (Open Government Licence;
© Environment Agency copyright and/or database right 2022), four OS 5 km
tiles from the Defra survey download, all of the domain from one National
LIDAR Programme flight (Feb–Mar 2020). They are not in the repository:

```bash
python cases/scripts/fetch_ea_dtm.py test/carlisle/ea_dtm_1m 338000 554000 344000 558500
julia --project=. cases/scripts/mosaic_dem.jl test/carlisle/ea_dtm_1m/Carlisle_EA_DTM_1m_2022.tif \
    338000 554000 344000 558500 --crs-from test/carlisle/Carlisle_LiDAR_5m_mean.tif test/carlisle/ea_dtm_1m/tiles
```

(`test/carlisle/ea_dtm_1m/README.md`: route, files, checksums;
`FLOODA5_EA_DTM_1M` points the cases to the mosaic elsewhere, e.g. from a
`git worktree`.)

**DEM.** Each case cuts its own 1 m DEM from the mosaic on the 5 m DEM's
grid, 5 m wider to the east so that it divides into 2, 5, 10 and 20 m blocks:
338495–343255 × 554700–557760 m (British National Grid), 4760 × 3060 =
14 565 600 pixels, in the 5 m DEM's CRS (`cases/scripts/mosaic_dem.jl`).
Against `Carlisle_LiDAR_5m_mean.tif` (the DTM averaged over its 5 m pixels):

- off the Eden's channel they agree to a few cm (median −0.013 m, mean
  absolute difference 0.074 m, 71% within 5 cm). The 5 m DEM is not a mean
  of this DTM; it agrees best with the EA's 2016 0.5 m survey (where that
  covers: 0.049 m, 86% within 5 cm), most likely an earlier EA composite;
- in the Eden's channel the 5 m DEM has a bed burnt in, 2.09 m (median) below
  the DTM, whose channel is the water surface of the 2020 flight (18 187 5 m
  pixels, one connected channel with the mouths of the Caldew, the Petteril
  and small becks; the upper Caldew and Petteril are not burnt, within ±0.25 m);
- the DTM has bridges removed; the 5 m DEM keeps some decks (one across the
  Eden ~50 m north of the `main` inflow, probably the M6's, and crossings
  along the embankment south-east of it) and older buildings and earthworks
  differ by ±1–4 m in scattered places.

So that both DEMs carry the same channel, the cases burn the 5 m DEM's
channel into the DTM (`cases/scripts/burn_channels.jl`): every 1 m pixel of
the 5 m pixels with $`d > 0.25`$ m in connected groups of at least 1000 is
lowered by its pixel's $`d`$ (the DTM's 5 m mean minus the 5 m DEM). The
1 m DEM's 5 m block means then equal the 5 m DEM in the channel (to
$`5 \cdot 10^{-7}`$ m) and the DTM elsewhere; 0.86 Mm³ lies below the DTM. The
bridge north of the inflow is not burnt (a ~2 m sill upstream of the inflow).
Block means (`cases/scripts/block_dem.jl`) give the 2, 5, 10 and 20 m grids;
the SGS tables come from the 1 m pixels (`--sgs-sampling pixels`, §2e),
which only a Cartesian mesh of whole blocks allows (A5 and the other
families would take bilinear tables from the 1 m DEM; not here).

**The runs.**

| Case | Job | Mesh | Cells | Model | Backend |
|---|---|---|---|---|---|
| `carlisle_peak_1m` | `cart1_li` | 1 m pixels | 14 565 600 | standard | GPU Float64 |
| | `cart2_li` | 2 m blocks | 3 641 400 | standard | GPU Float64 |
| | `cart5_swe` | 5 m blocks | 582 624 | SWE | GPU Float32 |
| `carlisle_peak_1m_sgs` | `cart{5,10,20}_li` | 5, 10, 20 m blocks | 582 624; 145 656; 36 414 | standard (cell-mean) | GPU Float64 |
| | `cart{5,10,20}_sgs` | the same, tables from the 1 m pixels | | SGS | GPU Float64 |
| | `cart{5,10,20}_sgs_adv` | the same | | SGS, `--sgs-momentum advection` | GPU Float64 |

The 1 m and 2 m runs write frames every 1.5 h (49.5, 52.5 and 55.5 h among
them) and a checkpoint at 49.5 h, from which GPU timing windows restart
(`--restart <run>_t178200s.ckpt.h5 --sim-duration …`; the backend may
change on a restart, the precision may not; a restart from 120 s of the 2 m
run reproduced it bit for bit).

On the 1 m and 2 m grids the inflows enter over the area they enter on the
5 m grid: each point of `carlisle.bci` (British National Grid,
`--bc-epsg 27700`) becomes one point at the centre of every cell that
overlaps the 5 m DEM pixel holding it, with the hydrograph times the
overlap over 25 m² (`cases/scripts/spread_inflows.jl`: 25 cells of 1/25
at 1 m, 9 cells of 0.04–0.16 at 2 m). The coarser runs read the WGS 84
copy, `carlisle_wgs84.bci`, which puts `harraby` (the Petteril) in the
5 m pixel north of the one its British National Grid point is in (0.6 m
from their edge); `main` and `cummersdale` are in the same pixels. A point inflow in one 1 m cell
(the Eden: 100 m³/s at the start, 1273 m³/s at the peak) leaves through
4 m of faces; its depth swung between 3 and 9 m from step to step, and
Float32 standard flow went to NaN from there within 100 s (on 2 m cells
too; Float64 ran the 40 s tried). Their `--dt-max` is 0.25 s per metre of
cell (0.25 s at 1 m, 0.5 s at 2 m): on the dry domain the first step is
`--dt-max` long and takes in 10 s of the inflows at once with the 10 s of
`carlisle_peak`; the cap binds only while the deepest wet cell is
shallower than ~0.8 m (Courant 0.7), that is on the first step. (From
0.28.0 the source-aware bound, `--dt-source on`, shortens that step by
itself — HYDRAULICS §5; the cases keep their `--dt-max`, and the recorded
1 m and 2 m runs were made before it.) Every output keeps the cell
polygons and the mesh file's checksum (`--embed-mesh geometry`), not a copy
of the mesh. `carlisle_peak_1m` compares the 2 m and 5 m runs with the 1 m
run, `carlisle_peak_1m_sgs` every run with the 1 m and 2 m standard-flow runs
and the 5 m SWE run (`li1_*`, `li2_*`, `swe5_*`: storage ratio, median and
rms water-level difference where both are at least half wet, CSI at 0.1 m;
`FA.compare_to_fine`). The checks are mass and the volume added; the SGS bar
(SGS no further from the 1 m run than cell-mean standard flow on the same
cells) is to be added once the references have run.

**Sizing** (measured on the meshes: the device arrays of `DeviceRun`; the
host's peak memory in a short run with `--backend ka-cpu`). Standard flow needs 908 bytes per cell on a
device in Float64 and 652 in Float32 (edge, gradient and momentum tables
included), SWE 648 and 424. SGS is dominated by its tables, which grow
with the pixels a face crosses: 13.0 kB per cell at 5 m and 25.0 kB at
20 m in Float64, half that in Float32 (100 bins, `--sgs-bins`). On a 20 GB
GPU (RTX 4000 SFF Ada) every run fits in either precision:

| Mesh | Cells | Device, Float64 | Device, Float32 | Host (run) | Mesh file + prepared file |
|---|---|---|---|---|---|
| 1 m, standard | 14 565 600 | 12.3 GiB | 8.8 GiB | 31–36 GB | 1.2 + 12.5 GB |
| 2 m, standard | 3 641 400 | 3.1 GiB | 2.2 GiB | 9–11 GB | 0.31 + 3.1 GB |
| 5 m, standard / SWE | 582 624 | 0.49 / 0.35 GiB | 0.35 / 0.23 GiB | 2.3 / 2.8 GB | 0.05 + 0.5 GB |
| 5 m, SGS (pixels) | 582 624 | 7.0 GiB | 3.6 GiB | 31 GB | 4.2 + 7.7 GB |
| 10 m, SGS (pixels) | 145 656 | 1.8 GiB | 0.91 GiB | 9 GB | 1.2 + 1.9 GB |
| 20 m, SGS (pixels) | 36 414 | 0.85 GiB | 0.43 GiB | 5 GB | 0.66 + 0.92 GB |

Run times (estimated from the 5 m runs of `carlisle_peak_fine`: 398 568
steps, 97.5 steps/s for standard flow in Float64): Δt scales with the cell
size, so a 1 m run takes ~2.0 M steps and a 2 m run ~1.0 M; at the
benchmark suite's throughput on 4 M cells (standard flow 113 Mcells/s in
Float64, 214 in Float32) the 1 m run takes ~3 days and the 2 m run ~10 h on
an RTX 4000 SFF Ada. The expected values were recorded with 0.25.0 on an
RTX PRO 6000 Blackwell (2 threads per job, as the case runs): 1 m 10 h 19 min
(2 083 150 steps, 17.6 ms a step with the output), 2 m 1 h 24 min, 5 m SWE
(Float32) 1 h 11 min. The 1 m reference is Float64 (before
0.23.1, Float32 standard flow at 1 m went to NaN at t = 433 s: the η
filter's fit at a film of water). Mesh preparation, one thread:
1 m 30 min (44 GB), 2 m 9 min (12 GB),
5 m SGS tables 10 min (25 GB).

```bash
FLOODA5_NO_VIS=1 julia --project=. cases/run.jl prep carlisle_peak_1m carlisle_peak_1m_sgs
FLOODA5_NO_VIS=1 julia --project=. cases/run.jl run carlisle_peak_1m -P 1        # needs a CUDA GPU
FLOODA5_NO_VIS=1 julia --project=. cases/run.jl run carlisle_peak_1m_sgs -P 2
```

### Validation data

Observed flood outlines for the Carlisle 2005 event are available from the UK
Environment Agency and academic publications. Quantitative comparison (F2 score,
hit rate, false alarm ratio) against the observed outline is planned; the
cases compare models with each other and with the 5 m benchmark.

The manual 5-day runs of 0.1.x (commands, the resolution-20 run of the FOSS4G
2026 paper, qualitative expected results and run times): LEGACY.md
§T3.1–T3.3.

---

## 4. Synthetic DEM SGS Validation

Superseded by `planar_embankment` (§2a) and `planar_wall` (§2d). A 4 × 2 km
synthetic basin with a 300 m notch in an embankment on 88 A5 res-14 cells
(`test/synthetic_dem/`, 2026-06, before versioning; not in CI): full text in
LEGACY.md §T4.

---

## 5. Cartesian Backend Validation

Superseded: Cartesian grids are part of `point_spread` (§1), `planar_slope`
(§2b) and nearly every other case, under the current scheme. The validation
of the Cartesian backend as first written (2026-09, released in 0.2.0, with
the 0.1.x numerics): LEGACY.md §T5.

- **5a.** Mesh correctness, `test/audit_cartesian_geometry.jl`: LEGACY.md §T5.1.
- **5b.** Flat-terrain point spread, cardinal against diagonal: LEGACY.md
  §T5.2. Its registry form is `point_spread_smoke` and `point_spread`'s
  Cartesian runs (§1).
- **5c.** Sloped-DEM planar symmetry on a Cartesian grid: LEGACY.md §T5.3;
  now `planar_slope`'s Cartesian run (§2b).
- **5d.** Boundary-proximity check, `test/check_boundary_proximity.jl`:
  LEGACY.md §T5.4.

---

## 6. Mesh Families

The mesh families, their generators (`--meshgen`, `--meshgen-cartesian`,
`--meshgen-dggs`, `mesh/mesh_families.py`) and the mesh contract they share
are documented in `docs/MESHES.md`; §8 runs the benchmarks on twelve of
them. Tier 0 on every family is `test/test_mesh_families.jl` (in CI). This
section's first account of the planar families (0.2.0–0.8.1): LEGACY.md §T6.

---

## 7. Straight-Channel Representation Series

A straight 20 m rectangular channel at 7 orientations and 2 cross-channel
offsets on A5 meshes (res 17–20, cells 44–5.6 m) and on Cartesian grids of
the same cell area, run with the full SWE solver and the local-inertial
default (introduced in 0.3.2). It measures how much conveyance each mesh
loses as the channel narrows to one cell or less, and how that depends on
orientation. Design, results and conclusions are in `HYDRAULICS.md` §15.12;
§8 runs the 22 m part on twelve mesh families. Notebook:
`notebooks/02_channel.ipynb`.

### Domain

A 2 km square at 51° N, 0° E with an analytic bed:
- the channel, with 2 m banks;
- a floodplain rising across the valley at 0.5%;
- a 0.1% slope along the channel, steepening to 2% near the outflow as a
  hydraulic control.

Every edge is open, but the valley is closed upstream of the inflow: the bed is
10 m higher for $`s < -0.475\,L`$ (`make_channel_meshes.jl --upstream-wall
-0.475`), so the whole inflow passes the reach. The inflow is 20 m³/s, constant. Manning n = 0.03, 3 h
to a steady state. The in-bank normal depth is 0.97 m.

### Running the series

Two registry cases (`cases/registry/channel.jl`, outputs in
`test/case_runs/<case>/`) run it with the generator's job names and arguments:

```bash
# `channel` (standard tier): res 18-19, 0° and 45°, offset 0, both meshes and solvers (16 runs, ~15 min)
FLOODA5_NO_VIS=1 julia --project=. cases/run.jl run channel -P 2 -T 4
# `channel_series` (full tier): the whole series below (224 runs, hours; no limd runs)
FLOODA5_NO_VIS=1 julia --project=. cases/run.jl run channel_series -P 2 -T 4
FLOODA5_NO_VIS=1 julia --project=. cases/run.jl show channel   # the commands, to copy
```

Metrics per run (FA's channel metrics): $`\Delta\eta`$ `deta`, the mean in-channel
stage error against normal flow; `spill`, wet floodplain per metre of reach;
`unsteady`; `outflow`, the fraction of the inflow leaving over the last
900 s. Under `series`, the rms and spread of $`\Delta\eta`$ over the orientations (the
table in HYDRAULICS §15.12).

`channel` results with the valley open (the expected values up to 0.9.9,
`cases/expected/v0.9.9/`). In those runs 24–71 % of the inflow left through
the upstream edge (Paper 1 issue I2), so $`\Delta\eta`$ is biased low, by up to
0.7 m. The closed-valley values are recorded at the next release.
$`\Delta\eta`$ in m:

| Mesh, cells | solver | 0° | 45° |
|---|---|---|---|
| A5 res 18, 22 m | local-inertial / SWE | 1.06 / 1.05 | 1.00 / 1.02 |
| A5 res 19, 11 m | local-inertial / SWE | 0.50 / 0.71 | 0.34 / 0.50 |
| Cartesian 22 m | local-inertial / SWE | 0.74 / 0.70 | 1.29 / 1.02 |
| Cartesian 11 m | local-inertial / SWE | 0.12 / 0.07 | 0.50 / 0.51 |

Only local-inertial on the 22 m Cartesian grid at 45° leaves the channel
(32 m of wet floodplain per metre of reach). Checks (`channel`): mass;
steady at 3 h (outflow within 2% at 11 m, 15% at 22 m); $`\Delta\eta`$ falls
from 22 to 11 m for every mesh, angle and solver (with the valley closed, A5
SWE at 0° falls least, from 1.17 to 1.09 m); local-inertial
$`\lvert\Delta\eta\rvert \le`$ SWE $`\lvert\Delta\eta\rvert + 0.15`$ m at 11 m; SWE stays in bank ($`\text{spill} \le 10`$ m) and
nothing spills at 11 m. `channel_series` checks the same properties on
§15.12's table (local-inertial within 0.05 m of SWE at 11 and 5.6 m), with
two differences set on the full closed-valley series (0.10.0). The outflow
test (within 3% from 11 m, 15% at 44 and 22 m) applies to the runs whose
stage moves less than 5 cm over the last 900 s: eight SWE runs (seven at
22 m, one at 11 m) still oscillate at 3 h (up to 0.2 m), and they are listed. The SWE spill limit
applies from 22 m: at 44 m the cell across the bank floods with either solver.

By hand, as the series was recorded:

```bash
# 1. Meshes (112 GeoParquet files, about 0.5 GB), inflow file, manifest and job list
FLOODA5_NO_VIS=1 julia --project=. --threads 1 test/channel_bench/make_channel_meshes.jl test/wp1_runs/chan

# 2. Runs: 3 h each, 224 jobs ("chan_<mesh>_r<res>_a<angle>_o<offset>_<swe|li>")
bash test/run_jobs.sh test/wp1_runs/chan/jobs.txt 3 4 test/wp1_runs/chan
#    (res 20 is faster on a GPU: run those lines with --backend gpu appended)

# 3. Metrics (metrics.csv) and figures
FLOODA5_NO_VIS=1 julia --project=. test/channel_bench/analyse_channel.jl test/wp1_runs/chan test/wp1_runs/chan
julia --project=. test/channel_bench/plot_channel.jl test/wp1_runs/chan
```

`--res`, `--angles` and `--offsets` on the mesh script select a subset.
Wall time per run on 16 threads of a Xeon E-2278G:
- res 19 (33 000 cells): about 35 s local-inertial;
- res 20 (130 000 cells) on an RTX 4000 Ada: 2–3 min local-inertial, 7–14 min SWE on A5, 3–5 min SWE on Cartesian.

The whole series takes several hours on that machine.

### Expected results

$`\Delta\eta`$ is the mean water-surface error in the channel against normal flow. In the
series recorded by hand, with the valley open (part of the inflow left
upstream), it behaves as follows. With the valley closed, the 5.6 m figure does
not hold for A5 at 0°: 0.31 m local-inertial, 0.95 m SWE.
- It falls from about 1.1 m at 44 m cells to $`\le 0.15`$ m at 5.6 m on both meshes.
- Cartesian is worst at 45°. A5 is worst at 0–15° and best at 60–90°.
- Neither mesh is better overall (HYDRAULICS §15.12).

The series itself is a benchmark: use it to compare schemes or meshes
against these figures. The registry cases' checks encode the robust parts
of them (above).

---

## 8. The Benchmarks on Every Mesh Family

Four registry cases (`cases/registry/mesh_families.jl`, added in 0.8.1) run
the point-spread, planar-slope, straight-channel and Carlisle benchmarks on
twelve meshes at matched mean cell area, $`\sqrt{\text{area}} \approx 22.2`$ m (A5 res 18). The
families and their geometry are described in `docs/MESHES.md`; notebook
`notebooks/06_mesh_families.ipynb` draws all of this.

| Mesh | Generator | Cells ($`\sqrt{\text{mean area}}`$) |
|---|---|---|
| `cart` | `--meshgen-cartesian --dx 22.2` | 22.2 m |
| `rotcart` | `mesh_families.py rotcart --angle 30` | 22.2 m |
| `hex` | `mesh_families.py hex` (side 13.8 m) | 22.2 m |
| `voronoi` | `mesh_families.py voronoi --jitter 0.3 --lloyd 5` (centroidal) | 22.1 m |
| `voronoi_jit` | `mesh_families.py voronoi --jitter 0.3 --lloyd 0` | 22.1 m |
| `tri_delaunay` | `mesh_families.py tri-delaunay --jitter 0.3 --lloyd 5` (the `voronoi` generators at spacing $`22.2\sqrt{2}`$ m, triangulated; centroid centres) | 21.7 m (22.2 m away from the boundary) |
| `a5` | `--meshgen-dggs --dggs a5 --dx 22.2` (res 18) | 22.2 m |
| `h3` | `--meshgen-dggs --dggs h3 --dx 22.2` (level 12) | 16.6 m (15.1 at the equator) |
| `igeo7` | `… --dggs igeo7` (level 13) | 22.9 m |
| `isea3h` | `… --dggs isea3h` (level 23) | 23.3 m |
| `healpix` | `… --dggs healpix` (level 18) | 24.9 m |
| `rhealpix` | `… --dggs rhealpix` (level 12) | 17.3 m |

The global grids' levels are discrete, so H3 and rHEALPix are about 25% finer
and HEALPix 12% coarser than the target; every job records its `cell_size_m`.
Each case generates its own meshes in `test/case_runs/<case>/`.

```bash
FLOODA5_NO_VIS=1 julia --project=. cases/run.jl run mesh_families_point_spread -P 3 -T 4   # ~5 min
FLOODA5_NO_VIS=1 julia --project=. cases/run.jl run mesh_families_planar_slope -P 3 -T 4   # ~10 min
FLOODA5_NO_VIS=1 julia --project=. cases/run.jl run mesh_families_channel -P 3 -T 4        # ~45 min
FLOODA5_NO_VIS=1 julia --project=. cases/run.jl run mesh_families_carlisle -P 3 -T 4       # ~10 h (full tier)
```

The point-spread, planar-slope and channel numbers below are the expected
values recorded with 0.8.1; the Carlisle numbers were recorded with 0.9.0
(`cases/expected/mesh_families_*.toml`). A5 and Cartesian reproduce the
`point_spread` (A5 res 18) and `channel` expected values bit for bit.

### `mesh_families_point_spread`: isotropy on a flat bed

10 m³/s for 1 h at the centre of the closed, flat 1.5 km square at (0°, 0°).
$`A_4`$ and $`A_6`$ are the four- and six-fold harmonics of the depth about the source
(0 for a circle); circularity is the hull's.

| Mesh | $`A_4`$ | $`A_6`$ | Front radius CV | Circularity |
|---|---|---|---|---|
| cart | 0.034 | 0 | 0.027 | 0.987 |
| rotcart | −0.017 | 0 | 0.012 | 0.987 |
| hex | 0 | −0.0070 | 0 | 0.996 |
| voronoi | 0.017 | −0.0003 | 0.013 | 0.993 |
| voronoi_jit | 0.012 | −0.0006 | 0.008 | 0.992 |
| a5 | −0.0015 | 0.00003 | 0.028 | 0.990 |
| h3 | 0.0001 | 0.0052 | 0.005 | 0.993 |
| igeo7 | 0.0000 | 0.0030 | 0.013 | 0.991 |
| isea3h | 0.0002 | 0.0072 | 0.010 | 0.992 |
| healpix | −0.037 | 0.0006 | 0.061 | 0.983 |
| rhealpix | 0.028 | 0.0002 | 0.016 | 0.990 |
| tri_delaunay | 0.0029 | −0.0008 | 0.006 | 0.993 |

Every mesh spreads nearly circularly ($`> 0.98`$). The bias follows the face
directions: the four-direction meshes have a four-fold term (Cartesian,
rHEALPix, and HEALPix, whose equatorial cells are near-squares turned 45°:
$`A_4 < 0`$), the hexagonal ones a weaker six-fold term, and A5, with its spread
face directions, neither. HEALPix has the least round front (CV 0.061).
Checks: mass, stored volume, circularity $`> 0.9`$ on every mesh.

### `mesh_families_planar_slope`: directional bias on a slope

`planar_slope` (0.1 m³/s on a 0.1% west→east plane at 51° N, 20 h) on every
mesh. asym is the north/south volume asymmetry, deflection the plume's
direction against east.

| Mesh | asym 5 h | asym 20 h | deflection 20 h (°) | mean flow direction (°) | cells within $`\pm 30^\circ`$ |
|---|---|---|---|---|---|
| cart | −0.00001 | −0.00001 | −0.0001 | 0.0 | 0.97 |
| rotcart | −0.081 | −0.055 | −0.65 | −1.9 | 0.94 |
| hex | −0.00001 | −0.00001 | −0.0000 | 0.0 | 0.89 |
| voronoi | −0.024 | −0.013 | 0.04 | −0.5 | 0.94 |
| voronoi_jit | 0.010 | 0.005 | 0.07 | 1.1 | 0.98 |
| a5 | −0.083 | 0.088 | 0.81 | 2.4 | 0.96 |
| h3 | −0.061 | −0.044 | −0.42 | −1.0 | 0.93 |
| igeo7 | 0.050 | 0.046 | 0.46 | −0.1 | 0.95 |
| isea3h | −0.128 | −0.087 | −0.64 | −1.0 | 0.96 |
| healpix | −0.104 | −0.270 | −3.34 | −0.8 | 0.77 |
| rhealpix | −0.133 | −0.128 | −0.78 | −0.5 | 0.99 |
| tri_delaunay | −0.056 | −0.038 | −0.36 | −0.6 | 0.96 |

The two meshes that are mirror-symmetric about the source row (Cartesian,
hexagons) are symmetric to 1e-5, as they must be (a check). The Voronoi
meshes, irregular but orthogonal, are the least biased of the rest
($`\lvert \text{asym} \rvert \le 0.024`$). The global grids sit between 0.04 and 0.13, as A5 does —
except HEALPix, whose skewed polar-region rhombi (33° non-orthogonal at
51° N, `docs/MESHES.md` §3) deflect the plume by 3.3° and give 0.27. Mean
flow directions are within 2.4° of east on every mesh (a check). The
fraction of moving cells within $`\pm 30^\circ`$ of east, which `planar_slope` checks at
$`\ge 90`$%, is recorded but not checked here: at 22 m the plume moves only 22–160
cells, and the radial flow next to the source decides it — the hexagons'
four cells at $`\pm 40^\circ`$ (two symmetric pairs) give 0.89; HEALPix's five, lopsided,
go with its bias.

### `mesh_families_channel`: orientation dependence in a one-cell channel

`channel` at 22 m (res 18, the 20 m channel about one cell wide) at 0°, 15°,
30° and 45°, no offset, SWE and local-inertial; meshes from
`make_channel_meshes.jl --families`. $`\Delta\eta`$ is the in-channel stage error against
normal flow (m); spread = $`\max - \min`$ of $`\Delta\eta`$ over the four orientations, the
mesh's orientation dependence. The table is the eleven families recorded in
0.8.1 with the valley open (`cases/expected/v0.9.9/`), when 24–71 % of the
inflow left through the upstream edge. With the valley closed (Paper 1 issue
I2), every $`\Delta\eta`$ rises by 0.1–0.4 m. A5 and HEALPix still depend least on
orientation.

| Mesh | LI $`\Delta\eta`$ at 0 / 15 / 30 / 45° | LI rms | LI spread | SWE rms | SWE spread |
|---|---|---|---|---|---|
| cart | 0.74 / 0.82 / 0.99 / 1.29 | 0.98 | 0.55 | 0.91 | 0.34 |
| rotcart | 0.93 / 0.70 / −0.09 / 0.95 | 0.76 | 1.04 | 0.80 | 0.91 |
| hex | 0.42 / 0.70 / 0.92 / 0.87 | 0.75 | 0.50 | 0.82 | 0.45 |
| voronoi | 0.72 / 0.70 / 0.81 / 1.14 | 0.86 | 0.44 | 0.89 | 0.28 |
| voronoi_jit | 0.69 / 0.55 / 0.93 / 1.07 | 0.84 | 0.53 | 0.92 | 0.30 |
| a5 | 1.06 / 1.07 / 0.97 / 1.00 | 1.03 | 0.10 | 1.06 | 0.09 |
| h3 (16.6 m) | 0.46 / 0.57 / 0.61 / 0.57 | 0.56 | 0.15 | 0.65 | 0.18 |
| igeo7 | 0.58 / 0.36 / 0.83 / 1.05 | 0.75 | 0.70 | 0.81 | 0.63 |
| isea3h | 0.68 / 0.74 / 0.63 / 0.97 | 0.77 | 0.34 | 0.83 | 0.36 |
| healpix (24.9 m) | 1.16 / 1.16 / 1.09 / 1.12 | 1.14 | 0.07 | 1.07 | 0.06 |
| rhealpix (17.3 m) | 0.28 / 0.71 / 0.93 / 1.07 | 0.80 | 0.79 | 0.78 | 0.76 |

At one cell per channel width every mesh loses conveyance ($`\Delta\eta > 0`$, the water
too high), and each loses least where its faces line up with the channel:
the rotated grid at 30°, Cartesian, rHEALPix and the hexagons at 0°. Hence
the regular meshes' large spreads (0.5–1.0 m). A5 and HEALPix are nearly
independent of orientation (0.07–0.10 m), but at about the Cartesian mean; H3
does best overall, helped by its 25% smaller cells. SWE and local-inertial
agree on all of this (both columns), so it is the meshes, not the
local-inertial scheme. Water leaves the channel in few runs: local-inertial
on Cartesian at 45° (32 m of wet floodplain per metre of reach) and on HEALPix
at 15–45° (10–12 m; SWE 3.5 m at 30–45°). Checks: mass, the jobs match the
generator's, near steady at 3 h (outflow within 15%).

### `mesh_families_carlisle`: a real event on every mesh

`carlisle_peak` (the Eden peak, 55.5 h, inflows only) on every family,
local-inertial and SGS (tables from the 5 m DEM), A5 from `carlisle_peak`
itself; Cartesian at 22.2 m (added in 0.8.2; `carlisle_peak`'s is 20 m and
local-inertial only). The planar meshes keep the cells meeting the domain
polygon (`--clip`). Every run, with `carlisle_peak`'s A5 and 20 m Cartesian
runs, is compared on its own cells with `carlisle_peak_fine`'s 5 m runs
(HYDRAULICS §15.14). Needs those two cases run first; 22 runs, about 11 h on
3 × 4 threads. Values as recorded at 0.10.0 (Ryzen 9 9950X3D). At 55.5 h, against the 5 m SWE benchmark (storage ratio, rms
water-level difference, CSI at 0.1 m); "rms vs 5 m LI" is SGS against the
5 m local-inertial run, which SGS approximates; "extrema" is the fraction of
fully wet cells that are local water-level extrema (`FA.noise_metrics`; a
checkerboard).

| Mesh ($`\sqrt{\text{mean area}}`$) | LI storage | LI rms (m) | LI CSI | SGS storage | SGS rms (m) | SGS CSI | SGS rms vs 5 m LI | SGS extrema |
|---|---|---|---|---|---|---|---|---|
| cart (22.2 m) | 0.935 | 0.274 | 0.849 | 0.740 | 0.482 | 0.884 | 0.128 | 0.008 |
| cart (20.0 m, `carlisle_peak`) | 0.946 | 0.289 | 0.853 | – | – | – | – | – |
| rotcart (22.2 m) | 0.953 | 0.291 | 0.845 | 0.748 | 0.517 | 0.818 | 0.240 | 0.020 |
| hex (22.2 m) | 0.920 | 0.265 | 0.841 | 0.786 | 0.461 | 0.873 | 0.117 | 0.004 |
| voronoi (22.2 m) | 0.929 | 0.274 | 0.840 | 0.753 | 0.534 | 0.842 | 0.197 | 0.005 |
| voronoi_jit (22.2 m) | 0.970 | 0.267 | 0.831 | 0.765 | 0.523 | 0.844 | 0.189 | 0.008 |
| a5 (22.2 m) | 0.943 | 0.254 | 0.848 | 0.735 | 0.521 | 0.813 | 0.156 | 0.005 |
| h3 (16.4 m) | 0.868 | 0.283 | 0.877 | 0.716 | 0.509 | 0.815 | 0.221 | 0.003 |
| igeo7 (22.9 m) | 0.943 | 0.269 | 0.831 | 0.718 | 0.561 | 0.799 | 0.269 | 0.005 |
| isea3h (23.2 m) | 0.915 | 0.277 | 0.833 | 0.703 | 0.545 | 0.799 | 0.229 | 0.005 |
| healpix (24.8 m) | 0.995 | 0.300 | 0.823 | 0.765 | 0.436 | 0.826 | 0.244 | 0.012 |
| rhealpix (17.3 m) | 0.939 | 0.262 | 0.874 | 0.763 | 0.499 | 0.850 | 0.183 | 0.005 |
| tri_delaunay (22.1 m) | 0.960 | 0.290 | 0.839 | 0.747 | 0.483 | 0.860 | 0.175 | 0.019 |

The values are those of 0.17.0 (SGS flow path at the face's flow level,
HYDRAULICS §15.17). Up to 0.16.x rHEALPix SGS depended on round-off: as built on
the Ryzen 9 9950X3D it checkerboarded from 9–10 h (extrema 0.319, storage 0.782,
falling on the rising limb), as built on a Xeon it was smooth (`LEGACY.md §H15.17`).

Local-inertial: on a real event the mesh family matters little at matched
cell size — storage 0.92–0.97 of the benchmark's, level rms 0.25–0.30 m, CSI
0.82–0.85 on every ~22 m mesh (the Delaunay triangles: 0.96, 0.29 m,
0.84). The finer H3 and rHEALPix meshes have the best extents (CSI 0.88); A5 the lowest level rms, by a few centimetres. All
of them are smooth (extrema $`\le 0.008`$, storage rising throughout).

SGS stores 0.70–0.79 of the benchmark's volume on every mesh, with levels
0.44–0.56 m rms from it (§15.14: it is local-inertial on the 5 m geometry),
and stays within 0.12–0.27 m rms of the 5 m local-inertial run, which it
approximates. It is smooth on every mesh (extrema $`\le 0.020`$, storage rising
throughout) since 0.9.0, when the sources moved after the flux update
(`--source-order post`, the SGS default; HYDRAULICS §15.15). Before that it
checkerboarded on most meshes, the Cartesian grid included: LEGACY.md §T8.1.
Notebook 06 §8 maps it per mesh and is the re-check after SGS changes
(`RERUN_SGS = true`). On rHEALPix it was marginal until 0.17.0 — round-off in
the bed decided whether it stayed smooth — and the check left it out
(0.10.0–0.16.x); with the flow path at the face's level every perturbed bed
tried is smooth (HYDRAULICS §15.17).

Checks: mass; volume added = the hydrographs' integral ($`< 2 \cdot 10^{-5}`$); every
family compared with the 5 m runs at the three times; local-inertial smooth on
every mesh and SGS on every mesh (storage never falls on the
rising limb, 40–55.5 h, and $`< 5`$% of the wet cells are local level extrema
at 55.5 h).

---

## 9. Published Benchmarks

### `ea_test4`: flood propagation over an extended floodplain

Test 4 of the Environment Agency's benchmark of 2D hydraulic packages
(Néelz and Pender 2013, *Benchmarking the latest generation of 2D hydraulic
modelling packages*, report SC120002, §4.5 and Appendix A.4). It asks how fast a
flood spreads over a flat floodplain after a defence fails, and what depths
and velocities it carries.

- **Domain:** a horizontal floodplain at 0 m, 1000 m west to east by 2000 m south to north,
  with closed boundaries, dry at the start. Manning's n is 0.05 everywhere. The DEM comes from the
  planar generator (`--domain-km 1 2 --slope-pct 0 --emb-height 0 --emb-width 0`,
  5 m pixels).
- **Inflow:** the report's trapezoid (Fig. A.8): 0 → 20 m³/s over the first hour,
  20 m³/s until 4 h, 0 at 5 h, linearly interpolated; 288 000 m³ in all. It
  enters along a 20 m line at the middle of the western side (y = 990–1010 m).
  Here that line is four `--inflow-point`s at the first cell centre (x = 2.5 m,
  y = 992.5–1007.5 m), Q/4 each.
- **Run:** 5 h, standard flow with the default scheme. Statistics every 20 s
  (`--stats-interval 20`, the report's output interval; `--flood-depth 0.01`)
  and frames every 30 min.
- **Meshes:** the report's 5 m Cartesian grid (80 000 cells); hexagons, centroidal Voronoi
  and Delaunay triangles at the same mean cell area; A5 at res 20
  (65 399 cells, $`\sqrt{\text{area}}`$ = 5.55 m, the nearest level).
- **Output points:** points 1–5 at x = 50, 100, 200, 300 and 400 m on the centre line
  y = 1000 m, and point 6 at (300, 1300) m (read off Fig. A.7, to about 5 m). A point's value
  is the mean over the cells whose centres lie within 0.75 cell sizes of it
  (`FA.point_cells`). On the Cartesian grid the points lie on cell edges, so that is two cells.

The report's data files (`Test4BC.csv`, `Test4Output.csv`) belong to the EA
data set, which was not used: its licence was not checked. Everything above
comes from the report's text and figures, and the check bands come from the
range of the 17 packages' curves in Figs 4.10 (water level) and 4.11
(velocity), read off the figures and widened by the reading error (about
0.01 m, 0.01 m/s and 5 min).

Results from a 16-core workstation (`run ea_test4 -P 3 -T 5`, about 7 min a run; the expected
values are recorded on the Ryzen 9 9950X3D, like the other cases).
Arrival is the first time the depth reaches 1 cm.

| Mesh | Level at 4 h, points 1 / 3 / 5 / 6 (m) | Arrival, points 1 / 3 / 5 / 6 (min) | Speed at 2 h, points 1 / 3 / 5 / 6 (m/s) |
|---|---|---|---|
| published range | 0.30–0.335 / 0.205–0.23 / 0.165–0.18 / 0.16–0.178 | ~8–10 / 25–32 / 50–63 / 55–66 | 0.28–0.52 / 0.12–0.16 / 0.08–0.105 / 0.085–0.11 |
| cart | 0.328 / 0.229 / 0.181 / 0.176 | 5.3 / 25.3 / 57.1 / 61.9 | 0.393 / 0.145 / 0.096 / 0.093 |
| hex | 0.331 / 0.230 / 0.181 / 0.176 | 5.3 / 25.3 / 57.4 / 61.4 | 0.400 / 0.147 / 0.096 / 0.093 |
| voronoi | 0.329 / 0.229 / 0.181 / 0.176 | 5.5 / 25.5 / 57.3 / 61.8 | 0.392 / 0.145 / 0.096 / 0.093 |
| tri_delaunay | 0.329 / 0.229 / 0.180 / 0.176 | 5.3 / 25.9 / 57.9 / 62.2 | 0.391 / 0.144 / 0.096 / 0.093 |
| a5 (res 20) | 0.325 / 0.228 / 0.180 / 0.176 | 6.0 / 26.5 / 58.2 / 60.9 | 0.384 / 0.144 / 0.096 / 0.093 |

- **Agreement across meshes:** the five meshes agree within 6 mm in level, 1.2 min in arrival
  and 0.016 m/s in speed. At points 3, 5 and 6 they agree more closely than the published packages do among
  themselves.
- **Against the published range:** levels and speeds lie inside it, in the upper half for levels.
- **Point 1:** arrival there is the exception. The published curves leave zero at about 8–10 min;
  FloodA5 reaches 1 cm there 4 min earlier on every mesh, and 0.1 m at about
  10 min (a 20 s run on the Cartesian grid). From 200 m on, the arrival
  times are within the published range. The report notes that the packages differ most near the
  source and puts that down to how each implements the inflow boundary
  condition (§4.5.4), whose specification it calls ambiguous (§5.1.4). The
  case records point 1's arrival but does not check it.
- **Volume:** by 5 h the flood covers the whole domain (depth ≥ 1 cm). The volume added is
  7e-5 below the hydrograph's integral, because the sources are integrated first-order in time
  (`input_error_rel`); the mass balance itself is exact.

Checks: mass; storage = 288 000 m³ (±0.5%); level at 4 h at points 1, 3, 5 and 6,
arrival at points 3, 5 and 6, and speed at 2 h at points 1, 3, 5 and 6, all within the
published range.

---

## Adding New Test Cases

Add a case to the registry: a file `cases/registry/<name>.jl` that calls
`register!(Case(...))` (see `cases/registry/point_spread.jl`, and the
`Case`, `Prep`, `Job`, `Check` docstrings in `cases/FloodA5Cases.jl`).

1. **Inputs**: tracked source files (AOI, DEM, boundary conditions) go in
   `test/<domain>/`; everything derived (resampled DEMs, meshes, hydrographs)
   is a `Prep` step writing into `{case}`, never shared with another case.
2. **Runs**: one `Job` per run, with every flag that matters explicit,
   including `--flow-model` (the default changed from sgs to standard in
   0.5.0) and any scheme choice, so
   that a change of defaults cannot silently change the case.
3. **Metrics**: computed with the analysis module (`FA`); add new metrics to
   `analysis/` as pure functions, not to the case file.
4. **Checks**: the behaviour the case exists to show, as physical checks
   with stated reasons; mass conservation (`mass_balance_rel`, from the
   run's summary). A check of correct behaviour that the model is known to
   fail is marked `xfail = "reason"`; never use it to hide an unexplained
   failure.
5. **Expected values**: `cases/run.jl baseline <name>` once the checks pass
   on runs you trust; commit the TOML.
6. **Documentation**: a section here (purpose, domain, what to expect,
   cost), and the `title`/`description`/`doc` fields of the case.

Helpers in a registry file share one module: prefix them with the case's
abbreviation. A `smoke` case runs in CI (`test/test_cases.jl`), so it must
take seconds and need no Python.
