# FloodA5 — Hydraulics Reference

This document describes the hydraulic formulations of FloodA5 **as of version
0.9.8**: the equations each flow model solves, how they are discretised on a
polygon mesh, the options that control them and their defaults, and the
evidence behind those defaults. It is written for modellers choosing and
configuring a solver, for researchers reading the method, and for developers
extending it. The code is in `FloodModel.jl` (`step_standard!`, `step_sgs!`,
`scheme_options`), `surfacewater/flow2d.jl` (flux kernels, time step,
limiters), `surfacewater/kernels.jl` (the face-flux kernels as run),
`surfacewater/swe_reference.jl` (SWE) and `mesh/A5Grid.jl` (SGS tables).

Earlier formulations are summarised in one line each in the
[History](#history-of-the-formulations) table, and the development record
that justified each change is indexed in §15. Their full text is in
`LEGACY.md` (sections H…).

---

## Overview: the current formulation in each class

FloodA5 has three flow models (`--flow-model`). All three run on any polygon
mesh that satisfies the mesh contract (`docs/MESHES.md`; §14), on the CPU or
a GPU (`--backend cpu|gpu|ka-cpu`), and share the sources, boundary
conditions, Manning friction (uniform `--manning-n`, default 0.03, or a
raster, `--friction`; per cell and per face §11.5) and output.

| | **standard** (default) | **sgs** (opt-in) | **swe** |
|---|---|---|---|
| Equations | Local-inertial (Bates et al. 2010): momentum without advection, semi-implicit friction | Local-inertial, in discharge–area (R–A) form on sub-grid tables; advection opt-in (`--sgs-momentum advection`, §9.8) | Full 2-D shallow-water equations, advection included |
| Bed | One elevation per cell (mean of the DEM over the cell) | Each cell's volume–level table and one conveyance table per face, from the DEM | One elevation per cell |
| Face gradient | Diamond face-normal derivative; two-point next to dry cells (§7) | Two-point (§9.2) | WLSQ-reconstructed states, MUSCL (§10) |
| Friction | Manning, vector $`\lvert q \rvert`$ (§7.4) | Manning, vector $`\lvert Q \rvert`$, 2-D conveyance $`K = \sum h^{5/3}`$ (§9.2) | Manning, semi-implicit, cell vector |
| Limiters | Froude cap; positivity per donor cell, also at open boundaries (§6) | Critical-flow limit per face; positivity, also at open boundaries (§9.2, §9.4) | Hydrostatic reconstruction, Barth–Jespersen limiter (§10) |
| Damping | $`\eta`$ filter $`C_s = 0.05`$; no Q-centring (§8) | None | Riemann solver (HLLC); optional eddy viscosity |
| Time step | Local CFL, Courant 0.7 (§5) | Local CFL with a face-area limit, Courant 0.5 (§9.4) | $`\sum`$ of face wave speeds, Courant 0.7, sub-stepping (§10) |
| Sources | Before the fluxes (`pre`) | After the flux update (`post`) | Before (`pre` only) |
| Use it for | General flood inundation: fast, $`\Delta t`$-consistent, close to SWE where inertia and advection are weak | Meshes much coarser than the DEM: channels, notches and walls narrower than a cell, partial wetting | Dam breaks, rapidly varying or supercritical flow, flow around obstacles; the reference for the other two |
| Cost | 1 (reference) | More steps than standard (Courant 0.5, face-area limit, §9.4) | About 5–10× the time steps of standard (§10.4) |

**Choosing.** Use `standard` unless there is a reason not to. Use `swe` where
inertia and advection matter, or as the reference against which to check a
standard run. Use `sgs` where the mesh is much coarser than the DEM and
sub-cell features decide where water goes; its geometry is exact, but with
local-inertial hydraulics it does not lose the head that full shallow-water
flow loses at constrictions (§9.7), so at the Carlisle peak it stores about
0.74 of the 5 m SWE benchmark. `--sgs-momentum advection` (opt-in)
adds the convective terms (§9.8).

### The defaults under `--scheme recommended`

`--scheme recommended` is the default (since 0.3.0). Every option below that
is not given on the command line takes the value of the scheme
(`scheme_options` and `scheme_boundary_limiter` in `FloodModel.jl`);
explicit flags always win. `--scheme v0.2` reproduces the 0.2.x defaults and
`--scheme legacy` the original (0.1.0) scheme (History).

| Option | standard | sgs | swe |
|---|---|---|---|
| `--gradient-correction` | on | off | — |
| `--face-flux-method` | `diamond-wetdry` | (does not apply) | — |
| `--friction-model` | `vector` | `vector` | — (always the cell vector) |
| `--limiter` | `positivity` | `positivity` | — |
| `--boundary-limiter` | `positivity` | `positivity` | — |
| `--cfl-mode` | `local` | `local` | — (own rule) |
| `--courant` | 0.7 | 0.5 | 0.7 |
| `--momentum-model` | `edge` | `edge` | — |
| `--q-centre-theta` | 1 (no Q-centring) | 1 | — |
| `--eta-filter` | 0.05 | 0 (does not apply) | — |
| `--momentum-damping` | 0 (off) | — | — |
| `--open-boundary` | `normal` | `normal` | — (own transmissive boundary) |
| `--source-order` | `mid` | `mid` | `mid` |
| `--dt-max` | 60 s | 60 s | 60 s |
| `--dt-source` | `on` | `on` | `on` |
| SGS only | — | `--sgs-conveyance 2d`, `--sgs-path face`, `--sgs-critical on`, `--sgs-momentum none`; at mesh generation `--sgs-connectivity on`, `--sgs-sampling bilinear`, `--sgs-samples 1600`, `--sgs-bins 100` | — |
| SWE only | — | — | `--swe-order 2`, `--swe-viscosity 0` |

The scheme options do not apply to `--flow-model swe` (`scheme_options`
returns the legacy values, none of which it reads). The SGS Courant number
0.5 is chosen by the flow model, not by the scheme.

### Contents

- Standard flow: §1 Equations and face flux · §2 Sign convention · §3 Wet
  and dry · §4 Face bed (sill) · §5 Time step · §6 Limiters · §7 Directional
  consistency: face gradient, momentum, friction · §8 Damping: $`\eta`$ filter,
  Q-centring, momentum damping
- §9 SGS (sub-grid sampling; §9.8 momentum)
- §10 SWE (full shallow-water equations)
- Shared: §11 Boundaries, sources and mass balance (§11.5 bed roughness) · §12 Velocity output ·
  §13 References · §14 Mesh generality
- History of the formulations · §15 Development record (index)

---

## 1. Standard Flow: Equations and Face Flux

**Equations.** The local-inertial approximation of the 2-D shallow-water
equations (Bates, Horritt & Fewtrell 2010): continuity, and a momentum
equation for the unit discharge $`q`$ (m²/s) that keeps the local acceleration,
the water-surface slope and bed friction but drops advection,

```math
\begin{aligned}
\frac{\partial h}{\partial t} + \nabla \cdot \mathbf{q} &= \text{sources} \\
\frac{\partial \mathbf{q}}{\partial t} + g h \nabla\eta + g n^2 \lvert \mathbf{q} \rvert \mathbf{q} / h^{7/3} &= 0
\end{aligned}
```

with $`\eta = z + h`$ the water level, $`z`$ the bed, $`n`$ Manning's coefficient.

**Discretisation.** Finite volumes on the mesh's cells, with the discharge on
the faces (a staggered arrangement, as in LISFLOOD-FP). The state is the
volume $`V_i`$ of each cell and one stored unit discharge $`q_f`$ per face. A cell's
level is $`\eta_i = z_i + V_i/A_i`$, with $`A_i`$ its area and $`z_i`$ its elevation: the
mean of the DEM over the cell (`--dem-method mean`, 256 Halton points
interpolated bilinearly between pixel centres, since 0.8.0), or, on a
Cartesian mesh aligned with the raster, the pixel or block value.

Each face $`f`$ joins cells $`i`$ and $`j`$ (stored once, with $`i < j`$). Its geometry
(`EdgeList`, built once from the polygons): the width $`w_f`$ (length of the
shared side), the centre-to-centre distance $`L_f`$, the unit normal $`\hat{\mathbf{n}}_f`$ of the
shared side oriented from $`i`$ towards $`j`$, and $`c_f = \cos\theta_f = \hat{\mathbf{d}} \cdot \hat{\mathbf{n}}_f`$, the cosine
of the angle between the normal and the centre-to-centre direction $`\hat{\mathbf{d}}`$ (1 on
an orthogonal mesh). Every quantity is computed in a local metric
(equirectangular) frame, so the same code serves planar and spherical meshes.

**Face flux.** Each step, the new face discharge is (Bates et al. 2010, eq. 9,
with the corrections of §6–§8)

```math
\begin{aligned}
q_f &\leftarrow \frac{q^*_f - g h_f \Delta t \, D_f / L_f}{1 + g h_f \Delta t \, n_f^2 \lvert q \rvert_f / h_f^{10/3}} \\
Q_f &= q_f \cdot w_f
\end{aligned}
```

- $`h_f = \max(\eta_i, \eta_j) - z_f`$, the flow depth over the face bed $`z_f`$ (§4);
  the friction term $`g h_f \Delta t \, n^2 \lvert q \rvert / h_f^{10/3}`$ is $`g \Delta t \, n^2 \lvert q \rvert / h_f^{7/3}`$.
- $`D_f`$, the **driving head**, is $`L_f`$ times the face-normal water-surface
  slope, $`-L_f \, \partial\eta/\partial n`$, positive when cell $`i`$ is higher. It comes from the
  diamond face-normal derivative or, next to dry cells, from the two-point
  form $`c_f (\eta_i - \eta_j)`$ (§7).
- $`q^*_f`$ is the **momentum term**: the face's own discharge stored at the end
  of the previous step, after limiting (§6; `--momentum-model edge`, no
  Q-centring, §8).
- $`\lvert q \rvert_f`$ is the **friction magnitude**: $`\sqrt{(q^*_f)^2 + q_t^2}`$, with $`q_t`$ the
  face-tangential discharge from the reconstructed cell vectors (vector
  friction, §7.4).
- $`n_f = 2/(1/n_i + 1/n_j)`$, the harmonic mean of the two cells' Manning
  coefficients (§11.5; before 0.12.0 the smaller of the two, `--friction-face legacy`).
- Friction is semi-implicit ($`\lvert q \rvert`$ from the previous step), so the friction term
  only ever brakes the flow. The exponent 10/3 is a floating-point literal.

The volume change of the step is $`\Delta V_i = +Q_f \Delta t`$ and $`\Delta V_j = -Q_f \Delta t`$ (§2),
after the limiters (§6). The step then applies the open-boundary outflow
(§11.2) and the $`\eta`$ filter (§8.1), and rebuilds the cell discharge vectors used
by vector friction (§7.3).

**Order of a step** (`step_standard!`; the run loop adds the sources before
it, §11.3): water levels and their WLSQ gradients → diamond vertex values
(§7.2) → face fluxes, Froude cap (Phase A, one kernel per face) → positivity
scaling (§6.2) → volume update (a per-cell gather) → open-boundary outflow
(§11.2) → $`\eta`$ filter (§8.1) → cell discharge vectors (§7.3). The face loop
visits only faces that can change in the step (wet, or next to a wet cell),
which is bit-identical to visiting all of them.

**Reduction to Bates et al. (2010).** On an orthogonal square grid the
diamond stencil is the two-point one (its vertex coefficients are 0), and
`--scheme legacy --q-centre-theta 1 --limiter positivity` is Bates et al.
(2010) eq. 9 with the Froude cap and the 1 mm face-depth threshold:
two-point driving head, component friction, the face's own stored
discharge; positivity scaling acts only on a cell that would go negative,
where eq. 9 says nothing. A stand-alone implementation of that equation
(`test/bates2010_reference.jl`) and FloodA5 agree to 7e-15 m in depth and
2e-14 m²/s in discharge over 500 steps of a wet 38 × 38 problem at a fixed
$`\Delta t`$ (`test/test_reduction_bates.jl`). Without `--limiter positivity` the
legacy per-face donor caps (at most $`V/(2N)`$ of a cell per face and step) stay
in, and they bind once $`u \Delta t / \Delta x > 1/(2N)`$ (1/8 on squares): at Courant 0.7 a 1 m/s
planar front then lags by 1–6 cells (`test/test_planar_front.jl`). Two
differences remain outside these tests: `--cfl-mode legacy` takes the
99th-percentile depth, not the maximum of Bates et al.'s eq. 12; and with
$`\theta < 1`$ the friction term uses the centred discharge (§8.2).

**Evidence for the standard-flow defaults** (full records in §15 and
`LEGACY.md`):
- *Directional consistency.* In a frozen-coefficient uniform-flow test on A5
  (res 16 and 18) the diamond gradient with vector friction and no
  Q-centring gives 0.00° deflection and exactly Manning's conveyance (ratio
  1.000); the 0.1.0 scheme gives 15–20° and 1.7–2.0 (§15.1). On the A5
  planar slope the north/south volume asymmetry falls from +0.866 (0.1.0
  scheme) to +0.088 at res 16 and 18 (TEST_CASES §2b). It does not decrease
  with refinement (+0.131 at res 20) and depends on where the source falls in
  the cell pattern (+0.09 to +0.25 at res 18). The steady operator is
  isotropic on these meshes, so the residual comes from the transient spread
  of a thin plume on a mesh without north/south mirror symmetry; Cartesian
  and `hex` are symmetric to $`10^{-5}`$. (The +0.050 of §15.1 was one source
  position on an earlier mesh with the 0.2.0 scheme.) On
  eleven mesh families every point spread is circular to > 0.98 (case
  `mesh_families_point_spread`, TEST_CASES §8).
- *Planar front.* The wave of Hunter et al. (2005) over a flat plane (Bates
  et al. 2010, Test 1: u = 1 m/s, n = 0.03), at 0°, 22.5° and 45° on
  Cartesian, hex, A5, Delaunay-triangle and jittered-Voronoi meshes of
  ~40 m, the analytic solution held on a frame three cells deep
  (`test/planar_front_lib.jl`, `FA.front_metrics`): mean depth error
  0.7–1.4 cm against depths to 1.6 m, the 1 cm contour 0.7–1.6 cells ahead
  of the analytic front (the modelled tip spreads over a cell), its normal
  within 1° of the direction of travel. The analytic solution neglects the
  local acceleration, so it is a close approximation, not a limit, of the
  local-inertial equations. The 0.1.0 scheme lags by 1–6 cells at Courant
  0.7: its donor caps (above).
- *$`\Delta t`$-consistency.* Without Q-centring and the per-step limits, Carlisle
  storage at 6 h agrees to 0.1% between Courant 0.7 and 0.35 (A5: 3.382 /
  3.382 / 3.386 Mm³ at 0.7 / 0.5 / 0.35), against +9.6% for the 0.2.x scheme
  (§15.7); the $`\eta`$ filter keeps that (3.381 / 3.385 / 3.386 Mm³) and removes
  the growing grid modes (§15.8).
- *Against the full shallow-water reference* (same mesh and bed, Carlisle
  6 h): 0.99× the reference's storage on a 20 m Cartesian grid (2.297
  against 2.331 Mm³) and 1.25× on A5 res 18 (3.363 against 2.690); the
  0.2.x scheme 1.62× and 1.80×. On Cartesian grids of 40 / 20 / 10 m it
  stores 3.265 / 2.297 / 2.035 Mm³ against the reference's 3.154 / 2.331 /
  2.107 — within 4% and converging with it; the 0.2.x scheme does not
  converge (§15.11; A5 values before the 0.8.0 DEM fix, which moved them by
  about −0.1%, §15.14). At the Carlisle peak, 22 m local-inertial stores
  0.94 of the 5 m SWE benchmark, levels −0.18 m (rms 0.25 m), CSI 0.85
  (`carlisle_peak_fine`, §15.14).
- *Channels.* In the straight-channel series at 5.6 m cells on A5 the
  in-channel stage error is 0.06 m rms, against SWE's 0.15 m (§15.12).
  That was measured with the valley open, when about half of the inflow left
  through the upstream edge (Paper 1 issue I2). With the valley closed, the
  error at 0° is 0.31 m local-inertial and 0.95 m SWE; the closed-valley
  series will replace these figures.
- *Trade-off.* Without Q-centring, deep channels keep more grid-scale velocity
  noise (dv_rms 0.65 m/s on A5 Carlisle against 0.24 m/s for the 0.2.x
  scheme), with an equally smooth water surface; `--momentum-damping 0.05`
  removes most of it (0.30 m/s) for 6–10% more storage (§15.11, §8.3). Point
  values in deep channels are reproducible between runs that differ only in
  round-off (cell order, a 10⁻¹⁰ perturbation) to a few centimetres (twin
  rms 2.8 cm on A5 Carlisle, §15.8; §15.5): compare runs through integral or
  smoothed quantities, or with `--cell-order file`.

---

## 2. Sign Convention

`EdgeList` stores each face once with `cell_i < cell_j` (lower index first).
`flux > 0` means flow from `cell_j` to `cell_i`.

When `WSE_i > WSE_j` ($`i`$ is higher):
```
dWSE > 0 → numerator decreases → q_new < 0 → Q < 0
dV[ci] += Q·dt   (negative — ci loses volume)   OK
dV[cj] -= Q·dt   (positive — cj gains volume)   OK
```

| Condition | dWSE | $`Q`$ | dV[ci] | dV[cj] |
|---|---|---|---|---|
| $`\text{WSE}_i > \text{WSE}_j`$ (flow $`i \to j`$) | + | − | loses | gains |
| $`\text{WSE}_j > \text{WSE}_i`$ (flow $`j \to i`$) | − | + | gains | loses |
| $`\text{WSE}_i = \text{WSE}_j`$ (equilibrium) | 0 | ~0 | none | none |

The face normal $`\hat{\mathbf{n}}_f`$ points from $`i`$ to $`j`$, so a cell vector $`\mathbf{q}`$ satisfies
$`\mathbf{q} \cdot \hat{\mathbf{n}}_f = -q_f`$ (the convention of the cell-vector reconstruction, §7.3).
The SGS kernel (volumetric $`Q`$) and the open-boundary kernels use the same
convention. **On A5 the index order is not geometric**: two faces with the
same physical flow can store discharges of opposite sign, so stored face
discharges of different faces must never be combined without orientation
signs (this is what broke Q-centring on A5, §8.2).

---

## 3. Wet and Dry

```julia
h_flow = max(WSE_i, WSE_j) - z_sill
h_flow <= HFLOW_THRESHOLD && return 0.0   # HFLOW_THRESHOLD = 0.001 m
h_flow = max(h_flow, 1e-6)                # underflow guard
```

- A face whose flow depth $`h_f`$ is at most `HFLOW_THRESHOLD` = 0.001 m (the
  LISFLOOD-FP `DepthThresh` convention) carries no flow, and its stored
  discharge is set to zero, so a near-dry face does not carry stale momentum.
- The 1 µm floor stops $`h^{10/3}`$ underflowing to an infinite denominator.
- A cell takes part in the time step when its depth exceeds 10⁻⁴ m (§5); its
  velocity is output when its depth is at least 0.01 m (§12).
- The diamond gradient is used only where every cell of the face's vertex
  stencils is wet (depth > 0.001 m); elsewhere the two-point form (§7.2).
- The $`\eta`$ filter ramps a neighbour into its fit over the first 5 cm of face
  depth (§8.1).
- SGS and SWE have their own dry rules (§9.2, §10.1).

---

## 4. Face Bed (Sill) Elevation

**Standard flow:** `z_sill = max(elev_i, elev_j)`, the higher of the two cell
elevations: water cannot cross into a lower cell until the sending cell's level
exceeds the higher bed (the Bates et al. 2010 convention). The open-boundary
side of a cell takes the cell's own elevation.

**SGS:** `z_sill` is the sill of the face's table (`sgs_edge_sills`): the
lowest point of the DEM profile along the shared side that is connected,
below the water, to the main basins of both cells (§9.1, §9.3). This is what
lets SGS see a channel, notch or ditch narrower than a cell, which a
cell-mean elevation cannot, and a wall narrower than a cell.

**SWE:** the face bed of the hydrostatic reconstruction, $`z_f = \max(z_{iL}, z_{jR})`$
from the reconstructed states (§10.1); an edge sill above both cell beds also
bounds it.

---

## 5. Time Step

The run loop takes, each step,

```math
\Delta t = \min\left( \frac{\text{courant}}{\max_i \text{rate}_i},\ \texttt{--dt-max},\ \text{time left} \right)
```

(`_cfl_dt`, `--cfl-mode local`, the default since 0.2.0). For standard flow
the rate of a wet cell (depth $`h_i > 10^{-4}`$ m) is

```math
\text{rate}_i = \sqrt{g h_i} / \ell_i, \qquad \ell_i = 4 A_i / P_i
```

$`\ell_i`$ is the hydraulic diameter of the cell ($`A_i`$ its area, $`P_i`$ its perimeter
including domain-edge sides): it equals $`\Delta x`$ on a square cell, so the Courant
number keeps its LISFLOOD-FP meaning. The default Courant number is **0.7**
(the LISFLOOD-FP / CAESAR value), **0.5 for SGS** (§9.4). If every cell is
dry the step is 60 s, capped by `--dt-max` (default 60 s). There is no
lower bound on the step (`--dt-floor none`, the default from 0.25.0). Before
0.25.0 a 0.1 s floor (shrunk in proportion on meshes whose smallest ℓ is
under 1 m; `--dt-floor legacy` keeps it) applied to standard flow and SGS,
not to SWE, which keeps its own step and sub-steps (§10.3). The floor overrides the CFL step
wherever $`\sqrt{g h}\cdot 0.1\ \text{s} > \text{courant}\cdot\min(\ell, 1\ \text{m})`$: on cells of
1 m or less, in water deeper than about 5 m at Courant 0.7 (on 2 m cells
20 m, on 5 m cells 125 m). There the step runs above the stability limit
below, and deep water breaks into a checkerboard (the 1 m Carlisle mesh,
§15.18). The run warns the first time the floor overrides the CFL step,
with the Courant number it implies, and counts such steps at the end.

**Sources (`--dt-source on`, the default from 0.28.0).** The step is chosen
from the state at its start, before the step's sources are added, and a dry
cell sets no limit. On a dry domain the step would be `--dt-max` long: at the
default 60 s an inflow of 100 m³/s puts 6000 m³ into one cell before any face
has seen it (15 m of water on a 20 m cell), and the step that routes it runs
at a Courant number of tens. The first dose on dry ground is therefore
bounded by what it adds. A source adding depth at the rate $`\rho`$ leaves
$`h = \rho \, \Delta t`$ in a dry cell; the CFL step of that film,
$`\Delta t \le C \ell / \sqrt{g h}`$, holds for the step that made it when

```math
\Delta t^3 \le \frac{C^2 \ell_i^2}{g \, \rho_i}, \qquad \rho_i = \frac{Q_i}{A_i} + r
```

with $`Q_i`$ the sum of the point sources in cell $`i`$ (inflows, injections, rain
points, `.bci` edge inflows; each at the rate the step applies), $`A_i`$ its
plan area, $`r`$ the rain rate and $`C`$ the Courant number. For a point source
alone this is $`\Delta t^3 \le C^2 \ell^2 A / (g Q)`$: 4.3 s for 100 m³/s on a 20 m cell,
0.08 s on a 1 m cell. $`\ell`$ is the length of the model's own rule: $`4A/P`$
for standard flow and SGS, $`A/P`$ for SWE (§10.3).

`on` applies this bound to a source whose cell and its face neighbours are
all dry for the time-step rule (mean depth $`V/A`$ of 0.1 mm or less; SWE:
its own $`10^{-6}`$ m), and to rain — its largest rate over the step, the
smallest $`\ell`$ of the cells it falls on: 12 s for 100 mm/h on 1 m cells,
longer than 60 s on 20 m cells — while one of the cells it falls on is dry.
Where there is water around a source the CFL step is left alone, so a wet
domain's step is the step without the bound. The source's own cell cannot
tell the two apart: with sources entering before the fluxes, the cell of a
strong point source is emptied by the step that fills it (the dose stands
metres above the cells around, and the positivity limit shares it out among
them), so it is dry at the start of nearly every step of an event — 300 m³/s
into one 5 m cell in 3 m of water (`channel_constriction`): a dose of 7.7 m
per CFL step of 0.65 s. Its neighbours hold the dose after the step, the CFL
step sees them, and each step is sized by the dose before it: on a dry
start the first step is the bound, the second twice it (a quarter of the
dose in each of four neighbours), and the step settles where the water
around the cell puts it. A film just above 0.1 mm around the cell counts as
water (the CFL step's alone, as before 0.28.0).

`strict` bounds every source cell by the dose on top of the depth $`h_0`$ it
holds,

```math
g \, \Delta t^2 \, (h_0 + \rho \, \Delta t) \le C^2 \ell^2
```

(the bound above for $`h_0 = 0`$; never longer than it, nor than the cell's own
CFL step), so that no dose takes its cell above the Courant number. With
the cell emptied every step this is the dry-cell bound in every step: 0.47 s
against 0.65 s in that channel, all through the event, wherever a point
inflow enters a small cell.

The depths are read from the volume at the start of the step
(`boundaryinputs/source_dt.jl`): on a device a few values per source are
gathered, so a CPU run and a Float64 device run take the same steps, and
nothing of the bound is kept in a checkpoint. For SGS $`A_i`$ is the plan
area: water in a sub-grid channel stands deeper than $`V/A`$, which its
time-step rule sees (its sources enter after the fluxes, §9.6, so its
source cell keeps the dose until the next step). The log's last lines say
how many steps the bound set. `--dt-source off` gives the step before
0.28.0.

Why it is stable: the local-inertial step is a forward–backward integration
of the wave equation. For a mode with free-surface operator eigenvalue $`\lambda`$ and
$`\kappa = g h \Delta t^2 \lambda`$, every mode is neutral ($`\lvert\mu\rvert = 1`$) up to $`\kappa = 4`$; on a square grid
the stiffest mode, the $`2\Delta x`$ checkerboard, reaches $`\kappa = 4`$ at Courant
$`1/\sqrt{2} = 0.707`$, so 0.7 sits at 98% of the limit; A5's cell graph has no
checkerboard and its limit is higher (0.85–0.88) (§15.4, §15.8). The scheme
itself has no numerical dissipation; friction and the $`\eta`$ filter (§8.1)
provide it. With the default $`\eta`$ filter (0.05) the limit of the whole step on
squares is between 0.85 and 0.9 for a lake at rest (`test/diag_step_spectrum.jl
--mesh cart`: largest $`\lvert\mu\rvert`$ 1.000 at 0.85, 1.149 at 0.9, 1.94 at 1.0; without
the filter 3.46 at 0.85).

`--cfl-mode legacy` (the 0.1.0 rule, $`\sqrt{\text{smallest cell area}}`$ with the
99th-percentile wet depth) remains selectable (`LEGACY.md §H5`). On triangles it
is unstable at the default Courant number: $`\sqrt{A}`$ is 1.14 (equilateral) to 1.21 (right) times a triangle's
hydraulic diameter, so round-off grows until a lake at rest moves by 0.7–0.9 m
within 200 steps (it holds at Courant 0.3; `test/test_conservation_families.jl`).

---

## 6. Limiters (Standard Flow)

Three limits act on the face fluxes under `--scheme recommended`.

### 6.1 Froude cap

After the face flux is computed its magnitude is capped at
$`q_{\max} = 0.8 \, h_f \sqrt{g h_f}`$ (`FROUDE_LIMIT` = 0.8). With vector friction the cap
acts on the discharge vector: $`q_f`$ is scaled by $`\min(1, q_{\max}/\lvert q \rvert)`$ with
$`\lvert q \rvert = \sqrt{q_f^2 + q_t^2}`$, so it is isotropic. The cap is part of every scheme. It
binds on about a third of shallow (< 0.3 m) faces in a Carlisle run whatever
$`\Delta t`$ is (§15.7): it is what keeps the local-inertial scheme, which has no
advection, out of supercritical flow.

### 6.2 Positivity scaling (`--limiter positivity`)

After all face fluxes are computed, every outflow of a cell is scaled by one
factor,

```math
s_i = \min\left(1,\ \frac{V_i}{\Sigma_{\text{outflows}(i)} \cdot \Delta t}\right)
```

so that no cell loses more than it holds (`_positivity_scale!`). The scaled
volume is applied to both cells of the face, so it is exactly
mass-conservative; all of a cell's outflows are scaled together, so it is
isotropic; and it does not depend on the face count or face width, so it is
mesh-general. It binds only where a cell would otherwise empty (wet/dry fronts,
thin films). It replaced the per-edge volume limiter and donor cap of the
0.1.0 scheme, which bound per face and per step and so made results depend on
$`\Delta t`$ (`LEGACY.md §H6`, §H11, §H15.7).

### 6.3 Consistent stored momentum

The discharge stored for the next step ($`q^*_f`$, §1) is the one actually
transferred: after the Froude cap and after positivity scaling (the scaled
faces' stored discharges are scaled by the same factor). Storing the raw
discharge instead let stored momentum and transferred volume drift apart,
which drove the original checkerboard (`LEGACY.md §H6`, "Fix C").

### 6.4 Open boundaries (`--boundary-limiter positivity`)

An open-boundary outflow (§11.2) is limited only by what the boundary cell
holds after the interior update: $`\Delta V \le V_i`$. The 0.1.0 boundary limits (the
per-edge volume limiter and a per-step donor cap, `--boundary-limiter
legacy`) bound hardest at the outflow of a deep channel and were both a noise
source and a $`\Delta t`$-dependence (§15.7).

`--limiter legacy` (Froude cap, per-edge volume limiter $`h_{\text{donor}} \, w / (N \Delta t)`$, and
donor cap $`V/(2N)`$ per face per step) and `--limiter hybrid` (the 0.2.x
default: volume limiter with positivity in place of the donor cap) remain
selectable; see History.

---

## 7. Directional Consistency: Face Gradient, Momentum and Friction

On a non-orthogonal mesh (A5, HEALPix near the poles, Voronoi meshes) a face's
normal $`\hat{\mathbf{n}}_f`$ is not parallel to the line joining the two cell centres; on A5
the angle $`\theta`$ has mean ≈ 23° and maximum ≈ 38°. A flux driven by the
centre-to-centre difference $`(\eta_i - \eta_j)/L`$ then has the wrong direction, and a
friction term that sees only the face-normal discharge makes the conductance
of a face depend on its orientation — on any mesh, Cartesian included. Both
produce a directional bias that refinement does not remove. The standard
solver removes both: a consistent face-normal gradient (§7.1–§7.2) and vector
friction (§7.4), with the momentum kept on the faces (§7.3).

### 7.1 Cell gradients by weighted least squares

Once per step the water-surface gradient of every cell is reconstructed by
weighted least squares over its neighbours (`_compute_wse_gradients!`),

```math
\text{minimise} \sum_k w_k \left[(\eta_k - \eta_i) - \nabla\eta_i \cdot (\mathbf{x}_k - \mathbf{x}_i)\right]^2, \qquad w_k = 1/\lvert \mathbf{x}_k - \mathbf{x}_i \rvert^2
```

with a projection matrix precomputed per cell (`wlsq_weights`); a cell with
fewer than two neighbours gets a zero gradient. The face-averaged gradient
$`\nabla\eta_f = \tfrac{1}{2}(\nabla\eta_i + \nabla\eta_j)`$ gives the skewness-corrected driving head

```math
D_f = c_f (\eta_i - \eta_j) - \alpha L_f \, (\nabla\eta_f \cdot \hat{\mathbf{V}}_f), \qquad \hat{\mathbf{V}}_f = \hat{\mathbf{n}}_f - c_f \, \hat{\mathbf{d}}
```

($`\hat{\mathbf{V}}_f`$ is the tangential remainder of the face normal, $`\lvert \hat{\mathbf{V}}_f \rvert = \sin\theta_f`$;
$`\alpha`$ = `--gradient-correction-alpha`, default 1). On an orthogonal face $`\hat{\mathbf{V}} = 0`$
and $`c = 1`$, and $`D_f`$ is the plain difference $`\eta_i - \eta_j`$. This is
`--face-flux-method legacy`. In the default scheme it is used only as the
diamond method's fallback on a face whose vertex values are undefined; it is
also the form SGS uses when `--gradient-correction on` is set there (§9.5).
On A5 at $`\alpha = 1`$ it can overshoot into a mirrored bias under sustained ponding
(`LEGACY.md §H7.1`).

### 7.2 Diamond face-normal derivative (`--face-flux-method diamond-wetdry`, default)

The default builds the face-normal derivative of each face directly from the
"diamond" formed by the two cell centres and the face's two end vertices
(`mesh/DiamondFlux.jl`; after Weller 2014):

1. *Vertex values.* The level at each mesh vertex is a fixed, precomputed
   least-squares combination of the levels of the cells around it (three or
   four on A5), exact for linear fields where the stencil has at least three
   cells; a two-cell fallback (distance-weighted) is confined to vertices on
   the domain edge.
2. *Diamond gradient.* The Green–Gauss gradient over the four-point diamond,
   exact for a linear field on any non-degenerate quadrilateral; its
   component along $`\hat{\mathbf{n}}_f`$ gives $`D_f = -L_f \, \partial\eta/\partial n`$. With an exact gradient this
   is algebraically identical to §7.1's formula; the diamond differs only in
   supplying a more accurate gradient on non-orthogonal faces.
3. *Wet/dry fallback* (the `-wetdry` part). A dry cell's "level" is its bed,
   so a vertex stencil that includes dry higher ground (a bank, a hillslope
   under rain) would give a wet face a spurious gradient. Where any cell of
   either vertex stencil has depth ≤ 0.001 m, or the face has no valid
   diamond, the face uses the two-point form $`D_f = c_f (\eta_i - \eta_j)`$.

Selected with `--gradient-correction on --face-flux-method diamond-wetdry`
(both defaults for standard flow). `diamond` (no wet/dry fallback) and
`legacy` (§7.1) remain options; `--gradient-correction off` gives the
uncorrected 0.1.0 kernel, $`(\eta_i - \eta_j)/(L \cos\theta)`$.

*Exactness on every mesh family* (`test/test_face_gradient_families.jl`, CI).
This test sets a linear water surface on ~40 m meshes of 14 families: the 12
families plus `tri-right` and `tri-equi`, over 1.5 km at the equator. It
compares each face-normal derivative with the exact value at the face
midpoint, on interior faces:
- **Diamond:** exact to round-off on every family (relative error
  4e-14 – 1e-10), with no fallback vertex inside the domain.
- **§7.1's WLSQ form:** exact to 3e-9 – 1e-8. That is the consistency of the
  solver's local frames (the haversine $`L_f`$ against the equirectangular
  projections), $`O((\text{domain}/R)^2)`$, not a fault of the gradient.
- **Two-point form:** exact only on orthogonal meshes. Otherwise its error is
  $`-\nabla\eta \cdot \hat{\mathbf{V}}_f`$, up to $`\lvert \nabla\eta \rvert \sin\theta_f`$: 8–16% of the
  gradient on the DGGS hexagon meshes and HEALPix, 41–46% on A5, jittered
  Voronoi and triangles with centroid centres.

On a quadratic surface at 80, 40 and 20 m, measured as the face-width-weighted
rms on A5, jittered Voronoi and Delaunay triangles:
- the diamond and WLSQ forms converge at first order;
- the two-point form does not converge (order 0);
- on the Cartesian grid all three are exact.

On faces narrower than about 2% of $`L_f`$ the diamond's error on a curved surface
grows as $`h^2/w_f`$, because it divides the vertex values' error by the face
width. Jittered Voronoi meshes without relaxation have such faces, a few
centimetres wide. They carry almost no flux, which is why the measure is
weighted by width.

The test harness is `test/face_gradient_lib.jl`; the statistics are
`FA.gradient_errors` and `FA.observed_order`.

The diamond operator is not symmetric: alone, it lets a few deep-water grid
modes grow slowly (0.14% per step on A5 at Courant 0.7, §15.6). The $`\eta`$ filter
(§8.1) removes that growth (§15.8).

### 7.3 Momentum representation (`--momentum-model edge`, default)

The momentum carried from one step to the next is each face's own stored
discharge (`edge`, the Bates 2010 / LISFLOOD-FP form). A cell discharge vector
$`(q_u, q_v)`$ is nevertheless reconstructed every step from the post-limiter
face discharges, by weighted least squares with the face widths as weights
and the observations $`\mathbf{q} \cdot \hat{\mathbf{n}}_f = -q_f`$ (a Perot-style reconstruction, exact for
uniform flow; `_reconstruct_qvec!`). It supplies the tangential discharge for
vector friction (§7.4), the partner estimates of consistent Q-centring
(§8.2), the momentum damping (§8.3) and the output velocity (§12).

Options:
- `--momentum-model cell`: $`q^*_f`$ is the projection of the two cells' vectors on
  the face normal, $`-\tfrac{1}{2}(\mathbf{q}_i + \mathbf{q}_j) \cdot \hat{\mathbf{n}}_f`$, instead of the face's own discharge.
- `--momentum-model blend`: $`q^*_f = \theta q_f + (1 - \theta) \cdot (\text{that projection})`$, $`\theta`$ from
  `--q-centre-theta`.

Both reach exact isotropy on planar slopes but checkerboard on real terrain
(Carlisle res 18: 28.6% and 9.3% of wet cells local extrema, against 0.6% for
the 0.1.0 scheme's face momentum, §15.2). They are standard-flow only (SGS ignores them with
a warning). History: `LEGACY.md §H7.3`.

### 7.4 Vector friction (`--friction-model vector`, default)

The Bates / LISFLOOD-FP friction term uses only the face-normal discharge
$`\lvert q_n \rvert`$. In the friction-dominated limit the conductance of a face then depends
on its orientation. Cozzolino et al. (2021, §2.1) show that such decoupled
friction (each component from its own discharge component, as on a Cartesian
grid) understates the friction modulus by a factor down to $`1/\sqrt{2}`$ along the grid
diagonals and turns the friction vector by up to $`0.071\pi`$ (12.8°) from the flow;
so in uniform flow a diagonal is $`2^{1/4} = 1.19`$ times too conductive and the flow
is deflected from the steepest slope by up to 12.8°. They also show (§2.2) that
the continuous equations with decoupled friction are not rotationally
invariant, so the error belongs to the equations the scheme converges to and
refinement cannot remove it. Vector friction uses the full magnitude

```math
\lvert q \rvert_f = \sqrt{(q^*_f)^2 + q_t^2}, \qquad q_t = \tfrac{1}{2}\left[(q_{v,i} + q_{v,j})\, n_x - (q_{u,i} + q_{u,j})\, n_y\right]
```

with $`q_t`$ the face-tangential part of the two cells' averaged discharge vectors
(§7.3; zero before the first step), the mesh-general form of LISFLOOD-FP's
`qvect` option. The Froude cap uses the same magnitude (§6.1).
`--friction-model component` restores $`\lvert q_n \rvert`$.

Measured (§15.1): in the frozen-coefficient test on Cartesian grids component
friction gives exactly the theoretical deflection (max 12.78°) and conductance
ratio $`2^{1/4}`$; vector friction 0.000° and 1.0000. In the Cartesian point spread
the four-fold anisotropy with component friction grows with refinement
(−0.063 / −0.089 / −0.101 at 25 / 12.5 / 6.25 m) and with vector friction
falls to isotropy at first order (+0.047 / +0.024 / +0.012). Vector friction
does nothing on A5 with the two-point gradient: both corrections are needed.

*On every mesh family* (`test/test_frozen_isotropy_families.jl`, CI): the
same test on the 14 meshes of §7.2 (~40 m, at the equator), bearings 0–75°.
- **`--scheme recommended`** is isotropic on all of them: mean deflection
  ≤ 0.001°, per-cell rms ≤ 0.009° and a conductance ratio of 1.0000.
- **`--scheme v0.2`** (θ = 0.9 consistent Q-centring) leaves up to 1° on
  Voronoi meshes and H3.
- **`--scheme legacy`** is biased on every family, by 5.2° on regular
  hexagons to 21–25° on triangles. On the four-direction meshes (Cartesian,
  rotated Cartesian, rHEALPix) it gives exactly the theoretical 12.4° at these
  bearings and a ratio of $`2^{1/4}`$.

---

## 8. Damping: η Filter, Q-centring and Momentum Damping

The local-inertial step has no numerical dissipation of its own (§5), and
the discrete switches (the Froude cap, wet/dry changes) inject grid-scale
energy every step. Some damping is needed; the question is where to apply it.

### 8.1 The η filter (`--eta-filter 0.05`, default for standard flow)

After the volume update (and the open-boundary outflow), each cell's
high-frequency residual is computed, $`r_i = \eta_i - a_i`$, where $`a_i`$ is the value
at the cell centre of a weighted planar fit to the levels of the cell and its
wet neighbours. Water is then exchanged across every wet face:

```math
F_f = C_s \sqrt{g h_f} \, w_f \, (r_j - r_i), \qquad h_f = \min(\eta_i, \eta_j) - z_f > 0
```

(`surfacewater/eta_filter.jl`). Its properties:
- *Conservative:* the exchange is pairwise; a cell's filter outflows are
  scaled together so that it cannot lose more than it holds.
- *Well-balanced and consistent:* constants and planes have $`r = 0`$, so a lake
  at rest and a uniform slope are untouched, and uniform-flow conveyance is
  exact; smooth surfaces barely move ($`r \propto \ell^2 \cdot \text{curvature}`$). It acts like a
  fourth-order ($`\nabla^4`$) operator, not a diffusion.
- *$`\Delta t`$-consistent:* its rate $`C_s \sqrt{g h}/\ell`$ is in physical units, so a field is
  damped by the same amount over the same time whatever $`\Delta t`$ is.
- *Wet/dry:* a neighbour enters the fit with weight $`\text{clamp}(h_f / 5\,\text{cm}, 0, 1)`$
  times $`1/d^2`$, so dry banks never enter it and nothing switches abruptly.
- *Stability:* applied to the water surface after the continuity update,
  damping *raises* the forward–backward stability limit (to
  $`\kappa < (4 - 2\beta)/(1 - \beta)`$ for a damping $`\beta`$ per step), whereas damping the
  discharge, as Q-centring does, lowers it ($`\kappa < 4 - 2\beta`$). On a square grid it
  damps the checkerboard by $`1 - 12.8 \, C_s C`$ per step at Courant $`C`$, so
  $`C_s < 0.11`$ at $`C = 0.7`$.

At $`C_s = 0.05`$: no growing modes on A5 or Cartesian (lake at rest, 3 m,
Courant 0.7); on Carlisle the Cartesian run goes from chaotic (twin-run rms
56 cm) to reproducible at round-off (2.3 µm), and the A5 run keeps its
$`\Delta t`$-convergence (storage within 0.2% from Courant 0.7 to 0.35) with local
extrema at the 0.2.x scheme's level; mass balance exact; cost 15–22% of step
time (§15.8). Standard flow only. `--eta-filter 0` turns it off.

### 8.2 Q-centring (`--q-centre-theta`, off by default)

Q-centring (de Almeida et al. 2012; LISFLOOD-FP's $`\theta`$ weighting) replaces the
momentum term by a weighted average with the face's "most collinear"
neighbouring faces on either side:

```math
q^*_f = \theta q_f + (1 - \theta) \, (\hat{q}_a + \hat{q}_b)/2
```

The friction term then uses $`\lvert q^*_f \rvert`$, where de Almeida et al. (2012, eq. 7)
use the face's own $`\lvert q_f \rvert`$; with that one change, a stand-alone
implementation of their scheme matches `--scheme legacy` ($`\theta = 0.9`$) on a
square grid to 2e-15 m, and without it the two differ by 4e-5 m after 500
steps (`test/test_reduction_bates.jl`).

It is **off** under `--scheme recommended` ($`\theta = 1`$, since 0.3.0). It damps the
discharge at a rate $`(1 - \theta)/\Delta t`$, so its effect grows as $`\Delta t`$ shrinks: results
then depend on the Courant number (+9.6% Carlisle storage from Courant 0.7 to
0.35 with $`\theta = 0.9`$, §15.7), and on a square grid at Courant 0.7 $`\theta = 0.9`$ is
unstable on the checkerboard ($`\lvert\mu\rvert = 1.6`$, §15.6). On A5, partner faces are
neither parallel to the face nor consistently oriented (§2): adding their
stored discharges as LISFLOOD-FP does (`--q-centre-mode legacy`) mostly
*opposes* the face's own flux, a $`\Delta t`$-dependent resistance that doubled
Carlisle storage (§15.4). `--q-centre-mode consistent` (used for standard flow
when $`\theta < 1`$ under the recommended and v0.2 schemes) takes from each oriented partner
only the component along its own normal $`\mathbf{m}`$ and the remainder from the cell
vectors,

```math
\hat{q} = s \, q_p \, (\mathbf{m} \cdot \hat{\mathbf{n}}_f) - \bar{\mathbf{U}} \cdot \left(\hat{\mathbf{n}}_f - (\mathbf{m} \cdot \hat{\mathbf{n}}_f)\,\mathbf{m}\right)
```

which is exact for uniform flow and equal to LISFLOOD-FP's Q-centring on a
Cartesian grid. `oriented` corrects the signs only. History: `LEGACY.md
§H15.4`. On right-triangle meshes $`\theta = 0.95`$ removes a grid-scale mode that
the default leaves at wet fronts (§14).

### 8.3 Momentum damping (`--momentum-damping C_m`, off by default)

Damps the part of the face discharges that circulates without moving water,
which the $`\eta`$ filter cannot see (`surfacewater/momentum_damping.jl`):

- $`\Gamma_v`$, the circulation of the face velocities around each interior mesh
  vertex (with the face-tangential part from the cell vectors, so a uniform
  flow has $`\Gamma = 0`$ on a skewed mesh too), gives a streamfunction
  $`\psi_v = -\nu \, \Delta t \, h_v \Gamma_v / A_v`$.
- Each face's stored discharge changes by $`\psi_{\text{head}} - \psi_{\text{tail}}`$. Around every cell
  these changes cancel, so the correction is exactly divergence-free: it moves
  no water and leaves the gravity-wave dynamics and their stability limit
  unchanged.
- $`\nu = C_m V \ell_v`$, with $`\ell_v = \sqrt{A_v}`$ and $`V = \sqrt{g h}`$ (`--momentum-damping-scale
  wave`, default) or $`\lvert u \rvert`$ (`flow`); the rate is in physical units.
- It needs the diamond gradient and vector friction (the default).

It is an eddy viscosity whose strength is a modelling choice: on Carlisle it
removes the deep-channel velocity noise (dv_rms 0.65 → 0.30 m/s at 0.05) but
slows the channels and raises 6 h storage by 2–24% on A5 depending on $`C_m`$,
and every setting moves the result further from the full shallow-water
reference (§15.9, §15.10). Use it when velocities matter more than conveyance.

---

## 9. SGS (Sub-Grid Sampling) Solver

`--flow-model sgs` solves the same local-inertial equations as standard flow,
but each cell and each face carry a description of the DEM inside them,
built once at mesh generation (`build_sgs_tables!`, `mesh/A5Grid.jl`; the
mesh must be generated or rebuilt with `--flow-model sgs`, and meshes with a
table layout before 4, built before 0.8.0, are refused). It is meant for
meshes much coarser than the DEM. The scheme described here dates from 0.7.0,
with the critical-flow limit (0.8.0), the source order (0.9.0) and pixel
sampling (0.9.2) added since (History).

### 9.1 What a cell and a face know

`build_sgs_tables!` covers every cell with a regular **working grid** in a
local metric frame — spacing $`\min\bigl(\text{DEM pixel}, \sqrt{\text{bounding box} / \texttt{--sgs-samples}}\bigr)`$,
default 1600 points — and samples the DEM (bilinear between pixel centres) at
the grid points inside the polygon. Everything below is built from that grid
and from the DEM profile along each polygon side (sampled at half a pixel),
so a cell and its faces describe one surface. Any polygon mesh is supported:
a cell has one table slot per neighbour.

**Cell: storage.** A hypsometric curve: stored volume $`V(\eta)`$ and wetted area at
100 levels (`--sgs-bins`) between the cell's lowest and highest ground (the
extremes taken over the grid and the side profiles). `wse_from_volume`
inverts it; above the highest ground the level rises with the full cell area.
Storage is a **level pool**: all ground below $`\eta`$ holds water, connected or not.

**Cell: where the water is.** The centroid of the wetted area at each level
(`wet_centroid`): the lowest point of the main basin for a dry cell, the
polygon's centroid for a submerged one.

**Face: conveyance.** One table per face, held identically by both cells
(`face_table_from_profile`, `face_apk`). From the profile $`z_p`$ of the face
(points of width $`dx`$) and an activation level $`a_p \ge z_p`$ per point (§9.3):

```math
\begin{aligned}
A(\eta) &= \sum dx \, (\eta - z_p)^+ \, [\eta \ge a_p] && \text{flow area} \\
P(\eta) &= \sum dx \, [\eta \ge a_p] && \text{wetted width} \\
K(\eta) &= \sum dx \, \bigl((\eta - z_p)^+\bigr)^{5/3} \, [\eta \ge a_p] && \text{conveyance integral} \\
C(E) &= \sum dx \, \bigl((E - a_p)^+\bigr)^{3/2} && \text{critical integral (§9.2)}
\end{aligned}
```

at 64 levels from the face's sill (its lowest activation level) to above its
highest point, spaced quadratically (dense near the sill, looked up without a
search). Above the top level every point is wet: $`A`$ grows with the full width
$`W`$, $`P = W`$, and $`K = W (d + c)^{5/3}`$, $`d`$ the height above the top level and $`c`$
fixed by $`K`$ there. Nothing stops growing with stage. Polygon sides on the
mesh boundary have the same table, used by the open-boundary outflow.

**Pixel sampling** (`--sgs-sampling pixels`, mesh generation, 0.9.2). On a
Cartesian mesh whose cells are whole $`k \times k`$ blocks of the DEM's pixels (a
raster-aligned grid over a block average of the DEM,
`cases/scripts/block_dem.jl`), the tables are built from the pixels
themselves: a cell's volume is exactly $`\sum_p (A/k^2) \max(\eta - z_p, 0)`$ (bins at
every pixel elevation), and a face's bed is, per pixel pair across it,
$`\max(z_{\text{in}}, z_{\text{out}})`$ — what a model on the DEM's own grid has. An SGS model on the
blocks then stores, at every level, what the pixels store. Any other mesh is
an error. The default, `bilinear`, is the working grid above.

**DEM registration.** Since 0.8.0 every DEM sample is interpolated between
pixel centres (until 0.7.1 samples were half a pixel off); meshes record it
(`dem_registration`), and SGS tables are layout 4 (§15.14).

### 9.2 The face flux

The R–A form of the local-inertial momentum equation (the LISFLOOD-FP
sub-grid channel form; Neal et al. 2012), for the discharge $`Q`$ (m³/s) through
the face:

```math
Q \leftarrow \frac{Q - g A \Delta t \, \Delta\eta / L}{1 + g \Delta t \, n^2 \lvert Q \rvert / (R^{4/3} A)}
```

with $`A`$ and $`R`$ evaluated at the higher of the two cells' levels, $`\Delta\eta`$ the
two-point level difference (sign convention of §2), $`n`$ the harmonic mean of
the two cells' Manning coefficients (§11.5; the arithmetic mean before 0.12.0) and $`\lvert Q \rvert`$ the vector magnitude with the
tangential part from the cell vectors (vector friction, default). There is no
Froude cap and no gradient correction by default; the momentum term is the
face's own stored $`Q`$ ($`\theta = 1`$).

**Conveyance form** (`--sgs-conveyance`, `_sgs_radius`). `2d` (default):
$`R = (K/A)^{3/2}`$, so the steady flux is $`K \sqrt{S}/n`$ with $`K = \sum dx \cdot h^{5/3}`$ — every
strip of the face carries its own Manning flow. This is the uniform-flow
limit of the 2-D equations, i.e. what a grid that resolves the face
converges to. `lumped`: $`R = A/P`$, one hydraulic radius for the whole face;
overbank this gives the level of a cell-mean bed (strip: +0.04 m, +8%
storage) and is kept for the record.

**Flow-path geometry** (`--sgs-path`, default `face`, `_sgs_path`). The head
difference $`\Delta\eta`$ is between the water bodies of the two cells. For partly wet
cells those are around their wetted-area centroids, not the cell centres: a
channel that crosses the mesh obliquely has its water on a line $`\mathbf{u}`$ shorter
than the line through the centres, and faces cut it obliquely, wider than it
is. For flow along $`\mathbf{u}`$ through a face with normal $`\hat{\mathbf{n}}`$ the kernel uses

```math
A \, \lvert \hat{\mathbf{n}} \cdot \hat{\mathbf{u}} \rvert \quad \text{and} \quad L = \lvert \mathbf{u} \rvert.
```

Fully wet cells keep the kernel's own geometry ($`A`$; $`L`$ projected on the face
normal); the two are blended by the mean wetted fraction $`w`$ of the two cells,
$`s = \text{clamp}(2w - 1, 0, 1)`$, so cells less than half wet are treated as channels.
On the A5 strip in bank this takes the level from 0.054 m above the analytic
one to 0.009 m below it (§15.13).

The wetted areas, their centroids and $`w`$ are taken at the face's flow
level — the higher of the two water levels, the level that also sets $`A`$ —
for both cells. The geometry of a face then changes only with that level,
as $`A`$ does, and not with the lower cell's own level: a nearly empty cell
whose level swings by centimetres from step to step no longer swings the
face's $`A/L`$, which also sets the time step (§9.4). `--sgs-path cell` takes
each cell's wetted area at its own level, the geometry of 0.7.0–0.16.x, under
which such a cell set a time step oscillating with it and drove a lasting
checkerboard on some meshes (§15.17; `LEGACY.md §H15.17`).

**Critical-flow limit** (`--sgs-critical`, default on since 0.8.0;
`_sgs_critical_q`). The local-inertial equations have no advection term, so
nothing in them stops a face passing more than critical flow where the water
falls away from it — a notch, a weir, a free overfall, an outflow edge. Until
0.7.x SGS passed ≈ 9.8 m³/s through the 4 m notch of `planar_embankment` at
1.07 m of head, against ≈ 7.5 m³/s at critical flow. The kernel now caps

```math
\lvert Q \rvert \le \sqrt{g} \, (2/3)^{3/2} \, C(E) \, a, \qquad C(E) = \sum dx \, \bigl((E - a_p)^+\bigr)^{3/2}
```

with $`E`$ the upstream cell's level (still water: the approach velocity head is
neglected), $`a_p`$ the points' activation levels and $`a`$ the flow-path factor
above: each strip of the face passes at most its own critical discharge with
the head $`E - a_p`$ over it (the counterpart for critical flow of $`K = \sum h^{5/3}`$
for friction). For a rectangle of width $`W`$ it is the broad-crested-weir
discharge $`1.705 \, W H^{3/2}`$. $`C`$ is tabulated per face like $`K`$ (`sgs_face_C`,
layout 4). The open-boundary outflow of a side is capped the same way. On a
slope the head includes the drop from the upstream level to each point of
the face, so flow down a moderate slope is not held back; but the head is
the still-water level (no velocity head), so on a steep reach the cap can
bind on supercritical flow: on the 2.1% outlet reach of `sgs_strip` it holds
1–2% more of the strip's water (§15.14). The limit is
a choice of the hydraulics, not of the SGS geometry: `off` gives the 0.7.x
flux on the same tables.

**Dry cells.** A dry cell's level for the flux is
$`\max(\text{sill}, \text{its lowest ground})`$: water must clear the face and reach the cell's floor. A face between
two dry cells carries nothing; a face is dry when its flow depth over the
sill is ≤ 0.001 m or its flow area ≤ 10⁻⁶ m².

### 9.3 Connectivity: activation levels

Storage is a level pool, so by itself a barrier *inside* a cell only removes
volume: a face on either side of it has its own profile at natural ground,
and water crosses the cell without meeting the barrier (the "hop"; a wall
narrower than a cell passed water 2.9 m below its crest in case
`planar_wall`).

`_cell_connectivity` finds, on the working grid, the cell's **main basin**:
the first region of ground below a rising level (4-connected) that reaches
two different sides of the cell — the lowest route through it — and for
every grid point the lowest level at which it is connected to that basin
through ground below that level. A face point's activation level is the
larger of its own elevation and that connection level in *both* cells, so it
conveys only when the water at it is connected to the water bodies of the
two cells it joins. Consequences:

- a barrier inside a cell closes the faces on the side cut off from the main
  basin, up to the level at which water gets over or round it; its position
  is moved by at most one cell;
- a gap through the barrier is found by the search and conveys at its own
  sill (case `planar_embankment`);
- a hollow cut by a face that leads nowhere does not convey.

`--sgs-connectivity off` (mesh generation) gives every point its own
elevation. `sgs_face_raise` in the mesh records by how much each face's sill
was raised.

**Limit.** One storage per cell is one basin per cell. Where a cell holds two
basins of comparable importance (a river and a parallel side channel behind
a levee), the second is merged in storage and closed in conveyance until the
levee level. 5–8% of Carlisle res-18 cells (5 m DEM; a lower bound) have a
second basin over 5% of the cell and deeper than 0.25 m (Phase 0 audit,
`docs/notes/SGS_Phase0_Audit_2026-11.md`). Splitting such cells into one
storage per basin is a possible next step.

### 9.4 Limiter and time step

- **Limiter:** positivity (one scale factor per donor cell, applied only when
  the cell's outflow would exceed its volume, §6.2), in the interior and at
  open boundaries, under `--scheme recommended`. The legacy donor cap, $`V/(2N)`$
  per face per step, makes a channel cell carry $`Q`$ only once it holds $`2N Q \Delta t`$
  and so holds in-bank channels brim-full; `--limiter legacy` still selects
  it. (`hybrid` is the same as `positivity` here: the R–A kernel has no
  per-edge volume limiter.)
- **Time step** (`_cfl_dt_local`): two limits. (i) The hydraulic depth
  $`V/A_{\text{wet}}`$ in the usual $`\ell/\sqrt{g h}`$ form (`_sgs_cfl_depth`). (ii) From the faces
  (`_sgs_face_rate`): a level change of a cell changes its net inflow in
  proportion to $`\sum A_f/L_f`$ over its faces, so its level oscillates at
  $`\omega = \sqrt{g \sum (A_f/L_f) / A_{\text{wet}}}`$ and the limit is $`\Delta t \le 2 \cdot \text{courant}/\omega`$. For a fully
  wet square cell (ii) is (i). For a cell that holds only a sliver of a
  channel its faces convey, (ii) is shorter by
  $`\sqrt{\text{cell length} / \text{sliver length}}`$; without it such cells oscillate and hold the channel up (0.5 m
  between neighbouring cells on the A5 strip). The wetted area is floored at
  2% of the cell so that a wetting front does not set the step.
- **Courant number 0.5** (the command line's default for SGS, since 0.7.0).
  At 0.7 the SGS water surface in deep, fast channel flow breaks into
  cell-scale oscillations (Carlisle at the Eden's peak); 0.5 and 0.35 give
  the same answer (5.94 / 5.96 Mm³, §15.13). Rechecked in 0.17.0 with the
  flow path at the face's level (§15.17): at 0.7 A5 res 18 stays smooth
  (storage 0.7% below 0.5's at 55.5 h), rHEALPix checkerboards with either
  path geometry (0.46 of the wet cells local extrema, storage 1.08e7 m³
  against 6.40e6 m³) — 0.5 stays the SGS default.

### 9.5 Options shared with standard flow

Vector friction (§7.4), the local time step (§5), positivity limiting (§6.2)
and the normal-depth open boundaries (§11.2) apply to SGS. Of the
directional corrections only the WLSQ form (§7.1, `--gradient-correction
on`, with `--gradient-correction-alpha`) reaches the SGS kernel; it is off
under `--scheme recommended` and unvalidated there (it added noise on
Carlisle, §15.3; a warning is printed). The diamond face gradient,
cell-vector and blend momentum and momentum damping do not apply, and
`--eta-filter` > 0 is an error under SGS. The R–A kernel's two-point gradient
is symmetric, and with $`\theta = 1`$ it needed no damping on Carlisle (§15.4; the
later SGS checkerboard had another cause, §9.6).
`--q-centre-theta` < 1 does apply, and stores far more water (§15.4, §15.15).
`--precision float32` (device backends, 0.21.0) runs the R–A kernel on
Float32 tables whose levels are relative to each cell's lowest ground, with
the volumes in Float64 (ARCHITECTURE §6a), with or without
`--sgs-momentum advection` (0.22.0).

### 9.6 Sources and source order (`--source-order mid`)

Under SGS, rainfall and point sources are added after the face fluxes are
computed, before the positivity limit and the volume update (`mid`, the
default for every flow model since 0.29.0; §11.3), and the depth of the cells
they touch is brought up to date with the update. From 0.9.0 to 0.28.x SGS
added them after the flux update (`post`), which gives levels within 1 mm of
`mid`; the finding below is why neither adds them first. Added
before the fluxes (`pre`), a point source of
discharge $`Q`$ lifts its cell by $`Q \Delta t / a`$ just before the faces see it, and the
outflow takes it back within the step: the level the faces see then moves
with $`\Delta t`$ itself. Where $`Q \Delta t / a`$ is large (an inflow into one channel cell:
≈ 2.4 m a step on 22 m Carlisle meshes) the adaptive $`\Delta t`$, which follows those
levels and face areas (§9.4), and the levels feed back on each other, and the
inflow cell's gravity mode grows into a checkerboard that spreads downstream
— on most mesh families before or at the Eden's peak. With `post` the faces
see the level after the whole previous step, which at equilibrium does not
depend on $`\Delta t`$: a 40 m³/s point source's cell holds 0.5637 / 0.5636 / 0.5636 m
at $`\Delta t`$ = 0.5 / 1 / 2 s, against 0.5551 / 0.5465 / 0.5294 m with `pre` (test
S10, `test/test_sgs_general.jl`; §15.15).

### 9.7 State of validation (evidence)

SGS's geometry is right; its remaining gap to the 5 m SWE benchmark is the
local-inertial hydraulics. In detail (§15.13–§15.16):

- *Conveyance on a strip with known answers* (`sgs_strip`, TEST_CASES §2c;
  analytic 2-D level −0.267 / +0.372 m in bank / overbank): Cartesian 20 m
  −0.279 / +0.362 m, A5 −0.277 / +0.340 m; the 0.6.0 scheme −0.001 /
  +4.75 m (§15.13).
- *Barriers:* a wall narrower than a cell holds (`planar_wall`, TEST_CASES
  §2d; 0.6.0 passed 58–64% of the inflow); the notch of `planar_embankment`
  (TEST_CASES §2a) passes 8.24 m³/s at 1.38 m of head with the critical limit
  (§15.14).
- *Volumes:* a pool at rest on rough ground (`sgs_pool`, TEST_CASES §2e)
  reaches the exact level to 0.1 mm with pixel tables, 2.3 mm high with the
  default bilinear tables, against 11.6 mm for cell-mean beds (§15.16).
- *Smoothness on every mesh:* since the source-order change, the mesh
  families at ~22 m are smooth through the Carlisle peak (local extrema
  0.004–0.017 of fully wet cells, was up to 0.42) (§15.15). On rHEALPix
  this held only since 0.17.0: before it, round-off in the bed decided
  whether SGS stayed smooth or checkerboarded from 9–10 h (5 of 12 meshes
  with seeded noise of 1e-8–1e-4 m on the DEM, and the mesh as built on one
  of two CPUs). The flow-path geometry, taken at each cell's own level, let a
  nearly empty sub-grid pit swing the global time step every two or three
  steps; at the face's flow level (§9.2) Δt is steady and the eight
  rHEALPix beds tried, seven of which checkerboarded before, are smooth to
  55.5 h (extrema ≤ 0.006, storage within 1.3e-5 of each other and 0.05%
  below the old smooth runs) (§15.17). Meshes also build the same on every
  CPU now (coordinate operations evaluated in Julia; `MESHES.md` §2).
- *Against 5 m standard flow* — the like-for-like reference for SGS as it is,
  local-inertial on its tables: on A5 res 18 at the Carlisle peak SGS stores
  0.87 of it, level −0.12 m (rms 0.16 m), CSI 0.85, closer in level and
  extent than 22 m cell-mean local-inertial (rms 0.34 m) (`carlisle_peak_fine`,
  §15.14). On an aligned 25 m grid of 5 × 5 pixel blocks, SGS with pixel
  tables stores 0.892 of 5 m standard flow (level −0.07 m); two-thirds of the
  difference is the Petteril overtopping its embankment in the 5 m runs, a
  threshold that moves by 6.6% of storage when the 5 m grid is turned by
  26.565° (§15.16). An abrupt contraction (`channel_constriction`,
  TEST_CASES §2g), SGS and standard flow follow the local-inertial 1-D answer
  within 2 cm; on a channel at 26.565° or 45° to the grid (`oblique_channel`,
  §2f) SGS at 25 m is +0.06–0.08 m above the normal level, standard flow on
  5 m pixels +0.12–0.14 m (§15.16).
- *Against 5 m SWE* (the Carlisle benchmark): SGS stores 0.70–0.79 of it on
  every mesh family, with levels 0.4–0.55 m low (A5: 0.74, −0.47 m, CSI 0.81;
  an expected failure of `carlisle_peak_fine`) (§15.14, §15.15). 5 m SWE
  holds 1.31 Mm³ more than 5 m standard flow, as a backwater over the Eden's
  upstream floodplain from the head lost at the constricted reach through
  the city; at `channel_constriction` SWE's head loss matches the
  step-backwater coefficients for abrupt transitions within 0.03 m. A
  sub-grid geometry with local-inertial hydraulics cannot lose that head;
  it needs a hydraulic formulation that carries convective momentum, or at
  least form losses where a face's flow area changes sharply (§15.16).
  `--sgs-momentum advection` (§9.8, 0.19.0) is that formulation (Carlisle
  0.85 of 5 m SWE); it is opt-in while it is being validated.

### 9.8 Momentum (`--sgs-momentum none|advection`, opt-in)

`none` (the default) is §9.2: local-inertial, no convective term.
`advection` adds terms to each face's R–A update (`surfacewater/sgs_momentum.jl`;
any backend, Float64 or Float32, since 0.22.0):

```math
Q^{n+1} = \frac{Q' - g A \Delta t \, \Delta\eta / L + N}{1 + g \Delta t\, n^2 \lvert Q \rvert / (R^{4/3} A) + D}
```

with $`N`$ and $`D`$ the explicit and implicit parts of the momentum terms.
Everything is computed from the start-of-step discharges and volumes in
three passes before the face update (faces, cells, cells). The discharges
stay in `flux_Q` and the last step's flow areas in `face_A`; the time step
reads the cells' wet centroids from the last step's passes, so a checkpoint
of an `advection` run holds them too (`wet_cx`, `wet_cy`; DATA_FORMATS §2b),
and under `--sgs-mom-dt area` the faces' flow areas of the last step
(`face_Astar`, 0.23.0).

**`advection`** — the advection of momentum in the face-velocity upwind form
of Stelling and Duinmeijer (2003), as Kernkamp et al. (2011) and Volp et
al. (2013) use it on staggered sub-grid meshes:

- *Face and cell velocities.* $`u_f = Q/A_{\text{old}}`$ at each face
  ($`A_{\text{old}}`$ its flow area of the last step, desingularised below
  1 cm). Each cell's vector is Perot's (2000) reconstruction from its faces'
  discharges, divided by the cell's volume:
  $`\bar{\mathbf u} = \sum_k \mathbf r_k Q_k^{\text{out}} / V`$, exact for
  uniform flow on any polygon. The lever arm $`\mathbf r_k`$ runs from the
  wetted area's centroid to the side, moved along the side to the
  centroid's level: $`\mathbf r_k = (\mathbf x_k - \mathbf x_c) - (\hat{\mathbf n}_k \cdot \boldsymbol\delta)\hat{\mathbf n}_k`$,
  $`\boldsymbol\delta`$ the wet centroid's offset. Without that move, a cell
  wet only in a strip beside a wall overstates the velocity across the strip
  up to $`L/b`$ times. Advected downstream, that grows a cross-channel
  oscillation (found at `channel_constriction` on 25 m blocks).
- *What enters a cell.* Over the faces through which water enters cell
  $`c`$ from cell $`b`$: $`\Phi_c = \sum \lvert Q \rvert`$ and the momentum
  $`\mathbf M_c = \sum \lvert Q \rvert \mathbf v`$, with
  $`\mathbf v = \bar{\mathbf u}_b + (u_k - \bar{\mathbf u}_b \cdot \hat{\mathbf n}_k)\hat{\mathbf n}_k`$:
  the face's own normal velocity and the upstream cell's tangential part
  ($`\mathbf v = \mathbf u`$ in uniform flow, so the terms vanish there on
  every polygon).
- *The face term.* For a face carrying flow out of its upstream cell $`c`$,
  $`w = \max(0, \mathbf M_c \cdot \hat{\mathbf d} / \Phi_c)`$ is the inflow
  velocity along the flow direction $`\hat{\mathbf d}`$. Where the flow slows
  ($`u_f \le w`$) the momentum form holds, implicit in $`u`$:
  $`V_u \,\mathrm{d}u/\mathrm{d}t = \Phi_c (w - u)`$ with
  $`V_u = \alpha_i V_i + \alpha_j V_j`$ (centre-to-face distances). Where it
  speeds up ($`u_f > 1.1\,w`$) the energy form holds:
  $`\mathrm{d}u/\mathrm{d}t = -(u\lvert u_f \rvert - w^2)/(2L^*)`$, with
  $`L^*`$ the length the pressure term acts over. The two are blended
  linearly between. In 1-D the momentum form is exact
  Borda–Carnot at an expansion and the energy form exact Bernoulli at a
  contraction. The design note's two-sided form (the face's momentum volume
  fed by both cells) recovers half the Borda head in 1-D and was not used.
- *The velocity form.* In discharge, the momentum equation has
  $`Q_t = A u_t + u A_t`$. The update therefore starts from
  $`Q' = A\,(Q/A_{\text{old}})`$ rather than $`Q`$: the stored discharge is
  carried as a velocity, which puts in $`u\,\partial A/\partial t`$. Without
  it a bore runs slow (Stoker, 25 m: bore −52 m at 120 s, plateau +7%).
- All terms ramp in over the first 5 cm of face depth
  ($`\omega = \min(h_{\text{flow}}/0.05, 1)`$).
- *Critical-flow limit and time step.* The critical-flow limit (§9.2)
  measures the upstream energy as the level plus the larger of two velocity
  heads: that of the water entering the upstream cell, and the face's own.
  The time-step limit of each cell uses $`(\lvert \bar{\mathbf u} \rvert + \sqrt{g h})/\ell`$,
  with $`\lvert \bar{\mathbf u} \rvert`$ capped at twice the fastest face speed
  $`\lvert Q \rvert / A`$ of the last step (`face_A`; the kernel's flow
  area with `--sgs-mom-dt area`, below).

A form-loss-only variant (local-inertial with a Borda–Carnot head loss on
the faces leaving a cell whose flow spreads) was tried and dropped before
release: it recovered only about a fifth of the Borda head at
`channel_constriction`, slowed dam breaks (Stoker bore −220 m) and raised
the Carlisle levels by about 1.2 m, acting wherever the flow spreads over an
irregular floodplain.

**Evidence** (25 m SGS on pixel tables; the cases in TEST_CASES §2g–§2j):

| case | answer | `none` | `advection` | 5 m SWE |
|---|---|---|---|---|
| `channel_constriction`, afflux above normal (m) | Borda +0.160, abrupt +0.464 | +0.064 | **+0.176** | +0.398 |
| `channel_transition`, drawdown into the throat (m) | energy −0.455 | −0.036 | **−0.406** | −0.385 |
| `channel_transition`, level above less Borda (m) | 0 | −0.110 | **−0.005** | +0.107 |
| `dam_break_1d` Stoker, plateau / bore at 120 s | 1.103 m / 500 m | 1.200 / 379 | **1.115 / 497** | 1.103 / 500 |
| `dam_break_1d` Ritter, 0.1 m front at 120 s | 706 m | 279 | **576** | 706 |
| `channel_jump`, toe (1-D 404.5 m) / chute depth (1-D 0.300 m) | | no jump / 1.15 | **399.0 / 0.343** | 402.1 / 0.322 |
| `carlisle_peak_fine`, A5 ~22 m: storage ÷ 5 m SWE / rms level difference at 55.5 h | 1 / 0 | 0.74 / 0.52 m | **0.85 / 0.29 m** | |

The afflux at `channel_constriction` is read from each run's own level
below the opening (`err_borda` + 0.160). The pass mark for SGS there is
Borda's afflux within 5 cm; the abrupt-transition coefficients (+0.464) and
5 m SWE (+0.398) are context, not targets (at 5 m, SWE loses more than Borda
at one-pixel corners, as at the opening: separation). Nothing was tuned
towards any of them. The Ritter front
over a dry bed runs 18% short: the terms ramp in over the first 5 cm, and the
critical-flow limit holds the thin front (−13% with `--sgs-critical off`).

On a chute, an SGS block's level-pool volume is not the sheet of water on
it. At `channel_jump` a 25 m block on the 0.05 chute holds 38 m³ where the
sheet holds 150 m³, although its faces carry the normal depth 0.31 m. The
depth to compare there is the level less the block's lowest bed. This is a
property of the geometry, not of the momentum terms. With the flow path at
the face's level (`--sgs-path face`, the default since 0.17.0) the chute
stands 0.343 m deep, 14% over normal depth, and the toe is at 399.0 m;
with `--sgs-path cell` 0.313 m and 425.7 m. The cause is the time step
(0.23.0; `docs/notes/SGS_Momentum_Diagnosis_2026-12.md` §3): the cap on
$`\lvert \bar{\mathbf u} \rvert`$ read the face speed from the rate area
`face_A` $`= A^* L/L_e`$, and the face path shortens $`L_e`$ on the chute
from 25 m to 18.4 m, so it understated the speed by 0.74. With the longer
Δt, $`Q\,\Delta t`$ passed a chute block's volume, the positivity limiter
emptied the block every step, and its depth was $`Q\,\Delta t`$ rather
than the flow's. Two opt-in fixes remove it (below); with them the chute
check of `channel_jump` passes (its runs `sgs25_adv_fix*`), and plain
`advection` keeps the expected failure.

At Carlisle (TEST_CASES §3, `carlisle_peak_fine`) `advection` is closer to
the 5 m SWE benchmark than SGS without momentum at 49.5, 52.5 and 55.5 h
(storage 0.84–0.85 against 0.73–0.74; rms level difference 0.28–0.31 m
against 0.47–0.52 m), and stores what the 5 m standard-flow run stores
(1.00–1.01). The SGS bar (no further from the benchmark than standard flow
on the same mesh) is still not met in storage and rms.

*Known limitation: head lost on channels oblique to the cells.*
Where a straight channel runs across
the cells rather than along their faces, `advection` loses head that the
analytic answer does not have. Measured as each case's own metric, the
mean level over the measuring reach less the analytic level: in
`oblique_channel` (§2f, 25 m blocks) +0.444 m at 26.565° and +0.460 m at 45°
(`none` +0.082 and +0.060; 0°: −0.031 with either), storage +19% and +25%;
on the A5 res-18 strip of `sgs_strip` in bank (TEST_CASES §2c) the channel
stands at −0.094 m against the analytic −0.267 m (`none` −0.277), storage
+27% (the Cartesian strip, aligned: −0.279 with either). (Until 0.23.0 this
section quoted +0.16 m, +0.22 m and +0.14 m: the mean of
η(`advection`) − η(`none`) over every cell wet in both runs, inflow pool
and outlet included, not the reach against the answer; the runs have not
changed.) The cause: the face term projects the upstream cell's inflow
momentum on each face's normal, and a channel that crosses the cells
obliquely leaves each cell alternately through x- and y-faces, so the
projected inflow velocity is a fraction of the face velocity and the
energy branch charges the velocity head of a turn the channel does not make.
In the other regression cases the rms level change is at most 2 cm
(`planar_wall`, `planar_embankment`), and still water stays still to 1 mm
(`sgs_pool`). `--sgs-mom-inflow speedcap` (below) removes most of the loss;
the remainder at 26.565° (+0.285 m) is the face velocity
$`Q/(a_p A)`$ varying along a uniform channel, which needs a flow-path area
consistent along the channel (a crossing-point column in the face tables;
not done).

*Fixes (0.23.0, opt-in; every backend, Float64 and Float32).*

- `--sgs-mom-inflow speedcap` (problem: oblique channels). On faces that a
  sub-grid channel crosses, with flow-path blend
  $`s = \mathrm{clamp}(f_i + f_j - 1, 0, 1) < 1`$ ($`f`$ the cells' wetted
  fractions, §9.2), the inflow velocity of the face term may also be the
  inflow faces' own speed, up to the face's:
  $`w = s\,w_p + (1 - s)\max\!\big(w_p, \min(w_s, \lvert u_f \rvert)\big)`$,
  with $`w_p`$ the projection above and $`w_s = \sum \lvert Q_k \rvert \lvert u_k \rvert / \Phi_c`$.
  A staircase turn then costs nothing, a lateral face stays neutral (the
  inflow speed only lifts $`w`$ towards the face's own velocity), an
  expansion ($`u_f < w_p`$) keeps the momentum form and so Borda, and a
  real acceleration keeps Bernoulli. Fully wet face pairs ($`s = 1`$) are
  unchanged. It treats a sub-grid channel as 1-D links: no bend or junction
  loss.
- `--sgs-mom-dt legacy|area` (problem: the chute). `area`: the time step's
  face speed is $`\lvert Q \rvert / A^*`$, with the kernel's flow area of
  the last step (carried, and in checkpoints), not the rate area.
- `--sgs-mom-residence off|on|C` (the chute, independent of Δt). A
  residence-time limit
  $`\Delta t \le C \cdot \text{courant} \cdot V_i / \min(I_i, O_i)`$,
  $`I`$ and $`O`$ the discharges into and out of the cell over its faces and
  boundary sides, so that a cell the flow passes through keeps a margin of
  its volume and the positivity limiter never sets a steady state. A cell
  that only fills or only drains is not limited. Cells with less than 5 cm
  of water over their wetted area are left to the limiter: a film (a
  wetting front, or the thin level-pool water of a block a sheet crosses)
  holds about $`I\,\Delta t`$ at any Δt, so a limit there only shortens Δt
  step after step (it took `channel_jump` from 6 400 to 69 373 steps before
  that guard). Each cell's residence rate is capped at twice its own CFL
  rate (face and wave rates; `SGS_RES_CAP`), so the limit shortens Δt at
  most twice: at Carlisle, without the cap, sub-grid streams across sloping
  22 m cells (a level-pool volume of a few m³ against a throughflow of a few
  m³/s) held Δt at the 0.1 s floor it had then (before 0.25.0, §5), 11
  times the steps of `advection`.
  `on` is $`C = 1`$; $`C = 2`$ (at Courant 0.5, $`Q\,\Delta t \le V`$)
  leaves the limiter at the edge and the chute at 0.342 m.

Evidence, 25 m SGS on pixel tables, the cases' own metrics (mark in
brackets; runs by `test/diag_sgs_mom_ladder.jl`, 0.22.0's `advection`
reproduced bit for bit):

| metric (mark) | `advection` | `speedcap` | `dt area` | `residence on` | all three |
|---|---|---|---|---|---|
| constriction, level − Borda (±0.05 m) | +0.016 | +0.018 | +0.016 | +0.016 | +0.018 |
| transition drawdown (−0.455 ±0.05 m) / above − Borda (±0.05 m) | −0.406 / −0.005 | −0.405 / −0.007 | −0.406 / −0.005 | −0.406 / −0.005 | −0.405 / −0.007 |
| jump chute depth, Courant 0.5 (0.300 m ±10%) | **0.343** | **0.343** | 0.293 | 0.285 | 0.285 |
| jump chute depth, Courant 0.35 | 0.285 | 0.285 | 0.285 | 0.285 | 0.285 |
| jump toe (404.5 ±25 m) / below toe − 1-D (±0.10 m), Courant 0.5 | 399.0 / −0.069 | 399.0 / −0.069 | 425.7 / −0.071 | 425.9 / −0.071 | 426.0 / −0.071 |
| jump steps, Courant 0.5 / 0.35 | 6 400 / 9 818 | 6 400 / 9 818 | 8 361 / 12 344 | 13 711 / 19 546 | 17 211 / 24 548 |
| Stoker plateau / bore at 120 s (1.103 ±3% / 500 ±25 m); Ritter 0.1 m front (706.5) | 1.115 / 496.6; 576.3 | same | same | same | same |
| oblique 0° / 26.565° / 45° (±0.10 m) | −0.031 / **+0.444** / **+0.460** | −0.031 / **+0.285** / +0.075 | as `advection` | as `advection` | −0.031 / **+0.285** / +0.075 |
| A5 strip q3 δ (−0.267 m) / storage (3.57 m²/m) | −0.094 / 4.46 | −0.253 / 3.62 | −0.094 / 4.46 | −0.094 / 4.46 | −0.254 / 3.62 |
| Cartesian strip q3 δ | −0.279 | −0.279 | −0.279 | −0.279 | −0.279 |
| `sgs_pool` at rest, level − exact at 6 h, pixel / bilinear tables (`none` 0.10 / 2.34 mm) | 0.10 / 2.37 mm | 0.10 / 2.37 mm | 0.10 / 2.37 mm | 0.10 / 2.37 mm | 0.10 / 2.37 mm |

`dt area` alone passes the chute at both Courant numbers (0.293 and
0.285 m) for 1.3 times the steps of `advection`; with the residence limit
the chute no longer depends on Δt (0.285 m at either Courant number), for
2.1 times the steps (2.7 with all three). Elsewhere in the ladder the
residence limit adds 0–8% to the steps (51% at 45° in `oblique_channel`).

*Carlisle* (the `carlisle_peak` A5 res-18 SGS mesh, ~22 m, 55.5 h, GPU in
Float64; `FA.compare_to_fine` against `carlisle_peak_fine`'s 5 m SWE and
5 m standard flow at 49.5 / 52.5 / 55.5 h — stored volume ratio and rms
level difference, m):

| run | steps | storage ÷ 5 m SWE | rms vs SWE | storage ÷ 5 m standard | rms vs standard |
|---|---|---|---|---|---|
| `none` | 170 727 | 0.729 / 0.738 / 0.735 | 0.480 / 0.501 / 0.521 | 0.869 / 0.869 / 0.872 | 0.156 / 0.166 / 0.156 |
| `advection` | 191 546 | 0.841 / 0.853 / 0.855 | 0.276 / 0.309 / 0.287 | 1.003 / 1.005 / 1.014 | 0.280 / 0.288 / 0.272 |
| + `speedcap` | 208 734 | 0.826 / 0.843 / 0.847 | 0.288 / 0.326 / 0.303 | 0.985 / 0.992 / 1.004 | 0.271 / 0.285 / 0.268 |
| + `dt area` | 201 856 | 0.841 / 0.853 / 0.854 | 0.276 / 0.310 / 0.288 | 1.003 / 1.005 / 1.013 | 0.279 / 0.288 / 0.272 |
| + `residence on` | 345 216 | 0.843 / 0.856 / 0.857 | 0.274 / 0.308 / 0.288 | 1.006 / 1.008 / 1.017 | 0.280 / 0.288 / 0.272 |
| + `speedcap`, `dt area` | 227 108 | 0.829 / 0.844 / 0.847 | 0.283 / 0.325 / 0.304 | 0.989 / 0.994 / 1.004 | 0.271 / 0.286 / 0.268 |
| + all three | 461 169 | 0.829 / 0.846 / 0.849 | 0.285 / 0.325 / 0.302 | 0.989 / 0.996 / 1.006 | 0.270 / 0.285 / 0.268 |

The fixes keep what `advection` gained at Carlisle: they move the stored
volume by at most 2% (`speedcap` −1 to −2%, `dt area` and the residence
limit < 0.3%), well inside the grid-alignment envelope (5 m standard flow
stores 6.6% more or less as the grid turns, §15.16), and the rms level
difference by at most 2 cm. Against `advection` they cost 1.05 times the
steps (`dt area`), 1.09 (`speedcap`), 1.19 (both), 1.80 (residence) and
2.41 (all three).

*Cost* (Carlisle, A5 ~22 m, 55.5 h, 8 threads on a Ryzen 9 9950X3D):
`none` 170 726 steps in 165 s (0.97 ms a step); `advection` 191 547 steps in
495 s (2.58 ms a step: three extra passes over faces and cells, and a time
step shortened by the flow speed).

*Backends.* The terms run on every backend from the same kernel bodies
(ARCHITECTURE §6a). `--backend ka-cpu` in Float64 reproduces the CPU bit for
bit. On the GPU in Float64 the four cases of the table match the CPU to
$`3 \cdot 10^{-11}`$ m in depth in every frame. In Float32 their metrics move by at most
$`3 \cdot 10^{-6}`$ m, except at Stoker's bore (0.9 m on 25 m cells, the plateau 1.4 mm).
Every check passes or fails as on the CPU (the `channel_jump` chute stays
an expected failure). With all three 0.23.0 fixes on, the GPU in Float64
matches the CPU to $`4 \cdot 10^{-13}`$ m in depth with the same number of steps
on every run of the ladder, and in Float32 to $`2.4 \cdot 10^{-5}`$ m (Stoker's
bore aside, as above), with the `channel_jump` fix checks passing at Courant
0.35 (chute 0.285 m, toe 426.1 m, 24 548 steps as on the CPU). On the A5 res-18 SGS mesh of Carlisle (30 000 cells) the GPU takes
about 1.5 times as long with `advection` as without, compilation aside.

---

## 10. SWE: the Full Shallow-Water Solver

`--flow-model swe` (`surfacewater/swe_reference.jl`, `swe_types.jl`) solves
the full 2-D shallow-water equations, advection included, on the same meshes,
beds (cell-mean elevations), sources and boundaries as the local-inertial
solvers. Its momentum transport and numerical dissipation come from the
equations and a standard Riemann solver, not from a tuned damping
coefficient, which makes it both an engine for inertia-dominated flow and the
reference for the other two (a full option since 0.5.0).

### 10.1 Equations and scheme

```math
\begin{aligned}
\frac{\partial h}{\partial t} + \nabla \cdot (h \mathbf{u}) &= \text{sources} \\
\frac{\partial h\mathbf{u}}{\partial t} + \nabla \cdot \left(h \, \mathbf{u} \otimes \mathbf{u} + \tfrac{1}{2} g h^2 \mathbf{I}\right) &= -g h \nabla z - g n^2 \lvert \mathbf{u} \rvert \mathbf{u} / h^{1/3} \quad \left[ + \nabla \cdot (\nu_t h \nabla \mathbf{u}) \right]
\end{aligned}
```

A cell-centred finite-volume method on arbitrary polygons. The state is the
cell volume (`state.volume`) and the cell discharge $`(hu, hv)`$ (`state.qvec_u/v`),
so rainfall, inflows and the outflow accounting are those of the other
solvers.
- **HLLC flux** (Toro 2001) in each face's normal–tangential frame, with the
  two-rarefaction wave-speed estimate and the dry-bed limits. The face normal
  is the true normal of the shared polygon side. (HLLC rather than HLL: HLL
  smears the tangential velocity across the contact wave, a numerical
  viscosity on exactly the lateral momentum exchange the solver should
  resolve.)
- **Hydrostatic reconstruction** (Audusse et al. 2004) at the face bed
  $`z_f = \max(z_{iL}, z_{jR})`$, with each side's face bed $`z_{iL} = \eta_{iL} - h_{iL}`$ taken
  from the reconstructed states ($`z_i`$ at first order) and the centred bed
  source $`\tfrac{1}{2} g (h_{iL} + h_i)(z_{iL} - z_i)`$ — the second-order scheme of Audusse et
  al. (2004, §4). An edge sill above both cell beds also bounds $`z_f`$. This
  keeps depths non-negative and a lake at rest exactly at rest. Each cell's
  pressure correction is taken relative to its own $`\tfrac{1}{2} g h_i^2`$, so the balance
  holds even where the polygon's face normals don't close exactly (spherical
  cells).
- **Order 2** (default; `--swe-order 1` for first order): MUSCL with
  weighted-least-squares gradients of $`\eta`$, $`h`$, $`u`$ and $`v`$ and the Barth–Jespersen
  limiter (the face depth comes from $`h`$'s own limited reconstruction, so it
  stays within the neighbours' depths); first order next to dry cells;
  SSP-RK2 (Heun) in time. First order is not a reference: on Carlisle it
  stores 25–40% more than order 2, and it cannot carry thin sheet flow over
  a slope (velocities 37–67% low) (§15.10).
- **Friction:** Manning, semi-implicit in each stage with $`\lvert q \rvert`$ from the
  stage's start, $`q \leftarrow (q + \Delta t \, F)/(1 + \Delta t \, g n^2 \lvert q_0 \rvert / h^{7/3})`$, so that its fixed
  point is exactly Manning's normal flow; $`n`$ is the cell's own.
- **Eddy viscosity** (`--swe-viscosity C_E`, default 0 = off):
  $`\nu_t = C_E \, h \, u_*`$, with $`u_* = \sqrt{g} \, n \lvert u \rvert / h^{1/6}`$, as a face-based momentum
  diffusion ($`n`$ at a face: the harmonic mean of the two cells', §11.5). Typical rivers: 0.1–0.6.
- **Wet/dry:** a cell is dry below 10⁻⁶ m (no momentum); velocities are
  desingularised, $`u = q h / \max(h^2, (10^{-3}\,\text{m})^2)`$. A negative volume after an
  update is clamped to zero and the volume added is counted and reported.

### 10.2 Boundaries

- Closed: a reflecting wall.
- Open (ZeroGradient): transmissive for outflow, and a wall where the flow at
  the face points inwards, so an open boundary is outflow-only as in the
  other solvers. FixedWSE / FixedQ (not yet implemented) fall back to it.
- Critical: outflow at least at critical speed.

Outflow volume goes to the run's removed volume, so the mass balance closes
(§11.4).

### 10.3 Time step and sources

$`\Delta t = C \cdot \min_i A_i / \sum_f w_f s_f`$, with $`s_f = \lvert u \rvert + \sqrt{g h}`$ of the faster of the
face's two cells (a boundary face: the cell's own) — the per-cell condition
for positivity of the first-order scheme ($`C \le 1`$; `--courant`, default 0.7) —
plus the explicit limit of the eddy viscosity. Sources enter over the
sub-steps (`--source-order mid`, the default since 0.29.0): the run loop forms
the step's dose $`Q \Delta t`$ per cell, and each sub-step of length $`\tau`$ adds the
share $`\tau / \Delta t`$ of it after its own update (`_swe_dose_k!`), so the faces
never see a dose larger than their own sub-step's. `pre` adds the whole dose
before the step; `post` is not available. Because the run loop chooses $`\Delta t`$
before the sources are added, a large inflow can put metres of water into a
dry cell the step was not sized for, so `step_swe!` re-checks the limit on
the current state and sub-steps as needed: the run loop's $`\Delta t`$ is a target, never a
stability constraint. The source-aware bound of §5 (`--dt-source on`, with
$`\ell = A/P`$) keeps that target from taking in a whole `--dt-max` of the sources
at once on dry ground. There is no 0.1 s floor.

### 10.4 Evidence and cost

Verification (`test/test_swe_reference.jl`, A5 and Cartesian; §15.10): a lake
at rest over an island stays at rest to round-off; closed sloshing conserves
mass to round-off; the Stoker dam break converges (L1 depth error 0.0094 →
0.0042 at order 2 as the grid halves); the Ritter dry-bed front is within 5%;
uniform Manning flow at 1 m holds normal depth and velocity (A5 0.14% / 0.4%,
Cartesian 0.05% / 0.15%); thin sheet flow at 2 cm (Cartesian 0.04% / 0.1%, A5
within 8%); a rained 0.1% plane matches the kinematic steady state within
1–3 mm. A circular dam break on A5 and on a Cartesian grid of the same cell
area is equally accurate to within about 10% (A5 slightly less isotropic).

On Carlisle the solver converges in its own numerical parameters: storage at
6 h is the same at Courant 0.7 and 0.35 (rms depth difference 0.2 cm on A5)
and with `--swe-viscosity 0.3`; on 40 / 20 / 10 m Cartesian grids it stores
3.154 / 2.331 / 2.107 Mm³ (extrapolated about 2.03 Mm³) (§15.10). The 5 m SWE
run of `carlisle_peak_fine` is the Carlisle benchmark (§15.14). Its head loss
at an abrupt constriction is physical (`channel_constriction`), but on a
channel oblique to a raster-aligned grid the staircase of rasterised banks
costs it head at every step (+0.22–0.85 m for a 15 m channel at 5 m cells,
`oblique_channel`; §15.16).

Cost: about 5–10× the time steps of standard flow (the step is bounded by
$`\lvert u \rvert + \sqrt{g h}`$ summed over the faces; 8× on Carlisle at 20 m); on the GPU the
10 m Cartesian Carlisle reference (146 000 cells) took 36 minutes
(§15.10). `--precision float32` is available on the device backends.

---

## 11. Boundaries, Sources and Mass Balance

### 11.1 Boundary types

Every polygon side that is not shared with another cell is a domain-edge
side with a boundary condition: open (`ZeroGradient`, the default), closed
(`--closed-boundaries`, or per segment), or critical, set per segment from a
GeoJSON file (`--bc-file`). FixedWSE and FixedQ are parsed but not yet
implemented and behave as open. Open boundaries are **outflow-only**: a ghost
level above the cell's blocks the face, so the domain never draws water from
outside.

### 11.2 Open-boundary outflow (`--open-boundary normal`, default)

A ghost cell beyond the side (at twice the distance from the cell centre to
the side's midpoint) is given a level $`\eta_g`$, and the outflow is the local-inertial
face flux (§1, two-point over the ghost distance, with component friction,
the Froude cap, the boundary cell's Manning $`n`$ and the side's own stored
discharge as momentum) between the cell and the ghost:

- **Open, normal depth** (since 0.3.0): $`\eta_g`$ continues the *bed* slope from
  the inward neighbour at the boundary cell's own depth — the neighbour's
  level is taken as $`z_{\text{nb}} + (\eta_i - z_i)`$ — so the outflow is a free outflow at
  normal depth (zero gradient of depth, as the SWE transmissive boundary). On
  a rained 0.1% plane the last 250 m before the outlet hold 0.099 m (A5) and
  0.095 m (Cartesian) against a kinematic 0.097 m; the 0.2.x boundary ponded
  to 0.22 and 0.13 m (§15.11; tests T-BC11, T-BC12 in
  `test/test_open_boundary.jl`).
- **SGS:** the outflow uses the R–A kernel on the side's own face table (the
  DEM profile along the side), with the critical-flow cap (§9.2); the slope
  is that of the local valley floor (`_thalweg_slope`: the lowest ground
  leading to the lowest boundary cell within five cell sizes, at least
  10⁻⁴), because the slope between two cells' mean elevations is dominated by
  sub-grid relief.
- **Cell size:** the extrapolation needs only the two centres apart
  ($`L > 0`$). Until 0.25.0 it needed them more than 1 m apart, and on a finer
  mesh every open side fell back to the flat level, which gives no outflow
  at all: the 1 m Carlisle mesh (0.998 m) let no water out (§15.18; test
  T-BC13).
- **Critical:** $`\eta_g = z_s + \tfrac{2}{3}(\eta_i - z_s)`$.
- **Limit:** the outflow of a step is at most the boundary cell's volume
  (`--boundary-limiter positivity`, §6.4).

`--open-boundary legacy` keeps the pre-0.3.0 extrapolation, which took the
water slope from the most outward neighbour (one along the boundary): zero
head at a uniform outlet and a spurious outflow through the sides of narrow
domains.

### 11.3 Sources and their order

Rainfall (`--rainfall`, uniform), point injections and localised rain
(`--injection-point`, `--rainpoint`), and inflow hydrographs
(`--inflow-point` CSV files, or LISFLOOD-FP `.bci`/`.bdy` with
`--inflow-bci`) add volume to cells each step; an inflow point goes to the
cell nearest its coordinates.

`--source-order` decides when within a step; the default for every flow
model is `mid` (since 0.29.0):

- `mid`: after the face fluxes are computed and before the positivity limit
  and the continuity update. The faces' discharges come from the levels and
  momentum at the start of the step (§1); the step's dose
  $`Q \Delta t`$ is then in the cell when the positivity limit (§6.2) decides how
  much the cell can give, and the update adds it with the face volumes. This
  is the order of LISFLOOD-FP 8.3, whose `UpdateH` adds point sources to the
  depth after the flows and before the volume check. SWE has no positivity
  limit: there the step's dose enters over its sub-steps (§10.3), each taking
  the share of its length.
- `pre`: before the face fluxes. A large inflow into a small cell lifts the
  level its faces see by $`Q \Delta t / A`$; the faces drive the whole dose out
  and their momentum overshoots, the positivity limit then empties the cell,
  and the cycle repeats every step. The source cell is dry in every output
  frame: 60 m³/s into a 10 m cell of a flat, closed square leaves it at
  0.00 m against 0.44 m around it (test O1, `test/test_source_order.jl`).
  Under SGS the same lift, with the adaptive $`\Delta t`$, seeded a checkerboard (§9.6).
- `post`: after the flux update, the depths of the dosed cells brought up to
  date (`_apply_sources_post!`). The faces see the level after the whole
  previous step. SGS levels are within 1 mm of `mid` (test S10,
  `test/test_sgs_general.jl`). Not available for SWE, whose sub-steps need
  the dose inside the step.

300 m³/s into one 5 m cell of `channel_constriction` (standard flow; depth
of the source cell and the mean of its ring, 60 s frames from 2 h):

| order | source cell (mean / sd) | ring | steps |
|---|---|---|---|
| `pre` | 0.000 m | 2.989 m | 21,661 |
| `post` | 5.638 m | 2.989 m | 30,137 |
| `mid` | 3.286 / 0.31 m | 2.983 m | 23,066 |
| `mid`, `--source-spread 5` | 2.991 / 0 m | 2.986 m | 21,656 |

`mid` holds the head that drives $`Q`$ out through the cell's faces at the
Froude limit (about 3.3 m here); `post` holds the whole last dose on top of
it. Over a shallow ring the `mid` cell still swings: in O1 (ring 0.2–0.4 m)
it moves between 0 and about 1.2 m from frame to frame and is dry in a few
of them. `mid` damps the cycle without removing it in every case; a
footprint over several cells (`--source-spread`, `--source-area`; USER_GUIDE
§4.4) removes it. Volumes and the mass balance are the same in every order.

Before 0.29.0 standard flow and SWE used `pre` and SGS `post`
(`LEGACY.md §H11.3`); `--rerun` and `--restart` of an older output keep the
order it was run with.

### 11.4 Mass balance

Every face exchange is applied to both cells with the same number, so the
interior update is exactly conservative; positivity scaling (§6.2), the $`\eta`$
filter (§8.1) and the momentum damping (§8.3, divergence-free) keep it so.
Open-boundary outflow is accumulated in the run's removed volume, and the
run reports the balance

```math
\text{error} = \text{volume added by sources} - \text{volume in the domain} - \text{volume removed}
```

(and, for SWE, any volume added by clamping a negative cell). A `max(0, …)`
floor on cell volumes is a last-resort guard that should not bind.

*Lake at rest and mass on every mesh family* (`test/conservation_lib.jl`,
`test/test_conservation_families.jl`; the fourteen ~40 m meshes of §7.2, every
boundary closed, Courant 0.7). A still surface over an uneven bed with a dry
island stays at rest under `--scheme recommended`: after 200 steps the level
has moved by at most 7e-15 m, no face carries more than 9e-11 m²/s and the
island stays dry. In 500 steps of sloshing (the surface tilted by ±0.2 m, the
shoreline moving over the island) the stored volume is unchanged to 7e-16
relative and no cell goes negative, under every scheme. `--scheme v0.2` keeps
the lake to 5e-15 m except on jittered Voronoi cells (4e-6 m, which the
$`\eta`$ filter removes); `--scheme legacy` loses it on triangles (§5).

### 11.5 Bed roughness: Manning's n per cell and per face

**Per cell** (`--friction-sampling harmonic`, default). A raster of Manning's
$`n`$ (`--friction`) gives each cell the area-weighted harmonic mean of the
pixels it covers (Wilson and Atkinson 2007, eq. 5):

```math
n_i = \frac{A_i}{\sum_p a_{ip} / n_p}, \qquad A_i = \sum_p a_{ip}
```

with $`a_{ip}`$ the exact area of pixel $`p`$ inside cell $`i`$, measured in the
raster's CRS (`mesh/RasterCells.jl`, the operator `--start-depth` uses).
Pixels that are nodata, NaN or not positive drop out of both sums, so a cell
the raster covers in part takes the mean over the covered part, and a cell
with no valid pixel takes `--manning-n`. A cell whose valid pixels hold one
value gets that value exactly. In friction-dominated uniform flow the
discharge of a strip of bed is proportional to $`1/n`$, so the harmonic mean is
the single $`n`$ that passes the flow of the pixels side by side across the
cell; a sample at the cell centre (`--friction-sampling centroid`, the raster
interpolated bilinearly between pixel centres, the rule before 0.12.0) sees
one point of the land cover. The mesh's own `friction` column — saved when a
mesh is generated with `--friction`, see `USER_GUIDE.md` §3.3 — is used the
same way; `--friction` replaces it. The $`n`$ each cell used is written to the
output (`/mesh/manning_n`).

**Per face** (`--friction-face harmonic`, default). A face between cells $`i`$
and $`j`$ takes

```math
n_f = \frac{2}{1/n_i + 1/n_j}
```

and exactly $`n_f = n_i`$ when $`n_i = n_j`$ (in floating point $`2/(2/n)`$ is not always $`n`$), so runs
with uniform $`n`$ are bit-identical to those before 0.12.0. It is the $`n`$ of
uniform flow through the two half-paths from centre to centre in series, and
the same rule in every flow model: the standard face flux (§1), the SGS face
(§9.2) and the SWE eddy viscosity (§10.1). SWE friction itself is
cell-centred and uses the cell's own $`n_i`$, consistent with the per-cell value
above. A boundary (ghost) face takes its cell's $`n`$. `--friction-face legacy`
keeps each model's rule before 0.12.0: the smaller of the two values in
standard flow, the arithmetic mean in SGS and in the SWE eddy viscosity
(`LEGACY.md` §H11.5).

---

## 12. Velocity Output

Velocities are diagnostics: no physics reads them, and they are computed only
for the steps that are written or shown, which changes no result.

- **Standard and SGS:** the cell discharge vector is reconstructed from the
  face discharges by the same weighted least squares as §7.3 (unit discharge
  $`q_f`$; SGS: $`Q_f/w_f`$), exact for a uniform discharge field on any polygon
  mesh, and divided by the cell depth: $`(u, v) = \mathbf{q}_i / h_i`$ (east, north),
  speed $`\sqrt{u^2 + v^2}`$. Zero below 0.01 m depth. Boundary cells have no
  observation on their domain-edge sides, so their velocity is less accurate.
- **SWE:** $`u = q/h`$ from the cell's own discharge (desingularised, §10.1).

They are written as `velocity`, `vel_u`, `vel_v` (`docs/DATA_FORMATS.md`).
Per-cell velocity *direction* is a noisy diagnostic near wet/dry fronts,
where the local front-normal dominates; integrated quantities (e.g. the
north/south volume asymmetry on a planar slope) are the reliable measures of
directional bias. History: `LEGACY.md §H10`.

---

## 13. References

- Audusse, E., Bouchut, F., Bristeau, M.-O., Klein, R., Perthame, B. (2004).
  A fast and stable well-balanced scheme with hydrostatic reconstruction for
  shallow water flows. *SIAM Journal on Scientific Computing* 25(6),
  2050-2065.
- Barth, T.J., Jespersen, D.C. (1989). The design and application of upwind
  schemes on unstructured meshes. AIAA paper 89-0366.
- Bates, P.D., Horritt, M.S., Fewtrell, T.J. (2010). A simple inertial
  formulation of the shallow water equations for efficient two-dimensional
  flood inundation modelling. *Journal of Hydrology* 387(1-2), 33-45.
- Cozzolino, L., Varra, G., Cimorelli, L., Pianese, D., Della Morte, R. (2021).
  Friction decoupling and loss of rotational invariance in 2D flooding models.
  *Advances in Water Resources* 152, 103919.
  https://doi.org/10.1016/j.advwatres.2021.103919 (preprint: arXiv:2009.11188)
- Chanson, H. (2009). Development of the Bélanger equation and backwater
  equation by Jean-Baptiste Bélanger (1828). *Journal of Hydraulic
  Engineering* 135(3), 159-163.
  https://doi.org/10.1061/(ASCE)0733-9429(2009)135:3(159)
- de Almeida, G.A.M., Bates, P., Freer, J.E., Souvignet, M. (2012). Improving
  the stability of a simple formulation of the shallow water equations for
  2-D flood modeling. *Water Resources Research* 48, W05528.
- de Almeida, G.A.M., Bates, P. (2013). Applicability of the local inertial
  approximation of the shallow water equations to flood modeling. *Water
  Resources Research* 49(8), 4833-4844. https://doi.org/10.1002/wrcr.20366
- Delestre, O. et al. (2013). SWASHES: a compilation of shallow water analytic
  solutions for hydraulic and environmental studies. *International Journal
  for Numerical Methods in Fluids* 72(3), 269-300. https://doi.org/10.1002/fld.3741
- Jasak, H. (1996). *Error analysis and estimation for the finite volume
  method with applications to fluid flows.* PhD thesis, Imperial College
  London.
- Kernkamp, H.W.J., van Dam, A., Stelling, G.S., de Goede, E.D. (2011).
  Efficient scheme for the shallow water equations on unstructured grids with
  application to the Continental Shelf. *Ocean Dynamics* 61(8), 1175-1188.
  https://doi.org/10.1007/s10236-011-0423-6
- Moukalled, F., Mangani, L., Darwish, M. (2016). *The Finite Volume Method
  in Computational Fluid Dynamics.* Springer.
- Neal, J., Schumann, G., Bates, P. (2012). A subgrid channel model for
  simulating river hydraulics and floodplain inundation over large and data
  sparse areas. *Water Resources Research* 48, W11506.
- Nguyen, M., Wilson, M.D., Lane, E.M., Brasington, J., Pearson, R.A. (2025).
  Quantifying uncertainty in flood predictions in fixed Cartesian flood model due
  to arbitrary conventions in grid alignment. *Water Resources Research* 61(5),
  e2024WR038919. https://doi.org/10.1029/2024WR038919
- Perot, B. (2000). Conservation properties of unstructured staggered mesh
  schemes. *Journal of Computational Physics* 159(1), 58-89.
- Stelling, G.S., Duinmeijer, S.P.A. (2003). A staggered conservative scheme
  for every Froude number in rapidly varied shallow water flows.
  *International Journal for Numerical Methods in Fluids* 43(12), 1329-1354.
  https://doi.org/10.1002/fld.537
- Thacker, W.C. (1981). Some exact solutions to the nonlinear shallow-water
  wave equations. *Journal of Fluid Mechanics* 107, 499-508.
- Toro, E.F. (2001). *Shock-Capturing Methods for Free-Surface Shallow
  Flows.* Wiley.
- Volp, N.D., van Prooijen, B.C., Stelling, G.S. (2013). A finite volume
  approach for shallow water flow accounting for high-resolution bathymetry
  and roughness data. *Water Resources Research* 49(7), 4126-4135.
  https://doi.org/10.1002/wrcr.20324
- Weller, H. (2014). Non-orthogonal version of the arbitrary polygonal
  C-grid and a new diamond grid. *Geoscientific Model Development* 7,
  779-797.
- Wilson, M.D., Atkinson, P.M. (2007). The use of remotely sensed land cover
  to derive floodplain friction coefficients for flood inundation modelling.
  *Hydrological Processes* 21, 3576-3586. https://doi.org/10.1002/hyp.6584
- OpenFOAM User Guide, §4.5 Numerical Schemes (non-orthogonality limits).

---

## 14. Mesh Generality

The three solvers run unchanged on any mesh that satisfies the mesh contract
(`docs/MESHES.md`): discrete global grids (A5, H3, IGEO7, ISEA3H, HEALPix,
rHEALPix) and planar meshes (Cartesian, raster-aligned Cartesian, hexagons,
centroidal and jittered Voronoi, rotated Cartesian). What makes that work:

- **Geometry from the polygons.** Face widths, normals, centre distances,
  $`c_f = \cos\theta_f`$, the skewness vectors $`\hat{\mathbf{V}}_f`$, the diamond records, the cell
  lengths $`\ell_i = 4A_i/P_i`$ and the WLSQ weights are all computed from the
  cells' polygons and centres in a local metric frame, with no assumption
  about the number of sides.
- **Mixed valence.** The neighbour count comes from the mesh
  (`state.max_neighbours`, the largest valence: it sizes arrays and, in the
  legacy limiters only, sets the per-face limits). A
  cell is on the domain boundary when it has a polygon side not shared with
  a neighbour, not when it has fewer neighbours than the maximum.
- **SGS tables** have one slot per neighbour, so any valence is supported;
  pixel sampling needs a Cartesian mesh of whole pixel blocks (§9.1).
- **Positivity, the $`\eta`$ filter, the momentum damping and the SWE flux** are
  per face or per cell with no face-count constants. (The 0.1.0 limiters'
  per-edge limits used the face count, `LEGACY.md §H6`, §H11.)

What remains mesh-specific is how well a mesh represents the flow, not
whether the code runs:

- *Non-orthogonality* (A5 ≈ 23° mean, HEALPix's polar-region rhombi 33° at
  51° N) is what the diamond gradient (§7.2) is for; with it, the planar-slope
  north/south asymmetry at 20 h is at most 0.13 on ten families (10⁻⁵ on the
  mirror-symmetric Cartesian and hexagonal meshes) and 0.27 on HEALPix
  (`mesh_families_planar_slope`, TEST_CASES §8).
- *Face directions:* a mesh carries least where its faces line up with the
  flow. On a one-cell-wide channel the regular meshes depend strongly on
  orientation and A5 and HEALPix hardly at all, at about the Cartesian mean
  error (`mesh_families_channel`, TEST_CASES §8); for channels 0.5–4 cells
  wide A5 has no systematic advantage over a Cartesian grid of the same cell
  area (§15.12).
- *Edge orientation:* on A5 the stored orientation of a face (lower to higher
  cell index) is not geometric (§2), which matters only to code that combines
  stored discharges of different faces.
- *Checkerboard:* a square grid's cell graph is bipartite and has the $`2\Delta x`$
  checkerboard mode near the Courant limit; A5's is not (§5, §8.1).
- *Right-triangle meshes (known limitation, 0.10.0):* on `tri-right` meshes
  (uniform or alternating diagonals) a wet-bed shock running along the mesh
  excites a grid-scale face-flux mode under `--scheme recommended`. The face
  discharges on hypotenuses and legs grow to 2–3 times the physical discharge,
  in a column of cells at the front; the wall rows show it first.
  - In a frictionless dam break (10 m | 5 m, closed walls) depths reach 13.7 m
    (uniform) and 23.6 m (alternating) instead of 10 m.
  - Every other family stays at 10.0–10.1 m: Cartesian, rotated Cartesian,
    hexagons, Voronoi, equilateral and Delaunay triangles. Dry-bed fronts are
    clean on all of them.
  - It is not a time-step instability: Courant 0.35 gives 22.3 m.
  - Neither the $`\eta`$ filter nor the momentum damping removes it: a stronger
    $`\eta`$ filter makes it worse, and momentum damping up to 0.5 lowers the peak
    only to 21.9 m.
  - What removes it is anything that ties the face discharges to a cell
    vector: consistent Q-centring with $`\theta = 0.95`$ (§8.2) or the legacy donor
    caps.

  Q-centring is not the default because it is $`\Delta t`$-dependent and, below
  $`\theta \approx 0.96`$, unstable on the square-grid checkerboard (§8.2). Avoid
  right-triangle meshes for flows with strong wet fronts, or run them with
  `--q-centre-theta 0.95`.
  Evidence: Paper 1 notes (Q2), `test/diag_step_spectrum.jl --mesh-file`.

**Open (follow-up).** The right-triangle case shows that one default need not
suit every mesh. Directions recorded for future work:
- **Per-family defaults:** for example Q-centring on right triangles. A mesh
  would carry its family, which it already does for generated meshes (mesh
  metadata, DATA_FORMATS).
- **Dynamic switching:** a damping applied only where a grid-scale mode is
  detected, such as face discharges inconsistent with the cell vector.
- **Mesh analysis kept with the mesh and the output:** valence, non-orthogonality,
  skewness, smallest ℓ and widths (`FA.mesh_quality`), so that a run records the
  geometry it was made on.

A5-specific matters (cell ID schemes, `pya5`) are in `docs/A5_QUIRKS.md`;
mesh generation and the contract in `docs/MESHES.md`. History of the
mesh-backend generalisation and the first Cartesian bias finding:
`LEGACY.md §H14`.

---

## History of the formulations

One line per superseded formulation; the full text is in `LEGACY.md`.
Selectable earlier schemes: `--scheme v0.2` (the 0.2.x defaults) and
`--scheme legacy` (0.1.0).

| Version | Change | LEGACY.md |
|---|---|---|
| 0.1.0 | Original scheme: two-point gradient over $`L \cos\theta`$, component friction, Q-centring $`\theta = 0.9`$ with partners as stored, Froude cap + per-edge volume limiter + per-edge donor cap (Fix A/B/C), CFL from the smallest cell and the 99th-percentile depth. Now `--scheme legacy`. | §H1, §H5, §H6, §H11 |
| 0.1.0 | Three opt-in directional-bias corrections (WLSQ + skewness, diamond, cell-vector momentum), none default; status and recommendations of that release. | §H7, §H7.1–§H7.3, §H8 |
| 0.1.0 | Cartesian backend and the mesh-backend generalisation; a cardinal/diagonal bias on Cartesian grids, consistent with the component-friction bias measured in 0.2.0. | §H14 |
| 0.1.0 | Velocity output as a flux-weighted average of face fluxes (wrong units and frame); replaced by the WLSQ cell vector in 0.2.0. | §H10 |
| 0.1.0–0.9.3 | Document preamble, the governing-equation and two-solver summaries as first written. | §H0, §H1, §H12 |
| 0.2.0 | Default `--scheme recommended`: gradient correction with diamond-wetdry, vector friction, hybrid limiter, local CFL, consistent Q-centring $`\theta = 0.9`$ (standard); vector friction, local CFL, legacy limiter, $`\theta = 1`$ (SGS). SGS table slot-order defect fixed. Now `--scheme v0.2`. | §H15.1–§H15.4 |
| 0.2.1–0.2.4 | Damping diagnostics; $`\Delta t`$-consistency of the limiters and Q-centring; the $`\eta`$ filter and the momentum damping (opt-in). | §H15.5–§H15.9 |
| 0.2.5, 0.2.6 | Full shallow-water reference solver (corrected in 0.2.6: face beds of the second-order reconstruction, friction magnitude). | §H15.10 |
| 0.3.0 | Standard flow $`\Delta t`$-consistent: positivity limiter also at open boundaries, no Q-centring, $`\eta`$ filter 0.05; normal-depth open boundaries (standard and SGS). Current. | §H15.11 |
| 0.3.2 | Straight-channel series, A5 against Cartesian. | §H15.12 |
| 0.5.0 | Default flow model `standard` (was `sgs`); `swe` a full option. | CHANGELOG 0.5.0 |
| 0.6.0 | `--precision float32` on the device backends (standard, swe). | CHANGELOG 0.6.0 |
| 0.7.0 | SGS rewritten: one table per face, 2-D conveyance, flow-path geometry, connectivity, positivity, face-area time-step limit, Courant 0.5. Until 0.6.0: per-cell edge curves averaged between the two cells, donor cap, relief-capped time step. | §H9, §H15.13 |
| 0.8.0 | DEM sampled at pixel centres (was half a pixel off); SGS critical-flow limit; SGS table layout 4. | §H15.14 |
| 0.9.0 | SGS sources added after the flux update (`--source-order post`). | §H15.15 |
| 0.9.2 | SGS tables from the DEM's pixels on block-aligned Cartesian meshes (`--sgs-sampling pixels`). | §H15.16 |
| 0.12.0 | Manning's $`n`$ per cell from a raster by the area-weighted harmonic mean (was: interpolated at the cell centre); per face the harmonic mean of the two cells' in every model (was: the smaller in standard flow, the mean in SGS and in the SWE eddy viscosity). | §H11.5 |
| 0.21.0 | `--precision float32` for SGS on the device backends. | CHANGELOG 0.21.0 |
| 0.29.0 | Sources enter after the face fluxes and before the positivity limit (`--source-order mid`) in every flow model; was `pre` (standard, SWE) and `post` (SGS). | §H11.3 |

---

## 15. Development Record (index)

The results that justified each formulation, recorded as they were obtained
(2026-10 to 2026-12). The full text of each record, with its tables, run
commands and test names, is in `LEGACY.md` under the same number (§H15.x).
"Default" inside a record means the default of its version. Records 15.13–15.17
are still current evidence for SGS and are summarised in §9.7; records 15.10
and 15.11 for SWE and standard flow in §10.4 and §1.

| § | Version | Topic | Finding or change | LEGACY.md |
|---|---|---|---|---|
| 15.1 | 0.2.0 | Vector friction | Component friction biases flow direction on any mesh (up to 12.8° on Cartesian) and refinement cannot remove it; a consistent face gradient (diamond) and vector friction together give exact isotropy in uniform flow (0.00°, conductance 1.000 on A5). | §H15.1 |
| 15.2 | 0.2.0 | Momentum, limiters, CFL on real terrain | On Carlisle, cell-vector and blend momentum checkerboard; the per-edge volume limiter does stabilising work that positivity alone did not (then); the diamond + vector + hybrid + local CFL set is smooth at res 20 where the 0.1.0 scheme is not. | §H15.2 |
| 15.3 | 0.2.0 | Defaults of 0.2.0 | `--scheme recommended` introduced; SGS tables had been read in the wrong slot order (phantom dams), fixed; the diamond gradient adds velocity noise. | §H15.3 |
| 15.4 | 0.2.0 | Q-centring on A5 | Two partners in three are oriented against the edge on A5, so Q-centring as written is a $`\Delta t`$-dependent resistance (twice the Cartesian storage); consistent Q-centring fixes it; $`\theta = 1`$ alone checkerboards (diamond operator not symmetric). | §H15.4 |
| 15.5 | 0.2.0 | Round-off | Standard flow amplifies round-off to centimetres in deep channels (SGS does not); compare runs through integral quantities. | §H15.5 |
| 15.6 | 0.2.1 | Damping diagnostics | Linear stability of the full step; Q-centring $`\theta = 0.9`$ unstable on a square grid at Courant 0.7; discrete switches are the main source of twin-run divergence; storage changes systematically with the Courant number. | §H15.6 |
| 15.7 | 0.2.2 | Limiter activity, $`\Delta t`$-consistency | The Courant sensitivity comes from three $`\Delta t`$-scaled terms (Q-centring, per-edge volume limiter, donor cap, also at the boundary); without them A5 and SGS converge in $`\Delta t`$ (storage within 0.1%). | §H15.7 |
| 15.8 | 0.2.3 | $`\eta`$ filter | A conservative free-surface filter in physical units damps the grid modes, raises the stability limit, keeps $`\Delta t`$-convergence and exact conveyance, and makes Cartesian runs reproducible at round-off. | §H15.8 |
| 15.9 | 0.2.4 | Momentum damping | A divergence-free vertex-circulation damping removes the velocity noise but is an eddy viscosity with a first-order effect on storage (+2–25%). | §H15.9 |
| 15.10 | 0.2.5 / 0.2.6 | SWE reference | HLLC / hydrostatic reconstruction / MUSCL + SSP-RK2 solver verified and $`\Delta t`$- and resolution-convergent; the $`\eta`$-filter scheme is the closest local-inertial configuration to it; momentum damping and the 0.2.x scheme move away from it. | §H15.10 |
| 15.11 | 0.3.0 | Defaults of 0.3.0 | $`\Delta t`$-consistent standard scheme and normal-depth open boundaries; 0.99× / 1.25× the reference's storage (Cartesian / A5), within 4% at 40–10 m. | §H15.11 |
| 15.12 | 0.3.2 | Channels, A5 against Cartesian | A5 has no systematic advantage for narrow channels at a given cell area; it has its own preferred directions. | §H15.12 |
| 15.13 | 0.7.0 | SGS conveyance | SGS's 2.5× storage at the Carlisle peak was conveyance (frozen overbank tables, the donor cap), not storage; the rewrite matches the analytic strip within centimetres. | §H15.13 |
| 15.14 | 0.8.0 | DEM registration, critical-flow limit | DEM samples moved to pixel centres; SGS faces capped at critical flow; 5 m SWE becomes the Carlisle benchmark; SGS closest to 5 m local-inertial, short of 5 m SWE. | §H15.14 |
| 15.15 | 0.9.0 | SGS checkerboard | Sources added before the fluxes, with the adaptive $`\Delta t`$, seeded a checkerboard at inflow cells; adding them after the flux update makes every mesh family smooth. | §H15.15 |
| 15.16 | 0.9.2 | Geometry, grid, equations | SGS's volumes are exact (pixel tables); its gap to 5 m SWE is the head lost at constrictions, which needs convective momentum or form losses. | §H15.16 |
| 15.17 | 0.17.0 | SGS round-off checkerboard; deterministic meshes | On rHEALPix the flow-path geometry, taken at each cell's own level, let a nearly empty sub-grid pit swing the global time step every few steps, which pumped weakly damped modes into a checkerboard decided by round-off; taken at the face's flow level, Δt is steady and every perturbed bed stays smooth. Coordinate operations evaluated in Julia make a mesh the same on every CPU. | §H15.17 |
| 15.18 | 0.25.0 | The 1 m Carlisle checkerboard | On cells 1 m apart open sides let no water out (a fixed 1 m guard in the ghost level), the domain filled to 8.8 m and the 0.1 s floor on Δt ran the step at Courant 0.93, above the limit (0.85–0.9); a checkerboard began in the deepest water at the closed edge and spread 4 km to the inflow. Open sides now drain on any cell size; `--dt-floor` warns and can be switched off. | §H15.18 |
