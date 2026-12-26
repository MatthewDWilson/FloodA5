# FloodA5 — Legacy formulations and development record

The other documents describe FloodA5 as it is now (0.9.8). This one keeps what they no longer carry: the full
description of earlier formulations, defaults and layouts, superseded results, and the development record behind
the current choices (above all `HYDRAULICS.md` §15, whose sections 15.1–15.18 are here in full as §H15.1–§H15.18).

Each part holds the material moved out of one document, under an ID that begins with that document's letter:
H — HYDRAULICS.md, M — METHODS.md, G — MESHES.md, Q — A5_QUIRKS.md, U — USER_GUIDE.md, A — ARCHITECTURE.md,
T — TEST_CASES.md, D — DATA_FORMATS.md, V — GLOBE_VIEWERS.md, R — README.md. The documents refer to it as
"LEGACY.md §H15.4". Each section says which versions it applies to and where it came from; its text is kept as
it was written, so section numbers, flag names and figures inside it are those of its own time. For what
changed in each version, see `CHANGELOG.md`.

This file is meant to grow: when a formulation is superseded, its full description moves here and the current
document keeps a line pointing to it.

## Contents

- **H — material from HYDRAULICS.md**
  - H0 About the 0.9.3 document (0.1.0–0.9.3)
  - H1 Governing equation as first documented (0.1.0–0.9.3 text)
  - H5 The CFL time step before the local CFL (0.1.0 default; `--cfl-mode legacy`)
  - H6 Stability limiters of the 0.1.0 scheme (0.1.0 default; `--limiter legacy`)
  - H7 Directional bias: the three corrections as first presented (0.1.0)
  - H7.1 Correction 1: WLSQ gradient and skewness term (0.1.0; `--face-flux-method legacy`)
  - H7.2 Correction 2: diamond face-flux reconstruction (0.1.0; default with the wet/dry fallback since 0.2.0)
  - H7.3 Correction 3: cell-vector momentum (0.1.0; an option)
  - H8 Status and recommendation of 0.1.0 (superseded in 0.2.0)
  - H9 The SGS scheme up to 0.6.0 (pointer)
  - H10 Velocity computation (0.1.0 text)
  - H11 Mass balance and the per-edge donor cap (0.1.0 default; `--limiter legacy`)
  - H11.3 Source order before 0.29.0 (0.1.0–0.28.x; `--source-order pre`, SGS `post`)
  - H11.5 Manning's n per cell and per face before 0.12.0 (0.1.0–0.11.x; `--friction-sampling centroid`, `--friction-face legacy`)
  - H12 Two-solver architecture summary (0.1.0–0.9.3 text)
  - H14 Mesh-backend generalisation and the Cartesian directional-bias finding (0.1.0)
  - H15 The development record (0.2.0–0.9.2)
  - H15.1 Vector friction (0.2.0)
  - H15.2 Momentum, limiters and CFL on real terrain (0.2.0)
  - H15.3 Defaults of 0.2.0 and the checks behind them (superseded in 0.3.0)
  - H15.4 Q-centring on A5 (0.2.0; consistent Q-centring the default 0.2.0–0.2.6, off since 0.3.0)
  - H15.5 Sensitivity to round-off (0.2.0)
  - H15.6 Damping diagnostics (0.2.1)
  - H15.7 Limiter activity and Δt-consistency (0.2.2)
  - H15.8 Δt-consistent damping: the η filter (0.2.3; default C_s = 0.05 since 0.3.0)
  - H15.9 Δt-consistent momentum damping (0.2.4; an option, off by default)
  - H15.10 A full shallow-water reference solver (0.2.5; corrected in 0.2.6)
  - H15.11 Defaults in 0.3.0
  - H15.12 Channel representation: A5 against Cartesian (0.3.2)
  - H15.13 SGS conveyance (0.7.0)
  - H15.14 DEM registration and the SGS critical-flow limit (0.8.0)
  - H15.15 The SGS checkerboard: sources and the adaptive time step (0.9.0)
  - H15.16 What separates SGS from the 5 m runs: geometry, the grid, the equations (0.9.2)
  - H15.17 The SGS round-off checkerboard on rHEALPix: the flow path at the face's level; deterministic meshes (0.17.0)
  - H15.18 The 1 m Carlisle checkerboard: closed open sides and the Δt floor (0.25.0)
- **M — material from METHODS.md**
  - M1 The A5 pentagonal grid as the model's basis (≤ 0.7.0; presentation superseded from 0.7.1)
  - M2 A5 mesh generation as first described (≤ 0.8.x documentation)
  - M3 Sub-grid sampling pre-processing (≤ 0.6.0; replaced in 0.7.0)
  - M4 Flow routing equations as written for the uncorrected kernels (0.1.x; SGS form to 0.6.0)
  - M5 Stability fixes of the 0.1.x scheme (superseded in 0.2.0–0.3.0)
  - M6 Directional bias and its corrections: status before 0.2.0
  - M7 Boundary conditions and the adaptive time step as described up to 0.2.x
  - M8 Manning's roughness per edge, as stated to 0.9.3
  - M9 Friction as described up to 0.11.x (superseded in 0.12.0)
- **G — material from MESHES.md**
  - G1 Plan of the mesh-family work (0.7.1–0.9.3)
  - G2 A raster's nodata pixels as inert cells (0.2.0–0.10.x default; `--keep-nodata` since 0.11.0)
  - G3 Coordinate operations chosen per point (to 0.12.x; `--crs-op per-point` since 0.13.0)
  - G4 Pinned coordinate operations evaluated by PROJ (0.13.0–0.16.x; `--crs-eval proj` since 0.17.0)
- **Q — material from A5_QUIRKS.md**
  - Q1 The dual-sublattice bug and its first fix (2026-03; pya5 0.x)
  - Q2 Parent–child relationship and multi-resolution (AMR) plans ("Phase 3"; never implemented)
  - Q3 Superseded wording and code sketches in A5_QUIRKS.md §2–§6 (to 0.9.3)
- **U — material from USER_GUIDE.md**
  - U2 Thread count for mesh generation: the full note (written for 0.2.x; still the advice in 0.9.3)
  - U3.3 The friction raster as described up to 0.11.x (superseded in 0.12.0)
  - U3.5 The order of the boundary inputs up to 0.17.x: `--closed-boundaries` last (superseded in 0.18.0)
  - U4.3a Directional-bias correction options, as first documented (0.2.x–0.3.0; superseded by the `--scheme` defaults in 0.3.0)
  - U5 Worked examples written for the defaults before 0.5.0 (0.1.x–0.4.x)
  - U8 Performance notes written before 0.7.0 (0.1.x–0.6.x)
  - U9 Troubleshooting entries that no longer describe 0.9.3 (formerly USER_GUIDE.md §9)
- **A — material from ARCHITECTURE.md**
  - A1 Directional-bias correction as the main extension point (0.1.0–0.2.x; superseded by the `--scheme` defaults in 0.3.0)
  - A2 FloodModel.jl, A5Grid.jl, DiamondFlux.jl and flow2d.jl as described up to 0.2.x (superseded by the kernel restructuring of 0.2.0 and the compute backends of 0.3.1)
  - A3 Python bridge details for A5 meshes (written for pya5 0.x; formerly §5)
  - A4 FlowState, EdgeList and SGSTable as listed until 0.9.3 (the directional-bias grouping)
  - A5 Test files and diagnostic scripts of the directional-bias investigation and the Cartesian branch (0.1.x–0.4.x; formerly §7)
  - A6 Analysis scripts moved onto the analysis module (0.4.1)
  - A7 GPU against CPU on Carlisle res 18, as measured in 0.3.x (SGS timing superseded by the 0.7.0 SGS rework)
- **T — material from TEST_CASES.md**
  - T1.1 Point-spread circularity benchmark run by hand (0.1.x; superseded by the `point_spread` case, 0.4.2)
  - T1.2 Expected results of the uncorrected configuration (0.1.x)
  - T1.3 Comparison with rectangular grids (2026-09, before 0.2.0)
  - T2.1 `planar_embankment`: SGS results of 0.6.0 and 0.7.x, and where the water crosses (0.6.0–0.7.x)
  - T2.2 `planar_slope`: results with older schemes and source positions (0.1.x–0.3.0)
  - T2.3 `sgs_strip`: SGS in 0.6.0, and what the case found in 0.5.1 (0.5.1–0.6.0; fixed in 0.7.0)
  - T2.4 `planar_wall`: results up to 0.6.0, the 0.7.0 fix, and a wall on a face (0.6.0–0.7.1)
  - T3.1 Carlisle run by hand: the 5-day event (0.1.x; superseded by the registry cases, 0.4.2)
  - T3.2 Carlisle at resolution 20 (FOSS4G 2026 paper; 0.1.x)
  - T3.3 Carlisle expected results and performance notes (0.1.x)
  - T3.4 Carlisle registry values before 0.8.0, and SGS before 0.8.0 (0.4.1–0.7.1)
  - T4 Synthetic DEM SGS validation (2026-06, before 0.1.0; superseded by §2a and §2d)
  - T5 Cartesian backend validation: purpose (2026-09, before 0.2.0)
  - T5.1 Cartesian mesh correctness, `test/audit_cartesian_geometry.jl` (2026-09)
  - T5.2 Flat-terrain point spread, cardinal against diagonal isotropy (2026-09, 0.1.x numerics)
  - T5.3 Sloped-DEM planar symmetry on a Cartesian grid (2026-09, 0.1.x numerics)
  - T5.4 Boundary-proximity check, `test/check_boundary_proximity.jl` (2026-09)
  - T6 Mesh families: the generators as first documented (0.2.0–0.8.1)
  - T8.1 `mesh_families_carlisle`: the SGS checkerboard before 0.9.0 (0.8.1–0.8.16)
- **D — material from DATA_FORMATS.md**
  - D1 SGS table layouts 1–3 (≤ 0.7.1; refused since 0.8.0)
  - D2 Cell elevations sampled half a pixel off (≤ 0.7.1)
  - D3 A5 cell-ID schemes and mesh migration (0.2.0)
  - D4 HDF5 output format 1 (≤ 0.3.x; superseded by format 2 in 0.4.0)
  - D5 Superseded details of output values (0.2.0, 0.4.2)
  - D6 Web viewer protocol version 1 (≤ 0.8.2; replaced by version 2 in 0.8.3)
- **V — material from GLOBE_VIEWERS.md**
  - V1 Viewer problems since fixed (0.8.3–0.8.16)
- **R — material from README.md**
  - R1 Why the 0.3.0 defaults (README "Solvers", 0.3.0–0.9.3)
  - R2 Results from earlier versions (README warning, 0.3.0–0.9.3)
  - R3 Known limitations as listed up to 0.9.3
  - R4 Roadmap: work completed (README "Development Roadmap", 0.3.0–0.9.3)
  - R5 A5 resolution guide (README, 0.1–0.9.3)
  - R6 Individual test commands (README "Testing", up to 0.9.3)

---

## H. Material from HYDRAULICS.md

The full text of the hydraulics reference's superseded formulations and of its development record (the results log
§15.1–§15.16), moved here when HYDRAULICS.md was restructured around the current (0.9.3) formulations.

The text below is reproduced as it stood in HYDRAULICS.md at 0.9.3, with only a heading and a provenance line added
to each section. Inside it, references to "§15.x" are to the sections now kept here as §H15.x; references to §9.1–§9.4
are to HYDRAULICS.md, where those sections keep their meaning; other "§n" references are to the 0.9.3 HYDRAULICS.md,
whose §1, §5–§8, §10–§12 and §14 are reproduced here as §H1, §H5–§H8, §H10–§H12 and §H14. Option names are those
of the version stated; "default" and "recommended" mean the defaults of that version, not of 0.9.3.

### H0 About the 0.9.3 document (0.1.0–0.9.3)

Formerly the preamble and the closing note of HYDRAULICS.md (written for the 0.1.0 release and not updated since).

_Technical reference for the physics implemented in `FloodModel.jl` and
`surfacewater/flow2d.jl`. Supersedes the 2026-05-12 version of this document,
which predates the stability fixes (§6), the SGS R-A flux path (§9), and all
of the directional-bias correction work (§7–§8). This document reflects the
state of the `directional-bias-reformulation` branch at merge time, plus
targeted updates (§6, §11, new §14) for the `cartesian-formulation` branch's
mesh-backend generalisation (`N_SIDES` → mesh-derived `state.max_neighbours`,
A5 or the new Cartesian backend), including an open directional-bias finding
(§14) directly relevant to §8's own open items._

**Full detail and complete experimental history:** this project's internal
development history retains session-by-session records of the full
derivations, proofs, and negative results this document summarises —
including the dead ends and reversed decisions along the way. These
records are not part of this public release, but are retained internally
and available on request. They are kept rather than discarded precisely
because the negative results and dead ends are as load-bearing for future
development as the things that worked.

### H1 Governing equation as first documented (0.1.0–0.9.3 text)

Formerly HYDRAULICS.md §1, written for the 0.1.0 scheme (two-point gradient over $`L \cos\theta`$). Note: its statement that both solvers take the arithmetic mean of the two cells' Manning n holds for SGS only; standard flow takes the smaller of the two, `min(n_i, n_j)` (`surfacewater/kernels.jl`, `reference_steps.jl`).

Both `step_standard!` and `step_sgs!` use the inertial shallow-water
formulation of Bates, Horritt & Fewtrell (2010), eq. 9, as their default
(uncorrected) flux kernel:

```math
\begin{aligned}
q^t &= \frac{q^{t-\Delta t} - g\, h_{\text{flow}}\, \Delta t\, (\Delta\mathrm{WSE} / L_{\text{eff}})}{1 + g\, h_{\text{flow}}\, \Delta t\, n^2 \lvert q^{t-\Delta t} \rvert / h_{\text{flow}}^{10/3}} \\
Q^t &= q^t \cdot \text{width}
\end{aligned}
```

| Symbol | Units | Description |
|--------|-------|-------------|
| $`q^{t-\Delta t}`$ | m²/s | Unit discharge from previous timestep, signed i→j |
| $`h_{\text{flow}}`$ | m | Flow depth at edge: $`\max(\mathrm{WSE}_i, \mathrm{WSE}_j) - z_{\text{sill}}`$, floored at `HFLOW_THRESHOLD` |
| $`\Delta\mathrm{WSE}`$ | m | $`\mathrm{WSE}_i - \mathrm{WSE}_j`$; positive when cell i is higher |
| $`L_{\text{eff}}`$ | m | $`L \cos\theta`$ (legacy); superseded by the corrected forms in §7–§8 when enabled |
| `width` | m | Shared edge length |
| $`n`$ | $`\text{s}\,\text{m}^{-1/3}`$ | Manning's roughness — arithmetic mean of the two adjacent cells ($`0.5\,(n_i + n_j)`$) for both solvers |
| $`g`$ | m/s² | 9.81 |
| $`Q^t`$ | m³/s | Volumetric flux |

The `10.0/3.0` exponent is deliberately a floating-point literal, not
integer division (`10/3` would evaluate to `3` in some languages, a
confirmed bug class in at least one reference implementation FloodA5 was
checked against).

The SGS solver (`step_sgs!`) uses the same equation with a different `z_sill`
source and a `h_flow` cap (§9) but is otherwise the same formulation, unless
the R-A flux kernel is active (§9.2).

### H5 The CFL time step before the local CFL (0.1.0 default; `--cfl-mode legacy`)

Formerly HYDRAULICS.md §5 "CFL Timestep" (its SGS details were updated for 0.7.0). The local CFL (`--cfl-mode local`) has been the default since 0.2.0. (The all-dry fallback is 60 s, capped by `--dt-max`, in the code.)

**Current formula (wave-speed Courant criterion, both solvers):**

```math
\Delta t = C \, \Delta x_{\min} / \sqrt{g\, h_{\text{cfl}}}, \qquad C = 0.7 \ \text{(Courant number)}
```

- $`\Delta x_{\min} = \sqrt{\min(\text{cell\_area})}`$ across the mesh
- $`h_{\text{cfl}}`$ = the 99th-percentile wet-cell depth (not the absolute maximum —
  a single overfull SGS cell should not dictate the timestep for the whole
  domain)
- SGS (since 0.7.0): the depth is the hydraulic depth $`V/A_{\text{wet}}`$, and a second
  limit follows from the faces' flow areas against the wetted area (§9.4).
  Until 0.6.0 the depth was capped at the cell's terrain range
  ($`z_{\max} - z_{\min}`$), which ignored all water above a cell's highest ground
- Floor: $`\Delta t = \max(\Delta t, 0.1)`$; fallback if the whole domain is dry: $`\Delta t = \Delta t_{\max}`$

This replaced an earlier diffusive-wave formula ($`\Delta t \le 0.5\,\Delta x^2 / (2D)`$),
which is the correct stability criterion for a parabolic diffusion equation
but not for Bates' inertial (hyperbolic) formulation, and was found not to
reliably bound the timestep at realistic depths.

### H6 Stability limiters of the 0.1.0 scheme (0.1.0 default; `--limiter legacy`)

Formerly HYDRAULICS.md §6 "Stability Limiters (Standard Flow)". Fix A (the Froude cap) and Fix C (the stored post-limiter discharge) are still part of the scheme; Fix B (the per-edge volume limiter) and the donor cap were replaced by positivity scaling in 0.3.0 (`--limiter hybrid`, the 0.2.x default, kept Fix B).

Three linked fixes are applied in `_bates_flux_limited` (standard flow
only; see §9 for how SGS handles the equivalent problem):

**Fix A — Froude limiter.** After the Bates kernel is evaluated, `q` is
clamped to $`\pm\left(h_{\text{flow}} \sqrt{g\, h_{\text{flow}}} \cdot \text{FROUDE\_LIMIT}\right)`$, `FROUDE_LIMIT = 0.8`.
Prevents supercritical discharge, which — on a mesh with five independently
evolving `q_prev` values per cell instead of two on a rectangular grid — has
no natural directional damping and can drive a checkerboard oscillation.

**Fix B — Volume limiter.** `q` is further clamped so that
$`\lvert Q\,\Delta t \rvert \le \text{depth\_donor} \cdot \text{width} / \text{vol\_limit\_divisor}`$, i.e. no more than
$`1/\text{vol\_limit\_divisor}`$ of the donor cell's water can leave via any one edge
in a single step. `vol_limit_divisor` defaults to `5.0` (A5's own neighbour
count, i.e. ~20% per edge, unchanged original behaviour) but
`step_standard!` passes `Float64(state.max_neighbours)` explicitly — `4.0`
on the Cartesian backend (`mesh/CartesianGrid.jl`), so the ~20%-per-edge
reasoning reflects each mesh's own actual connectivity rather than an
A5-specific assumption baked into the default. A coarser, cell-level
`DONOR_EDGE_DIVISOR = 10` (A5) / `_donor_edge_divisor(state) =
2×max_neighbours` cap (§11) is retained on top of this as a last-resort
mass-conservation guard; it should rarely bind once Fix A/B are active.

**Fix C — Consistent `q_stored`.** The *post-limiting* unit discharge (not
the raw Bates output) is what gets written to `edges.flux[e]` for use as
`q_prev` on the next step. This was the single largest fix found during
this project's investigation of checkerboarding on the Carlisle domain: the
raw, unlimited Bates `q` was previously stored while the *volume actually
transferred* was independently capped downstream, so the stored momentum
state diverged from what had really moved — a divergence that compounds
every step and, on a 5-edge-per-cell pentagon with no directional damping,
produces a self-sustaining oscillation. Storing the post-limiting value
closes this loop.

All three fixes together eliminated checkerboarding on the Carlisle
domain (standard flow). Full root-cause investigation against a
CAESAR-Lisflood reference implementation is retained in the project's
internal development history (see the note at the end of this document).

### H7 Directional bias: the three corrections as first presented (0.1.0)

Formerly HYDRAULICS.md §7 (introduction), written for 0.1.0, when none of the corrections was the default. Since 0.2.0 the gradient correction with the diamond-wetdry face gradient, and vector friction, are the default; cell-vector momentum is an option.

A5 pentagon edges are generally not perpendicular to the centre-to-centre
vector $`\mathbf{d}`$. The legacy $`L_{\text{eff}} = L \cos\theta`$ scaling (§1) corrects the
*magnitude* of the driving gradient for this but not its *direction* — the
gradient is still implicitly treated as acting along $`\mathbf{d}`$, when the true
face-normal direction $`\hat{\mathbf{n}}`$ differs from $`\mathbf{d}`$ by the non-orthogonality
angle $`\theta`$ (measured on real A5 meshes: mean ~23°, p95 ~37–38°, max ~38° —
comfortably inside the "corrected-scheme-safe" envelope of <=70° cited in
the finite-volume literature, but far from negligible). This produces a
measurable systematic bias: point-source flood fronts are elongated along a
preferred axis rather than circular, and flow on a planar slope deviates
from the analytically correct downslope direction.

**Three independent, opt-in corrections have been implemented and tested to
different degrees. None is the default.** All are controlled by CLI flags
documented in `USER_GUIDE.md` §4.3a. They are validated only for the
standard solver. **Correction (WP0, 2026-10):** earlier versions of this
document said none of them affect the SGS solver. In fact `step_sgs!` does
apply Correction 1 (WLSQ + $`\hat{V}`$, with `--gradient-correction-alpha`) when
`--gradient-correction on` is set, and honours `--q-centre-theta`; only the
diamond method and cell-vector momentum are ignored under SGS. See §9.5.

### H7.1 Correction 1: WLSQ gradient and skewness term (0.1.0; `--face-flux-method legacy`)

Formerly HYDRAULICS.md §7.1. Still selectable; its formula is also the diamond method's fallback on an edge whose vertex values are undefined.

A 2D WSE gradient is reconstructed once per cell per timestep by weighted
least squares over that cell's (up to five) neighbours:

```math
\text{minimise} \quad \sum_k w_k \left[(\mathrm{WSE}_{j_k} - \mathrm{WSE}_i) - \nabla\mathrm{WSE}_i \cdot (\mathbf{x}_{j_k} - \mathbf{x}_i)\right]^2, \qquad w_k = 1/\lvert \mathbf{x}_{j_k} - \mathbf{x}_i \rvert^2
```

The projection matrix depends only on geometry and is pre-computed once at
init (`wlsq_weights`); the per-step cost is one matrix–vector multiply per
cell. At each edge, the corrected driving head is:

```math
\Delta\mathrm{WSE}_n = c\,(\mathrm{WSE}_i - \mathrm{WSE}_j) - \alpha\, L\, (\nabla\mathrm{WSE}_f \cdot \hat{V})
```

```math
\begin{aligned}
c &= \hat{\mathbf{d}} \cdot \hat{\mathbf{n}} = \cos\theta && \text{(face normal oriented so } c \ge 0\text{)} \\
\nabla\mathrm{WSE}_f &= 0.5\,(\nabla\mathrm{WSE}_i + \nabla\mathrm{WSE}_j) && \text{(face-averaged cell gradient)} \\
\hat{V} &= \hat{\mathbf{n}} - c\,\hat{\mathbf{d}} && \text{(tangential remainder of the face normal; } \lvert\hat{V}\rvert = \sin\theta \text{; stored per edge as skew\_x/skew\_y)} \\
\alpha &= \texttt{--gradient-correction-alpha} && \text{(default 1.0)}
\end{aligned}
```

For an orthogonal edge, $`\hat{V} = 0`$, $`c = 1`$, and the formula reduces
exactly to the uncorrected $`\mathrm{WSE}_i - \mathrm{WSE}_j`$ — confirmed backward-compatible.

**Real-mesh finding (multiple development sessions — see the project's
internal development history for the full evidence trail):** at $`\alpha = 1`$
(full correction) combined with per-edge momentum storage, this correction
can overshoot into a *mirrored* directional bias under sustained ponding
against a closed boundary, with a $`\Delta t`$-sensitivity that is V-shaped (best at
an intermediate $`\Delta t`$, not monotonically improving as $`\Delta t \to 0`$) — evidence
of a genuine compounding interaction with the momentum/limiter machinery
(§6), not a simple discretisation-error story. $`\alpha = 0`$ (orthogonal term
only, no tangential correction) is a smaller but stable, non-flipping
effect and is the better-supported setting of the two if this correction
path is used at all.

A real-mesh diagnostic (`test/diagnose_skew_bias.jl`) additionally found a
clean, statistically significant north/south asymmetry in the $`\hat{V}`$
x-component on a long, thin east-west test domain. Direct code inspection
found no logic bug in the orientation/geometry pipeline; the leading
hypothesis is that this reflects a genuine, inherent chirality of the A5
pentagon tiling rather than a software defect, though this has not been
proven and the upstream mesh-generation pipeline (`pya5` vertex ordering)
has not been fully audited — the project's internal development history
has the complete
evidence and open questions.

### H7.2 Correction 2: diamond face-flux reconstruction (0.1.0; default with the wet/dry fallback since 0.2.0)

Formerly HYDRAULICS.md §7.2.

Rather than sharing one cell-centred gradient across all five of a cell's
faces, this constructs a bespoke gradient for *each edge* directly from a
quadrilateral ("diamond") formed by the two adjacent cell centres and the
edge's own two shared vertices:

1. **Vertex reconstruction** (`mesh/DiamondFlux.jl`, `VertexRecord`): each
   mesh vertex's WSE is a fixed, pre-computed weighted least-squares
   combination of the surrounding cells' WSE (3 or 4 cells at ~2:1 ratio
   on real A5 meshes, confirmed by an Euler's-formula argument and direct
   measurement to within 0.2 percentage points on a 16,567-cell mesh).
   Proven exact for constant and linear fields when the stencil is
   non-degenerate ($`k \ge 3`$); a $`k = 2`$ fallback (distance-weighted average)
   is not exact for a general 2D field and is confined to AOI-boundary
   vertices (~1.2% of edges on the test mesh used for validation).
2. **Diamond gradient**: the discrete Green-Gauss (divergence-theorem)
   gradient over the four-vertex diamond — a general property of any simple
   polygon, exact for a linear field regardless of shape.
3. This composes with (1) to give a gradient exact for a linear field
   wherever the diamond is non-degenerate and both vertex reconstructions
   are well-conditioned — both conditions hold essentially universally on
   real A5 meshes (companion audit scripts:
   `test/audit_vertex_valence.jl`, `test/audit_diamond_gradient.jl`).
4. The resulting $`\Delta\mathrm{WSE}_n`$ is algebraically **identical** to §7.1's formula
   for any exact gradient input (proven directly by substitution — every
   $`c`$, $`L_n`$, $`L_t`$ term cancels) — meaning diamond and legacy differ only
   in the *accuracy* of the gradient each supplies, not in how the
   driving-head decomposition itself works. No new flux kernel was needed;
   diamond plugs directly into the existing `_bates_flux_limited_corrected`.
5. Falls back to the legacy formula automatically, per edge, if that
   edge's diamond record is degenerate.

Full derivation and proofs are retained in the project's internal
development history (available on request — not part of this public
release; see the note at the end of this document).

### H7.3 Correction 3: cell-vector momentum (0.1.0; an option)

Formerly HYDRAULICS.md §7.3. On the Carlisle DEM cell-vector momentum checkerboards (§H15.2); it was never made the default.

Independent of §7.1/§7.2: replaces the five independent per-edge `q_prev`
scalars (one per pentagon face) with a single 2D discharge vector per cell,
`(qvec_u, qvec_v)`, reconstructed each step by weighted least squares from
that cell's five (post-limiter) face fluxes — a Perot-style reconstruction
for collocated unstructured meshes. At each face, `q_prev_eff` is the
symmetric projection of the two adjacent cells' vectors onto that face's
normal:

```math
q_{\text{prev,eff}} = -0.5 \left[(\text{qvec}_{u,i} + \text{qvec}_{u,j})\, n_{ex} + (\text{qvec}_{v,i} + \text{qvec}_{v,j})\, n_{ey}\right]
```

**Rationale:** Bates' momentum term (`q_prev` in eq. 9, §1) was derived for
a Cartesian cell with exactly two flux directions, where `q_prev` at a face
*is*, by construction, the same physical direction one step earlier. On an
A5 pentagon, five independently-evolving per-edge scalars have no
construction ensuring they represent one coherent 2D state — this is a
distinct problem from §7.1/§7.2's slope-direction issue, and was only
identified after the gradient corrections above had already been built and
found insufficient on their own.

**Empirically the stronger lever tested to date**, and the only one shown
to reach a stable fixed point under repeated forcing where the per-edge
scalar model does not (a controlled frozen-coefficient convergence
experiment — full detail in the project's internal development history).

**Only wired into `step_standard!`.** Selecting `--momentum-model cell`
under `--flow-model sgs` has no effect (a startup warning is printed).

### H8 Status and recommendation of 0.1.0 (superseded in 0.2.0)

Formerly HYDRAULICS.md §8 "Current Status and Recommendation" (already marked superseded from 0.2.0). Its open items were taken up by the October 2026 work: the limiter interaction (§H15.2, §H15.7), open boundaries (§H15.3, §H15.11), Carlisle validation (§H15.2–§H15.11).

> **Superseded (2026-10):** the recommendation below predates WP1/WP2. Cell-vector
> momentum checkerboards on the Carlisle DEM; see §15 for the current evidence
> and recommended experimental configuration.

**None of §7's corrections are the default.** All three default to the
legacy, uncorrected Bates behaviour, unchanged from the model's original
implementation. This is a deliberate, repeatedly-reaffirmed decision across
several sessions of this project — each correction has real, measured
benefit, but none fully eliminates the bias, at least one combination is
known to make it worse under some conditions (§7.1 at $`\alpha = 1`$), and
validation to date is limited to synthetic planar-slope domains at a small
number of resolutions, not the real Carlisle DEM.

**Best-evidenced experimental configuration**, for anyone wanting to
compare against the default:

```
--flow-model standard --gradient-correction on --face-flux-method diamond --momentum-model cell
```

This combination gave the largest reduction in the north/south
volume-asymmetry benchmark of any tested configuration (down from a
baseline of ~0.87-0.92 to ~0.61), without the sign-flip instability seen
under §7.1 at $`\alpha = 1`$. It is still an incomplete fix, not a validated
production default.

**Open items, in priority order:**

1. **Limiter interaction is the leading suspect for the remaining bias.**
   Controlled testing found the Froude/volume limiter (§6) can
   substantially negate whatever directional correction the driving-force
   term supplies — plausibly why the provably-more-accurate diamond method
   did not clearly outperform the legacy $`\alpha = 1`$ correction in full
   simulation, despite being strictly more accurate at the gradient level.
   No reformulation has been attempted yet. **Independent support for this
   suspicion, from a different grid entirely:** the `cartesian-formulation`
   branch found a real, small, *resolution-independent* cardinal-vs-diagonal
   directional bias on the new Cartesian mesh backend — a grid that is
   provably exactly orthogonal ($`\cos\theta \equiv 1`$, $`\mathrm{skew} \equiv 0`$), so A5's own bias
   mechanism (non-orthogonal face/cell-averaged-gradient misalignment)
   cannot be the cause there. The leading hypothesis for *that* finding is
   the per-edge momentum representation (`--momentum-model edge`'s
   axis-local Q-centred smoothing), untested as of this writing. If
   confirmed, it would be direct, independent, cross-grid evidence that
   momentum/limiter representation — not grid geometry — is the dominant
   remaining source of directional bias in this solver family generally.
   See §14.
2. **Boundary/ghost-edge treatment is architecturally inconsistent.**
   Interior edges use whichever correction is selected; ghost-cell boundary
   outflow (open, `ZeroGradient` boundaries) always uses the original
   uncorrected kernel regardless of `--face-flux-method`/`--momentum-model`.
   All validation to date has used `--closed-boundaries`, under which this
   is a non-issue (ghost flux is identically zero) — it has **not** been
   tested under the default open-boundary condition. This is exactly what
   a Carlisle run under this configuration will exercise for the first time.
3. Terrain-ponding (embankment) behaviour has not been separately
   characterised — only excluded from the clean benchmark via a
   terrain-feature-free test mesh.
4. No Carlisle (real DEM) validation, no analytical benchmark (Thacker,
   circular dam-break), no second-resolution convergence check.
5. No formal stability proof for the cell-vector momentum model composed
   with the limiters — the evidence is empirical, not analytical.
6. $`k = 2`$ vertex-reconstruction fallback (§7.2) is not linear-exact;
   confined to AOI-boundary edges, low priority unless a domain's active
   flow reaches the boundary.

### H9 The SGS scheme up to 0.6.0 (pointer)

Formerly the opening lines of HYDRAULICS.md §9 (0.7.0–0.9.3).

Rewritten for 0.7.0. The scheme up to 0.6.0 (per-cell edge curves, averaged
between the two cells; legacy donor cap; relief-capped time step) is
described in the 0.6.0 version of this file; its results are in
`cases/expected/v0.6.0/` and its defects in §15.13.

### H10 Velocity computation (0.1.0 text)

Formerly HYDRAULICS.md §10. The "flux-weighted average across each cell's edges" it describes was replaced in 0.2.0 by the WLSQ reconstruction of the cell discharge vector (`_compute_velocity!`), described in HYDRAULICS.md §12.

`state.velocity` (scalar magnitude), `state.vel_u`, `state.vel_v`
(directional components) are computed after the flux/volume update each
step from a flux-weighted average across each cell's edges, and written to
HDF5 output (`/results/velocity`, `vel_u`, `vel_v`; `/frames/{idx}/…` before 0.4.0). Per-cell velocity
direction was found to be a noisy diagnostic in practice — near the
wet/dry front, the locally dominant direction is the front-normal, not the
regional flow direction, which swamps the regional signal in an
instantaneous per-cell average. Integrated quantities (e.g. north/south
volume asymmetry, §7) are the more reliable diagnostic for directional
bias and are what the corrections in §7 are validated against.

### H11 Mass balance and the per-edge donor cap (0.1.0 default; `--limiter legacy`)

Formerly HYDRAULICS.md §11 "Mass Balance and the Volume Limiter". Under `--scheme recommended` the donor cap is replaced by positivity scaling (0.3.0 for standard flow, 0.7.0 for SGS).

Per-edge donor cap, applied during flux accumulation (not as a separate
post-hoc pass — an earlier post-hoc version created mass by clipping only
the donor's loss without reducing the recipient's gain):

```julia
edge_vol_capped = min(edge_vol, state.volume[donor] / _donor_edge_divisor(state))
# _donor_edge_divisor(state) = 2 * state.max_neighbours
# A5: 2*5=10 -> <=50% total drain across all 5 edges
# Cartesian (mesh/CartesianGrid.jl): 2*4=8 -> <=50% total drain across all 4 edges
# (DONOR_EDGE_DIVISOR = 10 was the old A5-only constant, kept for test
#  fixtures until the 0.29 audit removed it — production code uses the line above.)
```

The same clipped value is applied to both donor and recipient, so mass is
conserved exactly regardless of whether this cap binds. With open
(`ZeroGradient`) boundaries active (the default BC), mass balance is
checked as $`\text{input\_vol} - \text{domain\_vol} - \text{vol\_removed} \approx 0`$, where `vol_removed`
accumulates ghost-edge outflow (see `boundaryinputs/boundary_conditions.jl`).

### H11.3 Source order before 0.29.0 (0.1.0–0.28.x; `--source-order pre`, SGS `post`)

Replaced in 0.29.0 by `--source-order mid` for every flow model
(HYDRAULICS.md §11.3). The text of HYDRAULICS.md §11.3 until then:

> `--source-order` decides when: `pre` adds them before the face fluxes are
> computed (standard flow, and always SWE), `post` with the flux update, after
> it (SGS, since 0.9.0). With `pre` a large inflow into a small cell lifts the
> level its faces see by $`Q \Delta t / \text{area}`$, which makes that level depend on $`\Delta t`$; under
> SGS this seeded a checkerboard (§9.6). Standard flow keeps `pre`: its results
> were smooth on every mesh family with it, and changing it would change every
> standard-flow result.

SWE took `pre` only (HYDRAULICS.md §10.3: "Sources are always added before
the step"), the whole dose before its first sub-step. The SGS default
(`post`, §H15.15) is described in HYDRAULICS.md §9.6.

What `pre` did to a strong point source was found in the audit's work
package S (agent-hub #43, 2026-12-24): the cell was dry in every frame
(a limit cycle of the face momentum and the positivity limit; HYDRAULICS.md
§11.3 has the numbers). Results before 0.29.0 are reproduced with
`--source-order pre` (standard, SWE) or `post` (SGS); `--rerun` and
`--restart` of an older output add it.

### H11.5 Manning's n per cell and per face before 0.12.0 (0.1.0–0.11.x; `--friction-sampling centroid`, `--friction-face legacy`)

Replaced in 0.12.0 by HYDRAULICS.md §11.5 (the area-weighted harmonic mean per cell, Wilson and Atkinson 2007
eq. 5, and the harmonic mean of the two cells' values at every face). Both rules are kept as options:
`--friction-sampling centroid` and `--friction-face legacy`. With uniform $`n`$ the two face rules give
bit-identical results.

**Per cell.** A friction raster (`--friction`, a GeoTIFF of Manning's $`n`$) was sampled at each cell's centre
when the flow model was set up (`initialise_flow_model`, `sample_dem_centroid!(mesh, FileDEM(path);
var_name = "friction")`): the raster interpolated bilinearly between the four nearest pixel centres, or the
value of the pixel holding the centre where one of the four was nodata. A cell whose centre fell outside the
raster or on nodata, or whose value was NaN or not positive, took `--manning-n`. The sampled values (NaN gaps
included) were left in the mesh's `friction` column, and a mesh that came with a `friction` column was used the
same way; the raster was sampled again at the start of every run (it was not saved with a generated mesh). The
output kept the mesh's `friction` column when the run used file cell order, and no record of the $`n`$ actually
used.

**Per face.** Each flow model formed a face's $`n`$ its own way:

- standard flow: $`n_f = \min(n_i, n_j)`$, the smaller of the two cells' Manning coefficients (HYDRAULICS.md §1
  up to 0.11.x: "$`n_f = \min(n_i, n_j)`$, the smaller of the two cells' Manning coefficients"; the kernels
  `_bates_flux_limited*` called from `_face_flux_std!`, and the frozen `surfacewater/reference_steps.jl`);
- SGS: $`n = \tfrac{1}{2}(n_i + n_j)`$ (HYDRAULICS.md §9.2 up to 0.11.x: "$`n`$ the arithmetic mean of the two
  cells' Manning coefficients"; `_manning_flux_ra*` called from `_face_flux_sgs!`);
- SWE: friction per cell with the cell's own $`n_i`$ (unchanged in 0.12.0); the eddy viscosity's friction
  velocity at a face $`u_* = \sqrt{g} \cdot \tfrac{1}{2}(n_i + n_j) \cdot \bar{s} / h_f^{1/6}`$ (`_swe_face_k!`);
- boundary (ghost) faces: the boundary cell's $`n`$ (unchanged in 0.12.0).

The minimum in standard flow made the smoother of two cells control the face, so a rough cell next to a smooth
one lost its roughness on every side it shared with one; the mean in SGS was the opposite bias of the series
(harmonic) combination. The two local-inertial models therefore saw different roughness on the same mesh and
raster.

### H12 Two-solver architecture summary (0.1.0–0.9.3 text)

Formerly HYDRAULICS.md §12. Partly stale by 0.9.3 (it predates positivity limiting, the SWE solver and the normal-depth open boundaries); the current comparison is the overview of HYDRAULICS.md.

| | `step_standard!` | `step_sgs!` |
|---|---|---|
| WSE from | $`\text{elevation} + \text{volume}/\text{cell\_area}`$ | Hypsometric inverse interpolation |
| Sill | $`\max(\text{elev}_i, \text{elev}_j)`$ | The face's lowest activation level (`sgs_edge_sills`; §9.1, §9.3) |
| Water-depth pre-sync needed | Yes | No |
| Requires SGS tables | No | Yes (`build_sgs_tables!` at mesh-build time) |
| Stability limiters | Fix A/B/C (§6) | Positivity scaling; dry-cell level; the face-area time-step limit (§9.2, §9.4) |
| `--gradient-correction` | **Yes** | Legacy WLSQ + $`\hat{V}`$ only, **unvalidated** (§9.5) |
| `--face-flux-method`, `--momentum-model` | **Yes** | **No effect** (§7, §9.5) |
| Ghost-edge (open boundary) flux | Uncorrected kernel regardless of flags (§8 item 2) | Uncorrected kernel |

### H14 Mesh-backend generalisation and the Cartesian directional-bias finding (0.1.0)

Formerly HYDRAULICS.md §14, written for the `cartesian-formulation` branch (0.1.0). Since then: SGS tables have one slot per neighbour, so SGS runs on any mesh; the four-fold (cardinal against diagonal) bias on Cartesian grids matches the component-friction bias measured in 0.2.0, which grows with refinement while vector friction converges to isotropy (§H15.1); eleven mesh families are benchmarked in TEST_CASES.md §8.

Added for the `cartesian-formulation` branch. Two independent pieces of
work, both touching this document's earlier sections:

**Generalisation.** Everything in §6 and §11 that used to read a hardcoded
`N_SIDES = 5` (A5's pentagon valence) now reads a mesh-derived
`state.max_neighbours` instead — 5 on A5, 4 on the new Cartesian backend
(`mesh/CartesianGrid.jl`, a plain rectangular grid, pure Julia, no Python
bridge), computed once from the loaded mesh's own adjacency rather than
assumed. `N_SIDES` still exists as a module constant in `FloodModel.jl`,
as a legacy default for existing A5 test fixtures (`DONOR_EDGE_DIVISOR`,
which had no reader, was removed in the 0.29 audit) — production code no
longer reads it directly. Everything else in this
document (the governing equation, sign convention, CFL formula, dry-edge
threshold, sill elevation, SGS solver, velocity computation) is unchanged
and applies identically regardless of mesh backend; the face-flux/geometry
machinery (`_edge_geometry`, WLSQ, the diamond method, §7-§8) is likewise
backend-agnostic by construction — none of it assumes a specific neighbour
count. (The SGS solver is the exception: `build_sgs_tables!` still hardcodes
five neighbour slots, so SGS is A5-only for now.)

**The finding.** The Cartesian backend's own geometry was validated first
and is exact: $`\cos\theta \equiv 1.0`$, $`\mathrm{skew} \equiv 0.0`$ on every edge, confirmed at two
mesh sizes with zero floating-point deviation. This positively rules out
A5's own bias mechanism (a cell-averaged gradient shared across several
non-orthogonal faces) as a possible cause of anything measured on this
grid. Despite that, a flat-terrain, centred point-injection test found a
small (~3% in front-radius terms, ~20% in a depth-at-fixed-radius metric)
but real cardinal-vs-diagonal directional preference — with the *diagonal*
directions reaching slightly further, the opposite of the classic
hop-counting prediction for a four-connected grid — and, critically, a
refinement test ($`\Delta x = 25`$ m → $`\Delta x = 12.5`$ m) found the deviation from isotropy
**increasing**, not decreasing (cardinal/diagonal front-radius ratio 0.9728
→ 0.9662), which rules out ordinary discretisation truncation error as the
explanation (that would be expected to shrink by roughly 4× for a halved
grid spacing). This is the same diagnostic signature used on the A5 side to
distinguish genuine structural bias from truncation error (A5's own bias
metric also grew, not shrank, with refinement, in the project's internal
Phase A diagnostics).

The leading hypothesis is the per-edge momentum representation
(`--momentum-model edge`, default): its Q-centred smoothing operates
axis-locally, so a cardinal-direction cell's inertia is fed along one
smoothed axis while a diagonal-direction cell's is fed by two independently
-smoothed axes converging — a structural, grid-spacing-independent
difference, unlike a geometric/truncation effect. The specific test that
would confirm or refute this — re-running the same flat-domain experiment
with `--momentum-model cell` — had not been run as of this document's last
update. Diagnostic tooling: `test/test_octagonal_anisotropy.jl`,
`test/audit_cartesian_geometry.jl`, `test/check_boundary_proximity.jl`; see
`TEST_CASES.md` §5. The full numbers and reasoning are in
the project's internal development history (available on request).

### H15 The development record (0.2.0–0.9.2)

Formerly HYDRAULICS.md §15 "Friction, Momentum and Limiter Consistency (WP1/WP2, 2026-10)", a chronological results log (2026-10 to 2026-11). HYDRAULICS.md §15 keeps an index of it. Its original introduction, written for 0.2.0:

From `FloodA5_Review_and_ForwardPlan_2026-10.md` §3–§4 and §9 (WP1, WP2). All
options are opt-in; the defaults are bit-identical to before.

### H15.1 Vector friction (0.2.0)

Formerly HYDRAULICS.md §15.1. Vector friction has been the default since 0.2.0. Here "default" is the 0.1.0 scheme.

The Bates/LISFLOOD-FP friction term uses only the face-normal discharge $`\lvert q_n \rvert`$.
In the friction-dominated limit the face conductance then depends on face
orientation: $`q_f \propto g_n / \sqrt{\lvert g_n \rvert}`$ instead of $`g_n / \sqrt{\lvert \nabla\eta \rvert}`$. On a Cartesian grid this
deflects the flow by up to 12.8° and makes diagonal flow $`2^{1/4}`$ too conductive; it
is a property of the continuum limit, so refinement cannot remove it (Cozzolino
et al. 2021). Vector friction uses $`\lvert q \rvert = \sqrt{q_n^2 + q_t^2}`$, with $`q_t`$ the
face-tangential part of the averaged adjacent cell vectors (reconstructed every
step by the Phase F WLSQ operator); the Froude limiter scales $`q_n`$ by
$`\min(1, q_{\max}/\lvert q \rvert)`$. Implemented in all Bates kernels and the SGS R–A kernels.

**Frozen-coefficient test through `step_standard!`** (uniform depth on a planar
WSE, volumes reset each step; `test/frozen_isotropy_lib.jl`). Cartesian: component
friction gives exactly the theoretical deflection $`\arctan\left(\sqrt{\tan\varphi}\right) - \varphi`$ (max 12.78°)
and conductance ratio $`2^{1/4} = 1.1892`$; vector friction gives 0.000° and 1.0000
(`test_wp1_vector_friction.jl` V5, in CI). A5 planar meshes
(`test/wp1_frozen_isotropy_mesh.jl`), max mean deflection / conductance ratio:

| Gradient | Friction | Momentum | res 16 | res 18 |
|---|---|---|---|---|
| legacy two-point | component | edge $`\theta`$=0.9 | 15.05° / 1.706 | 20.38° / 2.002 |
| legacy two-point | vector | edge $`\theta`$=0.9 | 15.52° / 1.719 | 20.56° / 2.001 |
| diamond | component | edge $`\theta`$=0.9 | 7.09° / 1.024 | 2.11° / 1.185 |
| diamond | vector | edge $`\theta`$=0.9 | 6.65° / 1.025 | 2.27° / 1.181 |
| diamond | component | edge $`\theta`$=1 | 6.58° / 1.111 | 6.58° / 1.111 |
| **diamond** | **vector** | **edge $`\theta`$=1** | **0.00° / 1.000** | **0.00° / 1.000** |
| diamond | vector | cell | 0.17° / 1.001 | 0.04° / 1.000 |

Both a consistent face gradient (diamond) and vector friction are needed, and
Q-centring at $`\theta = 0.9`$ — which averages a face with its "most collinear" faces,
~144° apart on pentagons — by itself deflects the steady flow.

**Full simulations.** Cartesian flat point spread (10 m³/s, closed, $`t = 3600`$ s;
`test/archive/run_wp1_matrix.sh`, `test/wp1_metrics.jl spread`), four-fold anisotropy A4:

| $`\Delta x`$ | component, edge | vector, edge | vector, cell |
|---|---|---|---|
| 25 m | −0.063 | +0.047 | +0.092 |
| 12.5 m | −0.089 | +0.024 | +0.033 |
| 6.25 m | −0.101 | +0.012 | +0.015 |

Component friction converges to a non-zero bias; vector friction to isotropy at
first order. A5 planar slope (0.1 m³/s, closed, dt_max 2 s, $`t = 72\,000`$ s;
`wp1_metrics.jl planar`), N/S volume asymmetry and plume deflection:

| Configuration | res 16 | res 18 |
|---|---|---|
| default (legacy, component, edge) | +0.68 / +15.3° | +0.866 / +14.0° |
| legacy gradient, vector | +0.65 / +14.8° | +0.874 / +14.4° |
| diamond, component, edge | −0.43 / −5.1° | −0.573 / −4.8° |
| diamond, component, cell | −0.09 / −1.1° | −0.277 / −2.3° |
| diamond, vector, edge | +0.154 / +1.9° | +0.078 / +1.3° |
| diamond, vector, cell | +0.371 / +6.2° | +0.311 / +4.0° |
| **diamond-wetdry, vector, edge, hybrid, local CFL** | +0.166 / +2.5° | **+0.050 / +0.5°** |

With vector friction the residual decreases with refinement; with component
friction it grows. Vector friction does nothing with the legacy gradient.
(Measured at two resolutions and one source position. Re-measured in 0.9.9
at three resolutions and six source positions, the residual does not
decrease with refinement: TEST_CASES.md §2b.)

### H15.2 Momentum, limiters and CFL on real terrain (0.2.0)

Formerly HYDRAULICS.md §15.2. Here "default" is the 0.1.0 scheme; the "recommended experimental configuration" became the 0.2.0 default, superseded in 0.3.0 (§H15.11).

Carlisle res-18, standard flow, three QVAR inflows + 10 mm/h rain, 12 h
(`test/run_jobs.sh`, `test/wp2_checkerboard.jl`). Over fully wet interior
cells: fraction that are strict local WSE extrema with $`\lvert r \rvert > 2`$ mm (checkerboard
indicator) and rms velocity noise, end of run:

| Change from the default | extrema | $`dv_{\text{rms}}`$ (m/s) | |
|---|---|---|---|
| none (default) | 0.6% | 0.096 | smooth |
| `--friction-model vector` | 0.3% | 0.092 | smooth |
| `--cfl-mode local` | 0.5% | 0.096 | smooth; no early transient |
| `--limiter hybrid` | 0.3% | 0.089 | smooth |
| `--face-flux-method diamond` | 2.3% | 0.159 | bounded, not growing |
| `--limiter positivity` | 10.9% | 0.525 (max 5.4) | **unstable** |
| `--momentum-model blend` ($`\theta`$=0.9) | 9.3% | 0.241 | **checkerboard** |
| `--momentum-model cell` | 28.6% | 0.211 | **checkerboard** |
| diamond-wetdry + vector + hybrid + local | 2.7% | 0.159 | bounded |

- The per-edge volume limiter does real stabilising work: positivity scaling
  alone only prevents negative volumes. `hybrid` keeps it and removes only the
  face-count-dependent donor cap.
- Cell-vector momentum (and blend, which mixes it in) checkerboards on real
  terrain; it had been tested only on the planar slope.
- The wet/dry diamond fallback did not reduce diamond's extra noise on
  Carlisle (dry-cell vertex contamination is not its main source), but
  improves the planar result at res-18.

**Carlisle res-20** (478k cells; same forcing, 3 h): the default configuration
begins to checkerboard at this resolution, while the recommended one stays
clean, at about 2.4× the steps (local CFL):

| res-20, $`t = 3`$ h | extrema | $`r_{\text{rms}}`$ | $`dv_{\text{rms}}`$ (m/s) | steps |
|---|---|---|---|---|
| default | 6.1% | 252 mm | 0.144 | 9 313 |
| diamond-wetdry + vector + hybrid + local | 1.6% | 11 mm | 0.073 | 22 561 |

**Recommended experimental configuration:** `--gradient-correction on
--face-flux-method diamond-wetdry --friction-model vector --limiter hybrid
--cfl-mode local` (edge momentum, $`\theta = 0.9`$). It is stable on Carlisle res-18
(somewhat noisier than the default there) and markedly smoother than the default
at res-20. The review's $`\theta`$-blend and positivity replacements are not usable as
proposed.

### H15.3 Defaults of 0.2.0 and the checks behind them (superseded in 0.3.0)

Formerly HYDRAULICS.md §15.3. The 0.2.0 defaults described here are `--scheme v0.2` since 0.3.0. The SGS table-ordering defect it reports was fixed in 0.2.0.

Since WP2b the CLI default is `--scheme recommended` (`scheme_options` in
`FloodModel.jl`; `--scheme legacy` restores the earlier behaviour):

| Flow model | Recommended options |
|---|---|
| standard | `--gradient-correction on --face-flux-method diamond-wetdry --friction-model vector --limiter hybrid --cfl-mode local --q-centre-mode consistent` |
| SGS | `--friction-model vector --cfl-mode local --q-centre-theta 1` (legacy limiter, no gradient correction) |

(Q-centring entries added by WP2c, §15.4; the checks below predate them.)

**SGS tables were wrong before 2026-10-21.** `build_sgs_tables!` stored edge
sills and R–A curves in `grid_disk` order while the solver reads them in
neighbour-list order; the two differ for 90–96% of A5 cells, so most edges used
another neighbour's sill and curves (phantom dams — on the synthetic notch DEM
the pond rose ~1 m above the embankment crest). Fixed in WP3 part 2; existing
meshes are refused until rebuilt or repaired (`mesh/repair_sgs_slot_order.py`).
SGS results obtained before then should be treated as affected.

**SGS choice** (Carlisle res-18, repaired tables, inflows + 10 mm/h, 12 h;
local WSE extrema / rms WSE residual at the end): default 1.4% / 188 mm;
vector 1.1% / 189 mm; **vector + local CFL 1.2% / 147 mm**; + hybrid 1.2% /
130 mm; + gradient correction 4.6% (noisier — the legacy WLSQ correction is
unvalidated under SGS, §9.5); hybrid alone spiked (velocity 4 m/s) — under SGS
it is positivity-only scaling, as the R–A kernel has no per-edge volume
limiter. Planar slope under 20 mm/h rain (open boundaries, 6 h): plume
deflection −2.3° (default) vs −0.2° (vector + local), extrema 0.11% vs 0.09%.

**Open boundaries, standard flow.** Carlisle (inflows + rain; free and
zero-gradient boundaries) is stable at res-18 and res-20 (§15.2). Planar slope
under 20 mm/h rain (0.4–0.5 Mm³ leaves through the boundaries): mass balance
exact; N/S asymmetry +0.032 / +3.5° (default) vs −0.004 / −0.5° (recommended);
local WSE extrema 4.4% vs 2.4%. Ghost (boundary) edges still use the component
kernel; the noise near the boundary is the same for both configurations.

**Known trade-off.** On the rained planar slope the recommended set has more
interior velocity noise (0.056 vs 0.015 m/s rms cell-to-neighbour difference).
Single-change runs attribute all of it to the diamond face gradient (diamond
alone 0.054; vector 0.014, hybrid 0.015, local CFL 0.015), consistent with
Carlisle (§15.2). The water surface is nevertheless smoother, and the diamond
gradient is what removes the A5 directional bias, so it stays in the default;
reducing its flux noise is an open item, alongside a stable mesh-general
replacement for Q-centring.

### H15.4 Q-centring on A5 (0.2.0; consistent Q-centring the default 0.2.0–0.2.6, off since 0.3.0)

Formerly HYDRAULICS.md §15.4. Q-centring has been off ($`\theta = 1`$) under `--scheme recommended` since 0.3.0; `--q-centre-mode consistent` remains the mode used when $`\theta < 1`$.

**The defect.** `_q_centred` adds the stored discharges of each edge's two
"most collinear" faces. Stored discharges are signed by edge orientation, and
`_build_edge_list` orients edges from the lower to the higher cell index —
geometric on a row-major Cartesian grid, arbitrary on A5. 67% (Carlisle
res-18) and 68% (planar res-18) of partners are reversed (Cartesian 0%), so on
A5 the partner term mostly *opposes* the edge's own flux. In the steady state
$`q(1 - \theta + F) = (1 - \theta)\, \bar{q}_{\text{partner}} + G`$ ($`F = g\, \Delta t\, n^2 \lvert q \rvert / h^{7/3}`$, $`\approx 0.02`$ for 0.5 m sheet
flow at $`\Delta t = 5`$ s) the partner term dominates whenever $`F \ll 1 - \theta`$, which is the
usual case.

**Frozen-coefficient test** (planar res-16, $`h = 0.5`$ m, $`S = 10^{-4}`$, diamond +
vector friction, 36 bearings; `test/frozen_isotropy_lib.jl`; friction balance
10.50):

| Q-centring | $`\Delta t`$ | conveyance | max mean deflection | cell rms |
|---|---|---|---|---|
| none ($`\theta = 1`$) | 1, 5 s | 10.50 | 0.0° | 0.0° |
| legacy $`\theta = 0.9`$ | 1 s | **1.67** | 12.7° | 75° |
| legacy $`\theta = 0.9`$ | 5 s | **2.72** | 6.7° | 36° |
| oriented $`\theta = 0.9`$ | 5 s | – | 57° | 30° |
| blend $`\theta = 0.9`$ | 1, 5 s | 10.50 | 0.1° | 0.2° |
| consistent $`\theta = 0.9`$ | 1 s / 5 s | 10.49 / 10.50 | 0.3° / 0.15° | 0.25° / 0.18° |

Oriented partners are worse: on a pentagon the partner face is ~36° off the
edge, and once the partner term dominates, the edge copies a rotated flux.
**Consistent Q-centring** takes from each oriented partner only the component
along its own normal $`\mathbf{m}`$ and the remainder from the cell vectors,
$`q_{\text{est}} = s\, q_p\, (\mathbf{m}\cdot\mathbf{n}_e) - \bar{\mathbf{U}} \cdot \left(\mathbf{n}_e - (\mathbf{m}\cdot\mathbf{n}_e)\,\mathbf{m}\right)`$ — exact for uniform flow, and
exactly LISFLOOD-FP's Q-centring when $`\mathbf{m} = \mathbf{n}_e`$ (Cartesian).

**Carlisle res-18**, standard flow, recommended scheme unless stated, inflows +
10 mm/h, 12 h (`test/run_jobs.sh`; `test/wp2_checkerboard.jl`): water stored in
the domain at 12 h (Mm³; inflow + rain ≈ 14.6) at Courant 0.7 / 0.35, and
local WSE extrema at Courant 0.7. Reference: raster-aligned 20 m Cartesian
grid on the same DEM (`--meshgen-cartesian`, LiDAR averaged to 20 m), where
Q-centring is correctly oriented.

| run | stored, $`C`$ 0.7 / 0.35 | extrema | $`r_{\text{rms}}`$ | $`dv_{\text{rms}}`$ |
|---|---|---|---|---|
| Cartesian 20 m, legacy scheme $`\theta`$ 0.9 | 5.7 / 8.9 | – | – | – |
| Cartesian 20 m, recommended $`\theta`$ 0.9 | 6.1 / 7.5 | – | – | – |
| Cartesian 20 m, legacy scheme $`\theta`$ 1 | 4.9 / 3.5 | – | – | – |
| A5, legacy scheme, legacy QC | **11.3 / 12.8** | 0.6% | 43 mm | 0.10 |
| A5, legacy QC | **12.2 / 13.0** | 2.7% | 61 mm | 0.16 |
| A5, consistent QC | 8.9 / **7.7** | 6.6% | 41 mm | 0.22 |
| A5, $`\theta = 1`$ | 6.9 / 5.4 | 15.5% | 85 mm | 0.39 |
| A5, blend $`\theta`$ 0.9 / 0.7 / 0.5 | – | 7.3 / 17.1 / 22.3% | – | – |
| A5, oriented QC | – | 24.2% | 54 mm | 0.38 |

A5 with legacy Q-centring holds about twice the water of the Cartesian
reference, and more as $`\Delta t`$ is reduced (its damping grows like $`1/\Delta t`$);
consistent Q-centring is within 2% of the Cartesian recommended run at
Courant 0.35. Even on Cartesian, storage changes by up to ~50% between Courant
0.7 and 0.35 (in opposite directions for $`\theta = 0.9`$ and $`\theta = 1`$): Carlisle results
are $`\Delta t`$-sensitive in general, which needs its own study. On the rained planar
slope (§15.3) interior mean depth at 6 h is 0.0722 m (legacy QC), 0.0648 m
(consistent), 0.0601 m ($`\theta = 1`$) against a $`\Delta t`$-converged 0.059 m ($`\theta = 1`$ at
Courant 0.5 and 0.35); consistent QC gives the best symmetry of all runs
(asym −0.0003) and 1.5% local extrema (legacy QC 2.4%, $`\theta = 1`$ 5.6%).

**Why $`\theta = 1`$ checkerboards.** Linear analysis of the forward–backward update:
for the symmetric two-point operator all modes are neutral ($`\lvert z \rvert = 1`$) up to
$`\kappa = g\, h\, \Delta t^2 \lambda = 4`$, i.e. the critical Courant number is 0.707 on Cartesian and
0.85–0.88 on A5 (power iteration on the actual operator). The diamond
operator is not symmetric: on planar res-16, 190 of 1109 eigenvalues are
complex and the frictionless growth is 1.0063 per step at Courant 0.7 (two-
point 1.0000); mixing a fraction $`\omega`$ of the two-point jump reduces but does not
remove it (1.0018 at $`\omega = 0.25`$). Bed friction outweighs this in shallow water
but not in the deep channel, where the checkerboard sits (17–24% of cells
deeper than 1 m). Even pure two-point fluxes with $`\theta = 1`$ checkerboard on
Carlisle (8.6%): the neutral modes, once excited, are barely damped in deep
water. Some damping is therefore needed — the original purpose of
Q-centring — and on A5 it must not cost conveyance.

**Tried and rejected** (prototypes, not in the code): a two-level time filter
$`q_{\text{eff}} = (1 - \alpha)\, q^n + \alpha\, q^{n-1}`$ (damps all modes but lowers the stability limit to
$`\kappa \le 4(1 - \alpha)`$; Carlisle 6–7% extrema); damping towards a running mean
(Carlisle 1.7% extrema, but planar depth +14–20% and doubled velocity noise);
consistent QC + running-mean damping (5.1%); smaller Courant numbers alone
($`\theta = 1`$: 10% at 0.35).

**SGS** (Carlisle res-18, SGS tables repaired, recommended SGS options, 12 h):
legacy QC 1.2% extrema, $`r_{\text{rms}}`$ 147 mm, stored 11.3 Mm³; $`\theta = 1`$ 0.4%, 131 mm,
8.0 Mm³ (velocity noise 0.118 vs 0.057 m/s); consistent QC 5.5%, 131 mm,
10.3 Mm³; oriented 3.1%, 120 mm, 11.4 Mm³. The R–A kernel uses the
symmetric two-point gradient, and there $`\theta = 1`$ is clean.

**Decision (2026-10-22).** `--scheme recommended` uses consistent
Q-centring ($`\theta = 0.9`$) for standard flow and $`\theta = 1`$ for SGS. Consistent
Q-centring fixes the conveyance defect and is the most accurate option on the
planar tests and against the Cartesian reference, at the cost of more local
WSE extrema on Carlisle (6.6% vs 2.7%) with a smoother surface overall ($`r_{\text{rms}}`$
41 vs 61 mm). Open: a damping of the deep-water grid modes that costs no
conveyance (or a symmetric diamond form), and the $`\Delta t`$-sensitivity of the
Carlisle results seen on both meshes.

### H15.5 Sensitivity to round-off (0.2.0)

Formerly HYDRAULICS.md §15.5. Measured with the 0.2.0 defaults; the twin-run comparisons of the 0.3.0 scheme are in §H15.8.

Running the same Carlisle res-18 case (inflows + 10 mm/h, 2 h, default
options) with the cells in two different memory orders changes only the order
of floating-point summations. The two runs then differ by:

| | rms depth diff. (wet cells) | max depth diff. | cells > 1 cm | max speed diff. | total storage |
|---|---|---|---|---|---|
| SGS | 2×10⁻⁵ m | 2×10⁻³ m | 0 | 2×10⁻³ m/s | identical to 10⁻⁷ |
| standard | 1.3×10⁻² m | 0.29 m | 348 of 4,545 | 6.5 m/s | 0.02% |

SGS is robust. The standard solver amplifies round-off to centimetres in the
deep channel: the grid-scale water-surface noise there (§15.4) is not a fixed
pattern but a weakly unstable, chaotic one, bounded only by the limiters.
Integral quantities are unaffected, but point values in those cells (and in
any comparison between runs, branches or machines) are not reproducible below
the noise level. This is the same weakness as the deep-channel extrema and the
Courant sensitivity, and the strongest argument yet for a conveyance-neutral
damping of those modes (§15.4, open). Until then, compare standard-flow runs
through integral or smoothed quantities.

### H15.6 Damping diagnostics (0.2.1)

Formerly HYDRAULICS.md §15.6. Measured with the 0.2.x schemes.

Tools: `test/diag_step_spectrum.jl`, `test/diag_operator_spectrum.jl`,
`test/diag_divergence.jl`, `test/archive/diag_d2_summary.sh`.

**Linear stability of the full step** (finite-difference Jacobian; lake at
rest, 3 m deep, Courant 0.7): on A5 the explicit diamond grows by 0.14% per
step without Q-centring, two-point is neutral and consistent Q-centring damps
every mode (rough gravity modes by ~3% per step). On a square grid,
Q-centring $`\theta = 0.9`$ is **unstable** at Courant 0.7 ($`\lvert\mu\rvert = 1.6`$; stable at 0.6):
on the checkerboard mode it acts as a damping factor $`2\theta - 1`$, which lowers the
forward–backward limit to $`\kappa \le 4 - 2\beta < 3.92`$.

**Twin runs** (Carlisle res-18, inflows + 10 mm/h, rainfall perturbed by
10⁻¹⁰, 6 h): rms depth difference 2.3 cm (A5 recommended), 4.6 cm ($`\theta = 1`$),
5.9 cm (legacy), 11 cm (Cartesian legacy), 3 mm (SGS), but 2.5×10⁻⁶ m for
Cartesian recommended. Single-change runs identify discrete switches as the
main source: Cartesian recommended with the legacy CFL diverges by 45 cm (its
99th-percentile depth is discontinuous in the state); A5 recommended with the
two-point gradient by 6×10⁻⁷ m, with plain diamond (no wet/dry switch) by
1.5 cm through smooth exponential growth (e-fold ~25 min, the diamond
operator's asymmetry).

**Courant sensitivity** of storage between Courant 0.7 and 0.35 is
systematic in every configuration: +10% (A5 recommended), −20% (A5 $`\theta = 1`$),
+4% (A5 legacy), +16% (Cartesian recommended), +20% (Cartesian legacy), −17%
(SGS); rms depth differences 8–38 cm. Its sign follows the momentum
treatment, consistent with $`\Delta t`$-dependent terms: Q-centring's damping rate
$`(1 - \theta)/\Delta t`$, and the per-step volume limiter and donor cap.

**Semi-implicit free surface** ($`\theta`$-method on the whole face gradient, research
branch `d3-semi-implicit`, not merged): linear analysis predicts strong
damping of grid-scale gravity modes ($`\lvert\mu\rvert \approx 0.90`$ per step), but on Carlisle it
changes neither the extrema, nor the twin divergence, nor the Courant trend
(storage identical to three decimals), at 3–6× the cost. The deep-channel
noise is therefore not linear gravity-wave dynamics but is re-injected by the
nonlinear switches and limiters.

### H15.7 Limiter activity and Δt-consistency (0.2.2)

Formerly HYDRAULICS.md §15.7. The configuration found $`\Delta t`$-convergent here (positivity limiter, no Q-centring, free boundary outflow) became, with the $`\eta`$ filter, the 0.3.0 default.

Tools: `--limiter-stats` (per-edge flags recorded in the kernels; results
unchanged) and the experimental `--boundary-limiter positivity`. Runs:
Carlisle res-18, inflows + 10 mm/h, 6 h, `--dt-max 10 --output-interval 900`,
e.g.

```
julia --project=. --threads auto FloodModel.jl \
  --meshload test/carlisle/carlisle_mesh18_standard.parquet --flow-model standard \
  --inflow-bci test/carlisle/carlisle_wgs84.bci --rainfall 10 \
  --sim-duration 21600 --dt-max 10 --output-interval 900 [--courant 0.35] \
  [--limiter-stats] [--limiter positivity --q-centre-theta 1 --boundary-limiter positivity]
```

**Which limiters bind** (% of wet edge-steps, by flow depth over the sill):

| | Froude cap (< 0.3 m) | volume limiter (1–3 m / ≥ 3 m) | donor cap (all / ≥ 3 m) | wet/dry fallback | toggles (< 0.3 m / 1–3 m) |
|---|---|---|---|---|---|
| A5 recommended, $`C`$ 0.7 | 33 | 2.3 / 1.3 | — | 11 | 20 / 1.2 |
| A5 recommended, $`C`$ 0.35 | 33 | 0.026 / 0.045 | — | 11 | 19 / 0.57 |
| A5 recommended $`\theta = 1`$, $`C`$ 0.7 | 34 | 8.0 / 6.3 | — | 11 | 21 / 3.9 |
| Cartesian recommended, $`C`$ 0.7 | 32 | 0.015 / 0.003 | — | 10 | 17 / 2.3 |
| SGS recommended, $`C`$ 0.7 | — | — | 54 / 7.1 | — | 0.35 / 0.05 |

("Toggles": wet edges whose set of active limiters changed since the previous
step. For SGS, whose R–A kernel has a different limiter set, only the donor
cap is recorded.) The Froude cap binds on a third of shallow edges whatever $`\Delta t`$ is. The
volume limiter (Fix B, $`q \le h\, w / (N\, \Delta t)`$) binds in *deep* water on A5, about
30–90 times more often at Courant 0.7 than at 0.35, and more without Q-centring.
SGS's donor cap ($`V/(2N)`$ per step) binds on half of all wet edge-steps. All
three per-step limits scale with $`1/\Delta t`$.

**Courant series with the $`\Delta t`$-dependent terms removed** (storage at 6 h, Mm³):

| configuration | $`C`$ 0.7 | $`C`$ 0.5 | $`C`$ 0.35 | 0.7 → 0.35 |
|---|---|---|---|---|
| A5 recommended (hybrid limiter, Q-centring $`\theta`$ 0.9) | 4.902 | 5.060 | 5.375 | +9.6% |
| A5 recommended, $`\theta = 1`$ | 4.383 | 3.835 | 3.488 | −20% |
| A5 `--limiter positivity` ($`\theta`$ 0.9) | 4.919 | 5.108 | 5.381 | +9.4% |
| A5 `--limiter positivity`, $`\theta = 1`$ | 3.990 | 3.777 | 3.391 | −15% |
| … and `--boundary-limiter positivity` | **3.382** | **3.382** | **3.386** | **+0.1%** |
| SGS recommended | 4.334 | 3.952 | 3.602 | −17% |
| SGS `--limiter positivity` | 3.582 | | 3.326 | −7.1% |
| … and `--boundary-limiter positivity` | **3.136** | | **3.138** | **+0.06%** |
| Cartesian recommended | 3.804 | 4.082 | 4.426 | +16% |
| Cartesian positivity, boundary positivity, $`\theta`$ 0.9 | 3.524 | | 4.251 | +21% |
| Cartesian positivity, boundary positivity, $`\theta = 1`$ | 2.751 | 2.550 | 2.480 | −10% (noise) |

- With Q-centring off ($`\theta = 1`$), interior Fix B and the donor cap replaced by
  positivity scaling, and the boundary outflow freed of the same two limits,
  **A5 and SGS converge in $`\Delta t`$**. Storage agrees to 0.1%, outflow to 0.4%
  (2523 / 2528 / 2533 k m³), and the flood wave reaches the outflow boundary at
  the same time (arrival of 50 000 m³ outflow: 9938 / 9856 / 9877 s). The rms
  depth difference between Courant 0.7 and 0.35 falls from 39 cm to 4.7 cm,
  below the twin-run difference (6.5 cm).
- Each $`\Delta t`$-dependent term moves the result in its own direction. Q-centring's
  damping rate $`(1 - \theta)/\Delta t`$ grows as $`\Delta t`$ shrinks and slows the wave (arrival
  13 332 → 14 829 s, recommended). The per-step limits bind less as $`\Delta t`$
  shrinks and speed it ($`\theta = 1`$: 11 677 → 10 218 s). With interior limits
  removed, arrival converges but outflow did not (+32%) until the boundary
  limits were removed too.
- The **boundary limits were also a noise source**: interior positivity,
  $`\theta = 1`$ has an end-of-run WSE residual $`r_{\text{rms}}`$ of 343 mm (§15.2 metric) with the
  legacy boundary limits and 52 mm without (twin rms 36 cm → 6.5 cm). The
  outflow boundary of a deep channel is where the per-step volume limiter
  binds hardest.
- The converged configuration is still noisier than the recommended scheme
  (extrema 0.11 vs 0.06, $`dv_{\text{rms}}`$ 0.65 vs 0.24 m/s), but now the same at every $`\Delta t`$
  ($`r_{\text{rms}}`$ 52 / 49 mm at Courant 0.7 / 0.35).
- The square grid needs damping: Cartesian with no Q-centring and no limiters
  is chaotic (twin rms 56 cm, $`r_{\text{rms}}`$ 0.87 m at Courant 0.7, close to its $`1/\sqrt{2}`$
  limit). Its −10% trend is within that noise.
- In the recommended A5 scheme the boundary option changes little (outflow
  1009 → 1025 k m³ at Courant 0.7, none at 0.35): Q-centring dominates there.

**Consequence.** The Courant sensitivity in §15.6 is not a property of the
local-inertial scheme on A5. It comes from three $`\Delta t`$-scaled terms: Q-centring,
the per-edge volume limiter and the donor cap, in the interior and at the
boundary. The $`\Delta t`$-converged answer stores markedly less water at 6 h (3.38 Mm³)
than the recommended scheme at any Courant number (4.9–5.4 Mm³). A $`\Delta t`$-
consistent replacement must provide the damping that the A5 diamond operator
and the square grid need, with a coefficient in physical units rather than per
step. That is D4, the conservative $`\eta`$ filter. Positivity scaling with free
boundary outflow is the $`\Delta t`$-consistent limiter baseline it would run on.

### H15.8 Δt-consistent damping: the η filter (0.2.3; default C_s = 0.05 since 0.3.0)

Formerly HYDRAULICS.md §15.8. "Recommended" in this section is the 0.2.x scheme; the "Status" paragraph (opt-in) was overtaken by 0.3.0.

**Why the square grid needs damping.** Linearised and without friction, the
local-inertial step is a forward–backward integration of the wave equation:
$`q`$ is updated from the old surface, then the surface from the new $`q`$. For a
mode whose free-surface operator eigenvalue is $`\lambda`$, with $`\kappa = g\, h\, \Delta t^2 \lambda`$, the
amplification factors solve $`\mu^2 - (2 - \kappa)\mu + 1 = 0`$. For $`\kappa \le 4`$ both have
$`\lvert\mu\rvert = 1`$ exactly. Every resolved mode is neutral and the scheme has **no
numerical dissipation**; it turns through a phase $`\varphi`$ per step, with
$`\cos\varphi = 1 - \kappa/2`$. Friction is the only sink. Manning friction is quadratic, so
it vanishes to first order around slow, deep water: in a 3 m channel at
0.5 m/s with $`n = 0.035`$, a perturbation decays with an e-folding time of
6–12 minutes (along or across the flow), against a time step of a few
seconds, and in still water not at all.

On a square grid the stiffest mode is the $`2\Delta x`$ checkerboard, $`\lambda = 8/\Delta x^2`$, so
$`\kappa = 8C^2`$ and the scheme's limit is $`C^* = 1/\sqrt{2} = 0.707`$ (`lam.jl` on the Carlisle
Cartesian mesh: 0.707). At the LISFLOOD-FP value $`C = 0.7`$ the checkerboard sits
at $`\kappa = 3.92`$, 98% of the limit, and flips sign almost every step ($`\varphi = 0.91\pi`$).
A5 has no checkerboard: its cell graph is not bipartite (where three cells
meet at a vertex they are mutually adjacent, so the graph has triangles, and
no field can alternate in sign across every face). Its stiffest mode lies lower ($`C^* = 0.876`$ on Carlisle
res-18), so at $`C = 0.7`$ $`\kappa = 2.55`$ and $`\varphi = 0.59\pi`$.

Meanwhile the discrete switches inject grid-scale perturbations every step:
the Froude cap binds on a third of shallow edges, and 16–20% of shallow edges
change their limiter state from one step to the next (§15.7). With nothing to
remove it, that energy accumulates in the neutral grid-scale modes. On the
square grid near C* the checkerboard is also close to resonance with
anything that alternates step by step. Measured on Carlisle with no
Q-centring and no per-step limiters (§15.7): the Cartesian end-of-run WSE
residual is 0.87 m at Courant 0.7 and 0.21 m at 0.35 (A5: 52 mm at both),
and its twin-run divergence is 56 cm. This is the known LISFLOOD-FP
behaviour that de Almeida et al. (2012) addressed with their $`\theta`$ weighting of
the discharge, which Q-centring implements here.

**Why damping $`q`$ is the wrong place, and $`\eta`$ the right one.** Let a damping
remove a fraction $`\beta`$ of a mode per step. Applied to the discharge, as
Q-centring does ($`q' = (1 - \beta)\, q - \dots`$), the $`2 \times 2`$ amplification matrix has
$`\det = 1 - \beta`$ and $`\operatorname{trace} = 2 - \beta - \kappa`$. The Jury conditions then give
$`\kappa < 4 - 2\beta`$: **the damping lowers the stability limit**. On the square grid at
Courant 0.7 ($`\kappa = 3.92`$), any $`\beta > 0.04`$ on the checkerboard is unstable. That is
the $`\lvert\mu\rvert = 1.6`$ of Q-centring $`\theta = 0.9`$ found in §15.6. Applied instead to the
water surface after the continuity update ($`\eta' = (1 - \beta)\, \eta^+`$), $`\det = 1 - \beta`$ and
$`\operatorname{trace} = 1 + (1 - \beta)(1 - \kappa)`$, and the conditions become $`\beta < 1`$ and
$`\kappa < (4 - 2\beta)/(1 - \beta)`$. **The limit rises.** Damping the surface stabilises
the very mode that damping the discharge destabilises, provided the damping
per step stays below 1.

**The filter** (`--eta-filter C_s`, `surfacewater/eta_filter.jl`; the
"conservative free-surface high-pass filter" of the damping recommendations).
After the volume update, each cell's high-frequency residual is computed:
$`r_i = \eta_i - a_i`$, where $`a_i`$ is the cell-centre value of a weighted planar fit
to the cell and its wet neighbours. Water is then exchanged across every wet
face:

```math
F_f = C_s \sqrt{g\, h_f}\, w_f\, (r_j - r_i), \qquad h_f = \min(\eta_i, \eta_j) - z_{\text{sill}} > 0
```

- *Conservative*: the exchange is pairwise; a donor cell's filter outflows
  are scaled so that it cannot lose more than it holds.
- *Well-balanced and consistent*: constants and planes have $`r = 0`$, so a lake
  at rest and a uniform slope are untouched (`test/test_eta_filter.jl` E2,
  E6), and smooth surfaces barely move ($`r \propto \ell^2 \cdot \text{curvature}`$). It acts like a
  fourth-order ($`\nabla^4`$) operator, not a diffusion.
- *$`\Delta t`$-consistent*: the rate $`C_s \sqrt{g h} / \ell`$ is in physical units. A field is
  damped by the same amount over the same time whatever $`\Delta t`$ is (E4).
- *Wet/dry*: neighbours enter the fit with weight ramp $`\operatorname{clamp}(h_f / 5\ \text{cm}, 0, 1)`$,
  so a dry bank never enters it and nothing switches discontinuously; no
  water crosses a face whose sill is above either side's surface.
- *Strength*: on a square grid $`r = \pm 1.6\delta`$ for a checkerboard of amplitude $`\delta`$,
  and it decays by $`1 - 12.8\, C_s\, C`$ per step (E3). $`\beta < 1`$ then requires
  $`C_s < 0.11`$ at Courant 0.7.

**Linear stability** (`test/diag_step_spectrum.jl`, lake at rest, 3 m,
Courant 0.7; positivity limiter, $`\theta = 1`$):

| $`C_s`$ | Cartesian max $`\lvert\mu\rvert`$ (growing modes) | A5 max $`\lvert\mu\rvert`$ (growing modes) |
|---|---|---|
| 0 | 1.000000 (1052 neutral) | 1.001420 (304) |
| 0.02 | 1.000000 (0) | 1.000000 (0) |
| 0.05 | 0.999999 (0) | 1.000000 (0) |
| 0.08 | 0.999998 (0) | 1.000000 (0) |
| 0.12 | 1.240578 (8) | 1.000000 (0) |

(Recommended scheme with Q-centring $`\theta = 0.9`$ on the square grid: 1.601.) The
filter removes the diamond operator's slow growth on A5 already at
$`C_s = 0.02`$. On the square grid it is stable up to the predicted bound of
0.11. On a sloping, friction-dominated base flow (A5, 1‰), every $`C_s`$ is
stable.

**Uniform-flow conveyance** (frozen-coefficient test, planar res-16, slope
10⁻³, $`n = 0.03`$, mean conductance relative to Manning / maximum mean
deflection over 12 bearings):

| | $`h = 1`$ m, $`\Delta t = 2 / 8`$ s | $`h = 3`$ m, $`\Delta t = 2`$ s | $`h = 3`$ m, $`\Delta t = 8`$ s |
|---|---|---|---|
| recommended (Q-centring $`\theta`$ 0.9, hybrid limiter) | 1.000 / 0.2° | 0.999 / 0.2° | **0.889 / 8.0°** |
| recommended, $`\theta = 1`$ (hybrid limiter) | 1.000 / 0° | 1.000 / 0° | **0.927 / 4.0°** |
| positivity, $`\theta = 1`$ (± $`\eta`$ filter 0.05) | 1.000 / 0° | 1.000 / 0° | 1.000 / 0° |

In deep water at a realistic time step, the volume limiter
($`q \le h\, w / (N\, \Delta t)`$) removes up to 11% of the Manning conveyance, depending on
direction. That is the steady-flow face of the Courant sensitivity in
§15.7. Without it the scheme is exact, and the filter does not change that:
the surface is planar, so $`r = 0`$.

**Carlisle** (res-18 A5 and 20 m Cartesian, inflows + 10 mm/h, 6 h;
`--limiter positivity --q-centre-theta 1 --boundary-limiter positivity
[--eta-filter C_s]`; runs in `test/wp1_runs/d4/`):

| | storage at 6 h, $`C`$ 0.7 / 0.5 / 0.35 (Mm³) | twin rms | rms $`C`$ 0.7 vs 0.35 | extrema | $`r_{\text{rms}}`$ |
|---|---|---|---|---|---|
| A5 recommended | 4.902 / 5.060 / 5.375 | 2.3 cm | 17.5 cm | 6.0% | 31 mm |
| A5, no filter | 3.382 / 3.382 / 3.386 | 6.5 cm | 4.7 cm | 10.6% | 52 mm |
| A5, $`C_s = 0.02`$ | 3.382 / 3.388 / 3.388 | 3.2 cm | 4.2 cm | 7.4% | 51 mm |
| A5, $`C_s = 0.05`$ | 3.381 / 3.385 / 3.386 | 2.8 cm | 3.5 cm | 5.8% | 54 mm |
| Cartesian recommended | 3.804 / 4.082 / 4.426 | 2.5 µm | — | 1.8% | 43 mm |
| Cartesian, no filter | 2.751 / 2.550 / 2.480 | 56 cm | 46 cm | 21% | 872 mm |
| Cartesian, $`C_s = 0.02`$ | 2.559 / 2.487 / 2.378 | 26 cm | — | 5.7% | 299 mm |
| Cartesian, $`C_s = 0.05`$ | 2.447 / 2.356 / 2.354 | **2.3 µm** | 12.5 cm (0.5 vs 0.35: 4.4 cm) | 1.5% | 68 mm |

(Extrema and $`r_{\text{rms}}`$ at Courant 0.7, end of run, §15.2 metric.)

- On A5 the filter keeps the $`\Delta t`$ convergence of §15.7 (storage within 0.2%)
  and brings local extrema down to the recommended scheme's level. Twin-run
  and Courant divergence are both about 3 cm, against 17.5 cm Courant
  divergence for the recommended scheme.
- On the square grid, $`C_s = 0.05`$ turns a chaotic run into a reproducible one:
  twin divergence is at round-off (2.3 µm, as for the recommended Cartesian
  scheme) and extrema are lower than recommended. Storage converges between
  Courant 0.5 and 0.35. At 0.7, just under the square grid's limit of 0.707,
  it is 4% higher. $`C_s = 0.02`$ is too weak for the square grid.
- Mass balance is exact in every run, and the filter costs 15–22% in step
  throughput (a full pass over all cells; it could use the active-edge set).
- Deep-channel speed (cells ≥ 3 m deep): 1.34 m/s for A5 and 1.39 m/s for
  Cartesian ($`\Delta t`$-consistent, filtered), against 0.42 m/s for recommended A5.
  The 6 h storage difference (3.4 vs 4.9–5.4 Mm³) is mainly this extra
  resistance from the $`\Delta t`$-scaled terms.

**Planar slope, res-18.**
- *Point source* (closed boundaries, 20 h, $`\Delta t \le 2`$ s): N/S asymmetry +0.176 for
  the baseline, with or without the filter (unchanged to 10⁻⁴), against
  +0.193 for recommended.
- *Rained* (20 mm/h, open boundaries, 6 h, Courant 0.7 / 0.35): interior mean
  depth 0.0592 / 0.0596 m (baseline), 0.0603 / 0.0602 m ($`C_s = 0.05`$) and
  0.0649 / 0.0628 m (recommended), against the $`\Delta t`$-converged 0.059 m of §15.4.
  Asymmetry is below 0.01 for all. Local extrema 6.2% → 4.3% ($`C_s = 0.05`$) at
  Courant 0.7, against 1.3% for recommended; interior velocity noise 0.12 vs
  0.05 m/s.

**What the filter does not do.** The remaining noise is in the velocity
field. These are discharge patterns that circulate without moving the water
surface (one per independent cycle of the face graph, $`E - N \approx 1.5`$ per cell on A5
with its 2.5 faces per cell, against 1 on a square grid), so a surface filter cannot see them. Q-centring damped them,
at the cost of $`\Delta t`$-dependence and conveyance. On Carlisle part of the A5
velocity "noise" is shear between fast channel cells and slow bank cells.
Relative to the mean speed it rises only from 0.78 to 0.89 in cells over 3 m
deep (Cartesian 0.19 → 0.30). On the shallow rained slope it is a genuine
2.4× increase over recommended.

**Status.** The filter is opt-in; defaults are unchanged. The $`\Delta t`$-consistent
candidate for standard flow, `--limiter positivity --q-centre-theta 1
--boundary-limiter positivity --eta-filter 0.05`, meets these criteria:
- $`\Delta t`$ convergence;
- reproducibility at the recommended scheme's level (Cartesian at round-off);
- exact uniform-flow conveyance;
- Carlisle surface extrema at the recommended scheme's level.

It does not yet meet the noise criterion for velocity, or for surface extrema
on shallow sheet flow. The missing piece is a $`\Delta t`$-consistent damping of the
circulating discharge modes. That is face-momentum diffusion acting on the
edge discharges, with a coefficient in physical units and vanishing for
uniform velocity: item 4 of the damping recommendations.

### H15.9 Δt-consistent momentum damping (0.2.4; an option, off by default)

Formerly HYDRAULICS.md §15.9. Its comparisons with the full shallow-water reference were revised in §H15.10 after the reference was corrected in 0.2.6.

The $`\eta`$ filter (§15.8) cannot see discharge patterns that circulate without
moving the water surface. `--momentum-damping C_m`
(`surfacewater/momentum_damping.jl`) damps those, and only those:
- $`\Gamma_v`$ is the circulation of the face velocities around each interior mesh
  vertex. The velocity used is the component along the centre-to-centre
  line, which includes the face-tangential part from the cell vectors, so a
  uniform flow has $`\Gamma = 0`$ exactly on a skewed mesh too.
- A streamfunction $`\psi_v = -\nu\, \Delta t\, h_v\, \Gamma_v / A_v`$ is formed at each vertex.
- Each face's stored discharge changes by $`\psi_{\text{head}} - \psi_{\text{tail}}`$. Around every
  cell these changes telescope to zero, so the correction is **exactly
  divergence-free**: it moves no water, and it leaves the gravity-wave
  dynamics and their stability limit untouched. The full-step spectra are
  unchanged (`test/diag_step_spectrum.jl`).
- $`\nu = C_m\, V\, \ell_v`$, with $`\ell_v = \sqrt{A_v}`$ and $`V = \sqrt{g h}`$ (`wave`, a numerical floor)
  or the local flow speed $`\lvert u \rvert`$ (`flow`, eddy-viscosity-like). The rate is in
  physical units, so the result does not depend on $`\Delta t`$.
- Wetness weights ramp the correction off near dry faces, and vertices on
  the domain edge are left alone. It requires the diamond face gradient and
  vector friction (cell vectors every step), as in the recommended scheme.
- Tests: `test/test_momentum_damping.jl`, M1–M5 (exact divergence-freeness,
  uniform flow untouched on A5 and Cartesian, $`\Delta t`$-independent vortex decay,
  rest and mass in the full step).
- Uniform-flow conveyance (frozen test, $`h = 3`$ m, $`\Delta t = 8`$ s): 0.999 × Manning
  with 0.1° deflection on A5, and exact on Cartesian. The recommended scheme
  gives 0.889 and 8°.

**Carlisle**, A5 and Cartesian side by side. All runs use `--limiter
positivity --q-centre-theta 1 --boundary-limiter positivity --eta-filter
0.05` plus the momentum damping shown; runs are in `test/wp1_runs/d6/`.
Columns: storage at 6 h; twin-run and Courant 0.7 vs 0.35 rms depth
difference; end-of-run local extrema and velocity noise $`dv_{\text{rms}}`$ (§15.2
metric, Courant 0.7); mean speed in cells over 3 m deep.

| mesh | momentum damping | storage $`C`$ 0.7 / 0.35 (Mm³) | twin rms | Courant rms | extrema | $`dv_{\text{rms}}`$ | speed ≥ 3 m |
|---|---|---|---|---|---|---|---|
| A5 | recommended scheme | 4.902 / 5.375 | 2.3 cm | 17.5 cm | 6.0% | 0.24 | 0.42 |
| A5 | none ($`\eta`$ filter only) | 3.381 / 3.386 | 2.8 cm | 3.5 cm | 5.8% | 0.65 | 1.34 |
| A5 | wave 0.05 | 3.444 / 3.445 | 2.5 cm | 2.9 cm | 6.1% | 0.30 | 0.95 |
| A5 | wave 0.2 | 4.202 / 4.186 | 2.5 cm | 4.7 cm | 5.5% | 0.18 | 0.66 |
| A5 | flow 0.5 | 4.089 / 4.071 | 7.4 cm | 6.3 cm | 6.1% | 0.25 | 0.84 |
| Cartesian | recommended scheme | 3.804 / 4.426 | 2.5 µm | — | 1.8% | 0.11 | 0.67 |
| Cartesian | none ($`\eta`$ filter only) | 2.447 / 2.354 | 2.3 µm | 12.5 cm | 1.5% | 0.25 | 1.39 |
| Cartesian | wave 0.05 | 2.682 / 2.623 | 6 µm | 11.5 cm | 1.4% | 0.16 | 1.10 |
| Cartesian | wave 0.2 | 2.896 / 2.938 | 8×10⁻¹¹ m | 4.8 cm | 2.3% | 0.14 | 1.00 |
| Cartesian | flow 0.5 | 2.739 / 2.750 | 3×10⁻¹⁰ m | 5.6 cm | 1.8% | 0.15 | 1.08 |

(The A5 and Cartesian meshes differ in resolution and in how the DEM is
sampled, so their storages are not directly comparable; compare changes
within a mesh.)

**Rained planar slope** (res-18, 20 mm/h, Courant 0.7), against the
recommended scheme (in brackets):
- interior mean depth 0.0605–0.0608 m (0.0649; $`\Delta t`$-converged 0.059);
- extrema 3.1% / 2.7% / 2.7% for wave 0.05 / wave 0.2 / flow 0.5 (1.3%);
- $`dv_{\text{rms}}`$ 0.10 / 0.054 / 0.063 m/s (0.052);
- N/S asymmetry +0.011 / +0.028 / +0.025 (−0.005; $`\eta`$ filter only +0.006).

**Findings.**
- The circulating modes are the velocity noise. Damping them removes it
  without touching the water-surface dynamics. At wave 0.2 it is at or below
  the recommended scheme on every mesh (A5 0.18 vs 0.24 m/s), and the
  runs stay $`\Delta t`$-converged (A5 storage within 0.4%, Cartesian within 2.2%).
  Cartesian runs become reproducible to 10⁻¹⁰ m.
- **It is an eddy viscosity, and its strength is a modelling choice with a
  first-order effect.** Lateral momentum exchange slows the channels (deep
  speed 1.34 → 0.66 m/s on A5) and raises 6 h storage, by 2% (wave 0.05) to
  24% (wave 0.2) on A5 and 11% to 25% on Cartesian (at Courant 0.35). In 3 m of water on these
  meshes $`\nu \approx 5`$–20 m²/s for $`C_m = 0.05`$–0.2, one to two orders of magnitude
  above typical depth-averaged turbulent viscosities. The recommended
  scheme's Q-centring adds the same kind of resistance implicitly, more
  strongly and $`\Delta t`$-dependently (deep speed 0.42 m/s).
- **Polygon dependence.** For the strong settings the relative effect is
  similar on both meshes (wave 0.2: +24% A5, +25% Cartesian; flow 0.5: +20%,
  +17%). For wave 0.05 it is not (+2%, +11%). On A5 the vertex operator adds
  a small directional bias on the planar slope (asymmetry up to 0.03). The
  vertex fans are irregular there (three or four cells per vertex), and the
  operator weights them by dual area only.
- Cost: 10–30% more step time on top of the filter.

**Consequence.** With the $`\eta`$ filter and the momentum damping, a
$`\Delta t`$-consistent scheme is reproducible and convergent, and its noise matches
the recommended scheme. What it cannot decide is how much lateral momentum
exchange is right. The local-inertial equations have neither advection nor
a turbulence closure, so that amount is set by $`C_m`$, and the answer moves
6 h storage by up to a quarter. Settling it needs a reference that resolves
these terms: a full shallow-water (HLL/HLLC) solver on the same polygon
meshes, with a physical eddy viscosity.

### H15.10 A full shallow-water reference solver (0.2.5; corrected in 0.2.6)

Formerly HYDRAULICS.md §15.10. The SWE solver is now described in HYDRAULICS.md §10. The A5 numbers predate the DEM registration fix of 0.8.0 (§H15.14: Carlisle 6 h SWE storage on A5 2.690 → 2.641 Mm³).

`--flow-model swe` (`surfacewater/swe_reference.jl`, `swe_types.jl`) solves
the full 2-D shallow-water equations, advection included, on the same meshes,
beds, sources and boundaries as the local-inertial solvers. It exists to be
the dissipation target that §15.9 asked for: a scheme whose momentum
transport and numerical dissipation come from the equations and a standard
Riemann solver, not from a tuned damping coefficient.

> **0.2.6 correction.** The 0.2.5 solver had two defects on thin films over
> a slope (rain-on-grid), both found by comparing with analytic solutions:
> the second-order hydrostatic reconstruction used cell-centre beds at the
> faces, and the semi-implicit friction took $`\lvert q \rvert`$ from the predicted state.
> Together they slowed shallow sheet flow by 36–80% and made the reference
> too dissipative: 6 h Carlisle storage fell from 3.44 to 2.69 Mm³ (A5) and
> from 2.63 to 2.33 Mm³ (Cartesian) when they were fixed. The comparisons
> below are with the corrected solver; the 0.2.5 conclusions about the
> momentum damping (that $`C_m = 0.05`$ matched the reference) do not hold.

**Scheme.** A cell-centred finite-volume method on arbitrary polygons:
- HLLC flux (Toro) in each face's normal–tangential frame, with the
  two-rarefaction wave-speed estimate and the dry-bed limits.
- Hydrostatic reconstruction (Audusse et al. 2004) at the face bed
  $`z_f = \max(z_{iL}, z_{jR})`$, with each side's face bed $`z_{iL} = \eta_{iL} - h_{iL}`$ taken
  from the reconstructed states ($`z_i`$ at first order) and the centred bed
  source $`\tfrac12 g (h_{iL} + h_i)(z_{iL} - z_i)`$ — the second-order scheme of Audusse et
  al. (2004, §4). An edge sill above both cell beds also bounds $`z_f`$. This
  keeps depths non-negative and a lake at rest exactly at rest. Each cell's
  pressure correction is taken relative to its own $`\tfrac12 g h_i^2`$, so the balance
  holds even where the polygon's face normals don't close exactly (the A5
  cells are spherical).
- Order 2 (default; `--swe-order 1` for first order):
  - MUSCL with weighted-least-squares gradients of $`\eta`$, h, u, v and the
    Barth–Jespersen limiter (the face depth comes from h's own limited
    reconstruction, so it stays within the neighbours' depths);
  - first order next to dry cells;
  - SSP-RK2 in time.
- Manning friction semi-implicit in each stage, with $`\lvert q \rvert`$ from the stage's
  start, so that its fixed point is exactly Manning's normal flow. An
  optional eddy viscosity $`\nu_t = C_E\, h\, u_*`$ (`--swe-viscosity C_E`, default 0).
- Boundaries:
  - Closed: a reflecting wall;
  - Critical;
  - ZeroGradient (and FixedWSE/FixedQ until implemented): transmissive for
    outflow only, matching the standard solver. A fully transmissive variant
    is used only in benchmarks (`swe_open_inflow`).
- $`\Delta t = C \min_i A_i / \sum_f w_f s_f`$, with the face wave speed $`s_f`$ the faster of
  the two cells. `step_swe!` sub-steps internally when the run loop's $`\Delta t`$
  (chosen before the sources are applied) exceeds the stable step.

Volume is `state.volume` and the cell discharge $`(hu, hv)`$ is `state.qvec_u/v`,
so rainfall, inflows and outflow accounting are the ones the other solvers
use. Every pass is a per-face kernel or a per-cell gather over a fixed CSR
index, with no atomics, Dicts or Symbols and with Int8 boundary codes, the
layout a GPU backend needs.

**Verification** (`test/test_swe_reference.jl`, A5 and Cartesian):
- Lake at rest over an island stays at rest to round-off (S1). Closed
  sloshing conserves mass to round-off and stays positive (S2).
- Stoker dam break: L1 depth error 0.0219 → 0.0131 (order 1) and
  0.0094 → 0.0042 (order 2) as the grid halves (S3). Ritter dry-bed front
  within 5% (S4).
- Open boundaries: storage + outflow = initial volume (S5).
- Uniform Manning flow at 1 m holds normal depth and velocity: A5 0.14% /
  0.4%, Cartesian 0.05% / 0.15% (S6).
- Thin sheet flow at 2 cm, where the bed step across a face exceeds the
  depth: Cartesian 0.04% / 0.1%, A5 within 8% (S10). Order 1 cannot do
  this (velocities 37–67% low): first-order hydrostatic reconstruction is
  not a rain-on-grid reference.
- Rained 0.1% plane, 20 mm/h, 6 h: the interior depth profile matches the
  kinematic steady state $`h = (r\, x\, n / \sqrt{S})^{0.6}`$ within 1–3 mm on both meshes.
- The eddy viscosity removes shear energy (S8). HDF5 frames carry the SWE
  velocity (S9).

**Polygon consistency on a smooth problem** (`test/bench_swe_dambreak.jl`).
A circular dam break, 60 s, flat frictionless bed, on A5 res-16 and on a
Cartesian grid of the same cell area, each compared with a Cartesian grid
four times finer:
- Mean $`\lvert h - \text{fine} \rvert`$: A5 0.097 m and Cartesian 0.092 m at order 1;
  0.063 m and 0.056 m at order 2.
- Azimuthal spread (0 for an isotropic scheme): 0.034 and 0.020 m at order
  1; 0.045 and 0.036 m at order 2.

The two meshes are equally accurate to within about 10%. A5 is slightly less
isotropic.

**Carlisle** (6 h, 10 mm/h rain, `--dt-max 10`; runs in `test/wp1_runs/r1b/`).
The reference converges in its own numerical parameters:

| | A5 res-18 | Cartesian 20 m |
|---|---|---|
| storage, order 2, $`C`$ 0.7 (Mm³) | 2.690 | 2.331 |
| $`C`$ 0.35 | 2.690 (rms $`\Delta h`$ 0.2 cm) | 2.331 (1.6 cm) |
| twin (rain × $`(1 + 10^{-10})`$), rms $`\Delta h`$ | 3×10⁻⁴ m | — |
| `--swe-viscosity 0.3` | 2.690 (0.2 cm) | 2.332 (0.1 cm) |
| order 1 | 3.776 | 2.911 |
| arrival (s; 50 000 m³ out) | 6 688 | 5 736 |

Clamped volume is 0 and the mass-balance error a few m³ in every run.
Second- against first-order is a 25–40% storage difference: first order is
not a reference here. A CPU run costs about 8× the steps of the
local-inertial schemes, because the step is bounded by $`\lvert u \rvert + \sqrt{g h}`$ summed
over the faces; on the GPU (`--backend gpu`) the 10 m Cartesian reference
(146 000 cells) took 36 minutes.

**Local-inertial schemes against the reference, same mesh** (frame 24,
$`t \approx 20\,700`$ s; `test/diag_vs_reference.jl`).
- Columns: storage ratio; rms depth difference over wet cells; CSI and bias
  of the extent at 0.1 m; mean speed ratio in cells over 3 m deep.
- Every Δt-consistent run uses `--limiter positivity --q-centre-theta 1
  --boundary-limiter positivity --eta-filter 0.05` plus the momentum damping
  shown. "0.2 scheme" is the 0.2.x default.

| mesh | run | storage | rms $`\Delta h`$ | CSI | bias | speed ≥ 3 m |
|---|---|---|---|---|---|---|
| A5 | SWE order 1 | 1.394 | 0.35 m | 0.56 | 1.21 | 0.75 |
| A5 | 0.2 scheme | 1.802 | 0.51 m | 0.48 | 1.45 | 0.40 |
| A5 | $`\eta`$ filter only | 1.260 | 0.29 m | 0.61 | 1.07 | 1.18 |
| A5 | wave 0.05 | 1.280 | 0.31 m | 0.60 | 1.09 | 0.83 |
| A5 | wave 0.2 | 1.540 | 0.46 m | 0.53 | 1.28 | 0.60 |
| A5 | flow 0.5 | 1.504 | 0.46 m | 0.55 | 1.25 | 0.73 |
| Cartesian | SWE order 1 | 1.244 | 0.27 m | 0.62 | 0.99 | 0.88 |
| Cartesian | 0.2 scheme | 1.620 | 0.47 m | 0.54 | 1.23 | 0.50 |
| Cartesian | $`\eta`$ filter only | 1.049 | 0.19 m | 0.68 | 0.86 | 0.99 |
| Cartesian | wave 0.05 | 1.144 | 0.21 m | 0.67 | 0.90 | 0.81 |
| Cartesian | wave 0.2 | 1.236 | 0.26 m | 0.64 | 0.96 | 0.73 |
| Cartesian | flow 0.5 | 1.168 | 0.22 m | 0.66 | 0.92 | 0.80 |

- **Every local-inertial scheme is more dissipative than the reference,
  and the momentum damping only adds to it.** The $`\eta`$ filter alone is
  closest on both meshes (+5% storage on Cartesian, +26% on A5); each
  damping setting stores more. The 0.2 scheme stores 62–80% more.
- **On A5 the local-inertial excess is larger.** It is not at the
  boundaries (more than 20 cells from the domain edge: +668 of +691 k m³)
  and is spread over every depth class, the largest part (about 200 k m³)
  on cells the reference has dry. SWE order 1 shows the same pattern, more
  strongly (+322 k m³ on those cells). Both use a step bed with face sills
  $`\max(z_i, z_j)`$; the second-order reference reconstructs a sloping face bed,
  across which thin films leave shallow hollows that a step bed holds. So
  on Carlisle at ~20 m much of the remaining gap is the bed representation,
  not the dissipation.

**Resolution.** A Cartesian refinement (10, 20 and 40 m grids, all averaged
from the 5 m LiDAR), each run with the reference and the local-inertial
schemes, and a cross-mesh map to the 10 m reference (nearest cell centre):

| run | 40 m | 20 m | 10 m | CSI vs SWE 10 m (20 m run) |
|---|---|---|---|---|
| SWE, order 2 | 3.154 | 2.331 | 2.107 | 0.53 |
| $`\eta`$ filter only | 3.268 | 2.447 | 2.278 | 0.56 |
| $`\eta`$ filter + wave 0.05 | 3.572 | 2.682 | 2.420 | — |
| 0.2 scheme | 4.553 | 3.804 | 3.833 | — |

(6 h storage, Mm³; arrival of the reference 8 971 / 5 736 / 5 031 s.)

- The reference converges quickly (differences 0.82, then 0.22 Mm³;
  extrapolated about 2.03 Mm³). The $`\eta`$ filter converges alongside it,
  4–8% above (extrapolated about 2.24: the local-inertial limit), and at
  20 m its flood extent matches the fine reference as well as the 20 m
  reference does (CSI 0.56 against 0.53). Momentum damping adds a further
  6–10%. The 0.2 scheme does not converge at all (3.80 → 3.83): its
  Q-centring resistance grows as $`\Delta t`$ shrinks with the cells.
- A5 res-18 (cells of a 22 m square) sits between the 20 and 40 m Cartesian
  references: storage 2.690 and CSI 0.47 against the 10 m reference place it
  at about 28–29 m. The smooth dam break shows no such gap, so it comes from
  channels narrower than a cell (the Petteril and Caldew are one or two cells
  wide); a straight-channel series across orientations and resolutions
  tests that directly.
- Swapping beds between the meshes (each cell takes the bed of the nearest
  cell of the other mesh) breaks narrow channels whichever way it goes, so
  bed and cell geometry cannot be separated that way.

**Consequences.**
- On a given mesh and bed, the $`\Delta t`$-consistent scheme with the $`\eta`$ filter alone
  is the closest local-inertial configuration on both polygon types and at
  every resolution tested; the momentum damping moves it away from the
  reference (its case rests on velocity noise alone, §15.9), and the 0.2
  scheme is far from it and not resolution-convergent.
- The remaining local-inertial excess on A5 is mostly a bed-representation
  effect shared with first-order SWE, and the A5/Cartesian difference on
  Carlisle is as large as a factor-two change in resolution. Polygon
  consistency of the hydraulics is best judged on synthetic problems, and of
  the topography on resolution sequences and channel tests.

### H15.11 Defaults in 0.3.0

Formerly HYDRAULICS.md §15.11. These are still the standard-flow defaults in 0.9.3 (HYDRAULICS.md §1–§8, §11). The A5 numbers predate the DEM registration fix of 0.8.0 (§H15.14).

From 0.3.0, `--scheme recommended` for **standard flow** is the $`\Delta t`$-consistent
scheme, and open boundaries (standard and SGS) are normal-depth free
outflows. Against the 0.2.x default (`--scheme v0.2`), four options change:

| Option | 0.3.0 (`recommended`) | 0.2.x (`--scheme v0.2`) |
|---|---|---|
| Wet/dry limiter | positivity (one scale per donor cell), also at open boundaries (`--limiter positivity --boundary-limiter positivity`) | hybrid; legacy at boundaries |
| Momentum smoothing | none (`--q-centre-theta 1`) | consistent Q-centring, $`\theta = 0.9`$ |
| Damping | $`\eta`$ filter, $`C_s = 0.05`$ (`--eta-filter 0.05`, §15.8) | none |
| Open boundaries (also SGS) | normal-depth free outflow (`--open-boundary normal`, below) | the pre-0.3.0 extrapolation |

The diamond-wetdry face gradient, vector friction and the local CFL are
unchanged; so is SGS apart from its open boundaries (no reference exists yet
with a sub-grid bed).
`--momentum-damping` (§15.9) stays available and off. `--scheme v0.2`
reproduces 0.2.x results exactly (Carlisle, 4 h, `--cell-order file`, every
frame, A5 and Cartesian).

**Open boundaries.** A ZeroGradient (open) face extrapolates a ghost water
level from the boundary cell and an interior neighbour. Before 0.3.0 the
neighbour chosen was the most *outward* one — a comparison with the wrong
sign — which is one running along the boundary, so the slope ran along the
edge: zero at a uniform outlet (no head; water held back in the edge cells)
and, on a narrow domain, a spurious outflow through the side edges. With
the inward neighbour, extrapolating the *water* slope still has a flat pond
at the edge as a fixed point (on the 4 km rained plane the Cartesian outlet
ponded to 0.42 m). `--open-boundary normal` therefore extrapolates the
*bed* slope from the inward neighbour at the boundary cell's own depth
(zero gradient of depth: a free outflow at normal depth, as the SWE
transmissive boundary). On the rained 0.1% plane the last 250 m before the
outlet go from 0.22 m (A5) and 0.13 m (Cartesian) to 0.099 and 0.095 m;
the kinematic depth there is 0.097 m (`test/test_open_boundary.jl` T-BC11,
T-BC12). `--open-boundary legacy` keeps the old behaviour (`--scheme v0.2`,
`legacy`).

**Why.** Against the full shallow-water reference (§15.10, corrected solver;
the 0.3.0 default including the open boundaries):
- *Same mesh, Carlisle 6 h:* the 0.3.0 scheme stores 0.99× the reference on
  Cartesian (2.297 against 2.331 Mm³) and 1.25× on A5 (3.363 against
  2.690); the 0.2 scheme 1.62× and 1.80×, with deep channels moving at
  0.40–0.50 of the reference's speed. Adding momentum damping only
  increases storage.
- *Resolution (Cartesian 40/20/10 m):* 3.265 / 2.297 / 2.035 Mm³ against the
  reference's 3.154 / 2.331 / 2.107 — within 4% at every resolution and
  converging with it. The 0.2 scheme does not converge (3.80 → 3.83 Mm³
  from 20 to 10 m), because its Q-centring resistance grows as $`\Delta t`$ shrinks
  with the cells.
- *SGS:* the open-boundary fix changes Carlisle 6 h storage by −0.8%
  (4.334 → 4.299 Mm³).
- *Time step:* halving the Courant number changes 6 h storage by 0.2% (A5)
  and 4% (Cartesian) with the $`\eta`$ filter (§15.8), and by 10% and 16% with the
  0.2 scheme.
- *Planar tests* (0.1% slope, 20 mm/h rain or a 10 m³/s point source, 6 h,
  A5 res-18 and an equal-area Cartesian grid; `test/wp1_runs/v030/`): in
  the interior both schemes are the same and match the kinematic steady
  depth within 1–4 mm. The point-source spread agrees with the reference
  (CSI 0.89 on A5, 0.96 on Cartesian at 0.02 m; rms 9 and 4 mm). Next to
  the open outlet edge the 0.2 scheme ponds (0.34 and 0.26 m in the last
  250 m; the 0.3.0 default 0.099 and 0.095 m; kinematic 0.097 m).

**Trade-off.** Without Q-centring the standard solver keeps more grid-scale
velocity noise in deep channels: $`dv_{\text{rms}}`$ 0.65 m/s on A5 Carlisle against
0.24 m/s for the 0.2 scheme (§15.9). The water surface is as smooth (the $`\eta`$
filter, §15.8). Where velocities matter more than conveyance,
`--momentum-damping 0.05` removes most of the noise (0.30 m/s) for 6–10%
more storage.

### H15.12 Channel representation: A5 against Cartesian (0.3.2)

Formerly HYDRAULICS.md §15.12. Cases `channel` and `channel_series`, TEST_CASES.md §7.

*Question.* Does the A5 mesh represent a narrow channel at an arbitrary
orientation better than a Cartesian grid of the same cell area, which
staircases a diagonal channel?

*Series* (`test/channel_bench/`, `docs/TEST_CASES.md` §7):
- **Geometry.** A straight rectangular channel, 20 m wide with 2 m banks, cut into a 2 km
  valley whose floodplain rises across the valley at 0.5%. The bed slope is 0.1% along the channel, and the
  bed steepens to 2% at $`s = 0.3\,L`$ (a hydraulic control upstream of the
  outflow edges). $`Q = 20`$ m³/s enters at $`s = -0.45\,L`$. Every edge is open, and
  24–71 % of the inflow left through the upstream edge, so the $`\Delta\eta`$ values below are biased
  low (Paper 1 issue I2). From 0.10.0 the cases close the valley upstream (`TEST_CASES.md` §7).
- **Mesh.** The cell-mean bed is sampled
  analytically by Halton points, as `sample_dem_mean!` does for a raster.
- **Cases.** 7 orientations (0–90°) × 2 cross-channel offsets (0 and $`\tfrac12`$ cell) ×
  A5 res 17–20 (cells 44, 22, 11, 5.6 m) and equal-area Cartesian grids.
- **Solvers.** Full SWE (`--flow-model swe`) and the 0.3.0 local-inertial
  default. Each run lasts 3 h; the res-20 runs were on the GPU.
- **Metric.** $`\Delta \eta`$ is the mean
  water-surface error over the channel cells of the reach $`s \in [-0.3\,L,\ 0.05\,L]`$,
  against the 2-D normal flow ($`h_n = (Qn/(W\sqrt{S}))^{0.6} = 0.97`$ m);
  lost conveyance shows as $`\Delta\eta > 0`$. The runs are steady, or close to it:
  outflow/inflow is 0.89–1.01 at 44 and 22 m and within 0.5% of 1 from
  11 m, and the stage changes by less than 4 cm between the last two frames,
  except up to 0.14 m in some 22 m SWE runs.

*Results* (mean $`\Delta \eta`$ over the two offsets; figures `docs/figures/channel_vs_resolution.png`
and `channel_vs_angle.png`). Columns 0°–90° are the channel orientation (0° = channel along the x-axis); "spread" is max − min over orientations.

| solver | cell | mesh | 0° | 15° | 30° | 45° | 60° | 75° | 90° | rms | spread |
|---|---|---|---|---|---|---|---|---|---|---|---|
| SWE | 11 m | A5 | 0.71 | 0.71 | 0.57 | 0.49 | 0.25 | 0.07 | 0.13 | 0.49 | 0.64 |
| SWE | 11 m | Cartesian | 0.18 | 0.30 | 0.43 | 0.53 | 0.43 | 0.28 | 0.17 | 0.35 | 0.36 |
| SWE | 5.6 m | A5 | 0.29 | 0.17 | 0.17 | 0.15 | 0.00 | −0.05 | −0.01 | 0.15 | 0.34 |
| SWE | 5.6 m | Cartesian | 0.03 | 0.05 | 0.11 | 0.12 | 0.12 | 0.08 | 0.03 | 0.09 | 0.09 |
| LI | 11 m | A5 | 0.50 | 0.51 | 0.45 | 0.33 | 0.10 | 0.06 | −0.06 | 0.35 | 0.57 |
| LI | 11 m | Cartesian | 0.23 | 0.12 | 0.29 | 0.48 | 0.30 | 0.27 | 0.22 | 0.29 | 0.36 |
| LI | 5.6 m | A5 | −0.08 | −0.04 | −0.02 | 0.11 | 0.00 | −0.01 | −0.06 | 0.06 | 0.19 |
| LI | 5.6 m | Cartesian | 0.09 | −0.05 | 0.00 | 0.16 | 0.00 | 0.10 | 0.09 | 0.09 | 0.21 |

- *Resolution.* Both meshes converge in the same way: $`\Delta\eta \approx 1.1`$ m at 44 m
  cells (the channel is not resolved) and 0.8–1.0 m at 22 m, falling to
  0.3–0.5 m at 11 m and $`\le 0.15`$ m at 5.6 m.
- *Orientation.*
  - Cartesian behaves as expected: worst at 45°, best along the axes.
  - A5 is **not** orientation-free. It is worst at 0–15° and best at 60–90°,
    with a spread over orientations as large as Cartesian's or larger.
  - At 45° the two are equal (SWE, 11 m: 0.49 against 0.53 m).
  - With SWE, A5 has the larger rms error at every resolution from 22 m.
- *Why A5 has preferred directions.* Over a domain this size, A5 is a
  periodic tiling: every face normal lies in one of six directions (2°,
  41°, 103°, 146°, 155°, 173° from east, mod 180°; the same at res 17 and
  19). The largest gap between them is 62° (41°–103°), against 90° on a
  Cartesian grid. Face alignment alone does not explain the pattern,
  though: A5 does worst along 0–15°, where it has faces at 2° and 173°.
  The mechanism is open.
- *Local-inertial against SWE.*
  - On these in-bank cases the 0.3.0 default is
    as close to the analytic stage as SWE, or closer. At 5.6 m on A5 its rms
    is 0.06 m against SWE's 0.15 m, which keeps 0.29 m at 0°.
  - At coarse resolution, local-inertial spills onto the floodplain where the
    channel is unresolved, much more on Cartesian (up to 62 m of wet
    floodplain per metre of reach at 44 m) than on A5 (14 m). SWE barely
    spills ($`\le 6`$ m).
  - `--momentum-damping 0.05` changes the median $`\Delta \eta`$ by less than 0.05 m,
    except Cartesian at 11 m (0.29 → 0.14 m).

*Conclusion.* For a straight channel 0.5–4 cells wide, A5 gives no
systematic advantage over a Cartesian grid of the same cell area. It
trades Cartesian's 45° weakness for its own preferred directions; any
benefit of A5 for diagonal flow would have to show elsewhere than in
channel conveyance at a given resolution. This series uses one location
(51° N, 0° E); A5's local face directions vary between dodecahedron faces,
so the orientation pattern will differ elsewhere.

### H15.13 SGS conveyance (0.7.0)

Formerly HYDRAULICS.md §15.13. The 0.7.0 SGS rewrite, whose scheme is HYDRAULICS.md §9.

*Question.* Until 0.6.0 SGS stored 2.5× the SWE reference at the Carlisle peak
(26.7 Mm³), with its water surface metres higher. Measurement or conveyance?
(Plan: `projectinstructions/FloodA5_SGS_Conveyance_Fix_Plan_2026-11.md`.)

*Diagnosis* (case `sgs_strip`, `docs/TEST_CASES.md` §2c,
`notebooks/04_sgs_strip.ipynb`). Storage was measured correctly; conveyance
was not. Edge curves were tabulated on each cell's own levels and stopped
growing at the cell's highest DEM sample, and the kernel averaged the two
cells' A and R: overbank a 20 m strip's faces carried 39% (channel) and 2.5%
(floodplain) of their true flow area. In bank the legacy donor cap, $`V/(2N)`$
per face per step, held channel cells brim-full.

*Changes* (§9): one table per face on the face's own levels, continued above
the profile; the 2-D conveyance form $`K = \sum h^{5/3}`$; positivity limiting; a
time step from the hydraulic depth and from the faces' flow areas (cells
holding a sliver of a channel); flow-path geometry for partly wet cells;
connectivity (activation levels); tables from a per-cell working grid; DEM
profiles for boundary sides and a valley-floor outflow slope; Courant 0.5.

*Results.* Strip (analytic 2-D level −0.267 / +0.372 m): Cartesian 20 m
−0.279 / +0.362 m, A5 −0.277 / +0.340 m (2-D for the A5 strip's own width
+0.290; local-inertial on the same mesh +0.390); 0.6.0: −0.001 / +4.75 m and
still filling. Without the flow-path geometry A5 was 0.054 m high in bank;
without the face-area time-step limit, cells holding a sliver of the channel
oscillated and held it up by up to 0.5 m. A wall narrower than a cell holds
(case `planar_wall`; 0.6.0 passed 58–64% of the inflow).

*Carlisle at the peak* (`carlisle_peak`, `carlisle_peak_fine`). SGS is unstable
at Courant 0.7 in deep, fast channel flow (cell-scale level oscillations);
0.5 and 0.35 agree (5.94 / 5.96 Mm³). Against 5 m Cartesian references, with
the 5 m results aggregated onto the 22 m cells (water level where at least
half the cell is wet), at 55.5 h on A5:

| 22 m model | vs 5 m SWE: storage | level, median (rms) | vs 5 m LI: storage | level, median (rms) |
|---|---|---|---|---|
| SWE | 1.24 | +0.36 (0.54) m | 1.47 | +0.78 (0.81) m |
| local-inertial | 0.94 | −0.16 (0.25) m | 1.12 | +0.25 (0.35) m |
| SGS | 0.70 | −0.50 (0.54) m | 0.83 | −0.14 (0.24) m |

The 22 m SWE run is not a reference (24% more storage than 5 m SWE). SGS
reproduces the fine-grid local-inertial solution best, as a sub-grid scheme
for these equations should; but the local-inertial equations convey more than
SWE at 5 m (0.84 of its storage, levels 0.3–0.4 m lower) — the momentum losses
they omit — and 22 m local-inertial lands close to 5 m SWE only because its
smoothed bed under-conveys. Open: how to judge the 22 m models against the
5 m runs, and whether SGS needs those momentum losses.

### H15.14 DEM registration and the SGS critical-flow limit (0.8.0)

Formerly HYDRAULICS.md §15.14. Both changes are current (HYDRAULICS.md §1, §9.1, §9.2).

*DEM registration.* GDAL rasters are pixel-is-area: the geotransform gives
the corner of the top-left pixel, and a pixel's value belongs at its centre.
`_affine_to_pixel` returns corner-based pixel coordinates, which `_bilinear`
used as centre-based ones, so every sample until 0.7.1 was taken half a pixel
east and south of its point (on a 5 m DEM 2.5 m each way; on a slope of
1:100 that is 3.5 cm of bed). Now `_bilinear` interpolates between pixel
centres, holds the edge value within half a pixel of the raster's edge, and
falls back to the containing pixel next to nodata (`test/test_dem_registration.jl`).
Meshes record `dem_registration` (absent: sampled before 0.8.0; a warning on
`--meshload`) and SGS tables are layout 4. Raster-aligned Cartesian meshes
(`generate_cartesian_mesh_raster`, the Carlisle 20 m and 5 m grids) take the
raster's pixels and are unchanged: their runs are bit-identical. The A5 runs
move by round-off-sized amounts on real terrain: Carlisle 6 h SWE storage
2.690 → 2.641 Mm³ (−1.8%), at the peak +1.7%; local-inertial −0.1%; the
thin `planar_wall` ridge seen by the cell-mean beds 5.361 → 5.387 m.

*Critical-flow limit* (§9.2). The local-inertial equations have no advection,
so nothing stops a face passing more than critical flow where the water falls
away from it. SGS faces are now capped at $`\sqrt{g}\,(2/3)^{3/2}\, C(E)`$, with
$`C = \sum dx\,(E - a_p)^{3/2}`$ the face's critical integral at the upstream level
(`--sgs-critical on`, default). On `planar_embankment` the notch (4 m wide,
sill 5.0 m) passed ≈ 9.8 m³/s at 1.07 m of head in 0.7.x, 30% above
critical; now 8.24 m³/s at 1.38 m between 5 and 6 h (weir 11.07): the pond
stands 0.33 m higher (6.41 m) and 26% less water is downstream at 6 h
(115 000 m³, was 155 000). On `sgs_strip` the levels in the measuring reach
are unchanged to the millimetre, but the cap binds on the 2.1% outlet reach
(supercritical; the cap neglects the velocity head): SGS holds 1.2–2.0% more
water over the whole strip, all of it below x = 3000 m (Cartesian in bank
13 361 against 13 103 m³; with `--sgs-critical off` 13 103 exactly, so the
DEM fix changes nothing there). Including the velocity head in $`E`$ would
remove this; whether to do so belongs with the hydraulic formulations.

*Carlisle against the 5 m SWE benchmark* (decided 2026-11-23; case
`carlisle_peak_fine` now compares every 22 m run of `carlisle_peak` with both
5 m runs, aggregated onto the 22 m cells). At 55.5 h, A5 res 18 unless noted:

| 22 m model | vs 5 m SWE: storage | level median (rms) | CSI | vs 5 m LI: storage | level median (rms) | CSI |
|---|---|---|---|---|---|---|
| SWE | 1.26 | +0.39 (0.56) m | 0.81 | 1.49 | +0.82 (0.84) m | 0.78 |
| SWE, Cartesian 20 m | 1.12 | +0.15 (0.29) m | 0.85 | 1.33 | +0.55 (0.58) m | 0.82 |
| local-inertial | 0.94 | −0.18 (0.25) m | 0.85 | 1.12 | +0.24 (0.34) m | 0.84 |
| local-inertial, Cartesian 20 m | 0.95 | −0.22 (0.29) m | 0.85 | 1.12 | +0.20 (0.32) m | 0.85 |
| SGS, critical limit off (0.7.x hydraulics) | 0.71 | −0.49 (0.53) m | 0.77 | 0.84 | −0.14 (0.23) m | 0.81 |
| **SGS (0.8.0)** | **0.74** | **−0.47 (0.52) m** | **0.81** | **0.87** | **−0.12 (0.16) m** | **0.85** |

(5 m local-inertial stores 0.84 of 5 m SWE: 7.07 against 8.38 Mm³.) The limit
improves SGS against both 5 m runs — storage +3–4%, CSI +0.04, rms against
5 m local-inertial 0.23 → 0.16 m (against 5 m SWE within ±0.02 m either
way) — and stays on. SGS is the 22 m model
closest to the 5 m local-inertial solution in level and extent at all three
times (storage: 0.87 against 1.12–1.16 for cell-mean local-inertial; at 55.5 h
marginally the further of the two). Against 5 m SWE it fails the agreed bar
(`carlisle_peak_fine`, an expected failure): the gap is the hydraulics, not
the geometry — at 5 m the local-inertial equations themselves store 16% less
than SWE, and the cell-mean 22 m run matches SWE's storage only because its
smoothed beds store ~15% more than the 5 m local-inertial run. A sub-grid
geometry with local-inertial hydraulics cannot close that gap; a formulation
that keeps the momentum losses the local-inertial equations omit can (plan:
pluggable hydraulic formulations on the SGS geometry,
`projectinstructions/PROJECT_STATE.md`). Open: where at 5 m SWE holds the
extra 1.3 Mm³ (bends, constrictions, the bridges' reaches), which says which
momentum terms matter.

### H15.15 The SGS checkerboard: sources and the adaptive time step (0.9.0)

Formerly HYDRAULICS.md §15.15. `--source-order post` has been the SGS default since 0.9.0 (HYDRAULICS.md §9.6, §11.3).

*Symptom.* Since 0.7.0 the SGS water surface on Carlisle broke into
cell-scale noise on most mesh families before or at the Eden's peak
(notebook 06 §8): at 55.5 h 36–42% of the fully wet cells were local level
extrema on Cartesian, rotated Cartesian and rHEALPix (0.1% for
local-inertial), maximum depths reached 11 m against 6.8 m, and the noise
started at times from 1.5 h (rHEALPix) to 50 h (hexagons); A5, ISEA3H and the
jittered Voronoi mesh stayed smooth. Every onset was within 20–40 m of an
inflow cell. Ruled out on the Cartesian mesh: the Courant number (0.35 gives
the same onset at a lower amplitude), the critical-flow limit, the flow-path
geometry, lumped conveyance, gradient correction, the $`\eta`$ filter (standard
flow is smooth with and without it); component friction delays the onset on
Cartesian only. Q-centring at $`\theta = 0.9`$ suppresses it but stores 50% more
water (rHEALPix, 4 h).

*Mechanism.* Sources were added to their cells before the face fluxes were
computed (`--source-order pre`). The Eden inflow (≈ 900 m³/s at the peak)
adds $`Q\,\Delta t \approx 1150`$ m³ a step to a 493 m² channel cell, 2.4 m of level, which
its four faces take back within the step: the level the faces see is the
stored level plus $`Q\,\Delta t / a`$, so it moves with $`\Delta t`$ by $`Q/a \approx 1.85`$ m per second
of $`\Delta t`$. The adaptive $`\Delta t`$ in turn follows the levels and face areas of these
cells (the SGS face rate, `_sgs_face_rate`). A step-by-step trace of the
inflow cell and its neighbours on Cartesian at 46.5 h shows an exact steady
state for hundreds of steps, then one change of $`\Delta t`$ (1.28 → 0.83 s) that
starts an oscillation of the inflow cell against its neighbours with a
period of ≈ 7 steps (9 s) — the cell's gravity mode, $`\omega = \sqrt{g \sum A_f / L_f / a} = 0.65`$ s⁻¹ — during which $`\Delta t`$ oscillates with it (1.28, 1.24, 1.18, 1.11,
1.06 s …) and the amplitude grows from ±0.1 to ±0.9 m in 60 s. It spreads
downstream from there. Tests on rHEALPix (4 h, extrema at 4 h): a constant
$`\Delta t`$ of 0.5 s or 0.7 s (below and above the adaptive steps) is smooth (0.003,
against 0.112), the adaptive step at Courant 0.25 is not (0.026 and
growing); spreading the inflow over the cell and its neighbours only delays
it (0.092). The variation of $`\Delta t`$ drives it, not its size.

*Fix.* `--source-order post` (`_apply_sources_post!`; the default for SGS)
adds rainfall and point sources after the step's flux update, as part of the
same volume change, and brings the depth of the cells they touch up to date
(the device backends likewise). The faces then see the level after the whole
previous step, which at equilibrium does not depend on $`\Delta t`$; the inflow cell no
longer swings by $`Q\,\Delta t / a`$ inside each step. Test S10 (`test_sgs_general.jl`):
at steady state a 40 m³/s point source's cell holds 0.5637 / 0.5636 /
0.5636 m at $`\Delta t = 0.5 / 1 / 2`$ s, against 0.5551 / 0.5465 / 0.5294 m with
`pre` ($`Q\,\Delta(\Delta t) / a`$ exactly). Standard flow keeps `pre` (its results are
unchanged; it was smooth on every family) and SWE has only `pre`. A limit on
the growth of $`\Delta t`$ from step to step (tried as `--dt-growth`) removed most of
the noise too (0.016 on rHEALPix at 4 h), but each fall of $`\Delta t`$ still kicks
the mode; it was not needed once the sources moved and was dropped.

*Carlisle, all eleven families at ~22 m* (`mesh_families_carlisle` jobs,
55.5 h; against 5 m SWE aggregated onto the cells, `FA.compare_to_fine`):

| mesh | extrema 0.8.x → now | $`r_{\text{rms}}`$ (mm) | max depth (m) | storage vs 5 m SWE | level median (m) | CSI |
|---|---|---|---|---|---|---|
| Cartesian | 0.408 → 0.007 | 414 → 52 | 11.15 → 6.78 | 1.06 → 0.74 | +0.23 → −0.45 | 0.90 → 0.88 |
| rotated Cartesian | 0.424 → 0.016 | 527 → 38 | 10.81 → 6.73 | 0.96 → 0.75 | −0.07 → −0.49 | 0.88 → 0.82 |
| rHEALPix | 0.361 → 0.004 | 305 → 19 | 10.83 → 6.68 | 0.76 → 0.76 | −0.47 → −0.49 | 0.85 → 0.85 |
| hexagons | 0.083 → 0.005 | 127 → 47 | 7.24 → 6.81 | 0.77 → 0.79 | −0.46 → −0.43 | 0.87 → 0.88 |
| H3 | 0.183 → 0.004 | 285 → 20 | 7.70 → 6.67 | 0.71 → 0.72 | −0.49 → −0.50 | 0.82 → 0.82 |
| IGEO7 | 0.167 → 0.005 | 658 → 33 | 9.79 → 6.63 | 0.82 → 0.72 | −0.26 → −0.55 | 0.83 → 0.80 |
| HEALPix | 0.227 → 0.012 | 57 → 39 | 6.76 → 6.76 | 0.76 → 0.77 | −0.42 → −0.41 | 0.83 → 0.83 |
| Voronoi | 0.143 → 0.005 | 79 → 50 | 7.27 → 6.71 | 0.75 → 0.75 | −0.50 → −0.49 | 0.84 → 0.84 |
| jittered Voronoi | 0.008 → 0.008 | 65 → 48 | 6.73 → 6.73 | 0.76 → 0.76 | −0.49 → −0.49 | 0.84 → 0.84 |
| ISEA3H | 0.006 → 0.006 | 42 → 41 | 6.67 → 6.67 | 0.70 → 0.70 | −0.54 → −0.54 | 0.80 → 0.80 |
| A5 res 18 (`carlisle_peak`) | 0.009 → 0.005 | 42 → 25 | 6.68 → 6.68 | 0.735 → 0.735 | −0.47 → −0.47 | 0.81 → 0.81 |

(Local-inertial on the 22.2 m Cartesian mesh: extrema 0.001, $`r_{\text{rms}}`$ 60 mm,
storage 0.94, median −0.08 m, CSI 0.85.) Every family is now smooth through
the peak, and the families that were smooth before are unchanged to the
third decimal. The noise had raised the levels where it was strong
(Cartesian, rotated Cartesian, IGEO7): with it gone, SGS stores 0.70–0.79 of
5 m SWE on every family with levels 0.4–0.55 m low — the hydraulic gap of
§15.14, now the same on every mesh. Rerun of notebook 06 §8 (`RERUN_SGS =
true`) gives the per-mesh picture.

### H15.16 What separates SGS from the 5 m runs: geometry, the grid, the equations (0.9.2)

Formerly HYDRAULICS.md §15.16. `--sgs-sampling pixels` (0.9.2) is described in HYDRAULICS.md §9.1; the conclusions are summarised in HYDRAULICS.md §9.7.

*Question.* After 0.9.0 SGS stores 0.70–0.79 of the 5 m SWE benchmark at the
Carlisle peak on every mesh family, with levels 0.4–0.55 m low. How much of
that is the volume representation (a cell's hypsometric table against the
pixels it stands for), how much the 5 m grid, and how much the equations?

*Exact tables* (`--sgs-sampling pixels`, `build_sgs_tables!(…; sampling =
:pixels)`). On a Cartesian mesh whose cells are whole $`k \times k`$ blocks of the
DEM's pixels (`cases/scripts/block_dem.jl`: block means from the raster's own
origin), the tables are built from the pixels: a cell's volume at level $`\eta`$ is
exactly $`\sum_p (A/k^2) \max(\eta - z_p, 0)`$ (bins at every pixel elevation), and a
face's bed per pixel pair is $`\max(z_{\text{in}}, z_{\text{out}})`$ — what a model on the pixels
has. An SGS model on the blocks then stores, at any level, what the pixels
store (`test/test_sgs_pixels.jl`).

*Volume.* A pool at rest on rough ground (case `sgs_pool`, TEST_CASES §2e):
SGS with pixel tables reaches the exact level to 0.1 mm, the default
(bilinear) tables 2.3 mm high (0.4% of the volume: a bilinear surface is
smoother than the pixels), cell-mean beds 11.6 mm. At Carlisle, on a 25 m
grid of exact 5 × 5 blocks of the 5 m LiDAR, a flat level in each block at the
5 m runs' mean wet level holds within 0.1% of their volume. The volume
representation is not the gap.

*Carlisle, aligned 25 m grid* (55.5 h; per block, the level at which its pixel
table holds the 5 m volume):

| 25 m model | vs 5 m standard: storage | level median (rms) | vs 5 m SWE: storage | level median (rms) |
|---|---|---|---|---|
| SGS, pixel tables | 0.892 | −0.07 (0.41) m | 0.752 | −0.46 (0.67) m |
| SGS, bilinear tables | 0.899 | −0.11 (0.28) m | 0.758 | −0.49 (0.60) m |
| SGS, pixel tables, connectivity off | 0.930 | −0.07 (0.30) m | 0.784 | −0.47 (0.49) m |
| standard flow, block means | 1.091 | +0.18 (0.43) m | 0.920 | −0.22 (0.40) m |

5 m SWE holds 1.31 Mm³ more than 5 m standard flow: a backwater over the
Eden's upstream floodplain (+0.4–0.5 m, almost uniform) stepping down at the
constricted, fast reach through the city (> 3 m/s). SGS's 0.76 Mm³ less than
5 m standard flow is two-thirds in slow areas south of the Eden: in the 5 m
runs the Petteril overtops its embanked reach and floods the city and the
defended compartments behind it, which SGS keeps in bank. Turning
connectivity off fills some of those compartments, but by letting water
under walls whose crests the 5 m runs never reach from that side — the leak
connectivity exists to stop (`planar_wall`), not a fix.

*The grid.* A straight channel at an angle to the grid (case
`oblique_channel`, TEST_CASES §2f): aligned, every model holds the analytic
normal level; at 26.565° and 45° standard flow on 5 m pixels is +0.12–0.14 m
(+0.06 m on 2.5 m pixels), SGS at 25 m +0.06–0.08 m (−0.01 m from 2.5 m
pixels), and 5 m SWE +0.22–0.85 m for a 15 m channel and +0.10–0.34 m for a
45 m one, barely less on 2.5 m pixels: the staircase of the rasterised banks
costs SWE head at every step. Carlisle on a 5 m grid turned 26.565°
(`cases/scripts/rotate_dem.jl`, an oblique Mercator on the DEM's datum,
bilinear resampling; nodata cells dropped, `drop_nodata_cells.jl`):

| 55.5 h, Mm³ | 5 m standard | 5 m SWE | SWE ÷ standard | 25 m SGS (pixel tables) |
|---|---|---|---|---|
| original grid | 7.066 | 8.380 | 1.186 | 6.302 |
| grid turned 26.565° | 6.600 | 8.253 | 1.250 | 6.425 |

The 5 m standard run moves 6.6% with the grid's alignment — the Petteril's
overtopping is a threshold, the kind of grid-alignment effect Nguyen et al.
(2025, doi:10.1029/2024WR038919) measured with LISFLOOD-FP (extent ±7%,
rotation worse than translation, more where water just overtops) — and SGS
2%. SWE's backwater over the upstream floodplain is on both grids.

*The equations.* An abrupt contraction and expansion in a channel aligned
with the grid (case `channel_constriction`, TEST_CASES §2g), against 1-D
answers started from each run's own level below the opening: standard flow
and SGS follow the local-inertial answer (no convective term: no head lost at
the opening) within 2 cm; 5 m SWE stands 0.24 m above the Borda–Carnot answer
and 0.03 m below the step-backwater coefficients for abrupt transitions
(0.6 / 0.8). The head SWE loses at a constriction is physical.

*Conclusions.* (1) SGS's geometry is right: exact volumes, and it matches 5 m
standard flow where the physics is the same (`channel_constriction`,
`oblique_channel`). (2) Against 5 m standard flow — the like-for-like
reference for SGS as it is, local-inertial on its tables — SGS on A5 is
closer than cell-mean local-inertial in level (rms 0.16 against 0.34 m) and
extent at every time, and further in storage only at 55.5 h, by 0.01; the
rest of its gap there is a threshold (the Petteril) that moves with the 5 m
grid's alignment (`carlisle_peak_fine`, second bar, an expected failure).
(3) Against 5 m SWE the remaining gap is the equations: the head lost at the
Eden's constricted reach, which local-inertial hydraulics cannot lose. Part
of the 5 m SWE run's excess may also be its staircase banks wherever the
channels run obliquely; the backwater survives turning the grid, but every
orientation has oblique reaches. (4) So the hydraulic formulation for SGS
should carry convective momentum, or at least form losses where a face's flow
area changes sharply — judged on `channel_constriction` (and its oblique
variants) before Carlisle.

---

### H15.17 The SGS round-off checkerboard on rHEALPix: the flow path at the face's level; deterministic meshes (0.17.0)

Recorded in 0.17.0 (Track S of `projectinstructions/FloodA5_SGS_Stability_Momentum_Plan_2026-12.md`). The geometry is described in HYDRAULICS.md §9.2, the summary in §9.7; the coordinate evaluator in MESHES.md §2 "Coordinate transformations".

*Symptom (0.10.0–0.16.x).* On the rHEALPix Carlisle mesh at ~22 m (level 12,
48,871 cells of 300 m²) SGS was smooth or checkerboarded depending on
round-off in the bed. The mesh built on a Ryzen 9 9950X3D differs from the
one built on a Xeon E-2278G by ≤ 2e-12 m in 1,336 cell elevations and
checkerboarded from 9–10 h (0.32 of the wet cells local level extrema at
55.5 h, storage falling 22–41% on the rising limb); the Xeon's stayed smooth.
Of 12 meshes with seeded noise of ±1e-8, 1e-6 or 1e-4 m on the DEM, 5
checkerboarded, at every amplitude. The text of the limitation as it stood
in HYDRAULICS.md §9.7 (0.10.0–0.16.x):

> **except rHEALPix, where it is marginal (known limitation, 0.10.0).** There, round-off
> in the bed decides whether the run stays smooth (extrema 0.004) or
> checkerboards from 9–10 h (0.32 at the peak, storage falling on the rising
> limb). […] Of eight round-off-sized versions of the bed (the two machines'
> and six with ±1e-10 m noise on the DEM) two checkerboard, one of them
> returning to smooth at 46–48 h; neither of two with ±1 mm noise, and
> neither hexagonal run with ±1e-10 m. […] The case leaves rHEALPix out of
> its SGS smoothness check (TEST_CASES §8). Not yet understood.

*Diagnosis.* (i) Twin runs from beds 1e-10 m apart decorrelate within 1.4 h:
the flip is chaotic, not a threshold. (ii) The SGS step's Jacobian at 9.4 h
(Arnoldi, `test/diag_sgs_step_spectrum.jl`; Δt fixed or adaptive, Courant
0.3–0.5, smooth and flipping meshes) has no mode with $`\lvert\mu\rvert > 1`$; the least
damped are deep-river discharge pairs, $`\lvert\mu\rvert \approx 0.999`$, period ≈ 6.5 s. The
instability is nonlinear, driven by a switch. (iii) Ablations on the five
flipping meshes to 55.5 h: `--sgs-path off` 0/5 checkerboarded (storage
+0.05%), `--q-centre-theta 0.9` 0/5 but +56% storage, component friction
4/5, `--sgs-critical off` 5/5. Courant 0.4 kept all six flipping meshes
smooth. The flow-path geometry (`_sgs_path`, 0.7.0) was the switch.

*Mechanism.* `_sgs_path` takes the path factor
$`a = \lvert \hat{\mathbf{n}} \cdot \hat{\mathbf{u}} \rvert`$ (floor 0.1) and the path length
$`L_g = \lvert \mathbf{u} \rvert`$ (floor 0.2 L) from the two cells' wetted-area centroids,
blended by their wetted fractions. Each cell's centroid and fraction were
taken at its *own* level. A nearly empty sub-grid pit then changes the
geometry of all its faces at every step as it fills and empties — and its
faces' rate $`\sum A_f/L_f`$, raised up to fivefold by the short path, sets the time
step of the whole domain (limit (ii) of §9.4). A per-step log of Δt
(`FLOODA5_DTLOG`, experiment branch) on the flipping mesh at 8–10 h: limit
(ii) set Δt in 8,056 of 8,060 steps, one pit (cell 48209, 0.6–2.5 m³)
in 4,812 of them, and Δt swung with the pit's 2–3-step cycle — mean
0.89 s, range 0.26–1.18 s, standard deviation 0.167 s, median change from one
step to the next 12.7% (95th percentile 61%). As at the inflow cells of
§H15.15, a time step that varies from step to step pumps the weakly damped
modes, and round-off decides whether one takes hold. The same ensembles on
Cartesian (4 seeds), rotated Cartesian (3) and H3 (2) meshes, ±1e-6 m, stayed
smooth; why rHEALPix's modes are the ones that take hold is not established.

*Screening* (the seven flipping meshes — the 9950X3D's, one with ±1e-10 m
and five with ±1e-8 to 1e-4 m — Courant 0.5, 12 h; checkerboard = extrema
≥ 0.05):

| variant | checkerboarded | storage at 12 h (m³) |
|---|---|---|
| each cell's own level (0.16.x) | 7/7 | 1.73–1.89e6 (noise) |
| … with the face rates from the current state | 7/7 (onset 7–8 h) | — |
| path factor only ($`L_g`$ = centre distance) | 0/7 | 1.6691e6 |
| path length only ($`a = 1`$) | 2/7 | 1.6642e6 |
| $`L_g \ge a \cdot L \cos\theta`$ | 0/7 | 1.6692e6 |
| $`L_g \ge 0.5 L`$ | 0/7 | 1.6648e6 |
| **both cells at the face's flow level** | **0/7** | **1.66477–1.66478e6** |

(Smooth runs of the old geometry: 1.6653e6.) Taking the face areas for the
time step from the current state instead of the last step made it worse:
the time step itself is the carrier. Every variant that stops the lower
cell's own level from moving the geometry works; the one kept is the most
direct.

*Fix.* `--sgs-path face` (the default): the wetted fractions and centroids
of both cells are taken at the face's flow level, the higher of the two
levels — the level that also sets the flow area $`A`$. The geometry of a face
then moves only with the water that flows through it, and a pit's own level
no longer moves its faces' rate. On the flipping mesh at 8–10 h Δt is
steady: mean 0.998 s, range 0.71–1.008 s, standard deviation 0.006 s, median
change 0 — still set by the same pit, but steadily. `--sgs-path cell` keeps
the old geometry bit for bit (a 4 h run on the flipping mesh equals 0.14.2's,
every frame and variable); `off` is unchanged.

*Validation, rHEALPix* (Courant 0.5, to 55.5 h; the experiment branch's
`face` variant, bit-identical to `--sgs-path face` over a 4 h run): the eight
meshes — the 9950X3D's, one with ±1e-10 m, two each with ±1e-8 and ±1e-6 m
and two with ±1e-4 m on the DEM; seven of them checkerboarded under the old
geometry — are all smooth: extrema 0.0045–0.0056 at 55.5 h, storage never
falling on the rising limb, storage 6.39963–6.39971e6 m³ (a spread of
1.3e-5; smooth runs of the old geometry: 6.4032e6, −0.05%).

*Why the time step.* Two more screens (seven flipping meshes, 12 h): with
the face areas for the time step taken without the path factors (the
fluxes keep them) all seven checkerboard, so it is not the size of the
path-shortened step; with the step's growth capped at 1% a step
(`FLOODA5_DT_GROWTH=1.01`) and the old geometry, none does. It is the
variation of Δt from step to step, as in §H15.15.

*Seeded ensembles on other families* (`test/diag_sgs_roundoff.jl --jobs
cart:1e-6:1,cart:1e-6:2,rotcart:1e-6:1,rotcart:1e-6:2,h3:1e-6:1,h3:1e-6:2,rhealpix:1e-6:1,rhealpix:1e-6:2`,
meshes built with `--dem-perturb`, 55.5 h): all eight smooth — extrema 0.0065–0.0070
(Cartesian), 0.014–0.020 (rotated Cartesian), 0.0032–0.0033 (H3), 0.0046–0.0048
(rHEALPix); storage spreads within each family of 1.4e-5, 9e-5, 1e-6 and 7e-6.

*Cases.* Every case run with `--fresh`: every physical check passes, and the
SGS jobs move by ≤ 0.05% in level and storage at their ends (A5 Carlisle at
the peak: 6.2461e6 against 6.2496e6 m³; the 22 m families: storage ÷ 5 m SWE
unchanged to ±0.002 except rHEALPix, 0.782 checkerboarded → 0.763 smooth,
level rms vs 5 m local-inertial 0.265 → 0.183 m). Threshold metrics move more
(`planar_embankment`, when water first arrives downstream: 0.98 → 1.65 m³
of it off the notch, first arrival 962 s with the upstream level 5.268 m
against 5.263 m). `mesh_families_carlisle` checks rHEALPix
SGS again: extrema 0.005 at 55.5 h. Local-inertial and SWE runs on meshes
sampled from the BNG DEM move by round-off from the coordinate evaluator
(≤ 5e-5 relative in storage); the other cases are unchanged.

*Courant 0.7* (55.5 h; `--courant 0.7`): A5 res 18 is smooth with either path
geometry (storage 6.2043e6 against 6.2462e6 at 0.5, extrema 0.010); rHEALPix
checkerboards with either (extrema 0.46–0.47, storage 1.08–1.11e7 m³). The
face-level geometry does not lift SGS's Courant limit; 0.5 stays the default.

*Deterministic meshes.* The round-off that decided the flip came from PROJ:
with the same pinned pipeline string (0.13.0), `proj_trans_generic` through
the C library's libm gave 7 x and 8 y values in 200,000 points up to 7 ulps
(8e-10 m) apart on the two CPUs, which the DEM sampling turned into the
2e-12 m elevation differences. Since 0.17.0 the pinned pipelines are
evaluated in Julia (`mesh/CRSEval.jl`): tmerc (Poder/Engsager, the 6th-order
Krüger series PROJ uses), cart, helmert (position vector and coordinate
frame), molobadekas, unitconvert, axisswap, push/pop — what BNG, LUREF, UTM
and NZTM need; anything else goes to PROJ with a warning. Against PROJ:
$`\le 3.6 \cdot 10^{-9}`$ m to the CRS and $`\le 3.1 \cdot 10^{-9}`$ m to lon/lat (BNG, LUREF, UTM
31N, NZTM; `test/test_crs_eval.jl`). The rHEALPix SGS mesh built on the Xeon
and on the 9950X3D is now the same in every column (cell IDs, geometry,
elevations, all SGS tables; per-column hashes), and so is a digest of 2,000
BNG coordinates (test E5).

### H15.18 The 1 m Carlisle checkerboard: closed open sides and the Δt floor (0.25.0)

Recorded in 0.25.0 (investigation of the `carlisle_peak_1m` case, branch
`wps12-carlisle-1m`). The boundary rule is in HYDRAULICS.md §11.2, the floor in §5.

*Symptom.* Standard flow, GPU, Float64, on the 1 m Cartesian Carlisle mesh
(14,565,600 cells of 0.996 m², centres 0.998 m apart; the River Eden inflow
spread over a 5 × 5 block, 1/25 per cell, 10.5 m³/s per cell at 7.5 h, a
smooth hydrograph). The run was smooth for 7.5 h, then the largest depth
jumped (log every 1000 steps: 255,000 t = 27,132 s 8.77 m; 256,000 t = 27,232 s
25.2 m; 267,000 t = 28,330 s 93.9 m) and the inflow block became a
checkerboard of 100–200 m and 0 m cells. Mass stayed conserved and Δt stayed
at 0.0998 s throughout.

*Experiments* (checkpoint of the run at 26,400 s, `--checkpoint-at`; restarts
with `--restart CK`, branches with `--restart-mode branch`; a probe that
recorded every step's largest depth on the device):

| Run from 26,400 s | Checkerboard | First jump |
|---|---|---|
| unchanged continuation | yes (bit for bit as the full run) | 27,135 s, 938 m S, 4.1 km W of the inflow, 45 m from the west edge |
| `--source-order post` | yes | 27,139 s, same place |
| η filter off | yes, at once | 26,405 s, west |
| Δt sub-stepped to the CFL step (no floor) | no, to 28,396 s | — |
| CPU backend (32 threads) | yes: 112,088 cells by 27,300 s, all 3.0–4.2 km W of the inflow; at 27,001 s within 1.6e-8 m of the GPU run, the largest difference at the cell where the GPU run broke first | between 27,001 and 27,300 s (not logged) |
| 2 m mesh, same code, 0–9 h | no | — |
| 1 m, open sides fixed (ab748ba), 0–9 h | no: 0 checkerboarded cells at 27,001, 28,801, 32,400 s; 7.12e6 m³ out, 1.43e6 m³ held, at most 4.35 m deep (the floor never binds: the CFL step at 4.35 m is 0.107 s) | — |

*Diagnosis.* (i) No water left the 1 m domain: `vol_removed` was 0 for the
whole 9 h (8.55e6 m³ held at 9 h); the same run on the 2 m mesh had let out
7.16e6 m³ by 32,377 s, held 1.38e6 m³ and was at most 3.84 m deep. The
zero-gradient ghost level extrapolated the interior slope only if
the two centres were more than 1 m apart (`_ghost_wse`, `L_ci_nb > 1.0`);
at 0.998 m every open side took the flat level, the cell's own, and passed
nothing. The domain filled (frames of the full run: 1.01e6 m³ and at most 3.9 m at
5,400 s, 2.20e6 m³ and 7.1 m at 10,800 s, 6.70e6 m³ and 8.8 m at 27,001 s,
when 289,008 cells were deeper than 5 m); the deepest water lay against the
closed west edge. (ii) The 0.1 s
floor on Δt (×min(1, ℓ_min/1 m) = 0.0998 s) held the step from ~6,600 s on,
once the water was deeper than ~5 m: the CFL step at 8.8 m is 0.075 s, so the
floor ran the step at Courant 0.93. (iii) The linear spectrum of the full
step on squares (`test/diag_step_spectrum.jl --mesh cart`, 4 m lake at
rest, the default scheme and η filter 0.05): largest $`\lvert\mu\rvert`$ 1.000 at
Courant 0.85–0.88, 1.149 at 0.90, 1.413 at 0.93, 1.94 at 1.0 (without the
filter 3.46 at 0.85); flowing (slope 1e-3, 4.4 m) stable to 0.85, 1.288 at 0.9.

*Mechanism.* At Courant 0.93 the $`2\Delta x`$ checkerboard grows ×1.4 per step.
It started in the deepest water at the west edge (27,135 s), where the
largest depth went 9.0 → 20.6 m in 5 steps. Once saturated (alternate cells
full and empty, held by the positivity limiter) the η filter no longer
exchanges water between them (it needs both levels above the sill), so
nothing damps it, and it spread east as a front at ~4 m/s: 0 cells with
$`\lvert h - \bar h_{4}\rvert > 2`$ m at 27,001 s, 453,891 at 28,801 s in bands from
4.15 km west to 0.3 km east of the inflow, 465,576 at 32,400 s. It reached
the inflow block at 28,228 s; in ~3 s the block was checkerboarded and the
inflow (≈1 m of depth per step on each 1 m² cell) piled into cells that no
longer conveyed water, to 60–100 m. The inflow was the victim, not the
cause; spreading or concentrating it, or adding it after the fluxes, could
not help. Δt did not react because it was floored.

*Change.* `_ghost_wse` extrapolates for any $`L > 0`$ (⚠; T-BC13 in
`test/test_open_boundary.jl`: a 0.5 m mesh now drains). `--dt-floor
legacy|none`: the floor stays the default (bit-identical), warns the first
time it overrides the CFL step with the implied Courant number and counts
such steps at the end of the run; `none` keeps the CFL step
(`test/test_dt_floor.jl`: a 10 m lake on 0.5 m cells checkerboards by more
than 1 m in 2 s under `legacy`, stays within 1e-5 m under `none`).

*Runs.* Checkpoint run (af60586, branch `wps15-device-area-guard`; GPU, Float64):

```
julia --project=. --threads 4 FloodModel.jl --meshload carlisle_cart1.parquet --prep off \
  --flow-model standard --inflow-bci carlisle_inflows_1m.bci --bc-epsg 27700 \
  --sim-duration 26400 --dt-max 0.25 --output-interval 1800 --info-steps 1000 \
  --backend gpu --precision float64 --checkpoint-at 25200,26400 --output ck1m.h5
```

Branches: `--restart ck1m_t026400s.ckpt.h5 [--restart-mode branch …]`. The
open-side run is the same command with ab748ba to 32,400 s (278,529 steps,
1 h 16 min on the GPU; the 2 m run, like the 1 m one with open sides, holds
1.4e6 m³ at 9 h).

## M. Material from METHODS.md

Text that METHODS.md carried up to 0.9.3 and that describes superseded behaviour or presents FloodA5 as a
model of the A5 grid only; the current methods overview is METHODS.md.

### M1 The A5 pentagonal grid as the model's basis (≤ 0.7.0; presentation superseded from 0.7.1)

Formerly METHODS.md §1 ("The A5 Pentagonal Grid"), the document's opening section while A5 was the model's
only global grid. From 0.7.1 (DGGS families) and 0.8.1 (`--meshgen-dggs`) FloodA5 is presented as a
mesh-general model and A5 as one family among several (METHODS.md §1, MESHES.md). Two statements below are
not correct and are kept only as the record: A5 has **four** children per cell (aperture 4; pya5 1.0
`cell_to_children` returns 4 cells one level down, and resolution $`r`$ has $`60 \cdot 4^{r-1}`$ cells), not five; and
the leading hex digit of a cell ID does not identify the "sublattice" (A5_QUIRKS.md §1). The level-10 area
in the table below (~50 km²) is also off: resolution 10 cells are ~32.4 km² (A5_QUIRKS.md §5).

#### M1.1 What is a DGGS?

A Discrete Global Grid System (DGGS) tessellates the surface of the Earth into
a hierarchy of cells. Unlike a projected raster, a DGGS operates natively in
geographic coordinates; cells are defined on the sphere and their geometry is
computed geodetically. FloodA5 uses the **A5 DGGS**, in which every cell is a
pentagon.

#### M1.2 Key properties

**Equal area.** All cells at a given resolution level have the same plan area,
regardless of latitude. This is a fundamental property of the A5 design and means
that areal quantities (rainfall volume, storage capacity) can be computed without
any map-projection correction.

**Uniform five-connectivity.** Every interior cell has exactly five edge-sharing
neighbours. This eliminates the directional bias inherent in rectangular grids, where
north–south and east–west directions are privileged. On a square grid a circular flood
front becomes a diamond; on the A5 grid it remains circular.

(Later measurements qualify the last two sentences: A5 has preferred face directions of its own and is not
orientation-free in channel conveyance — HYDRAULICS.md §15.12, TEST_CASES.md §8.)

**Hierarchical multi-resolution.** Each cell at resolution level $`L`$ contains exactly
five children at level $`L+1`$. This strict parent–child relationship supports future
adaptive mesh refinement without re-meshing.

**Dual sublattice.** At any given resolution level, cells tile in two interleaved
sublattices (identified by the leading nibble of the 64-bit cell ID). Both sublattices
must be included in any mesh. FloodA5's mesh generation handles this automatically.

#### M1.3 Cell IDs

Every A5 cell has a unique 64-bit integer identifier, serialised as a 16-character
zero-padded hexadecimal string (e.g. `6345f2518e800000`). The ID encodes both the
resolution level and the cell's hierarchical position. All cell IDs in FloodA5 are
stored and compared in this 16-character form.

#### M1.4 Resolution levels

The relationship between resolution level and cell size is approximately:

| Level | Approx. cell area | Cell spacing |
|-------|-------------------|--------------|
| 10 | ~50 km² | ~7 km |
| 12 | ~2 km² | ~1.4 km |
| 14 | ~13 ha | ~355 m |
| 16 | ~8,000 m² | ~89 m |
| 18 | ~500 m² | ~22 m |
| 20 | ~31 m² | ~5.6 m |

Cell areas are exactly equal for all cells at a given level (the equal-area property).
The values above are representative; use `_polygon_area_m2` for the exact geodetic
area of a specific cell computed from its boundary polygon.

### M2 A5 mesh generation as first described (≤ 0.8.x documentation)

Formerly METHODS.md §2 ("Mesh Generation"). The cell-membership rule stated here (cells whose centres fall
inside the AOI) is not what the generator does in 0.9.3: `mesh/a5_bridge.py` keeps every cell whose
polygon intersects the AOI (pya5 1.x `polygon_to_cells` with "overlapping" containment, or 0.x
`fill_polygon`, followed by a `grid_disk` expansion and an intersection filter). The edge-geometry
description remains correct and is in METHODS.md §1.1.

Given a GeoJSON area-of-interest (AOI) polygon and a target resolution level,
the mesh is built in three steps:

1. **Cell enumeration** — the A5 library (`pya5`) identifies all cells at the target
   resolution whose centres fall inside the AOI, covering both sublattices.
2. **Boundary computation** — the pentagon boundary vertices (five vertices + closing
   repeat) for each cell are computed geodetically.
3. **Adjacency construction** — for each pair of cells, the shared edge is identified
   by matching boundary vertices. Only edges where both cells are in the mesh are
   retained. The result is an undirected `EdgeList` where each edge is stored once,
   with the lower cell index as `cell_i`.

The Python bridge (`mesh/a5_bridge.py`) handles all `pya5` calls and writes the
mesh to GeoParquet. The Julia side calls the bridge as a subprocess, avoiding
thread-safety issues with PyCall on non-main threads.

Edge geometry is computed from the actual cell boundary polygons:

- **Edge width** ($`w`$) — haversine length of the shared edge arc.
- **Centre-to-centre distance** ($`L`$) — haversine distance between the two cell
  centres.
- **Non-orthogonality angle** ($`\cos\theta`$) — dot product of the centre-to-centre
  unit vector $`\hat{\mathbf{d}}`$ with the edge face normal $`\hat{\mathbf{n}}`$, computed on a local
  equirectangular projection. On A5 pentagons $`\theta`$ ranges from ~16° to ~38° (mean ~23°).
- **WLSQ correction vector** ($`\hat{V} = \hat{\mathbf{n}} - (\hat{\mathbf{d}} \cdot \hat{\mathbf{n}})\,\hat{\mathbf{d}}`$) — the tangential component of
  the face normal after removing its projection onto $`\hat{\mathbf{d}}`$. This encodes both the
  direction and magnitude of the non-orthogonality and is used by the gradient
  correction described in §5.3 [of the former METHODS.md]. By construction $`\lvert\hat{V}\rvert = \sin\theta`$, so the correction is
  zero for orthogonal edges and increases smoothly with skew angle.

### M3 Sub-grid sampling pre-processing (≤ 0.6.0; replaced in 0.7.0)

Formerly METHODS.md §4 ("Sub-Grid Sampling (SGS)"). From 0.7.0 the tables are built on a regular working grid
per cell with one conveyance table per face (HYDRAULICS.md §9; METHODS.md §2.3, §3.3); the R–A flux averaged
over the two cells' edge curves is LEGACY.md §M4.2. The §4.3 lookup (linear extrapolation above $`z_{\max}`$
with the full cell area) still holds.

#### M3.1 Motivation

At resolution level 14, each pentagon covers approximately 13 ha. A typical 1 m
LiDAR DEM contains ~130,000 pixels in that area. Using a single representative
elevation per cell discards virtually all of this information: channels, roads,
embankments, and building footprints — the features that control urban flood routing
— are invisible to the model.

SGS addresses this by replacing the single cell elevation with a **hypsometric curve**:
a pre-computed lookup table relating water surface elevation (WSE) to stored volume
and wetted plan area. The model can then resolve partial wetting of a cell and route
water through sub-cell topographic lows even when those features are narrower than
the cell diameter.

#### M3.2 Pre-processing

For each cell, SGS pre-processing:

1. Distributes 512 quasi-random Halton points within the cell polygon and samples
   the DEM at each point using bilinear interpolation.
2. Sorts the resulting elevation distribution and bins it into 100 quantile-spaced
   levels from $`z_{\min}`$ to $`z_{\max}`$.
3. At each elevation level, computes the cumulative stored volume (treating the DEM
   surface as the bed and the current elevation as the water surface) and the wetted
   plan area.
4. Stores the resulting `(elevation, volume, area)` curves as Arrow list columns in
   the GeoParquet mesh file.

Along each shared cell boundary, the same sampling process builds cross-sectional
hypsometric curves: the sorted elevation profile of the edge arc gives cross-sectional
flow area $`A(\text{wse})`$ and wetted perimeter $`P(\text{wse})`$ at each of the 100 knot elevations.
The minimum elevation along each edge arc is also stored as the **edge sill** — the
threshold WSE below which no flow can cross that edge.

Pre-processing is automatic when `--flow-model sgs` is used with `--meshgen`, and is
stored in the mesh parquet for reuse. It is the most computationally expensive
initialisation step (~5 s at resolution 14 for a 2,900-cell domain).

#### M3.3 Volume-to-WSE lookup

At each timestep, the stored volume in each cell is converted to WSE via inverse
interpolation of the volume curve (`wse_from_volume`). When a cell's volume exceeds
the top of its terrain range — i.e., all terrain is submerged — the WSE is
extrapolated linearly above $`z_{\max}`$:

```math
\mathrm{WSE} = z_{\max} + (V - V_{\text{full}}) / \text{cell\_area}
```

This treats the cell as a vertical-walled container above its maximum terrain
elevation, preserving a positive driving head for inter-cell flux in fully-submerged
cells.

### M4 Flow routing equations as written for the uncorrected kernels (0.1.x; SGS form to 0.6.0)

Formerly METHODS.md §5.1–§5.2. The $`\cos\theta`$-scaled kernel (`_bates_flux`, `_manning_flux_ra`) is still what
`--gradient-correction off` selects; the default since 0.2.0 replaces $`\Delta\mathrm{WSE}/L_{\text{eff}}`$ with the face-normal
gradient of the diamond reconstruction (METHODS.md §3.2). The SGS R–A form with A and R averaged over the
two cells' edge curves applied to 0.6.0; from 0.7.0 both cells hold one table per face (HYDRAULICS.md §9).

#### M4.1 Bates et al. (2010) inertial formulation

Both the standard and SGS solvers route water using the inertial shallow-water
formulation of Bates, Horritt & Fewtrell (2010), which approximates the full
Saint-Venant equations by retaining the local acceleration term while neglecting
advection. The unit discharge $`q`$ (m²/s) across an edge is updated each timestep by:

```math
q^t = \frac{q^{t-\Delta t} - g\, h_{\text{flow}}\, \Delta t\, (\Delta\mathrm{WSE} / L_{\text{eff}})}{1 + g\, h_{\text{flow}}\, \Delta t\, n^2 \lvert q^{t-\Delta t} \rvert / h_{\text{flow}}^{10/3}}
```

where:
- $`h_{\text{flow}} = \max(\mathrm{WSE}_i, \mathrm{WSE}_j) - z_{\text{sill}}`$ — flow depth above the edge sill on the
  higher side
- $`\Delta\mathrm{WSE} = \mathrm{WSE}_i - \mathrm{WSE}_j`$ — water surface slope (positive when cell i is higher)
- $`L_{\text{eff}} = L \cos\theta`$ — effective centre-to-centre distance, corrected for
  non-orthogonality
- $`n`$ — Manning's roughness coefficient
- $`z_{\text{sill}}`$ — edge sill elevation (standard: $`\max(\text{elev}_i, \text{elev}_j)`$; SGS:
  minimum DEM elevation along the shared boundary)

The volumetric flux is $`Q = q \times w`$ (m³/s), where $`w`$ is the edge width.

**Sign convention:** $`Q < 0`$ means flow from cell i to cell j (i is higher);
$`Q > 0`$ means flow from cell j to cell i. Volume changes are applied as
`ΔV[i] += Q·Δt` and `ΔV[j] -= Q·Δt`.

#### M4.2 SGS R-A flux kernel

For the SGS solver, the wide-channel approximation in the denominator
($`h_{\text{flow}}^{10/3}`$) is replaced by the Manning hydraulic radius formulation used
in LISFLOOD-FP's sub-grid channel (SGC) solver:

```math
Q^t = \frac{Q^{t-\Delta t} - g\, A\, \Delta t\, (\Delta\mathrm{WSE} / L_{\text{eff}})}{1 + g\, \Delta t\, n^2 \lvert Q^{t-\Delta t} \rvert / (R^{4/3} A)}
```

where $`A`$ (m²) is the cross-sectional flow area and $`R = A/P`$ (m) is the hydraulic
radius, both derived from the pre-computed edge hypsometric curves at the current WSE.

As the channel fills, $`A`$ grows and $`R`$ grows, making the friction term
$`n^2 \lvert Q \rvert / (R^{4/3} A)`$ self-stabilising. Large fluxes are naturally damped without
requiring an explicit volume limiter, and the formulation gives physically correct
friction scaling for concentrated channel flow at fine resolutions (level 18,
$`dx \approx 22`$ m) where the wide-channel approximation breaks down.

$`A`$ and $`R`$ are averaged from both sides of each edge ($`A_{\text{edge}} = 0.5\,(A_i + A_j)`$,
$`R_{\text{edge}} = 0.5\,(R_i + R_j)`$) so that the flux kernel is symmetric.

### M5 Stability fixes of the 0.1.x scheme (superseded in 0.2.0–0.3.0)

Formerly METHODS.md §5.3 ("Stability fixes"). Status in 0.9.3: the dry-edge threshold (1 mm), the Froude
limiter (0.8, standard flow) and the consistent stored momentum still apply. The wave-speed CFL rule below is
`--cfl-mode legacy`, replaced by the per-cell rule (`--cfl-mode local`) in 0.2.0. Q-centring ($`\theta = 0.9`$) was
the default to 0.2.x and is off from 0.3.0 (`--q-centre-theta 1`). The per-edge volume limiter and the
donor cap are `--limiter legacy`; the default from 0.3.0 is the positivity limiter (METHODS.md §3.2, §4;
HYDRAULICS.md §15.11).

The following stability measures are applied to both solvers, informed by
comparison with the LISFLOOD-FP ACC and CAESAR-Lisflood implementations:

**Wave-speed CFL timestep.** The adaptive timestep is computed as:

```math
\Delta t = 0.7 \times \Delta x_{\min} / \sqrt{g \times h_{\max}}
```

where $`\Delta x_{\min} = \sqrt{\min \text{cell area}}`$ and $`h_{\max}`$ is the 99th-percentile water depth
across wet cells (to prevent a single overfull cell from collapsing the timestep
for the whole domain). The Courant number 0.7 matches the LISFLOOD-FP default.

**Dry-edge threshold.** Edges with $`h_{\text{flow}} \le 0.001`$ m are treated as dry and
flux is set to zero. This prevents stale momentum from carrying through thin films.

**Froude limiter.** Unit discharge is capped at $`q_{\max} = h_{\text{flow}} \times \sqrt{g\, h_{\text{flow}}} \times 0.8`$
(Froude number $`\le 0.8`$) for the standard solver. This suppresses supercritical
oscillation on the pentagonal mesh, where five independently-evolving momentum
states per cell provide no directional damping. The SGS R-A kernel is
self-stabilising and does not require this cap.

**Q-centred momentum smoothing.** The inertial term uses a spatially smoothed
unit discharge:

```math
q_{\text{eff}} = \theta \times q_{\text{prev}} + (1 - \theta) \times \operatorname{mean}(q_{\text{collinear}})
```

where $`q_{\text{collinear}}`$ is the mean of the fluxes on the most collinear edges of the
two adjacent cells (one on each side, averaged over however many are available —
boundary cells may have only one). $`\theta = 0.9`$ matches the LISFLOOD-FP default and
provides additional damping of the checkerboard instability mode. The checkerboard
oscillation has opposite signs on alternating edges, so averaging with the collinear
neighbours cancels it; for a coherent flow field the smoothing has negligible effect.

(On A5 this smoothing combined partner faces with the wrong sign and acted as a $`\Delta t`$-dependent resistance;
see HYDRAULICS.md §15.4 and the CHANGELOG for 0.2.0.)

**Consistent momentum state.** The stored `q_prev` value for the next step is always
the post-limiting unit discharge, not the raw Bates value. This ensures the momentum
state is consistent with the volume actually transferred, resolving the primary driver
of checkerboarding identified in comparison with LISFLOOD-FP.

**Volume limiter.** As a last-resort mass-conservation guard, volume transfer via
any single edge is capped at $`V_{\text{donor}} / 10`$ per step, ensuring at most 50% of a
cell's volume can leave via all five edges in a single timestep.

### M6 Directional bias and its corrections: status before 0.2.0

Formerly METHODS.md §5.4 ("Directional bias and its correction — current status"), written while the
corrections were opt-in and the uncorrected kernel was the default (0.1.x), and updated with the WP1
results during the 0.2.0 work. From 0.2.0 the default (`--scheme recommended`) uses the diamond-wetdry face
gradient and vector friction for standard flow; from 0.3.0 with the positivity limiter and without
Q-centring. The section references to HYDRAULICS.md (§5–§8, §7.1–§7.3, §9.5, §15) and USER_GUIDE.md §4.3a
are to those documents as they then were.

A5 pentagon edges are generally not perpendicular to the centre-to-centre vector
$`\mathbf{d}`$. Uncorrected, the face-normal driving term in eq. (1) is approximated
along $`\mathbf{d}`$ rather than along the true face normal $`\hat{\mathbf{n}}`$. On A5 cells the
angle between $`\mathbf{d}`$ and $`\hat{\mathbf{n}}`$ (the non-orthogonality angle $`\theta`$) ranges from
~16° to ~38° (mean ~23°), and this produces a measurable systematic
directional bias: point-source flood fronts are elongated rather than
circular, and flow on a planar slope deviates from the analytically expected
downslope direction.

**This is an active area of work with three independent, opt-in corrections
implemented and validated to different degrees. None is the default flow
path.** The uncorrected legacy Bates (2010) kernel — `_bates_flux` /
`_manning_flux_ra`, $`\cos\theta`$-scaled $`L_{\text{eff}}`$, per-edge scalar momentum — remains
the default for **both** the standard and SGS solvers. This is a change from
earlier project documentation, which at one point recorded gradient
correction as "enabled by default"; that was corrected once several sessions
of real-mesh testing (see `HYDRAULICS.md` §7.1) showed the picture was more complicated
than initially thought, and the default was reverted to `off` pending further
validation. **Only the standard-flow solver (`--flow-model standard`) is
affected by any of the flags below — the SGS solver does not use any of
them, regardless of setting.**

Full derivations, proofs, and the complete experimental record (including
the dead ends) live in `HYDRAULICS.md` §5–§8. That document also notes where
a fuller, session-by-session account is kept in the project's internal
development history, for anyone doing further work in this area. This
section gives the current summary only.

#### M6.1 Correction 1 — WLSQ gradient + skewness term (`--face-flux-method legacy`)

A weighted least-squares (WLSQ) gradient is reconstructed once per cell per
timestep from its neighbours' WSE values, averaged onto each face, and
decomposed into an orthogonal term (direct two-cell WSE difference) plus a
tangential correction scaled by `--gradient-correction-alpha`. This was the
first correction implemented and is described in full in `HYDRAULICS.md` §7.1.

**Known limitation, found during multi-session real-mesh testing:** the
single per-cell gradient is shared across all five of that cell's
differently-oriented faces, and — at $`\alpha = 1`$ (full correction), combined
with per-edge momentum storage — was found to overshoot into a *mirrored*
directional bias under sustained ponding, with a response to timestep size
that is not simply "improves as $`dt \to 0`$" (see `HYDRAULICS.md` §7.1 for the
detailed evidence). $`\alpha = 0`$ (orthogonal term only) is smaller in effect but
stable and non-flipping, and is the better-supported setting if this
correction is used at all.

#### M6.2 Correction 2 — Diamond face-flux reconstruction (`--face-flux-method diamond`)

A face-local reconstruction that builds a bespoke gradient for each edge
directly from that edge's own two adjacent cell centres and its own two
shared vertices — no cell-averaged gradient shared across faces. Proven
exact for linear WSE fields (algebraic proof plus real-mesh confirmation to
machine precision on 98.8% of edges; see `HYDRAULICS.md` §7). Selected via
`--face-flux-method diamond` together with `--gradient-correction on`.

#### M6.3 Correction 3 — Cell-vector momentum (`--momentum-model cell`)

Independent of both correction terms above: replaces the five independent
per-edge momentum scalars with a single 2D discharge vector per cell,
reconstructed each step from all five face fluxes (Perot-style WLSQ),
projected onto each face normal to supply `q_prev`. Empirically **the
stronger of the levers tested** — in controlled planar-slope benchmarks it
closed more of the measured bias on its own than either gradient correction
alone. See `HYDRAULICS.md` §7.3.

#### M6.4 Empirical picture (planar-slope closed-domain benchmark)

| Configuration | N/S volume asymmetry, $`\lvert\text{asym}\rvert`$ | Notes |
|---|---|---|
| Uncorrected (default) | 0.866–0.916 | Baseline |
| `--gradient-correction on --gradient-correction-alpha 0.0` | ~0.85 | Small, stable, never flips |
| `--gradient-correction on --gradient-correction-alpha 1.0` | flips sign, transient minimum near 0 | Larger effect, not production-safe as-is |
| `--face-flux-method diamond --momentum-model cell` | 0.28 (res 18, re-run after WP0) | The earlier ~0.61 could not be reproduced; checkerboards on real terrain |
| `--face-flux-method diamond --friction-model vector` (WP1) | 0.08 (res 18), 0.15 (res 16) | Decreases with refinement |
| `diamond-wetdry`, vector, `--limiter hybrid --cfl-mode local` | **0.05** (res 18) | Current recommended experimental configuration |

The remaining cause identified in 2026-10 (WP1) was the friction term: Bates
2010 uses only the face-normal discharge, which makes face conductance depend
on face orientation on any mesh. With a consistent face gradient *and* vector
friction the bias decreases with refinement. See `HYDRAULICS.md` §15 for the
full matrix, the Carlisle stability results and the options that were rejected.

#### M6.5 Computational cost

Gradient correction (either method) adds one $`O(5 \times n_{\text{cells}})`$ reconstruction
pass per timestep on top of the flux loop; overhead of +11–30% wall time
(depending on resolution) was measured in earlier testing against a shared
kernel that was, at the time, also used by the SGS solver. That shared-kernel
arrangement has since been superseded — SGS does not use gradient correction
in the present codebase (§9.5 of `HYDRAULICS.md`) — so these figures are
retained here for historical reference only, not as a current cost estimate.

#### M6.6 CLI control

All of `--gradient-correction`, `--gradient-correction-alpha`,
`--face-flux-method`, and `--momentum-model` default to the legacy,
uncorrected behaviour. See `USER_GUIDE.md` §4.3a for the full flag reference,
and `HYDRAULICS.md` §15 for the current recommended experimental
configuration and its caveats (`--friction-model`, `--limiter` and
`--cfl-mode` were added in 2026-10).

### M7 Boundary conditions and the adaptive time step as described up to 0.2.x

Formerly METHODS.md §6 (boundary conditions; §6.1 and §6.3–§6.5 are still accurate and are summarised in
METHODS.md §5–§6) and §7 ("Adaptive Timestep"). Two parts are superseded. The zero-gradient description
($`\Delta\mathrm{WSE} = 0`$ across the ghost edge) is only the fallback of the 0.2.x code, which extrapolated the water
slope from an interior neighbour (the most outward one, a sign error; HYDRAULICS.md §15.11); from 0.3.0 the default open boundary
is a free outflow at normal depth (`--open-boundary normal`, HYDRAULICS.md §15.11). The time-step rule is
`--cfl-mode legacy`; the default since 0.2.0 is per cell (METHODS.md §4). Domain-edge cells are no longer
found by counting neighbours ("fewer than five"), which fails on meshes of mixed valence, but from polygon
sides not shared with another cell.

#### M7.1 Domain boundary detection (former §6.1)

Cells with fewer than five edge-sharing neighbours in the mesh are domain-edge cells.
Their missing edges face the exterior of the domain. FloodA5 represents these as
**ghost edges** — virtual edges with pre-computed geometry (width, centre-to-centre
distance, sill elevation) — and applies a BC flux kernel across each ghost edge at
each timestep.

Ghost edge widths are computed from the actual cell polygon vertices, not the mean
edge width, to avoid systematic under- or over-estimation at irregular boundaries.

#### M7.2 Outflow boundary condition types (former §6.2)

| Type | Description | Default? |
|---|---|---|
| `ZeroGradient` | Ghost-cell WSE = boundary cell WSE; transmissive/non-reflective | ✓ |
| `Closed` | No flux; equivalent to a solid wall | — |
| `Critical` | Ghost-cell WSE = $`\text{sill} + \tfrac{2}{3}(\mathrm{WSE} - \text{sill})`$; free outfall | — |

The zero-gradient condition sets $`\Delta\mathrm{WSE} = 0`$ across the ghost edge, so the momentum
term carries existing flow off the edge without reflection and without any additional
pressure gradient driving flow out. This is the standard transmissive outflow
condition used in most flood models.

`--closed-boundaries` sets all boundary cells to `Closed`. This is useful for
mass-balance benchmarking and catchment studies where no water should leave the domain.

A GeoJSON file (`--bc-file`) can assign different BC types to specific boundary
segments, for example to close a levee while leaving a river channel open.

#### M7.3 Adaptive timestep (former §7)

The simulation loop maintains an adaptive timestep bounded above by `--dt-max`.
Each step:

1. Compute $`\Delta t_{\text{cfl}} = 0.7 \times \Delta x_{\min} / \sqrt{g \times h_{99}}`$ where $`h_{99}`$ is the 99th-percentile
   wet-cell water depth.
2. Set $`\Delta t = \min(\Delta t_{\text{cfl}}, \Delta t_{\max}, t_{\text{end}} - t)`$ to avoid overshooting the end time.
3. If all cells are dry, fall back to $`\Delta t = \Delta t_{\max}`$ (the CFL denominator would be zero).

The final partial step is sized exactly to reach the requested simulation end time.

### M8 Manning's roughness per edge, as stated to 0.9.3

Formerly METHODS.md §5.5. The statement that the face value is the arithmetic mean of the two cells' values
holds for the SGS kernel (`surfacewater/kernels.jl`, `_manning_flux_ra*` calls) and for the SWE solver's eddy
viscosity; the standard-flow kernel uses the smaller of the two values, `min(n_i, n_j)`
(`surfacewater/kernels.jl`, `_bates_flux_limited*` calls; also `surfacewater/reference_steps.jl`), and SWE
friction uses each cell's own n. METHODS.md §3 gives the current statement.

Manning's $`n`$ per edge is the arithmetic mean of the two adjacent cell values:
$`n_{\text{edge}} = 0.5 \times (n_i + n_j)`$. This matches the LISFLOOD-FP convention and
standard shallow-water modelling practice.

A global value is set via `--manning-n` (default: 0.03 $`\text{s}/\text{m}^{1/3}`$). A per-cell
friction raster (GeoTIFF) can be supplied via `--friction`, which overrides the
global value at cells where the raster is finite.

---

### M9 Friction as described up to 0.11.x (superseded in 0.12.0)

Formerly METHODS.md §1.3 (last sentence), §2.2 and §3.2 (the face $`n`$). The current statement is METHODS.md
§2.2; the formulation is in `LEGACY.md` §H11.5.

> A mesh is generated once and reused: DEM elevations and the SGS tables are written into the mesh file
> (`--meshout`), so a later `--meshload` needs no re-sampling. A friction raster is sampled at the start of
> each run.

> **2.2 Friction.** Manning's $`n`$ is uniform (`--manning-n`, default 0.03 $`\mathrm{s\,m^{-1/3}}`$) or sampled
> from a GeoTIFF (`--friction`) at the cell centres, overriding the uniform value where the raster is finite.
> The face value used by each flow model is given in §3.

> (§3.2) … and $`n`$ the smaller of the two cells' Manning values.

## G. Material from MESHES.md

Text that MESHES.md carried up to 0.9.3 and that now lives here: provenance of the mesh-family work;
since 0.11.0 the raster nodata cells of the former default.

### G1 Plan of the mesh-family work (0.7.1–0.9.3)

Formerly the opening of MESHES.md, from its creation in 0.7.1. The plan is an internal working document; the
results it planned for are MESHES.md §2–§5 and TEST_CASES.md §8.

Plan and status of the mesh-family work: `docs/notes/MeshFamilies_DGGS_Plan_2026-11.md`.

### G2 A raster's nodata pixels as inert cells (0.2.0–0.10.x default; `--keep-nodata` since 0.11.0)

Formerly in MESHES.md §2 (raster-aligned Cartesian). Until 0.11.0
`--meshgen-cartesian raster.tif` made every pixel of the raster's rectangle a
cell; a nodata pixel became a cell with a NaN elevation:

> The raster's nodata pixels become inert cells. To end the domain at the data
> instead (the sides they shared become boundary sides, open unless
> `--closed-boundaries`): `cases/scripts/drop_nodata_cells.jl cart20.parquet cart20_data.parquet`.

An inert cell carries no flux on any of its faces, so the faces it shares with
cells that have data are walls. `--keep-nodata` still builds this mesh. Since
0.11.0 the default mesh leaves those pixels out and closes the sides that faced
them (`nodata_sides`); the two agree on the cells with data except where a
stencil of the scheme saw the inert neighbour, which on the kept mesh is a face
with zero flux and on the default mesh a closed boundary side, as on any other
mesh (found while checking the change, 2026-12):

- the cell-velocity fit (vector friction, `--friction-model vector`, and the
  output velocities) includes the zero-flux face, i.e. a no-normal-flow
  constraint, which a closed boundary side does not give;
- Q-centring with `--q-centre-theta` below 1 averages over it;
- the WLSQ gradient's weights include the inert neighbour, whose difference is
  then skipped (a one-sided difference with the two-sided weight); the diamond
  gradient falls back to the WLSQ path at a vertex of an inert cell;
- the diamond gradient's projection is centred on the mean of all cell
  centres, inert cells included (a global effect of the order of 1e-5 of the
  face gradient on a 0.6 km domain);
- `--cfl-mode legacy` takes the smallest cell, inert cells included;
- `--open-boundary legacy` (the most outward neighbour) could pick an inert
  neighbour, which meant flat extrapolation;
- SWE leaves a face with an inert cell out altogether (no wall reflection of
  the momentum towards it), where a closed side is a reflecting wall.

With the standard engine at `--scheme legacy --q-centre-theta 1
--open-boundary normal` (and with `--limiter hybrid`, or the η filter) the
two meshes give bit-identical depths and volumes (`test/test_cartesian_nodata.jl`
N4); with the defaults, on a synthetic 5 m catchment with 37% nodata and an
hour of point inflow, the stored volume differed by 1.0e-3 (standard), 1.8e-3
(SWE) and 9e-5 (SGS, 25 m pixel blocks), and depths by at most 4 cm in 10–15
cells at the edge.

### G3 Coordinate operations chosen per point (to 0.12.x; `--crs-op per-point` since 0.13.0)

Until 0.13.0 every transformation between a raster's CRS and WGS 84 was a
GDAL coordinate transformation (`ArchGDAL.createcoordtrans`, axes in GIS
order) made for the call, with GDAL's default selection: PROJ's candidate
operations for the CRS pair, and for each point the best one whose area of
use contains it. Where a CRS's datum shifts to WGS 84 cover only part of a
raster, the points outside got PROJ's fallback. For LUREF / Luxembourg TM
(EPSG:2169; "LUREF to WGS 84 (3)/(4)", lon 5.73–6.53, lat 49.44–50.19) the
fallback was a ballpark transformation (no datum shift) whenever PROJ could not
identify the raster's CRS with EPSG:2169 — as for the Alzette LiDAR DEM, whose
GeoTIFF names its horizontal CRS "LUREF / Luxembourg TM + NG95 height" — about
150 m (105 m W, 117 m S) from the datum shift. Found in 0.12.1 on the Alzette
10 m raster-aligned Cartesian mesh: a row of 2,440 stretched cells of about
1,270 m² (pixels of 100 m²) in cell row 699 from the south (raster row 3662
from the top), faces at cos θ 0.77, and the cells south of it shifted by
~150 m; a lon/lat mesh (IGEO7, 20 m) sampled the DEM ~150 m off south of
49.44° N. Elevations of a raster-aligned mesh were the pixels' own and right;
the round trip CRS → lon/lat → CRS used the ballpark both ways and came back
to the same pixel, so rasters sampled onto that mesh were also read at the
right pixels — its geometry (areas, lengths, normals at the seam) and its
positions were wrong. `--crs-op per-point` (FLOODA5_CRS_OP=per-point) still
makes these transformations.

---

### G4 Pinned coordinate operations evaluated by PROJ (0.13.0–0.16.x; `--crs-eval proj` since 0.17.0)

From 0.13.0 to 0.16.x the one operation per CRS (§G3, MESHES §2 "Coordinate
transformations") was run by PROJ (`proj_trans_generic` on the pipeline
string), and MESHES said: "lon/lat → CRS uses that operation's inverse as PROJ
writes it, so where PROJ would have chosen the same operation the results are
PROJ's own, to the bit (British National Grid: "OSGB36 to WGS 84 (6)" covers
Great Britain, and Carlisle meshes and results are unchanged)". PROJ evaluates
with the platform's C maths library: the same pipeline gave 7 x and 8 y values
in 200,000 points up to 7 ulps (8e-10 m) apart on an Intel Xeon E-2278G and an
AMD Ryzen 9 9950X3D, and the rHEALPix Carlisle SGS mesh built on the two
machines differed by ≤ 2e-12 m in 1,336 of 48,871 cell elevations and in every
SGS table column (every geometry column identical). Each machine reproduced its
own mesh exactly. Since 0.17.0 FloodA5 evaluates the pipelines itself
(`mesh/CRSEval.jl`); `--crs-eval proj` (or `FLOODA5_CRS_EVAL=proj`) restores
PROJ's evaluation, and with it the 0.13.0–0.16.x meshes of the machine they are
built on.

## Q. Material from A5_QUIRKS.md

Text that A5_QUIRKS.md carried up to 0.9.3 and that is superseded, speculative or inaccurate; the current A5
quirks reference is A5_QUIRKS.md (section numbers unchanged).

### Q1 The dual-sublattice bug and its first fix (2026-03; pya5 0.x)

Formerly A5_QUIRKS.md §1 ("Dual Sublattice — The Most Important Quirk"). In 0.9.3 the generator seeds with
pya5 1.x `polygon_to_cells` ("overlapping") or 0.x `fill_polygon`, then expands through `grid_disk` and keeps
every cell whose **polygon intersects** the AOI (not whose centre lies inside it), and finds adjacency from
shared vertices (A5_QUIRKS.md §1). Two statements below are not correct: the two "sublattices" are not a
2-colouring of the adjacency graph (three cells meet at many A5 vertices, so the graph has triangles; the
res-14 square test mesh's graph is not bipartite, `test/audit_vertex_winding.jl` and
`projectinstructions/FloodA5_PhaseA_Task1_Task2_Findings.md`), and the leading hex nibble is not a general
sublattice marker (all 27 cells of that mesh share nibble `4`). The code sketch is pya5 0.x only
(`uncompact(cells, resolution)`).

**Root cause of Bug 35 — the most significant mesh bug in the project.**

At every A5 resolution level, pentagons tile in **two interleaved sublattices**. At resolution 14, these correspond to cells whose hex IDs begin with `8e…` and `9e…` (the leading nibble encodes the sublattice). The two sublattices are geometrically complementary — every `9e…` cell is surrounded exclusively by `8e…` neighbours, and vice versa.

**`fill_polygon + uncompact` returns only one sublattice.** If you call `pya5.fill_polygon(aoi, resolution)` followed by `pya5.uncompact(cells, resolution)`, you get only the `9e…` cells (or only `8e…` — which sublattice depends on the AOI and resolution). Their edge-neighbours belong entirely to the other sublattice, which `fill_polygon` never returns.

**Consequence:** A mesh built from `fill_polygon` alone has zero edges — no cell has any neighbour in the mesh. The EdgeList is empty and the model produces no flux.

**Fix (in `a5_bridge.py`):**
After `fill_polygon + uncompact`, collect all `grid_disk(cell, 1)` neighbours of the primary cells, `uncompact` them to the target resolution, filter to those whose centres lie inside the AOI, and add them:

```python
primary = set(pya5.uncompact(pya5.fill_polygon(aoi_wkt, resolution), resolution))
neighbours = set()
for cell in primary:
    disk = pya5.uncompact(pya5.grid_disk(cell, 1), resolution)
    neighbours.update(disk)
# Add neighbours whose centres are inside the AOI
inside = {c for c in neighbours - primary if point_in_polygon(cell_centre(c), aoi)}
all_cells = primary | inside
```

**Any mesh file generated before this fix (Bug 35, 2026-03-31) is incorrect and must be regenerated with `--meshgen`.**

### Q2 Parent–child relationship and multi-resolution (AMR) plans ("Phase 3"; never implemented)

Formerly A5_QUIRKS.md §7 ("Parent–Child Relationship and Phase 3 AMR") and §10 ("Phase 3 Multi-Resolution
Considerations"). No adaptive refinement exists in 0.9.3. The statement that a cell has five children is
wrong: A5 has aperture 4 (pya5 1.0 `cell_to_children` returns 4 cells one level down; resolution $`r`$ has
$`60 \cdot 4^{r-1}`$ cells). `FlowState.sgs_tables` has since become a vector of `SGSTable` (packed per device for the
GPU backends), and the adjacency matrix is sized by `state.max_neighbours`, not 5.

#### Q2.1 Parent–child relationship and Phase 3 AMR (former §7)

At adjacent resolution levels, A5 cells obey a strict parent–child relationship:
- One parent cell at level $`L`$ contains exactly 5 children at level $`L+1`$
- Children cover the same geographic area as the parent without gaps or overlaps

This property is exploited in Phase 3 (AMR) for conservative refinement: a coarse cell can be split into 5 fine cells, conserving volume, and reassembled without re-meshing.

**Implication for current code:** `_edge_geometry` (which computes the
non-orthogonality cosine and the tangential correction vector in one pass —
see `HYDRAULICS.md` §7.1) is already designed to accept cell pairs at
different resolution levels; it takes raw boundary arrays and centre
coordinates, not a shared-resolution assumption. No interface change is
needed for Phase 3.

#### Q2.2 Phase 3 multi-resolution considerations (former §10)

Several design decisions in the current single-resolution code anticipate Phase 3:

| Feature | Current state | Phase 3 relevance |
|---------|--------------|-------------------|
| `EdgeList.cell_i < cell_j` ordering | Enforced | Works for mixed-resolution cells as long as indices are consistent |
| `_edge_geometry` accepts raw boundaries | Already takes raw arrays | Can handle coarse/fine boundary pairs |
| `adj_matrix` retained alongside EdgeList | Yes | Needed for refinement trigger queries (wet/dry front detection) |
| `sgs_cell_area` stored in parquet | Yes | Cell area needed for conservative volume redistribution at refinement |
| `FlowState.sgs_tables` is `Vector{Any}` | Placeholder | Will become `Vector{Union{SGSTable, Nothing}}` in Phase 3 |

The primary Phase 3 data structure addition is `MultiResMesh`: a multi-level cell store with parent/child pointers and a coarse/fine interface flux handler.

### Q3 Superseded wording and code sketches in A5_QUIRKS.md §2–§6 (to 0.9.3)

Formerly parts of A5_QUIRKS.md's header and §2, §3, §4 and §6, replaced by current descriptions.

**Header note (written for the Cartesian backend's branch, 0.2.0 work):**

_Note: everything below is specific to the A5 backend. FloodA5 also has a plain Cartesian mesh backend (`mesh/CartesianGrid.jl`, `cartesian-formulation` branch) with none of these quirks — no dual sublattice, no `pya5`, fixed 4-neighbour topology, explicit adjacency — which exists precisely so solver behaviour can be separated from A5 grid geometry. See `HYDRAULICS.md` §14._

**Provenance of §2 and §3.** §2 (ID padding) was headed "Root cause of Bug 32"; §3 (`grid_disk` compact
results) "Root cause of Bug 34". The `_norm_cell_id` helper was introduced on the `cartesian-formulation`
branch, replacing "several separate inline copies of the bare parse/_to_hex call".

**Former §3 Julia sketch** (a pya5 0.x-only description; `A5Grid.grid_disk_neighbours` in 0.9.3 takes only
the cell ID and handles both versions):

```julia
function grid_disk_neighbours(cell_id::String, resolution::Int)
    # ... calls pya5.grid_disk via Python bridge
    # Must call uncompact before returning
end
```

**Former §4 Julia snippet.** A5_QUIRKS.md listed a Julia longitude normaliser,
`_norm_lon(lon::Float64) = mod(lon + 180.0, 360.0) - 180.0`; no such function exists in the 0.9.3 code
(normalisation is done in `a5_bridge.py` only).

**Former §6 adjacency paragraph:**

Interior A5 cells have exactly 5 edge-sharing neighbours. Cells near the boundary of the AOI may have 3 or 4 neighbours (some neighbours fall outside the AOI and are excluded from the mesh).

The `adj_matrix` is sized `(max_nb=5, n_cells)`. Empty slots are `0` (zero-indexed as "no neighbour"). The EdgeList is built only from non-zero slots.

**Former §11 heading:** "pya5 0.x vs 1.x — Cell IDs Changed (WP-M1, 2026-10)"; pya5 1.x support was
released in FloodA5 0.2.0.

---

## U. Material from USER_GUIDE.md

Text moved out of the user guide when it was rewritten for 0.9.3: option descriptions, examples and notes written for earlier defaults, kept here verbatim (headings added) so the record survives.

### U2 Thread count for mesh generation: the full note (written for 0.2.x; still the advice in 0.9.3)

Formerly the callout in USER_GUIDE.md §2. The current guide keeps the advice
(`--threads 1` for mesh generation; retry with it after a low-level crash) in
two lines.

> **Thread count for mesh generation:** the recommended default is
> `--threads 1` for mesh generation (stages 1+2, i.e. any run using
> `--meshgen`). This is a conservative recommendation, not an absolute
> requirement: two specific crashes previously traced to threaded calls
> into the Python/GDAL bridge (`PyCall`'s garbage-collector finaliser firing
> on a non-main thread) have been fixed, and `--threads auto` mesh
> generation — including DEM sampling — has since run successfully.
> However, DEM sampling still makes coordinate-transform calls into the
> same Python/GDAL bridge from inside a threaded loop, the general pattern
> behind those crashes, and the failure mode was intermittent and
> mesh-size-dependent rather than immediate, so a clean run is encouraging
> but not a guarantee at every mesh size or resolution. **If mesh
> generation crashes with a low-level fault (typically reported as
> `EXCEPTION_ACCESS_VIOLATION` or similar) rather than a normal Julia
> error, retry with `--threads 1`** — this has always resolved it.
> Simulation runs (stage 3, `--meshload`) are unaffected either way and are
> always safe with `--threads auto`.

The troubleshooting entry of the same guide (formerly §9) added: "This is a
known interaction between Julia's garbage collector and the Python/GDAL
bridge (`PyCall`) when a coordinate-transform call happens on a non-main
thread."

### U3.3 The friction raster as described up to 0.11.x (superseded in 0.12.0)

Formerly USER_GUIDE.md §3.3, the `--friction` row of §4.3 and §5.9. The current text is USER_GUIDE.md §3.3; the
formulation is in `LEGACY.md` §H11.5.

> **3.3 Friction raster.** An optional per-cell Manning's roughness raster can be supplied via `--friction`.
> The raster must be GDAL-readable. Cell values are sampled at cell centres. Cells where the raster is `NaN` or
> outside the raster extent use the global `--manning-n` value (default 0.03 $`\text{s}/\text{m}^{1/3}`$).

> | `--friction FILE` | — | Friction raster: per-cell Manning's n sampled at cell centres; overrides
> `--manning-n` where the raster is finite. |

> (§5.9) The friction raster should contain Manning's n values. Cells outside the raster extent, or where it is
> NaN, use the global `--manning-n` value.

### U3.5 The order of the boundary inputs up to 0.17.x: `--closed-boundaries` last (superseded in 0.18.0)

Formerly USER_GUIDE.md §3.5, the `--closed-boundaries` row of §4.5, DATA_FORMATS.md §4 and `--help`. Up to
0.17.x `--closed-boundaries` was applied after every other boundary input, so it also closed the sides that
`.bci` FREE entries (points and, from 0.14.0, `N`/`E`/`S`/`W` ranges) and `--bc-file` features had opened.
Results change in 0.18.0 only for runs that combine `--closed-boundaries` with `--inflow-bci` FREE entries or
`--bc-file` open features.

> (§3.5) in order, the types are: the default (open), those sides closed, `.bci` edge entries
> (`N`/`E`/`S`/`W`), `.bci` FREE points, `--bc-file` features, and last `--closed-boundaries` (all closed).

> | `--closed-boundaries` | off | Treat all domain-edge cells as closed walls (no outflow). Overrides
> `--bc-file`. Useful for mass-balance benchmarking. |

### U4.3a Directional-bias correction options, as first documented (0.2.x–0.3.0; superseded by the `--scheme` defaults in 0.3.0)

Formerly USER_GUIDE.md §4.3a, "Directional-bias correction options (standard
flow only)". The section was written when these flags were opt-in research
options with legacy defaults (0.2.x), and was then extended for `--scheme`
(0.2.x, 0.3.0). In the current guide the scheme leads and the flags are
listed with their scheme values (USER_GUIDE.md §4.3a). The text below is as
it stood at 0.9.3; branch names and work-package labels (WP0–WP2c, D1b, D4,
D6′) are the project's internal ones.

**These flags are designed for, and validated only with, `--flow-model standard`.**
Under `--flow-model sgs`, `--face-flux-method diamond`
and `--momentum-model cell` are ignored (a startup warning is printed).
`--gradient-correction on`, `--gradient-correction-alpha` and
`--q-centre-theta` **do** affect `step_sgs!` (it applies the legacy WLSQ + $`\hat{V}`$
correction), but that SGS path is not yet validated — a warning is printed.
(Earlier versions of this guide, and the startup warning, wrongly described
gradient correction as a no-op under SGS; corrected in WP0, 2026-10.)

All defaults below are the **legacy, uncorrected Bates (2010) behaviour** —
nothing in this table changes the default simulation output. They exist for
A/B comparison while the directional-bias correction work
(`flow-direction-fixes` and `directional-bias-reformulation` branches) is
validated on more test domains (see §8 of `HYDRAULICS.md` for the current
recommendation and open items).

| Flag | Default | Description |
|---|---|---|
| `--q-centre-mode legacy\|oriented\|consistent` | `legacy` (`consistent` under `--scheme recommended` and `v0.2`, standard flow; no effect at $`\theta = 1`$) | (WP2c) How Q-centring uses its collinear partner faces. `legacy`: as stored — on A5 about two partners in three are oriented against the edge, which makes Q-centring a $`\Delta t`$-dependent resistance (lower conveyance; `HYDRAULICS.md` §15.4). `oriented`: signs corrected, but pentagon partners are not parallel (deflects the flow). `consistent`: signs corrected and each partner mapped onto the edge normal — exact for uniform flow. All three are identical on Cartesian grids. |
| `--courant C` | `0.7` | Courant number of the adaptive timestep, in (0, 1]. |
| `--source-order pre\|post` | `post` with `--flow-model sgs`, otherwise `pre` (SWE: `pre` only) | (0.9.0) When rainfall and point sources (inflows, injections) enter a step. `pre`: before the face fluxes are computed. `post`: after the step's flux update, so that a large inflow into a small cell does not lift the level its faces see by $`Q\,\Delta t / \text{area}`$ — with `pre` that lift moves with the adaptive $`\Delta t`$, and on SGS the two drove the inflow cell into a checkerboard that spread over the mesh (`HYDRAULICS.md` §15.15). Volumes and mass balance are the same either way. |
| `--cell-order spatial\|file` | `spatial` | (WP4) Order of the cells in memory during the simulation. `spatial` sorts them along a Morton curve (1.4–1.7× faster steps); `file` keeps the mesh file's order. Results agree to round-off (but see `HYDRAULICS.md` §15.5 for the standard solver); HDF5 output is in the file's order either way. Ignored with legacy Q-centring, which depends on the order. |
| `--q-centre-theta N` | `0.9` (`1` under `--scheme recommended`) | Spatial momentum-smoothing parameter $`\theta`$ for the Q-centred scheme (checkerboard suppression), range `[0.0, 1.0]`. `0.9` is the LISFLOOD-FP standard (light smoothing); `1.0` disables the scheme (pure Bates semi-implicit momentum — may reveal period-2 checkerboarding on fine/irregular meshes). |
| `--gradient-correction on\|off` | `off` | Enables the WLSQ non-orthogonal gradient correction in place of the legacy $`\cos\theta`$-only scaling. When `on`, the driving-head term is constructed by `--face-flux-method` below. Must be given an explicit `on`/`off` value (a bare flag is an error, to avoid accidentally swallowing the next argument). |
| `--gradient-correction-alpha N` | `1.0` | Only applies when `--gradient-correction on --face-flux-method legacy`. Scales the tangential (non-orthogonal) correction term. `1.0` = full over-relaxed correction; `0.0` = orthogonal-only correction (direct WSE-difference term alone, no tangential term). **`0.0` is the empirically more stable interim setting** found during real-mesh testing (see `HYDRAULICS.md` §8) — `1.0` gives a larger correction but has been observed to overshoot into a mirrored bias under sustained ponding. Has no effect with `--face-flux-method diamond`. |
| `--face-flux-method legacy\|diamond\|diamond-wetdry` | `legacy` | Only applies when `--gradient-correction on`. Selects how the corrected driving head is constructed. `legacy`: cell-centred WLSQ gradient, averaged onto the face, then skewness-corrected. `diamond`: face-local reconstruction built directly from the two adjacent cell centres and the edge's own two shared vertices, with no cell-averaged-then-shared gradient. Proven exact for linear fields; falls back to `legacy` automatically on any individual edge whose diamond geometry is degenerate (rare, confined to AOI-boundary vertices — see `HYDRAULICS.md` §7). |
| `--momentum-model edge\|cell` | `edge` | Selects how previous-timestep momentum (`q_prev`) is represented. `edge`: one independent scalar per cell face (5 on A5, 4 on the Cartesian backend — see `--meshgen-cartesian` above) — the original Bates representation, derived for a rectangular grid where this is exact by construction. `cell`: a single 2D discharge vector per cell, reconstructed each step from all of that cell's face fluxes by WLSQ (Perot-style), then projected onto each face normal. Empirically the stronger of the two correction levers tested to date on A5 (see `HYDRAULICS.md` §7.3); as of this writing it is also the untested next step in diagnosing a separate, mesh-independent directional bias found on the Cartesian backend — see `HYDRAULICS.md` §14. |
| `--friction-model component\|vector` | `component` | Discharge magnitude in the friction term and the Froude limiter (WP1). `component`: the face-normal discharge only (Bates 2010 / LISFLOOD-FP ACC), which makes face conductance depend on face orientation — a directional bias that grid refinement cannot remove. `vector`: the full magnitude $`\sqrt{q_n^2 + q_t^2}`$, with $`q_t`$ from the reconstructed cell vectors; rotationally consistent. Standard and SGS solvers. See `HYDRAULICS.md` §15. |
| `--momentum-model blend` | — | (WP2) $`\theta\, q_{\text{face}} + (1 - \theta)\,(\text{projection of the averaged cell vector})`$, $`\theta`$ from `--q-centre-theta`; $`\theta = 1`$ is edge momentum without smoothing, $`\theta = 0`$ is `cell`. **Checkerboards on the Carlisle DEM at $`\theta = 0.9`$** (as does `cell`); experimental. |
| `--limiter legacy\|positivity\|hybrid` | `legacy` | (WP2) `positivity`: one positivity-preserving scale factor per donor cell in place of the per-edge volume limiter and donor cap — **not stable on its own** on real terrain. `hybrid`: keeps the per-edge volume limiter and replaces only the per-edge donor cap; as smooth as `legacy`. |
| `--cfl-mode legacy\|local` | `legacy` | (WP2) `local`: $`\Delta t = 0.7 \cdot \min`$ over wet cells of $`\ell / \sqrt{g h}`$, $`\ell = 4 \cdot \text{area} / \text{perimeter}`$, instead of $`\sqrt{\min \text{area}}`$ with the 99th-percentile depth. About 25% more steps on Carlisle; removes the early rain-on-slopes noise. |
| `--boundary-limiter legacy\|positivity` | `legacy` | (D1b) `positivity`: open-boundary outflow is limited only by what the boundary cell holds, not by the $`1/\Delta t`$ volume limiter and donor cap. |
| `--open-boundary normal\|legacy` | `legacy` | (0.3.0) Open (zero-gradient) boundaries. `normal`: a free outflow at normal depth — the ghost cell continues the bed slope from the inward neighbour at the boundary cell's depth. `legacy`: before 0.3.0, the water-level slope from the most outward neighbour (along the edge), which held water back at outlets (`HYDRAULICS.md` §15.11). |
| `--eta-filter C_S` | `0` | (D4, standard flow) Conservative free-surface high-pass filter: water exchanged across wet faces in proportion to the jump in the residual of a local planar fit, at a rate $`C_s \sqrt{g h} / \ell`$ that does not depend on $`\Delta t`$ (`HYDRAULICS.md` §15.8). |
| `--momentum-damping C_M` | `0` | (D6′, standard flow; needs the diamond face gradient, edge momentum and vector friction) Exactly divergence-free damping of the circulating part of the face discharges, an eddy viscosity $`\nu = C_m\, V\, \ell`$ at each mesh vertex (`HYDRAULICS.md` §15.9). |
| `--momentum-damping-scale wave\|flow` | `wave` | $`V = \sqrt{g h}`$ (`wave`) or the local speed $`\lvert u \rvert`$ (`flow`). |

`--face-flux-method diamond-wetdry` (WP2) is `diamond` with the two-point face
gradient wherever an edge's vertex stencil includes a dry cell.

**Defaults (0.3.0): `--scheme recommended`.** Any of
`--gradient-correction`, `--face-flux-method`, `--friction-model`,
`--limiter`, `--cfl-mode`, `--momentum-model`, `--q-centre-mode`,
`--q-centre-theta`, `--boundary-limiter`, `--eta-filter`, `--momentum-damping`
and `--momentum-damping-scale` that you do not give takes the scheme's value
for the flow model; explicit flags always win. `--scheme v0.2` restores the
0.2.x default and `--scheme legacy` the pre-2026-10 behaviour, both exactly.

| Flow model | `--scheme recommended` (default) | `--scheme v0.2` |
|---|---|---|
| standard | `--gradient-correction on --face-flux-method diamond-wetdry --friction-model vector --limiter positivity --boundary-limiter positivity --cfl-mode local --q-centre-theta 1 --eta-filter 0.05 --open-boundary normal` | `--gradient-correction on --face-flux-method diamond-wetdry --friction-model vector --limiter hybrid --cfl-mode local --q-centre-mode consistent` |
| sgs | `--friction-model vector --cfl-mode local --q-centre-theta 1 --open-boundary normal` | `--friction-model vector --cfl-mode local --q-centre-theta 1` |

`--momentum-damping` is off in every scheme. See `HYDRAULICS.md` §15.11 for
the evidence. The defaults listed in the
table above for the individual flags are their `--scheme legacy` values.

(Note added when this text was moved, 0.9.3: the `sgs` row of the
`recommended` column above was incomplete from 0.7.0 on. Since 0.7.0
`--scheme recommended` also gives SGS `--limiter positivity` and
`--boundary-limiter positivity` (`scheme_options` and
`scheme_boundary_limiter` in `FloodModel.jl`; CHANGELOG 0.7.0).)

### U4.4 A point source's cell up to 0.26.0: the nearest centre in plain degrees

Formerly USER_GUIDE.md §4.4 and the model's `_find_nearest_cell`. Up to 0.26.0 a point source
(`--injection-point`, `--rainpoint`, `--inflow-point`, a `.bci` `P` entry) went to the cell whose centre was
nearest in degrees, $`\sqrt{\Delta\lambda^2 + \Delta\varphi^2}`$, with no $`\cos\varphi`$ on the longitude
difference. That stretches east–west distances by $`1/\cos\varphi`$ (1.74 at 55°N). On squares along the
parallels and meridians it picks the same cell, because the nearest column and the nearest row are found
independently. On any other mesh a centre to the north or south could win over a nearer one to the east or
west: on an A5 mesh of 89 m cells at 55°N, 41 of 437 points on a regular grid went to a neighbour of their
nearest cell, up to 1.57 times as far away (`test/test_audit_ef.jl` E3). Since then the distance is
equirectangular about the point, as in `FA.source_cell`. Outputs record the cell used (`/inputs/sources`);
for outputs without `/inputs` (before 0.19.6) the readers still derive it in plain degrees
(`FO._nearest_cell0`), and the Makie replay does so for every run up to 0.26.0.

### U4.6 Output times up to 0.26.0: each interval counted from the frame before

Formerly USER_GUIDE.md §4.6 (`--output-interval`, `--stats-interval`) and the model's `_should_write_frame`
and `_stats_due`. Up to 0.26.0 a frame was written at the end of the first step with
$`t - t_\text{last} \ge S`$, $`t_\text{last}`$ the time of the frame before. A step ends a little after the
time it is due, and the next interval was counted from that late time, so the lateness added up: with steps
of 7 s and `--output-interval 60` the frames came every 63 s, 1372 in a day instead of 1440, the last 68 min
behind the multiple of 60 s it stood for (`test/test_audit_ef.jl` F1). With steps that divide the interval
the frames were regular, one step after the multiples (the first step of a run is always a frame, and the
intervals were counted from it). Since then a frame is due when $`t`$ has reached a multiple of $`S`$ that
the last frame had not: never more than a step late. Statistics under `--stats-interval S` followed the same
rule and changed with it. Outputs up to 0.26.0 keep their times (`/results/t`); comparing such a run with a
later one frame by frame needs matched times, not matched frame numbers.

### U5 Worked examples written for the defaults before 0.5.0 (0.1.x–0.4.x)

Formerly USER_GUIDE.md §2 (workflow example) and §5.1–5.2. Until 0.5.0 the
default flow model was `sgs`, so a mesh generated with `--dem` also got its
SGS tables and a plain `--meshload … --rainfall …` run was an SGS run. Since
0.5.0 the default is `standard`: the "stage 1+2" commands below build no SGS
tables unless `--flow-model sgs` is added, and the "SGS run" of §5.2 is a
standard-flow run. Two further problems with the §5.1 example as it stood at
0.9.3: `examples/example_aoi.geojson` is a box over the Thames at Oxford
(−1.35 to −1.10° E, 51.65 to 51.80° N), not "centred at 0°N, 0°E" as the
guide said, so `--rainpoint 0.0,0.0,50.0` put the rain into the mesh cell
nearest (0, 0), far outside that AOI. The current guide uses `test/square/square_domain.geojson` (a 1.5 km square at 0°, 0°).

Workflow example (formerly §2):

```bash
# Stage 1+2: generate mesh, sample DEM, build SGS tables (save to disk)
julia --threads auto FloodModel.jl \
    --meshgen my_aoi.geojson --meshres 14 \
    --dem my_dem.tif \
    --meshout my_mesh.parquet --mesh-only

# Stage 3: run simulation, reload mesh from disk
julia --threads auto FloodModel.jl \
    --meshload my_mesh.parquet \
    --rainfall 30 --sim-duration 7200 \
    --output my_sim.h5 --vis
```

Minimal run (formerly §5.1, "standard solver, no DEM"):

```bash
# Generate a small flat mesh (no DEM — all elevations zero)
julia --threads 1 FloodModel.jl \
    --meshgen examples/example_aoi.geojson --meshres 14 \
    --meshout test_mesh.parquet --flow-model standard --mesh-only

# Inject water at the mesh centre and watch it spread
julia --threads auto FloodModel.jl \
    --meshload test_mesh.parquet \
    --flow-model standard \
    --rainpoint 0.0,0.0,50.0 \
    --sim-duration 3600 \
    --vis makie
```

SGS run with a DEM (formerly §5.2):

```bash
# Stage 1+2: mesh generation with DEM and SGS tables (run once; takes a few minutes)
julia --threads 1 FloodModel.jl \
    --meshgen my_aoi.geojson --meshres 14 \
    --dem my_dem.tif \
    --meshout my_mesh_sgs.parquet --mesh-only

# Stage 3: simulation (fast to re-run with different parameters)
julia --threads auto FloodModel.jl \
    --meshload my_mesh_sgs.parquet \
    --rainfall 30 \
    --sim-duration 7200 \
    --output my_sim.h5 --output-interval 300 \
    --vis
```

The later examples (formerly §5.3–5.6) used the same `my_mesh_sgs.parquet`
without `--flow-model sgs`; they are kept in the current guide with a mesh
name that does not suggest SGS.

### U8 Performance notes written before 0.7.0 (0.1.x–0.6.x)

Formerly USER_GUIDE.md §8. The SGS timing refers to the table builder before
0.7.0 (512 Halton points per cell; since 0.7.0 a working grid of 1600 points
per cell and one conveyance table per face, so the timing no longer applies).
The `--dt-max` table was given for A5 resolution levels, without a recorded
source; since 0.2.x/0.3.0 the time step comes from the local CFL rule
(`--cfl-mode local`) and `--dt-max` is only its upper bound. The test cases
use `--dt-max 10` (Carlisle) and `--dt-max 2` (the small planar cases)
(`cases/registry/`).

> **SGS pre-processing** at resolution 14 with the default 512 Halton samples takes
> ~5 s for a 2,900-cell domain. At resolution 18 (~30,000 cells) this scales to
> several minutes. GPU acceleration (CUDA) reduces this roughly 10× for large domains.
>
> **Simulation timestep** is set by the wave-speed CFL criterion and `--dt-max`.
> A smaller `--dt-max` gives smoother output and better stability at the cost of
> more steps. Typical values:
>
> | Resolution | Recommended `--dt-max` |
> |---|---|
> | 14 | 60 s |
> | 16 | 30 s |
> | 18 | 10 s |
> | 20 | 5 s |
>
> **Multi-threading** helps most in the SGS table lookups and edge flux loops.

### U9 Troubleshooting entries that no longer describe 0.9.3 (formerly USER_GUIDE.md §9)

> **Simulation exits immediately with no output.** No water source was provided.
> Add `--rainfall`, `--rainpoint`, `--injection-point`, or `--inflow-bci` to the run.

In 0.9.3 this holds only with `--closed-boundaries`: `run_flood_model`
(`FloodModel.jl`, "Run guard") counts open boundaries as a reason to
simulate, so a run with open boundaries and no source goes ahead on a dry
domain. The `--mesh-only` description ("Implied when no water source is
provided") has the same limitation.

---

## A. Material from ARCHITECTURE.md

Developer-facing descriptions of FloodA5's structure that the current `docs/ARCHITECTURE.md` (0.9.3) no longer carries in full, kept here word for word (apart from a heading and a provenance line per section) for readers tracing older code, branches or results.

### A1 Directional-bias correction as the main extension point (0.1.0–0.2.x; superseded by the `--scheme` defaults in 0.3.0)

Formerly ARCHITECTURE.md §4, "Adding a new directional-bias correction". Between 0.1.0 and 0.2.x the gradient-correction, face-flux and momentum-model options were the main open line of development, and this was the extension point described for them. Since 0.3.0 the default is the `--scheme recommended` combination (`scheme_options` in `FloodModel.jl`; HYDRAULICS.md §15.10–15.11), and a new hydraulic option is added as a kernel option (ARCHITECTURE.md §4, "Adding a flow formulation or a kernel option"). The machinery below is still in the code and selectable.

The `--gradient-correction` / `--face-flux-method` / `--momentum-model`
machinery (see `HYDRAULICS.md` §7) is deliberately structured so a new
correction can be added without touching the others:

1. A new driving-head construction (like the diamond method) is a new
   function taking pre-computed geometry and cell/edge state and returning
   $`\Delta\mathrm{WSE}_n`$, dispatched on a new `face_flux_method` symbol in
   `step_standard!` Phase A. It does not need a new flux kernel — B1's
   proof (see `FloodA5_PhaseB_B1_FaceFluxEquation.md` in the project's
   internal development history) established that any exact gradient
   source plugs into the existing `_bates_flux_limited_corrected`
   unchanged.
2. A new momentum representation (like the cell-vector model) is a new
   `momentum_model` symbol, a new per-cell or per-edge state array on
   `FlowState`, and a dispatch branch computing `q_prev_eff` in
   `step_standard!` Phase A plus a reconstruction step in Phase F.
3. **Either kind of correction currently only reaches `step_standard!`.**
   Extending either to `step_sgs!` is open work — see `HYDRAULICS.md` §9.5
   for the specific known risk (interaction with the SGS dry-cell WSE
   clamp) that needs resolving first.

### A2 FloodModel.jl, A5Grid.jl, DiamondFlux.jl and flow2d.jl as described up to 0.2.x (superseded by the kernel restructuring of 0.2.0 and the compute backends of 0.3.1)

Formerly ARCHITECTURE.md §1 (module list) and §2 (the `FloodModel.jl`, `mesh/A5Grid.jl`, `mesh/a5_bridge.py`, `mesh/DiamondFlux.jl` and `surfacewater/flow2d.jl` subsections). Written for 0.1.x and patched until 0.8.x. Stale points as of 0.9.3: the serial Phase B scatter was replaced by a per-cell gather over a cell → edge index (0.2.0, WP4 stage 2); the edge loop became the kernels of `surfacewater/kernels.jl`; the SGS runtime lookups `flow_area_from_wse`, `wetted_perim_from_wse`, `hydraulic_radius_from_wse` were replaced by the face tables (`face_apk`, `face_crit`; 0.7.0–0.8.0); the include list is much longer (ARCHITECTURE.md §1.4); `--face-flux-method legacy` is no longer the default face gradient (0.3.0: `diamond-wetdry`); `Q_CENTRE_THETA_DEFAULT = 0.9` is no longer the run default ($`\theta = 1`$ under `--scheme recommended`).

Former module list (§1):

```
FloodModel.jl          Entry point, CLI, simulation loop, FlowState
mesh/A5Grid.jl         Julia module: mesh struct, DEM sampling, SGS tables
mesh/CartesianGrid.jl  Cartesian (4-connected) mesh backend — pure Julia,
                       no Python bridge (see mesh/CartesianGrid.jl
                       and HYDRAULICS.md §14)
mesh/DiamondFlux.jl    Diamond face-flux reconstruction (opt-in; see HYDRAULICS.md §7.2)
mesh/a5_bridge.py      Python subprocess: pya5 calls (0.x and 1.x), GeoParquet I/O
mesh/migrate_mesh_ids.py   pya5 0.x → 1.x cell-ID migration (A5_QUIRKS.md §11)
mesh/mesh_families.py  Generic polygon meshes: hex, rotated Cartesian, Voronoi, import
mesh/dggs_families.py  DGGS meshes: H3, IGEO7, ISEA3H, HEALPix, rHEALPix (docs/MESHES.md)
mesh/DGGSGrid.jl       --meshgen-dggs: runs dggs_families.py and loads the mesh (plain include)
surfacewater/flow2d.jl Pure physics kernels (Bates, Manning R-A, CFL)
surfacewater/kernels.jl  Per-edge time-step kernels (StdOpts/SGSOpts type parameters)
surfacewater/reference_steps.jl  Frozen reference step functions (bit-equality tests)
boundaryinputs/        Source types, BC types, hydrograph I/O
visualisation/         CesiumJS and GLMakie backends, post-processing tools
```

**`FloodModel.jl`** — The entry point and main application file. Responsibilities:

- **Type definitions** — `FlowState`, `EdgeList`, `InjectionPoint`, `RainPoint`,
  `AbstractSource`, `GhostEdge`, `BCType`, and the `FlowMethod` hierarchy
  (`StandardFlow`, `SGSFlow`). These are defined here rather than in their
  respective modules because `FlowState` references them and Julia requires
  types to be defined before use.
- **CLI parsing** — `_pop_flag` / `_pop_bool` helpers and the `main()` function.
  The `print_help()` function is the authoritative CLI reference.
- **Mesh initialisation** — `initialise_flow_model(mesh, method)` builds the
  `EdgeList`, assigns SGS tables, detects boundary cells, builds ghost edges,
  pre-computes the WLSQ gradient and cell-momentum weight matrices (always,
  regardless of whether the directional-bias corrections are enabled — see
  `HYDRAULICS.md` §7), and — only when `--face-flux-method diamond` is
  selected — builds the diamond flux table (`mesh/DiamondFlux.jl`), which is
  otherwise left as `nothing` since it is more expensive to construct than
  the always-built WLSQ weights.
- **Simulation loop** — `run_simulation!(state, method, sources, ...)` drives
  the timestep loop. Each outer-loop step:
  1. Applies all water sources (`apply_source!` for every `AbstractSource`)
  2. Syncs `water_depth` from `volume` (standard solver only — SGS derives
     WSE from the hypsometric table directly inside `step_sgs!`)
  3. Calls `step_standard!` or `step_sgs!`, which implement their own
     internal phases (see below)
  4. Logs progress and writes output frames

  The step functions have their own internal phase lettering, which is
  *not* the same as the outer loop's steps above:

  | Phase | `step_standard!` | `step_sgs!` |
  |---|---|---|
  | A | Parallel edge flux computation | Parallel edge flux computation |
  | B | Serial `dV` scatter | Serial `dV` scatter, per-edge donor limiter |
  | C | Parallel cell volume update | Parallel cell volume update |
  | D | Open-boundary (ghost-edge) outflow | Open-boundary (ghost-edge) outflow |
  | E | Velocity computation | Velocity computation |
  | F | Cell-vector reconstruction `_reconstruct_qvec!` (`--momentum-model cell\|blend` or `--friction-model vector`) | Same, for `--friction-model vector` only |

**Include order matters.** `flow2d.jl` is included after type definitions but
before the step functions, because the step functions call kernels defined there.
`boundaryinputs/` files are included after `InjectionPoint` and `RainPoint` are
defined (sources dispatch on these types). The include order is:

```julia
include("mesh/A5Grid.jl")
include("visualisation/VisualisationServer.jl")
include("visualisation/MakieVisualiser.jl")
# ... type definitions ...
include("surfacewater/flow2d.jl")
include("boundaryinputs/boundary_conditions.jl")
include("boundaryinputs/sources.jl")
include("boundaryinputs/timeseries_io.jl")
```

**`mesh/A5Grid.jl`** — Julia module (`module A5Grid ... end`). Provides the mesh API used by
`FloodModel.jl`. Key responsibilities:

- **`A5Mesh` and `A5Cell` structs** — the in-memory mesh representation.
  `A5Mesh.cells` is a `Vector{A5Cell}`; static variables (elevation, friction)
  live in `A5Mesh.static_vars :: Dict{String, Vector{Float64}}`. Array variables
  (SGS curves) live in `A5Mesh.array_vars :: Dict{String, Matrix{Float64}}`.
- **Mesh generation** — `mesh_for_aoi(geojson, resolution)` delegates to
  `a5_bridge.py` via subprocess. Python handles all `pya5` calls and writes the
  GeoParquet file; Julia reads it back.
- **DEM sampling** — `sample_dem_mean!` and `sample_dem_centroid!` use ArchGDAL
  for GDAL-based raster access and CRS reprojection. Halton points are generated
  in `_halton(base, n, offset)`.
- **SGS pre-processing** — `build_sgs_tables!` builds hypsometric curves for
  cells and edges. The cell PIP step runs on GPU (CUDA) when available.
- **SGS runtime lookups** — `wse_from_volume`, `wetted_area_from_wse`,
  `flow_area_from_wse`, `wetted_perim_from_wse`, `hydraulic_radius_from_wse`.
  All are `@inline` for zero-overhead calls in the inner loop.
- **Cell query API** — `lonlat_to_cell`, `cell_to_lonlat`, `cell_to_boundary`,
  `cell_to_children`, `cell_to_parent`, `get_resolution`. These call `pya5` via
  PyCall with a `ReentrantLock` for thread safety.

**`mesh/a5_bridge.py`** — Python subprocess called by `A5Grid.jl` for mesh generation. It:

1. Calls `pya5.fill_polygon` + `pya5.uncompact` (pya5 0.x) or
   `pya5.polygon_to_cells` + `pya5.uncompact` (pya5 1.x) to enumerate cells at
   the target resolution, covering both A5 sublattices by adding `grid_disk`
   neighbours. The cell-ID scheme is recorded in the output file's metadata
   (`A5_QUIRKS.md` §11).
2. Computes boundary polygons via `pya5.cell_to_boundary` for each cell.
3. Normalises all cell IDs to 16-character zero-padded hex and all longitudes to
   [-180, 180].
4. Writes the mesh as GeoParquet using geopandas and pyarrow.

The bridge is invoked as `python mesh/a5_bridge.py mesh_for_aoi <aoi_wkt> <res> <out>`.
A smoke-test mode is available: `python mesh/a5_bridge.py check`.

**Why subprocess and not PyCall?** PyCall can call `pya5` for single-cell queries
(with a GIL lock), but `pya5`'s batch operations interact poorly with PyCall's
garbage collector in multithreaded Julia contexts. The subprocess boundary provides
complete isolation.

**`mesh/DiamondFlux.jl`** — Implements the diamond face-flux reconstruction (`--face-flux-method
diamond`; see `HYDRAULICS.md` §7.2). Deliberately does **not** add fields to
`EdgeList` — all diamond-specific geometry lives in a separate
`DiamondFluxTable`, keyed 1:1 with `EdgeList` by edge index, referenced from
`FlowState.diamond_table` (`nothing` unless `--face-flux-method diamond` is
selected). Key exports: `VertexRecord`, `eta_at_vertex`, `build_diamond_flux_table`.
When `--face-flux-method legacy` (the default) is selected, this file's
functions are loaded but never called — zero behavioural change.

**`surfacewater/flow2d.jl`** — Pure physics kernels — no `FlowState`, no mesh, no I/O. All functions are
`@inline` and operate on scalar `Float64` arguments only.

Key functions:

| Function | Description |
|---|---|
| `_bates_flux` | Bates eq. 9 inertial formulation. Base flux kernel. |
| `_bates_flux_limited` | `_bates_flux` + Froude limiter + volume limiter + consistent `q_stored`. Used by `step_standard!`. |
| `_manning_flux_ra` | Manning R-A formulation (`A`, `R` based). Used by `step_sgs!`. |
| `_ghost_wse` | Ghost-cell WSE for each BC type. |
| `_bates_ghost_flux` | Outflow flux across a ghost edge (standard solver). |
| `_manning_ghost_flux` | Outflow flux across a ghost edge (SGS solver). |
| `_cfl_dt` | Wave-speed CFL timestep. |
| `_q_centred` | Q-centred (spatially smoothed) unit discharge. |
| `_bates_flux_corrected` / `_bates_flux_limited_corrected` | WLSQ or diamond-corrected driving head, standard flow. See `HYDRAULICS.md` §7. |

Constants: `_G = 9.81`, `HFLOW_THRESHOLD = 0.001`, `FROUDE_LIMIT = 0.8`.
`N_SIDES = 5` still exists in `FloodModel.jl`, but only as an **A5-specific
legacy default** kept for the existing A5 test fixtures (and
`DONOR_EDGE_DIVISOR = 10`, `= 2 × N_SIDES`, until the 0.29 audit removed
it) — production code no longer reads either directly. The live, mesh-derived equivalents are `state.max_neighbours`
(5 on A5, 4 on the Cartesian backend, derived from the loaded mesh's own
adjacency) and `_donor_edge_divisor(state) = 2.0 * state.max_neighbours`,
and the Fix B volume limiter in `_bates_flux_limited`/
`_bates_flux_limited_corrected` takes a `vol_limit_divisor` keyword
(default `5.0`, i.e. unchanged A5 behaviour for any caller that doesn't
pass it) which `step_standard!` sets to `Float64(state.max_neighbours)`.
See the `FlowState.max_neighbours` comment in the struct listing below, and
the project's internal development history (available on request), for the full reasoning. `Q_CENTRE_THETA_DEFAULT = 0.9` is
only the *default* — the live value is `state.q_centre_theta`, set via
`--q-centre-theta` and threaded through explicitly (it was promoted from a
plain constant to a `FlowState` field so it could be varied per run for
the directional-bias correction work — see `HYDRAULICS.md` §7).

This file is designed to be includable independently (e.g. by a GPU kernel
wrapper or a 3D coupling plugin) without pulling in the full application.

### A3 Python bridge details for A5 meshes (written for pya5 0.x; formerly §5)

Formerly ARCHITECTURE.md §5, "Python Bridge Details". These conventions still hold for A5 meshes; they are documented in full, with pya5 1.x, in A5_QUIRKS.md §1–§3 and §11. They do not apply to the other mesh families, which carry an explicit `neighbours` column (MESHES.md §1).

**A5 cell ID conventions**

- pya5 returns cell IDs as Python `int`. The bridge converts to hex via
  `hex(cell_id).lstrip("0x").zfill(16)` — always 16 characters, zero-padded.
- Julia normalises all IDs to 16-char hex on load: `_norm_id(id) = A5Grid._to_hex(parse(UInt64, id, base=16))`.
- Never compare cell IDs without normalising both sides to 16-char hex.

**Dual sublattice**

`pya5.fill_polygon + uncompact` returns cells from only one A5 sublattice. The
bridge adds neighbours of these primary cells (via `grid_disk(cell, 1)`) and
includes those whose centres fall inside the AOI — capturing both sublattices.
Any mesh generated without this step will have zero edges and produce no flux.

**`grid_disk` returns compact results**

`pya5.grid_disk(cell, 1)` returns a compact result — a mix of cells at different
resolution levels. Always follow with `pya5.uncompact(disk, target_resolution)`
(pya5 0.x) or `pya5.uncompact(disk)` and drop compaction markers (pya5 1.x) — see
`A5_QUIRKS.md` §11 and `A5Grid.grid_disk_neighbours`.

### A4 FlowState, EdgeList and SGSTable as listed until 0.9.3 (the directional-bias grouping)

Formerly ARCHITECTURE.md §3. The listing below grouped `FlowState`'s fields around the directional-bias work and stopped at field 36 (`cell_length`); the struct has had 43 fields since 0.3.0 (ARCHITECTURE.md §3 lists them all, in order). Its `sgs_tables`, `ghost_edges` and `ghost_cell_bc` have been concretely typed since 0.2.0 (WP4), not `Vector{Any}`. The "WP1/WP2" comment's statement that `friction_model`, `limiter` and `cfl_mode` default to `:component`, `:legacy`, `:legacy` describes the backward-compatible constructors and `initialise_flow_model`'s keyword defaults, not the command line, whose `--scheme recommended` sets `:vector`, `:positivity`, `:local`.

```julia
mutable struct FlowState
    # ── Core per-cell state ──────────────────────────────────────────────
    cell_ids    :: Vector{String}
    water_depth :: Vector{Float64}   # m — diagnostic; derived from volume each step
    volume      :: Vector{Float64}   # m³ — PRIMARY STATE VARIABLE
    velocity    :: Vector{Float64}   # m/s scalar magnitude
    vel_u       :: Vector{Float64}   # m/s eastward velocity component
    vel_v       :: Vector{Float64}   # m/s northward velocity component
    elevation   :: Vector{Float64}
    manning_n   :: Vector{Float64}
    cell_area   :: Vector{Float64}
    cell_lons   :: Vector{Float64}
    cell_lats   :: Vector{Float64}
    adjacency   :: Dict{String, Vector{String}}
    adj_matrix  :: Matrix{Int}       # (max_nb × n_cells)
    edges       :: EdgeList
    sgs_tables  :: Vector{Any}       # Vector{SGSTable} for SGS; empty for standard

    # ── Open boundary / ghost-edge state ─────────────────────────────────
    boundary_mask :: BitVector
    ghost_edges   :: Vector{Any}     # Vector{GhostEdge}
    ghost_cell_bc :: Vector{Any}     # Vector{BCType}
    vol_removed   :: Float64         # cumulative ghost-edge outflow (m³)

    # ── Directional-bias correction state (see HYDRAULICS.md §7) ────────
    # Always allocated and populated regardless of whether corrections are
    # enabled — the cost of building them is small relative to mesh
    # generation, and it keeps FlowState's shape independent of CLI flags.
    grad_wse                  :: Matrix{Float64}   # (2 × n_cells) per-cell WSE gradient
    wlsq_weights              :: Matrix{Float64}   # (2×max_neighbours × n_cells) pre-computed WLSQ projection
    q_centre_theta            :: Float64           # --q-centre-theta
    gradient_correction       :: Bool              # --gradient-correction
    gradient_correction_alpha :: Float64           # --gradient-correction-alpha (legacy method only)
    qvec_u, qvec_v            :: Vector{Float64}   # per-cell 2D discharge vector (--momentum-model cell)
    cell_edge_index           :: Matrix{Int}       # (slot, cell) → edge index
    mom_weights               :: Matrix{Float64}   # (2×max_neighbours × n_cells) WLSQ projection for qvec
    momentum_model            :: Symbol            # :edge (default) or :cell
    face_flux_method          :: Symbol            # :legacy (default) or :diamond
    diamond_table             :: Any               # DiamondFluxTable, or nothing if :legacy

    # ── Mesh-backend generalisation (cartesian-formulation branch) ──────
    # max_neighbours: the mesh's own neighbour-count ceiling — 5 for A5,
    # 4 for the Cartesian backend (mesh/CartesianGrid.jl), derived once in
    # initialise_flow_model from the loaded mesh's actual adjacency, NOT a
    # hardcoded constant. Sizes adj_matrix/wlsq_weights/mom_weights/
    # cell_edge_index above (hence the "2×max_neighbours" comments) and
    # sets the ×2-safety-margin donor/volume-limiter divisors (see
    # `_donor_edge_divisor` and `vol_limit_divisor` in flow2d.jl). A cell
    # with fewer actual neighbours than this ceiling (a boundary cell on
    # either backend) simply leaves the extra matrix slots zero-padded —
    # the ACTUAL per-cell neighbour count is always derivable on demand via
    # `count(!iszero, view(adj_matrix, :, i))`, so no separate per-cell
    # array is stored. `N_SIDES = 5` still exists as a module constant, but
    # is now used only by A5-specific test fixtures — production code reads
    # this field instead.
    max_neighbours :: Int

    # ── WP1/WP2 (2026-10; see HYDRAULICS.md §15) ─────────────────────────
    # Fields 33–36. Backward-compatible 31-, 32- and 33-argument outer
    # constructors default them to the pre-WP1 behaviour.
    friction_model :: Symbol           # :component (default) or :vector
    limiter        :: Symbol           # :legacy (default), :positivity or :hybrid
    cfl_mode       :: Symbol           # :legacy (default) or :local
    cell_length    :: Vector{Float64}  # ℓ_i = 4A_i/P_i, for cfl_mode :local
end
```

`momentum_model` may also be `:blend`, and `face_flux_method` `:diamond_wetdry`.

`A5Mesh` (in `mesh/A5Grid.jl`) has an `id_scheme` field since WP-M1: `"a5-v0"`
(pya5 0.x cell IDs), `"a5-v1"` (pya5 1.x), `"cartesian"` or `"polygon"`. It is
read from and written to the GeoParquet metadata, and `load_mesh_geoparquet`
refuses an A5 mesh whose scheme differs from the installed pya5's.

The former `EdgeList` notes (unchanged in substance; ARCHITECTURE.md §3 now carries a shorter version):

**On `skew_x`/`skew_y`:** despite the field names (kept unchanged through a
revision to minimise diff size), these hold the *directional* correction
vector $`\hat{V} = \hat{\mathbf{n}} - c\,\hat{\mathbf{d}}`$ (dimensionless, $`\lvert\hat{V}\rvert = \sin\theta`$), **not** a positional
offset in metres. An earlier formulation genuinely did store a positional
offset here and was found to be geometrically incorrect — see the
`_edge_geometry` docstring in `mesh/A5Grid.jl` for the full account if
you're modifying anything that touches this field. This is exactly the
kind of thing worth reading before touching this code, not after.

### A5 Test files and diagnostic scripts of the directional-bias investigation and the Cartesian branch (0.1.x–0.4.x; formerly §7)

Formerly ARCHITECTURE.md §7, "Testing". The table below was the "key test files" list until 0.9.3; several of its files are not in the CI set (`test_a5grid.jl`, `test_flat_rainpoint.jl`, `test_point_spread.jl`, `test_planar_symmetry.jl`, `test_analytical_gradient_threeway.jl`, `synthetic_dem/test_sgs_synthetic.jl`, `bench_output_format.jl`, `test_plots_render.jl`). The current CI set is listed in ARCHITECTURE.md §7 and `ci/run_tests.sh`. The synthetic-DEM result quoted (5–14× more water through the notch) predates the 0.7.0 SGS rework; the current notch case is `planar_embankment` (TEST_CASES.md §2a). The open "resolution-refinement" question refers to HYDRAULICS.md §14 as it stood in 0.1.x–0.2.x.

Tests live in `test/`. Run individual test files with:

```bash
julia --threads auto --project=. test/test_sgs_unit.jl
```

Key test files:

| File | What it tests |
|---|---|
| `test_a5grid.jl` | A5Grid cell API |
| `test_edge_geometry.jl` | `_edge_geometry` ($`\cos\theta`$, tangential correction vector, face normal) |
| `test_sgs_unit.jl` | SGS hypsometric lookups, 5-cell chain routing |
| `test_sgs_edge_ra_tables.jl` | SGS edge flow area / wetted perimeter curves |
| `test_inflow_point.jl` | `InflowPoint`, `_interp_hydrograph`, `.bdy` reader, `.bci` parser |
| `test_open_boundary.jl` | Ghost edge geometry, BC types, outflow flux, mass balance |
| `test_output_format.jl` | HDF5 output format 2: run record, embedded mesh and inputs, geometry, `--rerun` bit-identical (O1–O4), format-1 reader (O5) |
| `bench_output_format.jl` | Format 1 vs format 2: write time, size, read times on an existing run (not in CI) |
| `test_analysis.jl` | `analysis/` (FA): one format-2 fixture run, then `test/analysis/test_*.jl` — core loading, parquet mesh = format-2 mesh, compare/divergence, shape, noise, channel metrics on synthetic fields with known answers (`FA_TEST_ONLY=shape,…` runs a subset) |
| `test_cases.jl` | `cases/` (FC): every registered case well formed (C1); the smoke tier end to end through the runner, against its expected values (C2); run reuse, changed commands, dry run (C3) |
| `test_plots.jl` | `visualisation/FloodA5Plots.jl` (FP) without CairoMakie: colour ranges, labels/times, frame matching, extent classes (= `FA.compare_fields`), map projection and aspect, run sources, run styles, on synthetic runs (P1–P8) |
| `test_plots_render.jl` | FP with CairoMakie: renders every figure type for two fixture runs to PNG (local only; skipped without CairoMakie) |
| `test_flat_rainpoint.jl` | Flat-terrain point-source integration test |
| `test_noc_correction.jl` | WLSQ gradient weights and reconstruction correctness (T-NOC1–5) |
| `test_point_spread.jl` | Point-spread directional-bias benchmark (convex hull, Polsby–Popper circularity) |
| `test_planar_symmetry.jl` | Planar-slope north/south volume-asymmetry benchmark — the primary directional-bias acceptance test |
| `test_mirror_symmetry.jl` | Synthetic mirror-symmetric geometry — isolates the driving-head formula from real-mesh noise |
| `test_cell_momentum.jl` | Cell-vector momentum reconstruction (`--momentum-model cell`) |
| `test_analytical_gradient_threeway.jl` | Gradient-reconstruction exactness, raw/limited flux comparison, `:edge`-vs-`:cell` convergence |
| `synthetic_dem/test_sgs_synthetic.jl` | Full SGS validation: mesh, routing, sub-cell notch, mass balance (T0–T4) |

The synthetic DEM test (`test_sgs_synthetic.jl`) is the most comprehensive
validation: it uses a purpose-built DEM with a Gaussian embankment containing
a sub-cell notch, and confirms that the SGS solver routes 5–14× more water through
the notch than the standard solver at the same injection history.

Several one-off audit/diagnostic scripts (`audit_vertex_valence.jl`,
`audit_diamond_gradient.jl`, `audit_centre_vs_centroid.jl`,
`audit_vertex_winding.jl`, `diagnose_skew_bias.jl`, and others) were written
during the directional-bias investigation to check specific geometric
properties against real mesh data rather than as ongoing regression tests.
They're kept in `test/` since they're cheap to re-run and useful if the
mesh-generation pipeline changes, but aren't part of the standard test
suite above.

Three further diagnostic scripts were added on the `cartesian-formulation`
branch, specifically for validating the Cartesian mesh backend
(`mesh/CartesianGrid.jl`) and investigating a mesh-independent directional
bias found while doing so — see `HYDRAULICS.md` §14 for the full story,
including a resolution-refinement test whose result (the bias got *worse*,
not better, at finer resolution) is still an open question:

| File | What it tests |
|---|---|
| `audit_cartesian_geometry.jl` | Adjacency correctness (count/symmetry/direction/distance, from `mesh.adjacency` directly) and edge-geometry orthogonality (`cos_theta`/`skew` via the real `_build_edge_list`) for any generated mesh — confirmed exact on the Cartesian backend. |
| `test_octagonal_anisotropy.jl` | Cardinal-vs-diagonal directional bias, via sectors centred exactly on the 8 compass bearings (fixes `test_point_spread.jl`'s sectors, which are centred *between* cardinal and diagonal bearings) plus a fixed-radius exact-bearing sample. The tool that found the open anisotropy result above. |
| `check_boundary_proximity.jl` | Reports how close a frame's wetted region is to each of the four domain edges (N/S/E/W separately) — a sanity check for whether a closed-boundary run's results might be contaminated by the front reaching a wall. |

### A6 Analysis scripts moved onto the analysis module (0.4.1)

Formerly ARCHITECTURE.md §2, `analysis/` subsection. A migration note from 0.4.1, when the metrics of the `test/` scripts moved into `analysis/` (`FA`).

The analysis scripts in `test/` (`wp1_metrics.jl`, `diag_vs_reference.jl`,
`diag_divergence.jl`, `wp2_checkerboard.jl`, `channel_bench/analyse_channel.jl`,
`test_point_spread.jl`, `test_octagonal_anisotropy.jl`, `test_planar_slope.jl`,
`test_planar_symmetry.jl`) are thin command-line wrappers over `FA`. Their
output is identical to the pre-module versions. Each keeps its own historical
projection constants (Earth radius, metres per degree, origin snapping),
passed to `FA` explicitly.

### A7 GPU against CPU on Carlisle res 18, as measured in 0.3.x (SGS timing superseded by the 0.7.0 SGS rework)

Formerly ARCHITECTURE.md §6a, "Precision and agreement" (first paragraph). The SGS timing (127 vs 281 s) was measured with the 0.3.x SGS tables and kernel; SGS changed substantially in 0.7.0 (face tables, 2-D conveyance, positivity limiter, Courant 0.5) and 0.8.0 (critical-flow limit). The standard and SWE figures are kept in ARCHITECTURE.md §6a.

**Precision and agreement.** The device path run on the
CPU in Float64 is bit-identical to `CPUThreads` for all three solvers
(`test/test_backend.jl`, in CI). On the GPU, single steps agree to round-off
(10⁻¹⁵ relative); over a run the local-inertial solvers amplify round-off
at wet/dry thresholds (depth rms 10⁻⁸–10⁻⁶ m on a rained plane over 1 h,
shrinking with time), as they do between thread counts with a different
cell order (HYDRAULICS.md §15.5). Carlisle res 18, 6 h (`--cell-order
file`): on the Cartesian 20 m mesh the GPU run matches the CPU to 3·10⁻¹¹ m
in every frame; on A5 (standard and SGS) the two agree to 10⁻⁹ m for 30 min,
then diverge locally by up to 1–2 m — exactly as a CPU run in Morton cell
order diverges from one in file order, in the same cells and at the same
times — while total storage stays within 3·10⁻⁴ (CPU reordering: 5·10⁻⁴).
At this size (30 000 cells) the GPU is slower than 16 CPU threads for
standard flow (115 vs 41 s, 50 s of it compilation) and faster for SGS
(127 vs 281 s, 0.3.x) and SWE (191 vs 583 s).

### A8 Float32 mass accounting of standard flow and SWE (0.6.0–0.25.2; superseded by Float64 limiter totals, the limiter margin and Float64 rain)

Formerly ARCHITECTURE.md §6a, "Volumes and mass totals in Float64": "Conservation in Float32 runs is
10⁻¹²–10⁻⁸ relative (Float64: 10⁻¹⁴). SGS also keeps its rain areas and gridded rain rates in Float64
(`DeviceRun`), so its Float32 runs conserve mass to Float64 round-off. The positivity limiter's outflow
totals (`pos_out`) are Float64 too, and in Float32 it multiplies its scale by 1 − 8 ε₃₂ (`_pos_margin`)".
That arrangement was SGS's alone (0.21.0). In a Float32 run of standard flow or SWE:

- rain (`--rainfall`, `--rainfall-series`, `--rainfall-grid`) fell on the solver's Float32 cell areas,
  each within 6·10⁻⁸ of its Float64 value, and gridded rates were Float32; the host's accounting
  integrates the Float64 numbers, so the balance was open by about 10⁻⁸ of the rain (2·10⁻¹² to 9·10⁻¹¹
  of the total input in `test/test_precision.jl` P3, where rain is a small part);
- standard flow's positivity limiter summed a cell's outflows in Float32 and scaled them by V/o without a
  margin, and the η filter's limiter did the same. Where every face of a cell was limited (a column of
  water on dry ground; a cell emptied in one step) the rounded scaled outflows could add up to a few 10⁻⁸
  more than the cell held, and the update's clamp at zero made up the difference: 2·10⁻⁸ of the stored
  volume in 600 s on a slope with columns of water on one cell in four (`--scheme recommended`,
  Cartesian 25 m), 3·10⁻⁹ under `--scheme v0.2`, 3·10⁻⁷ with `--eta-filter 2` (P15's cases).

`test/test_precision.jl` accepted a relative mass error of 10⁻⁶ for these two engines (the plan of record's
§7.3 bar). SWE has no limiter of this kind (its positivity is the time step's; a negative cell is clamped
and counted in `clamp_vol`), so only the rain concerned it.

---

## T. Material from TEST_CASES.md

Benchmarks, manual run instructions and results that TEST_CASES.md carried up to 0.9.3 and that later
versions, schemes or registry cases have superseded; kept with their numbers as recorded at the time.

### T1.1 Point-spread circularity benchmark run by hand (0.1.x; superseded by the `point_spread` case, 0.4.2)

Formerly TEST_CASES.md §1, "Point-spread circularity benchmark (`test/test_point_spread.jl`)". It
documents the correction study of 2026-08/09 under the 0.1.x numerics ("legacy kernel", now
`--scheme legacy`); the commands rely on those defaults and no longer reproduce the numbers below. The
current form is the registry case `point_spread` (TEST_CASES.md §1).

**Domain.** A 0.01349° × 0.01349° square (about 1.5 × 1.5 km) centred at 0°N, 0°E
(`test/square/square_domain.geojson`; its "3x3 km" label is wrong). No DEM: all cells have zero elevation.
**Purpose** (as then written): confirm that flood spreading from a point source on a flat domain is
radially symmetric — i.e., that the pentagonal grid does not introduce directional bias — and provide the
reference domain for the point-spread directional-bias correction benchmark described in
`docs/HYDRAULICS.md` §7–§8.

This is an **HDF5-output analysis tool** — it does not run the model itself.
Generate two comparison runs first, then point the script at both:

```bash
# 1. Generate the mesh once, reused for both runs (resolution 14)
julia --threads 1 --project=. FloodModel.jl \
    --meshgen test/square/square_domain.geojson --meshres 14 \
    --meshout test/square/square_mesh_res14.parquet \
    --flow-model standard --mesh-only

# 2. Baseline run (uncorrected, legacy kernel — the current default)
julia --threads auto --project=. FloodModel.jl \
    --meshload test/square/square_mesh_res14.parquet \
    --flow-model standard \
    --injection-point 0.0,0.0,50.0 \
    --gradient-correction off \
    --sim-duration 3600 --dt-max 30 \
    --output test/square/square_baseline.h5 --output-interval 45

# 3. Corrected run (WLSQ + skewness correction)
julia --threads auto --project=. FloodModel.jl \
    --meshload test/square/square_mesh_res14.parquet \
    --flow-model standard \
    --injection-point 0.0,0.0,50.0 \
    --gradient-correction on \
    --sim-duration 3600 --dt-max 30 \
    --output test/square/square_corrected.h5 --output-interval 45

# 4. Compare
julia --project=. test/test_point_spread.jl \
    --baseline  test/square/square_baseline.h5 \
    --corrected test/square/square_corrected.h5
```

(“The current default” in step 2 meant 0.1.x; since 0.2.0 the default is `--scheme recommended`.)

The script computes, from the wet-cell centres at a matched output frame: a
convex hull, Polsby–Popper circularity ($`4\pi \cdot \text{area} / \text{perimeter}^2`$, 1.0 = perfect
circle), and a directional front-radius coefficient of variation (lower =
more circular spreading). See `--help` in the script for the `--frame` and
`--list-frames` options.

**Recorded result** (resolution 16, 331 cells, matched frame): circularity
0.938 → 0.980, front-radius CV 0.137 → 0.055, comparing
`--gradient-correction off` to `on`. See `docs/HYDRAULICS.md` §7–§8 for the
full picture, including that this is one of three tested corrections and none
is the current default. (Written under 0.1.x; the gradient correction became part of the default scheme in
0.2.0.)

### T1.2 Expected results of the uncorrected configuration (0.1.x)

Formerly TEST_CASES.md §1, "Expected results, uncorrected default configuration" (the 0.1.x default):

- Water propagates outward from the injection cell in all five principal
  directions approximately equally, though with a measurable, non-zero
  directional bias (this is the phenomenon the benchmark above quantifies).
- Mass balance error (`mb_err` in logs) should be < 0.01% throughout.
- No negative volumes or NaN values.

### T1.3 Comparison with rectangular grids (2026-09, before 0.2.0)

Formerly TEST_CASES.md §1, "Comparison with rectangular grids". The numbers it cites are in LEGACY.md §T5.2.

Also present in `test/square/`: `square.bci` and `lisflood_square.par`, a LISFLOOD-FP-format configuration
of the same domain for an external rectangular-grid comparison run (not automated as part of this
repository's test suite).

This comparison now exists *inside* the repository — FloodA5 has its own
Cartesian (4-connected, rectangular) mesh backend (`mesh/CartesianGrid.jl`,
`cartesian-formulation` branch), so the same solver can be run on both grid
types and compared directly; see §5 below for the procedure and results.
(`test/square/square.bci` and `test/square/lisflood_square.par` remain
available as a LISFLOOD-FP-format starting point for the separate, still
pending comparison against LISFLOOD-FP *itself*.)

**This section previously predicted** that a four-connected rectangular grid
would produce a *diamond-shaped* flood front — the classic hop-counting
argument that diagonal paths are ~1.41× longer than cardinal ones, so the
front should reach further along the four cardinal axes than the four
diagonals. **That prediction was tested and not borne out**: the measured
anisotropy on FloodA5's own Cartesian backend is small (~3% in front radius)
and goes the *opposite* way — the diagonal directions reach slightly
*further*, not less far. The hop-counting argument models a routing/
cellular-automaton scheme; a resolved finite-volume PDE solver exchanges
flux continuously across every edge of every wet cell simultaneously, and
diagonal cells fill via many overlapping short paths, not one zig-zag
route. See §5 for the numbers, and for the further, still-open finding that
this residual anisotropy does not shrink with grid refinement.

("§5" is LEGACY.md §T5. Under the current scheme the 25 m and 12.5 m Cartesian runs of `point_spread`
give front-radius ratios at 1 cm of 1.043 and 1.015: TEST_CASES.md §1.)

### T2.1 `planar_embankment`: SGS results of 0.6.0 and 0.7.x, and where the water crosses (0.6.0–0.7.x)

Formerly TEST_CASES.md §2a. Rows of the results table and text describing SGS before the critical-flow
limit of 0.8.0 (and before the 0.7.0 conveyance rework). Values from `cases/expected/v0.6.0/` and
`cases/expected/v0.7.1/`.

| | first downstream water | upstream WSE then | WSE at 6 h | downstream at 6 h |
|---|---|---|---|---|
| *SGS, 0.7.x (no critical-flow limit)* | *842 s* | *5.25 m* | *6.07 m* | *154 700 m³* |
| *SGS, 0.6.0* | *1 082 s* | *5.23 m* | *6.22 m* | *39 000 m³* |

Until 0.6.0 SGS conveyed ≈ 3 m³/s through the notch at 1.1–1.2 m of
head and its upstream level kept rising; in 0.7.x it passed ≈ 9.8 m³/s at
≈ 1.07 m (5–6 h), more than critical flow through the notch (a 4 m
rectangle: ≈ 7.5 m³/s at that head): the local-inertial face flux had no
critical-flow limit. Since 0.8.0 SGS faces are limited to critical flow
(`--sgs-critical`, HYDRAULICS §9.2, §15.14).

**Where the water crosses** (metrics only, added with `planar_wall`, §2d; the
downstream volume alone does not separate the notch from a crossing
elsewhere). Cells by polygon: the first row of cells entirely east of the
embankment (24), cells wholly on its top, and cells straddling its east face;
"at the notch" = centre within 50 m of the notch's centre line, "away" =
polygon more than 100 m from it. SGS (0.6.0; the same holds in 0.7.0): at the first downstream water
(1 082 s) four row cells hold water, y = 213–316 m (the notch is at
248–252 m), none away from the notch; the wet stretch of the row then widens
continuously from the notch (y = 180–403 m at 2 h, 143–417 m at 6 h; the
first row cell more than 100 m away at 4 202 s, 3 of 13 at 6 h) with levels
4.8–5.0 m, below the ground at the upstream foot (5.1 m): water spreading
along the downstream toe. Of the 12 cells wholly on the embankment's top away
from the notch none ever holds water. **Nothing crosses the 40 m embankment
away from the notch**; the same in the standard run (first water in 5 row
cells at y = 190–293 m). Downstream volume by band (`v_down_notch_band_*`,
`v_down_off_notch_*`: cell centres within / beyond 50 m of the notch line) is
dominated by that spreading: SGS 7 100 / 31 800 m³ at 6 h.

(The case replaced `test_planar_embankment.jl`, which shared the `--emb-height 0` DEM,
took the upstream WSE over dry cells and used a source too small to reach the
notch.)

### T2.2 `planar_slope`: results with older schemes and source positions (0.1.x–0.3.0)

Formerly TEST_CASES.md §2b, "Historical results" (other source positions, older schemes): resolution 16,
2 h, baseline $`\lvert\text{asymmetry}\rvert`$ 0.25, 0.07 with gradient correction; res 18,
72 000 s, baseline 0.866, `--face-flux-method diamond --momentum-model cell`
~0.61 before WP0 (0.28 since); WP1's `diamond-wetdry` + vector friction +
hybrid limiter + local CFL 0.05 (HYDRAULICS §15.1); the 0.3.0 default 0.19
(§15.8). `test/test_planar_symmetry.jl` and `test/wp1_metrics.jl planar`
compute the same metrics for arbitrary output files.

The case's A5 check bound ($`\lvert\text{asym}\rvert < 0.2`$, deflection < 5°) was set against the
pre-0.2.0 level: before the October 2026 scheme work (WP1) the res-18 value was 0.87 with 14° of
deflection.

### T2.3 `sgs_strip`: SGS in 0.6.0, and what the case found in 0.5.1 (0.5.1–0.6.0; fixed in 0.7.0)

Formerly TEST_CASES.md §2c. The case was written (0.5.1) to answer whether SGS's large storage at Carlisle
(26.7 Mm³ at the Eden peak against 10.5 SWE, 8.0 LI) is how storage is measured or lost conveyance.
Rows of its results table for 0.6.0 (`cases/expected/v0.6.0/`; reach x = 1000–2000 m, last frame,
storage in m²/m):

| | 3 m³/s $`\delta`$ (m) | storage | 20 m³/s $`\delta`$ (m) | storage | $`dS/dt \div Q`$ at 20 m³/s |
|---|---|---|---|---|---|
| *SGS 20 m, 0.6.0* | *−0.001* | *5.05* | *4.75* | *106.7* | *0.75* |
| *SGS A5 res 18, 0.6.0* | *0.173 (filling)* | *17.43* | *0.783* | *49.33* | *0.91* |

**What the case found in 0.5.1** (and what 0.7.0 changed; HYDRAULICS §9):
(1) storage is measured correctly — the tables hold the terrain's volume to
0.3% (now: 0.3% Cartesian, 3% at worst on A5), and overbank SGS's water
volume equals its volume above the cell-mean bed; (2) overbank, an SGS face's
flow area stopped growing when the water rose above the cell's highest DEM
sample (edge curves on the cell's own levels; the top value above them; the
kernel averaged the two cells' A and R): at $`\delta = 0.4`$ m faces carried 39%
(channel) and 2.5% (floodplain) of their true flow area, and the 20 m tables
at most 4.9 m³/s at the bed slope — now one table per face, on the face's own
levels and continued above them (face areas within 1–2%, conveyance within
3%; the tables carry 417 m³/s); (3) in bank, the legacy donor cap ($`V/(2N)`$ per
edge and step) made a channel cell hold $`2N\,Q\,\Delta t`$ before it passed $`Q`$ — now
positivity limiting. Getting the A5 strip right also needed a time-step limit
from the faces for cells holding only a sliver of the channel (they
oscillated and held the channel up by up to 0.5 m) and the flow-path geometry
of partly wet cells (the channel zig-zags through A5 cells: 0.054 m high
without it, 0.010 m low with it).

Eight of the case's SGS checks were expected failures until 0.7.0 (frozen overbank face tables, the legacy
donor cap).

### T2.4 `planar_wall`: results up to 0.6.0, the 0.7.0 fix, and a wall on a face (0.6.0–0.7.1)

Formerly TEST_CASES.md §2d. The case was written (0.6.0) to show an SGS defect: SGS stored water with one
hypsometric curve per cell (one level pool) and conveyed it through each face with the DEM profile sampled
**on the face line**; nothing between the faces was used. A wall that crosses the inside of a cell
therefore lowered the cell's stored volume but could not hold water back: water entered over the upstream
faces, was stored at the cell's lowest ground (on a slope, the downstream side of the wall) and left
through the downstream faces at natural ground (SGS conveyance fix plan §2.3; Phase 0, item 1).
`planar_embankment` cannot show it, because water may use the notch.

Results of the scheme up to 0.6.0 (`cases/run.jl run planar_wall -P 2`):

| run | downstream at 6 h | first downstream water | level at the wall then (crest) | upstream level at 6 h |
|---|---|---|---|---|
| SGS, A5, wide | 0 | never | — (8.00) | 6.57 m |
| standard, A5, wide | 0 | never | — (8.00) | 7.06 m |
| SGS, Cartesian, wide | 0 | never | — (8.00) | 6.64 m |
| standard, Cartesian, wide | 0 | never | — (8.00) | 7.12 m |
| **SGS, A5, thin** | **124 660 m³ (58.5%)** | **722 s** | 5.18 m (8.05) | 5.27 m |
| standard, A5, thin | 180 756 m³ (84.9%) | 2 642 s | 5.44 m (8.05) | 5.61 m |
| **SGS, Cartesian, thin** | **136 972 m³ (64.3%)** | **962 s** | 5.10 m (8.05) | 5.15 m |
| standard, Cartesian, thin | 175 467 m³ (82.4%) | 3 842 s | 5.68 m (8.05) | 5.72 m |

- **SGS passes the thin wall as soon as the water reaches it**, 2.9 m below
  the crest and ≈ 0.1 m above the ground at its foot (5.06 m), on both meshes.
  It crosses wherever the water touches the wall, not at particular cells: at
  the first output with water downstream, 10 row cells hold water on A5
  (y = 324–531 m; 13 foot cells hold water, y = 213–507 m — the plume has
  drifted north on A5) and 7 on the Cartesian grid (y = 180–320 m; 9 foot
  cells, y = 160–340 m, symmetric about the source row); within an hour 93%
  (A5) and 100% (Cartesian) of the row holds water. The upstream level never
  rises above 5.3 m: the wall is not there.
- **The wide wall holds on both meshes and both models**: every route across
  it passes a face that lies on the wall. (SGS reaches only 6.6 m at the wall
  against 7.1 m in standard flow, because its conveyance defects, §2c, keep
  water near the source: 5–8 m deep at x < 200 m. The wall is therefore
  tested by SGS only up to that level.)
- **Standard flow overtops the thin wall early**, at the level of the ridge
  that the wall makes in the cell-mean beds (the lowest cell-mean route:
  5.36 m on A5, 5.63 m Cartesian, against a crest of 8.05 m). That is the
  known limit of cell-mean beds, not the SGS defect; the check for these two
  runs says so (no water downstream until the upstream level reaches that
  ridge).

**0.7.0: SGS holds both walls.** With connectivity (HYDRAULICS §9.3) a
point of a face conveys only from the level at which it is connected, below
the water, to the main basins of both cells, so the faces behind the wall are
closed up to its crest. No water passes either wall in any SGS run; the pond
rises to 7.07 m (A5) and 7.14 m (Cartesian) against the 4 m wall and 7.08 /
7.15 m against the 40 m wall (level pool 7.12 / 7.16 m, crests 8.05 / 8.00 m).
The wall may be moved by up to one cell (the faces that close are those of
the cells it crosses). 0.8.0 (DEM at pixel centres): the same, 7.06 / 7.14 m
and 7.08 / 7.15 m; the thin wall's cell-mean ridge is 5.39 m on A5 (was 5.36)
and 5.64 m Cartesian (5.63), and standard flow on A5 crosses it at 2 882 s
with the water at 5.48 m. The two SGS thin-wall checks were expected failures until 0.7.0.

**A wall on a face is a different test.** In a trial with the thin wall at
x = 998–1002 m the Cartesian face at x = 1001.1 m lay on it, and the
Cartesian SGS run held the water until the upstream level reached 6.31 m
(16 442 s; 15 000 m³ downstream at 6 h), then passed it along the whole wall
at once. 6.31 m is the lowest elevation of that face's profile as sampled
up to 0.7.1: the DEM was sampled with pixel values placed at pixel corners
rather than centres (`_affine_to_pixel` returns corner-based coordinates and
`_bilinear` treated them as centre-based), so the profile was taken half a
pixel (1 m) east of the face, on the ramp that interpolation makes of the
wall's east side (8.0 → 4.99 m over one pixel). Sampled at the face itself
it is 7.82 m. The half-pixel registration applied to every DEM sample (SGS
tables, face profiles and cell-mean elevations); fixed in 0.8.0, with every
case rerun.

### T3.1 Carlisle run by hand: the 5-day event (0.1.x; superseded by the registry cases, 0.4.2)

Formerly TEST_CASES.md §3, "Simulation setup". These commands were written for the 0.1.x defaults (the
`--scheme legacy` numerics; SGS default flow model until 0.5.0) and were the basis of the early Carlisle
results; the registry cases (`carlisle`, `carlisle_peak`, `carlisle_peak_fine`, `mesh_families_carlisle`)
replace them.

**Resolution 18, standard solver:**

```bash
# Generate mesh (run once)
julia --threads 1 --project=. FloodModel.jl \
    --meshgen test/carlisle/Carlisle_domain.geojson --meshres 18 \
    --dem test/carlisle/Carlisle_LiDAR_5m_mean.tif \
    --meshout test/carlisle/carlisle_mesh18_standard.parquet \
    --flow-model standard --mesh-only

# Simulate 5-day event
julia --threads auto --project=. FloodModel.jl \
    --meshload test/carlisle/carlisle_mesh18_standard.parquet \
    --flow-model standard \
    --inflow-bci test/carlisle/carlisle_wgs84.bci \
    --manning-n 0.03 \
    --sim-duration 432000 --dt-max 10 \
    --output test/carlisle/carlisle_standard_res18.h5 \
    --output-interval 3600
```

**Resolution 18, SGS solver:**

```bash
# Generate SGS mesh (run once — slower than standard due to SGS pre-processing)
julia --threads 1 --project=. FloodModel.jl \
    --meshgen test/carlisle/Carlisle_domain.geojson --meshres 18 \
    --dem test/carlisle/Carlisle_LiDAR_5m_mean.tif \
    --meshout test/carlisle/carlisle_mesh18_sgs.parquet \
    --flow-model sgs --mesh-only

# Simulate 5-day event
julia --threads auto --project=. FloodModel.jl \
    --meshload test/carlisle/carlisle_mesh18_sgs.parquet \
    --flow-model sgs \
    --inflow-bci test/carlisle/carlisle_wgs84.bci \
    --manning-n 0.03 \
    --sim-duration 432000 --dt-max 10 \
    --output test/carlisle/carlisle_sgs_res18.h5 \
    --output-interval 3600
```

Using projected BCI coordinates with `--bc-epsg`:

```bash
    --inflow-bci test/carlisle/carlisle.bci --bc-epsg 27700
```

(The section's description of the boundary file said "peak flows at approximately hour 36"; in
`carlisle_wgs84.bdy` the Eden peaks at 1 273 m³/s at 55.5 h, the Caldew at 38.5 h and the Petteril at 44 h.)

### T3.2 Carlisle at resolution 20 (FOSS4G 2026 paper; 0.1.x)

Formerly TEST_CASES.md §3, "Resolution 20".

The FOSS4G 2026 paper also includes a resolution 20 (~31 m² cells) standard
solver run for comparison. Mesh generation at this resolution takes several
minutes and produces ~100,000+ cells:

```bash
julia --threads 1 --project=. FloodModel.jl \
    --meshgen test/carlisle/Carlisle_domain.geojson --meshres 20 \
    --dem test/carlisle/Carlisle_LiDAR_5m_mean.tif \
    --meshout test/carlisle/carlisle_mesh20_standard.parquet \
    --flow-model standard --mesh-only
```

### T3.3 Carlisle expected results and performance notes (0.1.x)

Formerly TEST_CASES.md §3, "Expected results" and "Performance notes", written for the manual 5-day runs of
LEGACY.md §T3.1.

**Expected results:**

- Inundation of low-lying areas between the three rivers during and after peak flow.
- Water leaves the domain through the open (western) boundary; `vol_removed` grows
  monotonically after inundation onset.
- Mass balance error (`mb_err`) < 0.1% throughout.
- SGS run shows earlier and more extensive inundation compared to the standard solver
  due to sub-cell channel routing, particularly in the narrow inter-levee channels.

**Performance notes:**

| Configuration | Approx. run time (reference hardware) |
|---|---|
| Res 18 standard, 5 days | ~10–15 min |
| Res 18 SGS, 5 days | ~20–30 min |
| Res 20 standard, 5 days | ~60–90 min |

Times are approximate and depend heavily on CPU core count and clock speed. Use
`julia --threads auto` to exploit all available cores. GPU acceleration does not
currently affect simulation speed (only SGS pre-processing).

(GPU backends for every flow model arrived later: `--backend gpu`, see USER_GUIDE.md.)

### T3.4 Carlisle registry values before 0.8.0, and SGS before 0.8.0 (0.4.1–0.7.1)

Formerly TEST_CASES.md §3 (registry cases `carlisle` and `carlisle_peak`). Full records:
`cases/expected/v0.6.0/`, `cases/expected/v0.7.1/`.

`carlisle` (6 h, test rain): the A5 values moved in 0.8.0 with the DEM sampled at pixel centres
(0.4.1–0.7.1: A5 SWE 2.690 Mm³ and 6 688 s, local-inertial 3.369, SGS 1.755); the Cartesian
mesh takes the raster's pixels and its runs are bit-identical. (HYDRAULICS §15.11's 3.363 and 2.297 Mm³
are the log's last step line, ~100 s before 6 h.) SGS until 0.6.0: 4.300 Mm³, arrival 7 717 s —
conveyance held back.

`carlisle_peak` (49.5 / 52.5 / 55.5 h), earlier SGS rows of its results table:

| run | storage at 55.5 h (Mm³) | ÷ SWE | rms $`\Delta h`$ | CSI | bias |
|---|---|---|---|---|---|
| *A5 SGS (0.7.x)* | *5.94* | *0.52 / 0.55 / 0.57* | *0.97–0.99 m* | *0.61–0.67* | *0.63–0.69* |
| *A5 SGS (0.6.0)* | *26.67* | | | | |

(0.4.4–0.7.1, before the DEM registration fix: A5 SWE 10.51 Mm³, A5
local-inertial 8.01, 0.74–0.76; the Cartesian runs are bit-identical.)

Until 0.6.0 SGS held the Eden back by metres (26.7 Mm³; the conveyance defects of TEST_CASES.md §2c). The
SGS bar was checked in `carlisle_peak` against the 22 m SWE run until 0.7.1 (an expected failure); since
0.8.0 it is checked against the 5 m SWE benchmark in `carlisle_peak_fine` (decided 2026-11-23).

### T4 Synthetic DEM SGS validation (2026-06, before 0.1.0; superseded by §2a and §2d)

Formerly TEST_CASES.md §4. Written for the SGS of mid-2026 (minimum edge elevation as the sill, the R-A
flux kernel), before versioning; the registry cases `planar_embankment` (TEST_CASES.md §2a) and
`planar_wall` (§2d) test the same behaviour under the current scheme. The script still exists
(`test/synthetic_dem/`) but is not in CI and its numbers have not been reproduced since.

**Location:** `test/synthetic_dem/`  
**Purpose:** Verify that the SGS solver correctly detects and routes water through
a sub-cell topographic feature (a notch in an embankment) that is invisible to the
standard solver. This is the core scientific validation of the SGS approach.

**Domain.** A synthetic 4 km × 2 km domain with:
- A parabolic bowl upstream basin
- A Gaussian embankment ridge (crest ~1.5 m, $`\sigma = 300`$ m)
- A notch in the embankment centred at mid-domain (width 300 m, sill 0.705 m)
- 88 A5 cells at resolution 14 (~12.6 ha each)

The notch is deliberately narrower than a resolution-14 cell diameter (~355 m),
making it invisible to the standard solver (which uses mean cell elevation) but
detectable by the SGS solver (which pre-computes the minimum elevation along each
shared cell boundary).

**Running the validation:**

```bash
julia --threads 1 --project=. test/synthetic_dem/test_sgs_synthetic.jl
```

**Tests:**

| Test | Description | Pass criterion |
|---|---|---|
| T0 | Mesh sanity | Both meshes load with cells on both sides of the embankment |
| T1 | No downstream flow before notch sill | 30 min at 50 mm/hr leaves downstream cells dry |
| T2 | Downstream flow after sill exceeded | Sustained injection drives flow through notch |
| T3 | SGS routes more water than standard | SGS downstream volume > standard at same injection history |
| T4 | Mass balance | < 0.01% error for both solvers over 600 steps |

**Key result.** At 5,700 injection steps (identical injection history), the SGS solver routed
approximately 900,000 m³ downstream versus 160,000 m³ for the standard solver —
roughly 5× more. The standard solver's mean cell elevation across the embankment
face is above the notch sill, requiring upstream WSE to reach ~1.1 m before flow.
The SGS solver detects the sub-cell channel and routes water at WSE ~0.71 m (just
above the 0.705 m notch sill).

With the R-A (Manning hydraulic radius) SGS flux kernel, the ratio increases further
to approximately 14× at the same step count, reflecting the improved friction
representation for concentrated channel flow.

The synthetic DEM can be regenerated:

```bash
python test/synthetic_dem/generate_synthetic_dem.py
```

Parameters are stored in `test/synthetic_dem/synthetic_dem_params.json`.

### T5 Cartesian backend validation: purpose (2026-09, before 0.2.0)

Formerly TEST_CASES.md §5, "Cartesian Backend Validation (`cartesian-formulation` branch)". The Cartesian
backend was released in 0.2.0; these checks ran with the 0.1.x numerics (`--momentum-model edge`,
Q-centring), and the anisotropy question they left open (§T5.2) belongs to that scheme. Under the current
scheme Cartesian grids are part of `point_spread`, `planar_slope` and every other case (TEST_CASES.md).

**Purpose:** validate the new Cartesian mesh backend (`mesh/CartesianGrid.jl`)
and — using it as a provably-orthogonal reference grid — investigate whether
the solver's flux/momentum code carries a directional bias that is
independent of grid geometry. Full account, including every bug found along
the way: the project's internal development history (available on request).

### T5.1 Cartesian mesh correctness, `test/audit_cartesian_geometry.jl` (2026-09)

Formerly TEST_CASES.md §5a.

Checks adjacency (per-cell neighbour count, symmetry, and geometric
correctness of every adjacency pair) directly from `mesh.adjacency`, and
edge-geometry orthogonality (`cos_theta`, `skew_x`, `skew_y`) via the real
production `_build_edge_list`. No simulation.

```powershell
julia --project=. test\audit_cartesian_geometry.jl <mesh.parquet>
```

**Result (run, confirmed):** PASS at both 16 cells and 12,800 cells —
`cos_theta` exactly `1.0`, `skew` exactly `0.0` on every edge, zero
adjacency errors, valence distribution (2/3/4 at corners/edges/interior)
exactly as predicted for a rectangular grid.

### T5.2 Flat-terrain point spread, cardinal against diagonal isotropy (2026-09, 0.1.x numerics)

Formerly TEST_CASES.md §5b. (The registry case `point_spread_smoke` still names "TEST_CASES.md §5b" as its
documentation; its current description is TEST_CASES.md §1.)

Uses `test/square/square_domain.geojson` (a genuinely square 3×3 km AOI
centred on 0°N, 0°E, chosen specifically to remove any domain-shape
confound), no DEM (flat), centred point injection, closed boundaries.
(The square is about 1.5 × 1.5 km; its "3x3 km" label is wrong.)

```powershell
# Generate mesh (no DEM)
julia --project=. FloodModel.jl `
    --meshgen-cartesian test\square\square_domain.geojson --dx 25 `
    --meshout test\square\square_cartesian_dx25_flat.parquet --mesh-only

# Run (7200 s at a 60 s output interval gives frame 121 = t 7200 s)
julia --project=. --threads auto FloodModel.jl `
    --meshload test\square\square_cartesian_dx25_flat.parquet `
    --flow-model standard --injection-point 0.0,0.0,10.0 --closed-boundaries `
    --sim-duration 7200 --dt-max 2 `
    --output test\square\square_cartesian_dx25_flat_run.h5 --output-interval 60

# Analyse (sectors centred ON the 8 compass bearings, unlike test_point_spread.jl)
julia --project=. test\test_octagonal_anisotropy.jl `
    --input test\square\square_cartesian_dx25_flat_run.h5 `
    --frame 121 --source-lon 0.0 --source-lat 0.0
```

**Result (run, confirmed), default `--momentum-model edge`:**

| $`\Delta x`$ | $`n_{\text{wet}}`$ ($`t = 7200`$ s) | Cardinal/diagonal front-radius ratio | Deviation from 1.0 |
|---|---|---|---|
| 25 m | 2,557 | 0.9728 | 0.0272 |
| 12.5 m | 9,513 | 0.9662 | 0.0338 |

A ratio below 1.0 means *diagonal* directions reach further. **The deviation
grew by ~24% when the grid spacing was halved** — ordinary discretisation
truncation error would be expected to *shrink* by roughly 4×. This rules out
truncation error and matches the diagnostic signature A5's own bias showed
in the project's internal Phase A diagnostics. Leading hypothesis (untested
at time of writing): the per-edge momentum representation — see
`HYDRAULICS.md` §14 for the mechanism and the exact next test
(`--momentum-model cell` on the same mesh).

### T5.3 Sloped-DEM planar symmetry on a Cartesian grid (2026-09, 0.1.x numerics)

Formerly TEST_CASES.md §5c ("re-using §2b's fixture").

The `planar_slope` case (§2b) includes this run: with the 0.3.0 default its
asymmetry is ~10⁻⁵ (about the source cell). Historically: the same
`test/planar_embankment/` fixture as §2b, with a Cartesian mesh
(`--meshgen-cartesian ... --dx 25 --dem ...`) in place of the A5 mesh.
On this exactly-orthogonal grid `--gradient-correction on` and `off` are
mathematically identical (the correction term is zero), so
`test_planar_symmetry.jl`'s baseline-vs-corrected comparison is not a real
before/after here — pass the same output file as both, and read the
reported $`\lvert\text{asymmetry}\rvert`$ itself. Use `--sweep` rather than a single `--frame`
to see its trajectory over the run.

**Result (run, confirmed):** $`\lvert\text{asymmetry}\rvert`$ decreased smoothly from 0.2356
($`t = 6{,}002`$ s) to 0.0575 ($`t = 72{,}000`$ s); baseline and "corrected" were bit-for-bit
identical at every sampled frame (36,000 steps — a clean confirmation that
the correction term really is exactly inert on an orthogonal grid).

### T5.4 Boundary-proximity check, `test/check_boundary_proximity.jl` (2026-09)

Formerly TEST_CASES.md §5d.

Reports, per frame, how close the wetted region's edge is to each of the
four domain boundaries (N/S/E/W separately), to rule closed-wall effects
in or out as a contaminant of any asymmetry measurement.

```powershell
julia --project=. test\check_boundary_proximity.jl --input <run.h5> --sweep 20
```

**Result (run, confirmed) for §5c's run:** the northern and southern
boundary distances shrank from ~975–1000 m to ~500–525 m over 20 simulated
hours but never approached zero — the front never got close to either wall,
ruling out boundary contamination for that test. (The west distance stays
pinned near 150 m for the whole run — the source sits near that edge and
water flows east — which is expected, not a finding.)

### T6 Mesh families: the generators as first documented (0.2.0–0.8.1)

Formerly TEST_CASES.md §6, "Mesh Families (WP3, 2026-10)". The families, their generators and the mesh
contract are now documented in MESHES.md; the benchmarks on them are TEST_CASES.md §8.

The "arbitrary polygon" claim needs more than A5 and Cartesian meshes
(`FloodA5_Review_and_ForwardPlan_2026-10.md` §6.1). `mesh/mesh_families.py`
writes FloodA5 GeoParquet meshes that load with `--meshload`:

```bash
python mesh/mesh_families.py hex     --aoi test/square/square_domain.geojson --dx 25 --out hex25.parquet
python mesh/mesh_families.py rotcart --aoi test/square/square_domain.geojson --dx 25 --angle 30 --out rot25.parquet
python mesh/mesh_families.py voronoi --aoi test/square/square_domain.geojson --dx 25 --jitter 0.3 --lloyd 5 --out cvt25.parquet
python mesh/mesh_families.py voronoi --aoi test/square/square_domain.geojson --dx 25 --jitter 0.45 --centre centroid --out vor25.parquet
python mesh/mesh_families.py import  --input any_polygons.gpkg --out imported.parquet
```

| Family | Valence | Faces orthogonal to centre line? |
|---|---|---|
| `hex` | 6 | yes |
| `rotcart` | 4 | yes (a non-axis-aligned orthogonal grid) |
| `voronoi` (generator centres) | mixed, mostly 5–7 | yes (Voronoi property) |
| `voronoi --centre centroid` | mixed | no — a general non-orthogonal polygon mesh |
| `import` | any | depends on the input |

Generic meshes use the ID scheme `polygon` (row-index IDs). Adjacency is built
from shared polygon edges, so meshes with hanging nodes are not supported.
SGS works on them (tables per neighbour slot, `test/test_sgs_general.jl`);
from the command line, `--meshload mesh.parquet --dem dem.tif --flow-model sgs
--meshout mesh_sgs.parquet --mesh-only` builds the tables (0.8.1). The
discrete global grids (H3, IGEO7, ISEA3H, HEALPix, rHEALPix) are in
`docs/MESHES.md`; §8 runs the benchmarks on all the families.

A Cartesian grid aligned with a raster in its own projected CRS (for
LISFLOOD-FP comparisons) comes from `--meshgen-cartesian dem.tif` (or `.asc`),
which also takes the bed elevation from the raster.

Tier 0 on every family is `test/test_mesh_families.jl` (in CI).

### T8.1 `mesh_families_carlisle`: the SGS checkerboard before 0.9.0 (0.8.1–0.8.16)

Formerly TEST_CASES.md §8. Full record: `cases/expected/v0.8.16/mesh_families_carlisle_metrics.toml`.

Fraction of fully wet cells that are local water-level extrema at 55.5 h for SGS, before the
source-order fix of 0.9.0 (`FA.noise_metrics`; a checkerboard):

| Mesh | SGS extrema, 0.8.x | Mesh | SGS extrema, 0.8.x |
|---|---|---|---|
| cart (22.2 m) | 0.41 | a5 (22.2 m) | 0.009 |
| rotcart (22.2 m) | 0.42 | h3 (16.4 m) | 0.18 |
| hex (22.2 m) | 0.08 | igeo7 (22.9 m) | 0.17 |
| voronoi (22.2 m) | 0.14 | isea3h (23.2 m) | 0.006 |
| voronoi_jit (22.2 m) | 0.008 | healpix (24.8 m) | 0.23 |
| | | rhealpix (17.3 m) | 0.36 |

Until 0.9.0 SGS checkerboarded on most meshes, the Cartesian
grid included (36–42% of the wet cells on rHEALPix and
the plain and rotated Cartesian grids, with the stored volume oscillating
on the rising limb and maximum depths of 11 m): the sources were added
before the face fluxes were computed, so the Eden's inflow cell, lifted
≈ 2.4 m a step, and the adaptive $`\Delta t`$ drove each other (HYDRAULICS §15.15).
The noise had raised the levels on the Cartesian grids (storage 1.06 and
0.96 then). The case's SGS smoothness check was an expected failure until 0.9.0.

---

## D. Material from DATA_FORMATS.md

Superseded file layouts and protocol versions, moved out of `DATA_FORMATS.md` so that it describes only the formats of the current version (0.9.3).

### D1 SGS table layouts 1–3 (≤ 0.7.1; refused since 0.8.0)

Formerly `DATA_FORMATS.md` §1 ("SGS array columns" and the `sgs_layout` row).

The `sgs_layout` scalar column records the layout of a mesh's SGS tables.
FloodA5 ≥ 0.8.0 runs only layout 4 (`FloodModel.jl`, `initialise_flow_model`:
"This mesh's SGS tables are layout N; FloodA5 ≥ 0.8.0 needs layout 4 …");
older tables have to be rebuilt (`--meshgen … --flow-model sgs --mesh-only`,
or `build_sgs_tables!`). Results of older tables are kept under the tags
v0.6.0 / v0.7.1 and in `cases/expected/v0.6.0/` and `v0.7.1/`.

- **No `sgs_layout` column (read as layout 1; ≤ 0.1.0).** Edge curves and
  sills stored in pya5 `grid_disk` order, which does not match the
  neighbour list for most cells (each slot held the wrong neighbour's sill
  and R-A curve). Refused since the fix in 0.2.0.
- **Layout 2 (0.2.0 – 0.6.0).** The face geometry was two per-cell columns,
  `sgs_edge_area_curve` and `sgs_edge_perim_curve`, on the cell's own
  levels (curves that stopped at the cell's highest DEM sample); they are
  no longer written or read. `A5Grid.sgs_table` refuses a mesh without
  `sgs_face_A` ("older than layout 3 (no face tables)").
- **Layout 3 (0.7.0 – 0.7.1).** One face table per face (flow area, wetted
  width, conveyance integral on the face's own levels) — the columns of
  layout 4 without `sgs_face_C` — built from a DEM sampled half a pixel
  east and south of the intended positions (see §D2).
- **Layout 4 (0.8.0 –).** DEM sampled at pixel centres, and the critical
  integral `sgs_face_C` (`--sgs-critical`). 0.9.2 added the `sgs_sampling`
  scalar (pixel tables) without changing the layout number: meshes without
  the column were built with bilinear sampling.

### D2 Cell elevations sampled half a pixel off (≤ 0.7.1)

Formerly `DATA_FORMATS.md` §1 (the `dem_registration` row).

Before 0.8.0 the DEM was sampled half a pixel east and south of the
intended positions (`mesh/A5Grid.jl` `_bilinear`). Since 0.8.0 the
elevations are sampled at the DEM's pixel centres (GDAL pixel-is-area), and
the mesh records this with the column `dem_registration` = 1 (raster-aligned
Cartesian meshes set it too: their elevations are the raster's own
pixels). A mesh loaded with `--meshload` that has elevations but no
`dem_registration` column was sampled before 0.8.0; FloodA5 prints a
warning (`FloodModel.jl`). Every test case was re-recorded in 0.8.0; the
previous expected values are in `cases/expected/v0.7.1/`.

### D3 A5 cell-ID schemes and mesh migration (0.2.0)

Formerly `DATA_FORMATS.md` §1, "Cell-ID scheme metadata (WP-M1)".

The Parquet schema metadata carries a `flooda5` key with a JSON object, e.g.
`{"a5_id_scheme": "a5-v1", "pya5_version": "1.0.0"}` (plus `migrated_from` /
`migrated_by` after `mesh/migrate_mesh_ids.py`). `a5_id_scheme` is `a5-v0`
(pya5 0.x cell IDs) or `a5-v1` (pya5 1.x) for A5 meshes. The key was
introduced with pya5 1.x support (0.2.0, work package WP-M1). Files without
the key were written before that by pya5 0.7.x (or by other software): they
are taken as `cartesian` if every cell has resolution 0, else `a5-v0`, with
a warning. The same cell has different IDs in the two A5 schemes, so
FloodA5 refuses to load a mesh of the other scheme
(`A5Grid.check_id_scheme`; `FLOODA5_ALLOW_ID_SCHEME_MISMATCH=1` downgrades
the error to a warning) — see `A5_QUIRKS.md` §11. Migrate an `a5-v0` mesh
with `python mesh/migrate_mesh_ids.py <in.parquet> <out.parquet>` (needs
pya5 ≥ 1.0) or `julia setup.jl --migrate-meshes`.

### D4 HDF5 output format 1 (≤ 0.3.x; superseded by format 2 in 0.4.0)

Formerly `DATA_FORMATS.md` §2, "Format 1 (FloodA5 ≤ 0.3.x)" and the
comparison under "`/results` — time series".

`/mesh` with `cell_ids`, `elevations`, `center_lons`, `center_lats` (and
static variables); one group per output time, `/frames/000001/`, …, each
holding `t` and the per-cell variables (`water_depth`, `volume`,
`saturation`, `velocity`, `vel_u`, `vel_v`) as `(n_cells,)` datasets
(`flux_Q` only in frames where it was non-zero). No run record, geometry or
summary. `io/FloodA5Output.jl` reads it (`FO.read_frame` and the other
readers; `cell_polygons`, `cell_area`, `cell_neighbours` and `--rerun`
need format 2); re-run such runs with ≥ 0.4.0 to get a format-2 file. The
viewers and `FA.load_run` take the mesh of a format-1 file from its
GeoParquet file (`--mesh FILE.parquet`).

Format 2 against format 1 on existing runs (`test/bench_output_format.jl`,
0.4.0): time series 2–30× and whole-variable reads 3–6× faster; files
within 3% of the size, or several times smaller with many frames; writing
4–11% slower (tens of ms per frame).

### D5 Superseded details of output values (0.2.0, 0.4.2)

Formerly `DATA_FORMATS.md` §2 (`/results` and `/summary`).

- **Cell velocity before 0.2.0.** `velocity`, `vel_u` and `vel_v` were not
  in m/s: the scatter used degree-space directions with no $`\cos(\text{lat})`$ factor
  and had units of s⁻¹. Since 0.2.0 they are the depth-averaged velocity in
  m/s from the WLSQ cell-vector reconstruction of the face discharges
  (CHANGELOG 0.2.0).
- **Volume attributes before 0.4.2.** The `/summary` volume attributes
  (`vol_added_m3`, `vol_removed_m3`, `vol_domain_m3`) and the mass-balance
  error were written as 0.

### D6 Web viewer protocol version 1 (≤ 0.8.2; replaced by version 2 in 0.8.3)

Formerly `DATA_FORMATS.md` §6–§7 as of 0.8.2 ("CesiumJS Binary Wire
Protocol", "Cesium Viewer Configuration"). Version 2 (0.8.3) replaced the
GeoJSON mesh with a binary one, moved the API under `/api/`, and added the
Giro3D viewer (0.8.4); none of the version-1 endpoints exist any more.

The visualisation server served the CesiumJS viewer via HTTP and WebSocket.
The key design principle was **one variable fetched at a time** — only the
actively displayed variable crossed the wire.

| Endpoint | Response | Description |
|---|---|---|
| `GET /viz/{file}` | `text/html` / JSON | Static files: `index.html`, `config.json` |
| `GET /mesh` | JSON | GeoJSON FeatureCollection + `cell_order` array |
| `GET /frames/count` | JSON | `{count: N, vars: [...]}` |
| `GET /frames/{idx}` | JSON | `{t: 123.0, vars: [...]}` — metadata only |
| `GET /frames/{idx}/{varname}` | `application/octet-stream` | Raw Float32 LE array, $`n_{\text{cells}} \times 4`$ bytes |
| `GET /status` | JSON | Server diagnostics |

`GET /frames/{idx}/{varname}` returned little-endian `float32`, exactly
$`n_{\text{cells}} \times 4`$ bytes, ordered as the `cell_order` array from `/mesh`.

The WebSocket endpoint (`WS /live`) pushed notifications:

| `type` field | Payload | Sent when |
|---|---|---|
| `"mesh"` | `{type, data: GeoJSON, cell_order: [...]}` | On connect |
| `"framecount"` | `{type, count: N, vars: [...]}` | On connect (after mesh) |
| `"newframe"` | `{type, idx: N, t: 123.0, vars: [...]}` | Each new frame |
| `"simcomplete"` | `{type, frames: N}` | Simulation end |

Configuration was `visualisation/cesium/config.json` (template
`config.example.json`): `cesium_ion_token` (default `""`; falls back to OSM
if absent), `home_lon`, `home_lat` (0.0), `home_alt` (25000 m),
`default_basemap` (`"google3d"` / `"osm"` / `"none"`).

---

## V. Material from GLOBE_VIEWERS.md

Problems found while the two globe viewers were built (0.8.3–0.8.4) that have since been fixed, moved out of `GLOBE_VIEWERS.md` so that it lists only what still shapes the choice between the engines.

### V1 Viewer problems since fixed (0.8.3–0.8.16)

Formerly `GLOBE_VIEWERS.md`, "Problems found while building them" and the
"Differences" table (as written for 0.8.4, 2026-11-25).

- **CesiumJS: Bing imagery loaded unseen (≤ 0.8.2).** The pre-0.8.3 viewer
  passed the removed `imageryProvider` option, so CesiumJS loaded Bing
  imagery unseen (against Cesium ion's terms with Google tiles). The 0.8.3
  viewer creates the viewer with `baseLayer: false`
  (`visualisation/cesium/js/engine.js`).
- **Both engines: the first request after building a large mesh was
  aborted (0.8.3–0.8.15; fixed in 0.8.16).** As written for 0.8.4: "the
  first request after the page was busy for seconds building a large mesh
  is sometimes aborted by the browser (on a reused keep-alive connection to
  the HTTP.jl server); the viewers retry network errors with back-off. The
  root cause is not yet known." Found in 0.8.16 (CHANGELOG): the request
  was made at the end of the long task that builds the surfaces (5 s for the
  582 000-cell 5 m Carlisle mesh) and was cancelled (net::ERR_ABORTED)
  before it was sent — no connection was used, and the server keeps idle
  connections. The viewer now yields a frame after building the surfaces;
  in three runs per engine on that mesh no request failed (before: every
  Giro3D run). The retries stay for other transient failures.
- **Giro3D: no Google Maps logo (0.8.4–0.8.15).** With the Google
  Photorealistic 3D Tiles the Giro3D viewer showed the words "Google Maps"
  and the data providers ("the logo is a to-do"). Since 0.8.16 it shows the
  official outlined Google Maps logo from Google's attribution assets
  (`visualisation/viewer-common/img/`, unmodified, with a README on its
  source and use), 18 px high with the specified clear space, as the Map
  Tiles API policies ask, with the data providers beside it.

---

## R. Material from README.md

Text that the README carried up to 0.9.3 and that now lives here: the rationale for the 0.3.0 defaults as first
written, warnings about results from earlier versions, the roadmap's lists of completed work, an A5 resolution
guide and the earlier lists of individual test commands.

### R1 Why the 0.3.0 defaults (README "Solvers", 0.3.0–0.9.3)

Formerly README.md, section "Solvers". The current account of the defaults is HYDRAULICS.md; the evidence is
LEGACY.md §H15.1–H15.11.

The defaults under `--scheme recommended`, as tabulated in the README up to 0.9.3:

| Option | `standard` | `sgs` | `standard`, `--scheme v0.2` | `--scheme legacy` |
|---|---|---|---|---|
| Face gradient | diamond, two-point next to dry cells (`--gradient-correction on --face-flux-method diamond-wetdry`) | two-point | as default | two-point |
| Friction | vector, $`\lvert q \rvert`$ (`--friction-model vector`) | vector | vector | face-normal only |
| Wet/dry limiter | positivity, one scale per donor cell, also at open boundaries (`--limiter positivity --boundary-limiter positivity`) | positivity (0.7.0) | hybrid | per-edge |
| Timestep | per-cell CFL (`--cfl-mode local`) | per-cell CFL | per-cell CFL | smallest cell, 99th-percentile depth |
| Momentum smoothing | none (`--q-centre-theta 1`) | none | consistent Q-centring, $`\theta = 0.9`$ | Q-centring $`\theta = 0.9`$ as originally written |
| Damping | free-surface filter at a rate that does not depend on $`\Delta t`$ (`--eta-filter 0.05`) | none | none | none |
| Open boundaries | free outflow at normal depth: the bed slope from the inward neighbour (`--open-boundary normal`) | normal depth, the valley floor's slope; DEM profile of the side | as before 0.3.0 | as before 0.3.0 |

Why these:
- **Directional bias** has two causes: the face-normal gradient on
  non-orthogonal faces, and the Bates/LISFLOOD-FP friction term, which uses
  only the face-normal discharge (this one also biases Cartesian grids, and
  refinement cannot remove it). Fixing both cuts the planar-slope N/S
  asymmetry on A5 from 0.87 to about 0.05, decreasing with refinement.
- **Q-centring as originally written is wrong on A5:** about two thirds of
  the "collinear" partner faces it averages were added with the wrong sign,
  so it acted as an artificial, timestep-dependent resistance. On the
  Carlisle test about twice as much water stayed in the domain as on a
  Cartesian grid. The consistent form maps each partner face onto the
  edge's own direction; on Cartesian grids it is exactly LISFLOOD-FP's
  Q-centring.
- **Open boundaries were fixed in 0.3.0.** The zero-gradient boundary took
  its water-level slope from the wrong neighbour (the most outward one,
  running along the edge), so outlets held water back or, on narrow
  domains, leaked sideways. They are now free outflows at normal depth: the
  ghost cell continues the bed slope from the inward neighbour. On a rained
  plane the depth profile now matches the analytic one up to the outlet
  edge, on A5 and Cartesian meshes.
- **Q-centring is replaced in 0.3.0** because even in its consistent form it
  damps as a resistance that grows with $`\Delta t`$: results changed with the Courant
  number and did not converge with resolution, and against the full
  shallow-water reference it held 60–80% too much water on the Carlisle
  test. The free-surface filter removes the grid-scale surface noise at a
  rate set in physical units, so results converge with $`\Delta t`$ and with
  resolution; on Cartesian grids the standard solver then stays within
  4% of the reference's storage at 10–40 m (`docs/HYDRAULICS.md`
  §15.8–15.11). `--momentum-damping` (off by default) additionally removes
  circulating velocity noise, at the cost of 6–10% more storage.

The README also described the local-inertial engines as using "the Bates et al. (2010) formulation with a Froude
limiter ($`\mathrm{Fr} \le 0.8`$), a wave-speed CFL timestep (`--courant`, default 0.7) and a momentum state that matches the flux
actually transferred".

### R2 Results from earlier versions (README warning, 0.3.0–0.9.3)

Formerly README.md, section "Solvers".

> **Results from before October 2026 are affected** by that Q-centring defect
> (A5, both solvers) and, for SGS, by a table bug that attached edge sills and
> R–A curves to the wrong neighbour for most cells. **SGS results before 0.7.0**
> are affected by its frozen overbank conveyance (`docs/HYDRAULICS.md` §15.13);
> SGS meshes built before 0.8.0 are refused until rebuilt. **Until 0.7.1 every
> DEM sample was taken half a pixel east and south of its point** (A5 meshes
> and Cartesian meshes from `--meshgen`; raster-aligned Cartesian meshes were
> not affected; `docs/HYDRAULICS.md` §15.14). Meshes sampled before 0.8.0 load
> with a warning: regenerate them.

The README (0.3.0–0.9.1) also said of SGS: "On synthetic cases it reaches the analytic levels within 1–2 cm. On
Carlisle at the peak it reproduces a 5 m local-inertial solution more closely than 22 m local-inertial does, but
like any local-inertial model it conveys more than the full SWE in deep, fast flow: against the 5 m SWE benchmark
it stores 0.74 of the volume (`docs/HYDRAULICS.md` §15.13–15.16)."

### R3 Known limitations as listed up to 0.9.3

Formerly README.md, section "Solvers":

Known limitations: the default leaves more velocity noise in deep channels
than the 0.2.x scheme did (`--momentum-damping` removes it, at some cost in
conveyance); on A5 the local-inertial solver stores more than the full
shallow-water reference on the Carlisle test (+25%, against −1% on a
Cartesian grid), mostly through its step-bed representation; and channels narrower than a
cell are resolved differently on A5 and Cartesian meshes, an effect as large
as a factor-two change in resolution there. See [HYDRAULICS.md §15](HYDRAULICS.md), which also
records the options that were tried and rejected.

(The +25% compared 22 m local-inertial with the 22 m SWE run on A5; from 0.8.0 the benchmark is the 5 m SWE run,
against which 22 m local-inertial on A5 stores 0.94 — HYDRAULICS §15.14.)

### R4 Roadmap: work completed (README "Development Roadmap", 0.3.0–0.9.3)

Formerly README.md, section "Development Roadmap". Every item is also in CHANGELOG.md under its version.

**Done in October 2026**: the directional bias explained and corrected (diamond face gradient + vector
friction), and made the default; a consistent, mesh-general Q-centring; SGS on meshes with any number of
neighbours; generic polygon mesh families; and a first round of CPU performance work (3–4× faster on Carlisle,
10× for the SGS point-source benchmark), including an active-edge set and spatially ordered cells.

**Done in 0.2.1–0.3.2** (October–November 2026): a full shallow-water (HLLC) reference solver on the same meshes
(`--flow-model swe`); a $`\Delta t`$-consistent default scheme for the standard solver, chosen against that reference, with a
free-surface filter in place of Q-centring (Courant sensitivity of Carlisle storage down from 10–16% to 0.2–4%);
normal-depth open boundaries; every solver on CPU threads or an NVIDIA GPU (`--backend gpu`); a circular dam break
and a straight-channel representation series comparing A5 and Cartesian meshes (`docs/HYDRAULICS.md`
§15.10–15.12).

**Consolidation (0.4.0–0.4.4)**: self-describing output (0.4.0: each HDF5 file records the version, commit, full
command line, resolved options, input files and a single copy of the mesh, so that a run can be reproduced exactly
with `--rerun` and replayed without the original mesh file); one analysis module (`analysis/`, 0.4.1); a registry
of named test cases with a single runner (`cases/`, 0.4.2); replay of any HDF5 output in the GLMakie viewer and
static CairoMakie figures (`visualisation/FloodA5Plots.jl`, 0.4.3); Jupyter notebooks documenting the test cases
end to end (`notebooks/`, 0.4.4).

Roadmap items listed up to 0.9.3 that have since been done: DGGS mesh families with `--meshgen-dggs`, SGS on them
and a comparison of all families (0.7.1–0.8.2); Float32 on the GPU for standard and SWE (0.6.0); the globe
viewer's smooth water surface (0.8.14) and the Google Maps logo in Giro3D (0.8.16).

### R5 A5 resolution guide (README, 0.1–0.9.3)

Formerly README.md, section "Resolution Guide". The levels of every family near flood-model cell sizes are in
MESHES.md §2; the A5 levels in A5_QUIRKS.md §5.

A5 cell size scales by approximately 4× with each resolution level.

| Level | Approx. cell area | Cell spacing | Typical use |
|-------|-------------------|--------------|-------------|
| 10 | ~32.4 km² | ~5.7 km | Large catchment |
| 12 | ~2 km² | ~1.4 km | Medium catchment |
| 14 | ~13 ha | ~355 m | Urban / detailed |
| 16 | ~8,000 m² | ~89 m | Small-scale urban |
| 18 | ~500 m² | ~22 m | Fine urban / channel |
| 20 | ~31 m² | ~5.6 m | Very high resolution |

The README added: "SGS provides the most benefit at resolution levels 14–16, where individual cells typically span
heterogeneous terrain (channels, roads, embankments). At resolution 18 and finer, cells are small enough that the
standard solver and SGS produce similar results." That statement predates the SGS rework of 0.7.0 and was not
re-examined afterwards.

### R6 Individual test commands (README "Testing", up to 0.9.3)

Formerly README.md, section "Testing". The CI set is `ci/run_tests.sh`; the benchmarks are the registry cases
(TEST_CASES.md).

```bash
# SGS unit tests (5-cell chain, hypsometric lookups)
julia --threads auto --project=. test/test_sgs_unit.jl

# SGS synthetic DEM validation (T0–T4: mesh, routing, mass balance)
julia --threads 1 --project=. test/synthetic_dem/test_sgs_synthetic.jl

# Edge geometry and non-orthogonal correction unit tests
julia --threads auto --project=. test/test_edge_geometry.jl
julia --threads auto --project=. test/test_noc_correction.jl

# Point-spread directional-bias benchmark (gradient correction validation)
julia --project=. test/test_point_spread.jl \
    --baseline  test/square/square_baseline.h5 \
    --corrected test/square/square_corrected.h5 \
    --frame 50 --source-lon 0.0 --source-lat 0.0

# Inflow and boundary condition tests
julia --threads auto --project=. test/test_inflow_point.jl
julia --threads auto --project=. test/test_open_boundary.jl

# Cell-vector momentum and diamond face-flux unit tests (directional-bias-reformulation)
julia --threads auto --project=. test/test_cell_momentum.jl
julia --threads auto --project=. test/test_mirror_symmetry.jl
julia --threads auto --project=. test/test_analytical_gradient_threeway.jl
```

