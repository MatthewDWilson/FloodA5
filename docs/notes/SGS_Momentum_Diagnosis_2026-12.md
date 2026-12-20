# SGS momentum: the oblique-channel head loss and the face-path chute (2026-12-20)

Plan: `FloodA5_SGS_GPU_Momentum_Plan_2026-12.md` (branch `plan-sgs-gpu` of
`projectinstructions`), P3 items 1–2. Diagnosis on the CPU, branch
`wps10-sgs-mom-diag` from `main` aaf5e8c (v0.20.3). No default and no
existing kernel path changed: `--sgs-momentum none` and `advection` give
the same results as `main` (checked frame by frame, below). The candidate
fixes tested here are **prototypes** behind a new opt-in flag,
`--sgs-mom-proto` (§5); they are not validated and are not proposed for merge
as they stand.

**Status at 0.23.0.** The first fixes are released as opt-in flags of
`--sgs-momentum advection`, on every backend (CPU, `ka-cpu`, GPU; Float64 and
Float32) through the shared kernel bodies (HYDRAULICS §9.8, USER_GUIDE §4.3):
`--sgs-mom-inflow speedcap` (the `speedcap` prototype, §5),
`--sgs-mom-dt area` (`dtarea`; the time step reads the last step's kernel
flow area, carried in checkpoints, instead of a pre-pass) and
`--sgs-mom-residence on|C` (the residence-time limit of §6, problem 2 fix 2,
not prototyped here). The `--sgs-mom-proto` flag and its `speed` and
`speedshare` variants were not carried over; the commands below that use it
ran on the wps10 branch. The diag scripts (`test/diag_sgs_mom_*.jl`) take the
0.23.0 flags. The 0.23.0 ladder and Carlisle results are in §8.

## Summary

- **Problem 1, oblique channels. Mechanism: the face term projects the
  upstream cell's inflow momentum onto each face's normal.** A channel that
  crosses the cells obliquely leaves each cell alternately through x- and
  y-faces, a staircase of faces, although the channel and its tables are
  straight. At each face the inflow velocity *w* projected onto the new
  normal is a fraction of the face velocity *u_f*. Then *u_f > w* on 93% (26.565°)
  and 100% (45°) of the flux, and the energy branch charges
  (*u_f*|*u_f*| − *w*²)/2 at every face. That is the velocity head of a turn that
  is not in the channel. Over the 600 m measuring reach this term spends 0.87 m
  (26.565°) and 0.92 m (45°) of head in the steady advection runs. On the `none`
  steady state it would spend 1.48 and 1.74 m, more than the whole driving head
  (1.27 m). Nothing of it is a code bug. It is the face-normal discretisation of
  the inflow momentum, together with the rectifying switch: the energy branch
  never gives back what it charges.
- **A second, smaller part at 26.565° (but not at 45°): the face velocity
  saws.** Along a uniform channel *u_f* = Q/(a_p·A) runs 0.69–1.32 m/s, against
  a channel speed of about 1.0 m/s. The flow-path factor a_p is not the
  channel's crossing angle, and x- and y-faces differ. The energy branch
  charges each apparent acceleration.
- **The loss is larger than the recorded numbers suggest.** The case's own
  metric (mean level − analytic over the reach s 400–1000 m) with
  `--sgs-momentum advection` gives **−0.031 / +0.444 / +0.460 m** at 0° /
  26.565° / 45° (`none`: −0.030 / +0.082 / +0.060), with storage +19% and +25%;
  `--sgs-path cell` gives the same. The plan's −0.055 / +0.155 / +0.216 are
  another metric, not a regression (§2.1a). They are the mean of η(advection) −
  η(none) over every cell wet in both runs, including the inflow and outlet
  reaches. A5 `sgs_strip`
  q3: δ −0.094 m against −0.277 m (`none`), storage 4.46 against 3.50 m²/m
  (+27%; analytic −0.267 m, 3.57 m²/m).
- **Problem 2, the chute. Mechanism: on the 5% chute the positivity limiter
  sets the depth, through the time step.** An SGS block there holds a
  level-pool volume of about 44 m³ while 40 m³/s passes through it. With
  `--sgs-path face`, Δt = 1.09 s, so Q·Δt ≥ V: every chute cell is emptied every
  step and its volume, hence the chute "depth" 0.343 m, is Q·Δt. The time step
  is that long because `_sgs_mom_speed` caps the Perot speed at twice
  |Q|/`face_A`, and `face_A` is the flow area scaled by L/L_e for the
  face-rate limit. The face path shortens L_e on the chute from 25 m to 18.4 m,
  so this cap understates the face speed by 0.74 (4.39 against 5.97 m/s). With
  `--sgs-path cell`, Δt = 0.87 s, Q·Δt = 35 m³ < V, the limiter is idle and the
  chute is 0.313 m. At Courant 0.35 the face path gives 0.285 m with the limiter
  idle (Courant 0.25: the same). That residual −5% comes from the face path's
  shorter L on the chute (18.4 m: the gravity slope 0.068 against the bed's
  0.05). The toe at 399.0 m was also a limiter effect: with the limiter idle the
  toe is 425.7–425.8 m on either path (1-D 404.5; within the 25 m check).
- **Prototypes:**
  - `--sgs-mom-proto speedcap,dtarea` leaves the ladder within its marks:
    constriction Borda +0.018; transition drawdown −0.405 and above − Borda
    −0.007; jump chute 0.295, toe 425.8, below-toe −0.071; dam breaks
    unchanged.
  - It fixes A5 `sgs_strip` q3: −0.253 m, 3.62 m²/m.
  - It fixes oblique 45°: +0.075.
  - It halves the excess at 26.565° (+0.285; the check is 0.10). The remainder
    is the face-velocity saw.
- **Recommendation** (§6):
  - Problem 2: fix the time step's face speed (as `dtarea`) and add a
    residence-time limit (Δt ≤ C·V/Σ outflow), so that the limiter never sets
    a steady state.
  - Problem 1: replace the face-normal projection on sub-grid channel faces
    (as `speedcap`) and make the face's flow-path area consistent along a
    channel (a crossing-point column in the face tables). This is the only way
    to remove the 26.565° remainder without new failure modes.
  - Both after the GPU port (P2), as the plan says.

## 1. Set-up

```bash
FLOODA5_NO_VIS=1 julia --project=. cases/run.jl prep oblique_channel channel_jump channel_constriction \
    channel_transition dam_break_1d sgs_strip
```

Scripts (thin wrappers; the solver internals they need are in the helper):

- `test/diag_sgs_mom_lib.jl` holds the helpers. `diag_run` runs FloodModel's
  command line in process and returns `(mesh, state)`. `face_budget`
  re-evaluates Phase A of the advection kernel at the final state face by face,
  without writing any state the next step reads. It reports gravity, friction,
  momentum terms (momentum form and energy form apart), *u_f*, *w*, β, a_p, L
  and the critical discharge. Each force is turned into head over the face
  (× L_eff/(g A)). `alt_w`/`mom_head` give the momentum term with other inflow
  velocities, on the same state, offline. `step_probe` takes further steps
  with the solver's Δt and records the positivity and critical-limit flags
  (the `--limiter-stats` flags, which do not change results).
- `test/diag_sgs_mom_oblique.jl ANGLES MODES [-- flags]` runs
  `oblique_channel`'s SGS job and prints the case metric, the head budget over
  s = 400–1000 m (Σ|Q|·head/Q_in, the head spent per crossing of the reach),
  the branch shares, a face table and a cell table for s = 600–700 m, and a CSV
  of the faces.
- `test/diag_sgs_mom_chute.jl PATHS MODE [-- flags]` runs `channel_jump`'s
  SGS job. It prints cells and faces along the chute, what sets Δt per cell,
  and 10 further steps with the limiter flags.
- `test/diag_sgs_mom_ladder.jl TAG CASES [-- flags]` runs the ladder's
  `sgs25_adv` jobs (and oblique/strip with advection) as the case runner
  would, in subprocesses, and scores them with each case's own `analyse`.

Each run prints its exact FloodModel command. For example, the 26.565°
advection run is:

```bash
julia --project=. --threads 4 FloodModel.jl --meshload test/case_runs/oblique_channel/a26.565/m25_sgs_px.parquet \
  --flow-model sgs --inflow-point 50.999942045,0.00029136,test/case_runs/oblique_channel/a26.565/inflow.csv \
  --manning-n 0.035 --sim-duration 10800 --dt-max 2 --output-interval 600 --sgs-momentum advection
```

**Unchanged on this branch.** With the prototype code in and no
`--sgs-mom-proto`, that run matches `main` frame for frame (max |Δη| = 0 over
19 frames). The ladder's `sgs25_adv` jobs reproduce the recorded values:
constriction afflux +0.158 (err_borda +0.016), jump chute 0.343 and toe 399.0,
Stoker 1.115 / 496.6 m, Ritter 576 m. `test/test_sgs_momentum.jl` passes.

## 2. Problem 1: head lost on channels oblique to the cells

### 2.1 Reproduction

`oblique_channel`, SGS 25 m blocks (pixel tables), steady at 3 h (storage
constant to 1 m³ from 1.5 h). The table gives the case metric, mean level −
analytic over the reach (m), with storage in m³.

| run | 0° | 26.565° | 45° |
|---|---|---|---|
| SGS `none` | −0.030 (24 959) | +0.082 (27 573) | +0.060 (28 255) |
| SGS `advection` (`--sgs-path face` or `cell`) | −0.031 (23 207) | **+0.444** (32 800) | **+0.460** (35 437) |
| standard flow 5 m (TEST_CASES §2f) | −0.012 | +0.135 | +0.115 |
| SWE 5 m (§2f) | −0.007 | +0.850 | +0.220 |

```bash
FLOODA5_NO_VIS=1 julia --project=. -t 4 test/diag_sgs_mom_oblique.jl 0,26.565,45 none,advection
DIAG_TAG=_cell FLOODA5_NO_VIS=1 julia --project=. -t 4 test/diag_sgs_mom_oblique.jl 0,26.565,45 advection -- --sgs-path cell
```

The ladder script's run of the same jobs gives the same metric through the
case's own `_oc_metrics`. A5 `sgs_strip` q3 (8 h) is in the next table.

| run | δ channel (m) | storage (m²/m) |
|---|---|---|
| `none` | −0.277 | 3.50 |
| `advection` | −0.094 | 4.46 |
| analytic 2-D | −0.267 | 3.57 |

```bash
FLOODA5_NO_VIS=1 julia --project=. cases/run.jl run sgs_strip --jobs a5r18_sgs_q3 -T 2      # none
FLOODA5_NO_VIS=1 DIAG_P=3 DIAG_T=2 julia --project=. test/diag_sgs_mom_ladder.jl base sgs_strip
```

The Cartesian strip, where the channel runs along the faces, is −0.279 with
either option.

### 2.1a The recorded −0.055 / +0.155 / +0.216: another metric, not a regression

Track M recorded (the plan, PR #86, HYDRAULICS §9.8 and the 0.19.0 CHANGELOG)
"−0.055 / +0.155 / +0.216 m" for `advection` on `oblique_channel`. HYDRAULICS
and the CHANGELOG say what they are: a rise *above the runs without it*. The
Track M session's comparison script (`regcmp.jl`, 0.17.0 on the 9950X3D)
printed `Δη mean`: the mean of η(advection) − η(none) over every cell wet in
both runs at 3 h. That covers the whole domain, the inflow pool, the reach and
the outlet drop, not the reach against the analytic level.

The same configuration gives the same numbers at every build checked
(CPU here, 2 threads a run, meshes built at each build):

| build | reach metric, 0° / 26.565° / 45° (m) | storage, 26.565° / 45° (m³) |
|---|---|---|
| ad314fc (first Track M commit) | −0.031 / +0.4445 / +0.4601 | 32 830 / 35 460 |
| ada57f3 (the record's commit) | −0.031 / +0.4445 / +0.4601 | 32 830 / 35 460 |
| v0.19.0 (97563d3) | −0.031 / +0.4445 / +0.4601 | 32 800 / 35 440 |
| aaf5e8c (v0.20.3) | −0.031 / +0.444 / +0.460 | 32 800 / 35 437 |

The record's metric on the aaf5e8c and v0.19.0 runs gives **−0.0549 /
+0.1547 / +0.2160 m**, with storage ratios 0.930 / 1.190 / 1.254. The record
has −0.0549 / +0.1559 / +0.2160 and 0.930 / 1.191 / 1.254. There was no
regression between v0.19.0 and v0.20.3: no SGS momentum or kernel file
changed between them, and the outputs agree. Between ada57f3 and v0.19.0
storage moves by 0.1%; that span is the 0.17.0 merge, with its face-level
flow path.

On the reach the record understates the loss: advection − none there is
−0.001 / **+0.362 / +0.400 m**. The A5 strip's recorded +0.146 m (+23%) is
the same whole-domain metric. On the reach δ rises by +0.183 m (+27%).

`--sgs-momentum loss` (removed at 0.17.0) at ada57f3 gives +0.114 / +0.060 m
on the reach.

```bash
git worktree add --detach D:/FloodA5-wps10-v0190 v0.19.0   # (then ada57f3, ad314fc)
cp test/diag_sgs_mom_ladder.jl D:/FloodA5-wps10-v0190/test/   # untracked copy; worktree removed afterwards
cd D:/FloodA5-wps10-v0190
FLOODA5_NO_VIS=1 julia --project=. -t 2 cases/run.jl prep oblique_channel
FLOODA5_NO_VIS=1 DIAG_P=3 DIAG_T=2 julia --project=. test/diag_sgs_mom_ladder.jl v0190 oblique_channel
```

### 2.2 Which term, which faces, which branch

The head budget over the reach (`diag_sgs_mom_oblique.jl`) gives the head
spent per crossing of s = 400–1000 m, flux-weighted, in m.

| state | gravity | friction | momentum terms | of which energy form | flux through energy-form faces |
|---|---|---|---|---|---|
| 0°, advection | +1.244 | −1.237 | −0.007 | −0.000 | 0 |
| 26.565°, advection | +1.413 | −0.539 | **−0.874** | −0.878 | 93% |
| 45°, advection | +1.379 | −0.460 | **−0.919** | −0.919 | 100% |
| 26.565°, terms evaluated on the `none` state | +1.267 | −1.267 | −1.480 | −1.497 | 93% |
| 45°, terms evaluated on the `none` state | +1.243 | −1.243 | −1.738 | −1.792 | 89% |

The momentum terms take 62% (26.565°) and 67% (45°) of the driving head. The
friction slope falls to match, and the level rises until friction and the
terms together balance gravity.

The loss is on every face, x- and y-normal alike: at 45°, 0.451 m on the
x-faces and 0.468 m on the y-faces. It is all in the energy branch (β = 1).
The flux-weighted *u_f*/*w* is 1.35 on x-faces and 6.6 on y-faces at
26.565°, and 1.70 / 1.89 at 45°.

A typical stretch at 26.565° (advection state, s = 600–700 m):

| face | Q (m³/s) | a_p | *u_f* | *w* | β | head (m) |
|---|---|---|---|---|---|---|
| y | 19.1 | 0.848 | 0.69 | **0.09** | 1 | −0.024 |
| x | 25.0 | 0.946 | 1.08 | 0.68 | 1 | −0.036 |
| y | 5.9 | 0.781 | 0.91 | 0.26 | 1 | −0.039 |
| x | 19.1 | 0.956 | 1.22 | 1.08 | 1 | −0.017 |

The channel's own speed there is Q/(W_r h) ≈ 0.98–1.01 m/s.

### 2.3 Mechanism

The face term (`_sgs_mom_terms`, HYDRAULICS §9.8) takes the inflow velocity
*w* = (**M**_c·**d̂**)/Φ_c. **M**_c is the momentum entering the upstream cell.
At each inflow face its velocity **v** is the face's own speed along the normal
plus the tangential part of the cell vector behind it. **d̂** is the face's
normal along the flow.

Where a straight sub-grid channel crosses 25 m cells at an angle, the water
leaves each cell through an x-face or a y-face, depending on where the channel
cuts the cell. A cell entered through its west face and left through its
south face is a turn of the staircase.

What enters through the west face is mostly x-momentum. Its projection on the
south face's normal is the small y-component of the inflow, which the
reconstruction carries only partly. At s = 625 m it is 0.09 m/s against a face
velocity of 0.69 m/s, where the channel's y-velocity is U sin 26.565° ≈
0.45 m/s.

So *u_f* > *w*, and the energy form

```math
\frac{\mathrm{d}u}{\mathrm{d}t} = -\frac{u\lvert u_f \rvert - w^2}{2L^*}
```

charges the difference as if the flow had turned and accelerated. It does so
at every face of the staircase. The momentum branch (*u_f* ≤ *w*) recovers
only part of what the energy branch charges (Borda), and the projection makes
*w* < *u_f* almost everywhere. Any error in *w* therefore turns into a net head
loss.

The cell vectors add to it. In this case the Perot speeds are 0.50–0.81 m/s
against 1.0 m/s, and the inflow vectors **M**/Φ point up to ±25° off the
channel. The inflow's normal component is the face's path speed Q/(a_p A),
while its tangential component comes from the cell vector, so the two do not
belong to the same frame.

Offline, on the same states, the momentum term with other choices of *w*
(m over the reach) is:

| *w* | 26.565° `none` state | 45° `none` state | 26.565° advection | 45° advection |
|---|---|---|---|---|
| kernel: (**M**·**d̂**)/Φ | −1.480 | −1.738 | −0.874 | −0.919 |
| \|**M**\|/Φ (direction dropped) | +0.240 | +0.514 | +0.116 | +0.231 |
| √(2E/Φ) (inflow kinetic energy) | +0.263 | +0.640 | +0.127 | +0.310 |
| Σ\|Q_k\|\|u_k\|/Φ (inflow faces' speeds) | −0.238 | +0.038 | −0.157 | −0.005 |

Dropping the projection removes most of the loss: almost all of it at 45°,
and all but 0.16–0.24 m at 26.565°. The vector magnitudes overstate the
speed: **v** mixes the path speed along the normal with the cell vector
across it.

### 2.4 How it scales with the angle, and the reference envelope

- **0°:** nothing. The inflow and the face are aligned, and the lateral faces
  between the channel's two block rows carry no flow.
- **26.565° and 45°:** +0.36 m and +0.40 m above `none`. Two parts, separated
  by the `speedcap` prototype (§5), which removes the projection only:
  - the projection (the staircase turns): ≈ 0.16 m at 26.565° and ≈ 0.385 m
    at 45°;
  - the saw of *u_f* between x- and y-faces: ≈ 0.20 m at 26.565° and
    ≈ 0.015 m at 45°.
  At 45° the x- and y-faces are equivalent (a_p = 0.894 on both), so *u_f* is
  the same on all of them and there is no saw. At 26.565° a_p is 0.95 on
  x-faces and 0.83 on y-faces against the channel's cosines of 0.894 / 0.447,
  so *u_f* alternates between 0.69–0.94 and 1.08–1.32 m/s.
- **Against the references:**
  - 5 m standard flow, the like-for-like reference, spans −0.012 to +0.135 m
    over the three angles: 0.15 m.
  - SGS `none` spans 0.11 m.
  - `advection` spans 0.49 m, and its storage 53% (23 207 to 35 437 m³;
    `none` 13%, part of which is the rasterised channel's width, 15.0–17.6 m).
    That is several times the grid-alignment sensitivity of the 5 m runs
    (Nguyen et al. 2025, doi:10.1029/2024WR038919; at Carlisle 5 m standard
    flow moves 6.6% of storage on a grid turned by 26.565°, HYDRAULICS §15.16).
  - At 45° `advection` (+0.460) loses twice what 5 m SWE loses at its
    staircase banks (+0.220). Only at 26.565°, where 5 m SWE floods the
    floodplains (+0.850), is SWE worse.

### 2.5 Discretisation property or bug

It is a property of the discretisation, not a coding error. Every quantity is
computed as the design note specifies. The design note's own warning (§3.2,
Q4: Perot at face midpoints on partly wet oblique faces) is part of it but not
the main part. The main parts are:

- the inflow momentum projected on each face normal, on cells that a sub-grid
  channel crosses as a staircase;
- the switched momentum/energy form, which turns a *w* < *u_f* error into a
  loss and never into a gain.

The design note's uniform-flow test ("within 1 cm of `none`", §5.4) holds on
uniform 2-D flow (`test_sgs_momentum.jl` M2) and fails for a sub-grid channel
oblique to the cells.

## 3. Problem 2: the `channel_jump` chute under `--sgs-path face`

### 3.1 Reproduction

| run | chute depth (m) | toe (m) | Δt on the chute (s) | positivity limiter on the chute faces |
|---|---|---|---|---|
| `--sgs-path face`, Courant 0.5 (default) | **0.343** | 399.0 | 1.09–1.14 | binds on every face, every step |
| `--sgs-path cell`, Courant 0.5 | 0.313 | 425.7 | 0.87 | idle |
| `face`, Courant 0.35 | 0.285 | | 0.71–0.75 | idle |
| `face`, Courant 0.25 | 0.285 | | | idle |
| `cell`, Courant 0.35 / 0.25 | 0.313 / 0.312 | | | idle |
| 1-D (normal depth / Bélanger toe) | 0.300 | 404.5 | | |

```bash
FLOODA5_NO_VIS=1 julia --project=. -t 4 test/diag_sgs_mom_chute.jl face,cell advection
DIAG_TAG=_c0.35 FLOODA5_NO_VIS=1 julia --project=. -t 4 test/diag_sgs_mom_chute.jl face,cell advection -- --courant 0.35
```

### 3.2 Mechanism

A 25 m block on the 5% chute stores its level pool as a wedge at its
downstream end, 43.7 m³ at the face path's depth. Meanwhile 40 m³/s passes
through it, a residence time V/Q ≈ 1.1 s. (HYDRAULICS §9.8 notes the
level-pool volume is not the sheet's: 38 m³ against 150 m³.)

The time step there is set by the velocity limit (|ū| + √(g h))/ℓ of
`_cfl_dt_local`. The Perot speed of such a block is Q·ℓ/V ≈ 23 m/s, so the cap
at twice the fastest face speed binds. That face speed is |Q|/`ws.face_A`.
`face_A` is the kernel's flow area times L/L_e, scaled that way for the
face-rate limit (ii). With the face path, L_e on the chute is 18.4 m against
L = 25 m, so the cap reads 4.39 m/s where the face carries 5.97 m/s.

| path | \|ū\| used in Δt | max \|Q\|/face_A | max \|Q\|/A_e (true) | rate (s⁻¹) | Δt (s) |
|---|---|---|---|---|---|
| face | 8.79 | 4.39 | 5.97 | 0.41 | 1.14 |
| cell | 11.7–12.9 | 5.86–6.47 | 5.68–6.47 | 0.53–0.57 | 0.87 |

With Δt = 1.09–1.14 s, Q·Δt ≥ V. The positivity limiter scales every chute
cell's outflow to its whole volume on every step (`step_probe`: `*` on all
eight chute faces for ten of ten steps). The chute volume, and with it the
depth, is then Q·Δt: Courant-dependent and not the hydraulics.

In Phase A the faces want 41 m³/s: gravity 1.25 m over L = 18.4 m against
friction 0.60 m at that depth. The limiter holds them at 40 m³/s and the
excess never shows as speed. The slower, thicker chute carries less momentum,
and the jump stands at 399.0 m rather than 425.7 m.

With the limiter idle (Courant ≤ 0.35), the face path's chute is 0.285 m,
5% *below* normal depth. On the chute the downstream block, evaluated at the
upstream block's level, is fully wet, so its wet centroid is its centre and
the flow path is 18.4 m. The gravity slope Δη/L = 1.25/18.4 = 0.068 is then
steeper than the bed's 0.05, and normal depth for 0.068 is 0.275 m. That is
within the 10% check, but it is a geometric bias of the face-level path on
steep partly wet blocks. The cell path takes both wedges' centroids (25 m).

**The `cell` path is close to the edge too:** Q·Δt = 34.9 m³ against volumes
of 36.8–45.5 m³. Under the `dtarea` prototype the face path's Δt is 0.83 s,
and the limiter still binds intermittently on the lower chute (volumes 33 m³
against 32.5 m³ a step). On a chute an SGS block's residence time is about
one time step, whatever the path.

## 4. The validation ladder with the prototypes

25 m SGS pixel tables, the cases' own metrics:

```bash
FLOODA5_NO_VIS=1 DIAG_P=3 DIAG_T=2 julia --project=. test/diag_sgs_mom_ladder.jl TAG \
    channel_constriction,channel_jump,oblique_channel,sgs_strip,channel_transition,dam_break_1d -- --sgs-mom-proto LIST
```

| metric (pass mark) | `advection` | `speed` | `speedcap` | `dtarea` | `speedcap,dtarea` |
|---|---|---|---|---|---|
| constriction, level − Borda (±0.05) | +0.016 | **+0.257** | +0.018 | +0.016 | +0.018 |
| transition drawdown (energy −0.455 ±0.05) | −0.406 | | | −0.406 | −0.405 |
| transition above − Borda (±0.05) | −0.005 | | | −0.005 | −0.007 |
| jump chute depth (0.300 ±10%) | **0.343** | 0.343 | | 0.295 | 0.295 |
| jump toe (404.5 ±25 m) | 399.0 | 399.0 | | 425.8 | 425.8 |
| jump below toe − 1-D (±0.10) | −0.069 | | | −0.071 | −0.071 |
| Stoker plateau / bore (1.103 ±3% / 500 ±25 m) | 1.115 / 496.6 | | | same | same |
| Ritter 0.1 m front (706.5; xfail) | 576.3 | | | same | same |
| oblique 0° (±0.05) | −0.031 | **+0.146** | −0.031 | −0.031 | −0.031 |
| oblique 26.565° (±0.10) | **+0.444** | +0.146 | **+0.285** | +0.444 | **+0.285** |
| oblique 45° (±0.10) | **+0.460** | +0.053 | +0.075 | +0.460 | +0.075 |
| A5 strip q3 δ (analytic −0.267) / storage (3.57) | −0.094 / 4.46 | | | −0.094 / 4.46 | **−0.253 / 3.62** |
| Cartesian strip q3 δ | −0.279 | | | −0.279 | −0.279 |

Notes:

- With `speed` the 0° channel, which spans two block rows, grows a lateral
  circulation. The faces between the rows carry 19 m³/s each: the inflow
  speed (1.08 m/s) is applied to faces across the flow, and the momentum form
  accelerates them towards it. The constriction fails for the same reason.
- A variant that blends `speed` and `speedcap` by the face's share of the cell's
  inflow (`speedshare`) is worse. At 0° it oscillates (−0.128 m, cells
  −0.42 to +0.16 m), a positive feedback between lateral flow and share.
- `speedcap` and `dtarea` act on different problems: neither changes the
  other's cases.

## 5. The prototypes (`--sgs-mom-proto`, wps10; not validated)

The code is in `surfacewater/sgs_momentum.jl`, under "Prototypes". The flag is
CPU only, needs `--sgs-momentum advection`, is recorded in the run's options
only when given, and is in the restart class `:scheme`. Without it,
`advection` is unchanged bit for bit.

- `speed`: on faces with flow-path blend s < 1 (`_sgs_path`; 0 a sub-grid
  channel, 1 fully wet), *w* blends to the inflow faces' own speeds
  Σ|Q_k||u_k|/Φ_c. This is the hypothesis test for the projection. It is not
  a candidate, because it drives lateral faces.
- `speedcap`: on the same faces *w* = max(*w*_proj, min(*w*_speed, *u_f*)). The
  inflow speed only lifts *w* towards the face's own velocity. A staircase turn
  costs nothing and a lateral face is neutral. Expansions (*u_f* < *w*_proj)
  keep the momentum form and so Borda, and genuine accelerations in speed keep
  Bernoulli.
- `speedshare`: between the two by the face's share of the inflow. It fails
  (above).
- `dtarea`: before the time step is chosen, pass A0 runs at the state's levels
  (`_sgs_mom_dt_prepass!`). `_sgs_mom_speed` then caps |ū| with |Q|/A*, the
  velocity A0 and the kernel use, instead of |Q|/`face_A`. It is a function of
  the state alone, so it is restart-safe, and costs one extra A0 pass a step.

New scratch arrays (`SGSMomWork.Sin`, `.sface`) are rewritten every step
before they are read, so they carry no state.

## 6. Candidate fixes, ranked, and what the ladder must show

### Problem 2 (chute)

1. **The time step's face speed from the kernel's area (`dtarea`).** It
   removes an inconsistency: `face_A` is a rate area, not a velocity area.
   - Effect: chute 0.343 → 0.295 m (passes), toe 399 → 426 m (passes, 21 m).
     Nothing else in the ladder moves.
   - Risk: a shorter Δt wherever the face path shortens L_e, mostly
     partly wet channel cells, so Carlisle's step count could grow. Measure it
     on `carlisle_peak`.
   - On the GPU it needs the same pre-pass, or a stored A_e per face, which is
     carried state and would go into the checkpoint.
2. **A residence-time limit**, Δt ≤ C·V_i/Σ outflow_i on wet cells. It makes
   sure the positivity limiter can never set a steady state: on the chute it
   binds even with (1), and at Courant 0.35 the depth is 0.285 m with the
   limiter idle.
   - Risk: cost. A nearly empty cell with throughflow sets Δt, so it may need a
     floor, or to apply only where the limiter bound in the last step.
   - The ladder must show the chute within 10% at Courant 0.5 and 0.35 alike
     (Δt-independence, as the design note's 5 mm Δt-consistency test), and
     Carlisle's cost.
3. **The face path's length on steep partly wet blocks.** Optional; the
   effect is −5% at most here. An example is to take the lower cell's wet
   centroid at its own level when the face level floods it entirely. It must
   not bring back the rHEALPix Δt oscillation that the face path cured
   (HYDRAULICS §15.17), so re-run the seeded ensemble
   (`test/diag_sgs_roundoff.jl`).

The `channel_jump` chute check can then come off xfail. The toe moves to
426 m, as with `--sgs-path cell` (within 25 m), so the check's expected value
and the TEST_CASES §2i text change.

### Problem 1 (oblique channels)

1. **`speedcap` on sub-grid channel faces.** No projection where s < 1:
   *w* = max(*w*_proj, min(*w*_speed, *u_f*)).
   - Effect: 45° +0.460 → +0.075 (passes); 26.565° +0.444 → +0.285 (still
     fails); A5 strip −0.094 → −0.253, storage 4.46 → 3.62 (passes); 0°,
     constriction, transition, jump and dam breaks unchanged.
   - Risks:
     - It treats a sub-grid channel as 1-D links: no bend loss and no
       junction loss from lateral inflow.
     - On partly wet floodplains (s < 1) the inflow's direction is ignored
       in the energy branch.
     - Decelerations on channel faces become neutral where the momentum form
       gave a partial recovery.
     - Carlisle must be rerun: the Eden and Petteril are such channels, and
       storage against 5 m SWE and 5 m standard will move, probably
       downwards from 0.85 of SWE.
2. **A face velocity consistent along a channel.** This removes the 26.565°
   remainder, the saw of *u_f* = Q/(a_p A).
   - The flow-path factor a_p comes from the wet-centroid line. It is not the
     angle at which the channel crosses each face, and x- and y-faces get
     different errors.
   - The design note's crossing-point column (§3.2, Q4: Σ dx·s_p·h_p^{5/3} per
     face level, table layout 5, a mesh rebuild) gives the point where each
     face conveys. A path through crossing points, rather than wet centroids,
     gives both a_p and the Perot lever arms consistently.
   - It is the larger change: a new table layout and every SGS mesh rebuilt.
     It also moves `none`, through a_p, so the SGS cases need re-recording.
   - Target: oblique within 10 cm at every angle, and within 5 m standard
     flow's spread of 0.15 m.
3. **Symmetric (energy-conserving) treatment on channel faces**, the energy
   form for decelerations too. Not recommended. It would remove the saw's loss
   at 26.565°, but it also removes Borda at real expansions in sub-grid
   channels, and with a scalar *w* it drives lateral faces as `speed` does.

**Recommendation:**

- Take (1) for each problem as the first P3 fixes, after P2 so that they land
  on the CPU and the device together, each behind a flag until Carlisle has
  been rerun.
- Plan problem 1's (2), the crossing-point column, as the follow-up that
  makes oblique channels pass at every angle.
- Do not switch `advection` on by default before problem 1's (1) is in. On
  `main` it stores 19–27% too much on oblique and A5 channels, more than the
  plan records.

**What the ladder has to show for any of these:**

- constriction within Borda ±5 cm;
- transition drawdown and level within ±5 cm;
- the jump chute within 10%, the toe within 25 m and the depth below the toe
  within 10 cm, at Courant 0.5 and 0.35;
- Stoker plateau 3% and bore 25 m; Ritter no worse;
- oblique within 10 cm at 0°, 26.565° and 45°; both strips within the
  `none` checks;
- `sgs_pool` still at rest to 1 mm; `none` bit-identical;
- Carlisle (`carlisle_peak`, `carlisle_peak_fine`) storage and rms against
  5 m SWE and 5 m standard, read within the grid-alignment envelope.

## 7. Open

- Carlisle was not rerun with the prototypes on this machine. It is the test
  that decides whether `speedcap` costs the city reach the head that
  `advection` gained there (0.85 of SWE).
- The plan's oblique and strip numbers for `advection` (+0.155 / +0.216 m,
  +0.146 m and +23%) are the whole-domain mean of η(advection) − η(none)
  (§2.1a), not a regression. HYDRAULICS §9.8, the 0.19.0 CHANGELOG entry and
  the plan quote them as the level rise. On the reach it is +0.36 / +0.40 m;
  against the analytic level it is +0.444 / +0.460 m. The docs should say
  which metric, or quote the reach.
- The residence-time limit (problem 2, fix 2) was argued from the Courant 0.35
  runs and not prototyped.

## 8. 0.23.0: the fixes as released

Branch `wps11-sgs-mom-fix` (from 0.22.0, 2cba0d0). The flags are opt-in
switches of `--sgs-momentum advection`, on every backend through the shared
kernel bodies; with them off, 0.22.0 is reproduced bit for bit
(determinism fingerprints at 1 and 4 threads; the ladder frame by frame,
`advection` in the default and in file cell order, `none` in file order).

- `--sgs-mom-inflow speedcap`: the `speedcap` prototype (§5), unchanged.
- `--sgs-mom-dt area`: the time step's face speed from the kernel's flow
  area A* of the last step's pass A0, carried from step to step (and in
  checkpoints, `/state/face_Astar`), instead of the prototype's extra A0
  pass before the time step. The chute is 0.293 m at Courant 0.5 (the
  prototype: 0.295 m).
- `--sgs-mom-residence on|C`: Δt ≤ C·courant·V/min(I, O) per cell. Two
  guards were needed. (1) Films: cells with less than 5 cm of water over
  their wetted area are not limited. Without it, `channel_jump` took 69 373
  steps (Δt 0.05 s): a block at the chute's foot crossed by a thin sheet
  holds about I·Δt whatever Δt is. (2) A cap: each cell's residence rate at
  most twice its own CFL rate (`SGS_RES_CAP`). Without it, at Carlisle,
  sub-grid streams across sloping 22 m cells (level-pool volumes of a few m³
  against throughflows of a few m³/s, V/Q of 1–2 s, `wfrac` 0.02–0.1) held
  Δt at its 0.1 s floor: 102 000 steps to reach 2.9 h, against about 9 000
  for `advection` (`test/wp1_runs/wps11/scr/res_carl.jl`). C = 1: with C = 2
  (Q·Δt ≤ V at Courant 0.5) the limiter still sets the chute (0.342 m).

The ladder (25 m pixel tables; the cases' own metrics) is in HYDRAULICS
§9.8. In short: `speedcap` moves only the oblique and A5 strip cases (45°
+0.075 m, 26.565° +0.285 m, A5 strip −0.253 m / 3.62 m²/m); `dt area` and
the residence limit move only the chute (0.293 / 0.285 m at Courant 0.5,
0.285 m at 0.35; the toe 425.7–426.1 m); everything else stays within its
mark and `sgs_pool` at rest to 0.1 mm (pixel tables).

Carlisle (`carlisle_peak` A5 res-18 SGS mesh, GPU, Float64; against
`carlisle_peak_fine`'s 5 m runs, table in HYDRAULICS §9.8) answers the
question left open in §7: `speedcap` gives back 1–2% of the stored volume
`advection` gained (0.847 of 5 m SWE at 55.5 h against 0.855; `none`
0.735), inside the grid-alignment envelope; `dt area` and the residence
limit do not move it (0.854, 0.857). The steps are 1.09 (`speedcap`), 1.05
(`dt area`), 1.80 (residence) and 2.41 (all three) times `advection`'s.
`carlisle_peak_fine` was not rerun (its 5 m runs are the references).
