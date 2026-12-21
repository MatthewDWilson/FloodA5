# SGS crossing points: table layout 5 and `--sgs-mom-inflow crossing` (2026-12-21)

Plan: `FloodA5_SGS_GPU_Momentum_Plan_2026-12.md` (branch `plan-sgs-gpu` of
`projectinstructions`), item P4. Branch `wps17-sgs-crossing` from `main`
(0.23.1). Earlier diagnosis: `SGS_Momentum_Diagnosis_2026-12.md` (P3), whose
§9.8 summary in HYDRAULICS left the oblique channel at 26.565° at +0.285 m
with every 0.23.0 fix on and named "a crossing-point column in the face
tables" as the next step. This note is the design and the record of what was
tried. Status: implemented behind an opt-in flag (`--sgs-mom-inflow crossing`);
default results unchanged bit for bit. It brings the 26.565° oblique channel
within its check (+0.285 → +0.055 m) but costs the A5 strip 0.13 m and, at
Carlisle, 13–17% of the storage and 4 times the steps (§5, §7): not ready
for natural A5 terrain.

Discussion and next steps (2026-12-22, with new diagnostics that revise the
reading of §5 and §7): [`SGS_Crossing_Point_Discussion_2026-12.md`](SGS_Crossing_Point_Discussion_2026-12.md).
Its §9 (second batch) has the factorial of `crossing`'s two halves, the
Carlisle runaway cells and the one-frame inflow variants N1a and N1b, run with
the prototype switch `FLOODA5_SGS_MOM_PROTO`. Its §10 (third batch, D3) traces
the shallow cells where the runaway starts and tries the critical-flow limit
and the cell velocity's cap.

## 1. What the column stores

A face table (layout 4) holds, at `SGS_FACE_LEVELS` = 64 levels
$`\eta_k`$, the flow area $`A`$, wetted width $`P`$, conveyance integral
$`K = \sum_p \Delta x\, h_p^{5/3}`$ and critical integral $`C`$ of the face's
profile of points $`p`$ ($`h_p = \max(\eta_k - z_p, 0)`$, a point conveying
only above its activation level). Layout 5 adds, per face and level, the
first moment of the conveyance along the face:

```math
X_k = \sum_p \Delta x\, \sigma_p\, h_p^{5/3}
```

with $`\sigma_p`$ the point's offset (m) from the side's midpoint along the
side's unit tangent $`\hat{\mathbf t}`$, and per face the tangent itself
(`sgs_face_tx`, `sgs_face_ty`: m east and m north). $`\hat{\mathbf t}`$ runs
from the (lon, lat)-lexicographically lower vertex to the higher, the
direction the profile is already sampled in so that both cells of a face
hold one table; the copy a cell takes from its neighbour carries $`X`$ and
$`\hat{\mathbf t}`$ with it. The **crossing point** of the face at level
$`\eta`$ is

```math
\mathbf x_f(\eta) = \mathbf x_{\text{mid}} + \sigma(\eta)\,\hat{\mathbf t}, \qquad \sigma = X/K,
```

$`X`$ and $`K`$ interpolated between levels as `face_apk` reads them (and
above the top level the top level's $`\sigma`$): where along the face it
conveys. For a sub-grid channel crossing the face, the channel; for a face
wet across a flat bed, the midpoint. `A5Grid.face_cross(table, slot, η)`
returns $`\sigma`$; 0 at or below the sill, without a table, and for tables
of layouts ≤ 4.

The column is built in the loop that builds $`K`$ (no other pass over the
DEM): the profile's points already carry their position along the side (on
sampled tables evenly spaced across the side, on pixel tables at the
pixels' own positions, `--sgs-sampling pixels`). The arithmetic of $`A`$,
$`P`$, $`K`$ and $`C`$ is unchanged (the $`h^{5/3}`$ term is bound to a
local before it is summed, the same floating-point operations), so layout-5
tables equal layout-4 tables in every layout-4 column, bit for bit (§6).

## 2. How the momentum terms use it

Only the momentum terms of `--sgs-momentum advection` read it, and only
under `--sgs-mom-inflow crossing`. The R–A update, $`A^* = a_p A`$,
$`L^*`$, the critical-flow limit and the time step are untouched.

1. **Perot lever arms at the crossing points.** Each cell's velocity is
   Perot's $`\bar{\mathbf u} = \sum_k \mathbf r_k Q_k^{\text{out}}/V`$
   (HYDRAULICS §9.8). The lever arm of each side becomes its crossing point
   less the cell centre,
   $`\mathbf r_k = (\mathbf x_{\text{mid},k} - \mathbf x_c) + \sigma_k \hat{\mathbf t}_k`$,
   in place of the move along the side to the wet centroid's level. A
   channel that enters a cell near one corner and leaves near the next is
   then weighted where it actually flows.
2. **Inflow velocity along the flow path.** On faces a sub-grid channel
   crosses (flow-path blend $`s < 1`$, §9.2), the inflow velocity is
   projected on the flow path's direction $`\hat{\mathbf p}`$ (the line
   from cell $`i`$'s wet centroid to cell $`j`$'s at the face's flow level,
   the line `_sgs_path` already takes $`a_p`$ and $`L_g`$ from) instead of
   on the face normal:

   ```math
   w = s\,w_n + (1 - s)\max\!\big(w_p,\ \min(w_s, \lvert u_f \rvert)\big), \qquad
   w_p = \max\!\big(0, -\mathrm{sign}(Q)\,\mathbf M_c \cdot \hat{\mathbf p} / \Phi_c\big)
   ```

   with $`w_n`$ the projection on the normal (`projection`) and
   $`w_s`$ the inflow faces' own speed (`speedcap`). Unlike `speedcap`,
   $`w_p`$ is not capped at the face's own velocity: where the channel's
   inflow runs faster along its course than the face's $`Q/A^*`$, the
   momentum branch pulls the face towards it.

Both are needed: with the crossing-point Perot velocities alone and the
`speedcap` inflow, 26.565° stays at +0.253 m (§4).

## 3. Why the oblique channel lost head, and what the column changes

The P3 diagnosis split the oblique-channel loss into the staircase turn
(the inflow projected on each face's normal: removed by `speedcap`) and a
remainder at 26.565° (+0.285 m): the face velocity $`u_f = Q/(a_p A)`$
saws along a uniform channel, 0.73–1.48 m/s against the channel's 1.13 m/s.
This work found where the saw comes from:

- **Not $`a_p`$.** Taking $`a_p`$ and $`L`$ from the exact channel
  direction (a prototype that knew the angle) made it worse: +0.368 m with
  `advection` and every fix, +0.221 m with `none` (+0.082 with the
  centroid line). The saw stayed.
- **The faces' cuts.** On pixel tables an oblique channel crosses each
  face as a staircase of whole pixels: the face's profile sees the channel
  as wide as its pixels on that side happen to be. At 26.565° the x-faces'
  cuts are 15 m wide (17.6 m across the true channel) and the y-faces' 20 m
  (35 m): the cuts are not consistent with each other around a cell (one
  corner cell takes the flow in through 2.6 units of $`K`$ and out through
  4.9). The flow splits between the parallel staircase paths in the
  model's own way, and every local velocity saws with it. The existing
  centroid-line $`a_p`$ (0.83–0.95) partly compensates the narrow cuts.
- **Where the velocity is measured.** With wet-centroid lever arms the
  Perot speeds of the cells along the channel saw from 0.97 to 1.88 m/s;
  with the crossing points the cells the channel crosses fully run at
  1.17–1.21 m/s (channel 1.13), the corner cells it clips at 0.64–0.98.
- **What is compared with what.** The energy branch compares $`u_f`$ with
  $`w`$. $`w`$ projected on the face normal is in the face's frame; the
  channel's speed is along the channel. Projected on the flow path, $`w`$
  follows the channel's speed, so the branch stops charging the velocity
  head of turns and of the saw, and where $`u_f`$ falls below the channel's
  speed (a wide cut) the momentum branch pulls it back up.

The column does not remove the saw in $`u_f`$ (that is in the cuts, which
are the tables' geometry). It removes most of what the momentum terms
charged for it. The remainder, and the A5 strip (§5), are open.

## 4. Variants tried (oblique channel, 25 m blocks on pixel tables, `advection` + `--sgs-mom-dt area --sgs-mom-residence on`; mean level − analytic over s = 400–1000 m, check ±0.10 m)

| variant | 0° | 26.565° | 45° |
|---|---|---|---|
| `speedcap` (0.23.0) | −0.031 | +0.285 | +0.075 |
| $`a_p`$, $`L`$ from the exact channel direction (prototype) | | +0.368 | |
| $`w = u_f \lvert \bar{\mathbf u}_{\text{up}} \rvert / \lvert \bar{\mathbf u}_{\text{down}} \rvert`$, crossing Perot | −0.029 | −0.229 | −0.123 |
| crossing Perot, `speedcap` inflow | −0.031 | +0.253 | +0.075 |
| … and a symmetric energy form on channel faces | −0.031 | +0.251 | +0.078 |
| crossing Perot, $`w`$ on the normal over $`a_p`$ ($`w_n/a_p`$, capped at $`\lvert \mathbf M \rvert/\Phi`$) | −0.031 | +0.301 | +0.231 |
| crossing Perot, $`w_p`$ capped at $`\lvert u_f \rvert`$ | −0.031 | +0.170 | +0.051 |
| **crossing Perot, $`w_p`$ uncapped (`crossing`)** | **−0.031** | **+0.055** | **−0.073** |

The symmetric energy form did nothing because the `speedcap` cap at
$`u_f`$ neutralises it. The capped $`w_p`$ never lets the momentum branch
accelerate a face and so only removes losses: not enough at 26.565°. The
$`w_n/a_p`$ variant puts the face's inflow in the same frame as
$`u_f = Q/(a_p A)`$ but brings back the staircase turn.

## 5. Results (`crossing` with `--sgs-mom-dt area --sgs-mom-residence on`)

25 m SGS on pixel tables, the cases' own metrics (runs by
`test/diag_sgs_mom_ladder.jl` with `--sgs-mom-inflow crossing --sgs-mom-dt
area --sgs-mom-residence on`, tag `final` on the branch's code; the 0.23.0
column is HYDRAULICS §9.8's "all three"):

| metric (mark) | 0.23.0 all three | `crossing` | capped $`w_p`$ (not adopted) |
|---|---|---|---|
| constriction, level − Borda (±0.05 m) | +0.018 | +0.020 | +0.015 |
| transition drawdown (−0.455 ±0.05 m) / above − Borda (±0.05 m) | −0.405 / −0.007 | −0.402 / −0.010 | −0.402 / −0.010 |
| jump chute depth, Courant 0.5 (0.300 m ±10%) | 0.285 | 0.285 | 0.285 |
| jump toe (404.5 ±25 m) / below toe − 1-D (±0.10 m) | 426.0 / −0.071 | 426.0 / −0.071 | 426.0 / −0.071 |
| Stoker plateau / bore at 120 s; Ritter 0.1 m front | 1.115 / 496.6; 576.3 | same | same |
| oblique 0° / 26.565° / 45° (±0.10 m) | −0.031 / **+0.285** / +0.075 | −0.031 / +0.055 / −0.073 | −0.031 / **+0.170** / +0.051 |
| A5 strip q3 δ (−0.267 m) / storage (3.57 m²/m) | −0.254 / 3.62 | **−0.381 / 2.97** | −0.291 / 3.43 |
| Cartesian strip q3 δ (−0.279 m aligned) | −0.279 | −0.279 | −0.279 |
| `sgs_pool` at rest, pixel / bilinear tables | 0.10 / 2.37 mm | 0.10 / 2.37 mm | 0.10 / 2.37 mm |

The channels aligned with the cells (constriction, transition, jump, dam
break, the Cartesian strip) are unchanged or within 3 mm: their faces are
fully wet pairs or their crossing points sit on the axis. At 26.565° the
oblique channel passes the case's check; 0° is unchanged and 45° moves from
+0.075 to −0.073 m. **On the A5 res-18 strip the channel now stands 0.11 m
below the analytic level and stores 17% too little** (0.23.0 −0.254 m,
+1%), and it takes 1.34 times the steps (45 373 against 33 858): on the
irregular pentagons the path line between the two cells' wet centroids is
not the channel's direction everywhere, $`w_p`$ exceeds the face velocity,
and the momentum branch accelerates the flow. The capped variant keeps the
strip (−0.291 m, 3.43 m²/m) but leaves 26.565° outside the check.
(Revised 2026-12-22: the path line is within 3° of the channel on the
median face; what is measured instead is an inflow velocity above the face
velocity even at the right level, mostly from mixing two frames: see the
discussion document, §4.)

## 6. Reduction to today's behaviour

- **Tables.** Layout-5 tables equal layout-4 tables in every layout-4
  column, bit for bit: meshes built by this branch against the same meshes
  built by `main` (0.23.1, a detached worktree) — the 26.565° oblique
  channel's 25 m pixel mesh, the A5 res-18 `sgs_strip` mesh and the
  Carlisle A5 res-18 SGS mesh (29 902 cells): identical elevations and
  identical `sgs_*` arrays, only `sgs_layout` (4 → 5) and the three new
  columns differ. Layout-4 meshes still run every option except
  `crossing`, which refuses them, saying how to rebuild.
- **Kernel, flag off.** `crossing` is a run-time switch in the kernels'
  arguments (`mom_xc`, as `mom_cap`); off, the new arrays are not read and
  the code paths are those of 0.23.0. Evidence, frame by frame, every
  output variable, `--no-prep`, branch against `main`: the oblique channel
  at 26.565° (3600 s) with `none`, `advection` and
  `advection` + `speedcap` + `dt area` + `residence on`, on the CPU and on
  the GPU in Float64 and in Float32; the A5 strip (7200 s) with `none` and with the three
  fixes; and the branch on the layout-4 meshes `main` built (oblique, A5
  strip, three fixes): all identical. In the tests (M11): a layout-5 mesh
  and the same mesh with the column removed give the same run bit for bit
  under `none`, `advection` and the three fixes.
- **`crossing` on aligned channels.** On a fully wet face pair ($`s = 1`$)
  $`w = w_n`$ as in every other option. On a flat bed the crossing point is
  the midpoint ($`\sigma = 0`$), and Perot is exact for uniform flow as
  before.

## 7. Carlisle (A5 res 18, ~22 m, 29 902 cells; the inflows only; flags as §5)

Not run to the peak. With `crossing` the GPU run (Float64) took time steps
of 0.14–0.18 s where `speedcap` took 0.53–0.68 s, about 4 times the steps,
which put the 55.5 h event out of reach in this session; it was stopped at
t = 17 400 s. A CPU run of the first 18 000 s repeats it (103 018 steps
against `speedcap`'s 27 433; 1 036 100 m³ at 17 997 s). Early in the event,
on the same layout-5 mesh (`speedcap` and `crossing` from the GPU runs, the
capped variant on the CPU from a prototype switch, not in the branch):

| t (s) | `speedcap`: Δt / storage (m³) | `crossing`: Δt / storage | capped $`w_p`$: Δt / storage |
|---|---|---|---|
| ≈ 2 100 | 0.66 s / 372 400 | 0.14 s / 342 900 (t = 2 026) | 0.43 s / 371 900 |
| ≈ 5 800 | 0.53 s / 898 800 | 0.18 s / 783 900 | 0.52 s / 860 400 (t = 5 958) |
| ≈ 9 600 | 0.61 s / 1 065 200 | 0.15 s / 887 600 (t = 9 526) | 0.43 s / 967 700 (t = 9 386) |
| ≈ 13 200 | 0.68 s / 1 151 200 | 0.17 s / 959 000 | 0.60 s / 1 046 000 (t = 13 345) |
| ≈ 17 300 | 0.62 s / 1 239 000 (t = 17 123) | 0.18 s / 1 030 600 (t = 17 423) | 0.61 s / 1 122 300 (t = 17 455) |

`crossing` stores 13–17% less than `speedcap` through these 5 h and the
capped variant 9–10% less (36 051 steps to 18 000 s against 27 433). At
the peak, 0.23.0's `speedcap` already stores 0.83–0.85 of the 5 m SWE
benchmark (HYDRAULICS §9.8); less storage moves further from it. Both
variants share the crossing-point Perot velocities, so part of the loss is
there; the uncapped inflow adds the rest and the short time step (faster
flow everywhere on the sub-grid streams, and with it the residence and
speed limits). **As it stands `crossing` is not an improvement on natural
A5 terrain**; it is the right direction only on Cartesian staircases.

**Backends** (oblique channel 26.565°, 3600 s, `crossing` with the two
other fixes): `--backend ka-cpu` equals the CPU threads bit for bit; the
GPU in Float64 agrees to $`7 \cdot 10^{-15}`$ m in depth and in Float32 to
$`6 \cdot 10^{-7}`$ m (`ka-cpu` Float32 $`7 \cdot 10^{-7}`$ m), all with the
CPU's 2 822 steps and conservation errors below $`4 \cdot 10^{-15}`$ of the
volume added. A first prototype read its variant switch from a host global
inside the kernel and failed on the GPU with an illegal address; the
branch has no such switch.

## 8. Open

- Superseded in part by the discussion document (§6 there): the next steps
  are ordered there, with the diagnostics behind them.
- The A5 strip and Carlisle (§5, §7). A likely next step is the same idea
  one step further: the path direction from the crossing points of the
  cell's inflow and outflow faces (the channel's course through the cell)
  rather than from the wet centroids, which on irregular polygons need not
  lie on the channel; and a check of the crossing-point Perot velocities on
  their own at Carlisle. Not tried.
- The saw in $`u_f`$ remains (the cuts). A table-level remedy would make the
  cuts of an oblique channel consistent around a cell (the cut measured
  normal to the channel, not along the face), which changes $`A`$ and
  $`K`$ themselves: a layout and validation of its own.

## 9. Costs

- **Tables.** One more NF × n_slots array per cell and two n_slots arrays:
  mesh files grow by 12–23% (oblique 25 m pixel mesh 6.46 → 7.24 MB, A5
  strip 9.08 → 11.13 MB, Carlisle A5 res 18 368 → 446 MB), and the SGS
  tables in memory (and on a device) by about a quarter. Build time: no
  measurable change (the column is summed in the loop that sums $`K`$;
  Carlisle's tables took 259 s on the branch and 356–439 s on `main` under
  other load).
- **Step.** `crossing` adds one `face_cross` lookup and a normalisation per
  wet face (A0) and a dot product per face term; the Perot pass is
  unchanged in cost. Measured in one process, alternating, 4 threads on a
  Xeon E-2278G shared with other runs (`test/wp1_runs/wps17/scr/bench.jl`, not
  committed): oblique 26.565° 0.61–0.74 ms a step with `speedcap`, 0.64–0.88
  with `crossing`; A5 strip 0.57–0.59 against 0.57–0.59. Within the noise,
  at most about 5% a step.
- **Steps.** The time step is unchanged in form, but the flow it sees is
  not: oblique 26.565° 9 549 steps (`speedcap` 9 540), 45° 10 352 (9 846),
  0° 6 820 (6 405); the A5 strip 1.34 times; Carlisle about 4 times (§7).

## 10. Tests (M11 in `test/test_sgs_momentum.jl`)

- The column by hand: $`X`$ and $`K`$ of `face_table_from_profile` at every
  level, the other outputs independent of the offsets, `face_cross` at,
  between and above the levels and 0 below the sill; layout-4 tables (the
  14-argument form) cross at the midpoint.
- A synthetic oblique channel (6 m wide at 26.565°, 2 m pixels) across a
  hexagon mesh with sampled tables: where a face is crossed whole at the
  channel's bed, the crossing point lies within 1 m of the axis (0.39 m at
  worst); faces the channel misses convey nothing; both cells of a face
  hold one table; the tangent runs along the side.
- Flag off: the layout-5 mesh and the same mesh with the column removed
  run bit for bit alike under `none`, `advection` and the three 0.23.0
  fixes.
- `crossing` on: `ka-cpu` = CPU threads bit for bit (flow path at the face
  and at the cell level); it changes the run and conserves mass; the path
  directions are unit vectors and the crossing points lie on their faces;
  the GPU agrees to $`10^{-9}`$ (with `FLOODA5_TEST_GPU=1`).
- The command line: the option recorded, `--rerun` and `--restart` bit for
  bit, a restart may not change it, `ka-cpu` frame for frame, Float32 runs
  and conserves; a layout-4 mesh is refused with how to rebuild it, and
  runs `speedcap` as the layout-5 mesh does.
- The 26.565° oblique channel (the case's generator, 25 m pixel tables,
  5400 s): `crossing` within the case's 0.10 m check.
- `test/test_sgs_general.jl` S1, S8, S9: layout 5 (and in S1 the new
  columns' shapes).
