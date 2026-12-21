# SGS crossing points: table layout 5 and `--sgs-mom-inflow crossing` (2026-12-21)

Plan: `FloodA5_SGS_GPU_Momentum_Plan_2026-12.md` (branch `plan-sgs-gpu` of
`projectinstructions`), item P4. Branch `wps17-sgs-crossing` from `main`
(0.23.1). Earlier diagnosis: `SGS_Momentum_Diagnosis_2026-12.md` (P3), whose
§9.8 summary in HYDRAULICS left the oblique channel at 26.565° at +0.285 m
with every 0.23.0 fix on and named "a crossing-point column in the face
tables" as the next step. This note is the design and the record of what was
tried. Status: implemented behind an opt-in flag; default results unchanged.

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
`test/diag_sgs_mom_ladder.jl`, tags `xpathF` and `xpath`; the 0.23.0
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
+1%): on the irregular pentagons the path line between the two cells' wet
centroids is not the channel's direction everywhere, $`w_p`$ exceeds the
face velocity, and the momentum branch gains head. This is the open
question of `crossing` (§8).

Carlisle: see §7.

## 6. Reduction to today's behaviour

- **Tables.** Layout-5 tables equal layout-4 tables in every layout-4
  column. Evidence: a branch-built mesh against a `main`-built one (the
  oblique channel's 26.565° 25 m pixel mesh and the A5 res-18 `sgs_strip`
  mesh): every layout-4 array identical. Layout-4 meshes still run every
  option except `crossing`, which refuses them, saying how to rebuild.
- **Kernel, flag off.** `crossing` is a run-time switch in the kernels'
  arguments (`mom_xc`, as `mom_cap`); off, the new arrays are not read and
  the code paths are those of 0.23.0. Evidence: §9.
- **`crossing` on aligned channels.** On a fully wet face pair ($`s = 1`$)
  $`w = w_n`$ as in every other option. On a flat bed the crossing point is
  the midpoint ($`\sigma = 0`$), and Perot is exact for uniform flow as
  before.

## 7. Carlisle

See the end of this note (§10) for the run, if made.

## 8. Open

- The A5 strip (§5). The likely remedy is the same idea one step further:
  the path direction from the crossing points of the cell's inflow and
  outflow faces (the channel's course through the cell) rather than from
  the wet centroids, which on irregular polygons need not lie on the
  channel. Not tried.
- The saw in $`u_f`$ remains (the cuts). A table-level remedy would make the
  cuts of an oblique channel consistent around a cell (the cut measured
  normal to the channel, not along the face), which changes $`A`$ and
  $`K`$ themselves: a layout and validation of its own.

## 9. Costs

See the end of this note (§10).
