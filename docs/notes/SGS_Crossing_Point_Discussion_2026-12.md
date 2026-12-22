# SGS crossing points: what goes wrong, and what to try next (discussion, 2026-12-22)

A basis for deciding the next step on SGS momentum for channels that run
oblique to the cells. Branch `wps17-sgs-crossing`. The design, the
implementation and the full record of runs are in the companion note,
[`SGS_Crossing_Point_2026-12.md`](SGS_Crossing_Point_2026-12.md), which this
document does not repeat. The scheme as released is in `docs/HYDRAULICS.md` §9.8.

`--sgs-mom-inflow crossing` exists on this branch, is off by default (every
other option is bit-identical to `main`), and is not ready for release, not
even as an experimental option. This document explains why. §4 adds new
diagnostics, run for this document, that change the explanation the
companion note gave.

Each statement below is marked as **measured** (a number from a run, with its
command in §7 or §9.7) or **interpretation** (a reading of those numbers that
still needs a test).

**Second batch (2026-12-22, later the same day).** After the first version of
this document, D1, D2 and N1 of §6 were run. Their results are in §9. The
summary, §3's caveat, §4.3, §4.4, §6 and §8 are revised in their light. Each
revision is marked *[second batch]*, and the first version's text is kept
where the revision only adds to it. §1, §2, §4.1, §4.2 and §5 are unchanged.

**Third batch (2026-12-22, D3).** §10 traces, step by step, the shallow
cells where `crossing`'s runaway at Carlisle starts. It tries three more
prototype bits: the critical-flow limit at the still-water level, the same
limit with the approach velocity head only, and the cell velocity capped at
its fastest face. The summary, §6 and §8 gain *[third batch]* blocks; the
earlier text is kept. §9 is unchanged except for pointers to §10.

**Fourth batch (2026-12-23).** An independent review of SGS momentum set
four tests with predictions; §11 runs them (branch `wps19-sgs-evidence`).
The summary gains a *[fourth batch]* block; the rest is unchanged.

## Summary

*[fourth batch]* What the review's tests established (§11):
- **The 26.6° oblique failure goes once the channel is sub-grid.** With
  blocks of 50 m and 75 m (channel width over block 0.3 and 0.2) `speedcap`
  stands +0.064 and +0.080 m above the analytic level, against +0.285 m on
  25 m blocks, where the channel's cut on a y-face (33.5 m) is longer than
  the face. `none` agrees within 0.012 m. The y-face $`a_p`$ falls from 0.81
  to 0.59 and 0.50 ($`\cos\varphi`$ 0.447). 45° drifts up to +0.106 m at
  75 m, under `none` too. **Measured.** N6 is not justified by this.
  **Interpretation.**
- **An energy bound on the momentum form (bit 128) fails the ladder.** It slows
  the dam-break fronts (Ritter 576 → 400 m, exact 706), moves
  `channel_constriction` by +0.031 m, and at Carlisle gives 11% more steps
  and a fast cell. **Measured.**
- **The area inconsistency F6 (bit 256) is real but small.** It leaves
  steady cases and the dam breaks as they were (bit-identical on the flat
  beds), so it is not why the Ritter front runs short. **Measured.**
- **The Perot cap at the fastest face in partly wet cells only (bit 512)
  works.** Bit 32 fails the uniform-flow tests by 12–14% on three mesh
  families. 512 passes them, changes no ladder case, and at Carlisle takes
  5.8% fewer steps than `speedcap` with no cell above 3 m/s. **Measured.**

*[third batch]* What D3 established (§10):
- **Partly wet cells on steep beds have Perot velocities far above their
  faces' speeds, under both `crossing` and `speedcap`.** On the traced chain the Perot speed
  about the wet centroid is 3–45 m/s, against faces of 0–2.5 m/s, and the
  cap at twice the fastest face binds. In a census of flowing cells the cap
  binds in 27% of those less than a quarter wet under `crossing` (`speedcap`
  22%), and in 3% (0%) of those more than 60% wet. **Measured.** It is not
  a loop within one cell: the traced cell's net flux stays small while its
  Perot speed stays at 30–35 m/s. The level-pool volume of a steep cell is a
  pond at its low side, not the water running across it, and the Perot
  velocity divides the whole cell's momentum flux by that pond.
  **Interpretation.**
- **`crossing` passes that speed on.** The capped cell velocity becomes the
  next face's inflow velocity $`w`$: 4.4–7.8 m/s on faces whose own speed is
  0–2.5 m/s. There the momentum term accelerates the flow at 1.9–15 m/s²,
  against a pressure gradient of 0.06–0.50 m/s². By 600 s, 395 cells have
  passed 3 m/s (`speedcap`: 67). **Measured.** The runaway is a cascade down
  the wetting fronts, from a capped cell to a face to the next shallow cell.
  **Interpretation.** Under `speedcap` the same cells exist, but $`w`$ is
  capped at the face's speed and its fast faces decelerate (momentum term
  −0.10 m/s², median). **Measured.**
- **The critical-flow limit as written for momentum does not bound it.** It
  holds 2% of the traced face-steps under either option, and switching it
  off changes Carlisle little (`crossing`: storage −1.7%, steps +1%).
  Leaving the face's own velocity head out of the limit (bit 64) does not
  stop the runaway either (3.93 times `speedcap`'s steps), and it holds
  `channel_jump`'s chute back part of the way (depth 0.84 m against the
  1-D 0.30 m). At the still-water level (bit 16) the runaway does not
  start: 0.84 times the steps, storage −0.5%. But that limit holds back `channel_jump`'s
  supercritical chute, and no jump forms, under both schemes. **Measured.**
- **Capping the cell velocity at its fastest face, not twice it** (bit 32),
  removes most of the runaway: 1.15 times `speedcap`'s steps, storage
  −0.8%, one cell still at 19 m/s. It moves no ladder case by more than
  0.016 m and leaves the strip 0.11 m low. **Measured.**
- **Next** (§6, re-ranked again): the cell velocity of a partly wet cell
  needs a bound before any inflow velocity is built from it (bit 32 is the
  cheapest so far). The critical limit's energy level under momentum needs a
  form that bounds a face accelerated by $`w > u_f`$ but lets a genuine
  chute through. `crossing` stays unreleased.

*[second batch]* What the second batch established (§9):
- **Removing the frame mixing restores the A5 strip, and removes the oblique
  gain.** Variant N1b builds the inflow velocity only from the inflow faces'
  own speeds, each along its flow path. The strip comes to −0.262 m against
  −0.267 analytic, storing 3.57 m²/m against 3.57. **Measured.** The 26.6°
  channel goes back to +0.250 m, close to `speedcap`'s +0.285. **Measured.**
  So `crossing`'s +0.055 m was almost all compensation: the excess speed of
  §4.3 offset a loss that is still there. **Interpretation**, strongly
  supported: N1b differs from `crossing` only in the inflow momentum it
  projects.
- **The two halves of `crossing` interact.** Each half alone keeps the strip
  within 0.03 m (crossing lever arms with `speedcap`'s inflow: −0.286;
  the 0.23.0 lever arms with the uncapped inflow: −0.292). Together they give
  −0.381. **Measured.**
- **At Carlisle, both halves contribute to the runaway, and the cell
  velocities are its source.** Time steps relative to `speedcap`'s: 1.48×
  with the crossing lever arms alone, 1.71× with the uncapped inflow alone,
  3.64× with both. **Measured.** On the runaway faces the upstream cells'
  Perot velocities alone already exceed the face speeds (median
  $`w(\bar{\mathbf u}_b)/u_f`$ 1.38). The momentum term there is 3.5 times
  the pressure gradient (median). **Measured.** It is the forcing of §4.3,
  but its source is a different one: the cell velocities, not the mixing of
  frames. **Interpretation.**
- **N1 is not a release candidate.** N1b fixes the strip but not the 26.6°
  channel. It moves `channel_constriction` to +0.086 m against Borda, outside
  the ±0.05 m mark. At Carlisle it leaves one cell at 24 m/s.
  N1a (the cells' velocities alone) breaks `channel_jump` and runs away at
  Carlisle. **Measured.** Both stay a prototype switch.
- **Next** (§6, re-ranked): do not release `crossing`. The 26.6° loss is still
  there and belongs to the cuts (N6) or to a consistent speed along the
  channel's course for both $`u`$ and $`w`$ (N2, revised). The cell
  velocities in shallow cells need a bound of their own before any uncapped
  inflow is tried again (new D3).

The first version's summary follows unchanged; the points it left open are
answered above.

- **The problem.** On an SGS face that a sub-grid channel crosses at an angle,
  the momentum terms took the upstream water's velocity projected on the
  face normal. A straight channel was charged the velocity head of a turn at
  every face of its staircase. The 0.23.0 fix (`speedcap`) removed most of
  that. A 1:2 (26.6°) channel on 25 m Cartesian cells still stood
  +0.285 m above its analytic level; the check is ±0.10 m.
- **What `crossing` does.** Each face table gets one more column, from which
  the point where the channel crosses the face is found. The cell
  velocities are taken at those points. The inflow velocity is projected on
  the flow path between the two cells, not on the face normal, and is not
  capped at the face's speed. The 26.6° channel comes to +0.055 m.
- **What goes wrong.**
  - The aligned A5 strip ends 0.11 m too low, and stores 17% too little.
  - At Carlisle (A5 res 18) the time step is a quarter of `speedcap`'s, and
    the domain holds 13–17% less water.
- **New measurement 1: the direction is not the main problem.** The companion
  note blamed the direction of the flow path. On the A5 strip, however, that
  direction is within 3° of the channel (median), and within 12° on nine
  faces in ten. **Measured.**
- **New measurement 2: an excess speed acts as a forcing.** The inflow
  velocity `crossing` uses is larger than the face velocity, even on a state
  that is already at the right level. Evaluated on `speedcap`'s end state
  (near the analytic level), `crossing`'s $`w_p`$ exceeds the face velocity
  by 10% (median, 239 of 370 channel faces above 5%). In steady uniform flow
  the two should be equal. The surplus acts as a forward force, so the flow
  runs faster and shallower. **Measured.**
- **Where the excess comes from.** Most of it is the way the inflow velocity
  is assembled: its normal part is the inflow face's speed along the flow
  path, and its tangential part is the upstream cell's. That is two frames
  in one vector (Figure 5). The rest is on faces nearly parallel to the
  channel. **Measured split; the cause is an interpretation.**
- **Carlisle.** About 40 cells on shallow sub-grid streams run away, at
  10–47 m/s against `speedcap`'s 2.8 m/s maximum, and set the time step.
  **Measured.**
- **The oblique gain may be partly compensation.** The same excess is present
  on the Cartesian oblique channel (median 1.06 at its end state). Part of the
  gain at 26.6° may therefore be this force offsetting the remaining loss,
  rather than the loss being removed. **Interpretation.**
- **What to try first** (§6):
  - two cheap variants that remove the excess at its source: a
    frame-consistent inflow velocity, and a continuity bound on it;
  - a factorial run that separates the two halves of `crossing`;
  - an oblique-channel test bed on irregular meshes.
  Direction fixes (a channel axis from the crossing points, or stored in
  the table) come later: on the evidence so far they address the smaller
  error.

## 1. The problem: head lost on channels oblique to the cells

Under `--sgs-momentum advection` each SGS face carries the momentum terms in
the upwind form of Stelling & Duinmeijer (2003), in face velocity
(HYDRAULICS §9.8). The terms work with three quantities:
- $`u`$: the face velocity along its normal;
- $`w`$: the speed of the water entering the upstream cell, along the face;
- $`\Phi_c`$: the discharge into the upstream cell $`c`$, with
  $`V_u`$ the face's momentum volume.

Where the flow expands ($`u < w`$), the momentum form pulls the face towards $`w`$:

```math
V_u \frac{du}{dt} = \Phi_c\,(w - u)
```

Where it contracts ($`u > w`$), the energy form charges the velocity head it gains:

```math
\frac{du}{dt} = -\frac{u\,u_f - w^2}{2 L^*}
```

The terms vanish in steady uniform flow only if $`w = u`$ on every face.

On a sub-grid channel that crosses the cells obliquely (Figure 1), two things
break that:

1. **The projection.** Until 0.23.0, $`w`$ was the inflow velocity projected
   on the face normal: $`w = U\cos\varphi`$ for a channel speed $`U`$ at angle
   $`\varphi`$ to the normal. On a 1:2 channel, $`\varphi`$ is 26.6° at one
   face and 63.4° at the next. The energy form charged a turn the straight
   channel never makes. `speedcap` (0.23.0) lifts $`w`$ towards the inflow
   faces' own speeds, but never above the face's own $`u_f`$. That removes
   the turn charge without ever accelerating a face.
2. **The cuts.** The face's flow area follows the channel's cut along the
   face: about $`1.12W`$ on the x-faces and $`2.24W`$ on the y-faces, and
   whole pixels on pixel tables. So $`u_f = Q/(a_p A)`$ saws along a
   uniform channel (0.73–1.48 m/s against 1.13 m/s; P3 diagnosis). The flow
   path factor $`a_p`$ compensates only partly.

![The staircase of a 26.6° channel on 25 m cells](img/crossing_fig1_staircase.svg)

*Figure 1. A sub-grid channel at 26.6° leaves its cells alternately through
x-faces and y-faces. Projected on each face's normal, the inflow velocity is
$`0.89U`$ or $`0.45U`$, and the face's cut is 1.12 or 2.24 times the
channel's width.*

With `speedcap` and its two companions (`--sgs-mom-dt area`,
`--sgs-mom-residence on`), the oblique case stands at:

| angle | 0° | 26.565° | 45° |
|---|---|---|---|
| level − analytic (m) | −0.031 | **+0.285** | +0.075 |

The case's check is ±0.10 m. **Measured** (HYDRAULICS §9.8).

## 2. What `crossing` changes

Table layout 5 adds a column to every face table: the first moment of the
conveyance along the face,

```math
X_k = \sum_p \Delta x\,\sigma_p\,h_p^{5/3},
```

with $`\sigma_p`$ each profile point's offset from the side midpoint along
the side. Its ratio to the conveyance, $`\sigma = X/K`$, is where along the
face the water conveys: the **crossing point**. On a flat bed it is the
midpoint; where a sub-grid channel crosses, it is the channel. The
column is built in the loop that builds $`K`$, and leaves the other columns
bit-identical. `--sgs-mom-inflow crossing` then changes two things (Figure 2):

1. **Cell velocities.** The Perot velocity of a cell,
   $`\bar{\mathbf u} = \sum_k \mathbf r_k Q_k / V`$, takes its lever arms
   $`\mathbf r_k`$ to the crossing points. It previously took them to the
   side midpoints, moved towards the wet centroid.
2. **Inflow velocity.** On faces a sub-grid channel crosses (flow-path blend
   $`s < 1`$), the upstream cell's inflow momentum $`\mathbf M_c`$ is
   projected on the flow path $`\hat{\mathbf p}`$ (the line from cell
   $`i`$'s wet centroid to cell $`j`$'s) and is not capped at $`u_f`$:

```math
w = s\,w_n + (1 - s)\max\!\big(w_p,\ \min(w_s,\ \lvert u_f \rvert)\big), \qquad
w_p = \max\!\big(0,\ -\mathrm{sign}(Q)\,\mathbf M_c\cdot\hat{\mathbf p}/\Phi_c\big)
```

![What crossing changes on one pair of cells](img/crossing_fig2_cell.svg)

*Figure 2. A channel crossing two irregular cells. Open circles are side
midpoints and orange dots crossing points; σ is the offset between them along
the face. The lever arm of cell $`i`$ to the shared face moves from the
midpoint (grey, dashed) to the crossing point (orange). The inflow velocity
is projected on $`\hat{\mathbf p}`$, the line between the wet centroids
$`g_i`$ and $`g_j`$, instead of on $`\hat{\mathbf n}`$.*

## 3. Why it works on the Cartesian oblique channel

| angle | 0° | 26.565° | 45° |
|---|---|---|---|
| `speedcap` (0.23.0) | −0.031 | +0.285 | +0.075 |
| `crossing` | −0.031 | **+0.055** | −0.073 |

On 25 m cells of 5 m pixels the channel crosses most cells whole. Their wet
centroids lie on its axis, so $`\hat{\mathbf p}`$ is the channel's course to
within a few degrees (Figure 3), whatever the face's angle. **Measured** (the
companion note, §3):
- The cells' Perot speeds at the crossing points are 1.17–1.21 m/s in the
  cells the channel crosses whole. The channel's speed is 1.13 m/s; with
  the old lever arms they were 0.97–1.88 m/s.
- $`w`$ follows the channel's speed, so the energy form stops charging the
  saw in $`u_f`$.
- Where $`u_f`$ falls below the channel's speed (a wide cut), the uncapped
  $`w`$ pulls the face back up.
- Capping $`w_p`$ at $`u_f`$ keeps only the first of these, and reaches only
  +0.170 m.

![The Cartesian staircase: wet centroids on the axis](img/crossing_fig3_cartesian.svg)

*Figure 3. The same staircase with the wet centroids (green) and the flow
path at each face (purple). The labels give the angle of
$`\hat{\mathbf p}`$ to the channel.*

A caveat from §4.3, **measured**: at `crossing`'s own end state on this
channel, $`w_p/u_f`$ has a median of 1.06. Built from the upstream cells'
velocities alone, the ratio would be 0.99. Part of the gain at 26.6° may be
the excess of §4 offsetting a loss that is still there.
**Interpretation**; N1 in §6 tests it.

*[second batch]* Tested by N1b (§9.3), and it holds. Without the mixed
frames, crossing's lever arms and its uncapped projected inflow give +0.250 m
at 26.6°, against +0.055 for `crossing` and +0.285 for `speedcap`.
**Measured.** Nearly all of the gain was compensation.

## 4. Why it fails on the A5 strip and at Carlisle

### 4.1 What is measured

| run | `speedcap` | `crossing` | target |
|---|---|---|---|
| A5 strip q3: level δ (m) | −0.254 | −0.381 | −0.267 (analytic) |
| A5 strip q3: storage (m²/m) | 3.62 | 2.97 | 3.57 |
| A5 strip q3: steps to 8 h | 33 858 | 45 373 | |
| Carlisle A5 res 18, storage at 17 400 s (m³) | 1 239 000 | 1 030 600 | |
| Carlisle: time step | 0.53–0.68 s | 0.14–0.18 s | |

The `sgs_strip` case is a straight 5 m × 1 m channel along x (east) in a
sloping flume. On the A5 res-18 mesh (~22 m pentagons) the channel is
aligned with the domain, but the cells and their faces are not. Everything
else on the ladder is unchanged (the companion note, §5).

### 4.2 The first hypothesis: the flow path is not the channel's course

The companion note's reading was that on irregular polygons the line between
wet centroids is not the channel's course. The inflow velocity, projected on
it, then misses. This was tested on the strip's end state with `crossing`, on
the 88 sub-grid channel faces of the measuring reach (x = 1000–2000 m).
**Measured**:

| quantity on the channel faces | median | p10 | p90 | max |
|---|---|---|---|---|
| angle of $`\hat{\mathbf n}`$ to the channel (°) | 24.4 | 2.1 | 41.1 | 76.6 |
| angle of $`\hat{\mathbf p}`$ to the channel (°) | 3.2 | 0.3 | 11.8 | 25.4 |
| angle of the course through the upstream cell, from its inflow to its outflow crossing points (°) | 0.1 | 0.0 | 0.4 | 2.3 |
| crossing point's distance from the axis (m; channel ±2.5) | 0.01 | 0.00 | 1.56 | 2.20 |

The flow path is close to the channel's course. A projection error of
3–12° changes $`w`$ by 0.2–2%, far less than the 15–20% speed-up seen at the
end of the run (below). The course drawn through the crossing points is
better still (0.1°). The crossing points themselves sit on the channel.
**Conclusion: direction is a minor part of the failure on the strip.**
Whether that holds on Carlisle's natural channels, which bend, is not
measured.

### 4.3 What is measured instead: the inflow speed exceeds the face speed

At the end of the `crossing` run the flow in the reach runs at
$`u_f`$ ≈ 0.97 m/s (median). The analytic channel speed at normal depth is
0.82 m/s, and `speedcap` gives 0.81. The channel stands 0.11 m lower.
Over all 370 channel faces of the strip, and on two states. **Measured**:

| on the channel faces | `speedcap` end state, `crossing`'s terms evaluated on it | `crossing` end state |
|---|---|---|
| $`u_f`$ (m/s), median | 0.809 | 0.973 |
| $`w_p / u_f`$, median (p90) | **1.104** (1.58) | **1.113** (1.55) |
| faces with $`w_p > 1.05\,u_f`$ | 239 of 370 | 245 of 370 |
| the same ratio with the upstream cells' velocities alone, $`(\sum \lvert Q \rvert\,\bar{\mathbf u}_b)\cdot\hat{\mathbf p}/\Phi_c`$, over $`u_f`$ | 1.029 (1.95) | 1.042 (1.99) |
| prediction from the inflow faces' angle α, $`\cos\alpha + \sin^2\alpha`$, median (p90) | 1.081 (1.19) | 1.081 (1.19) |

The first column is the key one. Take `speedcap`'s end state, which is within
1.3 cm of the analytic level, and evaluate `crossing`'s passes A0–A2 on it:
$`w_p`$ already exceeds $`u_f`$ by 10% on the median face. In uniform flow
$`w`$ should equal $`u`$. Here the momentum form pulls two faces in three
forward at every step, a forcing the true solution does not have. The flow
answers by running faster, and so shallower, until friction balances it.
The capped variant ($`w_p \le u_f`$) cannot push, and ends at −0.291 m.
**The forcing is measured; that it accounts for the whole 0.11 m is an
interpretation** (N1 tests it).

*[second batch]* Tested by N1b (§9.3). With the inflow velocity built from
the inflow faces' speeds alone, the strip ends at −0.262 m (analytic −0.267)
and stores 3.572 m²/m (3.57). **Measured.** The mixed frames account for the
whole error on the strip.

The excess has two sources (Figures 4 and 5).

![The A5 strip: crossing points, flow paths and w_p/u_f](img/crossing_fig4_a5strip.svg)

*Figure 4. Real geometry: 120 m of the A5 strip at the end of the `crossing`
run, drawn from the run's state. The numbers are $`w_p/u_f`$ on each face.*

- **Frames mixed in the inflow velocity.** Pass A2 builds the velocity of
  the water entering a cell from its inflow face $`k`$ and the upstream cell
  $`b`$ as
  $`\mathbf v = \bar{\mathbf u}_b + (u_k - \bar{\mathbf u}_b\cdot\hat{\mathbf n}_k)\,\hat{\mathbf n}_k`$:
  its normal part is the face's own speed $`u_k`$, and its tangential part
  is the cell's. On an SGS channel face, $`u_k = Q/(a_p A)`$ is a speed
  along the flow path, close to the channel's speed $`U`$. It is not the
  normal component $`U\cos\alpha`$. Projected on $`\hat{\mathbf n}`$, as
  `projection` and `speedcap` do, only $`u_k`$ survives, which is harmless.
  Projected on the channel, the tangential part $`U\sin\alpha`$ adds its
  share on top:

  ```math
  \mathbf v\cdot\hat{\mathbf c} \approx U(\cos\alpha + \sin^2\alpha)
  ```

  which is 1.08 at 24°, the median, and 1.19 at 41°. The strip's faces repeat
  a few angles (−24.4°, 41.1°, −33.8°, −6.8°, 2.1°). Along the reach,
  $`w_p/u_f`$ follows the angle of the face before it: 1.16–1.21 after a
  41° face, 1.08 after a 24° face, and 0.99 after a 7° face. On the median face the mixing
  accounts for about 7 of the 10 points (1.104 against 1.029 from the cells'
  velocities alone). **Measured.**
- **Faces nearly parallel to the channel.** Where the channel runs along a
  face near a vertex, the flow splits between two faces. One of them may
  have its normal 77° off the channel. There $`u_f`$ ≈ 0.4 m/s is not the
  channel's speed, while $`w_p`$ ≈ 0.9 m/s is, so the ratio is about 2
  (Figure 4, near x = 1480 m). In the reach, every face whose ratio is near
  2 (1.96–2.38) is one of these, its normal 77° off the channel. They make
  the p90 of 1.95–1.99 that remains with the cells' velocities alone.
  **Measured.**

![Two frames in one vector](img/crossing_fig5_frames.svg)

*Figure 5. The inflow velocity $`\mathbf v`$ at an inflow face 41° to the
channel. Its normal part is the face's own speed (a speed along the flow
path); its tangential part is the upstream cell's. Its component along the
channel is 18.5% above the channel's speed.*

The same construction was harmless before `crossing`, because only the
normal part was ever read. That is why the companion note's frame-consistent
variant ($`w_n/a_p`$) did not show it.

### 4.4 Carlisle: a runaway on shallow sub-grid streams

Short runs to t = 3600 s on the CPU, from the same layout-5 mesh. **Measured**:

| at t = 3600 s | `speedcap` | `crossing` |
|---|---|---|
| time step (Courant 0.5 over the largest cell rate) | 0.689 s | 0.176 s |
| what sets it | the residence limit in a cell at $`\lvert\bar{\mathbf u}\rvert`$ 7.9 m/s | the residence limit, at its cap of twice the wave rate, in a cluster of cells at $`\lvert\bar{\mathbf u}\rvert`$ 13–30 m/s, depth 0.07–1.3 m |
| cells with an output velocity > 3 m/s (> 5 m/s) | 0 (0) | 40 (25); the fastest 47 m/s at depth 0.14 m |
| Perot speed of wet cells, median / p99 | 0.89 / 3.0 m/s | 1.19 / 11.8 m/s |
| channel faces: median $`w/u_f`$ (p90) | 1.00 (1.55) | 1.06 (2.06) |
| storage | 615 432 m³ | 578 449 m³ (−6.0%) |

The fastest cells lie together on shallow ground around lon −2.944,
lat 54.895 (bed 11–12 m), with a second group near lon −2.937,
lat 54.887. **Interpretation:** this is the forcing of §4.3 on shallow
sub-grid streams. With nothing to bound it, a few cells accelerate until the
residence and wave limits take the time step down to 0.18 s. The lost
storage is water carried off faster through the sub-grid network. Not yet
checked: what the terrain is at these cells, and whether the direction
error is larger on Carlisle's bending channels than on the straight strip.
D1 in §6 covers both.

*[second batch]* D1 (§9.5) answers the first part and revises the
interpretation. The runaway faces are sub-grid channel faces in the momentum
branch, with $`w`$ above $`u_f`$ (186 of 237). The upstream cells' Perot
velocities alone already exceed $`u_f`$ there, by 38% (median), more than
the mixed vector does (34%). **Measured.** So it is the same term as on the
strip, fed by a different excess: the cell velocities, not the mixing of
frames. **Interpretation.** The direction on bending channels was not
measured (§8).

## 5. Variants tried

Oblique channel on 25 m blocks of 5 m pixels, plus the A5 strip, all with
`--sgs-mom-dt area --sgs-mom-residence on`. Level against the analytic
answer, in m; the oblique check is ±0.10 m. Details in the companion note,
§4–§5.

| variant | 0° | 26.6° | 45° | A5 strip δ − analytic |
|---|---|---|---|---|
| `speedcap` (0.23.0) | −0.031 | +0.285 | +0.075 | +0.013 |
| $`a_p`$, $`L`$ from the exact channel direction (prototype) | | +0.368 | | |
| ratio $`w = u_f\,\lvert\bar{\mathbf u}_{\text{up}}\rvert/\lvert\bar{\mathbf u}_{\text{down}}\rvert`$ | −0.029 | −0.229 | −0.123 | |
| crossing Perot, `speedcap` inflow | −0.031 | +0.253 | +0.075 | |
| … and a symmetric energy form | −0.031 | +0.251 | +0.078 | |
| crossing Perot, $`w_n/a_p`$ | −0.031 | +0.301 | +0.231 | |
| crossing Perot, $`w_p`$ capped at $`u_f`$ | −0.031 | +0.170 | +0.051 | −0.024 |
| **`crossing`** (crossing Perot, $`w_p`$ uncapped) | **−0.031** | **+0.055** | **−0.073** | **−0.114** |

![Variants: level error against the analytic answer](img/crossing_fig6_variants.svg)

*Figure 6. The variants with results on several channels. The green band is
the oblique case's ±0.10 m check.*

What the table says, read with §4:
- Every variant that never lets $`w`$ exceed $`u_f`$ keeps the A5 strip but
  leaves 26.6° outside the check.
- The one that lets it reaches 26.6° but breaks the strip.
- Nothing yet separates "the face is slower than the channel" (a real
  deficit, which $`w`$ should repair) from "$`w`$ is inflated" (an artefact,
  §4.3). The next variants should.

## 6. Suggested next steps

Each step lists what it would test, how, the cost and the risk. The
recommended order follows the list.

*[second batch]* **Status after the second batch.** D1, D2 and N1 are done
(§9). What they change in this list:
- **D1, D2 — done.** The runaway is the uncapped momentum term fed by the
  cells' Perot velocities. Both halves of `crossing` contribute, and they
  interact (§9.2, §9.5).
- **N1 — done; it stays a prototype.** N1b removes the strip's error and the
  oblique gain together. N1a is unusable (§9.3).
- **N2 — revised.** As first written, N2 kept the face speed $`u_f`$ from the
  cuts and capped only $`w`$, at the continuity speed $`U_c = \Phi_c L_c/V_c`$.
  But in a cell whose channel runs straight through, the Perot velocity at
  the crossing points is already about $`\Phi_c L_c / V_c`$: it is
  $`\sum_k \mathbf r_k Q_k / V`$ with the lever arms on the channel. D1
  finds those very velocities exceeding $`u_f`$ in Carlisle's shallow cells.
  A cap at $`U_c`$ would therefore not bound the runaway, contrary to what N2
  claimed. **Interpretation.** Revised form (**N2′**): one speed along the
  channel's course for both sides of the comparison, $`u`$ and $`w`$, so
  that the saw in $`u_f`$ (§1, point 2) does not enter the momentum terms at
  all. In steady uniform flow both sides are then the same speed by
  construction. It needs the crossing points of layout 5 for $`L_c`$, and a
  bound on $`U_c`$ in shallow cells (D3).
- **D3 (new). The cell velocities of shallow sub-grid cells** (diagnostic,
  then a bound).
  - *Tests:*
    - why the Perot velocities of shallow cells exceed their faces' speeds at
      Carlisle (median 1.38×, §9.5), and whether that is a feedback: a
      faster face drains the cell, a smaller $`V`$ raises
      $`\bar{\mathbf u}`$, and a larger $`w`$ speeds the face up;
    - why the critical-flow limit does not stop it (§9.5: its energy level
      includes the face's own velocity head).
  - *How:* record a few of the cells of §9.5 over the first 600 s (the
    runaway starts before 310 s), with $`V`$, $`\sum \mathbf r_k Q_k`$, the
    faces' $`u_f`$ and the critical cap. Then one run with
    `--sgs-critical off` and one with the critical level from the still
    water only.
  - *Cost:* half a day.
  - *Risk:* none.
- **N3, N4, N5 — demoted.** Direction was not the issue on the strip (§4.2).
  Removing the mixed frames alone (N1b) fixed the strip, and nothing done
  to the direction did. N3's tail of near-parallel faces did not stop N1b
  reaching the strip's level.

**D1. Look at Carlisle's runaway cells** (diagnostic).
- *Tests:* whether the forcing of §4.3 is what runs away there, and whether
  the direction of $`\hat{\mathbf p}`$ is worse on bending natural channels.
- *How:*
  - per face, $`w_p`$, $`w_n`$, $`u_f`$ and the angle of $`\hat{\mathbf p}`$
    to the course through the crossing points, over the first 3600 s, in the
    cluster near lon −2.944, lat 54.895 (the diagnostic script of §7 extended
    to record a few cells over time);
  - the terrain there in the globe viewer.
- *Cost:* an hour.
- *Risk:* none.

**D2. Factorial: the two halves of `crossing` on the A5 strip and Carlisle**
(diagnostic).
- *Tests:* how much of the failure is the crossing-point Perot velocities,
  and how much the uncapped projected inflow. So far the oblique channel is
  the only case run with each half alone.
- *How:* two runs each with a temporary switch:
  - crossing Perot with the `speedcap` inflow;
  - the uncapped $`w_p`$ with the 0.23.0 Perot velocities.
  The strip takes 2 minutes a run; Carlisle to 3600 s takes 3–5 minutes.
- *Cost:* an hour.
- *Risk:* none.

**N1. A frame-consistent inflow velocity** (scheme variant; the first candidate).
- *Tests:* whether the excess of §4.3 is the whole of the strip's failure,
  and whether the oblique gain survives without it (§3's caveat).
- *How:* under `crossing`, build $`w_p`$ from a velocity in one frame. Two
  options:
  - the upstream cells' velocities alone,
    $`(\sum \lvert Q_k \rvert\,\bar{\mathbf u}_b)\cdot\hat{\mathbf p}/\Phi_c`$;
  - each inflow face's speed taken along its flow path,
    $`u_k\,\hat{\mathbf p}_k`$, in place of its normal.
  Either is one more momentum sum in A2 under the switch; nothing else
  changes. Measured for the first form on the state of `speedcap`: the strip's median ratio
  drops from 1.10 to 1.03.
- *Cost:* half a day with the ladder, the strip and a Carlisle 3600 s pair.
- *Risk:* the 26.6° gain may shrink. That is worth knowing: it would mean
  `crossing` reached +0.055 m partly by compensation.

**N2. Bound $`w`$ by continuity through the cell's channel** (scheme variant;
the second candidate).
- *Tests:* whether a speed independent of the faces' cuts and frames can
  replace the cap at $`u_f`$.
- *How:*
  - the upstream cell's channel speed from continuity,
    $`U_c = \Phi_c L_c / V_c`$, with $`L_c`$ the length of its course between
    the inflow and outflow crossing points (Figure 2). This is the mean
    section's speed, exact for a prismatic channel whatever its angle to
    the faces;
  - use $`w = \max(w_n, \min(w_p, U_c))`$ on sub-grid channel faces.
  Unlike the cap at $`u_f`$, this lets a face slower than the channel be
  pulled up, but never past the channel's own speed. It also bounds the
  Carlisle runaway: $`U_c`$ cannot exceed what the cell's volume carries.
- *Cost:* a day. $`L_c`$ needs the crossing points of a cell's inflow and
  outflow faces, which pass A1 already visits.
- *Risk:*
  - cells with several channels (confluences) or with ponded water have
    no single course; there $`L_c`$ needs a fallback, such as the
    diameter;
  - wet cells on a flat bed must reduce to the present scheme (crossing
    points at the midpoints).

**N3. Faces nearly parallel to the channel** (scheme variant, small).
- *Tests:* the tail of §4.3, faces whose $`u_f`$ is not a channel speed.
- *How:* on faces where $`\lvert\hat{\mathbf n}\cdot\hat{\mathbf p}\rvert`$ is
  small, blend the uncapped branch towards `speedcap`, for example by
  $`\lvert\hat{\mathbf n}\cdot\hat{\mathbf p}\rvert`$.
- *Cost:* an hour or two.
- *Risk:* a threshold or blend makes results depend on the mesh. Try it only
  if N1 and N2 leave this tail.

**N4. The flow path from the crossing points** (direction).
- *Tests:* whether a better direction matters.
- *How:* take $`\hat{\mathbf p}`$ from the course through the upstream cell
  (its inflow to its outflow crossing points)
  instead of from the centroid line. On the strip this course is within
  0.1° of the channel (median), against 3.2° for the centroid line: a gain
  of about 1% in $`w`$ there.
- *Cost:* half a day. This is the same A1 loop as $`L_c`$ in N2, so it can
  come with it.
- *Risk:* low.
- *Priority:* worth doing alone only if D1 shows large direction errors at
  Carlisle.

**N5. A per-cell channel axis in the table** (direction, table layout 6).
- *Tests:* the same as N4, from the terrain rather than from the flow.
- *How:* the principal direction of each cell's conveyance at each level
  (second moments of the wet pixels weighted by $`h^{5/3}`$), stored like
  $`X`$.
- *Cost:* two to three days with the layout, the docs and a rebuild of the
  meshes.
- *Risk:*
  - a cell holding a confluence or a bend has no single axis;
  - N4 gets the same information from the crossing points at no table cost.
- *Priority:* later, if at all.

**N6. Consistent cuts** (table geometry; the companion note, §8).
- *Tests:* whether the saw in $`u_f`$ on the Cartesian staircase can be
  removed where it arises: the face's channel section measured normal to
  the channel, not along the face.
- *How:* this changes $`A`$ and $`K`$ themselves, so it means a new table
  layout and a validation of its own.
- *Cost:* a week or more.
- *Risk:* it changes every SGS result.
- *Priority:* only if N1 and N2 together cannot bring 26.6° inside the
  check.

**T1. A test bed: oblique channels on irregular meshes** (tests, in parallel).
- *Tests:* every candidate above, against the polygon-consistency criterion
  (one scheme across cell shapes, against an analytic answer).
- *How:*
  - the existing generator (`cases/scripts/oblique_channel_dem.jl`) on A5,
    hexagon and Voronoi meshes (`mesh_families.py`), at 0°, 15°, 26.6° and
    45°;
  - the strip's analytic answer per angle.
- *Cost:* a day to set up. Each run takes minutes.
- *Risk:* none.
- *Why:* today the evidence is one Cartesian oblique case and one aligned A5
  strip. A scheme tuned between the two can still fail on the next mesh.

**Recommended order** (first version): D2 and D1; N1; N2 with N4's course,
with T1 alongside; N3 only if a tail remains; N5 and N6 last.

*[second batch]* **Recommended order, re-ranked:**
1. **Do not release `crossing`**, not even as experimental. Its oblique gain
   is compensation (§3), and it breaks the A5 strip and Carlisle. Keep the
   layout-5 column: N2′ needs the crossing points.
2. **D3**: the shallow cells' velocities and the critical limit at Carlisle.
   This is cheap, and every variant that lets $`w`$ exceed $`u_f`$ needs it
   first.
3. **T1**, the test bed. N1b showed that one variant can fix the aligned A5
   strip and leave the oblique channel unchanged. Candidates need irregular
   meshes and several angles at once.
4. **N2′** (one speed along the course for $`u`$ and $`w`$) on T1, as the
   momentum-side answer to the cuts' saw.
5. **N6** (consistent cuts), if N2′ cannot bring 26.6° inside the check. It
   is the table-side answer to the same saw, costs more, and changes every
   SGS result.
6. N3, N4, N5: only if T1 shows a direction error on irregular meshes.

The release criteria below are unchanged. N1b meets the strip's. It also
meets Carlisle's as written (1.11× the steps, storage +0.1%), though one
cell runs at 24 m/s. It fails the oblique channel at 26.6°, and changes
`channel_constriction` (+0.086 m against +0.018).

A candidate is worth a release (even experimental) when all of these hold:
- the A5 strip is within 0.05 m of the analytic level, and stores within 5%;
- the oblique channel is within ±0.10 m at every angle on every mesh of T1;
- at Carlisle the steps stay within 1.5 times `speedcap`'s, and the storage
  is not below it;
- the rest of the ladder is unchanged.

*[third batch]* **Status after the third batch** (§10):
- **D3 — done.** The excess cell velocities are a property of partly wet
  cells on steep beds, under both options; `crossing` turns them into a
  runaway by passing them on as $`w`$. The critical limit as written for
  momentum does not stop it (§10.2–10.4, §10.7).
- **Two new candidates follow from it**, B1 and C1 below. Both are
  measured only as prototype bits so far.

**B1 (new). Bound the cell velocity of partly wet cells** before any inflow
velocity is built from it.
- *Tests:* whether the runaway goes when its source is bounded, with the
  inflow left uncapped.
- *How:* the cheapest form is bit 32: the cell velocity capped at its
  fastest face's speed, not twice it. Measured (§10.5): Carlisle 1.15 times
  `speedcap`'s steps, storage −0.8%, one cell left at 19 m/s; the ladder
  moves by at most 0.016 m; the strip stays 0.11 m low. A form with more
  physics: divide the momentum flux by the volume of the water crossing the
  cell (a sheet along the flow path) instead of the pond's.
- *Cost:* the cap, an hour beyond what is on the branch (trace the
  remaining fast cell as in §10.6). The volume-based form, a day.
- *Risk:* the cap is a limiter, not a velocity of the water. It leaves
  `crossing`'s other errors (the strip, §9.3) where they were.

**C1 (new). A critical-flow limit that bounds the accelerated faces.**
- *Tests:* whether the limit can stop a face being pulled past critical by
  $`w > u_f`$ and still let a genuine supercritical chute through.
- *How:* measured so far (§10.4): the limit as written binds on 2% of the
  traced face-steps; the approach head alone (bit 64) does not stop
  `crossing`'s runaway; the still-water level (bit 16) stops it and blocks
  `channel_jump`'s chute. Bit 64 also holds the chute back (0.84 m),
  under `speedcap` too, so it is not a candidate on its own. Candidates:
  the still-water level only on faces where $`w > u_f`$, and the velocity
  head elsewhere; or the velocity head of the upstream inflow faces' own
  $`Q/A`$, not of the cell's mixture.
- *Cost:* half a day each, on `channel_jump`, the `sgs_strip` outlet and
  Carlisle.
- *Risk:* the limit is a safeguard. Tuned on three cases, it may bind
  somewhere else.

*[third batch]* **Recommended order, re-ranked:**
1. **Do not release `crossing`** (unchanged). D3 adds a reason: its inflow
   velocity carries the capped velocities of partly wet cells to the next
   face.
2. **B1**, the bound on the cell velocity. Any variant that builds $`w`$
   from cell velocities (`crossing`, N1a, N2′) needs it, and the cap is
   cheap and nearly neutral on the ladder.
3. **C1**, the critical limit under momentum. It concerns the released
   scheme too: under `speedcap` the limit binds as rarely (2% of the traced
   face-steps), and switching it off changes almost nothing (§10.4).
4. **T1**, the test bed, as before.
5. **N2′** on T1, with B1 as the bound on $`U_c`$ in shallow cells that it
   needs.
6. **N6**, then N3, N4, N5, as before.

The release criteria above are unchanged. Bit 32 alone does not meet them:
the strip stays 0.11 m low, the 26.6° gain is still compensation (§9.3), and
Carlisle stores 0.8% less than `speedcap`.

## 7. Evidence for §4 (new in this document)

- **Scripts.** The runs of §4.2–4.4 are in the branch's git-ignored run
  folder (`test/wp1_runs/wps17/scr/`): `diag_dirs.jl` (`strip`, `carlisle`),
  `diag2.jl` and `carl_cluster.jl`. They are not committed. Each script runs
  the model in-process (`main(argv)`, with `FloodModel.jl` included so that
  the end state is kept) and measures that state. The arguments are those of
  the command lines below.
- **Machine and threads.** Xeon E-2278G, 8 threads, 2026-12-22, branch
  commit `688f377`.
- **A5 strip, q3** (8 h; the case's mesh and inputs in
  `test/case_runs/sgs_strip/`):

  ```
  julia --project=. -t 8 FloodModel.jl --meshload test/case_runs/sgs_strip/a5r18_sgs.parquet --flow-model sgs
    --inflow-point 51.000011242,0.000446574,test/case_runs/sgs_strip/q3.csv
    --bc-file test/case_runs/sgs_strip/sgs_strip_bc.geojson --manning-n 0.03 --sim-duration 28800 --dt-max 10
    --sgs-momentum advection --sgs-mom-dt area --sgs-mom-residence on --sgs-mom-inflow speedcap|crossing
  ```

- **Oblique channel, 26.565°** (3 h; `test/case_runs/oblique_channel/a26.565/`):

  ```
  julia --project=. -t 8 FloodModel.jl --meshload test/case_runs/oblique_channel/a26.565/m25_sgs_px.parquet --flow-model sgs
    --inflow-point 50.999942045,0.00029136,test/case_runs/oblique_channel/a26.565/inflow.csv --manning-n 0.035
    --sim-duration 10800 --dt-max 2 --sgs-momentum advection --sgs-mom-dt area --sgs-mom-residence on
    --sgs-mom-inflow speedcap|crossing
  ```

- **Carlisle, A5 res 18, the inflows only** (to 3600 s; the layout-5 mesh
  built by this branch):

  ```
  julia --project=. -t 8 FloodModel.jl --meshload test/wp1_runs/wps17/carl/carlisle_a5_res18_sgs.parquet --flow-model sgs
    --inflow-bci test/carlisle/carlisle_wgs84.bci --sim-duration 3600 --dt-max 10 --output-interval 1800
    --sgs-momentum advection --sgs-mom-dt area --sgs-mom-residence on --sgs-mom-inflow speedcap|crossing
  ```

- **How each quantity was taken.**
  - "`crossing`'s terms evaluated on `speedcap`'s end state" sets the
    option to `crossing` on the finished `speedcap` state and runs passes
    A0–A2 once (`_sgs_mom_prepass!`). No step is taken.
  - Channel faces are the faces with $`\lvert Q \rvert`$ > 0.05 m³/s and
    flow-path blend $`s < 1`$.
  - The time-step rates are those of `_cfl_dt_local`, cell by cell.
  - The Carlisle velocities are the output's `velocity` at 3600 s.
- **Figures.** Figures 1–3, 5 and 6 are schematic (`make_figs.jl`,
  `fig4.jl`). Figure 4 is drawn from the strip run's end state
  (`fig5.jl`, from `diag_dirs.jl strip`'s dump). All are in the same folder.

## 8. Not verified

*[third batch]* Added by D3:
- **The traced cells are not a sample.** They were chosen as the fastest:
  eleven cells under `crossing` (0–330 s), eight under `speedcap`
  (0–1250 s) and N1b's one. The census is one state per run, at different
  times (`crossing` 600 s, `speedcap` 3600 s).
- **Relief.** The relief classes (mean bed less lowest bed) did not
  separate the cells as clearly as the wet fraction; other measures of
  steepness were not tried.
- **The fast cell left under bit 32** (19 m/s from 1212 s) was not
  identified or traced.
- **Combinations not run:** N1b with bits 32 or 64; N1b + 16 on the ladder;
  Carlisle on any mesh but A5 res 18.
- **GPU.** Bits 16, 32 and 64 were run on the KernelAbstractions CPU
  backend (M12) and the CPU, not on the GPU. With the switch unset the GPU
  was checked bit-identical again (§10.8).
- **Test suite.** `test/test_sgs_momentum.jl` was run; the whole CI suite
  (`ci/run_tests.sh`) was not.
- **Repeatability.** One run per variant on one machine, as before.

*[second batch]* Revised list:
- **The critical-flow limit at Carlisle.** That it cannot bind on a face
  whose own velocity head is in its energy level is read from the code
  (§9.5). No run tests it (D3). *[third batch] Answered (§10.4): it binds
  on 2% of the traced face-steps, and switching it off changes little; the
  face's own head is not the reason (bit 64).*
- **The feedback in shallow cells.** That a faster face drains a shallow
  cell and so raises its Perot velocity is an interpretation (D3).
  *[third batch] Answered (§10.2): not so. The traced cell's net flux stays
  small while its Perot speed stays high; the excess is the pond volume of a
  partly wet cell, passed on by `crossing` from cell to face.*
- **N1b at `channel_constriction`.** Why N1b moves the constriction from
  +0.018 to +0.086 m against Borda was not diagnosed. The constriction is
  aligned with the cells, so the change is not a direction effect, but the
  case was not inspected.
- **N1b's single fast cell at Carlisle.** Cell 27592 of the output file
  (16548 in the model's own cell order; lon −2.94488, lat 54.90180, bed
  7.9 m) runs at about 24 m/s from 1500 s, at depth 0.09 m (`speedcap`:
  0.79 m). Not diagnosed. *[third batch]* Traced in §10.6.
- **Direction on natural channels.** D1 recorded the angle between
  $`\hat{\mathbf n}`$ and $`\hat{\mathbf p}`$ on the runaway faces, not the
  angle of $`\hat{\mathbf p}`$ to the course through the crossing points.
  Still open, and less pressing after N1b.
- **The prototype switch is not in the output.** Runs made with
  `FLOODA5_SGS_MOM_PROTO` record only `--sgs-mom-inflow crossing`, so
  `--rerun` does not reproduce them (§9.1).
- **GPU.** The prototype bits run on the KernelAbstractions CPU backend in
  the tests (M12), not on the GPU. The GPU was checked bit-identical with
  the switch off (§9.1).
- **Repeatability.** Every run in §9 is one run on one machine (Xeon E-2278G,
  8 threads for Carlisle, 2 per ladder job). The thresholds in the tables
  (for example 1.05 $`u_f`$, 3 and 5 m/s) are this document's choices.

The first version's list, now answered except where noted:
- **The cause of the strip's error.** That the forcing of §4.3 accounts for
  all of the strip's −0.11 m. N1 tests it. *Answered (§9.3): yes.*
- **Carlisle.** That the Carlisle runaway is the same forcing, and what the
  terrain is at those cells. D1 covers both. *Answered (§9.5): the same
  term, fed by the cell velocities. The terrain is taken from the tables;
  it was not viewed in the globe viewer.*
- **Direction on natural channels.** Whether the direction error is larger on
  Carlisle's bending channels than on the straight strip. *Still open.*
- **The oblique gain.** That part of the oblique channel's gain is
  compensation (§3's caveat). *Answered (§9.3): nearly all of it.*
- **Coverage.** The angle and ratio statistics come from one state of each
  run, the end of the run. The figures' layout was checked in a browser
  (Chrome) from the SVG files. *This still holds for §4. Figures 7 and 8
  were checked as PNG renders of their SVG files.*

## 9. Second batch: D1, D2 and N1 (2026-12-22)

Everything in this section is new in the second batch. §9.1–9.5 are
measurements; §9.6 is the interpretation.

### 9.1 The prototype switch

D2 and N1 run on one prototype switch, the environment variable
`FLOODA5_SGS_MOM_PROTO`, a bit mask from 0 to 15. It is read only under
`--sgs-mom-inflow crossing`:

| bit | what it changes in `crossing` |
|---|---|
| 1 | the cell velocities take the 0.23.0 lever arms (side midpoints moved towards the wet centroid), not the crossing points |
| 2 | the inflow velocity on sub-grid channel faces is `speedcap`'s (projected on $`\hat{\mathbf n}`$, capped at $`u_f`$) |
| 4 (N1a) | $`w_p`$ is projected from the upstream cells' velocities alone, $`\sum_k \lvert Q_k \rvert\,\bar{\mathbf u}_{b(k)}`$ |
| 8 (N1b) | $`w_p`$ is projected from the inflow faces' own speeds, each along its flow path: $`\sum_k \lvert Q_k \rvert\,\lvert u_k \rvert\,\hat{\mathbf p}_k`$, with $`\hat{\mathbf p}_k`$ oriented into the cell |

In both N1 forms, $`w_p = \max(0, -\mathrm{sign}(Q)\,\mathbf M^{p}_c\cdot\hat{\mathbf p}/\Phi_c)`$
on the outflow face, as in §2, with $`\mathbf M^{p}_c`$ the sum in the table.
Nothing else changes; the `speedcap` bound of §2's formula is kept. P1 is
bit 1 and P2 is bit 2. Bits 1 + 2 = 3 is `speedcap` itself.

**Why a prototype switch and not a public option.** Neither N1 form meets
the release criteria of §6 (§9.3), so neither should reach users. A public
option needs a CLI value, a restart class, a place in the output record, and
docs and tests that would have to be removed again. The switch is a few
lines in `surfacewater/sgs_momentum.jl` (`_sgs_mom_proto`):
- it is read on the host when the options are set;
- the kernels receive it, with two work arrays, only when it is nonzero, so
  their arguments are unchanged when it is off;
- it warns when it is set;
- it is not recorded in the output, so `--rerun` does not reproduce a run
  made with it (§8).

**Bit identity with the switch in the code and off.** Measured: frame by
frame, every output variable. Each run was compared with the same run made
with the branch's code before this batch, which had itself been compared with
`main` (companion note, §6). All identical:
- the oblique channel at 26.565° (3600 s) with `none`, with `advection`,
  with `advection` + the three fixes + `speedcap`, and with `crossing`;
- `crossing` with `FLOODA5_SGS_MOM_PROTO=3` against `speedcap`;
- the A5 strip (7200 s) with `none`, and with the three fixes + `speedcap`;
- on the GPU (RTX 4000 SFF Ada, Float64), the oblique channel with `crossing`
  and with `speedcap`.

Test M12 in `test/test_sgs_momentum.jl` checks these things:
- the switch is off when the variable is unset, and has no effect outside
  `crossing`;
- values outside 0–15 are refused;
- 3 equals `speedcap` bit for bit;
- 4 changes the run, keeps the mass balance, and runs alike on `ka-cpu`.

### 9.2 D2: the two halves of `crossing`

Ladder settings as §5 (`--sgs-mom-dt area --sgs-mom-residence on`, 25 m
blocks of 5 m pixels; the strip on A5 res 18). Level against the analytic
answer in m. On the strip, δ is the channel's level change, analytic −0.267,
and storage is m²/m, analytic 3.57. **Measured.**

| variant | lever arms | inflow | 0° | 26.6° | 45° | strip δ | strip storage |
|---|---|---|---|---|---|---|---|
| `speedcap` | 0.23.0 | `speedcap` | −0.031 | +0.285 | +0.075 | −0.254 | 3.62 |
| P1 | 0.23.0 | `crossing`'s | −0.031 | +0.210 | +0.042 | −0.292 | 3.418 |
| P2 | crossing points | `speedcap` | −0.031 | +0.253 | +0.075 | −0.286 | 3.457 |
| `crossing` | crossing points | `crossing`'s | −0.031 | **+0.055** | −0.073 | **−0.381** | **2.969** |

Steps on the ladder (one run each, 2 threads):

| variant | strip | 0° | 26.6° | 45° |
|---|---|---|---|---|
| `speedcap` | 33 858 | 6405 | 9540 | 9846 |
| P1 | 29 566 | 6405 | 8722 | 8526 |
| P2 | 38 595 | 6818 | 10 492 | 10 077 |
| `crossing` | 45 373 | 6820 | 9549 | 10 352 |

Each half alone moves the strip by 0.03–0.04 m from `speedcap`; together
they move it by 0.13 m. Neither half alone brings 26.6° inside ±0.10 m.
P2 is §5's row "crossing Perot, `speedcap` inflow"; the strip column is new.
At Carlisle see §9.4.

### 9.3 N1: a one-frame inflow velocity

Same settings. **Measured.**

| variant | 0° | 26.6° | 45° | A5 strip δ | A5 strip storage | Cartesian strip δ |
|---|---|---|---|---|---|---|
| `speedcap` | −0.031 | +0.285 | +0.075 | −0.254 | 3.62 | −0.279 |
| `crossing` | −0.031 | +0.055 | −0.073 | −0.381 | 2.969 | −0.279 |
| N1a ($`\bar{\mathbf u}_b`$ alone) | −0.056 | +0.207 | +0.070 | −0.327 | 3.24 | −0.297 |
| N1b (faces' speeds along their paths) | −0.031 | +0.250 | +0.062 | **−0.262** | **3.572** | −0.279 |

The Cartesian strip (`cart20_sgs`, the channel aligned with 20 m cells) is
−0.279 with every variant except N1a. Its storage is 3.499 m²/m, and 3.403
with N1a.

The rest of the momentum ladder (Cartesian 25 m, aligned):

| variant | `channel_constriction`: level − Borda (m), mark ±0.05 | `channel_transition`: drawdown (m) / upstream level − Borda (m) | `channel_jump`: chute depth (m) / toe (m) / downstream − 1-D (m) |
|---|---|---|---|
| 1-D reference | | | 0.300 / 404.5 / 0 |
| `speedcap` | +0.018 | −0.405 / −0.007 | 0.285 / 426.0 / −0.071 |
| `crossing` | +0.020 | −0.402 / −0.010 | 0.285 / 426.0 / −0.071 |
| N1a | +0.015 | −0.356 / −0.074 | 0.046 / 980 / none (no jump forms) |
| N1b | **+0.086** | −0.377 / +0.044 | 0.285 / 426.0 / −0.071 |

Steps:

| variant | strip | 0° | 26.6° | 45° | constriction | transition | jump |
|---|---|---|---|---|---|---|---|
| `crossing` | 45 373 | 6820 | 9549 | 10 352 | 13 320 | 13 412 | 17 211 |
| N1a | 77 260 | 16 493 | 10 515 | 10 540 | 23 866 | 24 559 | 68 763 |
| N1b | 29 428 | 6421 | 7653 | 7723 | 10 838 | 11 864 | 17 211 |

![D2 and N1 on the oblique channel and the A5 strip](img/crossing_fig7_d2n1.svg)

*Figure 7. Level against the analytic answer for the variants of §9.2 and
§9.3. On the A5 strip the bar is δ − analytic. The green band is the oblique
case's ±0.10 m check.*

**N1's verdict.** N1b is the only variant so far that gets the A5 strip
right with the uncapped inflow. It does not meet the release criteria: it
leaves 26.6° at +0.250 m and moves `channel_constriction` outside its mark.
N1a is worse than `crossing` on most of the ladder. It breaks `channel_jump`,
where no jump forms. It moves the 0° channel and the Cartesian strip, which
no other variant changes. It roughly doubles the steps. Both stay behind the prototype
switch.

### 9.4 Carlisle to 3600 s

A5 res 18 (the layout-5 mesh, 29 902 cells of 493 m²), the inflows only, on
the CPU with 8 threads, output every 300 s. **Measured.**

| run | steps | mean Δt (s) | storage at 3600 s (m³) | cells > 3 m/s (> 5 m/s) at 3600 s | fastest cell at 3600 s (m/s) | fastest cell in any frame (m/s) |
|---|---|---|---|---|---|---|
| `speedcap` | 5222 | 0.689 | 615 432 | 0 (0) | 2.81 | 5.22 |
| `crossing` | 18 982 | 0.190 | 578 449 | 40 (25) | 46.9 | 69.4 |
| P1 | 8951 | 0.402 | 607 781 | 15 (6) | 17.1 | 17.5 |
| P2 | 7715 | 0.467 | 608 372 | 9 (6) | 11.7 | 14.5 |
| N1a | 24 774 | 0.145 | 566 175 | 77 (40) | 43.0 | 72.1 |
| N1b | 5790 | 0.622 | 616 301 | 2 (1) | 25.4 | 25.4 |

The fastest cell and the cells above 3 m/s, frame by frame (m/s / count):

| t (s) | 310 | 610 | 910 | 1210 | 1510 | 1810 | 2410 | 3600 |
|---|---|---|---|---|---|---|---|---|
| `speedcap` | 2.4 / 0 | 2.4 / 0 | 2.2 / 0 | 4.3 / 1 | 3.7 / 1 | 4.9 / 2 | 3.2 / 1 | 2.8 / 0 |
| `crossing` | 14.4 / 23 | 49.9 / 56 | 52.7 / 41 | 45.2 / 58 | 52.4 / 60 | 34.4 / 40 | 50.6 / 61 | 46.9 / 40 |
| P1 | 12.8 / 13 | 8.4 / 10 | 8.3 / 10 | 15.9 / 10 | 17.2 / 10 | 16.5 / 17 | 15.5 / 14 | 17.1 / 15 |
| P2 | 2.4 / 0 | 6.0 / 3 | 6.8 / 5 | 14.5 / 10 | 13.8 / 8 | 13.1 / 8 | 11.1 / 8 | 11.7 / 9 |
| N1a | 19.3 / 43 | 27.1 / 35 | 21.3 / 24 | 33.7 / 49 | 41.7 / 50 | 32.5 / 59 | 72.1 / 55 | 43.0 / 77 |
| N1b | 2.5 / 0 | 3.0 / 0 | 3.0 / 0 | 3.0 / 0 | 22.2 / 2 | 23.4 / 2 | 23.8 / 2 | 25.4 / 2 |

The frame times differ between runs by up to 3 s (frames are written at the
first step past each 300 s mark). N1b's fast cell from 1500 s is cell 27592
of the output file (lon −2.94488, lat 54.90180, bed 7.9 m; the output numbers
the cells differently from the model's own order in memory: 16548 there), at depth 0.09 m, where `speedcap`
has 0.79 m; it is also `speedcap`'s fastest cell at 3600 s.

![Carlisle: steps and storage against speedcap](img/crossing_fig8_carlisle.svg)

*Figure 8. Carlisle to 3600 s: steps over `speedcap`'s, and storage change
against `speedcap`, per variant.*

### 9.5 D1: Carlisle's runaway cells

`crossing`'s state at 3600 s, beside `speedcap`'s at the same time.
**Measured.**
- **How many.** 103 cells have a Perot speed $`\lvert\bar{\mathbf u}\rvert`$
  above 5 m/s; `speedcap` has 3.
- **Where.**
  - 40 lie in one cluster around lon −2.944, lat 54.895 (taken here as
    lon −2.9465 to −2.940, lat 54.892 to 54.8965). Their tables' lowest bed
    is 10.5–12.9 m, and their mean bed 11.1–15.1 m (every cell 493 m²).
  - Smaller groups lie near lon −2.937, lat 54.887 and lon −2.914,
    lat 54.889. These are downstream of the `cummersdale` (−2.937, 54.884)
    and `harraby` (−2.915, 54.884) inflows.
  - The main cluster is about 1.3 km downstream of `cummersdale`.
    **Interpretation:** on the River Caldew. Not checked on a map.
- **Their state.**
  - Under `crossing` the 40 cells of the cluster are shallow: depth
    0.07–1.76 m, wet fraction 0.04–0.78, volumes of 2–430 m³. Over all
    103 cells the depth is 0.007–1.76 m.
  - Under `speedcap` the same 40 cells hold depth 0.64–2.39 m at wet
    fraction 0.06–0.93, with $`\lvert\bar{\mathbf u}\rvert`$ 0.2–3.2 m/s.
    The fastest of them under `crossing` hold 1.5–1.9 m under `speedcap`.
- **Their faces.** The cells have 237 faces with $`\lvert Q \rvert`$ > 0.01 m³/s,
  all of them sub-grid channel faces ($`s < 1`$, most $`s = 0`$). Their angle
  between $`\hat{\mathbf n}`$ and $`\hat{\mathbf p}`$ is 0–61°.
  - They carry 3–179 m³/s at $`u_f`$ of up to 18.6 m/s: median 2.88 m/s,
    against 1.11 (max 3.94) on the same faces under `speedcap`.
  - 186 of the 237 are in the momentum branch with $`w > 1.05\,u_f`$.
- **The ratios on those faces.** The median $`w_p/u_f`$ is 1.34. The same
  ratio from the upstream cells' velocities alone,
  $`w(\bar{\mathbf u}_b)/u_f`$, is 1.38. The momentum term's acceleration
  along the flow has a median of 0.394 m/s², against 0.114 m/s² from the
  pressure gradient (the difference in absolute water level over the face's
  length).
- **The critical-flow limit.** It is on (the default), and the runaway faces
  pass it. From the code (`_face_flux_sgs!` for `:advection` in
  `surfacewater/sgs_momentum.jl`, at the comment "critical-flow limit
  (0.8.0)"): under momentum, the limit's energy level adds the larger
  of the approach velocity head $`E_{in}/\Phi`$ and the face's own
  $`u_f^2/2g`$. Critical flow is the largest discharge at a given energy
  level. So a face whose own velocity head is counted in that level cannot
  be held back by it, however fast it runs. **Read from the code; no run
  tests it** (D3).

### 9.6 Interpretation of the second batch

**Interpretation** throughout, from §9.2–9.5:
- **The strip (§4.3's hypothesis holds).** On the strip the excess speed
  came from the mixed frames. Without them (N1b) the strip is right to
  5 mm, with the crossing lever arms and the uncapped projection both still
  in place.
- **The oblique channel (§3's caveat holds, more strongly than stated).**
  The same change takes 26.6° back to +0.250 m. So `crossing` reached
  +0.055 m because the mixed frames' excess pushed the faces forward and
  offset the cuts' loss. On the Cartesian staircase the excess (median
  $`w_p/u_f`$ 1.06 at `crossing`'s end state, §3) happens to be about the
  size of that loss. The loss itself is untouched. It is the saw in $`u_f`$
  (§1, point 2), which neither the direction nor the inflow velocity
  removes.
- **D2's interaction.** P1 and P2 each move the strip by 0.03–0.04 m, and
  `crossing` by 0.13 m. Read with N1b: accurate cell velocities at the
  crossing points make the tangential part of the mixed vector larger and
  more consistent from face to face. So the mixing hurts most when the
  lever arms are right.
- **Carlisle.** With each half alone, 0–17 cells exceed 3 m/s per frame;
  with both, 23–61. On the runaway faces the cell velocities exceed the face
  speeds even before any mixing. So shallow sub-grid cells have Perot
  velocities above their faces' speeds, and any variant that lets those
  velocities into $`w`$ uncapped (`crossing`, P1, N1a) pushes the faces.
  N1b takes no cell velocity into $`w_p`$ and nearly matches `speedcap`
  (1.11× the steps, +0.1% storage). That supports this reading. The one
  fast cell N1b leaves is not explained. A plausible mechanism is a
  feedback:
  1. a faster face drains a shallow cell;
  2. the smaller volume raises its Perot velocity $`\sum\mathbf r_k Q_k/V`$;
  3. a larger $`w`$ speeds the face up.

  The critical limit, which counts the face's own velocity head, cannot
  stop this. D3 tests it.
- **What this means for the candidates.**
  - A cap at a continuity speed (N2 as first written) is the cell velocity
    under another name, so it would not bound the runaway.
  - What remains of the oblique error is the cuts. It needs the face
    speed itself made consistent along the course (N2′, §6) or the cuts
    made consistent (N6).

### 9.7 Commands of the second batch

Xeon E-2278G with its RTX 4000 SFF Ada, 2026-12-22, branch
`wps17-sgs-crossing` on `76d2af0` plus the uncommitted prototype switch (the
code of the commit that adds this section). The scripts are in the branch's
git-ignored run folder `test/wp1_runs/wps17/` and are not committed.

- **Ladder** (§9.2, §9.3), with `DIAG_DIR=wps17 DIAG_P=2 DIAG_T=2`
  (`d2/ladder.sh`):

  ```
  FLOODA5_SGS_MOM_PROTO=1 julia --project=. test/diag_sgs_mom_ladder.jl p1 oblique_channel,sgs_strip
    -- --sgs-mom-inflow crossing --sgs-mom-dt area --sgs-mom-residence on
  FLOODA5_SGS_MOM_PROTO=2 julia --project=. test/diag_sgs_mom_ladder.jl p2 oblique_channel,sgs_strip -- (the same)
  FLOODA5_SGS_MOM_PROTO=4 julia --project=. test/diag_sgs_mom_ladder.jl n1a
    oblique_channel,sgs_strip,channel_constriction,channel_transition,channel_jump -- (the same)
  FLOODA5_SGS_MOM_PROTO=8 julia --project=. test/diag_sgs_mom_ladder.jl n1b (the same cases) -- (the same)
  ```

  The `speedcap` and `crossing` rows are the ladder runs of the companion
  note (§5) and of HYDRAULICS §9.8.
- **Carlisle** (§9.4; `d2/carl.sh`), with `FLOODA5_SGS_MOM_PROTO` = 0, 1,
  2, 4 or 8:

  ```
  julia --project=. -t 8 FloodModel.jl --meshload test/wp1_runs/wps17/carl/carlisle_a5_res18_sgs.parquet --flow-model sgs
    --inflow-bci test/carlisle/carlisle_wgs84.bci --sim-duration 3600 --dt-max 10 --output-interval 300
    --sgs-momentum advection --sgs-mom-dt area --sgs-mom-residence on --sgs-mom-inflow speedcap|crossing
  ```

  The metrics come from the outputs (`d2/carl_metrics.jl`, `d2/carl_series.jl`,
  through `FO.read_var`). Velocities are the output's `velocity`; the cells
  include every wet cell.
- **D1** (§9.5): `scr/diag3.jl` runs `crossing` and `speedcap` in-process to
  3600 s with the Carlisle command above, keeps both end states, and
  evaluates passes A0–A2 and the face terms on `crossing`'s. The pressure
  gradient is taken from absolute water levels. The output is
  `diag/carl_d1.txt`.
- **Bit identity** (§9.1): `bitid/p0/run.sh`, `-t 4`, `--no-prep`, compared
  frame by frame with `scr/cmp_h5.jl`. *[third batch]* Repeated with bits
  16, 32 and 64 in the code as `bitid/p1/run.sh`.
- **Figures** 7 and 8: `scr/fig78.jl`, from the numbers above.

## 10. Third batch: D3, the shallow cells and the critical-flow limit (2026-12-22)

Everything in this section is new in the third batch. §10.1–10.6 are
measurements; §10.7 is the interpretation. Cell numbers here are the
model's own cell order in memory, as in §9.5. The output file numbers the
cells differently (§9.4's cell 27592 is 16548 here).

### 10.1 What was run

- **A step-by-step tracer.** `scr/d3_trace.jl` runs the model in-process
  with two hooks patched into the step loop of `run_simulation!` (in memory
  only; no committed code changes for it):
  - before each physics step, the levels and face geometry of chosen cells
    and their faces;
  - after it, the step's own terms on those faces: $`u_f`$, $`w`$, the
    residence rate, the momentum term's acceleration, the pressure gradient's,
    friction's, and the critical-limit flag (`--limiter-stats`, which does
    not change results).
  - For each chosen cell: depth, wet fraction, the Perot speed as the
    kernel uses it (capped), the Perot speed about the wet centroid without
    the cap, and the fastest face $`u_{max}`$.
  - Every step, for the whole domain: the fastest Perot cell, and the first
    time each cell passes 3 m/s.

  **Measured:** the hooks do not change the run. The per-step log of a
  traced run and of an untraced scan agree line for line over the 700 steps
  compared, and both have 215 cells past 3 m/s by 330 s.
- **A census** at the end of a run: for every wet cell with a face faster
  than 0.05 m/s, the uncapped Perot speed about the wet centroid over
  $`u_{max}`$, with its relief (mean bed less lowest bed), wet fraction and
  depth.
- **Three new prototype bits** under `FLOODA5_SGS_MOM_PROTO` (§9.1; still
  read only under `crossing`, still not recorded):

  | bit | what it changes |
  |---|---|
  | 16 | the critical-flow limit at the upstream cell's still-water level, with no velocity head (as under `--sgs-momentum none`) |
  | 32 | the cell velocity capped at its fastest face's speed, not twice it |
  | 64 | the critical-flow limit with the approach velocity head $`E_{in}/\Phi`$ only, not the face's own $`u_f^2/2g`$ |

  3 is `speedcap`, so 19 is `speedcap` + 16, 35 is `speedcap` + 32 and 67 is
  `speedcap` + 64. Unset, every run is bit-identical: test M12 checks this,
  and that 16 and 64 do nothing with `--sgs-critical off`; the bits conserve
  mass and run alike on `ka-cpu`. **Measured** as well: with the switch
  unset, the oblique channel at 26.565° (`none`, `advection`, `speedcap`,
  `crossing`, on the CPU and the GPU) and the A5 strip (`none`, `speedcap`)
  are identical frame by frame to the runs of §9.1, and 3 is still
  `speedcap` bit for bit.

### 10.2 Where the excess starts and how it travels (`crossing`)

**Measured.**
- **The first steps.** At step 3 (t = 13.8 s) the fastest Perot cell is
  29202, at 4.88 m/s, with 9 cells past 3 m/s. These are the cells around
  the three inflows (main: cell 29204; `cummersdale`: 1971; `harraby`: 7695).
  Under `speedcap` the first three steps are identical (same time steps,
  same fastest cell, 7 cells past 3 m/s).
- **The fronts.** From there the fast cells move downstream with the wetting
  fronts. Under `crossing`, 395 cells pass 3 m/s by 600 s; under `speedcap`,
  67.
- **One chain, step by step** (cells 5858 → 5851 → 5893 → 5894 → 5892;
  the last four are steep, lowest bed 11.07–11.13 m and mean bed
  12.6–13.6 m; Figure 9):
  - In its first seconds wet, each cell holds a few m³ (depth 0.02–0.14 m,
    wet fraction 0.005–0.12) while 1–7 m³/s pass through it.
  - Its Perot speed about the wet centroid is 3–45 m/s, so the cap at
    $`2u_{max}`$ binds. Cell 5851 runs at exactly $`2u_{max}`$ at every
    step from its first wet step (226.6 s) to the end of the trace (238 s).
  - The face into the next cell gets $`w`$ from that capped velocity. At
    each face's first step with $`Q > 0.05`$ m³/s, $`w`$ is 4.4, 4.8, 7.8
    and 7.1 m/s on the faces into 5851, 5893, 5894 and 5892, while their own
    $`u_f`$ is 0–2.5 m/s.
  - On those faces, at the same steps, the momentum term accelerates the flow
    at 1.9–15 m/s², and the pressure gradient at 0.06–0.50 m/s².
  - Cell 5851 is not filling or draining much: from 232.5 s to 237 s its net
    flux stays within ±0.45 m³/s, and its Perot speed about the wet centroid
    is still 30–35 m/s (Figure 9).
- **Over the eleven traced cells** (0–330 s, 3273 wet cell-steps, 10 263
  face-steps with $`Q > 0.05`$ m³/s):

  | | `crossing` (11 cells, 0–330 s) | `speedcap` (8 cells, 0–1250 s) |
  |---|---|---|
  | cell-steps with $`\lvert\bar{\mathbf u}\rvert`$ > 3 m/s | 3095 of 3273 | 2390 of 6944 |
  | … of them at the cap $`2u_{max}`$ | 2360 (76%) | 1842 (77%) |
  | … their depth, wet fraction (medians) | 0.26 m, 0.30 | 0.34 m, 0.20 |
  | … uncapped Perot about the wet centroid over $`u_{max}`$, median (p90) | 4.7 (16.8) | 9.1 (9.1) |
  | faces: $`w/u_f`$, median (p90) | 1.28 (3.72) | 1.00 (1.94) |
  | faces with $`u_f`$ > 3 m/s: $`w/u_f`$, median | 1.20 | 0.78 |
  | faces with $`u_f`$ > 3 m/s: momentum / pressure / friction accelerations, medians (m/s²) | +0.62 / +0.16 / −0.55 | −0.10 / +0.29 / −0.18 |
  | face-steps held at the critical limit | 211 of 10 263 (2%) | 377 of 18 820 (2%) |

  The traced cells are not a sample: they were chosen as the fastest. The
  `speedcap` cells include four of the `crossing` cells (5851, 5893, 5894,
  5328: dry or deep under `speedcap` at those times), three of its own fastest
  (16503, 16508, 7939), and 5698.

![A shallow cell on a steep bed: the Perot speed against its faces](img/crossing_fig9_shallow_cell.svg)

*Figure 9. Cell 5851 under `crossing`, from its first wet step. Left: its
Perot speed about the wet centroid without the cap (dashed), the speed the
kernel uses (capped at twice the fastest face), and the fastest face. Right:
its outflow face 14624, whose inflow velocity $`w`$ comes from the cells
upstream of 5851. On that face the momentum term accelerates the flow at
4.6–33.8 m/s², while the pressure gradient gives −0.09 to +0.11 m/s².*

### 10.3 Which cells: a census

The uncapped Perot speed about the wet centroid over $`u_{max}`$, for every
wet cell with a face faster than 0.05 m/s. **Measured.**

| | `crossing` at 600 s | `speedcap` at 3600 s |
|---|---|---|
| flowing wet cells | 628 | 1618 |
| … with the ratio above 2 (the cap binds) | 92 (14.6%) | 81 (5.0%) |
| wet fraction below 0.25: cells, ratio above 2 | 225, 60 (27%) | 361, 78 (22%) |
| wet fraction 0.25–0.6 | 160, 24 (15%) | 361, 3 (1%) |
| wet fraction 0.6 and above | 243, 8 (3%) | 896, 0 |
| median ratio, all flowing cells | 1.15 | 0.98 |

In both runs the cells whose Perot speed passes the cap are the partly wet
ones; in cells more than 60% wet the Perot speed is within the faces' speeds
(`speedcap`: median 0.89–1.04 by relief class). Relief does not separate
them as clearly (the classes are in `d3/stats.txt`).

### 10.4 The critical-flow limit

**Measured**, the momentum ladder (as §9.2) and Carlisle to 3600 s (as §9.4):

| variant | 0° | 26.6° | 45° | A5 strip δ | A5 strip storage | constriction − Borda | `channel_jump` chute / toe / downstream − 1-D |
|---|---|---|---|---|---|---|---|
| `speedcap` | −0.031 | +0.285 | +0.075 | −0.254 | 3.62 | +0.018 | 0.285 / 426 / −0.071 |
| `speedcap`, `--sgs-critical off` | −0.031 | +0.285 | +0.075 | −0.254 | 3.619 | +0.015 | 0.285 / 426 / −0.071 |
| `speedcap` + still-water limit (19) | −0.026 | +0.294 | +0.077 | −0.253 | 3.62 | +0.028 | **1.142 / none / none** |
| `speedcap` + approach head only (67) | −0.029 | +0.287 | +0.075 | −0.254 | 3.619 | +0.024 | **0.839 / 372 / +0.024** |
| `crossing` | −0.031 | +0.055 | −0.073 | −0.381 | 2.969 | +0.020 | 0.285 / 426 / −0.071 |
| `crossing`, `--sgs-critical off` | −0.031 | +0.055 | −0.073 | −0.381 | 2.969 | +0.017 | 0.285 / 426 / −0.071 |
| `crossing` + still-water limit (16) | −0.026 | +0.061 | −0.072 | −0.381 | 2.972 | +0.031 | **1.142 / none / none** |
| `crossing` + approach head only (64) | −0.029 | +0.056 | −0.073 | −0.382 | 2.969 | +0.025 | **0.839 / 372 / +0.024** |

With the still-water limit no jump forms on `channel_jump`: the limit holds
the supercritical chute back (depth 1.14 m against the 1-D 0.30 m). With the
approach head only, the chute is held back part of the way (0.84 m) and the
jump forms 55 m further upstream than without it (the 1-D toe is at
404.5 m). Bit 64 also moves `channel_transition`'s drawdown from −0.405
(`speedcap`) and −0.402 (`crossing`) to −0.375 and −0.371 m (Borda −0.423,
energy −0.454). The Cartesian strip is −0.279 m in every row.

| Carlisle to 3600 s | steps | storage (m³) | cells > 3 m/s (> 5) at 3600 s | fastest at 3600 s (m/s) | fastest in any frame (m/s) |
|---|---|---|---|---|---|
| `speedcap` | 5222 | 615 432 | 0 (0) | 2.81 | 5.22 |
| `speedcap`, `--sgs-critical off` | 5248 | 615 424 | 0 (0) | 2.77 | 5.61 |
| `speedcap` + still-water limit (19) | 4136 | 616 205 | 0 (0) | 1.78 | 1.91 |
| `speedcap` + approach head only (67) | 4265 | 616 127 | 0 (0) | 2.36 | 2.51 |
| `crossing` | 18 982 | 578 449 | 40 (25) | 46.9 | 69.4 |
| `crossing`, `--sgs-critical off` | 19 144 | 568 875 | 57 (28) | 44.2 | 69.1 |
| `crossing` + still-water limit (16) | **4391** | **612 067** | **0 (0)** | 2.01 | 2.01 |
| `crossing` + approach head only (64) | 20 514 | 593 915 | 36 (22) | 58.2 | 58.2 |
| N1b (8) | 5790 | 616 301 | 2 (1) | 25.4 | 25.4 |
| N1b + still-water limit (24) | 4110 | 616 615 | 0 (0) | 1.80 | 1.91 |

Frame by frame, `crossing` + 16 stays at 1.9–2.0 m/s and N1b + 16 at
1.7–1.9 m/s from 300 s on (`d3/carl_series_1.txt`). `crossing` + 64 has
13–40 cells above 3 m/s in every frame from 310 s (`d3/carl_series_2.txt`).

![Carlisle: steps and storage for the D3 variants](img/crossing_fig10_d3_carlisle.svg)

*Figure 10. Carlisle to 3600 s: steps over `speedcap`'s, and storage change
against `speedcap`, for each scheme with the critical limit as released
(base), switched off, at the still-water level (16), with the approach head
only (64), and with the cell velocity capped at its fastest face (32).*

### 10.5 The cell velocity capped at its fastest face (bit 32)

**Measured.**

The ladder (as §10.4; `channel_transition`: drawdown / upstream level −
Borda, m) and Carlisle to 3600 s:

| variant | 0° | 26.6° | 45° | A5 strip δ | A5 strip storage | constriction − Borda | transition | `channel_jump` |
|---|---|---|---|---|---|---|---|---|
| `speedcap` | −0.031 | +0.285 | +0.075 | −0.254 | 3.62 | +0.018 | −0.405 / −0.007 | 0.285 / 426 / −0.071 |
| `speedcap` + cap at $`u_{max}`$ (35) | −0.031 | +0.285 | +0.075 | −0.253 | 3.619 | +0.019 | −0.405 / −0.007 | 0.285 / 426 / −0.071 |
| `crossing` | −0.031 | +0.055 | −0.073 | −0.381 | 2.969 | +0.020 | −0.402 / −0.010 | 0.285 / 426 / −0.071 |
| `crossing` + cap at $`u_{max}`$ (32) | −0.031 | +0.055 | −0.057 | −0.373 | 3.007 | +0.021 | −0.402 / −0.010 | 0.285 / 426 / −0.071 |

| Carlisle to 3600 s | steps | storage (m³) | cells > 3 m/s (> 5) at 3600 s | fastest at 3600 s (m/s) | fastest in any frame (m/s) |
|---|---|---|---|---|---|
| `speedcap` + cap at $`u_{max}`$ (35) | 4725 | 616 916 | 0 (0) | 2.23 | 2.43 |
| `crossing` + cap at $`u_{max}`$ (32) | 5985 | 610 238 | 1 (1) | 18.9 | 19.3 |

- On the ladder the cap changes `speedcap` by at most 0.001 m, and
  `crossing` by 0.016 m at 45° and 0.008 m on the strip, which stays 0.11 m
  below the analytic level.
- At Carlisle it takes `crossing` from 3.64 to 1.15 times `speedcap`'s steps
  and from −6.0% to −0.8% of its storage. One cell is still fast: above
  3 m/s in the frames from 310 s, 14–19 m/s from 1212 s
  (`d3/carl_series_2.txt`). Which cell it is was not looked up.
- Under `speedcap` the cap cuts the steps by 10% and leaves the storage
  within 0.3%.

### 10.6 N1b's fast cell

Cell 16548 (the output's 27592), N1b, traced 1300–1560 s. **Measured.**
- It is a slowly draining pond: depth 0.146 m at 1300 s, falling to
  0.086 m by 1410 s and then steady; wet fraction 0.67 to 0.60.
- Its Perot speed is at the cap ($`2u_{max}`$, 7.5–8.5 m/s) at every traced
  step; uncapped about the wet centroid it is 20–47 m/s (median 11 times
  $`u_{max}`$).
- Its fastest face runs at 3.7–4.3 m/s. On the slower faces
  $`w/u_f`$ is 1.93 (median, from N1b's face speeds: 2.04), the momentum
  term gives +1.1 m/s² against an adverse pressure gradient of −0.34 m/s²,
  and every one of those face-steps (878) is held at the critical limit.

### 10.7 Interpretation of the third batch

**Interpretation** throughout, from §10.2–10.6:
- **Why shallow cells' velocities exceed their faces' speeds.** The SGS cell
  stores its water at one level: on a steep cell that is a pond at the low
  side, a few m³. The water running across the cell from its inflow face
  to its outflow face is not in that volume. The Perot velocity divides the
  momentum flux through the whole cell, $`\sum \mathbf r_k Q_k`$, by the
  pond's volume, so it is the speed water would need to cross the cell in
  that volume: 3–45 m/s. That is a geometric property of partly wet cells
  on slopes, present under both options (§10.3), not a feedback.
  HYDRAULICS §9.8 records the same property on `channel_jump`'s chute: a
  25 m block holds 38 m³ where the sheet of water on it holds 150 m³. The cap at
  $`2u_{max}`$ is what bounds it, and in those cells the cap, not the flow,
  sets the cell velocity.
- **What turns it into a runaway.** Any inflow velocity built from the cell
  velocities (`crossing`, P1, N1a) passes the capped value, about twice the
  fastest face, to the next face. Where that face is slower, the momentum
  term pulls it up at rates 10–100 times the pressure gradient. As the next
  cell wets it is partly wet too, its cap binds at twice its now faster
  face, and so on down the front. This is the feedback suspected in §6:
  it runs downstream through the cap, not round a loop in one cell.
  `speedcap` caps $`w`$ at the face's own speed, so on its fast faces the
  momentum term decelerates (−0.10 m/s²) and the same capped cell velocities
  do no harm beyond the time step.
- **The critical-flow limit.** Most of the runaway faces leave shallow cells
  steeply. At the still-water level the critical limit holds them back, and
  the runaway does not start (`crossing` + 16: fewer steps than `speedcap`,
  storage −0.5%). With the velocity head in the limit's energy level, the
  limit rises with the speed it should bound, and binds on 2% of the traced
  face-steps; switching it off changes almost nothing. So the limit as
  written for momentum (0.19.0, HYDRAULICS §9.8) does not bound the flow it
  was meant to. The still-water limit has its own cost: it holds back
  genuinely supercritical flow: `channel_jump`'s chute, under both schemes.
  HYDRAULICS §9.2 notes the same on the steep outlet reach of `sgs_strip`.
  Bit 64 shows that the face's own velocity head is what lets the chute
  through, and that it is not what lets `crossing` run away: without it the
  approach head, fed by the same fast faces upstream, lifts the limit just
  as well. A limit on these lines cannot tell a chute from a runaway; the
  difference is whether the face is being accelerated by $`w > u_f`$.
- **N1b.** Its fast cell is the same picture with a different source: the
  face speed of one fast inflow, carried as $`w`$ onto the slower outflow
  faces of a pond, against the gradient, with the critical limit binding.
- **What it says about the inflow velocity.** In partly wet cells the cell
  velocity is not a velocity of the water, so no inflow velocity should be
  built from it there without a bound. Bit 32 bears this out: bounding the
  cell velocity at its fastest face, with the inflow still uncapped, removes
  most of the runaway without touching the ladder (§10.5). It is a limiter,
  though: it says how fast the water cannot be, not how fast it is.

### 10.8 Commands of the third batch

Xeon E-2278G, 2026-12-22, branch `wps17-sgs-crossing` on `96914ff` plus the
prototype bits 16, 32 and 64 (the code of the commit that adds this
section). Scripts in `test/wp1_runs/wps17/` (git-ignored):
- **Traces and censuses** (`scr/d3_trace.jl TAG INFLOW TEND scan|trace
  [CELLS] [T_FROM]`, with `FLOODA5_SGS_MOM_PROTO`; Carlisle A5 res 18,
  `--sgs-mom-dt area --sgs-mom-residence on --limiter-stats`, as §9.7):

  ```
  julia --project=. -t 4 test/wp1_runs/wps17/scr/d3_trace.jl xc_scan crossing 600 scan
  julia --project=. -t 4 test/wp1_runs/wps17/scr/d3_trace.jl sc_scan speedcap 3600 scan
  julia --project=. -t 4 test/wp1_runs/wps17/scr/d3_trace.jl xc_tr crossing 330 trace 7874,2889,5851,5892,5893,5894,5271,5283,5285,5288,5328 0
  julia --project=. -t 4 test/wp1_runs/wps17/scr/d3_trace.jl sc_tr speedcap 1250 trace 16503,16508,7939,5698,5851,5893,5894,5328 0
  FLOODA5_SGS_MOM_PROTO=8 julia --project=. -t 2 test/wp1_runs/wps17/scr/d3_trace.jl n1b_tr2 crossing 1560 trace 16548 1300
  julia --project=. -t 2 test/wp1_runs/wps17/scr/d3_trace.jl xc_cen crossing 600 scan
  julia --project=. -t 2 test/wp1_runs/wps17/scr/d3_trace.jl sc_cen speedcap 3600 scan
  ```

  Summaries: `scr/d3_stats.jl`, `scr/d3_census.jl`, `scr/d3_show.jl`; their
  output is `d3/stats.txt`.
- **Ladder** (`d3/ladder.sh`, `ladder2.sh`, `ladder3.sh`):
  `test/diag_sgs_mom_ladder.jl` on `oblique_channel`, `sgs_strip`,
  `channel_constriction`, `channel_jump` (and `channel_transition` for bits
  32 and 64), with `--sgs-mom-dt area --sgs-mom-residence on` and either
  `--sgs-critical off` or `FLOODA5_SGS_MOM_PROTO` = 16, 19, 32, 35, 64, 67.
- **Carlisle** (`d3/carl.sh`, `carl2.sh`, `carl3.sh`): the command of §9.7
  with `--sgs-critical off` or the prototype bits; metrics by
  `d3/carl_metrics.jl` and `d3/carl_series.jl`.
- **Figures** 9 and 10: `scr/fig910.jl`, from the `xc_tr` trace and the
  Carlisle numbers above.
- **Tests:** `FLOODA5_NO_VIS=1 julia --project=. -t 4 test/test_sgs_momentum.jl`
  (M1–M12) passes.

## 11. Fourth batch: the review's evidence plan (2026-12-23)

An independent review of SGS momentum (2026-12-23) agreed with §10. It
proposed `speedcap` with `--sgs-mom-dt area --sgs-mom-residence on` as the
candidate scheme. It made seven findings on the code (F1–F7) and set four
tests, each with a prediction. This section runs them. §11.1–11.5 are
measurements, with each prediction's verdict; §11.6 is the interpretation.
Branch `wps19-sgs-evidence`, which starts from `wps17-sgs-crossing` at
`b8a2866`.

### 11.1 What was run

- **Three more prototype bits.** `FLOODA5_SGS_MOM_PROTO` is still
  diagnosis-only and still not recorded in the output. It is now read under
  `--sgs-mom-inflow speedcap` as well as under `crossing`, and takes a mask
  from 0 to 1023. Bits 1–8 act under `crossing` only.

  | bit | what it changes | the review's finding |
  |---|---|---|
  | 128 | the momentum form's rate $`\Phi/V_u`$ is capped at $`(w + u_f)/(2L^*)`$, so the term recovers at most Bernoulli's head $`(w^2 - u_f^2)/(2L^*)`$ | F1/F2: $`V_u`$ is a pond on a steep cell, so the term can create energy |
  | 256 | the velocity form reads the last step's flow area itself | F6: `face_A` holds $`A L/L_e`$ with the last step's $`L_e`$ but is read back with this step's |
  | 512 | the Perot cap of bit 32 ($`1\cdot u_{max}`$) only in partly wet cells: $`1\cdot u_{max}`$ at a wet fraction of 0.25 or less, $`2\cdot u_{max}`$ from 0.6, linear between | F5: bit 32 caps uniform flow that does not run along a face normal |

  Bit 256 keeps the area in `xcx`, an array that `crossing` uses, so it is
  refused under `crossing`. With the switch unset every run is unchanged:
  `speedcap` on W39X repeats the Xeon's Carlisle run of §9.4 exactly (5222
  steps, 615 432 m³, to the digits printed). M12 and the new M13 pass; M13 runs each bit on
  `ka-cpu` against the CPU, and the bound of bit 128 by hand.
- **Machine.** W39X (AMD Ryzen Threadripper 9970X, 32 cores), with 2–4
  threads per run, 2026-12-23. Commands are in §11.7.
- **The scheme.** Every run marked "`speedcap`" below has
  `--sgs-momentum advection --sgs-mom-inflow speedcap --sgs-mom-dt area
  --sgs-mom-residence on`, plus the bits named.

### 11.2 Item 1: the oblique channel against the channel's width

The review's hypothesis (F4): at 26.565° the 15 m channel cuts a y-face
(normal north–south) over $`15/\sin 26.6° = 33.5`$ m, which is longer than
the 25 m face. So the channel is not sub-grid there. Blocks of 50 m and 75 m
make $`W/\Delta x`$ 0.3 and 0.2, and the cut 0.67 and 0.45 of the face.

**Method.** `oblique_channel`'s own DEM (5 m pixels) and inflow; SGS meshes
of whole 5, 10 and 15-pixel blocks with pixel tables (as the case, through
`block_dem.jl`); 3 h at 25 m³/s.
- **Level error:** the mean over the reach s = 400–1000 m of the cell level
  less the analytic level, over the cells within half a block of the axis
  (the case's measure).
- **a_p:** the flow-path factor of the faces in the reach with
  $`\lvert Q \rvert`$ > 1 m³/s, from `_sgs_path` at the end state's levels,
  as pass A0 takes it. Medians.

**Measured** at 26.565° (level − analytic, m):

| block | $`W/\Delta x`$ | y-face cut / face | `none` | plain `advection` (projection) | `speedcap` | `speedcap` + 896 | y-face $`a_p`$ | x-face $`a_p`$ |
|---|---|---|---|---|---|---|---|---|
| 25 m | 0.6 | 1.34 | +0.082 | +0.445 | +0.285 | +0.285 | 0.81 (22 faces) | 0.96 (32) |
| 50 m | 0.3 | 0.67 | +0.052 | +0.307 | **+0.064** | +0.064 | 0.59 (5) | 0.91 (11) |
| 75 m | 0.2 | 0.45 | +0.078 | +0.263 | **+0.080** | +0.080 | 0.50 (4) | 0.90 (7) |
| $`\cos\varphi`$ | | | | | | | 0.447 | 0.894 |

The same blocks at the other two angles (`none` / `speedcap`):

| block | 0° | 45° | 45°: $`a_p`$ (both faces; $`\cos\varphi`$ 0.707) |
|---|---|---|---|
| 25 m | −0.030 / −0.031 | +0.060 / +0.075 | 0.89 |
| 50 m | −0.057 / −0.062 | +0.092 / +0.098 | 0.80–0.83 |
| 75 m | not valid (the channel's axis lies on a row of block faces) | +0.103 / +0.106 | 0.77–0.79 |

- The reach holds 22, 11 and 11 cells at 26.6° (45°: 17, 9 and 5).
- At 50 m and 75 m every scheme runs at `--dt-max` (2 s; 5400 steps).
  At 25 m the steps are: `none` 5400, projection 7148, `speedcap` 9540,
  `speedcap` + 128 8169, `speedcap` + 896 8194.
- The plain projection stays 0.26–0.45 m high at every block size: the
  staircase turn of §1 does not go away when the channel becomes sub-grid.

**Verdict: partly held.**
- At 26.6°, $`W/\Delta x \le 0.3`$, the error is within ±0.10 m under
  `speedcap` (+0.064, +0.080) and under `none` (+0.052, +0.078).
  `speedcap` and `none` now agree within 0.012 m, against 0.20 m at 25 m.
- The y-face $`a_p`$ falls towards $`\cos\varphi`$, but is not near 0.45 at
  0.3: it is 0.59 at 0.3 and 0.50 at 0.2.
- The saw that costs `speedcap` +0.285 m at 25 m is therefore not generic.
  It belongs to a channel wider than its cut faces allow. On this evidence
  N6 (consistent cuts) is not justified.
- The angles do not all come together, though. With larger blocks 45° drifts
  up, to +0.106 m at 75 m (just outside ±0.10 m), and its $`a_p`$ stays
  above $`\cos\varphi`$. 0° moves down to −0.06 m at 50 m. Both happen under
  `none` too, so this residual is not in the momentum terms.

### 11.3 Item 2: the energy bound (bit 128)

**Measured.** The ladder ([sc] = `speedcap`; levels in m; fronts at 120 s,
m):

| variant | 0° | 26.6° | 45° | A5 strip δ / storage | constriction − Borda | transition: drawdown / upstream − Borda | jump: chute / toe / downstream − 1-D | Ritter front, the case's `front01` (exact 706.5) | Stoker bore (exact 500.0) / plateau (exact 1.103) |
|---|---|---|---|---|---|---|---|---|---|
| `speedcap` | −0.031 | +0.285 | +0.075 | −0.254 / 3.619 | +0.018 | −0.405 / −0.007 | 0.285 / 426 / −0.071 | 576.3 | 496.6 / 1.115 |
| + 128 | −0.031 | +0.285 | +0.075 | −0.254 / 3.619 | **+0.049** | −0.402 / −0.006 | 0.282 / 426 / −0.072 | **399.7** | **450.9 / 1.132** |
| + 256 | −0.031 | +0.285 | +0.075 | −0.254 / 3.619 | +0.018 | −0.405 / −0.007 | 0.285 / 426 / −0.071 | 576.3 | 496.6 / 1.115 |
| + 512 | −0.031 | +0.285 | +0.075 | −0.253 / 3.619 | +0.018 | −0.405 / −0.007 | 0.285 / 426 / −0.071 | 576.3 | 496.6 / 1.115 |
| + 896 (all three) | −0.031 | +0.285 | +0.075 | −0.254 / 3.619 | **+0.062** | −0.402 / −0.006 | 0.282 / 426 / −0.072 | **399.7** | **450.9 / 1.132** |

Carlisle A5 res 18 to 3600 s (CPU, 4 threads per run):

| run | steps | storage at 3600 s (m³) | cells > 3 m/s (> 5) at 3600 s | fastest cell at 3600 s (m/s) | fastest in any frame (m/s) |
|---|---|---|---|---|---|
| `speedcap` | 5222 | 615 432 | 0 (0) | 2.81 | 5.22 |
| + 32 | 4725 | 616 916 | 0 (0) | 2.23 | 2.43 |
| + 128 | **5796** | 616 216 | **2 (1)** | **11.64** | 11.64 |
| + 256 | 5202 | 615 416 | 0 (0) | 2.76 | 4.98 |
| + 512 | **4920** | 615 847 | 0 (0) | 2.36 | 2.37 |
| + 640 (128 + 512) | 4903 | 616 514 | 0 (0) | 2.35 | 2.35 |
| + 896 (all three) | 4903 | 616 510 | 0 (0) | 2.35 | 2.35 |

- Under bit 128 the fast cell is 23299 of the output file: 11.6 m/s at a
  depth of 0.15 m, where `speedcap` has 0.78 m. It is the cell that also
  gives `speedcap`'s fastest frame (5.22 m/s at 2112 s).
- On the 25 m oblique channel bit 128 cuts the steps from 9540 to 8169 and
  leaves the level as it was (§11.2).

**Verdict: did not hold.**
- The ladder does not stay unchanged to millimetres. `channel_constriction`
  moves by +0.031 m (+0.044 m with 896, now outside its ±0.05 m mark).
- The dam-break fronts slow: Ritter's front at 120 s goes from 576 to 400 m
  (exact 706), and Stoker's bore from 497 to 451 m (exact 500).
- At Carlisle, bit 128 alone gives more steps (+11%) and a fast cell, not
  fewer. With 512 the fast cells go, but that is 512's doing (compare 512
  alone).

### 11.4 Item 3: the last step's flow area (bit 256)

**Measured** (the tables of §11.3):
- The dam-break runs with bit 256 are bit-identical to those without it,
  every frame and every variable (`scr/cmp_h5.jl`).
- On the steady cases the metrics agree with `speedcap`'s to the digits
  printed, though the runs differ (their frame times differ).
- Carlisle: 5202 steps against 5222, storage −16 m³, fastest frame
  4.98 m/s against 5.22.

**Verdict: half held.**
- Steady cases do not move.
- The Ritter front does not move either: its 576 m against 706 m is not F6.
  On a flat bed a wet cell is fully wet, so the flow path is the face's own
  length, $`L_e`$ never changes, and bit 256 changes nothing.
- F6 is real wherever the flow path moves (Carlisle's results move), but
  its effect there is small.

### 11.5 Item 4: the Perot cap in partly wet cells only (bit 512)

**Measured.** M1 and M2 of `test/test_sgs_momentum.jl` (uniform flow set
by hand, interior cells; M2 over faces whose cells have only interior
neighbours), run with the bits (`r/m1chk.jl`):

| mesh | M1, relative error of the Perot velocity: bit 0 / 32 / 512 | cells capped by 32 | M2, worst imbalance of the terms: bit 0 / 32 / 512 |
|---|---|---|---|
| hex | 1e-11 / **0.132** / 1e-11 | 23 of 23 | 6e-10 / **0.066** / 6e-10 |
| Voronoi | 3e-11 / **0.120** (median 0.035) / 3e-11 | 73 of 81 | 1e-10 / **0.243** / 1e-10 |
| tri-equi | 2e-11 / 1e-5 / 2e-11 | 0 of 90 | 3e-11 / 7e-6 / 3e-11 |
| rotated squares | 3e-11 / **0.136** / 3e-11 | 85 of 85 | 2e-11 / **0.145** / 2e-11 |

On tri-equi the test velocity (0.7, −0.4) happens to run along a face
normal, so 32 does not bind there.

**Measured.**
- Ladder: unchanged (§11.3).
- Carlisle: 4920 steps against 5222 (−5.8%), storage +415 m³ (+0.07%), and
  no cell above 3 m/s in any frame (fastest 2.37 m/s against 5.22).
- Bit 32 at Carlisle does a little more (4725 steps), but it fails M1/M2.

**Verdict: held.** Bit 32 fails M1 by 12–14% on three of the four
families, as F5 predicted. Restricted to partly wet cells (512), the cap
leaves M1/M2 exact and the ladder unchanged, and keeps most of the Carlisle
gain.

### 11.6 Interpretation of the fourth batch

**Interpretation**, from §11.2–11.5:
- **The 26.6° oblique failure at 25 m is a test outside the scheme's
  regime, not a generic saw.** Once the channel's cuts fit inside the faces,
  `speedcap` and `none` agree, and both are within the check at 26.6°. The
  oblique case at 25 m measures a channel that is not sub-grid on its
  y-faces. Its ±0.10 m check (and §6's release criterion "every angle, every
  mesh") should be read for $`W/\Delta x \lesssim 0.3`$. The 45° drift at
  larger blocks is a separate residual, in `none` as well.
- **The energy bound is the wrong fix for F1/F2.** In a bore or a front the
  momentum form is the right physics: momentum is conserved and energy is
  dissipated, so the momentum form legitimately exceeds Bernoulli there.
  Capping it slows every front and moves Borda's expansion. Whatever creates
  energy on Carlisle's steep cells is not removed by capping this rate
  everywhere: 128 alone makes Carlisle worse. A bound would at least have to
  leave expansions and fronts alone, and none of the evidence here says how
  to tell them from the steep-cell case at the face.
- **F6 is a consistency bug with little effect.** Worth fixing when the
  code is next touched (store the area, not $`A L/L_e`$, or keep $`L_e`$;
  either way the checkpoint must carry it). It does not explain the Ritter
  front.
- **The partly-wet Perot cap is the measure that works.** It acts only
  where §10 found the excess (cells less than about a quarter wet), passes
  the exactness tests, changes no ladder case, and removes Carlisle's fast
  cells with 6% fewer steps. Its thresholds (0.25, 0.6) are this
  prototype's choice and have not been tuned.

### 11.7 Commands of the fourth batch

W39X, branch `wps19-sgs-evidence` at the commit that adds bits 128, 256 and
512. Scripts are in `test/wp1_runs/wps19/r/` (git-ignored), and the outputs
copied back are in `test/wp1_runs/wps19/res/`.
- **Item 1** (`r/width.jl`, `r/width2.jl` for 0° and 45°, each run by
  `r/wrun.jl`, in-process, so that the end state is kept for $`a_p`$):

  ```
  julia --project=. cases/scripts/oblique_channel_dem.jl width/K10 26.565
  julia --project=. cases/scripts/block_dem.jl width/K10/dem5.tif width/K10/demK.tif 10
  julia --project=. --threads 1 FloodModel.jl --meshgen-cartesian width/K10/demK.tif --dem width/K10/dem5.tif
    --meshout width/K10/m_sgs_px.parquet --flow-model sgs --sgs-sampling pixels --mesh-only
  FLOODA5_SGS_MOM_PROTO=896 julia --project=. -t 2 r/wrun.jl width/K10 50 fix896 --
    --meshload width/K10/m_sgs_px.parquet --flow-model sgs --inflow-point 50.999942045,0.00029136,width/K10/inflow.csv
    --manning-n 0.035 --sim-duration 10800 --dt-max 2 --output-interval 600
    --sgs-momentum advection --sgs-mom-inflow speedcap --sgs-mom-dt area --sgs-mom-residence on
  ```

  (likewise K5 and K15; `none` without the `--sgs-*` flags, the
  projection with `--sgs-momentum advection` alone).
- **Ladder** (`r/lad.jl`): `FLOODA5_SGS_MOM_PROTO=B DIAG_DIR=wps19 DIAG_P=4
  DIAG_T=2 julia --project=. test/diag_sgs_mom_ladder.jl TAG
  oblique_channel,sgs_strip,channel_constriction,channel_transition,channel_jump,dam_break_1d
  -- --sgs-mom-inflow speedcap --sgs-mom-dt area --sgs-mom-residence on`,
  for B = 0, 128, 256, 512, 896.
- **Carlisle** (`r/carl.jl`): §9.7's command with `--sgs-mom-inflow speedcap
  --sgs-mom-dt area --sgs-mom-residence on`, `-t 4`, and
  `FLOODA5_SGS_MOM_PROTO` = 0, 32, 128, 256, 512, 640, 896. The mesh is the
  layout-5 mesh of §9.4, copied over. The fast cells were found with
  `r/fast.jl`.
- **M1/M2 with the bits:** `r/m1chk.jl`. **Tests:**
  `FLOODA5_NO_VIS=1 julia --project=. -t 4 test/test_sgs_momentum.jl`
  (M1–M13) passes.
- **Not verified:**
  - the bits on the GPU;
  - `ci/run_tests.sh`;
  - item 1 on irregular meshes (T1);
  - the reach statistics at 50 m and 75 m, which rest on 5–11 cells;
  - why bit 128 makes cell 23299 shallow and fast;
  - the 512 thresholds, which are untuned.
