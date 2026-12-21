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

## Summary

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

*[second batch]* Revised list:
- **The critical-flow limit at Carlisle.** That it cannot bind on a face
  whose own velocity head is in its energy level is read from the code
  (§9.5). No run tests it (D3).
- **The feedback in shallow cells.** That a faster face drains a shallow
  cell and so raises its Perot velocity is an interpretation (D3).
- **N1b at `channel_constriction`.** Why N1b moves the constriction from
  +0.018 to +0.086 m against Borda was not diagnosed. The constriction is
  aligned with the cells, so the change is not a direction effect, but the
  case was not inspected.
- **N1b's single fast cell at Carlisle.** Cell 27592 (lon −2.94488,
  lat 54.90180, bed 7.9 m) runs at about 24 m/s from 1500 s, at depth
  0.09 m (`speedcap`: 0.79 m). Not diagnosed.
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
(lon −2.94488, lat 54.90180, bed 7.9 m), at depth 0.09 m, where `speedcap`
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
  frame by frame with `scr/cmp_h5.jl`.
- **Figures** 7 and 8: `scr/fig78.jl`, from the numbers above.
