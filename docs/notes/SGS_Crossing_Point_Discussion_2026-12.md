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
command in §7) or **interpretation** (a reading of those numbers that still
needs a test).

## Summary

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

**Recommended order:**
1. D2 and D1 (an afternoon).
2. N1, the cheapest test of the main measured cause.
3. N2 with N4's course (they share the A1 loop), with T1 set up alongside.
4. N3 only if a tail remains.
5. N5 and N6 last.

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

- **The cause of the strip's error.** That the forcing of §4.3 accounts for
  all of the strip's −0.11 m. N1 tests it.
- **Carlisle.** That the Carlisle runaway is the same forcing, and what the
  terrain is at those cells. D1 covers both.
- **Direction on natural channels.** Whether the direction error is larger on
  Carlisle's bending channels than on the straight strip.
- **The oblique gain.** That part of the oblique channel's gain is
  compensation (§3's caveat).
- **Coverage.** The angle and ratio statistics come from one state of each
  run, the end of the run. The figures' layout was checked in a browser
  (Chrome) from the SVG files.
