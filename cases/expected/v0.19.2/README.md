# Expected values as of 0.19.2

`carlisle`'s metrics as they stood up to 0.19.2 (recorded at 0.14.2, 66a0adb8,
on the Ryzen 9 9950X3D), kept as the record when 0.20.0 stopped rain falling
on inert cells (NaN bed). The A5 res 18 mesh has 33 such cells (16 256 m², at
the edge of the DEM); the 10 mm/h of the case put 975 m³ into them over the
6 h, which never left and was counted as input. Only the three A5 runs with
rain moved; they were re-recorded on an Intel Xeon E-2278G:

| run | storage at 6 h | vol_added (log) | what moved |
|---|---|---|---|
| `a5_swe` | 2 640 627 → 2 639 652 m³ (−3.7e-4) | −975 m³ | the inert cells' water only; every other cell bit-identical |
| `a5_sgs` | 1 774 840 → 1 774 558 m³ (−1.6e-4) | −975 m³ | every other cell bit-identical; 694 m³ less boundary outflow (rain on inert boundary cells used to leave through their ghost edges) |
| `a5_li` | 3 296 070 → 3 295 472 m³ (−1.8e-4) | −1 870 m³ | the inert cells' depth entered the CFL step, so the step sequence drifts slightly from t ≈ 1 750 s, which the A5 standard solver amplifies (rms Δh 2.8 cm over wet cells against the 0.19.2 code on the same machine; storage of the other cells +3.4e-5) |

The physical checks of the case pass before and after. The other runs
(Cartesian 20 m: no inert cells; `a5_li_norain`: no rain) do not move: the
Cartesian standard run is bit-identical to the 0.19.2 code. `cart_li`'s
`speed_ratio_deep` and `rms_dh` differ from the recorded values by ~1e-6 on
the Xeon with either version (machine round-off, not this change).

`a5_li` was recorded on the Xeon, where the 0.19.2 code already gave a storage
8e-5 above the 9950X3D's: re-record it on the 9950X3D (`cases/run.jl run
carlisle --jobs a5_li --fresh`, then `baseline` and keep the other jobs) to
check it there.

To reproduce these values, check out tag `v0.19.2` and run the case there.
