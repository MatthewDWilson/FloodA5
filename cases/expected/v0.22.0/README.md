# Expected values as of 0.22.0

`channel_jump`'s and `dam_break_1d`'s metrics recorded before 0.23.0, kept as
the record when 0.23.0 re-recorded the two cases:

- `channel_jump` has two more runs (`sgs25_adv_fix`, `sgs25_adv_fix_c035`:
  `--sgs-momentum advection` with the chute's time-step fixes,
  `--sgs-mom-dt area --sgs-mom-residence on`, at Courant 0.5 and 0.35;
  TEST_CASES §2i). The existing runs did not move.
- `dam_break_1d`'s `mass_balance_rel` divided the conservation error by
  `max(volume applied, eps())`; the dam breaks apply nothing (their water
  is the initial volume), so a round-off error gave values such as 32768.
  It is now the error over the applied and initial volume
  (`FA.mass_balance_rel`). No run moved.

The 0.23.0 values were recorded on another machine (Windows, Intel, Julia
1.12.6) than these (Ryzen 9 9950X3D); the metrics of the existing runs agree
with these to about 1e-16 relative (last digits), within the 1e-6 tolerance.
