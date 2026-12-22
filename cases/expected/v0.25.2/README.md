# Expected values as of 0.25.2

0.26.0 (the source-aware time step, `--dt-source on` the default) re-recorded
`channel` and `oblique_channel` (below). The values before are not copied
here: they are the files as they were up to 0.25.2. For `channel`,

    git show d6d5086:cases/expected/channel.toml

(d6d5086: the merge of 0.25.2; the values were recorded with 0.9.9,
8949d039, on 2026-12-08).

What moved, and why: the bound set 1–9 steps of each run (read in 14 of the
16 logs; 8.3–8.5 s instead of `--dt-max` 10 s on the 22 m meshes, 3.3–3.4 s on
the 11 m ones; SWE 3.3–3.4 and 1.3 s). All six physical checks pass with the
new runs, as the recorded ones did; 39 of 129
metrics were outside the case's 1e-6 of the old values (CHANGELOG 0.26.0,
"Results").

| metric | 0.25.2 | 0.26.0 |
|---|---|---|
| `series / li_a5_r18_rms` | 1.101217441 | 1.101214786 |
| `series / li_a5_r18_spread` | 0.1052280135 | 0.1052300304 |
| `series / li_a5_r19_spread` | 0.3124442358 | 0.3124464841 |
| `series / swe_a5_r18_spread` | 0.1301632529 | 0.1264227147 |
| `series / swe_cart_r18_rms` | 0.8657556105 | 0.9036244722 |
| `series / swe_cart_r18_spread` | 0.2570067673 | 0.3228528083 |
| `chan_cart_r18_a45_o00_swe / deta` | 0.9846690554 | 1.050515096 |
| `chan_cart_r18_a45_o00_swe / outflow` | 0.9746322684 | 1.036306533 |
| `chan_cart_r18_a45_o00_swe / unsteady` | 0.1263784827 | 0.09873165262 |
| `chan_a5_r18_a00_o00_swe / outflow` | 0.9557617761 | 0.9398204647 |
| `chan_a5_r18_a00_o00_swe / spill` | 2.81736254 | 2.113021873 |
| `chan_a5_r19_a00_o00_swe / outflow` | 0.981262026 | 0.9944280527 |
| `chan_a5_r18_a00_o00_li / outflow` | 1.000967699 | 1.000694074 |
| `chan_cart_r18_a00_o00_li / outflow` | 1.000016717 | 0.9998412168 |

The new values come from runs made by the code of this change before its
version string was set (the file's `flooda5_version` says 0.25.2, commit
28af739): 11 runs at the jobs' 4 threads and 5 at `-T 2`, on the machine of
the agent session that made the change (not identified; whether it is the
machine of the old values is not known). `point_spread`, which the bound
does not touch, reproduced its recorded values there to the case's 1e-6. The
old runs were not repeated with `--dt-source off`, so that the differences
come from the bound alone is inferred, not shown.

## oblique_channel

Re-recorded with 0.26.0 as well; its values before (recorded with 0.14.2,
66a0adb8):

    git show d6d5086:cases/expected/oblique_channel.toml

The six 25 m runs (the bound set 0 steps) match the old values; 20 of 132
metrics moved, all in the 5 m runs (the bound set 37–129 of about 10 600
steps of the standard-flow runs, 1 step of each SWE run). The checks are as
before (five pass, the SWE one the documented xfail). Runs at `-T 1`.

| metric | 0.25.2 | 0.26.0 |
|---|---|---|
| `li5_a0 / err_max` | -0.0009960565021 | -0.0007775121791 |
| `li5_a0 / err_mean` | -0.01167398658 | -0.01166236524 |
| `li5_a0 / stored_m3` | 27399.72412 | 27399.58796 |
| `li5_a26.565 / stored_m3` | 31124.37019 | 31123.8511 |
| `li5_a45 / err_max` | 0.1265812699 | 0.1265503001 |
| `li5_a45 / err_min` | 0.08413288618 | 0.0840284045 |
| `swe5_a26.565 / err_mean` | 0.850016868 | 0.8500655596 |
| `swe5_a26.565 / err_min` | 0.7610835922 | 0.7612713189 |
| `swe5_a26.565 / stored_m3` | 46009.10956 | 46013.58874 |

## mesh_families_channel

`mesh_families_channel` also moved with 0.26.0 and was **not** re-recorded:
one of its 96 runs then fails the case's steadiness check
(`chan_rhealpix_r18_a45_o00_swe`); its expected values are still those of
0.25.2.
