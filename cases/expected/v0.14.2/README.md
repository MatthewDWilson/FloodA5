# Expected values as of 0.14.2

The case metrics recorded up to 0.14.2 (most of them at 0.10.0, on the
Ryzen 9 9950X3D), kept as the record when 0.17.0 re-recorded every case with
SGS runs. Two changes moved them:

- **SGS flow-path geometry at the face's flow level** (`--sgs-path face`, the
  new default; HYDRAULICS §15.17): every SGS job. The physical checks of every
  case still pass; levels and stored volumes move by ≤ 0.05% at the end of the
  runs (a sub-grid notch's first trickle and other threshold timings more).
- **Coordinate operations evaluated in Julia** (`--crs-eval julia`): meshes
  sampled from projected rasters move by round-off (cell positions ~1e-9 m),
  which moves long local-inertial and SWE runs on Carlisle by ≤ 5e-5
  relative. Cases whose meshes need no coordinate operation are unchanged.

Main moved no case between 0.14.2 and 0.16.2, so these are also the values
of 0.16.2. The vertex matching of 0.16.0 builds the same initial state from
every case mesh: 333 states (standard and SWE on 154 meshes, SGS on 25)
are bit-identical with and without it (`test/startup_snapshot.jl`).

To reproduce one, check out tag `v0.14.2` and run the case there
(`julia --project=. cases/run.jl run CASE`), or run with `--sgs-path cell
--crs-eval proj`.
