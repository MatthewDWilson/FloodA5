# Expected values as of 0.9.9

Every case's metrics recorded up to 0.9.9, kept as the record when 0.10.0
re-recorded them all. Two changes moved them:

- **The channel cases** (`channel_metrics.toml`,
  `mesh_families_channel_metrics.toml`; `channel` recorded at 0.4.2,
  `mesh_families_channel` at 0.8.1, eleven families) close the valley
  upstream of the inflow (`make_channel_meshes.jl --upstream-wall -0.475`).
  With every edge open, 24–71 % of the inflow left through the upstream
  edge, so these Δη values were measured with less than the design
  discharge in the reach. `channel_series` had no expected values before
  0.10.0.
- **The other cases**: 0.10.0 removed the last fixed length scales from the
  solver, so cells under 1 m² work (Paper 1 findings F1 and Q3). F1's
  changes are bit-identical where every cell is ≥ 1 m², L·cos θ ≥ 1 m and
  ℓ ≥ 1 m. Q3's (ghost-edge widths, momentum weights, diamond vertex
  positions) move results slightly. The 0.10.0 values were also recorded on
  another machine than most of these (Ryzen 9950X3D, Julia 1.12.6), which
  moves the last digits.

See `CHANGELOG.md` [0.10.0]. To reproduce one, check out tag `v0.9.9` and
run the case there (`julia --project=. cases/run.jl run CASE`).
