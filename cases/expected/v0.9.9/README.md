# Expected values as of 0.9.9

The `channel` and `mesh_families_channel` metrics recorded up to 0.9.9
(`channel` at 0.4.2, `mesh_families_channel` at 0.8.1, eleven families), kept
as the record when the channel cases closed the valley upstream of the inflow
(`make_channel_meshes.jl --upstream-wall -0.475`). With every edge open,
24–71 % of the inflow left through the upstream edge, so these Δη values
were measured with less than the design discharge in the reach. The cases'
code is unchanged otherwise; see `CHANGELOG.md`.

To reproduce one, check out tag `v0.9.9` and run the case there
(`julia --project=. cases/run.jl run CASE`).
