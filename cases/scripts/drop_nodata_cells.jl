# cases/scripts/drop_nodata_cells.jl — end a mesh's domain at its data, with open sides.
#
#   julia --project=. cases/scripts/drop_nodata_cells.jl IN.parquet OUT.parquet
#
# Removes the cells without an elevation and the mesh's record of the sides
# that faced nodata (`nodata_sides`), so that the domain's edge at the data is
# an ordinary boundary: open unless --closed-boundaries. Since 0.10.0 a
# raster-aligned Cartesian mesh (`--meshgen-cartesian dem.tif`) drops the
# raster's nodata pixels itself and keeps the sides that faced them closed
# (as the inert NaN cells it kept before held them); this script opens them.
# Neighbour lists are pruned to the cells kept; every other column is kept.

include(joinpath(@__DIR__, "..", "..", "mesh", "A5Grid.jl"))
using .A5Grid

length(ARGS) == 2 || error("usage: julia --project=. cases/scripts/drop_nodata_cells.jl IN.parquet OUT.parquet")
m = A5Grid.load_mesh_geoparquet(ARGS[1])
z = m.static_vars["elevation"]
keep = findall(isfinite, z)
ids = Set(m.cells[i].id for i in keep)
sv = Dict(k => v[keep] for (k, v) in m.static_vars if k != "nodata_sides")
av = Dict(k => v[:, keep] for (k, v) in m.array_vars)
adj = Dict(id => [nb for nb in nbs if nb in ids] for (id, nbs) in m.adjacency if id in ids)
out = A5Grid.A5Mesh(m.resolution, m.aoi_geojson, m.cells[keep], sv, av, adj, m.id_scheme, m.meta)
A5Grid.save_mesh_geoparquet(out, ARGS[2])
println(ARGS[2], ": kept ", length(keep), " of ", length(z), " cells",
        haskey(m.static_vars, "nodata_sides") ? "; the sides that faced nodata are now open" : "")
