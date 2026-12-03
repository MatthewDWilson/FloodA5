# analysis/boundary.jl — the domain boundary of a mesh, and the discharge
# leaving through it per side, estimated from a frame's cell states.
#
# Output files hold no boundary (ghost-edge) fluxes, so the outflow per side
# is estimated from the boundary cells' depth and velocity vector: for each
# unshared polygon side (the domain edge; never inferred from neighbour
# counts, which vary on mixed-valence meshes), q = h (u·n̂) ℓ with n̂ the
# outward normal and ℓ the side length. The estimate is first order (cell
# values, not face values); compare its total with the run's logged outflow
# (`log_outflow`) before reading the split between sides.

"""
    boundary_sides(mesh::MeshGeom; lon0, lat0, R = R_EARTH, digits = 8)
        -> NamedTuple of vectors (cell, xm, ym, nx, ny, len)

The domain boundary: polygon sides that belong to one cell only, in local
metres about (lon0, lat0) (`local_xy`, x east, y north). `xm`, `ym`: side
midpoint; `nx`, `ny`: unit outward normal (pointing away from the cell's
centre); `len`: side length (m). Vertices are matched between polygons after
rounding to `digits` decimal places of a degree (1e-8° ≈ 1 mm).
"""
function boundary_sides(mesh::MeshGeom; lon0::Real, lat0::Real, R::Real = R_EARTH, digits::Integer = 8)
    key(lon, lat) = (round(lon; digits), round(lat; digits))
    count_ = Dict{NTuple{4,Float64},Int}()
    sides = Vector{Tuple{Int,Float64,Float64,Float64,Float64,NTuple{4,Float64}}}()
    for (ci, P) in enumerate(mesh.polygons)
        nv = size(P, 2)
        nv > 1 && P[1, 1] == P[1, nv] && P[2, 1] == P[2, nv] && (nv -= 1)   # closed ring
        for a in 1:nv
            b = a == nv ? 1 : a + 1
            ka, kb = key(P[1, a], P[2, a]), key(P[1, b], P[2, b])
            k = ka <= kb ? (ka..., kb...) : (kb..., ka...)
            count_[k] = get(count_, k, 0) + 1
            push!(sides, (ci, P[1, a], P[2, a], P[1, b], P[2, b], k))
        end
    end
    cx, cy = local_xy(mesh, lon0, lat0; R)
    cell = Int[]; xm = Float64[]; ym = Float64[]; nx = Float64[]; ny = Float64[]; len = Float64[]
    for (ci, lo1, la1, lo2, la2, k) in sides
        count_[k] == 1 || continue
        x1, y1 = local_xy([lo1, lo2], [la1, la2], lon0, lat0; R)
        dx, dy = x1[2] - x1[1], y1[2] - y1[1]
        l = hypot(dx, dy)
        l > 0 || continue
        mx, my = (x1[1] + x1[2]) / 2, (y1[1] + y1[2]) / 2
        n1, n2 = dy / l, -dx / l
        (n1 * (mx - cx[ci]) + n2 * (my - cy[ci]) < 0) && (n1 = -n1; n2 = -n2)
        push!(cell, ci); push!(xm, mx); push!(ym, my); push!(nx, n1); push!(ny, n2); push!(len, l)
    end
    return (; cell, xm, ym, nx, ny, len)
end

"Compass side of an outward normal: \"E\", \"N\", \"W\" or \"S\" (the nearest)."
compass_side(nx::Real, ny::Real) =
    abs(nx) >= abs(ny) ? (nx >= 0 ? "E" : "W") : (ny >= 0 ? "N" : "S")

"""
    boundary_outflow(sides, h, u, v; group = (xm, ym, nx, ny) -> compass_side(nx, ny))
        -> Dict{String,Float64}

Estimated discharge (m³/s) leaving through the boundary, per group of sides:
Σ h_c (u_c n_x + v_c n_y) ℓ over the sides of each group, from the cells'
depth `h` (m) and velocity components `u` (east), `v` (north) (m/s; NaN
reads as 0). Positive = out of the domain. `"total"` is the sum over all
sides. `sides` from `boundary_sides`. Inflow through a side (negative
terms) is kept in the sum: at a closed side h u·n̂ should be ~0.
"""
function boundary_outflow(sides, h::AbstractVector, u::AbstractVector, v::AbstractVector;
                          group = (xm, ym, nx, ny) -> compass_side(nx, ny))
    out = Dict{String,Float64}("total" => 0.0)
    f(x) = isfinite(x) ? x : 0.0
    for i in eachindex(sides.cell)
        c = sides.cell[i]
        q = f(h[c]) * (f(u[c]) * sides.nx[i] + f(v[c]) * sides.ny[i]) * sides.len[i]
        g = String(group(sides.xm[i], sides.ym[i], sides.nx[i], sides.ny[i]))
        out[g] = get(out, g, 0.0) + q
        out["total"] += q
    end
    return out
end

"""
    boundary_outflow(r::Run, k; lon0, lat0, sides = nothing, group = …) -> Dict{String,Float64}

`boundary_outflow` at frame `k` of a run that wrote `vel_u` and `vel_v`
(standard flow and SWE do). Pass `sides` (from `boundary_sides(r.mesh; …)`)
to reuse it across frames.
"""
function boundary_outflow(r::Run, k::Integer; lon0::Real, lat0::Real, sides = nothing,
                          group = (xm, ym, nx, ny) -> compass_side(nx, ny))
    s = sides === nothing ? boundary_sides(r.mesh; lon0, lat0) : sides
    return boundary_outflow(s, depth(r, k), field(r, "vel_u", k), field(r, "vel_v", k); group)
end
