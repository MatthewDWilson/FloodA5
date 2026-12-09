# test/face_gradient_lib.jl — the solver's face-normal water-surface gradients
# on any mesh, against a manufactured field (Paper 1 test T1).
#
# Three gradient sources, each the solver's own code:
#   two-point   g = c_f (η_j − η_i) / L          (legacy without correction; the
#                                                 recommended scheme's fallback)
#   wlsq        g = −[c_f (η_i − η_j) − L ∇η_f·V̂] / L, ∇η_f the mean of the two
#               cells' WLSQ gradients (--scheme legacy with gradient correction)
#   diamond     g = −diamond_dWSE_n / L           (the recommended scheme)
# g is the derivative along the face normal n̂ (oriented i → j); the exact value
# is ∇f at the face midpoint · n̂. The field is defined in the local
# equirectangular frame about the mesh's mean centre (the diamond table's
# frame); the edge geometry uses a per-edge frame, so on meshes far from the
# equator the frames differ by O(domain / R · tan φ), which is not round-off.
#
# Requires FloodModel.jl to be included already (FLOODMODEL_INCLUDE_ONLY).

using Statistics

"""
    face_gradients(mesh, f, ∇f) → NamedTuple

`f(x, y)` a water-surface field (m) and `∇f(x, y) → (gx, gy)` its gradient,
with `x, y` metres east and north of the mesh's mean centre. Sets the cells'
levels to `f` at their centres (flat bed at 0) and returns per edge:
`g_exact`, `g_two_point`, `g_wlsq`, `g_diamond` (NaN where the face has no
diamond record), `theta` (non-orthogonality, degrees), `fallback` (either
diamond vertex used a fallback reconstruction), `interior` (neither cell is
on the domain boundary), `L` and `width` (m), `h` (the mesh's mean cell size √(mean area), m).
"""
function face_gradients(mesh::A5Mesh, f, ∇f)
    state = initialise_flow_model(mesh, StandardFlow();
                                  gradient_correction = true, gradient_correction_alpha = 1.0,
                                  face_flux_method = :diamond)
    n = length(state.cell_ids); E = state.edges; ne = E.n_edges
    R = A5Grid._EARTH_R
    lon0 = mean(state.cell_lons); lat0 = mean(state.cell_lats); c0 = cosd(lat0)
    to_xy(lon, lat) = (deg2rad(lon - lon0) * R * c0, deg2rad(lat - lat0) * R)

    eta = [f(to_xy(state.cell_lons[i], state.cell_lats[i])...) for i in 1:n]
    _compute_wse_gradients!(state, eta)
    T = state.diamond_table

    g_exact = fill(NaN, ne); g_two = fill(NaN, ne); g_wlsq = fill(NaN, ne); g_dia = fill(NaN, ne)
    theta = fill(NaN, ne); fallback = falses(ne); interior = falses(ne)
    for e in 1:ne
        i, j = E.cell_i[e], E.cell_j[e]
        L = E.L[e]
        (E.nf_x[e] == 0.0 && E.nf_y[e] == 0.0) && continue      # degenerate face
        theta[e] = acosd(clamp(E.cos_theta[e], -1.0, 1.0))
        interior[e] = !state.boundary_mask[i] && !state.boundary_mask[j]
        # face midpoint: the two vertices of the diamond record, else the centres' midpoint
        if T !== nothing && T.valid[e]
            mx, my = to_xy(0.5 * (T.va_key[e][1] + T.vb_key[e][1]), 0.5 * (T.va_key[e][2] + T.vb_key[e][2]))
        else
            mx, my = to_xy(0.5 * (state.cell_lons[i] + state.cell_lons[j]),
                           0.5 * (state.cell_lats[i] + state.cell_lats[j]))
        end
        gx, gy = ∇f(mx, my)
        g_exact[e] = gx * E.nf_x[e] + gy * E.nf_y[e]
        g_two[e] = E.cos_theta[e] * (eta[j] - eta[i]) / L
        gfx = 0.5 * (state.grad_wse[1, i] + state.grad_wse[1, j])
        gfy = 0.5 * (state.grad_wse[2, i] + state.grad_wse[2, j])
        g_wlsq[e] = -(E.cos_theta[e] * (eta[i] - eta[j]) - L * (gfx * E.skew_x[e] + gfy * E.skew_y[e])) / L
        if T !== nothing
            d = diamond_dWSE_n(T, e, eta[i], eta[j], eta, L)
            if isfinite(d)
                g_dia[e] = -d / L
                fallback[e] = T.vertex_table[T.va_key[e]].fallback !== :none ||
                              T.vertex_table[T.vb_key[e]].fallback !== :none
            end
        end
    end
    return (g_exact = g_exact, g_two_point = g_two, g_wlsq = g_wlsq, g_diamond = g_dia,
            theta = theta, fallback = fallback, interior = interior, L = collect(E.L), width = collect(E.width),
            h = sqrt(mean(state.cell_area)))
end

"A linear field a + bx·x + by·y and its gradient."
linear_field(a = 5.0, bx = 1e-3, by = -1.5e-3) = ((x, y) -> a + bx * x + by * y, (x, y) -> (bx, by))

"A quadratic field a + bx·x + by·y + (cxx·x² + cxy·x·y + cyy·y²)/ℓ and its gradient; ℓ a length (m)."
quadratic_field(ℓ; a = 5.0, bx = 1e-3, by = -1.5e-3, cxx = 1e-3, cxy = 7e-4, cyy = -5e-4) =
    ((x, y) -> a + bx * x + by * y + (cxx * x^2 + cxy * x * y + cyy * y^2) / ℓ,
     (x, y) -> (bx + (2cxx * x + cxy * y) / ℓ, by + (cxy * x + 2cyy * y) / ℓ))
