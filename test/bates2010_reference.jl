# test/bates2010_reference.jl — a stand-alone implementation of Bates et al.
# (2010) eq. 9 on a rectangular grid (Paper 1 test T11; the reference the
# reduction test compares FloodA5 against). It uses no FloodA5 code: arrays
# in, arrays out.
#
#   q⁺ = [q_c − g h_f Δt (η_+ − η_−) / L] / [1 + g Δt n² |q| / h_f^{7/3}]
#
# on every face, with h_f = max(η) − max(z) of the face's two cells and the
# face dry (q⁺ = 0) when h_f ≤ h_min (1 mm), |q⁺| ≤ Fr_max h_f √(g h_f) (the
# Froude cap, Fr_max = 0.8), then the continuity update
# h_i += Δt Σ_f (±q_f W_f) / A_i. With θ = 1, q_c = q (Bates et al. 2010);
# θ < 1 is the q-centring of de Almeida et al. (2012, eq. 7),
# q_c = θ q + (1 − θ)(q_prev + q_next)/2 over the face's in-line neighbours
# (the existing ones: a face next to the wall averages its one partner), with
# |q| in the friction term the face's own q, as published.
#
# Grid: cells (i, j), i = 1…nx west → east, j = 1…ny south → north; x-faces
# qx[i, j] between cells (i−1, j) and (i, j) for i = 2…nx (qx[1, :] and
# qx[nx+1, :] are the closed walls, always 0), positive eastwards; y-faces
# qy[i, j] likewise, positive northwards. Geometry is data: the cell areas A
# (nx × ny), the face lengths between centres Lx, Ly and widths Wx, Wy (the
# shapes of qx, qy), so that the reference can run on another model's exact
# cell geometry.

"""
    bates2010_step!(h, qx, qy, z, n, dt, geom; θ = 1.0, g = 9.81, h_min = 1e-3, froude = 0.8,
                    friction_q = :own)

One step of Bates et al. (2010) eq. 9 (θ = 1; de Almeida et al. 2012 for θ < 1)
on a closed rectangular grid. `h`, `z` are nx × ny (depth, bed), `n` Manning's
n (uniform), `qx` (nx+1) × ny and `qy` nx × (ny+1) the unit discharges (m²/s),
updated in place with `h`. `geom = (A, Lx, Wx, Ly, Wy)`. `friction_q`: the |q| of the
friction term, `:own` (the face's, as published) or `:centred` (q_c; the same when θ = 1).
"""
function bates2010_step!(h, qx, qy, z, n, dt, geom; θ = 1.0, g = 9.81, h_min = 1e-3, froude = 0.8,
                         friction_q::Symbol = :own)
    nx, ny = size(h)
    qx0 = copy(qx); qy0 = copy(qy)
    function face(q0, qprev, qnext, ηa, ηb, za, zb, L)
        hf = max(ηa, ηb) - max(za, zb)
        hf <= h_min && return 0.0
        k = (qprev === nothing ? 0 : 1) + (qnext === nothing ? 0 : 1)
        qc = k == 0 ? q0 : θ * q0 + (1 - θ) * (something(qprev, 0.0) + something(qnext, 0.0)) / k
        q = (qc - g * hf * dt * (ηb - ηa) / L) / (1 + g * dt * n^2 * abs(friction_q === :own ? q0 : qc) / hf^(7 / 3))
        qmax = froude * hf * sqrt(g * hf)
        return clamp(q, -qmax, qmax)
    end
    η(i, j) = z[i, j] + h[i, j]
    for j in 1:ny, i in 2:nx                         # x-faces, partners in-line along x
        qx[i, j] = face(qx0[i, j], i > 2 ? qx0[i-1, j] : nothing, i < nx ? qx0[i+1, j] : nothing,
                        η(i-1, j), η(i, j), z[i-1, j], z[i, j], geom.Lx[i, j])
    end
    for j in 2:ny, i in 1:nx                         # y-faces, partners in-line along y
        qy[i, j] = face(qy0[i, j], j > 2 ? qy0[i, j-1] : nothing, j < ny ? qy0[i, j+1] : nothing,
                        η(i, j-1), η(i, j), z[i, j-1], z[i, j], geom.Ly[i, j])
    end
    for j in 1:ny, i in 1:nx
        h[i, j] += dt * (qx[i, j] * geom.Wx[i, j] - qx[i+1, j] * geom.Wx[i+1, j] +
                         qy[i, j] * geom.Wy[i, j] - qy[i, j+1] * geom.Wy[i, j+1]) / geom.A[i, j]
    end
    return h
end
