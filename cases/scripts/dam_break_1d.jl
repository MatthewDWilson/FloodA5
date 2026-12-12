# cases/scripts/dam_break_1d.jl — the exact 1-D dam breaks on a flat,
# frictionless bed (Delestre et al. 2013, SWASHES §4.1.1–4.1.2,
# doi:10.1002/fld.3741): Ritter (dry bed downstream) and Stoker (wet bed).
# Used by case `dam_break_1d` (docs/TEST_CASES.md §2j) and by
# test/test_swe_reference.jl (S3).
#
# With c_l = √(g h_l) and ξ = (x − x₀)/t:
#   Ritter: h = h_l (ξ ≤ −c_l), (2c_l − ξ)²/(9g) (−c_l ≤ ξ ≤ 2c_l), 0 beyond;
#   Stoker: the same rarefaction to ξ = u_m − c_m, then the plateau h_m = c_m²/g
#           to the bore at σ = h_m u_m/(h_m − h_r), then h_r; c_m the root of
#           2(c_m − c_l) + (h_m − h_r)√(g/2 (1/h_m + 1/h_r)) = 0 (the moving
#           bore's Rankine–Hugoniot condition), u_m = 2(c_l − c_m).

"""
    dam_break_state(hL, hR; g = 9.81) → (; h_m, u_m, c_m, σ)

The Stoker plateau (depth, velocity, celerity) and the bore speed; for
hR = 0 (Ritter) the plateau is empty (h_m = 0, σ = 2c_l).
"""
function dam_break_state(hL, hR; g = 9.81)
    cL = sqrt(g * hL)
    hR == 0.0 && return (; h_m = 0.0, u_m = 2cL, c_m = 0.0, σ = 2cL)
    f(h) = 2 * (sqrt(g * h) - cL) + (h - hR) * sqrt(g / 2 * (1 / h + 1 / hR))
    a, b = hR, hL
    for _ in 1:200
        m = 0.5(a + b); f(m) > 0 ? (b = m) : (a = m)
    end
    hs = 0.5(a + b); cs = sqrt(g * hs); us = 2(cL - cs)
    return (; h_m = hs, u_m = us, c_m = cs, σ = hs * us / (hs - hR))
end

"""
    dam_break_h(x, t, hL, hR; g = 9.81) → h

The exact depth at x (the dam at x = 0) and time t > 0.
"""
function dam_break_h(x, t, hL, hR; g = 9.81)
    cL = sqrt(g * hL)
    hR == 0.0 && return x < -cL * t ? hL : x <= 2cL * t ? (2cL - x / t)^2 / (9g) : 0.0
    st = dam_break_state(hL, hR; g)
    x < -cL * t && return hL
    x < (st.u_m - st.c_m) * t && return (2cL - x / t)^2 / (9g)
    x < st.σ * t && return st.h_m
    return hR
end
