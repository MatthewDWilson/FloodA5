# cases/scripts/channel_jump_1d.jl — the 1-D answer of case `channel_jump`: a
# stationary hydraulic jump on the horizontal apron below a chute, held by a
# broad-crested sill (docs/TEST_CASES.md §2i).
#
# A rectangular channel of unit discharge q, Manning n:
# - supercritical (H3) from critical depth at the chute's brink, down the chute
#   (slope S1) and along the apron: dh/ds = (S0 − S_f)/(1 − Fr²);
# - subcritical (H2) from the sill: the apron depth whose specific energy is
#   p + 1.5 h_c (critical over the crest, no loss), marched up the apron;
# - the toe: the first s where the subcritical depth reaches the sequent depth
#   of the supercritical one (Bélanger: h₂/h₁ = (√(1 + 8 Fr₁²) − 1)/2; the
#   momentum function M(h) = q²/(g h) + h²/2 is the same on both sides).
#
#   cj_answer(; q, n, S1, s_brink, s_apron, s_sill, p) → NamedTuple

const _CJ_G = 9.81

cj_hc(q) = (q^2 / _CJ_G)^(1 / 3)
cj_sf(q, n, h) = n^2 * q^2 / h^(10 / 3)
cj_M(q, h) = q^2 / (_CJ_G * h) + h^2 / 2
cj_sequent(q, h1) = h1 / 2 * (sqrt(1 + 8 * q^2 / (_CJ_G * h1^3)) - 1)

"dh/ds of gradually varied flow on bed slope S0."
_cj_dh(q, n, S0, h) = (S0 - cj_sf(q, n, h)) / (1 - q^2 / (_CJ_G * h^3))

"RK4 march of h from s0 to s1 (s1 < s0 marches upstream) at step ds; S0(s) the bed slope."
function _cj_march(q, n, S0, s0, h0, s1; ds = 0.05, stop = h -> false)
    n_ = max(1, ceil(Int, abs(s1 - s0) / ds)); d = (s1 - s0) / n_
    ss = [s0]; hs = [h0]; s = s0; h = h0
    for _ in 1:n_
        k1 = _cj_dh(q, n, S0(s), h)
        k2 = _cj_dh(q, n, S0(s + d / 2), h + d / 2 * k1)
        k3 = _cj_dh(q, n, S0(s + d / 2), h + d / 2 * k2)
        k4 = _cj_dh(q, n, S0(s + d), h + d * k3)
        h += d / 6 * (k1 + 2k2 + 2k3 + k4); s += d
        (isfinite(h) && h > 0 && !stop(h)) || break
        push!(ss, s); push!(hs, h)
    end
    return ss, hs
end

"Linear interpolation of a profile (ss increasing or decreasing) at s; NaN outside."
function cj_interp(ss, hs, s)
    lo, hi = extrema(ss)
    (lo <= s <= hi) || return NaN
    inc = ss[end] > ss[1]
    j = inc ? searchsortedlast(ss, s) : searchsortedlast(reverse(ss), s)
    if !inc
        ss = reverse(ss); hs = reverse(hs)
    end
    j >= length(ss) && return hs[end]
    return hs[j] + (s - ss[j]) / (ss[j+1] - ss[j]) * (hs[j+1] - hs[j])
end

"""
    cj_answer(; q, n, S1, s_brink, s_apron, s_sill, p) → (; hc, h_normal, toe, h1, h2, sup, sub)

The jump's toe `toe` (m), the depths either side `h1`, `h2`, the chute's
normal depth, and the two profiles as (s, h) vectors: `sup` from the brink
down (supercritical, until it reaches critical), `sub` from the sill up to the
chute's foot (subcritical).
"""
function cj_answer(; q, n, S1, s_brink, s_apron, s_sill, p)
    hc = cj_hc(q)
    hn = (q * n / sqrt(S1))^(3 / 5)
    S0(s) = s < s_apron ? S1 : 0.0
    # supercritical: start just below critical, a little below the brink
    sup = _cj_march(q, n, S0, s_brink, 0.98 * hc, s_sill; stop = h -> h >= 0.99 * hc)
    # subcritical: the apron depth with specific energy p + 1.5 h_c
    E = p + 1.5 * hc; lo, hi = hc, E + 1.0
    for _ in 1:200
        m = (lo + hi) / 2
        m + q^2 / (2 * _CJ_G * m^2) > E ? (hi = m) : (lo = m)
    end
    sub = _cj_march(q, n, s -> 0.0, s_sill, (lo + hi) / 2, s_apron)
    toe = NaN; h1 = NaN; h2 = NaN
    for s in s_apron:0.1:s_sill
        hs = cj_interp(sup..., s); hb = cj_interp(sub..., s)
        (isfinite(hs) && isfinite(hb)) || continue
        if cj_sequent(q, hs) <= hb
            toe = s; h1 = hs; h2 = hb; break
        end
    end
    return (; hc, h_normal = hn, toe, h1, h2, sup, sub)
end
