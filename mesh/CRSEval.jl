# mesh/CRSEval.jl — PROJ pipelines evaluated in Julia (included in module A5Grid)
#
# A mesh must build the same on any CPU (Track S6, 2026-12). PROJ, called
# through `proj_trans_generic`, runs its transforms with the platform's C
# maths library: the same pinned pipeline (mesh/CRSOps.jl) gave coordinates up
# to 7 ulps (8e-10 m) apart on an Intel Xeon and an AMD Ryzen 9 9950X3D, and
# through the DEM's slopes elevations up to 2e-12 m apart — enough to decide
# whether SGS on rHEALPix checkerboarded (HYDRAULICS §9.7). Julia's own maths
# functions (sin, atan, exp, asinh, …) are written in Julia and give the same
# bits on every CPU, so the pinned pipelines are evaluated here, step by step
# as PROJ defines them:
#
#   unitconvert (deg, rad, m), axisswap (order=2,1), push / pop (v_1…v_4),
#   cart (geodetic ↔ geocentric, PROJ's Bowring inverse), helmert (3- and
#   7-parameter, position_vector / coordinate_frame, small-angle matrix) and
#   molobadekas (the same about a reference point),
#   tmerc / utm (PROJ's default exact algorithm, Poder/Engsager: Krüger series
#   of order 6 through the Gaussian latitude).
#
# The result agrees with PROJ to ~1e-9 m (test/test_crs_eval.jl), and is the
# same on every machine. A pipeline with any other step or parameter is left
# to PROJ (a warning, once per pipeline). `--crs-eval proj` (or
# FLOODA5_CRS_EVAL=proj) uses PROJ for everything, as before 0.15.0; the
# evaluator used is recorded with each operation (`evaluator` in
# `crs_operations`).

const _CRS_EVAL_MODE = Ref{String}("")            # "" = from ENV["FLOODA5_CRS_EVAL"], default "julia"

"""
    crs_eval_mode() → "julia" | "proj"

Who evaluates the pinned coordinate operations (`CRSOp`): `"julia"` (the
default since 0.15.0; `PipelineEval`, the same bits on every CPU) or
`"proj"` (PROJ's `proj_trans_generic`, platform maths). Set with
`set_crs_eval_mode!` (`--crs-eval`) or FLOODA5_CRS_EVAL.
"""
function crs_eval_mode()
    m = isempty(_CRS_EVAL_MODE[]) ? get(ENV, "FLOODA5_CRS_EVAL", "julia") : _CRS_EVAL_MODE[]
    m in ("julia", "proj") || error("FLOODA5_CRS_EVAL / --crs-eval must be julia or proj (got \"$m\")")
    return m
end

"""
    set_crs_eval_mode!(mode)

`"julia"`, `"proj"` or `""` (back to FLOODA5_CRS_EVAL / the default).
"""
function set_crs_eval_mode!(mode::AbstractString)
    mode in ("", "julia", "proj") || throw(ArgumentError("--crs-eval must be julia or proj (got \"$mode\")"))
    _CRS_EVAL_MODE[] = String(mode)
    return crs_eval_mode()
end

# ── Ellipsoids (PROJ's table, the entries in use; +a with +rf / +b / +es / +R) ──

const _ELLPS = Dict{String,Tuple{Symbol,Float64,Float64}}(   # name → (:rf | :b, a, value)
    "WGS84"     => (:rf, 6378137.0, 298.257223563),
    "GRS80"     => (:rf, 6378137.0, 298.257222101),
    "WGS72"     => (:rf, 6378135.0, 298.26),
    "intl"      => (:rf, 6378388.0, 297.0),
    "airy"      => (:rf, 6377563.396, 299.3249646),
    "mod_airy"  => (:b,  6377340.189, 6356034.446),
    "bessel"    => (:rf, 6377397.155, 299.1528128),
    "clrk66"    => (:b,  6378206.4, 6356583.8),
    "clrk80"    => (:rf, 6378249.145, 293.4663),
    "clrk80ign" => (:rf, 6378249.2, 293.4660212936269),
    "krass"     => (:rf, 6378245.0, 298.3),
    "aust_SA"   => (:rf, 6378160.0, 298.25),
    "GRS67"     => (:rf, 6378160.0, 298.2471674270),
    "helmert"   => (:rf, 6378200.0, 298.3),
    "evrst30"   => (:rf, 6377276.345, 300.8017),
)

struct _Ellps
    a::Float64; b::Float64; es::Float64; e2s::Float64
end

# The ellipsoid of a step's parameters, as PROJ derives it (pj_ellipsoid,
# pj_calc_ellipsoid_params); nothing if it is not one this file knows.
function _ellps(p::Dict{String,String})
    a = NaN; es = NaN; b = 0.0
    if haskey(p, "ellps")
        d = get(_ELLPS, p["ellps"], nothing)
        d === nothing && return nothing
        a = d[2]
        if d[1] === :rf
            f = 1 / d[3]; es = 2f - f * f
        else
            b = d[3]; es = 1 - (b * b) / (a * a)
        end
    end
    if haskey(p, "R")
        a = parse(Float64, p["R"]); es = 0.0
    elseif haskey(p, "a")
        a = parse(Float64, p["a"])
        if haskey(p, "rf")
            f = 1 / parse(Float64, p["rf"]); es = 2f - f * f; b = 0.0
        elseif haskey(p, "b")
            b = parse(Float64, p["b"]); es = 1 - (b * b) / (a * a)
        elseif haskey(p, "es")
            es = parse(Float64, p["es"]); b = 0.0
        elseif haskey(p, "f")
            f = parse(Float64, p["f"]); es = 2f - f * f; b = 0.0
        elseif !haskey(p, "ellps")
            return nothing
        end
    end
    (isfinite(a) && isfinite(es)) || return nothing
    e = sqrt(es); α = asin(e)
    e2 = tan(α); e2s = e2 * e2
    f = 1 - cos(α)
    b == 0.0 && (b = (1 - f) * a)
    return _Ellps(a, b, es, e2s)
end

# ── Steps ───────────────────────────────────────────────────────────────────

abstract type _Step end

struct _UnitConvert <: _Step
    fxy::Float64                       # factor on x, y (1: none)
    inv_div::Bool                      # rad → deg: multiply by 180/π (forward)
end
struct _AxisSwap <: _Step end          # order=2,1
struct _Push <: _Step
    v::NTuple{4,Bool}
end
struct _Pop <: _Step
    v::NTuple{4,Bool}
end
struct _Cart <: _Step
    E::_Ellps
end
struct _Helmert <: _Step
    tx::Float64; ty::Float64; tz::Float64       # translation (+ reference point: molobadekas)
    px::Float64; py::Float64; pz::Float64       # reference point (molobadekas; 0 for helmert)
    R::NTuple{9,Float64}               # row-major, the convention applied
    scale::Float64                     # 1 + s·1e-6
end
struct _TMerc <: _Step
    a::Float64; lam0::Float64; x0::Float64; y0::Float64
    Qn::Float64; Zb::Float64
    cgb::NTuple{6,Float64}; cbg::NTuple{6,Float64}
    utg::NTuple{6,Float64}; gtu::NTuple{6,Float64}
end

struct _StepInv
    s::_Step
    inv::Bool
end

"""
    PipelineEval

A PROJ pipeline (`+proj=pipeline +step …`) prepared for evaluation in Julia
(`_eval_pipeline!`): its steps and, for each, whether it runs inverted.
"""
struct PipelineEval
    steps::Vector{_StepInv}
    nstack::Int
end

const _DEG = π / 180                   # PROJ's DEG_TO_RAD (0.017453292519943296)
const _ARCSEC = _DEG / 3600

_pdeg(p, k, d = 0.0) = haskey(p, k) ? parse(Float64, p[k]) * _DEG : d
_pnum(p, k, d = 0.0) = haskey(p, k) ? parse(Float64, p[k]) : d

# Krüger series for the exact transverse Mercator (PROJ tmerc.cpp, setup_exact)
function _tmerc(p::Dict{String,String}, E::_Ellps, lam0, phi0, k0, x0, y0)
    es = E.es
    f = es / (1 + sqrt(1 - es))
    n = f / (2 - f)
    np = n
    cgb1 = n * (2 + n * (-2 / 3.0 + n * (-2 + n * (116 / 45.0 + n * (26 / 45.0 + n * (-2854 / 675.0))))))
    cbg1 = n * (-2 + n * (2 / 3.0 + n * (4 / 3.0 + n * (-82 / 45.0 + n * (32 / 45.0 + n * (4642 / 4725.0))))))
    np *= n
    cgb2 = np * (7 / 3.0 + n * (-8 / 5.0 + n * (-227 / 45.0 + n * (2704 / 315.0 + n * (2323 / 945.0)))))
    cbg2 = np * (5 / 3.0 + n * (-16 / 15.0 + n * (-13 / 9.0 + n * (904 / 315.0 + n * (-1522 / 945.0)))))
    np *= n
    cgb3 = np * (56 / 15.0 + n * (-136 / 35.0 + n * (-1262 / 105.0 + n * (73814 / 2835.0))))
    cbg3 = np * (-26 / 15.0 + n * (34 / 21.0 + n * (8 / 5.0 + n * (-12686 / 2835.0))))
    np *= n
    cgb4 = np * (4279 / 630.0 + n * (-332 / 35.0 + n * (-399572 / 14175.0)))
    cbg4 = np * (1237 / 630.0 + n * (-12 / 5.0 + n * (-24832 / 14175.0)))
    np *= n
    cgb5 = np * (4174 / 315.0 + n * (-144838 / 6237.0))
    cbg5 = np * (-734 / 315.0 + n * (109598 / 31185.0))
    np *= n
    cgb6 = np * (601676 / 22275.0)
    cbg6 = np * (444337 / 155925.0)
    np = n * n
    Qn = k0 / (1 + n) * (1 + np * (1 / 4.0 + np * (1 / 64.0 + np / 256.0)))
    utg1 = n * (-0.5 + n * (2 / 3.0 + n * (-37 / 96.0 + n * (1 / 360.0 + n * (81 / 512.0 + n * (-96199 / 604800.0))))))
    gtu1 = n * (0.5 + n * (-2 / 3.0 + n * (5 / 16.0 + n * (41 / 180.0 + n * (-127 / 288.0 + n * (7891 / 37800.0))))))
    utg2 = np * (-1 / 48.0 + n * (-1 / 15.0 + n * (437 / 1440.0 + n * (-46 / 105.0 + n * (1118711 / 3870720.0)))))
    gtu2 = np * (13 / 48.0 + n * (-3 / 5.0 + n * (557 / 1440.0 + n * (281 / 630.0 + n * (-1983433 / 1935360.0)))))
    np *= n
    utg3 = np * (-17 / 480.0 + n * (37 / 840.0 + n * (209 / 4480.0 + n * (-5569 / 90720.0))))
    gtu3 = np * (61 / 240.0 + n * (-103 / 140.0 + n * (15061 / 26880.0 + n * (167603 / 181440.0))))
    np *= n
    utg4 = np * (-4397 / 161280.0 + n * (11 / 504.0 + n * (830251 / 7257600.0)))
    gtu4 = np * (49561 / 161280.0 + n * (-179 / 168.0 + n * (6601661 / 7257600.0)))
    np *= n
    utg5 = np * (-4583 / 161280.0 + n * (108847 / 3991680.0))
    gtu5 = np * (34729 / 80640.0 + n * (-3418889 / 1995840.0))
    np *= n
    utg6 = np * (-20648693 / 638668800.0)
    gtu6 = np * (212378941 / 319334400.0)
    cgb = (cgb1, cgb2, cgb3, cgb4, cgb5, cgb6); cbg = (cbg1, cbg2, cbg3, cbg4, cbg5, cbg6)
    utg = (utg1, utg2, utg3, utg4, utg5, utg6); gtu = (gtu1, gtu2, gtu3, gtu4, gtu5, gtu6)
    Z = _gatg(cbg, phi0, cos(2 * phi0), sin(2 * phi0))
    Zb = -Qn * (Z + _clens(gtu, 2 * Z))
    return _TMerc(E.a, lam0, x0, y0, Qn, Zb, cgb, cbg, utg, gtu)
end

# Clenshaw summations (PROJ tmerc.cpp: gatg, clens, clenS)
@inline function _gatg(p::NTuple{6,Float64}, B, cos_2B, sin_2B)
    two_cos_2B = 2 * cos_2B
    h2 = 0.0; h1 = p[6]; h = 0.0
    @inbounds for k in 5:-1:1
        h = -h2 + two_cos_2B * h1 + p[k]
        h2 = h1; h1 = h
    end
    return B + h * sin_2B
end

@inline function _clens(a::NTuple{6,Float64}, arg_r)
    r = 2 * cos(arg_r)
    hr2 = 0.0; hr1 = 0.0; hr = a[6]
    @inbounds for k in 5:-1:1
        hr2 = hr1; hr1 = hr
        hr = -hr2 + r * hr1 + a[k]
    end
    return sin(arg_r) * hr
end

@inline function _clenS(a::NTuple{6,Float64}, sin_arg_r, cos_arg_r, sinh_arg_i, cosh_arg_i)
    r = 2 * cos_arg_r * cosh_arg_i
    i = -2 * sin_arg_r * sinh_arg_i
    hi1 = 0.0; hr1 = 0.0; hi = 0.0; hr = a[6]
    @inbounds for k in 5:-1:1
        hr2 = hr1; hi2 = hi1
        hr1 = hr; hi1 = hi
        hr = -hr2 + r * hr1 - i * hi1 + a[k]
        hi = -hi2 + i * hr1 + r * hi1
    end
    r = sin_arg_r * cosh_arg_i
    i = cos_arg_r * sinh_arg_i
    return r * hr - i * hi, r * hi + i * hr
end

@inline function _adjlon(lon)
    abs(lon) < π + 1e-12 && return lon
    lon += π
    lon -= 2π * floor(lon / (2π))
    return lon - π
end

# tmerc forward: λ, φ (rad) → easting, northing (m)  (exact_e_fwd + pj_fwd)
@inline function _tmerc_fwd(T::_TMerc, lam, phi)
    lam = _adjlon(lam - T.lam0)
    Cn = _gatg(T.cbg, phi, cos(2 * phi), sin(2 * phi))
    sin_Cn = sin(Cn); cos_Cn = cos(Cn)
    sin_Ce = sin(lam); cos_Ce = cos(lam)
    cos_Cn_cos_Ce = cos_Cn * cos_Ce
    Cn = atan(sin_Cn, cos_Cn_cos_Ce)
    inv_denom_tan_Ce = 1.0 / hypot(sin_Cn, cos_Cn_cos_Ce)
    tan_Ce = sin_Ce * cos_Cn * inv_denom_tan_Ce
    Ce = asinh(tan_Ce)
    two_inv_denom_tan_Ce = 2 * inv_denom_tan_Ce
    two_inv_denom_tan_Ce_square = two_inv_denom_tan_Ce * inv_denom_tan_Ce
    tmp_r = cos_Cn_cos_Ce * two_inv_denom_tan_Ce_square
    sin_arg_r = sin_Cn * tmp_r
    cos_arg_r = cos_Cn_cos_Ce * tmp_r - 1
    sinh_arg_i = tan_Ce * two_inv_denom_tan_Ce
    cosh_arg_i = two_inv_denom_tan_Ce_square - 1
    dCn, dCe = _clenS(T.gtu, sin_arg_r, cos_arg_r, sinh_arg_i, cosh_arg_i)
    Cn += dCn; Ce += dCe
    abs(Ce) <= 2.623395162778 || return Inf, Inf
    return T.a * (T.Qn * Ce) + T.x0, T.a * (T.Qn * Cn + T.Zb) + T.y0
end

# tmerc inverse: easting, northing (m) → λ, φ (rad)  (pj_inv + exact_e_inv)
@inline function _tmerc_inv(T::_TMerc, x, y)
    x = (x - T.x0) * (1 / T.a); y = (y - T.y0) * (1 / T.a)
    Cn = (y - T.Zb) / T.Qn
    Ce = x / T.Qn
    abs(Ce) <= 2.623395162778 || return Inf, Inf
    sin_arg_r = sin(2 * Cn); cos_arg_r = cos(2 * Cn)
    exp_2_Ce = exp(2 * Ce)
    half_inv_exp_2_Ce = 0.5 / exp_2_Ce
    sinh_arg_i = 0.5 * exp_2_Ce - half_inv_exp_2_Ce
    cosh_arg_i = 0.5 * exp_2_Ce + half_inv_exp_2_Ce
    dCn, dCe = _clenS(T.utg, sin_arg_r, cos_arg_r, sinh_arg_i, cosh_arg_i)
    Cn += dCn; Ce += dCe
    sin_Cn = sin(Cn); cos_Cn = cos(Cn); sinhCe = sinh(Ce)
    Ce = atan(sinhCe, cos_Cn)
    modulus_Ce = hypot(sinhCe, cos_Cn)
    Cn = atan(sin_Cn, modulus_Ce)
    tmp = 2 * modulus_Ce / (sinhCe * sinhCe + 1)
    sin_2_Cn = sin_Cn * tmp
    cos_2_Cn = tmp * modulus_Ce - 1.0
    phi = _gatg(T.cgb, Cn, cos_2_Cn, sin_2_Cn)
    return _adjlon(Ce + T.lam0), phi
end

# cart: geodetic (λ, φ rad, h m) ↔ geocentric (m)  (PROJ cart.cpp)
@inline function _cart_fwd(E::_Ellps, lam, phi, h)
    sinphi = sin(phi); cosphi = cos(phi)
    N = E.es == 0 ? E.a : E.a / sqrt(1 - E.es * sinphi * sinphi)
    return (N + h) * cosphi * cos(lam), (N + h) * cosphi * sin(lam), (N * (1 - E.es) + h) * sinphi
end

@inline function _cart_inv(E::_Ellps, x, y, z)
    p = hypot(x, y)
    theta = atan(z * E.a, p * E.b)
    c = cos(theta); s = sin(theta)
    phi = atan(z + E.e2s * E.b * s * s * s, p - E.es * E.a * c * c * c)
    if abs(phi) > π / 2                  # (PROJ: numerical edge)
        phi = copysign(π / 2, phi)
    end
    lam = atan(y, x)
    sinphi = sin(phi)
    N = E.es == 0 ? E.a : E.a / sqrt(1 - E.es * sinphi * sinphi)
    c = cos(phi)
    h = abs(c) < 1e-6 ? abs(z) - E.b : p / c - N     # (poleward of 89.99994°: PROJ's form)
    return lam, phi, h
end

@inline function _helmert_fwd(H::_Helmert, x, y, z)
    R = H.R
    x -= H.px; y -= H.py; z -= H.pz
    return H.scale * (R[1] * x + R[2] * y + R[3] * z) + H.tx,
           H.scale * (R[4] * x + R[5] * y + R[6] * z) + H.ty,
           H.scale * (R[7] * x + R[8] * y + R[9] * z) + H.tz
end

@inline function _helmert_inv(H::_Helmert, x, y, z)
    R = H.R
    x -= H.tx; y -= H.ty; z -= H.tz
    return (R[1] * x + R[4] * y + R[7] * z) / H.scale + H.px,
           (R[2] * x + R[5] * y + R[8] * z) / H.scale + H.py,
           (R[3] * x + R[6] * y + R[9] * z) / H.scale + H.pz
end

# ── Parsing ─────────────────────────────────────────────────────────────────

function _tokens(s::AbstractString)
    d = Dict{String,String}()
    for t in split(strip(s))
        startswith(t, "+") || return nothing
        kv = split(t[2:end], "="; limit = 2)
        d[String(kv[1])] = length(kv) == 2 ? String(kv[2]) : ""
    end
    return d
end

const _UNITS = Dict("deg" => _DEG, "rad" => 1.0, "m" => 1.0)

# One step, or nothing if this file cannot evaluate it.
function _parse_step(p::Dict{String,String})
    inv = haskey(p, "inv"); delete!(p, "inv")
    op = get(p, "proj", ""); delete!(p, "proj")
    known(ks) = all(k -> k in ks, keys(p))
    if op == "unitconvert"
        known(("xy_in", "xy_out", "z_in", "z_out")) || return nothing
        for k in ("z_in", "z_out"); haskey(p, k) && p[k] != "m" && return nothing; end
        xi = get(p, "xy_in", "rad"); xo = get(p, "xy_out", "rad")
        (haskey(_UNITS, xi) && haskey(_UNITS, xo)) || return nothing
        ((xi == "m") == (xo == "m")) || return nothing          # angular ↔ linear: no
        xi == xo && return _StepInv(_UnitConvert(1.0, false), inv)
        xi == "deg" && xo == "rad" && return _StepInv(_UnitConvert(_DEG, false), inv)
        xi == "rad" && xo == "deg" && return _StepInv(_UnitConvert(_DEG, true), inv)
        return nothing
    elseif op == "axisswap"
        known(("order",)) || return nothing
        get(p, "order", "") == "2,1" || return nothing
        return _StepInv(_AxisSwap(), inv)
    elseif op == "push" || op == "pop"
        known(("v_1", "v_2", "v_3", "v_4")) || return nothing
        v = (haskey(p, "v_1"), haskey(p, "v_2"), haskey(p, "v_3"), haskey(p, "v_4"))
        return _StepInv(op == "push" ? _Push(v) : _Pop(v), inv)
    elseif op == "cart"
        known(("ellps", "a", "b", "rf", "es", "f", "R")) || return nothing
        E = _ellps(p); E === nothing && return nothing
        return _StepInv(_Cart(E), inv)
    elseif op == "helmert" || op == "molobadekas"
        known(("x", "y", "z", "rx", "ry", "rz", "s", "convention", "px", "py", "pz")) || return nothing
        op == "helmert" && any(haskey(p, q) for q in ("px", "py", "pz")) && return nothing
        tx, ty, tz = _pnum(p, "x"), _pnum(p, "y"), _pnum(p, "z")
        px, py, pz = _pnum(p, "px"), _pnum(p, "py"), _pnum(p, "pz")
        o, ph, k = _pnum(p, "rx") * _ARCSEC, _pnum(p, "ry") * _ARCSEC, _pnum(p, "rz") * _ARCSEC
        rot = any(haskey(p, q) for q in ("rx", "ry", "rz"))
        conv = get(p, "convention", "")
        rot && !(conv in ("position_vector", "coordinate_frame")) && return nothing
        # small-angle matrix (PROJ helmert.cpp, build_rot_matrix, not +exact),
        # coordinate_frame form; transposed for position_vector
        R = (1.0, k, -ph, -k, 1.0, o, ph, -o, 1.0)
        conv == "position_vector" && (R = (R[1], R[4], R[7], R[2], R[5], R[8], R[3], R[6], R[9]))
        # Molodensky–Badekas: X′ = T + P + s·R·(X − P) (PROJ: the reference point in the translation)
        return _StepInv(_Helmert(tx + px, ty + py, tz + pz, px, py, pz, R, 1 + _pnum(p, "s") * 1e-6), inv)
    elseif op == "tmerc" || op == "utm"
        allowed = op == "tmerc" ? ("ellps", "a", "b", "rf", "es", "f", "R", "lat_0", "lon_0", "k", "k_0",
                                   "x_0", "y_0", "units", "algo") :
                                  ("ellps", "a", "b", "rf", "es", "f", "R", "zone", "south", "units", "algo")
        known(allowed) || return nothing
        get(p, "units", "m") == "m" || return nothing
        get(p, "algo", "poder_engsager") == "poder_engsager" || return nothing
        E = _ellps(p); (E === nothing || E.es == 0) && return nothing
        if op == "utm"
            haskey(p, "zone") || return nothing
            z = parse(Int, p["zone"])
            lam0 = ((z - 1) + 0.5) * π / 30 - π
            return _StepInv(_tmerc(p, E, lam0, 0.0, 0.9996, 500000.0, haskey(p, "south") ? 10000000.0 : 0.0), inv)
        end
        k0 = haskey(p, "k_0") ? _pnum(p, "k_0") : _pnum(p, "k", 1.0)
        return _StepInv(_tmerc(p, E, _pdeg(p, "lon_0"), _pdeg(p, "lat_0"), k0, _pnum(p, "x_0"), _pnum(p, "y_0")), inv)
    end
    return nothing
end

"""
    parse_pipeline(s) → PipelineEval or nothing

`s` a PROJ pipeline string (`+proj=pipeline +step …`, or a single operation)
whose every step this file can evaluate; `nothing` otherwise (PROJ then
evaluates it).
"""
function parse_pipeline(s::AbstractString)
    parts = split(s, r"\+step\b")
    head = _tokens(parts[1]); head === nothing && return nothing
    steps = _StepInv[]
    if get(head, "proj", "") == "pipeline"
        length(head) == 1 || return nothing             # global pipeline parameters: no
        for part in parts[2:end]
            p = _tokens(part); p === nothing && return nothing
            st = _parse_step(p); st === nothing && return nothing
            push!(steps, st)
        end
    else
        length(parts) == 1 || return nothing
        st = _parse_step(head); st === nothing && return nothing
        push!(steps, st)
    end
    isempty(steps) && return nothing
    depth = 0; maxd = 0
    for st in steps
        st.s isa _Push && (depth += 1)
        st.s isa _Pop && (depth -= 1)
        maxd = max(maxd, depth)
    end
    return PipelineEval(steps, maxd + 1)
end

"""
    eval_pipeline!(P, xs, ys, zs; inverse = false)

Run pipeline `P` on the points (in place), forward or (`inverse`) backward.
Non-finite input stays non-finite; a point outside a projection's domain
becomes Inf.
"""
function eval_pipeline!(P::PipelineEval, xs::AbstractVector{Float64}, ys::AbstractVector{Float64},
                        zs::AbstractVector{Float64}; inverse::Bool = false)
    order = inverse ? reverse(P.steps) : P.steps
    stack = Vector{NTuple{4,Float64}}(undef, P.nstack)
    @inbounds for k in eachindex(xs)
        x = xs[k]; y = ys[k]; z = zs[k]; t = 0.0
        sp = 0
        for st in order
            s = st.s
            fwd = st.inv == inverse
            if s isa _UnitConvert
                if s.fxy != 1.0
                    if fwd != s.inv_div          # deg → rad
                        x *= s.fxy; y *= s.fxy
                    else                          # rad → deg
                        x /= s.fxy; y /= s.fxy
                    end
                end
            elseif s isa _AxisSwap
                x, y = y, x
            elseif s isa _Push || s isa _Pop
                ispush = (s isa _Push) == fwd
                v = s.v
                if ispush
                    sp += 1; stack[sp] = (x, y, z, t)
                else
                    q = stack[sp]; sp -= 1
                    v[1] && (x = q[1]); v[2] && (y = q[2]); v[3] && (z = q[3]); v[4] && (t = q[4])
                end
            elseif s isa _Cart
                x, y, z = fwd ? _cart_fwd(s.E, x, y, z) : _cart_inv(s.E, x, y, z)
            elseif s isa _Helmert
                x, y, z = fwd ? _helmert_fwd(s, x, y, z) : _helmert_inv(s, x, y, z)
            elseif s isa _TMerc
                x, y = fwd ? _tmerc_fwd(s, x, y) : _tmerc_inv(s, x, y)
            end
        end
        xs[k] = x; ys[k] = y; zs[k] = z
    end
    return nothing
end
