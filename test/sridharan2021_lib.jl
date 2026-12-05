# test/sridharan2021_lib.jl
# -------------------------
# A stand-alone reference implementation of the local-inertial scheme of
# Sridharan, Bates, Sen et al. (2021), "Local-inertial shallow water model on
# unstructured triangular grids", Adv. Water Resour. 152, 103930
# (IITMFLO-2D), §3–4; the adaptive weight is that of Sridharan et al. (2020),
# WRR 56, e2020WR027357. Paper 1 item N9: a published baseline beside
# `--scheme legacy` and `recommended`. It is a test asset: it shares no code
# with the FloodA5 solver and cannot change its results.
#
# Equation numbers are the 2021 paper's. Variables: H = h + z; q_f is the
# discharge per unit width across face f, positive from cell a to cell b;
# ds the centroid-to-centroid distance; Γ the face length.
#
#   continuity (10)   hᵢⁿ⁺¹ = hᵢⁿ − Δt/Aᵢ Σ_f q_fⁿ⁺¹ Γ_f   (outward; q used directly as
#                     the face-normal flux, no cos θ and no non-orthogonal correction)
#   momentum (13)     q_fⁿ⁺¹ = (q̄_f − g h_flow Δt S_f) / (1 + g n² Δt |q_fⁿ| / h_flow^{7/3})
#                     S_f = (H_b − H_a)/ds, h_flow = max(H_a, H_b) − max(z_a, z_b);
#                     friction from the face-normal |q_fⁿ| only
#   weighting (14)    q̄_f = θ_f q_fⁿ + ½(1 − θ_f)(q̃_L + q̃_R)
#   neighbours (15–20) for cell i with sides k = 1..3 and tₖ the unit vector from
#                     centroid i towards neighbour k: t₁ = δ₁₂ t₂ + δ₁₃ t₃ (and cyclic),
#                     solved once; q̃_L for side 1 = δ₁₂ q₂ + δ₁₃ q₃, outward from i;
#                     q̃_R likewise from cell b, sign flipped into a → b
#   adaptive θ (21–22) θ_f = 1 − c_f, c_f = Δt/ds · min(|q_fⁿ|/h_flow, √(g h_flow)),
#                     clipped to [0.7, 1] (start of §5)
#   time step (23)    Δt = α min_i(Aᵢ/Pᵢ) / √(g h_max), α = 0.9
#   wet/dry (§3.3)    h_thr = 1e-6 m; q = 0 if both depths < h_thr or h_flow < h_thr;
#                     a cell below h_thr receives but does not donate; a negative
#                     depth is set to zero and the deficit taken from wet neighbours
#                     (Brufau et al. 2004); the velocity at wet/dry fronts is limited
#                     to √(g h_flow)
#
# Choices the paper leaves open (recorded in the paper repo, notes/N9_validation.md):
#   C1  θ = 1 on a face whose q̃_L or q̃_R would need a boundary side
#       (`sr_mesh(...; walls = :theta1)`, the default). C1' (`walls = :zero`): a wall
#       side enters eq. 20 with q = 0 and t its outward normal.
#   C2  The negative-depth deficit is taken from the cells the cell drained in
#       this step, in proportion to its outflow to each; anything still negative
#       after that one pass is set to zero and counted as mass error.
#   C3  "Wet/dry front": a face with a cell below h_thr at the start of the step
#       (`crit = :front`, the default); `crit = :all` limits |q|/h_flow ≤ √(g h_flow) on every face.
#   C4  Δt when the domain is dry (h_max < h_thr): `dt_max`.
#   C5  g = 9.81 m s⁻² (FloodA5's value; the paper does not state one).
#   C6  Boundary sides are closed walls, except sides given a prescribed inflow
#       q(t) per unit width (the §5.2 upstream boundary).
#
# Triangles only: any cell that is not a triangle is refused.

module Sridharan2021

using Base.Threads, Printf

export SRMesh, SRState, sr_mesh, sr_state, sr_step!, sr_run!, sr_set_velocity!,
       sr_cell_discharge, sr_volume, sr_qtilde, tri_strip,
       dambreak_li, wave_li, sr_frozen_isotropy

const G_DEFAULT = 9.81

# ───────────────────────────── mesh ─────────────────────────────

"""
Triangle mesh in planar metres, with the scheme's pre-processed geometry.
Interior face f joins cells `fa[f]` and `fb[f]`; q_f > 0 is a → b. Each cell
has three side slots k: `cface[k,i]` the interior face (0 for a boundary side,
then `cbside[k,i]` is the boundary side), `csign[k,i]` = +1 if i is the face's a.
"""
struct SRMesh
    vx::Matrix{Float64}; vy::Matrix{Float64}       # 3×n triangle vertices
    cx::Vector{Float64}; cy::Vector{Float64}       # centroids
    area::Vector{Float64}; perim::Vector{Float64}
    fa::Vector{Int}; fb::Vector{Int}
    flen::Vector{Float64}; fds::Vector{Float64}
    ftx::Vector{Float64}; fty::Vector{Float64}     # unit vector centroid a → centroid b
    fmx::Vector{Float64}; fmy::Vector{Float64}     # midpoint of the centroid segment
    fslot_a::Vector{Int}; fslot_b::Vector{Int}     # the face's slot in a and in b
    ftheta1::BitVector                              # C1: θ = 1 on this face
    cface::Matrix{Int}; csign::Matrix{Int}; cbside::Matrix{Int}
    cdelta::Array{Float64,3}                        # 2×3×n: δ for the two other slots (k+1, k+2)
    cdelta_ok::BitMatrix                            # 3×n
    bcell::Vector{Int}; blen::Vector{Float64}
    bmx::Vector{Float64}; bmy::Vector{Float64}     # boundary side midpoints
    bnx::Vector{Float64}; bny::Vector{Float64}     # outward unit normals
    min_AP::Float64
end

ncells(m::SRMesh) = length(m.area)
nfaces(m::SRMesh) = length(m.fa)

"""
    sr_mesh(polys; snap = 1e-4) → SRMesh

`polys`: one polygon per cell, a vector of (x, y) vertices in metres (a closing
repeat of the first vertex is ignored). Cells share a face where they share
both end vertices (coordinates matched on a `snap` m lattice).
"""
function sr_mesh(polys::AbstractVector; snap::Float64 = 1e-4, walls::Symbol = :theta1)
    walls in (:theta1, :zero) || error("walls must be :theta1 (C1) or :zero (C1')")
    n = length(polys)
    vx = zeros(3, n); vy = zeros(3, n)
    for (i, p) in enumerate(polys)
        pts = [(Float64(v[1]), Float64(v[2])) for v in p]
        length(pts) > 3 && pts[end] == pts[1] && pop!(pts)
        length(pts) == 3 || error("Sridharan2021: cell $i has $(length(pts)) vertices; the scheme is for triangles only")
        for k in 1:3; vx[k, i], vy[k, i] = pts[k]; end
    end
    cx = vec(sum(vx; dims = 1)) ./ 3; cy = vec(sum(vy; dims = 1)) ./ 3
    area = [abs((vx[2,i]-vx[1,i])*(vy[3,i]-vy[1,i]) - (vx[3,i]-vx[1,i])*(vy[2,i]-vy[1,i])) / 2 for i in 1:n]
    perim = [sum(hypot(vx[k%3+1,i]-vx[k,i], vy[k%3+1,i]-vy[k,i]) for k in 1:3) for i in 1:n]
    key(i, k) = (round(Int, vx[k,i]/snap), round(Int, vy[k,i]/snap))
    side_key(i, k) = (a = key(i, k); b = key(i, k % 3 + 1); a < b ? (a, b) : (b, a))
    owner = Dict{Any,Tuple{Int,Int}}()
    fa = Int[]; fb = Int[]; fslot_a = Int[]; fslot_b = Int[]
    cface = zeros(Int, 3, n); csign = zeros(Int, 3, n); cbside = zeros(Int, 3, n)
    for i in 1:n, k in 1:3
        sk = side_key(i, k)
        if haskey(owner, sk)
            (j, kj) = pop!(owner, sk)
            push!(fa, j); push!(fb, i); push!(fslot_a, kj); push!(fslot_b, k)
            f = length(fa)
            cface[kj, j] = f; csign[kj, j] = 1; cface[k, i] = f; csign[k, i] = -1
        else
            owner[sk] = (i, k)
        end
    end
    nf = length(fa)
    sidelen(i, k) = hypot(vx[k%3+1,i]-vx[k,i], vy[k%3+1,i]-vy[k,i])
    flen = [sidelen(fa[f], fslot_a[f]) for f in 1:nf]
    fds = [hypot(cx[fb[f]]-cx[fa[f]], cy[fb[f]]-cy[fa[f]]) for f in 1:nf]
    ftx = [(cx[fb[f]]-cx[fa[f]]) / fds[f] for f in 1:nf]; fty = [(cy[fb[f]]-cy[fa[f]]) / fds[f] for f in 1:nf]
    fmx = [(cx[fb[f]]+cx[fa[f]]) / 2 for f in 1:nf]; fmy = [(cy[fb[f]]+cy[fa[f]]) / 2 for f in 1:nf]
    # boundary sides (left in `owner`), in a fixed order
    bl = sort!(collect(values(owner)))
    bcell = Int[]; blen = Float64[]; bmx = Float64[]; bmy = Float64[]; bnx = Float64[]; bny = Float64[]
    for (i, k) in bl
        x1, y1, x2, y2 = vx[k,i], vy[k,i], vx[k%3+1,i], vy[k%3+1,i]
        L = hypot(x2-x1, y2-y1); mx, my = (x1+x2)/2, (y1+y2)/2
        nx, ny = (y2-y1)/L, -(x2-x1)/L
        (nx*(mx-cx[i]) + ny*(my-cy[i]) < 0) && ((nx, ny) = (-nx, -ny))
        push!(bcell, i); push!(blen, L); push!(bmx, mx); push!(bmy, my); push!(bnx, nx); push!(bny, ny)
        cbside[k, i] = length(bcell)
    end
    # δ coefficients (eqs. 15–19), once
    cdelta = zeros(2, 3, n); cdelta_ok = falses(3, n)
    tvec(i, k) = (f = cface[k,i]; f == 0 ? (bnx[cbside[k,i]], bny[cbside[k,i]]) : (csign[k,i]*ftx[f], csign[k,i]*fty[f]))
    for i in 1:n, k in 1:3
        l, mm = k % 3 + 1, (k + 1) % 3 + 1
        cface[k,i] == 0 && continue
        walls === :theta1 && (cface[l,i] == 0 || cface[mm,i] == 0) && continue
        tk = tvec(i, k); tl = tvec(i, l); tm = tvec(i, mm)
        det = tl[1]*tm[2] - tm[1]*tl[2]
        abs(det) < 1e-12 && error("Sridharan2021: cell $i has parallel centroid directions")
        cdelta[1,k,i] = (tk[1]*tm[2] - tm[1]*tk[2]) / det
        cdelta[2,k,i] = (tl[1]*tk[2] - tk[1]*tl[2]) / det
        cdelta_ok[k,i] = true
    end
    ftheta1 = BitVector([!(cdelta_ok[fslot_a[f], fa[f]] && cdelta_ok[fslot_b[f], fb[f]]) for f in 1:nf])
    SRMesh(vx, vy, cx, cy, area, perim, fa, fb, flen, fds, ftx, fty, fmx, fmy, fslot_a, fslot_b,
           ftheta1, cface, csign, cbside, cdelta, cdelta_ok, bcell, blen, bmx, bmy, bnx, bny,
           minimum(area ./ perim))
end

"""
    sr_mesh(mesh; R = 6_371_000.0) → SRMesh

From a FloodA5 mesh (anything with `.cells`, each with `.boundary` as
[lon, lat] vertices): projected to local metres about the mean vertex with
the equirectangular projection FloodA5's planar tests use. Also returns the
reference (lon0, lat0): `(srmesh, lon0, lat0)`.
"""
function sr_mesh(mesh; R::Float64 = 6_371_000.0, walls::Symbol = :theta1)
    lon0 = sum(sum(Float64(v[1]) for v in c.boundary) / length(c.boundary) for c in mesh.cells) / length(mesh.cells)
    lat0 = sum(sum(Float64(v[2]) for v in c.boundary) / length(c.boundary) for c in mesh.cells) / length(mesh.cells)
    polys = [[(deg2rad(Float64(v[1]) - lon0) * R * cosd(lat0), deg2rad(Float64(v[2]) - lat0) * R) for v in c.boundary]
             for c in mesh.cells]
    return sr_mesh(polys; walls), lon0, lat0
end

"""
    tri_strip(Lx, Ly, dx; kind = :alternate, jitter = 0.0, seed = 1) → Vector of triangles

A rectangle [0, Lx] × [0, Ly] of squares of side `dx` (Lx, Ly multiples of
dx), each split by one diagonal: `:uniform` (all the same way) or
`:alternate` (chequerboard). `jitter` moves interior vertices by up to
jitter·dx in each direction (deterministic, from `seed`), for an
unstructured-like test mesh. Mean triangle area dx²/2.
"""
function tri_strip(Lx, Ly, dx; kind::Symbol = :alternate, jitter::Float64 = 0.0, seed::Int = 1)
    nx = round(Int, Lx / dx); ny = round(Int, Ly / dx)
    X = [i * dx for i in 0:nx, j in 0:ny]; Y = [j * dx for i in 0:nx, j in 0:ny]
    if jitter > 0
        s = UInt64(seed) * 0x9E3779B97F4A7C15
        rnd() = (s = s * 6364136223846793005 + 1442695040888963407; ((s >> 11) / 2.0^53) * 2 - 1)
        for j in 1:ny-1, i in 1:nx-1
            X[i+1, j+1] += jitter * dx * rnd(); Y[i+1, j+1] += jitter * dx * rnd()
        end
    end
    tris = Vector{Vector{NTuple{2,Float64}}}()
    for j in 0:ny-1, i in 0:nx-1
        p00 = (X[i+1,j+1], Y[i+1,j+1]); p10 = (X[i+2,j+1], Y[i+2,j+1])
        p11 = (X[i+2,j+2], Y[i+2,j+2]); p01 = (X[i+1,j+2], Y[i+1,j+2])
        if kind === :uniform || (kind === :alternate && iseven(i + j))
            push!(tris, [p00, p10, p11]); push!(tris, [p00, p11, p01])
        elseif kind === :alternate
            push!(tris, [p00, p10, p01]); push!(tris, [p10, p11, p01])
        else
            error("tri_strip: kind must be :uniform or :alternate")
        end
    end
    return tris
end

# ───────────────────────────── state ─────────────────────────────

mutable struct SRState
    m::SRMesh
    z::Vector{Float64}; h::Vector{Float64}
    q::Vector{Float64}; qn::Vector{Float64}; hn::Vector{Float64}
    friction::Symbol; coef::Float64        # :manning (n) or :chezy (C); :none
    alpha::Float64; theta_min::Float64; hthr::Float64; g::Float64; dt_max::Float64
    inflow_sides::Vector{Int}              # boundary sides with a prescribed inflow
    inflow_q::Any                          # t -> q per unit width into the domain (m² s⁻¹), or nothing
    t::Float64; nsteps::Int
    vol_in::Float64                        # volume added through inflow sides
    vol_clamp::Float64                     # volume created by C2's final clamp (mass error)
    vol_redistributed::Float64             # deficit moved by C2 (conservative)
    theta_sum::Float64; theta_n::Int       # mean θ over wet faces and steps (diagnostic)
    theta::Vector{Float64}                 # θ of the last step per face (NaN where q = 0 by the wet/dry rule)
    crit::Symbol                           # C3: :front or :all
end

"""
    sr_state(m, z, h; friction = :manning, coef = 0.03, alpha = 0.9, theta_min = 0.7,
             hthr = 1e-6, g = 9.81, dt_max = 1.0, inflow_sides = Int[], inflow_q = nothing)
"""
function sr_state(m::SRMesh, z::AbstractVector, h::AbstractVector; friction::Symbol = :manning,
                  coef::Real = 0.03, alpha::Real = 0.9, theta_min::Real = 0.7, hthr::Real = 1e-6,
                  g::Real = G_DEFAULT, dt_max::Real = 1.0, inflow_sides = Int[], inflow_q = nothing,
                  crit::Symbol = :front)
    crit in (:front, :all) || error("crit must be :front or :all")
    friction in (:manning, :chezy, :none) || error("friction must be :manning, :chezy or :none")
    n = ncells(m); nf = nfaces(m)
    SRState(m, Vector{Float64}(z), Vector{Float64}(h), zeros(nf), zeros(nf), zeros(n),
            friction, Float64(coef), Float64(alpha), Float64(theta_min), Float64(hthr), Float64(g),
            Float64(dt_max), collect(Int, inflow_sides), inflow_q, 0.0, 0, 0.0, 0.0, 0.0, 0.0, 0, fill(NaN, nf), crit)
end

"Volume of water (m³)."
sr_volume(s::SRState) = sum(s.h[i] * s.m.area[i] for i in eachindex(s.h))

"""
    sr_set_velocity!(s, uv)

Face fluxes from a velocity field `uv(x, y) -> (u, v)` at the face's centroid
midpoint: q_f = h_flow (u, v)·t_f.
"""
function sr_set_velocity!(s::SRState, uv)
    m = s.m
    for f in 1:nfaces(m)
        a, b = m.fa[f], m.fb[f]
        hf = max(s.h[a] + s.z[a], s.h[b] + s.z[b]) - max(s.z[a], s.z[b])
        u, v = uv(m.fmx[f], m.fmy[f])
        s.q[f] = hf > s.hthr ? hf * (u * m.ftx[f] + v * m.fty[f]) : 0.0
    end
    return s
end

@inline _qout(m::SRMesh, q, k, i) = (f = m.cface[k, i]; f == 0 ? 0.0 : m.csign[k, i] * q[f])

"q̃ for slot k of cell i (outward from i), eq. 20."
@inline function _qtil(m::SRMesh, q, k, i)
    l, mm = k % 3 + 1, (k + 1) % 3 + 1
    return m.cdelta[1, k, i] * _qout(m, q, l, i) + m.cdelta[2, k, i] * _qout(m, q, mm, i)
end

"""
    sr_qtilde(m, q) → (qL, qR)

q̃_L and q̃_R on every interior face in the face's a → b direction (NaN where
C1 applies). For tests: with q_f = Q·t_f, both equal q_f.
"""
function sr_qtilde(m::SRMesh, q::AbstractVector)
    nf = nfaces(m); qL = fill(NaN, nf); qR = fill(NaN, nf)
    for f in 1:nf
        m.ftheta1[f] && continue
        qL[f] = _qtil(m, q, m.fslot_a[f], m.fa[f])
        qR[f] = -_qtil(m, q, m.fslot_b[f], m.fb[f])
    end
    return qL, qR
end

"Global time step, eq. 23 (C4 when dry)."
function _dt(s::SRState)
    hmax = maximum(s.h)
    hmax < s.hthr && return s.dt_max
    return min(s.alpha * s.m.min_AP / sqrt(s.g * hmax), s.dt_max)
end

"""
    sr_step!(s; dt = nothing) → dt

One step: Δt from eq. 23 (or `dt` if given, for fixed-step tests), face
fluxes (eqs. 13, 14, 20–22 and the wet/dry rules), continuity (eq. 10),
negative depths (C2).
"""
function sr_step!(s::SRState; dt = nothing)
    m = s.m; h = s.h; z = s.z; q = s.q; qn = s.qn; g = s.g; thr = s.hthr
    Δt = dt === nothing ? _dt(s) : Float64(dt)
    nf = nfaces(m)
    fr = s.friction; fc = s.coef; θmin = s.theta_min; critall = s.crit === :all
    θf = s.theta
    @threads :static for f in 1:nf
        a, b = m.fa[f], m.fb[f]
        Ha = h[a] + z[a]; Hb = h[b] + z[b]
        hf = max(Ha, Hb) - max(z[a], z[b])
        if (h[a] < thr && h[b] < thr) || hf < thr
            qn[f] = 0.0; θf[f] = NaN
            continue
        end
        q0 = q[f]; ds = m.fds[f]
        if m.ftheta1[f]
            θ = 1.0; qbar = q0
        else
            c = Δt / ds * min(abs(q0) / hf, sqrt(g * hf))
            θ = clamp(1.0 - c, θmin, 1.0)
            qL = _qtil(m, q, m.fslot_a[f], a)
            qR = -_qtil(m, q, m.fslot_b[f], b)
            qbar = θ * q0 + 0.5 * (1.0 - θ) * (qL + qR)
        end
        θf[f] = θ
        S = (Hb - Ha) / ds
        fric = fr === :manning ? g * fc^2 * Δt * abs(q0) / hf^(7 / 3) :
               fr === :chezy   ? g * Δt * abs(q0) / (fc^2 * hf^2) : 0.0
        qnew = (qbar - g * hf * Δt * S) / (1.0 + fric)
        # a cell below h_thr receives but does not donate
        if (qnew > 0 && h[a] < thr) || (qnew < 0 && h[b] < thr)
            qnew = 0.0
        end
        # C3: critical-velocity limit at wet/dry fronts
        if critall || h[a] < thr || h[b] < thr
            qmax = hf * sqrt(g * hf)
            qnew = clamp(qnew, -qmax, qmax)
        end
        qn[f] = qnew
    end
    for f in 1:nf
        isnan(θf[f]) || (s.theta_sum += θf[f]; s.theta_n += 1)
    end
    # continuity (eq. 10)
    hn = s.hn
    @threads :static for i in 1:ncells(m)
        acc = 0.0
        for k in 1:3
            f = m.cface[k, i]
            f != 0 && (acc += m.csign[k, i] * qn[f] * m.flen[f])
        end
        hn[i] = h[i] - Δt / m.area[i] * acc
    end
    # prescribed inflow (C6)
    if s.inflow_q !== nothing && !isempty(s.inflow_sides)
        qin = s.inflow_q(s.t + Δt)
        for bs in s.inflow_sides
            i = m.bcell[bs]
            hn[i] += Δt * qin * m.blen[bs] / m.area[i]
            s.vol_in += Δt * qin * m.blen[bs]
        end
    end
    # negative depths (C2), serial: rare
    for i in 1:ncells(m)
        hn[i] >= 0 && continue
        deficit = -hn[i] * m.area[i]
        tot = 0.0
        for k in 1:3
            f = m.cface[k, i]
            f == 0 && continue
            F = m.csign[k, i] * qn[f] * m.flen[f]
            F > 0 && (tot += F)
        end
        if tot > 0
            for k in 1:3
                f = m.cface[k, i]
                f == 0 && continue
                F = m.csign[k, i] * qn[f] * m.flen[f]
                F > 0 || continue
                j = m.fa[f] == i ? m.fb[f] : m.fa[f]
                hn[j] -= deficit * (F / tot) / m.area[j]
            end
            s.vol_redistributed += deficit
        else
            s.vol_clamp += deficit
        end
        hn[i] = 0.0
    end
    for i in 1:ncells(m)
        if hn[i] < 0
            s.vol_clamp += -hn[i] * m.area[i]; hn[i] = 0.0
        end
    end
    copyto!(h, hn); copyto!(q, qn)
    s.t += Δt; s.nsteps += 1
    return Δt
end

"""
    sr_run!(s, t_end; dt = nothing, callback = nothing)

Steps to `t_end` (the last step shortened to land on it). `callback(s)` after each step.
"""
function sr_run!(s::SRState, t_end::Real; dt = nothing, callback = nothing)
    while s.t < t_end - 1e-12
        Δt = dt === nothing ? _dt(s) : Float64(dt)
        sr_step!(s; dt = min(Δt, t_end - s.t))
        callback === nothing || callback(s)
    end
    return s
end

"""
    sr_cell_discharge(s) → (Qx, Qy)

Cell discharge vectors by least squares from the cell's interior faces
(q_out,k ≈ Q·t_k), for output and metrics only (the scheme does not use them).
"""
function sr_cell_discharge(s::SRState)
    m = s.m; n = ncells(m)
    Qx = zeros(n); Qy = zeros(n)
    for i in 1:n
        a11 = a12 = a22 = r1 = r2 = 0.0
        for k in 1:3
            f = m.cface[k, i]; f == 0 && continue
            tx, ty = m.csign[k, i] * m.ftx[f], m.csign[k, i] * m.fty[f]
            qo = m.csign[k, i] * s.q[f]
            a11 += tx*tx; a12 += tx*ty; a22 += ty*ty; r1 += tx*qo; r2 += ty*qo
        end
        d = a11*a22 - a12^2
        abs(d) < 1e-12 && continue
        Qx[i] = (a22*r1 - a12*r2) / d; Qy[i] = (a11*r2 - a12*r1) / d
    end
    return Qx, Qy
end

# ───────────────────────── analytic solutions ─────────────────────────

"""
    dambreak_li(x, t; xdam, hL, hR, g = 9.81) → (h, u)

Frictionless dam break on a flat bed for the local-inertial equations
(h_t + q_x = 0, q_t + g h h_x = 0: the p-system, wave speeds ±√(gh)), the
solution used by Martins et al. (2016): a left rarefaction (q = (2/3)√g
(h_L^{3/2} − h^{3/2}), h = (ξ/t)²/g in the fan) and a right shock
(s² = g (h* + h_R)/2). hR = 0 is the dry bed.
"""
function dambreak_li(x, t; xdam, hL, hR, g = G_DEFAULT)
    qraref(hs) = 2 / 3 * sqrt(g) * (hL^1.5 - hs^1.5)
    qshock(hs) = sqrt(g * (hs + hR) / 2) * (hs - hR)
    lo, hi = hR, hL
    for _ in 1:200
        mid = (lo + hi) / 2
        qraref(mid) > qshock(mid) ? (lo = mid) : (hi = mid)
    end
    hs = (lo + hi) / 2; qs = qshock(hs); us = qs / hs
    sp = sqrt(g * (hs + hR) / 2)
    ξ = (x - xdam) / t
    if ξ <= -sqrt(g * hL)
        return hL, 0.0
    elseif ξ <= -sqrt(g * hs)
        hh = ξ^2 / g
        return hh, qraref(hh) / hh
    elseif ξ <= sp
        return hs, us
    else
        return hR, 0.0
    end
end

"""
    wave_li(x, t; hB, u0, C, g = 9.81) → h

Non-breaking wave over a horizontal plane with Chézy friction (Cozzolino et
al. 2019; Sridharan et al. 2021 eqs. 24–26): uniform velocity u0, x0 = C²
h_B²/(2 u0²) (eq. 24 prints C, but x0 must be a length, and C² reproduces the
paper's Fig. 5 fronts), F_B = u0/√(g h_B), x_F0 = x0 (1 − 2F_B²);
h = h_B [F_B² + √((1 − F_B²)² − (x − u0 t)/x0)] behind the front at
x_F0 + u0 t, 0 beyond. Upstream inflow q(0, t) = u0 h(0, t).
"""
function wave_li(x, t; hB, u0, C, g = G_DEFAULT)
    x0 = C^2 * hB^2 / (2 * u0^2); F2 = u0^2 / (g * hB); xF0 = x0 * (1 - 2F2)
    x > xF0 + u0 * t && return 0.0
    return hB * (F2 + sqrt(max((1 - F2)^2 - (x - u0 * t) / x0, 0.0)))
end

# ───────────────────── frozen-coefficient isotropy (T2) ─────────────────────

"""
    sr_frozen_isotropy(m; angles_deg = 0:5:85, S = 1e-4, h = 0.5, dt = 20.0, iters = 300,
                       friction = :manning, coef = 0.03, interior_margin = 2) → NamedTuple

The frozen-coefficient friction-limit test of `frozen_isotropy_lib.jl` for
this scheme: uniform depth on a planar bed of slope S at bearing φ, the
depths reset after every step, fixed Δt. Cell discharge from
`sr_cell_discharge`; deflection = angle(Q) − angle(−∇η) over interior cells
(cells and their neighbours, `interior_margin` rings deep, off the boundary);
conductance |Q|/√S. Returns the same fields as `frozen_isotropy`.
"""
function sr_frozen_isotropy(m::SRMesh; angles_deg = 0:5:85, S::Float64 = 1e-4, h::Float64 = 0.5,
                            dt::Float64 = 20.0, iters::Int = 300, friction::Symbol = :manning,
                            coef::Real = 0.03, interior_margin::Int = 2, kwargs...)
    n = ncells(m)
    inner = trues(n)
    for i in m.bcell; inner[i] = false; end
    for _ in 1:interior_margin
        prev = copy(inner)
        for f in 1:nfaces(m)
            a, b = m.fa[f], m.fb[f]
            (!prev[a] || !prev[b]) && (inner[a] = false; inner[b] = false)
        end
    end
    idx = findall(inner)
    mean_defl = Float64[]; rms_defl = Float64[]; cond = Float64[]
    for φ in angles_deg
        gx, gy = S * cosd(φ), S * sind(φ)
        z = gx .* m.cx .+ gy .* m.cy
        s = sr_state(m, z, fill(h, n); friction, coef, kwargs...)
        for _ in 1:iters
            fill!(s.h, h)
            sr_step!(s; dt)
        end
        fill!(s.h, h)
        Qx, Qy = sr_cell_discharge(s)
        target = atan(-gy, -gx)
        d = [rad2deg(mod(atan(Qy[i], Qx[i]) - target + π, 2π) - π) for i in idx]
        push!(mean_defl, sum(d) / length(d)); push!(rms_defl, sqrt(sum(abs2, d) / length(d)))
        push!(cond, sum(hypot(Qx[i], Qy[i]) for i in idx) / length(idx) / sqrt(S))
    end
    return (angles = collect(angles_deg), mean_defl, rms_defl, cond,
            max_abs_mean_defl = maximum(abs, mean_defl), cond_ratio = maximum(cond) / minimum(cond),
            n_interior = length(idx))
end

end # module
