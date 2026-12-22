# surfacewater/sgs_momentum_types.jl
# ----------------------------------
# Track M: the data of `--sgs-momentum advection`, the
# momentum terms on SGS faces (surfacewater/sgs_momentum.jl; HYDRAULICS §9.8).
# Included before FlowState so that FlowState.sgs_mom can be concretely typed.
#
# Struct of arrays: face geometry built once from the cell polygons, the
# options of the fixes of 0.23.0, and per-step scratch. Nothing here carries
# over from one step to the next (the discharges `edges.flux_Q` stay the
# state), except `Astar` under `--sgs-mom-dt area` (0.23.0): the next time
# step reads it, so a checkpoint of such a run holds it (`face_Astar`).

"""
    SGSMomWork

Geometry and scratch arrays of the SGS momentum terms (`--sgs-momentum`),
built by `_sgs_mom_work` when the state is assembled; `FlowState.sgs_mom`,
`nothing` under `none` and for the other flow models.

- `mode`: `:advection` (upwind momentum transport).
- Interior faces (EdgeList order): the polygon side's unit normal
  cell_i → cell_j (`nx`, `ny`) and its midpoint less each cell's centre
  (`rxi`, `ryi`, `rxj`, `ryj`; m, each cell's local frame), from
  `_swe_face_geometry`; `alpha_i`, cell_i's share of the face's momentum
  volume (its centre-to-face distance along the normal over the sum of both,
  Kernkamp et al. 2011, eq. 13).
- Boundary sides: the cell → ghost-edge CSR (`gptr`, `gface`).
- Per face, this step: the flow area and length of the kernel (`Astar`,
  `Lstar`) and the face velocity `ustar` along the normal (m/s).
- Per cell, this step: the cell velocity (`ubx`, `uby`; Perot, volume
  weighted), the inflow discharge `Phi` (m³/s), the inflow momentum
  `Mx`, `My` (m⁴/s²) and the inflow kinetic energy `Ein` (m⁵/s³; Σ Q·|v|²/2).
- Options (0.23.0; `_sgs_mom_options!`, defaults the 0.19.0–0.22.0 scheme):
  `inflow` (`--sgs-mom-inflow`: `:projection`, or `:speedcap` — on sub-grid
  channel faces the inflow velocity is lifted towards the inflow faces' own
  speeds), `dt_area` (`--sgs-mom-dt area`: the time step's face velocity
  |Q|/A* with the kernel's flow area `Astar`, not the rate area `face_A`)
  and `residence` (`--sgs-mom-residence F`, 0 = off: Δt ≤ F·courant·V/min(I, O)
  on wet cells with throughflow).
- Per cell, this step, `:speedcap` only: `Sin`, the inflow faces' own speeds
  Σ|Q_k|·|u_k| (m⁴/s²); per face `sface`, the flow-path blend s of
  `_sgs_path` (0 a sub-grid channel, 1 fully wet; also under `:crossing`).
- Per face, this step, `:crossing` only (`--sgs-mom-inflow crossing`, table
  layout 5): `xcx`, `xcy`, the face's crossing point less its midpoint (m
  east / north; `A5Grid.face_cross` at the face's flow level along the face's
  tangent), the lever arm the cell velocity takes for the face.
- Prototype (not an option; docs/notes/SGS_Crossing_Point_Discussion_2026-12.md):
  `proto`, a bit mask read from `FLOODA5_SGS_MOM_PROTO` under `:crossing` and
  `:speedcap` (`_sgs_mom_proto`; 0 otherwise, and 0 is the option itself;
  bits 1–8 act under `:crossing` only): 1 the cell
  velocities' lever arms of 0.23.0 (not the crossing points), 2 the inflow
  velocity of `speedcap` (not the uncapped one on the flow path), 4 the inflow
  velocity on the flow path from the upstream cells' velocities alone (`Mpx`,
  `Mpy` = Σ|Q|·ū_b), 8 from the inflow faces' own speeds along their flow
  paths (Σ|Q|·|u_k|·p̂_k), 16 the critical-flow limit at the upstream cell's
  still-water level (no velocity head, as under `none`), 32 the cell velocity
  capped at its fastest face's speed (not twice it), 64 the critical-flow
  limit with the approach velocity head only (not the face's own), 128 the
  momentum form's rate Φ/V_u at most (w + u)/(2L*) (the energy bound), 256
  the last step's flow area itself in the velocity form (`face_A` is A·L/L_e
  with the last step's L_e; kept in `xcx`, so `:speedcap` only), 512 the cap
  of 32 only in partly wet cells (1·u_max at wet fraction ≤ 0.25, 2·u_max
  from 0.6, linear between). Under `:crossing` 3 is `speedcap`, so 19 is
  `speedcap` with the still-water limit.
"""
mutable struct SGSMomWork
    mode    :: Symbol
    nx      :: Vector{Float64}
    ny      :: Vector{Float64}
    rxi     :: Vector{Float64}
    ryi     :: Vector{Float64}
    rxj     :: Vector{Float64}
    ryj     :: Vector{Float64}
    alpha_i :: Vector{Float64}
    gptr    :: Vector{Int}
    gface   :: Vector{Int}
    Astar   :: Vector{Float64}
    Lstar   :: Vector{Float64}
    ustar   :: Vector{Float64}
    ubx     :: Vector{Float64}
    uby     :: Vector{Float64}
    Phi     :: Vector{Float64}
    Mx      :: Vector{Float64}
    My      :: Vector{Float64}
    Ein     :: Vector{Float64}
    inflow    :: Symbol            # 0.23.0: :projection | :speedcap
    dt_area   :: Bool
    residence :: Float64
    Sin     :: Vector{Float64}
    sface   :: Vector{Float64}
    xcx     :: Vector{Float64}       # layout 5, `:crossing`
    xcy     :: Vector{Float64}
    pdx     :: Vector{Float64}       # `:crossing`
    pdy     :: Vector{Float64}
    proto   :: Int                   # prototype bit mask (`:crossing`, `:speedcap`)
    Mpx     :: Vector{Float64}       # prototype 4, 8: one-frame inflow momentum
    Mpy     :: Vector{Float64}
end
