# surfacewater/sgs_momentum_types.jl
# ----------------------------------
# Track M (0.15.0): the data of `--sgs-momentum loss|advection`, the
# momentum terms on SGS faces (surfacewater/sgs_momentum.jl; HYDRAULICS §9.8).
# Included before FlowState so that FlowState.sgs_mom can be concretely typed.
#
# Struct of arrays: face geometry built once from the cell polygons, and
# per-step scratch. Nothing here carries over from one step to the next (the
# discharges `edges.flux_Q` stay the state), so a checkpoint needs nothing
# from it.

"""
    SGSMomWork

Geometry and scratch arrays of the SGS momentum terms (`--sgs-momentum`),
built by `_sgs_mom_work` when the state is assembled; `FlowState.sgs_mom`,
`nothing` under `none` and for the other flow models.

- `mode`: `:loss` (formulation A, form losses) or `:advection` (formulation
  B, upwind momentum transport).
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
  `Mx`, `My` (m⁴/s²), the inflow kinetic energy `Ein` (m⁵/s³; Σ Q·|v|²/2)
  and, for `loss`, the loss coefficient `xi`.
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
    xi      :: Vector{Float64}
end
