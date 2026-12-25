"""
FloodModel.jl
-------------
Flood inundation model (2-D) for polygon meshes of any family: A5 and the other
discrete global grids, Cartesian grids and planar meshes (docs/MESHES.md).

Usage:
    julia --threads auto FloodModel.jl  --meshgen <aoi.geojson>  --meshres <N>
                                        [--meshout <file>]
                                        [--dem <file.tif>]  [--dem-strict]
                                        [--vis [mode]]  [--vis-port PORT]
                                        [--output <file.h5>]  [--output-interval SECS]

    julia --threads auto FloodModel.jl  --meshload <mesh.parquet>
                                        [--dem <file.tif>]  [--dem-strict]
                                        [--vis [mode]]  [--vis-port PORT]
                                        [--output <file.h5>]  [--output-interval SECS]

    julia FloodModel.jl --help | -h

DEM flags:
    --dem FILE          GeoTIFF elevation file. Samples the DEM onto the mesh
                        and stores elevation as a static variable. When used
                        with --meshout / --meshload the sampled elevation is
                        persisted in the parquet and does not need to be
                        re-sampled on future runs.
    --dem-strict        Error if any cell centre falls outside the DEM extent.
                        Default (no flag): assign NaN for out-of-bounds cells
                        and continue with a warning.

Output flags:
    --output FILE       Write simulation output to an HDF5 file (default: off).
                        Extension should be .h5 or .hdf5.
    --output-interval N Write a snapshot every N seconds of simulation time
                        (default: 60.0).
    --stats-interval S  Statistics over the run (maxima, time of the maximum,
                        first flooding, duration) every S seconds of
                        simulation time; 0 = every step (default: at the
                        output snapshots).
    --flood-depth M     Flooded threshold of those statistics (default: 0.1 m).
    --info-steps N      Steps between the progress lines in the log
                        (default: 1000).
    --start-time T      Date and time of t = 0, ISO 8601 with its zone
                        (2005-01-07T00:00Z, 2005-01-07T01:00+01:00);
                        stored in UTC, for the viewers' dates and sun.
"""

push!(LOAD_PATH, @__DIR__)

"""
FloodA5's version string, following Semantic Versioning (semver.org):
MAJOR.MINOR.PATCH, currently in the 0.x.y initial-development phase (see
VERSIONING.md at the repository root for the project's versioning policy).
Bump PATCH for pure bug fixes with no behaviour/CLI change, MINOR for new
features, flags, or intentional behaviour changes, and reserve 1.0.0 for
the first release considered validated against real-world data.
"""
const FLOODA5_VERSION = "0.29.0"

# Guard against double-include when FloodModel.jl is included from a test
# harness that has already loaded A5Grid or stubbed the vis modules.
if !isdefined(Main, :A5Grid)
    include(joinpath(@__DIR__, "mesh", "A5Grid.jl"))
end
# FLOODA5_NO_VIS=1 (WP0, 2026-10): skip loading GLMakie and define no-op
# stubs instead. Used by CI and by headless / AI-assisted test runs: GLMakie
# needs an OpenGL context and adds a large load-time cost that no simulation
# or unit test needs. Any attempt to start the Makie viewer with the stubs
# raises a clear error. The web viewer's server (VisualisationServer, plain
# HTTP.jl since 0.8.3) is light and always loaded, so `--vis cesium` works
# headless too. Test harnesses may predefine either module (see
# test/test_edge_geometry.jl).
if get(ENV, "FLOODA5_NO_VIS", "") == "1"
    if !isdefined(Main, :MakieVisualiser)
        @eval module MakieVisualiser
            start(args...; kwargs...) =
                error("Visualisation is disabled (FLOODA5_NO_VIS=1). Unset it to use --vis makie.")
            stop(_)              = nothing
            push_frame!(args...; kwargs...) = nothing
        end
    end
end
if !isdefined(Main, :VisualisationServer)
    include(joinpath(@__DIR__, "visualisation", "VisualisationServer.jl"))
end
if !isdefined(Main, :MakieVisualiser)
    include(joinpath(@__DIR__, "visualisation", "MakieVisualiser.jl"))
end

using .A5Grid
using .A5Grid: SGSTable, wse_from_volume, wetted_area_from_wse,
               face_apk, face_table_from_profile, wet_centroid,
               sgs_table, build_sgs_tables!,
               grid_disk_neighbours, grid_disk_neighbours_batch,
               _polygon_area_m2, _shared_edge, _haversine_m

# Cartesian mesh backend (cartesian-formulation branch) — pure Julia, no
# Python bridge. Included after A5Grid/`using .A5Grid` so its top-level code
# (a plain include, same pattern as mesh/DiamondFlux.jl — not its own
# module) can reference A5Cell/A5Mesh unqualified. See mesh/CartesianGrid.jl
# for the design rationale.
if !isdefined(Main, :generate_cartesian_mesh)
    include(joinpath(@__DIR__, "mesh", "CartesianGrid.jl"))
end
# Discrete-global-grid meshes (H3, IGEO7, ISEA3H, HEALPix, rHEALPix) for
# --meshgen-dggs: a wrapper over mesh/dggs_families.py (docs/MESHES.md).
if !isdefined(Main, :dggs_generate)
    include(joinpath(@__DIR__, "mesh", "DGGSGrid.jl"))
end

using .VisualisationServer
using .MakieVisualiser
using JSON3
using Dates
using Statistics: mean, quantile
using LinearAlgebra: Diagonal
using HDF5
# HDF5 output format (0.4.0, format 2): writer and reader, io/FloodA5Output.jl
if !isdefined(Main, :FloodA5Output)
    include(joinpath(@__DIR__, "io", "FloodA5Output.jl"))
end
const FO = FloodA5Output
# Statistics over the run (0.8.13): the accumulator the viewers' statistics
# use (analysis/hazard.jl), so the model's /statistics and a viewer's
# statistics from the frames agree.
module FloodA5Stats
include(joinpath(@__DIR__, "analysis", "hazard.jl"))
end
const HZ = FloodA5Stats
using Polyester: @batch   # WP4 stage 2: non-allocating threaded loops; always
                         # `per=core` — the default spins on every logical core and
                         # starves the serial parts of a step under --threads auto
using ArchGDAL

# ---------------------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------------------

# Push a frame to the visualiser every N simulation steps.
const VIS_INTERVAL = 1

# Supported visualisation modes.
const VIS_MODES = (:makie, :cesium, :giro3d)

"Whether `--vis` mode `m` is a web globe viewer (VisualisationServer): CesiumJS or Giro3D."
_web_vis(m::Symbol) = m === :cesium || m === :giro3d

# Number of sides (neighbours) of an A5 pentagon interior cell.
#
# NOTE (cartesian-formulation branch, generalisation refactor): this constant
# is retained ONLY as a convenience literal for A5-specific test fixtures and
# for the derivation comment below — production geometry-dependent code no
# longer reads it directly. The actual mesh-wide neighbour ceiling is now a
# per-mesh, runtime-derived quantity, `FlowState.max_neighbours` (computed in
# `initialise_flow_model` from the mesh's own adjacency, not assumed to be
# 5), so that a non-pentagonal backend (Cartesian: 4; a future mixed
# hex/pentagon or hex/quad tiling such as IGEO7/HEALPix: 6+) sizes and caps
# everything correctly without editing this constant or any of the functions
# that used to read it. See `_donor_edge_divisor(state)` below and
# `FlowState.max_neighbours`'s docstring. A future refactor could retire this
# constant entirely once the A5 test-fixture files are updated to stop
# referencing it directly; not done in this pass to avoid touching ~15 test
# files for a change with no behavioural effect on A5 itself.
#
# The per-edge donor limiter caps each edge transfer at
# volume[donor] / (2 * max_neighbours). Divisor = 2*N_SIDES = 10 for A5:
# even if all 5 edges of a cell fire simultaneously, the maximum total
# outflow is 5 * V/10 = V/2 = 50%, preserving the intended half-step
# stability criterion.  (Divisor = N_SIDES = 5 allowed 100% drainage when all
# edges fired together, driving oscillations — Bug 49 Fix A.) The same ×2
# safety-margin reasoning applies verbatim to any neighbour count — see
# `_donor_edge_divisor`.
const N_SIDES           = 5
const DONOR_EDGE_DIVISOR = 2 * N_SIDES   # = 10, A5-specific default; see note above

"""
    _norm_cell_id(id::AbstractString) -> String

Normalise a cell ID string for use as a dictionary key throughout the mesh
pipeline (adjacency lookups, EdgeList construction, ghost-edge matching).

A5 cell IDs are 64-bit values that `pya5`'s `u64_to_hex` sometimes returns
without leading zeros; round-tripping through a hex parse and a fixed
16-character zero-padded re-encode (`A5Grid._to_hex`) ensures parquet-stored
IDs and IDs returned by `grid_disk_neighbours` compare equal.

This is an A5-specific quirk, not a general requirement of the mesh
pipeline — cell IDs from other backends (Cartesian, future IGEO7/HEALPix)
are not guaranteed to be parseable as a hex UInt64, and don't need to be.
Falls back to returning `id` unchanged whenever the hex round-trip isn't
applicable, so every other backend's own ID scheme passes through
unmodified rather than crashing here.
"""
@inline _norm_cell_id(id::AbstractString)::String = A5Grid._norm_hex_id(id)   # 0.10.0: fast path

# ---------------------------------------------------------------------------
# Flow model types
# ---------------------------------------------------------------------------

# ---------------------------------------------------------------------------
# Flow model types
# ---------------------------------------------------------------------------

"""
    FlowMethod — abstract supertype for solver selection.

  StandardFlow(; manning_n=0.03)
      Local-inertial (Bates 2010) solver on mean cell elevation.  WSE = bed + depth.
      Fast; suitable for initial runs and validation.

  SGSFlow(; manning_n=0.03)
      Local-inertial solver with sub-grid hypsometric storage tables.
      Allows partial cell wetting.  Requires `build_sgs_tables!` to have
      been run; tables are loaded from the `.sgs.h5` companion file and
      stored in `FlowState.sgs_tables` at initialisation time.
"""
abstract type FlowMethod end

struct StandardFlow <: FlowMethod
    manning_n :: Float64
end
StandardFlow(; manning_n::Float64 = 0.03) = StandardFlow(manning_n)

struct SGSFlow <: FlowMethod
    manning_n :: Float64
end
SGSFlow(; manning_n::Float64 = 0.03) = SGSFlow(manning_n)

# R1 (2026-10): full shallow-water reference solver (surfacewater/swe_reference.jl)
struct SWEFlow <: FlowMethod
    manning_n :: Float64
end
SWEFlow(; manning_n::Float64 = 0.03) = SWEFlow(manning_n)

"""
    EdgeList

All undirected edges in the mesh, indexed 1:n_edges.  Each edge is stored
exactly once — from the perspective of the cell with the lower array index
(`cell_i < cell_j` always).  This canonical ordering is enforced by
`_build_edge_list` and is the basis for correct single-pass flux computation.

Sign convention for `flux` and `flux_Q` (docs/HYDRAULICS.md §2):
  positive  → flow from cell_j to cell_i (cell_i gains)
  negative  → flow from cell_i to cell_j (cell_i loses)
(The face normal points from i to j, so a cell vector q has q·n̂ = −flux.)

Forward-compatibility for multi-resolution (Phase 3):
  - `res_i`, `res_j` — A5 resolution levels (added in Phase 3)
  - `active`         — bitmask for AMR active/inactive edges (added in Phase 3)
  - The struct is sized to `max_edges` at initialisation; `n_edges` is the
    current active count (for single-resolution, n_edges == max_edges).
"""
struct EdgeList
    n_edges      :: Int
    cell_i       :: Vector{Int}        # lower cell index  (cell_i < cell_j always)
    cell_j       :: Vector{Int}        # higher cell index
    width        :: Vector{Float64}    # shared edge length (m)
    L            :: Vector{Float64}    # centre-to-centre haversine distance (m)
    cos_theta    :: Vector{Float64}    # non-orthogonality correction (1.0 = orthogonal)
                                       #   used by the legacy/uncorrected kernels
                                       #   (_bates_flux, _manning_flux_ra) only.
    sill         :: Vector{Float64}    # sill elevation (m) — bed or SGS minimum
    flux         :: Vector{Float64}    # q (m²/s) at t-dt, > 0 from cell_j to cell_i
                                       #   used by standard flow and SGS Bates kernel
    flux_Q       :: Vector{Float64}    # Q (m³/s) at t-dt, > 0 from cell_j to cell_i
                                       #   used by SGS R-A kernel only; zero otherwise
    # Q-centred scheme (spatial momentum smoothing for checkerboard suppression).
    # For edge e connecting ci→cj, collinear_i[e] is the index of the edge of ci
    # most collinear with e (most opposite in direction — the "upstream" side).
    # collinear_j[e] similarly for cj. 0 = no collinear edge found (boundary cell).
    # Used by step_standard! and step_sgs! Phase A to compute smoothed q_prev.
    collinear_i  :: Vector{Int}        # index of most-collinear edge on ci side
    collinear_j  :: Vector{Int}        # index of most-collinear edge on cj side
                                       # (negative = oriented against e; see
                                       # _orient_collinear!)
    # Non-orthogonal gradient correction (flow-direction-fixes branch).
    #
    # ⚠️  REVISION NOTE (2026-06-24): skew_x[e]/skew_y[e] previously held a
    # *positional* offset vector (face midpoint minus centre-to-centre/face
    # intersection point). That formulation was found to be geometrically
    # incorrect during T-NOC5b investigation — see _edge_geometry's
    # docstring (A5Grid.jl) for the full account. These fields now hold a
    # *directional* correction vector V̂ = n̂ - c·d̂ (dimensionless, m⁻¹ in
    # effect — NOT a positional offset in metres despite the field names,
    # which were kept unchanged to minimise the diff).
    #
    # cos_theta[e] is now the ORIENTED cosine c = d̂·n̂ ∈ [0,1] (n̂ oriented
    # so d̂·n̂ ≥ 0 — see _edge_geometry), used by BOTH the legacy kernels
    # (as a magnitude-only scalar, L_eff = L×cos_theta) and the corrected
    # kernels (as the coefficient `c` in the formula below).
    #
    # V̂ = n̂_f − c·d̂: the tangential component of the face normal after
    # removing its projection onto d̂. Retained as a diagnostic (|V̂| = sin θ)
    # and used in the local-orthogonal + non-orthogonal-correction formula
    # (OpenFOAM-style decomposition, 2026-08-18 — see step_standard! Phase A
    # for the full rationale):
    #   dWSE_n = c·(wse_ci − wse_cj) − alpha·L·(∇WSE_f·V̂)
    # The dominant (orthogonal) term uses the direct, locally-measured WSE
    # difference between the two adjacent cells; only the smaller
    # non-orthogonal remainder comes from the WLSQ-reconstructed gradient.
    # A prior formula (2026-07-22 to 2026-08-17) computed BOTH terms from the
    # reconstructed gradient alone (dWSE_n = −c·(∇WSE_f·d_vec_m) −
    # alpha·L·(∇WSE_f·V̂), i.e. "purely gradient-driven") — this passed every
    # symmetry/correctness test available at the time but produced a severe
    # dt-dependent north/south instability on the real planar-slope mesh once
    # combined with cell-vector momentum (two independent WLSQ
    # reconstructions over the same stencil feeding back into the same flux
    # equation, with no locally-anchored term in either). (0,0) for
    # orthogonal edges → no correction, either way.
    skew_x       :: Vector{Float64}    # V̂_x component (dimensionless)
    skew_y       :: Vector{Float64}    # V̂_y component (dimensionless)
    # Pre-computed d_vec_m: displacement from cell_i to cell_j in local
    # equirectangular metres centred on cell_i. Same cos_lat0 convention as
    # _build_wlsq_weights!. Retained for diagnostics; no longer used in the
    # current dWSE_n formula (superseded 2026-08-18 — see skew_x/skew_y
    # comment above), which uses the direct wse_ci−wse_cj difference instead
    # of ∇WSE_f·d_vec_m for the orthogonal term.
    dx_m         :: Vector{Float64}    # x-component of cj−ci (local m, E+)
    dy_m         :: Vector{Float64}    # y-component of cj−ci (local m, N+)
    # Unit face normal: n̂_f = c·d̂ + V̂  (always oriented so that d̂·n̂_f ≥ 0,
    # i.e. n̂_f has a component pointing from cell_i toward cell_j).
    # Derived at build time from cos_theta, dx_m/L, dy_m/L, skew_x, skew_y.
    # Used in both the n̂_f gradient projection and the cell-vector momentum
    # formulation (Phase A projection and Phase D reconstruction).
    # For degenerate edges (NaN cos_theta): set to (0,0) and skip in WLSQ.
    nf_x         :: Vector{Float64}    # face normal x-component (dimensionless)
    nf_y         :: Vector{Float64}    # face normal y-component (dimensionless)
end

# DiamondFluxTable (needs only A5Cell and EdgeList) is defined here, before
# FlowState, so that FlowState.diamond_table can be concretely typed (WP4:
# an `Any` field read in the threaded edge loop costs a dynamic dispatch per
# edge per step).
include(joinpath(@__DIR__, "mesh", "DiamondFlux.jl"))
# SWEWork (R1 shallow-water reference solver), for FlowState.swe
include(joinpath(@__DIR__, "surfacewater", "swe_types.jl"))
# SGSMomWork (--sgs-momentum, Track M), for FlowState.sgs_mom
include(joinpath(@__DIR__, "surfacewater", "sgs_momentum_types.jl"))
# WP5: compute backends (CPU threads, KernelAbstractions devices)
include(joinpath(@__DIR__, "surfacewater", "precision.jl"))   # 0.6.0: --precision
include(joinpath(@__DIR__, "surfacewater", "backend.jl"))

"""
    StepWorkspace

Per-step work arrays reused across steps (WP4, 2026-10), sized lazily by
`_workspace!` from the state's cell and edge counts. Contents are scratch:
nothing in them carries over from one step to the next, except the SGS
edge slots (`slot_i`/`slot_j`, built once from `adj_matrix`).
"""
mutable struct StepWorkspace
    edge_vol  :: Vector{Float64}   # signed edge volume this step (ne)
    flux_prev :: Vector{Float64}   # start-of-step snapshot of the momentum array (ne)
    dV        :: Vector{Float64}   # cell volume change (n)
    wse       :: Vector{Float64}   # cell WSE (n)
    out       :: Vector{Float64}   # positivity outflow totals (n)
    slot_i    :: Vector{Int}       # adjacency slot of cell_j in cell_i's list (ne; SGS)
    slot_j    :: Vector{Int}       # adjacency slot of cell_i in cell_j's list (ne; SGS)
    veta      :: Vector{Float64}   # diamond vertex WSE this step (n_vertices)
    vwet      :: Vector{Bool}      # diamond vertex stencil all wet (n_vertices)
    # cell → edge CSR, each cell's edges in increasing edge index (WP4 stage 2):
    # cell i's edges are cedge[cptr[i]:cptr[i+1]-1]. Gathering over it in this
    # order repeats the serial scatter's additions exactly (bit-identical).
    cptr      :: Vector{Int}
    cedge     :: Vector{Int}
    # Active-edge set (WP4 stage 3) — see _active_edges!. `act[1:n_act]` are the
    # edges visited this step, `prev` last step's wet-incident set; `stamp`
    # de-duplicates (generation counter `gen`); `dry_live` are edges that can
    # carry flux even with both cells dry; `geo_key` detects changes of the
    # elevations/sills/areas they were computed from.
    act       :: Vector{Int}
    n_act     :: Int
    prev      :: Vector{Int}
    stamp     :: Vector{UInt32}
    gen       :: UInt32
    dry_live  :: Vector{Int}
    geo_key   :: Float64
    ready     :: Bool
    prev_all  :: Bool
    vact      :: Vector{Int}       # vertices of the active edges (diamond)
    vstamp    :: Vector{UInt32}
    # η filter (D4, surfacewater/eta_filter.jl), built on first use
    f_dx      :: Matrix{Float64}   # neighbour offsets per adjacency slot (m)
    f_dy      :: Matrix{Float64}
    f_eta     :: Vector{Float64}   # post-update WSE (n)
    f_r       :: Vector{Float64}   # high-frequency residual (n)
    f_out     :: Vector{Float64}   # per-cell positivity scale (n)
    f_flux    :: Vector{Float64}   # face exchange this step, m³, positive into cell_i (ne)
    # momentum damping (D6′, surfacewater/momentum_damping.jl), built on first use
    m_tail    :: Vector{Int}       # oriented end vertices per face (0 = none) (ne)
    m_head    :: Vector{Int}
    m_vptr    :: Vector{Int}       # vertex → faces CSR
    m_vedge   :: Vector{Int}
    m_vsign   :: Vector{Float64}   # circulation sign of each face at the vertex
    m_interior :: BitVector        # vertex with a closed fan of cells
    m_psi     :: Vector{Float64}   # streamfunction this step (n_vertices)
    m_u       :: Vector{Float64}   # face velocity (ne)
    m_w       :: Vector{Float64}   # face wetness weight (ne)
    m_h       :: Vector{Float64}   # face flow depth (ne)
    # SGS (0.7.0): flow area of each face at the last step (ne), for the
    # time-step limit of partly wet cells (_sgs_face_rate)
    face_A    :: Vector{Float64}
    # SGS flow-path geometry (0.7.0, _sgs_path): wetted-area centroid (m from
    # the cell centre) and wetted fraction of each cell this step (n), and
    # per face the centre-to-centre vector i→j (m) (ne; built by _edge_slots!)
    wcx       :: Vector{Float64}
    wcy       :: Vector{Float64}
    wfrac     :: Vector{Float64}
    e_dx      :: Vector{Float64}
    e_dy      :: Vector{Float64}
end
StepWorkspace() = StepWorkspace(Float64[], Float64[], Float64[], Float64[], Float64[],
                                Int[], Int[], Float64[], Bool[], Int[], Int[],
                                Int[], 0, Int[], UInt32[], UInt32(0), Int[], NaN, false, true,
                                Int[], UInt32[],
                                zeros(0, 0), zeros(0, 0), Float64[], Float64[], Float64[], Float64[],
                                Int[], Int[], Int[], Int[], Float64[], falses(0),
                                Float64[], Float64[], Float64[], Float64[], Float64[],
                                Float64[], Float64[], Float64[], Float64[], Float64[])

# BCType and GhostEdge must be defined before FlowState (which has ghost_cell_bc field).
# They are defined here rather than in boundary_conditions.jl so that FlowState can
# reference them directly.  The full boundary_conditions.jl (which builds on these types)
# is included later after InjectionPoint and RainPoint are defined.

"""
    BCType

Boundary condition type for domain-edge (ghost) edges.
See `boundaryinputs/boundary_conditions.jl` for full documentation.
"""
@enum BCType begin
    Closed
    ZeroGradient
    Critical
    FixedWSE
    FixedQ
end

"""
    GhostEdge

Pre-computed geometry and momentum state for a virtual edge at the domain boundary.
See `boundaryinputs/boundary_conditions.jl` for full documentation.
"""
mutable struct GhostEdge
    cell_index       :: Int      # boundary cell index
    width            :: Float64  # actual missing-edge haversine length (m)
    L                :: Float64  # cell-centre to ghost-centre distance (m)
    sill             :: Float64  # bed elevation at this edge (m)
    flux_prev        :: Float64  # momentum state (q m²/s or Q m³/s)
    is_Q_flux        :: Bool     # true = SGS R-A Q (m³/s); false = standard q (m²/s)
    interior_nb_idx  :: Int      # index of the interior neighbour most aligned with
                                 # the outward normal; used for gradient extrapolation.
                                 # 0 if no interior neighbour found (isolated boundary).
    interior_nb_L    :: Float64  # haversine distance ci → interior_nb (m)
    # R1 (2026-10): geometric face data for the shallow-water reference solver
    nx               :: Float64  # outward unit normal of the polygon side (local east/north)
    ny               :: Float64
    rx               :: Float64  # side midpoint − cell centre (m, local frame)
    ry               :: Float64
    # 0.7.0 (SGS): the cell's face-table slot of this boundary side
    # (A5Grid.boundary_side_slots), 0 if it has no table (rectangle fallback)
    slot             :: Int
    # 0.7.0 (SGS, --open-boundary normal): the bed slope of the normal-depth
    # outflow through this side: the slope of the valley floor leading to the
    # boundary cell (_thalweg_slope), ≥ 1e-4; NaN: not available (the slope to
    # the inward neighbour's mean elevation is used, as standard flow does)
    slope            :: Float64
end
GhostEdge(cell_index, width, L, sill, flux_prev, is_Q_flux, interior_nb_idx, interior_nb_L) =
    GhostEdge(cell_index, width, L, sill, flux_prev, is_Q_flux, interior_nb_idx, interior_nb_L,
              0.0, 0.0, 0.0, 0.0, 0, NaN)
GhostEdge(cell_index, width, L, sill, flux_prev, is_Q_flux, interior_nb_idx, interior_nb_L, nx, ny, rx, ry) =
    GhostEdge(cell_index, width, L, sill, flux_prev, is_Q_flux, interior_nb_idx, interior_nb_L,
              nx, ny, rx, ry, 0, NaN)
GhostEdge(cell_index, width, L, sill, flux_prev, is_Q_flux, interior_nb_idx, interior_nb_L, nx, ny, rx, ry, slot) =
    GhostEdge(cell_index, width, L, sill, flux_prev, is_Q_flux, interior_nb_idx, interior_nb_L,
              nx, ny, rx, ry, slot, NaN)

# InjectionPoint and RainPoint are defined here (before FlowState and before the
# boundaryinputs includes) because sources.jl dispatches apply_source! on these
# types using concrete type annotations, which Julia resolves at include time.

# AbstractSource is declared here (before InjectionPoint and RainPoint which are
# concrete subtypes) so that their struct definitions can reference the supertype.
# The full AbstractSource documentation and dispatch methods live in
# boundaryinputs/sources.jl which is included after these structs.
abstract type AbstractSource end

"""
    InjectionPoint <: AbstractSource

A fixed-rate point source: water added to the nearest mesh cell at a
constant volumetric flow rate (m³/s) for the duration of the simulation.
"""
struct InjectionPoint <: AbstractSource
    cell_index :: Int       # index into state.cell_ids
    cell_id    :: String    # hex cell ID (for logging)
    rate_m3s   :: Float64   # volumetric flow rate (m³/s)
    lon        :: Float64   # source longitude (degrees)
    lat        :: Float64   # source latitude (degrees)
end

"""
    RainPoint

A localised rainfall source: water added to the nearest mesh cell at a
rate equivalent to a given rainfall intensity (mm/hr) applied over that
cell's plan area.  Unlike `--rainfall` (which applies to every cell),
`--rainpoint` applies only to the single nearest cell.

`rate_m3s` is pre-computed as `rainfall_mm_hr / 3_600_000 × cell_area_m2`
and stored so the simulation loop is identical to the InjectionPoint path.
"""
struct RainPoint <: AbstractSource
    cell_index     :: Int       # index into state.cell_ids
    cell_id        :: String    # hex cell ID (for logging)
    rate_m3s       :: Float64   # volumetric flow rate (m³/s) = mm_hr/3.6e6 × area
    lon            :: Float64   # requested longitude (degrees)
    lat            :: Float64   # requested latitude (degrees)
    rainfall_mm_hr :: Float64   # original user input (mm/hr) — for logging
end

"""
Hydrodynamic state of the flood model at a single timestep.

Primary state variable is `volume` (m³ stored water per cell).  All other
fields are either static mesh geometry or diagnostics updated each step.
Fields are in mesh.cells order (index i ↔ cell i).

`edges` holds all undirected mesh edges; `adj_matrix` is retained for
neighbour queries (wet/dry triggers, BC injection) independently of the
flux computation.
"""
mutable struct FlowState
    cell_ids    :: Vector{String}
    water_depth :: Vector{Float64}   # m above local bed (diagnostic)
    volume      :: Vector{Float64}   # m³ stored — primary state variable
    velocity    :: Vector{Float64}   # m/s scalar magnitude (diagnostic)
    vel_u       :: Vector{Float64}   # m/s eastward  velocity component (lon direction)
    vel_v       :: Vector{Float64}   # m/s northward velocity component (lat direction)
    elevation   :: Vector{Float64}   # bed elevation above datum (m)
    manning_n   :: Vector{Float64}   # Manning's roughness per cell
    cell_area   :: Vector{Float64}   # plan area (m²)
    cell_lons   :: Vector{Float64}   # cell centre longitude (degrees, EPSG:4326)
    cell_lats   :: Vector{Float64}   # cell centre latitude  (degrees, EPSG:4326)
    adjacency   :: Dict{String, Vector{String}}  # cell_id → neighbour ids
    adj_matrix  :: Matrix{Int}       # (max_nb × n_cells) index matrix, 0=none
    edges       :: EdgeList          # all undirected edges, computed once
    sgs_tables  :: Vector{SGSTable}  # SGSFlow tables, or empty (WP4: was Vector{Any})
    # ── Open boundary / ghost-edge fields (Feature 2) ────────────────────
    # These are populated by _build_ghost_edges() in initialise_flow_model.
    # If _build_ghost_edges has not been called (legacy construction), these
    # have safe empty/zero defaults so existing code is unaffected.
    boundary_mask  :: BitVector       # true = domain-edge cell (< max_neighbours)
    ghost_edges    :: Vector{GhostEdge}  # one per missing edge slot (WP4: was Vector{Any})
    ghost_cell_bc  :: Vector{BCType}     # BC type per ghost edge     (WP4: was Vector{Any})
    vol_removed    :: Float64         # cumulative outflow through ghost edges (m³)
    # ── Non-orthogonal gradient correction (flow-direction-fixes, Step 2) ──
    # grad_wse: per-cell WSE gradient (∇WSE_x, ∇WSE_y), local equirectangular
    # frame, recomputed every step by _compute_wse_gradients! before the edge
    # flux loop. Shape (2, n_cells): row 1 = x-component, row 2 = y-component.
    # Only meaningful when gradient_correction is true; left at its last
    # computed value (or zero, pre-first-step) when false, but unused by the
    # legacy/uncorrected kernels.
    grad_wse        :: Matrix{Float64}
    # wlsq_weights: pre-computed weighted least-squares projection matrix per
    # cell, built once by _build_wlsq_weights! at init time and never mutated
    # thereafter. Shape (2*max_neighbours, n_cells): rows 1:max_neighbours are
    # the x-gradient weights (one per adjacency slot, in adj_matrix slot
    # order — NOT EdgeList order), rows max_neighbours+1:2*max_neighbours the
    # y-gradient weights. Zero for slots beyond a cell's actual neighbour
    # count and for cells with < 2 neighbours (gradient undefined; grad_wse
    # stays zero for those cells).
    # See FloodA5_NonOrthogonal_Correction_Plan.md §4.2, §5.1.
    wlsq_weights    :: Matrix{Float64}
    # q_centre_theta: θ for the Q-centred spatial momentum smoothing scheme
    # (see flow2d.jl _q_centred). Set via --q-centre-theta; default 0.9
    # (LISFLOOD-FP standard). θ = 1.0 disables smoothing entirely.
    q_centre_theta  :: Float64
    # gradient_correction: when true, step_standard!/step_sgs! Phase A use
    # the WLSQ-corrected flux kernels (_bates_flux_corrected,
    # _manning_flux_ra_corrected — added in a later step); when false, the
    # legacy/uncorrected kernels (_bates_flux, _manning_flux_ra) are used.
    # Set via --gradient-correction. Both code paths are retained side by
    # side for A/B benchmarking per FloodA5_NonOrthogonal_Correction_Plan.md
    # §3 (Design Decisions).
    gradient_correction       :: Bool
    # Scale factor for the V̂ (non-orthogonal correction) term:
    #   dWSE_n = c·(wse_ci − wse_cj) − alpha·L·(∇WSE_f·V̂)
    # alpha=1.0 (default): full V̂ correction applied.
    # alpha=0.0: orthogonal-only (direct WSE-difference term alone, V̂ dropped).
    # Intermediate values allow empirical calibration for research/diagnosis.
    # NOTE: a fixed alpha is NOT a viable production correction — it cannot
    # self-calibrate to mesh geometry. This flag exists purely to characterise
    # the V̂ feedback mechanism and inform the architectural decision
    # (per-cell velocity vector) documented in the handover summary.
    # Formula updated 2026-08-18 — see step_standard! Phase A and the
    # EdgeList skew_x/skew_y field comment for the full rationale (reverts
    # to a locally-anchored orthogonal term after a purely-gradient-driven
    # variant was found to produce a real-mesh directional instability).
    # Set via --gradient-correction-alpha.
    gradient_correction_alpha :: Float64
    # ── Cell-vector discharge state (Stage 2, cell-momentum branch) ────────
    # Replaces per-edge scalar q_prev as the momentum state for the standard
    # flow solver when --momentum-model cell is active.
    # Called qvec (not momentum) because units are m²/s not kg/(m·s), and the
    # WLSQ projection is a filtering operation on face observations.
    # Coordinate frame: local equirectangular (same as wlsq_weights/grad_wse).
    qvec_u         :: Vector{Float64}    # eastward unit discharge (m²/s)
    qvec_v         :: Vector{Float64}    # northward unit discharge (m²/s)
    # (slot, cell) -> edge index in EdgeList. 0 = no edge (boundary).
    # Built once by _build_cell_edge_index! at init.
    cell_edge_index :: Matrix{Int}
    # WLSQ projection matrix: face fluxes -> (qvec_u, qvec_v).
    # Shape (2*max_neighbours x n_cells): rows 1:max_neighbours = qvec_u
    # weights, max_neighbours+1:2*max_neighbours = qvec_v weights.
    # Observation: qvec_i . n_hat_f = -flux[e] for each adjacent edge e.
    # Weights: edge width. Built by _build_mom_weights! at init.
    mom_weights    :: Matrix{Float64}
    # :edge (legacy, default) or :cell (Stage 2). Set via --momentum-model.
    momentum_model :: Symbol
    # ── Diamond face-flux method (Phase C, directional-bias-reformulation) ──
    # Selects how dWSE_n is constructed when gradient_correction is true:
    #   :legacy  (default) — existing c·(wse_ci-wse_cj) − alpha·L·(∇WSE_f·V̂)
    #                         WLSQ+skew formula (step_standard! Phase A, as-is)
    #   :diamond            — B2/B3 diamond face-normal derivative, computed
    #                         directly per edge (mesh/DiamondFlux.jl); the
    #                         actual architectural fix per
    #                         FloodA5_DirectionalBias_ReformulationPlan_v4.md
    #                         §0.1 — no cell-averaged-then-projected gradient.
    # Set via --face-flux-method. Independent of momentum_model and
    # gradient_correction_alpha (both still apply to the :legacy path only;
    # the diamond path has no alpha — B1 §3.3 proved the full V̂ term is
    # exact, not a tunable correction).
    face_flux_method :: Symbol
    # diamond_table: DiamondFluxTable when face_flux_method == :diamond,
    # `nothing` otherwise (including for :legacy — the table is NOT built
    # unconditionally, unlike wlsq_weights, since it is meaningfully more
    # expensive to construct — vertex-table Dict build — and per-edge
    # `valid[e]` is edge-specific, not a cheap always-safe placeholder like
    # a zero-filled matrix). (WP4: was `Any`; mesh/DiamondFlux.jl is now
    # included before FlowState so the field can be concretely typed.)
    diamond_table :: Union{Nothing,DiamondFluxTable}
    # ── Generalised neighbour-count ceiling (cartesian-formulation branch) ──
    # max_neighbours: the maximum number of neighbours any cell in this mesh
    # has, derived once in initialise_flow_model from the mesh's own
    # adjacency (NOT hardcoded — see N_SIDES's declaration comment). 5 for
    # A5, 4 for a Cartesian grid, 6 for a future hex-dominant mixed tiling
    # (IGEO7/HEALPix) with occasional lower-valence exception cells.
    #
    # This is a storage CEILING (it sizes adj_matrix/wlsq_weights/
    # mom_weights/cell_edge_index, and sets the ×2-safety-margin donor/
    # volume-limiter divisors), NOT a claim that every cell has this many
    # neighbours. Cells with fewer (boundary cells on any mesh, or genuine
    # lower-valence interior cells on a mixed tiling) simply leave the extra
    # slots zero-padded, exactly as A5 boundary cells already did before
    # this field existed. The ACTUAL neighbour count for a specific cell i
    # is always available on demand — count(!iszero, view(adj_matrix,:,i))
    # — so no separate per-cell array is stored here.
    max_neighbours :: Int
    # ── Friction model (WP1, 2026-10) ──────────────────────────────────────
    # :component (default, Bates 2010 / LISFLOOD-FP ACC: friction uses the
    # face-normal |q_n| only) or :vector (friction and the Froude limiter use
    # |q| = √(q_n² + q_t²), with q_t from the reconstructed cell vectors).
    # Under :vector the cell-vector reconstruction (Phase F) runs every step
    # whatever the momentum model. Set via --friction-model. See flow2d.jl
    # "Friction model" and FloodA5_Review_and_ForwardPlan_2026-10.md §3.
    friction_model :: Symbol
    # ── Limiters and CFL (WP2, 2026-10) ────────────────────────────────────
    # limiter: :legacy (default — per-edge volume limiter Fix B + per-edge
    # donor cap in Phase B) or :positivity (one positivity-preserving scale
    # factor per donor cell, applied to all of its outflows; see flow2d.jl
    # _positivity_scale!). Set via --limiter.
    limiter        :: Symbol
    # cfl_mode: :legacy (default — √(min area) with the 99th-percentile depth)
    # or :local (per-cell max-reduction of √(g h_i)/ℓ_i; see _cfl_dt).
    # Set via --cfl-mode.
    cfl_mode       :: Symbol
    # cell_length: ℓ_i = 4A_i/P_i (m), the per-cell CFL length for
    # cfl_mode = :local; P_i includes ghost (domain-edge) faces. Built in
    # initialise_flow_model; empty for hand-built states (→ √A fallback).
    cell_length    :: Vector{Float64}
    # ── Q-centring partners (WP2c, 2026-10) ────────────────────────────────
    # :legacy (default — partner fluxes added as stored), :oriented (sign of
    # reversed partners flipped; the signs live in edges.collinear_i/j) or
    # :consistent (partners also mapped onto the edge normal with the cell
    # vectors; Phase F then runs every step). See _q_centred_consistent.
    q_centre_mode  :: Symbol
    # ── Reused per-step work arrays (WP4, 2026-10) — see StepWorkspace ────
    ws             :: StepWorkspace
    # ── Free-surface filter (D4, 2026-10) ─────────────────────────────────
    # C_s of the conservative η high-pass filter (surfacewater/eta_filter.jl);
    # 0.0 = off (the default). Set via --eta-filter. Standard flow only.
    eta_filter_cs  :: Float64
    # ── Momentum damping (D6′, 2026-10) ────────────────────────────────────
    # C_m of the divergence-free damping of circulating face discharges
    # (surfacewater/momentum_damping.jl); 0.0 = off (the default). Scale
    # :wave (ν = C_m·√(gh)·ℓ) or :flow (ν = C_m·|u|·ℓ). Set via
    # --momentum-damping / --momentum-damping-scale. Standard flow only.
    mom_damping_cs    :: Float64
    mom_damping_scale :: Symbol
    # ── Shallow-water reference solver (R1, 2026-10) ────────────────────────
    # Geometry and work arrays of `--flow-model swe` (SWEFlow); `nothing` for
    # the local-inertial solvers. See surfacewater/swe_reference.jl.
    swe               :: Union{Nothing,SWEWork}
    # ── Open boundaries (0.3.0) ──────────────────────────────────────────────
    # :normal — ZeroGradient faces extrapolate the bed slope from the inward
    # neighbour at the cell's own depth (normal-depth free outflow); :legacy —
    # the water-surface slope from the most outward neighbour, as before 0.3.0.
    open_boundary     :: Symbol
    # ── Face Manning's n (0.12.0) ──────────────────────────────────────────
    # :harmonic — every flow model takes a face's n as the harmonic mean of
    # its two cells', 2/(1/n_i + 1/n_j) (n_i when they are equal; the CLI
    # default); :legacy — each model's rule before 0.12.0: min(n_i, n_j) in
    # standard flow, (n_i + n_j)/2 in SGS and in SWE's eddy viscosity. Ghost
    # faces take the boundary cell's n either way. Set via --friction-face;
    # see `_face_n_std` / `_face_n_mean` (surfacewater/kernels.jl).
    friction_face     :: Symbol
    # ── SGS momentum (Track M) ────────────────────────────────────
    # Face geometry and scratch of `--sgs-momentum advection`
    # (surfacewater/sgs_momentum.jl, HYDRAULICS §9.8); `nothing` under the
    # default `none` and for the other flow models. No state of its own: the
    # discharges stay in edges.flux_Q.
    sgs_mom           :: Union{Nothing,SGSMomWork}
end

# 0.12.0: `friction_face` was appended as field 44. The 43-argument form
# defaults it to :legacy (the face rules before 0.12.0; the same for uniform n).
FlowState(args::Vararg{Any,43}) = FlowState(args..., :legacy)
# Track M: `sgs_mom` was appended as field 45; the 44-argument form has none.
FlowState(args::Vararg{Any,44}) = FlowState(args..., nothing)

# ---------------------------------------------------------------------------
# Backward-compatible FlowState constructor (cartesian-formulation branch)
# ---------------------------------------------------------------------------
# `max_neighbours` (above) was appended as FlowState's 32nd field. Rather
# than touch every existing FlowState(...) call site (production, and ~8
# test-file fixtures that hand-build an A5-shaped FlowState), this overload
# accepts the original 31-argument list and defaults the new field to
# N_SIDES — i.e. "assume A5" — which is exactly what every one of those
# existing call sites already, implicitly, was. New code (initialise_flow_
# model) calls the full 32-argument constructor directly with the
# mesh-derived value; nothing else needs to change.
function FlowState(cell_ids, water_depth, volume, velocity, vel_u, vel_v,
                    elevation, manning_n, cell_area, cell_lons, cell_lats,
                    adjacency, adj_matrix, edges, sgs_tables,
                    boundary_mask, ghost_edges, ghost_cell_bc, vol_removed,
                    grad_wse, wlsq_weights, q_centre_theta,
                    gradient_correction, gradient_correction_alpha,
                    qvec_u, qvec_v, cell_edge_index, mom_weights,
                    momentum_model, face_flux_method, diamond_table)
    return FlowState(cell_ids, water_depth, volume, velocity, vel_u, vel_v,
                      elevation, manning_n, cell_area, cell_lons, cell_lats,
                      adjacency, adj_matrix, edges, sgs_tables,
                      boundary_mask, ghost_edges, ghost_cell_bc, vol_removed,
                      grad_wse, wlsq_weights, q_centre_theta,
                      gradient_correction, gradient_correction_alpha,
                      qvec_u, qvec_v, cell_edge_index, mom_weights,
                      momentum_model, face_flux_method, diamond_table,
                      N_SIDES)
end

# WP1 (2026-10): `friction_model` was appended as the 33rd field. Same pattern
# as the 31-argument overload above: the 32-argument form (with
# max_neighbours) defaults it to :component, the pre-WP1 behaviour.
function FlowState(cell_ids, water_depth, volume, velocity, vel_u, vel_v,
                    elevation, manning_n, cell_area, cell_lons, cell_lats,
                    adjacency, adj_matrix, edges, sgs_tables,
                    boundary_mask, ghost_edges, ghost_cell_bc, vol_removed,
                    grad_wse, wlsq_weights, q_centre_theta,
                    gradient_correction, gradient_correction_alpha,
                    qvec_u, qvec_v, cell_edge_index, mom_weights,
                    momentum_model, face_flux_method, diamond_table,
                    max_neighbours)
    return FlowState(cell_ids, water_depth, volume, velocity, vel_u, vel_v,
                      elevation, manning_n, cell_area, cell_lons, cell_lats,
                      adjacency, adj_matrix, edges, sgs_tables,
                      boundary_mask, ghost_edges, ghost_cell_bc, vol_removed,
                      grad_wse, wlsq_weights, q_centre_theta,
                      gradient_correction, gradient_correction_alpha,
                      qvec_u, qvec_v, cell_edge_index, mom_weights,
                      momentum_model, face_flux_method, diamond_table,
                      max_neighbours, :component)
end

# WP2 (2026-10): `limiter`, `cfl_mode` and `cell_length` were appended as
# fields 34–36. The 33-argument form defaults them to the pre-WP2 behaviour
# (:legacy, :legacy, no per-cell length).
function FlowState(cell_ids, water_depth, volume, velocity, vel_u, vel_v,
                    elevation, manning_n, cell_area, cell_lons, cell_lats,
                    adjacency, adj_matrix, edges, sgs_tables,
                    boundary_mask, ghost_edges, ghost_cell_bc, vol_removed,
                    grad_wse, wlsq_weights, q_centre_theta,
                    gradient_correction, gradient_correction_alpha,
                    qvec_u, qvec_v, cell_edge_index, mom_weights,
                    momentum_model, face_flux_method, diamond_table,
                    max_neighbours, friction_model)
    return FlowState(cell_ids, water_depth, volume, velocity, vel_u, vel_v,
                      elevation, manning_n, cell_area, cell_lons, cell_lats,
                      adjacency, adj_matrix, edges, sgs_tables,
                      boundary_mask, ghost_edges, ghost_cell_bc, vol_removed,
                      grad_wse, wlsq_weights, q_centre_theta,
                      gradient_correction, gradient_correction_alpha,
                      qvec_u, qvec_v, cell_edge_index, mom_weights,
                      momentum_model, face_flux_method, diamond_table,
                      max_neighbours, friction_model, :legacy, :legacy, Float64[])
end

# WP2c (2026-10): `q_centre_mode` was appended as field 37. The 36-argument
# form defaults it to :legacy (unoriented Q-centring partners).
function FlowState(cell_ids, water_depth, volume, velocity, vel_u, vel_v,
                    elevation, manning_n, cell_area, cell_lons, cell_lats,
                    adjacency, adj_matrix, edges, sgs_tables,
                    boundary_mask, ghost_edges, ghost_cell_bc, vol_removed,
                    grad_wse, wlsq_weights, q_centre_theta,
                    gradient_correction, gradient_correction_alpha,
                    qvec_u, qvec_v, cell_edge_index, mom_weights,
                    momentum_model, face_flux_method, diamond_table,
                    max_neighbours, friction_model, limiter, cfl_mode, cell_length)
    return FlowState(cell_ids, water_depth, volume, velocity, vel_u, vel_v,
                      elevation, manning_n, cell_area, cell_lons, cell_lats,
                      adjacency, adj_matrix, edges, sgs_tables,
                      boundary_mask, ghost_edges, ghost_cell_bc, vol_removed,
                      grad_wse, wlsq_weights, q_centre_theta,
                      gradient_correction, gradient_correction_alpha,
                      qvec_u, qvec_v, cell_edge_index, mom_weights,
                      momentum_model, face_flux_method, diamond_table,
                      max_neighbours, friction_model, limiter, cfl_mode, cell_length,
                      :legacy)
end

# WP4 (2026-10): `ws` (StepWorkspace) was appended as field 38. The 37-argument
# form gives it an empty workspace, sized on the first step.
function FlowState(cell_ids, water_depth, volume, velocity, vel_u, vel_v,
                    elevation, manning_n, cell_area, cell_lons, cell_lats,
                    adjacency, adj_matrix, edges, sgs_tables,
                    boundary_mask, ghost_edges, ghost_cell_bc, vol_removed,
                    grad_wse, wlsq_weights, q_centre_theta,
                    gradient_correction, gradient_correction_alpha,
                    qvec_u, qvec_v, cell_edge_index, mom_weights,
                    momentum_model, face_flux_method, diamond_table,
                    max_neighbours, friction_model, limiter, cfl_mode, cell_length,
                    q_centre_mode)
    return FlowState(cell_ids, water_depth, volume, velocity, vel_u, vel_v,
                      elevation, manning_n, cell_area, cell_lons, cell_lats,
                      adjacency, adj_matrix, edges, sgs_tables,
                      boundary_mask, ghost_edges, ghost_cell_bc, vol_removed,
                      grad_wse, wlsq_weights, q_centre_theta,
                      gradient_correction, gradient_correction_alpha,
                      qvec_u, qvec_v, cell_edge_index, mom_weights,
                      momentum_model, face_flux_method, diamond_table,
                      max_neighbours, friction_model, limiter, cfl_mode, cell_length,
                      q_centre_mode, StepWorkspace())
end

# D4 (2026-10): `eta_filter_cs` was appended as field 39. The 38-argument form
# defaults it to 0.0 (no filter).
function FlowState(cell_ids, water_depth, volume, velocity, vel_u, vel_v,
                    elevation, manning_n, cell_area, cell_lons, cell_lats,
                    adjacency, adj_matrix, edges, sgs_tables,
                    boundary_mask, ghost_edges, ghost_cell_bc, vol_removed,
                    grad_wse, wlsq_weights, q_centre_theta,
                    gradient_correction, gradient_correction_alpha,
                    qvec_u, qvec_v, cell_edge_index, mom_weights,
                    momentum_model, face_flux_method, diamond_table,
                    max_neighbours, friction_model, limiter, cfl_mode, cell_length,
                    q_centre_mode, ws::StepWorkspace)
    return FlowState(cell_ids, water_depth, volume, velocity, vel_u, vel_v,
                      elevation, manning_n, cell_area, cell_lons, cell_lats,
                      adjacency, adj_matrix, edges, sgs_tables,
                      boundary_mask, ghost_edges, ghost_cell_bc, vol_removed,
                      grad_wse, wlsq_weights, q_centre_theta,
                      gradient_correction, gradient_correction_alpha,
                      qvec_u, qvec_v, cell_edge_index, mom_weights,
                      momentum_model, face_flux_method, diamond_table,
                      max_neighbours, friction_model, limiter, cfl_mode, cell_length,
                      q_centre_mode, ws, 0.0)
end

# D6′ (2026-10): `mom_damping_cs` and `mom_damping_scale` were appended as
# fields 40–41. The 39-argument form defaults them to off.
function FlowState(cell_ids, water_depth, volume, velocity, vel_u, vel_v,
                    elevation, manning_n, cell_area, cell_lons, cell_lats,
                    adjacency, adj_matrix, edges, sgs_tables,
                    boundary_mask, ghost_edges, ghost_cell_bc, vol_removed,
                    grad_wse, wlsq_weights, q_centre_theta,
                    gradient_correction, gradient_correction_alpha,
                    qvec_u, qvec_v, cell_edge_index, mom_weights,
                    momentum_model, face_flux_method, diamond_table,
                    max_neighbours, friction_model, limiter, cfl_mode, cell_length,
                    q_centre_mode, ws::StepWorkspace, eta_filter_cs::Float64)
    return FlowState(cell_ids, water_depth, volume, velocity, vel_u, vel_v,
                      elevation, manning_n, cell_area, cell_lons, cell_lats,
                      adjacency, adj_matrix, edges, sgs_tables,
                      boundary_mask, ghost_edges, ghost_cell_bc, vol_removed,
                      grad_wse, wlsq_weights, q_centre_theta,
                      gradient_correction, gradient_correction_alpha,
                      qvec_u, qvec_v, cell_edge_index, mom_weights,
                      momentum_model, face_flux_method, diamond_table,
                      max_neighbours, friction_model, limiter, cfl_mode, cell_length,
                      q_centre_mode, ws, eta_filter_cs, 0.0, :wave)
end

# 0.3.0: `open_boundary` was appended as field 43. The 42-argument form
# defaults it to :legacy (the behaviour before 0.3.0).
function FlowState(cell_ids, water_depth, volume, velocity, vel_u, vel_v,
                    elevation, manning_n, cell_area, cell_lons, cell_lats,
                    adjacency, adj_matrix, edges, sgs_tables,
                    boundary_mask, ghost_edges, ghost_cell_bc, vol_removed,
                    grad_wse, wlsq_weights, q_centre_theta,
                    gradient_correction, gradient_correction_alpha,
                    qvec_u, qvec_v, cell_edge_index, mom_weights,
                    momentum_model, face_flux_method, diamond_table,
                    max_neighbours, friction_model, limiter, cfl_mode, cell_length,
                    q_centre_mode, ws::StepWorkspace, eta_filter_cs::Float64,
                    mom_damping_cs::Float64, mom_damping_scale::Symbol, swe)
    return FlowState(cell_ids, water_depth, volume, velocity, vel_u, vel_v,
                      elevation, manning_n, cell_area, cell_lons, cell_lats,
                      adjacency, adj_matrix, edges, sgs_tables,
                      boundary_mask, ghost_edges, ghost_cell_bc, vol_removed,
                      grad_wse, wlsq_weights, q_centre_theta,
                      gradient_correction, gradient_correction_alpha,
                      qvec_u, qvec_v, cell_edge_index, mom_weights,
                      momentum_model, face_flux_method, diamond_table,
                      max_neighbours, friction_model, limiter, cfl_mode, cell_length,
                      q_centre_mode, ws, eta_filter_cs, mom_damping_cs, mom_damping_scale,
                      swe, :legacy)
end

# R1 (2026-10): `swe` was appended as field 42. The 41-argument form defaults
# it to `nothing` (a local-inertial state).
function FlowState(cell_ids, water_depth, volume, velocity, vel_u, vel_v,
                    elevation, manning_n, cell_area, cell_lons, cell_lats,
                    adjacency, adj_matrix, edges, sgs_tables,
                    boundary_mask, ghost_edges, ghost_cell_bc, vol_removed,
                    grad_wse, wlsq_weights, q_centre_theta,
                    gradient_correction, gradient_correction_alpha,
                    qvec_u, qvec_v, cell_edge_index, mom_weights,
                    momentum_model, face_flux_method, diamond_table,
                    max_neighbours, friction_model, limiter, cfl_mode, cell_length,
                    q_centre_mode, ws::StepWorkspace, eta_filter_cs::Float64,
                    mom_damping_cs::Float64, mom_damping_scale::Symbol)
    return FlowState(cell_ids, water_depth, volume, velocity, vel_u, vel_v,
                      elevation, manning_n, cell_area, cell_lons, cell_lats,
                      adjacency, adj_matrix, edges, sgs_tables,
                      boundary_mask, ghost_edges, ghost_cell_bc, vol_removed,
                      grad_wse, wlsq_weights, q_centre_theta,
                      gradient_correction, gradient_correction_alpha,
                      qvec_u, qvec_v, cell_edge_index, mom_weights,
                      momentum_model, face_flux_method, diamond_table,
                      max_neighbours, friction_model, limiter, cfl_mode, cell_length,
                      q_centre_mode, ws, eta_filter_cs, mom_damping_cs, mom_damping_scale,
                      nothing)
end

"""
    _workspace!(state) → StepWorkspace

Size `state.ws` for the current cell/edge counts (no-op after the first call
on a given mesh). The SGS slots are rebuilt whenever the edge count changes.
"""
function _workspace!(state::FlowState)::StepWorkspace
    ws = state.ws
    n  = length(state.cell_ids); ne = state.edges.n_edges
    if length(ws.dV) != n
        resize!(ws.dV, n); resize!(ws.wse, n); resize!(ws.out, n)
        resize!(ws.wcx, n); resize!(ws.wcy, n); resize!(ws.wfrac, n)
        fill!(ws.wcx, 0.0); fill!(ws.wcy, 0.0); fill!(ws.wfrac, 1.0)
    end
    if length(ws.edge_vol) != ne
        resize!(ws.edge_vol, ne); resize!(ws.flux_prev, ne)
        resize!(ws.face_A, ne); fill!(ws.face_A, 0.0)
        empty!(ws.slot_i); empty!(ws.slot_j)
        ws.ready = false                     # active set must start from a full pass
    end
    return ws
end

"""
    _cell_csr!(state, ws) → (cptr, cedge)

Build (once per mesh) the cell → edge CSR in `ws`, edges in increasing index.
"""
function _cell_csr!(state::FlowState, ws::StepWorkspace)
    n = length(state.cell_ids); E = state.edges; ne = E.n_edges
    if length(ws.cptr) != n + 1 || length(ws.cedge) != 2ne
        cnt = zeros(Int, n)
        @inbounds for e in 1:ne
            cnt[E.cell_i[e]] += 1; cnt[E.cell_j[e]] += 1
        end
        cptr = Vector{Int}(undef, n + 1); cptr[1] = 1
        for i in 1:n; cptr[i + 1] = cptr[i] + cnt[i]; end
        cedge = Vector{Int}(undef, 2ne); fill!(cnt, 0)
        @inbounds for e in 1:ne                  # increasing e → sorted per cell
            for c in (E.cell_i[e], E.cell_j[e])
                cedge[cptr[c] + cnt[c]] = e; cnt[c] += 1
            end
        end
        ws.cptr = cptr; ws.cedge = cedge
    end
    return ws.cptr, ws.cedge
end

"""
    _positivity_scale_gather!(edge_vol, q_store, volume, edges, ws)

Threaded form of `_positivity_scale!` (WP4 stage 2): each donor's outflow total
is gathered over its edges in increasing edge order (the serial loop's order),
then every edge is scaled independently. Bit-identical to `_positivity_scale!`.
"""
function _positivity_scale_gather!(edge_vol::Vector{Float64}, q_store::Vector{Float64},
                                   volume::Vector{Float64}, edges::EdgeList,
                                   state::FlowState, ws::StepWorkspace)
    cptr, cedge = _cell_csr!(state, ws)
    # WP5: the kernel bodies are shared with the device path (std_device.jl)
    a = (cptr = cptr, cedge = cedge, edge_vol = edge_vol, flux = q_store, volume = volume,
         ci = edges.cell_i, cj = edges.cell_j, out = ws.out,
         stats = LIMITER_STATS[], lflag = _lf_flag())
    foreach_index!(CPUThreads(), length(volume), _pos_out_k!, a)
    foreach_index!(CPUThreads(), length(edge_vol), _pos_scale_k!, a)
    return edge_vol
end

"""
    _gather_apply!(state, edge_vol, ws, sgs::Bool)

Phases B + C fused (WP4 stage 2): each cell gathers its net volume change over
its edges (cell_i gains `ev`, cell_j loses it — the serial scatter's
operations, in its order) and updates its own volume and depth. Threaded,
per-cell writes only. The per-edge donor cap is applied in Phase A.
"""
function _gather_apply!(state::FlowState, edge_vol::Vector{Float64},
                        ws::StepWorkspace, sgs::Bool)
    cptr, cedge = _cell_csr!(state, ws)
    ci = state.edges.cell_i
    # WP5: bodies shared with the device path (std_device.jl, sgs_device.jl)
    a = (cptr = cptr, cedge = cedge, edge_vol = edge_vol, ci = ci, cell_area = state.cell_area,
         volume = state.volume, water_depth = state.water_depth, tables = state.sgs_tables)
    foreach_index!(CPUThreads(), length(state.cell_ids), sgs ? _gather_sgs_k! : _gather_std_k!, a)
    return nothing
end

# Above this fraction of cells holding water, a full pass is cheaper than the
# active-edge bookkeeping (WP4 stage 3). A Ref so tests can force list mode.
const ACTIVE_MAX_FRACTION = Ref(0.5)

"""
    _active_edges!(state, ws, sgs) → Bool

WP4 stage 3: decide which edges Phase A must visit this step. Returns `true`
for list mode (`ws.act[1:ws.n_act]`), `false` for a full pass.

An edge may be skipped only if visiting it would leave its state unchanged:
both cells hold exactly zero volume (so the kernels write zero flux and zero
edge volume — standard: wse = bed and max bed − sill ≤ HFLOW_THRESHOLD; SGS:
the both-dry exit) **and** it already holds zero (it was not visited-and-wet
last step). The list is therefore

    act = prev ∪ cur,   cur = edges of cells with volume ≠ 0  ∪  dry_live,

and `prev = cur` for the next step: an edge that has just dried is visited
once more, and the kernel itself zeroes its flux and edge volume, exactly as
the full pass would. No edge that can move water is ever skipped, and the
volume update still gathers every edge, so mass balance is exactly that of
the full pass. `dry_live` (standard flow) are edges whose dry depth
max(bed) − sill exceeds the threshold — empty on meshes built normally, where
the sill is max(bed). A full pass runs on the first step, whenever the
elevations, sills or areas change, and while more than ACTIVE_MAX_FRACTION of
the cells hold water; the step after a full pass re-seeds `prev`.
"""
function _active_edges!(state::FlowState, ws::StepWorkspace, sgs::Bool)::Bool
    E = state.edges; ne = E.n_edges; n = length(state.cell_ids)
    cptr, cedge = _cell_csr!(state, ws)
    key = sum(state.elevation) + sum(view(E.sill, 1:ne)) + sum(state.cell_area)
    if !ws.ready || !isequal(key, ws.geo_key)
        ws.geo_key = key; ws.ready = true; ws.prev_all = true; ws.n_act = 0
        empty!(ws.dry_live)
        if !sgs
            @inbounds for e in 1:ne
                ci = E.cell_i[e]; cj = E.cell_j[e]
                # NaN compares false → treated as live (always visited)
                (max(state.elevation[ci], state.elevation[cj]) - E.sill[e] <= HFLOW_THRESHOLD) ||
                    push!(ws.dry_live, e)
            end
        end
        length(ws.stamp) == ne || (ws.stamp = zeros(UInt32, ne); ws.gen = UInt32(0))
    end
    nw = count(v -> v != 0.0, state.volume)          # NaN counts as wet
    if nw > ACTIVE_MAX_FRACTION[] * n
        ws.prev_all = true; ws.n_act = 0
        return false
    end
    # new generation (reset the stamps on wrap-around)
    if ws.gen == typemax(UInt32)
        fill!(ws.stamp, UInt32(0)); fill!(ws.vstamp, UInt32(0)); ws.gen = UInt32(0)
    end
    ws.gen += UInt32(1); g = ws.gen
    act = ws.act; resize!(act, max(length(act), ne)); k = 0
    stamp = ws.stamp
    # cur = dry_live ∪ edges of wet cells; it becomes prev for the next step
    @inbounds for e in ws.dry_live
        stamp[e] == g && continue
        stamp[e] = g; k += 1; act[k] = e
    end
    @inbounds for i in 1:n
        state.volume[i] != 0.0 || continue
        for kk in cptr[i]:cptr[i + 1] - 1
            e = cedge[kk]
            stamp[e] == g && continue
            stamp[e] = g; k += 1; act[k] = e
        end
    end
    n_cur = k
    if ws.prev_all
        # this step is a full pass (every edge consistent afterwards); seed prev
        resize!(ws.prev, n_cur); copyto!(ws.prev, 1, act, 1, n_cur)
        ws.prev_all = false; ws.n_act = 0
        return false
    end
    @inbounds for e in ws.prev                        # ∪ prev (just-dried edges)
        stamp[e] == g && continue
        stamp[e] = g; k += 1; act[k] = e
    end
    resize!(ws.prev, n_cur); copyto!(ws.prev, 1, act, 1, n_cur)
    ws.n_act = k
    return true
end

"""
    _active_vertices!(ws, dtab) → number of vertices

Diamond vertices used by the active edges (list mode), into `ws.vact`.
"""
function _active_vertices!(ws::StepWorkspace, dtab::DiamondFluxTable)::Int
    nv = length(dtab.vertices)
    length(ws.vstamp) == nv || (ws.vstamp = zeros(UInt32, nv))
    g = ws.gen; vs = ws.vstamp; va = ws.vact
    resize!(va, max(length(va), 2 * ws.n_act)); k = 0
    @inbounds for j in 1:ws.n_act
        e = ws.act[j]
        dtab.valid[e] || continue
        for v in (dtab.va_idx[e], dtab.vb_idx[e])
            vs[v] == g && continue
            vs[v] = g; k += 1; va[k] = v
        end
    end
    return k
end

# SGS edge slots: which entry of each cell's neighbour list the edge is
# (`_adjacency_slot`, previously searched twice per edge per step).
function _edge_slots!(state::FlowState, ws::StepWorkspace)
    ne = state.edges.n_edges
    length(ws.slot_i) == ne && return ws
    resize!(ws.slot_i, ne); resize!(ws.slot_j, ne)
    max_nb = state.max_neighbours
    @inbounds for e in 1:ne
        ci = state.edges.cell_i[e]; cj = state.edges.cell_j[e]
        ws.slot_i[e] = _adjacency_slot(state.adj_matrix, ci, cj, max_nb)
        ws.slot_j[e] = _adjacency_slot(state.adj_matrix, cj, ci, max_nb)
    end
    # centre-to-centre vector of each face, i → j (m, local east/north): the
    # frame of the wetted-area centroids (_sgs_path)
    resize!(ws.e_dx, ne); resize!(ws.e_dy, ne)
    d2m = A5Grid._EARTH_R * π / 180.0
    @inbounds for e in 1:ne
        ci = state.edges.cell_i[e]; cj = state.edges.cell_j[e]
        latm = 0.5 * (state.cell_lats[ci] + state.cell_lats[cj])
        ws.e_dx[e] = (state.cell_lons[cj] - state.cell_lons[ci]) * d2m * cosd(latm)
        ws.e_dy[e] = (state.cell_lats[cj] - state.cell_lats[ci]) * d2m
    end
    return ws
end

"""
    _donor_edge_divisor(state) -> Float64

Mesh-aware replacement for the A5-specific `DONOR_EDGE_DIVISOR` constant:
`2 * state.max_neighbours`. Same ×2 safety-margin reasoning as the constant's
declaration comment (even if every one of a cell's edges fires
simultaneously, total outflow is capped at 50% of the donor's volume), just
evaluated against this mesh's own neighbour ceiling instead of an assumed 5.
"""
@inline _donor_edge_divisor(state::FlowState) = 2.0 * state.max_neighbours

# ---------------------------------------------------------------------------
# HDF5 output
# ---------------------------------------------------------------------------

"""
    SimOutput

Manages HDF5 file output for dynamic simulation state.

Structure of the HDF5 file
--------------------------
/mesh/
    cell_ids          String dataset  (n_cells,)
    elevations        Float64 dataset (n_cells,)
    center_lons       Float64 dataset (n_cells,)
    center_lats       Float64 dataset (n_cells,)

/frames/
    /0001/
        t             scalar Float64 — simulation time in seconds
        water_depth   Float64 dataset (n_cells,) — depth above cell z_min (m)
        volume        Float64 dataset (n_cells,) — stored volume (m³)
        saturation    Float64 dataset (n_cells,) — fractional wetted area [0-1]
        velocity      Float64 dataset (n_cells,) — scalar velocity (m/s)
        vel_u         Float64 dataset (n_cells,) — eastward velocity component (m/s)
        vel_v         Float64 dataset (n_cells,) — northward velocity component (m/s)
    /0002/ ...

Rationale for HDF5
------------------
Dynamic outputs are stored separately from the mesh parquet because:
  - Frame counts can reach thousands; parquet is not optimised for this pattern
  - HDF5 supports chunked / compressed storage for large arrays
  - Post-processing tools (Python xarray, Julia HDF5.jl, QGIS) read HDF5 natively
  - The mesh can be reloaded from parquet independently of any output file

Chunking and deflate (gzip level 4) compression are applied to all
per-cell datasets. chunk_size = min(n_cells, 4096).
"""
# `/inputs/applied` (boundaryinputs/inputs_record.jl): what the run applies,
# summed from step to step and written as a row with each output frame — the
# volumes since the last frame, the totals up to it and the values of the
# state there. Carried state (in the snapshot: `_ledger_raw`), except the
# set-up fields at the end (`src`, `rainfall_rate`, `rainfall`, `offset`,
# `rain_area`), which run_simulation! sets.
mutable struct _InputLedger
    keys          :: Vector{String}    # the sources, as `_source_keys` names them
    rain          :: Float64           # applied since the last frame (m³): rainfall
    sources       :: Vector{Float64}   # … per source
    other         :: Float64           # … by sources a branch replaced (`_ledger_setup!`)
    cum_rain      :: Float64           # applied up to the last frame (m³), since t = 0
    cum_sources   :: Vector{Float64}
    cum_other     :: Float64
    t_last        :: Float64           # the last frame's time (the row's start)
    removed_last  :: Float64           # state.vol_removed at it
    domain_last   :: Float64           # the water in the domain at it
    clamp_last    :: Float64           # SWE: Σ clamp_vol at it
    input_last    :: Float64           # the exact input up to it (vol_added)
    # set-up (not carried): what the exact input is computed from
    src           :: Vector{AbstractSource}
    rainfall_rate :: Float64
    rainfall      :: Any
    offset        :: Float64
    rain_area     :: Vector{Float64}   # the areas rain falls on (`rain_cell_area`)
end

mutable struct SimOutput
    path             :: String
    output_interval  :: Float64    # seconds of sim time between writes
    last_write_t     :: Float64    # sim time of last write
    frame_count      :: Int
    enabled          :: Bool
    # WP4 stage 2: cell permutation of the simulation (`--cell-order spatial`):
    # internal cell k is file cell perm[k]. Empty = identity. Per-cell frame
    # datasets are written back in file order; see _write_frame!.
    perm             :: Vector{Int}
    # 0.4.0: true once an edge variable (flux_Q) has been written; it is then
    # written at every later frame.
    edge_series      :: Bool
    # 0.8.13: statistics over the run, gathered while it runs (/statistics)
    stats_interval   :: Float64    # NaN: at the output frames; 0: every step; S: every S s
    flood_depth      :: Float64    # their flooded threshold (m)
    stats            :: Any        # HZ.StatsAccumulator, from the first state on
    last_stats_t     :: Float64    # sim time of the last state added
    # /inputs/applied: the volumes applied since the last frame (run_simulation!)
    ledger           :: Union{Nothing,_InputLedger}
end

SimOutput(; path="", interval=60.0, enabled=false, perm=Int[], stats_interval=NaN, flood_depth=0.1) =
    SimOutput(path, interval, -Inf, 0, enabled, perm, false, Float64(stats_interval), Float64(flood_depth),
              nothing, -Inf, nothing)
SimOutput(path, interval, last_t, count, enabled, perm = Int[]) =
    SimOutput(path, interval, last_t, count, enabled, perm, false, NaN, 0.1, nothing, -Inf, nothing)

# Per-cell array in file order (identity when output.perm is empty).
function _to_file_order(output::SimOutput, x::AbstractVector)
    isempty(output.perm) && return x
    y = similar(x); y[output.perm] = x
    return y
end

"""
    TimingLog

Lightweight wall-clock timer for high-level pipeline phases.
All fields are elapsed seconds (Float64). Zero allocation per recording —
just two `time()` calls bracketing existing code. No per-step overhead.

Phases recorded:
  total        End-to-end from run_flood_model entry to return.
  mesh         Mesh generation or parquet load.
  dem_sample   DEM ingestion and cell elevation assignment.
  sgs_tables   Hypsometric curve pre-processing (build_sgs_tables!).
  flow_init    initialise_flow_model (EdgeList, ghost edges, Q-centred lookup).
  source_setup Inflow point resolution, BCI/BDY parsing, BC file loading.
  simulation   Entire run_simulation! wall time (coarse — not per-step).
  hdf5_output  Cumulative time in _write_frame! across all output intervals.
  visualiser   Post-simulation visualiser keep-alive loop (not simulation time).
"""
mutable struct TimingLog
    total        :: Float64
    mesh         :: Float64
    dem_sample   :: Float64
    sgs_tables   :: Float64
    flow_init    :: Float64
    source_setup :: Float64
    simulation   :: Float64
    hdf5_output  :: Float64
    visualiser   :: Float64
    n_steps      :: Int        # simulation step count (filled by run_simulation!)
    # Mass balance fields (filled by run_simulation! on completion)
    vol_added    :: Float64    # cumulative volume injected (m³), vol_initial not included
    vol_removed  :: Float64    # cumulative outflow through ghost edges (m³)
    vol_domain   :: Float64    # volume remaining in domain at end (m³)
    mb_err       :: Float64    # vol_initial + vol_added - vol_domain - vol_removed (m³)
    vol_applied  :: Float64    # volume the time stepping actually added (Σ source·dt, m³).
                               # vol_added is the exact time integral of the inputs, so
                               # vol_applied - vol_added is the sources' time-integration error
    first_steps  :: Float64    # wall time of device set-up and the first 5 steps (s): the
                               # compilation of the step, on a GPU of its kernels (0.6.0)
    vol_initial  :: Float64    # water in the domain at t = 0 (m³; --start-depth, else 0)
end
TimingLog() = TimingLog(0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
                        0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0)

function _fmt_elapsed(s::Float64)::String
    s < 0.0005 && return "< 1 ms"
    s < 1.0    && return "$(round(Int, s * 1000)) ms"
    s < 60.0   && return "$(round(s, digits=2)) s"
    m = floor(Int, s / 60);  r = s - 60.0 * m
    m < 60     && return "$(m)m $(round(Int, r))s"
    h = floor(Int, m / 60);  m2 = m - 60h
    return "$(h)h $(m2)m $(round(Int, r))s"
end

"""
    _print_timing_summary(tl, n_cells, sim_duration)

Print a formatted timing summary table at Info level on model completion.
"""
function _print_timing_summary(tl      :: TimingLog,
                                n_cells :: Int,
                                sim_dur :: Float64)
    phases = [
        ("Mesh load / generate",  tl.mesh),
        ("DEM sampling",          tl.dem_sample),
        ("SGS table build",       tl.sgs_tables),
        ("Flow model init",       tl.flow_init),
        ("Source / BC setup",     tl.source_setup),
        ("Simulation",            tl.simulation),
        ("HDF5 output (cumul.)",  tl.hdf5_output),
        ("Visualiser keepalive",  tl.visualiser),
        ("Total wall time",       tl.total),
    ]

    w   = 26
    sep = "─" ^ (w + 32)

    # Use println directly so the table is never interleaved with logger prefixes
    # and is always printed even if the logger level is above Info.
    println()
    println("FloodA5 — Run Summary")
    println(sep)
    println(rpad("Phase", w) * "  " * lpad("Wall time", 12) * "  " * lpad("% total", 8))
    println(sep)
    for (label, elapsed) in phases
        pct_str = tl.total > 0.0 ?
                  lpad(string(round(100.0 * elapsed / tl.total, digits=1)) * "%", 8) :
                  lpad("—", 8)
        label == "Total wall time" && println(sep)
        println(rpad(label, w) * "  " * lpad(_fmt_elapsed(elapsed), 12) * "  " * pct_str)
    end
    println(sep)

    if tl.simulation > 0.0 && tl.n_steps > 0
        println("  Cells          : $(n_cells)")
        println("  Steps          : $(tl.n_steps)  " *
                "($(round(tl.n_steps / tl.simulation, digits=1)) steps/wall-s)")
        ratio = round((sim_dur / 3600.0) / (tl.simulation / 3600.0), digits=2)
        println("  Sim speed      : $(ratio) sim-hrs/wall-hr  " *
                "($(round(sim_dur/3600.0, digits=2)) sim-hrs in " *
                "$(_fmt_elapsed(tl.simulation)))")
        println(sep)
    end

    # Mass balance section
    if tl.vol_added > 0.0 || tl.vol_domain > 0.0 || tl.vol_initial > 0.0
        println("Mass Balance")
        println(sep)
        abs_err = abs(tl.mb_err)
        v_in    = tl.vol_added + tl.vol_initial
        pct_err = v_in > 0.0 ? abs(tl.mb_err) / v_in * 100.0 : 0.0
        rows = [("Volume added", tl.vol_added), ("Volume removed", tl.vol_removed),
                ("Volume in domain", tl.vol_domain), ("Mass balance error", abs_err)]
        tl.vol_initial > 0.0 && pushfirst!(rows, ("Initial volume", tl.vol_initial))
        # 0.23.0: one column for the values, as wide as the widest ("287.98 × 10³ m³" is
        # 15 characters: in a 12-character column the rows did not line up)
        vw = maximum(r -> textwidth(_si_fmt(r[2], "m³")), rows; init = 12)
        for (label, v) in rows
            line = _mb_row(w, label, v, "m³"; vw)
            label == "Mass balance error" &&
                (line *= "  " * lpad("(" * string(round(pct_err, sigdigits=3)) * "%)", 8))
            println(line)
        end
        println(sep)
    end
    println()
end

"One row of the mass-balance table: the label (width `w`) and the value right-aligned in `vw` columns."
_mb_row(w::Int, label::String, val::Float64, unit::String; vw::Int = 12) =
    rpad(label, w) * "  " * lpad(_si_fmt(val, unit), vw)

"""Format a value for the mass-balance table: as is below 10³, else as
`x × 10³` / `10⁶` / `10⁹` of the unit. (An SI prefix on a cubed unit would read
as a cubic kilometre: "4.0 km³" for 4000 m³, as it printed before.)"""
function _si_fmt(v::Float64, unit::String)::String
    v < 0      && return "-" * _si_fmt(-v, unit)
    v < 1e3    && return "$(round(v, digits=2)) $unit"
    v < 1e6    && return "$(round(v/1e3, digits=2)) × 10³ $unit"
    v < 1e9    && return "$(round(v/1e6, digits=2)) × 10⁶ $unit"
    return              "$(round(v/1e9, digits=2)) × 10⁹ $unit"
end

"A format-2 output file with no frames yet (just created by `_write_mesh_metadata!`)."
_fresh_output(path::AbstractString) = isfile(path) &&
    (try FO.format_version(path) >= 2 && FO.n_frames(path) == 0 catch; false end)

"""
    _write_mesh_metadata!(output, mesh; state, run, inputs, mesh_source)

Create the HDF5 output file (format 2, `io/FloodA5Output.jl`) with its
static parts: run record, mesh (cells, polygons, neighbours, areas, and the
mesh file itself) and an empty `/results` group. `mesh` (an `A5Mesh` or a
`MeshData`: the same file) is in the mesh file's cell order; `state`
(optional) is in the simulation's order and supplies cell areas and neighbour
lists. Called once, before the first frame.
"""
function _write_mesh_metadata!(output::SimOutput, mesh::AnyMesh;
                               state = nothing,
                               run::AbstractDict = Dict{String,Any}(),
                               inputs = NamedTuple[],
                               mesh_source = nothing)
    output.enabled || return
    n = length(mesh.cells)
    perm = output.perm
    cell_area = nothing
    manning_n = nothing
    nbrs = nothing
    if state !== nothing
        cell_area = _to_file_order(output, state.cell_area)
        manning_n = _to_file_order(output, state.manning_n)
        A = state.adj_matrix
        nbrs = zeros(Int, size(A, 1), n)
        for k in 1:n
            fk = isempty(perm) ? k : perm[k]
            for s in axes(A, 1)
                j = A[s, k]
                j == 0 && continue
                nbrs[s, fk] = isempty(perm) ? j : perm[j]
            end
        end
    end
    cells = (ids         = [c.id         for c in mesh.cells],
             center_lons = [c.center_lon for c in mesh.cells],
             center_lats = [c.center_lat for c in mesh.cells],
             elevations  = get(mesh.static_vars, "elevation", zeros(n)),   # no DEM: the model runs at z = 0
             static_vars = mesh.static_vars,
             # WP-M1: which ID scheme cell_ids use ("a5-v0", "a5-v1", "cartesian")
             id_scheme   = mesh.id_scheme,
             # 0.8.1: the mesh file's other metadata (DGGS family, level, …)
             mesh_meta   = mesh.meta,
             cell_area   = cell_area,
             manning_n   = manning_n,     # 0.12.0: the n each cell uses
             # the polygons: a MeshData's flat arrays as they are (stage E)
             polygons    = mesh isa MeshData ? nothing : [c.boundary for c in mesh.cells],
             polygon_offsets = mesh isa MeshData ? mesh.ring_start : nothing,
             polygon_lon = mesh isa MeshData ? mesh.coords[1, :] : nothing,
             polygon_lat = mesh isa MeshData ? mesh.coords[2, :] : nothing,
             neighbours  = nbrs)
    FO.create_output(output.path; flooda5_version = FLOODA5_VERSION, cells = cells,
                     run = run, inputs = inputs, mesh_source = mesh_source)
    @info "HDF5 output file created: $(output.path)"
end

"""
    _write_frame!(output, state, t)

Append a simulation snapshot to the HDF5 file: one more column of each
`/results/<var>` dataset (format 2; `io/FloodA5Output.jl`), in the mesh
file's cell order.

Variables per frame:
  t            — simulation time (s)
  water_depth  — depth above cell minimum (m), diagnostic
  volume       — stored volume per cell (m³), primary state variable
  saturation   — fractional wetted area [0–1] (SGS only; 1.0 where wet otherwise)
  velocity     — scalar velocity magnitude (m/s)
  vel_u        — eastward velocity component (m/s)
  vel_v        — northward velocity component (m/s)
"""
function _write_frame!(output::SimOutput, state::FlowState, t::Float64; stats::Bool = true)
    output.enabled || return
    output.frame_count += 1
    # (the frame's state; once per time. `stats = false`: the frame of the state
    # the divergence guard stopped at, kept out of them — `_guard_stop!`)
    stats && _stats_update!(output, state, t)
    sat = saturation_fraction(state)
    vars = ("water_depth" => _to_file_order(output, state.water_depth),
            "volume"      => _to_file_order(output, state.volume),
            "saturation"  => _to_file_order(output, sat),
            "velocity"    => _to_file_order(output, state.velocity),
            "vel_u"       => _to_file_order(output, state.vel_u),
            "vel_v"       => _to_file_order(output, state.vel_v))
    # flux_Q (m³/s, per edge; SGS R-A only): from its first non-zero frame on.
    # Edges follow the simulation's cell order, so each edge's two cells are
    # recorded (once) as file-order indices to keep flux_Q interpretable.
    ne = state.edges.n_edges
    output.edge_series |= ne > 0 && any(!=(0.0), view(state.edges.flux_Q, 1:ne))
    # /inputs/applied: what the run applied since the last frame (boundaryinputs/inputs_record.jl)
    row = output.ledger === nothing ? nothing : _ledger_row!(output.ledger, state, t)
    if output.edge_series
        ci = state.edges.cell_i[1:ne]; cj = state.edges.cell_j[1:ne]
        if !isempty(output.perm)
            ci = output.perm[ci]; cj = output.perm[cj]
        end
        FO.append_frame!(output.path, t, vars;
                         edge_vars  = ("flux_Q" => state.edges.flux_Q[1:ne],),
                         edge_cells = hcat(ci, cj), inputs_row = row)
    else
        FO.append_frame!(output.path, t, vars; inputs_row = row)
    end
    _write_statistics!(output)
    output.last_write_t = t
end

"""
    _stats_update!(output, state, t)

Add the state at time `t` to the statistics over the run (0.8.13;
`HZ.StatsAccumulator`): depth and cell speed in the file's cell order, as
Float32 — the values a viewer reads from the frames, so at the default
cadence (the output frames) the statistics equal those derived from the
frames bit for bit. The hazard rating and degree are left out (they depend
on the viewer's hazard parameters). Once per time `t`.
"""
function _stats_update!(output::SimOutput, state::FlowState, t::Float64)
    output.enabled || return
    t <= output.last_stats_t && return
    a = output.stats
    if a === nothing
        a = output.stats = HZ.StatsAccumulator(length(state.water_depth),
                                               HZ.HazardParams(flood_depth = output.flood_depth); hazards = false)
    end
    HZ.accumulate_frame!(a, t, Float32.(_to_file_order(output, state.water_depth)),
                         Float32.(_to_file_order(output, state.velocity)))
    output.last_stats_t = t
    return
end

"""
Whether the statistics take the state of this step (`--stats-interval`; the
output frames always do): at the multiples of the interval, as the frames
(`_interval_due`); 0 is every step.
"""
_stats_due(output::SimOutput, t::Float64) =
    output.enabled && !isnan(output.stats_interval) &&
    _interval_due(t, output.last_stats_t, output.stats_interval)

"Write the statistics so far to the output (`/statistics`, FO.write_statistics!)."
function _write_statistics!(output::SimOutput)
    a = output.stats
    (output.enabled && a !== nothing) || return
    attrs = Dict{String,Any}(
        "cadence" => isnan(output.stats_interval) ? "output" : output.stats_interval == 0 ? "step" : "interval",
        "interval_s" => isnan(output.stats_interval) ? output.output_interval : output.stats_interval,
        "flood_depth" => output.flood_depth, "n_states" => a.nf, "t_last" => a.t2,
        "flooda5_version" => FLOODA5_VERSION)
    FO.write_statistics!(output.path, HZ.accumulated_statistics(a), attrs)
end

"""
    _should_write_frame(output, t) → Bool

Whether the step that ended at `t` gets an output frame: the first step
after each multiple of `output_interval` (`_interval_due`), and the first
step of a run.
"""
function _should_write_frame(output::SimOutput, t::Float64)::Bool
    output.enabled || return false
    return _interval_due(t, output.last_write_t, output.output_interval)
end

"""
    _interval_due(t, last, interval) → Bool

Whether something scheduled every `interval` seconds of simulation time is
due at the end of a step at `t`, the last one having been at `last`: when `t`
has reached a multiple of `interval` that `last` had not. The schedule is the
multiples k·`interval` themselves; a step ends a little after one (Δt is not
cut to meet them), and that lateness is not handed on to the next.

Until 0.26.0 the test was `t − last ≥ interval`, which counts each interval
from the late time of the one before, so the lateness added up: with steps of
7 s and `--output-interval 60` the frames came every 63 s — 1372 in a day
instead of 1440, the last 68 min behind the multiple of 60 s it stood for.

`last` = −Inf (nothing yet): due, so a run's first step is a frame. An
`interval` of 0 is every step, Inf never; a time within 10⁻⁹ of an interval
below a multiple counts as on it (the round-off of summed steps: ten steps
of 0.1 s end at 0.9999999999999999 s).
"""
function _interval_due(t::Float64, last::Float64, interval::Float64)
    last == -Inf && return true
    (interval > 0.0 && isfinite(interval)) || return (t - last) >= interval
    return _interval_index(t, interval) > _interval_index(last, interval)
end
_interval_index(t::Float64, interval::Float64) = floor(t / interval + 1e-9)

# ---------------------------------------------------------------------------
# Flow model helpers
# ---------------------------------------------------------------------------

"""Haversine-based angular distance in degrees — fast scalar approximation."""
function _haversine_deg(lon1, lat1, lon2, lat2)
    dlat = lat2 - lat1
    dlon = lon2 - lon1
    return sqrt(dlat^2 + (dlon * cosd((lat1 + lat2) / 2))^2)
end

"""
    _build_adjacency_shared_vertices(mesh) → Dict{String,Vector{String}}

Build exact edge-sharing adjacency from cell boundary vertices.
Two cells are edge-sharing neighbours iff their boundaries share exactly
2 vertices (the endpoints of the shared edge).

This bypasses pya5's grid_disk, which returns compact/mixed-resolution
results that cause some cells to report fewer than 5 neighbours.
Vertex coordinates are rounded to 7 decimal places (~1 cm) to handle
floating-point differences between pya5's boundary representations for
adjacent cells.
"""
function _build_adjacency_shared_vertices(mesh::A5Mesh)::Dict{String,Vector{String}}
    PREC = 1e7   # multiply then round to get 7 decimal places

    norm = _norm_cell_id
    ids  = [norm(c.id) for c in mesh.cells]
    n    = length(ids)

    # Build vertex → cell-index index
    vertex_to_cells = Dict{Tuple{Int64,Int64}, Vector{Int}}()
    for i in 1:n
        bnd = mesh.cells[i].boundary
        # Exclude closing vertex (duplicate of first) if present
        verts = (length(bnd) > 1 && bnd[1] ≈ bnd[end]) ? bnd[1:end-1] : bnd
        for v in verts
            key = (round(Int64, v[1] * PREC), round(Int64, v[2] * PREC))
            push!(get!(vertex_to_cells, key, Int[]), i)
        end
    end

    # For each cell count shared vertices with every other cell
    adj = Dict{String,Vector{String}}(id => String[] for id in ids)
    for i in 1:n
        bnd = mesh.cells[i].boundary
        verts = (length(bnd) > 1 && bnd[1] ≈ bnd[end]) ? bnd[1:end-1] : bnd
        shared = Dict{Int,Int}()
        for v in verts
            key = (round(Int64, v[1] * PREC), round(Int64, v[2] * PREC))
            for j in get(vertex_to_cells, key, Int[])
                j == i && continue
                shared[j] = get(shared, j, 0) + 1
            end
        end
        adj[ids[i]] = [ids[j] for (j, cnt) in shared if cnt == 2]
    end

    n_edges = sum(length(v) for v in values(adj)) ÷ 2
    @info "Adjacency built: $n cells, $n_edges undirected edges (shared-vertex method)"
    return adj
end

"""
    _edge_length_m(bnd_i, bnd_j) → Float64

Haversine length in metres of the shared edge between two A5 pentagon cells.
Returns NaN if no shared edge is found.
"""
_edge_length_m(bnd_i::Vector{Vector{Float64}}, bnd_j::Vector{Vector{Float64}})::Float64 =
    _edge_length_m(A5Grid._shared_edge(bnd_i, bnd_j))

# from the shared edge already found (or `nothing`), 0.10.0
function _edge_length_m(edge::Union{Nothing,NTuple{4,Float64}})::Float64
    edge === nothing && return NaN
    lon1, lat1, lon2, lat2 = edge
    return A5Grid._haversine_m(lon1, lat1, lon2, lat2)
end

"""
    _cell_area_m2(cell) → Float64

Plan area of an A5 cell in m² (equirectangular approximation, ~0.1% error
at resolution 14).
"""
_cell_area_m2(cell::A5Cell) = A5Grid._polygon_area_m2(cell.boundary)

"""
    _build_adjacency_matrix!(adj_matrix, cells, id_idx, adj)

Populate the adjacency index matrix in-place.  `adj_matrix[slot, i]` holds
the array index of the slot-th neighbour of cell i (0 = no neighbour).
Kept separate from edge geometry so it can be updated cheaply during AMR
without rebuilding the full EdgeList.
"""
function _build_adjacency_matrix!(adj_matrix :: Matrix{Int},
                                   cells      :: Vector{A5Cell},
                                   id_idx     :: Dict{String,Int},
                                   adj        :: Dict{String,Vector{String}})
    n      = length(cells)
    _norm(id) = _norm_cell_id(id)
    ids    = [_norm(c.id) for c in cells]
    max_nb = size(adj_matrix, 1)
    for i in 1:n
        nbrs = get(adj, ids[i], String[])
        for (slot, nb_id) in enumerate(nbrs)
            slot > max_nb && break
            j = get(id_idx, nb_id, 0)
            j == 0 && continue
            adj_matrix[slot, i] = j
        end
    end
end

"""
    _build_wlsq_weights!(wlsq_weights, adj_matrix, cell_lons, cell_lats)

Pre-compute the weighted least-squares (WLSQ) gradient-reconstruction
projection matrix for every cell, storing the result in `wlsq_weights`
(shape `(10, n_cells)`: rows 1:5 = x-gradient weights per adjacency slot,
rows 6:10 = y-gradient weights per adjacency slot — slot order matches
`adj_matrix`, NOT `EdgeList` edge order).

This is the geometric pre-computation step of the WLSQ non-orthogonal
gradient correction (`FloodA5_NonOrthogonal_Correction_Plan.md` §2, §5.1).
It is called once at `initialise_flow_model` time, after `adj_matrix` has
been built. The resulting weights are static for the lifetime of the mesh
(re-run only if the mesh itself changes, e.g. AMR refinement).

# Method

For cell `i` with neighbours `j₁, …, j_k` (`k` = number of non-zero slots,
2 ≤ k ≤ 5 for a well-formed A5 mesh interior cell; boundary cells may have
fewer), the gradient ∇WSE_i = (gx, gy) is the least-squares solution to:

    minimise  Σ_k w_k [(WSE_jk − WSE_i) − ∇WSE_i · (x_jk − x_i)]²

with inverse-squared-distance weights `w_k = 1 / |x_jk − x_i|²`, where
`(x_jk − x_i)` are the neighbour displacement vectors in a local
equirectangular frame centred on cell `i`. This is a sum-only stencil: the
displacement vectors and weights depend only on mesh geometry and never on
the WSE field, so the solution can be reduced to a fixed `(2 × k)` "weights"
matrix `proj = (AᵀWA)⁻¹ AᵀW` once and reused every timestep — at runtime,
`_compute_wse_gradients!` (a later step) only needs `gx = Σ proj[1,k]·dWSE_k`,
`gy = Σ proj[2,k]·dWSE_k`, i.e. one multiply-add per neighbour, no solve.

# Degenerate cases

Cells with fewer than 2 valid neighbours have an underdetermined 2D
gradient — `wlsq_weights[:, i]` is left at zero (its caller-supplied
initial value) and `_compute_wse_gradients!` will later produce
`grad_wse[:, i] = (0, 0)` for that cell, which is the safe "no correction"
fallback (equivalent to assuming a locally flat WSE field). The same
applies if the 2×2 normal-equations matrix `AᵀWA` is singular or
near-singular (e.g. all neighbours collinear with cell i — possible at
mesh edges/corners, or geometrically degenerate cells): the determinant
guard below catches this and also leaves the weights at zero rather than
dividing by a near-zero determinant and producing a huge, spurious
gradient.

# Arguments
- `wlsq_weights` — `(10, n_cells)` matrix to fill, in/out. Caller must
  pre-allocate as `zeros(Float64, 10, n_cells)` so degenerate cells are
  correctly left at zero.
- `adj_matrix`   — `(max_nb, n_cells)` neighbour index matrix, 0 = no
  neighbour in that slot (from `_build_adjacency_matrix!`).
- `cell_lons`, `cell_lats` — cell centre coordinates (degrees, EPSG:4326).
"""
_build_wlsq_weights!(wlsq_weights :: Matrix{Float64}, adj_matrix :: Matrix{Int},
                     cell_lons :: Vector{Float64}, cell_lats :: Vector{Float64}) =
    _with_blas_threads(1) do   # 0.10.0: one BLAS thread (mesh/DiamondFlux.jl)
        _build_wlsq_weights_impl!(wlsq_weights, adj_matrix, cell_lons, cell_lats)
    end

function _build_wlsq_weights_impl!(wlsq_weights :: Matrix{Float64},
                                    adj_matrix   :: Matrix{Int},
                                    cell_lons    :: Vector{Float64},
                                    cell_lats    :: Vector{Float64})
    n      = length(cell_lons)
    max_nb = size(adj_matrix, 1)
    R      = A5Grid._EARTH_R

    @inbounds for i in 1:n
        cos_lat0 = cosd(cell_lats[i])   # local equirectangular frame centred on cell i

        # Collect valid neighbour slots and their displacement vectors.
        slots = Int[]
        dxs   = Float64[]
        dys   = Float64[]
        # Coincident centres: closer than _DEGENERATE_REL of the farthest
        # neighbour (scale-free; was a fixed 1 m, which broke cells < 1 m).
        r2max = 0.0
        for s in 1:max_nb
            j = adj_matrix[s, i]
            j == 0 && continue
            dx = deg2rad(cell_lons[j] - cell_lons[i]) * R * cos_lat0
            dy = deg2rad(cell_lats[j] - cell_lats[i]) * R
            r2max = max(r2max, dx*dx + dy*dy)
        end
        for s in 1:max_nb
            j = adj_matrix[s, i]
            j == 0 && continue
            dx = deg2rad(cell_lons[j] - cell_lons[i]) * R * cos_lat0
            dy = deg2rad(cell_lats[j] - cell_lats[i]) * R
            r2 = dx*dx + dy*dy
            r2 < _DEGENERATE_REL^2 * r2max && continue   # duplicate/coincident centres
            push!(slots, s)
            push!(dxs, dx)
            push!(dys, dy)
        end

        k = length(slots)
        k < 2 && continue   # underdetermined — leave wlsq_weights[:, i] = 0

        # Inverse-squared-distance weights.
        ws = [1.0 / (dxs[m]^2 + dys[m]^2) for m in 1:k]
        W  = Diagonal(ws)

        # A is (k × 2): displacement vectors as rows.
        A = hcat(dxs, dys)           # (k × 2)

        AtW = A' * W                 # (2 × k)
        M   = AtW * A                # (2 × 2) normal-equations matrix

        det_M = M[1,1]*M[2,2] - M[1,2]*M[2,1]
        if abs(det_M) < 1e-20
            # Degenerate stencil (e.g. all neighbours collinear with cell i).
            # Leave wlsq_weights[:, i] = 0 — _compute_wse_gradients! will
            # produce grad_wse[:, i] = (0, 0), the safe "no correction"
            # fallback, rather than amplifying noise through a near-singular
            # inverse.
            continue
        end

        proj = M \ AtW   # (2 × k) = (AᵀWA)⁻¹ AᵀW

        for (m, s) in enumerate(slots)
            wlsq_weights[s,          i] = proj[1, m]   # x-gradient weight
            wlsq_weights[max_nb + s, i] = proj[2, m]   # y-gradient weight
        end
    end
end

"""
    _build_cell_edge_index!(cell_edge_index, adj_matrix, edges, n)

Build the (max_nb × n_cells) lookup table mapping adjacency slot → EdgeList
index, where `max_nb = size(adj_matrix, 1)` (the mesh's own neighbour
ceiling — see `FlowState.max_neighbours` — not a hardcoded A5 constant).
`cell_edge_index[s, i] = e` means the edge connecting cell i to its slot-s
neighbour is stored at position e in the EdgeList. 0 = no edge (boundary or
empty slot).

Called once at `initialise_flow_model` time. O(n_edges).
"""
function _build_cell_edge_index!(cell_edge_index :: Matrix{Int},
                                  adj_matrix      :: Matrix{Int},
                                  edges           :: EdgeList,
                                  n               :: Int)
    fill!(cell_edge_index, 0)
    max_nb = size(adj_matrix, 1)
    for e in 1:edges.n_edges
        ci = edges.cell_i[e]
        cj = edges.cell_j[e]
        # find slot of cj in ci's adjacency, and slot of ci in cj's adjacency
        for s in 1:max_nb
            if adj_matrix[s, ci] == cj
                cell_edge_index[s, ci] = e
            end
            if adj_matrix[s, cj] == ci
                cell_edge_index[s, cj] = e
            end
        end
    end
end

"""
    _build_mom_weights!(mom_weights, cell_edge_index, edges, n)

Pre-compute the WLSQ projection matrix that maps per-face unit discharges to
the best-fit cell-vector unit discharge `(qvec_u, qvec_v)`.

For each cell i with k active adjacent edges, the overdetermined system is:

    qvec_i · n̂_f_k = −flux[e_k]     (k = 1..5)

where `n̂_f_k = (nf_x[e_k], nf_y[e_k])` (always oriented cell_i→cell_j),
and the observation `−flux[e_k]` holds for BOTH cells adjacent to edge e_k.

The WLSQ solution uses edge widths as weights (wider faces carry more flux).
The 2×2 normal equations `(AᵀWA) qvec_i = AᵀW b` are solved analytically.
The pre-computed projection matrix `P = (AᵀWA)⁻¹ AᵀW` (shape 2×k, k up to
`max_nb = size(cell_edge_index, 1)`) is stored in `mom_weights` as rows
`1:max_nb` (qvec_u) and `max_nb+1:2*max_nb` (qvec_v), per cell column.
`max_nb` is read from `cell_edge_index`'s own shape, not hardcoded — see
`FlowState.max_neighbours`.

Cells with fewer than 2 non-degenerate adjacent edges get zero weights (safe
fallback — qvec remains zero, equivalent to edge-momentum behaviour).
"""
function _build_mom_weights!(mom_weights     :: Matrix{Float64},
                              cell_edge_index :: Matrix{Int},
                              edges           :: EdgeList,
                              n               :: Int)
    fill!(mom_weights, 0.0)
    max_nb = size(cell_edge_index, 1)
    for i in 1:n
        # Collect face normal components and weights for active edges
        nxs = Float64[]
        nys = Float64[]
        ws  = Float64[]
        for s in 1:max_nb
            e = cell_edge_index[s, i]
            e == 0 && continue
            # Skip degenerate edges (nf = (0,0) set during build)
            (edges.nf_x[e] == 0.0 && edges.nf_y[e] == 0.0) && continue
            push!(nxs, edges.nf_x[e])
            push!(nys, edges.nf_y[e])
            push!(ws,  edges.width[e])             # width as WLSQ weight (0.10.0: was max(width, 1 m), Q3)
        end
        k = length(nxs)
        k < 2 && continue   # underdetermined: leave weights at zero

        # Build 2×2 normal equations AᵀWA where A rows are (nx_k, ny_k)
        Sxx = sum(ws .* nxs .^ 2)
        Sxy = sum(ws .* nxs .* nys)
        Syy = sum(ws .* nys .^ 2)
        det_M = Sxx * Syy - Sxy^2
        abs(det_M) <= 1e-12 * (Sxx + Syy)^2 && continue   # degenerate (collinear normals); relative (0.10.0, Q3)

        # P = M⁻¹ AᵀW  (shape 2×k)
        # P[1,:] = (Syy * w_k*nx_k - Sxy * w_k*ny_k) / det_M
        # P[2,:] = (-Sxy * w_k*nx_k + Sxx * w_k*ny_k) / det_M
        slot = 0
        for s in 1:max_nb
            e = cell_edge_index[s, i]
            e == 0 && continue
            (edges.nf_x[e] == 0.0 && edges.nf_y[e] == 0.0) && continue
            slot += 1
            wk = ws[slot];  nxk = nxs[slot];  nyk = nys[slot]
            mom_weights[s,     i] = ( Syy * wk * nxk - Sxy * wk * nyk) / det_M
            mom_weights[max_nb + s, i] = (-Sxy * wk * nxk + Sxx * wk * nyk) / det_M
        end
    end
end

"""
    _compute_wse_gradients!(state, wse)

Per-timestep WSE gradient reconstruction step (Step 5 of the WLSQ
non-orthogonal gradient correction, `FloodA5_NonOrthogonal_Correction_Plan.md`
§5.2). Populates `state.grad_wse` (shape `(2, n_cells)`) from the current
WSE field `wse` and the pre-computed `state.wlsq_weights`
(`_build_wlsq_weights!`, run once at init).

For each cell `i`:

    gx = Σ_s wlsq_weights[s,         i] × (wse[adj_matrix[s,i]] - wse[i])
    gy = Σ_s wlsq_weights[max_nb+s,  i] × (wse[adj_matrix[s,i]] - wse[i])

This is a pure sum-of-products over the (already-projected) WLSQ weights —
no linear solve at runtime, since the solve was done once in
`_build_wlsq_weights!`. Cost is O(max_nb × n_cells) per call, i.e. one
multiply-add per neighbour slot — negligible compared to the edge flux loop.

Cells with a degenerate stencil (wlsq_weights[:, i] all zero — see
`_build_wlsq_weights!`'s docstring for when this occurs) correctly produce
`grad_wse[:, i] = (0, 0)`, since every weight in the sum is zero. This is
the safe "no correction" fallback: the corrected flux kernels
(`_bates_flux_corrected`, `_manning_flux_ra_corrected`) will use a zero
gradient at such cells, which makes their skewness-correction term vanish
and reduces to the same driving head as the legacy kernel for any edge
touching that cell.

NaN guard (added after a real-mesh bug, see FloodA5_NonOrthogonal_
Correction_Plan.md §10.6.7): if `wse[i]` is non-finite (e.g. cell i has
NaN elevation), `grad_wse[:, i]` is left at the same safe `(0, 0)`
fallback. If a neighbour `j`'s `wse[j]` is non-finite, that neighbour's
contribution is skipped (treated as if `adj_matrix[s, i] == 0`) rather
than allowed to poison `gx`/`gy` for cell `i`. Do not remove this guard —
without it, a single NaN-elevation or NaN-WSE cell anywhere in the mesh
contaminates the gradient of every adjacent cell, which then poisons
every edge of those cells (not only the edge touching the bad cell),
spreading NaN outward by one mesh-hop per timestep. The per-edge
degenerate guard in the Phase A edge loop below only protects edges that
directly touch a bad cell; it cannot undo contamination that already
happened upstream in this function.

Called at the start of `step_standard!`/`step_sgs!` Phase A, before the
edge flux loop, **only when `state.gradient_correction == true`** — when
`false` (current default), this function is not called at all and
`state.grad_wse` is left untouched (still its Step 2 zero-placeholder, or
whatever stale value it held from a previous call — harmless either way
since the legacy kernels never read it).

# Arguments
- `state` — the `FlowState`; must have `wlsq_weights` already populated
  (`_build_wlsq_weights!`, run once at `initialise_flow_model` time).
- `wse`   — current water-surface elevation per cell (m). For standard
  flow this is `elevation[i] + volume[i]/cell_area[i]`; for SGS this is
  `wse_from_volume(sgs_tables[i], volume[i])`. The caller is responsible
  for computing this — `_compute_wse_gradients!` is agnostic to which flow
  method produced it.
"""
function _compute_wse_gradients!(state::FlowState, wse::AbstractVector{Float64})
    # Threaded (WP4 stage 3): each cell writes only its own column. A
    # non-finite WSE (e.g. NaN elevation, outside the DEM) gets the (0, 0)
    # "no correction" gradient, and non-finite neighbours are skipped as if
    # their slot were empty — otherwise one NaN cell poisons its neighbours'
    # gradients and spreads NaN outward one mesh hop per step (seen on a real
    # mesh with six NaN-elevation boundary cells). Body: _grad_wse_k!
    # (std_device.jl), shared with the device path (WP5).
    a = (wse = wse, grad_wse = state.grad_wse, adj = state.adj_matrix,
         W = state.wlsq_weights, nbmax = size(state.adj_matrix, 1))
    foreach_index!(CPUThreads(), length(state.cell_ids), _grad_wse_k!, a)
    return nothing
end


"""
    _build_edge_list(cells, id_idx, adj, areas, sill_matrix) → EdgeList

Build a flat list of all undirected edges in the mesh.  Each edge is stored
exactly once with `cell_i < cell_j` (canonical lower-index convention).

Accepts an optional pre-computed `sill_matrix` (max_nb × n) from SGS
pre-processing.  If `nothing`, sills default to `max(elev_i, elev_j)` and
must be overridden by the caller for SGS runs.

Works for mixed A5 resolution levels — cell geometry is read directly from
`A5Cell.boundary` and centre coordinates, making no assumption of uniform
cell size.  This makes the function valid for Phase 3 multi-resolution meshes
without modification.

Logs the edge count, and the min/mean/max of cos θ for the non-orthogonality
distribution of the loaded mesh.
"""

"""
    _check_mesh_connectivity(edges, n_cells) → Vector{Int}

Finds connected components in the cell graph using BFS.
Returns a component label vector (length n_cells) where cells with the
same label are mutually reachable via edges.  Logs a warning if the mesh
has more than one component, as isolated cells will never receive flux.
"""
function _check_mesh_connectivity(edges::EdgeList, n_cells::Int)::Vector{Int}
    # Build adjacency list from EdgeList
    adj = [Int[] for _ in 1:n_cells]
    for e in 1:edges.n_edges
        push!(adj[edges.cell_i[e]], edges.cell_j[e])
        push!(adj[edges.cell_j[e]], edges.cell_i[e])
    end

    component = zeros(Int, n_cells)
    comp_id   = 0

    for start in 1:n_cells
        component[start] != 0 && continue
        comp_id += 1
        queue = [start]
        component[start] = comp_id
        while !isempty(queue)
            node = popfirst!(queue)
            for nb in adj[node]
                if component[nb] == 0
                    component[nb] = comp_id
                    push!(queue, nb)
                end
            end
        end
    end

    if comp_id > 1
        # one pass (0.11.0: was a count per component, quadratic on a raster
        # mesh with many islands of data)
        comp_sizes = zeros(Int, comp_id)
        for c in component; comp_sizes[c] += 1; end
        largest    = argmax(comp_sizes)
        isolated   = n_cells - comp_sizes[largest]
        @warn "Mesh has $comp_id disconnected components. " *
              "Largest: $(comp_sizes[largest]) cells. " *
              "Isolated (unreachable from largest): $isolated cells. " *
              "These cells will never receive flux — consider a larger AOI."
        shown = comp_id <= 20 ? (1:comp_id) : sort!(sortperm(comp_sizes; rev = true)[1:10])
        for k in shown
            sz = comp_sizes[k]
            mark = k == largest ? " (largest — source should be here)" : " (isolated)"
            @info "  Component $k: $sz cells$mark"
        end
        comp_id > 20 && @info "  … the 10 largest of $comp_id components shown"
    else
        @info "Mesh connectivity: fully connected ($n_cells cells, 1 component)"
    end

    return component
end

function _build_edge_list(cells       :: Vector{A5Cell},
                           id_idx      :: Dict{String,Int},
                           adj         :: Dict{String,Vector{String}},
                           areas       :: Vector{Float64},
                           sill_matrix :: Union{Matrix{Float64}, Nothing} = nothing,
                           elevations  :: Union{Vector{Float64}, Nothing} = nothing)::EdgeList
    edges = _build_edge_geometry(cells, id_idx, adj, areas)
    adj_matrix = nothing
    if sill_matrix !== nothing        # the SGS sills are looked up by adjacency slot
        ids = [_norm_cell_id(c.id) for c in cells]
        max_nb = maximum((length(get(adj, id, String[])) for id in ids); init = 1)
        adj_matrix = zeros(Int, max(max_nb, 1), length(cells))
        _build_adjacency_matrix!(adj_matrix, cells, id_idx, adj)
    end
    copyto!(edges.sill, _edge_sills(edges.cell_i, edges.cell_j, adj_matrix, sill_matrix, elevations))
    return edges
end

"""
    _edge_sills(cell_i, cell_j, adj_matrix, sill_matrix, elevations) → Vector{Float64}

The sill of each edge (fast start-up stage B: apart from the edge geometry,
`_build_edge_geometry`). Without `sill_matrix`: the higher of the two cells'
beds, NaN if either is NaN (0 without `elevations`). With an SGS
`sill_matrix[slot, cell]` (the minimum DEM elevation along the face, by
adjacency slot = position in the cell's neighbour list, `adj_matrix`; the
order since the WP3 fix to build_sgs_tables!, older tables are refused at
load): the lower-index cell's entry for the face, else the other cell's,
else the bed rule.
"""
function _edge_sills(cell_i      :: Vector{Int},
                     cell_j      :: Vector{Int},
                     adj_matrix  :: Union{Matrix{Int}, Nothing},
                     sill_matrix :: Union{Matrix{Float64}, Nothing},
                     elevations  :: Union{AbstractVector{Float64}, Nothing})::Vector{Float64}
    ne  = length(cell_i)
    sls = Vector{Float64}(undef, ne)
    bed(lo, hi) = elevations !== nothing ?
        (isnan(elevations[lo]) || isnan(elevations[hi]) ? NaN : max(elevations[lo], elevations[hi])) : 0.0
    if sill_matrix === nothing
        for e in 1:ne
            sls[e] = bed(cell_i[e], cell_j[e])
        end
        return sls
    end
    ns = min(size(adj_matrix, 1), size(sill_matrix, 1))
    for e in 1:ne
        lo = cell_i[e]; hi = cell_j[e]
        s = NaN
        for slot in 1:ns                      # lo → hi
            if adj_matrix[slot, lo] == hi
                s = sill_matrix[slot, lo]
                break
            end
        end
        if isnan(s)                           # then hi → lo
            for slot in 1:ns
                if adj_matrix[slot, hi] == lo
                    s = sill_matrix[slot, hi]
                    break
                end
            end
        end
        sls[e] = isnan(s) ? bed(lo, hi) : s
    end
    # Diagnostic: NaN sills (no DEM data along the face) carry no flux
    n_nan_sill = count(isnan, sls)
    if n_nan_sill > 0
        @warn "SGS edge sills: $n_nan_sill / $ne edges have NaN sill " *
              "(no DEM data along edge). These edges will have no flux. " *
              "Check DEM coverage."
    else
        @info "SGS edge sills: all $ne edges have valid sill elevations ✓"
    end
    return sls
end

"""
    _build_edge_geometry(cells, id_idx, adj, areas) → EdgeList

The edges and their geometry (`_build_edge_list` without the sills: `sill`
is zero, `_edge_sills` fills it; fast start-up stage B). Edges are numbered
in the order the cells and their neighbour lists are visited, each once,
with `cell_i < cell_j`; `collinear_i`/`collinear_j` are not oriented
(`_orient_collinear!`).
"""
function _build_edge_geometry(cells  :: Vector{A5Cell},
                              id_idx :: Dict{String,Int},
                              adj    :: Dict{String,Vector{String}},
                              areas  :: Vector{Float64})::EdgeList
    n    = length(cells)
    _norm(id) = _norm_cell_id(id)
    ids  = [_norm(c.id) for c in cells]
    # each cell's vertices rounded once for the shared-edge search (0.10.0)
    rnd  = [A5Grid._rounded_boundary(c.boundary) for c in cells]

    # Pre-size to worst case (5 edges per pentagon, each shared once = 5n/2)
    # +10% margin for boundary effects.  We compact at the end.
    max_e = n * 3   # conservative upper bound: 5n/2 rounded up with margin
    ci    = Vector{Int}(undef, max_e)
    cj    = Vector{Int}(undef, max_e)
    ws    = Vector{Float64}(undef, max_e)
    Ls    = Vector{Float64}(undef, max_e)
    cts   = Vector{Float64}(undef, max_e)
    skew_xs = Vector{Float64}(undef, max_e)   # skewness vector x-component (m)
    skew_ys = Vector{Float64}(undef, max_e)   # skewness vector y-component (m)
    dx_ms   = Vector{Float64}(undef, max_e)   # d_vec_m x: cj−ci (local metres)
    dy_ms   = Vector{Float64}(undef, max_e)   # d_vec_m y: cj−ci (local metres)
    nf_xs   = Vector{Float64}(undef, max_e)   # face normal x: cos_theta*dx/L + skew_x
    nf_ys   = Vector{Float64}(undef, max_e)   # face normal y: cos_theta*dy/L + skew_y

    e = 0   # edge counter
    seen = Set{Tuple{Int,Int}}()   # (min,max) pairs already added

    for i in 1:n
        cell_i = cells[i]
        nbrs   = get(adj, ids[i], String[])
        for nb_id in nbrs
            j = get(id_idx, nb_id, 0)
            j == 0 && continue           # external / out-of-mesh neighbour

            lo, hi = minmax(i, j)
            (lo, hi) in seen && continue # edge already recorded
            push!(seen, (lo, hi))

            e += 1
            if e > max_e                 # grow if needed (shouldn't happen)
                append!(ci,  zeros(Int, n))
                append!(cj,  zeros(Int, n))
                append!(ws,  zeros(Float64, n))
                append!(Ls,  zeros(Float64, n))
                append!(cts, zeros(Float64, n))
                append!(skew_xs, zeros(Float64, n))
                append!(skew_ys, zeros(Float64, n))
                append!(dx_ms,   zeros(Float64, n))
                append!(dy_ms,   zeros(Float64, n))
                append!(nf_xs,   zeros(Float64, n))
                append!(nf_ys,   zeros(Float64, n))
                max_e += n
            end

            cell_j = cells[j]
            ci[e] = lo
            cj[e] = hi

            # ── Edge width ────────────────────────────────────────────────
            shared = A5Grid._shared_edge(cell_i.boundary, rnd[i], cell_j.boundary, rnd[j])
            w = _edge_length_m(shared)
            ws[e] = isnan(w) ? sqrt(areas[i]) : w

            # ── Centre-to-centre distance ─────────────────────────────────
            Ls[e] = A5Grid._haversine_m(
                cell_i.center_lon, cell_i.center_lat,
                cell_j.center_lon, cell_j.center_lat)

            # ── Non-orthogonality correction + skewness vector ─────────────
            # Combined into a single call: both quantities share the same
            # local equirectangular projection setup, so computing them
            # together avoids running it twice per edge.  See
            # FloodA5_NonOrthogonal_Correction_Plan.md §5.1.
            ct, skx, sky = A5Grid._edge_geometry(
                shared,
                cell_i.center_lon, cell_i.center_lat,
                cell_j.center_lon, cell_j.center_lat)
            cts[e]     = isnan(ct) ? 1.0 : ct
            skew_xs[e] = isnan(ct) ? 0.0 : skx  # zero skewness on degenerate geometry
            skew_ys[e] = isnan(ct) ? 0.0 : sky

            # ── d_vec_m: ci→cj in local equirectangular metres ────────────
            # Centred on cell_i (lo), using cos_lat0 = cosd(lat_i) — same
            # per-cell latitude convention as _build_wlsq_weights!, ensuring
            # grad_wse and d_vec_m are in the same coordinate frame.
            # Used in the n̂_f projection: ∇WSE_f · n̂_f = c·(∇·d̂) + (∇·V̂)
            cos_lat_i = cosd(cells[lo].center_lat)
            dx_ms[e]  = deg2rad(cells[hi].center_lon - cells[lo].center_lon) *
                        A5Grid._EARTH_R * cos_lat_i
            dy_ms[e]  = deg2rad(cells[hi].center_lat - cells[lo].center_lat) *
                        A5Grid._EARTH_R

            # ── Unit face normal n̂_f = c·d̂ + V̂ ──────────────────────────
            # Derived entirely from already-computed fields; no new geometry.
            # For degenerate edges (isnan(ct)): nf = (0,0), skipped in WLSQ.
            if isnan(ct) || Ls[e] < _DEGENERATE_REL * sqrt(min(areas[lo], areas[hi]))
                nf_xs[e] = 0.0
                nf_ys[e] = 0.0
            else
                inv_L     = 1.0 / Ls[e]
                nf_xs[e]  = cts[e] * dx_ms[e] * inv_L + skew_xs[e]
                nf_ys[e]  = cts[e] * dy_ms[e] * inv_L + skew_ys[e]
            end

        end
    end

    n_edges = e
    @info "Edge list built: $n_edges edges for $n cells ($(round(n_edges/max(n,1), digits=2)) edges/cell)"
                   
    valid_ct = filter(isfinite, cts[1:n_edges])
    if !isempty(valid_ct)
        @info "Edge non-orthogonality (cos θ):  min=$(round(minimum(valid_ct),digits=3))  mean=$(round(mean(valid_ct),digits=3))  max=$(round(maximum(valid_ct),digits=3))"

        # ── Diagnostic for flow-direction-fixes planning (pre-implementation) ──
        # Convert to angle θ (degrees) between the centre-to-centre vector and
        # the face normal.  cos θ = 1.0 → θ = 0° (orthogonal).  Used to judge
        # whether the WLSQ gradient correction (planned) needs the "limited"
        # variant: OpenFOAM guidance treats the plain corrected scheme as safe
        # up to θ ≈ 70°, with limiting required above that and instability risk
        # above θ ≈ 85°.  See FloodA5_NonOrthogonal_Correction_Plan.md §9.
        thetas_deg = acosd.(clamp.(valid_ct, -1.0, 1.0))
        @info "Edge non-orthogonality (θ, degrees):  " *
              "min=$(round(minimum(thetas_deg), digits=1))°  " *
              "mean=$(round(mean(thetas_deg), digits=1))°  " *
              "p95=$(round(quantile(thetas_deg, 0.95), digits=1))°  " *
              "max=$(round(maximum(thetas_deg), digits=1))°  " *
              "(OpenFOAM: corrected-scheme-safe ≤70°, limiting advised above)"

        # ── WLSQ correction-vector diagnostic (flow-direction-fixes) ────
        # ⚠️  REVISION NOTE (2026-06-24): skew_x/skew_y now hold a
        # *directional* correction vector V̂ = n̂ - c·d̂ (see EdgeList's
        # field comment and _edge_geometry's docstring in A5Grid.jl for the
        # full account), not a positional offset — so normalising by edge
        # width (the previous diagnostic) is no longer geometrically
        # meaningful. |V̂| is provably equal to sin θ (verified analytically
        # and numerically during the T-NOC5b investigation), so it is
        # already a dimensionless quantity bounded in [0, 1] and directly
        # comparable to the θ diagnostic above — no normalisation needed.
        # |V̂| = 0 means no correction needed (orthogonal edge); |V̂| → 1
        # means the correction term's magnitude approaches that of the
        # direct WSE-difference term itself.
        corr_mags = sqrt.(skew_xs[1:n_edges].^2 .+ skew_ys[1:n_edges].^2)
        valid_corr = filter(isfinite, corr_mags)
        if !isempty(valid_corr)
            @info "Edge WLSQ correction vector |V̂| (= sin θ):  " *
                  "mean=$(round(mean(valid_corr), digits=3))  " *
                  "max=$(round(maximum(valid_corr), digits=3))  " *
                  "(0 = orthogonal/no correction, bounded in [0,1])"
        end
    end

    # ── Q-centred collinear edge lookup ──────────────────────────────────────
    # For each edge e = (ci, cj), find the edge of ci most collinear with e
    # (i.e. whose direction from ci is most opposite to the ci→cj direction),
    # and similarly the edge of cj most collinear with e from cj's perspective.
    # These are stored as collinear_i[e] and collinear_j[e] (edge indices, 0=none).
    #
    # "Most collinear" = the other edge of that cell whose far endpoint is most
    # directly opposite — i.e. the dot product of the two edge direction vectors
    # from the shared cell centre is most negative (closest to -1.0).
    #
    # We work in a local equirectangular frame centred at each cell for efficiency.
    # All geometry uses already-computed cell centres (lon/lat in degrees).

    collinear_i_vec = zeros(Int, n_edges)
    collinear_j_vec = zeros(Int, n_edges)

    # Build a cell → list of (edge_index, far_cell_index) lookup
    cell_edges = [Tuple{Int,Int}[] for _ in 1:n]
    for e2 in 1:n_edges
        push!(cell_edges[ci[e2]], (e2, cj[e2]))
        push!(cell_edges[cj[e2]], (e2, ci[e2]))
    end

    cos_lat_deg = 111_320.0   # metres per degree latitude (approximate)

    for e2 in 1:n_edges
        c_i = ci[e2]
        c_j = cj[e2]
        lon_i = cells[c_i].center_lon;  lat_i = cells[c_i].center_lat
        lon_j = cells[c_j].center_lon;  lat_j = cells[c_j].center_lat
        clat  = cosd(0.5 * (lat_i + lat_j))

        # Unit vector from ci to cj (equirectangular)
        dx_ij = (lon_j - lon_i) * clat * cos_lat_deg
        dy_ij = (lat_j - lat_i) * cos_lat_deg
        len_ij = sqrt(dx_ij^2 + dy_ij^2)
        len_ij < _DEGENERATE_REL * sqrt(min(areas[c_i], areas[c_j])) && continue
        ux = dx_ij / len_ij;  uy = dy_ij / len_ij

        # For ci: find the other edge of ci whose direction (ci → far_cell)
        # has the most negative dot with (ci → cj), i.e. most opposite.
        best_dot_i = -0.5   # threshold: must be at least moderately opposite
        best_e_i   = 0
        for (e3, far) in cell_edges[c_i]
            e3 == e2 && continue
            lon_f = cells[far].center_lon;  lat_f = cells[far].center_lat
            dx_f  = (lon_f - lon_i) * clat * cos_lat_deg
            dy_f  = (lat_f - lat_i) * cos_lat_deg
            len_f = sqrt(dx_f^2 + dy_f^2)
            len_f < _DEGENERATE_REL * sqrt(areas[c_i]) && continue
            dot = (dx_f * ux + dy_f * uy) / len_f   # negative = opposite direction
            if dot < best_dot_i
                best_dot_i = dot
                best_e_i   = e3
            end
        end
        collinear_i_vec[e2] = best_e_i

        # For cj: find the other edge of cj most opposite to (cj → ci)
        best_dot_j = -0.5
        best_e_j   = 0
        for (e3, far) in cell_edges[c_j]
            e3 == e2 && continue
            lon_f = cells[far].center_lon;  lat_f = cells[far].center_lat
            dx_f  = (lon_f - lon_j) * clat * cos_lat_deg
            dy_f  = (lat_f - lat_j) * cos_lat_deg
            len_f = sqrt(dx_f^2 + dy_f^2)
            len_f < _DEGENERATE_REL * sqrt(areas[c_j]) && continue
            # Direction from cj perspective: opposite of ux,uy
            dot = -(dx_f * ux + dy_f * uy) / len_f
            if dot < best_dot_j
                best_dot_j = dot
                best_e_j   = e3
            end
        end
        collinear_j_vec[e2] = best_e_j
    end

    n_col_i = count(>(0), collinear_i_vec)
    n_col_j = count(>(0), collinear_j_vec)
    @info "Q-centred collinear edges: ci=$(n_col_i)/$(n_edges)  cj=$(n_col_j)/$(n_edges) found"

    return EdgeList(
        n_edges,
        ci[1:n_edges],
        cj[1:n_edges],
        ws[1:n_edges],
        Ls[1:n_edges],
        cts[1:n_edges],
        zeros(Float64, n_edges),   # sill — _edge_sills
        zeros(Float64, n_edges),   # flux  (m²/s) — standard flow and SGS Bates
        zeros(Float64, n_edges),   # flux_Q (m³/s) — SGS R-A kernel only
        collinear_i_vec,
        collinear_j_vec,
        skew_xs[1:n_edges],
        skew_ys[1:n_edges],
        dx_ms[1:n_edges],
        dy_ms[1:n_edges],
        nf_xs[1:n_edges],
        nf_ys[1:n_edges],
    )
end

"""
    _orient_collinear!(edges) → Int

Q-centring orientation (WP2c, 2026-10). Edge e = (ci, cj) stores a positive
discharge for flow from cj into ci. Its ci-side partner `collinear_i[e]`
joins ci to a cell beyond ci, so the same physical flow (cj → ci → beyond)
is positive on the partner only if ci is the partner's `cell_j`; likewise
the cj-side partner needs cj as its `cell_i`. Partners oriented the other
way get a negative index, which `_q_centred` reads as "flip the sign".
Returns the number of partners negated.

`_build_edge_list` orients edges from the lower to the higher cell index:
consistent on row-major Cartesian grids (no partner is negated), but on A5
about two partners in three are reversed, so unoriented Q-centring there
subtracts most partner fluxes instead of averaging them.
"""
function _orient_collinear!(edges::EdgeList)::Int
    n_rev = 0
    @inbounds for e in 1:edges.n_edges
        a = edges.collinear_i[e]
        if a > 0 && edges.cell_j[a] != edges.cell_i[e]
            edges.collinear_i[e] = -a;  n_rev += 1
        end
        b = edges.collinear_j[e]
        if b > 0 && edges.cell_i[b] != edges.cell_j[e]
            edges.collinear_j[e] = -b;  n_rev += 1
        end
    end
    return n_rev
end

"""
    _q_centred_consistent(flux, e, edges, qu, qv, θ; volumetric=false) → Float64

Geometrically consistent Q-centring (`q_centre_mode = :consistent`, WP2c,
2026-10). Each oriented partner (see `_orient_collinear!`) contributes an
estimate of edge e's own normal discharge: its stored normal discharge
gives the component along its normal m = s·n_p, and the cell discharge
vectors averaged over the partner's two cells (Phase F) give only the
remainder,

  q_est = s·q_p·(m·n_e) − Ū·(n_e − (m·n_e)·m),

  q_eff = θ·q_e + (1−θ)·mean(q_est over the partners).

Exact for uniform flow, so steady conveyance is unchanged (unlike the
unoriented partners, which on A5 act as a resistance of order (1−θ)/dt);
the partner's own face flux still carries face-level (checkerboard) modes,
which a pure cell-vector projection (`:blend`) cannot see. On a Cartesian
grid m = n_e and this is exactly `_q_centred`. With `volumetric = true`
(SGS R–A kernel) `flux` holds Q (m³/s): partners are converted to unit
discharge with their own width and the result scaled by edge e's width.
`qu`/`qv` must be unit-discharge vectors (Phase F) and `flux` a read-only
snapshot (WP0 thread-safety rule).
"""
@inline function _q_centred_consistent(flux::AbstractVector{T}, e::Int, edges,   # EdgeList or _edge_view
                                       qu::AbstractVector{T}, qv::AbstractVector{T},
                                       theta::T; volumetric::Bool = false)::T where {T<:AbstractFloat}
    @fp T begin                       # 0.6.0: any float type (surfacewater/precision.jl)
    w_e = volumetric ? max(edges.width[e], 1e-9) : 1.0
    q0  = flux[e] / w_e
    nx  = edges.nf_x[e]; ny = edges.nf_y[e]
    acc = 0.0; n_nb = 0
    @inbounds for p in (edges.collinear_i[e], edges.collinear_j[e])
        p == 0 && continue
        a  = abs(p); sg = p > 0 ? 1.0 : -1.0
        q_p = volumetric ? flux[a] / max(edges.width[a], 1e-9) : flux[a]
        mx = sg * edges.nf_x[a]; my = sg * edges.nf_y[a]
        c  = mx * nx + my * ny
        ca = edges.cell_i[a]; cb = edges.cell_j[a]
        Ux = 0.5 * (qu[ca] + qu[cb]); Uy = 0.5 * (qv[ca] + qv[cb])
        acc += sg * q_p * c - (Ux * (nx - c * mx) + Uy * (ny - c * my))
        n_nb += 1
    end
    n_nb == 0 && return flux[e]
    return w_e * (theta * q0 + (1.0 - theta) * acc / n_nb)
    end
end

# ---------------------------------------------------------------------------
# Manning's n per cell (0.12.0)
# ---------------------------------------------------------------------------

"""
    sample_friction!(mesh, path; sampling = :harmonic, epsg = nothing) → mesh

Sample a raster of Manning's n onto `mesh` (`A5Grid.friction_cells`:
`:harmonic`, Wilson & Atkinson 2007 eq. 5, or `:centroid`) into its
`friction` column — replacing one the mesh had (`--friction` wins over the
mesh's own) — and record the source in `mesh.meta` (`friction_source`,
`friction_sampling`, `friction_epsg`), which a saved mesh keeps.
"""
function sample_friction!(mesh::AnyMesh, path::AbstractString; sampling::Symbol = :harmonic,
                          epsg::Union{Integer,Nothing} = nothing)
    haskey(mesh.static_vars, "friction") &&
        @info "Friction: $(basename(path)) replaces the mesh's own friction column" *
              (haskey(mesh.meta, "friction_source") ? " (from $(mesh.meta["friction_source"]))" : "")
    mesh.static_vars["friction"] = friction_cells(mesh, path; sampling, epsg)
    mesh.meta["friction_source"] = basename(path)
    mesh.meta["friction_sampling"] = String(sampling)
    if epsg === nothing
        delete!(mesh.meta, "friction_epsg")
    else
        mesh.meta["friction_epsg"] = Int(epsg)
    end
    return mesh
end

"""
    cell_manning_n(mesh, manning_n) → Vector{Float64}

The n each cell uses: the mesh's `friction` column where it is finite and
positive, else the global `manning_n` (`--manning-n`).
"""
cell_manning_n(mesh::AnyMesh, manning_n::Float64) =
    _cell_manning_n(get(mesh.static_vars, "friction", nothing), length(mesh.cells), manning_n)

# ---------------------------------------------------------------------------
# Flow model initialisation
# ---------------------------------------------------------------------------
# Fast start-up stage B: PreparedMesh, prepare_mesh, assemble_state
include(joinpath(@__DIR__, "mesh", "prepare", "prepared_mesh.jl"))
# Fast start-up stage C: the prepared mesh in a file beside the mesh (io/FloodA5Prep.jl)
include(joinpath(@__DIR__, "mesh", "prepare", "prepared_file.jl"))


"""
    initialise_flow_model(mesh, method;
                          manning_n=0.03, friction_raster=nothing,
                          q_centre_theta=0.9, gradient_correction=false) → FlowState

Initialise the flow model on a mesh of any family.

The keyword defaults are the original (0.1.0, `--scheme legacy`) options, which
test fixtures rely on; `run_flood_model` passes the values of the chosen scheme
(`scheme_options`), so the command line's defaults are those of
`--scheme recommended`.

- `method`               — `StandardFlow()`, `SGSFlow()` or `SWEFlow()`
- `manning_n`            — global Manning's roughness (default 0.03)
- `friction_raster`      — path to a raster of Manning's n (`sample_friction!`):
                            per-cell n where it gives one, else `manning_n`.
                            Without it, the mesh's own `friction` column, if any.
- `friction_sampling`    — `:centroid` (default here: the rule before 0.12.0)
                            or `:harmonic` (Wilson & Atkinson 2007, eq. 5;
                            the command line's default)
- `friction_epsg`        — the raster's CRS when the file has none
- `friction_face`        — face n: `:legacy` (default here: min(n_i, n_j) in
                            standard flow, the mean in SGS and SWE's eddy
                            viscosity) or `:harmonic` (2/(1/n_i + 1/n_j) in
                            every model; the command line's default)
- `q_centre_theta`       — θ for the Q-centred spatial momentum smoothing
                            scheme (checkerboard suppression). Default 0.9
                            (LISFLOOD-FP standard). Set to 1.0 to disable.
- `q_centre_mode`        — Q-centring partners (WP2c), used where θ < 1:
                            `:legacy` (default here) adds the collinear
                            partners' stored fluxes as they are (on A5 about
                            two in three have the opposite orientation);
                            `:oriented` flips those (`_orient_collinear!`);
                            `:consistent` also maps each partner onto the
                            edge's normal (`_q_centred_consistent`). All three
                            are identical on Cartesian grids.
- `gradient_correction`  — when `true`, the corrected face gradient
                            (`face_flux_method`: WLSQ + skewness, diamond or
                            diamond-wetdry; docs/HYDRAULICS.md §7) in place of
                            the two-point difference. Default here `false`
                            (the 0.1.0 scheme); on under `--scheme
                            recommended` for standard flow. `wlsq_weights` and
                            `grad_wse` are allocated either way.

For SGSFlow, `build_sgs_tables!` must have been called on the mesh first
(tables are stored in `mesh.array_vars`).

Fast start-up stage B (2026-12): this is `prepare_mesh` (the mesh's part,
`PreparedMesh`) then `assemble_state` (the options' part), the same state
bit for bit as before the split (surfacewater/reference_init.jl,
test/test_prepare_mesh.jl). The diamond table and the SWE face geometry are
prepared only when the options use them.
"""
function initialise_flow_model(mesh::A5Mesh,
                                method::FlowMethod = StandardFlow();
                                manning_n::Float64 = 0.03,
                                friction_raster    = nothing,
                                q_centre_theta            :: Float64 = 0.9,
                                q_centre_mode      :: Symbol  = :legacy,
                                gradient_correction       :: Bool    = false,
                                gradient_correction_alpha :: Float64 = 1.0,
                                momentum_model            :: Symbol  = :edge,
                                face_flux_method          :: Symbol  = :legacy,
                                friction_model            :: Symbol  = :component,
                                limiter                   :: Symbol  = :legacy,
                                cfl_mode                  :: Symbol  = :legacy,
                                eta_filter                :: Float64 = 0.0,
                                momentum_damping          :: Float64 = 0.0,
                                momentum_damping_scale    :: Symbol  = :wave,
                                swe_order                 :: Int     = 2,
                                swe_viscosity             :: Float64 = 0.0,
                                swe_open_inflow           :: Bool    = false,
                                open_boundary             :: Symbol  = :legacy,
                                friction_sampling         :: Symbol  = :centroid,
                                friction_epsg             :: Union{Integer,Nothing} = nothing,
                                friction_face             :: Symbol  = :legacy,
                                sgs_momentum              :: Symbol  = :none)::FlowState
    _check_init_options(method; q_centre_mode, momentum_model, face_flux_method, friction_model,
                        limiter, cfl_mode, eta_filter, momentum_damping, momentum_damping_scale,
                        gradient_correction, open_boundary, friction_face)
    method isa SWEFlow && _check_swe_options(swe_order, swe_viscosity)
    method isa SGSFlow && _check_sgs_layout(mesh)
    _check_sgs_momentum(sgs_momentum)
    # ── Manning's n ────────────────────────────────────────────────────────
    # A friction raster (sampled now, into the mesh's `friction` column) or
    # the mesh's own column; where neither gives a finite n > 0, the global n.
    if friction_raster !== nothing
        sample_friction!(mesh, friction_raster; sampling = friction_sampling, epsg = friction_epsg)
    end
    # Fast start-up stage B: the mesh's part (mesh/prepare/prepared_mesh.jl),
    # with the optional pieces only when these options use them
    # (the SGS momentum terms use the SWE face geometry: polygon normals, midpoints)
    pm = prepare_mesh(mesh; diamond = face_flux_method in (:diamond, :diamond_wetdry),
                      swe = method isa SWEFlow || (method isa SGSFlow && sgs_momentum !== :none))
    sgs_tables, sgs_sills = method isa SGSFlow ? sgs_flow_tables(mesh, pm) : (SGSTable[], nothing)
    return assemble_state(pm, method;
                          manning_n, sgs_tables, sgs_edge_sills = sgs_sills,
                          q_centre_theta, q_centre_mode, gradient_correction,
                          gradient_correction_alpha, momentum_model, face_flux_method,
                          friction_model, limiter, cfl_mode, eta_filter, momentum_damping,
                          momentum_damping_scale, swe_order, swe_viscosity, swe_open_inflow,
                          open_boundary, friction_face, sgs_momentum, share = true)
end

# Backwards-compatible no-method overload
initialise_flow_model(mesh::A5Mesh) = initialise_flow_model(mesh, StandardFlow())


# ---------------------------------------------------------------------------
# Local-inertial physics — Bates et al. (2010) inertial formulation
# ---------------------------------------------------------------------------
# Pure physics kernels (_bates_flux, _bates_flux_limited, _manning_flux_ra,
# _adjacency_slot, _cfl_dt) and their constants (_G, HFLOW_THRESHOLD,
# FROUDE_LIMIT) are defined in surfacewater/flow2d.jl.
#
# That file has no FlowState dependency and can be included independently by
# external code (GPU kernel wrappers, 3DGeo plugins, unit tests) without
# loading the full application stack.
#
# ENV note: this include contains only definitions — no top-level execution.

include(joinpath(@__DIR__, "surfacewater", "flow2d.jl"))



# ---------------------------------------------------------------------------
# Volume/depth update helpers — called by both step functions
# ---------------------------------------------------------------------------

"""
    _apply_dV_standard!(state, dV)

Apply a vector of net volume increments `dV` (m³) to a `StandardFlow` state.

`volume` is the primary state variable (mirrors SGS).  `water_depth` is
derived as `volume / cell_area` after each update.

The limiter in `step_standard!` already keeps every cell from losing more than
it holds: the positivity scaling (one factor per donor cell, `--limiter
positivity`, the default) or, with `--limiter legacy`, the per-edge donor cap
`volume / (2 * max_neighbours)` (`_donor_edge_divisor`). The `max(0.0, …)`
floor here is a last-resort guard only.
"""
function _apply_dV_standard!(state::FlowState, dV::Vector{Float64})
    n = length(state.cell_ids)
    Threads.@threads for i in 1:n
        A_i = state.cell_area[i]
        A_i <= 0.0 && continue          # zero-area cell (was A_i < 1 m², F1)
        state.volume[i]      = max(0.0, state.volume[i] + dV[i])
        state.water_depth[i] = state.volume[i] / A_i
    end
end

"""
    _apply_dV_sgs!(state, dV)

Apply a vector of net volume increments `dV` (m³) to an `SGSFlow` state.

Mirrors `_apply_dV_standard!` but operates on `state.volume` directly (the
SGS primary state variable) and derives `water_depth` from the hypsometric
lookup.

The limiter in `step_sgs!` already keeps every cell from losing more than it
holds (positivity scaling by default; the per-edge donor cap
`volume / (2 * max_neighbours)` with `--limiter legacy`). The `max(0.0, …)`
floor here is a last-resort guard only.
"""
function _apply_dV_sgs!(state::FlowState, dV::Vector{Float64})
    n = length(state.cell_ids)
    Threads.@threads for i in 1:n
        state.volume[i] = max(0.0, state.volume[i] + dV[i])
        tbl = state.sgs_tables[i]
        if isnan(tbl.z_min)
            state.water_depth[i] = 0.0
            continue
        end
        new_wse = wse_from_volume(tbl, state.volume[i])
        # water_depth is the physically meaningful depth above the cell thalweg,
        # used for display, HDF5 output, and the velocity computation.
        # For overfull cells (volume > vol_curve[end]), wse_from_volume extrapolates
        # linearly above z_max (Bug 52 fix).  We report the true depth here so that
        # channel cells show their actual inundation depth in the visualiser.
        # The CFL timestep uses a separate percentile-capped depth (see _cfl_dt)
        # to prevent a single deep cell from forcing the whole domain to tiny dt.
        state.water_depth[i] = max(0.0, new_wse - tbl.z_min)
    end
end

# ---------------------------------------------------------------------------
# Boundary inputs — deferred includes
# ---------------------------------------------------------------------------
# These files depend on FlowState, InjectionPoint, RainPoint, BCType (via
# boundary_conditions.jl) and the ghost flux kernels in flow2d.jl.  They must
# be included after all of the above are defined.

include(joinpath(@__DIR__, "boundaryinputs", "boundary_conditions.jl"))
include(joinpath(@__DIR__, "boundaryinputs", "sources.jl"))
include(joinpath(@__DIR__, "boundaryinputs", "timeseries_io.jl"))
include(joinpath(@__DIR__, "boundaryinputs", "rainfall.jl"))        # 0.11.2: time-varying rain
include(joinpath(@__DIR__, "boundaryinputs", "source_footprint.jl"))  # --source-spread, --source-area
include(joinpath(@__DIR__, "boundaryinputs", "rainfall_grid.jl"))   # 0.11.2: gridded rain (netCDF)
include(joinpath(@__DIR__, "boundaryinputs", "start_depth.jl"))     # --start-depth

# ---------------------------------------------------------------------------
# Ghost-edge flux application (Phase D of step_standard! / step_sgs!)
# ---------------------------------------------------------------------------

"""
    _open_nb_wse(wse_ci, z_ci, z_nb) → Float64

`--open-boundary normal` (0.3.0): the water level the interior neighbour would have
at the boundary cell's own depth, z_nb + (wse_ci − z_ci). `_ghost_wse` then
extrapolates the bed slope instead of the water-surface slope: zero gradient
of depth (normal-depth outflow, as the SWE solver's transmissive boundary).
With the water-surface slope a flat pond at the edge is a fixed point (no
head, no outflow).
"""
@inline _open_nb_wse(wse_ci, z_ci, z_nb) = z_nb + (wse_ci - z_ci)

"""
    _apply_ghost_fluxes_standard!(state, dt)

Apply open-boundary outflow fluxes for the standard (non-SGS) solver.
Called as Phase D of `step_standard!` after the interior edge scatter.

For each ghost edge whose BC type is not Closed:
  1. Compute ghost-cell WSE via `_ghost_wse`.
  2. Call `_bates_ghost_flux` to get Q_out and updated q_stored.
  3. Apply donor cap (same DONOR_EDGE_DIVISOR as interior edges).
  4. Subtract volume from the boundary cell; accumulate in `state.vol_removed`.
  5. Update `ghost_edge.flux_prev` (Fix C write-back for ghost edges).
"""
function _apply_ghost_fluxes_standard!(state::FlowState, dt::Float64)
    for (idx, ge_any) in enumerate(state.ghost_edges)
        bc = state.ghost_cell_bc[idx]
        bc === Closed && continue

        ge  = ge_any :: GhostEdge
        ci  = ge.cell_index
        state.cell_area[ci] <= 0.0 && continue

        # Guard: NaN elevation cells are hydraulically inert (outside DEM extent).
        # Without this check, wse_ci = NaN + volume/area = NaN, which propagates
        # through _bates_ghost_flux → dV=NaN → volume[ci]=NaN, and from there
        # the donor cap spreads NaN to all neighbouring cells within a few steps.
        isnan(state.elevation[ci]) && continue

        wse_ci = state.elevation[ci] + state.volume[ci] / _area_or_one(state.cell_area[ci])
        isnan(wse_ci) && continue   # defensive: volume itself NaN — skip rather than propagate

        # Fetch interior neighbour WSE for gradient extrapolation
        nb_idx = ge.interior_nb_idx
        wse_nb = nb_idx > 0 ?
                 state.elevation[nb_idx] + state.volume[nb_idx] / _area_or_one(state.cell_area[nb_idx]) :
                 NaN
        state.open_boundary === :normal && nb_idx > 0 &&
            (wse_nb = _open_nb_wse(wse_ci, state.elevation[ci], state.elevation[nb_idx]))

        wse_ghost = _ghost_wse(wse_ci, ge.sill, bc, wse_nb, ge.interior_nb_L, ge.L)
        wse_ghost == -Inf && continue

        Q_out, q_stored = _bates_ghost_flux(
            ge.flux_prev, wse_ci, wse_ghost, ge.sill,
            ge.width, ge.L, state.manning_n[ci], dt,
            BOUNDARY_POSITIVITY[] ? 0.0 : state.water_depth[ci])

        dV = Q_out * dt
        dV = min(dV, BOUNDARY_POSITIVITY[] ? state.volume[ci] :
                     state.volume[ci] / _donor_edge_divisor(state))
        dV = max(dV, 0.0)

        state.volume[ci]      = max(0.0, state.volume[ci] - dV)
        state.water_depth[ci] = state.volume[ci] / _area_or_one(state.cell_area[ci])
        state.vol_removed    += dV

        # Fix C: update ghost edge momentum state in place (GhostEdge is
        # mutable; WP4: was a new object per edge per step, ~90 KB/step)
        ge.flux_prev = q_stored
        ge.is_Q_flux = false
    end
end

"""
    _apply_ghost_fluxes_sgs!(state, dt)

Apply open-boundary outflow fluxes for the SGS (R-A) solver.
Mirrors `_apply_ghost_fluxes_standard!` but uses `_manning_ghost_flux` with
cross-sectional area and hydraulic radius from the boundary cell's SGS table.

The ghost edge's adjacency slot for the SGS table lookup is stored in
`ge.is_Q_flux`; when true we use `_manning_ghost_flux`, otherwise fall
back to `_bates_ghost_flux` (legacy mesh without edge R-A curves).
"""
function _apply_ghost_fluxes_sgs!(state::FlowState, dt::Float64)
    for (idx, ge_any) in enumerate(state.ghost_edges)
        bc = state.ghost_cell_bc[idx]
        bc === Closed && continue

        ge  = ge_any :: GhostEdge
        ci  = ge.cell_index
        tbl = state.sgs_tables[ci]
        isnan(tbl.z_min) && continue

        wse_ci = wse_from_volume(tbl, state.volume[ci])
        isnan(wse_ci) && continue   # defensive: SGS table or volume degenerate — skip

        # Fetch interior neighbour WSE for gradient extrapolation
        nb_idx = ge.interior_nb_idx
        wse_nb = if nb_idx > 0 && nb_idx <= length(state.sgs_tables) &&
                    state.sgs_tables[nb_idx] !== nothing
            wse_from_volume(state.sgs_tables[nb_idx], state.volume[nb_idx])
        else
            NaN
        end
        nb_L = ge.interior_nb_L
        if state.open_boundary === :normal
            if isfinite(ge.slope)
                # the valley floor's slope (0.7.0, _thalweg_slope): the slope
                # between two cells' mean elevations is dominated by sub-grid
                # relief (a bank cell beside a channel cell: tens of per cent)
                wse_nb = wse_ci + ge.slope * ge.L; nb_L = ge.L
            elseif nb_idx > 0
                wse_nb = _open_nb_wse(wse_ci, state.elevation[ci], state.elevation[nb_idx])
            end
        end

        wse_ghost = _ghost_wse(wse_ci, ge.sill, bc, wse_nb, nb_L, ge.L)
        wse_ghost == -Inf && continue

        Q_out    = 0.0
        q_stored = 0.0

        if ge.is_Q_flux
            # 0.7.0: the boundary side's own face table (the DEM profile along
            # the side, as for an interior face) when the mesh has one.
            # Otherwise (the DEM does not reach the side) a rectangle of the
            # side's full width above the cell's lowest ground, as before:
            # A = width × h_flow, R = A / (width + 2·h_flow).
            A_ge, R_ge = _sgs_ghost_area_radius(tbl, ge.slot, wse_ci, ge.sill, ge.width,
                                                SGS_CONVEYANCE[] === :twod)
            Q_out, q_stored = _manning_ghost_flux(
                ge.flux_prev, wse_ci, wse_ghost, ge.sill,
                A_ge, R_ge, ge.L, state.manning_n[ci], dt)
            if SGS_CRITICAL[]                  # critical outflow (0.8.0)
                Q_c = _sgs_ghost_crit_q(tbl, ge.slot, wse_ci, ge.sill, ge.width)
                Q_out > Q_c && (Q_out = Q_c; q_stored = Q_c)
            end
        else
            Q_out, q_stored = _bates_ghost_flux(
                ge.flux_prev, wse_ci, wse_ghost, ge.sill,
                ge.width, ge.L, state.manning_n[ci], dt,
                BOUNDARY_POSITIVITY[] ? 0.0 : state.water_depth[ci])
        end

        dV = Q_out * dt
        dV = min(dV, BOUNDARY_POSITIVITY[] ? state.volume[ci] :
                     state.volume[ci] / _donor_edge_divisor(state))
        dV = max(dV, 0.0)

        state.volume[ci]   = max(0.0, state.volume[ci] - dV)
        new_wse = wse_from_volume(tbl, state.volume[ci])
        state.water_depth[ci] = max(0.0, new_wse - tbl.z_min)
        state.vol_removed += dV

        ge.flux_prev = q_stored        # in place (WP4; see the standard version)
    end
end
# ---------------------------------------------------------------------------

"""
    _compute_velocity!(state)

Compute per-cell depth-averaged velocity (u eastward, v northward, m/s) and
speed from the current face unit discharges.

WP0 rewrite (2026-10). The previous implementation scattered Σ|Q|·û over each
cell's edges, with û built from raw lon/lat degree differences (no cos(lat)
factor — directions skewed ~1.6× at 51°N) and normalised by `cell_area·h`, which
gives units of s⁻¹, not m/s (and double-counts through-flow: inflow and outflow
faces both add in the flow direction). It is diagnostic only (no physics reads
it), but it is what users see in HDF5 output and the visualisers.

The new implementation reuses the cell-vector WLSQ reconstruction already
built at init for `--momentum-model cell` (`mom_weights`, local equirectangular
metres, same frame and sign convention as Phase F):

    q_i = Σ_s mom_weights[:, s, i] · (−q_e(s))      (m²/s)
    (u, v) = q_i / h_i                               (m/s)

where `q_e` is the edge unit discharge — `edges.flux[e]` for standard flow, or
`edges.flux_Q[e] / width[e]` for the SGS R-A kernel. The reconstruction is exact
for a spatially uniform discharge field on any polygon mesh. Boundary cells
have no ghost-edge observation in the stencil, so their velocity is less
accurate (diagnostic only).

Per-cell gather — no scatter, fully threaded. Dry cells (h < h_min) are zeroed.
"""
function _compute_velocity!(state::FlowState)
    n      = length(state.cell_ids)
    edges  = state.edges
    max_nb = state.max_neighbours
    h_min  = max(HFLOW_THRESHOLD, 0.01)  # m — velocity zeroed below this depth;
                                          # must be ≥ HFLOW_THRESHOLD so edges that
                                          # return zero flux also produce zero velocity
    @batch per=core for i in 1:n
        h = state.water_depth[i]
        if !(h >= h_min)                  # also catches NaN depth
            state.velocity[i] = 0.0
            state.vel_u[i]    = 0.0
            state.vel_v[i]    = 0.0
            continue
        end
        qu = 0.0; qv = 0.0
        @inbounds for s in 1:max_nb
            e = state.cell_edge_index[s, i]
            e == 0 && continue
            qe = edges.flux_Q[e] != 0.0 ? edges.flux_Q[e] / max(edges.width[e], 1e-9) :
                                          edges.flux[e]
            obs = -qe                     # observation: q_i · n̂_f = −q_e (Phase F convention)
            qu += state.mom_weights[s,          i] * obs
            qv += state.mom_weights[max_nb + s, i] * obs
        end
        u = qu / h
        v = qv / h
        state.vel_u[i]    = u
        state.vel_v[i]    = v
        state.velocity[i] = sqrt(u*u + v*v)
    end
end

# Debug counter for step_standard! — counts calls, logs first 2
const _step_debug_count = Ref{Int}(0)

"""
    step_standard!(state, dt)

Advance the standard (local-inertial) model by one timestep `dt`.

WSE is derived from `volume / cell_area + elevation`.  Volume is the
primary state variable; water_depth is a derived diagnostic.  The sill
between adjacent cells is the maximum of their two bed elevations.  The
slope distance L is stored in `state.edges.L`.

## Parallel two-phase design

The combined read-compute-scatter loop is split into three phases so that
the expensive flux computation is embarrassingly parallel while the
write-hazard (multiple edges sharing a cell) is confined to a cheap serial
scatter pass.

**Phase A — edge flux computation** (`Threads.@threads`, one task per edge):
  - Reads `state.volume`, `elevation`, `cell_area`, `manning_n` — all
    read-only during this phase; no writes to cell state.
  - Writes only to `edge_vol[e]` and `edges.flux[e]`, each indexed by `e`
    (unique per thread — no data race).
  - `_bates_flux` is a pure function with no side effects.

**Phase B — dV scatter with donor limiter** (serial):
  - Applies the Bug-46 per-edge donor limit using the start-of-step volume
    (still unmodified) then accumulates into `dV[ci]` / `dV[cj]`.
  - Must be serial: `ci` and `cj` are not unique across edges, so
    concurrent `+=` would race.  Cost is O(n_edges) additions — negligible.

**Phase C — cell volume update** (`Threads.@threads`, one task per cell):
  - Each thread works on a unique index `i` — no data race.

## GPU roadmap
When `SOLVER_BACKEND[] == :gpu` (Phase 5):
  - Phase A → CUDA kernel, one thread per edge.
  - Phase B → `CUDA.@atomic` scatter-add kernel, or prefix-sum reduce.
  - Phase C → CUDA kernel, one thread per cell.
  The interface between phases (edge_vol, dV vectors) is the same for
  both CPU and GPU paths; only the dispatch changes.
"""
function step_standard!(state::FlowState, dt::Float64; velocity::Bool = true, sources = nothing)
    n     = length(state.cell_ids)
    edges = state.edges
    ne    = edges.n_edges

    # ── Debug: log NaN/depth state before flux loop (first 2 calls) ───────
    if _step_debug_count[] < 2
        _step_debug_count[] += 1
        k = _step_debug_count[]
        n_nan_vol   = count(isnan, state.volume)
        n_nan_elev  = count(isnan, state.elevation)
        n_nan_area  = count(isnan, state.cell_area)
        n_zero_area = count(a -> a <= 0.0, state.cell_area)
        vol_sum     = sum(v for v in state.volume if isfinite(v); init=0.0)
        max_depth   = maximum(state.water_depth; init=0.0)
        @info "step_standard! call $k: NaN_vol=$n_nan_vol  NaN_elev=$n_nan_elev" *
              " NaN_area=$n_nan_area  zero_area=$n_zero_area" *
              " vol_sum=$(round(vol_sum,sigdigits=4))" *
              "  max_water_depth=$(round(max_depth,sigdigits=4))"
        if n_nan_vol > 0
            bad = findall(isnan, state.volume)
            @warn "  NaN volumes at indices: $(bad[1:min(5,end)])"
        end
        # Sample up to the first 3 cells plus the max-volume cell, for context
        # on small synthetic meshes (unit tests can have as few as 1-2 cells).
        # unique() avoids printing the same cell twice when argmax coincides
        # with one of the first three, or when n < 3.
        sample_idxs = unique(filter(i -> 1 <= i <= n, [1, 2, 3, argmax(state.volume)]))
        for i in sample_idxs
            wse = state.elevation[i] + state.volume[i] / _area_or_one(state.cell_area[i])
            @info "  cell[$i]: vol=$(round(state.volume[i],sigdigits=4))" *
                  "  depth=$(round(state.water_depth[i],sigdigits=4))" *
                  "  wse=$(round(wse,sigdigits=6))"
        end
    end

    # ── Phase A: parallel edge flux computation ─────────────────────────────────────
    # Each iteration reads cell state (read-only) and writes to unique edge
    # slots edge_vol[e] and edges.flux[e].  No two threads share a write
    # target, and (since WP0, 2026-10) Q-centring reads the read-only
    # snapshot `flux_prev`, not the live edges.flux being written here —
    # previously that read was a data race.
    #
    # _bates_flux_limited applies three stability fixes vs the earlier call:
    #   • Froude limiter      (CAESAR froude_limit=0.8: caps supercritical q)
    #   • Volume limiter      (CAESAR depth/5 cap: ≤ 1/5 donor depth per edge)
    #   • Consistent q_prev  (stores post-limiting q, not raw Bates q)
    # See _bates_flux_limited docstring for full rationale.
    #
    # ── WLSQ non-orthogonal gradient correction (flow-direction-fixes) ─────
    # When state.gradient_correction is true, _bates_flux_limited_corrected
    # is used instead of _bates_flux_limited, with the WSE gradient
    # reconstructed once (serially, below) before the threaded edge loop —
    # _compute_wse_gradients! needs the full per-cell WSE array, which the
    # legacy code path only ever computed inline per-edge, not as a
    # standalone vector. Materialising `wse` here costs O(n_cells), trivial
    # next to the edge loop itself, and is skipped entirely when
    # gradient_correction is true by default; use --gradient-correction off
    # to select the legacy uncorrected path for benchmarking.
    # See FloodA5_NonOrthogonal_Correction_Plan.md §5.2, §5.5.
    ws = _workspace!(state)
    # Bound unconditionally (WP4): a closure capturing a conditionally
    # assigned local boxes it, which made every Phase A access type-unstable.
    wse_all = ws.wse
    if state.gradient_correction
        @inbounds for i in 1:n
            wse_all[i] = state.elevation[i] + state.volume[i] / _area_or_one(state.cell_area[i])
        end
        _compute_wse_gradients!(state, wse_all)
    end
    # Diamond vertex values once per vertex (WP4; previously two Dict lookups
    # and a dot product per edge, twice for diamond-wetdry).
    dtab = state.diamond_table
    use_diamond = state.gradient_correction && dtab !== nothing &&
                  state.face_flux_method in (:diamond, :diamond_wetdry)
    veta = ws.veta; vwet = ws.vwet
    # Active-edge set (WP4 stage 3): list mode visits only edges that can
    # change this step — bit-identical to the full pass (see _active_edges!).
    list_mode = !LIMITER_STATS[] && _active_edges!(state, ws, false)   # stats: full pass
    if use_diamond
        if list_mode
            nva = _active_vertices!(ws, dtab)
            diamond_vertex_eta_list!(veta, dtab, wse_all, ws.vact, nva)
            state.face_flux_method === :diamond_wetdry &&
                diamond_vertex_wet_list!(vwet, dtab, state.water_depth, HFLOW_THRESHOLD,
                                         ws.vact, nva)
        else
            diamond_vertex_eta!(veta, dtab, wse_all)
            state.face_flux_method === :diamond_wetdry &&
                diamond_vertex_wet!(vwet, dtab, state.water_depth, HFLOW_THRESHOLD)
        end
    end

    edge_vol = ws.edge_vol

    # ── WP0 (2026-10): read-only momentum snapshot for Q-centring ──────────
    # The threaded loop below overwrites edges.flux[e]; _q_centred reads the
    # flux of OTHER (collinear) edges. Reading the live array was a data race
    # (results depended on edge order and thread scheduling). Q-centring now
    # reads this start-of-step copy. Under :cell momentum, Phase A never reads
    # edges.flux, and under :blend (WP2) it reads only its own edge's flux
    # before writing it, so no copy is needed and the alias is harmless.
    flux_prev = state.momentum_model === :edge ? copyto!(ws.flux_prev, edges.flux) : edges.flux

    # WP2 (2026-10): with --limiter positivity the per-edge volume limiter
    # (Fix B) is disabled — the kernels skip it when depth_donor ≤ 0 — and
    # positivity is enforced per donor cell in Phase B instead. --limiter
    # hybrid keeps Fix B and replaces only the per-edge donor cap.
    positivity = state.limiter !== :legacy
    keep_fixB  = state.limiter !== :positivity
    donor_div  = _donor_edge_divisor(state)

    # WP1 (2026-10): vector friction. qvec_u/qvec_v hold the cell discharge
    # vectors reconstructed by Phase F at the end of the previous step (zero
    # before the first step, which reduces to component friction).
    vector_friction = state.friction_model === :vector

    # Phase A as a kernel (WP4 stage 2, surfacewater/kernels.jl): options as
    # type parameters, arrays passed explicitly. The loop body it replaces is
    # preserved verbatim in step_standard_reference!.
    if list_mode
        _face_flux_std_list!(StdOpts(state), _std_arrays(state, ws, flux_prev), ws.act, ws.n_act, dt)
    else
        _face_flux_std_all!(StdOpts(state), _std_arrays(state, ws, flux_prev), ne, dt)
    end
    # --source-order mid (the default since 0.29.0): the step's sources enter here,
    # after the face momentum (from the start-of-step levels) and before the
    # positivity limit and the continuity update — as LISFLOOD-FP's UpdateH
    # (HYDRAULICS §11.3). `sources` also syncs the dosed cells' depths.
    sources === nothing || sources()

    # ── Phase B: serial dV scatter ─────────────────────────────────────────────
    # _bates_flux_limited already bounds the transfer via the Froude and volume
    # limiters.  The DONOR_EDGE_DIVISOR cap is retained as a last-resort
    # mass-conservation guard (should rarely trigger).
    # state.volume[] is the start-of-step snapshot (Phase A did not modify it)
    # plus, under --source-order mid, this step's sources: the positivity
    # limit lets a cell pass on what it receives in the same step.
    #
    # WP2: under --limiter positivity the per-edge donor cap is replaced by
    # one scale factor per donor cell (all of its outflows together; written
    # back to edges.flux — Fix C). See _positivity_scale!.
    # WP4 stage 2: the donor cap moved into Phase A; the scatter and the cell
    # update are one threaded per-cell gather (bit-identical — see
    # _gather_apply!), and the positivity totals are gathered too.
    positivity && _positivity_scale_gather!(edge_vol, edges.flux, state.volume,
                                            edges, state, ws)

    # ── Phases B + C: per-cell gather of dV and volume update ────────────
    _gather_apply!(state, edge_vol, ws, false)

    # ── Phase D: open boundary outflow ────────────────────────────────────
    # Apply ghost-edge flux for each non-Closed boundary edge.
    # Serial: ghost edges are per-cell; no write hazard.
    # vol_removed accumulates for mass balance accounting.
    if !isempty(state.ghost_edges)
        _apply_ghost_fluxes_standard!(state, dt)
    end

    # ── Phase D2: conservative η high-pass filter (D4, --eta-filter) ──────
    state.eta_filter_cs > 0.0 && _eta_filter!(state, ws, dt)

    # ── Phase E: velocity ─────────────────────────────────────────────────
    # (WP4: `velocity = false` skips it; run_simulation! then computes it only
    # for the steps that are written or pushed to the visualiser — the result
    # depends only on the end-of-step state, so the output is unchanged.)
    velocity && _compute_velocity!(state)

    # ── Phase F: cell-vector momentum reconstruction ───────────────────────
    # Active when --momentum-model cell is set (qvec is then the momentum
    # state feeding Phase A q_prev_eff on the next step — breaking the
    # per-edge directional-feedback mechanism identified in the alpha sweep,
    # 2026-08-14) or --friction-model vector (qvec supplies the face-
    # tangential discharge q_t for the friction term; WP1, 2026-10). Under
    # :edge momentum + :vector friction, edges.flux remains the momentum
    # state and qvec is used only for q_t. Under :blend (WP2) qvec supplies
    # the projected part of the blend. See _reconstruct_qvec!.
    if state.momentum_model !== :edge || state.friction_model === :vector ||
       state.q_centre_mode === :consistent
        _reconstruct_qvec!(state, false)
    end

    # ── Phase G: divergence-free momentum damping (D6′, --momentum-damping)
    # After Phase F: the circulation uses the fresh cell vectors for the
    # face-tangential velocity. It changes only the stored face discharges
    # (next step's momentum); qvec keeps the undamped reconstruction.
    state.mom_damping_cs > 0.0 && _momentum_damping!(state, ws, dt)
end

"""
    _reconstruct_qvec!(state, use_flux_Q)

Phase F: rebuild the per-cell discharge vectors `qvec_u`, `qvec_v` (m²/s,
local equirectangular frame) from the post-limiter face discharges via the
pre-computed WLSQ projection `mom_weights`.

Observation model: for every edge e adjacent to cell i,
  qvec_i · n̂_f = −q_e
where n̂_f = (nf_x[e], nf_y[e]) always points from cell_i→cell_j (this holds
for BOTH cells adjacent to the edge — see `_build_mom_weights!`). `q_e` is
`edges.flux[e]` (standard flow) or, with `use_flux_Q = true`,
`edges.flux_Q[e] / width[e]` (SGS R-A kernel, volumetric Q).

Per-cell gather with no shared writes, so it is threaded and deterministic
(WP1, 2026-10: previously an inline serial loop in step_standard!, :cell only).
"""
function _reconstruct_qvec!(state::FlowState, use_flux_Q::Bool)
    edges = state.edges
    a = (cei = state.cell_edge_index, flux = edges.flux, flux_Q = edges.flux_Q, width = edges.width,
         mom_weights = state.mom_weights, maxnb = state.max_neighbours,
         qvec_u = state.qvec_u, qvec_v = state.qvec_v)
    foreach_index!(CPUThreads(), length(state.cell_ids), _qvec_k!, a, Val(use_flux_Q))  # std_device.jl
    return nothing
end

"""
    step_sgs!(state, dt)

Advance the SGS (local-inertial, R–A kernel) model by one timestep `dt`.

Uses the same parallel A/B/C/D phase structure as `step_standard!` — see
that function's docstring for the thread-safety rationale.  The SGS-specific
differences are:
  - WSE is derived from the hypsometric lookup (not elevation + depth).
  - The edge sill is the pre-computed SGS minimum along the shared boundary.
  - Phase A reads the pre-computed `wse[]` array (computed serially in
    the SGS-specific Step 0) rather than computing WSE inline.

The face flux (since 0.7.0; docs/HYDRAULICS.md §9) is the R–A kernel on each
face's own table: local-inertial in discharge–area form, 2-D conveyance
K = Σ h^(5/3) (`--sgs-conveyance`), the critical-flow limit (`--sgs-critical`,
0.8.0), the flow-path geometry of partly wet cells (`--sgs-path`), activation
levels from connectivity, positivity limiting under `--scheme recommended`,
and a stored momentum that matches the flux transferred. Manning's n at a face
is the mean of its two cells' values. The Froude cap and per-edge volume limiter
described here before 0.9.8 belonged to the kernel of 0.6.0 and earlier
(docs/LEGACY.md §H9).
"""
function step_sgs!(state::FlowState, dt::Float64; velocity::Bool = true, sources = nothing)
    n     = length(state.cell_ids)
    edges = state.edges
    ne    = edges.n_edges

    # ── Step 0: WSE and wetted area from hypsometric lookup (serial) ──────
    # Must be serial: wse_from_volume / wetted_area_from_wse each read a
    # cell's SGS table — no shared writes, but the lookup is not @inline
    # and benefits from sequential cache access patterns.
    # Can be made @threads if profiling shows it is a bottleneck.
    # (WP4: the wetted area computed here was never used — removed.)
    ws  = _edge_slots!(state, _workspace!(state))
    wse = ws.wse
    # per-cell writes only (WP4); body shared with the device path (WP5)
    foreach_index!(CPUThreads(), n, _sgs_wse_k!, (wse = wse, tables = state.sgs_tables,
                                                  volume = state.volume, wcx = ws.wcx, wcy = ws.wcy,
                                                  wfrac = ws.wfrac))

    # ── WLSQ non-orthogonal gradient correction (flow-direction-fixes) ─────
    # Unlike step_standard!, `wse` here is already a full per-cell array
    # (Step 0 above) — no separate materialisation needed before calling
    # _compute_wse_gradients!. See FloodA5_NonOrthogonal_Correction_Plan.md
    # §5.2, §11 (SGS extension).
    if state.gradient_correction
        _compute_wse_gradients!(state, wse)
    end

    # ── Phase A: parallel edge flux computation ────────────────────────────
    # Reads: wse[] (just computed, read-only), state.elevation, manning_n,
    #        edges geometry.  Writes only to edge_vol[e] and edges.flux[e]
    #        (unique per thread — no data race).
    #
    # Dry-cell WSE correction (Bug 48):
    # wse_from_volume(V=0) returns tbl.z_min (the cell thalweg elevation).
    # For a high-elevation dry cell, z_min can be >> z_sill of an adjacent edge,
    # creating a spurious driving head that drives large flux from a dry cell.
    # The fix: for flux computation only, cap a dry cell's effective WSE at z_sill,
    # so it contributes zero head above the sill — matching the standard solver's
    # behaviour where a dry cell never drives flux.
    edge_vol = ws.edge_vol
    slot_ia  = ws.slot_i; slot_ja = ws.slot_j

    # WP0 (2026-10): read-only snapshot of flux_Q for Q-centring — see the
    # matching comment in step_standard! (same data race on edges.flux_Q).
    flux_Q_prev = copyto!(ws.flux_prev, edges.flux_Q)
    max_nb_sgs  = state.max_neighbours
    # WP1 (2026-10): vector friction — see the matching comment in step_standard!.
    vector_friction = state.friction_model === :vector
    positivity = state.limiter !== :legacy
    donor_div  = _donor_edge_divisor(state)

    # Phase A as a kernel (WP4 stage 2, surfacewater/kernels.jl); the loop body
    # it replaces is preserved verbatim in step_sgs_reference!.
    sm = state.sgs_mom
    if sm === nothing
        if !LIMITER_STATS[] && _active_edges!(state, ws, true)   # WP4 stage 3; stats: full pass
            _face_flux_sgs_list!(SGSOpts(state), _sgs_arrays(state, ws), ws.act, ws.n_act, dt)
        else
            _face_flux_sgs_all!(SGSOpts(state), _sgs_arrays(state, ws), ne, dt)
        end
    else
        # Track M (--sgs-momentum advection): face velocities, cell
        # velocities and inflows from the start-of-step discharges (passes
        # A0–A2), then Phase A with the momentum terms (surfacewater/sgs_momentum.jl).
        # An edge between two dry cells still returns at the both-dry exit
        # before any term is read, so the active-edge skip holds.
        M = _sgs_mom_prepass!(state, ws, sm)
        if !LIMITER_STATS[] && _active_edges!(state, ws, true)
            _face_flux_sgs_list!(SGSOpts(state), M, ws.act, ws.n_act, dt)
        else
            _face_flux_sgs_all!(SGSOpts(state), M, ne, dt)
        end
    end
    sources === nothing || sources()                   # --source-order mid (step_standard!)

    # ── Phase B: serial dV scatter with per-edge donor limiter ────────────
    # WP2: --limiter positivity|hybrid replaces the per-edge donor cap with
    # one scale factor per donor cell, written back to flux_Q (Fix C). (The
    # R-A kernel has no per-edge volume limiter, so the two are the same here.)
    # (WP4 stage 2: the last-resort per-edge donor cap, V/(2·max_neighbours)
    # with Fix C back-propagation, moved into Phase A.)
    positivity && _positivity_scale_gather!(edge_vol, edges.flux_Q, state.volume,
                                            edges, state, ws)

    # ── Phases B + C: per-cell gather of dV and volume update ────────────
    _gather_apply!(state, edge_vol, ws, true)

    # ── Phase D: open boundary outflow ────────────────────────────────────
    if !isempty(state.ghost_edges)
        _apply_ghost_fluxes_sgs!(state, dt)
    end

    # ── Phase E: velocity ─────────────────────────────────────────────────
    # (WP4: `velocity = false` skips it; run_simulation! then computes it only
    # for the steps that are written or pushed to the visualiser — the result
    # depends only on the end-of-step state, so the output is unchanged.)
    velocity && _compute_velocity!(state)

    # ── Phase F: cell discharge vectors for vector friction (WP1) ─────────
    (vector_friction || state.q_centre_mode === :consistent) && _reconstruct_qvec!(state, true)
end

include(joinpath(@__DIR__, "surfacewater", "reference_steps.jl"))
include(joinpath(@__DIR__, "surfacewater", "limiter_stats.jl"))
include(joinpath(@__DIR__, "surfacewater", "kernels.jl"))
include(joinpath(@__DIR__, "surfacewater", "sgs_momentum.jl"))     # Track M: --sgs-momentum
include(joinpath(@__DIR__, "surfacewater", "eta_filter.jl"))
include(joinpath(@__DIR__, "surfacewater", "momentum_damping.jl"))
include(joinpath(@__DIR__, "surfacewater", "swe_reference.jl"))
include(joinpath(@__DIR__, "surfacewater", "reference_init.jl"))   # frozen initialise_flow_model (stage B)
include(joinpath(@__DIR__, "surfacewater", "std_device.jl"))
include(joinpath(@__DIR__, "surfacewater", "sgs_device.jl"))
include(joinpath(@__DIR__, "surfacewater", "device_run.jl"))
include(joinpath(@__DIR__, "boundaryinputs", "inputs_record.jl"))   # /inputs (output only)
include(joinpath(@__DIR__, "boundaryinputs", "source_dt.jl"))       # 0.28.0: --dt-source (source-aware Δt)

# ---------------------------------------------------------------------------
# Wetted-area saturation (for visualisation)
# ---------------------------------------------------------------------------

"""
    saturation_fraction(state) → Vector{Float64}

Return the fractional wetted area (0–1) for each cell.
For SGS this is meaningful sub-grid information.
For standard flow it is 1.0 wherever depth > 0.
"""
function saturation_fraction(state::FlowState)::Vector{Float64}
    n = length(state.cell_ids)
    sat = Vector{Float64}(undef, n)
    if isempty(state.sgs_tables)
        # Standard: binary wet/dry
        for i in 1:n
            sat[i] = state.water_depth[i] > 1e-4 ? 1.0 : 0.0
        end
    else
        for i in 1:n
            tbl    = state.sgs_tables[i]
            w_area = wetted_area_from_wse(tbl, wse_from_volume(tbl, state.volume[i]))
            sat[i] = tbl.cell_area > 0.0 ? clamp(w_area / tbl.cell_area, 0.0, 1.0) : 0.0
        end
    end
    return sat
end

# ---------------------------------------------------------------------------
# Simulation loop
# ---------------------------------------------------------------------------
"""
    _find_nearest_cell(mesh, lon, lat) → (index, cell_id, dist_m)

Return the index and ID of the mesh cell whose centre is closest to (lon, lat),
and the distance to it (m): the equirectangular distance about the point,
Δlon scaled by cos(lat) — the cell `FA.source_cell` gives (the first of equal
ones in both).

Until 0.26.0 the distance was in plain degrees, which stretches east–west
distances by 1/cos(lat) (1.74 at 55°N). On squares along the parallels and
meridians that picks the same cell (the nearest column and the nearest row
are found apart); on any other mesh (A5, hexagons, triangles, a grid in a
projected CRS) a centre to the north or south could win over a nearer one to
the east or west, and a source land in a neighbour of its cell.
"""
function _find_nearest_cell(mesh::AnyMesh, lon::Float64, lat::Float64)
    best_i  = 1
    best_d2 = Inf
    c2 = cosd(lat)^2
    for (i, c) in enumerate(mesh.cells)
        dlon = c.center_lon - lon
        dlat = c.center_lat - lat
        d2   = dlon^2 * c2 + dlat^2
        if d2 < best_d2
            best_d2 = d2
            best_i  = i
        end
    end
    dist_m = deg2rad(sqrt(best_d2)) * A5Grid._EARTH_R
    # Warn if the nearest cell is far from the requested point — likely outside the mesh
    if dist_m > 2000.0
        @warn "_find_nearest_cell: requested point (lon=$lon, lat=$lat) is $(round(dist_m/1000,digits=1)) km from nearest mesh cell. " *
              "Point may be outside the mesh AOI. Nearest cell: $(mesh.cells[best_i].id)"
    end
    return best_i, mesh.cells[best_i].id, dist_m
end

# ---------------------------------------------------------------------------
# Web globe viewers (--vis cesium|giro3d; visualisation/VisualisationServer.jl)
# ---------------------------------------------------------------------------

"""
    _web_vis_mesh(mesh, flow_method) → VisualisationServer.MeshPayload

The mesh for the web viewer, in the mesh's (simulation) cell order, with the
depth datum of `flow_method` (water level = datum + depth).
"""
function _web_vis_mesh(mesh::A5Mesh, flow_method::Symbol)
    elev = Float64.(get(mesh.static_vars, "elevation", [c.elevation for c in mesh.cells]))
    return VisualisationServer.encode_mesh(
        [c.boundary for c in mesh.cells], [c.id for c in mesh.cells], elev,
        VisualisationServer.depth_datum(flow_method, elev, mesh.static_vars);
        lon = [c.center_lon for c in mesh.cells], lat = [c.center_lat for c in mesh.cells])
end
# (a MeshData's polygons are already the payload's CSR arrays: the same payload)
function _web_vis_mesh(mesh::MeshData, flow_method::Symbol)
    elev = Float64.(get(mesh.static_vars, "elevation", [c.elevation for c in mesh.cells]))
    return VisualisationServer.encode_mesh_csr(
        mesh.ring_start, view(mesh.coords, 1, :), view(mesh.coords, 2, :), mesh.cell_id, elev,
        VisualisationServer.depth_datum(flow_method, elev, mesh.static_vars);
        lon = mesh.center[1, :], lat = mesh.center[2, :])
end

"""
    _apply_sources_post!(state, rainfall_rate, sources, t, dt, sgs; rainfall, rain_area)

The sources of a step under `--source-order post`: added after the step's
flux update (as if with it, from the same levels) rather than before the face
fluxes are computed, and the depth of the cells they touch brought up to date.

Added before, a point source of discharge Q raises its cell by Q·Δt/a just
before the fluxes see it, and the outflow takes it back within the step: the
level the faces see sits Q·Δt/a above the level stored at the end of the step,
so it moves with Δt itself. Where Q·Δt/a is large (an inflow into one channel
cell: ≈ 2.4 m a step on 22 m Carlisle meshes) the adaptive Δt, which follows
those levels, and the levels feed back on each other and the cell's gravity
mode grows; it seeded the SGS checkerboard on every mesh family
(HYDRAULICS §15.15). Added after, the faces see the level after the whole of
the previous step, which at equilibrium does not depend on Δt.
"""
function _apply_sources_post!(state::FlowState, rainfall_rate::Float64, sources, t::Float64,
                              dt::Float64, sgs::Bool; rainfall = nothing,
                              rain_area::AbstractVector{Float64} = state.cell_area)
    if rainfall_rate > 0.0                    # (rain_area: 0 on inert cells, rain_cell_area)
        for i in eachindex(state.cell_ids)
            state.volume[i] += rainfall_rate * dt * rain_area[i]
            _sync_cell_depth!(state, i, sgs)
        end
    end
    if rainfall !== nothing                   # 0.11.2: time-varying rain (boundaryinputs/rainfall.jl)
        _apply_rain!(state, rainfall, t, dt, rain_area)
        for i in eachindex(state.cell_ids)
            _sync_cell_depth!(state, i, sgs)
        end
    end
    for src in sources
        apply_source!(state, src, t, dt)
        hasproperty(src, :cell_index) && _sync_cell_depth!(state, src.cell_index, sgs)
    end
    return nothing
end

"""
    _add_sources!(state, rainfall_rate, sources, t, dt; rainfall, rain_area)

The step's uniform rain, time-varying rain and point sources over [t, t + dt],
added to `state.volume` (depths not synced): `--source-order pre` before the
step, and (into zeroed volumes) the per-cell dose of `--source-order mid` on SWE.
"""
function _add_sources!(state::FlowState, rainfall_rate::Float64, sources, t::Float64, dt::Float64;
                       rainfall = nothing, rain_area::AbstractVector{Float64} = state.cell_area)
    # Uniform rainfall (none on inert cells: rain_area)
    if rainfall_rate > 0.0
        for i in eachindex(state.cell_ids)
            state.volume[i] += rainfall_rate * dt * rain_area[i]
        end
    end
    rainfall === nothing || _apply_rain!(state, rainfall, t, dt, rain_area)
    # AbstractSource dispatch (InjectionPoint, RainPoint, InflowPoint, ...)
    for src in sources
        apply_source!(state, src, t, dt)
    end
    return nothing
end

"""
    _MidSources(state, rainfall_rate, sources, t, dt, sgs, rainfall, rain_area)()

`--source-order mid` on the host (standard flow, SGS): the step's sources,
applied by `step_standard!` / `step_sgs!` after the face fluxes and before the
positivity limit, with the dosed cells' depths synced (`_apply_sources_post!`).
A callable struct rather than a closure: a closure over the run loop's `t` and
`dt` would box them.
"""
struct _MidSources{S,R}
    state::FlowState
    rainfall_rate::Float64
    sources::S
    t::Float64
    dt::Float64
    sgs::Bool
    rainfall::R
    rain_area::Vector{Float64}
end
(m::_MidSources)() = _apply_sources_post!(m.state, m.rainfall_rate, m.sources, m.t, m.dt, m.sgs;
                                          rainfall = m.rainfall, rain_area = m.rain_area)

"`--source-order mid` on a device (standard flow, SGS): `_MidSources` for `_device_step!`; the gather syncs every depth."
struct _MidDeviceSources{D,S,R}
    dev::D
    rainfall_rate::Float64
    sources::S
    t::Float64
    dt::Float64
    rainfall::R
end
(m::_MidDeviceSources)() = _device_sources!(m.dev, m.rainfall_rate, m.sources, m.t, m.dt; rainfall = m.rainfall)

"The depth of cell `i` from its volume (SGS: through its table; else V/A, as the step's gather)."
@inline function _sync_cell_depth!(state::FlowState, i::Int, sgs::Bool)
    if sgs
        tbl = state.sgs_tables[i]
        state.water_depth[i] = isnan(tbl.z_min) ? 0.0 :
                               max(0.0, wse_from_volume(tbl, state.volume[i]) - tbl.z_min)
    else
        A = state.cell_area[i]
        A > 0.0 && (state.water_depth[i] = state.volume[i] / A)
    end
    return nothing
end

"""
    _web_vis_frame(state[, names]) → Dict

Frame variables for the web viewer: names as in the output file, simulation
cell order; `names` (`VisualisationServer.live_vars`: on large meshes depth
and speed only) picks them, so the wetted fraction is computed only when sent.
"""
function _web_vis_frame(state::FlowState, names = VisualisationServer.LIVE_VARS)
    d = Dict{String,Vector{Float64}}()
    for n in names
        d[n] = n == "water_depth" ? state.water_depth : n == "velocity" ? state.velocity :
               n == "vel_u" ? state.vel_u : n == "vel_v" ? state.vel_v :
               n == "saturation" ? saturation_fraction(state) : error("no live variable $n")
    end
    return d
end

"""
    _web_vis_push!(vis, state, t, dev, use_swe, stage; synced = false, velocity = false)

A live frame for the web viewer (`VisualisationServer.wants_frame` said so):
on a device only what the viewer reads (`_device_sync_vis!`, unless the step
synced the host anyway: `synced`), the cell speeds, `push_frame!` of
`live_vars`, and the cost of it all reported (`frame_cost!`) so that frames
come at most as often as keeps the viewer within its share of wall time.
`velocity`: the step computed the speeds already. Results are untouched: the
device state is only read, and the speeds are diagnostics.
"""
function _web_vis_push!(vis, state::FlowState, t::Float64, dev, use_swe::Bool, stage::AbstractDict;
                        synced::Bool = false, velocity::Bool = false)
    t0 = time()
    dev === nothing || synced || _device_sync_vis!(dev, state, stage)
    velocity || (use_swe ? _swe_velocity!(state) : _compute_velocity!(state))
    VisualisationServer.push_frame!(vis, t, _web_vis_frame(state, VisualisationServer.live_vars(vis)))
    VisualisationServer.frame_cost!(vis, time() - t0)
    return nothing
end

# ---------------------------------------------------------------------------
# Checkpoint/restart: the state that carries from one step to the next
# (projectinstructions/FloodA5_Checkpoint_Design_2026-12.md §1)
# ---------------------------------------------------------------------------

# the raw statistics accumulator (HZ.StatsAccumulator): every field that
# changes, copied — the latest frame's duration weight is still pending, so
# the written /statistics (which add it provisionally) cannot rebuild it
function _stats_raw(a)
    a === nothing && return nothing
    return (n = a.n, hazards = a.hazards, flood_depth = a.p.flood_depth, nf = a.nf, t1 = a.t1, t2 = a.t2,
            pending = copy(a.pending), md = copy(a.md), tmax = copy(a.tmax), tfirst = copy(a.tfirst),
            dur = copy(a.dur), have_v = a.have_v, mv = copy(a.mv), mdv = copy(a.mdv), mar = copy(a.mar),
            mhr = copy(a.mhr), mhd = copy(a.mhd))
end

function _stats_from_raw(r, flood_depth::Float64)
    r === nothing && return nothing
    isequal(r.flood_depth, flood_depth) ||
        throw(ArgumentError("checkpoint statistics: flood depth $(r.flood_depth) m, the run's $flood_depth m"))
    a = HZ.StatsAccumulator(r.n, HZ.HazardParams(flood_depth = flood_depth); hazards = r.hazards)
    a.nf = r.nf; a.t1 = r.t1; a.t2 = r.t2; a.have_v = r.have_v
    a.pending = BitVector(r.pending)
    a.md = copy(r.md); a.tmax = copy(r.tmax); a.tfirst = copy(r.tfirst)
    a.dur = Vector{Float64}(r.dur)          # (Float32 in checkpoints up to 0.26.0: exact in Float64)
    a.mv = copy(r.mv); a.mdv = copy(r.mdv); a.mar = copy(r.mar); a.mhr = copy(r.mhr); a.mhd = copy(r.mhd)
    return a
end

"""
    _snapshot_state(state, dev, loop, output) → NamedTuple

Everything a run carries from the end of one step to the next — with it,
`_restore_state!` and `run_simulation!(…; resume)` continue a run bit for bit
(checkpoint/restart design §1). Copies, in simulation cell order, Float64 (a
Float32 device run's values are exact in them). `dev`: the `DeviceRun` or
`nothing` (CPU); a device is synced first (`_device_sync_ckpt!`). `loop`:
`(t, step, vol_applied, vol_initial, flow_model)` of `run_simulation!`.
`output`: a `SimOutput` or `nothing`.

Fields: `t`, `step`, `vol_applied` (Σ source volumes the steps added),
`vol_initial` (the water at t = 0: start depth), `flow_model` (:standard |
:sgs | :swe), `precision` (the solver's float type), `vol_removed`, the cell
arrays `volume`, `water_depth` (Δt is computed from the end-of-step depth,
which is not always V/A: design §1.2), `qvec_u`, `qvec_v`, the ghost edges'
`ghost_flux_prev` and `ghost_is_Q`, and per flow model:
  - standard: `flux` (edge momentum, m²/s);
  - sgs: `flux_Q` (m³/s) and `face_A` (the faces' flow areas of the last
    step, which set the next Δt); under `--sgs-momentum advection` also
    `wet_cx`, `wet_cy` (the cells' wet centroids at the last step's start,
    which its Δt reads: `_sgs_mom_speed_k`; 0.22.0), and under
    `--sgs-mom-dt area` `face_Astar` (the faces' flow areas of the last
    step's pass A0, which that Δt reads instead of `face_A`; 0.23.0);
  - swe: `clamp_vol` (volume added by clamping, per cell);
and `output` (`nothing` without one): `frame_count`, `last_write_t` (the
next frame is due at the next multiple of `output_interval` after it:
`_interval_due`, which needs no other state), `edge_series`, `last_stats_t`,
`output_interval`, `stats_interval`, `flood_depth` and `stats`, the raw
statistics accumulator (`_stats_raw`; `nothing` before the first state),
and `inputs`, the `/inputs/applied` ledger (`_ledger_raw`: the volumes
applied since the last frame and the totals up to it; `nothing` without
one).

Any new state that carries from step to step goes in here and in
`_restore_state!` (test/test_checkpoint.jl checks the round trip).
"""
function _snapshot_state(state::FlowState, dev, loop::NamedTuple, output::Union{SimOutput,Nothing})
    dev === nothing || _device_sync_ckpt!(dev, state)
    fm = loop.flow_model
    fm in (:standard, :sgs, :swe) || throw(ArgumentError("unknown flow model :$fm"))
    G = state.ghost_edges
    ne = state.edges.n_edges
    common = (t = Float64(loop.t), step = Int(loop.step), vol_applied = Float64(loop.vol_applied),
              vol_initial = Float64(loop.vol_initial), flow_model = fm,
              precision = dev === nothing ? Float64 : _precision(dev.be),
              vol_removed = state.vol_removed,
              volume = copy(state.volume), water_depth = copy(state.water_depth),
              qvec_u = copy(state.qvec_u), qvec_v = copy(state.qvec_v),
              ghost_flux_prev = Float64[g.flux_prev for g in G], ghost_is_Q = Bool[g.is_Q_flux for g in G])
    # SGS before its first step: no face areas yet (zeros, as _workspace! makes them)
    nc = length(state.cell_ids)
    # (advection: the wet centroids too; before the first step zeros, as _workspace! makes them)
    wet = fm === :sgs && state.sgs_mom !== nothing ?
          (wet_cx = length(state.ws.wcx) == nc ? copy(state.ws.wcx) : zeros(nc),
           wet_cy = length(state.ws.wcy) == nc ? copy(state.ws.wcy) : zeros(nc)) : (;)
    # (--sgs-mom-dt area: the flow areas A* its Δt reads, 0.23.0)
    fm === :sgs && state.sgs_mom !== nothing && state.sgs_mom.dt_area &&
        (wet = merge(wet, (face_Astar = copy(state.sgs_mom.Astar),)))
    model = fm === :standard ? (flux = copy(state.edges.flux),) :
            fm === :sgs ? merge((flux_Q = copy(state.edges.flux_Q),
                                 face_A = length(state.ws.face_A) == ne ? copy(state.ws.face_A) : zeros(ne)), wet) :
            (clamp_vol = copy(state.swe.clamp_vol),)
    out = output === nothing ? nothing :
          (frame_count = output.frame_count, last_write_t = output.last_write_t,
           edge_series = output.edge_series, last_stats_t = output.last_stats_t,
           output_interval = output.output_interval, stats_interval = output.stats_interval,
           flood_depth = output.flood_depth, stats = _stats_raw(output.stats),
           inputs = _ledger_raw(output.ledger))
    return merge(common, model, (output = out,))
end

function _ckpt_copy!(dst::AbstractVector, src::AbstractVector, name::Symbol)
    length(dst) == length(src) ||
        throw(DimensionMismatch("checkpoint $name: $(length(src)) values, the state has $(length(dst))"))
    copyto!(dst, src)
    return dst
end

"""
    _restore_state!(state, output, snap) → (t, step, vol_applied)

Put the snapshot `snap` (`_snapshot_state`) into `state` — a state set up as
the run that took it was (`initialise_flow_model` and the same set-up: mesh,
cell order, options, boundary conditions), before any step — and, unless
`output` is `nothing`, the output position and the statistics into `output`
(a `SimOutput` with the run's interval, statistics interval and flood
depth). Returns the `resume` argument of `run_simulation!`.

SGS: `_workspace!` zero-fills the face flow areas (and the wet centroids)
when it sizes the workspace, so it runs first and `face_A` (and, for an
advection run, `wet_cx`, `wet_cy`; a snapshot without them, from before
0.22.0, leaves them zero; and under `--sgs-mom-dt area`, `face_Astar` into
`sgs_mom.Astar`, 0.23.0) is copied in after it; and
`_cfl_dt_local` uses the faces only once the cell → edge index exists, which
a run builds in its first step, so it is built here (`_cell_csr!`) — without
either, the first Δt after a restart would differ. The active-edge set starts
again from a full pass (`ws.ready = false`; results do not depend on it).
"""
function _restore_state!(state::FlowState, output::Union{SimOutput,Nothing}, snap::NamedTuple)
    fm = snap.flow_model
    if fm === :sgs
        isempty(state.sgs_tables) && throw(ArgumentError("an SGS checkpoint needs a state with SGS tables"))
    elseif fm === :swe
        state.swe === nothing && throw(ArgumentError("an SWE checkpoint needs a state set up for --flow-model swe"))
    elseif fm !== :standard
        throw(ArgumentError("unknown flow model :$fm"))
    end
    _ckpt_copy!(state.volume, snap.volume, :volume)
    _ckpt_copy!(state.water_depth, snap.water_depth, :water_depth)
    _ckpt_copy!(state.qvec_u, snap.qvec_u, :qvec_u)
    _ckpt_copy!(state.qvec_v, snap.qvec_v, :qvec_v)
    G = state.ghost_edges
    length(G) == length(snap.ghost_flux_prev) == length(snap.ghost_is_Q) ||
        throw(DimensionMismatch("checkpoint: $(length(snap.ghost_flux_prev)) ghost edges, the state has $(length(G))"))
    for (k, g) in enumerate(G)
        g.flux_prev = snap.ghost_flux_prev[k]
        g.is_Q_flux = snap.ghost_is_Q[k]
    end
    state.vol_removed = snap.vol_removed
    ws = _workspace!(state)
    ws.ready = false                                     # the active-edge set: a full pass first
    if fm === :standard
        _ckpt_copy!(state.edges.flux, snap.flux, :flux)
    elseif fm === :sgs
        _ckpt_copy!(state.edges.flux_Q, snap.flux_Q, :flux_Q)
        _ckpt_copy!(ws.face_A, snap.face_A, :face_A)     # after _workspace! (it zero-fills them)
        if haskey(snap, :wet_cx)                         # advection: its Δt reads them (0.22.0)
            _ckpt_copy!(ws.wcx, snap.wet_cx, :wet_cx); _ckpt_copy!(ws.wcy, snap.wet_cy, :wet_cy)
        end
        sm = state.sgs_mom                               # --sgs-mom-dt area (0.23.0)
        if sm !== nothing && sm.dt_area
            haskey(snap, :face_Astar) ||
                throw(ArgumentError("the checkpoint has no face_Astar, which --sgs-mom-dt area reads " *
                                    "(it was written by a run without it)"))
            _ckpt_copy!(sm.Astar, snap.face_Astar, :face_Astar)
        end
        _cell_csr!(state, ws)                           # the first Δt reads the faces through it
    else
        _ckpt_copy!(state.swe.clamp_vol, snap.clamp_vol, :clamp_vol)
    end
    if output !== nothing && snap.output !== nothing
        o = snap.output
        output.frame_count  = o.frame_count
        output.last_write_t = o.last_write_t
        output.edge_series  = o.edge_series
        output.last_stats_t = o.last_stats_t
        output.stats        = _stats_from_raw(o.stats, output.flood_depth)
        # (a snapshot before /inputs/applied, 0.19.x: none — rows start at t0)
        output.ledger       = _ledger_from_raw(get(o, :inputs, nothing))
    end
    return (t = snap.t, step = snap.step, vol_applied = snap.vol_applied)
end

# The checkpoint callback's argument: takes the snapshot when called (a
# struct, not a closure: a closure over the loop's t would box it)
struct _SnapshotTaker{D}
    state  :: FlowState
    dev    :: D
    loop   :: NamedTuple
    output :: SimOutput
end
(s::_SnapshotTaker)() = _snapshot_state(s.state, s.dev, s.loop, s.output)

# --- checkpoint files: the mesh a checkpoint belongs to (FO.write_checkpoint's /mesh_ref)

"CRC32c over every SGS table (cell order; `0` without tables)."
function _sgs_tables_crc(tables::AbstractVector{SGSTable})
    c = 0x00000000
    for tb in tables, fld in fieldnames(SGSTable)
        c = FO.crc32c_array(getfield(tb, fld), c)
    end
    return c
end

"""
    _geometry_id(state) → (geometry_id, sgs_tables_crc)

The identity of the mesh as the solver uses it, in simulation cell order
(checkpoint design §2.2): CRC32c over the cell ids, bed elevations and
areas, the edges' cells, widths, lengths and sills, the ghost edges' cells
and sills, and the SGS tables (`_sgs_tables_crc`). 8 hex digits each. A
restart refuses a checkpoint whose `geometry_id` differs from the state's.
"""
function _geometry_id(state::FlowState)
    c = 0x00000000
    for id in state.cell_ids
        c = FO.crc32c_string(id, c); c = FO.crc32c_string("\0", c)
    end
    e = state.edges
    for v in (state.elevation, state.cell_area, e.cell_i, e.cell_j, e.width, e.L, e.sill,
              Int[g.cell_index for g in state.ghost_edges], Float64[g.sill for g in state.ghost_edges])
        c = FO.crc32c_array(v, c)
    end
    s = _sgs_tables_crc(state.sgs_tables)
    return (geometry_id = FO.crc_hex(FO.crc32c_array(s, c)), sgs_tables_crc = FO.crc_hex(s))
end

"""
    _prepared_mesh_id(prep_record) → String or nothing

The identity of the prepared mesh a run used (fast start-up stage C; the
record of `prepared_mesh_for_run`, as `/run` `prep_*` has it): the SHA-256
(hex) of its key — the mesh file's SHA-256, the builder digest and the
variant —, or `nothing` when the run used none (`--no-prep`) or the key is
incomplete. Recorded in a checkpoint's `/mesh_ref`; a restart whose
prepared mesh differs warns (the geometry is compared by `geometry_id`).
"""
function _prepared_mesh_id(rec::AbstractDict)
    String(get(rec, "status", "off")) == "off" && return nothing
    parts = [String(get(rec, k, "")) for k in ("mesh_sha256", "builder_digest", "variant")]
    any(isempty, parts) && return nothing
    return bytes2hex(FO.SHA.sha256(join(parts, "\n")))
end

"""
    _ckpt_mesh_ref(state, mesh; mesh_path, cell_order, cell_perm, output_path,
                   prepared_mesh_id) → Dict

The `/mesh_ref` attributes of a checkpoint (FO.write_checkpoint), worked out
once per run: where the mesh is — `kind` "parquet" (`mesh_path`, a
GeoParquet file holding exactly the run's mesh, with its `sha256`), else
"output" (the run's output, which embeds it) or "unsaved" — and its
identity: `id_scheme`, `n_cells`, `n_edges`, `n_ghost`, `cell_order`,
`perm_crc` (CRC32c of the simulation → file permutation as Int64; empty =
file order), `geometry_id` and `sgs_tables_crc` (`_geometry_id`), and
`prepared_mesh_id` when given. `mesh`: the mesh in simulation order.
"""
function _ckpt_mesh_ref(state::FlowState, mesh::AnyMesh; mesh_path = nothing, cell_order = :spatial,
                        cell_perm::AbstractVector{<:Integer} = Int[], output_path = nothing,
                        prepared_mesh_id = nothing)
    r = Dict{String,Any}()
    if mesh_path isa AbstractString && endswith(lowercase(mesh_path), ".parquet") && isfile(mesh_path)
        r["kind"] = "parquet"; r["path"] = abspath(mesh_path); r["sha256"] = FO.sha256_file(mesh_path)
    elseif output_path isa AbstractString && !isempty(output_path)
        r["kind"] = "output"; r["path"] = abspath(output_path)
    else
        r["kind"] = "unsaved"
    end
    prepared_mesh_id === nothing || (r["prepared_mesh_id"] = string(prepared_mesh_id))
    r["id_scheme"] = string(mesh.id_scheme)
    r["n_cells"] = length(state.cell_ids)
    r["n_edges"] = state.edges.n_edges
    r["n_ghost"] = length(state.ghost_edges)
    r["cell_order"] = string(cell_order)
    r["perm_crc"] = FO.crc_hex(FO.crc32c_array(Vector{Int64}(cell_perm)))
    g = _geometry_id(state)
    r["geometry_id"] = g.geometry_id
    r["sgs_tables_crc"] = g.sgs_tables_crc
    return r
end

# --- checkpoint triggers: --checkpoint-every, --checkpoint-at, --checkpoint-path
# (checkpoint design §2.3, §2.4, §3.1; docs/USER_GUIDE.md §4.6a)

const _CKPT_UNITS = Dict('s' => 1.0, 'm' => 60.0, 'h' => 3600.0, 'd' => 86400.0)

"""
    _ckpt_duration(x; units = "smh", what = "--checkpoint-every") → Float64

A time in seconds from a number (seconds) or a string `N[s|m|h|d]` (`90`,
`90s`, `30m`, `1.5h`, `2d`; the units allowed are `units`). Must be finite
and > 0; otherwise an `ArgumentError` naming `what`.
"""
function _ckpt_duration(x::Real; units::AbstractString = "smh", what::AbstractString = "--checkpoint-every")
    v = Float64(x)
    (isfinite(v) && v > 0) || throw(ArgumentError("$what: $x is not a time > 0"))
    return v
end
function _ckpt_duration(x::AbstractString; units::AbstractString = "smh", what::AbstractString = "--checkpoint-every")
    s = strip(x)
    isempty(s) && throw(ArgumentError("$what: an empty time"))
    f = 1.0
    if isletter(last(s))
        u = last(s)
        u in units || throw(ArgumentError("$what: \"$x\": the unit must be one of " *
                                          join(collect(units), ", ") * " (seconds, minutes, hours" *
                                          (occursin('d', units) ? ", days)" : ")")))
        f = _CKPT_UNITS[u]
        s = strip(s[1:prevind(s, lastindex(s))])
    end
    v = tryparse(Float64, s)
    v === nothing && throw(ArgumentError("$what: \"$x\" is not a time (N, Ns, Nm, Nh" *
                                         (occursin('d', units) ? ", Nd)" : ")")))
    return _ckpt_duration(v * f; what)
end

"""
    _ckpt_times(x) → Vector{Float64}

`--checkpoint-at`'s simulation times, in seconds, ascending and without
repeats: a string `T1,T2,…` (each `N[s|m|h|d]`) or numbers (seconds).
"""
_ckpt_times(::Nothing) = Float64[]
_ckpt_times(x::Real) = _ckpt_times([x])
_ckpt_times(x::AbstractString) =
    _ckpt_times([_ckpt_duration(p; units = "smhd", what = "--checkpoint-at")
                 for p in split(x, ',') if !isempty(strip(p))])
_ckpt_times(x::AbstractVector) =
    sort!(unique!(Float64[x_ isa AbstractString ? _ckpt_duration(x_; units = "smhd", what = "--checkpoint-at") :
                          _ckpt_duration(x_; what = "--checkpoint-at") for x_ in x]))

"""
    _ckpt_time_tag(T) → String

The requested time in a `--checkpoint-at` file name, in seconds: whole
seconds zero-padded to 6 digits (`3600` → `"003600"`; more digits when
needed), a fraction kept to the microsecond (`90.5` → `"000090.5"`).
"""
function _ckpt_time_tag(T::Real)
    Tr = round(Float64(T); digits = 6)
    ip = floor(Int, Tr)
    fd = round(Int, (Tr - ip) * 1_000_000)
    fd == 1_000_000 && (ip += 1; fd = 0)
    tag = lpad(string(ip), 6, '0')
    return fd == 0 ? tag : tag * "." * rstrip(lpad(string(fd), 6, '0'), '0')
end

"The stem of a checkpoint path: without `.ckpt.h5`, or else without `.h5`."
function _ckpt_stem(p::AbstractString)
    lp = lowercase(p)
    endswith(lp, ".ckpt.h5") && return String(p[1:end-8])
    endswith(lp, ".h5") && return String(p[1:end-3])
    return String(p)
end

"""
    _ckpt_paths(; every, at, checkpoint_path, output_path) → (every_path, at_paths)

Where the checkpoints go (design §2.4). `--checkpoint-every`: one file,
`--checkpoint-path P` (default `<output stem>.ckpt.h5`). `--checkpoint-at`:
a file per requested time `<stem>_t<time>s.ckpt.h5` (`_ckpt_time_tag`), the
stem `P` without `.ckpt.h5` (default the output's stem). Refuses
(`ArgumentError`) a path equal to the output or to one of `inputs` (the
run's input files), two writes to one file, and no `--output` without
`--checkpoint-path`.
"""
function _ckpt_paths(; every, at::AbstractVector{Float64}, checkpoint_path, output_path,
                     inputs = String[])
    (every === nothing && isempty(at)) && return ("", String[])
    if checkpoint_path === nothing
        output_path === nothing &&
            throw(ArgumentError("--checkpoint-every / --checkpoint-at without --output need --checkpoint-path"))
        stem = splitext(output_path)[1]
        every_path = stem * ".ckpt.h5"
    else
        isempty(strip(checkpoint_path)) && throw(ArgumentError("--checkpoint-path: an empty path"))
        stem = _ckpt_stem(checkpoint_path)
        every_path = String(checkpoint_path)
    end
    every_path = every === nothing ? "" : abspath(every_path)
    at_paths = [abspath(stem * "_t" * _ckpt_time_tag(T) * "s.ckpt.h5") for T in at]
    key(p) = Sys.iswindows() ? lowercase(normpath(p)) : normpath(p)
    mine = filter(!isempty, [every_path; at_paths])
    if output_path !== nothing
        o = key(abspath(output_path))
        any(p -> key(p) == o, mine) &&
            throw(ArgumentError("a checkpoint would overwrite the output $output_path: " *
                                "give --checkpoint-path another file"))
    end
    for q in inputs
        k = key(abspath(q))
        any(p -> key(p) == k, mine) &&
            throw(ArgumentError("a checkpoint would overwrite the input file $q: give --checkpoint-path another file"))
    end
    length(unique(key.(mine))) == length(mine) ||
        throw(ArgumentError("two checkpoints would be written to one file: " * join(mine, ", ")))
    return (every_path, at_paths)
end

"""
    _new_run_uuid() → String

A random (version 4) UUID for a run's checkpoints, from SHA-256 of the
clock, the process and the host — not from the global RNG, which the run
must not move.
"""
function _new_run_uuid()
    h = FO.SHA.sha256(string(time_ns(), " ", getpid(), " ", gethostname(), " ",
                             objectid(Ref(0)), " ", Base.Libc.rand()))
    u = foldl((a, b) -> (a << 8) | UInt128(b), h[1:16]; init = UInt128(0))
    u = (u & 0xffffffffffff0fff3fffffffffffffff) | 0x00000000000040008000000000000000
    return string(Base.UUID(u))
end

"""
    _CheckpointPlan

The `checkpoint` callback of `run_simulation!` for `--checkpoint-every`
and `--checkpoint-at` (a struct, not a closure — CLAUDE.md gotcha 5). At
the end of each step it writes

- `every` (wall-clock seconds; `Inf`: off): one file `every_path`,
  overwritten (`kind = interval`, `sequence` 1, 2, …) once `every` has
  passed since the end of the previous write to it (the start of the time
  loop for the first, `_checkpoint_start!`); and after the last step
  (`final`) once more, `kind = end` — before the end-of-run frame;
- `at` (simulation times, ascending): at the end of the first step with
  t ≥ Tₖ, a file each (`at_paths[k]`, `kind = at`, `t_requested = Tₖ`).

It never changes the state or Δt (the step is not shortened to land on Tₖ).
A write that fails logs a warning and the run carries on. `files` keeps
each file's latest write (for the output's `/summary`).
"""
mutable struct _CheckpointPlan{C}
    every       :: Float64
    every_path  :: String
    at          :: Vector{Float64}
    at_paths    :: Vector{String}
    next_at     :: Int
    last_wall   :: Float64
    sequence    :: Int
    n_writes    :: Int
    n_failed    :: Int
    files       :: Vector{Dict{String,Any}}
    clock       :: C
    # what every file records (worked out once, at start-up)
    run             :: Dict{String,Any}
    inputs          :: Vector{NamedTuple}
    mesh_ref        :: Dict{String,Any}
    output_path     :: String
    run_uuid        :: String
    parent_state_id :: String
    # the sources, for /accounting vol_added and /sources (information only)
    sources       :: Vector{AbstractSource}
    rainfall_rate :: Float64
    rainfall      :: Union{AbstractRainfall,Nothing}
    cell_area     :: Vector{Float64}
    # a branch (--restart-mode branch): vol_added(t) = I(t) + vol_added_offset
    vol_added_offset :: Float64
    # the ghost edges' boundary conditions (BCType codes; /boundaries/ghost_bc)
    ghost_bc      :: Vector{UInt8}
end

function _CheckpointPlan(; every = nothing, every_path::AbstractString = "", at = Float64[],
                         at_paths = String[], clock = time, run = Dict{String,Any}(), inputs = NamedTuple[],
                         mesh_ref = Dict{String,Any}(), output_path = "", run_uuid = _new_run_uuid(),
                         parent_state_id = "", sources = AbstractSource[], rainfall_rate = 0.0,
                         rainfall = nothing, cell_area = Float64[], vol_added_offset = 0.0,
                         ghost_bc = UInt8[])
    length(at) == length(at_paths) || throw(ArgumentError("checkpoint plan: $(length(at)) times, $(length(at_paths)) paths"))
    return _CheckpointPlan(every === nothing ? Inf : Float64(every), String(every_path),
                           Vector{Float64}(at), Vector{String}(at_paths), 1, NaN, 0, 0, 0,
                           Dict{String,Any}[], clock, Dict{String,Any}(run), Vector{NamedTuple}(inputs),
                           Dict{String,Any}(mesh_ref), String(something(output_path, "")), String(run_uuid),
                           String(parent_state_id), Vector{AbstractSource}(sources), Float64(rainfall_rate),
                           rainfall, Vector{Float64}(cell_area), Float64(vol_added_offset),
                           Vector{UInt8}(ghost_bc))
end

_checkpoint_start!(cb, t, wall) = nothing
function _checkpoint_start!(p::_CheckpointPlan, t::Real, wall::Real)
    p.last_wall = Float64(wall)
    # (a continued run: the times it starts at or after are behind it)
    while p.next_at <= length(p.at) && t > 0 && p.at[p.next_at] <= t
        @info "Checkpoint at t = $(p.at[p.next_at]) s: the run starts at t = $t s, not written"
        p.next_at += 1
    end
    return nothing
end

function (p::_CheckpointPlan)(info::NamedTuple, take)
    due_every = isfinite(p.every) && (info.final || info.wall - p.last_wall >= p.every)
    due_at = p.next_at <= length(p.at) && info.t >= p.at[p.next_at]
    (due_every || due_at) || return nothing
    snap = take()
    while p.next_at <= length(p.at) && info.t >= p.at[p.next_at]
        _ckpt_write!(p, snap, :at, p.at_paths[p.next_at], 1, p.at[p.next_at])
        p.next_at += 1
    end
    if due_every
        p.sequence += 1
        _ckpt_write!(p, snap, info.final ? :end : :interval, p.every_path, p.sequence, NaN)
        p.last_wall = Float64(p.clock())            # the interval runs from the end of the write
    end
    return nothing
end

# /sources (information only): per source label, the volume it has given by t
function _ckpt_sources(p::_CheckpointPlan, t::Float64)
    d = Dict{String,Any}()
    vrain = p.rainfall_rate > 0 ? p.rainfall_rate * t * sum(a for a in p.cell_area if a > 0.0; init = 0.0) : 0.0
    p.rainfall === nothing || (vrain += rain_cumulative_volume(p.rainfall, p.cell_area, t))
    (p.rainfall_rate > 0 || p.rainfall !== nothing) && (d["rainfall"] = vrain)
    for src in p.sources
        k = String(source_label(src))
        length(d) >= 200 && !haskey(d, k) && (k = "other sources")
        d[k] = get(d, k, 0.0) + cumulative_volume(src, t)
    end
    return d
end

function _ckpt_write!(p::_CheckpointPlan, snap::NamedTuple, kind::Symbol, path::String, sequence::Int,
                      t_requested::Float64; stop::AbstractDict = Dict{String,Any}())
    w0 = time()
    try
        acc = Dict{String,Any}("vol_added" => total_cumulative_input(p.sources, p.rainfall_rate, p.cell_area,
                                                                    snap.t; rainfall = p.rainfall) +
                                              p.vol_added_offset)
        r = FO.write_checkpoint(path, snap; kind, sequence, t_requested, run = p.run, inputs = p.inputs,
                                mesh_ref = p.mesh_ref, output_path = p.output_path, accounting = acc,
                                sources = _ckpt_sources(p, snap.t), flooda5_version = FLOODA5_VERSION,
                                run_uuid = p.run_uuid, parent_state_id = p.parent_state_id,
                                ghost_bc = p.ghost_bc, stop)
        wall = time() - w0
        p.n_writes += 1
        rec = Dict{String,Any}("path" => path, "written_to" => r.path, "kind" => String(kind),
                               "sequence" => sequence, "t" => snap.t, "step" => snap.step,
                               "state_id" => r.state_id, "bytes" => r.bytes, "wall_s" => wall)
        kind === :at && (rec["t_requested"] = t_requested)
        kind === :stop && (rec["stop_reason"] = string(get(stop, "stop_reason", "")))
        k = findfirst(f -> f["path"] == path, p.files)
        k === nothing ? push!(p.files, rec) : (p.files[k] = rec)
        what = kind === :at ? "at, requested t = $(t_requested) s" :
               kind === :stop ? "the run stopped: $(get(stop, "stop_reason", ""))" :
               kind === :end ? "end of run, #$sequence" : "interval, #$sequence"
        mb = round(r.bytes / 2^20; digits = 2)
        @info "Checkpoint ($what): t = $(snap.t) s, step $(snap.step) → $(r.path)  ($mb MiB in " *
              "$(round(wall; digits = 2)) s)"
        kind === :end &&
            @info "  (an end-of-run checkpoint: its last step may have been shortened to end at " *
                  "--sim-duration, so a run extended from it can differ from a longer run)"
        return rec
    catch e
        e isa InterruptException && rethrow()
        p.n_failed += 1
        @warn "Checkpoint ($kind) at t = $(snap.t) s could not be written to $path" *
              (kind === :stop ? "" : "; the run carries on") exception = (e, catch_backtrace())
    end
    return nothing
end

# ---------------------------------------------------------------------------
# The divergence guard (audit WP B, agent-hub #37)
# ---------------------------------------------------------------------------

"""
    DivergenceError

A run the divergence guard stopped. Before it, a volume that was not a number
only put a ⚠ on the progress lines: the time step skips such cells
(`_cfl_dt_local`), so the run went on to its end and wrote frames of NaN.

- `reason`: `:nonfinite` — a cell's volume is NaN or ±Inf at the end of a
  step (tested every step, on any backend: `_all_finite`); `:dt_min` — the
  step chosen is shorter than `--dt-min` (tested before the step: the state
  is the previous step's, finite); `:swe_substeps` — an SWE step reached
  `--swe-max-substeps` sub-steps before its end (the state is part-way
  through the step).
- `step`, `t`, `dt`: the steps completed, the time of the state, and the
  length of the step that failed (or was refused).
- `cell`, `cell_id`: the first cell (simulation order; 0 and "" for none)
  the reason names, and `n_bad`, how many there are.
- `frame`: a frame of the state went to the output (its last frame; kept out
  of the run's statistics).
- `checkpoint`: the checkpoint of the state ("" for none) — kind `stop`,
  `<stem>_stop.ckpt.h5` beside the output (`_ckpt_stop_path`).

`showerror` prints `msg`, which says all of this.
"""
struct DivergenceError <: Exception
    reason     :: Symbol
    step       :: Int
    t          :: Float64
    dt         :: Float64
    cell       :: Int
    cell_id    :: String
    n_bad      :: Int
    frame      :: Bool
    checkpoint :: String
    msg        :: String
end
Base.showerror(io::IO, e::DivergenceError) = print(io, "DivergenceError: ", e.msg)

"""
    _StopCheckpoint(path, plan)

The checkpoint the divergence guard writes when it stops a run: its file and
`plan()`, the `_CheckpointPlan` that writes it — the run's own
(`--checkpoint-every`, `--checkpoint-at`) or one made only then, so that a run
that never stops pays nothing for it (a plan hashes the mesh file).
"""
struct _StopCheckpoint{F}
    path :: String
    plan :: F
end

"""
    _ckpt_stop_path(; checkpoint_path, output_path, taken = String[]) → String or nothing

Where the divergence guard's checkpoint goes: `<stem>_stop.ckpt.h5`, the stem
that of `--checkpoint-path` or else of the output (as the `--checkpoint-at`
files, `_ckpt_paths`). `nothing` — no checkpoint — without either, or when
the file is one of `taken` (the output, an input, another checkpoint).
"""
function _ckpt_stop_path(; checkpoint_path, output_path, taken = String[])
    (checkpoint_path === nothing && output_path === nothing) && return nothing
    stem = checkpoint_path !== nothing ? _ckpt_stem(checkpoint_path) : splitext(output_path)[1]
    p = abspath(stem * "_stop.ckpt.h5")
    key(q) = Sys.iswindows() ? lowercase(normpath(abspath(q))) : normpath(abspath(q))
    any(q -> key(q) == key(p), taken) && return nothing
    return p
end

"""
    _stop_plan_maker(state, mesh, run, run_inputs; mesh_path, cell_perm, embed_output,
                     prepared_mesh_id, kw...) → () → _CheckpointPlan

The plan of the divergence guard's checkpoint in a run without checkpoints of
its own, made when called (`_StopCheckpoint`): the mesh's identity and the
input files' checksums are worked out only then. A mesh the run generated
and did not save gives a checkpoint that can be read but not restarted
(`mesh_ref` kind `unsaved`). `kw`: the rest of `_CheckpointPlan`'s keywords.
"""
function _stop_plan_maker(state::FlowState, mesh::AnyMesh, run::AbstractDict, run_inputs;
                          mesh_path, cell_perm, embed_output, prepared_mesh_id, kw...)
    return function ()
        mref = _ckpt_mesh_ref(state, mesh; mesh_path, cell_order = isempty(cell_perm) ? :file : :spatial,
                              cell_perm, output_path = embed_output, prepared_mesh_id)
        mref["kind"] == "unsaved" &&
            @warn "The mesh of this run is not saved (no --meshout FILE.parquet, no mesh embedded in the " *
                  "output): the checkpoint of the stop can be read, not restarted"
        return _CheckpointPlan(; run, inputs = FO.input_records(run_inputs), mesh_ref = mref, kw...)
    end
end

"""
    _stopped_summary!(output, e, ckpt_plan; wall_simulation, wall_total)

The `/summary` of an output whose run the divergence guard stopped:
`completed` false, `stopped` (the reason), `stop_message`, `stop_step`,
`stop_t`, `stop_dt`, `stop_cell` (the first cell named, as numbered in the
output file; 0 for none), `stop_cell_id`, `stop_n_cells`, `stop_frame` (the
state is the last frame), `stop_checkpoint`. A summary that cannot be
written is a warning.
"""
function _stopped_summary!(output::SimOutput, e::DivergenceError, ckpt_plan; wall_simulation::Real,
                           wall_total::Real)
    output.enabled || return nothing
    try
        cell = e.cell > 0 && !isempty(output.perm) ? output.perm[e.cell] : e.cell
        FO.write_summary!(output.path, merge(Dict{String,Any}(
            "completed" => false, "stopped" => String(e.reason), "stop_message" => e.msg,
            "stop_step" => e.step, "stop_t" => e.t, "stop_dt" => e.dt, "stop_cell" => cell,
            "stop_cell_id" => e.cell_id, "stop_n_cells" => e.n_bad, "stop_frame" => e.frame,
            "stop_checkpoint" => e.checkpoint,
            "n_frames" => output.frame_count, "n_steps" => e.step,
            "wall_simulation_s" => Float64(wall_simulation), "wall_since_start_s" => Float64(wall_total)),
            ckpt_plan === nothing ? Dict{String,Any}() : _ckpt_summary(ckpt_plan)))
    catch err
        err isa InterruptException && rethrow()
        @warn "The summary of the stopped run could not be written to $(output.path)" exception =
            (err, catch_backtrace())
    end
    return nothing
end

# a cell for the guard's message: its index, id and centre, and where it is in the output
function _guard_cell_text(state::FlowState, output::SimOutput, i::Int)
    s = "cell $i (id $(state.cell_ids[i])"
    length(state.cell_lons) == length(state.cell_ids) &&
        (s *= ", lon $(round(state.cell_lons[i]; digits = 6)), lat $(round(state.cell_lats[i]; digits = 6))")
    isempty(output.perm) || (s *= "; cell $(output.perm[i]) of the output file")
    return s * ")"
end

"""
    _guard_stop!(reason, state, dev, output, stop_checkpoint, loop, dt; use_swe,
                 timing = nothing, detail = "")

The divergence guard's stop (never returns: throws `DivergenceError`). Brings
the host state up to date (`_device_sync_ckpt!`), finds what `reason` names
(`:nonfinite`: the first cell whose volume is not finite; `:dt_min`,
`:swe_substeps`: `detail` says what happened), takes the snapshot of the
state, writes a frame of it to the output (unless it has one at this time;
kept out of the statistics, so that they are the run's up to its last
step), the statistics so far, and the checkpoint (`stop_checkpoint`, a
`_StopCheckpoint` or `nothing`: kind `stop`, from the snapshot taken before
the frame — a `dt_min` stop's is the state a checkpoint between the steps
would hold, and `--restart` continues from it). A frame or checkpoint that
cannot be written is a warning: the error is thrown all the same. `loop`:
`(t, step, vol_applied, vol_initial, flow_model)` as `_snapshot_state` takes
it; `dt`: the length of the step that failed or was refused.
"""
function _guard_stop!(reason::Symbol, state::FlowState, dev, output::SimOutput, stop_checkpoint,
                      loop::NamedTuple, dt::Float64; use_swe::Bool, timing = nothing, detail::String = "")
    dev === nothing || _device_sync_ckpt!(dev, state)
    t = Float64(loop.t); step = Int(loop.step)
    cell = 0; n_bad = 0
    what = detail
    if reason === :nonfinite
        cell = something(findfirst(!isfinite, state.volume), 0)
        n_bad = count(!isfinite, state.volume)
        what = "the volume of $n_bad cell$(n_bad == 1 ? " is" : "s is") not finite after step $step " *
               "(t = $t s, Δt = $dt s)"
        cell > 0 && (what *= "; the first is $(_guard_cell_text(state, output, cell)): volume " *
                             "$(state.volume[cell]) m³, depth $(state.water_depth[cell]) m, bed " *
                             "$(state.elevation[cell]) m, area $(state.cell_area[cell]) m²")
    end
    @error "The run stops: $what"
    # the snapshot first (the output's position before the stop's frame), then
    # a frame of the state (the output's last) and the statistics so far
    snap = nothing
    if stop_checkpoint !== nothing
        try
            snap = _snapshot_state(state, dev, loop, output)
        catch e
            e isa InterruptException && rethrow()
            @warn "The state the run stopped at could not be copied for its checkpoint" exception =
                (e, catch_backtrace())
        end
    end
    frame = false
    if output.enabled && t > output.last_write_t
        try
            use_swe ? _swe_velocity!(state) : _compute_velocity!(state)
            _write_frame!(output, state, t; stats = false)
            frame = true
        catch e
            e isa InterruptException && rethrow()
            @warn "The frame of the state the run stopped at could not be written" exception = (e, catch_backtrace())
        end
    end
    try
        _write_statistics!(output)
    catch e
        e isa InterruptException && rethrow()
        @warn "The statistics could not be written" exception = (e, catch_backtrace())
    end
    # the checkpoint of the state
    ckpt = ""
    if snap !== nothing
        try
            stop = Dict{String,Any}("stop_reason" => String(reason), "stop_message" => what,
                                    "stop_cell" => cell, "stop_cell_id" => cell > 0 ? state.cell_ids[cell] : "",
                                    "stop_n_cells" => n_bad, "stop_dt" => dt)
            mkpath(dirname(stop_checkpoint.path))
            rec = _ckpt_write!(stop_checkpoint.plan(), snap, :stop, stop_checkpoint.path, 1, NaN; stop)
            rec === nothing || (ckpt = String(rec["written_to"]))
        catch e
            e isa InterruptException && rethrow()
            @warn "The checkpoint of the state the run stopped at could not be written" exception =
                (e, catch_backtrace())
        end
    end
    timing === nothing || (timing.n_steps = step)
    restartable = String(reason) in FO.CKPT_STOP_RESTARTABLE
    msg = what * "." *
          (frame ? " A frame of this state is the last of $(output.path) (frame $(output.frame_count))." :
           output.enabled ? " The output's last frame is at this time." : " No output file: no frame.") *
          (isempty(ckpt) ? " No checkpoint was written." :
           " Checkpoint of this state: $ckpt" *
           (restartable ? " (--restart continues from it)." : " (for inspection; it cannot be restarted)."))
    throw(DivergenceError(reason, step, t, dt, cell, cell > 0 ? state.cell_ids[cell] : "", n_bad, frame, ckpt, msg))
end

"The output's `/summary` entries of a run that wrote checkpoints."
_ckpt_summary(p::_CheckpointPlan) =
    Dict{String,Any}("checkpoint_writes" => p.n_writes, "checkpoint_failures" => p.n_failed,
                     "checkpoint_run_uuid" => p.run_uuid, "checkpoints" => JSON3.write(p.files))

include(joinpath(@__DIR__, "boundaryinputs", "restart.jl"))   # --restart (checkpoint design §3)

"""
    run_simulation!(state, mesh, sim_duration, dt_max, vis, vis_mode, output,
                    method, rainfall_rate, all_sources, default_bc_type)

Time-stepping loop.  Advances the model for `sim_duration` seconds using
adaptive dt (CFL-limited, capped at `dt_max`).

Water sources (`all_sources`) are applied before each flux step so injected
volume participates in that timestep's routing (`source_order = :pre`), or
with the flux update, after the step (`:post`, `_apply_sources_post!`; the
SGS default since 0.9.0). Open boundary outflow (Phase D) is applied after
routing.

Arguments
---------
  method           — `StandardFlow()` or `SGSFlow()`
  rainfall_rate    — uniform rainfall in m/s applied to every cell (default 0)
  rainfall         — time-varying rain (`AbstractRainfall`: `RainfallSeries`,
                     `RainfallGrid`; boundaryinputs/rainfall*.jl) or nothing
  all_sources      — `Vector{AbstractSource}`: InflowPoint, InjectionPoint,
                     RainPoint instances; all applied before flux routing
  default_bc_type  — `BCType` applied to boundary cells not covered by a
                     --bc-file segment (default: ZeroGradient)
  dt_source        — the source-aware bound on Δt (`--dt-source`; `:on`, the
                     default from 0.28.0, or `true`): Δt³ ≤ C²·ℓ²·A/(g·Q) for
                     a dry cell with point sources, C²·ℓ²/(g·r) for rain on
                     dry cells — the step whose own dose keeps the CFL
                     condition (boundaryinputs/source_dt.jl). Δt is chosen
                     before the step's sources are added and a dry cell sets
                     no limit; a wet cell is the CFL step's. `:strict`:
                     g·Δt²·(h₀ + ρ·Δt) ≤ C²·ℓ² in every source cell, wet ones
                     too (shorter steps all through an event). `:off` or
                     `false`: the step before 0.28.0.
  info_steps       — steps between the progress lines (mass balance) and the
                     source check (`--info-steps`; default 1000, was 50 and
                     500). Log only: a device run syncs the host for them, so
                     fewer lines also save time, but results do not change.

Checkpoint/restart (projectinstructions/FloodA5_Checkpoint_Design_2026-12.md)
-----------------------------------------------------------------------------
  resume           — `nothing` (start at t = 0), or `(t, step, vol_applied)`
                     from `_restore_state!`: continue a run whose state was
                     restored into `state` (and `output`) — bit for bit, as it
                     would have gone on. The start-depth frame is not written.
  checkpoint       — `nothing`, or a callback `checkpoint(info, take)` called
                     at the end of every step, after its frame and statistics,
                     with `info = (t, step, wall = clock(), final = false)`;
                     `take()` returns the snapshot (`_snapshot_state`; a device
                     run is synced for it). It is called once more after the
                     last step with `final = true` — before the end-of-run
                     frame and statistics, which exist only because the run
                     stopped. It must not change the state: checkpoints never
                     change Δt. Before the first step `_checkpoint_start!(
                     checkpoint, t, clock())` is called (a no-op unless a
                     method is defined: `_CheckpointPlan` starts its
                     wall-clock interval there).
  clock            — the wall clock `info.wall` reads (tests inject one).
  vol_added_offset — added to the exact input `total_cumulative_input(t)` in
                     the mass balance (log, `timing.vol_added`): a branch's
                     `vol_added(t0) − I_new(t0)` (`_restart_input_offset`;
                     0 otherwise).
  stop_checkpoint  — `nothing`, or the `_StopCheckpoint` the divergence guard
                     writes when it stops the run (below).

Divergence guard (audit WP B)
-----------------------------
At the end of every step the volumes are tested (`_all_finite`; a device: one
reduction). A volume that is NaN or ±Inf stops the run with a
`DivergenceError` naming the step, the time and the first such cell, after a
frame of the state has gone to the output and a checkpoint of it to
`stop_checkpoint` (`_guard_stop!`). The test only reads: a run it does not
stop is bit for bit the run without it.
  dt_min           — `--dt-min` (s; 0 = off, the default): a step chosen
                     shorter than this stops the run before it is taken
                     (`DivergenceError` `:dt_min`); the last step, shortened
                     to end at `sim_duration`, is exempt.
  swe_max_substeps — `--swe-max-substeps` (SWE): a step that needs more
                     sub-steps stops the run part-way through
                     (`SWESubstepLimit` → `DivergenceError` `:swe_substeps`).
                     Default `SWE_MAX_SUBSTEPS_DEFAULT`.

Backward compatibility
----------------------
`injection_points` and `rain_points` keyword arguments are still accepted
and appended to `all_sources` for callers that haven't been updated.
"""
function run_simulation!(state            :: FlowState,
                         mesh             :: AnyMesh,          # A5Mesh or MeshData (stage E)
                         sim_duration     :: Float64,
                         dt_max           :: Float64,
                         vis,
                         vis_mode         :: Symbol = :none,
                         output           :: SimOutput = SimOutput();
                         method           :: FlowMethod = StandardFlow(),
                         courant          :: Float64   = 0.7,
                         dt_floor         :: Symbol    = :none,
                         dt_source        :: Union{Bool,Symbol} = :on,
                         source_order     :: Symbol    = DEFAULT_SOURCE_ORDER,
                         rainfall_rate    :: Float64   = 0.0,
                         rainfall         :: Union{AbstractRainfall, Nothing} = nothing,
                         all_sources      :: Vector{<:AbstractSource} = AbstractSource[],
                         injection_points :: Vector{InjectionPoint} = InjectionPoint[],
                         rain_points      :: Vector{RainPoint}      = RainPoint[],
                         sgs_diag                                   = nothing,
                         timing           :: Union{TimingLog, Nothing} = nothing,
                         backend          :: ComputeBackend = CPUThreads(),
                         info_steps       :: Int = 1000,
                         vol_initial      :: Float64 = 0.0,
                         vol_added_offset :: Float64 = 0.0,
                         initial_frame    :: Bool    = false,
                         resume           :: Union{NamedTuple, Nothing} = nothing,
                         checkpoint                                 = nothing,
                         clock                                      = time,
                         inputs_meta                                = nothing,
                         stop_checkpoint                            = nothing,
                         dt_min           :: Float64 = 0.0,
                         swe_max_substeps :: Int     = SWE_MAX_SUBSTEPS_DEFAULT)
    info_steps >= 1 || throw(ArgumentError("info_steps must be ≥ 1 (got $info_steps)"))
    (isfinite(dt_min) && dt_min >= 0.0) || throw(ArgumentError("dt_min must be ≥ 0 s (got $dt_min)"))
    swe_max_substeps >= 1 || throw(ArgumentError("swe_max_substeps must be ≥ 1 (got $swe_max_substeps)"))
    dt_min <= dt_max || throw(ArgumentError("dt_min ($dt_min s) is above dt_max ($dt_max s)"))
    t     = resume === nothing ? 0.0 : Float64(resume.t)
    step  = resume === nothing ? 0 : Int(resume.step)
    step0 = step                                       # (a restart counts its steps from here)
    use_sgs = method isa SGSFlow
    use_swe = method isa SWEFlow
    source_order in (:pre, :mid, :post) ||
        throw(ArgumentError("source_order must be :pre, :mid or :post (got :$source_order)"))
    dt_floor in (:legacy, :none) ||
        throw(ArgumentError("dt_floor must be :legacy or :none (got :$dt_floor)"))
    use_swe && source_order === :post &&
        throw(ArgumentError("--source-order post is not available with --flow-model swe"))
    post_sources = source_order === :post
    mid_sources  = source_order === :mid
    swe_dose = nothing; swe_vbuf = nothing      # --source-order mid on SWE: the step's dose per cell

    # Merge legacy injection_points / rain_points into all_sources.
    # Callers that still pass the old keyword args continue to work unchanged.
    merged_sources = AbstractSource[all_sources..., injection_points..., rain_points...]

    # run_flood_model creates the output file (with the run record) before
    # calling here; a direct caller gets a fresh format-2 file with the mesh
    # only, rather than frames appended to whatever is at that path.
    if output.enabled && output.frame_count == 0 && !_fresh_output(output.path)
        mkpath(dirname(abspath(output.path)))
        _write_mesh_metadata!(output, mesh; state)
    end

    # 0.20.0: rain falls on the cells that are not inert (rain_cell_area: the
    # cell areas themselves on a mesh without inert cells), and is counted there
    rain_A = rain_cell_area(state, use_sgs)
    rainfall === nothing || rain_mask!(rainfall, rain_A)
    _warn_inert_sources(state, merged_sources, use_sgs)

    # The resolved inputs (/inputs; boundaryinputs/inputs_record.jl): the
    # ledger of what is applied (restored with the state, or new), and the
    # record of the sources, rain and boundaries, written once per output file
    # (output only: nothing here changes the state)
    _inputs_start!(output, state, mesh, vis, vis_mode, merged_sources, rainfall_rate, rainfall,
                   vol_added_offset, t, resume, inputs_meta; rain_area = rain_A)
    ledger = output.ledger                       # (nothing without an output)

    # --start-depth: the initial state is the first output frame (t = 0), so
    # cells wet from the start have their first flooding at t = 0
    if initial_frame && resume === nothing && output.enabled && output.frame_count == 0
        use_swe ? _swe_velocity!(state) : _compute_velocity!(state)
        _write_frame!(output, state, 0.0)
    end

    # WP5: on a device backend the state lives on the device during the run
    # (surfacewater/device_run.jl); `state` is brought up to date when read.
    t_wall0 = time()
    dev = backend isa CPUThreads ? nothing : DeviceRun(state, method, backend, merged_sources; rain_area = rain_A)
    dev !== nothing && LIMITER_STATS[] &&
        throw(ArgumentError("--limiter-stats is not available on a device backend"))
    vis_stage   = Dict{Symbol,Any}()     # host buffers of the web viewer's device reads (_device_sync_vis!)
    vol_applied = resume === nothing ? 0.0 : Float64(resume.vol_applied)   # accounting: Σ source volumes added
    flow_model  = use_swe ? :swe : use_sgs ? :sgs : :standard
    area_total  = sum(rain_A)
    rainfall === nothing || rain_reset!(rainfall)      # (device copies: uploaded at the first step)

    # ── Debug: pre-simulation state check ──────────────────────────────────
    n_inflow = count(s -> s isa InflowPoint,      merged_sources)
    n_inj    = count(s -> s isa InjectionPoint,   merged_sources)
    n_rp     = count(s -> s isa RainPoint,        merged_sources)
    n_ghost  = length(state.ghost_edges)
    n_open   = count(bc -> bc !== Closed, state.ghost_cell_bc)
    @info "Pre-sim check: n_cells=$(length(state.volume))  " *
          "initial_vol_sum=$(sum(state.volume))  " *
          "rainfall_rate=$rainfall_rate  " *
          "n_inflow=$n_inflow  n_injection=$n_inj  n_rainpoints=$n_rp  " *
          "ghost_edges=$n_ghost  open_bc=$n_open"
    # (the first 20: a .bci edge inflow is a source in each of its cells)
    for src in Iterators.take(merged_sources, 20)
        src isa RainPoint &&
            @info "  rain_point: idx=$(src.cell_index)  id=$(src.cell_id)  " *
                  "rate=$(src.rate_m3s) m3/s  " *
                  "valid_idx=$(1 <= src.cell_index <= length(state.volume))"
        src isa InflowPoint &&
            @info "  inflow: '$(src.label)'  idx=$(src.cell_index)  id=$(src.cell_id)"
    end
    length(merged_sources) > 20 && @info "  … $(length(merged_sources) - 20) more sources"
    n_src_log = 8      # the step lines below list the first n_src_log sources

    # Smallest step of the local-inertial models (`--dt-floor legacy`): 0.1 s,
    # scaled down with the smallest cell (hydraulic length ℓ = 4A/P) below 1 m
    # (0.10.0, F1; 0.1 s on every mesh with ℓ ≥ 1 m, as before). It holds Δt
    # above the CFL step wherever √(g h)·0.1 s > courant·min(ℓ, 1 m), i.e. in
    # water deeper than about 5 m on cells of 1 m or less at Courant 0.7: the
    # step then runs at a Courant number above the scheme's limit (0.707 on
    # squares, about 0.87 with the η filter), and deep water breaks into a
    # checkerboard (HYDRAULICS §5, §15.18). `--dt-floor none`: no floor.
    # (The floor's log counters below are not state: a restart starts them again.)
    dt_floor_s = dt_floor === :none || use_swe ? 0.0 :
                 0.1 * min(1.0, minimum((l for l in state.cell_length if isfinite(l) && l > 0); init = 1.0))
    floor_steps = 0; floor_courant = 0.0; floor_warned = false
    # The source-aware bound (`--dt-source on`, the default from 0.28.0;
    # boundaryinputs/source_dt.jl): Δt is chosen from the state before the
    # step's sources are added, and a dry cell sets no limit, so on a dry
    # domain the step was --dt-max long (100 m³/s: 6000 m³ into one cell in
    # 60 s). `on`: Δt³ ≤ C²·ℓ²·A/(g·Q) for a dry source cell, C²·ℓ²/(g·r) for
    # rain on dry cells (a wet cell is the CFL step's); `strict`: the dose on
    # top of the cell's depth, g·Δt²·(h₀ + ρ·Δt) ≤ C²·ℓ², in every source cell.
    # For every flow model and backend; the depths are read from the volume
    # at the start of the step (a device: gathered at the sources' cells).
    # Not state (its log counters below start again on a restart).
    dt_source_mode = _dt_source_mode(dt_source)
    src_bound = dt_source_mode === :off ? nothing :
                SourceDtBound(state, method, merged_sources, rain_A, rainfall_rate, rainfall; mode = dt_source_mode)
    src_depths = src_bound === nothing ? nothing :
                 dev === nothing ? SourceDepths(state.volume, state.cell_area, rain_A, src_bound.cell) :
                 SourceDepths(_dev_V(dev), _dev_A(dev), _dev_rain_A(dev), to_device(dev.be, src_bound.cell))
    src_steps = 0; src_dt_min = Inf
    # SWE sub-steps per step (log only, not state: a restart counts again)
    swe_sub_max = 0; swe_sub_max_t = 0.0; swe_sub_steps = 0
    # the time loop starts: a checkpoint plan starts its wall-clock interval here
    checkpoint === nothing || _checkpoint_start!(checkpoint, t, clock())
    while t < sim_duration
        # ── Pause polling ───────────────────────────────────────────────────
        if vis_mode === :makie && vis !== nothing
            while vis.paused[]
                sleep(0.05)
            end
        end

        # Adaptive dt
        dt_cfl = dev === nothing ? _cfl_dt(state, method; courant = courant) : _device_cfl(dev, courant)
        dt = min(dt_cfl, dt_max, sim_duration - t)
        if src_bound !== nothing             # what this step's sources add must fit the step
            dt_src = source_dt_bound(src_bound, merged_sources, rainfall_rate, rainfall, t, dt, courant, src_depths)
            if dt_src < dt
                dt = dt_src
                src_steps += 1; src_dt_min = min(src_dt_min, dt_src)
            end
        end
        dt = max(dt, dt_floor_s)             # R1: the reference solver keeps its CFL step (dt_floor_s = 0)
        if dt_floor_s > dt_cfl               # the floor overrides the CFL step (log only)
            floor_steps += 1
            c_eff = courant * dt_floor_s / dt_cfl
            floor_courant = max(floor_courant, c_eff)
            if !floor_warned
                floor_warned = true
                @warn "Δt held at its floor ($(round(dt_floor_s, sigdigits = 4)) s) above the CFL step " *
                      "($(round(dt_cfl, sigdigits = 4)) s) at t = $(round(t, digits = 1)) s: Courant number " *
                      "$(round(c_eff, digits = 3)) instead of $(courant). The local-inertial step is unstable " *
                      "above 0.707 on squares (about 0.87 with the η filter): deep water can break into a " *
                      "checkerboard. --dt-floor none keeps the CFL step (HYDRAULICS §5)."
            end
        end
        # ── Divergence guard: --dt-min (off at 0) ──
        # The step chosen above, before it is taken; the last step, shortened to
        # end at sim_duration, is exempt. Reads only.
        if dt < dt_min && dt < sim_duration - t
            by = src_bound !== nothing && dt < min(dt_cfl, dt_max) ? "the source-aware bound (--dt-source)" :
                 "the CFL condition (Δt_CFL = $(dt_cfl) s)"
            _guard_stop!(:dt_min, state, dev, output, stop_checkpoint,
                         (t = t, step = step, vol_applied = vol_applied, vol_initial = vol_initial,
                          flow_model = flow_model), dt; use_swe, timing,
                         detail = "the step after step $step (t = $t s) would be Δt = $dt s, below --dt-min " *
                                  "$dt_min s; it was set by $by")
        end

        # ── Apply all water sources ──────────────────────────────────────────
        # pre: before routing; mid (the default since 0.29.0): inside the step,
        # after the face fluxes (`mid_step`; SWE: `step_dose`, with the
        # sub-steps); post: after the step (below). HYDRAULICS §11.3.
        mid_step = nothing; step_dose = nothing
        if source_order === :pre
            if dev === nothing
                _add_sources!(state, rainfall_rate, merged_sources, t, dt; rainfall, rain_area = rain_A)
            else
                _device_sources!(dev, rainfall_rate, merged_sources, t, dt; rainfall)
            end
        elseif mid_sources && use_swe
            # the sources' volume per cell over the step: added to zeroed volumes
            # (every source only adds to its cells), then the volumes restored
            if dev === nothing
                swe_dose === nothing && (swe_dose = similar(state.volume); swe_vbuf = similar(state.volume))
                copyto!(swe_vbuf, state.volume); fill!(state.volume, 0.0)
                _add_sources!(state, rainfall_rate, merged_sources, t, dt; rainfall, rain_area = rain_A)
                copyto!(swe_dose, state.volume); copyto!(state.volume, swe_vbuf)
            else
                swe_dose === nothing && (swe_dose = similar(_dev_V(dev)))
                fill!(swe_dose, 0)
                _device_sources!(dev, rainfall_rate, merged_sources, t, dt; rainfall, V = swe_dose)
            end
            step_dose = swe_dose
        elseif mid_sources
            mid_step = dev === nothing ?
                _MidSources(state, rainfall_rate, merged_sources, t, dt, use_sgs, rainfall, rain_A) :
                _MidDeviceSources(dev, rainfall_rate, merged_sources, t, dt, rainfall)
        end
        # accounting only: the volume the sources just added (as applied above);
        # the ledger of /inputs/applied takes the same values, per kind
        v_rain = rainfall_rate * dt * area_total
        vol_applied += v_rain
        if rainfall !== nothing
            v_grid = rain_step_volume(rainfall, t, dt, area_total)
            vol_applied += v_grid
            v_rain += v_grid
        end
        ledger === nothing || (ledger.rain += v_rain)
        for (k, src) in enumerate(merged_sources)
            v = _src_volume(src, t, dt)
            if v !== nothing
                vol_applied += v
                ledger === nothing || (ledger.sources[k] += v)
            end
        end

        # ── Debug: post-source volume check (first 5 steps + every info_steps) ──
        # WP4 (2026-10): was every 10th step, with an O(cells × sources) scan —
        # about as costly as the step itself on a mostly dry domain. Every
        # 500th step until --info-steps (default 1000) set both this and the
        # mass-balance line below.
        dev !== nothing && (step <= 5 || step % info_steps == 0) && _device_sync!(dev, state)
        if step <= 5 || step % info_steps == 0
            # Include all point sources (InflowPoint, InjectionPoint, RainPoint)
            # so src_vol is non-empty when only InflowPoints are active.
            all_pt_srcs = filter(s -> hasproperty(s, :cell_index), merged_sources)
            shown       = first(all_pt_srcs, n_src_log)
            src_vols    = [state.volume[s.cell_index] for s in shown]
            src_labels  = [source_label(s) for s in shown]
            length(all_pt_srcs) > n_src_log && push!(src_labels, "… ($(length(all_pt_srcs)) sources)")
            wet_now     = count(>(1e-4), state.water_depth)
            src_cells   = Set(s.cell_index for s in all_pt_srcs)
            non_src_wet = count(i -> state.water_depth[i] > 1e-4 && !(i in src_cells),
                                eachindex(state.volume))
            vol_sum_now = sum(v for v in state.volume if isfinite(v); init=0.0)
            nan_count   = count(isnan, state.volume)
            nan_str     = nan_count > 0 ? "  NaN_cells=$nan_count ⚠" : ""
            src_str     = join(src_labels, ", ")
            @info "  Step $step: vol_sum=$(round(vol_sum_now,sigdigits=5))$nan_str  " *
                  "src=$src_str  " *
                  "src_vol=$(round.(src_vols,sigdigits=5))  " *
                  "wet=$wet_now (non-src=$non_src_wet)  dt=$dt"
        end

        # Sync water_depth from volume (standard solver only; SGS syncs inside step_sgs!)
        if dev !== nothing
            _device_depth!(dev)
        elseif !use_sgs
            for i in eachindex(state.cell_ids)
                state.cell_area[i] > 0.0 &&
                    (state.water_depth[i] = state.volume[i] / state.cell_area[i])
            end
        end

        # Physics step (includes Phase D ghost-edge outflow)
        if use_swe
            # SWE sub-steps if the step needs it; the divergence guard caps them
            # (--swe-max-substeps: a step that reaches the cap stops the run)
            nsub = try
                dev !== nothing ? _device_step!(dev, dt, courant; dose = step_dose, max_substeps = swe_max_substeps) :
                                  step_swe!(state, dt; courant = courant, dose = step_dose,
                                            max_substeps = swe_max_substeps)
            catch e
                e isa SWESubstepLimit || rethrow()
                _guard_stop!(:swe_substeps, state, dev, output, stop_checkpoint,
                             (t = t + e.done, step = step, vol_applied = vol_applied, vol_initial = vol_initial,
                              flow_model = flow_model), dt; use_swe, timing,
                             detail = "step $(step + 1) (from t = $t s, Δt = $dt s) reached --swe-max-substeps " *
                                      "$swe_max_substeps: its sub-steps covered $(e.done) s, the last " *
                                      "$(e.h) s long; the state is part-way through the step, at " *
                                      "t = $(t + e.done) s, and its sources (--source-order mid) " *
                                      "only in part")
            end
            nsub > swe_sub_max && (swe_sub_max = nsub; swe_sub_max_t = t)
            nsub > 1 && (swe_sub_steps += 1)
        elseif dev !== nothing
            _device_step!(dev, dt, courant; dose = step_dose, sources = mid_step)
        elseif use_sgs
            step_sgs!(state, dt; velocity = false, sources = mid_step)
        else
            step_standard!(state, dt; velocity = false, sources = mid_step)
        end
        # --source-order post: the sources enter with the flux update
        if post_sources
            if dev === nothing
                _apply_sources_post!(state, rainfall_rate, merged_sources, t, dt, use_sgs; rainfall,
                                     rain_area = rain_A)
            else
                _device_sources!(dev, rainfall_rate, merged_sources, t, dt; rainfall)
                _device_source_depth!(dev)
            end
        end

        t    += dt
        step += 1
        # ── Divergence guard (audit WP B): every volume finite, every step ──
        # One pass over the volumes (on a device: one reduction); it reads only,
        # so a healthy run is bit for bit what it was. A volume that is not
        # finite stops the run here — before this step's frame, statistics and
        # checkpoint — with a frame and a checkpoint of the state (`_guard_stop!`).
        _all_finite(dev === nothing ? state.volume : _dev_V(dev)) ||
            _guard_stop!(:nonfinite, state, dev, output, stop_checkpoint,
                         (t = t, step = step, vol_applied = vol_applied, vol_initial = vol_initial,
                          flow_model = flow_model), dt; use_swe, timing)
        step - step0 == 5 && timing !== nothing && (dev !== nothing && synchronize!(dev.be);
                                            timing.first_steps = time() - t_wall0)
        LIMITER_STATS[] && _lstats_step!(t)                 # D1b (--limiter-stats)
        # Visualiser frame due? The web viewer takes frames only while a
        # viewer is connected, thinned by wall-clock time and paced by their
        # cost (0.15.1, `wants_frame`/`frame_cost!`), so its copies and the
        # device sync happen only for frames it keeps. (Velocities are
        # diagnostics: computing them less often changes no result.)
        web_vis = vis !== nothing && _web_vis(vis_mode)
        vis_due = vis !== nothing &&
            (web_vis ? VisualisationServer.wants_frame(vis) : step % VIS_INTERVAL == 0)

        # 0.8.13: statistics over the run at their own cadence (--stats-interval)
        stats_due = _stats_due(output, t)

        # WP5: bring the host state up to date where it is read below (the
        # web viewer alone: only what it reads, in _web_vis_push!)
        host_due = _should_write_frame(output, t) || stats_due || step % info_steps == 0
        dev !== nothing && (host_due || (vis_due && !web_vis)) && _device_sync!(dev, state)

        # Velocity only where it is used (visualiser push / HDF5 frame / statistics) — WP4
        vel_due = (vis_due && !web_vis) || _should_write_frame(output, t) || stats_due
        vel_due && (use_swe ? _swe_velocity!(state) : _compute_velocity!(state))
        stats_due && _stats_update!(output, state, t)

        # Visualiser push
        # The web viewer's server runs on the interactive thread pool, and in
        # Julia 1.12 this (main) task runs on interactive thread 1: yield a
        # few times per step so that its requests are served between steps.
        web_vis && VisualisationServer.pump!(vis)
        if vis_due
            if web_vis
                _web_vis_push!(vis, state, t, dev, use_swe, vis_stage; synced = host_due, velocity = vel_due)
            elseif vis_mode === :makie
                sat = saturation_fraction(state)
                _vis_vol_added = total_cumulative_input(merged_sources,
                                                         rainfall_rate,
                                                         rain_A, t; rainfall) + vol_added_offset
                _vis_vol_domain = sum(state.volume)
                _vis_n_wet      = count(>(1e-4), state.water_depth)
                MakieVisualiser.push_frame!(
                    vis, state.cell_ids,
                    state.water_depth,
                    sat,
                    state.volume,
                    state.velocity,
                    state.vel_u,
                    state.vel_v,
                    t;
                    vol_added   = _vis_vol_added + vol_initial,
                    vol_domain  = _vis_vol_domain,
                    vol_removed = state.vol_removed,
                    n_wet       = _vis_n_wet,
                    sim_step    = step,
                    sim_dt      = dt)
                if sgs_diag !== nothing
                    _update_sgs_diagnostic!(sgs_diag, state, t)
                    yield()
                end
            end
        end

        # HDF5 output — timed so cumulative I/O cost is visible in summary
        if _should_write_frame(output, t)
            t_hdf5 = time()
            _write_frame!(output, state, t)
            timing !== nothing && (timing.hdf5_output += time() - t_hdf5)
        end

        if step % info_steps == 0
            n_wet     = count(>(1e-4), state.water_depth)
            max_depth = isempty(state.water_depth) ? 0.0 :
                        something(maximum(v for v in state.water_depth if isfinite(v); init=0.0), 0.0)
            # Mass balance: vol_initial + input_vol = domain_vol + vol_removed (open BCs)
            # For closed-boundary runs vol_removed stays 0 and mb_err ≈ 0.
            input_vol  = total_cumulative_input(merged_sources, rainfall_rate,
                                                 rain_A, t; rainfall) + vol_added_offset
            domain_vol = sum(v for v in state.volume if isfinite(v); init=0.0)
            nan_vols   = count(isnan, state.volume)
            mb_err     = vol_initial + input_vol - domain_vol - state.vol_removed
            nan_warn   = nan_vols > 0 ? "  ⚠ NaN_cells=$nan_vols" : ""
            @info "  step=$(lpad(step,5))  t=$(round(t,digits=1))s  dt=$(round(dt,digits=2))s  wet=$n_wet  max_depth=$(round(max_depth,digits=3))m  domain_vol=$(round(domain_vol,digits=1))m³  vol_removed=$(round(state.vol_removed,digits=1))m³  mb_err=$(round(mb_err,digits=1))m³$nan_warn"
        end

        # Checkpoint callback: the end of the step (after its frame and statistics)
        checkpoint === nothing ||
            checkpoint((t = t, step = step, wall = clock(), final = false),
                       _SnapshotTaker(state, dev, (t = t, step = step, vol_applied = vol_applied,
                                                   vol_initial = vol_initial, flow_model = flow_model), output))
    end
    dev !== nothing && _device_sync!(dev, state)
    # The end-of-run checkpoint: before the final frame and statistics below
    checkpoint === nothing ||
        checkpoint((t = t, step = step, wall = clock(), final = true),
                   _SnapshotTaker(state, dev, (t = t, step = step, vol_applied = vol_applied,
                                               vol_initial = vol_initial, flow_model = flow_model), output))
    @info "Simulation finished at t=$(round(t,digits=1))s  ($(step) steps)"
    if timing !== nothing     # end-of-run mass balance: timing report and the output's /summary
        timing.vol_added   = total_cumulative_input(merged_sources, rainfall_rate, rain_A, t; rainfall) +
                             vol_added_offset
        timing.vol_domain  = sum(v for v in state.volume if isfinite(v); init = 0.0)
        timing.vol_removed = state.vol_removed
        timing.vol_initial = vol_initial
        timing.mb_err      = vol_initial + timing.vol_added - timing.vol_domain - timing.vol_removed
        timing.vol_applied = vol_applied
    end
    floor_steps > 0 &&
        @warn "Δt was held at its floor above the CFL step in $(floor_steps) of $(step - step0) steps " *
              "(largest Courant number $(round(floor_courant, digits = 3)); --dt-floor none keeps the CFL step)"
    src_bound === nothing ||
        @info "Source-aware Δt (--dt-source $(dt_source_mode)): the bound set $(src_steps) of $(step - step0) steps" *
              (src_steps > 0 ? " (smallest $(round(src_dt_min, sigdigits = 4)) s)" : "")
    use_swe && @info "SWE: volume added by clamping negative cells: " *
                     "$(round(sum(state.swe.clamp_vol), sigdigits = 4)) m³"
    use_swe && step > step0 &&
        @info "SWE sub-steps: at most $swe_sub_max in a step (the step from t = $(round(swe_sub_max_t, sigdigits = 6)) s); " *
              "$swe_sub_steps of $(step - step0) steps took more than one (--swe-max-substeps $swe_max_substeps)"
    LIMITER_STATS[] && _lstats_report()

    if output.enabled && t > output.last_write_t
        t_hdf5 = time()
        use_swe ? _swe_velocity!(state) : _compute_velocity!(state)
        _write_frame!(output, state, t)
        timing !== nothing && (timing.hdf5_output += time() - t_hdf5)
    end
    _write_statistics!(output)          # (states added after the last frame)
    output.enabled &&
        @info "HDF5 output: $(output.frame_count) frames → $(output.path)"

    # The web viewer thins frames by wall-clock time (and takes none without a
    # viewer connected): always give it the end state (the host is synced)
    if vis !== nothing && _web_vis(vis_mode)
        use_swe ? _swe_velocity!(state) : _compute_velocity!(state)
        VisualisationServer.push_frame!(vis, t, _web_vis_frame(state, VisualisationServer.live_vars(vis)))
    end

    # Record step count for the timing summary
    timing !== nothing && (timing.n_steps = step)
end

# ---------------------------------------------------------------------------
# Application entry point
# ---------------------------------------------------------------------------

"""
    _run_mesh_source(mesh_source, mesh_file, mesh_modified, embed_mesh) → NamedTuple

The mesh file to record in the output: the GeoParquet file that holds
exactly the mesh the simulation used (cell file order, after DEM sampling
and SGS tables). A loaded, unchanged mesh is its own file; a mesh the run
changed or generated is the `--meshout` file (re-saved after every change,
or the loaded file re-saved in place). Otherwise — generated and not saved
as GeoParquet — a copy is saved to a temporary file to embed.
"""
function _run_mesh_source(mesh_source::Tuple, mesh_file, mesh_modified::Bool,
                          embed_mesh::Symbol; prep::AbstractDict = Dict{String,Any}())
    p = _run_mesh_file(mesh_source, mesh_modified)
    if p !== nothing
        # the checksum the run's prepared mesh computed for the same file (stage C)
        sha = get(prep, "mesh_path", "") == abspath(p) ? prep["mesh_sha256"] : nothing
        return (embed = embed_mesh, path = p, original_path = p, kind = "file", sha256 = sha)
    end
    embed_mesh === :full ||
        return (embed = embed_mesh, path = nothing, original_path = nothing, kind = "unsaved")
    tmp = joinpath(mktempdir(), "mesh.parquet")
    @info "Saving a copy of the mesh to embed in the output..."
    save_mesh_geoparquet(mesh_file, tmp)
    return (embed = :full, path = tmp, original_path = nothing, kind = "resaved")
end

"""
    _run_mesh_file(mesh_source, mesh_modified) → path or nothing

The GeoParquet file that holds exactly the mesh the run uses (in the file's
cell order): a loaded mesh the run did not change, or the file a generated or
changed mesh was saved to (`_mesh_save_path`); `nothing` if there is none.
The run's prepared mesh (stage C) and its output's `/mesh/source` key on it.
"""
function _run_mesh_file(mesh_source::Tuple, mesh_modified::Bool)
    p = (mesh_source[1] === :load && !mesh_modified) ? mesh_source[2] : _mesh_save_path(mesh_source)
    return p !== nothing && endswith(lowercase(p), ".parquet") && isfile(p) ? String(p) : nothing
end

"""
    _prepare_mesh_file(mesh, mesh_path; spatial, mode, prep_file) → record or nothing

Make sure the prepared file of `mesh` (file order; `mesh_path` its
GeoParquet file) holds the cell order a run would use — spatial or the
file's — without running (`--mesh-only`, mesh generation): fast start-up
stage C. `mode` `:auto` refreshes it only if it is not valid, `:rebuild`
always.
"""
function _prepare_mesh_file(mesh::AnyMesh, mesh_path::Union{String,Nothing};
                            spatial::Bool, mode::Symbol, prep_file = nothing, sha256 = nothing)
    if mesh_path === nothing
        @info "Prepared mesh: none (the mesh is not saved as GeoParquet)"
        return nothing
    end
    perm = spatial && length(mesh) > 1 ? spatial_cell_order(mesh) : Int[]
    m = isempty(perm) ? mesh : permute_mesh(mesh, perm)
    _, rec = prepared_mesh_for_run(m, mesh_path; perm, mode, prep_file, sha256,
                                   load_a5 = _mesh_loader(mesh_path, perm))
    return rec
end

# the checksum computed for the loaded mesh file (`known`: path, sha256), if `p` is that file
_known_sha(known::NamedTuple, p) = p !== nothing && abspath(p) == known.path ? known.sha256 : nothing

# the A5Mesh of the GeoParquet file `path` in the cell order `perm` (empty: the
# file's), loaded when called — what a run on a MeshData needs to prepare it
_mesh_loader(path::AbstractString, perm::Vector{Int}) = function ()
    @info "Loading $path to prepare it..."
    m = load_mesh_geoparquet(String(path))
    return isempty(perm) ? m : permute_mesh(m, perm)
end

"""
    _vis_run_record(run, inputs, mesh, mesh_path, state, output_path) → Dict

What the web viewer's *Run* tab shows for a run in progress (`/api/run`):
`FO.run_record` of the record the output file gets, with the inputs listed
(paths and sizes; the checksums are computed only for the output file) and
the mesh's metadata, cell count and area range. `mesh` is the mesh the run
uses; `mesh_path` its GeoParquet file, if it has one (`_run_mesh_source`).
"""
function _vis_run_record(run::AbstractDict, inputs, mesh, mesh_path, state, output_path)
    info = Dict{String,Any}(run)
    info["flooda5_version"] = FLOODA5_VERSION
    info["inputs"] = [Dict{String,Any}("role" => i.role, "flag" => i.flag, "argv_value" => i.argv_value,
                                       "original_path" => abspath(i.path),
                                       "size" => isfile(i.path) ? filesize(i.path) : -1)
                      for i in inputs]
    mesh_path isa AbstractString && isfile(mesh_path) &&
        (info["mesh_source"] = Dict{String,Any}("original_path" => abspath(mesh_path)))
    output_path === nothing || (info["output"] = abspath(output_path))
    m = Dict{String,Any}(mesh.meta)
    m["id_scheme"] = mesh.id_scheme
    return FO.run_record(info; mesh = m, n_cells = length(mesh.cells), cell_area = state.cell_area)
end

"""
    _run_inputs(friction, inflow_specs, bci, bdy, bc_file; rainfall_series, rainfall_grid, start_depth,
                restart) → Vector{NamedTuple}

The input files a run read (other than the mesh and DEM, which the embedded
mesh supersedes), with the argument value each was given as, for the
output's run record and `--rerun`. A .bdy found next to the .bci file
(no `--inflow-bdy`) has an empty argument value. The rain files are recorded
with the FILE part of their FILE[:NAME] argument (`FO.split_file_spec`).
A restart's checkpoint (`restart`, a `_RestartSpec`) is referenced, not
embedded, with its `state_id`.
"""
function _run_inputs(friction_source, inflow_specs, inflow_bci_path, inflow_bdy_path,
                     bc_file_path; rainfall_series = nothing, rainfall_grid = nothing,
                     start_depth = nothing, restart = nothing, source_areas = [])
    inputs = NamedTuple[]
    add(role, flag, v, p) = any(i -> i.path == p && i.flag == flag, inputs) ||
                            push!(inputs, (role = role, flag = flag, argv_value = v, path = p))
    friction_source isa AbstractString &&
        add("friction raster", "--friction", friction_source, friction_source)
    for s in inflow_specs
        add("inflow hydrograph", "--inflow-point", string(s[3]), string(s[3]))
    end
    if inflow_bci_path !== nothing
        add("BCI boundary file", "--inflow-bci", inflow_bci_path, inflow_bci_path)
        if inflow_bdy_path !== nothing
            add("BDY time series", "--inflow-bdy", inflow_bdy_path, inflow_bdy_path)
        else
            for ext in (".bdy", ".BDY")     # as parse_bci_file finds it
                auto = replace(inflow_bci_path, r"\.[bB][cC][iI]$" => ext)
                if auto != inflow_bci_path && isfile(auto)
                    add("BDY time series (next to the BCI file)", "--inflow-bdy", "", auto)
                    break
                end
            end
        end
    end
    bc_file_path !== nothing && add("boundary-condition file", "--bc-file", bc_file_path, bc_file_path)
    rainfall_series !== nothing &&            # (the argument's FILE part; rerun_argv keeps :SERIES)
        add("rainfall series", "--rainfall-series", rainfall_series, rainfall_series)
    rainfall_grid !== nothing &&              # (referenced, not embedded, above FO.EMBED_MAX_BYTES)
        add("rainfall grid", "--rainfall-grid", rainfall_grid, rainfall_grid)
    start_depth isa AbstractString && add("start depth raster", "--start-depth", start_depth, start_depth)
    for a in source_areas                    # --source-area LABEL=FILE (inline GeoJSON is in the argv)
        v = string(a[2]); isfile(v) && add("source area polygon", "--source-area", v, v)
    end
    # --restart: the checkpoint, referenced (not embedded) with its state_id (--rerun checks it)
    restart === nothing ||
        push!(inputs, (role = "checkpoint (restart)", flag = "--restart", argv_value = restart.argv_value,
                       path = restart.path, embed = false, state_id = restart.state_id))
    return inputs
end
"""
    _mesh_save_path(mesh_source) -> Union{String,Nothing}

Where (if anywhere) the current run should re-save the mesh after DEM
sampling or SGS table building — one small helper shared by both call
sites in `run_flood_model`, rather than duplicating the 3-way
`:generate`/`:generate_cartesian`/`:load` branch inline twice.
"""

function _mesh_save_path(mesh_source::Tuple)::Union{String,Nothing}
    tag = mesh_source[1]
    if tag === :generate
        return mesh_source[4]
    elseif tag === :generate_cartesian
        return mesh_source[5]
    elseif tag === :generate_dggs
        return mesh_source[6]
    else   # :load
        return something(mesh_source[3], mesh_source[2])
    end
end

"""
    spatial_cell_order(mesh) → Vector{Int}

Cell permutation that sorts cells along a Morton (Z-order) curve of their
centres (WP4 stage 2). Neighbouring cells then sit close together in memory:
on Carlisle res-18 the mean index distance across an edge falls from ~10,000
(A5 file order) to ~140, and the standard step runs ~2.7× faster on 8 threads.
"""
function spatial_cell_order(mesh::AnyMesh)::Vector{Int}
    n = length(mesh.cells)
    n <= 1 && return collect(1:n)
    lon = [c.center_lon for c in mesh.cells]; lat = [c.center_lat for c in mesh.cells]
    q(v) = (lo = minimum(v); w = max(maximum(v) - lo, eps());
            [round(UInt64, (x - lo) / w * (2^20 - 1)) for x in v])
    qx = q(lon); qy = q(lat)
    key = map(qx, qy) do x, y
        r = UInt64(0)
        for b in 0:19
            r |= ((x >> b) & 1) << (2b) | ((y >> b) & 1) << (2b + 1)
        end
        r
    end
    return sortperm(key; alg = Base.Sort.DEFAULT_STABLE)
end

"""
    permute_mesh(mesh, perm) → A5Mesh

A copy of `mesh` with cell k = `mesh.cells[perm[k]]` and every per-cell
static/array variable permuted to match. Adjacency is keyed by cell ID and is
shared unchanged.
"""
function permute_mesh(mesh::A5Mesh, perm::Vector{Int})::A5Mesh
    sv = Dict{String,Vector{Float64}}(k => v[perm] for (k, v) in mesh.static_vars)
    av = Dict{String,Matrix{Float64}}(k => v[:, perm] for (k, v) in mesh.array_vars)
    return A5Mesh(mesh.resolution, mesh.aoi_geojson, mesh.cells[perm], sv, av,
                  mesh.adjacency, mesh.id_scheme, mesh.meta)
end
# the same for a MeshData (stage E): the polygons repacked in the new order
function permute_mesh(mesh::MeshData, perm::Vector{Int})::MeshData
    sv = Dict{String,Vector{Float64}}(k => v[perm] for (k, v) in mesh.static_vars)
    av = Dict{String,Matrix{Float64}}(k => v[:, perm] for (k, v) in mesh.array_vars)
    rs0 = mesh.ring_start; co0 = mesh.coords
    n = length(perm)
    rs = Vector{Int}(undef, n + 1); rs[1] = 0
    for k in 1:n
        i = perm[k]
        rs[k+1] = rs[k] + (rs0[i+1] - rs0[i])
    end
    co = Matrix{Float64}(undef, 2, rs[end])
    for k in 1:n
        i = perm[k]
        copyto!(co, 2 * rs[k] + 1, co0, 2 * rs0[i] + 1, 2 * (rs[k+1] - rs[k]))
    end
    return MeshData(mesh.resolution, mesh.aoi_geojson, mesh.cell_id[perm], mesh.cell_resolution[perm],
                    mesh.center[:, perm], rs, co, sv, av, mesh.id_scheme, mesh.meta, mesh.has_adjacency)
end

"""
    scheme_options(scheme, flow_method) → NamedTuple

Default numerical options for `--scheme` (WP2b, 2026-10; 0.3.0): the
values that `run_flood_model`/the CLI use for any of `gradient_correction`,
`face_flux_method`, `friction_model`, `limiter`, `cfl_mode`,
`momentum_model`, `q_centre_mode`, `q_centre_theta` (WP2c), `eta_filter`,
`momentum_damping` and `momentum_damping_scale` that the caller does not set
explicitly. All of them are `initialise_flow_model` keywords; the run-level
boundary limiter comes from `scheme_boundary_limiter`.

  :recommended (default since 0.3.0)
      standard  the Δt-consistent scheme: gradient correction on,
                diamond-wetdry face gradient, vector friction, positivity
                limiter (and positivity at open boundaries), local CFL, edge
                momentum, no Q-centring (θ = 1), η filter C_s = 0.05; no
                momentum damping. The closest local-inertial configuration
                to the full shallow-water reference on A5 and Cartesian
                meshes, and resolution-convergent (HYDRAULICS.md
                §15.10–15.11).
      sgs       as :v02, except the open boundaries and (0.7.0) positivity
                limiting in the interior and at the boundary: the legacy
                donor cap holds in-bank channels brim-full (case sgs_strip)
      both      open boundaries are normal-depth free outflows
                (open_boundary = :normal: the bed slope from the inward
                neighbour at the cell's own depth; before 0.3.0 the water
                slope was taken from the most outward neighbour)
  :v02        the 0.2.x default ("recommended" until 0.3.0)
      standard  gradient correction on, diamond-wetdry face gradient, vector
                friction, hybrid limiter, local CFL, edge momentum,
                consistent Q-centring at θ = 0.9 (WP2c)
      sgs       vector friction, local CFL, legacy limiter, edge momentum, no
                gradient correction (diamond does not apply to SGS; the
                legacy WLSQ correction is unvalidated there and added noise
                on Carlisle; `hybrid` reduces to positivity-only scaling in
                the R–A kernel, which spiked on its own), no Q-centring
                (θ = 1: the symmetric two-point R–A kernel does not need it;
                WP2c)
  :legacy     the pre-2026-10 behaviour (all options off / component,
              unoriented Q-centring at θ = 0.9 — which on A5 acts as a
              dt-dependent resistance, HYDRAULICS.md §15.4)

`--flow-model swe` takes the :legacy values whatever the scheme: none of
these options applies to it.

Evidence: docs/HYDRAULICS.md §15. `initialise_flow_model`'s own keyword
defaults remain the legacy values (library level; test fixtures rely on them).
"""
function scheme_options(scheme::Symbol, flow_method::Symbol)
    legacy = (gradient_correction = false, face_flux_method = :legacy,
              friction_model = :component, limiter = :legacy, cfl_mode = :legacy,
              momentum_model = :edge, q_centre_mode = :legacy, q_centre_theta = 0.9,
              eta_filter = 0.0, momentum_damping = 0.0, momentum_damping_scale = :wave,
              open_boundary = :legacy)
    scheme in (:recommended, :v02, :legacy) ||
        throw(ArgumentError("scheme must be :recommended, :v02 or :legacy (got :$scheme)"))
    (scheme === :legacy || flow_method === :swe) && return legacy
    # 0.7.0: positivity limiting under :recommended (the legacy donor cap,
    # V/(2N) per face per step, sets the level of in-bank channel flow —
    # case sgs_strip, HYDRAULICS §15.13).
    flow_method === :sgs &&
        return merge(legacy, (friction_model = :vector, cfl_mode = :local, q_centre_theta = 1.0,
                              limiter = scheme === :recommended ? :positivity : :legacy,
                              open_boundary = scheme === :recommended ? :normal : :legacy))
    v02 = merge(legacy, (gradient_correction = true, face_flux_method = :diamond_wetdry,
                         friction_model = :vector, limiter = :hybrid, cfl_mode = :local,
                         q_centre_mode = :consistent))
    scheme === :v02 && return v02
    return merge(v02, (limiter = :positivity, q_centre_theta = 1.0, eta_filter = 0.05,
                       open_boundary = :normal))
end

"""
    scheme_boundary_limiter(scheme, flow_method) → Symbol

The open-boundary limiter (`--boundary-limiter`, D1b) of a scheme:
`:positivity` for standard flow (0.3.0) and SGS (0.7.0) under `:recommended`,
else `:legacy`.
"""
scheme_boundary_limiter(scheme::Symbol, flow_method::Symbol) =
    scheme === :recommended && flow_method in (:standard, :sgs) ? :positivity : :legacy

"""
    _check_precision(precision, backend, flow_method) → Float64 | Float32

The float type of `--precision`, or an ArgumentError: Float32 runs on the
device backends (gpu, ka_cpu) with every flow model (SGS since 0.21.0); the
CPU-thread path is the Float64 reference.
"""
function _check_precision(precision::Symbol, backend::Symbol, flow_method::Symbol)
    precision in (:float64, :float32) ||
        throw(ArgumentError("precision must be :float64 or :float32 (got :$precision)"))
    precision === :float64 && return Float64
    backend === :cpu &&
        throw(ArgumentError("--precision float32 needs --backend gpu (or ka-cpu): " *
                            "the CPU-thread path is the Float64 reference"))
    return Float32
end

"""
    run_flood_model(; mesh_source, vis_mode, vis_port, dem_source, dem_strict,
                      dem_method, dem_samples, halton_seed,
                      flow_method, sgs_bins, manning_n, friction_source,
                      sim_duration, dt_max, rainfall_rate,
                      output_path, output_interval)

Main application entry point.

`mesh_source` is one of:
  - `(:generate, aoi_path, resolution, output_path_or_nothing)` — A5 pentagon
    mesh via the pya5 Python bridge (`mesh/A5Grid.jl`).
  - `(:generate_cartesian, aoi_path, dx_m, lat_ref_or_nothing, output_path_or_nothing)`
    — rectangular Cartesian grid, pure Julia, no Python bridge
    (`mesh/CartesianGrid.jl`). Covers the
    AOI's bounding box (not polygon-clipped — see that file's module
    comment), with square cells of approximately `dx_m` metres on a side.
    Given a raster (`.tif`, `.tiff`, `.asc`), one cell per pixel with data;
    `keep_nodata = true` (`--keep-nodata`) keeps the nodata pixels as inert
    cells (0.11.0; `generate_cartesian_mesh_raster`).
  - `(:generate_dggs, aoi_path, family, level_or_nothing, dx_or_nothing,
    output_path_or_nothing)` — a discrete-global-grid mesh (H3, IGEO7,
    ISEA3H, HEALPix, rHEALPix) via mesh/dggs_families.py (`mesh/DGGSGrid.jl`),
    at `level` or at the level nearest `dx` metres.
  - `(:load, parquet_path, output_path_or_nothing)` — load a previously
    generated mesh of any family; the pipeline downstream of this point
    doesn't distinguish between them.

`dem_source` is one of:
  - `nothing`              — no DEM; elevation stays zero
  - `FileDEM(path)`        — sample from a local GeoTIFF

`flow_method` is one of:
  - `:standard`  — local-inertial on cell-mean elevations (the default)
  - `:sgs`       — local-inertial on sub-grid tables (needs SGS tables)
  - `:swe`       — the full shallow-water equations

The engine and its time step default as on the command line (`docs/USER_GUIDE.md`
§4): `flow_method = :standard`; `courant = nothing` gives 0.5 with `:sgs`,
else 0.7; the numerical options left at `nothing` take the `scheme`'s values
(`scheme_options`). (Until 0.9.7 the keywords defaulted to `:sgs` and Courant
0.7.)

Checkpoints (`docs/USER_GUIDE.md` §4.6a): `checkpoint_every` (wall-clock
seconds or `"30m"`; one file, overwritten, and a last write at the end),
`checkpoint_at` (simulation times, seconds or `"1h,2h"`; a file each),
`checkpoint_path` (the `every` file and the `at` files' stem; default from
`output_path`, which it must differ from); `checkpoint_clock` replaces the
wall clock (tests). Configuration errors are refused before any work.

The prepared mesh file (`prep`, `prep_file`; docs/DATA_FORMATS.md §8): a
loaded mesh that the run does not change (no `dem_source`; no friction raster
re-saved into it) is read from its prepared file when that is valid — a
`MeshData`, no GeoParquet load, no `A5Mesh` (fast start-up stage E). Returns
`(mesh, state)`: the mesh in simulation order (an `A5Mesh` or a `MeshData`)
and the final state.
"""
# --rerun (0.13.0): the recorded run's coordinate operations (`crs_operations`
# in its run record), registered by run_flood_model after its reset
const _RERUN_CRS_OPS = Ref{String}("")

"""
    _sgs_path_mode(v) → :face | :cell | :off

`--sgs-path` / the `sgs_path` keyword as a mode: "on" and `true` are :cell
(the geometry before 0.17.0), "off" and `false` :off.
"""
_sgs_path_mode(v::Bool) = v ? :cell : :off
function _sgs_path_mode(v::Union{Symbol,AbstractString})
    m = Symbol(v)
    m === :on && return :cell
    m in (:face, :cell, :off) || throw(ArgumentError("sgs_path must be :face, :cell or :off (got $v)"))
    return m
end

"""
    _parse_sgs_residence(v) → Float64 or nothing

The value of `--sgs-mom-residence` (0.23.0): absent or "off" 0.0 (off), "on"
1.0, else a factor F > 0 (finite); `nothing` for anything else.
"""
function _parse_sgs_residence(v)
    (v === nothing || v == "off") && return 0.0
    v == "on" && return 1.0
    x = tryparse(Float64, v)
    return x !== nothing && isfinite(x) && x > 0 ? x : nothing
end

"""
    _note_dem_perturb!(mesh, dem_perturb)

`--dem-perturb ε,seed` (0.17.0): the DEM about to be sampled onto `mesh` gets
seeded noise (`A5Grid.DEM_PERTURB`, applied as the raster is read); the mesh
records it in its metadata (`dem_perturb` = "ε,seed").
"""
function _note_dem_perturb!(mesh, dem_perturb)
    dem_perturb === nothing && return nothing
    ε, seed = dem_perturb
    mesh.meta["dem_perturb"] = "$(ε),$(seed)"
    @info "DEM perturbed: uniform noise in [−$(ε), $(ε)] m on every valid pixel (seed $seed; --dem-perturb)"
    return nothing
end

function run_flood_model(;
    mesh_source      :: Tuple,
    mesh_only        :: Bool    = false,
    keep_nodata      :: Bool    = false,    # 0.11.0: raster Cartesian meshes keep nodata pixels as cells
    vis_mode         :: Symbol  = :none,
    vis_port         :: Int     = 8080,
    vis_open         :: Bool    = false,    # 0.15.1: open the web viewer in the browser when it listens (--open)
    dem_source                  = nothing,
    dem_strict       :: Bool    = false,
    dem_method       :: Symbol  = :mean,
    dem_samples      :: Int     = 256,
    halton_seed      :: Int     = 0,
    flow_method      :: Symbol  = :standard,   # as the CLI (0.9.8; was :sgs)
    sgs_bins         :: Int     = 100,
    sgs_samples      :: Int     = 1600,
    sgs_connectivity :: Bool    = true,     # 0.7.0: face activation levels (mesh generation)
    sgs_sampling     :: Symbol  = :bilinear, # 0.9.2: :pixels = tables from the DEM's pixels (mesh generation)
    # flow-path geometry of partly wet cells (0.7.0): :face (0.17.0; at the
    # face's flow level), :cell (0.7.0–0.16.x; each cell at its own level; `true`
    # is read as :cell) or :off (`false`)
    sgs_path         :: Union{Bool,Symbol} = :face,
    sgs_critical     :: Bool    = true,     # 0.8.0: critical-flow limit on SGS faces
    sgs_momentum     :: Symbol  = :none,    # Track M: momentum terms on SGS faces (:none | :advection)
    sgs_mom_inflow   :: Symbol  = :projection,   # 0.23.0 (advection): :projection | :speedcap
    sgs_mom_dt       :: Symbol  = :legacy,       # 0.23.0 (advection): :legacy | :area
    sgs_mom_residence :: Float64 = 0.0,          # 0.23.0 (advection): 0 = off, else the factor F
    manning_n        :: Float64 = 0.03,
    friction_source             = nothing,
    friction_sampling :: Symbol  = :harmonic,  # 0.12.0: :harmonic (Wilson & Atkinson 2007, eq. 5) | :centroid
    friction_epsg     :: Union{Int,Nothing} = nothing,  # the friction raster's CRS, if the file has none
    friction_face     :: Symbol  = :harmonic,  # 0.12.0: face n, :harmonic | :legacy (min / mean per model)
    # ── Non-orthogonal gradient correction (flow-direction-fixes) ──────────
    # WP2b: these default to `scheme_options(scheme, flow_method)`; `nothing`
    # means "take the scheme's value".
    q_centre_theta            :: Union{Float64,Nothing} = nothing,
    scheme                    :: Symbol  = :recommended,
    q_centre_mode      :: Union{Symbol,Nothing} = nothing,
    gradient_correction       :: Union{Bool,Nothing}   = nothing,
    gradient_correction_alpha :: Float64 = 1.0,
    momentum_model            :: Union{Symbol,Nothing} = nothing,
    face_flux_method          :: Union{Symbol,Nothing} = nothing,
    friction_model            :: Union{Symbol,Nothing} = nothing,
    limiter                   :: Union{Symbol,Nothing} = nothing,
    cfl_mode                  :: Union{Symbol,Nothing} = nothing,
    # WP4 stage 2: :spatial (Morton-ordered cells, faster) or :file
    cell_order                :: Symbol = :spatial,
    sim_duration      :: Float64 = 3600.0,
    dt_max            :: Float64 = 60.0,
    courant           :: Union{Float64,Nothing} = nothing,  # nothing: 0.5 for SGS, else 0.7, as the CLI (0.9.8)
    dt_floor          :: Symbol  = :none,     # :none (the CFL step; default from 0.25.0) | :legacy (0.1 s × min(1, ℓ_min / 1 m))
    dt_source         :: Union{Bool,Symbol} = :on,   # 0.28.0: the source-aware bound on Δt (boundaryinputs/source_dt.jl):
                                              # :on (dry source cells) | :strict (every source cell) | :off (as before)
    source_order      :: Union{Symbol,Nothing}  = nothing,  # :pre | :mid | :post; nothing: DEFAULT_SOURCE_ORDER (:mid)
    dt_min            :: Float64 = 0.0,       # the divergence guard: a step chosen below it stops the run (0 = off)
    swe_max_substeps  :: Int     = SWE_MAX_SUBSTEPS_DEFAULT,  # and an SWE step needing more sub-steps
    limiter_stats     :: Bool    = false,     # D1b: record limiter/switch activity
    # D1b/D4/D6′ (0.3.0): `nothing` takes the scheme's value
    boundary_limiter  :: Union{Symbol,Nothing}  = nothing,  # :legacy | :positivity
    sgs_conveyance    :: Symbol  = :twod,     # :twod | :lumped (0.7.0; SGS face conveyance)
    eta_filter        :: Union{Float64,Nothing} = nothing,  # η filter C_s (0 = off)
    momentum_damping  :: Union{Float64,Nothing} = nothing,  # momentum damping C_m (0 = off)
    momentum_damping_scale :: Union{Symbol,Nothing} = nothing, # :wave | :flow
    open_boundary     :: Union{Symbol,Nothing} = nothing,  # :normal | :legacy (0.3.0)
    swe_order         :: Int     = 2,         # R1: 1 | 2 (--flow-model swe)
    swe_viscosity     :: Float64 = 0.0,       # R1: eddy viscosity C_E (0 = off)
    backend           :: Symbol  = :cpu,      # WP5: :cpu | :gpu (CUDA) | :ka_cpu (device path on the CPU)
    precision         :: Symbol  = :float64,  # 0.6.0: :float64 | :float32 (gpu / ka_cpu; every flow model)
    rainfall_rate     :: Float64 = 0.0,
    rainfall_series   :: Union{String,Nothing} = nothing,  # 0.11.2: uniform rain series file (mm/h)
    rainfall_series_name :: Union{String,Nothing} = nothing, # its series (.bdy with several)
    rainfall_grid     :: Union{String,Nothing} = nothing,  # 0.11.2: gridded rain (netCDF)
    rainfall_grid_var :: Union{String,Nothing} = nothing,  # its variable (default: the only 3-D one)
    rainfall_units    :: Union{String,Nothing} = nothing,  # 0.11.2: the series' / grid's unit (overrides the file)
    rainfall_interp   :: Union{Symbol,Nothing} = nothing,  # 0.11.2: :linear | :step (default: linear for rates, step for depths)
    injection_specs   :: Vector{Tuple{Float64,Float64,Float64}} = Tuple{Float64,Float64,Float64}[],
    rainpoint_specs   :: Vector{Tuple{Float64,Float64,Float64}} = Tuple{Float64,Float64,Float64}[],
    # ── Dynamic inflow / boundary conditions (Feature 1 & 2) ───────────────
    inflow_specs      :: Vector = [],          # (lat, lon, path[, label]) tuples
    inflow_bci_path   :: Union{String,Nothing} = nothing,
    inflow_bdy_path   :: Union{String,Nothing} = nothing,  # explicit .bdy override
    bc_file_path      :: Union{String,Nothing} = nothing,
    closed_boundaries :: Bool   = false,
    bc_epsg           :: Union{Int,Nothing} = nothing,
    source_spread     :: Int    = 1,         # point sources shared over the N nearest cells (by area)
    source_areas      :: Vector = [],        # (label, GeoJSON text or file): a source's cells, by label
    # ── Initial state ────────────────────────────────────────────────────
    start_depth_source :: Union{String,Nothing} = nothing,   # depth raster (m) at t = 0
    start_depth_epsg   :: Union{Int,Nothing}    = nothing,   # its CRS, if the file has none
    # ── Legacy output params ─────────────────────────────────────────────
    output_path       :: Union{String,Nothing} = nothing,
    output_interval   :: Float64 = 60.0,
    stats_interval    :: Union{Float64,Nothing} = nothing,   # 0.8.13: nothing = at the output frames
    flood_depth       :: Float64 = 0.1,
    info_steps        :: Int = 1000,          # steps between the progress lines (--info-steps)
    # ── Checkpoints (USER_GUIDE §4.6a; checkpoint design §3.1) ──────────
    checkpoint_every  = nothing,     # wall-clock interval: seconds, or "N[s|m|h]"; nothing = off
    checkpoint_at     = Float64[],   # simulation times: seconds, or "T1,T2,…" (each N[s|m|h|d])
    checkpoint_path   :: Union{String,Nothing} = nothing,  # the file (every) / stem (at); default from output_path
    checkpoint_clock  = time,        # the wall clock of checkpoint_every (tests inject one)
    # ── Restart (USER_GUIDE §4.6a; checkpoint design §3): continue a checkpoint ──
    restart           = nothing,     # nothing | a checkpoint path | a _RestartSpec (--restart)
    # ── Run record in the output (0.4.0) ─────────────────────────────────
    run_argv          :: Vector{String} = String[],  # the command line, for --rerun
    embed_mesh        :: Symbol = :full,              # :full | :geometry
    # 0.13.0: coordinate operations CRS ↔ WGS 84 — "pinned" (one per CRS) or
    # "per-point" (before 0.13.0); nothing: FLOODA5_CRS_OP or "pinned"
    crs_op            :: Union{String,Nothing} = nothing,
    # fast start-up stage C: the prepared mesh file (X.parquet → X.prep.h5)
    prep              :: Symbol = :auto,                  # :auto | :off (--no-prep) | :rebuild
    prep_file         :: Union{String,Nothing} = nothing, # --prep-file (default beside the mesh)
    # 0.17.0: who evaluates the pinned operations — "julia" (the same bits on
    # every CPU, mesh/CRSEval.jl) or "proj"; nothing: FLOODA5_CRS_EVAL or "julia"
    crs_eval          :: Union{String,Nothing} = nothing,
    # 0.17.0 (mesh generation): seeded uniform noise in [−ε, ε] (m) on every
    # valid pixel of the DEM as it is sampled; (ε, seed), nothing: none
    dem_perturb       :: Union{Tuple{Float64,Int},Nothing} = nothing,
    # the date and time of t = 0 (--start-time; ISO 8601 text or a DateTime in UTC):
    # recorded in the output (/run start_time, UTC) for the viewers' dates; no result changes
    start_time        :: Union{AbstractString,DateTime,Nothing} = nothing)

    embed_mesh in (:full, :geometry) ||
        throw(ArgumentError("embed_mesh must be :full or :geometry (got :$embed_mesh)"))
    friction_sampling in (:harmonic, :centroid) ||
        throw(ArgumentError("friction_sampling must be :harmonic or :centroid (got :$friction_sampling)"))
    friction_face in (:harmonic, :legacy) ||
        throw(ArgumentError("friction_face must be :harmonic or :legacy (got :$friction_face)"))
    # --start-time: checked now, stored in UTC ("2005-01-07T00:00:00Z")
    start_time_utc = start_time === nothing ? nothing : FO.format_start_time(FO.parse_start_time(start_time))
    # ── --restart: the checks before any work, and the checkpoint's state ──
    rs = restart isa AbstractString ? _restart_spec(restart; expand = false) : restart
    rs_snap = rs === nothing ? nothing :
              _restart_prelude(rs; output_path, sim_duration, start_depth_source, flow_method, cell_order,
                               precision, mesh_source)
    # Checkpoints: the configuration is refused here, before any work
    ckpt_every = checkpoint_every === nothing ? nothing : _ckpt_duration(checkpoint_every)
    ckpt_at    = _ckpt_times(checkpoint_at)
    ckpt_on    = ckpt_every !== nothing || !isempty(ckpt_at)
    checkpoint_path === nothing || ckpt_on ||
        throw(ArgumentError("--checkpoint-path needs --checkpoint-every or --checkpoint-at"))
    ckpt_inputs = String[p for p in Any[mesh_source[2], _mesh_save_path(mesh_source),
                                        hasproperty(dem_source, :path) ? dem_source.path : nothing,
                                        friction_source, start_depth_source, rainfall_series, rainfall_grid,
                                        bc_file_path, inflow_bci_path, inflow_bdy_path,
                                        (string(s[3]) for s in inflow_specs)...,
                                        rs === nothing ? nothing : rs.path] if p isa AbstractString]
    ckpt_every_path, ckpt_at_paths = _ckpt_paths(; every = ckpt_every, at = ckpt_at, checkpoint_path, output_path,
                                                 inputs = ckpt_inputs)
    # the divergence guard (audit WP B): its limits, and its checkpoint,
    # <stem>_stop.ckpt.h5, written only if it stops the run
    (isfinite(dt_min) && dt_min >= 0.0) || throw(ArgumentError("--dt-min must be ≥ 0 s (got $dt_min)"))
    dt_min <= dt_max || throw(ArgumentError("--dt-min ($dt_min s) is above --dt-max ($dt_max s)"))
    swe_max_substeps >= 1 || throw(ArgumentError("--swe-max-substeps must be ≥ 1 (got $swe_max_substeps)"))
    ckpt_taken = filter(!isempty, String[ckpt_inputs; ckpt_every_path; ckpt_at_paths; something(output_path, "")])
    stop_path = _ckpt_stop_path(; checkpoint_path, output_path, taken = ckpt_taken)
    stop_path === nothing && (checkpoint_path !== nothing || output_path !== nothing) &&
        @warn "The divergence guard's checkpoint would overwrite a file of this run " *
              "($(_ckpt_stop_path(; checkpoint_path, output_path))): if it stops the run, it writes none"
    if ckpt_on
        # a checkpoint points to the mesh: a saved GeoParquet file or the output that embeds it
        ms_save = mesh_source[1] === :load ? nothing : _mesh_save_path(mesh_source)
        mesh_source[1] === :load || (ms_save isa AbstractString && endswith(lowercase(ms_save), ".parquet")) ||
            (output_path !== nothing && embed_mesh === :full) ||
            throw(ArgumentError("checkpoints refer to the mesh, which this run generates and does not save: " *
                                "save the mesh with --meshout FILE.parquet (or write an --output with the mesh embedded)"))
        for p in filter(!isempty, [ckpt_every_path; ckpt_at_paths])
            mkpath(dirname(p))
        end
    end
    so = scheme_options(scheme, flow_method)
    gradient_correction = something(gradient_correction, so.gradient_correction)
    momentum_model      = something(momentum_model,      so.momentum_model)
    face_flux_method    = something(face_flux_method,    so.face_flux_method)
    friction_model      = something(friction_model,      so.friction_model)
    limiter             = something(limiter,             so.limiter)
    cfl_mode            = something(cfl_mode,            so.cfl_mode)
    q_centre_mode = something(q_centre_mode, so.q_centre_mode)
    q_centre_theta      = something(q_centre_theta,      so.q_centre_theta)
    eta_filter          = something(eta_filter,          so.eta_filter)
    momentum_damping    = something(momentum_damping,    so.momentum_damping)
    momentum_damping_scale = something(momentum_damping_scale, so.momentum_damping_scale)
    open_boundary       = something(open_boundary,       so.open_boundary)
    boundary_limiter    = something(boundary_limiter, scheme_boundary_limiter(scheme, flow_method))

    @info "=== FloodA5 ===" FLOODA5_VERSION Dates.now()
    # 0.13.0: one coordinate operation per CRS ↔ WGS 84 for the whole run
    # (mesh/CRSOps.jl); a loaded mesh's recorded ones are registered again
    crs_op === nothing || set_crs_op_mode!(crs_op)
    crs_eval === nothing || set_crs_eval_mode!(crs_eval)
    reset_crs_ops!()
    crs_eval_mode() == "julia" ||
        @info "Coordinate transformations: evaluated by PROJ (--crs-eval proj, the behaviour before 0.17.0)"
    A5Grid.DEM_PERTURB[] = something(dem_perturb, (0.0, 0))
    isempty(_RERUN_CRS_OPS[]) || register_crs_ops!(_RERUN_CRS_OPS[])   # --rerun: the recorded ones
    crs_op_mode() == "pinned" ||
        @info "Coordinate transformations: per point (--crs-op per-point, the behaviour before 0.13.0)"
    @info "Vis mode    : $vis_mode"
    _check_precision(precision, backend, flow_method)      # 0.6.0: refuse before any work
    count((rainfall_rate > 0.0, rainfall_series !== nothing, rainfall_grid !== nothing)) <= 1 ||
        throw(ArgumentError("--rainfall, --rainfall-series and --rainfall-grid exclude each other"))
    (rainfall_units === nothing && rainfall_interp === nothing) ||
        rainfall_series !== nothing || rainfall_grid !== nothing ||
        throw(ArgumentError("--rainfall-units and --rainfall-interp need --rainfall-series or --rainfall-grid"))
    rainfall_interp in (nothing, :linear, :step) ||
        throw(ArgumentError("--rainfall-interp must be 'linear' or 'step' (got '$rainfall_interp')"))
    if rainfall_units !== nothing                       # an unknown unit, or depths with linear: refused here
        rain_interp(rain_convention(rainfall_units).quantity, rainfall_interp;
                    what = "--rainfall-units $rainfall_units")
    end
    if !mesh_only
        @info "Flow method : $flow_method"
    end
    prep in (:auto, :off, :rebuild) ||
        throw(ArgumentError("prep must be :auto, :off or :rebuild (got :$prep)"))
    # the cell order a run with these options uses (5b): its prepared mesh's variant
    prep_spatial = cell_order === :spatial && (q_centre_mode !== :legacy || q_centre_theta == 1.0)

    tl = TimingLog()
    t_total = time()

    # 1. The web viewer's server (docs/USER_GUIDE.md §6.2): made now (the
    # port checked), listening only from just before the time loop — while
    # set-up runs nothing could be served (0.15.1)
    vis      = if _web_vis(vis_mode)
        VisualisationServer.start(port = vis_port, viewer = string(vis_mode),
                                  viz_dir = joinpath(@__DIR__, "visualisation"),
                                  info = Dict("label" => output_path === nothing ? "live run" :
                                                         basename(output_path),
                                              "flow_model" => string(flow_method),
                                              "sim_duration" => sim_duration,
                                              "start_time" => start_time_utc,
                                              "flooda5_version" => FLOODA5_VERSION),
                                  listen = false)
    else
        nothing
    end
    sgs_diag = nothing   # SGS hypsometric diagnostic window; assigned later if applicable
    _web_vis(vis_mode) &&
        @info "Globe viewer: http://localhost:$vis_port once the run is set up (the address is printed then)"

    # 2. Acquire mesh
    mesh_sha = (path = "", sha256 = "")      # the loaded mesh file's checksum, when computed
    mesh = if mesh_source[1] === :generate
        _, aoi_path, resolution, mesh_out = mesh_source
        @info "AOI        : $aoi_path"
        @info "Resolution : $resolution"
        @info "Mesh out   : $(mesh_out === nothing ? "(not saved)" : mesh_out)"
        @info "Generating A5 pentagon mesh..."
        t0 = time()
        m = if mesh_out !== nothing
            fmt = endswith(mesh_out, ".parquet") ? :geoparquet : :geojson
            mesh_for_aoi(aoi_path, resolution; output_path=mesh_out, format=fmt)
        else
            mesh_for_aoi(aoi_path, resolution)
        end
        tl.mesh = time() - t0
        @info "Mesh generated in $(_fmt_elapsed(tl.mesh)) — $(length(m)) cells"
        m
    elseif mesh_source[1] === :generate_cartesian
        _, aoi_path, dx_m, lat_ref, mesh_out = mesh_source
        @info "AOI        : $aoi_path"
        @info "Cell size  : $(dx_m) m (Cartesian grid)"
        @info "Mesh out   : $(mesh_out === nothing ? "(not saved)" : mesh_out)"
        @info "Generating Cartesian grid mesh (pure Julia, no Python bridge)..."
        t0 = time()
        # WP3: a raster (GeoTIFF / ASCII grid) instead of an AOI GeoJSON gives
        # a grid aligned cell-for-cell with that raster in its own projected
        # CRS, with the raster as the bed elevation (--dx is ignored).
        m = if any(ext -> endswith(lowercase(aoi_path), ext), (".tif", ".tiff", ".asc"))
            @info "Raster-aligned Cartesian grid from $aoi_path (projected CRS; --dx ignored)"
            mr = generate_cartesian_mesh_raster(aoi_path; keep_nodata = keep_nodata)
            mesh_out !== nothing && save_mesh(mr, mesh_out)
            mr
        elseif mesh_out !== nothing
            fmt = endswith(mesh_out, ".parquet") ? :geoparquet : :geojson
            generate_cartesian_mesh(aoi_path, dx_m; lat_ref=lat_ref,
                                    output_path=mesh_out, format=fmt)
        else
            generate_cartesian_mesh(aoi_path, dx_m; lat_ref=lat_ref)
        end
        tl.mesh = time() - t0
        @info "Mesh generated in $(_fmt_elapsed(tl.mesh)) — $(length(m)) cells"
        m
    elseif mesh_source[1] === :generate_dggs
        _, aoi_path, family, level, dx_m, mesh_out = mesh_source
        @info "AOI        : $aoi_path"
        @info "DGGS       : $family, " * (level !== nothing ? "level $level" : "level nearest $(dx_m) m cells")
        @info "Mesh out   : $(mesh_out === nothing ? "(not saved)" : mesh_out)"
        t0 = time()
        m = dggs_generate(family, aoi_path; level = level, target_dx = dx_m, output_path = mesh_out)
        tl.mesh = time() - t0
        @info "Mesh generated in $(_fmt_elapsed(tl.mesh)) — $(length(m)) cells"
        m
    else
        _, parquet_path, mesh_out = mesh_source
        t0 = time()
        # Fast start-up stage E: a mesh the run does not change (no DEM; no
        # friction raster re-saved into it) is read from its prepared file —
        # a MeshData, no GeoParquet load, no A5Mesh — when that file is valid
        m = nothing
        if prep === :auto && dem_source === nothing &&
           !(friction_source !== nothing && mesh_out isa AbstractString && endswith(mesh_out, ".parquet"))
            m, warm = prepared_mesh_data(parquet_path; prep_file, variant = prep_spatial ? "spatial" : "file")
            mesh_sha = (path = abspath(parquet_path), sha256 = warm.sha256)
            m === nothing && @info "Prepared mesh: not read ($(warm.reason))"
        end
        if m === nothing
            @info "Loading mesh from $parquet_path..."
            # (called dynamically: a run on a MeshData does not compile the reader)
            m = Base.invokelatest(load_mesh_geoparquet, parquet_path)::A5Mesh
        end
        tl.mesh = time() - t0
        @info "Mesh loaded in $(_fmt_elapsed(tl.mesh)) — $(length(m)) cells"

        # ── Compatibility check ──────────────────────────────────────────
        # 0.8.1: a loaded mesh without tables gets them from --dem (step 5) —
        # the way to give SGS tables to meshes generated outside FloodModel.jl
        # (mesh/mesh_families.py, imported polygons)
        if flow_method === :sgs && !haskey(m.array_vars, "sgs_elev_bins") && dem_source === nothing
            error(
                "Mesh at '$parquet_path' has no SGS hypsometric tables, " *
                "but --flow-model sgs was requested.\n" *
                "  Build them with --dem <dem.tif> (add --meshout <mesh.parquet> --mesh-only " *
                "to save the mesh with them), or re-generate the mesh with:\n" *
                "    --meshgen <aoi.geojson> --meshres <N> --dem <dem.tif> " *
                "--flow-model sgs --mesh-only --meshout <mesh.parquet>"
            )
        end
        if flow_method !== :sgs && haskey(m.array_vars, "sgs_elev_bins")
            @info "Note: mesh contains SGS tables but --flow-model standard was " *
                  "requested — SGS data will be ignored."
        end
        if !(m isa MeshData ? m.has_adjacency : !isempty(m.adjacency))
            @warn "Mesh has no pre-computed adjacency (old format). " *
                  "Adjacency will be computed from boundary geometry at initialisation."
        end
        m
    end

    # 3. DEM sampling (if requested)
    mesh_modified = false     # the run changed the mesh it acquired (DEM, SGS tables)
    # SGS pixel sampling (0.9.2): a mesh of whole blocks of the DEM's pixels keeps
    # its own elevation (the block means, from the raster it was made from);
    # --dem is the fine DEM its tables are built from
    keep_elev = sgs_sampling === :pixels && flow_method === :sgs && haskey(mesh.static_vars, "elevation")
    keep_elev && @info "SGS pixel sampling: the mesh keeps its elevation; --dem is used for the SGS tables only"
    if dem_source !== nothing && !keep_elev
        if mesh_source[1] === :load && haskey(mesh.static_vars, "elevation")
            n_valid = count(isfinite, mesh.static_vars["elevation"])
            n_total = length(mesh.cells)
            error(
                "The loaded mesh already contains elevation data " *
                "($n_valid / $n_total cells with valid values).\n" *
                "  To re-sample, first remove the elevation column and re-save."
            )
        end

        @info "Checking DEM coverage..."
        cov = check_dem_coverage(mesh, dem_source)
        @info "DEM coverage: $(round(cov.coverage_pct, digits=1))% " *
              "($(cov.cells_covered)/$(cov.total_cells) cells), CRS: $(cov.dem_crs)"
        if cov.cells_outside > 0
            msg = "$(cov.cells_outside) cell(s) outside DEM extent"
            dem_strict ? error("$msg.") : @warn "$msg — NaN assigned."
        end

        @info "Sampling DEM onto mesh (method=:$(dem_method))..."
        _note_dem_perturb!(mesh, dem_perturb)
        t0 = time()
        if dem_method === :mean
            sample_dem_mean!(mesh, dem_source; strict=dem_strict,
                             n_samples=dem_samples, halton_seed=halton_seed)
        elseif dem_method === :centroid
            sample_dem_centroid!(mesh, dem_source; strict=dem_strict)
        else
            error("Unknown dem_method :$dem_method")
        end
        tl.dem_sample = time() - t0
        @info "DEM sampled in $(_fmt_elapsed(tl.dem_sample))"
        mesh_modified = true

        mesh_save_path = _mesh_save_path(mesh_source)
        if mesh_save_path !== nothing && endswith(mesh_save_path, ".parquet")
            @info "Re-saving mesh with elevation to $mesh_save_path..."
            save_mesh_geoparquet(mesh, mesh_save_path)
        end
    else
        if !haskey(mesh.static_vars, "elevation")
            @warn "No DEM provided and mesh has no saved elevation data. " *
                  "The model will run with flat terrain (z=0 everywhere). " *
                  "Use --dem <file.tif> to sample elevation data."
        elseif mesh_source[1] === :load && !haskey(mesh.static_vars, "dem_registration")
            @warn "This mesh has no dem_registration column: if its elevations were " *
                  "sampled from a DEM by FloodA5 before 0.8.0 they are half a pixel " *
                  "east and south of their positions (CHANGELOG 0.8.0). Regenerate it " *
                  "with --meshgen … --dem to sample at pixel centres."
        end
    end

    # 3b. Friction raster (0.12.0): Manning's n per cell into the mesh's
    #     `friction` column (file order), replacing one the mesh had. A mesh
    #     generated now is saved with it (--meshout), so later runs use it
    #     without resampling; a loaded one only to an explicit --meshout.
    if friction_source !== nothing
        sample_friction!(mesh, friction_source; sampling = friction_sampling, epsg = friction_epsg)
        save_to = mesh_source[1] === :load ? mesh_source[3] : _mesh_save_path(mesh_source)
        if save_to !== nothing && endswith(save_to, ".parquet")
            @info "Re-saving mesh with friction to $save_to..."
            save_mesh_geoparquet(mesh, save_to)
            mesh_modified = true
        end
    elseif haskey(mesh.static_vars, "friction")
        @info "Friction: the mesh's own friction column" *
              (haskey(mesh.meta, "friction_source") ?
               " (from $(mesh.meta["friction_source"]), $(get(mesh.meta, "friction_sampling", "?")) sampling)" : "") *
              "; --manning-n $(manning_n) where it has no value"
    end

    # 4. Log mesh summary (before run guard — always shown)
    @info mesh_summary(mesh)

    # 4b. Run guard (first pass): if mesh_only but NOT sgs, exit now.
    # If mesh_only AND sgs, we continue to step 5 to build SGS tables first,
    # then exit after saving. If no water source and not mesh_only, also exit.
    has_water = rainfall_rate > 0.0 ||
                rainfall_series !== nothing ||
                rainfall_grid !== nothing ||
                !isempty(injection_specs) ||
                !isempty(rainpoint_specs) ||
                !isempty(inflow_specs)    ||
                inflow_bci_path !== nothing ||
                start_depth_source !== nothing ||
                rs !== nothing ||          # --restart: the checkpoint's water
                !closed_boundaries         # open BCs allow outflow without inflow
    # Fast start-up stage C: a mesh generated here, or any mesh with --mesh-only,
    # gets its prepared file (in the cell order these options would run in)
    # before the run exits without simulating
    # (not a closure: it would capture `mesh`, reassigned below, and box it)
    prep_exit = prep !== :off && (mesh_only || mesh_source[1] !== :load)
    run_mesh_file = _run_mesh_file(mesh_source, mesh_modified)
    if !mesh_only && !has_water
        prep_exit && _prepare_mesh_file(mesh, run_mesh_file; spatial = prep_spatial, mode = prep, prep_file,
                                        sha256 = _known_sha(mesh_sha, run_mesh_file))
        @info "No water source provided (rainfall=0, no inflow). " *
              "Mesh saved and ready. Re-run with --rainfall <mm/hr> to simulate."
        return nothing
    end
    if mesh_only && flow_method !== :sgs
        prep_exit && _prepare_mesh_file(mesh, run_mesh_file; spatial = prep_spatial, mode = prep, prep_file,
                                        sha256 = _known_sha(mesh_sha, run_mesh_file))
        @info "Mesh-only run complete (--mesh-only flag set). Exiting without simulation."
        return nothing
    end
    # mesh_only+sgs: fall through to SGS pre-processing, then exit after.

    # 5. SGS pre-processing — runs when flow_method === :sgs, regardless of
    #    mesh_only flag.  Rationale: a mesh built with --flow-model sgs should
    #    be fully ready for SGS simulation (including hypsometric tables) so the
    #    user can inspect and validate the mesh before running the model.
    #    A mesh built without --flow-model sgs fails the compatibility check
    #    at --meshload time if sgs is requested without --dem (step 2 load
    #    guard); with --dem its tables are built here (0.8.1) — on a mesh without
    #    elevations only: step 3 refuses --dem on a loaded mesh that has them,
    #    except with --sgs-sampling pixels, which keeps them.
    if flow_method === :sgs
        if !haskey(mesh.array_vars, "sgs_elev_bins")
            dem_source !== nothing ||
                error("SGS flow requires a DEM — provide --dem <file.tif>.")
            @info "Building SGS tables ($sgs_bins bins, $sgs_samples pts/cell)..."
            _note_dem_perturb!(mesh, dem_perturb)
            t0 = time()
            build_sgs_tables!(mesh, dem_source;
                              n_bins=sgs_bins, n_samples=sgs_samples,
                              connectivity=sgs_connectivity, sampling=sgs_sampling)
            tl.sgs_tables = time() - t0
            @info "SGS tables built in $(_fmt_elapsed(tl.sgs_tables))"
            mesh_modified = true

            mesh_save_path = _mesh_save_path(mesh_source)
            if mesh_save_path !== nothing && endswith(mesh_save_path, ".parquet")
                @info "Re-saving mesh with SGS tables to $mesh_save_path..."
                save_mesh_geoparquet(mesh, mesh_save_path)
            end
        else
            n_bins_loaded = Int(mesh.static_vars["sgs_n_bins"][1])
            @info "SGS tables loaded from mesh ($n_bins_loaded bins/cell)"
        end
    end

    # 5c. Deferred mesh-only exit (after SGS tables built and saved)
    if mesh_only
        run_mesh_file = _run_mesh_file(mesh_source, mesh_modified)
        prep_exit && _prepare_mesh_file(mesh, run_mesh_file; spatial = prep_spatial, mode = prep, prep_file,
                                        sha256 = _known_sha(mesh_sha, run_mesh_file))
        @info "Mesh-only run complete (--mesh-only --flow-model sgs). " *
              "SGS tables built and saved. Exiting without simulation."
        return nothing
    end

    # 5b. Cell order for the simulation (WP4 stage 2). Everything from here on
    #     — visualisers, flow model, sources, boundaries — uses the permuted
    #     mesh; HDF5 output is written back in the file's cell order.
    cell_order in (:spatial, :file) ||
        throw(ArgumentError("cell_order must be :spatial or :file (got :$cell_order)"))
    mesh_file = mesh
    cell_perm = Int[]
    # Legacy (unoriented) Q-centring depends on edge orientation, which follows
    # cell index order (cell_i < cell_j) — reordering cells would change that
    # scheme itself, not just round-off (HYDRAULICS.md §15.4). Keep file order
    # there; every other configuration is orientation-independent.
    order_free = q_centre_mode !== :legacy || q_centre_theta == 1.0
    if cell_order === :spatial && length(mesh) > 1 && !order_free
        @info "Keeping the file's cell order: --q-centre-mode legacy (θ < 1) depends on it"
    elseif cell_order === :spatial && length(mesh) > 1
        cell_perm = spatial_cell_order(mesh)
        mesh = permute_mesh(mesh, cell_perm)
        @info "Cells in spatial (Morton) order for the simulation; output in file order"
    end

    # 6. Hand the mesh (in simulation order) to the web viewer.
    # Makie is deferred to step 7b so source cell indices can be highlighted.
    if _web_vis(vis_mode)
        try
            VisualisationServer.set_mesh!(vis, _web_vis_mesh(mesh, flow_method))
            @info "Globe viewer: mesh ready ($(length(mesh)) cells)"
        catch e   # the viewer must never stop a run
            @warn "Globe viewer: cannot encode the mesh; the run continues without it" exception = e
        end
    end

    # 7. Initialise flow model
    flow_method in (:sgs, :standard, :swe) ||
        throw(ArgumentError("flow_method must be :sgs, :standard or :swe (got :$flow_method)"))
    method_obj = flow_method === :sgs ? SGSFlow() : flow_method === :swe ? SWEFlow() : StandardFlow()
    source_order_r = source_order !== nothing ? source_order : DEFAULT_SOURCE_ORDER
    source_order_r in (:pre, :mid, :post) ||
        throw(ArgumentError("source_order must be :pre, :mid or :post (got :$source_order_r)"))
    flow_method === :swe && source_order_r === :post &&
        throw(ArgumentError("--source-order post is not available with --flow-model swe"))
    courant = courant !== nothing ? Float64(courant) : flow_method === :sgs ? SGS_DEFAULT_COURANT : 0.7
    _check_sgs_momentum_run(sgs_momentum, flow_method, backend, q_centre_theta;
                            inflow = sgs_mom_inflow, dt = sgs_mom_dt, residence = sgs_mom_residence,
                            cfl_mode = cfl_mode)
    @info "Initialising flow model ($(flow_method)) on $(length(mesh)) cells..."
    t0 = time()
    init_opts = (q_centre_theta = q_centre_theta, q_centre_mode = q_centre_mode,
                 gradient_correction = gradient_correction,
                 gradient_correction_alpha = gradient_correction_alpha,
                 momentum_model = momentum_model, face_flux_method = face_flux_method,
                 friction_model = friction_model, limiter = limiter, cfl_mode = cfl_mode,
                 eta_filter = eta_filter, momentum_damping = momentum_damping,
                 momentum_damping_scale = momentum_damping_scale, open_boundary = open_boundary,
                 swe_order = swe_order, swe_viscosity = swe_viscosity, friction_face = friction_face,
                 sgs_momentum = sgs_momentum)
    prep_rec = Dict{String,Any}("status" => "off")
    flow_state = if prep === :off
        # --no-prep: the reference path (prepare_mesh + assemble_state in one)
        initialise_flow_model(mesh, method_obj; manning_n = manning_n,
                              friction_raster = nothing, init_opts...)   # friction sampled in 3b
    else
        # Fast start-up stage C: the mesh's part from its prepared file (or
        # prepared now and written there), the options' part assembled here —
        # the same state as initialise_flow_model, bit for bit
        _check_init_options(method_obj; q_centre_mode, momentum_model, face_flux_method,
                            friction_model, limiter, cfl_mode, eta_filter, momentum_damping,
                            momentum_damping_scale, gradient_correction, open_boundary, friction_face)
        method_obj isa SWEFlow && _check_swe_options(swe_order, swe_viscosity)
        method_obj isa SGSFlow && _check_sgs_layout(mesh)
        run_mesh_file = _run_mesh_file(mesh_source, mesh_modified)
        pm, prep_rec = prepared_mesh_for_run(mesh, run_mesh_file;
                                             perm = cell_perm, mode = prep, prep_file,
                                             diamond = face_flux_method in (:diamond, :diamond_wetdry),
                                             swe = method_obj isa SWEFlow || sgs_momentum !== :none,
                                             sha256 = _known_sha(mesh_sha, run_mesh_file),
                                             # (a MeshData is prepared from its file's A5Mesh)
                                             load_a5 = mesh isa MeshData ? _mesh_loader(run_mesh_file, cell_perm) :
                                                                           nothing)
        sgs_tables, sgs_sills = method_obj isa SGSFlow ? sgs_flow_tables(mesh, pm) : (SGSTable[], nothing)
        assemble_state(pm, method_obj; manning_n = manning_n,
                       friction = get(mesh.static_vars, "friction", nothing),
                       sgs_tables, sgs_edge_sills = sgs_sills, init_opts..., share = true)
    end
    tl.flow_init = time() - t0
    @info "Flow model ready in $(_fmt_elapsed(tl.flow_init))  " *
          "(adjacency: $(length(flow_state.adjacency)) cells, " *
          "Manning n = $(manning_n) (face rule $(friction_face)), q_centre_theta = $(q_centre_theta), " *
          "q_centre_mode = $(q_centre_mode), " *
          "gradient_correction = $(gradient_correction), " *
          "alpha = $(gradient_correction_alpha), " *
          "momentum_model = $(momentum_model), " *
          "face_flux_method = $(face_flux_method), " *
          "friction_model = $(friction_model), " *
          "limiter = $(limiter), cfl_mode = $(cfl_mode); scheme = $(scheme)" *
          (eta_filter > 0.0 ? "; eta_filter = $(eta_filter)" : "") *
          (momentum_damping > 0.0 ? "; momentum_damping = $(momentum_damping) ($(momentum_damping_scale))" : "") *
          (boundary_limiter === :legacy ? "" : "; boundary_limiter = $(boundary_limiter)") *
          "; open_boundary = $(open_boundary))"

    # Initial water from a depth raster (--start-depth): cell volumes from the
    # pixels' depths over each cell (A5Grid.raster_cell_weights), in simulation order
    start = nothing
    if start_depth_source !== nothing
        start = apply_start_depth!(flow_state, mesh, method_obj, start_depth_source; epsg = start_depth_epsg)
    end
    vol_initial = start === nothing ? 0.0 : start.vol_initial
    # --restart: the mesh as set up must be the checkpoint's; the water at t = 0
    # (the mass balance's initial volume) is the event's, from the checkpoint
    if rs !== nothing
        _restart_check_mesh(rs, flow_state, cell_perm; prepared_mesh_id = _prepared_mesh_id(prep_rec))
        vol_initial = rs_snap.vol_initial
    end

    # Resolve injection point specs (lon, lat, rate_m3s) → InjectionPoint structs
    t0_src = time()
    # 0.11.2: time-varying rain (boundaryinputs/rainfall.jl); 0.20.0: on the
    # cells that are not inert (rain_cell_area), as is its accounting
    rain_A = rain_cell_area(flow_state, method_obj isa SGSFlow)
    rain_obj = if rainfall_series !== nothing
        read_rainfall_series(rainfall_series; series = rainfall_series_name, units = rainfall_units,
                             interp = rainfall_interp)
    elseif rainfall_grid !== nothing
        t0_rain = time()
        g = RainfallGrid(NetCDFRainSource(rainfall_grid; variable = rainfall_grid_var, units = rainfall_units),
                         mesh, rain_A; path = rainfall_grid, interp = rainfall_interp)
        @info "Gridded rain: pixel → cell weights and interval rates in $(_fmt_elapsed(time() - t0_rain))"
        g
    else
        nothing
    end
    rain_obj === nothing || @info "Rain: $(rain_describe(rain_obj))"
    all_sources = AbstractSource[]
    # Point sources' footprints (--source-spread, --source-area; boundaryinputs/
    # source_footprint.jl): the cells each enters, and their shares. One cell
    # (the default) gives weights [1.0]: the source as before.
    area_of = Dict{String,String}(string(a[1]) => string(a[2]) for a in source_areas)
    areas_used = Set{String}()
    footprint = (lon, lat, label) -> begin
        a = get(area_of, label, nothing)
        a === nothing || push!(areas_used, label)
        source_footprint(mesh, flow_state, lon, lat; spread = source_spread, area = a,
                         sgs = flow_method === :sgs)
    end
    for (lon, lat, rate) in injection_specs
        idx, cid, dist_m = _find_nearest_cell(mesh, lon, lat)
        cells, w = footprint(lon, lat, "")
        for (i, wi) in zip(cells, w)
            push!(all_sources, InjectionPoint(i, mesh.cells[i].id, rate * wi, lon, lat))
        end
        @info "Injection point: ($(round(lon,digits=5)), $(round(lat,digits=5))) → cell $cid  (dist=$(round(dist_m,digits=0))m)  rate=$(round(rate,digits=4)) m³/s"
        log_source_footprint(flow_state, "injection @ $cid", cells, rate; spread = source_spread)
    end

    n_src_inj = length(all_sources)      # (/inputs: where each source came from, below)
    # Resolve rainpoint specs (lon, lat, mm_hr) → RainPoint structs.
    for (lon, lat, mm_hr) in rainpoint_specs
        idx, cid, dist_m = _find_nearest_cell(mesh, lon, lat)
        area_m2  = flow_state.cell_area[idx]
        rate_m3s = (mm_hr / 3_600_000.0) * area_m2
        push!(all_sources, RainPoint(idx, cid, rate_m3s, lon, lat, mm_hr))
        @info "Rain point: ($(round(lon,digits=5)), $(round(lat,digits=5))) → cell $cid  " *
              "(dist=$(round(dist_m,digits=0))m)  $(round(mm_hr,digits=2)) mm/hr  " *
              "= $(round(rate_m3s, sigdigits=4)) m³/s  (cell area $(round(area_m2,digits=0)) m²)"
        @info "  RainPoint debug: idx=$idx  n_cells=$(length(flow_state.cell_area))  " *
              "cell_area[idx]=$(flow_state.cell_area[idx])  " *
              "isnan(area)=$(isnan(area_m2))  isnan(rate)=$(isnan(rate_m3s))"
    end

    n_src_rp = length(all_sources)
    # Resolve inflow point specs (lat, lon, path[, label]) → InflowPoint structs
    for spec in inflow_specs
        length(spec) < 3 &&
            error("--inflow-point requires at least 3 arguments: lat,lon,file")
        lat_ip  = Float64(spec[1])
        lon_ip  = Float64(spec[2])
        fpath   = string(spec[3])
        label   = length(spec) >= 4 ? string(spec[4]) : splitext(basename(fpath))[1]

        reader  = auto_timeseries_reader(fpath)
        series  = read_timeseries(reader)
        # If multi-series .bdy file, use label as key if it matches a series name;
        # otherwise use the first series and warn.
        local ts_key
        if haskey(series, label)
            ts_key = label
        else
            ts_key = first(keys(series))
            length(series) > 1 &&
                @warn "inflow-point '$label': label not found in '$fpath'. " *
                      "Using series '$ts_key'. Available: $(collect(keys(series)))"
        end
        t_s, Q_m3s = series[ts_key]
        check_hydrograph(t_s, Q_m3s, ts_key; path = fpath)     # times in order, Q ≥ 0 (or an ArgumentError)

        # Optionally convert projected coordinates to lon/lat
        if bc_epsg !== nothing
            lon_ip, lat_ip = _convert_coords_to_lonlat(lon_ip, lat_ip, bc_epsg)
        end

        idx, cid, dist_m = _find_nearest_cell(mesh, lon_ip, lat_ip)
        cells, w = footprint(lon_ip, lat_ip, label)
        for (i, wi) in zip(cells, w)
            push!(all_sources,
                  InflowPoint(i, mesh.cells[i].id, lon_ip, lat_ip, t_s, Q_m3s .* wi, label))
        end
        @info "Inflow point '$label': " *
              "($(round(lon_ip,digits=5)), $(round(lat_ip,digits=5))) → cell $cid  " *
              "(dist=$(round(dist_m,digits=0))m)  $(length(t_s))-knot hydrograph  " *
              "peak=$(round(maximum(Q_m3s),sigdigits=3)) m³/s"
        log_source_footprint(flow_state, label, cells, maximum(Q_m3s); spread = source_spread,
                             area = get(area_of, label, nothing))
    end

    n_src_ip = length(all_sources)
    n_src_bp = n_src_ip                 # .bci P entries: up to here
    src_width = Dict{Int,Float64}()     # .bci edge inflows: source → the width its q is per
    side_source = zeros(Int, length(flow_state.ghost_edges))   # boundary side → its .bci edge inflow
    # --closed-boundaries: every ghost edge starts Closed (instead of the default
    # ZeroGradient). Applied before the .bci and --bc-file entries (0.18.0), so
    # their FREE / open entries open sides of a closed domain, as in LISFLOOD-FP
    # (closed by default, the .bci opens). Before 0.18.0 it was applied last and
    # closed those too (LEGACY.md §U3.5).
    if closed_boundaries
        for i in eachindex(flow_state.ghost_cell_bc)
            flow_state.ghost_cell_bc[i] = Closed
        end
        @info "Closed boundaries: all ghost edges set to Closed" *
              (inflow_bci_path !== nothing || bc_file_path !== nothing ?
               " (before the .bci / --bc-file entries, which may open some)" : " (no outflow)")
    end

    # Resolve --inflow-bci file
    if inflow_bci_path !== nothing
        @info "Loading BCI file: $inflow_bci_path"
        bci_entries, bci_series = parse_bci_file(inflow_bci_path;
                                                   bdy_path = inflow_bdy_path)
        for entry in bci_entries
            entry.boundary_type != 'P' && continue   # N/E/S/W (and F) below
            lon_e = entry.x1
            lat_e = entry.y1
            if bc_epsg !== nothing
                lon_e, lat_e = _convert_coords_to_lonlat(lon_e, lat_e, bc_epsg)
            end
            idx, cid, dist_m = _find_nearest_cell(mesh, lon_e, lat_e)

            if entry.bc_code == "QVAR"
                haskey(bci_series, entry.bc_value) ||
                    (@warn "BCI QVAR: series '$(entry.bc_value)' not found. Skipping."; continue)
                t_s, Q_m3s = bci_series[entry.bc_value]
                check_hydrograph(t_s, Q_m3s, entry.bc_value; path = something(inflow_bdy_path, inflow_bci_path))
                cells, w = footprint(lon_e, lat_e, entry.bc_value)
                for (i, wi) in zip(cells, w)
                    push!(all_sources,
                          InflowPoint(i, mesh.cells[i].id, lon_e, lat_e, t_s, Q_m3s .* wi, entry.bc_value))
                end
                @info "BCI QVAR '$(entry.bc_value)' → cell $cid (dist=$(round(dist_m,digits=0))m)"
                log_source_footprint(flow_state, entry.bc_value, cells, maximum(Q_m3s);
                                     spread = source_spread, area = get(area_of, entry.bc_value, nothing))

            elseif entry.bc_code == "QFIX"
                rate = tryparse(Float64, entry.bc_value)
                rate === nothing &&
                    (@warn "BCI QFIX: cannot parse rate '$(entry.bc_value)'. Skipping."; continue)
                cells, w = footprint(lon_e, lat_e, "")
                for (i, wi) in zip(cells, w)
                    push!(all_sources, InjectionPoint(i, mesh.cells[i].id, rate * wi, lon_e, lat_e))
                end
                @info "BCI QFIX $(rate) m³/s → cell $cid"
                log_source_footprint(flow_state, "BCI QFIX @ $cid", cells, rate; spread = source_spread)

            elseif entry.bc_code == "FREE"
                # FREE on a P entry means open outflow at that boundary cell;
                # handled via apply_bci_free_entries! below.
                nothing

            elseif entry.bc_code in ("HFIX", "HVAR")
                @warn "BCI entry '$(entry.bc_code)' at ($(entry.x1), $(entry.y1)) " *
                      "is not yet implemented (fixed WSE / tide BC). Skipping. " *
                      "This will be available in a future session."
            end
        end
        n_src_bp = length(all_sources)
        # N/E/S/W entries: the boundary sides facing that way within the range,
        # on the domain's outer edge (apply_bci_edge_entries!, boundaryinputs/
        # boundary_conditions.jl). FREE opens them, CLOSED/QFIX/QVAR close them;
        # QFIX/QVAR (per unit width, m²/s, as LISFLOOD-FP) enter as sources in
        # their cells, q × the width each cell's sides cover along the range.
        bci_crs = bc_epsg === nothing ? "" : "EPSG:$bc_epsg"
        for (e, sel) in apply_bci_edge_entries!(flow_state.ghost_edges, flow_state.ghost_cell_bc,
                                                mesh.cells, bci_entries; crs = bci_crs,
                                                series = bci_series)
            cs, ws = bci_edge_cell_widths(flow_state.ghost_edges, sel)
            # (/inputs: the sources below are cs's, in order; the sides through which they enter)
            for (j, w) in enumerate(ws)
                src_width[length(all_sources) + j] = w
            end
            for k in sel.sides
                side_source[k] = length(all_sources) + searchsortedfirst(cs, flow_state.ghost_edges[k].cell_index)
            end
            tag = "BCI $(e.boundary_type) $(join(bci_edge_range(e), "–")) $(e.bc_code)"
            if e.bc_code == "QVAR"
                t_s, q_m2s = bci_series[e.bc_value]
                check_hydrograph(t_s, q_m2s, e.bc_value; path = something(inflow_bdy_path, inflow_bci_path),
                                 unit = "m²/s")
                for (i, w) in zip(cs, ws)
                    c = mesh.cells[i]
                    push!(all_sources, InflowPoint(i, c.id, c.center_lon, c.center_lat, t_s, q_m2s .* w, e.bc_value))
                end
                @info "$tag '$(e.bc_value)': $(length(cs)) inflow cells, $(round(sum(ws); sigdigits = 6)) m × " *
                      "q (m²/s), peak $(round(maximum(q_m2s) * sum(ws); sigdigits = 4)) m³/s"
            else    # QFIX
                q = parse(Float64, e.bc_value)
                for (i, w) in zip(cs, ws)
                    c = mesh.cells[i]
                    push!(all_sources, InjectionPoint(i, c.id, q * w, c.center_lon, c.center_lat))
                end
                @info "$tag: $(length(cs)) inflow cells, $(q) m²/s × $(round(sum(ws); sigdigits = 6)) m = " *
                      "$(round(q * sum(ws); sigdigits = 6)) m³/s"
            end
        end
        # FREE points (F entries: an unsupported warning). Their coordinates
        # as the other entries' (0.11.0: they were matched unconverted, i.e.
        # as lon/lat, under --bc-epsg)
        if bc_epsg !== nothing
            bci_entries = [e.boundary_type == 'P' ?
                           BCIEntry(e.boundary_type, _convert_coords_to_lonlat(e.x1, e.y1, bc_epsg)...,
                                    _convert_coords_to_lonlat(e.x2, e.y2, bc_epsg)..., e.bc_code, e.bc_value) : e
                           for e in bci_entries]
        end
        apply_bci_free_entries!(flow_state.ghost_edges, flow_state.ghost_cell_bc,
                                 mesh.cells, bci_entries)
    end

    # Apply --bc-file GeoJSON overrides
    if bc_file_path !== nothing
        @info "Loading boundary condition file: $bc_file_path"
        flow_state.ghost_cell_bc .= load_bc_file(
            bc_file_path, mesh.cells, flow_state.boundary_mask,
            flow_state.ghost_edges, flow_state.ghost_cell_bc,
            closed_boundaries ? Closed : ZeroGradient)
    end
    unused = setdiff(keys(area_of), areas_used)
    isempty(unused) || throw(ArgumentError("--source-area: no point source is labelled " *
                                           join(sort!(collect(unused)), ", ") *
                                           " (labels: --inflow-point's LABEL, a .bci QVAR entry's series)"))

    # /inputs (boundaryinputs/inputs_record.jl): where each source came from
    inputs_meta = (origin = String[k <= n_src_inj ? "injection-point" : k <= n_src_rp ? "rainpoint" :
                                   k <= n_src_ip ? "inflow-point" : k <= n_src_bp ? "bci-point" : "bci-edge"
                                   for k in eachindex(all_sources)],
                   width = Float64[get(src_width, k, NaN) for k in eachindex(all_sources)],
                   side_source = side_source,
                   default_bc = closed_boundaries ? "closed" : "open",
                   rain_units = rainfall_units === nothing ? nothing : string(rainfall_units))
    # For Makie source_indices include inflow points
    inflow_points_resolved  = filter(s -> s isa InflowPoint,    all_sources)
    injection_points_compat = filter(s -> s isa InjectionPoint, all_sources)
    rain_points_compat      = filter(s -> s isa RainPoint,      all_sources)

    # 7b. Open Makie viewer now that source indices and the flow adjacency dict
    # are both known.
    if vis_mode === :makie
        src_label = basename(mesh_source[2])
        # Explicitly typed Int[] comprehensions prevent vcat from inferring
        # Vector{Any} when any of the filtered lists happens to be empty
        # (which triggers TypeError in MakieVisualiser.start).
        source_indices = Int[
            (Int[s.cell_index for s in injection_points_compat])...,
            (Int[s.cell_index for s in rain_points_compat])...,
            (Int[s.cell_index for s in inflow_points_resolved])...,
        ]
        @info "Opening Makie viewer ($(length(mesh)) cells, " *
              "$(length(source_indices)) source cell(s), ring mode active)..."
        vis = MakieVisualiser.start(mesh;
                  source_indices = source_indices,
                  adjacency      = flow_state.adjacency,
                  title          = "FloodA5  res=$(mesh.resolution)  $src_label")

        if flow_method === :sgs && !isempty(source_indices)
            sgs_diag = _open_sgs_diagnostic(flow_state, source_indices[1])
        end
    end

    # 8. Prepare HDF5 output
    sim_output = SimOutput(
        path     = something(output_path, ""),
        interval = output_interval,
        enabled  = output_path !== nothing,
        perm     = cell_perm,
        stats_interval = something(stats_interval, NaN),
        flood_depth = flood_depth,
    )
    # (the web viewer shows the same record: its Run tab, /api/run)
    if sim_output.enabled || vis !== nothing || ckpt_on
        # 0.4.0: everything needed to reproduce the run goes into the file
        options = Dict{String,Any}(
            "flow_model" => flow_method, "scheme" => scheme,
            "gradient_correction" => gradient_correction,
            "gradient_correction_alpha" => gradient_correction_alpha,
            "momentum_model" => momentum_model, "face_flux_method" => face_flux_method,
            "friction_model" => friction_model, "limiter" => limiter, "cfl_mode" => cfl_mode,
            "q_centre_mode" => q_centre_mode, "q_centre_theta" => q_centre_theta,
            "eta_filter" => eta_filter, "momentum_damping" => momentum_damping,
            "momentum_damping_scale" => momentum_damping_scale,
            "open_boundary" => open_boundary, "boundary_limiter" => boundary_limiter,
            "sgs_conveyance" => sgs_conveyance, "sgs_path" => String(_sgs_path_mode(sgs_path)), "sgs_critical" => sgs_critical,
            "sgs_momentum" => sgs_momentum,
            # 0.23.0: the fixes under advection (recorded for SGS runs only)
            "sgs_mom_inflow" => flow_method === :sgs ? sgs_mom_inflow : nothing,
            "sgs_mom_dt" => flow_method === :sgs ? sgs_mom_dt : nothing,
            "sgs_mom_residence" => flow_method === :sgs ? sgs_mom_residence : nothing,
            "swe_order" => swe_order, "swe_viscosity" => swe_viscosity,
            "manning_n" => manning_n, "friction" => friction_source,
            "friction_sampling" => friction_sampling, "friction_epsg" => friction_epsg,
            "friction_face" => friction_face,
            "sim_duration" => sim_duration, "dt_max" => dt_max, "courant" => courant,
            "dt_floor" => string(dt_floor),
            "dt_source" => string(_dt_source_mode(dt_source)),
            "source_order" => source_order_r,
            # the divergence guard (audit WP B): stops a run, never changes one
            "dt_min" => dt_min, "swe_max_substeps" => flow_method === :swe ? swe_max_substeps : nothing,
            "cell_order" => cell_order, "backend" => backend, "precision" => precision,
            "limiter_stats" => limiter_stats,
            "rainfall_rate_m_per_s" => rainfall_rate,
            "rainfall_series" => rainfall_series, "rainfall_series_name" => rainfall_series_name,
            "rainfall_grid" => rainfall_grid, "rainfall_grid_var" => rainfall_grid_var,
            # 0.11.2: as given (nothing: the file's / mm/h) and as resolved (the rerun pins it)
            "rainfall_units" => rainfall_units,
            "rainfall_quantity" => rain_obj isa RainfallSeries ? string(rain_obj.quantity) :
                                   rain_obj isa RainfallGrid ? string(rain_grid_quantity(rain_obj.src)) : nothing,
            "rainfall_interp" => rain_obj isa Union{RainfallSeries,RainfallGrid} ? string(rain_obj.interp) : nothing,
            "injection_points" => injection_specs, "rainpoints" => rainpoint_specs,
            "inflow_points" => [string.(collect(s)) for s in inflow_specs],
            "source_spread" => source_spread,
            "source_areas" => [[string(a[1]), string(a[2])] for a in source_areas],
            "inflow_bci" => inflow_bci_path, "inflow_bdy" => inflow_bdy_path,
            "bc_file" => bc_file_path, "closed_boundaries" => closed_boundaries,
            "bc_epsg" => bc_epsg, "output_interval" => output_interval,
            "start_depth" => start_depth_source, "start_depth_epsg" => start_depth_epsg,
            "stats_interval" => stats_interval, "flood_depth" => flood_depth,
            "info_steps" => info_steps,
            # checkpoints (USER_GUIDE §4.6a; --rerun drops their flags)
            "checkpoint_every_s" => ckpt_every, "checkpoint_at_s" => ckpt_at,
            "checkpoint_path" => checkpoint_path,
            "mesh_source" => string.(collect(mesh_source)),
            "dem" => dem_source === nothing ? nothing : dem_source.path,
            "dem_method" => dem_method, "dem_samples" => dem_samples,
            "halton_seed" => halton_seed, "sgs_bins" => sgs_bins, "sgs_samples" => sgs_samples,
            "embed_mesh" => embed_mesh, "crs_op" => crs_op_mode(), "crs_eval" => crs_eval_mode(),
            "dem_perturb" => dem_perturb === nothing ? nothing : collect(dem_perturb),
            "start_time" => start_time_utc)
        # 0.13.0: the coordinate operations of this run (also in the mesh's
        # metadata, which the output's /mesh keeps: a rerun registers them)
        record_crs_ops!(mesh_file)
        run = FO.provenance(@__DIR__)
        merge!(run, Dict{String,Any}(
            "argv" => run_argv, "options" => options, "cwd" => pwd(),
            "backend" => string(backend), "precision" => string(precision),
            "threads" => Threads.nthreads(),
            "cell_order" => string(cell_order), "flow_model" => string(flow_method),
            "crs_operations" => crs_ops_json(),
            "started_utc" => FO._nowutc()))
        # --start-time: the /run attribute start_time (FO.start_time; the viewers' dates)
        start_time_utc === nothing || (run["start_time"] = start_time_utc)
        # a run that writes checkpoints: their run_uuid, in the output too
        ckpt_on && (run["run_uuid"] = _new_run_uuid())
        merge!(run, _prep_run_attrs(prep_rec))     # stage C: the prepared mesh (prep_*)
        run_inputs = _run_inputs(friction_source, inflow_specs, inflow_bci_path,
                                 inflow_bdy_path, bc_file_path; rainfall_series, rainfall_grid,
                                 start_depth = start_depth_source, restart = rs, source_areas)
        # --restart: every option and input file against the checkpoint's run
        # (refused before the output is written); the command line that runs
        if rs !== nothing
            run_inputs = FO.input_records(run_inputs)
            _restart_check_run(rs, options, run_inputs)
            isempty(rs.argv_effective) || (run["argv_effective"] = JSON3.write(rs.argv_effective))
        end
        sim_output.enabled && _write_mesh_metadata!(sim_output, mesh_file;
            state       = flow_state,
            run         = run,
            inputs      = run_inputs,
            mesh_source = _run_mesh_source(mesh_source, mesh_file, mesh_modified, embed_mesh;
                                           prep = prep_rec))
        # the initial state, per cell (file order) and in total
        if sim_output.enabled && start !== nothing
            FO.write_initial!(sim_output.path,
                ("volume"      => _to_file_order(sim_output, flow_state.volume),
                 "water_depth" => _to_file_order(sim_output, flow_state.water_depth)),
                Dict{String,Any}("source" => "start_depth", "raster" => abspath(start_depth_source),
                                 "epsg" => something(start_depth_epsg, -1),
                                 "vol_initial_m3" => start.vol_initial, "vol_raster_m3" => start.vol_raster,
                                 "vol_outside_mesh_m3" => start.vol_raster - start.vol_mesh,
                                 "vol_dropped_m3" => start.vol_dropped, "n_dropped_cells" => start.n_dropped,
                                 "n_wet_cells" => start.n_wet))
        end
        if vis !== nothing
            mesh_path = (mesh_source[1] === :load && !mesh_modified) ? mesh_source[2] :
                        _mesh_save_path(mesh_source)
            VisualisationServer.set_run!(vis, _vis_run_record(run, run_inputs, mesh_file, mesh_path,
                                                              flow_state, output_path))
            try   # a static layer: the n each cell uses (simulation order, as the mesh sent)
                VisualisationServer.set_static!(vis, "manning_n", flow_state.manning_n)
            catch e   # the viewer must never stop a run
                @warn "Globe viewer: no Manning's n layer" exception = e
            end
        end
    end
    # 9. Simulation loop
    LIMITER_STATS[] = limiter_stats
    boundary_limiter in (:legacy, :positivity) ||
        throw(ArgumentError("boundary_limiter must be :legacy or :positivity"))
    BOUNDARY_POSITIVITY[] = boundary_limiter === :positivity
    sgs_conveyance in (:twod, :lumped) ||
        throw(ArgumentError("sgs_conveyance must be :twod or :lumped"))
    SGS_CONVEYANCE[] = sgs_conveyance
    SGS_PATH[] = _sgs_path_mode(sgs_path) !== :off
    SGS_PATH_LEVEL[] = _sgs_path_mode(sgs_path) === :off ? SGS_PATH_LEVEL[] : _sgs_path_mode(sgs_path)
    SGS_CRITICAL[] = sgs_critical
    # 0.23.0: the fixes of --sgs-momentum advection (before the state goes to a device)
    _sgs_mom_options!(flow_state.sgs_mom; inflow = sgs_mom_inflow, dt = sgs_mom_dt,
                      residence = sgs_mom_residence)
    limiter_stats && _lstats_reset!(flow_state.edges.n_edges)
    # --restart: the checkpoint's state, output position and statistics; a
    # branch's exact input from t0 (piecewise vol_added); the output records
    # where it starts (/run/restart, /initial at t0)
    resume = rs === nothing ? nothing : _restart_restore!(rs, rs_snap, flow_state, sim_output, method_obj)
    vol_added_offset = rs === nothing ? 0.0 :
        _restart_input_offset(rs, all_sources, rainfall_rate, rain_A, rain_obj)
    rs === nothing || _restart_record!(sim_output, rs, rs_snap)

    # Checkpoints (--checkpoint-every / --checkpoint-at): what every file
    # records is worked out once — the mesh's identity, the input files' checksums
    ckpt_plan = nothing
    if ckpt_on
        ckpt_mesh_path = (mesh_source[1] === :load && !mesh_modified) ? mesh_source[2] :
                         _mesh_save_path(mesh_source)
        mref = _ckpt_mesh_ref(flow_state, mesh; mesh_path = ckpt_mesh_path,
                              cell_order = isempty(cell_perm) ? :file : :spatial, cell_perm,
                              output_path = embed_mesh === :full ? output_path : nothing,
                              prepared_mesh_id = _prepared_mesh_id(prep_rec))
        mref["kind"] == "unsaved" &&
            throw(ArgumentError("checkpoints refer to the mesh, which this run changed and does not save: " *
                                "save the mesh with --meshout FILE.parquet (or write an --output with the mesh embedded)"))
        ckpt_plan = _CheckpointPlan(; every = ckpt_every, every_path = ckpt_every_path, at = ckpt_at,
                                    at_paths = ckpt_at_paths, clock = checkpoint_clock, run,
                                    inputs = FO.input_records(run_inputs), mesh_ref = mref,
                                    output_path = output_path === nothing ? "" : abspath(output_path),
                                    run_uuid = run["run_uuid"], sources = all_sources, rainfall_rate,
                                    parent_state_id = rs === nothing ? "" : rs.state_id,
                                    rainfall = rain_obj, cell_area = rain_A, vol_added_offset,
                                    ghost_bc = UInt8[Int(b) for b in flow_state.ghost_cell_bc])
        ckpt_every === nothing ||
            @info "Checkpoints: every $(ckpt_every) s of wall-clock time and at the end → $ckpt_every_path " *
                  "(overwritten)"
        isempty(ckpt_at) ||
            @info "Checkpoints: at t ≥ $(join(ckpt_at, ", ")) s → $(join(basename.(ckpt_at_paths), ", ")) " *
                  "in $(dirname(ckpt_at_paths[1]))"
        late = filter(>(sim_duration), ckpt_at)
        isempty(late) ||
            @warn "Checkpoints at t = $(join(late, ", ")) s are after the end of the run ($(sim_duration) s): " *
                  "not written"
    end
    # The divergence guard's checkpoint: through the run's plan, or one made
    # only if the guard stops the run (nothing is hashed for a run it does not)
    stop_ckpt = stop_path === nothing ? nothing :
        _StopCheckpoint(stop_path,
            ckpt_plan !== nothing ? Returns(ckpt_plan) :
            _stop_plan_maker(flow_state, mesh, run, run_inputs;
                             mesh_path = (mesh_source[1] === :load && !mesh_modified) ? mesh_source[2] :
                                         _mesh_save_path(mesh_source),
                             cell_perm, embed_output = embed_mesh === :full ? output_path : nothing,
                             prepared_mesh_id = _prepared_mesh_id(prep_rec),
                             output_path = output_path === nothing ? "" : abspath(output_path),
                             sources = all_sources, rainfall_rate,
                             parent_state_id = rs === nothing ? "" : rs.state_id,
                             rainfall = rain_obj, cell_area = rain_A, vol_added_offset,
                             ghost_bc = UInt8[Int(b) for b in flow_state.ghost_cell_bc]))
    tl.source_setup = time() - t0_src
    @info "Starting simulation: duration=$(sim_duration)s  dt_max=$(dt_max)s  courant=$(courant)  " *
          "rainfall=$(round(rainfall_rate*3600*1000, digits=2)) mm/hr  " *
          "sources=$(length(all_sources))  open_bc=$(count(bc -> bc !== Closed, flow_state.ghost_cell_bc))"
    t0 = time()
    # WP5: a GPU run goes through invokelatest, so that it sees the methods
    # CUDA.jl defines when _cuda_backend() loads it
    # 0.6.0: --precision float32 (device backends; surfacewater/precision.jl)
    fp = _check_precision(precision, backend, flow_method)
    compute = backend === :cpu    ? CPUThreads() :
              backend === :gpu    ? _cuda_backend(; precision = fp) :
              backend === :ka_cpu ? KADevice(KernelAbstractions.CPU(); precision = fp) :
              throw(ArgumentError("backend must be :cpu, :gpu or :ka_cpu (got :$backend)"))
    backend === :cpu || @info "Compute backend: $(backend), $(precision) ($(typeof(compute)))"
    # The web viewer's server listens from here: the mesh and run record are
    # set, and the time loop yields to it between steps (0.15.1)
    if _web_vis(vis_mode)
        VisualisationServer.listen!(vis)
        vis_url = "http://localhost:$vis_port/"
        @info "Globe viewer: open $vis_url in your browser"
        vis_open && VisualisationServer.open_browser(vis_url)
    end
    try
        Base.invokelatest(run_simulation!, flow_state, mesh, sim_duration, dt_max,
                          vis, vis_mode, sim_output;
                          method        = method_obj,
                          courant       = courant,
                          dt_floor      = dt_floor,
                          dt_source     = dt_source,
                          source_order  = source_order_r,
                          rainfall_rate = rainfall_rate,
                          rainfall      = rain_obj,
                          all_sources   = all_sources,
                          sgs_diag      = sgs_diag,
                          timing        = tl,
                          backend       = compute,
                          info_steps    = info_steps,
                          vol_initial   = vol_initial,
                          vol_added_offset = vol_added_offset,
                          initial_frame = start !== nothing,
                          resume        = resume,
                          checkpoint    = ckpt_plan,
                          clock         = checkpoint_clock,
                          inputs_meta   = inputs_meta,
                          stop_checkpoint = stop_ckpt,
                          dt_min        = dt_min,
                          swe_max_substeps = swe_max_substeps)
    catch stop_err
        # the divergence guard stopped the run: the output says so (/summary), then the error
        stop_err isa DivergenceError || rethrow()
        _stopped_summary!(sim_output, stop_err, ckpt_plan; wall_simulation = time() - t0,
                          wall_total = time() - t_total)
        if vis !== nothing
            try
                _web_vis(vis_mode) ? VisualisationServer.stop(vis) :
                vis_mode === :makie ? MakieVisualiser.stop(vis) : nothing
            catch
            end
        end
        rethrow()
    end
    tl.simulation = time() - t0
    ckpt_plan === nothing ||
        @info "Checkpoints: $(ckpt_plan.n_writes) written" *
              (ckpt_plan.n_failed > 0 ? ", $(ckpt_plan.n_failed) failed (see the warnings above)" : "")
    sim_output.enabled && FO.write_summary!(sim_output.path, merge(Dict{String,Any}(
        "completed" => true, "n_frames" => sim_output.frame_count, "n_steps" => tl.n_steps,
        "wall_simulation_s" => tl.simulation, "wall_since_start_s" => time() - t_total,
        "wall_first5_steps_s" => tl.first_steps,     # set-up and compilation of the step (0.6.0)
        "vol_initial_m3" => tl.vol_initial,
        "vol_added_m3" => tl.vol_added, "vol_removed_m3" => tl.vol_removed,
        "vol_domain_m3" => tl.vol_domain, "mass_balance_error_m3" => tl.mb_err,
        # conservation alone: what the run started with and the stepping added vs
        # what is stored and left
        "vol_applied_m3" => tl.vol_applied,
        "conservation_error_m3" => tl.vol_initial + tl.vol_applied - tl.vol_domain - tl.vol_removed),
        ckpt_plan === nothing ? Dict{String,Any}() : _ckpt_summary(ckpt_plan),
        # --restart: n_steps and the volumes are the event's; this segment's steps
        rs === nothing ? Dict{String,Any}() :
            Dict{String,Any}("restart_t0" => rs_snap.t, "n_steps_segment" => tl.n_steps - rs_snap.step)))

    # 10. Notify visualiser that the simulation is done, then keep alive for replay
    if vis !== nothing && _web_vis(vis_mode)
        VisualisationServer.notify_complete!(vis)
    end

    if vis !== nothing
        t0_vis = time()
        try
            if _web_vis(vis_mode)
                # FLOODA5_VIS_LINGER=S: keep serving S seconds, then stop
                # (scripted runs, tests); otherwise until Ctrl-C.
                linger = tryparse(Float64, get(ENV, "FLOODA5_VIS_LINGER", ""))
                @info "Simulation complete. Globe viewer at http://localhost:$vis_port"
                if linger === nothing
                    @info "Press Ctrl-C to stop."
                    while !istaskdone(vis.task)
                        sleep(1)
                    end
                else
                    t_end = time() + linger
                    while !istaskdone(vis.task) && time() < t_end
                        sleep(0.1)
                    end
                end
            elseif vis_mode === :makie
                @info "Simulation complete. Close the Makie window or press Ctrl-C."
                while vis.running[]
                    sleep(1)
                end
            end
        catch e
            e isa InterruptException || rethrow(e)
        finally
            @info "Shutting down visualiser..."
            if _web_vis(vis_mode)
                VisualisationServer.stop(vis)
                sleep(0.5)
            elseif vis_mode === :makie
                MakieVisualiser.stop(vis)
            end
        end
        tl.visualiser = time() - t0_vis
    end

    tl.total = time() - t_total
    _print_timing_summary(tl, length(mesh.cells), sim_duration)

    return mesh, flow_state
end

# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

function print_help(exit_code::Int = 0)
    modes_str = join(string.(VIS_MODES), " | ")
    println("""
FloodA5 — 2-D flood inundation on polygon meshes (v$FLOODA5_VERSION)
=================================================================
Meshes of any family: A5 and the other discrete global grids (H3, IGEO7,
ISEA3H, HEALPix, rHEALPix), Cartesian grids (also aligned with a raster),
hexagonal and Voronoi meshes (docs/MESHES.md). Documentation: docs/USER_GUIDE.md.

Usage:
  julia [--threads auto] FloodModel.jl  --meshgen <aoi.geojson>  --meshres <N>
                                        [--meshout <file>]
                                        [--dem <file.tif>]  [--dem-strict]
                                        [--vis [mode]]  [--vis-port PORT]
                                        [--output <file.h5>]
                                        [--output-interval SECS]

  julia [--threads auto] FloodModel.jl  --meshload <mesh.parquet>
                                        [--dem <file.tif>]  [--dem-strict]
                                        [--vis [mode]]  [--vis-port PORT]
                                        [--output <file.h5>]
                                        [--output-interval SECS]

  julia [--threads auto] FloodModel.jl  --meshgen-cartesian <aoi.geojson>  --dx <metres>
                                        [--cartesian-lat-ref <deg>]
                                        [--meshout <file>]
                                        [--dem <file.tif>]  [--dem-strict]
                                        [--vis [mode]]  [--vis-port PORT]
                                        [--output <file.h5>]
                                        [--output-interval SECS]

  julia [--threads auto] FloodModel.jl  --meshgen-dggs <aoi.geojson>  --dggs <family>
                                        (--meshres <N> | --dx <metres>)
                                        [--meshout <file.parquet>]
                                        [--dem <file.tif>]  ...

  julia FloodModel.jl --help

Mesh options (choose one):
  --meshgen  FILE    GeoJSON area of interest. Generates an A5 (pentagon) mesh
                     via pya5. (Other global grids: --meshgen-dggs.)
  --meshres  N       A5 resolution level (required with --meshgen; with
                     --meshgen-dggs, the family's level).
  --meshgen-cartesian FILE
                     GeoJSON area of interest. Generates a rectangular,
                     4-connected Cartesian grid mesh covering the AOI's
                     BOUNDING BOX (not clipped to its polygon shape — see
                     mesh/CartesianGrid.jl). Pure Julia, no Python bridge.
                     Requires --dx.
                     Given a raster (.tif/.tiff/.asc) instead, generates a
                     grid aligned cell-for-cell with it in the raster's own
                     (projected) CRS, with the raster as bed elevation; --dx
                     is not needed (e.g. for comparisons with raster models
                     such as LISFLOOD-FP). Its nodata pixels are dropped and
                     the sides that faced them are closed walls (a --bc-file
                     or .bci FREE entry can open them); --keep-nodata keeps
                     them as inert cells instead.
  --keep-nodata      With --meshgen-cartesian on a raster: keep the nodata
                     pixels as cells with a NaN elevation (inert; the mesh
                     before 0.11.0).
  --crs-op MODE      Coordinate transformations between a raster's CRS (and
                     --bc-epsg) and WGS 84: pinned (default) — one operation
                     per CRS, PROJ's best for the mesh's extent, recorded in
                     the mesh and output, a warning where the extent reaches
                     beyond its area of use; per-point — PROJ's choice per
                     point (before 0.13.0; a seam where a datum shift's area
                     of use ends). Also FLOODA5_CRS_OP.
  --crs-eval WHO     Who evaluates the pinned operations: julia (default) —
                     FloodA5's own evaluation of PROJ's pipeline (tmerc, cart,
                     helmert, …), the same bits on every CPU, so a mesh builds
                     identically on any machine; proj — PROJ itself (platform
                     maths; before 0.17.0). Pipelines with other steps go to
                     PROJ with a warning. Also FLOODA5_CRS_EVAL.
  --dx       METRES  Cartesian cell size (required with --meshgen-cartesian).
                     Cells are exactly square in metres only at
                     --cartesian-lat-ref (default: the AOI's own
                     mid-latitude) — see --cartesian-lat-ref below.
  --cartesian-lat-ref DEG
                     Reference latitude for the --dx metres → degrees
                     conversion (default: AOI bounding-box mid-latitude).
                     Only meaningful with --meshgen-cartesian.
  --meshgen-dggs FILE
                     GeoJSON area of interest. Generates a mesh of the
                     discrete global grid given by --dggs: every cell that
                     intersects the AOI (docs/MESHES.md). Requires --dggs and
                     one of --meshres (the grid's level) or --dx (the level
                     whose mean cell area is nearest dx²; the levels are
                     discrete, so the cells are only roughly dx across).
                     Mesh generation should use --threads 1.
  --dggs     FAMILY  h3 | igeo7 | isea3h | healpix | rhealpix (via
                     mesh/dggs_families.py: h3, DGGAL), or a5 (via pya5, as
                     --meshgen). List a family's levels over an AOI with
                     python mesh/dggs_families.py FAMILY --aoi FILE --list-levels
  --mesh-only        Generate (or load) and save the mesh, then exit without
                     simulating. Implied when there is no water source
                     (rain, point source or inflow) and the boundaries are
                     closed (--closed-boundaries); with open boundaries the
                     run goes ahead.
  --meshout  FILE    Save generated mesh (optional). Extension controls format:
                       .parquet  → GeoParquet  (recommended)
                       .geojson  → GeoJSON
  --meshload FILE    Load a previously saved GeoParquet mesh of any family
                     (A5, another global grid, Cartesian, or a planar family
                     from mesh/mesh_families.py); from here on all are
                     handled alike.
  --prep auto|off|rebuild
                     The prepared mesh (docs/USER_GUIDE.md §2.4): what the
                     model derives from a mesh before it runs (edges,
                     boundary, gradient weights, diamond table, …), kept in
                     X.prep.h5 beside the mesh file X.parquet. auto (default):
                     use it when it matches the mesh file, this code and
                     Julia, else prepare the mesh and write it. off: prepare
                     in memory, no file (same results). rebuild: prepare and
                     write it again. Generating a mesh to a .parquet file, and
                     --mesh-only, write it too.
  --no-prep          = --prep off
  --prep-rebuild     = --prep rebuild
  --prep-file FILE   The prepared file to use (default: beside the mesh).

DEM options:
  --dem      FILE    GeoTIFF elevation file. Samples DEM and bakes elevation
                     into the mesh parquet for future reuse. When used with
                     --meshload: errors if elevation is already present
                     (prevents silent overwrites).
  --dem-strict       Error if any sample point falls outside the DEM extent.
                     Default: assign NaN and continue with a warning.
  --dem-method M     Sampling method: mean (default) or centroid.
                       mean      arithmetic mean of Halton-distributed points
                                 within the cell polygon (better physics).
                       centroid  single bilinear sample at cell centre (fast).
  --dem-samples N    Halton candidate points per cell for --dem-method mean
                     (default: 256).
  --dem-seed N       Halton sequence offset (default: 0). Use different values
                     for independent Monte Carlo uncertainty runs.
  --dem-perturb E,SEED
                     Add seeded uniform noise in [-E, E] m to every valid
                     pixel of the DEM as it is sampled (elevations and SGS
                     tables; recorded in the mesh as dem_perturb). For
                     round-off sensitivity ensembles (test/diag_sgs_roundoff.jl).

Flow model options:
  --flow-model M     Hydraulic engine: standard (default), swe or sgs.
                       standard  Local-inertial (Bates et al. 2010) on cell-mean
                                 elevations, with the --scheme corrections
                                 (default since 0.5.0; fast).
                       swe       Full shallow-water equations (HLLC, hydrostatic
                                 reconstruction, MUSCL + SSP-RK2, cell-mean
                                 elevations). Keeps inertia and advection: use it
                                 where they matter (dam breaks, rapidly varying
                                 or supercritical flow, flow around obstacles);
                                 typically 5-10x more time steps than standard.
                       sgs       Sub-grid sampling: local-inertial with each cell's
                                 hypsometric curve and edge sills from the DEM
                                 (partial wetting, sub-cell channels). Needs SGS
                                 tables: build the mesh with --flow-model sgs, or
                                 load a mesh without elevations with --dem and
                                 --flow-model sgs. Opt-in: local-inertial
                                 hydraulics, so it loses no head at constrictions
                                 (docs/HYDRAULICS.md §9).
  --sgs-bins N       Elevation bins for SGS hypsometric curves (default: 100).
  --sgs-samples N    Working-grid points per cell (its bounding box) for the
                     SGS tables (default: 1600; the grid is never coarser
                     than the DEM's pixels allow, nor finer than a pixel).
  --sgs-connectivity on|off
                     (mesh generation) on (default): a point of a face conveys
                     only from the level at which it is connected, below the
                     water, to the main basins of both cells — a barrier
                     inside a cell closes the faces behind it up to its
                     crest (or to the sill of a gap through it). off: every
                     face point conveys from its own elevation.
  --sgs-sampling bilinear|pixels
                     (mesh generation) bilinear (default): the tables sample
                     a bilinear surface through the DEM's pixel centres on
                     a working grid per cell. pixels: for a Cartesian mesh
                     whose cells are whole blocks of the DEM's pixels
                     (--meshgen-cartesian on a block average of the DEM,
                     cases/scripts/block_dem.jl), the tables are the pixels
                     themselves: a cell stores exactly what the pixels
                     store at each level, and a face's bed is, per pixel
                     pair across it, the higher of the two — what a model
                     on the DEM's own grid has. An error on any other mesh.
  --sgs-path face|cell|off
                     (SGS) the slope across a face is taken over the
                     distance between the wetted areas of the two cells, and
                     the face's flow area is projected on that direction, so
                     a channel crossing cells obliquely keeps its own length
                     and width. face (default, 0.17.0): both cells' wetted
                     areas at the face's flow level (the higher of the two
                     levels, as the flow area). cell (0.7.0–0.16.x; also
                     'on'): each cell's at its own level — a nearly empty
                     cell's level then moves the geometry and the time step
                     (HYDRAULICS §15.17). off: centre-to-centre distance and
                     the face's full cut (as for a wet cell).
  --sgs-critical on|off
                     (SGS) on (default, 0.8.0): no face passes more than
                     critical flow — each strip of the face at its own
                     critical depth below the upstream cell's level (a weir
                     or notch passes at most its weir discharge; the outflow
                     edges too). off: the local-inertial flux alone (0.7.x).
  --sgs-momentum none|advection
                     (SGS; any backend since 0.22.0) momentum terms on the faces (see
                     HYDRAULICS §9.8). none (default): local-inertial, as
                     before. advection: convective momentum carried upwind
                     between faces (momentum conserved where the flow
                     expands, energy where it contracts), so the model loses
                     head at an abrupt widening (Borda–Carnot), draws the
                     water surface down into a contraction, carries
                     supercritical flow and forms hydraulic jumps; the
                     critical-flow limit counts the velocity head and
                     the time step the flow speed. Known limitation: it
                     loses head where a channel crosses the cells obliquely
                     (--sgs-mom-inflow speedcap removes most of it).
  --sgs-mom-inflow projection|speedcap
                     (SGS, with --sgs-momentum advection; 0.23.0, opt-in)
                     the inflow velocity of a face whose flow path is a
                     sub-grid channel. projection (default): the inflow
                     momentum projected on the face's normal — a channel
                     crossing the cells obliquely pays the velocity head of
                     a turn at every face it crosses. speedcap: the inflow
                     faces' own speeds, up to the face's velocity.
  --sgs-mom-dt legacy|area
                     (SGS, with --sgs-momentum advection; 0.23.0, opt-in)
                     the face velocity that caps the time step's flow
                     speed: |Q| over the faces' rate area (legacy, default)
                     or over the kernel's own flow area (area), which a
                     face-level flow path shortened on a steep reach.
  --sgs-mom-residence off|on|F
                     (SGS, with --sgs-momentum advection; 0.23.0, opt-in)
                     a residence-time limit: dt <= F x courant x V/min(I, O)
                     on wet cells through which water passes (on: F = 1),
                     so that the positivity limiter never sets the depth of
                     a steady throughflow (a steep chute). off (default).
  --manning-n N      Global Manning's roughness coefficient (default: 0.03);
                     the n of cells that --friction (or the mesh's own
                     friction column) gives no value.
  --friction FILE    Raster of Manning's n (GeoTIFF, ESRI ASCII grid, any
                     raster GDAL reads). Each cell gets the n of the pixels it
                     covers (--friction-sampling); nodata, NaN and n <= 0
                     pixels give none. With mesh generation (--meshgen…
                     --meshout) the n is saved in the mesh's friction column,
                     which later runs use; at run time --friction replaces a
                     mesh's own column. The n each cell uses is written to the
                     output (/mesh/manning_n).
  --friction-sampling harmonic|centroid
                     harmonic (default, 0.12.0): the area-weighted harmonic
                     mean over the pixels the cell covers, from the exact
                     cell ∩ pixel areas — Wilson & Atkinson (2007), eq. 5,
                     Hydrological Processes 21, 3576–3586,
                     doi:10.1002/hyp.6584; a partly covered cell averages over
                     its covered part. centroid: the raster interpolated at
                     the cell centre (before 0.12.0).
  --friction-epsg CODE
                     The CRS of the --friction raster when the file has none
                     (an ESRI ASCII grid without a .prj). Example: 2169.
  --friction-face harmonic|legacy
                     Manning's n of a face between two cells. harmonic
                     (default, 0.12.0): 2/(1/n_i + 1/n_j) in every flow model
                     (exactly n_i when the two are equal). legacy: the rules
                     before 0.12.0 — min(n_i, n_j) in standard flow, the mean
                     in SGS and in SWE's eddy viscosity. Boundary faces take
                     the cell's n either way; SWE friction is per cell.
  --q-centre-theta N Spatial momentum smoothing parameter θ for the
                     Q-centred scheme (checkerboard suppression).
                     Range [0.0, 1.0]. Default: from --scheme — 1.0 under
                     --scheme recommended; 0.9 (the LISFLOOD-FP value) for
                     standard flow under v0.2 and legacy. θ = 1.0 disables the scheme entirely
                     (pure Bates semi-implicit momentum, no smoothing).
                     Lower values damp oscillations more strongly but
                     reduce inertial accuracy, and the damping grows with
                     the time step. Under --scheme recommended the η filter
                     (--eta-filter) damps the grid-scale modes instead, at a
                     rate that does not depend on Δt (docs/HYDRAULICS.md §8).
  --q-centre-mode legacy|oriented|consistent
                     How Q-centring uses its collinear partner faces (only
                     where --q-centre-theta < 1; identical on Cartesian
                     grids). See docs/HYDRAULICS.md §8.2, §15.4.
                     Default: from --scheme (consistent for standard flow;
                     legacy for --scheme legacy).
                       legacy      partner fluxes as stored. On A5
                                   about two partners in three are oriented
                                   against the edge, so this acts as a
                                   dt-dependent resistance (lower conveyance).
                       oriented    signs corrected; pentagon partners are
                                   not parallel, so this deflects the flow.
                       consistent  signs corrected and each partner mapped
                                   onto the edge normal with the cell
                                   vectors: exact for uniform flow.
  --scheme recommended|v0.2|legacy
                     Default numerical options (since 0.3.0). Each of
                     --gradient-correction, --face-flux-method,
                     --friction-model, --limiter, --cfl-mode,
                     --momentum-model, --q-centre-mode, --q-centre-theta,
                     --boundary-limiter, --eta-filter, --momentum-damping and
                     --momentum-damping-scale that is not given takes the
                     scheme's value; explicit flags always win.
                       recommended (default since 0.3.0)
                         standard: gradient correction on, diamond-wetdry,
                                   vector friction, positivity limiter (also
                                   at open boundaries), local CFL, no
                                   Q-centring, η filter 0.05, normal-depth
                                   open boundaries
                         sgs:      vector friction, positivity limiter (also
                                   at open boundaries), local CFL, no
                                   Q-centring, no gradient correction,
                                   normal-depth open boundaries (since 0.7.0)
                       v0.2    the 0.2.x default
                         standard: gradient correction on, diamond-wetdry,
                                   vector friction, hybrid limiter, local CFL,
                                   consistent Q-centring (θ 0.9)
                         sgs:      vector friction, local CFL (legacy limiter,
                                   no gradient correction, θ = 1)
                       legacy  the pre-2026-10 behaviour (all off/component,
                               unoriented Q-centring θ 0.9)
                     The defaults of each flow model: docs/HYDRAULICS.md
                     (overview); the evidence: §15.
  --gradient-correction on|off
                     The face-normal water-surface gradient on
                     non-orthogonal faces (default: from --scheme — on for
                     standard flow, off for SGS).
                       on   corrected gradient (--face-flux-method below):
                            removes the flow-direction bias of the two-point
                            difference on non-orthogonal meshes.
                       off  the two-point difference between cell centres
                            (the original Bates scheme; exact on Cartesian
                            grids). docs/HYDRAULICS.md §7.
  --gradient-correction-alpha N
                     Scale factor in [0,1] on the tangential (non-orthogonal)
                     correction term when --gradient-correction on is used
                     with --face-flux-method legacy. Default: 1.0 (full
                     over-relaxed correction). alpha=0.0 applies only the
                     orthogonal (direct WSE-difference) term, no tangential
                     correction. Research/diagnostic parameter; has no effect when
                     --face-flux-method diamond is selected (the diamond
                     construction has no separate alpha term).
  --face-flux-method legacy|diamond|diamond-wetdry
                     Selects how dWSE_n (the corrected driving head) is
                     constructed when --gradient-correction is on. Only
                     meaningful together with --gradient-correction on.
                     Default: from --scheme (diamond-wetdry for standard).
                       legacy   cell-centred WLSQ gradient, face-averaged
                                then skewness-corrected.
                       diamond  face-normal derivative computed directly per
                                edge from the two adjacent cells and the
                                edge's two shared vertices (no cell gradient
                                projected onto the face). Falls back to the
                                legacy formula on any edge whose diamond
                                record is degenerate (very rare).
                       diamond-wetdry  as diamond, but the two-point face
                                gradient is used where an edge's vertex
                                stencil includes a dry cell, whose bed
                                elevation would otherwise be taken as a
                                water level.
                     docs/HYDRAULICS.md §7.1–7.2.
  --momentum-model edge|cell|blend
                     Selects how stored inter-step momentum (q_prev in the
                     Bates equation) is represented.
                       edge   (default, every scheme) per-edge scalar — one
                              independent q_prev per face, unchanged Bates
                              (2010) behaviour.
                       cell   Perot-style reconstruction: a single 2D
                              discharge vector (qvec_u, qvec_v) per cell,
                              rebuilt each step by WLSQ from all its face
                              fluxes; q_prev at each face is the projection
                              of the two adjacent cells' vectors onto that
                              face's normal (docs/HYDRAULICS.md §7.3).
                       blend  q_prev = θ·q_face + (1−θ)·(projection
                              of the averaged cell vector), θ from
                              --q-centre-theta. Replaces Q-centring's
                              "most collinear face" average, which is not
                              mesh-general. θ = 1 is pure edge momentum,
                              θ = 0 is exactly 'cell'.
                     NOTE: only wired into the standard-flow solver
                     (step_standard!). Has no effect under
                     --flow-model sgs (a warning is printed if selected
                     together with sgs).
  --friction-model component|vector
                     Discharge magnitude used by the friction term and the
                     Froude limiter.
                     Default: from --scheme (vector; component for legacy).
                       component |q_n|, the face-normal discharge
                              only: Bates (2010) / LISFLOOD-FP ACC. Makes
                              face conductance depend on face orientation
                              (directional bias that refinement cannot remove).
                       vector |q| = sqrt(q_n^2 + q_t^2), with the tangential
                              discharge q_t from the reconstructed cell
                              vectors (rebuilt every step). Rotationally
                              consistent; standard and SGS solvers.
                     docs/HYDRAULICS.md §7.4.
  --limiter legacy|positivity|hybrid
                     Wet–dry / overdraft limiting. Default: from --scheme
                     (positivity for standard flow and SGS; hybrid for
                     standard under --scheme v0.2; legacy under v0.2 for
                     SGS and under --scheme legacy).
                       legacy per-edge volume limiter
                              (h_donor·w/(N·dt)) plus a per-edge donor cap
                              (V/(2N)); both depend on face count and width.
                       positivity  one scale factor per donor cell,
                              s = min(1, V / total outflow), applied to all
                              of its outflows and written back to the stored
                              momentum. Mass-conservative and isotropic.
                       hybrid keeps the per-edge volume limiter and uses the
                              positivity scaling in place of the donor cap.
  --cfl-mode legacy|local
                     Timestep rule. Default: from --scheme (local).
                       legacy 0.7·sqrt(min area)/sqrt(g·h99).
                       local  0.7·min over wet cells of l_i/sqrt(g·h_i),
                              l_i = 4·area/perimeter (= dx on a square).
  --sim-duration S   Simulation duration in seconds (default: 3600). With
                     --restart: the event's end time (after the checkpoint's t).
  --dt-max S         Maximum adaptive timestep in seconds (default: 60).
  --courant C        Courant number of the adaptive timestep, in (0, 1]
                     (default: 0.7, the LISFLOOD-FP/CAESAR value; 0.5 with
                     --flow-model sgs, which is not stable at 0.7 in deep
                     channel flow).
  --dt-floor legacy|none
                     The smallest adaptive timestep of standard flow and SGS.
                     none (default): the CFL step only. legacy: the floor
                     before 0.25.0, 0.1 s, scaled down in proportion on a mesh
                     whose smallest cell is under 1 m; it overrides the CFL
                     step in water deeper than about 5 m on cells of 1 m or
                     less (Courant 0.7), above the scheme's stability limit
                     (a warning says when). (SWE has no floor.)
  --dt-source on|strict|off
                     The source-aware bound on the timestep (default: on, from
                     0.28.0). The step is chosen before its sources are added,
                     and a dry cell sets no limit: on a dry domain the first
                     step was --dt-max long (100 m3/s: 6000 m3 into one cell
                     in 60 s). on: dt^3 <= C^2 l^2 A / (g Q) for every dry
                     cell with point sources (Q their discharge, A the cell's
                     area, l its CFL length) and C^2 l^2 / (g r) for rain of
                     rate r on dry cells — the step whose own dose keeps the
                     CFL condition; a wet cell is left to the CFL step, so a
                     wet domain's timestep is unchanged. strict: the dose on
                     top of the water in the cell, g dt^2 (h + (Q/A) dt) <=
                     C^2 l^2, in every source cell — shorter steps all through
                     an event wherever a point inflow enters a small cell.
                     For every flow model and backend.
                     off: the timestep before 0.28.0.
  --dt-min S         Stop the run when the timestep chosen falls below S
                     seconds (default: 0, off): the divergence guard writes a
                     frame and a checkpoint (<stem>_stop.ckpt.h5) of the state
                     and exits with an error naming the step and the time;
                     --restart continues from that checkpoint (with a lower
                     --dt-min). The last step, shortened to end at
                     --sim-duration, is exempt. (A volume that is not a number
                     stops any run the same way, always.)
  --swe-max-substeps N
                     --flow-model swe: stop the run when a step needs more
                     than N sub-steps (default: 1000; a step sub-steps when
                     its sources need it). The frame and checkpoint are of
                     the state part-way through the step (not restartable).
  --source-order mid|pre|post
                     When rainfall and point sources (inflows, injections)
                     enter a step. mid (default, every flow model): after the
                     face fluxes, before the positivity limit and the volume
                     update (swe: with each sub-step's update), as LISFLOOD-FP;
                     the faces never see water that has not arrived, and a
                     cell passes on what it receives in the same step.
                     pre: before the face fluxes (the default for standard
                     flow and swe before 0.29.0: a strong inflow's own cell
                     can be emptied every step); post: after the step (the
                     sgs default before 0.29.0; not with swe).
  --limiter-stats    (diagnostic) Record how often each limiter and switch
                     binds — Froude cap, volume limiter, donor cap, positivity,
                     diamond wet/dry fallback — by flow-depth band, with an hourly
                     log line and an end-of-run table. Results are unchanged.
  --boundary-limiter legacy|positivity
                     legacy: boundary outflow keeps the volume limiter
                     and the per-step donor cap, both of which scale with 1/Δt.
                     positivity: only "no more than the boundary cell holds".
                     Default: from --scheme (positivity for standard flow
                     and SGS, legacy under v0.2/legacy).
  --sgs-conveyance 2d|lumped
                     (SGS) How a face turns its DEM profile into conveyance.
                     2d (default): K = Σ h^(5/3) over the profile — every strip
                     of the face carries its own Manning flow, the uniform-flow
                     limit of the 2-D equations. lumped: one hydraulic radius
                     A/P for the whole face (kept for the record: overbank it
                     gives the level of a cell-mean bed).
  --eta-filter C_S   (standard flow) Conservative free-surface
                     high-pass filter: water is exchanged across wet faces in
                     proportion to the jump in the WSE residual from a local
                     planar fit, at a rate C_s·√(g h)/ℓ that does not depend on
                     Δt. 0 = off. Default: from --scheme (0.05 for standard
                     flow, 0 under v0.2/legacy).
  --momentum-damping C_M
                     (standard flow, diamond gradient) Damps the
                     circulating part of the face discharges — exactly
                     divergence-free, so it moves no water — at a rate in
                     physical units: eddy viscosity ν = C_m·V·ℓ around each
                     mesh vertex. 0 (default, every scheme) = off. Moves
                     results away from the full shallow-water reference
                     (HYDRAULICS.md §15.10); use it to reduce velocity noise.
  --open-boundary normal|legacy
                     Open (ZeroGradient) boundaries. normal: a free outflow
                     at normal depth — the ghost cell continues the bed slope
                     from the inward neighbour at the boundary cell's depth
                     (default from 0.3.0). legacy: before 0.3.0 — the water
                     slope from the most outward neighbour (along the
                     boundary), which held water back at outlets. Default:
                     from --scheme (normal for recommended, legacy for v0.2
                     and legacy).
  --momentum-damping-scale wave|flow
                     V = √(g h) (wave, default: a numerical floor) or the local
                     flow speed |u| (flow: eddy-viscosity-like).
  --swe-order 1|2    (--flow-model swe) 2 (default): MUSCL reconstruction with
                     SSP-RK2; 1: first order.
  --swe-viscosity C_E
                     (--flow-model swe) eddy viscosity ν_t = C_E·h·u*, u* from
                     Manning; 0 (default) = off. Typical rivers: 0.1–0.6.
  --backend cpu|gpu|ka-cpu
                     Where the time steps run. cpu (default): CPU
                     threads. gpu: an NVIDIA GPU through CUDA.jl (full
                     project environment; every flow model); the state
                     stays on the GPU and is copied back for output and log
                     lines. ka-cpu: the GPU code path on the CPU (testing).
  --precision float64|float32
                     (0.6.0) Working precision of the time steps. float64
                     (default). float32: with --backend gpu (or ka-cpu), for
                     every flow model (sgs since 0.21.0) — fluxes, momentum
                     and the SGS tables in single precision, cell volumes and
                     the mass totals in double, water levels taken relative
                     to a local datum, so mass is conserved as in a float64
                     run and depths agree with it to about 1e-6 m over short
                     runs (longer runs diverge as any two float64 runs with
                     different round-off do). About twice the float64 speed
                     on GPUs with slow double-precision arithmetic (SGS
                     with --sgs-momentum advection too, since 0.22.0).
                     Output files are float64.
  --cell-order spatial|file
                     Order of cells in memory during the simulation.
                     spatial (default) sorts them along a Morton curve —
                     much faster (better cache use); file keeps the mesh
                     file's order. Results agree to round-off; HDF5 output
                     is written in the file's cell order either way.
  --rainfall R       Uniform rainfall rate in mm/hr (default: 0).
  --rainfall-series FILE[:SERIES]
                     Uniform rainfall varying in time: values against time,
                     from a LISFLOOD-FP .rain file, a .bdy file (SERIES
                     picks one of several) or a two-column CSV (time in s,
                     value). Rates in mm/h unless --rainfall-units says
                     otherwise. Each step adds the exact integral over the
                     step. Excludes --rainfall and --rainfall-grid.
  --rainfall-grid FILE.nc[:VARIABLE]
                     Gridded rainfall varying in time, from a netCDF file:
                     VARIABLE (default: the file's only 3-D variable) over
                     x, y, time, its unit from the variable's units
                     attribute (or --rainfall-units). Time in the time
                     variable's unit (hours if none), from the start of the
                     run; CRS from the file. Mapped onto the cells once,
                     conserving the raster's rain over the mesh; cells
                     outside the raster or on nodata get none. Excludes
                     --rainfall and --rainfall-series.
  --rainfall-units U What the values of --rainfall-series / --rainfall-grid
                     are, overriding the file (series default: mm/h):
                       mm, m, kg m-2: the depth that fell over [t_k, t_k+1)
                         (LISFLOOD-FP's dynamic rain: use it to benchmark),
                         spread at a constant rate over the interval; the
                         last at the rate over the previous interval, held;
                       mm/h, mm/s, kg m-2 s-1, m/s: a rate (recommended).
  --rainfall-interp linear|step
                     How rates vary between the times: linear (default for
                     rates: the rate at each time, linear between, the first
                     and last held outside) or step (the rate over
                     [t_k, t_k+1), none before the first time, the last held).
                     Depths per interval are always step; linear with depths
                     is refused.
  --injection-point LAT,LON,RATE
                     Add a point source at (lat, lon) with volumetric flow rate
                     RATE (m³/s). Repeatable for multiple sources.
                     Example: --injection-point -43.386,172.648,0.5
  --rainpoint LAT,LON,RATE_MM_HR
                     Add a localised rainfall source at (lat, lon) with intensity
                     RATE_MM_HR (mm/hr) applied to the area of the single nearest
                     cell only. Unlike --rainfall (which is applied to every cell),
                     this injects water into one cell — useful for point-source
                     testing and validation on flat meshes. Repeatable.
                     Example: --rainpoint -43.531,172.636,50.0

  --inflow-point LAT,LON,FILE[,LABEL]
                     Add a time-varying fluvial inflow at (lat, lon) driven by FILE.
                     FILE is a two-column CSV (t_s, Q_m3s), a LISFLOOD-FP .bdy file,
                     or a .bdy file with multiple series (use LABEL to select one).
                     LABEL defaults to the filename stem. Repeatable.
                     Example: --inflow-point -43.386,172.648,waimakariri.csv,Waimakariri

  --source-spread N  Share every point source (--injection-point, --inflow-point,
                     a .bci P entry) over the N cells nearest its point, in
                     proportion to their areas (inert cells left out). Default 1:
                     the nearest cell. A strong source in one small cell cannot
                     leave it within a step: the log warns when a source needs more
                     than 1 m of depth at the Froude limit to pass its peak.
  --source-area LABEL=GEOJSON
                     The cells of the source LABEL (an --inflow-point's LABEL, a
                     .bci QVAR entry's series): those whose centres lie inside
                     the polygon, shared by area (overrides --source-spread for
                     it). GEOJSON is a file or the GeoJSON text (Polygon,
                     MultiPolygon, Feature or FeatureCollection; longitude,
                     latitude in WGS 84). Repeatable.

  --inflow-bci FILE  Load inflow configuration from a LISFLOOD-FP .bci file.
                     P (point) entries: QVAR a hydrograph from a companion
                     .bdy time-series file, QFIX a constant inflow (m³/s),
                     FREE open outflow at the nearest boundary side.
                     N/E/S/W X1 X2 (x range for N/S, y for E/W) entries: the
                     boundary sides facing that way within the range on the
                     domain's outer edge — FREE opens them, CLOSED closes
                     them, QFIX/QVAR (m²/s per unit width) close them and add
                     q × width as inflow. Each selection is logged.
                     HFIX/HVAR and F entries are not supported (logged).
                     Example: --inflow-bci carlisle_inflows.bci

  --inflow-bdy FILE  Explicit path to the LISFLOOD-FP .bdy time-series file used
                     by QVAR entries in --inflow-bci. By default, FloodA5 looks
                     for a .bdy file with the same stem as the .bci file in the
                     same directory. Use this flag when the two files have
                     different names or are in different directories.
                     Example: --inflow-bdy test/carlisle/carlisle_wgs84.bdy

Boundary condition options:
  --bc-file FILE     GeoJSON file specifying boundary condition types per segment.
                     Each feature must have a "bc_type" property: Closed,
                     ZeroGradient, or Critical.  Boundary cells within 1.5× the
                     cell diameter of each feature are assigned the specified type.
                     Default if omitted: ZeroGradient (open outflow) for all
                     boundary cells.
  --closed-boundaries
                     Every boundary side starts closed (no outflow); .bci and
                     --bc-file entries then open the sides they name (as in
                     LISFLOOD-FP). Useful for mass-balance benchmarking and
                     catchment studies.
  --bc-epsg CODE     Treat coordinates in --inflow-bci files as projected
                     (easting/northing) in the given EPSG code (points are
                     converted to lon/lat, the boundary sides into the CRS
                     for N/E/S/W ranges). Default: decimal degrees WGS 84.
                     Example: --bc-epsg 27700  (British National Grid)

Initial state:
  --start-depth FILE Start from the water depth (m) in a raster instead of a
                     dry domain: GeoTIFF, ESRI ASCII grid (e.g. a LISFLOOD-FP
                     .wd file) or any raster GDAL reads. Each cell gets the
                     volume the raster holds over it, sum of depth × area of
                     cell ∩ pixel (exact polygon clipping in the raster's CRS),
                     so the start volume is the same on any mesh covering the
                     same ground; the depth follows from the volume (SGS:
                     through the cell's level–volume table). Nodata, NaN and
                     negative depths count as 0; cells with NaN elevation stay
                     dry. The initial state is written as an output frame at
                     t = 0 and as /initial (docs/DATA_FORMATS.md §2).
  --start-depth-epsg CODE
                     The CRS of the --start-depth raster when the file has
                     none (an ESRI ASCII grid without a .prj); a raster without
                     a CRS is refused otherwise. Example: 2169 (LUREF).

Visualisation options:
  --vis [MODE]       Enable visualisation (off by default).
                     Available modes: $modes_str
                     Omitting MODE gives 'makie' (the GLMakie window).
                     'cesium', 'giro3d': the web globe viewer (CesiumJS or
                     Giro3D) at http://localhost:PORT, with Google 3D tiles
                     when FLOODA5_CESIUM_ION_TOKEN is set (docs/USER_GUIDE.md
                     §6.2). The server offers both: /viz/cesium/index.html,
                     /viz/giro3d/index.html. It listens (and its address is
                     printed) once the run is set up, just before the time
                     loop; frames are taken only while a viewer is
                     connected, paced to keep it within 5 % of wall time.
  --vis-port PORT    Port for the globe viewer's server (default: 8080).
  --open             With --vis cesium|giro3d: open the viewer in the
                     default browser when it listens.

Output options:
  --output FILE      Write HDF5 simulation output (default: off). The file
                     (format 2, since 0.4.0; docs/DATA_FORMATS.md) records the
                     version, git commit, command line, resolved options,
                     input files and the mesh, so the run can be reproduced
                     with --rerun.
  --output-interval  Seconds of simulation time between output snapshots
                     (default: 60.0).
  --stats-interval S Statistics over the run in the output (/statistics:
                     maximum depth and its time, maximum speed and D·V, the
                     ARR class, time of first flooding, duration): updated
                     every S seconds of simulation time, 0 = every step
                     (default: at the output snapshots, at no extra cost;
                     shorter intervals sync a GPU run and compute speeds
                     that often).
  --flood-depth M    Their flooded threshold (m; default 0.1).
  --info-steps N     Steps between the progress lines in the log (time, Δt,
                     wet cells, maximum depth, mass balance; default 1000).
                     Log only: results do not change. A GPU run copies its
                     state to the host for each line.
  --start-time T     The date and time of t = 0 (ISO 8601 with its zone:
                     2005-01-07T00:00Z, 2005-01-07T01:00+01:00; a date
                     alone is midnight UTC). Stored in UTC in the output
                     (/run start_time): the globe viewers show dates and
                     place the sun by it. Results do not change; a restart
                     keeps the checkpoint run's start time.
  --embed-mesh full|geometry
                     full (default): store a copy of the mesh file in the
                     output. geometry: store only the cell polygons and the
                     mesh file's checksum (for sweeps on a large SGS mesh);
                     --rerun then needs the original mesh file, unchanged.
  --rerun FILE.h5    Run again exactly the simulation recorded in FILE.h5,
                     from its embedded mesh and input files. Output goes to
                     FILE_rerun.h5 unless --output is given; any other flag
                     given with --rerun replaces the recorded one.
  --replay FILE.h5   Replay a recorded run in the GLMakie viewer (the
                     --vis makie window, with a frame slider); runs no
                     simulation. Options: --fps N, --var depth|saturation|
                     volume|velocity|ring, --from T, --paused, --png OUT.png,
                     --mesh FILE.parquet (format-1 files only). Same as
                     visualisation/replay.jl FILE.h5 [options].
                     With --vis cesium|giro3d [--vis-port P]: in the web
                     globe viewer instead (visualisation/web_replay.jl;
                     also --offset M, --autoplay, --open).

Checkpoint options (off by default; docs/USER_GUIDE.md §4.6a):
  --checkpoint-every DUR
                     Save the model state every DUR of wall-clock time
                     (N, Ns, Nm or Nh; e.g. 30m), counted from the end of
                     the previous write, to one file that each write
                     replaces; and once more at the end of the run.
  --checkpoint-at T1,T2,…
                     Save the state at simulation times (N, Ns, Nm, Nh or
                     Nd; e.g. 1h,6h,1d): at the end of the first step with
                     t ≥ Tk (the step is not shortened), a file each,
                     <stem>_t<Tk in s, 6 digits>s.ckpt.h5 (e.g.
                     run_t003600s.ckpt.h5).
  --checkpoint-path P
                     The --checkpoint-every file, and the --checkpoint-at
                     files' stem (P without .ckpt.h5). Default: the
                     output's name, <output>.ckpt.h5. Required without
                     --output; must differ from it and from the input
                     files. Checkpoints point to the mesh: a mesh
                     generated by the run must be saved (--meshout
                     FILE.parquet) or embedded in the output.
                     A checkpoint never changes the run; a failed write is
                     a warning and the run carries on. --rerun drops these
                     flags.
  --restart FILE [flags…]
                     Continue the run FILE (a checkpoint) was taken from, as
                     it would have gone on, bit for bit: its command line
                     and mesh (as recorded in the checkpoint), the flags
                     given replacing their stored values, from its state.
                     --output is required (a new file, with the frames
                     after the checkpoint's t; statistics, step count and
                     volumes are the whole event's); --sim-duration is the
                     end time. Only the end time, output, frame interval,
                     backend, log, checkpoints and viewer may change: another
                     mesh, model, scheme, precision, cell order, source,
                     boundary, friction, Courant number or statistics option
                     is refused unless --restart-mode branch is given. A
                     checkpoint whose data fail their checks is refused;
                     different code is a warning. --rerun of a restarted
                     output restarts from the same checkpoint (it must still
                     hold the same state).
  --restart-mode continuation|branch
                     With --restart. continuation (default): the run, on.
                     branch: a scenario branch from the checkpoint's state —
                     rain, point sources, inflows, boundaries, friction
                     (flagged as a physics change), Courant number, Δt cap,
                     source order (a warning) and statistics options may
                     change; the model, scheme and mesh may not. Giving one
                     flag of a group replaces the stored group: rain
                     (--rainfall, --rainfall-series, --rainfall-grid),
                     point sources (--injection-point, --rainpoint,
                     --inflow-point), boundaries (--bc-file, --inflow-bci,
                     --closed-boundaries). Sources keep the event's clock;
                     vol_added = vol_added(t0) + new input since t0; a ghost
                     edge whose boundary changes starts with no momentum;
                     changed statistics options start the statistics at t0.
  --restart-clear GROUP[,GROUP…]
                     With --restart: drop the stored rain, sources and/or
                     boundaries group without a replacement (a branch).
  --restart-stats continue|reset
                     With --restart: continue the parent's statistics
                     (default) or start them again with the state at t0.

Examples:
  # A 20 m Cartesian mesh with elevations from a DEM (generated once, reused)
  julia --project=. --threads 1 FloodModel.jl \\
      --meshgen-cartesian aoi.geojson --dx 20 --dem dem.tif \\
      --meshout mesh.parquet --mesh-only

  # Two hours of 10 mm/h rain with the default engine, Manning's n from a raster
  julia --project=. --threads auto FloodModel.jl \\
      --meshload mesh.parquet --friction land_use_n.tif \\
      --rainfall 10 --sim-duration 7200 --output sim.h5

  # An A5 mesh with SGS tables, then an SGS run on a GPU
  julia --project=. --threads 1 FloodModel.jl \\
      --meshgen aoi.geojson --meshres 18 --dem dem.tif \\
      --flow-model sgs --meshout mesh_sgs.parquet --mesh-only
  julia --project=. FloodModel.jl \\
      --meshload mesh_sgs.parquet --flow-model sgs --backend gpu \\
      --inflow-bci inflows.bci --sim-duration 86400 --output sim_sgs.h5

Cell sizes: --meshgen-dggs and --meshgen-cartesian take --dx (metres); A5
levels (--meshres) are tabulated in docs/A5_QUIRKS.md §5 and every family's
levels near flood-model cell sizes in docs/MESHES.md §2 (A5 level 18 is
about 22 m across, level 16 about 89 m, level 14 about 355 m).
""")
    exit(exit_code)
end

"""
    _pop_flag(args, flag) → (value or nothing, args without the flag and its value)

The value of the first `flag` in `args` (the argument after it), `nothing`
if the flag is not there. A flag that is the last argument has no value: an
`ArgumentError`. (Until 0.26.0 it was dropped without a word, and the run
went on with the flag's default — `… --output-interval` at the end of a
command line gave frames every 60 s.)
"""
function _pop_flag(args::Vector{String}, flag::String)
    idx = findfirst(==(flag), args)
    idx === nothing && return (nothing, args)
    idx == length(args) &&
        throw(ArgumentError("$flag needs a value (it is the last argument, with nothing after it)"))
    return (args[idx + 1], deleteat!(copy(args), [idx, idx + 1]))
end

"""
    _flag_number(T, flag, val; min, max, xmin = false, xmax = false, finite = true) → T

The value `val` of the command-line flag `flag` as a number of type `T`
(`Int` or `Float64`), checked: a number at all, not NaN, finite (unless
`finite = false`), and within `min`…`max` (`xmin`/`xmax`: the bound itself
excluded). An `ArgumentError` names the flag, the range and the value given.
"""
function _flag_number(::Type{T}, flag::AbstractString, val::AbstractString; min = nothing, max = nothing,
                      xmin::Bool = false, xmax::Bool = false, finite::Bool = true) where {T<:Real}
    x = tryparse(T, strip(val))
    x === nothing &&
        throw(ArgumentError("$flag needs $(T <: Integer ? "a whole number" : "a number") (got '$val')"))
    ok = !isnan(x) && (!finite || isfinite(x)) &&
         (min === nothing || (xmin ? x > min : x >= min)) &&
         (max === nothing || (xmax ? x < max : x <= max))
    if !ok
        lo = min === nothing ? "" : (xmin ? "> " : "≥ ") * string(min)
        hi = max === nothing ? "" : (xmax ? "< " : "≤ ") * string(max)
        rng = isempty(lo) && isempty(hi) ? (finite ? "a finite number" : "a number") :
              isempty(hi) ? lo : isempty(lo) ? hi : lo * " and " * hi
        throw(ArgumentError("$flag must be $rng (got '$val')"))
    end
    return x
end

function _pop_bool(args::Vector{String}, flag::String)
    idx = findfirst(==(flag), args)
    idx === nothing && return (false, args)
    return (true, deleteat!(copy(args), idx))
end


# ---------------------------------------------------------------------------
# SGS hypsometric diagnostic window
# ---------------------------------------------------------------------------
# Opens a second GLMakie figure showing depth/area curves for the source cell
# and its immediate neighbours.  Updates every visualisation interval so you
# can watch the water surface rise and fall within each cell's storage curve.
# ---------------------------------------------------------------------------

"""
    SGSDiagnostic

Holds the Observables and axis references for the SGS diagnostic figure so
that `_update_sgs_diagnostic!` can update them without recreating the figure.
"""
struct SGSDiagnostic
    fig          :: Any
    cell_indices :: Vector{Int}
    cell_labels  :: Vector{String}
    wse_obs      :: Vector{Any}    # Observable{Vector{Float64}} — current WSE per cell
    axes         :: Vector{Any}
    time_obs     :: Any            # Observable{String} — sim time label
    label_obs    :: Vector{Any}    # Observable{String} — stats text per cell
end

"""
    _open_sgs_diagnostic(state, source_idx) → SGSDiagnostic | nothing

Open a GLMakie figure showing the hypsometric storage curve (bed area vs
elevation) for the source cell and each of its neighbours.  A horizontal
line on each subplot shows the current water surface elevation.

Returns `nothing` if GLMakie is not loaded or SGS tables are absent.
"""
function _open_sgs_diagnostic(state::FlowState, source_idx::Int)
    isempty(state.sgs_tables) && return nothing
    isdefined(MakieVisualiser, :GLMakie) || return nothing
    GM = MakieVisualiser.GLMakie

    # Collect source + up to 5 neighbours from adj_matrix
    nbr_indices = Int[]
    for slot in 1:5
        j = state.adj_matrix[slot, source_idx]
        j > 0 && push!(nbr_indices, j)
    end
    cell_indices = vcat([source_idx], nbr_indices)
    n_panels     = length(cell_indices)

    # Find the edge sill between source and each neighbour from the EdgeList.
    # edge_sill[k] = sill elevation for the edge between source and cell_indices[k]
    #              = NaN for the source cell itself (k=1) or if edge not found.
    edge_sills = fill(NaN, n_panels)
    for e in 1:state.edges.n_edges
        ci = state.edges.cell_i[e]
        cj = state.edges.cell_j[e]
        for (k, idx) in enumerate(cell_indices)
            k == 1 && continue   # skip source-vs-source
            if (ci == source_idx && cj == idx) || (cj == source_idx && ci == idx)
                edge_sills[k] = state.edges.sill[e]
            end
        end
    end

    cell_labels = String[]
    for (k, ci) in enumerate(cell_indices)
        push!(cell_labels, k == 1 ? "source [$(ci)]" : "nbr$(k-1) [$(ci)]")
    end

    ncols = max(2, ceil(Int, n_panels / 2))
    nrows = ceil(Int, n_panels / ncols)
    fig   = GM.Figure(size=(320*ncols, 300*nrows + 30),
                      title="SGS Hypsometric Diagnostic")

    time_obs = GM.Observable("t = 0.00 h")
    GM.Label(fig[0, 1:ncols], time_obs;
             fontsize=13, halign=:center, tellwidth=false)

    axes      = Any[]
    wse_obs   = Any[]    # Observable{Vector{Float64}} — current WSE per cell
    label_obs = Any[]    # Observable{String} — stats text per cell

    for (k, ci) in enumerate(cell_indices)
        tbl  = state.sgs_tables[ci]
        row  = ceil(Int, k / ncols)
        col  = ((k-1) % ncols) + 1
        ax   = GM.Axis(fig[row, col];
                   title     = cell_labels[k],
                   xlabel    = "Wetted area (m²)",
                   ylabel    = "Elevation (m)",
                   titlesize = 11, xlabelsize = 9, ylabelsize = 9)

        # Static hypsometric curve
        GM.lines!(ax, tbl.area_curve, tbl.elev_bins; color=:steelblue, linewidth=2)
        GM.band!(ax, tbl.area_curve,
                 fill(tbl.z_min, length(tbl.elev_bins)),
                 tbl.elev_bins; color=(:steelblue, 0.15))

        # z_min / z_max reference lines (dashed grey)
        GM.hlines!(ax, [tbl.z_min, tbl.z_max]; color=:gray60, linewidth=1, linestyle=:dash)

        # Edge sill line (dotted green) — shows whether terrain blocks flow from source
        if k > 1 && isfinite(edge_sills[k])
            GM.hlines!(ax, [edge_sills[k]]; color=:forestgreen, linewidth=1.5, linestyle=:dot)
        end

        # Live WSE line (red)
        wse_init = A5Grid.wse_from_volume(tbl, state.volume[ci])
        obs_wse  = GM.Observable([wse_init])
        push!(wse_obs, obs_wse)
        GM.hlines!(ax, obs_wse; color=:tomato, linewidth=2)

        # Text overlay: WSE, volume, depth above z_min, and (for nbrs) edge sill
        depth_init = wse_init - tbl.z_min
        sill_str   = (k > 1 && isfinite(edge_sills[k])) ?
                     "\nsill=$(round(edge_sills[k], digits=1))m" : ""
        obs_txt = GM.Observable(
            "WSE=$(round(wse_init,digits=2))m  d=$(round(depth_init,digits=3))m$(sill_str)")
        push!(label_obs, obs_txt)
        GM.text!(ax, 0.02, 0.97; text=obs_txt, space=:relative,
                 align=(:left, :top), fontsize=8, color=:black)

        push!(axes, ax)
    end

    GM.display(GM.Screen(), fig)
    @info "SGS diagnostic window opened: $(n_panels) cells (source + neighbours)"
    for (k, ci) in enumerate(cell_indices)
        k == 1 && continue
        sill_info = isfinite(edge_sills[k]) ?
            "sill=$(round(edge_sills[k],digits=2))m" : "sill=NaN (edge not in EdgeList!)"
        tbl = state.sgs_tables[ci]
        @info "  $(cell_labels[k]): z_min=$(round(tbl.z_min,digits=2))m  $sill_info"
    end

    return SGSDiagnostic(fig, cell_indices, cell_labels, wse_obs, axes, time_obs, label_obs)
end

"""
    _update_sgs_diagnostic!(diag, state, t)

Update the WSE horizontal lines and time label on the SGS diagnostic figure.
Called every visualisation frame alongside `push_frame!`.
`t` is the current simulation time in seconds.
"""
function _update_sgs_diagnostic!(diag::SGSDiagnostic, state::FlowState, t::Float64)
    diag === nothing && return
    isempty(state.sgs_tables) && return
    for (k, ci) in enumerate(diag.cell_indices)
        ci > length(state.sgs_tables) && continue
        tbl   = state.sgs_tables[ci]
        wse   = A5Grid.wse_from_volume(tbl, state.volume[ci])
        depth = wse - tbl.z_min
        diag.wse_obs[k][] = [wse]
        if k <= length(diag.label_obs)
            diag.label_obs[k][] = "WSE=$(round(wse,digits=2))m  d=$(round(depth,digits=3))m"
        end
    end
    diag.time_obs[] = "t = $(round(t / 3600.0, digits=2)) h"
end

"""
    _convert_coords_to_lonlat(x, y, epsg) → (lon, lat)

Convert projected coordinates (x=easting, y=northing) in the given EPSG CRS
to WGS 84 decimal degrees, with the run's one coordinate operation for that
CRS (`A5Grid.to_wgs84!`, mesh/CRSOps.jl; GDAL's per-point choice under
`--crs-op per-point`). Used when --bc-epsg is specified for .bci files with
projected coordinates.
"""
function _convert_coords_to_lonlat(x::Float64, y::Float64, epsg::Int)
    try
        # 0.13.0: the CRS's one operation for the run (mesh/CRSOps.jl; the
        # DEM's when it is the same CRS); GDAL's per-point choice under
        # --crs-op per-point
        xs = [x];  ys = [y]
        to_wgs84!(xs, ys, "EPSG:$epsg"; what = "the boundary points")
        lon_out, lat_out = xs[1], ys[1]

        # Sanity check — if still out of WGS84 range something is wrong.
        if abs(lon_out) > 180.0 || abs(lat_out) > 90.0
            @warn "_convert_coords_to_lonlat: output " *
                  "(lon=$(round(lon_out,digits=3)), lat=$(round(lat_out,digits=3))) " *
                  "is outside WGS84 range after transform from EPSG:$epsg. " *
                  "Check that the input coordinates are in the stated CRS."
        end

        return (lon_out, lat_out)
    catch e
        @warn "_convert_coords_to_lonlat: failed to convert ($x, $y) from EPSG:$epsg to WGS84: $e. Using coordinates as-is."
        return (x, y)
    end
end

function main(args=String[])
    profile = get(ENV, "DEBUG_PROFILE_NAME", "Production/Shell")
    @debug "Model profile:" profile=profile args=args

    #args = copy(ARGS)
    if isinteractive()
        # From the REPL: run from the repository root, as the command line does
        repo = @__DIR__
        pwd() != repo && cd(repo)
    end
    @info "Arguments passed: $(args)"

    ("--help" in args || "-h" in args) && print_help(0)
    if "--version" in args || "-v" in args
        println("FloodA5 v$FLOODA5_VERSION")
        exit(0)
    end

    # --replay FILE.h5 [options]: show a recorded run in the GLMakie viewer
    # (visualisation/replay.jl). Runs no simulation, so like --rerun it is
    # handled before any other flag and never reaches a run record.
    rp = findfirst(==("--replay"), args)
    if rp !== nothing
        # --replay FILE.h5 --vis cesium|giro3d [--vis-port P]: a web globe viewer
        vi = findfirst(==("--vis"), args)
        wv = vi === nothing ? "" : get(args, vi + 1, "")
        if wv in ("cesium", "giro3d")
            isdefined(Main, :web_replay_main) ||
                Base.include(Main, joinpath(@__DIR__, "visualisation", "web_replay.jl"))
            rest = String.(deleteat!(copy(args), sort([rp, vi, vi + 1])))
            return Base.invokelatest(Main.web_replay_main, ["--viewer", wv, rest...])
        end
        vi === nothing || wv == "makie" ||
            error("--replay: --vis must be makie (default), cesium or giro3d")
        vi === nothing || (args = deleteat!(copy(args), [vi, vi + 1]))
        rp = findfirst(==("--replay"), args)
        isdefined(MakieVisualiser, :replay) ||
            error("--replay needs the GLMakie viewer: unset FLOODA5_NO_VIS")
        isdefined(Main, :replay_main) ||
            Base.include(Main, joinpath(@__DIR__, "visualisation", "replay.jl"))
        return Base.invokelatest(Main.replay_main, String.(deleteat!(copy(args), rp)))
    end

    # --rerun FILE.h5 [overrides…] (0.4.0): the run recorded in an output file
    rr = findfirst(==("--rerun"), args)
    if rr !== nothing
        h5 = get(args, rr + 1, nothing)
        h5 === nothing && (println("ERROR: --rerun needs an output file\n"); print_help(1))
        overrides = String.(deleteat!(copy(args), [rr, rr + 1]))
        "--restart" in overrides &&
            throw(ArgumentError("--rerun and --restart exclude each other (the --rerun of a restarted " *
                                "output restarts from its checkpoint again)"))
        out_val, _ = _pop_flag(copy(overrides), "--output")
        out = something(out_val, splitext(h5)[1] * "_rerun.h5")
        ri = FO.run_info(h5)
        here = FO.provenance(@__DIR__)
        if get(ri, "git_commit", "") != here["git_commit"] || get(ri, "git_dirty", false) || here["git_dirty"]
            @warn "Re-running with different code: results may not be bit-identical" recorded_version =
                get(ri, "flooda5_version", "?") recorded_commit = get(ri, "git_commit", "?") recorded_dirty =
                get(ri, "git_dirty", false) current_version = FLOODA5_VERSION current_commit =
                here["git_commit"] current_dirty = here["git_dirty"]
        end
        new_args = FO.rerun_argv(h5; output = out, workdir = mktempdir(), overrides = overrides)
        @info "Re-running $h5 → $out" new_args
        # 0.13.0: the run's coordinate operations, used again (run_flood_model)
        _RERUN_CRS_OPS[] = string(get(ri, "crs_operations", ""))
        # a restarted output: its checkpoint must still hold the state it continued
        _RERUN_STATE_ID[] = string(get(get(ri, "restart", Dict{String,Any}()), "state_id", ""))
        try
            return main(new_args)
        finally
            _RERUN_CRS_OPS[] = ""
            _RERUN_STATE_ID[] = ""
        end
    end

    # --restart CHECKPOINT [overrides…] (checkpoint design §3; USER_GUIDE §4.6a):
    # the checkpoint run's command line with the overrides (FO.restart_argv),
    # run with the checkpoint's state as the initial state (run_flood_model)
    rsi = findfirst(==("--restart"), args)
    if rsi !== nothing
        ck = get(args, rsi + 1, nothing)
        (ck === nothing || startswith(ck, "--")) && throw(ArgumentError("--restart needs a checkpoint file"))
        overrides = String.(deleteat!(copy(args), [rsi, rsi + 1]))
        # --restart-mode, --restart-stats, --restart-clear: the restart's own (boundaryinputs/restart.jl)
        overrides, rmode, rstats, rclear = _restart_cli(overrides)
        spec = _restart_spec(ck; overrides, argv = String.(copy(args)), expect_state_id = _RERUN_STATE_ID[],
                             mode = rmode, stats = rstats, clear = rclear)
        @info "Restarting from $ck" spec.argv_effective
        crs_before = _RERUN_CRS_OPS[]
        _RERUN_CRS_OPS[] = string(get(spec.info["run"], "crs_operations", ""))   # the checkpoint run's
        _RESTART[] = spec
        try
            return main(copy(spec.argv_effective))
        finally
            _RESTART[] = nothing
            _RERUN_CRS_OPS[] = crs_before
        end
    end
    run_argv = String.(copy(args))   # recorded in the output (before flags are consumed)
    # (inside --restart: the restart, and the command line as given for the record)
    restart_spec = _RESTART[]
    _RESTART[] = nothing
    restart_spec === nothing || (run_argv = restart_spec.argv)
    for f in ("--restart-mode", "--restart-stats", "--restart-clear")
        f in args && throw(ArgumentError("$f is used with --restart CHECKPOINT"))
    end

    # --vis [mode]
    vis_mode = :none
    vis_idx  = findfirst(==("--vis"), args)
    if vis_idx !== nothing
        next = get(args, vis_idx + 1, "")
        if !isempty(next) && !startswith(next, "-") && Symbol(next) in VIS_MODES
            vis_mode = Symbol(next)
            deleteat!(args, [vis_idx, vis_idx + 1])
        else
            vis_mode = :makie        # bare --vis (0.8.3: was cesium)
            deleteat!(args, vis_idx)
        end
    end

    # --vis-port
    vis_port_val, args = _pop_flag(args, "--vis-port")
    vis_port = vis_port_val !== nothing ? _flag_number(Int, "--vis-port", vis_port_val; min = 1, max = 65535) : 8080
    # --open (0.15.1): open the web viewer in the default browser once it listens
    vis_open, args = _pop_bool(args, "--open")

    # --meshgen / --meshres / --meshout / --meshload / --mesh-only
    meshgen_val,  args = _pop_flag(args, "--meshgen")
    meshres_val,  args = _pop_flag(args, "--meshres")
    meshout_val,  args = _pop_flag(args, "--meshout")
    meshload_val, args = _pop_flag(args, "--meshload")
    mesh_only,    args = _pop_bool(args, "--mesh-only")

    # --meshgen-cartesian / --dx / --cartesian-lat-ref (cartesian-formulation
    # branch). A third mesh-generation mode alongside --meshgen (A5) and
    # --meshload — see mesh/CartesianGrid.jl. Generates a rectangular,
    # 4-connected grid over the AOI's BOUNDING BOX (not polygon-clipped —
    # see that file's module comment for why), with square cells of
    # approximately --dx metres on a side.
    meshgen_cart_val, args = _pop_flag(args, "--meshgen-cartesian")
    dx_val,           args = _pop_flag(args, "--dx")
    cart_lat_ref_val, args = _pop_flag(args, "--cartesian-lat-ref")
    # --keep-nodata (0.11.0): a raster's nodata pixels stay cells (NaN, inert)
    keep_nodata,      args = _pop_bool(args, "--keep-nodata")
    # --crs-op pinned|per-point (0.13.0): coordinate operations CRS ↔ WGS 84
    crs_op_val,       args = _pop_flag(args, "--crs-op")
    crs_eval_val,     args = _pop_flag(args, "--crs-eval")
    crs_eval_val === nothing || crs_eval_val in ("julia", "proj") ||
        (println("ERROR: --crs-eval must be julia or proj (got $crs_eval_val)
"); print_help(1))
    crs_op_val === nothing || crs_op_val in ("pinned", "per-point") ||
        (println("ERROR: --crs-op must be pinned or per-point (got $crs_op_val)\n"); print_help(1))

    # --meshgen-dggs / --dggs (0.8.1): a discrete-global-grid mesh, at
    # --meshres N or at the level nearest --dx metres (mesh/DGGSGrid.jl)
    meshgen_dggs_val, args = _pop_flag(args, "--meshgen-dggs")
    dggs_val,         args = _pop_flag(args, "--dggs")

    # --dem / --dem-strict / --dem-method / --dem-samples / --dem-seed
    dem_val,         args = _pop_flag(args, "--dem")
    dem_strict,      args = _pop_bool(args, "--dem-strict")
    dem_method_val,  args = _pop_flag(args, "--dem-method")
    dem_samples_val, args = _pop_flag(args, "--dem-samples")
    dem_seed_val,    args = _pop_flag(args, "--dem-seed")
    dem_perturb_val, args = _pop_flag(args, "--dem-perturb")
    dem_perturb = nothing
    if dem_perturb_val !== nothing
        pp = split(dem_perturb_val, ",")
        ok = length(pp) == 2 && tryparse(Float64, pp[1]) !== nothing && tryparse(Int, pp[2]) !== nothing &&
             parse(Float64, pp[1]) >= 0
        ok || (println("ERROR: --dem-perturb must be E,SEED (E ≥ 0 in metres, SEED an integer; got $dem_perturb_val)
"); print_help(1))
        dem_perturb = (parse(Float64, pp[1]), parse(Int, pp[2]))
    end

    dem_method  = dem_method_val  !== nothing ? Symbol(dem_method_val)      : :mean
    dem_samples = dem_samples_val !== nothing ? _flag_number(Int, "--dem-samples", dem_samples_val; min = 1) : 256
    halton_seed = dem_seed_val    !== nothing ? _flag_number(Int, "--dem-seed", dem_seed_val)                : 0

    dem_method ∉ (:centroid, :mean) &&
        (println("ERROR: --dem-method must be 'centroid' or 'mean'\n"); print_help(1))

    # --flow-model / --sgs-bins / --sgs-samples / --manning-n / --friction
    flow_method_val,  args = _pop_flag(args, "--flow-model")
    sgs_bins_val,     args = _pop_flag(args, "--sgs-bins")
    sgs_samples_val,  args = _pop_flag(args, "--sgs-samples")
    manning_n_val,    args = _pop_flag(args, "--manning-n")
    friction_val,     args = _pop_flag(args, "--friction")
    friction_samp_val, args = _pop_flag(args, "--friction-sampling")
    friction_epsg_val, args = _pop_flag(args, "--friction-epsg")
    friction_face_val, args = _pop_flag(args, "--friction-face")

    # --q-centre-theta / --gradient-correction (flow-direction-fixes)
    # See FloodA5_NonOrthogonal_Correction_Plan.md §6, §7.
    q_centre_theta_val,            args = _pop_flag(args, "--q-centre-theta")
    gradient_correction_val,       args = _pop_flag(args, "--gradient-correction")
    gradient_correction_alpha_val, args = _pop_flag(args, "--gradient-correction-alpha")
    momentum_model_val,            args = _pop_flag(args, "--momentum-model")
    face_flux_method_val,          args = _pop_flag(args, "--face-flux-method")
    friction_model_val,            args = _pop_flag(args, "--friction-model")
    limiter_val,                   args = _pop_flag(args, "--limiter")
    cfl_mode_val,                  args = _pop_flag(args, "--cfl-mode")
    scheme_val,                    args = _pop_flag(args, "--scheme")
    q_centre_mode_val,      args = _pop_flag(args, "--q-centre-mode")

    # Default flow method: standard (local-inertial with the --scheme defaults)
    # since 0.5.0; sgs before. SGS is opt-in: with local-inertial hydraulics it
    # is further from the 5 m SWE benchmark at the Carlisle peak than standard
    # (HYDRAULICS §15.14).
    flow_method  = flow_method_val !== nothing ? Symbol(flow_method_val) : :standard
    sgs_bins     = sgs_bins_val     !== nothing ? _flag_number(Int, "--sgs-bins", sgs_bins_val; min = 2)       : 100
    sgs_samples  = sgs_samples_val  !== nothing ? _flag_number(Int, "--sgs-samples", sgs_samples_val; min = 1) : 1600
    sgs_onoff(flag, v) = v === nothing || v == "on" ? true : v == "off" ? false :
        (println("ERROR: $flag requires 'on' or 'off' (got '$v')\n"); print_help(1))
    sgs_conn_val, args = _pop_flag(args, "--sgs-connectivity")
    sgs_connectivity = sgs_onoff("--sgs-connectivity", sgs_conn_val)
    sgs_samp_val, args = _pop_flag(args, "--sgs-sampling")
    sgs_samp_val === nothing || sgs_samp_val in ("bilinear", "pixels") ||
        (println("ERROR: --sgs-sampling requires 'bilinear' or 'pixels' (got '$sgs_samp_val')
"); print_help(1))
    sgs_sampling = sgs_samp_val === nothing ? :bilinear : Symbol(sgs_samp_val)
    sgs_path_val, args = _pop_flag(args, "--sgs-path")
    sgs_path_val === nothing || sgs_path_val in ("face", "cell", "on", "off") ||
        (println("ERROR: --sgs-path requires 'face', 'cell' (or 'on') or 'off' (got '$sgs_path_val')
"); print_help(1))
    sgs_path = sgs_path_val === nothing ? :face : _sgs_path_mode(sgs_path_val)
    sgs_crit_val, args = _pop_flag(args, "--sgs-critical")
    sgs_critical = sgs_onoff("--sgs-critical", sgs_crit_val)
    sgs_mom_val, args = _pop_flag(args, "--sgs-momentum")     # Track M
    # `loss` was in unreleased builds only: refused with its reason (also on --rerun / --restart)
    sgs_mom_val == "loss" && _check_sgs_momentum(:loss)
    sgs_mom_val === nothing || sgs_mom_val in ("none", "advection") ||
        (println("ERROR: --sgs-momentum requires 'none' or 'advection' (got '$sgs_mom_val')
"); print_help(1))
    sgs_momentum = sgs_mom_val === nothing ? :none : Symbol(sgs_mom_val)
    # 0.23.0: the fixes of --sgs-momentum advection (opt-in)
    sgs_inflow_val, args = _pop_flag(args, "--sgs-mom-inflow")
    sgs_inflow_val === nothing || sgs_inflow_val in ("projection", "speedcap") ||
        (println("ERROR: --sgs-mom-inflow requires 'projection' or 'speedcap' (got '$sgs_inflow_val')\n"); print_help(1))
    sgs_mom_inflow = sgs_inflow_val === nothing ? :projection : Symbol(sgs_inflow_val)
    sgs_dt_val, args = _pop_flag(args, "--sgs-mom-dt")
    sgs_dt_val === nothing || sgs_dt_val in ("legacy", "area") ||
        (println("ERROR: --sgs-mom-dt requires 'legacy' or 'area' (got '$sgs_dt_val')\n"); print_help(1))
    sgs_mom_dt = sgs_dt_val === nothing ? :legacy : Symbol(sgs_dt_val)
    sgs_res_val, args = _pop_flag(args, "--sgs-mom-residence")
    sgs_mom_residence = _parse_sgs_residence(sgs_res_val)
    sgs_mom_residence === nothing &&
        (println("ERROR: --sgs-mom-residence requires 'off', 'on' or a factor > 0 (got '$sgs_res_val')\n"); print_help(1))
    # (n = 0 is allowed: frictionless tests, case dam_break_1d)
    manning_n    = manning_n_val    !== nothing ? _flag_number(Float64, "--manning-n", manning_n_val; min = 0) : 0.03
    # --friction-sampling harmonic|centroid, --friction-epsg CODE,
    # --friction-face harmonic|legacy (0.12.0)
    friction_val !== nothing && !isfile(friction_val) &&
        (println("ERROR: --friction: file not found: $friction_val\n"); print_help(1))
    friction_samp_val === nothing || friction_samp_val in ("harmonic", "centroid") ||
        (println("ERROR: --friction-sampling requires 'harmonic' or 'centroid' (got '$friction_samp_val')\n");
         print_help(1))
    friction_sampling = friction_samp_val === nothing ? :harmonic : Symbol(friction_samp_val)
    friction_samp_val !== nothing && friction_val === nothing &&
        @warn "--friction-sampling has no effect without --friction"
    friction_epsg_val !== nothing && friction_val === nothing &&
        (println("ERROR: --friction-epsg is used with --friction\n"); print_help(1))
    friction_epsg = friction_epsg_val !== nothing ?
                    _flag_number(Int, "--friction-epsg", friction_epsg_val; min = 1) : nothing
    friction_face_val === nothing || friction_face_val in ("harmonic", "legacy") ||
        (println("ERROR: --friction-face requires 'harmonic' or 'legacy' (got '$friction_face_val')\n");
         print_help(1))
    friction_face = friction_face_val === nothing ? :harmonic : Symbol(friction_face_val)

    q_centre_theta = q_centre_theta_val !== nothing ?
                     parse(Float64, q_centre_theta_val) : nothing    # nothing: from --scheme
    q_centre_theta !== nothing && (q_centre_theta < 0.0 || q_centre_theta > 1.0) &&
        (println("ERROR: --q-centre-theta must be in [0.0, 1.0]\n"); print_help(1))

    # --gradient-correction on|off (flow-direction-fixes; FloodA5_NonOrthogonal_
    # Correction_Plan.md §7). This is a value flag, not a presence flag: unlike
    # --closed-boundaries (_pop_bool), _pop_flag always consumes the *next*
    # token as the value if one exists, so a bare --gradient-correction with
    # no value (e.g. immediately followed by another flag) would silently and
    # incorrectly swallow that next token. An explicit on/off/true/false/1/0
    # value is therefore required whenever the flag is present at all.
    gradient_correction = if gradient_correction_val === nothing
        nothing                      # from --scheme (WP2b)
    elseif gradient_correction_val in ("on", "true", "1")
        true
    elseif gradient_correction_val in ("off", "false", "0")
        false
    else
        println("ERROR: --gradient-correction requires an explicit value: " *
                 "'on' or 'off' (got '$gradient_correction_val')\n")
        print_help(1)
    end

    # --momentum-model edge|cell|blend  (default: edge — legacy per-face
    # scalar; blend added in WP2, 2026-10)
    momentum_model = if momentum_model_val === nothing
        nothing                      # from --scheme (WP2b)
    elseif momentum_model_val in ("edge", "Edge")
        :edge
    elseif momentum_model_val in ("cell", "Cell")
        :cell
    elseif momentum_model_val in ("blend", "Blend")
        :blend
    else
        println("ERROR: --momentum-model requires 'edge', 'cell' or 'blend' " *
                "(got '$momentum_model_val')\n")
        print_help(1)
    end
    gradient_correction_alpha = if gradient_correction_alpha_val === nothing
        1.0
    else
        a = tryparse(Float64, gradient_correction_alpha_val)
        if a === nothing
            println("ERROR: --gradient-correction-alpha must be a number " *
                    "(got '$gradient_correction_alpha_val')\n")
            print_help(1)
        end
        a
    end

    # --face-flux-method legacy|diamond  (default: legacy — existing WLSQ+
    # skew dWSE_n construction, unchanged behaviour). Only meaningful when
    # --gradient-correction is on; a diamond selection with gradient
    # correction off is accepted (it's simply a no-op, same as any other
    # gradient-correction-dependent flag combination) rather than erroring,
    # to avoid an awkward flag-ordering dependency in scripted A/B runs.
    # See mesh/DiamondFlux.jl and
    # FloodA5_PhaseB_Complete_PhaseC_Handoff.md (Phase C, Level 2).
    face_flux_method = if face_flux_method_val === nothing
        nothing                      # from --scheme (WP2b)
    elseif face_flux_method_val in ("legacy", "Legacy")
        :legacy
    elseif face_flux_method_val in ("diamond", "Diamond")
        :diamond
    elseif face_flux_method_val in ("diamond-wetdry", "diamond_wetdry")
        :diamond_wetdry
    else
        println("ERROR: --face-flux-method requires 'legacy', 'diamond' or " *
                "'diamond-wetdry' (got '$face_flux_method_val')\n")
        print_help(1)
    end

    flow_method ∉ (:sgs, :standard, :swe) &&
        (println("ERROR: --flow-model must be 'standard', 'sgs' or 'swe'\n"); print_help(1))

    # --friction-model component|vector  (WP1, 2026-10; default: component —
    # Bates 2010 face-normal friction, unchanged behaviour). Applies to both
    # the standard and the SGS solver.
    friction_model = if friction_model_val === nothing
        nothing                      # from --scheme (WP2b)
    elseif friction_model_val in ("component", "Component")
        :component
    elseif friction_model_val in ("vector", "Vector")
        :vector
    else
        println("ERROR: --friction-model requires 'component' or 'vector' " *
                "(got '$friction_model_val')\n")
        print_help(1)
    end

    # --limiter legacy|positivity and --cfl-mode legacy|local (WP2, 2026-10;
    # defaults: legacy, unchanged behaviour). Both solvers.
    limiter = if limiter_val === nothing
        nothing                      # from --scheme (WP2b)
    elseif limiter_val in ("legacy", "Legacy")
        :legacy
    elseif limiter_val in ("positivity", "Positivity")
        :positivity
    elseif limiter_val in ("hybrid", "Hybrid")
        :hybrid
    else
        println("ERROR: --limiter requires 'legacy', 'positivity' or 'hybrid' " *
                "(got '$limiter_val')\n")
        print_help(1)
    end
    cfl_mode = if cfl_mode_val === nothing
        nothing                      # from --scheme (WP2b)
    elseif cfl_mode_val in ("legacy", "Legacy")
        :legacy
    elseif cfl_mode_val in ("local", "Local")
        :local
    else
        println("ERROR: --cfl-mode requires 'legacy' or 'local' " *
                "(got '$cfl_mode_val')\n")
        print_help(1)
    end
    q_centre_mode = if q_centre_mode_val === nothing
        nothing                      # from --scheme
    elseif q_centre_mode_val in ("legacy", "Legacy")
        :legacy
    elseif q_centre_mode_val in ("oriented", "Oriented")
        :oriented
    elseif q_centre_mode_val in ("consistent", "Consistent")
        :consistent
    else
        println("ERROR: --q-centre-mode requires 'legacy', 'oriented' or 'consistent' " *
                "(got '$q_centre_mode_val')\n")
        print_help(1)
    end

    # --scheme recommended|v0.2|legacy (WP2b, 2026-10; 0.3.0; default:
    # recommended). Any of the options above that was not given takes the
    # scheme's value for this flow model — see scheme_options. Explicit flags
    # always win.
    scheme = if scheme_val === nothing || scheme_val in ("recommended", "Recommended")
        :recommended
    elseif scheme_val in ("v0.2", "v02", "0.2")
        :v02
    elseif scheme_val in ("legacy", "Legacy")
        :legacy
    else
        println("ERROR: --scheme requires 'recommended', 'v0.2' or 'legacy' (got '$scheme_val')\n")
        print_help(1)
    end
    let so = scheme_options(scheme, flow_method)
        gradient_correction = something(gradient_correction, so.gradient_correction)
        momentum_model      = something(momentum_model,      so.momentum_model)
        face_flux_method    = something(face_flux_method,    so.face_flux_method)
        friction_model      = something(friction_model,      so.friction_model)
        limiter             = something(limiter,             so.limiter)
        cfl_mode            = something(cfl_mode,            so.cfl_mode)
        q_centre_mode = something(q_centre_mode, so.q_centre_mode)
        q_centre_theta      = something(q_centre_theta,      so.q_centre_theta)
    end

    # --momentum-model cell and --face-flux-method diamond (and, by
    # extension, --gradient-correction on/--gradient-correction-alpha) are
    # only wired into step_standard!'s Phase A — step_sgs! is untouched by
    # the directional-bias-reformulation and flow-direction-fixes branches
    # (see FloodA5_DirectionalBias_MergeHandover.md §5.1, "not touched this
    # branch"). Warn rather than silently doing nothing: a user could easily
    # combine these flags with --flow-model sgs (the default before 0.5.0) without
    # realising they have no effect.
    if flow_method == :sgs
        if momentum_model in (:cell, :blend)
            @warn "--momentum-model $momentum_model has no effect under --flow-model sgs " *
                  "(step_sgs! does not use the cell-vector momentum reconstruction). " *
                  "Add --flow-model standard to exercise it, or ignore this warning " *
                  "if sgs was intended and this flag was left over from a template."
        end
        # WP0 correction (2026-10): the previous text said gradient
        # correction had no effect under sgs. That was wrong — step_sgs! DOES
        # apply the legacy WLSQ + V̂ correction (and --gradient-correction-alpha,
        # and --q-centre-theta). Only --face-flux-method diamond and
        # --momentum-model cell are ignored by step_sgs!.
        if gradient_correction
            @warn "--gradient-correction on under --flow-model sgs applies the " *
                  "legacy WLSQ + V̂ correction (with --gradient-correction-alpha). " *
                  "This SGS path is NOT yet validated (dry-cell gradient " *
                  "contamination is an open question — see HYDRAULICS.md §9.5)."
        end
        if face_flux_method in (:diamond, :diamond_wetdry)
            @warn "--face-flux-method diamond has no effect under --flow-model sgs " *
                  "(step_sgs! uses the legacy WLSQ + V̂ construction). " *
                  "Add --flow-model standard to exercise it."
        end
    end

    # --sim-duration / --dt-max / --rainfall
    sim_dur_val,  args = _pop_flag(args, "--sim-duration")
    dt_max_val,   args = _pop_flag(args, "--dt-max")
    courant_val,  args = _pop_flag(args, "--courant")
    dt_floor_val, args = _pop_flag(args, "--dt-floor")
    dt_source_val, args = _pop_flag(args, "--dt-source")
    source_order_val, args = _pop_flag(args, "--source-order")
    cell_order_val, args = _pop_flag(args, "--cell-order")
    limiter_stats,  args = _pop_bool(args, "--limiter-stats")
    boundary_lim_val, args = _pop_flag(args, "--boundary-limiter")
    # nothing: from --scheme (resolved in run_flood_model, 0.3.0)
    boundary_limiter = boundary_lim_val === nothing ? nothing : Symbol(boundary_lim_val)
    sgs_conv_val, args = _pop_flag(args, "--sgs-conveyance")
    sgs_conveyance = if sgs_conv_val === nothing || sgs_conv_val == "2d"
        :twod
    elseif sgs_conv_val == "lumped"
        :lumped
    else
        println("ERROR: --sgs-conveyance requires '2d' or 'lumped' (got '$sgs_conv_val')\n")
        print_help(1)
    end
    eta_filter_val, args = _pop_flag(args, "--eta-filter")
    eta_filter = eta_filter_val === nothing ? nothing : parse(Float64, eta_filter_val)
    mom_damp_val, args = _pop_flag(args, "--momentum-damping")
    momentum_damping = mom_damp_val === nothing ? nothing : parse(Float64, mom_damp_val)
    mom_scale_val, args = _pop_flag(args, "--momentum-damping-scale")
    momentum_damping_scale = mom_scale_val === nothing ? nothing : Symbol(mom_scale_val)
    obnd_val, args = _pop_flag(args, "--open-boundary")
    open_boundary = obnd_val === nothing ? nothing : Symbol(obnd_val)
    swe_order_val, args = _pop_flag(args, "--swe-order")
    swe_order = swe_order_val === nothing ? 2 : _flag_number(Int, "--swe-order", swe_order_val; min = 1, max = 2)
    swe_visc_val, args = _pop_flag(args, "--swe-viscosity")
    swe_viscosity = swe_visc_val === nothing ? 0.0 : _flag_number(Float64, "--swe-viscosity", swe_visc_val; min = 0)
    backend_val, args = _pop_flag(args, "--backend")
    backend = backend_val === nothing ? :cpu : Symbol(replace(backend_val, "-" => "_"))
    backend in (:cpu, :gpu, :ka_cpu) ||
        (println("ERROR: --backend requires 'cpu', 'gpu' or 'ka-cpu' (got '$backend_val')
"); print_help(1))
    precision_val, args = _pop_flag(args, "--precision")
    precision = precision_val === nothing ? :float64 : Symbol(precision_val)
    precision in (:float64, :float32) ||
        (println("ERROR: --precision requires 'float64' or 'float32' (got '$precision_val')\n"); print_help(1))
    precision === :float32 && backend === :cpu &&
        (println("ERROR: --precision float32 needs --backend gpu (or ka-cpu)\n"); print_help(1))
    rainfall_val, args = _pop_flag(args, "--rainfall")
    # 0.11.2: --rainfall-series FILE[:SERIES] (uniform, time-varying; mm/h)
    rain_series_val, args = _pop_flag(args, "--rainfall-series")
    rainfall_series, rainfall_series_name = rain_series_val === nothing ? (nothing, nothing) :
                                            FO.split_file_spec(rain_series_val)
    # --rainfall-grid FILE.nc[:VARIABLE] (gridded, time-varying)
    rain_grid_val, args = _pop_flag(args, "--rainfall-grid")
    rainfall_grid, rainfall_grid_var = rain_grid_val === nothing ? (nothing, nothing) :
                                       FO.split_file_spec(rain_grid_val)
    count(!isnothing, (rainfall_val, rain_series_val, rain_grid_val)) <= 1 ||
        (println("ERROR: --rainfall, --rainfall-series and --rainfall-grid exclude each other\n"); print_help(1))
    # 0.11.2: what the series' / grid's values are, and how they vary in time
    rainfall_units, args = _pop_flag(args, "--rainfall-units")
    rain_interp_val, args = _pop_flag(args, "--rainfall-interp")
    (rainfall_units === nothing && rain_interp_val === nothing) || rain_series_val !== nothing ||
        rain_grid_val !== nothing ||
        (println("ERROR: --rainfall-units and --rainfall-interp need --rainfall-series or --rainfall-grid\n"); print_help(1))
    rainfall_units === nothing || haskey(_RAIN_UNITS, lowercase(strip(replace(rainfall_units, r"\s+" => " ")))) ||
        (println("ERROR: --rainfall-units: unknown unit '$rainfall_units' (known: $(join(rain_units_known(), ", ")))\n");
         print_help(1))
    rainfall_interp = rain_interp_val === nothing ? nothing :
                      rain_interp_val in ("linear", "step") ? Symbol(rain_interp_val) :
                      (println("ERROR: --rainfall-interp requires 'linear' or 'step'\n"); print_help(1))

    # (numbers out of range: an ArgumentError naming the flag, `_flag_number`.
    # A negative --sim-duration ran no step and a negative --dt-max a negative
    # one; --dt-max may be Inf: the CFL step alone)
    sim_duration  = sim_dur_val  !== nothing ? _flag_number(Float64, "--sim-duration", sim_dur_val; min = 0) : 3600.0
    dt_max        = dt_max_val   !== nothing ?
                    _flag_number(Float64, "--dt-max", dt_max_val; min = 0, xmin = true, finite = false) : 60.0
    # 0.7.0: SGS defaults to 0.5. At 0.7 its water surface in deep, fast
    # channel flow breaks into cell-scale oscillations (Carlisle at the Eden's
    # peak: levels metres apart between neighbouring reaches); 0.5 and 0.35
    # give the same, smooth answer. Standard flow has the η filter for this.
    courant       = courant_val  !== nothing ? parse(Float64, courant_val)  :
                    (flow_method === :sgs ? SGS_DEFAULT_COURANT : 0.7)
    (0.0 < courant <= 1.0) ||
        (println("ERROR: --courant must be in (0, 1]\n"); print_help(1))
    dt_floor = dt_floor_val === nothing ? :none :
               dt_floor_val in ("legacy", "none") ? Symbol(dt_floor_val) :
               (println("ERROR: --dt-floor requires 'legacy' or 'none'\n"); print_help(1))
    dt_source = dt_source_val === nothing ? :on :
                dt_source_val in ("on", "strict", "off") ? Symbol(dt_source_val) :
                (println("ERROR: --dt-source requires 'on', 'strict' or 'off'\n"); print_help(1))
    source_order = source_order_val === nothing ? nothing :
                   source_order_val in ("pre", "mid", "post") ? Symbol(source_order_val) :
                   (println("ERROR: --source-order requires 'pre', 'mid' or 'post'\n"); print_help(1))
    source_order === :post && flow_method === :swe &&
        (println("ERROR: --source-order post is not available with --flow-model swe\n"); print_help(1))
    # the divergence guard (audit WP B): --dt-min S (0 = off), --swe-max-substeps N
    dt_min_val, args = _pop_flag(args, "--dt-min")
    dt_min = dt_min_val === nothing ? 0.0 : _flag_number(Float64, "--dt-min", dt_min_val; min = 0)
    dt_min <= dt_max || throw(ArgumentError("--dt-min ($dt_min s) is above --dt-max ($dt_max s)"))
    swe_sub_val, args = _pop_flag(args, "--swe-max-substeps")
    swe_max_substeps = swe_sub_val === nothing ? SWE_MAX_SUBSTEPS_DEFAULT :
                       _flag_number(Int, "--swe-max-substeps", swe_sub_val; min = 1)
    swe_sub_val === nothing || flow_method === :swe ||
        @warn "--swe-max-substeps applies to --flow-model swe only: ignored"
    cell_order = cell_order_val === nothing ? :spatial :
                 cell_order_val in ("spatial", "file") ? Symbol(cell_order_val) :
                 (println("ERROR: --cell-order requires 'spatial' or 'file'\n"); print_help(1))
    # Rainfall: user gives mm/hr, convert to m/s
    rainfall_rate = rainfall_val !== nothing ?
                    _flag_number(Float64, "--rainfall", rainfall_val; min = 0) / 3_600_000.0 : 0.0

    # --output / --output-interval
    output_val,     args = _pop_flag(args, "--output")
    output_int_val, args = _pop_flag(args, "--output-interval")
    # (0: a frame every step; Inf: the last frame only)
    output_interval = output_int_val !== nothing ?
                      _flag_number(Float64, "--output-interval", output_int_val; min = 0, finite = false) : 60.0
    # --stats-interval S / --flood-depth M (0.8.13): statistics over the run in the output
    stats_int_val, args = _pop_flag(args, "--stats-interval")
    stats_interval = stats_int_val === nothing ? nothing : parse(Float64, stats_int_val)
    (stats_interval === nothing || (isfinite(stats_interval) && stats_interval >= 0)) ||
        (println("ERROR: --stats-interval must be a number ≥ 0 (seconds)\n"); print_help(1))
    flood_depth_val, args = _pop_flag(args, "--flood-depth")
    flood_depth = flood_depth_val === nothing ? 0.1 : parse(Float64, flood_depth_val)
    (isfinite(flood_depth) && flood_depth >= 0) ||
        (println("ERROR: --flood-depth must be a depth ≥ 0 (m)\n"); print_help(1))
    # --info-steps N: steps between the progress lines (default 1000; --infosteps also accepted)
    info_val, args = _pop_flag(args, "--info-steps")
    info_alt, args = _pop_flag(args, "--infosteps")
    info_steps = something(tryparse(Int, something(info_val, info_alt, "1000")), 0)
    info_steps >= 1 ||
        (println("ERROR: --info-steps must be a whole number of steps ≥ 1\n"); print_help(1))
    # --start-time T: the date and time of t = 0 (ISO 8601 with Z or an offset; stored in UTC)
    start_time_val, args = _pop_flag(args, "--start-time")
    if start_time_val !== nothing
        try
            FO.parse_start_time(start_time_val)
        catch e
            e isa ArgumentError || rethrow()
            println("ERROR: ", e.msg, "\n"); print_help(1)
        end
    end
    # --checkpoint-every DUR / --checkpoint-at T1,T2,… / --checkpoint-path P
    # (USER_GUIDE §4.6a): parsed and checked by run_flood_model, before any work
    ckpt_every_val, args = _pop_flag(args, "--checkpoint-every")
    ckpt_at_val,    args = _pop_flag(args, "--checkpoint-at")
    ckpt_path_val,  args = _pop_flag(args, "--checkpoint-path")

    # --injection-point lat,lon,rate  (repeatable)
    # Format: --injection-point -43.386,172.648,0.5  (lat, lon, m³/s)
    injection_specs = Tuple{Float64,Float64,Float64}[]
    while true
        inj_val, args = _pop_flag(args, "--injection-point")
        inj_val === nothing && break
        parts = split(inj_val, ",")
        length(parts) == 3 ||
            (println("ERROR: --injection-point must be lat,lon,rate_m3s\n"); print_help(1))
        lat_inj = _flag_number(Float64, "--injection-point (lat)", parts[1]; min = -90, max = 90)
        lon_inj = _flag_number(Float64, "--injection-point (lon)", parts[2]; min = -360, max = 360)
        rate    = _flag_number(Float64, "--injection-point (rate, m³/s)", parts[3])   # (< 0: an abstraction)
        push!(injection_specs, (lon_inj, lat_inj, rate))   # stored as (lon,lat,rate)
    end

    # --rainpoint lat,lon,mm_hr  (repeatable)
    # Format: --rainpoint -43.531,172.636,50.0  (lat, lon, mm/hr)
    rainpoint_specs = Tuple{Float64,Float64,Float64}[]
    while true
        rp_val, args = _pop_flag(args, "--rainpoint")
        rp_val === nothing && break
        parts = split(rp_val, ",")
        length(parts) == 3 ||
            (println("ERROR: --rainpoint must be lat,lon,mm_hr\n"); print_help(1))
        lat_rp  = _flag_number(Float64, "--rainpoint (lat)", parts[1]; min = -90, max = 90)
        lon_rp  = _flag_number(Float64, "--rainpoint (lon)", parts[2]; min = -360, max = 360)
        mm_hr   = _flag_number(Float64, "--rainpoint (rate, mm/h)", parts[3]; min = 0)
        push!(rainpoint_specs, (lon_rp, lat_rp, mm_hr))   # stored as (lon,lat,mm_hr)
    end

    # --inflow-point lat,lon,file[,label]  (repeatable)
    # Format: --inflow-point -43.386,172.648,waimakariri.csv[,Waimakariri]
    inflow_specs = []
    while true
        ip_val, args = _pop_flag(args, "--inflow-point")
        ip_val === nothing && break
        parts = split(ip_val, ","; limit=4)
        length(parts) < 3 &&
            (println("ERROR: --inflow-point must be lat,lon,file[,label]\n"); print_help(1))
        # (no range: with --bc-epsg these are projected y and x)
        lat_ip = _flag_number(Float64, "--inflow-point (lat)", parts[1])
        lon_ip = _flag_number(Float64, "--inflow-point (lon)", parts[2])
        fpath  = strip(parts[3])
        label  = length(parts) >= 4 ? strip(parts[4]) : splitext(basename(fpath))[1]
        push!(inflow_specs, (lat_ip, lon_ip, fpath, label))
    end

    # --source-spread N: every point source shared over the N nearest cells (by area)
    spread_val, args = _pop_flag(args, "--source-spread")
    source_spread = spread_val === nothing ? 1 : _flag_number(Int, "--source-spread", spread_val; min = 1)
    # --source-area LABEL=GEOJSON (repeatable): the cells of the source LABEL (a file or inline GeoJSON)
    source_areas = Tuple{String,String}[]
    while true
        sa_val, args = _pop_flag(args, "--source-area")
        sa_val === nothing && break
        k = findfirst(==('='), sa_val)
        (k === nothing || k == 1 || k == lastindex(sa_val)) &&
            (println("ERROR: --source-area must be LABEL=GEOJSON (a file or the GeoJSON text)\n"); print_help(1))
        push!(source_areas, (strip(sa_val[1:prevind(sa_val, k)]), strip(sa_val[nextind(sa_val, k):end])))
    end

    # --inflow-bci file  (repeatable; entries accumulate)
    inflow_bci_paths = String[]
    while true
        bci_val, args = _pop_flag(args, "--inflow-bci")
        bci_val === nothing && break
        push!(inflow_bci_paths, bci_val)
    end
    inflow_bci_path = isempty(inflow_bci_paths) ? nothing : inflow_bci_paths[end]
    length(inflow_bci_paths) > 1 &&
        @warn "Multiple --inflow-bci files specified; only the last is used: $inflow_bci_path"

    # --inflow-bdy file  (explicit .bdy override; optional)
    inflow_bdy_val, args = _pop_flag(args, "--inflow-bdy")
    inflow_bdy_path = inflow_bdy_val !== nothing ? inflow_bdy_val : nothing
    if inflow_bdy_path !== nothing && !isfile(inflow_bdy_path)
        @warn "--inflow-bdy: file not found: $inflow_bdy_path"
        inflow_bdy_path = nothing
    end

    # --bc-file file  (GeoJSON boundary condition override)
    bc_file_val, args = _pop_flag(args, "--bc-file")

    # --bc-epsg code  (coordinate system for bci coordinates)
    bc_epsg_val, args = _pop_flag(args, "--bc-epsg")
    bc_epsg = bc_epsg_val !== nothing ? _flag_number(Int, "--bc-epsg", bc_epsg_val; min = 1) : nothing

    # --start-depth FILE [--start-depth-epsg CODE]  (initial water depth raster)
    start_depth_val, args = _pop_flag(args, "--start-depth")
    start_depth_epsg_val, args = _pop_flag(args, "--start-depth-epsg")
    start_depth_val !== nothing && !isfile(start_depth_val) &&
        (println("ERROR: --start-depth: file not found: $start_depth_val\n"); print_help(1))
    start_depth_epsg_val !== nothing && start_depth_val === nothing &&
        (println("ERROR: --start-depth-epsg is used with --start-depth\n"); print_help(1))
    start_depth_epsg = start_depth_epsg_val !== nothing ?
                       _flag_number(Int, "--start-depth-epsg", start_depth_epsg_val; min = 1) : nothing

    # --embed-mesh full|geometry (0.4.0)
    embed_val, args = _pop_flag(args, "--embed-mesh")
    embed_mesh = embed_val === nothing ? :full : Symbol(embed_val)
    embed_mesh in (:full, :geometry) ||
        (println("ERROR: --embed-mesh must be full or geometry\n"); print_help(1))

    # --closed-boundaries  (treat all boundary cells as closed walls)
    closed_boundaries, args = _pop_bool(args, "--closed-boundaries")

    # --prep auto|off|rebuild, --no-prep, --prep-rebuild, --prep-file PATH
    # (fast start-up stage C: the prepared mesh beside the mesh file)
    prep_val,      args = _pop_flag(args, "--prep")
    no_prep,       args = _pop_bool(args, "--no-prep")
    prep_rebuild,  args = _pop_bool(args, "--prep-rebuild")
    prep_file_val, args = _pop_flag(args, "--prep-file")
    prep_val === nothing || prep_val in ("auto", "off", "rebuild") ||
        (println("ERROR: --prep must be auto, off or rebuild (got $prep_val)\n"); print_help(1))
    count((prep_val !== nothing, no_prep, prep_rebuild)) <= 1 ||
        (println("ERROR: --prep, --no-prep and --prep-rebuild exclude each other\n"); print_help(1))
    prep = no_prep ? :off : prep_rebuild ? :rebuild : Symbol(something(prep_val, "auto"))
    prep === :off && prep_file_val !== nothing &&
        (println("ERROR: --prep-file is not used with --no-prep\n"); print_help(1))

    # Validate mesh source
    has_gen      = meshgen_val !== nothing
    has_gen_cart = meshgen_cart_val !== nothing
    has_gen_dggs = meshgen_dggs_val !== nothing
    has_load     = meshload_val !== nothing

    n_sources = count((has_gen, has_gen_cart, has_gen_dggs, has_load))
    n_sources == 0 &&
        (println("ERROR: provide --meshgen, --meshgen-cartesian, --meshgen-dggs, or --meshload\n"); print_help(1))
    n_sources > 1 &&
        (println("ERROR: --meshgen, --meshgen-cartesian, --meshgen-dggs and --meshload are " *
                 "mutually exclusive\n"); print_help(1))
    has_gen && meshres_val === nothing &&
        (println("ERROR: --meshgen requires --meshres\n"); print_help(1))
    dggs_val !== nothing && !has_gen_dggs &&
        (println("ERROR: --dggs is used with --meshgen-dggs\n"); print_help(1))
    if has_gen_dggs
        dggs_val === nothing &&
            (println("ERROR: --meshgen-dggs requires --dggs <family>\n"); print_help(1))
        lowercase(dggs_val) in DGGS_FAMILIES ||
            (println("ERROR: unknown --dggs family \"$dggs_val\"; expected one of " *
                     "$(join(DGGS_FAMILIES, ", "))\n"); print_help(1))
        (meshres_val === nothing) == (dx_val === nothing) &&
            (println("ERROR: --meshgen-dggs requires exactly one of --meshres <N> or --dx <metres>\n"); print_help(1))
        cart_lat_ref_val === nothing ||
            (println("ERROR: --cartesian-lat-ref is only for --meshgen-cartesian\n"); print_help(1))
    end
    _is_raster(p) = any(ext -> endswith(lowercase(p), ext), (".tif", ".tiff", ".asc"))
    has_gen_cart && dx_val === nothing && !_is_raster(meshgen_cart_val) &&
        (println("ERROR: --meshgen-cartesian requires --dx <metres>\n"); print_help(1))
    keep_nodata && !(has_gen_cart && _is_raster(meshgen_cart_val)) &&
        (println("ERROR: --keep-nodata is only for --meshgen-cartesian on a raster\n"); print_help(1))
    !isempty(args) &&
        (println("ERROR: unexpected arguments: $(join(args, " "))\n"); print_help(1))

    _res(v) = _flag_number(Int, "--meshres", v; min = 0)
    _dx(v)  = _flag_number(Float64, "--dx", v; min = 0, xmin = true)
    mesh_source = if has_gen
        (:generate, meshgen_val, _res(meshres_val), meshout_val)
    elseif has_gen_cart
        dx_m    = dx_val !== nothing ? _dx(dx_val) : NaN   # NaN: raster mode
        lat_ref = cart_lat_ref_val !== nothing ?
                  _flag_number(Float64, "--cartesian-lat-ref", cart_lat_ref_val; min = -90, max = 90,
                               xmin = true, xmax = true) : nothing
        (:generate_cartesian, meshgen_cart_val, dx_m, lat_ref, meshout_val)
    elseif has_gen_dggs
        fam = lowercase(dggs_val)
        level = meshres_val !== nothing ? _res(meshres_val) : nothing
        dx_m  = dx_val !== nothing ? _dx(dx_val) : nothing
        if fam == "a5"     # the A5 generator (--meshgen), at the level nearest --dx if given
            res = level !== nothing ? level : a5_level_for_dx(dx_m)
            level === nothing && @info "A5: resolution $res is nearest $(dx_m) m cells"
            (:generate, meshgen_dggs_val, res, meshout_val)
        else
            (:generate_dggs, meshgen_dggs_val, fam, level, dx_m, meshout_val)
        end
    else
        (:load, meshload_val, meshout_val)
    end

    dem_source      = dem_val      !== nothing ? FileDEM(dem_val)      : nothing
    friction_source = friction_val !== nothing ? friction_val          : nothing
    
    run_flood_model(;
        mesh_source     = mesh_source,
        mesh_only       = mesh_only,
        keep_nodata     = keep_nodata,
        crs_op          = crs_op_val,
        crs_eval        = crs_eval_val,
        dem_perturb     = dem_perturb,
        vis_mode        = vis_mode,
        vis_port        = vis_port,
        vis_open        = vis_open,
        dem_source      = dem_source,
        dem_strict      = dem_strict,
        dem_method      = dem_method,
        dem_samples     = dem_samples,
        halton_seed     = halton_seed,
        flow_method     = flow_method,
        sgs_bins        = sgs_bins,
        sgs_samples     = sgs_samples,
        sgs_connectivity = sgs_connectivity,
        sgs_sampling    = sgs_sampling,
        sgs_path        = sgs_path,
        sgs_critical    = sgs_critical,
        sgs_momentum    = sgs_momentum,
        sgs_mom_inflow  = sgs_mom_inflow,
        sgs_mom_dt      = sgs_mom_dt,
        sgs_mom_residence = sgs_mom_residence,
        manning_n       = manning_n,
        friction_source = friction_source,
        friction_sampling = friction_sampling,
        friction_epsg   = friction_epsg,
        friction_face   = friction_face,
        q_centre_theta            = q_centre_theta,
        gradient_correction       = gradient_correction,
        gradient_correction_alpha = gradient_correction_alpha,
        momentum_model            = momentum_model,
        face_flux_method          = face_flux_method,
        friction_model            = friction_model,
        limiter                   = limiter,
        cfl_mode                  = cfl_mode,
        q_centre_mode      = q_centre_mode,
        scheme                    = scheme,
        sim_duration    = sim_duration,
        dt_max          = dt_max,
        courant         = courant,
        dt_floor        = dt_floor,
        dt_source       = dt_source,
        source_order    = source_order,
        dt_min          = dt_min,
        swe_max_substeps = swe_max_substeps,
        cell_order      = cell_order,
        limiter_stats   = limiter_stats,
        boundary_limiter = boundary_limiter,
        sgs_conveyance  = sgs_conveyance,
        eta_filter      = eta_filter,
        momentum_damping = momentum_damping,
        momentum_damping_scale = momentum_damping_scale,
        open_boundary   = open_boundary,
        swe_order       = swe_order,
        swe_viscosity   = swe_viscosity,
        backend         = backend,
        precision       = precision,
        rainfall_rate    = rainfall_rate,
        rainfall_series  = rainfall_series,
        rainfall_series_name = rainfall_series_name,
        rainfall_grid    = rainfall_grid,
        rainfall_grid_var = rainfall_grid_var,
        rainfall_units   = rainfall_units,
        rainfall_interp  = rainfall_interp,
        injection_specs  = injection_specs,
        rainpoint_specs  = rainpoint_specs,
        inflow_specs     = inflow_specs,
        source_spread    = source_spread,
        source_areas     = source_areas,
        inflow_bci_path  = inflow_bci_path,
        inflow_bdy_path  = inflow_bdy_path,
        bc_file_path     = bc_file_val,
        closed_boundaries = closed_boundaries,
        bc_epsg          = bc_epsg,
        start_depth_source = start_depth_val,
        start_depth_epsg   = start_depth_epsg,
        output_path      = output_val,
        output_interval  = output_interval,
        stats_interval   = stats_interval,
        flood_depth      = flood_depth,
        info_steps       = info_steps,
        start_time       = start_time_val,
        checkpoint_every = ckpt_every_val,
        checkpoint_at    = ckpt_at_val,
        checkpoint_path  = ckpt_path_val,
        restart          = restart_spec,
        run_argv         = run_argv,
        embed_mesh       = embed_mesh,
        prep             = prep,
        prep_file        = prep_file_val,
    )
end


@info "Starting FloodA5 model..." Dates.now()
let
    # invokelatest is required under Julia 1.12+ strict world-age semantics.
    # All top-level definitions (main, run_flood_model, etc.) are defined in
    # a prior world relative to this let-block; invokelatest ensures we always
    # call the most recent definition, which also suppresses the world-age warnings.

    # 0. Skip execution entirely when included by an external script (e.g.
    #    benchmark_sim.jl).  The caller sets this env var before include() and
    #    clears it immediately after; we just need to not call main() in that case.
    if get(ENV, "FLOODMODEL_INCLUDE_ONLY", "") == "1"
        # nothing — symbols are now defined; caller drives execution

    # 1. REPL / interactive session with no args: apply default test set
    elseif isinteractive() && isempty(ARGS)
        @info "REPL detected. Applying default test set."
        REPL_ARGS = [
            "--meshload", "test/kaiapoi_mesh16_sgs.parquet", 
            "--rainfall", "50", 
            "--output", "test/kaiapoi_test4_repl.h5",
            "--output-interval", "3600",
            "--sim-duration", "72000",
            "--flow-model", "sgs"
        ]
        Base.invokelatest(main, REPL_ARGS)

    # 2. Shell or VS Code debugger: run with the supplied ARGS
    else
        is_shell    = abspath(PROGRAM_FILE) == @__FILE__
        is_debugger = occursin("run_debugger.jl", PROGRAM_FILE)
        if is_shell || is_debugger
            try
                Base.invokelatest(main, ARGS)
            catch stop_err
                # the divergence guard stopped the run: its message (which names the
                # step, the time, the cell, the frame and the checkpoint), exit status 1
                stop_err isa DivergenceError || rethrow()
                println(stderr, "ERROR: ", sprint(showerror, stop_err))
                exit(1)
            end
        end
    end
end
@info "FloodA5 model finished." Dates.now()

