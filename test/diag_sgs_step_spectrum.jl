# test/diag_sgs_step_spectrum.jl
# ------------------------------
# Track S, step S4 (projectinstructions/FloodA5_SGS_Stability_Momentum_Plan_2026-12.md):
# linear stability of one real SGS step at a real state, the SGS counterpart of
# test/diag_step_spectrum.jl (which builds dense Jacobians of the standard step
# on small meshes).
#
# The state of the SGS solver is x = (V, Q): cell volumes and face discharges
# (`edges.flux_Q`; the cell discharge vectors are rebuilt from Q). One call of
# step_sgs! at a fixed Δt is a map x → x′. Its Jacobian J at the state the run
# has reached at time T is applied matrix-free (central differences of the
# real step) on the wet part of the domain — cells with mean depth V/a above
# `--wet` and the faces touching them; everything else is frozen at its value
# — and its largest eigenvalues μ are estimated by Arnoldi (Ritz values with
# residuals). |μ| > 1 is per-step growth. Variables are scaled (V/a in m, Q/w
# in m²/s), which leaves the eigenvalues unchanged.
#
# Each closed wet basin has an exact μ = 1 (mass); such modes have a smooth
# water surface and are marked "mass". The roughness column is the eigenvector's
# water-surface neighbour-difference roughness (1 ≈ checkerboard-like, 0 smooth).
#
#   FLOODA5_NO_VIS=1 julia --project=. -t 4 test/diag_sgs_step_spectrum.jl \
#       --mesh M.parquet --time 34200 [--courant 0.5,0.4,0.3] [--krylov 200]
#       [--nev 10] [--wet 0.01] [--bci test/carlisle/carlisle_wgs84.bci]
#       [--adaptive] [--save PREFIX]
#
# --time T runs the Carlisle event (the mesh_families_carlisle job's options:
# SGS, river inflows, dt_max 10) to T s first. --adaptive recomputes Δt from
# the perturbed state inside the map (the CFL step's coupling, HYDRAULICS
# §15.15); without it Δt is the base state's. --save writes, per Courant
# number, PREFIX_c<C>.csv with the leading eigenvectors' water-surface parts
# per cell (cell index, lon, lat, depth, |η| per mode).

ENV["FLOODMODEL_INCLUDE_ONLY"] = "1"
include(joinpath(@__DIR__, "..", "FloodModel.jl"))
ENV["FLOODMODEL_INCLUDE_ONLY"] = ""

using LinearAlgebra, Logging, Printf, Random, Statistics

_arg(name, default) = (i = findfirst(==(name), ARGS); i === nothing ? default : ARGS[i + 1])
const MESHFILE = _arg("--mesh", "")
const TIME     = parse(Float64, _arg("--time", "0"))
const COURANTS = parse.(Float64, split(_arg("--courant", "0.5"), ","))
const KRYLOV   = parse(Int, _arg("--krylov", "200"))
const NEV      = parse(Int, _arg("--nev", "10"))
const WET      = parse(Float64, _arg("--wet", "0.01"))
const BCI      = _arg("--bci", joinpath(@__DIR__, "carlisle", "carlisle_wgs84.bci"))
const ADAPTIVE = "--adaptive" in ARGS
const SAVE     = _arg("--save", "")
const DT_MAX   = 10.0

isempty(MESHFILE) && error("--mesh M.parquet is required")

mesh, st = with_logger(SimpleLogger(stderr, Logging.Warn)) do
    run_flood_model(; mesh_source = (:load, MESHFILE, nothing), flow_method = :sgs,
                    inflow_bci_path = BCI, sim_duration = TIME, dt_max = DT_MAX,
                    output_path = nothing, info_steps = 10^9)
end
ACTIVE_MAX_FRACTION[] = 0.0          # full pass every step (bit-identical; no step-to-step memory)

n  = length(st.cell_ids); ne = st.edges.n_edges
ci = st.edges.cell_i; cj = st.edges.cell_j
A  = st.cell_area; W = st.edges.width
V0 = copy(st.volume); Q0 = copy(st.edges.flux_Q)
wetc = [i for i in 1:n if isfinite(V0[i]) && A[i] > 0 && V0[i] / A[i] > WET]
iswet = falses(n); iswet[wetc] .= true
wetf = [e for e in 1:ne if iswet[ci[e]] || iswet[cj[e]]]
nc, nf = length(wetc), length(wetf)
# open-boundary sides keep their discharge between steps (GhostEdge.flux_prev,
# updated in place): part of the state, restored and perturbed like a face's
GE = [g for g in st.ghost_edges if g isa GhostEdge]
G0 = [g.flux_prev for g in GE]
wetg = [k for (k, g) in enumerate(GE) if iswet[g.cell_index]]
ng = length(wetg)
N = nc + nf + ng
@printf("state at t = %.0f s: %d cells (%d wet above %.3g m), %d faces (%d touching wet cells), %d open sides (%d wet)\n",
        TIME, n, nc, WET, ne, nf, length(GE), ng)

function setstate!(x = nothing)
    copyto!(st.volume, V0); copyto!(st.edges.flux_Q, Q0)
    for (k, g) in enumerate(GE); g.flux_prev = G0[k]; end
    x === nothing && return _reconstruct_qvec!(st, true)
    @inbounds for (k, i) in enumerate(wetc); st.volume[i] = x[k] * A[i]; end
    @inbounds for (k, e) in enumerate(wetf); st.edges.flux_Q[e] = x[nc + k] * W[e]; end
    @inbounds for (k, j) in enumerate(wetg); GE[j].flux_prev = x[nc + nf + k] * GE[j].width; end
    _reconstruct_qvec!(st, true)
end
getstate() = vcat([st.volume[i] / A[i] for i in wetc], [st.edges.flux_Q[e] / W[e] for e in wetf],
                  [GE[j].flux_prev / GE[j].width for j in wetg])

setstate!(); x0 = getstate()

function stepmap(x, courant, dt_base)
    setstate!(x)
    dt = ADAPTIVE ? min(_cfl_dt(st, SGSFlow(); courant), DT_MAX) : dt_base
    step_sgs!(st, dt; velocity = false)
    return getstate()
end

function jvp(v, courant, dt_base)
    nv = maximum(abs, v); nv == 0 && return zero(v)
    h = 1e-6 / nv
    return (stepmap(x0 .+ h .* v, courant, dt_base) .- stepmap(x0 .- h .* v, courant, dt_base)) ./ (2h)
end

"Arnoldi (MGS, one reorthogonalisation): Ritz values, vectors and residuals."
function arnoldi(op, N, m; rng = Xoshiro(1))
    Vb = zeros(N, m + 1); H = zeros(m + 1, m)
    v = randn(rng, N); Vb[:, 1] = v / norm(v)
    kk = m
    for j in 1:m
        w = op(Vb[:, j])
        for _ in 1:2, i in 1:j
            hij = dot(view(Vb, :, i), w); H[i, j] += hij; w .-= hij .* view(Vb, :, i)
        end
        H[j+1, j] = norm(w)
        if H[j+1, j] < 1e-14
            kk = j; break
        end
        Vb[:, j+1] = w / H[j+1, j]
    end
    F = eigen(H[1:kk, 1:kk])
    res = [abs(H[kk+1, kk] * F.vectors[kk, k]) for k in 1:kk]
    return F.values, Vb[:, 1:kk] * F.vectors, res
end

lon = [c.center_lon for c in mesh.cells]; lat = [c.center_lat for c in mesh.cells]
nbrs = [Int[] for _ in 1:n]
for e in 1:ne
    iswet[ci[e]] && iswet[cj[e]] || continue
    push!(nbrs[ci[e]], cj[e]); push!(nbrs[cj[e]], ci[e])
end
slot = zeros(Int, n); for (k, i) in enumerate(wetc); slot[i] = k; end
function roughness(η)                 # η on wetc
    r = 0.0; s = 0.0
    for (k, i) in enumerate(wetc)
        isempty(nbrs[i]) && continue
        r += abs(η[k] - mean(η[slot[j]] for j in nbrs[i])); s += abs(η[k])
    end
    return s > 0 ? r / (2s) : 0.0     # 1 for a perfect ±1 checkerboard on a bipartite stencil
end

for c in COURANTS
    setstate!()
    dt = min(_cfl_dt(st, SGSFlow(); courant = c), DT_MAX)
    t0 = time()
    vals, vecs, res = arnoldi(v -> jvp(v, c, dt), N, KRYLOV)
    ord = sortperm(abs.(vals); rev = true)[1:min(NEV, length(vals))]
    @printf("\nCourant %.2f: Δt = %.4f s%s, Arnoldi %d (%.0f s)\n", c, dt, ADAPTIVE ? " (adaptive)" : "",
            length(vals), time() - t0)
    @printf("%3s %12s %10s %10s %9s %7s %8s  %s\n", "#", "|μ|", "arg μ/π", "residual", "rough", "η-share", "depth", "peak cell (lon, lat)")
    cols = Vector{Vector{Float64}}()
    for (r, k) in enumerate(ord)
        u = vecs[:, k]
        η = abs.(u[1:nc]); q = abs.(u[nc+1:end])
        share = sum(abs2, η) / (sum(abs2, η) + sum(abs2, q) + eps())
        rg = roughness(η)
        p = wetc[argmax(η)]
        @printf("%3d %12.8f %10.4f %10.2e %9.3f %7.2f %8.3f  %d (%.5f, %.5f)%s\n", r, abs(vals[k]), angle(vals[k]) / π,
                res[k], rg, share, V0[p] / A[p], p, lon[p], lat[p],
                abs(vals[k] - 1) < 1e-6 && rg < 0.05 ? "  mass" : "")
        push!(cols, η ./ (maximum(η) + eps()))
    end
    if !isempty(SAVE)
        open("$(SAVE)_c$(c).csv", "w") do io
            println(io, join(vcat(["cell", "lon", "lat", "depth"], ["eta$(r)" for r in eachindex(cols)]), ","))
            for (k, i) in enumerate(wetc)
                println(io, join(vcat([i, lon[i], lat[i], V0[i] / A[i]], [col[k] for col in cols]), ","))
            end
        end
    end
end
