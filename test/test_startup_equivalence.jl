# test/test_startup_equivalence.jl
# --------------------------------
# The faster start-up builders (0.10.0) against the straightforward code they
# replaced, kept here as references — exact equality, no tolerances:
#
#   S1  cell-id normalisation: `_to_hex` without BigInt, `_norm_cell_id`'s
#       fast path (16 lowercase hex digits) and `tryparse` for the rest
#   S2  `_shared_edge` on pre-rounded vertices (`_rounded_boundary`) and the
#       edge list built with it: widths and edge geometry as the two-argument
#       `_edge_length_m` / `_edge_geometry` give them
#   S3  ghost edges: each cell's edges from `_cell_edges_csr` (the mean-width
#       fallback) = the scan of every edge; the SGS boundary slopes from the
#       bucket grid = the scan over every pair of boundary cells, ties
#       included
#   S4  one BLAS thread in the WLSQ and diamond builders: the same weights
#       and table as with several, and the thread count restored
#
# Meshes: Cartesian (in process; with NaN cells), A5 res 14, and the planar
# families' centroidal Voronoi and Delaunay triangles (mixed valence, cell
# sizes vary). The whole initialised state of the base code vs this code on
# larger meshes (IGEO7 Alzette included): test/startup_snapshot.jl (manual).
#
#   FLOODA5_NO_VIS=1 julia --project=. test/test_startup_equivalence.jl

ENV["FLOODMODEL_INCLUDE_ONLY"] = "1"
include(joinpath(@__DIR__, "..", "FloodModel.jl"))
ENV["FLOODMODEL_INCLUDE_ONLY"] = ""
include(joinpath(@__DIR__, "state_digest.jl"))

using Test, Logging, Random
using LinearAlgebra: BLAS

_quiet(f) = with_logger(f, SimpleLogger(stderr, Logging.Warn))
_bits(a) = reinterpret(UInt64, collect(Float64, a))
_same(a, b) = size(a) == size(b) && _bits(vec(a)) == _bits(vec(b))

# ── references: the code before 0.10.0 ──────────────────────────────────────
_ref_to_hex(x) = string(UInt64(BigInt(x) & BigInt(0xffffffffffffffff)), base=16, pad=16)
function _ref_norm(id::AbstractString)
    try
        return _ref_to_hex(parse(UInt64, id, base=16))
    catch
        return String(id)
    end
end
_ref_cell_edges(E, i) = [e for e in 1:E.n_edges if E.cell_i[e] == i || E.cell_j[e] == i]
function _ref_sgs_boundary_slopes(cells, boundary_mask, zlow, adj, id_idx)
    n = length(cells)
    own = fill(NaN, n)
    bidx = [i for i in 1:n if boundary_mask[i] && isfinite(zlow[i])]
    for i in bidx
        own[i] = _thalweg_slope(i, cells, zlow, adj, id_idx)
    end
    out = fill(NaN, n)
    d2m = A5Grid._EARTH_R * π / 180.0
    for i in bidx
        r = 5.0 * sqrt(_area_or_one(A5Grid._polygon_area_m2(cells[i].boundary)))
        lat0 = cells[i].center_lat; lon0 = cells[i].center_lon; mx = d2m * cosd(lat0)
        best = 0; zb = Inf
        for j in bidx
            isfinite(own[j]) || continue
            hypot((cells[j].center_lon - lon0) * mx, (cells[j].center_lat - lat0) * d2m) <= r || continue
            zlow[j] < zb && (best = j; zb = zlow[j])
        end
        best == 0 || (out[i] = max(own[best], 1e-4))
    end
    return out
end

# ── meshes ──────────────────────────────────────────────────────────────────
function _cart()
    R = A5Grid._EARTH_R; dx = 20.0; dd = rad2deg(dx / R)
    m = generate_cartesian_mesh_bounds(0.0, 0.0, 29.5 * dd, 23.5 * dd, dx; lat_ref = 0.0)
    n = length(m.cells)
    e = [0.001 * (m.cells[i].center_lon / dd) * dx + 0.002 * sin(1.3 * i) for i in 1:n]
    e[1:17:n] .= NaN
    m.static_vars["elevation"] = e
    return m
end
const _AOI = """{"type": "Feature", "properties": {}, "geometry": {"type": "Polygon",
  "coordinates": [[[172.610, -43.515], [172.640, -43.515], [172.640, -43.495],
                   [172.610, -43.495], [172.610, -43.515]]]}}"""
function _planar(name, args...)
    A5Grid._find_python()
    out = joinpath(mktempdir(), "$name.parquet")
    run(pipeline(Cmd([A5Grid.PYTHON_CMD[], joinpath(@__DIR__, "..", "mesh", "mesh_families.py"),
                      args..., "--bbox", "0.0,0.0,0.005,0.005", "--out", out]); stdout = devnull))
    return load_mesh_geoparquet(out)
end
"The mesh with its cells in a shuffled order (index order ≠ spatial order)."
_shuffled(m) = permute_mesh(m, randperm(MersenneTwister(7), length(m.cells)))

const MESHES = _quiet() do
    [("cartesian", _cart()),
     ("cartesian_shuffled", _shuffled(_cart())),
     ("a5", A5Grid.mesh_for_aoi(_AOI, 14)),
     ("voronoi", _planar("voronoi", "voronoi", "--dx", "40", "--jitter", "0.3", "--lloyd", "5")),
     ("tri_delaunay", _shuffled(_planar("tri", "tri-delaunay", "--dx", "40", "--jitter", "0.3", "--lloyd", "5")))]
end
const STATES = Dict(name => _quiet(() -> initialise_flow_model(m, StandardFlow();
                                        scheme_options(:recommended, :standard)...))
                    for (name, m) in MESHES)

# ── S1 ──────────────────────────────────────────────────────────────────────
@testset "S1 — cell-id normalisation" begin
    rng = MersenneTwister(1)
    us = vcat(UInt64[0, 1, 0xf, typemax(UInt64), typemax(UInt64) - 1, 0x8000000000000000],
              rand(rng, UInt64, 2000), [rand(rng, UInt64) >> rand(rng, 0:63) for _ in 1:2000])
    for u in us
        @test A5Grid._to_hex(u) == _ref_to_hex(u)
        x = reinterpret(Int64, u)
        @test A5Grid._to_hex(x) == _ref_to_hex(x)
        @test A5Grid._to_hex(BigInt(u)) == _ref_to_hex(u)
    end
    @test A5Grid._to_hex(typemin(Int64)) == _ref_to_hex(typemin(Int64))
    @test A5Grid._to_hex(Int64(-1)) == "ffffffffffffffff"
    ids = String["", "0", "f", "abc", "ABC", "0abc", "0x1f", "+1f", "-1f", " 1f", "1f ",
                 "g", "cart_1_2", "1_2", "ffffffffffffffff", "FFFFFFFFFFFFFFFF",
                 "10000000000000000", "0000000000000000", "00000000000000000001",
                 "0123456789abcdeg", "0123456789abcdef", "0123456789ABCDEF", "é123456789abcde",
                 "0123456789abcdeé"]
    for u in us
        h = string(u, base=16)
        append!(ids, [h, lpad(h, 16, '0'), uppercase(h), "0x" * h, lpad(h, 18, '0')])
    end
    for (_, m) in MESHES, c in m.cells
        push!(ids, c.id)
    end
    for id in ids
        @test _norm_cell_id(id) == _ref_norm(id)
        @test A5Grid._to_hex_safe(id) == _ref_norm(id)
        @test _norm_cell_id((s = " " * id * " "; SubString(s, 2, prevind(s, lastindex(s))))) == _ref_norm(id)
    end
end

# ── S2 ──────────────────────────────────────────────────────────────────────
@testset "S2 — shared edges and the edge list ($name)" for (name, m) in MESHES
    cells = m.cells
    rnd = [A5Grid._rounded_boundary(c.boundary) for c in cells]
    st = STATES[name]; E = st.edges
    rng = MersenneTwister(3)
    prs = vcat([(E.cell_i[e], E.cell_j[e]) for e in 1:E.n_edges],
                 [(E.cell_j[e], E.cell_i[e]) for e in 1:E.n_edges],
                 [(rand(rng, 1:length(cells)), rand(rng, 1:length(cells))) for _ in 1:500])
    @test all(prs) do (i, j)
        A5Grid._shared_edge(cells[i].boundary, rnd[i], cells[j].boundary, rnd[j]) ===
            A5Grid._shared_edge(cells[i].boundary, cells[j].boundary)
    end
    # the edge list: as the two-argument helpers give each edge (the loop
    # cell is cell_i: adjacency is symmetric on these meshes)
    ok_w = ok_g = true
    for e in 1:E.n_edges
        i = E.cell_i[e]; j = E.cell_j[e]; ci = cells[i]; cj = cells[j]
        w = _edge_length_m(ci.boundary, cj.boundary)
        ok_w &= E.width[e] === (isnan(w) ? sqrt(st.cell_area[i]) : w)
        ct, skx, sky = A5Grid._edge_geometry(ci.boundary, cj.boundary, ci.center_lon, ci.center_lat,
                                             cj.center_lon, cj.center_lat)
        ok_g &= E.cos_theta[e] === (isnan(ct) ? 1.0 : ct) &&
                E.skew_x[e] === (isnan(ct) ? 0.0 : skx) && E.skew_y[e] === (isnan(ct) ? 0.0 : sky)
    end
    @test ok_w
    @test ok_g
end

@testset "S2 — rounding ties and closing vertices" begin
    sq(x0, y0, d) = [[x0, y0], [x0 + d, y0], [x0 + d, y0 + d], [x0, y0 + d], [x0, y0]]
    a = sq(0.1, 0.2, 1e-4)
    b = [[v[1] + 1e-4, v[2]] for v in a]                       # east neighbour
    c = [[v[1] + 1e-4 + 4e-10, v[2] - 4e-10] for v in a]         # within rounding
    d = [[v[1] + 1e-4 + 6e-10, v[2]] for v in a]                 # across a rounding boundary
    for (p, q) in ((a, b), (b, a), (a, c), (c, a), (a, d), (d, a), (a, a), (a, sq(5.0, 5.0, 1.0)))
        @test A5Grid._shared_edge(p, A5Grid._rounded_boundary(p), q, A5Grid._rounded_boundary(q)) ===
              A5Grid._shared_edge(p, q)
    end
end

# ── S3 ──────────────────────────────────────────────────────────────────────
@testset "S3 — ghost edges: cell edges and SGS boundary slopes ($name)" for (name, m) in MESHES
    st = STATES[name]; E = st.edges; n = length(m.cells)
    ptr, idx = _cell_edges_csr(E, n)
    @test all(i -> idx[ptr[i]:ptr[i + 1] - 1] == _ref_cell_edges(E, i), 1:n)
    # SGS slopes: synthetic valley floors — smooth, with ties (quantised), and
    # constant (every candidate ties)
    cells = m.cells
    id_idx = Dict(st.cell_ids[i] => i for i in 1:n)
    rng = MersenneTwister(11)
    base = [1e3 * cells[i].center_lon + 2e3 * cells[i].center_lat for i in 1:n]
    for zlow in (base .+ 0.01 .* randn(rng, n), round.(base .+ 0.5 .* randn(rng, n)),
                 fill(3.0, n), [isodd(i) ? NaN : base[i] for i in 1:n])
        new = _sgs_boundary_slopes(cells, st.boundary_mask, zlow, st.adjacency, id_idx)
        ref = _ref_sgs_boundary_slopes(cells, st.boundary_mask, zlow, st.adjacency, id_idx)
        @test _same(new, ref)
        @test count(isfinite, new) > 0 || all(isnan, zlow)
    end
end

# ── S4 ──────────────────────────────────────────────────────────────────────
@testset "S4 — one BLAS thread in the builders ($name)" for (name, m) in MESHES
    st = STATES[name]
    nt0 = BLAS.get_num_threads()
    nmany = max(2, nt0)
    try
        BLAS.set_num_threads(nmany)
        W = zeros(size(st.wlsq_weights))
        _build_wlsq_weights_impl!(W, st.adj_matrix, st.cell_lons, st.cell_lats)   # several threads
        @test _same(W, st.wlsq_weights)                                          # one thread
        @test BLAS.get_num_threads() == nmany
        T1 = _quiet(() -> _build_diamond_flux_table(m.cells, st.edges))            # several threads
        T2 = _quiet(() -> build_diamond_flux_table(m.cells, st.edges))             # one thread
        @test BLAS.get_num_threads() == nmany                                      # restored
        @test state_digests(T1) == state_digests(T2)
        @test state_digests(T2) == state_digests(st.diamond_table)
    finally
        BLAS.set_num_threads(nt0)
    end
    @test _with_blas_threads(() -> BLAS.get_num_threads(), 1) == 1
    @test BLAS.get_num_threads() == nt0
    @test_throws ErrorException _with_blas_threads(() -> error("x"), 1)
    @test BLAS.get_num_threads() == nt0
end
