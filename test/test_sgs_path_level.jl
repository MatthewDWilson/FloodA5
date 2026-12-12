# test/test_sgs_path_level.jl
# ---------------------------
# The SGS flow-path geometry at the face's flow level (0.17.0, Track S5;
# `--sgs-path face`, `SGS_PATH_LEVEL`; HYDRAULICS §9.2, §15.17).
#
# Until 0.16.x a face's path factors (wetted fraction, wetted-area centroid)
# were each cell's at its own level: the level of a nearly empty cell — a
# sub-grid pit that fills and empties every few steps — moved the geometry,
# the flow area the time step is taken from and so the step of the whole
# domain, which drove a checkerboard on rHEALPix at Carlisle. `face` takes
# both cells' at the face's flow level (the higher level, as the flow area).
#
#   P1  face: the face's flow area for the time step does not depend on the
#       lower cell's level (it changes in `cell` mode, on the same state)
#   P2  a level surface (lake at rest): face and cell give the same faces
#       and fluxes, bit for bit — when the cells' levels are the same bits
#       (the volume → level round trip is not exact: the state's volumes are
#       chosen so that it is; with levels a few ulps apart the two modes
#       differ by as many ulps, as on pya5 1.0's mesh in CI)
#   P3  the options: --sgs-path face|cell|on|off, the keyword (Bool, Symbol)
#
#   FLOODA5_NO_VIS=1 julia --project=. test/test_sgs_path_level.jl

ENV["FLOODMODEL_INCLUDE_ONLY"] = "1"
include(joinpath(@__DIR__, "..", "FloodModel.jl"))
ENV["FLOODMODEL_INCLUDE_ONLY"] = ""

using Test, Logging

const _AOI = """{"type":"Feature","properties":{},"geometry":{"type":"Polygon",
  "coordinates":[[[172.610,-43.515],[172.630,-43.515],[172.630,-43.500],[172.610,-43.500],[172.610,-43.515]]]}}"""
const _MESH = A5Grid.mesh_for_aoi(_AOI, 16)
_quiet(f) = with_logger(f, SimpleLogger(stderr, Logging.Error))

# A state on synthetic partly wet tables: ground from z to z + 2 m, wetted
# area from 5% to the whole cell, the wetted-area centroid moving from an
# offset corner to the centre as the level rises; levels `level(i)`.
function _state(level; exact = false)
    s = _quiet(() -> initialise_flow_model(_MESH, StandardFlow(); scheme_options(:recommended, :sgs)...))
    nb = 21; nsl = s.max_neighbours
    tbls = SGSTable[]
    x = [c.center_lon for c in _MESH.cells]
    s.elevation .= 2e-4 .* 111_000 .* (x .- minimum(x))
    for i in eachindex(s.cell_ids)
        z = s.elevation[i]; A = s.cell_area[i]; r = sqrt(A)
        eb = collect(range(z, z + 2.0; length = nb))
        f = (eb .- z) ./ 2.0
        ac = A .* (0.05 .+ 0.95 .* f)
        vc = [0.0; cumsum(0.5 .* (ac[1:end-1] .+ ac[2:end]) .* diff(eb))]
        ea = repeat(10.0 .* (eb .- z) .+ 0.5, 1, nsl)
        ep = repeat(10.0 .+ 2.0 .* (eb .- z), 1, nsl)
        t = SGSTable(eb, vc, ac, A, z, z + 2.0, ea, ep)
        t.wet_cx .= 0.3 .* r .* (1 .- f); t.wet_cy .= -0.2 .* r .* (1 .- f)
        push!(tbls, t)
    end
    s.sgs_tables = tbls
    for i in eachindex(s.cell_ids)
        s.volume[i] = exact ? _vol_exact(tbls[i], level(i)) : _vol(tbls[i], level(i))
    end
    return s
end

# volume at level η from the table (the inverse of wse_from_volume)
function _vol(t, η)
    η <= t.z_min && return 0.0
    k = clamp(searchsortedlast(t.elev_bins, η), 1, length(t.elev_bins) - 1)
    f = (η - t.elev_bins[k]) / (t.elev_bins[k+1] - t.elev_bins[k])
    return t.vol_curve[k] + f * (t.vol_curve[k+1] - t.vol_curve[k])
end

# a volume whose level as the step takes it (`wse_from_volume`) is η bit for
# bit: the nearest float to the interpolated volume that gives it
function _vol_exact(t, η)
    v = _vol(t, η)
    up = v; dn = v
    for _ in 0:4096
        wse_from_volume(t, up) == η && return up
        wse_from_volume(t, dn) == η && return dn
        up = nextfloat(up); dn = prevfloat(dn)
    end
    return v
end

function _faces(mode, level; bump = nothing, exact = false)
    SGS_PATH_LEVEL[] = mode
    s = _state(level; exact)
    bump === nothing || bump(s)
    step_sgs!(s, 0.5)
    return copy(s.ws.face_A), s
end

@testset "P1 — face: the lower cell's level does not move the face" begin
    lev(i) = 0.4 + 0.3 * sin(0.7 * i)                 # partly wet, uneven
    A, s = _faces(:face, lev)
    E = s.edges
    # an interior face whose two cells are both wet, the lower one clearly lower
    w = s.ws.wse
    e = findfirst(e -> s.volume[E.cell_i[e]] > 0 && s.volume[E.cell_j[e]] > 0 &&
                       abs(w[E.cell_i[e]] - w[E.cell_j[e]]) > 0.2 && A[e] > 0, 1:E.n_edges)
    @test e !== nothing
    lo = w[E.cell_i[e]] < w[E.cell_j[e]] ? E.cell_i[e] : E.cell_j[e]
    bump(st) = (st.volume[lo] *= 0.7)                 # lower it further (still wet, still lower)
    A2, _ = _faces(:face, lev; bump)
    @test A2[e] == A[e]
    C, _ = _faces(:cell, lev)
    C2, _ = _faces(:cell, lev; bump)
    @test C2[e] != C[e]
end

@testset "P2 — level water: face == cell, bit for bit" begin
    s0 = _state(i -> 0.9; exact = true)
    @test all(i -> wse_from_volume(s0.sgs_tables[i], s0.volume[i]) === 0.9, eachindex(s0.volume))
    Af, sf = _faces(:face, i -> 0.9; exact = true)
    Ac, sc = _faces(:cell, i -> 0.9; exact = true)
    @test Af == Ac
    @test sf.volume == sc.volume && sf.edges.flux_Q == sc.edges.flux_Q
    @test any(>(0), Af)
end

@testset "P3 — options" begin
    @test _sgs_path_mode("face") === :face
    @test _sgs_path_mode("cell") === :cell && _sgs_path_mode("on") === :cell && _sgs_path_mode(true) === :cell
    @test _sgs_path_mode("off") === :off && _sgs_path_mode(false) === :off
    @test_throws ArgumentError _sgs_path_mode("centroid")
    SGS_PATH_LEVEL[] = :face; SGS_PATH[] = true
    @test SGSOpts(_state(i -> 0.5)) isa SGSOpts{<:Any,<:Any,<:Any,<:Any,<:Any,:face,<:Any}
    SGS_PATH[] = false
    @test SGSOpts(_state(i -> 0.5)) isa SGSOpts{<:Any,<:Any,<:Any,<:Any,<:Any,:off,<:Any}
    SGS_PATH[] = true
end

SGS_PATH_LEVEL[] = :face
println("\nSGS path level tests complete.")
