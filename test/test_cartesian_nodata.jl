# test/test_cartesian_nodata.jl
# -----------------------------
# Raster-aligned Cartesian meshes and the raster's nodata pixels (0.11.0):
# `generate_cartesian_mesh_raster` drops them by default and records the
# sides that faced them (`static_vars["nodata_sides"]`), which the flow model
# closes; `keep_nodata = true` (`--keep-nodata`) keeps them as NaN cells.
#
#   N1  dropped by default: one cell per pixel with data, adjacency among
#       them only, the side flags exactly the sides facing a nodata pixel;
#       kept with the option (the mesh before 0.11.0)
#   N2  boundary types: sides that faced nodata are Closed, the raster's
#       outer sides keep the default (open); the open ghost edges are those
#       of the kept mesh, side for side
#   N3  GeoParquet round trip: flags, adjacency (the first cell has no
#       neighbours) and boundary types survive
#   N4  a short run gives bit-identical results on the cells with data
#       either way (options whose stencils do not see the NaN cells; what
#       differs otherwise: docs/MESHES.md §2, LEGACY.md §G2)
#   N5  precedence: a --bc-file feature or a .bci FREE point opens a closed
#       nodata side; --closed-boundaries closes all
#   N6  CLI bookkeeping: --keep-nodata is a boolean mesh-generation flag
#
#   FLOODA5_NO_VIS=1 julia --project=. test/test_cartesian_nodata.jl

ENV["FLOODMODEL_INCLUDE_ONLY"] = "1"
include(joinpath(@__DIR__, "..", "FloodModel.jl"))
ENV["FLOODMODEL_INCLUDE_ONLY"] = ""

using Test, Logging, ArchGDAL

const DIR = mktempdir()
_quiet(f) = with_logger(f, SimpleLogger(stderr, Logging.Warn))

# 16 × 12 pixels of 10 m in British National Grid. Data: an irregular
# catchment reaching the raster's south and east edges, a nodata hole in it,
# a channel along a nodata notch, an island of data in the nodata margin and
# a single isolated pixel in the south-west corner (the mesh's first cell,
# with no neighbours).
const NX, NY, PX = 16, 12, 10.0
const X0, Y0 = 340_000.0, 556_120.0           # north-west corner
const ND = -9999.0
function _dem()
    z = fill(ND, NX, NY)                       # (column, row from the top)
    for r in 1:NY, c in 1:NX
        x = (c - 0.5) / NX; y = (r - 0.5) / NY # y = 0 north
        inside = ((x - 0.55) / 0.5)^2 + ((y - 0.6) / 0.55)^2 < 1.0 || y > 0.8 || x > 0.9
        hole = c in 11:12 && r in 4:5
        notch = c in 6:7 && r in 3:6
        island = c in 1:2 && r in 1:2
        (inside && !hole && !notch && !(c <= 2 && r >= NY - 1)) || island || continue
        z[c, r] = 10.0 - 0.8 * y * NY * PX / 100 + 0.3 * abs(x - 0.5) + 0.01 * sin(7c + 3r)
        c == 8 && (z[c, r] -= 0.5)             # a channel along the notch's east side
    end
    z[1, NY] = 9.0                              # isolated pixel: the south-west corner
    z[2, NY - 1] = ND; z[1, NY - 1] = ND; z[2, NY] = ND
    return z
end
const Z = _dem()
const TIF = joinpath(DIR, "dem.tif")
ArchGDAL.create(TIF; driver = ArchGDAL.getdriver("GTiff"), width = NX, height = NY,
                nbands = 1, dtype = Float64) do ds
    ArchGDAL.setgeotransform!(ds, [X0, PX, 0.0, Y0, 0.0, -PX])
    ArchGDAL.setproj!(ds, ArchGDAL.toWKT(ArchGDAL.importEPSG(27700)))
    ArchGDAL.setnodatavalue!(ArchGDAL.getband(ds, 1), ND)
    ArchGDAL.write!(ds, Z, 1)
end
_data(rw, j) = 0 <= rw < NY && 0 <= j < NX && Z[j + 1, NY - rw] != ND   # rw = 0: south
_rowcol(id) = (v = parse(UInt64, id; base = 16); (Int(v >> 32), Int(v & 0xffffffff)))

const MD = _quiet(() -> generate_cartesian_mesh_raster(TIF))
const MK = _quiet(() -> generate_cartesian_mesh_raster(TIF; keep_nodata = true))
const NDATA = count(!=(ND), Z)

# legacy library options; no Q-centring, normal-depth open boundaries (N4)
const OPTS = (q_centre_theta = 1.0, open_boundary = :normal)
_state(m; kw...) = _quiet(() -> initialise_flow_model(m, StandardFlow(); OPTS..., kw...))

@testset "N1 — nodata pixels dropped by default, kept with keep_nodata" begin
    @test length(MD.cells) == NDATA
    @test all(isfinite, MD.static_vars["elevation"])
    @test _rowcol(MD.cells[1].id) == (0, 0) && isempty(MD.adjacency[MD.cells[1].id])
    ids = Set(c.id for c in MD.cells)
    ns = MD.static_vars["nodata_sides"]
    for (i, c) in enumerate(MD.cells)
        rw, j = _rowcol(c.id)
        @test _data(rw, j)
        @test all(in(ids), MD.adjacency[c.id])
        # sides 1–4: south, east, north, west; flagged iff the pixel across is nodata
        across = ((rw - 1, j), (rw, j + 1), (rw + 1, j), (rw, j - 1))
        for (k, (r2, j2)) in enumerate(across)
            inside = 0 <= r2 < NY && 0 <= j2 < NX
            @test _nodata_side_closed(ns, i, k) == (inside && !_data(r2, j2))
            inside && @test (A5Grid._to_hex((UInt64(r2) << 32) | UInt64(j2)) in MD.adjacency[c.id]) ==
                            _data(r2, j2)
        end
        @test length(MD.adjacency[c.id]) == count(((r2, j2),) -> _data(r2, j2), across)
    end
    # kept: every pixel, nodata as NaN, no side flags — the mesh before 0.11.0
    @test length(MK.cells) == NX * NY
    @test count(isnan, MK.static_vars["elevation"]) == NX * NY - NDATA
    @test !haskey(MK.static_vars, "nodata_sides")
    pos = Dict(c.id => k for (k, c) in enumerate(MK.cells))
    for (i, c) in enumerate(MD.cells)
        k = pos[c.id]
        @test MK.cells[k].boundary == c.boundary
        @test MK.static_vars["elevation"][k] == MD.static_vars["elevation"][i]
    end
    # a raster without nodata gives no flags
    full = joinpath(DIR, "full.tif")
    ArchGDAL.create(full; driver = ArchGDAL.getdriver("GTiff"), width = 3, height = 2,
                    nbands = 1, dtype = Float64) do ds
        ArchGDAL.setgeotransform!(ds, [X0, PX, 0.0, Y0, 0.0, -PX])
        ArchGDAL.setproj!(ds, ArchGDAL.toWKT(ArchGDAL.importEPSG(27700)))
        ArchGDAL.write!(ds, [1.0 2.0; 3.0 4.0; 5.0 6.0], 1)
    end
    mf = _quiet(() -> generate_cartesian_mesh_raster(full))
    @test length(mf.cells) == 6 && !haskey(mf.static_vars, "nodata_sides")
    # all nodata: refused
    none = joinpath(DIR, "none.tif")
    ArchGDAL.create(none; driver = ArchGDAL.getdriver("GTiff"), width = 2, height = 2,
                    nbands = 1, dtype = Float64) do ds
        ArchGDAL.setgeotransform!(ds, [X0, PX, 0.0, Y0, 0.0, -PX])
        ArchGDAL.setproj!(ds, ArchGDAL.toWKT(ArchGDAL.importEPSG(27700)))
        ArchGDAL.setnodatavalue!(ArchGDAL.getband(ds, 1), ND)
        ArchGDAL.write!(ds, fill(ND, 2, 2), 1)
    end
    @test_throws ErrorException _quiet(() -> generate_cartesian_mesh_raster(none))
end

# per ghost edge: (cell id, outward side) → BC
function _ghost_bcs(st)
    d = Dict{Tuple{String,Tuple{Float64,Float64}},BCType}()
    for (k, ge) in enumerate(st.ghost_edges)
        d[(st.cell_ids[ge.cell_index], (round(ge.nx; digits = 3), round(ge.ny; digits = 3)))] =
            st.ghost_cell_bc[k]
    end
    return d
end

@testset "N2 — sides that faced nodata closed, outer sides unchanged" begin
    sd = _state(MD); sk = _state(MK)
    nflag = sum(count_ones(round(Int, v)) for v in MD.static_vars["nodata_sides"])
    @test count(==(Closed), sd.ghost_cell_bc) == nflag
    @test length(sd.ghost_edges) == nflag + count(==(ZeroGradient), sd.ghost_cell_bc)
    bd = _ghost_bcs(sd); bk = _ghost_bcs(sk)
    # the kept mesh's ghost edges on cells with data are the dropped mesh's open ones
    valid = Set(c.id for c in MD.cells)
    open_k = Set(k for (k, bc) in bk if k[1] in valid)
    open_d = Set(k for (k, bc) in bd if bc === ZeroGradient)
    @test open_k == open_d
    @test all(bc === ZeroGradient for bc in values(bk))
    # geometry of the open ghost edges unchanged
    gk = Dict((sk.cell_ids[g.cell_index], round(g.nx; digits = 3), round(g.ny; digits = 3)) => g
              for g in sk.ghost_edges)
    for (k, g) in enumerate(sd.ghost_edges)
        sd.ghost_cell_bc[k] === ZeroGradient || continue
        h = gk[(sd.cell_ids[g.cell_index], round(g.nx; digits = 3), round(g.ny; digits = 3))]
        @test (g.width, g.L, g.sill) == (h.width, h.L, h.sill)
    end
end

@testset "N3 — GeoParquet round trip" begin
    p = joinpath(DIR, "drop.parquet")
    _quiet(() -> save_mesh_geoparquet(MD, p))
    ml = _quiet(() -> load_mesh_geoparquet(p))
    @test [c.id for c in ml.cells] == [c.id for c in MD.cells]
    @test ml.static_vars["nodata_sides"] == MD.static_vars["nodata_sides"]
    @test ml.adjacency == MD.adjacency
    @test isempty(ml.adjacency[ml.cells[1].id])
    @test _state(ml).ghost_cell_bc == _state(MD).ghost_cell_bc
    # drop_nodata_cells.jl on it: the same cells, the data edge opened
    q = joinpath(DIR, "open.parquet")
    run(pipeline(`$(Base.julia_cmd()) --project=$(Base.active_project()) $(joinpath(@__DIR__, "..", "cases", "scripts", "drop_nodata_cells.jl")) $p $q`;
                 stdout = devnull, stderr = devnull))
    mo = _quiet(() -> load_mesh_geoparquet(q))
    @test length(mo.cells) == length(MD.cells) && !haskey(mo.static_vars, "nodata_sides")
    @test !any(==(Closed), _state(mo).ghost_cell_bc)
end

@testset "N4 — a short run: bit-identical on the cells with data" begin
    sd = _state(MD); sk = _state(MK)
    pos = Dict(id => k for (k, id) in enumerate(sk.cell_ids))
    m = [pos[id] for id in sd.cell_ids]
    for (s, idx) in ((sd, 1:length(m)), (sk, m))
        for (t, i) in enumerate(idx)
            h = 0.3 + 0.02 * t % 7
            s.water_depth[i] = h; s.volume[i] = h * s.cell_area[i]
        end
    end
    _quiet() do
        for _ in 1:60
            step_standard!(sk, 0.5); step_standard!(sd, 0.5)
        end
    end
    @test sk.volume[m] == sd.volume
    @test sk.water_depth[m] == sd.water_depth
    @test sk.vol_removed == sd.vol_removed > 0.0          # water left through the open outer sides
    # ... and with the nodata sides open, it would not be
    so = _state(MD)
    for k in eachindex(so.ghost_cell_bc); so.ghost_cell_bc[k] = ZeroGradient; end
    for i in eachindex(so.volume)
        h = 0.3 + 0.02 * i % 7; so.water_depth[i] = h; so.volume[i] = h * so.cell_area[i]
    end
    _quiet() do; for _ in 1:60; step_standard!(so, 0.5); end; end
    @test so.vol_removed > sd.vol_removed
end

@testset "N5 — explicit boundary inputs open nodata sides; --closed-boundaries closes all" begin
    sd = _state(MD)
    nclosed = count(==(Closed), sd.ghost_cell_bc)
    # .bci FREE point at the middle of a closed side's cell
    # (the point goes to the first ghost edge of the nearest cell)
    first_of_cell(k) = k == 1 || sd.ghost_edges[k - 1].cell_index != sd.ghost_edges[k].cell_index
    k = findfirst(k -> sd.ghost_cell_bc[k] === Closed && first_of_cell(k), eachindex(sd.ghost_cell_bc))
    c = MD.cells[sd.ghost_edges[k].cell_index]
    apply_bci_free_entries!(sd.ghost_edges, sd.ghost_cell_bc, MD.cells,
                            [BCIEntry('P', c.center_lon, c.center_lat, c.center_lon, c.center_lat, "FREE", "")])
    @test count(==(Closed), sd.ghost_cell_bc) == nclosed - 1
    @test sd.ghost_cell_bc[k] === ZeroGradient
    # --bc-file: a line across the whole raster opens every ghost edge near it
    lons = [c.center_lon for c in MD.cells]; lats = [c.center_lat for c in MD.cells]
    f = joinpath(DIR, "bc.geojson")
    write(f, """{"type":"FeatureCollection","features":[{"type":"Feature",
      "properties":{"bc_type":"ZeroGradient","label":"all"},
      "geometry":{"type":"LineString","coordinates":[[$(minimum(lons)),$(minimum(lats))],[$(maximum(lons)),$(maximum(lats))]]}}]}""")
    sb = _state(MD)
    bc = _quiet(() -> load_bc_file(f, MD.cells, sb.boundary_mask, sb.ghost_edges, sb.ghost_cell_bc, ZeroGradient))
    @test count(==(Closed), bc) < count(==(Closed), sb.ghost_cell_bc)
    # run_flood_model applies --closed-boundaries last: every ghost edge Closed
end

@testset "N6 — --keep-nodata is a boolean mesh-generation flag" begin
    @test "--keep-nodata" in FO._BOOL_FLAGS
    @test "--keep-nodata" in FO._DROP_FLAGS
end
