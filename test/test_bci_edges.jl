# test/test_bci_edges.jl — LISFLOOD-FP .bci edge (N/E/S/W) entries
#
#   E1  the parser keeps an edge entry's range (x for N/S, y for E/W, either
#       order); bci_edge_range sorts it
#   E2  a raster-aligned Cartesian mesh (British National Grid, --bc-epsg
#       27700): N/S/E/W ranges over a whole side, a partial range (the sides
#       it overlaps; weights = the overlap), a range inside one cell, a range
#       off the domain (warned, nothing changes); FREE opens, CLOSED/QFIX
#       close; HFIX warned and skipped; the same on a lon/lat grid without a
#       CRS
#   E3  a ragged outline (nodata dropped): a notch open to the north — its
#       bottom is on the outer edge (the first data cell from the north in
#       each column); a nodata hole — its sides facing north are behind the
#       domain's north edge and not selected
#   E4  other mesh families (hexagons, Voronoi, triangles — whose north edge is
#       a sawtooth of sides 60° off north): the sides selected face north
#       within 80°, nothing lies beyond them, and the width they cover along x
#       is the domain's extent at most and most of it
#   E5  a short run with every other side closed: water leaves through the
#       opened range only
#   E6  the CLI: an S QFIX inflow (q × width, exact volume) and an N FREE
#       outlet under --bc-epsg; --rerun reproduces it bit for bit
#   E7  --closed-boundaries then the .bci (0.17.0): its FREE range opens a
#       side of a closed domain
#
#   FLOODA5_NO_VIS=1 julia --project=. test/test_bci_edges.jl

ENV["FLOODA5_NO_VIS"] = "1"
ENV["FLOODMODEL_INCLUDE_ONLY"] = "1"
include(joinpath(@__DIR__, "..", "FloodModel.jl"))
ENV["FLOODMODEL_INCLUDE_ONLY"] = ""

using Test, Logging, ArchGDAL

const DIR = mktempdir()
_quiet(f) = with_logger(f, SimpleLogger(stderr, Logging.Error))
_run(args) = with_logger(NullLogger()) do
    redirect_stdout(devnull) do
        main(copy(args))
    end
end
_same_results(a, b) = FO.frame_times(a) == FO.frame_times(b) &&
    all(v -> isequal(FO.read_var(a, v), FO.read_var(b, v)), FO.frame_vars(a))

# ── rasters in British National Grid: NX × NY pixels of PX m, top-left corner (X0, Y0)
const PX = 10.0
const X0, Y0 = 340_000.0, 556_120.0
const ND = -9999.0
function _raster(path, z)
    nx, ny = size(z)
    ArchGDAL.create(path; driver = ArchGDAL.getdriver("GTiff"), width = nx, height = ny,
                    nbands = 1, dtype = Float64) do ds
        ArchGDAL.setgeotransform!(ds, [X0, PX, 0.0, Y0, 0.0, -PX])
        ArchGDAL.setproj!(ds, ArchGDAL.toWKT(ArchGDAL.importEPSG(27700)))
        ArchGDAL.setnodatavalue!(ArchGDAL.getband(ds, 1), ND)
        ArchGDAL.write!(ds, z, 1)
    end
    return path
end
_mesh(path) = _quiet(() -> generate_cartesian_mesh_raster(path))
# the CLI's open boundaries (normal-depth outflow; the library's default is the legacy one)
_state(m) = _quiet(() -> initialise_flow_model(m, StandardFlow(); open_boundary = :normal))

const BNG = "EPSG:27700"
const NX, NY = 10, 8
const MFULL = _mesh(_raster(joinpath(DIR, "full.tif"), [1.0 + 0.01c + 0.02r for c in 1:NX, r in 1:NY]))
const XE, YS = X0 + NX * PX, Y0 - NY * PX            # east and south edges

E(t, a, b, code = "FREE", val = "") = t in ('N', 'S') ? BCIEntry(t, a, NaN, b, NaN, code, val) :
                                                         BCIEntry(t, NaN, a, NaN, b, code, val)

"the BNG midpoint of ghost edge k (from the selection's geometry)"
_mid(geo, k) = (geo.xm[k], geo.ym[k])

@testset "E1 — parser: edge ranges" begin
    f = joinpath(DIR, "p.bci")
    write(f, "# test\nN 75641 75666 FREE\nS  20 10 QFIX 0.5\nE 3.5 1.5 FREE\nW 7 9 HFIX 2.0\nP 1.0 2.0 QFIX 3\n")
    es, _ = _quiet(() -> parse_bci_file(f))
    @test [e.boundary_type for e in es] == ['N', 'S', 'E', 'W', 'P']
    @test (es[1].x1, es[1].x2) == (75641.0, 75666.0) && isnan(es[1].y1) && isnan(es[1].y2)
    @test bci_edge_range(es[1]) == (75641.0, 75666.0)
    @test bci_edge_range(es[2]) == (10.0, 20.0) && es[2].bc_value == "0.5"
    @test (es[3].y1, es[3].y2) == (3.5, 1.5) && isnan(es[3].x1)
    @test bci_edge_range(es[3]) == (1.5, 3.5)
    @test bci_edge_range(es[4]) == (7.0, 9.0)
    @test (es[5].x1, es[5].y1, es[5].x2, es[5].y2) == (1.0, 2.0, 1.0, 2.0)
end

@testset "E2 — a raster-aligned Cartesian mesh: whole, partial, narrow and empty ranges" begin
    st = _state(MFULL)
    geo = _quiet(() -> bci_side_geometry(st.ghost_edges, MFULL.cells; crs = BNG))
    @test length(st.ghost_edges) == 2NX + 2NY
    # the sides' midpoints back in BNG, on the raster's edges
    for k in eachindex(st.ghost_edges)
        x, y = _mid(geo, k)
        @test min(abs(x - X0), abs(x - XE), abs(y - Y0), abs(y - YS)) < 1e-3
    end
    # whole sides (ranges reach past the corners, either order)
    for (t, a, b, n, side) in (('N', X0 - 50, XE + 50, NX, (k -> abs(geo.ym[k] - Y0) < 1e-3)),
                               ('S', XE + 50, X0 - 50, NX, (k -> abs(geo.ym[k] - YS) < 1e-3)),
                               ('E', YS - 5, Y0 + 5, NY, (k -> abs(geo.xm[k] - XE) < 1e-3)),
                               ('W', YS, Y0, NY, (k -> abs(geo.xm[k] - X0) < 1e-3)))
        sel = select_bci_edge(E(t, a, b), geo)
        @test length(sel.sides) == n && all(side, sel.sides) && sel.n_hidden == 0
        @test sum(sel.weights) ≈ n * PX rtol = 1e-4
    end
    # partial: x 25–55 overlaps pixels 2–5 (0-based): weights 5, 10, 10, 5
    sel = select_bci_edge(E('N', X0 + 55, X0 + 25), geo)
    @test maximum(abs.(sort([geo.xm[k] for k in sel.sides]) .- (X0 .+ [25, 35, 45, 55]))) < 1e-2
    @test sort(sel.weights) ≈ [5, 5, 10, 10] rtol = 1e-4
    # on cell boundaries: 20–60 → pixels 2–5 exactly, no neighbour by a touch
    sel = select_bci_edge(E('N', X0 + 20, X0 + 60), geo)
    @test length(sel.sides) == 4
    @test sum(sel.weights) ≈ 40 rtol = 1e-4
    # inside one cell (narrower than a side), and a point
    sel = select_bci_edge(E('W', Y0 - 33, Y0 - 34), geo)
    @test length(sel.sides) == 1
    @test geo.ym[sel.sides[1]] ≈ Y0 - 35 atol = 1e-3
    @test sel.weights[1] ≈ 1.0 rtol = 1e-3
    sel = select_bci_edge(E('E', Y0 - 33, Y0 - 33), geo)
    @test length(sel.sides) == 1
    @test geo.xm[sel.sides[1]] ≈ XE atol = 1e-3
    # off the domain: nothing selected
    @test isempty(select_bci_edge(E('N', XE + 10, XE + 100), geo).sides)

    # apply: FREE opens, CLOSED and QFIX close, HFIX and the empty range warned
    for k in eachindex(st.ghost_cell_bc); st.ghost_cell_bc[k] = Closed; end
    es = [E('N', X0 + 25, X0 + 55, "FREE"), E('W', YS, Y0, "QFIX", "0.2"), E('S', X0, XE, "FREE"),
          E('S', X0 + 40, XE, "CLOSED"), E('E', YS, Y0, "HFIX", "3.0"), E('N', XE + 10, XE + 20, "FREE"),
          E('E', YS, Y0, "QVAR", "missing")]
    local inflows
    logs = Test.collect_test_logs() do
        inflows = apply_bci_edge_entries!(st.ghost_edges, st.ghost_cell_bc, MFULL.cells, es;
                                          crs = BNG, series = Dict{String,Tuple{Vector{Float64},Vector{Float64}}}())
    end[1]
    warns = [string(l.message) for l in logs if l.level == Logging.Warn]
    infos = [string(l.message) for l in logs if l.level == Logging.Info]
    @test any(occursin("HFIX", w) && occursin("not implemented", w) for w in warns)
    @test any(occursin("selects no boundary side", w) for w in warns)
    @test any(occursin("series 'missing' not found", w) for w in warns)
    @test any(occursin("BCI N x 340025.0–340055.0 (EPSG:27700) FREE: 4 sides of 4 cells", i) for i in infos)
    opened = Set(k for k in eachindex(st.ghost_cell_bc) if st.ghost_cell_bc[k] === ZeroGradient)
    want = Set(k for k in eachindex(st.ghost_edges) if
               (abs(geo.ym[k] - Y0) < 1e-3 && X0 + 20 < geo.xm[k] < X0 + 60) ||     # N FREE
               (abs(geo.ym[k] - YS) < 1e-3 && geo.xm[k] < X0 + 40))                 # S FREE less CLOSED
    @test opened == want
    @test length(inflows) == 1 && inflows[1][1].bc_code == "QFIX"
    cs, ws = bci_edge_cell_widths(st.ghost_edges, inflows[1][2])
    @test length(cs) == NY && issorted(cs)
    @test sum(ws) ≈ NY * PX rtol = 1e-4

    # a lon/lat grid, no CRS: ranges in degrees, weights in metres
    m = _quiet(() -> generate_cartesian_mesh_bounds(0.0, 0.0, 0.0018, 0.0018, 20.0))
    s = _state(m)
    g = bci_side_geometry(s.ghost_edges, m.cells)
    lat_n = maximum(c.center_lat for c in m.cells)
    sel = select_bci_edge(E('N', 0.0004, 0.0011), g)
    @test !isempty(sel.sides) && all(s.ghost_edges[k].ny > 0.99 for k in sel.sides)
    @test all(m.cells[s.ghost_edges[k].cell_index].center_lat == lat_n for k in sel.sides)
    @test sum(sel.weights) ≈ deg2rad(0.0007) * A5Grid._EARTH_R rtol = 1e-3
end

# ── a ragged outline: a notch open to the north and a nodata hole
#    columns c, rows r (1 = top); notch: c 4–5, r 1–3; hole: c 7–8, r 4–5
const ZR = [((c in 4:5 && r <= 3) || (c in 7:8 && r in 4:5)) ? ND : 5.0 + 0.05r for c in 1:NX, r in 1:NY]
const MRAG = _mesh(_raster(joinpath(DIR, "ragged.tif"), ZR))

@testset "E3 — a ragged outline: notches on the edge, holes behind it" begin
    st = _state(MRAG)
    geo = _quiet(() -> bci_side_geometry(st.ghost_edges, MRAG.cells; crs = BNG))
    sel = select_bci_edge(E('N', X0, XE), geo)
    ys = Dict(k => geo.ym[k] for k in sel.sides)
    # every column once: the raster's top row, the notch's bottom (row 4's top)
    @test sort([round(Int, (geo.xm[k] - X0 - 5) / PX) for k in sel.sides]) == collect(0:NX - 1)
    @test all(abs(ys[k] - (X0 + 30 < geo.xm[k] < X0 + 50 ? Y0 - 3PX : Y0)) < 1e-3 for k in sel.sides)
    # the hole's sides facing north (row 6's tops, columns 7–8) are behind the north edge
    @test sel.n_hidden == 2
    # E across the hole's rows: the raster's east edge only (the hole's west wall faces east but is hidden)
    sel = select_bci_edge(E('E', Y0 - 5PX, Y0 - 3PX), geo)
    @test all(abs(geo.xm[k] - XE) < 1e-3 for k in sel.sides) && length(sel.sides) == 2 && sel.n_hidden == 2
    # W across the notch: the raster's west edge only (the notch's east wall faces west, from row 1 to 3
    # — but it is behind column 1's west edge)
    sel = select_bci_edge(E('W', Y0 - 3PX, Y0), geo)
    @test all(abs(geo.xm[k] - X0) < 1e-3 for k in sel.sides) && length(sel.sides) == 3 && sel.n_hidden == 3
end

@testset "E4 — other mesh families: north-facing, outermost, covering the extent" begin
    gen = joinpath(@__DIR__, "..", "mesh", "mesh_families.py")
    A5Grid._find_python()
    for (name, args) in (("hex", ("hex", "--dx", "30")),
                         ("voronoi", ("voronoi", "--dx", "40", "--jitter", "0.3", "--lloyd", "5")),
                         ("tri_equi", ("tri-equi", "--dx", "40")))
        out = joinpath(DIR, "$name.parquet")
        run(pipeline(Cmd([A5Grid.PYTHON_CMD[], gen, args..., "--bbox", "0.0,0.0,0.006,0.006", "--out", out]);
                     stdout = devnull))
        m = _quiet(() -> load_mesh_geoparquet(out))
        s = _state(m)
        g = bci_side_geometry(s.ghost_edges, m.cells)
        lons = [p[1] for c in m.cells for p in c.boundary]
        sel = select_bci_edge(E('N', -1.0, 1.0), g)
        @test !isempty(sel.sides)
        @test all(s.ghost_edges[k].ny >= cosd(80) for k in sel.sides)
        # nothing of the domain north of a selected side's midpoint: the side
        # is the northern edge at that longitude
        for k in sel.sides
            x0, y0 = g.xm[k], g.ym[k]
            @test !any(c -> begin
                       b = c.boundary
                       any(i -> (b[i][1] - x0) * (b[i + 1][1] - x0) < 0 &&
                                b[i][2] + (b[i + 1][2] - b[i][2]) * (x0 - b[i][1]) / (b[i + 1][1] - b[i][1]) > y0 + 1e-9,
                           1:length(b) - 1)
                   end, m.cells)
        end
        extent = deg2rad(maximum(lons) - minimum(lons)) * A5Grid._EARTH_R
        @test sum(sel.weights) <= extent * (1 + 1e-6)
        @test sum(sel.weights) >= 0.75 * extent
    end
end

@testset "E5 — a short run: water leaves through the opened range only" begin
    # the ragged mesh: every side faces nodata or the raster's edge; close all,
    # open the north edge's x 60–100 (the raster's top row, columns 7–10)
    st = _state(MRAG)
    for k in eachindex(st.ghost_cell_bc); st.ghost_cell_bc[k] = Closed; end
    _quiet(() -> apply_bci_edge_entries!(st.ghost_edges, st.ghost_cell_bc, MRAG.cells,
                                         [E('N', X0 + 60, X0 + 100)]; crs = BNG))
    geo = _quiet(() -> bci_side_geometry(st.ghost_edges, MRAG.cells; crs = BNG))
    open_k = findall(==(ZeroGradient), st.ghost_cell_bc)
    @test length(open_k) == 4 && all(abs(geo.ym[k] - Y0) < 1e-3 && geo.xm[k] > X0 + 60 for k in open_k)
    for i in eachindex(st.volume)
        st.water_depth[i] = 0.5; st.volume[i] = 0.5 * st.cell_area[i]
    end
    v0 = sum(st.volume)
    _quiet() do; for _ in 1:200; step_standard!(st, 0.5); end; end
    @test st.vol_removed > 0.0
    @test sum(st.volume) + st.vol_removed ≈ v0 rtol = 1e-12
    @test all(st.ghost_edges[k].flux_prev == 0.0 for k in eachindex(st.ghost_edges) if !(k in open_k))
    @test all(st.ghost_edges[k].flux_prev != 0.0 for k in open_k)
end

@testset "E6 — the CLI: S QFIX in, N FREE out, --bc-epsg; --rerun" begin
    # a catchment in a nodata margin (every side starts closed), bed falling to the north
    z = [(c in (1, NX + 2) || r in (1, NY + 2)) ? ND : 5.0 + 0.05r for c in 1:NX + 2, r in 1:NY + 2]
    mesh = joinpath(DIR, "margin.parquet")
    _quiet(() -> save_mesh_geoparquet(_mesh(_raster(joinpath(DIR, "margin.tif"), z)), mesh))
    bci = joinpath(DIR, "edges.bci")
    q = 0.01                                              # m²/s
    write(bci, "S $(X0 + 20) $(X0 + 40) QFIX $q\nN $(X0 + 100) $(X0 + 60) FREE\n")
    o = joinpath(DIR, "e6.h5")
    T = 1200.0
    args = ["--meshload", mesh, "--inflow-bci", bci, "--bc-epsg", "27700", "--sim-duration", string(T),
            "--output", o, "--output-interval", "600"]
    _run(args)
    s = FO.run_info(o)["summary"]
    @test s["vol_added_m3"] ≈ q * 20.0 * T rtol = 1e-4        # q × 20 m (two cells) × T
    @test s["vol_removed_m3"] > 0.0
    @test abs(s["mass_balance_error_m3"]) < 1e-9 * s["vol_added_m3"]
    # without the N entry every side is closed: nothing leaves
    bci2 = joinpath(DIR, "in_only.bci")
    write(bci2, "S $(X0 + 20) $(X0 + 40) QFIX $q\n")
    o2 = joinpath(DIR, "e6_closed.h5")
    _run(["--meshload", mesh, "--inflow-bci", bci2, "--bc-epsg", "27700", "--sim-duration", string(T),
          "--output", o2, "--output-interval", "600"])
    @test FO.run_info(o2)["summary"]["vol_removed_m3"] == 0.0
    # --rerun with the .bci gone
    r = joinpath(DIR, "e6_rerun.h5")
    mv(bci, bci * ".away")
    try
        _run(["--rerun", o, "--output", r])
    finally
        mv(bci * ".away", bci)
    end
    @test _same_results(o, r)
end

@testset "E7 — --closed-boundaries then the .bci: its FREE entries open sides (0.17.0)" begin
    # a raster without nodata (every side open by default), bed falling to the north
    z = [5.0 + 0.05r for c in 1:NX, r in 1:NY]
    mesh = joinpath(DIR, "open.parquet")
    _quiet(() -> save_mesh_geoparquet(_mesh(_raster(joinpath(DIR, "open.tif"), z)), mesh))
    q, T = 0.01, 1200.0
    go(bci_text, name; closed = true) = begin
        f = joinpath(DIR, name * ".bci"); write(f, bci_text)
        o = joinpath(DIR, name * ".h5")
        _run(vcat(["--meshload", mesh, "--inflow-bci", f, "--bc-epsg", "27700", "--sim-duration", string(T),
                   "--output", o, "--output-interval", "600"], closed ? ["--closed-boundaries"] : String[]))
        o
    end
    # closed domain, inflow only: nothing leaves
    s_in = FO.run_info(go("S $(X0 + 20) $(X0 + 40) QFIX $q\n", "e7_in"))["summary"]
    @test s_in["vol_removed_m3"] == 0.0
    # closed domain with an N FREE range: water leaves through it (before 0.17.0
    # --closed-boundaries came last and closed it again: vol_removed was 0)
    o = go("S $(X0 + 20) $(X0 + 40) QFIX $q\nN $(X0 + 60) $(X0 + 100) FREE\n", "e7_free")
    s = FO.run_info(o)["summary"]
    @test s["vol_removed_m3"] > 0.0
    @test abs(s["mass_balance_error_m3"]) < 1e-9 * s["vol_added_m3"]
    # the E6 margin catchment (sides closed by the nodata) gives the same with or
    # without --closed-boundaries: the .bci opens the same N range either way
    margin = joinpath(DIR, "margin.parquet")
    f6 = joinpath(DIR, "edges.bci")
    a6 = ["--meshload", margin, "--inflow-bci", f6, "--bc-epsg", "27700", "--sim-duration", string(T),
          "--output-interval", "600"]
    o6 = joinpath(DIR, "e7_margin.h5"); o6c = joinpath(DIR, "e7_margin_closed.h5")
    _run(vcat(a6, ["--output", o6]))
    _run(vcat(a6, ["--output", o6c, "--closed-boundaries"]))
    @test FO.run_info(o6c)["summary"]["vol_removed_m3"] > 0.0
    @test _same_results(o6, o6c)
end
