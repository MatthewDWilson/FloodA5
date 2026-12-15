# test/test_inputs_output.jl — the resolved inputs in the output (/inputs,
# DATA_FORMATS §2; io/FloodA5Inputs.jl, boundaryinputs/inputs_record.jl)
#
#   I1  round trip on a 13 × 13 Cartesian grid (25 m, lon/lat) with every kind
#       of input: --injection-point, --rainpoint, --inflow-point (hydrograph),
#       a .bci with a P QFIX point, a W QVAR edge range (per unit width) and an
#       E FREE range under --closed-boundaries, and --rainfall-series: the
#       sources (kind, origin, cell, the point, the series applied), the rain
#       (knots in SI, the embedded file), the boundary sides (the final
#       conditions, the sides the QVAR enters through, their end points)
#   I2  mass: /inputs/applied frame by frame (the domain's change = what was
#       applied − what left, to round-off) and in total (= /summary: applied,
#       removed, the exact input, the water in the domain); open boundaries
#       with uniform rain; --rerun gives the same /inputs
#   I3  a continuation (--restart): the child's rows are the parent's after
#       t0, bit for bit; its totals before the first row; FA.stitch_restart_applied
#   I4  a branch that replaces the sources: the child's /inputs are its own,
#       the replaced sources' volume before t0 is `other`, mass still closes
#   I5  files without /inputs: derived from the options (points, rates,
#       uniform rain; a note); a format-1 file: nothing
#   I6  the replay server's /api/inputs = FO.inputs_json
#   I7  a checkpoint as 0.14.3–0.19.0 wrote it (no /output/inputs, its own
#       state_id): it reads and verifies; a continuation and a branch from it
#       run, their rows from t0 (`rows_from = t0`), mass consistent with /summary
#
#   FLOODA5_NO_VIS=1 julia --project=. test/test_inputs_output.jl

ENV["FLOODA5_NO_VIS"] = "1"
include(joinpath(@__DIR__, "..", "FloodModel.jl"))
include(joinpath(@__DIR__, "..", "analysis", "FloodA5Analysis.jl"))
const FA = FloodA5Analysis
include(joinpath(@__DIR__, "..", "visualisation", "web_replay.jl"))
using Test, HDF5, Logging, HTTP, JSON3

const DIR = mktempdir()
_run(args) = with_logger(NullLogger()) do
    redirect_stdout(devnull) do
        main(copy(args))
    end
end

const AOI = joinpath(DIR, "aoi.geojson")
write(AOI, """{"type":"FeatureCollection","features":[{"type":"Feature","properties":{},
  "geometry":{"type":"Polygon","coordinates":[[[0.0,0.0],[0.0027,0.0],[0.0027,0.0027],[0.0,0.0027],[0.0,0.0]]]}}]}""")
const MESH = joinpath(DIR, "m.parquet")
const HYD = joinpath(DIR, "hyd.csv");  write(HYD, "t_s,Q\n0,0\n200,0.5\n600,0.2\n")
const RAIN = joinpath(DIR, "rain.csv"); write(RAIN, "t_s,mm_h\n0,0\n300,36\n600,36\n1200,0\n")
const BCI = joinpath(DIR, "e.bci")
write(BCI, "W 0.0005 0.0020 QVAR up\nE 0.0 0.0027 FREE\nP 0.0013 0.0002 QFIX 0.05\n")
write(joinpath(DIR, "e.bdy"), "edge series\nup\n3 seconds\n0.0 0\n0.002 300\n0.001 900\n")

_run(["--meshgen-cartesian", AOI, "--dx", "25", "--meshout", MESH, "--mesh-only"])
const ALL = ["--meshload", MESH, "--flow-model", "standard", "--closed-boundaries",
             "--rainfall-series", RAIN, "--injection-point", "0.0014,0.0012,0.3",
             "--rainpoint", "0.002,0.002,50", "--inflow-point", "0.0010,0.0016,$HYD,river", "--inflow-bci", BCI,
             "--sim-duration", "900", "--output-interval", "120", "--dt-max", "10"]
const O1 = joinpath(DIR, "all.h5")
_run([ALL; "--output"; O1; "--checkpoint-at"; "400"])
const CK = joinpath(DIR, "all_t000400s.ckpt.h5")

# the mass check of a file: frame by frame to round-off, totals = /summary
function _mass_ok(p; rtol = 1e-12)
    m = FO.inputs_mass_check(p)
    ok = m !== nothing && m.max_residual <= 1e-12 * m.scale &&
         isapprox(m.applied, m.summary_applied; rtol) && isapprox(m.added, m.summary_added; rtol) &&
         isapprox(m.removed, m.summary_removed; rtol, atol = 1e-9 * m.scale) && m.domain == m.summary_domain
    ok || @info "mass check of $p" m
    return ok
end

@testset "I1 — round trip: sources, rain, boundaries" begin
    d = FO.read_inputs(O1)
    @test d["derived"] == false && d["attrs"]["layout_version"] == 1 && d["attrs"]["t_start"] == 0.0
    @test d["attrs"]["manning_n"] == "/mesh/manning_n" && d["attrs"]["cell_order"] == "file"
    ids = FO.cell_table(O1).ids
    s = d["sources"]
    n = length(s["kind"])
    # model order: the injection, the rain point, the inflow, the .bci point, then the W edge's cells
    @test s["kind"][1:4] == ["injection", "rain_point", "inflow", "injection"]
    @test s["origin"][1:4] == ["injection-point", "rainpoint", "inflow-point", "bci-point"]
    @test all(==("bci-edge"), s["origin"][5:end]) && all(==("inflow"), s["kind"][5:end]) && n >= 6
    @test s["label"][3] == "river" && all(==("up"), s["label"][5:end])
    @test all(k -> ids[s["cell"][k]] == s["cell_id"][k], 1:n)              # file-order cells, 1-based
    @test (s["lon"][1], s["lat"][1]) == (0.0012, 0.0014) && (s["lon"][3], s["lat"][3]) == (0.0016, 0.0010)
    @test s["series"][1] == (t = [0.0], q = [0.3]) && s["interp"][1] == "constant"
    @test s["series"][3] == (t = [0.0, 200.0, 600.0], q = [0.0, 0.5, 0.2]) && s["interp"][3] == "linear"
    area = FO.cell_area(O1)
    @test s["series"][2].q[1] ≈ 50 / 3.6e6 * area[s["cell"][2]] rtol = 1e-14
    @test s["series"][4] == (t = [0.0], q = [0.05])
    # the W edge: q (m²/s) × each cell's width along y; the widths cover the range (0.0005°–0.002°)
    w = s["width_m"][5:end]
    @test all(isfinite, w) && all(isnan, s["width_m"][1:4])
    @test sum(w) ≈ deg2rad(0.0015) * A5Grid._EARTH_R rtol = 1e-6
    for k in 5:n
        @test s["series"][k].t == [0.0, 300.0, 900.0] && s["series"][k].q ≈ [0.0, 0.002, 0.001] .* w[k-4]
    end
    # rain: the series in m/s, the domain total, the embedded file
    r = d["rainfall"]
    @test r["attrs"]["kind"] == "series" && r["attrs"]["interp"] == "linear" && r["attrs"]["quantity"] == "rate"
    @test r["t"] == [0.0, 300.0, 600.0, 1200.0] && r["rate_m_s"] ≈ [0, 36, 36, 0] ./ 3.6e6
    @test r["volume_rate_m3_s"] ≈ r["rate_m_s"] .* r["attrs"]["area_m2"]
    @test r["attrs"]["area_m2"] ≈ sum(area) && r["attrs"]["constant_rate_m_s"] == 0.0
    h5open(O1) do f
        @test read(attributes(f[r["attrs"]["input"]])["flag"]) == "--rainfall-series"
    end
    # boundaries: every side of the grid's outline; closed but the E FREE range;
    # the W QVAR range's sides closed, carrying its sources
    b = d["boundaries"]
    m = length(b["cell"])
    @test m == 4 * 13 && b["attrs"]["n"] == m && b["attrs"]["default_type"] == "closed"
    @test b["attrs"]["levels"] == "none" && all(≈(25.0; rtol = 1e-6), b["width_m"])
    lon = FO.cell_table(O1).lon
    east = [lon[b["cell"][k]] > 0.0026 && b["lon_a"][k] ≈ b["lon_b"][k] > 0.0026 for k in 1:m]
    @test all(b["type"][east] .== "open") && all(b["type"][.!east] .== "closed")
    @test b["attrs"]["n_open"] == count(east) == 13
    fed = findall(>(0), b["source"])
    @test length(fed) == n - 4 && all(b["source"][fed] .>= 5)
    @test all(k -> b["cell"][k] == s["cell"][b["source"][k]], fed)          # the side's cell is its source's
    @test all(k -> b["lon_a"][k] == b["lon_b"][k] < 1e-6, fed)              # on the west edge
    # the record's raw form: 0-based, as the browser reads it
    raw = FO.inputs_raw(O1)
    @test raw["sources"]["cell"] == s["cell"] .- 1 && raw["sources"]["series_offsets"][1] == 0
    @test raw["boundaries"]["source"] == b["source"] .- 1
end

@testset "I2 — mass from /inputs/applied" begin
    a = FO.read_inputs_applied(O1)
    @test a["t"] == FO.frame_times(O1) && a["t_start"] == [0.0; a["t"][1:end-1]]
    @test a["attrs"]["rows_from"] == "start" && a["attrs"]["domain_before_m3"] == 0.0
    @test size(a["sources_m3"]) == (length(FO.read_inputs(O1)["sources"]["kind"]), length(a["t"]))
    @test all(==(0.0), a["other_m3"]) && all(==(0.0), a["clamp_m3"])
    @test _mass_ok(O1)
    # the injection's 0.3 m³/s, per interval
    @test a["sources_m3"][1, :] ≈ 0.3 .* (a["t"] .- a["t_start"]) rtol = 1e-12
    # the rain: what the steps added is the exact integral (rain is integrated exactly)
    r = FO.read_input_rainfall(O1)
    @test sum(a["rain_m3"]) ≈ FO.read_input_rainfall(O1)["attrs"]["area_m2"] *
                              (0.5 * 36 * 300 + 36 * 300 + 0.5 * (36 + 18) * 300) / 3.6e6 rtol = 1e-10
    # open boundaries and uniform rain on the flat bed, a critical east edge
    # (--bc-file) so water leaves; the frames' volume balance closes
    o2 = joinpath(DIR, "open.h5")
    bcf = joinpath(DIR, "east.geojson")
    write(bcf, """{"type":"FeatureCollection","features":[{"type":"Feature",
      "properties":{"bc_type":"Critical"},
      "geometry":{"type":"LineString","coordinates":[[0.0027,0.0],[0.0027,0.0027]]}}]}""")
    _run(["--meshload", MESH, "--flow-model", "standard", "--rainfall", "200", "--bc-file", bcf,
          "--sim-duration", "900", "--output-interval", "120", "--dt-max", "10", "--output", o2])
    d2 = FO.read_inputs(o2)
    @test d2["rainfall"]["attrs"]["kind"] == "constant" && d2["rainfall"]["rate_m_s"] ≈ [200 / 3.6e6]
    @test isempty(d2["sources"]["kind"]) && size(d2["applied"]["sources_m3"]) == (0, FO.n_frames(o2))
    bt = d2["boundaries"]["type"]
    @test d2["boundaries"]["attrs"]["default_type"] == "open" && Set(bt) == Set(["open", "critical"])
    @test count(==("critical"), bt) >= 13 && d2["boundaries"]["attrs"]["n_open"] == length(bt)
    @test sum(d2["applied"]["boundary_out_m3"]) > 0.0
    @test _mass_ok(o2)
    # --rerun: the same /inputs (paths aside: the embedded copies)
    rr = joinpath(DIR, "all_rerun.h5")
    _run(["--rerun", O1, "--output", rr])
    a1, a2 = FO.inputs_raw(O1), FO.inputs_raw(rr)
    @test isequal(a1["applied"], a2["applied"]) && isequal(a1["boundaries"], a2["boundaries"])
    @test isequal(delete!(copy(a1["sources"]), "attrs"), delete!(copy(a2["sources"]), "attrs"))
    @test a1["rainfall"]["t"] == a2["rainfall"]["t"] && a1["rainfall"]["rate_m_s"] == a2["rainfall"]["rate_m_s"]
end

@testset "I3 — a continuation: the rows after t0 are the uninterrupted run's" begin
    @test isfile(CK)
    t0 = FO.checkpoint_info(CK)["t"]
    o = joinpath(DIR, "cont.h5")
    _run(["--restart", CK, "--output", o])
    ap, ac = FO.read_inputs_applied(O1), FO.read_inputs_applied(o)
    k = count(<=(t0), ap["t"])
    for c in FO.APPLIED_SERIES
        @test isequal(ac[c], ap[c][k+1:end])
    end
    @test isequal(ac["sources_m3"], ap["sources_m3"][:, k+1:end])
    @test ac["t_start"][1] == ap["t"][k] < t0                       # from the parent's last frame
    # the totals before the first row: the parent's up to its frame k
    at = ac["attrs"]
    @test at["rows_from"] == "checkpoint" && at["t_before"] == ap["t"][k]
    @test at["rain_before_m3"] ≈ sum(ap["rain_m3"][1:k]) rtol = 1e-14
    @test ac["sources_before_m3"] ≈ vec(sum(ap["sources_m3"][:, 1:k]; dims = 2)) rtol = 1e-14
    @test at["domain_before_m3"] == ap["domain_m3"][k]
    @test FO.read_inputs(o)["attrs"]["t_start"] == t0
    @test _mass_ok(o)
    st = FA.stitch_restart_applied(O1, o)
    @test st["t"] == ap["t"] && isequal(st["rain_m3"], ap["rain_m3"]) && isequal(st["sources_m3"], ap["sources_m3"])
end

@testset "I4 — a branch with other sources" begin
    t0 = FO.checkpoint_info(CK)["t"]
    o = joinpath(DIR, "branch.h5")
    _run(["--restart", CK, "--restart-mode", "branch", "--injection-point", "0.0020,0.0020,0.6", "--output", o])
    @test FO.run_info(o)["restart"]["groups_replaced"] == "sources"
    d = FO.read_inputs(o)
    # the new point first, then the .bci's (the boundaries group, not replaced)
    s = d["sources"]
    @test s["origin"][1] == "injection-point" && s["series"][1].q == [0.6] && s["origin"][2] == "bci-point"
    @test length(s["kind"]) == length(FO.read_inputs(O1)["sources"]["kind"]) - 2
    @test d["rainfall"]["attrs"]["kind"] == "series"                  # (not replaced: the parent's)
    @test any(>(0), d["boundaries"]["source"])
    a = d["applied"]
    @test a["attrs"]["rows_from"] == "checkpoint, sources replaced"
    @test a["other_m3"][1] > 0.0 && all(==(0.0), a["other_m3"][2:end])  # the replaced sources up to t0
    @test a["attrs"]["other_before_m3"] > 0.0 && all(==(0.0), a["sources_before_m3"])
    @test a["sources_m3"][1, 2:end] ≈ 0.6 .* (a["t"][2:end] .- a["t_start"][2:end]) rtol = 1e-12
    @test _mass_ok(o)
end

@testset "I5 — files without /inputs" begin
    old = joinpath(DIR, "old.h5"); cp(O1, old)
    h5open(old, "r+") do f; delete_object(f, "inputs"); end
    d = FO.read_inputs(old)
    @test d["derived"] && occursin("before /inputs", d["note"]) && !haskey(d, "boundaries") && !haskey(d, "applied")
    s = d["sources"]; s1 = FO.read_inputs(O1)["sources"]
    @test s["kind"] == ["injection", "rain_point", "inflow"] && s["cell"] == s1["cell"][1:3]
    @test s["series"][1].q == [0.3] && s["series"][2].q ≈ s1["series"][2].q && isempty(s["series"][3].t)
    @test s["label"][3] == "river" && (s["lon"][3], s["lat"][3]) == (0.0016, 0.0010)
    @test d["rainfall"]["attrs"]["kind"] == "series" && isempty(d["rainfall"]["t"])
    @test FO.read_inputs_applied(old) === nothing && FO.inputs_mass_check(old) === nothing
    j = FO.inputs_json(old)
    @test j["available"] && j["derived"] && j["sources"]["cell"] == s["cell"] .- 1
    # uniform rain from the options
    o2 = joinpath(DIR, "open_old.h5"); cp(joinpath(DIR, "open.h5"), o2)
    h5open(o2, "r+") do f; delete_object(f, "inputs"); end
    r = FO.read_input_rainfall(o2)
    @test r["attrs"]["kind"] == "constant" && r["rate_m_s"] ≈ [200 / 3.6e6] && r["volume_rate_m3_s"][1] > 0
    # format 1: nothing
    f1 = joinpath(DIR, "v1.h5")
    h5open(f1, "w") do f
        g = create_group(f, "frames"); h = create_group(g, "000001"); h["t"] = 0.0; h["water_depth"] = [0.0]
    end
    @test FO.read_inputs(f1) === nothing && FO.inputs_json(f1)["available"] == false
end

@testset "I6 — /api/inputs" begin
    port = let s = HTTP.Sockets.listen(HTTP.Sockets.IPv4("127.0.0.1"), 0)
        p = Int(HTTP.Sockets.getsockname(s)[2]); close(s); p
    end
    vis, f = with_logger(NullLogger()) do
        web_replay_server(O1; port)
    end
    try
        r = HTTP.get("http://127.0.0.1:$port/api/inputs"; status_exception = false, retry = false)
        @test r.status == 200
        j = JSON3.read(String(r.body))
        ref = JSON3.read(JSON3.write(FO.inputs_json(O1)))
        @test j == ref
        @test j["available"] == true && j["attrs"]["layout_version"] == 1
        @test length(j["applied"]["sources_m3"]) == FO.n_frames(O1)                       # a row per frame
        @test length(j["applied"]["sources_m3"][1]) == length(j["sources"]["kind"])
        @test j["sources"]["width_m"][1] === nothing                                     # NaN → null
    finally
        VisualisationServer.stop(vis); close(f)
    end
end

# the state_id of a checkpoint's datasets as they are in the file (those with a
# CRC32c under /state, /output/stats and /output/inputs, as read_checkpoint reads them)
function _ckpt_state_id(f)
    entries = Tuple{String,String,Int,UInt32}[]
    for g in ("state", "output/stats", "output/inputs")
        haskey(f, g) || continue
        for k in keys(f[g])
            d = f[g][k]
            d isa HDF5.Dataset && haskey(attributes(d), "crc32c") || continue
            push!(entries, (lstrip(HDF5.name(d), '/'), string(eltype(d)), length(d),
                            UInt32(read(attributes(d)["crc32c"]))))
        end
    end
    a = attributes(f)
    return FO._state_id(entries, Float64(read(a["t"])), Int(read(a["step"])),
                        Float64(read(attributes(f["accounting"])["vol_applied"])),
                        Float64(read(attributes(f["state"])["vol_removed"])))
end

@testset "I7 — a checkpoint without the ledger (0.14.3–0.19.0)" begin
    old = joinpath(DIR, "old.ckpt.h5"); cp(CK, old; force = true)
    h5open(old, "r") do f
        @test haskey(f, "output/inputs") && _ckpt_state_id(f) == read(attributes(f)["state_id"])
    end
    h5open(old, "r+") do f; delete_object(f, "output/inputs"); end
    @test_throws FO.CheckpointError FO.read_checkpoint(old)          # an edited file is refused …
    h5open(old, "r+") do f                                           # … one written so is not
        sid = _ckpt_state_id(f)
        delete_attribute(f, "state_id"); attributes(f)["state_id"] = sid
    end
    snap = FO.read_checkpoint(old)
    @test snap.output !== nothing && snap.output.inputs === nothing
    info = FO.checkpoint_info(old)
    @test info["state_id"] != FO.checkpoint_info(CK)["state_id"] && info["t"] == FO.checkpoint_info(CK)["t"]
    t0 = info["t"]
    # a continuation: the run after t0 as from the full checkpoint; the rows from t0
    o = joinpath(DIR, "cont_old.h5")
    _run(["--restart", old, "--output", o])
    oc = joinpath(DIR, "cont.h5")                                     # (I3)
    @test FO.frame_times(o) == FO.frame_times(oc)
    @test all(v -> isequal(FO.read_var(o, v), FO.read_var(oc, v)), FO.frame_vars(oc))
    a, ac = FO.read_inputs_applied(o), FO.read_inputs_applied(oc)
    at = a["attrs"]
    @test at["rows_from"] == "t0" && at["t_before"] == t0 && a["t_start"][1] == t0
    @test at["other_before_m3"] == snap.vol_applied && at["rain_before_m3"] == 0.0 &&
          all(==(0.0), a["sources_before_m3"])
    @test at["boundary_out_before_m3"] == snap.vol_removed && all(==(0.0), a["other_m3"])
    @test isequal(a["rain_m3"][2:end], ac["rain_m3"][2:end]) && isequal(a["sources_m3"][:, 2:end], ac["sources_m3"][:, 2:end])
    @test a["domain_m3"] == ac["domain_m3"]
    @test _mass_ok(o)
    # a branch with other sources: also from t0, everything before it in other_before_m3
    b = joinpath(DIR, "branch_old.h5")
    _run(["--restart", old, "--restart-mode", "branch", "--injection-point", "0.0020,0.0020,0.6", "--output", b])
    ab = FO.read_inputs_applied(b)
    @test ab["attrs"]["rows_from"] == "t0" && ab["attrs"]["other_before_m3"] == snap.vol_applied
    @test all(==(0.0), ab["other_m3"]) && ab["t_start"][1] == t0
    @test FO.read_inputs(b)["sources"]["series"][1].q == [0.6]
    @test _mass_ok(b)
end
