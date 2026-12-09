# test/diag_crs_seam.jl — what GDAL/PROJ's per-point choice of the datum
# shift did to meshes from a raster whose CRS has a split area of use, and
# what one operation per CRS (0.13.0, mesh/CRSOps.jl) changes.
#
#   FLOODA5_NO_VIS=1 julia --project=. -t 8 test/diag_crs_seam.jl cartesian OLD.parquet NEW.parquet DEM.tif
#   FLOODA5_NO_VIS=1 julia --project=. -t 8 test/diag_crs_seam.jl resample MESH.parquet DEM.tif [mean|centroid]
#
# cartesian — two raster-aligned Cartesian meshes of DEM.tif (OLD built per
#   point, NEW pinned): cell areas from the lon/lat polygons (the seam:
#   stretched cells), positions (the shift), the cells' centres taken back
#   to the raster per point and pinned (does the round trip still land on
#   the pixel the cell came from?), and the elevations.
# resample — a mesh in lon/lat (DGGS, A5, …) whose elevations were sampled
#   from DEM.tif: its elevations again, per point (should reproduce the
#   file's) and pinned, and how many cells and by how much they differ.

ENV["FLOODMODEL_INCLUDE_ONLY"] = "1"
include(joinpath(@__DIR__, "..", "FloodModel.jl"))
ENV["FLOODMODEL_INCLUDE_ONLY"] = ""
using Printf, Statistics, Logging

_quiet(f) = with_logger(f, SimpleLogger(stderr, Logging.Warn))
q(v, p) = isempty(v) ? NaN : quantile(v, p)
function summary(name, d)
    a = abs.(filter(isfinite, d))
    @printf("  %-34s n=%9d  >1e-6: %9d  mean|d| %.4f  p50 %.4f  p95 %.4f  p99 %.4f  max %.4f\n",
            name, length(a), count(>(1e-6), a), isempty(a) ? NaN : mean(a), q(a, 0.5), q(a, 0.95), q(a, 0.99),
            isempty(a) ? NaN : maximum(a))
end

function cartesian(old_p, new_p, dem)
    old = _quiet(() -> load_mesh_geoparquet(old_p)); new = _quiet(() -> load_mesh_geoparquet(new_p))
    r = A5Grid._load_dem_raster(dem); gt = r.gt
    println("OLD $(length(old.cells)) cells, NEW $(length(new.cells)) cells; DEM $(r.nx) × $(r.ny), pixel $(gt[2])")
    for (lbl, m) in (("OLD", old), ("NEW", new))
        a = [A5Grid._polygon_area_m2(c.boundary[1:end-1]) for c in m.cells]
        rows = [Int(parse(UInt64, c.id; base = 16) >> 32) for c in m.cells]
        nom = abs(gt[2] * gt[6])
        big = findall(x -> x > 1.5 * nom, a)
        @printf("%s: cell area %.2f–%.2f m² (pixel %.0f m²); %d cells > 1.5× the pixel", lbl, minimum(a), maximum(a), nom, length(big))
        isempty(big) || @printf(" in cell rows %s from the south (mean %.0f m²)", string(sort(unique(rows[big]))), mean(a[big]))
        println()
    end
    # positions: the same cells (ids) in both
    idx = Dict(c.id => i for (i, c) in enumerate(new.cells))
    d = Float64[]; dlat = Float64[]
    for c in old.cells
        j = get(idx, c.id, 0); j == 0 && continue
        n = new.cells[j]
        push!(d, hypot((c.center_lon - n.center_lon) * 111320 * cosd(n.center_lat), (c.center_lat - n.center_lat) * 110574))
        push!(dlat, n.center_lat)
    end
    moved = d .> 0.01
    @printf("Centres moved > 1 cm: %d of %d (max %.1f m; those south of lat %.4f, all north of it unmoved: %s)\n",
            count(moved), length(d), maximum(d), maximum(dlat[moved]; init = -Inf), all(.!moved .| (dlat .< 49.4405)))
    # round trips of the cell centres, per point and pinned, back to pixel centres
    for (lbl, m, mode) in (("OLD per point", old, "per-point"), ("OLD pinned", old, "pinned"), ("NEW pinned", new, "pinned"))
        A5Grid.set_crs_op_mode!(mode); A5Grid.reset_crs_ops!()
        xs, ys = _quiet(() -> from_wgs84!([c.center_lon for c in m.cells], [c.center_lat for c in m.cells], r.proj))
        cf = [(x - gt[1]) / gt[2] - 0.5 for x in xs]; rf = [(y - gt[4]) / gt[6] - 0.5 for y in ys]
        err = max.(abs.(cf .- round.(cf)), abs.(rf .- round.(rf)))
        rows = [Int(parse(UInt64, c.id; base = 16) >> 32) for c in m.cells]
        cols = [Int(parse(UInt64, c.id; base = 16) & 0xffffffff) for c in m.cells]
        wrong = count(i -> round(Int, cf[i]) != cols[i] || round(Int, rf[i]) != r.ny - 1 - rows[i], eachindex(cf))
        @printf("Round trip %-14s: worst %.2e pixel from a pixel centre; %d cells land on another pixel than their own\n",
                lbl, maximum(err), wrong)
    end
    A5Grid.set_crs_op_mode!("")
    e1 = old.static_vars["elevation"]; e2 = new.static_vars["elevation"]
    same = all(c -> (j = get(idx, c[2].id, 0); j > 0 && isequal(e1[c[1]], e2[j])), enumerate(old.cells))
    println("Elevations (the raster's own pixels) identical cell for cell: $same")
end

function resample(mesh_p, dem, method)
    m = _quiet(() -> load_mesh_geoparquet(mesh_p))
    stored = copy(m.static_vars["elevation"])
    lats = [c.center_lat for c in m.cells]
    println("$(length(m.cells)) cells, lat $(round(minimum(lats); digits = 4))–$(round(maximum(lats); digits = 4)); " *
            "$(count(<(49.44), lats)) centres south of 49.44°N; method $method")
    z = Dict{String,Vector{Float64}}()
    for mode in ("per-point", "pinned")
        A5Grid.set_crs_op_mode!(mode); A5Grid.reset_crs_ops!()
        delete!(m.static_vars, "elevation")
        t = @elapsed (method == "mean" ? sample_dem_mean!(m, FileDEM(dem)) : sample_dem_centroid!(m, FileDEM(dem)))
        z[mode] = copy(m.static_vars["elevation"])
        @printf("  %s sampling: %.0f s\n", mode, t)
    end
    A5Grid.set_crs_op_mode!("")
    summary("per point − stored (reproduces?)", z["per-point"] .- stored)
    d = z["pinned"] .- stored
    summary("pinned − stored", d)
    s = lats .< 49.44
    summary("  of which south of 49.44°N", d[s])
    summary("  of which north of 49.44°N", d[.!s])
    @printf("  cells changing by > 0.1 m: %d, > 1 m: %d, > 5 m: %d; NaN ↔ value: %d\n",
            count(x -> isfinite(x) && abs(x) > 0.1, d), count(x -> isfinite(x) && abs(x) > 1, d),
            count(x -> isfinite(x) && abs(x) > 5, d), count(i -> isfinite(z["pinned"][i]) != isfinite(stored[i]), eachindex(d)))
end

if length(ARGS) >= 1 && ARGS[1] == "cartesian"
    cartesian(ARGS[2], ARGS[3], ARGS[4])
elseif length(ARGS) >= 1 && ARGS[1] == "resample"
    resample(ARGS[2], ARGS[3], get(ARGS, 4, "mean"))
else
    println("usage: see the top of test/diag_crs_seam.jl")
end
