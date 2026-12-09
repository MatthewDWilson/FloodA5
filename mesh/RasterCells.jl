# mesh/RasterCells.jl — conservative raster → cell mapping (included in module A5Grid)
#
# For a raster of an intensive per-pixel quantity v_p (water depth, rainfall
# intensity, …) and a mesh of any family (cell polygons in lon/lat), the
# weights w_ip = |cell_i ∩ pixel_p| (m², in the raster's CRS) give
#
#     I_i   = Σ_p v_p · w_ip            (the cell's integral: m³ for a depth)
#     avg_i = I_i / |cell_i|            (its area-weighted average)
#
# so that Σ_i avg_i·|cell_i| = Σ_i I_i = Σ_p v_p·|pixel_p ∩ mesh| exactly (to
# round-off): what the raster holds over the mesh is what the cells get,
# whatever the mesh. The weights are computed once (`raster_cell_weights`)
# and applied to any number of layers on the same pixel grid
# (`cell_integrals`, `cell_averages`), a sparse product per layer.
#
# Method: exact polygon ∩ pixel clipping in the raster's own CRS. The cell
# polygons' vertices are transformed to the raster's CRS (one operation per
# CRS, mesh/CRSOps.jl) and taken as straight-sided polygons there — cells sharing a side share its two
# transformed vertices, so the transformed polygons tile the same region as
# the mesh, without gaps or overlaps, and the pixels' covered areas sum to
# the mesh's area. In pixel coordinates (the inverse geotransform: pixels are
# unit squares, rotated rasters included), each polygon is clipped to each
# pixel row (Sutherland–Hodgman against the row's two lines; correct for
# non-convex polygons too), and the clipped polygon's area per pixel column
# is the exact line integral −∮ (v − r) du of its sides over that column
# (the column's own sides are vertical and add nothing). The result is the
# exact area of every polygon ∩ pixel, up to round-off (pieces below 1e-12 of
# a pixel are dropped). Pixel areas: |det(geotransform)| × (linear unit)² in a
# projected CRS; in a geographic CRS (north-up rasters only) the spherical
# area of the pixel's row, R²·Δλ·|sin φ₁ − sin φ₂| (R = 6 371 km), shared
# between its pieces in proportion to their area in degrees (exact on the
# sphere up to the variation of cos φ within one pixel).
#
# Memory: CSR arrays — one (pixel index, area) pair per non-empty cell ∩
# pixel (Int32 + Float64 when the raster has < 2³¹ pixels), roughly
# (√(cell area / pixel area) + 1)² entries per cell. Cells are processed in
# chunks and, within a chunk, by threads on contiguous blocks of cells, each
# transforming its own vertices (a GDAL transformation per task) and writing
# only its own buffers; the blocks are joined in cell order, so the weights
# are the same for any number of threads.

"""
    RasterCellWeights

Sparse weights from a raster's pixels to a mesh's cells
(`raster_cell_weights`). Cell `i`'s entries are `ptr[i]:ptr[i+1]-1`: pixel
`pix[k]` (linear, 1-based, into a band stored `nx × ny` as ArchGDAL reads it
— pixel (column c, row r), 0-based, is `c + 1 + r·nx`) covers `w[k]` m² of
the cell. `cell_area[i]` is the cell polygon's area in the raster's CRS
(m²), `outside_area[i]` the part of it outside the raster's extent, so
`cell_area[i] = Σ w[ptr[i]:ptr[i+1]-1] + outside_area[i]` (to round-off).
`row_area[r+1]` is the area (m²) of a whole pixel of row `r` (constant in a
projected CRS). `gt`, `nx`, `ny`, `proj` describe the pixel grid.
"""
struct RasterCellWeights{I<:Integer}
    nx           :: Int
    ny           :: Int
    gt           :: Vector{Float64}
    proj         :: String
    geographic   :: Bool
    row_area     :: Vector{Float64}
    ptr          :: Vector{Int}
    pix          :: Vector{I}
    w            :: Vector{Float64}
    cell_area    :: Vector{Float64}
    outside_area :: Vector{Float64}
end

Base.show(io::IO, W::RasterCellWeights) =
    print(io, "RasterCellWeights($(length(W.ptr) - 1) cells, $(W.nx)×$(W.ny) pixels, ",
              "$(length(W.w)) entries)")

"""
    raster_grid(path; epsg = nothing) → (; gt, nx, ny, proj, nodata)

The pixel grid of a raster file (anything GDAL opens: GeoTIFF, ESRI ASCII
grid, …) without reading its values. `epsg` gives the raster's CRS; it is
required when the file has none (an ESRI ASCII grid without a `.prj`), and
overrides the file's own (with a warning) otherwise. A raster without a CRS
and no `epsg` is refused.
"""
function raster_grid(path::AbstractString; epsg::Union{Integer,Nothing} = nothing)
    isfile(path) || error("raster not found: $path")
    g = ArchGDAL.read(path) do ds
        raw_nd = ArchGDAL.getnodatavalue(ArchGDAL.getband(ds, 1))
        (gt = ArchGDAL.getgeotransform(ds), nx = Int(ArchGDAL.width(ds)), ny = Int(ArchGDAL.height(ds)),
         proj = ArchGDAL.getproj(ds), nodata = raw_nd === nothing ? NaN : Float64(raw_nd))
    end
    return merge(g, (proj = _raster_proj(path, g.proj, epsg),))
end

"""
    load_raster(path; epsg = nothing) → (; band, gt, nx, ny, nodata_val, proj)

`raster_grid` with the band-1 values (`band`, `nx × ny` Float64; nodata as
stored, `nodata_val` NaN if none) — the DEM loader's layout, with the CRS
rule of `raster_grid`.
"""
function load_raster(path::AbstractString; epsg::Union{Integer,Nothing} = nothing)
    isfile(path) || error("raster not found: $path")
    r = _load_dem_raster(String(path))
    return merge(r, (proj = _raster_proj(path, r.proj, epsg),))
end

function _raster_proj(path, proj::AbstractString, epsg)
    if epsg !== nothing
        given = ArchGDAL.toWKT(ArchGDAL.importEPSG(Int(epsg)))
        if !isempty(proj)
            same = ArchGDAL.GDAL.osrissame(_crs_gis(String(proj)), _crs_gis(given)) != 0
            same || @warn "$(basename(path)) has its own CRS; using EPSG:$epsg as given"
        end
        return given
    end
    isempty(proj) &&
        error("$(basename(path)) has no coordinate reference system (e.g. an ESRI ASCII grid " *
              "without a .prj file): give its EPSG code")
    return String(proj)
end

# metres per CRS linear unit (projected CRS)
function _linear_unit_m(crs)
    u = ArchGDAL.GDAL.osrgetlinearunits(crs, C_NULL)
    return (isfinite(u) && u > 0) ? Float64(u) : 1.0
end

"""
    raster_cell_weights(mesh, path; epsg = nothing, chunk = 262_144) → RasterCellWeights
    raster_cell_weights(mesh, gt, nx, ny, proj; chunk = 262_144) → RasterCellWeights

The exact areas |cell_i ∩ pixel_p| (m², in the raster's CRS) of every cell
of `mesh` (polygons in lon/lat, any family) with every pixel of the raster
(`path`, or its geotransform, size and CRS as WKT): see the comment at the
top of mesh/RasterCells.jl for the method. Apply to a layer with
`cell_integrals` / `cell_averages`. Cells are processed `chunk` at a time.
"""
raster_cell_weights(mesh::A5Mesh, path::AbstractString; epsg::Union{Integer,Nothing} = nothing,
                    chunk::Integer = 262_144) =
    (g = raster_grid(path; epsg); raster_cell_weights(mesh, g.gt, g.nx, g.ny, g.proj; chunk))

function raster_cell_weights(mesh::A5Mesh, gt::AbstractVector{<:Real}, nx::Integer, ny::Integer,
                             proj::AbstractString; chunk::Integer = 262_144)
    isempty(proj) && error("raster_cell_weights: the raster has no CRS")
    gt = Float64.(collect(gt)); nx = Int(nx); ny = Int(ny)
    crs = _crs_gis(String(proj))
    geographic = ArchGDAL.GDAL.osrisgeographic(crs) != 0
    det = gt[2] * gt[6] - gt[3] * gt[5]
    det != 0 || error("raster_cell_weights: degenerate geotransform $gt")
    rowA = if geographic
        (gt[3] == 0 && gt[5] == 0) ||
            error("raster_cell_weights: rotated rasters in a geographic CRS are not supported")
        k = _EARTH_R^2 * abs(deg2rad(gt[2]))
        r -> k * abs(sind(gt[4] + r * gt[6]) - sind(gt[4] + (r + 1) * gt[6]))
    else
        a = abs(det) * _linear_unit_m(crs)^2
        r -> a
    end
    row_area = [rowA(r) for r in 0:(ny - 1)]
    I = nx * ny <= typemax(Int32) ? Int32 : Int64

    n = length(mesh.cells)
    ptr = Vector{Int}(undef, n + 1); ptr[1] = 1
    pix = I[]; w = Float64[]
    cell_area = zeros(n); outside = zeros(n)
    nt = Threads.nthreads()
    proj = String(proj)
    # the CRS's one operation, chosen for the whole mesh before the tasks
    # transform their blocks (0.13.0; mesh/CRSOps.jl)
    pin_crs_op!(proj, mesh)
    record_crs_ops!(mesh, proj)
    for lo in 1:chunk:n
        hi = min(n, lo + chunk - 1)
        # contiguous blocks of cells, one task each (own vertex transform and
        # buffers); joined in order
        nb = min(nt, hi - lo + 1)
        bounds = [lo + div((hi - lo + 1) * (b - 1), nb) for b in 1:(nb + 1)]
        bounds[end] = hi + 1
        tasks = map(1:nb) do b
            Threads.@spawn _weights_block(mesh, bounds[b], bounds[b + 1] - 1, proj, gt, nx, ny,
                                          rowA, I, cell_area, outside)
        end
        for t in tasks
            (bp, bw, cnt, c1) = fetch(t)
            for (j, c) in enumerate(cnt)
                i = c1 + j - 1
                ptr[i + 1] = ptr[i] + c
            end
            append!(pix, bp); append!(w, bw)
        end
    end
    return RasterCellWeights{I}(nx, ny, gt, String(proj), geographic, row_area, ptr, pix, w,
                                cell_area, outside)
end

mutable struct _ClipScratch
    au :: Vector{Float64}; av :: Vector{Float64}     # after the first half-plane
    qu :: Vector{Float64}; qv :: Vector{Float64}     # the strip polygon
    col :: Vector{Float64}                           # area per column of the strip
end
_ClipScratch() = _ClipScratch(Float64[], Float64[], Float64[], Float64[], Float64[])

# Cells c1:c2: their vertices (closing vertex dropped) to the raster's CRS
# (GDAL; a transformation of this task's own) and pixel coordinates, then
# the clipping. Writes cell_area/outside at its own cells only.
function _weights_block(mesh, c1, c2, proj::String, gt, nx, ny, rowA, ::Type{I}, cell_area, outside) where {I}
    bp = I[]; bw = Float64[]; cnt = zeros(Int, max(0, c2 - c1 + 1))
    voff = Vector{Int}(undef, length(cnt) + 1); voff[1] = 0
    for i in c1:c2
        b = mesh.cells[i].boundary; nv = length(b)
        (nv >= 2 && b[nv][1] == b[1][1] && b[nv][2] == b[1][2]) && (nv -= 1)
        voff[i - c1 + 2] = voff[i - c1 + 1] + nv
    end
    lons = Vector{Float64}(undef, voff[end]); lats = similar(lons)
    for i in c1:c2
        b = mesh.cells[i].boundary; o = voff[i - c1 + 1]
        for k in 1:(voff[i - c1 + 2] - o)
            lons[o + k] = Float64(b[k][1]); lats[o + k] = Float64(b[k][2])
        end
    end
    us, vs = _reproject_to_dem(lons, lats, proj)
    @inbounds for k in eachindex(us)
        us[k], vs[k] = _affine_to_pixel(us[k], vs[k], gt)
    end
    sc = _ClipScratch()
    for i in c1:c2
        a = voff[i - c1 + 1] + 1; b = voff[i - c1 + 2]
        k0 = length(bw)
        tot, out = _cell_pixel_areas!(bp, bw, view(us, a:b), view(vs, a:b), nx, ny, rowA, sc)
        cnt[i - c1 + 1] = length(bw) - k0
        cell_area[i] = tot; outside[i] = out
    end
    return bp, bw, cnt, c1
end

# Sutherland–Hodgman: the part of polygon (iu, iv) with v ≥ c (ge) or v ≤ c.
function _clip_v!(ou, ov, iu, iv, c::Float64, ge::Bool)
    empty!(ou); empty!(ov)
    n = length(iu)
    n == 0 && return
    @inbounds for k in 1:n
        k0 = k == 1 ? n : k - 1
        pu = iu[k0]; pv = iv[k0]; qu = iu[k]; qv = iv[k]
        pin = ge ? pv >= c : pv <= c
        qin = ge ? qv >= c : qv <= c
        if pin != qin                                  # crosses the line
            t = (c - pv) / (qv - pv)
            push!(ou, pu + t * (qu - pu)); push!(ov, c)
        end
        qin && (push!(ou, qu); push!(ov, qv))
    end
    return
end

const _MIN_PIECE = 1e-12          # pieces below this fraction of a pixel are dropped (round-off)

# One cell: push (pixel, area m²) for its pixels; return (area, area outside the raster).
function _cell_pixel_areas!(bp::Vector{I}, bw, us, vs, nx, ny, rowA, sc) where {I}
    nv = length(us)
    nv >= 3 || return (0.0, 0.0)
    S = 0.0
    @inbounds for k in 1:nv
        k2 = k == nv ? 1 : k + 1
        S += us[k] * vs[k2] - us[k2] * vs[k]
    end
    (isfinite(S) && S != 0.0) || return (0.0, 0.0)
    σ = S > 0 ? 1.0 : -1.0                             # the orientation, in pixel coordinates
    umin, umax = extrema(us); vmin, vmax = extrema(vs)
    c0 = floor(Int, umin); c1 = max(c0, ceil(Int, umax) - 1)
    r0 = floor(Int, vmin); r1 = max(r0, ceil(Int, vmax) - 1)
    ncol = c1 - c0 + 1
    col = sc.col; resize!(col, ncol)
    total = 0.0; out = 0.0
    for r in r0:r1
        rf = Float64(r)
        _clip_v!(sc.au, sc.av, us, vs, rf, true)
        _clip_v!(sc.qu, sc.qv, sc.au, sc.av, rf + 1.0, false)
        qu = sc.qu; qv = sc.qv; nq = length(qu)
        nq >= 3 || continue
        fill!(col, 0.0)
        @inbounds for k in 1:nq
            k2 = k == nq ? 1 : k + 1
            ua = qu[k]; va = qv[k]; ub = qu[k2]; vb = qv[k2]
            ua == ub && continue                       # vertical: no contribution
            (va == rf && vb == rf) && continue         # on the row's lower line: v − r = 0
            s = ub > ua ? 1.0 : -1.0
            lo, hi = ua < ub ? (ua, ub) : (ub, ua)
            slope = (vb - va) / (ub - ua)
            ca = max(c0, floor(Int, lo)); cb = min(c1, ceil(Int, hi) - 1)
            for c in ca:cb
                x0 = max(lo, Float64(c)); x1 = min(hi, Float64(c + 1))
                x1 > x0 || continue
                y0 = va + (x0 - ua) * slope; y1 = va + (x1 - ua) * slope
                col[c - c0 + 1] -= s * (x1 - x0) * (0.5 * (y0 + y1) - rf)
            end
        end
        A = rowA(r)
        inrow = 0 <= r < ny
        @inbounds for j in 1:ncol
            a = σ * col[j]
            a > _MIN_PIECE || continue
            am = a * A
            total += am
            c = c0 + j - 1
            if inrow && 0 <= c < nx
                push!(bp, I(c + 1 + r * nx)); push!(bw, am)
            else
                out += am
            end
        end
    end
    return total, out
end

_is_valid(x, nodata) = isfinite(x) && !(isfinite(nodata) && x == nodata)

"""
    cell_integrals(W, band; nodata = NaN) → Vector{Float64}

Σ_p v_p·|cell_i ∩ pixel_p| for every cell: the cell's integral of the
per-pixel quantity `band` (`nx × ny` as ArchGDAL reads it, or any array with
the same linear pixel order, e.g. a view of one layer of a stack), in
(unit of v)·m² — a depth in m gives m³. Pixels equal to `nodata` or not
finite count as 0. Σ_i of the result is Σ_p v_p·|pixel_p ∩ mesh|.
"""
function cell_integrals(W::RasterCellWeights, band::AbstractArray; nodata::Real = NaN)
    length(band) == W.nx * W.ny ||
        throw(DimensionMismatch("band has $(length(band)) values, the weights' raster $(W.nx)×$(W.ny)"))
    nd = Float64(nodata)
    n = length(W.ptr) - 1
    out = zeros(n)
    ptr = W.ptr; pix = W.pix; w = W.w
    Threads.@threads for i in 1:n
        s = 0.0
        @inbounds for k in ptr[i]:(ptr[i + 1] - 1)
            v = Float64(band[pix[k]])
            _is_valid(v, nd) && (s += v * w[k])
        end
        out[i] = s
    end
    return out
end

"""
    cell_averages(W, band; nodata = NaN) → Vector{Float64}

The area-weighted average of `band` over each cell: `cell_integrals(W,
band) ./ W.cell_area` (nodata and the parts of the cell outside the raster
count as 0; 0 for a cell of zero area). Σ_i avg_i·W.cell_area[i] is
Σ_p v_p·|pixel_p ∩ mesh|.
"""
function cell_averages(W::RasterCellWeights, band::AbstractArray; nodata::Real = NaN)
    I = cell_integrals(W, band; nodata)
    return [W.cell_area[i] > 0 ? I[i] / W.cell_area[i] : 0.0 for i in eachindex(I)]
end

"""
    raster_integral(W, band; nodata = NaN) → Float64

Σ_p v_p·|pixel_p| over the whole raster (nodata and non-finite pixels as 0):
what the raster holds, inside the mesh or not.
"""
function raster_integral(W::RasterCellWeights, band::AbstractArray; nodata::Real = NaN)
    length(band) == W.nx * W.ny || throw(DimensionMismatch("band does not match the weights' raster"))
    nd = Float64(nodata); s = 0.0
    for r in 0:(W.ny - 1)
        sr = 0.0
        @inbounds for c in 0:(W.nx - 1)
            v = Float64(band[c + 1 + r * W.nx])
            _is_valid(v, nd) && (sr += v)
        end
        s += sr * W.row_area[r + 1]
    end
    return s
end

"""
    pixel_coverage(W) → Matrix{Float64}   (nx × ny)

Σ_i |cell_i ∩ pixel_p| (m²) per pixel: the pixel's area where the mesh covers
it whole, less at the mesh's edge, 0 outside it.
"""
function pixel_coverage(W::RasterCellWeights)
    c = zeros(W.nx, W.ny)
    @inbounds for k in eachindex(W.w)
        c[W.pix[k]] += W.w[k]
    end
    return c
end

"""
    cell_harmonic_means(W, band; nodata = NaN) → Vector{Float64}

The area-weighted harmonic mean of `band` over each cell,
`a_i / Σ_p (|cell_i ∩ pixel_p| / v_p)` with `a_i = Σ_p |cell_i ∩ pixel_p|`,
both sums over the cell's valid pixels only: pixels equal to `nodata`, not
finite or ≤ 0 drop out of the sum and of the area, so a partly covered cell
averages over its covered part. NaN for a cell with no valid pixel. A cell
whose valid pixels all hold the same value gets exactly that value. Used
for Manning's n (Wilson & Atkinson 2007, eq. 5: `friction_cells`).
"""
function cell_harmonic_means(W::RasterCellWeights, band::AbstractArray; nodata::Real = NaN)
    length(band) == W.nx * W.ny ||
        throw(DimensionMismatch("band has $(length(band)) values, the weights' raster $(W.nx)×$(W.ny)"))
    nd = Float64(nodata)
    n = length(W.ptr) - 1
    out = fill(NaN, n)
    ptr = W.ptr; pix = W.pix; w = W.w
    Threads.@threads for i in 1:n
        a = 0.0; s = 0.0; v1 = NaN; same = true
        @inbounds for k in ptr[i]:(ptr[i + 1] - 1)
            v = Float64(band[pix[k]])
            (_is_valid(v, nd) && v > 0) || continue
            a += w[k]; s += w[k] / v
            isnan(v1) ? (v1 = v) : (same &= v == v1)
        end
        a > 0 && (out[i] = same ? v1 : a / s)
    end
    return out
end

"""
    friction_cells(mesh, path; sampling = :harmonic, epsg = nothing) → Vector{Float64}

Manning's n per cell of `mesh` from a raster of n (GeoTIFF, ESRI ASCII grid,
… — anything GDAL opens); NaN where the raster gives no value (the caller
falls back to the global n). `sampling`:

- `:harmonic` — Wilson & Atkinson (2007), eq. 5: the area-weighted harmonic
  mean over the pixels the cell covers, n_i = A_i / Σ_p (|cell_i ∩ pixel_p| / n_p),
  with the exact overlap areas of `raster_cell_weights`
  (`cell_harmonic_means`: nodata, NaN and n ≤ 0 pixels drop out of the sum
  and the area). The harmonic mean is the n that passes the same uniform
  flow as the pixels side by side (each strip's discharge ∝ 1/n).
  Wilson, M.D., Atkinson, P.M. (2007), Hydrological Processes 21,
  3576–3586, doi:10.1002/hyp.6584.
- `:centroid` — the raster interpolated at the cell centre (bilinear between
  pixel centres; `sample_dem_centroid!`), the rule before 0.12.0.

`epsg` gives the raster's CRS (required by `:harmonic` when the file has
none; `:centroid` then takes the coordinates as lon/lat, as before).
"""
function friction_cells(mesh::A5Mesh, path::AbstractString; sampling::Symbol = :harmonic,
                        epsg::Union{Integer,Nothing} = nothing)
    sampling in (:harmonic, :centroid) ||
        throw(ArgumentError("friction sampling must be :harmonic or :centroid (got :$sampling)"))
    isfile(path) || error("friction raster not found: $path")
    n = length(mesh.cells)
    t0 = time()
    if sampling === :centroid
        r = _load_dem_raster(String(path))
        proj = epsg === nothing ? String(r.proj) : _raster_proj(path, r.proj, epsg)
        lons = [c.center_lon for c in mesh.cells]
        lats = [c.center_lat for c in mesh.cells]
        pin_crs_op!(proj, mesh); record_crs_ops!(mesh, proj)
        xs, ys = _reproject_to_dem(lons, lats, proj)
        vals = Vector{Float64}(undef, n)
        for i in 1:n
            col_f, row_f = _affine_to_pixel(xs[i], ys[i], r.gt)
            vals[i] = _bilinear(r.band, col_f, row_f, r.nx, r.ny, r.nodata_val)
        end
    else
        r = _load_dem_raster(String(path))
        isempty(r.proj) && epsg === nothing &&
            error("$(basename(path)) has no coordinate reference system (e.g. an ESRI ASCII grid " *
                  "without a .prj file): give its EPSG code (--friction-epsg)")
        proj = _raster_proj(path, r.proj, epsg)
        W = raster_cell_weights(mesh, r.gt, r.nx, r.ny, proj)
        vals = cell_harmonic_means(W, r.band; nodata = r.nodata_val)
    end
    nv = count(v -> isfinite(v) && v > 0, vals)
    @info "Friction ($(sampling)): $(basename(path)) → $nv / $n cells with a value " *
          "in $(round(time() - t0, digits = 2)) s"
    return vals
end
