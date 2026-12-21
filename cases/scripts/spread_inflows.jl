# cases/scripts/spread_inflows.jl — spread a LISFLOOD-FP .bci file's point
# inflows (P QVAR/QFIX) over the cells of a fine raster-aligned grid that
# overlap one pixel of a coarser grid, each in proportion to its overlap.
#
#   julia --project=. cases/scripts/spread_inflows.jl IN.bci OUT.bci CELL X0 Y0 [AREA]
#
# IN.bci is in projected coordinates (metres; the run gives `--bc-epsg`), with
# its .bdy beside it (same stem). The fine grid has cells of CELL m with edges
# at X0 + i·CELL, Y0 + j·CELL; the coarse pixel of AREA m (default 5) holding
# the point has edges at X0 + i·AREA, Y0 + j·AREA. Each P entry becomes one P
# entry at the centre of every fine cell that overlaps that pixel, with its
# discharge times overlap / AREA²: the inflow enters the same area as on the
# AREA m grid, whatever CELL is (a point inflow in one 1 m cell carries the
# Eden's 1273 m³/s through 4 m of faces — docs/TEST_CASES.md §3a). Other
# lines are copied. Writes OUT.bci and OUT.bdy (series `<name>_<k>`).
#
# Used by cases/registry/carlisle_1m.jl.

function read_bdy(path)
    lines = readlines(path)
    series = Dict{String,Tuple{String,Vector{Tuple{Float64,Float64}}}}()   # name → (units line, [(Q, t)])
    order = String[]
    i = 2                                     # line 1 is a comment
    while i <= length(lines)
        name = strip(lines[i]); i += 1
        isempty(name) && continue
        head = split(strip(lines[i])); i += 1
        n = parse(Int, head[1])
        rows = Tuple{Float64,Float64}[]
        for _ in 1:n
            p = split(strip(lines[i])); i += 1
            push!(rows, (parse(Float64, p[1]), parse(Float64, p[2])))
        end
        series[name] = (strip(join(head[2:end], " ")), rows); push!(order, name)
    end
    return strip(lines[1]), series, order
end

"The fine cells overlapping the AREA m pixel that holds (x, y): (centre x, centre y, weight)."
function spread_cells(x, y, cell, x0, y0, area)
    px = x0 + area * floor((x - x0) / area); py = y0 + area * floor((y - y0) / area)
    out = Tuple{Float64,Float64,Float64}[]
    for i in floor(Int, (px - x0) / cell):ceil(Int, (px + area - x0) / cell) - 1,
        j in floor(Int, (py - y0) / cell):ceil(Int, (py + area - y0) / cell) - 1
        cx0 = x0 + i * cell; cy0 = y0 + j * cell
        ov = max(0.0, min(cx0 + cell, px + area) - max(cx0, px)) * max(0.0, min(cy0 + cell, py + area) - max(cy0, py))
        ov > 0 && push!(out, (cx0 + cell / 2, cy0 + cell / 2, ov / area^2))
    end
    @assert isapprox(sum(last, out), 1.0; atol = 1e-12)
    return out
end

function main(args)
    length(args) in (5, 6) || error("usage: spread_inflows.jl IN.bci OUT.bci CELL X0 Y0 [AREA]")
    inp, out = args[1], args[2]
    cell, x0, y0 = parse.(Float64, args[3:5]); area = length(args) == 6 ? parse(Float64, args[6]) : 5.0
    bdy_in = splitext(inp)[1] * ".bdy"
    title, series, _ = isfile(bdy_in) ? read_bdy(bdy_in) : ("", Dict(), String[])
    bci = String[]; newseries = Tuple{String,String,Vector{Tuple{Float64,Float64}}}[]
    for line in readlines(inp)
        p = split(strip(line))
        if length(p) >= 5 && uppercase(p[1]) == "P" && uppercase(p[4]) in ("QVAR", "QFIX")
            x, y = parse(Float64, p[2]), parse(Float64, p[3])
            cells = spread_cells(x, y, cell, x0, y0, area)
            for (k, (cx, cy, w)) in enumerate(cells)
                if uppercase(p[4]) == "QVAR"
                    units, rows = series[p[5]]
                    nm = "$(p[5])_$k"
                    push!(newseries, (nm, units, [(q * w, t) for (q, t) in rows]))
                    push!(bci, "P\t$(cx)\t$(cy)\tQVAR\t$nm")
                else
                    push!(bci, "P\t$(cx)\t$(cy)\tQFIX\t$(parse(Float64, p[5]) * w)")
                end
            end
            println("$(p[5]): ($x, $y) → $(length(cells)) cells of $(cell) m, weights $(join(unique(round.(last.(cells); digits = 4)), ", "))")
        else
            push!(bci, line)
        end
    end
    mkpath(dirname(abspath(out)))
    tmp = out * ".tmp"
    open(io -> foreach(l -> println(io, l), bci), tmp, "w"); mv(tmp, out; force = true)
    if !isempty(newseries)
        bdy = splitext(out)[1] * ".bdy"; tmp = bdy * ".tmp"
        open(tmp, "w") do io
            println(io, isempty(title) ? "spread_inflows.jl" : title)
            for (nm, units, rows) in newseries
                println(io, nm); println(io, length(rows), "\t", units)
                for (q, t) in rows
                    println(io, repr(q), "\t", repr(t))
                end
            end
        end
        mv(tmp, bdy; force = true)
    end
    println("wrote $out ($(count(l -> startswith(l, "P"), bci)) point entries)")
end

main(ARGS)
