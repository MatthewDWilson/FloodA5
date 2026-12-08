# test/startup_snapshot.jl
# ------------------------
# Digests of initialised model states, for checking that a change to the
# start-up code (the builders in `initialise_flow_model`) leaves the state bit
# for bit as it was (0.10.0 start-up work; manual, not run by CI).
#
#   FLOODA5_NO_VIS=1 julia --project=. -t 4 test/startup_snapshot.jl ROOT OUT.tsv MESH...
#
# ROOT is the repository whose FloodModel.jl is included (e.g. a worktree of
# the base commit), so the same driver measures both versions; OUT.tsv gets
# one line per leaf (`mesh/config  path  digest`) and a `#time` line per
# state. Compare two files with
#
#   julia test/startup_snapshot.jl --compare A.tsv B.tsv
#
# MESH is `path.parquet` or `path.parquet:nan` (every 37th cell's elevation
# set to NaN). Configurations: the schemes' options (`scheme_options`), with
# run_flood_model's cell-order rule; SGS meshes (tables in the file) also run
# SGS. `ONLY=std_rec,swe` in the environment restricts the configurations.

include(joinpath(@__DIR__, "state_digest.jl"))

function _compare(a, b)
    rd(p) = [split(l, '\t') for l in eachline(p) if !startswith(l, "#")]
    A = rd(a); B = rd(b)
    ka = Dict((l[1], l[2]) => l[3] for l in A); kb = Dict((l[1], l[2]) => l[3] for l in B)
    states = sort(unique(first.(A)))
    nbad = 0
    for s in states
        keys_s = [(l[1], l[2]) for l in A if l[1] == s]
        bad = [k[2] for k in keys_s if get(kb, k, "") != ka[k]]
        missing_b = !any(l -> l[1] == s, B)
        if missing_b
            println("MISSING  $s"); nbad += 1
        elseif isempty(bad)
            println("SAME     $s  ($(length(keys_s)) leaves)")
        else
            println("DIFFERENT $s: ", join(bad, ", ")); nbad += 1
        end
    end
    println(nbad == 0 ? "ALL IDENTICAL ($(length(states)) states)" : "$nbad states differ or are missing")
    return nbad
end

if length(ARGS) >= 1 && ARGS[1] == "--compare"
    exit(_compare(ARGS[2], ARGS[3]) == 0 ? 0 : 1)
end

const ROOT = abspath(ARGS[1])
const OUT  = ARGS[2]
ENV["FLOODMODEL_INCLUDE_ONLY"] = "1"
include(joinpath(ROOT, "FloodModel.jl"))
ENV["FLOODMODEL_INCLUDE_ONLY"] = ""
using Logging, Printf

function _mesh(spec)
    path, mod = occursin(r":nan$", spec) ? (spec[1:end-4], :nan) : (spec, :none)
    mesh = load_mesh_geoparquet(path)
    n = length(mesh.cells)
    if !haskey(mesh.static_vars, "elevation")   # a gentle tilt with a pattern
        R = A5Grid._EARTH_R
        mesh.static_vars["elevation"] = [deg2rad(mesh.cells[i].center_lon) * R * 1e-3 +
                                         0.002 * sin(1.3 * i) for i in 1:n]
    end
    if mod === :nan
        e = mesh.static_vars["elevation"]
        for i in 1:37:n
            e[i] = NaN
        end
    end
    tag = splitext(basename(path))[1] * (mod === :nan ? "_nan" : "")
    return tag, mesh
end

function _configs(mesh)
    cfg = Tuple{String,Symbol,NamedTuple}[]
    for (name, sch) in (("std_legacy", :legacy), ("std_v02", :v02), ("std_rec", :recommended))
        push!(cfg, (name, :standard, scheme_options(sch, :standard)))
    end
    push!(cfg, ("swe", :swe, scheme_options(:recommended, :swe)))
    push!(cfg, ("swe_normal", :swe, merge(scheme_options(:recommended, :swe), (open_boundary = :normal,))))
    if haskey(mesh.array_vars, "sgs_elev_bins")
        push!(cfg, ("sgs_rec", :sgs, scheme_options(:recommended, :sgs)))
        push!(cfg, ("sgs_v02", :sgs, scheme_options(:v02, :sgs)))
    end
    only = get(ENV, "ONLY", "")
    isempty(only) || filter!(c -> c[1] in split(only, ','), cfg)
    return cfg
end

open(OUT, "w") do io
    for spec in ARGS[3:end]
        tag, mesh0 = _mesh(spec)
        for (name, flow, so) in _configs(mesh0)
            mesh = deepcopy(mesh0)
            order_free = so.q_centre_mode !== :legacy || so.q_centre_theta == 1.0
            if order_free && length(mesh) > 1
                mesh = permute_mesh(mesh, spatial_cell_order(mesh))
            end
            method = flow === :sgs ? SGSFlow() : flow === :swe ? SWEFlow() : StandardFlow()
            kw = so
            t = @elapsed state = with_logger(ConsoleLogger(stderr, Logging.Warn)) do
                initialise_flow_model(mesh, method; kw...)
            end
            d = state_digests(state)
            for (p, h) in d
                println(io, "$tag/$name\t$p\t$h")
            end
            println(io, "#time\t$tag/$name\t$t")
            flush(io)
            @printf(stderr, "%-28s %8.2f s  %d leaves\n", "$tag/$name", t, length(d))
        end
    end
end
