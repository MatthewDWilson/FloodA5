# test/test_diamond_vertex_order.jl
# ---------------------------------
# wps13 (2026-12): the diamond vertices are numbered in the order the edge
# list first uses them (`DIAMOND_VERTEX_ORDER[] = :edges`), not by vertex key
# (`:sorted`, before). Only memory locality changes:
#
#   V1  the numbering is first use by the valid edges, then the unused
#       vertices sorted; `:sorted` is the old numbering
#   V2  steps of the standard solver (recommended scheme: diamond-wetdry face
#       gradient) are bit-identical under both numberings, in file and
#       spatial cell order, on an A5 and a Cartesian mesh — full passes and
#       the active-edge list mode (part-wet domain)
#   V3  the prepared-file record of either numbering reads back to the same
#       table (keys, indices, stencils)
#   V4  the same on the device code path (ka-cpu, Float64)
#
#   FLOODA5_NO_VIS=1 julia --project=. test/test_diamond_vertex_order.jl

ENV["FLOODMODEL_INCLUDE_ONLY"] = "1"
include(joinpath(@__DIR__, "..", "FloodModel.jl"))
ENV["FLOODMODEL_INCLUDE_ONLY"] = ""

using Test, Logging

_quiet(f) = with_logger(f, SimpleLogger(stderr, Logging.Warn))
const _AOI = """{"type":"Feature","properties":{},"geometry":{"type":"Polygon",
  "coordinates":[[[172.610,-43.515],[172.630,-43.515],[172.630,-43.500],[172.610,-43.500],[172.610,-43.515]]]}}"""
const MESHES = ["a5" => _quiet(() -> A5Grid.mesh_for_aoi(_AOI, 16)),
                "cart" => _quiet(() -> generate_cartesian_mesh(_AOI, 60.0))]

_mesh_in(m, order) = deepcopy(order === :file ? m : permute_mesh(m, spatial_cell_order(m)))

# a sloping bed, wet over `wet` of the domain (x < wet), closed sides
function _state(m, order, vorder; wet = 1.0)
    mesh = _mesh_in(m, order)
    x = [c.center_lon for c in mesh.cells]; x = (x .- minimum(x)) ./ (maximum(x) - minimum(x))
    mesh.static_vars["elevation"] = 0.5 .* (1 .- x)
    old = DIAMOND_VERTEX_ORDER[]
    DIAMOND_VERTEX_ORDER[] = vorder
    s = try
        _quiet(() -> initialise_flow_model(mesh, StandardFlow(); manning_n = 0.03,
                                           scheme_options(:recommended, :standard)...))
    finally
        DIAMOND_VERTEX_ORDER[] = old
    end
    fill!(s.ghost_cell_bc, Closed)
    s.volume .= [xi < wet ? max((xi < 0.3 ? 2.0 : 1.0) + 0.5 * (1 - xi) - s.elevation[i], 0.0) : 0.0
                 for (i, xi) in enumerate(x)] .* s.cell_area
    s.water_depth .= s.volume ./ s.cell_area
    return s
end

@testset "V1 — vertex numbering ($name, $order)" for (name, m) in MESHES, order in (:file, :spatial)
    a = _state(m, order, :edges); b = _state(m, order, :sorted)
    T = a.diamond_table; S = b.diamond_table
    @test length(T.vertices) == length(S.vertices) > 0
    # :edges — first use by the valid edges, then the rest
    nxt = 1; ok = true
    for e in eachindex(T.valid)
        T.valid[e] || continue
        for v in (T.va_idx[e], T.vb_idx[e])
            v > nxt && (ok = false)
            v == nxt && (nxt += 1)
        end
    end
    @test ok
    # :sorted — the vertex keys in order
    ks = sort!(collect(keys(S.vertex_table)))
    @test all(S.vertices[v] === S.vertex_table[ks[v]] for v in eachindex(ks))
    # the same vertex behind each edge's index, the same stencils
    @test all(!T.valid[e] || (T.vertices[T.va_idx[e]] === T.vertex_table[T.va_key[e]] &&
                              T.vertices[T.vb_idx[e]] === T.vertex_table[T.vb_key[e]]) for e in eachindex(T.valid))
    @test T.va_key == S.va_key && T.vb_key == S.vb_key && T.valid == S.valid
    @test all(T.vcell[T.vptr[v]:T.vptr[v + 1] - 1] == T.vertices[v].cell_indices for v in eachindex(T.vertices))
end

@testset "V2 — steps bit-identical under both numberings ($name, $order, wet $wet)" for (name, m) in MESHES,
                                                                                       order in (:file, :spatial),
                                                                                       wet in (1.0, 0.4)
    a = _state(m, order, :edges; wet); b = _state(m, order, :sorted; wet)
    for _ in 1:60, s in (a, b)
        _quiet(() -> step_standard!(s, _cfl_dt(s, StandardFlow(); courant = 0.5); velocity = true))
    end
    @test a.volume == b.volume
    @test a.edges.flux == b.edges.flux
    @test a.qvec_u == b.qvec_u && a.qvec_v == b.qvec_v
    @test a.vol_removed == b.vol_removed
end

@testset "V3 — prepared-file record round trip ($vorder)" for vorder in (:edges, :sorted)
    T = _state(MESHES[1][2], :spatial, vorder).diamond_table
    r = Dict{String,Any}(replace(k, "diamond_table/" => "") => v for (k, v) in _diamond_record(T))
    R = _diamond_from_record(r)
    @test R.va_idx == T.va_idx && R.vb_idx == T.vb_idx && R.va_key == T.va_key && R.vb_key == T.vb_key
    @test R.vptr == T.vptr && R.vcell == T.vcell && R.vw == T.vw && R.vnan == T.vnan
    @test all(R.vertex_table[k].cell_indices == T.vertex_table[k].cell_indices for k in keys(T.vertex_table))
    @test isequal([r.cond_number for r in R.vertices], [r.cond_number for r in T.vertices])
end

@testset "V4 — device code path (ka-cpu) bit-identical under both numberings ($name)" for (name, m) in MESHES
    be = KADevice(KernelAbstractions.CPU())
    out = map((:edges, :sorted)) do vorder
        s = _state(m, :spatial, vorder; wet = 0.4)
        dt = _cfl_dt(s, StandardFlow(); courant = 0.5)
        dev = _quiet(() -> DeviceRun(s, StandardFlow(), be, AbstractSource[]))
        for _ in 1:40; _device_step!(dev, dt, 0.5); end
        synchronize!(be); _device_sync!(dev, s)
        (copy(s.volume), copy(s.edges.flux))
    end
    @test out[1][1] == out[2][1] && out[1][2] == out[2][2]
end
