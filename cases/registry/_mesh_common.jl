# cases/registry/_mesh_common.jl — mesh-family preparation shared by the
# registry (mesh_families.jl, ea_test4.jl). Registry files are included in
# name order; this one comes before the cases that use it.

const _MF_L = 22.2                       # target √(mean cell area), m
"mesh/mesh_families.py arguments of the planar families at cell size L (m)."
const _MF_PLANAR = Dict(
    "hex"         => L -> ["hex", "--dx", string(round(L / sqrt(3sqrt(3) / 2); digits = 6))],   # area L²
    "rotcart"     => L -> ["rotcart", "--dx", string(L), "--angle", "30"],
    "voronoi"     => L -> ["voronoi", "--dx", string(L), "--jitter", "0.3", "--lloyd", "5", "--seed", "1"],
    "voronoi_jit" => L -> ["voronoi", "--dx", string(L), "--jitter", "0.3", "--lloyd", "0", "--seed", "1"],
    # Delaunay triangles of the `voronoi` generators at spacing L√2 (area L²; N10)
    "tri_delaunay" => L -> ["tri-delaunay", "--dx", string(L), "--jitter", "0.3", "--lloyd", "5", "--seed", "1"])

"""
    _mf_mesh(fam, aoi; dem = nothing, flow = "standard", clip = false, tag = fam, L = 22.2) -> (preps, mesh)

Preparation steps that write family `fam`'s mesh at cell size `L` (√ mean area, m) over `aoi` to
`{case}/<tag>.parquet` (elevation from `dem` if given; SGS tables with
`flow = "sgs"`), and that path. Cartesian: `--meshgen-cartesian … --dx`; A5
and the DGGS: `--meshgen-dggs … --dggs FAM --dx`; the planar families:
mesh_families.py (`--clip`: cells meeting the AOI polygon), then
`--meshload … --dem` if there is a DEM (from `{case}/<raw_tag>_raw.parquet`,
which meshes of one family with different `tag`s share).
"""
function _mf_mesh(fam, aoi; dem = nothing, flow = "standard", clip = false, tag = fam, raw_tag = fam,
                  L = _MF_L)
    out = "{case}/$tag.parquet"
    demargs = dem === nothing ? String[] : ["--dem", dem]
    tail = vcat(demargs, ["--meshout", out, "--flow-model", flow, "--mesh-only"])
    if fam == "cart"
        return [Prep(tag, :floodmodel, vcat(["--meshgen-cartesian", aoi, "--dx", string(L)], tail);
                     outputs = [out])], out
    elseif haskey(_MF_PLANAR, fam)
        raw = dem === nothing ? out : "{case}/$(raw_tag)_raw.parquet"
        steps = [Prep("$(raw_tag)_raw", :python,
                      vcat(["{repo}/mesh/mesh_families.py"], _MF_PLANAR[fam](L), ["--aoi", aoi],
                           clip ? ["--clip"] : String[], ["--out", raw]); outputs = [raw])]
        dem === nothing ||
            push!(steps, Prep(tag, :floodmodel, vcat(["--meshload", raw], tail); outputs = [out]))
        return steps, out
    end
    return [Prep(tag, :floodmodel, vcat(["--meshgen-dggs", aoi, "--dggs", fam, "--dx", string(L)], tail);
                 outputs = [out])], out
end
