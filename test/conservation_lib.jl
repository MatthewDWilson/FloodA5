# test/conservation_lib.jl — lake at rest and closed-domain mass on any mesh,
# under any scheme (Paper 1 test T3; Table 5 of the paper).
#
#   lake_at_rest     a still water surface at η₀ = 2 m over an uneven bed with
#                    a dry island (4–13 cells of the family meshes) above it; after
#                    `steps` adaptive steps the level of the wet cells, every
#                    face discharge and the island's depth must be unchanged
#   closed_sloshing  the same bed and island in a closed domain with the
#                    water surface tilted by ±0.2 m across it; the stored
#                    volume must not change and no cell may go negative (the
#                    sloshing runs the limiters and the η filter, and its
#                    shoreline moves up and down the island)
#
# Both use the solver's own step (`step_standard!`, which includes the η
# filter) and Δt (`_cfl_dt`, the scheme's CFL mode), every boundary closed.
# `conservation_rows` runs both over meshes × schemes and gives one row each.
#
# Requires FloodModel.jl to be included already (FLOODMODEL_INCLUDE_ONLY).

using Statistics, Logging

"x, y (m) of the cell centres about the mesh's mean centre, and the domain's half-widths."
function _cons_xy(mesh::A5Mesh)
    R = A5Grid._EARTH_R
    lon = [c.center_lon for c in mesh.cells]; lat = [c.center_lat for c in mesh.cells]
    lon0, lat0 = mean(lon), mean(lat)
    x = deg2rad.(lon .- lon0) .* R .* cosd(lat0); y = deg2rad.(lat .- lat0) .* R
    return x, y, maximum(abs, x), maximum(abs, y)
end

"The test bed: smooth bumps (0.3–1.3 m) plus, with `island`, a cone to 3 m at the centre (dry within ~75 m)."
function conservation_bed(mesh::A5Mesh; island::Bool = true)
    x, y, ax, ay = _cons_xy(mesh)
    z = @. 0.8 + 0.3 * sin(2π * x / ax) * cos(2π * y / ay) + 0.2 * cos(3π * (x + y) / (ax + ay))
    if island
        r0 = 0.3 * min(ax, ay)
        @. z = max(z, 3.0 * (1 - hypot(x, y) / r0))
    end
    return z
end

function _cons_state(mesh::A5Mesh, z, scheme::Symbol)
    old = get(mesh.static_vars, "elevation", nothing)
    mesh.static_vars["elevation"] = z
    st = try
        initialise_flow_model(mesh, StandardFlow(); scheme_options(scheme, :standard)...)
    finally
        old === nothing ? delete!(mesh.static_vars, "elevation") : (mesh.static_vars["elevation"] = old)
    end
    for k in eachindex(st.ghost_cell_bc); st.ghost_cell_bc[k] = Closed; end
    return st
end

function _cons_fill!(st, η)
    for i in eachindex(st.volume)
        d = max(0.0, η[i] - st.elevation[i])
        st.water_depth[i] = d; st.volume[i] = d * st.cell_area[i]
    end
end

function _cons_run!(st, steps; courant = 0.7)
    t = 0.0
    for _ in 1:steps
        dt = _cfl_dt(st, StandardFlow(); courant = courant)
        step_standard!(st, dt); t += dt
    end
    return t
end

"""
    lake_at_rest(mesh; scheme = :recommended, steps = 200, η0 = 2.0) → NamedTuple

`max_dlevel` (m, the largest change of level over the wet cells),
`max_flux` (m²/s, the largest face discharge), `island_depth` (m, the largest
depth on cells whose bed is above η₀), `mass_rel` (relative change of the
stored volume), `n_wet`, `n_island`, `t` (s simulated).
"""
function lake_at_rest(mesh::A5Mesh; scheme::Symbol = :recommended, steps::Int = 200, η0::Float64 = 2.0,
                      courant::Float64 = 0.7)
    z = conservation_bed(mesh; island = true)
    st = _cons_state(mesh, z, scheme)
    _cons_fill!(st, fill(η0, length(z)))
    v0 = sum(st.volume)
    t = _cons_run!(st, steps; courant = courant)
    wet = st.elevation .< η0; isl = .!wet
    lvl = st.elevation .+ st.volume ./ st.cell_area
    return (max_dlevel = maximum(abs, lvl[wet] .- η0),
            max_flux = maximum(abs, st.edges.flux; init = 0.0),
            island_depth = maximum(st.volume[isl] ./ st.cell_area[isl]; init = 0.0),
            mass_rel = abs(sum(st.volume) - v0) / v0,
            n_wet = count(wet), n_island = count(isl), t = t)
end

"""
    closed_sloshing(mesh; scheme = :recommended, steps = 500, η0 = 2.0, tilt = 0.2) → NamedTuple

`mass_rel` (relative change of the stored volume after `steps` steps),
`min_volume` (m³, must be ≥ 0), `max_flux` (m²/s; the flow is real), `t` (s).
"""
function closed_sloshing(mesh::A5Mesh; scheme::Symbol = :recommended, steps::Int = 500,
                         η0::Float64 = 2.0, tilt::Float64 = 0.2, courant::Float64 = 0.7)
    z = conservation_bed(mesh; island = true)
    st = _cons_state(mesh, z, scheme)
    x, _, ax, _ = _cons_xy(mesh)
    _cons_fill!(st, η0 .+ tilt .* x ./ ax)
    v0 = sum(st.volume)
    t = _cons_run!(st, steps; courant = courant)
    return (mass_rel = abs(sum(st.volume) - v0) / v0, min_volume = minimum(st.volume),
            max_flux = maximum(abs, st.edges.flux; init = 0.0), t = t)
end

"""
    conservation_rows(meshes; schemes = (:legacy, :v02, :recommended), kw...) → Vector{NamedTuple}

One row per mesh × scheme: `family`, `scheme`, `n_cells`, the lake-at-rest
metrics (`lar_*`) and the sloshing ones (`slosh_*`). `meshes` is a collection
of `name => mesh` pairs.
"""
function conservation_rows(meshes; schemes = (:legacy, :v02, :recommended),
                           lar_steps::Int = 200, slosh_steps::Int = 500)
    rows = NamedTuple[]
    for (name, mesh) in meshes, s in schemes
        l = with_logger(() -> lake_at_rest(mesh; scheme = s, steps = lar_steps), SimpleLogger(stderr, Logging.Error))
        c = with_logger(() -> closed_sloshing(mesh; scheme = s, steps = slosh_steps), SimpleLogger(stderr, Logging.Error))
        push!(rows, (family = String(name), scheme = String(s), n_cells = length(mesh.cells), n_island = l.n_island,
                     lar_max_dlevel = l.max_dlevel, lar_max_flux = l.max_flux,
                     lar_island_depth = l.island_depth, lar_mass_rel = l.mass_rel,
                     slosh_mass_rel = c.mass_rel, slosh_min_volume = c.min_volume,
                     slosh_max_flux = c.max_flux))
    end
    return rows
end

"Write rows (NamedTuples with the same fields) as CSV."
function write_rows_csv(path, rows)
    open(path, "w") do io
        println(io, join(string.(keys(first(rows))), ","))
        for r in rows
            println(io, join((v isa AbstractString ? v : repr(v) for v in values(r)), ","))
        end
    end
    return path
end
