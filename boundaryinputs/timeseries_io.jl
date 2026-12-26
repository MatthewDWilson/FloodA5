# boundaryinputs/timeseries_io.jl
# --------------------------------
# Time-series file I/O for the inputs that vary in time: inflow hydrographs
# (--inflow-point, .bci QVAR entries) and uniform rain (--rainfall-series,
# boundaryinputs/rainfall.jl), and the LISFLOOD-FP .bci file.
#
# Supported formats
# -----------------
#   LisfloodBDYReader  — LISFLOOD-FP .bdy file (one or more named series,
#                        "value time" rows, time unit per series)
#   TwoColumnCSVReader — plain two-column CSV (time s, value); auto-detects a
#                        header row; a .bdy path is handed to the BDY reader
#   auto_timeseries_reader(path) chooses by extension.
#
# Reader abstraction
# ------------------
# All readers implement:
#   read_timeseries(reader) → Dict{String, Tuple{Vector{Float64}, Vector{Float64}}}
# where the Dict maps series name → (t_seconds, values): the .bdy series'
# own names; a CSV's single series is keyed by the filename stem.
#
# check_hydrograph(t, Q, name) refuses a series that cannot be an inflow
# (0.27.0: times out of order, negative or non-finite values).
#
# BCI file parsing
# ----------------
# parse_bci_file(path; bdy_path = nothing) → (Vector{BCIEntry}, series)
# Parses a LISFLOOD-FP .bci file (point P, edge N/E/S/W and F entries) and
# reads the companion .bdy file (same stem, for QVAR entries) when present.
# Coordinates are returned as in the file; the caller converts them.

abstract type AbstractTimeSeriesReader end

# ---------------------------------------------------------------------------
# Validation of a series used as an inflow hydrograph
# ---------------------------------------------------------------------------

"""
    check_hydrograph(t_s, Q, name; path = "", unit = "m³/s") → nothing

Refuse (`ArgumentError`) a series that cannot be an inflow hydrograph
(`InflowPoint`: `--inflow-point`, a `.bci` QVAR entry): no knots or unequal
lengths, a time or a discharge that is not finite, a time before the one
above it (equal times are a step, and are allowed), or a negative discharge.
Called when the series is bound to its source, at set-up — for the series a
run uses, whichever file they came from. `unit`: of `Q`, for the message
(m²/s for a `.bci` edge entry).

Neither was checked before, and the run went on: with times out of order
`_interp_hydrograph`'s search is undefined; a negative discharge was left out
by `apply_source!` (which adds only Q > 0) but `cumulative_volume` clipped the
knots before interpolating, so on a segment that changed sign the mass
balance's input and the water added differed. Series that pass are used
exactly as before.
"""
function check_hydrograph(t_s::AbstractVector{<:Real}, Q::AbstractVector{<:Real}, name::AbstractString;
                          path::AbstractString = "", unit::AbstractString = "m³/s")
    what = "inflow series '$name'" * (isempty(path) ? "" : " ($path)")
    length(t_s) == length(Q) ||
        throw(ArgumentError("$what: $(length(t_s)) times and $(length(Q)) discharges"))
    isempty(t_s) && throw(ArgumentError("$what: no rows"))
    for k in eachindex(t_s)
        isfinite(t_s[k]) || throw(ArgumentError("$what: row $k has the time $(t_s[k])"))
        isfinite(Q[k])   || throw(ArgumentError("$what: row $k (t = $(t_s[k]) s) has the discharge $(Q[k])"))
        Q[k] >= 0 ||
            throw(ArgumentError("$what: row $k (t = $(t_s[k]) s) has the negative discharge $(Q[k]) $unit; " *
                                "a hydrograph's discharges must be ≥ 0"))
        k > firstindex(t_s) && t_s[k] < t_s[k-1] &&
            throw(ArgumentError("$what: the times are not in order — row $k is at $(t_s[k]) s, " *
                                "after row $(k - 1) at $(t_s[k-1]) s"))
    end
    return nothing
end

# ---------------------------------------------------------------------------
# .bdy file reader
# ---------------------------------------------------------------------------

"""
    LisfloodBDYReader

Reader for LISFLOOD-FP .bdy boundary data files.

File format (one or more named series per file), per the LISFLOOD-FP manual
§3.2.5:

    File header (a free-text first line, skipped)
    SERIES_NAME
    N   seconds           # number of rows and the time unit, on one line:
                          #   seconds | minutes (mins) | hours | days
    0.0    0.0            # Value1  Time1
    5.2    3600           # Value2  Time2
    ...
    NEXT_SERIES_NAME
    ...

Each data row is "Value  Time" (NOT "Time  Value") — Value is the boundary
quantity (discharge in m³/s for QVAR; water surface elevation in m for HVAR)
and Time is the simulation time in the unit declared on the series' header
line. This column order matches the official LISFLOOD-FP specification
exactly and must not be changed without re-confirming against the manual.

Comments (lines beginning # or !) and blank lines are ignored.
Multiple series in a single file are all parsed and returned.
"""
struct LisfloodBDYReader <: AbstractTimeSeriesReader
    path :: String
end

function read_timeseries(r::LisfloodBDYReader
        )::Dict{String, Tuple{Vector{Float64}, Vector{Float64}}}

    isfile(r.path) || error("BDY file not found: $(r.path)")

    result = Dict{String, Tuple{Vector{Float64}, Vector{Float64}}}()

    # Split on whitespace (handles both spaces and tabs).
    # Filter blank and comment lines.
    lines = filter(l -> !isempty(strip(l)) &&
                        !startswith(strip(l), '#') &&
                        !startswith(strip(l), '!'),
                   readlines(r.path))

    valid_units = Set([
        "second", "seconds",
        "minute", "minutes", "mins",
        "hour",   "hours",
        "day",    "days"
    ])

    unit_mult = Dict(
        "second"  => 1.0,  "seconds" => 1.0,
        "minute"  => 60.0, "minutes" => 60.0, "mins" => 60.0,
        "hour"    => 3600.0, "hours" => 3600.0,
        "day"     => 86400.0, "days" => 86400.0,
    )

    # Is this line purely a time-unit keyword?
    _is_unit_line(l::String) = lowercase(strip(l)) in valid_units

    # Is this line a plain integer (step count)?
    _is_int_line(l::String) = tryparse(Int, strip(l)) !== nothing

    # Is this line a two-column data row (both numeric)?
    _is_data_row(l::String) = begin
        p = split(strip(l))
        length(p) >= 2 &&
            tryparse(Float64, p[1]) !== nothing &&
            tryparse(Float64, p[2]) !== nothing
    end

    # Skip a file-level header line: a line that is not a data row,
    # not a unit keyword, and not an integer (i.e. plaintext descriptor).
    i = 1
    if i <= length(lines)
        l = strip(lines[i])
        if !_is_data_row(lines[i]) && !_is_unit_line(lines[i]) && !_is_int_line(lines[i])
            # This looks like a text descriptor — skip it if it contains no digits
            # at the start (i.e. it's not a series name that happens to start with text).
            # We always skip the first non-numeric, non-unit line as a file header.
            @info "BDY parse: file header: '$l'"
            i += 1
        end
    end

    while i <= length(lines)

        # ── Series name ───────────────────────────────────────────────────
        # The series name is a plain text label — not a data row, not an int,
        # not a unit keyword.
        name = strip(lines[i])
        i += 1

        if i > length(lines)
            @warn "BDY parse: unexpected end-of-file after series name '$name'."
            break
        end

        # ── Step count and time unit — on the same line, whitespace-delimited ─
        # Format: "241   hours"  or  "241\thours"
        step_parts = split(strip(lines[i]))
        if length(step_parts) < 2
            @warn "BDY parse: expected '<n_steps> <unit>' after series name '$name', " *
                  "got '$(strip(lines[i]))'. Skipping series."
            i += 1
            continue
        end

        n_steps = tryparse(Int, step_parts[1])
        if n_steps === nothing
            @warn "BDY parse: invalid step count '$(step_parts[1])' for series '$name'. " *
                  "Skipping series."
            i += 1
            continue
        end

        unit_str = lowercase(step_parts[2])
        if !(unit_str in valid_units)
            @warn "BDY parse: unrecognised time unit '$unit_str' for series '$name'. " *
                  "Defaulting to seconds."
        end
        t_mult = get(unit_mult, unit_str, 1.0)
        i += 1

        if i > length(lines)
            @warn "BDY parse: unexpected end-of-file before data for series '$name'."
            break
        end

        # ── Data rows ─────────────────────────────────────────────────────
        t_vec  = Vector{Float64}(undef, n_steps)
        Q_vec  = Vector{Float64}(undef, n_steps)
        n_read = 0

        while n_read < n_steps && i <= length(lines)
            parts = split(strip(lines[i]))

            if length(parts) >= 2
                # .bdy data rows are "discharge  time" (Value  Time), per the
                # official LISFLOOD-FP manual §3.2.5:
                #     Line 4: Value1 Time1
                #     Line 5: Value2 Time2
                # where Value is the boundary quantity (discharge in m³/s for
                # QVAR) and Time is the simulation time in the declared unit.
                # NOTE: the worked example previously in this file's docstring
                # (implying time-first) was incorrect and has been fixed —
                # this column order (Value, Time) matches the LISFLOOD-FP
                # manual and is what the original implementation used.
                q_val = tryparse(Float64, parts[1])
                t_val = tryparse(Float64, parts[2])

                if t_val !== nothing && q_val !== nothing
                    n_read += 1
                    t_vec[n_read] = t_val * t_mult
                    Q_vec[n_read] = q_val
                    length(parts) > 2 &&
                        @debug "BDY parse: extra columns ignored in series '$name' row $n_read."
                else
                    # Non-numeric line — likely start of next series name; stop.
                    break
                end
            else
                # Single-column or empty — likely next series name; stop.
                break
            end
            i += 1
        end

        # ── Handle truncated series ────────────────────────────────────────
        if n_read < n_steps
            @warn "BDY parse: series '$name' expected $n_steps rows, got $n_read. Truncating."
            resize!(t_vec, n_read)
            resize!(Q_vec, n_read)
        end

        n_read == 0 && continue

        # ── Times in order? ───────────────────────────────────────────────
        # A warning here, for every series in the file (a .bdy can hold
        # series the run does not use, and water levels, which may be
        # negative); the series a run uses as an inflow is refused when it
        # is bound to its source (check_hydrograph).
        for k in 2:n_read
            if !isfinite(t_vec[k])
                @warn "BDY parse: series '$name' contains non-finite time at step $k " *
                      "(refused if used as an inflow)."
                break
            end
            if t_vec[k] < t_vec[k-1]
                @warn "BDY parse: series '$name' non-monotonic time at step $k " *
                      "(t=$(t_vec[k]) < t=$(t_vec[k-1])); refused if used as an inflow."
                break
            end
        end

        # ── Duplicate name protection ─────────────────────────────────────
        haskey(result, name) &&
            @warn "BDY parse: duplicate series name '$name'. Overwriting previous series."

        result[name] = (t_vec, Q_vec)
    end

    isempty(result) && error("BDY file '$(r.path)' contained no valid series.")
    return result
end


# ---------------------------------------------------------------------------
# Two-column CSV reader
# ---------------------------------------------------------------------------

"""
    TwoColumnCSVReader

Reader for plain two-column CSV files (t_s, Q_m3s).

Auto-detects a header row (skipped if the first data item is non-numeric).
Returns a single series keyed by the filename stem.
Also handles single-series LISFLOOD-FP .bdy files transparently — the series
name from the .bdy is used as the key.
"""
struct TwoColumnCSVReader <: AbstractTimeSeriesReader
    path  :: String
    t_col :: Int   # column index for time (default 1)
    Q_col :: Int   # column index for discharge (default 2)
end
TwoColumnCSVReader(path::String) = TwoColumnCSVReader(path, 1, 2)

function read_timeseries(r::TwoColumnCSVReader
        )::Dict{String, Tuple{Vector{Float64}, Vector{Float64}}}
    isfile(r.path) || error("File not found: $(r.path)")

    # Delegate .bdy files to the BDY reader; take first (or only) series
    if lowercase(last(splitext(r.path))) == ".bdy"
        all = read_timeseries(LisfloodBDYReader(r.path))
        isempty(all) && error("No series in BDY file: $(r.path)")
        if length(all) > 1
            @warn "CSV reader applied to multi-series .bdy file '$(r.path)': " *
                  "using first series '$(first(keys(all)))'. " *
                  "Use LisfloodBDYReader to access all series."
        end
        key = first(keys(all))
        return Dict(key => all[key])
    end

    label = splitext(basename(r.path))[1]
    lines = filter(l -> !isempty(strip(l)) &&
                        !startswith(strip(l), '#') &&
                        !startswith(strip(l), '!'),
                   readlines(r.path))

    isempty(lines) && error("File is empty: $(r.path)")

    t_vec = Float64[]
    Q_vec = Float64[]

    for (li, line) in enumerate(lines)
        parts = split(strip(line), r"[,\s]+")
        length(parts) < max(r.t_col, r.Q_col) && continue
        t_val = tryparse(Float64, parts[r.t_col])
        Q_val = tryparse(Float64, parts[r.Q_col])
        if t_val === nothing || Q_val === nothing
            li == 1 && continue   # skip header row silently
            @warn "CSV parse: skipping non-numeric row $li in '$(r.path)': $line"
            continue
        end
        push!(t_vec, t_val)
        push!(Q_vec, Q_val)
    end

    isempty(t_vec) && error("No numeric data rows in '$(r.path)'.")

    return Dict(label => (t_vec, Q_vec))
end

# ---------------------------------------------------------------------------
# Auto-detect reader
# ---------------------------------------------------------------------------

"""
    auto_timeseries_reader(path) → AbstractTimeSeriesReader

Return the appropriate reader for `path` based on file extension:
  .bdy  → LisfloodBDYReader
  other → TwoColumnCSVReader (handles .csv, .txt, .dat, etc.)
"""
function auto_timeseries_reader(path::String)::AbstractTimeSeriesReader
    ext = lowercase(last(splitext(path)))
    ext == ".bdy" ? LisfloodBDYReader(path) : TwoColumnCSVReader(path)
end

# ---------------------------------------------------------------------------
# BCI file parser
# ---------------------------------------------------------------------------
# BCIEntry is defined in boundary_conditions.jl (included before this file)
# so that boundary_conditions.jl can use it without a forward dependency.

"""
    parse_bci_file(path; bdy_path=nothing) → (Vector{BCIEntry}, Dict series)

Parse a LISFLOOD-FP .bci file and return:
  1. A vector of BCIEntry structs (one per valid non-comment line)
  2. A Dict of time series loaded from the companion .bdy file (for QVAR entries)

`bdy_path` overrides the automatic .bdy search (replaces .bci extension with .bdy
in the same directory).  Pass `nothing` to use automatic search.

Coordinate system: coordinates are returned as-is from the file.  The caller
is responsible for CRS conversion (see `_convert_bci_coords` in FloodModel.jl).

N, E, S and W (edge) entries hold the range along their side: x1–x2 for N/S,
y1–y2 for E/W (the file's columns 2–3; `bci_edge_range`); the boundary sides
they select: `apply_bci_edge_entries!`. F entries are returned but not
supported (the caller logs them).
"""
function parse_bci_file(path     :: String;
                         bdy_path :: Union{String,Nothing} = nothing
                         )::Tuple{Vector{BCIEntry},
                                  Dict{String,Tuple{Vector{Float64},Vector{Float64}}}}
    isfile(path) || error("BCI file not found: $path")

    # Locate companion .bdy file — only required if QVAR entries are present.
    # Defer the error to the QVAR-handling block below so QFIX-only .bci files
    # work without a companion .bdy.
    auto_bdy = replace(path, r"\.[bB][cC][iI]$" => ".bdy")
    if !isfile(auto_bdy)
        auto_bdy = replace(path, r"\.[bB][cC][iI]$" => ".BDY")
    end
    bdy_file = bdy_path !== nothing ? bdy_path :
               isfile(auto_bdy)     ? auto_bdy : nothing

    entries = BCIEntry[]
    for (lineno, raw) in enumerate(readlines(path))
        line = strip(raw)
        isempty(line)           && continue
        startswith(line, '#')   && continue
        startswith(line, '!')   && continue
        startswith(line, "//")  && continue

        parts = split(line)
        length(parts) < 4 && begin
            @warn "BCI line $lineno: expected ≥4 columns, got $(length(parts)). Skipping."
            continue
        end

        btype_str = uppercase(strip(parts[1]))
        length(btype_str) != 1 && begin
            @warn "BCI line $lineno: boundary type must be a single character, " *
                  "got '$btype_str'. Skipping."
            continue
        end
        btype = btype_str[1]
        btype ∉ ('N','E','S','W','P','F') && begin
            @warn "BCI line $lineno: unknown boundary type '$btype'. Skipping."
            continue
        end

        x1 = tryparse(Float64, parts[2])
        y1 = tryparse(Float64, parts[3])
        (x1 === nothing || y1 === nothing) && begin
            @warn "BCI line $lineno: non-numeric coordinates '$(parts[2])' '$(parts[3])'. Skipping."
            continue
        end

        bc_code  = length(parts) >= 4 ? uppercase(strip(parts[4])) : "FREE"
        bc_value = length(parts) >= 5 ? strip(parts[5]) : ""

        # P (and F): the point x1=lon/easting, y1=lat/northing, x2=x1, y2=y1.
        # N/S: columns 2–3 are the range's start and end in x; E/W: in y
        # (BCIEntry's docstring; bci_edge_range)
        e = btype in ('N', 'S') ? BCIEntry(btype, x1, NaN, y1, NaN, bc_code, bc_value) :
            btype in ('E', 'W') ? BCIEntry(btype, NaN, x1, NaN, y1, bc_code, bc_value) :
                                  BCIEntry(btype, x1, y1, x1, y1, bc_code, bc_value)
        push!(entries, e)
    end

    isempty(entries) && @warn "BCI file '$path' contained no valid entries."

    # Load .bdy for QVAR entries
    series_dict = Dict{String, Tuple{Vector{Float64},Vector{Float64}}}()
    qvar_names  = Set{String}(e.bc_value for e in entries if e.bc_code == "QVAR" && !isempty(e.bc_value))

    if !isempty(qvar_names)
        bdy_file === nothing && error(
            "BCI file references QVAR series $(collect(qvar_names)) but no " *
            "companion .bdy file was found alongside '$path'. " *
            "Pass bdy_path= explicitly or place the .bdy file in the same directory.")
        all_series = read_timeseries(LisfloodBDYReader(bdy_file))
        for name in qvar_names
            haskey(all_series, name) || @warn "BCI references series '$name' not found in '$bdy_file'."
        end
        merge!(series_dict, all_series)
    end

    return entries, series_dict
end
