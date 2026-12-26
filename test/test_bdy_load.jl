#!/usr/bin/env julia
# test/test_bdy_load.jl
# ---------------------
# The LISFLOOD-FP .bdy reader (boundaryinputs/timeseries_io.jl,
# `LisfloodBDYReader`): the tracked Carlisle file, and small fixtures for the
# format's rules (a file header line, "N unit" after each series name, rows
# "value time", comments, time units, truncated series, times out of order).
#
#   julia --project=. test/test_bdy_load.jl              # the tests (CI)
#   julia --project=. test/test_bdy_load.jl FILE.bdy     # also print FILE's series
#
# (Until the 0.29 audit this file only printed a summary and asserted nothing.)

ENV["FLOODMODEL_INCLUDE_ONLY"] = "1"
include(joinpath(@__DIR__, "..", "FloodModel.jl"))
ENV["FLOODMODEL_INCLUDE_ONLY"] = ""

using Test

function print_bdy_summary(path::String)
    println("\nLoading: $path\n" * "="^60)
    series = read_timeseries(LisfloodBDYReader(path))
    println("\nParsed $(length(series)) series:\n")
    for (name, (t_s, Q)) in sort(collect(series))
        n = length(t_s)
        n == 0 && (println("  Series: '$name' (empty)\n"); continue)
        println("  Series: '$name'")
        println("    Steps : $n")
        println("    Time  : $(round(t_s[1] / 3600, digits = 3)) – $(round(t_s[end] / 3600, digits = 3)) hours " *
                "($(round(t_s[1], digits = 1)) – $(round(t_s[end], digits = 1)) s)")
        println("    Q     : $(round(minimum(Q), sigdigits = 4)) – $(round(maximum(Q), sigdigits = 4)) m³/s\n")
    end
    return series
end

# a .bdy fixture in a temporary file
function _bdy(text::AbstractString)
    p = tempname() * ".bdy"
    write(p, text)
    return p
end

const CARLISLE_BDY = joinpath(@__DIR__, "carlisle", "carlisle.bdy")

@testset "B1 — the Carlisle .bdy (test/carlisle/carlisle.bdy)" begin
    s = read_timeseries(LisfloodBDYReader(CARLISLE_BDY))
    @test Set(keys(s)) == Set(["main", "cummersdale", "harraby"])
    # 241 rows each, every half hour from 0 to 120 h (exact in Float64)
    for (name, (t, Q)) in s
        @test length(t) == length(Q) == 241
        @test t == collect(0:240) .* 1800.0
        @test all(isfinite, Q) && all(>=(0.0), Q)
        @test check_hydrograph(t, Q, name) === nothing
    end
    t, Q = s["main"]
    @test Q[1] == 100.843 && Q[end] == 7.983
    @test maximum(Q) == 1272.994 && t[argmax(Q)] == 55.5 * 3600
    t, Q = s["cummersdale"]
    @test Q[1] == 53.272 && maximum(Q) == 248.748 && t[argmax(Q)] == 38.5 * 3600
    t, Q = s["harraby"]
    @test Q[1] == 15.3612 && maximum(Q) == 82.5706 && t[argmax(Q)] == 44.0 * 3600
    # the same series through the reader chosen by extension
    @test auto_timeseries_reader(CARLISLE_BDY) isa LisfloodBDYReader
    @test read_timeseries(auto_timeseries_reader(CARLISLE_BDY)) == s
end

@testset "B2 — format: header, comments, units, value-then-time rows" begin
    p = _bdy("""
        # a comment line
        Fixture: two series
        upstream
        3 minutes
        0.0 0
        5.5 30
        2.0 60
        ! another comment

        lateral
        2\tseconds
        1.25\t0\textra column
        1.5 10
        """)
    s = read_timeseries(LisfloodBDYReader(p))
    @test Set(keys(s)) == Set(["upstream", "lateral"])
    @test s["upstream"] == ([0.0, 1800.0, 3600.0], [0.0, 5.5, 2.0])
    @test s["lateral"] == ([0.0, 10.0], [1.25, 1.5])
    # hours and days
    p2 = _bdy("hdr\nh\n2 hours\n1 0\n2 1.5\nd\n2 days\n3 0\n4 0.5\n")
    s2 = read_timeseries(LisfloodBDYReader(p2))
    @test s2["h"] == ([0.0, 5400.0], [1.0, 2.0])
    @test s2["d"] == ([0.0, 43200.0], [3.0, 4.0])
    # a single-series .bdy through the CSV reader keeps the series' own name
    p3 = _bdy("hdr\nonly\n2 seconds\n7 0\n8 5\n")
    @test read_timeseries(TwoColumnCSVReader(p3)) == Dict("only" => ([0.0, 5.0], [7.0, 8.0]))
    rm.((p, p2, p3))
end

@testset "B3 — a series shorter than its count is truncated, with a warning" begin
    p = _bdy("hdr\na\n4 hours\n1 0\n2 1\nb\n1 hours\n3 0\n")
    s = @test_logs (:warn, r"series 'a' expected 4 rows, got 2") match_mode = :any read_timeseries(LisfloodBDYReader(p))
    @test s["a"] == ([0.0, 3600.0], [1.0, 2.0])
    @test s["b"] == ([0.0], [3.0])
    rm(p)
end

@testset "B4 — times out of order: kept with a warning, refused as an inflow" begin
    p = _bdy("hdr\ns\n3 seconds\n1 0\n2 20\n3 10\n")
    s = @test_logs (:warn, r"non-monotonic time at step 3") match_mode = :any read_timeseries(LisfloodBDYReader(p))
    t, Q = s["s"]
    @test t == [0.0, 20.0, 10.0]
    @test_throws ArgumentError check_hydrograph(t, Q, "s")
    rm(p)
end

@testset "B5 — an unknown time unit is read as seconds, with a warning" begin
    p = _bdy("hdr\ns\n2 fortnights\n1 0\n2 1\n")
    s = @test_logs (:warn, r"unrecognised time unit 'fortnights'") match_mode = :any read_timeseries(LisfloodBDYReader(p))
    @test s["s"] == ([0.0, 1.0], [1.0, 2.0])
    rm(p)
end

@testset "B6 — no series, or no file, is an error" begin
    p = _bdy("only a header line\n")
    @test_throws ErrorException read_timeseries(LisfloodBDYReader(p))
    rm(p)
    @test_throws ErrorException read_timeseries(LisfloodBDYReader(tempname() * ".bdy"))
end

isempty(ARGS) || print_bdy_summary(ARGS[1])

println("\n.bdy reader tests complete.")
