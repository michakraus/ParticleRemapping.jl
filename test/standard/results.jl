# The results of the standard benchmark on the pages of the manual: every number that the pages
# quote from the benchmark against the committed tables of its full run in
# `docs/src/assets/standard/` (`QUOTED`), every value before a remap against the case itself
# (`QUOTED_CASES`), the class tables of the failure map, of `T_b` and of the default points, the
# date and the versions of the run, the thresholds of `FAILURE_LIMITS`, the wording of the pages,
# and the fast subset of the benchmark run again against the committed summary.

using ParticleRemapping
using VlasovMethods
using Test

# The benchmark script, included into a module of its own: its `main` runs only as the program.
module BenchmarkScript
include(joinpath(@__DIR__, "..", "..", "scripts", "standard", "benchmark.jl"))
end
const B = BenchmarkScript

const DOCS = joinpath(@__DIR__, "..", "..", "docs", "src")
const ASSETS = joinpath(DOCS, "assets", "standard")
const PAGES = ("standard.md", "projection/experiments.md", "redistribution/experiments.md",
    "remapping/experiments.md", "sliced/experiments.md", "comparison.md")
const TEXT = Dict(p => read(joinpath(DOCS, p), String) for p in PAGES)

# The fields of a line of a CSV table: split at the commas outside quotes, with `""` in a quoted
# field for one quote.
function csv_fields(line)
    fields, field, quoted = String[], IOBuffer(), false
    chars = collect(line)
    i = 1
    while i <= length(chars)
        c = chars[i]
        if quoted && c == '"' && i < length(chars) && chars[i + 1] == '"'
            print(field, '"')
            i += 1
        elseif c == '"'
            quoted = !quoted
        elseif c == ',' && !quoted
            push!(fields, String(take!(field)))
        else
            print(field, c)
        end
        i += 1
    end
    push!(fields, String(take!(field)))
    fields
end

# A committed table: its first line and one `Dict` per line, keyed by the columns of its header.
function read_table(name)
    lines = readlines(joinpath(ASSETS, name))
    columns = Symbol.(csv_fields(lines[2]))
    (; head = lines[1], lines = [Dict(zip(columns, csv_fields(l))) for l in lines[3:end]])
end

const TABLE_NAMES = ("W16/summary.csv", "W144/summary.csv", "W576/summary.csv",
    "W900/summary.csv", "C/summary.csv", "E/summary.csv", "S/summary.csv", "P/summary.csv",
    "P/P.csv", "cost/summary.csv", "cost/W.csv", "W16/failure_map.csv",
    "W144/failure_map.csv", "W576/failure_map.csv", "W900/failure_map.csv", "W144/tb.csv")
const TABLES = Dict(name => read_table(name) for name in TABLE_NAMES)

# The lines of `table` whose columns hold the values of `selector`.
function select_lines(table, selector)
    filter(l -> all(l[k] == string(v) for (k, v) in pairs(selector)), TABLES[table].lines)
end

# The one line of `table` that `selector` picks, `nothing` when there is none.
function select_line(table, selector)
    ls = select_lines(table, selector)
    length(ls) <= 1 || error("$selector picks $(length(ls)) lines of $table")
    isempty(ls) ? nothing : ls[1]
end

# One unit of the last digit of the number `quoted`.
function quoted_unit(quoted::AbstractString)
    m = match(r"^-?(\d+)(?:\.(\d+))?(?:e(-?\d+))?$", quoted)
    decimals = m.captures[2] === nothing ? 0 : length(m.captures[2])
    exponent = m.captures[3] === nothing ? 0 : parse(Int, m.captures[3])
    10.0^(exponent - decimals)
end

# `x` agrees with `quoted` to the digits that `quoted` shows: within half a unit of its last digit.
# A range `lo–hi` holds `x` once it is widened on each side by its width, and by at least one unit
# of the last digit of `hi`.
function agrees(x, quoted::AbstractString)
    if occursin('–', quoted)
        lo, hi = split(quoted, '–')
        d = max(parse(Float64, hi) - parse(Float64, lo), quoted_unit(hi))
        return parse(Float64, lo) - d <= x <= parse(Float64, hi) + d
    end
    abs(x - parse(Float64, quoted)) <= 0.5 * quoted_unit(quoted) * (1 + 1e-9)
end

# The quoting rule of the manual: a number quoted with its digits stays at least a tenth of a
# unit of its last digit from a rounding boundary.
clear_of_boundary(x, quoted) = abs(x - parse(Float64, quoted)) <= 0.4 * quoted_unit(quoted)

# The token of a quoted number on a page: `a e b` as ``a \cdot 10^{b}``, any other number as it
# stands, not inside a longer number.
function token(quoted::AbstractString)
    m = match(r"^(-?\d+(?:\.\d+)?)e(-?\d+)$", quoted)
    m === nothing || return "``$(m.captures[1]) \\cdot 10^{$(m.captures[2])}``"
    quoted
end
function holds(page, quoted)
    Regex("(?<![0-9.])" * replace(token(quoted), r"[\\^$.|?*+()\[\]{}]" => s"\\\0") *
          "(?![0-9])") |> r -> occursin(r, TEXT[page])
end

# The selectors of the default points of the pages.
long(key, variant = :positive) = (; key, variant, T = 25.0, V = 3.0)
board(key, variant = :positive) = (; key, variant, k = 2)
p1(key) = (; family = :P1, key, loader = :lattice, N = 900, seed = 0)
p2(key) = (; family = :P2, key, loader = "", N = 10000, seed = 1234)
cost(key, N) = (; key, variant = :positive, N, T = 5.0)

q(page, quoted, table, selector, column) = (; page, quoted, table, selector, column)
const PR, RD, RM, SL, ST, CO = PAGES[2], PAGES[3], PAGES[4], PAGES[5], PAGES[1], PAGES[6]

"""
    QUOTED

Every number that the pages quote from the benchmark: `(page, quoted, table, selector, column)`,
with `quoted` the number as the page prints it, `table` a file of `docs/src/assets/standard/`,
`selector` the columns that pick its line and `column` the column of its value, a
`(min, max)` pair for a range over the seeds, or `:class` for the class of the failure map.
"""
const QUOTED = [
    # the projection page: the checkerboard (hole_case(; k = 2), seed 505)
    q(PR, "outside", "C/summary.csv", board(:projection), :class),
    q(PR, "3", "C/summary.csv", board(:projection), :outside),
    q(PR, "0.180", "C/summary.csv", board(:projection), :hole_weight),
    q(PR, "0.180–0.3825", "C/summary.csv", board(:projection),
        (:hole_weight_min, :hole_weight_max)),
    q(PR, "13", "C/summary.csv", board(:projection), :empty_after),
    q(PR, "2–13", "C/summary.csv", board(:projection),
        (:empty_after_min, :empty_after_max)),
    q(PR, "0.818", "C/summary.csv", board(:projection), :rstd_after),
    q(PR, "0.543–0.818", "C/summary.csv", board(:projection),
        (:rstd_after_min, :rstd_after_max)),
    q(PR, "0.621", "C/summary.csv", board(:projection), :objective_ratio),
    q(PR, "throws", "C/summary.csv", board(:projection, :represented), :class),
    q(PR, "outside", "C/summary.csv", board(:nonseparable), :class),
    q(PR, "1", "C/summary.csv", board(:nonseparable), :failing_seeds),
    q(PR, "1", "C/summary.csv", board(:nonseparable), :outside),
    q(PR, "0.360", "C/summary.csv", board(:nonseparable), :hole_weight),
    q(PR, "0.3375–0.390", "C/summary.csv", board(:nonseparable),
        (:hole_weight_min, :hole_weight_max)),
    q(PR, "19", "C/summary.csv", board(:nonseparable), :empty_after),
    q(PR, "14–20", "C/summary.csv", board(:nonseparable),
        (:empty_after_min, :empty_after_max)),
    q(PR, "0.9274", "C/summary.csv", board(:nonseparable), :rstd_after),
    q(PR, "0.7945–0.938", "C/summary.csv", board(:nonseparable),
        (:rstd_after_min, :rstd_after_max)),
    q(PR, "0.394", "C/summary.csv", board(:nonseparable), :objective_ratio),
    q(PR, "throws", "C/summary.csv", board(:nonseparable, :represented), :class),
    # the projection page: the long run (wave_case(; N = 900, T = 25), seed 0, V = 3)
    q(PR, "outside", "W900/summary.csv", long(:projection), :class),
    q(PR, "225", "W900/summary.csv", long(:projection), :outside),
    q(PR, "211–236", "W900/summary.csv", long(:projection), (:outside_min, :outside_max)),
    q(PR, "11", "W900/summary.csv", long(:projection), :empty_after),
    q(PR, "5–11", "W900/summary.csv", long(:projection),
        (:empty_after_min, :empty_after_max)),
    q(PR, "1.00", "W900/summary.csv", long(:projection), :rstd_after),
    q(PR, "0.887–1.0155", "W900/summary.csv",
        long(:projection), (:rstd_after_min, :rstd_after_max)),
    q(PR, "5", "W900/summary.csv", long(:projection), :window_empty_after),
    q(PR, "3–6", "W900/summary.csv", long(:projection),
        (:window_empty_after_min, :window_empty_after_max)),
    q(PR, "0.813", "W900/summary.csv", long(:projection), :window_rstd_after),
    q(PR, "0.7314–0.89345", "W900/summary.csv", long(:projection),
        (:window_rstd_after_min, :window_rstd_after_max)),
    q(PR, "0.263", "W900/summary.csv", long(:projection), :objective_ratio),
    q(PR, "33.0", "W900/summary.csv", long(:projection), :max_v),
    q(PR, "throws", "W900/summary.csv", long(:projection, :represented), :class),
    q(PR, "outside", "W900/summary.csv", long(:nonseparable), :class),
    q(PR, "219", "W900/summary.csv", long(:nonseparable), :outside),
    q(PR, "209–221", "W900/summary.csv", long(:nonseparable), (:outside_min, :outside_max)),
    q(PR, "11", "W900/summary.csv", long(:nonseparable), :empty_after),
    q(PR, "8–11", "W900/summary.csv", long(:nonseparable),
        (:empty_after_min, :empty_after_max)),
    q(PR, "1.15", "W900/summary.csv", long(:nonseparable), :rstd_after),
    q(PR, "1.08–1.17", "W900/summary.csv", long(:nonseparable),
        (:rstd_after_min, :rstd_after_max)),
    q(PR, "12", "W900/summary.csv", long(:nonseparable), :window_empty_after),
    q(PR, "9–14", "W900/summary.csv", long(:nonseparable),
        (:window_empty_after_min, :window_empty_after_max)),
    q(PR, "1.01", "W900/summary.csv", long(:nonseparable), :window_rstd_after),
    q(PR, "0.945–1.04", "W900/summary.csv", long(:nonseparable),
        (:window_rstd_after_min, :window_rstd_after_max)),
    q(PR, "0.563", "W900/summary.csv", long(:nonseparable), :objective_ratio),
    q(PR, "65.16", "W900/summary.csv", long(:nonseparable), :max_v),
    q(PR, "throws", "W900/summary.csv", long(:nonseparable, :represented), :class),
    # the redistribution page: the members and the ladder's sizes 16 and 144 at T = 25
    q(RD, "throws", "C/summary.csv", board(:spline), :class),
    q(RD, "throws", "W900/summary.csv", long(:spline), :class),
    q(RD, "pass", "W16/summary.csv", long(:spline), :class),
    q(RD, "0", "W16/summary.csv", long(:spline), :outside),
    q(RD, "2.71", "W16/summary.csv", long(:spline), :max_v),
    q(RD, "84", "W16/summary.csv", long(:spline), :empty_after),
    q(RD, "84–88", "W16/summary.csv", long(:spline), (:empty_after_min, :empty_after_max)),
    q(RD, "2.29", "W16/summary.csv", long(:spline), :rstd_after),
    q(RD, "2.29–2.89", "W16/summary.csv", long(:spline),
        (:rstd_after_min, :rstd_after_max)),
    q(RD, "outside", "W144/summary.csv", long(:spline), :class),
    q(RD, "70", "W144/summary.csv", long(:spline), :outside),
    q(RD, "4–88", "W144/summary.csv", long(:spline), (:outside_min, :outside_max)),
    q(RD, "386", "W144/summary.csv", long(:spline), :max_v),
    q(RD, "50", "W144/summary.csv", long(:spline), :empty_after),
    q(RD, "39–62", "W144/summary.csv", long(:spline), (:empty_after_min, :empty_after_max)),
    q(RD, "1.25", "W144/summary.csv", long(:spline), :rstd_after),
    q(RD, "1.25–1.514", "W144/summary.csv",
        long(:spline), (:rstd_after_min, :rstd_after_max)),
    q(RD, "0.274", "W144/summary.csv", long(:spline), :momentum),
    # the remapping page: the checkerboard
    q(RM, "outside", "C/summary.csv", board(:gauge), :class),
    q(RM, "1", "C/summary.csv", board(:gauge), :outside),
    q(RM, "1.01", "C/summary.csv", board(:gauge), :max_v),
    q(RM, "0", "C/summary.csv", board(:gauge), :hole_weight),
    q(RM, "32", "C/summary.csv", board(:gauge), :empty_after),
    q(RM, "1.02", "C/summary.csv", board(:gauge), :rstd_after),
    q(RM, "1.02–1.04", "C/summary.csv", board(:gauge), (:rstd_after_min, :rstd_after_max)),
    q(RM, "pass", "C/summary.csv", board(:transport), :class),
    q(RM, "pass", "C/summary.csv", board(:transport, :represented), :class),
    q(RM, "0", "C/summary.csv", board(:transport), :hole_weight),
    q(RM, "32", "C/summary.csv", board(:transport), :empty_after),
    q(RM, "1.02", "C/summary.csv", board(:transport), :rstd_after),
    q(RM, "1.01–1.04", "C/summary.csv", board(:transport),
        (:rstd_after_min, :rstd_after_max)),
    q(RM, "0.0158", "C/summary.csv", board(:transport), :weight),
    q(RM, "0.0158", "C/summary.csv", board(:transport, :represented), :weight),
    # the remapping page: the long run
    q(RM, "pass", "W900/summary.csv", long(:gauge), :class),
    q(RM, "1", "W900/summary.csv", long(:gauge), :failing_seeds),
    q(RM, "29", "W900/summary.csv", long(:gauge), :empty_after),
    q(RM, "29–32", "W900/summary.csv", long(:gauge), (:empty_after_min, :empty_after_max)),
    q(RM, "0.826", "W900/summary.csv", long(:gauge), :rstd_after),
    q(RM, "0.826–0.860", "W900/summary.csv",
        long(:gauge), (:rstd_after_min, :rstd_after_max)),
    q(RM, "13", "W900/summary.csv", long(:gauge), :window_empty_after),
    q(RM, "13–17", "W900/summary.csv", long(:gauge),
        (:window_empty_after_min, :window_empty_after_max)),
    q(RM, "0.5585", "W900/summary.csv", long(:gauge), :window_rstd_after),
    q(RM, "0.5585–0.572", "W900/summary.csv", long(:gauge),
        (:window_rstd_after_min, :window_rstd_after_max)),
    q(RM, "pass", "W900/summary.csv", long(:transport), :class),
    q(RM, "8", "W900/summary.csv", long(:transport), :empty_after),
    q(RM, "4–8", "W900/summary.csv", long(:transport),
        (:empty_after_min, :empty_after_max)),
    q(RM, "0.611", "W900/summary.csv", long(:transport), :rstd_after),
    q(RM, "0.608–0.630", "W900/summary.csv",
        long(:transport), (:rstd_after_min, :rstd_after_max)),
    q(RM, "0", "W900/summary.csv", long(:transport), :window_empty_after),
    q(RM, "0.389", "W900/summary.csv", long(:transport), :window_rstd_after),
    q(RM, "0.389–0.4104", "W900/summary.csv", long(:transport),
        (:window_rstd_after_min, :window_rstd_after_max)),
    q(RM, "0.195", "W900/summary.csv", long(:transport), :weight),
    q(RM, "evenness", "W900/summary.csv", long(:transport, :represented), :class),
    q(RM, "32", "W900/summary.csv", long(:transport, :represented), :empty_after),
    q(RM, "29–32", "W900/summary.csv", long(:transport, :represented),
        (:empty_after_min, :empty_after_max)),
    q(RM, "0.864", "W900/summary.csv", long(:transport, :represented), :rstd_after),
    q(RM, "0.856–0.881", "W900/summary.csv", long(:transport, :represented),
        (:rstd_after_min, :rstd_after_max)),
    q(RM, "15", "W900/summary.csv", long(:transport, :represented), :window_empty_after),
    q(RM, "11–15", "W900/summary.csv", long(:transport, :represented),
        (:window_empty_after_min, :window_empty_after_max)),
    q(RM, "0.573", "W900/summary.csv", long(:transport, :represented), :window_rstd_after),
    q(RM, "0.573–0.585", "W900/summary.csv", long(:transport, :represented),
        (:window_rstd_after_min, :window_rstd_after_max)),
    q(RM, "0.00744", "W900/summary.csv", long(:transport, :represented), :weight),
    # the sliced page
    q(SL, "outside", "C/summary.csv", board(:sliced), :class),
    q(SL, "17", "C/summary.csv", board(:sliced), :outside),
    q(SL, "1.05", "C/summary.csv", board(:sliced), :max_v),
    q(SL, "0.1866", "C/summary.csv", board(:sliced), :hole_weight),
    q(SL, "0.1866–0.251", "C/summary.csv", board(:sliced),
        (:hole_weight_min, :hole_weight_max)),
    q(SL, "2", "C/summary.csv", board(:sliced), :empty_after),
    q(SL, "0–2", "C/summary.csv", board(:sliced), (:empty_after_min, :empty_after_max)),
    q(SL, "0.60646", "C/summary.csv", board(:sliced), :rstd_after),
    q(SL, "0.547–0.647", "C/summary.csv", board(:sliced),
        (:rstd_after_min, :rstd_after_max)),
    q(SL, "outside", "W900/summary.csv", long(:sliced), :class),
    q(SL, "63", "W900/summary.csv", long(:sliced), :outside),
    q(SL, "62–77", "W900/summary.csv", long(:sliced), (:outside_min, :outside_max)),
    q(SL, "3.47", "W900/summary.csv", long(:sliced), :max_v),
    q(SL, "2", "W900/summary.csv", long(:sliced), :empty_after),
    q(SL, "0–2", "W900/summary.csv", long(:sliced), (:empty_after_min, :empty_after_max)),
    q(SL, "0.376", "W900/summary.csv", long(:sliced), :rstd_after),
    q(SL, "0.351–0.441", "W900/summary.csv",
        long(:sliced), (:rstd_after_min, :rstd_after_max)),
    q(SL, "1", "W900/summary.csv", long(:sliced), :window_empty_after),
    q(SL, "0–1", "W900/summary.csv", long(:sliced),
        (:window_empty_after_min, :window_empty_after_max)),
    q(SL, "0.335", "W900/summary.csv", long(:sliced), :window_rstd_after),
    q(SL, "0.315–0.371", "W900/summary.csv", long(:sliced),
        (:window_rstd_after_min, :window_rstd_after_max)),
    # standard.md: family P at its default points, from the table of the runs
    q(ST, "outside", "P/P.csv", p1(:projection), :class),
    q(ST, "throws", "P/P.csv", p1(:nonseparable), :class),
    q(ST, "throws", "P/P.csv", p1(:spline), :class),
    q(ST, "outside", "P/P.csv", p1(:gauge), :class),
    q(ST, "outside", "P/P.csv", p1(:sliced), :class),
    q(ST, "growth", "P/P.csv", p1(:grid_lumped), :class),
    q(ST, "throws", "P/P.csv", p2(:projection), :class),
    q(ST, "throws", "P/P.csv", p2(:nonseparable), :class),
    q(ST, "outside", "P/P.csv", p2(:gauge), :class),
    q(ST, "outside", "P/P.csv", p2(:sliced), :class),
    q(ST, "growth", "P/P.csv", p2(:grid_lumped), :class),
    q(ST, "0.2593", "P/P.csv", p1(:projection), :rate_window_reference),
    q(ST, "0.0454", "P/P.csv", p1(:projection), :rate_window),
    q(ST, "360", "P/P.csv", p1(:projection), :outside_first),
    q(ST, "80", "P/P.csv", p1(:nonseparable), :failed_at),
    q(ST, "380", "P/P.csv", p1(:nonseparable), :outside_first),
    q(ST, "40", "P/P.csv", p1(:spline), :failed_at),
    q(ST, "0.0981", "P/P.csv", p1(:gauge), :rate_window),
    q(ST, "10", "P/P.csv", p1(:gauge), :outside_first),
    q(ST, "-0.02245", "P/P.csv", p1(:sliced), :rate_window),
    q(ST, "300", "P/P.csv", p1(:sliced), :outside_first),
    q(ST, "-0.106", "P/P.csv", p1(:grid_lumped), :rate_window),
    q(ST, "0", "P/P.csv", p1(:grid_lumped), :outside_first),
    q(ST, "0.158", "P/P.csv", p2(:projection), :rate_window_reference),
    q(ST, "50", "P/P.csv", p2(:projection), :failed_at),
    q(ST, "50", "P/P.csv", p2(:nonseparable), :failed_at),
    q(ST, "0.0459", "P/P.csv", p2(:gauge), :rate_window),
    q(ST, "5", "P/P.csv", p2(:gauge), :outside_first),
    q(ST, "0.107", "P/P.csv", p2(:sliced), :rate_window),
    q(ST, "1655", "P/P.csv", p2(:sliced), :outside_first),
    q(ST, "0.042505", "P/P.csv", p2(:grid_lumped), :rate_window),
    q(ST, "0", "P/P.csv", p2(:grid_lumped), :outside_first),
    q(ST, "-0.0161", "P/P.csv",
        (; family = :P1, key = :gauge, loader = :sample, N = 900, seed = 1),
        :rate_window_reference),
    q(ST, "-0.036–0.00491", "P/summary.csv",
        (; family = :P1, key = :gauge, loader = :sample),
        (:rate_window_min, :rate_window_max)),
    q(ST, "-0.0611–0.0105", "P/summary.csv",
        (; family = :P1, key = :sliced, loader = :sample),
        (:rate_window_min, :rate_window_max)),
    # standard.md: the cost of one remap at T = 5, seed 0, V = 3
    q(ST, "7.035", "cost/W.csv", cost(:projection, 16), :time),
    q(ST, "9.91", "cost/W.csv", cost(:projection, 144), :time),
    q(ST, "18.56", "cost/W.csv", cost(:projection, 576), :time),
    q(ST, "25.9", "cost/W.csv", cost(:projection, 900), :time),
    q(ST, "0.02734", "cost/W.csv", cost(:nonseparable, 16), :time),
    q(ST, "0.158", "cost/W.csv", cost(:nonseparable, 144), :time),
    q(ST, "0.580", "cost/W.csv", cost(:nonseparable, 576), :time),
    q(ST, "1.19", "cost/W.csv", cost(:nonseparable, 900), :time),
    q(ST, "0.0213", "cost/W.csv", cost(:spline, 16), :time),
    q(ST, "10.26", "cost/W.csv", cost(:spline, 144), :time),
    q(ST, "175", "cost/W.csv", cost(:spline, 576), :time),
    q(ST, "throws", "cost/W.csv", cost(:spline, 900), :class),
    q(ST, "throws", "cost/W.csv", cost(:gauge, 16), :class),
    q(ST, "0.00568", "cost/W.csv", cost(:gauge, 144), :time),
    q(ST, "0.0121", "cost/W.csv", cost(:gauge, 576), :time),
    q(ST, "0.0207", "cost/W.csv", cost(:gauge, 900), :time),
    q(ST, "7.54e-6", "cost/W.csv", cost(:transport, 16), :time),
    q(ST, "2.2e-5", "cost/W.csv", cost(:transport, 144), :time),
    q(ST, "5.3e-5", "cost/W.csv", cost(:transport, 576), :time),
    q(ST, "7.6e-5", "cost/W.csv", cost(:transport, 900), :time),
    q(ST, "2.9e-5", "cost/W.csv", cost(:sliced, 16), :time),
    q(ST, "0.00186", "cost/W.csv", cost(:sliced, 144), :time),
    q(ST, "0.0338", "cost/W.csv", cost(:sliced, 576), :time),
    q(ST, "0.0921", "cost/W.csv", cost(:sliced, 900), :time),
    # the comparison: the classes at the default points of W and C
    q(CO, "outside", "W900/summary.csv", long(:sliced), :class),
    q(CO, "outside", "C/summary.csv", board(:sliced), :class)]

"""
    QUOTED_CASES

The values before the remap that the pages quote: `(page, quoted, case, field)`, with `case`
`:wave` for `wave_case(; N = 900, T = 25)` or `:hole` for `hole_case(; k = 2)` and `field` a
field of `case_evenness(case, case.markers)`, `window.` for a field of its window.
"""
const QUOTED_CASES = [
    (ST, "31", :wave, "empty"), (ST, "0.850", :wave, "rstd"),
    (ST, "14", :wave, "window.empty"), (ST, "0.598", :wave, "window.rstd"),
    (ST, "32", :hole, "empty"), (ST, "1.06", :hole, "rstd"),
    (PR, "31", :wave, "empty"), (PR, "0.850", :wave, "rstd"),
    (PR, "14", :wave, "window.empty"), (PR, "0.598", :wave, "window.rstd"),
    (PR, "32", :hole, "empty"), (PR, "1.06", :hole, "rstd"),
    (RM, "31", :wave, "empty"), (RM, "0.850", :wave, "rstd"),
    (RM, "14", :wave, "window.empty"), (RM, "0.598", :wave, "window.rstd"),
    (RM, "32", :hole, "empty"), (RM, "1.06", :hole, "rstd"),
    (SL, "31", :wave, "empty"), (SL, "0.850", :wave, "rstd"),
    (SL, "14", :wave, "window.empty"), (SL, "0.598", :wave, "window.rstd"),
    (SL, "32", :hole, "empty"), (SL, "1.06", :hole, "rstd")]

# The value of an entry of `QUOTED` in its table, or the pair of values of a range.
function table_value(e)
    l = select_line(e.table, e.selector)
    l === nothing && error("no line of $(e.table) for $(e.selector)")
    e.column isa Tuple ? (parse(Float64, l[e.column[1]]), parse(Float64, l[e.column[2]])) :
    e.column === :class ? l[:class] : parse(Float64, l[e.column])
end

@testset "the quoting rule" begin
    # 0.18658 rounds to 0.187 but lies within a tenth of a unit of the boundary 0.1865
    @test agrees(0.18658, "0.187") && !clear_of_boundary(0.18658, "0.187")
    @test clear_of_boundary(0.18658, "0.1866") && clear_of_boundary(0.1867, "0.187")
    @test !agrees(0.188, "0.187") && agrees(0.3, "0.180–0.3825")
    @test quoted_unit("7.54e-6") ≈ 1e-8 && quoted_unit("175") == 1
end

@testset "every quoted number agrees with its committed table" begin
    @test Set(e.page for e in QUOTED) == Set(PAGES)
    for e in QUOTED
        v = table_value(e)
        if e.column === :class
            @test v == e.quoted
            @test occursin("`$(e.quoted)`", TEXT[e.page])
        elseif e.column isa Tuple
            lo, hi = split(e.quoted, '–')
            @test agrees(v[1], lo) && agrees(v[2], hi)
            @test clear_of_boundary(v[1], lo) && clear_of_boundary(v[2], hi)
            @test holds(e.page, e.quoted)
        else
            @test agrees(v, e.quoted)
            @test clear_of_boundary(v, e.quoted)
            @test holds(e.page, e.quoted)
        end
    end
end

@testset "every value before the remap agrees with its case" begin
    cases = (wave = wave_case(; N = 900, T = 25), hole = hole_case(; k = 2))
    evenness = Dict(name => case_evenness(c, c.markers) for (name, c) in pairs(cases))
    for (page, quoted, case, field) in QUOTED_CASES
        ev = evenness[case]
        x = startswith(field, "window.") ? getproperty(ev.window, Symbol(field[8:end])) :
            getproperty(ev, Symbol(field))
        @test agrees(x, quoted)
        @test clear_of_boundary(x, quoted)
        @test holds(page, quoted)
    end
end

# The parts of the first line of a table: date, Julia, ParticleRemapping, VlasovMethods, subset.
function run_of(head)
    m = match(
        r"^# benchmark (\S+) julia (\S+) ParticleRemapping (\S+) VlasovMethods (\S+) subset (\S+)$",
        head)
    m === nothing && error("no first line of a run: $head")
    (; date = m[1], julia = m[2], package = m[3], vlasov = m[4], subset = m[5])
end

@testset "the pages name the date and the versions of their tables" begin
    runs = Dict(name => run_of(t.head) for (name, t) in TABLES)
    for (name, r) in runs
        @test r.subset == (startswith(name, "cost/") ? "cost" : "full")
    end
    # every table of the full run and of the cost subset comes from one date and one set of
    # versions
    r = runs["W144/summary.csv"]
    @test all(
        x -> (x.date, x.julia, x.package, x.vlasov) ==
             (r.date, r.julia, r.package, r.vlasov),
        values(runs))
    # the sentence may break across lines of the page
    for page in PAGES
        @test occursin(
            "the run of $(r.date), Julia $(r.julia), ParticleRemapping $(r.package)",
            replace(TEXT[page], r"\s+" => " "))
    end
end

fmtnum(x::Real) = isinteger(x) ? string(Int(x)) : string(x)
fmtnum(s::AbstractString) = fmtnum(parse(Float64, s))

@testset "standard.md states each threshold of FAILURE_LIMITS" begin
    L = FAILURE_LIMITS
    text = TEXT[ST]
    @test occursin("``F/F_0 > $(L.fit_ratio)``", text)
    @test occursin("``10^{$(round(Int, log10(L.conservation)))}``", text)
    @test 10.0^round(Int, log10(L.conservation)) == L.conservation
    @test occursin(
        L.displacement == 1 ? "one lattice spacing" :
        "$(fmtnum(L.displacement)) lattice spacings", text)
    @test occursin("``$(fmtnum(100 * L.kinetic_energy)) \\%``", text)
    @test occursin("``$(fmtnum(100 * L.growth)) \\%``", text)
    @test occursin("``\\gamma_{\\mathrm{ref}} > $(L.growth_floor)``", text)
    for (family, w) in pairs(L.windows)
        @test occursin("$family on ``($(fmtnum(w[1])), $(fmtnum(w[2])))``", text)
    end
    @test all(c -> occursin("`:$c`", text), FAILURE_CLASSES)
end

const KEY_NAMES = (
    projection = "kick–drift projection", nonseparable = "non-separable stages",
    spline = "spline-projection redistribution", gauge = "gauge rezoning",
    transport = "canonical transport", sliced = "sliced redistribution",
    grid_lumped = "`:grid_lumped`", grid_exact = "`:grid_exact`")
function label(key, variant)
    KEY_NAMES[Symbol(key)] *
    (Symbol(key) in B.DENSITY_KEYS ? ", $variant" : "")
end
row(cells) = "| " * join(cells, " | ") * " |"
pairs_of(table) = unique((l[:key], l[:variant]) for l in TABLES[table].lines)

# The rows of the failure map of W on standard.md: per key and variant, at each size on the
# box V = 3 with the seeds 0:4, the first rung that fails and its class.
function w_map_rows()
    map(pairs_of("W144/failure_map.csv")) do (key, variant)
        cells = map(STANDARD_LADDERS.W.N) do n
            l = select_line("W$n/failure_map.csv",
                (; key, variant, case = "N=$n V=3.0", seeds = "0:4"))
            l === nothing ? "—" :
            l[:class] == "pass" ? "`pass`" : "`$(l[:class])` at $(fmtnum(l[:rung]))"
        end
        row([label(key, variant); collect(cells)])
    end
end

# The rows of the failure map of C: per key and variant and each k, the class at seed 505 and
# the number of the seeds 505:509 that fail.
function c_map_rows()
    map(pairs_of("C/summary.csv")) do (key, variant)
        cells = map(STANDARD_LADDERS.C.k) do k
            l = select_line("C/summary.csv", (; key, variant, k))
            "`$(l[:class])` ($(l[:failing_seeds])/$(l[:runs]))"
        end
        row([label(key, variant); collect(cells)])
    end
end

# The rows of `W144/tb.csv`: per rung, at each box and seed set, the failing keys other than
# the three that fail with `outside` at every rung.
const ALWAYS_OUTSIDE = ("projection:outside", "nonseparable:outside", "sliced:outside")
function tb_rows()
    map(STANDARD_LADDERS.W.T) do T
        cells = map(Iterators.product(("0", "0:4"), B.BOXES)) do (seeds, V)
            l = select_line("W144/tb.csv", (; V, seeds, T))
            rest = filter(!in(ALWAYS_OUTSIDE), split(l[:failing]))
            isempty(rest) ? "—" :
            join(("$(KEY_NAMES[Symbol(k)]) `$c`" for (k, c) in split.(rest, ':')), ", ")
        end
        row(["$(fmtnum(T))"; vec(cells)])
    end
end

# The rows of the classes at the default point of each family, on standard.md and on the
# comparison.
const DEFAULT_POINTS = (
    ("W900/summary.csv", v -> (; T = 25.0, V = 3.0, variant = v)),
    ("C/summary.csv", v -> (; k = 2, variant = v)),
    ("E/summary.csv", v -> (; N = 144, deformed = false, variant = v)),
    ("S/summary.csv", v -> (; name = :S1, N = 144, V = 4.0, variant = v)),
    ("S/summary.csv", v -> (; name = :S2, N = 144, variant = v)),
    ("S/summary.csv", v -> (; name = :S3, N = 144, variant = v)),
    ("S/summary.csv", v -> (; name = :S4, N = 144, V = 3.5, variant = v)),
    ("P/summary.csv", v -> (; family = :P1, loader = :lattice, N = 900, variant = "")),
    ("P/summary.csv", v -> (; family = :P2, N = 10000, variant = "")))
function default_rows()
    map(pairs_of("W900/summary.csv")) do (key, variant)
        cells = map(DEFAULT_POINTS) do (table, selector)
            s = selector(variant)
            variant == "represented" && table in ("P/summary.csv",) && return "—"
            l = select_line(table, (; key, s...))
            l === nothing ? "—" : "`$(l[:class])`"
        end
        row([label(key, variant); collect(cells)])
    end
end

@testset "the class tables on the pages follow the committed tables" begin
    for (rows, pages) in ((w_map_rows(), (ST,)), (c_map_rows(), (ST,)), (tb_rows(), (ST,)),
        (default_rows(), (ST, CO)))
        for page in pages
            missing_rows = filter(r -> !occursin(r, TEXT[page]), rows)
            @test isempty(missing_rows)
        end
    end
    # every line of the three keys that the T_b table leaves out fails with `outside`, and no
    # box and seed set has a rung T_b
    for l in TABLES["W144/tb.csv"].lines
        @test all(k -> k in split(l[:failing]), ALWAYS_OUTSIDE)
        @test l[:T_b] == ""
    end
    @test occursin(r"no rung qualifies"i, TEXT[ST])
end

@testset "the pages state conditions, not a ranking" begin
    for page in PAGES
        @test !occursin(r"\b(best|winner|outperforms?|superior)\b"i, TEXT[page])
    end
end

@testset "the rows of the gauge rezoning that depend on the platform are marked" begin
    for page in (ST, RM)
        @test occursin("(`KNOWN_ISSUES.md`, K35)", TEXT[page])
    end
end

const INTEGER_MEASURES = (:outside, :empty_after, :window_empty_after)

# The relative bound on a real of a fast-subset row against the committed summary: `1e-3` where
# the remap fits its parameters (the code of the fit is a string), `1e-6` where it has no fit.
fit_tolerance(code) = code isa AbstractString ? 1e-3 : 1e-6

@testset "the bound on a real of the fast subset follows the fit of its row" begin
    @test fit_tolerance("SUCCESS") == 1e-3
    @test fit_tolerance(missing) == 1e-6
    @test fit_tolerance(nothing) == 1e-6
end

@testset "the fast subset again against the committed summary" begin
    rows = B.benchmark_rows(B.benchmark_plan(:W; subset = :fast))
    @test length(rows) == 22
    lines = B.summary_lines(rows)
    @test length(lines) == 22
    # the code of the fit of each row (a string such as `SUCCESS` or `MAXITERS` for the
    # projection and the non-separable stages, `missing` for a construction with no fit,
    # `nothing` where the remap throws); the fast subset has one seed, so one row per line
    code = Dict((r.key, r.variant, r.row.parameters.T, r.V) => B.fields(r).code
    for r in rows)
    @test length(code) == 22
    # a code is a string exactly where a fitting construction completed its remap
    @test all(rows) do r
        fits = r.key in (:projection, :nonseparable) && r.row.status === :success
        fits == (code[(r.key, r.variant, r.row.parameters.T, r.V)] isa AbstractString)
    end
    classes, compared = [], 0
    for f in lines
        c = select_line("W144/summary.csv",
            (; key = f[:key], variant = f[:variant], N = 144, T = f[:T], V = f[:V]))
        @test c !== nothing
        c === nothing && continue
        # the Schur step of the gauge rezoning is singular to round-off at T = 0 and seed 0
        # (`KNOWN_ISSUES.md`, K35): its class there depends on the platform
        f[:key] === :gauge && f[:T] == 0.0 && continue
        push!(classes, (f[:key], f[:variant], f[:T], string(f[:class]), c[:class]))
        # a fit that ends on its iteration budget stops at a point that moves under rounding,
        # between Julia versions and platforms: only its class is compared
        fit = code[(f[:key], f[:variant], f[:T], f[:V])]
        isequal(fit, "MAXITERS") && continue
        compared += 1
        tol = fit_tolerance(fit)
        for m in B.SUMMARY_MEASURES
            v = f[m]
            if v === nothing || v === missing
                @test c[m] == ""
            elseif m in INTEGER_MEASURES
                @test abs(v - parse(Int, c[m])) <= 1
            else
                w = parse(Float64, c[m])
                @test abs(v - w) <= max(8eps(), tol * max(abs(v), abs(w)))
            end
        end
    end
    # every line, the gauge rezoning at T = 0 apart, has its class compared, and each class of
    # the run agrees with that of the summary
    @test length(classes) == length(lines) - 1
    @test isempty(filter(x -> x[4] != x[5], classes))
    # every line whose fit does not end on its budget, the gauge rezoning at T = 0 apart, has
    # its measures compared
    @test compared == count(v -> !isequal(v, "MAXITERS"), values(code)) - 1
end
