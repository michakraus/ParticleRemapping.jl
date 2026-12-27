# The results of the standard benchmark on the pages of the manual: every number that the pages
# quote from the benchmark against the committed tables of its full run in
# `docs/src/assets/standard/` (`QUOTED`), every value before a remap against the case itself
# (`QUOTED_CASES`), the class tables of the failure map, of `T_b` and of the default points, the
# date and the versions of the run, the thresholds of `FAILURE_LIMITS`, the wording of the pages,
# and the fast subset of the benchmark run again against the committed summary.

using ParticleRemapping
using VlasovMethods
using Printf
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

# A single value of a table agrees with its quoted digits, and, unless it is a time (one run on
# the named machine), stays clear of a rounding boundary.
function quoted_ok(column, x, quoted)
    agrees(x, quoted) && (column === :time || clear_of_boundary(x, quoted))
end

# The decimals of a range over the seeds: those of the second significant digit of its width
# `hi - lo`, none for a count or a range of width zero.
function range_decimals(lo, hi, count::Bool)
    count || hi == lo ? 0 : max(0, 1 - floor(Int, log10(hi - lo)))
end
decimals(quoted) = (m = match(r"\.(\d+)$", quoted); m === nothing ? 0 : length(m[1]))
const COUNT_COLUMNS = (:outside, :empty_after, :window_empty_after)

# The numbers and the classes of a text, in their order: a class `c` in backticks as `c`, a
# range `lo–hi` as it stands, ``a \cdot 10^{b}`` as `aeb`, `below ``10^{b}``` as `<1eb`, and
# any other number as it stands.
const TOKEN = r"below ``10\^\{(-?\d+)\}``|``(-?\d+(?:\.\d+)?) \\cdot 10\^\{(-?\d+)\}``|(?<![\w.])(-?\d+(?:\.\d+)?(?:–-?\d+(?:\.\d+)?)?)(?![\w]|\.\d)|`(\w+)`"
function tokens(text)
    map(eachmatch(TOKEN, text)) do m
        c = m.captures
        c[1] !== nothing ? "<1e$(c[1])" :
        c[2] !== nothing ? "$(c[2])e$(c[3])" :
        c[4] !== nothing ? c[4] : c[5]
    end
end

# The place of a quoted number on its page: the cell `index` of the first table row whose first
# cell is `label` after the first line of the page that holds `after`, a `section(heading)` whose
# `##`/`###` section body is searched for numeric tokens, or a phrase of the page.
cell(label, index, after) = (; label, index, after)
struct SectionPlace
    heading::String
end
section(heading::AbstractString) = SectionPlace(String(heading))
squash(text) = replace(text, r"\s+" => " ")

function heading_level(line::AbstractString)
    m = match(r"^(#{1,6})\s+", line)
    m === nothing ? 0 : length(m[1])
end

function normalize_heading(line::AbstractString)
    m = match(r"^(#{1,6})\s+\[(.+?)\]\(@id\s+[^\s)]+\)\s*$", line)
    m === nothing ? strip(line) : "$(m[1]) $(strip(m[2]))"
end

function extract_section(text::AbstractString, heading::AbstractString)
    target = normalize_heading(heading)
    target_level = heading_level(target)
    target_level > 0 ||
        throw(ArgumentError("section heading must start with `#` marks, got $(repr(heading))"))
    lines = split(text, r"\r?\n")
    in_code = false
    start = nothing
    for (i, l) in enumerate(lines)
        if startswith(lstrip(l), "```")
            in_code = !in_code
            continue
        end
        in_code && continue
        if strip(l) == strip(heading) || normalize_heading(l) == target
            start = i
            break
        end
    end
    start === nothing && return nothing
    stop = length(lines)
    in_code = false
    for i in (start + 1):length(lines)
        l = lines[i]
        if startswith(lstrip(l), "```")
            in_code = !in_code
            continue
        end
        in_code && continue
        lvl = heading_level(l)
        if 0 < lvl <= target_level
            stop = i - 1
            break
        end
    end
    join(lines[start:stop], "\n")
end

function table_row(page, label, after)
    lines = split(TEXT[page], r"\r?\n")
    start = findfirst(l -> occursin(after, l), lines)
    start === nothing && return nothing
    for l in lines[start:end]
        startswith(l, "| ") || continue
        cells = strip.(split(l, '|')[2:(end - 1)])
        cells[1] == label && return cells
    end
    nothing
end
function place_text(page, at)
    at isa SectionPlace && return extract_section(TEXT[page], at.heading)
    at isa AbstractString && return occursin(at, squash(TEXT[page])) ? at : nothing
    row = table_row(page, at.label, at.after)
    row === nothing || at.index > length(row) ? nothing : row[at.index]
end
# `quoted` is a number or a class of the text at its place on its page
holds(page, quoted, at) = (t = place_text(page, at); t !== nothing && quoted in tokens(t))

# The selectors of the default points of the pages.
long(key, variant = :positive) = (; key, variant, T = 25.0, V = 3.0)
board(key, variant = :positive) = (; key, variant, k = 2)
p1(key) = (; family = :P1, key, loader = :lattice, N = 900, seed = 0)
p2(key) = (; family = :P2, key, loader = "", N = 10000, seed = 1234)
cost(key, N) = (; key, variant = :positive, N, T = 5.0)

q(page, quoted, table, selector, column, at) = (; page, quoted, table, selector, column, at)
const PR, RD, RM, SL, ST, CO = PAGES[2], PAGES[3], PAGES[4], PAGES[5], PAGES[1], PAGES[6]
seed_range(c) = (Symbol(c, :_min), Symbol(c, :_max))

# The headings and lines after which the tables of the pages start.
const CB, LR, SZ = "## The checkerboard", "## The long run", "## The sizes 16 and 144"
const P1T, P2T, CT = "### Family P", "P2 with ``10^4`` markers", "### The cost of one remap"
const CMP = "(@id comparison-standard)"

"""
    QUOTED

Every number that the pages quote from the benchmark:
`(page, quoted, table, selector, column, at)`, with `quoted` the number as the page prints it
(`<1e-10` for "below ``10^{-10}``"), `table` a file of `docs/src/assets/standard/`, `selector`
the columns that pick its line, `column` the column of its value, a `(min, max)` pair for a range over the seeds, or `:class` for
the class of the failure map, and `at` its place on the page: a `cell` of a table, or a `section`.
"""
const QUOTED = [
    # the projection page: the checkerboard (hole_case(; k = 2), seed 505)
    q(PR, "outside", "C/summary.csv", board(:projection), :class,
        cell("kick–drift, positive", 2, CB)),
    q(PR, "4", "C/summary.csv", board(:projection), :outside,
        cell("kick–drift, positive", 3, CB)),
    q(PR, "4–14", "C/summary.csv", board(:projection), seed_range(:outside),
        cell("kick–drift, positive", 3, CB)),
    q(PR, "0.0687", "C/summary.csv", board(:projection), :hole_weight,
        cell("kick–drift, positive", 4, CB)),
    q(PR, "0.050–0.087", "C/summary.csv", board(:projection), seed_range(:hole_weight),
        cell("kick–drift, positive", 4, CB)),
    q(PR, "19", "C/summary.csv", board(:projection), :empty_after,
        cell("kick–drift, positive", 5, CB)),
    q(PR, "16–22", "C/summary.csv", board(:projection), seed_range(:empty_after),
        cell("kick–drift, positive", 5, CB)),
    q(PR, "0.932–0.979", "C/summary.csv", board(:projection), seed_range(:rstd_after),
        cell("kick–drift, positive", 6, CB)),
    q(PR, "0.346", "C/summary.csv", board(:projection), :objective_ratio,
        cell("kick–drift, positive", 7, CB)),
    q(PR, "throws", "C/summary.csv", board(:projection, :represented), :class,
        cell("kick–drift, represented", 2, CB)),
    q(PR, "outside", "C/summary.csv", board(:nonseparable), :class,
        cell("non-separable, positive", 2, CB)),
    q(PR, "3", "C/summary.csv", board(:nonseparable), :outside,
        cell("non-separable, positive", 3, CB)),
    q(PR, "2–14", "C/summary.csv", board(:nonseparable), seed_range(:outside),
        cell("non-separable, positive", 3, CB)),
    q(PR, "0.0558", "C/summary.csv", board(:nonseparable), :hole_weight,
        cell("non-separable, positive", 4, CB)),
    q(PR, "0.037–0.061", "C/summary.csv", board(:nonseparable), seed_range(:hole_weight),
        cell("non-separable, positive", 4, CB)),
    q(PR, "22", "C/summary.csv", board(:nonseparable), :empty_after,
        cell("non-separable, positive", 5, CB)),
    q(PR, "20–24", "C/summary.csv", board(:nonseparable), seed_range(:empty_after),
        cell("non-separable, positive", 5, CB)),
    q(PR, "0.980", "C/summary.csv", board(:nonseparable), :rstd_after,
        cell("non-separable, positive", 6, CB)),
    q(PR, "0.963–1.043", "C/summary.csv", board(:nonseparable), seed_range(:rstd_after),
        cell("non-separable, positive", 6, CB)),
    q(PR, "0.248", "C/summary.csv", board(:nonseparable), :objective_ratio,
        cell("non-separable, positive", 7, CB)),
    q(PR, "throws", "C/summary.csv", board(:nonseparable, :represented), :class,
        cell("non-separable, represented", 2, CB)),
    q(PR, "5", "C/summary.csv", board(:projection), :failing_seeds, section(CB)),
    q(PR, "1.066–1.096", "C/summary.csv", board(:projection), seed_range(:max_v),
        section(CB)),
    q(PR, "5", "C/summary.csv", board(:nonseparable), :failing_seeds, section(CB)),
    q(PR, "1.009–1.080", "C/summary.csv", board(:nonseparable), seed_range(:max_v),
        section(CB)),
    # the projection page: the long run (wave_case(; N = 900, T = 25), seed 0, V = 3)
    q(PR, "outside", "W900/summary.csv", long(:projection), :class,
        cell("kick–drift, positive", 2, LR)),
    q(PR, "8–22", "W900/summary.csv", long(:projection), seed_range(:outside),
        cell("kick–drift, positive", 3, LR)),
    q(PR, "13–18", "W900/summary.csv", long(:projection), seed_range(:empty_after),
        cell("kick–drift, positive", 4, LR)),
    q(PR, "0.784–0.816", "W900/summary.csv", long(:projection), seed_range(:rstd_after),
        cell("kick–drift, positive", 5, LR)),
    q(PR, "7–9", "W900/summary.csv", long(:projection), seed_range(:window_empty_after),
        cell("kick–drift, positive", 6, LR)),
    q(PR, "0.590–0.610", "W900/summary.csv",
        long(:projection), seed_range(:window_rstd_after),
        cell("kick–drift, positive", 7, LR)),
    q(PR, "0.47–0.61", "W900/summary.csv",
        long(:projection), seed_range(:objective_ratio),
        cell("kick–drift, positive", 8, LR)),
    q(PR, "4.18–4.60", "W900/summary.csv", long(:projection), seed_range(:max_v),
        cell("kick–drift, positive", 9, LR)),
    q(PR, "throws", "W900/summary.csv", long(:projection, :represented), :class,
        cell("kick–drift, represented", 2, LR)),
    q(PR, "outside", "W900/summary.csv", long(:nonseparable), :class,
        cell("non-separable, positive", 2, LR)),
    q(PR, "25", "W900/summary.csv", long(:nonseparable), :outside,
        cell("non-separable, positive", 3, LR)),
    q(PR, "11–25", "W900/summary.csv", long(:nonseparable), seed_range(:outside),
        cell("non-separable, positive", 3, LR)),
    q(PR, "10", "W900/summary.csv", long(:nonseparable), :empty_after,
        cell("non-separable, positive", 4, LR)),
    q(PR, "8–14", "W900/summary.csv", long(:nonseparable), seed_range(:empty_after),
        cell("non-separable, positive", 4, LR)),
    q(PR, "0.787", "W900/summary.csv", long(:nonseparable), :rstd_after,
        cell("non-separable, positive", 5, LR)),
    q(PR, "0.787–0.843", "W900/summary.csv", long(:nonseparable), seed_range(:rstd_after),
        cell("non-separable, positive", 5, LR)),
    q(PR, "5", "W900/summary.csv", long(:nonseparable), :window_empty_after,
        cell("non-separable, positive", 6, LR)),
    q(PR, "2–5", "W900/summary.csv", long(:nonseparable),
        seed_range(:window_empty_after),
        cell("non-separable, positive", 6, LR)),
    q(PR, "0.614", "W900/summary.csv", long(:nonseparable), :window_rstd_after,
        cell("non-separable, positive", 7, LR)),
    q(PR, "0.598–0.634", "W900/summary.csv",
        long(:nonseparable), seed_range(:window_rstd_after),
        cell("non-separable, positive", 7, LR)),
    q(PR, "0.753", "W900/summary.csv", long(:nonseparable), :objective_ratio,
        cell("non-separable, positive", 8, LR)),
    q(PR, "6.18", "W900/summary.csv", long(:nonseparable), :max_v,
        cell("non-separable, positive", 9, LR)),
    q(PR, "throws", "W900/summary.csv", long(:nonseparable, :represented), :class,
        cell("non-separable, represented", 2, LR)),
    q(PR, "4.18–4.60", "W900/summary.csv", long(:projection), seed_range(:max_v),
        section(LR)),
    q(PR, "6.18", "W900/summary.csv", long(:nonseparable), :max_v, section(LR)),
    # the redistribution page: the members and the ladder's sizes 16 and 144 at T = 25
    q(RD, "throws", "C/summary.csv", board(:spline), :class,
        cell("`hole_case(; k = 2)`, 400 markers", 2, SZ)),
    q(RD, "throws", "W900/summary.csv", long(:spline), :class,
        cell("`wave_case(; N = 900, T = 25)`", 2, SZ)),
    q(RD, "pass", "W16/summary.csv", long(:spline), :class,
        cell("`wave_case(; N = 16, T = 25)`", 2, SZ)),
    q(RD, "0–0", "W16/summary.csv", long(:spline), seed_range(:outside),
        cell("`wave_case(; N = 16, T = 25)`", 3, SZ)),
    q(RD, "1.87–2.71", "W16/summary.csv", long(:spline), seed_range(:max_v),
        cell("`wave_case(; N = 16, T = 25)`", 4, SZ)),
    q(RD, "84–88", "W16/summary.csv", long(:spline), seed_range(:empty_after),
        cell("`wave_case(; N = 16, T = 25)`", 5, SZ)),
    q(RD, "2.29–2.89", "W16/summary.csv", long(:spline), seed_range(:rstd_after),
        cell("`wave_case(; N = 16, T = 25)`", 6, SZ)),
    q(RD, "outside", "W144/summary.csv", long(:spline), :class,
        cell("`wave_case(; N = 144, T = 25)`", 2, SZ)),
    q(RD, "4–88", "W144/summary.csv", long(:spline), seed_range(:outside),
        cell("`wave_case(; N = 144, T = 25)`", 3, SZ)),
    q(RD, "8–386", "W144/summary.csv", long(:spline), seed_range(:max_v),
        cell("`wave_case(; N = 144, T = 25)`", 4, SZ)),
    q(RD, "39–62", "W144/summary.csv", long(:spline), seed_range(:empty_after),
        cell("`wave_case(; N = 144, T = 25)`", 5, SZ)),
    q(RD, "1.25–1.51", "W144/summary.csv", long(:spline), seed_range(:rstd_after),
        cell("`wave_case(; N = 144, T = 25)`", 6, SZ)),
    q(RD, "0.00–0.80", "W144/summary.csv", long(:spline), seed_range(:momentum),
        cell("`wave_case(; N = 144, T = 25)`", 7, SZ)),
    q(RD, "8–386", "W144/summary.csv", long(:spline), seed_range(:max_v), section(SZ)),
    q(RD, "0.00–0.80", "W144/summary.csv", long(:spline), seed_range(:momentum),
        section(SZ)),
    # the remapping page: the checkerboard
    q(RM, "outside", "C/summary.csv", board(:gauge), :class, cell("gauge rezoning", 2, CB)),
    q(RM, "1", "C/summary.csv", board(:gauge), :outside, cell("gauge rezoning", 3, CB)),
    q(RM, "0", "C/summary.csv", board(:gauge), :hole_weight, cell("gauge rezoning", 4, CB)),
    q(RM, "32", "C/summary.csv", board(:gauge),
        :empty_after, cell("gauge rezoning", 5, CB)),
    q(RM, "1.02", "C/summary.csv", board(:gauge),
        :rstd_after, cell("gauge rezoning", 6, CB)),
    q(RM, "1.022–1.042", "C/summary.csv", board(:gauge), seed_range(:rstd_after),
        cell("gauge rezoning", 6, CB)),
    q(RM, "<1e-10", "C/summary.csv", board(:gauge), :weight, cell("gauge rezoning", 7, CB)),
    [q(RM, quoted, "C/summary.csv", board(:transport, variant), column,
         cell("transport, $variant density", index, CB))
     for variant in (:positive, :represented)
     for (index, quoted, column) in ((2, "pass", :class), (3, "0", :outside),
        (4, "0", :hole_weight), (5, "32", :empty_after), (6, "1.02", :rstd_after),
        (6, "1.011–1.037", seed_range(:rstd_after)), (7, "0.0158", :weight))]...,
    q(RM, "1.01", "C/summary.csv", board(:gauge), :max_v, section(CB)),
    q(RM, "0.0158", "C/summary.csv", board(:transport), :weight, section(CB)),
    # the remapping page: the long run
    q(RM, "pass", "W900/summary.csv", long(:gauge), :class, cell("gauge rezoning", 2, LR)),
    q(RM, "0", "W900/summary.csv", long(:gauge), :outside, cell("gauge rezoning", 3, LR)),
    q(RM, "29", "W900/summary.csv", long(:gauge),
        :empty_after, cell("gauge rezoning", 4, LR)),
    q(RM, "29–32", "W900/summary.csv", long(:gauge), seed_range(:empty_after),
        cell("gauge rezoning", 4, LR)),
    q(RM, "0.826", "W900/summary.csv", long(:gauge), :rstd_after,
        cell("gauge rezoning", 5, LR)),
    q(RM, "0.826–0.860", "W900/summary.csv", long(:gauge), seed_range(:rstd_after),
        cell("gauge rezoning", 5, LR)),
    q(RM, "13", "W900/summary.csv", long(:gauge), :window_empty_after,
        cell("gauge rezoning", 6, LR)),
    q(RM, "13–17", "W900/summary.csv", long(:gauge), seed_range(:window_empty_after),
        cell("gauge rezoning", 6, LR)),
    q(RM, "0.5585", "W900/summary.csv", long(:gauge), :window_rstd_after,
        cell("gauge rezoning", 7, LR)),
    q(RM, "0.559–0.572", "W900/summary.csv", long(:gauge), seed_range(:window_rstd_after),
        cell("gauge rezoning", 7, LR)),
    q(RM, "<1e-10", "W900/summary.csv", long(:gauge),
        :weight, cell("gauge rezoning", 8, LR)),
    q(RM, "1", "W900/summary.csv", long(:gauge), :failing_seeds, section(LR)),
    [q(RM, quoted, "W900/summary.csv", long(:transport, variant), column,
         cell("transport, $variant density", index, LR))
     for (variant, cells) in (
        (:positive,
        ((2, "pass", :class), (3, "0", :outside), (4, "8", :empty_after),
            (4, "4–8", seed_range(:empty_after)), (5, "0.611", :rstd_after),
            (5, "0.608–0.630", seed_range(:rstd_after)), (6, "0", :window_empty_after),
            (6, "0–0", seed_range(:window_empty_after)), (7, "0.389", :window_rstd_after),
            (7, "0.389–0.410", seed_range(:window_rstd_after)), (8, "0.195", :weight))),
        (:represented,
        ((2, "evenness", :class), (3, "0", :outside), (4, "32", :empty_after),
            (4, "29–32", seed_range(:empty_after)), (5, "0.864", :rstd_after),
            (5, "0.856–0.881", seed_range(:rstd_after)), (6, "15", :window_empty_after),
            (6, "11–15", seed_range(:window_empty_after)), (7, "0.573", :window_rstd_after),
            (7, "0.573–0.585", seed_range(:window_rstd_after)), (8, "0.00744", :weight))))
     for (index, quoted, column) in cells]...,
    q(RM, "0.195", "W900/summary.csv", long(:transport), :weight, section(LR)),
    # the sliced page
    [q(SL, quoted, "C/summary.csv", board(:sliced), column, cell("after", index, CB))
     for (index, quoted, column) in ((2, "outside", :class), (3, "17", :outside),
        (4, "1.05", :max_v), (5, "0.1893", :hole_weight),
        (5, "0.189–0.240", seed_range(:hole_weight)), (6, "1", :empty_after),
        (6, "0–1", seed_range(:empty_after)), (7, "0.60574", :rstd_after),
        (7, "0.54–0.66", seed_range(:rstd_after)))]...,
    q(SL, "0.1893", "C/summary.csv", board(:sliced), :hole_weight, section(CB)),
    q(SL, "17", "C/summary.csv", board(:sliced), :outside, section(CB)),
    [q(SL, quoted, "W900/summary.csv", long(:sliced), column, cell("after", index, LR))
     for (index, quoted, column) in ((2, "pass", :class), (3, "0", :outside),
        (3, "0–0", seed_range(:outside)), (4, "2.88", :max_v), (5, "9", :empty_after),
        (5, "4–10", seed_range(:empty_after)), (6, "0.558", :rstd_after),
        (6, "0.535–0.561", seed_range(:rstd_after)), (7, "1", :window_empty_after),
        (7, "0–1", seed_range(:window_empty_after)), (8, "0.359", :window_rstd_after),
        (8, "0.325–0.380", seed_range(:window_rstd_after)))]...,
    q(SL, "2.88", "W900/summary.csv", long(:sliced), :max_v, section(LR)),
    q(SL, "9", "W900/summary.csv", long(:sliced), :empty_after, section(LR)),
    # standard.md: family P at its default points, from the table of the runs
    [q(ST, quoted, "P/P.csv", p1(key), column, cell(label, index, P1T))
     for (label, key, cells) in (
        ("kick–drift projection", :projection,
        ((2, "outside", :class), (3, "0.00250", :rate_window), (4, "0", :outside_first))),
        ("non-separable stages", :nonseparable,
        ((2, "outside", :class), (3, "0.0959", :rate_window), (4, "0", :outside_first))),
        ("spline-projection redistribution", :spline,
        ((2, "throws", :class), (2, "40", :failed_at))),
        ("gauge rezoning", :gauge,
        ((2, "outside", :class), (3, "0.0981", :rate_window), (4, "10", :outside_first))),
        ("sliced redistribution", :sliced,
        ((2, "outside", :class), (3, "0.0287", :rate_window), (4, "240", :outside_first))),
        ("`:grid_lumped`", :grid_lumped,
        ((2, "growth", :class), (3, "-0.106", :rate_window), (4, "0", :outside_first))))
     for (index, quoted, column) in cells]...,
    [q(ST, quoted, "P/P.csv", p2(key), column, cell(label, index, P2T))
     for (label, key, cells) in (
        ("kick–drift projection", :projection,
        ((2, "throws", :class), (2, "50", :failed_at))),
        ("non-separable stages", :nonseparable,
        ((2, "throws", :class), (2, "50", :failed_at))),
        ("gauge rezoning", :gauge,
        ((2, "outside", :class), (3, "0.0459", :rate_window), (4, "5", :outside_first))),
        ("sliced redistribution", :sliced,
        ((2, "outside", :class), (3, "0.087", :rate_window), (4, "0", :outside_first))),
        ("`:grid_lumped`", :grid_lumped,
        ((2, "growth", :class), (3, "0.042505", :rate_window), (4, "0", :outside_first))))
     for (index, quoted, column) in cells]...,
    q(ST, "0.2593", "P/P.csv", p1(:projection), :rate_window_reference, section(P1T)),
    q(ST, "0.0981", "P/P.csv", p1(:gauge), :rate_window, section(P1T)),
    q(ST, "-0.0161", "P/P.csv",
        (; family = :P1, key = :gauge, loader = :sample, N = 900, seed = 1),
        :rate_window_reference, section(P1T)),
    q(ST, "-0.036–0.005", "P/summary.csv",
        (; family = :P1, key = :gauge, loader = :sample),
        seed_range(:rate_window), section(P1T)),
    q(ST, "-0.076–0.000", "P/summary.csv",
        (; family = :P1, key = :sliced, loader = :sample),
        seed_range(:rate_window), section(P1T)),
    q(ST, "0.158", "P/P.csv", p2(:projection), :rate_window_reference, section(P1T)),
    # standard.md: the cost of one remap at T = 5, seed 0, V = 3, one run each
    [q(ST, quoted, "cost/W.csv", cost(key, N), quoted in ("throws",) ? :class : :time,
         cell(label, index, CT))
     for (label, key, cells) in (
        ("kick–drift projection", :projection, ("10", "14", "26", "29")),
        ("non-separable stages", :nonseparable, ("0.061", "0.26", "0.90", "1.1")),
        ("spline-projection redistribution", :spline, ("0.034", "14", "2.9e2", "throws")),
        ("gauge rezoning", :gauge, ("throws", "0.017", "0.059", "0.032")),
        ("canonical transport", :transport, ("1.2e-5", "2.8e-5", "5.4e-5", "8.1e-5")),
        ("sliced redistribution", :sliced, ("3.5e-5", "0.0022", "0.059", "0.096")))
     for (index, N, quoted) in zip(2:5, (16, 144, 576, 900), cells)]...,
    # the comparison: the classes of the sliced redistribution at the default points
    [q(CO, quoted, table, (; key = :sliced, selector...), :class,
         cell("sliced redistribution", index, CMP))
     for (index, quoted, table, selector) in (
        (2, "pass", "W900/summary.csv", (; variant = :positive, T = 25.0, V = 3.0)),
        (3, "outside", "C/summary.csv", (; variant = :positive, k = 2)),
        (4, "outside", "E/summary.csv", (; N = 144, deformed = false)),
        (5, "pass", "S/summary.csv", (; name = :S1, N = 144, V = 4.0)),
        (6, "outside", "S/summary.csv", (; name = :S2, N = 144)),
        (7, "pass", "S/summary.csv", (; name = :S3, N = 144)),
        (8, "outside", "S/summary.csv", (; name = :S4, N = 144, V = 3.5)),
        (9, "outside", "P/summary.csv", (; family = :P1, loader = :lattice, N = 900)),
        (10, "outside", "P/summary.csv", (; family = :P2, N = 10000)))]...]

# The cells of the pages whose value at the default seed moves at its digits under the
# perturbation of the quoting rule, or between Julia 1.13 and 1.14: `(page, row label, the line
# after which the table starts, column)`. Each such cell holds only the range over the seeds.
const RANGE_ONLY = [
    (PR, "kick–drift, positive", CB, :rstd_after),
    [(PR, "kick–drift, positive", LR, c)
     for c in (:outside, :empty_after, :rstd_after, :window_empty_after, :window_rstd_after,
        :objective_ratio, :max_v)]...,
    [(RD, "`wave_case(; N = 16, T = 25)`", SZ, c)
     for c in (:outside, :max_v, :empty_after, :rstd_after)]...,
    [(RD, "`wave_case(; N = 144, T = 25)`", SZ, c)
     for c in (:outside, :max_v, :empty_after, :rstd_after, :momentum)]...]

"""
    QUOTED_CASES

The values before the remap that the pages quote: `(page, quoted, case, field, at)`, with `case`
`:wave` for `wave_case(; N = 900, T = 25)` or `:hole` for `hole_case(; k = 2)`, `field` a
field of `case_evenness(case, case.markers)`, `window.` for a field of its window, and `at` the
`section` of the page that quotes it.
"""
const ST_LR = "## [The long run in an electric field](@id standard-long-time)"
const ST_CB = "## [The checkerboard](@id standard-checkerboard)"
const QUOTED_CASES = [
    [(page, quoted, case, field, at)
     for page in (PR, RM, SL)
     for (quoted, case, field, at) in (
        ("31", :wave, "empty", section(LR)),
        ("0.850", :wave, "rstd", section(LR)),
        ("14", :wave, "window.empty", section(LR)),
        ("0.598", :wave, "window.rstd", section(LR)),
        ("32", :hole, "empty", section(CB)),
        ("1.06", :hole, "rstd", section(CB)))]...,
    (ST, "31", :wave, "empty", section(ST_LR)),
    (ST, "0.850", :wave, "rstd", section(ST_LR)),
    (ST, "14", :wave, "window.empty", section(ST_LR)),
    (ST, "0.598", :wave, "window.rstd", section(ST_LR)),
    (ST, "32", :hole, "empty", section(ST_CB)),
    (ST, "1.06", :hole, "rstd", section(ST_CB))]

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
    @test !quoted_ok(:rstd_after, 0.18658, "0.187") && quoted_ok(:time, 0.18658, "0.187")
    @test !quoted_ok(:time, 0.188, "0.187") && quoted_ok(:rstd_after, 0.1867, "0.187")
    @test !agrees(0.188, "0.187") && agrees(0.3, "0.18–0.38")
    @test quoted_unit("7.54e-6") ≈ 1e-8 && quoted_unit("175") == 1
    # the width 0.2746 has its second significant digit in the second decimal
    @test range_decimals(0.5430, 0.8176, false) == 2 &&
          range_decimals(0.33, 0.39, false) == 3
    @test range_decimals(211, 236, true) == 0 && range_decimals(33.0, 74.7, false) == 0
    @test tokens("0.1866 (0.187–0.251)") == ["0.1866", "0.187–0.251"]
    @test tokens("`throws` at step 80") == ["throws", "80"]
    @test tokens("below ``10^{-10}``") == ["<1e-10"]
    @test tokens("``7.5 \\cdot 10^{-6}``") == ["7.5e-6"]
    @test tokens("deviation is 1.06. Next is 0.598.") == ["1.06", "0.598"]
    @test tokens("Julia 1.13.4") == String[]
end

@testset "section extraction and paraphrased prose" begin
    lf = """
    # Title

    ## [The checkerboard](@id cb)

    Before remapping, 32 cells are empty (rstd 1.06).

    ```@example
    ## comment inside code block does not split section
    x = 1
    ```

    ### Detail subsection

    The subsection reports 0.1893 weight in the hole.

    ## The long run

    A different section quotes 2.88.
    """
    crlf = replace(lf, "\n" => "\r\n")
    @test extract_section(crlf, "## The checkerboard") ==
          extract_section(lf, "## The checkerboard")

    cb = extract_section(lf, "## The checkerboard")
    @test cb !== nothing
    # Paraphrased wording keeping the numeric tokens passes; nested ### is included
    @test "32" in tokens(cb) && "1.06" in tokens(cb) && "0.1893" in tokens(cb)
    # Next ## section terminates extraction; missing or drifted numbers fail
    @test !("2.88" in tokens(cb))
    @test !("33" in tokens(cb)) && !("1.07" in tokens(cb))

    paraphrased = replace(lf,
        "Before remapping, 32 cells are empty (rstd 1.06)." => "Prior to redistribution, the grid leaves 32 empty boxes with deviation 1.06.")
    @test "32" in tokens(extract_section(paraphrased, "## The checkerboard"))
    @test "1.06" in tokens(extract_section(paraphrased, "## The checkerboard"))

    drifted = replace(lf, "1.06" => "1.12")
    @test !("1.06" in tokens(extract_section(drifted, "## The checkerboard")))

    sub = extract_section(lf, "### Detail subsection")
    @test sub !== nothing && "0.1893" in tokens(sub) && !("32" in tokens(sub)) &&
          !("2.88" in tokens(sub))
    @test extract_section(lf, "## Missing section") === nothing
    @test_throws r"^ArgumentError: section heading must start with `#` marks" extract_section(
        lf, "No hashes")
end

@testset "every quoted number agrees with its committed table" begin
    @test Set(e.page for e in QUOTED) == Set(PAGES)
    for e in QUOTED
        v = table_value(e)
        @test holds(e.page, e.quoted, e.at)
        if e.column === :class
            @test v == e.quoted
        elseif e.column isa Tuple
            lo, hi = split(e.quoted, '–')
            @test agrees(v[1], lo) && agrees(v[2], hi)
            d = range_decimals(v[1], v[2], e.column in seed_range.(COUNT_COLUMNS))
            @test decimals(lo) == decimals(hi) == d
        elseif startswith(e.quoted, "<")
            @test abs(v) < parse(Float64, e.quoted[2:end])
        else
            @test quoted_ok(e.column, v, e.quoted)
        end
    end
end

@testset "each table row that quotes the benchmark holds exactly its entries" begin
    # the rows that the entries of `QUOTED` name, each cell with the entries at it in order, so
    # that a row holds no number and no class that `QUOTED` does not check
    rows = unique((e.page, e.at.label, e.at.after)
    for e in QUOTED if e.at isa NamedTuple)
    for (page, label, after) in rows
        row = table_row(page, label, after)
        @test row !== nothing
        row === nothing && continue
        for index in 2:length(row)
            at = cell(label, index, after)
            @test tokens(row[index]) ==
                  [e.quoted for e in QUOTED if e.page == page && e.at == at]
        end
    end
end

@testset "a cell that moves under the perturbation holds only the range over the seeds" begin
    for (page, label, after, column) in RANGE_ONLY
        in_row(e) = e.at isa NamedTuple && e.page == page && e.at.label == label &&
                    e.at.after == after
        ranges = filter(e -> in_row(e) && e.column == seed_range(column), QUOTED)
        @test length(ranges) == 1
        @test !any(e -> in_row(e) && e.column === column, QUOTED)
        isempty(ranges) && continue
        @test table_row(page, label, after)[ranges[1].at.index] == ranges[1].quoted
    end
end

@testset "every value before the remap agrees with its case" begin
    cases = (wave = wave_case(; N = 900, T = 25), hole = hole_case(; k = 2))
    evenness = Dict(name => case_evenness(c, c.markers) for (name, c) in pairs(cases))
    for (page, quoted, case, field, at) in QUOTED_CASES
        ev = evenness[case]
        x = startswith(field, "window.") ? getproperty(ev.window, Symbol(field[8:end])) :
            getproperty(ev, Symbol(field))
        @test quoted_ok(Symbol(field), x, quoted)
        @test holds(page, quoted, at)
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

function committed_table_files(dir)
    files = String[]
    for (root, _, names) in walkdir(dir)
        for name in names
            rel = join(splitpath(relpath(joinpath(root, name), dir)), "/")
            startswith(rel, "P_long/") && continue
            push!(files, rel)
        end
    end
    sort!(files)
end

@testset "the committed tables directory holds only TABLE_NAMES" begin
    @test committed_table_files(ASSETS) == sort(collect(TABLE_NAMES))
    mktempdir() do tmp
        for name in TABLE_NAMES
            p = joinpath(tmp, name)
            mkpath(dirname(p))
            write(p, "")
        end
        # Files under P_long/ are ignored by the TABLE_NAMES filter
        for extra in ("P_long/long_run.csv", "P_long/sub/metrics.csv")
            p = joinpath(tmp, extra)
            mkpath(dirname(p))
            write(p, "")
        end
        @test committed_table_files(tmp) == sort(collect(TABLE_NAMES))
        # Any stray file outside P_long/ (including similarly named directories) is detected
        for stray in ("stray.csv", "W16/extra.csv", "P_long_extra/a.csv")
            p = joinpath(tmp, stray)
            mkpath(dirname(p))
            write(p, "")
            @test committed_table_files(tmp) != sort(collect(TABLE_NAMES))
            rm(p)
        end
    end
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
    # the sentence may break across lines of the page, and every run that a page names is the
    # run of the tables
    for page in PAGES
        text = squash(TEXT[page])
        @test occursin(
            "the run of $(r.date), Julia $(r.julia), ParticleRemapping $(r.package)", text)
        @test all(m -> m[1] == r.date, eachmatch(r"the run of (\d{4}-\d\d-\d\d)", text))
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

# The rows of the table of `T_b` from `W144/tb.csv`, its cells at each box and seed set: first
# the rung `T_b` (`—` where `tb.csv` gives none), then per rung every failing key with its
# class (`—` where no key fails).
function tb_rows()
    boxes = vec(collect(Iterators.product(("0", "0:4"), B.BOXES)))
    tb = map(boxes) do (seeds, V)
        t = only(unique(l[:T_b] for l in select_lines("W144/tb.csv", (; V, seeds))))
        isempty(t) ? "—" : fmtnum(t)
    end
    rungs = map(STANDARD_LADDERS.W.T) do T
        cells = map(boxes) do (seeds, V)
            failing = split(select_line("W144/tb.csv", (; V, seeds, T))[:failing])
            isempty(failing) ? "—" :
            join(("$(KEY_NAMES[Symbol(k)]) `$c`" for (k, c) in split.(failing, ':')), ", ")
        end
        row(["$(fmtnum(T))"; cells])
    end
    [row(["``T_b``"; tb]); collect(rungs)]
end

# The rungs of `W144/tb.csv` on the box `V` and the seed set `seeds` that fail below and above
# its `T_b`, in the order of the ladder.
function tb_failing_sides(V, seeds)
    ls = select_lines("W144/tb.csv", (; V, seeds))
    tb = parse(Float64, only(unique(l[:T_b] for l in ls)))
    failing(side) = [fmtnum(l[:T])
                     for l in ls
                     if side(parse(Float64, l[:T]), tb) && !isempty(l[:failing])]
    (failing(<), failing(>))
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
    # the table of T_b opens with the row of T_b, before the rows of the rungs
    @test startswith(first(tb_rows()), "| ``T_b`` |")
    @test length(tb_rows()) == 1 + length(STANDARD_LADDERS.W.T)
    # the rungs that pass are no failing rungs: on V = 3 with seed 0, the table of the page
    # fails only at 0, 1.25 and 10, below T_b = 25
    @test tb_failing_sides(3.0, "0") == (["0", "1.25", "10"], String[])
    # the T_b section names all four boxes with no T_b on seeds 0–4 and states that no T_b
    # qualifies across seeds 0–4, checked on LF and CRLF line ends
    no_tb = [(V, seeds)
             for (seeds, V) in Iterators.product(("0", "0:4"), B.BOXES)
             if all(l -> isempty(l[:T_b]), select_lines("W144/tb.csv", (; V, seeds)))]
    @test no_tb == [(2.5, "0:4"), (3.0, "0:4"), (3.5, "0:4"), (4.0, "0:4")]
    lf = replace(TEXT[ST], "\r\n" => "\n")
    crlf = replace(lf, "\n" => "\r\n")
    @test !occursin('\r', lf) && count("\r\n", crlf) == count('\n', lf) > 0
    tb_heading = "### The rung ``T_b`` of the basic example"
    tb_lf = extract_section(lf, tb_heading)
    tb_crlf = extract_section(crlf, tb_heading)
    @test tb_lf !== nothing && tb_crlf == tb_lf
    prose_lines = filter(l -> !startswith(l, "|") && !startswith(l, "#"), split(tb_lf, '\n'))
    tb_prose = join(prose_lines, "\n")
    tb_flat = squash(tb_prose)
    box_regex(V) = Regex("V\\s*=\\s*" * replace(fmtnum(V), "." => "\\.") *
                         "(?![\\d]|\\.\\d)")
    @test occursin(box_regex(4.0), "On V = 4.")
    @test occursin(box_regex(2.5), "On V = 2.5.")
    @test !occursin(box_regex(4.0), "On V = 4.5")
    @test !occursin(box_regex(4.0), "On V = 40")
    for (V, _) in no_tb
        @test occursin(box_regex(V), tb_flat)
    end
    @test occursin(r"no\s+``T_b``|no\s+rung\s+qualifies"i, tb_flat)
    @test occursin(r"0\s*(?:to|–|-)\s*4", tb_flat)
end

@testset "the pages state conditions, not a ranking" begin
    for page in PAGES
        @test !occursin(r"\b(best|winner|outperforms?|superior)\b"i, TEXT[page])
    end
end

# The page *One example, every method*: every construction of `STANDARD_METHODS` on the case
# `wave_case(; N = 144, T = 5)`, the spline-projection redistribution on 16 markers, with the
# summary line of each case from the committed tables.
basic_size(key) = key === :spline ? 16 : 144
function basic_line(key, variant = :positive; N = basic_size(key))
    select_line("W$N/summary.csv", (; key, variant, N, T = 5.0, V = 3.0))
end

# A single value of the basic page: three significant digits, and more where three would leave
# the value within a tenth of a unit of its last digit from a rounding boundary.
function basic_quote(x)
    x == 0 && return "0"
    for digits in 3:8
        q = @sprintf("%.*f", max(0, digits - 1 - floor(Int, log10(abs(x)))), x)
        clear_of_boundary(x, q) && return q
    end
    error("no quote of $x clear of a rounding boundary")
end

# A range over the seeds of the basic page, with the decimals of `range_decimals`.
function basic_range(lo, hi)
    d = range_decimals(lo, hi, false)
    @sprintf("%.*f", d, lo) * "–" * @sprintf("%.*f", d, hi)
end

# The row of the table of the measures for the construction `key`.
function basic_row(key)
    l = basic_line(key)
    value(c) = parse(Float64, l[c])
    quoted(c) = basic_quote(value(c)) * " (" *
                basic_range(value(Symbol(c, :_min)), value(Symbol(c, :_max))) * ")"
    row([KEY_NAMES[key], string(basic_size(key)), "`$(l[:class])`",
        "$(l[:failing_seeds]) of $(l[:runs])", l[:outside], quoted(:max_v),
        quoted(:rstd_after)])
end

# The sections of a page at its `##` headings, its text cut at `\r?\n`: the anchor of each
# heading (`""` for a heading without one) and the lines below it.
function page_sections(text)
    sections = Pair{String, Vector{String}}[]
    for l in split(text, r"\r?\n")
        if startswith(l, "## ")
            m = match(r"\(@id ([\w-]+)\)", l)
            push!(sections, (m === nothing ? "" : String(m[1])) => String[])
        elseif !isempty(sections)
            push!(last(sections[end]), l)
        end
    end
    sections
end

# The rows of the table in `lines`, after the line that aligns its columns.
function table_lines(lines)
    i = findfirst(startswith("|:--"), lines)
    i === nothing && return String[]
    stop = findnext(!startswith("| "), lines, i + 1)
    lines[(i + 1):(stop === nothing ? end : stop - 1)]
end

# The overview of each chapter and the sections of the basic page that its example links to.
const BASIC_OVERVIEWS = (
    projection = "projection-index", nonseparable = "projection-index",
    spline = "redistribution-overview", gauge = "remap-overview",
    transport = "remap-overview", sliced = "sliced-overview")
const BASIC_LINKS = ("projection/index.md" => ["basic-projection"],
    "redistribution/index.md" => ["basic-spline"],
    "remapping/index.md" => ["basic-gauge", "basic-transport"],
    "sliced/index.md" => ["basic-sliced"])

@testset "the basic page follows the committed tables" begin
    page = read(joinpath(DOCS, "basic.md"), String)
    lf = replace(page, "\r\n" => "\n")
    crlf = replace(lf, "\n" => "\r\n")
    @test !occursin('\r', lf) && count("\r\n", crlf) == count('\n', lf) > 0
    @test page_sections(crlf) == page_sections(lf)
    # on V = 3, seed 0 gives T_b = 25 and passes at T = 5; on seeds 0 to 4 no box has a T_b,
    # and T = 5 is the unique rung on V = 3 with the fewest failing constructions
    tb0 = only(unique(l[:T_b]
    for l in select_lines("W144/tb.csv", (; V = 3.0, seeds = "0"))))
    @test tb0 == "25.0"
    @test all(
        V -> all(l -> isempty(l[:T_b]), select_lines("W144/tb.csv", (; V, seeds = "0:4"))),
        B.BOXES)
    rungs_v3 = select_lines("W144/tb.csv", (; V = 3.0, seeds = "0:4"))
    counts_v3 = [length(split(l[:failing])) for l in rungs_v3]
    fewest = [rungs_v3[i]
              for i in eachindex(counts_v3) if counts_v3[i] == minimum(counts_v3)]
    @test length(fewest) == 1
    basic_T = parse(Float64, only(fewest)[:T])
    @test basic_T == 5.0
    @test isempty(select_line("W144/tb.csv", (; V = 3.0, seeds = "0", T = basic_T))[:failing])
    only_fail = only(split(only(fewest)[:failing]))
    fail_key = Symbol(first(split(only_fail, ':')))
    @test fail_key === :nonseparable
    fail_line = basic_line(fail_key)
    @test fail_line[:class] == "pass"
    fail_seeds = "$(fail_line[:failing_seeds]) of $(fail_line[:runs])"
    @test fail_seeds == "3 of 5"
    run = run_of(TABLES["W144/summary.csv"].head)
    # the spline-projection redistribution on the rung T = 5: the sizes of the wave ladder where
    # it passes, and its line at 144 markers
    spline_class(n) = basic_line(:spline; N = n)[:class]
    passing = filter(n -> spline_class(n) == "pass", collect(STANDARD_LADDERS.W.N))
    @test maximum(passing) == basic_size(:spline)
    l144 = basic_line(:spline; N = 144)
    @test l144[:class] != "pass"
    # the constructions with the represented density
    represented = [basic_line(k, :represented) for k in (:projection, :nonseparable)]
    @test all(l -> l[:class] == "throws", represented)
    fails = only(unique("$(l[:failing_seeds]) of $(l[:runs])" for l in represented))
    for text in (lf, crlf)
        flat = squash(text)
        sections = page_sections(text)
        lines = split(text, r"\r?\n")
        # the case and the rung T = 5 (section-scoped factual and numeric token checks)
        case_sec = extract_section(text, "## The case")
        @test case_sec !== nothing
        case_flat = squash(case_sec)
        @test occursin("T = $(fmtnum(basic_T))", case_flat)
        @test occursin("T_b = $(fmtnum(tb0))", case_flat)
        @test occursin(fail_seeds, case_flat)
        @test occursin(KEY_NAMES[fail_key], case_flat)
        @test occursin("V = 3", case_flat)
        # each case of the page is bound once, to the size of its construction at basic_T
        cases = Dict{String, Tuple{Int, Float64}}()
        for l in lines
            m = match(r"^(\w+) = wave_case\(; N = (\d+), T = ([\d.]+)\)$", l)
            m === nothing && continue
            @test !haskey(cases, m[1])
            cases[m[1]] = (parse(Int, m[2]), parse(Float64, m[3]))
        end
        # one section per construction, in the order of STANDARD_METHODS
        anchors = [a for (a, _) in sections if startswith(a, "basic-")]
        @test anchors == ["basic-$k" for k in STANDARD_METHODS]
        for key in STANDARD_METHODS
            i = findfirst(s -> first(s) == "basic-$key", sections)
            i === nothing && continue
            s = join(last(sections[i]), "\n")
            @test count("case_method(:$key,", s) == 1
            @test count("animate_stages(\"basic-$key.mp4\"", s) == 1
            @test count(
                "<video src=\"./basic-$key.mp4\" controls loop muted playsinline " *
                "style=\"width:100%\"></video>",
                s) == 1
            @test occursin("(@ref $(BASIC_OVERVIEWS[key]))", s)
            m = match(Regex("case_method\\(:$key, (\\w+)\\)"), s)
            m === nothing && continue
            c = m[1]
            @test get(cases, c, nothing) == (basic_size(key), basic_T)
            @test occursin("remap(method, $c.markers)", s)
            @test occursin("plot_remap($c.markers, result.markers;", s)
            @test occursin("remap_frames(method, $c.markers, result)", s)
        end
        # every figure and video of the page draws the positions on [−π, π)
        periods = [m[1] for m in eachmatch(r"period = (\([^)]*\))", text)]
        @test length(periods) == 1 + 2 * length(STANDARD_METHODS)
        @test all(==("(-π, π)"), periods)
        # the spline-projection redistribution on 16 markers, and its line at 144
        spline_idx = findfirst(s -> first(s) == "basic-spline", sections)
        @test spline_idx !== nothing
        spline_sec = join(last(sections[spline_idx]), "\n")
        spline_toks = tokens(spline_sec)
        @test string(basic_size(:spline)) in spline_toks
        @test "144" in spline_toks
        @test l144[:outside] in spline_toks
        @test occursin("$(l144[:failing_seeds]) of $(l144[:runs])", squash(spline_sec))
        # the density
        @test occursin("represented density", case_flat)
        @test occursin(fails, case_flat)
        # the table of the measures, row for row, and the run that it comes from
        i = findfirst(s -> any(startswith("| construction |"), last(s)), sections)
        @test i !== nothing
        i === nothing && continue
        @test table_lines(last(sections[i])) == [basic_row(k) for k in STANDARD_METHODS]
        @test occursin(
            "from the run of $(run.date), Julia $(run.julia), ParticleRemapping " *
            "$(run.package) and VlasovMethods $(run.vlasov)",
            flat)
        @test all(m -> m[1] == run.date, eachmatch(r"the run of (\d{4}-\d\d-\d\d)", flat))
        @test !occursin(r"\b(best|winner|outperforms?|superior)\b"i, text)
    end
    # each quote of the table agrees with its column by the quoting rule of the manual
    for key in STANDARD_METHODS, c in (:max_v, :rstd_after)

        l = basic_line(key)
        x, lo, hi = (parse(Float64, l[s]) for s in (c, Symbol(c, :_min), Symbol(c, :_max)))
        @test quoted_ok(c, x, basic_quote(x))
        qlo, qhi = split(basic_range(lo, hi), '–')
        @test agrees(lo, qlo) && agrees(hi, qhi)
    end
    # `docs/make.jl` and the overviews with LF and with CRLF line ends
    function lf_crlf(file)
        lf = replace(read(file, String), "\r\n" => "\n")
        (lf, replace(lf, "\n" => "\r\n"))
    end
    # the page follows the standard experiments in Foundations
    for text in lf_crlf(joinpath(DOCS, "..", "make.jl"))
        make = split(text, r"\r?\n")
        i = findfirst(l -> occursin("\"Standard experiments\" => \"standard.md\"", l), make)
        @test strip(make[i + 1]) == "\"One example, every method\" => \"basic.md\""
        @test count(l -> occursin("\"basic.md\"", l), make) == 1
    end
    # each overview links to its sections once, between its example heading and its first
    # example block, and to no other section of the page
    for (overview, links) in BASIC_LINKS, text in lf_crlf(joinpath(DOCS, overview))

        lines = split(text, r"\r?\n")
        h = findfirst(l -> startswith(l, "## ") && occursin("Example", l), lines)
        e = findnext(startswith("```@example"), lines, h)
        region = join(lines[h:e], "\n")
        @test [m[1] for m in eachmatch(r"@ref (basic-[\w-]+)\)", region)] == links
        @test [m[1] for m in eachmatch(r"@ref (basic-[\w-]+)\)", text)] == links
    end
end

@testset "the throws of the gauge rezoning name an empty node" begin
    # none of the benchmark pages cite bare legacy K-codes or the retired KNOWN_ISSUES.md file
    for page in PAGES
        @test !occursin(r"\bK\d+\b", TEXT[page])
        @test !occursin("KNOWN_ISSUES.md", TEXT[page])
    end
    # the size at which the failure map of W gives the gauge rezoning the class `throws`, and
    # both pages name the size and the empty node
    gauge_class(n) = select_line("W$n/failure_map.csv",
        (; key = :gauge, variant = "positive", case = "N=$n V=3.0", seeds = "0:4"))[:class]
    throws = filter(n -> gauge_class(n) == "throws", collect(STANDARD_LADDERS.W.N))
    @test throws == [16]
    n = only(throws)
    for page in (ST, RM)
        @test occursin("empty node", squash(TEXT[page]))
        @test string(n) in tokens(TEXT[page])
    end
    # the row of the cost table at 16 markers (seed 0, V = 3): the guard of the gauge rezoning
    # refuses a constraint whose node holds no marker
    r = run_case(:gauge, wave_case(; N = 16, T = 5))
    @test r.status === :failure && r.error_class == "ArgumentError"
    message = something(r.error_message, "")
    @test startswith(message, "ArgumentError: the scale of the constraint (k = ")
    @test endswith(message, "of the gauge rezoning is zero")
end

@testset "the spline row at 16 markers that depends on the Julia version is marked" begin
    # the sizes 16 and 144 section on the redistribution page links to the verification page
    # and the known-issues page, and the redistribution verification ledger records K36 (#71)
    sz_sec = extract_section(TEXT[RD], SZ)
    @test sz_sec !== nothing
    sz_flat = squash(sz_sec)
    @test occursin(r"@ref\s+(?:verification-known-issues|rd-verification)\b", sz_flat)
    rd_verif = read(joinpath(DOCS, "verification", "redistribution.md"), String)
    @test occursin(r"\bK36\b", rd_verif)
    @test occursin("#71", rd_verif)
    known_doc = read(joinpath(DOCS, "verification", "known_issues.md"), String)
    @test occursin("https://github.com/michakraus/ParticleRemapping.jl/issues", known_doc)
    @test !occursin("KNOWN_ISSUES.md", known_doc)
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
    # every line has its class compared, and each class of the run agrees with that of the summary
    @test length(classes) == 22
    @test isempty(filter(x -> x[4] != x[5], classes))
    # every line whose fit does not end on its budget has its measures compared
    @test compared == count(v -> !isequal(v, "MAXITERS"), values(code))
end
