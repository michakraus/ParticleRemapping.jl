# Structural, mathematical, benchmark, inventory, and hygiene tests for the
# closing and cross-cutting documentation pages (`docs/src/standard.md`,
# `docs/src/basic.md`, `docs/src/comparison.md`, `docs/src/verification.md`,
# `docs/src/figures.md`), navigation (`docs/make.jl`), and known-issues sync.

using ParticleRemapping
using ForwardDiff
using Printf
using Test

const Markdown = Base.loaded_modules[Base.PkgId(
    Base.UUID("d6f4376e-aef5-505a-96c1-9c027394607a"), "Markdown")]

const CLOSING_REPO = normpath(joinpath(@__DIR__, "..", ".."))
const CLOSING_DOCS = joinpath(CLOSING_REPO, "docs", "src")

const STANDARD_MD = joinpath(CLOSING_DOCS, "standard.md")
const BASIC_MD = joinpath(CLOSING_DOCS, "basic.md")
const COMPARISON_MD = joinpath(CLOSING_DOCS, "comparison.md")
const PREVIOUS_METHODS_MD = joinpath(CLOSING_DOCS, "comparison", "previous_methods.md")
const OPEN_QUESTIONS_MD = joinpath(CLOSING_DOCS, "comparison", "open_questions.md")
const VERIFICATION_MD = joinpath(CLOSING_DOCS, "verification.md")
const DIAGNOSTICS_MD = joinpath(CLOSING_DOCS, "verification", "diagnostics.md")
const FIGURES_MD = joinpath(CLOSING_DOCS, "figures.md")
const BACKGROUND_MD = joinpath(CLOSING_DOCS, "background.md")
const MAKE_JL = joinpath(CLOSING_REPO, "docs", "make.jl")
const RUNTESTS_JL = joinpath(CLOSING_REPO, "test", "runtests.jl")
const REFS_BIB = joinpath(CLOSING_DOCS, "refs.bib")
const KNOWN_ISSUES_ROOT = joinpath(CLOSING_REPO, "KNOWN_ISSUES.md")
const KNOWN_ISSUES_DOC = joinpath(CLOSING_DOCS, "verification", "known_issues.md")
const PLONG_SUMMARY_CSV = joinpath(
    CLOSING_DOCS, "assets", "standard", "P_long", "summary.csv")
const W144_SUMMARY_CSV = joinpath(
    CLOSING_DOCS, "assets", "standard", "W144", "summary.csv")
const W16_SUMMARY_CSV = joinpath(
    CLOSING_DOCS, "assets", "standard", "W16", "summary.csv")

const CLOSING_DOC_MODULES = (
    ParticleRemapping,
    ParticleRemapping.Projection,
    ParticleRemapping.Redistribution,
    ParticleRemapping.Remapping,
    ParticleRemapping.SlicedRedistribution
)

read_lf(path) = replace(read(path, String), "\r\n" => "\n")

function strip_fenced_code(text::AbstractString)
    out = SubString{String}[]
    in_fence = false
    for line in split(text, '\n')
        if startswith(lstrip(line), "```")
            in_fence = !in_fence
            continue
        end
        in_fence || push!(out, line)
    end
    join(out, "\n")
end

function strip_code(text::AbstractString)
    cleaned = strip_fenced_code(text)
    replace(cleaned, r"`[^`\n]+`" => "")
end

function extract_section(text::AbstractString, heading_rx::Regex; level::Int = 2)
    stop_rx = level == 3 ? r"^#{1,3}\s+" : r"^#{1,2}\s+"
    out = SubString{String}[]
    in_fence = false
    collecting = false
    for line in split(text, '\n')
        if startswith(lstrip(line), "```")
            in_fence = !in_fence
            collecting && push!(out, line)
            continue
        end
        if !collecting
            if !in_fence && occursin(heading_rx, line)
                collecting = true
            end
        else
            if !in_fence && occursin(stop_rx, line)
                break
            end
            push!(out, line)
        end
    end
    collecting ? join(out, "\n") : ""
end

function extract_cite_keys(text::AbstractString)
    keys_found = Set{String}()
    cleaned = strip_code(text)
    for m in eachmatch(r"\[([^\]]+)\]\(@cite[a-z]*\*?(?:\s+([^)]+))?\)"i, cleaned)
        raw = m.captures[2] !== nothing ? m.captures[2] : split(m.captures[1], ';')[1]
        for tok in split(raw, ',')
            k = strip(tok)
            !isempty(k) && push!(keys_found, k)
        end
    end
    keys_found
end

function extract_bib_keys(bib_text::AbstractString)
    keys_found = Set{String}()
    for m in eachmatch(r"(?m)^@\w+\s*[\{\(]\s*([^,\s]+)\s*,", bib_text)
        push!(keys_found, strip(m.captures[1]))
    end
    keys_found
end

function all_doc_anchors_and_headings(docs_dir::AbstractString)
    anchors = Set{String}()
    headings = Set{String}()
    for (root, _, files) in walkdir(docs_dir)
        for f in files
            endswith(f, ".md") || continue
            txt = strip_fenced_code(read_lf(joinpath(root, f)))
            for m in eachmatch(r"\(@id\s+([^)\s]+)\)", txt)
                push!(anchors, m.captures[1])
            end
            for line in split(txt, '\n')
                m_h = match(r"^#{1,6}\s+(.+?)\s*$", line)
                m_h === nothing && continue
                raw = strip(m_h.captures[1])
                m_id = match(r"^\[(.+)\]\(@id\s+[^)\s]+\)$", raw)
                push!(headings, m_id === nothing ? raw : strip(m_id.captures[1]))
            end
        end
    end
    (; anchors, headings)
end

function text_after_last_table(sec::AbstractString)
    lines = split(sec, '\n')
    last_tbl = findlast(l -> startswith(lstrip(l), '|'), lines)
    last_tbl === nothing && return ""
    join(lines[(last_tbl + 1):end], "\n")
end

function table_math_pipe_violations(text::AbstractString)
    bad = String[]
    for line in split(text, '\n')
        startswith(lstrip(line), '|') || continue
        for m in eachmatch(r"``[^`\n]+``", line)
            occursin('|', m.match) && push!(bad, m.match)
        end
    end
    bad
end

function binding_documented(spec::AbstractString)
    parts = Symbol.(split(spec, '.'))
    mod = ParticleRemapping
    start_i = parts[1] == :ParticleRemapping ? 2 : 1
    for i in start_i:(length(parts) - 1)
        isdefined(mod, parts[i]) || return (false, false)
        mod = getfield(mod, parts[i])
    end
    sym = parts[end]
    isdefined(mod, sym) || return (false, false)
    val = getfield(mod, sym)
    if haskey(Base.Docs.meta(mod), Base.Docs.Binding(mod, sym))
        return (true, true)
    end
    for m in CLOSING_DOC_MODULES
        if isdefined(m, sym) && getfield(m, sym) === val &&
           haskey(Base.Docs.meta(m), Base.Docs.Binding(m, sym))
            return (true, true)
        end
    end
    if val isa Module
        pm = parentmodule(val)
        if haskey(Base.Docs.meta(pm), Base.Docs.Binding(pm, nameof(val))) ||
           haskey(Base.Docs.meta(val), Base.Docs.Binding(val, nameof(val)))
            return (true, true)
        end
    end
    (true, false)
end

function collect_tables!(out::Vector{Any}, node)
    if node isa Markdown.Table
        push!(out, node)
    elseif node isa AbstractVector
        for item in node
            collect_tables!(out, item)
        end
    elseif node isa Markdown.List
        for item in node.items
            collect_tables!(out, item)
        end
    elseif hasproperty(node, :content)
        collect_tables!(out, getproperty(node, :content))
    end
    out
end

function node_has_unparsed_backticks(node)
    if node isa AbstractString
        return occursin("``", node)
    elseif node isa AbstractVector
        return any(node_has_unparsed_backticks, node)
    elseif node isa Markdown.Bold || node isa Markdown.Italic || node isa Markdown.Link ||
           node isa Markdown.Header
        return node_has_unparsed_backticks(node.text)
    elseif node isa Markdown.Code
        return !occursin('\n', node.code) && occursin("``", node.code)
    elseif node isa Markdown.LaTeX
        return occursin("``", node.formula)
    elseif node isa Markdown.List
        return any(node_has_unparsed_backticks, node.items)
    elseif node isa Markdown.Table
        return any(row -> any(node_has_unparsed_backticks, row), node.rows)
    elseif node isa Markdown.Admonition
        return occursin("``", node.title) || node_has_unparsed_backticks(node.content)
    elseif hasproperty(node, :content)
        return node_has_unparsed_backticks(getproperty(node, :content))
    elseif hasproperty(node, :text)
        return node_has_unparsed_backticks(getproperty(node, :text))
    end
    false
end

function read_summary_csv(path::AbstractString)
    lines = split(read_lf(path), '\n'; keepempty = false)
    head = lines[1]
    cols = Symbol.(split(lines[2], ','))
    rows = [Dict(zip(cols, split(l, ','))) for l in lines[3:end]]
    (; head, rows)
end

function plong_row(plong, case_name::AbstractString, method_name::AbstractString)
    only(filter(r -> r[:case] == case_name && r[:method] == method_name, plong.rows))
end

function plong_extrema(plong, method_name::AbstractString, col::Symbol)
    vals = [parse(Float64, r[col]) for r in plong.rows if r[:method] == method_name]
    extrema(vals)
end

function plong_max_int(plong, method_name::AbstractString, col::Symbol)
    maximum(parse(Int, r[col]) for r in plong.rows if r[:method] == method_name)
end

function w_basic_row(tbl, key::AbstractString)
    only(filter(
        r -> r[:key] == key && r[:variant] == "positive" &&
             parse(Float64, r[:T]) == 5.0 && parse(Float64, r[:V]) == 3.0,
        tbl.rows))
end

function check_quoted_captures(
        text::AbstractString, rx::Regex, expected::Vararg{Float64})
    m = match(rx, text)
    m === nothing && return false
    length(m.captures) == length(expected) || return false
    all(quoted_matches_csv(m.captures[i], expected[i]) for i in eachindex(expected))
end

function check_int_captures(text::AbstractString, rx::Regex, expected::Vararg{Int})
    m = match(rx, text)
    m === nothing && return false
    length(m.captures) == length(expected) || return false
    all(parse(Int, m.captures[i]) == expected[i] for i in eachindex(expected))
end

function parse_quoted_float(s::AbstractString)
    clean = replace(strip(String(s)), '`' => "")
    m_sci = match(r"^(-?\d+(?:\.\d+)?)\s*\\cdot\s*10\^\{(-?\d+)\}$", clean)
    if m_sci !== nothing
        mant = m_sci.captures[1]
        exp_i = parse(Int, m_sci.captures[2])
        decs = occursin('.', mant) ? length(split(mant, '.')[2]) : 0
        return (parse(Float64, "$(mant)e$(exp_i)"), 10.0^(exp_i - decs))
    end
    m_plain = match(r"^(-?\d+(?:\.\d+)?)$", clean)
    if m_plain !== nothing
        num = m_plain.captures[1]
        decs = occursin('.', num) ? length(split(num, '.')[2]) : 0
        return (parse(Float64, num), 10.0^(-decs))
    end
    error("cannot parse quoted number: $(repr(s))")
end

function quoted_matches_csv(quoted::AbstractString, csv_val::Float64)
    qval, unit = parse_quoted_float(quoted)
    abs(csv_val - qval) <= 0.5 * unit * (1 + 1e-9)
end

function count_runtests_groups(path::AbstractString)
    txt = read_lf(path)
    counts = Dict{String, Int}()
    current = nothing
    for line in split(txt, '\n')
        m_grp = match(r"^\s*\"([a-z]+)\"\s*=>\s*\[", line)
        if m_grp !== nothing
            current = String(m_grp.captures[1])
            counts[current] = 0
            continue
        end
        if current !== nothing
            if occursin(r"^\s*\]", line)
                current = nothing
            elseif occursin(r"=>\s*\"[^\"]+\.jl\"", line)
                counts[current] += 1
            end
        end
    end
    counts
end

@testset "Closing and cross-cutting tutorial documentation" begin
    standard_txt = read_lf(STANDARD_MD)
    basic_txt = read_lf(BASIC_MD)
    comparison_txt = read_lf(COMPARISON_MD)
    previous_methods_txt = read_lf(PREVIOUS_METHODS_MD)
    open_questions_txt = read_lf(OPEN_QUESTIONS_MD)
    verification_txt = read_lf(VERIFICATION_MD)
    diagnostics_txt = read_lf(DIAGNOSTICS_MD)
    figures_txt = read_lf(FIGURES_MD)
    make_txt = read_lf(MAKE_JL)
    known_root = read_lf(KNOWN_ISSUES_ROOT)
    known_doc = read_lf(KNOWN_ISSUES_DOC)
    plong = read_summary_csv(PLONG_SUMMARY_CSV)
    w144 = read_summary_csv(W144_SUMMARY_CSV)
    w16 = read_summary_csv(W16_SUMMARY_CSV)

    @testset "Helper verification" begin
        sample = "# Title\n\n## Alpha–Beta\nLine 1.\n```julia\n## not a heading\n```\nLine 2.\n\n### Sub\nSub body.\n\n## Gamma\nRest.\n"
        sec = extract_section(sample, r"^##\s+Alpha–Beta\s*$")
        @test occursin("Line 1.", sec) && occursin("Line 2.", sec) &&
              occursin("Sub body.", sec) && !occursin("Rest.", sec)
        @test strip(extract_section(sample, r"^###\s+Sub\s*$"; level = 3)) == "Sub body."

        @test node_has_unparsed_backticks(Markdown.parse("!!! note \"Bad ``x``\"\n    ok.\n"))
        @test !node_has_unparsed_backticks(Markdown.parse("!!! note \"Good title\"\n    ok ``x``.\n"))
        @test node_has_unparsed_backticks(Markdown.parse("1. Item ``a\n   + b``.\n"))
        @test !node_has_unparsed_backticks(Markdown.parse("1. Item ``a + b``.\n"))

        @test quoted_matches_csv("``8.27 \\cdot 10^{-4}``", 0.0008266055644736558)
        @test !quoted_matches_csv("``8.20 \\cdot 10^{-4}``", 0.0008266055644736558)
        @test quoted_matches_csv("0.102", 0.1019133140889328)
        @test !quoted_matches_csv("0.105", 0.1019133140889328)

        @test !isempty(table_math_pipe_violations("  | col | ``|v|`` |"))
        @test isempty(table_math_pipe_violations("  | col | ``\\lvert v \\rvert`` |"))
        @test strip(text_after_last_table("| a | b |\n|:--|:--|\n| 1 | 2 |\n\nAfter.")) ==
              "After."
    end

    @testset "docs/src/standard.md: physics intuition, reading guide, long-time PIC baseline, and preserved anchors" begin
        for anchor in (
            "standard-experiments",
            "standard-checkerboard",
            "standard-long-time",
            "standard-parameters",
            "standard-test-set",
            "standard-family-p",
            "standard-results",
            "standard-failure-map"
        )
            @test occursin("(@id $anchor)", standard_txt)
        end
        @test occursin(
            "<video src=\"./standard-long-run.mp4\" controls loop muted playsinline style=\"width:100%\"></video>",
            standard_txt)

        # Two-wave trapping and Chirikov resonance overlap inside standard-long-time
        long_time_sec = extract_section(
            standard_txt, r"^##\s+\[The long run in an electric field\]\(@id standard-long-time\)")
        @test !isempty(long_time_sec)
        @test occursin(r"Chirikov|resonance\s+overlap"i, long_time_sec)
        @test occursin(raw"v_{\mathrm{ph},1}", long_time_sec)
        @test occursin(raw"v_{\mathrm{ph},2}", long_time_sec)
        @test occursin(r"separatrix"i, long_time_sec)
        @test occursin(r"traps?\s+particles|trapping"i, long_time_sec)

        # Family P physics descriptions (P1, P2, P3) and long-time PIC drivers inside standard-family-p
        family_p_sec = extract_section(
            standard_txt, r"^##\s+\[Family P\]\(@id standard-family-p\)")
        @test !isempty(family_p_sec)
        @test occursin("two_stream_case", family_p_sec)
        @test occursin(r"counter-streaming"i, family_p_sec)
        m_p2 = match(r"(?s)-\s+\*\*P2\b.*?(?=\n-\s+\*\*P3\b|\z)", family_p_sec)
        @test m_p2 !== nothing
        p2_bullet = m_p2 === nothing ? "" : m_p2.match
        @test occursin("bump_on_tail_case", p2_bullet)
        @test occursin(r"inverse\s+Landau\s+damping"i, p2_bullet)
        m_p3 = match(r"(?s)-\s+\*\*P3\b.*?(?=\n\n|\z)", family_p_sec)
        @test m_p3 !== nothing
        p3_bullet = m_p3 === nothing ? "" : m_p3.match
        @test occursin("landau_damping_case", p3_bullet)
        @test occursin(r"nonlinear\s+Landau\s+damping"i, p3_bullet)
        @test occursin("MomentMergeSplit", family_p_sec)
        @test occursin("run_long_pic", family_p_sec)
        @test occursin("LONG_PIC_METHODS", family_p_sec)
        @test occursin("long_pic_method", family_p_sec)

        # Plain-language reading guide body in failure map section
        fmap_sec = extract_section(
            standard_txt, r"^###\s+\[The failure map\]\(@id standard-failure-map\)"; level = 3)
        @test !isempty(fmap_sec)
        m_guide = match(
            r"(?s)\*\*Reading guide for the failure maps\.\*\*(.*?)(?:\n\n|\z)", fmap_sec)
        @test m_guide !== nothing
        guide_body = m_guide === nothing ? "" : strip(m_guide.captures[1])
        @test !isempty(guide_body)
        @test occursin(r"first.*failing\s+class"i, guide_body)
        @test occursin("outside", guide_body)
        @test occursin("evenness", guide_body)
        @test occursin("pass", guide_body)
        @test occursin(r"hide"i, guide_body)
        @test occursin("omitted (`—`)", fmap_sec)

        # Absence of research-plan TODO prose
        @test !occursin("The benchmark does not test this hypothesis", standard_txt)
        @test !occursin("a later investigation tests it with five measurements", standard_txt)

        # Benchmark date regex invariant: never write "the run of 2026-12-05"
        @test !occursin(r"the\s+run\s+of\s+2026-12-05"i, standard_txt)
        @test occursin(
            "the long-time PIC baseline (2026-12-05, Julia 1.13.4, ParticleRemapping 0.1.0, VlasovMethods 0.5.1)",
            replace(standard_txt, r"\s+" => " "))

        # Long-time PIC baseline section covers all 17 rows of P_long/summary.csv
        @test length(plong.rows) == 17
        @test occursin("P_long/summary.csv", standard_txt)
        @test occursin("scripts/standard/long_time_pic.jl", standard_txt)
        plong_sec = extract_section(
            standard_txt, r"^###\s+\[Long-time self-consistent PIC baseline\]\(@id standard-long-time-pic\)";
            level = 3)
        @test !isempty(plong_sec)

        # Parse table rows in long-time PIC section and verify every one of the 17 CSV rows
        plong_lines = [l for l in split(plong_sec, '\n') if startswith(l, "| ")]
        data_lines = [l
                      for l in plong_lines
                      if !startswith(l, "| case |") && !startswith(l, "|:--")]
        @test length(data_lines) == 17

        case_labels = Dict("landau" => "landau", "two_stream" => "two_stream",
            "bump_on_tail" => "bump_on_tail")
        seen_pairs = Set{Tuple{String, String}}()
        for line in data_lines
            cells = strip.(split(line, '|')[2:(end - 1)])
            @test length(cells) == 7
            c_name = replace(cells[1], '`' => "")
            m_name = replace(cells[2], '`' => "")
            @test haskey(case_labels, c_name)
            push!(seen_pairs, (c_name, m_name))
            row = plong_row(plong, c_name, m_name)
            @test quoted_matches_csv(cells[3], parse(Float64, row[:max_energy_drift]))
            @test quoted_matches_csv(cells[4], parse(Float64, row[:max_momentum_drift]))
            @test quoted_matches_csv(cells[5], parse(Float64, row[:W_late_mean]))
            @test quoted_matches_csv(cells[6], parse(Float64, row[:max_v]))
            @test quoted_matches_csv(cells[7], parse(Float64, row[:time_remap]))
        end
        expected_pairs = Set((r[:case], r[:method]) for r in plong.rows)
        @test seen_pairs == expected_pairs

        # Verify every numerical quote in the post-table conclusions against P_long/summary.csv
        plong_prose = replace(text_after_last_table(plong_sec), r"\s+" => " ")
        @test !isempty(plong_prose)
        @test !occursin("across all three instabilities", plong_prose)
        @test occursin("across all three cases", plong_prose)

        g_ed_lo, g_ed_hi = plong_extrema(plong, "gauge", :max_energy_drift)
        mms_ed_lo, mms_ed_hi = plong_extrema(plong, "moment_merge_split", :max_energy_drift)
        none_ed_lo, none_ed_hi = plong_extrema(plong, "none", :max_energy_drift)
        sl_ed_lo, sl_ed_hi = plong_extrema(plong, "sliced", :max_energy_drift)
        ns_ed_lo, ns_ed_hi = plong_extrema(plong, "nonseparable", :max_energy_drift)
        gl_ed_lo, gl_ed_hi = plong_extrema(plong, "grid_lumped", :max_energy_drift)
        mms_t_lo, mms_t_hi = plong_extrema(plong, "moment_merge_split", :time_remap)

        @test check_quoted_captures(
            plong_prose,
            r"`gauge` \(max relative energy drift ``([^`]+)`` to ``([^`]+)``\)",
            g_ed_lo, g_ed_hi)
        @test check_quoted_captures(
            plong_prose,
            r"`moment_merge_split` \(``([^`]+)`` to ``([^`]+)``\)",
            mms_ed_lo, mms_ed_hi)
        @test check_quoted_captures(
            plong_prose,
            r"unremapped leapfrog baseline \(``([^`]+)`` to ``([^`]+)``\)",
            none_ed_lo, none_ed_hi)
        @test check_quoted_captures(
            plong_prose,
            r"`sliced` \(``([^`]+)``–``([^`]+)``, i\.e\. ``(\d+)\s*\\%``–``(\d+)\s*\\%``\)",
            sl_ed_lo, sl_ed_hi, 100 * sl_ed_lo, 100 * sl_ed_hi)
        @test check_quoted_captures(
            plong_prose,
            r"`nonseparable` \(``([^`]+)``–``([^`]+)``, up to ``(\d+)\s*\\%``\)",
            ns_ed_lo, ns_ed_hi, 100 * ns_ed_hi)
        @test check_quoted_captures(
            plong_prose,
            r"`grid_lumped` \(``([^`]+)``–``([^`]+)``\)",
            gl_ed_lo, gl_ed_hi)
        @test check_int_captures(
            plong_prose,
            r"`outside_max = (\d+)`",
            plong_max_int(plong, "moment_merge_split", :outside_max))
        @test plong_max_int(plong, "grid_lumped", :outside_max) == 0
        @test check_int_captures(
            plong_prose,
            r"`gauge` \(up to (\d+) markers outside",
            plong_max_int(plong, "gauge", :outside_max))
        @test check_quoted_captures(
            plong_prose,
            r"`gauge` \(up to \d+ markers outside, peak ``\\lvert v \\rvert = ([^`]+)`` in `landau`\)",
            parse(Float64, plong_row(plong, "landau", "gauge")[:max_v]))
        @test check_int_captures(
            plong_prose,
            r"`sliced` \(up to (\d+) outside\)",
            plong_max_int(plong, "sliced", :outside_max))
        @test check_int_captures(
            plong_prose,
            r"`nonseparable` \(up to (\d+) outside",
            plong_max_int(plong, "nonseparable", :outside_max))
        @test check_quoted_captures(
            plong_prose,
            r"`nonseparable` \(up to \d+ outside, peak ``\\lvert v \\rvert = ([^`]+)``\)",
            parse(Float64, plong_row(plong, "landau", "nonseparable")[:max_v]))

        bot_none = plong_row(plong, "bump_on_tail", "none")
        bot_gauge = plong_row(plong, "bump_on_tail", "gauge")
        bot_gl = plong_row(plong, "bump_on_tail", "grid_lumped")
        bot_mms = plong_row(plong, "bump_on_tail", "moment_merge_split")
        @test check_quoted_captures(
            plong_prose,
            r"\\overline\{W\}_\{\\mathrm\{late\}\} = ([^`]+)`` versus ``([^`]+)`` unremapped",
            parse(Float64, bot_gl[:W_late_mean]), parse(Float64, bot_none[:W_late_mean]))
        @test check_quoted_captures(
            plong_prose,
            r"bump-on-tail saturation mean \(``([^`]+)`` vs ``([^`]+)``\) at ``([^`]+)``–``([^`]+)`` s total remap cost",
            parse(Float64, bot_mms[:W_late_mean]), parse(Float64, bot_none[:W_late_mean]),
            mms_t_lo, mms_t_hi)
        @test check_quoted_captures(
            plong_prose,
            r"momentum drift on `bump_on_tail` \(``([^`]+)`` vs ``([^`]+)``\)",
            parse(Float64, bot_mms[:max_momentum_drift]),
            parse(Float64, bot_none[:max_momentum_drift]))
        @test check_quoted_captures(
            plong_prose,
            r"bump-on-tail momentum drift near the baseline \(``([^`]+)``\), but inflates the late-time field energy mean \(``([^`]+)``\)",
            parse(Float64, bot_gauge[:max_momentum_drift]),
            parse(Float64, bot_gauge[:W_late_mean]))
    end

    @testset "docs/src/basic.md: pedagogical interpretation, nonseparable seed breakdown, and consolidated quoting link" begin
        for anchor in (
            "basic-example",
            "basic-projection",
            "basic-nonseparable",
            "basic-spline",
            "basic-gauge",
            "basic-transport",
            "basic-sliced"
        )
            @test occursin("(@id $anchor)", basic_txt)
        end
        for key in STANDARD_METHODS
            @test occursin(
                "<video src=\"./basic-$key.mp4\" controls loop muted playsinline style=\"width:100%\"></video>",
                basic_txt)
        end

        # Quoting link points to verification.md without local rounding-boundary prose
        @test occursin("@ref verification-quoting-rule", basic_txt)
        @test !occursin("within a tenth of a unit of its last digit", basic_txt)
        @test !occursin("second significant digit of its width", basic_txt)

        # Verify each per-method section's quoted measures against W144/summary.csv and W16/summary.csv
        w_proj = w_basic_row(w144, "projection")
        w_nonsep = w_basic_row(w144, "nonseparable")
        w_spline144 = w_basic_row(w144, "spline")
        w_spline16 = w_basic_row(w16, "spline")
        w_gauge = w_basic_row(w144, "gauge")
        w_trans = w_basic_row(w144, "transport")
        w_sliced = w_basic_row(w144, "sliced")

        proj_sec = replace(
            extract_section(basic_txt, r"^##\s+\[Kick–drift projection\]\(@id basic-projection\)"),
            r"\s+" => " ")
        @test occursin("Moser targets", proj_sec)
        @test check_quoted_captures(
            proj_sec,
            r"\\lvert v \\rvert \\le ([^`]+)`` and reducing the cell-count relative standard deviation to ``([^`]+)``",
            parse(Float64, w_proj[:max_v]), parse(Float64, w_proj[:rstd_after]))

        nonsep_sec = replace(
            extract_section(basic_txt, r"^##\s+\[Non-separable stages\]\(@id basic-nonseparable\)"),
            r"\s+" => " ")
        @test check_quoted_captures(
            nonsep_sec,
            r"\\lvert v \\rvert \\le ([^`]+)`` with relative standard deviation ``([^`]+)``",
            parse(Float64, w_nonsep[:max_v]), parse(Float64, w_nonsep[:rstd_after]))
        @test check_int_captures(
            nonsep_sec,
            r"(\d+) marker outside ``V = 3``",
            parse(Int, w_nonsep[:outside_max]))
        @test check_quoted_captures(
            nonsep_sec,
            r"\\max \\lvert v \\rvert = ([^`]+)``",
            parse(Float64, w_nonsep[:max_v_max]))
        @test occursin("2 of 5 seeds (seeds 1 and 2) fail `:evenness`", nonsep_sec)
        @test occursin("seed 4 reduces the cell-count spread yet fails `:outside`", nonsep_sec)

        spline_sec = replace(
            extract_section(
                basic_txt, r"^##\s+\[Spline-projection redistribution\]\(@id basic-spline\)"),
            r"\s+" => " ")
        @test check_int_captures(
            spline_sec,
            r"leaves (\d+) markers outside",
            parse(Int, w_spline144[:outside]))
        @test check_quoted_captures(
            spline_sec,
            r"\\lvert v \\rvert \\le ([^`]+)``",
            parse(Float64, w_spline16[:max_v]))
        @test check_quoted_captures(
            spline_sec,
            r"relative standard deviation \(``([^`]+)``\)",
            parse(Float64, w_spline16[:rstd_after]))

        gauge_sec = replace(
            extract_section(basic_txt, r"^##\s+\[Gauge rezoning\]\(@id basic-gauge\)"),
            r"\s+" => " ")
        @test check_quoted_captures(
            gauge_sec,
            r"\\lvert v \\rvert \\le ([^`]+)``",
            parse(Float64, w_gauge[:max_v]))
        @test check_quoted_captures(
            gauge_sec,
            r"relative standard deviation ``([^`]+)``",
            parse(Float64, w_gauge[:rstd_after]))

        trans_sec = replace(
            extract_section(basic_txt, r"^##\s+\[Canonical transport\]\(@id basic-transport\)"),
            r"\s+" => " ")
        @test check_quoted_captures(
            trans_sec,
            r"\(``([^`]+)``, with ``\\lvert v \\rvert \\le ([^`]+)``\)",
            parse(Float64, w_trans[:rstd_after]), parse(Float64, w_trans[:max_v]))

        sliced_sec = replace(
            extract_section(basic_txt, r"^##\s+\[Sliced redistribution\]\(@id basic-sliced\)"),
            r"\s+" => " ")
        @test check_quoted_captures(
            sliced_sec,
            r"\\lvert v \\rvert \\le ([^`]+)`` with relative standard deviation ``([^`]+)``",
            parse(Float64, w_sliced[:max_v]), parse(Float64, w_sliced[:rstd_after]))

        # Live verification of the 5-seed :nonseparable failure breakdown on W(144, 5)
        c0 = wave_case(; N = 144, T = 5.0, seed = 0)
        ref_w144 = case_reference(c0, :positive)
        evenness_fails = 0
        total_fails = 0
        seed4_drstd = NaN
        seed4_outside = -1
        seed4_reasons = Symbol[]
        for s in 0:4
            c = s == 0 ? c0 : wave_case(; N = 144, T = 5.0, seed = s)
            r = run_case(:nonseparable, c; warmup = false, reference = ref_w144)
            rsn = [x.class for x in failure_reasons(r, c)]
            !isempty(rsn) && (total_fails += 1)
            :evenness in rsn && (evenness_fails += 1)
            if s == 4
                seed4_drstd = r.after.evenness.rstd - r.before.evenness.rstd
                seed4_outside = r.after.outside.count
                seed4_reasons = rsn
            end
        end
        @test total_fails == 3
        @test evenness_fails == 2
        @test seed4_drstd < 0
        @test seed4_outside == 1
        @test :outside in seed4_reasons && :fit in seed4_reasons
        basic_flat = replace(basic_txt, r"\s+" => " ")
        @test !occursin(
            "causes 3 of 5 seeds to leave the cell-count spread slightly above the input",
            basic_flat)
        @test !occursin("leaves 3 of 5 seeds above the evenness threshold", basic_flat)

        # Quantitative interpretation strictly after the table in ## The measures
        meas_sec = extract_section(basic_txt, r"^##\s+The measures\s*$")
        @test !isempty(meas_sec)
        meas_post = replace(text_after_last_table(meas_sec), r"\s+" => " ")
        @test !isempty(meas_post)
        @test check_quoted_captures(
            meas_post,
            r"canonical transport achieves the lowest cell-count spread \(``([^`]+)``\)",
            parse(Float64, w_trans[:rstd_after]))
        @test check_quoted_captures(
            meas_post,
            r"kick–drift projection \(``([^`]+)``\) and sliced redistribution \(``([^`]+)``\) both move markers in ``\(x, v\)`` while keeping every marker within ``\\lvert v \\rvert \\le ([^`]+)``",
            parse(Float64, w_proj[:rstd_after]),
            parse(Float64, w_sliced[:rstd_after]),
            parse(Float64, w_proj[:max_v]))
        @test check_quoted_captures(
            meas_post,
            r"tightest velocity bound \(``([^`]+)``\)",
            parse(Float64, w_gauge[:max_v]))
        @test check_quoted_captures(
            meas_post,
            r"non-separable stages \(``([^`]+)``, ``\\lvert v \\rvert \\le ([^`]+)``\)",
            parse(Float64, w_nonsep[:rstd_after]), parse(Float64, w_nonsep[:max_v]))
        @test occursin("2 of 5 on `:evenness`", meas_post)
        @test occursin("seed 4 on `:outside` and `:fit`", meas_post)
    end

    @testset "docs/src/comparison/*: previous methods, comparison, and open questions" begin
        for anchor in ("comparison", "comparison-standard", "comparison-higher-dimensions")
            @test occursin("(@id $anchor)", comparison_txt)
        end
        for anchor in ("comparison-previous-methods", "prev-grid-resample",
            "prev-fe-projection", "prev-merge-split")
            @test occursin("(@id $anchor)", previous_methods_txt)
        end
        @test occursin("(@id open-questions)", open_questions_txt)
        for key in ("PusztayKnepleyAdams:2022", "AdamsFinnKnepleyPusztay:2026",
            "WangMillerColella:2011", "Faghihi:2020", "Lapenta:2002", "BhatiaDavis:2000")
            @test occursin(key, previous_methods_txt)
        end

        cmp_flat = replace(comparison_txt, r"\s+" => " ")
        oq_flat = replace(open_questions_txt, r"\s+" => " ")

        # Absence of outdated bump-on-tail open question
        @test !occursin("A test on holes that a simulation produces", open_questions_txt)
        @test !occursin("for example in a bump-on-tail instability, is open",
            open_questions_txt)

        # Maxwellian fold-shift derivation verified mathematically and in prose
        @test occursin(
            r"v_\{\\mathrm\{th\}\}\s*/\s*\\sqrt\{1\s*-\s*a\}|\\frac\{v_\{\\mathrm\{th\}\}\}\{\\sqrt\{1\s*-\s*a\}\}",
            open_questions_txt)
        @test occursin(r"f\(v\)\^\{1\s*-\s*a\}|f\(x,\s*v\)\^\{1\s*-\s*a\}",
            open_questions_txt)
        for vth in (0.8, 1.5), a in (0.0, 0.25, 0.5, 0.75)
            # P(v) = m * w*(v) * v with w*(v) ∝ f(v) / g*(v) ∝ f(v)^(1 - a)
            P_fold(v) = v * exp(-(1 - a) * v^2 / (2 * vth^2))
            v_peak = vth / sqrt(1 - a)
            @test abs(ForwardDiff.derivative(P_fold, v_peak)) <= 8 * eps(Float64) * vth
            @test ForwardDiff.derivative(v -> ForwardDiff.derivative(P_fold, v), v_peak) < 0
            @test ForwardDiff.derivative(P_fold, 0.5 * v_peak) > 0
            @test ForwardDiff.derivative(P_fold, 1.5 * v_peak) < 0
        end

        # Full-experiment charge-conservation hole-fill range (both maps, both hole locations)
        @test occursin("reducing the fill from ``0.90``–``1.06`` to ``0.70``–``0.82``",
            oq_flat)
        @test !occursin("reducing the fill from ``0.93``–``0.94`` to ``0.70``", oq_flat)

        # Timing quote attribution to scripts/projection/hole_filling.jl matches hole_filling_problem()
        prob_hf = ParticleRemapping.Projection.hole_filling_problem()
        @test prob_hf.N == 2280
        @test occursin("scripts/projection/hole_filling.jl", open_questions_txt)
        @test check_int_captures(
            open_questions_txt,
            r"scripts/projection/hole_filling\.jl`,\s*``N\s*=\s*(\d+)``",
            prob_hf.N)
        @test occursin("`nL = 48`", open_questions_txt)
        @test !occursin("N = 244", open_questions_txt)
        @test occursin(r"50-iteration|50\s+iterations"i, open_questions_txt)
        @test occursin("0.20", open_questions_txt) && occursin("0.34", open_questions_txt)
        @test occursin("0.004", open_questions_txt) && occursin("0.007", open_questions_txt)

        # Long-time PIC comparison integrated without triggering 2026-12-04 regex
        @test !occursin(r"the\s+run\s+of\s+2026-12-05"i, comparison_txt)
        @test occursin(
            "the long-time PIC baseline (2026-12-05, Julia 1.13.4, ParticleRemapping 0.1.0, VlasovMethods 0.5.1)",
            cmp_flat)
        for key in ("none", "gauge", "moment_merge_split", "grid_lumped", "sliced", "nonseparable")
            @test occursin(key, comparison_txt)
        end
        @test occursin(
            r"symplecticity\s+alone\s+does\s+not\s+bound\s+energy\s+drift|symplectic\s+structure\s+alone\s+does\s+not\s+bound\s+energy\s+drift"i,
            cmp_flat)

        # Verify every numerical quote in Long-time self-consistent PIC comparison against P_long/summary.csv
        cmp_plong = replace(
            extract_section(
                comparison_txt, r"^###\s+Long-time self-consistent PIC comparison\s*$";
                level = 3),
            r"\s+" => " ")
        @test !isempty(cmp_plong)

        g_ed_lo, g_ed_hi = plong_extrema(plong, "gauge", :max_energy_drift)
        none_ed_lo, none_ed_hi = plong_extrema(plong, "none", :max_energy_drift)
        mms_ed_lo, mms_ed_hi = plong_extrema(plong, "moment_merge_split", :max_energy_drift)
        mms_t_lo, mms_t_hi = plong_extrema(plong, "moment_merge_split", :time_remap)
        gl_t_lo, gl_t_hi = plong_extrema(plong, "grid_lumped", :time_remap)
        gl_ed_lo, gl_ed_hi = plong_extrema(plong, "grid_lumped", :max_energy_drift)
        sl_ed_lo, sl_ed_hi = plong_extrema(plong, "sliced", :max_energy_drift)
        ns_ed_lo, ns_ed_hi = plong_extrema(plong, "nonseparable", :max_energy_drift)
        bot_none = plong_row(plong, "bump_on_tail", "none")
        bot_gauge = plong_row(plong, "bump_on_tail", "gauge")
        bot_mms = plong_row(plong, "bump_on_tail", "moment_merge_split")
        bot_gl = plong_row(plong, "bump_on_tail", "grid_lumped")

        @test check_quoted_captures(
            cmp_plong,
            r"relative energy drift of ``([^`]+)`` to ``([^`]+)``",
            g_ed_lo, g_ed_hi)
        @test check_quoted_captures(
            cmp_plong,
            r"\(`none`: ``([^`]+)`` to ``([^`]+)``\)",
            none_ed_lo, none_ed_hi)
        @test check_quoted_captures(
            cmp_plong,
            r"bump-on-tail momentum drift near baseline \(``([^`]+)`` vs ``([^`]+)``\)",
            parse(Float64, bot_gauge[:max_momentum_drift]),
            parse(Float64, bot_none[:max_momentum_drift]))
        @test check_quoted_captures(
            cmp_plong,
            r"`max \|v\|` up to ``([^`]+)`` in `landau`",
            parse(Float64, plong_row(plong, "landau", "gauge")[:max_v]))
        @test check_int_captures(
            cmp_plong,
            r"in `landau`, up to (\d+) markers outside the box",
            plong_max_int(plong, "gauge", :outside_max))
        @test check_quoted_captures(
            cmp_plong,
            r"late-time bump-on-tail field energy mean \(``([^`]+)`` vs ``([^`]+)``\)",
            parse(Float64, bot_gauge[:W_late_mean]), parse(Float64, bot_none[:W_late_mean]))
        @test check_quoted_captures(
            cmp_plong,
            r"relative energy drift to ``([^`]+)``–``([^`]+)``",
            mms_ed_lo, mms_ed_hi)
        @test check_int_captures(
            cmp_plong,
            r"`outside_max = (\d+)`",
            plong_max_int(plong, "moment_merge_split", :outside_max))
        @test check_quoted_captures(
            cmp_plong,
            r"unremapped bump-on-tail saturation level \(``([^`]+)`` vs ``([^`]+)``\)",
            parse(Float64, bot_mms[:W_late_mean]), parse(Float64, bot_none[:W_late_mean]))
        @test check_quoted_captures(
            cmp_plong,
            r"runs in ``([^`]+)``–``([^`]+)`` s total remap time",
            mms_t_lo, mms_t_hi)
        @test check_quoted_captures(
            cmp_plong,
            r"larger momentum drift on `bump_on_tail` \(``([^`]+)`` vs ``([^`]+)``\)",
            parse(Float64, bot_mms[:max_momentum_drift]),
            parse(Float64, bot_none[:max_momentum_drift]))
        @test check_quoted_captures(
            cmp_plong,
            r"sub-millisecond remap cost \(``([^`]+)``–``([^`]+)`` s\)",
            gl_t_lo, gl_t_hi)
        @test check_quoted_captures(
            cmp_plong,
            r"accumulates ``(\d+)\s*\\%``–``(\d+)\s*\\%`` relative energy drift",
            100 * gl_ed_lo, 100 * gl_ed_hi)
        @test check_quoted_captures(
            cmp_plong,
            r"\\overline\{W\}_\{\\mathrm\{late\}\} = ([^`]+)`` vs ``([^`]+)``\)",
            parse(Float64, bot_gl[:W_late_mean]), parse(Float64, bot_none[:W_late_mean]))
        @test check_quoted_captures(
            cmp_plong,
            r"accumulate ``(\d+)\s*\\%``–``(\d+)\s*\\%`` relative energy drift for `sliced` and ``(\d+)\s*\\%``–``(\d+)\s*\\%`` for `nonseparable`",
            100 * sl_ed_lo, 100 * sl_ed_hi, 100 * ns_ed_lo, 100 * ns_ed_hi)
        @test check_int_captures(
            cmp_plong,
            r"up to (\d+) and (\d+) markers outside",
            plong_max_int(plong, "sliced", :outside_max),
            plong_max_int(plong, "nonseparable", :outside_max))
    end

    @testset "docs/src/verification.md: exact suite counts, chapter order, Schur bound, quoting rule, and scripts" begin
        for anchor in ("verification", "verification-findings", "verification-quoting-rule")
            @test occursin("(@id $anchor)", verification_txt)
        end

        # Live test file counts from test/runtests.jl
        live_counts = count_runtests_groups(RUNTESTS_JL)
        n_core = live_counts["core"]
        n_quality = live_counts["quality"]
        n_slow = live_counts["slow"]
        n_total = n_core + n_quality + n_slow
        @test n_core == 58
        @test n_quality == 2
        @test n_slow == 6
        @test n_total == 66

        @test occursin(Regex("\\|\\s*`core`\\s*\\|\\s*$n_core\\s*\\|"), verification_txt)
        @test occursin(Regex("\\|\\s*`quality`\\s*\\|\\s*$n_quality\\s*\\|"), verification_txt)
        @test occursin(Regex("\\|\\s*`slow`\\s*\\|\\s*$n_slow\\s*\\|"), verification_txt)
        @test occursin(
            Regex("\\|\\s*\\*\\*total\\*\\*\\s*\\|\\s*\\*\\*$n_total\\*\\*\\s*\\|"),
            verification_txt)
        @test !occursin(r"\|\s*`core`\s*\|\s*51\s*\|", verification_txt)
        @test !occursin(r"\|\s*\*\*total\*\*\s*\|\s*\*\*59\*\*\s*\|", verification_txt)

        # Chapter list order matches docs/make.jl Verification subpages
        intro = extract_section(verification_txt, r"^#\s+\[Verification\]\(@id verification\)"; level = 2)
        bullet_lines = join([l for l in split(intro, '\n') if startswith(l, "- ")], "\n")
        verif_refs = [m.captures[1]
                      for m in eachmatch(r"@ref\s+([a-z0-9-]+)\)", bullet_lines)]
        @test verif_refs == [
            "verification-diagnostics",
            "projection-verification",
            "rd-verification",
            "remap-verification",
            "sliced-verification",
            "verification-known-issues"
        ]

        # Exact Schur-KKT agreement bound with max(1, max|α|)
        @test occursin(raw"\max(1, \max\lvert\alpha\rvert)\,\kappa(S)\,8\varepsilon", verification_txt)
        @test !occursin(raw"within ``8 \varepsilon \kappa(S)``", verification_txt)
        @test !occursin(raw"within ``8\varepsilon\kappa(S)``", verification_txt)

        # Consolidated quoting / rounding-boundary rules under verification-quoting-rule
        qsec = extract_section(
            verification_txt, r"^##\s+\[.*\]\(@id verification-quoting-rule\)"; level = 2)
        @test !isempty(qsec)
        @test occursin(r"tenth\s+of\s+a\s+unit"i, qsec)
        @test occursin("10^{-13}", qsec)
        @test occursin(r"second\s+significant\s+digit"i, qsec)

        # Documents notes sync script, all verification test files, and long-time PIC script/assets
        @test occursin("scripts/check_notes_sync.jl", verification_txt)
        @test occursin("scripts/standard/long_time_pic.jl", verification_txt)
        @test occursin("P_long/", verification_txt)
        for vf in (
            "test/verification/notes_sync.jl",
            "test/verification/foundations_docs.jl",
            "test/verification/projection_docs.jl",
            "test/verification/redistribution_docs.jl",
            "test/verification/remapping_docs.jl",
            "test/verification/sliced_docs.jl",
            "test/verification/closing_docs.jl"
        )
            @test occursin(vf, verification_txt)
        end
    end

    @testset "docs/src/figures.md: X2 prose, filenames, anchors, kinds, inventory, and Wong:2011" begin
        @test occursin("(@id figures)", figures_txt)

        # Wong:2011 cited in Style section
        @test "Wong:2011" in extract_cite_keys(figures_txt)

        # Inventory opening prose includes X2 while | X2 | table row count remains 1
        inv_sec = extract_section(figures_txt, r"^##\s+Inventory\s*$")
        @test !isempty(inv_sec)
        inv_first_para = split(strip(inv_sec), "\n\n")[1]
        @test occursin("X2", inv_first_para)
        @test !occursin("G1, G2 and X1 above", figures_txt)
        @test count(l -> occursin("| X2 |", l), split(figures_txt, '\n')) == 1

        # standard-long-run.mp4 labelled kind E (not L or X2)
        slr_lines = filter(
            l -> occursin("`standard-long-run.mp4`", l) && startswith(l, "| "),
            split(figures_txt, '\n'))
        @test length(slr_lines) == 1
        if length(slr_lines) == 1
            slr_cells = strip.(split(only(slr_lines), '|')[2:(end - 1)])
            @test slr_cells[2] == "E"
        end

        # redistribution-step.mp4 present and linked to rd-solver
        @test occursin("`redistribution-step.mp4`", figures_txt)
        rstep_lines = filter(
            l -> occursin("`redistribution-step.mp4`", l) && startswith(l, "| "),
            split(figures_txt, '\n'))
        @test length(rstep_lines) == 1
        @test length(rstep_lines) == 1 && occursin("@ref rd-solver", only(rstep_lines))

        # Projection .mp4 filenames match the embedded videos
        for good_mp4 in (
            "`moser-targets.mp4`",
            "`remap-kick-drift-pi2.mp4`",
            "`remap-non-separable-pi.mp4`",
            "`dlra.mp4`"
        )
            @test occursin(good_mp4, figures_txt)
        end
        for stale_mp4 in (
            "`projection-moser-targets.mp4`",
            "`projection-remap-kick-drift-pi2.mp4`",
            "`projection-remap-non-separable-pi.mp4`",
            "`projection-dlra.mp4`"
        )
            @test !occursin(stale_mp4, figures_txt)
        end

        # plot_gauge_orbits points to @ref kernel-gauge (not @ref gauge-step)
        go_lines = filter(l -> occursin("`plot_gauge_orbits`", l) && startswith(l, "| "),
            split(figures_txt, '\n'))
        @test length(go_lines) == 1
        @test length(go_lines) == 1 && occursin("@ref kernel-gauge", only(go_lines))
        @test length(go_lines) == 1 && !occursin("@ref gauge-step", only(go_lines))

        # plot_implicit_weight_fold placed in library (not projection-nonseparable)
        iwf_lines = filter(
            l -> occursin("`plot_implicit_weight_fold`", l) && startswith(l, "| "),
            split(figures_txt, '\n'))
        @test length(iwf_lines) == 1
        @test length(iwf_lines) == 1 && occursin("library", lowercase(only(iwf_lines)))
        @test length(iwf_lines) == 1 &&
              !occursin("@ref projection-nonseparable", only(iwf_lines))

        # Complete inventory coverage: Home plot_remap, background 3-panel, standard 2-panel,
        # G1/G2 AlgorithmPlayer rows on all 4 chapters, and X1 static figures on all 4 experiments pages
        @test occursin("[home](index.md)", lowercase(figures_txt))
        @test occursin("background.md", figures_txt) &&
              any(
            l -> startswith(l, "| ") && occursin("background.md", l) &&
                 occursin("plot_markers", l),
            split(figures_txt, '\n'))
        @test any(
            l -> startswith(l, "| ") && occursin("@ref standard-experiments", l) &&
                 occursin("plot_remap", l),
            split(figures_txt, '\n'))
        for ov_ref in (
            "@ref projection-index",
            "@ref redistribution-overview",
            "@ref remap-overview",
            "@ref sliced-overview"
        )
            @test any(
                l -> startswith(l, "| ") && occursin(ov_ref, l) &&
                     occursin("G1", l) && occursin("G2", l),
                split(figures_txt, '\n'))
        end
        for exp_ref in (
            "@ref projection-experiments",
            "@ref rd-experiments",
            "@ref remap-experiments",
            "@ref sliced-experiments"
        )
            @test any(
                l -> startswith(l, "| ") && occursin(exp_ref, l) &&
                     occursin("| X1 |", l),
                split(figures_txt, '\n'))
        end
    end

    @testset "docs/make.jl navigation invariants" begin
        make_lines = split(make_txt, '\n')
        i_std = findfirst(l -> occursin("\"Standard experiments\" => \"standard.md\"", l), make_lines)
        @test i_std !== nothing
        @test strip(make_lines[i_std + 1]) ==
              "\"One example, every method\" => \"basic.md\""
        @test count(l -> occursin("\"basic.md\"", l), make_lines) == 1

        verif_idx = findfirst("\"Verification\" => [", make_txt)
        lib_idx = findfirst("\"Library\" => [", make_txt)
        ki_idx = findfirst("\"Known issues\" => \"verification/known_issues.md\"", make_txt)
        @test verif_idx !== nothing && lib_idx !== nothing && ki_idx !== nothing
        @test first(verif_idx) < first(ki_idx) < first(lib_idx)
    end

    @testset "KNOWN_ISSUES.md and docs/src/verification/known_issues.md invariants for K52 and K55" begin
        # K52 is absent from both files
        @test !occursin(r"^### K52 · "m, known_root)
        @test !occursin(r"\bK52\b", known_doc)

        # K55 points to docs/src/background.md:165-166 in both files, matching background.md
        @test occursin("`docs/src/background.md:165-166`", known_root)
        @test !occursin("`docs/src/background.md:98`", known_root)
        @test occursin("`docs/src/background.md:165-166`", known_doc)
        @test !occursin("`docs/src/background.md:98`", known_doc)
        bg_lines = split(read_lf(BACKGROUND_MD), '\n')
        @test startswith(bg_lines[165], "empty_cells(x, v) =")
    end

    @testset "Cross-page hygiene, AST integrity, @ref, @cite, and relative links" begin
        doc_targets = all_doc_anchors_and_headings(CLOSING_DOCS)
        anchors = doc_targets.anchors
        headings = doc_targets.headings
        bib_keys = extract_bib_keys(read_lf(REFS_BIB))

        pedagogical_pages = (
            ("standard.md", standard_txt),
            ("basic.md", basic_txt),
            ("comparison.md", comparison_txt),
            ("comparison/previous_methods.md", previous_methods_txt),
            ("comparison/open_questions.md", open_questions_txt),
            ("verification/diagnostics.md", diagnostics_txt),
            ("figures.md", figures_txt)
        )
        all_pages = (pedagogical_pages..., ("verification.md", verification_txt))

        for (name, txt) in pedagogical_pages
            # Zero bare K-codes
            @test !occursin(r"\bK\d+\b", txt)
            # Zero ranking language
            @test !occursin(r"\b(best|winner|outperform\w*|superior)\b"i, txt)
        end

        for (name, txt) in all_pages
            # Zero local filesystem paths
            @test !occursin("~/", txt)
            @test !occursin("/Users/", txt)

            # Zero bare | inside table math (including indented Markdown table lines)
            @test isempty(table_math_pipe_violations(txt))

            # Whole-document Markdown AST integrity: intact tables and zero unparsed ``
            doc = Markdown.parse(txt)
            @test !node_has_unparsed_backticks(doc)
            tables = collect_tables!(Any[], doc)
            for tbl in tables
                ncols = length(tbl.rows[1])
                for row in tbl.rows
                    @test length(row) == ncols
                end
            end

            # Every @ref link (backticked symbol, explicit anchor/heading slug, or bare heading) resolves
            cleaned = strip_fenced_code(txt)
            for m in eachmatch(r"\[([^\[\]]+)\]\(@ref(?:\s+([^)\n]+))?\)", cleaned)
                label = replace(strip(m.captures[1]), r"\s+" => " ")
                target = m.captures[2] === nothing ? nothing : strip(m.captures[2])
                if startswith(label, '`') && endswith(label, '`')
                    spec = target !== nothing ? target : strip(label, '`')
                    ok_def, ok_doc = binding_documented(spec)
                    @test ok_def
                    @test ok_doc
                elseif target !== nothing
                    @test target in anchors || target in headings
                else
                    @test label in headings || label in anchors
                end
            end

            # Every @cite key resolves in refs.bib
            for k in extract_cite_keys(txt)
                @test k in bib_keys
            end

            # Every relative .md link resolves to an existing file in docs/src/
            for m in eachmatch(r"\[[^\]]+\]\(([^)#\s]+\.md)(?:#[^)\s]+)?\)", cleaned)
                @test isfile(joinpath(CLOSING_DOCS, m.captures[1]))
            end
        end
    end
end
