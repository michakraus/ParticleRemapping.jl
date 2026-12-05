# Structural, citation, derivation, worked-example, and consistency tests for the
# Sliced redistribution tutorial pages (`docs/src/sliced/*.md`) and their
# verification ledger (`docs/src/verification/sliced.md`).

using ParticleRemapping
using ParticleRemapping.SlicedRedistribution: _attenuation
using ForwardDiff
using LinearAlgebra
using Printf
using Test

const Markdown = Base.loaded_modules[Base.PkgId(
    Base.UUID("d6f4376e-aef5-505a-96c1-9c027394607a"), "Markdown")]

const SLICED_REPO = normpath(joinpath(@__DIR__, "..", ".."))
const SLICED_DOCS = joinpath(SLICED_REPO, "docs", "src")
const SLICED_DIR = joinpath(SLICED_DOCS, "sliced")
const VERIF_SLICED_MD = joinpath(SLICED_DOCS, "verification", "sliced.md")
const REFS_BIB = joinpath(SLICED_DOCS, "refs.bib")

const SLICED_TUTORIAL_NAMES = (
    "index.md",
    "structure.md",
    "algorithm.md",
    "experiments.md",
    "suites.md",
    "long-time.md",
    "holes.md",
    "failures.md",
    "limitations.md"
)

const SLICED_DOC_MODULES = (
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

function strip_code(text::AbstractString)
    cleaned = strip_fenced_code(text)
    replace(cleaned, r"`[^`\n]+`" => "")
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
    for m in eachmatch(r"(?m)^@\w+\s*\{\s*([^,\s]+)\s*,", bib_text)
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
            for m in eachmatch(
                r"(?m)^#{1,6}\s+(?:\[([^\]]+)\]\(@id\s+[^)]+\)|(.+))$", txt)
                h = m.captures[1] !== nothing ? strip(m.captures[1]) : strip(m.captures[2])
                push!(headings, h)
            end
        end
    end
    anchors, headings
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
    for m in SLICED_DOC_MODULES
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

function collect_links!(out::Vector{Markdown.Link}, node)
    if node isa Markdown.Link
        push!(out, node)
    elseif node isa AbstractVector
        for item in node
            collect_links!(out, item)
        end
    elseif node isa Markdown.Bold || node isa Markdown.Italic || node isa Markdown.Header
        collect_links!(out, node.text)
    elseif node isa Markdown.List
        for item in node.items
            collect_links!(out, item)
        end
    elseif node isa Markdown.Table
        for row in node.rows, cell in row

            collect_links!(out, cell)
        end
    elseif hasproperty(node, :content)
        collect_links!(out, getproperty(node, :content))
    end
    out
end

function cell_plain(node)
    if node isa AbstractString
        return String(node)
    elseif node isa AbstractVector
        return join(cell_plain.(node))
    elseif node isa Markdown.Code
        return node.code
    elseif node isa Markdown.LaTeX
        return node.formula
    elseif node isa Markdown.Bold || node isa Markdown.Italic || node isa Markdown.Link ||
           node isa Markdown.Header
        return cell_plain(node.text)
    elseif hasproperty(node, :content)
        return cell_plain(getproperty(node, :content))
    end
    sprint(Markdown.plain, node)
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

function tuple4_rx(vals)
    parts = [replace(@sprintf("%.4f", v), "." => "\\.") for v in vals]
    Regex("\\(" * join(parts, ",(?:\\s|\\\\,)+") * "\\)")
end

function has_nested_list(node)
    if node isa Markdown.List
        return true
    elseif node isa AbstractVector
        return any(has_nested_list, node)
    elseif hasproperty(node, :content)
        return has_nested_list(getproperty(node, :content))
    end
    false
end

@testset "Sliced redistribution tutorial documentation" begin
    pages = Dict(name => read_lf(joinpath(SLICED_DIR, name))
    for name in SLICED_TUTORIAL_NAMES)
    verif_txt = read_lf(VERIF_SLICED_MD)
    all_pages = merge(pages, Dict("verification/sliced.md" => verif_txt))

    index_txt = pages["index.md"]
    struct_txt = pages["structure.md"]
    algo_txt = pages["algorithm.md"]
    exp_txt = pages["experiments.md"]
    suites_txt = pages["suites.md"]
    long_txt = pages["long-time.md"]
    holes_txt = pages["holes.md"]
    fail_txt = pages["failures.md"]
    lim_txt = pages["limitations.md"]

    @testset "Documentation test helpers" begin
        sample = "# Title\n\n## Knothe–Rosenblatt\nBody line.\n```julia\n## comment inside fence\n```\nAfter fence.\n\n### Subheading\nSub body.\n\n## Next—Section\nOther.\n"
        sec2 = extract_section(sample, r"^##\s+Knothe–Rosenblatt\s*$")
        @test occursin("Body line.", sec2)
        @test occursin("After fence.", sec2)
        @test occursin("Sub body.", sec2)
        @test !occursin("Other.", sec2)
        sec3 = extract_section(sample, r"^###\s+Subheading\s*$"; level = 3)
        @test strip(sec3) == "Sub body."

        bad_tbl = Markdown.parse("| col |\n|:--|\n| **broken ``x** |\n")
        ok_tbl = Markdown.parse("| col |\n|:--|\n| **clean ``x``** |\n")
        bad_list = Markdown.parse("1. Step with ``a\n   + b``.\n")
        ok_list = Markdown.parse("1. Step with ``a + b``.\n")
        bad_adm = Markdown.parse("!!! note \"Title with ``x``\"\n    Body text.\n")
        ok_adm = Markdown.parse("!!! note \"Plain title\"\n    Body with ``x``.\n")
        @test node_has_unparsed_backticks(bad_tbl)
        @test !node_has_unparsed_backticks(ok_tbl)
        @test node_has_unparsed_backticks(bad_list)
        @test !node_has_unparsed_backticks(ok_list)
        @test node_has_unparsed_backticks(bad_adm)
        @test !node_has_unparsed_backticks(ok_adm)
    end

    @testset "Anchors, player, and video embeds" begin
        expected_anchors = Dict(
            "index.md" => ("sliced-overview",),
            "structure.md" => (
                "sliced-structure",
                "sliced-coupling-not-sufficient",
                "sliced-lift-structure",
                "sliced-squeeze-structure",
                "sliced-composed-map",
                "sliced-composition-defect"
            ),
            "algorithm.md" => (
                "sliced-algorithm",
                "sliced-map-algorithm",
                "sliced-stages-by-slice",
                "sliced-slices",
                "sliced-lifts",
                "sliced-multipliers",
                "sliced-per-axis",
                "sliced-parameters"
            ),
            "experiments.md" => ("sliced-experiments",),
            "suites.md" => (
                "sliced-suites",
                "sliced-factorisation-suite",
                "sliced-flow-suite",
                "sliced-autonomous-suite",
                "sliced-composition-suite"
            ),
            "long-time.md" => ("sliced-long-time-page", "sliced-long-time"),
            "holes.md" => (
                "sliced-holes",
                "sliced-checkerboard",
                "sliced-hole-between-axes"
            ),
            "failures.md" => (
                "sliced-failures",
                "sliced-failure-marginal",
                "sliced-failure-wall",
                "sliced-failure-reweighting",
                "sliced-failure-stiff",
                "sliced-failure-state-mu"
            ),
            "limitations.md" => (
                "sliced-limitations-page",
                "sliced-properties",
                "sliced-limitations",
                "sliced-known-issues",
                "sliced-open-questions",
                "sliced-higher-dimensions",
                "sliced-cost-3d3v",
                "sliced-route-3d3v"
            ),
            "verification/sliced.md" => ("sliced-verification",)
        )
        total_anchors = sum(length, values(expected_anchors))
        @test total_anchors == 41
        for (fname, ids) in expected_anchors
            txt = all_pages[fname]
            for id in ids
                @test occursin("(@id $id)", txt)
            end
        end

        # AlgorithmPlayer setup in docs/src/sliced/index.md
        @test count("<script setup>", index_txt) == 1
        @test count("import sliced from './algorithm-sliced.json'", index_txt) == 1
        @test count("<AlgorithmPlayer :player=\"sliced\" />", index_txt) == 1
        @test count("write_algorithm_player(\".\", ", index_txt) == 1
        @test count("algorithm_svg(:sliced)", index_txt) == 1

        # All 16 video embeds across the 9 tutorial pages
        expected_videos = Dict(
            "index.md" => ("sliced-stages.mp4",),
            "algorithm.md" => ("sliced-slices.mp4",),
            "experiments.md" => (
                "checkerboard-sliced.mp4",
                "long-run-sliced.mp4",
                "remap-history-sliced.mp4"
            ),
            "suites.md" => (
                "sliced-suite-1.mp4",
                "sliced-suite-2.mp4",
                "sliced-suite-3.mp4",
                "sliced-suite-4.mp4"
            ),
            "long-time.md" => (
                "long-time-remap.mp4",
                "long-time-run.mp4",
                "long-time-run-no-remap.mp4"
            ),
            "holes.md" => (
                "sliced-checkerboard-lifts.mp4",
                "sliced-hole-between-axes.mp4"
            ),
            "failures.md" => (
                "sliced-rotated-frame-lift.mp4",
                "sliced-reweighting-control.mp4"
            )
        )
        @test sum(length, values(expected_videos)) == 16
        for (fname, vids) in expected_videos
            txt = pages[fname]
            found = [strip(l) for l in split(txt, '\n') if occursin("<video", l)]
            expected_tags = ["<video src=\"./$v\" controls loop muted playsinline style=\"width:100%\"></video>"
                             for v in vids]
            @test length(found) == length(expected_tags)
            @test Set(found) == Set(expected_tags)
        end
    end

    @testset "Optimal-transport citations and bibliography consistency" begin
        bib_keys = extract_bib_keys(read_lf(REFS_BIB))
        chapter_cites = Set{String}()
        for (_, txt) in all_pages
            cites = extract_cite_keys(txt)
            for k in cites
                @test k in bib_keys
            end
            union!(chapter_cites, cites)
        end
        struct_cites = extract_cite_keys(struct_txt)
        for key in ("Rosenblatt:1952", "Knothe:1957", "Brenier:1991", "Villani:2009")
            @test key in chapter_cites
            @test key in struct_cites
        end
    end

    @testset "docs/src/sliced/index.md: stage numbering, slot definition, non-periodic caveat, basic link" begin
        # Six-panel walkthrough maps explicitly to the four algebraic stages
        @test !occursin("Stages 1–3", index_txt)
        @test !occursin("Stages 1-3", index_txt)
        @test occursin(r"panels?\s+2,\s*4(?:,\s*and|,|\s+and)\s+5"i, index_txt)
        @test occursin(r"panel\s+6"i, index_txt)

        # Slot is defined before its first non-definitional use
        def_m = match(r"\*\*slot\*\*|a\s+\*slot\*|called\s+a\s+(?:\*\*|\*)?slot"i, index_txt)
        first_slot = findfirst(r"\bslot\b"i, index_txt)
        @test def_m !== nothing && first_slot !== nothing &&
              def_m.offset <= first(first_slot)

        # Non-periodic Euclidean lift/squeeze caveat
        @test occursin(r"Euclidean"i, index_txt)
        @test occursin(r"\\mathbb\{R\}\^N", index_txt)
        @test occursin(r"without\s+periodic\s+wrapping"i, index_txt)
        @test occursin(r"wrapping[\s\S]{0,60}external"i, index_txt)

        # Result field locations: result.info vs result.info.plan
        @test occursin("`result.info`", index_txt)
        @test occursin("`result.info.plan`", index_txt)

        # Single @ref basic-sliced link between Example heading and first @example block
        lines = split(index_txt, '\n')
        h = findfirst(l -> startswith(l, "## ") && occursin("Example", l), lines)
        @test h !== nothing
        e = findnext(startswith("```@example"), lines, h)
        @test e !== nothing
        region = join(lines[h:e], "\n")
        @test [m[1] for m in eachmatch(r"@ref (basic-[\w-]+)\)", region)] ==
              ["basic-sliced"]
        @test [m[1] for m in eachmatch(r"@ref (basic-[\w-]+)\)", index_txt)] ==
              ["basic-sliced"]
    end

    @testset "docs/src/sliced/structure.md: first-principles derivations, strict ordering, composition defect, exercises" begin
        # 1. S(u) derivation subsection: 1D quantile OT, smooth mollification, and ANOVA E_0 ⊕ E_1 ⊕ E_2
        s_deriv_sec = extract_section(
            struct_txt, r"^###\s+First-principles derivation of ``S\(u\)``\s*$"; level = 3)
        @test !isempty(s_deriv_sec)
        @test occursin(r"\*\*Step 1:"i, s_deriv_sec)
        @test occursin(r"S_\{\\mathrm\{OT\},\s*b\}", s_deriv_sec)
        @test occursin(r"\\operatorname\{sign\}\(r\s*-\s*s\)", s_deriv_sec)
        @test occursin(r"\*\*Step 2:"i, s_deriv_sec)
        @test occursin(
            r"\\sqrt\{\(u_\{a_r\}\s*-\s*u_\{a_s\}\)\^2\s*\+\s*\\varepsilon\^2\}",
            s_deriv_sec)
        @test occursin(r"S_\{\\varepsilon,\s*b\}", s_deriv_sec)
        @test occursin(r"\*\*Step 3:"i, s_deriv_sec)
        @test occursin(r"E_0\s*\\oplus\s*E_1\s*\\oplus\s*E_2", s_deriv_sec)
        @test occursin(r"ANOVA|orthogonal\s+subspace"i, s_deriv_sec)
        @test occursin(r"\+\s*\\frac\{1\s*-\s*\\beta_\{\\mathrm\{mean\}\}\}\{2\}", s_deriv_sec)
        @test occursin(r"\+\s*\\frac\{1\s*-\s*\\beta_\{\\mathrm\{intra\}\}\}\{2\}", s_deriv_sec)
        @test occursin(
            r"\+\s*\\sum_\{b=1\}\^\{B\}\s*\\frac\{\\beta_\{\\mathrm\{intra\}\}\}\{2\s*n_b\s*\\kappa_b\}",
            s_deriv_sec)
        @test !occursin(r"1\s*\+\s*\\beta_\{\\mathrm\{mean\}\}", s_deriv_sec)
        @test !occursin(r"1\s*\+\s*\\beta_\{\\mathrm\{intra\}\}", s_deriv_sec)

        # Direct numeric comparison of sliced_quantile_potential against the ANOVA + pairwise formula
        u_pot = [-0.7, -0.2, 0.15, 0.55, 0.9, 1.3]
        bins_pot = [[1, 2, 3], [4, 5, 6]]
        taus_pot = [uniform_quantile_targets(1.0, 3), uniform_quantile_targets(0.8, 3)]
        β_m_pot, β_i_pot, ε_pot = 0.72, 0.81, 0.35
        S_code = sliced_quantile_potential(
            u_pot, bins_pot, taus_pot; β_mean = β_m_pot, β_intra = β_i_pot, ε = ε_pot)
        N_pot = length(u_pot)
        ū_pot = sum(u_pot) / N_pot
        S_e0 = sum(u_pot)^2 / (2 * N_pot)
        S_e1 = 0.0
        S_e2 = 0.0
        S_pair = 0.0
        for (b, idx) in enumerate(bins_pot)
            nb = length(idx)
            ū_b = sum(u_pot[a] for a in idx) / nb
            S_e1 += (1 - β_m_pot) / 2 * nb * (ū_b - ū_pot)^2
            S_e2 += (1 - β_i_pot) / 2 * sum((u_pot[a] - ū_b)^2 for a in idx)
            κ_b = _attenuation(taus_pot[b], ε_pot)
            for r in 1:nb, s in 1:nb

                S_pair += β_i_pot / (2 * nb * κ_b) *
                          abs(taus_pot[b][r] - taus_pot[b][s]) *
                          hypot(u_pot[idx[r]] - u_pot[idx[s]], ε_pot)
            end
        end
        @test isapprox(S_code, S_e0 + S_e1 + S_e2 + S_pair; rtol = 8 * eps(Float64))
        @test abs(S_code - (S_e0 - S_e1 + S_e2 + S_pair)) > 1e-3
        @test abs(S_code - (S_e0 + S_e1 - S_e2 + S_pair)) > 1e-3
        @test abs(S_code - (S_e0 + S_e1 + S_e2 - S_pair)) > 1e-1

        # 2. κ_b derivation subsection: κ^2 + ρ κ - 1 = 0 with closed-form positive root
        k_deriv_sec = extract_section(
            struct_txt,
            r"^###\s+Gradient, Hessian, and attenuation factor ``\\kappa_b``\s*$";
            level = 3)
        @test !isempty(k_deriv_sec)
        @test occursin(r"\\kappa\^2\s*\+\s*\\rho\s*\\kappa\s*-\s*1\s*=\s*0", k_deriv_sec)
        @test occursin(
            r"\\frac\{\\sqrt\{4\s*\+\s*\\rho\^2\}\s*-\s*\\rho\}\{2\}|\(\\sqrt\{4\s*\+\s*\\rho\^2\}\s*-\s*\\rho\)\s*/\s*2",
            k_deriv_sec)
        # Verify closed-form root against implementation across ρ values
        for (span, ε) in ((2.0, 0.01), (2.0, 0.5), (1.0, 0.75), (2.0, 2.0), (0.5, 1.5))
            taus = [-span / 2, span / 2]
            ρ = ε / (span / 2)
            κ_formula = (sqrt(4 + ρ^2) - ρ) / 2
            κ_code = _attenuation(taus, ε)
            @test isapprox(κ_code, κ_formula; rtol = 8 * eps(Float64))
            @test isapprox(κ_code^2 + ρ * κ_code - 1, 0.0; atol = 8 * eps(Float64))
        end

        # 3. Weight-squeeze matrix M derivation subsection (before the proposition block)
        m_deriv_sec = extract_section(
            struct_txt,
            r"^###\s+First-principles derivation of ``M`` and ``M\^\{-\\top\}``\s*$";
            level = 3)
        @test !isempty(m_deriv_sec)
        m_parts = split(m_deriv_sec, "\n!!! info \"Proposition (weight squeeze)\"")
        @test length(m_parts) == 2
        m_deriv_prose = m_parts[1]
        @test occursin(r"\\bar\{p\}_a\s*=\s*\\mu_a\s*\(\s*p_a\s*\+\s*c\s*\)", m_deriv_prose)
        @test occursin(
            r"c\s*=\s*\\frac\{1\}\{N\}\s*\\sum_\{[^}]+\}\^\{N\}\s*\(1\s*-\s*\\mu_[^)]+\)",
            m_deriv_prose)
        @test occursin(
            r"M\s*=\s*\\(?:operatorname\{diag\}|mathrm\{diag\})\(\\mu\)", m_deriv_prose)
        @test occursin(r"M\^\{-\s*\\top\}|M\^\{-\s*\\mathsf\{T\}\}", m_deriv_prose)
        @test occursin(r"Sherman[–-]Morrison", m_deriv_prose)
        # Verify M and M^{-T} algebra against canonical_weight_squeeze
        q_chk = [-0.6, 0.2, -0.1, 0.5]
        p_chk = [-0.3, 0.1, 0.4, -0.2]
        μ_chk = [0.7, 1.3, 0.9, 1.1]
        q_anc_chk = [-0.5, -0.5, 0.5, 0.5]
        qb, pb = canonical_weight_squeeze(q_chk, p_chk, μ_chk, q_anc_chk)
        N_chk = length(q_chk)
        c_shift = sum((1 .- μ_chk) .* p_chk) / N_chk
        M_mat = Diagonal(μ_chk) *
                (I + ones(N_chk) * transpose(ones(N_chk) .- μ_chk) / N_chk)
        @test isapprox(pb, μ_chk .* (p_chk .+ c_shift); rtol = 8 * eps(Float64))
        @test isapprox(pb, M_mat * p_chk; rtol = 8 * eps(Float64))
        @test isapprox(
            qb .- q_anc_chk, transpose(inv(M_mat)) * (q_chk .- q_anc_chk);
            rtol = 8 * eps(Float64))
        @test isapprox(det(M_mat), prod(μ_chk); rtol = 8 * eps(Float64))

        # 4. Strict ordering hypothesis in quantile limit
        @test occursin(
            r"u_\{a_1\}\s*<\s*(?:u_\{a_2\}\s*<\s*)?\\dots\s*<\s*u_\{a_\{n_b\}\}",
            struct_txt)
        @test occursin(r"strict(?:ly)?\s+order|no\s+ties"i, struct_txt)

        # 5. Non-periodic Euclidean caveat in structure.md
        @test occursin(r"Euclidean"i, struct_txt)
        @test occursin(r"\\mathbb\{R\}\^N", struct_txt)
        @test occursin(r"without\s+periodic\s+wrapping"i, struct_txt)
        @test occursin(r"wrapping[\s\S]{0,60}external"i, struct_txt)

        # 6. Composition-defect proposition: smoothness, domain z ∈ R^{2N}, flow existence on [0, t], \bar{W} only
        comp_sec = extract_section(
            struct_txt,
            r"^##\s+\[Composition with a later flow step\]\(@id sliced-composition-defect\)\s*$")
        @test !isempty(comp_sec)
        @test occursin("\\bar{W}", comp_sec)
        @test !occursin(r"\bW\b", replace(comp_sec, "\\bar{W}" => ""))
        @test occursin(r"smooth"i, comp_sec)
        @test occursin(r"\\mathbb\{R\}\^\{2N\}", comp_sec)
        @test occursin(r"\[0,\s*t\]", comp_sec)

        # 7. Graduate exercises (>= 3 numbered exercises; Exercise 4 excludes equal non-zero offsets)
        ex_sec = extract_section(
            struct_txt, r"^##\s+(?:\[)?Exercises(?:\]\(@id [^)]+\))?\s*$")
        @test !isempty(ex_sec)
        @test length(collect(eachmatch(r"(?m)^\d+\.\s+", ex_sec))) >= 3
        @test occursin(r"N\s*\\ge\s*2", ex_sec)
        @test occursin(
            r"x_1\s*-\s*x\^\{\\mathrm\{anc\}\}_1\s*\\ne\s*\\frac\{1\}\{N\}", ex_sec)
    end

    @testset "docs/src/sliced/algorithm.md: ε_p factor, slot definition, non-periodic caveat, defaults, 4-marker worked example" begin
        # 1. Explicit (1 - 1/n_x) factor for L_p and ε_p
        @test occursin(r"\(1\s*-\s*1/n_x\)|1\s*-\s*\\frac\{1\}\{n_x\}", algo_txt)
        @test occursin(
            r"L_p\s*=[\s\S]{0,120}V_\{\\max\}[\s\S]{0,40}(?:\(1\s*-\s*1/n_x\)|1\s*-\s*\\frac\{1\}\{n_x\})",
            algo_txt)

        # 2. Slot definition before first use, non-periodic caveat, and clean lift list structure
        def_m = match(r"\*\*slot\*\*|a\s+\*slot\*|called\s+a\s+(?:\*\*|\*)?slot"i, algo_txt)
        first_slot = findfirst(r"\bslot\b"i, algo_txt)
        @test def_m !== nothing && first_slot !== nothing &&
              def_m.offset <= first(first_slot)
        @test occursin(r"Euclidean"i, algo_txt)
        @test occursin(r"\\mathbb\{R\}\^N", algo_txt)
        @test occursin(r"without\s+periodic\s+wrapping"i, algo_txt)
        @test occursin(r"wrapping[\s\S]{0,60}external"i, algo_txt)

        lifts_sec = extract_section(
            algo_txt, r"^##\s+\[The lifts\]\(@id sliced-lifts\)\s*$")
        @test !isempty(lifts_sec)
        lifts_doc = Markdown.parse(lifts_sec)
        lifts_lists = filter(x -> x isa Markdown.List, lifts_doc.content)
        @test length(lifts_lists) == 1
        @test length(lifts_lists[1].items) == 4
        @test all(it -> !has_nested_list(it), lifts_lists[1].items)

        # 3. Constructor defaults table matches every field of SlicedQuantileRemap()
        m_def = SlicedQuantileRemap()
        param_sec = extract_section(
            algo_txt, r"^##\s+\[Parameters\]\(@id sliced-parameters\)\s*$")
        @test !isempty(param_sec)
        param_tables = Any[]
        collect_tables!(param_tables, Markdown.parse(param_sec))
        @test length(param_tables) == 1
        param_rows = Dict{String, String}()
        for row in param_tables[1].rows[2:end]
            param_rows[cell_plain(row[1])] = cell_plain(row[2])
        end
        function defaults_cell(key_rx::Regex)
            hits = [v for (k, v) in param_rows if occursin(key_rx, k)]
            @test length(hits) == 1
            isempty(hits) ? "" : hits[1]
        end
        box_def = defaults_cell(r"L_x.*V_\{\\max\}")
        @test isapprox(m_def.Lx, π; rtol = 8 * eps(Float64))
        @test occursin("\\pi", box_def)
        @test occursin(string(m_def.Vmax), box_def)

        slice_def = defaults_cell(r"B_v.*B_x")
        @test occursin("$(m_def.B_v), $(m_def.B_x)", slice_def)

        βq_def = defaults_cell(r"\\Psi_q")
        @test occursin(
            "$(@sprintf("%.2f", m_def.β_mean_q)), $(@sprintf("%.2f", m_def.β_intra_q))",
            βq_def)

        βp_def = defaults_cell(r"\\Psi_p")
        @test occursin(
            "$(@sprintf("%.2f", m_def.β_mean_p)), $(@sprintf("%.2f", m_def.β_intra_p))",
            βp_def)

        εq_def = defaults_cell(r"\\varepsilon_q")
        @test m_def.ε_q_spacings == 2.0
        @test occursin(
            Regex("\\b$(Int(m_def.ε_q_spacings))\\s*\\\\cdot\\s*\\(2\\s*L_x\\s*/\\s*n_v\\)"),
            εq_def)

        εp_def = defaults_cell(r"\\varepsilon_p")
        @test m_def.ε_p_spacings == 2.0
        @test occursin(
            Regex("\\b$(Int(m_def.ε_p_spacings))\\s*\\\\cdot\\s*\\(2\\s*L_p\\s*/\\s*n_x\\)"),
            εp_def)

        mult_def = defaults_cell(r"^multipliers$")
        @test occursin("h_x = $(m_def.hx)", mult_def)
        @test occursin("h_v = $(m_def.hv)", mult_def)
        @test occursin(
            Regex("floor\\s+$(replace(string(m_def.ratio_floor), "." => "\\."))\\b"),
            mult_def)
        @test occursin(Regex("\\b$(m_def.iterations)\\s+passes\\b"), mult_def)

        # 4. 4-marker hand-verifiable worked example matches SlicedRedistribution numerically
        wex_sec = extract_section(algo_txt, r"^##\s+.*Worked example.*$"i)
        @test !isempty(wex_sec)
        @test occursin("```@example", wex_sec)
        @test occursin("p̂ = round.(res.info.p̂; digits = 4)", wex_sec)
        wex_prose = strip_fenced_code(wex_sec)

        x = [-0.70, -0.30, 0.30, 0.70]
        v = [-0.8, -0.2, 0.3, 0.9]
        w = [0.20, 0.30, 0.35, 0.15]
        m = 1.0
        mk = Markers(x, v, w; m = m)
        p = momentum(mk)
        method = SlicedQuantileRemap(;
            Lx = 1.0, Vmax = 1.0, B_v = 2, B_x = 2,
            β_mean_q = 0.75, β_intra_q = 0.80, ε_q_spacings = 0.75,
            β_mean_p = 0.50, β_intra_p = 0.75, ε_p_spacings = 1.5,
            hx = 0.5, hv = 0.5)
        res = remap(method, mk)
        plan = res.info.plan

        @test plan.bins_v == [[1, 2], [3, 4]]
        @test plan.bins_x == [[1, 3], [2, 4]]
        @test isapprox(plan.ε_q, 0.75; rtol = 8 * eps(Float64))
        @test isapprox(plan.ε_p, 0.1875; rtol = 8 * eps(Float64))
        @test isapprox(_attenuation(plan.taus_x[1], plan.ε_q), 0.5; rtol = 8 * eps(Float64))
        @test isapprox(_attenuation(plan.taus_p[1], plan.ε_p), 0.5; rtol = 8 * eps(Float64))

        Hq = sliced_quantile_hessian(x, plan.bins_v, plan.taus_x;
            β_mean = plan.β_mean_q, β_intra = plan.β_intra_q, ε = plan.ε_q)
        eigs_q = eigvals(Symmetric(Hq))
        @test isapprox(eigs_q[1], 0.25; rtol = 8 * eps(Float64))
        @test isapprox(eigs_q[2], 1.0; rtol = 8 * eps(Float64))
        @test isapprox(eigs_q[3], 1.665499694687564; rtol = 1e-12)

        @test phase_quadrant_counts(x, v) == (2, 0, 2, 0)
        @test phase_quadrant_counts(res.markers.x, res.markers.v) == (1, 1, 1, 1)
        @test isapprox(sum(res.markers.w), 1.0; rtol = 8 * eps(Float64))
        @test isapprox(total_momentum(res.markers), total_momentum(mk); atol = 8 *
                                                                               eps(Float64))

        function frozen_4(z)
            st = apply_sliced_lift(plan, z[1:4], z[5:8])
            qb, pb = canonical_weight_squeeze(st.q̂, st.p̂, res.info.μ, plan.q_anc)
            vcat(qb, pb)
        end
        J4 = ForwardDiff.jacobian(frozen_4, vcat(x, p))
        @test maximum(abs, transpose(J4) * canonical_J(4) * J4 - canonical_J(4)) < 1e-13

        c_wex = sum((1 .- res.info.μ) .* res.info.p̂) / 4
        @test occursin(Regex("\\\\tilde\\{x\\}\\s*=\\s*" * tuple4_rx(res.info.q̃).pattern),
            wex_prose)
        @test occursin(
            Regex("\\\\lambda_2\\s*=[^`]*\\\\approx\\s*" *
                  replace(@sprintf("%.4f", eigs_q[3]), "." => "\\.") * "(?![0-9])"),
            wex_prose)
        @test occursin(
            Regex("\\\\tilde\\{p\\}[^`]*\\\\approx\\s*" * tuple4_rx(res.info.p̃).pattern),
            wex_prose)
        @test occursin(
            Regex("\\\\hat\\{x\\}\\s*\\\\approx\\s*" * tuple4_rx(res.info.q̂).pattern),
            wex_prose)
        @test occursin(
            Regex("\\\\hat\\{p\\}\\s*\\\\approx\\s*" * tuple4_rx(res.info.p̂).pattern),
            wex_prose)
        @test occursin(
            Regex("\\\\mu\\s*\\\\approx\\s*" * tuple4_rx(res.info.μ).pattern), wex_prose)
        @test occursin(
            Regex("c\\s*=[^`]*\\\\approx\\s*" *
                  replace(@sprintf("%.4f", c_wex), "." => "\\.") * "(?![0-9])"),
            wex_prose)
        @test occursin(
            Regex("\\\\bar\\{x\\}\\s*\\\\approx\\s*" * tuple4_rx(res.info.q̄).pattern),
            wex_prose)
        @test occursin(
            Regex("\\\\bar\\{v\\}\\s*\\\\approx\\s*" * tuple4_rx(res.markers.v).pattern),
            wex_prose)
        @test occursin(
            Regex("\\\\bar\\{w\\}\\s*\\\\approx\\s*" * tuple4_rx(res.markers.w).pattern),
            wex_prose)
    end

    @testset "docs/src/sliced/experiments.md: Vmax disclosure and benchmark invariants" begin
        remaps_sec = extract_section(exp_txt, r"(?m)^##\s+Remaps during the run\s*$")
        @test !isempty(remaps_sec)
        @test occursin("standard_method", remaps_sec)
        @test occursin(r"Vmax\s*=\s*2\.25|V_\{\\max\}\s*=\s*2\.25", remaps_sec)
        @test occursin("case_method", remaps_sec)
        @test occursin(
            r"maximum\(abs|largest\s+``?\\lvert\s*v\s*\\rvert|largest\s+``?\|v\|"i,
            remaps_sec)

        # Standard benchmark invariants checked by test/standard/results.jl
        @test occursin("## The checkerboard", exp_txt)
        @test occursin("## The long run", exp_txt)
        @test occursin(
            "the run of 2026-12-04, Julia 1.13.4, ParticleRemapping 0.1.0",
            replace(exp_txt, r"\s+" => " "))
    end

    @testset "docs/src/sliced/long-time.md: no-squeeze excursion consistency" begin
        nosq_lines = filter(l -> occursin("no squeeze (control)", l), split(long_txt, '\n'))
        @test length(nosq_lines) == 1
        @test occursin("| 0.361 | 0.361 |", only(nosq_lines))
    end

    @testset "docs/src/sliced/holes.md, failures.md, limitations.md: operator norm, probe setups, KDE wording, ω vs ω_N" begin
        # 1. ℓ² operator norm vs coordinatewise ℓ^∞ in holes.md, failures.md, limitations.md
        for txt in (holes_txt, fail_txt, lim_txt)
            @test occursin(r"\\ell\^2", txt)
            @test occursin(r"\\ell\^\{\\infty\}|\\ell\^\\infty|coordinatewise"i, txt)
            @test occursin(r"operator\s+norm|\\lVert.*\\nabla\^2\s*S.*-1.*\\rVert_2"i, txt)
        end
        @test occursin(
            r"\\frac\{1\}\{1\s*-\s*\\beta_\{\\mathrm\{intra\}\}\}|1\s*/\s*\(1\s*-\s*\\beta_\{\\mathrm\{intra\}\}\)",
            holes_txt)
        @test !occursin(r"1\s*\+\s*\\beta_\{\\mathrm\{intra\}\}", holes_txt)
        @test occursin("6.77", holes_txt)
        @test occursin("6.67", holes_txt)

        # 2. failures.md: exact probe setups in each probe section and Gaussian KDE positivity/underflow
        @test !occursin("vanished in the empty quadrants", fail_txt)
        rew_sec = extract_section(
            fail_txt,
            r"^##\s+\[Reweighting at fixed momenta\]\(@id sliced-failure-reweighting\)\s*$")
        @test !isempty(rew_sec)
        @test !occursin("vanished", rew_sec)
        @test occursin(r"strictly\s+positive"i, rew_sec)
        @test occursin(r"exponentially\s+small|underflow"i, rew_sec)

        marg_sec = extract_section(
            fail_txt,
            r"^##\s+\[Lifts of the marginals\]\(@id sliced-failure-marginal\)\s*$")
        wall_sec = extract_section(
            fail_txt,
            r"^##\s+\[A repulsion with a confining wall\]\(@id sliced-failure-wall\)\s*$")
        @test !isempty(marg_sec)
        @test !isempty(wall_sec)
        expected_angles = Set(["0", "\\pi/4", "\\pi/2", "3\\pi/4", "\\pi/6", "2\\pi/3"])
        for sec in (marg_sec, wall_sec)
            @test occursin(r"seed\s*=\s*42", sec)
            @test occursin(r"0\.5\s*\\cos\(\\pi\s*x_a\)\s*e\^\{-v_a\^2\}", sec)
            @test occursin(r"u_0\s*=\s*\\sqrt\{m\s*/\s*N\}", sec)
            angle_m = match(r"\\theta\s*\\in\s*\\\{([^}]+)\\\}", sec)
            @test angle_m !== nothing
            if angle_m !== nothing
                cleaned_angles = replace(angle_m.captures[1], r"\\,|\\;|\s+" => "")
                toks = split(cleaned_angles, ',')
                @test length(toks) == 6
                @test Set(toks) == expected_angles
            end
        end
        @test occursin(r"\\alpha\s*u_0\^2", wall_sec)
        @test occursin(r"\\sigma\s*u_0", wall_sec)
        @test occursin(r"k_w\s*/\s*u_0\^4", wall_sec)

        # 3. limitations.md: ω on (x, p) vs ω_N on (x, v, w) and non-periodic caveat
        prop_sec = extract_section(
            lim_txt, r"^##\s+\[Properties\]\(@id sliced-properties\)\s*$")
        @test !isempty(prop_sec)
        @test occursin("\\omega_N", prop_sec)
        @test occursin(r"\\omega\b", prop_sec)
        @test occursin("(x, p)", prop_sec)
        @test occursin("(x, v, w)", prop_sec)
        @test occursin(r"Euclidean"i, lim_txt)
        @test occursin(r"\\mathbb\{R\}\^N", lim_txt)
        @test occursin(r"without\s+periodic\s+wrapping"i, lim_txt)
        @test occursin(r"wrapping[\s\S]{0,60}external"i, lim_txt)
    end

    @testset "docs/src/verification/sliced.md: standard/PIC tests, K-codes, known-issues link, ε_p factor" begin
        @test occursin("@ref verification-known-issues", verif_txt)
        @test occursin("test/standard/", verif_txt)
        @test occursin("test/standard/pic_run.jl", verif_txt)
        @test occursin("test/verification/sliced_docs.jl", verif_txt)
        @test occursin(r"\(1\s*-\s*1/n_x\)|1\s*-\s*\\frac\{1\}\{n_x\}", verif_txt)
        for kcode in (
            "K5", "K6", "K7", "K27", "K46",
            "K56", "K57", "K61", "K62", "K63", "K64", "K65"
        )
            @test occursin(Regex("\\b$kcode\\b"), verif_txt)
        end
    end

    @testset "Cross-page invariants: zero K-codes/local paths/ranking words, clean AST and tables, valid @ref links" begin
        anchors, headings = all_doc_anchors_and_headings(SLICED_DOCS)

        # Tutorial pages: zero bare K-codes, zero local paths, zero raw test/*.jl paths, zero ranking words
        for (name, txt) in pages
            @test !occursin(r"\bK\d+\b", txt)
            @test !occursin("~/", txt)
            @test !occursin("/Users/", txt)
            @test !occursin(r"\btest/[A-Za-z0-9_/]+\.jl\b", txt)
            @test !occursin(r"\b(best|winner|outperform\w*|superior)\b"i, txt)
        end

        # Verification page: zero local filesystem paths
        @test !occursin("~/", verif_txt)
        @test !occursin("/Users/", verif_txt)

        # All 10 files: full Markdown AST backtick check, table integrity, and valid @ref links
        for (name, txt) in all_pages
            doc = Markdown.parse(txt)
            @test !node_has_unparsed_backticks(doc)

            tables = Any[]
            collect_tables!(tables, doc)
            for tbl in tables
                ncols = length(tbl.rows[1])
                for row in tbl.rows
                    @test length(row) == ncols
                end
            end
            for line in split(txt, '\n')
                startswith(line, '|') || continue
                for m in eachmatch(r"``[^`\n]+``", line)
                    @test !occursin('|', m.match)
                end
            end

            links = Markdown.Link[]
            collect_links!(links, doc)
            for lk in links
                (lk.url == "@ref" || startswith(lk.url, "@ref ")) || continue
                is_code = length(lk.text) == 1 && lk.text[1] isa Markdown.Code
                if is_code
                    spec = lk.url == "@ref" ? strip(lk.text[1].code) : strip(lk.url[6:end])
                    ok_def, ok_doc = binding_documented(spec)
                    @test ok_def
                    @test ok_doc
                elseif startswith(lk.url, "@ref ")
                    target = strip(lk.url[6:end])
                    @test target in anchors || target in headings
                else
                    heading = strip(cell_plain(lk.text))
                    @test heading in headings
                end
            end
        end
    end
end
