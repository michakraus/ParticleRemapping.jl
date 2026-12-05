# Structural, citation, mathematical-invariant, and worked-example tests for the
# Gauge rezoning and canonical transport chapter (`docs/src/remapping/*.md`, excluding
# `library.md`) and its verification ledger (`docs/src/verification/remapping.md`).

using ParticleRemapping
using ForwardDiff
using LinearAlgebra
using Random
using Test

const Markdown = Base.loaded_modules[Base.PkgId(
    Base.UUID("d6f4376e-aef5-505a-96c1-9c027394607a"), "Markdown")]

const REMAP_REPO = normpath(joinpath(@__DIR__, "..", ".."))
const REMAP_DOCS = joinpath(REMAP_REPO, "docs", "src")
const REMAP_DIR = joinpath(REMAP_DOCS, "remapping")

const REMAP_INDEX_MD = joinpath(REMAP_DIR, "index.md")
const REMAP_GAUGE_MD = joinpath(REMAP_DIR, "gauge.md")
const REMAP_TRANSPORT_MD = joinpath(REMAP_DIR, "transport.md")
const REMAP_ALGORITHM_MD = joinpath(REMAP_DIR, "algorithm.md")
const REMAP_EXAMPLES_MD = joinpath(REMAP_DIR, "examples.md")
const REMAP_EXPERIMENTS_MD = joinpath(REMAP_DIR, "experiments.md")
const REMAP_LIMITATIONS_MD = joinpath(REMAP_DIR, "limitations.md")
const REMAP_VERIFICATION_MD = joinpath(REMAP_DOCS, "verification", "remapping.md")

const REMAP_TUTORIAL_PAGES = (
    ("remapping/index.md", REMAP_INDEX_MD),
    ("remapping/gauge.md", REMAP_GAUGE_MD),
    ("remapping/transport.md", REMAP_TRANSPORT_MD),
    ("remapping/algorithm.md", REMAP_ALGORITHM_MD),
    ("remapping/examples.md", REMAP_EXAMPLES_MD),
    ("remapping/experiments.md", REMAP_EXPERIMENTS_MD),
    ("remapping/limitations.md", REMAP_LIMITATIONS_MD)
)

const REMAP_ALL_PAGES = (
    REMAP_TUTORIAL_PAGES...,
    ("verification/remapping.md", REMAP_VERIFICATION_MD)
)

const PR_DOC_MODULES = (
    ParticleRemapping,
    ParticleRemapping.Projection,
    ParticleRemapping.Redistribution,
    ParticleRemapping.Remapping,
    ParticleRemapping.SlicedRedistribution
)

read_lf(path) = replace(read(path, String), "\r\n" => "\n")

function strip_fenced_code(text::AbstractString)
    out = String[]
    in_fence = false
    fence_char = '`'
    fence_len = 0
    for line in split(text, '\n')
        stripped = lstrip(line)
        if !in_fence
            m = match(r"^(`{3,}|~{3,})", stripped)
            if m !== nothing
                in_fence = true
                fence_char = first(m.captures[1])
                fence_len = length(m.captures[1])
                continue
            end
            push!(out, line)
        else
            m = match(r"^(`{3,}|~{3,})[ \t]*$", stripped)
            if m !== nothing && first(m.captures[1]) == fence_char &&
               length(m.captures[1]) >= fence_len
                in_fence = false
            end
        end
    end
    join(out, '\n')
end

function strip_code(text::AbstractString)
    cleaned = strip_fenced_code(text)
    cleaned = replace(cleaned, r"``[^`\n]+``" => "")
    replace(cleaned, r"`[^`\n]+`" => "")
end

function extract_section(text::AbstractString, heading_rx::Regex; level::Int = 2)
    m = match(heading_rx, text)
    m === nothing && return ""
    rest = text[(m.offset + ncodeunits(m.match)):end]
    stop_rx = level == 3 ? r"(?m)^#{2,3}\s+" : r"(?m)^##\s+"
    next_h = match(stop_rx, rest)
    next_h === nothing ? rest : rest[1:(next_h.offset - 1)]
end

function collect_tables!(out::Vector{Markdown.Table}, node)
    if node isa Markdown.Table
        push!(out, node)
    elseif node isa Markdown.MD || node isa Markdown.Admonition ||
           node isa Markdown.BlockQuote
        for child in node.content
            collect_tables!(out, child)
        end
    elseif node isa Markdown.List
        for item in node.items
            for child in item
                collect_tables!(out, child)
            end
        end
    end
    out
end

function all_tables(text::AbstractString)
    collect_tables!(Markdown.Table[], Markdown.parse(text))
end

function has_unparsed_math(cell)
    for el in cell
        if el isa AbstractString && occursin("``", el)
            return true
        elseif (el isa Markdown.Bold || el isa Markdown.Italic || el isa Markdown.Link) &&
               has_unparsed_math(el.text)
            return true
        end
    end
    false
end

function extract_cite_keys(text::AbstractString)
    keys_found = Set{String}()
    cleaned = strip_code(text)
    for m in eachmatch(r"\[([^\]\[\n]+)\]\(@cite[a-z]*\*?(?:\s+([^)\n]+))?\)"i, cleaned)
        raw = m.captures[2] !== nothing ? m.captures[2] : split(m.captures[1], ';')[1]
        for tok in split(raw, ',')
            k = strip(tok)
            !isempty(k) && push!(keys_found, k)
        end
    end
    keys_found
end

function bib_keys(bib_path::AbstractString)
    txt = read_lf(bib_path)
    Set(String(m.captures[1]) for m in eachmatch(r"(?m)^@[a-zA-Z]+\{([^,\s]+),", txt))
end

function all_doc_anchors(docs_dir::AbstractString)
    anchors = Set{String}()
    for (root, _, files) in walkdir(docs_dir)
        for f in files
            endswith(f, ".md") || continue
            txt = strip_fenced_code(read_lf(joinpath(root, f)))
            for m in eachmatch(r"\(@id\s+([^)\s]+)\)", txt)
                push!(anchors, String(m.captures[1]))
            end
        end
    end
    anchors
end

function all_doc_headings(docs_dir::AbstractString)
    headings = Set{String}()
    for (root, _, files) in walkdir(docs_dir)
        for f in files
            endswith(f, ".md") || continue
            txt = strip_fenced_code(read_lf(joinpath(root, f)))
            for m in eachmatch(r"(?m)^#{1,6}\s+(.+?)\s*$", txt)
                raw = strip(m.captures[1])
                id_m = match(r"^\[(.+)\]\(@id\s+[^)\s]+\)$", raw)
                push!(headings, String(id_m === nothing ? raw : strip(id_m.captures[1])))
            end
        end
    end
    headings
end

function current_module_of(text::AbstractString)
    m = match(r"(?ms)```@meta\s.*?CurrentModule\s*=\s*([A-Za-z0-9_.]+).*?```", text)
    m === nothing && return ParticleRemapping
    parts = Symbol.(split(strip(m.captures[1]), '.'))
    mod = ParticleRemapping
    start_i = parts[1] == :ParticleRemapping ? 2 : 1
    for i in start_i:length(parts)
        mod = getfield(mod, parts[i])
    end
    mod
end

function binding_documented(spec::AbstractString, default_mod::Module)
    parts = Symbol.(split(spec, '.'))
    if length(parts) == 1
        sym = parts[1]
        for mod in (default_mod, ParticleRemapping)
            isdefined(mod, sym) || continue
            val = getfield(mod, sym)
            if haskey(Base.Docs.meta(mod), Base.Docs.Binding(mod, sym))
                return (true, true)
            end
            for m in PR_DOC_MODULES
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
            return (true, false)
        end
        return (false, false)
    end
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
    for m in PR_DOC_MODULES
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

@testset "Remapping tutorial and verification documentation" begin
    texts = Dict(name => read_lf(path) for (name, path) in REMAP_ALL_PAGES)
    index_txt = texts["remapping/index.md"]
    gauge_txt = texts["remapping/gauge.md"]
    transport_txt = texts["remapping/transport.md"]
    algo_txt = texts["remapping/algorithm.md"]
    examples_txt = texts["remapping/examples.md"]
    exp_txt = texts["remapping/experiments.md"]
    lim_txt = texts["remapping/limitations.md"]
    ver_txt = texts["verification/remapping.md"]

    @testset "Preserved anchors, players, and video embeds" begin
        expected_anchors = (
            "remapping/index.md" => ("remap-overview",),
            "remapping/gauge.md" => ("remap-gauge", "remap-charge-example"),
            "remapping/transport.md" => ("remap-transport", "remap-limit",
                "remap-lift-example"),
            "remapping/algorithm.md" => ("remap-algorithm", "remap-gauge-algorithm",
                "remap-eight-example", "remap-matching", "remap-five-example",
                "remap-comparison"),
            "remapping/examples.md" => ("remap-examples", "remap-gauge-example",
                "remap-transport-example"),
            "remapping/experiments.md" => ("remap-experiments",),
            "remapping/limitations.md" =>
                ("remap-limitations-page", "remapping-properties",
                    "remapping-limitations", "remapping-known-issues",
                    "remapping-open-questions", "remapping-higher-dimensions"),
            "verification/remapping.md" => ("remap-verification",)
        )
        @test sum(length(last(p)) for p in expected_anchors) == 23
        for (page, ids) in expected_anchors
            for id in ids
                @test occursin("(@id $id)", texts[page])
            end
        end

        # Algorithm players on remapping/index.md
        @test count("<script setup>", index_txt) == 1
        @test count("write_algorithm_player(\".\", ", index_txt) == 2
        for key in ("gauge", "transport")
            @test count("import $key from './algorithm-$key.json'", index_txt) == 1
            @test count("<AlgorithmPlayer :player=\"$key\" />", index_txt) == 1
            @test count("algorithm_svg(:$key)", index_txt) == 1
        end

        # Basic-page links between Example heading and first @example in remapping/index.md
        idx_lines = split(index_txt, '\n')
        h_idx = findfirst(l -> startswith(l, "## ") && occursin("Example", l), idx_lines)
        @test h_idx !== nothing
        e_idx = findnext(startswith("```@example"), idx_lines, h_idx)
        @test e_idx !== nothing
        region = join(idx_lines[h_idx:e_idx], "\n")
        @test [m[1] for m in eachmatch(r"@ref (basic-[\w-]+)\)", region)] ==
              ["basic-gauge", "basic-transport"]
        @test [m[1] for m in eachmatch(r"@ref (basic-[\w-]+)\)", index_txt)] ==
              ["basic-gauge", "basic-transport"]

        # Exact 16 video embeds across the 7 tutorial pages
        expected_videos = (
            "remapping/index.md" => [
                "remapping-gauge-stages.mp4",
                "remapping-transport-stages.mp4"
            ],
            "remapping/gauge.md" => ["remapping-ex1-fold.mp4"],
            "remapping/algorithm.md" => [
                "remapping-ex2-homotopy.mp4",
                "remapping-ex4-matching.mp4"
            ],
            "remapping/examples.md" => [
                "remapping-gauge-homotopy.mp4",
                "remapping-ex3-lift.mp4"
            ],
            "remapping/experiments.md" => [
                "checkerboard-gauge.mp4",
                "checkerboard-transport-positive.mp4",
                "checkerboard-transport-represented.mp4",
                "long-run-gauge.mp4",
                "long-run-transport-positive.mp4",
                "long-run-transport-represented.mp4",
                "remap-history-gauge.mp4",
                "remap-history-transport-positive.mp4",
                "remap-history-transport-represented.mp4"
            ]
        )
        @test sum(length(last(p)) for p in expected_videos) == 16
        for (page, vids) in expected_videos
            lines = [strip(l)
                     for l in split(texts[page], '\n') if occursin("<video", l)]
            tags = ["<video src=\"./$v\" controls loop muted playsinline style=\"width:100%\"></video>"
                    for v in vids]
            @test length(lines) == length(tags)
            @test Set(lines) == Set(tags)
        end

        # Key standard-benchmark invariants on remapping/experiments.md
        @test occursin("## The checkerboard", exp_txt)
        @test occursin("## The long run", exp_txt)
        exp_flat = replace(exp_txt, r"\s+" => " ")
        @test occursin("the run of 2026-12-04, Julia 1.13.4, ParticleRemapping 0.1.0",
            exp_flat)
        @test occursin("empty node", exp_flat)
        @test occursin(r"(?<![\w.])16(?![\w]|\.\d)", exp_txt)
    end

    @testset "Verified citations and graduate exercises" begin
        valid_bib = bib_keys(joinpath(REMAP_DOCS, "refs.bib"))
        chapter_cites = Set{String}()
        for (name, _) in REMAP_TUTORIAL_PAGES
            cites = extract_cite_keys(texts[name])
            for k in cites
                @test k in valid_bib
            end
            union!(chapter_cites, cites)
        end
        for required_key in (
            "NocedalWright:2006",
            "Corless:1996",
            "Low:1958",
            "Kraus:2017gempic",
            "HairerLubichWanner:2006"
        )
            @test required_key in chapter_cites
        end
        @test "NocedalWright:2006" in extract_cite_keys(gauge_txt)
        @test "Corless:1996" in extract_cite_keys(gauge_txt)

        # Graduate exercises across the chapter and per theory page
        ex_rx = r"(?m)^##\s+(?:\[)?Exercises(?:\]\(@id [^)]+\))?\s*$"
        gauge_ex = extract_section(gauge_txt, ex_rx)
        transport_ex = extract_section(transport_txt, ex_rx)
        n_gauge_ex = length(collect(eachmatch(r"(?m)^\d+\.\s+", gauge_ex)))
        n_transport_ex = length(collect(eachmatch(r"(?m)^\d+\.\s+", transport_ex)))
        @test n_gauge_ex >= 3
        @test n_transport_ex >= 3
        @test n_gauge_ex + n_transport_ex >= 6

        # Exercise 3 in gauge.md requires an infeasible-start step when c(μ) != 0
        @test !occursin(r"\bfeasible-start\b"i, gauge_ex)
        @test occursin(r"\binfeasible-start\s+Newton\s+step"i, gauge_ex)
        # Confirm numerically that a feasible start (c = 0, H > 0) has ∇J'Δμ = -Δμ' H Δμ <= 0
        grid_f = PeriodicGrid(2π, 4)
        mk_f = Markers([0.5, 1.8, 3.4, 5.1], [0.5, -0.6, 1.4, -3.0],
            [0.1, 0.4, 0.4, 0.1]; m = 1.0)
        prob_f = GaugeRezoningProblem(grid_f, mk_f; K = (0, 2))
        μ_f = zeros(length(mk_f))
        c_f, G_f = gauge_constraints(prob_f, μ_f)
        H_f = gauge_hessian(prob_f, μ_f, zeros(2 * grid_f.Ng))
        gJ_f = gauge_objective_gradient(prob_f, μ_f, 1.0)
        Δμ_f, _ = gauge_newton_step(H_f, G_f, gJ_f, c_f; solver = :schur)
        @test maximum(abs, c_f) == 0.0
        @test dot(gJ_f, Δμ_f) ≈ -dot(Δμ_f, H_f .* Δμ_f) rtol = 8 * eps(Float64)
        @test dot(gJ_f, Δμ_f) <= 0.0

        # Exercise 1 in transport.md treats cumulative_current_error as unsigned
        @test !occursin("compare its sign and size against", transport_ex)
        @test occursin("signed numerator", transport_ex)
    end

    @testset "Exact transport and lift formulas in examples.md and transport.md" begin
        @test !occursin("J_+^{-1/2}", examples_txt)
        transport_ex_sec = extract_section(examples_txt,
            r"(?m)^##\s+\[The canonical transport of a separable density\]\(@id remap-transport-example\)\s*$")
        @test !isempty(transport_ex_sec)
        @test occursin("a = J^{-1/2}", transport_ex_sec)

        @test !occursin("J_\\pm^f = J(X) / \\sqrt{2\\pi}", transport_txt)
        @test occursin("J_\\pm^f = \\pm J(X) / \\sqrt{2\\pi}", transport_txt)

        # Negative-branch cumulative integrals F_X(V) and Φ_X(P) remain positive for V < 0, P < 0
        @test !occursin("both integrals are negative", transport_txt)
        @test !occursin("(J_-^f(X), 0]", transport_txt)
        @test !occursin("F_X(V) = -J(X)", transport_txt)
        @test !occursin("the negative of this expression for ``P < 0``", transport_txt)
        @test occursin(r"\[0,\s*(?:\||\\lvert)\s*J_\-\^f\(X\)\s*(?:\||\\rvert)\)",
            transport_txt)
        @test occursin(r"\[0,\s*(?:\||\\lvert)\s*J_\-\^\\psi\(X\)\s*(?:\||\\rvert)\)",
            transport_txt)
        @test occursin("F_X(V) = J(X) \\, G(|V|)", transport_txt)
        @test occursin("for both ``P > 0`` and ``P < 0``", transport_txt)

        # Numerical verification of positive negative-branch F_X(V) and Φ_X(P)
        J_neg(x) = cosine_profile(x)
        M_neg(v) = exp(-v^2 / 2) / sqrt(2π)
        X_neg, V_neg = 0.8, -1.3
        F_neg = ParticleRemapping.Remapping.simpson_rule(
            u -> J_neg(X_neg) * M_neg(u) * u, 0.0, V_neg; n = 400)
        @test F_neg > 0
        @test F_neg ≈ J_neg(X_neg) * maxwellian_current(abs(V_neg)) rtol = 1e-10
        m_neg, w_neg, t_neg, x_neg, P_neg = 1.0, 0.1, 1.5, 0.7, -0.12
        _, dφ_neg = admissible_lift(x_neg, t_neg)
        ñ_neg(P) = J_neg(x_neg) * M_neg(P * dφ_neg / (m_neg * w_neg)) / (m_neg * w_neg^2)
        Φ_neg = ParticleRemapping.Remapping.simpson_rule(
            p -> ñ_neg(p) * p / m_neg, 0.0, P_neg; n = 400)
        @test Φ_neg > 0
        @test Φ_neg ≈
              (J_neg(x_neg) / dφ_neg^2) *
              maxwellian_current(abs(P_neg * dφ_neg / (m_neg * w_neg))) rtol = 1e-10
    end

    @testset "Equilibrated Schur solver, guards, and constructor defaults" begin
        # Gauge and algorithm pages document Jacobi-equilibrated pinv, D with |H|^{-1},
        # D^{-1} S D^{-1}, rank-deficient G, and ArgumentError guards
        equil_D_rx = r"D\s*=\s*\\operatorname\{diag\}(?:\\!\\big)?\(\s*\\mathsf\{G\}\s*(?:\\,\s*)?(?:\|H\||\\lvert\s*H\s*\\rvert)\^\{-1\}\s*(?:\\,\s*)?\\mathsf\{G\}\^\\top\s*(?:\\big)?\)\^\{1/2\}"
        pinv_DSD_rx = r"\\operatorname\{pinv\}(?:\\!\\big)?\(\s*D\^\{-1\}\s*S\s*D\^\{-1\}\s*;\s*\\,\s*\\text\{rtol\}\s*=\s*10\^\{-10\}\s*(?:\\big)?\)"
        for txt in (gauge_txt, algo_txt)
            @test occursin("pinv", txt)
            @test occursin(r"1e-10|10\^\{-10\}", txt)
            @test occursin(r"Jacobi|equilibrat"i, txt)
            @test occursin(equil_D_rx, txt)
            @test occursin(r"D\^\{-1\}\s*S\s*D\^\{-1\}", txt)
            @test occursin(pinv_DSD_rx, txt)
            @test occursin(r"rank[- ]deficient"i, txt)
            @test occursin("ArgumentError", txt)
            @test occursin(r"non-finite"i, txt)
            @test occursin(
                r"zero[- ]scale|scale(?:s)?\s+(?:is|are|of)?\s*zero|empty[- ]node"i,
                txt)
        end
        @test occursin(r"\\max\s*\(\s*1\s*,\s*\\max\s*\\lvert\s*\\alpha\s*\\rvert\s*\)",
            algo_txt) ||
              occursin(r"\\max\s*\(\s*1\s*,\s*\\max\s*\|\s*\\alpha\s*\|\s*\)", algo_txt)
        @test occursin(r"\\kappa\(S\)", algo_txt)
        @test occursin(r"8\s*\\varepsilon", algo_txt)

        # limitations.md documents equilibrated SVD pinv, empty-node ArgumentError guard,
        # and exact rounded 3d3v full-stress dense LU operation count
        @test occursin(r"Jacobi-equilibrated\s+SVD"i, lim_txt)
        @test occursin("pinv", lim_txt)
        @test occursin("ArgumentError", lim_txt)
        @test occursin(r"empty\s+node"i, lim_txt)
        @test !occursin("8.1 \\times 10^{15}", lim_txt)
        @test occursin("8.0 \\times 10^{15}", lim_txt)
        dense_stress_flops = (2 / 3) * float(7 * 32^3)^3
        @test round(dense_stress_flops / 1e15; digits = 1) == 8.0

        # Live constructor defaults agree with documented defaults
        g_def = GaugeRezoning(PeriodicGrid(2π, 4))
        @test g_def.K == (0, 2)
        @test g_def.s == 1.0
        @test g_def.dτ0 == 0.05
        @test g_def.dτmin == 1e-3
        @test g_def.tol == 1e-13
        @test g_def.steptol == 1e-10
        @test g_def.maxit == 30
        @test g_def.solver === :schur
        @test occursin("`K = (0, 2)`", algo_txt)
        @test occursin("`s = 1`", algo_txt)
        @test occursin("`dτ0 = 0.05`", algo_txt)
        @test occursin("`dτmin = 1e-3`", algo_txt)
        @test occursin("`tol = 1e-13`", algo_txt)
        @test occursin("`steptol = 1e-10`", algo_txt)
        @test occursin("`maxit = 30`", algo_txt)
        @test occursin("`solver = :schur`", algo_txt)

        dt_def = DensityTarget(
            PeriodicGrid(2π, 4), (x, v) -> exp(-v^2 / 2) / sqrt(2π); vmax = 6.0)
        @test length(dt_def.V) - 1 == 400
        @test occursin("`nx = 8`", algo_txt)
        @test occursin("`nv = 400`", algo_txt)
    end

    @testset "DensityTarget documentation across tutorial and verification pages" begin
        for page in (
            "remapping/index.md",
            "remapping/transport.md",
            "remapping/algorithm.md",
            "remapping/limitations.md",
            "verification/remapping.md"
        )
            @test occursin("DensityTarget", texts[page])
        end
        @test occursin("cell_cumulative_current", algo_txt)
        @test occursin("SeparableMaxwellianTarget", algo_txt)

        # algorithm.md includes a runnable @example demonstrating DensityTarget on a non-separable density
        dt_examples = [m.match
                       for m in eachmatch(r"(?ms)^```@example[^\n]*\n.*?^```", algo_txt)
                       if occursin("DensityTarget(", m.match)]
        @test !isempty(dt_examples)
        @test any(
            b -> occursin("CurrentQuantileMatching(", b) &&
                 occursin("cell_current_total(", b),
            dt_examples)
        # Verify the non-separable shifted Maxwellian yields asymmetric branch totals
        grid_ns = PeriodicGrid(2π, 8)
        f_ns(x, v) = (1 + 0.3 * cos(x)) * exp(-(v - 0.3 * sin(x))^2 / 2) / sqrt(2π)
        dt_ns = DensityTarget(grid_ns, f_ns; vmax = 6.0)
        @test cell_current_total(dt_ns, 2, 1) > cell_current_total(dt_ns, 2, -1)
        @test cell_current_total(dt_ns, 6, -1) > cell_current_total(dt_ns, 6, 1)

        # limitations.md documents both SeparableMaxwellianTarget and DensityTarget
        # in Limitations and Implementation in the package without separable-only claims
        @test !occursin("SeparableMaxwellianTarget) only", lim_txt)
        @test !occursin(r"separable\s+density[^\n.]*only"i, lim_txt)
        @test !occursin(r"target\s+density\s+is\s+the\s+separable"i, lim_txt)
        lim_sec = extract_section(
            lim_txt, r"(?m)^##\s+\[Limitations\]\(@id remapping-limitations\)\s*$")
        impl_sec = extract_section(
            lim_txt, r"(?m)^###\s+Implementation in the package\s*$"; level = 3)
        @test occursin("DensityTarget", lim_sec)
        @test occursin("DensityTarget", impl_sec)

        # Verification page notes the DensityTarget testset
        @test occursin(r"DensityTarget"i, ver_txt)
        @test occursin("test/remapping/transport.jl", ver_txt)
    end

    @testset "Mathematical derivations and numerical verification" begin
        # 1. l1 merit directional derivative derivation in gauge.md
        @test occursin(r"D\\Psi_\\nu", gauge_txt)
        @test occursin(r"H_a\s*>\s*0|H\s*>\s*0", gauge_txt)
        @test occursin(r"\\nu\s*>", gauge_txt)
        @test occursin(r"t\s*>\s*10\^\{-10\}", gauge_txt)
        # Negative quadratic term appears in both the proposition statement and proof, never with +
        neg_quad_matches = collect(eachmatch(
            r"D\\Psi_\\nu\(\\mu\)\[\\Delta\\mu\]\s*\n?\s*\\le\s*-\s*\\sum_\{a=1\}\^\{N\}\s*H_a\s*\(\\Delta\\mu_a\)\^2",
            gauge_txt))
        @test length(neg_quad_matches) >= 2
        @test !occursin(r"\\le\s*\+\s*\\sum", gauge_txt)
        # Numerical check against gauge_newton_step and gauge_merit
        rng = Xoshiro(42)
        grid = PeriodicGrid(2π, 4)
        mk = Markers(2π .* rand(rng, 40),
            (0.3 .+ 1.5 .* rand(rng, 40)) .* rand(rng, (-1, 1), 40),
            0.2 .+ rand(rng, 40); m = 1.2)
        prob = GaugeRezoningProblem(grid, mk; K = (0, 2))
        μ = 0.1 .* randn(rng, 40)
        α = 0.01 .* randn(rng, 8)
        c, G = gauge_constraints(prob, μ)
        gJ = gauge_objective_gradient(prob, μ, 0.5)
        H = gauge_hessian(prob, μ, α)
        @test all(>(0), H)
        Δμ, αn = gauge_newton_step(H, G, gJ, c; solver = :schur)
        ν = 2 * maximum(abs.(αn .* prob.scale))
        D_exact = dot(gJ, Δμ) - ν * sum(abs.(c) ./ prob.scale)
        D_kkt = -dot(Δμ, H .* Δμ) + dot(αn, c) - ν * sum(abs.(c) ./ prob.scale)
        D_bound = -sum(H .* Δμ .^ 2) -
                  sum((ν .- abs.(αn .* prob.scale)) .* (abs.(c) ./ prob.scale))
        @test D_exact ≈ D_kkt rtol = 8 * eps(Float64)
        @test D_exact <= D_bound + 8 * eps(Float64) * abs(D_bound)
        @test D_bound < 0
        ε = 1e-7
        D_fd = (gauge_merit(prob, μ .+ ε .* Δμ, 0.5, ν) -
                gauge_merit(prob, μ, 0.5, ν)) / ε
        @test D_fd ≈ D_exact rtol = 1e-5

        # 2. Exact 1/e no-fold weight threshold derivation in gauge.md
        @test occursin("For ``A \\neq 0``", gauge_txt)
        @test occursin(r"\\lim_\{\\beta\s*\\to\s*\\infty\}\s*c\^\{\(0\)\}\(A_\{\\lim\}\)",
            gauge_txt)
        @test occursin(r"e\s*w_\{\\text\{end\}|\\mathrm\{end\}\}\s*-\s*\\sum", gauge_txt) ||
              occursin(r"e\s*\\,?\s*w_\{\\mathrm\{end\}\}\s*-\s*\\sum", gauge_txt) ||
              occursin(r"e\s*\\,?\s*w_\{\\text\{end\}\}\s*-\s*\\sum", gauge_txt)
        @test occursin("1/e", gauge_txt)
        @test occursin("0.3679", gauge_txt)
        # Both directions of the 1/e threshold are bound to their exact conclusions
        @test occursin(
            r"(?s)w_\{\\mathrm\{end\}\}\s*/\s*\\sum_a\s*w_a\s*<\s*1/e.{0,220}finite fold scale\s*``\\beta_f",
            gauge_txt)
        @test occursin(
            r"(?s)w_\{\\mathrm\{end\}\}\s*/\s*\\sum_a\s*w_a\s*\\ge\s*1/e.{0,220}no fold occurs",
            gauge_txt)
        # Numerical check across both sides of 1/e
        ex_fold = charge_constraint_example()
        @test (ex_fold.w[1] + ex_fold.w[end]) / sum(ex_fold.w) < exp(-1)
        @test isapprox(charge_fold(ex_fold), 1.3205; atol = 5e-5)
        ex_below = charge_constraint_example(; w = [0.18, 0.32, 0.32, 0.18])
        @test (ex_below.w[1] + ex_below.w[end]) / sum(ex_below.w) < exp(-1)
        @test charge_fold(ex_below; βmax = 50.0) > 1.0
        ex_nofold = charge_constraint_example(; w = [0.3, 0.2, 0.4, 0.1])
        @test (ex_nofold.w[1] + ex_nofold.w[end]) / sum(ex_nofold.w) >= exp(-1)
        c_lim_100 = charge_constraint_residual(
            ex_nofold, charge_multiplier_limit(ex_nofold, 100.0), 100.0)
        @test isapprox(c_lim_100, 0.4 * exp(1) - 1.0; atol = 1e-6)
        @test c_lim_100 > 0

        # 3. d-dimensional spherical Jacobian derivation in limitations.md
        @test occursin(
            r"\\mathrm\{d\}\^d\s*V\s*=\s*r\^\{d-1\}\s*\\,\s*\\mathrm\{d\}r\s*\\,\s*\\mathrm\{d\}\\theta",
            lim_txt)
        @test occursin(
            r"\\mathrm\{d\}\^d\s*P\s*=\s*\\rho\^\{d-1\}\s*\\,\s*\\mathrm\{d\}\\rho\s*\\,\s*\\mathrm\{d\}\\theta",
            lim_txt)
        @test occursin(
            r"\\mathrm\{d\}\^d\s*P\s*\n\s*=\s*\\rho\^\{d-1\}\s*\\,\s*\\mathrm\{d\}\\rho\s*\\,\s*\\mathrm\{d\}\\theta\s*\n\s*=\s*\(m W r\)\^\{d-1\}",
            lim_txt)
        @test occursin(r"m\^d\s*W\^\{d-1\}\s*\\partial_r\s*\(W\s*r\)", lim_txt)
        # Numerical check in d = 3 via ForwardDiff
        m3 = 1.4
        W3(V) = 1.0 + 0.2 * tanh(V[1]) + 0.15 * sin(V[2]) + 0.1 * V[3]^2 / (1 + V[3]^2)
        P3(V) = m3 * W3(V) .* V
        V3 = [0.7, -0.5, 0.9]
        r3 = norm(V3)
        θ3 = V3 / r3
        det3_ad = abs(det(ForwardDiff.jacobian(P3, V3)))
        dWr3 = ForwardDiff.derivative(r -> W3(r .* θ3) * r, r3)
        @test det3_ad ≈ m3^3 * W3(V3)^2 * dWr3 rtol = 8 * eps(Float64)
    end

    @testset "Sort cost bound and open questions in limitations.md" begin
        prop_sec = extract_section(
            lim_txt, r"(?m)^##\s+\[Properties\]\(@id remapping-properties\)\s*$")
        cost_sec = extract_section(
            lim_txt, r"(?m)^###\s+The cost in 3d3v\s*$"; level = 3)
        @test occursin(r"O\(N\s*\\log\s*N\)", prop_sec)
        @test occursin(r"O\(N\s*\\log\s*N\)", cost_sec)
        @test !occursin("A dynamical test", lim_txt)
    end

    @testset "Verification ledger, K9/K41/K42, and solver benchmark notes" begin
        for kcode in ("K9", "K41", "K42")
            @test occursin(Regex("\\b$kcode\\b"), ver_txt)
        end
        @test occursin("@ref verification-known-issues", ver_txt)
        @test occursin(":kkt", ver_txt)
        @test occursin(":schur", ver_txt)
        @test occursin("cost/W.csv", ver_txt)
        @test occursin("test/verification/remapping_docs.jl", ver_txt)

        # Cost table in verification/remapping.md matches docs/src/assets/standard/cost/W.csv
        csv_path = joinpath(REMAP_DOCS, "assets", "standard", "cost", "W.csv")
        @test isfile(csv_path)
        csv_rows = Dict{
            Tuple{String, Int}, NamedTuple{(:class, :time), Tuple{String, Float64}}}()
        for line in split(read_lf(csv_path), '\n')
            (isempty(line) || startswith(line, '#') || startswith(line, "family,")) &&
                continue
            fields = split(line, ',')
            length(fields) >= 43 || continue
            if fields[1] == "W" && fields[2] in ("gauge", "transport") &&
               fields[3] == "positive" && fields[5] == "5.0" && fields[7] == "0"
                N_val = parse(Int, fields[4])
                csv_rows[(fields[2], N_val)] = (
                    class = String(fields[12]), time = parse(Float64, fields[end]))
            end
        end
        for N_val in (16, 144, 576, 900)
            @test haskey(csv_rows, ("gauge", N_val))
            @test haskey(csv_rows, ("transport", N_val))
        end
        gauge_row = match(r"(?m)^\|\s*gauge rezoning\s*\(`:schur`\)\s*\|([^\n]+)\|$",
            ver_txt)
        transport_row = match(
            r"(?m)^\|\s*canonical transport\s*\(`DensityTarget`\)\s*\|([^\n]+)\|$",
            ver_txt)
        @test gauge_row !== nothing
        @test transport_row !== nothing
        g_cells = strip.(split(gauge_row.captures[1], '|'))
        t_cells = strip.(split(transport_row.captures[1], '|'))
        @test length(g_cells) == 4
        @test length(t_cells) == 4
        @test csv_rows[("gauge", 16)].class == "throws"
        @test occursin("`throws`", g_cells[1])
        for (idx, N_val) in ((2, 144), (3, 576), (4, 900))
            mg = match(r"([0-9]+\.[0-9]+)\s*\\,\\text\{s\}", g_cells[idx])
            @test mg !== nothing
            @test abs(parse(Float64, mg.captures[1]) - csv_rows[("gauge", N_val)].time) <=
                  5e-4 + 1e-12
        end
        for (idx, N_val) in ((1, 16), (2, 144), (3, 576), (4, 900))
            mt = match(r"([0-9]+\.[0-9]+)\s*\\times\s*10\^\{-5\}\s*\\,\\text\{s\}",
                t_cells[idx])
            @test mt !== nothing
            @test abs(parse(Float64, mt.captures[1]) -
                      csv_rows[("transport", N_val)].time * 1e5) <= 0.05 + 1e-12
        end
    end

    @testset "Zero K-codes, local paths, raw test paths, and ranking words in tutorial pages" begin
        for (name, _) in REMAP_TUTORIAL_PAGES
            txt = texts[name]
            @test !occursin(r"\bK\d+\b", txt)
            @test !occursin("~/", txt)
            @test !occursin("/Users/", txt)
            @test !occursin(r"\btest/[A-Za-z0-9_/]+\.jl\b", txt)
            @test !occursin(r"\b(best|winner|outperform\w*|superior)\b"i, txt)
        end
    end

    @testset "Cross-page invariants: recursive Markdown.Table, admonition titles, links, and @ref bindings" begin
        anchors = all_doc_anchors(REMAP_DOCS)
        headings = all_doc_headings(REMAP_DOCS)
        for (name, path) in REMAP_ALL_PAGES
            txt = texts[name]
            # Every Markdown.Table (including tables inside admonitions) parses cleanly
            for tbl in all_tables(txt)
                ncols = length(tbl.rows[1])
                for row in tbl.rows
                    @test length(row) == ncols
                    for cell in row
                        @test !has_unparsed_math(cell)
                    end
                end
            end
            # No bare `|` inside inline math on any table line
            for line in split(txt, '\n')
                startswith(lstrip(line), '|') || continue
                for m in eachmatch(r"``[^`\n]+``", line)
                    @test !occursin('|', m.match)
                end
            end
            # No unparsed double-backtick Documenter math inside admonition titles
            for line in split(txt, '\n')
                m = match(r"^\s*!!!\s+\S+\s+\"(.*)\"", line)
                m === nothing && continue
                @test !occursin("``", m.captures[1])
            end

            cleaned = strip_fenced_code(txt)
            # Every @ref link resolves: backticked symbols to documented bindings,
            # explicit targets to @id anchors (any slug), and bare text to headings
            mod = current_module_of(txt)
            for m in eachmatch(r"\[([^\]\[\n]+)\]\(@ref(?:\s+([^)\n]+))?\)", cleaned)
                label = strip(m.captures[1])
                target = m.captures[2] === nothing ? nothing : strip(m.captures[2])
                if startswith(label, '`') && endswith(label, '`') && length(label) >= 3
                    spec = target !== nothing ? target : strip(label[2:(end - 1)])
                    ok_def, ok_doc = binding_documented(spec, mod)
                    @test ok_def
                    @test ok_doc
                elseif target !== nothing
                    @test target in anchors
                else
                    @test label in headings
                end
            end
            # Every relative .md link resolves to an existing file
            page_dir = dirname(path)
            for m in eachmatch(r"\[[^\]]+\]\(([^)#\s]+\.md)(?:#[^)\s]+)?\)", cleaned)
                @test isfile(normpath(joinpath(page_dir, m.captures[1])))
            end
        end
    end
end
