# Structural, citation, mathematical-invariant, and worked-example tests for the
# Gauge rezoning and canonical transport chapter (`docs/src/remapping/*.md`, excluding
# `library.md`) and its verification ledger (`docs/src/verification/remapping.md`).

using ParticleRemapping
using ForwardDiff
using LinearAlgebra
using Printf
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

function strip_code(text::AbstractString)
    cleaned = replace(text, r"(?ms)^```.*?^```" => "")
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
    for m in eachmatch(r"\[([^\]]+)\]\(@cite[a-z]*\*?(?:\s+([^)]+))?\)"i, cleaned)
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
            txt = read_lf(joinpath(root, f))
            for m in eachmatch(r"\(@id\s+([^)\s]+)\)", txt)
                push!(anchors, String(m.captures[1]))
            end
        end
    end
    anchors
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

        # Graduate exercises across the chapter (at least 3 numbered exercises)
        n_exercises = 0
        for (_, path) in REMAP_TUTORIAL_PAGES
            txt = read_lf(path)
            sec = extract_section(txt, r"(?m)^##\s+(?:\[)?Exercises(?:\]\(@id [^)]+\))?\s*$")
            isempty(sec) && continue
            n_exercises += length(collect(eachmatch(r"(?m)^\d+\.\s+", sec)))
        end
        @test n_exercises >= 3
    end

    @testset "Exact transport and lift formulas in examples.md and transport.md" begin
        @test !occursin("J_+^{-1/2}", examples_txt)
        transport_ex_sec = extract_section(examples_txt,
            r"(?m)^##\s+\[The canonical transport of a separable density\]\(@id remap-transport-example\)\s*$")
        @test !isempty(transport_ex_sec)
        @test occursin("a = J^{-1/2}", transport_ex_sec)

        @test !occursin("J_\\pm^f = J(X) / \\sqrt{2\\pi}", transport_txt)
        @test occursin("J_\\pm^f = \\pm J(X) / \\sqrt{2\\pi}", transport_txt)
    end

    @testset "Equilibrated Schur solver, guards, and constructor defaults" begin
        # Gauge and algorithm pages document Jacobi-equilibrated pinv, rank-deficient G, and guards
        for txt in (gauge_txt, algo_txt)
            @test occursin("pinv", txt)
            @test occursin(r"1e-10|10\^\{-10\}", txt)
            @test occursin(r"Jacobi|equilibrat"i, txt)
            @test occursin(r"rank[- ]deficient"i, txt)
            @test occursin("ArgumentError", txt)
            @test occursin(r"non-finite"i, txt)
            @test occursin(
                r"zero[- ]scale|scale(?:s)?\s+(?:is|are|of)?\s*zero|empty[- ]node"i,
                txt)
        end
        @test occursin(r"D\^\{-1\}\s*S\s*D\^\{-1\}", gauge_txt) ||
              occursin(r"D\^\{-1\}\s*S\s*D\^\{-1\}", algo_txt)
        @test occursin(r"\\max\s*\(\s*1\s*,\s*\\max\s*\\lvert\s*\\alpha\s*\\rvert\s*\)",
            algo_txt) ||
              occursin(r"\\max\s*\(\s*1\s*,\s*\\max\s*\|\s*\\alpha\s*\|\s*\)", algo_txt)
        @test occursin(r"\\kappa\(S\)", algo_txt)
        @test occursin(r"8\s*\\varepsilon", algo_txt)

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
        @test occursin(r"\\lim_\{\\beta\s*\\to\s*\\infty\}\s*c\^\{\(0\)\}\(A_\{\\lim\}\)",
            gauge_txt)
        @test occursin(r"e\s*w_\{\\text\{end\}|\\mathrm\{end\}\}\s*-\s*\\sum", gauge_txt) ||
              occursin(r"e\s*\\,?\s*w_\{\\mathrm\{end\}\}\s*-\s*\\sum", gauge_txt) ||
              occursin(r"e\s*\\,?\s*w_\{\\text\{end\}\}\s*-\s*\\sum", gauge_txt)
        @test occursin("1/e", gauge_txt)
        @test occursin("0.3679", gauge_txt)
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

    @testset "Cross-page invariants: recursive Markdown.Table, links, and @ref bindings" begin
        anchors = all_doc_anchors(REMAP_DOCS)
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

            cleaned = replace(txt, r"(?ms)^```.*?^```" => "")
            # Every section (@ref <slug>) resolves to an existing (@id <slug>)
            for m in eachmatch(r"\[[^\]]+\]\(@ref\s+([a-z0-9][a-z0-9-]*)\)", cleaned)
                @test m.captures[1] in anchors
            end
            # Every backticked symbol (@ref) resolves to a documented binding
            mod = current_module_of(txt)
            for m in eachmatch(r"\[`([^`]+)`\]\(@ref(?:\s+([^)]+))?\)", cleaned)
                spec = m.captures[2] !== nothing ? strip(m.captures[2]) :
                       strip(m.captures[1])
                ok_def, ok_doc = binding_documented(spec, mod)
                @test ok_def
                @test ok_doc
            end
            # Every relative .md link resolves to an existing file
            page_dir = dirname(path)
            for m in eachmatch(r"\[[^\]]+\]\(([^)#\s]+\.md)(?:#[^)\s]+)?\)", cleaned)
                @test isfile(normpath(joinpath(page_dir, m.captures[1])))
            end
        end
    end
end
