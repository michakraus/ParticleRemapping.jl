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

function extract_section(text::AbstractString, heading_rx::Regex; level::Int = 2)
    m = match(heading_rx, text)
    m === nothing && return ""
    rest = text[(m.offset + ncodeunits(m.match)):end]
    stop_rx = level == 3 ? r"(?m)^#{2,3}\s+" : r"(?m)^##\s+"
    next_h = match(stop_rx, rest)
    next_h === nothing ? rest : rest[1:(next_h.offset - 1)]
end

function strip_code(text::AbstractString)
    cleaned = replace(text, r"(?ms)^```.*?^```" => "")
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

function all_doc_anchors(docs_dir::AbstractString)
    anchors = Set{String}()
    for (root, _, files) in walkdir(docs_dir)
        for f in files
            endswith(f, ".md") || continue
            txt = read_lf(joinpath(root, f))
            for m in eachmatch(r"\(@id\s+([^)\s]+)\)", txt)
                push!(anchors, m.captures[1])
            end
        end
    end
    anchors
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
    elseif hasproperty(node, :content)
        c = getproperty(node, :content)
        if c isa AbstractVector
            for item in c
                collect_tables!(out, item)
            end
        end
    end
    out
end

function cell_has_unparsed_backticks(node)
    if node isa AbstractString
        return occursin("``", node)
    elseif node isa AbstractVector
        return any(cell_has_unparsed_backticks, node)
    elseif node isa Markdown.Bold || node isa Markdown.Italic
        return cell_has_unparsed_backticks(node.text)
    elseif node isa Markdown.Link
        return cell_has_unparsed_backticks(node.text)
    elseif node isa Markdown.Code
        return occursin("``", node.code)
    elseif node isa Markdown.LaTeX
        return occursin("``", node.formula)
    elseif hasproperty(node, :content)
        return cell_has_unparsed_backticks(getproperty(node, :content))
    end
    occursin("``", sprint(Markdown.plain, node))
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
        sample = "# Title\n\n## Knothe–Rosenblatt\nBody line.\n\n## Next—Section\nOther.\n"
        @test strip(extract_section(sample, r"(?m)^##\s+Knothe–Rosenblatt\s*$")) ==
              "Body line."
        bad_tbl = Markdown.parse("| col |\n|:--|\n| **broken ``x** |\n").content[1]
        ok_tbl = Markdown.parse("| col |\n|:--|\n| **clean ``x``** |\n").content[1]
        @test cell_has_unparsed_backticks(bad_tbl.rows[2][1])
        @test !cell_has_unparsed_backticks(ok_tbl.rows[2][1])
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
        @test occursin(r"\\mathbb\{R\}\^N|Euclidean"i, index_txt)
        @test occursin(r"without\s+periodic\s+wrapping|not\s+periodic|external"i, index_txt)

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
        # 1. S(u) derivation: 1D quantile OT, smooth mollification, and ANOVA E_0 ⊕ E_1 ⊕ E_2
        @test occursin(r"E_0\s*\\oplus\s*E_1\s*\\oplus\s*E_2", struct_txt)
        @test occursin(r"\\sqrt\{[^}]*\+\s*\\varepsilon\^2\}", struct_txt)
        @test occursin(r"ANOVA|orthogonal\s+subspace"i, struct_txt)

        # 2. κ_b derivation from κ^2 + ρ κ - 1 = 0 with closed-form positive root
        @test occursin(r"\\kappa\^2\s*\+\s*\\rho\s*\\kappa\s*-\s*1\s*=\s*0", struct_txt)
        @test occursin(
            r"\\frac\{\\sqrt\{4\s*\+\s*\\rho\^2\}\s*-\s*\\rho\}\{2\}|\(\\sqrt\{4\s*\+\s*\\rho\^2\}\s*-\s*\\rho\)\s*/\s*2",
            struct_txt)
        # Verify closed-form root against implementation across ρ values
        for (span, ε) in ((2.0, 0.01), (2.0, 0.5), (1.0, 0.75), (2.0, 2.0), (0.5, 1.5))
            taus = [-span / 2, span / 2]
            ρ = ε / (span / 2)
            κ_formula = (sqrt(4 + ρ^2) - ρ) / 2
            κ_code = _attenuation(taus, ε)
            @test isapprox(κ_code, κ_formula; rtol = 8 * eps(Float64))
            @test isapprox(κ_code^2 + ρ * κ_code - 1, 0.0; atol = 8 * eps(Float64))
        end

        # 3. Weight-squeeze matrix M derivation from p̄_a = μ_a (p_a + c) and canonical duality M^{-T}
        @test occursin(r"\\bar\{p\}_a\s*=\s*\\mu_a\s*\(\s*p_a\s*\+\s*c\s*\)", struct_txt)
        @test occursin(r"M\s*=\s*\\(?:operatorname\{diag\}|mathrm\{diag\})\(\\mu\)", struct_txt)
        @test occursin(r"M\^\{-\s*\\top\}|M\^\{-\s*\\mathsf\{T\}\}", struct_txt)
        @test occursin(r"Sherman[–-]Morrison", struct_txt)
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
        @test occursin(r"\\mathbb\{R\}\^N", struct_txt)
        @test occursin(r"without\s+periodic\s+wrapping|not\s+periodic|Euclidean"i, struct_txt)

        # 6. Composition-defect proposition: smoothness, domain z ∈ R^{2N}, flow existence on [0, t], no undefined W
        comp_sec = extract_section(
            struct_txt, r"(?m)^##\s+\[Composition with a later flow step\]\(@id sliced-composition-defect\)\s*$")
        @test !isempty(comp_sec)
        @test !occursin("W(\\psi(z))", comp_sec)
        @test occursin(r"smooth"i, comp_sec)
        @test occursin(r"\\mathbb\{R\}\^\{2N\}", comp_sec)
        @test occursin(r"\[0,\s*t\]", comp_sec)

        # 7. Graduate exercises (>= 3 numbered exercises)
        ex_sec = extract_section(
            struct_txt, r"(?m)^##\s+(?:\[)?Exercises(?:\]\(@id [^)]+\))?\s*$")
        @test !isempty(ex_sec)
        @test length(collect(eachmatch(r"(?m)^\d+\.\s+", ex_sec))) >= 3
    end

    @testset "docs/src/sliced/algorithm.md: ε_p factor, slot definition, non-periodic caveat, defaults, 4-marker worked example" begin
        # 1. Explicit (1 - 1/n_x) factor for L_p and ε_p
        @test occursin(r"\(1\s*-\s*1/n_x\)|1\s*-\s*\\frac\{1\}\{n_x\}", algo_txt)
        @test occursin(
            r"L_p\s*=[\s\S]{0,120}V_\{\\max\}[\s\S]{0,40}(?:\(1\s*-\s*1/n_x\)|1\s*-\s*\\frac\{1\}\{n_x\})",
            algo_txt)

        # 2. Slot definition before first use and non-periodic caveat
        def_m = match(r"\*\*slot\*\*|a\s+\*slot\*|called\s+a\s+(?:\*\*|\*)?slot"i, algo_txt)
        first_slot = findfirst(r"\bslot\b"i, algo_txt)
        @test def_m !== nothing && first_slot !== nothing &&
              def_m.offset <= first(first_slot)
        @test occursin(r"without\s+periodic\s+wrapping|Euclidean|external"i, algo_txt)

        # 3. Constructor defaults table matches live SlicedQuantileRemap() struct
        m_def = SlicedQuantileRemap()
        param_sec = extract_section(
            algo_txt, r"(?m)^##\s+\[Parameters\]\(@id sliced-parameters\)\s*$")
        @test !isempty(param_sec)
        @test occursin(string(m_def.Vmax), param_sec)
        @test occursin("$(m_def.B_v), $(m_def.B_x)", param_sec)
        @test occursin("$(m_def.β_mean_q), $(m_def.β_intra_q)", param_sec)
        @test occursin("$(m_def.β_mean_p), $(@sprintf("%.2f", m_def.β_intra_p))", param_sec)
        @test occursin("h_x = $(m_def.hx)", param_sec)
        @test occursin("h_v = $(m_def.hv)", param_sec)
        @test occursin(string(m_def.ratio_floor), algo_txt)
        @test m_def.iterations == 3

        # 4. 4-marker hand-verifiable worked example matches SlicedRedistribution numerically
        wex_sec = extract_section(algo_txt, r"(?m)^##\s+.*Worked example.*$"i)
        @test !isempty(wex_sec)
        @test occursin("```@example", wex_sec)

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

        for printed in (
            @sprintf("%.4f", abs(res.info.q̃[1])),
            @sprintf("%.4f", res.info.q̃[2]),
            @sprintf("%.4f", abs(res.info.p̃[1])),
            @sprintf("%.4f", eigs_q[3]),
            @sprintf("%.4f", abs(res.info.q̂[1])),
            @sprintf("%.4f", res.info.μ[1]),
            @sprintf("%.4f", abs(res.info.q̄[1])),
            @sprintf("%.4f", abs(res.markers.v[1])),
            @sprintf("%.4f", res.markers.w[1])
        )
            @test occursin(printed, wex_sec)
        end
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
        @test occursin("6.77", holes_txt)
        @test occursin("6.67", holes_txt)

        # 2. failures.md: exact probe setups and Gaussian KDE positivity/underflow
        @test !occursin("vanished in the empty quadrants", fail_txt)
        @test !occursin("vanished",
            extract_section(
                fail_txt,
                r"(?m)^##\s+\[Reweighting at fixed momenta\]\(@id sliced-failure-reweighting\)\s*$"))
        @test occursin(r"strictly\s+positive"i, fail_txt)
        @test occursin(r"exponentially\s+small|underflow"i, fail_txt)

        @test occursin(r"seed\s*=\s*42", fail_txt)
        @test occursin(r"0\.5\s*\\cos\(\\pi\s*x_a\)\s*e\^\{-v_a\^2\}", fail_txt)
        @test occursin(r"u_0\s*=\s*\\sqrt\{m\s*/\s*N\}", fail_txt)
        @test occursin(r"\\alpha\s*u_0\^2", fail_txt)
        @test occursin(r"\\sigma\s*u_0", fail_txt)
        @test occursin(r"k_w\s*/\s*u_0\^4", fail_txt)
        for ang in ("0", "\\pi/4", "\\pi/2", "3\\pi/4", "\\pi/6", "2\\pi/3")
            @test occursin(ang, fail_txt)
        end

        # 3. limitations.md: ω on (x, p) vs ω_N on (x, v, w) and non-periodic caveat
        prop_sec = extract_section(
            lim_txt, r"(?m)^##\s+\[Properties\]\(@id sliced-properties\)\s*$")
        @test !isempty(prop_sec)
        @test occursin("\\omega_N", prop_sec)
        @test occursin(r"\\omega\b", prop_sec)
        @test occursin("(x, p)", prop_sec)
        @test occursin("(x, v, w)", prop_sec)
        @test occursin(r"without\s+periodic\s+wrapping|Euclidean\s+``?\\mathbb\{R\}\^N"i, lim_txt)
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

    @testset "Cross-page invariants: zero K-codes/local paths/ranking words, clean tables, valid @ref links" begin
        anchors = all_doc_anchors(SLICED_DOCS)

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

        # All 10 files: recursive Markdown.Table AST check + no bare | in table math + valid @ref links
        for (name, txt) in all_pages
            doc = Markdown.parse(txt)
            tables = Any[]
            collect_tables!(tables, doc)
            for tbl in tables
                ncols = length(tbl.rows[1])
                for row in tbl.rows
                    @test length(row) == ncols
                    for cell in row
                        @test !cell_has_unparsed_backticks(cell)
                    end
                end
            end
            for line in split(txt, '\n')
                startswith(line, '|') || continue
                for m in eachmatch(r"``[^`\n]+``", line)
                    @test !occursin('|', m.match)
                end
            end

            cleaned = replace(txt, r"(?ms)^```.*?^```" => "")
            for m in eachmatch(r"\[[^\]]+\]\(@ref\s+([a-z0-9][a-z0-9-]*)\)", cleaned)
                target = m.captures[1]
                @test target in anchors
            end
            for m in eachmatch(r"\[`([^`]+)`\]\(@ref(?:\s+([^)]+))?\)", cleaned)
                spec = m.captures[2] !== nothing ? strip(m.captures[2]) :
                       strip(m.captures[1])
                ok_def, ok_doc = binding_documented(spec)
                @test ok_def
                @test ok_doc
            end
        end
    end
end
