# Structural, citation, mathematical-invariant, and worked-example tests for the
# Spline-projection redistribution tutorial pages (`docs/src/redistribution/*.md`,
# excluding `library.md`) and `docs/src/verification/redistribution.md`.

using ParticleRemapping
using LinearAlgebra
using Printf
using SimpleSplines
using Test

const Markdown = Base.loaded_modules[Base.PkgId(
    Base.UUID("d6f4376e-aef5-505a-96c1-9c027394607a"), "Markdown")]

const RD_REPO = normpath(joinpath(@__DIR__, "..", ".."))
const RD_DOCS = joinpath(RD_REPO, "docs", "src")
const RD_DIR = joinpath(RD_DOCS, "redistribution")
const RD_VERIF_MD = joinpath(RD_DOCS, "verification", "redistribution.md")
const RD_REFS_BIB = joinpath(RD_DOCS, "refs.bib")

const RD_TUTORIAL_FILES = (
    "index.md",
    "projection.md",
    "hamiltonians.md",
    "solver.md",
    "closedloop.md",
    "algorithm.md",
    "experiments.md",
    "setup.md",
    "holes.md",
    "limitations.md"
)

const RD_EXPECTED_ANCHORS = (
    "index.md" => ("redistribution-overview",),
    "projection.md" => ("rd-projection", "rd-l2-lemma", "rd-kkt-projection"),
    "hamiltonians.md" => (
        "rd-hamiltonians", "rd-obstructions", "rd-symmetric-hamiltonians",
        "rd-circular-mean"
    ),
    "solver.md" => ("rd-solver", "rd-linear-parameter-solver", "rd-coarse-basis"),
    "closedloop.md" => ("rd-closed-loop", "rd-cotangent-lift"),
    "algorithm.md" => ("rd-algorithm",),
    "experiments.md" => ("rd-experiments",),
    "setup.md" => (
        "rd-setup", "rd-experiments-standard", "rd-experiments-schemes",
        "rd-experiments-failures"
    ),
    "holes.md" => ("rd-holes",),
    "limitations.md" => (
        "rd-limitations-page", "redistribution-properties", "redistribution-limitations",
        "redistribution-known-issues", "redistribution-open-questions",
        "redistribution-higher-dimensions"
    )
)

const RD_EXPECTED_VIDEOS = (
    "index.md" => ("redistribution-stages.mp4",),
    "projection.md" => ("redistribution-relaxation.mp4",),
    "solver.md" => ("redistribution-step.mp4",),
    "experiments.md" => ("long-run-spline-16.mp4",),
    "setup.md" => (
        "redistribution-stages.mp4",
        "redistribution-setup-symplectic-euler.mp4",
        "redistribution-setup-relaxation-900.mp4"
    ),
    "holes.md" => ("redistribution-hole.mp4",)
)

const RD_DOC_MODULES = (
    ParticleRemapping,
    ParticleRemapping.Projection,
    ParticleRemapping.Redistribution,
    ParticleRemapping.Remapping,
    ParticleRemapping.SlicedRedistribution
)

rd_read_lf(path) = replace(read(path, String), "\r\n" => "\n")

function rd_extract_section(text::AbstractString, heading_rx::Regex; level::Int = 2)
    m = match(heading_rx, text)
    m === nothing && return ""
    rest = text[(m.offset + ncodeunits(m.match)):end]
    stop_rx = level == 3 ? r"(?m)^#{2,3}\s+" : r"(?m)^##\s+"
    next_h = match(stop_rx, rest)
    next_h === nothing ? rest : rest[1:(next_h.offset - 1)]
end

function rd_binding_documented(spec::AbstractString)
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
    for m in RD_DOC_MODULES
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

function rd_extract_cite_keys(text::AbstractString)
    keys_found = Set{String}()
    cleaned = replace(text, r"(?ms)^```.*?^```" => "")
    cleaned = replace(cleaned, r"`[^`\n]+`" => "")
    for m in eachmatch(r"\[([^\]]+)\]\(@cite[a-z]*\*?(?:\s+([^)]+))?\)"i, cleaned)
        raw = m.captures[2] !== nothing ? m.captures[2] : split(m.captures[1], ';')[1]
        for tok in split(raw, ',')
            k = strip(tok)
            !isempty(k) && push!(keys_found, k)
        end
    end
    keys_found
end

function rd_bib_keys(bib_path::AbstractString)
    txt = rd_read_lf(bib_path)
    Set(String(m.captures[1]) for m in eachmatch(r"(?m)^@\w+\s*[{(]\s*([^,\s]+)\s*,", txt))
end

function rd_all_doc_anchors(docs_dir::AbstractString)
    anchors = Set{String}()
    for (root, _, files) in walkdir(docs_dir)
        for f in files
            endswith(f, ".md") || continue
            txt = rd_read_lf(joinpath(root, f))
            for m in eachmatch(r"\(@id\s+([^)\s]+)\)", txt)
                push!(anchors, m.captures[1])
            end
        end
    end
    anchors
end

function rd_all_doc_headings(docs_dir::AbstractString)
    headings = Set{String}()
    for (root, _, files) in walkdir(docs_dir)
        for f in files
            endswith(f, ".md") || continue
            txt = rd_read_lf(joinpath(root, f))
            cleaned = replace(txt, r"(?ms)^```.*?^```" => "")
            for m in eachmatch(r"(?m)^#+\s+(.+?)\s*$", cleaned)
                raw = strip(m.captures[1])
                id_m = match(r"^\[(.+)\]\(@id\s+[^)\s]+\)$", raw)
                push!(headings, id_m === nothing ? raw : strip(id_m.captures[1]))
            end
        end
    end
    headings
end

function rd_has_raw_double_backticks(node)
    node isa AbstractString && return occursin("``", node)
    node isa AbstractVector && return any(rd_has_raw_double_backticks, node)
    hasproperty(node, :text) &&
        rd_has_raw_double_backticks(getproperty(node, :text)) && return true
    hasproperty(node, :content) &&
        rd_has_raw_double_backticks(getproperty(node, :content)) && return true
    false
end

function rd_parse_default_rows(section::AbstractString)
    rows = Tuple{String, String}[]
    for line in split(section, '\n')
        s = strip(line)
        startswith(s, '|') || continue
        cols = [strip(c) for c in split(s, '|')[2:(end - 1)]]
        length(cols) >= 2 || continue
        cols[1] == "keyword" && continue
        all(c -> c in (':', '-'), cols[1]) && continue
        km = match(r"^`([^`]+)`$", cols[1])
        km === nothing && error("Malformed defaults-table keyword cell: $(cols[1])")
        push!(rows, (String(km.captures[1]), String(cols[2])))
    end
    rows
end

function rd_parse_default_value(raw::AbstractString, Lx::Real)
    m = match(r"^``(.+)``$", strip(raw))
    m === nothing && error("Expected inline math default, got: $raw")
    expr = strip(m.captures[1])
    expr == "2\\pi" && return 2 * Float64(π)
    expr == "L_x / 4" && return Float64(Lx) / 4
    pm = match(r"^10\^\{(-?\d+)\}$", expr)
    pm !== nothing && return 10.0^parse(Int, pm.captures[1])
    parse(Float64, expr)
end

@testset "Redistribution tutorial documentation" begin
    pages = Dict(f => rd_read_lf(joinpath(RD_DIR, f)) for f in RD_TUTORIAL_FILES)
    verif_txt = rd_read_lf(RD_VERIF_MD)
    bib_keys = rd_bib_keys(RD_REFS_BIB)

    @testset "Anchors, AlgorithmPlayer, videos, and benchmark invariants" begin
        for (fname, expected) in RD_EXPECTED_ANCHORS
            txt = pages[fname]
            for anchor in expected
                @test occursin("(@id $anchor)", txt)
            end
        end
        @test occursin("(@id rd-verification)", verif_txt)

        # Overview player and basic-spline cross-reference invariants
        idx_txt = pages["index.md"]
        @test count("<script setup>", idx_txt) == 1
        @test count("import spline from './algorithm-spline.json'", idx_txt) == 1
        @test count("<AlgorithmPlayer :player=\"spline\" />", idx_txt) == 1
        @test count("algorithm_svg(:spline)", idx_txt) == 1
        @test count("write_algorithm_player(\".\", ", idx_txt) == 1
        idx_lines = split(idx_txt, '\n')
        h_ex = findfirst(l -> startswith(l, "## ") && occursin("Example", l), idx_lines)
        e_ex = findnext(startswith("```@example"), idx_lines, h_ex)
        @test h_ex !== nothing && e_ex !== nothing
        @test [m[1]
               for m in eachmatch(
            r"@ref (basic-[\w-]+)\)", join(idx_lines[h_ex:e_ex], "\n"))] ==
              ["basic-spline"]
        @test [m[1] for m in eachmatch(r"@ref (basic-[\w-]+)\)", idx_txt)] ==
              ["basic-spline"]

        # All eight video embeds across the chapter
        for (fname, vids) in RD_EXPECTED_VIDEOS
            txt = pages[fname]
            for v in vids
                tag = "<video src=\"./$v\" controls loop muted playsinline style=\"width:100%\"></video>"
                @test occursin(tag, txt)
            end
        end
        @test occursin("no animation", pages["experiments.md"])

        # Standard benchmark section on experiments.md links to verification/known issues without bare K-codes
        sz_sec = rd_extract_section(pages["experiments.md"],
            r"(?m)^##\s+The sizes 16 and 144\s*$")
        @test !isempty(sz_sec)
        @test occursin(r"@ref\s+(?:verification-known-issues|rd-verification)\b", sz_sec)
        @test occursin("8–386", sz_sec)
        @test occursin("0.00–0.80", sz_sec)
    end

    @testset "Mean-field obstruction framing" begin
        idx_txt = pages["index.md"]
        ham_txt = pages["hamiltonians.md"]
        exp_txt = pages["experiments.md"]

        # Pairwise Hamiltonians remain mean-field in (x, p) and do not escape Liouville hole persistence
        for txt in (idx_txt, ham_txt, exp_txt)
            @test !occursin("The pairwise Hamiltonian is free of this obstruction", txt)
            @test !occursin(
                r"pairwise\b[^\n.]*\b(free of|break|breaks|escape|escapes)\b[^\n.]*\b(obstruction|mean[- ]field|Liouville)"i,
                txt)
        end

        @test occursin(r"mean[- ]field"i, idx_txt)
        @test occursin(r"Liouville"i, idx_txt)
        @test occursin(r"translation[- ]invariant decoupling"i, idx_txt)
        @test occursin(r"gauge step|KKT"i, idx_txt)

        @test occursin(r"mean[- ]field"i, ham_txt)
        @test occursin(r"Liouville"i, ham_txt)
        @test occursin(r"translation[- ]invariant decoupling"i, ham_txt)

        @test occursin(r"mean[- ]field|gauge step|KKT"i, exp_txt)
    end

    @testset "Projection: domain hypothesis, Marsden/Greville, relative-L2, and worked example" begin
        proj_txt = pages["projection.md"]
        proj_cites = rd_extract_cite_keys(proj_txt)
        @test "Marsden:1970" in proj_cites
        @test "deBoor:2001" in proj_cites

        # Greville abscissae and Marsden's polynomial identity derivation
        @test occursin(r"Marsden"i, proj_txt)
        @test occursin(r"Greville"i, proj_txt)
        @test occursin(
            r"\(v\s*-\s*y\)\^k\s*=\s*\\sum_\{j=1\}\^\{n\}\s*\\psi_\{j,k\}\(y\)",
            proj_txt)
        @test occursin(
            r"\\psi_\{j,k\}\(y\)\s*:?=\s*\\prod_\{r=1\}\^\{k\}\s*\(t_\{j\+r\}\s*-\s*y\)",
            proj_txt)
        @test occursin(r"\\xi_j|\\gamma\^v", proj_txt)
        @test occursin(r"E\s*\\Gamma\s*=\s*\[\\mathbf\{1\}_N,\s*\\bar\{V\}\]", proj_txt)

        # Exercise 1 uses (k - 2) derivatives at y = 0 and Exercise 3 uses the left null vector on A
        proj_ex_sec = rd_extract_section(proj_txt, r"(?m)^##\s+Exercises\s*$")
        @test !isempty(proj_ex_sec)
        @test occursin(r"k\s*-\s*2", proj_ex_sec)
        @test !occursin(r"Marsden's identity twice"i, proj_ex_sec)
        @test occursin(
            r"\\eta_j\s*=\s*\\binom\{k\}\{2\}\^\{-1\}\s*\\sum_\{1\s*\\le\s*r\s*<\s*s\s*\\le\s*k\}\s*t_\{j\+r\}\s*t_\{j\+s\}",
            proj_ex_sec)
        @test occursin(r"\(m\s*\\alpha,\s*-u\^\{\\mathsf\{T\}\}\)\s*A\s*=\s*0", proj_ex_sec)

        # Relative-L2 weighting derivation
        @test occursin(r"W\s*=\s*\\operatorname\{diag\}\(\(c\^\{\\mathrm\{pos\}\}\)\^\{-2\}\)", proj_txt)
        @test occursin(r"\\frac\{c_I\s*-\s*c\^\{\\mathrm\{pos\}\}_I\}\{c\^\{\\mathrm\{pos\}\}_I\}", proj_txt)

        # Domain hypothesis in rd-kkt-projection
        kkt_sec = rd_extract_section(
            proj_txt, r"(?m)^###\s+\[Proposition[^\n]*\]\(@id rd-kkt-projection\)\s*$";
            level = 3)
        @test !isempty(kkt_sec)
        @test occursin(r"\(\\bar\{x\}_a,\s*\\bar\{v\}_a\)\s*\\in\s*\\Omega", kkt_sec)
        @test occursin(r"\\bar\{v\}_a\s*\\in\s*\[-V_\{\\max\},\s*V_\{\\max\}\]\^d", kkt_sec)

        # Dual-relaxation research-log digits are isolated in verification/redistribution.md
        @test !occursin("0.1580", proj_txt)
        @test !occursin("0.0168", proj_txt)
        @test !occursin("0.01117", proj_txt)

        # 2-marker KKT weight projection & Marsden identity worked example verified against Julia
        wex_sec = rd_extract_section(
            proj_txt, r"(?m)^###\s+Worked example:.*$"i; level = 3)
        @test !isempty(wex_sec)
        @test occursin("```@example rd-projection", wex_sec)
        ps1 = PhaseSpaceSplines(; Lx = 2π, Vmax = 2.0, nx = 4, nv = 4, degree = 3)
        x1, v1, w1, m1 = [1.0, 4.0], [-0.5, 1.0], [0.4, 0.6], 1.0
        p1 = m1 .* w1 .* v1
        x1_bar, v1_bar = [1.5, 4.5], [-0.8, 0.8]
        c_pos1 = lumped_spline_projection(ps1, x1, v1, w1)
        ΔΩ1 = number_density_volumes(ps1, x1_bar, v1_bar)
        kkt1 = kkt_redistribution_weights(
            ps1, c_pos1, x1_bar, v1_bar, ΔΩ1, sum(w1), sum(p1); m = m1)
        @test kkt1.weights ≈ [0.25, 0.75] rtol = 8 * eps(Float64)
        @test abs(sum(kkt1.weights) - sum(w1)) <= 8 * eps(Float64)
        @test abs(sum(kkt1.weights .* m1 .* v1_bar) - sum(p1)) <= 8 * eps(Float64)
        bv1 = SimpleSplines.bases(ps1.basis)[2]
        kv1 = SimpleSplines.knotvector(bv1)
        deg1 = SimpleSplines.degree(bv1)
        grev = [sum(kv1[(j + 1):(j + deg1)]) / deg1 for j in 1:SimpleSplines.nbasis(bv1)]
        η_quad = [sum(kv1[j + r] * kv1[j + s]
                  for r in 1:deg1 for s in (r + 1):deg1) / binomial(deg1, 2)
                  for j in 1:SimpleSplines.nbasis(bv1)]
        for vt in (-1.7, -0.8, 0.0, 0.8, 1.9)
            @test sum(grev[j] * SimpleSplines.evaluate(bv1, j, vt, 0)
            for j in eachindex(grev)) ≈
                  vt atol = 8 * eps(Float64)
            @test sum(η_quad[j] * SimpleSplines.evaluate(bv1, j, vt, 0)
            for j in eachindex(η_quad)) ≈
                  vt^2 atol = 8 * eps(Float64)
        end
        for printed in (
            @sprintf("%.2f", kkt1.weights[1]),
            @sprintf("%.2f", kkt1.weights[2]),
            @sprintf("%.4f", kkt1.raw_weights[1]),
            @sprintf("%.4f", kkt1.raw_weights[2]),
            @sprintf("%.4f", sum(kkt1.raw_weights .* m1 .* v1_bar))
        )
            @test occursin(printed, wex_sec)
        end
    end

    @testset "Hamiltonians: momentum-box domain, p_scale formula, and worked example" begin
        ham_txt = pages["hamiltonians.md"]

        # Bounded momentum-box domain in rd-symmetric-hamiltonians
        sym_sec = rd_extract_section(
            ham_txt, r"(?m)^###\s+\[Proposition[^\n]*\]\(@id rd-symmetric-hamiltonians\)\s*$";
            level = 3)
        @test !isempty(sym_sec)
        @test occursin(
            r"\[-p_\{\\mathrm\{scale\}\},\s*p_\{\\mathrm\{scale\}\}\]\^\{N\s*d\}",
            sym_sec)
        @test !occursin(
            r"holds identically on ``\(\\mathbb\{T\}\^d\)\^\{N\} \\times \\mathbb\{R\}\^\{N d\}``",
            sym_sec)

        # Explicit p_scale formula with default 2.5
        @test occursin(
            r"p_\{\\mathrm\{scale\}\}\s*=\s*p_\{\\mathrm\{scale,factor\}\}\s*\\max_\{?(?:1\s*\\le\s*)?a(?:\s*\\le\s*N)?\}?\s*\\max\(\\lvert\s*p_a\s*\\rvert,\s*\\lvert\s*\\bar\{p\}_a\s*\\rvert\)",
            ham_txt)
        @test occursin(r"2\.5", ham_txt)

        # Dual-relaxation research-log digits live in verification/redistribution.md
        @test !occursin("4.86 \\cdot 10^{-17}", ham_txt)
        @test !occursin("2.10 \\cdot 10^{-16}", ham_txt)

        # 2-marker pairwise Hamiltonian worked example verified against Julia
        wex_sec = rd_extract_section(
            ham_txt, r"(?m)^###\s+Worked example:.*$"i; level = 3)
        @test !isempty(wex_sec)
        @test occursin("```@example rd-hamiltonians", wex_sec)
        q2, p2, p_scale2 = [0.5, 1.8], [0.2, -0.1], 0.5
        H2 = PairwiseSplineHamiltonian(2π, p_scale2; nx_cells = 5, np_cells = 4)
        θ2 = [cos(0.3 * k) for k in 1:hamiltonian_parameter_count(H2)]
        Hq2, Hp2, Hzz2 = pairwise_hamiltonian_derivatives(H2, q2, p2, θ2)
        @test abs(sum(Hq2)) <= 8 * eps(Float64) * norm(Hq2)
        @test Hq2[1] ≈ -Hq2[2] rtol = 8 * eps(Float64)
        @test norm(Hzz2 - transpose(Hzz2)) <= 8 * eps(Float64) * norm(Hzz2)
        for printed in (
            @sprintf("%.6f", abs(Hq2[1])),
            @sprintf("%.4f", Hp2[1]),
            @sprintf("%.4f", Hp2[2])
        )
            @test occursin(printed, wex_sec)
        end
    end

    @testset "Solver: fixed-point contraction T, spectral norm, Cayley symplecticity, tau, and p_scale" begin
        sol_txt = pages["solver.md"]
        sol_cites = rd_extract_cite_keys(sol_txt)
        @test "HairerLubichWanner:2006" in sol_cites

        # Fixed-point operator T (not forward symplectic map) is a strict contraction in spectral norm
        prop_sec = rd_extract_section(
            sol_txt,
            r"(?m)^###\s+\[Proposition[^\n]*\]\(@id rd-linear-parameter-solver\)\s*$";
            level = 3)
        @test !isempty(prop_sec)
        @test !occursin(r"\\Psi_\\tau\^\{\\theta\^\*\}[^\n.]*is a strict contraction", sol_txt)
        @test !occursin(r"forward nonlinear map[^\n.]*is a strict contraction", sol_txt)
        @test occursin(r"fixed[- ]point operator[^\n.]*T[^\n.]*strict contraction"i, prop_sec)
        @test occursin(r"spectral norm|operator 2-norm"i, prop_sec)
        @test occursin(r"\\|_2|\\rVert_2", prop_sec)

        # Cayley-transform symplecticity derivation
        @test occursin(r"Cayley"i, sol_txt)
        @test occursin(
            r"D(?:_z)?\s*\\Psi_\{\\tau\}|D\\Psi_\\tau|D_z \\Psi_\\tau\^\{\\theta\^\*\}",
            sol_txt)
        @test occursin(
            r"\^\{\\mathsf\{T\}\}\s*\\mathbb\{J\}[^\n=]*=\s*\\mathbb\{J\}",
            sol_txt)
        @test occursin(r"A\^\{\\mathsf\{T\}\}\s*\\mathbb\{J\}\s*\+\s*\\mathbb\{J\}\s*A\s*=\s*0", sol_txt)

        # Symplectic Euler IFT Jacobian and spectral-norm invertibility bound carry τ on every Hessian block
        @test occursin(r"I\s*\+\s*\\tau\s*H_\{x\\bar\{p\}\}", sol_txt)
        @test occursin(r"-\\tau\s*H_\{xx\}", sol_txt)
        @test occursin(r"I\s*\+\s*\\tau\s*H_\{\\bar\{p\}x\}", sol_txt)
        @test occursin(r"\\tau\s*H_\{\\bar\{p\}\\bar\{p\}\}", sol_txt)
        @test occursin(r"\\tau\s*\\nabla_x\s*\\nabla_\{\\bar\{p\}\}\s*H", prop_sec)
        @test occursin(r"\\tau\s*\\nabla_x\s*\\nabla_\{\\bar\{p\}\}\s*H", sol_txt)
        @test !occursin(r"(?:\\lVert|\\\|)\s*\\nabla_x\s*\\nabla_\{\\bar\{p\}\}", sol_txt)
        @test !occursin("(I + H_{x\\bar{p}})", sol_txt)
        @test !occursin("(-H_{xx}, I)", sol_txt)
        @test !occursin("(I + H_{\\bar{p}x}, 0)", sol_txt)

        # Explicit p_scale formula with default 2.5
        @test occursin(
            r"p_\{\\mathrm\{scale\}\}\s*=\s*p_\{\\mathrm\{scale,factor\}\}\s*\\max_\{?(?:1\s*\\le\s*)?a(?:\s*\\le\s*N)?\}?\s*\\max\(\\lvert\s*p_a\s*\\rvert,\s*\\lvert\s*\\bar\{p\}_a\s*\\rvert\)",
            sol_txt)
        @test occursin(r"2\.5", sol_txt)

        # Dual-relaxation research-log parenthetical digits live in verification/redistribution.md
        @test !occursin("8.04 \\cdot 10^{-15}", sol_txt)
        @test !occursin("(2.01)", sol_txt)
        @test !occursin("(1.47)", sol_txt)
        @test !occursin("(0.150)", sol_txt)

        # 1-DOF Cayley-transform worked example verified against Julia
        wex_sec = rd_extract_section(
            sol_txt, r"(?m)^###\s+Worked example:.*$"i; level = 3)
        @test !isempty(wex_sec)
        J1 = canonical_J(1)
        A1 = 0.5 * J1 * [1.0 0.0; 0.0 1.0]
        DΨ1 = (I - A1) \ (I + A1)
        @test opnorm(A1) ≈ 0.5 rtol = 8 * eps(Float64)
        @test opnorm(DΨ1) ≈ 1.0 rtol = 8 * eps(Float64)
        @test DΨ1 ≈ [0.6 0.8; -0.8 0.6] rtol = 8 * eps(Float64)
        @test norm(transpose(DΨ1) * J1 * DΨ1 - J1) <= 8 * eps(Float64)
        for printed in ("0.5", "0.6", "0.8")
            @test occursin(printed, wex_sec)
        end
    end

    @testset "Closed loops: repulsive sign, Fourier-moment gradients, and worked example" begin
        cl_txt = pages["closedloop.md"]

        # Repulsive + sign from even repulsive kernel and exact gradients
        @test occursin(
            r"\\psi_k\(\\Delta q\)\s*=\s*k\^\{-1\}\\cos\(k\s*\\Delta q\)|\\psi_m\(\\Delta x\)\s*=\s*m\^\{-1\}\\cos\(m\s*\\Delta x\)",
            cl_txt)
        @test occursin(
            r"-\\nabla\\psi_k\(\\Delta q\)\s*=\s*\+\\sin\(k\s*\\Delta q\)",
            cl_txt)
        @test occursin(
            r"\\Psi_k\(q,\s*p\)\s*=\s*\+\\frac\{1\}\{N\}\s*\\sum_\{a,b=1\}\^\{N\}\s*\(p_a\s*-\s*p_b\)\s*\\sin",
            cl_txt)
        @test !occursin(r"-\\nabla\\psi_k\([^)]+\)\s*=\s*-\\sin", cl_txt)
        @test !occursin(r"\\Psi_k\(q,\s*p\)\s*=\s*-\\t?frac\{1\}\{N\}[^\n]*\\sin", cl_txt)
        @test occursin(
            r"\\sin(?:\\!\\big)?\(k\(q_a\s*-\s*q_b\)(?:\\big)?\)|\\sin(?:\\!\\big)?\(m\(x_a\s*-\s*x_b\)(?:\\big)?\)",
            cl_txt)
        @test occursin(r"\\nabla_\{q_a\}\s*\\Psi_k|\\partial_\{q_a\}\s*\\Psi_k", cl_txt)
        @test occursin(r"\\nabla_\{p_a\}\s*\\Psi_k|\\partial_\{p_a\}\s*\\Psi_k", cl_txt)
        @test occursin(
            r"\\sum_\{?a(?:=1)?\}?(?:\^\{?N\}?)?\s*(?:\\nabla_\{q_a\}|\\partial_\{q_a\})\s*\\Psi_k(?:\(q,\s*p\))?\s*=\s*0",
            cl_txt)
        @test occursin(
            r"\\sum_\{?a(?:=1)?\}?(?:\^\{?N\}?)?\s*(?:\\nabla_\{p_a\}|\\partial_\{p_a\})\s*\\Psi_k(?:\(q,\s*p\))?\s*=\s*0",
            cl_txt)

        # 2-marker variational repulsion worked example verified against Julia
        wex_sec = rd_extract_section(
            cl_txt, r"(?m)^###\s+Worked example:.*$"i; level = 3)
        @test !isempty(wex_sec)
        @test occursin("```@example rd-closed-loop", wex_sec)
        q3, p3 = [0.5, 0.9], [0.2, -0.1]
        vals3, dq3, dp3 = cotangent_lift_modes(q3, p3, 1)
        @test vals3[1] ≈ (p3[1] - p3[2]) * sin(q3[1] - q3[2]) rtol = 8 * eps(Float64)
        @test abs(sum(dq3[:, 1])) <= 8 * eps(Float64)
        @test abs(sum(dp3[:, 1])) <= 8 * eps(Float64)
        vl3 = variational_closed_loop(vcat(q3, p3); θ0 = [0.1], κ = 2.0)
        DΦ3, DΘ3 = vl3.jacobians
        J2 = canonical_J(2)
        @test vl3.z[2] - vl3.z[1] > q3[2] - q3[1]
        @test abs(sum(vl3.z[3:4]) - sum(p3)) <= 8 * eps(Float64)
        @test norm(transpose(DΦ3) * J2 * DΦ3 - J2) <= 8 * eps(Float64)
        for printed in (
            @sprintf("%.6f", vals3[1]),
            @sprintf("%.6f", dq3[1, 1]),
            @sprintf("%.6f", dp3[2, 1]),
            @sprintf("%.4f", vl3.z[2] - vl3.z[1]),
            @sprintf("%.4f", norm(DΘ3))
        )
            @test occursin(printed, wex_sec)
        end
    end

    @testset "Algorithm: full equations and complete SplineRedistribution defaults table" begin
        alg_txt = pages["algorithm.md"]

        # Full step-by-step equations including explicit p_scale formula
        steps_sec = rd_extract_section(alg_txt, r"(?m)^##\s+Step-by-step equations\s*$")
        @test !isempty(steps_sec)
        p_scale_rx = r"p_\{\\mathrm\{scale\}\}\s*=\s*p_\{\\mathrm\{scale,factor\}\}\s*\\max_\{?(?:1\s*\\le\s*)?a(?:\s*\\le\s*N)?\}?\s*\\max\(\\lvert\s*p_a\s*\\rvert,\s*\\lvert\s*\\bar\{p\}_a\s*\\rvert\)"
        @test occursin(r"c\^\{\\mathrm\{pos\}\}_I", steps_sec)
        @test occursin(r"U_\{\\mathrm\{wall\}\}", steps_sec)
        @test occursin(r"c\^\{\\mathrm\{KKT\}\}", steps_sec)
        @test occursin(p_scale_rx, steps_sec)
        @test occursin(p_scale_rx, alg_txt)
        @test occursin(r"2\.5", alg_txt)
        @test occursin(r"\(S\s*G\)\^\+\s*S\s*\(\\bar\{z\}\s*-\s*z\)", steps_sec)
        @test occursin(r"\\operatorname\{mod\}|mod", steps_sec)

        # Complete parameter defaults table verified row-by-row against SplineRedistribution()
        defaults_sec = rd_extract_section(
            alg_txt, r"(?m)^##\s+Parameter defaults of `SplineRedistribution`\s*$")
        @test !isempty(defaults_sec)
        rows = rd_parse_default_rows(defaults_sec)
        sr = SplineRedistribution()
        expected_fields = String.(collect(fieldnames(SplineRedistribution)))
        @test length(rows) == length(expected_fields)
        @test first.(rows) == expected_fields
        @test sr.p_scale_factor == 2.5
        @test SplineRedistribution(; Lx = 4.0).σx ≈ 1.0 rtol = 8 * eps(Float64)
        for (param, raw_default) in rows
            actual = getfield(sr, Symbol(param))
            if param == "scheme"
                @test raw_default == "`ImplicitMidpointStep()`"
                @test actual isa ImplicitMidpointStep
            else
                parsed = rd_parse_default_value(raw_default, sr.Lx)
                if actual isa Integer
                    @test parsed == actual
                else
                    @test parsed ≈ float(actual) rtol = 8 * eps(Float64)
                end
            end
        end
    end

    @testset "Limitations: consistent k_H and d^2 cost expressions" begin
        lim_txt = pages["limitations.md"]

        @test !occursin("(k+1)^{3d}", lim_txt)
        @test !occursin("O(N^2 (k+1)^{3d}", lim_txt)
        @test !occursin("O(N^2 (k_H+1)^{3d}", lim_txt)

        prop_sec = rd_extract_section(
            lim_txt, r"(?m)^##\s+\[Properties\]\(@id redistribution-properties\)\s*$")
        hd_sec = rd_extract_section(
            lim_txt,
            r"(?m)^##\s+\[Higher dimensions\]\(@id redistribution-higher-dimensions\)\s*$")
        @test occursin("O(N^2 d^2 (k_H+1)^{3d} + (2Nd)^3)", prop_sec)
        @test occursin("O(N^2 d^2 (k_H+1)^{3d} + (2Nd)^3)", hd_sec)
        @test occursin("O(N^2 d (k_H+1)^{3d})", prop_sec)
        @test occursin("O(N^2 d (k_H+1)^{3d})", hd_sec)
        @test occursin("@ref verification-known-issues", lim_txt)
    end

    @testset "Verification page: R1 discrepancy explanation, dual-relaxation audit, and K-issue links" begin
        # R1 5.14e-11 vs 3.9e-11 discrepancy explained in the cold-process section via fd4 vs fd_jacobian(order=4)
        cold_sec = rd_extract_section(
            verif_txt, r"(?m)^##\s+The note's script in a cold process\s*$")
        @test !isempty(cold_sec)
        @test occursin("5.14 \\cdot 10^{-11}", cold_sec)
        @test occursin("3.9 \\cdot 10^{-11}", cold_sec) ||
              occursin("3.94 \\cdot 10^{-11}", cold_sec)
        @test occursin("fd4", cold_sec)
        @test occursin("fd_jacobian", cold_sec)
        @test occursin(r"h\s*=\s*10\^\{-5\}", cold_sec)
        @test occursin(r"round[- ]off floor"i, cold_sec)
        @test occursin(r"summation order|left-to-right|pairs symmetric"i, cold_sec)

        # Dual-relaxation audit details live here
        @test occursin("0.02", verif_txt)
        @test occursin("0.1580", verif_txt)
        @test occursin("8.04 \\cdot 10^{-15}", verif_txt)

        # Consolidated K-issue pointers with link to verification-known-issues
        @test occursin("@ref verification-known-issues", verif_txt)
        @test !occursin("KNOWN_ISSUES.md", verif_txt)
        for (kid, gh) in (
            ("K2", "#68"), ("K3", "#69"), ("K4", "#70"), ("K36", "#71"),
            ("K68", "#72"), ("K69", "#73"), ("K70", "#74")
        )
            @test occursin(Regex("\\b$kid\\b"), verif_txt)
            @test occursin(gh, verif_txt)
        end
    end

    @testset "Graduate exercises across the chapter" begin
        exercise_pages = (
            "projection.md" => 3,
            "hamiltonians.md" => 3,
            "solver.md" => 3,
            "closedloop.md" => 3
        )
        total_exercises = 0
        for (fname, expected_count) in exercise_pages
            ex_sec = rd_extract_section(
                pages[fname], r"(?m)^##\s+(?:\[)?Exercises(?:\]\(@id [^)]+\))?\s*$")
            @test !isempty(ex_sec)
            items = collect(eachmatch(r"(?m)^(\d+)\.\s+(.+)", ex_sec))
            @test length(items) == expected_count
            @test [parse(Int, m.captures[1]) for m in items] == collect(1:expected_count)
            for m in items
                @test length(strip(m.captures[2])) >= 20
            end
            total_exercises += length(items)
        end
        @test total_exercises >= 3
    end

    @testset "Cross-page invariants: zero K-codes, local paths, ranking words, table pipes, and links" begin
        anchors = rd_all_doc_anchors(RD_DOCS)
        headings = rd_all_doc_headings(RD_DOCS)

        # Tutorial pages carry zero bare K-codes, zero local paths, zero ranking words, zero raw test/*.jl paths
        for fname in RD_TUTORIAL_FILES
            txt = pages[fname]
            @test !occursin(r"\bK\d+\b", txt)
            @test !occursin("~/", txt)
            @test !occursin("/Users/", txt)
            @test !occursin(r"\b(best|winner|outperform\w*|superior)\b"i, txt)
            @test !occursin(r"\btest/[A-Za-z0-9_/]+\.jl\b", txt)
        end

        # Verification page carries zero local paths
        @test !occursin("~/", verif_txt)
        @test !occursin("/Users/", verif_txt)

        # All 11 pages: clean Markdown.Table parsing, zero bare | inside math in tables, valid links and citations
        all_11 = [(joinpath(RD_DIR, f), pages[f]) for f in RD_TUTORIAL_FILES]
        push!(all_11, (RD_VERIF_MD, verif_txt))
        for (path, txt) in all_11
            doc = Markdown.parse(txt)
            for tbl in filter(x -> x isa Markdown.Table, doc.content)
                ncols = length(tbl.rows[1])
                for row in tbl.rows
                    @test length(row) == ncols
                    for cell in row
                        @test !rd_has_raw_double_backticks(cell)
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
            # Every inline LaTeX macro uses double backticks rather than single code backticks
            @test !occursin(r"(?<!`)`\\[A-Za-z][^`\n]*`(?!`)", cleaned)

            for m in eachmatch(r"\[([^\[\]]+)\]\(@ref(?:\s+([^)\s]+))?\)", cleaned)
                label = strip(m.captures[1])
                target = m.captures[2] === nothing ? nothing : strip(m.captures[2])
                if startswith(label, "`") && endswith(label, "`") &&
                   !startswith(label, "``")
                    spec = target !== nothing ? target : strip(label[2:(end - 1)])
                    ok_def, ok_doc = rd_binding_documented(spec)
                    @test ok_def
                    @test ok_doc
                elseif target !== nothing
                    @test target in anchors
                else
                    @test label in headings
                end
            end
            for key in rd_extract_cite_keys(txt)
                @test key in bib_keys
            end
            base_dir = dirname(path)
            for m in eachmatch(r"\[[^\]]+\]\(([^)#\s]+\.md)(?:#[^)\s]+)?\)", cleaned)
                @test isfile(normpath(joinpath(base_dir, m.captures[1])))
            end
        end
    end
end
