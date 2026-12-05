# Structural, citation, mathematical-correction, and worked-example tests for the
# rewritten Home and Foundations tutorial pages (`docs/src/index.md`,
# `docs/src/background.md`, `docs/src/symplectic.md`, and `docs/src/obstructions.md`).

using ParticleRemapping
using ForwardDiff
using LinearAlgebra
using Printf
using Test

const Markdown = Base.loaded_modules[Base.PkgId(
    Base.UUID("d6f4376e-aef5-505a-96c1-9c027394607a"), "Markdown")]

const FOUNDATIONS_REPO = normpath(joinpath(@__DIR__, "..", ".."))
const FOUNDATIONS_DOCS = joinpath(FOUNDATIONS_REPO, "docs", "src")

const INDEX_MD = joinpath(FOUNDATIONS_DOCS, "index.md")
const BACKGROUND_MD = joinpath(FOUNDATIONS_DOCS, "background.md")
const SYMPLECTIC_MD = joinpath(FOUNDATIONS_DOCS, "symplectic.md")
const OBSTRUCTIONS_MD = joinpath(FOUNDATIONS_DOCS, "obstructions.md")

const PR_DOC_MODULES = (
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

function extract_cite_keys(text::AbstractString)
    keys_found = Set{String}()
    # Strip fenced code blocks and inline code spans before scanning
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

@testset "Foundations tutorial pages" begin
    index_txt = read_lf(INDEX_MD)
    bg_txt = read_lf(BACKGROUND_MD)
    symp_txt = read_lf(SYMPLECTIC_MD)
    obs_txt = read_lf(OBSTRUCTIONS_MD)

    @testset "extract_section handles non-ASCII headings" begin
        sample = "# Title\n\n## Vlasov–Poisson\nBody line.\n\n## Next—Section\nOther.\n"
        sec = extract_section(sample, r"(?m)^##\s+Vlasov–Poisson\s*$")
        @test strip(sec) == "Body line."
        sub_sample = "## Outer\n### Fold—Example\nInner body.\n### Next\nRest.\n"
        sub_sec = extract_section(sub_sample, r"(?m)^###\s+Fold—Example\s*$"; level = 3)
        @test strip(sub_sec) == "Inner body."
    end

    @testset "docs/src/index.md: taxonomy, decision guide, roadmap, and quick start" begin
        # Structural taxonomy table (catches MU1)
        tax_sec = extract_section(index_txt, r"(?m)^##\s+.*taxonomy.*$"i)
        @test !isempty(tax_sec)
        @test occursin(r"(?m)^\|.*\|.*\|", tax_sec)
        for construction in (
            "Hamiltonian particle projection",
            "Spline-projection redistribution",
            "Gauge rezoning",
            "Sliced redistribution"
        )
            @test occursin(construction, tax_sec)
        end
        @test occursin(r"\\omega_N"i, tax_sec)
        @test occursin(r"closed[- ]loop"i, tax_sec)
        @test occursin(r"hole"i, tax_sec)
        @test occursin(r"3d3v|3\\text\{D\}3\\text\{V\}"i, tax_sec)

        # Practitioner decision guide (catches MU1): bind checks to table data rows
        guide_sec = extract_section(index_txt, r"(?m)^##\s+.*decision guide.*$"i)
        @test !isempty(guide_sec)
        guide_tables = filter(x -> x isa Markdown.Table, Markdown.parse(guide_sec).content)
        @test length(guide_tables) == 1
        guide_rows = [join(sprint.(Markdown.plain, r), " | ")
                      for r in only(guide_tables).rows[2:end]]
        @test any(row -> occursin(r"equal[- ]weight|weighted"i, row), guide_rows)
        @test any(row -> occursin(r"hole"i, row), guide_rows)
        @test any(row -> occursin(r"3d3v|3\\text\{D\}3\\text\{V\}"i, row), guide_rows)

        # Complete Foundations and Closing chapters roadmaps
        for page_title in (
            "Background",
            "Canonical structure of weighted markers",
            "Symplectic redistribution",
            "Standard experiments",
            "One example, every method"
        )
            @test occursin(page_title, index_txt)
        end
        for closing_title in (
            "Comparison and open questions",
            "Verification",
            "Known issues",
            "Library",
            "Figures and animations",
            "References"
        )
            @test occursin(closing_title, index_txt)
        end
        @test occursin("@ref verification-known-issues", index_txt)

        # Accurate test-group summary
        @test occursin("`core`", index_txt)
        @test occursin("`quality`", index_txt)
        @test occursin("`slow`", index_txt)

        # Quick-start contract pinned by test/projection/example.jl
        @test occursin("wave_example()", index_txt)
        @test occursin("HatProjection(16, 17)", index_txt)
        @test !occursin("lattice_example()", index_txt)
        @test !occursin("HatProjection(12, 13)", index_txt)
    end

    @testset "docs/src/background.md: Vlasov–Poisson, classical PIC citations, anchors, video, glossary" begin
        # Vlasov–Poisson and Vlasov–Maxwell derivation + weak-form consistency
        @test occursin(r"Vlasov[–-]Poisson", bg_txt)
        @test occursin(r"Vlasov[–-]Maxwell", bg_txt)
        @test occursin(r"\\Delta(?:_x)?\s*\\phi|\\nabla(?:_x)?\^2\s*\\phi", bg_txt)
        @test occursin(r"\\varphi", bg_txt)
        @test occursin(r"filament"i, bg_txt)

        # Required classical PIC and remapping citations (catches MU2)
        bg_cites = extract_cite_keys(bg_txt)
        for key in (
            "Low:1958",
            "BirdsallLangdon:2004",
            "HockneyEastwood:1988",
            "Lapenta:2002",
            "WangMillerColella:2011",
            "Faghihi:2020"
        )
            @test key in bg_cites
        end

        # Preserved anchors and video embed
        for anchor in ("requirements", "constructions", "notation")
            @test occursin("(@id $anchor)", bg_txt)
        end
        @test occursin("<video src=\"./background-clustering.mp4\"", bg_txt)

        # Complete collision-free notation glossary
        not_sec = extract_section(bg_txt, r"(?m)^##\s+\[Notation\]\(@id notation\)\s*$")
        @test !isempty(not_sec)
        for sym in (
            "x_a", "v_a", "w_a", "p_a", "P", "\\omega_N",
            "\\mathcal{Z}", "\\mathcal{M}", "\\mathbb{J}", "f_h",
            "S_i", "\\mathcal{M}_i^{(k)}", "\\psi", "\\lambda_a"
        )
            @test occursin(sym, not_sec)
        end
        # Notation table parses cleanly (K row not split by bare | inside math)
        not_tables = filter(x -> x isa Markdown.Table, Markdown.parse(not_sec).content)
        @test length(not_tables) == 1
        k_rows = filter(
            r -> occursin("tfrac{1}{2}", join(string.(r), " ")), only(not_tables).rows)
        @test length(k_rows) == 1
        @test length(only(k_rows)) == 2
        @test occursin("v_a", sprint(Markdown.plain, only(k_rows)[1]))
        @test occursin("kinetic energy", lowercase(sprint(Markdown.plain, only(k_rows)[2])))
        @test occursin("p_a", sprint(Markdown.plain, only(k_rows)[2]))
        # Chapter-local map symbols W(ζ)/W(x, p) and P_{\bar{x}}(\bar{v}) are disambiguated
        @test occursin("W(\\zeta)", not_sec)
        @test occursin("W(x, p)", not_sec)
        @test occursin("P_{\\bar{x}}(\\bar{v})", not_sec)
    end

    @testset "docs/src/symplectic.md: Low's action, exterior calculus, T^d exactness fix, example, exercises" begin
        # Required citations
        symp_cites = extract_cite_keys(symp_txt)
        for key in (
            "Low:1958",
            "Kraus:2017gempic",
            "SquireQinTang:2012",
            "EvstatievShadwick:2013",
            "HairerLubichWanner:2006",
            "MarsdenWest:2001"
        )
            @test key in symp_cites
        end

        # Exterior-calculus primer elements
        @test occursin(r"\\mathrm\{d\}\^2\s*=\s*0", symp_txt)
        @test occursin(
            r"\\mathcal\{L\}_X\s*=\s*\\mathrm\{d\}\s*\\iota_X\s*\+\s*\\iota_X\s*\\mathrm\{d\}",
            symp_txt)
        @test occursin(r"D\\Phi\^\{\\mathsf\{T\}\}\s*\\mathbb\{J\}\s*D\\Phi\s*=\s*\\mathbb\{J\}", symp_txt)

        # Global exactness fix on T^d × R^d (catches MU3)
        @test !occursin("is closed, hence exact", symp_txt)
        @test !occursin("closed, hence exact", symp_txt)
        @test occursin(r"H\^1\(\\mathbb\{T\}\^d", symp_txt)
        @test occursin(r"locally\s+Hamiltonian"i, symp_txt)
        @test occursin(r"flux|period"i, symp_txt)

        # Default pullback_residual FD order matches fd_jacobian (order = 2, h = 1e-5)
        pb_m = match(r"\[`pullback_residual`\]\(@ref\)\s*\(([^)]+)\)", symp_txt)
        @test pb_m !== nothing
        @test occursin(r"second-order"i, pb_m.captures[1])
        @test !occursin(r"fourth-order"i, pb_m.captures[1])

        # 2-marker gauge-step worked example subsection present and numbers match Julia (catches MU3)
        wex_sec = extract_section(symp_txt, r"(?m)^###\s+Worked example:.*$"i; level = 3)
        @test !isempty(wex_sec)
        @test occursin("gauge_step", wex_sec)
        @test occursin("```@example symplectic", wex_sec)
        mk1 = Markers([0.5, 1.5], [2.0, -1.0], [0.25, 0.75]; m = 2.0)
        λ = [0.5, 2.0]
        mk1_bar = gauge_step(mk1, λ)
        @test momentum(mk1) ≈ [1.0, -1.5] rtol = 8 * eps(Float64)
        @test momentum(mk1_bar) ≈ momentum(mk1) rtol = 8 * eps(Float64)
        @test total_momentum(mk1_bar) ≈ total_momentum(mk1) rtol = 8 * eps(Float64)
        @test total_momentum(mk1) ≈ -0.5 rtol = 8 * eps(Float64)
        @test mk1_bar.v ≈ [1.0, -2.0] rtol = 8 * eps(Float64)
        @test mk1_bar.w ≈ [0.5, 0.375] rtol = 8 * eps(Float64)
        @test total_weight(mk1) ≈ 1.0 rtol = 8 * eps(Float64)
        @test total_weight(mk1_bar) ≈ 0.875 rtol = 8 * eps(Float64)
        @test kinetic_energy(mk1) ≈ 1.75 rtol = 8 * eps(Float64)
        @test kinetic_energy(mk1_bar) ≈ 2.0 rtol = 8 * eps(Float64)
        for printed in (
            @sprintf("%.2f", mk1_bar.w[1]),
            @sprintf("%.3f", mk1_bar.w[2]),
            @sprintf("%.3f", total_weight(mk1_bar)),
            @sprintf("%.1f", total_momentum(mk1)),
            @sprintf("%.2f", kinetic_energy(mk1)),
            @sprintf("%.2f", kinetic_energy(mk1_bar)),
            @sprintf("%.1f", mk1_bar.v[1]),
            @sprintf("%.1f", mk1_bar.v[2]),
            @sprintf("%.1f", momentum(mk1)[1]),
            @sprintf("%.1f", momentum(mk1)[2])
        )
            @test occursin(printed, wex_sec)
        end
        y1 = [0.5, 2.0, 0.25, 1.5, -1.0, 0.75]
        G_map(y) = [y[1], λ[1] * y[2], y[3] / λ[1], y[4], λ[2] * y[5], y[6] / λ[2]]
        DG = ForwardDiff.jacobian(G_map, y1)
        Ω0 = presymplectic_matrix(y1; m = 2.0)
        Ω1 = presymplectic_matrix(G_map(y1); m = 2.0)
        @test norm(transpose(DG) * Ω1 * DG - Ω0) ≤ 8 * eps(Float64) * norm(Ω0)

        # Exercises section with at least 3 numbered exercises (catches MU3)
        ex_sec = extract_section(symp_txt, r"(?m)^##\s+(?:\[)?Exercises(?:\]\(@id [^)]+\))?\s*$")
        @test !isempty(ex_sec)
        @test length(collect(eachmatch(r"(?m)^\d+\.\s+", ex_sec))) >= 3

        # Preserved anchors and figure
        for anchor in (
            "weighted-markers",
            "canonical-coordinates",
            "presymplectic-form",
            "kernel-gauge",
            "factorisation-lemma",
            "symplecticity-conditions",
            "gauge-step",
            "elementary-canonical-maps"
        )
            @test occursin("(@id $anchor)", symp_txt)
        end
        @test occursin("plot_gauge_orbits()", symp_txt)
    end

    @testset "docs/src/obstructions.md: mathematical fixes, worked examples, exercises, verification separation" begin
        # 1. Construction ordinal fix (catches MU4)
        @test !occursin("canonical transport of the first construction", obs_txt)
        @test occursin("third construction", obs_txt)

        # 2. PairwiseSplineHamiltonian mean-field fix scoped to uncoupled-maps (catches MU4)
        uncoupled_sec = extract_section(obs_txt,
            r"(?m)^###\s+\[Uncoupled maps\]\(@id uncoupled-maps\)";
            level = 3)
        @test !isempty(uncoupled_sec)
        @test occursin(r"even pairwise potentials.*mean[- ]field"i, uncoupled_sec)
        @test occursin(
            r"still obeys\*?\s+Proposition \(one map for all markers\)"i, uncoupled_sec)
        @test occursin(r"translation[- ]invariant decoupling"i, uncoupled_sec)
        @test !occursin(
            "through their order or their pairs breaks the single-marker form", obs_txt)
        @test !occursin("pairs breaks the single-marker form", obs_txt)
        @test !occursin(
            r"pairwise\b[^\n.]*\b(break|breaks|escape|escapes)\b[^\n.]*\b(single[- ]marker|mean[- ]field)"i,
            obs_txt)

        # 3. Tightened one-map diffeomorphism hypothesis
        one_map_sec = extract_section(obs_txt,
            r"(?m)^###\s+\[One map for all markers\]\(@id one-map-for-all-markers\)";
            level = 3)
        @test occursin(r"global diffeomorphism"i, one_map_sec)
        @test occursin(r"contractive|small\s+``?\\tau"i, one_map_sec)

        # 4. Poisson-map / Casimir pullback phrasing fix in two-readings
        two_readings_sec = extract_section(obs_txt,
            r"(?m)^###\s+\[Two readings of symplecticity\]\(@id two-readings\)";
            level = 3)
        @test !isempty(two_readings_sec)
        @test !occursin(
            "A Poisson map sends Casimirs to functions of Casimirs", two_readings_sec)
        @test !occursin(r"pushforward|maps Casimirs forward"i, two_readings_sec)
        @test occursin(r"pullback"i, two_readings_sec)
        @test occursin(r"\\Phi\^\*\s*C|\\Phi\^\*\s*w_a", two_readings_sec)

        # 5. Qualified "no numerical diffusion" claim
        @test !occursin("it introduces no numerical diffusion", obs_txt)
        @test occursin(r"coarse[- ]graining"i, obs_txt)

        # 6. Verification separation: zero raw test/*.jl paths (catches MU5)
        @test !occursin(r"\btest/[A-Za-z0-9_/]+\.jl\b", obs_txt)
        @test occursin("@ref verification", obs_txt)
        @test occursin("@ref projection-verification", obs_txt)
        @test occursin("@ref rd-verification", obs_txt)

        # 7. Two worked examples present and printed values verified against Julia
        wex_a = extract_section(
            obs_txt, r"(?m)^###\s+Worked example:.*coincident.*$"i; level = 3)
        @test !isempty(wex_a)
        @test occursin("```@example obstructions", wex_a)
        @test occursin("effective_divergence", wex_a)
        @test occursin("compressibility_bracket", wex_a)
        # Example A: 2-marker coincident (x, p) distinct weights
        Ψ_ex(x, p, w) = 0.5 * log(w) * p[1]^2
        W_ex(x, p) = exp(0.4 * x[1])
        ζ0 = [0.7, 1.5]
        @test effective_divergence(Ψ_ex, W_ex, ζ0, 1) ≈ 0.4 * ζ0[2] rtol = 8 * eps(Float64)
        @test compressibility_bracket(Ψ_ex, W_ex, ζ0, 1) ≈ 0.4 * ζ0[2] rtol = 8 *
                                                                              eps(Float64)
        # Coincident (x₀, p₀) = (0, 1) with w₁ = 1/2, w₂ = 2 under τ = 1 flow:
        x1_bar, x2_bar = -log(2.0), log(2.0)
        @test abs(x2_bar - x1_bar) ≈ 2 * log(2.0) rtol = 8 * eps(Float64)
        @test occursin(@sprintf("%.4f", abs(x1_bar)), wex_a)
        @test occursin(@sprintf("%.4f", abs(x2_bar - x1_bar)), wex_a)

        # Example B: Maxwellian fold pair (v_sub, v_supra)
        wex_b = extract_section(
            obs_txt, r"(?m)^###\s+Worked example:.*Maxwellian.*$"i; level = 3)
        @test !isempty(wex_b)
        @test occursin("```@example obstructions", wex_b)
        @test occursin("velocity_fold_momentum", wex_b)
        vth, m_f, ΔΩ = 1.3, 1.5, 0.2
        f_M(v) = isotropic_maxwellian(v; vth = vth)
        P_M(v) = velocity_fold_momentum(f_M, v; m = m_f, ΔΩ = ΔΩ)
        D_M(v) = velocity_fold_determinant(f_M, v; m = m_f, ΔΩ = ΔΩ)
        pmax = maxwellian_fold_momentum_bound(; vth = vth, m = m_f, ΔΩ = ΔΩ)
        v_sub = 0.5 * vth
        lo, hi = vth, 10vth
        for _ in 1:200
            mid = (lo + hi) / 2
            P_M(mid) > P_M(v_sub) ? (lo = mid) : (hi = mid)
        end
        v_supra = lo
        @test 0 < P_M(v_sub) < pmax
        @test P_M(v_sub) ≈ P_M(v_supra) rtol = 8 * eps(Float64)
        @test D_M(v_sub) > 0
        @test D_M(v_supra) < 0
        @test abs(D_M(vth)) ≤ 8 * eps(Float64)
        @test maxwellian_fold_roots(0.5 * maxwellian_fold_peak()) == 2
        @test maxwellian_fold_roots(1.5 * maxwellian_fold_peak()) == 0
        for printed in (
            @sprintf("%.6f", pmax),
            @sprintf("%.6f", ΔΩ * f_M(v_sub)),
            @sprintf("%.6f", P_M(v_sub)),
            @sprintf("%.6f", D_M(v_sub)),
            @sprintf("%.6f", v_supra / vth),
            @sprintf("%.6f", v_supra),
            @sprintf("%.6f", ΔΩ * f_M(v_supra)),
            @sprintf("%.6f", D_M(v_supra))
        )
            @test occursin(printed, wex_b)
        end

        # 8. Exercises section with at least 3 numbered exercises
        ex_sec = extract_section(obs_txt, r"(?m)^##\s+(?:\[)?Exercises(?:\]\(@id [^)]+\))?\s*$")
        @test !isempty(ex_sec)
        @test length(collect(eachmatch(r"(?m)^\d+\.\s+", ex_sec))) >= 3

        # 9. Preserved anchors, plots, and video
        for anchor in (
            "obstructions",
            "finite-marker-sets",
            "liouville-holes",
            "one-map-for-all-markers",
            "holes-persist",
            "uncoupled-maps",
            "weight-dependent-hamiltonians",
            "velocity-momentum-fold",
            "state-dependent-parameters",
            "two-readings",
            "closed-loop-identity",
            "variational-closure"
        )
            @test occursin("(@id $anchor)", obs_txt)
        end
        @test occursin("plot_mean_field_step", obs_txt)
        @test occursin("<video src=\"./mean-field-step.mp4\"", obs_txt)
        @test occursin("plot_velocity_momentum_fold", obs_txt)
    end

    @testset "Cross-page invariants: tables, links, @ref bindings, zero K-codes, zero local paths" begin
        anchors = all_doc_anchors(FOUNDATIONS_DOCS)
        for (name, txt) in (
            ("index.md", index_txt),
            ("background.md", bg_txt),
            ("symplectic.md", symp_txt),
            ("obstructions.md", obs_txt)
        )
            # Zero bare K-codes (catches MU5)
            @test !occursin(r"\bK\d+\b", txt)
            # Zero local filesystem paths
            @test !occursin("~/", txt)
            @test !occursin("/Users/", txt)
            # Zero ranking language
            @test !occursin(r"\b(best|winner|outperform\w*|superior)\b"i, txt)
            # Zero raw test/*.jl paths in pedagogical chapters
            if name != "index.md"
                @test !occursin(r"\btest/[A-Za-z0-9_/]+\.jl\b", txt)
            end

            # Every Markdown.Table parses with intact column count and zero unparsed `` fragments
            doc = Markdown.parse(txt)
            for tbl in filter(x -> x isa Markdown.Table, doc.content)
                ncols = length(tbl.rows[1])
                for row in tbl.rows
                    @test length(row) == ncols
                    for cell in row
                        @test !occursin("``", sprint(Markdown.plain, cell))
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
            # Every section (@ref <slug>) resolves to an existing (@id <slug>)
            for m in eachmatch(r"\[[^\]]+\]\(@ref\s+([a-z0-9][a-z0-9-]*)\)", cleaned)
                target = m.captures[1]
                @test target in anchors
            end
            # Every backticked symbol (@ref) resolves to a documented ParticleRemapping binding
            for m in eachmatch(r"\[`([^`]+)`\]\(@ref(?:\s+([^)]+))?\)", cleaned)
                spec = m.captures[2] !== nothing ? strip(m.captures[2]) :
                       strip(m.captures[1])
                ok_def, ok_doc = binding_documented(spec)
                @test ok_def
                @test ok_doc
            end
            # Every relative .md link resolves to an existing file in docs/src/
            for m in eachmatch(r"\[[^\]]+\]\(([^)#\s]+\.md)(?:#[^)\s]+)?\)", cleaned)
                @test isfile(joinpath(FOUNDATIONS_DOCS, m.captures[1]))
            end
        end
    end
end
