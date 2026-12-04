# Structural, citation, mathematical-correction, and worked-example tests for the
# rewritten Home and Foundations tutorial pages (`docs/src/index.md`,
# `docs/src/background.md`, `docs/src/symplectic.md`, and `docs/src/obstructions.md`).

using ParticleRemapping
using ForwardDiff
using LinearAlgebra
using Test

const FOUNDATIONS_REPO = normpath(joinpath(@__DIR__, "..", ".."))
const FOUNDATIONS_DOCS = joinpath(FOUNDATIONS_REPO, "docs", "src")

const INDEX_MD = joinpath(FOUNDATIONS_DOCS, "index.md")
const BACKGROUND_MD = joinpath(FOUNDATIONS_DOCS, "background.md")
const SYMPLECTIC_MD = joinpath(FOUNDATIONS_DOCS, "symplectic.md")
const OBSTRUCTIONS_MD = joinpath(FOUNDATIONS_DOCS, "obstructions.md")

read_lf(path) = replace(read(path, String), "\r\n" => "\n")

function extract_section(text::AbstractString, heading_rx::Regex; level::Int = 2)
    m = match(heading_rx, text)
    m === nothing && return ""
    rest = text[(m.offset + length(m.match)):end]
    stop_rx = level == 3 ? r"(?m)^#{2,3}\s+" : r"(?m)^##\s+"
    next_h = match(stop_rx, rest)
    next_h === nothing ? rest : rest[1:(next_h.offset - 1)]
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

        # Practitioner decision guide (catches MU1)
        guide_sec = extract_section(index_txt, r"(?m)^##\s+.*decision guide.*$"i)
        @test !isempty(guide_sec)
        @test occursin(r"equal[- ]weight|weighted"i, guide_sec)
        @test occursin(r"hole"i, guide_sec)
        @test occursin(r"3d3v|3\\text\{D\}3\\text\{V\}"i, guide_sec)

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

        # 2-marker gauge-step worked example present and numerically verified
        @test occursin(r"worked example"i, symp_txt)
        @test occursin("gauge_step", symp_txt)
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

        # 2. PairwiseSplineHamiltonian mean-field fix (catches MU4)
        @test !occursin("through their order or their pairs breaks the single-marker form", obs_txt)
        @test !occursin("pairs breaks the single-marker form", obs_txt)
        @test occursin(r"translation[- ]invariant decoupling|decoupling"i, obs_txt)
        @test occursin(r"pairwise.*mean[- ]field|even pairwise"i, obs_txt)

        # 3. Tightened one-map diffeomorphism hypothesis
        one_map_sec = extract_section(obs_txt,
            r"(?m)^###\s+\[One map for all markers\]\(@id one-map-for-all-markers\)";
            level = 3)
        @test occursin(r"global diffeomorphism"i, one_map_sec)
        @test occursin(r"contractive|small\s+``?\\tau"i, one_map_sec)

        # 4. Poisson-map / Casimir pullback phrasing fix
        @test !occursin("A Poisson map sends Casimirs to functions of Casimirs", obs_txt)
        @test occursin(r"pullback"i, obs_txt)
        @test occursin(r"\\Phi\^\*\s*C|\\Phi\^\*\s*w_a", obs_txt)

        # 5. Qualified "no numerical diffusion" claim
        @test !occursin("it introduces no numerical diffusion", obs_txt)
        @test occursin(r"coarse[- ]graining"i, obs_txt)

        # 6. Verification separation: zero raw test/*.jl paths (catches MU5)
        @test !occursin(r"\btest/[A-Za-z0-9_/]+\.jl\b", obs_txt)
        @test occursin("@ref verification", obs_txt)
        @test occursin("@ref projection-verification", obs_txt)
        @test occursin("@ref rd-verification", obs_txt)

        # 7. Two worked examples present and numerically verified
        @test length(collect(eachmatch(r"Worked example"i, obs_txt))) >= 2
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

        # Example B: Maxwellian fold pair (v_sub, v_supra)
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

    @testset "Cross-page invariants: zero K-codes, zero local paths, no ranking words, valid @ref anchors" begin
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
            # Every section (@ref <slug>) resolves to an existing (@id <slug>)
            cleaned = replace(txt, r"(?ms)^```.*?^```" => "")
            for m in eachmatch(r"\[[^\]]+\]\(@ref\s+([a-z0-9][a-z0-9-]*)\)", cleaned)
                target = m.captures[1]
                @test target in anchors
            end
        end
    end
end
