# Structural, citation, mathematical-consistency, and worked-example tests for the
# Hamiltonian particle projection tutorial pages (`docs/src/projection/*.md`, excluding
# `library.md`) and its verification ledger (`docs/src/verification/projection.md`).

using ParticleRemapping
using ForwardDiff
using LinearAlgebra
using Printf
using Test

const Markdown = Base.loaded_modules[Base.PkgId(
    Base.UUID("d6f4376e-aef5-505a-96c1-9c027394607a"), "Markdown")]

const PROJ_REPO = normpath(joinpath(@__DIR__, "..", ".."))
const PROJ_DOCS = joinpath(PROJ_REPO, "docs", "src")
const PROJ_DIR = joinpath(PROJ_DOCS, "projection")
const VERIF_PROJ_MD = joinpath(PROJ_DOCS, "verification", "projection.md")
const REFS_BIB = joinpath(PROJ_DOCS, "refs.bib")

const PROJ_TUTORIAL_FILES = (
    "index.md",
    "construction.md",
    "nonseparable.md",
    "charge.md",
    "lowrank.md",
    "algorithm.md",
    "experiments.md",
    "checks.md",
    "holes.md",
    "limitations.md"
)

const PROJ_DOC_MODULES = (
    ParticleRemapping,
    ParticleRemapping.Projection,
    ParticleRemapping.Redistribution,
    ParticleRemapping.Remapping,
    ParticleRemapping.SlicedRedistribution
)

const EXPECTED_ANCHORS = Dict(
    "index.md" =>
        ("projection-index", "projection-example", "projection-clustered-example"),
    "construction.md" => (
        "projection-construction", "projection-projection", "projection-targets",
        "projection-hamiltonian", "projection-parametrisation",
        "projection-stage-jacobians", "projection-fit", "projection-final-reweighting"
    ),
    "nonseparable.md" => ("projection-nonseparable",),
    "charge.md" => ("projection-charge",),
    "lowrank.md" => ("projection-lowrank", "projection-bug"),
    "algorithm.md" => ("projection-algorithm",),
    "experiments.md" => ("projection-experiments",),
    "checks.md" => ("projection-checks",),
    "holes.md" => ("projection-hole-filling", "projection-push-test"),
    "limitations.md" => (
        "projection-limitations-page", "projection-properties", "projection-limitations",
        "projection-known-issues", "projection-open-questions",
        "projection-higher-dimensions", "projection-implemented", "projection-cost-3d3v"
    )
)

const EXPECTED_VIDEOS = Dict(
    "index.md" => ("projection-stages.mp4", "projection-clustered.mp4"),
    "construction.md" => ("moser-targets.mp4",),
    "experiments.md" => (
        "checkerboard-kick-drift.mp4", "checkerboard-non-separable.mp4",
        "long-run-kick-drift.mp4", "long-run-non-separable.mp4"
    ),
    "holes.md" => (
        "remap-non-separable-pi.mp4", "remap-kick-drift-pi2.mp4", "dlra.mp4"
    )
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

function has_unparsed_double_backticks(node)
    if node isa AbstractString
        return occursin("``", node)
    elseif node isa AbstractVector
        return any(has_unparsed_double_backticks, node)
    elseif node isa Markdown.Bold || node isa Markdown.Italic || node isa Markdown.Link
        return has_unparsed_double_backticks(node.text)
    elseif node isa Markdown.Paragraph
        return has_unparsed_double_backticks(node.content)
    elseif node isa Markdown.Code
        return occursin("``", node.code)
    elseif node isa Markdown.LaTeX
        return occursin("``", node.formula)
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

function all_bib_keys(bib_path::AbstractString)
    txt = read_lf(bib_path)
    Set(strip(m.captures[1]) for m in eachmatch(r"(?m)^@[A-Za-z]+\{([^,\s]+),", txt))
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
    for m in PROJ_DOC_MODULES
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

@testset "Hamiltonian particle projection tutorial documentation" begin
    texts = Dict(f => read_lf(joinpath(PROJ_DIR, f)) for f in PROJ_TUTORIAL_FILES)
    verif_txt = read_lf(VERIF_PROJ_MD)
    bib_keys = all_bib_keys(REFS_BIB)

    @testset "Preserved anchors, videos, onboarding order, and unified notation" begin
        for (file, anchors) in EXPECTED_ANCHORS
            txt = texts[file]
            for a in anchors
                @test occursin("(@id $a)", txt)
            end
        end
        @test occursin("(@id projection-verification)", verif_txt)

        for (file, vids) in EXPECTED_VIDEOS
            txt = texts[file]
            for v in vids
                @test occursin("<video src=\"./$v\"", txt)
            end
        end

        # Clean onboarding: baseline wave_example precedes clustered_example in index.md
        idx_txt = texts["index.md"]
        p_main = findfirst("(@id projection-example)", idx_txt)
        p_cl = findfirst("(@id projection-clustered-example)", idx_txt)
        @test p_main !== nothing && p_cl !== nothing
        @test first(p_main) < first(p_cl)
        @test occursin("<AlgorithmPlayer :player=\"projection\" />", idx_txt)
        @test occursin(r"a\s*=\s*1,\s*\\dots,\s*N", idx_txt)
    end

    @testset "docs/src/projection/construction.md: fit widths, Moser ODE, target_exponent, DogLeg, worked example" begin
        txt = texts["construction.md"]
        cites = extract_cite_keys(txt)
        @test "Moser:1965" in cites
        @test "NocedalWright:2006" in cites

        # Fit objective uses plain lifted differences and method.projection widths (no L/32 contradiction)
        fit_sec = extract_section(txt, r"(?m)^##\s+\[The fit\]\(@id projection-fit\)\s*$")
        @test !isempty(fit_sec)
        @test !occursin(r"L\s*/\s*32", fit_sec)
        @test !occursin(r"2\s*V\s*/\s*32", fit_sec)
        @test !occursin("minimum-image distance", fit_sec)
        @test !occursin("|x^S_a - x^*_a|_L", fit_sec)
        @test occursin(r"\\ell_x\s*=\s*(?:L\s*/\s*n_X|\\frac\{L\}\{n_X\})", fit_sec)
        @test occursin(
            r"\\ell_v\s*=\s*(?:2\s*V\s*/\s*\(n_V\s*-\s*1\)|\\frac\{2\s*V\}\{n_V\s*-\s*1\})",
            fit_sec)
        @test occursin("HatProjection(32, 33)", fit_sec)
        # Gauss-Newton / DogLeg trust-region & QR derivation
        @test occursin(r"DogLeg|dogleg"i, fit_sec)
        @test occursin(r"trust[- ]region"i, fit_sec)
        @test occursin(r"Cauchy\s+point|Gauss[–-]Newton"i, fit_sec)
        @test occursin(r"QR", fit_sec)
        @test occursin(
            r"R_k\s*\\,\s*p\^\{\\mathrm\{GN\}\}_k\s*=\s*-Q_k\^\\top\s*\\tilde\{r\}_k",
            fit_sec)
        @test occursin(
            r"p\^\{\\mathrm\{C\}\}_k\s*=\s*-\\frac\{\\lVert\s*g_k\s*\\rVert_2\^2\}\{\\lVert\s*\\tilde\{J\}_k\s*g_k\s*\\rVert_2\^2\}",
            fit_sec)
        @test occursin(r"p\^\{\\mathrm\{GN\}\}_k\s*-\s*p\^\{\\mathrm\{C\}\}_k", fit_sec)
        # Exercise 3 calls _node_volume with its HatProjection argument
        @test occursin("\\text{\\_node\\_volume}(hp, j)", txt)
        @test !occursin("\\text{\\_node\\_volume}(j)", txt)

        # Consistent target_exponent weights and Maxwellian fold shift derivation
        tg_sec = extract_section(
            txt, r"(?m)^##\s+\[Target points\]\(@id projection-targets\)\s*$")
        @test !isempty(tg_sec)
        @test occursin(r"f\^\{1\s*\+\s*a\}", tg_sec)
        @test occursin(
            r"v_\{\\mathrm\{th\}\}\s*/\s*\\sqrt\{1\s*-\s*a\}|\\frac\{v_\{\\mathrm\{th\}\}\}\{\\sqrt\{1\s*-\s*a\}\}",
            tg_sec)
        @test occursin(r"g\^?\*_h", tg_sec)
        @test occursin("target_exponent", tg_sec)
        # Moser five-point discretisation on periodic-x / Neumann-v hat grid
        @test occursin(r"five-point"i, tg_sec)
        @test occursin(r"Neumann"i, tg_sec)
        @test occursin(r"\\dot\{y\}|\\mathrm\{d\}y\s*/\s*\\mathrm\{d\}t", tg_sec)

        # B-spline equal-weight fallback
        par_sec = extract_section(
            txt, r"(?m)^##\s+\[Parametrisation\]\(@id projection-parametrisation\)\s*$")
        @test !isempty(par_sec)
        @test occursin(r"\[\\ln w,\s*\\ln w\s*\+\s*1\]", par_sec)
        @test occursin(r"equal[- ]weights?"i, par_sec)

        # Worked example: Maxwellian target_exponent fold shift & consistent weights verified against Julia
        wex_sec = extract_section(
            txt, r"(?m)^###\s+Worked example:.*$"i; level = 3)
        @test !isempty(wex_sec)
        @test occursin("```@example construction", wex_sec)
        vth, a_exp = 1.0, 0.25
        v_fold = vth / sqrt(1 - a_exp)
        r_unif = exp(-2.0)
        r_cons = exp(-2.0 * (1 - a_exp))
        boost = r_cons / r_unif
        for printed in (
            @sprintf("%.4f", v_fold),
            @sprintf("%.4f", r_unif),
            @sprintf("%.4f", r_cons),
            @sprintf("%.4f", boost),
            "0.8"
        )
            @test occursin(printed, wex_sec)
        end
        hp = HatProjection(4, 5)
        xs_ex = [0.25π, 0.75π, 1.25π, 1.75π]
        vs_ex = [0.0, 0.0, 2.0, -2.0]
        ws_ex = [0.35, 0.35, 0.15, 0.15]
        f_maxw(xs, vs) = exp.(-vs .^ 2 ./ 2) ./ sqrt(2π)
        tg0 = projection_targets(
            hp, xs_ex, vs_ex, ws_ex; L = 2π, V = 3.0, density = f_maxw,
            target_exponent = 0.0)
        tga = projection_targets(
            hp, xs_ex, vs_ex, ws_ex; L = 2π, V = 3.0, density = f_maxw,
            target_exponent = 0.25)
        @test minimum(tga.w) > minimum(tg0.w)
        @test occursin(@sprintf("%.4f", minimum(tg0.w)), wex_sec)
        @test occursin(@sprintf("%.4f", minimum(tga.w)), wex_sec)
    end

    @testset "docs/src/projection/nonseparable.md: row-swapped Hessian, sensitivity derivation, worked example" begin
        txt = texts["nonseparable.md"]
        # Exact row-swapped Hessian convention (P ∇²φ_s with S (P ∇²φ_s) = J ∇²φ_s)
        @test !occursin("H_a = \\nabla^2 \\phi_s", txt)
        @test occursin(r"P\s*\\nabla\^2\s*\\phi_s", txt)
        @test occursin(
            r"S\s*\(?\s*P\s*\\nabla\^2\s*\\phi_s\s*\)?\s*=\s*\\mathbb\{J\}\s*\\nabla\^2\s*\\phi_s|S\s*P\s*=\s*\\mathbb\{J\}",
            txt)
        @test occursin(r"Schur"i, txt)
        @test occursin(r"\(I\s*\+\s*T\)", txt)

        # Worked example: 2-marker non-separable midpoint stage & linearised sensitivity vs ForwardDiff
        wex_sec = extract_section(txt, r"(?m)^###\s+Worked example:.*$"i; level = 3)
        @test !isempty(wex_sec)
        @test occursin("```@example nonseparable", wex_sec)
        w_ns = [0.25, 0.75]
        α_ns = w_ns ./ sum(w_ns)
        x_ns, v_ns = [1.0, 4.0], [0.5, -0.5]
        p_ns = w_ns .* v_ns
        θ_val = 0.1
        function one_stage_ns(θ_s)
            gφ(ξ, v, w) = ([θ_s * v[1] * cos(ξ[1]) * log(w)], [θ_s * sin(ξ[1]) * log(w)])
            X1, P1, _, _ = nonseparable_stage(
                reshape(x_ns, 1, :), reshape(p_ns, 1, :), w_ns, 1.0, gφ)
            vcat(vec(X1), vec(P1) ./ w_ns)
        end
        y_out = one_stage_ns(θ_val)
        dy_fd = ForwardDiff.derivative(one_stage_ns, θ_val)
        X1_v, V1_v = y_out[1:2], y_out[3:4]
        ξ0, ξ1 = x_ns .- dot(α_ns, x_ns), X1_v .- dot(α_ns, X1_v)
        S_mat, P_swap, J2 = Diagonal([1.0, -1.0]), [0.0 1.0; 1.0 0.0], [0.0 1.0; -1.0 0.0]
        T_mat, rhs_cb = zeros(2, 2), zeros(2)
        dξ_p, dv_p = zeros(2), zeros(2)
        AiS_list = Vector{Matrix{Float64}}(undef, 2)
        for k in 1:2
            ξb, vb = 0.5 * (ξ0[k] + ξ1[k]), 0.5 * (v_ns[k] + V1_v[k])
            lw = log(w_ns[k])
            H_sym = [-θ_val * vb * sin(ξb) * lw θ_val * cos(ξb) * lw;
                     θ_val * cos(ξb) * lw 0.0]
            H_swap = P_swap * H_sym
            @test S_mat * H_swap ≈ J2 * H_sym rtol = 8 * eps(Float64)
            Ai = inv(I - 0.5 * S_mat * H_swap)
            AiS = Ai * S_mat
            AiS_list[k] = AiS
            gθ = [sin(ξb) * lw, vb * cos(ξb) * lw]
            dy_k = AiS * gθ
            dξ_p[k], dv_p[k] = dy_k[1], dy_k[2]
            rhs_cb .+= α_ns[k] .* (gθ .+ 0.5 .* H_swap * dy_k)
            T_mat .+= 0.5 * α_ns[k] .* (H_swap * AiS)
        end
        dcb = (I + T_mat) \ rhs_cb
        dy_lin = vcat([dξ_p[k] - (AiS_list[k] * dcb)[1] + dcb[1] for k in 1:2],
            [dv_p[k] - (AiS_list[k] * dcb)[2] for k in 1:2])
        @test maximum(abs, dy_lin .- dy_fd) ≤ 8 * eps(Float64) * maximum(abs, dy_fd)
        nocentroid_err = maximum(abs, vcat(dξ_p, dv_p) .- dy_fd)
        @test nocentroid_err > 0.1
        for printed in (
            @sprintf("%.4f", dy_fd[1]),
            @sprintf("%.4f", dy_fd[3]),
            @sprintf("%.4f", dcb[1]),
            @sprintf("%.4f", dcb[2]),
            @sprintf("%.3f", nocentroid_err)
        )
            @test occursin(printed, wex_sec)
        end

        # Verify ±v coupling caption numbers against live computation
        pmv = pm_v_coupling()
        idx_pos = argmin(abs.(pmv.v .- 1.2))
        idx_neg = argmin(abs.(pmv.v .+ 1.2))
        @test pmv.separable[idx_pos] ≈ -pmv.separable[idx_neg] atol = 1e-6
        @test pmv.nonseparable[idx_pos] ≈ pmv.nonseparable[idx_neg] atol = 1e-12
        @test occursin(@sprintf("%.3f", abs(pmv.separable[idx_pos])), txt)
        @test occursin(@sprintf("%.3f", pmv.nonseparable[idx_pos]), txt)

        # Exercise 1: non-radial Hamiltonian with implicit midpoint vs trapezoidal rule O(τ^3)
        ex_sec = extract_section(txt, r"(?m)^##\s+Exercises\s*$")
        @test !isempty(ex_sec)
        @test occursin(
            r"H\(x,\s*p\)\s*=\s*\\tfrac\{1\}\{4\}\s*x\^4\s*\+\s*\\tfrac\{1\}\{2\}\s*p\^2",
            ex_sec)
        @test occursin(
            r"z'\s*=\s*z\s*\+\s*\\tfrac\{\\tau\}\{2\}\\mathbb\{J\}\(\\nabla H\(z\)\s*\+\s*\\nabla H\(z'\)\)",
            ex_sec)
        @test !occursin(
            "z' = z + \\tfrac{1}{2}\\mathbb{J}(\\nabla H(z) + \\nabla H(z'))", ex_sec)
        H_ex1(z) = 0.25 * z[1]^4 + 0.5 * z[2]^2
        function ex1_midpoint(z0, τ)
            z = copy(z0)
            for _ in 1:50
                zm = 0.5 * (z0 + z)
                r = z - z0 - τ * (J2 * ForwardDiff.gradient(H_ex1, zm))
                norm(r) < 1e-14 && return z
                z -= (I - 0.5 * τ * (J2 * ForwardDiff.hessian(H_ex1, zm))) \ r
            end
            z
        end
        function ex1_trapezoidal(z0, τ)
            z = copy(z0)
            g0 = ForwardDiff.gradient(H_ex1, z0)
            for _ in 1:50
                r = z - z0 - 0.5 * τ * (J2 * (g0 + ForwardDiff.gradient(H_ex1, z)))
                norm(r) < 1e-14 && return z
                z -= (I - 0.5 * τ * (J2 * ForwardDiff.hessian(H_ex1, z))) \ r
            end
            z
        end
        z0_ex1 = [0.7, -0.4]
        taus_ex1 = (0.2, 0.1, 0.05, 0.025)
        mid_defects = [let D = ForwardDiff.jacobian(z -> ex1_midpoint(z, τ), z0_ex1)
                           opnorm(D' * J2 * D - J2)
                       end
                       for τ in taus_ex1]
        trap_defects = [let D = ForwardDiff.jacobian(z -> ex1_trapezoidal(z, τ), z0_ex1)
                            opnorm(D' * J2 * D - J2)
                        end
                        for τ in taus_ex1]
        @test maximum(mid_defects) < 1e-13
        @test all(>(0), trap_defects)
        for i in 1:(length(taus_ex1) - 1)
            @test 7.5 < trap_defects[i] / trap_defects[i + 1] < 8.5
        end
    end

    @testset "docs/src/projection/charge.md: I-projection, cyclic-banded vs dense cost, worked example" begin
        txt = texts["charge.md"]
        cites = extract_cite_keys(txt)
        @test "Csiszar:1975" in cites
        @test occursin(r"I-projection|Kullback[–-]Leibler"i, txt)
        @test occursin(r"D_\{\\mathrm\{KL\}\}\(w\s*\\parallel\s*w\^\*\)", txt)
        @test occursin(r"w'_a\(\\lambda\)\s*=\s*w\^\*_a\s*\\exp", txt)
        @test occursin(
            r"\\Phi\(\\lambda\)\s*=\s*\\sum_\{a=1\}\^\{N\}\s*w\^\*_a\s*\\exp\\big\(\(A\^\\top\s*\\lambda\)_a\\big\)\s*-\s*\\frac\{1\}\{q\}\s*\\lambda\^\\top\s*\\rho",
            txt)
        @test occursin(r"cyclic[- ]banded"i, txt)
        @test occursin(r"O\(n\^2\s*N\s*\+\s*n\^3\)", txt)
        @test occursin(r"dense"i, txt)

        # Worked example: 3-marker, 2-node closed-form exponential tilting vs additive correction
        wex_sec = extract_section(txt, r"(?m)^###\s+Worked example:.*$"i; level = 3)
        @test !isempty(wex_sec)
        @test occursin("```@example charge", wex_sec)
        A_ch = [1.0 0.5 0.0; 0.0 0.5 1.0]
        wstar_ch = [0.02, 0.48, 0.50]
        ρ_ch = [0.10, 0.90]
        w_add = wstar_ch .+ A_ch' * ((A_ch * A_ch') \ (ρ_ch .- A_ch * wstar_ch))
        @test w_add[1] ≈ -0.14 rtol = 8 * eps(Float64)
        t_root = (-1.92 + sqrt(1.92^2 + 4 * 0.18 * 0.50)) / (2 * 0.18)
        w_raw = [wstar_ch[1] * t_root^2, wstar_ch[2] * t_root, wstar_ch[3]]
        w_tilt = w_raw ./ sum(w_raw)
        @test all(>(0), w_tilt)
        @test A_ch * w_tilt ≈ ρ_ch rtol = 8 * eps(Float64)
        kl(w, ws) = sum(k -> w[k] * log(w[k] / ws[k]) - w[k] + ws[k], eachindex(w))
        kl_opt = kl(w_tilt, wstar_ch)
        kl_pert = kl(w_tilt .+ 0.005 .* [1.0, -2.0, 1.0], wstar_ch)
        @test kl_pert > kl_opt
        for printed in (
            "-0.14",
            @sprintf("%.4f", t_root),
            @sprintf("%.4f", w_tilt[1]),
            @sprintf("%.4f", w_tilt[2]),
            @sprintf("%.4f", w_tilt[3]),
            @sprintf("%.4f", kl_opt)
        )
            @test occursin(printed, wex_sec)
        end

        # Exercise 2: periodic cubic B-spline weights at cell centres vs grid knots
        ex_sec = extract_section(txt, r"(?m)^##\s+Exercises\s*$")
        @test !isempty(ex_sec)
        @test !occursin("(1/6, 4/6, 1/6)", txt)
        @test occursin("(1/48, 23/48, 23/48, 1/48)", ex_sec)
        B_ex2 = UniformBasis(0.0, 2π / 16, 16, true)
        λ_alt = [(-1.0)^i for i in 1:16]
        A_centres = spline_charge_matrix(B_ex2, [(i - 0.5) * B_ex2.h for i in 1:16])
        A_knots = spline_charge_matrix(B_ex2, [(i - 1.0) * B_ex2.h for i in 1:16])
        @test sort(filter(>(1e-12), A_centres[:, 1])) ≈
              [1 / 48, 1 / 48, 23 / 48, 23 / 48] rtol = 8 * eps(Float64)
        @test maximum(abs, A_centres' * λ_alt) ≤ 8 * eps(Float64)
        @test sort(filter(>(1e-12), A_knots[:, 1])) ≈ [1 / 6, 1 / 6, 4 / 6] rtol = 8 *
                                                                                   eps(Float64)
        @test maximum(abs, A_knots' * λ_alt) ≈ 1 / 3 rtol = 8 * eps(Float64)
    end

    @testset "docs/src/projection/lowrank.md: default rmin = 1, BUG first-order theory, tangent-space ODEs" begin
        txt = texts["lowrank.md"]
        cites = extract_cite_keys(txt)
        for key in ("KochLubich:2007", "EinkemmerLubich:2018", "CerutiKuschLubich:2022")
            @test key in cites
        end
        @test occursin("rmin = 1", txt)
        @test occursin("rmin = 4", txt)
        @test occursin(r"first[- ]order"i, txt)
        @test !occursin("of second order here", txt)
        @test !occursin("full rank, second order", txt)
        @test occursin(r"tangent\s+space"i, txt)
        @test occursin(r"P_X|P_V", txt)
        @test occursin(r"tol\s*=\s*1e-13|10\^\{-13\}", txt)
        @test occursin("2.3 \\cdot 10^{-8}", txt)
        @test occursin("3.8 \\cdot 10^{-9}", txt)
    end

    @testset "docs/src/projection/holes.md: mirror-symmetric saddle derivation" begin
        txt = texts["holes.md"]
        @test occursin(r"mirror[- ]symmetric\s+saddle"i, txt)
        @test occursin(r"\\nabla_\\theta\s*J\s*=\s*0", txt)
        @test occursin(r"\\nabla_\{\\theta_\{\\mathrm\{anti\}\}\}\s*J", txt)
        @test occursin(r"negative\s+curvature|indefinite|eigenvalue"i, txt)
        @test occursin(r"reflection|parity|odd[- ]mode"i, txt)
        @test !occursin("even kick potentials", txt)
        @test !occursin("odd drift potentials", txt)
        @test occursin("odd kick potentials", txt)
        @test occursin(r"\\kappa_s\(-\\xi,\s*w\)\s*=\s*-\\kappa_s\(\\xi,\s*w\)", txt)
        @test occursin(r"\\partial_v\s*\\eta_s\s*\\equiv\s*0", txt)
        @test occursin("even kick modes", txt)

        # Verify S(x, v) = (2π - x, v) equivariance parity numerically on kick_drift_map
        prob_s = hole_filling_problem(; nL = 12, hole_x = π)
        par_s = KickDriftParametrisation(
            prob_s.w0; nξ = 8, nv = 8, nw = 4, stages = 1,
            variant = :weight_dependent, L = prob_s.L, V = prob_s.V)
        nξ_s, nv_s, nw_s = length(par_s.Bξ), length(par_s.Bv), length(par_s.Bl)
        nθ_s = remap_parameter_count(par_s)
        ξ_nodes = [(i - 1) * (2π / nξ_s) for i in 1:nξ_s]
        Mξ = zeros(nξ_s, nξ_s)
        for i in 1:nξ_s
            ParticleRemapping.eachnonzero(par_s.Bξ, ξ_nodes[i]) do j, Bval, _
                Mξ[i, j] = Bval
            end
        end
        θ_odd = zeros(nθ_s)
        θ_even = zeros(nθ_s)
        c_odd = Mξ \ sin.(ξ_nodes)
        c_even = Mξ \ cos.(ξ_nodes)
        for l in 1:nw_s
            θ_odd[((l - 1) * nξ_s + 1):(l * nξ_s)] .= c_odd
            θ_even[((l - 1) * nξ_s + 1):(l * nξ_s)] .= c_even
        end
        _, P_o1 = kick_drift_map(
            par_s, θ_odd, prob_s.x0, prob_s.p0, prob_s.w0; m = prob_s.m)
        _, P_o2 = kick_drift_map(
            par_s, θ_odd, 2π .- prob_s.x0, prob_s.p0, prob_s.w0; m = prob_s.m)
        _, P_e1 = kick_drift_map(
            par_s, θ_even, prob_s.x0, prob_s.p0, prob_s.w0; m = prob_s.m)
        _, P_e2 = kick_drift_map(
            par_s, θ_even, 2π .- prob_s.x0, prob_s.p0, prob_s.w0; m = prob_s.m)
        @test maximum(abs.(P_o2 .- P_o1) ./ (prob_s.m .* prob_s.w0)) < 1e-12
        @test maximum(abs.(P_e2 .- P_e1) ./ (prob_s.m .* prob_s.w0)) > 1.0

        v_nodes = collect(range(-prob_s.V, prob_s.V; length = nv_s))
        Mv = zeros(nv_s, nv_s)
        for i in 1:nv_s
            ParticleRemapping.eachnonzero(par_s.Bv, v_nodes[i]) do j, Bval, _
                Mv[i, j] = Bval
            end
        end
        θ_dr = zeros(nθ_s)
        d_odd = Mv \ (v_nodes .^ 3 ./ 20)
        for l in 1:nw_s
            θ_dr[(nξ_s * nw_s + (l - 1) * nv_s + 1):(nξ_s * nw_s + l * nv_s)] .= d_odd
        end
        X_d1, _ = kick_drift_map(
            par_s, θ_dr, prob_s.x0, prob_s.p0, prob_s.w0; m = prob_s.m)
        X_d2, _ = kick_drift_map(
            par_s, θ_dr, 2π .- prob_s.x0, prob_s.p0, prob_s.w0; m = prob_s.m)
        @test maximum(abs.(X_d2 .- (2π .- X_d1))) > 1.0
    end

    @testset "docs/src/projection/experiments.md: no spline copy-paste artifact or bare K-codes" begin
        txt = texts["experiments.md"]
        @test !occursin("spline-projection redistribution at 16 and 144 markers", txt)
        @test occursin("no animation", txt)
        @test occursin("the run of 2026-12-04, Julia 1.13.4, ParticleRemapping 0.1.0",
            replace(txt, r"\s+" => " "))
    end

    @testset "docs/src/projection/limitations.md: charge throw vs flag, hole-fill range, target_exponent, links" begin
        txt = texts["limitations.md"]
        # Distinguish throw vs charge_converged = false
        @test occursin("ChargeConservingReweighting", txt)
        @test occursin("ErrorException", txt)
        @test occursin("charge_converged = false", txt)
        # Hole-fill retention range 0.70 to 0.82
        @test occursin("0.70", txt)
        @test occursin("0.82", txt)
        @test !occursin("from between ``0.93`` and ``0.94`` to ``0.70``", txt)
        # target_exponent is implemented, not an open question
        open_sec = extract_section(
            txt, r"(?m)^##\s+\[Open questions\]\(@id projection-open-questions\)\s*$")
        @test !isempty(open_sec)
        @test !occursin("An equidistribution is one choice. A target marker density", open_sec)
        @test !occursin("target_exponent", open_sec)
        # Links to verification and known issues appendix without bare K-codes
        ki_sec = extract_section(
            txt, r"(?m)^##\s+\[Known issues\]\(@id projection-known-issues\)\s*$")
        @test !isempty(ki_sec)
        @test occursin("@ref projection-verification", ki_sec)
        @test occursin("@ref verification-known-issues", ki_sec)
    end

    @testset "docs/src/verification/projection.md: both hole positions and consolidated audit ledger" begin
        @test !occursin("at ``x_h = \\pi`` only", verif_txt)
        @test !occursin("at `x_h = \\pi` only", verif_txt)
        recon_sec = extract_section(
            verif_txt, r"(?m)^##\s+Reconciliation with the source note\s*$")
        @test !isempty(recon_sec)
        @test !occursin(r"\\pi`*\s*only\b", recon_sec)
        @test occursin("x_h = \\pi", recon_sec)
        @test occursin("x_h = \\pi/2", recon_sec)
        @test occursin("@ref verification-known-issues", verif_txt)
        @test !occursin("KNOWN_ISSUES.md", verif_txt)
        for (kid, gh) in (
            ("K10", "#75"), ("K11", "#76"), ("K12", "#77"), ("K16", "#78"),
            ("K17", "#65"), ("K18", "#79"), ("K19", "#80"), ("K21", "#81"),
            ("K39", "#82"), ("K40", "#83"), ("K53", "#84"), ("K58", "#85"),
            ("K60", "#86")
        )
            @test occursin(Regex("\\b$kid\\b"), verif_txt)
            @test occursin(gh, verif_txt)
        end
        @test occursin(r"10\^\{-13\}", verif_txt)
        @test occursin(r"rounding\s+boundary"i, verif_txt)
    end

    @testset "Exercises across the Projection chapter" begin
        ex_count = 0
        for file in PROJ_TUTORIAL_FILES
            ex_sec = extract_section(
                texts[file], r"(?m)^##\s+(?:\[)?Exercises(?:\]\(@id [^)]+\))?\s*$")
            isempty(ex_sec) && continue
            ex_count += length(collect(eachmatch(r"(?m)^\d+\.\s+", ex_sec)))
        end
        @test ex_count >= 3
    end

    @testset "Cross-page invariants: zero K-codes, zero paths, zero ranking, tables, links, citations" begin
        anchors = all_doc_anchors(PROJ_DOCS)

        for file in PROJ_TUTORIAL_FILES
            txt = texts[file]
            # Zero bare K-codes in all 10 tutorial pages
            @test !occursin(r"\bK\d+\b", txt)
            # Zero local filesystem paths
            @test !occursin("~/", txt)
            @test !occursin("/Users/", txt)
            # Zero ranking language
            @test !occursin(r"\b(best|winner|outperform\w*|superior)\b"i, txt)
            # Zero raw test/*.jl paths in pedagogical pages
            @test !occursin(r"\btest/[A-Za-z0-9_/]+\.jl\b", txt)
        end
        @test !occursin("~/", verif_txt)
        @test !occursin("/Users/", verif_txt)

        all_pages = [(joinpath(PROJ_DIR, f), texts[f]) for f in PROJ_TUTORIAL_FILES]
        push!(all_pages, (VERIF_PROJ_MD, verif_txt))

        for (page_path, txt) in all_pages
            # Every Markdown.Table parses with intact column count and zero unparsed `` fragments
            doc = Markdown.parse(txt)
            for tbl in filter(x -> x isa Markdown.Table, doc.content)
                ncols = length(tbl.rows[1])
                for row in tbl.rows
                    @test length(row) == ncols
                    for cell in row
                        @test !has_unparsed_double_backticks(cell)
                        @test !occursin("``", sprint(Markdown.plaininline, cell))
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
                @test m.captures[1] in anchors
            end
            # Every backticked symbol (@ref) resolves to a documented ParticleRemapping binding
            for m in eachmatch(r"\[`([^`]+)`\]\(@ref(?:\s+([^)]+))?\)", cleaned)
                spec = m.captures[2] !== nothing ? strip(m.captures[2]) :
                       strip(m.captures[1])
                ok_def, ok_doc = binding_documented(spec)
                @test ok_def
                @test ok_doc
            end
            # Every relative Markdown link resolves to an existing file
            cleaned_inline = strip_code(txt)
            for m in eachmatch(r"\[[^\]]+\]\(([^)\s]+)\)", cleaned_inline)
                target = m.captures[1]
                (startswith(target, "@") || startswith(target, "#") ||
                 startswith(target, "http://") || startswith(target, "https://") ||
                 startswith(target, "mailto:")) && continue
                file_part = first(split(target, '#'))
                endswith(file_part, ".md") || continue
                @test isfile(normpath(joinpath(dirname(page_path), file_part)))
            end
            # Every @cite key resolves in refs.bib
            for key in extract_cite_keys(txt)
                @test key in bib_keys
            end
        end
    end
end
