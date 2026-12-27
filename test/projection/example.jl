# The two examples of the projection overview page (`docs/src/projection/index.md`): the 144
# markers of the long run in the two-wave field (`wave_example()`), remapped by the kick–drift map
# on 16 × 17 hats with `target_exponent = 0.25`, the method of the algorithm steps, and the 24 × 24
# clustered markers (`clustered_example()`), remapped by the 16/20/8 kick–drift map on 12 × 13
# hats. Checks every number the overview quotes with its digits, a number quoted as a range within
# that range widened on each side by its width, verifies that each quoted string appears on
# `docs/src/projection/index.md`, checks conservation of total weight and total momentum, verifies
# that the lumped projection on 12 × 13 hats refuses the clustered markers with a `DomainError`,
# and checks that the construction, algorithm and non-separable pages, the home page and the README
# run `wave_example()` on 16 × 17 hats.

using ParticleRemapping
using Test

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

# The LaTeX inline-math token for a quoted number or range on `docs/src/projection/index.md`.
function doc_math(s::AbstractString)
    m = match(r"^(-?\d+(?:\.\d+)?)e(-?\d+)$", s)
    m === nothing ? "``$s``" : "``$(m.captures[1]) \\cdot 10^{$(m.captures[2])}``"
end

function doc_token(quoted::AbstractString)
    occursin('–', quoted) ? join(doc_math.(split(quoted, '–')), '–') : doc_math(quoted)
end

function median_value(v::AbstractVector)
    s = sort(v)
    n = length(s)
    isodd(n) ? s[cld(n, 2)] : 0.5 * (s[n ÷ 2] + s[n ÷ 2 + 1])
end

# The section of `page` from the heading carrying `anchor` to the next `## ` heading, with LF or
# CRLF line ends.
function page_section(page::AbstractString, anchor::AbstractString)
    lines = split(page, r"\r?\n")
    i = findfirst(l -> occursin("(@id $anchor)", l), lines)
    i === nothing && error("anchor $anchor not found")
    j = findnext(l -> startswith(l, "## "), lines, i + 1)
    join(lines[i:(j === nothing ? end : j - 1)], '\n')
end

const QUOTED_MAIN = (
    code = "MAXITERS",
    iterations = "20",
    K0 = "0.577",
    objective_ratio = "0.0596",
    dK = "0.0742",
    outside = "0",
    max_v = "2.37"
)

const QUOTED_CLUSTERED = (
    outside = "201–224",
    max_v = "120–180",
    weight_share = "0.090–0.11",
    min_target_w = "2.9e-6",
    median_target_w = "1.2e-4–1.4e-4",
    mean_w = "1.7e-3"
)

@testset "Overview examples" begin
    @testset "range agreement" begin
        @test agrees(206, "210–224")
        @test agrees(196, "210–224")
        @test !agrees(195, "210–224")
        @test agrees(238, "210–224")
        @test !agrees(239, "210–224")
        @test agrees(1.91, "2.0–2.0")
        @test !agrees(1.89, "2.0–2.0")
        @test agrees(2.09, "2.0–2.0")
        @test !agrees(2.11, "2.0–2.0")
    end

    ex = wave_example()
    cl = clustered_example()

    @testset "sizes and boxes" begin
        @test ex.N == 144
        @test cl.N == 576
        @test ex.V == 3.0
        @test cl.V == 3.5
    end

    @testset "main example: the wave example" begin
        method = KickDriftRemap(; L = ex.L, V = ex.V, projection = HatProjection(16, 17),
            maxit = 20, density = (xs, vs) -> ex.density.(xs, vs), target_exponent = 0.25)
        r = remap(method, ex.markers)
        i = r.info
        K0 = kinetic_energy(ex.markers)
        dK = kinetic_energy(r.markers) - K0
        out = abs.(r.markers.v) .> ex.V

        @test string(i.status.code) == QUOTED_MAIN.code
        @test !i.status.stationary
        @test i.iterations == parse(Int, QUOTED_MAIN.iterations)
        @test agrees(K0, QUOTED_MAIN.K0)
        @test agrees(i.objective_ratio, QUOTED_MAIN.objective_ratio)
        @test agrees(dK, QUOTED_MAIN.dK)
        @test count(out) == parse(Int, QUOTED_MAIN.outside)
        @test agrees(maximum(abs, r.markers.v), QUOTED_MAIN.max_v)
        @test i.weight_change <= 1e-13
        @test i.momentum_change <= 1e-13
        @test abs(total_weight(r.markers) - total_weight(ex.markers)) /
              total_weight(ex.markers) <= 1e-13
        @test abs(total_momentum(r.markers) - total_momentum(ex.markers)) /
              sum(abs, momentum(ex.markers)) <= 1e-13
        rep = conservation_report(ex.markers, r.markers; grid = PeriodicGrid(2π, 12))
        @test rep.kinetic_energy ≈ dK rtol = 8eps()
    end

    @testset "second example: clustered markers" begin
        method = KickDriftRemap(; L = cl.L, V = cl.V, projection = HatProjection(12, 13),
            nξ = 16, nv = 20, nw = 8, maxit = 20,
            density = (xs, vs) -> cl.density.(xs, vs))
        r = remap(method, cl.markers)
        out = abs.(r.markers.v) .> cl.V
        w_out = r.markers.w[out]

        @test string(r.info.status.code) == "MAXITERS"
        @test r.info.iterations == 20
        @test agrees(count(out), QUOTED_CLUSTERED.outside)
        @test agrees(maximum(abs, r.markers.v), QUOTED_CLUSTERED.max_v)
        @test agrees(sum(w_out) / sum(r.markers.w), QUOTED_CLUSTERED.weight_share)
        @test agrees(minimum(w_out), QUOTED_CLUSTERED.min_target_w)
        @test agrees(median_value(w_out), QUOTED_CLUSTERED.median_target_w)
        @test agrees(sum(cl.markers.w) / cl.N, QUOTED_CLUSTERED.mean_w)

        # The lumped projection on 12 × 13 hats vanishes at a target of the clustered markers.
        @test_throws r"^DomainError(?s:.)*the target weights must be positive" remap(
            KickDriftRemap(; L = cl.L, V = cl.V, projection = HatProjection(12, 13),
                nξ = 16, nv = 20, nw = 8, maxit = 2),
            cl.markers)
    end

    @testset "overview page quotes every number" begin
        page = read(
            joinpath(@__DIR__, "..", "..", "docs", "src", "projection", "index.md"),
            String)
        # the page with LF line ends, and its copy with CRLF line ends, as a Windows checkout
        # has it
        lf = replace(page, "\r\n" => "\n")
        for text in (lf, replace(lf, "\n" => "\r\n"))
            main_sec = page_section(text, "projection-example")
            # the cut leaves no carriage return at a line end
            @test !occursin('\r', main_sec)
            @test occursin("`$(QUOTED_MAIN.code)`", main_sec)
            @test occursin("scripts/projection/example.jl", main_sec)
            @test occursin("wave_example", main_sec)
            for q in (QUOTED_MAIN.iterations, QUOTED_MAIN.K0, QUOTED_MAIN.objective_ratio,
                QUOTED_MAIN.dK, QUOTED_MAIN.outside, QUOTED_MAIN.max_v)
                @test occursin(doc_token(q), main_sec)
            end
            @test occursin("``c f / g^*_h``", main_sec)
            for s in ("lattice_example", "``0.220``", "``4.5``", "``c f``")
                @test !occursin(s, main_sec)
            end
            # the overview's own method call and stage window
            overview_call = match(
                r"method = KickDriftRemap\((?s:.)*?\)\nresult = remap\(method, ex\.markers\)",
                main_sec)
            call = overview_call === nothing ? "" : overview_call.match
            @test occursin("HatProjection(16, 17)", call)
            @test !occursin("HatProjection(12, 13)", call)
            @test occursin("target_exponent = 0.25", call)
            stages_call = match(r"plot_stages\((?s:.)*?target_panels[^\n]*\)", main_sec)
            stages = stages_call === nothing ? "" : stages_call.match
            @test occursin("window = (0, 2π, -ex.V, ex.V)", stages)
            # the section ends before the next heading
            @test !occursin("A second example", main_sec)

            cl_sec = page_section(text, "projection-clustered-example")
            @test !occursin('\r', cl_sec)
            @test occursin("scripts/projection/example.jl", cl_sec)
            for q in values(QUOTED_CLUSTERED)
                @test occursin(doc_token(q), cl_sec)
            end
            @test !occursin("with the same kick–drift method",
                replace(cl_sec, r"\s+" => " "))
            @test !occursin("The pages of this chapter", cl_sec)
        end
    end

    @testset "the other pages run the wave example" begin
        root = joinpath(@__DIR__, "..", "..")
        pages = [joinpath(root, "docs", "src", "projection", "construction.md"),
            joinpath(root, "docs", "src", "projection", "algorithm.md"),
            joinpath(root, "docs", "src", "projection", "nonseparable.md"),
            joinpath(root, "docs", "src", "index.md"),
            joinpath(root, "README.md")]
        for path in pages
            lf = replace(read(path, String), "\r\n" => "\n")
            for text in (lf, replace(lf, "\n" => "\r\n"))
                lines = split(text, r"\r?\n")
                has(s) = any(l -> occursin(s, l), lines)
                @test has("wave_example()")
                @test has("HatProjection(16, 17)")
                @test !has("lattice_example()")
                @test !has("HatProjection(12, 13)")
                if basename(path) == "algorithm.md"
                    @test has("target_exponent = 0.25")
                    @test has("DomainError")
                    # the lumped remap itself, with no density, takes the exponent
                    lumped = match(
                        r"result = remap\(KickDriftRemap\((?s:.)*?\), ex\.markers\)",
                        text)
                    call = lumped === nothing ? "" : lumped.match
                    @test occursin("target_exponent = 0.25", call)
                    @test occursin("HatProjection(16, 17)", call)
                    @test !occursin("density", call)
                elseif basename(path) in ("nonseparable.md", "index.md", "README.md")
                    @test has("target_exponent = 0.25")
                    ns = match(
                        r"method = NonSeparableRemap\((?s:.)*?\)\r?\nr = remap\(method, (?:ex|prob)\.markers\)",
                        text)
                    call = ns === nothing ? "" : ns.match
                    @test occursin("HatProjection(16, 17)", call)
                    @test occursin("target_exponent = 0.25", call)
                end
            end
        end
    end
end
