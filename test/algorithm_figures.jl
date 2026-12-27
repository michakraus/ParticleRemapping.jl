using JSON
using ParticleRemapping
using Test

count_of(s, pattern) = length(collect(eachmatch(pattern, s)))

# the number of markers, of panels and of animated player steps of each example
const EXAMPLES = Dict(
    :projection => (144, 7, 7),
    :spline => (16, 5, 4),
    :gauge => (8, 5, 5),
    :transport => (48, 4, 4),
    :sliced => (40, 6, 6))

@testset "algorithm_svg($key)" for (key, (N, panels, nsteps)) in EXAMPLES
    s = @inferred algorithm_svg(key)
    @test s.key == key
    p = s.panels.svg
    @test count_of(p, r"<clipPath") == panels
    # every panel draws every marker, plus the open circles of the targets
    @test count_of(p, r"fill-opacity=\"0.85\"/>") == N * panels
    @test !occursin("NaN", p)

    @test sizeof(s.player) <= 150_000
    d = JSON.parse(s.player)
    @test d["version"] == 1
    @test d["id"] == string(key)
    @test d["markers"] == N
    @test length(d["window"]) == 4 && all(isfinite, d["window"])
    steps = d["steps"]
    @test length(steps) == nsteps
    for st in steps
        @test !isempty(st["caption"])
        @test length(st["x"]) == N && all(isfinite, st["x"])
        @test length(st["v"]) == N && all(isfinite, st["v"])
        @test length(st["r"]) == N && all(isfinite, st["r"])
        @test length(st["c"]) == N && all(c -> occursin(r"^#[0-9a-f]{6}\z", c), st["c"])
        tg = st["targets"]
        if tg !== nothing
            @test length(tg["x"]) == N && all(isfinite, tg["x"])
            @test length(tg["v"]) == N && all(isfinite, tg["v"])
        end
    end
    if key === :spline
        @test [st["caption"] for st in steps] == [
            "1. density on a spline basis",
            "2. relaxed targets",
            "4. symplectic step, old weights",
            "5. gauge step: KKT weights"]
        @test steps[1]["targets"] === nothing
        @test steps[2]["targets"] !== nothing
        @test length(steps[2]["targets"]["x"]) == 16
        @test length(steps[2]["targets"]["v"]) == 16
    end
end

@test_throws r"^ArgumentError: unknown construction :other" algorithm_svg(:other)

@testset "write_algorithm_player" begin
    s = algorithm_svg(:spline)
    mktempdir() do dir
        path = write_algorithm_player(dir, s)
        @test path == joinpath(dir, "algorithm-spline.json")
        raw = read(path, String)
        @test raw == s.player
        @test JSON.parse(raw)["id"] == "spline"
        @test_throws SystemError write_algorithm_player(joinpath(dir, "missing"), s)
    end
end

@testset "pages" begin
    root = pkgdir(ParticleRemapping)
    pages = [
        "projection" => (:projection,),
        "redistribution" => (:spline,),
        "remapping" => (:gauge, :transport),
        "sliced" => (:sliced,)]
    mktempdir() do dir
        for (chapter, keys) in pages
            path = joinpath(root, "docs", "src", chapter, "index.md")
            text = read(path, String)
            @test count("<script setup>", text) == 1
            @test count("write_algorithm_player(\".\", ", text) == length(keys)
            for key in keys
                fname = basename(write_algorithm_player(dir, (; key, player = "{}")))
                @test count("import $key from './$fname'", text) == 1
                @test count("<AlgorithmPlayer :player=\"$key\" />", text) == 1
                @test count("algorithm_svg(:$key)", text) == 1
            end
        end
    end
    # the section of the SVG steps on the projection overview, on the page as checked out and
    # on a copy with CRLF line ends
    text = read(joinpath(root, "docs", "src", "projection", "index.md"), String)
    for t in (text, replace(text, r"\r?\n" => "\r\n"))
        lines = split(t, r"\r?\n")
        i = findfirst(==("## The algorithm step by step"), lines)
        @test i !== nothing
        j = findnext(l -> occursin(r"^#{1,6} ", l), lines, i + 1)
        @test j !== nothing
        section = join(lines[i:(j - 1)], "\n")
        @test occursin("wave_example", section)
        @test count("16 \\times 17", section) == 1
        @test count("target_exponent = 0.25", section) == 1
        @test !occursin("lattice_example", section)
        @test !occursin("8 \\times 9", section)
    end
end

# the steps of the projection, which the three testsets below read
const STEPS = ParticleRemapping._projection_steps()

# the window holds every stage, and is the box |v| ≤ 3 of the example where the stages stay
# inside it
@testset "the window of the projection's steps" begin
    s = STEPS
    @test s.window[1] == 0
    @test s.window[2] ≈ 2π
    @test s.window[3] == -s.window[4]
    @test s.window[4] >= 3
    @test all(abs(v) < s.window[4] for st in s.stages for v in st.markers.v)
    @test all(0 <= x <= 2π for st in s.stages for x in st.markers.x)
    vmax = maximum(abs(v) for st in s.stages for v in st.markers.v)
    @test s.window[4] ≈ max(3, 1.1 * vmax)
end

# the hat grid of the 16 × 17 hats on the box in panel 1, an arrow from each marker to its
# target in panel 2, nothing in the panels of the fitted map and of the gauge step
@testset "the overlays of the projection's steps" begin
    s = STEPS
    lines = s.overlays[1]
    @test length(lines) == 17 + 17
    @test all(o -> o.kind === :line && o.dash === true, lines)
    inx = filter(o -> o.x1 == o.x2, lines)
    inv = filter(o -> o.v1 == o.v2, lines)
    @test length(inx) == 17 && length(inv) == 17
    @test all(o -> o.v1 == -3 && o.v2 == 3, inx)
    @test [o.x1 for o in inx] ≈ range(0, 2π; length = 17)
    @test all(o -> o.x1 == 0 && o.x2 ≈ 2π, inv)
    @test [o.v1 for o in inv] ≈ range(-3, 3; length = 17)
    arrows = s.overlays[2]
    @test length(arrows) == 144
    @test all(o -> o.kind === :arrow, arrows)
    # from each marker to its target, the shorter way round in x
    mk, (tx, tv) = s.stages[1].markers, s.targets[2]
    @test [o.x1 for o in arrows] == mk.x
    @test [o.v1 for o in arrows] == mk.v
    @test [o.v2 for o in arrows] == tv
    @test all(abs(o.x2 - o.x1) <= π for o in arrows)
    @test maximum(abs, periodic_wrap.([o.x2 for o in arrows] .- tx, π)) <=
          8eps(Float64) * 2π
    @test all(isempty, s.overlays[3:7])
end

# the steps show the remap of `case_method(:projection, ·)` on the basic case W(144, 5), on the
# markers shifted by π into [0, 2π), with the return code and the iterations of the committed
# cost row; a fit that ends on its iteration budget stops at a point that moves under rounding,
# between Julia versions and platforms, so only its class is compared, as in
# `test/standard/results.jl`
@testset "the method of the projection's steps" begin
    s = STEPS
    case = wave_case()
    r = remap(case_method(:projection, case), case.markers)
    ex = wave_example()
    s1, s7 = s.stages[1].markers, s.stages[7].markers
    @test s1.x == ex.markers.x
    @test s1.v == ex.markers.v
    @test s1.w == ex.markers.w
    # a shift by π and its inverse at L = 2π: a few ulps of 2π after a periodic wrap
    dx = periodic_wrap.(periodic_wrap.(s7.x .- π, π) .- r.markers.x, π)
    @test maximum(abs, dx) <= 8eps(Float64) * 2π
    @test isapprox(s7.v, r.markers.v; rtol = 1e-10)
    @test isapprox(s7.w, r.markers.w; rtol = 1e-10)
    @test string(r.info.status.code) == "MAXITERS"
    @test r.info.iterations == 20
    @test maximum(abs, s7.v) <= 3
end
