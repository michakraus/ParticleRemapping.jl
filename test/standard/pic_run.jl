using LinearAlgebra: norm
using ParticleRemapping
using Random
using Test

# The type of the global logger before VlasovMethods loads, which the load must not change.
const LOGGER_BEFORE = typeof(Base.CoreLogging.global_logger())

using VlasovMethods
using ReducedComplexityModeling: Parameter, ParameterSpace

# The message that `f()` throws as an exception of type `T`, as `showerror` prints it.
function shown(T, f)
    try
        f()
    catch e
        e isa T && return sprint(showerror, e)
        rethrow()
    end
    "no exception"
end

const TWO_STREAM_RATE = 0.2592499317  # VlasovMethods' test/helpers/lowrank_bug_rates.jl
const LP2 = 2π / 0.3

# Remap methods of the test: each returns markers of its own and records what it sees.

# `method`, which keeps a copy of the markers it returns on its first call.
struct CopyFirst{M <: AbstractRemap} <: AbstractRemap
    method::M
    seen::Base.RefValue{Any}
end
function ParticleRemapping.remap(c::CopyFirst, mk::Markers)
    r = remap(c.method, mk)
    a = r.markers
    c.seen[] === nothing && (c.seen[] = Markers(copy(a.x), copy(a.v), copy(a.w); m = a.m))
    r
end

# The identity, which keeps the positions it receives; with `kick`, marker 1 leaves with v = 7.
struct Recorder <: AbstractRemap
    kick::Bool
    xs::Vector{Vector{Float64}}
end
Recorder(kick) = Recorder(kick, Vector{Float64}[])
function ParticleRemapping.remap(r::Recorder, mk::Markers)
    push!(r.xs, copy(mk.x))
    v = copy(mk.v)
    r.kick && (v[1] = 7.0)
    RemapResult(Markers(copy(mk.x), v, copy(mk.w); m = mk.m), (;))
end

# A remap that throws an exception outside the failures of a run.
struct Boom <: AbstractRemap end
ParticleRemapping.remap(::Boom, mk::Markers) = error("boom")

# The identity with the velocity of marker 1 set to NaN.
struct NaNVelocity <: AbstractRemap end
function ParticleRemapping.remap(::NaNVelocity, mk::Markers)
    v = copy(mk.v)
    v[1] = NaN
    RemapResult(Markers(copy(mk.x), v, copy(mk.w); m = mk.m), (;))
end

# The identity with every weight times 1e200, whose field energy overflows.
struct HugeWeights <: AbstractRemap end
function ParticleRemapping.remap(::HugeWeights, mk::Markers)
    RemapResult(Markers(copy(mk.x), copy(mk.v), mk.w .* 1e200; m = mk.m), (;))
end

# The identity with the position (`:x`) or the weight (`:w`) of marker 1 set to `value`.
struct OneNonFinite <: AbstractRemap
    component::Symbol
    value::Float64
end
function ParticleRemapping.remap(r::OneNonFinite, mk::Markers)
    x, w = copy(mk.x), copy(mk.w)
    r.component === :x ? (x[1] = r.value) : (w[1] = r.value)
    RemapResult(Markers(x, copy(mk.v), w; m = mk.m), (;))
end

# The markers without the last one, so that N falls by one at each remap.
struct DropLast <: AbstractRemap end
function ParticleRemapping.remap(::DropLast, mk::Markers)
    RemapResult(Markers(mk.x[1:(end - 1)], mk.v[1:(end - 1)], mk.w[1:(end - 1)]; m = mk.m),
        (;))
end

# A remap that overwrites the velocities and the weights it received, and then fails.
struct Scribble <: AbstractRemap end
function ParticleRemapping.remap(::Scribble, mk::Markers)
    fill!(mk.v, NaN)
    fill!(mk.w, NaN)
    throw(ArgumentError("scribbled"))
end

# The same stored markers at every call, as a method that returns a buffer of its own would.
struct Stored{M <: Markers} <: AbstractRemap
    markers::M
end
ParticleRemapping.remap(s::Stored, ::Markers) = RemapResult(s.markers, (;))

# Every weight divided by 1e200, which brings markers of huge weights back to the scale of P1.
struct Shrink <: AbstractRemap end
function ParticleRemapping.remap(::Shrink, mk::Markers)
    RemapResult(Markers(copy(mk.x), copy(mk.v), mk.w ./ 1e200; m = mk.m), (;))
end

# The exact identity remap, returning copies of the input markers.
struct IdentityRemap <: AbstractRemap end
function ParticleRemapping.remap(::IdentityRemap, mk::Markers)
    RemapResult(Markers(copy(mk.x), copy(mk.v), copy(mk.w); m = mk.m), (;))
end

@testset "the extension loads with VlasovMethods" begin
    @test Base.get_extension(ParticleRemapping, :ParticleRemappingVlasovMethodsExt) isa
          Module
    @test !isempty(methods(bump_on_tail_case))
    @test !isempty(methods(run_pic))
    @test typeof(Base.CoreLogging.global_logger()) == LOGGER_BEFORE
end

@testset "P2: the scripts' draw, on the case's box" begin
    case = bump_on_tail_case()
    p = initialize!(
        ParticleDistribution(1, 1, 10_000), BumpOnTail(; κ = 0.3, seed = 1234)).particles
    x, v, w = vec(p.x), vec(p.v), vec(p.w)
    mk = case.markers
    @test mk.v == v
    @test mk.w == w
    @test mk.x == mod.(x, LP2) .- LP2 / 2
    @test all(==(LP2 / 10_000), mk.w)
    @test isapprox(sum(mk.w), LP2; rtol = 1e-14)
    @test isapprox(maximum(abs, mk.v), 5.7909; rtol = 1e-4)
    @test case isa StandardCase
    @test case.family === :P2
    @test case.experiment === :wave
    @test mk.m == 1
    @test case.L ≈ LP2
    @test case.V == 8.0
    @test case.parameters ==
          (;
        N = 10_000, seed = 1234, V = 8.0, ε = 0.03, κ = 0.3, α = 0.1, σ = 0.5, v₀ = 4.5,
        cells = 16, degree = 3, dt = 0.1, steps = 250, window = (5.0, 17.5), rate = nothing)
    @test case_density(case, :positive) isa Function
    @test case_outside(case, mk).count == 0
end

@testset "P2: the caller's generator, the density and the guards" begin
    Random.seed!(99)
    case = bump_on_tail_case(; N = 100)
    a = rand()
    Random.seed!(99)
    @test a == rand()
    bot = BumpOnTail(; κ = 0.3)
    for (x, v) in ((1.3, 4.2), (-9.0, 0.4), (5.0, -1.7), (10.2, 4.6), (-3.3, 6.5))
        fx = VlasovMethods.fₓ(x + LP2 / 2, bot)
        fv = ((1 - bot.α) * exp(-v^2 / 2) +
              bot.α / bot.σ * exp(-(v - bot.v₀)^2 / (2 * bot.σ^2))) / sqrt(2π)
        ref = fx * fv
        @test isapprox(case_density(case, :represented)(x, v), ref; rtol = 1e-14)
        @test isapprox(case_density(case, :positive)(x, v), ref; rtol = 1e-14)
    end
    @test shown(ArgumentError, () -> bump_on_tail_case(; N = 0)) ==
          "ArgumentError: bump_on_tail_case needs N >= 1 and a seed >= 0, got N = 0, seed = 1234"
    @test shown(ArgumentError, () -> bump_on_tail_case(; seed = -1)) ==
          "ArgumentError: bump_on_tail_case needs N >= 1 and a seed >= 0, got N = 10000, seed = -1"
    @test_throws r"^ArgumentError: bump_on_tail_case needs N <= " bump_on_tail_case(;
        N = big(2)^70)
    @test_throws r"^ArgumentError: bump_on_tail_case needs N <= " bump_on_tail_case(;
        N = Int128(typemax(Int)) + 1)
    other = bump_on_tail_case(; N = 2500, seed = 2)
    @test length(other.markers) == 2500
    @test other.V == 8.0
    @test other.parameters.N == 2500 && other.parameters.seed == 2
    @test other.markers.v != bump_on_tail_case(; N = 2500, seed = 1234).markers.v
    wide = bump_on_tail_case(; N = 100, V = 9)
    @test wide.V == 9.0
    @test wide.parameters.V === 9.0
end

const P1_PLAIN = run_pic(two_stream_case())

@testset "the run without remaps: P1 reproduces the two-stream rate" begin
    r = P1_PLAIN
    @test r.status === :success
    @test length(r.W) == 401
    @test abs(r.rate / TWO_STREAM_RATE - 1) < 0.02
    @test r.max_v < 6.0
    @test all(isfinite, r.W) && all(>(0), r.W)
end

@testset "the run without remaps: P2 is VlasovMethods' own march" begin
    case = bump_on_tail_case()
    r = run_pic(case)
    N = 10_000
    p = ParticleDistribution(1, 1, N).particles
    p.x[1, :] .= case.markers.x .+ LP2 / 2
    p.v[1, :] .= case.markers.v
    p.w[1, :] .= case.markers.w
    PS = VlasovMethods.PoissonSolvers
    potential() = PS.Potential(PS.PeriodicBasisSpline((0.0, LP2), 4, 16))
    nh = length(VlasovMethods.coefficients(PoissonField(potential())))
    SS = Snapshots(Float64, 1, N, nh, 251, ParameterSpace(Parameter(:χ, [1.0])))
    integrate_vp(p, (χ = 1.0,), PoissonField(potential()), SS,
        IntegratorParameters(0.1, 250, 251, nh, N, 1), 1)
    @test r.status === :success
    @test length(r.W) == 251
    @test all(isapprox.(r.W, SS.W[:, 1]; rtol = 1e-12))
    @test isapprox(r.rate, 0.1682; rtol = 1e-3)
    @test 6.3 < r.max_v < 6.6
end

@testset "the row of a run without remaps" begin
    sample = run_pic(two_stream_case(; loader = :sample, seed = 1))
    for r in (P1_PLAIN, sample)
        @test r.label == "none"
        @test r.family === :P1
        @test r.N == 900
        @test r.R === nothing
        @test r.steps == 400
        @test r.variant === :positive
        @test r.status === :success
        @test r.error_class === nothing && r.error_message === nothing
        @test isempty(r.remaps)
        @test r.W_reference === nothing
        @test r.rate_reference === nothing
        @test r.charge_deviation === nothing
        @test r.failed_at === nothing
        @test r.t ≈ (0:400) .* 0.1
        @test r.julia == string(VERSION)
        @test r.package == string(pkgversion(ParticleRemapping))
        @test r.vlasovmethods == string(pkgversion(VlasovMethods))
        @test r.time_push >= 0
        @test r.time_remap == 0
    end
    @test P1_PLAIN.parameters == two_stream_case().parameters
    @test P1_PLAIN.charge_noise < 0.02
    @test 0.05 < sample.charge_noise < 0.12
    @test sample.charge_noise ≈
          case_charge_noise(two_stream_case(; loader = :sample, seed = 1),
        two_stream_case(; loader = :sample, seed = 1).markers, :positive)
    short = run_pic(two_stream_case(); steps = 200)
    @test length(short.W) == 201
    @test all(isapprox.(short.W, P1_PLAIN.W[1:201]; rtol = 8eps()))
    @test short.rate === nothing  # the history ends before the window does
    # the variant enters the charge noise, and only there
    case = two_stream_case()
    represented = case_charge_noise(case, case.markers, :represented)
    @test represented != P1_PLAIN.charge_noise
    rep = run_pic(case; steps = 1, variant = :represented)
    @test rep.variant === :represented
    @test rep.charge_noise == represented
    rec = run_pic(Recorder(false), case; R = 1, steps = 1, variant = :represented)
    @test rec.variant === :represented
    @test rec.charge_noise == represented
    @test rec.W_reference == rep.W
    message = "ArgumentError: variant must be :represented or :positive, got :bogus"
    @test shown(ArgumentError, () -> run_pic(case; variant = :bogus)) == message
    bogus = Recorder(false)
    @test shown(ArgumentError, () -> run_pic(bogus, case; R = 1, variant = :bogus)) ==
          message
    @test isempty(bogus.xs)
end

@testset "the reference remap every 40 steps" begin
    r = run_pic(:grid_lumped, two_stream_case(); R = 40)
    @test r.status === :success
    @test r.label == "grid_lumped"
    @test r.R == 40
    @test length(r.remaps) == 10
    @test [m.step for m in r.remaps] == 40:40:400
    @test [m.time for m in r.remaps] isa Vector{Float64}
    @test all(m -> m.conservation.weight < 1e-12, r.remaps)
    @test all(m -> m.outside.count == 0, r.remaps)
    @test all(m -> m.outside_push.count == 0, r.remaps)
    @test all(iszero, r.charge_deviation[1:40])
    @test r.charge_deviation[41] > 1e-3
    @test length(r.charge_deviation) == 401
    @test r.W_reference == P1_PLAIN.W
    @test r.W[41] == r.remaps[1].W_after
    @test isapprox(r.W[40], P1_PLAIN.W[40]; rtol = 8eps())
    @test isapprox(r.remaps[1].W_before, P1_PLAIN.W[41]; rtol = 8eps())
    @test abs(r.rate_reference / TWO_STREAM_RATE - 1) < 0.02
    @test r.rate_reference == P1_PLAIN.rate
    @test r.time_remap > 0
end

@testset "nothing but x, v and w crosses a remap" begin
    case = two_stream_case()
    method = CopyFirst(case_method(:grid_lumped, case), Ref{Any}(nothing))
    r = run_pic(method, case; R = 40, steps = 79)
    @test r.status === :success
    @test length(r.remaps) == 1
    @test r.label == "CopyFirst"
    fresh = StandardCase(:P1, case.parameters, method.seen[], case.L, case.V,
        case.represented, case.positive, :wave)
    r2 = run_pic(fresh; steps = 39)
    @test r.W[41:80] == r2.W
end

@testset "the remap sees wrapped markers in the box, and its outside is counted after it" begin
    kick = Recorder(true)
    r = run_pic(kick, two_stream_case(); R = 40)
    same = Recorder(false)
    run_pic(same, two_stream_case(); R = 40)
    for rec in (kick, same)
        @test length(rec.xs) == 10
        @test all(xs -> all(x -> -2π <= x < 2π, xs), rec.xs)
    end
    @test r.status === :success
    @test r.remaps[1].outside.count == 1
    @test r.remaps[1].outside.max_v == 7.0
    @test r.remaps[1].outside_push.count == 0
    @test r.max_v >= 7.0
end

@testset "constructions that keep the structure, recorded raw" begin
    for key in (:gauge, :sliced)
        r = run_pic(key, two_stream_case(); R = 40)
        @test r.status === :success
        @test length(r.remaps) == 10
        @test all(m -> m.conservation.weight < 1e-12, r.remaps)
        @test all(m -> m.conservation.momentum < 1e-12, r.remaps)
        @test r.remaps[1].outside.count > 0
        @test r.time_remap > 0
    end
end

@testset "zero weights, and a push that leaves the box" begin
    r = run_pic(:grid_lumped, bump_on_tail_case(); R = 50)
    @test r.status === :success
    @test length(r.remaps) == 5
    @test r.remaps[1].weights.ratio == Inf
    @test r.remaps[1].weights.min == 0
    @test all(m -> m.conservation.weight < 1e-12, r.remaps)
    @test r.max_v > 8.0
end

@testset "a remap that throws in the middle of a run" begin
    r = run_pic(:grid_lumped, two_stream_case(; loader = :sample, N = 901, seed = 1); R = 40)
    @test r.status === :failure
    @test r.failed_at == 40
    @test r.error_class == "ArgumentError"
    @test r.error_message ==
          "ArgumentError: GridResample places an n × n lattice, so N must be a square " *
          "n^2 >= 1, got N = 901"
    @test length(r.W) == length(r.t) == 41
    @test length(r.charge_deviation) == 41
    @test r.W[41] == r.W_reference[41]  # the state before the failed remap
    @test isempty(r.remaps)
    @test r.rate === nothing
    @test length(r.W_reference) == 401
end

@testset "an exception outside the failures, a non-finite result, a non-finite field" begin
    case = two_stream_case()
    @test shown(ErrorException, () -> run_pic(Boom(), case; R = 40)) == "boom"
    @test_throws ErrorException run_pic(Boom(), case; R = 40)
    r = run_pic(NaNVelocity(), case; R = 40)
    @test r.status === :failure
    @test r.failed_at == 40
    @test r.error_class == "NonFiniteResult"
    @test r.error_message ==
          "1 of 900 markers have a non-finite position, velocity or weight after the remap"
    @test length(r.W) == 41 && isempty(r.remaps)
    h = run_pic(HugeWeights(), case; R = 40)
    @test h.status === :failure
    @test h.failed_at == 40
    @test h.error_class == "NonFiniteField"
    @test h.error_message == "the field energy is not finite after step 40"
    @test length(h.W) == 41
    @test h.W[41] == Inf
    @test length(h.t) == length(h.charge_deviation) == 41
end

@testset "the edges of a run" begin
    case = two_stream_case()
    # the fit: half the least-squares slope of log W on the closed window, here by the normal
    # equations of the line, and defined when the history ends exactly at the window's end
    r = run_pic(case; steps = 250)
    @test r.t[end] == 25.0
    sel = findall(s -> 10.0 <= s <= 25.0, r.t)
    @test length(sel) == 151
    coefficients = [ones(length(sel)) r.t[sel]] \ log.(r.W[sel])
    @test isapprox(r.rate, coefficients[2] / 2; rtol = 1e-10)
    @test isapprox(r.rate, P1_PLAIN.rate; rtol = 8eps())
    # the remap's own `|v|` enters max_v, also with no push after it
    kick = run_pic(Recorder(true), case; R = 400)
    @test kick.max_v == 7.0
    @test P1_PLAIN.max_v < 6.0
    # max_v counts the states after the pushes, not the initial markers: two like charges that
    # approach each other both slow down in the first push, below their initial |v| = 5
    pair = StandardCase(:P1, case.parameters, Markers([-1.0, 1.0], [5.0, -5.0], [2π, 2π]),
        case.L, case.V, case.represented, case.positive, :wave)
    slowed = run_pic(pair; steps = 1)
    @test slowed.status === :success
    @test 4.5 < slowed.max_v < 5.0
    # a non-finite position or weight of a remap result
    for (component, value) in ((:x, NaN), (:w, Inf))
        f = run_pic(OneNonFinite(component, value), case; R = 40)
        @test f.status === :failure
        @test f.failed_at == 40
        @test f.error_class == "NonFiniteResult"
        @test f.error_message ==
              "1 of 900 markers have a non-finite position, velocity or weight after the remap"
    end
    # a remap that changes N: the acceleration buffer follows it
    d = run_pic(DropLast(), case; R = 100)
    @test d.status === :success
    @test length(d.remaps) == 4
    @test [m.conservation.weight > 0 for m in d.remaps] == trues(4)
    @test length(d.W) == 401 && all(isfinite, d.W)
    # the march hands the remap copies, so the state before a failed remap is the march's own,
    # and it keeps none of the arrays of a result
    s = run_pic(Scribble(), case; R = 40)
    @test s.status === :failure && s.error_message == "ArgumentError: scribbled"
    @test s.W[41] == s.W_reference[41]
    @test s.charge_deviation[41] == 0
    fixed = Markers(copy(case.markers.x), copy(case.markers.v), copy(case.markers.w))
    v0, w0 = copy(fixed.v), copy(fixed.w)
    st = run_pic(Stored(fixed), case; R = 40, steps = 80)
    @test st.status === :success
    @test fixed.v == v0 && fixed.w == w0
    @test st.W[41] == st.W[81]  # both remaps place the same markers
    # a reference that fails before the run with remaps does: the deviation is NaN past its end
    mk = case.markers
    huge = StandardCase(:P1, case.parameters, Markers(mk.x, mk.v, mk.w .* 1e200), case.L,
        case.V, case.represented, case.positive, :wave)
    plain = run_pic(huge; steps = 3)
    @test plain.status === :failure && plain.error_class == "NonFiniteField"
    @test plain.failed_at == 1
    h = run_pic(Shrink(), huge; R = 1, steps = 3)
    @test h.W_reference == plain.W
    @test h.status === :success
    @test length(h.charge_deviation) == 4
    @test isfinite(h.charge_deviation[2])
    @test all(isnan, h.charge_deviation[3:4])
end

@testset "the guards of the runner" begin
    case = two_stream_case()
    for R in (0, 401)
        rec = Recorder(false)
        @test shown(ArgumentError, () -> run_pic(rec, case; R)) ==
              "ArgumentError: run_pic needs 1 <= R <= steps, got R = $R, steps = 400"
        @test isempty(rec.xs)
    end
    @test shown(ArgumentError, () -> run_pic(case; steps = 0)) ==
          "ArgumentError: run_pic needs steps >= 1, got steps = 0"
    @test shown(ArgumentError, () -> run_pic(:grid_lumped, case; R = 1, steps = 0)) ==
          "ArgumentError: run_pic needs steps >= 1, got steps = 0"
    @test shown(ArgumentError, () -> run_pic(:grid_lumped, case; R = 50, steps = 40)) ==
          "ArgumentError: run_pic needs 1 <= R <= steps, got R = 50, steps = 40"
    wave = wave_case(; N = 16)
    message = "ArgumentError: run_pic needs a case of the family :P1 or :P2, got :W"
    @test shown(ArgumentError, () -> run_pic(wave)) == message
    @test shown(ArgumentError, () -> run_pic(wave; steps = 10)) == message
    @test shown(ArgumentError, () -> run_pic(:grid_lumped, wave; R = 1)) == message
    @test shown(ArgumentError, () -> run_pic(Recorder(false), wave; R = 1, steps = 1)) ==
          message
    @test shown(ArgumentError, () -> run_pic(hole_case(); steps = 10)) ==
          "ArgumentError: run_pic needs a case of the family :P1 or :P2, got :C"
    final = Recorder(false)
    r = run_pic(final, case; R = 400)
    @test length(r.remaps) == 1
    @test r.remaps[1].step == 400
    @test length(final.xs) == 1
end

# Split one CSV line (respecting double-quoted fields).
function parse_csv_line(line::AbstractString)
    fields = String[]
    buf = IOBuffer()
    in_quotes = false
    i = firstindex(line)
    while i <= lastindex(line)
        c = line[i]
        if in_quotes
            if c == '"'
                nxt = nextind(line, i)
                if nxt <= lastindex(line) && line[nxt] == '"'
                    write(buf, '"')
                    i = nextind(line, nxt)
                    continue
                else
                    in_quotes = false
                end
            else
                write(buf, c)
            end
        elseif c == '"'
            in_quotes = true
        elseif c == ','
            push!(fields, String(take!(buf)))
        else
            write(buf, c)
        end
        i = nextind(line, i)
    end
    push!(fields, String(take!(buf)))
    fields
end

function read_commented_csv(path::AbstractString)
    lines = readlines(path)
    length(lines) >= 2 || error("CSV too short: $path")
    head = lines[1]
    cols = Symbol.(parse_csv_line(lines[2]))
    rows = [Dict(zip(cols, parse_csv_line(l))) for l in lines[3:end] if !isempty(strip(l))]
    (; head, cols, rows)
end

@testset "run_long_pic: diagnostics, conservation, Fourier spectrum, and saturation" begin
    @test !isempty(methods(run_long_pic))
    # Plain runs across all three family P cases (:P3, :P1, :P2)
    p3 = landau_damping_case(; N = 144, α = 0.5, k = 0.5)
    p1 = two_stream_case(; N = 144)
    p2 = bump_on_tail_case(; N = 200, seed = 1234)
    for case in (p3, p1, p2)
        r = run_long_pic(case; steps = 40, sample_every = 5, n_modes = 4)
        @test r.status === :success
        @test r.label == "none"
        @test r.family === case.family
        @test r.R === nothing
        @test r.steps == 40
        @test r.error_class === nothing && r.error_message === nothing
        @test r.failed_at === nothing
        @test isempty(r.remaps)
        @test r.t ≈ (0:5:40) .* case.parameters.dt
        @test length(r.W) == length(r.K) == length(r.E) == length(r.P) == 9
        @test all(isfinite, r.W) && all(isfinite, r.K) && all(isfinite, r.E) &&
              all(isfinite, r.P)
        # Total energy includes field energy W in addition to kinetic energy K
        @test all(isapprox.(r.E, r.K .+ r.W; rtol = 8eps()))
        @test maximum(abs, r.E .- r.K) > 1e-6
        @test all(isapprox.(r.energy_drift,
            abs.(r.E .- r.E[1]) ./ max(abs(r.E[1]), eps()); rtol = 8eps()))
        @test r.energy_drift[1] == 0.0
        @test r.max_energy_drift == maximum(r.energy_drift)
        @test r.final_energy_drift == r.energy_drift[end]
        @test all(isapprox.(r.momentum_drift, abs.(r.P .- r.P[1]); rtol = 8eps()))
        @test r.momentum_drift[1] == 0.0
        @test r.max_momentum_drift == maximum(r.momentum_drift)
        @test r.final_momentum_drift == r.momentum_drift[end]
        # Exact complex Fourier sum with 2π / L wavenumber and marker weights w_a
        @test size(r.mode_spectrum) == (9, 4)
        mk0 = case.markers
        for m in 1:4
            ref_m = abs(sum(mk0.w .* exp.(-im * m * (2π / case.L) .* mk0.x))) / case.L
            @test isapprox(r.mode_spectrum[1, m], ref_m; atol = 1e-13, rtol = 1e-13)
        end
        # Saturation summary
        idx_max = argmax(r.W)
        @test r.saturation.W_max == r.W[idx_max]
        @test r.saturation.t_max == r.t[idx_max]
        late_W = r.W[r.t .>= r.t[end] / 2]
        late_mean = sum(late_W) / length(late_W)
        late_std = sqrt(sum(abs2, late_W .- late_mean) / length(late_W))
        @test isapprox(r.saturation.W_late_mean, late_mean; rtol = 8eps())
        @test isapprox(r.saturation.W_late_std, late_std; rtol = 8eps())
        @test r.time_push >= 0 && r.time_remap == 0
        @test r.julia == string(VERSION)
        @test r.package == string(pkgversion(ParticleRemapping))
        @test r.vlasovmethods == string(pkgversion(VlasovMethods))
    end

    # Mode 1 of landau_damping_case has amplitude ≈ α / 2 = 0.25
    r_p3 = run_long_pic(p3; steps = 20, sample_every = 7, n_modes = 3)
    @test r_p3.t[end] ≈ 2.0  # final step included even when steps % sample_every != 0
    @test isapprox(r_p3.mode_spectrum[1, 1], 0.25; rtol = 1e-3)

    # Remapped runs across :gauge, :sliced, :grid_lumped, :moment_merge_split
    for key in (:gauge, :sliced, :grid_lumped, :moment_merge_split)
        r = run_long_pic(key, p3; R = 20, steps = 40, sample_every = 10, n_modes = 4)
        @test r.status === :success
        @test r.label == string(key)
        @test r.R == 20
        @test length(r.remaps) == 2
        @test [m.step for m in r.remaps] == [20, 40]
        @test r.time_remap > 0
        @test all(isapprox.(r.E, r.K .+ r.W; rtol = 8eps()))
        for rm in r.remaps
            @test isapprox(rm.E_before, rm.K_before + rm.W_before; rtol = 8eps())
            @test isapprox(rm.E_after, rm.K_after + rm.W_after; rtol = 8eps())
            @test rm.conservation.weight < 1e-12
        end
        if key === :moment_merge_split
            @test all(m -> m.conservation.momentum < 1e-12, r.remaps)
            @test all(m -> m.conservation.kinetic_energy < 1e-12, r.remaps)
            @test all(m -> m.conservation.charge < 1e-12, r.remaps)
            @test all(m -> m.outside.count == 0, r.remaps)
        elseif key === :grid_lumped
            # GridResample changes E at R = 20; at step 30 (between remaps), |E(30) - E(0)|
            # stays large while |E(30) - E(20)| is small, verifying drift is against E[1].
            @test r.energy_drift[4] > 1e-3
            @test isapprox(r.energy_drift[4],
                abs(r.E[4] - r.E[1]) / max(abs(r.E[1]), eps()); rtol = 8eps())
        end
    end
end

@testset "run_long_pic: failure handling and guards" begin
    case = landau_damping_case(; N = 144)
    @test shown(ErrorException, () -> run_long_pic(Boom(), case; R = 10, steps = 20)) ==
          "boom"
    r_nan = run_long_pic(NaNVelocity(), case; R = 10, steps = 20, sample_every = 5)
    @test r_nan.status === :failure
    @test r_nan.error_class == "NonFiniteResult"
    @test r_nan.failed_at == 10
    @test isempty(r_nan.remaps)

    r_huge = run_long_pic(HugeWeights(), case; R = 10, steps = 20, sample_every = 5)
    @test r_huge.status === :failure
    @test r_huge.error_class == "NonFiniteField"
    @test r_huge.failed_at == 10

    r_scr = run_long_pic(Scribble(), case; R = 10, steps = 20, sample_every = 5)
    @test r_scr.status === :failure
    @test r_scr.error_class == "ArgumentError"
    @test r_scr.failed_at == 10
    @test all(isfinite, r_scr.W)

    r_drop = run_long_pic(DropLast(), case; R = 10, steps = 20, sample_every = 10)
    @test r_drop.status === :success
    @test length(r_drop.remaps) == 2

    # Push explosion on a non-sample step (dt = 1e200, sample_every = 5) stops cleanly at step 1
    case_small = landau_damping_case(; N = 16)
    case_blow = StandardCase(
        case_small.family, merge(case_small.parameters, (; dt = 1e200)),
        case_small.markers, case_small.L, case_small.V, case_small.represented,
        case_small.positive, case_small.experiment)
    r_blow = run_long_pic(case_blow; steps = 10, sample_every = 5)
    @test r_blow.status === :failure
    @test r_blow.failed_at == 1
    @test r_blow.error_class == "NonFiniteField"
    @test r_blow.error_message == "the field energy is not finite after step 1"
    @test length(r_blow.t) == 2
    @test isnan(r_blow.W[2])

    r_blow_remap = run_long_pic(Recorder(false), case_blow; R = 1, steps = 10,
        sample_every = 5)
    @test r_blow_remap.status === :failure
    @test r_blow_remap.failed_at == 1
    @test r_blow_remap.error_class == "NonFiniteField"
    @test isempty(r_blow_remap.remaps)

    # Guards
    wave = wave_case(; N = 16)
    @test occursin(
        r"^ArgumentError: run_long_pic needs a case of the family :P1, :P2 or :P3",
        shown(ArgumentError, () -> run_long_pic(wave; steps = 10)))
    @test occursin(
        r"^ArgumentError: run_long_pic needs a case of the family :P1, :P2 or :P3",
        shown(ArgumentError, () -> run_long_pic(:moment_merge_split, wave; R = 1, steps = 10)))
    @test occursin(r"^ArgumentError: run_long_pic needs steps >= 1",
        shown(ArgumentError, () -> run_long_pic(case; steps = 0)))
    @test occursin(r"^ArgumentError: run_long_pic needs sample_every >= 1",
        shown(ArgumentError, () -> run_long_pic(case; steps = 10, sample_every = 0)))
    @test occursin(r"^ArgumentError: run_long_pic needs n_modes >= 1",
        shown(ArgumentError, () -> run_long_pic(case; steps = 10, n_modes = 0)))
    @test occursin(r"^ArgumentError: run_long_pic needs 1 <= R <= steps",
        shown(ArgumentError, () -> run_long_pic(:moment_merge_split, case; R = 0, steps = 10)))
    @test occursin(r"^ArgumentError: run_long_pic needs 1 <= R <= steps",
        shown(ArgumentError, () -> run_long_pic(:moment_merge_split, case; R = 11, steps = 10)))
    @test occursin(r"^ArgumentError: unknown long PIC construction",
        shown(ArgumentError, () -> run_long_pic(:spline, case; R = 5, steps = 10)))
end

@testset "committed P_long CSVs and long_time_pic.jl fast subset" begin
    root = normpath(joinpath(@__DIR__, "..", ".."))
    p_long_dir = joinpath(root, "docs", "src", "assets", "standard", "P_long")
    summary_path = joinpath(p_long_dir, "summary.csv")
    histories_path = joinpath(p_long_dir, "histories.csv")
    @test isfile(summary_path)
    @test isfile(histories_path)

    sum_csv = read_commented_csv(summary_path)
    hist_csv = read_commented_csv(histories_path)
    head_re = r"^# long_time_pic \d{4}-\d{2}-\d{2} julia \S+ ParticleRemapping \S+ VlasovMethods \S+ subset full$"
    @test occursin(head_re, sum_csv.head)
    @test occursin(head_re, hist_csv.head)

    # All 17 planned (case, method) pairs present, no duplicates, T_end >= 200
    expected_pairs = Set([
        ("landau", "none"), ("landau", "gauge"), ("landau", "sliced"),
        ("landau", "nonseparable"), ("landau", "grid_lumped"),
        ("landau", "moment_merge_split"),
        ("two_stream", "none"), ("two_stream", "gauge"), ("two_stream", "sliced"),
        ("two_stream", "nonseparable"), ("two_stream", "grid_lumped"),
        ("two_stream", "moment_merge_split"),
        ("bump_on_tail", "none"), ("bump_on_tail", "gauge"), ("bump_on_tail", "sliced"),
        ("bump_on_tail", "grid_lumped"), ("bump_on_tail", "moment_merge_split")
    ])
    actual_pairs = [(r[:case], r[:method]) for r in sum_csv.rows]
    @test length(actual_pairs) == 17
    @test Set(actual_pairs) == expected_pairs

    hist_by_pair = Dict{Tuple{String, String}, Vector{Dict{Symbol, String}}}()
    for hr in hist_csv.rows
        key = (hr[:case], hr[:method])
        push!(get!(hist_by_pair, key, Dict{Symbol, String}[]), hr)
    end
    @test Set(keys(hist_by_pair)) == expected_pairs

    for row in sum_csv.rows
        T_end = parse(Float64, row[:T_end])
        @test T_end >= 200.0
        pair = (row[:case], row[:method])
        hrows = hist_by_pair[pair]
        @test !isempty(hrows)
        if row[:status] == "success"
            @test isapprox(parse(Float64, row[:t_final]), T_end; rtol = 1e-12)
            for col in (:E0, :max_energy_drift, :final_energy_drift, :max_momentum_drift,
                :final_momentum_drift, :W_max, :t_max, :W_late_mean, :W_late_std,
                :mode1_initial, :mode1_max, :mode1_final, :max_v, :time_push, :time_remap)
                @test isfinite(parse(Float64, row[col]))
            end
            # Consistency with histories.csv
            h_t = [parse(Float64, hr[:t]) for hr in hrows]
            h_W = [parse(Float64, hr[:W]) for hr in hrows]
            h_ed = [parse(Float64, hr[:energy_drift]) for hr in hrows]
            h_md = [parse(Float64, hr[:momentum_drift]) for hr in hrows]
            @test all(isfinite, h_W)
            @test isapprox(h_t[end], T_end; rtol = 1e-12)
            @test isapprox(maximum(h_W), parse(Float64, row[:W_max]); rtol = 1e-12)
            @test isapprox(h_ed[end], parse(Float64, row[:final_energy_drift]); rtol = 1e-12)
            @test isapprox(h_md[end], parse(Float64, row[:final_momentum_drift]); rtol = 1e-12)
        else
            @test row[:status] == "failure"
            @test !isempty(row[:error_class])
            @test parse(Int, row[:failed_at]) >= 1
        end
    end

    # Script includability, CLI guards, and --subset=fast end-to-end check
    script_path = joinpath(root, "scripts", "standard", "long_time_pic.jl")
    @test isfile(script_path)
    mod = Module(gensym(:LongTimePicScript))
    Base.include(mod, script_path)
    @test occursin(r"^ArgumentError: unknown option --bogus",
        shown(ArgumentError, () -> Base.invokelatest(mod.parse_long_pic_args, ["--bogus"])))
    @test occursin(r"^ArgumentError: subset must be :full or :fast",
        shown(ArgumentError,
            () -> Base.invokelatest(mod.parse_long_pic_args, ["--subset=invalid"])))
    mktempdir() do tmp
        Base.invokelatest(mod.main, ["--subset=fast", "--results-dir=$tmp"]; io = devnull)
        fast_sum = read_commented_csv(joinpath(tmp, "summary.csv"))
        fast_hist = read_commented_csv(joinpath(tmp, "histories.csv"))
        @test occursin(
            r"^# long_time_pic \d{4}-\d{2}-\d{2} julia \S+ ParticleRemapping \S+ VlasovMethods \S+ subset fast$",
            fast_sum.head)
        @test occursin(
            r"^# long_time_pic \d{4}-\d{2}-\d{2} julia \S+ ParticleRemapping \S+ VlasovMethods \S+ subset fast$",
            fast_hist.head)
        @test length(fast_sum.rows) == 6
        @test all(r -> r[:status] == "success", fast_sum.rows)
        @test !isempty(fast_hist.rows)
    end
end

@testset "run_realistic_pic: conservation, symplecticity, histograms, and triggers" begin
    @test !isempty(methods(ParticleRemapping.run_realistic_pic))
    case = ParticleRemapping.realistic_pic_case(:two_stream; N = 100, seed = 1234, nx = 8,
        dt = 0.05, tfinal = 1.0)
    trig_fixed = ParticleRemapping.FixedCadenceTrigger(10)
    trig_adapt = ParticleRemapping.AdaptiveDistortionTrigger(; check_every = 5,
        min_steps_between = 5, t_min = 0.0, rstd_threshold = 0.01,
        empty_frac_threshold = 0.01, gx = 8, gv = 8)

    for key in (:none, :gauge, :grid_lumped, :moment_merge_split)
        r = ParticleRemapping.run_realistic_pic(case, key; trigger = trig_fixed,
            save_dt = 0.25, n_hist_x = 16, n_hist_v = 32, symp_pairs = 4, n_modes = 4)
        @test r.status === :success
        @test r.error_class === nothing && r.failed_at === nothing
        nf = length(r.t)
        @test nf == 5
        @test r.t ≈ [0.0, 0.25, 0.5, 0.75, 1.0]
        @test length(r.x_eval) == 16 && r.x_eval[1] == 0.0 && r.x_eval[end] < case.L
        @test length(r.v_eval) == 32 && r.v_eval[1] == -case.V && r.v_eval[end] == case.V
        @test r.f isa Array{Float32, 3}
        @test size(r.f) == (16, 32, nf)
        @test r.E isa Matrix{Float64}
        @test size(r.E) == (16, nf)
        @test r.mode_spectrum isa Matrix{Float64}
        @test size(r.mode_spectrum) == (nf, 4)
        @test all(isfinite, r.f) && all(isfinite, r.E) && all(isfinite, r.mode_spectrum)
        # Non-trivial histogram density, electric field, and Fourier mode spectrum checks
        @test all(>=(0.0f0), r.f) && maximum(r.f) > 0.0f0
        hx_h, hv_h = case.L / 16, 2.0 * case.V / 32
        for j in 1:nf
            if r.outside_count[j] == 0
                @test isapprox(sum(Float64, r.f[:, :, j]) * hx_h * hv_h, r.mass[j];
                    rtol = 1e-5)
            end
        end
        @test sqrt(sum(abs2, r.E[:, 1])) > 0.05 && minimum(r.E[:, 1]) < 0.0 &&
              maximum(r.E[:, 1]) > 0.0
        @test all(>=(0.0), r.mode_spectrum)
        @test r.mode_spectrum[1, 1] > 1e-2 && maximum(r.mode_spectrum[:, 1]) > 2e-2
        @test length(r.mass) == length(r.momentum) == length(r.energy_kin) ==
              length(r.energy_pot) == length(r.energy) == nf
        @test length(r.rel_mass) == length(r.rel_momentum) == length(r.rel_energy) == nf
        @test length(r.n_eff) == length(r.empty_cell_frac) == length(r.cell_rstd) ==
              length(r.outside_count) == length(r.max_v) == length(r.symp_cumulative) == nf
        @test all(isapprox.(r.energy, r.energy_kin .+ r.energy_pot; rtol = 8eps()))
        @test all(>(0), r.n_eff)
        @test all(x -> 0.0 <= x <= 1.0, r.empty_cell_frac)

        # Verify P_scale formula for rel_momentum (uses thermal scale M0*v_th when |P0| <= 1e-2 M0 v_th)
        M0 = r.mass[1]
        P0 = r.momentum[1]
        v_th = sqrt(2.0 * r.energy_kin[1] / M0)
        P_scale = abs(P0) > 1e-2 * M0 * v_th ? abs(P0) : max(M0 * v_th, 1e-16)
        @test all(isapprox.(r.rel_momentum, abs.(r.momentum .- P0) ./ P_scale;
            rtol = 8eps(), atol = 1e-15))

        if key === :none
            @test isempty(r.remaps)
            @test maximum(r.rel_mass) < 1e-12
            @test all(isfinite, r.symp_cumulative)
            @test maximum(r.symp_cumulative) < 1e-7
        elseif key === :gauge
            @test length(r.remaps) == 2
            @test [rm.step for rm in r.remaps] == [10, 20]
            @test maximum(r.rel_mass) < 1e-12
            @test all(isfinite, r.symp_cumulative)
            @test maximum(r.symp_cumulative) < 1e-7
        elseif key === :grid_lumped
            @test length(r.remaps) == 2
            @test all(isfinite, r.symp_cumulative)
            # Cumulative symplecticity must update across non-symplectic remaps
            @test r.symp_cumulative[1] < 1e-12
            @test r.symp_cumulative[end] > 1e-2
        elseif key === :moment_merge_split
            @test length(r.remaps) == 2
            @test all(isfinite, r.symp_cumulative)
        end

        # Per-remap dK + dW ≈ dE
        for rm in r.remaps
            @test isapprox(rm.dK + rm.dW, rm.dE; atol = 1e-12, rtol = 1e-12)
            @test rm.time >= 0.0
            @test rm.outside_after >= 0
            @test isfinite(rm.symp_open_loop) && isfinite(rm.symp_closed_loop)
        end
        if key === :grid_lumped
            # Confirm dW is non-zero so dE reflects both kinetic and potential energy changes,
            # and open_loop equals closed_loop > 1e-2 (not zeroed)
            @test maximum(rm -> abs(rm.dW), r.remaps) > 1e-7
            for rm in r.remaps
                @test rm.symp_open_loop > 1e-2
                @test rm.symp_open_loop == rm.symp_closed_loop
            end
        end
    end

    # Open-loop-only symplectic family (:sliced) in run_realistic_pic separates open_loop < 1e-8
    # from closed_loop > 1e-2
    r_sl = ParticleRemapping.run_realistic_pic(case, :sliced; trigger = trig_fixed,
        save_dt = 0.25, n_hist_x = 16, n_hist_v = 32, symp_pairs = 4, n_modes = 4)
    @test r_sl.status === :success
    @test length(r_sl.remaps) == 2
    for rm in r_sl.remaps
        @test isfinite(rm.symp_open_loop) && rm.symp_open_loop < 1e-8
        @test isfinite(rm.symp_closed_loop) && rm.symp_closed_loop > 1e-2
    end

    # Single-bin histogram dimensions (n_hist_x = 1 and n_hist_v = 1) succeed cleanly
    case_short = ParticleRemapping.realistic_pic_case(:two_stream; N = 100, nx = 8,
        dt = 0.05, tfinal = 0.2)
    r_x1 = ParticleRemapping.run_realistic_pic(case_short, :none; save_dt = 0.2,
        n_hist_x = 1, n_hist_v = 2)
    @test r_x1.status === :success && size(r_x1.f) == (1, 2, 2)
    r_v1 = ParticleRemapping.run_realistic_pic(case_short, :none; save_dt = 0.2,
        n_hist_x = 4, n_hist_v = 1)
    @test r_v1.status === :success && size(r_v1.f) == (4, 1, 2)
    @test r_v1.v_eval == [0.0]
    @test isapprox(
        sum(Float64, r_v1.f[:, :, 1]) * (case_short.L / 4) * (2.0 * case_short.V),
        r_v1.mass[1]; rtol = 1e-5)

    # Extreme marker weights must not overflow Kish N_eff to NaN on the initial frame
    mk_bigw = Markers(copy(case_short.markers.x), copy(case_short.markers.v),
        fill(1e160, length(case_short.markers)); m = 1.0)
    case_bigw = ParticleRemapping.RealisticPICCase(:two_stream, "BigW", case_short.L,
        case_short.V, case_short.k, case_short.gamma_analytic, case_short.f, mk_bigw, 8,
        0.05, 0.1, 0)
    r_bigw = ParticleRemapping.run_realistic_pic(case_bigw, :none; save_dt = 0.1,
        n_hist_x = 4, n_hist_v = 4, track_cumulative_symp = false)
    @test !isempty(r_bigw.n_eff)
    @test all(isfinite, r_bigw.n_eff)
    @test isapprox(r_bigw.n_eff[1], Float64(length(mk_bigw)); rtol = 1e-12)

    # Adaptive trigger fires on reduced two_stream with low threshold
    r_adapt = ParticleRemapping.run_realistic_pic(case, :gauge; trigger = trig_adapt,
        save_dt = 0.25, n_hist_x = 16, n_hist_v = 32, symp_pairs = 2, n_modes = 3)
    @test r_adapt.status === :success
    @test !isempty(r_adapt.remaps)
    @test size(r_adapt.mode_spectrum) == (5, 3)

    # track_cumulative_symp = false yields NaN symp_cumulative
    r_notrack = ParticleRemapping.run_realistic_pic(case, :gauge; trigger = trig_fixed,
        save_dt = 0.5, n_hist_x = 8, n_hist_v = 16, track_cumulative_symp = false)
    @test r_notrack.status === :success
    @test all(isnan, r_notrack.symp_cumulative)

    # symp_every = 2 computes defects on remap 1 and skips remap 2; symp_every = 0 skips all
    r_ev2 = ParticleRemapping.run_realistic_pic(case, :gauge; trigger = trig_fixed,
        save_dt = 0.5, n_hist_x = 8, n_hist_v = 16, symp_pairs = 2, symp_every = 2)
    @test r_ev2.status === :success && length(r_ev2.remaps) == 2
    @test isfinite(r_ev2.remaps[1].symp_open_loop) &&
          isfinite(r_ev2.remaps[1].symp_closed_loop)
    @test isnan(r_ev2.remaps[2].symp_open_loop) && isnan(r_ev2.remaps[2].symp_closed_loop)
    r_ev0 = ParticleRemapping.run_realistic_pic(case, :gauge; trigger = trig_fixed,
        save_dt = 0.5, n_hist_x = 8, n_hist_v = 16, symp_every = 0)
    @test r_ev0.status === :success && all(rm -> isnan(rm.symp_open_loop), r_ev0.remaps)

    # Zero initial momentum (P0 == 0) uses thermal momentum scale M0 * v_th, not 1e-16
    mk_sym = let n = 6, L = 4π, V = 6.0
        dx, dv = L / n, 2V / n
        xs = [-L / 2 + (i - 0.5) * dx for i in 1:n for j in 1:n]
        vs = [-V + (j - 0.5) * dv for i in 1:n for j in 1:n]
        ws = fill(L / (n * n), n * n)
        Markers(xs, vs, ws; m = 1.0)
    end
    case_p0 = ParticleRemapping.RealisticPICCase(:two_stream, "Zero-P0", case.L, case.V,
        case.k, case.gamma_analytic, case.f, mk_sym, 8, 0.05, 0.25, 0)
    r_p0 = ParticleRemapping.run_realistic_pic(case_p0, Recorder(true);
        trigger = ParticleRemapping.FixedCadenceTrigger(5), save_dt = 0.25,
        n_hist_x = 8, n_hist_v = 16, symp_pairs = 1, track_cumulative_symp = false)
    @test r_p0.status === :success
    @test abs(r_p0.momentum[1]) < 1e-12
    v_th_p0 = sqrt(2.0 * r_p0.energy_kin[1] / r_p0.mass[1])
    @test isapprox(r_p0.rel_momentum[end],
        abs(r_p0.momentum[end] - r_p0.momentum[1]) / (r_p0.mass[1] * v_th_p0);
        rtol = 1e-12)
    @test r_p0.rel_momentum[end] < 10.0  # would be > 1e15 if P_scale fell back to 1e-16

    # _advance_cumulative_symp! handles overflowing fp - fm at ε = floatmax(Float64)
    ext = Base.get_extension(ParticleRemapping, :ParticleRemappingVlasovMethodsExt)
    mk_id = Markers([0.0], [1.0], [1.0])
    pairs_id = [([1.0, 0.0], [0.0, 1.0])]
    d_adv_max = ext._advance_cumulative_symp!(
        pairs_id, [1.0], [1.0], IdentityRemap(), mk_id, floatmax(Float64))
    @test isfinite(d_adv_max) && d_adv_max < 1e-13

    # _advance_cumulative_symp! stays finite when a prior grid remap leaves zero-weight markers
    mk_zw = Markers(copy(case.markers.x), copy(case.markers.v),
        vcat(0.0, case.markers.w[2:end]); m = case.markers.m)
    m_m4_zw = M4PrimeGridResample(; L = case.L, V = case.V)
    pairs_zw = ParticleRemapping._canonical_tangent_pairs(
        Float64, 2 * length(mk_zw), 1, 7)
    ω0_zw = [ParticleRemapping.symplectic_2form(u, wp) for (u, wp) in pairs_zw]
    den_zw = [max(abs(ω0), norm(u) * norm(wp)) for (ω0, (u, wp)) in zip(ω0_zw, pairs_zw)]
    d_zw = ext._advance_cumulative_symp!(pairs_zw, ω0_zw, den_zw, m_m4_zw, mk_zw)
    @test isfinite(d_zw) && d_zw > 1e-2
end

@testset "run_realistic_pic: timeout, failure partial history, and guards" begin
    case = ParticleRemapping.realistic_pic_case(:two_stream; N = 100, seed = 1234, nx = 8,
        dt = 0.05, tfinal = 1.0)
    trig = ParticleRemapping.FixedCadenceTrigger(5)

    # Timeout: wall_time_limit = 0.0 stops cleanly after step 1 with partial history
    r_to = ParticleRemapping.run_realistic_pic(case, :none; trigger = trig,
        save_dt = 0.25, wall_time_limit = 0.0, n_hist_x = 8, n_hist_v = 16)
    @test r_to.status === :timeout
    @test r_to.error_class == "WallTimeLimit"
    @test r_to.failed_at == 1
    nf_to = length(r_to.t)
    @test nf_to >= 1
    @test nf_to < 5
    @test size(r_to.f) == (8, 16, nf_to)
    @test size(r_to.E) == (8, nf_to)
    @test size(r_to.mode_spectrum) == (nf_to, 4)
    @test length(r_to.mass) == length(r_to.energy) == length(r_to.symp_cumulative) == nf_to
    @test all(isfinite, r_to.mass) && all(isfinite, r_to.energy)

    # Failure: NaNVelocity at step 5 preserves frames up to stop point
    r_nan = ParticleRemapping.run_realistic_pic(case, NaNVelocity(); trigger = trig,
        save_dt = 0.25, n_hist_x = 8, n_hist_v = 16)
    @test r_nan.status === :failure
    @test r_nan.error_class == "NonFiniteResult"
    @test r_nan.failed_at == 5
    nf_nan = length(r_nan.t)
    @test nf_nan >= 1
    @test size(r_nan.f) == (8, 16, nf_nan)
    @test size(r_nan.E) == (8, nf_nan)
    @test length(r_nan.mass) == length(r_nan.rel_energy) == nf_nan
    @test all(isfinite, r_nan.mass)
    @test isempty(r_nan.remaps)

    # Failure: Scribble throws ArgumentError at step 5, preserves state and partial history
    r_scr = ParticleRemapping.run_realistic_pic(case, Scribble(); trigger = trig,
        save_dt = 0.25, n_hist_x = 8, n_hist_v = 16)
    @test r_scr.status === :failure
    @test r_scr.error_class == "ArgumentError"
    @test r_scr.failed_at == 5
    nf_scr = length(r_scr.t)
    @test nf_scr >= 1
    @test size(r_scr.f) == (8, 16, nf_scr)
    @test all(isfinite, r_scr.mass) && all(isfinite, r_scr.energy)

    # Non-_REMAP_FAILURES exception (Boom) rethrows
    @test_throws ErrorException ParticleRemapping.run_realistic_pic(case, Boom();
        trigger = trig, save_dt = 0.25, n_hist_x = 8, n_hist_v = 16)

    # Entry guards
    @test occursin(r"^ArgumentError: run_realistic_pic needs finite save_dt > 0",
        shown(ArgumentError,
            () -> ParticleRemapping.run_realistic_pic(case, :none;
                trigger = trig, save_dt = 0.0)))
    @test occursin(r"^ArgumentError: run_realistic_pic needs finite wall_time_limit >= 0",
        shown(ArgumentError,
            () -> ParticleRemapping.run_realistic_pic(case, :none;
                trigger = trig, wall_time_limit = -1.0)))
    @test occursin(r"^ArgumentError: run_realistic_pic needs n_hist_x >= 1",
        shown(ArgumentError,
            () -> ParticleRemapping.run_realistic_pic(case, :none;
                trigger = trig, n_hist_x = 0)))
    @test occursin(r"^ArgumentError: run_realistic_pic needs n_hist_v >= 1",
        shown(ArgumentError,
            () -> ParticleRemapping.run_realistic_pic(case, :none;
                trigger = trig, n_hist_v = 0)))
    @test occursin(r"^ArgumentError: run_realistic_pic needs symp_pairs >= 1",
        shown(ArgumentError,
            () -> ParticleRemapping.run_realistic_pic(case, :none;
                trigger = trig, symp_pairs = 0)))
    @test occursin(r"^ArgumentError: run_realistic_pic needs symp_every >= 0",
        shown(ArgumentError,
            () -> ParticleRemapping.run_realistic_pic(case, :none;
                trigger = trig, symp_every = -1)))
    @test occursin(r"^ArgumentError: run_realistic_pic needs n_modes >= 1",
        shown(ArgumentError,
            () -> ParticleRemapping.run_realistic_pic(case, :none;
                trigger = trig, n_modes = 0)))
    # Case spatial grid guard (degree-3 PeriodicBasisSpline requires nx >= 4) and step overflow
    case_nx3 = ParticleRemapping.realistic_pic_case(
        :two_stream; N = 100, nx = 3, dt = 0.05,
        tfinal = 0.1)
    @test occursin(r"^ArgumentError: run_realistic_pic needs case\.nx >= 4",
        shown(ArgumentError,
            () -> ParticleRemapping.run_realistic_pic(case_nx3, :none; save_dt = 0.1)))
    case_tinydt = ParticleRemapping.realistic_pic_case(:two_stream; N = 100, nx = 8,
        dt = 1e-200, tfinal = 1.0)
    @test occursin(r"^ArgumentError: run_realistic_pic: steps",
        shown(ArgumentError,
            () -> ParticleRemapping.run_realistic_pic(case_tinydt, :none; save_dt = 0.5)))
end

@testset "run_continuum_reference: grid_arakawa and spline_galerkin guard" begin
    @test !isempty(methods(ParticleRemapping.run_continuum_reference))
    case = ParticleRemapping.realistic_pic_case(:two_stream; N = 100, nx = 16, dt = 0.05,
        tfinal = 0.5)
    r = ParticleRemapping.run_continuum_reference(case; solver = :grid_arakawa, nx = 16,
        nv = 32, dt = 0.05, save_dt = 0.25)
    @test r.status === :success
    @test r.solver === :grid_arakawa
    nf = length(r.t)
    @test nf == 3
    @test r.t ≈ [0.0, 0.25, 0.5]
    @test length(r.x_eval) == 16 && r.x_eval[1] == 0.0 && r.x_eval[end] < case.L
    @test length(r.v_eval) == 32 && r.v_eval[1] == -case.V && r.v_eval[end] == case.V
    @test r.f isa Array{Float32, 3}
    @test size(r.f) == (16, 32, nf)
    @test r.E isa Matrix{Float64}
    @test size(r.E) == (16, nf)
    @test all(isfinite, r.f) && all(isfinite, r.E)
    @test length(r.mass) == length(r.momentum) == length(r.energy_kin) ==
          length(r.energy_pot) == length(r.energy) == length(r.casimir_l2) ==
          length(r.entropy_boltzmann) == nf
    @test all(isfinite, r.mass) && all(isfinite, r.momentum) &&
          all(isfinite, r.energy) && all(isfinite, r.casimir_l2) &&
          all(isfinite, r.entropy_boltzmann)
    @test r.wall_seconds >= 0.0
    @test maximum(abs.(r.mass .- r.mass[1])) / abs(r.mass[1]) < 1e-6
    @test maximum(abs.(r.energy .- r.energy[1])) / abs(r.energy[1]) < 1e-6
    # Non-trivial continuum f, electric field E, L2 Casimir, and Boltzmann entropy checks
    hx_c = case.L / 16
    hv_c = 2.0 * case.V / (32 - 1)
    F0 = [Float64(case.f(xi, vj)) for xi in r.x_eval, vj in r.v_eval]
    @test maximum(r.f) > 0.0f0
    @test isapprox(sum(Float64, r.f[:, :, 1]) * hx_c * hv_c, r.mass[1]; rtol = 1e-5)
    @test sqrt(sum(abs2, r.E[:, 1])) > 0.1 && minimum(r.E[:, 1]) < 0.0 &&
          maximum(r.E[:, 1]) > 0.0
    @test maximum(abs, r.E[:, 1] .- (0.1 .* sin.(0.5 .* r.x_eval))) < 1e-2
    @test all(>(0.0), r.casimir_l2)
    @test isapprox(r.casimir_l2[1], 0.5 * hx_c * hv_c * sum(abs2, F0); rtol = 1e-12)
    @test maximum(abs.(r.casimir_l2 .- r.casimir_l2[1])) / r.casimir_l2[1] < 1e-2
    @test all(s -> isfinite(s) && s != 0.0, r.entropy_boltzmann)
    S0_ref = -hx_c * hv_c * sum(fij > 0.0 ? fij * log(fij) : 0.0 for fij in F0)
    @test isapprox(r.entropy_boltzmann[1], S0_ref; rtol = 1e-12)

    # Non-finite continuum step stops cleanly and excludes the failing frame
    f_blow(x, v) = 1e20 * case.f(x, v)
    case_blow = ParticleRemapping.RealisticPICCase(:two_stream, "Blow", case.L, case.V,
        case.k, case.gamma_analytic, f_blow, case.markers, 16, 0.05, 0.5, 0)
    r_blow = ParticleRemapping.run_continuum_reference(case_blow; solver = :grid_arakawa,
        nx = 16, nv = 32, dt = 0.05, save_dt = 0.25)
    @test r_blow.status === :failure
    @test length(r_blow.t) == 1
    @test all(isfinite, r_blow.f) && all(isfinite, r_blow.E) && all(isfinite, r_blow.energy)

    # :spline_galerkin runs if GalerkinMidpoint is defined, otherwise throws guarded ArgumentError
    if isdefined(VlasovMethods, :GalerkinMidpoint)
        rs = ParticleRemapping.run_continuum_reference(case; solver = :spline_galerkin,
            nx = 16, nv = 32, dt = 0.05, save_dt = 0.25)
        @test rs.status === :success
        @test size(rs.f) == (16, 32, length(rs.t))
        @test all(isfinite, rs.f) && all(isfinite, rs.E)
    else
        msg = shown(ArgumentError,
            () -> ParticleRemapping.run_continuum_reference(case;
                solver = :spline_galerkin, nx = 16, nv = 32, dt = 0.05, save_dt = 0.25))
        @test occursin(r"^ArgumentError: .*GalerkinMidpoint", msg)
    end

    # Guards
    @test occursin(
        r"^ArgumentError: run_continuum_reference: solver must be :grid_arakawa or :spline_galerkin",
        shown(ArgumentError, () -> ParticleRemapping.run_continuum_reference(case;
            solver = :bogus)))
    @test occursin(r"^ArgumentError: run_continuum_reference needs nx >= 4",
        shown(ArgumentError, () -> ParticleRemapping.run_continuum_reference(case;
            nx = 2)))
    @test occursin(r"^ArgumentError: run_continuum_reference needs nv >= 8",
        shown(ArgumentError, () -> ParticleRemapping.run_continuum_reference(case;
            nv = 4)))
    @test occursin(r"^ArgumentError: run_continuum_reference needs finite dt > 0",
        shown(ArgumentError, () -> ParticleRemapping.run_continuum_reference(case;
            dt = 0.0)))
    @test occursin(r"^ArgumentError: run_continuum_reference needs finite save_dt > 0",
        shown(ArgumentError, () -> ParticleRemapping.run_continuum_reference(case;
            save_dt = -0.1)))
    case_step_ov = ParticleRemapping.realistic_pic_case(:two_stream; N = 100, nx = 16,
        dt = 0.05, tfinal = 1e18)
    @test occursin(r"^ArgumentError: run_continuum_reference: total steps",
        shown(ArgumentError,
            () -> ParticleRemapping.run_continuum_reference(case_step_ov;
                solver = :grid_arakawa, nx = 16, nv = 32, dt = 0.05, save_dt = 1e14)))
end

@testset "run_realistic_pic: save_particles trajectory storage" begin
    case = ParticleRemapping.realistic_pic_case(:two_stream; N = 100, seed = 1234, nx = 8,
        dt = 0.05, tfinal = 0.5)
    trig = ParticleRemapping.FixedCadenceTrigger(5)

    # Default save_particles = false returns empty (0, 0) Float32 matrices
    r_off = ParticleRemapping.run_realistic_pic(case, :none; trigger = trig,
        save_dt = 0.25, n_hist_x = 8, n_hist_v = 16, track_cumulative_symp = false)
    @test r_off.status === :success
    @test r_off.particles_x isa Matrix{Float32} && size(r_off.particles_x) == (0, 0)
    @test r_off.particles_v isa Matrix{Float32} && size(r_off.particles_v) == (0, 0)
    @test r_off.particles_w isa Matrix{Float32} && size(r_off.particles_w) == (0, 0)

    # save_particles = true on both Symbol and AbstractRemap entry points
    for r in (
        ParticleRemapping.run_realistic_pic(case, :gauge; trigger = trig, save_dt = 0.25,
        n_hist_x = 8, n_hist_v = 16, symp_pairs = 2, save_particles = true),
        ParticleRemapping.run_realistic_pic(case, IdentityRemap(); trigger = trig,
        save_dt = 0.25, n_hist_x = 8, n_hist_v = 16, symp_pairs = 2,
        save_particles = true))
        @test r.status === :success
        nf = length(r.t)
        @test nf == 3
        @test r.particles_x isa Matrix{Float32} && size(r.particles_x) == (100, nf)
        @test r.particles_v isa Matrix{Float32} && size(r.particles_v) == (100, nf)
        @test r.particles_w isa Matrix{Float32} && size(r.particles_w) == (100, nf)
        @test all(isfinite, r.particles_x)
        @test all(isfinite, r.particles_v)
        @test all(isfinite, r.particles_w)
        @test all(x -> 0.0f0 <= x < case.L, r.particles_x)
        for j in 1:nf
            @test isapprox(sum(Float64, view(r.particles_w, :, j)), r.mass[1]; rtol = 1e-5)
        end
    end

    # Variable marker count remap pads trailing rows with NaN32
    r_drop = ParticleRemapping.run_realistic_pic(case, DropLast(); trigger = trig,
        save_dt = 0.25, n_hist_x = 8, n_hist_v = 16, symp_pairs = 2,
        track_cumulative_symp = false, save_particles = true)
    @test r_drop.status === :success
    @test size(r_drop.particles_x) == (100, 3)
    @test all(isfinite, view(r_drop.particles_x, :, 1))
    @test all(isfinite, view(r_drop.particles_x, 1:99, 2)) &&
          isnan(r_drop.particles_x[100, 2])
    @test all(isfinite, view(r_drop.particles_x, 1:98, 3)) &&
          all(isnan, view(r_drop.particles_x, 99:100, 3))

    # ConservativeFEProjection and M4PrimeGridResample run cleanly in run_realistic_pic with save_particles = true
    for key in (:fe_projection, :grid_m4prime)
        r_ref = ParticleRemapping.run_realistic_pic(case, key; trigger = trig,
            save_dt = 0.25, n_hist_x = 8, n_hist_v = 16, symp_pairs = 2,
            save_particles = true)
        @test r_ref.status === :success
        @test length(r_ref.remaps) == 2
        @test maximum(r_ref.rel_mass) < 1e-12
        @test all(isfinite, r_ref.symp_cumulative)
        @test size(r_ref.particles_w) == (100, length(r_ref.t))
    end

    # Symplectic methods (:gauge, :sliced, :projection, :nonseparable) preserve
    # open-loop symplecticity, mass, energy, and box bounds
    for key in (:gauge, :sliced, :projection, :nonseparable)
        r_symp = ParticleRemapping.run_realistic_pic(case, key; trigger = trig,
            save_dt = 0.25, n_hist_x = 8, n_hist_v = 16, symp_pairs = 2,
            track_cumulative_symp = false)
        @test r_symp.status === :success
        @test length(r_symp.remaps) == 2
        @test maximum(r_symp.rel_mass) < 1e-12
        @test maximum(r_symp.rel_energy) < 1e-2
        @test all(rm -> rm.outside_after == 0, r_symp.remaps)
        @test all(rm -> isfinite(rm.symp_open_loop) && rm.symp_open_loop < 1e-8,
            r_symp.remaps)
    end
end
