using ParticleRemapping
using Test

# Rows of `run_case` and of `run_pic`, built in the test with their fields. The defaults
# make a passing row of the gauge rezoning, with the cell-count `rstd` and the largest `|v|`
# that it gives on `wave_case(; N = 144, T = 5)`.

function evenness(rstd, support_rstd)
    (; empty = 43, rstd, support_cells = 60, support_empty = 0,
        support_rstd, window = (; empty = 43, rstd))
end
function outside(count)
    (; count, weight_share = count == 0 ? 0.0 : 0.01, max_v = 2.2187, nonfinite = 0)
end
function measures(rstd, support_rstd, count)
    (; evenness = evenness(rstd, support_rstd),
        outside = outside(count), representation = 0.1, charge_noise = 0.01,
        weights = (; min = 1e-4, max = 1e-2, ratio = 100.0, small_share = 0.0))
end
function conservation(weight, momentum)
    (; weight, momentum, kinetic_energy = 1e-3, charge = 0.01,
        current = 0.01)
end

function case_row(; label = "gauge", family = :W, N = 144, status = :success,
        error_class = nothing, rstd = (1.0455, 1.0174), support_rstd = (0.4171, 0.4000),
        count = 0, weight = 1e-15, momentum = 1e-15, solver = (
            missing, missing, missing, 1.0),
        max_dx = 0.1, max_dv = 0.1, kinetic_energy_change = 1e-3)
    failed = status === :failure
    (; label, family, parameters = (; N), N, variant = :positive, status, error_class,
        error_message = failed ? "a message" : nothing, time = 0.01, julia = "1.13",
        package = "0.1.0", before = measures(rstd[1], support_rstd[1], 0),
        after = failed ? nothing : measures(rstd[2], support_rstd[2], count),
        conservation = failed ? nothing : conservation(weight, momentum),
        report = failed ? nothing : (;),
        displacement = failed ? nothing :
                       (; max_dx, max_dv, max_weight_change = 0.1, kinetic_energy_change),
        solver = failed ? nothing :
                 NamedTuple{(:code, :iterations, :objective_ratio, :tau)}(solver))
end

classes(r) = [x.class for x in r]

const W144 = wave_case(; N = 144, T = 5)
const E144 = lattice_case(; N = 144)

@testset "the three constants and the exports" begin
    @test FAILURE_LIMITS == (fit_ratio = 0.5, conservation = 1e-10, displacement = 1.0,
        kinetic_energy = 1e-2, growth = 0.1, growth_floor = 0.05,
        windows = (P1 = (12.0, 25.0), P2 = (5.0, 17.5)))
    @test FAILURE_KEEPS == (
        weight = (:projection, :nonseparable, :spline, :gauge, :sliced, :grid_lumped,
            :grid_exact),
        momentum = (:projection, :nonseparable, :spline, :gauge, :transport, :sliced))
    @test FAILURE_CLASSES == (:throws, :nonfinite, :outside, :weight, :momentum, :fit,
        :evenness, :harm, :growth)
    for name in (:failure_reasons, :failure_class, :FAILURE_LIMITS, :FAILURE_KEEPS,
        :FAILURE_CLASSES)
        @test Base.isexported(ParticleRemapping, name)
    end
end

@testset "a passing row" begin
    r = failure_reasons(case_row(), W144)
    @test r isa Vector
    @test isempty(r)
    @test failure_class(case_row(), W144) === :pass
end

@testset "a failed row" begin
    for class in ("DomainError", "SingularException")
        row = case_row(; status = :failure, error_class = class)
        r = failure_reasons(row, W144)
        @test classes(r) == [:throws]
        @test occursin(class, r[1].detail)
        @test r[1].detail isa String
        @test failure_class(row, W144) === :throws
    end
    row = case_row(; status = :failure, error_class = "NonFiniteResult")
    @test classes(failure_reasons(row, W144)) == [:nonfinite]
    @test failure_class(row, W144) === :nonfinite
end

@testset "markers outside the box and the order of the classes" begin
    @test isempty(failure_reasons(case_row(; count = 0), W144))
    r = failure_reasons(case_row(; count = 1), W144)
    @test classes(r) == [:outside]
    @test occursin("1", r[1].detail)
    row = case_row(; label = "projection", count = 26, rstd = (1.0455, 1.2186),
        solver = ("MAXITERS", 20, 0.174063, missing))
    @test classes(failure_reasons(row, W144)) == [:outside, :evenness]
    @test failure_class(row, W144) === :outside
end

@testset "conservation where the construction keeps it" begin
    for label in ("gauge", "transport", "grid_lumped")
        @test isempty(failure_reasons(case_row(; label, weight = 1e-10, momentum = 1e-10),
            W144))
    end
    @test classes(failure_reasons(
        case_row(; label = "gauge", weight = 1e-9, momentum = 1e-9),
        W144)) == [:weight, :momentum]
    # the transport keeps no total weight (0.29 on W(144, 5))
    @test isempty(failure_reasons(case_row(; label = "transport", weight = 0.29), W144))
    @test classes(failure_reasons(case_row(; label = "transport", momentum = 1e-9), W144)) ==
          [:momentum]
    # the reference keeps no total momentum
    @test isempty(failure_reasons(case_row(; label = "grid_lumped", momentum = 0.29), W144))
    @test classes(failure_reasons(case_row(; label = "grid_lumped", weight = 1e-9), W144)) ==
          [:weight]
    # an unknown label keeps nothing unless the caller says so
    row = case_row(; label = "MyRemap", weight = 0.5)
    @test isempty(failure_reasons(row, W144))
    keeps = (weight = true, momentum = true)
    @test classes(failure_reasons(row, W144; keeps)) == [:weight]
    @test failure_class(row, W144; keeps) === :weight
    @test failure_class(row, W144) === :pass
end

@testset "the end of a fit and of the homotopy" begin
    fit(solver) = classes(failure_reasons(case_row(; label = "projection", solver), W144))
    @test fit(("SUCCESS", 20, 0.9, missing)) == []
    @test fit(("MAXITERS", 20, 0.5, missing)) == []
    @test fit(("MAXITERS", 20, 0.51, missing)) == [:fit]
    @test fit(("STALLED", 3, 0.7, missing)) == [:fit]
    @test fit(("LINESEARCH_FAILED", 1, 0.998, missing)) == [:fit]
    @test fit((missing, missing, missing, 1.0)) == []
    # the gauge rezoning stops at τ = 0.760938 on W(144, 1.25), seed 4
    @test fit((missing, missing, missing, 0.760938)) == [:fit]
    @test fit((missing, missing, missing, missing)) == []
end

@testset "the evenness on the box" begin
    even(rstd, support_rstd = (0.4171, 0.4171)) = classes(failure_reasons(
        case_row(; rstd, support_rstd), W144))
    @test even((1.0455, 1.0455)) == []
    @test even((1.0455, 1.0456)) == [:evenness]
    @test even((1.0455, 1.0174), (0.4171, 0.6000)) == []
    # a NaN comparison is false: it passes the rule it reaches
    @test even((1.0455, NaN)) == []
end

@testset "do no harm on family E" begin
    # one lattice spacing: 2π/12 = 0.5236 in x, 8/12 = 0.6667 in v
    harm(; kw...) = classes(failure_reasons(case_row(; family = :E, kw...), E144))
    @test harm(; max_dx = 0.52) == []
    @test harm(; max_dx = 0.53) == [:harm]
    @test harm(; max_dv = 0.66) == []
    @test harm(; max_dv = 0.67) == [:harm]
    @test harm(; kinetic_energy_change = 0.0096) == []
    @test harm(; kinetic_energy_change = -0.0101) == [:harm]
    # a value equal to its limit passes
    @test harm(; max_dx = 2π / 12, max_dv = 8 / 12, kinetic_energy_change = 0.01) == []
    @test harm(; max_dx = 0.53, max_dv = 0.67, kinetic_energy_change = 0.02) == [:harm]
    w = case_row(; max_dx = 3.0, max_dv = 9.0, kinetic_energy_change = 1.2)
    @test isempty(failure_reasons(w, W144))
end

# Rows of `run_pic`: the defaults are those of a passing run of P1 whose rate equals the rate of
# the run without remaps, 0.25, on t = 0, 0.1, …, 40.

const TS = collect((0:400) .* 0.1)
grows(r; t = TS) = 1e-8 .* exp.(2r .* t)

function pic_remap(step; count = 0, push = 0, weight = 1e-16, momentum = 1e-16)
    (; step, time = 0.01, W_before = 1.0, W_after = 1.0, outside_push = outside(push),
        outside = outside(count), conservation = conservation(weight, momentum),
        weights = (; min = 1e-4, max = 1e-2, ratio = 100.0, small_share = 0.0), info = (;))
end

function pic_row(;
        label = "sliced", family = :P1, status = :success, error_class = nothing,
        failed_at = nothing, t = TS, W = grows(0.25), W_reference = grows(0.25),
        remaps = [pic_remap(k) for k in (40, 80, 120)])
    (; label, family, parameters = (;), N = 900, R = 40, steps = 400, variant = :positive,
        status, error_class, error_message = status === :failure ? "a message" : nothing,
        failed_at, t, W, rate = 0.25, W_reference, rate_reference = 0.25,
        charge_noise = 1e-3, charge_deviation = zeros(length(t)), max_v = 5.0, remaps,
        time_push = 1.0, time_remap = 1.0, julia = "1.13", package = "0.1.0",
        vlasovmethods = "0.5.1")
end

const P1 = two_stream_case()
const P1S = two_stream_case(; loader = :sample, N = 900, seed = 1)

@testset "the growth on the window of the family" begin
    @test isempty(failure_reasons(pic_row(), P1))
    r = failure_reasons(pic_row(; W = grows(0.2)), P1)
    @test classes(r) == [:growth]
    @test occursin("0.2", r[1].detail)
    @test isempty(failure_reasons(pic_row(; W = grows(0.23)), P1))
    # equal to the reference for t ≥ 12, decaying at the rate 1 before (the rate 0.25 on
    # (12, 25), 0.187173 on (10, 25))
    late = [t >= 12 ? 1e-8 * exp(0.5t) : 1e-8 * exp(0.5 * 12) * exp(-2 * (t - 12))
            for t in TS]
    @test isempty(failure_reasons(pic_row(; W = late), P1))
    # the run without remaps of the sample does not grow
    @test isempty(failure_reasons(pic_row(; W = grows(0.1), W_reference = grows(-0.017)),
        P1S))
    # a history that ends exactly at the end of the window is fitted; one that ends before it is
    # not judged
    t25 = collect((0:250) .* 0.1)
    @test t25[end] == 25.0
    @test classes(failure_reasons(
        pic_row(; t = t25, W = grows(0.2; t = t25), W_reference = grows(0.25; t = t25)),
        P1)) == [:growth]
    t20 = collect((0:200) .* 0.1)
    @test isempty(failure_reasons(
        pic_row(; t = t20, W = grows(0.2; t = t20), W_reference = grows(0.25; t = t20)), P1))
    # the window holds its first time: on P2's window (5, 17.5), t[51] = 50 dt = 5.0 exactly,
    # and a spike of W there changes the rate (a case of the family P2 built in the test)
    p2 = StandardCase(:P2, (; dt = 0.1), Markers([0.0], [0.0], [1.0]), 2π / 0.3, 8.0,
        (x, v) -> 1.0, (x, v) -> 1.0, :wave)
    @test TS[51] == 5.0
    spike = grows(0.25)
    spike[51] *= 1e10  # the rate 0.206 on (5, 17.5) with t = 5, 0.25 without it
    @test classes(failure_reasons(pic_row(; family = :P2, W = spike), p2)) == [:growth]
    # a run without remaps that grows below the floor 0.05 has no growth rule either
    @test isempty(failure_reasons(pic_row(; W = grows(0.1), W_reference = grows(0.03)),
        P1S))
    @test classes(failure_reasons(pic_row(; W = grows(0.1), W_reference = grows(0.06)),
        P1S)) == [:growth]
    # the run without remaps itself
    none = pic_row(; label = "none", W_reference = nothing, remaps = NamedTuple[])
    @test isempty(failure_reasons(none, P1))
end

@testset "outside the box, conservation and failures of a run" begin
    row = pic_row(; remaps = [pic_remap(40), pic_remap(80), pic_remap(120; count = 300)])
    r = failure_reasons(row, P1)
    @test classes(r) == [:outside]
    @test occursin("300", r[1].detail)
    @test isempty(failure_reasons(
        pic_row(; remaps = [pic_remap(k; push = 10) for k in (40, 80, 120)]), P1))
    # the changes of a run of P2 with the reference, which keeps no total momentum
    ref = pic_row(; label = "grid_lumped",
        remaps = [pic_remap(40; momentum = 2.8e-4, weight = 1.7e-16)])
    @test isempty(failure_reasons(ref, P1))
    @test classes(failure_reasons(
        pic_row(; label = "gauge", remaps = [pic_remap(40), pic_remap(80; weight = 1e-9)]),
        P1)) == [:weight]
    @test classes(failure_reasons(
        pic_row(; label = "gauge", remaps = [pic_remap(40; momentum = 1e-9)]), P1)) ==
          [:momentum]
    @test isempty(failure_reasons(
        pic_row(; label = "gauge", remaps = [pic_remap(40; weight = 1e-10, momentum = 1e-10)]),
        P1))
    # the caller's keeps
    @test classes(failure_reasons(
        pic_row(; label = "MyRemap", remaps = [pic_remap(40; weight = 1e-9)]), P1;
        keeps = (weight = true, momentum = false))) == [:weight]
    field = pic_row(; status = :failure, error_class = "NonFiniteField", failed_at = 120,
        W = grows(0.2)[1:121], t = TS[1:121])
    @test classes(failure_reasons(field, P1)) == [:nonfinite]
    result = pic_row(; status = :failure, error_class = "NonFiniteResult", failed_at = 40)
    @test classes(failure_reasons(result, P1)) == [:nonfinite]
    thrown = pic_row(; status = :failure, error_class = "DomainError", failed_at = 80,
        W = grows(0.2)[1:81], t = TS[1:81],
        remaps = [pic_remap(40; count = 5)])
    r = failure_reasons(thrown, P1)
    @test classes(r) == [:throws]
    @test occursin("DomainError", r[1].detail) && occursin("80", r[1].detail)
    @test failure_class(thrown, P1) === :throws
    @test failure_class(row, P1) === :outside
end
