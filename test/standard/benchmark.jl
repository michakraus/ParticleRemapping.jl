using ParticleRemapping
using VlasovMethods
using LinearAlgebra: rank
using Test

# The benchmark script, included into a module of its own: its `main` runs only as the program.
module BenchmarkScript
include(joinpath(@__DIR__, "..", "..", "scripts", "standard", "benchmark.jl"))
end
const B = BenchmarkScript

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

# The fields of a line of a CSV table: split at the commas outside quotes, with `""` in a quoted
# field for one quote.
function csv_fields(line)
    fields, field, quoted = String[], IOBuffer(), false
    chars = collect(line)
    i = 1
    while i <= length(chars)
        c = chars[i]
        if quoted && c == '"' && i < length(chars) && chars[i + 1] == '"'
            print(field, '"')
            i += 1
        elseif c == '"'
            quoted = !quoted
        elseif c == ',' && !quoted
            push!(fields, String(take!(field)))
        else
            print(field, c)
        end
        i += 1
    end
    push!(fields, String(take!(field)))
    fields
end

const DENSITY_KEYS = (:projection, :nonseparable, :transport, :grid_exact)

@testset "the counts of the plan" begin
    @test length(B.benchmark_plan(:W)) == 6587
    @test length(B.benchmark_plan(:C)) == 240
    @test length(B.benchmark_plan(:E)) == 32
    @test length(B.benchmark_plan(:S)) == 454
    @test length(B.benchmark_plan(:P)) == 71
    w576 = B.benchmark_plan(:W; N = 576)
    @test length(w576) == 1547
    @test all(e -> e.case.N == 576, w576)
    # the spline at 576 runs at seed 0 and V = 3 only, once per rung
    sp = filter(e -> e.key === :spline, w576)
    @test length(sp) == 7
    @test all(e -> e.case.seed == 0 && e.case.V == 3.0, sp)
    fast = B.benchmark_plan(:W; subset = :fast)
    @test length(fast) == 22
    @test !any(e -> e.key === :spline, fast)
    @test all(e -> e.case.N == 144 && e.case.seed == 0 && e.case.V == 3.0, fast)
    @test sort(unique(e.case.T for e in fast)) == [0.0, 5.0]
    cost = B.benchmark_plan(:W; subset = :cost)
    @test length(cost) == 63
    @test all(e -> e.variant === :positive && e.warmup, cost)
    @test count(e -> e.key === :spline && e.case.N == 576, cost) == 1
    # the variants: both where a key reads a density on W and C, :positive everywhere else
    for (family, plan) in ((:W, fast), (:C, B.benchmark_plan(:C)),
        (:E, B.benchmark_plan(:E)), (:S, B.benchmark_plan(:S)), (:P, B.benchmark_plan(:P)))
        for e in plan
            @test e.family === family
            if e.key in DENSITY_KEYS && family in (:W, :C)
                @test e.variant in (:positive, :represented)
            else
                @test e.variant === :positive
            end
        end
    end
    @test count(e -> e.variant === :represented, fast) == 8
    # S: 60 cases, the spline at 576 once per case at seed 0 and the default box
    s = B.benchmark_plan(:S)
    @test length(unique(e.case for e in s)) == 60
    s576 = filter(e -> e.key === :spline && e.case.N == 576, s)
    @test length(s576) == 4
    # P: the remap intervals and the spline at 900 markers only
    p = B.benchmark_plan(:P)
    @test all(e -> e.R == (e.case.name === :P1 ? 40 : 50), p)
    @test all(e -> e.case.N == 900, filter(e -> e.key === :spline, p))
    msg = "benchmark_plan needs a family of (:W, :C, :E, :S, :P) and a subset of " *
          "(:full, :fast, :cost), where :fast and :cost hold the family :W only; got family " *
          ":X, subset :full"
    @test shown(ArgumentError, () -> B.benchmark_plan(:X)) == "ArgumentError: " * msg
    msg = "benchmark_plan needs a family of (:W, :C, :E, :S, :P) and a subset of " *
          "(:full, :fast, :cost), where :fast and :cost hold the family :W only; got family " *
          ":C, subset :fast"
    @test shown(ArgumentError, () -> B.benchmark_plan(:C; subset = :fast)) ==
          "ArgumentError: " * msg
end

# A counter of the calls of `case_reference`, passed to `benchmark_rows`.
const REFERENCE_CALLS = Ref(0)
counted_reference(case, variant) = (REFERENCE_CALLS[] += 1; case_reference(case, variant))

@testset "one reference per case and variant" begin
    case = (; N = 144, T = 5.0, seed = 0, V = 3.0)
    plan = [(; family = :W, key, variant = :positive, case, R = nothing, warmup = false)
            for key in (:gauge, :transport, :grid_lumped)]
    REFERENCE_CALLS[] = 0
    rows = B.benchmark_rows(plan; reference_function = counted_reference)
    @test REFERENCE_CALLS[] == 1
    @test length(rows) == 3
    w = wave_case(; N = 144, T = 5)
    noise = case_charge_noise(w, w.markers, :positive)
    for r in rows
        @test r.row.before.charge_noise == noise
        @test r.class === failure_class(r.row, w)
    end
end

@testset "the fast subset end to end" begin
    rows = B.benchmark_rows(B.benchmark_plan(:W; subset = :fast))
    @test length(rows) == 22
    @test !any(r -> r.key === :spline, rows)
    for r in rows
        T = r.case.T
        if r.variant === :positive
            if r.key in (:projection, :nonseparable, :sliced)
                # the target density f_h^a of the fits and the sliced map's target box at the
                # markers' largest |v| keep every marker inside the box; the class is not
                # pinned, because the non-separable fit at T = 0 ends near the fit limit
                @test r.row.status === :success
                @test r.row.status === :success && r.row.after.outside.count == 0
                @test r.class !== :outside
            elseif r.key === :gauge && T == 0.0
                # the Schur step is singular to round-off here (rank G = 24 of 32, tested
                # below), so the class depends on the platform's LU kernel (K35)
                @test r.class in (:pass, :throws)
                r.class === :throws &&
                    @test occursin("SingularException", r.reasons[1].detail)
            else
                @test r.key in (:gauge, :transport, :grid_lumped, :grid_exact)
                @test r.class === :pass
            end
        else
            if r.key in (:projection, :nonseparable)
                @test r.class === :throws
                @test occursin("DomainError", r.reasons[1].detail)
            else
                @test r.key in (:transport, :grid_exact)
                @test r.class === :pass
            end
        end
        @test r.class === failure_class(r.row, wave_case(; N = 144, T))
        @test r.hole_weight === missing
    end
    dir = mktempdir()
    B.write_benchmark(dir, rows; subset = :fast)
    @test sort(readdir(dir)) == ["W.csv", "failure_map.csv", "summary.csv", "tb.csv"]
    lines = readlines(joinpath(dir, "W.csv"))
    @test length(lines) == 24
    first_line = r"^# benchmark [0-9]{4}-[0-9]{2}-[0-9]{2} julia (\S+) ParticleRemapping (\S+) VlasovMethods (\S+) subset fast$"
    m = match(first_line, lines[1])
    @test m !== nothing
    @test m.captures == [string(VERSION), string(pkgversion(ParticleRemapping)),
        string(pkgversion(VlasovMethods))]
    @test lines[2] == join(B.CASE_COLUMNS, ",")
    header = split(lines[2], ",")
    @test header ==
          split(
        "family,key,variant,N,T,k,seed,V,deformed,name,status,class,reasons,outside," *
        "max_v,weight_share,weight,momentum,kinetic_energy,rstd_before,rstd_after," *
        "empty_before,empty_after,support_rstd_before,support_rstd_after," *
        "window_rstd_before,window_rstd_after,window_empty_before,window_empty_after," *
        "representation_before,representation_after,charge_noise_before," *
        "charge_noise_after,code,iterations,objective_ratio,tau,max_dx,max_dv," *
        "max_weight_change,kinetic_energy_change,hole_weight,time",
        ",")
    icls = findfirst(==("class"), header)
    for line in lines[3:end]
        fields = csv_fields(line)
        @test length(fields) == length(header)
        @test fields[icls] == "pass" || Symbol(fields[icls]) in FAILURE_CLASSES
    end
    # the represented projection and non-separable stages failed, and the gauge rezoning at
    # T = 0 where its LU kernel throws: their measures after the remap are empty fields
    iout = findfirst(==("outside"), header)
    failed = [csv_fields(l) for l in lines[3:end]
              if csv_fields(l)[icls] == "throws"]
    gauge_throws = count(
        r -> r.key === :gauge && r.case.T == 0.0 && r.class === :throws, rows)
    @test length(failed) == 4 + gauge_throws
    @test all(f -> f[iout] == "", failed)
    tb = B.tb_table(rows)
    @test length(tb) == 1
    @test tb[1].V == 3.0 && tb[1].seeds == "0"
    @test [x.T for x in tb[1].rungs] == [0.0, 5.0]
    # each rung lists the keys of TB_KEYS whose row does not pass, and T_b is the largest rung
    # that lists none; the classes of these rows are not pinned, so neither is T_b
    for x in tb[1].rungs
        @test Set(first.(x.failing)) ==
              Set(r.key
        for r in rows
        if r.variant === :positive && r.case.T == x.T && r.key in B.TB_KEYS &&
               r.class !== :pass)
    end
    passing = findlast(x -> isempty(x.failing), tb[1].rungs)
    @test tb[1].T_b === (passing === nothing ? nothing : tb[1].rungs[passing].T)
    # one failure-map entry per key and variant, for the seed set [0]
    fm = B.failure_map_table(rows)
    @test length(fm) == 11
    @test all(x -> x.seeds == "0", fm)
    @test length(readlines(joinpath(dir, "failure_map.csv"))) == 13
    summary = readlines(joinpath(dir, "summary.csv"))
    @test length(summary) == 24
    @test summary[1] == lines[1]
    sheader = split(summary[2], ",")
    @test !("seed" in sheader)
    iruns = findfirst(==("runs"), sheader)
    @test all(l -> csv_fields(l)[iruns] == "1", summary[3:end])
    @test readlines(joinpath(dir, "tb.csv"))[1] == lines[1]
    @test readlines(joinpath(dir, "failure_map.csv"))[1] == lines[1]
    # the gauge rezoning at T = 5 has a constraint matrix of full rank: it passes on each
    # platform of CI
    @test only(filter(r -> r.key === :gauge && r.case.T == 5.0, rows)).class === :pass
end

@testset "the gauge rezoning's constraints on W(144) at T = 0 and 5" begin
    # At T = 0, seed 0, four of the twelve marker columns sit on nodes of the grid, so the
    # constraint matrix at μ = 0 has rank 24 of 32 and the Schur step is singular to round-off;
    # at T = 5 it has full rank (K35).
    for (T, r) in ((0.0, 24), (5.0, 32))
        case = wave_case(; N = 144, T)
        method = ParticleRemapping.case_method(:gauge, case; variant = :positive)
        prob = Remapping.GaugeRezoningProblem(method, case.markers)
        _, G = Remapping.gauge_constraints(prob, zeros(length(case.markers)))
        @test size(G) == (32, 144)
        @test rank(Matrix(G)) == r
    end
end

@testset "every remap destroys the growth of P1" begin
    case = (; name = :P1, loader = :lattice, N = 900)
    plan = [(; family = :P, key, variant = :positive, case, R = 40, warmup = false)
            for key in (:grid_lumped, :gauge, :sliced)]
    rows = B.benchmark_rows(plan)
    for r in rows
        @test r.row.status === :success
        @test :growth in [x.class for x in r.reasons]
    end
    @test [r.class for r in rows] == [:growth, :outside, :outside]
    dir = mktempdir()
    B.write_benchmark(dir, rows; subset = :full)
    @test sort(readdir(dir)) == ["P.csv", "summary.csv"]
    lines = readlines(joinpath(dir, "P.csv"))
    @test length(lines) == 5
    @test lines[2] ==
          "family,key,loader,N,seed,V,R,status,class,reasons,failed_at,rate," *
          "rate_reference,rate_window,rate_window_reference,outside_first," *
          "outside_max,max_v,weight_max,momentum_max,charge_deviation_max," *
          "time_push,time_remap"
    header = split(lines[2], ",")
    iref = findfirst(==("rate_window_reference"), header)
    for line in lines[3:end]
        @test isapprox(parse(Float64, csv_fields(line)[iref]), 0.2592499317;
            rtol = 0.02)
    end
    # the counts of the markers outside the box, after the first remap and at most
    ifirst = findfirst(==("outside_first"), header)
    imax = findfirst(==("outside_max"), header)
    for (r, line) in zip(rows, lines[3:end])
        counts = [x.outside.count for x in r.row.remaps]
        @test csv_fields(line)[ifirst] == string(counts[1])
        @test csv_fields(line)[imax] == string(maximum(counts))
    end
    # the summary of P reads the largest count as `outside`
    summary = readlines(joinpath(dir, "summary.csv"))
    @test length(summary) == 5
    sheader = split(summary[2], ",")
    for (r, line) in zip(rows, summary[3:end])
        @test csv_fields(line)[findfirst(==("outside"), sheader)] ==
              string(maximum(x.outside.count for x in r.row.remaps))
        @test csv_fields(line)[findfirst(==("R"), sheader)] == "40"
    end
end

@testset "a run of P2 remaps every R = 50 steps" begin
    plan = [(; family = :P, key = :grid_lumped, variant = :positive,
        case = (; name = :P2, N = 2500, seed = 1234), R = 50, warmup = false)]
    r = only(B.benchmark_rows(plan))
    @test r.row.R == 50
    @test [x.step for x in r.row.remaps] == [50, 100, 150, 200, 250]
end

# W rows built in the test: the fields that the summaries read.
function built(key, T, seed, class, strength)
    (; family = :W, key, variant = :positive, case = (; N = 144, T, seed, V = 3.0),
        R = nothing, warmup = false, V = 3.0,
        row = (; before = (; evenness = (; support_rstd = strength))), class,
        reasons = NamedTuple[], hole_weight = missing)
end

@testset "the summaries on rows built in the test" begin
    rungs = STANDARD_LADDERS.W.T
    strength = Dict(0.0 => 0.05, 1.25 => 0.30, 2.5 => 0.20, 5.0 => 0.35, 10.0 => 0.40,
        15.0 => 0.45, 25.0 => 0.50)
    rows = NamedTuple[]
    for T in rungs, seed in 0:4

        for key in (:gauge, :nonseparable, :transport, :sliced)
            push!(rows, built(key, T, seed, :pass, strength[T]))
        end
        push!(rows, built(
            :projection, T, seed, T in (1.25, 2.5) ? :fit : :pass, strength[T]))
        push!(rows, built(:spline, T, seed, :outside, strength[T]))
    end
    fm = B.failure_map_table(rows)
    for seeds in ("0", "0:4")
        e = only(filter(x -> x.key === :projection && x.seeds == seeds, fm))
        @test e.rung == 2.5
        @test e.strength ≈ 0.20
        @test e.class === :fit
        e = only(filter(x -> x.key === :gauge && x.seeds == seeds, fm))
        @test e.rung === nothing
        @test e.class === :pass
        e = only(filter(x -> x.key === :spline && x.seeds == seeds, fm))
        @test e.rung == 0.0
        @test e.class === :outside
    end
    tb = B.tb_table(rows)
    @test [x.seeds for x in tb] == ["0", "0:4"]
    for x in tb
        @test x.T_b == 25.0
        failing = Dict(r.T => r.failing for r in x.rungs)
        @test failing[1.25] == [:projection => :fit]
        @test failing[2.5] == [:projection => :fit]
        @test all(isempty(failing[T]) for T in rungs if !(T in (1.25, 2.5)))
    end
    # a rung where a seed of the set did not run is left out of that set: without the spline's
    # T = 0 at seed 4, its first failure on 0:4 is the next weakest rung, 2.5
    partial = filter(r -> !(r.key === :spline && r.case.T == 0.0 && r.case.seed == 4), rows)
    fm = B.failure_map_table(partial)
    @test only(filter(x -> x.key === :spline && x.seeds == "0:4", fm)).rung == 2.5
    @test only(filter(x -> x.key === :spline && x.seeds == "0", fm)).rung == 0.0
    # a key that did not run at a rung keeps the rung from T_b
    partial = filter(r -> !(r.key === :sliced && r.case.T == 25.0 && r.case.seed == 3), rows)
    tb = Dict(x.seeds => x for x in B.tb_table(partial))
    @test tb["0"].T_b == 25.0
    @test tb["0:4"].T_b == 15.0
    @test only(filter(r -> r.T == 25.0, tb["0:4"].rungs)).failing == [:sliced => :missing]
    # only the seed set that ran: one seed gives the set [0] alone
    @test [x.seeds for x in B.tb_table(filter(r -> r.case.seed == 0, rows))] == ["0"]
    @test Set(x.seeds for x in B.failure_map_table(filter(r -> r.case.seed == 0, rows))) ==
          Set(["0"])
    # the strength of a rung is the mean over the seeds of the set: at seed 0 the rung 1.25 is
    # the weaker (0.10 against 0.30), over 0:4 the rung 2.5 (0.22 against 0.42)
    seeded = Dict((1.25, 0) => 0.10, (2.5, 0) => 0.30)
    rows = NamedTuple[built(:projection, T, seed, T in (1.25, 2.5) ? :fit : :pass,
                          get(seeded, (T, seed), T == 1.25 ? 0.5 : T == 2.5 ? 0.2 : 0.6))
                      for T in rungs for seed in 0:4]
    fm = Dict(x.seeds => x for x in B.failure_map_table(rows))
    @test fm["0"].rung == 1.25 && fm["0"].strength ≈ 0.10
    @test fm["0:4"].rung == 2.5 && fm["0:4"].strength ≈ 0.22
end

@testset "the failure map of C and E" begin
    c(key, k, seed, class) = (; family = :C, key, variant = :positive,
        case = (; k, seed, N = 400), R = nothing, warmup = false, V = 1.0, row = nothing,
        class, reasons = NamedTuple[], hole_weight = missing)
    rows = NamedTuple[c(:gauge, k, seed, k == 4 && seed == 506 ? :outside : :pass)
                      for k in (1, 2, 4, 8) for seed in 505:509]
    append!(rows, [c(:transport, k, seed, :pass) for k in (1, 2, 4, 8) for seed in 505:509])
    # a key that fails at two orders: the first, k = 2, is its entry
    append!(rows,
        [c(:sliced, k, seed, k in (2, 8) && seed == 507 ? :outside : :pass)
         for k in (1, 2, 4, 8) for seed in 505:509])
    push!(rows,
        (; family = :E, key = :sliced, variant = :positive,
            case = (; N = 144, deformed = true), R = nothing, warmup = false, V = 4.0,
            row = nothing, class = :harm, reasons = NamedTuple[], hole_weight = missing))
    fm = B.failure_map_table(rows)
    @test length(fm) == 4
    @test only(filter(x -> x.family === :C && x.key === :sliced, fm)).rung == 2
    gauge = only(filter(x -> x.key === :gauge, fm))
    @test gauge.family === :C && gauge.rung == 4 && gauge.class === :outside
    @test gauge.seeds == "505 506 507 508 509"
    transport = only(filter(x -> x.key === :transport, fm))
    @test transport.rung === nothing && transport.class === :pass
    e = only(filter(x -> x.family === :E, fm))
    @test e.class === :harm && e.case == "N=144 deformed=true" && e.seeds == ""
end

@testset "the weight in the holes of C" begin
    case = hole_case(; k = 2, seed = 505)
    # one marker in each cell of the 2 × 2 checkerboard, one beyond |v| = 1 and one at v = 1 in
    # the hole above x = −0.5; x is periodic on [−1, 1), so x = 1.5 lies at −0.5 (no hole),
    # x = −1.5 at 0.5 (a hole) and x = 1 at −1 (no hole), where the clamped cell indices of the
    # unwrapped x name a hole for all three
    mk = Markers([-0.5, 0.5, -0.5, 0.5, -0.5, -0.5, 1.5, -1.5, 1.0],
        [-0.5, -0.5, 0.5, 0.5, 1.5, 1.0, -0.5, -0.5, -0.5],
        [1.0, 2.0, 4.0, 8.0, 16.0, 256.0, 32.0, 64.0, 128.0])
    @test B.hole_weight(case, mk) == 2.0 + 4.0 + 256.0 + 64.0
    k4 = hole_case(; k = 4, seed = 506)
    mk = Markers([-0.75, -0.25, 0.75, 0.99], [-0.75, -0.75, 0.25, 0.99], [
        1.0, 2.0, 4.0, 8.0])
    @test B.hole_weight(k4, mk) == 2.0 + 4.0
    plan = [(; family = :C, key, variant,
                case = (; k = 2, seed = 505, N = 400), R = nothing,
                warmup = false)
            for (key, variant) in ((:grid_exact, :represented), (:grid_exact, :positive),
        (:nonseparable, :represented))]
    rows = B.benchmark_rows(plan)
    # the exact reference of the represented density puts no weight in the holes, that of the
    # positive density half the weight of the box
    @test rows[1].hole_weight == 0.0
    @test isapprox(rows[2].hole_weight, 0.5; rtol = 1e-12)
    @test rows[3].class === :throws
    @test rows[3].hole_weight === missing
end

@testset "the summary folds the seeds" begin
    plan = [(; family = :W, key, variant = :positive,
                case = (; N = 16, T = 0.0, seed, V = 3.0),
                R = nothing, warmup = false)
            for key in (:gauge, :grid_lumped) for seed in 0:4]
    rows = B.benchmark_rows(plan; warmup = true)
    @test all(r -> r.warmup, rows)
    lines = B.summary_lines(rows)
    @test length(lines) == 2
    for (line, key) in zip(lines, (:gauge, :grid_lumped))
        group = filter(r -> r.key === key, rows)
        @test line[:key] === key && line[:N] == 16 && line[:T] == 0.0 && line[:V] == 3.0
        @test line[:class] === group[1].class
        @test line[:runs] == 5
        @test line[:failing_seeds] == count(r -> r.class !== :pass, group)
        ok = filter(r -> r.row.status === :success, group)
        @test line[:rstd_after_min] == minimum(r -> r.row.after.evenness.rstd, ok)
        @test line[:rstd_after_max] == maximum(r -> r.row.after.evenness.rstd, ok)
        @test line[:outside] ==
              (group[1].row.after === nothing ? nothing : group[1].row.after.outside.count)
    end
    # the gauge rezoning throws at 16 markers at seed 0, so its line has no value at that seed
    @test lines[1][:class] === :throws && lines[1][:outside] === nothing
end

@testset "the guards of main" begin
    msg = "unknown option --bogus=1; the options are --subset=, --N= and --results-dir="
    # the options are checked first; the unknown family X keeps a run from starting if they
    # are not
    @test shown(ArgumentError, () -> B.main(["X", "--bogus=1"])) == "ArgumentError: " * msg
    @test startswith(shown(ArgumentError, () -> B.main(["W", "X"])),
        "ArgumentError: benchmark_plan needs a family")
    @test startswith(shown(ArgumentError, () -> B.main(["C", "--subset=fast"])),
        "ArgumentError: benchmark_plan needs a family")
    # an N that some families have keeps those families and drops the others, without a run
    for (n, kept) in ((144, [:W, :E, :S]), (900, [:W, :P]))
        p = B.plans_of_run(collect(B.FAMILIES); subset = :full, N = n)
        @test p.families == kept
        @test p.plans == [B.benchmark_plan(f; subset = :full, N = n) for f in kept]
        @test all(!isempty, p.plans)
        @test all(e -> e.case.N == n, reduce(vcat, p.plans))
    end
    # an N that no family of the run has stops the script before any run and any table
    dir = mktempdir()
    @test shown(ArgumentError, () -> B.plans_of_run([:W]; N = 145)) ==
          "ArgumentError: no run of the families W has N = 145"
    @test shown(ArgumentError, () -> B.plans_of_run(collect(B.FAMILIES); N = 145)) ==
          "ArgumentError: no run of the families W, C, E, S, P has N = 145"
    @test shown(ArgumentError, () -> B.main(["W", "--N=145", "--results-dir=$dir"])) ==
          "ArgumentError: no run of the families W has N = 145"
    @test shown(ArgumentError,
        () -> B.main(["W", "--subset=fast", "--N=16", "--results-dir=$dir"])) ==
          "ArgumentError: no run of the families W has N = 16"
    @test isempty(readdir(dir))
    # an N that the plan holds runs: the fast subset at its one size writes the four tables
    B.main(["W", "--subset=fast", "--N=144", "--results-dir=$dir"])
    @test sort(readdir(dir)) == ["W.csv", "failure_map.csv", "summary.csv", "tb.csv"]
    @test length(readlines(joinpath(dir, "W.csv"))) == 24
end
