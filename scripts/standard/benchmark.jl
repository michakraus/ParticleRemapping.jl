# The benchmark of the standard test set: every construction and the references on the families
# W, C, E, S and P, with the seeds, the sizes and the box sweep of the test set, each row judged by
# the failure map (`failure_reasons`, `failure_class`), and the tables to results/standard/:
#
#     julia --startup-file=no --project=scripts scripts/standard/benchmark.jl [W|C|E|S|P ...] [--subset=full|fast|cost] [--N=<n>] [--results-dir=DIR]
#
# Every family runs by default (W alone for the subsets fast and cost), with --subset=full, into
# DIR, by default results/standard/ in the package root. --N=<n> keeps the runs of n markers only,
# and stops the script before any run when no family of the run has one.
# The output: one table <family>.csv per family, the failure map failure_map.csv and the rung T_b
# of the basic example tb.csv when W runs, and summary.csv with one line per configuration and the
# seeds folded. Each table starts with a line of the date, the versions and the subset.
#
# The plan (`benchmark_plan`). The keys that read a density (the projection, the non-separable
# stages, the transport and :grid_exact) run with the densities :positive and :represented on W
# and C, every other run once with :positive.
#
# - W: the eight keys of STANDARD_METHODS and REFERENCE_METHODS on every rung T, every size N of
#   (16, 144, 576, 900), the seeds 0:4 and the boxes V of (2.5, 3.0, 3.5, 4.0): 6587 runs. The
#   spline-projection redistribution at N = 576 runs at seed 0 and V = 3.0 only (one remap there
#   takes about 215 s).
# - C: the eight keys on hole_case(; k, seed) for k of (1, 2, 4, 8) and the seeds 505:509: 240 runs.
# - E: the eight keys on lattice_case(; N, deformed), N of (144, 576): 32 runs.
# - S: the eight keys on S1 (N of (144, 576), the seeds 0:4, V of (2.5, 3.0, 3.5, 4.0)), S2, S3
#   (the seeds 0:4) and S4 (V of (3.5, 4.0, 4.5, 5.0)): 454 runs; the spline at N = 576 runs at
#   seed 0 and the default box of its case only.
# - P: the keys of PIC_METHODS on two_stream_case at N of (900, 3600) and on its sample at N = 900
#   with the seeds 1:5, R = 40, and on bump_on_tail_case at N of (2500, 10000) with the seeds
#   (1234, 1, 2), R = 50: 71 runs; the spline runs at 900 markers only.
# - the subset fast: W at N = 144, seed 0, V = 3.0 and T of (0.0, 5.0), every key but the spline:
#   22 runs.
# - the subset cost: W at seed 0, V = 3.0 and T of (5.0, 25.0), every size and every key with
#   :positive, each run with a warm-up, the spline at 576 at T = 5.0 only: 63 runs.
#
# The time, summed over the plan from the measured time of one remap per construction and case
# and of one evaluation of the measures (one BLAS thread, OPENBLAS_NUM_THREADS=1, Apple M4 Max):
# about 5.5 h of CPU for the whole plan with the integrals of the measures once per case and
# variant. Run one process per family and one per size of W (--N=<n>), each into its own
# --results-dir: W at 576 takes about 1.3 h and W at 900 about 1.1 h, remaps and measures; the
# remaps take about 0.3 h for W at 16 and 0.9 h for W at 144 (the projection's 140 runs with
# :positive at 7.9 s and 10.9 s a remap at T = 5, and at 144 the spline's 140 runs at 11 s), 1.0 h
# for P, 0.4 h for S, 0.1 h for C and under a minute for E; the measures of W at 16 and at 144 are
# not timed per size. The subset fast takes under a minute.

using ParticleRemapping
using VlasovMethods

const FAMILIES = (:W, :C, :E, :S, :P)
const SUBSETS = (:full, :fast, :cost)

# The keys that read the density of a case, and so run with both densities on W and C.
const DENSITY_KEYS = (:projection, :nonseparable, :transport, :grid_exact)
const ALL_KEYS = (STANDARD_METHODS..., REFERENCE_METHODS...)
const BOXES = (2.5, 3.0, 3.5, 4.0)

# The keys that the rung T_b of the basic example needs to pass.
const TB_KEYS = (:projection, :nonseparable, :gauge, :transport, :sliced)

# The seed sets of the failure map and of T_b.
const SEED_SETS = (([0], "0"), (collect(0:4), "0:4"))

function variants(family, key)
    family in (:W, :C) && key in DENSITY_KEYS ? (:positive, :represented) : (:positive,)
end

function entry(family, key, variant, case; R = nothing, warmup = false)
    (;
        family, key, variant, case, R, warmup)
end

"""
    benchmark_plan(family::Symbol; subset::Symbol = :full, N = nothing)

The runs of `family` (`:W`, `:C`, `:E`, `:S` or `:P`), each `(; family, key, variant, case, R,
warmup)` with `case` the keyword arguments of the case's constructor (and `name` for S and P),
`R` the remap interval of a run of P (`nothing` elsewhere) and `warmup` the warm-up of the remap.
`subset = :fast` and `:cost` are subsets of W; `N` keeps the runs of `N` markers only.
"""
function benchmark_plan(family::Symbol; subset::Symbol = :full, N = nothing)
    family in FAMILIES && subset in SUBSETS && (subset === :full || family === :W) ||
        throw(ArgumentError("benchmark_plan needs a family of $FAMILIES and a subset of " *
                            "$SUBSETS, where :fast and :cost hold the family :W only; got " *
                            "family :$family, subset :$subset"))
    plan = if subset === :fast
        [entry(:W, key, variant, (; N = 144, T, seed = 0, V = 3.0))
         for T in (0.0, 5.0) for key in ALL_KEYS if key !== :spline
         for variant in variants(:W, key)]
    elseif subset === :cost
        [entry(:W, key, :positive, (; N = n, T, seed = 0, V = 3.0); warmup = true)
         for n in STANDARD_LADDERS.W.N for T in (5.0, 25.0)
         for key in ALL_KEYS
         if !(key === :spline && n == 576 && T != 5.0)]
    elseif family === :W
        [entry(:W, key, variant, (; N = n, T, seed, V))
         for n in STANDARD_LADDERS.W.N for V in BOXES for seed in STANDARD_LADDERS.W.seed
         for T in STANDARD_LADDERS.W.T for key in ALL_KEYS
         for variant in variants(:W, key)
         if !(key === :spline && n == 576 && (seed != 0 || V != 3.0))]
    elseif family === :C
        [entry(:C, key, variant, (; k, seed, N = STANDARD_LADDERS.C.N))
         for k in STANDARD_LADDERS.C.k for seed in STANDARD_LADDERS.C.seed
         for key in ALL_KEYS for variant in variants(:C, key)]
    elseif family === :E
        [entry(:E, key, :positive, (; N = n, deformed))
         for n in STANDARD_LADDERS.E.N for deformed in STANDARD_LADDERS.E.deformed
         for key in ALL_KEYS]
    elseif family === :S
        cases = NamedTuple[]
        for n in STANDARD_LADDERS.S.N
            append!(cases,
                [(; name = :S1, N = n, seed, V) for seed in STANDARD_LADDERS.S.seed
                 for V in BOXES])
            push!(cases, (; name = :S2, N = n))
            append!(cases, [(; name = :S3, N = n, seed) for seed in STANDARD_LADDERS.S.seed])
            append!(cases, [(; name = :S4, N = n, V) for V in (3.5, 4.0, 4.5, 5.0)])
        end
        # the default boxes of S1 and S4, and the one seed of the spline at 576
        function default(c)
            get(c, :seed, 0) == 0 &&
                get(c, :V, nothing) in (nothing, c.name === :S1 ? 4.0 : 3.5)
        end
        [entry(:S, key, :positive, c) for c in cases
         for key in ALL_KEYS
         if !(key === :spline && c.N == 576 && !default(c))]
    else
        cases = [[((; name = :P1, loader = :lattice, N = n), 40) for n in (900, 3600)];
                 [((; name = :P1, loader = :sample, N = 900, seed), 40) for seed in 1:5];
                 [((; name = :P2, N = n, seed), 50) for n in (2500, 10_000)
                  for seed in (1234, 1, 2)]]
        [entry(:P, key, :positive, c; R) for (c, R) in cases
         for key in PIC_METHODS
         if !(key === :spline && c.N > 900)]
    end
    N === nothing ? plan : filter(e -> e.case.N == N, plan)
end

# The case of a run of the plan.
function build_case(e)
    c = e.case
    rest = Base.structdiff(c, NamedTuple{(:name,)})
    e.family === :W ? wave_case(; c...) :
    e.family === :C ? hole_case(; c...) :
    e.family === :E ? lattice_case(; c...) :
    e.family === :S ? stress_case(c.name; rest...) :
    c.name === :P1 ? two_stream_case(; rest...) : bump_on_tail_case(; rest...)
end

# The weight of the markers `mk` in the cells of the k × k checkerboard of [−1, 1]² with i + j
# odd, where the represented density of the hole case is zero. x is periodic on the box
# [−1, 1), so it is wrapped into the box first; a marker with |v| > 1 lies in no cell.
function hole_weight(case, mk)
    k = case.parameters.k
    cell(z) = min(floor(Int, (z + 1) * k / 2), k - 1)
    sum(
        (w
        for (x, v, w) in zip(mk.x, mk.v, mk.w)
        if abs(v) <= 1 && isodd(cell(periodic_wrap(x, case.L / 2)) + cell(v)));
        init = 0.0)
end

case_label(c) = join(("$k=$v" for (k, v) in pairs(c)), " ")

"""
    benchmark_rows(plan; warmup = false, reference_function = case_reference, io = devnull)

Run each entry of `plan`: a case by `run_case(key, case; variant, warmup, reference)`, with the
reference `reference_function(case, variant)` computed once for each case and variant, and a run
of P by `run_pic(key, case; R)`. Each result is the entry, with `warmup` the warm-up that the
run took (`warmup` or the entry's), with the case's box `V`, the `row`, its
`class` and `reasons` of the failure map, and `hole_weight` for a case of C (`missing` elsewhere
and on a failure). Writes one line per run to `io`.
"""
function benchmark_rows(plan; warmup::Bool = false, reference_function = case_reference,
        io::IO = devnull)
    cases = Dict{Any, Any}()
    references = Dict{Any, Any}()
    map(plan) do e
        case = get!(() -> build_case(e), cases, (e.family, e.case))
        hole = missing
        if e.family === :P
            row = run_pic(e.key, case; R = e.R)
        else
            reference = get!(() -> reference_function(case, e.variant), references,
                (e.family, e.case, e.variant))
            row = run_case(e.key, case; e.variant, warmup = warmup || e.warmup, reference)
            if e.family === :C && row.status === :success
                # the remaps are deterministic: a second remap gives the markers of the row
                after = remap(case_method(e.key, case; e.variant), case.markers).markers
                hole = hole_weight(case, after)
            end
        end
        reasons = failure_reasons(row, case)
        class = isempty(reasons) ? :pass : first(reasons).class
        println(io, e.family, " ", e.key, " ", e.variant, " ", case_label(e.case), " ",
            class, " ", e.family === :P ? row.time_remap : row.time, " s")
        flush(io)
        (; e..., warmup = warmup || e.warmup, V = case.V, row, class, reasons,
            hole_weight = hole)
    end
end

const CASE_COLUMNS = (
    :family, :key, :variant, :N, :T, :k, :seed, :V, :deformed, :name, :status,
    :class, :reasons, :outside, :max_v, :weight_share, :weight, :momentum, :kinetic_energy,
    :rstd_before, :rstd_after, :empty_before, :empty_after, :support_rstd_before,
    :support_rstd_after, :window_rstd_before, :window_rstd_after, :window_empty_before,
    :window_empty_after, :representation_before, :representation_after, :charge_noise_before,
    :charge_noise_after, :code, :iterations, :objective_ratio, :tau, :max_dx, :max_dv,
    :max_weight_change, :kinetic_energy_change, :hole_weight, :time)

const RUN_COLUMNS = (:family, :key, :loader, :N, :seed, :V, :R, :status, :class, :reasons,
    :failed_at, :rate, :rate_reference, :rate_window, :rate_window_reference, :outside_first,
    :outside_max, :max_v, :weight_max, :momentum_max, :charge_deviation_max, :time_push,
    :time_remap)

# The columns of a summary line: the configuration, the folded seeds, and per measure its value
# at the first seed of the configuration, its smallest and its largest value.
const SUMMARY_ID = (:family, :key, :variant, :loader, :N, :T, :k, :V, :R, :deformed, :name)
const SUMMARY_MEASURES = (:outside, :max_v, :rstd_after, :empty_after, :window_rstd_after,
    :window_empty_after, :objective_ratio, :hole_weight, :weight, :momentum, :kinetic_energy,
    :representation_after, :charge_noise_after, :rate, :rate_window)
const SUMMARY_COLUMNS = (SUMMARY_ID..., :class, :failing_seeds, :runs,
    (Symbol(m, s) for m in SUMMARY_MEASURES for s in ("", "_min", "_max"))...)

field(nt, name) = hasproperty(nt, name) ? getproperty(nt, name) : nothing
reasons_text(reasons) = join(("$(r.class): $(r.detail)" for r in reasons), "; ")

# The values of the columns of a case row.
function case_fields(r)
    row, p = r.row, r.row.parameters
    b, a = row.before, row.after
    ok = row.status === :success
    after(f) = ok ? f() : nothing
    window(ev, name) = ev.window === nothing ? nothing : getproperty(ev.window, name)
    (; family = row.family, r.key, r.variant, row.N, T = field(p, :T), k = field(p, :k),
        seed = field(p, :seed), r.V, deformed = field(p, :deformed),
        name = r.family === :S ? r.case.name : nothing, row.status, r.class,
        reasons = reasons_text(r.reasons),
        outside = after(() -> a.outside.count), max_v = after(() -> a.outside.max_v),
        weight_share = after(() -> a.outside.weight_share),
        weight = after(() -> row.conservation.weight),
        momentum = after(() -> row.conservation.momentum),
        kinetic_energy = after(() -> row.conservation.kinetic_energy),
        rstd_before = b.evenness.rstd, rstd_after = after(() -> a.evenness.rstd),
        empty_before = b.evenness.empty, empty_after = after(() -> a.evenness.empty),
        support_rstd_before = b.evenness.support_rstd,
        support_rstd_after = after(() -> a.evenness.support_rstd),
        window_rstd_before = window(b.evenness, :rstd),
        window_rstd_after = after(() -> window(a.evenness, :rstd)),
        window_empty_before = window(b.evenness, :empty),
        window_empty_after = after(() -> window(a.evenness, :empty)),
        representation_before = b.representation,
        representation_after = after(() -> a.representation),
        charge_noise_before = b.charge_noise, charge_noise_after = after(() -> a.charge_noise),
        code = after(() -> row.solver.code), iterations = after(() -> row.solver.iterations),
        objective_ratio = after(() -> row.solver.objective_ratio),
        tau = after(() -> row.solver.tau), max_dx = after(() -> row.displacement.max_dx),
        max_dv = after(() -> row.displacement.max_dv),
        max_weight_change = after(() -> row.displacement.max_weight_change),
        kinetic_energy_change = after(() -> row.displacement.kinetic_energy_change),
        r.hole_weight, row.time)
end

# The values of the columns of a run row of P; the rates on the window of the failure map are
# fitted from the histories, the reference's on its times k dt.
function run_fields(r)
    row, p = r.row, r.row.parameters
    w = FAILURE_LIMITS.windows[row.family]
    remaps = row.remaps
    largest(f) = isempty(remaps) ? nothing : maximum(f, remaps)
    Wref = row.W_reference
    deviation = row.charge_deviation === nothing ? Float64[] :
                filter(!isnan, row.charge_deviation)
    (; family = row.family, r.key, loader = field(p, :loader),
        row.N, seed = field(p, :seed),
        r.V, row.R, row.status, r.class, reasons = reasons_text(r.reasons), row.failed_at,
        row.rate, row.rate_reference,
        rate_window = ParticleRemapping._window_rate(row.t, row.W, w),
        rate_window_reference = Wref === nothing ? nothing :
                                ParticleRemapping._window_rate(
            (0:(length(Wref) - 1)) .* p.dt, Wref, w),
        outside_first = isempty(remaps) ? nothing : remaps[1].outside.count,
        outside_max = largest(x -> x.outside.count), row.max_v,
        weight_max = largest(x -> x.conservation.weight),
        momentum_max = largest(x -> x.conservation.momentum),
        charge_deviation_max = isempty(deviation) ? nothing : maximum(deviation),
        row.time_push, row.time_remap)
end

fields(r) = r.family === :P ? run_fields(r) : case_fields(r)

# One CSV field: empty for nothing and missing, quoted where it holds a comma, a quote or a
# line break.
csv(x::Union{Nothing, Missing}) = ""
function csv(x::AbstractString)
    any(c -> c in (',', '"', '\n'), x) ? "\"" * replace(x, "\"" => "\"\"") * "\"" : x
end
csv(x) = string(x)

function write_table(path, first_line, columns, lines)
    open(path, "w") do io
        println(io, first_line)
        println(io, join(columns, ","))
        for line in lines
            println(io, join((csv(get(line, c, nothing)) for c in columns), ","))
        end
    end
    path
end

"""
    failure_map_table(rows)

The failure map of the benchmark rows. For W, one entry per key, variant, size, box and seed set
(`[0]` and `0:4`, where every seed of the set ran): the first rung, in the ascending order of
the strength (the mean over the seeds of `support_rstd` of the case before the remap), at which
a run of the set fails, with its `T` as `rung`, its `strength` and the `class` of its first
failing seed, or `rung = nothing` and `class = :pass`. For C, per key and variant, the first `k`
at which a run fails. For E, S and P, each run's class. Each entry is
`(; family, key, variant, case, seeds, rung, strength, class)`.
"""
function failure_map_table(rows)
    table = NamedTuple[]
    w = filter(r -> r.family === :W, rows)
    for (key, variant, N, V) in unique((r.key, r.variant, r.case.N, r.case.V) for r in w)
        group = filter(r -> (r.key, r.variant, r.case.N, r.case.V) == (key, variant, N, V), w)
        present = Set(r.case.seed for r in group)
        for (set, label) in SEED_SETS
            all(in(present), set) || continue
            rungs = NamedTuple[]
            for T in unique(r.case.T for r in group)
                runs = sort(filter(r -> r.case.T == T && r.case.seed in set, group);
                    by = r -> r.case.seed)
                length(runs) == length(set) || continue
                strength = sum(r.row.before.evenness.support_rstd for r in runs) /
                           length(runs)
                bad = findfirst(r -> r.class !== :pass, runs)
                push!(rungs, (; T, strength,
                    class = bad === nothing ? :pass : runs[bad].class))
            end
            sort!(rungs; by = x -> (x.strength, x.T))
            i = findfirst(x -> x.class !== :pass, rungs)
            push!(table,
                (; family = :W, key, variant, case = "N=$N V=$V", seeds = label,
                    rung = i === nothing ? nothing : rungs[i].T,
                    strength = i === nothing ? nothing : rungs[i].strength,
                    class = i === nothing ? :pass : rungs[i].class))
        end
    end
    c = filter(r -> r.family === :C, rows)
    for (key, variant) in unique((r.key, r.variant) for r in c)
        group = filter(r -> (r.key, r.variant) == (key, variant), c)
        seeds = sort(unique(r.case.seed for r in group))
        i = findfirst(k -> any(r -> r.case.k == k && r.class !== :pass, group),
            STANDARD_LADDERS.C.k)
        k = i === nothing ? nothing : STANDARD_LADDERS.C.k[i]
        class = k === nothing ? :pass :
                first(r.class for r in group if r.case.k == k && r.class !== :pass)
        push!(table,
            (; family = :C, key, variant, case = "N=$(STANDARD_LADDERS.C.N)",
                seeds = join(seeds, " "), rung = k, strength = nothing, class))
    end
    for r in rows
        r.family in (:E, :S, :P) || continue
        c = Base.structdiff(r.case, NamedTuple{(:seed,)})
        push!(table,
            (; r.family, r.key, r.variant, case = case_label(c),
                seeds = string(get(r.case, :seed, "")), rung = nothing, strength = nothing,
                r.class))
    end
    table
end

"""
    tb_table(rows)

For each box `V` and seed set (`[0]` and `0:4`, where every seed of the set ran) of the W rows at
`N = 144` with `:positive`: `T_b`, the largest rung at which every key of `TB_KEYS` (every
construction but the spline-projection redistribution) passes at every seed of the set, or
`nothing`, and per rung the keys that fail with the class of their first failing seed (a key
with a missing run is listed with `:missing`). Each entry is `(; V, seeds, T_b, rungs)`, with
`rungs` a vector of `(; T, failing)`.
"""
function tb_table(rows)
    w = filter(r -> r.family === :W && r.case.N == 144 && r.variant === :positive, rows)
    table = NamedTuple[]
    for V in sort(unique(r.case.V for r in w))
        group = filter(r -> r.case.V == V, w)
        present = Set(r.case.seed for r in group)
        for (set, label) in SEED_SETS
            all(in(present), set) || continue
            rungs = map(sort(unique(r.case.T for r in group))) do T
                failing = Pair{Symbol, Symbol}[]
                for key in TB_KEYS
                    runs = sort(
                        filter(
                            r -> r.key === key && r.case.T == T &&
                                 r.case.seed in set, group);
                        by = r -> r.case.seed)
                    bad = findfirst(r -> r.class !== :pass, runs)
                    if length(runs) < length(set)
                        push!(failing, key => :missing)
                    elseif bad !== nothing
                        push!(failing, key => runs[bad].class)
                    end
                end
                (; T, failing)
            end
            i = findlast(x -> isempty(x.failing), rungs)
            push!(table, (; V, seeds = label, T_b = i === nothing ? nothing : rungs[i].T,
                rungs))
        end
    end
    table
end

# One summary line per configuration: the rows that differ only in their seed.
function summary_lines(rows)
    fs = [fields(r) for r in rows]
    ids = [Tuple(get(f, c, nothing) for c in SUMMARY_ID) for f in fs]
    measure(f, m) = haskey(f, m) ? f[m] : get(f, Symbol(m, "_max"), nothing)
    map(unique(ids)) do id
        group = fs[findall(==(id), ids)]
        line = Dict{Symbol, Any}(zip(SUMMARY_ID, id))
        line[:class] = group[1].class
        line[:failing_seeds] = count(f -> f.class !== :pass, group)
        line[:runs] = length(group)
        for m in SUMMARY_MEASURES
            values = [x for x in (measure(f, m) for f in group)
                      if x isa Real && !isnan(x)]
            line[m] = measure(group[1], m)
            line[Symbol(m, "_min")] = isempty(values) ? nothing : minimum(values)
            line[Symbol(m, "_max")] = isempty(values) ? nothing : maximum(values)
        end
        line
    end
end

"""
    write_benchmark(dir, rows; subset)

Write the tables of the benchmark rows into `dir`: `<family>.csv` for each family of `rows`, with
the columns `CASE_COLUMNS` or, for P, `RUN_COLUMNS`; `failure_map.csv` and `tb.csv`
([`failure_map_table`](@ref), [`tb_table`](@ref)) when the rows hold W; and `summary.csv`, one
line per configuration with the seeds folded. Each table starts with the line
`# benchmark <date> julia <version> ParticleRemapping <version> VlasovMethods <version> subset
<subset>`, then its header. Returns the paths written.
"""
function write_benchmark(dir, rows; subset)
    mkpath(dir)
    head = "# benchmark $(Libc.strftime("%Y-%m-%d", time())) julia $VERSION " *
           "ParticleRemapping $(pkgversion(ParticleRemapping)) " *
           "VlasovMethods $(pkgversion(VlasovMethods)) subset $subset"
    paths = String[]
    for family in unique(r.family for r in rows)
        columns = family === :P ? RUN_COLUMNS : CASE_COLUMNS
        lines = [fields(r) for r in rows if r.family === family]
        push!(paths, write_table(joinpath(dir, "$family.csv"), head, columns, lines))
    end
    if any(r -> r.family === :W, rows)
        push!(paths,
            write_table(joinpath(dir, "failure_map.csv"), head,
                (:family, :key, :variant, :case, :seeds, :rung, :strength, :class),
                failure_map_table(rows)))
        tb = [(; x.V, x.seeds, x.T_b, r.T,
                  failing = join(("$k:$c" for (k, c) in r.failing), " "))
              for x in tb_table(rows) for r in x.rungs]
        push!(paths,
            write_table(joinpath(dir, "tb.csv"), head, (:V, :seeds, :T_b, :T, :failing), tb))
    end
    push!(paths,
        write_table(joinpath(dir, "summary.csv"), head, SUMMARY_COLUMNS, summary_lines(rows)))
    paths
end

"""
    benchmark_plans(families; subset::Symbol = :full, N = nothing)

The plans of `families` by [`benchmark_plan`](@ref), as `(; families, plans)` with only the
families that have a run: with `N`, a family without a run of `N` markers is dropped. Throws an
`ArgumentError` when no family has a run.
"""
function benchmark_plans(families; subset::Symbol = :full, N = nothing)
    plans = [benchmark_plan(f; subset, N) for f in families]
    keep = findall(!isempty, plans)
    isempty(keep) &&
        throw(ArgumentError("no run of the families $(join(families, ", ")) has N = $N"))
    (; families = collect(families)[keep], plans = plans[keep])
end

function main(args = ARGS)
    option(name) = (i = findlast(startswith("--$name="), args);
        i === nothing ? nothing : split(args[i], "="; limit = 2)[2])
    for a in args
        startswith(a, "--") &&
            !any(n -> startswith(a, "--$n="), ("subset", "N", "results-dir")) &&
            throw(ArgumentError("unknown option $a; the options are --subset=, --N= and " *
                                "--results-dir="))
    end
    subset = Symbol(something(option("subset"), "full"))
    N = option("N") === nothing ? nothing : parse(Int, option("N"))
    dir = something(option("results-dir"),
        joinpath(@__DIR__, "..", "..", "results", "standard"))
    families = [Symbol(a) for a in args if !startswith(a, "--")]
    isempty(families) && (families = subset === :full ? collect(FAMILIES) : [:W])
    (; plans) = benchmark_plans(families; subset, N)  # every check before any run
    rows = NamedTuple[]
    for plan in plans
        append!(rows, benchmark_rows(plan; io = stdout))
    end
    for path in write_benchmark(dir, rows; subset)
        println("wrote ", path)
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
