# Long-time self-consistent Vlasov–Poisson PIC baseline over hundreds of plasma periods:
# compares symplectic remapping constructions against naive grid resampling (`:grid_lumped`)
# and moment-preserving cell-local merging/splitting (`:moment_merge_split`) across nonlinear
# Landau damping (`:P3`), two-stream saturation (`:P1`), and bump-on-tail saturation (`:P2`).
#
#     julia --startup-file=no --project=scripts scripts/standard/long_time_pic.jl \
#         [--subset=full|fast] [--results-dir=DIR]

using ParticleRemapping
using VlasovMethods

const LONG_SUBSETS = (:full, :fast)

const SUMMARY_COLUMNS = (
    :case, :family, :method, :N, :steps, :dt, :T_end, :t_final, :R, :sample_every,
    :status, :error_class, :failed_at, :n_remaps, :E0,
    :max_energy_drift, :final_energy_drift, :max_momentum_drift, :final_momentum_drift,
    :W_max, :t_max, :W_late_mean, :W_late_std,
    :mode1_initial, :mode1_max, :mode1_final,
    :outside_max, :max_v,
    :remap_weight_err_max, :remap_momentum_err_max, :remap_ke_err_max,
    :remap_charge_err_max,
    :time_push, :time_remap)

const HISTORY_COLUMNS = (
    :case, :method, :t, :W, :K, :E, :P, :energy_drift, :momentum_drift,
    :mode1, :mode2, :mode3, :mode4)

function long_pic_plan(; subset::Symbol = :full)
    subset in LONG_SUBSETS || throw(ArgumentError(
        "subset must be :full or :fast, got :$subset"))
    if subset === :full
        return [
            (; name = "landau",
                build = () -> landau_damping_case(; N = 900, α = 0.5, k = 0.5),
                steps = 2500, R = 250, sample_every = 10, n_modes = 4,
                methods = (:none, :gauge, :sliced, :nonseparable, :grid_lumped,
                    :moment_merge_split)),
            (; name = "two_stream",
                build = () -> two_stream_case(; N = 900, loader = :lattice),
                steps = 3000, R = 250, sample_every = 10, n_modes = 4,
                methods = (:none, :gauge, :sliced, :nonseparable, :grid_lumped,
                    :moment_merge_split)),
            (; name = "bump_on_tail",
                build = () -> bump_on_tail_case(; N = 2500, seed = 1234),
                steps = 2000, R = 200, sample_every = 10, n_modes = 4,
                methods = (:none, :gauge, :sliced, :grid_lumped, :moment_merge_split))
        ]
    else
        return [
            (; name = "landau",
                build = () -> landau_damping_case(; N = 100, α = 0.5, k = 0.5),
                steps = 20, R = 10, sample_every = 5, n_modes = 4,
                methods = (:none, :moment_merge_split)),
            (; name = "two_stream",
                build = () -> two_stream_case(; N = 100, loader = :lattice),
                steps = 20, R = 10, sample_every = 5, n_modes = 4,
                methods = (:none, :moment_merge_split)),
            (; name = "bump_on_tail",
                build = () -> bump_on_tail_case(; N = 100, seed = 1234),
                steps = 20, R = 10, sample_every = 5, n_modes = 4,
                methods = (:none, :moment_merge_split))
        ]
    end
end

function parse_long_pic_args(args)
    subset = :full
    results_dir = joinpath(@__DIR__, "..", "..", "results", "standard", "P_long")
    for a in args
        if startswith(a, "--subset=")
            val = split(a, "="; limit = 2)[2]
            subset = Symbol(val)
            subset in LONG_SUBSETS || throw(ArgumentError(
                "subset must be :full or :fast, got :$subset"))
        elseif startswith(a, "--results-dir=")
            val = split(a, "="; limit = 2)[2]
            isempty(val) && throw(ArgumentError("--results-dir= needs a non-empty path"))
            results_dir = val
        else
            throw(ArgumentError(
                "unknown option $a; the options are --subset=full|fast and --results-dir=DIR"))
        end
    end
    (; subset, results_dir)
end

csv_field(::Union{Nothing, Missing}) = ""
function csv_field(x::AbstractString)
    any(c -> c in (',', '"', '\n'), x) ? "\"" * replace(x, "\"" => "\"\"") * "\"" : x
end
csv_field(x) = string(x)

function write_long_csv(path::AbstractString, head::AbstractString, columns, lines)
    open(path, "w") do io
        println(io, head)
        println(io, join(columns, ","))
        for line in lines
            println(io, join((csv_field(get(line, c, nothing)) for c in columns), ","))
        end
    end
    path
end

function summary_row(case_name::String, method_name::String, row)
    remaps = row.remaps
    largest(f) = isempty(remaps) ? nothing : maximum(f, remaps)
    dt = Float64(row.parameters.dt)
    T_end = row.steps * dt
    m1 = @view row.mode_spectrum[:, 1]
    (; case = case_name, family = string(row.family), method = method_name,
        row.N, row.steps, dt, T_end, t_final = row.t[end],
        row.R, row.sample_every, status = string(row.status),
        row.error_class, row.failed_at, n_remaps = length(remaps),
        E0 = row.E[1],
        row.max_energy_drift, row.final_energy_drift,
        row.max_momentum_drift, row.final_momentum_drift,
        row.saturation.W_max, row.saturation.t_max,
        row.saturation.W_late_mean, row.saturation.W_late_std,
        mode1_initial = m1[1], mode1_max = maximum(m1), mode1_final = m1[end],
        outside_max = largest(x -> x.outside.count),
        row.max_v,
        remap_weight_err_max = largest(x -> x.conservation.weight),
        remap_momentum_err_max = largest(x -> x.conservation.momentum),
        remap_ke_err_max = largest(x -> x.conservation.kinetic_energy),
        remap_charge_err_max = largest(x -> x.conservation.charge),
        row.time_push, row.time_remap)
end

function history_rows(case_name::String, method_name::String, row)
    ms = row.mode_spectrum
    n_modes = size(ms, 2)
    mode_val(j, m) = m <= n_modes ? ms[j, m] : nothing
    [(; case = case_name, method = method_name,
         t = row.t[j], W = row.W[j], K = row.K[j], E = row.E[j], P = row.P[j],
         energy_drift = row.energy_drift[j], momentum_drift = row.momentum_drift[j],
         mode1 = mode_val(j, 1), mode2 = mode_val(j, 2),
         mode3 = mode_val(j, 3), mode4 = mode_val(j, 4))
     for j in eachindex(row.t)]
end

function run_long_pic_plan(; subset::Symbol = :full, io::IO = stdout)
    plan = long_pic_plan(; subset)
    summaries = NamedTuple[]
    histories = NamedTuple[]
    for spec in plan
        case = spec.build()
        for key in spec.methods
            method_name = string(key)
            row = if key === :none
                run_long_pic(case; steps = spec.steps, sample_every = spec.sample_every,
                    n_modes = spec.n_modes)
            else
                run_long_pic(key, case; R = spec.R, steps = spec.steps,
                    sample_every = spec.sample_every, n_modes = spec.n_modes)
            end
            push!(summaries, summary_row(spec.name, method_name, row))
            append!(histories, history_rows(spec.name, method_name, row))
            println(io,
                "$(spec.name) $(method_name): status=$(row.status) " *
                "t_final=$(round(row.t[end]; digits = 2)) " *
                "max_dE=$(round(row.max_energy_drift; sigdigits = 4)) " *
                "push=$(round(row.time_push; digits = 2))s " *
                "remap=$(round(row.time_remap; digits = 2))s")
            flush(io)
        end
    end
    (; summaries, histories)
end

function write_long_pic_tables(dir::AbstractString, summaries, histories; subset::Symbol)
    mkpath(dir)
    head = "# long_time_pic $(Libc.strftime("%Y-%m-%d", time())) julia $VERSION " *
           "ParticleRemapping $(pkgversion(ParticleRemapping)) " *
           "VlasovMethods $(pkgversion(VlasovMethods)) subset $subset"
    p_sum = write_long_csv(joinpath(dir, "summary.csv"), head, SUMMARY_COLUMNS, summaries)
    p_hist = write_long_csv(joinpath(dir, "histories.csv"), head, HISTORY_COLUMNS,
        histories)
    (p_sum, p_hist)
end

function main(args = ARGS; io::IO = stdout)
    opts = parse_long_pic_args(args)
    res = run_long_pic_plan(; subset = opts.subset, io)
    paths = write_long_pic_tables(opts.results_dir, res.summaries, res.histories;
        subset = opts.subset)
    for p in paths
        println(io, "wrote ", p)
    end
    paths
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
