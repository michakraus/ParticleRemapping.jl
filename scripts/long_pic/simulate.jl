# Decoupled HDF5 simulation driver for realistic long-time 1D1V Vlasov–Poisson PIC
# remapping benchmarks and continuum reference solvers.
#
#     julia --startup-file=no --project=scripts scripts/long_pic/simulate.jl \
#         [--case two_stream|bump_on_tail|linear_landau|nonlinear_landau|all] \
#         [--tier A|B|all] [--trigger fixed|adaptive|both] \
#         [--methods csv] [--reference spline_galerkin|grid_arakawa|none] \
#         [--runs-dir DIR] [--wall-limit SECONDS] [--tfinal FLOAT] \
#         [--dt FLOAT] [--save-dt FLOAT] [--nx INT] [--nv-ref INT] [--R INT] \
#         [--seed INT] [--symp-pairs INT] [--symp-every INT] [--no-cum-symp] \
#         [--save-particles|--no-particles] [--smoke]

using ParticleRemapping
using Printf
using VlasovMethods

if !isdefined(@__MODULE__, :save_long_pic_hdf5)
    include(joinpath(@__DIR__, "io.jl"))
end

const ALL_REALISTIC_CASES = (
    :two_stream, :bump_on_tail, :linear_landau, :nonlinear_landau)
const VALID_TIERS = (:A, :B)
const VALID_TRIGGERS = (:fixed, :adaptive)
const VALID_REFERENCES = (:spline_galerkin, :grid_arakawa, :none)
const TIER_B_METHODS = (
    :none, :gauge, :sliced, :projection, :grid_m4prime, :fe_projection,
    :moment_merge_split)
const SMOKE_TIER_A_METHODS = (
    :none, :gauge, :sliced, :grid_lumped, :grid_m4prime, :fe_projection, :moment_merge_split)

"""
    default_reference_solver() -> Symbol

Select `:spline_galerkin` when `VlasovMethods` defines `GalerkinMidpoint`, and fall back to
`:grid_arakawa` otherwise.
"""
function default_reference_solver()
    isdefined(VlasovMethods, :GalerkinMidpoint) ? :spline_galerkin : :grid_arakawa
end

"""
    tier_particle_count(tier::Symbol, smoke::Bool) -> Int

Return the marker count `N = n^2` for `tier` (`:A` or `:B`). Smoke mode uses `N = 100`.
"""
function tier_particle_count(tier::Symbol, smoke::Bool)
    tier in VALID_TIERS ||
        throw(ArgumentError("tier must be :A or :B, got :$tier"))
    smoke && return 100
    tier === :A ? 2500 : 50_625
end

"""
    tier_default_wall_limit(tier::Symbol) -> Float64

Return the default per-run solver-time limit in seconds for `tier` (`300.0` for `:A`,
`600.0` for `:B`).
"""
function tier_default_wall_limit(tier::Symbol)
    tier in VALID_TIERS ||
        throw(ArgumentError("tier must be :A or :B, got :$tier"))
    tier === :A ? 300.0 : 600.0
end

"""
    tier_default_methods(tier::Symbol, smoke::Bool = false) -> Tuple

Return the default method keys for `tier`. In non-smoke mode, `:A` runs all eleven
`REALISTIC_PIC_METHODS` and `:B` runs
`(:none, :gauge, :sliced, :projection, :grid_m4prime, :fe_projection, :moment_merge_split)`.
In smoke mode, `:A` runs the fast seven-method subset
`(:none, :gauge, :sliced, :grid_lumped, :grid_m4prime, :fe_projection, :moment_merge_split)`
so the smoke sweep completes well under 120 seconds.
"""
function tier_default_methods(tier::Symbol, smoke::Bool = false)
    tier in VALID_TIERS ||
        throw(ArgumentError("tier must be :A or :B, got :$tier"))
    if tier === :A
        return smoke ? SMOKE_TIER_A_METHODS : ParticleRemapping.REALISTIC_PIC_METHODS
    else
        return TIER_B_METHODS
    end
end

"""
    build_trigger(trigger_key::Symbol, R::Int, smoke::Bool; N::Int = 2500)
        -> AbstractRemapTrigger

Build the remap trigger for `:fixed` (`FixedCadenceTrigger(R)`) or `:adaptive`
(`adaptive_distortion_trigger(N)` scaling `rstd_threshold` with `1 / √N` in non-smoke mode).
"""
function build_trigger(trigger_key::Symbol, R::Int, smoke::Bool; N::Int = 2500)
    if trigger_key === :fixed
        return ParticleRemapping.FixedCadenceTrigger(R)
    elseif trigger_key === :adaptive
        return smoke ?
               ParticleRemapping.AdaptiveDistortionTrigger(;
            check_every = 5, min_steps_between = 5, gx = 8, gv = 8) :
               ParticleRemapping.adaptive_distortion_trigger(N)
    else
        throw(ArgumentError("trigger must be :fixed or :adaptive, got :$trigger_key"))
    end
end

function _parse_positive_float(flag::AbstractString, raw::AbstractString)
    val = tryparse(Float64, raw)
    (val !== nothing && isfinite(val) && val > 0.0) || throw(ArgumentError(
        "$flag requires a finite positive Float64, got \"$raw\""))
    val
end

function _parse_min_int(flag::AbstractString, raw::AbstractString, minval::Int)
    val = tryparse(Int, raw)
    (val !== nothing && val >= minval) || throw(ArgumentError(
        "$flag requires an integer >= $minval, got \"$raw\""))
    val
end

function _parse_methods_csv(raw::AbstractString)
    isempty(strip(raw)) &&
        throw(ArgumentError("--methods requires a non-empty comma-separated method list"))
    parts = split(raw, ",")
    methods = Symbol[]
    for part in parts
        token = strip(part)
        isempty(token) &&
            throw(ArgumentError("--methods contains an empty entry in \"$raw\""))
        sym = Symbol(token)
        sym in ParticleRemapping.REALISTIC_PIC_METHODS || throw(ArgumentError(
            "unknown method :$sym in --methods; valid methods are " *
            "$(ParticleRemapping.REALISTIC_PIC_METHODS)"))
        sym in methods || push!(methods, sym)
    end
    Tuple(methods)
end

"""
    parse_simulate_args(args) -> NamedTuple

Validate and parse space-separated `--flag value` CLI options (plus `--smoke`,
`--save-particles`, `--no-particles`, `--no-cum-symp`) for `scripts/long_pic/simulate.jl`. Throws
`ArgumentError` on unknown flags, missing values, invalid option names, or out-of-range
numeric parameters.
"""
function parse_simulate_args(args)
    case_arg = "all"
    tier_arg = "A"
    trigger_arg = "fixed"
    methods_override = nothing
    reference_override = nothing
    runs_dir = joinpath(dirname(dirname(@__DIR__)), "runs", "long_pic")
    wall_limit_arg = nothing
    tfinal_arg = nothing
    dt_arg = nothing
    save_dt_arg = nothing
    nx_arg = nothing
    nv_ref_arg = nothing
    R_arg = nothing
    seed_arg = nothing
    symp_pairs_arg = nothing
    symp_every_arg = nothing
    track_cumulative_symp = true
    smoke = false
    save_particles = true

    nargs = length(args)
    i = 1
    while i <= nargs
        flag = String(args[i])
        if flag == "--smoke"
            smoke = true
            i += 1
            continue
        elseif flag == "--save-particles"
            save_particles = true
            i += 1
            continue
        elseif flag == "--no-particles"
            save_particles = false
            i += 1
            continue
        elseif flag == "--no-cum-symp"
            track_cumulative_symp = false
            i += 1
            continue
        end
        if flag in ("--case", "--tier", "--trigger", "--methods", "--reference",
            "--runs-dir", "--wall-limit", "--tfinal", "--dt", "--save-dt",
            "--nx", "--nv-ref", "--R", "--seed", "--symp-pairs", "--symp-every")
            i < nargs || throw(ArgumentError("$flag requires a value"))
            val = String(args[i + 1])
            if flag == "--case"
                case_arg = val
            elseif flag == "--tier"
                tier_arg = val
            elseif flag == "--trigger"
                trigger_arg = val
            elseif flag == "--methods"
                methods_override = _parse_methods_csv(val)
            elseif flag == "--reference"
                ref_sym = Symbol(val)
                ref_sym in VALID_REFERENCES || throw(ArgumentError(
                    "--reference must be one of $VALID_REFERENCES, got \"$val\""))
                reference_override = ref_sym
            elseif flag == "--runs-dir"
                isempty(strip(val)) &&
                    throw(ArgumentError("--runs-dir requires a non-empty directory path"))
                runs_dir = val
            elseif flag == "--wall-limit"
                wall_limit_arg = _parse_positive_float(flag, val)
            elseif flag == "--tfinal"
                tfinal_arg = _parse_positive_float(flag, val)
            elseif flag == "--dt"
                dt_arg = _parse_positive_float(flag, val)
            elseif flag == "--save-dt"
                save_dt_arg = _parse_positive_float(flag, val)
            elseif flag == "--nx"
                nx_arg = _parse_min_int(flag, val, 4)
            elseif flag == "--nv-ref"
                nv_ref_arg = _parse_min_int(flag, val, 8)
            elseif flag == "--R"
                R_arg = _parse_min_int(flag, val, 1)
            elseif flag == "--seed"
                seed_arg = _parse_min_int(flag, val, 0)
            elseif flag == "--symp-pairs"
                symp_pairs_arg = _parse_min_int(flag, val, 1)
            elseif flag == "--symp-every"
                symp_every_arg = _parse_min_int(flag, val, 0)
            end
            i += 2
        else
            throw(ArgumentError("unknown CLI flag \"$flag\""))
        end
    end

    cases = if case_arg == "all"
        collect(ALL_REALISTIC_CASES)
    else
        cs = Symbol(case_arg)
        cs in ALL_REALISTIC_CASES || throw(ArgumentError(
            "--case must be one of $ALL_REALISTIC_CASES or all, got \"$case_arg\""))
        [cs]
    end

    tiers = if tier_arg == "all"
        collect(VALID_TIERS)
    else
        ts = Symbol(tier_arg)
        ts in VALID_TIERS || throw(ArgumentError(
            "--tier must be A, B, or all, got \"$tier_arg\""))
        [ts]
    end

    triggers = if trigger_arg == "both"
        collect(VALID_TRIGGERS)
    else
        tr = Symbol(trigger_arg)
        tr in VALID_TRIGGERS || throw(ArgumentError(
            "--trigger must be fixed, adaptive, or both, got \"$trigger_arg\""))
        [tr]
    end

    reference = reference_override === nothing ? default_reference_solver() :
                reference_override
    wall_limit = wall_limit_arg === nothing ?
                 (length(tiers) == 1 ? tier_default_wall_limit(tiers[1]) : 300.0) :
                 wall_limit_arg
    tfinal = tfinal_arg === nothing ? (smoke ? 1.0 : 200.0) : tfinal_arg
    dt = dt_arg === nothing ? 0.05 : dt_arg
    save_dt = save_dt_arg === nothing ? (smoke ? 0.25 : 0.5) : save_dt_arg
    nx = nx_arg === nothing ? (smoke ? 8 : 64) : nx_arg
    nv_ref = nv_ref_arg === nothing ? (smoke ? 32 : 256) : nv_ref_arg
    R = R_arg === nothing ? (smoke ? 10 : 20) : R_arg
    seed = seed_arg === nothing ? 1234 : seed_arg
    symp_pairs = symp_pairs_arg === nothing ? 2 : symp_pairs_arg
    symp_every = symp_every_arg === nothing ? 1 : symp_every_arg
    n_hist_x = smoke ? 16 : 64
    n_hist_v = smoke ? 32 : 128

    (; cases, tiers, triggers, methods = methods_override, reference, runs_dir,
        wall_limit, wall_limit_override = wall_limit_arg, tfinal, dt, save_dt, nx, nv_ref,
        R, seed, symp_pairs, symp_every, track_cumulative_symp, n_hist_x, n_hist_v, smoke,
        save_particles)
end

function _exception_failure_result(case::ParticleRemapping.RealisticPICCase,
        method_name::String, err, wall_seconds::Float64, nx_eval::Int, nv_eval::Int;
        N::Int = length(case.markers))
    x_eval = collect(range(0.0, case.L; length = nx_eval + 1)[1:nx_eval])
    v_eval = nv_eval == 1 ? [0.0] : collect(range(-case.V, case.V; length = nv_eval))
    (; case_name = case.name, case.title, method = method_name, N, case.nx, case.dt,
        case.tfinal, case.L, case.V, case.k, case.gamma_analytic,
        status = :failure, error_class = string(nameof(typeof(err))),
        error_message = sprint(showerror, err), failed_at = 0,
        wall_seconds, time_push = 0.0, time_remap = 0.0,
        t = Float64[], x_eval, v_eval,
        f = zeros(Float32, nx_eval, nv_eval, 0), E = zeros(Float64, nx_eval, 0),
        mass = Float64[], momentum = Float64[], energy_kin = Float64[],
        energy_pot = Float64[], energy = Float64[],
        rel_mass = Float64[], rel_momentum = Float64[], rel_energy = Float64[],
        n_eff = Float64[], empty_cell_frac = Float64[], cell_rstd = Float64[],
        outside_count = Int[], max_v = Float64[],
        mode_spectrum = zeros(Float64, 0, 4), symp_cumulative = Float64[],
        remaps = NamedTuple[],
        particles_x = zeros(Float32, 0, 0),
        particles_v = zeros(Float32, 0, 0),
        particles_w = zeros(Float32, 0, 0),
        julia = string(VERSION), package = string(pkgversion(ParticleRemapping)),
        vlasovmethods = string(pkgversion(VlasovMethods)))
end

function _run_and_save_reference(case_name::Symbol, opts; io::IO = stdout)
    ref_case = ParticleRemapping.realistic_pic_case(case_name;
        N = 100, nx = opts.nx, dt = opts.dt, tfinal = opts.tfinal)
    t0 = time_ns()
    res = try
        ParticleRemapping.run_continuum_reference(ref_case;
            solver = opts.reference, nx = opts.nx, nv = opts.nv_ref,
            dt = opts.dt, save_dt = opts.save_dt)
    catch e
        e isa InterruptException && rethrow()
        elapsed = (time_ns() - t0) * 1e-9
        _exception_failure_result(ref_case, string(opts.reference), e, elapsed,
            opts.nx, opts.nv_ref; N = 0)
    end
    meta = (; case = string(case_name), case_title = ref_case.title,
        tier = "reference", trigger = "none", method = string(opts.reference),
        label = method_label(opts.reference), N = 0, nx = opts.nx, nv = opts.nv_ref,
        tfinal = opts.tfinal, smoke = opts.smoke)
    h5_path = joinpath(opts.runs_dir, string(case_name), "reference_$(opts.reference).h5")
    save_long_pic_hdf5(h5_path, res, meta)
    if opts.smoke
        load_long_pic_hdf5(h5_path)
    end
    t_reached = isempty(res.t) ? 0.0 : Float64(res.t[end])
    println(io,
        @sprintf("[%s reference_%s] status=%s frames=%d t=%.2f wall=%.2fs",
            case_name, opts.reference, res.status, length(res.t), t_reached,
            res.wall_seconds))
    flush(io)
    (; path = h5_path, result = res)
end

"""
    run_simulation_plan(opts; io = stdout) -> NamedTuple

Execute every case, continuum reference, tier, trigger, and method described by `opts`,
saving each run's HDF5 file and updating `metrics.csv` after every completed method with
explicit `flush(io)`. Continues remaining methods if one method fails or times out.
"""
function run_simulation_plan(opts; io::IO = stdout)
    written_h5 = String[]
    written_csv = String[]
    for case_name in opts.cases
        if opts.reference !== :none
            ref_out = _run_and_save_reference(case_name, opts; io)
            push!(written_h5, ref_out.path)
        end

        for tier in opts.tiers
            N = tier_particle_count(tier, opts.smoke)
            methods = opts.methods === nothing ? tier_default_methods(tier, opts.smoke) :
                      opts.methods
            wall_limit_override = hasproperty(opts, :wall_limit_override) ?
                                  opts.wall_limit_override : opts.wall_limit
            wall_limit = wall_limit_override === nothing ?
                         tier_default_wall_limit(tier) : wall_limit_override
            seed = hasproperty(opts, :seed) ? opts.seed : 1234
            case = ParticleRemapping.realistic_pic_case(case_name;
                N, seed, nx = opts.nx, dt = opts.dt, tfinal = opts.tfinal)

            for trigger_key in opts.triggers
                trigger = build_trigger(trigger_key, opts.R, opts.smoke; N)
                out_dir = joinpath(opts.runs_dir, string(case_name),
                    "$(tier)_$(trigger_key)")
                csv_path = joinpath(out_dir, "metrics.csv")
                rows = NamedTuple[]

                for method_key in methods
                    t0 = time_ns()
                    res = try
                        ParticleRemapping.run_realistic_pic(case, method_key;
                            trigger, save_dt = opts.save_dt,
                            wall_time_limit = wall_limit,
                            n_hist_x = opts.n_hist_x, n_hist_v = opts.n_hist_v,
                            symp_pairs = opts.symp_pairs, symp_every = opts.symp_every,
                            track_cumulative_symp = opts.track_cumulative_symp,
                            save_particles = opts.save_particles)
                    catch e
                        e isa InterruptException && rethrow()
                        elapsed = (time_ns() - t0) * 1e-9
                        _exception_failure_result(case, string(method_key), e, elapsed,
                            opts.n_hist_x, opts.n_hist_v)
                    end

                    meta = (; case = string(case_name), case_title = case.title,
                        tier = string(tier), trigger = string(trigger_key),
                        method = string(method_key), label = method_label(method_key),
                        smoke = opts.smoke)
                    h5_path = joinpath(out_dir, "$(method_key).h5")
                    save_long_pic_hdf5(h5_path, res, meta)
                    if opts.smoke
                        load_long_pic_hdf5(h5_path)
                    end
                    push!(written_h5, h5_path)

                    row = metrics_row(res, meta)
                    push!(rows, row)
                    write_metrics_csv(csv_path, rows)

                    println(io,
                        @sprintf("[%s %s_%s %s] status=%s t=%.2f remaps=%d max_dE=%.3e wall=%.2fs",
                            case_name, tier, trigger_key, method_key, row.status,
                            row.t_reached, row.n_remaps, row.max_rel_energy,
                            row.wall_seconds))
                    flush(io)
                end
                push!(written_csv, csv_path)
            end
        end
    end
    (; h5_paths = written_h5, csv_paths = written_csv)
end

function main(args = ARGS; io::IO = stdout)
    opts = parse_simulate_args(args)
    run_simulation_plan(opts; io)
end

if abspath(PROGRAM_FILE) == @__FILE__
    main(ARGS)
end
