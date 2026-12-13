# HDF5 and CSV I/O layer for realistic long-time 1D1V Vlasov–Poisson PIC benchmarks and
# continuum reference runs.

using Dates
using HDF5

const VALID_RUN_STATUSES = ("success", "failure", "timeout")

const LONG_PIC_METHOD_LABELS = Dict{String, String}(
    "none" => "No Remap",
    "gauge" => "Gauge Rezoning",
    "sliced" => "Sliced Quantile",
    "projection" => "Projection (Kick-Drift)",
    "projection_charge" => "Projection + Charge",
    "nonseparable" => "Non-Separable Projection",
    "nonseparable_charge" => "Non-Separable + Charge",
    "grid_lumped" => "Grid Resample (Lumped)",
    "grid_m4prime" => "Grid Remesh (M4')",
    "fe_projection" => "Conservative FE Projection",
    "moment_merge_split" => "Moment Merge/Split",
    "grid_arakawa" => "Grid Arakawa (RK4)",
    "spline_galerkin" => "Spline Galerkin (Midpoint)"
)

const REQUIRED_HDF5_DATASETS = (
    "t", "x_eval", "v_eval", "f", "E",
    "mass", "momentum", "energy_kin", "energy_pot", "energy",
    "rel_mass", "rel_momentum", "rel_energy",
    "symp_cumulative", "remap_steps", "remap_times",
    "symp_open_loop", "symp_closed_loop",
    "remap_dK", "remap_dW", "remap_dE",
    "n_eff", "empty_cell_frac", "cell_rstd", "outside_count", "max_v",
    "mode_spectrum"
)

const REQUIRED_HDF5_ATTRIBUTES = (
    "case", "case_title", "tier", "trigger", "method", "label",
    "status", "error_class", "error_message", "failed_at",
    "N", "nx", "dt", "tfinal", "L", "V", "k_wave", "gamma_analytic",
    "wall_seconds", "julia_version", "package_version", "vlasovmethods_version",
    "smoke", "timestamp"
)

const METRICS_CSV_COLUMNS = (
    :case, :tier, :trigger, :method, :label, :status, :error_class, :failed_at,
    :N, :nx, :dt, :tfinal, :t_reached, :n_frames, :n_remaps,
    :max_rel_mass, :final_rel_mass, :max_rel_momentum, :final_rel_momentum,
    :max_rel_energy, :post_remap_max_rel_energy, :final_rel_energy,
    :max_symp_open, :max_symp_closed, :final_symp_cumulative, :max_remap_dE,
    :min_n_eff, :max_empty_cell_frac, :max_cell_rstd, :max_outside_count, :max_v,
    :wall_seconds, :time_push, :time_remap, :smoke
)

"""
    method_label(method) -> String

Return the human-readable plot label for a PIC method or continuum solver key.
"""
function method_label(method)
    key = string(method)
    get(LONG_PIC_METHOD_LABELS, key, key)
end

function _meta_get(meta, key::Symbol, default)
    if meta isa AbstractDict
        val = get(meta, key, get(meta, string(key), default))
        return val === nothing ? default : val
    elseif hasproperty(meta, key)
        val = getproperty(meta, key)
        return val === nothing ? default : val
    else
        return default
    end
end

function _result_get(result, key::Symbol, default)
    if hasproperty(result, key)
        return getproperty(result, key)
    else
        return default
    end
end

function _encode_status(status)
    s = string(status)
    s in VALID_RUN_STATUSES || throw(ArgumentError(
        "status must be one of $VALID_RUN_STATUSES, got \"$s\""))
    s
end

function _encode_optional_string(val)
    val === nothing ? "" : String(string(val))
end

function _encode_optional_int(val)
    val === nothing ? 0 : Int(val)
end

function _compute_relative_conservation(mass::Vector{Float64}, momentum::Vector{Float64},
        energy_kin::Vector{Float64}, energy::Vector{Float64})
    nf = length(mass)
    if nf == 0
        return Float64[], Float64[], Float64[]
    end
    M0 = mass[1]
    P0 = momentum[1]
    E0 = energy[1]
    Ekin0 = energy_kin[1]
    rel_mass = abs.(mass .- M0) ./ max(abs(M0), 1e-16)
    v_th = M0 > 0.0 && Ekin0 > 0.0 ? sqrt(2.0 * Ekin0 / M0) : 1.0
    P_scale = abs(P0) > 1e-2 * abs(M0) * v_th ? abs(P0) : max(abs(M0) * v_th, 1e-16)
    rel_momentum = abs.(momentum .- P0) ./ P_scale
    rel_energy = abs.(energy .- E0) ./ max(abs(E0), 1e-16)
    rel_mass, rel_momentum, rel_energy
end

function _continuum_mode_spectrum(f::Array{Float32, 3}, x_eval::Vector{Float64},
        v_eval::Vector{Float64}, L::Float64, V::Float64, n_modes::Int = 4)
    nx_e, nv_e, nf = size(f)
    length(x_eval) == nx_e || throw(DimensionMismatch(
        "x_eval has length $(length(x_eval)), expected $nx_e"))
    length(v_eval) == nv_e || throw(DimensionMismatch(
        "v_eval has length $(length(v_eval)), expected $nv_e"))
    modes = zeros(Float64, nf, n_modes)
    (nx_e == 0 || nv_e == 0 || nf == 0) && return modes
    hx = L / nx_e
    hv = nv_e > 1 ? (2.0 * V) / (nv_e - 1) : 2.0 * V
    k0 = 2.0 * Float64(pi) / L
    invL = inv(L)
    rho = Vector{Float64}(undef, nx_e)
    for j in 1:nf
        @inbounds for ix in 1:nx_e
            s = 0.0
            for iv in 1:nv_e
                s += Float64(f[ix, iv, j])
            end
            rho[ix] = s * hv
        end
        for m in 1:n_modes
            km = m * k0
            re = 0.0
            im_part = 0.0
            finite_mode = true
            @inbounds for ix in 1:nx_e
                r = rho[ix]
                arg = km * x_eval[ix]
                if !(isfinite(r) && isfinite(arg))
                    finite_mode = false
                    break
                end
                si, ci = sincos(arg)
                re += r * hx * ci
                im_part -= r * hx * si
            end
            modes[j, m] = finite_mode ? hypot(re, im_part) * invL : NaN
        end
    end
    modes
end

function _extract_remap_vectors(result)
    if hasproperty(result, :remap_steps)
        remap_steps = collect(Int, result.remap_steps)
        remap_times = collect(Float64, result.remap_times)
        symp_open_loop = collect(Float64, result.symp_open_loop)
        symp_closed_loop = collect(Float64, result.symp_closed_loop)
        remap_dK = collect(Float64, result.remap_dK)
        remap_dW = collect(Float64, result.remap_dW)
        remap_dE = collect(Float64, result.remap_dE)
        return (; remap_steps, remap_times, symp_open_loop, symp_closed_loop,
            remap_dK, remap_dW, remap_dE)
    end
    remaps = _result_get(result, :remaps, NamedTuple[])
    remap_steps = Int[Int(r.step) for r in remaps]
    remap_times = Float64[Float64(r.t) for r in remaps]
    symp_open_loop = Float64[Float64(r.symp_open_loop) for r in remaps]
    symp_closed_loop = Float64[Float64(r.symp_closed_loop) for r in remaps]
    remap_dK = Float64[Float64(r.dK) for r in remaps]
    remap_dW = Float64[Float64(r.dW) for r in remaps]
    remap_dE = Float64[Float64(r.dE) for r in remaps]
    (; remap_steps, remap_times, symp_open_loop, symp_closed_loop,
        remap_dK, remap_dW, remap_dE)
end

function _validate_array_shapes(t, x_eval, v_eval, f, E, series::NamedTuple,
        mode_spectrum, rm::NamedTuple)
    nf = length(t)
    nx_e = length(x_eval)
    nv_e = length(v_eval)
    size(f) == (nx_e, nv_e, nf) || throw(DimensionMismatch(
        "f has size $(size(f)), expected ($nx_e, $nv_e, $nf)"))
    size(E) == (nx_e, nf) || throw(DimensionMismatch(
        "E has size $(size(E)), expected ($nx_e, $nf)"))
    size(mode_spectrum, 1) == nf || throw(DimensionMismatch(
        "mode_spectrum has $(size(mode_spectrum, 1)) rows, expected $nf"))
    for (name, arr) in pairs(series)
        length(arr) == nf || throw(DimensionMismatch(
            "$name has length $(length(arr)), expected $nf"))
    end
    nr = length(rm.remap_steps)
    for (name, arr) in pairs(rm)
        length(arr) == nr || throw(DimensionMismatch(
            "$name has length $(length(arr)), expected $nr"))
    end
    nothing
end

function _normalize_for_hdf5(result, meta)
    t = collect(Float64, result.t)
    x_eval = collect(Float64, result.x_eval)
    v_eval = collect(Float64, result.v_eval)
    f = Array{Float32, 3}(result.f)
    E = Matrix{Float64}(result.E)
    mass = collect(Float64, result.mass)
    momentum = collect(Float64, result.momentum)
    energy_kin = collect(Float64, result.energy_kin)
    energy_pot = collect(Float64, result.energy_pot)
    energy = collect(Float64, result.energy)
    nf = length(t)

    L = Float64(_meta_get(meta, :L, result.L))
    V = Float64(_meta_get(meta, :V, result.V))

    rel_mass, rel_momentum, rel_energy = if hasproperty(result, :rel_mass) &&
                                            hasproperty(result, :rel_momentum) &&
                                            hasproperty(result, :rel_energy)
        (collect(Float64, result.rel_mass), collect(Float64, result.rel_momentum),
            collect(Float64, result.rel_energy))
    else
        _compute_relative_conservation(mass, momentum, energy_kin, energy)
    end

    symp_cumulative = hasproperty(result, :symp_cumulative) ?
                      collect(Float64, result.symp_cumulative) : fill(NaN, nf)
    n_eff = hasproperty(result, :n_eff) ? collect(Float64, result.n_eff) : fill(NaN, nf)
    empty_cell_frac = hasproperty(result, :empty_cell_frac) ?
                      collect(Float64, result.empty_cell_frac) : fill(NaN, nf)
    cell_rstd = hasproperty(result, :cell_rstd) ?
                collect(Float64, result.cell_rstd) : fill(NaN, nf)
    outside_count = hasproperty(result, :outside_count) ?
                    collect(Int, result.outside_count) : zeros(Int, nf)
    max_v = hasproperty(result, :max_v) ?
            collect(Float64, result.max_v) : fill(V, nf)
    mode_spectrum = hasproperty(result, :mode_spectrum) ?
                    Matrix{Float64}(result.mode_spectrum) :
                    _continuum_mode_spectrum(f, x_eval, v_eval, L, V)

    rm = _extract_remap_vectors(result)
    series = (; mass, momentum, energy_kin, energy_pot, energy,
        rel_mass, rel_momentum, rel_energy, symp_cumulative,
        n_eff, empty_cell_frac, cell_rstd, outside_count, max_v)
    _validate_array_shapes(t, x_eval, v_eval, f, E, series, mode_spectrum, rm)

    status_str = _encode_status(_meta_get(meta, :status, result.status))
    method_str = string(_meta_get(meta, :method,
        hasproperty(result, :method) ? result.method :
        _result_get(result, :solver, "unknown")))
    case_str = string(_meta_get(meta, :case,
        _result_get(result, :case_name, _result_get(result, :case, "unknown"))))
    case_title = string(_meta_get(meta, :case_title,
        _result_get(result, :case_title, _result_get(result, :title, case_str))))
    tier_str = string(_meta_get(meta, :tier,
        _result_get(result, :tier,
            hasproperty(result, :solver) && !hasproperty(result, :remaps) ? "reference" :
            "A")))
    trigger_str = string(_meta_get(meta, :trigger, _result_get(result, :trigger, "none")))
    label_str = string(_meta_get(meta, :label,
        _result_get(result, :label, method_label(method_str))))
    error_class = _encode_optional_string(
        _meta_get(meta, :error_class, _result_get(result, :error_class, nothing)))
    error_message = _encode_optional_string(
        _meta_get(meta, :error_message, _result_get(result, :error_message, nothing)))
    failed_at = _encode_optional_int(
        _meta_get(meta, :failed_at, _result_get(result, :failed_at, nothing)))
    N_val = Int(_meta_get(meta, :N, _result_get(result, :N, 0)))
    nx_val = Int(_meta_get(meta, :nx, _result_get(result, :nx, length(x_eval))))
    nv_val = Int(_meta_get(meta, :nv, _result_get(result, :nv, length(v_eval))))
    dt_val = Float64(_meta_get(meta, :dt, result.dt))
    tfinal_default = hasproperty(result, :tfinal) ? Float64(result.tfinal) :
                     (isempty(t) ? 0.0 : Float64(t[end]))
    tfinal_val = Float64(_meta_get(meta, :tfinal, tfinal_default))
    k_wave = Float64(_meta_get(meta, :k_wave,
        _result_get(result, :k_wave, _result_get(result, :k, NaN))))
    gamma_analytic = Float64(
        _meta_get(meta, :gamma_analytic, _result_get(result, :gamma_analytic, NaN)))
    wall_seconds = Float64(
        _meta_get(meta, :wall_seconds, _result_get(result, :wall_seconds, NaN)))
    time_push = Float64(_meta_get(meta, :time_push, _result_get(result, :time_push, NaN)))
    time_remap = Float64(_meta_get(meta, :time_remap, _result_get(result, :time_remap, NaN)))
    julia_version = string(_meta_get(meta, :julia_version,
        _result_get(result, :julia_version, _result_get(result, :julia, string(VERSION)))))
    package_version = string(_meta_get(meta, :package_version,
        _result_get(result, :package_version, _result_get(result, :package, "unknown"))))
    vlasovmethods_version = string(_meta_get(meta, :vlasovmethods_version,
        _result_get(result, :vlasovmethods_version,
            _result_get(result, :vlasovmethods, "unknown"))))
    smoke_flag = Bool(_meta_get(meta, :smoke, _result_get(result, :smoke, false)))
    timestamp = string(_meta_get(meta, :timestamp,
        _result_get(result, :timestamp,
            Dates.format(now(), dateformat"yyyy-mm-ddTHH:MM:SS"))))

    is_loaded = hasproperty(result, :remap_steps)
    casimir_l2 = if hasproperty(result, :casimir_l2) &&
                    !(is_loaded && isempty(result.casimir_l2))
        collect(Float64, result.casimir_l2)
    else
        nothing
    end
    entropy_boltzmann = if hasproperty(result, :entropy_boltzmann) &&
                           !(is_loaded && isempty(result.entropy_boltzmann))
        collect(Float64, result.entropy_boltzmann)
    else
        nothing
    end
    if casimir_l2 !== nothing && length(casimir_l2) != nf
        throw(DimensionMismatch(
            "casimir_l2 has length $(length(casimir_l2)), expected $nf"))
    end
    if entropy_boltzmann !== nothing && length(entropy_boltzmann) != nf
        throw(DimensionMismatch(
            "entropy_boltzmann has length $(length(entropy_boltzmann)), expected $nf"))
    end

    has_px = hasproperty(result, :particles_x) && result.particles_x !== nothing &&
             !isempty(result.particles_x)
    has_pv = hasproperty(result, :particles_v) && result.particles_v !== nothing &&
             !isempty(result.particles_v)
    has_pw = hasproperty(result, :particles_w) && result.particles_w !== nothing &&
             !isempty(result.particles_w)
    if has_px || has_pv || has_pw
        (has_px && has_pv && has_pw) || throw(ArgumentError(
            "particles_x, particles_v, and particles_w must all be present and non-empty together"))
        particles_x = Matrix{Float32}(result.particles_x)
        particles_v = Matrix{Float32}(result.particles_v)
        particles_w = Matrix{Float32}(result.particles_w)
        n_part = size(particles_x, 1)
        size(particles_x) == (n_part, nf) || throw(DimensionMismatch(
            "particles_x has size $(size(particles_x)), expected ($n_part, $nf)"))
        size(particles_v) == (n_part, nf) || throw(DimensionMismatch(
            "particles_v has size $(size(particles_v)), expected ($n_part, $nf)"))
        size(particles_w) == (n_part, nf) || throw(DimensionMismatch(
            "particles_w has size $(size(particles_w)), expected ($n_part, $nf)"))
    else
        particles_x = nothing
        particles_v = nothing
        particles_w = nothing
    end

    (; t, x_eval, v_eval, f, E, series, mode_spectrum, rm, casimir_l2, entropy_boltzmann,
        particles_x, particles_v, particles_w,
        attrs = (; case = case_str, case_title, tier = tier_str, trigger = trigger_str,
            method = method_str, label = label_str, status = status_str,
            error_class, error_message, failed_at, N = N_val, nx = nx_val, nv = nv_val,
            dt = dt_val, tfinal = tfinal_val, L, V, k_wave, gamma_analytic,
            wall_seconds, time_push, time_remap, n_remaps = length(rm.remap_steps),
            julia_version, package_version, vlasovmethods_version,
            smoke = smoke_flag, timestamp))
end

"""
    save_long_pic_hdf5(path, result, meta = NamedTuple()) -> String

Persist a realistic PIC or continuum reference `result` and run `meta` to an HDF5 file at
`path`. Converts `Symbol`/`Nothing` metadata fields to HDF5-safe strings and integer
sentinels, writes concrete `Int[]`/`Float64[]` for empty remap arrays, and writes atomically
via a temporary file in the target directory.
"""
function save_long_pic_hdf5(path::AbstractString, result, meta = NamedTuple())
    isempty(strip(path)) &&
        throw(ArgumentError("save_long_pic_hdf5 needs a non-empty path"))
    norm = _normalize_for_hdf5(result, meta)
    dir = dirname(abspath(path))
    mkpath(dir)
    tmp = path * ".tmp.$(getpid())"
    try
        h5open(tmp, "w") do h5
            h5["t"] = norm.t
            h5["x_eval"] = norm.x_eval
            h5["v_eval"] = norm.v_eval
            h5["f"] = norm.f
            h5["E"] = norm.E
            h5["mass"] = norm.series.mass
            h5["momentum"] = norm.series.momentum
            h5["energy_kin"] = norm.series.energy_kin
            h5["energy_pot"] = norm.series.energy_pot
            h5["energy"] = norm.series.energy
            h5["rel_mass"] = norm.series.rel_mass
            h5["rel_momentum"] = norm.series.rel_momentum
            h5["rel_energy"] = norm.series.rel_energy
            h5["symp_cumulative"] = norm.series.symp_cumulative
            h5["remap_steps"] = norm.rm.remap_steps
            h5["remap_times"] = norm.rm.remap_times
            h5["symp_open_loop"] = norm.rm.symp_open_loop
            h5["symp_closed_loop"] = norm.rm.symp_closed_loop
            h5["remap_dK"] = norm.rm.remap_dK
            h5["remap_dW"] = norm.rm.remap_dW
            h5["remap_dE"] = norm.rm.remap_dE
            h5["n_eff"] = norm.series.n_eff
            h5["empty_cell_frac"] = norm.series.empty_cell_frac
            h5["cell_rstd"] = norm.series.cell_rstd
            h5["outside_count"] = norm.series.outside_count
            h5["max_v"] = norm.series.max_v
            h5["mode_spectrum"] = norm.mode_spectrum
            if norm.casimir_l2 !== nothing
                h5["casimir_l2"] = norm.casimir_l2
            end
            if norm.entropy_boltzmann !== nothing
                h5["entropy_boltzmann"] = norm.entropy_boltzmann
            end
            if norm.particles_x !== nothing
                h5["particles_x", compress = 3] = norm.particles_x
                h5["particles_v", compress = 3] = norm.particles_v
                h5["particles_w", compress = 3] = norm.particles_w
            end

            a = attrs(h5)
            na = norm.attrs
            a["case"] = na.case
            a["case_title"] = na.case_title
            a["tier"] = na.tier
            a["trigger"] = na.trigger
            a["method"] = na.method
            a["label"] = na.label
            a["status"] = na.status
            a["error_class"] = na.error_class
            a["error_message"] = na.error_message
            a["failed_at"] = na.failed_at
            a["N"] = na.N
            a["nx"] = na.nx
            a["nv"] = na.nv
            a["dt"] = na.dt
            a["tfinal"] = na.tfinal
            a["L"] = na.L
            a["V"] = na.V
            a["k_wave"] = na.k_wave
            a["gamma_analytic"] = na.gamma_analytic
            a["wall_seconds"] = na.wall_seconds
            a["time_push"] = na.time_push
            a["time_remap"] = na.time_remap
            a["n_remaps"] = na.n_remaps
            a["julia_version"] = na.julia_version
            a["package_version"] = na.package_version
            a["vlasovmethods_version"] = na.vlasovmethods_version
            a["smoke"] = na.smoke ? 1 : 0
            a["timestamp"] = na.timestamp
        end
        mv(tmp, path; force = true)
    catch
        rm(tmp; force = true)
        rethrow()
    end
    String(path)
end

"""
    load_long_pic_hdf5(path) -> NamedTuple

Load a long-time PIC or continuum reference HDF5 file written by `save_long_pic_hdf5`,
validating that every required dataset and metadata attribute is present and that all array
dimensions match.
"""
function load_long_pic_hdf5(path::AbstractString)
    isfile(path) || throw(ArgumentError("HDF5 file not found: $path"))
    h5open(path, "r") do h5
        for ds in REQUIRED_HDF5_DATASETS
            haskey(h5, ds) || throw(ArgumentError(
                "HDF5 file $path is missing required dataset \"$ds\""))
        end
        a = attrs(h5)
        for attr in REQUIRED_HDF5_ATTRIBUTES
            haskey(a, attr) || throw(ArgumentError(
                "HDF5 file $path is missing required attribute \"$attr\""))
        end

        status = _encode_status(String(read_attribute(h5, "status")))
        t = collect(Float64, read(h5["t"]))
        x_eval = collect(Float64, read(h5["x_eval"]))
        v_eval = collect(Float64, read(h5["v_eval"]))
        f = Array{Float32, 3}(read(h5["f"]))
        E = Matrix{Float64}(read(h5["E"]))
        mass = collect(Float64, read(h5["mass"]))
        momentum = collect(Float64, read(h5["momentum"]))
        energy_kin = collect(Float64, read(h5["energy_kin"]))
        energy_pot = collect(Float64, read(h5["energy_pot"]))
        energy = collect(Float64, read(h5["energy"]))
        rel_mass = collect(Float64, read(h5["rel_mass"]))
        rel_momentum = collect(Float64, read(h5["rel_momentum"]))
        rel_energy = collect(Float64, read(h5["rel_energy"]))
        symp_cumulative = collect(Float64, read(h5["symp_cumulative"]))
        remap_steps = collect(Int, read(h5["remap_steps"]))
        remap_times = collect(Float64, read(h5["remap_times"]))
        symp_open_loop = collect(Float64, read(h5["symp_open_loop"]))
        symp_closed_loop = collect(Float64, read(h5["symp_closed_loop"]))
        remap_dK = collect(Float64, read(h5["remap_dK"]))
        remap_dW = collect(Float64, read(h5["remap_dW"]))
        remap_dE = collect(Float64, read(h5["remap_dE"]))
        n_eff = collect(Float64, read(h5["n_eff"]))
        empty_cell_frac = collect(Float64, read(h5["empty_cell_frac"]))
        cell_rstd = collect(Float64, read(h5["cell_rstd"]))
        outside_count = collect(Int, read(h5["outside_count"]))
        max_v = collect(Float64, read(h5["max_v"]))
        mode_spectrum = Matrix{Float64}(read(h5["mode_spectrum"]))

        series = (; mass, momentum, energy_kin, energy_pot, energy,
            rel_mass, rel_momentum, rel_energy, symp_cumulative,
            n_eff, empty_cell_frac, cell_rstd, outside_count, max_v)
        rm = (; remap_steps, remap_times, symp_open_loop, symp_closed_loop,
            remap_dK, remap_dW, remap_dE)
        _validate_array_shapes(t, x_eval, v_eval, f, E, series, mode_spectrum, rm)

        nf = length(t)
        casimir_l2 = haskey(h5, "casimir_l2") ?
                     collect(Float64, read(h5["casimir_l2"])) : Float64[]
        entropy_boltzmann = haskey(h5, "entropy_boltzmann") ?
                            collect(Float64, read(h5["entropy_boltzmann"])) : Float64[]
        if haskey(h5, "casimir_l2") && length(casimir_l2) != nf
            throw(DimensionMismatch(
                "casimir_l2 has length $(length(casimir_l2)), expected $nf"))
        end
        if haskey(h5, "entropy_boltzmann") && length(entropy_boltzmann) != nf
            throw(DimensionMismatch(
                "entropy_boltzmann has length $(length(entropy_boltzmann)), expected $nf"))
        end

        has_px = haskey(h5, "particles_x")
        has_pv = haskey(h5, "particles_v")
        has_pw = haskey(h5, "particles_w")
        if has_px || has_pv || has_pw
            (has_px && has_pv && has_pw) || throw(ArgumentError(
                "HDF5 file $path has incomplete particle datasets " *
                "(need particles_x, particles_v, particles_w)"))
            particles_x = Matrix{Float32}(read(h5["particles_x"]))
            particles_v = Matrix{Float32}(read(h5["particles_v"]))
            particles_w = Matrix{Float32}(read(h5["particles_w"]))
            n_part = size(particles_x, 1)
            size(particles_x) == (n_part, nf) || throw(DimensionMismatch(
                "particles_x has size $(size(particles_x)), expected ($n_part, $nf)"))
            size(particles_v) == (n_part, nf) || throw(DimensionMismatch(
                "particles_v has size $(size(particles_v)), expected ($n_part, $nf)"))
            size(particles_w) == (n_part, nf) || throw(DimensionMismatch(
                "particles_w has size $(size(particles_w)), expected ($n_part, $nf)"))
        else
            particles_x = zeros(Float32, 0, 0)
            particles_v = zeros(Float32, 0, 0)
            particles_w = zeros(Float32, 0, 0)
        end
        has_particles = !isempty(particles_x)

        (; case = String(read_attribute(h5, "case")),
            case_title = String(read_attribute(h5, "case_title")),
            tier = String(read_attribute(h5, "tier")),
            trigger = String(read_attribute(h5, "trigger")),
            method = String(read_attribute(h5, "method")),
            label = String(read_attribute(h5, "label")),
            status,
            error_class = String(read_attribute(h5, "error_class")),
            error_message = String(read_attribute(h5, "error_message")),
            failed_at = Int(read_attribute(h5, "failed_at")),
            N = Int(read_attribute(h5, "N")),
            nx = Int(read_attribute(h5, "nx")),
            nv = haskey(a, "nv") ? Int(read_attribute(h5, "nv")) : length(v_eval),
            dt = Float64(read_attribute(h5, "dt")),
            tfinal = Float64(read_attribute(h5, "tfinal")),
            L = Float64(read_attribute(h5, "L")),
            V = Float64(read_attribute(h5, "V")),
            k_wave = Float64(read_attribute(h5, "k_wave")),
            gamma_analytic = Float64(read_attribute(h5, "gamma_analytic")),
            wall_seconds = Float64(read_attribute(h5, "wall_seconds")),
            time_push = haskey(a, "time_push") ? Float64(read_attribute(h5, "time_push")) :
                        NaN,
            time_remap = haskey(a, "time_remap") ?
                         Float64(read_attribute(h5, "time_remap")) : NaN,
            n_remaps = length(remap_steps),
            julia_version = String(read_attribute(h5, "julia_version")),
            package_version = String(read_attribute(h5, "package_version")),
            vlasovmethods_version = String(read_attribute(h5, "vlasovmethods_version")),
            smoke = Int(read_attribute(h5, "smoke")) != 0,
            timestamp = String(read_attribute(h5, "timestamp")),
            t, x_eval, v_eval, f, E,
            mass, momentum, energy_kin, energy_pot, energy,
            rel_mass, rel_momentum, rel_energy,
            symp_cumulative, remap_steps, remap_times,
            symp_open_loop, symp_closed_loop,
            remap_dK, remap_dW, remap_dE,
            n_eff, empty_cell_frac, cell_rstd, outside_count, max_v,
            mode_spectrum, casimir_l2, entropy_boltzmann,
            particles_x, particles_v, particles_w, has_particles)
    end
end

function _finite_max(v::AbstractVector{<:Real}; absval::Bool = false)
    best = NaN
    has_val = false
    for x in v
        fx = absval ? abs(Float64(x)) : Float64(x)
        isfinite(fx) || continue
        if !has_val || fx > best
            best = fx
            has_val = true
        end
    end
    best
end

function _finite_min(v::AbstractVector{<:Real})
    best = NaN
    has_val = false
    for x in v
        fx = Float64(x)
        isfinite(fx) || continue
        if !has_val || fx < best
            best = fx
            has_val = true
        end
    end
    best
end

function _last_or_nan(v::AbstractVector{<:Real})
    isempty(v) ? NaN : Float64(v[end])
end

function _post_remap_max(t::AbstractVector{<:Real}, vals::AbstractVector{<:Real},
        remap_times::AbstractVector{<:Real})
    (isempty(remap_times) || isempty(t) || isempty(vals)) && return NaN
    t_first = _finite_min(remap_times)
    isfinite(t_first) || return NaN
    best = NaN
    @inbounds for i in eachindex(t, vals)
        ti = Float64(t[i])
        vi = Float64(vals[i])
        if isfinite(ti) && ti >= t_first && isfinite(vi) && (!isfinite(best) || vi > best)
            best = vi
        end
    end
    best
end

"""
    metrics_row(result, meta = NamedTuple()) -> NamedTuple

Extract a single flat summary row matching `METRICS_CSV_COLUMNS` from a PIC or continuum
result and metadata.
"""
function metrics_row(result, meta = NamedTuple())
    norm = _normalize_for_hdf5(result, meta)
    na = norm.attrs
    s = norm.series
    rm = norm.rm
    (; case = na.case, tier = na.tier, trigger = na.trigger, method = na.method,
        label = na.label, status = na.status, error_class = na.error_class,
        failed_at = na.failed_at, N = na.N, nx = na.nx, dt = na.dt, tfinal = na.tfinal,
        t_reached = _last_or_nan(norm.t), n_frames = length(norm.t),
        n_remaps = length(rm.remap_steps),
        max_rel_mass = _finite_max(s.rel_mass),
        final_rel_mass = _last_or_nan(s.rel_mass),
        max_rel_momentum = _finite_max(s.rel_momentum),
        final_rel_momentum = _last_or_nan(s.rel_momentum),
        max_rel_energy = _finite_max(s.rel_energy),
        post_remap_max_rel_energy = _post_remap_max(norm.t, s.rel_energy, rm.remap_times),
        final_rel_energy = _last_or_nan(s.rel_energy),
        max_symp_open = _finite_max(rm.symp_open_loop),
        max_symp_closed = _finite_max(rm.symp_closed_loop),
        final_symp_cumulative = _last_or_nan(s.symp_cumulative),
        max_remap_dE = _finite_max(rm.remap_dE; absval = true),
        min_n_eff = _finite_min(s.n_eff),
        max_empty_cell_frac = _finite_max(s.empty_cell_frac),
        max_cell_rstd = _finite_max(s.cell_rstd),
        max_outside_count = isempty(s.outside_count) ? 0 : maximum(s.outside_count),
        max_v = _finite_max(s.max_v),
        wall_seconds = na.wall_seconds,
        time_push = na.time_push,
        time_remap = na.time_remap,
        smoke = na.smoke)
end

_csv_escape(::Union{Nothing, Missing}) = ""
function _csv_escape(x::AbstractString)
    any(c -> c in (',', '"', '\n', '\r'), x) ? "\"" * replace(x, "\"" => "\"\"") * "\"" : x
end
_csv_escape(x) = string(x)

"""
    write_metrics_csv(path, rows; columns = METRICS_CSV_COLUMNS) -> String

Write summary `rows` (one row per executed run) to a comma-separated file at `path`.
"""
function write_metrics_csv(path::AbstractString, rows; columns = METRICS_CSV_COLUMNS)
    isempty(strip(path)) && throw(ArgumentError("write_metrics_csv needs a non-empty path"))
    mkpath(dirname(abspath(path)))
    open(path, "w") do io
        println(io, join(columns, ","))
        for row in rows
            fields = (_csv_escape(hasproperty(row, c) ? getproperty(row, c) :
                                  (row isa AbstractDict ? get(row, c, nothing) : nothing))
            for c in columns)
            println(io, join(fields, ","))
        end
        flush(io)
    end
    String(path)
end
