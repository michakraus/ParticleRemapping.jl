# Long-time self-consistent Vlasov–Poisson driver for family P (:P1, :P2, :P3): records total
# energy, kinetic energy, electrostatic field energy, total momentum, relative energy drift,
# momentum drift, spatial Fourier mode spectrum, nonlinear saturation summary, and per-remap
# diagnostics over hundreds of plasma periods.

function _check_long_pic_case(case::StandardCase)
    case.family in (:P1, :P2, :P3) || throw(ArgumentError(
        "run_long_pic needs a case of the family :P1, :P2 or :P3, got :$(case.family)"))
    case
end

_long_pic_steps(case::StandardCase) = _check_long_pic_case(case).parameters.steps

function _check_long_pic_options(steps::Integer, sample_every::Integer, n_modes::Integer)
    steps >= 1 || throw(ArgumentError("run_long_pic needs steps >= 1, got steps = $steps"))
    sample_every >= 1 || throw(ArgumentError(
        "run_long_pic needs sample_every >= 1, got sample_every = $sample_every"))
    n_modes >= 1 ||
        throw(ArgumentError("run_long_pic needs n_modes >= 1, got n_modes = $n_modes"))
end

# Exact discrete Fourier amplitudes |L⁻¹ Σ_a w_a exp(-i m (2π / L) x_a)| for m = 1:n_modes.
function _mode_amplitudes(x::AbstractVector{Float64}, w::AbstractVector{Float64},
        L::Float64, n_modes::Int)
    row = Vector{Float64}(undef, n_modes)
    k0 = 2 * Float64(pi) / L
    invL = inv(L)
    for m in 1:n_modes
        km = m * k0
        re = zero(L)
        im_part = zero(L)
        finite_mode = true
        @inbounds for a in eachindex(x, w)
            arg = km * x[a]
            wa = w[a]
            if !(isfinite(arg) && isfinite(wa))
                finite_mode = false
                break
            end
            s, c = sincos(arg)
            re += wa * c
            im_part -= wa * s
        end
        row[m] = finite_mode ? hypot(re, im_part) * invL : NaN
    end
    row
end

function _record_long!(hist, k::Int, Wk::Float64, x::Vector{Float64}, v::Vector{Float64},
        w::Vector{Float64}, m::Float64)
    mk = Markers(x, v, w, m)
    Kk = Float64(kinetic_energy(mk))
    Pk = Float64(total_momentum(mk))
    push!(hist.t, k * hist.dt)
    push!(hist.W, Wk)
    push!(hist.K, Kk)
    push!(hist.E, Kk + Wk)
    push!(hist.P, Pk)
    push!(hist.modes, _mode_amplitudes(x, w, hist.L, hist.n_modes))
    nothing
end

function _saturation_summary(t::Vector{Float64}, W::Vector{Float64})
    finite_idx = findall(isfinite, W)
    if isempty(finite_idx)
        return (; W_max = NaN, t_max = NaN, W_late_mean = NaN, W_late_std = NaN)
    end
    best = finite_idx[argmax(@view W[finite_idx])]
    W_max = W[best]
    t_max = t[best]
    t_half = t[end] / 2
    W_late = [W[j] for j in eachindex(t) if t[j] >= t_half && isfinite(W[j])]
    if isempty(W_late)
        return (; W_max, t_max, W_late_mean = NaN, W_late_std = NaN)
    end
    W_late_mean = sum(W_late) / length(W_late)
    var_late = zero(W_late_mean)
    for wv in W_late
        d = wv - W_late_mean
        var_late += d * d
    end
    W_late_std = sqrt(var_late / length(W_late))
    (; W_max, t_max, W_late_mean, W_late_std)
end

function _march_long(case::StandardCase, steps::Int, sample_every::Int, n_modes::Int,
        method, R::Int)
    p = case.parameters
    L = Float64(case.L)
    dt = Float64(p.dt)
    hL = L / 2
    x = Float64.(case.markers.x) .+ hL
    v = Float64.(case.markers.v)
    w = Float64.(case.markers.w)
    m = Float64(case.markers.m)
    a = zeros(Float64, length(x))
    PS = VlasovMethods.PoissonSolvers
    field = PoissonField(PS.Potential(PS.PeriodicBasisSpline((0.0, L), p.degree + 1, p.cells)))
    hist = (;
        t = Float64[], W = Float64[], K = Float64[], E = Float64[], P = Float64[],
        modes = Vector{Float64}[], dt, L, n_modes)
    W0 = Float64(_fresh_energy(field, x, w, 0.0))
    _record_long!(hist, 0, W0, x, v, w, m)

    max_v = zero(L)
    remaps = NamedTuple[]
    time_push = zero(L)
    time_remap = zero(L)
    failure = nothing

    for k in 1:steps
        time_push += @elapsed full_leapfrog_step!(x, v, a, w, field, dt, (k - 0.5) * dt)
        step_max_v = Float64(maximum(abs, v))
        max_v = max(max_v, step_max_v)
        coords_ok = isfinite(step_max_v) && all(isfinite, x)
        half_field_ok = coords_ok && isfinite(energy(field))
        did_remap = method !== nothing && k % R == 0
        need_sample = (k % sample_every == 0) || (k == steps)

        if !coords_ok || (!did_remap && !half_field_ok)
            Wk = NaN
            failure = (; step = k, class = "NonFiniteField",
                message = "the field energy is not finite after step $k")
            _record_long!(hist, k, Wk, x, v, w, m)
            break
        elseif did_remap
            before = Markers(periodic_wrap.(x .- hL, hL), v, w; m)
            W_before = Float64(_fresh_energy(field, x, w, k * dt))
            K_before = Float64(kinetic_energy(before))
            E_before = K_before + W_before
            start = time_ns()
            result = try
                remap(method, before)
            catch e
                e isa _REMAP_FAILURES || rethrow()
                failure = (; step = k, class = string(nameof(typeof(e))),
                    message = sprint(showerror, e))
                nothing
            end
            elapsed = (time_ns() - start) / 1e9
            time_remap += elapsed
            if result === nothing
                _record_long!(hist, k, W_before, x, v, w, m)
                break
            end
            after = result.markers
            n_bad = count(.!(isfinite.(after.x) .& isfinite.(after.v) .&
            isfinite.(after.w)))
            if n_bad > 0
                failure = (; step = k, class = "NonFiniteResult",
                    message = "$n_bad of $(length(after)) markers have a non-finite " *
                              "position, velocity or weight after the remap")
                _record_long!(hist, k, W_before, x, v, w, m)
                break
            end
            x = (Float64.(after.x) .+ hL)::Vector{Float64}
            v = Vector{Float64}(after.v)::Vector{Float64}
            w = Vector{Float64}(after.w)::Vector{Float64}
            length(a) == length(x) || (a = zeros(Float64, length(x)))
            max_v = max(max_v, Float64(maximum(abs, v)))
            Wk = Float64(_fresh_energy(field, x, w, k * dt))
            K_after = Float64(kinetic_energy(after))
            E_after = K_after + Wk
            push!(remaps,
                (; step = k, time = elapsed, W_before, W_after = Wk,
                    K_before, K_after, E_before, E_after,
                    outside_push = case_outside(case, before),
                    outside = case_outside(case, after),
                    conservation = case_conservation(case, before, after),
                    weights = case_weights(after), result.info))
            if need_sample || !isfinite(Wk)
                _record_long!(hist, k, Wk, x, v, w, m)
            end
            if !isfinite(Wk)
                failure = (; step = k, class = "NonFiniteField",
                    message = "the field energy is not finite after step $k")
                break
            end
        elseif need_sample
            Wk = Float64(_fresh_energy(field, x, w, k * dt))
            _record_long!(hist, k, Wk, x, v, w, m)
            if !isfinite(Wk)
                failure = (; step = k, class = "NonFiniteField",
                    message = "the field energy is not finite after step $k")
                break
            end
        end
    end

    E0 = hist.E[1]
    denom = max(abs(E0), eps(Float64))
    energy_drift = abs.(hist.E .- E0) ./ denom
    P0 = hist.P[1]
    momentum_drift = abs.(hist.P .- P0)
    nt = length(hist.t)
    mode_spectrum = Matrix{Float64}(undef, nt, n_modes)
    for j in 1:nt
        mode_spectrum[j, :] .= hist.modes[j]
    end
    saturation = _saturation_summary(hist.t, hist.W)
    (; hist.t, hist.W, hist.K, hist.E, hist.P,
        energy_drift, max_energy_drift = maximum(energy_drift),
        final_energy_drift = energy_drift[end],
        momentum_drift, max_momentum_drift = maximum(momentum_drift),
        final_momentum_drift = momentum_drift[end],
        mode_spectrum, saturation, remaps, max_v, time_push, time_remap, failure)
end

function _long_pic_row(case::StandardCase, label::String, R, steps::Int,
        sample_every::Int, n_modes::Int, march)
    f = march.failure
    (; label, case.family, case.parameters, N = length(case.markers), R, steps,
        sample_every, n_modes,
        status = f === nothing ? :success : :failure,
        error_class = f === nothing ? nothing : f.class,
        error_message = f === nothing ? nothing : f.message,
        failed_at = f === nothing ? nothing : f.step,
        march.t, march.W, march.K, march.E, march.P,
        march.energy_drift, march.max_energy_drift, march.final_energy_drift,
        march.momentum_drift, march.max_momentum_drift, march.final_momentum_drift,
        march.mode_spectrum, march.saturation, march.remaps, march.max_v,
        march.time_push, march.time_remap,
        julia = string(VERSION), package = string(pkgversion(ParticleRemapping)),
        vlasovmethods = string(pkgversion(VlasovMethods)))
end

function ParticleRemapping.run_long_pic(case::StandardCase;
        steps::Integer = _long_pic_steps(case), sample_every::Integer = 10,
        n_modes::Integer = 4)
    _check_long_pic_case(case)
    _check_long_pic_options(steps, sample_every, n_modes)
    march = _march_long(case, Int(steps), Int(sample_every), Int(n_modes), nothing, 0)
    _long_pic_row(case, "none", nothing, Int(steps), Int(sample_every), Int(n_modes), march)
end

function ParticleRemapping.run_long_pic(method::AbstractRemap, case::StandardCase;
        R::Integer, steps::Integer = _long_pic_steps(case), sample_every::Integer = 10,
        n_modes::Integer = 4, label = string(nameof(typeof(method))))
    _check_long_pic_case(case)
    _check_long_pic_options(steps, sample_every, n_modes)
    1 <= R <= steps || throw(ArgumentError(
        "run_long_pic needs 1 <= R <= steps, got R = $R, steps = $steps"))
    march = _march_long(case, Int(steps), Int(sample_every), Int(n_modes), method, Int(R))
    _long_pic_row(case, string(label), Int(R), Int(steps), Int(sample_every), Int(n_modes),
        march)
end

function ParticleRemapping.run_long_pic(key::Symbol, case::StandardCase;
        R::Integer, steps::Integer = _long_pic_steps(case), sample_every::Integer = 10,
        n_modes::Integer = 4)
    _check_long_pic_case(case)
    _check_long_pic_options(steps, sample_every, n_modes)
    1 <= R <= steps || throw(ArgumentError(
        "run_long_pic needs 1 <= R <= steps, got R = $R, steps = $steps"))
    ParticleRemapping.run_long_pic(
        long_pic_method(key, case), case; R, steps, sample_every,
        n_modes, label = string(key))
end
