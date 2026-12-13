# Problem-specific diagnostics, literature comparisons, and CSV summaries (PNG + PDF + CSV)
# for the four realistic long-time 1D1V Vlasov–Poisson PIC benchmarks (`linear_landau`,
# `nonlinear_landau`, `two_stream`, `bump_on_tail`), reading HDF5 trajectories written by
# `scripts/long_pic/simulate.jl`.
#
#     julia --startup-file=no --project=scripts scripts/long_pic/problem_diagnostics.jl \
#         [--case linear_landau|nonlinear_landau|two_stream|bump_on_tail|all] \
#         [--tier A|B|all] [--trigger fixed|adaptive|both] \
#         [--runs-dir DIR] [--results-dir DIR] [--methods csv] \
#         [--no-cross-tier] [--no-csv]

using CairoMakie
using Printf
using Statistics

if !isdefined(@__MODULE__, :render_overview_physics)
    include(joinpath(@__DIR__, "plot_summary.jl"))
end

# Verified linear dispersion roots and strong-Landau literature benchmark rates.
# - linear_landau (k = 0.5, α = 0.01): exact root of 1 + (1 + ζ Z(ζ)) / k² = 0
#   (Cheng & Knorr 1976; Filbet, Sonnendrücker & Bertrand 2001).
# - nonlinear_landau (k = 0.5, α = 0.5): strong nonlinear Landau damping initial decay rate
#   γ₁ ≈ -0.2812 and secondary trapping regrowth rate γ₂ ≈ +0.0815 on ‖E(t)‖₂
#   (Cheng & Knorr 1976; Filbet, Sonnendrücker & Bertrand 2001).
# - two_stream (k = 0.5, f₀ = v² exp(-v²/2) / √(2π)): exact linear dispersion root ω_r = 0,
#   γ = 0.25925.
# - bump_on_tail (k = 0.3, α = 0.1, σ = 0.5, v₀ = 4.5): exact linear dispersion root
#   ω_r = 1.00122, γ = 0.19810, phase velocity v_φ = ω_r / k = 3.3374.
const LINEAR_LANDAU_REF = (;
    k = 0.5, omega_r = 1.41566189, gamma = -0.15335947,
    t_zoom = 60.0, t_fit = (2.0, 40.0))
const NONLINEAR_LANDAU_REF = (;
    k = 0.5, gamma1 = -0.2812, gamma2 = 0.0815, v_phi = 2.831324,
    t_zoom = 60.0, t_decay = (0.0, 14.0), t_regrowth = (20.0, 42.0))
const TWO_STREAM_REF = (;
    k = 0.5, gamma = 0.25924993, t_zoom = 50.0,
    t_fit = (8.0, 15.0), t_sat = (12.0, 35.0))
const BUMP_ON_TAIL_REF = (;
    k = 0.3, omega_r = 1.00121789, gamma = 0.19809798, v_phi = 3.337393,
    v_bump = 4.5, t_zoom = 60.0, t_fit = (8.0, 17.5), t_sat = (14.0, 35.0))

const PROBLEM_METRICS_COLUMNS = (
    :case, :tier, :trigger, :method, :label, :status, :N, :n_remaps,
    :W_0, :W_min, :t_W_min, :W_max, :t_W_max, :W_late_mean, :W_late_std,
    :gamma_primary_fit, :gamma_secondary_fit, :omega_r_fit,
    :t_noise_floor, :max_hole_drift, :final_hole_drift,
    :bump_peak_final, :L1_fv_drift, :L1_fv_vs_ref,
    :max_rel_energy, :post_remap_max_rel_energy, :final_rel_energy
)

"""
    electric_field_l2(run; floor = TRACE_FLOOR) -> Vector{Float64}

Compute the electrostatic electric-field `L²` norm `‖E(t)‖₂ = √(2 W(t))` from
`run.energy_pot`, clamping finite values at `floor` for `log10` plotting.
"""
function electric_field_l2(run; floor::Float64 = TRACE_FLOOR)
    W = run.energy_pot
    out = Vector{Float64}(undef, length(W))
    @inbounds for i in eachindex(W)
        wi = Float64(W[i])
        out[i] = isfinite(wi) ? max(sqrt(max(2.0 * wi, 0.0)), floor) : NaN
    end
    out
end

"""
    find_local_peaks(t, y; tmin = -Inf, tmax = Inf, ymin = 1e-15) -> Vector{Int}

Return indices `i` of local maxima of `y` inside `[tmin, tmax]` with finite `y[i] > ymin`.
"""
function find_local_peaks(t::AbstractVector{<:Real}, y::AbstractVector{<:Real};
        tmin::Real = -Inf, tmax::Real = Inf, ymin::Real = 1e-15)
    n = min(length(t), length(y))
    peaks = Int[]
    for i in 2:(n - 1)
        ti = Float64(t[i])
        (tmin <= ti <= tmax) || continue
        ym = Float64(y[i - 1])
        yi = Float64(y[i])
        yp = Float64(y[i + 1])
        if isfinite(ym) && isfinite(yi) && isfinite(yp) &&
           yi > ymin && yi > ym && yi >= yp
            push!(peaks, i)
        end
    end
    peaks
end

"""
    fit_exponential_rate(t, y; tmin, tmax, use_peaks = true, ymin = 1e-15)
        -> (; rate, intercept, n_points)

Fit `log(y(t)) ≈ intercept + rate * t` over `[tmin, tmax]` using either local maxima
(`use_peaks = true`) or all finite samples with `y > ymin`. Returns `NaN` values when fewer
than two valid points exist.
"""
function fit_exponential_rate(t::AbstractVector{<:Real}, y::AbstractVector{<:Real};
        tmin::Real, tmax::Real, use_peaks::Bool = true, ymin::Real = 1e-15)
    n = min(length(t), length(y))
    idx = if use_peaks
        find_local_peaks(t, y; tmin, tmax, ymin)
    else
        [i
         for i in 1:n
         if isfinite(t[i]) && isfinite(y[i]) && tmin <= t[i] <= tmax && y[i] > ymin]
    end
    length(idx) >= 2 || return (; rate = NaN, intercept = NaN, n_points = length(idx))
    ts = Float64[Float64(t[i]) for i in idx]
    ys = Float64[log(Float64(y[i])) for i in idx]
    tm = mean(ts)
    ym = mean(ys)
    sxx = 0.0
    sxy = 0.0
    for j in eachindex(ts)
        dtj = ts[j] - tm
        sxx += dtj * dtj
        sxy += dtj * (ys[j] - ym)
    end
    sxx > 0.0 || return (; rate = NaN, intercept = NaN, n_points = length(idx))
    rate = sxy / sxx
    intercept = ym - rate * tm
    (; rate, intercept, n_points = length(idx))
end

"""
    estimate_oscillation_frequency(t, y; tmin, tmax, ymin = 1e-15) -> Float64

Estimate the oscillation frequency `ω_r = π / mean(Δt_peaks)` from consecutive local maxima
of a squared-amplitude quantity `y` (such as `W(t)` or `‖E(t)‖₂`) inside `[tmin, tmax]`.
"""
function estimate_oscillation_frequency(t::AbstractVector{<:Real},
        y::AbstractVector{<:Real}; tmin::Real, tmax::Real, ymin::Real = 1e-15)
    peaks = find_local_peaks(t, y; tmin, tmax, ymin)
    length(peaks) >= 2 || return NaN
    dt_mean = (Float64(t[peaks[end]]) - Float64(t[peaks[1]])) / (length(peaks) - 1)
    dt_mean > 0.0 ? Float64(pi) / dt_mean : NaN
end

"""
    spatial_mean_velocity_dist(run, frame_idx = length(run.t)) -> (v_grid, f_v)

Compute the spatially averaged velocity distribution `⟨f⟩_x(v, t_k)` at `frame_idx`. For
continuum runs this averages `run.f[:, :, k]` across `x_eval` on `run.v_eval`; for PIC runs
it averages the saved `nx × nv` phase-space histogram onto its `nv` velocity cell centres.
"""
function spatial_mean_velocity_dist(run, frame_idx::Int = length(run.t))
    nx_e, nv_e, nf = size(run.f)
    (nx_e == 0 || nv_e == 0 || nf == 0) && return (Float64[], Float64[])
    k = clamp(frame_idx, 1, nf)
    v_grid = if is_continuum_run(run)
        isempty(run.v_eval) ? collect(range(-run.V, run.V; length = nv_e)) :
        collect(Float64, run.v_eval)
    else
        dv = 2.0 * Float64(run.V) / nv_e
        [-Float64(run.V) + (j - 0.5) * dv for j in 1:nv_e]
    end
    f_v = Vector{Float64}(undef, nv_e)
    inv_nx = inv(Float64(nx_e))
    @inbounds for j in 1:nv_e
        s = 0.0
        for i in 1:nx_e
            s += Float64(run.f[i, j, k])
        end
        f_v[j] = s * inv_nx
    end
    (v_grid, f_v)
end

"""
    analytic_velocity_marginal(case_name, v) -> Vector{Float64}

Evaluate the exact spatially averaged initial velocity distribution
`f₀(v) = (1/L) ∫₀ᴸ f(x, v, 0) dx` on `v` for any of the four realistic benchmark cases.
"""
function analytic_velocity_marginal(case_name::AbstractString, v::AbstractVector{<:Real})
    inv_sqrt2pi = inv(sqrt(2.0 * Float64(pi)))
    if case_name == "linear_landau" || case_name == "nonlinear_landau"
        return [exp(-0.5 * Float64(vj)^2) * inv_sqrt2pi for vj in v]
    elseif case_name == "two_stream"
        return [Float64(vj)^2 * exp(-0.5 * Float64(vj)^2) * inv_sqrt2pi for vj in v]
    elseif case_name == "bump_on_tail"
        return [(0.9 * exp(-0.5 * Float64(vj)^2) +
                 (0.1 / 0.5) * exp(-0.5 * ((Float64(vj) - 4.5) / 0.5)^2)) * inv_sqrt2pi
                for vj in v]
    else
        throw(ArgumentError(
            "unknown case \"$case_name\" for analytic_velocity_marginal"))
    end
end

function _linear_interp_1d(x_src::AbstractVector{<:Real}, y_src::AbstractVector{<:Real},
        x_dst::AbstractVector{<:Real})
    ns = length(x_src)
    ns >= 2 || return fill(NaN, length(x_dst))
    out = Vector{Float64}(undef, length(x_dst))
    for (j, xq_raw) in enumerate(x_dst)
        xq = Float64(xq_raw)
        if xq <= x_src[1]
            out[j] = Float64(y_src[1])
        elseif xq >= x_src[ns]
            out[j] = Float64(y_src[ns])
        else
            i0 = clamp(searchsortedlast(x_src, xq), 1, ns - 1)
            x0 = Float64(x_src[i0])
            x1 = Float64(x_src[i0 + 1])
            alpha = x1 > x0 ? (xq - x0) / (x1 - x0) : 0.0
            out[j] = (1.0 - alpha) * Float64(y_src[i0]) + alpha * Float64(y_src[i0 + 1])
        end
    end
    out
end

"""
    velocity_dist_l1_error(v_a, f_a, v_b, f_b) -> Float64

Compute the `L¹` distance `∫ |f_a(v) - f_b(v)| dv` by linearly interpolating `f_b` onto
`v_a` and integrating with the trapezoidal rule.
"""
function velocity_dist_l1_error(v_a::AbstractVector{<:Real}, f_a::AbstractVector{<:Real},
        v_b::AbstractVector{<:Real}, f_b::AbstractVector{<:Real})
    (length(v_a) < 2 || length(v_b) < 2) && return NaN
    f_b_interp = _linear_interp_1d(v_b, f_b, v_a)
    acc = 0.0
    @inbounds for j in 1:(length(v_a) - 1)
        d0 = abs(Float64(f_a[j]) - f_b_interp[j])
        d1 = abs(Float64(f_a[j + 1]) - f_b_interp[j + 1])
        (isfinite(d0) && isfinite(d1)) || return NaN
        acc += 0.5 * (d0 + d1) * (Float64(v_a[j + 1]) - Float64(v_a[j]))
    end
    acc
end

"""
    electric_field_mode_energies(run, n_modes = 3) -> Matrix{Float64}

Compute the per-mode electrostatic field energies `W_m(t) = L |Ê_m(t)|²` (`m = 1:n_modes`)
from the saved electric field `run.E` on `[0, L)`, normalised so that
`∑_{m ≥ 1} W_m(t) ≈ ½ ∫₀ᴸ E(x, t)² dx` by Parseval's identity for real zero-mean `E`.
"""
function electric_field_mode_energies(run, n_modes::Int = 3)
    nx_e, nf = size(run.E)
    n_modes <= 0 && return zeros(Float64, nf, 0)
    W_modes = zeros(Float64, nf, n_modes)
    (nx_e == 0 || nf == 0) && return W_modes
    L = Float64(run.L)
    k0 = 2.0 * Float64(pi) / L
    xs = isempty(run.x_eval) ?
         collect(range(0.0, L; length = nx_e + 1)[1:nx_e]) :
         collect(Float64, run.x_eval)
    inv_nx = inv(Float64(nx_e))
    for m in 1:n_modes
        km = m * k0
        c_vec = [cos(km * xj) for xj in xs]
        s_vec = [sin(km * xj) for xj in xs]
        for j in 1:nf
            re = 0.0
            im_part = 0.0
            ok = true
            @inbounds for i in 1:nx_e
                ei = Float64(run.E[i, j])
                if !isfinite(ei)
                    ok = false
                    break
                end
                re += ei * c_vec[i]
                im_part -= ei * s_vec[i]
            end
            if ok
                re *= inv_nx
                im_part *= inv_nx
                W_modes[j, m] = L * (re * re + im_part * im_part)
            else
                W_modes[j, m] = NaN
            end
        end
    end
    W_modes
end

"""
    two_stream_hole_drift(run; v_core = 1.0) -> Vector{Float64}

Track the electron phase-space hole centre shift `Δx_hole(t) = x_hole(t) - L/2` from the
`k = 1` Fourier phase of the core density `ρ_core(x, t) = ∫_{|v| ≤ v_core} f(x, v, t) dv`,
unwrapped continuously in time.
"""
function two_stream_hole_drift(run; v_core::Float64 = 1.0)
    nx_e, nv_e, nf = size(run.f)
    (nx_e == 0 || nv_e == 0 || nf == 0) && return Float64[]
    L = Float64(run.L)
    k1 = 2.0 * Float64(pi) / L
    xs = if is_continuum_run(run) && length(run.x_eval) == nx_e
        collect(Float64, run.x_eval)
    else
        dx = L / nx_e
        [(i - 0.5) * dx for i in 1:nx_e]
    end
    vs = if is_continuum_run(run) && length(run.v_eval) == nv_e
        collect(Float64, run.v_eval)
    else
        dv = 2.0 * Float64(run.V) / nv_e
        [-Float64(run.V) + (j - 0.5) * dv for j in 1:nv_e]
    end
    core_idx = [j for j in 1:nv_e if abs(vs[j]) <= v_core]
    isempty(core_idx) && return fill(NaN, nf)

    c_vec = [cos(k1 * xi) for xi in xs]
    s_vec = [sin(k1 * xi) for xi in xs]
    shifts = Vector{Float64}(undef, nf)
    prev_ang = NaN
    unwrapped = 0.0
    for k in 1:nf
        re = 0.0
        im_part = 0.0
        ok = true
        @inbounds for i in 1:nx_e
            rho_c = 0.0
            for j in core_idx
                fij = Float64(run.f[i, j, k])
                if !isfinite(fij)
                    ok = false
                    break
                end
                rho_c += fij
            end
            ok || break
            re += rho_c * c_vec[i]
            im_part -= rho_c * s_vec[i]
        end
        if !ok || hypot(re, im_part) <= 1e-14
            shifts[k] = NaN
            continue
        end
        # For ρ_core(x) ≈ ρ₀ - A cos(k₁(x - x_h)), the k₁ Fourier coefficient is
        # c₁ = -A/2 exp(-i k₁ x_h) = +A/2 exp(-i k₁ (x_h - L/2)), so
        # Δx_hole = x_h - L/2 = -arg(c₁) / k₁ (mod L).
        raw_ang = -atan(im_part, re)
        if !isfinite(prev_ang)
            unwrapped = raw_ang
        else
            da = rem2pi(raw_ang - prev_ang, RoundNearest)
            unwrapped += da
        end
        prev_ang = raw_ang
        shifts[k] = unwrapped / k1
    end
    shifts
end

"""
    post_remap_max_rel_energy(run) -> Float64

Return the maximum finite `run.rel_energy` at or after the first remap time
`run.remap_times[1]`, or `NaN` when the run has no remaps. Separates post-remap energy
drift from pre-remap initial leapfrog transients.
"""
function post_remap_max_rel_energy(run)
    (isempty(run.remap_times) || isempty(run.t) || isempty(run.rel_energy)) && return NaN
    t_first = Float64(run.remap_times[1])
    best = NaN
    @inbounds for i in eachindex(run.t, run.rel_energy)
        ti = Float64(run.t[i])
        ei = Float64(run.rel_energy[i])
        if isfinite(ti) && ti >= t_first && isfinite(ei) && (!isfinite(best) || ei > best)
            best = ei
        end
    end
    best
end

"""
    landau_noise_floor_time(run, ref_run; factor = 2.0, t_start = 2.0) -> Float64

For linear Landau damping, return the first timestamp `t ≥ t_start` at which `run`'s field
energy exceeds `factor` times the continuum reference exponential damping envelope
`W_env(t) = exp(intercept + 2 γ_L t)` fitted to `ref_run` peaks on `[2, 40]`. Returns `NaN`
if `run` stays within the envelope for its full duration or if no reference envelope exists.
"""
function landau_noise_floor_time(run, ref_run; factor::Float64 = 2.0, t_start::Float64 = 2.0)
    (ref_run === nothing || isempty(run.t) || isempty(run.energy_pot)) && return NaN
    fit_ref = fit_exponential_rate(ref_run.t, ref_run.energy_pot;
        tmin = LINEAR_LANDAU_REF.t_fit[1], tmax = LINEAR_LANDAU_REF.t_fit[2],
        use_peaks = true, ymin = 1e-15)
    isfinite(fit_ref.rate) || return NaN
    for i in eachindex(run.t, run.energy_pot)
        ti = Float64(run.t[i])
        wi = Float64(run.energy_pot[i])
        (isfinite(ti) && ti >= t_start && isfinite(wi)) || continue
        env = exp(fit_ref.intercept + fit_ref.rate * ti)
        if wi > factor * env
            return ti
        end
    end
    NaN
end

function _window_extrema(t::AbstractVector{<:Real}, y::AbstractVector{<:Real};
        tmin::Real = -Inf, tmax::Real = Inf)
    vmin = Inf
    tmin_v = NaN
    vmax = -Inf
    tmax_v = NaN
    for i in eachindex(t, y)
        ti = Float64(t[i])
        yi = Float64(y[i])
        (isfinite(ti) && isfinite(yi) && tmin <= ti <= tmax) || continue
        if yi < vmin
            vmin = yi
            tmin_v = ti
        end
        if yi > vmax
            vmax = yi
            tmax_v = ti
        end
    end
    (; vmin = isfinite(vmin) ? vmin : NaN, tmin_v,
        vmax = isfinite(vmax) ? vmax : NaN, tmax_v)
end

function _late_stats(t::AbstractVector{<:Real}, y::AbstractVector{<:Real}; t_cut::Real = 100.0)
    vals = Float64[Float64(y[i])
                   for i in eachindex(t, y)
                   if isfinite(t[i]) && isfinite(y[i]) && t[i] >= t_cut]
    isempty(vals) && return (NaN, NaN)
    (mean(vals), length(vals) > 1 ? std(vals) : 0.0)
end

"""
    problem_metrics_row(run, ref_run) -> NamedTuple

Extract a flat problem-specific summary row matching `PROBLEM_METRICS_COLUMNS` for `run`,
using `ref_run` (continuum reference, or `nothing`) for cross-run comparisons.
"""
function problem_metrics_row(run, ref_run)
    case_name = String(run.case)
    t = run.t
    W = run.energy_pot
    E_l2 = electric_field_l2(run; floor = 0.0)
    W_0 = isempty(W) ? NaN : Float64(W[1])
    t_end = isempty(t) ? 0.0 : Float64(t[end])
    t_late = t_end >= 100.0 ? 100.0 : 0.5 * t_end
    W_late_mean, W_late_std = _late_stats(t, W; t_cut = t_late)

    # Initial/final velocity marginal and L¹ comparison vs analytic f₀(v) and continuum ref
    v_end, fv_end = spatial_mean_velocity_dist(run, length(t))
    L1_fv_drift = if !isempty(v_end)
        fv0 = analytic_velocity_marginal(case_name, v_end)
        velocity_dist_l1_error(v_end, fv_end, v_end, fv0)
    else
        NaN
    end
    L1_fv_vs_ref = if ref_run !== nothing && !isempty(v_end) && !isempty(ref_run.t)
        v_ref, fv_ref = spatial_mean_velocity_dist(ref_run, length(ref_run.t))
        velocity_dist_l1_error(v_end, fv_end, v_ref, fv_ref)
    else
        NaN
    end

    ext_all = _window_extrema(t, W)
    W_min, t_W_min = ext_all.vmin, ext_all.tmin_v
    W_max, t_W_max = ext_all.vmax, ext_all.tmax_v
    gamma1 = NaN
    gamma2 = NaN
    omega_r = NaN
    t_noise = NaN
    max_hole = NaN
    final_hole = NaN
    bump_pk = NaN

    if case_name == "linear_landau"
        t_noise = is_continuum_run(run) ? NaN : landau_noise_floor_time(run, ref_run)
        t_fit_hi = isfinite(t_noise) ? min(LINEAR_LANDAU_REF.t_fit[2], max(t_noise, 6.0)) :
                   LINEAR_LANDAU_REF.t_fit[2]
        fit1 = fit_exponential_rate(t, E_l2;
            tmin = LINEAR_LANDAU_REF.t_fit[1], tmax = t_fit_hi, use_peaks = true)
        gamma1 = fit1.rate
        omega_r = estimate_oscillation_frequency(t, W;
            tmin = LINEAR_LANDAU_REF.t_fit[1], tmax = t_fit_hi)
    elseif case_name == "nonlinear_landau"
        ext_early = _window_extrema(t, W; tmin = 5.0, tmax = 25.0)
        W_min, t_W_min = ext_early.vmin, ext_early.tmin_v
        ext_reg = _window_extrema(t, W; tmin = 25.0, tmax = 60.0)
        W_max, t_W_max = ext_reg.vmax, ext_reg.tmax_v
        fit1 = fit_exponential_rate(t, E_l2;
            tmin = 2.0, tmax = NONLINEAR_LANDAU_REF.t_decay[2], use_peaks = true)
        fit2 = fit_exponential_rate(t, E_l2;
            tmin = NONLINEAR_LANDAU_REF.t_regrowth[1],
            tmax = NONLINEAR_LANDAU_REF.t_regrowth[2], use_peaks = true)
        gamma1 = fit1.rate
        gamma2 = fit2.rate
        omega_r = estimate_oscillation_frequency(t, W; tmin = 2.0, tmax = 42.0)
    elseif case_name == "two_stream"
        ext_sat = _window_extrema(t, W;
            tmin = TWO_STREAM_REF.t_sat[1], tmax = TWO_STREAM_REF.t_sat[2])
        W_max, t_W_max = ext_sat.vmax, ext_sat.tmax_v
        fit1 = fit_exponential_rate(t, E_l2;
            tmin = TWO_STREAM_REF.t_fit[1], tmax = TWO_STREAM_REF.t_fit[2],
            use_peaks = false)
        gamma1 = fit1.rate
        shifts = two_stream_hole_drift(run)
        fin_s = [abs(s) for s in shifts if isfinite(s)]
        max_hole = isempty(fin_s) ? NaN : maximum(fin_s)
        idx_last = findlast(isfinite, shifts)
        final_hole = idx_last === nothing ? NaN : shifts[idx_last]
    elseif case_name == "bump_on_tail"
        ext_sat = _window_extrema(t, W;
            tmin = BUMP_ON_TAIL_REF.t_sat[1], tmax = BUMP_ON_TAIL_REF.t_sat[2])
        W_max, t_W_max = ext_sat.vmax, ext_sat.tmax_v
        fit1 = fit_exponential_rate(t, E_l2;
            tmin = BUMP_ON_TAIL_REF.t_fit[1], tmax = BUMP_ON_TAIL_REF.t_fit[2],
            use_peaks = true)
        gamma1 = fit1.rate
        omega_r = estimate_oscillation_frequency(t, W;
            tmin = BUMP_ON_TAIL_REF.t_fit[1], tmax = BUMP_ON_TAIL_REF.t_sat[2])
        bump_vals = [fv_end[j]
                     for j in eachindex(v_end, fv_end)
                     if 3.0 <= v_end[j] <= 6.0 && isfinite(fv_end[j])]
        bump_pk = isempty(bump_vals) ? NaN : maximum(bump_vals)
    end

    (; case = case_name, tier = String(run.tier), trigger = String(run.trigger),
        method = String(run.method), label = String(run.label),
        status = String(run.status), N = Int(run.N), n_remaps = Int(run.n_remaps),
        W_0, W_min, t_W_min, W_max, t_W_max, W_late_mean, W_late_std,
        gamma_primary_fit = gamma1, gamma_secondary_fit = gamma2, omega_r_fit = omega_r,
        t_noise_floor = t_noise, max_hole_drift = max_hole, final_hole_drift = final_hole,
        bump_peak_final = bump_pk, L1_fv_drift, L1_fv_vs_ref,
        max_rel_energy = _finite_max(run.rel_energy),
        post_remap_max_rel_energy = post_remap_max_rel_energy(run),
        final_rel_energy = _last_or_nan(run.rel_energy))
end

# Anchor a reference exponential slope `A * exp(slope * t)` to the continuum run (or first run)
# inside `[t0, t1]` so the dashed/dotted reference line sits cleanly on the upper envelope.
function _anchored_slope_curve(ref_run, y_fn, slope::Float64, t0::Float64, t1::Float64;
        use_peaks::Bool = true, boost::Float64 = 1.15)
    ref_run === nothing && return (Float64[], Float64[])
    t = ref_run.t
    y = y_fn(ref_run)
    n = min(length(t), length(y))
    n >= 2 || return (Float64[], Float64[])
    t_hi = min(t1, Float64(t[n]))
    t_hi > t0 || return (Float64[], Float64[])
    idx = if use_peaks
        find_local_peaks(t, y; tmin = t0, tmax = t_hi, ymin = TRACE_FLOOR)
    else
        [i for i in 1:n if t0 <= t[i] <= t_hi && isfinite(y[i]) && y[i] > TRACE_FLOOR]
    end
    if isempty(idx)
        idx = [i for i in 1:n if t0 <= t[i] <= t_hi && isfinite(y[i]) && y[i] > TRACE_FLOOR]
    end
    isempty(idx) && return (Float64[], Float64[])
    # Anchor intercept to the mean log residual over the window so the slope hugs the envelope.
    log_A = mean(log(Float64(y[i])) - slope * Float64(t[i]) for i in idx)
    A = exp(log_A) * boost
    ts = collect(range(t0, t_hi; length = 120))
    ys = [max(A * exp(slope * tk), TRACE_FLOOR) for tk in ts]
    (ts, ys)
end

function _add_remap_vlines!(ax, runs, t_hi::Float64)
    # Show faint vertical ticks when all remapping PIC runs share a common fixed remap cadence.
    pic_remaps = [r.remap_times
                  for r in runs if !is_continuum_run(r) && !isempty(r.remap_times)]
    isempty(pic_remaps) && return nothing
    rt0 = pic_remaps[1]
    if all(
        rt -> length(rt) == length(rt0) &&
              all(k -> abs(rt[k] - rt0[k]) < 1e-6, eachindex(rt, rt0)),
        pic_remaps)
        vis = [tk for tk in rt0 if 0.0 < tk <= t_hi]
        isempty(vis) ||
            vlines!(ax, vis; color = (:gray60, 0.25), linestyle = :dot, linewidth = 0.9)
    end
    nothing
end

function _window_traces(runs, y_fn, t_hi::Float64)
    out = Vector{Vector{Float64}}(undef, length(runs))
    for (i, r) in enumerate(runs)
        y = y_fn(r)
        out[i] = Float64[y[k] for k in eachindex(r.t, y) if r.t[k] <= t_hi]
    end
    out
end

"""
    render_problem_diagnostics(case_name, runs, out_prefix) -> Tuple{String, String}

Write `<out_prefix>.png` and `<out_prefix>.pdf` containing the tailored 2×2 problem-specific
diagnostic dashboard for `case_name` (`linear_landau`, `nonlinear_landau`, `two_stream`, or
`bump_on_tail`), with literature reference slopes and continuum comparison.
"""
function render_problem_diagnostics(case_name::AbstractString, runs::AbstractVector,
        out_prefix::AbstractString)
    case_name in ALL_REALISTIC_CASES || throw(ArgumentError(
        "unknown case \"$case_name\" for render_problem_diagnostics; " *
        "valid cases are $ALL_REALISTIC_CASES"))
    isempty(runs) &&
        throw(ArgumentError("no runs provided to render_problem_diagnostics"))
    styled = _iter_styled_runs(runs)
    ref_run = _pick_reference_run(runs)
    anchor_run = ref_run === nothing ? runs[1] : ref_run
    t_end = max(maximum(r -> isempty(r.t) ? r.tfinal : r.t[end], runs), 1e-6)
    handles, labels = _overview_legend_entries(runs)

    pic_runs = [r for r in runs if !is_continuum_run(r)]
    tier_str = isempty(pic_runs) ? "ref" : pic_runs[1].tier
    trig_str = isempty(pic_runs) ? "none" : pic_runs[1].trigger
    N_str = isempty(pic_runs) ? "" : ", N = $(pic_runs[1].N)"
    ref_note = ref_run === nothing ? "no continuum ref" : "ref: $(ref_run.label)"

    fig = Figure(size = (1560, 960), fontsize = 12)
    Label(fig[0, 1:2],
        "$(runs[1].case_title) — Problem-Specific Diagnostics (Tier $tier_str, $trig_str$N_str; $ref_note)";
        fontsize = 16, font = :bold)

    epots = [clamp_positive_trace(r.energy_pot) for r in runs]
    el2s = [electric_field_l2(r) for r in runs]

    if case_name == "linear_landau"
        t_zoom = min(t_end, LINEAR_LANDAU_REF.t_zoom)
        yl_wz = log_ylimits(
            _window_traces(runs, r -> clamp_positive_trace(r.energy_pot), t_zoom);
            floor = nothing)
        yl_wf = log_ylimits(epots; floor = nothing)
        yl_ez = log_ylimits(_window_traces(runs, electric_field_l2, t_zoom); floor = nothing)

        ax_wz = Axis(fig[1, 1];
            title = "(a) Electrostatic Field Energy W(t) — Linear Damping Window",
            xlabel = "t", ylabel = "W(t) = ½∫E² dx", yscale = log10,
            limits = ((0.0, t_zoom), yl_wz), yticks = safe_ticks_log(yl_wz[1], yl_wz[2]))
        ax_wf = Axis(fig[1, 2];
            title = "(b) Long-Time Electrostatic Field Energy W(t)",
            xlabel = "t", ylabel = "W(t) = ½∫E² dx", yscale = log10,
            limits = ((0.0, t_end), yl_wf), yticks = safe_ticks_log(yl_wf[1], yl_wf[2]))
        ax_ez = Axis(fig[2, 1];
            title = "(c) Electric Field Norm ‖E(t)‖₂ (Literature Comparison)",
            xlabel = "t", ylabel = "‖E(t)‖₂ = √(2W)", yscale = log10,
            limits = ((0.0, t_zoom), yl_ez), yticks = safe_ticks_log(yl_ez[1], yl_ez[2]))

        fv_pairs = [spatial_mean_velocity_dist(r) for r in runs]
        v_ana = collect(range(-runs[1].V, runs[1].V; length = 256))
        fv_ana = analytic_velocity_marginal(case_name, v_ana)
        yl_fv = _linear_ylimits(vcat([p[2] for p in fv_pairs], [fv_ana]);
            fallback = (0.0, 0.5), nonneg = true)
        ax_fv = Axis(fig[2, 2];
            title = @sprintf("(d) Spatially Averaged Velocity Distribution ⟨f⟩ₓ(v, t=%.0f)",
                t_end),
            xlabel = "v", ylabel = "⟨f⟩ₓ(v)",
            limits = ((-runs[1].V, runs[1].V), yl_fv))

        _add_remap_vlines!(ax_wz, runs, t_zoom)
        _add_remap_vlines!(ax_ez, runs, t_zoom)

        for (i, (r, st)) in enumerate(styled)
            _plot_run_trace!(ax_wz, r.t, epots[i], r.status;
                color = st.color, linestyle = st.linestyle, linewidth = st.linewidth)
            _plot_run_trace!(ax_wf, r.t, epots[i], r.status;
                color = st.color, linestyle = st.linestyle, linewidth = st.linewidth)
            _plot_run_trace!(ax_ez, r.t, el2s[i], r.status;
                color = st.color, linestyle = st.linestyle, linewidth = st.linewidth)
            v_g, f_g = fv_pairs[i]
            isempty(v_g) || lines!(ax_fv, v_g, f_g;
                color = st.color, linestyle = st.linestyle, linewidth = st.linewidth)
        end

        ln_f0 = lines!(ax_fv, v_ana, fv_ana;
            color = :gray35, linestyle = :dot, linewidth = 2.0)

        tw, yw = _anchored_slope_curve(anchor_run, r -> clamp_positive_trace(r.energy_pot),
            2.0 * LINEAR_LANDAU_REF.gamma, 0.0, min(t_zoom, 50.0);
            use_peaks = true, boost = 1.25)
        te, ye = _anchored_slope_curve(anchor_run, electric_field_l2,
            LINEAR_LANDAU_REF.gamma, 0.0, min(t_zoom, 50.0);
            use_peaks = true, boost = 1.12)
        if !isempty(tw)
            ln_g = lines!(
                ax_wz, tw, yw; color = :crimson, linestyle = :dash, linewidth = 2.2)
            lines!(ax_ez, te, ye; color = :crimson, linestyle = :dash, linewidth = 2.2)
            push!(handles, ln_g)
            push!(labels,
                @sprintf("Landau theory (γ=%.4f, ω_r=%.4f)",
                    LINEAR_LANDAU_REF.gamma, LINEAR_LANDAU_REF.omega_r))
        end
        push!(handles, ln_f0)
        push!(labels, "Initial f₀(v)")

        T_rec = compute_recurrence_time(ref_run)
        if isfinite(T_rec) && 0.0 < T_rec < t_end
            vl = vlines!(ax_wf, [T_rec]; color = (:gray35, 0.8),
                linestyle = :dashdot, linewidth = 1.6)
            push!(handles, vl)
            push!(labels, @sprintf("T_rec = %.1f (ref)", T_rec))
        end

    elseif case_name == "nonlinear_landau"
        t_zoom = min(t_end, NONLINEAR_LANDAU_REF.t_zoom)
        yl_wz = log_ylimits(
            _window_traces(runs, r -> clamp_positive_trace(r.energy_pot), t_zoom);
            floor = nothing)
        yl_wf = log_ylimits(epots; floor = nothing)
        yl_ez = log_ylimits(_window_traces(runs, electric_field_l2, t_zoom); floor = nothing)

        ax_wz = Axis(fig[1, 1];
            title = "(a) Electrostatic Field Energy W(t) — Nonlinear Damping & Regrowth",
            xlabel = "t", ylabel = "W(t) = ½∫E² dx", yscale = log10,
            limits = ((0.0, t_zoom), yl_wz), yticks = safe_ticks_log(yl_wz[1], yl_wz[2]))
        ax_wf = Axis(fig[1, 2];
            title = "(b) Long-Time Electrostatic Field Energy W(t)",
            xlabel = "t", ylabel = "W(t) = ½∫E² dx", yscale = log10,
            limits = ((0.0, t_end), yl_wf), yticks = safe_ticks_log(yl_wf[1], yl_wf[2]))
        ax_ez = Axis(fig[2, 1];
            title = "(c) Electric Field Norm ‖E(t)‖₂ (Cheng–Knorr / Filbet Benchmark)",
            xlabel = "t", ylabel = "‖E(t)‖₂ = √(2W)", yscale = log10,
            limits = ((0.0, t_zoom), yl_ez), yticks = safe_ticks_log(yl_ez[1], yl_ez[2]))

        fv_pairs = [spatial_mean_velocity_dist(r) for r in runs]
        v_ana = collect(range(-runs[1].V, runs[1].V; length = 256))
        fv_ana = analytic_velocity_marginal(case_name, v_ana)
        yl_fv = _linear_ylimits(vcat([p[2] for p in fv_pairs], [fv_ana]);
            fallback = (0.0, 0.5), nonneg = true)
        ax_fv = Axis(fig[2, 2];
            title = @sprintf("(d) Spatially Averaged Velocity Distribution ⟨f⟩ₓ(v, t=%.0f)",
                t_end),
            xlabel = "v", ylabel = "⟨f⟩ₓ(v)",
            limits = ((-runs[1].V, runs[1].V), yl_fv))

        _add_remap_vlines!(ax_wz, runs, t_zoom)
        _add_remap_vlines!(ax_ez, runs, t_zoom)

        for (i, (r, st)) in enumerate(styled)
            _plot_run_trace!(ax_wz, r.t, epots[i], r.status;
                color = st.color, linestyle = st.linestyle, linewidth = st.linewidth)
            _plot_run_trace!(ax_wf, r.t, epots[i], r.status;
                color = st.color, linestyle = st.linestyle, linewidth = st.linewidth)
            _plot_run_trace!(ax_ez, r.t, el2s[i], r.status;
                color = st.color, linestyle = st.linestyle, linewidth = st.linewidth)
            v_g, f_g = fv_pairs[i]
            isempty(v_g) || lines!(ax_fv, v_g, f_g;
                color = st.color, linestyle = st.linestyle, linewidth = st.linewidth)
        end

        ln_f0 = lines!(ax_fv, v_ana, fv_ana;
            color = :gray35, linestyle = :dot, linewidth = 2.0)
        vlines!(ax_fv, [-NONLINEAR_LANDAU_REF.v_phi, NONLINEAR_LANDAU_REF.v_phi];
            color = (:crimson, 0.45), linestyle = :dashdot, linewidth = 1.2)

        tw1, yw1 = _anchored_slope_curve(
            anchor_run, r -> clamp_positive_trace(r.energy_pot),
            2.0 * NONLINEAR_LANDAU_REF.gamma1, 0.0, 14.0; use_peaks = true, boost = 1.25)
        te1, ye1 = _anchored_slope_curve(anchor_run, electric_field_l2,
            NONLINEAR_LANDAU_REF.gamma1, 0.0, 14.0; use_peaks = true, boost = 1.12)
        if !isempty(tw1)
            ln_g1 = lines!(
                ax_wz, tw1, yw1; color = :crimson, linestyle = :dash, linewidth = 2.2)
            lines!(ax_ez, te1, ye1; color = :crimson, linestyle = :dash, linewidth = 2.2)
            push!(handles, ln_g1)
            push!(labels, @sprintf("Lit. decay γ₁ = %.4f", NONLINEAR_LANDAU_REF.gamma1))
        end

        tw2, yw2 = _anchored_slope_curve(
            anchor_run, r -> clamp_positive_trace(r.energy_pot),
            2.0 * NONLINEAR_LANDAU_REF.gamma2, 20.0, 42.0; use_peaks = true, boost = 1.25)
        te2, ye2 = _anchored_slope_curve(anchor_run, electric_field_l2,
            NONLINEAR_LANDAU_REF.gamma2, 20.0, 42.0; use_peaks = true, boost = 1.12)
        if !isempty(tw2)
            ln_g2 = lines!(ax_wz, tw2, yw2; color = :forestgreen,
                linestyle = :dashdot, linewidth = 2.2)
            lines!(ax_ez, te2, ye2; color = :forestgreen,
                linestyle = :dashdot, linewidth = 2.2)
            push!(handles, ln_g2)
            push!(labels, @sprintf("Lit. regrowth γ₂ = +%.4f", NONLINEAR_LANDAU_REF.gamma2))
        end
        push!(handles, ln_f0)
        push!(labels, "Initial f₀(v)")

    elseif case_name == "two_stream"
        t_zoom = min(t_end, TWO_STREAM_REF.t_zoom)
        yl_wz = log_ylimits(
            _window_traces(runs, r -> clamp_positive_trace(r.energy_pot), t_zoom);
            floor = nothing)
        t_sat_lo = min(15.0, 0.25 * t_end)
        post_W = [Float64[r.energy_pot[k]
                          for k in eachindex(r.t, r.energy_pot) if r.t[k] >= t_sat_lo]
                  for r in runs]
        yl_sat = _linear_ylimits(post_W; fallback = (0.0, 1.0), nonneg = true)
        hole_shifts = [two_stream_hole_drift(r) for r in runs]
        yl_hd = _linear_ylimits(hole_shifts; fallback = (-4.0, 4.0), nonneg = false)

        fv_pairs = [spatial_mean_velocity_dist(r) for r in runs]
        v_ana = collect(range(-runs[1].V, runs[1].V; length = 256))
        fv_ana = analytic_velocity_marginal(case_name, v_ana)
        yl_fv = _linear_ylimits(vcat([p[2] for p in fv_pairs], [fv_ana]);
            fallback = (0.0, 0.35), nonneg = true)

        ax_wz = Axis(fig[1, 1];
            title = "(a) Electrostatic Field Energy W(t) — Linear Growth & Saturation",
            xlabel = "t", ylabel = "W(t) = ½∫E² dx", yscale = log10,
            limits = ((0.0, t_zoom), yl_wz), yticks = safe_ticks_log(yl_wz[1], yl_wz[2]))
        ax_sat = Axis(fig[1, 2];
            title = "(b) Post-Saturation Field Energy W(t) (Linear Scale)",
            xlabel = "t", ylabel = "W(t) = ½∫E² dx",
            limits = ((t_sat_lo, t_end), yl_sat))
        ax_hd = Axis(fig[2, 1];
            title = "(c) BGK Electron-Hole Centre Drift Δx_hole(t)",
            xlabel = "t", ylabel = "x_hole(t) − L/2",
            limits = ((0.0, t_end), yl_hd))
        ax_fv = Axis(fig[2, 2];
            title = @sprintf("(d) Spatially Averaged Velocity Distribution ⟨f⟩ₓ(v, t=%.0f)",
                t_end),
            xlabel = "v", ylabel = "⟨f⟩ₓ(v)",
            limits = ((-runs[1].V, runs[1].V), yl_fv))

        _add_remap_vlines!(ax_wz, runs, t_zoom)
        hlines!(ax_hd, [0.0]; color = (:gray45, 0.6), linestyle = :dot, linewidth = 1.0)

        for (i, (r, st)) in enumerate(styled)
            _plot_run_trace!(ax_wz, r.t, epots[i], r.status;
                color = st.color, linestyle = st.linestyle, linewidth = st.linewidth)
            mask_s = [k for k in eachindex(r.t) if r.t[k] >= t_sat_lo]
            if !isempty(mask_s)
                _plot_run_trace!(ax_sat, r.t[mask_s], r.energy_pot[mask_s], r.status;
                    color = st.color, linestyle = st.linestyle, linewidth = st.linewidth)
            end
            _plot_run_trace!(ax_hd, r.t, hole_shifts[i], r.status;
                color = st.color, linestyle = st.linestyle, linewidth = st.linewidth)
            v_g, f_g = fv_pairs[i]
            isempty(v_g) || lines!(ax_fv, v_g, f_g;
                color = st.color, linestyle = st.linestyle, linewidth = st.linewidth)
        end

        ln_f0 = lines!(ax_fv, v_ana, fv_ana;
            color = :gray35, linestyle = :dot, linewidth = 2.0)

        tw, yw = _anchored_slope_curve(anchor_run, r -> clamp_positive_trace(r.energy_pot),
            2.0 * TWO_STREAM_REF.gamma, TWO_STREAM_REF.t_fit[1], TWO_STREAM_REF.t_fit[2];
            use_peaks = false, boost = 1.35)
        if !isempty(tw)
            ln_g = lines!(
                ax_wz, tw, yw; color = :crimson, linestyle = :dash, linewidth = 2.2)
            push!(handles, ln_g)
            push!(labels, @sprintf("Linear theory (γ=%.4f)", TWO_STREAM_REF.gamma))
        end
        push!(handles, ln_f0)
        push!(labels, "Initial f₀(v)")

    else # bump_on_tail
        t_zoom = min(t_end, BUMP_ON_TAIL_REF.t_zoom)
        yl_wz = log_ylimits(
            _window_traces(runs, r -> clamp_positive_trace(r.energy_pot), t_zoom);
            floor = nothing)
        yl_wf = log_ylimits(epots; floor = nothing)

        fv_pairs = [spatial_mean_velocity_dist(r) for r in runs]
        v_ana = collect(range(-runs[1].V, runs[1].V; length = 320))
        fv_ana = analytic_velocity_marginal(case_name, v_ana)
        yl_fv = _linear_ylimits(vcat([p[2] for p in fv_pairs], [fv_ana]);
            fallback = (0.0, 0.4), nonneg = true)

        # Bump plateau zoom region v ∈ [1.5, 7.0]
        v_b_lo, v_b_hi = 1.5, 7.0
        bump_series = Vector{Float64}[]
        for (vg, fg) in fv_pairs
            push!(bump_series, Float64[fg[j]
                                       for j in eachindex(vg, fg)
                                       if v_b_lo <= vg[j] <= v_b_hi])
        end
        push!(bump_series, Float64[fv_ana[j]
                                   for j in eachindex(v_ana, fv_ana)
                                   if v_b_lo <= v_ana[j] <= v_b_hi])
        yl_bm = _linear_ylimits(bump_series; fallback = (0.0, 0.12), nonneg = true)

        ax_wz = Axis(fig[1, 1];
            title = "(a) Electrostatic Field Energy W(t) — Linear Growth & Saturation",
            xlabel = "t", ylabel = "W(t) = ½∫E² dx", yscale = log10,
            limits = ((0.0, t_zoom), yl_wz), yticks = safe_ticks_log(yl_wz[1], yl_wz[2]))
        ax_wf = Axis(fig[1, 2];
            title = "(b) Long-Time Electrostatic Field Energy W(t)",
            xlabel = "t", ylabel = "W(t) = ½∫E² dx", yscale = log10,
            limits = ((0.0, t_end), yl_wf), yticks = safe_ticks_log(yl_wf[1], yl_wf[2]))
        ax_fv = Axis(fig[2, 1];
            title = @sprintf("(c) Full Velocity Distribution ⟨f⟩ₓ(v, t=%.0f)", t_end),
            xlabel = "v", ylabel = "⟨f⟩ₓ(v)",
            limits = ((-runs[1].V, runs[1].V), yl_fv))
        ax_bm = Axis(fig[2, 2];
            title = "(d) Quasilinear / Nonlinear Bump Plateau (v ∈ [1.5, 7.0])",
            xlabel = "v", ylabel = "⟨f⟩ₓ(v)",
            limits = ((v_b_lo, v_b_hi), yl_bm))

        _add_remap_vlines!(ax_wz, runs, t_zoom)

        for (i, (r, st)) in enumerate(styled)
            _plot_run_trace!(ax_wz, r.t, epots[i], r.status;
                color = st.color, linestyle = st.linestyle, linewidth = st.linewidth)
            _plot_run_trace!(ax_wf, r.t, epots[i], r.status;
                color = st.color, linestyle = st.linestyle, linewidth = st.linewidth)
            v_g, f_g = fv_pairs[i]
            if !isempty(v_g)
                lines!(ax_fv, v_g, f_g;
                    color = st.color, linestyle = st.linestyle, linewidth = st.linewidth)
                lines!(ax_bm, v_g, f_g;
                    color = st.color, linestyle = st.linestyle, linewidth = st.linewidth)
            end
        end

        ln_f0 = lines!(ax_fv, v_ana, fv_ana;
            color = :gray35, linestyle = :dot, linewidth = 2.0)
        lines!(ax_bm, v_ana, fv_ana;
            color = :gray35, linestyle = :dot, linewidth = 2.0)
        vl_vp = vlines!(ax_bm, [BUMP_ON_TAIL_REF.v_phi];
            color = (:crimson, 0.7), linestyle = :dashdot, linewidth = 1.6)

        tw, yw = _anchored_slope_curve(anchor_run, r -> clamp_positive_trace(r.energy_pot),
            2.0 * BUMP_ON_TAIL_REF.gamma, BUMP_ON_TAIL_REF.t_fit[1], BUMP_ON_TAIL_REF.t_fit[2];
            use_peaks = true, boost = 1.35)
        if !isempty(tw)
            ln_g = lines!(
                ax_wz, tw, yw; color = :crimson, linestyle = :dash, linewidth = 2.2)
            push!(handles, ln_g)
            push!(labels,
                @sprintf("Linear theory (γ=%.4f, ω_r=%.4f)",
                    BUMP_ON_TAIL_REF.gamma, BUMP_ON_TAIL_REF.omega_r))
        end
        push!(handles, ln_f0)
        push!(labels, "Initial f₀(v)")
        push!(handles, vl_vp)
        push!(labels, @sprintf("Phase velocity v_φ = %.2f", BUMP_ON_TAIL_REF.v_phi))
    end

    Legend(fig[1:2, 3], handles, labels; framevisible = true)
    colgap!(fig.layout, 18)
    rowgap!(fig.layout, 18)

    _save_png_pdf(fig, out_prefix)
end

"""
    render_literature_comparison(case_name, tier_a_runs, tier_b_runs, out_prefix;
                                 trigger = "fixed") -> Tuple{String, String}

Write `<out_prefix>.png` and `<out_prefix>.pdf` comparing Tier A (`N = 2500`) and Tier B
(`N = 50_625`) side-by-side against the continuum reference and literature linear/nonlinear
rates on both the early literature benchmark window (`‖E(t)‖₂`) and the full long-time
electrostatic field energy (`W(t)`).
"""
function render_literature_comparison(case_name::AbstractString,
        tier_a_runs::AbstractVector, tier_b_runs::AbstractVector,
        out_prefix::AbstractString; trigger::AbstractString = "fixed")
    case_name in ALL_REALISTIC_CASES || throw(ArgumentError(
        "unknown case \"$case_name\" for render_literature_comparison; " *
        "valid cases are $ALL_REALISTIC_CASES"))
    (isempty(tier_a_runs) || isempty(tier_b_runs)) && throw(ArgumentError(
        "render_literature_comparison needs non-empty Tier A and Tier B run lists"))

    ref_run = _pick_reference_run(tier_b_runs)
    ref_run === nothing && (ref_run = _pick_reference_run(tier_a_runs))
    anchor_run = ref_run === nothing ? tier_b_runs[1] : ref_run

    t_end = max(
        maximum(r -> isempty(r.t) ? r.tfinal : r.t[end], tier_a_runs),
        maximum(r -> isempty(r.t) ? r.tfinal : r.t[end], tier_b_runs),
        1e-6)
    t_zoom = if case_name == "linear_landau"
        min(t_end, LINEAR_LANDAU_REF.t_zoom)
    elseif case_name == "nonlinear_landau"
        min(t_end, NONLINEAR_LANDAU_REF.t_zoom)
    elseif case_name == "two_stream"
        min(t_end, TWO_STREAM_REF.t_zoom)
    else
        min(t_end, BUMP_ON_TAIL_REF.t_zoom)
    end

    # Consistent styling across both columns using the union of methods (ordered by Tier A).
    all_keys = String[]
    for r in vcat(tier_a_runs, tier_b_runs)
        stem = output_stem(r)
        stem in all_keys || push!(all_keys, stem)
    end
    style_map = Dict{String, NamedTuple}()
    label_map = Dict{String, String}()
    pic_idx = 0
    for key in all_keys
        idx_a = findfirst(x -> output_stem(x) == key, tier_a_runs)
        r = idx_a !== nothing ? tier_a_runs[idx_a] :
            tier_b_runs[findfirst(x -> output_stem(x) == key, tier_b_runs)]
        if !is_continuum_run(r) && r.method != "none"
            pic_idx += 1
        end
        style_map[key] = _method_style(r, max(pic_idx, 1))
        label_map[key] = r.label
    end

    all_runs = vcat(tier_a_runs, tier_b_runs)
    yl_ez = log_ylimits(_window_traces(all_runs, electric_field_l2, t_zoom); floor = nothing)
    yl_wf = log_ylimits([clamp_positive_trace(r.energy_pot) for r in all_runs]; floor = nothing)

    N_a = begin
        pr = [r for r in tier_a_runs if !is_continuum_run(r)]
        isempty(pr) ? 0 : pr[1].N
    end
    N_b = begin
        pr = [r for r in tier_b_runs if !is_continuum_run(r)]
        isempty(pr) ? 0 : pr[1].N
    end

    fig = Figure(size = (1560, 940), fontsize = 12)
    Label(fig[0, 1:2],
        "$(anchor_run.case_title) — Literature Field Comparison (Tier A vs Tier B, $trigger trigger)";
        fontsize = 16, font = :bold)

    ax_ea = Axis(fig[1, 1];
        title = "(a) Tier A (N = $N_a) — ‖E(t)‖₂ Literature Window",
        xlabel = "t", ylabel = "‖E(t)‖₂ = √(2W)", yscale = log10,
        limits = ((0.0, t_zoom), yl_ez), yticks = safe_ticks_log(yl_ez[1], yl_ez[2]))
    ax_eb = Axis(fig[1, 2];
        title = "(b) Tier B (N = $N_b) — ‖E(t)‖₂ Literature Window",
        xlabel = "t", ylabel = "‖E(t)‖₂ = √(2W)", yscale = log10,
        limits = ((0.0, t_zoom), yl_ez), yticks = safe_ticks_log(yl_ez[1], yl_ez[2]))
    ax_wa = Axis(fig[2, 1];
        title = "(c) Tier A (N = $N_a) — Full Electrostatic Field Energy W(t)",
        xlabel = "t", ylabel = "W(t) = ½∫E² dx", yscale = log10,
        limits = ((0.0, t_end), yl_wf), yticks = safe_ticks_log(yl_wf[1], yl_wf[2]))
    ax_wb = Axis(fig[2, 2];
        title = "(d) Tier B (N = $N_b) — Full Electrostatic Field Energy W(t)",
        xlabel = "t", ylabel = "W(t) = ½∫E² dx", yscale = log10,
        limits = ((0.0, t_end), yl_wf), yticks = safe_ticks_log(yl_wf[1], yl_wf[2]))

    _add_remap_vlines!(ax_ea, tier_a_runs, t_zoom)
    _add_remap_vlines!(ax_eb, tier_b_runs, t_zoom)

    for (runs_col, ax_e, ax_w) in ((tier_a_runs, ax_ea, ax_wa), (tier_b_runs, ax_eb, ax_wb))
        for r in runs_col
            st = style_map[output_stem(r)]
            _plot_run_trace!(ax_e, r.t, electric_field_l2(r), r.status;
                color = st.color, linestyle = st.linestyle, linewidth = st.linewidth)
            _plot_run_trace!(ax_w, r.t, clamp_positive_trace(r.energy_pot), r.status;
                color = st.color, linestyle = st.linestyle, linewidth = st.linewidth)
        end
    end

    handles = Any[LineElement(
                      color = style_map[k].color, linestyle = style_map[k].linestyle,
                      linewidth = style_map[k].linewidth) for k in all_keys]
    labels = String[label_map[k] for k in all_keys]

    # Overlay case-specific literature slopes on both top panels.
    if case_name == "linear_landau"
        te, ye = _anchored_slope_curve(anchor_run, electric_field_l2,
            LINEAR_LANDAU_REF.gamma, 0.0, min(t_zoom, 50.0);
            use_peaks = true, boost = 1.12)
        if !isempty(te)
            ln = lines!(ax_ea, te, ye; color = :crimson, linestyle = :dash, linewidth = 2.2)
            lines!(ax_eb, te, ye; color = :crimson, linestyle = :dash, linewidth = 2.2)
            push!(handles, ln)
            push!(labels, @sprintf("Landau γ = %.4f", LINEAR_LANDAU_REF.gamma))
        end
    elseif case_name == "nonlinear_landau"
        te1, ye1 = _anchored_slope_curve(anchor_run, electric_field_l2,
            NONLINEAR_LANDAU_REF.gamma1, 0.0, 14.0; use_peaks = true, boost = 1.12)
        te2, ye2 = _anchored_slope_curve(anchor_run, electric_field_l2,
            NONLINEAR_LANDAU_REF.gamma2, 20.0, 42.0; use_peaks = true, boost = 1.12)
        if !isempty(te1)
            ln1 = lines!(
                ax_ea, te1, ye1; color = :crimson, linestyle = :dash, linewidth = 2.2)
            lines!(ax_eb, te1, ye1; color = :crimson, linestyle = :dash, linewidth = 2.2)
            push!(handles, ln1)
            push!(labels, @sprintf("Lit. γ₁ = %.4f", NONLINEAR_LANDAU_REF.gamma1))
        end
        if !isempty(te2)
            ln2 = lines!(ax_ea, te2, ye2; color = :forestgreen,
                linestyle = :dashdot, linewidth = 2.2)
            lines!(ax_eb, te2, ye2; color = :forestgreen,
                linestyle = :dashdot, linewidth = 2.2)
            push!(handles, ln2)
            push!(labels, @sprintf("Lit. γ₂ = +%.4f", NONLINEAR_LANDAU_REF.gamma2))
        end
    elseif case_name == "two_stream"
        te, ye = _anchored_slope_curve(anchor_run, electric_field_l2,
            TWO_STREAM_REF.gamma, TWO_STREAM_REF.t_fit[1], TWO_STREAM_REF.t_fit[2];
            use_peaks = false, boost = 1.18)
        if !isempty(te)
            ln = lines!(ax_ea, te, ye; color = :crimson, linestyle = :dash, linewidth = 2.2)
            lines!(ax_eb, te, ye; color = :crimson, linestyle = :dash, linewidth = 2.2)
            push!(handles, ln)
            push!(labels, @sprintf("Linear γ = %.4f", TWO_STREAM_REF.gamma))
        end
    else
        te, ye = _anchored_slope_curve(anchor_run, electric_field_l2,
            BUMP_ON_TAIL_REF.gamma, BUMP_ON_TAIL_REF.t_fit[1], BUMP_ON_TAIL_REF.t_fit[2];
            use_peaks = true, boost = 1.18)
        if !isempty(te)
            ln = lines!(ax_ea, te, ye; color = :crimson, linestyle = :dash, linewidth = 2.2)
            lines!(ax_eb, te, ye; color = :crimson, linestyle = :dash, linewidth = 2.2)
            push!(handles, ln)
            push!(labels, @sprintf("Linear γ = %.4f", BUMP_ON_TAIL_REF.gamma))
        end
    end

    Legend(fig[1:2, 3], handles, labels; framevisible = true)
    colgap!(fig.layout, 18)
    rowgap!(fig.layout, 18)

    _save_png_pdf(fig, out_prefix)
end

"""
    parse_diagnostics_args(args) -> NamedTuple

Validate and parse CLI options for `scripts/long_pic/problem_diagnostics.jl`. Throws
`ArgumentError` on unknown flags, missing values, invalid option names, or empty paths.
"""
function parse_diagnostics_args(args)
    case_arg = "all"
    tier_arg = "all"
    trigger_arg = "both"
    runs_dir = joinpath(dirname(dirname(@__DIR__)), "runs", "long_pic")
    results_dir = joinpath(dirname(dirname(@__DIR__)), "results", "long_pic")
    methods_override = nothing
    no_cross_tier = false
    no_csv = false

    nargs = length(args)
    i = 1
    while i <= nargs
        flag = String(args[i])
        if flag == "--no-cross-tier"
            no_cross_tier = true
            i += 1
            continue
        elseif flag == "--no-csv"
            no_csv = true
            i += 1
            continue
        elseif flag in ("--case", "--tier", "--trigger", "--runs-dir",
            "--results-dir", "--methods")
            i < nargs || throw(ArgumentError("$flag requires a value"))
            val = String(args[i + 1])
            if flag == "--case"
                case_arg = val
            elseif flag == "--tier"
                tier_arg = val
            elseif flag == "--trigger"
                trigger_arg = val
            elseif flag == "--runs-dir"
                isempty(strip(val)) &&
                    throw(ArgumentError("--runs-dir requires a non-empty directory path"))
                runs_dir = val
            elseif flag == "--results-dir"
                isempty(strip(val)) &&
                    throw(ArgumentError("--results-dir requires a non-empty directory path"))
                results_dir = val
            elseif flag == "--methods"
                methods_override = _parse_plot_methods(val)
            end
            i += 2
        else
            throw(ArgumentError("unknown CLI flag \"$flag\""))
        end
    end

    cases = if case_arg == "all"
        collect(ALL_REALISTIC_CASES)
    else
        case_arg in ALL_REALISTIC_CASES || throw(ArgumentError(
            "--case must be one of $ALL_REALISTIC_CASES or all, got \"$case_arg\""))
        [case_arg]
    end

    tiers = if tier_arg == "all"
        collect(VALID_TIERS)
    else
        tier_arg in VALID_TIERS || throw(ArgumentError(
            "--tier must be A, B, or all, got \"$tier_arg\""))
        [tier_arg]
    end

    triggers = if trigger_arg == "both"
        collect(VALID_TRIGGERS)
    else
        trigger_arg in VALID_TRIGGERS || throw(ArgumentError(
            "--trigger must be fixed, adaptive, or both, got \"$trigger_arg\""))
        [trigger_arg]
    end

    (; cases, tiers, triggers, runs_dir, results_dir, methods = methods_override,
        no_cross_tier, no_csv)
end

"""
    run_diagnostics_plan(opts; io = stdout) -> NamedTuple

Render all requested problem-specific diagnostic figures, cross-tier literature comparisons,
and CSV metric tables described by `opts`, returning `(; figures, csvs, rows)`.
"""
function run_diagnostics_plan(opts; io::IO = stdout)
    written_figs = String[]
    written_csvs = String[]
    all_rows = NamedTuple[]
    seen_summary_keys = Set{NTuple{4, String}}()
    found_any = false
    want_pic = opts.methods === nothing ||
               any(m -> !startswith(m, "reference_"), opts.methods)

    for case_name in opts.cases
        tier_cache = Dict{Tuple{String, String}, Vector{NamedTuple}}()
        for tier in opts.tiers
            for trigger in opts.triggers
                runs = discover_runs(opts.runs_dir, case_name, tier, trigger;
                    methods = opts.methods)
                (isempty(runs) || (want_pic && !any(!is_continuum_run, runs))) && continue
                found_any = true
                tier_cache[(tier, trigger)] = runs

                out_dir = joinpath(opts.results_dir, case_name, "$(tier)_$(trigger)")
                mkpath(out_dir)

                println(io,
                    @sprintf("[%s %s_%s] computing problem diagnostics (%d runs)",
                        case_name, tier, trigger, length(runs)))
                flush(io)

                prefix = joinpath(out_dir, "problem_diagnostics")
                png_p, pdf_p = render_problem_diagnostics(case_name, runs, prefix)
                push!(written_figs, png_p, pdf_p)
                println(io, "  wrote $png_p and $pdf_p")
                flush(io)

                ref_run = _pick_reference_run(runs)
                rows = [problem_metrics_row(r, ref_run) for r in runs]
                for row in rows
                    key = (row.case, row.tier, row.trigger, row.method)
                    if !(key in seen_summary_keys)
                        push!(seen_summary_keys, key)
                        push!(all_rows, row)
                    end
                end
                if !opts.no_csv
                    csv_p = joinpath(out_dir, "problem_metrics.csv")
                    write_metrics_csv(csv_p, rows; columns = PROBLEM_METRICS_COLUMNS)
                    push!(written_csvs, csv_p)
                    println(io, "  wrote $csv_p")
                    flush(io)
                end
            end
        end

        if !opts.no_cross_tier
            for trigger in opts.triggers
                runs_a = get(tier_cache, ("A", trigger)) do
                    discover_runs(opts.runs_dir, case_name, "A", trigger;
                        methods = opts.methods)
                end
                runs_b = get(tier_cache, ("B", trigger)) do
                    discover_runs(opts.runs_dir, case_name, "B", trigger;
                        methods = opts.methods)
                end
                if any(!is_continuum_run, runs_a) && any(!is_continuum_run, runs_b)
                    found_any = true
                    lit_prefix = joinpath(opts.results_dir, case_name,
                        "literature_comparison_$(trigger)")
                    png_p, pdf_p = render_literature_comparison(
                        case_name, runs_a, runs_b, lit_prefix; trigger)
                    push!(written_figs, png_p, pdf_p)
                    println(io, "  wrote $png_p and $pdf_p")
                    flush(io)
                end
            end
        end
    end

    found_any || throw(ArgumentError(
        "no HDF5 runs found under \"$(opts.runs_dir)\" for cases=$(opts.cases), " *
        "tiers=$(opts.tiers), triggers=$(opts.triggers)"))

    if !opts.no_csv && !isempty(all_rows)
        summary_csv = joinpath(opts.results_dir, "problem_metrics_summary.csv")
        write_metrics_csv(summary_csv, all_rows; columns = PROBLEM_METRICS_COLUMNS)
        push!(written_csvs, summary_csv)
        println(io, "wrote combined summary $summary_csv ($(length(all_rows)) rows)")
        flush(io)
    end

    (; figures = written_figs, csvs = written_csvs, rows = all_rows)
end

function main(args = ARGS; io::IO = stdout)
    opts = parse_diagnostics_args(args)
    run_diagnostics_plan(opts; io)
end

if abspath(PROGRAM_FILE) == @__FILE__
    main(ARGS)
end
