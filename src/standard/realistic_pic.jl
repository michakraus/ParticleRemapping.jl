# Realistic long-time 1D1V Vlasov–Poisson benchmark cases, quiet-start stratified-jittered
# weighted loader, fixed and adaptive remap triggers, 10-method factory, open/closed-loop
# canonical map hooks, and extension runner stubs. All names here remain module-qualified
# under `ParticleRemapping` (no top-level exports).

"""
    RealisticPICCase

Container for a realistic 1D1V Vlasov–Poisson benchmark problem. `f(x, v)` is evaluated on
`[0, L) × [−V, V]`, while `markers` live in the centered box `[−L/2, L/2) × [−V, V]`.
"""
struct RealisticPICCase{F, M <: Markers}
    name::Symbol
    title::String
    L::Float64
    V::Float64
    k::Float64
    gamma_analytic::Float64
    f::F
    markers::M
    nx::Int
    dt::Float64
    tfinal::Float64
    seed::Int

    function RealisticPICCase{F, M}(name::Symbol, title::String, L::Float64, V::Float64,
            k::Float64, gamma_analytic::Float64, f::F, markers::M, nx::Int, dt::Float64,
            tfinal::Float64, seed::Int) where {F, M <: Markers}
        isfinite(L) && L > 0.0 ||
            throw(ArgumentError("RealisticPICCase needs finite L > 0, got L = $L"))
        isfinite(V) && V > 0.0 ||
            throw(ArgumentError("RealisticPICCase needs finite V > 0, got V = $V"))
        isfinite(k) && k > 0.0 ||
            throw(ArgumentError("RealisticPICCase needs finite k > 0, got k = $k"))
        isfinite(gamma_analytic) || throw(ArgumentError(
            "RealisticPICCase needs finite gamma_analytic, got $gamma_analytic"))
        markers.x isa AbstractVector && length(markers) >= 1 || throw(ArgumentError(
            "RealisticPICCase needs non-empty 1D-1V markers"))
        nx >= 1 || throw(ArgumentError("RealisticPICCase needs nx >= 1, got nx = $nx"))
        isfinite(dt) && dt > 0.0 ||
            throw(ArgumentError("RealisticPICCase needs finite dt > 0, got dt = $dt"))
        isfinite(tfinal) && tfinal > 0.0 || throw(ArgumentError(
            "RealisticPICCase needs finite tfinal > 0, got tfinal = $tfinal"))
        seed >= 0 ||
            throw(ArgumentError("RealisticPICCase needs seed >= 0, got seed = $seed"))
        new{F, M}(name, title, L, V, k, gamma_analytic, f, markers, nx, dt, tfinal, seed)
    end
end

function RealisticPICCase(name::Symbol, title::String, L::Real, V::Real, k::Real,
        gamma_analytic::Real, f::F, markers::M, nx::Integer, dt::Real, tfinal::Real,
        seed::Integer) where {F, M <: Markers}
    1 <= nx <= typemax(Int) ||
        throw(ArgumentError("RealisticPICCase needs nx >= 1 and <= $(typemax(Int)), got nx = $nx"))
    0 <= seed <= typemax(Int) ||
        throw(ArgumentError("RealisticPICCase needs seed >= 0 and <= $(typemax(Int)), got seed = $seed"))
    RealisticPICCase{F, M}(name, title, Float64(L), Float64(V), Float64(k),
        Float64(gamma_analytic), f, markers, Int(nx), Float64(dt), Float64(tfinal),
        Int(seed))
end

const _REALISTIC_CASE_NAMES = (:two_stream, :nonlinear_landau, :linear_landau,
    :bump_on_tail)

"""
    stratified_weighted_markers(f, L, V, N; seed = 1234, m = 1.0, nq_x = 128, nq_v = 256)

Build `N = n² ≥ 4` quiet-start stratified-jittered weighted markers on `[−L/2, L/2) × [−V, V]`
using `Xoshiro(seed)`. Places one jittered marker strictly inside each cell of an `n × n` grid,
evaluates `f(x + L/2, v)` on `[0, L) × [−V, V]`, and normalises the strictly positive weights to
the `nq_x × nq_v` midpoint-quadrature mass `M₀` of `f` on `[0, L) × [−V, V]`.
"""
function stratified_weighted_markers(f, L::Real, V::Real, N::Integer; seed::Integer = 1234,
        m::Real = 1.0, nq_x::Integer = 128, nq_v::Integer = 256)
    Lf, Vf, mf = Float64(L), Float64(V), Float64(m)
    isfinite(Lf) && Lf > 0 || throw(ArgumentError(
        "stratified_weighted_markers needs finite L > 0, got L = $L"))
    isfinite(Vf) && Vf > 0 || throw(ArgumentError(
        "stratified_weighted_markers needs finite V > 0, got V = $V"))
    isfinite(mf) && mf > 0 || throw(ArgumentError(
        "stratified_weighted_markers needs finite m > 0, got m = $m"))
    n = _lattice_side(N)
    (n === nothing || n < 2) && throw(ArgumentError(
        "stratified_weighted_markers needs N = n^2 >= 4, got N = $N"))
    0 <= seed <= typemax(Int) || throw(ArgumentError(
        "stratified_weighted_markers needs seed >= 0 and <= $(typemax(Int)), got seed = $seed"))
    1 <= nq_x <= typemax(Int) && 1 <= nq_v <= typemax(Int) || throw(ArgumentError(
        "stratified_weighted_markers needs nq_x >= 1 and nq_v >= 1, got nq_x = $nq_x, nq_v = $nq_v"))

    hx_q = Lf / nq_x
    hv_q = 2.0 * Vf / nq_v
    M0 = 0.0
    for j in 1:Int(nq_v)
        vj = -Vf + (j - 0.5) * hv_q
        for i in 1:Int(nq_x)
            xi = (i - 0.5) * hx_q
            M0 += (Float64(f(xi, vj)) * hx_q) * hv_q
        end
    end
    isfinite(M0) && M0 > 0 || throw(DomainError(M0,
        "stratified_weighted_markers needs positive finite quadrature mass M0"))

    rng = Xoshiro(Int(seed))
    dx = Lf / n
    dv = 2.0 * Vf / n
    hL = Lf / 2.0
    xs = Vector{Float64}(undef, n * n)
    vs = Vector{Float64}(undef, n * n)
    ws = Vector{Float64}(undef, n * n)
    idx = 0
    for ix in 1:n
        for iv in 1:n
            idx += 1
            # Keep every jittered coordinate strictly inside its cell and inside (-L/2, L/2) × (-V, V).
            ux = 0.01 + 0.98 * rand(rng)
            uv = 0.01 + 0.98 * rand(rng)
            x0L = (ix - 1 + ux) * dx
            xa = x0L - hL
            va = -Vf + (iv - 1 + uv) * dv
            val = Float64(f(x0L, va))
            if val == 0.0
                # Avoid landing on a zero-density line (such as v = 0 in two-stream for odd n).
                va += (va >= 0.0 ? 1e-6 : -1e-6) * dv
                val = Float64(f(x0L, va))
            end
            xs[idx] = xa
            vs[idx] = va
            ws[idx] = (val * dx) * dv
        end
    end
    all(w -> isfinite(w) && w > 0.0, ws) || throw(DomainError(minimum(ws),
        "stratified_weighted_markers needs strictly positive finite density values"))
    ws .*= M0 / sum(ws)
    Markers(xs, vs, ws; m = mf)
end

"""
    realistic_pic_case(name; N = 2500, seed = 1234, nx = 64, dt = 0.05, tfinal = 200.0)
        -> RealisticPICCase

Construct one of the four realistic 1D1V Vlasov–Poisson benchmark cases (`:two_stream`,
`:nonlinear_landau`, `:linear_landau`, `:bump_on_tail`) with a quiet-start stratified-jittered
weighted marker ensemble on `[−L/2, L/2) × [−V, V]` and analytic distribution `f(x, v)` on
`[0, L) × [−V, V]`.
"""
function realistic_pic_case(name::Symbol; N::Integer = 2500, seed::Integer = 1234,
        nx::Integer = 64, dt::Real = 0.05, tfinal::Real = 200.0)
    name in _REALISTIC_CASE_NAMES || throw(ArgumentError(
        "unknown realistic PIC case :$name; valid cases are $_REALISTIC_CASE_NAMES"))
    1 <= nx <= typemax(Int) || throw(ArgumentError(
        "realistic_pic_case needs nx >= 1 and <= $(typemax(Int)), got nx = $nx"))
    dtf, tf = Float64(dt), Float64(tfinal)
    isfinite(dtf) && dtf > 0 || throw(ArgumentError(
        "realistic_pic_case needs finite dt > 0, got dt = $dt"))
    isfinite(tf) && tf > 0 || throw(ArgumentError(
        "realistic_pic_case needs finite tfinal > 0, got tfinal = $tfinal"))

    if name === :two_stream
        L, V, k, gamma = 4.0 * Float64(π), 6.0, 0.5, 0.2258
        title = "Two-Stream Instability"
        f = (x, v) -> (1.0 + 0.05 * cos(0.5 * x)) * v^2 * exp(-v^2 / 2.0) / sqrt(2.0 * π)
    elseif name === :nonlinear_landau
        L, V, k, gamma = 4.0 * Float64(π), 6.0, 0.5, -0.1533
        title = "Nonlinear Landau Damping"
        f = (x, v) -> (1.0 + 0.5 * cos(0.5 * x)) * exp(-v^2 / 2.0) / sqrt(2.0 * π)
    elseif name === :linear_landau
        L, V, k, gamma = 4.0 * Float64(π), 6.0, 0.5, -0.1533
        title = "Linear Landau Damping"
        f = (x, v) -> (1.0 + 0.01 * cos(0.5 * x)) * exp(-v^2 / 2.0) / sqrt(2.0 * π)
    else
        # :bump_on_tail: ε = 0.03, κ = 0.3, α = 0.1, σ = 0.5, v₀ = 4.5, with 1 - ε cos(κ x)
        L, V, k, gamma = 2.0 * Float64(π) / 0.3, 10.0, 0.3, 0.17
        title = "Bump-on-Tail Instability"
        f = (x, v) -> (1.0 - 0.03 * cos(0.3 * x)) *
                      (0.9 * exp(-v^2 / 2.0) +
                       (0.1 / 0.5) * exp(-(v - 4.5)^2 / (2.0 * 0.5^2))) / sqrt(2.0 * π)
    end

    markers = stratified_weighted_markers(f, L, V, N; seed)
    RealisticPICCase(name, title, L, V, k, gamma, f, markers, Int(nx), dtf, tf, Int(seed))
end

"""
    AbstractRemapTrigger

Abstract supertype for remap scheduling triggers passed to `run_realistic_pic`. Concrete
subtypes implement `should_remap(trigger, step, t, last_remap_step, markers, L, V)`.
"""
abstract type AbstractRemapTrigger end

"""
    FixedCadenceTrigger(R; t_min = 0.0)

Trigger a remap every `R` time steps once `t ≥ t_min`.
"""
struct FixedCadenceTrigger <: AbstractRemapTrigger
    R::Int
    t_min::Float64

    function FixedCadenceTrigger(R::Int, t_min::Float64)
        R >= 1 || throw(ArgumentError("FixedCadenceTrigger needs R >= 1, got R = $R"))
        isfinite(t_min) && t_min >= 0.0 || throw(ArgumentError(
            "FixedCadenceTrigger needs finite t_min >= 0, got t_min = $t_min"))
        new(R, t_min)
    end
end

function FixedCadenceTrigger(R::Integer; t_min::Real = 0.0)
    FixedCadenceTrigger(Int(R), Float64(t_min))
end

"""
    AdaptiveDistortionTrigger(; check_every = 10, min_steps_between = 20, t_min = 0.0,
                              rstd_threshold = 0.35, empty_frac_threshold = 0.05,
                              gx = 16, gv = 16)

Trigger a remap when the phase-space cell-count relative standard deviation reaches
`rstd_threshold` or the fraction of empty cells on the `gx × gv` box grid reaches
`empty_frac_threshold`, checked every `check_every` steps after `t ≥ t_min` and respecting a
cooldown of at least `min_steps_between` steps since `last_remap_step`.
"""
struct AdaptiveDistortionTrigger <: AbstractRemapTrigger
    check_every::Int
    min_steps_between::Int
    t_min::Float64
    rstd_threshold::Float64
    empty_frac_threshold::Float64
    gx::Int
    gv::Int

    function AdaptiveDistortionTrigger(check_every::Int, min_steps_between::Int,
            t_min::Float64, rstd_threshold::Float64, empty_frac_threshold::Float64,
            gx::Int, gv::Int)
        check_every >= 1 || throw(ArgumentError(
            "AdaptiveDistortionTrigger needs check_every >= 1, got check_every = $check_every"))
        min_steps_between >= 1 || throw(ArgumentError(
            "AdaptiveDistortionTrigger needs min_steps_between >= 1, got min_steps_between = $min_steps_between"))
        isfinite(t_min) && t_min >= 0.0 || throw(ArgumentError(
            "AdaptiveDistortionTrigger needs finite t_min >= 0, got t_min = $t_min"))
        isfinite(rstd_threshold) && rstd_threshold > 0.0 || throw(ArgumentError(
            "AdaptiveDistortionTrigger needs finite rstd_threshold > 0, got rstd_threshold = $rstd_threshold"))
        isfinite(empty_frac_threshold) && 0.0 < empty_frac_threshold <= 1.0 || throw(
            ArgumentError(
            "AdaptiveDistortionTrigger needs finite empty_frac_threshold in (0, 1], got empty_frac_threshold = $empty_frac_threshold"))
        gx >= 1 || throw(ArgumentError(
            "AdaptiveDistortionTrigger needs gx >= 1, got gx = $gx"))
        gv >= 1 || throw(ArgumentError(
            "AdaptiveDistortionTrigger needs gv >= 1, got gv = $gv"))
        new(check_every, min_steps_between, t_min, rstd_threshold, empty_frac_threshold,
            gx, gv)
    end
end

function AdaptiveDistortionTrigger(; check_every::Integer = 10,
        min_steps_between::Integer = 20, t_min::Real = 0.0, rstd_threshold::Real = 0.35,
        empty_frac_threshold::Real = 0.05, gx::Integer = 16, gv::Integer = 16)
    AdaptiveDistortionTrigger(Int(check_every), Int(min_steps_between), Float64(t_min),
        Float64(rstd_threshold), Float64(empty_frac_threshold), Int(gx), Int(gv))
end

"""
    should_remap(trigger::AbstractRemapTrigger, step, t, last_remap_step, markers, L, V) -> Bool

Decide whether a remap should run after `step` at time `t`.
"""
function should_remap(trigger::FixedCadenceTrigger, step::Integer, t::Real,
        last_remap_step::Integer, markers::Markers, L::Real, V::Real)
    step >= 1 || return false
    t >= trigger.t_min || return false
    step % trigger.R == 0
end

function should_remap(trigger::AdaptiveDistortionTrigger, step::Integer, t::Real,
        last_remap_step::Integer, markers::Markers, L::Real, V::Real)
    step >= 1 || return false
    t >= trigger.t_min || return false
    step % trigger.check_every == 0 || return false
    step - last_remap_step >= trigger.min_steps_between || return false
    st = phase_cell_statistics(markers.x, markers.v; gx = trigger.gx, gv = trigger.gv,
        Lx = L / 2, Vmax = V)
    empty_frac = st.empty / (trigger.gx * trigger.gv)
    (!isfinite(st.rstd) || st.rstd >= trigger.rstd_threshold) ||
        (empty_frac >= trigger.empty_frac_threshold)
end

"""
    REALISTIC_PIC_METHODS

The ten method keys accepted by `realistic_pic_method`: `:none`, `:gauge`, `:sliced`,
`:projection`, `:projection_charge`, `:nonseparable`, `:nonseparable_charge`,
`:grid_lumped`, `:fe_projection`, and `:moment_merge_split`.
"""
const REALISTIC_PIC_METHODS = (:none, :gauge, :sliced, :projection, :projection_charge,
    :nonseparable, :nonseparable_charge, :grid_lumped, :fe_projection,
    :moment_merge_split)

"""
    realistic_pic_method(key::Symbol, case::RealisticPICCase)

Build the remap method for `key` (one of `REALISTIC_PIC_METHODS`) sized to `case`. Returns
`nothing` for `:none`. Projection variants wrap `[0, L)` methods in `ShiftedRemap(method, L/2, L)`
with `maxit = 10`, `target_exponent = 0.25`, `moser_floor = 1e-4`, and `clamp_box = true`
(`:projection` and `:projection_charge` use `nξ = 12, nv = 14, nw = 6`; `:nonseparable` and
`:nonseparable_charge` use `nξ = 6, nv = 7, nℓ = 3`); `*_charge` variants attach
`ChargeConservingReweighting(L, nx)`. `:moment_merge_split` scales
`max_per_cell = max(2, ceil(Int, 2.5 * N / (nx * 16)))` so large-`N` runs stay `O(N)`.
"""
function realistic_pic_method(key::Symbol, case::RealisticPICCase)
    L, V, nx = case.L, case.V, case.nx
    N = length(case.markers)
    shift = L / 2
    n_hat_x = min(16, max(4, min(nx, isqrt(N))))
    hats = HatProjection(n_hat_x, n_hat_x + 1)

    if key === :none
        return nothing
    elseif key === :gauge
        return GaugeRezoning(PeriodicGrid(L, nx))
    elseif key === :sliced
        B_v = _nearest_divisor(N, 15 * sqrt(N / 900))
        B_x = _nearest_divisor(N, 90 * sqrt(N / 900))
        Vmax = maximum(abs, case.markers.v)
        Vmax > 0 || throw(ArgumentError(
            "realistic_pic_method(:sliced) needs max |v| > 0, got $Vmax"))
        return SlicedQuantileRemap(; Lx = L / 2, Vmax, B_v, B_x)
    elseif key === :projection
        return ShiftedRemap(
            KickDriftRemap(; L, V, nξ = 12, nv = 14, nw = 6, projection = hats, maxit = 10,
                target_exponent = 0.25, moser_floor = 1e-4, clamp_box = true),
            shift, L)
    elseif key === :projection_charge
        return ShiftedRemap(
            KickDriftRemap(; L, V, nξ = 12, nv = 14, nw = 6, projection = hats, maxit = 10,
                target_exponent = 0.25, moser_floor = 1e-4, clamp_box = true,
                charge = ChargeConservingReweighting(L, nx)),
            shift, L)
    elseif key === :nonseparable
        return ShiftedRemap(
            NonSeparableRemap(; L, V, nξ = 6, nv = 7, nℓ = 3, projection = hats,
                maxit = 10, target_exponent = 0.25, moser_floor = 1e-4, clamp_box = true),
            shift, L)
    elseif key === :nonseparable_charge
        return ShiftedRemap(
            NonSeparableRemap(; L, V, nξ = 6, nv = 7, nℓ = 3, projection = hats,
                maxit = 10, target_exponent = 0.25, moser_floor = 1e-4, clamp_box = true,
                charge = ChargeConservingReweighting(L, nx)),
            shift, L)
    elseif key === :grid_lumped
        return GridResample(; L, V, projection = hats)
    elseif key === :fe_projection
        n_side = isqrt(N)
        nx_fe = min(nx, max(1, n_side ÷ 3))
        nv_fe = min(32, max(1, (n_side - 1) ÷ 3))
        order_fe = n_side >= 3 ? 2 : 1
        return ConservativeFEProjection(; L, V, nx = nx_fe, nv = nv_fe, order = order_fe)
    elseif key === :moment_merge_split
        nv_mms = 16
        max_per_cell = max(2, ceil(Int, 2.5 * N / (nx * nv_mms)))
        return MomentMergeSplit(; L, V, nx, nv = nv_mms, max_per_cell)
    else
        throw(ArgumentError(
            "unknown realistic PIC method :$key; the keys are $REALISTIC_PIC_METHODS"))
    end
end

# Open-loop frozen-parameter canonical maps for `remap_symplecticity_defects`.
function _open_loop_canonical_map(::GaugeRezoning, before::Markers, result)
    N = length(before)
    μ = copy(result.info.μ)
    W = before.w .* exp.(-μ)
    mass = before.m
    return function (z::AbstractVector)
        x = z[1:N]
        p = z[(N + 1):(2N)]
        mk = from_canonical(x, p, W; m = mass)
        pack(mk.x, momentum(mk))
    end
end

function _open_loop_canonical_map(::SlicedQuantileRemap, before::Markers, result)
    N = length(before)
    plan = result.info.plan
    μ = copy(result.info.μ)
    return function (z::AbstractVector)
        x = z[1:N]
        p = z[(N + 1):(2N)]
        st = SlicedRedistribution.apply_sliced_lift(plan, x, p)
        q̄, p̄ = SlicedRedistribution.canonical_weight_squeeze(st.q̂, st.p̂, μ, plan.q_anc)
        pack(q̄, p̄)
    end
end

function _open_loop_canonical_map(::Union{KickDriftRemap, NonSeparableRemap},
        before::Markers, result)
    N = length(before)
    θ = copy(result.info.θ)
    par = result.info.parametrisation
    w0 = copy(before.w)
    mass = before.m
    return function (z::AbstractVector)
        x = z[1:N]
        p = z[(N + 1):(2N)]
        X, P, _ = Projection._apply_map(par, θ, x, p, w0, mass)
        pack(X, P)
    end
end

function _open_loop_canonical_map(s::ShiftedRemap, before::Markers, result)
    before_in = _shift_in(s, before)
    inner_res = RemapResult(_shift_in(s, result.markers), result.info)
    inner_map = _open_loop_canonical_map(s.method, before_in, inner_res)
    inner_map === nothing && return nothing
    N = length(before)
    x0 = copy(before.x)
    x0_in = copy(before_in.x)
    shift = s.shift
    return function (z::AbstractVector)
        x_in = x0_in .+ (z[1:N] .- x0)
        p = z[(N + 1):(2N)]
        out = inner_map(pack(x_in, p))
        pack(out[1:N] .- shift, out[(N + 1):(2N)])
    end
end

function _closed_loop_canonical_map(
        method::Union{KickDriftRemap, NonSeparableRemap}, before::Markers)
    N = length(before)
    w0 = copy(before.w)
    mass = before.m
    return function (z::AbstractVector)
        x = z[1:N]
        p = z[(N + 1):(2N)]
        mk = from_canonical(x, p, w0; m = mass)
        r = try
            remap(method, mk)
        catch e
            e isa _REMAP_FAILURES || rethrow()
            return fill(NaN, 2N)
        end
        length(r.markers) == N || return fill(NaN, 2N)
        pack(r.info.X, r.info.P)
    end
end

function _closed_loop_canonical_map(
        s::ShiftedRemap{<:Union{KickDriftRemap, NonSeparableRemap}}, before::Markers)
    before_in = _shift_in(s, before)
    inner_map = _closed_loop_canonical_map(s.method, before_in)
    N = length(before)
    x0 = copy(before.x)
    x0_in = copy(before_in.x)
    shift = s.shift
    return function (z::AbstractVector)
        x_in = x0_in .+ (z[1:N] .- x0)
        p = z[(N + 1):(2N)]
        out = inner_map(pack(x_in, p))
        pack(out[1:N] .- shift, out[(N + 1):(2N)])
    end
end

"""
    run_realistic_pic(case::RealisticPICCase, method_or_key; trigger = FixedCadenceTrigger(20),
                      save_dt = 0.5, wall_time_limit = 300.0, n_hist_x = 64, n_hist_v = 128,
                      symp_pairs = 4, symp_every = 1, track_cumulative_symp = true,
                      n_modes = 4, save_particles = false)

Run a realistic 1D1V Vlasov–Poisson PIC simulation on `case` with VlasovMethods' leapfrog
(`full_leapfrog_step!`) and `PoissonField`, triggering remaps via `trigger` and recording
histograms, electric fields, conservation diagnostics, sampling health, Fourier modes,
open-loop/closed-loop/cumulative symplecticity defects, and (when `save_particles = true`)
per-frame `Float32` particle trajectories `(particles_x, particles_v, particles_w)`.
`wall_time_limit` bounds the solver time (`time_push + time_remap`), excluding symplecticity
diagnostic overhead. `symp_every` sets the remap cadence for per-remap symplecticity defects
(`0` skips them).

Needs `using VlasovMethods`, which loads `ParticleRemappingVlasovMethodsExt`.
"""
function run_realistic_pic end

"""
    run_continuum_reference(case::RealisticPICCase; solver = :grid_arakawa, nx = 64,
                            nv = 256, dt = 0.05, save_dt = 0.5)

Run a continuum 1D1V Vlasov–Poisson reference solver for `case`. Supports `:grid_arakawa` on
`VlasovMethods 0.5.1+` and `:spline_galerkin` whenever `isdefined(VlasovMethods, :GalerkinMidpoint)`.

Needs `using VlasovMethods`, which loads `ParticleRemappingVlasovMethodsExt`.
"""
function run_continuum_reference end
