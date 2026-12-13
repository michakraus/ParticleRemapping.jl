# Realistic long-time 1D1V Vlasov–Poisson benchmark cases, quiet-start stratified-jittered
# weighted loader, fixed and adaptive remap triggers, 11-method factory, open/closed-loop
# canonical map hooks, and extension runner stubs. All names here remain module-qualified
# under `ParticleRemapping` (no top-level exports).

using LinearAlgebra: Diagonal, Symmetric, cholesky, dot, issuccess
using SparseArrays: SparseMatrixCSC, sparse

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
    stratified_weighted_markers(f, L, V, N; seed = 1234, m = 1.0, nq_x = 128, nq_v = 256,
                                v_symmetric = false)

Build `N = n² ≥ 4` quiet-start stratified-jittered weighted markers on `[−L/2, L/2) × [−V, V]`
using `Xoshiro(seed)`. Places one jittered marker strictly inside each cell of an `n × n` grid,
evaluates `f(x + L/2, v)` on `[0, L) × [−V, V]`, and normalises the strictly positive weights to
the `nq_x × nq_v` midpoint-quadrature mass `M₀` of `f` on `[0, L) × [−V, V]`.

When `v_symmetric = true`, velocity cells `iv` and `n + 1 − iv` are sampled in antithetic pairs
`(x, v)` and `(x, −v)` (for odd `n`, the middle velocity row pairs `(x, v)` with `(−x, −v)` across
`ix` and `n + 1 − ix` and places the centre cell at `v = 0`, nudged only where `f(x, 0) == 0`),
so every `v`-even density yields zero initial total momentum to round-off for even `n`, and for
odd `n` whenever `f` is also symmetric about `x = L/2` (up to any centre-cell nudge).
"""
function stratified_weighted_markers(f, L::Real, V::Real, N::Integer; seed::Integer = 1234,
        m::Real = 1.0, nq_x::Integer = 128, nq_v::Integer = 256,
        v_symmetric::Bool = false)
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
    M0 = zero(Float64)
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
    if v_symmetric
        half = n ÷ 2
        for ix in 1:n
            for iv in 1:half
                ux = 0.01 + 0.98 * rand(rng)
                uv = 0.01 + 0.98 * rand(rng)
                x0L = (ix - 1 + ux) * dx
                xa = x0L - hL
                va = -Vf + (iv - 1 + uv) * dv
                val1 = Float64(f(x0L, va))
                val2 = Float64(f(x0L, -va))
                idx1 = (ix - 1) * n + iv
                idx2 = (ix - 1) * n + (n + 1 - iv)
                xs[idx1] = xa
                vs[idx1] = va
                ws[idx1] = (val1 * dx) * dv
                xs[idx2] = xa
                vs[idx2] = -va
                ws[idx2] = (val2 * dx) * dv
            end
        end
        if isodd(n)
            iv_mid = half + 1
            for ix in 1:half
                ux = 0.01 + 0.98 * rand(rng)
                # Keep va strictly inside (-dv/2, 0) so va and -va stay off v = 0.
                uv = 0.01 + 0.48 * rand(rng)
                x0L = (ix - 1 + ux) * dx
                xa = x0L - hL
                va = -Vf + (iv_mid - 1 + uv) * dv
                x0L_m = Lf - x0L
                val1 = Float64(f(x0L, va))
                val2 = Float64(f(x0L_m, -va))
                idx1 = (ix - 1) * n + iv_mid
                idx2 = (n - ix) * n + iv_mid
                xs[idx1] = xa
                vs[idx1] = va
                ws[idx1] = (val1 * dx) * dv
                xs[idx2] = -xa
                vs[idx2] = -va
                ws[idx2] = (val2 * dx) * dv
            end
            ix_mid = half + 1
            ux = 0.01 + 0.98 * rand(rng)
            x0L = (ix_mid - 1 + ux) * dx
            xa = x0L - hL
            va = 0.0
            val = Float64(f(x0L, va))
            if val == 0.0
                va = 1e-6 * dv
                val = Float64(f(x0L, va))
            end
            idx_c = (ix_mid - 1) * n + iv_mid
            xs[idx_c] = xa
            vs[idx_c] = va
            ws[idx_c] = (val * dx) * dv
        end
    else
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
`[0, L) × [−V, V]`. Uses `v_symmetric = true` in [`stratified_weighted_markers`](@ref) for the
`v`-even cases (`:two_stream`, `:nonlinear_landau`, `:linear_landau`) so their initial total
momentum is zero to round-off.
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

    v_symmetric = name !== :bump_on_tail
    markers = stratified_weighted_markers(f, L, V, N; seed, v_symmetric)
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
    adaptive_distortion_trigger(N; check_every = 10, min_steps_between = 20, t_min = 0.0,
                                poisson_factor = 1.1, empty_frac_threshold = 0.05,
                                gx = 16, gv = 16) -> AdaptiveDistortionTrigger

Build an [`AdaptiveDistortionTrigger`](@ref) whose `rstd_threshold` scales with the
Poisson cell-count baseline `σ_P = √(gx * gv / N)` as `poisson_factor * σ_P`. At
`N = 2500` with `gx = gv = 16` and `poisson_factor = 1.1`, `rstd_threshold = 0.352`
(matching the default `0.35`); at `N = 50_625`, `rstd_threshold ≈ 0.0782`, preventing the
adaptive trigger from falling silent at large `N`.
"""
function adaptive_distortion_trigger(N::Integer; check_every::Integer = 10,
        min_steps_between::Integer = 20, t_min::Real = 0.0, poisson_factor::Real = 1.1,
        empty_frac_threshold::Real = 0.05, gx::Integer = 16, gv::Integer = 16)
    N >= 1 || throw(ArgumentError(
        "adaptive_distortion_trigger needs N >= 1, got N = $N"))
    gx >= 1 || throw(ArgumentError(
        "adaptive_distortion_trigger needs gx >= 1, got gx = $gx"))
    gv >= 1 || throw(ArgumentError(
        "adaptive_distortion_trigger needs gv >= 1, got gv = $gv"))
    pf = Float64(poisson_factor)
    isfinite(pf) && pf > 0.0 || throw(ArgumentError(
        "adaptive_distortion_trigger needs finite poisson_factor > 0, got poisson_factor = $poisson_factor"))
    rstd_threshold = pf * sqrt((Float64(gx) * Float64(gv)) / Float64(N))
    AdaptiveDistortionTrigger(; check_every, min_steps_between, t_min, rstd_threshold,
        empty_frac_threshold, gx, gv)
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
    GaugeProjectedRemap(method, grid; V_box = Inf, barrier = 1e-6, max_backtrack = 6)

Compose a spatial-redistribution remap `method` with a trailing convex KL-entropy gauge projection
([`gauge_moment_project`](@ref)) onto the pre-remap grid charge and global kinetic energy on
`grid`, keeping every velocity inside `[−V_box, V_box]`. Because the trailing gauge step fixes
every marker's canonical coordinates `(X, P)`, total momentum and open-loop symplecticity of
`method` are preserved identically. For parametrised projection remaps (`KickDriftRemap`,
`NonSeparableRemap` wrapped in `ShiftedRemap`), if the fitted parameters `θ` violate kinetic-energy
feasibility, `θ` is backtracked along `s ⋅ θ` (`s = 2⁻ᵏ`, up to `max_backtrack` halvings) until
exact charge and kinetic-energy conservation succeed.
"""
struct GaugeProjectedRemap{M <: AbstractRemap, G <: PeriodicGrid, T <: Real} <:
       AbstractRemap
    method::M
    grid::G
    V_box::T
    barrier::T
    max_backtrack::Int

    function GaugeProjectedRemap(method::M, grid::G, V_box::T, barrier::T,
            max_backtrack::Int) where {M <: AbstractRemap, G <: PeriodicGrid, T <: Real}
        (V_box > zero(T) && !isnan(V_box)) ||
            throw(ArgumentError("V_box must be positive (or Inf), got $V_box"))
        (isfinite(barrier) && barrier >= zero(T)) ||
            throw(ArgumentError("barrier must be finite and non-negative, got $barrier"))
        max_backtrack >= 0 ||
            throw(ArgumentError("max_backtrack must be non-negative, got $max_backtrack"))
        new{M, G, T}(method, grid, V_box, barrier, max_backtrack)
    end
end

function GaugeProjectedRemap(method::AbstractRemap, grid::PeriodicGrid;
        V_box::Real = Inf, barrier::Real = 1e-6, max_backtrack::Integer = 6)
    Vb, bar = promote(float(V_box), float(barrier))
    GaugeProjectedRemap(method, grid, Vb, bar, Int(max_backtrack))
end

function remap(
        gp::GaugeProjectedRemap{<:ShiftedRemap{<:Union{KickDriftRemap, NonSeparableRemap}}},
        mk::Markers)
    r1 = remap(gp.method, mk)
    par = r1.info.parametrisation
    θ = r1.info.θ
    wt_0 = r1.markers.w
    wt_fit = r1.info.targets.w
    shift = gp.method.shift
    L = gp.method.L
    x_in = mod.(mk.x .+ shift, L)
    p_in = momentum(mk)
    m = mk.m
    V_box = gp.V_box
    K_ref = kinetic_energy(mk)
    M_ref = sum(mk.w)
    for bt in 0:(gp.max_backtrack)
        s = ldexp(1.0, -bt)
        X_s, P_s = if bt == 0
            r1.info.X, r1.info.P
        else
            Xa, Pa, _ = Projection._apply_map(par, s .* θ, x_in, p_in, mk.w, m)
            Xa, Pa
        end
        all(isfinite, X_s) && all(isfinite, P_s) || continue
        K_min = sum(abs, P_s)^2 / (2 * m * M_ref)
        K_min < 0.98 * K_ref || continue
        x_s = periodic_wrap.(X_s .- shift, L / 2)
        wt = bt == 0 ? wt_0 : wt_fit
        w_pr = max.(wt, 1.05 .* abs.(P_s) ./ (m * V_box) .+ 1e-14)
        mk_l = from_canonical(x_s, P_s, w_pr; m)
        dτmin = bt < gp.max_backtrack ? 0.25 : 1e-4
        proj = gauge_moment_project(mk_l, mk, gp.grid; V_box, barrier = gp.barrier,
            dτ0 = 1.0, dτmin)
        if proj.τ == 1.0 && proj.dK < 1e-10 && proj.dQ < 1e-10
            return RemapResult(proj.markers,
                (; inner = r1.info, scale_θ = s, X = X_s, P = P_s,
                    gauge_τ = proj.τ, gauge_dM = proj.dM, gauge_dK = proj.dK,
                    gauge_dQ = proj.dQ))
        end
    end
    RemapResult(Markers(copy(mk.x), copy(mk.v), copy(mk.w); m),
        (; inner = r1.info, scale_θ = 0.0, X = x_in, P = p_in,
            gauge_τ = 1.0, gauge_dM = 0.0, gauge_dK = 0.0, gauge_dQ = 0.0))
end

function remap(gp::GaugeProjectedRemap, mk::Markers)
    r1 = remap(gp.method, mk)
    P1 = momentum(r1.markers)
    m = mk.m
    K_ref = kinetic_energy(mk)
    M_ref = sum(mk.w)
    K_min = sum(abs, P1)^2 / (2 * m * M_ref)
    if all(isfinite, r1.markers.x) && all(isfinite, P1) && K_min < 0.98 * K_ref
        x1 = periodic_wrap.(r1.markers.x, gp.grid.L / 2)
        w_base = length(r1.markers) == length(mk) ? mk.w : r1.markers.w
        w_pr = max.(w_base, 1.05 .* abs.(P1) ./ (m * gp.V_box) .+ 1e-14)
        mk_l = from_canonical(x1, P1, w_pr; m)
        proj = gauge_moment_project(mk_l, mk, gp.grid; V_box = gp.V_box,
            barrier = gp.barrier, dτ0 = 1.0, dτmin = 0.25)
        if proj.τ == 1.0 && proj.dK < 1e-10 && proj.dQ < 1e-10
            return RemapResult(proj.markers,
                (; inner = r1.info, scale_θ = 1.0, gauge_τ = proj.τ, gauge_dM = proj.dM,
                    gauge_dK = proj.dK, gauge_dQ = proj.dQ))
        end
    end
    RemapResult(Markers(copy(mk.x), copy(mk.v), copy(mk.w); m),
        (; inner = r1.info, scale_θ = 0.0, gauge_τ = 1.0, gauge_dM = 0.0,
            gauge_dK = 0.0, gauge_dQ = 0.0))
end

"""
    WeightedMomentSqueeze(method, L, V_box, nx; K_mom = (0, 1, 2),
                          weight_mode = :control_variate, max_backtrack = 6)

Compose an open-loop symplectic remap `method` with a trailing phase-space-consistent weight
projection and exact [`SlicedRedistribution.weighted_canonical_squeeze`](@ref):

1. Estimate phase-space-consistent target weights `w* > 0` at the post-map coordinates `(X, V)`
   with `V = P / (m w)` via a periodic-`x` / clamped-`v` cubic B-spline density ratio
   (`weight_mode = :control_variate`, `:direct`, or `:keep_weights`).
2. Solve the strictly convex dual maximum-entropy problem for positive weights
   `w̄ = w* ⊙ exp(Aᵀ λ)` matching the pre-remap periodic cubic B-spline grid moments `k ∈ K_mom`
   on `[0, L)` shifted by `L / 2` (default `(0, 1, 2)`: charge, current, and local kinetic
   energy).
3. Apply `weighted_canonical_squeeze` with `μ = w̄ / w` and anchor `q_anc = X`, preserving
   exact open-loop symplecticity, total momentum, and particle velocities `v̄ = V` when
   `1 ∈ K_mom`.

For parametrised projection remaps (`KickDriftRemap`, `NonSeparableRemap` wrapped in
`ShiftedRemap`), if the fitted parameters `θ` fail moment feasibility or velocity bounds, `θ`
is backtracked along `s ⋅ θ` (`s = 2⁻ᵏ`, up to `max_backtrack` halvings).
"""
struct WeightedMomentSqueeze{M <: AbstractRemap, KT <: Tuple, T <: Real} <: AbstractRemap
    method::M
    L::T
    V_box::T
    nx::Int
    K_mom::KT
    weight_mode::Symbol
    max_backtrack::Int

    function WeightedMomentSqueeze(method::M, L::T, V_box::T, nx::Int, K_mom::KT,
            weight_mode::Symbol, max_backtrack::Int) where {
            M <: AbstractRemap, KT <: Tuple, T <: Real}
        isfinite(L) && L > zero(T) ||
            throw(ArgumentError("WeightedMomentSqueeze needs finite L > 0, got L = $L"))
        isfinite(V_box) && V_box > zero(T) || throw(ArgumentError(
            "WeightedMomentSqueeze needs finite V_box > 0, got V_box = $V_box"))
        nx >= 1 ||
            throw(ArgumentError("WeightedMomentSqueeze needs nx >= 1, got nx = $nx"))
        (!isempty(K_mom) && all(k -> k isa Integer && k >= 0, K_mom)) ||
            throw(ArgumentError(
                "WeightedMomentSqueeze needs non-empty non-negative integer K_mom, got $K_mom"))
        weight_mode in (:control_variate, :direct, :keep_weights) || throw(ArgumentError(
            "weight_mode must be :control_variate, :direct, or :keep_weights, got :$weight_mode"))
        max_backtrack >= 0 || throw(ArgumentError(
            "max_backtrack must be non-negative, got $max_backtrack"))
        new{M, KT, T}(method, L, V_box, nx, K_mom, weight_mode, max_backtrack)
    end
end

function WeightedMomentSqueeze(method::AbstractRemap, L::Real, V_box::Real, nx::Integer;
        K_mom::Tuple = (0, 1, 2), weight_mode::Symbol = :control_variate,
        max_backtrack::Integer = 6)
    Lf, Vf = promote(float(L), float(V_box))
    WeightedMomentSqueeze(method, Lf, Vf, Int(nx), K_mom, weight_mode, Int(max_backtrack))
end

function _wms_cubic_moment_matrix(L::T, nx::Int, x::AbstractVector, v::AbstractVector,
        K_vec::Vector{Int}) where {T <: Real}
    b = UniformBasis(zero(T), L / nx, nx, true)
    hL = L / T(2)
    N = length(x)
    nK = length(K_vec)
    rows = Int[]
    cols = Int[]
    vals = T[]
    sizehint!(rows, 4 * N * nK)
    sizehint!(cols, 4 * N * nK)
    sizehint!(vals, 4 * N * nK)
    @inbounds for a in 1:N
        xa = mod(T(x[a]) + hL, L)
        va = T(v[a])
        eachnonzero(b, xa) do i, Bi, _
            for (q, k) in enumerate(K_vec)
                push!(rows, (q - 1) * nx + i)
                push!(cols, a)
                push!(vals, T(Bi) * (k == 0 ? one(T) : va^k))
            end
        end
    end
    sparse(rows, cols, vals, nK * nx, N)
end

function _wms_deposit_cubic_2d(x::AbstractVector, v::AbstractVector, q::AbstractVector,
        L::T, V::T, nx_f::Int, nv_f::Int) where {T <: Real}
    bx = UniformBasis(zero(T), L / nx_f, nx_f, true)
    bv = UniformBasis(-V, T(2) * V / (nv_f - 1), nv_f, false)
    hL = L / T(2)
    G = zeros(T, nx_f, nv_f)
    @inbounds for a in eachindex(x)
        xa = mod(T(x[a]) + hL, L)
        va = clamp(T(v[a]), -V, V)
        qa = T(q[a])
        eachnonzero(bx, xa) do i, Bi, _
            qBi = qa * T(Bi)
            eachnonzero(bv, va) do j, Bj, _
                G[i, j] += qBi * T(Bj)
            end
        end
    end
    bx, bv, G
end

function _wms_eval_cubic_2d(bx::UniformBasis, bv::UniformBasis, G::Matrix{T},
        x::AbstractVector, v::AbstractVector, L::T, V::T) where {T <: Real}
    hL = L / T(2)
    out = zeros(T, length(x))
    @inbounds for a in eachindex(x)
        xa = mod(T(x[a]) + hL, L)
        va = clamp(T(v[a]), -V, V)
        eachnonzero(bx, xa) do i, Bi, _
            BiT = T(Bi)
            eachnonzero(bv, va) do j, Bj, _
                out[a] += BiT * T(Bj) * G[i, j]
            end
        end
    end
    out
end

function _wms_estimate_target_weights(X::AbstractVector, Vnew::AbstractVector,
        mk_ref::Markers, L::T, V_box::T; mode::Symbol = :control_variate,
        floor_rel::T = T(1e-8)) where {T <: Real}
    N = length(mk_ref)
    if mode === :keep_weights
        return collect(T, mk_ref.w)
    end
    n_side = isqrt(N)
    nx_f = clamp(round(Int, n_side / 2.5), 12, 48)
    nv_f = clamp(round(Int, n_side / 2.5) + 1, 13, 49)
    ones_N = ones(T, N)
    bx, bv, F_old = _wms_deposit_cubic_2d(
        mk_ref.x, mk_ref.v, mk_ref.w, L, V_box, nx_f, nv_f)
    _, _, G_new = _wms_deposit_cubic_2d(X, Vnew, ones_N, L, V_box, nx_f, nv_f)
    f_at_new = _wms_eval_cubic_2d(bx, bv, F_old, X, Vnew, L, V_box)
    g_at_new = _wms_eval_cubic_2d(bx, bv, G_new, X, Vnew, L, V_box)
    f_floor = floor_rel * maximum(F_old; init = zero(T))
    g_mean = sum(G_new) / length(G_new)
    g_floor = T(1e-6) * g_mean
    w_star = Vector{T}(undef, N)
    if mode === :direct
        @inbounds for a in 1:N
            w_star[a] = max(f_at_new[a], f_floor) / max(g_at_new[a], g_floor)
        end
    else
        _, _, G_old = _wms_deposit_cubic_2d(
            mk_ref.x, mk_ref.v, ones_N, L, V_box, nx_f, nv_f)
        f_at_old = _wms_eval_cubic_2d(bx, bv, F_old, mk_ref.x, mk_ref.v, L, V_box)
        g_at_old = _wms_eval_cubic_2d(bx, bv, G_old, mk_ref.x, mk_ref.v, L, V_box)
        @inbounds for a in 1:N
            ratio_f = (f_at_new[a] + f_floor) / (f_at_old[a] + f_floor)
            ratio_g = (g_at_old[a] + g_floor) / (g_at_new[a] + g_floor)
            w_star[a] = T(mk_ref.w[a]) * clamp(ratio_f * ratio_g, T(0.05), T(20.0))
        end
    end
    w_sum = sum(w_star)
    if isfinite(w_sum) && w_sum > zero(T)
        w_star .*= T(sum(mk_ref.w)) / w_sum
    end
    w_star
end

# Strictly convex dual Newton solver: find λ so `A * (w_star .* exp.(A' * λ)) = target_m`.
function _wms_maxent_reweight(A::SparseMatrixCSC{T, Int}, w_star::Vector{T},
        target_m::Vector{T}, scales::Vector{T}; tol::T = T(1e-12), maxit::Int = 40,
        reg::T = T(1e-12)) where {T <: Real}
    nc = size(A, 1)
    At = sparse(transpose(A))
    λ = zeros(T, nc)
    w = copy(w_star)
    for it in 1:maxit
        η = At * λ
        if maximum(abs, η; init = zero(T)) > T(500.0)
            return (; w = copy(w_star), λ, iterations = it, converged = false, res = T(Inf))
        end
        @. w = w_star * exp(η)
        F = A * w .- target_m
        res = mapreduce((fi, si) -> abs(fi) / si, max, F, scales; init = zero(T))
        if res < tol
            return (; w, λ, iterations = it - 1, converged = true, res)
        end
        H = Matrix(A * Diagonal(w) * At)
        d = [max(sqrt(max(H[i, i], zero(T))), T(1e-15)) for i in 1:nc]
        Heq = H ./ d ./ d'
        @inbounds for i in 1:nc
            Heq[i, i] += reg
        end
        rhs = F ./ d
        chol = cholesky(Symmetric(Heq); check = false)
        δeq = if issuccess(chol)
            -(chol \ rhs)
        else
            -(Remapping._equilibrated_pinv(Heq; rtol = 1e-10) * rhs)
        end
        δ = δeq ./ d
        Aδ = At * δ
        δm = dot(δ, target_m)
        Fδ = dot(F, δ)
        max_Aδ = maximum(abs, Aδ; init = zero(T))
        s = one(T)
        while s > T(1e-12)
            if s * max_Aδ < T(100.0)
                ΔΦ = -s * δm
                @inbounds for a in eachindex(w)
                    ΔΦ += w[a] * expm1(s * Aδ[a])
                end
                if isfinite(ΔΦ) && ΔΦ <= T(1e-4) * s * Fδ
                    break
                end
            end
            s /= T(2)
        end
        @. λ += s * δ
    end
    η = At * λ
    @. w = w_star * exp(η)
    F = A * w .- target_m
    res = mapreduce((fi, si) -> abs(fi) / si, max, F, scales; init = zero(T))
    (; w, λ, iterations = maxit, converged = res < T(1e-9), res)
end

function _apply_weighted_moment_squeeze(X::AbstractVector, P::AbstractVector,
        w_in::AbstractVector, mk_ref::Markers, L::T, V_box::T, nx::Int,
        K_vec::Vector{Int}, weight_mode::Symbol) where {T <: Real}
    N = length(mk_ref)
    m = T(mk_ref.m)
    fallback() = (; ok = false,
        markers = Markers(copy(mk_ref.x), copy(mk_ref.v), copy(mk_ref.w); m = mk_ref.m),
        μ = ones(T, N), q_anc = collect(T, mk_ref.x), res = T(Inf))
    if length(X) != N || length(P) != N || length(w_in) != N ||
       !all(w -> isfinite(w) && w > zero(T), w_in)
        return fallback()
    end
    Vnew = Vector{T}(undef, N)
    @inbounds for a in 1:N
        Vnew[a] = T(P[a]) / (m * T(w_in[a]))
    end
    V_cap = max(V_box, maximum(abs, mk_ref.v; init = zero(T)))
    if !(all(isfinite, X) && all(isfinite, Vnew) &&
         maximum(abs, Vnew; init = zero(T)) <= T(1.001) * V_cap)
        return fallback()
    end
    x_wrap = periodic_wrap.(T.(X), L / T(2))
    w_star = _wms_estimate_target_weights(
        x_wrap, Vnew, mk_ref, L, V_box; mode = weight_mode)
    A_ref = _wms_cubic_moment_matrix(L, nx, mk_ref.x, mk_ref.v, K_vec)
    w_ref_vec = collect(T, mk_ref.w)
    target_m = A_ref * w_ref_vec
    scales = Vector{T}(undef, length(target_m))
    abs_m = abs.(A_ref) * w_ref_vec
    for q in eachindex(K_vec)
        idx = ((q - 1) * nx + 1):(q * nx)
        s_k = max(maximum(view(abs_m, idx); init = zero(T)), T(1e-12))
        scales[idx] .= s_k
    end
    A_new = _wms_cubic_moment_matrix(L, nx, x_wrap, Vnew, K_vec)
    sol = _wms_maxent_reweight(A_new, w_star, target_m, scales)
    if !sol.converged || !all(w -> isfinite(w) && w > zero(T), sol.w)
        return fallback()
    end
    w_in_vec = collect(T, w_in)
    Wtot = sum(w_in_vec)
    μ = sol.w ./ w_in_vec
    μ .*= Wtot / dot(μ, w_in_vec)
    w_bar = μ .* w_in_vec
    q_anc = copy(x_wrap)
    P_in = eltype(P) === T ? P : T.(P)
    q_bar, P_bar = SlicedRedistribution.weighted_canonical_squeeze(
        x_wrap, P_in, w_in_vec, μ, q_anc)
    V_bar = P_bar ./ (m .* w_bar)
    if !(all(isfinite, q_bar) && all(isfinite, V_bar) && all(isfinite, w_bar))
        return fallback()
    end
    (; ok = true, markers = Markers(q_bar, V_bar, w_bar; m = mk_ref.m), μ, q_anc,
        res = sol.res)
end

function remap(
        wms::WeightedMomentSqueeze{
            <:ShiftedRemap{<:Union{KickDriftRemap, NonSeparableRemap}}, KT, T},
        mk::Markers) where {KT, T}
    r1 = remap(wms.method, mk)
    par = r1.info.parametrisation
    θ = r1.info.θ
    shift = wms.method.shift
    L = wms.method.L
    x_in = mod.(mk.x .+ shift, L)
    p_in = momentum(mk)
    m = mk.m
    K_vec = Int[k for k in wms.K_mom]
    for bt in 0:(wms.max_backtrack)
        s = ldexp(one(T), -bt)
        X_s, P_s = if bt == 0
            r1.info.X, r1.info.P
        else
            Xa, Pa, _ = Projection._apply_map(par, s .* θ, x_in, p_in, mk.w, m)
            Xa, Pa
        end
        all(isfinite, X_s) && all(isfinite, P_s) || continue
        x_unw = X_s .- shift
        sq = _apply_weighted_moment_squeeze(
            x_unw, P_s, mk.w, mk, wms.L, wms.V_box, wms.nx, K_vec, wms.weight_mode)
        if sq.ok
            return RemapResult(sq.markers,
                (; inner = r1.info, scale_θ = s, X = X_s, P = P_s, μ = sq.μ,
                    q_anc = sq.q_anc, w_in = collect(T, mk.w), ok = true,
                    moment_res = sq.res))
        end
    end
    RemapResult(Markers(copy(mk.x), copy(mk.v), copy(mk.w); m),
        (; inner = r1.info, scale_θ = zero(T),
            X = x_in, P = p_in, μ = ones(T, length(mk)),
            q_anc = collect(T, mk.x), w_in = collect(T, mk.w), ok = false,
            moment_res = T(Inf)))
end

function remap(wms::WeightedMomentSqueeze{M, KT, T}, mk::Markers) where {M, KT, T}
    r1 = remap(wms.method, mk)
    X1 = r1.markers.x
    P1 = momentum(r1.markers)
    w1 = r1.markers.w
    K_vec = Int[k for k in wms.K_mom]
    sq = _apply_weighted_moment_squeeze(
        X1, P1, w1, mk, wms.L, wms.V_box, wms.nx, K_vec, wms.weight_mode)
    if sq.ok
        return RemapResult(sq.markers,
            (; inner = r1.info, scale_θ = one(T), X = copy(X1), P = P1, μ = sq.μ,
                q_anc = sq.q_anc, w_in = collect(T, w1), ok = true,
                moment_res = sq.res))
    end
    RemapResult(Markers(copy(mk.x), copy(mk.v), copy(mk.w); m = mk.m),
        (; inner = r1.info, scale_θ = zero(T), X = copy(mk.x), P = momentum(mk),
            μ = ones(T, length(mk)), q_anc = collect(T, mk.x), w_in = collect(T, mk.w),
            ok = false, moment_res = T(Inf)))
end

"""
    REALISTIC_PIC_METHODS

The eleven method keys accepted by `realistic_pic_method`: `:none`, `:gauge`, `:sliced`,
`:projection`, `:projection_charge`, `:nonseparable`, `:nonseparable_charge`,
`:grid_lumped`, `:grid_m4prime`, `:fe_projection`, and `:moment_merge_split`.
"""
const REALISTIC_PIC_METHODS = (:none, :gauge, :sliced, :projection, :projection_charge,
    :nonseparable, :nonseparable_charge, :grid_lumped, :grid_m4prime, :fe_projection,
    :moment_merge_split)

"""
    realistic_pic_method(key::Symbol, case::RealisticPICCase)

Build the remap method for `key` (one of `REALISTIC_PIC_METHODS`) sized to `case`. Returns
`nothing` for `:none`. `:gauge` uses periodic cubic B-spline moment constraints
(`shape_order = 3`), velocity-weighted objective (`vel_weight = 1.0`), damped targets
(`target_relax = 0.25`), and tight velocity-box barrier (`V_box = case.V`,
`μ_up_cap = μ_dn_cap = 0.25`); `:sliced` uses state-anchored `Ψ_q` and velocity-ordered local
momentum-conserving `Ψ_p` (`velocity_momentum_lift = true`) wrapped in
`WeightedMomentSqueeze` onto cubic B-spline `(M⁽⁰⁾, M⁽¹⁾, M⁽²⁾)`; `:projection`,
`:projection_charge`, `:nonseparable`, and `:nonseparable_charge` wrap `[0, L)` methods with
uniform-density Moser targets (`target_exponent = 0.0`, `clamp_box = true`) and weight-consistent
fitting (`fit_weights = :input`, `β = 1e-2`, `maxit = 10`) in
`WeightedMomentSqueeze(ShiftedRemap(method, L/2, L), L, V, nx)` (`:projection` and
`:projection_charge` use `:control_B` with `nξ = 12, nv = 14, nw = 6`; `:nonseparable` and
`:nonseparable_charge` use `nξ = 6, nv = 7, nℓ = 3`; `*_charge` variants attach
`ChargeConservingReweighting(L, nx)`); `:grid_m4prime` uses 4th-order `M4PrimeGridResample`;
`:moment_merge_split` scales `max_per_cell = max(2, ceil(Int, 2.5 * N / (nx * 16)))` so
large-`N` runs stay `O(N)`.
"""
function realistic_pic_method(key::Symbol, case::RealisticPICCase)
    L, V, nx = case.L, case.V, case.nx
    N = length(case.markers)
    shift = L / 2
    grid = PeriodicGrid(L, nx)
    n_hat_x = min(16, max(4, min(nx, isqrt(N))))
    hats = HatProjection(n_hat_x, n_hat_x + 1)

    if key === :none
        return nothing
    elseif key === :gauge
        return GaugeRezoning(grid; K = (0, 2), shape_order = 3, vel_weight = 1.0,
            target_relax = 0.25, V_box = V, μ_up_cap = 0.25, μ_dn_cap = 0.25, dτ0 = 0.5)
    elseif key === :sliced
        B_v = _nearest_divisor(N, 15 * sqrt(N / 900))
        B_x = _nearest_divisor(N, 90 * sqrt(N / 900))
        Vmax = max(V, maximum(abs, case.markers.v))
        Vmax > 0 || throw(ArgumentError(
            "realistic_pic_method(:sliced) needs max |v| > 0, got $Vmax"))
        inner = SlicedQuantileRemap(; Lx = L / 2, Vmax, B_v, B_x, β_mean_q = 0.25,
            β_intra_q = 0.25, β_mean_p = 0.15, β_intra_p = 0.15, iterations = 0,
            state_anchors = true, velocity_momentum_lift = true)
        return WeightedMomentSqueeze(inner, L, V, nx; K_mom = (0, 1, 2))
    elseif key === :projection
        inner = ShiftedRemap(
            KickDriftRemap(; variant = :control_B, L, V, nξ = 12, nv = 14, nw = 6,
                projection = hats, β = 1e-2, maxit = 10, target_exponent = 0.0,
                clamp_box = true, fit_weights = :input),
            shift, L)
        return WeightedMomentSqueeze(inner, L, V, nx; K_mom = (0, 1, 2))
    elseif key === :projection_charge
        inner = ShiftedRemap(
            KickDriftRemap(; variant = :control_B, L, V, nξ = 12, nv = 14, nw = 6,
                projection = hats, β = 1e-2, maxit = 10, target_exponent = 0.0,
                clamp_box = true, fit_weights = :input,
                charge = ChargeConservingReweighting(L, nx)),
            shift, L)
        return WeightedMomentSqueeze(inner, L, V, nx; K_mom = (0, 1, 2))
    elseif key === :nonseparable
        inner = ShiftedRemap(
            NonSeparableRemap(; L, V, nξ = 6, nv = 7, nℓ = 3, projection = hats,
                β = 1e-2, maxit = 10, target_exponent = 0.0, clamp_box = true,
                fit_weights = :input),
            shift, L)
        return WeightedMomentSqueeze(inner, L, V, nx; K_mom = (0, 1, 2))
    elseif key === :nonseparable_charge
        inner = ShiftedRemap(
            NonSeparableRemap(; L, V, nξ = 6, nv = 7, nℓ = 3, projection = hats,
                β = 1e-2, maxit = 10, target_exponent = 0.0, clamp_box = true,
                fit_weights = :input, charge = ChargeConservingReweighting(L, nx)),
            shift, L)
        return WeightedMomentSqueeze(inner, L, V, nx; K_mom = (0, 1, 2))
    elseif key === :grid_lumped
        return GridResample(; L, V, projection = hats)
    elseif key === :grid_m4prime
        return M4PrimeGridResample(; L, V)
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

function _open_loop_canonical_map(
        gp::GaugeProjectedRemap{<:ShiftedRemap{<:Union{KickDriftRemap, NonSeparableRemap}}},
        before::Markers, result)
    s = gp.method
    before_in = _shift_in(s, before)
    N = length(before)
    θ_eff = result.info.scale_θ .* result.info.inner.θ
    par = result.info.inner.parametrisation
    w0 = copy(before_in.w)
    mass = before_in.m
    x0 = copy(before.x)
    x0_in = copy(before_in.x)
    shift = s.shift
    return function (z::AbstractVector)
        x_in = x0_in .+ (z[1:N] .- x0)
        p = z[(N + 1):(2N)]
        X, P, _ = Projection._apply_map(par, θ_eff, x_in, p, w0, mass)
        pack(X .- shift, P)
    end
end

function _open_loop_canonical_map(gp::GaugeProjectedRemap, before::Markers, result)
    iszero(result.info.scale_θ) && return z -> copy(z)
    _open_loop_canonical_map(gp.method, before,
        RemapResult(result.markers, result.info.inner))
end

function _closed_loop_canonical_map(
        gp::GaugeProjectedRemap{<:ShiftedRemap{<:Union{KickDriftRemap, NonSeparableRemap}}},
        before::Markers)
    N = length(before)
    w0 = copy(before.w)
    mass = before.m
    shift = gp.method.shift
    return function (z::AbstractVector)
        x = z[1:N]
        p = z[(N + 1):(2N)]
        mk = from_canonical(x, p, w0; m = mass)
        r = try
            remap(gp, mk)
        catch e
            e isa _REMAP_FAILURES || rethrow()
            return fill(NaN, 2N)
        end
        length(r.markers) == N || return fill(NaN, 2N)
        pack(r.info.X .- shift, r.info.P)
    end
end

function _open_loop_canonical_map(
        wms::WeightedMomentSqueeze{
            <:ShiftedRemap{<:Union{KickDriftRemap, NonSeparableRemap}}},
        before::Markers, result)
    (!result.info.ok || iszero(result.info.scale_θ)) && return z -> copy(z)
    s = wms.method
    before_in = _shift_in(s, before)
    N = length(before)
    θ_eff = result.info.scale_θ .* result.info.inner.θ
    par = result.info.inner.parametrisation
    w0 = copy(before_in.w)
    mass = before_in.m
    x0 = copy(before.x)
    x0_in = copy(before_in.x)
    shift = s.shift
    hL = wms.L / 2
    x_unw0 = result.info.X .- shift
    x_shift0 = periodic_wrap.(x_unw0, hL) .- x_unw0
    μ = copy(result.info.μ)
    q_anc = copy(result.info.q_anc)
    return function (z::AbstractVector)
        x_in = x0_in .+ (z[1:N] .- x0)
        p = z[(N + 1):(2N)]
        X, P, _ = Projection._apply_map(par, θ_eff, x_in, p, w0, mass)
        q_in = (X .- shift) .+ x_shift0
        qbar, pbar = SlicedRedistribution.weighted_canonical_squeeze(
            q_in, P, w0, μ, q_anc)
        pack(qbar, pbar)
    end
end

function _open_loop_canonical_map(wms::WeightedMomentSqueeze, before::Markers, result)
    (!result.info.ok || iszero(result.info.scale_θ)) && return z -> copy(z)
    inner_map = _open_loop_canonical_map(wms.method, before,
        RemapResult(result.markers, result.info.inner))
    inner_map === nothing && return nothing
    N = length(before)
    hL = wms.L / 2
    q1_0 = result.info.X
    x_shift0 = periodic_wrap.(q1_0, hL) .- q1_0
    w_in = copy(result.info.w_in)
    μ = copy(result.info.μ)
    q_anc = copy(result.info.q_anc)
    return function (z::AbstractVector)
        out = inner_map(z)
        q_in = out[1:N] .+ x_shift0
        p_in = out[(N + 1):(2N)]
        qbar, pbar = SlicedRedistribution.weighted_canonical_squeeze(
            q_in, p_in, w_in, μ, q_anc)
        pack(qbar, pbar)
    end
end

function _closed_loop_canonical_map(
        wms::WeightedMomentSqueeze{
            <:ShiftedRemap{<:Union{KickDriftRemap, NonSeparableRemap}}},
        before::Markers)
    N = length(before)
    w0 = copy(before.w)
    mass = before.m
    shift = wms.method.shift
    return function (z::AbstractVector)
        x = z[1:N]
        p = z[(N + 1):(2N)]
        mk = from_canonical(x, p, w0; m = mass)
        r = try
            remap(wms, mk)
        catch e
            e isa _REMAP_FAILURES || rethrow()
            return fill(NaN, 2N)
        end
        length(r.markers) == N || return fill(NaN, 2N)
        pack(r.info.X .- shift, momentum(r.markers))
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
