# Realistic long-time 1D1V Vlasov–Poisson benchmark cases, quiet-start stratified-jittered
# weighted loader, fixed and adaptive remap triggers, 11-method factory, open/closed-loop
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
`nothing` for `:none`. `:gauge` attaches a velocity-box barrier at `V_box = case.V`; `:sliced`
uses state-anchored lifts with quantile momentum targets wrapped in `GaugeProjectedRemap`;
projection variants wrap `[0, L)` methods in `GaugeProjectedRemap(ShiftedRemap(method, L/2, L),
grid; V_box = V)` with `β = 0.1`, `energy_weight = 100.0`, `maxit = 10`, `target_exponent = 0.25`,
`moser_floor = 1e-4`, and `clamp_box = true` (`:projection` and `:projection_charge` use
`nξ = 12, nv = 14, nw = 6`; `:nonseparable` and `:nonseparable_charge` use
`nξ = 6, nv = 7, nℓ = 3`; `*_charge` variants attach `ChargeConservingReweighting(L, nx)`);
`:grid_m4prime` uses 4th-order `M4PrimeGridResample`; `:moment_merge_split` scales
`max_per_cell = max(2, ceil(Int, 2.5 * N / (nx * 16)))` so large-`N` runs stay `O(N)`.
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
        return GaugeRezoning(grid; V_box = V, dτ0 = 0.25)
    elseif key === :sliced
        B_v = _nearest_divisor(N, 15 * sqrt(N / 900))
        B_x = _nearest_divisor(N, 90 * sqrt(N / 900))
        Vmax = max(V, maximum(abs, case.markers.v))
        Vmax > 0 || throw(ArgumentError(
            "realistic_pic_method(:sliced) needs max |v| > 0, got $Vmax"))
        inner = SlicedQuantileRemap(; Lx = L / 2, Vmax, B_v, B_x, β_mean_q = 0.5,
            β_intra_q = 0.5, β_mean_p = 0.15, β_intra_p = 0.15, iterations = 0,
            state_anchors = true, quantile_momentum_targets = true)
        return GaugeProjectedRemap(inner, grid; V_box = V)
    elseif key === :projection
        inner = ShiftedRemap(
            KickDriftRemap(; L, V, nξ = 12, nv = 14, nw = 6, projection = hats, β = 0.1,
                maxit = 10, target_exponent = 0.25, moser_floor = 1e-4, clamp_box = true,
                energy_weight = 100.0),
            shift, L)
        return GaugeProjectedRemap(inner, grid; V_box = V)
    elseif key === :projection_charge
        inner = ShiftedRemap(
            KickDriftRemap(; L, V, nξ = 12, nv = 14, nw = 6, projection = hats, β = 0.1,
                maxit = 10, target_exponent = 0.25, moser_floor = 1e-4, clamp_box = true,
                energy_weight = 100.0, charge = ChargeConservingReweighting(L, nx)),
            shift, L)
        return GaugeProjectedRemap(inner, grid; V_box = V)
    elseif key === :nonseparable
        inner = ShiftedRemap(
            NonSeparableRemap(; L, V, nξ = 6, nv = 7, nℓ = 3, projection = hats, β = 0.1,
                maxit = 10, target_exponent = 0.25, moser_floor = 1e-4, clamp_box = true,
                energy_weight = 100.0),
            shift, L)
        return GaugeProjectedRemap(inner, grid; V_box = V)
    elseif key === :nonseparable_charge
        inner = ShiftedRemap(
            NonSeparableRemap(; L, V, nξ = 6, nv = 7, nℓ = 3, projection = hats, β = 0.1,
                maxit = 10, target_exponent = 0.25, moser_floor = 1e-4, clamp_box = true,
                energy_weight = 100.0, charge = ChargeConservingReweighting(L, nx)),
            shift, L)
        return GaugeProjectedRemap(inner, grid; V_box = V)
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
