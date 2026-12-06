# The parametrisation of the remap Hamiltonian by tensor-product cubic B-splines in (ξ, v, ln w),
# d = 1: the kick–drift map and the non-separable implicit-midpoint map, with their parameter
# vectors θ, stage by stage.

"""
    AbstractRemapParametrisation

A family of symplectic maps `R_θ` of 1D-1V markers with a parameter vector `θ`:
[`KickDriftParametrisation`](@ref) and [`NonSeparableParametrisation`](@ref). Each implements
[`remap_stages`](@ref) and [`remap_parameter_count`](@ref).
"""
abstract type AbstractRemapParametrisation end

# The `n` cubic splines on `[min ln w, max ln w]`; for equal weights on an interval of unit length
# from `ln w`, so that the stages are the same for every marker.
function _log_weight_basis(w, n)
    lw = log.(w)
    lo, hi = extrema(lw)
    UniformBasis(lo, (hi > lo ? hi - lo : one(hi)) / (n - 1), n, false)
end

"""
    KickDriftParametrisation(w; variant = :weight_dependent, L = 2π, V = 4, nξ = 32, nv = 40,
        nw = 16, stages = 2)

The kick–drift map `R_θ = D_S ∘ K_S ∘ … ∘ D_1 ∘ K_1` of `stages` stages for markers with the
weights `w`, with `nξ` periodic cubic splines `B_i` on `[0, L)`, `nv` cubic splines `B̂_j` on
`[−V, V]` and `nw` cubic splines `C_l` on `[min ln w, max ln w]` (for equal weights on
`[ln w, ln w + 1]`). The `variant` selects the
generating functions:

- `:weight_dependent`: `κ = w Σ λ_il B_i(ξ) C_l(ln w)`, `η = w Σ μ_jl B̂_j(v) C_l(ln w)`;
- `:control_A`: `κ = w̄ Σ λ_i B_i(ξ)`, `η = w̄ Σ μ_j B̂_j(p/(m w̄))` with the mean weight `w̄`, no
  dependence on the weight in `(x, p)`;
- `:control_B`: `κ = w Σ λ_i B_i(ξ)`, `η = w Σ μ_j B̂_j(v)`, one area-preserving map of `(x, v)`.

The parameters of stage `s` are `(vec(λ^s), vec(μ^s))`, stage after stage.
"""
struct KickDriftParametrisation{T <: Real} <: AbstractRemapParametrisation
    variant::Symbol
    Bξ::UniformBasis{T}
    Bv::UniformBasis{T}
    Bl::UniformBasis{T}
    wbar::T
    stages::Int
end

function KickDriftParametrisation(w::AbstractVector; variant::Symbol = :weight_dependent,
        L = 2π, V = 4.0, nξ = 32, nv = 40, nw = 16, stages = 2)
    variant in (:weight_dependent, :control_A, :control_B) ||
        throw(ArgumentError("unknown kick–drift variant $variant"))
    Bl = _log_weight_basis(w, nw)
    KickDriftParametrisation(variant, UniformBasis(0.0, L / nξ, nξ, true),
        UniformBasis(-V, 2V / (nv - 1), nv, false), Bl, float(sum(w) / length(w)), Int(stages))
end

_nw(par::KickDriftParametrisation) = par.variant === :weight_dependent ? length(par.Bl) : 1

"""
    remap_parameter_count(par::AbstractRemapParametrisation)

The length of the parameter vector `θ` of the map `par`.
"""
function remap_parameter_count(par::KickDriftParametrisation)
    par.stages * (length(par.Bξ) + length(par.Bv)) * _nw(par)
end

# Σ c[i, l] B_i'(s) C_l(ℓ) over the nonzero basis functions; Bl === nothing for one constant C.
function _dsum(c, Bs, s, Bl, ℓ)
    acc = zero(eltype(c)) * zero(s)
    eachnonzero(Bs, s) do i, _, dB
        if Bl === nothing
            acc += c[i, 1] * dB
        else
            eachnonzero(Bl, ℓ) do l, C, _
                acc += c[i, l] * dB * C
            end
        end
    end
    acc
end

# Σ c[i, l] B_i'(s) C_l(ℓ) and Σ c[i, l] B_i''(s) C_l(ℓ); Bl === nothing for one constant C.
function _dsum_d2sum(c, Bs, s, Bl, ℓ)
    T = promote_type(eltype(c), typeof(s), typeof(Bs.h),
        Bl === nothing ? Bool : promote_type(typeof(Bl.h), typeof(ℓ)))
    acc1 = Ref(zero(T))
    acc2 = Ref(zero(T))
    _eachnonzero2(Bs, s) do i, _, dB, d2B
        if Bl === nothing
            ci = c[i, 1]
            acc1[] += ci * dB
            acc2[] += ci * d2B
        else
            eachnonzero(Bl, ℓ) do l, C, _
                cil = c[i, l] * C
                acc1[] += cil * dB
                acc2[] += cil * d2B
            end
        end
    end
    acc1[], acc2[]
end

function _kick_drift_loop(par::KickDriftParametrisation, θ, x, p, w, m, history,
        ::Val{V}) where {V}
    Tc = float(promote_type(
        eltype(θ), eltype(x), eltype(p), eltype(w), typeof(m), typeof(par.wbar)))
    N = length(x)
    length(p) == N && length(w) == N ||
        throw(DimensionMismatch("x, p, and w must have the same length"))
    Base.require_one_based_indexing(x, p, w, θ)
    X = Vector{Tc}(x)
    P = Vector{Tc}(p)
    G = Vector{Tc}(undef, N)
    α = w ./ sum(w)
    Bl = V === :weight_dependent ? par.Bl : nothing
    ℓ = V === :weight_dependent ? log.(w) : nothing
    Bξ, Bv, wbar = par.Bξ, par.Bv, par.wbar
    nξ, nv, nw = length(Bξ), length(Bv), _nw(par)
    nk, nd = nξ * nw, nv * nw
    inv_m = inv(Tc(m))
    off = 0
    for _ in 1:(par.stages)
        λ = reshape(view(θ, (off + 1):(off + nk)), nξ, nw)
        μ = reshape(view(θ, (off + nk + 1):(off + nk + nd)), nv, nw)
        off += nk + nd
        # Centroid kick: p_k ↦ p_k − G_k + α_k Σ_j G_j
        Xc = dot(α, X)
        S = zero(Tc)
        @inbounds for k in 1:N
            ξk = X[k] - Xc
            ck = V === :control_A ? wbar : w[k]
            ℓk = Bl === nothing ? nothing : ℓ[k]
            Gk = ck * _dsum(λ, Bξ, ξk, Bl, ℓk)
            G[k] = Gk
            S += Gk
        end
        @inbounds for k in 1:N
            P[k] += α[k] * S - G[k]
        end
        history === nothing || push!(history, (copy(X), copy(P)))
        # Velocity drift: x_k ↦ x_k + gη(v_k, w_k) / (m w_k)
        @inbounds for k in 1:N
            uk = V === :control_A ? P[k] * inv_m / wbar : P[k] * inv_m / w[k]
            ℓk = Bl === nothing ? nothing : ℓ[k]
            X[k] += _dsum(μ, Bv, uk, Bl, ℓk) * inv_m
        end
        history === nothing || push!(history, (copy(X), copy(P)))
    end
    X, P
end

"""
    kick_drift_map(par::KickDriftParametrisation, θ, x, p, w; m = 1, history = nothing)
        -> (X, P)

The image `R_θ(x, p)` of the markers with lifted positions `x`, momenta `p` and weights `w`
(vectors) under the kick–drift map `par` ([`centroid_kick`](@ref) and [`velocity_drift`](@ref)).
A vector `history` receives `(X, P)` after each kick and each drift.
"""
function kick_drift_map(par::KickDriftParametrisation, θ, x, p, w; m = 1, history = nothing)
    if par.variant === :weight_dependent
        return _kick_drift_loop(par, θ, x, p, w, m, history, Val(:weight_dependent))
    elseif par.variant === :control_A
        return _kick_drift_loop(par, θ, x, p, w, m, history, Val(:control_A))
    else
        return _kick_drift_loop(par, θ, x, p, w, m, history, Val(:control_B))
    end
end

function _kick_drift_sensitivities_loop(par::KickDriftParametrisation, θ, x, p, w, m,
        ::Val{V}) where {V}
    Tc = float(promote_type(
        eltype(θ), eltype(x), eltype(p), eltype(w), typeof(m), typeof(par.wbar)))
    N, nθ = length(x), length(θ)
    length(p) == N && length(w) == N ||
        throw(DimensionMismatch("x, p, and w must have the same length"))
    Base.require_one_based_indexing(x, p, w, θ)
    X = Vector{Tc}(x)
    P = Vector{Tc}(p)
    G = Vector{Tc}(undef, N)
    dX = zeros(Tc, nθ, N)
    dP = zeros(Tc, nθ, N)
    dXc = Vector{Tc}(undef, nθ)
    dS = Vector{Tc}(undef, nθ)
    α = w ./ sum(w)
    Bl = V === :weight_dependent ? par.Bl : nothing
    ℓ = V === :weight_dependent ? log.(w) : nothing
    Bξ, Bv, wbar = par.Bξ, par.Bv, par.wbar
    nξ, nv, nw = length(Bξ), length(Bv), _nw(par)
    nk, nd = nξ * nw, nv * nw
    inv_m = inv(Tc(m))
    off = 0
    for s in 1:(par.stages)
        off_k = off
        off_d = off + nk
        λ = reshape(view(θ, (off_k + 1):off_d), nξ, nw)
        μ = reshape(view(θ, (off_d + 1):(off_d + nd)), nv, nw)
        off += nk + nd

        # Centroid kick + exact parameter sensitivities
        Xc = dot(α, X)
        if s > 1
            @inbounds for q in 1:off_k
                acc = zero(Tc)
                for k in 1:N
                    acc += dX[q, k] * α[k]
                end
                dXc[q] = acc
            end
        end
        @inbounds for q in 1:off_d
            dS[q] = zero(Tc)
        end
        S = zero(Tc)
        @inbounds for k in 1:N
            ξk = X[k] - Xc
            ck = V === :control_A ? wbar : w[k]
            ℓk = Bl === nothing ? nothing : ℓ[k]
            acc1, acc2 = _dsum_d2sum(λ, Bξ, ξk, Bl, ℓk)
            Gk = ck * acc1
            gpk = ck * acc2
            G[k] = Gk
            S += Gk
            if s > 1 && gpk != zero(Tc)
                for q in 1:off_k
                    dGk = gpk * (dX[q, k] - dXc[q])
                    dP[q, k] -= dGk
                    dS[q] += dGk
                end
            end
            eachnonzero(Bξ, ξk) do i, _, dBi
                if Bl === nothing
                    q = off_k + i
                    val = ck * dBi
                    dP[q, k] -= val
                    dS[q] += val
                else
                    eachnonzero(Bl, ℓk) do l, Cl, _
                        q = off_k + i + (l - 1) * nξ
                        val = ck * dBi * Cl
                        dP[q, k] -= val
                        dS[q] += val
                    end
                end
            end
        end
        @inbounds for k in 1:N
            αk = α[k]
            P[k] += αk * S - G[k]
            for q in 1:off_d
                dP[q, k] += αk * dS[q]
            end
        end

        # Velocity drift + exact parameter sensitivities
        @inbounds for k in 1:N
            γk = V === :control_A ? inv_m / wbar : inv_m / w[k]
            uk = P[k] * γk
            ℓk = Bl === nothing ? nothing : ℓ[k]
            acc1, acc2 = _dsum_d2sum(μ, Bv, uk, Bl, ℓk)
            X[k] += acc1 * inv_m
            scale = acc2 * inv_m * γk
            if scale != zero(Tc)
                for q in 1:off_d
                    dX[q, k] += scale * dP[q, k]
                end
            end
            eachnonzero(Bv, uk) do j, _, dBj
                if Bl === nothing
                    dX[off_d + j, k] += dBj * inv_m
                else
                    eachnonzero(Bl, ℓk) do l, Cl, _
                        dX[off_d + j + (l - 1) * nv, k] += dBj * Cl * inv_m
                    end
                end
            end
        end
    end
    (; X, P, dX, dP)
end

function _kick_drift_sensitivities(par::KickDriftParametrisation, θ, x, p, w; m = 1)
    if par.variant === :weight_dependent
        return _kick_drift_sensitivities_loop(
            par, θ, x, p, w, m, Val(:weight_dependent))
    elseif par.variant === :control_A
        return _kick_drift_sensitivities_loop(par, θ, x, p, w, m, Val(:control_A))
    else
        return _kick_drift_sensitivities_loop(par, θ, x, p, w, m, Val(:control_B))
    end
end

"""
    NonSeparableParametrisation(w; L = 2π, V = 4, nξ = 16, nv = 17, nℓ = 6, stages = 2,
        weighted = true, iteration_limit = 50)

The map of `stages` non-separable implicit-midpoint stages for markers with the weights `w`, with
`φ_s(ξ, v, ℓ) = Σ λ^s_ijl B_i(ξ) B̂_j(v) C_l(ℓ) / m`, `ℓ = ln w`, so that `ψ_s = m w φ_s`; `nξ`
periodic cubic splines on `[0, L)`, `nv` on `[−V, V]` and `nℓ` on `[min ln w, max ln w]` (for
equal weights on `[ln w, ln w + 1]`). With
`weighted = false` (control C) every marker evaluates `φ_s` at the mean of `ln w`, which makes the
map one area-preserving map of `(x, v)`. A stage whose fixed-point iteration needs more than
`iteration_limit` iterations makes the map return `NaN` positions, so that a fit rejects such
parameters: the limit keeps the contraction rate of the iteration below about 0.55. The parameters
of stage `s` are `vec(λ^s)` with the linear index of `(i, j, l)`.
"""
struct NonSeparableParametrisation{T <: Real} <: AbstractRemapParametrisation
    Bξ::UniformBasis{T}
    Bv::UniformBasis{T}
    Bℓ::UniformBasis{T}
    stages::Int
    weighted::Bool
    iteration_limit::Int
end

function NonSeparableParametrisation(w::AbstractVector; L = 2π, V = 4.0, nξ = 16, nv = 17,
        nℓ = 6, stages = 2, weighted::Bool = true, iteration_limit = 50)
    Bℓ = _log_weight_basis(w, nℓ)
    NonSeparableParametrisation(UniformBasis(0.0, L / nξ, nξ, true),
        UniformBasis(-V, 2V / (nv - 1), nv, false), Bℓ, Int(stages), weighted,
        Int(iteration_limit))
end

function _stage_count(par::NonSeparableParametrisation)
    length(par.Bξ) * length(par.Bv) * length(par.Bℓ)
end
remap_parameter_count(par::NonSeparableParametrisation) = par.stages * _stage_count(par)

# (∂_v φ, ∂_ξ φ) for the coefficients λ of one stage, without heap allocations.
function _φslopes(par::NonSeparableParametrisation, λ, ξ, v, ℓ, m)
    Bξ, Bv, Bℓ = par.Bξ, par.Bv, par.Bℓ
    T = promote_type(eltype(λ), typeof(ξ), typeof(v), typeof(ℓ), typeof(m),
        typeof(Bξ.h), typeof(Bv.h), typeof(Bℓ.h))
    a = zero(T)
    b = zero(T)
    nξ, nv, nℓ = Bξ.n, Bv.n, Bℓ.n
    Base.require_one_based_indexing(λ)
    length(λ) >= nξ * nv * nℓ || throw(DimensionMismatch(
        "λ has length $(length(λ)), expected at least $(nξ * nv * nℓ)"))
    inv_hξ = inv(Bξ.h)
    inv_hv = inv(Bv.h)
    inv_m = inv(T(m))
    tξ = (ξ - Bξ.s0) * inv_hξ
    tv = (v - Bv.s0) * inv_hv
    tℓ = (ℓ - Bℓ.s0) / Bℓ.h
    i0 = floor(Int, ForwardDiff.value(tξ))
    j0 = floor(Int, ForwardDiff.value(tv))
    l0 = floor(Int, ForwardDiff.value(tℓ))
    @inbounds for l in (l0 - 1):(l0 + 2)
        if Bℓ.periodic
            ll = mod(l, nℓ) + 1
        else
            (0 <= l < nℓ) || continue
            ll = l + 1
        end
        Cl = bspline3(tℓ - l) * inv_m
        off_l = (ll - 1) * nv
        for j in (j0 - 1):(j0 + 2)
            if Bv.periodic
                jj = mod(j, nv) + 1
            else
                (0 <= j < nv) || continue
                jj = j + 1
            end
            τv = tv - j
            c_a = (dbspline3(τv) * inv_hv) * Cl
            c_b = bspline3(τv) * Cl
            off_jl = (off_l + (jj - 1)) * nξ
            for i in (i0 - 1):(i0 + 2)
                if Bξ.periodic
                    ii = mod(i, nξ) + 1
                else
                    (0 <= i < nξ) || continue
                    ii = i + 1
                end
                τξ = tξ - i
                λq = λ[off_jl + ii]
                a += λq * (bspline3(τξ) * c_a)
                b += λq * ((dbspline3(τξ) * inv_hξ) * c_b)
            end
        end
    end
    a, b
end

# Analytic 2×2 Jacobian of (∂_v φ, ∂_ξ φ) with respect to (ξ, v) at (ξ, v, ℓ), zero allocations.
function _φhessian(par::NonSeparableParametrisation, λ, ξ, v, ℓ, m)
    Bξ, Bv, Bℓ = par.Bξ, par.Bv, par.Bℓ
    T = promote_type(eltype(λ), typeof(ξ), typeof(v), typeof(ℓ), typeof(m),
        typeof(Bξ.h), typeof(Bv.h), typeof(Bℓ.h))
    H11 = zero(T)
    H12 = zero(T)
    H21 = zero(T)
    nξ, nv, nℓ = Bξ.n, Bv.n, Bℓ.n
    Base.require_one_based_indexing(λ)
    length(λ) >= nξ * nv * nℓ || throw(DimensionMismatch(
        "λ has length $(length(λ)), expected at least $(nξ * nv * nℓ)"))
    inv_hξ = inv(Bξ.h)
    inv_hξ2 = inv_hξ * inv_hξ
    inv_hv = inv(Bv.h)
    inv_hv2 = inv_hv * inv_hv
    inv_m = inv(T(m))
    tξ = (ξ - Bξ.s0) * inv_hξ
    tv = (v - Bv.s0) * inv_hv
    tℓ = (ℓ - Bℓ.s0) / Bℓ.h
    i0 = floor(Int, ForwardDiff.value(tξ))
    j0 = floor(Int, ForwardDiff.value(tv))
    l0 = floor(Int, ForwardDiff.value(tℓ))
    @inbounds for l in (l0 - 1):(l0 + 2)
        if Bℓ.periodic
            ll = mod(l, nℓ) + 1
        else
            (0 <= l < nℓ) || continue
            ll = l + 1
        end
        Cl = bspline3(tℓ - l) * inv_m
        off_l = (ll - 1) * nv
        for j in (j0 - 1):(j0 + 2)
            if Bv.periodic
                jj = mod(j, nv) + 1
            else
                (0 <= j < nv) || continue
                jj = j + 1
            end
            τv = tv - j
            Bj = bspline3(τv) * Cl
            dBj = (dbspline3(τv) * inv_hv) * Cl
            d2Bj = (d2bspline3(τv) * inv_hv2) * Cl
            off_jl = (off_l + (jj - 1)) * nξ
            for i in (i0 - 1):(i0 + 2)
                if Bξ.periodic
                    ii = mod(i, nξ) + 1
                else
                    (0 <= i < nξ) || continue
                    ii = i + 1
                end
                τξ = tξ - i
                λq = λ[off_jl + ii]
                H11 += λq * (dbspline3(τξ) * inv_hξ) * dBj
                H12 += λq * bspline3(τξ) * d2Bj
                H21 += λq * (d2bspline3(τξ) * inv_hξ2) * Bj
            end
        end
    end
    H11, H12, H21, H11
end

"""
    nonseparable_map(par::NonSeparableParametrisation, θ, x, p, w; m = 1,
        sensitivities = false, centroid_terms = true, maxit = par.iteration_limit,
        history = nothing) -> (; X, P, iterations, sens)

The image of the markers with lifted positions `x`, momenta `p` and weights `w` (vectors) under
the stages of `par`, each solved by [`nonseparable_stage`](@ref) with at most `maxit` iterations;
`iterations` is the largest number that a stage needed. Without convergence `X` and `P` are `NaN`.

With `sensitivities = true`, `sens = (; dξ, dv, dXc)` holds the derivatives of the shifted
positions `ξ_k`, of the velocities `v_k` and of the centroid `X_c` with respect to `θ` (`dξ`, `dv`
are `length(θ) × N`), from the linearised step equations: one `2 × 2` system per marker and one
`2 × 2` system for the shift `c` and the boost `b`. With `centroid_terms = false` the terms of `c`
and `b` are dropped, the case that must fail. A vector `history` receives `(X, P)` after each
stage.
"""
function nonseparable_map(par::NonSeparableParametrisation, θ, x, p, w; m = 1,
        sensitivities = false, centroid_terms = true, maxit = par.iteration_limit,
        history = nothing)
    Nm, nθ = length(x), length(θ)
    nθs = _stage_count(par)
    Base.require_one_based_indexing(θ, x, p, w)
    length(p) == Nm && length(w) == Nm || throw(DimensionMismatch(
        "x, p, w must have equal length, got ($Nm, $(length(p)), $(length(w)))"))
    nθ == par.stages * nθs || throw(DimensionMismatch(
        "θ has length $nθ, expected $(par.stages * nθs)"))
    α = w ./ sum(w)
    ℓfixed = sum(log, w) / Nm
    ℓof(ω) = par.weighted ? log(ω) : ℓfixed
    ℓ = ℓof.(w)
    X, P = reshape(x, 1, :), reshape(p, 1, :)
    dξ, dv, dXc = zeros(nθ, Nm), zeros(nθ, Nm), zeros(nθ)
    iterations = 0
    Bξ, Bv, Bℓ = par.Bξ, par.Bv, par.Bℓ
    nξ, nv, nℓ = Bξ.n, Bv.n, Bℓ.n
    inv_hξ, inv_hv, inv_hℓ = inv(Bξ.h), inv(Bv.h), inv(Bℓ.h)
    inv_m = inv(float(m))
    for s in 1:(par.stages)
        off_s = (s - 1) * nθs
        cols = (off_s + 1):(s * nθs)
        λ = view(θ, cols)
        gφ = (ξ, v, w) -> begin
            a, b = _φslopes(par, λ, ξ[1], v[1], ℓof(w), m)
            ([b], [a])
        end
        X1, P1, its, ok = nonseparable_stage(X, P, w, m, gφ; maxit)
        ok || return (;
            X = fill(NaN, Nm), P = fill(NaN, Nm), iterations = its, sens = nothing)
        iterations = max(iterations, its)
        if sensitivities
            ξ0, ξ1 = vec(X) .- dot(α, X), vec(X1) .- dot(α, X1)
            v0, v1 = vec(P) ./ (m .* w), vec(P1) ./ (m .* w)
            dξn, dvn = similar(dξ), similar(dv)
            rhsξ, rhsv = zeros(nθ), zeros(nθ)
            T11 = T12 = T21 = T22 = zero(eltype(dξ))
            AiS11 = Vector{Float64}(undef, Nm)
            AiS12 = Vector{Float64}(undef, Nm)
            AiS21 = Vector{Float64}(undef, Nm)
            AiS22 = Vector{Float64}(undef, Nm)
            @inbounds for k in 1:Nm
                ξb = 0.5 * (ξ0[k] + ξ1[k])
                vb = 0.5 * (v0[k] + v1[k])
                ℓk = ℓ[k]
                αk = α[k]
                H11, H12, H21, H22 = _φhessian(par, λ, ξb, vb, ℓk, m)
                # M = I - Sg * H / 2, P = I + Sg * H / 2, with Sg = diag(1, -1)
                M11 = 1.0 - 0.5 * H11
                M12 = -0.5 * H12
                M21 = 0.5 * H21
                M22 = 1.0 + 0.5 * H22
                invdet = inv(M11 * M22 - M12 * M21)
                Ai11 = M22 * invdet
                Ai12 = -M12 * invdet
                Ai21 = -M21 * invdet
                Ai22 = M11 * invdet
                P11 = 1.0 + 0.5 * H11
                P12 = 0.5 * H12
                P21 = -0.5 * H21
                P22 = 1.0 - 0.5 * H22
                C11 = Ai11 * P11 + Ai12 * P21
                C12 = Ai11 * P12 + Ai12 * P22
                C21 = Ai21 * P11 + Ai22 * P21
                C22 = Ai21 * P12 + Ai22 * P22
                s11, s12, s21, s22 = Ai11, -Ai12, Ai21, -Ai22
                AiS11[k] = s11
                AiS12[k] = s12
                AiS21[k] = s21
                AiS22[k] = s22
                for q in 1:nθ
                    aq = dξ[q, k]
                    bq = dv[q, k]
                    dξn[q, k] = C11 * aq + C12 * bq
                    dvn[q, k] = C21 * aq + C22 * bq
                end
                tξ = (ξb - Bξ.s0) * inv_hξ
                tv = (vb - Bv.s0) * inv_hv
                tℓ = (ℓk - Bℓ.s0) * inv_hℓ
                i0 = floor(Int, tξ)
                j0 = floor(Int, tv)
                l0 = floor(Int, tℓ)
                for l in (l0 - 1):(l0 + 2)
                    if Bℓ.periodic
                        ll = mod(l, nℓ) + 1
                    else
                        (0 <= l < nℓ) || continue
                        ll = l + 1
                    end
                    Cl = bspline3(tℓ - l) * inv_m
                    off_l = (ll - 1) * nv
                    for j in (j0 - 1):(j0 + 2)
                        if Bv.periodic
                            jj = mod(j, nv) + 1
                        else
                            (0 <= j < nv) || continue
                            jj = j + 1
                        end
                        τv = tv - j
                        c_a = (dbspline3(τv) * inv_hv) * Cl
                        c_b = bspline3(τv) * Cl
                        off_jl = off_s + (off_l + (jj - 1)) * nξ
                        for i in (i0 - 1):(i0 + 2)
                            if Bξ.periodic
                                ii = mod(i, nξ) + 1
                            else
                                (0 <= i < nξ) || continue
                                ii = i + 1
                            end
                            τξ = tξ - i
                            ∂a = bspline3(τξ) * c_a
                            ∂b = (dbspline3(τξ) * inv_hξ) * c_b
                            col = off_jl + ii
                            dξn[col, k] += s11 * ∂a + s12 * ∂b
                            dvn[col, k] += s21 * ∂a + s22 * ∂b
                            rhsξ[col] += αk * ∂a
                            rhsv[col] += αk * ∂b
                        end
                    end
                end
                hα = 0.5 * αk
                for q in 1:nθ
                    ma = dξ[q, k] + dξn[q, k]
                    mb = dv[q, k] + dvn[q, k]
                    rhsξ[q] += hα * (H11 * ma + H12 * mb)
                    rhsv[q] += hα * (H21 * ma + H22 * mb)
                end
                T11 += hα * (H11 * s11 + H12 * s21)
                T12 += hα * (H11 * s12 + H12 * s22)
                T21 += hα * (H21 * s11 + H22 * s21)
                T22 += hα * (H21 * s12 + H22 * s22)
            end
            if centroid_terms
                IT11 = 1.0 + T11
                IT12 = T12
                IT21 = T21
                IT22 = 1.0 + T22
                invdetT = inv(IT11 * IT22 - IT12 * IT21)
                dg1 = Vector{Float64}(undef, nθ)
                dg2 = Vector{Float64}(undef, nθ)
                @inbounds for q in 1:nθ
                    r1, r2 = rhsξ[q], rhsv[q]
                    g1 = (IT22 * r1 - IT12 * r2) * invdetT
                    g2 = (-IT21 * r1 + IT11 * r2) * invdetT
                    dg1[q] = g1
                    dg2[q] = g2
                    dXc[q] += g1
                end
                @inbounds for k in 1:Nm
                    s11, s12, s21, s22 = AiS11[k], AiS12[k], AiS21[k], AiS22[k]
                    for q in 1:nθ
                        g1, g2 = dg1[q], dg2[q]
                        dξn[q, k] -= s11 * g1 + s12 * g2
                        dvn[q, k] -= s21 * g1 + s22 * g2
                    end
                end
            end
            dξ, dv = dξn, dvn
        end
        X, P = X1, P1
        history === nothing || push!(history, (vec(copy(X)), vec(copy(P))))
    end
    (; X = vec(X), P = vec(P), iterations, sens = sensitivities ? (; dξ, dv, dXc) : nothing)
end

"""
    remap_stages(par::AbstractRemapParametrisation, θ, x, p, w; m = 1, history = nothing)
        -> (X, P)

The image `R_θ(x, p)`: [`kick_drift_map`](@ref) or the positions and momenta of
[`nonseparable_map`](@ref).
"""
function remap_stages(par::KickDriftParametrisation, θ, x, p, w; m = 1, history = nothing)
    kick_drift_map(par, θ, x, p, w; m, history)
end

function remap_stages(
        par::NonSeparableParametrisation, θ, x, p, w; m = 1, history = nothing)
    r = nonseparable_map(par, θ, x, p, w; m, history)
    r.X, r.P
end

"""
    nonseparable_sensitivity_error(par, θ, x, p, w; m = 1, centroid_terms = true, ndir = 3,
        maxit = 200, rng = Random.default_rng())

The largest relative deviation of the sensitivities of [`nonseparable_map`](@ref) from forward-mode
derivatives along `ndir` random directions of `θ`. The partials of the fixed-point iteration
converge more slowly than its values, so the check allows `maxit` iterations.
"""
function nonseparable_sensitivity_error(
        par::NonSeparableParametrisation, θ, x, p, w; m = 1,
        centroid_terms = true, ndir = 3, maxit = 200, rng::AbstractRNG = Random.default_rng())
    N = length(x)
    s = nonseparable_map(par, θ, x, p, w; m, sensitivities = true, centroid_terms, maxit).sens
    err = zero(float(eltype(x)))
    for _ in 1:ndir
        δ = randn(rng, length(θ))
        d = ForwardDiff.derivative(
            t -> begin
                r = nonseparable_map(par, θ .+ t .* δ, x, p, w; m, maxit)
                vcat(r.X, r.P)
            end, 0.0)
        dX, dV = d[1:N], d[(N + 1):end] ./ (m .* w)
        err = max(
            err, maximum(abs, dX .- permutedims(s.dξ .+ s.dXc) * δ) / maximum(abs, dX),
            maximum(abs, dV .- permutedims(s.dv) * δ) / maximum(abs, dV))
    end
    err
end
