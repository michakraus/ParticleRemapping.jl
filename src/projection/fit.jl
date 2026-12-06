# The fit of the parameters of the remap map to the target points: GeometricSolvers' Gauss–Newton
# with a dogleg step, on the regularised least-squares objective.

# The Jacobian of the residual (and optionally the kinetic-energy penalty row): exact stage
# sensitivities for both kick–drift and non-separable stages.
function _residual_jacobian(
        par::KickDriftParametrisation, residual, θ, x, p, w, wt, m, ℓx, ℓv)
    s = _kick_drift_sensitivities(par, θ, x, p, w; m)
    vcat(permutedims(s.dX) ./ ℓx, permutedims(s.dP) ./ (m .* wt .* ℓv))
end

function _residual_jacobian(
        par::NonSeparableParametrisation, residual, θ, x, p, w, wt, m, ℓx,
        ℓv)
    s = nonseparable_map(par, θ, x, p, w; m, sensitivities = true).sens
    vcat(permutedims(s.dξ .+ s.dXc) ./ ℓx, permutedims(s.dv) .* (w ./ (wt .* ℓv)))
end

function _residual_jacobian_with_energy(
        par::KickDriftParametrisation, θ, x, p, w, wt, m, ℓx, ℓv, sK, K0)
    s = _kick_drift_sensitivities(par, θ, x, p, w; m)
    J = vcat(permutedims(s.dX) ./ ℓx, permutedims(s.dP) ./ (m .* wt .* ℓv))
    # ∂/∂θ [sK * (Σ P_k^2 / (2 m wt_k) - K0) / K0] = (sK / (m K0)) * (P ./ wt)ᵀ * dPᵀ
    rowK = reshape((sK / (m * K0)) .* (s.dP * (s.P ./ wt)), 1, :)
    vcat(J, rowK)
end

function _residual_jacobian_with_energy(
        par::NonSeparableParametrisation, θ, x, p, w, wt, m, ℓx, ℓv, sK, K0)
    r = nonseparable_map(par, θ, x, p, w; m, sensitivities = true)
    s = r.sens
    J = vcat(permutedims(s.dξ .+ s.dXc) ./ ℓx, permutedims(s.dv) .* (w ./ (wt .* ℓv)))
    # P_k = m w_k v_k, so ∂P_k/∂θ = m w_k dv_k; ∂K/∂θ = Σ (P_k / wt_k) * w_k * dv_k
    rowK = reshape((sK / K0) .* (s.dv * (r.P .* w ./ wt)), 1, :)
    vcat(J, rowK)
end

# The solver of the fit; any other symbol is refused before any evaluation.
function _check_solver(solver::Symbol)
    solver === :gauss_newton ||
        throw(ArgumentError("unknown solver :$solver; use :gauss_newton"))
    solver
end

"""
    fit_remap_parameters(par, x, p, w, xt, vt, wt; m = 1, ℓx, ℓv, β = 1e-3, maxit = 40,
        trace = false, solver = :gauss_newton, θ0 = nothing, energy_weight = 0)
        -> (; θ, F0, F, iterations, status)

The parameters `θ` of the map `par` that minimise

    J(θ) = ½ Σ_k (|x^S_k − x*_k|² / ℓx² + |p^S_k/(m w*_k) − v*_k|² / ℓv²)
         + (energy_weight / 2) ((K(θ) − K₀) / K₀)² + (β/2) |θ|²,

with `(x^S, p^S) = R_θ(x, p)` ([`remap_stages`](@ref)), `K(θ) = Σ_k (p^S_k)² / (2 m w*_k)`,
`K₀ = Σ_k p_k² / (2 m w_k)`, and the targets `(xt, vt, wt)`, from the start `θ0` (`θ = 0` for
`nothing`; a finite vector of [`remap_parameter_count`](@ref) entries, converted to `Float64`),
with at most `maxit ≥ 0` iterations, an integer. When `energy_weight = 0` (the default), the
kinetic-energy residual row is omitted.

The solver, `solver = :gauss_newton`, is GeometricSolvers' `GaussNewton(; globalization =
DogLeg())` on the least-squares problem of the residual `[r; √β θ]` with the Jacobian
`[∂r/∂θ; √β I]`, with `max_iterations = maxit` and GeometricSolvers' default tolerances; `status`
is its `SolverStatus`, whose `code` says why the solve ended (`SUCCESS` on a convergence test,
with `stationary` set for the stationarity test; `MAXITERS` after the budget). A trial `θ` with a
non-finite residual is left to the step rule of the solver. With `trace = true` it prints the
return code, the iterations and `F/F0` after the solve.

Returns the parameters, the objective `F0` at `θ = 0` (whatever the start) and `F` at the returned
`θ`, the number of iterations and the status. A `solver` other than `:gauss_newton`, a negative
`maxit`, a `maxit` above `typemax(Int32)` or a `β` or `energy_weight` that is negative, infinite or
`NaN` throws an `ArgumentError`, a non-integer `maxit` a `TypeError`, a `θ0` of the wrong length a
`DimensionMismatch`, and a non-finite `θ0` an `ArgumentError`.
"""
function fit_remap_parameters(
        par::AbstractRemapParametrisation, x, p, w, xt, vt, wt; m = 1,
        ℓx, ℓv, β = 1e-3, maxit::Integer = 40, trace = false,
        solver::Symbol = :gauss_newton,
        θ0::Union{Nothing, AbstractVector{<:Real}} = nothing,
        energy_weight::Real = 0)
    _check_solver(solver)
    maxit >= 0 || throw(ArgumentError("maxit must be non-negative, got $maxit"))
    maxit > typemax(Int32) &&
        throw(ArgumentError(
            "maxit must be at most $(typemax(Int32)), got $maxit"))
    isfinite(β) && β >= 0 ||
        throw(ArgumentError("β must be finite and non-negative, got $β"))
    isfinite(energy_weight) && energy_weight >= 0 ||
        throw(ArgumentError(
            "energy_weight must be finite and non-negative, got $energy_weight"))
    n = remap_parameter_count(par)
    if θ0 !== nothing
        length(θ0) == n || throw(DimensionMismatch(
            "θ0 has length $(length(θ0)), the parametrisation has $n parameters"))
        all(isfinite, θ0) || throw(ArgumentError("θ0 must be finite"))
    end
    use_K = energy_weight > 0
    K0 = max(mapreduce((pk, wk) -> abs2(pk) / (2 * m * wk), +, p, w),
        float(eltype(p))(1e-16))
    sK = sqrt(float(energy_weight))
    function residual(θ)
        X, P = remap_stages(par, θ, x, p, w; m)
        r0 = vcat((X .- xt) ./ ℓx, (P ./ (m .* wt) .- vt) ./ ℓv)
        use_K || return r0
        Kθ = mapreduce((Pk, wk) -> abs2(Pk) / (2 * m * wk), +, P, wt)
        vcat(r0, sK * (Kθ - K0) / K0)
    end
    θ = zeros(n)
    obj(θ, r) = 0.5 * dot(r, r) + 0.5β * dot(θ, θ)
    r = residual(θ)
    F0 = obj(θ, r)
    if θ0 !== nothing
        θ = collect(Float64, θ0)
    end
    # GaussNewton with DogLeg on the augmented residual [r; √β θ], with `nr` rows of `r`
    nr, sβ = length(r), sqrt(β)
    function F!(y, θ, _)
        y[1:nr] .= residual(θ)
        y[(nr + 1):end] .= sβ .* θ
        y
    end
    function J!(Jy, θ, _)
        fill!(Jy, 0)
        if use_K
            Jy[1:nr, :] .= _residual_jacobian_with_energy(
                par, θ, x, p, w, wt, m, ℓx, ℓv, sK, K0)
        else
            Jy[1:nr, :] .= _residual_jacobian(par, residual, θ, x, p, w, wt, m, ℓx, ℓv)
        end
        for i in 1:n
            Jy[nr + i, i] = sβ
        end
        Jy
    end
    prob = LeastSquaresProblem(F!, J!; output_length = nr + n)
    θ, status = solve(prob, θ, GaussNewton(; globalization = DogLeg()); max_iterations = maxit)
    F = obj(θ, residual(θ))
    trace && @printf("    %s after %d iterations: F/F0 = %.4f\n", status.code,
        status.iterations, F / F0)
    (; θ, F0, F, iterations = Int(status.iterations), status)
end
