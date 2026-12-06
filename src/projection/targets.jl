# The lumped projection onto hat functions and the density-interpolation flow to the target points,
# d = 1. Both work in the scaled variables s = x / L ∈ [0, 1) (periodic) and r = v / V ∈ [−1, 1].

"""
    HatProjection(nX = 32, nV = 33)

The tensor-product basis of `nX × nV` bilinear hat functions in the scaled variables
`s = x / L ∈ [0, 1)`, periodic, and `r = v / V ∈ [−1, 1]`, clamped, with the spacings `hs = 1/nX`
and `hr = 2/(nV − 1)`. The hats are nonnegative and form a partition of unity.
"""
struct HatProjection{T <: Real}
    nX::Int
    nV::Int
    hs::T
    hr::T
end

function HatProjection(nX::Integer = 32, nV::Integer = 33)
    HatProjection(Int(nX), Int(nV), 1 / nX,
        2 / (nV - 1))
end

# The bilinear hat weights of the point (s, r): four (node i, node j, weight) triples.
function _hat_weights(hp::HatProjection, s, r)
    t = mod(s, 1) / hp.hs
    i = floor(Int, t)
    a = t - i
    u = clamp((r + 1) / hp.hr, 0, hp.nV - 1 - 1e-12)
    j = floor(Int, u)
    b = u - j
    i1, i2 = mod(i, hp.nX) + 1, mod(i + 1, hp.nX) + 1
    ((i1, j + 1, (1 - a) * (1 - b)), (i2, j + 1, a * (1 - b)),
        (i1, j + 2, (1 - a) * b), (i2, j + 2, a * b))
end

# The integral of the hat of node j in r (times the cell width in s): half at the clamped ends.
_node_volume(hp::HatProjection, j) = hp.hs * hp.hr * ((j == 1 || j == hp.nV) ? 0.5 : 1.0)

"""
    lumped_projection(hp::HatProjection, s, r, q)

The nodal values `Σ_k q_k Λ_α(s_k, r_k) / ∫Λ_α` of the lumped projection of the weighted points
`(s_k, r_k)`, an `nX × nV` matrix. With `q = w` it is the projection `f_h` of the represented
density, with `q = 1` the projection `g_h` of the marker density, both in scaled variables.
"""
function lumped_projection(hp::HatProjection, s, r, q)
    g = zeros(promote_type(eltype(q), Float64), hp.nX, hp.nV)
    for k in eachindex(s), (i, j, λ) in _hat_weights(hp, s[k], r[k])

        g[i, j] += q[k] * λ
    end
    for j in 1:(hp.nV)
        g[:, j] ./= _node_volume(hp, j)
    end
    g
end

"""
    hat_interpolate(hp::HatProjection, g, s, r)

The value at `(s, r)` of the function with the nodal values `g` on the hats `hp`.
"""
function hat_interpolate(hp::HatProjection, g, s, r)
    sum(λ * g[i, j] for (i, j, λ) in _hat_weights(hp, s, r))
end

"""
    moser_laplacian(hp::HatProjection)

The five-point Laplacian on the nodes of `hp`, periodic in `s` and with the Neumann condition in `r`
through a ghost node, as a dense matrix on the nodal values (`s` fastest).
"""
function moser_laplacian(hp::HatProjection)
    nX, nV, hs, hr = hp.nX, hp.nV, hp.hs, hp.hr
    n = nX * nV
    idx(i, j) = (j - 1) * nX + i
    A = zeros(n, n)
    for j in 1:nV, i in 1:nX

        k = idx(i, j)
        A[k, idx(mod1(i - 1, nX), j)] += 1 / hs^2
        A[k, idx(mod1(i + 1, nX), j)] += 1 / hs^2
        A[k, k] -= 2 / hs^2 + 2 / hr^2
        jm = j == 1 ? 2 : j - 1
        jp = j == nV ? nV - 1 : j + 1
        A[k, idx(i, jm)] += 1 / hr^2
        A[k, idx(i, jp)] += 1 / hr^2
    end
    A
end

"""
    moser_targets(hp::HatProjection, s, r; steps = 40, history = nothing, target = nothing,
        clamp_box = false) -> (s*, r*)

The target points `χ_1(s_k, r_k)` of the density-interpolation flow, in scaled variables: the lumped
marker density `g_h` is interpolated linearly in `t` to the target marker density `ḡ`, the
potential solves `Δφ = g_h − ḡ` (periodic in `s`, Neumann in `r`, by the pseudo-inverse of
[`moser_laplacian`](@ref)), and the points follow `u_t = ∇φ / ((1 − t) g_h + t ḡ)` with `steps`
steps of the classical Runge–Kutta method. With `target = nothing`, `ḡ` is the mean `N/2`, the
equidistribution on the box; with `target` an `nX × nV` matrix of nodal values, `ḡ(s, r)` is its
hat interpolation, and `target` holds the total `N` (`Σ_α target_α ∫Λ_α = N`). With
`clamp_box = true`, every intermediate and final velocity coordinate `r` is clamped to `[−1, 1]`. A
vector `history` receives the points after each step.

An `ArgumentError` refuses a `target` with a negative or non-finite node, and a `target` of
another size throws a `DimensionMismatch`. A denominator `(1 − t) g_h + t ḡ` that is not positive
at a point where the flow evaluates its velocity throws a `DomainError` with that denominator.
"""
function moser_targets(hp::HatProjection, s, r; steps = 40, history = nothing,
        target = nothing, clamp_box::Bool = false)
    target === nothing || size(target) == (hp.nX, hp.nV) ||
        throw(DimensionMismatch(
            "the target must have the size $((hp.nX, hp.nV)) of the hats, got $(size(target))"))
    target === nothing || all(a -> isfinite(a) && a >= 0, target) ||
        throw(ArgumentError("the target must have finite non-negative nodes"))
    nX, nV, hs, hr = hp.nX, hp.nV, hp.hs, hp.hr
    g = lumped_projection(hp, s, r, ones(length(s)))
    # N over the scaled area 1 × 2, or the nodal values of the target marker density
    gbar = target === nothing ? length(s) / 2 : target
    gbar_at(s, r) = target === nothing ? gbar : hat_interpolate(hp, target, s, r)
    φ = reshape(pinv(moser_laplacian(hp)) * vec(g .- gbar), nX, nV)
    φs = (circshift(φ, (-1, 0)) - circshift(φ, (1, 0))) / (2hs)
    φr = zeros(nX, nV)
    φr[:, 2:(end - 1)] = (φ[:, 3:end] - φ[:, 1:(end - 2)]) / (2hr)
    function u(t, s, r)
        gt = (1 - t) * hat_interpolate(hp, g, s, r) + t * gbar_at(s, r)
        gt > 0 || throw(DomainError(gt,
            "the denominator of the density-interpolation flow, (1 − t) g_h + t ḡ, must be positive"))
        hat_interpolate(hp, φs, s, r) / gt, hat_interpolate(hp, φr, s, r) / gt
    end
    S, R = copy(s), copy(r)
    dt = 1 / steps
    history === nothing || push!(history, (copy(S), copy(R)))
    for n in 0:(steps - 1)
        t = n * dt
        for k in eachindex(S)
            rk = clamp_box ? clamp(R[k], -one(R[k]), one(R[k])) : R[k]
            a1 = u(t, S[k], rk)
            r2 = rk + dt / 2 * a1[2]
            clamp_box && (r2 = clamp(r2, -one(r2), one(r2)))
            a2 = u(t + dt / 2, S[k] + dt / 2 * a1[1], r2)
            r3 = rk + dt / 2 * a2[2]
            clamp_box && (r3 = clamp(r3, -one(r3), one(r3)))
            a3 = u(t + dt / 2, S[k] + dt / 2 * a2[1], r3)
            r4 = rk + dt * a3[2]
            clamp_box && (r4 = clamp(r4, -one(r4), one(r4)))
            a4 = u(t + dt, S[k] + dt * a3[1], r4)
            S[k] += dt / 6 * (a1[1] + 2a2[1] + 2a3[1] + a4[1])
            rn = rk + dt / 6 * (a1[2] + 2a2[2] + 2a3[2] + a4[2])
            R[k] = clamp_box ? clamp(rn, -one(rn), one(rn)) : rn
        end
        history === nothing || push!(history, (copy(S), copy(R)))
    end
    S, R
end

# The exponent `a` of the target marker density `g ∝ f_h^a`: finite and non-negative.
function _check_target_exponent(a)
    isfinite(a) && a >= 0 || throw(ArgumentError(
        "the target exponent must be finite and non-negative, got $a"))
    a
end

# The relative floor `δ` added to `f_h` in `projection_targets`: finite and non-negative.
function _check_moser_floor(δ)
    isfinite(δ) && δ >= 0 || throw(ArgumentError(
        "the moser floor must be finite and non-negative, got $δ"))
    δ
end

"""
    projection_targets(hp::HatProjection, x, v, w; L, V, steps = 40, density = nothing,
        target_exponent = 0, moser_floor = 0, clamp_box = false) -> (; x, v, w)

The target points and target weights of the markers `(x_k, v_k, w_k)` on `[0, L) × [−V, V]`: the
lifted target positions and the target velocities of [`moser_targets`](@ref), and the target
weights of [`projection_target_weights`](@ref), normalised so that the total weight is exact. With
`density = nothing`, `f` is the lumped projection `f_h` of the represented density; otherwise
`density(xs, vs)` returns the values of `f` at the vectors of target points.

The density-interpolation flow moves the markers to the target marker density `g*_h ∝ f_h^a`,
`a = target_exponent`, with `f_h = lumped_projection(hp, x ./ L, v ./ V, w)` the lumped
projection of the markers' own weights (also where `density` is given), scaled so that
`Σ_α g*_{h,α} ∫Λ_α = N`. `a = 0`, the default, is the equidistribution on the box, with target
weights `w*_k = c f(x*_k, v*_k)`. For `a > 0` the target vanishes at the zero nodes of `f_h`, so
it does not tend to the equidistribution on the box as `a → 0`, and the target weights divide by
the hat-interpolated target marker density, `w*_k = c f(x*_k, v*_k) / g*_h(x*_k / L, v*_k / V)`,
so that the target ensemble represents `f` under `g*_h`. With `moser_floor > 0`, a relative floor
`moser_floor * maximum(f_h)` is added to `f_h` when forming `g*_h` and (for `density = nothing`)
the target weights, keeping both the Moser denominator and target weights strictly positive even
when cells are empty. With `clamp_box = true`, [`moser_targets`](@ref) clamps every RK4 velocity
stage to `[−V, V]`.

An `ArgumentError` refuses a `target_exponent` or `moser_floor` that is negative or not finite,
and a marker with a non-finite position or velocity; a total `Σ_α f_{h,α}^a ∫Λ_α` that is not
finite and positive, a denominator of the flow that is not positive ([`moser_targets`](@ref)), or
a target marker density or weight total that is not finite and positive
([`projection_target_weights`](@ref)) throws a `DomainError`.
"""
function projection_targets(
        hp::HatProjection, x, v, w; L, V, steps = 40, density = nothing,
        target_exponent = 0, moser_floor = 0, clamp_box::Bool = false)
    _check_target_exponent(target_exponent)
    _check_moser_floor(moser_floor)
    all(isfinite, x) && all(isfinite, v) || throw(ArgumentError(
        "the markers must have finite positions and velocities"))
    s, r = x ./ L, v ./ V
    target = nothing
    if target_exponent != 0
        fh = lumped_projection(hp, s, r, w)
        if moser_floor > 0
            fh_max = maximum(fh)
            isfinite(fh_max) && fh_max > 0 && (fh = fh .+ (moser_floor * fh_max))
        end
        target = fh .^ target_exponent
        volume = [_node_volume(hp, j) for i in 1:(hp.nX), j in 1:(hp.nV)]
        total = sum(target .* volume)
        isfinite(total) && total > 0 || throw(DomainError(total,
            "the total of the target density f_h^a must be finite and positive"))
        target .*= length(x) / total
    end
    s_t, r_t = moser_targets(hp, s, r; steps, target, clamp_box)
    xt, vt = L .* s_t, V .* r_t
    (; x = xt, v = vt,
        w = projection_target_weights(hp, x, v, w, xt, vt; L, V, density, target,
            density_floor = moser_floor))
end

"""
    projection_target_weights(hp::HatProjection, x, v, w, xt, vt; L, V, density = nothing,
        target = nothing, density_floor = 0)

The target weights at the target points `(xt, vt)` of the markers `(x, v, w)`: `f` is the lumped
projection `f_h` of the markers (`density = nothing`, on the hats `hp`) or `density(xt, vt)`.
With `target = nothing` (the uniform target), the weights are `w*_k = c f(x*_k, v*_k)` with
`c = Σ_j w_j / Σ_j f(x*_j, v*_j)`. With `target` an `nX × nV` matrix of nodal values of the
target marker density `g*_h` on `hp`, the weights are
`w*_k = c f(x*_k, v*_k) / g*_h(x*_k / L, v*_k / V)` with
`c = Σ_j w_j / Σ_j (f(x*_j, v*_j) / g*_h(x*_j / L, v*_j / V))`, so that the total weight is exact.
When `density = nothing` and `density_floor > 0`, `density_floor * maximum(f_h)` is added to `f_h`
before interpolation.

A `target` of another size throws a `DimensionMismatch`, and one with a negative or non-finite node
throws an `ArgumentError`. A hat-interpolated target marker density at a target point, or total of
the unnormalised weights `f / g*_h`, that is not finite and positive throws a `DomainError`.
"""
function projection_target_weights(
        hp::HatProjection, x, v, w, xt, vt; L, V, density = nothing, target = nothing,
        density_floor = 0)
    _check_moser_floor(density_floor)
    if target !== nothing
        size(target) == (hp.nX, hp.nV) ||
            throw(DimensionMismatch(
                "the target must have the size $((hp.nX, hp.nV)) of the hats, got $(size(target))"))
        all(a -> isfinite(a) && a >= 0, target) ||
            throw(ArgumentError("the target must have finite non-negative nodes"))
    end
    if density === nothing
        fh = lumped_projection(hp, x ./ L, v ./ V, w)
        if density_floor > 0
            fh_max = maximum(fh)
            isfinite(fh_max) && fh_max > 0 && (fh = fh .+ (density_floor * fh_max))
        end
        fval = [hat_interpolate(hp, fh, xt[k] / L, vt[k] / V) / (L * V)
                for k in eachindex(xt)]
    else
        fval = density(xt, vt)
    end
    target === nothing && return (sum(w) / sum(fval)) .* fval
    gval = [hat_interpolate(hp, target, xt[k] / L, vt[k] / V) for k in eachindex(xt)]
    bad = findfirst(g -> !(isfinite(g) && g > 0), gval)
    bad === nothing || throw(DomainError(gval[bad],
        "the target marker density at the target points must be finite and positive"))
    raw_w = fval ./ gval
    total = sum(raw_w)
    isfinite(total) && total > 0 || throw(DomainError(total,
        "the total of the target weights must be finite and positive"))
    (sum(w) / total) .* raw_w
end
