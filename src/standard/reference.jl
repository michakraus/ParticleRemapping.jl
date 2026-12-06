# The reference of the standard test set: a resample of the markers onto a lattice of the box,
# weighted by a density. It keeps the total weight only; it is not symplectic.

using .Projection: hat_interpolate, lumped_projection

"""
    GridResample(; L, V, projection = HatProjection(16, 17), density = nothing)

The reference remap of the standard test set on the box `[−L/2, L/2) × [−V, V]`.
`remap(method, mk)` places the `n × n` cell centres `(−L/2 + (i − 0.5) dx, −V + (j − 0.5) dv)`,
`dx = L/n`, `dv = 2V/n`, `i` outer and `j` inner, for `N = n²` markers, and gives each the
weight `c f(x_i, v_j) dx dv`, with `c = Σ w / Σ f dx dv` so that the total weight is kept, and
the mass of `mk`. With `density = nothing`, `f` is the lumped projection of `mk` on the hats
`projection` of the box (a marker with `|v| > V` lands on the edge nodes, by the clamp of the
hats); otherwise `f = density(x, v)`. A lattice point where `f` vanishes keeps its marker with
the weight zero.

The `info` holds the `variant` (`:lumped` or `:exact`), `raw_total = Σ f dx dv`, the
`scale = c` and the number `zero_weights` of zero weights. An `ArgumentError` refuses `d × N`
markers and an `N` that is no square `n²` with `n ≥ 1`; a `DomainError` refuses a density that
is not positive at any lattice point.
"""
struct GridResample{T <: Real, D} <: AbstractRemap
    L::T
    V::T
    projection::HatProjection{T}
    density::D
end

function GridResample(;
        L::Real, V::Real, projection::HatProjection = HatProjection(16, 17),
        density = nothing)
    GridResample(float(L), float(V), projection, density)
end

"""
    REFERENCE_METHODS

The keys of the two variants of the reference [`GridResample`](@ref) for
[`case_method`](@ref): `:grid_lumped` (the lumped projection of the markers) and `:grid_exact`
(the exact density of the case).
"""
const REFERENCE_METHODS = (:grid_lumped, :grid_exact)

function remap(method::GridResample, mk::Markers)
    mk.x isa AbstractVector || throw(ArgumentError("GridResample acts on 1D-1V markers"))
    N = length(mk)
    n = _lattice_side(N)
    n === nothing && throw(ArgumentError(
        "GridResample places an n × n lattice, so N must be a square n^2 >= 1, got N = $N"))
    L, V, hp = method.L, method.V, method.projection
    dx, dv = L / n, 2V / n
    x, v = _cell_centres(L, V, n)
    f = if method.density === nothing
        g = lumped_projection(hp, mk.x ./ L, mk.v ./ V, mk.w)
        [hat_interpolate(hp, g, x[k] / L, v[k] / V) / (L * V) for k in eachindex(x)]
    else
        method.density.(x, v)
    end
    raw = f .* (dx * dv)
    raw_total = sum(raw)
    raw_total > 0 || throw(DomainError(raw_total,
        "GridResample needs a density that is positive at some lattice point"))
    scale = sum(mk.w) / raw_total
    w = raw .* scale
    RemapResult(Markers(x, v, w; m = mk.m),
        (; variant = method.density === nothing ? :lumped : :exact, raw_total, scale,
            zero_weights = count(iszero, w)))
end

# 1D Lagrange Q_p (p = 1, 2) evaluation on [0, L) (periodic) or [-V, V] (clamped/non-periodic).
function _lagrange1d_eval(
        u::T, h::T, n_el::Int, order::Int, periodic::Bool) where {T <: Real}
    ndof = periodic ? order * n_el : order * n_el + 1
    pos = u / h
    el = clamp(floor(Int, pos) + 1, 1, n_el)
    ξ = clamp(pos - T(el - 1), zero(T), one(T))
    if order == 1
        i1 = (el - 1) + 1
        i2 = periodic ? (el == n_el ? 1 : el + 1) : el + 1
        return (i1, i2), (one(T) - ξ, ξ), ndof
    else
        i1 = 2 * (el - 1) + 1
        i2 = 2 * (el - 1) + 2
        i3 = periodic ? (el == n_el ? 1 : 2 * el + 1) : 2 * el + 1
        two = T(2)
        four = T(4)
        φ1 = (one(T) - ξ) * (one(T) - two * ξ)
        φ2 = four * ξ * (one(T) - ξ)
        φ3 = ξ * (two * ξ - one(T))
        return (i1, i2, i3), (φ1, φ2, φ3), ndof
    end
end

function _lagrange1d_matrix(coords::AbstractVector{T}, lo::T, span::T, n_el::Int,
        order::Int, periodic::Bool) where {T <: Real}
    ndof = periodic ? order * n_el : order * n_el + 1
    npts = length(coords)
    h = span / T(n_el)
    A = zeros(T, ndof, npts)
    @inbounds for j in 1:npts
        u = periodic ? mod(coords[j] - lo, span) : clamp(coords[j] - lo, zero(T), span)
        inds, vals, _ = _lagrange1d_eval(u, h, n_el, order, periodic)
        for k in eachindex(inds)
            A[inds[k], j] += vals[k]
        end
    end
    A
end

"""
    ConservativeFEProjection(; L, V, nx = 16, nv = 16, order = 2)

Non-symplectic conservative finite-element particle projection baseline on `[−L/2, L/2) × [−V, V]`
following Pusztay, Knepley & Adams (2022) and Adams, Finn, Knepley & Pusztay (2026).

`remap(method, mk)` forms the weak-equality projection `b = M_p w` of the incoming markers onto
a tensor-product continuous Lagrange `Q_order` finite-element space (`nx` periodic elements in
`x`, `nv` elements in `v` over `[−V_eff, V_eff]` with `V_eff = max(V, maximum(abs, mk.v))`),
then assigns new weights `w̄` on the uniform `n × n` cell-centre lattice (`N = n²`) via the
minimum-norm Moore–Penrose pseudoinverse `w̄ = M̄_p⁺ b` (computed by Kronecker-factored thin QR
without forming the normal equations).

With `order = 2` (biquadratic `Q₂`), the functions `1`, `v`, `v²`, and all periodic `Q₂` spatial
basis functions lie in the finite-element space, so total weight, total momentum, total kinetic
energy, and spatial `Q₂` moments are conserved to round-off. Because the `L²`/minimum-norm
projection is unconstrained, small negative weights may occur near steep phase-space gradients;
because target positions are fixed on the lattice, the map is non-symplectic (`Φ*ω ≡ 0`).

The `info` holds `(; nx, nv, order, V_eff, min_weight, negative_weights, projection_residual)`.
An `ArgumentError` refuses non-positive or non-finite `L` or `V`, `nx < 1`, `nv < 1`,
`order ∉ (1, 2)`, `d × N` markers, non-finite coordinates or weights, a non-square `N`, or a
lattice side `n` smaller than `order * nx + 1` or `order * nv + 1`.
"""
struct ConservativeFEProjection{T <: Real} <: AbstractRemap
    L::T
    V::T
    nx::Int
    nv::Int
    order::Int

    function ConservativeFEProjection(L::T, V::T, nx::Int, nv::Int,
            order::Int) where {T <: Real}
        isfinite(L) && L > zero(T) || throw(ArgumentError(
            "ConservativeFEProjection needs finite L > 0, got L = $L"))
        isfinite(V) && V > zero(T) || throw(ArgumentError(
            "ConservativeFEProjection needs finite V > 0, got V = $V"))
        nx >= 1 || throw(ArgumentError(
            "ConservativeFEProjection needs nx >= 1, got nx = $nx"))
        nv >= 1 || throw(ArgumentError(
            "ConservativeFEProjection needs nv >= 1, got nv = $nv"))
        order in (1, 2) || throw(ArgumentError(
            "ConservativeFEProjection needs order 1 or 2, got order = $order"))
        new{T}(L, V, nx, nv, order)
    end
end

function ConservativeFEProjection(; L::Real, V::Real, nx::Integer = 16, nv::Integer = 16,
        order::Integer = 2)
    Lf, Vf = promote(float(L), float(V))
    ConservativeFEProjection(Lf, Vf, Int(nx), Int(nv), Int(order))
end

function remap(method::ConservativeFEProjection, mk::Markers)
    mk.x isa AbstractVector ||
        throw(ArgumentError("ConservativeFEProjection acts on 1D-1V markers"))
    Base.require_one_based_indexing(mk.x, mk.v, mk.w)
    N = length(mk)
    n = _lattice_side(N)
    n === nothing && throw(ArgumentError(
        "ConservativeFEProjection places an n × n lattice, so N must be a square n^2 >= 1, " *
        "got N = $N"))
    all(isfinite, mk.x) && all(isfinite, mk.v) && all(isfinite, mk.w) ||
        throw(ArgumentError(
            "ConservativeFEProjection needs finite marker positions, velocities and weights"))

    order = method.order
    ndof_x = order * method.nx
    ndof_v = order * method.nv + 1
    (n > ndof_x && n >= ndof_v) || throw(ArgumentError(
        "ConservativeFEProjection needs lattice side n >= max(order*nx + 1, order*nv + 1) = " *
        "$(max(ndof_x + 1, ndof_v)), got n = $n (N = $N)"))

    T = float(promote_type(typeof(method.L), typeof(method.V), eltype(mk.x), eltype(mk.v),
        eltype(mk.w), typeof(mk.m)))
    L = T(method.L)
    hL = L / T(2)
    V_eff = max(T(method.V), maximum(abs, mk.v))
    span_v = T(2) * V_eff
    hx = L / T(method.nx)
    hv = span_v / T(method.nv)

    # Step 1: Assemble weak-equality RHS B = M_p w (ndof_x × ndof_v).
    B = zeros(T, ndof_x, ndof_v)
    @inbounds for a in 1:N
        ux = mod(T(mk.x[a]) + hL, L)
        uv = clamp(T(mk.v[a]) + V_eff, zero(T), span_v)
        wa = T(mk.w[a])
        ixs, φs, _ = _lagrange1d_eval(ux, hx, method.nx, order, true)
        ivs, ψs, _ = _lagrange1d_eval(uv, hv, method.nv, order, false)
        for r in eachindex(ixs)
            wφ = wa * φs[r]
            ixr = ixs[r]
            for s in eachindex(ivs)
                B[ixr, ivs[s]] += wφ * ψs[s]
            end
        end
    end

    # Step 2: Target n × n cell centres and Kronecker-factored Moore–Penrose solve
    # A_x W A_vᵀ = B via thin QR of A_xᵀ and A_vᵀ.
    dx = L / T(n)
    dv = span_v / T(n)
    x_grid = [-hL + (T(i) - T(0.5)) * dx for i in 1:n]
    v_grid = [-V_eff + (T(j) - T(0.5)) * dv for j in 1:n]
    A_x = _lagrange1d_matrix(x_grid, -hL, L, method.nx, order, true)
    A_v = _lagrange1d_matrix(v_grid, -V_eff, span_v, method.nv, order, false)

    Fx = LinearAlgebra.qr(Matrix(transpose(A_x)))
    Fv = LinearAlgebra.qr(Matrix(transpose(A_v)))
    Qx = Matrix(Fx.Q)
    Qv = Matrix(Fv.Q)
    Rx = LinearAlgebra.UpperTriangular(Fx.R)
    Rv = LinearAlgebra.UpperTriangular(Fv.R)
    C = (transpose(Rx) \ B) / Rv
    W = Qx * C * transpose(Qv)

    # Flatten in i-outer, j-inner order matching `_cell_centres`.
    x_out = Vector{T}(undef, N)
    v_out = Vector{T}(undef, N)
    w_out = Vector{T}(undef, N)
    idx = 0
    @inbounds for i in 1:n
        xi = x_grid[i]
        for j in 1:n
            idx += 1
            x_out[idx] = xi
            v_out[idx] = v_grid[j]
            w_out[idx] = W[i, j]
        end
    end

    res = norm(A_x * W * transpose(A_v) - B) / max(norm(B), eps(T))
    RemapResult(Markers(x_out, v_out, w_out; m = T(mk.m)),
        (; nx = method.nx, nv = method.nv, order, V_eff,
            min_weight = minimum(w_out), negative_weights = count(<(zero(T)), w_out),
            projection_residual = res))
end

# Monaghan (1985) / Cottet–Koumoutsakos (2000) 4th-order extrapolated cubic B-spline kernel M₄'.
function _m4prime(u::T) where {T <: Real}
    a = abs(u)
    if a < one(T)
        return one(T) - T(2.5) * a * a + T(1.5) * a * a * a
    elseif a < T(2)
        t = T(2) - a
        return T(0.5) * t * t * (one(T) - a)
    else
        return zero(T)
    end
end

"""
    M4PrimeGridResample(; L, V)

Fourth-order moment-preserving `M₄'` grid-remeshing reference baseline on `[−L/2, L/2) × [−V, V]`
following Monaghan (1985) and Cottet & Koumoutsakos (2000).

`remap(method, mk)` deposits the incoming markers directly onto the uniform `n × n` cell-centre
lattice (`N = n²`) using the tensor-product `M₄'` kernel (periodic in `x`, clamped at velocity
boundaries so total weight is conserved identically). For markers whose 4-point velocity stencil
lies strictly inside `[−V, V]`, total weight, momentum, and kinetic energy are conserved to
round-off; by Godunov's barrier, small negative weights may occur near steep phase-space gradients.
Because target positions are fixed on the lattice, the map is non-symplectic (`Φ*ω ≡ 0`).

The `info` holds `(; min_weight, negative_weights)`. An `ArgumentError` refuses non-positive or
non-finite `L` or `V`, `d × N` markers, non-finite coordinates or weights, or a non-square `N`.
"""
struct M4PrimeGridResample{T <: Real} <: AbstractRemap
    L::T
    V::T

    function M4PrimeGridResample(L::T, V::T) where {T <: Real}
        isfinite(L) && L > zero(T) ||
            throw(ArgumentError("M4PrimeGridResample needs finite L > 0, got L = $L"))
        isfinite(V) && V > zero(T) ||
            throw(ArgumentError("M4PrimeGridResample needs finite V > 0, got V = $V"))
        new{T}(L, V)
    end
end

function M4PrimeGridResample(; L::Real, V::Real)
    Lf, Vf = promote(float(L), float(V))
    M4PrimeGridResample(Lf, Vf)
end

function remap(method::M4PrimeGridResample, mk::Markers)
    mk.x isa AbstractVector ||
        throw(ArgumentError("M4PrimeGridResample acts on 1D-1V markers"))
    Base.require_one_based_indexing(mk.x, mk.v, mk.w)
    N = length(mk)
    n = _lattice_side(N)
    n === nothing && throw(ArgumentError(
        "M4PrimeGridResample places an n × n lattice, so N must be a square n^2 >= 1, " *
        "got N = $N"))
    all(isfinite, mk.x) && all(isfinite, mk.v) && all(isfinite, mk.w) ||
        throw(ArgumentError(
            "M4PrimeGridResample needs finite marker positions, velocities and weights"))

    T = float(promote_type(typeof(method.L), typeof(method.V), eltype(mk.x), eltype(mk.v),
        eltype(mk.w), typeof(mk.m)))
    L = T(method.L)
    V = T(method.V)
    hL = L / T(2)
    dx = L / T(n)
    dv = T(2) * V / T(n)
    inv_dx = inv(dx)
    inv_dv = inv(dv)

    W = zeros(T, n, n)
    @inbounds for a in 1:N
        xa = mod(T(mk.x[a]) + hL, L)
        va = clamp(T(mk.v[a]), -V, V)
        wa = T(mk.w[a])
        sx = xa * inv_dx + T(0.5)
        sv = (va + V) * inv_dv + T(0.5)
        ix0 = floor(Int, sx)
        iv0 = floor(Int, sv)
        for di in -1:2
            ix = ix0 + di
            wx = _m4prime(sx - T(ix))
            iszero(wx) && continue
            ixp = mod1(ix, n)
            w_ax = wa * wx
            for dj in -1:2
                iv = iv0 + dj
                wv = _m4prime(sv - T(iv))
                iszero(wv) && continue
                ivc = clamp(iv, 1, n)
                W[ixp, ivc] += w_ax * wv
            end
        end
    end

    x_out = Vector{T}(undef, N)
    v_out = Vector{T}(undef, N)
    w_out = Vector{T}(undef, N)
    idx = 0
    @inbounds for i in 1:n
        xi = -hL + (T(i) - T(0.5)) * dx
        for j in 1:n
            idx += 1
            x_out[idx] = xi
            v_out[idx] = -V + (T(j) - T(0.5)) * dv
            w_out[idx] = W[i, j]
        end
    end
    RemapResult(Markers(x_out, v_out, w_out; m = T(mk.m)),
        (; min_weight = minimum(w_out), negative_weights = count(<(zero(T)), w_out)))
end

export GridResample, ConservativeFEProjection, M4PrimeGridResample, REFERENCE_METHODS
