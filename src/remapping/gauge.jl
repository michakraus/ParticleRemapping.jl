# Construction 1: velocity rezoning by the gauge step (1D-1V).
#
# Each marker keeps x_a and p_a = m w_a v_a; its velocity is stretched, V_a = e^{μ_a} v_a, and its
# weight shrinks, W_a = w_a e^{-μ_a}. The log-stretches μ minimise a weighted distance to targets
# μ* subject to grid-moment constraints c_i^(k)(μ) = 0, k ∈ K, solved by Newton's method on the
# KKT system with a homotopy in the targets.

"""
    velocity_groups(grid::PeriodicGrid, x, v)

The groups of markers of the gauge rezoning: one vector of marker indices for each pair of a
cell `[x_c, x_{c+1})` and a sign of the velocity, as `(c, s) => indices` pairs sorted by `(c, s)`.
"""
function velocity_groups(grid::PeriodicGrid, x::AbstractVector, v::AbstractVector)
    groups = Dict{Tuple{Int, Int}, Vector{Int}}()
    for a in eachindex(x, v)
        push!(get!(groups, (cellof(grid, x[a]), Int(sign(v[a]))), Int[]), a)
    end
    sort!(collect(groups); by = first)
end

"""
    gauge_targets(grid::PeriodicGrid, x, v; gap_threshold = 0)

The target log-stretches `μ*` of the gauge rezoning. In each group of
[`velocity_groups`](@ref) with `n ≥ 3` markers the speeds are sorted. When `gap_threshold == 0`
(the default), the speeds are mapped onto the `n` equispaced speeds between the smallest and the
largest speed of the group, keeping their order, with `μ*_a = ln(|V*_a| / |v_a|)`. When
`gap_threshold > 0`, only interior markers bordering a velocity gap larger than
`gap_threshold * (|v_max| − |v_min|) / (n − 1)` receive a non-zero target, nudging each such
marker towards the midpoint of its two neighbours; endpoints and well-spaced markers keep
`μ*_a = 0`. Markers in smaller groups get `μ*_a = 0`.
"""
function gauge_targets(grid::PeriodicGrid, x::AbstractVector, v::AbstractVector;
        gap_threshold::Real = 0)
    (isfinite(gap_threshold) && gap_threshold >= 0) || throw(ArgumentError(
        "gap_threshold must be finite and non-negative, got $gap_threshold"))
    T = float(eltype(v))
    μstar = zeros(T, length(v))
    gt = T(gap_threshold)
    selective = gt > zero(T)
    for (_, idx) in velocity_groups(grid, x, v)
        n = length(idx)
        n < 3 && continue
        o = idx[sortperm(abs.(v[idx]))]
        lo, hi = abs(T(v[o[1]])), abs(T(v[o[end]]))
        hi > lo || continue
        if selective
            thresh = gt * (hi - lo) / T(n - 1)
            @inbounds for r in 2:(n - 1)
                a = o[r]
                sr = abs(T(v[a]))
                sm = abs(T(v[o[r - 1]]))
                sp = abs(T(v[o[r + 1]]))
                if max(sr - sm, sp - sr) > thresh && sr > zero(T)
                    μstar[a] = log((T(0.5) * (sm + sp)) / sr)
                end
            end
        else
            for (r, a) in enumerate(o)
                μstar[a] = log((lo + T(r - 1) * (hi - lo) / T(n - 1)) / abs(T(v[a])))
            end
        end
    end
    μstar
end

"""
    speed_gap_ratio(u)

The ratio of the largest to the mean gap between the sorted values `|u|`: `1` for equispaced
speeds.
"""
function speed_gap_ratio(u::AbstractVector)
    d = diff(sort(abs.(u)))
    maximum(d) / (sum(d) / length(d))
end

"""
    mean_gap_ratio(grid::PeriodicGrid, x, v)

The measure of evenness of the gauge rezoning: the mean of [`speed_gap_ratio`](@ref) over the
groups of [`velocity_groups`](@ref) with at least three markers.
"""
function mean_gap_ratio(grid::PeriodicGrid, x::AbstractVector, v::AbstractVector)
    rs = [speed_gap_ratio(v[idx])
          for (_, idx) in velocity_groups(grid, x, v) if length(idx) ≥ 3]
    sum(rs) / length(rs)
end

"""
    GaugeRezoningProblem(grid, markers; K = (0, 2), s = 1, targets = gauge_targets(…),
                         shape_order = 1)

The data of the constrained problem of the gauge rezoning of 1D-1V `markers` on a
[`PeriodicGrid`](@ref): the nodes and shape-function values of each marker (`2` linear hat nodes
for `shape_order = 1`, `4` periodic cubic B-spline nodes for `shape_order = 3`), the constrained
moments `K`, the squared scale `s²`, the targets `μ*` and the scales `M_i^(k)[w, |v|]` of the
constraints. Constraint `(k, i)` is row `(q − 1) N_g + i` for the `q`-th entry `k` of `K`.
"""
struct GaugeRezoningProblem{T <: Real, G <: PeriodicGrid, KT <: Tuple}
    grid::G
    x::Vector{T}
    v::Vector{T}
    w::Vector{T}
    m::T
    nodes::Matrix{Int}
    S::Matrix{T}
    K::KT
    s2::T
    μstar::Vector{T}
    scale::Vector{T}
end

function _gauge_shapes(
        grid::PeriodicGrid, x::AbstractVector, shape_order::Int, ::Type{T}) where {T}
    N = length(x)
    if shape_order == 1
        nodes = Matrix{Int}(undef, N, 2)
        S = Matrix{T}(undef, N, 2)
        @inbounds for a in 1:N
            i, j, Si, Sj = shape(grid, x[a])
            nodes[a, 1], nodes[a, 2], S[a, 1], S[a, 2] = i, j, T(Si), T(Sj)
        end
        return nodes, S, 2
    end
    L = T(grid.L)
    hL = L / T(2)
    b = UniformBasis(zero(T), L / grid.Ng, grid.Ng, true)
    nodes3 = Matrix{Int}(undef, N, 4)
    S3 = zeros(T, N, 4)
    cnt = Ref(0)
    @inbounds for a in 1:N
        xa = mod(T(x[a]) + hL, L)
        cnt[] = 0
        eachnonzero(b, xa) do i, Bi, _
            c = cnt[] + 1
            cnt[] = c
            if c <= 4
                nodes3[a, c] = i
                S3[a, c] = T(Bi)
            end
        end
        for j in (cnt[] + 1):4
            nodes3[a, j] = 1
            S3[a, j] = zero(T)
        end
    end
    return nodes3, S3, 4
end

function GaugeRezoningProblem(
        grid::PeriodicGrid, mk::Markers; K::Tuple = (0, 2), s::Real = 1,
        targets::AbstractVector = gauge_targets(grid, mk.x, mk.v),
        shape_order::Integer = 1)
    mk.x isa AbstractVector ||
        throw(ArgumentError("the gauge rezoning acts on 1D-1V markers"))
    1 in K &&
        throw(ArgumentError("the first moment is kept by every gauge step; drop k = 1 from K"))
    shape_order in (1, 3) ||
        throw(ArgumentError("shape_order must be 1 or 3, got $shape_order"))
    N = length(mk)
    T = float(eltype(mk.v))
    nodes, S, nsh = _gauge_shapes(grid, mk.x, Int(shape_order), T)
    Ng = grid.Ng
    scale = zeros(T, Ng * length(K))
    @inbounds for (q, k) in enumerate(K)
        off = (q - 1) * Ng
        for a in 1:N
            base = T(mk.w[a]) * (k == 0 ? one(T) : abs(T(mk.v[a]))^k)
            for j in 1:nsh
                scale[off + nodes[a, j]] += base * S[a, j]
            end
        end
    end
    GaugeRezoningProblem(
        grid, collect(T, mk.x), collect(T, mk.v), collect(T, mk.w), T(mk.m), nodes, S, K,
        T(s)^2, collect(T, targets), scale)
end

_nconstraints(prob::GaugeRezoningProblem) = prob.grid.Ng * length(prob.K)

# Refuse the first constraint whose scale is not positive and finite: its scaled residual
# |c_i| / scale_i would be 0/0, negative, NaN or, for an infinite scale, zero, and the test
# `residual < tol` would misread it.
function _check_scales(scale::AbstractVector, Ng::Int, K)
    z = findfirst(s -> !(isfinite(s) && s > 0), scale)
    z === nothing && return nothing
    q, i = fldmod1(z, Ng)
    s = scale[z]
    what = iszero(s) ? "zero" : isfinite(s) ? "negative ($s)" : "not finite ($s)"
    throw(ArgumentError("the scale of the constraint (k = $(K[q]), node $i) of the " *
                        "gauge rezoning is $what"))
end

_check_scales(prob::GaugeRezoningProblem) = _check_scales(prob.scale, prob.grid.Ng, prob.K)

# the multiplier α^(k) interpolated to marker a, A_a^(k) = Σ_i α_i^(k) S_i(x_a)
function _interpolate(prob::GaugeRezoningProblem, α, q, a)
    off = (q - 1) * prob.grid.Ng
    acc = zero(promote_type(eltype(α), eltype(prob.S)))
    @inbounds for j in axes(prob.nodes, 2)
        acc += α[off + prob.nodes[a, j]] * prob.S[a, j]
    end
    acc
end

"""
    gauge_constraints(prob::GaugeRezoningProblem, μ) -> (c, G)

The constraints `c_i^(k)(μ) = Σ_a w_a S_i(x_a) v_a^k (e^{(k−1)μ_a} − 1)` for `k ∈ K` and their
sparse Jacobian `G_{(k,i),a} = (k − 1) w_a S_i(x_a) v_a^k e^{(k−1)μ_a}`, which has at most
`n_sh |K|` non-zero entries per column (`n_sh = 2` for linear hats, `4` for cubic B-splines).
"""
function gauge_constraints(prob::GaugeRezoningProblem{T}, μ::AbstractVector) where {T}
    Ng = prob.grid.Ng
    nsh = size(prob.nodes, 2)
    Tc = promote_type(T, eltype(μ))
    c = zeros(Tc, _nconstraints(prob))
    rows, cols, vals = Int[], Int[], Tc[]
    for (q, k) in enumerate(prob.K), a in eachindex(μ), j in 1:nsh
        saj = prob.S[a, j]
        iszero(saj) && continue
        row = (q - 1) * Ng + prob.nodes[a, j]
        base = prob.w[a] * saj * (k == 0 ? one(T) : prob.v[a]^k)
        c[row] += base * (exp((k - 1) * μ[a]) - 1)
        push!(rows, row)
        push!(cols, a)
        push!(vals, base * (k - 1) * exp((k - 1) * μ[a]))
    end
    c, dropzeros!(sparse(rows, cols, vals, length(c), length(μ)))
end

"""
    gauge_objective(prob::GaugeRezoningProblem, μ, τ = 1)

The objective `J(μ) = Σ_a w_a (μ_a − τ μ*_a)² / (2 s²)` with the targets scaled by the homotopy
parameter `τ`.
"""
function gauge_objective(prob::GaugeRezoningProblem, μ::AbstractVector, τ::Real = 1)
    sum(prob.w .* (μ .- τ .* prob.μstar) .^ 2) / (2prob.s2)
end

"""
    gauge_objective_gradient(prob::GaugeRezoningProblem, μ, τ = 1)

The gradient `∇J(μ)_a = w_a (μ_a − τ μ*_a) / s²` of [`gauge_objective`](@ref).
"""
function gauge_objective_gradient(prob::GaugeRezoningProblem, μ::AbstractVector, τ::Real = 1)
    prob.w .* (μ .- τ .* prob.μstar) ./ prob.s2
end

"""
    gauge_stationarity(prob::GaugeRezoningProblem, μ, α, τ = 1)

The gradient of the Lagrangian `J(μ) + Σ α_i^(k) c_i^(k)(μ)` with respect to `μ`, which
decouples marker by marker:
`w_a [(μ_a − τ μ*_a)/s² + Σ_k (k − 1) A_a^(k) v_a^k e^{(k−1)μ_a}]` with the interpolated
multipliers `A_a^(k) = Σ_i α_i^(k) S_i(x_a)`.
"""
function gauge_stationarity(
        prob::GaugeRezoningProblem, μ::AbstractVector, α::AbstractVector,
        τ::Real = 1)
    g = gauge_objective_gradient(prob, μ, τ)
    for (q, k) in enumerate(prob.K), a in eachindex(μ)

        A = _interpolate(prob, α, q, a)
        g[a] += (k - 1) * prob.w[a] * A * prob.v[a]^k * exp((k - 1) * μ[a])
    end
    g
end

"""
    gauge_hessian(prob::GaugeRezoningProblem, μ, α)

The diagonal of the Hessian of the Lagrangian with respect to `μ`,
`H_a = w_a [1/s² + Σ_k (k − 1)² A_a^(k) v_a^k e^{(k−1)μ_a}]`; the off-diagonal entries vanish.
"""
function gauge_hessian(prob::GaugeRezoningProblem, μ::AbstractVector, α::AbstractVector)
    H = prob.w ./ prob.s2
    for (q, k) in enumerate(prob.K), a in eachindex(μ)

        A = _interpolate(prob, α, q, a)
        H[a] += A * prob.w[a] * prob.v[a]^k * (k - 1)^2 * exp((k - 1) * μ[a])
    end
    H
end

"""
    gauge_kkt_matrix(H, G)

The sparse KKT matrix `[diag(H) Gᵀ; G 0]` of the Newton step of the gauge rezoning.
"""
function gauge_kkt_matrix(H::AbstractVector, G::AbstractMatrix)
    nc = size(G, 1)
    T = promote_type(eltype(H), eltype(G))
    Gs = sparse(G)
    vcat(hcat(spdiagm(0 => H), sparse(Gs')), hcat(Gs, spzeros(T, nc, nc)))
end

"""
    gauge_schur_matrix(H, G)

The Schur complement `G diag(H)⁻¹ Gᵀ` of the KKT matrix, of size `|K| N_g`: symmetric, periodic
block-tridiagonal with blocks of size `|K|`, and positive definite when every `H_a > 0` and `G`
has full row rank.
"""
gauge_schur_matrix(H::AbstractVector, G::AbstractMatrix) = G * Diagonal(1 ./ H) * G'

# Minimum-norm pseudoinverse of an equilibrated Schur matrix, falling back to QR-iteration SVD
# if LAPACK divide-and-conquer SVD (`gesdd`) throws `LAPACKException`.
function _equilibrated_pinv(Seq::AbstractMatrix{T}; rtol::Real = 1e-10) where {T}
    try
        return pinv(Seq; rtol)
    catch e
        e isa LAPACKException || rethrow()
        F = svd(Seq; alg = LinearAlgebra.QRIteration())
        smax = maximum(F.S; init = zero(real(T)))
        thresh = rtol * smax
        invS = [si > thresh ? inv(si) : zero(real(T)) for si in F.S]
        return F.Vt' * Diagonal(invS) * F.U'
    end
end

"""
    gauge_newton_step(H, G, ∇J, c; solver = :schur) -> (Δμ, α⁺)

The Newton step of the gauge rezoning, the solution of the KKT system
`[diag(H) Gᵀ; G 0] [Δμ; α⁺] = −[∇J; c]`. With `solver = :schur` the multipliers solve the
Schur-complement system `S α⁺ = c − G diag(H)⁻¹ ∇J`, `S = G diag(H)⁻¹ Gᵀ`, on its Jacobi
equilibration: with `D = diag(G |H|⁻¹ Gᵀ)^½`, which is `diag(S)^½` when every `H_a > 0` (a
zero diagonal entry of `D` set to 1),
`α⁺ = D⁻¹ pinv(D⁻¹ S D⁻¹; rtol = 1e-10) D⁻¹ (c − G diag(H)⁻¹ ∇J)`, the minimum-norm solution of
the equilibrated system, in which every singular value of `D⁻¹ S D⁻¹` at or below `10⁻¹⁰` of the
largest counts as zero. So a rank-deficient `G` gives a step too, and a change of the units of a
constraint, a row of `G` and `c` times a factor, changes `Δμ` by round-off only. The stretches
follow marker by marker, `Δμ = −diag(H)⁻¹ (∇J + Gᵀ α⁺)`. A Schur matrix with a non-finite entry
throws an `ArgumentError`. With `solver = :kkt` the full sparse KKT system is solved.
"""
function gauge_newton_step(H::AbstractVector, G::AbstractMatrix, gJ::AbstractVector,
        c::AbstractVector; solver::Symbol = :schur)
    if solver === :schur
        S = Matrix(gauge_schur_matrix(H, G))
        all(isfinite, S) || throw(ArgumentError(
            "the Schur matrix of the gauge rezoning has a non-finite entry"))
        # the truncation is relative on the equilibrated matrix, so it does not depend on the
        # units of a constraint. The scale d_i is the norm of row i of G |H|^{-1/2}, the square
        # root of the diagonal of the semidefinite G |H|⁻¹ Gᵀ, which does not cancel where some
        # H_a < 0; it is read as column i of the transpose, which a sparse G stores by columns.
        # `norm` does not overflow, so d is finite where S is, every entry of S ./ d ./ d' is at
        # most 1 in absolute value, and a zero row keeps its scale 1
        W = Diagonal(1 ./ sqrt.(abs.(H))) * permutedims(G)
        d = [norm(view(W, :, i)) for i in axes(W, 2)]
        d[iszero.(d)] .= one(eltype(d))
        αn = (_equilibrated_pinv(S ./ d ./ d'; rtol = 1e-10) *
              ((c .- G * (gJ ./ H)) ./ d)) ./
             d
        Δμ = -(gJ .+ G' * αn) ./ H
        return Δμ, αn
    elseif solver === :kkt
        N = length(H)
        sol = gauge_kkt_matrix(H, G) \ vcat(-gJ, -c)
        return sol[1:N], sol[(N + 1):end]
    end
    throw(ArgumentError("solver must be :schur or :kkt, got :$solver"))
end

"""
    gauge_newton(prob, τ, μ, α; tol = 1e-13, steptol = 1e-10, maxit = 30, solver = :schur,
                 compare_solvers = false)

Newton's method on the optimality conditions of the gauge rezoning at the homotopy parameter
`τ` (step 2 of the algorithm *gauge rezoning*), from the stretches `μ` and multipliers `α`. Each
iteration evaluates `c`, `G`, `∇J` and `H`; rejects if some `H_a/w_a ≤ 0`; solves for the Newton
step ([`gauge_newton_step`](@ref)); stops when the scaled constraint residual is below `tol` and
`max |Δμ_a| < steptol`; and otherwise takes the first step length `t ∈ {1, 1/2, …}` that does
not increase the `ℓ¹` merit function ([`gauge_merit`](@ref)). The Schur-complement step is the
minimum-norm solve of [`gauge_newton_step`](@ref). Before the first iteration a constraint whose
scale `M_i^(k)[w, |v|]` is not positive and finite throws an `ArgumentError` that names the first
such constraint `(k, i)` and says whether its scale is zero, negative or not finite: the scale is
zero at a node that no marker with a non-zero `w_a |v_a|^k` reaches, negative where negative
weights dominate at a node, and NaN or infinite where the markers are not finite. Its scaled
residual would be `0/0`, negative, NaN or, for an infinite scale, zero, and the convergence test
would misread it.

Returns `(; converged, μ, α, iterations)`, where `iterations` holds one `(; it, residual, step,
min_curvature, t, solver_difference)` per iteration (`step = NaN` on a rejection, `t = 0` on
convergence). With `compare_solvers = true` each step is solved both ways and
`solver_difference` is the largest difference between the Schur-complement and the full KKT
solution.
"""
function gauge_newton(prob::GaugeRezoningProblem{T}, τ::Real, μ0::AbstractVector,
        α0::AbstractVector; tol::Real = 1e-13, steptol::Real = 1e-10, maxit::Integer = 30,
        solver::Symbol = :schur, compare_solvers::Bool = false) where {T}
    _check_scales(prob)
    μ, α = collect(T, μ0), collect(T, α0)
    ν = zero(T)
    iterations = _NewtonRecord[]
    record!(it, res, step, minHw, t, δ) = push!(iterations,
        (; it, residual = res, step, min_curvature = minHw, t, solver_difference = δ))
    for it in 0:(maxit - 1)
        c, G = gauge_constraints(prob, μ)
        gJ = gauge_objective_gradient(prob, μ, τ)
        H = gauge_hessian(prob, μ, α)
        res = maximum(abs.(c) ./ prob.scale)
        minHw = minimum(H ./ prob.w)
        # A non-positive H_a gives a direction of negative curvature in the kernel of G (one
        # marker against the many others of its nodes): the stationary point is not a minimum.
        if !(minHw > 0)
            record!(it, res, NaN, minHw, NaN, NaN)
            return (; converged = false, μ, α, iterations)
        end
        Δμ, αn = gauge_newton_step(H, G, gJ, c; solver)
        δsolve = NaN
        if compare_solvers
            Δμ2, αn2 = gauge_newton_step(
                H, G, gJ, c; solver = solver === :schur ? :kkt : :schur)
            δsolve = max(maximum(abs.(Δμ .- Δμ2)), maximum(abs.(αn .- αn2)))
        end
        step = maximum(abs.(Δμ))
        if res < tol && step < steptol
            record!(it, res, step, minHw, 0.0, δsolve)
            return (; converged = true, μ, α, iterations)
        end
        ν = max(ν, 2maximum(abs.(αn .* prob.scale)))
        m0 = gauge_merit(prob, μ, τ, ν)
        t = one(T)
        while gauge_merit(prob, μ .+ t .* Δμ, τ, ν) > m0 && t > 1e-10
            t /= 2
        end
        if t ≤ 1e-10
            res < 1e-10 || return (; converged = false, μ, α, iterations)
            t = one(T)
        end
        record!(it, res, step, minHw, t, δsolve)
        μ .+= t .* Δμ
        α = αn
    end
    (; converged = false, μ, α, iterations)
end

const _NewtonRecord = NamedTuple{
    (:it, :residual, :step, :min_curvature, :t,
        :solver_difference),
    Tuple{Int, Float64, Float64, Float64, Float64, Float64}}

"""
    gauge_merit(prob::GaugeRezoningProblem, μ, τ, ν)

The `ℓ¹` merit function `Ψ_ν(μ) = J(μ) + ν Σ_{i,k} |c_i^(k)(μ)| / M_i^(k)[w, |v|]` of the line
search, with each constraint scaled by the corresponding moment of `|v|`.
"""
function gauge_merit(prob::GaugeRezoningProblem, μ::AbstractVector, τ::Real, ν::Real)
    gauge_objective(prob, μ, τ) + ν * sum(abs.(gauge_constraints(prob, μ)[1]) ./ prob.scale)
end

"""
    gauge_homotopy(prob; dτ0 = 0.05, dτmin = 1e-3, newton...) -> (; μ, α, τ, history)

The homotopy of the algorithm *gauge rezoning*: from `μ = 0`, `α = 0`, `τ = 0`, try
`τ' = min(1, τ + Δτ)` with [`gauge_newton`](@ref) (keywords `newton...`) started at the last
accepted point. On success accept `τ'` and set `Δτ ← min(2Δτ, Δτ₀)`; on failure halve `Δτ`.
Stop at `τ = 1` or when `Δτ < Δτ_min`, a fold of the solution branch.

`history` lists every attempt as `(; τ, accepted, μ, α, iterations)`, starting with the point
`τ = 0`; `iterations` is the record of [`gauge_newton`](@ref).
"""
function gauge_homotopy(
        prob::GaugeRezoningProblem{T}; dτ0::Real = 0.05, dτmin::Real = 1e-3,
        newton...) where {T}
    N, nc = length(prob.w), _nconstraints(prob)
    μ, α = zeros(T, N), zeros(T, nc)
    τ, dτ = zero(T), T(dτ0)
    history = [(;
        τ, accepted = true, μ = copy(μ), α = copy(α), iterations = _NewtonRecord[])]
    while τ < 1 && dτ ≥ dτmin
        τn = min(one(T), τ + dτ)
        r = gauge_newton(prob, τn, μ, α; newton...)
        push!(history, (; τ = τn, accepted = r.converged, μ = r.μ, α = r.α,
            iterations = r.iterations))
        if r.converged
            τ, μ, α = τn, r.μ, r.α
            dτ = min(2dτ, T(dτ0))
        else
            dτ /= 2
        end
    end
    (; μ, α, τ, history)
end

"""
    GaugeRezoning(grid; K = (0, 2), s = 1, dτ0 = 0.05, dτmin = 1e-3, tol = 1e-13,
                  steptol = 1e-10, maxit = 30, solver = :schur, V_box = nothing,
                  barrier = 1e-5, μ_up_cap = 1.0, μ_dn_cap = 3.0, shape_order = 1,
                  vel_weight = 0, target_relax = 1, gap_threshold = 0)

The velocity rezoning by the gauge step on the [`PeriodicGrid`](@ref) `grid`: every marker keeps
its position and its momentum, its velocity is stretched by `λ_a = e^{μ_a}` and its weight divided
by `λ_a`. The stretches move the speeds of each group of cell and sign towards target speeds
([`gauge_targets`](@ref) with `gap_threshold`, default `0` for global equispacing and `> 0` for
selective local midpoint targets at gaps exceeding `gap_threshold` times the group mean gap),
scaled by `target_relax` (default `1`), subject to the conservation of
the grid moments `k ∈ K` (`0`: charge, `2`: kinetic energy, `3`: heat flux). With
`shape_order = 1` (the default) moments are deposited on the linear hats of `grid`; with
`shape_order = 3` moments are deposited on periodic cubic B-splines on `[0, L)` shifted by `L/2`
(matching cubic B-spline Vlasov–Poisson field solvers). With `vel_weight > 0`, the quadratic
objective weight of marker `a` becomes `w_a (1 + vel_weight * v_a²)`, preventing the constraints
from dumping large stretches onto small-weight high-`|v|` tail markers. Newton's method
([`gauge_newton`](@ref), with tolerance `tol` on the scaled constraints, `steptol` on the step,
at most `maxit` iterations, and the Schur-complement or full KKT `solver`) follows the minimiser
by a homotopy in the targets ([`gauge_homotopy`](@ref)) with the initial step `dτ0` and the
smallest step `dτmin`; the scale `s` only scales the multipliers. When `V_box` is a finite
positive velocity bound, a diagonal log-barrier with weight `barrier` and stretch limits
`(-μ_dn_cap, min(μ_up_cap, ln(V_box / |v_a|)))` keeps velocities bounded while preserving the
diagonal Hessian and exact closed-loop symplecticity.
"""
struct GaugeRezoning{G <: PeriodicGrid, KT <: Tuple, T <: Real} <: AbstractRemap
    grid::G
    K::KT
    s::T
    dτ0::T
    dτmin::T
    tol::T
    steptol::T
    maxit::Int
    solver::Symbol
    V_box::T
    barrier::T
    μ_up_cap::T
    μ_dn_cap::T
    shape_order::Int
    vel_weight::T
    target_relax::T
    gap_threshold::T

    function GaugeRezoning(grid::G, K::KT, s::T, dτ0::T, dτmin::T, tol::T, steptol::T,
            maxit::Int, solver::Symbol, V_box::T, barrier::T, μ_up_cap::T,
            μ_dn_cap::T, shape_order::Int, vel_weight::T,
            target_relax::T, gap_threshold::T) where {
            G <: PeriodicGrid, KT <: Tuple, T <: Real}
        solver in (:schur, :kkt) ||
            throw(ArgumentError("solver must be :schur or :kkt, got :$solver"))
        (V_box > zero(T) && !isnan(V_box)) ||
            throw(ArgumentError("V_box must be positive (or nothing/Inf), got $V_box"))
        (isfinite(barrier) && barrier >= zero(T)) ||
            throw(ArgumentError("barrier must be finite and non-negative, got $barrier"))
        (isfinite(μ_up_cap) && μ_up_cap > zero(T)) ||
            throw(ArgumentError("μ_up_cap must be finite and positive, got $μ_up_cap"))
        (isfinite(μ_dn_cap) && μ_dn_cap > zero(T)) ||
            throw(ArgumentError("μ_dn_cap must be finite and positive, got $μ_dn_cap"))
        shape_order in (1, 3) ||
            throw(ArgumentError("shape_order must be 1 or 3, got $shape_order"))
        (isfinite(vel_weight) && vel_weight >= zero(T)) ||
            throw(ArgumentError(
                "vel_weight must be finite and non-negative, got $vel_weight"))
        (isfinite(target_relax) && target_relax >= zero(T)) ||
            throw(ArgumentError(
                "target_relax must be finite and non-negative, got $target_relax"))
        (isfinite(gap_threshold) && gap_threshold >= zero(T)) ||
            throw(ArgumentError(
                "gap_threshold must be finite and non-negative, got $gap_threshold"))
        new{G, KT, T}(grid, K, s, dτ0, dτmin, tol, steptol, maxit, solver, V_box, barrier,
            μ_up_cap, μ_dn_cap, shape_order, vel_weight, target_relax, gap_threshold)
    end
end

function GaugeRezoning(
        grid::PeriodicGrid; K::Tuple = (0, 2), s::Real = 1, dτ0::Real = 0.05,
        dτmin::Real = 1e-3, tol::Real = 1e-13, steptol::Real = 1e-10, maxit::Integer = 30,
        solver::Symbol = :schur, V_box::Union{Nothing, Real} = nothing,
        barrier::Real = 1e-5, μ_up_cap::Real = 1.0, μ_dn_cap::Real = 3.0,
        shape_order::Integer = 1, vel_weight::Real = 0, target_relax::Real = 1,
        gap_threshold::Real = 0)
    V_val = V_box === nothing ? Inf : V_box
    T = float(promote_type(
        typeof(s), typeof(dτ0), typeof(dτmin), typeof(tol), typeof(steptol),
        typeof(V_val), typeof(barrier), typeof(μ_up_cap), typeof(μ_dn_cap),
        typeof(vel_weight), typeof(target_relax), typeof(gap_threshold)))
    GaugeRezoning(grid, K, T(s), T(dτ0), T(dτmin), T(tol), T(steptol), Int(maxit), solver,
        T(V_val), T(barrier), T(μ_up_cap), T(μ_dn_cap), Int(shape_order), T(vel_weight),
        T(target_relax), T(gap_threshold))
end

# Diagonal log-barrier objective, gradient, and Lagrangian Hessian for boxed gauge rezoning.
function _boxed_gauge_eval(prob::GaugeRezoningProblem{T}, μ::AbstractVector{T},
        α::AbstractVector{T}, τ::T, μ_min::Vector{T}, μ_max::Vector{T},
        barrier::T) where {T}
    N = length(prob.w)
    J = zero(T)
    g = Vector{T}(undef, N)
    H = Vector{T}(undef, N)
    inv_s2 = inv(prob.s2)
    @inbounds for a in 1:N
        wa = prob.w[a]
        μa = μ[a]
        du = μ_max[a] - μa
        dl = μa - μ_min[a]
        if !(du > zero(T) && dl > zero(T))
            return T(Inf), g, H
        end
        diff = μa - τ * prob.μstar[a]
        J += T(0.5) * wa * diff * diff * inv_s2 - barrier * wa * (log(du) + log(dl))
        ga = wa * (diff * inv_s2 + barrier * (inv(du) - inv(dl)))
        Ha = wa * (inv_s2 + barrier * (inv(du * du) + inv(dl * dl)))
        va = prob.v[a]
        for (q, k) in enumerate(prob.K)
            A = _interpolate(prob, α, q, a)
            Ha += A * wa * va^k * (k - 1)^2 * exp((k - 1) * μa)
        end
        g[a] = ga
        H[a] = Ha
    end
    J, g, H
end

function _boxed_gauge_newton(prob::GaugeRezoningProblem{T}, τ::T, μ0::AbstractVector{T},
        α0::AbstractVector{T}, μ_min::Vector{T}, μ_max::Vector{T}, barrier::T;
        tol::Real = 1e-13, steptol::Real = 1e-10, maxit::Integer = 30,
        solver::Symbol = :schur, compare_solvers::Bool = false) where {T}
    _check_scales(prob)
    N = length(prob.w)
    μ, α = collect(T, μ0), collect(T, α0)
    μtry = similar(μ)
    ν = zero(T)
    iterations = _NewtonRecord[]
    record!(it, res, step, minHw, t, δ) = push!(iterations,
        (; it, residual = Float64(res), step = Float64(step),
            min_curvature = Float64(minHw), t = Float64(t), solver_difference = Float64(δ)))
    for it in 0:(maxit - 1)
        c, G = gauge_constraints(prob, μ)
        J0, gJ, H = _boxed_gauge_eval(prob, μ, α, τ, μ_min, μ_max, barrier)
        res = mapreduce((ci, si) -> abs(ci) / si, max, c, prob.scale; init = zero(T))
        minHw = isfinite(J0) ? mapreduce(/, min, H, prob.w) : T(-Inf)
        if !(minHw > zero(T))
            record!(it, res, NaN, minHw, NaN, NaN)
            return (; converged = false, μ, α, iterations)
        end
        Δμ, αn = gauge_newton_step(H, G, gJ, c; solver)
        δsolve = NaN
        if compare_solvers
            Δμ2, αn2 = gauge_newton_step(
                H, G, gJ, c; solver = solver === :schur ? :kkt : :schur)
            δsolve = max(
                mapreduce((a, b) -> abs(a - b), max, Δμ, Δμ2; init = zero(T)),
                mapreduce((a, b) -> abs(a - b), max, αn, αn2; init = zero(T)))
        end
        step = maximum(abs, Δμ)
        if res < tol && step < steptol
            record!(it, res, step, minHw, 0.0, δsolve)
            return (; converged = true, μ, α, iterations)
        end
        ν = max(ν, T(2) * mapreduce((a, s) -> abs(a * s), max, αn, prob.scale;
            init = zero(T)))
        tmax = one(T)
        @inbounds for a in 1:N
            dμa = Δμ[a]
            if dμa > zero(T)
                tmax = min(tmax, T(0.95) * (μ_max[a] - μ[a]) / dμa)
            elseif dμa < zero(T)
                tmax = min(tmax, T(0.95) * (μ[a] - μ_min[a]) / (-dμa))
            end
        end
        t = tmax
        m0 = J0 + ν * mapreduce((ci, si) -> abs(ci) / si, +, c, prob.scale; init = zero(T))
        while t > T(1e-10)
            @. μtry = μ + t * Δμ
            Jt = _boxed_gauge_eval(prob, μtry, α, τ, μ_min, μ_max, barrier)[1]
            if isfinite(Jt)
                ct = gauge_constraints(prob, μtry)[1]
                if Jt +
                   ν * mapreduce((ci, si) -> abs(ci) / si, +, ct, prob.scale;
                    init = zero(T)) <= m0
                    break
                end
            end
            t /= T(2)
        end
        if t <= T(1e-10)
            res < T(1e-10) || return (; converged = false, μ, α, iterations)
            t = tmax
        end
        record!(it, res, step, minHw, t, δsolve)
        @. μ += t * Δμ
        α = αn
    end
    (; converged = false, μ, α, iterations)
end

function _boxed_gauge_homotopy(prob::GaugeRezoningProblem{T}, μ_min::Vector{T},
        μ_max::Vector{T}, barrier::T; dτ0::Real = 0.05, dτmin::Real = 1e-3,
        newton...) where {T}
    N, nc = length(prob.w), _nconstraints(prob)
    μ, α = zeros(T, N), zeros(T, nc)
    τ, dτ = zero(T), T(dτ0)
    history = [(;
        τ, accepted = true, μ = copy(μ), α = copy(α), iterations = _NewtonRecord[])]
    while τ < one(T) && dτ >= T(dτmin)
        τn = min(one(T), τ + dτ)
        r = _boxed_gauge_newton(prob, τn, μ, α, μ_min, μ_max, barrier; newton...)
        push!(history, (; τ = τn, accepted = r.converged, μ = r.μ, α = r.α,
            iterations = r.iterations))
        if r.converged
            τ, μ, α = τn, r.μ, r.α
            dτ = min(T(2) * dτ, T(dτ0))
        else
            dτ /= T(2)
        end
    end
    (; μ, α, τ, history)
end

# Direct Schur-complement Newton and homotopy solver with pre-allocated O(N) work buffers,
# supporting linear hats and cubic B-splines, velocity-weighted objective `w_a (1 + vel_weight v_a²)`,
# optional log-barrier box limits, and equilibrated Cholesky with pseudoinverse fallback.
function _direct_gauge_eval_c!(c::Vector{T}, K_vec::Vector{Int}, Ng::Int,
        nodes::Matrix{Int}, Smat::Matrix{T}, w::Vector{T}, v::Vector{T},
        μ::Vector{T}) where {T}
    fill!(c, zero(T))
    N = length(w)
    nsh = size(nodes, 2)
    @inbounds for (q, k) in enumerate(K_vec)
        off = (q - 1) * Ng
        km1 = k - 1
        for a in 1:N
            em1 = exp(km1 * μ[a]) - one(T)
            base0 = w[a] * (k == 0 ? one(T) : v[a]^k) * em1
            for j in 1:nsh
                saj = Smat[a, j]
                iszero(saj) && continue
                c[off + nodes[a, j]] += base0 * saj
            end
        end
    end
    c
end

function _direct_gauge_eval_J(wobj::Vector{T}, μ::Vector{T}, μstar::Vector{T},
        inv_s2::T, τ::T, μ_min::Vector{T}, μ_max::Vector{T}, barrier::T,
        has_box::Bool) where {T}
    J = zero(T)
    use_bar = has_box && barrier > zero(T)
    @inbounds for a in eachindex(wobj)
        μa = μ[a]
        wo = wobj[a]
        diff = μa - τ * μstar[a]
        if has_box
            du = μ_max[a] - μa
            dl = μa - μ_min[a]
            if !(du > zero(T) && dl > zero(T))
                return T(Inf)
            end
            J += T(0.5) * wo * diff * diff * inv_s2
            if use_bar
                J -= barrier * wo * (log(du) + log(dl))
            end
        else
            J += T(0.5) * wo * diff * diff * inv_s2
        end
    end
    J
end

function _direct_gauge_min_curvature(K_vec::Vector{Int}, Ng::Int, nodes::Matrix{Int},
        Smat::Matrix{T}, w::Vector{T}, wobj::Vector{T}, v::Vector{T}, μ::Vector{T},
        α::Vector{T}, inv_s2::T, μ_min::Vector{T}, μ_max::Vector{T}, barrier::T,
        has_box::Bool) where {T}
    nsh = size(nodes, 2)
    use_bar = has_box && barrier > zero(T)
    minHw = T(Inf)
    @inbounds for a in eachindex(w)
        μa = μ[a]
        wo = wobj[a]
        Ha = wo * inv_s2
        if has_box
            du = μ_max[a] - μa
            dl = μa - μ_min[a]
            if !(du > zero(T) && dl > zero(T))
                return T(-Inf)
            end
            if use_bar
                Ha += barrier * wo * (inv(du * du) + inv(dl * dl))
            end
        end
        wa = w[a]
        va = v[a]
        for (q, k) in enumerate(K_vec)
            off = (q - 1) * Ng
            km1 = k - 1
            A_int = zero(T)
            for j in 1:nsh
                saj = Smat[a, j]
                iszero(saj) && continue
                A_int += α[off + nodes[a, j]] * saj
            end
            Ha += A_int * wa * (k == 0 ? one(T) : va^k) * (km1 * km1) * exp(km1 * μa)
        end
        hw = Ha / wo
        if hw < minHw
            minHw = hw
        end
    end
    minHw
end

function _direct_gauge_homotopy(prob::GaugeRezoningProblem{T}, wobj::Vector{T},
        μ_min::Vector{T}, μ_max::Vector{T}, barrier::T, has_box::Bool;
        dτ0::Real = 0.05, dτmin::Real = 1e-3, tol::Real = 1e-13, steptol::Real = 1e-10,
        maxit::Integer = 30) where {T}
    _check_scales(prob)
    Ng = prob.grid.Ng
    K_vec = Int[k for k in prob.K]
    nK = length(K_vec)
    N = length(prob.w)
    nc = Ng * nK
    nodes = prob.nodes
    Smat = prob.S
    nsh = size(nodes, 2)
    w = prob.w
    v = prob.v
    μstar = prob.μstar
    scale = prob.scale
    inv_s2 = inv(prob.s2)
    use_bar = has_box && barrier > zero(T)

    # Pre-allocated work buffers reused across all Newton iterations and homotopy steps.
    nloc = nsh * nK
    loc_rows = Vector{Int}(undef, nloc)
    loc_vals = Vector{T}(undef, nloc)
    Smat_schur = Matrix{T}(undef, nc, nc)
    d2 = Vector{T}(undef, nc)
    c_buf = Vector{T}(undef, nc)
    ct_buf = Vector{T}(undef, nc)
    rhs_buf = Vector{T}(undef, nc)
    gJ_H = Vector{T}(undef, N)
    Δμ_buf = Vector{T}(undef, N)
    μtry = Vector{T}(undef, N)

    function newton_at(τ_loc::T, μ0::Vector{T}, α0::Vector{T})
        μ_loc = copy(μ0)
        α_loc = copy(α0)
        ν = zero(T)
        iterations = _NewtonRecord[]
        record!(it, res, step, minHw, t) = push!(iterations,
            (; it, residual = Float64(res), step = Float64(step),
                min_curvature = Float64(minHw), t = Float64(t), solver_difference = NaN))
        for it in 0:(maxit - 1)
            fill!(Smat_schur, zero(T))
            fill!(d2, zero(T))
            fill!(c_buf, zero(T))
            J0 = zero(T)
            minHw = T(Inf)
            all_pos_H = true
            valid = true
            @inbounds for a in 1:N
                μa = μ_loc[a]
                wo = wobj[a]
                diff = μa - τ_loc * μstar[a]
                ga = wo * diff * inv_s2
                Ha = wo * inv_s2
                if has_box
                    du = μ_max[a] - μa
                    dl = μa - μ_min[a]
                    if !(du > zero(T) && dl > zero(T))
                        J0 = T(Inf)
                        minHw = T(-Inf)
                        valid = false
                        break
                    end
                    J0 += T(0.5) * wo * diff * diff * inv_s2
                    if use_bar
                        inv_du = inv(du)
                        inv_dl = inv(dl)
                        J0 -= barrier * wo * (log(du) + log(dl))
                        ga += barrier * wo * (inv_du - inv_dl)
                        Ha += barrier * wo * (inv_du * inv_du + inv_dl * inv_dl)
                    end
                else
                    J0 += T(0.5) * wo * diff * diff * inv_s2
                end
                wa = w[a]
                va = v[a]
                nact = 0
                for (q, k) in enumerate(K_vec)
                    off = (q - 1) * Ng
                    km1 = k - 1
                    ea = exp(km1 * μa)
                    em1 = ea - one(T)
                    base0 = wa * (k == 0 ? one(T) : va^k)
                    A_int = zero(T)
                    for j in 1:nsh
                        saj = Smat[a, j]
                        iszero(saj) && continue
                        row = off + nodes[a, j]
                        A_int += α_loc[row] * saj
                        bval = base0 * saj
                        c_buf[row] += bval * em1
                        nact += 1
                        loc_rows[nact] = row
                        loc_vals[nact] = bval * km1 * ea
                    end
                    Ha += A_int * base0 * (km1 * km1) * ea
                end
                hw = Ha / wo
                if hw < minHw
                    minHw = hw
                end
                if !(hw > zero(T))
                    valid = false
                    break
                end
                Ha > zero(T) || (all_pos_H = false)
                invHa = inv(Ha)
                abs_invHa = abs(invHa)
                gJ_H[a] = ga * invHa
                for p1 in 1:nact
                    r1 = loc_rows[p1]
                    v1 = loc_vals[p1]
                    d2[r1] += v1 * v1 * abs_invHa
                    v1h = v1 * invHa
                    for p2 in 1:nact
                        r2 = loc_rows[p2]
                        Smat_schur[r1, r2] += v1h * loc_vals[p2]
                    end
                end
            end
            if !valid
                _direct_gauge_eval_c!(c_buf, K_vec, Ng, nodes, Smat, w, v, μ_loc)
                res_bad = mapreduce((ci, si) -> abs(ci) / si, max, c_buf, scale;
                    init = zero(T))
                record!(it, res_bad, NaN, minHw, NaN)
                return (; converged = false, μ = μ_loc, α = α_loc, iterations)
            end
            all(isfinite, Smat_schur) || throw(ArgumentError(
                "the Schur matrix of the gauge rezoning has a non-finite entry"))

            @inbounds for i in 1:nc
                rhs_buf[i] = c_buf[i]
            end
            @inbounds for a in 1:N
                wa = w[a]
                va = v[a]
                μa = μ_loc[a]
                gh = gJ_H[a]
                for (q, k) in enumerate(K_vec)
                    off = (q - 1) * Ng
                    km1 = k - 1
                    fac = wa * (k == 0 ? one(T) : va^k) * km1 * exp(km1 * μa) * gh
                    for j in 1:nsh
                        saj = Smat[a, j]
                        iszero(saj) && continue
                        rhs_buf[off + nodes[a, j]] -= fac * saj
                    end
                end
            end

            d = [d2[i] > zero(T) ? sqrt(d2[i]) : one(T) for i in 1:nc]
            Seq = Smat_schur ./ d ./ d'
            rhs_eq = rhs_buf ./ d
            αeq = Vector{T}(undef, nc)
            solved_chol = false
            if all_pos_H
                F = cholesky(Symmetric(Seq); check = false)
                if issuccess(F)
                    αeq .= F \ rhs_eq
                    if all(isfinite, αeq)
                        # Fall back to equilibrated pinv when Seq is nearly singular.
                        rhs_norm = maximum(abs, rhs_eq; init = zero(T))
                        err_norm = maximum(abs, Seq * αeq .- rhs_eq; init = zero(T))
                        solved_chol = err_norm <= T(1e-6) * max(one(T), rhs_norm)
                    end
                end
            end
            if !solved_chol
                αeq .= _equilibrated_pinv(Seq; rtol = 1e-10) * rhs_eq
            end
            αn = αeq ./ d

            @inbounds for a in 1:N
                μa = μ_loc[a]
                wo = wobj[a]
                wa = w[a]
                va = v[a]
                ga = wo * (μa - τ_loc * μstar[a]) * inv_s2
                Ha = wo * inv_s2
                if use_bar
                    inv_du = inv(μ_max[a] - μa)
                    inv_dl = inv(μa - μ_min[a])
                    ga += barrier * wo * (inv_du - inv_dl)
                    Ha += barrier * wo * (inv_du * inv_du + inv_dl * inv_dl)
                end
                gta = zero(T)
                for (q, k) in enumerate(K_vec)
                    off = (q - 1) * Ng
                    km1 = k - 1
                    ea = exp(km1 * μa)
                    base0 = wa * (k == 0 ? one(T) : va^k)
                    A_old = zero(T)
                    A_new = zero(T)
                    for j in 1:nsh
                        saj = Smat[a, j]
                        iszero(saj) && continue
                        row = off + nodes[a, j]
                        A_old += α_loc[row] * saj
                        A_new += αn[row] * saj
                    end
                    Ha += A_old * base0 * (km1 * km1) * ea
                    gta += A_new * base0 * km1 * ea
                end
                Δμ_buf[a] = -(ga + gta) / Ha
            end

            res = mapreduce((ci, si) -> abs(ci) / si, max, c_buf, scale; init = zero(T))
            step = maximum(abs, Δμ_buf; init = zero(T))
            if res < tol && step < steptol
                record!(it, res, step, minHw, 0.0)
                return (; converged = true, μ = μ_loc, α = α_loc, iterations)
            end
            ν = max(ν, T(2) * mapreduce((ai, si) -> abs(ai * si), max, αn, scale;
                init = zero(T)))
            tmax = one(T)
            if has_box
                @inbounds for a in 1:N
                    dμa = Δμ_buf[a]
                    if dμa > zero(T)
                        tmax = min(tmax, T(0.95) * (μ_max[a] - μ_loc[a]) / dμa)
                    elseif dμa < zero(T)
                        tmax = min(tmax, T(0.95) * (μ_loc[a] - μ_min[a]) / (-dμa))
                    end
                end
            end
            t = tmax
            m0 = J0 +
                 ν * mapreduce((ci, si) -> abs(ci) / si, +, c_buf, scale;
                init = zero(T))
            while t > T(1e-10)
                @. μtry = μ_loc + t * Δμ_buf
                Jt = _direct_gauge_eval_J(
                    wobj, μtry, μstar, inv_s2, τ_loc, μ_min, μ_max, barrier, has_box)
                if isfinite(Jt)
                    _direct_gauge_eval_c!(ct_buf, K_vec, Ng, nodes, Smat, w, v, μtry)
                    if Jt +
                       ν * mapreduce((ci, si) -> abs(ci) / si, +, ct_buf, scale;
                        init = zero(T)) <= m0
                        break
                    end
                end
                t /= T(2)
            end
            if t <= T(1e-10)
                res < T(1e-10) ||
                    return (; converged = false, μ = μ_loc, α = α_loc, iterations)
                t = tmax
            end
            record!(it, res, step, minHw, t)
            @. μ_loc += t * Δμ_buf
            α_loc = αn
        end
        (; converged = false, μ = μ_loc, α = α_loc, iterations)
    end

    μ = zeros(T, N)
    α = zeros(T, nc)
    τ = zero(T)
    dτ = T(dτ0)
    history = [(;
        τ, accepted = true, μ = copy(μ), α = copy(α), iterations = _NewtonRecord[])]
    while τ < one(T) && dτ >= T(dτmin)
        τn = min(one(T), τ + dτ)
        r = newton_at(τn, μ, α)
        push!(history, (; τ = τn, accepted = r.converged, μ = r.μ, α = r.α,
            iterations = r.iterations))
        if r.converged
            τ, μ, α = τn, r.μ, r.α
            dτ = min(T(2) * dτ, T(dτ0))
        else
            dτ /= T(2)
        end
    end
    min_curv = _direct_gauge_min_curvature(
        K_vec, Ng, nodes, Smat, w, wobj, v, μ, α, inv_s2,
        μ_min, μ_max, barrier, has_box)
    (; μ, α, τ, min_curvature = min_curv, history)
end

"""
    GaugeRezoningProblem(method::GaugeRezoning, markers; targets = gauge_targets(…))

The problem of the gauge rezoning `method` for `markers`.
"""
function GaugeRezoningProblem(method::GaugeRezoning, mk::Markers;
        targets::AbstractVector = gauge_targets(
            method.grid, mk.x, mk.v; gap_threshold = method.gap_threshold))
    GaugeRezoningProblem(method.grid, mk; K = method.K, s = method.s, targets,
        shape_order = method.shape_order)
end

"""
    remap(method::GaugeRezoning, markers::Markers; targets = gauge_targets(…),
          compare_solvers = false) -> RemapResult

Run the algorithm *gauge rezoning*: the homotopy of [`gauge_homotopy`](@ref), then the gauge step
`W_a = w_a e^{−μ_a}`, `V_a = p_a / (m W_a)` with the last accepted `μ`, so that `P_a = p_a` holds
to round-off. The `info` holds the log-stretches `μ`, the targets `μstar`, the multipliers `α`,
the homotopy parameter `τ` reached, the smallest curvature `min_curvature = min_a H_a/w_a` there,
the `problem` and the `history` of the homotopy.

With `solver = :schur` each Newton step takes the minimum-norm solution of the Jacobi-equilibrated
Schur system `D⁻¹ S D⁻¹`, `D = diag(G |H|⁻¹ Gᵀ)^½`, which is `diag(S)^½` when every
`H_a > 0`, from `pinv(D⁻¹ S D⁻¹; rtol = 1e-10)` ([`gauge_newton_step`](@ref)), so a constraint
matrix of deficient rank whose nodes are all reached gives a remap. An `ArgumentError` is
thrown where the scale of a constraint is not positive and finite: zero, as at a node of the grid
that no marker reaches, negative, as at a node where negative weights dominate, or not finite
([`gauge_newton`](@ref)); this holds with and without `V_box`. With `solver = :schur` an
`ArgumentError` is also thrown where the Schur matrix has a non-finite entry.
"""
function remap(method::GaugeRezoning, mk::Markers;
        targets::AbstractVector = gauge_targets(
            method.grid, mk.x, mk.v; gap_threshold = method.gap_threshold),
        compare_solvers::Bool = false)
    has_box = isfinite(method.V_box)
    plain_options = method.shape_order == 1 && iszero(method.vel_weight) &&
                    isone(method.target_relax)
    if !has_box && plain_options
        prob = GaugeRezoningProblem(method, mk; targets)
        h = gauge_homotopy(prob; dτ0 = method.dτ0, dτmin = method.dτmin, tol = method.tol,
            steptol = method.steptol, maxit = method.maxit, solver = method.solver,
            compare_solvers)
        W = mk.w .* exp.(-h.μ)
        after = from_canonical(copy(mk.x), momentum(mk), W; m = mk.m)
        minHw = minimum(gauge_hessian(prob, h.μ, h.α) ./ prob.w)
        return RemapResult(after,
            (; μ = h.μ, μstar = prob.μstar, α = h.α, τ = h.τ, min_curvature = minHw,
                problem = prob, history = h.history))
    end
    T = float(eltype(mk.v))
    N = length(mk)
    μstar = T(method.target_relax) .* collect(T, targets)
    if has_box
        V_box = T(method.V_box)
        μ_up = T(method.μ_up_cap)
        μ_dn = T(method.μ_dn_cap)
        barrier = T(method.barrier)
        μ_max = Vector{T}(undef, N)
        μ_min = fill(-μ_dn, N)
        @inbounds for a in 1:N
            av = abs(T(mk.v[a]))
            if av < T(0.99) * V_box
                μ_max[a] = min(μ_up, log(V_box / max(av, T(1e-12))))
            else
                μ_max[a] = min(μ_up, T(0.02))
            end
            if av > T(0.98) * V_box
                μstar[a] = clamp(log(T(0.95) * V_box / av), T(0.8) * μ_min[a],
                    T(0.8) * μ_max[a])
            else
                μstar[a] = clamp(μstar[a], T(0.8) * μ_min[a], T(0.8) * μ_max[a])
            end
        end
    else
        barrier = zero(T)
        μ_min = fill(T(-Inf), N)
        μ_max = fill(T(Inf), N)
    end
    prob = GaugeRezoningProblem(method, mk; targets = μstar)
    if has_box && method.shape_order == 1 && iszero(method.vel_weight) &&
       (compare_solvers || method.solver === :kkt)
        h = _boxed_gauge_homotopy(prob, μ_min, μ_max, barrier; dτ0 = method.dτ0,
            dτmin = method.dτmin, tol = method.tol, steptol = method.steptol,
            maxit = method.maxit, solver = method.solver, compare_solvers)
        W = mk.w .* exp.(-h.μ)
        after = from_canonical(copy(mk.x), momentum(mk), W; m = mk.m)
        _, _, H_end = _boxed_gauge_eval(prob, h.μ, h.α, h.τ, μ_min, μ_max, barrier)
        minHw = minimum(H_end ./ prob.w)
        return RemapResult(after,
            (; μ = h.μ, μstar = prob.μstar, α = h.α, τ = h.τ, min_curvature = minHw,
                problem = prob, history = h.history))
    end
    vel_w = T(method.vel_weight)
    wobj = [T(mk.w[a]) * (one(T) + vel_w * T(mk.v[a])^2) for a in 1:N]
    h = _direct_gauge_homotopy(prob, wobj, μ_min, μ_max, barrier, has_box;
        dτ0 = method.dτ0, dτmin = method.dτmin, tol = method.tol, steptol = method.steptol,
        maxit = method.maxit)
    W = mk.w .* exp.(-h.μ)
    after = from_canonical(copy(mk.x), momentum(mk), W; m = mk.m)
    RemapResult(after,
        (; μ = h.μ, μstar = prob.μstar, α = h.α, τ = h.τ,
            min_curvature = h.min_curvature, problem = prob, history = h.history))
end

# Evaluate constraints c and sparse Jacobian G for W-space gauge moment projection:
# grid charges Σ_a W_a S_i(x_a) = tgt0[i] (linear in W) and kinetic energy Σ_a P_a²/(2m W_a) = tgtK.
function _gauge_proj_cg(W::Vector{T}, nodes::Matrix{Int}, S::Matrix{T}, P2_2m::Vector{T},
        M0_in::Vector{T}, M0_ref::Vector{T}, K_in::T, K_ref::T, τ::T,
        Ng::Int) where {T}
    N = length(W)
    nc = Ng + 1
    c = Vector{T}(undef, nc)
    one_m_τ = one(T) - τ
    @inbounds for i in 1:Ng
        c[i] = -(one_m_τ * M0_in[i] + τ * M0_ref[i])
    end
    c[nc] = -(one_m_τ * K_in + τ * K_ref)
    nnz_est = 3 * N
    rows = Vector{Int}(undef, nnz_est)
    cols = Vector{Int}(undef, nnz_est)
    vals = Vector{T}(undef, nnz_est)
    ptr = 0
    @inbounds for a in 1:N
        Wa = W[a]
        for j in 1:2
            row = nodes[a, j]
            saj = S[a, j]
            c[row] += Wa * saj
            ptr += 1
            rows[ptr] = row
            cols[ptr] = a
            vals[ptr] = saj
        end
        p2a = P2_2m[a]
        invW = inv(Wa)
        c[nc] += p2a * invW
        ptr += 1
        rows[ptr] = nc
        cols[ptr] = a
        vals[ptr] = -p2a * invW * invW
    end
    c, sparse(rows, cols, vals, nc, N)
end

function _gauge_proj_J_g_H(W::Vector{T}, w0::Vector{T}, W_min::Vector{T}, P2_2m::Vector{T},
        β::T, barrier::T, has_box::Bool) where {T}
    N = length(W)
    J = zero(T)
    g = Vector{T}(undef, N)
    H = Vector{T}(undef, N)
    @inbounds for a in 1:N
        Wa = W[a]
        wa = w0[a]
        du = Wa - W_min[a]
        if !(Wa > zero(T) && du > zero(T))
            return T(Inf), g, H
        end
        lr = log(Wa / wa)
        J += Wa * lr - Wa + wa
        ga = lr
        invW = inv(Wa)
        Ha = invW
        if has_box && barrier > zero(T)
            inv_du = inv(du)
            J -= barrier * wa * log(du)
            ga -= barrier * wa * inv_du
            Ha += barrier * wa * inv_du * inv_du
        end
        Ha += T(2) * β * P2_2m[a] * invW * invW * invW
        g[a] = ga
        H[a] = Ha
    end
    J, g, H
end

"""
    gauge_moment_project(mk_in::Markers, mk_ref::Markers, grid::PeriodicGrid;
                         V_box = Inf, barrier = 1e-6, dτ0 = 1.0, dτmin = 1e-4,
                         tol = 1e-12, steptol = 1e-9, maxit = 40)
        -> (; markers, τ, dM, dK, dQ, iterations)

Project 1D-1V markers `mk_in` onto the exact grid charge `M_i^(0)` and global kinetic energy `K`
of `mk_ref` by a pure gauge step `(X_a, P_a) = (mk_in.x_a, p_a)` that minimises the KL divergence
`Σ_a (W_a ln(W_a / w_a) − W_a + w_a)` over positive weights `W_a > |P_a| / (m V_box)`.

Because the grid-charge constraints are linear in `W` and the kinetic-energy constraint
`Σ_a P_a² / (2 m W_a) = K_ref` is strictly convex in `W`, the subproblem is globally convex when
reducing kinetic energy (`β ≥ 0`), preserves every marker's canonical coordinates `(x, p)` (hence
exact momentum and open-loop symplecticity), and keeps every velocity inside `[−V_box, V_box]`.
"""
function gauge_moment_project(mk_in::Markers, mk_ref::Markers, grid::PeriodicGrid;
        V_box::Real = Inf, barrier::Real = 1e-6, dτ0::Real = 1.0, dτmin::Real = 1e-4,
        tol::Real = 1e-12, steptol::Real = 1e-9, maxit::Integer = 40)
    mk_in.x isa AbstractVector && mk_ref.x isa AbstractVector ||
        throw(ArgumentError("gauge_moment_project acts on 1D-1V markers"))
    Base.require_one_based_indexing(mk_in.x, mk_in.v, mk_in.w, mk_ref.x, mk_ref.v, mk_ref.w)
    !isempty(mk_in.w) && !isempty(mk_ref.w) ||
        throw(ArgumentError("gauge_moment_project needs non-empty markers"))
    all(isfinite, mk_in.x) && all(isfinite, mk_in.v) && all(isfinite, mk_in.w) &&
    all(isfinite, mk_ref.x) && all(isfinite, mk_ref.v) && all(isfinite, mk_ref.w) ||
        throw(ArgumentError("gauge_moment_project needs finite input markers"))
    all(>(0), mk_in.w) && all(>(0), mk_ref.w) ||
        throw(ArgumentError("gauge_moment_project needs strictly positive weights"))
    (V_box > 0 && !isnan(V_box)) ||
        throw(ArgumentError("V_box must be positive (or Inf), got $V_box"))
    (isfinite(barrier) && barrier >= 0) ||
        throw(ArgumentError("barrier must be finite and non-negative, got $barrier"))

    T = float(promote_type(eltype(mk_in.x), eltype(mk_in.v), eltype(mk_in.w),
        typeof(mk_in.m), typeof(V_box), typeof(barrier)))
    N = length(mk_in)
    Ng = grid.Ng
    nc = Ng + 1
    x = collect(T, mk_in.x)
    v = collect(T, mk_in.v)
    w0 = collect(T, mk_in.w)
    m = T(mk_in.m)
    P = collect(T, momentum(mk_in))
    P2_2m = Vector{T}(undef, N)
    @inbounds for a in 1:N
        P2_2m[a] = P[a] * P[a] / (T(2) * m)
    end
    nodes = Matrix{Int}(undef, N, 2)
    S = Matrix{T}(undef, N, 2)
    @inbounds for a in 1:N
        i, j, Si, Sj = shape(grid, x[a])
        nodes[a, 1], nodes[a, 2], S[a, 1], S[a, 2] = i, j, T(Si), T(Sj)
    end

    M0_ref = collect(T, grid_moment(grid, mk_ref.x, mk_ref.v, mk_ref.w, 0))
    K_ref = T(kinetic_energy(mk_ref))
    has_box = isfinite(V_box)
    V_T = T(V_box)
    W_min = has_box ? [abs(P[a]) / (m * V_T) for a in 1:N] : zeros(T, N)
    W = [max(w0[a], W_min[a] * T(1.05) + T(1e-14)) for a in 1:N]
    M0_in = collect(T, grid_moment(grid, x, v, W, 0))
    K_in = sum(P2_2m ./ W)

    M0_max = max(maximum(M0_ref), T(1e-12))
    scale = Vector{T}(undef, nc)
    @inbounds for i in 1:Ng
        scale[i] = max(M0_ref[i], M0_max * T(1e-12))
    end
    scale[nc] = max(K_ref, T(1e-12))

    α = zeros(T, nc)
    τ = zero(T)
    dτ = T(dτ0)
    dτ_min = T(dτmin)
    bar_T = T(barrier)
    total_its = 0
    Wtry = similar(W)

    while τ < one(T) && dτ >= dτ_min
        τn = min(one(T), τ + dτ)
        Wt = copy(W)
        αt = copy(α)
        ok = false
        ν = zero(T)
        for _ in 1:maxit
            total_its += 1
            c, G = _gauge_proj_cg(Wt, nodes, S, P2_2m, M0_in, M0_ref, K_in, K_ref, τn, Ng)
            J0, gJ, H = _gauge_proj_J_g_H(Wt, w0, W_min, P2_2m, αt[nc], bar_T, has_box)
            isfinite(J0) || break
            res = mapreduce((ci, si) -> abs(ci) / si, max, c, scale; init = zero(T))
            @inbounds for a in 1:N
                hfloor = T(1e-4) / Wt[a]
                H[a] < hfloor && (H[a] = hfloor)
            end
            Smat = Matrix(G * Diagonal(inv.(H)) * G')
            all(isfinite, Smat) || break
            Wmat = Diagonal(inv.(sqrt.(H))) * permutedims(G)
            d = [norm(view(Wmat, :, i)) for i in axes(Wmat, 2)]
            @inbounds for i in eachindex(d)
                iszero(d[i]) && (d[i] = one(T))
            end
            αn = (_equilibrated_pinv(Smat ./ d ./ d'; rtol = 1e-10) *
                  ((c .- G * (gJ ./ H)) ./ d)) ./ d
            ΔW = -(gJ .+ G' * αn) ./ H
            step = mapreduce((dw, w) -> abs(dw) / w, max, ΔW, Wt; init = zero(T))
            if res < tol && step < steptol
                ok = true
                break
            end
            ν = max(ν, T(2) * mapreduce((a, s) -> abs(a * s), max, αn, scale;
                init = zero(T)))
            tmax = one(T)
            @inbounds for a in 1:N
                dWa = ΔW[a]
                if dWa < zero(T)
                    tmax = min(tmax, T(0.95) * (Wt[a] - W_min[a]) / (-dWa))
                end
            end
            t = tmax
            m0 = J0 + ν * mapreduce((ci, si) -> abs(ci) / si, +, c, scale; init = zero(T))
            while t > T(1e-10)
                @. Wtry = Wt + t * ΔW
                Jt = _gauge_proj_J_g_H(Wtry, w0, W_min, P2_2m, αt[nc], bar_T, has_box)[1]
                if isfinite(Jt)
                    ct = _gauge_proj_cg(
                        Wtry, nodes, S, P2_2m, M0_in, M0_ref, K_in, K_ref, τn, Ng)[1]
                    if Jt +
                       ν * mapreduce((ci, si) -> abs(ci) / si, +, ct, scale;
                        init = zero(T)) <= m0
                        break
                    end
                end
                t /= T(2)
            end
            @. Wt += t * ΔW
            αt = αn
        end
        if ok
            τ, W, α = τn, Wt, αt
            dτ = min(T(2) * dτ, T(dτ0))
        else
            dτ /= T(2)
        end
    end

    after = from_canonical(copy(x), P, W; m)
    M_ref_tot = sum(mk_ref.w)
    dM = abs(sum(W) - M_ref_tot) / max(abs(M_ref_tot), eps(T))
    dK = abs(kinetic_energy(after) - K_ref) / max(abs(K_ref), eps(T))
    dQ = maximum(abs, grid_moment(grid, after, 0) .- M0_ref) / M0_max
    (; markers = after, τ, dM, dK, dQ, iterations = total_its)
end
