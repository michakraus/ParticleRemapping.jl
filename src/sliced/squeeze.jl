# The canonical weight squeeze T_μ: the linear cotangent lift (q, p) ↦ (q_anc + M⁻ᵀ (q − q_anc), M p)
# with M = diag(μ) (I + (1/N) 1 (1 − μ)ᵀ), in O(N) operations by the Sherman–Morrison formula.

"""
    canonical_weight_squeeze(q, p, μ, q_anc) -> (q̄, p̄)

The momentum-conserving canonical weight squeeze with positive slot multipliers `μ`,
`Σ_a μ_a = N`:

```
p̄_a = μ_a (p_a + (1/N) Σ_c (1 − μ_c) p_c),
q̄_a = q_anc,a + ((q_a − q_anc,a) − (1 − μ_a) (1/N) Σ_c (q_c − q_anc,c)) / μ_a .
```

It is the linear cotangent lift `p̄ = M p`, `q̄ − q_anc = M⁻ᵀ (q − q_anc)` of
`M = diag(μ) (I + (1/N) 1 (1 − μ)ᵀ)`, whose inverse transpose the Sherman–Morrison formula gives
in closed form because `Σ μ = N`. It keeps `Σ dq ∧ dp` and `Σ p`. The anchors `q_anc` are
constants. Throws an `ArgumentError` unless `Σ μ = N` to round-off.
"""
function canonical_weight_squeeze(q::AbstractVector, p::AbstractVector, μ::AbstractVector,
        q_anc::AbstractVector{<:Real})
    N = length(q)
    abs(sum(μ) - N) <= sqrt(eps(Float64)) * N ||
        throw(ArgumentError("the slot multipliers must sum to N = $N, not $(sum(μ))"))
    TR = promote_type(eltype(q), eltype(p), eltype(μ))
    p_corr = zero(TR)
    q_corr = zero(TR)
    for c in 1:N
        p_corr += (one(TR) - TR(μ[c])) * TR(p[c])
        q_corr += TR(q[c]) - TR(q_anc[c])
    end
    p_corr /= N
    q_corr /= N
    pbar = Vector{TR}(undef, N)
    qbar = Vector{TR}(undef, N)
    for a in 1:N
        ma = TR(μ[a])
        pbar[a] = ma * (TR(p[a]) + p_corr)
        qbar[a] = TR(q_anc[a]) + ((TR(q[a]) - TR(q_anc[a])) - (one(TR) - ma) * q_corr) / ma
    end
    qbar, pbar
end

"""
    weighted_canonical_squeeze(q, p, w, μ, q_anc) -> (q̄, p̄)

Variable-weight momentum-conserving linear canonical weight squeeze for positive marker weights `w`
and positive multipliers `μ` satisfying `Σ_a w_a μ_a = W_tot = Σ_a w_a`:

```
p̄_a = μ_a (p_a + (w_a / W_tot) Σ_c (1 − μ_c) p_c),
q̄_a = q_anc,a + ((q_a − q_anc,a) − (1 − μ_a) (1 / W_tot) Σ_c w_c (q_c − q_anc,c)) / μ_a .
```

This is the exact linear cotangent lift `p̄ = M p`, `q̄ − q_anc = M⁻ᵀ (q − q_anc)` of
`M = diag(μ) + (μ ⊙ w) (1 − μ)ᵀ / W_tot`, whose determinant is `Π_a μ_a > 0` because
`Σ_a w_a μ_a = W_tot`. For frozen `(w, μ, q_anc)`, it preserves `Σ dq ∧ dp` and `Σ p` identically.
Throws a `DimensionMismatch` on length mismatches, and an `ArgumentError` on empty vectors,
non-positive or non-finite weights or multipliers, or when `Σ_a w_a μ_a ≠ Σ_a w_a`.
"""
function weighted_canonical_squeeze(
        q::AbstractVector, p::AbstractVector, w::AbstractVector,
        μ::AbstractVector, q_anc::AbstractVector{<:Real})
    N = length(q)
    N >= 1 || throw(ArgumentError("weighted_canonical_squeeze needs non-empty vectors"))
    length(p) == N && length(w) == N && length(μ) == N && length(q_anc) == N ||
        throw(DimensionMismatch(
            "q, p, w, μ, and q_anc must have the same length, got " *
            "($N, $(length(p)), $(length(w)), $(length(μ)), $(length(q_anc)))"))
    Base.require_one_based_indexing(q, p, w, μ, q_anc)
    TR = float(promote_type(eltype(q), eltype(p), eltype(w), eltype(μ), eltype(q_anc)))
    W_tot = zero(TR)
    W_μ = zero(TR)
    @inbounds for a in 1:N
        wa = TR(w[a])
        ma = TR(μ[a])
        isfinite(wa) && wa > zero(TR) || throw(ArgumentError(
            "weighted_canonical_squeeze needs finite positive weights, got w[$a] = $(w[a])"))
        isfinite(ma) && ma > zero(TR) || throw(ArgumentError(
            "weighted_canonical_squeeze needs finite positive multipliers, got μ[$a] = $(μ[a])"))
        W_tot += wa
        W_μ += wa * ma
    end
    abs(W_μ - W_tot) <= sqrt(eps(real(TR))) * W_tot || throw(ArgumentError(
        "weighted multipliers must satisfy Σ w_a μ_a = Σ w_a = $W_tot, got $W_μ"))
    p_corr = zero(TR)
    q_corr = zero(TR)
    @inbounds for c in 1:N
        wc = TR(w[c])
        mc = TR(μ[c])
        p_corr += (one(TR) - mc) * TR(p[c])
        q_corr += wc * (TR(q[c]) - TR(q_anc[c]))
    end
    p_corr /= W_tot
    q_corr /= W_tot
    pbar = Vector{TR}(undef, N)
    qbar = Vector{TR}(undef, N)
    @inbounds for a in 1:N
        wa = TR(w[a])
        ma = TR(μ[a])
        pbar[a] = ma * (TR(p[a]) + wa * p_corr)
        qbar[a] = TR(q_anc[a]) + ((TR(q[a]) - TR(q_anc[a])) - (one(TR) - ma) * q_corr) / ma
    end
    qbar, pbar
end
