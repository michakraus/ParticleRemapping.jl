"""
    pack(x, p)

The packed state `z = [vec(x); vec(p)]` of an ensemble with positions `x` and momenta `p`. Its
canonical symplectic matrix is [`canonical_J`](@ref)`(length(x))`.
"""
pack(x, p) = vcat(vec(x), vec(p))

"""
    unpack(z, d, N) -> (x, p)

The inverse of [`pack`](@ref) for `N` markers in `d` dimensions; `x` and `p` are `d × N` matrices.
"""
function unpack(z, d::Integer, N::Integer)
    n = d * N
    reshape(z[1:n], d, N), reshape(z[(n + 1):(2n)], d, N)
end

"""
    canonical_J(n)

The canonical symplectic matrix `[0 I; -I 0]` of size `2n`, the matrix of `Σ dq ∧ dp` in the
packed coordinates `z = (q, p)`.
"""
function canonical_J(n::Integer)
    [zeros(n, n) Matrix{Float64}(I, n, n); -Matrix{Float64}(I, n, n) zeros(n, n)]
end

"""
    symplecticity_defect(R, z; jacobian = ForwardDiff.jacobian) -> (defect, ‖DR‖)

The largest entry of `DRᵀ J DR − J`, with `DR` the Jacobian of the map `R` at the packed state
`z`, and the operator norm of `DR`. The defect is zero (to round-off) for a symplectic map. Pass
`jacobian = fd_jacobian` for a map that does not accept dual numbers.
"""
function symplecticity_defect(R, z; jacobian = ForwardDiff.jacobian)
    DR = jacobian(R, z)
    J = canonical_J(length(z) ÷ 2)
    maximum(abs, DR' * J * DR - J), opnorm(DR)
end

"""
    fd_jacobian(F, z; h = 1e-5, order = 2)

The Jacobian of `F` at `z` by central differences of second (`order = 2`) or fourth
(`order = 4`) order with step `h`.
"""
function fd_jacobian(F, z::AbstractVector; h::Real = 1e-5, order::Integer = 2)
    order in (2, 4) || throw(ArgumentError("order must be 2 or 4, got $order"))
    F0 = F(z)
    Jac = zeros(promote_type(eltype(F0), Float64), length(F0), length(z))
    e = zeros(length(z))
    for j in eachindex(z)
        e[j] = h
        Jac[:, j] = order == 2 ? (F(z .+ e) .- F(z .- e)) ./ (2h) :
                    (8 .* (F(z .+ e) .- F(z .- e)) .- (F(z .+ 2e) .- F(z .- 2e))) ./ (12h)
        e[j] = 0
    end
    Jac
end

"""
    presymplectic_matrix(z; m = 1)

The matrix of the presymplectic form `ω_N = Σ_a m (w_a dx_a ∧ dv_a + v_a dx_a ∧ dw_a)` at the
state `z = (x_1, v_1, w_1, x_2, v_2, w_2, …)` of 1D-1V markers. It is the pull-back of
`Σ dx_a ∧ dp_a` by `(x, v, w) ↦ (x, p = m w v)` and is degenerate: its kernel is spanned by
`w_a ∂_{w_a} − v_a ∂_{v_a}`.
"""
function presymplectic_matrix(z::AbstractVector; m::Real = 1)
    length(z) % 3 == 0 || throw(DimensionMismatch("z must hold (x, v, w) triples"))
    Ω = zeros(eltype(z), length(z), length(z))
    for a in 0:(length(z) ÷ 3 - 1)
        ix, iv, iw = 3a + 1, 3a + 2, 3a + 3
        v, w = z[iv], z[iw]
        Ω[ix, iv], Ω[iv, ix] = m * w, -m * w
        Ω[ix, iw], Ω[iw, ix] = m * v, -m * v
    end
    Ω
end

"""
    pullback_residual(Φ, z; m = 1, jacobian = fd_jacobian)

The largest entry of `DΦᵀ Ω(Φ(z)) DΦ − Ω(z)` with `Ω` the [`presymplectic_matrix`](@ref): zero
when the map `Φ` of 1D-1V marker states `(x, v, w)` preserves the presymplectic form `ω_N`.
"""
function pullback_residual(Φ, z::AbstractVector; m::Real = 1, jacobian = fd_jacobian)
    DΦ = jacobian(Φ, z)
    maximum(abs, DΦ' * presymplectic_matrix(Φ(z); m = m) * DΦ -
                 presymplectic_matrix(z; m = m))
end

"""
    symplectic_2form(u, w)

Evaluate the canonical symplectic 2-form `ω(u, w) = Σ_{a=1}^N (u_{x,a} w_{p,a} − u_{p,a} w_{x,a})`
in `O(N)` time and `O(1)` extra allocations for equal even-length vectors `u` and `w` packed in
`[x; p]` block order. Throws `DimensionMismatch` on unequal lengths and `ArgumentError` on empty
or odd-length vectors.
"""
function symplectic_2form(u::AbstractVector, w::AbstractVector)
    Base.require_one_based_indexing(u, w)
    length(u) == length(w) || throw(DimensionMismatch(
        "symplectic_2form: u has length $(length(u)), w has length $(length(w))"))
    d = length(u)
    d > 0 || throw(ArgumentError("symplectic_2form: vectors must be non-empty"))
    iseven(d) ||
        throw(ArgumentError("symplectic_2form: vectors must have even length, got $d"))
    n = d ÷ 2
    T = float(promote_type(eltype(u), eltype(w)))
    acc = zero(T)
    @inbounds for i in 1:n
        acc += T(u[i]) * T(w[n + i]) - T(u[n + i]) * T(w[i])
    end
    if T <: Base.IEEEFloat && !isfinite(acc)
        all_finite = true
        @inbounds for i in 1:d
            if !isfinite(T(u[i])) || !isfinite(T(w[i]))
                all_finite = false
                break
            end
        end
        if all_finite
            K = (exponent(floatmax(T)) ÷ 2) + 2
            s_fac = ldexp(one(T), -K)
            acc_hi = zero(T)
            acc_lo = zero(T)
            @inbounds for i in 1:n
                ux = T(u[i])
                up = T(u[n + i])
                wx = T(w[i])
                wp = T(w[n + i])
                p1 = ux * wp
                p2 = up * wx
                if isfinite(p1) && isfinite(p2) && isfinite(p1 - p2)
                    term = p1 - p2
                    if isfinite(acc_lo + term)
                        acc_lo += term
                    else
                        acc_hi += ldexp(acc_lo, -2 * K) + ldexp(term, -2 * K)
                        acc_lo = zero(T)
                    end
                else
                    t1 = isfinite(p1) ? ldexp(p1, -2 * K) : (ux * s_fac) * (wp * s_fac)
                    t2 = isfinite(p2) ? ldexp(p2, -2 * K) : (up * s_fac) * (wx * s_fac)
                    acc_hi += t1 - t2
                end
            end
            return iszero(acc_hi) ? acc_lo : ldexp(acc_hi + ldexp(acc_lo, -2 * K), 2 * K)
        end
    end
    acc
end

function _unit_randn(rng, ::Type{T}, d::Int) where {T}
    v = randn(rng, T, d)
    nv = norm(v)
    while !(isfinite(nv) && nv > zero(T))
        v = randn(rng, T, d)
        nv = norm(v)
    end
    v ./= nv
    v
end

# Generate `n_pairs` seeded unit canonical tangent pairs `(u_j, w_j)` in R^d (`d = 2N`).
# Odd pairs use the exact Darboux partner `w = -J u` (`ω(u, w) = 1`); even pairs mix an
# independent random unit direction with `-J u` so skew blocks that anti-commute with `J`
# are also detected while keeping `|ω(u, w)| = O(1)`.
function _canonical_tangent_pairs(::Type{T}, d::Int, n_pairs::Int, seed::Int) where {T}
    n = d ÷ 2
    rng = Xoshiro(seed)
    pairs = Vector{Tuple{Vector{T}, Vector{T}}}(undef, n_pairs)
    for j in 1:n_pairs
        u = _unit_randn(rng, T, d)
        w = Vector{T}(undef, d)
        @inbounds for i in 1:n
            w[i] = -u[n + i]
            w[n + i] = u[i]
        end
        if iseven(j)
            r = randn(rng, T, d)
            nr = norm(r)
            if isfinite(nr) && nr > zero(T)
                w .+= r ./ nr
                w ./= norm(w)
            end
        end
        pairs[j] = (u, w)
    end
    pairs
end

# Generate `n_pairs` seeded unit canonical tangent pairs `(u_j, w_j)` in R^d (`d = 2N`)
# scaled by marker momentum weights `mw = m .* w` so that velocity perturbations `δv = δp / mw`
# remain O(ε) uniformly across markers whose weights span many orders of magnitude.
function _weight_scaled_tangent_pairs(::Type{T}, mw::AbstractVector, n_pairs::Int,
        seed::Int) where {T}
    n = length(mw)
    d = 2n
    all(x -> isfinite(x) && x != 0, mw) ||
        return _canonical_tangent_pairs(T, d, n_pairs, seed)
    mwT = abs.(T.(mw))
    rng = Xoshiro(seed)
    pairs = Vector{Tuple{Vector{T}, Vector{T}}}(undef, n_pairs)
    for j in 1:n_pairs
        r1 = _unit_randn(rng, T, n)
        if isodd(j)
            u = vcat(r1, zeros(T, n))
            wp = mwT .* r1
            nwp = norm(wp)
            wp ./= nwp > zero(T) ? nwp : one(T)
            w = vcat(zeros(T, n), wp)
        else
            r2 = _unit_randn(rng, T, n)
            up = mwT .* r2
            nup = norm(up)
            up ./= nup > zero(T) ? nup : one(T)
            wp = mwT .* r1
            nwp = norm(wp)
            wp ./= nwp > zero(T) ? nwp : one(T)
            u = vcat(r1, up)
            u ./= norm(u)
            w = vcat(-r2, wp)
            w ./= norm(w)
        end
        pairs[j] = (u, w)
    end
    pairs
end

# Evaluate `scale * ((fp - fm) / (2 ε))` into `out`, halving before subtraction only when
# `fp - fm` overflows so subnormal outputs keep accuracy while `ε` near `floatmax` stays finite.
function _central_diff_scaled!(out::AbstractVector{T}, fp::AbstractVector,
        fm::AbstractVector, εT::T, scale::T = one(T)) where {T}
    @inbounds for k in eachindex(out, fp, fm)
        fpk = T(fp[k])
        fmk = T(fm[k])
        diff = fpk - fmk
        deriv = isfinite(diff) ? (diff / εT) / T(2) :
                ((fpk / T(2)) - (fmk / T(2))) / εT
        out[k] = deriv * scale
    end
    out
end

function _matrix_free_defect_on_pairs(Φ, z::AbstractVector, pairs, ::Type{T},
        εT::T) where {T}
    d = length(z)
    zp = Vector{T}(undef, d)
    zm = Vector{T}(undef, d)
    Du = Vector{T}(undef, d)
    Dw = Vector{T}(undef, d)
    max_defect = zero(T)

    for (u, w) in pairs
        @. zp = z + εT * u
        @. zm = z - εT * u
        fp = Φ(zp)
        fm = Φ(zm)
        fp isa AbstractVector && fm isa AbstractVector || throw(DimensionMismatch(
            "matrix_free_symplecticity_defect: Φ must return an AbstractVector, got " *
            "$(typeof(fp)) and $(typeof(fm))"))
        Base.require_one_based_indexing(fp, fm)
        length(fp) == d && length(fm) == d || throw(DimensionMismatch(
            "matrix_free_symplecticity_defect: Φ returned lengths $(length(fp)) and " *
            "$(length(fm)), expected $d"))
        (all(isfinite, fp) && all(isfinite, fm)) || return T(NaN)
        _central_diff_scaled!(Du, fp, fm, εT)

        @. zp = z + εT * w
        @. zm = z - εT * w
        gp = Φ(zp)
        gm = Φ(zm)
        gp isa AbstractVector && gm isa AbstractVector || throw(DimensionMismatch(
            "matrix_free_symplecticity_defect: Φ must return an AbstractVector, got " *
            "$(typeof(gp)) and $(typeof(gm))"))
        Base.require_one_based_indexing(gp, gm)
        length(gp) == d && length(gm) == d || throw(DimensionMismatch(
            "matrix_free_symplecticity_defect: Φ returned lengths $(length(gp)) and " *
            "$(length(gm)), expected $d"))
        (all(isfinite, gp) && all(isfinite, gm)) || return T(NaN)
        _central_diff_scaled!(Dw, gp, gm, εT)

        ω0 = symplectic_2form(u, w)
        ω1 = symplectic_2form(Du, Dw)
        (isfinite(ω0) && isfinite(ω1)) || return T(NaN)
        denom = max(abs(ω0), norm(u) * norm(w))
        defect = abs(ω1 - ω0) / denom
        isfinite(defect) || return T(NaN)
        defect > max_defect && (max_defect = defect)
    end
    max_defect
end

"""
    matrix_free_symplecticity_defect(Φ, z; n_pairs = 4, ε = 1e-6, seed = 0)

Estimate the maximum normalised symplectic 2-form defect
`max_j |ω(DΦ u_j, DΦ w_j) − ω(u_j, w_j)| / max(|ω(u_j, w_j)|, ‖u_j‖₂ ‖w_j‖₂)`
of `Φ` at packed state `z = [x; p]` using central directional finite differences on `n_pairs`
seeded canonical tangent pairs without assembling a `2N × 2N` matrix. Returns `NaN` when `z` or
any perturbed evaluation of `Φ` contains non-finite values.
"""
function matrix_free_symplecticity_defect(Φ, z::AbstractVector; n_pairs::Integer = 4,
        ε::Real = 1e-6, seed::Integer = 0)
    Base.require_one_based_indexing(z)
    d = length(z)
    d > 0 || throw(ArgumentError("matrix_free_symplecticity_defect: z must be non-empty"))
    iseven(d) || throw(ArgumentError(
        "matrix_free_symplecticity_defect: z must have even length, got $d"))
    1 <= n_pairs <= typemax(Int) || throw(ArgumentError(
        "matrix_free_symplecticity_defect: n_pairs must be >= 1 and <= $(typemax(Int)), got $n_pairs"))
    isfinite(ε) && ε > 0 || throw(ArgumentError(
        "matrix_free_symplecticity_defect: ε must be finite and positive, got $ε"))
    0 <= seed <= typemax(Int) || throw(ArgumentError(
        "matrix_free_symplecticity_defect: seed must be >= 0 and <= $(typemax(Int)), got $seed"))

    T = float(promote_type(eltype(z), typeof(ε)))
    all(isfinite, z) || return T(NaN)
    pairs = _canonical_tangent_pairs(T, d, Int(n_pairs), Int(seed))
    _matrix_free_defect_on_pairs(Φ, z, pairs, T, T(ε))
end

# Hooks for open-loop frozen-parameter and closed-loop canonical maps of a remap method.
# Concrete remap families specialise these once their types are loaded.
_open_loop_canonical_map(::Any, ::Markers, ::Any) = nothing

function _closed_loop_canonical_map(method, before::Markers)
    N = length(before)
    v0 = copy(before.v)
    w0 = copy(before.w)
    mass = before.m
    return function (z::AbstractVector)
        x = z[1:N]
        p = z[(N + 1):(2N)]
        T = float(promote_type(eltype(x), eltype(p), eltype(v0), eltype(w0), typeof(mass)))
        v = Vector{T}(undef, N)
        @inbounds for a in 1:N
            mw = T(mass) * T(w0[a])
            v[a] = iszero(mw) ? T(v0[a]) : T(p[a]) / mw
        end
        mk = Markers(x, v, w0; m = mass)
        r = try
            remap(method, mk)
        catch e
            e isa _REMAP_FAILURES || rethrow()
            return fill(NaN, 2N)
        end
        length(r.markers) == N || return fill(NaN, 2N)
        pack(r.markers.x, momentum(r.markers))
    end
end

"""
    remap_symplecticity_defects(method, before, result; n_pairs = 4, ε = 1e-6, seed = 0)
        -> (; open_loop, closed_loop)

Measure both the frozen-parameter (`open_loop`) and end-to-end state-dependent (`closed_loop`)
symplecticity defects of `method` at the 1D-1V ensemble `before` with remap output `result`,
using weight-scaled canonical tangent pairs and central directional finite differences. For
methods with no distinct frozen-parameter canonical map (`GridResample`,
`ConservativeFEProjection`, `MomentMergeSplit`), `open_loop` equals `closed_loop`.
"""
function remap_symplecticity_defects(method, before::Markers, result;
        n_pairs::Integer = 4, ε::Real = 1e-6, seed::Integer = 0)
    before.x isa AbstractVector ||
        throw(ArgumentError("remap_symplecticity_defects acts on 1D-1V markers"))
    N = length(before)
    N >= 1 || throw(ArgumentError("remap_symplecticity_defects needs at least one marker"))
    1 <= n_pairs <= typemax(Int) || throw(ArgumentError(
        "remap_symplecticity_defects: n_pairs must be >= 1 and <= $(typemax(Int)), got $n_pairs"))
    isfinite(ε) && ε > 0 || throw(ArgumentError(
        "remap_symplecticity_defects: ε must be finite and positive, got $ε"))
    0 <= seed <= typemax(Int) || throw(ArgumentError(
        "remap_symplecticity_defects: seed must be >= 0 and <= $(typemax(Int)), got $seed"))
    length(result.markers) == N || return (; open_loop = NaN, closed_loop = NaN)

    z0 = pack(before.x, momentum(before))
    T = float(promote_type(eltype(z0), typeof(ε)))
    all(isfinite, z0) || return (; open_loop = T(NaN), closed_loop = T(NaN))
    mw = before.m .* before.w
    pairs = _weight_scaled_tangent_pairs(T, mw, Int(n_pairs), Int(seed))
    εT = T(ε)
    Φ_closed = _closed_loop_canonical_map(method, before)
    closed_loop = _matrix_free_defect_on_pairs(Φ_closed, z0, pairs, T, εT)
    Φ_open = _open_loop_canonical_map(method, before, result)
    open_loop = Φ_open === nothing ? closed_loop :
                _matrix_free_defect_on_pairs(Φ_open, z0, pairs, T, εT)
    (; open_loop, closed_loop)
end

export pack, unpack, canonical_J, symplecticity_defect, fd_jacobian
export presymplectic_matrix, pullback_residual
