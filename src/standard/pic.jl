# The downstream family P of the standard test set: self-consistent Vlasov–Poisson runs of
# VlasovMethods' particle model with a remap every R steps. P1, P3 and the constructions need no
# VlasovMethods; P2 and the runners are methods of the extension ParticleRemappingVlasovMethodsExt.

"""
    two_stream_case(; N = 900, loader = :lattice, seed = 0, V = 6.0)

The case P1 of family `:P1`, the two-stream instability of VlasovMethods' reference: the density
`f₀(x, v) = (1 + α cos(k x)) v² e^{−v²/2}/√(2π)`, `α = 10⁻³`, `k = 0.5`, on `[0, L)`,
`L = 4π`, in case coordinates, so that the case's density at `x` is `f₀(x + L/2, v)`, on the box
`V`, with mass `1` and the experiment `:wave`. The markers are truncated at `|v| ≤ VL = 5`: the
represented density is `f₀(x + L/2, v)` for `|v| ≤ VL` and zero beyond, the positive density
`f₀(x + L/2, v)` on the whole box.

With `loader = :lattice`, the markers are the `n × n` cell centres
`(−L/2 + (i − ½) dx, −VL + (j − ½) dv)`, `n = √N`, `dx = L/n`, `dv = 2VL/n`, `i` outer, `j`
inner, with the weights `c f₀(x + L/2, v) dx dv` and `c` such that `Σ w = L`, the normalisation of
the model, whose plasma frequency is `1`. With `loader = :sample`, `N` markers of weight `L/N`
are drawn with `Xoshiro(seed)`: per attempt `x = −L/2 + L rand(rng)`, rejected when
`(1 + α) rand(rng) > 1 + α cos(k (x + L/2))`, then `s = √(r₁² + r₂² + r₃²)` from three
`randn(rng)` (`v² e^{−v²/2}/√(2π)` is the density of `±χ₃`), rejected when `s > VL` (the attempt
starts again), then `v = −s` when `rand(rng) < 0.5` and `v = s` otherwise. The sample is the noisy
loader of the family: its charge noise, of the order of `1/√N`, lies far above `α`.

`parameters` holds the run of [`run_pic`](@ref): `cells = 16` and `degree = 3` of the potential,
the step `dt = 0.1`, `steps = 400`, the fit `window = (10.0, 25.0)` and the reference `rate`,
VlasovMethods' `TWO_STREAM_RATE = 0.2592499317`.

An `ArgumentError` refuses a loader other than `:lattice` and `:sample`, a lattice `N` that is
no square `n²` with `n ≥ 2` and a lattice seed other than `0`, a sample `N < 1` and a negative
sample seed; [`StandardCase`](@ref) refuses a box `V` that does not hold every marker. An odd `n`
puts its middle row on `v = 0`, where `f₀ = 0`: those `n` markers have weight `0` and stay.
"""
function two_stream_case(; N::Integer = 900, loader::Symbol = :lattice, seed::Integer = 0,
        V::Real = 6.0)
    L, VL, α, k = 4π, 5.0, 1e-3, 0.5
    function f0(x, v)
        e = exp(-v^2 / 2)
        iszero(e) && return zero(promote_type(Float64, typeof(x), typeof(e)))
        (1 + α * cos(k * (x + L / 2))) * v^2 * e / sqrt(2π)
    end
    markers = if loader === :lattice
        n = _lattice_side(N)
        # A single cell has its centre at v = 0, where f₀ = 0, so no c gives Σ w = L.
        (n === nothing || n < 2) && throw(ArgumentError(
            "two_stream_case :lattice needs N = n^2 with n >= 2, got N = $N"))
        seed == 0 || throw(ArgumentError(
            "two_stream_case :lattice is deterministic; its only seed is 0, got seed = $seed"))
        x, v = _cell_centres(L, VL, n)
        raw = f0.(x, v) .* (L / n * (2VL / n))
        Markers(x, v, raw .* (L / sum(raw)); m = 1.0)
    elseif loader === :sample
        N >= 1 && seed >= 0 || throw(ArgumentError(
            "two_stream_case :sample needs N >= 1 and a seed >= 0, got N = $N, seed = $seed"))
        _two_stream_sample(N, seed, L, VL, α, k)
    else
        throw(ArgumentError("two_stream_case needs loader :lattice or :sample, got :$loader"))
    end
    represented(x, v) = abs(v) <= VL ? f0(x, v) : 0.0
    parameters = (; N, loader, seed, V = Float64(V), VL, α, k, cells = 16, degree = 3,
        dt = 0.1, steps = 400, window = (10.0, 25.0), rate = 0.2592499317)
    StandardCase(:P1, parameters, markers, L, V, represented, f0, :wave)
end

# N markers of weight L/N of the truncated two-stream density, drawn with Xoshiro(seed).
function _two_stream_sample(N, seed, L, VL, α, k)
    rng = Xoshiro(seed)
    x, v = Float64[], Float64[]
    while length(x) < N
        xa = -L / 2 + L * rand(rng)
        (1 + α) * rand(rng) > 1 + α * cos(k * (xa + L / 2)) && continue
        s = sqrt(randn(rng)^2 + randn(rng)^2 + randn(rng)^2)
        s > VL && continue
        push!(x, xa)
        push!(v, rand(rng) < 0.5 ? -s : s)
    end
    Markers(x, v, fill(L / N, N); m = 1.0)
end

"""
    bump_on_tail_case(; N = 10_000, seed = 1234, V = 8.0)

The case P2 of family `:P2`, the bump-on-tail run of VlasovMethods' scripts: the markers of
VlasovMethods' own draw, `Random.seed!(seed)` and
`initialize!(ParticleDistribution(1, 1, N), BumpOnTail(κ = 0.3))`, with their positions moved
into the case's box by `mod(x, L) − L/2`, on `L = 2π/0.3` and the box `V`, with mass `1` and the
experiment `:wave`. The state of the default generator is saved before the draw and restored
after it, so the caller's stream does not change. The one density in both fields is `f(x + L/2,
v)`, `f = (1 − ε cos κx) ((1 − α) e^{−v²/2} + (α/σ) e^{−(v − v₀)²/(2σ²)})/√(2π)` of
`BumpOnTail`, `ε = 0.03`, `κ = 0.3`, `α = 0.1`, `σ = 0.5`, `v₀ = 4.5`.

`parameters` holds the run of [`run_pic`](@ref): `cells = 16` and `degree = 3` of the potential,
the step `dt = 0.1`, `steps = 250`, the fit `window = (5.0, 17.5)`, and `rate = nothing`: P2 has
no reference rate. An `ArgumentError` refuses `N < 1`, `N > typemax(Int)` and a negative seed; [`StandardCase`](@ref)
refuses a box `V` that does not hold every marker.

Needs `using VlasovMethods`, which loads the extension `ParticleRemappingVlasovMethodsExt`.
"""
function bump_on_tail_case end

"""
    run_pic(case::StandardCase; steps = case.parameters.steps, variant = :positive)
    run_pic(method::AbstractRemap, case::StandardCase; R, steps = case.parameters.steps,
            variant = :positive, label = string(nameof(typeof(method))))
    run_pic(key::Symbol, case::StandardCase; R, steps = case.parameters.steps,
            variant = :positive)

March the markers of a case of the family `:P1` or `:P2` by VlasovMethods' leapfrog
(`full_leapfrog_step!` over the `PoissonField` of `PeriodicBasisSpline((0, L), degree + 1,
cells)`, positions `x + L/2` on `[0, L)`, the step `dt` and the kick time `(k − ½) dt` of step
`k`), and return one row, a `NamedTuple`. The field energy `W[k + 1]` is that of a fresh deposit
of the state after step `k` (`W[1]` of the initial markers), and `rate` is half the
least-squares slope of `log W` over the times in `parameters.window`, since the field energy
grows as `e^{2γt}`; `nothing` when the history ends before the window does.

With a `method`, the run without remaps of the same case runs first (the reference), then the
march again, and after every step `k` with `k % R == 0` the state is remapped: the markers
`before` (positions wrapped into the case's box) go to `remap(method, before)`, and the
positions, velocities and weights of the result go back into the march, which carries nothing
else across the remap; `W[k + 1]` is then the field energy of the remapped state. The method of
`key` is [`pic_method`](@ref)`(key, case)`, with the label `string(key)`.

The row has the fields `label` (`"none"` without remaps), `family`, `parameters`, `N` (the
markers of the case), `R`, `steps`, `variant`, `status` (`:success` or `:failure`),
`error_class` and `error_message` (the class and the message of a failure), `failed_at` (its
step), `t` (`t[k + 1] = k dt`), `W`, `rate`, `W_reference` and
`rate_reference` (of the reference), `charge_noise` ([`case_charge_noise`](@ref) of the initial
markers and `variant`), `charge_deviation` (`‖M_k − M_k^ref‖₂ / ‖M_k^ref‖₂` of the grid charge
`M` on `PeriodicGrid(L, 16)` of the state after step `k` and `M^ref` of the reference, `NaN`
past the last step of a reference that failed), `max_v` (the largest `|v|` after every push
and every remap), `remaps`, `time_push` and `time_remap`
(the seconds of all steps and of all remaps), `julia`, `package` and `vlasovmethods` (the
versions). Without remaps `R`, `W_reference`, `rate_reference` and `charge_deviation` are
`nothing` and `remaps` is empty. `remaps` holds one `(; step, time, W_before, W_after,
outside_push, outside, conservation, weights, info)` per remap: the field energies before and
after it, [`case_outside`](@ref) of the markers before the remap and after it,
[`case_conservation`](@ref), [`case_weights`](@ref) of the markers after it, the seconds `time`
of the remap and its own `info`.

The row classifies nothing beyond the status: markers outside the box after a push or a remap
are counted and the run goes on. A remap that throws a `DomainError`, an `ArgumentError`, a
`SingularException` or a `LAPACKException`, a remap result with a non-finite position, velocity
or weight (`"NonFiniteResult"`) and a field energy that is not finite after a step
(`"NonFiniteField"`) are failures: the run stops, and `t`, `W` and `charge_deviation` hold the
states up to that step (the state before a failed remap), `remaps` the remaps that succeeded.
Every other exception is rethrown. An `ArgumentError` refuses, before any step, a case of
another family, `steps < 1` and an `R` outside `1 ≤ R ≤ steps`.

Needs `using VlasovMethods`, which loads the extension `ParticleRemappingVlasovMethodsExt`.
"""
function run_pic end

"""
    PIC_METHODS

The keys of the constructions that [`pic_method`](@ref) builds for a remap in the middle of a
particle-in-cell run: `:projection`, `:nonseparable`, `:spline`, `:gauge`, `:sliced` and
`:grid_lumped`. The transport and `:grid_exact` need the exact density, which a run knows only
at `t = 0`.
"""
const PIC_METHODS = (:projection, :nonseparable, :spline, :gauge, :sliced, :grid_lumped)

"""
    pic_method(key, case::StandardCase)

The method of the construction `key` (one of [`PIC_METHODS`](@ref)) for a remap in the middle of
a run of `case`, where the exact density is no longer known. For `:spline`, `:gauge`, `:sliced`
and `:grid_lumped`, [`case_method`](@ref)`(key, case)`, which reads no density for them; the
sliced map's target box is therefore the largest `|v|` of the case's markers at `t = 0`, not at
the remap. For `:projection` and `:nonseparable`, the parameters of
[`standard_method`](@ref)`(key, :wave)` with the box of the case, `L = case.L` and `V = case.V`,
the target marker density with `target_exponent = 0.25` as in [`case_method`](@ref), and
`density = nothing`, the projection of the markers' own density, inside a
[`ShiftedRemap`](@ref) by `L/2`. An `ArgumentError` refuses
`:transport` and `:grid_exact` and every other key.
"""
function pic_method(key::Symbol, case::StandardCase)
    L = case.L
    if key === :projection
        ShiftedRemap(
            KickDriftRemap(; L, V = case.V, projection = HatProjection(16, 17), maxit = 20,
                target_exponent = 0.25),
            L / 2, L)
    elseif key === :nonseparable
        ShiftedRemap(
            NonSeparableRemap(; L, V = case.V, nξ = 6, nv = 7, nℓ = 3,
                projection = HatProjection(16, 17), maxit = 5, target_exponent = 0.25),
            L / 2, L)
    elseif key in PIC_METHODS
        case_method(key, case)
    elseif key in (:transport, :grid_exact)
        throw(ArgumentError(
            "pic_method(:$key) needs the exact density, which a particle-in-cell run knows " *
            "only at t = 0; the keys are $PIC_METHODS"))
    else
        throw(ArgumentError("unknown construction :$key; the keys are $PIC_METHODS"))
    end
end

export two_stream_case, bump_on_tail_case, run_pic, PIC_METHODS, pic_method

"""
    MomentMergeSplit(; L, V, nx = 16, nv = 8, max_per_cell = 2)

A non-symplectic, cell-local moment-preserving merging and splitting baseline on
`[−L/2, L/2) × [−V, V]`.

`remap(method, mk)` partitions markers inside `|v| ≤ V` spatially using `cellof(PeriodicGrid(L, nx), x)`
on `[0, L)` and uniformly into `nv` velocity bins on `[−V, V]`, leaving markers with `|v| > V`
untouched. In each phase-space cell with `n_c > max_per_cell` markers, the `n_c` markers are merged
into two positive-weight markers at the cell's weighted mean position `x̄` (in local cell coordinates
of `PeriodicGrid(L, nx)`, wrapped back into `[−L/2, L/2)`). Their velocities `(v_1, v_2)` and weights
`(w_1, w_2)` preserve total weight, total momentum, and kinetic energy to round-off while keeping
`v_1, v_2 ∈ [v_min, v_max] ⊆ [−V, V]` via the Bhatia–Davis asymmetric bound when `v̄ ± σ` would leave
`[v_min, v_max]`.

To restore the exact marker count `length(after) == length(mk)`, the currently heaviest in-box
marker (tie-broken by smallest index) is split `ΔN = Σ (n_c − 2)` times into two equal-weight
daughters at `x_0L ± δ` staying strictly inside `[x_lo, prevfloat(x_hi)]` of its
`PeriodicGrid(L, nx)` cell, preserving total weight, momentum, kinetic energy, and linear-hat grid
charge on `PeriodicGrid(L, nx)` to round-off.

`info` holds `(; merged_cells, merged_markers, split_markers, max_cell_count_before)`. An
`ArgumentError` refuses non-positive or non-finite `L` or `V`, `nx < 1`, `nv < 1`,
`nx * nv` overflowing `Int`, `max_per_cell < 2`, `d × N` markers, empty `mk`, or non-finite
coordinates/weights; a `DomainError` refuses non-positive weights.
"""
struct MomentMergeSplit{T <: Real} <: AbstractRemap
    L::T
    V::T
    nx::Int
    nv::Int
    max_per_cell::Int

    function MomentMergeSplit(L::T, V::T, nx::Int, nv::Int,
            max_per_cell::Int) where {T <: Real}
        isfinite(L) && L > zero(T) ||
            throw(ArgumentError("MomentMergeSplit needs finite L > 0, got L = $L"))
        isfinite(V) && V > zero(T) ||
            throw(ArgumentError("MomentMergeSplit needs finite V > 0, got V = $V"))
        nx >= 1 || throw(ArgumentError("MomentMergeSplit needs nx >= 1, got nx = $nx"))
        nv >= 1 || throw(ArgumentError("MomentMergeSplit needs nv >= 1, got nv = $nv"))
        max_per_cell >= 2 || throw(ArgumentError(
            "MomentMergeSplit needs max_per_cell >= 2, got max_per_cell = $max_per_cell"))
        _, ovf = Base.Checked.mul_with_overflow(nx, nv)
        ovf && throw(ArgumentError(
            "MomentMergeSplit grid size nx * nv overflows Int, got nx = $nx, nv = $nv"))
        new{T}(L, V, nx, nv, max_per_cell)
    end
end

function MomentMergeSplit(; L::Real, V::Real, nx::Integer = 16, nv::Integer = 8,
        max_per_cell::Integer = 2)
    Lf, Vf = promote(float(L), float(V))
    MomentMergeSplit(Lf, Vf, Int(nx), Int(nv), Int(max_per_cell))
end

# Wrap u ∈ [0, L] into [−L/2, L/2) without adding L/2 (avoiding overflow near floatmax and
# precision loss near u = 0).
function _wrap_0L_to_box(u::T, L::T, hL::T) where {T <: Real}
    u >= hL ? max(-hL, u - L) : u
end

# Exact 2-point velocity/weight pair matching (W_c, v̄, σ²) inside [v_min, v_max] using the
# Bhatia–Davis inequality σ² ≤ (v̄ − v_min)(v_max − v̄).
function _bhatia_davis_pair(W_c::T, v_bar::T, σ::T, v_min::T, v_max::T) where {T <: Real}
    half = T(0.5)
    v_c = clamp(v_bar, v_min, v_max)
    if σ <= zero(T) || v_c <= v_min || v_c >= v_max
        return (v_c, v_c, W_c * half, W_c * half)
    end
    if v_c - σ >= v_min && v_c + σ <= v_max
        return (v_c - σ, v_c + σ, W_c * half, W_c * half)
    elseif v_c + σ > v_max
        Δ_hi = v_max - v_c
        Δ_lo = min(v_c - v_min, (σ / Δ_hi) * σ)
        v1 = max(v_min, v_c - Δ_lo)
        v2 = v_max
        Δ_lo = v_c - v1
        span = Δ_hi + Δ_lo
        if Δ_lo <= zero(T) || span <= zero(T)
            return (v_c, v_c, W_c * half, W_c * half)
        end
        w1 = W_c * (Δ_hi / span)
        w2 = W_c * (Δ_lo / span)
        return (v1, v2, w1, w2)
    else
        Δ_lo = v_c - v_min
        Δ_hi = min(v_max - v_c, (σ / Δ_lo) * σ)
        v1 = v_min
        v2 = min(v_max, v_c + Δ_hi)
        Δ_hi = v2 - v_c
        span = Δ_lo + Δ_hi
        if Δ_hi <= zero(T) || span <= zero(T)
            return (v_c, v_c, W_c * half, W_c * half)
        end
        w1 = W_c * (Δ_hi / span)
        w2 = W_c * (Δ_lo / span)
        return (v1, v2, w1, w2)
    end
end

function remap(method::MomentMergeSplit, mk::Markers)
    mk.x isa AbstractVector ||
        throw(ArgumentError("MomentMergeSplit acts on 1D-1V markers"))
    Base.require_one_based_indexing(mk.x, mk.v, mk.w)
    N = length(mk)
    N >= 1 || throw(ArgumentError("MomentMergeSplit needs at least one marker"))
    all(isfinite, mk.x) && all(isfinite, mk.v) && all(isfinite, mk.w) ||
        throw(ArgumentError(
            "MomentMergeSplit needs finite marker positions, velocities and weights"))
    all(>(0), mk.w) || throw(DomainError(minimum(mk.w),
        "MomentMergeSplit needs positive marker weights"))

    T = float(promote_type(typeof(method.L), typeof(method.V), eltype(mk.x), eltype(mk.v),
        eltype(mk.w), typeof(mk.m)))
    L = T(method.L)
    hL = L / T(2)
    V = T(method.V)
    nx, nv, max_per_cell = method.nx, method.nv, method.max_per_cell
    g = PeriodicGrid(L, nx)
    dx = g.Δx

    cells = [Int[] for _ in 1:(nx * nv)]
    out_indices = Int[]
    for a in 1:N
        va = T(mk.v[a])
        if abs(va) <= V
            ix = cellof(g, T(mk.x[a]))
            frac = (va / V + one(T)) * T(0.5)
            iv = frac >= one(T) ? nv : clamp(floor(Int, frac * T(nv)) + 1, 1, nv)
            push!(cells[(ix - 1) * nv + iv], a)
        else
            push!(out_indices, a)
        end
    end

    in_x = Vector{T}()
    in_v = Vector{T}()
    in_w = Vector{T}()
    sizehint!(in_x, N - length(out_indices))
    sizehint!(in_v, N - length(out_indices))
    sizehint!(in_w, N - length(out_indices))

    merged_cells = 0
    merged_markers = 0
    delta_N = 0
    max_cell_count_before = 0
    s_x = ldexp(one(T), exponent(L))

    for cell in cells
        n_c = length(cell)
        n_c > max_cell_count_before && (max_cell_count_before = n_c)
        n_c == 0 && continue
        if n_c <= max_per_cell
            for a in cell
                push!(in_x, T(mk.x[a]))
                push!(in_v, T(mk.v[a]))
                push!(in_w, T(mk.w[a]))
            end
        else
            merged_cells += 1
            merged_markers += n_c
            delta_N += n_c - 2
            w_max = zero(T)
            v_abs_max = zero(T)
            v_min = T(mk.v[cell[1]])
            v_max = v_min
            for a in cell
                wa = T(mk.w[a])
                va = T(mk.v[a])
                wa > w_max && (w_max = wa)
                av = abs(va)
                av > v_abs_max && (v_abs_max = av)
                va < v_min && (v_min = va)
                va > v_max && (v_max = va)
            end
            # Power-of-two scaling avoids overflow and underflow with zero rounding error.
            s_w = ldexp(one(T), exponent(w_max))
            s_v = v_abs_max > zero(T) ? ldexp(one(T), exponent(v_abs_max)) : one(T)

            W_c_s = zero(T)
            sum_u_s = zero(T)
            sum_v_s = zero(T)
            for a in cell
                wa_s = T(mk.w[a]) / s_w
                ua_s = mod(T(mk.x[a]), L) / s_x
                va_s = T(mk.v[a]) / s_v
                W_c_s += wa_s
                sum_u_s += wa_s * ua_s
                sum_v_s += wa_s * va_s
            end
            u_bar = clamp((sum_u_s / W_c_s) * s_x, zero(T), L)
            v_bar_s = sum_v_s / W_c_s
            v_min_s = v_min / s_v
            v_max_s = v_max / s_v

            var_s = zero(T)
            for a in cell
                wa_s = T(mk.w[a]) / s_w
                diff_s = T(mk.v[a]) / s_v - v_bar_s
                var_s += wa_s * diff_s * diff_s
            end
            σ_s = sqrt(var_s / W_c_s)

            v1_s, v2_s, w1_s, w2_s = _bhatia_davis_pair(W_c_s, v_bar_s, σ_s, v_min_s,
                v_max_s)
            v1 = v1_s * s_v
            v2 = v2_s * s_v
            w1 = w1_s * s_w
            w2 = w2_s * s_w
            if !(w1 > zero(T) && w2 > zero(T))
                v1 = clamp(v_bar_s, v_min_s, v_max_s) * s_v
                v2 = v1
                w1 = (W_c_s * T(0.5)) * s_w
                w2 = w1
            end
            x_m = _wrap_0L_to_box(u_bar, L, hL)
            push!(in_x, x_m, x_m)
            push!(in_v, v1, v2)
            push!(in_w, w1, w2)
        end
    end

    # Iteratively and deterministically split the heaviest in-box marker ΔN times.
    split_markers = 0
    eighth_dx = dx / T(8)
    for _ in 1:delta_N
        idx = argmax(in_w)
        u = mod(in_x[idx], L)
        ix = cellof(g, u)
        x_lo = T(ix - 1) * dx
        x_hi = ix == nx ? L : T(ix) * dx
        x_hi_in = prevfloat(x_hi)
        δ = min(eighth_dx, max(zero(T), u - x_lo), max(zero(T), x_hi_in - u))
        x_left = _wrap_0L_to_box(u - δ, L, hL)
        x_right = _wrap_0L_to_box(u + δ, L, hL)
        if δ > zero(T) && (cellof(g, x_left) != ix || cellof(g, x_right) != ix)
            δ = δ / T(2)
            x_left = _wrap_0L_to_box(u - δ, L, hL)
            x_right = _wrap_0L_to_box(u + δ, L, hL)
            if cellof(g, x_left) != ix || cellof(g, x_right) != ix
                δ = zero(T)
                x_left = _wrap_0L_to_box(u, L, hL)
                x_right = x_left
            end
        end
        w_half = in_w[idx] / T(2)
        v_keep = in_v[idx]
        in_x[idx] = x_left
        in_w[idx] = w_half
        push!(in_x, x_right)
        push!(in_v, v_keep)
        push!(in_w, w_half)
        split_markers += 1
    end

    for a in out_indices
        push!(in_x, T(mk.x[a]))
        push!(in_v, T(mk.v[a]))
        push!(in_w, T(mk.w[a]))
    end

    after = Markers(in_x, in_v, in_w, T(mk.m))
    info = (; merged_cells, merged_markers, split_markers, max_cell_count_before)
    RemapResult(after, info)
end

"""
    landau_damping_case(; N = 900, α = 0.5, k = 0.5, loader = :lattice, seed = 0, V = 6.0)

The case P3 of family `:P3`, nonlinear Landau damping on `[−L/2, L/2) × [−V, V]` with
`L = 2π / k`: the density `f₀(x, v) = (1 + α cos(k (x + L/2))) e^{−v²/2} / √(2π)`, truncated at
`|v| ≤ VL = 5.0` and normalised to `Σ w = L`, with mass `1` and the experiment `:wave`.

With `loader = :lattice`, the markers are the `n × n` cell centres of `[−L/2, L/2) × [−VL, VL]`
(`n = √N`, `n ≥ 2`, `seed == 0`) weighted by `c f₀(x, v) dx dv` with `Σ w = L`. With
`loader = :sample`, `N` equal-weight markers (`w = L / N`) are drawn by rejection with
`Xoshiro(seed)`.

`parameters` holds the long-time run settings of [`run_long_pic`](@ref): `cells = 16`,
`degree = 3`, `dt = 0.1`, `steps = 2500`, `window = (0.0, 20.0)` and `rate = nothing`.

An `ArgumentError` refuses `k ≤ 0` or non-finite `k`, `|α| ≥ 1` or non-finite `α`, a loader other
than `:lattice` or `:sample`, a lattice `N` that is no square `n²` with `n ≥ 2` or `seed != 0`, and
a sample `N < 1` or `seed < 0`. [`StandardCase`](@ref) refuses a box `V` that does not hold every
marker.
"""
function landau_damping_case(; N::Integer = 900, α::Real = 0.5, k::Real = 0.5,
        loader::Symbol = :lattice, seed::Integer = 0, V::Real = 6.0)
    αf, kf = Float64(α), Float64(k)
    isfinite(kf) && kf > 0 ||
        throw(ArgumentError("landau_damping_case needs finite k > 0, got k = $k"))
    isfinite(αf) && abs(αf) < 1 || throw(ArgumentError(
        "landau_damping_case needs finite α with |α| < 1, got α = $α"))
    L = 2π / kf
    VL = 5.0
    f0(x, v) = (1 + αf * cos(kf * (x + L / 2))) * exp(-v^2 / 2) / sqrt(2π)
    markers = if loader === :lattice
        n = _lattice_side(N)
        (n === nothing || n < 2) && throw(ArgumentError(
            "landau_damping_case :lattice needs N = n^2 with n >= 2, got N = $N"))
        seed == 0 || throw(ArgumentError(
            "landau_damping_case :lattice is deterministic; its only seed is 0, got seed = $seed"))
        x, v = _cell_centres(L, VL, n)
        raw = f0.(x, v) .* (L / n * (2VL / n))
        Markers(x, v, raw .* (L / sum(raw)); m = 1.0)
    elseif loader === :sample
        N >= 1 && seed >= 0 || throw(ArgumentError(
            "landau_damping_case :sample needs N >= 1 and a seed >= 0, got N = $N, seed = $seed"))
        _landau_sample(N, seed, L, VL, αf, kf)
    else
        throw(ArgumentError(
            "landau_damping_case needs loader :lattice or :sample, got :$loader"))
    end
    represented(x, v) = abs(v) <= VL ? f0(x, v) : 0.0
    parameters = (; N, loader, seed, V = Float64(V), VL, α = αf, k = kf, cells = 16,
        degree = 3, dt = 0.1, steps = 2500, window = (0.0, 20.0), rate = nothing)
    StandardCase(:P3, parameters, markers, L, V, represented, f0, :wave)
end

# N markers of weight L/N of the truncated Landau damping density, drawn with Xoshiro(seed).
function _landau_sample(N, seed, L, VL, α, k)
    rng = Xoshiro(seed)
    x, v = Float64[], Float64[]
    cap = 1 + abs(α)
    while length(x) < N
        xa = -L / 2 + L * rand(rng)
        cap * rand(rng) > 1 + α * cos(k * (xa + L / 2)) && continue
        va = randn(rng)
        abs(va) > VL && continue
        push!(x, xa)
        push!(v, va)
    end
    Markers(x, v, fill(L / N, N); m = 1.0)
end

"""
    LONG_PIC_METHODS

The keys of the constructions that [`long_pic_method`](@ref) builds for long-time self-consistent
particle-in-cell runs: `:projection`, `:nonseparable`, `:gauge`, `:sliced`, `:grid_lumped` and
`:moment_merge_split`.
"""
const LONG_PIC_METHODS = (:projection, :nonseparable, :gauge, :sliced, :grid_lumped,
    :moment_merge_split)

"""
    long_pic_method(key, case::StandardCase)

The method of the construction `key` (one of [`LONG_PIC_METHODS`](@ref)) for a long-time
self-consistent particle-in-cell run of `case`. Delegates `:projection`, `:nonseparable`, `:gauge`,
`:sliced` and `:grid_lumped` to [`pic_method`](@ref), and returns
`MomentMergeSplit(; L = case.L, V = case.V, nx = cells, nv = 8, max_per_cell = 2)` for
`:moment_merge_split`. An `ArgumentError` refuses any other key.
"""
function long_pic_method(key::Symbol, case::StandardCase)
    if key === :moment_merge_split
        nx = get(case.parameters, :cells, _case_nodes(case))
        MomentMergeSplit(; L = case.L, V = case.V, nx, nv = 8, max_per_cell = 2)
    elseif key in LONG_PIC_METHODS
        pic_method(key, case)
    else
        throw(ArgumentError(
            "unknown long PIC construction :$key; the keys are $LONG_PIC_METHODS"))
    end
end

"""
    run_long_pic(case::StandardCase; steps = case.parameters.steps, sample_every = 10, n_modes = 4)
    run_long_pic(method::AbstractRemap, case::StandardCase; R, steps = case.parameters.steps,
                 sample_every = 10, n_modes = 4, label = string(nameof(typeof(method))))
    run_long_pic(key::Symbol, case::StandardCase; R, steps = case.parameters.steps,
                 sample_every = 10, n_modes = 4)

Long-time self-consistent Vlasov–Poisson driver for a case of family `:P1`, `:P2` or `:P3`,
marching with VlasovMethods' `full_leapfrog_step!` and `PoissonField` and remapping every `R` steps
when a method or key of [`LONG_PIC_METHODS`](@ref) is supplied.

Returns a `NamedTuple` holding the sampled histories `t`, field energy `W`, kinetic energy `K`,
total energy `E = K + W`, total momentum `P`, relative energy drift
`energy_drift = |E(t) − E(0)| / max(|E(0)|, eps())` (`max_energy_drift`, `final_energy_drift`),
momentum drift `momentum_drift = |P(t) − P(0)|` (`max_momentum_drift`, `final_momentum_drift`),
spatial Fourier mode spectrum `mode_spectrum` (`length(t) × n_modes` matrix of
`|L⁻¹ Σ_a w_a exp(−i m (2π / L) x_a)|` for `m = 1:n_modes`), `saturation = (; W_max, t_max,
W_late_mean, W_late_std)` with late statistics over `t ≥ t[end] / 2`, per-remap diagnostics
`remaps`, status and failure metadata (`status`, `error_class`, `error_message`, `failed_at`),
`max_v`, `time_push`, `time_remap`, and versions (`julia`, `package`, `vlasovmethods`).

An `ArgumentError` refuses cases outside `(:P1, :P2, :P3)`, `steps < 1`, `sample_every < 1`,
`n_modes < 1`, or `R` outside `1 ≤ R ≤ steps`.

Needs `using VlasovMethods`, which loads the extension `ParticleRemappingVlasovMethodsExt`.
"""
function run_long_pic end

export MomentMergeSplit, landau_damping_case, LONG_PIC_METHODS, long_pic_method,
       run_long_pic
