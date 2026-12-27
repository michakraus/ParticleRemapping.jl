# The lumped projection onto hat functions and the density-interpolation targets.

using ParticleRemapping
using LinearAlgebra
using Random
using Test

Random.seed!(20261123)

@testset "Lumped projection and targets" begin
    hp = HatProjection(32, 33)
    @test hp.hs == 1 / 32 && hp.hr == 2 / 32

    @testset "partition of unity and normalisation" begin
        s, r = rand(500), 2 .* rand(500) .- 1
        q = rand(500)
        g = lumped_projection(hp, s, r, q)
        @test all(>=(0), g)
        # ∫ g_h = Σ q_k: the hat of node (i, j) has the integral hs hr (half at the clamped ends)
        vol = [hp.hs * hp.hr * ((j == 1 || j == hp.nV) ? 0.5 : 1.0)
               for i in 1:(hp.nX),
        j in 1:(hp.nV)]
        @test sum(g .* vol) ≈ sum(q) rtol = 8eps() * 500
        # interpolation reproduces the nodal values and a bilinear function
        f(s, r) = 0.3 + 0.2 * r
        G = [f((i - 1) * hp.hs, -1 + (j - 1) * hp.hr) for i in 1:(hp.nX), j in 1:(hp.nV)]
        @test hat_interpolate(hp, G, 0.2, 0.37) ≈ f(0.2, 0.37) rtol = 8eps()
        @test hat_interpolate(hp, G, 1.2, 0.37) ≈ f(0.2, 0.37) rtol = 8eps()   # periodic in s
    end

    @testset "Laplacian" begin
        A = moser_laplacian(hp)
        # constants span the null space: periodic in s, Neumann in r
        @test norm(A * ones(size(A, 1))) < 1e-9 * norm(A)
        @test rank(A) == size(A, 1) - 1
    end

    @testset "targets equidistribute the markers" begin
        prob = hole_filling_problem(; hole_x = π / 2)
        tg = projection_targets(hp, prob.x0, prob.v0, prob.w0; prob.L, prob.V,
            density = (xs, vs) -> prob.density.(xs, vs))
        @test sum(tg.w) ≈ sum(prob.w0) rtol = 8eps() * prob.N   # the total weight is exact
        @test all(abs.(tg.v) .<= prob.V)
        # the density deviation drops, and the hole of the markers is closed by the targets
        @test density_discrepancy(hp, tg.x, tg.v; prob.L, prob.V) <
              density_discrepancy(hp, prob.x0, prob.v0; prob.L, prob.V)
        @test hole_fill(prob.hole, tg.x, tg.v; prob.volume) > 0.8
        @test hole_fill(prob.hole, prob.x0, prob.v0; prob.volume) == 0
        # the target weights are c f at the targets with c ≈ |Ω| / N
        c = tg.w ./ prob.density.(tg.x, tg.v)
        @test maximum(c) ≈ minimum(c) rtol = 8eps()
        @test c[1] ≈ prob.volume / prob.N rtol = 0.02
        # the flow history starts at the markers and ends at the targets
        hist = moser_flow_history(prob; projection = hp)
        @test length(hist) == 41
        @test hist[1].markers.x ≈ prob.x0 rtol = 8eps()
        @test hist[1].markers.v ≈ prob.v0 rtol = 8eps()
        @test hist[end].markers.x ≈ tg.x rtol = 8eps()
        @test hist[end].markers.v ≈ tg.v rtol = 8eps()
        @test all(h.markers.w == prob.w0 for h in hist)
        @test hist[end].label == "density-interpolation flow, t = 1.0"
        # without a density the weights come from the lumped projection f_h
        wp = projection_target_weights(hp, prob.x0, prob.v0, prob.w0, tg.x, tg.v; prob.L,
            prob.V)
        @test sum(wp) ≈ sum(prob.w0) rtol = 8eps() * prob.N
        @test maximum(abs, wp ./ tg.w .- 1) > 0.1   # the lumped projection has a large error
    end
end

# The markers of `wave_case(; N = 144, T, seed)` on V = 3, shifted from [−L/2, L/2) into [0, L)
# as `ShiftedRemap` shifts them before the remap.
function wave_markers(T; seed = 0)
    case = wave_case(; N = 144, T, seed)
    (; x = case.markers.x .+ case.L / 2, v = copy(case.markers.v),
        w = copy(case.markers.w), case.L, case.V)
end

# Two arrays agree within `8 eps` relative, element by element.
close8(a, b) = size(a) == size(b) && all(abs.(a .- b) .<= 8eps() .* max.(abs.(a), abs.(b)))

# The exception that `f()` throws, `nothing` when it throws none.
function thrown(f)
    try
        f()
    catch e
        return e
    end
    nothing
end

@testset "the target density f_h^a" begin
    hp = HatProjection(16, 17)
    # the integral of the hat of each node: hs hr, half at the clamped ends of r
    vol = [hp.hs * hp.hr * ((j == 1 || j == hp.nV) ? 0.5 : 1.0)
           for i in 1:(hp.nX), j in 1:(hp.nV)]
    for T in (0.0, 5.0)
        m = wave_markers(T)
        N = length(m.x)
        plain = projection_targets(hp, m.x, m.v, m.w; m.L, m.V)
        zero_a = projection_targets(hp, m.x, m.v, m.w; m.L, m.V, target_exponent = 0)
        for c in (:x, :v, :w)
            @test close8(getfield(zero_a, c), getfield(plain, c))
        end
        # the target f_h^a, scaled to the total N, built here from its definition
        fh = lumped_projection(hp, m.x ./ m.L, m.v ./ m.V, m.w)
        @test count(iszero, fh) >= 1
        target = fh .^ 0.25
        target .*= N / sum(target .* vol)
        @test abs(sum(target .* vol) - N) <= 8 * N * eps()
        tg = projection_targets(hp, m.x, m.v, m.w; m.L, m.V, target_exponent = 0.25)
        s_t, r_t = moser_targets(hp, m.x ./ m.L, m.v ./ m.V; target)
        @test close8(tg.x, m.L .* s_t)
        @test close8(tg.v, m.V .* r_t)
        @test all(>(0), tg.w)
        @test all(isfinite, tg.x) && all(isfinite, tg.v)
        # the targets stay within one hat spacing in v of the markers' largest |v|
        bound = maximum(abs, m.v) + 2m.V / (hp.nV - 1)
        @test 2m.V / (hp.nV - 1) == 0.375
        @test maximum(abs, tg.v) <= bound
        # the equidistribution on the box sends targets beyond that bound at T = 0
        T == 0 && @test maximum(abs, plain.v) > bound
    end
    # two markers at the clamped ends of r, so that f_h is nonzero on the end rows, whose hats
    # have half the volume
    m = wave_markers(5.0)
    v = copy(m.v)
    v[1], v[2] = m.V, -m.V
    fh = lumped_projection(hp, m.x ./ m.L, v ./ m.V, m.w)
    @test any(!iszero, fh[:, 1]) && any(!iszero, fh[:, end])
    target = fh .^ 0.25
    target .*= length(m.x) / sum(target .* vol)
    tg = projection_targets(hp, m.x, v, m.w; m.L, m.V, target_exponent = 0.25)
    s_t, r_t = moser_targets(hp, m.x ./ m.L, v ./ m.V; target)
    @test close8(tg.x, m.L .* s_t)
    @test close8(tg.v, m.V .* r_t)
end

@testset "the denominator of the flow" begin
    # a zero target: the denominator (1 − t) g_h + t ḡ is 0 at t = 1
    e = thrown(() -> moser_targets(HatProjection(4, 5), [0.1, 0.3, 0.6, 0.8],
        [0.2, -0.3, 0.4, -0.5]; target = zeros(4, 5)))
    @test e isa DomainError
    @test e isa DomainError && e.val == 0
    @test occursin(r"^DomainError(?s:.)*the denominator of the density-interpolation flow",
        sprint(showerror, e))
    # at a = 0.75 the denominator reaches 0 on W(144, 1.25) at seed 2; at a = 0.25 it does not
    hp = HatProjection(16, 17)
    m = wave_markers(1.25; seed = 2)
    e = thrown(() -> projection_targets(
        hp, m.x, m.v, m.w; m.L, m.V, target_exponent = 0.75))
    @test e isa DomainError
    @test e isa DomainError && !(e.val > 0)
    @test occursin(r"^DomainError(?s:.)*the denominator of the density-interpolation flow",
        sprint(showerror, e))
    tg = projection_targets(hp, m.x, m.v, m.w; m.L, m.V, target_exponent = 0.25)
    @test all(isfinite, tg.x) && all(isfinite, tg.v) && all(isfinite, tg.w)
    # moser_floor > 0 regularises zero cells so target_exponent = 0.75 succeeds without DomainError,
    # and clamp_box = true keeps all target velocities inside [-V, V]
    tg_reg = projection_targets(hp, m.x, m.v, m.w; m.L, m.V, target_exponent = 0.75,
        moser_floor = 1e-4, clamp_box = true)
    @test all(isfinite, tg_reg.x) && all(isfinite, tg_reg.v) && all(isfinite, tg_reg.w)
    @test all(>(0), tg_reg.w)
    @test maximum(abs, tg_reg.v) <= m.V
    @test sum(tg_reg.w) ≈ sum(m.w) rtol = 8eps() * length(m.x)
    # Negative or non-finite moser_floor is refused
    for bad in (-1e-4, NaN, Inf)
        @test_throws r"^ArgumentError: the moser floor must be finite and non-negative" projection_targets(
            hp, m.x, m.v, m.w; m.L, m.V, target_exponent = 0.25, moser_floor = bad)
    end
end

@testset "the guards of the target exponent" begin
    hp = HatProjection(16, 17)
    m = wave_markers(5.0)
    targets(x, v, w, a) = projection_targets(hp, x, v, w; m.L, m.V, target_exponent = a)
    for a in (-0.25, NaN, Inf)
        @test_throws r"^ArgumentError: the target exponent must be finite and non-negative" targets(
            m.x, m.v, m.w, a)
    end
    # the total of f_h^a overflows at a = 1e4; every weight zero gives the total 0
    @test_throws r"^DomainError(?s:.)*the total of the target density" targets(
        m.x, m.v, m.w, 1e4)
    @test_throws r"^DomainError(?s:.)*the total of the target density" targets(
        m.x, m.v, zero(m.w), 0.25)
    for bad in (NaN, Inf), a in (0, 0.25)

        v = copy(m.v)
        v[1] = bad
        @test_throws r"^ArgumentError: the markers must have finite positions and velocities" targets(
            m.x, v, m.w, a)
        x = copy(m.x)
        x[1] = bad
        @test_throws r"^ArgumentError: the markers must have finite positions and velocities" targets(
            x, m.v, m.w, a)
    end
    small = HatProjection(4, 5)
    s, r = [0.1, 0.3, 0.6, 0.8], [0.2, -0.3, 0.4, -0.5]
    for bad in (-1.0, NaN, Inf)
        target = ones(4, 5)
        target[2, 3] = bad
        @test_throws r"^ArgumentError: the target must have finite non-negative nodes" moser_targets(
            small, s, r; target)
    end
    # a target of another size than the nX × nV hats, also one that broadcasts against them
    for bad in (ones(4, 4), ones(4, 1), ones(1, 5), ones(4), ones(4, 5, 1), 1.0)
        @test_throws r"^DimensionMismatch: the target must have the size \(4, 5\) of the hats" moser_targets(
            small, s, r; target = bad)
    end
end

@testset "the target exponent in Float32" begin
    hp = HatProjection(16, 17)
    m = wave_markers(5.0)
    x, v, w = Float32.(m.x), Float32.(m.v), Float32.(m.w)
    L, V = Float32(m.L), Float32(m.V)
    plain = projection_targets(hp, x, v, w; L, V)
    f32(xs, vs) = @. Float32(exp(-0.5f0 * vs^2) * (1.0f0 + 0.2f0 * cos(xs)))
    plain_d = projection_targets(hp, x, v, w; L, V, density = f32)
    for (dens, ref) in ((nothing, plain), (f32, plain_d)), a in (0, 0.25f0)

        tg = projection_targets(hp, x, v, w; L, V, density = dens, target_exponent = a)
        @test eltype(tg.x) === Float32 && eltype(tg.v) === Float32
        @test all(isfinite, tg.x) && all(isfinite, tg.v) && all(isfinite, tg.w)
        (a > 0 || dens !== nothing) && @test all(>(0), tg.w)
        @test sum(tg.w) ≈ sum(w) rtol = 8 * eps(Float32) * length(x)
        a == 0 && @test eltype(tg.w) === eltype(ref.w)
    end
end

@testset "consistent target weights" begin
    @testset "uniform target is unchanged" begin
        hp = HatProjection(16, 17)
        m = wave_markers(5.0)
        ex = wave_example()
        fh = lumped_projection(hp, m.x ./ m.L, m.v ./ m.V, m.w)
        for dens in (nothing, (xs, vs) -> ex.density.(xs, vs))
            tg = projection_targets(hp, m.x, m.v, m.w; m.L, m.V, density = dens,
                target_exponent = 0)
            fval = dens === nothing ?
                   [hat_interpolate(hp, fh, tg.x[k] / m.L, tg.v[k] / m.V) / (m.L * m.V)
                    for k in eachindex(tg.x)] : dens(tg.x, tg.v)
            expected = (sum(m.w) / sum(fval)) .* fval
            @test close8(tg.w, expected)
            w_nil = projection_target_weights(hp, m.x, m.v, m.w, tg.x, tg.v;
                m.L, m.V, density = dens, target = nothing)
            @test close8(w_nil, expected)
        end
    end

    @testset "consistent weights converge to exact f moments as N grows" begin
        L, V = 2π, 4.0
        f_exact(x, v) = (1 + 0.4 * cos(x)) * exp(-v^2 / 2) / (2π * sqrt(2π))
        # Exact moments over [0, 2π) × [-4, 4] via a fine 200 × 200 midpoint rule
        nx_q, nv_q = 200, 200
        xq = [(i - 0.5) * L / nx_q for i in 1:nx_q]
        vq = [-V + (j - 0.5) * 2V / nv_q for j in 1:nv_q]
        dA = (L / nx_q) * (2V / nv_q)
        K_ex = sum(0.5 * v^2 * f_exact(x, v) for x in xq, v in vq) * dA
        C_ex = sum(cos(x) * f_exact(x, v) for x in xq, v in vq) * dA

        K_errs = Float64[]
        C_errs = Float64[]
        for (nL, nX, nV) in ((16, 16, 17), (32, 24, 25), (64, 32, 33))
            N = nL * nL
            xs = Float64[]
            vs = Float64[]
            ws = Float64[]
            dx, dv = L / nL, 2V / nL
            for i in 1:nL, j in 1:nL

                x = (i - 0.5) * dx
                v = -V + (j - 0.5) * dv
                push!(xs, x)
                push!(vs, v)
                push!(ws, f_exact(x, v) * dx * dv)
            end
            hp = HatProjection(nX, nV)
            tg = projection_targets(hp, xs, vs, ws; L, V, steps = 60,
                density = (x, v) -> f_exact.(x, v), target_exponent = 0.5)
            @test all(isfinite, tg.w) && all(>(0), tg.w)
            @test sum(tg.w) ≈ sum(ws) rtol = 8eps() * N
            Km = 0.5 * sum(tg.w .* tg.v .^ 2)
            Cm = sum(tg.w .* cos.(tg.x))
            push!(K_errs, abs(Km - K_ex) / K_ex)
            push!(C_errs, abs(Cm - C_ex) / C_ex)
        end
        @test K_errs[1] < 0.05
        @test K_errs[3] < 0.01
        @test K_errs[3] < K_errs[2] < K_errs[1]
        @test C_errs[1] < 0.01
        @test C_errs[3] < 0.005
        @test C_errs[3] < C_errs[2] < C_errs[1]
    end

    @testset "lumped-density target weights divide by g*_h" begin
        hp = HatProjection(16, 17)
        m = wave_markers(5.0)
        vol = [hp.hs * hp.hr * ((j == 1 || j == hp.nV) ? 0.5 : 1.0)
               for i in 1:(hp.nX), j in 1:(hp.nV)]
        fh = lumped_projection(hp, m.x ./ m.L, m.v ./ m.V, m.w)
        target = fh .^ 0.25
        target .*= length(m.x) / sum(target .* vol)
        tg = projection_targets(hp, m.x, m.v, m.w; m.L, m.V, target_exponent = 0.25)
        fval = [hat_interpolate(hp, fh, tg.x[k] / m.L, tg.v[k] / m.V) / (m.L * m.V)
                for k in eachindex(tg.x)]
        gval = [hat_interpolate(hp, target, tg.x[k] / m.L, tg.v[k] / m.V)
                for k in eachindex(tg.x)]
        expected = (sum(m.w) / sum(fval ./ gval)) .* (fval ./ gval)
        @test close8(tg.w, expected)
        @test close8(tg.w,
            projection_target_weights(hp, m.x, m.v, m.w, tg.x, tg.v;
                m.L, m.V, target))
        @test all(isfinite, tg.w) && all(>(0), tg.w)
        @test sum(tg.w) ≈ sum(m.w) rtol = 8eps() * length(m.x)
        @test maximum(tg.w) / minimum(tg.w) < maximum(fval) / minimum(fval)
    end

    @testset "edge guards on projection_target_weights" begin
        hp = HatProjection(4, 5)
        L, V = 2.0, 3.0
        x = [0.2, 0.6, 1.2, 1.6]
        v = [0.6, -0.9, 1.2, -1.5]
        w = [0.2, 0.3, 0.4, 0.5]
        xt, vt = copy(x), copy(v)
        unit_dens(xs, vs) = ones(length(xs))

        # 1. Wrong target shape
        for bad in (ones(4, 4), ones(4, 1), ones(1, 5), ones(4), ones(4, 5, 1), 1.0)
            @test_throws r"^DimensionMismatch: the target must have the size \(4, 5\) of the hats" projection_target_weights(
                hp, x, v, w, xt, vt; L, V, density = unit_dens, target = bad)
        end

        # 2. Negative or non-finite target entry
        for bad in (-1.0, NaN, Inf, -Inf)
            t = ones(4, 5)
            t[2, 3] = bad
            @test_throws r"^ArgumentError: the target must have finite non-negative nodes" projection_target_weights(
                hp, x, v, w, xt, vt; L, V, density = unit_dens, target = t)
        end

        # 3. Non-negative target whose hat interpolation vanishes or overflows at a target point
        t_zero = ones(4, 5)
        t_zero[1, 1] = 0.0
        xt_z, vt_z = copy(xt), copy(vt)
        xt_z[1], vt_z[1] = 0.0, -V
        e = thrown(() -> projection_target_weights(
            hp, x, v, w, xt_z, vt_z; L, V, density = unit_dens, target = t_zero))
        @test e isa DomainError
        @test e isa DomainError && e.val == 0
        @test occursin(
            r"^DomainError(?s:.)*the target marker density at the target points must be finite and positive",
            sprint(showerror, e))

        t_inf = fill(floatmax(Float64), 4, 5)
        xt_i, vt_i = copy(xt), copy(vt)
        xt_i[1], vt_i[1] = 0.1, -2.7
        e_ginf = thrown(() -> projection_target_weights(
            hp, x, v, w, xt_i, vt_i; L, V, density = unit_dens, target = t_inf))
        @test e_ginf isa DomainError
        @test e_ginf isa DomainError && !isfinite(e_ginf.val)
        @test occursin(
            r"^DomainError(?s:.)*the target marker density at the target points must be finite and positive",
            sprint(showerror, e_ginf))

        # 4. All-zero, overflowing, or negative sum(raw_w) with positive target
        t_pos = ones(4, 5)
        e_zero = thrown(() -> projection_target_weights(
            hp, x, v, w, xt, vt; L, V, density = (xs, vs) -> zero.(xs), target = t_pos))
        @test e_zero isa DomainError
        @test e_zero isa DomainError && e_zero.val == 0
        @test occursin(
            r"^DomainError(?s:.)*the total of the target weights must be finite and positive",
            sprint(showerror, e_zero))

        e_inf = thrown(() -> projection_target_weights(
            hp, x, v, w, xt, vt; L, V,
            density = (xs, vs) -> fill(floatmax(Float64), length(xs)),
            target = fill(1e-10, 4, 5)))
        @test e_inf isa DomainError
        @test e_inf isa DomainError && !isfinite(e_inf.val)
        @test occursin(
            r"^DomainError(?s:.)*the total of the target weights must be finite and positive",
            sprint(showerror, e_inf))

        e_neg = thrown(() -> projection_target_weights(
            hp, x, v, w, xt, vt; L, V,
            density = (xs, vs) -> fill(-1.0, length(xs)), target = t_pos))
        @test e_neg isa DomainError
        @test e_neg isa DomainError && e_neg.val < 0
        @test occursin(
            r"^DomainError(?s:.)*the total of the target weights must be finite and positive",
            sprint(showerror, e_neg))
    end

    @testset "extreme weight scales avoid intermediate overflow and underflow" begin
        hp = HatProjection(4, 5)
        L, V = 2.0, 3.0
        x = [0.2, 0.6, 1.2, 1.6]
        v = [0.6, -0.9, 1.2, -1.5]
        xt, vt = copy(x), copy(v)
        ratios = [1.0, 2.0, 3.0, 4.0]
        t_pos = ones(4, 5)
        for (w_scale, f_scale) in ((1e200, 1e-200), (1e-200, 1e200))
            w_ext = ratios .* w_scale
            dens_ext = (xs, vs) -> ratios .* f_scale
            for target in (nothing, t_pos)
                tw = projection_target_weights(hp, x, v, w_ext, xt, vt; L, V,
                    density = dens_ext, target)
                @test all(isfinite, tw) && all(>(0), tw)
                @test close8(tw, w_ext)
            end
        end
    end
end
