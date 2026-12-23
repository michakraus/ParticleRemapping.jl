using ParticleRemapping
using LinearAlgebra
using Random
using Test

include("../helpers/allocations.jl")

Random.seed!(12)

@testset "pack and the canonical matrix" begin
    x, p = rand(2, 3), rand(2, 3)
    z = pack(x, p)
    @test unpack(z, 2, 3) == (x, p)
    J = canonical_J(3)
    @test J' == -J
    @test J * J == -I
end

@testset "symplecticity defect" begin
    # a kick p ↦ p + ∇χ(q) with a coupled potential is symplectic
    χgrad(q) = [sin(q[1] - q[2]) + q[1]^2, -sin(q[1] - q[2])]
    kickmap(z) = vcat(z[1:2], z[3:4] .+ χgrad(z[1:2]))
    z = randn(4)
    δ, nrm = symplecticity_defect(kickmap, z)
    @test δ < 8eps() * nrm^2
    # a scaling of one position by 2 is not: DRᵀ J DR − J has the entries ±(2 − 1)
    scaled(z) = [2z[1], z[2], z[3], z[4]]
    @test symplecticity_defect(scaled, z)[1] ≈ 1 rtol=8eps()
    # the same with finite differences
    @test symplecticity_defect(kickmap, z; jacobian = fd_jacobian)[1] < 1e-9
end

@testset "finite-difference Jacobian" begin
    F(z) = [sin(z[1]) * z[2], exp(z[2])]
    z = [0.3, -0.4]
    Jex = [cos(z[1])*z[2] sin(z[1]); 0 exp(z[2])]
    # truncation error h² f'''/6 for order 2 and h⁴ f⁽⁵⁾/30 for order 4
    @test maximum(abs, fd_jacobian(F, z; h = 1e-3) - Jex) < 1e-6
    @test maximum(abs, fd_jacobian(F, z; h = 1e-3) - Jex) > 1e-9
    @test maximum(abs, fd_jacobian(F, z; h = 1e-3, order = 4) - Jex) < 1e-11
    @test_throws r"^ArgumentError: order must be 2 or 4" fd_jacobian(F, z; order = 3)
end

@testset "presymplectic form on (x, v, w)" begin
    m = 1.7
    z = [0.3, 1.2, 0.8, -0.5, -0.7, 1.4]
    Ω = presymplectic_matrix(z; m = m)
    @test Ω' == -Ω
    # the kernel w ∂_w − v ∂_v of each marker
    for a in 0:1
        ξ = zeros(6)
        ξ[3a + 2], ξ[3a + 3] = -z[3a + 2], z[3a + 3]
        @test norm(Ω * ξ) < 8eps()
    end
    @test rank(Ω) == 4
    # a state-dependent gauge step preserves the form; streaming x ↦ x + v does not
    λ(z) = 1 + 0.3 * sin(z[1] + z[5]) + 0.2 * z[3]^2
    gauge(z) = [z[1], λ(z) * z[2], z[3] / λ(z), z[4], λ(z) * z[5], z[6] / λ(z)]
    @test pullback_residual(gauge, z; m = m) < 1e-8
    stream(z) = [z[1] + z[2], z[2], z[3], z[4] + z[5], z[5], z[6]]
    @test pullback_residual(stream, z; m = m) > 0.1
end

@testset "symplectic_2form and matrix_free_symplecticity_defect" begin
    # Module-qualified only (not exported at top level)
    for sym in (:symplectic_2form, :matrix_free_symplecticity_defect,
        :remap_symplecticity_defects)
        @test sym ∉ names(ParticleRemapping)
    end

    # Exact agreement with canonical_J at N = 8 and N = 200, plus sign and bilinear checks
    rng = Xoshiro(77)
    for N in (8, 200)
        u = randn(rng, 2N)
        w = randn(rng, 2N)
        ω = ParticleRemapping.symplectic_2form(u, w)
        if N == 8
            @test isapprox(ω, dot(u, canonical_J(N) * w); rtol = 1e-13, atol = 1e-13)
        else
            # Direct O(N) reference without dense matrix
            ref = sum(u[i] * w[N + i] - u[N + i] * w[i] for i in 1:N)
            @test isapprox(ω, ref; rtol = 1e-13, atol = 1e-13)
        end
        # Antisymmetry: ω(u, w) == -ω(w, u) and ω(u, u) == 0
        @test isapprox(ParticleRemapping.symplectic_2form(w, u), -ω; rtol = 1e-13,
            atol = 1e-13)
        @test abs(ParticleRemapping.symplectic_2form(u, u)) < 1e-13 * norm(u)^2

        # Symplectic shear map (q, p) -> (q + 0.3 p + 0.2 sin(p), p) vs non-symplectic scaling
        shear(z) = vcat(z[1:N] .+ 0.3 .* z[(N + 1):(2N)] .+ 0.2 .* sin.(z[(N + 1):(2N)]),
            z[(N + 1):(2N)])
        scaling(z) = vcat(1.7 .* z[1:N], z[(N + 1):(2N)])
        z = randn(rng, 2N)

        d_symp = ParticleRemapping.matrix_free_symplecticity_defect(shear, z; n_pairs = 4,
            ε = 1e-6, seed = 11)
        d_scale = ParticleRemapping.matrix_free_symplecticity_defect(scaling, z;
            n_pairs = 4, ε = 1e-6, seed = 11)
        @test isfinite(d_symp) && d_symp < 1e-9
        @test isfinite(d_scale) && d_scale > 0.1

        # Identity map must have near-zero defect
        d_id = ParticleRemapping.matrix_free_symplecticity_defect(identity, z; n_pairs = 4,
            ε = 1e-6, seed = 5)
        @test isfinite(d_id) && d_id < 1e-10
    end

    # Float32 generic precision check for symplectic_2form
    u32 = Float32[1.2, -0.4, 0.7, 2.1]
    w32 = Float32[-0.5, 1.3, 1.1, -0.8]
    ω32 = @inferred ParticleRemapping.symplectic_2form(u32, w32)
    @test ω32 isa Float32
    @test isapprox(ω32, Float32(dot(Float64.(u32), canonical_J(2) * Float64.(w32)));
        rtol = 1e-6)

    # Integer inputs must widen to T before multiplying (no Int8/Int64 overflow wrap)
    u_i8 = Int8[100, 0]
    w_i8 = Int8[0, 100]
    @test isapprox(ParticleRemapping.symplectic_2form(u_i8, w_i8),
        dot(u_i8, canonical_J(1) * w_i8); rtol = 1e-13)
    u_i64 = Int64[10 ^ 10, 0]
    w_i64 = Int64[0, 10 ^ 10]
    @test isapprox(ParticleRemapping.symplectic_2form(u_i64, w_i64), 1.0e20; rtol = 1e-13)
    @test isapprox(ParticleRemapping.symplectic_2form([typemax(Int), 1], [2, 2]),
        2.0 * Float64(typemax(Int)) - 2.0; rtol = 1e-13)

    # Extreme floating-point scales must not overflow intermediates to Inf - Inf == NaN
    @test ParticleRemapping.symplectic_2form([1e160, 1e160], [1e160, 1e160]) == 0.0
    @test isapprox(ParticleRemapping.symplectic_2form([1e160, 0.0], [0.0, 1e-160]), 1.0;
        rtol = 8eps())
    @test ParticleRemapping.symplectic_2form(Float16[300, 300], Float16[300, 300]) ===
          Float16(0.0)
    @test isapprox(
        ParticleRemapping.symplectic_2form(Float16[300, 290], Float16[290, 300]),
        Float16(5900.0); rtol = 1e-2)
    @test ParticleRemapping.symplectic_2form([nextfloat(0.0), 0.0], [0.0, 1e160]) > 0.0

    # Mixed extreme scales: large entries in one half must not crush tiny entries in the other
    u_mix64 = [1e200, 0.0]
    w_mix64 = [1e200, 1e-200]
    @test isapprox(ParticleRemapping.symplectic_2form(u_mix64, w_mix64),
        dot(u_mix64, canonical_J(1) * w_mix64); rtol = 8eps())
    @test isapprox(
        ParticleRemapping.symplectic_2form(Float32[1e30, 0.0],
            Float32[1e30, 1e-30]),
        1.0f0; rtol = 8eps(Float32))
    @test isapprox(ParticleRemapping.symplectic_2form([1e160, 0.0], [1e160, 1.3e-160]),
        1.3; rtol = 8eps())

    # Fallback branch coverage in symplectic_2form:
    # non-finite inputs bypass scaling, N >= 2 mixed overflow keeps acc_lo unscaled,
    # overflowing pair differences cancel in acc_hi, and overflowing acc_lo carries into acc_hi
    @test ParticleRemapping.symplectic_2form([Inf, 0.0], [0.0, 1e-300]) === Inf
    @test ParticleRemapping.symplectic_2form([1e-300, 0.0], [0.0, Inf]) === Inf
    @test ParticleRemapping.symplectic_2form([0.0, 1e-300], [Inf, 0.0]) === -Inf
    @test isapprox(
        ParticleRemapping.symplectic_2form([1e200, 1e200, 1e200, 0.0],
            [1e200, 0.0, 1e200, 1e-220]), 1e-20; rtol = 8eps())
    @test isapprox(
        ParticleRemapping.symplectic_2form([1e200, 2.0, 1e200, 3.0],
            [1e200, 5.0, 1e200, 7.0]), -1.0; rtol = 8eps())
    @test ParticleRemapping.symplectic_2form([1e308, -1e308, -1e308, 1e308],
        [1.0, 1.0, 1.0, 1.0]) == 0.0
    @test ParticleRemapping.symplectic_2form(
        [1e308, 1e308, 1e308, 1e308, 0.0, 0.0, 0.0, 0.0],
        [0.0, 0.0, 0.0, 0.0, 1.0, 1.0, -1.0, -1.0]) == 0.0
    @test isapprox(
        ParticleRemapping.symplectic_2form([1.5e308, 1.5e308, 1.0e308, 0.0, 0.0, 0.0],
            [0.0, 0.0, 0.0, 1.0, 1.0, -1.5]),
        1.5e308; rtol = 8eps())
    @test isapprox(
        ParticleRemapping.symplectic_2form(
            Float32[3.0e38, 3.0e38, 2.0e38, 0.0, 0.0, 0.0],
            Float32[0.0, 0.0, 0.0, 1.0, 1.0, -1.5]),
        3.0f38; rtol = 8eps(Float32))
    @test ParticleRemapping.symplectic_2form([1.5e308, 1.5e308, 0.0, 0.0],
        [0.0, 0.0, 1.0, 1.0]) === Inf

    # Subnormal and huge ε in matrix_free_symplecticity_defect must not overflow inv(2ε)
    # At ε = floatmin(T)/8, 2ε is subnormal and inv(2ε) overflows to Inf, yet (fp - fm)/ε/2 stays accurate
    d_sub64 = ParticleRemapping.matrix_free_symplecticity_defect(identity, zeros(4);
        ε = floatmin(Float64) / 8)
    @test isfinite(d_sub64) && d_sub64 < 1e-13
    d_sub32 = ParticleRemapping.matrix_free_symplecticity_defect(
        identity, zeros(Float32, 4);
        ε = floatmin(Float32) / 8)
    @test d_sub32 isa Float32 && isfinite(d_sub32) && d_sub32 < 1e-5
    # At ε = nextfloat(zero(T)), rounding of ε * u is O(1) on identity, but must remain finite (not NaN)
    d_nf64 = ParticleRemapping.matrix_free_symplecticity_defect(identity, zeros(4);
        ε = nextfloat(0.0))
    @test isfinite(d_nf64)
    d_nf32 = ParticleRemapping.matrix_free_symplecticity_defect(
        identity, zeros(Float32, 4);
        ε = nextfloat(0.0f0))
    @test d_nf32 isa Float32 && isfinite(d_nf32)
    d_const_nf = ParticleRemapping.matrix_free_symplecticity_defect(z -> zeros(length(z)),
        zeros(4); ε = nextfloat(0.0))
    @test isfinite(d_const_nf) && isapprox(d_const_nf, 1.0; rtol = 1e-12)
    d_huge = ParticleRemapping.matrix_free_symplecticity_defect(z -> zeros(length(z)),
        zeros(4); ε = floatmax(Float64))
    @test isfinite(d_huge) && isapprox(d_huge, 1.0; rtol = 1e-12)
    # Overflowing fp - fm at ε = floatmax(T) falls back to ((fp / 2) - (fm / 2)) / ε
    d_id_max64 = ParticleRemapping.matrix_free_symplecticity_defect(identity, zeros(4);
        ε = floatmax(Float64))
    @test isfinite(d_id_max64) && d_id_max64 < 1e-13
    d_id_max32 = ParticleRemapping.matrix_free_symplecticity_defect(
        identity, zeros(Float32, 4); ε = floatmax(Float32))
    @test d_id_max32 isa Float32 && isfinite(d_id_max32) && d_id_max32 < 1e-5
    # Subnormal outputs stay on the unhalved ((fp - fm) / ε) / 2 path rather than underflowing
    f_sub(z) = ifelse.(z .> 0, nextfloat(0.0), ifelse.(z .< 0, -nextfloat(0.0), 0.0))
    d_sub_nf = ParticleRemapping.matrix_free_symplecticity_defect(f_sub, zeros(2);
        n_pairs = 1, ε = 2.0 * nextfloat(0.0), seed = 0)
    @test isfinite(d_sub_nf) && d_sub_nf < 0.9

    # Zero-allocation check for symplectic_2form behind a function barrier (fast and fallback paths)
    alloc_2form(f::F, a::A, b::B) where {F, A, B} = min_allocated(f, a, b)
    alloc_ctrl(f::F, a::A) where {F, A} = min_allocated(f, a)
    ua = randn(Xoshiro(3), 400)
    wa = randn(Xoshiro(4), 400)
    @test alloc_ctrl(collect, ua) > 0
    if Base.JLOptions().check_bounds != 1
        @test alloc_2form(ParticleRemapping.symplectic_2form, ua, wa) == 0
        u_ov = [1e160, 1e160]
        w_ov = [1e160, 1e160]
        @test alloc_2form(ParticleRemapping.symplectic_2form, u_ov, w_ov) == 0
    end

    # Non-default n_pairs, ε, seed reproducibility
    z8 = randn(Xoshiro(9), 16)
    nonlin_bad(z) = vcat(z[1:8] .+ 0.4 .* z[1:8] .^ 2, z[9:16])
    d_s1 = ParticleRemapping.matrix_free_symplecticity_defect(nonlin_bad, z8; n_pairs = 2,
        ε = 1e-5, seed = 1)
    d_s1b = ParticleRemapping.matrix_free_symplecticity_defect(nonlin_bad, z8; n_pairs = 2,
        ε = 1e-5, seed = 1)
    d_s2 = ParticleRemapping.matrix_free_symplecticity_defect(nonlin_bad, z8; n_pairs = 2,
        ε = 1e-5, seed = 2)
    @test d_s1 == d_s1b
    @test d_s1 != d_s2
    @test d_s1 > 0.01

    # Edge validation
    @test_throws r"^DimensionMismatch: symplectic_2form: u has length 4, w has length 6" ParticleRemapping.symplectic_2form(
        ones(4), ones(6))
    @test_throws r"^ArgumentError: symplectic_2form: vectors must be non-empty" ParticleRemapping.symplectic_2form(
        Float64[], Float64[])
    @test_throws r"^ArgumentError: symplectic_2form: vectors must have even length, got 3" ParticleRemapping.symplectic_2form(
        ones(3), ones(3))

    @test_throws r"^ArgumentError: matrix_free_symplecticity_defect: z must be non-empty" ParticleRemapping.matrix_free_symplecticity_defect(
        identity, Float64[])
    @test_throws r"^ArgumentError: matrix_free_symplecticity_defect: z must have even length, got 5" ParticleRemapping.matrix_free_symplecticity_defect(
        identity, ones(5))
    @test_throws r"^ArgumentError: matrix_free_symplecticity_defect: n_pairs must be >= 1 and <= \d+, got 0$" ParticleRemapping.matrix_free_symplecticity_defect(
        identity, ones(4); n_pairs = 0)
    for bad_ε in (0.0, -1e-6, NaN, Inf, -Inf)
        @test_throws r"^ArgumentError: matrix_free_symplecticity_defect: ε must be finite and positive" ParticleRemapping.matrix_free_symplecticity_defect(
            identity, ones(4); ε = bad_ε)
    end
    @test_throws r"^ArgumentError: matrix_free_symplecticity_defect: seed must be >= 0 and <= \d+, got -1$" ParticleRemapping.matrix_free_symplecticity_defect(
        identity, ones(4); seed = -1)
    @test_throws r"^ArgumentError: matrix_free_symplecticity_defect: n_pairs must be" ParticleRemapping.matrix_free_symplecticity_defect(
        identity, ones(4); n_pairs = big(2)^70)
    @test_throws r"^ArgumentError: matrix_free_symplecticity_defect: seed must be" ParticleRemapping.matrix_free_symplecticity_defect(
        identity, ones(4); seed = big(2)^70)

    # Hostile return shape from Φ (2×N matrix with length == d) must fail at the 1D guard
    mat_map(z) = reshape(collect(z), 2, :)
    @test_throws r"^DimensionMismatch: matrix_free_symplecticity_defect: Φ must return an AbstractVector" ParticleRemapping.matrix_free_symplecticity_defect(
        mat_map, ones(4))

    # Non-finite map output or non-finite z (even with a constant map) returns NaN
    nan_map(z) = fill(NaN, length(z))
    inf_map(z) = fill(Inf, length(z))
    const_zero(z) = zeros(length(z))
    @test isnan(ParticleRemapping.matrix_free_symplecticity_defect(nan_map, ones(8)))
    @test isnan(ParticleRemapping.matrix_free_symplecticity_defect(inf_map, ones(8)))
    @test isnan(ParticleRemapping.matrix_free_symplecticity_defect(identity,
        vcat(NaN, ones(7))))
    @test isnan(ParticleRemapping.matrix_free_symplecticity_defect(const_zero,
        vcat(NaN, ones(7))))
    @test isnan(ParticleRemapping.matrix_free_symplecticity_defect(const_zero,
        vcat(Inf, ones(7))))
end

@testset "remap_symplecticity_defects: open-loop vs closed-loop across families" begin
    # 16-marker smooth 1D1V ensemble on [-π, π) × [-3, 3]
    L, V = 2π, 3.0
    rng = Xoshiro(2026)
    xs = Float64[]
    vs = Float64[]
    ws = Float64[]
    for ix in 1:4, iv in 1:4

        ux = 0.2 + 0.6 * rand(rng)
        uv = 0.2 + 0.6 * rand(rng)
        xa = -L / 2 + (ix - 1 + ux) * (L / 4)
        va = -2.2 + (iv - 1 + uv) * (4.4 / 4)
        # Keep |v| bounded away from 0 so GaugeRezoning has non-zero speed in every group
        abs(va) < 0.25 && (va = va >= 0 ? 0.35 : -0.35)
        push!(xs, xa)
        push!(vs, va)
        push!(ws, (1.0 + 0.3 * cos(xa)) * exp(-va^2 / 2) + 0.05)
    end
    ws .*= L / sum(ws)
    mk = Markers(xs, vs, ws; m = 1.0)

    # 1. GaugeRezoning: both open-loop and closed-loop are symplectic
    m_gauge = GaugeRezoning(PeriodicGrid(L, 4))
    r_gauge = remap(m_gauge, mk)
    d_gauge = ParticleRemapping.remap_symplecticity_defects(m_gauge, mk, r_gauge;
        n_pairs = 4, ε = 1e-6, seed = 7)
    @test isfinite(d_gauge.open_loop) && d_gauge.open_loop < 1e-8
    @test isfinite(d_gauge.closed_loop) && d_gauge.closed_loop < 1e-6

    # 2. SlicedQuantileRemap: open-loop symplectic, closed-loop non-symplectic
    m_sliced = SlicedQuantileRemap(; Lx = L / 2, Vmax = V, B_v = 4, B_x = 4, hx = 0.5,
        hv = 0.5)
    r_sliced = remap(m_sliced, mk)
    d_sliced = ParticleRemapping.remap_symplecticity_defects(m_sliced, mk, r_sliced;
        n_pairs = 4, ε = 1e-6, seed = 7)
    @test isfinite(d_sliced.open_loop) && d_sliced.open_loop < 1e-8
    @test isfinite(d_sliced.closed_loop) && d_sliced.closed_loop > 1e-3

    # 3. GridResample: non-symplectic
    m_grid = GridResample(; L, V, projection = HatProjection(4, 5))
    r_grid = remap(m_grid, mk)
    d_grid = ParticleRemapping.remap_symplecticity_defects(m_grid, mk, r_grid;
        n_pairs = 4, ε = 1e-6, seed = 7)
    @test isfinite(d_grid.closed_loop) && d_grid.closed_loop > 1e-2

    # 3b. M4PrimeGridResample with zero-weight markers keeps finite closed-loop defects
    w_zero = copy(ws)
    w_zero[1] = 0.0
    w_zero[end] = 0.0
    mk_zero = Markers(xs, vs, w_zero; m = 1.0)
    m_m4 = M4PrimeGridResample(; L, V)
    r_m4 = remap(m_m4, mk_zero)
    d_m4 = ParticleRemapping.remap_symplecticity_defects(m_m4, mk_zero, r_m4;
        n_pairs = 4, ε = 1e-6, seed = 7)
    @test isfinite(d_m4.open_loop) && isfinite(d_m4.closed_loop) && d_m4.closed_loop > 1e-2
    Φ_int = ParticleRemapping._closed_loop_canonical_map(m_m4,
        Markers([0, 0, 1, 1], [0, 1, 0, -1], [0, 2, 2, 2]; m = 1))
    @test all(isfinite, Φ_int([0, 0, 1, 1, 0, 1, 0, -2]))

    # 4. MomentMergeSplit: clustered markers so merging occurs -> non-symplectic
    x_cl = vcat([-0.8, -0.75, -0.7, -0.65], xs[5:end])
    v_cl = vcat([0.2, 0.35, 0.5, 0.65], vs[5:end])
    mk_cl = Markers(x_cl, v_cl, ws; m = 1.0)
    m_mms = MomentMergeSplit(; L, V, nx = 4, nv = 4, max_per_cell = 2)
    r_mms = remap(m_mms, mk_cl)
    @test r_mms.info.merged_cells > 0
    d_mms = ParticleRemapping.remap_symplecticity_defects(m_mms, mk_cl, r_mms;
        n_pairs = 4, ε = 1e-6, seed = 7)
    @test isfinite(d_mms.closed_loop) && d_mms.closed_loop > 1e-2

    # 5. ShiftedRemap(KickDriftRemap / NonSeparableRemap): open-loop frozen θ is symplectic,
    # and markers within ε of ±L/2 do not trigger periodic branch-cut spikes in closed_loop
    m_proj = ShiftedRemap(
        KickDriftRemap(; L, V, nξ = 4, nv = 5, nw = 4, projection = HatProjection(4, 5),
            maxit = 3, target_exponent = 0.25),
        L / 2, L)
    r_proj = remap(m_proj, mk)
    d_proj = ParticleRemapping.remap_symplecticity_defects(m_proj, mk, r_proj;
        n_pairs = 2, ε = 1e-6, seed = 7)
    @test isfinite(d_proj.open_loop) && d_proj.open_loop < 1e-8
    @test isfinite(d_proj.closed_loop)

    c_edge = ParticleRemapping.realistic_pic_case(:two_stream; N = 16, seed = 7, nx = 4)
    L_e, V_e = c_edge.L, c_edge.V
    for x1 in (-L_e / 2 + 1e-8, L_e / 2 - 1e-8)
        x_edge = copy(c_edge.markers.x)
        x_edge[1] = x1
        mk_edge = Markers(x_edge, copy(c_edge.markers.v), copy(c_edge.markers.w);
            m = c_edge.markers.m)
        for inner in (
            KickDriftRemap(; L = L_e, V = V_e, nξ = 4, nv = 5, nw = 4,
            projection = HatProjection(4, 5), maxit = 1, target_exponent = 0.25),
            NonSeparableRemap(; L = L_e, V = V_e, nξ = 4, nv = 5, nℓ = 2,
            projection = HatProjection(4, 5), maxit = 1, target_exponent = 0.25))
            m_sh = ShiftedRemap(inner, L_e / 2, L_e)
            r_sh = remap(m_sh, mk_edge)
            d_edge = ParticleRemapping.remap_symplecticity_defects(m_sh, mk_edge, r_sh;
                n_pairs = 4, ε = 1e-6, seed = 7)
            @test isfinite(d_edge.open_loop) && d_edge.open_loop < 1e-8
            @test isfinite(d_edge.closed_loop) && d_edge.closed_loop < 10.0
        end
    end

    # Guards on remap_symplecticity_defects
    mk2d = Markers(ones(2, 4), ones(2, 4), ones(4))
    @test_throws r"^ArgumentError: remap_symplecticity_defects acts on 1D-1V markers" ParticleRemapping.remap_symplecticity_defects(
        m_gauge, mk2d, r_gauge)
    mk_empty = Markers(Float64[], Float64[], Float64[])
    @test_throws r"^ArgumentError: remap_symplecticity_defects needs at least one marker" ParticleRemapping.remap_symplecticity_defects(
        m_gauge, mk_empty, r_gauge)
    @test_throws r"^ArgumentError: remap_symplecticity_defects: n_pairs must be" ParticleRemapping.remap_symplecticity_defects(
        m_gauge, mk, r_gauge; n_pairs = 0)
    @test_throws r"^ArgumentError: remap_symplecticity_defects: n_pairs must be" ParticleRemapping.remap_symplecticity_defects(
        m_gauge, mk, r_gauge; n_pairs = big(2)^70)
    for bad_ε in (0.0, -1e-6, NaN, Inf)
        @test_throws r"^ArgumentError: remap_symplecticity_defects: ε must be finite and positive" ParticleRemapping.remap_symplecticity_defects(
            m_gauge, mk, r_gauge; ε = bad_ε)
    end
    @test_throws r"^ArgumentError: remap_symplecticity_defects: seed must be" ParticleRemapping.remap_symplecticity_defects(
        m_gauge, mk, r_gauge; seed = -1)
    @test_throws r"^ArgumentError: remap_symplecticity_defects: seed must be" ParticleRemapping.remap_symplecticity_defects(
        m_gauge, mk, r_gauge; seed = big(2)^70)
end

@testset "min_allocated" begin
    mutable struct _AllocProbe
        calls::Int
        spike_calls::Tuple{Vararg{Int}}
    end
    function (p::_AllocProbe)(sink; extra::Bool = false)
        p.calls += 1
        if p.calls in p.spike_calls || extra
            sink[] += length(Vector{Float64}(undef, 16))
        else
            sink[] += 1
        end
        return nothing
    end

    sink = Ref(0)
    @test min_allocated(collect, 1:16) > 0
    @test min_allocated(3, collect, 1:16) > 0

    rejected = _AllocProbe(0, (1,))
    @test_throws r"^ArgumentError: min_allocated requires n >= 1" min_allocated(
        0, rejected, sink)
    @test_throws r"^ArgumentError: min_allocated requires n >= 1" min_allocated(
        -1, rejected, sink)
    @test rejected.calls == 0

    warmup = _AllocProbe(0, (1,))
    @test min_allocated(1, warmup, sink) == 0
    @test warmup.calls == 2

    spiked = _AllocProbe(0, (1, 2, 6))
    @test min_allocated(spiked, sink) == 0
    @test spiked.calls == 6

    kwprobe = _AllocProbe(0, ())
    @test min_allocated(3, kwprobe, sink; extra = true) > 0
    @test kwprobe.calls == 4
end
