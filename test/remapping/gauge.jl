using ParticleRemapping
using ForwardDiff
using LinearAlgebra
using Random
using SparseArrays
using Test

Random.seed!(31)

# A small marker set on four nodes, with weights, velocities and signs of their own.
function small_markers(; N = 40, L = 3.0, m = 1.3)
    x = L .* rand(N)
    v = (0.3 .+ 2 .* rand(N)) .* rand((-1, 1), N)
    w = 0.2 .+ rand(N)
    Markers(x, v, w; m), PeriodicGrid(L, 4)
end

@testset "groups, targets and gap ratios" begin
    mk, grid = small_markers()
    groups = velocity_groups(grid, mk.x, mk.v)
    @test issorted(first.(groups))
    @test sort(reduce(vcat, last.(groups))) == 1:length(mk)
    for ((c, s), idx) in groups
        @test all(a -> cellof(grid, mk.x[a]) == c && sign(mk.v[a]) == s, idx)
    end
    μstar = gauge_targets(grid, mk.x, mk.v)
    V = mk.v .* exp.(μstar)
    for (_, idx) in groups
        u = sort(abs.(mk.v[idx]))
        if length(idx) ≥ 3
            # equispaced between the extreme speeds, which keep their values, in the old order
            @test sort(abs.(V[idx])) ≈ range(u[1], u[end]; length = length(idx)) rtol=8eps()
            @test sortperm(abs.(V[idx])) == sortperm(abs.(mk.v[idx]))
            @test speed_gap_ratio(V[idx]) ≈ 1 rtol=1e-12
        else
            @test all(iszero, μstar[idx])
        end
    end
    @test speed_gap_ratio([0.0, 1.0, 4.0]) ≈ 3 / 2
    @test speed_gap_ratio([-1.0, 0.5, 1.5]) ≈ 1         # speeds 0.5, 1, 1.5
    @test speed_gap_ratio([-1.0, 0.5, 2.0]) ≈ 4 / 3     # speeds 0.5, 1, 2
    @test mean_gap_ratio(grid, mk.x, V) ≈ 1 rtol=1e-12
    @test mean_gap_ratio(grid, mk.x, mk.v) > 1

    # Selective gap_threshold targets: equispaced speeds stay at zero, and only interior
    # markers bordering a gap above gap_threshold * mean_gap move towards neighbour midpoints
    grid1 = PeriodicGrid(4.0, 2)
    x_sel = fill(0.5, 5)
    v_eq = [1.0, 2.0, 3.0, 4.0, 5.0]
    @test all(iszero, gauge_targets(grid1, x_sel, v_eq; gap_threshold = 1.5))
    # Speeds [0.5, 1.0, 1.5, 5.5]: mean_gap = 5/3; gaps are 0.5, 0.5, 4.0.
    # At gap_threshold = 2.0 (thresh = 10/3): only marker 3 (v = 1.5) borders gap 4.0 > 10/3.
    v_gap = [0.5, 1.0, 1.5, 5.5]
    μ_sel = gauge_targets(grid1, fill(0.5, 4), v_gap; gap_threshold = 2.0)
    @test μ_sel[1] == 0.0 && μ_sel[2] == 0.0 && μ_sel[4] == 0.0
    @test isapprox(μ_sel[3], log((0.5 * (1.0 + 5.5)) / 1.5); rtol = 8 * eps(Float64))
    # Float32 element type is preserved
    μ_f32 = gauge_targets(grid1, fill(0.5f0, 4), Float32.(v_gap); gap_threshold = 2.0)
    @test eltype(μ_f32) === Float32
    tol32 = 8 * eps(Float32)
    @test isapprox(μ_f32[3], log((0.5f0 * (1.0f0 + 5.5f0)) / 1.5f0); rtol = tol32)
    # Guards on gap_threshold
    for bad_gt in (-0.1, NaN, Inf)
        @test_throws r"^ArgumentError: gap_threshold must be finite and non-negative" gauge_targets(
            grid1, x_sel, v_eq; gap_threshold = bad_gt)
    end
end

@testset "the gauge step: exact properties for any μ" begin
    mk, grid = small_markers()
    μ = 0.4 .* randn(length(mk))
    W = mk.w .* exp.(-μ)
    after = from_canonical(copy(mk.x), momentum(mk), W; m = mk.m)
    @test after.v ≈ exp.(μ) .* mk.v rtol=8eps()
    @test momentum(after) ≈ momentum(mk) rtol=8eps()
    # the grid current is unchanged, the other moments change by c^(k)(μ)
    @test grid_moment(grid, after, 1) ≈ grid_moment(grid, mk, 1) rtol=1e-14
    prob = GaugeRezoningProblem(grid, mk; K = (0, 2, 3))
    c, _ = gauge_constraints(prob, μ)
    for (q, k) in enumerate((0, 2, 3))
        rows = ((q - 1) * grid.Ng + 1):(q * grid.Ng)
        @test c[rows] ≈ grid_moment(grid, after, k) .- grid_moment(grid, mk, k) rtol=1e-12
    end
    # the weak identity for a test function φ(x, v)
    φ(x, v) = sin(x) * v^2 + exp(-v^2) * x
    lhs = sum(after.w .* φ.(after.x, after.v)) - sum(mk.w .* φ.(mk.x, mk.v))
    rhs = sum(mk.w .* (exp.(-μ) .* φ.(mk.x, exp.(μ) .* mk.v) .- φ.(mk.x, mk.v)))
    @test lhs ≈ rhs rtol=1e-12
    @test_throws r"^ArgumentError: the first moment is kept" GaugeRezoningProblem(grid, mk;
        K = (0, 1))
end

@testset "derivatives of the constrained problem" begin
    mk, grid = small_markers()
    prob = GaugeRezoningProblem(grid, mk; K = (0, 2, 3), s = 0.7)
    μ = 0.3 .* randn(length(mk))
    α = randn(3grid.Ng)
    τ = 0.6
    # the Jacobian G against automatic differentiation of the constraints
    _, G = gauge_constraints(prob, μ)
    @test Matrix(G) ≈ ForwardDiff.jacobian(μ -> gauge_constraints(prob, μ)[1], μ) rtol=1e-13
    @test maximum(count(!iszero, G; dims = 1)) == 2 * 3
    # the Lagrangian J + αᵀc: its gradient is the stationarity, its Hessian is diagonal
    lag(μ) = gauge_objective(prob, μ, τ) + dot(α, gauge_constraints(prob, μ)[1])
    @test gauge_objective_gradient(prob, μ, τ) ≈
          ForwardDiff.gradient(μ -> gauge_objective(prob, μ, τ), μ) rtol=1e-13
    @test gauge_stationarity(prob, μ, α, τ) ≈ ForwardDiff.gradient(lag, μ) rtol=1e-12
    Hlag = ForwardDiff.hessian(lag, μ)
    @test gauge_hessian(prob, μ, α) ≈ diag(Hlag) rtol=1e-12
    @test norm(Hlag - Diagonal(diag(Hlag))) == 0
    # the scale s only scales the multipliers: the stationarity for (s, α) is that for (1, s²α)/s²
    prob1 = GaugeRezoningProblem(grid, mk; K = (0, 2, 3), s = 1.0)
    @test gauge_stationarity(prob, μ, α, τ) ≈
          gauge_stationarity(prob1, μ, 0.49 .* α, τ) ./ 0.49 rtol=1e-12
end

@testset "the Newton step: Schur complement and full KKT" begin
    mk, grid = small_markers()
    prob = GaugeRezoningProblem(grid, mk)
    μ = 0.1 .* randn(length(mk))
    α = 0.01 .* randn(2grid.Ng)
    c, G = gauge_constraints(prob, μ)
    H = gauge_hessian(prob, μ, α)
    @test all(>(0), H)
    gJ = gauge_objective_gradient(prob, μ, 0.5)
    Δμ, αn = gauge_newton_step(H, G, gJ, c; solver = :schur)
    Δμk, αk = gauge_newton_step(H, G, gJ, c; solver = :kkt)
    @test Δμ ≈ Δμk rtol=1e-10
    @test αn ≈ αk rtol=1e-10
    # the step solves both block rows of the KKT system
    @test H .* Δμ .+ G' * αn ≈ -gJ atol=1e-13
    @test G * Δμ ≈ -c atol=1e-13
    S = gauge_schur_matrix(H, G)
    @test S ≈ S' rtol=8eps()
    @test isposdef(Symmetric(Matrix(S)))
    # periodic block-tridiagonal: nodes i and j couple only when they share a cell
    Ng = grid.Ng
    for (q, r) in Iterators.product(1:2, 1:2), i in 1:Ng, j in 1:Ng
        d = min(mod(i - j, Ng), mod(j - i, Ng))
        d > 1 && @test S[(q - 1) * Ng + i, (r - 1) * Ng + j] == 0
    end
    K = @inferred gauge_kkt_matrix(H, G)
    @test K isa SparseMatrixCSC{Float64, Int}
    @test size(K) == (length(mk) + 2Ng, length(mk) + 2Ng)
    @test Matrix(K) == [Diagonal(H) Matrix(G)'; Matrix(G) zeros(2Ng, 2Ng)]
    @inferred gauge_newton_step(H, G, gJ, c; solver = :schur)
    @inferred gauge_newton_step(H, G, gJ, c; solver = :kkt)
    @test_throws r"^ArgumentError: solver must be :schur or :kkt" gauge_newton_step(
        H, G, gJ, c;
        solver = :lu)
    @test_throws r"^ArgumentError: solver must be :schur or :kkt" GaugeRezoning(grid;
        solver = :lu)
end

@testset "remap: homotopy, constraints and the minimiser" begin
    mk, grid = small_markers(; N = 120)
    for solver in (:schur, :kkt), K in ((0, 2), (0,), (0, 2, 3))

        method = GaugeRezoning(grid; K, solver, dτ0 = 0.25)
        r = remap(method, mk)
        after, info = r.markers, r.info
        @test info.τ > 0
        @test after.v != mk.v
        prob = info.problem
        c, G = gauge_constraints(prob, info.μ)
        @test maximum(abs.(c) ./ prob.scale) < method.tol
        # first-order conditions and the second-order sufficient condition
        @test maximum(abs, gauge_stationarity(prob, info.μ, info.α, info.τ)) < 1e-9
        @test info.min_curvature > 0
        @test momentum(after) ≈ momentum(mk) rtol=8eps()
        @test after.x == mk.x
        @test all(sign.(after.v) .== sign.(mk.v))
        rep = conservation_report(mk, after; grid)
        @test rep.current < 1e-13
        0 in K && @test rep.charge < method.tol
        2 in K && @test rep.energy < method.tol
        # the homotopy history starts at τ = 0 and ends at the τ reached
        @test info.history[1].τ == 0
        @test last(filter(h -> h.accepted, info.history)).τ == info.τ
    end
end

@testset "the minimum-norm Schur step on a repeated constraint row" begin
    # the third row repeats the first exactly, so the Schur matrix is singular and only the sum
    # of the first and third multipliers is determined; the minimum-norm solution splits it evenly
    Gr = [0.7 -1.2 0.4 0.0 2.1 -0.3
          -0.5 0.9 1.6 -0.8 0.0 1.1]
    G = vcat(Gr, Gr[1:1, :])
    H = [0.8, 1.3, 2.1, 0.6, 1.7, 0.9]
    gJ = [0.3, -0.7, 1.1, -0.2, 0.5, -0.9]
    cr = [0.25, -0.4]
    c = [cr; cr[1]]
    Δμ, αn = gauge_newton_step(H, G, gJ, c; solver = :schur)
    # the reference: the dense solve of the full-rank system of the first two rows
    αr = (Gr * Diagonal(1 ./ H) * Gr') \ (cr .- Gr * (gJ ./ H))
    @test αn ≈ [αr[1] / 2, αr[2], αr[1] / 2] rtol=1e-12
    @test Δμ ≈ -(gJ .+ Gr' * αr) ./ H rtol=1e-12
    # both block rows of the KKT system hold
    @test H .* Δμ .+ G' * αn ≈ -gJ atol=1e-14
    @test G * Δμ ≈ -c atol=1e-14
end

@testset "the Schur step truncates singular values below 1e-10 of the largest" begin
    # G = Q [diag(√σ) 0] and H = 1 give the Schur matrix S = Q diag(σ) Qᵀ. Q is a Hadamard
    # matrix, so every diagonal entry of S is Σσ/4 and the equilibrated matrix is 4S/Σσ: its
    # singular values keep the ratios of σ, and the largest, 4/1.75 + O(1e-10), is not 1
    Q = 0.5 .* [1.0 1 1 1; 1 -1 1 -1; 1 1 -1 -1; 1 -1 -1 1]
    q1, q4 = Q[:, 1], Q[:, 4]
    multipliers(σ) = gauge_newton_step(
        ones(6), [Q * Diagonal(sqrt.(σ)) zeros(4, 2)], zeros(6),
        q1 .+ q4)[2]
    # 0.8e-10 of the largest singular value counts as zero: only the q₁ component is solved
    αn = multipliers([1.0, 0.5, 0.25, 0.8e-10])
    @test abs(dot(q4, αn)) ≤ 1e-6
    @test dot(q1, αn) ≈ 1 rtol=1e-10
    # 1.25e-10 of the largest is kept; the round-off of S, about 2e-16, moves it by 2e-6 of itself
    αn = multipliers([1.0, 0.5, 0.25, 1.25e-10])
    @test dot(q4, αn) ≈ 1 / 1.25e-10 rtol=1e-4
    # the scale of the equilibration reads H: G = B diag(H)^½ gives S = B Bᵀ = [1 1; 1 1 + x²]
    # for every H > 0, and the scale from the rows of G |H|^{-1/2} = B gives the equilibrated
    # singular-value ratio x²/4 to first order. A scale from the rows of G gives a ratio near
    # 10⁻¹² at H = (1, 10¹²), one from the rows of G |H|⁻¹ at H = (10¹², 1), for both x
    for H in ([1.0, 1e12], [1e12, 1.0])
        two_rows(x²) = gauge_newton_step(
            H, [1.0 0.0; 1.0 sqrt(x²)] * Diagonal(sqrt.(H)), zeros(2), [0.0, 1.0])[2]
        # x² = 5e-10: the ratio 1.25e-10 is kept, and α⁺ = S⁻¹ c = (−1, 1) / x²
        @test two_rows(5e-10) ≈ [-1, 1] ./ 5e-10 rtol=1e-4
        # x² = 3.2e-10: the ratio 0.8e-10 counts as zero, and only the direction (1, 1) is solved
        @test two_rows(3.2e-10) ≈ [0.25, 0.25] rtol=1e-6
    end
end

@testset "the Schur step does not depend on the units of a constraint" begin
    # row 2 of G and c scaled by s: the KKT system's solution Δμ does not depend on s, and the
    # truncation on the equilibrated Schur matrix keeps both rows at every s
    H = [0.8, 1.3, 2.1]
    gJ = [0.3, -0.7, 1.1]
    G = [0.7 -1.2 0.4; -0.5 0.9 1.6]
    c = [0.25, -0.4]
    Δμ0 = gauge_newton_step(H, G, gJ, c; solver = :kkt)[1]
    for k in -8:4:8
        D = Diagonal([1.0, 3.7 * 10.0^k])
        @test gauge_newton_step(H, D * G, gJ, D * c)[1] ≈ Δμ0 rtol=1e-8
    end
end

@testset "the Schur step with a negative curvature" begin
    # H_1 < 0 makes the diagonal entry S_11 = Σ_a G_1a² / H_a negative; S is nonsingular, and
    # the Schur step agrees with the full KKT step
    H = [-0.1, 1.3, 2.1]
    G = [0.7 -1.2 0.4; -0.5 0.9 1.6]
    gJ = [0.3, -0.7, 1.1]
    c = [0.25, -0.4]
    @test Matrix(gauge_schur_matrix(H, G))[1, 1] < 0
    Δμk = gauge_newton_step(H, G, gJ, c; solver = :kkt)[1]
    @test gauge_newton_step(H, G, gJ, c)[1] ≈ Δμk rtol=1e-10
    # a marker set with a quarter of its weights negative (so some H_a < 0, with H_a / w_a > 0)
    # whose homotopy reaches τ = 1
    rng = Xoshiro(13)
    x = 4.0 .* rand(rng, 32)
    v = randn(rng, 32)
    w = (0.5 .+ rand(rng, 32)) .* ifelse.(rand(rng, 32) .< 0.25, -0.3, 1.0)
    @test any(<(0), w)
    r = remap(GaugeRezoning(PeriodicGrid(4.0, 4)), Markers(x, v, w; m = 1.0))
    @test r.info.τ == 1
end

@testset "the Schur step where a diagonal entry of S cancels" begin
    # H_6 is chosen so that S_11 = Σ_a G_1a² / H_a is zero in exact arithmetic: the computed
    # entry is round-off, 6.7e-16, while S has the condition number 6.9. The step agrees with the
    # full KKT step at every unit of constraint 1
    G = [-1.2660704897900583 0.19585275583492062 2.363016311898689 -1.6122152593781975 -0.24337194593772052 -1.6841094157897414;
         0.5522053485771019 -1.1887594534905375 -0.39411357055170815 0.21625079477782364 1.7898555997347172 1.0906150560548786;
         -0.7245986485349987 0.8620447328872615 -1.6131081842956865 -1.3784382305855043 -0.7906064097679756 -0.5794258205711743]
    gJ = [0.08962879129131646, 0.11547285843610672, -1.3070600889800403,
        0.7908640968697639, -0.04945431696392029, 0.5272015122781962]
    c = [-0.46301822161733747, -0.47693397205031096, -0.29403960525749057]
    H = [1.0, -0.7, 1.3, 0.9, -1.1, -0.3268443477993318]
    @test abs(Matrix(gauge_schur_matrix(H, G))[1, 1]) ≤ 1e-15
    for k in (-4, 0, 4)
        D = Diagonal([3.7 * 10.0^k, 1.0, 1.0])
        Δμk = gauge_newton_step(H, D * G, gJ, D * c; solver = :kkt)[1]
        @test gauge_newton_step(H, D * G, gJ, D * c)[1] ≈ Δμk rtol=1e-10
    end
end

@testset "the Schur step at rank 0, at 1 × 1 and with a non-finite right side" begin
    H = [0.8, 1.3, 2.1]
    gJ = [0.3, -0.7, 1.1]
    # rank 0: no constraint acts, and the step is the unconstrained one
    Δμ, αn = gauge_newton_step(H, zeros(2, 3), gJ, [0.2, -0.1])
    @test αn == zeros(2)
    @test Δμ ≈ -gJ ./ H rtol=8eps()
    # a 1 × 1 Schur system: one multiplier, solved in closed form
    g = [0.7, -1.2, 0.4]
    c = [0.25]
    _, αn = gauge_newton_step(H, reshape(g, 1, 3), gJ, c)
    @test αn[1] ≈ (c[1] - sum(g .* gJ ./ H)) / sum(g .^ 2 ./ H) rtol=8eps()
    # a 1 × 1 system whose terms G_a² / H_a are 1e308, −1e308 and 5e307: S = 5e307 is finite,
    # and the scale of its equilibration is finite too
    g = [1e10, 1e10, 1e10]
    Hb = [1e-288, -1e-288, 2e-288]
    gJb = [0.1, 0.2, 0.3]
    c = [0.5]
    _, αn = gauge_newton_step(Hb, reshape(g, 1, 3), gJb, c)
    @test αn[1] ≈ (c[1] - sum(g .* gJb ./ Hb)) / sum(g .^ 2 ./ Hb) rtol=8eps()
    @test αn ≈ gauge_newton_step(Hb, reshape(g, 1, 3), gJb, c; solver = :kkt)[2] rtol=1e-10
    # the same system with a sparse G, the type that the gauge rezoning assembles
    _, αs = gauge_newton_step(Hb, sparse(reshape(g, 1, 3)), gJb, c)
    @test αs[1] ≈ (c[1] - sum(g .* gJb ./ Hb)) / sum(g .^ 2 ./ Hb) rtol=8eps()
    # a non-finite right side with a finite Schur matrix gives a non-finite step, no exception
    Δμ, αn = gauge_newton_step(H, [0.7 -1.2 0.4; -0.5 0.9 1.6], gJ, [NaN, 0.1])
    @test any(isnan, αn)
    @test any(isnan, Δμ)
end

@testset "the Schur step refuses a non-finite Schur matrix" begin
    H = [0.8, 1.3, 2.1]
    gJ = [0.3, -0.7, 1.1]
    c = [0.25, -0.4]
    for bad in (Inf, NaN)
        G = [0.7 bad 0.4; -0.5 0.9 1.6]
        @test_throws r"^ArgumentError: the Schur matrix of the gauge rezoning has a non-finite entry" gauge_newton_step(
            H, G, gJ, c)
    end
    # a finite G and H whose Schur matrix is not finite: an overflow, and a curvature of zero
    overflow = (H, [1e200 1.0 1.0; 1.0 1.0 1.0])
    zero_curvature = ([0.0, 1.3, 2.1], [0.7 -1.2 0.4; -0.5 0.9 1.6])
    for (Hb, G) in (overflow, zero_curvature)
        @test_throws r"^ArgumentError: the Schur matrix of the gauge rezoning has a non-finite entry" gauge_newton_step(
            Hb, G, gJ, c)
    end
end

@testset "a constraint with zero scale is refused" begin
    grid = PeriodicGrid(4.0, 4)
    # four markers in the cell [0, 1) reach the nodes 1 and 2 only: the nodes 3 and 4 are empty
    mk = Markers([0.1, 0.3, 0.6, 0.9], [0.5, -0.7, 1.1, -1.3], [1.0, 0.8, 1.2, 0.9]; m = 1.0)
    method = GaugeRezoning(grid)
    @test_throws r"^ArgumentError: the scale of the constraint \(k = 0, node 3\) of the gauge rezoning is zero" remap(
        method, mk)
    prob = GaugeRezoningProblem(method, mk)
    @test_throws r"^ArgumentError: the scale of the constraint \(k = 0, node 3\) of the gauge rezoning is zero" gauge_newton(
        prob, 0.05, zeros(4), zeros(8))
    # the smallest subnormal scale passes the guard: every positive finite scale is admitted
    prob.scale[iszero.(prob.scale)] .= nextfloat(0.0)
    @test gauge_newton(prob, 0.05, zeros(4), zeros(8)) isa NamedTuple
    # every marker that reaches node 4 (the cells 3 and 4) is at rest: only the energy
    # constraint of node 4 has the scale zero
    mk = Markers([0.3, 0.7, 1.4, 1.6, 2.5, 3.5], [1.0, -0.8, 0.6, -1.2, 0.0, 0.0],
        [1.0, 0.8, 1.2, 0.9, 1.1, 0.7]; m = 1.0)
    @test count(iszero, GaugeRezoningProblem(method, mk; targets = zeros(6)).scale) == 1
    @test_throws r"^ArgumentError: the scale of the constraint \(k = 2, node 4\) of the gauge rezoning is zero" remap(
        method, mk; targets = zeros(6))
end

@testset "a constraint with negative or non-finite scale is refused" begin
    grid = PeriodicGrid(4.0, 4)
    plain, boxed = GaugeRezoning(grid), GaugeRezoning(grid; V_box = 5.0)
    x = [0.0, 0.0, 1.2, 1.5, 1.8, 2.2, 2.5, 2.8]
    v = [0.9, -1.1, 0.7, -0.6, 1.2, -0.8, 1.0, -1.3]
    w = [-1.0, -0.8, 1.0, 0.9, 1.1, 1.2, 0.8, 1.0]
    # node 1 is reached only by the two markers of negative weight on it: both of its scales are
    # negative, M_1^(0) = -1.8 and M_1^(2) = -1.778
    mk = Markers(x, v, w; m = 1.0)
    prob = GaugeRezoningProblem(plain, mk; targets = zeros(8))
    @test prob.scale[[1, 5]] ≈ [-1.8, -1.778] rtol=8eps()
    @test all(>(0), prob.scale[[2, 3, 4, 6, 7, 8]])
    for method in (plain, boxed)
        @test_throws r"^ArgumentError: the scale of the constraint \(k = 0, node 1\) of the gauge rezoning is negative" remap(
            method, mk; targets = zeros(8))
    end
    # a start that violates only the constraints of node 1 would read the residual 0
    @test_throws r"^ArgumentError: the scale of the constraint \(k = 0, node 1\) of the gauge rezoning is negative" gauge_newton(
        prob, 0.05, [0.3, -0.2, 0, 0, 0, 0, 0, 0], zeros(8))
    # a NaN velocity at x = 1.8 makes the energy scales of the nodes 2 and 3 NaN
    vn = [0.9, -1.1, 0.7, -0.6, NaN, -0.8, 1.0, -1.3]
    mkn = Markers(x, vn, abs.(w); m = 1.0)
    probn = GaugeRezoningProblem(plain, mkn; targets = zeros(8))
    @test findall(isnan, probn.scale) == [6, 7]
    for method in (plain, boxed)
        @test_throws r"^ArgumentError: the scale of the constraint \(k = 2, node 2\) of the gauge rezoning is not finite \(NaN\)" remap(
            method, mkn; targets = zeros(8))
    end
    @test_throws r"^ArgumentError: the scale of the constraint \(k = 2, node 2\) of the gauge rezoning is not finite \(NaN\)" gauge_newton(
        probn, 0.05, zeros(8), zeros(8))
    # an infinite scale is refused as not finite
    probi = GaugeRezoningProblem(plain, Markers(x, v, abs.(w); m = 1.0); targets = zeros(8))
    probi.scale[3] = Inf
    @test_throws r"^ArgumentError: the scale of the constraint \(k = 0, node 3\) of the gauge rezoning is not finite \(Inf\)" gauge_newton(
        probi, 0.05, zeros(8), zeros(8))
    # a negative weight whose node moments stay positive is admitted on both paths
    wp = [1.0, -0.3, 1.0, 0.9, 1.1, 1.2, 0.8, 1.0]
    mkp = Markers(x, v, wp; m = 1.0)
    @test all(>(0), GaugeRezoningProblem(plain, mkp; targets = zeros(8)).scale)
    for method in (plain, boxed)
        @test remap(method, mkp; targets = zeros(8)).info.τ == 1
    end
end

@testset "a remap with every marker on a node" begin
    # two markers on each node, v = ±1: the rows (0, i) and (2, i) of G at μ = 0 are −(1, 1)
    # and (1, 1) on the markers of node i, so G has rank 4 of 8; each group of cell and sign
    # holds one marker, so the targets are μ* = 0 and the remap is the identity
    x = repeat([0.0, 1.0, 2.0, 3.0]; inner = 2)
    v = repeat([1.0, -1.0], 4)
    mk = Markers(x, v, ones(8); m = 1.0)
    r = remap(GaugeRezoning(PeriodicGrid(4.0, 4)), mk)
    _, G = gauge_constraints(r.info.problem, zeros(8))
    @test rank(Matrix(G)) == 4
    @test r.info.τ == 1
    @test maximum(abs, r.info.μ) ≤ 8eps()
    @test r.markers.v ≈ mk.v rtol=8eps()
end

@testset "GaugeRezoning velocity-box barrier and gauge_moment_project" begin
    rng = Xoshiro(20261206)
    L, V = 4π, 6.0
    grid = PeriodicGrid(L, 16)
    N = 400
    xs = -L / 2 .+ L .* rand(rng, N)
    vs = clamp.(2.0 .* randn(rng, N), -5.5, 5.5)
    # Avoid exact zero speed
    vs = [abs(v) < 0.05 ? (v >= 0 ? 0.1 : -0.1) : v for v in vs]
    ws = (0.1 .+ exp.(-vs .^ 2 ./ 4)) .* (1.0 .+ 0.2 .* cos.(0.5 .* xs))
    ws .*= L / sum(ws)
    mk = Markers(xs, vs, ws; m = 1.0)

    # Boxed GaugeRezoning keeps all velocities inside [-V, V] and conserves grid moments
    r_box = remap(GaugeRezoning(grid; V_box = V), mk)
    @test r_box.info.τ > 0
    @test maximum(abs, r_box.markers.v) <= V
    @test isapprox(total_weight(r_box.markers), total_weight(mk); rtol = 1e-12)
    @test isapprox(total_momentum(r_box.markers), total_momentum(mk); atol = 1e-12,
        rtol = 1e-12)
    @test isapprox(kinetic_energy(r_box.markers), kinetic_energy(mk); rtol = 1e-12)
    @test maximum(abs, grid_moment(grid, r_box.markers, 0) .- grid_moment(grid, mk, 0)) <
          1e-12

    # Selective gap_threshold in GaugeRezoning uses selective targets, reduces gaps, and
    # conserves moments cleanly
    g_sel = GaugeRezoning(grid; K = (0, 2, 3), shape_order = 3, vel_weight = 1.0,
        target_relax = 0.25, gap_threshold = 2.0, V_box = V, μ_up_cap = 0.25,
        μ_dn_cap = 0.25, dτ0 = 0.5)
    @test g_sel.gap_threshold == 2.0
    r_sel = remap(g_sel, mk)
    @test r_sel.info.τ > 0
    @test maximum(abs, r_sel.markers.v) <= V
    expected_μstar = 0.25 .* gauge_targets(grid, mk.x, mk.v; gap_threshold = 2.0)
    prob_sel = GaugeRezoningProblem(g_sel, mk)
    @test prob_sel.μstar == gauge_targets(grid, mk.x, mk.v; gap_threshold = 2.0)
    @test count(iszero, r_sel.info.μstar) == count(iszero, expected_μstar)
    @test count(iszero, r_sel.info.μstar) > count(iszero, gauge_targets(grid, mk.x, mk.v))
    @test mean_gap_ratio(grid, r_sel.markers.x, r_sel.markers.v) <
          mean_gap_ratio(grid, mk.x, mk.v)
    @test isapprox(total_weight(r_sel.markers), total_weight(mk); rtol = 1e-12)
    @test isapprox(total_momentum(r_sel.markers), total_momentum(mk); atol = 1e-12,
        rtol = 1e-12)
    @test isapprox(kinetic_energy(r_sel.markers), kinetic_energy(mk); rtol = 1e-12)

    # Guards on GaugeRezoning box and selective target parameters
    @test_throws r"^ArgumentError: V_box must be positive" GaugeRezoning(grid; V_box = 0.0)
    @test_throws r"^ArgumentError: barrier must be finite and non-negative" GaugeRezoning(
        grid; barrier = -1e-5)
    @test_throws r"^ArgumentError: μ_up_cap must be finite and positive" GaugeRezoning(
        grid; μ_up_cap = 0.0)
    @test_throws r"^ArgumentError: μ_dn_cap must be finite and positive" GaugeRezoning(
        grid; μ_dn_cap = -1.0)
    for bad_gt in (-0.5, NaN, Inf)
        @test_throws r"^ArgumentError: gap_threshold must be finite and non-negative" GaugeRezoning(
            grid; gap_threshold = bad_gt)
    end

    # gauge_moment_project restores exact grid charge and kinetic energy after a perturbation
    # that increases kinetic energy while keeping canonical momenta unchanged
    w_pert = mk.w .* (0.75 .+ 0.15 .* sin.(0.5 .* xs))
    mk_pert = from_canonical(copy(mk.x), momentum(mk), w_pert; m = mk.m)
    @test abs(kinetic_energy(mk_pert) - kinetic_energy(mk)) / kinetic_energy(mk) > 0.1
    proj = gauge_moment_project(mk_pert, mk, grid; V_box = V)
    @test proj.τ == 1.0
    @test proj.dM < 1e-12
    @test proj.dK < 1e-12
    @test proj.dQ < 1e-12
    @test isapprox(total_momentum(proj.markers), total_momentum(mk); atol = 1e-12,
        rtol = 1e-12)
    @test maximum(abs, proj.markers.v) <= V
end
