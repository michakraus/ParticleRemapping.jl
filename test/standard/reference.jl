using ParticleRemapping
using Random: Xoshiro
using Test

# The message that `f()` throws as an exception of type `T`, as `showerror` prints it.
function shown(T, f)
    try
        f()
    catch e
        e isa T && return sprint(showerror, e)
        rethrow()
    end
    "no exception"
end

# The n × n cell centres of [−L/2, L/2) × [−V, V], i outer, j inner.
function lattice(n, L, V)
    dx, dv = L / n, 2V / n
    ([-L / 2 + (i - 0.5) * dx for i in 1:n for j in 1:n],
        [-V + (j - 0.5) * dv for i in 1:n for j in 1:n])
end

@testset "GridResample: the lumped variant" begin
    method = GridResample(; L = 2π, V = 3.0)
    @test method.projection.nX == 16 && method.projection.nV == 17
    @test method.density === nothing
    for (N, T) in ((900, 25), (144, 5))
        mk = wave_case(; N, T).markers
        r = remap(method, mk)
        a = r.markers
        @test abs(sum(a.w) - sum(mk.w)) <= 1e-14 * sum(mk.w)
        x, v = lattice(isqrt(N), 2π, 3.0)
        @test a.x == x && a.v == v
        @test r.info.variant === :lumped
        @test r.info.zero_weights == count(iszero, a.w)
        @test a.m == 1.2
        @test r.info.scale ≈ sum(mk.w) / r.info.raw_total
        N == 900 && @test r.info.zero_weights > 0
        N == 900 && @test isapprox(r.info.raw_total / sum(mk.w), 1.001076; rtol = 1e-6)
    end
    one = Markers(zeros(9), zeros(9), [1.0; zeros(8)])
    a = remap(method, one).markers
    x, v = lattice(3, 2π, 3.0)
    @test a.x == x && a.v == v
    @test abs(a.w[5] - 1) < 1e-14
    @test all(iszero, a.w[[1:4; 6:9]])
end

@testset "GridResample: the exact variant" begin
    case = wave_case(; N = 900, T = 25)
    mk = case.markers
    f = case.positive
    r = remap(GridResample(; L = 2π, V = 3.0, density = f), mk)
    x, v = lattice(30, 2π, 3.0)
    @test r.markers.x == x && r.markers.v == v
    @test isapprox(r.markers.w, f.(x, v) .* (sum(mk.w) / sum(f.(x, v))); rtol = 1e-12)
    @test r.info.variant === :exact
    @test r.info.zero_weights == 0
    hole = hole_case(; k = 4)
    r = remap(GridResample(; L = 2.0, V = 1.0, density = hole.positive), hole.markers)
    @test all(isapprox.(r.markers.w, 1 / 400; rtol = 1e-14))
    @test r.markers.m == 1.0
    # zero weights where the density vanishes
    r = remap(GridResample(; L = 2.0, V = 1.0, density = hole.represented), hole.markers)
    @test r.info.zero_weights == 200
    @test isapprox(sum(r.markers.w), 1; rtol = 1e-14)
end

@testset "GridResample: the edges" begin
    method = GridResample(; L = 2π, V = 2.5)
    for N in (150, 0)
        mk = Markers(zeros(N), zeros(N), ones(N))
        @test shown(ArgumentError, () -> remap(method, mk)) ==
              "ArgumentError: GridResample places an n × n lattice, so N must be a square " *
              "n^2 >= 1, got N = $N"
    end
    @test shown(ArgumentError, () -> remap(method, Markers(zeros(2, 16), zeros(2, 16),
        ones(16)))) == "ArgumentError: GridResample acts on 1D-1V markers"
    zero = GridResample(; L = 2π, V = 2.5, density = (x, v) -> 0.0)
    @test startswith(shown(DomainError, () -> remap(zero, wave_case(; N = 16).markers)),
        "DomainError with 0.0:\nGridResample needs a density that is positive at some " *
        "lattice point")
    # a marker beyond the box lands on the edge nodes of the hats and raises the top row: the
    # 4 × 4 lattice reads the nodes 3, 7, 11 and 15 of 17 in r, so the mass on the nodes 16 and
    # 17 leaves the raw total, and the scale c raises every other weight
    mk = wave_case(; N = 16, T = 1.25).markers
    k = argmin(mk.v)
    v = copy(mk.v)
    v[k] = 3.7
    out = Markers(mk.x, v, mk.w; m = mk.m)
    hp = method.projection
    g = ParticleRemapping.Projection.lumped_projection(hp, out.x ./ 2π, out.v ./ 2.5, out.w)
    g0 = ParticleRemapping.Projection.lumped_projection(hp, mk.x ./ 2π, mk.v ./ 2.5, mk.w)
    @test sum(g[:, 16:17]) > sum(g0[:, 16:17])
    a = remap(method, out).markers
    a0 = remap(method, mk).markers
    @test abs(sum(a.w) - sum(mk.w)) <= 1e-14 * sum(mk.w)
    top = a.v .== maximum(a.v)
    @test count(top) == 4
    @test sum(a.w[top]) > sum(a0.w[top])
end

@testset "ConservativeFEProjection: Q2 and Q1 moment conservation" begin
    case = wave_case(; N = 900, T = 25)
    mk = case.markers
    method = ConservativeFEProjection(; L = 2π, V = 3.0, nx = 8, nv = 8, order = 2)
    r = remap(method, mk)
    a = r.markers
    @test length(a) == length(mk)
    @test a.m == mk.m
    @test r.info.nx == 8 && r.info.nv == 8 && r.info.order == 2
    @test r.info.projection_residual < 1e-12
    @test isapprox(total_weight(a), total_weight(mk); rtol = 1e-13)
    @test isapprox(total_momentum(a), total_momentum(mk);
        atol = 1e-12 * total_weight(mk) * 3.0)
    @test isapprox(kinetic_energy(a), kinetic_energy(mk); rtol = 1e-13)
    @test r.info.V_eff >= 3.0
    @test r.info.negative_weights == count(<(0.0), a.w)

    # Order 1 (Q1) conserves total weight and momentum (1 and v lie in Q1)
    m1 = ConservativeFEProjection(; L = 2π, V = 3.0, nx = 8, nv = 8, order = 1)
    r1 = remap(m1, mk)
    @test isapprox(total_weight(r1.markers), total_weight(mk); rtol = 1e-13)
    @test isapprox(total_momentum(r1.markers), total_momentum(mk);
        atol = 1e-12 * total_weight(mk) * 3.0)

    # Out-of-box marker expands V_eff dynamically so all moments remain exact
    v_out = copy(mk.v)
    v_out[1] = 4.2
    mk_out = Markers(mk.x, v_out, mk.w; m = mk.m)
    ro = remap(method, mk_out)
    @test ro.info.V_eff == 4.2
    @test isapprox(total_weight(ro.markers), total_weight(mk_out); rtol = 1e-13)
    @test isapprox(total_momentum(ro.markers), total_momentum(mk_out);
        atol = 1e-12 * total_weight(mk_out) * 4.2)
    @test isapprox(kinetic_energy(ro.markers), kinetic_energy(mk_out); rtol = 1e-13)

    # Guards
    @test occursin(r"^ArgumentError: ConservativeFEProjection needs finite L > 0",
        shown(ArgumentError, () -> ConservativeFEProjection(; L = 0.0, V = 3.0)))
    @test occursin(r"^ArgumentError: ConservativeFEProjection needs finite V > 0",
        shown(ArgumentError, () -> ConservativeFEProjection(; L = 2π, V = -1.0)))
    @test occursin(r"^ArgumentError: ConservativeFEProjection needs nx >= 1",
        shown(ArgumentError, () -> ConservativeFEProjection(; L = 2π, V = 3.0, nx = 0)))
    @test occursin(r"^ArgumentError: ConservativeFEProjection needs nv >= 1",
        shown(ArgumentError, () -> ConservativeFEProjection(; L = 2π, V = 3.0, nv = 0)))
    @test occursin(r"^ArgumentError: ConservativeFEProjection needs order 1 or 2",
        shown(ArgumentError, () -> ConservativeFEProjection(; L = 2π, V = 3.0, order = 3)))
    @test occursin(r"^ArgumentError: ConservativeFEProjection places an n × n lattice",
        shown(ArgumentError, () -> remap(method, Markers(zeros(10), zeros(10), ones(10)))))
    @test occursin(r"^ArgumentError: ConservativeFEProjection needs lattice side",
        shown(ArgumentError, () -> remap(method, Markers(zeros(16), zeros(16), ones(16)))))
    # Symmetric cell-centre resonance at n == order * nx is rejected (A_x is rank-deficient),
    # while n == max(order * nx + 1, order * nv + 1) succeeds with full row rank.
    m_asym2 = ConservativeFEProjection(; L = 2π, V = 3.0, nx = 4, nv = 2, order = 2)
    @test occursin(r"^ArgumentError: ConservativeFEProjection needs lattice side",
        shown(ArgumentError, () -> remap(m_asym2, wave_case(; N = 64, T = 5).markers)))
    m_asym1 = ConservativeFEProjection(; L = 2π, V = 3.0, nx = 4, nv = 2, order = 1)
    @test occursin(r"^ArgumentError: ConservativeFEProjection needs lattice side",
        shown(ArgumentError, () -> remap(m_asym1, wave_case(; N = 16, T = 5).markers)))
    mk81 = wave_case(; N = 81, T = 5).markers
    r81 = remap(m_asym2, mk81)
    @test r81.info.projection_residual < 1e-12
    @test isapprox(total_weight(r81.markers), total_weight(mk81); rtol = 1e-13)
    @test isapprox(kinetic_energy(r81.markers), kinetic_energy(mk81); rtol = 1e-13)
    @test occursin(r"^ArgumentError: ConservativeFEProjection acts on 1D-1V markers",
        shown(ArgumentError, () -> remap(method, Markers(zeros(2, 16), zeros(2, 16), ones(16)))))
end

@testset "M4PrimeGridResample: 4th-order moment-preserving grid remeshing" begin
    L, V = 4π, 6.0
    method = M4PrimeGridResample(; L, V)
    # Interior markers well away from ±V conserve mass, momentum, and kinetic energy to round-off
    rng = Xoshiro(2026)
    n = 20
    N = n * n
    xs = -L / 2 .+ L .* rand(rng, N)
    vs = -3.0 .+ 6.0 .* rand(rng, N)
    ws = exp.(-vs .^ 2 ./ 2) .* (1.0 .+ 0.2 .* cos.(0.5 .* xs))
    ws .*= L / sum(ws)
    mk = Markers(xs, vs, ws; m = 1.0)
    r = remap(method, mk)
    @test length(r.markers) == N
    @test isapprox(total_weight(r.markers), total_weight(mk); rtol = 1e-13)
    @test isapprox(total_momentum(r.markers), total_momentum(mk); atol = 1e-13, rtol = 1e-13)
    @test isapprox(kinetic_energy(r.markers), kinetic_energy(mk); rtol = 1e-13)
    @test maximum(abs, r.markers.v) <= V
    @test r.info.negative_weights >= 0
    @test isfinite(r.info.min_weight)

    # Boundary-clamped markers still conserve total weight exactly
    mk_edge = Markers(xs, clamp.(2.0 .* vs, -V, V), ws; m = 1.0)
    r_edge = remap(method, mk_edge)
    @test isapprox(total_weight(r_edge.markers), total_weight(mk_edge); rtol = 1e-13)
    @test maximum(abs, r_edge.markers.v) <= V

    # Guards
    @test occursin(r"^ArgumentError: M4PrimeGridResample needs finite L > 0",
        shown(ArgumentError, () -> M4PrimeGridResample(; L = 0.0, V = 3.0)))
    @test occursin(r"^ArgumentError: M4PrimeGridResample needs finite V > 0",
        shown(ArgumentError, () -> M4PrimeGridResample(; L = 2π, V = -1.0)))
    @test occursin(r"^ArgumentError: M4PrimeGridResample places an n × n lattice",
        shown(ArgumentError, () -> remap(method, Markers(zeros(10), zeros(10), ones(10)))))
    @test occursin(r"^ArgumentError: M4PrimeGridResample acts on 1D-1V markers",
        shown(ArgumentError, () -> remap(method, Markers(zeros(2, 16), zeros(2, 16), ones(16)))))
end
