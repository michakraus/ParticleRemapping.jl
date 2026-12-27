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

# VlasovMethods' two-stream reference f₀ = (1 + α cos(k x)) v² e^{−v²/2}/√(2π) on [0, 4π).
f0(x, v) = (1 + 1e-3 * cos(0.5 * x)) * v^2 * exp(-v^2 / 2) / sqrt(2π)

# The n × n cell centres of [−2π, 2π) × [−5, 5], i outer, j inner, and f₀(x + 2π, v) dx dv.
function lattice(n)
    L, VL = 4π, 5.0
    dx, dv = L / n, 2VL / n
    x = [-L / 2 + (i - 0.5) * dx for i in 1:n for j in 1:n]
    v = [-VL + (j - 0.5) * dv for i in 1:n for j in 1:n]
    x, v, f0.(x .+ L / 2, v) .* (dx * dv)
end

# The equal-weight sample of P1, drawn by the algorithm of its definition.
function sample(N, seed)
    L, VL, α, k = 4π, 5.0, 1e-3, 0.5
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
    x, v
end

# Two constructions are equal field by field, down to the arrays and the numbers they hold.
function samefields(a, b)
    typeof(a) == typeof(b) || return false
    a isa Union{Number, Symbol, AbstractString, Nothing, AbstractArray} &&
        return isequal(a, b)
    a isa Function && return true  # the type, compared above, holds what a closure captures
    fieldcount(typeof(a)) == 0 && return a === b
    all(samefields(getfield(a, f), getfield(b, f)) for f in fieldnames(typeof(a)))
end

const KEYS = (:projection, :nonseparable, :spline, :gauge, :sliced, :grid_lumped)

@testset "P1: the lattice and its weights" begin
    for N in (900, 3600)
        case = N == 900 ? two_stream_case() : two_stream_case(; N)
        n = isqrt(N)
        x, v, raw = lattice(n)
        mk = case.markers
        @test mk.x == x
        @test mk.v == v
        c = mk.w[1] / raw[1]
        @test all(isapprox.(mk.w, c .* raw; rtol = 1e-14))
        @test isapprox(sum(mk.w), 4π; rtol = 1e-14)
        @test maximum(abs, mk.v) ≈ 5 * (1 - 1 / n)
        @test case isa StandardCase
        @test case.family === :P1
        @test case.experiment === :wave
        @test mk.m == 1
        @test case.L ≈ 4π
        @test case.V == 6.0
        @test case.parameters ==
              (; N, loader = :lattice, seed = 0, V = 6.0, VL = 5.0, α = 1e-3, k = 0.5,
            cells = 16, degree = 3, dt = 0.1, steps = 400, window = (10.0, 25.0),
            rate = 0.2592499317)
        @test case_density(case, :positive) isa Function
        @test case_outside(case, mk).count == 0
        N == 900 && @test isapprox(c, 1.000013946050365; rtol = 1e-12)
    end
    @test maximum(abs, two_stream_case().markers.v) ≈ 4.833333333333333
end

@testset "P1: the two densities" begin
    case = two_stream_case()
    mk = case.markers
    for f in (case_density(case, :represented), case_density(case, :positive))
        @test all(isapprox.(f.(mk.x, mk.v), f0.(mk.x .+ 2π, mk.v); rtol = 1e-14))
    end
    for (x, v) in ((0.0, 5.0), (1.0, -5.0))  # the cut keeps |v| = VL
        @test isapprox(case_density(case, :represented)(x, v), f0(x + 2π, v); rtol = 1e-14)
    end
    for (x, v) in ((0.0, 5.5), (1.0, -5.2))
        @test case_density(case, :represented)(x, v) == 0.0
        p = case_density(case, :positive)(x, v)
        @test p > 0
        @test isapprox(p, f0(x + 2π, v); rtol = 1e-14)
    end
    # extreme |v| above sqrt(floatmax(Float64)) ≈ 1.34e154 gives 0.0 rather than Inf * 0 = NaN
    wide_p1 = two_stream_case(; V = 1e160)
    for v_ext in (1e155, -1e155, 1e160, -1e300)
        @test case_density(wide_p1, :positive)(0.0, v_ext) === 0.0
        @test case_density(wide_p1, :represented)(0.0, v_ext) === 0.0
    end
end

@testset "P1: the guards" begin
    for N in (901, 0, 1, true)
        @test shown(ArgumentError, () -> two_stream_case(; N)) ==
              "ArgumentError: two_stream_case :lattice needs N = n^2 with n >= 2, got N = $N"
    end
    four = two_stream_case(; N = 4).markers
    @test length(four) == 4
    @test all(>(0), four.w)
    @test isapprox(sum(four.w), 4π; rtol = 1e-14)
    nine = two_stream_case(; N = 9).markers  # the middle row of an odd n lies on v = 0
    zero_weight = findall(==(0.0), nine.w)
    @test length(zero_weight) == 3
    @test all(==(0.0), nine.v[zero_weight])
    @test isapprox(sum(nine.w), 4π; rtol = 1e-14)
    @test shown(ArgumentError, () -> two_stream_case(; seed = 1)) ==
          "ArgumentError: two_stream_case :lattice is deterministic; its only seed is 0, got seed = 1"
    @test shown(ArgumentError, () -> two_stream_case(; loader = :grid)) ==
          "ArgumentError: two_stream_case needs loader :lattice or :sample, got :grid"
    vmax = maximum(abs, lattice(30)[2])
    @test shown(ArgumentError, () -> two_stream_case(; V = 4.8)) ==
          "ArgumentError: StandardCase needs every |v| <= V = 4.8, got max |v| = $vmax"
    @test shown(ArgumentError, () -> two_stream_case(; loader = :sample, N = 0)) ==
          "ArgumentError: two_stream_case :sample needs N >= 1 and a seed >= 0, got N = 0, seed = 0"
    @test shown(ArgumentError, () -> two_stream_case(; loader = :sample, seed = -1)) ==
          "ArgumentError: two_stream_case :sample needs N >= 1 and a seed >= 0, got N = 900, seed = -1"
    @test two_stream_case(; V = 5.0).V == 5.0
    @test two_stream_case(; V = 5).parameters.V === 5.0
    small = two_stream_case(; loader = :sample, N = 7)
    @test length(small.markers) == 7
end

@testset "P1: the sample, its truncation and its seeds" begin
    cases = Dict{Tuple{Int, Int}, Any}()
    for (N, seed) in ((900, 1), (900, 2), (200_000, 1))
        case = two_stream_case(; loader = :sample, N, seed)
        cases[(N, seed)] = case
        mk = case.markers
        x, v = sample(N, seed)
        @test mk.x == x
        @test mk.v == v
        @test all(==(4π / N), mk.w)
        @test all(s -> abs(s) <= 5, mk.v)
        @test all(s -> -2π <= s < 2π, mk.x)
        @test case.family === :P1
        @test case.markers.m == 1
        @test case.parameters ==
              (;
            N, loader = :sample, seed, V = 6.0, VL = 5.0, α = 1e-3, k = 0.5, cells = 16,
            degree = 3, dt = 0.1, steps = 400, window = (10.0, 25.0), rate = 0.2592499317)
    end
    @test cases[(900, 1)].markers.x != cases[(900, 2)].markers.x
    again = two_stream_case(; loader = :sample, N = 900, seed = 1).markers
    once = cases[(900, 1)].markers
    @test again.x == once.x && again.v == once.v && again.w == once.w
    lat = two_stream_case()
    smp = cases[(900, 1)]
    for (x, v) in ((0.3, 1.1), (0.0, 5.5), (-6.0, -2.0))
        @test case_density(smp, :represented)(x, v) == case_density(lat, :represented)(x, v)
        @test case_density(smp, :positive)(x, v) == case_density(lat, :positive)(x, v)
    end
end

@testset "pic_method: the keys, the box and the density" begin
    @test PIC_METHODS == KEYS
    case = two_stream_case()
    built = Dict(key => pic_method(key, case) for key in PIC_METHODS)
    for key in (:projection, :nonseparable)
        m = built[key]
        @test m isa ShiftedRemap
        @test m.shift ≈ 2π
        @test m.L ≈ 4π
        @test m.method.L ≈ 4π
        @test m.method.V == 6.0
        @test m.method.density === nothing
        @test m.method.target_exponent == 0.25
        @test m.method.projection.nX == 16 && m.method.projection.nV == 17
    end
    @test built[:projection].method isa KickDriftRemap
    @test built[:projection].method.maxit == 20
    ns = built[:nonseparable].method
    @test ns isa NonSeparableRemap
    @test (ns.nξ, ns.nv, ns.nℓ, ns.maxit) == (6, 7, 3, 5)
    for key in (:spline, :gauge, :sliced, :grid_lumped)
        @test samefields(built[key], case_method(key, case))
    end
    sl = built[:sliced]
    @test sl.Lx ≈ 2π
    # the target box of the sliced map is the largest |v| of the case's markers at t = 0
    @test sl.Vmax ≈ maximum(abs, case.markers.v) rtol = 8eps()
    @test sl.Vmax < 6.0
    @test (sl.B_v, sl.B_x) == (15, 90)
    gr = built[:grid_lumped]
    @test gr isa GridResample
    @test gr.V == 6.0
    @test gr.density === nothing
    wide = pic_method(:projection, two_stream_case(; V = 7.0))
    @test wide.method.V == 7.0
    @test wide.method.density === nothing
    @test pic_method(:nonseparable, two_stream_case(; V = 7.0)).method.V == 7.0
    # the comparison helper tells two boxes apart
    @test !samefields(pic_method(:grid_lumped, two_stream_case(; V = 7.0)), gr)
    # the sliced map takes its target box from the markers, which the box V = 7 does not move
    @test samefields(pic_method(:sliced, two_stream_case(; V = 7.0)), sl)
end

@testset "pic_method: the keys a run refuses" begin
    case = two_stream_case()
    keys = "(:projection, :nonseparable, :spline, :gauge, :sliced, :grid_lumped)"
    for key in (:transport, :grid_exact)
        @test shown(ArgumentError, () -> pic_method(key, case)) ==
              "ArgumentError: pic_method(:$key) needs the exact density, which a " *
              "particle-in-cell run knows only at t = 0; the keys are $keys"
    end
    @test shown(ArgumentError, () -> pic_method(:hole, case)) ==
          "ArgumentError: unknown construction :hole; the keys are $keys"
end

@testset "MomentMergeSplit: conservation, Bhatia-Davis containment, and splitting" begin
    # Even and odd nx, non-unit L, V, m; clustered markers so multiple cells exceed max_per_cell
    for (nx, L, V, m) in ((4, 4π, 6.0, 1.5), (3, 2π, 5.0, 1.2), (16, 4π, 6.0, 1.0),
        (5, 3.0, 4.0, 0.8))
        rng = Xoshiro(42 + nx)
        N = 120
        x = vcat(-L / 2 .+ 0.1 * L .* rand(rng, 60), -L / 2 .+ L .* rand(rng, 60))
        v = vcat(-0.5 .+ 1.2 .* rand(rng, 60), -0.8 * V .+ 1.6 * V .* rand(rng, 60))
        w = 0.2 .+ 2.0 .* rand(rng, N)
        mk = Markers(x, v, w; m)
        method = MomentMergeSplit(; L, V, nx, nv = 6, max_per_cell = 2)
        res = @inferred remap(method, mk)
        after = res.markers
        @test length(after) == N
        @test after.m == m
        @test res.info.merged_cells > 0
        @test res.info.merged_markers > 0
        @test res.info.split_markers > 0
        @test res.info.max_cell_count_before > 2
        @test all(>(0), after.w)
        @test all(vv -> abs(vv) <= V, after.v)
        @test all(xx -> -L / 2 <= xx < L / 2, after.x)
        @test abs(total_weight(after) - total_weight(mk)) / total_weight(mk) < 1e-13
        @test abs(total_momentum(after) - total_momentum(mk)) /
              (m * sum(abs.(mk.w) .* abs.(mk.v))) < 1e-13
        @test abs(kinetic_energy(after) - kinetic_energy(mk)) / kinetic_energy(mk) < 1e-13
        g = PeriodicGrid(L, nx)
        M_before = grid_moment(g, mk, 0)
        M_after = grid_moment(g, after, 0)
        @test maximum(abs, M_after .- M_before) / maximum(abs, M_before) < 1e-13
        # Bit-for-bit determinism
        res2 = remap(method, mk)
        @test res2.markers.x == after.x
        @test res2.markers.v == after.v
        @test res2.markers.w == after.w
        @test res2.info == res.info
    end

    # Skewed velocity cells where naive v̄ ± σ exits [-V, V] on upper and lower tails
    for sign_tail in (1.0, -1.0)
        L, V = 4π, 6.0
        # 8 markers near sign_tail * 5.9, 1 marker at 0.0 -> |v̄ ± σ| ≈ 7.10 > V = 6.0
        x = fill(-1.0, 9) .+ collect(0:8) .* 0.01
        v = sign_tail .* vcat(fill(5.9, 8), 0.0)
        w = fill(1.0, 9)
        mk = Markers(x, v, w; m = 1.3)
        method = MomentMergeSplit(; L, V, nx = 4, nv = 1, max_per_cell = 2)
        res = remap(method, mk)
        after = res.markers
        vmin, vmax = extrema(v)
        @test length(after) == 9
        @test all(vv -> vmin <= vv <= vmax, after.v)
        @test all(vv -> abs(vv) <= V, after.v)
        @test all(>(0), after.w)
        @test abs(total_weight(after) - total_weight(mk)) / total_weight(mk) < 1e-13
        @test abs(total_momentum(after) - total_momentum(mk)) /
              (mk.m * sum(abs.(mk.w) .* abs.(mk.v))) < 1e-13
        @test abs(kinetic_energy(after) - kinetic_energy(mk)) / kinetic_energy(mk) < 1e-13
        g = PeriodicGrid(L, 4)
        @test maximum(abs, grid_moment(g, after, 0) .- grid_moment(g, mk, 0)) /
              maximum(abs, grid_moment(g, mk, 0)) < 1e-13
    end

    # Interior skewed 3-point cell (strictly v_min < v_1 < v̄ < v_2 = v_max)
    mk_skew = Markers([-0.5, -0.45, -0.4], [0.0, 5.5, 5.9], [0.5, 3.0, 5.0]; m = 1.0)
    res_skew = remap(MomentMergeSplit(; L = 4π, V = 6.0, nx = 4, nv = 1, max_per_cell = 2),
        mk_skew)
    @test length(res_skew.markers) == 3
    @test all(vv -> 0.0 <= vv <= 5.9, res_skew.markers.v)
    @test abs(total_weight(res_skew.markers) - total_weight(mk_skew)) /
          total_weight(mk_skew) < 1e-13
    @test abs(total_momentum(res_skew.markers) - total_momentum(mk_skew)) /
          sum(abs.(mk_skew.w) .* abs.(mk_skew.v)) < 1e-13
    @test abs(kinetic_energy(res_skew.markers) - kinetic_energy(mk_skew)) /
          kinetic_energy(mk_skew) < 1e-13

    # Zero-variance cell (including non-dyadic weights where v̄ differs from v by 1 ulp,
    # and extreme weight ratio where v̄ rounds to v_max)
    mk_zv = Markers([-0.2, -0.15, -0.1, -0.05], fill(1.25, 4), [0.2, 0.5, 0.8, 1.5]; m = 1.0)
    res_zv = remap(MomentMergeSplit(; L = 2π, V = 4.0, nx = 4, nv = 4, max_per_cell = 2),
        mk_zv)
    @test res_zv.info.merged_cells == 1
    @test res_zv.info.merged_markers == 4
    @test res_zv.info.split_markers == 2
    @test all(==(1.25), res_zv.markers.v)
    @test abs(total_weight(res_zv.markers) - total_weight(mk_zv)) / total_weight(mk_zv) <
          1e-13
    @test abs(kinetic_energy(res_zv.markers) - kinetic_energy(mk_zv)) /
          kinetic_energy(mk_zv) < 1e-13
    mk_zv_nd = Markers([-0.2, -0.15, -0.1], fill(-4.0, 3), [0.1, 0.3, 0.7]; m = 1.0)
    res_zv_nd = remap(
        MomentMergeSplit(; L = 2π, V = 4.0, nx = 4, nv = 4, max_per_cell = 2),
        mk_zv_nd)
    @test all(isfinite, res_zv_nd.markers.v) && all(isfinite, res_zv_nd.markers.w)
    @test all(==(-4.0), res_zv_nd.markers.v)
    @test all(>(0), res_zv_nd.markers.w)
    mk_ext = Markers([-0.2, -0.15, -0.1], [3.0, 3.0, 0.0], [1.0, 1.0, 1e-20]; m = 1.0)
    res_ext = remap(MomentMergeSplit(; L = 2π, V = 4.0, nx = 4, nv = 1, max_per_cell = 2),
        mk_ext)
    @test all(isfinite, res_ext.markers.v) && all(isfinite, res_ext.markers.w)
    @test all(vv -> 0.0 <= vv <= 3.0, res_ext.markers.v)
    @test all(>(0), res_ext.markers.w)

    # No cell exceeds max_per_cell -> untouched
    mk_sparse = Markers([-1.5, 0.5, 1.5], [-2.0, 0.2, 2.0], [1.0, 2.0, 3.0]; m = 1.0)
    res_sparse = remap(
        MomentMergeSplit(; L = 4.0, V = 3.0, nx = 4, nv = 4, max_per_cell = 2),
        mk_sparse)
    @test res_sparse.info.merged_cells == 0
    @test res_sparse.info.merged_markers == 0
    @test res_sparse.info.split_markers == 0
    @test res_sparse.info.max_cell_count_before == 1
    @test abs(total_weight(res_sparse.markers) - total_weight(mk_sparse)) < 1e-14

    # Out-of-box pass-through (even when heavier than in-box markers)
    mk_oob = Markers(
        [-0.3, -0.25, -0.2, -0.15, 0.5, -1.2],
        [0.1, 0.2, 0.3, 0.4, 7.5, -8.0],
        [1.0, 1.2, 1.4, 1.6, 100.0, 50.0];
        m = 1.0)
    res_oob = remap(MomentMergeSplit(; L = 4.0, V = 3.0, nx = 4, nv = 4, max_per_cell = 2),
        mk_oob)
    after_oob = res_oob.markers
    @test length(after_oob) == 6
    oob_idx = findall(vv -> abs(vv) > 3.0, after_oob.v)
    @test length(oob_idx) == 2
    @test sort(after_oob.v[oob_idx]) == [-8.0, 7.5]
    @test sort(after_oob.w[oob_idx]) == [50.0, 100.0]
    @test abs(total_weight(after_oob) - total_weight(mk_oob)) / total_weight(mk_oob) < 1e-13
    @test abs(kinetic_energy(after_oob) - kinetic_energy(mk_oob)) / kinetic_energy(mk_oob) <
          1e-13
    g4 = PeriodicGrid(4.0, 4)
    @test maximum(abs, grid_moment(g4, after_oob, 0) .- grid_moment(g4, mk_oob, 0)) /
          maximum(abs, grid_moment(g4, mk_oob, 0)) < 1e-13

    # Float32 precision preservation
    mk32 = Markers(Float32[-0.3, -0.2, -0.1, -0.05], Float32[0.1, 0.3, 0.5, 0.7],
        Float32[1.0, 1.5, 2.0, 2.5]; m = 1.0f0)
    res32 = @inferred remap(
        MomentMergeSplit(; L = 4.0f0, V = 3.0f0, nx = 4, nv = 2, max_per_cell = 2), mk32)
    @test eltype(res32.markers.x) === Float32
    @test eltype(res32.markers.v) === Float32
    @test eltype(res32.markers.w) === Float32

    # max_per_cell > 2: merging n_c > max_per_cell frees (n_c - 2) slots, not (n_c - max_per_cell)
    mk_mpc = Markers(
        [0.1, 0.2, 0.3, 0.4, 0.5, 2.2, 2.5, 2.8, 3.1, 3.4],
        [-0.5, -0.4, -0.3, -0.2, -0.1, -0.5, 0.5, -0.5, 0.5, 0.6],
        collect(1.0:10.0) ./ 55.0;
        m = 1.1)
    res_mpc = remap(MomentMergeSplit(; L = 4.0, V = 2.0, nx = 2, nv = 2, max_per_cell = 4),
        mk_mpc)
    @test length(res_mpc.markers) == length(mk_mpc)
    @test res_mpc.info.merged_cells == 1
    @test res_mpc.info.merged_markers == 5
    @test res_mpc.info.split_markers == 3
    @test res_mpc.info.max_cell_count_before == 5
    @test abs(total_weight(res_mpc.markers) - total_weight(mk_mpc)) /
          total_weight(mk_mpc) < 1e-13
    @test abs(total_momentum(res_mpc.markers) - total_momentum(mk_mpc)) /
          (mk_mpc.m * sum(abs.(mk_mpc.w) .* abs.(mk_mpc.v))) < 1e-13
    @test abs(kinetic_energy(res_mpc.markers) - kinetic_energy(mk_mpc)) /
          kinetic_energy(mk_mpc) < 1e-13
    g_mpc = PeriodicGrid(4.0, 2)
    @test maximum(abs, grid_moment(g_mpc, res_mpc.markers, 0) .-
                       grid_moment(g_mpc, mk_mpc, 0)) /
          maximum(abs, grid_moment(g_mpc, mk_mpc, 0)) < 1e-13

    # Skewed Float64 and Float32 cells where unguarded v_c ± Δ overshoots [v_min, v_max] by 1 ULP
    m64_bd = MomentMergeSplit(; L = 4π, V = 6.0, nx = 3, nv = 1, max_per_cell = 2)
    mk64_lo = Markers(
        [-1.0, -0.99, -0.98, -0.97],
        [-6.0, -6.0, -6.0, 5.933866872436175],
        [1.0e-9, 1.0e-11, 1.0e-15, 1.0e-6];
        m = 1.3)
    r64_lo = remap(m64_bd, mk64_lo)
    @test all(vv -> -6.0 <= vv <= 6.0, r64_lo.markers.v)
    @test all(>(0), r64_lo.markers.w)
    @test abs(total_weight(r64_lo.markers) - total_weight(mk64_lo)) /
          total_weight(mk64_lo) < 1e-13
    @test abs(total_momentum(r64_lo.markers) - total_momentum(mk64_lo)) /
          (mk64_lo.m * sum(abs.(mk64_lo.w) .* abs.(mk64_lo.v))) < 1e-13
    @test abs(kinetic_energy(r64_lo.markers) - kinetic_energy(mk64_lo)) /
          kinetic_energy(mk64_lo) < 1e-13

    mk64_hi = Markers(
        fill(-1.0, 8) .+ collect(0:7) .* 0.005,
        [6.0, 6.0, 6.0, 6.0, 6.0, 6.0, 6.0, -5.999745703243858],
        [0.1, 1.0e-13, 1.0e-8, 1.0e-14, 0.001, 1.0e-6, 0.0001, 1.0];
        m = 1.3)
    r64_hi = remap(m64_bd, mk64_hi)
    @test all(vv -> -6.0 <= vv <= 6.0, r64_hi.markers.v)
    @test all(>(0), r64_hi.markers.w)
    @test abs(total_weight(r64_hi.markers) - total_weight(mk64_hi)) /
          total_weight(mk64_hi) < 1e-13
    @test abs(total_momentum(r64_hi.markers) - total_momentum(mk64_hi)) /
          (mk64_hi.m * sum(abs.(mk64_hi.w) .* abs.(mk64_hi.v))) < 1e-13
    @test abs(kinetic_energy(r64_hi.markers) - kinetic_energy(mk64_hi)) /
          kinetic_energy(mk64_hi) < 1e-13

    m32_bd = MomentMergeSplit(;
        L = Float32(4π), V = 6.0f0, nx = 3, nv = 1, max_per_cell = 2)
    mk32_bd = Markers(
        Float32[-0.9859388, -0.9513305, -0.99352634, -0.99063176, -0.99302244,
            -0.958311, -0.99444526, -0.98609436, -0.99978685, -0.95862675],
        Float32[6.0, 6.0, 6.0, 6.0, 6.0, 6.0, 6.0, 6.0, 6.0, -5.901064],
        Float32[0.001, 1.0f-5, 0.01, 1.0f-12, 0.0001, 1.0f-7, 0.01, 0.01, 1.0f-10, 1.0];
        m = 1.3f0)
    r32_bd = remap(m32_bd, mk32_bd)
    @test all(vv -> -6.0f0 <= vv <= 6.0f0, r32_bd.markers.v)
    @test all(>(0), r32_bd.markers.w)
    @test abs(total_weight(r32_bd.markers) - total_weight(mk32_bd)) /
          total_weight(mk32_bd) < 16 * eps(Float32)
    @test abs(total_momentum(r32_bd.markers) - total_momentum(mk32_bd)) /
          (mk32_bd.m * sum(abs.(mk32_bd.w) .* abs.(mk32_bd.v))) < 16 * eps(Float32)
    @test abs(kinetic_energy(r32_bd.markers) - kinetic_energy(mk32_bd)) /
          kinetic_energy(mk32_bd) < 16 * eps(Float32)

    # Extreme scales: Float32 s = 1f30, Float64 V = 0.75*floatmax, Float32 V = floatmax,
    # Float64 v ~ 1e155 finite-K, subnormal V, and split-boundary cell containment
    s32 = 1.0f30
    mk32_huge = Markers(
        Float32[-π * s32, -π * s32 * 0.99f0, -π * s32 * 0.98f0],
        Float32[0s32, 2s32, 5s32],
        Float32[1s32, 2s32, 3s32];
        m = 1.0f0)
    r32_huge = remap(MomentMergeSplit(; L = Float32(4π) * s32, V = 6s32, nx = 4, nv = 2),
        mk32_huge)
    @test all(isfinite, r32_huge.markers.x) && all(isfinite, r32_huge.markers.v) &&
          all(isfinite, r32_huge.markers.w)
    @test all(>(0), r32_huge.markers.w)
    @test all(vv -> abs(vv) <= 6s32, r32_huge.markers.v)

    V_big64 = 0.75 * floatmax(Float64)
    mk_bigV64 = Markers([-0.5, -0.4, -0.3], [0.5 * floatmax(Float64), 0.1, 0.2],
        [1.0, 2.0, 3.0]; m = 1.0)
    r_bigV64 = remap(MomentMergeSplit(; L = 4.0, V = V_big64, nx = 4, nv = 2), mk_bigV64)
    @test all(isfinite, r_bigV64.markers.x) && all(isfinite, r_bigV64.markers.v) &&
          all(isfinite, r_bigV64.markers.w)
    @test all(vv -> abs(vv) <= V_big64, r_bigV64.markers.v)

    # Opposite-sign velocities near floatmax (v_a - v_bar overflows without s_v scaling)
    mk_opp64 = Markers([-0.5, -0.4, -0.3],
        [-0.7 * floatmax(Float64), -0.7 * floatmax(Float64), 0.7 * floatmax(Float64)],
        [10.0, 10.0, 1.0]; m = 1.0)
    r_opp64 = remap(MomentMergeSplit(; L = 4.0, V = V_big64, nx = 4, nv = 1), mk_opp64)
    @test all(isfinite, r_opp64.markers.x) && all(isfinite, r_opp64.markers.v) &&
          all(isfinite, r_opp64.markers.w)
    @test all(vv -> abs(vv) <= V_big64, r_opp64.markers.v)

    # Huge weights whose cell sum exceeds floatmax(Float32) while each split daughter is finite
    w_big32 = 0.4f0 * floatmax(Float32)
    mk_bigW32 = Markers(Float32[-0.5, -0.4, -0.3], Float32[0.1, 0.2, 0.3],
        Float32[w_big32, w_big32, w_big32]; m = 1.0f0)
    r_bigW32 = remap(MomentMergeSplit(; L = 4.0f0, V = 3.0f0, nx = 4, nv = 2), mk_bigW32)
    @test all(isfinite, r_bigW32.markers.x) && all(isfinite, r_bigW32.markers.v) &&
          all(isfinite, r_bigW32.markers.w)
    @test all(>(0), r_bigW32.markers.w)

    V_big32 = floatmax(Float32)
    mk_bigV32 = Markers(Float32[-0.5, -0.4, -0.3], Float32[0.5f0 * V_big32, 0.1f0, 0.2f0],
        Float32[1.0, 2.0, 3.0]; m = 1.0f0)
    r_bigV32 = remap(MomentMergeSplit(; L = 4.0f0, V = V_big32, nx = 4, nv = 2), mk_bigV32)
    @test all(isfinite, r_bigV32.markers.x) && all(isfinite, r_bigV32.markers.v) &&
          all(isfinite, r_bigV32.markers.w)

    s64 = 1e155
    mk_k155 = Markers([-0.5, -0.4, -0.3], [0.0, 1.0 * s64, 2.0 * s64],
        [1e-20, 1e-20, 1e-20]; m = 1.0)
    r_k155 = remap(MomentMergeSplit(; L = 4.0, V = 3.0 * s64, nx = 4, nv = 2), mk_k155)
    ke_in_155 = 0.5 * s64 * sum((w * (v / s64)) * v for (w, v) in zip(mk_k155.w, mk_k155.v))
    ke_out_155 = 0.5 * s64 *
                 sum((w * (v / s64)) * v
                 for (w, v) in zip(r_k155.markers.w, r_k155.markers.v))
    @test abs(ke_out_155 - ke_in_155) / ke_in_155 < 1e-13

    V_sub = nextfloat(0.0)
    mk_sub = Markers([-0.5, -0.4, -0.3], [-V_sub, 0.0, V_sub], [1.0, 2.0, 3.0]; m = 1.0)
    r_sub = remap(MomentMergeSplit(; L = 4.0, V = V_sub, nx = 4, nv = 2), mk_sub)
    @test all(isfinite, r_sub.markers.x) && all(isfinite, r_sub.markers.v) &&
          all(isfinite, r_sub.markers.w)

    # Split daughter stays strictly inside the split marker's PeriodicGrid cell near x_hi
    g_edge = PeriodicGrid(3.0, 3)
    x_edge_hi = prevfloat(1.0)
    mk_edge = Markers(
        [0.1, 0.2, 0.3, x_edge_hi],
        [0.1, 0.2, 0.3, -0.5],
        [1.0, 1.0, 1.0, 100.0];
        m = 1.0)
    r_edge = remap(MomentMergeSplit(; L = 3.0, V = 2.0, nx = 3, nv = 2, max_per_cell = 2),
        mk_edge)
    @test all(xx -> cellof(g_edge, xx) == 1, r_edge.markers.x)
    @test maximum(abs, grid_moment(g_edge, r_edge.markers, 0) .-
                       grid_moment(g_edge, mk_edge, 0)) /
          maximum(abs, grid_moment(g_edge, mk_edge, 0)) < 1e-13

    # Non-symplecticity on a merging cell
    method_ns = MomentMergeSplit(; L = 4.0, V = 3.0, nx = 4, nv = 2, max_per_cell = 2)
    x0 = [0.2, 0.35, 0.5, 0.65, 1.5, -1.5]
    v0 = [0.2, 0.5, 0.9, 1.3, -0.8, 0.6]
    w0 = [0.6, 0.9, 1.1, 1.4, 2.5, 1.8]
    z_xvw = vcat(([x0[a], v0[a], w0[a]] for a in 1:6)...)
    function phi_xvw(z)
        xs = [z[3a - 2] for a in 1:6]
        vs = [z[3a - 1] for a in 1:6]
        ws = [z[3a] for a in 1:6]
        out = remap(method_ns, Markers(xs, vs, ws; m = 1.0)).markers
        vcat(([out.x[a], out.v[a], out.w[a]] for a in 1:6)...)
    end
    @test pullback_residual(phi_xvw, z_xvw; m = 1.0, jacobian = fd_jacobian) > 0.1
    z_xp = pack(x0, w0 .* v0)
    function map_xp(z)
        xs = z[1:6]
        ps = z[7:12]
        out = remap(method_ns, from_canonical(xs, ps, w0; m = 1.0)).markers
        pack(out.x, momentum(out))
    end
    defect, _ = symplecticity_defect(map_xp, z_xp; jacobian = fd_jacobian)
    @test defect > 0.1
end

@testset "MomentMergeSplit: guards" begin
    for badL in (0.0, -1.0, NaN, Inf)
        @test occursin(r"^ArgumentError: MomentMergeSplit needs finite L > 0",
            shown(ArgumentError, () -> MomentMergeSplit(; L = badL, V = 3.0)))
    end
    for badV in (0.0, -2.0, NaN, Inf)
        @test occursin(r"^ArgumentError: MomentMergeSplit needs finite V > 0",
            shown(ArgumentError, () -> MomentMergeSplit(; L = 4.0, V = badV)))
    end
    @test occursin(r"^ArgumentError: MomentMergeSplit needs nx >= 1",
        shown(ArgumentError, () -> MomentMergeSplit(; L = 4.0, V = 3.0, nx = 0)))
    @test occursin(r"^ArgumentError: MomentMergeSplit needs nv >= 1",
        shown(ArgumentError, () -> MomentMergeSplit(; L = 4.0, V = 3.0, nv = 0)))
    @test occursin(r"^ArgumentError: MomentMergeSplit needs max_per_cell >= 2",
        shown(ArgumentError, () -> MomentMergeSplit(; L = 4.0, V = 3.0, max_per_cell = 1)))
    @test occursin(r"^ArgumentError: MomentMergeSplit grid size nx \* nv overflows Int",
        shown(ArgumentError,
            () -> MomentMergeSplit(; L = 4.0, V = 3.0, nx = typemax(Int), nv = 2)))

    m = MomentMergeSplit(; L = 4.0, V = 3.0, nx = 4, nv = 4)
    @test occursin(r"^ArgumentError: MomentMergeSplit acts on 1D-1V markers$",
        shown(ArgumentError, () -> remap(m, Markers(ones(2, 4), ones(2, 4), ones(4)))))
    @test occursin(r"^ArgumentError: MomentMergeSplit needs at least one marker$",
        shown(ArgumentError, () -> remap(m, Markers(Float64[], Float64[], Float64[]))))
    @test occursin(r"^ArgumentError: MomentMergeSplit needs finite",
        shown(ArgumentError, () -> remap(m, Markers([NaN], [0.0], [1.0]))))
    @test occursin(r"^ArgumentError: MomentMergeSplit needs finite",
        shown(ArgumentError, () -> remap(m, Markers([0.0], [Inf], [1.0]))))
    @test occursin(r"^ArgumentError: MomentMergeSplit needs finite",
        shown(ArgumentError, () -> remap(m, Markers([0.0], [0.0], [NaN]))))
    @test occursin(
        r"^DomainError with 0\.0:\nMomentMergeSplit needs positive marker weights",
        shown(DomainError, () -> remap(m, Markers([0.0, 0.5], [0.1, 0.2], [1.0, 0.0]))))
    @test occursin(
        r"^DomainError with -0\.5:\nMomentMergeSplit needs positive marker weights",
        shown(DomainError, () -> remap(m, Markers([0.0, 0.5], [0.1, 0.2], [1.0, -0.5]))))
end

@testset "P3: landau_damping_case, densities, sample, and guards" begin
    case = landau_damping_case()
    mk = case.markers
    @test case isa StandardCase
    @test case.family === :P3
    @test case.experiment === :wave
    @test case.L ≈ 4π
    @test case.V == 6.0
    @test mk.m == 1.0
    @test length(mk) == 900
    @test all(>(0), mk.w)
    @test isapprox(sum(mk.w), 4π; rtol = 1e-14)
    @test all(vv -> abs(vv) <= 5.0, mk.v)
    @test all(xx -> -2π <= xx < 2π, mk.x)
    @test case.parameters ==
          (; N = 900, loader = :lattice, seed = 0, V = 6.0, VL = 5.0, α = 0.5, k = 0.5,
        cells = 16, degree = 3, dt = 0.1, steps = 2500, window = (0.0, 20.0),
        rate = nothing)

    f_landau(x, v, α, k, L) = (1 + α * cos(k * (x + L / 2))) * exp(-v^2 / 2) / sqrt(2π)
    for (x, v) in ((0.0, 0.0), (1.1, 2.3), (-3.0, -5.0))
        ref = f_landau(x, v, 0.5, 0.5, 4π)
        @test isapprox(case_density(case, :represented)(x, v), ref; rtol = 1e-14)
        @test isapprox(case_density(case, :positive)(x, v), ref; rtol = 1e-14)
    end
    for (x, v) in ((0.0, 5.5), (-1.2, -5.2))
        @test case_density(case, :represented)(x, v) == 0.0
        @test isapprox(case_density(case, :positive)(x, v), f_landau(x, v, 0.5, 0.5, 4π);
            rtol = 1e-14)
    end

    # Non-default α and k
    custom = landau_damping_case(; N = 16, α = 0.2, k = 0.4, V = 7.0)
    @test custom.L ≈ 2π / 0.4
    @test custom.V == 7.0
    @test custom.parameters.α === 0.2 && custom.parameters.k === 0.4
    @test isapprox(sum(custom.markers.w), custom.L; rtol = 1e-14)

    # Sample loader
    s1 = landau_damping_case(; N = 150, loader = :sample, seed = 7)
    s1b = landau_damping_case(; N = 150, loader = :sample, seed = 7)
    s2 = landau_damping_case(; N = 150, loader = :sample, seed = 8)
    @test s1.markers.x == s1b.markers.x && s1.markers.v == s1b.markers.v
    @test s1.markers.x != s2.markers.x
    @test all(==(4π / 150), s1.markers.w)
    @test all(vv -> abs(vv) <= 5.0, s1.markers.v)
    @test all(xx -> -2π <= xx < 2π, s1.markers.x)

    # Guards
    for badN in (0, 1, 3, 5)
        @test occursin(
            r"^ArgumentError: landau_damping_case :lattice needs N = n\^2 with n >= 2",
            shown(ArgumentError, () -> landau_damping_case(; N = badN)))
    end
    @test occursin(r"^ArgumentError: landau_damping_case :lattice is deterministic",
        shown(ArgumentError, () -> landau_damping_case(; seed = 1)))
    @test occursin(r"^ArgumentError: landau_damping_case needs loader :lattice or :sample",
        shown(ArgumentError, () -> landau_damping_case(; loader = :grid)))
    @test occursin(
        r"^ArgumentError: landau_damping_case :sample needs N >= 1 and a seed >= 0",
        shown(ArgumentError, () -> landau_damping_case(; loader = :sample, N = 0)))
    @test occursin(
        r"^ArgumentError: landau_damping_case :sample needs N >= 1 and a seed >= 0",
        shown(ArgumentError, () -> landau_damping_case(; loader = :sample, seed = -1)))
    for badk in (0.0, -0.5, NaN, Inf)
        @test occursin(r"^ArgumentError: landau_damping_case needs finite k > 0",
            shown(ArgumentError, () -> landau_damping_case(; k = badk)))
    end
    for badα in (1.0, -1.0, 1.2, NaN, Inf)
        @test occursin(
            r"^ArgumentError: landau_damping_case needs finite α with \|α\| < 1",
            shown(ArgumentError, () -> landau_damping_case(; α = badα)))
    end
    @test occursin(r"^ArgumentError: StandardCase needs every \|v\| <= V = 4\.0",
        shown(ArgumentError, () -> landau_damping_case(; V = 4.0)))
end

@testset "LONG_PIC_METHODS and long_pic_method" begin
    @test LONG_PIC_METHODS ==
          (:projection, :nonseparable, :gauge, :sliced, :grid_lumped, :moment_merge_split)
    @test PIC_METHODS == KEYS
    for case in (two_stream_case(), landau_damping_case())
        for key in (:projection, :nonseparable, :gauge, :sliced, :grid_lumped)
            @test samefields(long_pic_method(key, case), pic_method(key, case))
        end
        mms = long_pic_method(:moment_merge_split, case)
        @test mms isa MomentMergeSplit
        @test mms.L == case.L
        @test mms.V == case.V
        @test mms.nx == case.parameters.cells
        @test mms.nv == 8
        @test mms.max_per_cell == 2
        for bad in (:spline, :transport, :grid_exact, :bogus)
            @test occursin(r"^ArgumentError: unknown long PIC construction",
                shown(ArgumentError, () -> long_pic_method(bad, case)))
        end
    end

    # Custom StandardCase with parameters.cells != 16 and one without :cells (checkerboard -> 8)
    base_c = landau_damping_case(; N = 16)
    case_c5 = StandardCase(:P3, merge(base_c.parameters, (; cells = 5)),
        base_c.markers, base_c.L, base_c.V, base_c.represented, base_c.positive, :wave)
    mms_c5 = long_pic_method(:moment_merge_split, case_c5)
    @test mms_c5 isa MomentMergeSplit
    @test mms_c5.nx == 5
    @test mms_c5.nv == 8
    @test mms_c5.max_per_cell == 2

    case_nocells = StandardCase(:P3, (; N = 16), base_c.markers, base_c.L, base_c.V,
        base_c.represented, base_c.positive, :checkerboard)
    mms_nocells = long_pic_method(:moment_merge_split, case_nocells)
    @test mms_nocells isa MomentMergeSplit
    @test mms_nocells.nx == 8
end

@testset "realistic_pic_case and stratified_weighted_markers" begin
    # Module-qualified only (no new top-level exports)
    for sym in (:realistic_pic_case, :stratified_weighted_markers, :AbstractRemapTrigger,
        :FixedCadenceTrigger, :AdaptiveDistortionTrigger, :should_remap,
        :REALISTIC_PIC_METHODS, :realistic_pic_method, :run_realistic_pic,
        :run_continuum_reference)
        @test sym ∉ names(ParticleRemapping)
    end

    expected_meta = Dict(
        :two_stream => (L = 4π, V = 6.0, k = 0.5, gamma = 0.2258),
        :nonlinear_landau => (L = 4π, V = 6.0, k = 0.5, gamma = -0.1533),
        :linear_landau => (L = 4π, V = 6.0, k = 0.5, gamma = -0.1533),
        :bump_on_tail => (L = 2π / 0.3, V = 10.0, k = 0.3, gamma = 0.17)
    )

    # Independent midpoint quadrature on [0, L) × [-V, V]
    function midpoint_mass(f, L, V; nqx = 128, nqv = 256)
        hx, hv = L / nqx, 2V / nqv
        s = 0.0
        for j in 1:nqv
            vj = -V + (j - 0.5) * hv
            for i in 1:nqx
                xi = (i - 0.5) * hx
                s += f(xi, vj)
            end
        end
        s * hx * hv
    end

    for name in (:two_stream, :nonlinear_landau, :linear_landau, :bump_on_tail)
        meta = expected_meta[name]
        for N in (100, 2500)
            c = ParticleRemapping.realistic_pic_case(name; N, seed = 1234, nx = 8,
                dt = 0.05, tfinal = 2.0)
            @test c.name === name
            @test !isempty(c.title)
            @test c.L ≈ meta.L
            @test c.V == meta.V
            @test c.k == meta.k
            @test c.gamma_analytic == meta.gamma
            @test c.nx == 8
            @test c.dt == 0.05
            @test c.tfinal == 2.0
            @test c.seed == 1234

            mk = c.markers
            @test length(mk) == N
            @test mk.m == 1.0
            # Strictly inside [-L/2, L/2) × [-V, V]
            @test all(x -> -c.L / 2 < x < c.L / 2, mk.x)
            @test all(v -> -c.V < v < c.V, mk.v)
            # Strictly positive varying weights normalised to midpoint quadrature M0
            @test all(w -> isfinite(w) && w > 0.0, mk.w)
            @test maximum(mk.w) > minimum(mk.w)
            M0 = midpoint_mass(c.f, c.L, c.V)
            @test isapprox(sum(mk.w), M0; rtol = 1e-12)

            # One marker strictly inside each stratified cell, and jittered across cells
            n = isqrt(N)
            dx, dv = c.L / n, 2 * c.V / n
            centres_x = [-c.L / 2 + (i - 0.5) * dx for i in 1:n for j in 1:n]
            centres_v = [-c.V + (j - 0.5) * dv for i in 1:n for j in 1:n]
            @test all(k -> abs(mk.x[k] - centres_x[k]) < 0.5 * dx, 1:N)
            @test all(k -> abs(mk.v[k] - centres_v[k]) < 0.5 * dv, 1:N)
            @test count(k -> abs(mk.x[k] - centres_x[k]) > 1e-3 * dx, 1:N) > N ÷ 2
            @test count(k -> abs(mk.v[k] - centres_v[k]) > 1e-3 * dv, 1:N) > N ÷ 2
        end

        # Seed reproducibility vs seed variation
        c1 = ParticleRemapping.realistic_pic_case(name; N = 100, seed = 42)
        c1b = ParticleRemapping.realistic_pic_case(name; N = 100, seed = 42)
        c2 = ParticleRemapping.realistic_pic_case(name; N = 100, seed = 43)
        @test c1.markers.x == c1b.markers.x
        @test c1.markers.v == c1b.markers.v
        @test c1.markers.w == c1b.markers.w
        @test c1.markers.x != c2.markers.x
        @test c1.markers.v != c2.markers.v

        # v-symmetric sampling guarantees zero initial total momentum for v-even cases
        if name !== :bump_on_tail
            for N_sym in (100, 225)
                cs = ParticleRemapping.realistic_pic_case(name; N = N_sym, seed = 1234)
                @test abs(total_momentum(cs.markers)) < 1e-14
            end
        end
    end

    # Bump-on-tail uses 1 - ε cos(κ x) on [0, L)
    bot = ParticleRemapping.realistic_pic_case(:bump_on_tail; N = 100)
    @test bot.f(0.0, 0.0) < bot.f(bot.L / 2, 0.0)
    @test isapprox(bot.f(0.0, 0.0) / bot.f(bot.L / 2, 0.0), (1 - 0.03) / (1 + 0.03);
        rtol = 1e-13)
    # Two-stream uses α = 0.05; linear_landau uses α = 0.01; nonlinear_landau uses α = 0.5
    ts = ParticleRemapping.realistic_pic_case(:two_stream; N = 100)
    @test isapprox(ts.f(0.0, 1.0) / ts.f(ts.L / 2, 1.0), 1.05 / 0.95; rtol = 1e-13)
    ll = ParticleRemapping.realistic_pic_case(:linear_landau; N = 100)
    @test isapprox(ll.f(0.0, 0.0) / ll.f(ll.L / 2, 0.0), 1.01 / 0.99; rtol = 1e-13)
    nl = ParticleRemapping.realistic_pic_case(:nonlinear_landau; N = 100)
    @test isapprox(nl.f(0.0, 0.0) / nl.f(nl.L / 2, 0.0), 1.5 / 0.5; rtol = 1e-13)

    # Guards for realistic_pic_case and stratified_weighted_markers
    @test occursin(r"^ArgumentError: unknown realistic PIC case :bogus",
        shown(ArgumentError, () -> ParticleRemapping.realistic_pic_case(:bogus)))
    for badN in (0, 1, 2, 3, 5, 99, 101)
        @test occursin(r"^ArgumentError: stratified_weighted_markers needs N = n\^2 >= 4",
            shown(ArgumentError, () -> ParticleRemapping.realistic_pic_case(:two_stream;
                N = badN)))
    end
    @test occursin(r"^ArgumentError: stratified_weighted_markers needs seed >= 0",
        shown(ArgumentError, () -> ParticleRemapping.realistic_pic_case(:two_stream;
            N = 100, seed = -1)))
    @test occursin(r"^ArgumentError: realistic_pic_case needs nx >= 1",
        shown(ArgumentError, () -> ParticleRemapping.realistic_pic_case(:two_stream;
            N = 100, nx = 0)))
    @test occursin(r"^ArgumentError: realistic_pic_case needs nx >= 1 and <= \d+, got ",
        shown(ArgumentError, () -> ParticleRemapping.realistic_pic_case(:two_stream;
            N = 100, nx = big(2)^70)))
    for bad_dt in (0.0, -0.05, NaN, Inf)
        @test occursin(r"^ArgumentError: realistic_pic_case needs finite dt > 0",
            shown(ArgumentError, () -> ParticleRemapping.realistic_pic_case(:two_stream;
                N = 100, dt = bad_dt)))
    end
    for bad_tf in (0.0, -1.0, NaN, Inf)
        @test occursin(r"^ArgumentError: realistic_pic_case needs finite tfinal > 0",
            shown(ArgumentError,
                () -> ParticleRemapping.realistic_pic_case(:two_stream;
                    N = 100, tfinal = bad_tf)))
    end
    @test occursin(r"^ArgumentError: stratified_weighted_markers needs finite L > 0",
        shown(ArgumentError, () -> ParticleRemapping.stratified_weighted_markers(
            (x, v) -> 1.0, -1.0, 2.0, 16)))
    @test occursin(r"^ArgumentError: stratified_weighted_markers needs finite V > 0",
        shown(ArgumentError, () -> ParticleRemapping.stratified_weighted_markers(
            (x, v) -> 1.0, 2.0, 0.0, 16)))
    @test occursin(r"^ArgumentError: stratified_weighted_markers needs finite m > 0",
        shown(ArgumentError,
            () -> ParticleRemapping.stratified_weighted_markers(
                (x, v) -> 1.0, 2.0, 2.0, 16; m = 0.0)))
    @test occursin(r"^ArgumentError: stratified_weighted_markers needs seed",
        shown(ArgumentError,
            () -> ParticleRemapping.stratified_weighted_markers(
                (x, v) -> 1.0, 2.0, 2.0, 16; seed = big(2)^70)))
    @test_throws DomainError ParticleRemapping.stratified_weighted_markers(
        (x, v) -> 0.0, 2.0, 2.0, 16)
    @test_throws DomainError ParticleRemapping.stratified_weighted_markers(
        (x, v) -> x < 1.0 ? -1.0 : 10.0, 2.0, 2.0, 16)

    # Non-unit mass, custom quadrature resolution, and extreme-scale cell measures
    mk_m = ParticleRemapping.stratified_weighted_markers(
        (x, v) -> 1.0 + 0.1 * cos(x), 2π, 3.0, 16; seed = 5, m = 2.5, nq_x = 16, nq_v = 32)
    @test mk_m.m == 2.5
    @test isapprox(sum(mk_m.w), 2π * 6.0; rtol = 1e-12)
    mk_ext = ParticleRemapping.stratified_weighted_markers(
        (x, v) -> 1e-320, 1e160, 1e160, 16; seed = 7, nq_x = 8, nq_v = 8)
    @test all(w -> isfinite(w) && w > 0.0, mk_ext.w)
    @test isapprox(sum(mk_ext.w), 2.0 * (1e-320 * 1e160) * 1e160; rtol = 1e-12)

    # RealisticPICCase inner constructor enforces domain invariants
    @test occursin(r"^ArgumentError: RealisticPICCase needs finite L > 0",
        shown(ArgumentError,
            () -> ParticleRemapping.RealisticPICCase(:two_stream, "bad", -1.0, 6.0, 0.5,
                0.2, ts.f, ts.markers, 8, 0.05, 1.0, 0)))
    @test occursin(r"^ArgumentError: RealisticPICCase needs nx >= 1",
        shown(ArgumentError,
            () -> ParticleRemapping.RealisticPICCase(:two_stream, "bad", ts.L, ts.V, 0.5,
                0.2, ts.f, ts.markers, 0, 0.05, 1.0, 0)))
    @test occursin(r"^ArgumentError: RealisticPICCase needs seed >= 0",
        shown(ArgumentError,
            () -> ParticleRemapping.RealisticPICCase(:two_stream, "bad", ts.L, ts.V, 0.5,
                0.2, ts.f, ts.markers, 8, 0.05, 1.0, -1)))
end

@testset "REALISTIC_PIC_METHODS and realistic_pic_method" begin
    @test ParticleRemapping.REALISTIC_PIC_METHODS ==
          (:none, :gauge, :sliced, :projection, :nonseparable, :grid_lumped, :grid_m4prime,
        :fe_projection, :moment_merge_split)

    for (N, nx) in ((100, 8), (2500, 64))
        c = ParticleRemapping.realistic_pic_case(:two_stream; N, nx)
        @test ParticleRemapping.realistic_pic_method(:none, c) === nothing

        m_gauge = ParticleRemapping.realistic_pic_method(:gauge, c)
        @test m_gauge isa GaugeRezoning
        @test m_gauge.grid.L ≈ c.L
        @test m_gauge.grid.Ng == nx
        @test m_gauge.K == (0, 2, 3)
        @test m_gauge.V_box == c.V
        @test m_gauge.shape_order == 3
        @test m_gauge.vel_weight == 1.0
        @test m_gauge.target_relax == 0.25
        @test m_gauge.gap_threshold == 2.0
        @test m_gauge.μ_up_cap == 0.25 && m_gauge.μ_dn_cap == 0.25

        m_sliced_wms = ParticleRemapping.realistic_pic_method(:sliced, c)
        @test m_sliced_wms isa ParticleRemapping.WeightedMomentSqueeze
        @test m_sliced_wms.V_box == c.V
        @test m_sliced_wms.K_mom == (0, 1, 2, 3)
        m_sliced = m_sliced_wms.method
        @test m_sliced isa SlicedQuantileRemap
        @test m_sliced.Lx ≈ c.L / 2
        @test N % m_sliced.B_v == 0 && N % m_sliced.B_x == 0
        @test m_sliced.state_anchors && m_sliced.velocity_momentum_lift
        @test m_sliced.iterations == 0

        m_proj_wms = ParticleRemapping.realistic_pic_method(:projection, c)
        @test m_proj_wms isa ParticleRemapping.WeightedMomentSqueeze
        @test m_proj_wms.V_box == c.V
        @test m_proj_wms.K_mom == (0, 1, 2, 3)
        m_proj = m_proj_wms.method
        @test m_proj isa ShiftedRemap
        @test m_proj.shift ≈ c.L / 2 && m_proj.L ≈ c.L
        @test m_proj.method isa KickDriftRemap
        @test m_proj.method.variant === :weight_dependent
        @test m_proj.method.nξ == 12 && m_proj.method.nv == 14 && m_proj.method.nw == 6
        @test m_proj.method.β == 1e-2
        @test m_proj.method.maxit == 10
        @test m_proj.method.target_exponent == 0.0
        @test m_proj.method.clamp_box
        @test m_proj.method.fit_weights === :input
        @test m_proj.method.charge === nothing

        m_ns_wms = ParticleRemapping.realistic_pic_method(:nonseparable, c)
        @test m_ns_wms isa ParticleRemapping.WeightedMomentSqueeze
        @test m_ns_wms.K_mom == (0, 1, 2, 3)
        m_ns = m_ns_wms.method
        @test m_ns isa ShiftedRemap
        @test m_ns.method isa NonSeparableRemap
        @test m_ns.method.maxit == 10
        @test m_ns.method.target_exponent == 0.0
        @test m_ns.method.clamp_box
        @test m_ns.method.fit_weights === :input
        @test m_ns.method.charge === nothing

        m_grid = ParticleRemapping.realistic_pic_method(:grid_lumped, c)
        @test m_grid isa GridResample
        @test m_grid.L ≈ c.L && m_grid.V == c.V
        @test m_grid.density === nothing

        m_m4 = ParticleRemapping.realistic_pic_method(:grid_m4prime, c)
        @test m_m4 isa M4PrimeGridResample
        @test m_m4.L ≈ c.L && m_m4.V == c.V

        m_fe = ParticleRemapping.realistic_pic_method(:fe_projection, c)
        @test m_fe isa ConservativeFEProjection
        @test m_fe.L ≈ c.L && m_fe.V == c.V && m_fe.order == 2
        @test 2 * m_fe.nx + 1 <= isqrt(N) && 2 * m_fe.nv + 1 <= isqrt(N)

        m_mms = ParticleRemapping.realistic_pic_method(:moment_merge_split, c)
        @test m_mms isa MomentMergeSplit
        @test m_mms.L ≈ c.L && m_mms.V == c.V
        @test m_mms.nx == nx && m_mms.nv == 16
        @test m_mms.max_per_cell == max(2, ceil(Int, 2.5 * N / (nx * 16)))

        for bad_key in (:bogus, :projection_charge, :nonseparable_charge)
            @test occursin(Regex("^ArgumentError: unknown realistic PIC method :$bad_key"),
                shown(ArgumentError,
                    () -> ParticleRemapping.realistic_pic_method(bad_key, c)))
        end
    end

    # Large-N (N = 50_625): MomentMergeSplit scaling and fast :control_B for :projection
    c_big = ParticleRemapping.realistic_pic_case(:two_stream; N = 50_625, nx = 64)
    m_mms_big = ParticleRemapping.realistic_pic_method(:moment_merge_split, c_big)
    @test m_mms_big.max_per_cell == ceil(Int, 2.5 * 50_625 / (64 * 16))
    @test m_mms_big.max_per_cell > 2
    m_proj_big = ParticleRemapping.realistic_pic_method(:projection, c_big)
    @test m_proj_big.method.method.variant === :control_B
    @test m_proj_big.K_mom == (0, 1, 2, 3)
end

@testset "FixedCadenceTrigger and AdaptiveDistortionTrigger" begin
    L, V = 4π, 6.0
    # Uniform markers on [-L/2, L/2) × [-V, V]
    n = 16
    dx, dv = L / n, 2V / n
    xu = [-L / 2 + (i - 0.5) * dx for i in 1:n for j in 1:n]
    vu = [-V + (j - 0.5) * dv for i in 1:n for j in 1:n]
    mk_unif = Markers(xu, vu, fill(L / length(xu), length(xu)); m = 1.0)
    # Strongly clustered markers in one corner of phase space
    rng = Xoshiro(99)
    xc = -0.2 .+ 0.4 .* rand(rng, 256)
    vc = -0.2 .+ 0.4 .* rand(rng, 256)
    mk_clust = Markers(xc, vc, fill(L / 256, 256); m = 1.0)

    # FixedCadenceTrigger: R and t_min
    ft = ParticleRemapping.FixedCadenceTrigger(10; t_min = 2.0)
    @test ft isa ParticleRemapping.AbstractRemapTrigger
    @test !ParticleRemapping.should_remap(ft, 0, 2.5, 0, mk_unif, L, V)
    @test !ParticleRemapping.should_remap(ft, 10, 1.5, 0, mk_unif, L, V)  # t < t_min
    @test !ParticleRemapping.should_remap(ft, 15, 2.5, 0, mk_unif, L, V)  # step % R != 0
    @test ParticleRemapping.should_remap(ft, 20, 2.0, 0, mk_unif, L, V)   # t == t_min, step % R == 0
    @test ParticleRemapping.should_remap(ft, 30, 3.0, 20, mk_unif, L, V)

    # AdaptiveDistortionTrigger: check_every, t_min, min_steps_between, rstd, empty_frac
    at = ParticleRemapping.AdaptiveDistortionTrigger(; check_every = 5,
        min_steps_between = 20, t_min = 1.0, rstd_threshold = 0.5,
        empty_frac_threshold = 0.2, gx = 8, gv = 8)
    @test at isa ParticleRemapping.AbstractRemapTrigger
    # Uniform markers: never trigger even when all schedule gates pass
    @test !ParticleRemapping.should_remap(at, 25, 2.5, 0, mk_unif, L, V)
    # Clustered markers: blocked by t < t_min
    @test !ParticleRemapping.should_remap(at, 25, 0.5, 0, mk_clust, L, V)
    # Blocked by check_every
    @test !ParticleRemapping.should_remap(at, 23, 2.5, 0, mk_clust, L, V)
    # Blocked by cooldown step - last_remap_step < min_steps_between
    @test !ParticleRemapping.should_remap(at, 25, 2.5, 10, mk_clust, L, V)
    # Passes all gates -> fires
    @test ParticleRemapping.should_remap(at, 25, 2.5, 5, mk_clust, L, V)
    @test ParticleRemapping.should_remap(at, 25, 2.5, 0, mk_clust, L, V)

    # Separate rstd vs empty_frac thresholds: clustered with high empty_frac_threshold triggers via rstd
    at_rstd = ParticleRemapping.AdaptiveDistortionTrigger(; check_every = 5,
        min_steps_between = 5, t_min = 0.0, rstd_threshold = 0.5,
        empty_frac_threshold = 1.0, gx = 8, gv = 8)
    @test ParticleRemapping.should_remap(at_rstd, 10, 0.5, 0, mk_clust, L, V)

    # Independent empty_frac_threshold firing when rstd < rstd_threshold:
    # 10 of 16 cells uniformly populated -> empty_frac = 6/16 = 0.375, rstd ≈ 0.775
    xs_ef, vs_ef = Float64[], Float64[]
    for ix in 1:4, iv in 1:4

        (ix == 4 || (ix == 3 && iv >= 3)) && continue
        for _ in 1:10
            push!(xs_ef, -L / 2 + (ix - 0.5) * (L / 4))
            push!(vs_ef, -V + (iv - 0.5) * (2V / 4))
        end
    end
    mk_ef = Markers(xs_ef, vs_ef, fill(L / length(xs_ef), length(xs_ef)); m = 1.0)
    at_ef_fire = ParticleRemapping.AdaptiveDistortionTrigger(; check_every = 5,
        min_steps_between = 5, t_min = 0.0, rstd_threshold = 100.0,
        empty_frac_threshold = 0.25, gx = 4, gv = 4)
    at_ef_exact = ParticleRemapping.AdaptiveDistortionTrigger(; check_every = 5,
        min_steps_between = 5, t_min = 0.0, rstd_threshold = 100.0,
        empty_frac_threshold = 0.375, gx = 4, gv = 4)
    at_ef_skip = ParticleRemapping.AdaptiveDistortionTrigger(; check_every = 5,
        min_steps_between = 5, t_min = 0.0, rstd_threshold = 100.0,
        empty_frac_threshold = 0.5, gx = 4, gv = 4)
    @test ParticleRemapping.should_remap(at_ef_fire, 10, 0.5, 0, mk_ef, L, V)
    @test ParticleRemapping.should_remap(at_ef_exact, 10, 0.5, 0, mk_ef, L, V)
    @test !ParticleRemapping.should_remap(at_ef_skip, 10, 0.5, 0, mk_ef, L, V)

    # All markers outside [-V, V] -> rstd is NaN -> trigger still fires
    mk_out = Markers(copy(xu), fill(2V, length(vu)), fill(L / length(xu), length(xu));
        m = 1.0)
    @test ParticleRemapping.should_remap(at_ef_skip, 10, 0.5, 0, mk_out, L, V)

    # Guards on trigger parameters
    @test occursin(r"^ArgumentError: FixedCadenceTrigger needs R >= 1",
        shown(ArgumentError, () -> ParticleRemapping.FixedCadenceTrigger(0)))
    for bad_tmin in (-0.1, NaN, Inf)
        @test occursin(r"^ArgumentError: FixedCadenceTrigger needs finite t_min >= 0",
            shown(ArgumentError, () -> ParticleRemapping.FixedCadenceTrigger(10;
                t_min = bad_tmin)))
        @test occursin(
            r"^ArgumentError: AdaptiveDistortionTrigger needs finite t_min >= 0",
            shown(ArgumentError, () -> ParticleRemapping.AdaptiveDistortionTrigger(;
                t_min = bad_tmin)))
    end
    @test occursin(r"^ArgumentError: AdaptiveDistortionTrigger needs check_every >= 1",
        shown(ArgumentError, () -> ParticleRemapping.AdaptiveDistortionTrigger(;
            check_every = 0)))
    @test occursin(
        r"^ArgumentError: AdaptiveDistortionTrigger needs min_steps_between >= 1",
        shown(ArgumentError, () -> ParticleRemapping.AdaptiveDistortionTrigger(;
            min_steps_between = 0)))
    for bad_rstd in (0.0, -0.5, NaN, Inf)
        @test occursin(
            r"^ArgumentError: AdaptiveDistortionTrigger needs finite rstd_threshold > 0",
            shown(ArgumentError,
                () -> ParticleRemapping.AdaptiveDistortionTrigger(;
                    rstd_threshold = bad_rstd)))
    end
    for bad_ef in (0.0, -0.1, 1.1, NaN, Inf)
        @test occursin(
            r"^ArgumentError: AdaptiveDistortionTrigger needs finite empty_frac_threshold in \(0, 1\]",
            shown(ArgumentError,
                () -> ParticleRemapping.AdaptiveDistortionTrigger(;
                    empty_frac_threshold = bad_ef)))
    end
    @test occursin(r"^ArgumentError: AdaptiveDistortionTrigger needs gx >= 1",
        shown(ArgumentError, () -> ParticleRemapping.AdaptiveDistortionTrigger(; gx = 0)))
    @test occursin(r"^ArgumentError: AdaptiveDistortionTrigger needs gv >= 1",
        shown(ArgumentError, () -> ParticleRemapping.AdaptiveDistortionTrigger(; gv = 0)))

    # N-scaled adaptive_distortion_trigger preserves 1 / sqrt(N) scaling with Poisson baseline
    tA = ParticleRemapping.adaptive_distortion_trigger(2500)
    tB = ParticleRemapping.adaptive_distortion_trigger(50_625)
    @test tA.gx == 16 && tA.gv == 16
    @test isapprox(tA.rstd_threshold, 1.1 * sqrt(256.0 / 2500.0); rtol = 8 * eps(Float64))
    @test isapprox(tB.rstd_threshold, 1.1 * sqrt(256.0 / 50_625.0); rtol = 8 * eps(Float64))
    @test isapprox(tA.rstd_threshold / tB.rstd_threshold, sqrt(50_625.0 / 2500.0);
        rtol = 8 * eps(Float64))
    t_kw = ParticleRemapping.adaptive_distortion_trigger(400; check_every = 7,
        min_steps_between = 13, t_min = 2.5, poisson_factor = 1.5,
        empty_frac_threshold = 0.12, gx = 8, gv = 10)
    @test t_kw.check_every == 7 && t_kw.min_steps_between == 13 && t_kw.t_min == 2.5
    @test t_kw.empty_frac_threshold == 0.12 && t_kw.gx == 8 && t_kw.gv == 10
    @test isapprox(t_kw.rstd_threshold, 1.5 * sqrt(80.0 / 400.0); rtol = 8 * eps(Float64))
    @test occursin(r"^ArgumentError: adaptive_distortion_trigger needs N >= 1",
        shown(ArgumentError, () -> ParticleRemapping.adaptive_distortion_trigger(0)))
    @test occursin(r"^ArgumentError: adaptive_distortion_trigger needs gx >= 1",
        shown(ArgumentError,
            () -> ParticleRemapping.adaptive_distortion_trigger(100; gx = 0)))
    @test occursin(r"^ArgumentError: adaptive_distortion_trigger needs gv >= 1",
        shown(ArgumentError,
            () -> ParticleRemapping.adaptive_distortion_trigger(100; gv = 0)))
    for bad_pf in (0.0, -1.0, NaN, Inf)
        @test occursin(
            r"^ArgumentError: adaptive_distortion_trigger needs finite poisson_factor > 0",
            shown(ArgumentError,
                () -> ParticleRemapping.adaptive_distortion_trigger(100;
                    poisson_factor = bad_pf)))
    end
end

@testset "Weighted canonical squeeze, cubic B-spline gauge rezoning, velocity lifts, and fit_weights" begin
    # 1. weighted_canonical_squeeze: exact symplecticity, momentum conservation, negative control, guards
    rng = Xoshiro(20261213)
    N_sq = 12
    q0 = randn(rng, N_sq)
    p0 = randn(rng, N_sq)
    w0 = 0.05 .+ 2.0 .* rand(rng, N_sq)
    μ_raw = 0.4 .+ 1.2 .* rand(rng, N_sq)
    μ0 = μ_raw .* (sum(w0) / sum(w0 .* μ_raw))
    q_anc = q0 .+ 0.2 .* randn(rng, N_sq)

    q̄, p̄ = SlicedRedistribution.weighted_canonical_squeeze(q0, p0, w0, μ0, q_anc)
    @test all(isfinite, q̄)
    @test isapprox(sum(p̄), sum(p0); atol = 1e-13, rtol = 1e-13)
    q̄_anc, _ = SlicedRedistribution.weighted_canonical_squeeze(q_anc, p0, w0, μ0, q_anc)
    @test q̄_anc ≈ q_anc atol = 1e-14

    # Exact Jacobian via ForwardDiff: symplectic defect must be at round-off
    z0 = pack(q0, p0)
    Φ_sq(z) = pack(SlicedRedistribution.weighted_canonical_squeeze(
        z[1:N_sq], z[(N_sq + 1):(2N_sq)], w0, μ0, q_anc)...)
    @test symplecticity_defect(Φ_sq, z0)[1] < 1e-12
    # Negative control: omitting M^{-T} on q breaks symplecticity cleanly
    Φ_bad(z) = begin
        _, pb = SlicedRedistribution.weighted_canonical_squeeze(
            z[1:N_sq], z[(N_sq + 1):(2N_sq)], w0, μ0, q_anc)
        pack(z[1:N_sq], pb)
    end
    @test symplecticity_defect(Φ_bad, z0)[1] > 1e-1

    # Guards on weighted_canonical_squeeze
    @test occursin(r"^DimensionMismatch: q, p, w, μ, and q_anc must have the same length",
        shown(DimensionMismatch,
            () -> SlicedRedistribution.weighted_canonical_squeeze(
                q0[1:(end - 1)], p0, w0, μ0, q_anc)))
    @test occursin(
        r"^ArgumentError: weighted_canonical_squeeze needs finite positive weights",
        shown(ArgumentError,
            () -> SlicedRedistribution.weighted_canonical_squeeze(
                q0, p0, [-1.0; w0[2:end]], μ0, q_anc)))
    @test occursin(
        r"^ArgumentError: weighted_canonical_squeeze needs finite positive multipliers",
        shown(ArgumentError,
            () -> SlicedRedistribution.weighted_canonical_squeeze(
                q0, p0, w0, [0.0; μ0[2:end]], q_anc)))
    @test occursin(r"^ArgumentError: weighted multipliers must satisfy",
        shown(ArgumentError,
            () -> SlicedRedistribution.weighted_canonical_squeeze(
                q0, p0, w0, 1.1 .* μ0, q_anc)))

    # 2. Cubic B-spline GaugeRezoning with velocity-weighted objective and target damping
    case = ParticleRemapping.realistic_pic_case(:nonlinear_landau; N = 400, nx = 8)
    mk = case.markers
    g_cub = ParticleRemapping.realistic_pic_method(:gauge, case)
    r_g = remap(g_cub, mk)
    @test r_g.info.τ > 0
    @test maximum(abs, r_g.markers.v) <= case.V
    A_cub = ParticleRemapping._wms_cubic_moment_matrix(
        case.L, case.nx, mk.x, mk.v, [0, 1, 2])
    A_cub_after = ParticleRemapping._wms_cubic_moment_matrix(
        case.L, case.nx, r_g.markers.x, r_g.markers.v, [0, 1, 2])
    m_before = A_cub * mk.w
    m_after = A_cub_after * r_g.markers.w
    @test maximum(abs, m_after .- m_before) / maximum(abs, m_before) < 1e-12
    # Heat flux k = 3 conservation when K = (0, 2, 3)
    g_cub3 = GaugeRezoning(PeriodicGrid(case.L, case.nx); K = (0, 2, 3), shape_order = 3,
        vel_weight = 1.0, target_relax = 0.25, V_box = case.V, μ_up_cap = 0.25,
        μ_dn_cap = 0.25, dτ0 = 0.5)
    r_g3 = remap(g_cub3, mk)
    @test r_g3.info.τ > 0
    A3_b = ParticleRemapping._wms_cubic_moment_matrix(case.L, case.nx, mk.x, mk.v, [3])
    A3_a = ParticleRemapping._wms_cubic_moment_matrix(
        case.L, case.nx, r_g3.markers.x, r_g3.markers.v, [3])
    @test maximum(abs, A3_a * r_g3.markers.w .- A3_b * mk.w) /
          max(1e-12, maximum(abs, abs.(A3_b) * mk.w)) < 1e-11

    # Guards on GaugeRezoning shape_order, vel_weight, and target_relax
    grid = PeriodicGrid(case.L, case.nx)
    @test occursin(r"^ArgumentError: shape_order must be 1 or 3",
        shown(ArgumentError, () -> GaugeRezoning(grid; shape_order = 2)))
    @test occursin(r"^ArgumentError: vel_weight must be finite and non-negative",
        shown(ArgumentError, () -> GaugeRezoning(grid; vel_weight = -0.1)))
    @test occursin(r"^ArgumentError: target_relax must be finite and non-negative",
        shown(ArgumentError, () -> GaugeRezoning(grid; target_relax = -0.5)))

    # 3. SlicedQuantileRemap with velocity_momentum_lift = true
    sl_v = SlicedQuantileRemap(; Lx = case.L / 2, Vmax = case.V, B_v = 10, B_x = 20,
        β_mean_q = 0.25, β_intra_q = 0.25, β_mean_p = 0.15, β_intra_p = 0.15,
        iterations = 0, state_anchors = true, velocity_momentum_lift = true)
    r_sl_raw = remap(sl_v, mk)
    @test r_sl_raw.markers.w == mk.w
    @test isapprox(total_momentum(r_sl_raw.markers), total_momentum(mk); atol = 1e-12,
        rtol = 1e-12)
    @test maximum(abs, r_sl_raw.markers.v) <= case.V * (1 + 1e-12)
    def_sl_raw = ParticleRemapping.remap_symplecticity_defects(sl_v, mk, r_sl_raw;
        n_pairs = 2, seed = 7)
    @test def_sl_raw.open_loop < 1e-8
    @test occursin(r"^ArgumentError: velocity_momentum_lift needs 0 <= β_intra_p < 1",
        shown(ArgumentError,
            () -> SlicedQuantileRemap(; velocity_momentum_lift = true, β_intra_p = 1.0)))

    # 4. KickDriftRemap / NonSeparableRemap fit_weights = :input and guard
    @test occursin(r"^ArgumentError: fit_weights must be :target or :input",
        shown(ArgumentError, () -> KickDriftRemap(; fit_weights = :bogus)))
    @test occursin(r"^ArgumentError: fit_weights must be :target or :input",
        shown(ArgumentError, () -> NonSeparableRemap(; fit_weights = :bogus)))

    # 5. WeightedMomentSqueeze on :sliced, :projection, :nonseparable with k = 3 heat flux
    A_cub0123 = ParticleRemapping._wms_cubic_moment_matrix(
        case.L, case.nx, mk.x, mk.v, [0, 1, 2, 3])
    m_before0123 = A_cub0123 * mk.w
    for key in (:sliced, :projection, :nonseparable)
        meth = ParticleRemapping.realistic_pic_method(key, case)
        res = remap(meth, mk)
        @test res.info.ok
        @test maximum(abs, res.markers.v) <= case.V * (1 + 1e-11)
        A_after = ParticleRemapping._wms_cubic_moment_matrix(
            case.L, case.nx, res.markers.x, res.markers.v, [0, 1, 2, 3])
        @test maximum(abs, A_after * res.markers.w .- m_before0123) /
              maximum(abs, m_before0123) < 1e-10
        def = ParticleRemapping.remap_symplecticity_defects(meth, mk, res;
            n_pairs = 2, seed = 11)
        @test isfinite(def.open_loop) && def.open_loop < 1e-8
    end

    # Negative controls: on a state with non-zero local current J(x) and heat flux Q(x),
    # dropping k = 1 leaves a large cubic B-spline current error, and dropping k = 3 leaves
    # a large heat-flux error, whereas K_mom = (0, 1, 2, 3) preserves both
    mk_cur = Markers(copy(mk.x), clamp.(mk.v .+ 0.3 .* sin.(0.5 .* mk.x), -case.V, case.V),
        copy(mk.w); m = mk.m)
    wms_with_J = ParticleRemapping.WeightedMomentSqueeze(sl_v, case.L, case.V, case.nx;
        K_mom = (0, 1, 2, 3))
    r_with_J = remap(wms_with_J, mk_cur)
    wms_no_J = ParticleRemapping.WeightedMomentSqueeze(sl_v, case.L, case.V, case.nx;
        K_mom = (0, 2))
    r_no_J = remap(wms_no_J, mk_cur)
    wms_no_Q = ParticleRemapping.WeightedMomentSqueeze(sl_v, case.L, case.V, case.nx;
        K_mom = (0, 1, 2))
    r_no_Q = remap(wms_no_Q, mk_cur)
    @test r_with_J.info.ok && r_no_J.info.ok && r_no_Q.info.ok
    A1_b = ParticleRemapping._wms_cubic_moment_matrix(
        case.L, case.nx, mk_cur.x, mk_cur.v, [1])
    A1_w = ParticleRemapping._wms_cubic_moment_matrix(
        case.L, case.nx, r_with_J.markers.x, r_with_J.markers.v, [1])
    A1_a = ParticleRemapping._wms_cubic_moment_matrix(
        case.L, case.nx, r_no_J.markers.x, r_no_J.markers.v, [1])
    J_scale = maximum(abs, abs.(A1_b) * mk_cur.w)
    @test maximum(abs, A1_w * r_with_J.markers.w .- A1_b * mk_cur.w) / J_scale < 1e-11
    @test maximum(abs, A1_a * r_no_J.markers.w .- A1_b * mk_cur.w) / J_scale > 1e-2
    A3_cur_b = ParticleRemapping._wms_cubic_moment_matrix(
        case.L, case.nx, mk_cur.x, mk_cur.v, [3])
    A3_cur_w = ParticleRemapping._wms_cubic_moment_matrix(
        case.L, case.nx, r_with_J.markers.x, r_with_J.markers.v, [3])
    A3_cur_a = ParticleRemapping._wms_cubic_moment_matrix(
        case.L, case.nx, r_no_Q.markers.x, r_no_Q.markers.v, [3])
    Q_scale = maximum(abs, abs.(A3_cur_b) * mk_cur.w)
    @test maximum(abs, A3_cur_w * r_with_J.markers.w .- A3_cur_b * mk_cur.w) / Q_scale <
          1e-11
    @test maximum(abs, A3_cur_a * r_no_Q.markers.w .- A3_cur_b * mk_cur.w) / Q_scale >
          1e-3

    # Guards on WeightedMomentSqueeze
    @test occursin(r"^ArgumentError: WeightedMomentSqueeze needs finite L > 0",
        shown(ArgumentError,
            () -> ParticleRemapping.WeightedMomentSqueeze(sl_v, 0.0, case.V, case.nx)))
    @test occursin(r"^ArgumentError: WeightedMomentSqueeze needs finite V_box > 0",
        shown(ArgumentError,
            () -> ParticleRemapping.WeightedMomentSqueeze(sl_v, case.L, -1.0, case.nx)))
    @test occursin(r"^ArgumentError: WeightedMomentSqueeze needs nx >= 1",
        shown(ArgumentError,
            () -> ParticleRemapping.WeightedMomentSqueeze(sl_v, case.L, case.V, 0)))
    @test occursin(
        r"^ArgumentError: WeightedMomentSqueeze needs non-empty non-negative integer K_mom",
        shown(ArgumentError,
            () -> ParticleRemapping.WeightedMomentSqueeze(sl_v, case.L, case.V, case.nx;
                K_mom = ())))
    @test occursin(
        r"^ArgumentError: weight_mode must be :control_variate, :direct, or :keep_weights",
        shown(ArgumentError,
            () -> ParticleRemapping.WeightedMomentSqueeze(sl_v, case.L, case.V, case.nx;
                weight_mode = :bogus)))
    @test occursin(r"^ArgumentError: max_backtrack must be non-negative",
        shown(ArgumentError,
            () -> ParticleRemapping.WeightedMomentSqueeze(sl_v, case.L, case.V, case.nx;
                max_backtrack = -1)))
end
