# The states and frames of a sliced remap: remap_states and remap_frames.

using ParticleRemapping
using Random: MersenneTwister
using Test

struct ZeroBasedVector{T} <: AbstractVector{T}
    data::Vector{T}
end
Base.size(v::ZeroBasedVector) = (length(v.data),)
Base.axes(v::ZeroBasedVector) = (0:(length(v.data) - 1),)
Base.getindex(v::ZeroBasedVector, i::Int) = v.data[i + 1]

struct ZeroBasedMatrix{T} <: AbstractMatrix{T}
    data::Matrix{T}
end
Base.size(m::ZeroBasedMatrix) = size(m.data)
Base.axes(m::ZeroBasedMatrix) = (0:(size(m.data, 1) - 1), 0:(size(m.data, 2) - 1))
Base.getindex(m::ZeroBasedMatrix, i::Int, j::Int) = m.data[i + 1, j + 1]

ex = sliced_stages_example()
before, result = ex.before, ex.result
method = SlicedQuantileRemap(; B_v = 5, B_x = 12)
info = result.info
N, m, Lx = length(before), before.m, method.Lx
inbox(x) = all(-Lx .<= x .< Lx)
function same(a, b)
    a.label == b.label && a.markers.x == b.markers.x && a.markers.v == b.markers.v &&
        a.markers.w == b.markers.w
end

@testset "states" begin
    st = remap_states(method, before, result)
    @test [s.label for s in st] ==
          ["before", "Ψ_q: lift in velocity slices", "Ψ_p: lift in position slices",
        "T_μ: weight squeeze", "gauge step: new weights"]
    # the first state is the input, the last the result with its positions in the box
    @test st[1].markers === before
    last = st[end].markers
    @test inbox(last.x)
    @test maximum(abs, periodic_wrap.(last.x .- result.markers.x, Lx)) < 8 * eps(Lx)
    @test last.v == result.markers.v && last.w == result.markers.w
    # the canonical stages keep the old weights and carry the momenta of the stages
    for (k, p) in zip(2:4, (info.p̃, info.p̂, info.p̄))
        @test st[k].markers.w == before.w
        @test inbox(st[k].markers.x)
        @test isapprox(momentum(st[k].markers), p; rtol = 8 * eps())
        @test isapprox(sum(momentum(st[k].markers)), sum(momentum(before));
            atol = 8 * eps() * N * maximum(abs, p))
    end
    # the gauge step keeps (x, p) and sets the weights w_ref μ
    @test st[5].markers.x == st[4].markers.x
    @test isapprox(momentum(st[5].markers), momentum(st[4].markers); rtol = 8 * eps())
    @test st[5].markers.w ≈ info.w_ref .* info.μ rtol = 8 * eps()
    # control: the velocities at the old weights after the squeeze are not those of the output
    @test maximum(abs, st[4].markers.v .- st[5].markers.v) > 0.1
    @test_throws r"^DimensionMismatch: before has 100 markers, the result 120" remap_states(
        method, electric_wave_markers(; Nx = 10, Nv = 10), result)
end

@testset "frames along the canonical path" begin
    st = remap_states(method, before, result)
    fps, hold = 4, 2
    fr = remap_frames(method, before, result; frames_per_stage = fps, hold = hold)
    @test length(fr) == 5hold + 4fps
    # every state is held, and each stage ends exactly at its state
    for k in 1:5
        first_hold = (k - 1) * (hold + fps) + 1
        @test all(same(fr[j], st[k]) for j in first_hold:(first_hold + hold - 1))
        k > 1 && @test fr[first_hold - 1].markers.x == st[k].markers.x &&
              fr[first_hold - 1].markers.v == st[k].markers.v &&
              fr[first_hold - 1].markers.w == st[k].markers.w
    end
    @test [f.label for f in fr[(hold + 1):(hold + fps)]] == fill(st[2].label, fps)
    # halfway through Ψ_q: the lift with β_mean and β_intra halved, at the old weights
    plan = info.plan
    half = fr[hold + fps ÷ 2].markers
    q, p = split_quantile_ot_lift(before.x, momentum(before), plan.bins_v, plan.taus_x;
        anchors = plan.p_anc, β_mean = plan.β_mean_q / 2, β_intra = plan.β_intra_q / 2,
        ε = plan.ε_q)
    @test isapprox(momentum(half), p; rtol = 8 * eps())
    @test half.w == before.w
    # every frame of the canonical stages keeps the total momentum and the old weights
    canonical = [fr[(k - 1) * (hold + fps) + hold + j] for k in 1:3 for j in 1:fps]
    P = sum(momentum(before))
    @test all(f.markers.w == before.w for f in canonical)
    @test all(abs(sum(momentum(f.markers)) - P) < 64 * eps() * N for f in canonical)
    # the gauge frames keep (x, p̄) and move the weights linearly
    gauge = fr[(3 * (hold + fps) + hold + 1):(3 * (hold + fps) + hold + fps)]
    @test all(f.markers.x == st[4].markers.x for f in gauge)
    @test all(isapprox(momentum(f.markers), info.p̄; rtol = 8 * eps()) for f in gauge)
    @test gauge[2].markers.w ≈ (before.w .+ result.markers.w) ./ 2 rtol = 8 * eps()
    # control: the path of the lift is not the straight line between the two states
    line = interpolate_stages(st[1:2]; frames_per_stage = fps, hold = 0)
    @test maximum(abs, momentum(line[fps ÷ 2].markers) .- momentum(half)) >
          1e-3 * maximum(abs, momentum(before))
end

@testset "states of 2D-2V markers" begin
    rng = MersenneTwister(31)
    x = 2π .* rand(rng, 2, 36) .- π
    v = 0.8 .* randn(rng, 2, 36)
    w = 0.5 .+ rand(rng, 36)
    mk = Markers(x, v, w; m = 1.1)
    method2 = SlicedQuantileRemap(; B_v = 3, B_x = 6)
    r2 = remap(method2, mk)
    st = remap_states(method2, mk, r2)
    @test all(size(s.markers.x) == (2, 36) for s in st)
    @test st[end].markers.v == r2.markers.v
    @test isapprox(momentum(st[4].markers), r2.info.p̄; rtol = 8 * eps())
    fr = remap_frames(method2, mk, r2; frames_per_stage = 2, hold = 1)
    @test length(fr) == 5 + 8
    @test same(fr[end], st[end])
    @test fr[3 * 3 + 1].markers.v == st[4].markers.v
end

@testset "lift_frames on the checkerboard" begin
    ex = checkerboard_experiment()
    fps, hold = 4, 2
    fr = @inferred lift_frames(ex.plan, ex.before; frames_per_stage = fps, hold = hold)
    @test fr isa Vector{<:RemapStage}
    @test length(fr) == 3 * hold + 2 * fps
    @test all(length(f.markers) == 400 for f in fr)
    @test [f.label for f in fr[1:hold]] == fill("before", hold)
    @test [f.label for f in fr[(hold + 1):(2 * hold + fps)]] ==
          fill("Ψ_q: lift in velocity slices", fps + hold)
    @test [f.label for f in fr[(2 * hold + fps + 1):(3 * hold + 2 * fps)]] ==
          fill("Ψ_p: lift in position slices", fps + hold)
    # first frame equals ex.before, held hold times
    @test all(same(fr[j], RemapStage(ex.before, "before")) for j in 1:hold)
    # held Ψ_q state equals ex.stages.q̃, ex.stages.p̃
    q1 = fr[hold + fps + 1].markers
    @test isapprox(q1.x, ex.stages.q̃; rtol = 8 * eps())
    @test isapprox(momentum(q1), ex.stages.p̃; rtol = 8 * eps())
    @test isapprox(q1.v, ex.stages.p̃ ./ (ex.before.m .* ex.before.w); rtol = 8 * eps())
    @test all(same(fr[j], fr[hold + fps + 1]) for j in (hold + fps):(2 * hold + fps))
    # last frame equals ex.sliced without wrapping into [-1, 1)
    last_mk = fr[end].markers
    @test isapprox(last_mk.x, ex.sliced.x; rtol = 8 * eps())
    @test isapprox(last_mk.v, ex.sliced.v; rtol = 8 * eps())
    @test last_mk.w == ex.sliced.w
    @test maximum(abs, last_mk.x) > 1.2
    @test all(same(fr[j], fr[end]) for j in (2 * hold + 2 * fps):(3 * hold + 2 * fps))
    # halfway through Ψ_q and Ψ_p: relaxation parameters halved
    half_q = fr[hold + fps ÷ 2].markers
    qh, ph = split_quantile_ot_lift(ex.before.x, momentum(ex.before), ex.plan.bins_v,
        ex.plan.taus_x; anchors = ex.plan.p_anc, β_mean = ex.plan.β_mean_q / 2,
        β_intra = ex.plan.β_intra_q / 2, ε = ex.plan.ε_q)
    @test isapprox(half_q.x, qh; rtol = 8 * eps())
    @test isapprox(momentum(half_q), ph; rtol = 8 * eps())
    @test isapprox(half_q.v, ph ./ (ex.before.m .* ex.before.w); rtol = 8 * eps())
    half_p = fr[2 * hold + fps + fps ÷ 2].markers
    qhp, php = dual_quantile_ot_lift(ex.stages.q̃, ex.stages.p̃, ex.plan.bins_x,
        ex.plan.taus_p; anchors = ex.plan.q_anc, β_mean = ex.plan.β_mean_p / 2,
        β_intra = ex.plan.β_intra_p / 2, ε = ex.plan.ε_p)
    @test isapprox(half_p.x, qhp; rtol = 8 * eps())
    @test isapprox(momentum(half_p), php; rtol = 8 * eps())
    # every frame keeps the weights and mass of ex.before
    @test all(f.markers.w == ex.before.w && f.markers.m == ex.before.m for f in fr)
    # defaults: 3 * 8 + 2 * 30 = 84 frames; frames_per_stage = 0 gives held states only
    @test length(lift_frames(ex.plan, ex.before)) == 84
    fr0 = lift_frames(ex.plan, ex.before; frames_per_stage = 0, hold = 2)
    @test length(fr0) == 6
    @test same(fr0[1], fr[1]) && same(fr0[3], fr[hold + fps + 1]) && same(fr0[end], fr[end])
    # non-unit mass preserved in v = p / (m w)
    ex_m = checkerboard_experiment(; N = 40, m = 1.7, B_v = 4, B_x = 5)
    fr_m = lift_frames(ex_m.plan, ex_m.before; frames_per_stage = 2, hold = 1)
    @test all(f.markers.m == 1.7 for f in fr_m)
    @test isapprox(fr_m[end].markers.v, ex_m.sliced.v; rtol = 8 * eps())
    # SubArray-backed Markers materialize to Vector-backed stages
    mk_view = Markers(view(ex.before.x, :), view(ex.before.v, :), view(ex.before.w, :),
        ex.before.m)
    fr_view = @inferred lift_frames(ex.plan, mk_view; frames_per_stage = 2, hold = 1)
    @test length(fr_view) == 3 + 4
    @test fr_view[1].markers.x == ex.before.x
    @test isapprox(fr_view[end].markers.x, ex.sliced.x; rtol = 8 * eps())
    @test isapprox(fr_view[end].markers.v, ex.sliced.v; rtol = 8 * eps())
    # refused input: 2 × N markers
    rng = MersenneTwister(31)
    mk2 = Markers(2π .* rand(rng, 2, 36) .- π, 0.8 .* randn(rng, 2, 36), 0.5 .+
                                                                         rand(rng, 36))
    @test_throws r"^ArgumentError: lift_frames needs 1D-1V markers" lift_frames(ex.plan, mk2)
end

@testset "position_plane_frames on 2D-2V frames" begin
    rng = MersenneTwister(31)
    x = 2π .* rand(rng, 2, 36) .- π
    v = 0.8 .* randn(rng, 2, 36)
    w = 0.5 .+ rand(rng, 36)
    mk2 = Markers(x, v, w; m = 1.1)
    method2 = SlicedQuantileRemap(; B_v = 3, B_x = 6)
    r2 = remap(method2, mk2)
    fr = remap_frames(method2, mk2, r2; frames_per_stage = 3, hold = 1)
    pl = @inferred position_plane_frames(fr)
    @test pl isa Vector{<:RemapStage}
    @test isconcretetype(eltype(pl))
    @test length(pl) == length(fr)
    for k in eachindex(fr)
        @test pl[k].markers.x == fr[k].markers.x[1, :]
        @test pl[k].markers.v == fr[k].markers.x[2, :]
        @test pl[k].markers.w == fr[k].markers.w
        @test pl[k].markers.m == fr[k].markers.m
        @test pl[k].label == fr[k].label
    end
    @test pl[1].markers.v != fr[1].markers.v[1, :]
    # empty inputs keep concrete or abstract RemapStage element type
    empty_typed = @inferred position_plane_frames(fr[1:0])
    @test typeof(empty_typed) === typeof(pl) && isempty(empty_typed)
    empty_pl = @inferred position_plane_frames(RemapStage[])
    @test empty_pl isa Vector{RemapStage} && isempty(empty_pl)
    empty_1d = @inferred position_plane_frames([RemapStage(before, "1d")][1:0])
    @test empty_1d isa Vector{RemapStage} && isempty(empty_1d)
    # non-Vector weights (view, range), BitMatrix and heterogeneous frames via 4-argument Markers
    w_sub = view(ones(10), 1:4)
    mk_wsub = Markers(rand(rng, 2, 4), rand(rng, 2, 4), w_sub, 1.0)
    st_wsub = [RemapStage(mk_wsub, "wsub")]
    pl_wsub = @inferred position_plane_frames(st_wsub)
    @test length(pl_wsub) == 1
    @test pl_wsub[1].markers.x == mk_wsub.x[1, :]
    @test pl_wsub[1].markers.v == mk_wsub.x[2, :]
    @test pl_wsub[1].markers.w == ones(4)
    @test pl_wsub[1].markers.m == 1.0
    @test isconcretetype(eltype(pl_wsub))
    @test eltype(pl_wsub) === RemapStage{Markers{Float64, Vector{Float64}, Vector{Float64}}}
    empty_wsub = @inferred position_plane_frames(st_wsub[1:0])
    @test typeof(empty_wsub) === typeof(pl_wsub) && isempty(empty_wsub)

    w_rng = range(0.1, 0.4; length = 4)
    mk_wrng = Markers(rand(rng, 2, 4), rand(rng, 2, 4), w_rng, 1.0)
    st_wrng = [RemapStage(mk_wrng, "wrng")]
    pl_wrng = @inferred position_plane_frames(st_wrng)
    @test length(pl_wrng) == 1
    @test pl_wrng[1].markers.x == mk_wrng.x[1, :]
    @test pl_wrng[1].markers.v == mk_wrng.x[2, :]
    @test pl_wrng[1].markers.w == collect(w_rng)
    @test isconcretetype(eltype(pl_wrng))
    empty_wrng = @inferred position_plane_frames(st_wrng[1:0])
    @test typeof(empty_wrng) === typeof(pl_wrng) && isempty(empty_wrng)

    mk_bit = Markers(trues(2, 4), trues(2, 4), trues(4), true)
    st_bit = [RemapStage(mk_bit, "bit")]
    pl_bit = @inferred position_plane_frames(st_bit)
    @test length(pl_bit) == 1
    @test pl_bit[1].markers.x == fill(true, 4)
    @test pl_bit[1].markers.v == fill(true, 4)
    @test pl_bit[1].markers.w == fill(true, 4)
    @test pl_bit[1].markers.m === true
    @test eltype(pl_bit) === RemapStage{Markers{Bool, Vector{Bool}, Vector{Bool}}}
    empty_bit = @inferred position_plane_frames(st_bit[1:0])
    @test typeof(empty_bit) === typeof(pl_bit) && isempty(empty_bit)

    het = RemapStage[RemapStage(mk_wsub, "wsub"), RemapStage(mk_bit, "bit")]
    pl_het = @inferred position_plane_frames(het)
    @test length(pl_het) == 2
    @test eltype(pl_het) === RemapStage
    @test pl_het[1].markers.w == ones(4)
    @test pl_het[2].markers.x == fill(true, 4)
    # 0-based AbstractMatrix markers and 0-based AbstractVector of stages return 1-based Vectors
    x24 = [0.1 0.2 0.3 0.4; -0.5 -0.4 -0.3 -0.2]
    v24 = [1.0 1.1 1.2 1.3; -1.0 -1.1 -1.2 -1.3]
    mk_zb = Markers(ZeroBasedMatrix(x24), ZeroBasedMatrix(v24), ones(4), 1.0)
    pl_zb = @inferred position_plane_frames([RemapStage(mk_zb, "zb")])
    @test pl_zb isa Vector
    @test axes(pl_zb) == (Base.OneTo(1),)
    @test pl_zb[1].markers.x == x24[1, :]
    @test pl_zb[1].markers.v == x24[2, :]

    st_zb_vec = ZeroBasedVector([RemapStage(Markers(x24, v24, ones(4), 1.0), "zb-vec")])
    pl_zb_vec = @inferred position_plane_frames(st_zb_vec)
    @test pl_zb_vec isa Vector
    @test axes(pl_zb_vec) == (Base.OneTo(1),)
    @test pl_zb_vec[1].markers.x == x24[1, :]
    @test pl_zb_vec[1].markers.v == x24[2, :]

    # non-2×N frames are refused at any position in the vector (including 2-marker 1D-1V)
    @test_throws r"^ArgumentError: position_plane_frames needs 2 × N markers" position_plane_frames(
        [RemapStage(before, "1d")])
    @test_throws r"^ArgumentError: position_plane_frames needs 2 × N markers" position_plane_frames(
        [RemapStage(Markers([0.1, 0.2], [0.3, 0.4], [1.0, 1.0]), "1d-2")])
    @test_throws r"^ArgumentError: position_plane_frames needs 2 × N markers" position_plane_frames(
        [fr[1], RemapStage(before, "1d-later")])
    @test_throws r"^ArgumentError: position_plane_frames needs 2 × N markers" position_plane_frames(
        [RemapStage(Markers(zeros(3, 4), zeros(3, 4), ones(4)), "3d")])
    @test_throws r"^ArgumentError: position_plane_frames needs 2 × N markers" position_plane_frames(
        [RemapStage(Markers(zeros(1, 4), zeros(1, 4), ones(4)), "1d-mat")])
end
