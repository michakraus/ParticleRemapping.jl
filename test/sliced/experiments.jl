# Suites 1–5a of the verification of the sliced redistribution, with every control, and the probes
# of the constructions that do not work. The thresholds are those of the verification script; the
# reference numbers come from a cold run of the script (Julia 1.13.4, aarch64), which uses its own
# Dual numbers. The defects are round-off; the controls agree with the script to the round-off of
# the Jacobians (different pivoting of the solves, cond(∇²S) ≲ 10), hence rtol = 1e-13.

using ParticleRemapping
using Random: MersenneTwister
using Test

function _boxed_slots(fn)
    m = only(methods(fn, ()))
    bf = Base.bodyfunction(m)
    ci = Base.uncompressed_ir(only(methods(bf)))
    boxed = Symbol[]
    for stmt in ci.code
        stmt isa Expr && stmt.head === :(=) || continue
        lhs, rhs = stmt.args[1], stmt.args[2]
        if lhs isa Core.SlotNumber && rhs isa Expr &&
           (rhs.head === :call || rhs.head === :new) &&
           !isempty(rhs.args) &&
           (rhs.args[1] === Core.Box || rhs.args[1] == GlobalRef(Core, :Box))
            push!(boxed, ci.slotnames[lhs.id])
        end
    end
    unique(boxed)
end

@testset "1. factorisation and pull-back on (x, v, w)" begin
    r = factorisation_pullback_experiment()
    @test r.err_full < 1e-13
    @test r.err_no_recoil > 1e-1
    @test isapprox(r.err_no_recoil, 0.5073615519131363; rtol = 1e-13)
    @test r.err_on_leaf < 1e-14
    @test r.err_across_dw > 1e-1
    @test isapprox(r.err_across_dw, 0.9740596015484777; rtol = 1e-13)

    st = r.states
    @test st isa Vector{<:RemapStage}
    @test length(st) == 3
    @test [s.label for s in st] == ["before", "sliced lift, old weights", "new weights"]
    rng = MersenneTwister(101)
    N, m = 8, 1.35
    x0, v0, w0 = randn(rng, N), randn(rng, N), 0.5 .+ rand(rng, N)
    @test st[1].markers.x == x0 && st[1].markers.v == v0 && st[1].markers.w == w0 &&
          st[1].markers.m == m
    bins = [collect(1:4), collect(5:8)]
    taus = [[-1.5, -0.5, 0.5, 1.5], [-1.5, -0.5, 0.5, 1.5]]
    qbar, pbar = split_quantile_ot_lift(x0, w0 .* m .* v0, bins, taus; β_mean = 0.5,
        β_intra = 0.7)
    @test isapprox(st[2].markers.x, qbar; rtol = 8 * eps())
    @test isapprox(st[2].markers.v, pbar ./ (m .* w0); rtol = 8 * eps())
    @test st[2].markers.w == w0 && st[2].markers.m == m
    raw_w = [w0[a] * (1 + 0.3 * cos(qbar[a]) * exp(-v0[a]^2 / 4)) for a in 1:N]
    wbar = (sum(w0) / sum(raw_w)) .* raw_w
    @test isapprox(st[3].markers.x, qbar; rtol = 8 * eps())
    @test isapprox(st[3].markers.w, wbar; rtol = 8 * eps())
    @test isapprox(st[3].markers.v, pbar ./ (m .* wbar); rtol = 8 * eps())
    @test st[3].markers.m == m
    @test abs(sum(st[3].markers.w) - sum(w0)) <= 8 * eps() * N
    @test st[3].markers.w != w0
    @test @inferred((() -> factorisation_pullback_experiment().states)()) isa
          Vector{RemapStage{Markers{Float64, Vector{Float64}, Vector{Float64}}}}
    @test isempty(intersect(_boxed_slots(factorisation_pullback_experiment),
        (:qbar, :pbar, :raw_w, :wbar, :qbar0, :pbar0, :raw_w0, :wbar0)))
end

@testset "2. pseudo-time flow with and without recoil" begin
    r = pseudo_time_flow_experiment()
    @test r.err_recoil < 1e-13
    @test r.err_no_recoil > 1e-2
    @test isapprox(r.err_no_recoil, 0.030573267254231595; rtol = 1e-13)
    # with fewer fixed-point sweeps the step is not converged and not symplectic
    @test pseudo_time_flow_experiment(; iterations = 3).err_recoil > 1e-6

    st = r.states
    @test st isa Vector{<:RemapStage}
    @test length(st) == 3
    @test [s.label for s in st] == ["before", "flow step, old weights", "new weights"]
    rng = MersenneTwister(202)
    N, m, Δτ, rate = 6, 1.1, 0.12, 0.25
    x0, v0, w0 = randn(rng, N), randn(rng, N), 0.8 .+ 0.4 .* rand(rng, N)
    @test st[1].markers.x == x0 && st[1].markers.v == v0 && st[1].markers.w == w0 &&
          st[1].markers.m == m
    q, p = x0, w0 .* m .* v0
    qn, pn = copy(q), copy(p)
    for _ in 1:25
        qm, pm = (q .+ qn) ./ 2, (p .+ pn) ./ 2
        dG_dq, dG_dp = zeros(N), zeros(N)
        for a in 1:N, b in 1:N

            a == b && continue
            dq, dp = qm[a] - qm[b], pm[a] - pm[b]
            k = exp(-dq^2 / 2)
            dG_dp[a] += k * dp
            dG_dq[a] += (-dq * k) * (dp^2) / 2
        end
        qn = q .+ Δτ .* dG_dp
        pn = p .- Δτ .* dG_dq
    end
    wbar = [w0[a] * exp(Δτ * rate * cos(qn[a])) for a in 1:N]
    @test isapprox(st[2].markers.x, qn; rtol = 8 * eps())
    @test isapprox(st[2].markers.v, pn ./ (m .* w0); rtol = 8 * eps())
    @test st[2].markers.w == w0 && st[2].markers.m == m
    @test isapprox(st[3].markers.x, qn; rtol = 8 * eps())
    @test isapprox(st[3].markers.w, wbar; rtol = 8 * eps())
    @test isapprox(st[3].markers.v, pn ./ (m .* wbar); rtol = 8 * eps())
    @test st[3].markers.m == m
    @test all(exp(-Δτ * rate) .<= st[3].markers.w ./ w0 .<= exp(Δτ * rate))
    @test st[3].markers.w != w0
    @test @inferred((() -> pseudo_time_flow_experiment().states)()) isa
          Vector{RemapStage{Markers{Float64, Vector{Float64}, Vector{Float64}}}}
    @test isempty(intersect(_boxed_slots(pseudo_time_flow_experiment),
        (:qn, :pn, :wbar, :qn0, :pn0, :wbar0)))
end

@testset "3. autonomous map in d = 1 and d = 2" begin
    r = autonomous_map_experiment()
    @test r.err_symp_1d < 1e-13
    @test r.err_ptot_1d < 1e-15
    @test r.err_nocot > 1e-1
    @test isapprox(r.err_nocot, 0.7600914624090467; rtol = 1e-13)
    @test r.err_badmu > 1e-2
    @test isapprox(r.err_badmu, 10.786509290207738; rtol = 1e-13)
    @test r.err_symp_2d < 1e-13
    @test r.err_pvec_2d < 1e-15

    st = r.states
    @test st isa Vector{<:RemapStage}
    @test length(st) == 4
    @test [s.label for s in st] ==
          ["before", "Ψ_p ∘ Ψ_q: sliced lifts", "T_μ: weight squeeze", "new weights"]
    rng = MersenneTwister(303)
    N, m = 16, 1.25
    q0 = rand(rng, N) .* 2pi .- pi
    v0 = randn(rng, N)
    w0 = [1.0 + 0.3 * cos(q0[a]) * exp(-v0[a]^2 / 2) for a in 1:N]
    w0 ./= sum(w0)
    @test st[1].markers.x == q0 && st[1].markers.v == v0 && st[1].markers.w == w0 &&
          st[1].markers.m == m
    lifted = apply_sliced_lift(r.plan, q0, w0 .* m .* v0)
    @test isapprox(st[2].markers.x, lifted.q̂; rtol = 8 * eps())
    @test isapprox(st[2].markers.v, lifted.p̂ ./ (m .* w0); rtol = 8 * eps())
    @test st[2].markers.w == w0 && st[2].markers.m == m
    qbar, pbar = canonical_weight_squeeze(lifted.q̂, lifted.p̂, r.μ_env, r.plan.q_anc)
    @test isapprox(st[3].markers.x, qbar; rtol = 8 * eps())
    @test isapprox(st[3].markers.v, pbar ./ (m .* w0); rtol = 8 * eps())
    @test st[3].markers.w == w0 && st[3].markers.m == m
    wref = sum(w0) / N
    wbar = ParticleRemapping.SlicedRedistribution._limited_ratio_weights(
        qbar, pbar, q0, v0, w0, wref .* r.μ_env, m, 0.25)
    @test isapprox(st[4].markers.x, qbar; rtol = 8 * eps())
    @test isapprox(st[4].markers.w, wbar; rtol = 8 * eps())
    @test isapprox(st[4].markers.v, pbar ./ (m .* wbar); rtol = 8 * eps())
    @test st[4].markers.m == m
    @test abs(sum(st[4].markers.w) - sum(w0)) <= 8 * eps() * N
    @test @inferred((() -> autonomous_map_experiment().states)()) isa
          Vector{RemapStage{Markers{Float64, Vector{Float64}, Vector{Float64}}}}
end

@testset "4. composition with a later flow step" begin
    r = composition_defect_experiment()
    @test r.defect > 1e-2
    @test isapprox(r.defect, 0.03572970047023824; rtol = 1e-13)
    @test r.err_formula < 1e-14
    @test r.err_const_w < 1e-15
    # the extended flow: θ̇ = −∂H/∂w̄ with the form Σ dq ∧ dp + Σ dw̄ ∧ dθ
    @test r.err_extended < 1e-14
    @test r.err_extended_wrong_sign > 1e-1

    st = r.states
    @test st isa Vector{<:RemapStage}
    @test length(st) == 3
    @test [s.label for s in st] == ["before", "shear, new weights", "free flow"]
    z0 = [0.6, -0.3, 0.9, -0.5]
    m, Δt = 1.4, 0.7
    q0, p0, w0 = z0[1:2], z0[3:4], ones(2)
    @test st[1].markers.x == q0 && st[1].markers.v == p0 ./ m && st[1].markers.w == w0 &&
          st[1].markers.m == m
    pbar = [p0[1] - cos(q0[1]), p0[2] - cos(q0[2])]
    wbar = [1.0 + 0.4 * q0[1]^2 + 0.2 * pbar[2], 1.2 + 0.3 * q0[2] * pbar[1]]
    vbar = pbar ./ (m .* wbar)
    @test st[2].markers.x == q0
    @test isapprox(st[2].markers.w, wbar; rtol = 8 * eps())
    @test isapprox(st[2].markers.v, vbar; rtol = 8 * eps())
    @test st[2].markers.m == m
    @test isapprox(st[3].markers.x, q0 .+ Δt .* vbar; rtol = 8 * eps())
    @test isapprox(st[3].markers.v, vbar; rtol = 8 * eps())
    @test isapprox(st[3].markers.w, wbar; rtol = 8 * eps())
    @test st[3].markers.m == m
    @test @inferred((() -> composition_defect_experiment().states)()) isa
          Vector{RemapStage{Markers{Float64, Vector{Float64}, Vector{Float64}}}}
end

@testset "5a. hole filling on the checkerboard" begin
    r = checkerboard_experiment()
    @test r.quadrants_before == (200, 0, 200, 0)
    @test r.quadrants_marginal[2] + r.quadrants_marginal[4] < 20
    @test r.quadrants_marginal == (200, 0, 200, 0)
    @test all(c -> 65 <= c <= 135, r.quadrants_sliced)
    @test r.quadrants_sliced == (98, 101, 112, 89)
    # the lifts keep the total momentum; the weights do not change
    @test isapprox(sum(momentum(r.sliced)), sum(momentum(r.before));
        atol = 8 * eps() * 400 * maximum(abs, momentum(r.before)))
    @test r.sliced.w == r.before.w
end

@testset "what does not work" begin
    # Gaussian repulsion with a quartic wall: DΦ = I − α ∇²U loses definiteness, then the run
    # leaves the finite numbers
    r = repulsion_wall_probe()
    @test r.first_fold.λ < 0
    @test (r.first_fold.pass, r.first_fold.frame) == (3, 1)
    @test r.first_nonfinite == (4, 3)
    # with a weaker wall the map stays a diffeomorphism over the same passes
    @test repulsion_wall_probe(; k_w = 0.0).first_fold === nothing
    # one convex quantile lift of all markers in rotated frames: two markers reach Q2
    pr = rotated_frame_lift_probe()
    @test pr.quadrants_before == (200, 0, 200, 0)
    @test pr.quadrants_after == (198, 2, 200, 0)
    st = pr.states
    @test st isa Vector{<:RemapStage}
    @test length(st) == 25
    @test st[1].label == "before"
    @test [s.label for s in st[2:end]] ==
          ["pass $p, frame $k" for p in 1:4 for k in 1:6]
    rng = MersenneTwister(42)
    q0 = vcat(rand(rng, 200), -rand(rng, 200))
    v0 = vcat(rand(rng, 200), -rand(rng, 200))
    w0 = [(1.0 + 0.5 * cos(pi * q0[a]) * exp(-v0[a]^2)) / 400 for a in 1:400]
    @test st[1].markers.x == q0 && st[1].markers.v == v0 && st[1].markers.w == w0 &&
          st[1].markers.m == 1.0
    @test all(s.markers.w == w0 && s.markers.m == 1.0 for s in st)
    @test phase_quadrant_counts(st[end].markers.x, st[end].markers.v) == pr.quadrants_after
    @test st[2].markers.x != st[1].markers.x
    @test st[end].markers.x != st[2].markers.x
    @test length(rotated_frame_lift_probe(; passes = 2).states) == 13
    @test @inferred((() -> rotated_frame_lift_probe().states)()) isa
          Vector{RemapStage{Markers{Float64, Vector{Float64}, Vector{Float64}}}}
    # reweighting the filled checkerboard at fixed momenta: small weights where the input
    # density vanishes stretch the velocities out of [−1, 1]
    c = checkerboard_reweighting_control()
    @test c.weight_ratio[1] < 0.2
    @test c.max_speed > 5
    @test maximum(abs, checkerboard_experiment().sliced.v) <= 1.05
end
