# R5: the closed-loop identity Φ*ω − ω = −τ Σ d g_k ∧ dΘ_k for a target-matching parameter map
# (Control E), the variational closure that restores Φ*ω = ω, and the fixed-grid no-go.

using ParticleRemapping
using ForwardDiff
using LinearAlgebra
using Test

ex = closed_loop_example()
z, H = ex.z, ex.H
n = length(z) ÷ 2
J = canonical_J(n)

# fourth-order differences with the steps of the note's check: 1e-5 and 1e-5 p_s
fd_steps = vcat(fill(1e-5, n), fill(1e-5 * H.p_scale, n))
function fd4(F, z)
    D = zeros(length(F(z)), length(z))
    for j in eachindex(z)
        e = zeros(length(z))
        e[j] = fd_steps[j]
        D[:, j] = (-F(z .+ 2e) .+ 8.0 .* F(z .+ e) .- 8.0 .* F(z .- e) .+ F(z .- 2e)) ./
                  (12.0 * e[j])
    end
    D
end

@testset "Control E: target matching, implicit midpoint" begin
    cl = target_matching_closed_loop(H, z)
    lhs, rhs = closed_loop_defect(cl.jacobians...)
    @test norm(lhs) > 1e-3
    # exact Jacobians: the identity holds to round-off, amplified by the linear solves
    @test norm(lhs - rhs) / norm(lhs) < 1e3 * eps()
    # the note's check with finite differences
    DΦ = fd4(y -> target_matching_closed_loop(H, y; jacobians = false).z, z)
    DΘ = fd4(y -> target_matching_parameters(H, y), z)
    Dg = fd4(y -> target_matching_closed_loop(H, y; jacobians = false).g, z)
    lhs_fd, rhs_fd = closed_loop_defect(DΦ, DΘ, Dg)
    @test norm(lhs_fd) > 1e-3
    @test norm(lhs_fd - rhs_fd) / norm(lhs_fd) < 1e-8
    @test norm(lhs_fd - lhs) / norm(lhs) < 1e-8
    # at fixed parameters the same step is symplectic
    step = forward_redistribution_step(H, ImplicitMidpointStep(), z[1:n], z[(n + 1):(2n)],
        cl.θ)
    @test norm(transpose(step.jacobian) * J * step.jacobian - J) < 1e-13
    @test step.z ≈ cl.z rtol = 1e-14
end

@testset "Control E: target matching, symplectic Euler" begin
    cl = target_matching_closed_loop(H, z; scheme = SymplecticEulerStep())
    lhs, rhs = closed_loop_defect(cl.jacobians...)
    @test norm(lhs) > 1e-3
    @test norm(lhs - rhs) / norm(lhs) < 1e3 * eps()
end

@testset "Variational closure: closed-loop symplecticity" begin
    vl = variational_closed_loop(z)
    DΦ, DΘ = vl.jacobians
    # the parameters move with the state, and still Φ*ω = ω
    @test norm(DΘ) > 1e-2
    @test norm(transpose(DΦ) * J * DΦ - J) < 1e-12
    @test abs(sum(vl.z[(n + 1):(2n)]) - sum(z[(n + 1):(2n)])) < 1e-15
    @test norm(vl.z - z) > 1e-2                                  # the step moves the markers
    # finite differences reach the same Jacobian to their truncation and round-off
    DΦ_fd = fd4(y -> variational_closed_loop(y; jacobians = false).z, z)
    @test norm(DΦ_fd - DΦ) / norm(DΦ) < 1e-8
    @test norm(transpose(DΦ_fd) * J * DΦ_fd - J) < 1e-8
    # stationarity: θ = θ₀ + Ψ(z_{1/2}) / κ
    zm = 0.5 .* (z .+ vl.z)
    Ψ, _, _ = cotangent_lift_modes(zm[1:n], zm[(n + 1):(2n)], 3)
    @test vl.θ ≈ [0.06, 0.03, 0.015] .+ Ψ ./ 2 rtol = 1e-14
end

@testset "cotangent_lift_modes: repulsion, AD gradients, parity and edges" begin
    # Two nearby markers: repulsive sign gives dp_mat[1, 1] < 0 < dp_mat[2, 1] and increases separation
    q2 = [0.5, 0.9]
    p2 = [0.0, 0.0]
    vals2, dq2, dp2 = cotangent_lift_modes(q2, p2, 1)
    @test vals2 == [0.0]
    @test iszero(dq2)
    @test dp2[1, 1] < 0 < dp2[2, 1]
    @test isapprox(dp2[1, 1], sin(q2[1] - q2[2]); rtol = 8 * eps())
    @test isapprox(dp2[2, 1], sin(q2[2] - q2[1]); rtol = 8 * eps())
    vl2 = variational_closed_loop(vcat(q2, p2); θ0 = [0.06], κ = 2.0)
    @test vl2.z[2] - vl2.z[1] > (q2[2] - q2[1]) + 0.04
    DΦ2, _ = vl2.jacobians
    J2 = canonical_J(2)
    @test norm(transpose(DΦ2) * J2 * DΦ2 - J2) < 1e-12
    @test abs(sum(vl2.z[3:4]) - sum(p2)) < 1e-15

    # Closed-form sign, AD gradients and even-kernel translation invariance on the 4-marker state
    q = z[1:n]
    p = z[(n + 1):(2n)]
    vals, dq_mat, dp_mat = cotangent_lift_modes(q, p, 3)
    vals_ref = [(1 / n) *
                sum((p[a] - p[b]) * sin(k * (q[a] - q[b])) for a in 1:n, b in 1:n)
                for k in 1:3]
    @test isapprox(vals, vals_ref; rtol = 8 * eps())
    J_ad = ForwardDiff.jacobian(
        y -> cotangent_lift_modes(y[1:n], y[(n + 1):(2n)], 3)[1], z)
    @test maximum(abs, dq_mat .- transpose(J_ad[:, 1:n])) < 1e-14
    @test maximum(abs, dp_mat .- transpose(J_ad[:, (n + 1):(2n)])) < 1e-14
    @test maximum(abs, sum(dq_mat; dims = 1)) < 1e-14
    @test maximum(abs, sum(dp_mat; dims = 1)) < 1e-14
    vals_s, dq_s, dp_s = cotangent_lift_modes(q .+ 0.73, p, 3)
    @test maximum(abs, vals_s .- vals) < 1e-14
    @test maximum(abs, dq_s .- dq_mat) < 1e-14
    @test maximum(abs, dp_s .- dp_mat) < 1e-14

    # Coincident markers: sin(0) == 0 gives vals == 0 and dp_mat == 0 identically
    vc, dqc, dpc = cotangent_lift_modes([1.2, 1.2], [0.3, -0.5], 3)
    @test iszero(vc)
    @test iszero(dpc)
    Jc_ad = ForwardDiff.jacobian(
        y -> cotangent_lift_modes(y[1:2], y[3:4], 3)[1], [1.2, 1.2, 0.3, -0.5])
    @test maximum(abs, dqc .- transpose(Jc_ad[:, 1:2])) < 1e-14

    # Generic precision: Float32, BigFloat, Int and mixed Float32/Float64
    v32, dq32, dp32 = cotangent_lift_modes(Float32.(q), Float32.(p), 3)
    @test eltype(v32) === Float32 && eltype(dq32) === Float32 && eltype(dp32) === Float32
    @test isapprox(v32, Float32.(vals); rtol = 16 * eps(Float32))
    @test isapprox(dq32, Float32.(dq_mat); rtol = 16 * eps(Float32))
    @test isapprox(dp32, Float32.(dp_mat); rtol = 16 * eps(Float32))
    vbig, dqbig, dpbig = cotangent_lift_modes(BigFloat.(q), BigFloat.(p), 2)
    @test eltype(vbig) === BigFloat && eltype(dqbig) === BigFloat &&
          eltype(dpbig) === BigFloat
    @test maximum(abs, vbig .- vals[1:2]) < 1e-14
    # Non-power-of-two N = 3 checks full BigFloat accuracy of 1/N
    q3b = BigFloat[0, 1, 3]
    p3b = BigFloat[0, 1, 2]
    v3b, _, _ = cotangent_lift_modes(q3b, p3b, 1)
    v3b_ref = (one(BigFloat) / 3) *
              sum((p3b[a] - p3b[b]) * sin(q3b[a] - q3b[b]) for a in 1:3, b in 1:3)
    @test abs(v3b_ref) > 0.1
    @test isapprox(v3b[1], v3b_ref; rtol = 16 * eps(BigFloat))
    vint, dqint, dpint = cotangent_lift_modes([0, 1], [1, 2], 1)
    @test eltype(vint) === Float64 && eltype(dqint) === Float64 &&
          eltype(dpint) === Float64
    @test isapprox(vint[1], sin(1.0); rtol = 8 * eps())
    vmix, dqmix, dpmix = cotangent_lift_modes(Float32.(q), p, 2)
    @test eltype(vmix) === Float64 && eltype(dqmix) === Float64 &&
          eltype(dpmix) === Float64
    @test isapprox(vmix, vals[1:2]; rtol = 16 * eps(Float32))
    @test isapprox(dqmix, dq_mat[:, 1:2]; rtol = 16 * eps(Float32))
    @test isapprox(dpmix, dp_mat[:, 1:2]; rtol = 16 * eps(Float32))
    vmix2, dqmix2, dpmix2 = cotangent_lift_modes(q, Float32.(p), 2)
    @test eltype(vmix2) === Float64 && eltype(dqmix2) === Float64 &&
          eltype(dpmix2) === Float64
    @test isapprox(vmix2, vals[1:2]; rtol = 16 * eps(Float32))
    @test isapprox(dqmix2, dq_mat[:, 1:2]; rtol = 16 * eps(Float32))
    @test isapprox(dpmix2, dp_mat[:, 1:2]; rtol = 16 * eps(Float32))
    # Element differences and trig calls run in promoted type T, avoiding narrow-type loss/overflow
    # and signed-Int wraparound
    vf32q, dqf32q, dpf32q = cotangent_lift_modes(Float32[0.5, 1.0], Float64[1.0, 2.0], 1)
    vf64q, dqf64q, dpf64q = cotangent_lift_modes(Float64[0.5, 1.0], Float64[1.0, 2.0], 1)
    @test isapprox(vf32q, vf64q; rtol = 8 * eps(Float64))
    @test isapprox(dqf32q, dqf64q; rtol = 8 * eps(Float64))
    @test isapprox(dpf32q, dpf64q; rtol = 8 * eps(Float64))
    vib, _, _ = cotangent_lift_modes([0, 1], BigFloat[1, 2], 1)
    @test eltype(vib) === BigFloat
    @test isapprox(vib[1], sin(BigFloat(1)); rtol = 8 * eps(BigFloat))
    vovf, dqovf, dpovf = cotangent_lift_modes(Float64[0.5, 0.9], Float32[2.0f38, -2.0f38], 1)
    vovf_ref, dqovf_ref, dpovf_ref = cotangent_lift_modes(
        Float64[0.5, 0.9], Float64.(Float32[2.0f38, -2.0f38]), 1)
    @test all(isfinite, vovf) && all(isfinite, dqovf) && all(isfinite, dpovf)
    @test isapprox(vovf, vovf_ref; rtol = 8 * eps(Float64))
    @test isapprox(dqovf, dqovf_ref; rtol = 8 * eps(Float64))
    @test isapprox(dpovf, dpovf_ref; rtol = 8 * eps(Float64))
    vext, _, _ = cotangent_lift_modes([typemax(Int), -1], [1, 2], 1)
    @test isapprox(vext[1], -sin(Float64(typemax(Int)) - Float64(-1)); rtol = 8 *
                                                                              eps(Float64))
    @test abs(vext[1]) > 0.9

    # Edge cases and input guards
    v0, dq0, dp0 = cotangent_lift_modes(q, p, 0)
    @test isempty(v0) && size(dq0) == (n, 0) && size(dp0) == (n, 0)
    @test_throws r"^ArgumentError: cotangent_lift_modes: M must be non-negative" cotangent_lift_modes(
        q, p, -1)
    @test_throws r"^DimensionMismatch: cotangent_lift_modes: q has length 2, p has length 3" cotangent_lift_modes(
        [0.5, 0.9], [0.0, 0.0, 0.0], 1)
    @test_throws r"^DimensionMismatch: cotangent_lift_modes: q has length 3, p has length 2" cotangent_lift_modes(
        [0.5, 0.9, 1.2], [0.0, 0.0], 1)
    @test_throws r"^ArgumentError: cotangent_lift_modes: q and p must be non-empty" cotangent_lift_modes(
        Float64[], Float64[], 1)
    @test_throws r"^ArgumentError: cotangent_lift_modes: q and p must be non-empty" cotangent_lift_modes(
        Float64[], Float64[], 0)
    @test_throws r"^ArgumentError: offset arrays are not supported" cotangent_lift_modes(
        Base.IdentityUnitRange(0:1), [0.0, 0.0], 1)
    @test_throws r"^ArgumentError: offset arrays are not supported" cotangent_lift_modes(
        [0.5, 0.9], Base.IdentityUnitRange(0:1), 1)
end

@testset "Corollary (i): positions reset onto a fixed grid" begin
    q_grid = collect(range(0, 2π; length = n + 1)[1:n])
    D = [zeros(n, 2n); zeros(n, n) I(n)]
    @test D ≈ ForwardDiff.jacobian(y -> fixed_grid_closed_loop(y, q_grid), z)
    @test transpose(D) * J * D == zeros(2n, 2n)
end
