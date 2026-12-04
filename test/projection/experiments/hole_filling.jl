# Functional tests of the hole-filling experiment driver (`hole_filling_experiment`,
# `hole_filling_problem`, `hole_remap_method`, `projected_weight_errors`) on a reduced lattice
# (`nL = 16`, `HatProjection(12, 13)`, `nξ = 8`, `nv = 9`, `nw = 4`, `nℓ = 3`, `stages = 2`,
# `ncharge = 12`, `maxit = 10`): exercises all five variants, both hole positions (`π/2` and `π`
# with seeded start), `verbose = true`, `remap` equivalence, momentum and weight conservation,
# charge-conserving reweighting, non-separable sensitivities, and area-preserving controls.
# Full-resolution (`nL = 48`) verification of every published table number lives in
# `scripts/projection/hole_filling.jl`.

using ParticleRemapping
using Random
using Test

const VARIANTS = (:weight_dependent, :control_A, :control_B, :non_separable, :control_C)
const SMALL_HP = HatProjection(12, 13)
const SMALL_KW = (; projection = SMALL_HP, moser_steps = 15, ncharge = 12, maxit = 10,
    nξ = 8, nv = 9, nw = 4, nℓ = 3, stages = 2)

function experiment_and_output(; kwargs...)
    mktemp() do path, io
        e = redirect_stdout(() -> hole_filling_experiment(; verbose = true, kwargs...), io)
        close(io)
        e, read(path, String)
    end
end

printed(out, v) = only(filter(l -> startswith(strip(l), "$v "), split(out, '\n')))

@testset "hole_remap_method validation" begin
    @test_throws r"^ArgumentError: unknown variant" hole_remap_method(:unknown)
end

@testset "Hole filling (reduced functional test, x_h = π/2)" begin
    prob = hole_filling_problem(; hole_x = π / 2, nL = 16, hole_a = 0.9, hole_b = 0.8)
    Random.seed!(20261119)
    e, output = experiment_and_output(; hole_x = π / 2, problem = prob, SMALL_KW...)
    res = e.results

    @testset "set-up and spline resolution forwarding" begin
        @test e.problem.N == 244
        @test e.problem.nL^2 - e.problem.N == 12
        @test e.before.fill == 0
        @test e.target_diagnostics.fill > 0.5
        @test length(res[:weight_dependent].θ) == 136
        @test length(res[:non_separable].θ) == 432
        e1 = hole_filling_experiment(; hole_x = π / 2, problem = prob,
            targets = e.targets, variants = (:weight_dependent, :non_separable),
            SMALL_KW..., stages = 1, maxit = 1)
        @test length(e1.results[:weight_dependent].θ) == 68
        @test length(e1.results[:non_separable].θ) == 216
    end

    @testset "momentum and total weight" begin
        for v in VARIANTS
            @test res[v].ΔP < 1e-15
            @test res[v].Δw < 1e-12
            @test occursin(string(res[v].status.code), printed(output, v))
        end
    end

    @testset "charge-conserving reweighting" begin
        for v in (:θ0, VARIANTS...)
            r = res[v]
            @test r.charge_ok && r.charge_res_c < 1e-12 && minimum(r.wc) > 0
            @test r.charge_its <= 16
            @test r.charge_res > 1e-3         # must fail: target weights alone miss grid charge
        end
    end

    @testset "fill and area-preserving controls" begin
        for v in VARIANTS
            @test res[v].ratio < 1
        end
        @test res[:weight_dependent].diagnostics.fill >
              res[:control_B].diagnostics.fill + 0.2
        @test res[:non_separable].diagnostics.fill > res[:control_C].diagnostics.fill + 0.2
    end

    @testset "sensitivities of the non-separable map" begin
        Random.seed!(20261119)
        r = res[:non_separable]
        err = nonseparable_sensitivity_error(
            r.parametrisation, r.θ, prob.x0, prob.p0, prob.w0)
        err_nc = nonseparable_sensitivity_error(
            r.parametrisation, r.θ, prob.x0, prob.p0, prob.w0; centroid_terms = false)
        @test err < 1e-10
        @test err_nc > 2e-2                   # must fail: missing centroid shift/boost terms
    end

    @testset "remap equivalence" begin
        method = NonSeparableRemap(; L = prob.L, V = prob.V, projection = SMALL_HP,
            moser_steps = 15, maxit = 10, nξ = 8, nv = 9, nℓ = 3, stages = 2,
            charge = ChargeConservingReweighting(prob.L, 12),
            density = (xs, vs) -> prob.density.(xs, vs), solver = :gauss_newton)
        out = remap(method, prob.markers; targets = e.targets)
        r = res[:non_separable]
        @test out.info.X == r.X && out.info.P == r.P
        @test out.markers.x == mod.(r.X, prob.L)
        @test out.markers.w == r.wc
        @test out.markers.v == r.vc
        @test all(0 .<= out.markers.x .< prob.L)
        @test abs(total_momentum(out.markers) - total_momentum(prob.markers)) <
              1e-12 * sum(abs, prob.p0)
        @test total_weight(out.markers) ≈ total_weight(prob.markers) rtol = 1e-12
    end
end

@testset "Hole filling (reduced functional test, x_h = π seeded)" begin
    prob = hole_filling_problem(; hole_x = Float64(π), nL = 16, hole_a = 0.9, hole_b = 0.8)
    tg = projection_targets(SMALL_HP, prob.x0, prob.v0, prob.w0; L = prob.L, V = prob.V,
        steps = 15, density = (xs, vs) -> prob.density.(xs, vs))
    Random.seed!(20261119)
    es = hole_filling_experiment(; hole_x = Float64(π), problem = prob, targets = tg,
        seed = 101, variants = (:weight_dependent, :control_B, :non_separable), SMALL_KW...)
    @test es.targets === tg
    θ0 = es.results[:θ0]
    @test θ0.charge_ok && θ0.charge_res_c < 1e-12
    for v in (:weight_dependent, :control_B, :non_separable)
        r = es.results[v]
        @test r.ΔP < 1e-15 && r.Δw < 1e-12
        @test r.charge_ok && r.charge_res_c < 1e-12 && minimum(r.wc) > 0
        @test r.ratio < 1
    end
    @test es.results[:weight_dependent].diagnostics.fill > θ0.diagnostics.fill + 0.2
    @test es.results[:weight_dependent].diagnostics.fill >
          es.results[:control_B].diagnostics.fill + 0.2
    @test es.results[:non_separable].diagnostics.fill >
          es.results[:control_B].diagnostics.fill + 0.2
end

@testset "Relative error of projected target weights (reduced)" begin
    for hole_x in (Float64(π), π / 2)
        prob = hole_filling_problem(; hole_x, nL = 16, hole_a = 0.9, hole_b = 0.8)
        errs = projected_weight_errors(prob; projection = SMALL_HP, moser_steps = 15)
        @test length(errs) == 4
        @test all(b -> isfinite(b.rms) && b.rms > 0 && isfinite(b.max) && b.max >= b.rms, errs)
    end
end
