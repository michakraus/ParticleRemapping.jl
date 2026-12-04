# Functional test of the dynamical low-rank target-weight experiment (`dlra_weights_experiment`)
# on a reduced grid and lattice (`nL = 16`, `nx = 32`, `nv = 64`, `T = 1.0`, `dt = 0.05`,
# `HatProjection(12, 13)`, `nξ = 8`, `nv = 9`, `nℓ = 3`, `stages = 2`, `ncharge = 12`, `maxit = 8`):
# exercises the characteristic push, BUG low-rank solves across tolerances and fixed rank 1,
# lumped projection weights, selective `NonSeparableRemap` fits with `method_kwargs`,
# charge-conserving reweighting, error monotonicity with tolerance, and the rank-1 failure control.
# Full-resolution verification of every published table number lives in
# `scripts/projection/dlra_weights.jl`.

using ParticleRemapping
using Random
using Test

const FITTED_SOURCES = ("f(T)", "ϑ = 1e-5", "rank 1")
const UNFIT_SOURCES = ("ϑ = 1e-3", "projection")

Random.seed!(20261119)
prob = hole_filling_problem(; hole_x = Float64(π), nL = 16, hole_a = 0.9, hole_b = 0.8)
e = dlra_weights_experiment(; problem = prob, projection = HatProjection(12, 13),
    nx = 32, nv = 64, T = 1.0, dt = 0.05, tolerances = (1e-3, 1e-5),
    fit = FITTED_SOURCES, moser_steps = 15, ncharge = 12, maxit = 8,
    method_kwargs = (; nξ = 8, nv = 9, nℓ = 3, stages = 2))
res = e.results

@testset "Target weights from a dynamical low-rank density (reduced functional test)" begin
    @testset "push" begin
        @test maximum(abs, e.vT) < prob.V
        @test e.pushed.fill == 0
        @test e.pushed.largest_empty > 0
        @test e.pushed.discrepancy > 0
    end

    @testset "every source and selective fitting" begin
        @test Set(keys(res)) == Set((FITTED_SOURCES..., UNFIT_SOURCES...))
        for name in (FITTED_SOURCES..., UNFIT_SOURCES...)
            @test res[name].nneg == 0
        end
        @test res["f(T)"].errs[1].max < 1e-12
        for name in FITTED_SOURCES
            r = res[name]
            @test length(r.θ) == 432
            @test r.ΔP < 1e-12
            @test r.charge_ok && r.charge_res_c < 1e-12 && minimum(r.wc) > 0
            @test r.ratio < 1
        end
        for name in UNFIT_SOURCES
            @test !haskey(res[name], :θ)
        end
    end

    @testset "low-rank convergence and rank-1 control" begin
        s1 = e.solutions["rank 1"]
        s3 = e.solutions["ϑ = 1e-3"]
        s5 = e.solutions["ϑ = 1e-5"]
        @test ParticleRemapping.lowrank_rank(s1.f) == 1
        @test s1.mass_error < 1e-12
        @test maximum(s3.ranks) < maximum(s5.ranks) < length(e.grid.x) ÷ 2
        @test s5.mass_error < s3.mass_error
        for b in 1:4
            @test res["ϑ = 1e-5"].errs[b].rms < res["ϑ = 1e-3"].errs[b].rms
        end
        # must fail: fixed rank 1 misses the sheared density
        @test res["rank 1"].errs[1].rms > 0.05
    end
end
