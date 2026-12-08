# The rounding error of `kernel_density_ratio` for one source and one evaluation point, and of the
# closed-form kernel that `test/sliced/reweighting.jl` compares it with, against the exact value
# in 256-bit BigFloat of the same Float64 inputs. Prints both errors in units of eps and checks
# that their sum stays below the first-order bound of the test,
#     (s² / hx² (14 + 4 / s) + 15E + 9) u,  u = eps / 2.
# At Lx = 4, hx = 0.3, cos(Δx / s) lies in [0.5, 1), so one ulp of it is eps / 2 and changes the
# closed form by (s² / hx²) eps / 2 = 9 eps relative.
#
#     julia --startup-file=no --project=scripts scripts/sliced/kernel_ratio_error_bound.jl

using ParticleRemapping
using Printf: @printf
using Test

println("Julia ", VERSION)
@testset "rounding error of the kernel density ratio" begin
    for (Lx, hx, hv) in Iterators.product((1.3, 4.0), (0.3, 0.6), (0.25, 0.5))
        s = Lx / π
        Δx, Δv = 0.7, -0.4
        E = (2s^2 * (1 - cos(Δx / s)) / hx^2 + Δv^2 / hv^2) / 2
        K = exp(-E)
        r = kernel_density_ratio([0.2 + Δx], [0.1 + Δv], [0.2], [0.1], [1.7]; hx, hv, Lx)
        exact = setprecision(BigFloat, 256) do
            sb = big(s)
            big(1.7) * exp(-(2sb^2 * (1 - cos(big(Δx) / sb)) / big(hx)^2 +
                  big(Δv)^2 / big(hv)^2) / 2)
        end
        err_code = Float64(abs(r[1] - exact) / exact) / eps()
        err_ref = Float64(abs(1.7K - exact) / exact) / eps()
        bound = (s^2 / hx^2 * (14 + 4 / s) + 15E + 9) / 2
        @printf("  Lx = %.1f  hx = %.1f  hv = %.2f  s²/hx² = %5.2f  code %5.2f eps  closed form %5.2f eps  bound %6.1f eps\n",
            Lx, hx, hv, s^2 / hx^2, err_code, err_ref, bound)
        @test err_code + err_ref < bound
    end
end
