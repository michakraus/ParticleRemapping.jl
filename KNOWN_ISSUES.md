# Known issues

## Upstream

### K1 · SimpleSplines 0.4 returns NaN derivatives at `x = 0` of a periodic basis

- **location:** `src/redistribution/hamiltonians.jl:42`
- **problem:** A periodic B-spline basis of SimpleSplines 0.4, evaluated at a dual number exactly
  at the knot `x = 0`, returns NaN derivative partials for every basis function; the value is
  correct, and the derivative at another knot is finite. The pairwise Hamiltonian of
  `Redistribution` evaluates the self pair `x_a − x_a` at the plain number 0, whose derivative
  vanishes identically, to avoid it; the workaround can go when SimpleSplines is fixed.
- **evidence:**
  ```julia
  using SimpleSplines, ForwardDiff
  using SimpleSplines: BSplineBasis, UniformMesh, Periodic, evaluate
  bx = BSplineBasis(UniformMesh(8, (0.0, 2π)), 4, Periodic())
  ForwardDiff.derivative(t -> evaluate(bx, 6, t, 0), 0.0)      # NaN
  ForwardDiff.derivative(t -> evaluate(bx, 6, t, 0), 1e-12)    # -0.6366197723683921
  ForwardDiff.derivative(t -> evaluate(bx, 6, t, 0), 2π / 8)   # -0.2122065907891938
  ```
- **kind:** upstream
- **found:** 2026-11-20

### K17 · The saddle fit of the hole-filling experiment leaves the saddle in some runs and ends there in others

- **location:** `scripts/projection/hole_filling.jl`, `accepted_codes` and `quoted_numbers`
- **problem:** the weight-dependent fit of the hole-filling experiment from `θ = 0` at `x_h = π`
  reaches the mirror-symmetric saddle, and whether it leaves it changes from run to run on one
  Julia with one set of dependencies. With GeometricSolvers 0.1.0, ForwardDiff 1.5.0 and
  SimpleSolvers 0.14.4 on Julia 1.13.4, it leaves the saddle in the job "Julia 1" of CI run
  46667238974 and ends on `MAXITERS` with `empty = 1.41`, `fill = 0.94`, `objective = 0.317`, and
  it ends on the saddle with `SUCCESS` and `stationary` in the job "Julia min" of the same run; with
  GeometricSolvers 0.1.1 it leaves the saddle in the job "Julia min" of CI run 46826643193
  (`1.42`, `1.05`, `0.330`, `MAXITERS`). On a Julia with a prerelease tag it ends on the saddle
  with `SUCCESS` and `stationary` on some builds and after 2 iterations with `LINESEARCH_FAILED`
  on others, at the saddle numbers in both cases; with `LINESEARCH_FAILED` the stationarity ratio
  is `4.03e-5` against the bound `1e-8`. Under `Downgrade` (`ForwardDiff v1.4.0`, `SimpleSplines
  v0.5.0`, `GeometricSolvers v0.1.0`) it leaves the saddle. The outcome changes from build to
  build and from job to job, so it is rounding at the saddle. The script accepts
  `MAXITERS` with the numbers of the row "weight-dependent" or `SUCCESS, stationary` with the
  numbers of the row "at the saddle", and on a Julia with a prerelease tag also
  `LINESEARCH_FAILED` with the saddle numbers; it checks the stationarity ratio where the fit
  ends stationary. Reported as
  [JuliaGNI/GeometricSolvers.jl#124](https://github.com/JuliaGNI/GeometricSolvers.jl/issues/124);
  the entry can go when the outcome at the saddle no longer changes between runs.
- **evidence:** CI run 45653025090, job "Julia nightly - ubuntu-latest", on commit `cad5bb8`:
  ```
  hole table, x_h = 3.1416, weight_dependent: 1.807122024142029 0.4678362573099415 0.9265457135502585 0.004241059149177599 1.844606460379962 0.4678362573099415 0.007980562889722034, LINESEARCH_FAILED
  Expression: stationarity_ratio(e, :weight_dependent) < 1.0e-8
   Evaluated: 4.0260004156085914e-5 < 1.0e-8
  ```
  On the same run, control A and control B at `x_h = π` end `SUCCESS, stationary`. With the same
  GeometricSolvers commit `d41d379`, the row ended `SUCCESS, stationary` on the nightly build
  1.15.0-DEV.996 on an AMD EPYC 7763 (znver3), in CI run 45596795331 on commit `a00c653`, and on
  the nightly build 1.15.0-DEV.1022 on an AMD EPYC 9V74 (znver4) and on 1.14.0-beta1, in CI run
  45789972016 on commit `839eae5`:
  ```
  hole table, x_h = 3.1416, weight_dependent: 1.807122024143528 0.4678362573099415 0.9265457135502759 0.00424105914917651 1.8446064603808374 0.4678362573099415 0.00798056288963116, SUCCESS, stationary
  ```
  CI run 46667238974 on commit `c62d112`, Julia 1.13.4 and GeometricSolvers v0.1.0 in both
  jobs, "Julia 1" and "Julia min":
  ```
  hole table, x_h = 3.1416, weight_dependent: 1.40997481989579 0.935672514619883 0.3174795820694085 0.04421246463238389 1.470031115876277 0.8187134502923976 0.13647915622576898, MAXITERS
  hole table, x_h = 3.1416, weight_dependent: 1.8071220241426358 0.4678362573099415 0.9265457135502764 0.0042410591491773815 1.844606460380385 0.4678362573099415 0.007980562889671226, SUCCESS, stationary
  ```
- **kind:** upstream
- **found:** 2026-11-25

## Remapping

### K9 · The Schur-complement step of the gauge rezoning solves a dense system

- **location:** `src/remapping/gauge.jl:247`
- **problem:** `gauge_newton_step` with `solver = :schur` converts the sparse, periodic
  block-tridiagonal Schur complement `G diag(H)⁻¹ Gᵀ` to a dense `Matrix` and solves it by the
  dense pseudo-inverse `pinv` of its Jacobi equilibration, a singular value decomposition, at the
  cost `O((|K| N_g)³)`; a block-tridiagonal solve costs `O(|K|³ N_g)`. In 3d3v with `N_g = 32`
  per dimension and `K = {charge, energy}` an LU factorisation of the dense Schur matrix takes
  `1.9e14` operations and `3.4e10` bytes, and the pseudo-inverse takes more.
- **evidence:** `pinv(S ./ d ./ d'; rtol = 1e-10)` with `S = Matrix(gauge_schur_matrix(H, G))`
  and `d` the column norms of `Diagonal(1 ./ sqrt.(abs.(H))) * permutedims(G)`;
  `scripts/remapping/cost_3d3v.jl` prints the counts of the LU factorisation.
- **kind:** found late
- **found:** 2026-11-20

### K41 · The minimum-norm Schur step truncates at `1e-10`, below the precision of `Float32`

- **location:** `src/remapping/gauge.jl:247`
- **problem:** `gauge_newton_step` with `solver = :schur` counts a singular value of the
  equilibrated Schur matrix as zero at or below `1e-10` of the largest, for every element type;
  in `Float32`, whose `eps` is `1.2e-7`, the round-off of a rank-deficient Schur matrix lies above
  that bound, so the pseudo-inverse keeps it and the multipliers carry the inverse round-off. In
  `BigFloat` the step throws a `MethodError`, because `LinearAlgebra` has no `svd!` for it.
- **evidence:** `pinv(Float32[1 1; 1 1]; rtol = 1e-10)` returns entries of about `3.7e7`
  (`3.7062084f7`, Julia 1.13.4), with its default tolerance about `0.25` in each entry.
  `gauge_newton_step(ones(Float32, 3), Float32[1 1 0; 1 1 0], zeros(Float32, 3), Float32[1, 1])`
  returns the multipliers `[-2.334316, -0.25147036]`, where the minimum-norm solution is
  `[0.25, 0.25]`; with `BigFloat` arguments it throws
  `MethodError: no method matching svd!(::Matrix{BigFloat}; …)`.
- **kind:** found late
- **found:** 2026-11-30; the decided tolerance `rtol = 1e-10` of the minimum-norm Schur step,
  with the precisions of the plan limited to `Float64`

### K42 · `gauge_kkt_matrix` does not infer its return type

- **location:** `src/remapping/gauge.jl:202`
- **problem:** `gauge_kkt_matrix` infers `Any`, so the `solver = :kkt` branch of
  `gauge_newton_step` infers `Tuple{Any, Any}`.
- **evidence:** on Julia 1.13.4,
  `Base.return_types(gauge_kkt_matrix, (Vector{Float64}, SparseMatrixCSC{Float64, Int}))` returns
  `Any[Any]`, and `Base.return_types(gauge_newton_step, (Vector{Float64},
  SparseMatrixCSC{Float64, Int}, Vector{Float64}, Vector{Float64}))` returns
  `Any[Tuple{Any, Any}]`.
- **kind:** defect
- **found:** 2026-12-01

## Redistribution

### K2 · The relaxation step of `SplineRedistribution` does not scale with the number of markers

- **location:** `src/redistribution/method.jl:62`
- **problem:** The repulsive gradient descent of `declustering_relaxation` sums over all pairs,
  and the default `relax_step = 0.006` fits the 16 markers of the verification; for more markers
  the targets leave the velocity box and `remap` fails in the KKT solve.
- **evidence:** 900 markers with uniform positions on `[0, 2π)`, `v ~ N(0, 1)` and equal weights
  (`MersenneTwister(1)`): 309 of the 900 relaxed targets leave the velocity box, up to
  `|v̄| = 6.16`, outside `Vmax = 3.5`, and `remap(SplineRedistribution(), markers)` throws
  `ArgumentError: matrix contains Infs or NaNs` from the solve in `kkt_spline_projection`;
  `scripts/redistribution/failure_cases.jl` prints it.
- **kind:** defect
- **found:** 2026-11-20

### K3 · `remap` with `SplineRedistribution` does not report a step that misses its targets

- **location:** `src/redistribution/method.jl:108`
- **problem:** `remap` returns without an error when the symplectic step does not reach the
  targets; only `info.target_error` shows it.
- **evidence:** the 244 markers of `hole_filling_problem(; nL = 16, hole_a = 0.9, hole_b = 0.8)`
  with `SplineRedistribution(; Vmax = 4.0, relax_step = 0.006 * 16 / 256)`: `remap` returns after
  44 s with `info.target_error = 1.98e8`, the contraction number 4.85e8 and the Newton residual
  3.96e8, a change of the kinetic energy of 3394 (of 2.933) and of the total momentum of 0.165;
  the total weight is kept to 1.8e-15 (`scripts/redistribution/failure_cases.jl`).
- **kind:** defect
- **found:** 2026-11-20

### K4 · The verification case of the redistribution violates the contraction condition

- **location:** `docs/src/redistribution/solver.md`
- **problem:** The contraction number of the implicit midpoint step at the stage point is 2.266 in
  the verification (2.01 with the second relaxation), above the sufficient bound 1, and one step of
  symplectic Euler reaches another root (`‖∇_x ∇_p̄ H‖ = 1.391`); the verification uses two
  substeps for symplectic Euler, and the midpoint Newton solve still reaches the targets to
  round-off.
- **evidence:** `test/redistribution/solver.jl`, and the table "symplectic Euler target error, two
  substeps" in the verification chapter of the manual.
- **kind:** found late
- **found:** 2026-11-20

### K36 · The class of `SplineRedistribution` on `wave_case(; N = 16, T = 25)` at seed 0 depends on round-off

- **location:** `src/redistribution/method.jl:108`
- **problem:** the `remap` of `case_method(:spline, wave_case(; N = 16, T = 25))` on the box
  `V = 3` at seed 0 passes on Julia 1.13.4 and leaves markers outside the box on Julia
  1.14.0-beta1, so the class `pass` of this row in the tables of the standard benchmark depends
  on the Julia version.
- **evidence:** with one BLAS thread (`BLAS.set_num_threads(1)`),
  `r = run_case(:spline, wave_case(; N = 16, T = 25))` gives `r.after.outside.count == 0` and
  the largest `|v|` 2.71 on Julia 1.13.4 (as the committed `W16/summary.csv`), and 5 markers
  outside with the largest `|v|` 5.07, 89 empty cells and the relative standard deviation 2.84
  (class `outside`) on Julia 1.14.0-beta1. With the positions moved by `±1e-13` relative, the
  remap leaves 0 markers outside on both versions, with the largest `|v|` 2.74 and 2.71 on 1.13.4
  and 2.02 and 2.68 on 1.14.0-beta1.
- **kind:** defect
- **found:** 2026-11-29; the perturbation probe of the quoting rule on the pages of the
  standard benchmark

### K67 · `cotangent_lift_modes` evaluates element differences and trig calls in the input types rather than `T`

- **location:** `src/redistribution/closedloop.jl:149-155`
- **problem:** `cotangent_lift_modes` computes `q[a] - q[b]`, `sin`/`cos` and `p[a] - p[b]` in the
  input element types before multiplying by `inv_n::T`, so mixed-precision arguments lose precision
  or overflow in the narrower type and extreme signed integers wrap in `q[a] - q[b]`.
- **evidence:** on Julia 1.13.4:
  `cotangent_lift_modes(Float32[0.5, 1.0], Float64[1.0, 2.0], 1)[1]` differs from
  `cotangent_lift_modes(Float64[0.5, 1.0], Float64[1.0, 2.0], 1)[1]` by `1.09e-8`;
  `cotangent_lift_modes([0, 1], BigFloat[1, 2], 1)[1][1]` differs from `sin(BigFloat(1))` by
  `1.78e-18`; `cotangent_lift_modes(Float64[0.5, 0.9], Float32[2.0f38, -2.0f38], 1)[1]` returns
  `[-Inf]`; `cotangent_lift_modes([typemax(Int), -1], [1, 2], 1)[1]` wraps to `[0.0]` where
  `BigInt` inputs give `[-0.9999303766734422]`.
- **kind:** found late
- **found:** 2026-12-04; the formula of the requirement *Repulsive `cotangent_lift_modes` and
  even-kernel docstring*

### K68 · `cotangent_lift_modes` overflows near `floatmax(T)` and underflows subnormal `p` before scaling

- **location:** `src/redistribution/closedloop.jl:149-155`
- **problem:** `cotangent_lift_modes` forms `(p[a] - p[b])`, `inv_n * (p[a] - p[b]) * k` and
  `k * (q[a] - q[b])` without power-of-two scaling, so extreme `p` overflows to `±Inf` before
  `* c` or `* inv_n`, subnormal `p` underflows in `inv_n * (p[a] - p[b])` before `* k * c`, and
  `q` near `floatmax(T)` overflows `k * (q[a] - q[b])` to `Inf` and throws `DomainError` in `sin`.
- **evidence:** on Julia 1.13.4:
  `cotangent_lift_modes([0.0, acos(0.1) / 5], [floatmax(Float64) / 2, 0.0], 5)[2][1, 5]` returns
  `Inf`; `cotangent_lift_modes([0.0, acos(0.5)], [0.7 * floatmax(Float64), -0.7 * floatmax(Float64)], 1)[2][1, 1]`
  returns `Inf`; `cotangent_lift_modes([0.5, 0.9], [nextfloat(0.0), 0.0], 5)[2][1, 5]` returns
  `0.0`; `cotangent_lift_modes([floatmax(Float64) / 2, 0.0], [0.0, 1.0], 3)` throws
  `DomainError with Inf`.
- **kind:** found late
- **found:** 2026-12-04; the formula of the requirement *Repulsive `cotangent_lift_modes` and
  even-kernel docstring*

### K69 · `cotangent_lift_modes` does not guard non-finite inputs or skip self-pairs `a == b`

- **location:** `src/redistribution/closedloop.jl:147-158`
- **problem:** `cotangent_lift_modes` neither refuses non-finite `q` or `p` at entry nor documents
  propagation, and its full `a in 1:n, b in 1:n` loop forms `(p[a] - p[a]) = Inf - Inf = NaN` on
  self-pairs `a == b`.
- **evidence:** on Julia 1.13.4:
  `cotangent_lift_modes([0.5, 0.9], [Inf, 0.0], 1)` returns `vals = [NaN]` and
  `dq = [NaN; -Inf;;]`; `cotangent_lift_modes([Inf, 0.0], [0.0, 1.0], 1)` throws
  `DomainError with Inf`; `cotangent_lift_modes([NaN, 0.0], [0.0, 1.0], 1)[1]` returns `[NaN]`.
- **kind:** found late
- **found:** 2026-12-04; the decided edge guards of the requirement *Repulsive
  `cotangent_lift_modes` and even-kernel docstring*

### K70 · `variational_closed_loop` does not infer a concrete return type

- **location:** `src/redistribution/closedloop.jl:184`
- **problem:** `variational_closed_loop` returns `jacobians = nothing` or `jacobians = (DΦ, DΘ)`
  from the runtime `Bool` keyword `jacobians`, and its Jacobian closures widen `(DΦ, DΘ)` to
  `Tuple{Any, Any}`, so `@inferred variational_closed_loop(z)` fails.
- **evidence:** on Julia 1.13.4 with `z = closed_loop_example().z`,
  `Base.return_types(variational_closed_loop, (typeof(z),))` returns
  `Any[Union{@NamedTuple{z::Vector{Float64}, θ::Vector{Float64}, jacobians::Nothing}, NamedTuple{(:z, :θ, :jacobians), <:Tuple{Vector{Float64}, Vector{Float64}, Tuple{Any, Any}}}}]`.
- **kind:** defect
- **found:** 2026-12-04

### K71 · `test/redistribution/method.jl` draws random numbers with no fixed seed

- **location:** `test/redistribution/method.jl:59`
- **problem:** the multi-dimensional rejection testset in `test/redistribution/method.jl` builds
  its test markers with unseeded `rand(2, 4)` calls from the global RNG.
- **evidence:** `test-layout.jl --check` exits 1 with
  `[seed] redistribution/method.jl draws random numbers with no fixed seed` on
  `Markers(rand(2, 4), rand(2, 4), ones(4))` at `test/redistribution/method.jl:59`.
- **kind:** missing test
- **found:** 2026-12-04

### K72 · `test/redistribution/closedloop.jl` checks mixed precision only in `(Float32.(q), p)` order

- **location:** `test/redistribution/closedloop.jl:139-144`
- **problem:** `test/redistribution/closedloop.jl` tests mixed `Float32`/`Float64` inputs to
  `cotangent_lift_modes` only with `(Float32.(q), p)` and not `(q, Float32.(p))`, so replacing
  `T = float(promote_type(eltype(q), eltype(p)))` with `T = float(eltype(p))` at
  `src/redistribution/closedloop.jl:141` passes all tests.
- **evidence:** mutating `T = float(promote_type(eltype(q), eltype(p)))` to
  `T = float(eltype(p))` at `src/redistribution/closedloop.jl:141` survives
  `test/redistribution/closedloop.jl`; `cotangent_lift_modes(q, Float32.(p), 2)` returns
  `(Float64, Float64, Float64)` arrays matching the `Float64` reference to
  `(2.77e-9, 3.75e-9, 0.0)`.
- **kind:** missing test
- **found:** 2026-12-04; the scenario *`cotangent_lift_modes` repulsion, AD gradients, parity, and
  edge guards* of the requirement *Repulsive `cotangent_lift_modes` and even-kernel docstring*

## Projection

### K10 · The density-interpolation flow solves its Poisson problem with a dense pseudo-inverse

- **location:** `src/projection/targets.jl:105`
- **problem:** `moser_targets` forms the dense five-point Laplacian on the `nX × nV` nodes of the
  hats and applies its pseudo-inverse, `O(M³)` operations on `M` nodes; this fits `d = 1`
  (`M = 1056`) but not `d = 3` (`M = 1.2·10⁹`); a Fourier transform in `x` and a cosine transform
  in `v` diagonalise the operator at `O(M log M)`.
- **evidence:** `scripts/projection/higher_dimensions.jl`; the section *The cost in 3d3v* of the
  manual's projection chapter.
- **kind:** found late
- **found:** 2026-11-20

### K11 · The target points of markers outside the velocity box of the projection diverge

- **location:** `src/projection/targets.jl`
- **problem:** for a marker with `|v| > V`, the density-interpolation flow of `projection_targets`
  is not defined, and its target moves far out of the box; in a run with repeated remaps a remap
  that leaves markers outside the box sends their targets out of it at the next remap, where the
  density underflows at a target and `remap` stops with a zero target weight; where the target
  weight underflows without vanishing, the run goes on as K18 says.
- **evidence:** `standard_remap_history(:projection; variant = :positive)` (the long run of the
  standard experiments, box `V = 3`) on macOS with Julia 1.13.4: the fit of the first remap at
  `t = 5` ends `MAXITERS` after its 20 iterations, and the largest speed after it is 34.46; at
  `t = 10` the largest speed of a target is 34.4, and `remap` throws `DomainError with 0.0: the
  target weights must be positive`. With `:nonseparable` the largest speed after the first remap
  is 31.44, and the run ends as K18 says.
- **kind:** defect
- **found:** 2026-11-22

### K12 · The charge-conserving reweighting fails for markers in the columns of its spline cells

- **location:** `src/projection/charge.jl`
- **problem:** with one marker column at the centre of each of the `n` spline cells, the cubic
  B-splines at the markers do not see the alternating mode, so the Hessian `A diag(w) Aᵀ` of
  `charge_reweight` is singular up to round-off; whether its Cholesky test passes depends on the
  platform, and the iteration stops with `converged = false`, after no step or after one; inside
  `KickDriftRemap` and `NonSeparableRemap` the weights `wc` of such a run replace the target
  weights with only `charge_converged = false` to show it, while `remap` of a
  `ChargeConservingReweighting` throws.
- **evidence:** `hole_filling_problem(; nL = 16, hole_a = 0.9, hole_b = 0.8)` with
  `KickDriftRemap(; nξ = 8, nv = 10, nw = 4, projection = HatProjection(12, 13), maxit = 2,
  stages = 3, charge = ChargeConservingReweighting(2π, 16))`: smallest eigenvalue of the Hessian
  `4.4·10⁻¹⁷`, largest `0.49`; one Newton step on macOS with Julia 1.13, none with 1.14 and on
  Linux. With 8 splines the eigenvalues are `0.034` and `0.91`, and the iteration converges.
- **kind:** defect
- **found:** PR 3

### K16 · The weight-dependent fit of the hole-filling experiment does not converge

- **location:** `src/projection/experiments/hole_filling.jl`
- **problem:** with `β = 1e-3`, GeometricSolvers' `GaussNewton(; globalization = DogLeg())` does
  not reach a minimum of the weight-dependent fit at either hole position: after hundreds of
  iterations the gradient and `|θ|` stay large, so every weight-dependent row of the hole-filling
  tables, apart from the saddle at `x_h = π` that the fit from `θ = 0` reaches, is the value after
  the budget of 40 iterations, not at a minimum; a larger `β` or a continuation in `β` may give a
  minimum. The experiment keeps `β = 1e-3` and the budget of 40 iterations.
- **evidence:** the fit of the experiment's weight-dependent variant run past the budget on macOS
  with `BLAS.set_num_threads(2)`, by Levenberg–Marquardt and by GeometricSolvers' `GaussNewton`
  with `Backtracking` or `DogLeg`, from `θ = 0`, from targets moved by `1e-13` relative and from
  `θ0 = 1e-3 .* randn(Xoshiro(100 + k), n)`: after 100–300 iterations `‖g‖/‖g0‖` is 0.045–5.9
  and `|θ|` is 19–48 at `x_h = π/2` and at `x_h = π`. For example, `DogLeg` from `θ0` with
  `k = 1` at `x_h = π`: `MAXITERS` after 300 iterations, `F/F0 = 0.297382`,
  `‖g‖/‖g0‖ = 1.779`, `|θ| = 43.72`.
- **kind:** found late
- **found:** 2026-11-23

### K18 · A target weight near the underflow threshold passes the weight check of `remap`

- **location:** `src/projection/remap.jl:148`
- **problem:** `remap` of `KickDriftRemap` and `NonSeparableRemap` refuses only target weights
  that are not positive; a positive target weight near the underflow threshold passes, the
  velocity `P/(m w)` of its marker comes near `floatmax`, the objective `½|r|²` of the fit
  overflows to `Inf` at every `θ`, so that `objective_ratio` is `NaN`, and the next remap computes
  `NaN` target weights from these markers and throws `DomainError with NaN`.
- **evidence:** `standard_remap_history(:nonseparable; variant = :positive)` on macOS with Julia
  1.13.4: at the remap at `t = 10` the smallest target weight is `5.2·10⁻³⁰⁷`; the fit ends
  `MAXITERS` after its 5 iterations with a finite `θ`, `|θ| = 7.52`, the residual norm of its
  status is `6.9·10³⁰³`, `F0 = F = Inf`, and the largest speed after the remap is `2.6·10³⁰³`; the
  remap at `t = 15` throws `DomainError with NaN: the target weights must be positive`.
  `standard_remap_history(:projection; variant = :positive)` on macOS with Julia 1.14.0-beta1,
  with the targets moved by `1e-13` relative (`Xoshiro(5)` and `Xoshiro(6)`): at the remap at
  `t = 10` three of the 900 target weights are below `10⁻²⁰⁰`, the smallest `1.3·10⁻²⁷³` and
  `6.4·10⁻²⁷⁵`; the residual norm of the fit at `θ = 0` is `3.4·10²⁷⁰` and `6.8·10²⁷¹`, one
  step lowers it to `8.3·10²⁵⁵` and `2.2·10²⁵⁷`, and the fit returns `SUCCESS`, not
  stationary, after 1 iteration through the relative residual test of GeometricSolvers, with a
  finite `θ` (`|θ| = 8.87` and `10.0`) and `F0 = F = Inf`; the largest speed after the remap is
  `3.1·10²⁵⁵` and `8.4·10²⁵⁶`, and the remap at `t = 15` throws `DomainError with NaN`.
- **kind:** defect
- **found:** 2026-11-26

### K19 · No test checks the numbers of the standard experiments with the positive density

- **location:** `scripts/standard/standard_experiments.jl`
- **problem:** the numbers of the kick–drift and the non-separable projection with the positive
  density that the pages *Numerical experiments* of the projection and *Comparison* quote are
  checked by `scripts/standard/standard_experiments.jl` only; `test/standard.jl` runs the
  represented density, which stops before the fit, so the suite does not check these numbers.
- **evidence:** the script runs about 15 minutes (its header), too long for the suite.
- **kind:** missing test
- **found:** 2026-11-26

### K20 · The kick–drift map does not infer its return type

- **location:** `src/projection/parametrisation.jl:107`
- **problem:** `kick_drift_map`, and so `remap_stages` of a `KickDriftParametrisation`, infers
  `Tuple{Any, Any}`, so the fields `F0` and `F` of `fit_remap_parameters` with a
  `KickDriftParametrisation` infer `Any`; with a `NonSeparableParametrisation` every field is
  concrete. No test measures what this costs.
- **evidence:** `Base.return_types` with `Vector{Float64}` arguments, Julia 1.13.4:
  ```
  KickDriftParametrisation remap_stages: Any[Tuple{Any, Any}]
  KickDriftParametrisation fit_remap_parameters: Any[NamedTuple{(:θ, :F0, :F, :iterations, :status), <:Tuple{Vector{Float64}, Any, Any, Int64, GeometricSolvers.SolverStatus{Float64}}}]
  NonSeparableParametrisation remap_stages: Any[Tuple{Vector{Float64}, Vector{Float64}}]
  NonSeparableParametrisation fit_remap_parameters: Any[@NamedTuple{θ::Vector{Float64}, F0::Float64, F::Float64, iterations::Int64, status::GeometricSolvers.SolverStatus{Float64}}]
  ```
  The cause is `_stage_functions` (`src/projection/parametrisation.jl:84`): it picks the closures
  `gκ` and `gη` by the runtime field `variant::Symbol` (`:40`), so `Base.return_types` gives each
  of them as a `Union` of three closure types.
- **kind:** defect
- **found:** 2026-11-26

### K21 · The remap of the clustered example sends its velocity tails far outside the box

- **location:** `src/projection/remap.jl:161`
- **problem:** the targets of the density-interpolation flow spread the clustered markers of
  `clustered_example` over the whole box, the targets in the tails get weights down to `3e-6`, and
  the gauge step `v = P / (m w*)` (`P ./ (m .* tg.w)`) divides the momentum error of the fit by
  them, so that after the remap about a third of the markers lie far outside `|v| ≤ V`.
- **evidence:** `remap(KickDriftRemap(; L = ex.L, V = ex.V, projection = HatProjection(12, 13),
  nξ = 16, nv = 20, nw = 8, maxit = 20, solver = :gauss_newton, density = (xs, vs) ->
  ex.density.(xs, vs)), ex.markers)` on macOS with Julia 1.13.4, over runs with the targets
  moved by `1e-13` relative: with `ex = clustered_example()` the fit ends `MAXITERS` with
  `F/F0` `0.0999`–`0.1187`, the smallest target weight is `2.9e-6`, and after the remap 212–224
  of the 576 markers lie outside `|v| ≤ 3.5`, with `|v|` up to `153`–`172` and `9.9 %` of the
  weight.
- **kind:** defect
- **found:** 2026-11-23

### K39 · `projection_targets` returns targets far outside the box at a large target exponent

- **location:** `src/projection/targets.jl` (`projection_targets`)
- **problem:** `projection_targets` accepts every finite non-negative `target_exponent`, and at a
  large exponent the flow to `f_h^a` sends targets far outside `[−V, V]` with target weights 0,
  with no error; `remap` then refuses the weights with its `DomainError`.
- **evidence:** on the markers of `wave_case(; N = 144, T = 5)` shifted into `[0, L)`, with
  `HatProjection(16, 17)` and `V = 3`, `target_exponent = 10` gives the largest `|v*|` 677.5 and
  the smallest `w*` 0.0 (Julia 1.13.4, Apple M4).
- **kind:** found late
- **found:** 2026-11-30; the domain of `target_exponent` that the target density `g ∝ f_h^a`
  decides: finite and non-negative, with no upper bound

### K40 · A negative marker weight at a target exponent `a > 0` throws an error that does not name the weights

- **location:** `src/projection/targets.jl` (`projection_targets`)
- **problem:** with a negative marker weight, `f_h` can have a negative node, and `f_h^a` at a
  non-integer `a > 0` throws the `DomainError` of `^`, while at `a = 1` the `ArgumentError` of
  `moser_targets` names the nodes of the target; at `a = 0` the same markers give targets.
- **evidence:** the markers of K39 with the first weight negated: `target_exponent = 0` returns
  targets; `0.25` throws `DomainError with -0.1920211706618326`; `1` throws
  `ArgumentError: the target must have finite non-negative nodes` (Julia 1.13.4, Apple M4).
- **kind:** found late
- **found:** 2026-11-30; the target density `g ∝ f_h^a`, which is not real for a negative node of
  `f_h` at a non-integer `a`

### K44 · The page tests of `test/projection/example.jl` do not check the overview's method and window or the exponent of three other pages

- **location:** `test/projection/example.jl:154`
- **problem:** the page testsets of `test/projection/example.jl` do not check the overview's own
  method and stage window (`HatProjection(16, 17)`, `target_exponent = 0.25`, `-ex.V, ex.V`) in
  `docs/src/projection/index.md` or `target_exponent = 0.25` in
  `docs/src/projection/nonseparable.md`, `docs/src/index.md` and `README.md`.
- **evidence:** dropping `target_exponent = 0.25` from `docs/src/projection/nonseparable.md`,
  `docs/src/index.md` or `docs/src/projection/index.md`, setting the overview's code block to
  `HatProjection(12, 13)`, or setting its `plot_stages` window to `(0, 2π, -6, 6)` all survive
  `test/projection/example.jl`.
- **kind:** missing test
- **found:** 2026-12-02; the scenarios *the overview quotes the numbers of the main example* and
  *the other pages run the wave example* of the requirement *The main example of the projection
  chapter*

### K45 · The manual examples testset of `test/projection/remap.jl` does not separate `target_exponent = 0.25` from `0` for the home-page remap

- **location:** `test/projection/remap.jl:164`
- **problem:** the testset "the examples of the manual" of `test/projection/remap.jl` asserts only
  `MAXITERS` after the budget of 5 iterations for the home page's `NonSeparableRemap`, so dropping
  `target_exponent = 0.25` from that call still passes.
- **evidence:** mutating `projection = hw, maxit = 5, density, target_exponent = 0.25),` to
  `projection = hw, maxit = 5, density),` at `test/projection/remap.jl:164` survives
  `test/projection/remap.jl`.
- **kind:** missing test
- **found:** 2026-12-02; the scenario *the examples of the manual* of the requirement *The records
  of the main example*

### K53 · `projection_target_weights` does not guard offset axes, mismatched target lengths, mixed-sign `fval`, or non-finite inputs

- **location:** `src/projection/targets.jl:219-244`
- **problem:** `projection_target_weights` checks `size(target) == (hp.nX, hp.nV)` without
  checking 1-based axes (`hat_interpolate` indexes `1:hp.nX` and `1:hp.nV`), iterates over
  `eachindex(xt)` without checking `eachindex(xt) == eachindex(vt)` (a shorter `xt` silently drops
  the tail of `vt`), checks only `isfinite(total) && total > 0` on `total = sum(raw_w)` (allowing
  individual negative `fval` entries when `sum(raw_w) > 0`; `remap` refuses non-positive weights
  downstream), and does not guard non-finite `xt`/`vt` or non-positive `L`/`V`.
- **evidence:** `src/projection/targets.jl:222` checks `size(target)` only while
  `hat_interpolate` (`:64`) uses 1-based indices from `_hat_weights` (`:31-33`); `:230-231` and
  `:236` iterate `k in eachindex(xt)` and index `vt[k]`; `:241-243` guards `total = sum(raw_w)`
  rather than `all(>=(0), raw_w)`; `_hat_weights` (`:25-29`) passes `xt[k] / L` and `vt[k] / V`
  directly to `floor(Int, ...)`.
- **kind:** found late
- **found:** 2026-12-04; the decided guards of the requirement *Consistent target weights
  `w* ∝ f / g*_h`*

### K54 · `projection_target_weights` normalises via `(sum(w) / total) .* raw_w`, which overflows or underflows on extreme weight scales

- **location:** `src/projection/targets.jl:235, 244`
- **problem:** `projection_target_weights` computes `(sum(w) / sum(fval)) .* fval` (`target ===
  nothing`) and `(sum(w) / total) .* raw_w` (`target !== nothing`); when `sum(w)` and `total`
  span extreme exponents (such as `1e±200`), the intermediate ratio `sum(w) / total` overflows to
  `Inf` or underflows to `0.0` even when `sum(w) .* (raw_w ./ total)` is finite and positive.
- **evidence:** `src/projection/targets.jl:235` (`(sum(w) / sum(fval)) .* fval`) and `:244`
  (`(sum(w) / total) .* raw_w`).
- **kind:** found late
- **found:** 2026-12-04; the decided normalisation formula `(sum(w) / sum(raw_w)) .* raw_w` of the
  requirement *Consistent target weights `w* ∝ f / g*_h`*

### K58 · `mean_field_step_frames` does not validate interior `s`, `hold`, `every`, `Z0` or `τ`

- **location:** `src/projection/structure.jl:193`
- **problem:** `mean_field_step_frames` guards only `!isempty(s) && first(s) == 0 && last(s) == 1`,
  so interior `s` values outside `[0, 1]` or `NaN` pass into `particle_implicit_midpoint`,
  `every <= 0` gives an empty boundary slice, `hold < 0` throws an internal `GenericMemory` error
  in `fill`, empty `ex.Z0` throws a reduction error, and `ex.τ = Inf` throws a `DomainError` in
  `sincos`.
- **evidence:** on Julia 1.13.4 with `ex = mean_field_example()`:
  `mean_field_step_frames(ex; s = [0.0, NaN, 1.0], hold = 1)` returns non-finite points and label
  `"implicit midpoint, s = NaN"`; `s = [0.0, -0.5, 1.0]` returns label
  `"implicit midpoint, s = -0.5"`; `every = -1` returns 0 boundary points; `hold = -1` throws
  `ArgumentError: invalid GenericMemory size`; empty `Z0` throws
  `ArgumentError: reducing over an empty collection is not allowed`; `τ = Inf` throws
  `DomainError with -Inf: sincos(x) is only defined for finite x.`.
- **kind:** found late
- **found:** 2026-12-04; the guard "refuse `s` that does not run from 0 to 1" of the requirement
  *The frames of the mean-field step*

### K59 · `mean_field_step_frames` slices `s[2:end]` with 1-based indexing

- **location:** `src/projection/structure.jl:202`
- **problem:** `mean_field_step_frames` iterates over `s[2:end]`, which assumes 1-based indexing on
  `s`; for a 0-based `AbstractVector` such as `OffsetVector([0.0, 0.5, 1.0], 0:2)`, index `1`
  (`0.5`) is silently dropped, and for a 2-element 0-based `s` with `hold = 0` `frames` is empty
  so `frames[end].boundary` throws `BoundsError`.
- **evidence:** on Julia 1.13.4 with a 0-based `AbstractVector` wrapping `[0.0, 0.5, 1.0]` and
  `hold = 1`, `mean_field_step_frames` returns 3 frames with labels
  `["before", "implicit midpoint, s = 1.0", "after the step"]` instead of 4; with `[0.0, 1.0]` and
  `hold = 0` it throws `BoundsError: attempt to access 0-element Vector`.
- **kind:** found late
- **found:** 2026-12-04; the `s[2:end]` convention of the requirement *The frames of the mean-field
  step*

### K60 · `animate_mean_field_step` lacks guards for empty inputs, non-finite or extreme coordinates, and `framerate <= 0`

- **location:** `ext/ParticleRemappingMakieExt/projection.jl:236`
- **problem:** `animate_mean_field_step` reduces over `frames` and indexes `boundary` inside
  `poly!` without empty-collection guards, computes `xmax - xmin` without scaling (overflowing to
  `Inf` for `±floatmax` coordinates so `limits!` fails), passes `NaN` limits to Makie, and forwards
  `framerate = 0` to `record` where ffmpeg fails with `EPIPE`.
- **evidence:** on Julia 1.13.4 with CairoMakie 0.15.17: empty `frames` throws
  `ArgumentError: reducing over an empty collection is not allowed`; empty `boundary` throws
  `BoundsError: attempt to access 0-element Vector{Point{2, Float32}} at index [1]`; a `NaN` point
  throws `ErrorException: Invalid x-limits as xlims[1] <= xlims[2] is not met for (NaN, NaN).`;
  `[-floatmax(Float64), floatmax(Float64)]` throws `ErrorException: Invalid x-limits (-Inf, NaN)`;
  `framerate = 0` throws `Base.IOError: write: broken pipe (EPIPE)`.
- **kind:** found late
- **found:** 2026-12-04; the requirement *The record of the mean-field step and the x label*

### K66 · `ensemble_implicit_midpoint` and `particle_implicit_midpoint` infer `Any`, propagating into `mean_field_step_frames`

- **location:** `src/projection/structure.jl:198,203-204`
- **problem:** `ensemble_implicit_midpoint` infers `Tuple{Any, Vector}` and
  `particle_implicit_midpoint` infers `Any`, propagating `Any` SSA values into
  `mean_field_step_frames` (`src/projection/structure.jl:198,203-204`), although
  `mean_field_step_frames` still infers its concrete return type
  `Vector{@NamedTuple{points::Vector{Vector{Float64}}, boundary::Vector{Vector{Float64}}, label::String}}`.
- **evidence:** on Julia 1.13.4 with `ex = mean_field_example()`,
  `H = mean_field_hamiltonian(ex.h, ex.φ)`, `_, M = ensemble_implicit_midpoint(H, ex.Z0, ex.τ)`,
  and `Ψ = mean_field_single_hamiltonian(ex.h, ex.φ, M)`:
  `Base.return_types(ensemble_implicit_midpoint, (typeof(H), typeof(ex.Z0), typeof(ex.τ)))`
  returns `Any[Tuple{Any, Vector}]`,
  `Base.return_types(particle_implicit_midpoint, (typeof(Ψ), typeof(ex.Z0[1]), typeof(ex.τ)))`
  returns `Any[Any]`, and `code_typed(mean_field_step_frames, (typeof(ex),))[1].first.ssavaluetypes`
  contains `Any`, while `Base.return_types(mean_field_step_frames, (typeof(ex),))` returns
  `Any[Vector{@NamedTuple{points::Vector{Vector{Float64}}, boundary::Vector{Vector{Float64}}, label::String}}]`.
- **kind:** defect
- **found:** 2026-12-04

## SlicedRedistribution

### K5 · The long-time sliced remap is canonical only for frozen multipliers

- **location:** `src/sliced/map.jl:164`
- **problem:** `remap(::SlicedQuantileRemap, ·)` computes the squeeze multipliers `μ` from the
  state by a predictor–corrector loop, so the map is canonical for the frozen plan and `μ` only.
- **evidence:** `squeeze_multipliers` takes the lifted state; the manual's section *Parameters
  that depend on the state* states the consequence.
- **kind:** docs
- **found:** 2026-11-20

### K6 · The weight squeeze can move markers far from their anchors

- **location:** `src/sliced/squeeze.jl`
- **problem:** In the long-time experiment of 900 markers the squeeze moves markers by up to 3.46
  from their anchors.
- **evidence:** `test/sliced/experiments_long_time.jl`; the variants table of the sliced
  experiments in the manual.
- **kind:** found late
- **found:** 2026-11-20

### K7 · Each sliced lift solves a dense `N × N` system

- **location:** `src/sliced/lift.jl`
- **problem:** Each lift assembles the dense Hessian and solves with an LU factorisation,
  `O(N³)`; the Hessian is block diagonal plus a rank-one term, so a block solve with the
  Sherman–Morrison formula would cost `O(Σ n_b³)`.
- **evidence:** the section *Cost* of the sliced algorithm in the manual.
- **kind:** found late
- **found:** 2026-11-20

### K27 · `periodic_wrap` returns `Lx` for a position a few ulp below `−Lx`

- **location:** `src/sliced/diagnostics.jl:8`
- **problem:** `periodic_wrap(x, Lx) = mod(x + Lx, 2Lx) − Lx` rounds `mod` of a tiny negative
  value up to `2Lx`, so the result is `Lx`, outside `[−Lx, Lx)`; `run_pic` wraps the march's
  positions with it before each remap, so a march position a few ulp below `0` reaches the remap
  at `L/2`, outside the case's box.
- **evidence:** `periodic_wrap(-6.283185307179587, 2π)` returns `6.283185307179586`, Julia 1.13.4.
- **kind:** defect
- **found:** 2026-11-28

### K46 · `_animate_run` and `animate_long_time_run` throw on zero-span cell-count axes

- **location:** `ext/ParticleRemappingMakieExt/sliced.jl:204-205`
- **problem:** `_animate_run` (backing `animate_long_time_run` and `animate_standard(path, h)`)
  passes `0, tmax` and `0, 1.1 * max(maximum(history.empty), 10 * maximum(history.rstd))` to
  `limits!(ax2, ...)` with no positive upper floor, throwing an `ErrorException` when
  `history.times[end] == 0.0` (a single snapshot at `t = 0`) or when all `empty` and `rstd`
  entries are zero.
- **evidence:** with a single snapshot at `t = 0.0`, `animate_long_time_run` throws
  `ErrorException: Can't set x limits to the same value 0.`; with a history whose `empty` and
  `rstd` entries are all `0`, `animate_long_time_run` and `animate_standard` throw
  `ErrorException: Can't set y limits to the same value 0.` (Julia 1.13.4, CairoMakie 0.15.17).
- **kind:** found late
- **found:** 2026-12-03

### K56 · `lift_frames` does not validate counts, plan length, weights, mass or finite coordinates

- **location:** `src/sliced/frames.jl:115`
- **problem:** `lift_frames` guards only that `before.x` is an `AbstractVector`; negative
  `frames_per_stage` is silently treated as `0`, negative `hold` throws an internal `GenericMemory`
  error in `fill`, a marker length that does not match `plan` throws `BoundsError` inside the lift,
  and zero weights, zero mass or non-finite positions propagate `NaN`/`Inf` into the returned
  frames.
- **evidence:** on Julia 1.13.4 with `ex = checkerboard_experiment()`:
  `lift_frames(ex.plan, ex.before; frames_per_stage = -1, hold = 2)` returns 6 frames without error;
  `hold = -1` throws `ArgumentError: invalid GenericMemory size`; 10 markers against the 400-marker
  `plan` throw `BoundsError: attempt to access 10-element Vector{Float64}`; zero weights, `m = 0.0`
  and `x[1] = Inf` all return non-finite coordinates or velocities.
- **kind:** found late
- **found:** 2026-12-04; the decided edge "`frames_per_stage = 0` in `lift_frames` gives the held
  states only, as the sliced `remap_frames` does; no guard" and the requirement *The frames of the
  sliced lifts alone*

### K57 · `position_plane_frames` throws `BoundsError` on 0-based `AbstractMatrix` markers

- **location:** `src/sliced/frames.jl:167`
- **problem:** `position_plane_frames` checks `mk.x isa AbstractMatrix && size(mk.x, 1) == 2` and
  then slices `mk.x[1, :]` and `mk.x[2, :]` with 1-based row indices, throwing `BoundsError` when
  `mk.x` is a 0-based `AbstractMatrix`.
- **evidence:** on Julia 1.13.4, passing `[RemapStage(Markers(x, v, ones(4)), "zb")]` with a `2 × 4`
  0-based `AbstractMatrix` (`axes = (0:1, 0:3)`) throws `BoundsError: attempt to access 2×4 ...`.
- **kind:** found late
- **found:** 2026-12-04; the requirement *The position plane of 2D-2V frames*

### K61 · `lift_frames` throws `MethodError` when `before` holds `SubArray` fields

- **location:** `src/sliced/frames.jl:125`
- **problem:** `lift_frames` allocates `frames = fill(RemapStage(before, _STAGE_LABELS[1]), hold)`,
  so when `before` is constructed with `SubArray` (`view`) fields,
  `push!(frames, RemapStage(state(q, p), label))` throws `MethodError: Cannot convert` because
  `state(q, p)` returns `Vector`-backed `Markers`.
- **evidence:** on Julia 1.13.4 with `ex = checkerboard_experiment()` and
  `mk_view = Markers(view(ex.before.x, :), view(ex.before.v, :), view(ex.before.w, :), ex.before.m)`,
  `lift_frames(ex.plan, mk_view; frames_per_stage = 2, hold = 1)` throws
  `MethodError: Cannot convert an object of type RemapStage{Markers{Float64, Vector{Float64},
  Vector{Float64}}} to an object of type RemapStage{Markers{Float64, SubArray{...}, SubArray{...}}}`.
- **kind:** found late
- **found:** 2026-12-04; the requirement *The frames of the sliced lifts alone*

### K62 · `position_plane_frames` returns an `OffsetVector` on a 0-based `AbstractVector` of stages

- **location:** `src/sliced/frames.jl:164`
- **problem:** `position_plane_frames` builds its result with a typed comprehension over `frames`,
  which preserves non-1-based axes and returns an `OffsetArrays.OffsetVector` (rather than a
  `Vector`) when `frames` is a 0-based `AbstractVector` of `RemapStage`.
- **evidence:** on Julia 1.13.4, passing a 1-element 0-based `AbstractVector` wrapping
  `[RemapStage(Markers(ones(2, 4), ones(2, 4), ones(4), 1.0), "a")]` returns an
  `OffsetArrays.OffsetVector{RemapStage{Markers{Float64, Vector{Float64}, Vector{Float64}}}, ...}`
  with `axes = (0:0,)` (`isa Vector` is `false`).
- **kind:** found late
- **found:** 2026-12-04; the requirement *The position plane of 2D-2V frames*

### K63 · `lift_frames` overflows or underflows `m * w` at extreme scales

- **location:** `src/sliced/frames.jl:122`
- **problem:** `lift_frames` computes `momentum(before)` (`m .* w .* v`) and `p ./ (m .* w)`
  without scaling, so extreme mass and weight products overflow `m * w` to `Inf` (throwing
  `ArgumentError: matrix contains Infs or NaNs` inside the lift's LU solve) and underflow `m * w`
  to `0` (producing `Inf` velocities).
- **evidence:** on Julia 1.13.4 with `ex = checkerboard_experiment()`:
  `Markers(copy(ex.before.x), copy(ex.before.v), fill(1e200, length(ex.before)), 1e200)` throws
  `ArgumentError: matrix contains Infs or NaNs`; `fill(1e-200, ...)` with `m = 1e-200`, or
  `fill(nextfloat(0.0), ...)` with `m = 1.0`, produces `Inf` velocities in `fr[end].markers.v`.
- **kind:** found late
- **found:** 2026-12-04; the requirement *The frames of the sliced lifts alone*

### K64 · `test/sliced/frames.jl` does not separate the `AbstractMatrix` guard from `size(mk.x, 1) == 2` in `position_plane_frames`

- **location:** `test/sliced/frames.jl:235-242`
- **problem:** `test/sliced/frames.jl` tests 1D-1V refusal in `position_plane_frames` only on the
  100-marker `before` (whose `size(before.x, 1)` is `100`, not `2`), so dropping
  `mk.x isa AbstractMatrix &&` at `src/sliced/frames.jl:160` passes all tests.
- **evidence:** mutating `mk.x isa AbstractMatrix && size(mk.x, 1) == 2` to `size(mk.x, 1) == 2`
  at `src/sliced/frames.jl:160` survives `test/sliced/frames.jl`.
- **kind:** missing test
- **found:** 2026-12-04; the scenario *the plane of a 2D-2V remap* of the requirement *The position
  plane of 2D-2V frames*

### K65 · `test/sliced/frames.jl` does not test an empty typed vector of 1D-1V stages in `position_plane_frames`

- **location:** `test/sliced/frames.jl:185-233`
- **problem:** `test/sliced/frames.jl` tests empty typed vectors of `2 × N` stages and
  `RemapStage[]` in `position_plane_frames`, but no empty typed vector of 1D-1V stages
  (`[RemapStage(before, "1d")][1:0]`), so widening the `A <: AbstractMatrix` bound in
  `_plane_stage_type` at `src/sliced/frames.jl:144` passes all tests.
- **evidence:** mutating `T, A <: AbstractMatrix, W` to `T, A, W` at `src/sliced/frames.jl:144`
  survives `test/sliced/frames.jl`.
- **kind:** missing test
- **found:** 2026-12-04; the scenario *the plane of a 2D-2V remap* of the requirement *The position
  plane of 2D-2V frames*

## Common

### K22 · `_marker_styles` throws `InexactError` for large equal or extreme weights

- **location:** `src/common/svg.jl:129`
- **problem:** `_marker_styles` guards equal weight extrema with `hi == lo && (hi = lo + 1)`, which
  leaves `hi == lo` when `abs(lo) >= 2^53`, and computes `(wa - lo) / (hi - lo)` without scaling,
  which overflows to `Inf / Inf = NaN` for extreme weights such as `±floatmax(Float64)`; both
  cases pass `NaN` into `_viridis` and throw `InexactError: Int64(NaN)` in `svg_stage_panels` and
  `svg_player_json`.
- **evidence:** on macOS with Julia 1.13.4:
  ```julia
  using ParticleRemapping
  s1 = [RemapStage(Markers([0.1, 0.5], [0.0, 0.0], [1e17, 1e17]; m = 1.0), "a")]
  ParticleRemapping._marker_styles(s1, nothing, 7.0)  # InexactError: Int64(NaN)
  s2 = [RemapStage(Markers([0.1, 0.5], [0.0, 0.0], [-floatmax(Float64), floatmax(Float64)]; m = 1.0), "a")]
  ParticleRemapping._marker_styles(s2, nothing, 7.0)  # InexactError: Int64(NaN)
  ```
- **kind:** defect
- **found:** 2026-11-28

### K23 · `_marker_styles` does not infer a concrete element type

- **location:** `src/common/svg.jl:124`
- **problem:** `_marker_styles` reassigns the captured locals `wref` and `hi` before closing over
  them in `map`, so inference boxes both and returns `Vector{T} where T<:Tuple{Vector, Any}`,
  propagating `Any` for the marker radii into `svg_stage_panels` and `svg_player_json`.
- **evidence:** `code_typed` on macOS with Julia 1.13.4:
  ```julia
  using ParticleRemapping, InteractiveUtils
  s = [RemapStage(Markers([0.1, 0.5], [0.0, 0.0], [0.1, 0.2]; m = 1.0), "a")]
  code_typed(ParticleRemapping._marker_styles, (typeof(s), Nothing, Float64))[1].second
  # Vector{T} where T<:Tuple{Vector, Any}
  ```
- **kind:** found late
- **found:** 2026-11-28

### K24 · `algorithm_svg` widens the stage bundle across its five helpers

- **location:** `src/algorithm_figures.jl:188`
- **problem:** `algorithm_svg` dispatches on the runtime `Symbol` `key` to bind `s` across the
  five `_steps` helpers, widening `s` to `NamedTuple{(:stages, :overlays, :targets, :colors,
  :window, :columns, :animated)}` with `Any` fields before calling `svg_stage_panels` and
  `svg_player_json`, while returning concrete `@NamedTuple{key::Symbol, panels::SVGFigure,
  player::String}`.
- **evidence:** `code_typed(algorithm_svg, (Symbol,))` on macOS with Julia 1.13.4: the merged
  `NamedTuple` SSA widens to `NamedTuple{(:stages, :overlays, :targets, :colors, :window,
  :columns, :animated)}` (keyword tuples `NamedTuple{(:window, :columns, :overlays, :targets,
  :colors), <:NTuple{5, Any}}` and `NamedTuple{(:window, :id, :overlays, :targets, :colors),
  <:Tuple{Any, String, Any, Any, Any}}`), while the inferred return type is
  `@NamedTuple{key::Symbol, panels::SVGFigure, player::String}`.
- **kind:** found late
- **found:** 2026-11-28

### K76 · `PeriodicGrid` underflows `Δx` to `0.0` for subnormal `L`, causing `cellof` to throw `InexactError`

- **location:** `src/common/grids.jl:22`
- **problem:** `PeriodicGrid(L, Ng)` computes `Δx = float(L) / Ng`, which underflows to `0.0` when
  `L < Ng * nextfloat(0.0)`, so `cellof(g, x)` divides `mod(x, g.L)` by `0.0` and throws
  `InexactError(:Int64, NaN)` (for instance when called from `MomentMergeSplit`).
- **evidence:** on Julia 1.13.4: `g = PeriodicGrid(nextfloat(0.0), 4)` gives `g.Δx == 0.0`,
  `cellof(g, 0.0)` throws `InexactError(:Int64, (Int64, NaN))`, and
  `remap(MomentMergeSplit(; L = nextfloat(0.0), V = 1.0, nx = 4, nv = 2), Markers([0.0, 0.0, 0.0], [0.0, 0.1, 0.2], [1.0, 1.0, 1.0]))`
  throws the same `InexactError`.
- **kind:** found late
- **found:** 2026-12-05

## Standard test set

### K25 · The mass `g(V)` of S1 is far off on a large box, and the floor then refuses the box

- **location:** `src/standard/cases.jl:303`
- **problem:** `stress_case(:S1; V)` computes `g(V)`, the mass of `e^{−v²/2}/√(2π)` on
  `[−V, V]`, by the midpoint rule on 10 000 cells; on a large box the cells are wider than the
  Gaussian, so `g(V)` is far from 1, the weights `2π g(V)/N` are wrong, and above about
  `V = 4.2e4` the floor `g(V) >= 1e-3` refuses a box whose true mass is 1; `erf(V/√2)`, or the
  quadrature cut at about `|v| = 40`, gives the mass on every box. The sweep's boxes 2.5–4 are
  not affected.
- **evidence:** on macOS with Julia 1.13.4, `stress_case(:S1; N = 3, V)`:
  ```
  V = 10000.0  => case, sum w = 6.192809469133692   (2π = 6.283185307179586)
  V = 41000.0  => case, sum w = 0.009197899539120619
  V = 42000.0  => ArgumentError: stress_case :S1 needs g(V) >= 0.001, the mass of
                  e^(-v^2/2)/sqrt(2π) on [-V, V], got g(V) = 0.0009902435383219736 at V = 42000.0
  V = 100000.0 => ArgumentError: stress_case :S1 needs g(V) >= 0.001, the mass of
                  e^(-v^2/2)/sqrt(2π) on [-V, V], got g(V) = 3.077839450682568e-21 at V = 100000.0
  ```
- **kind:** defect
- **found:** 2026-11-28; the form is the spec's ("`g(V)` … by the midpoint rule on 10 000
  cells"; "a box with `g(V) < 1e-3` is refused before the draw")

### K26 · `wave_case` accepts a `T` whose push never ends in practice

- **location:** `src/standard/cases.jl:130`
- **problem:** `wave_case` refuses a `T` whose step count `T / 0.05` exceeds an `Int`, but it
  accepts every `T` on the step grid below that bound, for example `T = 4.6e17`, about `9e18`
  steps, and then pushes the markers step by step; no upper bound on `T` is decided.
- **evidence:** — (the run at `T = 4.6e17` was not run to its end)
- **kind:** not verified
- **found:** 2026-11-28

### K28 · The growth rate of `run_pic` is `NaN` when the window holds a non-finite or a zero field energy

- **location:** `ext/ParticleRemappingVlasovMethodsExt/run.jl:20`
- **problem:** `_growth_rate` fits `log W` over every time of the window, so a `NonFiniteField`
  failure exactly at the window's end, or a remap that zeroes every weight inside the window,
  gives `rate = NaN` in place of a number or `nothing`; no clause decides either case.
- **evidence:** on `two_stream_case()`, a remap that multiplies every weight by `1e200` with
  `R = 250, steps = 250` gives `(:failure, "NonFiniteField", 250, NaN)` for
  `(status, error_class, failed_at, rate)`, and one that multiplies every weight by `0` with
  `R = 40` gives `(:success, NaN)` for `(status, rate)`, with `W[42] = 0.0`.
- **kind:** found late
- **found:** 2026-11-28; the fit "half the least-squares slope of `log W` over the times
  `t ∈ [window[1], window[2]]`" of the requirement *The run without remaps, against the reference
  rate*, and "`rate` the fit when the history reaches the window, else `nothing`" of the
  requirement *A failure in a run* of the family P

### K29 · A remap that returns no markers makes `run_pic` throw a reduction error

- **location:** `ext/ParticleRemappingVlasovMethodsExt/run.jl:84`
- **problem:** `maximum(abs, v)` after a remap that returns zero markers throws
  `ArgumentError: reducing over an empty collection`, outside the `try` of the remap, so the run
  neither records a failure nor raises the remap's own error; every construction of
  `PIC_METHODS` keeps `N`.
- **evidence:** on `two_stream_case()` with `R = 40`, a remap that returns
  `Markers(Float64[], Float64[], Float64[])` throws `ArgumentError: reducing over an empty
  collection is not allowed`.
- **kind:** found late
- **found:** 2026-11-28; "`max_v` the largest `|v|` after every push and every remap" of the
  requirement *The run with a remap every R steps* of the family P

### K30 · `bump_on_tail_case` throws `InexactError` for an `N` above `typemax(Int)`

- **location:** `ext/ParticleRemappingVlasovMethodsExt/bump_on_tail.jl:14`
- **problem:** `Int(N)` throws a raw `InexactError` for an `N` that no `Int` holds; such an `N`
  cannot be drawn in memory.
- **evidence:** `bump_on_tail_case(; N = big(2)^70)` throws `InexactError`.
- **kind:** found late
- **found:** 2026-11-28; the guard "`N < 1` or a negative seed SHALL throw `ArgumentError(…)`" of
  the requirement *P2, the bump-on-tail run of VlasovMethods* of the family P

### K31 · The density of P1 is `NaN` for `|v|` above about `1.34e154`

- **location:** `src/standard/pic.jl:37`
- **problem:** `v^2` overflows to `Inf` and `exp(-v^2 / 2)` underflows to `0`, so `f₀` is
  `Inf · 0 = NaN` on a box `V` above about `1.34e154`, far outside the boxes of every run.
- **evidence:** `case_density(two_stream_case(; V = 1e160), :positive)(0.0, 1e160)` returns
  `NaN`.
- **kind:** found late
- **found:** 2026-11-28; the form `f₀(x, v) = (1 + α cos(k x)) v² e^{−v²/2}/√(2π)` of the
  requirement *P1, the two-stream instability, on the lattice* of the family P

### K32 · The failure map passes the growth rule of a run of P whose window rate is `NaN`

- **location:** `src/standard/failure_map.jl:188`
- **problem:** `_window_rate` fits `log W` on the window, so a history with `W = 0` in the window
  gives `γ = NaN`, every comparison of the growth rule is `false`, and the row has no `:growth`
  reason, although a remap that zeroes the field destroys the growth; the decided edge "a `NaN`
  comparison is `false`, so it passes the rule it reaches" names the rows of `run_case` only.
- **evidence:** a row of `two_stream_case()` with `W = zeros(401)` and a `W_reference` that
  grows at the rate `0.25` gives no reason of class `:growth`; a field energy of exactly `0`
  does not occur in any run measured.
- **kind:** found late
- **found:** 2026-11-29; the decided edge "`NaN` in a measure of a row that succeeded cannot
  occur" of the failure map

### K33 · The window rate of the failure map repeats the growth rate of `run_pic`

- **location:** `src/standard/failure_map.jl:84`
- **problem:** `_window_rate` is a copy of `_growth_rate` in
  `ext/ParticleRemappingVlasovMethodsExt/run.jl:20`, seven lines, because the failure map fits
  its own window and leaves the extension's sources unchanged.
- **evidence:** `src/standard/failure_map.jl:84-90` against
  `ext/ParticleRemappingVlasovMethodsExt/run.jl:20-26`: the same guard on `t[end]`, the same
  selection of the window and the same slope.
- **kind:** defect
- **found:** 2026-11-29; "I's and J's sources SHALL not change" of the requirement *The sources,
  the registration and the entries*

### K34 · No test sees that `benchmark_rows` passes the warm-up of an entry to `run_case`

- **location:** `scripts/standard/benchmark.jl:185`
- **problem:** a warm-up changes only the time of a row, which no test may assert, and
  `benchmark_rows` has no seam that shows the remaps it runs, so dropping the entry's warm-up
  from the call of `run_case` passes every test.
- **evidence:** the mutant `warmup = warmup || e.warmup, reference)` → `warmup, reference)` at
  the call of `run_case` survives `test/standard/benchmark.jl`.
- **kind:** missing test
- **found:** 2026-11-29; "No test asserts a wall time" of the requirement *The tests, the quality
  files and the second Julia*

### K43 · The positive density of W is `NaN` for `|v|` above about `1.34e154`

- **location:** `src/standard.jl:113`
- **problem:** `vv^2` overflows to `Inf` and `exp(-vv^2 / 1.4)` underflows to `0`, so `f₀` of
  `electric_wave_density(…; variant = :positive)` is `Inf · 0 = NaN` for `|v|` above about
  `1.34e154`, and the characteristic throws a `DomainError` in `sin` near `floatmax`; the
  density of `wave_case` and of `wave_example` inherits both, far outside the boxes of every run.
- **evidence:** on macOS with Julia 1.13.4, `wave_case().positive(1.0, v)` and
  `wave_example().density(1.0, v)` both give `0.0` at `v = 1e150`, `NaN` at `v = 1e155`, `1e160`
  and `1e300`, and throw `DomainError` at `v = 3e307` and `1e308`.
- **kind:** found late
- **found:** 2026-12-02; the docstring of `wave_example` (the critics of its pull request)

### K47 · `_box_stages` and `standard_frames(h)` return `Vector{Any}` on empty input

- **location:** `src/standard.jl:262`
- **problem:** `_box_stages` and `standard_frames(h::NamedTuple)` (`src/standard.jl:314`) build
  their output with untyped array comprehensions `[RemapStage(...) for ...]`, returning
  `Vector{Any}` instead of `Vector{RemapStage}` when given an empty stage or snapshot vector;
  every `remap_frames` and `standard_remap_history` call produces non-empty vectors.
- **evidence:** `typeof(ParticleRemapping._box_stages(RemapStage[], 1.0))` and
  `typeof(standard_frames((; key = :sliced, remapped = (; snapshots = Markers[], times = Float64[], remap_times = Float64[]))))`
  both return `Vector{Any}` (Julia 1.13.4).
- **kind:** found late
- **found:** 2026-12-03; the untyped comprehension form of the requirement *The frames of a
  standard remap history*

### K48 · `standard_frames(h)` does not guard empty or length-mismatched `h.remapped` vectors

- **location:** `src/standard.jl:309`
- **problem:** `standard_frames(h::NamedTuple)` checks only `h.remapped === nothing`, so unequal
  lengths of `h.remapped.snapshots` and `h.remapped.times` truncate silently in `zip`, and an
  empty `h.remapped.snapshots` vector returns an empty `Vector{Any}` that causes `maximum` in
  `animate_standard(path, h)` to throw a reduction error; `standard_remap_history` always produces
  51 matching snapshots and times.
- **evidence:** `length(standard_frames((; key = :sliced, remapped = (; snapshots = h.remapped.snapshots[1:3], times = h.remapped.times[1:1], remap_times = Float64[]))))`
  returns `1`, and `animate_standard(path, h_empty)` with `snapshots = Markers[]` throws a
  reduction error in `maximum` (Julia 1.13.4).
- **kind:** found late
- **found:** 2026-12-03; the guard of the requirement *The frames of a standard remap history*

### K49 · `standard_frames` with `run` throws on 0-based `AbstractVector` snapshots or times

- **location:** `src/standard.jl:304`
- **problem:** `standard_frames(case, method, result; run)` builds `snaps` by comprehending over
  `zip(run.snapshots, run.times)` and concatenates with `vcat(snaps, remap_fr)`, which throws
  `ArgumentError: offset arrays are not supported` when `run.snapshots` and `run.times` are
  0-based `AbstractVector`s; `electric_wave_simulation` returns 1-based `Vector`s.
- **evidence:** passing a 0-based `AbstractVector` wrapper of `run900.snapshots[1:2]` and
  `run900.times[1:2]` to `standard_frames(long, m_sl, r_sl; run = run_zb)` throws
  `ArgumentError: offset arrays are not supported` in `vcat` (Julia 1.13.4).
- **kind:** found late
- **found:** 2026-12-03; the `run` snapshot form of the requirement *The frames of a standard
  case remap*

### K50 · `animate_standard(path, h)` overflows `vlim` near `floatmax` and falls back to `1.0` on `NaN` velocities

- **location:** `ext/ParticleRemappingMakieExt/standard.jl:14`
- **problem:** `animate_standard(path, h)` sets `vlim = m > 0 ? ceil(2 * m) / 2 : 1.0`, so
  `2 * m` overflows to `Inf` when `m > floatmax(Float64) / 2` (causing Makie `limits!` to throw
  an invalid-limits error), and `m = NaN` evaluates `m > 0` as `false` and silently falls back to
  `vlim = 1.0`.
- **evidence:** with marker velocities `fill(floatmax(Float64) * 0.6, 4)`, `animate_standard`
  throws `ErrorException: Invalid y-limits (-Inf, NaN) for scale identity`; with a `NaN` velocity,
  `m > 0` is `false` and `vlim` becomes `1.0` (Julia 1.13.4, CairoMakie 0.15.17).
- **kind:** found late
- **found:** 2026-12-03; the decided formula `vlim = m > 0 ? ceil(2 * m) / 2 : 1.0` and the
  decided edge leaving non-finite velocities unguarded

### K51 · `test/standard.jl` does not separate `round(t; digits = 2)` from `digits = 1` in `standard_frames`

- **location:** `test/standard.jl:203-270`
- **problem:** every `run` and `standard_remap_history` snapshot time checked by `test/standard.jl`
  is a multiple of `0.5` (`record_every = 10`, `Δt = 0.05`), so mutating `round(t; digits = 2)`
  to `round(t; digits = 1)` in `standard_frames` passes all tests.
- **evidence:** changing `round(t; digits = 2)` to `round(t; digits = 1)` at `src/standard.jl:304`
  survives `test/standard.jl`.
- **kind:** missing test
- **found:** 2026-12-03; the scenarios *the sliced long run and spline N = 16 long run with run
  snapshots* and *the sliced remap history*

### K52 · The Inventory prose of `docs/src/figures.md` omits `X2` from the list of standard pictures

- **location:** `docs/src/figures.md:56`
- **problem:** the opening sentence of `## Inventory` lists `the standard pictures S1, S2, A1, T1,
  G1, G2 and X1 above`, omitting `X2`, although the standard-pictures table at
  `docs/src/figures.md:22` includes `X2` and the coverage paragraph below it describes `X2`.
- **evidence:** `docs/src/figures.md:22` defines `| X2 |`, while `docs/src/figures.md:56` reads
  `the standard pictures S1, S2, A1, T1, G1, G2 and X1 above`.
- **kind:** docs
- **found:** 2026-12-03; the requirement that `docs/src/figures.md` adds lines only with zero
  deleted lines against its parent branch

### K74 · The `V = ...` lookahead in `test/standard/results.jl` rejects an un-backticked sentence-ending period

- **location:** `test/standard/results.jl:897`
- **problem:** the rung `T_b` prose check matches box values with
  `Regex("V\\s*=\\s*" * replace(fmtnum(V), "." => "\\.") * "(?![\\d.])")`, whose negative lookahead
  `(?![\d.])` rejects an un-backticked sentence-ending period after an integer box value such as
  `"V = 4."`; `docs/src/standard.md` wraps box expressions in backticks (`` ``V = 4`` ``).
- **evidence:** `occursin(Regex("V\\s*=\\s*" * replace("4", "." => "\\.") * "(?![\\d.])"), "On V = 4.")`
  evaluates to `false` on Julia 1.13.4, while `occursin(..., "On ``V = 4``.")` evaluates to `true`.
- **kind:** found late
- **found:** 2026-12-04

### K77 · Skewed Bhatia–Davis 1-ULP regression tests in `test/standard/pic.jl` omit moment-conservation assertions

- **location:** `test/standard/pic.jl:387-417`
- **problem:** the skewed Bhatia–Davis regression cases (`mk64_lo`, `mk64_hi`, `mk32_bd`) in
  `test/standard/pic.jl` assert velocity box containment (`-V <= v <= V`) and positive weights
  (`w > 0`), without checking total weight, total momentum, and kinetic-energy conservation.
- **evidence:** `test/standard/pic.jl:387-417` checks `all(vv -> -6.0 <= vv <= 6.0, ...)` and
  `all(>(0), ...)` only; on Julia 1.13.4 the three cases conserve `(dw, dp, dk)` to
  `(0.0, 0.0, 1.48e-16)`, `(0.0, 0.0, 0.0)`, and `(0.0f0, 0.0f0, 0.0f0)`.
- **kind:** missing test
- **found:** 2026-12-05

## Manual

### K55 · The empty-cell count of the clustering example counts markers outside its grid

- **location:** `docs/src/background.md:98`
- **problem:** `empty_cells` subtracts from `16^2` the number of distinct cells over all markers,
  including markers with `|v| >= 4` outside the `[0, 2π) × [-4, 4]` grid, so those markers count
  as extra occupied cells and the panel titles read `0`, `-8` and `-12` empty cells at
  `t = 0, 10, 40`, while every one of the 256 cells of the grid holds a marker at all three times.
- **evidence:** running the `background.md` push on Julia 1.13.4 with `empty_cells` restricted to
  `-4 <= v < 4` gives `0` empty grid cells at `t = 0.0, 10.0, 40.0`, while `empty_cells` gives
  `0`, `-8` and `-12`, with `0`, `30` and `26` markers at `|v| >= 4` (largest `|v|` `4.14`).
- **kind:** docs
- **found:** 2026-12-03

### K73 · `strip_fenced_code` treats a line-start inline triple-backtick code span as an unclosed fence

- **location:** `scripts/check_notes_sync.jl:283`
- **problem:** `strip_fenced_code` opens a fenced code block on any line matching
  `r"^(`{3,}|~{3,})"` after `lstrip`, so a Markdown line starting with an inline triple-backtick
  code span (such as ```` ```foo``` ````) is treated as an unclosed fence and suppresses the rest
  of the file; 0 lines in `docs/src/**/*.md` start with an inline triple-backtick code span.
- **evidence:** `strip_fenced_code("```foo```\n[Bogus:2099](@cite)\n")` returns `""` on Julia 1.13.4,
  dropping `[Bogus:2099](@cite)`.
- **kind:** found late
- **found:** 2026-12-04

### K75 · `extract_docs_citations` does not match `DocumenterCitations` style-override `@cite%...%` syntax

- **location:** `scripts/check_notes_sync.jl:356`
- **problem:** `extract_docs_citations` matches `@cite` variants with
  `r"\[([^\[\]]+)\]\(\s*@[cC]ite(?:t|p|alt|alp|num)?\*?(?:\s+([^)\s][^)]*))?\s*\)"`, which does not
  match `DocumenterCitations` style-override links of the form `[Key](@cite%numeric%)`; 0 lines in
  `docs/src/**/*.md` use `@cite%`.
- **evidence:** `extract_docs_citations("See [Low:1958](@cite%numeric%).")` returns `String[]` on
  Julia 1.13.4.
- **kind:** found late
- **found:** 2026-12-04
