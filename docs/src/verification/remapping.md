# [Verification: gauge rezoning and canonical transport](@id remap-verification)

Every claim and every number of the chapter
[Gauge rezoning and canonical transport](@ref remap-overview) is checked by a test file in
`test/remapping/` or `test/verification/`, and each numerical check runs with a control that must
fail; the control asserts the margin by which it fails. The scripts in `scripts/remapping/` print
the numbers of the tables and check them again. Run a test file with

```
julia --startup-file=no --project=test test/remapping/<file>.jl
```

and a script with

```
julia --startup-file=no --project=scripts scripts/remapping/<file>.jl
```

## What is checked where

- **`test/remapping/canonicity.jl`**, script `symplectic_condition.jl`: the
  [factorisation lemma](@ref factorisation-lemma) (sufficiency), the [gauge step](@ref gauge-step)
  with a state-dependent stretch, the [streaming pull-back](@ref two-readings), and the
  canonicity of ``X = \varphi(x)``, ``V = c(x) v + b(x)``, ``W = w / (\varphi' c)`` for a frozen
  ``w``
  ([`symplectic_condition_checks`](@ref ParticleRemapping.Remapping.symplectic_condition_checks)).
  Pull-back residuals are below ``3 \times 10^{-9}`` (central differences); the controls
  ``X = x + v`` and a non-affine ``V`` fail with residuals ``3.4`` and ``1.2``, which the tests
  compare with their closed forms ``m \max|v|`` and ``m w |q(v) - 1|``. 7 of 7 as expected.
- **`test/remapping/gauge.jl`**: the exact properties of the rezoning for random stretches, the
  Jacobian, the stationarity and the diagonal Hessian against automatic differentiation, the
  Schur-complement step against the full KKT step and its block-tridiagonal structure, and the
  rezoning for every combination of solver and constraint set. The minimum-norm Schur step: on a
  repeated constraint row it splits the multiplier evenly; the singular values of the
  equilibrated Schur matrix at ``0.8`` and ``1.25`` times ``10^{-10}`` of the largest are dropped
  and kept, also where the curvatures differ by ``10^{12}``; a constraint in other units, a row of
  `G` and `c` times ``3.7 \cdot 10^{k}`` for ``k = -8, -4, \dots, 8``, gives the same step; with a
  negative curvature, and where a diagonal entry of the Schur matrix cancels, it gives the full KKT
  step, and a remap with negative weights reaches ``\tau = 1``; at rank 0 it gives the
  unconstrained step, at ``1 \times 1`` the closed form, also where its terms ``G_a^2 / H_a``
  reach ``10^{308}``, and with a non-finite right side a non-finite step; a Schur matrix that is
  not finite, from a non-finite `G`, an overflow or a zero curvature, is refused. A constraint of
  scale zero is refused, by `remap` and by `gauge_newton`, for an empty node of the charge
  constraint and of the energy constraint alone, and the smallest subnormal scale passes. A
  constraint of negative scale, at a node reached only by negative weights, and of NaN scale, from
  a NaN velocity, is refused by `remap` with and without `V_box` and by `gauge_newton`, and an
  infinite scale by `gauge_newton`; a negative weight whose node moments stay positive still
  remaps to ``\tau = 1`` on both paths. A remap
  with every marker on a node, a constraint matrix of rank 4 of 8, returns the identity.
- **`test/remapping/gauge_examples.jl`**, script `worked_examples.jl`: every number of the
  [charge-constraint example](@ref remap-charge-example) and of the
  [eight-marker example](@ref remap-eight-example): the solution by the Lambert function and the
  fold, the Newton iterations and the homotopy, with the Schur-complement step checked against the
  full KKT step to ``\max(1, \max\lvert\alpha\rvert)\,\kappa(S)\,8\varepsilon``. Controls: the
  targets violate the constraints, Newton without homotopy is rejected.
- **`test/remapping/transport.jl`**: the identity in the proof of the
  [matching proposition](@ref remap-transport), to a relative error of ``1.8 \times 10^{-14}``
  (the frozen-weight control fails by ``5 \times 10^{-2}``); the cotangent lift of
  ``a = J^{-1/2}`` keeps the current profile, to ``6.4 \times 10^{-15}`` (the control
  ``a = 1 + 0.5 \cos x`` fails by ``5.7``); the matching on a grid; the identity of the matching
  along rays in two velocity dimensions ([higher dimensions](@ref remapping-higher-dimensions)), to
  below ``10^{-12}``, with the determinant of ``V \mapsto m W V`` from automatic differentiation
  and against its closed form ``m^d W^{d-1} \partial_r (W r)`` (the frozen-weight control
  ``m^d W^d`` fails by more than ``10^{-3}``); and the `DensityTarget` testset verifying
  [`DensityTarget`](@ref ParticleRemapping.Remapping.DensityTarget) against
  [`SeparableMaxwellianTarget`](@ref ParticleRemapping.Remapping.SeparableMaxwellianTarget)
  (cell totals and cumulative currents to ``10^{-4}``, inverses to ``10^{-3}``) together with an
  asymmetric density whose positive and negative branch totals differ by a factor of two.
- **`test/remapping/transport_examples.jl`**, script `worked_examples.jl`: every number of the
  [closed-form lift](@ref remap-lift-example) and of the
  [five-marker matching](@ref remap-five-example). Controls: the lift of ``a = 1 + 0.5\cos x`` is
  incompatible, the marker density at ``t = 0`` is uneven, and the old velocities miss the
  current quantiles.
- **`test/remapping/experiments.jl`**, scripts `gauge_rezoning.jl` and
  `current_quantile_matching.jl`: the [numerical example of the gauge rezoning](@ref remap-gauge-example)
  and the [numerical example of the canonical transport](@ref remap-transport-example), with their
  tables, plus solver parity (`solver = :schur` reaches the same ``\tau = 0.594`` and agrees with
  `solver = :kkt` in ``\mu`` to ``10^{-10}``). Controls: the unconstrained targets violate the
  charge constraint, ``\mathcal{K} = \{0, 2\}`` changes the third moment, the admissible lift
  without matching misrepresents ``f``, and the inadmissible lift has a large compatibility
  residual.
- **`test/remapping/frames.jl`**: the states and the animation frames of both constructions
  ([`remap_states`](@ref ParticleRemapping.remap_states),
  [`remap_frames`](@ref ParticleRemapping.remap_frames)). The first state is the input and the
  last is the result; every state of the gauge rezoning keeps ``(x, p)``, and its inner states,
  accepted points of the homotopy, meet the charge and energy constraints to ``10^{-13}``; the
  canonical map of the transport keeps the weights, and its matching keeps ``(X, P)``. Controls:
  the inner states differ from the input, the interpolated frames between two accepted points
  miss the constraints by more than ``10^{-6}``, and at the old weights the moved markers
  misrepresent ``f`` by more than three times the error after the matching.
- **`test/verification/remapping_docs.jl`**: chapter-wide documentation invariants for the seven
  tutorial pages of `docs/src/remapping/` and this verification page—all 23 `@id` anchors, both
  `<AlgorithmPlayer>` embeds, all 16 `<video>` tags, recursive `Markdown.Table` parsing (zero bare
  pipes inside inline math), `@ref` and `@cite` resolution, verified citations, exercises,
  constructor default parity, formula checks, numerical verification of the ``\ell^1`` merit
  directional derivative, the ``1/e`` fold threshold, and the 3D spherical Jacobian, and zero bare
  `K`-codes, local paths, raw test paths, or ranking words in tutorial pages.
- **`scripts/remapping/cost_3d3v.jl`**: the counts of one Newton step of the gauge rezoning,
  checked in 1D against the matrices of the package (non-zeros of ``\mathsf{G}``, size and
  stencil of the Schur complement, with the periodic coupling as a control), and evaluated in
  ``d`` dimensions for the [cost in 3d3v](@ref remapping-higher-dimensions). 7 of 7 as expected.
- **`scripts/remapping/make_figures.jl`**: writes the figures and animations listed in the last
  subsection; it checks no number.

## Solver comparison and benchmark timings

[`GaugeRezoning`](@ref ParticleRemapping.Remapping.GaugeRezoning) defaults to `solver = :schur`
(used across the standard benchmark via `case_method(:gauge, ...)`), while
[`gauge_rezoning_setup`](@ref ParticleRemapping.Remapping.gauge_rezoning_setup) sets
`solver = :kkt`. Both solvers agree to backward-stable round-off:

- On the eight-marker continuation (`test/remapping/gauge_examples.jl`), `compare_solvers = true`
  verifies at every step that the maximum discrepancy between `:schur` and `:kkt` stays below
  ``\max(1, \max\lvert\alpha\rvert)\,\kappa(S)\,8\varepsilon``.
- On the 6400-marker clustered example (`test/remapping/experiments.jl`), `solver = :schur`
  reaches the exact same fold ``\tau = 0.594`` as `solver = :kkt` with
  ``\lVert \mu_{\mathrm{schur}} - \mu_{\mathrm{kkt}} \rVert_\infty < 10^{-10}``.

Wall-clock timings of one remap from the committed standard cost table
`docs/src/assets/standard/cost/W.csv` (run of 2026-12-04, Julia 1.13.4, ParticleRemapping 0.1.0,
VlasovMethods 0.5.1, family ``W`` at ``T = 5``, ``V = 3``, seed ``0``, positive density):

| construction | ``N = 16`` | ``N = 144`` | ``N = 576`` | ``N = 900`` |
|:--|:--|:--|:--|:--|
| gauge rezoning (`:schur`) | `throws` (empty node) | ``0.017\,\text{s}`` | ``0.059\,\text{s}`` | ``0.032\,\text{s}`` |
| canonical transport (`DensityTarget`) | ``1.2 \times 10^{-5}\,\text{s}`` | ``2.8 \times 10^{-5}\,\text{s}`` | ``5.4 \times 10^{-5}\,\text{s}`` | ``8.1 \times 10^{-5}\,\text{s}`` |

## Known issues

Active Remapping issues are tracked on
[GitHub Issues](https://github.com/michakraus/ParticleRemapping.jl/issues) (see
[Known issues](@ref verification-known-issues)):

- **[#66](https://github.com/michakraus/ParticleRemapping.jl/issues/66)** (legacy `K9`,
  `src/remapping/gauge.jl` `function gauge_newton_step(`, `found late`):
  `gauge_newton_step` with `solver = :schur` converts the sparse periodic block-tridiagonal Schur
  complement to a dense `Matrix` and solves by Jacobi-equilibrated SVD
  `pinv(S ./ d ./ d'; rtol = 1e-10)` at ``O((\lvert\mathcal{K}\rvert N_g)^3)`` cost rather than
  exploiting the periodic block-tridiagonal structure at ``O(\lvert\mathcal{K}\rvert^3 N_g)``.
- **[#67](https://github.com/michakraus/ParticleRemapping.jl/issues/67)** (legacy `K41`,
  `src/remapping/gauge.jl` `function gauge_newton_step(`, `found late`): the fixed
  relative tolerance `rtol = 1e-10` in the equilibrated Schur `pinv` lies below `Float32` round-off
  (``\varepsilon \approx 1.2 \times 10^{-7}``), so singular values at round-off are retained in
  `Float32`; in `BigFloat`, `gauge_newton_step` throws `MethodError` because `LinearAlgebra` has no
  `svd!` method for `BigFloat`.

See [Known issues](@ref verification-known-issues) for the label conventions and
[GitHub Issues](https://github.com/michakraus/ParticleRemapping.jl/issues) for complete reproducers.

## Counts against the source note

The worked examples of the source note give 21 checks with their controls, the three
verifications of the symplecticity condition, the gauge rezoning and the matching 7, 10 and 9; the
tests port all 47, with the numbers of the tables at the digits they are quoted with.

The necessity in the [factorisation lemma](@ref factorisation-lemma), the second-order proposition
of the [gauge rezoning](@ref remap-gauge), the [limit of equidistribution](@ref remap-limit) and
the proposition on admissible generators in general rest on the proofs given in the chapter; the
tests check special cases only.

## Figures and animations of the remapping

`scripts/remapping/make_figures.jl` writes the figures (PDF) and the animations (MP4) into
`results/remapping/`:

```
julia --startup-file=no --project=scripts scripts/remapping/make_figures.jl
```

| file                                   | content                                                                 | function                                     |
|:---------------------------------------|:------------------------------------------------------------------------|:---------------------------------------------|
| `remapping-gauge-remap.pdf`            | S1 of the [gauge rezoning](@ref remap-overview)                          | [`plot_remap`](@ref ParticleRemapping.plot_remap) |
| `remapping-gauge-stages.pdf`           | S2 of the gauge rezoning: before, two homotopy steps, after              | [`plot_stages`](@ref ParticleRemapping.plot_stages) of [`remap_states`](@ref ParticleRemapping.remap_states) |
| `remapping-gauge-stages.mp4`           | A1 of the gauge rezoning, along the homotopy                             | [`animate_stages`](@ref ParticleRemapping.animate_stages) of [`remap_frames`](@ref ParticleRemapping.remap_frames) |
| `remapping-transport-remap.pdf`        | S1 of the [canonical transport](@ref remap-overview)                     | [`plot_remap`](@ref ParticleRemapping.plot_remap) |
| `remapping-transport-stages.pdf`       | S2 of the canonical transport: before, ``\psi`` at the old weights, after the matching | [`plot_stages`](@ref ParticleRemapping.plot_stages) of [`remap_states`](@ref ParticleRemapping.remap_states) |
| `remapping-transport-stages.mp4`       | A1 of the canonical transport                                            | [`animate_stages`](@ref ParticleRemapping.animate_stages) of [`remap_frames`](@ref ParticleRemapping.remap_frames) |
| `remapping-ex1.pdf`                    | [charge-constraint example](@ref remap-charge-example)                  | [`plot_charge_example`](@ref ParticleRemapping.Remapping.plot_charge_example) |
| `remapping-ex1-fold.mp4`               | the same, target scale ``\beta`` from ``0`` to the fold                 | [`animate_charge_fold`](@ref ParticleRemapping.Remapping.animate_charge_fold) |
| `remapping-ex2.pdf`                    | [eight-marker example](@ref remap-eight-example)                        | [`plot_eight_marker_example`](@ref ParticleRemapping.Remapping.plot_eight_marker_example) |
| `remapping-ex2-homotopy.mp4`           | the same, homotopy from ``\tau = 0`` to ``1``                           | [`animate_eight_marker_homotopy`](@ref ParticleRemapping.Remapping.animate_eight_marker_homotopy) |
| `remapping-kkt.pdf`                    | the KKT matrix and its Schur complement                                 | [`plot_kkt_structure`](@ref ParticleRemapping.Remapping.plot_kkt_structure) |
| `remapping-gauge.pdf`                  | [numerical example of the gauge rezoning](@ref remap-gauge-example)    | [`plot_gauge_experiment`](@ref ParticleRemapping.Remapping.plot_gauge_experiment) |
| `remapping-gauge-homotopy.mp4`         | the same, cells 1 and 2, homotopy up to the fold                        | [`animate_stages`](@ref ParticleRemapping.animate_stages) of [`remap_frames`](@ref ParticleRemapping.remap_frames) |
| `remapping-ex3.pdf`                    | [closed-form lift](@ref remap-lift-example) and the numerical example   | [`plot_lift_example`](@ref ParticleRemapping.Remapping.plot_lift_example) |
| `remapping-ex3-lift.mp4`               | the lift on ``2 \times 10^5`` markers, ``t`` from ``0`` to ``1.5``       | [`animate_lift_matching`](@ref ParticleRemapping.Remapping.animate_lift_matching) |
| `remapping-ex4.pdf`                    | [five-marker matching](@ref remap-five-example)                         | [`plot_matching_example`](@ref ParticleRemapping.Remapping.plot_matching_example) |
| `remapping-ex4-matching.mp4`           | the same, one marker at a time                                          | [`animate_matching_example`](@ref ParticleRemapping.Remapping.animate_matching_example) |
| `remapping-gauge-orbits.pdf`           | [the gauge direction](@ref kernel-gauge)                                | [`plot_gauge_orbits`](@ref ParticleRemapping.Remapping.plot_gauge_orbits) |
| `remapping-sheet.pdf`                  | [the velocity–momentum fold](@ref velocity-momentum-fold)               | [`plot_velocity_momentum_sheet`](@ref ParticleRemapping.Remapping.plot_velocity_momentum_sheet) |

The figures and animations are build products. The script regenerates them, and the pages of the
manual build them again.
