# [Verification: Hamiltonian particle projection](@id projection-verification)

Every statement of the [Hamiltonian particle projection](@ref projection-index) chapter has an
automated test under `test/projection/` or `test/verification/`, and every structural test runs its
must-fail control. This page consolidates the test inventory, reproducibility scripts, numerical
quoting and perturbation rules, source-note reconciliation, and the Projection known-issues audit
ledger (keeping pedagogical pages free of internal tracking IDs and CI rounding bookkeeping).

Run a test file with

```
julia --startup-file=no --project=test test/projection/<file>.jl
```

and a reproducibility script with

```
julia --startup-file=no --project=scripts scripts/projection/<file>.jl
```

All files under `test/projection/` (including the reduced-size functional tests under
`test/projection/experiments/`) and `test/verification/projection_docs.jl` run in the `core` group
of `test/runtests.jl`. Full-resolution verification of every published table number lives in
`scripts/projection/hole_filling.jl` and `scripts/projection/dlra_weights.jl`.

## Test files of the group `core`

- **`test/projection/structure.jl`**: verifies the statements of
  [Symplectic redistribution](@ref obstructions) computed in this module: effective velocity
  divergence against the [compressibility bracket](@ref weight-dependent-hamiltonians) in
  ``d = 1, 2, 3``; implicit-weight fold determinant in ``d = 1, 2, 3`` and Maxwellian
  [fold](@ref velocity-momentum-fold) roots and sign change at ``|v| = v_{\mathrm{th}}``;
  ``\nabla_{z_a} H = \nabla \Psi_\mu(z_a)`` and
  [one map for all markers](@ref one-map-for-all-markers) for symplectic Euler and implicit
  midpoint on 274 markers preserving hole area ([holes persist](@ref holes-persist)); and
  [`mean_field_step_frames`](@ref ParticleRemapping.Projection.mean_field_step_frames) frame
  counts, labels, midpoint displacements, and `ArgumentError` guard on `s`. Must-fail controls:
  reversed bracket sign, frozen-weight divergence, ``f^d`` instead of ``f^{d-1}`` for
  ``d \geq 2``, and two coincident markers of distinct weights separating under a weight-dependent
  Hamiltonian.
- **`test/projection/stages.jl`**: verifies the [kick–drift map](@ref projection-hamiltonian) in
  ``d = 1, 2`` (symplecticity, momentum conservation, uniform Galilean boost, equivalence to
  symplectic Euler of ``H^K + H^D``); [stage Jacobians](@ref projection-stage-jacobians) in
  ``(x, v)`` for ``d = 1``; the [gauge step](@ref gauge-step) in ``d = 1, 2``;
  [non-separable stages](@ref projection-nonseparable) in ``d = 1, 2`` (velocity form versus
  implicit midpoint of ``H^N_s``, symplecticity, ``P``, Jacobian determinant, divergence, and
  ``\pm v`` coupling at ``\partial_x W = 0``); and solver guards. Must-fail controls:
  [`naive_kick`](@ref ParticleRemapping.Projection.naive_kick), state-dependent ``\theta(z)``,
  trapezoidal rule, missing centroid shift, first-order determinant, and reversed
  ``(I - \tfrac{1}{2}\mathbb{J}K)^{-1}`` sign.
- **`test/projection/charge.jl`**: verifies
  [charge-conserving reweighting](@ref projection-charge) on 400 random markers with 16 periodic
  cubic B-splines: exact grid charge, positivity, total weight, ``P``, null-space orthogonality of
  the KL gradient, 50 feasible perturbations increasing relative entropy, `expm1` line-search
  convergence near machine precision, and
  [`ChargeConservingReweighting`](@ref ParticleRemapping.Projection.ChargeConservingReweighting).
  Must-fail controls: raw target weights missing the charge, additive correction producing negative
  weights, and infeasible empty-support detection.
- **`test/projection/lowrank.jl`**: verifies the [BUG integrator](@ref projection-bug) on
  ``64 \times 256`` grid points up to ``T = 3``: free streaming from `rmin = 4` keeping rank 3 and
  converging under step halving; full grid versus characteristics for ``E = -0.5 \sin x`` (fourth
  order in ``v``); negligible-truncation (`tol = 1e-13, rmin = 4`) step-halving check against the
  full grid; truncation error below ``n_{\mathrm{steps}} \vartheta`` at ``\vartheta = 10^{-4}`` and
  ``10^{-6}``; off-grid evaluation; and `numerical_rank`. Must-fail controls: free streaming from
  `rmin = 1` trapped at rank 1, and fixed rank 1 with the field.
- **`test/projection/targets.jl`**: verifies lumped [projection](@ref projection-projection),
  five-point Laplacian null space, Moser [target points](@ref projection-targets), consistent
  target weights ``w^*_a \propto f / g^*_h`` for `target_exponent > 0`, half-volume velocity
  boundary nodes, `Float32` preservation, and all `ArgumentError` / `DimensionMismatch` /
  `DomainError` guards.
- **`test/projection/parametrisation.jl`**: verifies parameter counts, ``\theta = 0`` identity,
  equal-weight B-spline fallback on ``[\ln w, \ln w + 1]``, symplecticity and momentum conservation
  for all five variants, controls B and C acting as one map of ``(x, v)``, non-separable linearised
  sensitivities against forward-mode AD (and `centroid_terms = false` must-fail control), iteration
  cap returning `NaN`, and [`fit_remap_parameters`](@ref ParticleRemapping.Projection.fit_remap_parameters)
  guards (`β`, `maxit`, `solver`, `θ0`).
- **`test/projection/diagnostics.jl`**: verifies [`largest_empty_disk`](@ref ParticleRemapping.Projection.largest_empty_disk),
  [`local_empty_disk`](@ref ParticleRemapping.Projection.local_empty_disk),
  [`hole_fill`](@ref ParticleRemapping.Projection.hole_fill),
  [`density_discrepancy`](@ref ParticleRemapping.Projection.density_discrepancy), and
  [`weight_errors_by_band`](@ref ParticleRemapping.Projection.weight_errors_by_band) against closed
  forms.
- **`test/projection/remap.jl`**: verifies [`KickDriftRemap`](@ref ParticleRemapping.Projection.KickDriftRemap)
  and [`NonSeparableRemap`](@ref ParticleRemapping.Projection.NonSeparableRemap) end to end,
  including `charge`, default lumped projection, `target_exponent`, `seed`, dimension guards, and
  all manual `wave_example` remap calls.
- **`test/projection/frames.jl`**: verifies [`remap_states`](@ref ParticleRemapping.remap_states),
  [`remap_frames`](@ref ParticleRemapping.remap_frames),
  [`experiment_remap`](@ref ParticleRemapping.Projection.experiment_remap),
  [`moser_flow_history`](@ref ParticleRemapping.Projection.moser_flow_history), and
  [`dlra_push_frames`](@ref ParticleRemapping.Projection.dlra_push_frames), plus the mismatched-input
  must-fail guard.
- **`test/projection/example.jl`** (about 20 s): verifies both overview examples
  ([`wave_example`](@ref ParticleRemapping.wave_example) on ``16 \times 17`` hats with
  `target_exponent = 0.25`, and [`clustered_example`](@ref ParticleRemapping.clustered_example) on
  ``12 \times 13`` hats), every quoted number and token on `docs/src/projection/index.md` (with LF
  and CRLF line ends), conservation to ``10^{-13}``, the lumped-projection `DomainError` control on
  clustered markers, and cross-page `wave_example()` / `HatProjection(16, 17)` consistency.
- **`test/verification/projection_docs.jl`**: verifies all `@id` anchors, `<video>` embeds,
  clean `Markdown.Table` parsing (no bare `|` inside table math), `@ref` and `@cite` resolution,
  mathematical and code-description consistency, first-principles derivations, worked-example
  outputs against live Julia computations, chapter exercises, and zero bare `K`-codes, local paths,
  or ranking words in the 10 tutorial pages of `docs/src/projection/`.

## Reduced functional experiment tests (group `core`)

- **`test/projection/experiments/hole_filling.jl`**: reduced-lattice functional test (`nL = 16`,
  `HatProjection(12, 13)`, `nξ = 8`, `nv = 9`, `nw = 4`, `nℓ = 3`, `stages = 2`, `ncharge = 12`,
  `maxit = 10`) verifying all five variants at ``x_h = \pi/2`` and seeded runs at ``x_h = \pi``,
  `remap` equivalence, momentum and weight conservation (``\Delta P < 10^{-15}``,
  ``\Delta w < 10^{-12}``), charge Newton convergence, non-separable sensitivities (and
  `centroid_terms = false` control), and area-preserving fill controls.
- **`test/projection/experiments/dlra_weights.jl`**: reduced-grid functional test (`nL = 16`,
  `nx = 32`, `nv = 64`, `T = 1.0`, `dt = 0.05`, `HatProjection(12, 13)`, `nξ = 8`, `nv = 9`,
  `nℓ = 3`, `stages = 2`, `ncharge = 12`, `maxit = 8`) verifying the characteristic push, BUG
  solves across tolerances and fixed rank 1, selective fitting, conservation, monotone error
  decrease with ``\vartheta``, and the rank-1 must-fail control.

## Scripts

- **`scripts/projection/example.jl`** (about 1 min): verifies every quoted number of both overview
  examples across baseline and ``10^{-13}``-perturbed runs (`Xoshiro(1:2)` for `wave_example`,
  `Xoshiro(1:10)` for `clustered_example`).
- **`scripts/projection/checks.jl`** (about 1 min): runs `structure.jl`, `stages.jl`, `charge.jl`,
  and `lowrank.jl` and prints every measured number of
  [Structural statements](@ref projection-checks).
- **`scripts/projection/hole_filling.jl`** (about 31 min): prints and checks both tables of
  [Hole filling](@ref projection-hole-filling) across baseline runs, ``10^{-13}``-perturbed
  targets, and seeded runs (`seed` 101–105 at ``x_h = \pi``), plus timings, non-separable
  sensitivity error, and projected target-weight errors.
- **`scripts/projection/hole_filling_ranges.jl`** (about 85 min): rebuilds the 14 range-quoted
  cells of the hole-filling tables across baseline and ten ``10^{-13}``-perturbed runs (`Xoshiro(1:10)`)
  on Julia 1.13 and 1.14, rounding outward and checking containment in the quoted ranges.
- **`scripts/projection/dlra_weights.jl`** (about 14 min): prints and checks both tables of
  [Target weights after a push](@ref projection-push-test) and solver return codes.
- **`scripts/projection/higher_dimensions.jl`** (seconds): computes the ``d = 1, 2, 3`` parameter
  and cost table of [the cost in 3d3v](@ref projection-cost-3d3v) and checks ``d = 1`` against the
  code.
- **`scripts/projection/make_figures.jl`** (about 10 min): generates all PDF figures and MP4
  animations for the chapter and standalone LaTeX note in `results/projection/`.

## Quoting, perturbation, and platform rounding rules

Benchmark and experiment numbers in this chapter follow a uniform reproducibility rule:

1. **Exact-digit quotes.** A value from a stationary fit or deterministic computation is quoted
   with its digits whenever — under relative perturbations of ``10^{-13}`` to the positions or
   targets (`Xoshiro(1:10)`) and across Julia 1.13 and 1.14 — those digits do not move and stay at
   least a tenth of a unit of the last quoted digit away from a rounding boundary.
2. **Range quotes.** When a fit ends on its iteration budget (`MAXITERS`) or line-search failure
   (`LINESEARCH_FAILED`), small rounding differences across platforms, BLAS threads, or Julia minor
   versions can shift the stopping point. Such entries are quoted as ranges `lo–hi` whose endpoints
   take the decimals of the second significant digit of the range width (for standard-benchmark
   five-seed summaries) or are rounded outward over baseline + perturbed runs (for the 14 range
   cells of the hole-filling tables and the clustered example). Tests accept a new run within each
   range widened by its width on each side.
3. **Platform- and version-sensitive cases.**
   - **Hole-filling saddle at ``x_h = \pi`` (`#65`, legacy `K17`):** starting from ``\theta = 0`` with
     `GeometricSolvers` 0.1.0 and 0.1.1 on Julia 1.13.4, the weight-dependent fit leaves the
     mirror-symmetric saddle in some CI jobs (`MAXITERS`, empty disk ``1.40``–``1.42``, fill
     ``0.93``–``1.06``, objective ``0.317``–``0.330``) and terminates on the saddle in others
     (`SUCCESS, stationary`, ``1.81``, ``0.47``, ``0.927``; on prerelease Julia builds also
     `LINESEARCH_FAILED` at the same saddle numbers). Both outcomes are recorded and accepted by
     `scripts/projection/hole_filling.jl`.
   - **Control A at ``x_h = \pi``:** with `GeometricSolvers` 0.1.1 on Julia 1.13.4, control A ends
     on `MAXITERS` at ``1.58, 0.90, 0.694`` on Linux (x86-64) and ``1.65, 0.82, 0.704`` on macOS
     (aarch64); the table quotes the combined range ``1.57``–``1.65``, ``0.81``–``0.90``,
     ``0.694``–``0.704``.
   - **Repeated remaps (`#76`, `#79`; legacy `K11`, `K18`):** in `standard_remap_history(:projection; variant =
     :positive)`, the kick–drift map throws `DomainError with 0.0` at ``t = 10`` on Julia 1.13,
     whereas on Julia 1.14 underflowed weights ``\lesssim 10^{-200}`` pass at ``t = 10`` and throw
     `DomainError with NaN` at ``t = 15``. For `:nonseparable`, target weights down to
     ``5.2 \cdot 10^{-307}`` at ``t = 10`` produce speeds up to ``2.6 \cdot 10^{303}`` and throw
     `DomainError with NaN` at ``t = 15``.
   - **Standard-benchmark verification (`#80`, legacy `K19`):** `test/standard/results.jl` checks every quoted
     number of [Numerical experiments](@ref projection-experiments) against the committed tables in
     `docs/src/assets/standard/` and re-runs the 22-row fast subset; the 15-minute full positive-
     density remap-history check lives in `scripts/standard/standard_experiments.jl`.

## Reconciliation with the source note

The structural numbers of the standalone note *Hamiltonian particle projection: a symplectic
redistribution of weighted markers* match [Structural statements](@ref projection-checks). In the
hole-filling and push tables, the note uses a damped least-squares solver, whereas the package
tables report `GeometricSolvers`'s `GaussNewton(; globalization = DogLeg())` together with return
codes, the mirror-symmetric saddle row, and seeded ranges at ``x_h = \pi``; `NOTE`,
`NOTE_WEIGHTS`, and `REMAP_TABLE` in the experiment scripts hold the exact reference values. Three
points of form differ between the scripts, tests, and note:

- **Projected target-weight errors at both hole positions:** both the source note and the
  [hole-filling page](@ref projection-hole-filling) record the RMS relative errors of the lumped
  projected target weights across all four velocity bands ``[0, 1), [1, 2), [2, 3), [3, 4)`` at
  **both** ``x_h = \pi`` (``0.10, 0.17, 0.13, 0.21``, maxima up to ``0.96``) and ``x_h = \pi/2``
  (``0.10, 0.18, 0.13, 0.22``), where bands ``[1, 2)`` and ``[3, 4)`` differ by ``0.01``.
- **Bounds versus measured digits:** the `core` tests assert robust bounds (e.g.
  ``\lvert \Delta P \rvert < 10^{-15}`` in hole filling and ``< 10^{-12}`` in the push test,
  rank-1 mass error ``< 10^{-12}``, sensitivity error ``< 10^{-10}``, and must-fail thresholds
  safely below the measured values), while `checks.jl` and the experiment scripts print the exact
  digits.
- **Wall-clock timings:** map and fit times printed by `hole_filling.jl` and `dlra_weights.jl` are
  machine-dependent and are not asserted by automated tests.

## Projection known-issues audit ledger

Active Projection issues (and the upstream saddle issue `#65`, legacy `K17`) are tracked on
[GitHub Issues](https://github.com/michakraus/ParticleRemapping.jl/issues) (see
[Known issues](@ref verification-known-issues)). The table below indexes the migrated chapter
issues by GitHub issue number and legacy `K`-ID:

| Issue | Legacy ID | Kind | Scope / location | Summary |
|:--|:--|:--|:--|:--|
| [#75](https://github.com/michakraus/ParticleRemapping.jl/issues/75) | `K10` | `found late` | `src/projection/targets.jl:122` | Dense ``O(M^3)`` pseudo-inverse in `moser_targets` instead of ``O(M \log M)`` FFT/DCT. |
| [#76](https://github.com/michakraus/ParticleRemapping.jl/issues/76) | `K11` | `defect` | `src/projection/targets.jl` | Markers outside ``[-V, V]`` receive diverging targets, causing zero-weight failures in repeated remaps. |
| [#77](https://github.com/michakraus/ParticleRemapping.jl/issues/77) | `K12` | `defect` | `src/projection/charge.jl` | Cell-centred marker columns yield a numerically singular cubic B-spline charge Hessian; `KickDriftRemap` / `NonSeparableRemap` return `wc` with `charge_converged = false` while standalone `ChargeConservingReweighting` throws. |
| [#78](https://github.com/michakraus/ParticleRemapping.jl/issues/78) | `K16` | `found late` | `src/projection/experiments/hole_filling.jl` | Weight-dependent hole-filling fit at ``\beta = 10^{-3}`` ends on the 40-iteration budget rather than a minimum. |
| [#65](https://github.com/michakraus/ParticleRemapping.jl/issues/65) | `K17` | `upstream` | `scripts/projection/hole_filling.jl` | Mirror-symmetric saddle at ``x_h = \pi`` either escapes (`MAXITERS`) or terminates stationary (`SUCCESS` / `LINESEARCH_FAILED`) depending on rounding across runs and builds. |
| [#79](https://github.com/michakraus/ParticleRemapping.jl/issues/79) | `K18` | `defect` | `src/projection/remap.jl:186` | Near-underflow positive target weights pass positivity check, overflow fit residuals to `Inf`, and produce `NaN` weights on the next remap. |
| [#80](https://github.com/michakraus/ParticleRemapping.jl/issues/80) | `K19` | `missing test` | `scripts/standard/standard_experiments.jl` | Positive-density standard remap histories are checked in the 15-minute script rather than `test/standard.jl`. |
| [#81](https://github.com/michakraus/ParticleRemapping.jl/issues/81) | `K21` | `defect` | `src/projection/remap.jl:199` | Uniform-target remap of `clustered_example` amplifies tail momentum residuals via ``w^* \sim 3 \cdot 10^{-6}``, sending ~1/3 of markers outside ``[-V, V]``. |
| [#82](https://github.com/michakraus/ParticleRemapping.jl/issues/82) | `K39` | `found late` | `src/projection/targets.jl` | Very large `target_exponent` values (e.g. `10`) push targets far outside ``[-V, V]`` with zero weight. |
| [#83](https://github.com/michakraus/ParticleRemapping.jl/issues/83) | `K40` | `found late` | `src/projection/targets.jl` | Negative marker weights with `target_exponent > 0` throw raw `^` `DomainError` or target-node `ArgumentError` without naming marker weights. |
| [#84](https://github.com/michakraus/ParticleRemapping.jl/issues/84) | `K53` | `found late` | `src/projection/targets.jl:248-280` | Unguarded offset axes, mismatched lengths, mixed-sign `fval`, and non-finite inputs in `projection_target_weights`. |
| [#85](https://github.com/michakraus/ParticleRemapping.jl/issues/85) | `K58` | `found late` | `src/projection/structure.jl:193` | Unguarded interior `s`, `hold`, `every`, empty `Z0`, and non-finite `τ` in `mean_field_step_frames`. |
| [#86](https://github.com/michakraus/ParticleRemapping.jl/issues/86) | `K60` | `found late` | `ext/ParticleRemappingMakieExt/projection.jl:236` | Unguarded empty inputs, non-finite or extreme coordinates, and `framerate <= 0` in `animate_mean_field_step`. |
