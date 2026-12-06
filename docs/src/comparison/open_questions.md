# [Open questions](@id open-questions)

```@meta
CurrentModule = ParticleRemapping
```

The benchmark results and structural analyses in [Comparison](@ref comparison) leave several
algorithmic, analytical, and higher-dimensional questions open across the four symplectic
constructions.

## Repeated remaps and state dependence

- **Long-time composite dynamics and energy conservation.** A state-dependent remap breaks
  closed-loop symplecticity of the composite push-plus-remap map ([two readings](@ref two-readings)).
  The [long-time PIC baseline](@ref standard-long-time-pic) shows that open-loop symplectic remaps
  without kinetic-energy and charge constraints suffer severe energy drift, whereas constrained
  `gauge` preserves energy at the cost of tail excursions and `moment_merge_split` preserves energy
  and box containment at the cost of symplecticity. Designing a spatially relocating remap that
  combines closed-loop (or near-variational) symplecticity, bounded velocity tails, and exact
  charge and energy conservation remains open.
- **Variational sliced multipliers.** Choosing sliced squeeze multipliers ``\mu`` that track the
  density while keeping the map closed-loop symplectic — for example through a generating function
  ([multipliers that depend on the state](@ref sliced-failure-state-mu)) or a
  [variational closure](@ref variational-closure) that still matches targets.
- **Injectivity across slice-swap boundaries.** Characterising injectivity of the sliced map when
  slices and anchors depend on the incoming state across codimension-one sets where two markers
  exchange rank order ([slices that depend on the state](@ref sliced-lift-structure)).
- **Push momentum conservation.** Every redistribution preserves ``P`` exactly (when ``\psi``
  does), whereas discrete momentum conservation during the push depends on the self-consistent
  field discretisation.

## Targets and weights

- **Optimal admissible generators for canonical transport.** Choosing admissible canonical
  generators ``h`` that minimise clustering within the
  [limit of equidistribution](@ref remap-limit).
- **Multi-layer folded sheets.** Splitting ``f`` cleanly across sheets when the velocity–momentum
  map folds ([the fold](@ref velocity-momentum-fold)).
- **Target marker density and the shifted Maxwellian fold.** Equidistribution (``a = 0``) is only
  one choice of target marker density. Choosing ``g^*(x, v) \propto f(x, v)^a`` with
  ``0 \le a < 1`` assigns consistent target weights
  ```math
  w^*(v) \propto \frac{f(v)}{g^*(v)} \propto f(v)^{1 - a} .
  ```
  For a one-dimensional Maxwellian ``f(v) \propto \exp\!\bigl(-v^2 / (2 v_{\mathrm{th}}^2)\bigr)``,
  the canonical momentum map along the consistent-weight sheet becomes
  ```math
  P(v) = m \, w^*(v) \, v \propto v \exp\!\left(-\frac{(1 - a) v^2}{2 v_{\mathrm{th}}^2}\right) ,
  ```
  whose derivative
  ```math
  \frac{\mathrm{d}P}{\mathrm{d}v} \propto
  \left(1 - \frac{(1 - a) v^2}{v_{\mathrm{th}}^2}\right)
  \exp\!\left(-\frac{(1 - a) v^2}{2 v_{\mathrm{th}}^2}\right)
  ```
  vanishes at ``\lvert v \rvert = v_{\mathrm{th}} / \sqrt{1 - a}``. Raising ``a`` toward ``1``
  therefore pushes the velocity–momentum fold outward from ``v_{\mathrm{th}}`` toward infinity and
  narrows the spread of marker weights, while reducing marker coverage in the far tails; selecting
  ``a`` adaptively for multi-scale distributions remains open.
- **Low-rank target weights in self-consistent 3D runs.** Dynamical low-rank approximation at
  ``\vartheta \le 10^{-5}`` achieves small relative tail error at rank 13 or less in the
  fixed-field ``1\text{D}`` [test after a push](@ref projection-push-test). Required ranks in
  self-consistent ``3\text{D}`` fields, relative tail-error truncation criteria, and positivity
  guarantees for ``f_r`` remain open.
- **Charge conservation versus hole filling.** [Charge-conserving reweighting](@ref projection-charge)
  preserves the pre-remap grid charge — including any charge deficit created by a sampling hole —
  reducing the fill from ``0.90``–``1.06`` to ``0.70``–``0.82`` across both hole locations and both
  weight-dependent and non-separable maps in the
  [hole-filling experiment](@ref projection-hole-filling). Distinguishing a sampling defect from a
  physical density depression, and enforcing higher moments beyond grid charge, remain open.

## Solvers and stages

- **Implicit midpoint solver for non-separable stages.** In the hole-filling benchmark
  (`scripts/projection/hole_filling.jl`, ``N = 2280`` markers, `nL = 48`), the fixed-point solver of
  the [non-separable stages](@ref projection-nonseparable) hits its 50-iteration cap at the fitted
  parameters, so one map application takes ``0.20`` to ``0.34`` s versus ``0.004`` to ``0.007`` s
  for separable kicks and drifts. Replacing fixed-point iteration with a Newton solver, splitting
  into more stages with smaller steps, or composing separable and non-separable stages may remove
  both the iteration cap and the runtime gap.
- **Coarse-basis spline redistribution at large ``N``.** In the
  [coarse-basis regime](@ref rd-coarse-basis) (``N_\theta \ll 2 N d - d``), Tikhonov-regularised
  solves reach targets only approximately and recover velocities along the sub-fold branch; the
  package tests this recovery at ``N = 16``, leaving large-``N`` experiments open.

## Higher dimensions

- **Multi-dimensional current-quantile matching.** Continuum matching holds along velocity rays
  ([higher dimensions](@ref remapping-higher-dimensions)); practical discrete matching with
  direction bins and admissible canonical maps in ``d > 1`` are open.
- **Sparse 3D Schur solver for gauge rezoning.** Implementing a sparse solver (or preconditioned
  Krylov method) on the 27-node 3D Schur stencil over ``N_g^3`` nodes and measuring its iteration
  count against the current dense `pinv` implementation.
- **Compressed non-separable stage parametrisations.** The full tensor product carries
  ``n_\xi^d n_v^d n_\ell`` parameters per stage, prohibitive in ``d = 3``; sparse or low-rank
  stage parametrisations are needed.
- **Fast Poisson solver for Moser targets.** Replacing the dense pseudo-inverse of the
  ``2d``-dimensional five-point Laplacian (``1.2 \cdot 10^9`` nodes in ``3\text{D}3\text{V}``)
  with a transform-based FFT/DCT solver ([higher dimensions](@ref projection-higher-dimensions)).
- **3D spline-projection redistribution.** Extending
  [`SplineRedistribution`](@ref ParticleRemapping.Redistribution.SplineRedistribution) beyond
  ``d = 1`` with a coarse collective basis and cutoff relaxation
  ([higher dimensions](@ref redistribution-higher-dimensions)).
- **Cross-axis correlations in sliced redistribution.** Bridging per-axis lifts (which see only
  ``(x_\ell, v_\ell)`` marginals; [per-axis version](@ref sliced-per-axis)) and full
  ``B^{2d-1}``-slice conditioning via selectively conditioned or rotated-frame lifts
  ([higher dimensions](@ref sliced-higher-dimensions)).

## Tests and theory

- **Self-consistent higher-dimensional and electromagnetic benchmarks.** Family P tests
  self-consistent ``1\text{D}1\text{V}`` electrostatic cases (two-stream, bump-on-tail, and
  nonlinear Landau damping) over short and long times; extending self-consistent remapping
  benchmarks to ``2\text{D}2\text{V}``/``3\text{D}3\text{V}`` Vlasov–Poisson and Vlasov–Maxwell
  simulations with dynamically formed phase-space holes remains open.
- **Mean-field limit of finite-size quantile slices.** Determining the mean-field limit of a
  one-slice quantile lift and the convergence rate at which finite-size slices escape the
  [obstruction of uncoupled maps](@ref uncoupled-maps)
  ([coupling is necessary, not sufficient](@ref sliced-coupling-not-sufficient)).
