# [Properties, limitations and higher dimensions](@id projection-limitations-page)

```@meta
CurrentModule = ParticleRemapping.Projection
```

## [Properties](@id projection-properties)

| quantity | status |
|:--|:--|
| symplectic form ``\omega`` | exact for every fixed ``\theta``; ``\theta`` comes from a fit to the state ([parameters that depend on the state](@ref state-dependent-parameters), [structural statements](@ref projection-checks)) |
| total weight | exact, by the normalisation ``c`` of the [target weights](@ref projection-targets); charge-conserving reweighting keeps it by partition of unity ([charge-conserving reweighting](@ref projection-charge)); [example](@ref projection-example) |
| total momentum ``P`` | exact, via the centroid shift of the [kicks](@ref projection-hamiltonian) and [non-separable stages](@ref projection-nonseparable), and the [gauge step](@ref gauge-step); [example](@ref projection-example), [hole filling](@ref projection-hole-filling) |
| kinetic energy | not kept: the gauge step changes ``\sum_a \lvert p_a\rvert^2 / (2 m w_a)`` to ``\sum_a \lvert p_a\rvert^2 / (2 m w'_a)``, and no energy constraint is implemented in [the fit](@ref projection-fit); [example](@ref projection-example) |
| grid charge | not kept with raw target weights; exact on the periodic cubic B-splines of [charge-conserving reweighting](@ref projection-charge) ([hole filling](@ref projection-hole-filling), [push](@ref projection-push-test)) |
| grid current | not kept: the canonical stages change positions and momenta, and charge-conserving reweighting leaves momenta fixed ([charge-conserving reweighting](@ref projection-charge)); [example](@ref projection-example) |
| represented density (consistency) | up to the fit residual and the approximation error of ``f_h`` (with consistent ``w^* \propto f / g^*_h`` weights for power-law targets) |
| equidistribution and hole filling | up to the fit residual and the resolution of the Moser hat grid; at ``\partial_x W = 0``, kicks and drifts from ``\theta = 0`` encounter a mirror-symmetric saddle and fill once symmetry is broken, whereas non-separable stages fill from ``\theta = 0`` ([hole filling](@ref projection-hole-filling)) |
| state-dependent parameters | target points (Moser flow), target weights, spline parameters ``\theta`` (Gauss–Newton fit), and charge multipliers ``\lambda`` |
| cost of one remap | linear in ``N`` for projection, Moser RK4 flow, map application, and (in theory) cyclic-banded charge reweighting; ``O(N n_\theta^2 + n_\theta^3)`` per Gauss–Newton QR step; currently ``O(M^3)`` dense pseudo-inverse for the Moser Poisson solve and ``O(n_g^2 N + n_g^3)`` dense Newton solve for charge reweighting ([the cost in 3d3v](@ref projection-cost-3d3v)) |
| implemented dimensions | stages (`centroid_kick`, `velocity_drift`, `nonseparable_stage`) in arbitrary ``d``; full remap algorithm in ``d = 1`` ([implementation](@ref projection-implemented)) |

**Consistency.** With consistent target weights ``w'_a = w^*_a = c f(y^*_a) / g^*_h(y^*_a)``
(reducing to ``c f(y^*_a)`` at `target_exponent = 0`), the local consistency residual at the
actual post-remap position ``y'_a = (x'_a, v'_a)`` scales as
``O(\lvert \nabla (f / g^*_h) \rvert \, \lvert y'_a - y^*_a \rvert)``, where
``v'_a - v^*_a = (p^S_a - p^*_a) / (m w^*_a)``. Both the fit residual and any projection error in
``f_h`` contribute.

**Equidistribution.** Markers approach the target distribution ``g^*_h`` up to the fit residual and
the resolution of the hat grid. By the [compressibility bracket](@ref weight-dependent-hamiltonians),
canonical stages compress the marker density only where incoming weights vary; uniform-weight
ensembles reduce to a single area-preserving map via the equal-weight B-spline fallback.

**Near the identity.** At ``\theta = 0``, ``R_0 = \mathrm{id}``, and the number of parameters
``n_\theta`` depends solely on the spline basis, independent of ``N``.

## [Limitations](@id projection-limitations)

- **No compression where weights are uniform.** A weight-dependent Hamiltonian compresses the
  marker density only at the rate ``\{W, \partial_w \Psi\}``. Equal-weight ensembles (such as
  importance-sampled particles or the checkerboard benchmark) move under one area-preserving map
  in ``(x, v)``, so holes persist in phase-space area.
- **Separable ``\pm v`` coupling and symmetric saddles.** Where ``\partial_x W = 0`` and ``W`` is
  even in ``v``, single kicks couple compression at ``+v`` to expansion at ``-v``
  ([stage Jacobians](@ref projection-stage-jacobians)). At ``x_h = \pi``, starting the kick–drift
  fit at ``\theta = 0`` leads to a mirror-symmetric saddle (`fill = 0.47`); breaking the symmetry
  (via seeded starts or non-separable stages) fills the hole ([hole filling](@ref projection-hole-filling)).
- **Symplectic for frozen parameters only.** Because targets, ``\theta``, and ``\lambda`` are
  computed from the incoming state, the closed-loop remap is not symplectic as a function of the
  initial markers ([parameters that depend on the state](@ref state-dependent-parameters)).
- **Fixed-point solvability limit of non-separable stages.** Trial parameters exceeding 50
  fixed-point iterations are rejected; fitted hole-filling parameters sit at that boundary and
  cost roughly ``50\times`` more per map evaluation than explicit kicks and drifts.
- **Positivity and tail accuracy of target weights.** Lumped hat projections vanish in empty cells
  and throw `DomainError`, and carry up to ``\sim 21\%`` RMS relative errors in Maxwellian tails,
  which pass directly into velocities via ``v'_a = p'_a / (m w^*_a)``. Even with an exact positive
  density, tiny tail weights magnify fit momentum errors and can send markers outside ``[-V, V]``
  ([clustered markers](@ref projection-clustered-example),
  [numerical experiments](@ref projection-experiments)).
- **Charge-conserving reweighting: feasibility, failure reporting, and hole fill.** If a charged
  shape function (``\rho_i > 0``) has no post-map marker in its support — or if markers sit on
  singular cell-centre columns where the cubic B-spline Hessian is rank-deficient — no Newton
  solution is found. Failure reporting differs by entry point: standalone
  `remap(::ChargeConservingReweighting, ...)` throws an `ErrorException`, whereas attaching
  `charge = ChargeConservingReweighting(...)` to [`KickDriftRemap`](@ref) or
  [`NonSeparableRemap`](@ref) returns the final iterate weights and flags the failure via
  `info.charge_converged = false` without throwing. Moreover, enforcing the pre-remap grid charge
  preserves any charge deficit caused by a hole, lowering the hole fill to between ``0.70`` and
  ``0.82`` across both hole locations and both weight-dependent and non-separable maps
  ([hole filling](@ref projection-hole-filling)).
- **Neither kinetic energy nor grid current is conserved.** The fit omits an energy constraint,
  and the gauge step adjusts weights at fixed canonical momenta.
- **Moser flow resolution and box confinement.** The density-interpolation flow equidistributes
  only down to the hat cell size and is defined strictly inside ``[-V, V]``; markers outside the
  velocity box receive diverging targets under repeated remaps.
- **1D-1V full pipeline only.** Calling `remap` with [`KickDriftRemap`](@ref),
  [`NonSeparableRemap`](@ref), or [`ChargeConservingReweighting`](@ref) on higher-dimensional
  markers throws an `ArgumentError`.

## [Known issues](@id projection-known-issues)

Implementation limits and numerical edge cases currently tracked for this chapter fall into four
groups (see [Verification](@ref projection-verification) for the chapter audit ledger and
[Known issues](@ref verification-known-issues) for the complete repository register with
reproducers):

- **Dense linear-algebra bottlenecks.** The Moser Poisson solve uses a dense pseudo-inverse
  (``O(M^3)``) rather than an ``O(M \log M)`` Fourier–cosine transform, and charge-conserving
  reweighting factors a dense ``n \times n`` Hessian rather than a cyclic-banded one.
- **Box escapes and tail underflow.** Markers escaping ``[-V, V]`` receive diverging Moser targets
  on subsequent remaps, and near-underflow positive target weights can pass positivity checks,
  overflow the fit residual to ``\infty``, and produce `NaN` weights on the next remap; uniform
  targets on strongly clustered ensembles also amplify tail velocities via small target weights.
- **Solver convergence and platform sensitivity.** The weight-dependent hole-filling fit does not
  reach a minimum within 40 iterations at ``\beta = 10^{-3}``, and at the mirror-symmetric saddle
  ``x_h = \pi`` whether rounding knocks the fit off the saddle varies across builds and platforms;
  similarly, markers placed exactly on spline-cell centres render the charge Hessian singular up to
  round-off.
- **Type inference and input guards.** `kick_drift_map` currently infers `Tuple{Any, Any}` due to
  runtime variant dispatch, and edge-case validation gaps remain in `projection_target_weights` and
  `mean_field_step_frames`.

## [Open questions](@id projection-open-questions)

- **Solver for non-separable stages.** Replacing fixed-point iteration with a local Newton solve,
  increasing the stage count with smaller steps, or mixing explicit kicks/drifts with non-separable
  stages could relax the midpoint solvability ceiling.
- **High-dimensional parametrisations.** Full tensor-product spline bases explode in
  ``3\text{D}3\text{V}`` (``2.4 \cdot 10^8`` non-separable parameters for two stages); sparse
  grids or low-rank tensor formats for ``\psi_s`` remain open.
- **Matrix-free optimisation.** Forming and QR-factoring the dense Jacobian is infeasible in
  ``3\text{D}3\text{V}``; combining the ``O(N)`` adjoint gradient with L-BFGS or matrix-free
  Gauss–Newton has not yet been benchmarked.
- **Self-consistent and multi-dimensional low-rank target weights.** Extending the BUG target
  weights to self-consistent Vlasov–Poisson fields and ``d = 3``, bounding *relative* tail error
  during truncation, and guaranteeing positivity of ``f_r`` remain open.
- **Adaptive target-density selection and box confinement.** Choosing the power-law exponent
  adaptively during a simulation and confining tail velocities during repeated remaps without
  breaking exact momentum conservation remain open.
- **Dynamical holes and reference charge.** Testing on holes generated self-consistently by
  kinetic instabilities (such as bump-on-tail saturation), and deciding when a charge deficit
  represents sampling noise versus genuine physical structure, remain open.
- **Kinetic-energy constraint and push composition.** Quantifying the objective cost of a
  Lagrange-multiplier energy constraint and studying long-time closed-loop composition with
  self-consistent field pushes remain open ([two readings](@ref two-readings)).

## [Higher dimensions](@id projection-higher-dimensions)

### Statements in d dimensions

Every structural result extends directly to arbitrary spatial dimension ``d``: the
[compressibility bracket](@ref weight-dependent-hamiltonians), the
[velocity–momentum fold](@ref velocity-momentum-fold),
[one map for all markers](@ref one-map-for-all-markers), the
[kick–drift proposition](@ref projection-hamiltonian) (with ``d``-vector centroid ``X_{\mathrm{c}}``
and boost ``b_s``), and the [non-separable proposition](@ref projection-nonseparable) (coupling
markers through the ``2d`` numbers ``c`` and ``b``). By the matrix determinant lemma, the stage
Jacobians generalise to

```math
\det DK = 1 + \nabla_v \ln W \cdot \partial_\ell \Delta v , \qquad
\det DD = 1 + \nabla_x \ln W \cdot \partial_\ell \Delta x ,
```

preserving the ``\pm v`` kick coupling wherever ``\nabla_x W = 0`` and ``W`` is even in ``v``.
The hat projection, Moser flow, consistent target weights, and exponential-tilting charge
reweighting are likewise defined unchanged on ``\Omega = \mathbb{T}^d \times [-V, V]^d``, and the
low-rank density factors between ``x \in \mathbb{T}^d`` and ``v \in \mathbb{R}^d``.

### [Implementation in the package](@id projection-implemented)

[`centroid_kick`](@ref), [`velocity_drift`](@ref), and [`nonseparable_stage`](@ref) operate on
``d \times N`` arrays and are verified in ``d = 1, 2``; the compressibility bracket and fold
determinants are verified in ``d = 1, 2, 3`` ([Verification](@ref projection-verification)).
Everything else — [`HatProjection`](@ref), [`moser_laplacian`](@ref),
[`KickDriftParametrisation`](@ref), [`NonSeparableParametrisation`](@ref),
[`fit_remap_parameters`](@ref), periodic charge splines, the BUG integrator, and hole diagnostics —
is currently implemented for ``d = 1``.

### [The cost in 3d3v](@id projection-cost-3d3v)

Let ``n_\xi, n_v, n_w`` (or ``n_\ell``) be the cubic B-spline counts per direction, ``n_X, n_V``
the hat counts per direction, ``n_g`` the charge spline count per direction, ``S`` the number of
stages, and ``n_{\mathrm{it}}`` the midpoint fixed-point iterations. Each cubic B-spline basis has
4 non-zero functions per point per direction, and each hat basis has 2. With the hole-filling
parameters replicated along every axis (`scripts/projection/higher_dimensions.jl` verifies the
``d = 1`` column against the code):

| quantity | formula | ``d = 1`` | ``d = 3`` |
|:--|:--|--:|--:|
| kick–drift parameters, ``S = 2`` | ``S (n_\xi^d + n_v^d) n_w`` | 2304 | 3096576 |
| non-separable parameters, ``S = 2`` | ``S n_\xi^d n_v^d n_\ell`` | 3264 | 241483776 |
| nodes of ``f_h``, ``g_h`` and ``\phi`` | ``M = (n_X n_V)^d`` | 1056 | 1177583616 |
| charge multipliers | ``n_g^d`` | 32 | 32768 |
| hats at one marker | ``2^{2d}`` | 4 | 64 |
| spline terms of one kick at one marker | ``4^{d+1}`` | 16 | 256 |
| spline terms of one midpoint iteration at one marker | ``4^{2d+1}`` | 64 | 16384 |
| nonzeros of a row of the charge Hessian | ``7^d`` | 7 | 343 |

Per remap, the algorithmic costs scale as:

1. **Projection:** ``O(N 2^{2d})`` to deposit ``f_h`` and ``g_h``; storing one ``6\text{D}`` grid
   field at ``M = 1.18 \cdot 10^9`` nodes takes ``9.4`` GB in `Float64`.
2. **Moser Poisson solve:** currently ``O(M^3)`` via dense pseudo-inverse (infeasible for
   ``d = 3``); exploiting separability with FFT in ``x`` and DCT in ``v`` reduces this to
   ``O(M \log M)``.
3. **Moser flow:** ``O(n_{\mathrm{steps}} N 2^{2d} d)`` for four RK4 evaluations per step.
4. **Canonical map:** ``O(S N d \, 4^{d+1})`` for kicks and drifts;
   ``O(S N n_{\mathrm{it}} d \, 4^{2d+1})`` plus one ``2d \times 2d`` solve per marker per
   iteration for non-separable stages.
5. **Least-squares fit:** dense QR costs ``O(N d \, n_\theta^2 + n_\theta^3)`` per Gauss–Newton
   step (``9.6 \cdot 10^{12}`` regularisation entries alone in ``3\text{D}3\text{V}`` for
   kick–drift, ``5.8 \cdot 10^{16}`` for non-separable).
6. **Charge-conserving reweighting:** theoretically ``O(N 4^{2d})`` sparse assembly plus a sparse
   solve on ``n_g^d`` unknowns (``7^d`` non-zeros per row), versus ``O(n_g^{2d} N + n_g^{3d})``
   for the current dense ``1\text{D}`` solver.
7. **Low-rank target weights:** ``r (n_x^d + n_v^d) + r^2`` entries (``1.7 \cdot 10^7`` per unit
   rank versus ``4.4 \cdot 10^{12}`` full-grid points) and ``O(N r)`` target evaluations.

### Obstacles and a route to 3d3v

Moving Hamiltonian particle projection to ``3\text{D}3\text{V}`` requires four architectural
replacements: (i) a transform-based (or low-rank/particle-based) Moser target construction avoiding
the ``6\text{D}`` grid; (ii) a sparse or low-rank spline parametrisation for ``\kappa_s, \eta_s,
\psi_s``; (iii) matrix-free L-BFGS or Krylov Gauss–Newton driven by the ``O(N)``
[adjoint recursion](@ref projection-fit) instead of dense QR; and (iv) sparse/iterative solves for
the ``n_g^3`` charge multipliers paired with low-rank target weights whose storage scales with
``n_x^d + n_v^d`` rather than ``(n_x n_v)^d``.
