# [Properties, limitations and higher dimensions](@id remap-limitations-page)

```@meta
CurrentModule = ParticleRemapping.Remapping
```

This closing page summarises what gauge rezoning and canonical transport conserve, collects their
structural limitations and open research questions, and derives their extension to ``d`` spatial
and ``d`` velocity dimensions together with the 3d3v computational complexity counts.

## [Properties](@id remapping-properties)

Numerical figures below refer to the chapter examples on the [overview page](@ref remap-overview):
``6400`` clustered markers for gauge rezoning and ``10^4`` markers for canonical transport under
the admissible cotangent lift.

| quantity | gauge rezoning | canonical transport |
|:--|:--|:--|
| symplectic form ``\omega`` | exact for every stretch, including state-dependent stretches: the map is a gauge step ([exact properties](@ref remap-gauge), [verification](@ref remap-verification)) | exact for a fixed canonical ``\psi``; matching is a gauge step at the mapped ``(X, P)`` ([discrete algorithm](@ref remap-matching)) |
| total weight | exact: nodal charge constraints sum to total weight by partition of unity ([example](@ref remap-overview)) | up to quantile error: changes by ``0.005`` of ``2\pi`` ([example](@ref remap-overview)) |
| total momentum ``P`` | exact: every ``p_a`` is preserved ([example](@ref remap-overview)) | every ``P_a`` of ``\psi`` is preserved, so ``P`` equals that of ``\psi``; the cotangent lift changes it by ``0.0034`` ([example](@ref remap-overview)) |
| kinetic energy | exact: constraints ``c_i^{(2)} = 0`` sum to total kinetic energy ([constraints](@ref remap-gauge), [example](@ref remap-overview)) | up to quantile error: ``-0.0063`` ([example](@ref remap-overview)) |
| grid charge | exact by constraint, ``2.6 \times 10^{-15}`` ([examples](@ref remap-gauge-example)) | up to quantile error: ``0.078`` relative at the worst node ([example](@ref remap-overview)) |
| grid current | exact for every stretch, ``1.2 \times 10^{-16}`` ([exact properties](@ref remap-gauge), [examples](@ref remap-gauge-example)) | set by ``\psi``: exact for ``\psi = \mathrm{id}``, ``0.13`` relative at the worst node after the lift ([example](@ref remap-overview)) |
| represented density (consistency) | preserved in the constrained moments only; the third moment changes by ``0.22`` ([examples](@ref remap-gauge-example)) | consistent with ``\hat{f}`` up to quantile error: binned ``L^1`` error ``0.0117`` against sampling noise ``0.0273`` ([examples](@ref remap-transport-example)) |
| equidistribution and hole filling | along velocity rays of each cell and sign: gap ratio falls from ``77.5`` to ``27.5`` before the fold at ``\tau = 0.594`` ([examples](@ref remap-gauge-example)); no move in ``x`` and no crossing of ``v = 0`` | not an aim: the admissible lift shifts markers in ``x`` while preserving the area of every super-level set of the canonical marker density ([limit of equidistribution](@ref remap-limit)) |
| parameters computed from the state | targets and stretches; the remap stays symplectic for every state dependence ([parameters that depend on the state](@ref state-dependent-parameters)) | weights via a gauge step, symplectic for every state dependence; ``\psi`` is fixed externally, and a state-dependent ``\psi`` is symplectic only for its frozen value |
| cost of one remap | per Newton step ``O(\lvert\mathcal{K}\rvert N)`` for ``c``, ``\mathsf{G}``, ``\nabla J``, ``H`` and ``O(\lvert\mathcal{K}\rvert^2 N)`` for Schur assembly; dense Jacobi-equilibrated SVD pseudo-inverse solve costs ``O((\lvert\mathcal{K}\rvert N_g)^3)`` in the package ([verification](@ref remap-verification)), times Newton iterations per homotopy step and at least ``1/\Delta\tau_0`` steps ([higher dimensions](@ref remapping-higher-dimensions)) | ``\psi`` once per marker (cotangent lift: ``t/\Delta t`` RK4 steps); per-cell-and-branch sort costs ``O(N \log(N / N_g))`` when balanced and ``O(N \log N)`` in the worst case when all markers fall in one bin; one inverse of ``\hat{F}_c`` per marker |
| dimensions implemented in the package | 1D-1V; [`GaugeRezoningProblem`](@ref) rejects higher-dimensional markers | 1D-1V; `remap` rejects higher-dimensional markers |

## [Limitations](@id remapping-limitations)

**Gauge rezoning.**

- **Velocity rays.** Markers move strictly along their velocity rays at fixed ``x_a``; they cannot
  cross ``v = 0`` or relocate spatially. Filling a hole across ``v = 0`` or in ``x`` requires an
  accompanying canonical map. A per-marker momentum shift ``p_a \mapsto p_a + \kappa_a`` is
  canonical for fixed ``\kappa_a``; it preserves grid current whenever
  ``\sum_a \kappa_a S_i(x_a) = 0`` at every node, with the kinetic-energy constraint adjusted
  accordingly.
- **Homotopy fold.** Continuation halts whenever a marker curvature ``H_a`` approaches zero,
  leaving no nearby local minimiser on the branch ([second-order condition](@ref remap-gauge),
  [one constraint in closed form](@ref remap-charge-example)). The clustered example terminates at
  ``\tau = 0.594``, and each added constraint lowers the reachable parameter (``\tau = 0.402`` for
  ``\mathcal{K} = \{0, 2, 3\}``; [examples](@ref remap-gauge-example)).
- **Empty nodes and zero scales.** A grid node with zero constraint scale
  ``\mathcal{M}_i^{(k)}[w, |v|] = 0`` (either an empty node or a node whose markers are all at rest
  for ``k = 2``) makes the scaled residual ``0/0`` and is refused by [`gauge_newton`](@ref) with an
  `ArgumentError` before iteration ``0``. A negative scale, at a node where negative weights
  dominate, and a non-finite scale are refused in the same way, with and without `V_box`.
- **Representation of ``f``.** Because ``W_a = p_a / (m V_a)``, gauge rezoning guarantees only the
  constrained moments ``k \in \mathcal{K}``; higher velocity moments change. Supplying matched
  velocities from [current-quantile matching](@ref remap-matching) as targets combines density
  consistency with exact moment conservation ([combining the two constructions](@ref remap-comparison)).
- **Targets and speed ordering.** Default equispaced targets preserve speed order and range inside
  every group of at least three markers while leaving smaller groups fixed. With few markers, a
  single constraint can still invert speed order
  ([one constraint in closed form](@ref remap-charge-example)).
- **Local versus global energy constraints.** The package imposes nodal kinetic-energy constraints
  at every grid node. A single global constraint ``\sum_i c_i^{(2)} = 0`` would preserve total
  kinetic energy while leaving substantially more freedom; it is not implemented.

**Canonical transport.**

- **Compatibility.** Consistent weights exist if and only if ``\psi`` preserves the sign-resolved
  current profile ([compatibility](@ref remap-transport)). After an inadmissible lift, the
  compatibility residual reaches ``5.4`` and the represented density fails
  ([examples](@ref remap-transport-example)).
- **All freedom resides in ``\psi``.** Given ``\psi``, the consistent weight field is unique, and
  for ``\psi = \mathrm{id}`` it reproduces the original weights ([uniqueness](@ref remap-transport)).
- **No equidistribution.** A smooth canonical map with consistent weights cannot flatten the marker
  distribution or fill a region of small canonical density ``n``; it can only transport that region
  ([the limit](@ref remap-limit)).
- **Single-sheet restriction.** Matching operates on a single sheet of the velocity–momentum map
  ([the fold](@ref velocity-momentum-fold)). Markers with ``P_a = 0`` belong to neither sign branch
  and are rejected by [`current_quantile_match`](@ref).
- **Finite-sample quantile error.** Total weight, kinetic energy, and grid charge are reproduced
  only up to the error of the discrete quantile rule, which decreases with the number of markers
  per cell and branch ([five markers in one cell](@ref remap-five-example),
  [example](@ref remap-overview)). The slowest marker on a branch experiences the largest relative
  weight change because both ``P`` and ``V`` are small.
- **Target density estimation.** The package implements both the closed-form separable target
  [`SeparableMaxwellianTarget`](@ref) and the general tabulated 1D-1V non-separable target
  [`DensityTarget`](@ref) (evaluated via [`cell_cumulative_current`](@ref)); estimating ``\hat{f}``
  automatically from the markers themselves before remapping fits the same interface but is not
  implemented.

## [Known issues](@id remapping-known-issues)

Implementation-specific limitations—the dense Schur-complement SVD factorisation, the fixed
relative singular-value truncation tolerance across floating-point precisions, and type-inference
behaviour in the sparse KKT branch—are documented with full reproducers and solver benchmarks in
[Verification: gauge rezoning and canonical transport](@ref remap-verification) and the
[Known issues](@ref verification-known-issues) appendix.

## [Open questions](@id remapping-open-questions)

- **Admissible generators.** Which admissible Hamiltonian generators ``h(x, p)`` reduce marker
  clustering most effectively within the [limit of equidistribution](@ref remap-limit)?
- **Folded sheets.** How should current-quantile matching partition ``f`` across the layers of a
  folded velocity–momentum sheet ([the fold](@ref velocity-momentum-fold))?
- **Several velocity dimensions.** While radial matching along rays holds in the continuum
  ([higher dimensions](@ref remapping-higher-dimensions)), discrete direction binning, its angular
  discretisation error, and admissible canonical generators in ``d > 1`` remain open.
- **Repeated remaps.** What is the long-time conservation behaviour under repeated state-dependent
  remaps, where the composite map breaks symplecticity ([two readings](@ref two-readings))?
- **Sparse 3d3v Schur solvers.** How many preconditioned conjugate-gradient iterations—or how much
  sparse Cholesky fill-in—does the ``27``-node-stencil Schur complement require on ``N_g^3`` nodes?
- **Extending the homotopy reach.** How far does replacing nodal energy constraints with a single
  global kinetic-energy constraint, or using density-matched targets, push the fold parameter
  ``\tau``?

## [Higher dimensions](@id remapping-higher-dimensions)

### Statements in ``d`` dimensions

Let ``x_a, v_a \in \mathbb{R}^d`` and ``p_a = m w_a v_a``. The presymplectic two-form
``\omega_N = \sum_a m (w_a \, \mathrm{d}x_a \wedge \mathrm{d}v_a + \mathrm{d}x_a \wedge v_a
\, \mathrm{d}w_a)`` (summed over spatial components) has gauge kernel spanned by
``w_a \partial_{w_a} - v_a \cdot \partial_{v_a}``. Because the proof of the
[factorisation lemma](@ref factorisation-lemma) depends only on ``(x, v, w) \mapsto (x, p)`` being
a submersion with connected fibres, both constructions extend directly to ``d`` dimensions.

**Gauge rezoning.**

1. The gauge step stretches every velocity vector along its ray, ``V_a = \lambda_a v_a`` and
   ``W_a = w_a / \lambda_a``: still one scalar ``\mu_a = \ln \lambda_a`` per marker. Every
   ``x_a``, every ``p_a``, and the vector grid current remain invariant for any ``\mu``.
2. Identity (3) of [exact properties](@ref remap-gauge) holds verbatim with
   ``\varphi(x, e^{\mu_a} v_a)``, and the order-``k`` grid moment constraint becomes the tensor
   ``c_i^{(k)} = \sum_a w_a S_i(x_a) \, v_a^{\otimes k} (e^{(k-1)\mu_a} - 1)``. Charge contributes
   ``1`` scalar per node, kinetic energy (the trace of ``k = 2``) ``1`` scalar, the full stress
   tensor ``d(d+1)/2`` scalars, and heat flux ``d`` scalars. With ``n_K`` scalar moments per node
   on tensor-product hat functions over ``N_g^d`` nodes, there are ``n_K N_g^d`` constraints.
3. Because each constraint sums single-marker functions of the scalar ``\mu_a``, first-order
   stationarity still decouples marker by marker and the Lagrangian Hessian stays diagonal,
   ``H_a = w_a [1/s^2 + \sum_k (k-1)^2 \, A_a^{(k)} \cdot v_a^{\otimes k} \, e^{(k-1)\mu_a}]``,
   with multipliers interpolated from the ``2^d`` corners of the cell containing ``x_a``. The
   second-order sufficient condition and fold mechanism hold unchanged.
4. The Schur complement ``S = \mathsf{G} \operatorname{diag}(H)^{-1} \mathsf{G}^\top`` couples
   only nodes sharing a cell—a ``3^d``-node stencil in blocks of size ``n_K``—and remains symmetric
   positive definite under the same conditions.
5. Because a gauge step scales speed without rotating direction, equispaced target speeds are
   assigned inside each group of spatial cell and angular direction bin (generalising the sign of
   ``v`` in 1D).

**Canonical transport and the ``d``-dimensional spherical Jacobian.** In ``2d`` phase-space
dimensions, a canonical transformation ``\psi`` such as the cotangent lift ``X = \varphi(x)``,
``P = D\varphi(x)^{-\top} p`` transports the canonical marker density to
``\tilde{n} = n \circ \psi^{-1}``. The subsequent gauge step preserves the unit ray direction
``\theta = P / |P| = V / |V| \in S^{d-1}``. Writing ``V = r \theta`` and ``P = \rho \theta`` with
radial momentum ``\rho = m W(X, r\theta) r`` and ``\partial_r(W r) > 0``, the velocity and momentum
volume elements in spherical coordinates are

```math
\mathrm{d}^d V = r^{d-1} \, \mathrm{d}r \, \mathrm{d}\theta , \qquad
\mathrm{d}^d P = \rho^{d-1} \, \mathrm{d}\rho \, \mathrm{d}\theta .
```

Along each fixed ray ``\theta``, ``\mathrm{d}\rho = m \, \partial_r(W r) \, \mathrm{d}r`` while the
angular element ``\mathrm{d}\theta`` is unchanged. Substituting ``\rho^{d-1} = (m W r)^{d-1}``
gives the change-of-variables volume factor directly:

```math
\mathrm{d}^d P
= \rho^{d-1} \, \mathrm{d}\rho \, \mathrm{d}\theta
= (m W r)^{d-1} \, m \, \partial_r (W r) \, \mathrm{d}r \, \mathrm{d}\theta
= m^d W^{d-1} \partial_r (W r) \, r^{d-1} \, \mathrm{d}r \, \mathrm{d}\theta
= m^d W^{d-1} \partial_r (W r) \, \mathrm{d}^d V .
```

The Jacobian determinant of ``V \mapsto P = m W V`` is therefore
``\det(\partial P / \partial V) = m^d W^{d-1} \partial_r (W r)``. Equating marker counts
``g'(X, V) \, \mathrm{d}^d V = \tilde{n}(X, P) \, \mathrm{d}^d P`` and multiplying both sides by
``W r = \rho / m`` yields
``f'(X, r\theta) \, r^d \, \mathrm{d}r = \frac{1}{m} \tilde{n}(X, \rho\theta) \, \rho^d \, \mathrm{d}\rho``.
Integrating from ``0`` to ``r`` along each ray gives the ``d``-dimensional matching identity:

```math
\int_0^r f'(X, r' \theta) \, r'^{\,d} \, \mathrm{d}r'
= \frac{1}{m} \int_0^{\rho(r)} \tilde{n}(X, \rho' \theta) \, \rho'^{\,d} \, \mathrm{d}\rho' .
```

For ``d = 1`` this reduces directly to the cumulative-current proposition of
[Canonical transport](@ref remap-transport). Hence ``f' = f`` if and only if the radial cumulative
current ``\int_0^r f \, r'^{\,d} \, \mathrm{d}r'`` matches the radial cumulative momentum at
``\rho = m W r`` for every ``X`` and ``\theta``. Consistent weights exist if and only if ``\psi``
preserves the *direction-resolved* current profile ``\int_0^\infty f(X, r\theta) \, r^d \, \mathrm{d}r``
for every ``X`` and ``\theta``; weights are unique for a given ``\psi``; and the limit of
equidistribution holds along each ray with ``\partial_r (f r) > 0`` replacing
``\partial_V (f V) > 0``. Automatic-differentiation checks of the determinant and radial identity
in ``d = 2`` and ``d = 3`` are recorded in [Verification](@ref remap-verification).

### Implementation in the package

Both constructions are implemented in 1D-1V on [`PeriodicGrid`](@ref ParticleRemapping.PeriodicGrid)
with linear hat shape functions; [`GaugeRezoningProblem`](@ref) and
`remap(::CurrentQuantileMatching, …)` reject multi-dimensional markers. For current-quantile
matching, the package provides both the closed-form [`SeparableMaxwellianTarget`](@ref) and the
general tabulated 1D-1V [`DensityTarget`](@ref). The ``d``-dimensional ray identity is verified
numerically in the continuum; discrete angular-bin matching for ``d > 1`` is not implemented.

### The cost in 3d3v

Operation and storage counts for one Newton step of gauge rezoning with ``N`` markers, ``N_g^d``
nodes, and ``n_K`` scalar moments per node:

| step | count |
|:--|:--|
| unknowns of the KKT system | ``N + n_K N_g^d`` |
| constraints, multipliers, size of the Schur complement | ``n_K N_g^d`` |
| ``c``, ``\nabla J``, ``H``, and non-zeros of ``\mathsf{G}`` | ``2^d n_K N`` |
| assembly of the Schur complement | ``4^d n_K^2 N`` products |
| non-zeros of the Schur complement | ``3^d n_K^2 N_g^d`` |
| dense LU factorisation (lower bound on dense SVD `pinv`) | ``\tfrac23 (n_K N_g^d)^3`` operations, ``8 (n_K N_g^d)^2`` bytes |
| one sparse matrix–vector product with ``S`` | ``2 \cdot 3^d n_K^2 N_g^d`` operations |
| primal step ``\Delta\mu`` | ``O(2^d n_K N)``, explicit per marker |

A full remap performs several Newton iterations per homotopy step (four or five in the
[eight-marker example](@ref remap-eight-example)) across at least ``1/\Delta\tau_0`` homotopy
steps. Verified against the package's 1D matrices and evaluated at ``d = 3``, ``N_g = 32`` nodes
per dimension, and ``N = 10^7`` markers ([Verification](@ref remap-verification)), charge plus
kinetic energy (``n_K = 2``) gives ``65536`` constraints, ``1.6 \times 10^8`` non-zeros in
``\mathsf{G}``, ``2.6 \times 10^9`` products for Schur assembly, ``3.5 \times 10^6`` non-zeros in
``S``, and ``7.1 \times 10^6`` operations per sparse product—whereas a dense LU factorisation would
cost ``1.9 \times 10^{14}`` operations and ``3.4 \times 10^{10}`` bytes (and ``8.0 \times 10^{15}``
operations if the full stress tensor ``n_K = 7`` is constrained).

For canonical transport, applying ``\psi`` costs one evaluation per marker (a ``d``-dimensional
cotangent lift integrates ``\varphi`` and ``D\varphi`` at ``O(d^3)`` per Runge–Kutta step).
Sorting markers per cell and direction bin costs ``O(N \log(N / (N_g^d n_\theta)))`` when balanced
across ``n_\theta`` direction bins and ``O(N \log N)`` in the worst case when all markers
concentrate into a single cell and direction bin, followed by one radial inverse evaluation per
marker.

### Obstacles and a route to 3d3v

- **Sparse Schur solve.** The package's dense Schur factorisation ([Verification](@ref remap-verification))
  cannot scale to 3d3v. Because ``S`` is sparse, symmetric, and positive definite with a
  ``27``-node stencil in ``n_K \times n_K`` blocks, a sparse Cholesky factorisation or
  preconditioned conjugate-gradient solver replaces the dense bottleneck.
- **Markers per group.** Equispaced targets require at least three markers per cell-and-direction
  group. With ``N = 10^7``, ``N_g = 32``, and the ``2^3 = 8`` velocity orthants, each group holds
  ``38`` markers on average.
- **Angular redistribution.** Gauge rezoning scales speeds along rays without rotating directions;
  filling an angular hole in ``v`` requires a canonical map, just as filling a hole across
  ``v = 0`` does in 1D.
- **Homotopy fold.** The curvature-vanishing fold mechanism is dimension-independent, and each
  additional constrained moment narrows the reachable ``\tau``
  ([examples](@ref remap-gauge-example)).
- **Discrete ray matching.** Extending current-quantile matching to ``d > 1`` requires angular
  direction bins, bin-averaged radial cumulative currents of ``\hat{f}``, and canonical maps that
  preserve the direction-resolved current profile.

A practical route to 3d3v gauge rezoning combines tensor-product hat functions on ``N_g^3`` nodes,
one scalar log-stretch per marker with a diagonal Hessian, and a sparse iterative or direct Schur
solver; for 3d3v canonical transport, it combines cotangent lifts via ``D\varphi^{-\top}``,
angular direction bins, and tabulated radial cumulative currents.
