# [Hamiltonian particle projection](@id projection-index)

By the [factorisation lemma](@ref factorisation-lemma), every symplectic redistribution of weighted
markers factors into a canonical map ``\psi`` on ``(x, p)`` followed by a
[gauge step](@ref gauge-step) that assigns new weights at fixed positions and momenta. This chapter
develops **Hamiltonian particle projection**, which builds ``\psi`` as the flow ``R_\theta`` of a
parametrised, weight-dependent ensemble Hamiltonian — either a composition of explicit kicks and
drifts or a sequence of non-separable implicit-midpoint stages — fitted by nonlinear least squares
to target points from a density-interpolation flow. The final gauge step then assigns target
weights from a projected density, a charge-conserving relative-entropy minimiser, or a dynamical
low-rank Vlasov solver.

For every fixed parameter vector ``\theta``, the resulting map preserves the canonical symplectic
form ``\omega`` exactly and conserves total canonical momentum ``P`` and total weight ``W`` to
round-off; the charge-conserving variant also preserves the discrete grid charge exactly. Density
consistency (R3) and phase-space equidistribution (R4) hold up to the least-squares fit residual
and the resolution of the density approximation ([properties](@ref projection-properties)).

Four structural results from [Symplectic redistribution](@ref obstructions) dictate every design
choice in this chapter:

- **The gauge step.** Changing weights at fixed ``(x, p)`` acts as the identity on canonical
  coordinates ([gauge step](@ref gauge-step)). All symplectic motion therefore lives in ``R_\theta``
  at the old weights, while the new weights enter only in the final
  [reweighting](@ref projection-final-reweighting).
- **One map for all markers.** Any weight-independent Hamiltonian advances all markers by one
  volume-preserving diffeomorphism ([one map for all markers](@ref one-map-for-all-markers)), so
  [holes persist](@ref holes-persist). The stage Hamiltonians therefore depend explicitly on
  marker weights through cubic B-splines in ``\ln w``.
- **Weight-dependent compressibility.** A weight-dependent Hamiltonian compresses the marker
  density at the rate of the [compressibility bracket](@ref weight-dependent-hamiltonians)
  ``\{W, \partial_w \Psi\}``, which vanishes wherever the old weights are spatially and
  velocity-uniform. In ``(x, v)``, the [stage Jacobians](@ref projection-stage-jacobians) reveal a
  further restriction of separable kicks and drifts: wherever ``\partial_x W = 0`` and ``W`` is
  even in ``v``, a kick that compresses markers at ``+v`` expands them at ``-v``.
  [Non-separable stages](@ref projection-nonseparable) break this ``\pm v`` coupling.
- **The velocity–momentum fold.** Solving the implicit equation ``w' = c f_h(x', p' / (m w'))``
  at fixed ``(x', p')`` admits two roots below a critical momentum ``p_{\max}`` and none above it
  ([the velocity–momentum fold](@ref velocity-momentum-fold)). Hamiltonian particle projection
  avoids the fold altogether by prescribing ``w'_a`` at the target point and recovering
  ``v'_a = p'_a / (m w'_a)`` explicitly.

Because the least-squares fit chooses ``\theta`` from the incoming markers, symplecticity holds at
each frozen ``\theta`` in the sense of
[parameters that depend on the state](@ref state-dependent-parameters). For an alternative that
couples markers through a pairwise Hamiltonian instead of weight dependence, see
[Spline-projection redistribution](@ref redistribution-overview).

## Notation for this chapter

Consistent with the [Foundations notation](@ref notation), we index markers by
``a = 1, \dots, N`` with positions ``x_a \in \mathbb{T}^d = \mathbb{R}^d / L \mathbb{Z}^d``,
velocities ``v_a \in [-V, V]^d`` inside the phase-space box
``\Omega = \mathbb{T}^d \times [-V, V]^d``, positive weights ``w_a > 0``, and canonical momenta
``p_a = m w_a v_a``. We write ``y_a = (x_a, v_a)`` for a point in ``(x, v)`` and
``z = (z_1, \dots, z_N) \in \mathcal{Z}`` with ``z_a = (x_a, p_a)`` for the ensemble canonical
state. Uniform equidistribution has marker density ``\bar{g} = N / |\Omega|`` and consistent
weights ``w_a = c \, f(y_a)`` with ``c = |\Omega| / N`` ([requirements](@ref requirements)). Across
the four steps of the remap, we denote:

- ``y^*_a = (x^*_a, v^*_a)``, ``w^*_a``, and ``p^*_a = m w^*_a v^*_a``: target points, target
  weights, and target momenta from the density-interpolation flow;
- ``(x^S_a, p^S_a)``: lifted canonical image of marker ``a`` after the ``S``-stage canonical map
  ``R_\theta`` at the old weights ``w_a``;
- ``(x'_a, p'_a, w'_a)`` with ``v'_a = p'_a / (m w'_a)``: final markers after periodic wrapping
  and the gauge step.

All propositions hold in general dimension ``d``; the package implements the stages in arbitrary
``d`` and the full algorithm for ``d = 1``.

## The algorithm step by step

The interactive player and panels below trace the four steps on the 144 markers of the two-wave
electric-field run at ``T = 5``, shifted onto ``[0, 2\pi)``
([`wave_example`](@ref ParticleRemapping.wave_example)`()`, the case `W(144, 5)` of the
[standard test set](@ref standard-test-set) and of *One example, every method*), remapped by a
two-stage kick–drift map on ``16 \times 17`` hat functions
([`algorithm_svg`](@ref ParticleRemapping.algorithm_svg)). Markers are coloured and sized by
weight; open circles mark target points.

1. **Project.** Deposit the represented density ``f_h`` and the marker density ``g_h`` onto a
   non-negative B-spline (hat) basis (panel 1; dashed lines show the hat grid).
2. **Targets.** Integrate the Moser density-interpolation flow from ``g_h`` to the target marker
   density ``g^*_h`` to obtain ``y^*_a``, ``w^*_a``, and ``p^*_a = m w^*_a v^*_a`` (panel 2; arrows
   join each marker to its target). Here the target marker density is ``g^*_h \propto f_h^{1/4}``
   (`target_exponent = 0.25`), the standard-benchmark setting that concentrates more targets where
   ``f_h`` is large while keeping the consistent weights ``w^*_a \propto f(y^*_a) / g^*_h(y^*_a)``.
3. **Fit and map.** Fit ``\theta`` by regularised Gauss–Newton so that ``R_\theta`` moves each
   marker close to its target, then apply ``R_\theta`` at the old weights: each kick shifts only
   ``v`` and each drift shifts only ``x`` (panels 3–6). Because the stage Hamiltonians depend on
   ``\ln w``, markers of different weights follow different trajectories.
4. **Reweight.** Apply the gauge step at fixed ``(x, p)``, setting
   ``(x'_a, p'_a, w'_a) = (x^S_a \bmod L, p^S_a, w^*_a)`` — or replacing ``w^*_a`` by the
   charge-conserving weights (panel 7).

```@example projection-steps
using ParticleRemapping
steps = algorithm_svg(:projection)
write_algorithm_player(".", steps) # hide
nothing # hide
```

```@raw html
<script setup>
import projection from './algorithm-projection.json'
</script>
```

The player steps through the stages automatically; use its controls to pause or step manually:

```@raw html
<AlgorithmPlayer :player="projection" />
```

```@example projection-steps
steps.panels
```

See [Algorithm](@ref projection-algorithm) for the complete step-by-step listing.

## [Example](@id projection-example)

We start with a well-behaved baseline before examining a failure mode. The markers are the 144
particles from the two-wave electric-field run at ``T = 5``, shifted onto ``[0, 2\pi)``
([`wave_example`](@ref ParticleRemapping.wave_example), corresponding to case `W(144, 5)` of the
[standard test set](@ref standard-test-set) and
[One example, every method](@ref basic-projection)). A two-stage kick–drift map
([`KickDriftRemap`](@ref ParticleRemapping.Projection.KickDriftRemap)) remaps them using
``16 \times 17`` bilinear hat functions toward ``g^*_h \propto f_h^{1/4}``
(`target_exponent = 0.25`). Supplying the exact density sets consistent target weights
``c f / g^*_h`` so that the diagnostic isolates the canonical map and gauge step from projection
error. The Gauss–Newton fit runs to its budget of ``20`` iterations (`MAXITERS`). The same setup
generates `projection-remap.pdf`, `projection-stages.pdf`, and `projection-stages.mp4` in
`scripts/projection/make_figures.jl`.

```@example projection-index
using ParticleRemapping, CairoMakie, Random
Random.seed!(20261119)
ex = wave_example()
method = KickDriftRemap(; L = ex.L, V = ex.V, projection = HatProjection(16, 17), maxit = 20,
    density = (xs, vs) -> ex.density.(xs, vs), target_exponent = 0.25)
result = remap(method, ex.markers)
(; N = ex.N, objective_ratio = result.info.objective_ratio, code = result.info.status.code,
    iterations = result.info.iterations, momentum_change = result.info.momentum_change,
    weight_change = result.info.weight_change)
```

Markers before and after the remap, coloured and sized by weight, with target points as open
circles:

```@example projection-index
targets = (result.info.targets.x, result.info.targets.v)
plot_remap(ex.markers, result.markers; titles = ("(a) before", "(b) after the remap"),
    targets, period = (0, 2π))
```

Stage-by-stage evolution ([`remap_states`](@ref ParticleRemapping.remap_states)): markers after
each kick and drift at the old weights (velocities ``p / (m w)``) and after the gauge step to the
target weights (open circles in the final panel). Each kick moves markers vertically in ``v``, each
drift moves them horizontally in ``x``, and the gauge step keeps ``(x, p)`` fixed while rescaling
velocities by ``w / w^*``. The plotting window is the velocity box ``|v| \leq 3``.

```@example projection-index
states = remap_states(method, ex.markers, result)
plot_stages(states; columns = 3, period = (0, 2π), window = (0, 2π, -ex.V, ex.V),
    targets, target_panels = [length(states)])
```

The continuous animation scales each stage's parameters from ``0`` to their fitted values in
sequence and ends with the gauge step ([`remap_frames`](@ref ParticleRemapping.remap_frames)):

```@example projection-index
animate_stages("projection-stages.mp4", remap_frames(method, ex.markers, result);
    period = (0, 2π))
nothing # hide
```

```@raw html
<video src="./projection-stages.mp4" controls loop muted playsinline style="width:100%"></video>
```

Finally, [`conservation_report`](@ref ParticleRemapping.conservation_report) measures changes in
total weight, total momentum, kinetic energy, and grid moments on 12 periodic linear shape
functions:

```@example projection-index
conservation_report(ex.markers, result.markers; grid = PeriodicGrid(2π, 12))
```

Total weight and total momentum are conserved to round-off. The fit ends with `MAXITERS` after
``20`` iterations at ``F / F_0 =`` ``0.0596``. Kinetic energy changes by ``0.0742`` from its
initial value ``0.577`` because the canonical stages displace markers and the gauge step alters
weights at fixed momentum. After the remap, ``0`` of the 144 markers lie outside ``|v| \leq 3``,
with maximum speed ``2.37`` (`scripts/projection/example.jl`). To preserve the discrete grid charge
as well, attach [charge-conserving reweighting](@ref projection-charge).

## [A second example: clustered markers](@id projection-clustered-example)

To see how the gauge step can amplify fit errors when target weights become very small, we next
remap the heavily clustered ensemble from
[`clustered_example`](@ref ParticleRemapping.clustered_example): 576 markers (a ``24 \times 24``
lattice, mass ``m = 1.5``) evolved by 60 leapfrog steps of length ``0.05`` in the static force
``1.4 \sin(x - 0.5) + 0.8 \sin 2x`` inside ``[0, 2\pi) \times [-3.5, 3.5]``, paired with the exact
pushed-forward density ``f_0 \circ \Phi^{-1}``. Here we use ``12 \times 13`` hat functions, uniform
targets (`target_exponent = 0`), ``n_\xi = 16, n_v = 20, n_w = 8``, and 20 Gauss–Newton iterations:

```@example projection-index
cl = clustered_example()
method2 = KickDriftRemap(; L = cl.L, V = cl.V, projection = HatProjection(12, 13),
    nξ = 16, nv = 20, nw = 8, maxit = 20, density = (xs, vs) -> cl.density.(xs, vs))
r2 = remap(method2, cl.markers)
targets2 = (r2.info.targets.x, r2.info.targets.v)
plot_remap(cl.markers, r2.markers;
    titles = ("(a) before: clustered markers", "(b) after the remap"),
    targets = targets2, period = (0, cl.L))
```

```@example projection-index
animate_stages("projection-clustered.mp4", remap_frames(method2, cl.markers, r2);
    period = (0, cl.L))
nothing # hide
```

```@raw html
<video src="./projection-clustered.mp4" controls loop muted playsinline style="width:100%"></video>
```

Across the baseline run and perturbed runs (`scripts/projection/example.jl`; full perturbation
details live in [Verification](@ref projection-verification)), ``201``–``224`` of the 576 markers
exit ``|v| \leq 3.5``, reaching speeds up to ``120``–``180`` while carrying ``0.090``–``0.11`` of
the total weight.

The mechanism is purely kinematic. With uniform targets (`target_exponent = 0`), the
density-interpolation flow spreads markers across the entire box ``[0, 2\pi) \times [-3.5, 3.5]``,
so tail targets receive weights down to ``2.9 \cdot 10^{-6}`` with a median of
``1.2 \cdot 10^{-4}``–``1.4 \cdot 10^{-4}`` among escaped markers, compared with a pre-remap mean
weight of ``1.7 \cdot 10^{-3}``. Because the gauge step sets ``v'_a = p'_a / (m w^*_a)``, any
residual momentum mismatch ``p^S_a - p^*_a`` from the fit is divided by ``m w^*_a`` and magnified
into an extreme velocity (tracked under [known issues](@ref projection-known-issues) and in the
[known-issues appendix](@ref verification-known-issues)). Without the exact density, the lumped
projection on ``12 \times 13`` hats vanishes at empty tail cells and `remap` throws a `DomainError`.
This failure mode motivates the power-law target density ``g^*_h \propto f_h^a`` derived in
[Construction](@ref projection-targets).

## The pages of this chapter

- [Construction](@ref projection-construction): lumped hat projection, Moser density-interpolation
  flow, consistent power-law target weights, kick–drift Hamiltonians with centroid shift, B-spline
  parametrisation, stage Jacobians, Gauss–Newton / dogleg fitting, and the final gauge step.
- [Non-separable stages](@ref projection-nonseparable): implicit-midpoint stages in ``(x, p)``
  together, breaking the ``\pm v`` coupling, and linearised tangent sensitivities.
- [Charge-conserving reweighting](@ref projection-charge): exponential tilting as the unique
  Kullback–Leibler ``I``-projection preserving discrete grid charge.
- [Target weights from a dynamical low-rank density](@ref projection-lowrank): tangent-space BUG
  integration of the Vlasov equation for tail-accurate target weights.
- [Algorithm](@ref projection-algorithm): the full pipeline in order, lumped-projection runs, and
  stage visualisations.
- [Numerical experiments](@ref projection-experiments): standard checkerboard, long-run, and
  repeated-remap benchmarks.
- [Structural statements](@ref projection-checks): quantitative summary of every theoretical
  identity and its must-fail control.
- [Hole filling](@ref projection-hole-filling): the five-parametrisation hole-filling study,
  mirror-symmetric saddle analysis, and low-rank target weights after a characteristic push.
- [Properties, limitations and higher dimensions](@ref projection-limitations-page): invariants,
  limitations, open questions, and ``3\text{D}3\text{V}`` scaling.
- [Library: Projection](@ref projection-library): complete API reference for the module.

## The code

`ParticleRemapping.Projection` implements the stages in arbitrary dimension ``d`` and the full
algorithm in ``d = 1`` behind three method types for [`remap`](@ref ParticleRemapping.remap),
[`remap_states`](@ref ParticleRemapping.remap_states), and (for the first two)
[`remap_frames`](@ref ParticleRemapping.remap_frames):

- [`KickDriftRemap`](@ref ParticleRemapping.Projection.KickDriftRemap): separable kick–drift stages
  with centroid shift;
- [`NonSeparableRemap`](@ref ParticleRemapping.Projection.NonSeparableRemap): non-separable
  implicit-midpoint stages;
- [`ChargeConservingReweighting`](@ref ParticleRemapping.Projection.ChargeConservingReweighting):
  standalone or attached charge-conserving gauge step.

The chapter's worked examples and benchmark drivers are
[`wave_example`](@ref ParticleRemapping.wave_example),
[`clustered_example`](@ref ParticleRemapping.clustered_example),
[`hole_filling_experiment`](@ref ParticleRemapping.Projection.hole_filling_experiment),
[`dlra_weights_experiment`](@ref ParticleRemapping.Projection.dlra_weights_experiment), and
[`experiment_remap`](@ref ParticleRemapping.Projection.experiment_remap). For the complete list of
reproducibility scripts, automated tests, and audit entries, see
[Verification](@ref projection-verification).
