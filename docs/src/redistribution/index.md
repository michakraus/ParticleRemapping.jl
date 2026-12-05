# [Spline-projection redistribution](@id redistribution-overview)

```@meta
CurrentModule = ParticleRemapping.Redistribution
```

In this chapter the canonical map ``\psi`` is one symplectic step of a translation- and
permutation-invariant ensemble Hamiltonian ``H_\theta(x, p)`` that couples the markers in pairs.
The Hamiltonian is a linear combination of tensor-product B-splines in the relative positions
``x_a - x_b`` and the scaled momenta ``p_a / p_{\mathrm{scale}}``. Because ``H_\theta`` is
invariant under rigid spatial translations and marker permutations, every symplectic step conserves
the total momentum ``P = \sum_{a=1}^N p_a`` identically. Because ``H_\theta`` is linear in
``\theta``, choosing the parameters so that one implicit midpoint or symplectic Euler step sends
``(x, p)`` onto relaxed targets ``(\bar{x}, \bar{p})`` reduces to a single linear system. The
target weights ``\bar{w}_a`` come from a positive phase-space B-spline projection corrected by
Karush–Kuhn–Tucker (KKT) conditions so that discrete total mass and discrete total momentum match
the incoming ensemble exactly. By the [factorisation lemma](@ref factorisation-lemma), the
symplectic step followed by this [gauge step](@ref gauge-step) preserves the presymplectic form
``\omega_N`` identically for frozen parameters while conserving ``P`` and ``\sum_a w_a``.

It is important to separate two distinct structural obstructions established in
[Symplectic redistribution](@ref obstructions):

- **Mean-field Liouville persistence still holds in ``(x, p)``.** As proved in
  [uncoupled maps](@ref uncoupled-maps) and [one map for all markers](@ref one-map-for-all-markers),
  even symmetric pairwise Hamiltonians are mean-field Hamiltonians: at fixed parameters ``\theta``,
  each marker evolves under the same frozen single-marker Hamiltonian induced by the empirical
  stage measure, so the canonical step still obeys Liouville hole persistence in ``(x, p)``.
- **Pairwise coupling breaks translation-invariant decoupling.** An uncoupled
  translation-invariant Hamiltonian ``\sum_a h(x_a, p_a)`` forces ``\nabla_x h \equiv 0`` and
  cannot change any individual momentum ``p_a`` ([obstructions](@ref rd-obstructions)). Coupling
  markers through ``x_a - x_b`` breaks this decoupling and allows non-trivial momentum exchange
  while conserving ``P = \sum_a p_a``.
- **Hole filling in ``(x, v)`` comes from the gauge step and stretching.** Changing marker weights
  non-uniformly through the KKT spline weight step (the [gauge step](@ref gauge-step) at fixed
  ``(x, p)``) alters ``(x, v)``-volumes, while the symplectic step stretches and reshapes phase
  space. Because the weights depend on the projected density at the targets, the
  [velocity–momentum fold](@ref velocity-momentum-fold) prevents prescribing ``\bar{p}_a`` and
  solving backward for ``\bar{v}_a``; the construction therefore prescribes ``(\bar{x}_a, \bar{v}_a)``
  and evaluates ``\bar{w}_a`` and ``\bar{p}_a = m \bar{w}_a \bar{v}_a`` forward.

Because ``\theta`` is computed from the incoming ensemble, the map is symplectic in the open-loop
sense (for frozen parameters) of [two readings of symplecticity](@ref two-readings); the
[closed-loop identity](@ref closed-loop-identity) quantifies the exact defect when ``\theta =
\Theta(z)`` varies with ``z``, and the [variational closure](@ref variational-closure) shows when
a closed loop remains symplectic. Compared with [Hamiltonian particle projection](@ref projection-index),
the Hamiltonian here is independent of the weights and its parameters solve a linear system rather
than a nonlinear least-squares fit. Compared with [sliced redistribution](@ref sliced-overview),
which couples markers through an explicit quantile-based map without parameters, this chapter uses
an implicit Hamiltonian step in ``(x, p)``.

### Notation

Throughout this chapter, ``N`` markers have positions ``x_a`` (also written ``q_a`` in canonical
pairs) on the periodic torus ``\Omega_x = \mathbb{T}^d``, velocities ``v_a`` in the velocity box
``\Omega_v = [-V_{\max}, V_{\max}]^d``, positive weights ``w_a > 0``, mass ``m > 0``, and
canonical momenta ``p_a = m w_a v_a`` under the projection map ``\Pi(x, v, w) = (x, m w v)``. The
packed canonical state is ``z = (x, p) \in \mathbb{R}^{2 N d}``, bars denote targets and
redistributed states ``(\bar{x}_a, \bar{v}_a, \bar{w}_a)`` with ``\bar{p}_a = m \bar{w}_a
\bar{v}_a``, and hats ``(\hat{x}, \hat{p})`` denote the end point of a forward step that reaches
the targets only approximately. The parameter vector ``\theta \in \mathbb{R}^{N_\theta}`` enters
``H_\theta`` linearly, and ``p_{\mathrm{scale}}`` normalises the momentum spline basis. All
mathematical propositions are stated in ``d`` dimensions; the package implements ``d = 1``.

## The algorithm step by step

The schematic and interactive player below trace the five steps on the 16 clustered markers of
[`redistribution_example`](@ref) ([`algorithm_svg`](@ref ParticleRemapping.algorithm_svg)). Markers
are coloured and sized by weight, and open circles mark the relaxed targets.

1. **Project.** Deposit the markers onto a tensor-product B-spline basis on
   ``\Omega = \Omega_x \times \Omega_v``, periodic in ``x`` and clamped in ``v``, via the strictly
   positive lumped-mass projection (panel 1; dashed lines show the spline knots).
2. **Relax.** Advance ``(x_a, v_a)`` by a few damped steps of repulsive gradient relaxation inside
   a soft velocity wall to obtain approximately equidistributed targets ``(\bar{x}_a, \bar{v}_a)``
   (panel 2; arrows connect each marker to its target).
3. **Weigh.** Evaluate the relative-``L^2`` KKT spline projection at the targets using local
   number-density volumes ``\Delta\bar{\Omega}_a`` to obtain positive weights
   ``\bar{w}_a = \Delta\bar{\Omega}_a f_h^{\mathrm{KKT}}(\bar{x}_a, \bar{v}_a)`` that conserve
   discrete mass and momentum exactly (panel 3).
4. **Step.** Solve the scaled linear system ``(S G)\theta = S(\bar{z} - z)`` for the parameters of
   a pairwise spline Hamiltonian and take one symplectic step (implicit midpoint or symplectic
   Euler) from ``(x, p)`` to ``(\bar{x}, \bar{p})`` at fixed weights (panel 4; markers match the
   targets in ``(x, p)``, not yet in ``(x, v)``).
5. **Gauge step.** Assign the target weights ``\bar{w}_a`` at fixed canonical coordinates
   ``(\bar{x}, \bar{p})`` so that ``\bar{v}_a = \bar{p}_a / (m \bar{w}_a)`` moves onto the
   targets in ``(x, v)`` (panel 5).

```@example rd-steps
using ParticleRemapping
steps = algorithm_svg(:spline)
write_algorithm_player(".", steps) # hide
nothing # hide
```

```@raw html
<script setup>
import spline from './algorithm-spline.json'
</script>
```

The player steps through stages 1, 2, 4, and 5 automatically (stage 3 updates only the target
weights without moving markers); use the controls to pause or step manually:

```@raw html
<AlgorithmPlayer :player="spline" />
```

```@example rd-steps
steps.panels
```

See the [Algorithm](@ref rd-algorithm) page for complete equations and parameter defaults.

## Example

The reference test case is [`redistribution_example`](@ref): ``4 \times 4`` markers initialised at
the cell centres of a uniform lattice on ``[0, 2\pi) \times [-2.4, 2.4]``, weighted by
``w_a = \Delta x \Delta v \, f_0(x_a, v_a)`` with
``f_0(x, v) = (1 + 0.45 \cos x) e^{-v^2 / 2} / (2\pi \sqrt{2\pi})`` and mass ``m = 1.5``, then
clustered by 60 leapfrog steps (``\Delta t = 0.05``) in the static force
``1.4 \sin(x - 0.5) + 0.8 \sin(2x)``. Calling [`SplineRedistribution`](@ref) with its defaults
redistributes the ensemble in one implicit midpoint step. For the corresponding run on the standard
wave benchmark at 16 markers — the largest ladder size on which the construction passes — see
[One example, every method](@ref basic-spline).

```@example rd-index
using ParticleRemapping, CairoMakie
set_theme!(remap_theme())
ex = redistribution_example()
method = SplineRedistribution()
res = remap(method, ex.markers)
targets = (res.info.targets_x, res.info.targets_v)
plot_remap(ex.markers, res.markers; targets = targets, period = (0, ex.Lx),
    titles = ("(a) before: clustered markers", "(b) after: redistributed markers"))
```

Inspecting the intermediate states ([`remap_states`](@ref ParticleRemapping.remap_states))
separates the canonical step from the gauge step: after the implicit midpoint step at old weights,
``v_a = \bar{p}_a / (m w_a)`` does not yet lie on the target velocities, whereas the gauge step
restores ``\bar{v}_a = \bar{p}_a / (m \bar{w}_a)`` at fixed ``(\bar{x}_a, \bar{p}_a)``.

```@example rd-index
plot_stages(remap_states(method, ex.markers, res); targets = targets, period = (0, ex.Lx))
```

Following the implicit midpoint flow along artificial pseudo-time ``\Psi^{\theta}_{s\tau}(z)`` for
``s \in [0, 1]`` ([`pseudotime_path`](@ref)) and then applying the gauge step
([`remap_frames`](@ref ParticleRemapping.remap_frames)) animates the complete transformation:

```@example rd-index
animate_stages("redistribution-stages.mp4", remap_frames(method, ex.markers, res);
    targets = targets, period = (0, ex.Lx))
nothing # hide
```

```@raw html
<video src="./redistribution-stages.mp4" controls loop muted playsinline style="width:100%"></video>
```

Finally, [`conservation_report`](@ref ParticleRemapping.conservation_report) confirms exact total
weight and total momentum conservation alongside the scaled target residual:

```@example rd-index
(conservation_report(ex.markers, res.markers)..., target_error = res.info.target_error)
```

Total weight and total momentum are conserved to floating-point round-off. Kinetic energy is not
constrained by the KKT projection and shifts by ``0.1323`` out of ``1.0812``. The
[verification set-up](@ref rd-setup) examines this example, substeps, and relaxation scaling in
detail; [hole filling](@ref rd-holes) analyses a larger hole-filling case where the single-step
Newton solve fails to converge.

## The pages of this chapter

- [Positive, moment-compatible spline projection](@ref rd-projection): why the Galerkin ``L^2``
  spline projection loses positivity, how Marsden's identity and Greville abscissae guarantee
  moment reproduction, and how the relative-``L^2`` weighted KKT projection yields positive,
  moment-compatible target weights.
- [Symmetric ensemble Hamiltonians](@ref rd-hamiltonians): why uncoupled Hamiltonians and
  mean-force subtraction fail, and how pairwise periodic-spline, collective ``O(N)``
  Fourier-moment, and centroid-frame Hamiltonians enforce translation and permutation symmetry.
- [Symplectic step and parameter solver](@ref rd-solver): linearity of the inverse parameter
  problem on the zero-net-momentum subspace ``\mathcal{M}_0``, Banach contraction of the
  implicit-midpoint fixed-point operator ``T`` in the spectral norm, Cayley-transform
  symplecticity, substeps, caustics, and the coarse-basis regime.
- [Closed loops](@ref rd-closed-loop): the closed-loop symplecticity defect for state-dependent
  parameters, the fixed-grid obstruction, repulsive cotangent-lift modes, and variational closure.
- [Algorithm](@ref rd-algorithm): full step-by-step equations and parameter defaults of
  [`SplineRedistribution`](@ref).
- [Numerical experiments](@ref rd-experiments): results on the standard benchmark suite.
- [The verification set-up](@ref rd-setup): detailed breakdown of the 16-marker example, scheme
  and substep comparisons, and relaxation failure when the marker count increases.
- [Hole filling](@ref rd-holes): single-step caustic and non-convergence on the 244-marker
  elliptic-hole lattice.
- [Properties, limitations and higher dimensions](@ref rd-limitations-page): summary of conserved
  quantities, structural limitations, open questions, and 3D-3V complexity analysis.
- [Library: Redistribution](@ref rd-library): API reference for `ParticleRemapping.Redistribution`.

## The code

`ParticleRemapping.Redistribution` implements the method in 1D-1V on ``[0, 2\pi) \times
[-3.5, 3.5]`` by default. [`SplineRedistribution`](@ref) implements
[`remap`](@ref ParticleRemapping.remap), [`remap_states`](@ref ParticleRemapping.remap_states),
and [`remap_frames`](@ref ParticleRemapping.remap_frames). Every building block is exported:
[`l2_spline_projection`](@ref), [`lumped_spline_projection`](@ref),
[`kkt_spline_projection`](@ref), [`kkt_redistribution_weights`](@ref),
[`declustering_relaxation`](@ref), [`PairwiseSplineHamiltonian`](@ref),
[`FourierMomentHamiltonian`](@ref), [`CentroidFrameHamiltonian`](@ref),
[`solve_redistribution_parameters`](@ref), [`forward_redistribution_step`](@ref),
[`redistribution_substeps`](@ref), and [`closed_loop_defect`](@ref). Reproducibility scripts,
verification bounds, and tracked implementation issues are consolidated in
[Verification: spline-projection redistribution](@ref rd-verification) and
[Known issues](@ref verification-known-issues).
