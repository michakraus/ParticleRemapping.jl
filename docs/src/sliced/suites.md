# [Structural suites](@id sliced-suites)

```@meta
CurrentModule = ParticleRemapping.SlicedRedistribution
```

Four numerical suites verify the [symplecticity conditions](@ref symplecticity-conditions) and the
structural theorems of [the stages and their structure](@ref sliced-structure); suites 5a and 5b,
which evaluate phase-space redistribution on the checkerboard and the long-time electric-wave run,
appear on [hole filling](@ref sliced-holes) and
[long-time run: variants and repeated remaps](@ref sliced-long-time-page).

For any map ``F`` of the packed canonical state ``z = (x, p)``, the symplecticity defect is the
largest entrywise residual ``\max_{i,j} \lvert (\mathrm{D}F^\top \mathbb{J} \, \mathrm{D}F - \mathbb{J})_{ij} \rvert``
with canonical matrix ``\mathbb{J}`` ([`canonical_J`](@ref ParticleRemapping.canonical_J)), where
``\mathrm{D}F`` is evaluated to machine accuracy by ForwardDiff. Each suite pairs a passing
canonical map with negative controls that deliberately break one hypothesis of the theory. Every
threshold and control value is checked automatically in the
[verification ledger](@ref sliced-verification).

## [Suite 1: factorisation on the full state space](@id sliced-factorisation-suite)

[`factorisation_pullback_experiment`](@ref) tests the full-space and leaf symplecticity conditions
on eight random markers (``m = 1.35``). Each map acts on ``(x, v, w)`` and outputs
``(\bar{x}, \bar{p} = m \bar{w} \bar{v})``; the pullback of
``\sum_a \mathrm{d}\bar{x}_a \wedge \mathrm{d}\bar{p}_a`` is compared against ``\omega_N``:

| map | defect | threshold |
|:--|--:|:--|
| sliced lift of ``(x, p)``, weights ``\bar{w} \propto w (1 + 0.3 \cos\bar{x}\, e^{-v^2/4})``, ``\bar{v} = \bar{p}/(m\bar{w})`` | ``1.1 \times 10^{-15}`` | ``< 10^{-13}`` |
| the same with ``\bar{v} = \bar{p}/(m w)`` (no recoil, control) | ``0.507`` | ``> 10^{-1}`` |
| ``\bar{p} = p - w \sin x`` on the leaf ``\mathrm{d}w = 0`` | ``0`` | ``< 10^{-14}`` |
| ``\bar{p} = p - w \sin x`` across ``\mathrm{d}w`` (control) | ``0.974`` | ``> 10^{-1}`` |

The first row confirms the full-space [symplecticity condition](@ref symplecticity-conditions) even
when the new weights depend explicitly on ``v`` and ``w``, provided the velocity gauge recoil
``\bar{v} = \bar{p} / (m \bar{w})`` is applied. Dropping the recoil (row 2) breaks ``\omega_N`` by
``0.507``. Rows 3 and 4 illustrate the leaf distinction: a map whose canonical part reads ``w``
directly is symplectic on each constant-weight leaf ``\mathrm{d}w = 0``, but fails across leaves.

The animation follows the passing map of suite 1 from the initial markers through the sliced lift
at old weights to the reweighted state:

```@example sliced-suites
using ParticleRemapping, CairoMakie
set_theme!(remap_theme())
ex1 = factorisation_pullback_experiment()
animate_stages("sliced-suite-1.mp4", interpolate_stages(ex1.states))
nothing # hide
```

```@raw html
<video src="./sliced-suite-1.mp4" controls loop muted playsinline style="width:100%"></video>
```

## [Suite 2: pseudo-time flow](@id sliced-flow-suite)

[`pseudo_time_flow_experiment`](@ref) tests the pseudo-time flow condition on six markers
(``m = 1.1``). One implicit-midpoint step ``\Delta\tau = 0.12`` of the pairwise generator
``\mathcal{G}(x, p) = \frac{1}{4} \sum_{a,b} e^{-(x_a - x_b)^2/2} (p_a - p_b)^2`` (converged by 25
fixed-point sweeps) is followed by weight reweighting
``\bar{w}_a = w_a \exp(0.25 \, \Delta\tau \cos\bar{x}_a)``:

| velocities | defect | threshold |
|:--|--:|:--|
| ``\bar{v} = \bar{p}/(m\bar{w})`` (with recoil) | ``3.2 \times 10^{-15}`` | ``< 10^{-13}`` |
| ``\bar{v} = \bar{p}/(m w)`` (no recoil, control) | ``0.0306`` | ``> 10^{-2}`` |
| with recoil, 3 fixed-point sweeps only | ``0.0113`` | (not converged) |

The implicit midpoint method is symplectic for every smooth Hamiltonian
[HairerLubichWanner:2006](@cite) once its nonlinear stage equation is converged; stopping after 3
sweeps (row 3) leaves a measurable residual ``0.0113`` that the test catches immediately.

The animation follows the passing pseudo-time flow step from the initial markers through the flow
step at old weights to the reweighted state:

```@example sliced-suites
ex2 = pseudo_time_flow_experiment()
animate_stages("sliced-suite-2.mp4", interpolate_stages(ex2.states))
nothing # hide
```

```@raw html
<video src="./sliced-suite-2.mp4" controls loop muted playsinline style="width:100%"></video>
```

## [Suite 3: the autonomous map in one and two dimensions](@id sliced-autonomous-suite)

[`autonomous_map_experiment`](@ref) tests the full four-stage theorem
([the composed map](@ref sliced-composed-map)) in both 1D-1V and 2D-2V. In ``d = 1``, 16 random
markers on ``[-\pi, \pi) \times \mathbb{R}`` (``m = 1.25``) define a frozen plan with
``B_v = B_x = 4``, slot-only multipliers ``\mu_a \propto 0.25 + \exp(-v_j^2 / 2.5)``, and final
weights from a kernel density ratio smoothly clamped to ``w_{\mathrm{ref}} \mu_a e^{\pm 0.25}``.
In ``d = 2``, 12 random markers in 2D-2V undergo [`per_axis_sliced_lift`](@ref) with two fixed
index slices, one squeeze per axis using shared multipliers from ``\lvert v \rvert^2``, and weights
``\propto \mu (1 + 0.15 \cos(\bar{x}_1 + \bar{x}_2))``:

| case | value | threshold |
|:--|--:|:--|
| ``d = 1``: symplecticity defect | ``1.0 \times 10^{-14}`` | ``< 10^{-13}`` |
| ``d = 1``: total momentum error | ``1.1 \times 10^{-16}`` | ``< 10^{-15}`` |
| ``d = 1``: lifts without the cotangent parts (control) | ``0.760`` | ``> 10^{-1}`` |
| ``d = 1``: multipliers ``\mu \propto 0.3 + e^{-\hat{x}^2/4 - (\hat{p}/L_p)^2/2}`` (control) | ``10.8`` | ``> 10^{-2}`` |
| ``d = 2``: symplecticity defect | ``6.7 \times 10^{-16}`` | ``< 10^{-13}`` |
| ``d = 2``: momentum error (largest component) | ``5.6 \times 10^{-17}`` | ``< 10^{-15}`` |

The first control drops ``(\nabla^2 S)^{-1}``, moving coordinates without the conjugate recoil.
The second control makes ``\mu`` depend smoothly on the lifted state ``(\hat{x}, \hat{p})``; the
squeeze is then no longer the constant-matrix linear cotangent lift of the
[weight-squeeze proposition](@ref sliced-squeeze-structure), violating symplecticity by ``10.8``.

The animation follows the one-dimensional autonomous map through the sliced lifts, the weight
squeeze, and the final reweighting:

```@example sliced-suites
ex3 = autonomous_map_experiment()
animate_stages("sliced-suite-3.mp4", interpolate_stages(ex3.states))
nothing # hide
```

```@raw html
<video src="./sliced-suite-3.mp4" controls loop muted playsinline style="width:100%"></video>
```

## [Suite 4: composition with a later flow step](@id sliced-composition-suite)

[`composition_defect_experiment`](@ref) tests the
[composition-defect proposition](@ref sliced-composition-defect) on two markers (``m = 1.4``): the
canonical shear ``\bar{p}_a = p_a - \cos x_a`` paired with state-dependent weights
``\bar{w} = (1 + 0.4 \bar{x}_1^2 + 0.2 \bar{p}_2, \ 1.2 + 0.3 \bar{x}_2 \bar{p}_1)``, followed by
free streaming for ``t = 0.7`` at frozen ``\bar{w}``:

| quantity | value | threshold |
|:--|--:|:--|
| defect of the composition | ``0.0357`` | ``> 10^{-2}`` |
| distance to ``-\sum_a \mathrm{d}A_a \wedge \mathrm{d}\bar{w}_a`` | ``1.1 \times 10^{-16}`` | ``< 10^{-14}`` |
| defect with constant weights | ``4.3 \times 10^{-17}`` | ``< 10^{-15}`` |
| extended flow, ``\dot{\theta} = -\partial H/\partial\bar{w}`` | ``1.7 \times 10^{-16}`` | ``< 10^{-14}`` |
| extended flow, ``\dot{\theta} = +\partial H/\partial\bar{w}`` (control) | ``0.781`` | ``> 10^{-1}`` |

The measured defect ``0.0357`` matches the closed-form identity
``-\sum_a \mathrm{d}A_a \wedge \mathrm{d}\bar{w}_a`` with
``A_a = -t \, \bar{p}_a^2 / (2 m \bar{w}_a^2)`` to ``1.1 \times 10^{-16}``, vanishes to round-off
when weights are constant, and confirms that the extended flow is canonical only with the sign
``\dot{\theta}_a = -\partial H / \partial \bar{w}_a``.

The animation follows the composed map of suite 4 from the initial markers through the shear with
state-dependent weights to the free-flow step:

```@example sliced-suites
ex4 = composition_defect_experiment()
animate_stages("sliced-suite-4.mp4", interpolate_stages(ex4.states))
nothing # hide
```

```@raw html
<video src="./sliced-suite-4.mp4" controls loop muted playsinline style="width:100%"></video>
```
