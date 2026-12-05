# [Sliced redistribution](@id sliced-overview)

```@meta
CurrentModule = ParticleRemapping.SlicedRedistribution
```

Sliced redistribution moves clustered markers back towards a uniform cover of a phase-space box
``[-L_x, L_x) \times [-V_{\max}, V_{\max}]`` through an **explicit** composition of symplectic
maps, without solving a nonlinear parameter-fitting problem. Its canonical map ``\psi`` on
``(x, p)`` composes two sliced quantile cotangent lifts with a linear momentum-conserving weight
squeeze; a final [gauge step](@ref gauge-step) sets the output weights
``\bar{w}_a = w_{\mathrm{ref}} \mu_a``, where ``w_{\mathrm{ref}} = \frac{1}{N}\sum_{a=1}^{N} w_a``
is the mean weight and ``\mu_a > 0`` are the squeeze multipliers.

The construction draws directly on optimal transport. In one dimension, the quadratic-cost optimal
transport map between two distributions is the monotone quantile rearrangement, which is the
gradient of a convex potential [Brenier:1991, Villani:2009](@cite). In two or more dimensions, a
**Knothe–Rosenblatt rearrangement** factors multivariate transport into a triangular sequence of
one-dimensional conditional quantile maps [Rosenblatt:1952, Knothe:1957, Villani:2009](@cite):
first transport ``x`` conditionally on ``v``, then transport ``p`` conditionally on ``x``. Because
each one-dimensional lift couples all markers within a conditional slice, it escapes the
[obstruction of uncoupled maps](@ref uncoupled-maps) and fills phase-space holes whose marginals
are already uniform ([hole filling on a checkerboard](@ref sliced-checkerboard)).

The Hamiltonian setting follows the foundations: canonical coordinates ``(x, p)`` with
``p_a = m w_a v_a``, the [presymplectic form](@ref presymplectic-form) ``\omega_N``, the
[factorisation lemma](@ref factorisation-lemma), and the
[symplecticity conditions](@ref symplecticity-conditions). Throughout this chapter, each stage
carries its own decoration: ``(\tilde{x}, \tilde{p})`` after the first lift, ``(\hat{x}, \hat{p})``
after the second lift, ``(\bar{x}, \bar{p})`` after the squeeze, and ``(\bar{x}, \bar{v}, \bar{w})``
for the final markers. ``B_v`` and ``B_x`` denote the numbers of velocity and position slices, with
equal slice sizes ``n_v = N / B_v`` and ``n_x = N / B_x``. After the second sorting step places
each marker ``a`` into a position slice ``b \in \{1, \dots, B_x\}`` at intra-slice momentum rank
``r \in \{1, \dots, n_x\}``, the pair ``(b, r)`` — together with its target cell centre
``(x^{\mathrm{anc}}_a, v_r)`` — is called the marker's **slot**; the positive scalar ``\mu_a`` is
the multiplier assigned to that slot. In the code, `result.info` stores these intermediate
canonical states in the fields `q̃`, `p̃`, `q̂`, `p̂`, `q̄`, and `p̄`, and `result.info.plan` stores the
position anchors ``x^{\mathrm{anc}}`` in `q_anc`.

Two structural facts frame the chapter. First, for frozen slices, orders, anchors, and multipliers,
the canonical map satisfies ``\psi^* \omega = \omega`` on ``(x, p)`` and the full remap satisfies
``\mathcal{R}^* \omega_N = \omega_N`` on ``(x, v, w)``, conserving total momentum ``P`` and total
weight to round-off; in practice the remap computes slices and multipliers from the input markers,
so symplecticity holds for those frozen values rather than as a closed-loop map of the state
([parameters that depend on the state](@ref state-dependent-parameters)). Second, the lifts
``\Psi_q``, ``\Psi_p`` and the squeeze ``T_\mu`` act on Euclidean ``\mathbb{R}^N`` without periodic
wrapping; only the density-ratio kernel and diagnostics are periodic in ``x``, so wrapping output
positions into ``[-L_x, L_x)`` is external to the canonical stages.

## The algorithm step by step

Algebraically, the remap is the composition of four stages,

```math
\mathcal{R} = \mathcal{F} \circ T_\mu \circ \Psi_p \circ \Psi_q , \qquad
\psi = T_\mu \circ \Psi_p \circ \Psi_q .
```

The interactive figures below trace the remap on 40 markers taken from the
[long-time electric-wave run](@ref standard-long-time), with ``B_v = 4`` velocity slices and
``B_x = 8`` position slices ([`algorithm_svg`](@ref ParticleRemapping.algorithm_svg)). The six
panels separate the two slice-sorting steps from the four algebraic stages:

1. **Panel 1 — Velocity slices (sorting).** Partition the markers by velocity into ``B_v`` slices
   of equal size ``n_v`` and order each slice by ``x`` (colour marks the slice, dashed lines
   separate slices, open circles show the uniform position targets of each slice).
2. **Panel 2 — Position lift ``\Psi_q`` (canonical map 1).** Within each velocity slice, move
   positions towards their quantile targets via the cotangent lift of the gradient of a strictly
   convex potential, updating momenta by the inverse Hessian around slice anchors.
3. **Panel 3 — Position slices (sorting).** Partition the lifted markers by ``\tilde{x}`` into
   ``B_x`` slices of equal size ``n_x`` and order each slice by ``\tilde{p}``, assigning each
   marker its slot ``(b, r)`` and anchor ``x^{\mathrm{anc}}_a``.
4. **Panel 4 — Momentum lift ``\Psi_p`` (canonical map 2).** Within each position slice, move
   momenta towards uniform targets via the dual cotangent lift, with the roles of ``x`` and ``p``
   exchanged.
5. **Panel 5 — Weight squeeze ``T_\mu`` (canonical map 3).** Scale each momentum by its slot
   multiplier ``\mu_a`` and each position offset from ``x^{\mathrm{anc}}_a`` by ``1 / \mu_a`` via
   a linear canonical map that preserves total momentum; the multipliers follow the input marker
   density (colour and size now show weight).
6. **Panel 6 — Gauge step ``\mathcal{F}`` (reweighting).** Set ``\bar{w}_a = w_{\mathrm{ref}} \mu_a``
   and ``\bar{v}_a = \bar{p}_a / (m \bar{w}_a)`` at fixed ``(\bar{x}, \bar{p})``, a
   [gauge step](@ref gauge-step).

```@example sliced-steps
using ParticleRemapping
steps = algorithm_svg(:sliced)
write_algorithm_player(".", steps) # hide
nothing # hide
```

```@raw html
<script setup>
import sliced from './algorithm-sliced.json'
</script>
```

The player runs through all six panels automatically; pause it or step back and forward through
them:

```@raw html
<AlgorithmPlayer :player="sliced" />
```

```@example sliced-steps
steps.panels
```

Panels 2, 4, and 5 correspond to the three canonical maps ``\Psi_q``, ``\Psi_p``, and ``T_\mu`` of
``(x, p)`` (after the slice-sorting panels 1 and 3); panel 6 is the gauge step ``\mathcal{F}``,
which preserves ``\omega_N`` for any positive weight rule. The conditioning order — positions
conditioned on velocity, then momenta conditioned on position — is a discrete Knothe–Rosenblatt
rearrangement [Rosenblatt:1952, Knothe:1957, Villani:2009](@cite). The
[algorithm](@ref sliced-algorithm) page writes every stage in full and walks through a hand-verifiable
four-marker example.

## Example

The standard chapter example is [`sliced_stages_example`](@ref): ``12 \times 10`` markers on a
lattice of ``[-\pi, \pi) \times [-1.4, 1.4]`` with weights proportional to ``f_0(x, v)`` of the
[long-time run](@ref sliced-long-time), pushed through 500 drift–kick–drift steps of the two-wave
field to ``T = 25`` and remapped by [`SlicedQuantileRemap`](@ref) with ``B_v = 5`` velocity slices
and ``B_x = 12`` position slices (all other parameters at their defaults). The figure shows the
markers before and after the remap, coloured and sized by weight, with output positions wrapped
externally into ``[-\pi, \pi)``. The page [One example, every method](@ref basic-sliced) remaps the
basic case of the standard test set with the sliced redistribution.

```@example sliced-overview
using ParticleRemapping, CairoMakie
set_theme!(remap_theme())
ex = sliced_stages_example()
method = SlicedQuantileRemap(; B_v = 5, B_x = 12)
before, result = ex.before, ex.result
plot_remap(before, result.markers; period = (-π, π),
    titles = ("(a) before", "(b) after the sliced remap"))
```

The intermediate states ([`remap_states`](@ref ParticleRemapping.remap_states)) display the markers
before the remap, after ``\Psi_q``, after ``\Psi_p``, and after the squeeze ``T_\mu`` — all plotted
at the input weights with ``v = p / (m w)`` — and finally after the gauge step ``\mathcal{F}`` with
weights ``w_{\mathrm{ref}} \mu``. Because the lifts target momenta proportional to the mean weight
``m w_{\mathrm{ref}} v``, velocities evaluated at the old non-uniform weights temporarily spread
before the squeeze scales momenta by ``\mu_a`` and the gauge step divides them by
``w_{\mathrm{ref}} \mu_a``:

```@example sliced-overview
plot_stages(remap_states(method, before, result); columns = 3, period = (-π, π))
```

The animation follows a smooth canonical homotopy through the four algebraic stages
([`remap_frames`](@ref ParticleRemapping.remap_frames)): the relaxation parameters
``\beta_{\mathrm{mean}}`` and ``\beta_{\mathrm{intra}}`` ramp from ``0`` (identity) to their
values, the squeeze ramps ``(1 - s) + s\mu``, and the gauge step moves weights linearly from ``w``
to ``\bar{w}`` at fixed ``(\bar{x}, \bar{p})``:

```@example sliced-overview
animate_stages("sliced-stages.mp4", remap_frames(method, before, result); period = (-π, π))
nothing # hide
```

```@raw html
<video src="./sliced-stages.mp4" controls loop muted playsinline style="width:100%"></video>
```

The changes of the conserved quantities
([`conservation_report`](@ref ParticleRemapping.conservation_report)), with grid moments evaluated
on 16 cells of ``[-\pi, \pi)``, alongside the initial kinetic energy:

```@example sliced-overview
(conservation_report(before, result.markers; grid = PeriodicGrid(2π, 16))...,
    kinetic_energy_before = kinetic_energy(before))
```

Total weight and total momentum are conserved to machine round-off. Kinetic energy, grid charge,
and grid current are not constrained by the construction and change. The
[algorithm](@ref sliced-algorithm) page draws the same stages coloured by slice and presents a
four-marker numerical walk-through; [numerical experiments](@ref sliced-experiments) test the remap
on the standard checkerboard and long-time runs.

## The pages of this chapter

- [The stages and their structure](@ref sliced-structure): first-principles derivations of the
  sliced potential ``S(u)``, attenuation factor ``\kappa_b``, and weight-squeeze matrix ``M``,
  proofs of symplecticity and the composition defect, and graduate exercises.
- [Algorithm](@ref sliced-algorithm): all four stages in full, a four-marker hand-verifiable worked
  example, the stages coloured by slice, parameter defaults, and asymptotic cost.
- [Numerical experiments](@ref sliced-experiments): the standard benchmark experiments shared across
  all constructions.
- [Structural suites](@ref sliced-suites): four ForwardDiff verification suites testing the
  symplecticity conditions and composition-defect identity against negative controls.
- [Long-time run: variants and repeated remaps](@ref sliced-long-time-page): the 900-marker
  two-wave electric-field experiment, parameter sensitivity variants, and repeated remaps.
- [Hole filling](@ref sliced-holes): the sliced lifts alone on the checkerboard, the one-slice
  marginal control, and a 2D-2V hole between axes.
- [Constructions that fail](@ref sliced-failures): natural alternatives that break symplecticity,
  fold, fail to fill holes, or blow up velocities, each paired with a quantitative probe.
- [Properties, limitations and higher dimensions](@ref sliced-limitations-page): summary of
  conserved quantities, limitations, open questions, and 3d3v scaling.
- [Library](@ref sliced-library): API reference for [`SlicedRedistribution`](@ref).

## The code

The module `ParticleRemapping.SlicedRedistribution` implements the construction for 1D-1V markers
and, for ``d \times N`` markers, along each canonical axis ([per-axis version](@ref sliced-per-axis)).
[`SlicedQuantileRemap`](@ref) implements [`remap`](@ref ParticleRemapping.remap),
[`remap_states`](@ref ParticleRemapping.remap_states), and
[`remap_frames`](@ref ParticleRemapping.remap_frames). Its building blocks are public: slicing and
targets ([`sorted_slices`](@ref), [`uniform_quantile_targets`](@ref), [`slice_anchors`](@ref)),
lifts ([`sliced_quantile_potential`](@ref), [`sliced_quantile_hessian`](@ref),
[`split_quantile_ot_lift`](@ref), [`dual_quantile_ot_lift`](@ref),
[`per_axis_sliced_lift`](@ref)), frozen plans ([`sliced_lift_plan`](@ref),
[`apply_sliced_lift`](@ref)), the weight squeeze and multipliers
([`canonical_weight_squeeze`](@ref), [`squeeze_multipliers`](@ref), [`kernel_density_ratio`](@ref)),
and diagnostics ([`phase_cell_statistics`](@ref), [`phase_quadrant_counts`](@ref),
[`smoothed_density_difference`](@ref)).

The driver scripts `scripts/sliced/verify_sliced_redistribution.jl`,
`scripts/sliced/long_time_experiment.jl`, and `scripts/sliced/make_figures.jl` reproduce all suites,
parameter variants, figures, and animations. The [verification ledger](@ref sliced-verification)
documents every test file, script, and tracked known issue for this chapter.
