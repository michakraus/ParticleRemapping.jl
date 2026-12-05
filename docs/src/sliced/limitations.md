# [Properties, limitations and higher dimensions](@id sliced-limitations-page)

```@meta
CurrentModule = ParticleRemapping.SlicedRedistribution
```

This page summarises what the sliced redistribution preserves, its structural and algorithmic
limitations, open research questions, and its scaling to higher dimensions — in particular 3d3v.

## [Properties](@id sliced-properties)

| quantity | status |
|:--|:--|
| canonical 2-form ``\omega = \sum_a \mathrm{d}x_a \wedge \mathrm{d}p_a`` on ``(x, p)`` | preserved by ``\psi = T_\mu \circ \Psi_p \circ \Psi_q`` for frozen slices, orders, anchors, and multipliers ([the composed map](@ref sliced-composed-map), [suite 3](@ref sliced-autonomous-suite)); [`remap`](@ref ParticleRemapping.remap) computes those data from the state |
| presymplectic 2-form ``\omega_N = \Pi^*\omega`` on ``(x, v, w)`` | preserved by ``\mathcal{R} = \mathcal{F} \circ \psi`` for the same frozen data, because the [gauge step](@ref gauge-step) ``\mathcal{F}`` moves along ``\ker \omega_N`` ([suite 1](@ref sliced-factorisation-suite)) |
| total weight | kept to round-off: ``\sum_a w_{\mathrm{ref}} \mu_a = N w_{\mathrm{ref}}`` ([standard example](@ref sliced-overview), [suite 5b](@ref sliced-long-time)) |
| total momentum ``P`` | kept to round-off: both lifts and the squeeze with ``\sum_a \mu_a = N`` preserve ``\sum_a p_a`` ([weight squeeze](@ref sliced-squeeze-structure), [standard example](@ref sliced-overview)) |
| kinetic energy | not conserved; not a constraint of the construction ([standard example](@ref sliced-overview)) |
| grid charge | not conserved: both positions and weights change ([standard example](@ref sliced-overview)) |
| grid current | not conserved ([standard example](@ref sliced-overview)) |
| represented density (consistency) | approximate: multipliers follow a periodic kernel density ratio of the input; relative ``L^2`` difference ``0.104`` of smoothed densities in [suite 5b](@ref sliced-long-time) |
| equidistribution and hole filling | fills holes visible to the slices, including uniform-marginal holes: quadrants ``(200, 0, 200, 0) \to (98, 101, 112, 89)`` on the [checkerboard](@ref sliced-checkerboard); 14 empty cells to 0, relative standard deviation ``0.598 \to 0.367`` in [suite 5b](@ref sliced-long-time) |
| parameters computed from the state | slices, orders, and anchors (piecewise constant in the state) and multipliers ``\mu`` (predictor–corrector loop on a kernel density ratio, [multipliers](@ref sliced-multipliers)) |
| cost of one remap | per axis: two dense ``N \times N`` linear solves at ``O(N^3)`` each and ``O(N^2)`` assembly; density ratio ``O(I d N^2)`` over ``I`` passes; squeeze ``O(N d)`` ([cost](@ref sliced-algorithm), [the cost in 3d3v](@ref sliced-cost-3d3v)) |
| dimensions implemented in the package | 1D-1V, and ``d \times N`` markers along each canonical axis, verified in 2D-2V ([per-axis version](@ref sliced-per-axis)) |

## [Limitations](@id sliced-limitations)

- **Canonical only for frozen parameters.** Slices, orders, anchors, and multipliers are read from
  the input state. The map is symplectic for each frozen choice
  ([the composed map](@ref sliced-composed-map)), but not as a closed-loop map of the state by the
  [closed-loop identity](@ref closed-loop-identity). Smoothly differentiating state-dependent
  multipliers in suite 3 gives a symplecticity defect of ``10.8``
  ([multipliers that depend on the state](@ref sliced-failure-state-mu)).
- **The squeeze trades velocity excursions for position excursions.** ``T_\mu`` keeps the output
  velocity of each slot bounded at weight ``w_{\mathrm{ref}}\mu_a`` by scaling the position offset
  ``\hat{x}_a - x^{\mathrm{anc}}_a`` by ``1/\mu_a``. In low-density tail slots with small ``\mu_a``,
  markers can move far from their anchors — up to ``3.46`` in [suite 5b](@ref sliced-long-time).
  Skipping ``T_\mu`` pushes the excursion into velocities instead, up to ``\lvert \bar{v} \rvert = 31.9``
  ([reweighting at fixed momenta](@ref sliced-failure-reweighting)).
- **Relaxation and ``\ell^2`` versus ``\ell^\infty`` amplification.** The lifts relax towards
  targets with ``\beta_{\mathrm{mean}}, \beta_{\mathrm{intra}} < 1``. The minimum Hessian
  eigenvalue ``1 - \max(\beta_{\mathrm{mean}}, \beta_{\mathrm{intra}})`` bounds the ``\ell^2``
  operator norm ``\lVert (\nabla^2 S)^{-1} \rVert_2 \le 1 / (1 - \max(\beta_{\mathrm{mean}}, \beta_{\mathrm{intra}}))``,
  not individual coordinatewise ``\ell^\infty`` excursions (which can exceed the ``\ell^2`` bound;
  see [hole filling](@ref sliced-checkerboard)). Sending ``\beta \to 1`` approaches exact target
  matching while making ``(\nabla^2 S)^{-1}`` stiff
  ([stiff relaxation and narrow mollifiers](@ref sliced-failure-stiff)).
- **Euclidean domain, fixed box, and equal-size slicing.** The lifts ``\Psi_q``, ``\Psi_p`` and
  squeeze ``T_\mu`` act on Euclidean ``\mathbb{R}^N`` without periodic wrapping (only
  [`kernel_density_ratio`](@ref) and diagnostics are periodic in ``x``; wrapping into
  ``[-L_x, L_x)`` is external). Targets are uniform on ``[-L_x, L_x) \times [-V_{\max}, V_{\max}]``,
  and ``N`` must be divisible by both ``B_v`` and ``B_x``. Weights carry the density while marker
  locations are pulled towards uniform in the box.
- **Only correlations visible to the slices are equalised.** A one-slice lift sees only one
  marginal and cannot fill a uniform-marginal hole
  ([lifts of the marginals](@ref sliced-failure-marginal)). In ``d > 1``, the per-axis map slices
  each pair ``(x_\ell, v_\ell)`` independently and cannot fill a hole in the joint distribution of
  different axes ([higher dimensions](@ref sliced-higher-dimensions)).
- **No grid moments and no energy conservation.** Total weight and total momentum are conserved;
  kinetic energy, grid charge, and grid current are not constrained and change during a remap
  ([standard example](@ref sliced-overview)).
- **Dense linear algebra.** Each lift assembles and factors a dense ``N \times N`` Hessian rather
  than exploiting its block-diagonal plus rank-one structure.

## [Known issues](@id sliced-known-issues)

Three structural and implementation issues are tracked for this chapter in the package ledger:

- **Frozen-parameter symplecticity:** `remap` computes ``\mu`` from the state via a
  predictor–corrector loop, so symplecticity holds for the frozen plan and multipliers only.
- **Large squeeze excursions in tail slots:** the ``1/\mu_a`` dual position scaling can move tail
  markers far from their anchors (up to ``3.46`` in the 900-marker long-time run).
- **Dense ``O(N^3)`` lift solves:** the current implementation solves ``\nabla^2 S`` by dense LU
  rather than a block-diagonal plus Sherman–Morrison solver in ``O(\sum_b n_b^3)``.

All tracked issue identifiers, edge-case guards, and diagnostic caveats for this subsystem are
recorded in the [verification ledger](@ref sliced-verification) and the
[known issues appendix](@ref verification-known-issues).

## [Open questions](@id sliced-open-questions)

- **Symplectic state-dependent multipliers.** Constructing a density-tracking rule for ``\mu`` that
  keeps the map canonical as a closed-loop map of the state, for example from a generating function
  ([multipliers that depend on the state](@ref sliced-failure-state-mu)).
- **Global injectivity across sort boundaries.** Determining whether the map with state-dependent
  slices, orders, and anchors remains globally injective across hyperplanes where two markers swap
  their sort order ([the sliced quantile lift](@ref sliced-lift-structure)).
- **Mean-field limit of finite slices.** Analysing the ``N \to \infty`` limit of a one-slice
  quantile lift and the rate at which finite-size slices escape the
  [obstruction of uncoupled maps](@ref uncoupled-maps)
  ([coupling is necessary, not sufficient](@ref sliced-coupling-not-sufficient)).
- **Inter-axis correlations in ``d > 1``.** Identifying conditioning or rotated-frame lift
  strategies that fill cross-axis holes without the exponential ``B^{2d-1}`` cost of full
  Knothe–Rosenblatt conditioning ([obstacles](@ref sliced-route-3d3v)).
- **Long-horizon repeated remaps.** The [repeated-remap experiment](@ref sliced-long-time) covers
  ``t \le 25`` with four remaps; the cumulative effect of many remaps and large tail-slot
  displacements over hundreds of plasma periods remains open.

## [Higher dimensions](@id sliced-higher-dimensions)

### Statements in ``d`` dimensions

In ``d`` spatial dimensions, canonical pairs ``(x_{a\ell}, p_{a\ell})`` for ``\ell = 1, \dots, d``
are canonically independent, with ``\omega = \sum_{\ell=1}^{d} \sum_{a=1}^{N} \mathrm{d}x_{a\ell} \wedge \mathrm{d}p_{a\ell}``.
The [sliced-lift proposition](@ref sliced-lift-structure) applies to any vector ``u \in \mathbb{R}^N``
and conjugate ``v``: setting ``(u, v) = (x_{\cdot\ell}, p_{\cdot\ell})`` acts symplectically on
axis ``\ell`` and as the identity on all other axes, regardless of which coordinates determine the
frozen slices, orders, and anchors. The same holds for the
[weight squeeze](@ref sliced-squeeze-structure) on each axis, and
[the composed map](@ref sliced-composed-map) extends directly to ``d`` dimensions with one shared
multiplier vector ``\mu``. Sharing ``\mu`` across all ``d`` axes is required because each marker
carries a single scalar weight ``\bar{w}_a = w_{\mathrm{ref}}\mu_a``: squeezing axis ``\ell`` with
different multipliers ``\mu'`` would rescale velocities along axis ``\ell`` by ``\mu'_a / \mu_a``.

### Implementation in the package

For ``d \times N`` markers, [`remap`](@ref ParticleRemapping.remap) with
[`SlicedQuantileRemap`](@ref) applies ``\Psi_q`` and ``\Psi_p`` to each canonical pair
``(x_\ell, p_\ell)`` (building one [`SlicedLiftPlan`](@ref) per axis), evaluates one common vector
of multipliers ``\mu`` using the ``2d``-dimensional product kernel in [`kernel_density_ratio`](@ref),
and squeezes every axis with that ``\mu`` ([per-axis version](@ref sliced-per-axis)). The
[verification ledger](@ref sliced-verification) and [suite 3](@ref sliced-autonomous-suite) cover
the 2D-2V checks. Because each lift inspects only ``(x_\ell, v_\ell)``, per-axis lifts do not see
holes in correlations between distinct axes
([a hole between the axes](@ref sliced-hole-between-axes)).

### [The cost in 3d3v](@id sliced-cost-3d3v)

Let ``N`` be the marker count, ``d`` the spatial dimension, ``B_v`` and ``B_x`` the slice counts
with slice sizes ``n_v = N / B_v`` and ``n_x = N / B_x``, and ``I`` the number of
predictor–corrector passes for ``\mu``.

**The per-axis map, as implemented.** One remap performs ``2d`` lifts of ``N`` unknowns each:

| step | count | cost |
|:--|:--|:--|
| sort into slices | ``2d`` sorts | ``O(d N \log N)`` |
| gradient ``\nabla S`` | intra-slice pair sums | ``O(d N (n_v + n_x))`` |
| Hessian, dense | ``N \times N`` per lift | ``O(d N^2)`` memory and time |
| solve, dense LU | one per lift | ``O(d N^3)`` |
| density ratio | ``2 N^2`` kernel evaluations in ``2d`` coordinates per pass | ``O(I d N^2)`` |
| squeeze | per axis | ``O(d N)`` |

In 3d3v, the remap solves six dense ``N \times N`` systems. Exploiting the block-diagonal plus
rank-one structure ``\beta_{\mathrm{mean}} \mathbf{1}\mathbf{1}^\top / N`` via block solves and
the Sherman–Morrison formula reduces each lift to ``O(\sum_b n_b^3) = O(N n^2)`` operations and
``O(N n)`` storage for fixed slice size ``n``. Once the lifts scale linearly in ``N``, the
``O(I d N^2)`` kernel sums of the density ratio dominate.

**Slices that see the joint distribution.** A full triangular Knothe–Rosenblatt sequence
[Rosenblatt:1952, Knothe:1957, Villani:2009](@cite) conditions each of the ``2d`` coordinates on all
preceding coordinates. With ``B`` slices per conditioning coordinate, the ``k``-th lift requires
``B^{k-1}`` slices, reaching ``B^{2d-1}`` on the last coordinate — ``B`` in 1D-1V, but ``B^5`` in
3d3v, requiring ``N = n B^{2d-1}`` markers for ``n`` markers per slice. The ``2d``-dimensional
product kernel faces the same curse of dimensionality: for a uniform cover of the box, the expected
number of markers within one kernel width in all ``2d`` coordinates is
``N \bigl( \frac{h_x}{2 L_x} \cdot \frac{h_v}{2 V_{\max}} \bigr)^d``. For the default widths
(``h_x = 0.45``, ``h_v = 0.35``, ``L_x = \pi``, ``V_{\max} = 2.25``):

```@example sliced-limitations
using ParticleRemapping
m = SlicedQuantileRemap()
per_axis = m.hx / (2m.Lx) * m.hv / (2m.Vmax)
slicing = [(; d, B, slices = B^(2d - 1), markers_for_10_per_slice = 10 * B^(2d - 1))
           for d in (1, 3), B in (5, 15)]
kernel = [(; d, N, markers_per_kernel = N * per_axis^d) for (d, N) in ((1, 900), (3, 900),
              (3, 10^6))]
(; slicing, kernel, markers_for_5_per_kernel_3d3v = 5 / per_axis^3)
```

### [Obstacles and a route to 3d3v](@id sliced-route-3d3v)

- **Dense linear solves.** Replacing dense LU with a block-diagonal plus Sherman–Morrison solver
  reduces each lift from ``O(N^3)`` to ``O(N n^2)`` without changing a single mathematical property,
  because the Hessian and the map are identical.
- **Density-ratio scaling.** Once the lifts are linear in ``N``, the ``O(N^2)`` kernel sums
  dominate. At the default widths, one kernel volume holds ``5.0`` markers of a uniform cover at
  ``N = 900`` in 1D-1V, but only ``1.6 \times 10^{-4}`` markers in 3d3v (reaching 5 markers per
  kernel requires ``N \approx 2.9 \times 10^7``). Both the estimator and its bandwidth scaling must
  be adapted for ``d = 3``.
- **Inter-axis correlations.** Full conditioning (``B^{2d-1}`` slices) is intractable in 3d3v.
  Intermediate options include conditioning on selected physically coupled coordinate pairs and
  applying per-axis lifts in rotated canonical frames: an orthogonal rotation ``R`` applied to both
  positions and momenta, ``(x, p) \mapsto (R x, R p)``, is canonical and exposes new
  two-dimensional marginals. Which pairings suffice for kinetic plasma simulations remains an
  [open question](@ref sliced-open-questions).
- **State-dependent multipliers and tail-slot excursions** persist in every dimension
  ([known issues](@ref sliced-known-issues)).
