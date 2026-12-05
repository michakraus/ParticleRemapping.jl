# [Gauge rezoning and canonical transport](@id remap-overview)

```@meta
CurrentModule = ParticleRemapping.Remapping
```

In a variational particle-in-cell discretisation [Low:1958, Kraus:2017gempic](@cite), every
symplectic redistribution of weighted markers obeys the
[factorisation lemma](@ref factorisation-lemma): it is a canonical transformation ``\psi`` of the
canonical coordinates ``(x, p)``, preserving the canonical two-form
``\omega = \sum_a \mathrm{d}x_a \wedge \mathrm{d}p_a``, followed by a [gauge step](@ref gauge-step)
that adjusts each marker's weight and velocity along its fixed-momentum ray. This chapter develops
the two complementary extremes of that factorisation in 1D-1V on a periodic grid with ``N_g`` nodes
and linear hat shape functions ``S_i``. Both constructions are exactly symplectic for ``\omega_N``.

- **Gauge rezoning** sets ``\psi = \mathrm{id}``. No marker moves in ``(x, p)``; instead each
  velocity is stretched along its ray, ``V_a = \lambda_a v_a``, and its weight is divided by the
  same factor, ``W_a = w_a / \lambda_a`` with ``\lambda_a > 0``. A constrained optimisation
  [NocedalWright:2006](@cite) selects the stretches so that speeds spread more evenly while grid
  charge and kinetic energy (and optionally higher moments) remain exact. Positions, canonical
  momenta, total momentum ``P``, and the grid current are invariant by construction. Because a
  gauge step preserves ``\omega_N`` even when ``\lambda`` depends on the whole ensemble, the remap
  itself needs no closed-loop parameter argument
  ([parameters that depend on the state](@ref state-dependent-parameters)); only its composition
  with the Vlasov flow is governed by the [two readings](@ref two-readings).
- **Canonical transport with consistent weights** applies a shared canonical map ``\psi`` on
  ``(x, p)`` [HairerLubichWanner:2006](@cite) and then determines the new weights by
  *current-quantile matching*—a gauge step at the mapped coordinates ``(X, P)``—so that the markers
  represent a prescribed target density ``\hat{f}`` (either a closed-form
  [`SeparableMaxwellianTarget`](@ref) or a general tabulated 1D-1V [`DensityTarget`](@ref)). In the
  continuum limit, consistent weights are unique and exist if and only if ``\psi`` preserves the
  sign-resolved current profile. Because one smooth canonical map acts on all markers, it
  [moves phase-space holes without changing their area](@ref holes-persist); the
  [limit of equidistribution](@ref remap-limit) formalises this obstruction for consistent weights.

Throughout the chapter, lower-case symbols ``x_a, v_a, w_a, p_a = m w_a v_a`` denote a marker
before the remap and capitals ``X_a, V_a, W_a, P_a`` after it; a star marks a target, ``\mu^*_a``
or ``V^*_a``. The log-stretch is ``\mu_a = \ln \lambda_a``, the constrained grid moments are
``\mathcal{M}_i^{(k)} = \sum_a w_a S_i(x_a) v_a^k`` for ``k \in \mathcal{K}``, and the cumulative
current of ``f`` at ``X`` is ``F_X(V) = \int_0^V f(X, V') V' \, \mathrm{d}V'``.

## The algorithm step by step

**Gauge rezoning** ([`GaugeRezoning`](@ref)). The figures follow the steps on the eight markers on
two nodes of the [worked example](@ref remap-eight-example)
([`algorithm_svg`](@ref ParticleRemapping.algorithm_svg)); the vertical grey lines mark the rays
along which the markers move, the black lines mark cell boundaries, and the open circles show the
target speeds.

1. **Targets.** In each cell and for each sign of ``v``, set targets ``\mu^*_a`` that space the
   speeds evenly (panel 2).
2. **Homotopy.** Minimise the weighted quadratic distance ``\sum_a w_a (\mu_a - \mu^*_a)^2``
   subject to exact grid charge and grid kinetic energy via a KKT Newton method, following the
   minimiser along a homotopy from ``\mu^* = 0`` to the full targets (panels 3 and 4). The homotopy
   stops early if the solution branch encounters a fold.
3. **Gauge step.** Set ``W_a = w_a e^{-\mu_a}`` and ``V_a = p_a / (m W_a)`` (panel 5). A marker
   that speeds up becomes lighter.

```@example remap-steps
using ParticleRemapping
gauge_steps = algorithm_svg(:gauge)
write_algorithm_player(".", gauge_steps) # hide
nothing # hide
```

```@raw html
<script setup>
import gauge from './algorithm-gauge.json'
import transport from './algorithm-transport.json'
</script>
```

The player runs through the steps automatically; pause it or step back and forward through them:

```@raw html
<AlgorithmPlayer :player="gauge" />
```

```@example remap-steps
gauge_steps.panels
```

**Canonical transport** ([`CurrentQuantileMatching`](@ref)). The figures follow the steps on 48
markers in two cells under the admissible cotangent lift of the
[closed-form example](@ref remap-lift-example).

1. **Canonical map.** Map ``(X_a, P_a) = \psi(x_a, p_a)`` at the old weights (panel 2, arrows from
   the initial positions and velocities).
2. **Groups.** In each cell and for each sign of ``P``, sort the markers by ``|P_a|`` and form the
   midpoint cumulative momenta (panel 3, coloured by group).
3. **Gauge step.** Assign each marker the velocity ``V_a`` at the matching quantile of the target
   cumulative current, and set ``W_a = P_a / (m V_a)`` (panel 4, moving along ``v \propto 1/w`` at
   fixed ``x``).

```@example remap-steps
transport_steps = algorithm_svg(:transport)
write_algorithm_player(".", transport_steps) # hide
nothing # hide
```

The player runs through the steps automatically; pause it or step back and forward through them:

```@raw html
<AlgorithmPlayer :player="transport" />
```

```@example remap-steps
transport_steps.panels
```

Steps 2 and 3 of canonical transport form a gauge step. The velocities they produce can serve as
targets for gauge rezoning, which then enforces exact grid charge and kinetic energy
([combining the two constructions](@ref remap-comparison)). The [algorithm](@ref remap-algorithm)
page develops both procedures in full, each with a hand-verifiable worked example.

## Example

The page *One example, every method* remaps the basic example of the standard test set with the
[gauge rezoning](@ref basic-gauge) and with the [canonical transport](@ref basic-transport).

### Gauge rezoning

The standard example of gauge rezoning is [`gauge_rezoning_setup`](@ref): ``N = 6400`` markers on
``N_g = 16`` nodes of ``[0, 2\pi)``, whose velocities cluster around six random centres per cell,
with weights drawn from a two-stream density and moment constraints ``\mathcal{K} = \{0, 2\}``. The
figure compares the markers before and after the remap, coloured and sized by weight. Positions and
canonical momenta are identical in both panels; targets are omitted because 6400 open circles would
obscure the markers.

```@example overview
using ParticleRemapping, CairoMakie
set_theme!(remap_theme())
gauge = gauge_rezoning_setup()
mk, grid = gauge.markers, gauge.grid
r = remap(gauge.method, mk)
plot_remap(mk, r.markers;
    titles = ("(a) before", "(b) after, τ = $(round(r.info.τ; digits = 3))"))
```

Because the canonical map is the identity, the intermediate states are accepted points along the
homotopy: the initial markers, two accepted continuation steps, and the final state at the
parameter ``\tau`` where the homotopy terminates
([`remap_states`](@ref ParticleRemapping.remap_states)). Every state shares the same ``(x, p)``;
only velocities and weights evolve.

```@example overview
plot_stages(remap_states(gauge.method, mk, r); columns = 2, panel_size = (400, 280))
```

The animation tracks the homotopy through its accepted steps, interpolating the log-stretches
between them ([`remap_frames`](@ref ParticleRemapping.remap_frames)):

```@example overview
animate_stages("remapping-gauge-stages.mp4", remap_frames(gauge.method, mk, r))
nothing # hide
```

```@raw html
<video src="./remapping-gauge-stages.mp4" controls loop muted playsinline style="width:100%"></video>
```

The changes of the conserved quantities
([`conservation_report`](@ref ParticleRemapping.conservation_report)); grid moment residuals are
normalised by the corresponding moments of ``|v|``:

```@example overview
conservation_report(mk, r.markers; grid)
```

Total weight, total momentum, kinetic energy, and nodal charge, current, and energy are all
preserved to floating-point round-off. The [detailed examples](@ref remap-gauge-example) page
analyses this experiment further.

### Canonical transport

The standard example of canonical transport is [`quantile_matching_setup`](@ref) with ``N = 10^4``
equal-weight markers sampled from ``f(x, v) = (1 + 0.4 \cos x) e^{-v^2/2}/\sqrt{2\pi}`` on ``16``
cells, transported by the admissible cotangent lift with ``a = J^{-1/2}`` at ``t = 1.5``
([the closed-form example](@ref remap-lift-example)). The method requires no target positions.

```@example overview
transport = quantile_matching_setup(; N = 10_000)
tm, method = transport.markers, transport.admissible
rt = remap(method, tm)
plot_remap(tm, rt.markers; titles = ("(a) before", "(b) after"), period = (0, 2π))
```

The three states are: the initial markers; the markers immediately after the cotangent lift at
unchanged weights, ``V = P/(m w)``, which shifts positions in ``x`` and rescales velocities by
``1/\varphi_t'``; and the final markers after current-quantile matching, the gauge step that
assigns each marker its matched velocity and weight ``W = P/(m V)``:

```@example overview
plot_stages(remap_states(method, tm, rt); period = (0, 2π), panel_size = (300, 260))
```

```@example overview
animate_stages("remapping-transport-stages.mp4", remap_frames(method, tm, rt);
    period = (0, 2π))
nothing # hide
```

```@raw html
<video src="./remapping-transport-stages.mp4" controls loop muted playsinline style="width:100%"></video>
```

The changes of the conserved quantities, the largest compatibility residual ``|R_c^s|``, and the
extremes of the weight ratio ``W_a / w_a`` together with the speeds of those extreme markers:

```@example overview
ratio = rt.markers.w ./ tm.w
(conservation_report(tm, rt.markers; grid = transport.grid)...,
    max_residual = rt.info.max_residual, weight_ratio = extrema(ratio),
    speed_at_extremes = abs.(rt.markers.v[[argmin(ratio), argmax(ratio)]]))
```

Current-quantile matching preserves every post-map momentum ``P_a``; the cotangent lift itself does
not conserve total momentum because ``\sum_a P_a = \sum_a p_a / \varphi_t'(x_a)``. Total weight,
kinetic energy, and grid moments are reproduced to the accuracy of the quantile rule (roughly
``300`` markers per cell and sign branch here). The largest weight ratios occur at the slowest
marker in a branch, where both ``P`` and ``V`` are small. The
[detailed examples](@ref remap-transport-example) page scales this experiment to ``2 \times 10^5``
markers.

## The pages of this chapter

- [Velocity rezoning by the gauge step](@ref remap-gauge): exact gauge identities, the constrained
  optimisation problem, KKT optimality conditions, Jacobi-equilibrated Newton steps, the ``\ell^1``
  merit descent proof, the closed-form Lambert ``W`` fold analysis with its ``1/e`` threshold, and
  exercises.
- [Canonical transport with consistent weights](@ref remap-transport): the continuum matching
  proposition, sign-resolved current compatibility, uniqueness, the limit of equidistribution,
  admissible Hamiltonian generators, the closed-form separable cotangent lift, and exercises.
- [Algorithm](@ref remap-algorithm): step-by-step algorithms for gauge rezoning (including the
  equilibrated pseudo-inverse solve and empty-node guards) and current-quantile matching (with both
  [`SeparableMaxwellianTarget`](@ref) and [`DensityTarget`](@ref)), worked examples, and their
  combination.
- [Numerical experiments](@ref remap-experiments): the standard benchmark experiments shared across
  every construction in the package.
- [Clustered markers and a separable density](@ref remap-examples): detailed numerical studies of
  the clustered-marker homotopy fold and of admissible versus inadmissible cotangent lifts.
- [Properties, limitations and higher dimensions](@ref remap-limitations-page): side-by-side
  properties, structural limitations, open questions, the ``d``-dimensional spherical Jacobian
  derivation, and 3d3v complexity counts.
- [Library: Remapping](library.md): complete API docstrings of the module [`Remapping`](@ref).

## The code

The module `ParticleRemapping.Remapping` implements both constructions in 1D-1V on a
[`PeriodicGrid`](@ref ParticleRemapping.PeriodicGrid). The method types [`GaugeRezoning`](@ref) and
[`CurrentQuantileMatching`](@ref) implement [`remap`](@ref ParticleRemapping.remap),
[`remap_states`](@ref ParticleRemapping.remap_states), and
[`remap_frames`](@ref ParticleRemapping.remap_frames). Every building block of gauge rezoning is
public: targets ([`gauge_targets`](@ref)), constraints and optimality conditions
([`gauge_constraints`](@ref), [`gauge_stationarity`](@ref), [`gauge_hessian`](@ref)), the Newton
step ([`gauge_newton_step`](@ref)), the merit function ([`gauge_merit`](@ref)), and the homotopy
([`gauge_homotopy`](@ref)). Likewise for canonical transport: the cotangent lift
([`cotangent_lift`](@ref)), the separable and general tabulated targets
([`SeparableMaxwellianTarget`](@ref), [`DensityTarget`](@ref)), and the matching routines
([`branch_quantile_matching`](@ref), [`current_quantile_match`](@ref)).

Every analytical claim, table entry, figure script, and solver benchmark in this chapter is catalogued
in [Verification: gauge rezoning and canonical transport](@ref remap-verification), and implementation
limitations are tracked in [Known issues](@ref verification-known-issues).
