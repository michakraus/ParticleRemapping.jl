# [Hole filling](@id projection-hole-filling)

```@meta
CurrentModule = ParticleRemapping.Projection
```

The structural propositions predict a sharp contrast between weight-independent maps (which
preserve holes), separable weight-dependent kicks and drifts (which suffer ``\pm v`` coupling
where ``\partial_x W = 0``), and non-separable weight-dependent stages (which break that coupling).
This page tests those predictions on two ``1\text{D}1\text{V}`` benchmarks: a controlled
hole-filling ablation over five parametrisations, and a Vlasov characteristic push comparing
dynamical low-rank target weights against lumped hat projections. Full-resolution verification
scripts, perturbation ranges, and CI platform notes live in
[Verification](@ref projection-verification).

## Experimental setup and five parametrisations

[`hole_filling_experiment`](@ref) initialises a ``48 \times 48`` lattice on
``[0, 2\pi) \times [-4, 4]`` with weights ``w_a = c f(x_a, v_a)`` sampled from
``f(x, v) = (1 + 0.3 \cos x)(2\pi)^{-1/2} e^{-v^2/2}``. Removing an elliptic hole with semi-axes
``0.45`` in ``x`` and ``0.40`` in ``v`` centred at ``(x_h, 1.2)`` deletes 24 markers, leaving
``N = 2280``. We test two hole locations: ``x_h = \pi / 2`` (where ``\partial_x W \neq 0`` so
drifts can compress) and ``x_h = \pi`` (where ``\partial_x W = 0`` and ``W`` is even about
``x = \pi``).

The projection uses ``32 \times 33`` hat functions, 40 RK4 steps of the Moser flow to uniform
targets (`target_exponent = 0`), and exact target weights ``w^*_a = c f(y^*_a)`` so the comparison
isolates the canonical map from projection error. Every fit uses `GaussNewton(; globalization =
DogLeg())` with ``\beta = 10^{-3}`` and a budget of 40 iterations. Five parametrisations are
compared ([`hole_remap_method`](@ref)):

- **weight-dependent:** two kick–drift stages (32 periodic splines in ``\xi``, 40 in ``v``, 16 in
  ``\ln w``; 2304 parameters);
- **control A:** kick–drift stages independent of ``w`` in ``(x, p)`` (mean-field Hamiltonian on
  canonical phase space);
- **control B:** ``\kappa_s = w \sum_i \lambda^s_i B_i(\xi)`` and
  ``\eta_s = w \sum_j \mu^s_j \hat{B}_j(v)`` (weight-independent in ``(x, v)``, hence strictly
  area-preserving in ``(x, v)`` by [stage Jacobians](@ref projection-stage-jacobians));
- **non-separable:** two [non-separable implicit-midpoint stages](@ref projection-nonseparable)
  (``16 \times 17 \times 6`` splines; 3264 parameters, `iteration_limit = 50`);
- **control C:** the same non-separable stages with ``\phi_s`` evaluated at a single mean
  ``\ln w`` for all markers (area-preserving in ``(x, v)``).

## Mirror-symmetric saddle at ``x_h = \pi``

Why does the weight-dependent kick–drift fit from ``\theta = 0`` behave differently at ``x_h = \pi``
than at ``x_h = \pi / 2``? Consider the spatial reflection

```math
\mathcal{S} : (x, v) \longmapsto (2\pi - x, \, v)
```

across the axis ``x = \pi``. At ``x_h = \pi``:

1. **Symmetry of the problem.** Both the background density ``f(x, v) = (1 + 0.3 \cos x)
   (2\pi)^{-1/2} e^{-v^2/2}`` and the elliptic hole centred at ``(\pi, 1.2)`` are invariant under
   ``\mathcal{S}`` (with ``\partial_x W = 0`` along ``x = \pi``). Consequently, the marker
   ensemble, the lumped projections ``f_h, g_h``, the Moser potential ``\phi``, and the target
   points ``(x^*_a, v^*_a)`` are all ``\mathcal{S}``-invariant, and the centroid stays at
   ``X_{\mathrm{c}} = \pi``.
2. **Invariant subspace and vanishing transverse gradient.** Decompose the kick–drift parameter
   space into reflection-equivariant and symmetry-breaking components,
   ``\theta = (\theta_{\mathrm{sym}}, \theta_{\mathrm{anti}})``. Because ``\mathcal{S}`` reflects
   ``\xi \mapsto -\xi`` while leaving ``v`` unchanged, ``\mathcal{S}``-equivariance requires
   ``v'(-\xi, v) = v'(\xi, v)`` (forcing an even kick force ``\partial_\xi \kappa_s(-\xi, w) =
   \partial_\xi \kappa_s(\xi, w)``, i.e. odd kick potentials ``\kappa_s(-\xi, w) =
   -\kappa_s(\xi, w)`` modulo constants) and ``\xi'(-\xi, v) = -\xi'(\xi, v)`` (forcing zero drift
   ``\partial_v \eta_s \equiv 0``); these odd-mode kick potentials form ``\theta_{\mathrm{sym}}``,
   while even kick modes in ``\xi`` and nonzero drifts ``\eta_s`` form the symmetry-breaking
   complement ``\theta_{\mathrm{anti}}``. Because the least-squares objective is
   invariant under reflection, ``J(\theta_{\mathrm{sym}}, -\theta_{\mathrm{anti}}) =
   J(\theta_{\mathrm{sym}}, \theta_{\mathrm{anti}})``, differentiating with respect to
   ``\theta_{\mathrm{anti}}`` at ``\theta_{\mathrm{anti}} = 0`` forces

   ```math
   \nabla_{\theta_{\mathrm{anti}}} J(\theta_{\mathrm{sym}}, 0) = 0 .
   ```

   Starting from ``\theta = 0`` (which satisfies ``\theta_{\mathrm{anti}} = 0``), exact
   Gauss–Newton steps remain trapped inside the mirror-symmetric subspace and converge to a
   stationary point ``\nabla_\theta J = 0`` where the ``\pm v`` kick coupling prevents the hole
   from filling (fill ``0.47``).
3. **Negative curvature direction (saddle point).** Restricted to the symmetry-breaking complement
   ``\theta_{\mathrm{anti}}``, the Hessian ``\nabla^2_{\theta_{\mathrm{anti}}}
   J(\theta_{\mathrm{sym}}^*, 0)`` has a **negative eigenvalue** (negative curvature direction):
   breaking reflection symmetry lets the composed kicks and drifts funnel markers sideways into the
   hole without expanding the mirror region at ``-v``. Thus ``(\theta_{\mathrm{sym}}^*, 0)`` is a
   **mirror-symmetric saddle**, not a local minimum.

In finite-precision arithmetic, tiny rounding noise can knock the iteration off this unstable
saddle (producing `MAXITERS` with the hole filled) or let it stop at the saddle (`SUCCESS,
stationary`; see [Verification](@ref projection-verification) and
[Known issues](@ref verification-known-issues)). Starting from a small symmetry-breaking
perturbation ``\theta_0 = 10^{-3} \xi`` (`seed` 101–105, row *seeded* below) reliably escapes the
saddle and fills the hole without opening a mirror hole at ``(\pi, -1.2)``.

## Hole-filling tables and observations

The first table reports the largest empty disk near the hole in units of the lattice spacing (a
perfect lattice gives ``\sqrt{2}/2 \approx 0.71``; [`local_empty_disk`](@ref)), the hole fill
relative to equidistribution ([`hole_fill`](@ref)), the objective ratio ``F / F_0``, and the
solver stop code (`SUCCESS, stationary`, `MAXITERS` at 40 iterations, or `LINESEARCH_FAILED`).
Rows ending on `MAXITERS` report the state at the 40-iteration budget rather than at a minimum;
cells quoted as ranges reflect sensitivity across ``10^{-13}`` target perturbations, platforms, or
seeds 101–105 ([Verification](@ref projection-verification)).

|  | ``x_h = \pi/2``, ``\partial_x W \neq 0``: empty disk | fill | objective | stop | ``x_h = \pi``, ``\partial_x W = 0``: empty disk | fill | objective | stop |
|:--|--:|--:|--:|:--|--:|--:|--:|:--|
| before | 2.75 | 0.00 | | | 2.75 | 0.00 | | |
| targets | 1.58 | 0.86 | | | 1.58 | 0.86 | | |
| ``\theta = 0``, reweighting only | 1.84 | 0.51 | 1 | | 1.88 | 0.47 | 1 | |
| weight-dependent | 1.43 | 0.90 | 0.258 | `MAXITERS` | 1.40–1.42 | 0.93–1.06 | 0.317–0.330 | `MAXITERS` |
| weight-dependent, at the saddle | | | | | 1.81 | 0.47 | 0.927 | `SUCCESS`, stationary |
| weight-dependent, seeded | | | | | 1.35–1.45 | 0.97–1.06 | 0.285–0.333 | `MAXITERS` |
| control A | 1.67 | 0.66 | 0.834–0.835 | `MAXITERS` | 1.57–1.65 | 0.81–0.90 | 0.694–0.704 | `MAXITERS` |
| control A, seeded | | | | | 1.49–1.61 | 0.81–0.90 | 0.654–0.711 | `MAXITERS` |
| control B | 1.84 | 0.62 | 0.699 | `MAXITERS` | 1.88 | 0.55 | 0.972 | `SUCCESS`, stationary |
| control B, seeded | | | | | 1.51–1.98 | 0.62–0.78 | 0.749–0.937 | `MAXITERS` or `SUCCESS`, stationary |
| non-separable | 1.56 | 0.90 | 0.438 | `MAXITERS` | 1.51–1.52 | 0.93–0.94 | 0.520 | `LINESEARCH_FAILED` |
| control C | 1.88 | 0.54–0.55 | 0.667–0.668 | `LINESEARCH_FAILED` | 2.04 | 0.54–0.55 | 0.713–0.714 | `LINESEARCH_FAILED` |

Next, [charge-conserving reweighting](@ref projection-charge) on 32 periodic cubic B-splines
replaces ``w^*`` against the pre-remap grid charge (which retains the charge deficit of the hole).
Newton's method converges in at most 16 iterations with final residual at most ``8.5 \cdot
10^{-14}``. The second table lists the pre-correction charge residual relative to ``\max_i \rho_i``,
the post-correction empty disk and fill, and ``\max_a \lvert \ln(w'_a / w^*_a) \rvert``:

|  | ``x_h = \pi/2``: charge | disk | fill | ``\max\lvert\ln\rvert`` | ``x_h = \pi``: charge | disk | fill | ``\max\lvert\ln\rvert`` |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|
| ``\theta = 0`` | ``9.1 \cdot 10^{-3}`` | 1.84 | 0.51 | 0.014 | ``4.2 \cdot 10^{-3}`` | 1.91 | 0.47 | 0.008 |
| weight-dependent | ``8.9 \cdot 10^{-2}`` | 1.48 | 0.78 | 0.175–0.176 | ``4.4 \cdot 10^{-2}``–``5.6 \cdot 10^{-2}`` | 1.37–1.48 | 0.74–0.82 | 0.136–0.165 |
| weight-dependent, at the saddle | | | | | ``4.2 \cdot 10^{-3}`` | 1.84 | 0.47 | 0.008 |
| weight-dependent, seeded | | | | | ``5.6 \cdot 10^{-2}``–``6.2 \cdot 10^{-2}`` | 1.32–1.41 | 0.74–0.78 | 0.153–0.168 |
| control A | ``2.7 \cdot 10^{-2}`` | 1.66 | 0.70 | 0.057 | ``4.3 \cdot 10^{-2}``–``4.9 \cdot 10^{-2}`` | 1.58–1.68 | 0.55 | 0.095–0.108 |
| control A, seeded | | | | | ``4.5 \cdot 10^{-2}``–``5.2 \cdot 10^{-2}`` | 1.50–1.74 | 0.50–0.55 | 0.102–0.116 |
| control B | ``2.8 \cdot 10^{-2}`` | 1.83 | 0.47 | 0.061–0.062 | ``4.2 \cdot 10^{-3}`` | 1.86 | 0.47 | 0.008 |
| control B, seeded | | | | | ``1.6 \cdot 10^{-2}``–``2.1 \cdot 10^{-2}`` | 1.45–1.96 | 0.46–0.78 | 0.047–0.071 |
| non-separable | ``9.1 \cdot 10^{-2}`` | 1.57 | 0.70 | 0.166 | ``6.4 \cdot 10^{-2}`` | 1.55–1.56 | 0.70 | 0.169 |
| control C | ``3.2 \cdot 10^{-2}`` | 1.85–1.86 | 0.54–0.55 | 0.071 | ``1.8 \cdot 10^{-2}`` | 2.05–2.06 | 0.54–0.55 | 0.053 |

Across every run, ``\lvert \Delta P \rvert / \sum_a \lvert p_a \rvert < 10^{-15}`` and total
weight is conserved to machine precision. Eight physical lessons emerge:

1. **Weight dependence drives hole filling at ``x_h = \pi/2``.** After 40 iterations, the
   weight-dependent kick–drift map reaches empty disk ``1.43`` (tighter than the targets' ``1.58``)
   and fill ``0.90``, whereas area-preserving control B leaves the empty disk at ``1.84``,
   identical to reweighting alone.
2. **Saddle versus symmetry breaking at ``x_h = \pi``.** On the mirror-symmetric saddle from
   ``\theta = 0``, the weight-dependent kick–drift map leaves the hole open (``1.81``, fill
   ``0.47``). Once rounding or a seeded start (seeds 101–105) breaks reflection symmetry, kicks and
   drifts fill the hole (empty disk ``1.35``–``1.45``, fill ``0.97``–``1.06``) while keeping the
   mirror ellipse at ``(\pi, -1.2)`` intact (empty disk ``0.76``–``0.87``).
3. **Gauge reweighting alone moves markers in ``v``.** Even at ``\theta = 0``, setting
   ``v'_a = v_a w_a / w^*_a`` shifts markers partially into the hole (fill ``0.47``–``0.51``).
4. **Control A deforms without compressing in ``(x, p)``.** Because control A is weight-independent
   in ``(x, p)``, it preserves the hole's canonical area ([holes persist](@ref holes-persist)),
   yet mapping back through ``v = p / (m w)`` acts differently on different weights and partially
   shrinks the ``(x, v)`` empty disk.
5. **Lumped-projection tail errors.** Replacing the exact ``f`` by the lumped ``32 \times 33`` hat
   projection yields root-mean-square relative weight errors of ``0.10``, ``0.17``, ``0.13``, and
   ``0.21`` in the velocity bands ``[0, 1)``, ``[1, 2)``, ``[2, 3)``, and ``[3, 4)`` at
   ``x_h = \pi`` (maxima up to ``0.96``; [`projected_weight_errors`](@ref)), and ``0.10``,
   ``0.18``, ``0.13``, and ``0.22`` at ``x_h = \pi/2``. The gauge step passes these errors directly
   into velocity errors of the same size.
6. **Non-separable stages fill from ``\theta = 0`` at both locations.** Without ``\pm v``
   coupling, the non-separable map fills the hole directly from ``\theta = 0`` at ``x_h = \pi``
   (``1.51``–``1.52``, fill ``0.93``–``0.94``) and at ``x_h = \pi/2`` (``1.56``, fill ``0.90``),
   whereas area-preserving control C fails to fill at either location (``1.88``–``2.04``, fill
   ``0.54``–``0.55``).
7. **Cost and midpoint sensitivity.** The non-separable stages saturate their 50-iteration
   fixed-point cap at the fitted ``\theta``; one map evaluation takes ``0.20``–``0.34`` s versus
   ``0.004``–``0.007`` s for kicks and drifts (and fits take ``67``–``411`` s in the full script).
   The linearised tangent sensitivities match forward-mode AD along random directions to relative
   error ``2.3 \cdot 10^{-13}`` ([`nonseparable_sensitivity_error`](@ref)), whereas omitting the
   centroid/boost Schur terms incurs error at least ``2.9 \cdot 10^{-2}``.
8. **Trade-off between hole filling and exact grid charge.** Target weights ``c f`` correspond to
   the smooth density without the hole, so filling the hole adds up to ``9 \%`` of ``\max_i \rho_i``
   in the hole's spatial columns. Enforcing the pre-remap grid charge adjusts weights by up to
   ``16 \%``, shifts velocities inversely, and reduces the hole fill to between ``0.70`` and
   ``0.82`` across both hole locations and both weight-dependent and non-separable maps (while
   changing the empty disk by less than ``0.07``).

### Visualisations of the hole-filling experiment

```@example experiments
using ParticleRemapping, CairoMakie, Random
Random.seed!(20261119)
variants = (:weight_dependent, :non_separable, :control_C)
pi2 = hole_filling_experiment(; hole_x = π / 2, variants)
pi1 = hole_filling_experiment(; hole_x = π, variants)
plot_hole_filling(pi2)
```

Hole filling at ``x_h = \pi/2``: markers near the hole (dashed ellipse) coloured and sized by
weight; panels (g) and (h) show (e) and (f) after charge-conserving reweighting.

```@example experiments
plot_hole_filling(pi1)
```

Hole filling at ``x_h = \pi``, same layout.

```@example experiments
plot_charge_correction(pi2, pi1; labels = ["x_h = π/2", "x_h = π"])
```

Charge-conserving reweighting after the non-separable map: (a) grid charge of target weights
(lines) and corrected weights (dots) versus reference charge; (b) log-weight adjustment
``\ln(w' / w^*)`` per marker.

```@example experiments
plot_target_flow(pi1.problem, pi1.targets; window = (π - 1.2, π + 1.2, 0, 2.4))
```

Moser target flow near the hole at ``x_h = \pi`` (fill ``0.86``; [`plot_target_flow`](@ref)).

```@example experiments
plot_hole_stages(remap_states(experiment_remap(pi2, :weight_dependent)...), pi2.problem.hole)
```

Kick–drift stages at ``x_h = \pi/2`` before the map, after each kick and drift, after target
reweighting, and after charge-conserving reweighting ([`experiment_remap`](@ref),
[`plot_hole_stages`](@ref)).

```@example experiments
plot_hole_stages(remap_states(experiment_remap(pi1, :non_separable)...), pi1.problem.hole;
    columns = 5)
```

Non-separable implicit-midpoint stages at ``x_h = \pi``.

```@example experiments
for (e, v, name) in ((pi1, :non_separable, "remap-non-separable-pi.mp4"),
    (pi2, :weight_dependent, "remap-kick-drift-pi2.mp4"))
    animate_stages(name, remap_frames(experiment_remap(e, v)...); period = (0, 2π),
        decorate! = (ax, _) -> plot_hole_outline!(ax, e.problem.hole))
end
nothing # hide
```

```@raw html
<video src="./remap-non-separable-pi.mp4" controls loop muted playsinline style="width:100%"></video>
<video src="./remap-kick-drift-pi2.mp4" controls loop muted playsinline style="width:100%"></video>
```

## [Target weights after a push](@id projection-push-test)

To test target weights when ``f(T)`` is no longer known analytically,
[`dlra_weights_experiment`](@ref) advects the markers of the ``x_h = \pi`` hole problem along the
characteristics of ``\partial_t f + v \partial_x f + E(x) \partial_v f = 0`` with
``E(x) = -0.15 \sin x`` up to ``T = 3``. Marker weights remain constant along characteristics,
speeds reach ``3.95``, and the hole shears without filling. Backward characteristics yield the
exact reference ``f(T) = f_0 \circ \Phi_{-T}``, while the [BUG integrator](@ref projection-bug)
evolves ``f_r`` on ``64 \times 256`` grid points of ``[0, 2\pi) \times [-6, 6]`` with
``\Delta t = 0.01`` starting from `rmin = 4`.

Each weight source — exact ``f(T)``, ``f_r`` at four truncation tolerances ``\vartheta``, fixed
rank 1, and lumped hat projection — feeds the non-separable map followed by charge-conserving
reweighting. No target weight turns negative in any run. The first table lists the rank, mass
error, and RMS relative weight error ``w^* / (c f(T)) - 1`` by velocity band
([`weight_errors_by_band`](@ref)):

| source | rank | mass error | ``\lvert v\rvert < 1`` | ``[1, 2)`` | ``[2, 3)`` | ``[3, 4)`` |
|:--|--:|--:|--:|--:|--:|--:|
| ``\vartheta = 10^{-3}`` | 4 | ``1.1 \cdot 10^{-3}`` | ``3.0 \cdot 10^{-2}`` | ``7.5 \cdot 10^{-2}`` | ``1.2 \cdot 10^{-1}`` | ``2.0 \cdot 10^{-1}`` |
| ``\vartheta = 10^{-4}`` | 7 | ``8.5 \cdot 10^{-5}`` | ``3.1 \cdot 10^{-3}`` | ``1.3 \cdot 10^{-2}`` | ``4.1 \cdot 10^{-2}`` | ``1.2 \cdot 10^{-1}`` |
| ``\vartheta = 10^{-5}`` | 10 | ``4.2 \cdot 10^{-6}`` | ``2.7 \cdot 10^{-4}`` | ``1.3 \cdot 10^{-3}`` | ``5.5 \cdot 10^{-3}`` | ``2.0 \cdot 10^{-2}`` |
| ``\vartheta = 10^{-6}`` | 13 | ``1.9 \cdot 10^{-7}`` | ``2.3 \cdot 10^{-5}`` | ``8.7 \cdot 10^{-5}`` | ``5.8 \cdot 10^{-4}`` | ``2.9 \cdot 10^{-3}`` |
| rank one | 1 | below ``10^{-12}`` | ``1.5 \cdot 10^{-1}`` | ``1.8 \cdot 10^{-1}`` | ``1.4 \cdot 10^{-1}`` | ``1.8 \cdot 10^{-1}`` |
| projection | | | ``4.1 \cdot 10^{-2}`` | ``1.1 \cdot 10^{-1}`` | ``8.4 \cdot 10^{-2}`` | ``2.0 \cdot 10^{-1}`` |

The second table reports the global empty disk ([`largest_empty_disk`](@ref)), sheared-hole fill,
and density discrepancy ([`density_discrepancy`](@ref)) before and after charge-conserving
reweighting (pushed markers prior to remapping have empty disk ``1.38``, fill ``0``, density
discrepancy ``0.099``):

|  | with ``w^*``: empty disk | fill | density | charge-conserving: empty disk | fill | charge | ``\max\lvert\ln\rvert`` | stop |
|:--|--:|--:|--:|--:|--:|--:|--:|:--|
| ``f(T)`` | 1.05 | 0.82 | 0.113 | 1.066 | 0.74 | ``2.4 \cdot 10^{-2}`` | 0.035–0.036 | `MAXITERS` |
| ``\vartheta = 10^{-3}`` | 1.43 | 1.13 | 0.308–0.309 | 1.52–1.53 | 1.21 | ``3.3 \cdot 10^{-2}`` | 0.039 | `LINESEARCH_FAILED` |
| ``\vartheta = 10^{-4}`` | 1.23 | 1.01 | 0.317 | 1.27 | 0.936 | ``1.7 \cdot 10^{-2}`` | 0.027 | `LINESEARCH_FAILED` |
| ``\vartheta = 10^{-5}`` | 1.05 | 0.86 | 0.114 | 1.064 | 0.74 | ``2.4 \cdot 10^{-2}`` | 0.032 | `MAXITERS` |
| ``\vartheta = 10^{-6}`` | 1.05 | 0.82 | 0.113 | 1.066 | 0.78 | ``2.5 \cdot 10^{-2}`` | 0.035 | `LINESEARCH_FAILED` |
| rank one | 1.06 | 0.975 | 0.332 | 2.74 | 0.90 | ``1.75 \cdot 10^{-1}`` | 0.258 | `LINESEARCH_FAILED` |
| projection | 2.96–2.97 | 0.35 | 0.519 | 3.05 | 0.31 | ``7.9 \cdot 10^{-2}`` | 0.0986 | `LINESEARCH_FAILED` |

In every run, relative momentum error and post-correction grid-charge residual stay below
``10^{-12}``. At ``\vartheta \leq 10^{-5}`` (ranks 10–13, about ``0.1`` s per BUG solve), the
low-rank target weights match the exact ``f(T)`` remap closely (empty disk ``1.05``, density
deviation ``0.113``–``0.114``). At ``\vartheta = 10^{-4}`` the core error is only
``3.1 \cdot 10^{-3}``, yet the ``1.2 \cdot 10^{-1}`` tail error nearly triples the density
discrepancy through the gauge step; the lumped projection degrades the empty disk to
``2.96``–``2.97`` and rank 1 degrades it to ``2.74`` after charge reweighting. Because this test
uses a weak prescribed 1D field, self-consistent fields and ``d = 3`` remain open.

```@example experiments
using ParticleRemapping, CairoMakie, Random
Random.seed!(20261119)
push = dlra_weights_experiment(; fit = ("ϑ = 1e-6",))
plot_dlra_weights(push)
```

Target weights after a push: (a) pushed markers and sheared hole; (b) remapped markers with
``\vartheta = 10^{-6}`` after charge-conserving reweighting; (c) ``f_r - f(T)`` at
``\vartheta = 10^{-4}``; (d) numerical rank versus time; (e) relative target-weight error versus
``\lvert v^* \rvert``.

```@example experiments
animate_dlra("dlra.mp4", dlra_push_frames(push), push.grid)
nothing # hide
```

```@raw html
<video src="./dlra.mp4" controls loop muted playsinline style="width:100%"></video>
```

Evolution of the low-rank density at ``\vartheta = 10^{-4}`` and the markers along the push
([`dlra_push_frames`](@ref)).
