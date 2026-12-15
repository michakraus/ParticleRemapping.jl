# [Algorithm](@id projection-algorithm)

```@meta
CurrentModule = ParticleRemapping.Projection
```

Putting the pieces of [Construction](@ref projection-construction) together, one remap of ``N``
markers ``(x_a, v_a, w_a)_{a=1}^N`` in ``\Omega = [0, L)^d \times [-V, V]^d`` executes six steps in
order:

1. **Project.** Compute the lumped projections ``f_h`` (represented density) and ``g_h`` (marker
   density) on the hat basis `projection`.
2. **Targets.** Form the target marker density ``g^*_h`` (uniform ``\bar{g}`` for
   `target_exponent = 0`, or ``g^*_h \propto (f_h + \delta \max f_h)^a`` for ``a > 0`` with
   optional positivity floor `moser_floor` ``\delta \ge 0``), solve the five-point Poisson problem
   ``\Delta_h \phi = g_h - g^*_h``, and integrate the Moser flow from ``t = 0`` to ``t = 1``
   (optionally clamping intermediate velocity stages to ``[-V, V]`` when `clamp_box = true`) to
   obtain lifted targets ``y^*_a = (x^*_a, v^*_a)``. Compute consistent target weights
   ``w^*_a = c \, f(y^*_a) / g^*_h(y^*_a)`` (from ``f_h`` or a supplied `density`) and target
   momenta ``p^*_a = m w^*_a v^*_a``.
3. **Lift and parametrise.** Keep the lifted positions ``x_a``, compute ``w_{\mathrm{tot}}`` and
   ``\alpha_a = w_a / w_{\mathrm{tot}}``, and construct the tensor-product cubic B-spline basis in
   ``(\xi, v, \ln w)``. If all incoming weights are equal, the ``\ln w`` basis falls back to the
   unit interval ``[\ln w, \ln w + 1]``, so every marker evaluates the same weight-independent
   mean-field slice of the stage Hamiltonians.
4. **Fit.** Minimise the regularised lifted least-squares objective ``J(\theta)`` (measuring the
   velocity residual with target weights for `fit_weights = :target` or incoming marker weights for
   `fit_weights = :input`, and including the kinetic-energy residual row when `energy_weight > 0`)
   using `GaussNewton(; globalization = DogLeg())` with exact analytic stage sensitivities and hat
   cell widths ``\ell_x = L / n_X`` and ``\ell_v = 2 V / (n_V - 1)``, starting from ``\theta = 0``
   (or from a seeded normal perturbation when `seed` is set).
5. **Apply the canonical map.** Advance ``(x_a, p_a)`` through ``R_\theta`` at the old weights
   ``w_a`` to obtain ``(x^S_a, p^S_a)``.
6. **Reweight (gauge step).** Wrap positions periodically and assign the new weights at fixed
   canonical momentum: ``(x'_a, p'_a, w'_a) = (x^S_a \bmod L, p^S_a, w^*_a)`` (retaining incoming
   weights ``w'_a = w_a`` when `fit_weights = :input`) and ``v'_a = p'_a / (m w'_a)`` — replacing
   those weights by the exponentially tilted weights of
   [charge-conserving reweighting](@ref projection-charge) when `charge` is attached, projecting
   weights onto linear-hat charge and global kinetic energy via
   [`gauge_moment_project`](@ref ParticleRemapping.gauge_moment_project) when wrapped in
   `ParticleRemapping.GaugeProjectedRemap`, or matching periodic cubic B-spline
   ``(M^{(0)}, M^{(1)}, M^{(2)})`` at preserved velocities via
   [variable-weight cubic B-spline moment squeeze](@ref remap-weighted-moment-squeeze) when wrapped
   in `ParticleRemapping.WeightedMomentSqueeze`.

## Running with the lumped projection

[`remap`](@ref) with [`KickDriftRemap`](@ref) executes steps 1–6 for ``1\text{D}1\text{V}``
[`Markers`](@ref ParticleRemapping.Markers); [`NonSeparableRemap`](@ref) substitutes
[non-separable implicit-midpoint stages](@ref projection-nonseparable) in steps 3–5, and the
keyword `charge` attaches [`ChargeConservingReweighting`](@ref) in step 6.

Whereas the overview [example](@ref projection-example) supplies the exact density to isolate the
canonical map, the run below uses the default **lumped projection** (`density = nothing`) on the
same 144 markers of [`wave_example`](@ref ParticleRemapping.wave_example), with ``16 \times 17``
hat functions, `target_exponent = 0.25`, and a budget of 10 fit iterations (`MAXITERS`). At the
default `target_exponent = 0` (uniform targets over the whole box), some targets land in empty hat
cells where ``f_h = 0``, so `remap` refuses the zero target weights with a `DomainError`.

```@example construction
using ParticleRemapping, CairoMakie, Random
Random.seed!(20261119)
ex = wave_example()
result = remap(KickDriftRemap(; L = ex.L, V = ex.V, projection = HatProjection(16, 17),
    maxit = 10, target_exponent = 0.25), ex.markers)
(; objective_ratio = result.info.objective_ratio, iterations = result.info.iterations,
    code = result.info.status.code, momentum_change = result.info.momentum_change,
    weight_change = result.info.weight_change)
```

```@example construction
plot_remap(ex.markers, result.markers;
    titles = ("(a) before", "(b) after the remap, lumped projection"), period = (0, ex.L))
```

Notice how projection errors in ``f_h`` pass directly into post-remap velocities through the gauge
step ``v'_a = p'_a / (m w^*_a)`` ([reweighting](@ref projection-final-reweighting)).

## The steps of the map

Attaching [`ChargeConservingReweighting`](@ref)`(ex.L, 12)` to the kick–drift map on
[`wave_example`](@ref ParticleRemapping.wave_example) (`HatProjection(16, 17)`,
`target_exponent = 0.25`, 10 iterations ending on `MAXITERS`) lets us inspect every intermediate
state via [`remap_states`](@ref ParticleRemapping.remap_states): before the map, after each kick
and drift (with velocities ``p / (m w)`` at the old weights), after target reweighting, and after
charge-conserving reweighting, displayed on ``|v| \leq 3``:

```@example construction
method = KickDriftRemap(; L = ex.L, V = ex.V, projection = HatProjection(16, 17), maxit = 10,
    density = (xs, vs) -> ex.density.(xs, vs), target_exponent = 0.25,
    charge = ChargeConservingReweighting(ex.L, 12))
r_charge = remap(method, ex.markers)
plot_stages(remap_states(method, ex.markers, r_charge); columns = 4, period = (0, ex.L),
    window = (0, ex.L, -ex.V, ex.V))
```

Each kick shifts markers vertically in ``v``, each drift shifts them horizontally in ``x``, target
reweighting rescales velocities by ``w_a / w^*_a``, and charge-conserving reweighting adjusts them
by ``w^*_a / w'_a`` to match the original grid charge exactly.
