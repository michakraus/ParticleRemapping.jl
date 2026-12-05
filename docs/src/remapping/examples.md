# [Clustered markers and a separable density](@id remap-examples)

```@meta
CurrentModule = ParticleRemapping.Remapping
```

This page examines the two chapter-specific numerical experiments in detail, each with its
diagnostics table, summary figure, and animation. The first extends the clustered-marker gauge
rezoning of the [overview page](@ref remap-overview) across constraint sets and follows its
homotopy up to the curvature fold; the second scales the separable-density canonical transport to
``2 \times 10^5`` markers and contrasts the identity, the admissible cotangent lift, and an
inadmissible lift. Reproducibility scripts and automated table checks are catalogued in
[Verification](@ref remap-verification).

## [The gauge rezoning of clustered markers](@id remap-gauge-example)

[`gauge_rezoning_setup`](@ref) applies the [gauge rezoning algorithm](@ref remap-gauge-algorithm)
to ``N = 6400`` markers on ``N_g = 16`` nodes of ``[0, 2\pi)`` with ``m = 1``. The setup solves
the full sparse KKT system (`solver = :kkt`, agreeing with the default `solver = :schur` to
round-off along the entire path; see [Verification](@ref remap-verification)), with
``\Delta\tau_0 = 0.05`` and ``\Delta\tau_{\min} = 10^{-3}``. Marker positions are uniform, while in
each cell the velocities cluster around six random centres in ``[-4, 4]`` with standard deviation
``0.08``—an extreme model of the velocity filamentation produced by long-time kinetic runs. Marker
weights follow ``w_a \propto f(x_a, v_a) + \text{const}`` for the two-stream density
[`two_stream_density`](@ref). Velocity evenness is measured by the mean, over all cell-and-sign
groups, of the ratio of the largest gap to the mean gap between consecutive sorted speeds
([`mean_gap_ratio`](@ref)); equispaced speeds have ratio ``1``.

|                                     | ``\mathcal{K} = \{0, 2\}`` | ``\mathcal{K} = \{0, 2, 3\}`` | unconstrained |
|:------------------------------------|:---------------------------|:------------------------------|:--------------|
| homotopy parameter ``\tau`` reached | 0.594                      | 0.402                         | 1             |
| largest/mean gap (before: 77.5)     | 27.5                       | 39.2                          | 1.00          |
| charge residual                     | ``2.6 \times 10^{-15}``    | ``2.6 \times 10^{-15}``       | 0.45          |
| kinetic energy residual             | ``1.9 \times 10^{-15}``    | ``3.5 \times 10^{-15}``       | –             |
| current residual                    | ``1.2 \times 10^{-16}``    | –                             | –             |
| change of ``\mathcal{M}_i^{(3)}``   | 0.22                       | ``7.5 \times 10^{-16}``       | –             |
| range of ``\lambda_a``              | ``[0.29, 8.1]``            | –                             | –             |

*Velocity rezoning by the gauge step. Residuals are maxima over grid nodes relative to
``\mathcal{M}_i^{(k)}[w, |v|]``. At the end of the ``\mathcal{K} = \{0, 2\}`` continuation, the
smallest curvature ``H_a / w_a`` is ``8.5 \times 10^{-4}``, down from ``s^{-2} = 1`` at
``\tau = 0``.*

Constrained rezoning cuts the gap ratio by nearly a factor of three while holding every constrained
moment to round-off. Every canonical momentum ``p_a = m W_a V_a`` holds to relative error
``2 \times 10^{-16}``, and every velocity sign is preserved. By contrast, applying the
unconstrained targets reaches gap ratio ``1.00`` at the price of a ``45\,\%`` error in nodal
charge, confirming that the constraints are essential. Adding the third-moment constraint
``k = 3`` shrinks the reachable continuation parameter from ``\tau = 0.594`` to ``\tau = 0.402``.
Unlike the [eight-marker example](@ref remap-eight-example), the continuation terminates at a fold
of the solution branch: with hundreds of tightly clustered markers per node far from their targets,
one marker's diagonal curvature ``H_a / w_a`` approaches zero first, triggering the mechanism
derived in the [single-constraint fold analysis](@ref remap-charge-example).

```@example experiments
using ParticleRemapping, CairoMakie
set_theme!(remap_theme())
setup = gauge_rezoning_setup()
mk, grid = setup.markers, setup.grid
result = remap(setup.method, mk)
relres(after, k) = maximum(abs.(grid_moment(grid, after, k) .- grid_moment(grid, mk, k)) ./
                           grid_moment(grid, mk.x, abs.(mk.v), mk.w, k))
(τ = result.info.τ, min_curvature = result.info.min_curvature,
    gap = (mean_gap_ratio(grid, mk.x, mk.v), mean_gap_ratio(grid, mk.x, result.markers.v)),
    charge = relres(result.markers, 0), energy = relres(result.markers, 2),
    current = relres(result.markers, 1), third_moment = relres(result.markers, 3),
    λ = extrema(exp.(result.info.μ)))
```

Inspecting the continuation history shows the accepted ``\tau`` values and the final rejected
attempts that halve ``\Delta\tau`` until ``\Delta\tau < \Delta\tau_{\min}``:

```@example experiments
h = result.info.history
(accepted = [round(e.τ; digits = 3) for e in h if e.accepted],
    rejected = [round(e.τ; digits = 4) for e in h if !e.accepted])
```

```@example experiments
plot_gauge_experiment(mk, result)
```

*Gauge rezoning of clustered markers, ``\mathcal{K} = \{0, 2\}``. (a), (b) Markers in ``(x, v)``
before and after rezoning, coloured and sized by weight. (c) Distribution of stretches
``\lambda_a``. (d) Largest-to-mean speed gap ratio per cell-and-sign group before versus after; the
dashed line marks the identity.*

The animation zooms into the first two cells along a finer continuation (``\Delta\tau_0 = 0.01``),
which reaches the same fold at ``\tau = 0.594`` in 61 accepted steps. Every frame is a gauge step
([`remap_frames`](@ref ParticleRemapping.remap_frames)): markers glide vertically along their fixed
``x_a`` rays, losing weight as they speed up and gaining weight as they slow down:

```@example experiments
fine = remap(gauge_rezoning_setup(; dτ0 = 0.01).method, mk)
sel = findall(<(2grid.Δx), mk.x)
zoom = [RemapStage(Markers(f.markers.x[sel], f.markers.v[sel], f.markers.w[sel]; m = mk.m),
            "cells 1 and 2, " * f.label)
        for f in remap_frames(setup.method, mk, fine; frames_per_step = 2)]
vl = 1.05maximum(abs, fine.markers.v[sel])
animate_stages("remapping-gauge-homotopy.mp4", zoom; window = (0, 2grid.Δx, -vl, vl))
(accepted = count(h -> h.accepted, fine.info.history) - 1, τ = fine.info.τ)
```

```@raw html
<video src="./remapping-gauge-homotopy.mp4" controls loop muted playsinline style="width:100%"></video>
```

## [The canonical transport of a separable density](@id remap-transport-example)

[`quantile_matching_setup`](@ref) samples ``N = 2 \times 10^5`` equal-weight markers from the
separable density ``f(x, v) = (1 + 0.4 \cos x) \, e^{-v^2/2} / \sqrt{2\pi}`` on ``[0, 2\pi)``
with ``16`` cells and ``m = 1``—the density of the [closed-form example](@ref remap-lift-example).
The admissible canonical map is the cotangent lift with ``a = J^{-1/2}`` at ``t = 1.5``, which
displaces markers by up to ``1.85`` in ``x``. The inadmissible comparison is the cotangent lift
with ``a = 1 + 0.5 \cos x``. Representation accuracy is measured by [`binned_weight_error`](@ref):
the relative ``L^1`` discrepancy between binned marker weights and exact bin integrals of ``f`` on
``16`` spatial cells times ``24`` velocity bins over ``[-4, 4]``.

| configuration                                     | binned ``L^1`` error | largest ``\lvert R_c^s \rvert`` |
|:--------------------------------------------------|:---------------------|:--------------------------------|
| original markers (sampling noise)                 | 0.0273               | –                               |
| ``\psi = \mathrm{id}``, then matching             | 0.0113               | 0.038                           |
| admissible ``\psi``, then matching                | 0.0117               | 0.035                           |
| admissible ``\psi``, old weights kept (``W = w``) | 0.2605               | –                               |
| inadmissible ``\psi``, then matching              | 1.277                | 5.4                             |

*Canonical transport with current-quantile matching.*

After the admissible lift, current-quantile matching reduces the binned ``L^1`` error below the
Monte Carlo sampling noise of the initial ensemble because it places velocities directly onto exact
quantiles of ``f``. Keeping the old weights (``W = w``) after the exact same canonical map yields
an error nearly ten times the sampling noise, demonstrating that the gauge step is indispensable.
After the inadmissible lift, the discrete compatibility residual ``|R_c^s|`` jumps to ``5.4``,
directly signalling the violation of ``J(\varphi_t)\varphi_t'^2 = J``, and the density
representation collapses. Under the admissible map, the sampled cell marker counts and cell charges
closely track the closed-form predictions ``(J(x) J(X))^{1/2}`` and ``J(X)`` derived in
[Canonical transport with consistent weights](@ref remap-lift-example).

```@example experiments
transport = quantile_matching_setup()
experiment = quantile_matching_experiment(transport)
err(m) = binned_weight_error(transport.target, transport.grid, m.x, m.v, m.w)
(original = err(experiment.original),
    identity = (err(experiment.identity.markers), experiment.identity.info.max_residual),
    admissible = (err(experiment.admissible.markers), experiment.admissible.info.max_residual),
    kept = err(experiment.kept),
    inadmissible = (err(experiment.inadmissible.markers),
        experiment.inadmissible.info.max_residual))
```

```@example experiments
plot_lift_example(transport, experiment)
```

*The closed-form lift and numerical experiment. (a) Characteristics of the admissible lift
``a = J^{-1/2}``. (b) At ``t = 1.5``: represented density ``J(X)``, marker density
``(J(x)J(X))^{1/2}``, and weight ratio ``1/\varphi'`` (lines), together with normalised sampled
marker counts (circles) and cell charges (triangles). (c) Discrete compatibility residual ``R_c^s``
per cell for the admissible versus inadmissible lift. (d) Velocity marginal in cell 5: exact, after
matching, with old weights kept, and after the inadmissible lift.*

The animation advances the admissible lift from ``t = 0`` to ``t = 1.5``, applying current-quantile
matching at every frame ([`lift_matching_frames`](@ref)), and displays every 50th marker coloured
and sized by weight: markers flow through ``x``, weights adjust continuously, and cell charges
remain locked to ``J``:

```@example experiments
frames = lift_matching_frames(transport)
animate_lift_matching("remapping-ex3-lift.mp4", frames, transport); nothing # hide
```

```@raw html
<video src="./remapping-ex3-lift.mp4" controls loop muted playsinline style="width:100%"></video>
```
