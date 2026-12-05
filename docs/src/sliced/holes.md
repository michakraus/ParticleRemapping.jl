# [Hole filling](@id sliced-holes)

```@meta
CurrentModule = ParticleRemapping.SlicedRedistribution
```

This page isolates what the sliced lifts ``\Psi_p \circ \Psi_q`` accomplish on their own, without
the weight squeeze, on two geometric hole-filling tests: the 1D-1V checkerboard (paired with a
one-slice marginal control) and a 2D-2V hole between axes that per-axis slices cannot detect. The
full four-stage remap of the checkerboard appears on the
[numerical experiments](@ref sliced-experiments) page.

## [The lifts on the checkerboard](@id sliced-checkerboard)

[`checkerboard_experiment`](@ref) places ``N = 400`` equal-weight markers (``w_a = 1/400``,
``m = 1``) uniformly in quadrants ``Q_1 = [0, 1)^2`` and ``Q_3 = [-1, 0)^2``, leaving ``Q_2`` and
``Q_4`` completely empty while both one-dimensional marginals remain uniform on ``[-1, 1]``. Only
the lifts ``\Psi_p \circ \Psi_q`` act, with ``\beta_{\mathrm{mean}} = 0.80``,
``\beta_{\mathrm{intra}} = 0.85``, and unchanged weights:

| map | ``Q_1`` | ``Q_2`` | ``Q_3`` | ``Q_4`` | largest ``\lvert x \rvert`` | largest ``\lvert v \rvert`` |
|:--|--:|--:|--:|--:|--:|--:|
| before | 200 | 0 | 200 | 0 | 1.00 | 1.00 |
| sliced lifts, ``B_v = 10``, ``B_x = 20`` | 98 | 101 | 112 | 89 | 1.28 | 1.04 |
| one slice for each lift (control) | 200 | 0 | 200 | 0 | 6.77 | 1.79 |

Verification thresholds require ``Q_2 + Q_4 < 20`` for the one-slice control and
``65 \le Q_k \le 135`` for the sliced lifts ([verification](@ref sliced-verification)). Within each
velocity slice, the positions lie strictly on one side of ``x = 0``, so ``\Psi_q`` spreads them
across ``[-1, 1]`` and populates ``Q_2`` and ``Q_4`` nearly evenly. By contrast, the one-slice
control sees only the already-uniform marginals and leaves every marker in its original quadrant.

The one-slice control also illustrates an important linear-algebraic distinction between operator
norms. By the [sliced-lift proposition](@ref sliced-lift-structure), the minimum eigenvalue of
``\nabla^2 S`` is bounded below by ``1 - \beta_{\mathrm{intra}} = 0.15``, which bounds the
**``\ell^2`` operator norm** of the inverse Hessian:

```math
\lVert (\nabla^2 S)^{-1} \rVert_2 \le \frac{1}{1 - \beta_{\mathrm{intra}}} = \frac{1}{0.15} \approx 6.67 .
```

This is an ``\ell^2`` norm bound, **not** a coordinatewise ``\ell^\infty`` bound (for an
``N \times N`` matrix, ``\lVert A \rVert_\infty`` can exceed ``\lVert A \rVert_2`` by up to
``\sqrt{N}``). In the one-slice control, ``\lVert (\nabla^2 S_2)^{-1} \rVert_2 = 6.67`` respects
the spectral bound while ``\lVert (\nabla^2 S_2)^{-1} \rVert_\infty = 12.30``, which explains why
individual marker coordinates reach ``\lvert x \rvert = 6.77 > 6.67``. Because all markers carry
equal weight, the figure colours each marker by its quadrant of origin:

```@example sliced-experiments
using ParticleRemapping, CairoMakie
set_theme!(remap_theme())
ex = checkerboard_experiment()
plot_checkerboard_filling(ex)
```

The animation follows the velocity-slice lift and position-slice lift on the frozen plan, with the
quadrant axes dashed:

```@example sliced-experiments
animate_stages("sliced-checkerboard-lifts.mp4", lift_frames(ex.plan, ex.before);
    decorate! = (ax, _) -> (hlines!(ax, [0.0]; color = :gray25, linestyle = :dash);
        vlines!(ax, [0.0]; color = :gray25, linestyle = :dash)))
nothing # hide
```

```@raw html
<video src="./sliced-checkerboard-lifts.mp4" controls loop muted playsinline style="width:100%"></video>
```

## [A hole between the axes](@id sliced-hole-between-axes)

In ``d > 1`` dimensions, each per-axis lift reads its slices and targets solely from the
two-dimensional marginal ``(x_\ell, v_\ell)``. Consequently, per-axis lifts cannot detect a hole in
the joint distribution of two distinct axes — such as ``(x_1, x_2)``, ``(v_1, v_2)``, or
``(x_1, v_2)``. The 2D-2V analogue of the [checkerboard](@ref sliced-checkerboard) makes this
concrete: 360 equal-weight markers occupy quadrants ``Q_1`` and ``Q_3`` of the ``(x_1, x_2)``
position plane with independent velocities uniform on ``[-1, 1]^2``, so every two-dimensional
marginal ``(x_\ell, v_\ell)`` is already uniform. A 1D-1V checkerboard in ``(x_1, v_1)`` with the
same marker count and slicing serves as the control:

```@example sliced-hole-between-axes
using ParticleRemapping
using Random: MersenneTwister
rng = MersenneTwister(7)
N, h = 360, 180
method = SlicedQuantileRemap(; B_v = 6, B_x = 36)
x = hcat(π .* rand(rng, 2, h), -π .* rand(rng, 2, h))
v = 2 .* rand(rng, 2, N) .- 1
before = Markers(x, v, fill(1 / N, N))
r = remap(method, before)
x1 = vcat(π .* rand(rng, h), -π .* rand(rng, h))
v1 = vcat(rand(rng, h), -rand(rng, h))
r1 = remap(SlicedQuantileRemap(; B_v = 6, B_x = 36, Vmax = 1.0),
    Markers(x1, v1, fill(1 / N, N)))
x̄ = periodic_wrap.(r.markers.x, π)
(; x1_v1_before = phase_quadrant_counts(x[1, :], v[1, :]),
    x1_x2_before = phase_quadrant_counts(x[1, :], x[2, :]),
    x1_x2_after_lifts = phase_quadrant_counts(r.info.q̂[1, :], r.info.q̂[2, :]),
    x1_x2_after_remap = phase_quadrant_counts(x̄[1, :], x̄[2, :]),
    control_x1_v1_after_lifts = phase_quadrant_counts(r1.info.q̂, r1.info.p̂))
```

The per-axis lifts leave nearly all markers in ``Q_1`` and ``Q_3`` of ``(x_1, x_2)``, whereas the
same lifts fill the ``(x_1, v_1)`` checkerboard cleanly. After the full remap, the ``(x_1, x_2)``
quadrant counts appear more even — not because of the lifts, but because the ``2d``-dimensional
kernel density ratio assigns small multipliers ``\mu_a`` to slots near empty regions and the
squeeze ``T_\mu`` displaces those markers far from their anchors across the periodic box
([limitations](@ref sliced-limitations)). The [verification ledger](@ref sliced-verification)
records the automated quadrant checks for both cases.

The animation follows this 2D-2V remap projected onto the ``(x_1, x_2)`` position plane through the
velocity lift, position lift, weight squeeze, and gauge step:

```@example sliced-hole-between-axes
using CairoMakie
set_theme!(remap_theme())
animate_stages("sliced-hole-between-axes.mp4",
    position_plane_frames(remap_frames(method, before, r));
    xlabel = L"x_1", ylabel = L"x_2", window = (-π, π, -π, π))
nothing # hide
```

```@raw html
<video src="./sliced-hole-between-axes.mp4" controls loop muted playsinline style="width:100%"></video>
```
