# [One example, every method](@id basic-example)

```@meta
CurrentModule = ParticleRemapping
```

Every construction of the manual remaps the same marker ensemble on this page: the basic example of
the [standard test set](@ref standard-test-set). Each section builds its construction through
[`case_method`](@ref), applies one remap, plots the markers before and after, and animates the
canonical stages and gauge step ([`remap_frames`](@ref)). Watching all six methods act on the same
moderately filamented input exposes how their geometric mechanisms differ in phase space. Each
chapter's overview keeps its own illustrative example and links directly to its section here.

## The case

`wave_case(; N = 144, T = 5)` ([`wave_case`](@ref)) starts from the ``12 \times 12`` cell centres
of [`electric_wave_markers`](@ref) on ``[-\pi, \pi) \times [-1.4, 1.4]``, weighted by
``f_0(x, v)`` (``\sum w = 1``, ``m = 1.2``), and advances them by 100 drift–kick–drift steps of
``\Delta t = 0.05`` through the two-wave electric field of the
[long run](@ref standard-long-time) to ``T = 5``, at default seed 0 on the box ``L = 2\pi``,
``V = 3``. By ``T = 5``, the two overlapping waves have sheared the initial rectangle into curved
tongues, opening noticeable voids in the corners of ``[-\pi, \pi) \times [-3, 3]`` while keeping
every marker well inside the velocity box.

At seed 0 on ``V = 3``, every construction except spline-projection redistribution passes at
``T = 5`` (``T_b = 25`` at seed 0); across seeds 0 to 4, no rung qualifies on any box, and
``T = 5`` is the unique rung on ``V = 3`` with the fewest failing constructions — only
non-separable stages fail, at 3 of 5 seeds ([results of the benchmark](@ref standard-results)).
Positions lie in ``[-\pi, \pi)``.

```@example basic
using ParticleRemapping, CairoMakie
set_theme!(remap_theme())
case = wave_case(; N = 144, T = 5.0)
plot_markers(case.markers; title = "wave_case(; N = 144, T = 5)", period = (-π, π))
```

The constructions that take a density — kick–drift projection, non-separable stages, and canonical
transport — receive the positive density of the case, the default of [`case_method`](@ref). With
the represented density, kick–drift projection and non-separable stages throw at 5 of 5 seeds
because targets entering the unpopulated outer velocity bands receive zero represented density.

## [Kick–drift projection](@id basic-projection)

[Hamiltonian particle projection](@ref projection-index) with separable kick–drift stages, wrapped
in a [`ShiftedRemap`](@ref) that maps ``[-\pi, \pi)`` onto ``[0, 2\pi)`` for the remap and back
afterward. Because the incoming markers carry strongly varying weights (highest in the dense core,
lowest in the sheared wings), the weight-dependent kicks and drifts achieve non-zero effective
compressibility ``\operatorname{div} u = \{W, \partial_w \Psi\}`` and pull markers smoothly toward
the ``g \propto f_h^{1/4}`` Moser targets. In the animation, observe the alternating vertical kicks
and horizontal drifts at fixed weights followed by the final gauge step, which adjusts marker
weights (dot sizes and colours) and rescales velocities along ``v = p / (m w)`` while keeping the
entire ensemble inside ``\lvert v \rvert \le 2.37`` and reducing the cell-count relative standard
deviation to ``0.9385``.

```@example basic
method = case_method(:projection, case)
result = remap(method, case.markers)
plot_remap(case.markers, result.markers;
    titles = ("(a) before", "(b) after the kick–drift projection"), period = (-π, π))
```

```@example basic
animate_stages("basic-projection.mp4", remap_frames(method, case.markers, result);
    period = (-π, π))
nothing # hide
```

```@raw html
<video src="./basic-projection.mp4" controls loop muted playsinline style="width:100%"></video>
```

## [Non-separable stages](@id basic-nonseparable)

[Hamiltonian particle projection](@ref projection-index) with implicit-midpoint non-separable
stages, wrapped in a [`ShiftedRemap`](@ref). Replacing separable kicks and drifts by coupled
``(x, v)`` stages avoids the opposite-velocity expansion inherent in separable kicks, allowing each
stage to move markers diagonally toward the Moser targets within a five-iteration Gauss–Newton
budget. At seed 0, the ensemble stays inside ``\lvert v \rvert \le 2.42`` with relative standard
deviation ``1.04``; across seeds 0 to 4, 3 of 5 seeds fail under the five-iteration budget — 2 of 5
seeds (seeds 1 and 2) fail `:evenness` with cell-count spread slightly above the input, while
seed 4 reduces the cell-count spread yet fails `:outside` (1 marker outside ``V = 3``,
``\max \lvert v \rvert = 3.15``) and `:fit`. The animation scales each stage's
fitted spline parameters from zero to their final values, then executes the gauge step.

```@example basic
method = case_method(:nonseparable, case)
result = remap(method, case.markers)
plot_remap(case.markers, result.markers;
    titles = ("(a) before", "(b) after the non-separable stages"), period = (-π, π))
```

```@example basic
animate_stages("basic-nonseparable.mp4", remap_frames(method, case.markers, result);
    period = (-π, π))
nothing # hide
```

```@raw html
<video src="./basic-nonseparable.mp4" controls loop muted playsinline style="width:100%"></video>
```

## [Spline-projection redistribution](@id basic-spline)

[Spline-projection redistribution](@ref redistribution-overview), wrapped in a
[`ShiftedRemap`](@ref), on `wave_case(; N = 16, T = 5)`: 16 markers is the largest size on the wave
ladder where the construction passes on this rung. On `wave_case(; N = 144, T = 5)`, the pairwise
spline step overshoots and leaves 47 markers outside the velocity box at seed 0, failing on 5 of 5
seeds. On 16 markers, the linear parameter solve hits the relaxed KKT targets to round-off, keeping
all velocities within ``\lvert v \rvert \le 1.754``; the larger cell-count relative standard
deviation (``2.456``) reflects placing only 16 markers across 100 cells of the ``10 \times 10``
diagnostic grid rather than clustering. The animation follows the implicit-midpoint pseudo-time path
at fixed weights, then applies the gauge step to the positive KKT spline weights.

```@example basic
small = wave_case(; N = 16, T = 5.0)
method = case_method(:spline, small)
result = remap(method, small.markers)
plot_remap(small.markers, result.markers;
    titles = ("(a) before", "(b) after the spline-projection redistribution"),
    period = (-π, π))
```

```@example basic
animate_stages("basic-spline.mp4", remap_frames(method, small.markers, result);
    period = (-π, π))
nothing # hide
```

```@raw html
<video src="./basic-spline.mp4" controls loop muted playsinline style="width:100%"></video>
```

## [Gauge rezoning](@id basic-gauge)

[Gauge rezoning](@ref remap-overview) on the 16-node periodic spatial grid of the case, conserving
nodal grid charge and kinetic energy (``\mathcal{K} = \{0, 2\}``). Notice in both the static figure
and the animation that every marker moves strictly **vertically**: positions ``x_a`` and canonical
momenta ``p_a`` are invariant, so every marker slides along its hyperbola ``w_a v_a = p_a / m``
without ever crossing ``v = 0``. This closes velocity gaps within each spatial column — yielding
the tightest velocity envelope on the 144-marker case (``\lvert v \rvert \le 2.22``) while
preserving symplecticity even for state-dependent stretches — yet leaves spatial filaments intact
(relative standard deviation ``1.02``). The animation traces the accepted continuation homotopy of
the stretches from ``\tau = 0`` to ``\tau = 1``.

```@example basic
method = case_method(:gauge, case)
result = remap(method, case.markers)
plot_remap(case.markers, result.markers;
    titles = ("(a) before", "(b) after the gauge rezoning"), period = (-π, π))
```

```@example basic
animate_stages("basic-gauge.mp4", remap_frames(method, case.markers, result);
    period = (-π, π))
nothing # hide
```

```@raw html
<video src="./basic-gauge.mp4" controls loop muted playsinline style="width:100%"></video>
```

## [Canonical transport](@id basic-transport)

[Canonical transport](@ref remap-overview) with the identity canonical map ``\psi = \mathrm{id}``
on the periodic grid of the case, using the positive density of the case as its target. Like gauge
rezoning, setting ``\psi = \mathrm{id}`` keeps every position ``x_a`` and every velocity sign fixed
while solving the per-cell current-quantile matching problem for consistent weights and velocities.
Because the exact positive target density guides marker placement directly along each velocity ray,
canonical transport spreads the markers into the outer velocity wings cleanly and achieves the
smallest cell-count relative standard deviation of the six methods on this case (``0.750``, with
``\lvert v \rvert \le 2.38``) — at the price of requiring the exact positive density and conserving
total weight only up to quantile-discretisation error. The animation interpolates the identity
stage and the current-quantile gauge step.

```@example basic
method = case_method(:transport, case)
result = remap(method, case.markers)
plot_remap(case.markers, result.markers;
    titles = ("(a) before", "(b) after the canonical transport"), period = (-π, π))
```

```@example basic
animate_stages("basic-transport.mp4", remap_frames(method, case.markers, result);
    period = (-π, π))
nothing # hide
```

```@raw html
<video src="./basic-transport.mp4" controls loop muted playsinline style="width:100%"></video>
```

## [Sliced redistribution](@id basic-sliced)

[Sliced redistribution](@ref sliced-overview), with slice counts scaled by [`case_method`](@ref) to
the 144 markers and target velocity box set to the largest ``\lvert v \rvert`` of the incoming
ensemble. Unlike the single-marker maps above, the velocity-slice and position-slice quantile
cotangent lifts couple markers by rank order without needing an analytic density: watch the
animation first regularise positions within velocity slices (``\Psi_q``), then regularise momenta
within position slices (``\Psi_p``), then apply the linear canonical weight squeeze (``T_\mu``) to
match the kernel density estimate, and finally perform the gauge step. On `W(144, 5)` this moves
markers across both ``x`` and ``v``, holding all markers inside ``\lvert v \rvert \le 2.37`` with
relative standard deviation ``0.984`` and passing on all 5 seeds.

```@example basic
method = case_method(:sliced, case)
result = remap(method, case.markers)
plot_remap(case.markers, result.markers;
    titles = ("(a) before", "(b) after the sliced redistribution"), period = (-π, π))
```

```@example basic
animate_stages("basic-sliced.mp4", remap_frames(method, case.markers, result);
    period = (-π, π))
nothing # hide
```

```@raw html
<video src="./basic-sliced.mp4" controls loop muted playsinline style="width:100%"></video>
```

## The measures

The summary row of each construction on its case, from the run of 2026-12-04, Julia 1.13.4,
ParticleRemapping 0.1.0 and VlasovMethods 0.5.1 ([results of the benchmark](@ref standard-results)),
with the positive density on ``V = 3`` at ``T = 5``: the failure-map class at seed 0, the number of
failing seeds among 0 to 4, the number of out-of-box markers at seed 0, the largest
``\lvert v \rvert`` after the remap, and the cell-count relative standard deviation of
[`case_evenness`](@ref). The last two columns list the seed-0 value followed in parentheses by the
range across seeds 0 to 4. The column *markers* records the case size ``N``: spline-projection
redistribution runs on 16 markers, every other construction on 144.

| construction | markers | class | failing seeds | outside | largest ``\lvert v \rvert`` | relative standard deviation |
|:--|:--|:--|:--|:--|:--|:--|
| kick–drift projection | 144 | `pass` | 0 of 5 | 0 | 2.37 (2.13–2.37) | 0.9385 (0.94–1.07) |
| non-separable stages | 144 | `pass` | 3 of 5 | 0 | 2.42 (2.0–3.1) | 1.04 (1.04–1.16) |
| spline-projection redistribution | 16 | `pass` | 0 of 5 | 0 | 1.754 (1.65–2.09) | 2.456 (2.29–2.46) |
| gauge rezoning | 144 | `pass` | 0 of 5 | 0 | 2.22 (2.06–2.34) | 1.02 (1.02–1.14) |
| canonical transport | 144 | `pass` | 0 of 5 | 0 | 2.38 (2.32–2.53) | 0.750 (0.72–0.86) |
| sliced redistribution | 144 | `pass` | 0 of 5 | 0 | 2.37 (2.37–2.62) | 0.984 (0.95–1.06) |

Reading across the 144-marker rows highlights the trade-offs summarised in the
[Comparison](@ref comparison): canonical transport achieves the lowest cell-count spread (``0.750``)
by exploiting the exact positive density along velocity rays; kick–drift projection (``0.9385``)
and sliced redistribution (``0.984``) both move markers in ``(x, v)`` while keeping every marker
within ``\lvert v \rvert \le 2.37`` on seed 0; gauge rezoning produces the tightest velocity bound
(``2.22``) at fixed positions; and non-separable stages (``1.04``, ``\lvert v \rvert \le 2.42``)
trade larger per-iteration expressivity against a smaller 5-iteration budget on which 3 of 5 seeds
fail (2 of 5 on `:evenness`, and seed 4 on `:outside` and `:fit` despite reducing cell-count
spread). Precision, perturbation, and range-formatting conventions for
all benchmark tables are consolidated in the
[quoting and rounding rules](@ref verification-quoting-rule).
