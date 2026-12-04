# [One example, every method](@id basic-example)

```@meta
CurrentModule = ParticleRemapping
```

Every construction of the manual remaps the same markers on this page: the basic example of the
[standard test set](@ref standard-test-set). Each section takes its construction with the
parameters of the standard test set ([`case_method`](@ref)), remaps the markers once, draws
them before and after the remap, and animates the stages of the remap
([`remap_frames`](@ref)). The overview of each chapter keeps its own example, which shows the
mechanism of its construction, and links to its section here.

## The case

`wave_case(; N = 144, T = 5)` ([`wave_case`](@ref)): the ``12 \times 12`` markers of
[`electric_wave_markers`](@ref) at the cell centres of ``[-\pi, \pi) \times [-1.4, 1.4]``, with
weights ``\propto f_0(x, v)`` (``\sum w = 1``, ``m = 1.2``), pushed by 100 drift–kick–drift steps
of ``\Delta t = 0.05`` through the two-wave field of the
[long run](@ref standard-long-time) to ``T = 5``, at the default seed 0 on the box ``L = 2\pi``,
``V = 3``. At seed 0 on the box ``V = 3``, every construction except the spline-projection
redistribution passes at ``T = 5`` (``T_b = 25`` at seed 0); across the seeds 0 to 4, no rung
qualifies on any box, and ``T = 5`` is the rung on ``V = 3`` with the fewest failing constructions
— only the non-separable stages fail, at 3 of 5 seeds
([results of the benchmark](@ref standard-results)). The positions lie in ``[-\pi, \pi)``.

```@example basic
using ParticleRemapping, CairoMakie
set_theme!(remap_theme())
case = wave_case(; N = 144, T = 5.0)
plot_markers(case.markers; title = "wave_case(; N = 144, T = 5)", period = (-π, π))
```

The constructions that take a density, the kick–drift projection, the non-separable stages and
the canonical transport, receive the positive density of the case, the default of
[`case_method`](@ref). With the represented density the kick–drift projection and the
non-separable stages throw at 5 of 5 seeds.

## [Kick–drift projection](@id basic-projection)

The [Hamiltonian particle projection](@ref projection-index) with the kick–drift map, inside a
[`ShiftedRemap`](@ref) that shifts the positions into ``[0, 2\pi)`` for the remap and back after
it. The animation follows the parameters of each kick and each drift from zero to their fitted
values, then the gauge step to the target weights.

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

The [Hamiltonian particle projection](@ref projection-index) with the non-separable
implicit-midpoint stages, inside a [`ShiftedRemap`](@ref). The animation follows the parameters
of each stage from zero to their fitted values, then the gauge step to the target weights.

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

The [spline-projection redistribution](@ref redistribution-overview), inside a
[`ShiftedRemap`](@ref), on `wave_case(; N = 16, T = 5)`: 16 markers is the largest size of the
wave ladder at which the construction passes on this rung. On `wave_case(; N = 144, T = 5)` it
leaves 47 markers outside the box at seed 0 and fails at 5 of 5 seeds. The animation follows the
pseudo-time path of each symplectic step at the old weights, then the gauge step to the KKT
weights.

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

The [gauge rezoning](@ref remap-overview) on the nodes of the periodic grid of the case. It keeps
the positions and the momenta and changes the weights; the animation follows the homotopy of the
weights at fixed ``(x, p)``.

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

The [canonical transport](@ref remap-overview) with the identity map, on the periodic grid of
the case, with the positive density of the case as its target. The animation interpolates its
states: the canonical map at the old weights, which is the identity here, then the gauge step of
the current-quantile matching that sets the new weights.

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

The [sliced redistribution](@ref sliced-overview), with the velocity and position slices that
[`case_method`](@ref) scales to the 144 markers and the largest ``|v|`` of the markers as its
target box. The animation follows the lift in the velocity slices, the lift in the position
slices and the weight squeeze at the old weights, then the gauge step to the new weights.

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

The summary line of each construction on its case, from the run of 2026-12-04, Julia 1.13.4,
ParticleRemapping 0.1.0 and VlasovMethods 0.5.1 ([results of the benchmark](@ref standard-results)),
with the positive density on the box ``V = 3`` at ``T = 5``: the class at seed 0, the number of
the seeds 0 to 4 that fail, the number of markers outside the box after the remap at seed 0, the
largest ``|v|`` after the remap, and the relative standard deviation of the cell counts of
[`case_evenness`](@ref) after it. The last two give the value at seed 0 and, in parentheses, the
range over the seeds 0 to 4. The column *markers* gives the size ``N`` of the case: the
spline-projection redistribution runs on 16 markers, every other construction on 144.

| construction | markers | class | failing seeds | outside | largest ``\lvert v \rvert`` | relative standard deviation |
|:--|:--|:--|:--|:--|:--|:--|
| kick–drift projection | 144 | `pass` | 0 of 5 | 0 | 2.37 (2.13–2.37) | 0.9385 (0.94–1.07) |
| non-separable stages | 144 | `pass` | 3 of 5 | 0 | 2.42 (2.0–3.1) | 1.04 (1.04–1.16) |
| spline-projection redistribution | 16 | `pass` | 0 of 5 | 0 | 1.754 (1.65–2.09) | 2.456 (2.29–2.46) |
| gauge rezoning | 144 | `pass` | 0 of 5 | 0 | 2.22 (2.06–2.34) | 1.02 (1.02–1.14) |
| canonical transport | 144 | `pass` | 0 of 5 | 0 | 2.38 (2.32–2.53) | 0.750 (0.72–0.86) |
| sliced redistribution | 144 | `pass` | 0 of 5 | 0 | 2.37 (2.37–2.62) | 0.984 (0.95–1.06) |

The numbers follow the [quoting rule](@ref projection-experiments) of the manual. A single value
is quoted with three significant digits, and with more where three would leave it within a tenth
of a unit of its last digit from a rounding boundary; it does not move at these digits with the
positions moved by ``10^{-13}`` relative and on Julia 1.13 and 1.14, and a value that moves is
quoted as its range over the seeds only. The rule quotes as a range the numbers of a fit that
ends on its budget and of the spline-projection redistribution where they move; the values at
seed 0 of this page do not move at their digits, and so are quoted as single values. A range is
quoted to the decimal of the second significant digit of its width.
