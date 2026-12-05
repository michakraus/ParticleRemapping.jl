# [Numerical experiments](@id sliced-experiments)

```@meta
CurrentModule = ParticleRemapping.SlicedRedistribution
```

This page evaluates the sliced redistribution (`:sliced` of
[`standard_method`](@ref ParticleRemapping.standard_method)) on the two benchmark cases of the
[standard experiments](@ref standard-experiments) in the
[standard test set](@ref standard-test-set): the checkerboard `hole_case(; k = 2)` at seed 505 and
the long-time electric-wave run `wave_case(; N = 900, T = 25)` at seed 0, each on its case box
using [`case_method`](@ref ParticleRemapping.case_method). All quoted numbers come from the run of
2026-12-04, Julia 1.13.4, ParticleRemapping 0.1.0 and VlasovMethods 0.5.1
([results of the benchmark](@ref standard-results)): each entry reports the default-seed value and,
in parentheses, the range across the five benchmark seeds. Row classes follow the
[failure map](@ref standard-failure-map), and the [comparison](@ref comparison-standard) sets these
results beside all other constructions. Because sliced redistribution computes its slices and
multipliers directly from the markers rather than an analytic density input, the two density
variants give identical outcomes. The companion pages present the
[structural suites](@ref sliced-suites), the lifts alone on the checkerboard
([hole filling](@ref sliced-holes)), and parameter variants of the long run
([long-time run: variants and repeated remaps](@ref sliced-long-time-page)).

## The checkerboard

The full remap — both sliced lifts, the weight squeeze, and the gauge step — is applied on the box
``L = 2``, ``V = 1`` of `hole_case(; k = 2)` with ``B_v = 10``, ``B_x = 20``, and kernel widths
``h_x = h_v = 0.15``. Before the remap, 32 of the ``8 \times 8`` cells are empty, and the relative
standard deviation of the cell counts is 1.06.

| | class | markers outside the box | largest ``\lvert v \rvert`` | weight in ``Q_2 \cup Q_4`` | empty cells of 64 | relative std |
|:--|:--|--:|--:|--:|--:|--:|
| after | `outside` | 17 | 1.05 | 0.1893 (0.189–0.240) | 1 (0–1) | 0.60574 (0.54–0.66) |

The sliced lifts couple markers across slices and populate the empty quadrants
([hole filling](@ref sliced-holes)). The squeeze then draws its multipliers from the kernel density
estimate of the input markers, which is small inside ``Q_2`` and ``Q_4``: markers placed there carry
combined weight 0.1893 (between zero for the represented density and ``1/2`` for the uniform
positive density). In those small-multiplier slots, the squeeze displaces positions by up to the
half-width of the box ([limitations](@ref sliced-limitations)), and 17 markers exit the velocity box
``\lvert v \rvert \le 1`` (largest speed ``1.05``). Total weight and total momentum are conserved to
round-off.

```@example sliced-standard
using ParticleRemapping, CairoMakie
set_theme!(remap_theme())
board = hole_case(; k = 2)
m_board = case_method(:sliced, board)
r_board = remap(m_board, board.markers)
plot_remap(board.markers, r_board.markers; period = (-1, 1),
    titles = ("(a) before", "(b) after the sliced remap"))
```

The animation follows the velocity lift, position lift, weight squeeze, and gauge step on the
checkerboard:

```@example sliced-standard
animate_standard("checkerboard-sliced.mp4", board, m_board, r_board)
nothing # hide
```

```@raw html
<video src="./checkerboard-sliced.mp4" controls loop muted playsinline style="width:100%"></video>
```

## The long run

Here [`case_method`](@ref ParticleRemapping.case_method) remaps `wave_case(; N = 900, T = 25)` at
``T = 25`` on the box ``L = 2\pi``, ``V = 3``, with ``B_v = 15`` and ``B_x = 90``. Before the
remap, 31 of the ``10 \times 10`` cells of the box are empty, with relative standard deviation
0.850; on the inner window ``\lvert v \rvert \le 2.25``, 14 cells are empty, with relative standard
deviation 0.598. Suite 5b on the [long-time page](@ref sliced-long-time-page) remaps the same
markers with the default [`SlicedQuantileRemap`](@ref) (fixed ``V_{\max} = 2.25``), so its metrics
differ from the table below.

| | class | markers outside the box | largest ``\lvert v \rvert`` | box: empty cells | box: relative std | window: empty cells | window: relative std |
|:--|:--|--:|--:|--:|--:|--:|--:|
| after | `pass` | 0 (0–0) | 2.88 | 9 (4–10) | 0.558 (0.535–0.561) | 1 (0–1) | 0.359 (0.325–0.380) |

For this case, `case_method(:sliced, long)` sets the velocity target half-width to
``V_{\max} = \texttt{maximum(abs, long.markers.v)}`` (the largest ``\lvert v \rvert`` of the
pre-remap markers, about ``2.32`` at seed 0) rather than the box half-width ``V = 3``. Every marker
stays inside ``\lvert v \rvert \le 3`` across all five seeds, with largest speed 2.88 at seed 0.
The remap evens the counts across both the full box and the inner window, leaving 9 empty cells in
the outer velocity margins of the box.

```@example sliced-standard
long = wave_case(; N = 900, T = 25)
m_long = case_method(:sliced, long)
r_long = remap(m_long, long.markers)
plot_remap(long.markers, r_long.markers; period = (-π, π),
    titles = ("(a) after 500 steps", "(b) after the sliced remap"))
```

The animation tracks the unremapped run to ``T = 25`` followed by the single sliced remap:

```@example sliced-standard
run900 = electric_wave_simulation(electric_wave_markers(); record_every = 10)
animate_standard("long-run-sliced.mp4", long, m_long, r_long; run = run900)
nothing # hide
```

```@raw html
<video src="./long-run-sliced.mp4" controls loop muted playsinline style="width:100%"></video>
```

## Remaps during the run

Unlike `case_method(:sliced, long)` in the single-remap experiment above — which adapts
`Vmax = maximum(abs, long.markers.v)` on the box ``V = 3`` — [`standard_remap_history`](@ref ParticleRemapping.standard_remap_history)`(:sliced)`
invokes [`standard_method`](@ref ParticleRemapping.standard_method)`(:sliced, :wave)` at each remap
time, using the default [`SlicedQuantileRemap`](@ref) with fixed velocity target box `Vmax = 2.25`
(matching the statistics window ``\lvert v \rvert \le 2.25`` and the repeated-remap table on the
[long-time page](@ref sliced-long-time-page)).

With a remap after every 100 steps (``t = 5, 10, 15, 20``), zero cells remain empty immediately
after each remap, and at most two cells empty again between consecutive remaps; the mean relative
standard deviation of the cell counts for ``t \ge 5`` drops from ``0.587`` to ``0.365``.

```@example sliced-standard
h = standard_remap_history(:sliced)
plot_cell_count_history([h.h_plain, h.h_remap]; labels = ["no remap", "sliced remap"],
    remap_times = h.remapped.remap_times)
```

The animation follows the repeated sliced remaps during the run alongside the cell-count curves
below:

```@example sliced-standard
animate_standard("remap-history-sliced.mp4", h)
nothing # hide
```

```@raw html
<video src="./remap-history-sliced.mp4" controls loop muted playsinline style="width:100%"></video>
```
