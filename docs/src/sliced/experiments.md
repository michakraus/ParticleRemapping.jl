# [Numerical experiments](@id sliced-experiments)

```@meta
CurrentModule = ParticleRemapping.SlicedRedistribution
```

The [standard experiments](@ref standard-experiments) with the sliced redistribution (`:sliced`
of [`standard_method`](@ref ParticleRemapping.standard_method)), on the two members of the
[standard test set](@ref standard-test-set) that hold them: the checkerboard
`hole_case(; k = 2)` at its seed 505 and the long run `wave_case(; N = 900, T = 25)` at its
seed 0, each on the box of the case. The map is the method of
[`case_method`](@ref ParticleRemapping.case_method) for the case. The numbers are those of the run
of 2026-12-01, Julia 1.13.4, ParticleRemapping 0.1.0 and VlasovMethods 0.5.1
([results of the benchmark](@ref standard-results)): the value at the default seed, and in
parentheses the range over the five seeds of the case. The class of each row is that of the
[failure map](@ref standard-failure-map). The [comparison](@ref comparison-standard) sets the
results beside those of the other constructions. The construction computes everything from the
markers, so the two density variants give the same result. The structural checks are on the page
[structural suites](@ref sliced-suites), the lifts alone on the checkerboard on the page
[hole filling](@ref sliced-holes), and the variants of the parameters of the long run on the page
[long-time run: variants and repeated remaps](@ref sliced-long-time-page).

## The checkerboard

The full remap, with the lifts, the squeeze and the gauge step, on the box ``L = 2``, ``V = 1``
of `hole_case(; k = 2)` with ``B_v = 10``, ``B_x = 20`` and the kernel widths
``h_x = h_v = 0.15``. Before the remap, 32 of the ``8 \times 8`` cells are empty, and the
relative standard deviation of the counts is 1.06.

| | class | markers outside the box | largest ``\lvert v \rvert`` | weight in ``Q_2 \cup Q_4`` | empty cells of 64 | relative std |
|:--|:--|--:|--:|--:|--:|--:|
| after | `outside` | 17 | 1.05 | 0.1893 (0.189–0.240) | 1 (0–1) | 0.60574 (0.54–0.66) |

The lifts couple the markers through their slices and move markers into the empty quadrants
([hole filling](@ref sliced-holes)). The squeeze then sets the weights from a kernel estimate of
the density of the input, which is small in ``Q_2`` and ``Q_4``: the markers there carry the
weight 0.1893 together, against ``1/2`` for the positive density and zero for the represented one.
The squeeze moves some positions by up to the half width of the box (K6), and 17 markers end
outside the velocity box ``|v| \le 1``. The total weight and the total momentum
are kept to round-off.

```@example sliced-standard
using ParticleRemapping, CairoMakie
set_theme!(remap_theme())
board = hole_case(; k = 2)
m_board = case_method(:sliced, board)
r_board = remap(m_board, board.markers)
plot_remap(board.markers, r_board.markers; period = (-1, 1),
    titles = ("(a) before", "(b) after the sliced remap"))
```

The animation follows the velocity lift, the position lift, the weight squeeze and the gauge step
on the checkerboard.

```@example sliced-standard
animate_standard("checkerboard-sliced.mp4", board, m_board, r_board)
nothing # hide
```

```@raw html
<video src="./checkerboard-sliced.mp4" controls loop muted playsinline style="width:100%"></video>
```

## The long run

The remap at ``T = 25`` on the box ``L = 2\pi``, ``V = 3`` of `wave_case(; N = 900, T = 25)`,
with ``B_v = 15`` and ``B_x = 90``. Before the remap, 31 of the ``10 \times 10`` cells of the box
are empty, with the relative standard deviation 0.850; on the window ``|v| \le 2.25``, 14 cells
are empty, with the relative standard deviation 0.598. Suite 5b of the
[long-time page](@ref sliced-long-time-page) remaps the same markers with the default
[`SlicedQuantileRemap`](@ref), whose velocity box is ``|v| \le 2.25``, so its numbers differ from
these.

| | class | markers outside the box | largest ``\lvert v \rvert`` | box: empty cells | box: relative std | window: empty cells | window: relative std |
|:--|:--|--:|--:|--:|--:|--:|--:|
| after | `pass` | 0 (0–0) | 2.88 | 9 (4–10) | 0.558 (0.535–0.561) | 1 (0–1) | 0.359 (0.325–0.380) |

The map takes as its target box the largest ``|v|`` of the markers before the remap. It keeps
every marker in the box ``V = 3`` at every seed, with the largest speed 2.88 at seed 0. It
evens the counts on the box and on the window, and leaves 9 cells of the box empty.

```@example sliced-standard
long = wave_case(; N = 900, T = 25)
m_long = case_method(:sliced, long)
r_long = remap(m_long, long.markers)
plot_remap(long.markers, r_long.markers; period = (-π, π),
    titles = ("(a) after 500 steps", "(b) after the sliced remap"))
```

The animation follows the long run to ``T = 25`` and then the sliced remap.

```@example sliced-standard
run900 = electric_wave_simulation(electric_wave_markers(); record_every = 10)
animate_standard("long-run-sliced.mp4", long, m_long, r_long; run = run900)
nothing # hide
```

```@raw html
<video src="./long-run-sliced.mp4" controls loop muted playsinline style="width:100%"></video>
```

## Remaps during the run

With a remap after every 100 steps, no cell is empty right after a remap, and at most two cells
empty again between two remaps; the mean relative standard deviation of the cell counts for
``t \ge 5`` falls from ``0.587`` to ``0.365``. The
[long-time page](@ref sliced-long-time-page) also shows the run beside the unremapped run and
compares parameter variants.

```@example sliced-standard
h = standard_remap_history(:sliced)
plot_cell_count_history([h.h_plain, h.h_remap]; labels = ["no remap", "sliced remap"],
    remap_times = h.remapped.remap_times)
```

The animation follows the repeated sliced remaps during the run, with the cell counts below.

```@example sliced-standard
animate_standard("remap-history-sliced.mp4", h)
nothing # hide
```

```@raw html
<video src="./remap-history-sliced.mp4" controls loop muted playsinline style="width:100%"></video>
```
