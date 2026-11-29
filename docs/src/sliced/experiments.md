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
of 2026-11-29, Julia 1.13.4, ParticleRemapping 0.1.0 and VlasovMethods 0.5.1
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
| after | `outside` | 17 | 1.05 | 0.1866 (0.1866–0.251) | 2 (0–2) | 0.60646 (0.547–0.647) |

The lifts couple the markers through their slices and move markers into the empty quadrants
([hole filling](@ref sliced-holes)). The squeeze then sets the weights from a kernel estimate of
the density of the input, which is small in ``Q_2`` and ``Q_4``: the markers there carry the
weight 0.1866 together, against ``1/2`` for the positive density and zero for the represented one.
The squeeze moves some positions by up to the half width of the box (K6), and 17 markers end
outside the velocity box ``|v| \le 1``. The total weight and the total momentum
are kept to round-off.

```@example sliced-standard
using ParticleRemapping, CairoMakie
set_theme!(remap_theme())
board = hole_case(; k = 2)
after = remap(case_method(:sliced, board), board.markers).markers
plot_remap(board.markers, after; period = (-1, 1),
    titles = ("(a) before", "(b) after the sliced remap"))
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
| after | `outside` | 63 (62–77) | 3.47 | 2 (0–2) | 0.376 (0.351–0.441) | 1 (0–1) | 0.335 (0.315–0.371) |

The remap fills all but two cells of the box and evens the counts on the box and on the window,
but it moves 63 markers to speeds above the box ``V = 3``, up to 3.47.

```@example sliced-standard
long = wave_case(; N = 900, T = 25)
long_after = remap(case_method(:sliced, long), long.markers).markers
plot_remap(long.markers, long_after; period = (-π, π),
    titles = ("(a) after 500 steps", "(b) after the sliced remap"))
```

## Remaps during the run

With a remap after every 100 steps, no cell is empty right after a remap, and at most two cells
empty again between two remaps; the mean relative standard deviation of the cell counts for
``t \ge 5`` falls from ``0.587`` to ``0.365``. The
[long-time page](@ref sliced-long-time-page) shows the run as an animation.

```@example sliced-standard
h = standard_remap_history(:sliced)
plot_cell_count_history([h.h_plain, h.h_remap]; labels = ["no remap", "sliced remap"],
    remap_times = h.remapped.remap_times)
```
