# [Numerical experiments](@id remap-experiments)

```@meta
CurrentModule = ParticleRemapping.Remapping
```

The [standard experiments](@ref standard-experiments) with the gauge rezoning (`:gauge`) and the
canonical transport with the identity map (`:transport`) of
[`standard_method`](@ref ParticleRemapping.standard_method), on the two members of the
[standard test set](@ref standard-test-set) that hold them: the checkerboard
`hole_case(; k = 2)` at its seed 505 and the long run `wave_case(; N = 900, T = 25)` at its
seed 0, each on the box of the case. Each construction is the method of
[`case_method`](@ref ParticleRemapping.case_method) for the case. The numbers are those of the run
of 2026-11-29, Julia 1.13.4, ParticleRemapping 0.1.0 and VlasovMethods 0.5.1
([results of the benchmark](@ref standard-results)): the value at the default seed, and in
parentheses the range over the five seeds of the case. The class of each row is that of the
[failure map](@ref standard-failure-map). The [comparison](@ref comparison-standard) sets the
results beside those of the other constructions. The two numerical examples of the chapter are
on the page [clustered markers and a separable density](@ref remap-examples).

Both constructions keep every position: the gauge rezoning by construction, the transport because
its canonical map is the identity. Both keep every momentum and every sign of ``v``. They can
spread the velocities of the markers in a cell, but they cannot move a marker into another cell
of ``x`` or across ``v = 0``.

## The checkerboard

`hole_case(; k = 2)`: 400 markers in the quadrants ``Q_1`` and ``Q_3`` of the box ``L = 2``,
``V = 1``. Before the remap, 32 of the ``8 \times 8`` cells are empty, and the relative standard
deviation of the counts is 1.06.

| construction | class | markers outside the box | weight in ``Q_2 \cup Q_4`` | empty cells of 64 | relative std | change of the total weight |
|:--|:--|--:|--:|--:|--:|--:|
| gauge rezoning | `outside` | 1 | 0 | 32 | 1.02 (1.022–1.042) | below ``10^{-10}`` |
| transport, positive density | `pass` | 0 | 0 | 32 | 1.02 (1.011–1.037) | 0.0158 |
| transport, represented density | `pass` | 0 | 0 | 32 | 1.02 (1.011–1.037) | 0.0158 |

The empty quadrants stay empty for both densities. In a cell with ``x \ge 0`` every marker has
``v \ge 0``, so the transport matches only the branch ``v \ge 0`` of the target density there,
whatever weight the target puts on the other branch. The gauge rezoning keeps the total weight,
the total momentum and the kinetic energy to round-off, and the grid charge by its constraint;
it spreads the speeds up to 1.01 and so leaves a marker outside the box ``|v| \le 1`` at every
seed. The transport keeps every momentum; its weights follow the quantiles of the target, and
the total weight changes by the quantile error of 50 markers per cell and branch, 0.0158
relative.

```@example remap-standard
using ParticleRemapping, CairoMakie
set_theme!(remap_theme())
board = hole_case(; k = 2)
gauge = remap(case_method(:gauge, board), board.markers).markers
transport = remap(case_method(:transport, board), board.markers).markers
plot_remap(gauge, transport; period = (-1, 1),
    titles = ("(a) after the gauge rezoning", "(b) after the transport, positive density"))
```

## The long run

`wave_case(; N = 900, T = 25)`: the 900 markers of the long run on the box ``L = 2\pi``,
``V = 3``. Before the remap, 31 of the ``10 \times 10`` cells of the box are empty, with the
relative standard deviation 0.850; on the window ``|v| \le 2.25``, 14 cells are empty, with the
relative standard deviation 0.598.

| construction | class | markers outside the box | box: empty cells | box: relative std | window: empty cells | window: relative std | change of the total weight |
|:--|:--|--:|--:|--:|--:|--:|--:|
| gauge rezoning | `pass` | 0 | 29 (29–32) | 0.826 (0.826–0.860) | 13 (13–17) | 0.5585 (0.559–0.572) | below ``10^{-10}`` |
| transport, positive density | `pass` | 0 | 8 (4–8) | 0.611 (0.608–0.630) | 0 (0–0) | 0.389 (0.389–0.410) | 0.195 |
| transport, represented density | `evenness` | 0 | 32 (29–32) | 0.864 (0.856–0.881) | 15 (11–15) | 0.573 (0.573–0.585) | 0.00744 |

The gauge rezoning spreads the speeds in each cell and sign towards an even spacing, as far as
the homotopy reaches under the constraints of the grid charge and the kinetic energy; it passes
at seed 0 and fails at 1 of the five seeds. The transport with the represented density gives
each marker the velocity at its quantile of the exact density of the run; the result stays close
to the markers before, with the counts on the box a little less even. With the positive density
the quantiles reach into the tails of ``f_0``, which the markers never sampled, so the velocities
spread over the whole box and every cell of the window holds a marker. The closure of the
quantiles then puts the weight of the unsampled tails nowhere: the total weight changes by 0.195
relative.

```@example remap-standard
long = wave_case(; N = 900, T = 25)
long_gauge = remap(case_method(:gauge, long), long.markers).markers
long_transport = remap(case_method(:transport, long), long.markers).markers
plot_remap(long_gauge, long_transport; period = (-π, π),
    titles = ("(a) after the gauge rezoning", "(b) after the transport, positive density"))
```

On the wave ladder at ``T = 0`` the gauge rezoning has rows whose class depends on the platform
(`KNOWN_ISSUES.md`, K35): where lattice columns sit on the nodes of its grid, its Schur step is
singular to round-off, and the platform's LU kernel decides whether the remap throws. The
[failure map](@ref standard-failure-map) marks those rows.

## Remaps during the run

A remap after every 100 steps; the mean relative standard deviation of the cell counts for
``t \ge 5`` is ``0.587`` without remaps.

| construction | mean relative std, ``t \ge 5`` | empty cells at ``t = 0``, ``12.5``, ``25`` |
|:--|--:|:--|
| gauge rezoning | 0.550 | 20, 10, 8 |
| transport, represented density | 0.597 | 20, 12, 15 |
| transport, positive density | 0.384 | 20, 0, 0 |

```@example remap-standard
h_gauge = standard_remap_history(:gauge)
h_transport = standard_remap_history(:transport; variant = :positive)
plot_cell_count_history([h_gauge.h_plain, h_gauge.h_remap, h_transport.h_remap];
    labels = ["no remap", "gauge rezoning", "transport, positive density"],
    remap_times = h_gauge.remapped.remap_times)
```
