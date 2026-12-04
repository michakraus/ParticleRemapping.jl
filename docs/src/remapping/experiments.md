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
of 2026-12-04, Julia 1.13.4, ParticleRemapping 0.1.0 and VlasovMethods 0.5.1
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
m_gauge = case_method(:gauge, board)
r_gauge = remap(m_gauge, board.markers)
m_transport = case_method(:transport, board)
r_transport = remap(m_transport, board.markers)
plot_remap(r_gauge.markers, r_transport.markers; period = (-1, 1),
    titles = ("(a) after the gauge rezoning", "(b) after the transport, positive density"))
```

The animation follows the gauge rezoning along its homotopy on the checkerboard.

```@example remap-standard
animate_standard("checkerboard-gauge.mp4", board, m_gauge, r_gauge)
nothing # hide
```

```@raw html
<video src="./checkerboard-gauge.mp4" controls loop muted playsinline style="width:100%"></video>
```

The animation follows the canonical transport with the positive density on the checkerboard.

```@example remap-standard
animate_standard("checkerboard-transport-positive.mp4", board, m_transport, r_transport)
nothing # hide
```

```@raw html
<video src="./checkerboard-transport-positive.mp4" controls loop muted playsinline style="width:100%"></video>
```

The animation follows the canonical transport with the represented density on the checkerboard.

```@example remap-standard
m_transport_rep = case_method(:transport, board; variant = :represented)
r_transport_rep = remap(m_transport_rep, board.markers)
animate_standard("checkerboard-transport-represented.mp4", board, m_transport_rep,
    r_transport_rep)
nothing # hide
```

```@raw html
<video src="./checkerboard-transport-represented.mp4" controls loop muted playsinline style="width:100%"></video>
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
m_long_gauge = case_method(:gauge, long)
r_long_gauge = remap(m_long_gauge, long.markers)
m_long_transport = case_method(:transport, long)
r_long_transport = remap(m_long_transport, long.markers)
plot_remap(r_long_gauge.markers, r_long_transport.markers; period = (-π, π),
    titles = ("(a) after the gauge rezoning", "(b) after the transport, positive density"))
```

The animation follows the long run to ``T = 25`` and then the gauge rezoning homotopy.

```@example remap-standard
run900 = electric_wave_simulation(electric_wave_markers(); record_every = 10)
animate_standard("long-run-gauge.mp4", long, m_long_gauge, r_long_gauge; run = run900)
nothing # hide
```

```@raw html
<video src="./long-run-gauge.mp4" controls loop muted playsinline style="width:100%"></video>
```

The animation follows the long run to ``T = 25`` and then the canonical transport with the
positive density.

```@example remap-standard
animate_standard("long-run-transport-positive.mp4", long, m_long_transport,
    r_long_transport; run = run900)
nothing # hide
```

```@raw html
<video src="./long-run-transport-positive.mp4" controls loop muted playsinline style="width:100%"></video>
```

The animation follows the long run to ``T = 25`` and then the canonical transport with the
represented density.

```@example remap-standard
m_long_transport_rep = case_method(:transport, long; variant = :represented)
r_long_transport_rep = remap(m_long_transport_rep, long.markers)
animate_standard("long-run-transport-represented.mp4", long, m_long_transport_rep,
    r_long_transport_rep; run = run900)
nothing # hide
```

```@raw html
<video src="./long-run-transport-represented.mp4" controls loop muted playsinline style="width:100%"></video>
```

On the wave ladder at 16 markers the gauge rezoning throws where a node of its grid holds no
marker, an empty node: the scale of the constraint there is zero, and the gauge rezoning
refuses the constraint with an `ArgumentError`. The [failure map](@ref standard-failure-map)
gives the class `throws` of those rows.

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

The animation follows the repeated remaps with the gauge rezoning and the cell counts below.

```@example remap-standard
animate_standard("remap-history-gauge.mp4", h_gauge)
nothing # hide
```

```@raw html
<video src="./remap-history-gauge.mp4" controls loop muted playsinline style="width:100%"></video>
```

The animation follows the repeated remaps with the canonical transport and the positive density.

```@example remap-standard
animate_standard("remap-history-transport-positive.mp4", h_transport)
nothing # hide
```

```@raw html
<video src="./remap-history-transport-positive.mp4" controls loop muted playsinline style="width:100%"></video>
```

The animation follows the repeated remaps with the canonical transport and the represented density.

```@example remap-standard
h_transport_rep = standard_remap_history(:transport; variant = :represented)
animate_standard("remap-history-transport-represented.mp4", h_transport_rep)
nothing # hide
```

```@raw html
<video src="./remap-history-transport-represented.mp4" controls loop muted playsinline style="width:100%"></video>
```
