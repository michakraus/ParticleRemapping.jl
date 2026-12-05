# [Numerical experiments](@id remap-experiments)

```@meta
CurrentModule = ParticleRemapping.Remapping
```

This page reports the [standard experiments](@ref standard-experiments) for gauge rezoning
(`:gauge`) and canonical transport with the identity map (`:transport`, using [`DensityTarget`](@ref)
to tabulate the benchmark densities) from [`standard_method`](@ref ParticleRemapping.standard_method)
and [`case_method`](@ref ParticleRemapping.case_method). We examine the two benchmark members that
exercise them directly: the checkerboard `hole_case(; k = 2)` at seed 505 and the long run
`wave_case(; N = 900, T = 25)` at seed 0, each evaluated on its case box. All numbers come from
the run of 2026-12-04, Julia 1.13.4, ParticleRemapping 0.1.0 and VlasovMethods 0.5.1
([results of the benchmark](@ref standard-results)): each entry shows the default-seed value, with
the range across all five seeds in parentheses. Outcome classes follow the
[failure map](@ref standard-failure-map), and the [comparison](@ref comparison-standard) sets these
results beside every other construction. The chapter's dedicated examples appear on
[Clustered markers and a separable density](@ref remap-examples).

Both constructions leave every marker position ``x_a`` fixed—gauge rezoning by definition, and
`:transport` because its canonical map is ``\psi = \mathrm{id}``. Both preserve every canonical
momentum ``p_a`` and every velocity sign. Consequently, they can redistribute speeds within each
cell-and-sign group, but they cannot move markers across cell boundaries in ``x`` or across
``v = 0``.

## The checkerboard

`hole_case(; k = 2)`: 400 markers populate quadrants ``Q_1`` and ``Q_3`` of the box ``L = 2``,
``V = 1``. Before remapping, 32 of the ``8 \times 8`` cells are empty, and the relative standard
deviation of cell counts is 1.06.

| construction | class | markers outside the box | weight in ``Q_2 \cup Q_4`` | empty cells of 64 | relative std | change of the total weight |
|:--|:--|--:|--:|--:|--:|--:|
| gauge rezoning | `outside` | 1 | 0 | 32 | 1.02 (1.022–1.042) | below ``10^{-10}`` |
| transport, positive density | `pass` | 0 | 0 | 32 | 1.02 (1.011–1.037) | 0.0158 |
| transport, represented density | `pass` | 0 | 0 | 32 | 1.02 (1.011–1.037) | 0.0158 |

Under both densities, the empty quadrants remain completely empty: in any cell with ``x \ge 0``
every marker carries ``v \ge 0``, so current-quantile matching only samples the ``v \ge 0`` branch
of the target density regardless of the weight placed on ``v < 0``. Gauge rezoning conserves total
weight, total momentum, kinetic energy, and nodal charge to round-off; in balancing the moments it
stretches one speed up to 1.01, pushing a marker outside ``|v| \le 1`` at every seed. Canonical
transport preserves every momentum while resetting weights to the target quantiles, changing total
weight by the finite-sample quantile error of 50 markers per cell and branch, 0.0158 relative.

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

The animation follows the gauge rezoning homotopy on the checkerboard.

```@example remap-standard
animate_standard("checkerboard-gauge.mp4", board, m_gauge, r_gauge)
nothing # hide
```

```@raw html
<video src="./checkerboard-gauge.mp4" controls loop muted playsinline style="width:100%"></video>
```

The animation follows canonical transport with the positive density on the checkerboard.

```@example remap-standard
animate_standard("checkerboard-transport-positive.mp4", board, m_transport, r_transport)
nothing # hide
```

```@raw html
<video src="./checkerboard-transport-positive.mp4" controls loop muted playsinline style="width:100%"></video>
```

The animation follows canonical transport with the represented density on the checkerboard.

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

`wave_case(; N = 900, T = 25)`: 900 markers evolved to ``T = 25`` on the box ``L = 2\pi``,
``V = 3``. Before remapping, 31 of the ``10 \times 10`` box cells are empty with relative standard
deviation 0.850; on the core window ``|v| \le 2.25``, 14 cells are empty with relative standard
deviation 0.598.

| construction | class | markers outside the box | box: empty cells | box: relative std | window: empty cells | window: relative std | change of the total weight |
|:--|:--|--:|--:|--:|--:|--:|--:|
| gauge rezoning | `pass` | 0 | 29 (29–32) | 0.826 (0.826–0.860) | 13 (13–17) | 0.5585 (0.559–0.572) | below ``10^{-10}`` |
| transport, positive density | `pass` | 0 | 8 (4–8) | 0.611 (0.608–0.630) | 0 (0–0) | 0.389 (0.389–0.410) | 0.195 |
| transport, represented density | `evenness` | 0 | 32 (29–32) | 0.864 (0.856–0.881) | 15 (11–15) | 0.573 (0.573–0.585) | 0.00744 |

Gauge rezoning spreads speeds within each cell-and-sign group as far as the charge- and
energy-constrained homotopy allows; it passes at seed 0 and fails at 1 of the five seeds.
Canonical transport with the represented density maps each marker onto its quantile of the exact
evolved density, keeping markers near their original phase-space support with slightly higher box
count variation. With the positive background density, target quantiles extend into the unsampled
tails of ``f_0``, spreading velocities across the box so every window cell is occupied; rescaling
the cumulative momenta to close the branch total then alters total weight by 0.195 relative.

```@example remap-standard
long = wave_case(; N = 900, T = 25)
m_long_gauge = case_method(:gauge, long)
r_long_gauge = remap(m_long_gauge, long.markers)
m_long_transport = case_method(:transport, long)
r_long_transport = remap(m_long_transport, long.markers)
plot_remap(r_long_gauge.markers, r_long_transport.markers; period = (-π, π),
    titles = ("(a) after the gauge rezoning", "(b) after the transport, positive density"))
```

The animation tracks the long run to ``T = 25`` followed by the gauge rezoning homotopy.

```@example remap-standard
run900 = electric_wave_simulation(electric_wave_markers(); record_every = 10)
animate_standard("long-run-gauge.mp4", long, m_long_gauge, r_long_gauge; run = run900)
nothing # hide
```

```@raw html
<video src="./long-run-gauge.mp4" controls loop muted playsinline style="width:100%"></video>
```

The animation tracks the long run to ``T = 25`` followed by canonical transport with the positive
density.

```@example remap-standard
animate_standard("long-run-transport-positive.mp4", long, m_long_transport,
    r_long_transport; run = run900)
nothing # hide
```

```@raw html
<video src="./long-run-transport-positive.mp4" controls loop muted playsinline style="width:100%"></video>
```

The animation tracks the long run to ``T = 25`` followed by canonical transport with the represented
density.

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

On the wave ladder at 16 markers, gauge rezoning encounters a grid node with no reaching markers—an
empty node: the constraint scale ``\mathcal{M}_i^{(k)}[w, |v|]`` vanishes there, and the
zero-scale guard of [`gauge_newton`](@ref) rejects the problem with an `ArgumentError`
([Algorithm](@ref remap-gauge-algorithm)). Those rows carry class `throws` in the
[failure map](@ref standard-failure-map).

## Remaps during the run

Applying one remap every 100 time steps over ``t \in [0, 25]``; without remapping, the mean
relative standard deviation of cell counts over ``t \ge 5`` is ``0.587``.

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

The animation tracks repeated gauge rezoning during the run alongside the cell-count diagnostics.

```@example remap-standard
animate_standard("remap-history-gauge.mp4", h_gauge)
nothing # hide
```

```@raw html
<video src="./remap-history-gauge.mp4" controls loop muted playsinline style="width:100%"></video>
```

The animation tracks repeated canonical transport with the positive density.

```@example remap-standard
animate_standard("remap-history-transport-positive.mp4", h_transport)
nothing # hide
```

```@raw html
<video src="./remap-history-transport-positive.mp4" controls loop muted playsinline style="width:100%"></video>
```

The animation tracks repeated canonical transport with the represented density.

```@example remap-standard
h_transport_rep = standard_remap_history(:transport; variant = :represented)
animate_standard("remap-history-transport-represented.mp4", h_transport_rep)
nothing # hide
```

```@raw html
<video src="./remap-history-transport-represented.mp4" controls loop muted playsinline style="width:100%"></video>
```
