# [Numerical experiments](@id projection-experiments)

```@meta
CurrentModule = ParticleRemapping.Projection
```

The [standard experiments](@ref standard-experiments) with the kick–drift map (`:projection`)
and the non-separable map (`:nonseparable`) of [`standard_method`](@ref ParticleRemapping.standard_method),
on the two members of the [standard test set](@ref standard-test-set) that hold them: the
checkerboard `hole_case(; k = 2)` at its seed 505 and the long run
`wave_case(; N = 900, T = 25)` at its seed 0, each on the box of the case. Each map is the
method of [`case_method`](@ref ParticleRemapping.case_method) for the case. The numbers are those
of the run of 2026-12-01, Julia 1.13.4, ParticleRemapping 0.1.0 and VlasovMethods 0.5.1
([results of the benchmark](@ref standard-results)): the value at the default seed, and in
parentheses the range over the five seeds of the case; a cell with a range alone holds a value
that moves under the quoting rule below. The class of each row is that of the
[failure map](@ref standard-failure-map). The [comparison](@ref comparison-standard) sets the
results beside those of the other constructions. The structural checks of the chapter are on the
page [structural statements](@ref projection-checks), and the hole-filling and push experiments
on the page [hole filling](@ref projection-hole-filling).

The fit is GeometricSolvers' Gauss–Newton method with the `DogLeg` globalisation, with the
iteration budget of [`standard_method`](@ref ParticleRemapping.standard_method): 20 iterations for
the kick–drift map and 5 for the non-separable map. Every fit of this page ends on its budget
(`MAXITERS`), so the numbers are those after the budget, not at a minimum; the column
``F/F_0`` gives the objective after the fit over the objective before it. A number of this page
is quoted with its digits where, with the positions or the target density moved by ``10^{-13}``
relative and on Julia 1.13 and 1.14, it does not move at these digits and stays at least a tenth
of a unit of its last digit from a rounding boundary; otherwise it is quoted as a range. A fit
that ends on its budget moves under that perturbation at some of its numbers, and so does the
spline-projection redistribution at 16 and 144 markers: such a number is given only as the range
over the five seeds of the committed summary, whose ends take the decimals of the second
significant digit of its width. A range holds the value of another run once it is widened on
each side by its width, except in a row that its page marks as depending on the Julia version.
A time is the measurement of one run, with two significant digits.
`test/standard/results.jl` checks every number of the benchmark against the tables of the run.

## The checkerboard

`hole_case(; k = 2)`: 400 markers in the quadrants ``Q_1`` and ``Q_3`` of the box ``L = 2``,
``V = 1``. Before the remap, 32 of the ``8 \times 8`` cells are empty, and the relative standard
deviation of the counts is 1.06. With the represented density, both maps stop before the fit:
the target points of the density-interpolation flow cover the whole box, and the target weights
``c f`` vanish at the targets in ``Q_2`` and ``Q_4``, where the represented density is zero. The
construction needs a density that is positive on its box.

```@example projection-standard
using ParticleRemapping, CairoMakie
set_theme!(remap_theme())
board = hole_case(; k = 2)
try
    remap(case_method(:projection, board; variant = :represented), board.markers)
catch e
    sprint(showerror, e)
end
```

Because both maps throw before the fit with the represented density, there is no animation for
the represented checkerboard.

With the positive density ``1/4``, both maps move markers into the empty quadrants:

| map | class | markers outside the box | weight in ``Q_2 \cup Q_4`` | empty cells of 64 | relative std | ``F/F_0`` |
|:--|:--|--:|--:|--:|--:|--:|
| kick–drift, positive | `pass` | 0 | 0.0475 (0.035–0.070) | 23 (17–25) | 0.934–1.005 | 0.410 |
| kick–drift, represented | `throws` | | | | | |
| non-separable, positive | `fit` | 0 | 0.0275 (0.023–0.045) | 25 (21–26) | 1.0245 (0.972–1.046) | 0.557 |
| non-separable, represented | `throws` | | | | | |

The exact weight in ``Q_2 \cup Q_4`` is ``1/2``. The total weight and the total momentum are kept
to round-off. The kick–drift map keeps every marker in the velocity box ``|v| \le 1`` at seed
505 and fails at 1 of the five seeds, where markers end outside the box. The fit of the
non-separable map ends on its budget with ``F/F_0 > 0.5`` at 4 of the five seeds, the class
`fit`; it keeps every marker in the box at every seed.
The markers have equal weights, so the stage Hamiltonians do not depend on the weight of a
marker, and each map is the same area-preserving map for every marker
([one map for all markers](@ref one-map-for-all-markers)). It cannot shrink the area of the empty
region, but it can fold the occupied region into filaments that reach into every quadrant, which
fills cells but leaves empty cells between the filaments. The target weights are those of the
positive density, so every marker keeps the weight ``1/400``.

```@example projection-standard
m_kd = case_method(:projection, board)
r_kd = remap(m_kd, board.markers)
plot_remap(board.markers, r_kd.markers; period = (-1, 1),
    titles = ("(a) before", "(b) after the kick–drift map, positive density"))
```

The animation follows the kick and drift stages and the gauge step of the kick–drift map on the
checkerboard with the positive density.

```@example projection-standard
animate_standard("checkerboard-kick-drift.mp4", board, m_kd, r_kd)
nothing # hide
```

```@raw html
<video src="./checkerboard-kick-drift.mp4" controls loop muted playsinline style="width:100%"></video>
```

```@example projection-standard
m_ns = case_method(:nonseparable, board)
r_ns = remap(m_ns, board.markers)
plot_remap(board.markers, r_ns.markers; period = (-1, 1),
    titles = ("(a) before", "(b) after the non-separable map, positive density"))
```

The animation follows the non-separable stages and the gauge step on the checkerboard with the
positive density.

```@example projection-standard
animate_standard("checkerboard-non-separable.mp4", board, m_ns, r_ns)
nothing # hide
```

```@raw html
<video src="./checkerboard-non-separable.mp4" controls loop muted playsinline style="width:100%"></video>
```

## The long run

`wave_case(; N = 900, T = 25)`: the 900 markers of the long run on the box ``L = 2\pi``,
``V = 3``. Before the remap, 31 of the ``10 \times 10`` cells of the box are empty, with the
relative standard deviation 0.850; on the window ``|v| \le 2.25``, 14 cells are empty, with the
relative standard deviation 0.598. With the represented density, which vanishes beyond the
velocities that the initial lattice covers, both maps stop for the same reason as on the
checkerboard. With the positive density:

| map | class | markers outside the box | box: empty cells | box: relative std | window: empty cells | window: relative std | ``F/F_0`` | largest ``\lvert v \rvert`` |
|:--|:--|--:|--:|--:|--:|--:|--:|--:|
| kick–drift, positive | `outside` | 10–29 | 7–10 | 0.712–0.786 | 2–5 | 0.531–0.593 | 0.34–0.48 | 4.34–5.33 |
| kick–drift, represented | `throws` | | | | | | | |
| non-separable, positive | `outside` | 39 (30–39) | 8 (7–10) | 0.815 (0.793–0.820) | 2 (1–5) | 0.62 (0.595–0.655) | 0.7255 | 8.83 |
| non-separable, represented | `throws` | | | | | | | |

Both maps leave a few percent of the markers outside the box and spread the counts on the box
more evenly than before. On the window the kick–drift map evens the counts too, and the
non-separable map spreads them a little more unevenly than before. The velocity of a marker
after the map is ``p^S / (m w^*)``, its momentum after the map over its mass and its target
weight, so a momentum that misses its target at a small target weight gives a large velocity: a
largest speed of 4.34–5.33 over the five seeds after the kick–drift map, and up to 8.83 at seed
0 after the non-separable map with its ``6 \times 7 \times 3`` splines and five fit iterations.

```@example projection-standard
long = wave_case(; N = 900, T = 25)
m_long_kd = case_method(:projection, long)
r_long_kd = remap(m_long_kd, long.markers)
plot_remap(long.markers, r_long_kd.markers; period = (-π, π),
    titles = ("(a) after 500 steps", "(b) after the kick–drift map, positive density"))
```

The animation follows the long run to ``T = 25`` and then the kick–drift map with the positive
density.

```@example projection-standard
run900 = electric_wave_simulation(electric_wave_markers(); record_every = 10)
animate_standard("long-run-kick-drift.mp4", long, m_long_kd, r_long_kd; run = run900)
nothing # hide
```

```@raw html
<video src="./long-run-kick-drift.mp4" controls loop muted playsinline style="width:100%"></video>
```

The animation follows the long run to ``T = 25`` and then the non-separable map with the positive
density.

```@example projection-standard
m_long_ns = case_method(:nonseparable, long)
r_long_ns = remap(m_long_ns, long.markers)
animate_standard("long-run-non-separable.mp4", long, m_long_ns, r_long_ns; run = run900)
nothing # hide
```

```@raw html
<video src="./long-run-non-separable.mp4" controls loop muted playsinline style="width:100%"></video>
```

Both maps throw before the fit on the long run with the represented density, so there is no
animation for those two rows.

## Remaps during the run

With a remap after every 100 steps, the kick–drift map fails at the second remap (``t = 10``) on
Julia 1.13 and at the third remap (``t = 15``) on Julia 1.14. Its fit at ``t = 5`` ends on its
20 iterations (`MAXITERS`), and the first remap leaves some markers outside the velocity box
``|v| \le 3`` of the construction: the largest speed after it is 26.8–36.2. The run then fails
through a target weight that is zero or that underflows. On Julia 1.13 a target weight at
``t = 10`` is zero, and that remap throws `DomainError with 0.0`. On Julia 1.14 the remap at
``t = 10`` passes, and its fit ends on `MAXITERS` after 20 iterations or on `SUCCESS` after one;
where it ends on `SUCCESS`, target weights below ``10^{-200}`` pass the check of positive target
weights (`KNOWN_ISSUES.md`, K18). The remap at ``t = 15`` then throws `DomainError with NaN`.
The construction assumes that every marker lies in its box; a repeated remap needs a box that
grows with the velocities, or a limit on the velocities that the gauge step gives
([limitations](@ref projection-limitations)). The fit of the non-separable map ends on its five
iterations (`MAXITERS`) at ``t = 5`` and at ``t = 10``. The largest speed is ``31.44`` after the
first remap and ``2.6 \cdot 10^{303}`` after the second, where a target weight near the underflow
threshold passes the check of positive target weights (`KNOWN_ISSUES.md`, K18); the remap at
``t = 15`` throws `DomainError with NaN`.
[`standard_remap_history`](@ref ParticleRemapping.standard_remap_history) reports the failure:

```julia
h = standard_remap_history(:projection; variant = :positive)
h.error   # "DomainError with 0.0: …" on Julia 1.13, "DomainError with NaN: …" on 1.14
```

The run takes about two minutes, so the manual does not repeat it. Because both maps fail at
the second or third remap and the manual does not run the remap histories, there is no animation
for the repeated remaps.
