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
of the run of 2026-11-29, Julia 1.13.4, ParticleRemapping 0.1.0 and VlasovMethods 0.5.1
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

With the positive density ``1/4``, both maps move markers into the empty quadrants:

| map | class | markers outside the box | weight in ``Q_2 \cup Q_4`` | empty cells of 64 | relative std | ``F/F_0`` |
|:--|:--|--:|--:|--:|--:|--:|
| kick–drift, positive | `outside` | 3 | 0.180 (0.18–0.38) | 13 (2–13) | 0.54–0.82 | 0.621 |
| kick–drift, represented | `throws` | | | | | |
| non-separable, positive | `outside` | 1 | 0.360 (0.338–0.390) | 19 (14–20) | 0.9274 (0.79–0.94) | 0.394 |
| non-separable, represented | `throws` | | | | | |

The exact weight in ``Q_2 \cup Q_4`` is ``1/2``. The total weight and the total momentum are kept
to round-off. The kick–drift map leaves markers outside the velocity box ``|v| \le 1`` at every
seed; the non-separable map leaves 1 marker outside at seed 505 and fails at 1 of the five seeds.
The markers have equal weights, so the stage Hamiltonians do not depend on the weight of a
marker, and each map is the same area-preserving map for every marker
([one map for all markers](@ref one-map-for-all-markers)). It cannot shrink the area of the empty
region, but it can fold the occupied region into filaments that reach into every quadrant, which
fills cells but leaves empty cells between the filaments. The target weights are those of the
positive density, so every marker keeps the weight ``1/400``.

```@example projection-standard
kick_drift = remap(case_method(:projection, board), board.markers).markers
plot_remap(board.markers, kick_drift; period = (-1, 1),
    titles = ("(a) before", "(b) after the kick–drift map, positive density"))
```

```@example projection-standard
nonseparable = remap(case_method(:nonseparable, board), board.markers).markers
plot_remap(board.markers, nonseparable; period = (-1, 1),
    titles = ("(a) before", "(b) after the non-separable map, positive density"))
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
| kick–drift, positive | `outside` | 211–236 | 5–11 | 0.89–1.02 | 3–6 | 0.73–0.89 | 0.25–0.39 | 33–75 |
| kick–drift, represented | `throws` | | | | | | | |
| non-separable, positive | `outside` | 219 (209–221) | 11 (8–11) | 1.15 (1.079–1.169) | 12 (9–14) | 1.01 (0.945–1.043) | 0.563 | 65.16 |
| non-separable, represented | `throws` | | | | | | | |

Both maps leave about a quarter of the markers outside the box and spread the counts more
unevenly than before. The velocity of a marker after the map is ``p^S / (m w^*)``, its momentum
after the map over its mass and its target weight, so a momentum that misses its target at a
small target weight gives a large velocity: a largest speed of 33–75 over the five seeds after
the kick–drift map, and up to 65.16 at seed 0 after the non-separable map with its
``6 \times 7 \times 3`` splines and five fit iterations.

```@example projection-standard
long = wave_case(; N = 900, T = 25)
long_kick_drift = remap(case_method(:projection, long), long.markers).markers
plot_remap(long.markers, long_kick_drift; period = (-π, π),
    titles = ("(a) after 500 steps", "(b) after the kick–drift map, positive density"))
```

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

The run takes about two minutes, so the manual does not repeat it.
