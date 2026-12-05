# [Numerical experiments](@id projection-experiments)

```@meta
CurrentModule = ParticleRemapping.Projection
```

This page evaluates the kick–drift map (`:projection`) and the non-separable map (`:nonseparable`)
of [`standard_method`](@ref ParticleRemapping.standard_method) on the
[standard experiments](@ref standard-experiments): the checkerboard `hole_case(; k = 2)` at seed
505 and the long run `wave_case(; N = 900, T = 25)` at seed 0, each built with
[`case_method`](@ref ParticleRemapping.case_method). All benchmark numbers come from the run of
2026-12-04, Julia 1.13.4, ParticleRemapping 0.1.0 and VlasovMethods 0.5.1
([results of the benchmark](@ref standard-results)): each cell reports the value at the default
seed and, in parentheses, the range across the five seeds of the case (a range alone marks cells
whose default-seed digits move under ``10^{-13}`` perturbation or across Julia minor versions;
see [Verification](@ref projection-verification) for the complete quoting and rounding rules).
Failure classes follow the [failure map](@ref standard-failure-map), and
[Comparison and open questions](@ref comparison-standard) places these numbers beside the other
constructions. For structural identities see [Structural statements](@ref projection-checks), and
for the detailed hole-filling and low-rank push studies see
[Hole filling](@ref projection-hole-filling).

Both maps use `GeometricSolvers`'s `GaussNewton(; globalization = DogLeg())` fit with the
standard-benchmark budgets of 20 iterations for the kick–drift map and 5 iterations for the
non-separable map. Every fit on this page stops on its iteration budget (`MAXITERS`), so ``F/F_0``
measures the objective reduction achieved within that budget rather than at a stationary point.

## The checkerboard

`hole_case(; k = 2)` places 400 equal-weight markers in quadrants ``Q_1`` and ``Q_3`` of the box
``L = 2``, ``V = 1``. Before the remap, 32 of the ``8 \times 8`` cells are empty, and the relative
standard deviation of the cell counts is 1.06. With the represented density, both maps stop before
the fit: the density-interpolation flow sends targets into the empty quadrants ``Q_2`` and ``Q_4``,
where the represented density vanishes and the consistent target weights ``c f / g^*_h`` are zero.
Hamiltonian particle projection therefore requires a density that is strictly positive across the
target support.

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

Because both maps throw before the fit with the represented density, there is no animation for the
represented checkerboard.

With the strictly positive uniform density ``1/4``, both maps move markers into the empty
quadrants:

| map | class | markers outside the box | weight in ``Q_2 \cup Q_4`` | empty cells of 64 | relative std | ``F/F_0`` |
|:--|:--|--:|--:|--:|--:|--:|
| kick–drift, positive | `outside` | 4 (4–14) | 0.0687 (0.050–0.087) | 19 (16–22) | 0.932–0.979 | 0.346 |
| kick–drift, represented | `throws` | | | | | |
| non-separable, positive | `outside` | 3 (2–14) | 0.0558 (0.037–0.061) | 22 (20–24) | 0.980 (0.963–1.043) | 0.248 |
| non-separable, represented | `throws` | | | | | |

The continuum weight in ``Q_2 \cup Q_4`` is ``1/2``. Total weight and total momentum are conserved
to round-off. Although both maps cut ``F/F_0`` well below ``0.5``, both push a few markers past
the box boundary ``|v| \le 1`` at every seed (`outside`): the kick–drift map fails on 5 of the five
seeds with largest speed 1.066–1.096, and the non-separable map fails on 5 of the five seeds with
largest speed 1.009–1.080.

This benchmark illustrates the geometric obstruction of
[one map for all markers](@ref one-map-for-all-markers): because the incoming checkerboard markers
carry equal weights, the log-weight spline basis falls back to ``[\ln w, \ln w + 1]``, making the
stage Hamiltonians weight-independent. Consequently, ``R_\theta`` acts as a single area-preserving
diffeomorphism of ``(x, v)``. It cannot shrink the phase-space area of the empty quadrants, so it
instead stretches the occupied region into filaments reaching across ``Q_2`` and ``Q_4``, reducing
the empty cell count while leaving gaps between filaments. The final gauge step assigns consistent
target weights ``w^* \propto f / g^*_h`` for `target_exponent = 0.25`, giving slightly smaller
weights where ``g^*_h`` is denser and larger weights where it is sparser.

```@example projection-standard
m_kd = case_method(:projection, board)
r_kd = remap(m_kd, board.markers)
plot_remap(board.markers, r_kd.markers; period = (-1, 1),
    titles = ("(a) before", "(b) after the kick–drift map, positive density"))
```

The animation tracks the kick–drift stages and gauge step on the positive-density checkerboard:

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

The animation tracks the non-separable implicit-midpoint stages and gauge step on the same case:

```@example projection-standard
animate_standard("checkerboard-non-separable.mp4", board, m_ns, r_ns)
nothing # hide
```

```@raw html
<video src="./checkerboard-non-separable.mp4" controls loop muted playsinline style="width:100%"></video>
```

## The long run

`wave_case(; N = 900, T = 25)` evolves 900 markers through 500 drift–kick–drift steps in a
two-wave electric field on ``L = 2\pi``, ``V = 3``. Before remapping, 31 of the ``10 \times 10``
cells on the box are empty with relative standard deviation 0.850; on the core window
``|v| \le 2.25``, 14 cells are empty with relative standard deviation 0.598. With the represented
density (which vanishes outside the initial velocity lattice), both maps again throw before the
fit. With the positive density:

| map | class | markers outside the box | box: empty cells | box: relative std | window: empty cells | window: relative std | ``F/F_0`` | largest ``\lvert v \rvert`` |
|:--|:--|--:|--:|--:|--:|--:|--:|--:|
| kick–drift, positive | `outside` | 8–22 | 13–18 | 0.784–0.816 | 7–9 | 0.590–0.610 | 0.47–0.61 | 4.18–4.60 |
| kick–drift, represented | `throws` | | | | | | | |
| non-separable, positive | `outside` | 25 (11–25) | 10 (8–14) | 0.787 (0.787–0.843) | 5 (2–5) | 0.614 (0.598–0.634) | 0.753 | 6.18 |
| non-separable, represented | `throws` | | | | | | | |

Both maps cut the number of empty cells roughly in half on both the full box and the core window,
while pushing a few percent of markers beyond ``|v| = 3``. Because the gauge step computes
``v'_a = p^S_a / (m w^*_a)``, any residual momentum mismatch at a small tail target weight produces
a large output speed: 4.18–4.60 across the five seeds for the kick–drift map, and 6.18 at seed 0
for the non-separable map (which uses ``6 \times 7 \times 3`` splines and 5 fit iterations).

```@example projection-standard
long = wave_case(; N = 900, T = 25)
m_long_kd = case_method(:projection, long)
r_long_kd = remap(m_long_kd, long.markers)
plot_remap(long.markers, r_long_kd.markers; period = (-π, π),
    titles = ("(a) after 500 steps", "(b) after the kick–drift map, positive density"))
```

The animation follows the two-wave evolution up to ``T = 25`` and then the kick–drift remap:

```@example projection-standard
run900 = electric_wave_simulation(electric_wave_markers(); record_every = 10)
animate_standard("long-run-kick-drift.mp4", long, m_long_kd, r_long_kd; run = run900)
nothing # hide
```

```@raw html
<video src="./long-run-kick-drift.mp4" controls loop muted playsinline style="width:100%"></video>
```

The animation below shows the same run followed by the non-separable remap:

```@example projection-standard
m_long_ns = case_method(:nonseparable, long)
r_long_ns = remap(m_long_ns, long.markers)
animate_standard("long-run-non-separable.mp4", long, m_long_ns, r_long_ns; run = run900)
nothing # hide
```

```@raw html
<video src="./long-run-non-separable.mp4" controls loop muted playsinline style="width:100%"></video>
```

Because both maps throw before the fit on the long run with the represented density, there is no
animation for those two rows.

## Remaps during the run

Applying remaps repeatedly every 100 steps (`t = 5, 10, 15, 20`) exposes a compounding boundary
failure whenever markers escape the velocity box ``|v| \le 3``. At ``t = 5``, the first kick–drift
fit ends on `MAXITERS` and leaves markers outside ``|v| \le 3`` with speeds ``26.8``–``36.2`` (and
``31.44`` for the non-separable map). Because the Moser flow is defined only inside ``[-V, V]``,
escaped markers receive diverging targets at ``t = 10`` where the Maxwellian positive density
either underflows to exact ``0.0`` (causing `remap` to throw `DomainError with 0.0`) or underflows
to subnormal positive weights (e.g. ``\lesssim 10^{-200}``) that pass the positivity check,
overflow the post-remap velocity and fit objective to ``\infty``, and trigger
`DomainError with NaN` at ``t = 15``. Full platform-by-platform failure logs are catalogued in
[Verification](@ref projection-verification) and the
[known-issues appendix](@ref verification-known-issues).

Running repeated remaps reliably therefore requires either a velocity box that expands dynamically
with the marker support or an explicit velocity cap during the fit and gauge step
([Limitations](@ref projection-limitations)). [`standard_remap_history`](@ref ParticleRemapping.standard_remap_history)
records the error cleanly:

```julia
h = standard_remap_history(:projection; variant = :positive)
h.error   # DomainError from zero or underflowed tail target weights at t = 10 or t = 15
```

Because both maps fail by the second or third remap and the full history run takes about two
minutes, there is no animation for the repeated remaps.
