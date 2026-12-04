# [Numerical experiments](@id rd-experiments)

```@meta
CurrentModule = ParticleRemapping.Redistribution
```

The [standard experiments](@ref standard-experiments) with the spline-projection redistribution
(`:spline` of [`standard_method`](@ref ParticleRemapping.standard_method)), on members of the
[standard test set](@ref standard-test-set): the checkerboard `hole_case(; k = 2)`, the long run
`wave_case(; N = 900, T = 25)`, and the long run at the sizes 16 and 144 of the wave ladder,
each on the box of the case. The method is that of
[`case_method`](@ref ParticleRemapping.case_method) for the case. The numbers are those of the run
of 2026-12-04, Julia 1.13.4, ParticleRemapping 0.1.0 and VlasovMethods 0.5.1
([results of the benchmark](@ref standard-results)): the value at the default seed, and in
parentheses the range over the five seeds of the case. The class of each row is that of the
[failure map](@ref standard-failure-map). The [comparison](@ref comparison-standard) sets the
results beside those of the other constructions. The construction computes everything from the
markers, so the two density variants give the same result. Its own example is on the page
[the verification set-up](@ref rd-setup), and a lattice with an elliptic hole on the page
[hole filling](@ref rd-holes).

## The members of the test set

At the full sizes, the 400 markers of `hole_case(; k = 2)` and the 900 markers of
`wave_case(; N = 900, T = 25)`, the construction keeps its defaults and stops in the KKT solve
at every seed, as for the 900 markers of [K2](@ref rd-experiments-failures): the relaxation sums
the repulsion over all pairs, its default step fits 16 markers, and the relaxed targets leave the
velocity box of the spline basis. A construction that throws shows no figure.

```@example rd-standard
using ParticleRemapping, CairoMakie
set_theme!(remap_theme())
failure(case) =
    try
        remap(case_method(:spline, case), case.markers)
    catch e
        sprint(showerror, e)
    end
(checkerboard = failure(hole_case(; k = 2)), long_run = failure(wave_case(; N = 900, T = 25)))
```

Because the construction throws in the KKT solve on `hole_case(; k = 2)` and
`wave_case(; N = 900, T = 25)`, there is no animation for the full-size experiments.

## The sizes 16 and 144

At every other size the relaxation step is scaled to ``0.006 \cdot 16 / N``. The long run at
``T = 25`` with 16 and with 144 markers, `wave_case(; N = 16, T = 25)` and
`wave_case(; N = 144, T = 25)`, on the box ``V = 3``; the empty cells and the relative standard
deviation are those of the ``10 \times 10`` cells of the box.

| marker set | class | markers outside the box | largest ``\lvert v \rvert`` | empty cells | relative std | change of the total momentum |
|:--|:--|--:|--:|--:|--:|--:|
| `hole_case(; k = 2)`, 400 markers | `throws` | | | | | |
| `wave_case(; N = 900, T = 25)` | `throws` | | | | | |
| `wave_case(; N = 16, T = 25)` | `pass` | 0–0 | 1.87–2.71 | 84–88 | 2.29–2.89 | |
| `wave_case(; N = 144, T = 25)` | `outside` | 4–88 | 8–386 | 39–62 | 1.25–1.51 | 0.00–0.80 |

The values at seed 0 of these two rows move at their digits with the positions moved by
``10^{-13}`` relative or on Julia 1.14, so the rows give only the ranges over the five seeds (the
quoting rule of the [projection's experiments](@ref projection-experiments)). The pairwise
Hamiltonian couples the markers, so the step can move markers into empty cells. With 16 markers,
the size and the kind of distribution of the [verification set-up](@ref rd-setup), the remap
passes at every seed in the run of the tables. On Julia 1.14 it leaves markers outside the box
at seed 0, so the class of this row depends on the Julia version (`KNOWN_ISSUES.md`, K36). With
144 markers it leaves markers outside the box at every seed; over the five seeds the largest
speed is 8–386, and the Newton solve changes the total momentum by 0.00–0.80 relative: the end
point is not the step that the parameters describe, as in [K3](@ref rd-holes).

```@example rd-standard
small = wave_case(; N = 16, T = 25)
m_small = case_method(:spline, small)
r_small = remap(m_small, small.markers)
plot_remap(small.markers, r_small.markers; period = (-π, π),
    titles = ("(a) 16 markers at T = 25", "(b) after the redistribution"))
```

The animation follows the 16 markers through the run to ``T = 25`` and then through the
pseudo-time spline step and the gauge step; the intermediate spline step reaches large
velocities (``|v|`` up to about 72), so the markers before the remap lie in a narrow band.

```@example rd-standard
run16 = electric_wave_simulation(electric_wave_markers(; Nx = 4, Nv = 4); record_every = 10)
animate_standard("long-run-spline-16.mp4", small, m_small, r_small; run = run16)
nothing # hide
```

```@raw html
<video src="./long-run-spline-16.mp4" controls loop muted playsinline style="width:100%"></video>
```

```@example rd-standard
medium = wave_case(; N = 144, T = 25)
medium_after = remap(case_method(:spline, medium), medium.markers).markers
plot_remap(medium.markers, medium_after; period = (-π, π),
    titles = ("(a) 144 markers at T = 25", "(b) after the redistribution"))
```

For `wave_case(; N = 144, T = 25)` the 40 pseudo-time Newton solves of `remap_frames` exceed the
one-minute budget of a manual build, so this row keeps its static figure and has no animation.

The run with repeated remaps needs the full long run, so the construction has no result there
and there is no animation for the repeated remaps.
