# [Numerical experiments](@id rd-experiments)

```@meta
CurrentModule = ParticleRemapping.Redistribution
```

This page evaluates spline-projection redistribution (`:spline` of
[`standard_method`](@ref ParticleRemapping.standard_method)) on the
[standard experiments](@ref standard-experiments) from the
[standard test set](@ref standard-test-set): the checkerboard `hole_case(; k = 2)`, the full long
run `wave_case(; N = 900, T = 25)`, and the smaller wave-ladder sizes ``N = 16`` and ``N = 144``,
each configured on its case box via [`case_method`](@ref ParticleRemapping.case_method). All
tabulated figures come from the run of 2026-12-04, Julia 1.13.4, ParticleRemapping 0.1.0 and
VlasovMethods 0.5.1 ([results of the benchmark](@ref standard-results)), with classes assigned by
the [failure map](@ref standard-failure-map) and set side by side with the other constructions in
the [comparison](@ref comparison-standard). Because the method projects the markers directly onto
its spline basis without querying an external density, the `:positive` and `:represented` variants
produce identical outcomes. For the dedicated 16-marker tutorial example and the elliptic-hole
stress test, see [the verification set-up](@ref rd-setup) and [hole filling](@ref rd-holes).

## The members of the test set

At the full benchmark sizes — the 400 markers of `hole_case(; k = 2)` and the 900 markers of
`wave_case(; N = 900, T = 25)` — `case_method(:spline, case)` retains the default relaxation step
and throws in the KKT solve on every seed (see [Outside the verification set-up](@ref rd-experiments-failures)):
because [`declustering_relaxation`](@ref) sums pairwise repulsion over all ``N(N - 1)`` pairs,
the default step calibrated for 16 markers pushes relaxed targets outside the spline velocity box
``[-V_{\max}, V_{\max}]``, where all B-splines vanish and the KKT linear solve fails.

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

On the smaller ladder sizes ``N = 16`` and ``N = 144`` at ``T = 25`` (`wave_case(; N = 16, T = 25)`
and `wave_case(; N = 144, T = 25)` on the box ``V = 3``), `case_method` scales the relaxation step
to ``0.006 \cdot 16 / N``. Empty cells and relative standard deviation are measured on the
``10 \times 10`` grid of the box.

| marker set | class | markers outside the box | largest ``\lvert v \rvert`` | empty cells | relative std | change of the total momentum |
|:--|:--|--:|--:|--:|--:|--:|
| `hole_case(; k = 2)`, 400 markers | `throws` | | | | | |
| `wave_case(; N = 900, T = 25)` | `throws` | | | | | |
| `wave_case(; N = 16, T = 25)` | `pass` | 0–0 | 1.87–2.71 | 84–88 | 2.29–2.89 | |
| `wave_case(; N = 144, T = 25)` | `outside` | 4–88 | 8–386 | 39–62 | 1.25–1.51 | 0.00–0.80 |

Because the seed-0 digits of both passing/completing rows shift under ``10^{-13}`` relative
position perturbations or across Julia minor versions, the table reports only the ranges across
the five seeds (following the quoting convention of the
[projection's experiments](@ref projection-experiments)). Although the pairwise Hamiltonian remains
a mean-field Hamiltonian obeying Liouville hole persistence in ``(x, p)``, breaking
translation-invariant decoupling together with phase-space stretching and the non-uniform KKT
spline weight step (the [gauge step](@ref gauge-step)) moves markers into empty ``(x, v)`` cells.

At ``N = 16`` — the same marker count and regime as the [verification set-up](@ref rd-setup) —
all five seeds pass in the 2026-12-04 benchmark run; sensitivity of the seed-0 class across Julia
versions is documented in [Known issues](@ref verification-known-issues) and
[Verification: spline-projection redistribution](@ref rd-verification). At ``N = 144``, every seed
leaves markers outside ``\lvert v \rvert \le 3``, with largest speed 8–386 and relative total
momentum drift 0.00–0.80: the single-step forward Newton solve loses convergence onto the
identity-connected branch, mirroring the caustic failure analysed in
[hole filling](@ref rd-holes).

```@example rd-standard
small = wave_case(; N = 16, T = 25)
m_small = case_method(:spline, small)
r_small = remap(m_small, small.markers)
plot_remap(small.markers, r_small.markers; period = (-π, π),
    titles = ("(a) 16 markers at T = 25", "(b) after the redistribution"))
```

The animation tracks the 16 markers through the wave evolution to ``T = 25``, along the
pseudo-time implicit midpoint step at old weights, and through the final gauge step; intermediate
pseudo-time states reach large speeds (``\lvert v \rvert`` up to about 72) before the KKT weights
bring the markers onto their target velocities:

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

For `wave_case(; N = 144, T = 25)`, the 40 pseudo-time Newton solves required by `remap_frames`
exceed the manual build time budget, so this row displays its static figure and has no animation.

The repeated-remap history uses the full 900-marker long run, where the construction throws in the
KKT solve; there is therefore no animation for the repeated remaps.
