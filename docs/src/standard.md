# [Standard experiments](@id standard-experiments)

```@meta
CurrentModule = ParticleRemapping
```

Every construction of the manual remaps the same two marker sets and reports the same measures.
The page *Numerical experiments* of each chapter shows the results of its construction; the
[comparison](@ref comparison-standard) sets them side by side. The two marker sets come from the
sliced chapter, where they are suites 5a and 5b: a checkerboard with two empty quadrants, and
the markers of a long run in a two-wave electric field. Both are members of the
[standard test set](@ref standard-test-set): the checkerboard is `hole_case(; k = 2)`
([`hole_case`](@ref)) and the long run is `wave_case(; N = 900, T = 25)`
([`wave_case`](@ref)), each at its default seed and on its default box. The
[results of the benchmark](@ref standard-results) give every construction on the whole test set,
from the run of 2026-12-04, Julia 1.13.4, ParticleRemapping 0.1.0 and VlasovMethods 0.5.1. They
show the behaviour that the
[obstructions](@ref obstructions) predict: a map that is the same for every marker keeps the area
of a hole, a construction that keeps the positions cannot fill a hole in ``x``, and a construction
that couples the markers can.

## [The checkerboard](@id standard-checkerboard)

[`checkerboard_markers`](@ref): ``N = 400`` markers of weight ``1/400`` (``m = 1``), uniform in
the quadrants ``Q_1 = [0, 1)^2`` and ``Q_3 = [-1, 0)^2`` of ``[-1, 1]^2``; ``Q_2`` and ``Q_4`` hold
no marker, and both marginals are uniform. The box is periodic in ``x``. Two densities go with the
markers, as the keyword `variant` of [`checkerboard_density`](@ref):

- `:represented`, the density that the markers represent: ``1/2`` in ``Q_1`` and ``Q_3``, zero in
  ``Q_2`` and ``Q_4``. A remap that keeps the represented density cannot put weight into the empty
  quadrants; it can only move markers of small weight there.
- `:positive`, the uniform density ``1/4`` on ``[-1, 1]^2``. The markers are a sample of it with a
  hole: their weights ``1/N`` are those of a sample of ``1/4`` with the uniform marker density
  ``N/4`` on ``[-1, 1]^2``. A remap that keeps this density fills the empty quadrants with the weight
  ``1/2``.

The density matters only for the constructions that take one: the Hamiltonian particle
projection (its target weights) and the canonical transport (its target density). The other
constructions compute everything from the markers, so both variants give the same result.

`hole_case(; k = 2)` holds these markers at its default seed 505, on the box ``L = 2``,
``V = 1``. [`run_case`](@ref) remaps them with a construction and measures them before and
after the remap with the measures of the test set: [`case_evenness`](@ref) counts the markers in
the ``8 \times 8`` cells of the box. Before the remap, the case has 32 of the 64 cells empty, and
the relative standard deviation of the counts is 1.06.

## [The long run in an electric field](@id standard-long-time)

[`standard_wave_markers`](@ref): ``30 \times 30`` markers at the cell centres of
``[-\pi, \pi) \times [-1.4, 1.4]`` with weights ``\propto f_0(x, v)``,
``f_0 = (1 + 0.35 \cos x)(0.40 + v^2) e^{-v^2/1.4}`` (``\sum w = 1``, ``m = 1.2``), pushed by 500
drift–kick–drift steps of ``\Delta t = 0.05`` through the field
``E(t, x) = -0.85 \sin x - 0.75 \sin(2x - 1.3 t)`` to ``T = 25``
([`electric_wave_markers`](@ref), [`electric_wave_simulation`](@ref)). The markers cluster along
the filaments of the two waves. `wave_case(; N = 900, T = 25)` holds them at its default seed 0,
on the box ``L = 2\pi``, ``V = 3``. Before the remap, [`case_evenness`](@ref) finds 31 of the
``10 \times 10`` cells of the box empty, with the relative standard deviation 0.850 of the
counts. On the window ``|v| \le 2.25`` of suite 5b, the ``10 \times 10`` cells of
``[-\pi, \pi) \times [-2.25, 2.25]``, 14 cells are empty, with the relative standard deviation
0.598. The pages give both measures of the long run: on the box of the case, which holds every
marker, and on the window, which leaves out the markers with ``|v| > 2.25``. Two densities go
with the markers, as the keyword `variant` of [`electric_wave_density`](@ref), both computed
exactly by the inverse of the discrete steps:

- `:represented`: ``f_0`` at the foot of the characteristic, cut to ``|v| \le 1.4`` at ``t = 0``,
  where the lattice holds markers. This is the density that the markers represent.
- `:positive`: ``f_0`` at the foot of the characteristic without the cut. It is positive
  everywhere; the markers do not sample its tails.

[`run_case`](@ref) remaps the markers once at ``T = 25``. [`standard_remap_history`](@ref) runs
the simulation again with a remap after every 100 steps (``t = 5, 10, 15, 20``) and records the
number of empty cells and the relative standard deviation of the cell counts every 10 steps,
beside the run without remaps.

```@example standard
using ParticleRemapping, CairoMakie
set_theme!(remap_theme())
plot_remap(hole_case(; k = 2).markers, wave_case(; N = 900, T = 25).markers;
    titles = ("(a) the checkerboard", "(b) the long run at T = 25"))
```

The animation follows the long run without remaps to ``T = 25``, with the empty cells and ten
times the relative standard deviation of the cell counts below.

```@example standard
run = electric_wave_simulation(electric_wave_markers(); record_every = 10)
h_plain = cell_count_history(run.snapshots, run.times)
animate_long_time_run("standard-long-run.mp4", run, h_plain)
nothing # hide
```

```@raw html
<video src="./standard-long-run.mp4" controls loop muted playsinline style="width:100%"></video>
```

## [The constructions and their parameters](@id standard-parameters)

[`standard_method`](@ref) gives the method of each construction, keyed by
[`STANDARD_METHODS`](@ref), and [`case_method`](@ref) the method for a case: the same parameters
with the box of the case, except two. The projection and the non-separable stages move the
markers to the target marker density ``g \propto f_h^{a}`` with `target_exponent = 0.25` (see
[`projection_targets`](@ref ParticleRemapping.Projection.projection_targets)), in place of the
equidistribution on the box, and the sliced map takes the largest ``\lvert v \rvert`` of the
case's markers as its target box ``V_{\max}``. The constructions on ``[0, L)`` see the markers
through a [`ShiftedRemap`](@ref), which shifts the positions into ``[0, L)`` and back. The table
gives the methods of [`case_method`](@ref) on the two members, the checkerboard
`hole_case(; k = 2)` on the box ``L = 2``, ``V = 1`` and the long run
`wave_case(; N = 900, T = 25)` on the box ``L = 2\pi``, ``V = 3``.

| key | method | checkerboard | long run |
|:--|:--|:--|:--|
| `:projection` | [`KickDriftRemap`](@ref ParticleRemapping.Projection.KickDriftRemap), 20 fit iterations, `target_exponent = 0.25` | ``L = 2``, ``V = 1``, ``12 \times 13`` hats | ``L = 2\pi``, ``V = 3``, ``16 \times 17`` hats |
| `:nonseparable` | [`NonSeparableRemap`](@ref ParticleRemapping.Projection.NonSeparableRemap), ``6 \times 7 \times 3`` splines, 5 fit iterations, `target_exponent = 0.25` | as above | as above |
| `:spline` | [`SplineRedistribution`](@ref ParticleRemapping.Redistribution.SplineRedistribution) | ``L = 2``, ``V_{\max} = 1``, ``\sigma_x = 0.5``, ``\sigma_v = 0.5`` | ``L = 2\pi``, ``V_{\max} = 3``, ``\sigma_x = \pi/2``, ``\sigma_v = 1.2`` |
| `:gauge` | [`GaugeRezoning`](@ref ParticleRemapping.Remapping.GaugeRezoning), ``\mathcal{K} = \{0, 2\}`` | 8 nodes | 16 nodes |
| `:transport` | [`CurrentQuantileMatching`](@ref ParticleRemapping.Remapping.CurrentQuantileMatching), ``\psi = \mathrm{id}``, a [`DensityTarget`](@ref ParticleRemapping.Remapping.DensityTarget) | 8 cells, ``|v| \le 1`` | 16 cells, ``|v| \le 3`` |
| `:sliced` | [`SlicedQuantileRemap`](@ref ParticleRemapping.SlicedRedistribution.SlicedQuantileRemap), ``V_{\max}`` the largest ``\lvert v \rvert`` of the markers | ``L_x = 1``, ``B_v = 10``, ``B_x = 20``, ``h_x = h_v = 0.15`` | ``L_x = \pi``, ``B_v = 15``, ``B_x = 90`` |

The canonical transport takes the identity as its canonical map: the experiments ask what a
remap does to these markers, and no admissible map is known for them. The spline-projection
redistribution keeps its defaults at the full sizes, where its relaxation fails
([K2](@ref rd-experiments-failures)). At every other size, such as the 16 and 144 markers of
`wave_case` on its [experiments page](@ref rd-experiments), the relaxation step is scaled to
``0.006 \cdot 16 / N``.

A construction that fails on a case reports the failure: [`run_case`](@ref) records the class
and the message of the exception, and the failure map gives the row the class `:throws`. Such a
failure is a result of the experiment.

## [The standard test set](@id standard-test-set)

The standard test set grades the two experiments above into ladders of cases, so that every
construction meets a weak and a strong form of each difficulty with the same measures. Each case
is a [`StandardCase`](@ref): a marker set on one box ``\Omega = [-L/2, L/2) \times [-V, V]``,
periodic in ``x``, with the exact density that goes with it. Where the markers represent a density
with holes, the case holds both variants of [`case_density`](@ref), `:represented` and
`:positive`, as the two experiments above do; otherwise it holds one density in both.

**The box.** Every marker of a case lies in its box: [`StandardCase`](@ref) refuses a marker with
``|v| > V``. Each case has one box for all its markers. For the families W, S1 and S4 the box
``V`` is a keyword, which a benchmark sweeps; the families C, E, S2 and S3 keep the box of their
density. A marker outside the box after a remap is a structure failure: the hat projection clamps
it onto the edge nodes of the box (`_hat_weights` in `src/projection/targets.jl`), so the next
deposit, remap or push sees it on the edge of the box.

**The families.** [`STANDARD_LADDERS`](@ref) lists their rungs, sizes and seeds.

- W, the wave ladder, [`wave_case`](@ref): the markers of the long run after the time ``T``, for
  ``T \in \{0, 1.25, 2.5, 5, 10, 15, 25\}`` and ``N \in \{16, 144, 576, 900\}``, on the box
  ``L = 2\pi`` and ``V = 3`` by default, for every rung, size and seed. Seed 0 pushes the lattice
  of the long run; the seeds 1 to 4 move each lattice point to a random point of its cell and
  weight it by ``f_0`` there. The densities are those of [`electric_wave_density`](@ref) at the
  same time; they differ wherever the characteristic starts at ``|v| > 1.4``, which the lattice
  does not fill. The rung ``T = 0`` is the first rung of the ladder, not an even filling of its
  box.
- C, the hole ladder, [`hole_case`](@ref): 400 markers of weight ``1/400`` on the occupied cells
  of the ``k \times k`` checkerboard of ``[-1, 1]^2``, ``k \in \{1, 2, 4, 8\}``, seeds 505 to
  509, on the box ``L = 2``, ``V = 1``. ``k = 2`` is the checkerboard above. The represented
  density is constant on the occupied cells and zero in the holes; the positive density is ``1/4``
  on the box.
- E, do no harm, [`lattice_case`](@ref): the plain and the deformed lattice of
  [`lattice_example`](@ref) with 144 and 576 markers, on the box ``L = 2\pi``, ``V = 4``, with
  their exact density. The markers already fill the box with no hole and represent their density,
  so a remap should not make them worse: E is the do-no-harm family.
- S, the stress cases, [`stress_case`](@ref), with 144 and 576 markers: S1, sparse tails, a
  sample of ``(1 + 0.1 \cos x)\, e^{-v^2/2}/\sqrt{2\pi}`` on the box ``V``, ``4`` by default; S2,
  weights over decades, a lattice weighted by a Maxwellian with a narrow beam at ``v = 4``, on
  ``V = 6``; S3, one dense cluster, a Gaussian sample of the widths ``0.1 L`` and ``0.6``, on
  ``V = 3``; S4, the clustered markers of [`clustered_example`](@ref), on the box ``V``, ``3.5``
  by default.

**The reference.** [`GridResample`](@ref) puts the ``N = n^2`` markers on the cell centres of an
``n \times n`` lattice of the box and weights them by a density: the lumped projection of the
markers on the hats of the box, or the exact density of the case
([`REFERENCE_METHODS`](@ref)). It keeps the total weight and nothing else; it is not symplectic.
It shows what a resample that ignores the structure gives on each case.

**The measures** compare the markers with the box and the density of the case:
[`case_evenness`](@ref), the cell counts on the box and on the support of the represented density
(and on the window ``|v| \le 2.25`` of the wave experiment for W); [`case_outside`](@ref), the
markers outside the box and the non-finite ones; [`case_representation`](@ref), the smoothed
markers against the smoothed density; [`case_charge_noise`](@ref), the grid charge against the
exact one;
[`case_weights`](@ref), the spread of the weights; and, for a remap,
[`case_conservation`](@ref) and [`case_displacement`](@ref). [`case_reference`](@ref) computes
the integrals of the density once for both measures of a case.

**The driver.** [`case_method`](@ref) gives the method of a construction for a case: the
parameters of [`standard_method`](@ref) with the box of the case, the target exponent 0.25 for
the projection and the non-separable stages, and for the sliced map the largest
``\lvert v \rvert`` of the case's markers as its target box and the slice counts nearest to
those of the experiment scaled with ``\sqrt{N}`` among the divisors of ``N``.
[`run_case`](@ref) runs a method on a case and returns one row of every measure before and after,
the conservation, the displacement and the state of the solver. A `DomainError`, an
`ArgumentError` or a failure of a factorisation in the remap is recorded with its class and
message, any other exception is thrown again, and a non-finite result is a failure; the row
records the markers outside the box after a remap and classifies nothing more.

## [Family P](@id standard-family-p)

The family P remaps the markers in the middle of a self-consistent Vlasov–Poisson run of
VlasovMethods' particle model: [`run_pic`](@ref) marches the markers by its leapfrog through the
field of a periodic spline Poisson solver with 16 cells, and remaps them after every ``R``
steps. Its cases and its runner need `using VlasovMethods`.

- P1, the two-stream instability, [`two_stream_case`](@ref): the density
  ``f_0(x, v) = (1 + \alpha \cos kx)\, v^2 e^{-v^2/2} / \sqrt{2\pi}``, ``\alpha = 10^{-3}``,
  ``k = 0.5``, on ``L = 4\pi``, with the markers cut to ``|v| \le 5`` and the box ``V = 6``.
  Two loaders: `:lattice`, the ``n \times n`` cell centres weighted by ``f_0``, with 900 and 3600
  markers; and `:sample`, 900 markers of equal weight drawn with the seeds 1 to 5. A run takes
  400 steps of ``\Delta t = 0.1`` with a remap every ``R = 40`` steps.
- P2, the bump-on-tail instability, [`bump_on_tail_case`](@ref): the markers of VlasovMethods'
  own draw of `BumpOnTail(κ = 0.3)` on ``L = 2\pi/0.3`` and the box ``V = 8``, with 2500 and
  ``10^4`` markers and the seeds 1234, 1 and 2. A run takes 250 steps of ``\Delta t = 0.1``
  with a remap every ``R = 50`` steps.

The constructions are those of [`PIC_METHODS`](@ref), each built by [`pic_method`](@ref): the
transport and `:grid_exact` need the exact density, which a run knows only at ``t = 0``, and the
projection and the non-separable stages project the density of the markers. The measures of a
run: the growth rate ``\gamma``, half the least-squares slope of ``\log W`` of the field energy
``W`` over the window of [`FAILURE_LIMITS`](@ref), P1 on ``(12, 25)`` and P2 on ``(5, 17.5)``,
against the rate ``\gamma_{\mathrm{ref}}`` of the same run without remaps; the markers outside
the box after each remap; and the conservation of each remap.

## [Results of the benchmark](@id standard-results)

`scripts/standard/benchmark.jl` runs every construction and the two references of
[`REFERENCE_METHODS`](@ref) on the families W, C, E, S and P, with the seeds, the sizes and the
boxes of the test set, and judges each row by the failure map. The results below are those of
the run of 2026-12-04, Julia 1.13.4, ParticleRemapping 0.1.0 and VlasovMethods 0.5.1, one
single-threaded process per family and per size of W. The directory
`docs/src/assets/standard/` of the repository holds its tables: for each run directory the
summary with one line per configuration, the value at the first seed and the smallest and the
largest value over the seeds; the failure maps and `tb.csv` of W; the runs of P; and the runs of
the cost subset.

### [The failure map](@id standard-failure-map)

[`failure_class`](@ref) gives a row the first class of its failure in this order, or `:pass`
when it has none; the thresholds are those of [`FAILURE_LIMITS`](@ref), and every comparison is
strict.

- `:throws`: the remap throws a `DomainError`, an `ArgumentError`, a `SingularException` or a
  `LAPACKException`.
- `:nonfinite`: the remap returns a non-finite position, velocity or weight, or a run of P a
  non-finite field energy.
- `:outside`: a marker lies outside the velocity box of the case after the remap.
- `:weight` and `:momentum`: a construction that keeps the total weight or the total momentum
  changes it by more than ``10^{-10}`` relative.
- `:fit`: the fit of the projection or of the non-separable stages ends with a return code other
  than `SUCCESS` and ``F/F_0 > 0.5``, or the homotopy of the gauge rezoning ends before
  ``\tau = 1``.
- `:evenness`: the relative standard deviation of the cell counts on the box is larger after the
  remap than before.
- `:harm`: on the family E, a remap moves a marker by more than one lattice spacing in ``x`` or
  in ``v``, or changes the kinetic energy by more than ``1 \%``.
- `:growth`: on the family P, the rate with remaps deviates from ``\gamma_{\mathrm{ref}}`` by
  more than ``10 \%`` relative, where the run without remaps grows,
  ``\gamma_{\mathrm{ref}} > 0.05``.

The family W on the box ``V = 3`` with the seeds 0 to 4: the first rung ``T``, in the order of
the strength of the rungs, at which a seed fails, with the class of its first failing seed. The
spline-projection redistribution runs at 576 markers at seed 0 only, so it has no entry there.

| construction | ``N = 16`` | ``N = 144`` | ``N = 576`` | ``N = 900`` |
|:--|:--|:--|:--|:--|
| kick–drift projection, positive | `evenness` at 0 | `evenness` at 0 | `evenness` at 0 | `evenness` at 0 |
| kick–drift projection, represented | `evenness` at 0 | `throws` at 0 | `throws` at 0 | `throws` at 0 |
| non-separable stages, positive | `evenness` at 0 | `fit` at 0 | `outside` at 2.5 | `outside` at 2.5 |
| non-separable stages, represented | `evenness` at 0 | `throws` at 0 | `throws` at 0 | `throws` at 0 |
| spline-projection redistribution | `evenness` at 0 | `outside` at 0 | — | `throws` at 0 |
| gauge rezoning | `throws` at 0 | `fit` at 1.25 | `evenness` at 0 | `evenness` at 0 |
| canonical transport, positive | `evenness` at 0 | `pass` | `pass` | `pass` |
| canonical transport, represented | `evenness` at 0 | `evenness` at 1.25 | `evenness` at 0 | `evenness` at 0 |
| sliced redistribution | `evenness` at 0 | `evenness` at 0 | `evenness` at 0 | `evenness` at 0 |
| `:grid_lumped` | `evenness` at 0 | `pass` | `pass` | `pass` |
| `:grid_exact`, positive | `evenness` at 0 | `pass` | `pass` | `pass` |
| `:grid_exact`, represented | `evenness` at 0 | `pass` | `pass` | `pass` |

The gauge rezoning throws on W at 16 markers, where a node of its grid can hold no marker: the
scale of the constraint at such an empty node is zero, and the gauge rezoning refuses the
constraint with an `ArgumentError` before its Newton iteration. The tables record the type of
the exception; the class of a row that throws is `throws` in the
[failure map](@ref standard-failure-map).

The family C, the hole ladder: the class at seed 505 and the number of the seeds 505 to 509 that
fail, for each ``k``.

| construction | ``k = 1`` | ``k = 2`` | ``k = 4`` | ``k = 8`` |
|:--|:--|:--|:--|:--|
| kick–drift projection, positive | `outside` (5/5) | `outside` (5/5) | `outside` (5/5) | `outside` (5/5) |
| kick–drift projection, represented | `outside` (5/5) | `throws` (5/5) | `throws` (5/5) | `throws` (5/5) |
| non-separable stages, positive | `outside` (5/5) | `outside` (5/5) | `outside` (5/5) | `outside` (5/5) |
| non-separable stages, represented | `outside` (5/5) | `throws` (5/5) | `throws` (5/5) | `throws` (5/5) |
| spline-projection redistribution | `throws` (5/5) | `throws` (5/5) | `throws` (5/5) | `throws` (5/5) |
| gauge rezoning | `outside` (5/5) | `outside` (5/5) | `outside` (5/5) | `outside` (5/5) |
| canonical transport, positive | `pass` (0/5) | `pass` (0/5) | `pass` (0/5) | `pass` (0/5) |
| canonical transport, represented | `pass` (0/5) | `pass` (0/5) | `pass` (0/5) | `pass` (2/5) |
| sliced redistribution | `outside` (5/5) | `outside` (5/5) | `outside` (5/5) | `outside` (5/5) |
| `:grid_lumped` | `pass` (0/5) | `pass` (0/5) | `pass` (0/5) | `pass` (0/5) |
| `:grid_exact`, positive | `pass` (0/5) | `pass` (0/5) | `pass` (0/5) | `pass` (0/5) |
| `:grid_exact`, represented | `pass` (0/5) | `pass` (0/5) | `pass` (0/5) | `pass` (0/5) |

Each family at its default point, the class at one seed: W `wave_case(; N = 900, T = 25)` at
seed 0 on ``V = 3``; C `hole_case(; k = 2)` at seed 505; E `lattice_case()`, the plain lattice
of 144 markers; S1 with 144 markers at seed 0 on ``V = 4``; S2 with 144 markers; S3 with 144
markers at seed 0; S4 with 144 markers on ``V = 3.5``; P1 `two_stream_case()`, the lattice of
900 markers with ``R = 40``; and P2 `bump_on_tail_case()`, ``10^4`` markers at seed 1234 with
``R = 50``. "—" marks a construction that does not run there: the represented density exists
only on W and C, the transport and `:grid_exact` are not constructions of P, and the
spline-projection redistribution runs on P at 900 markers only.

| construction | W | C | E | S1 | S2 | S3 | S4 | P1 | P2 |
|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|
| kick–drift projection, positive | `outside` | `outside` | `evenness` | `throws` | `evenness` | `throws` | `evenness` | `outside` | `throws` |
| kick–drift projection, represented | `throws` | `throws` | — | — | — | — | — | — | — |
| non-separable stages, positive | `outside` | `outside` | `fit` | `throws` | `outside` | `throws` | `evenness` | `outside` | `throws` |
| non-separable stages, represented | `throws` | `throws` | — | — | — | — | — | — | — |
| spline-projection redistribution | `throws` | `throws` | `outside` | `outside` | `outside` | `outside` | `outside` | `throws` | — |
| gauge rezoning | `pass` | `outside` | `pass` | `fit` | `pass` | `throws` | `outside` | `outside` | `outside` |
| canonical transport, positive | `pass` | `pass` | `evenness` | `pass` | `evenness` | `pass` | `evenness` | — | — |
| canonical transport, represented | `evenness` | `pass` | — | — | — | — | — | — | — |
| sliced redistribution | `pass` | `outside` | `outside` | `pass` | `outside` | `pass` | `outside` | `outside` | `outside` |
| `:grid_lumped` | `pass` | `pass` | `harm` | `pass` | `pass` | `pass` | `pass` | `growth` | `growth` |
| `:grid_exact`, positive | `pass` | `pass` | `pass` | `pass` | `pass` | `pass` | `pass` | — | — |
| `:grid_exact`, represented | `pass` | `pass` | — | — | — | — | — | — | — |

### The rung ``T_b`` of the basic example

`tb.csv` gives, for W at 144 markers with the positive density, on each box and for the seed
sets of seed 0 and of the seeds 0 to 4, the largest rung ``T_b`` at which every construction but
the spline-projection redistribution passes at every seed of the set; the two references of
[`REFERENCE_METHODS`](@ref) do not enter it. A rung can pass between failing rungs, and
``T_b`` is the largest passing rung. The first row of the table gives ``T_b``, "—" where no
rung qualifies; each other row gives the constructions that fail at its rung, with the class of
the first failing seed, "—" where none fails.

| ``T`` | ``V = 2.5``, seed 0 | ``V = 2.5``, seeds 0–4 | ``V = 3``, seed 0 | ``V = 3``, seeds 0–4 | ``V = 3.5``, seed 0 | ``V = 3.5``, seeds 0–4 | ``V = 4``, seed 0 | ``V = 4``, seeds 0–4 |
|:--|:--|:--|:--|:--|:--|:--|:--|:--|
| ``T_b`` | 2.5 | — | 25 | — | 25 | — | 25 | — |
| 0 | kick–drift projection `evenness`, sliced redistribution `evenness` | kick–drift projection `evenness`, non-separable stages `evenness`, gauge rezoning `evenness`, sliced redistribution `evenness` | kick–drift projection `evenness`, sliced redistribution `evenness` | kick–drift projection `evenness`, non-separable stages `fit`, sliced redistribution `evenness` | — | non-separable stages `fit` | kick–drift projection `evenness` | kick–drift projection `evenness`, non-separable stages `fit`, gauge rezoning `evenness` |
| 1.25 | gauge rezoning `outside`, sliced redistribution `evenness` | non-separable stages `evenness`, gauge rezoning `outside`, sliced redistribution `evenness` | gauge rezoning `fit`, sliced redistribution `evenness` | gauge rezoning `fit`, sliced redistribution `evenness` | gauge rezoning `fit` | gauge rezoning `fit`, sliced redistribution `evenness` | gauge rezoning `fit` | gauge rezoning `fit` |
| 2.5 | — | gauge rezoning `outside`, sliced redistribution `evenness` | — | kick–drift projection `evenness`, sliced redistribution `evenness` | — | non-separable stages `fit`, sliced redistribution `evenness` | — | kick–drift projection `evenness`, non-separable stages `evenness`, gauge rezoning `evenness`, sliced redistribution `evenness` |
| 5 | non-separable stages `outside` | non-separable stages `outside`, gauge rezoning `evenness`, sliced redistribution `outside` | — | non-separable stages `evenness` | non-separable stages `evenness` | non-separable stages `evenness` | — | non-separable stages `fit`, gauge rezoning `evenness` |
| 10 | non-separable stages `outside` | non-separable stages `outside`, gauge rezoning `outside`, sliced redistribution `outside` | non-separable stages `evenness` | non-separable stages `evenness`, sliced redistribution `evenness` | — | non-separable stages `fit`, gauge rezoning `evenness`, sliced redistribution `evenness` | non-separable stages `evenness` | non-separable stages `evenness` |
| 15 | non-separable stages `outside`, gauge rezoning `outside`, sliced redistribution `outside` | kick–drift projection `evenness`, non-separable stages `outside`, gauge rezoning `outside`, sliced redistribution `outside` | — | non-separable stages `evenness`, sliced redistribution `evenness` | — | non-separable stages `fit`, sliced redistribution `evenness` | non-separable stages `evenness`, gauge rezoning `evenness` | non-separable stages `evenness`, gauge rezoning `evenness`, sliced redistribution `evenness` |
| 25 | non-separable stages `outside`, sliced redistribution `outside` | kick–drift projection `outside`, non-separable stages `outside`, gauge rezoning `outside`, sliced redistribution `outside` | — | kick–drift projection `outside`, non-separable stages `outside`, gauge rezoning `fit` | — | non-separable stages `outside`, gauge rezoning `fit` | — | kick–drift projection `outside`, non-separable stages `fit`, gauge rezoning `fit` |

On ``V = 2.5`` with the seeds 0 to 4 there is no ``T_b``: the gauge rezoning and the sliced
redistribution fail at every rung. On ``V = 3`` with the seeds 0 to 4 there is no ``T_b``: the
non-separable stages fail at every rung but 1.25 and 2.5; at 1.25 the gauge rezoning and the
sliced redistribution fail, and at 2.5 the kick–drift projection and the sliced redistribution
fail. On ``V = 3.5`` with the seeds 0 to 4 there is no ``T_b``: the non-separable stages fail at
every rung but 1.25, where the gauge rezoning and the sliced redistribution fail. On ``V = 4``
with the seeds 0 to 4 there is no ``T_b``: the non-separable stages fail at every rung but 1.25,
where the gauge rezoning fails.

### Family P

P1 on the lattice of 900 markers with a remap every 40 steps; the run without remaps grows at
``\gamma_{\mathrm{ref}} = 0.2593`` on the window ``(12, 25)``.

| construction | class | ``\gamma`` with remaps | markers outside the box after the first remap |
|:--|:--|--:|--:|
| kick–drift projection | `outside` | 0.00250 | 0 |
| non-separable stages | `outside` | 0.0959 | 0 |
| spline-projection redistribution | `throws` at step 40 | | |
| gauge rezoning | `outside` | 0.0981 | 10 |
| sliced redistribution | `outside` | 0.0287 | 240 |
| `:grid_lumped` | `growth` | -0.106 | 0 |

The sliced redistribution of P takes as its target box the largest ``|v|`` of the case's markers
at ``t = 0``, and keeps that box at every remap of the run; its rows here and on P2 hold under
that condition. No construction keeps the growth of P1: with a remap every 40 steps, the rate on
the window is 0.0981 or less against 0.2593 without remaps. The spline-projection
redistribution throws at the first remap; the gauge rezoning and the sliced redistribution leave
markers outside the box ``V = 6`` after it, and the projection and the non-separable stages
after a later remap. The reference `:grid_lumped` keeps every marker in the box and loses the
growth. On the sample of 900 markers of equal weight the run without remaps does not grow
(``\gamma_{\mathrm{ref}} = -0.0161`` at seed 1), so the failure map judges no rate there: the
gauge rezoning passes at the seeds 1 to 5 with the rates -0.036–0.005, the sliced
redistribution leaves markers outside the box with the rates -0.076–0.000, and the projection,
the non-separable stages and the spline-projection redistribution throw at the first remap.

P2 with ``10^4`` markers at seed 1234 and a remap every 50 steps; the run without remaps grows at
``\gamma_{\mathrm{ref}} = 0.158`` on the window ``(5, 17.5)``.

| construction | class | ``\gamma`` with remaps | markers outside the box after the first remap |
|:--|:--|--:|--:|
| kick–drift projection | `throws` at step 50 | | |
| non-separable stages | `throws` at step 50 | | |
| gauge rezoning | `outside` | 0.0459 | 5 |
| sliced redistribution | `outside` | 0.087 | 0 |
| `:grid_lumped` | `growth` | 0.042505 | 0 |

The benchmark does not measure why the remaps lose the growth of P1. The hypothesis, for every
construction and for the reference `:grid_lumped`, is that a remap changes the represented
density, and the grid charge, by more than the perturbation ``\alpha = 10^{-3}`` of P1. The
benchmark does not test this hypothesis; a later investigation tests it with five measurements:

- the [charge-conserving reweighting](@ref projection-charge);
- a remap that keeps the grid charge and current as constraints;
- a finer projection;
- a larger ``R``;
- the perturbation ``10^{-2}`` beside ``10^{-3}``, to measure the threshold.

The [open questions](@ref open-questions) of the comparison collect what the constructions leave
open.

### The cost of one remap

The seconds of one remap on W at ``T = 5``, seed 0 and ``V = 3`` with the positive density,
from the cost subset of the same run: each remap runs once before the timed one, in one process
with one BLAS thread, on an Apple M4 Max. Each time is the measurement of one run, given with two
significant digits. A remap that throws has no time of a remap.

| construction | ``N = 16`` | ``N = 144`` | ``N = 576`` | ``N = 900`` |
|:--|--:|--:|--:|--:|
| kick–drift projection | 10 | 14 | 26 | 29 |
| non-separable stages | 0.061 | 0.26 | 0.90 | 1.1 |
| spline-projection redistribution | 0.034 | 14 | ``2.9 \cdot 10^{2}`` | `throws` |
| gauge rezoning | `throws` | 0.017 | 0.059 | 0.032 |
| canonical transport | ``1.2 \cdot 10^{-5}`` | ``2.8 \cdot 10^{-5}`` | ``5.4 \cdot 10^{-5}`` | ``8.1 \cdot 10^{-5}`` |
| sliced redistribution | ``3.5 \cdot 10^{-5}`` | 0.0022 | 0.059 | 0.096 |

The gauge rezoning throws at 16 markers: a node of its grid holds no marker, and the gauge
rezoning refuses the constraint of zero scale at that empty node with an `ArgumentError`, as on
the [failure map](@ref standard-failure-map).
