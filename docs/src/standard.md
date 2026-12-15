# [Standard experiments](@id standard-experiments)

```@meta
CurrentModule = ParticleRemapping
```

Every construction of the manual remaps the same benchmark marker sets and reports the same
measures. The page *Numerical experiments* of each chapter shows the results of its construction;
the [comparison](@ref comparison-standard) sets them side by side. Two canonical phase-space marker
sets — originating in the sliced chapter as suites 5a and 5b — anchor the single-remap comparison:
a checkerboard with two empty quadrants, and the filamented markers of a long run in a two-wave
electric field. Both are members of the [standard test set](@ref standard-test-set): the
checkerboard is `hole_case(; k = 2)` ([`hole_case`](@ref)) and the long run is
`wave_case(; N = 900, T = 25)` ([`wave_case`](@ref)), each at its default seed and on its default
box. The [results of the benchmark](@ref standard-results) evaluate every construction across the
whole test set, from the run of 2026-12-04, Julia 1.13.4, ParticleRemapping 0.1.0 and
VlasovMethods 0.5.1, complemented by the long-time self-consistent Vlasov–Poisson baseline
([long-time PIC baseline](@ref standard-long-time-pic)). Together they illustrate the structural
principles derived in [Symplectic redistribution](@ref obstructions): a single canonical map
applied to all markers preserves the phase-space area of every hole, a gauge-only construction that
fixes positions cannot fill a spatial hole, and only a construction that couples markers beyond a
mean field — or exploits non-uniform weights — can close holes in ``(x, p)``.

## [The checkerboard](@id standard-checkerboard)

[`checkerboard_markers`](@ref): ``N = 400`` markers of equal weight ``1/400`` (``m = 1``),
uniformly distributed in the quadrants ``Q_1 = [0, 1)^2`` and ``Q_3 = [-1, 0)^2`` of ``[-1, 1]^2``;
``Q_2`` and ``Q_4`` hold no marker, yet both one-dimensional marginals in ``x`` and ``v`` are
uniform. The box is periodic in ``x``. Because the markers carry equal weights, weight-dependent
single-marker Hamiltonians reduce to weight-independent maps (``\nabla W = 0``), and any
unconditional marginal-only rearrangement sees uniform projections and leaves the empty quadrants
untouched. The checkerboard therefore isolates true phase-space hole filling.

Two target densities go with the markers, selected by the keyword `variant` of
[`checkerboard_density`](@ref):

- `:represented`, the piecewise-constant density that the markers actually represent: ``1/2`` in
  ``Q_1`` and ``Q_3``, zero in ``Q_2`` and ``Q_4``. A remap that preserves the represented density
  cannot place positive mass inside the empty quadrants; it can only move markers of vanishing
  weight there.
- `:positive`, the uniform density ``1/4`` on ``[-1, 1]^2``. The markers are interpreted as an
  incomplete sample of this smooth background: their weights ``1/N`` match a uniform sample of
  ``1/4`` with marker density ``N/4``, and a remap consistent with `:positive` fills the empty
  quadrants with total weight ``1/2``.

The density variant matters only for the constructions that read a density: Hamiltonian particle
projection (target weights) and canonical transport (target cumulative current). The remaining
constructions operate purely from the incoming marker ensemble, so both variants yield identical
results.

`hole_case(; k = 2)` holds these markers at its default seed 505, on the box ``L = 2``,
``V = 1``. [`run_case`](@ref) remaps them and evaluates the test-set diagnostics before and after
the remap: [`case_evenness`](@ref) counts markers in the ``8 \times 8`` cells of the box. Before
the remap, 32 of the 64 cells are empty, and the relative standard deviation of the cell counts is
1.06.

## [The long run in an electric field](@id standard-long-time)

[`standard_wave_markers`](@ref) starts with ``30 \times 30`` markers at the cell centres of
``[-\pi, \pi) \times [-1.4, 1.4]`` with weights ``\propto f_0(x, v)``,
``f_0 = (1 + 0.35 \cos x)(0.40 + v^2) e^{-v^2/1.4}`` (``\sum w = 1``, ``m = 1.2``), and pushes them
for 500 drift–kick–drift steps of ``\Delta t = 0.05`` through the prescribed two-wave electric
field

```math
E(t, x) = -0.85 \sin x - 0.75 \sin(2x - 1.3 t)
```

to ``T = 25`` ([`electric_wave_markers`](@ref), [`electric_wave_simulation`](@ref)). Physically,
this field superposes two electrostatic waves with distinct phase velocities: a standing primary
wave at ``v_{\mathrm{ph},1} = 0`` and a travelling second harmonic at ``v_{\mathrm{ph},2} = 0.65``.
Each wave individually traps particles inside a pendulum-like cat's-eye separatrix; because the two
trapping widths overlap (Chirikov resonance overlap), particle trajectories across the overlap
region become chaotic, repeatedly stretching and folding the initial phase-space rectangle into
narrow, high-density filaments separated by depleted voids.

`wave_case(; N = 900, T = 25)` packages this evolved state at its default seed 0, on the box
``L = 2\pi``, ``V = 3``. Before the remap, [`case_evenness`](@ref) finds 31 of the ``10 \times 10``
cells of the box empty, with relative standard deviation 0.850 of the cell counts. On the inner
window ``\lvert v \rvert \le 2.25`` of suite 5b — the ``10 \times 10`` cells of
``[-\pi, \pi) \times [-2.25, 2.25]`` — 14 cells are empty, with relative standard deviation 0.598.
Every experiments page reports both measures: on the full case box (which contains every input
marker) and on the inner window (which excludes markers with ``\lvert v \rvert > 2.25``).

Two exact densities accompany the markers via the keyword `variant` of
[`electric_wave_density`](@ref), both evaluated by integrating the discrete drift–kick–drift
characteristics backward to ``t = 0``:

- `:represented`: ``f_0`` at the foot of the characteristic, truncated to ``\lvert v \rvert \le 1.4``
  at ``t = 0`` where the initial lattice carries markers. This is the exact density represented by
  the discrete ensemble.
- `:positive`: ``f_0`` at the foot of the characteristic without the cut. It is strictly positive
  everywhere on the box, though the initial lattice does not sample its outer tails.

[`run_case`](@ref) remaps the markers once at ``T = 25``. [`standard_remap_history`](@ref) runs the
two-wave push with a remap after every 100 steps (``t = 5, 10, 15, 20``) and records the empty-cell
count and relative standard deviation every 10 steps alongside the unremapped run.

```@example standard
using ParticleRemapping, CairoMakie
set_theme!(remap_theme())
plot_remap(hole_case(; k = 2).markers, wave_case(; N = 900, T = 25).markers;
    titles = ("(a) the checkerboard", "(b) the long run at T = 25"))
```

The animation tracks the unremapped two-wave push to ``T = 25``, displaying the phase-space
filamentation above and the empty-cell count together with ten times the cell-count relative
standard deviation below.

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

[`standard_method`](@ref) returns the standard benchmark configuration of each construction, keyed
by [`STANDARD_METHODS`](@ref), and [`case_method`](@ref) adapts it to a given [`StandardCase`](@ref):
the same parameters on the box of the case, with two domain-dependent adaptations. First,
Hamiltonian particle projection and non-separable stages target the marker density
``g \propto f_h^a`` with `target_exponent = 0.25`
([`projection_targets`](@ref ParticleRemapping.Projection.projection_targets)) rather than uniform
equidistribution on the box, shifting the velocity–momentum fold outward and moderating tail
weights. Second, sliced redistribution sets its target velocity half-width ``V_{\max}`` to the
largest ``\lvert v \rvert`` of the case's markers. Constructions written on ``[0, L)`` wrap the
case through a [`ShiftedRemap`](@ref), shifting positions into ``[0, L)`` before the remap and back
into ``[-L/2, L/2)`` afterward. The table summarises [`case_method`](@ref) on the checkerboard
`hole_case(; k = 2)` (``L = 2``, ``V = 1``) and the long run `wave_case(; N = 900, T = 25)`
(``L = 2\pi``, ``V = 3``).

| key | method | checkerboard | long run |
|:--|:--|:--|:--|
| `:projection` | [`KickDriftRemap`](@ref ParticleRemapping.Projection.KickDriftRemap), 20 fit iterations, `target_exponent = 0.25` | ``L = 2``, ``V = 1``, ``12 \times 13`` hats | ``L = 2\pi``, ``V = 3``, ``16 \times 17`` hats |
| `:nonseparable` | [`NonSeparableRemap`](@ref ParticleRemapping.Projection.NonSeparableRemap), ``6 \times 7 \times 3`` splines, 5 fit iterations, `target_exponent = 0.25` | as above | as above |
| `:spline` | [`SplineRedistribution`](@ref ParticleRemapping.Redistribution.SplineRedistribution) | ``L = 2``, ``V_{\max} = 1``, ``\sigma_x = 0.5``, ``\sigma_v = 0.5`` | ``L = 2\pi``, ``V_{\max} = 3``, ``\sigma_x = \pi/2``, ``\sigma_v = 1.2`` |
| `:gauge` | [`GaugeRezoning`](@ref ParticleRemapping.Remapping.GaugeRezoning), ``\mathcal{K} = \{0, 2\}`` | 8 nodes | 16 nodes |
| `:transport` | [`CurrentQuantileMatching`](@ref ParticleRemapping.Remapping.CurrentQuantileMatching), ``\psi = \mathrm{id}``, a [`DensityTarget`](@ref ParticleRemapping.Remapping.DensityTarget) | 8 cells, ``\lvert v \rvert \le 1`` | 16 cells, ``\lvert v \rvert \le 3`` |
| `:sliced` | [`SlicedQuantileRemap`](@ref ParticleRemapping.SlicedRedistribution.SlicedQuantileRemap), ``V_{\max}`` the largest ``\lvert v \rvert`` of the markers | ``L_x = 1``, ``B_v = 10``, ``B_x = 20``, ``h_x = h_v = 0.15`` | ``L_x = \pi``, ``B_v = 15``, ``B_x = 90`` |

Canonical transport takes the identity canonical map ``\psi = \mathrm{id}`` because no general
admissible canonical map is known for arbitrary evolved ensembles. Spline-projection redistribution
keeps its default relaxation step at the full checkerboard and long-run sizes, where pairwise
repulsion sends relaxed targets outside the velocity box (see [redistribution experiments](@ref rd-experiments)
and [Known issues](@ref verification-known-issues)); at smaller sizes such as ``N = 16`` and
``N = 144`` on `wave_case`, [`case_method`](@ref) scales the relaxation step as
``0.006 \cdot 16 / N``.

A construction that fails on a case is recorded rather than masked: [`run_case`](@ref) captures the
exception type and message, and the failure map assigns the class `:throws`. Failure on a specific
regime is an informative outcome of the benchmark.

## [The standard test set](@id standard-test-set)

The standard test set grades the single-remap and self-consistent PIC regimes into structured
ladders so that every construction faces mild through severe forms of each difficulty under the
same diagnostics. Each case is a [`StandardCase`](@ref): a marker ensemble on a single periodic box
``\Omega = [-L/2, L/2) \times [-V, V]`` paired with its exact density. When the markers represent a
density with holes, [`case_density`](@ref) distinguishes `:represented` from `:positive`; otherwise
both variants return the same density.

**The box.** Every input marker lies inside its box: [`StandardCase`](@ref) refuses any marker with
``\lvert v \rvert > V``. For families W, S1, and S4, the velocity half-width ``V`` is a keyword
parameter swept in the benchmark; families C, E, S2, and S3 keep the natural box of their density.
Any marker leaving ``[-V, V]`` after a remap is classified as a structural failure: downstream hat
projections clamp out-of-box markers onto the boundary nodes, distorting subsequent deposits,
remaps, and pushes.

**The families.** [`STANDARD_LADDERS`](@ref) enumerates the rungs, marker counts, and seeds:

- **W (wave ladder, [`wave_case`](@ref)):** markers of the two-wave push at times
  ``T \in \{0, 1.25, 2.5, 5, 10, 15, 25\}`` and sizes ``N \in \{16, 144, 576, 900\}``, on
  ``L = 2\pi`` and default ``V = 3``. Seed 0 pushes the uniform cell-centre lattice; seeds 1 to 4
  perturb each marker randomly within its initial cell and weight it by ``f_0`` there. The
  `:represented` and `:positive` densities come from [`electric_wave_density`](@ref) at the same
  time and diverge wherever characteristics originate at ``\lvert v \rvert > 1.4``. Rung ``T = 0``
  is the initial unpushed state (occupying ``[-1.4, 1.4]`` inside ``[-3, 3]``), not a uniform
  filling of the full velocity box.
- **C (hole ladder, [`hole_case`](@ref)):** 400 equal-weight markers (``w_a = 1/400``) placed on
  the occupied cells of a ``k \times k`` checkerboard on ``[-1, 1]^2`` for ``k \in \{1, 2, 4, 8\}``,
  seeds 505 to 509, box ``L = 2``, ``V = 1``. Case ``k = 2`` is the checkerboard above. The
  `:represented` density is constant on occupied cells and zero in the holes; the `:positive`
  density is uniform ``1/4``.
- **E (do no harm, [`lattice_case`](@ref)):** the plain and smoothly deformed lattices of
  [`lattice_example`](@ref) with ``N \in \{144, 576\}`` on ``L = 2\pi``, ``V = 4``, with exact
  density. Because the ensemble already fills the box smoothly without holes, a well-behaved remap
  should leave the markers nearly undisturbed.
- **S (stress cases, [`stress_case`](@ref), ``N \in \{144, 576\}``):** S1 (sparse tails), sampled
  from ``(1 + 0.1 \cos x)\,e^{-v^2/2}/\sqrt{2\pi}`` on ``V = 4`` by default; S2 (multi-decade
  weights), a lattice weighted by a Maxwellian plus a narrow beam at ``v = 4`` on ``V = 6``; S3
  (single dense cluster), a Gaussian cluster of widths ``0.1 L`` and ``0.6`` on ``V = 3``; and S4,
  the clustered markers of [`clustered_example`](@ref) on ``V = 3.5`` by default.

**The non-symplectic references.** [`GridResample`](@ref) places ``N = n^2`` markers at the cell
centres of an ``n \times n`` lattice covering the box and assigns weights from either the lumped
hat projection of the incoming markers (`:grid_lumped`) or the exact case density (`:grid_exact`;
[`REFERENCE_METHODS`](@ref)). It conserves total weight and nothing else, and is not symplectic; it
serves as a baseline showing what classical phase-space resampling achieves when symplectic
structure is discarded.

**The measures** evaluate every remap against the box and density: [`case_evenness`](@ref) (box,
support, and inner-window cell counts and relative standard deviation), [`case_outside`](@ref)
(out-of-box and non-finite marker counts), [`case_representation`](@ref) (smoothed marker density
against the smoothed exact density), [`case_charge_noise`](@ref) (grid charge against the exact
charge), [`case_weights`](@ref) (weight spread), [`case_conservation`](@ref) (invariant drift), and
[`case_displacement`](@ref) (marker displacement). [`case_reference`](@ref) precomputes the
reference density integrals once per case.

**The driver.** [`case_method`](@ref) constructs each method on the case's box (scaling the sliced
counts with ``\sqrt{N}`` among divisors of ``N``). [`run_case`](@ref) executes the remap and
records every measure before and after, conservation errors, displacements, and solver status.
Expected numerical refusals (`DomainError`, `ArgumentError`, `SingularException`,
`LAPACKException`) and non-finite outputs are recorded as failures rather than halting the sweep;
unexpected exceptions propagate.

## [Family P](@id standard-family-p)

Family P embeds remapping inside self-consistent ``1\text{D}1\text{V}`` Vlasov–Poisson PIC
simulations [BirdsallLangdon:2004](@cite), [HockneyEastwood:1988](@cite) using VlasovMethods'
particle model: markers advance by leapfrog in the self-consistent electric field of a periodic
cubic B-spline Poisson solver with 16 cells, and are remapped every ``R`` steps. Its cases and
drivers require `using VlasovMethods`.

- **P1 (two-stream instability, [`two_stream_case`](@ref)):** two counter-streaming beams with
  initial density ``f_0(x, v) = (1 + \alpha \cos kx)\, v^2 e^{-v^2/2} / \sqrt{2\pi}``,
  ``\alpha = 10^{-3}``, ``k = 0.5``, on ``L = 4\pi``, truncated to ``\lvert v \rvert \le 5`` in box
  ``V = 6``. The double-humped velocity distribution (vanishing at ``v = 0`` with peaks at
  ``v = \pm\sqrt{2}``) is linearly unstable: electrostatic modes grow exponentially until resonant
  particles are trapped in the wave potential and the field energy saturates into phase-space
  vortices. Two loaders are tested: `:lattice` (``n \times n`` weighted cell centres with 900 and
  3600 markers) and `:sample` (900 equal-weight markers, seeds 1 to 5, whose ``O(1/\sqrt{N})``
  Monte Carlo noise exceeds ``\alpha``). The short-time benchmark runs 400 steps of
  ``\Delta t = 0.1`` with a remap every ``R = 40`` steps.
- **P2 (bump-on-tail instability, [`bump_on_tail_case`](@ref)):** VlasovMethods' draw of
  `BumpOnTail(κ = 0.3)` (a Maxwellian bulk plus a dilute beam centred at ``v_0 = 4.5``) on
  ``L = 2\pi/0.3`` and box ``V = 8``, with 2500 and ``10^4`` markers and seeds 1234, 1, and 2. The
  positive velocity slope ``\partial_v f_0 > 0`` on the slow flank of the beam drives resonant
  inverse Landau damping: electrostatic waves extract kinetic energy from resonant beam particles
  until quasilinear flattening forms a velocity plateau and the instability saturates. The
  short-time benchmark runs 250 steps of ``\Delta t = 0.1`` with a remap every ``R = 50`` steps.
- **P3 (nonlinear Landau damping, [`landau_damping_case`](@ref)):** a large-amplitude
  (``\alpha = 0.5``, ``k = 0.5``) density perturbation on a Maxwellian velocity distribution,
  ``f_0(x, v) = (1 + \alpha \cos kx)\, e^{-v^2/2}/\sqrt{2\pi}``, on ``L = 4\pi``, truncated to
  ``\lvert v \rvert \le 5`` in box ``V = 6`` (``N = 900``, ``\Delta t = 0.1``). Unlike the unstable
  beam cases, the electric field energy initially decays by resonant Landau damping before nonlinear
  particle trapping drives bounce oscillations and long-time energy exchange between field and
  particles.

For short-time growth-rate checks ([`run_pic`](@ref)), [`pic_method`](@ref) builds the
constructions of [`PIC_METHODS`](@ref): canonical transport and `:grid_exact` are excluded because
the exact evolved density is unknown mid-run, while `:projection` and `:nonseparable` project the
markers' own density (`density = nothing`). The primary diagnostic is the linear growth rate
``\gamma`` — half the least-squares slope of ``\log W`` of the field energy ``W`` over the windows
of [`FAILURE_LIMITS`](@ref), P1 on ``(12, 25)`` and P2 on ``(5, 17.5)`` — compared against the
unremapped rate ``\gamma_{\mathrm{ref}}``, alongside out-of-box counts and per-remap conservation.

For long-time self-consistent runs over hundreds of plasma periods ([`run_long_pic`](@ref)),
[`long_pic_method`](@ref) extends [`PIC_METHODS`](@ref) to [`LONG_PIC_METHODS`](@ref) by adding
[`MomentMergeSplit`](@ref) (`:moment_merge_split`): a non-symplectic, cell-local Bhatia–Davis
moment-preserving merging and heaviest-marker splitting baseline aligned to the 16-cell spatial
grid, which conserves total weight, total momentum, kinetic energy, and linear-hat grid charge to
round-off while keeping all remapped velocities inside ``[-V, V]``.

## [Results of the benchmark](@id standard-results)

`scripts/standard/benchmark.jl` runs every construction and both references of
[`REFERENCE_METHODS`](@ref) across families W, C, E, S, and P with all seeds, sizes, and velocity
boxes, classifying each row via the failure map. The single-remap and short-time family P tables
below come from the run of 2026-12-04, Julia 1.13.4, ParticleRemapping 0.1.0 and VlasovMethods
0.5.1, one single-threaded process per family and per size of W. All raw tables live in
`docs/src/assets/standard/`: per-family summaries (default seed together with min/max across
seeds), failure maps, `tb.csv`, short-time P runs, and cost measurements. The long-time PIC
baseline tables live in `docs/src/assets/standard/P_long/` (`summary.csv` and `histories.csv`).

### [The failure map](@id standard-failure-map)

[`failure_class`](@ref) assigns each benchmark row the **first** condition it violates in the
strict priority order below, or `:pass` if every check succeeds; numerical thresholds come from
[`FAILURE_LIMITS`](@ref) and every inequality is strict.

- `:throws`: the remap throws a `DomainError`, `ArgumentError`, `SingularException`, or
  `LAPACKException`.
- `:nonfinite`: the remap returns a non-finite position, velocity, or weight, or a run of P yields
  a non-finite field energy.
- `:outside`: at least one marker lies outside the case's velocity box ``[-V, V]`` after the remap.
- `:weight` and `:momentum`: a construction that preserves total weight or total momentum changes
  it by more than ``10^{-10}`` relative.
- `:fit`: the nonlinear least-squares fit of `:projection` or `:nonseparable` ends with a status
  other than `SUCCESS` and ``F/F_0 > 0.5``, or the gauge-rezoning homotopy stops before
  ``\tau = 1``.
- `:evenness`: the relative standard deviation of the box cell counts is strictly larger after the
  remap than before.
- `:harm`: on the do-no-harm family E, the remap displaces a marker by more than
  one lattice spacing in ``x`` or ``v``, or changes kinetic energy by more than ``1 \%``.
- `:growth`: on family P, the linear growth rate with remaps differs from ``\gamma_{\mathrm{ref}}``
  by more than ``10 \%`` relative whenever the unremapped run grows
  (``\gamma_{\mathrm{ref}} > 0.05``).

**Reading guide for the failure maps.** Read the priority chain from hard numerical failure down to
soft quality failure: `:throws` and `:nonfinite` mean the remap could not complete; `:outside`
means it completed but ejected markers past the velocity box boundary (which breaks subsequent
grid deposits); `:weight`, `:momentum`, and `:fit` signal violated invariants or unconverged
solvers; `:evenness` means the remap left the box *less* uniform than the input; `:harm` means it
distorted an already smooth lattice; and `:growth` means repeated remaps altered a self-consistent
instability rate. Because only the *first* failing class is printed, an `outside` entry can also
hide a later `evenness` or `growth` failure, whereas `pass` certifies that every check in the chain
held simultaneously.

**Family W on box ``V = 3`` across seeds 0 to 4:** the earliest rung ``T`` at which any seed fails,
together with the class of its first failing seed. Spline-projection redistribution runs at 576
markers on seed 0 only and is omitted (`—`) from the five-seed table.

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

Gauge rezoning throws on W at 16 markers because a node of its periodic spatial grid can hold no
marker: the constraint scale at such an empty node vanishes, and gauge rezoning refuses the
zero-scale constraint with an `ArgumentError` before starting Newton iterations. The tables record
the exception type; the corresponding class is `throws` in the
[failure map](@ref standard-failure-map).

**Family C (hole ladder):** the class at default seed 505 and the fraction of seeds 505 to 509 that
fail, across checkerboard orders ``k \in \{1, 2, 4, 8\}``.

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

**Default point of every family (single seed):** W `wave_case(; N = 900, T = 25)` at seed 0 on
``V = 3``; C `hole_case(; k = 2)` at seed 505; E `lattice_case()`, the plain 144-marker lattice; S1
with 144 markers at seed 0 on ``V = 4``; S2 with 144 markers; S3 with 144 markers at seed 0; S4
with 144 markers on ``V = 3.5``; P1 `two_stream_case()`, 900-marker lattice with ``R = 40``; and P2
`bump_on_tail_case()`, ``10^4`` markers at seed 1234 with ``R = 50``. "—" marks combinations that
do not apply: `:represented` exists only on W and C, transport and `:grid_exact` do not run on P,
and spline-projection redistribution runs on P at 900 markers only.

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

`tb.csv` reports, for W at 144 markers with the positive density on each box and seed set (seed 0
alone, and seeds 0 to 4), the largest rung ``T_b`` at which every construction except
spline-projection redistribution passes on every seed of the set (the non-symplectic references of
[`REFERENCE_METHODS`](@ref) are excluded). Because a passing rung can lie between failing rungs,
``T_b`` is the largest qualifying rung. The first row reports ``T_b`` ("—" when none qualifies);
each remaining row lists the failing constructions and the class of their first failing seed ("—"
when all pass).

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

Across seeds 0 to 4, no rung qualifies (no ``T_b``) on any of the four velocity boxes: on
``V = 2.5`` gauge rezoning and sliced redistribution fail at every rung; on ``V = 3`` non-separable
stages fail at every rung except 1.25 and 2.5 (where gauge rezoning, kick–drift projection, and
sliced redistribution fail); on ``V = 3.5`` non-separable stages fail at every rung except 1.25
(where gauge rezoning and sliced redistribution fail); and on ``V = 4`` non-separable stages fail at
every rung except 1.25 (where gauge rezoning fails). On seed 0 alone, ``V = 3`` yields ``T_b = 25``
and passes cleanly at ``T = 5``, which motivates the choice of `wave_case(; N = 144, T = 5)` on
[One example, every method](@ref basic-example).

### Family P

P1 (two-stream instability) on the 900-marker lattice with a remap every 40 steps; without remaps
the instability grows at ``\gamma_{\mathrm{ref}} = 0.2593`` on the window ``(12, 25)``.

| construction | class | ``\gamma`` with remaps | markers outside the box after the first remap |
|:--|:--|--:|--:|
| kick–drift projection | `outside` | 0.00250 | 0 |
| non-separable stages | `outside` | 0.0959 | 0 |
| spline-projection redistribution | `throws` at step 40 | | |
| gauge rezoning | `outside` | 0.0981 | 10 |
| sliced redistribution | `outside` | 0.0287 | 240 |
| `:grid_lumped` | `growth` | -0.106 | 0 |

For family P, sliced redistribution fixes its target velocity box to the largest
``\lvert v \rvert`` of the initial ``t = 0`` markers and keeps that box at every subsequent remap.
With frequent remapping every 40 steps, none of the tested constructions preserves the linear
growth rate of P1: the fitted rate drops to 0.0981 or below against 0.2593 without remaps.
Spline-projection redistribution throws at the first remap; gauge rezoning and sliced
redistribution send markers outside ``V = 6`` at the first remap, while kick–drift projection and
non-separable stages do so at later remaps. The non-symplectic reference `:grid_lumped` stays
inside the box but damps the growing mode (``\gamma = -0.106``). On the 900-marker equal-weight
sample, initial Monte Carlo noise suppresses linear growth even without remaps
(``\gamma_{\mathrm{ref}} = -0.0161`` at seed 1), so the `:growth` check is inactive: gauge rezoning
passes across seeds 1 to 5 with rates -0.036–0.005, sliced redistribution leaves markers outside
the box with rates -0.076–0.000, and kick–drift projection, non-separable stages, and
spline-projection redistribution throw at the first remap.

P2 with ``10^4`` markers at seed 1234 and a remap every 50 steps; without remaps the bump-on-tail
instability grows at ``\gamma_{\mathrm{ref}} = 0.158`` on the window ``(5, 17.5)``.

| construction | class | ``\gamma`` with remaps | markers outside the box after the first remap |
|:--|:--|--:|--:|
| kick–drift projection | `throws` at step 50 | | |
| non-separable stages | `throws` at step 50 | | |
| gauge rezoning | `outside` | 0.0459 | 5 |
| sliced redistribution | `outside` | 0.087 | 0 |
| `:grid_lumped` | `growth` | 0.042505 | 0 |

Why do frequent remaps damp the early linear phase of P1 and P2? In P1 the seed perturbation has
amplitude ``\alpha = 10^{-3}``, so any remap whose grid-charge or density-representation error
exceeds ``O(10^{-3})`` injects mode noise larger than the unstable eigenmode itself; in P2, the
narrow resonant beam at ``v_0 = 4.5`` carries only ``10 \%`` of the mass yet controls inverse
Landau damping, so coarse velocity-space smoothing or tail weight amplification distorts the
positive-slope flank. Assessing whether remapping preserves nonlinear plasma physics over hundreds
of plasma periods — where perturbations are ``O(1)`` and trapping dominates — requires the
long-time self-consistent baseline below (see also [Open questions](@ref open-questions)).

### [Long-time self-consistent PIC baseline](@id standard-long-time-pic)

To compare symplectic remapping against non-symplectic baselines in the nonlinear, multi-hundred
plasma-period regime, `scripts/standard/long_time_pic.jl` runs [`run_long_pic`](@ref) over three
self-consistent Vlasov–Poisson cases:

- `landau` (`P3`, [`landau_damping_case`](@ref)): ``N = 900``, ``\alpha = 0.5``, ``k = 0.5``,
  2500 steps (``T = 250``), remapped every ``R = 250`` steps (10 remaps);
- `two_stream` (`P1`, [`two_stream_case`](@ref), `:lattice`): ``N = 900``, 3000 steps
  (``T = 300``), remapped every ``R = 250`` steps (12 remaps);
- `bump_on_tail` (`P2`, [`bump_on_tail_case`](@ref), seed 1234): ``N = 2500``, 2000 steps
  (``T = 200``), remapped every ``R = 200`` steps (10 remaps).

The committed results in `docs/src/assets/standard/P_long/summary.csv` and
`docs/src/assets/standard/P_long/histories.csv` come from the long-time PIC baseline (2026-12-05,
Julia 1.13.4, ParticleRemapping 0.1.0, VlasovMethods 0.5.1). All 17 runs complete without failure
(6 methods on `landau`, 6 on `two_stream`, and 5 on `bump_on_tail`, where `:nonseparable` is
omitted at ``N = 2500`` due to fit cost). The table compares peak relative total-energy drift
``\max_t \lvert E(t) - E(0) \rvert / \lvert E(0) \rvert``, peak total-momentum drift
``\max_t \lvert P(t) - P(0) \rvert``, late-time mean field energy ``\overline{W}_{\mathrm{late}}``
(over ``t \ge T/2``), peak particle speed ``\max \lvert v \rvert``, and total remap wall-clock
time.

| case | method | max energy drift | max momentum drift | late ``W`` mean | max ``\lvert v \rvert`` | remap time [s] |
|:--|:--|--:|--:|--:|--:|--:|
| `landau` | `none` | ``8.27 \cdot 10^{-4}`` | 0.192 | 0.102 | 5.55 | 0 |
| `landau` | `gauge` | ``7.64 \cdot 10^{-4}`` | 0.246 | 0.0990 | 78.1 | 0.231 |
| `landau` | `sliced` | 3.25 | 0.0459 | 0.0680 | 10.3 | 1.07 |
| `landau` | `nonseparable` | 17.9 | 0.0479 | 0.247 | 113 | 9.64 |
| `landau` | `grid_lumped` | 1.21 | 0.0721 | 0.0697 | 5.95 | ``2.82 \cdot 10^{-4}`` |
| `landau` | `moment_merge_split` | ``1.86 \cdot 10^{-3}`` | 0.251 | 0.167 | 5.55 | 0.0228 |
| `two_stream` | `none` | ``9.90 \cdot 10^{-5}`` | 0.155 | 0.128 | 5.15 | 0 |
| `two_stream` | `gauge` | ``1.45 \cdot 10^{-4}`` | 0.0615 | 0.178 | 21.8 | 0.425 |
| `two_stream` | `sliced` | 1.76 | 0.0424 | 0.0688 | 14.4 | 1.27 |
| `two_stream` | `nonseparable` | 3.06 | 0.0261 | 0.277 | 28.9 | 12.2 |
| `two_stream` | `grid_lumped` | 0.702 | 0.0231 | 0.0707 | 5.98 | ``3.06 \cdot 10^{-4}`` |
| `two_stream` | `moment_merge_split` | ``1.50 \cdot 10^{-3}`` | 0.179 | 0.240 | 5.29 | 0.0275 |
| `bump_on_tail` | `none` | ``5.09 \cdot 10^{-5}`` | 0.0644 | 0.583 | 6.83 | 0 |
| `bump_on_tail` | `gauge` | ``3.08 \cdot 10^{-4}`` | 0.0659 | 1.48 | 11.7 | 0.934 |
| `bump_on_tail` | `sliced` | 1.85 | 0.121 | 0.0746 | 10.6 | 13.7 |
| `bump_on_tail` | `grid_lumped` | 1.07 | 0.134 | 0.0441 | 8.37 | ``7.31 \cdot 10^{-4}`` |
| `bump_on_tail` | `moment_merge_split` | ``3.77 \cdot 10^{-3}`` | 0.398 | 0.582 | 7.09 | 0.182 |

Four structural conclusions emerge from these 17 runs:

1. **Constrained kinetic energy and grid charge govern long-time energy conservation.** Both
   closed-loop symplectic `gauge` (max relative energy drift ``1.45 \cdot 10^{-4}`` to
   ``7.64 \cdot 10^{-4}``) and non-symplectic `moment_merge_split` (``1.50 \cdot 10^{-3}`` to
   ``3.77 \cdot 10^{-3}``) keep total energy close to the unremapped leapfrog baseline
   (``5.09 \cdot 10^{-5}`` to ``8.27 \cdot 10^{-4}``) across all three cases.
2. **Symplecticity without energy and charge constraints allows severe energy drift.** Both
   `sliced` (``1.76``–``3.25``, i.e. ``176 \%``–``325 \%``) and `nonseparable` (``3.06``–``17.9``,
   up to ``1791 \%``) inject large kinetic-energy and charge jumps at each remap, accumulating
   larger energy drift than even naive non-symplectic `grid_lumped` (``0.702``–``1.21``).
3. **Box containment versus tail acceleration.** `moment_merge_split` and `grid_lumped` keep zero
   markers outside ``[-V, V]`` after every remap (`outside_max = 0`), whereas `gauge` (up to 56
   markers outside, peak ``\lvert v \rvert = 78.1`` in `landau`), `sliced` (up to 200 outside), and
   `nonseparable` (up to 286 outside, peak ``\lvert v \rvert = 113``) accelerate low-weight tail
   markers outside the box.
4. **Saturation and cost trade-offs.** `grid_lumped` costs under a millisecond across all remaps
   but strongly damps late-time saturation in `bump_on_tail` (``\overline{W}_{\mathrm{late}} = 0.0441``
   versus ``0.583`` unremapped), while `moment_merge_split` tracks the unremapped bump-on-tail
   saturation mean (``0.582`` vs ``0.583``) at ``0.0228``–``0.182`` s total remap cost, at the price
   of breaking symplecticity and showing larger momentum drift on `bump_on_tail` (``0.398`` vs
   ``0.0644``). `gauge` preserves symplecticity and keeps bump-on-tail momentum drift near the
   baseline (``0.0659``), but inflates the late-time field energy mean (``1.48``).

### [Realistic long-time Vlasov–Poisson benchmark suite](@id standard-realistic-long-pic)

For high-resolution comparisons over ``T = 200`` (4000 leapfrog steps at ``\Delta t = 0.05`` on
``n_x = 64`` periodic cubic B-spline cells) at Tier A (``N = 2500``) and Tier B (``N = 50\,625``),
`ParticleRemapping.realistic_pic_case`, `ParticleRemapping.realistic_pic_method`, and
`ParticleRemapping.run_realistic_pic` pair four canonical benchmark cases (`:two_stream`,
`:linear_landau`, `:nonlinear_landau`, `:bump_on_tail`) with a high-resolution continuum
`spline_galerkin` reference (`run_continuum_reference`). The workflow is decoupled into four
scripts under `scripts/long_pic/`: `simulate.jl` (HDF5 trajectories), `plot_summary.jl`
(conservation, symplecticity, and sampling figures), `problem_diagnostics.jl` (electrostatic
physics and literature comparisons), and `animate.jl` (single-method and multi-panel overview
animations).

**Quiet-start symmetric sampling and shared seeds.** `ParticleRemapping.stratified_weighted_markers`
places one jittered marker inside each cell of an ``n \times n`` stratified lattice covering
``[-L/2, L/2) \times [-V, V]`` and weights it by ``w_a \propto f_0(x_a, v_a) \Delta x \Delta v``.
On ``v``-even initial distributions (`:two_stream`, `:linear_landau`, `:nonlinear_landau`),
unpaired random jitter inside each cell produces an ``O(1/\sqrt{N})`` initial total momentum
``P_0 \neq 0`` and extra initial density noise; in the two-stream instability, a non-zero ``P_0``
drives immediate secular drift of the saturated BGK electron hole. Enabling `v_symmetric = true`
samples antithetic pairs ``(x, v)`` and ``(x, -v)`` across conjugate velocity rows (and, when ``n``
is odd, pairs ``(x, v)`` with ``(-x, -v)`` along the centre velocity row and places the centre cell
at ``v = 0``, nudged only where ``f_0(x, 0) = 0``), guaranteeing ``P_0 = 0`` to round-off for even
``n`` and for ``x``-symmetric distributions about ``x = L/2`` at odd ``n``. Passing an explicit shared `--seed` (default
`1234`) in `scripts/long_pic/simulate.jl` ensures every method starts from the identical marker
ensemble so post-saturation differences reflect remapping behaviour rather than sampling variance.

**Method configurations for physical accuracy.** In `realistic_pic_method`, every symplectic
construction aligns its moment constraints with the periodic cubic B-spline Poisson solver so
that remapping does not inject spurious charge or current perturbations:

- `:gauge` uses [`GaugeRezoning`](@ref ParticleRemapping.Remapping.GaugeRezoning) with periodic
  cubic B-splines (`shape_order = 3`), velocity-weighted objective (`vel_weight = 1.0`), damped
  targets (`target_relax = 0.25`), and tight velocity-box caps (`V_box = case.V`,
  `μ_up_cap = μ_dn_cap = 0.25`) so constraints match the field basis without over-stretching tail
  or resonant-band markers ([gauge rezoning](@ref remap-gauge)).
- `:sliced` combines state-anchored ``\Psi_q`` and velocity-ordered local momentum-conserving
  ``\Psi_p`` (`velocity_momentum_lift = true`, `iterations = 0`) with
  `ParticleRemapping.WeightedMomentSqueeze` onto cubic B-spline ``(M^{(0)}, M^{(1)}, M^{(2)})``,
  eliminating tail velocity blow-up and spurious remap currents
  ([velocity-ordered lift](@ref sliced-algorithm), [weighted moment squeeze](@ref remap-weighted-moment-squeeze)).
- `:projection`, `:projection_charge`, `:nonseparable`, and `:nonseparable_charge` pair uniform
  clamped Moser targets (`target_exponent = 0.0`, `clamp_box = true`) and weight-consistent fitting
  (`fit_weights = :input`) with `ParticleRemapping.WeightedMomentSqueeze` onto cubic B-spline
  ``(M^{(0)}, M^{(1)}, M^{(2)})``, avoiding ``w_a / w^*_a`` fit stiffness and conserving local
  current alongside charge and kinetic energy ([weight-consistent fitting](@ref projection-fit)).
- Non-symplectic baselines (`:grid_lumped`, `:grid_m4prime`, `:fe_projection`,
  `:moment_merge_split`) and the unremapped baseline (`:none`) run on the identical initial state
  and trigger schedule (`FixedCadenceTrigger` and `adaptive_distortion_trigger(N)`).

### The cost of one remap

Wall-clock seconds for a single remap on W at ``T = 5``, seed 0, and ``V = 3`` with the positive
density, from the cost subset of the run of 2026-12-04: each remap warms up once before timing, in
one process with one BLAS thread on an Apple M4 Max. Each figure reports one timed run to two
significant digits; a remap that throws has no runtime entry.

| construction | ``N = 16`` | ``N = 144`` | ``N = 576`` | ``N = 900`` |
|:--|:--:|--:|--:|--:|
| kick–drift projection | 10 | 14 | 26 | 29 |
| non-separable stages | 0.061 | 0.26 | 0.90 | 1.1 |
| spline-projection redistribution | 0.034 | 14 | ``2.9 \cdot 10^{2}`` | `throws` |
| gauge rezoning | `throws` | 0.017 | 0.059 | 0.032 |
| canonical transport | ``1.2 \cdot 10^{-5}`` | ``2.8 \cdot 10^{-5}`` | ``5.4 \cdot 10^{-5}`` | ``8.1 \cdot 10^{-5}`` |
| sliced redistribution | ``3.5 \cdot 10^{-5}`` | 0.0022 | 0.059 | 0.096 |

Gauge rezoning throws at 16 markers because an empty node on its spatial grid yields a zero-scale
constraint, which the guard refuses with an `ArgumentError`, as noted in the
[failure map](@ref standard-failure-map).
