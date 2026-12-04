# [Verification](@id verification)

```@meta
CurrentModule = ParticleRemapping
```

Every statement and every number of this manual is checked by a test file of the package, by a
script that prints it next to the value of its source, or by an `@example` block of its page.
Each check of a statement runs with a control that must fail, and the control asserts the margin
by which it fails. This chapter says which file checks what. Its pages follow the chapters of the
manual:

- [Gauge rezoning and canonical transport](@ref remap-verification),
- [Hamiltonian particle projection](@ref projection-verification),
- [Spline-projection redistribution](@ref rd-verification),
- [Sliced redistribution](@ref sliced-verification).

The last section of this page lists the findings against the four sources: the statements and
numbers of the notes and scripts that the package does not reproduce.

## Running the checks

From the package root:

```
julia --startup-file=no --project=test test/runtests.jl              # all test groups (parallel)
julia --startup-file=no --project=test test/runtests.jl core         # fast unit and functional tests
julia --startup-file=no --project=test test/runtests.jl quality      # Aqua and explicit imports
julia --startup-file=no --project=test test/runtests.jl slow         # algorithm figures and standard checks
julia --startup-file=no --project=test test/<construction>/<file>.jl # one test file
julia --startup-file=no --project=scripts scripts/<construction>/<file>.jl
```

`test/runtests.jl` runs every file in its own worker process through `ParallelTestRunner`, split
across the three CI groups in `test/ci-groups.toml` (`groups = ["core", "quality", "slow"]`,
`split = true`, `once = ["quality"]`). The group `core` holds the fast unit, invariance,
conservation, and reduced-size functional experiment tests (each under 60 s); `quality` holds
`Aqua` and `ExplicitImports`; `slow` holds `test/algorithm_figures.jl`, `test/standard.jl`, and
the four standard-benchmark driver and table checks. Full-resolution simulations that verify every
published table number (`scripts/projection/hole_filling.jl`, `scripts/projection/dlra_weights.jl`,
`scripts/standard/benchmark.jl`) run as standalone scripts under `scripts/`.

A cold run of both groups with Julia 1.13.4 (aarch64) passes every check:

| part | test files | checks |
|:--|--:|--:|
| quality: Aqua, explicit imports | 2 | 13 |
| common layer, pictures and algorithm figures | 8 | 175 |
| gauge rezoning and canonical transport | 7 | 526 |
| Hamiltonian particle projection, group `core` | 9 | 606 |
| Hamiltonian particle projection, group `slow` | 2 | 371 |
| standard experiments, group `slow` | 1 | 445 |
| spline-projection redistribution | 8 | 190 |
| sliced redistribution | 11 | 315 |
| **total** | **48** | **2641** |

## The common layer and the foundations

- **`test/common/markers.jl`**: the constructors of [`Markers`](@ref) and their dimension
  errors; the momenta, totals and kinetic energy for ``d = 1`` and ``d = 2``;
  [`from_canonical`](@ref) as the inverse of [`canonical`](@ref); the [`gauge_step`](@ref): the
  positions and the momenta are kept, the total weight is not, and a non-positive stretch throws.
- **`test/common/symplectic.jl`**: [`pack`](@ref), [`unpack`](@ref) and [`canonical_J`](@ref);
  the [`symplecticity_defect`](@ref) of a coupled kick (round-off) and of a scaling (the control,
  defect 1); [`fd_jacobian`](@ref) of orders 2 and 4 against an exact Jacobian; the
  [`presymplectic_matrix`](@ref), its skew symmetry, its rank and its kernel; the
  [`pullback_residual`](@ref) of a state-dependent gauge step (below ``10^{-8}``) and of free
  streaming (the control, above ``0.1``).
- **`test/common/grids.jl`**: [`PeriodicGrid`](@ref), [`cellof`](@ref) with periodic wrapping,
  the hat functions [`shape`](@ref) and [`shape_matrix`](@ref) (partition of unity) and
  [`grid_moment`](@ref).
- **`test/common/bsplines.jl`**: the cubic B-spline [`bspline3`](@ref) (values, symmetry,
  partition of unity) and its derivative [`dbspline3`](@ref) against ForwardDiff; the
  [`UniformBasis`](@ref) with [`eachnonzero`](@ref) and [`basis_values`](@ref) (partition of
  unity, four non-zero functions at each point).
- **`test/common/interface.jl`**: [`conservation_report`](@ref) of a gauge step, which keeps the
  momenta and the grid current and changes the grid charge and the energy.
- **`test/common/stages.jl`**: [`interpolate_stages`](@ref): the frames start and end on the
  stages, a gauge step keeps ``(x, p)`` in every frame, periodic positions move by the shorter way
  round (and cross the whole interval without a period, the control), and the guards for no
  stages and for stages of different sizes.
- **`test/common/svg.jl`**: [`svg_stage_panels`](@ref) and [`svg_player_json`](@ref): the
  number of markers, targets, clip paths and arrows, the position of a marker in pixels, the
  category colours, escaped titles and distinct clip ids between two panel pictures, the JSON
  player schema (shared colour range and size reference, targets, all four overlay kinds, string
  escaping, colour normalisation, one-state input) and every refusal guard (non-finite numbers,
  invalid window or `rmax`, no states, mismatched state sizes, empty states, empty captions,
  mismatched target/title/overlay/colour counts, invalid colours, unknown overlay kinds).
- **`test/algorithm_figures.jl`**: [`algorithm_svg`](@ref) and [`write_algorithm_player`](@ref)
  for every construction: the panels, the markers in every panel, no `NaN`, the parsed player JSON
  (key, marker count, step count, captions, targets, finite values, size bound of 150 000 bytes),
  the guard for an unknown key, writing `algorithm-<key>.json` and its `SystemError` on a missing
  directory, and the four overview pages' `<script setup>` imports, player tags and writer calls.
  For the projection, on [`wave_example`](@ref)`()`, also the window, which holds every stage,
  its half-width `max(3, 1.1 max |v|)` over the stages, the `17 + 17` lines of the hat grid from
  the hats and the box of the example, an arrow from each of the 144 markers to its target, the
  first stage against the markers of the example, and the last stage against the remap of
  `wave_case()` by [`case_method`](@ref)`(:projection, ·)`, shifted by `π`, with the return code
  `MAXITERS` and the 20 iterations of the committed cost row (a fit that ends on its iteration
  budget is compared only by its class, as in `test/standard/results.jl`); also the section of
  the steps on the projection overview, which names the example, the `16 \times 17` hats and
  `target_exponent = 0.25`, on the page as checked out and on a copy with CRLF line ends.
- **`test/projection_examples.jl`**: the three examples of the projection chapter.
  [`lattice_example`](@ref): the deformed markers and their weights against the map and its
  Jacobian, the total weight, the wrap of `x`, the plain lattice against the hole problem's
  lattice and density, a `1 × 1` lattice, a narrow integer `nL`, and the guards for an empty
  lattice and for `a` and `b` outside the monotone maps. [`clustered_example`](@ref): the markers
  of [`redistribution_example`](@ref), also for a mass other than the default, the box `L` for
  `Lx ≠ 2π`, the density as the exact inverse of the clustering at the
  markers (also for `Lx ≠ 2π`) and along 50 random characteristics, the cases without force and
  without steps, the density outside the box, and the guards for an empty lattice and a box that
  does not hold the markers. [`wave_example`](@ref): the shifted markers, their velocities,
  weights and mass against [`wave_case`](@ref), the markers at `T = 0` as `initial`, the
  positive density of the case on the shifted positions at the markers and at 200 random points,
  where it differs from the represented density in the tails and is periodic in `x`, other
  sizes, rungs, seeds and boxes, and the refusals of `wave_case` and of
  [`StandardCase`](@ref). The remaps: the deformed `10 × 10` lattice by the kick–drift map on
  `8 × 9` hats, the plain lattice, whose fitted map is the identity, and the clustered markers
  on hats finer than their spacing, which need the example's density.
- **`test/standard/cases.jl`**: the cases of the [standard test set](@ref standard-test-set).
  [`StandardCase`](@ref): the guard of the box, with its message for every refusal and the box
  checked first. [`wave_case`](@ref): seed 0 against the lattice and the long run of the standard
  wave experiment, one box for every rung, the box as a keyword and its refusal at `V = 2`, the
  longest rungs inside the default box, the stratified seeds against their draws, and the guards
  of `N`, `T` and the seed.
  [`hole_case`](@ref): `k = 2` against the checkerboard and its density on `41 × 41` points, the
  closed box, the other orders cell by cell, the draws of `k = 4`, the integral of the
  represented density, and the guards. [`lattice_case`](@ref): the plain and the deformed lattice
  against [`lattice_example`](@ref). [`stress_case`](@ref): the samples of S1 and S3 against their
  draws, the weights of S1 with the mass of the box, the images of the density of S3, the weights
  of S2, S4 against [`clustered_example`](@ref) and its box, and the guards. The two densities of
  each family and [`STANDARD_LADDERS`](@ref).
- **`test/standard/measures.jl`** (group `slow`): the measures of the test set.
  [`case_evenness`](@ref) on the box, on the support and on the window of the wave experiment;
  [`case_outside`](@ref) with markers outside the box, on its edge and non-finite;
  [`case_representation`](@ref) and [`case_charge_noise`](@ref) within bounds and at recorded
  values of four digits, to `rtol = 5e-3`, for both variants, and the representation error
  against a kernel sum written in the test; [`case_reference`](@ref) against the measures without
  it, as the integrals that the measures take, and its refusals; [`case_weights`](@ref);
  [`case_conservation`](@ref) and [`case_displacement`](@ref) against values computed in the test,
  finite where the per-node report divides by an empty node.
- **`test/standard/reference.jl`**: [`GridResample`](@ref), lumped and exact: the lattice, the
  total weight, the weights against the density, the zero weights, a marker beyond the box, and
  the refusals.
- **`test/standard/driver.jl`** (group `slow`): [`case_method`](@ref): the box of the case in
  every method, the parameters of [`standard_method`](@ref), the grids of the gauge rezoning and
  the transport, the slice counts of the sliced map, the target exponent 0.25 of the projection
  and the non-separable stages, the sliced map's target box at the largest `|v|` of the markers
  (a negative velocity among them, and its refusal where every velocity is 0), and an unknown
  key. [`run_case`](@ref): the rows of the gauge rezoning, the transport, the sliced map and both
  references, with no marker outside the box after the sliced map, the row of the projection on
  `wave_case(; N = 144, T = 0)` with no marker outside the box, the row of a non-separable fit, a
  recorded failure, an exception that is rethrown, a non-finite result, the reference of a row,
  and the warm-up.
- **`test/standard/pic.jl`**: the case P1 of the family P, [`two_stream_case`](@ref): the
  lattice against its cell centres and weights `c f₀ dx dv` with `Σ w = 4π`, the two densities
  and their cut at `|v| = 5`, the equal-weight sample against its draws, its truncation at
  200 000 markers and its seeds, the parameters of the run, and the guards with their messages.
  [`pic_method`](@ref): the projection and the non-separable stages on the box of the case with
  no density and the target exponent 0.25, the other keys of [`PIC_METHODS`](@ref) as
  [`case_method`](@ref), the sliced map's target box at the largest `|v|` of the markers at
  `t = 0`, which the box `V = 7` does not change, and the keys a run refuses.
- **`test/standard/pic_run.jl`**: the extension on VlasovMethods: it loads and keeps the global
  logger. [`bump_on_tail_case`](@ref) against VlasovMethods' own draw on the box of the case,
  the caller's generator, the density against VlasovMethods' and the guards.
  [`run_pic`](@ref) without remaps: P1 reproduces VlasovMethods' two-stream rate `0.25925`
  within 2 %, P2 is the field energy of VlasovMethods' own march `integrate_vp`, and the row. With
  a remap every 40 steps: the reference, the gauge rezoning and the sliced map, the charge
  deviation, nothing but the markers across a remap, the wrapped positions a remap receives, the
  markers outside the box after a push and after a remap, the zero weights of the reference on
  P2, the failures (a remap that throws, a non-finite result, a non-finite field energy), an
  exception that is rethrown, the edges of a run and the guards of the runner.
- **`test/standard/failure_map.jl`**: the failure map on rows built in the test with the fields
  of [`run_case`](@ref) and [`run_pic`](@ref): [`FAILURE_LIMITS`](@ref),
  [`FAILURE_KEEPS`](@ref) and [`FAILURE_CLASSES`](@ref) and their export; for
  [`failure_reasons`](@ref) and [`failure_class`](@ref), a failed row, markers outside the box
  and the order of the classes, the conservation of the totals that a construction keeps (and
  those of the caller's `keeps`), the end of a fit and of the homotopy of the gauge rezoning, the
  evenness on the box, do no harm on the family E, and for a run of the family P the growth on
  the window of the family with its floor, markers outside the box after any remap, and the
  failures of a run; a conservation, fit, homotopy, evenness or harm value at its limit passes.
- **`test/standard/benchmark.jl`** (group `slow`): the benchmark script
  `scripts/standard/benchmark.jl`, included into a module of the test: the counts of the plan of
  each family and subset and its guard; one reference per case and variant; the fast subset end
  to end, the classes of its 22 rows and its tables, where the projection, the non-separable
  stages and the sliced map with the positive density leave no marker outside the box and are not
  of the class `:outside`, and the gauge rezoning at `T = 0` passes by its minimum-norm Schur
  step; the rungs and `T_b` of its `tb.csv` against the classes of its rows; the rank of the
  gauge rezoning's constraint matrix on `W(144)` at `T = 0` and `5`, deficient at `T = 0`;
  three runs of P1 with a remap every 40 steps, each of which changes the growth rate; a run of
  P2 with a remap every 50 steps; the failure map and `T_b` on rows built in the
  test; the weight in the holes of C, with `x` periodic on the box; the summary with the seeds
  folded; and the guards of `main`, among them
  a size that no family of the run has, and a size that only some families have, which keeps
  those families and drops the others.
- **`test/standard/results.jl`** (group `slow`): the [results of the benchmark](@ref standard-results)
  on the pages: every number that `standard.md`, the four pages *Numerical experiments* and the
  [comparison](@ref comparison-standard) quote from the benchmark against its line of the tables
  of the full run in `docs/src/assets/standard/`, at its place on the page: a cell of a table
  row, whose numbers and classes are exactly the checked ones, or a phrase of the prose. A
  single value agrees with the digits it is quoted with and, a time apart, lies at least a tenth
  of a unit of its last digit from a rounding boundary; a range over the seeds agrees at both
  ends with its `_min` and `_max` columns, with the decimals of the second significant digit of
  its width; a cell whose value moves under the perturbation of the quoting rule holds only that
  range. The values before a remap are checked against
  `case_evenness` of `hole_case(; k = 2)` and `wave_case(; N = 900, T = 25)`; the tables of
  classes of the failure map, of `T_b` and of the default points against the committed tables;
  the date and the versions of the run on every page; each threshold of
  [`FAILURE_LIMITS`](@ref) on `standard.md`; the throws of the gauge rezoning on W at 16
  markers, whose row of the cost table fails with the `ArgumentError` of an empty node of its
  grid, which `standard.md` and the remapping page name; the entries of `KNOWN_ISSUES.md` that
  the pages cite; the absence of a ranking; and the fast subset of the benchmark run again
  against the committed summary, the class of each of its 22 lines equal, its counts within 1
  and its reals within ``10^{-6}`` relative, ``10^{-3}`` where a fit ends on its convergence
  test; of a row whose fit ends on its budget (`MAXITERS`, by the row's own return code) only
  the class, because that endpoint moves under rounding between Julia versions. The testset
  *the basic page follows the committed tables* checks the page
  [One example, every method](@ref basic-example): its table of the measures, row for row,
  against the summary lines of `wave_case(; N = 144, T = 5)` and, for the spline-projection
  redistribution, of 16 markers, with the quoting rule above; its sentences on `T_b`, on the
  spline-projection redistribution at 144 markers and on the represented density against the
  committed tables; one section per construction of [`STANDARD_METHODS`](@ref), in their order,
  each with its case, its figure and its video, the positions drawn on ``[-\pi, \pi)``; its line
  in `docs/make.jl`; and the one link of each overview's example to its sections. The page,
  `docs/make.jl` and the overviews are cut at `\r?\n`, each also on a copy with CRLF line ends.
- **`test/standard.jl`** (group `slow`): the [standard experiments](@ref standard-experiments):
  the densities (normalisation, constancy along the discrete characteristics, the cut of the
  represented one), the repeated sliced remaps, the refusal of an unknown construction by
  [`standard_method`](@ref), and that every name that `src/standard.jl` imports explicitly is
  used by the code of the standard experiments and the test set. The testsets *the states of a
  shifted remap*, *the frames of a shifted remap follow its method with the keywords passed on*
  and *a shifted remap leaves markers that are not its input to its method* check a
  [`ShiftedRemap`](@ref) on `wave_case(; N = 16, T = 5)`: the positions after its remap in
  ``[-\pi, \pi)``, and its stages and frames, at the shift `L/2` of [`case_method`](@ref) and,
  with the mass 2.5, at the shift 1: those of its method on the shifted markers, shifted back
  into ``[-\pi, \pi)``, with the count, the labels, the velocities, the weights and the mass of
  its method, the first and the last at the markers before and after the remap, and the
  keywords of `remap_frames` passed to its method; markers that are not the input of the remap
  reach the check of the projection, and the spline-projection redistribution takes them.
  `scripts/standard/standard_experiments.jl` prints and checks the outcomes of the repeated
  remaps of the projection maps that the projection page quotes.
  The testsets *standard_frames on standard cases*, *standard_frames on a standard remap history*
  and *standard experiment videos on the manual pages* check [`standard_frames`](@ref) on
  checkerboards (`:sliced`, `:transport`, `:gauge`), long runs with prepended simulation snapshots
  (`:sliced`, `:spline` on 16 markers), its `run` validation guards, remap histories including
  out-of-box wrapping and failed runs, and the 18 `<video>` embeds, `no animation` statements,
  and the `X2` row and 18 video entries in `docs/src/figures.md` across the five standard pages
  on both LF and CRLF line ends.
- **`test/quality/aqua.jl`** and **`test/quality/explicit_imports.jl`**: `Aqua.test_all`, and
  that no module relies on an implicit import.

The statements of the two foundation chapters are checked where a construction uses them: the
factorisation lemma, the gauge step and the streaming pull-back in `test/remapping/canonicity.jl`;
the three forms of the symplecticity condition in suites 1 and 2 of `test/sliced/experiments.jl`;
the presymplectic form in `test/redistribution/canonical.jl`; one map for all markers, the
compressibility bracket and the fold in `test/projection/structure.jl` and
`test/redistribution/canonical.jl`; the closed-loop identity in
`test/redistribution/closedloop.jl`; and frozen against state-dependent parameters in
`test/projection/stages.jl`. The `@example` blocks of the foundation chapters compute their
numbers when the manual is built.

## [Findings against the sources](@id verification-findings)

The package reproduces the sources where they are right and records where they are not. The
findings below are those against the notes and scripts as the package ported them. The notes now
take their checks, numbers and figures from the package, quote the measured values, and no longer
have scripts of their own; the fit section of the projection note (the third item below) is the
one finding that is not corrected there.

**Hamiltonian remapping of weighted particles in 1D-1V** (the note
`Hamiltonian-Particle-Remapping.tex`). Every number reproduces. The residual
``2.0 \times 10^{-8}`` of the eight-marker example is rounded in the note; it is
``1.95 \times 10^{-8}``. The agreement ``7 \times 10^{-16}`` of the Schur-complement step with
the full KKT step is a round-off value, whose digits move with the solver and the platform; the
package checks the agreement within ``8 \varepsilon \kappa(S)``, with ``\kappa(S)`` the largest
condition number of the Schur matrix along the path
([eight markers on two nodes](@ref remap-eight-example)).

**Hamiltonian particle projection** (the note `Hamiltonian-Particle-Projection.tex`).

- The lower bounds by which the first-order determinant and the determinant with
  ``(I - \tfrac12 \mathbb{J} K)^{-1}`` miss the non-separable stage are quoted as ``\geq 0.32``
  and ``\geq 0.48``; the measured minima are ``0.315`` and ``0.475``, so the bounds are rounded
  up ([non-separable stages](@ref projection-nonseparable)).
- The relative errors of the projected target weights are quoted without saying that they hold
  for the hole at ``x_h = \pi``; at ``x_h = \pi/2`` two bands differ in the second digit
  ([verification of the projection](@ref projection-verification)).
- The section on the fit describes a minimum-image distance, an adjoint recursion and a
  kinetic-energy constraint. The code fits the lifted positions by the Gauss–Newton method with a
  dogleg trust region and forward-mode Jacobians, and has no kinetic-energy constraint
  ([the fit](@ref projection-fit)).

**Symplectic redistribution of weighted particles in phase space** (the note and its script
`verify_symplectic_redistribution.jl`). The script never passes in a cold process: 27 passes, 2
failures and 1 error. The bound of R1 lies below the round-off of its difference quotient, one
symplectic Euler step of R4 reaches another root, and R5 needs more than 4 periodic cells in
SimpleSplines 0.4. The 16-marker numbers of the research log come from a relaxation of eight
steps of size ``0.02`` that the script does not contain; the minimum weight ``0.0227``, the raw
momentum defect ``0.215``, the 36-marker overshoot ``-0.140`` and the two symplectic Euler
Jacobian numbers do not reproduce with either relaxation
([verification of the redistribution](@ref rd-verification)).

**Sliced redistribution** (the verification script of the derivation; the construction had no
written note, and the [sliced chapter](@ref sliced-overview) was its first write-up, from which
the note `Sliced-Symplectic-Particle-Redistribution.tex` is written).

- The script in the project does not parse: a `]` is missing at line 638. A working copy of the
  script passes its 23 checks in a cold process, and the package ports that copy
  ([verification of the sliced redistribution](@ref sliced-verification)).
- The headline numbers of the derivation mix two runs. The package gives 14 empty cells before
  and none after the long-time remap, a relative standard deviation of the cell counts of
  ``0.598 \to 0.367``, and an ``L^2`` difference of ``0.104`` ([suite 5b](@ref sliced-long-time)).
- The derivation states ``\det M = 1`` for the weight squeeze; the determinant is
  ``\prod_a \mu_a`` ([the canonical weight squeeze](@ref sliced-squeeze-structure)).
- The derivation has the wrong sign of ``\dot{\theta}`` in the extended flow of the composition
  defect; ``\dot{\theta} = -\partial H / \partial \bar{w}`` is right, and suite 4 runs the
  opposite sign as a control ([composition with a later flow step](@ref sliced-composition-defect)).
