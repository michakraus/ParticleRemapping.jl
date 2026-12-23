# Changelog

## [Unreleased]

### Added

- The initial package. It consolidates the notes and scripts on the symplectic remapping,
  projection and redistribution of weighted particle-in-cell markers behind one interface:
  `remap(method, markers)` returns a `RemapResult` with the new markers and the diagnostics of the
  method, and `conservation_report` gives the changes of the conserved quantities.
- A common layer: the `Markers` type with canonical momenta and conserved quantities, the
  canonical structure (`canonical_J`, `symplecticity_defect`, `presymplectic_matrix`,
  `pullback_residual`, `gauge_step`), periodic grids, cubic B-splines and spline bases.
- Four modules, one for each construction: `Remapping` (gauge rezoning and canonical transport
  with consistent weights), `Projection` (Hamiltonian particle projection with kick–drift and
  non-separable stages, charge-conserving reweighting and dynamical low-rank target weights),
  `Redistribution` (spline-projection redistribution) and `SlicedRedistribution` (sliced quantile
  cotangent lifts and the canonical weight squeeze). Each module also holds the worked examples and
  experiments of its note.
- The Makie extension `ParticleRemappingMakieExt`, with the figures and animations of every note.
- One manual, built by `docs/make.jl`: foundations, a chapter for each construction in one
  notation, a comparison with the open questions, a verification chapter with the findings against
  the source notes and a table of the checks of every test file, and a library page for each
  module.
- A test suite of 48 test files in the groups `core` and `slow` (the group `slow` holds the two
  projection experiments and `test/standard.jl`, as the README, the home page and the verification
  page say), and scripts in `scripts/<construction>/` that reproduce the numbers and figures of
  each note.
- `KNOWN_ISSUES.md` with the entries K1–K7.
- The states of a remap, common to every construction: `RemapStage`, `remap_states(method,
  before, result)` (the markers before, after each stage of the canonical map at the old weights,
  and after the gauge step), `remap_frames` for an animation (the homotopy of the gauge rezoning,
  the stage parameters of the projection scaled from zero, the pseudo-time of the spline step, the
  canonical path of the sliced map; otherwise `interpolate_stages`, linear in `(x, p, w)`), and
  methods for every remap type, with `test/{common,remapping,projection,redistribution,sliced}/`
  tests of them.
- One figure style: `remap_theme`, `plot_stages` and `animate_stages`, and the style constants of
  the Makie extension. Markers are coloured and sized by weight on one scale per figure, target
  points are open circles, and the colour maps are `viridis` (weights), `cividis` (non-negative
  fields) and `balance` (signed fields).
- The standard pictures S1 (before and after), S2 (the states), A1 (the animation) and T1 (the
  conserved quantities) of every construction on the example of its overview page, in the manual
  and as `results/<construction>/<prefix>-{remap,stages}.{pdf,mp4}` for the notes.
- Every chapter of a construction has the same pages: an overview with the sections *The
  algorithm in short*, *Example*, *The pages of this chapter* and *The code*; the theory pages;
  *Numerical experiments* (new for the remapping and the spline-projection redistribution); and
  *Properties, limitations and higher dimensions* (new; it replaces the projection's
  *Properties*), with the properties table, the limitations, the known issues (every entry of
  `KNOWN_ISSUES.md` that concerns the construction), the open questions and the counts and costs
  of each step in 3d3v.
- The manual page *Figures and animations*, with the style rules and the inventory of every
  figure and animation of the manual and of the notes; the comparison has a section on what binds
  first in 3d3v.
- Scripts that print the counts of the higher-dimension sections and check them for `d = 1`
  against the code: `scripts/remapping/cost_3d3v.jl`, `scripts/projection/higher_dimensions.jl`,
  and `scripts/redistribution/failure_cases.jl`, which also measures K2 and K3.
- Tests: the current-quantile matching along rays in two velocity dimensions
  (`test/remapping/transport.jl`), the per-axis sliced lifts on a hole between the axes
  (`test/sliced/peraxis.jl`), and the controls B and C as one map of `(x, v)`
  (`test/projection/parametrisation.jl`, which closes K8).
- `KNOWN_ISSUES.md`: K9 (the dense Schur solve of the gauge rezoning) and K10 (the dense
  pseudo-inverse of the density-interpolation flow).
- Standard experiments that every construction runs with the same markers and measures
  (`src/standard.jl`): the checkerboard of suite 5a and the long run in a two-wave field of suite
  5b, each with the density the markers represent and a positive density
  (`checkerboard_density`, `electric_wave_density`, the latter exact by the inverse of the
  drift–kick–drift steps); `standard_method`, `standard_remap_history`,
  `standard_wave_markers`, `STANDARD_METHODS` and `ShiftedRemap`, which applies a construction on
  `[0, L)` to markers on `[−L/2, L/2)`. A construction that fails on a marker set reports the
  message instead of throwing.
- `DensityTarget`: a target of the current-quantile matching for any density function, tabulated
  per cell and branch.
- `checkerboard_markers` (the markers of suite 5a), and `electric_wave_simulation` takes a
  `remap_method` that is a function of the remap time.
- SVG pictures that need no plotting package: `svg_stage_panels` (one panel per state),
  `svg_stage_animation` (SMIL, no script), the overlays `svg_line`, `svg_rect`, `svg_text`,
  `svg_arrow`, `svg_category_colors` and `SVGFigure`; `algorithm_svg(key)` draws the steps of each
  algorithm on a small example for the overview pages.
- Tests: `test/standard.jl` (group `slow`), `test/common/svg.jl`, `test/algorithm_figures.jl`,
  `DensityTarget` against `SeparableMaxwellianTarget`, and the parametrisations with equal weights.
- `KNOWN_ISSUES.md`: K11 (the target points of markers outside the velocity box of the projection
  diverge, which stops the repeated remaps of the long run).
- Continuous integration, the same generated workflows as the other repositories of the tree. The
  tests run the groups `core` and `slow` on Julia `min` and `1` on Ubuntu, and on fewer events on
  macOS and Windows; a pinned doctest job runs next to them. The manual is built on every change
  and published to the `gh-pages` branch by `DocumenterVitepress.deploydocs` (see *Changed*).
- An advisory `Downgrade` job tests the `[compat]` lower bounds; its failure does not fail the run.
- Dependabot opens the weekly `[compat]` bumps of the root `Project.toml` and the GitHub Actions
  updates.
- `codecov.yml` sets the project and patch checks to target `auto` with a 1 % threshold.
- `KNOWN_ISSUES.md`: K12 (the charge-conserving reweighting does not converge for markers in the
  columns of its spline cells: the Hessian is singular up to round-off).
- Tests: the remap states (`test/projection/frames.jl`) use 8 instead of 16 charge splines, which
  on 16 marker columns made the case of K12, and check that the charge step converged.
- A new method for the fit of the projection: `fit_remap_parameters(...; solver =
  :gauss_newton)` runs GeometricSolvers' `GaussNewton(; globalization = DogLeg())` on the
  regularised residual `[r; √β θ]`, with the budget `maxit` and GeometricSolvers' default
  tolerances, its stationarity test among them. The fit refuses a `β` that is negative, infinite
  or `NaN`, a non-integer or negative `maxit`, which the Levenberg–Marquardt fit accepted before
  (negative `maxit` returned negative `iterations`), and `maxit > typemax(Int32)`. The fit takes a
  start `θ0`, stops at `iterations = 0` when `J(θ0)` is not finite, and returns `iterations` as an
  `Int` and `status`, the solver's `SolverStatus`. `KickDriftRemap` and `NonSeparableRemap` gain a
  fourth type parameter `S <: Union{Nothing, Int}` and take `solver` and `seed`; a non-negative
  integer `seed` starts the fit at `1e-3 .* randn(Xoshiro(seed), n)`, and the `info` of `remap`
  holds `status`. Tests: the solver, the start and the zero budget,
  non-finite starts, `Int` iterations, trace output, the invalid arguments and the seed
  (`test/projection/parametrisation.jl`, `test/projection/remap.jl`).
- `KNOWN_ISSUES.md`: K20 (the kick–drift map does not infer its return type, so the fields `F0`
  and `F` of `fit_remap_parameters` with a `KickDriftParametrisation` infer `Any`; no test
  measures what this costs).
- Two examples of the projection chapter, each with its exact density
  (`src/projection_examples.jl`): `lattice_example(; nL = 24, a = 0.2, b = 0.3)`, the lattice of
  the hole problem without a hole, its cells moved by a mild smooth map and weighted by the
  Jacobian of the map, and `clustered_example()`, the clustered markers of
  `redistribution_example` on a `24 × 24` lattice, whose density is the exact inverse of the
  leapfrog steps. Both return `(; initial, markers, density, L, V, m, N)`. Tests:
  `test/projection_examples.jl`.
- `KNOWN_ISSUES.md`: K21 (the remap of the clustered example sends its velocity tails far
  outside the box).
- A third example of the projection chapter, `wave_example(; N = 144, T = 5.0, seed = 0,
  V = 3.0)` (`src/projection_examples.jl`): the case `W(N, T)` of the standard test set
  (`wave_case`) with its positions shifted from `[−π, π)` onto `[0, 2π)` by `mod(x + π, 2π)`, the
  markers that `case_method(:projection, ·)` remaps, with the markers at `T = 0` as `initial` and
  the positive density of the case on the shifted positions; it returns
  `(; initial, markers, density, L, V, m, N)` as the other two examples, and an argument that
  `wave_case` or `StandardCase` refuses throws their `ArgumentError`. Tests:
  `test/projection_examples.jl`.
- `KNOWN_ISSUES.md`: K43 (the positive density of W, and so the density of `wave_example`, is
  `NaN` for `|v|` above about `1.34e154`).
- Interactive Vue/SVG algorithm player for the four overview pages: `svg_player_json`
  (`src/common/svg.jl`) serialises stage states, overlays, targets, radii and normalised `#rrggbb`
  colours to strict UTF-8 JSON with input validation; `write_algorithm_player`
  (`src/algorithm_figures.jl`) writes `algorithm-<key>.json` beside each page;
  `docs/src/components/AlgorithmPlayer.vue` and `docs/src/components/useFigureAnimation.js`
  (registered in `docs/src/.vitepress/theme/index.ts` and styled in `custom.css`) play
  automatically, pause off screen and under `prefers-reduced-motion: reduce`, and offer
  play/pause and previous/next step controls. `JSON` (`compat = "1"`) is added to
  `test/Project.toml` to verify the emitted JSON in `test/common/svg.jl` and
  `test/algorithm_figures.jl`.
- The standard test set as code (`src/standard/`), the cases of a benchmark of every construction
  on one box each with their exact densities. `StandardCase` holds a marker set, its box
  `[−L/2, L/2) × [−V, V]` and its two densities, and refuses a marker outside the box;
  `wave_case` (family W, the long run after the time `T`, with stratified seeds), `hole_case` (C,
  the `k × k` checkerboard), `lattice_case` (E, the plain and the deformed lattice, do no harm)
  and `stress_case` (S1–S4: sparse tails, weights over decades, one dense cluster, the clustered
  example) build the cases, `case_density` gives a density, and `STANDARD_LADDERS` lists the
  rungs, sizes and seeds. The box `V` is a keyword of W, S1 and S4. The measures `case_evenness`,
  `case_outside`, `case_representation`, `case_charge_noise`, `case_weights`, `case_conservation`
  and `case_displacement` compare markers with the box and the density of a case, and
  `case_reference` computes the integrals of the density once. `GridResample` is the reference: a
  resample on a lattice of the box that keeps the total weight, by the lumped projection or the
  exact density (`REFERENCE_METHODS`). `case_method` builds every construction with the box of a
  case, and `run_case` runs a method on a case and returns one row of every measure, with a
  failed remap or a non-finite result recorded as a failure. The section *The standard test set*
  of the standard page defines them. Tests: `test/standard/cases.jl` and
  `test/standard/reference.jl` in the group `core`, `test/standard/measures.jl` and
  `test/standard/driver.jl` in the group `slow`.
- The downstream family P of the standard test set: Vlasov–Poisson runs of VlasovMethods'
  particle model with a remap every `R` steps. `two_stream_case` builds P1, the two-stream
  instability of VlasovMethods' reference on a lattice or as an equal-weight sample;
  `bump_on_tail_case` builds P2 from VlasovMethods' own bump-on-tail draw; `pic_method` builds the
  constructions of `PIC_METHODS` for a remap in the middle of a run, where the exact density is
  unknown; `run_pic` marches a case by VlasovMethods' leapfrog, without remaps or with a remap
  every `R` steps, and returns the field-energy history, the growth rate, the charge noise of the
  initial markers, the deviation of the grid charge from the run without remaps, and the measures
  of each remap, with a failed remap, a non-finite remap result or a non-finite field energy
  recorded as a failure. `bump_on_tail_case` and `run_pic` are methods of
  the new extension `ParticleRemappingVlasovMethodsExt` on the weak dependency VlasovMethods
  (`compat = "0.5.1"`). Tests: `test/standard/pic.jl` and `test/standard/pic_run.jl` in the group
  `core`; VlasovMethods and ReducedComplexityModeling are added to `test/Project.toml`.
- The failure map and the benchmark of the standard test set. `FAILURE_LIMITS`, `FAILURE_KEEPS`
  and `FAILURE_CLASSES` name the thresholds, the totals that each construction keeps and the
  classes of a failure; `failure_reasons` and `failure_class` judge a row of `run_case` or of
  `run_pic` by them: a remap that throws or gives a non-finite result, markers outside the box,
  a kept total that changes, a fit or a homotopy that ends before its target, a less even box, a
  harmful remap of the family E, and a growth rate of the family P away from the run without
  remaps. The script `scripts/standard/benchmark.jl` runs every construction and the reference
  on the families W, C, E, S and P with their seeds, sizes and the box sweep, or the subsets
  `fast` and `cost`, and writes one table per family, the failure map, the rung `T_b` of the
  basic example and a summary with the seeds folded to `results/standard/`; VlasovMethods
  (`compat = "0.5.1"`) is added to `scripts/Project.toml`. Tests:
  `test/standard/failure_map.jl` in the group `core`, `test/standard/benchmark.jl` in the group
  `slow`.
- The results of the standard benchmark on the pages: `standard.md` defines the family P and
  gives the failure map, the rung `T_b` of the basic example, the
  runs of the family P and the cost of one remap against `N`; the pages *Numerical experiments*
  of the four chapters show the checkerboard as `hole_case(; k = 2)` and the long run as
  `wave_case(; N = 900, T = 25)`, the long run on the box of the case and on the window
  `|v| ≤ 2.25`, with the class of each row; the comparison gives the class of each construction
  at the default point of each family. A value that moves with the positions or the target
  density moved by `1e-13` relative, or between Julia 1.13 and 1.14, is given as the range over
  the seeds (values of the kick–drift map on both members, and of the spline-projection
  redistribution at 16 and 144 markers), and a time with two significant digits. The tables of
  the full run that the pages quote are in `docs/src/assets/standard/`, and
  `test/standard/results.jl` (group `slow`) checks every quoted number at its place on the page
  against them and runs the fast subset again against the committed summary.
- The page *One example, every method* (`docs/src/basic.md`), in *Foundations* after the
  standard experiments: the basic example `wave_case(; N = 144, T = 5)` of the standard test set
  remapped by every construction of `STANDARD_METHODS` through `case_method`, each with a figure
  before and after the remap and a video of its stages; the spline-projection redistribution
  runs on `wave_case(; N = 16, T = 5)`, the largest size at which it passes on this rung. A table
  gives the measures of each construction from the committed summary of the full run, and the
  example section of each chapter's overview links to its section. `remap_states` and
  `remap_frames` gain methods for `ShiftedRemap`: the states or the frames of its method on the
  shifted markers, shifted back into `[−L/2, L/2)`, with the keywords of `remap_frames` passed
  to the method. Tests: `test/standard.jl` and the testset *the basic page follows the committed
  tables* of `test/standard/results.jl`.
- Unified animations for the standard experiments: `standard_frames` (`src/standard.jl`) builds
  box-wrapped `RemapStage` frames for a standard case remap (optionally preceded by simulation
  snapshots, with input guards on `run`) and for a `standard_remap_history` result (labelling
  post-remap snapshots and refusing failed histories); `animate_standard`
  (`ext/ParticleRemappingMakieExt/standard.jl`) renders both to MP4 via `animate_stages` and a
  shared `_animate_run` helper extracted from `animate_long_time_run`. The five standard pages
  (`standard.md` and the four `*/experiments.md` pages) embed 18 MP4 animations covering every
  non-throwing experiment within the manual build budget (including newly run animations for the
  unremapped long run, the non-separable long run and the three represented-density canonical
  transport experiments), with `no animation` explanations for throwing cases and the 144-marker
  spline long run, and the X2 standard-picture row and 18 inventory entries added to
  `docs/src/figures.md`. `KNOWN_ISSUES.md` records K46–K52 (edge limits of `_animate_run`,
  `standard_frames` and `animate_standard`, unchecked second-decimal label rounding in
  `test/standard.jl`, and `X2` omitted from the Inventory sentence of `docs/src/figures.md`).
  Tests: `test/standard.jl`.
- Animations for the remaining manual experiments: `lift_frames` and `position_plane_frames`
  (`src/sliced/frames.jl`), `mean_field_step_frames` (`src/projection/structure.jl`),
  `animate_mean_field_step` (`ext/ParticleRemappingMakieExt/projection.jl`), the `xlabel` keyword
  of `animate_stages` (`ext/ParticleRemappingMakieExt/common.jl`), and a `states` stage vector
  returned by `factorisation_pullback_experiment`, `pseudo_time_flow_experiment`,
  `autonomous_map_experiment`, `composition_defect_experiment` and `rotated_frame_lift_probe`
  (`src/sliced/experiments.jl`). Eight manual pages (`redistribution/setup.md`,
  `redistribution/holes.md`, `sliced/suites.md`, `sliced/long-time.md`, `sliced/holes.md`,
  `sliced/failures.md`, `obstructions.md` and `background.md`) record 14 new MP4 animations
  (and embed `redistribution-stages.mp4` on `redistribution/setup.md`), listed in
  `docs/src/figures.md` (with a new *Foundations* inventory table), and the four new functions are
  listed on their library pages. `KNOWN_ISSUES.md` records K55 (the `empty_cells` count in
  `docs/src/background.md` counts markers with `|v| >= 4` outside its grid) and K56–K66 (unguarded
  edge inputs, non-1-based-axis or `SubArray` limits, and extreme-scale `m * w` behaviour in
  `lift_frames`, `position_plane_frames`, `mean_field_step_frames` and `animate_mean_field_step`,
  two unchecked guard mutants in `test/sliced/frames.jl`, and pre-existing `Any` propagation from
  `ensemble_implicit_midpoint` and `particle_implicit_midpoint` into `mean_field_step_frames`).
  Tests: `test/sliced/frames.jl`, `test/sliced/experiments.jl` and `test/projection/structure.jl`.
- Cross-disciplinary bibliography entries in `docs/src/refs.bib`: 14 verified entries
  (`BirdsallLangdon:2004`, `HockneyEastwood:1988`, `Brenier:1991`, `Rosenblatt:1952`,
  `Knothe:1957`, `Csiszar:1975`, `NocedalWright:2006`, `Corless:1996`, `deBoor:2001`,
  `Marsden:1970`, `Wong:2011`, `Lapenta:2002`, `WangMillerColella:2011`, `Faghihi:2020`, 27 unique
  entries total) and corrected `Moser:1965` pages from `286` to `286--294`.
- Rendered Known Issues appendix `docs/src/verification/known_issues.md`
  (`@id verification-known-issues`), wired under `"Verification"` in `docs/make.jl`, summarising
  all active `K`-entries of `KNOWN_ISSUES.md` under its eight subsystem sections without local
  filesystem paths.
- Stdlib-only docs-vs-LaTeX consistency checker `scripts/check_notes_sync.jl` (`--docs-only`,
  `--docs-dir`, `--notes-dir`, `--scripts-dir`, `--note`) verifying BibTeX keys and `@cite`/`\cite*`
  references, `\includegraphics` PDFs against `scripts/<slug>/make_figures.jl`, `\label`/`\eqref`/
  `\ref` and `(@id ...)` anchors, committed benchmark run dates and `% sync-check:` numbers, and
  `KNOWN_ISSUES.md` ↔ `docs/src/verification/known_issues.md` parity. `KNOWN_ISSUES.md` records
  K73–K75 (line-start inline triple-backtick code span and `DocumenterCitations` `@cite%...%`
  style-override limits in `scripts/check_notes_sync.jl`, and sentence-ending period lookahead on
  un-backticked `V = ...` in `test/standard/results.jl`). Tests:
  `test/verification/notes_sync.jl` (registered under `"core"` in `test/runtests.jl`).
- Long-time self-consistent Vlasov–Poisson baseline and moment-preserving non-symplectic
  merging/splitting construction:
  - `MomentMergeSplit(; L, V, nx = 16, nv = 8, max_per_cell = 2)` (`src/standard/pic.jl`):
    cell-local Bhatia–Davis-bounded 2-point merge aligned to `PeriodicGrid(L, nx)` cells with
    deterministic heaviest-marker splitting that restores marker count and conserves total weight,
    total momentum, kinetic energy, and linear-hat grid charge to round-off while keeping all
    remapped velocities inside `[−V, V]` and breaking symplecticity.
  - Family `:P3` (`landau_damping_case`), `LONG_PIC_METHODS`, `long_pic_method`, and
    `run_long_pic` (`ext/ParticleRemappingVlasovMethodsExt/long_run.jl`), recording `t`, `W`, `K`,
    `E = K + W`, `P`, relative energy drift, momentum drift, discrete spatial Fourier mode
    amplitudes `mode_spectrum`, `saturation = (; W_max, t_max, W_late_mean, W_late_std)`, and
    per-remap conservation and energy diagnostics for `:P1`, `:P2`, and `:P3` while keeping
    `PIC_METHODS`, `pic_method`, and `run_pic` unchanged.
  - `scripts/standard/long_time_pic.jl` (`--subset=full|fast`, `--results-dir=...`) and committed
    long-time baseline tables `docs/src/assets/standard/P_long/summary.csv` and
    `docs/src/assets/standard/P_long/histories.csv` covering 17 `(case, method)` runs over
    200–300 plasma periods (`landau` `T = 250`, `two_stream` `T = 300`, `bump_on_tail` `T = 200`,
    all 17 succeeding on Julia 1.13.4, ParticleRemapping 0.1.0, VlasovMethods 0.5.1).
    `KNOWN_ISSUES.md` records K76 (subnormal `L` underflow of `Δx` in `PeriodicGrid`) and K77
    (omitted moment-conservation assertions in the skewed Bhatia–Davis 1-ULP regression tests of
    `test/standard/pic.jl`), mirrored in `docs/src/verification/known_issues.md`. Tests:
    `test/standard/pic.jl` and `test/standard/pic_run.jl`.
- Realistic long-time 1D1V Vlasov–Poisson benchmark infrastructure (kept module-qualified under
  `ParticleRemapping` with no new top-level exports):
  - Matrix-free symplecticity diagnostics (`src/common/symplectic.jl`): `symplectic_2form`
    (`O(N)` time, zero extra allocations), `matrix_free_symplecticity_defect` (seeded central
    directional finite differences without assembling a `2N × 2N` matrix, returning `NaN` on
    non-finite evaluations), and `remap_symplecticity_defects` separating open-loop
    frozen-parameter symplecticity from closed-loop state-dependent symplecticity using
    weight-scaled canonical tangent pairs.
  - Realistic benchmark cases, triggers, and 9-method factory (`src/standard/realistic_pic.jl`):
    `RealisticPICCase`, `realistic_pic_case` for `:two_stream`, `:nonlinear_landau`,
    `:linear_landau`, and `:bump_on_tail` on `[0, L) × [−V, V]` with quiet-start
    stratified-jittered weighted markers (`stratified_weighted_markers`, normalised to
    midpoint-quadrature mass `M₀`), `AbstractRemapTrigger` (`FixedCadenceTrigger`,
    `AdaptiveDistortionTrigger`, `should_remap`), `REALISTIC_PIC_METHODS` (9 keys including
    `:projection_charge` and `:nonseparable_charge` with `ChargeConservingReweighting(L, nx)`
    inside `ShiftedRemap`), and `realistic_pic_method` with `N`-scaled `MomentMergeSplit`
    `max_per_cell = max(2, ceil(Int, 2.5 * N / (nx * 16)))`.
  - Extension runners (`ext/ParticleRemappingVlasovMethodsExt/realistic_long_run.jl`):
    `run_realistic_pic` recording `Float32` phase-space histograms, electric fields, conservation
    histories and thermal-scaled relative momentum errors, sampling health (`n_eff`,
    `empty_cell_frac`, `cell_rstd`, `outside_count`, `max_v`), Fourier `mode_spectrum`,
    per-remap energy/symplecticity diagnostics, cumulative symplecticity tracking across remaps,
    and clean `:timeout` / `:failure` partial-history returns; and `run_continuum_reference`
    supporting `:grid_arakawa` on `VlasovMethods 0.5.1+` and `:spline_galerkin` conditionally
    when `GalerkinMidpoint` is defined. Tests: `test/common/symplectic.jl`,
    `test/standard/pic.jl`, and `test/standard/pic_run.jl`.
- Decoupled HDF5 simulation driver and I/O layer for the realistic long-time PIC benchmarks:
  - `scripts/long_pic/io.jl`: atomic HDF5 persistence (`save_long_pic_hdf5`,
    `load_long_pic_hdf5`) storing `Float32` phase-space histograms `f`, electric fields `E`,
    conservation and symplecticity histories, sampling health, Fourier `mode_spectrum`,
    optional continuum `casimir_l2`/`entropy_boltzmann` histories, concrete empty remap
    arrays (`Int[]`/`Float64[]`), and HDF5-safe scalar metadata attributes, plus
    `metrics_row` and `write_metrics_csv`.
  - `scripts/long_pic/simulate.jl`: strict CLI driver (`parse_simulate_args`,
    `run_simulation_plan`, `main`, guarded by `abspath(PROGRAM_FILE) == @__FILE__`) across
    cases, tiers (`A`: `N = 2500` with all 9 methods; `B`: `N = 50_625` with 4 methods),
    triggers (`fixed`, `adaptive`, `both`), continuum reference solvers (auto-selecting
    `:spline_galerkin` when `isdefined(VlasovMethods, :GalerkinMidpoint)` and falling back
    to `:grid_arakawa`), and a fast `--smoke` configuration (`N = 100`, `nx = 8`,
    `nv_ref = 32`, `tfinal = 1.0`, `save_dt = 0.25`) with round-trip HDF5 verification,
    per-run `metrics.csv` updates, explicit `flush(stdout)`, and continuation across method
    failures or wall-time timeouts.
  - `scripts/Project.toml`: adds `HDF5` (`compat = "0.17"`), `Dates` (`compat = "1"`), and
    `Statistics` (`compat = "1"`).
- Headless `CairoMakie` animation and static diagnostic plotting suite for the realistic
  long-time PIC benchmarks:
  - `scripts/long_pic/animate.jl`: renders individual three-panel MP4 animations
    (`<method>.mp4` and `reference_<solver>.mp4`) showing the phase-space distribution
    `f(x, v, t)` on shared `[NEGATIVE_CLIP_EPS, fmax]` (`-1e-10` to `fmax`, `:viridis` with
    crimson `lowclip`), `log10` relative mass/momentum/energy errors with remap ticks and
    moving cursor, and `log10` symplecticity diagnostic (cumulative composite trace plus
    per-remap open-loop and closed-loop markers), plus a multi-panel `overview.mp4` grid
    comparing all loaded remapping methods with `none` and the continuum reference while
    holding the final frame with a status badge for failed or timed-out runs. Includes
    strict CLI parsing (`parse_animate_args`), `TRACE_FLOOR = 1e-16` clamping with
    `(1e-16, 1.0)` fallback limits on all-`NaN` traces, and `abspath(PROGRAM_FILE) == @__FILE__`
    entry guard.
  - `scripts/long_pic/plot_summary.jl`: writes individual static diagnostic dashboards
    (`individual/<method>_diagnostics.{png,pdf}` and
    `individual/reference_<solver>_diagnostics.{png,pdf}`), four overview static figures
    (`overview_{conservation,symplecticity,physics,sampling}.{png,pdf}`) comparing all loaded
    remapping methods against `none` and the continuum reference (including relative `L²`
    electric-field error on shared `x_eval`, analytic `exp(2γt)` slope on `energy_pot`, and
    recurrence time `T_rec = 2π / (k_wave * dv_ref)` from the continuum reference `v_eval`),
    and cross-trigger comparison figures (`<tier>_trigger_comparison.{png,pdf}`) when both
    `fixed` and `adaptive` HDF5 runs exist, with strict CLI validation (`parse_plot_args`)
    and failure-safe rendering up to the last finite frame.
- Particle-scatter phase-space trajectories and symplecticity diagnostic visibility improvements
  for the realistic long-time PIC benchmarks:
  - `ParticleRemapping.run_realistic_pic` gains an optional `save_particles::Bool = false`
    keyword recording per-frame `Float32` particle coordinates and weights
    (`particles_x`, `particles_v`, `particles_w`, with `NaN32` padding if marker counts vary);
    `scripts/long_pic/io.jl` persists them with deflate compression (`compress = 3`) while
    staying backward-compatible (`has_particles = false`) with existing HDF5 files; and
    `scripts/long_pic/simulate.jl` adds `--save-particles` (default) / `--no-particles`.
  - `scripts/long_pic/animate.jl` adds `--mode projection|particles|both` (default `"both"`),
    `particle_density_color`, `render_single_particle_animation` (`<method>_particles.mp4`),
    and `render_overview_particle_animation` (`overview_particles.mp4`) coloring PIC markers
    by `f_a = w_a N / (2 L V)` on the shared `:viridis` scale over a dark `:viridis`-zero
    background alongside the existing histogram-projection animations.
  - Both `scripts/long_pic/animate.jl` and `scripts/long_pic/plot_summary.jl` add 0.5 decades
    of lower padding in `log_ylimits` (keeping integer-decade ticks starting at `10⁻¹⁶`),
    dotted `TRACE_FLOOR` (`10⁻¹⁶`) reference lines, explicit continuum (`N/A`) and zero-remap
    annotations, distinct outlined open-loop circles over filled closed-loop diamonds, and
    early-termination `×` markers in overview animation diagnostic cells. Tests:
    `test/standard/pic_run.jl`.
- Conservative finite-element particle projection reference (`ConservativeFEProjection`, key
  `:fe_projection`) and restructured `Comparison and open questions` manual section:
  - Added and exported `ConservativeFEProjection` (`src/standard/reference.jl`) implementing
    weak-equality projection between particle and tensor-product continuous Lagrange `Q_p`
    (`order = 2` default) finite-element bases with Kronecker-factored thin-QR minimum-norm
    resampling (`w̄ = M̄_p⁺ M_p w`), following Pusztay, Knepley & Adams (2022) and Adams, Finn,
    Knepley & Pusztay (2026); wired `:fe_projection` into `REALISTIC_PIC_METHODS`,
    `realistic_pic_method`, `scripts/long_pic/{io.jl,simulate.jl,animate.jl,plot_summary.jl}`,
    and signed-weight-safe tangent scaling in `src/common/symplectic.jl` and
    `ext/ParticleRemappingVlasovMethodsExt/realistic_long_run.jl`.
  - Restructured `"Comparison and open questions"` in `docs/make.jl` into a three-page section:
    *Previous methods* (`docs/src/comparison/previous_methods.md`, detailing `GridResample`,
    `ConservativeFEProjection`, and `MomentMergeSplit` with verified references in
    `docs/src/refs.bib`), *Comparison* (`docs/src/comparison.md`), and *Open questions*
    (`docs/src/comparison/open_questions.md`), added *Diagnostics*
    (`docs/src/verification/diagnostics.md`, placed after *Overview and findings* under
    `"Verification"`, detailing all symplecticity, conservation, sampling, and physics
    diagnostics), and documented `ConservativeFEProjection` in `docs/src/library.md`. Tests:
    `test/standard/reference.jl`, `test/standard/pic.jl`, `test/standard/pic_run.jl`,
    `test/verification/closing_docs.jl`, `test/verification/notes_sync.jl`.
- Overview animations (`scripts/long_pic/animate.jl`) now plot relative mass error
  (`|ΔM / M₀|`) and relative momentum error (`|ΔP / P_scale|`) alongside relative energy error
  and cumulative symplectic defect in every diagnostic cell, with matching horizontal legend
  entries, shared log-axis limits, and early-termination markers.

### Fixed

- The closed-form check of `kernel_density_ratio` in `test/sliced/reweighting.jl` failed on the
  nightly build 1.15.0-DEV.1155 with relative differences of 9.4 and 11.5 eps against its bound of
  8 eps. The function's value is the same on 1.13.4 and on the nightly build; the nightly `cos`
  rounds `cos(0.7 / s)` at `Lx = 4` one ulp lower (correctly rounded: 0.49 ulp from the exact
  value, against 0.51 ulp on 1.13.4), and the factor `s² / hx² = 18` of the kernel exponent turns
  one ulp of `cos` into 9 eps of the reference. The check now takes the first-order rounding bound
  of both computations, `(s² / hx² (14 + 4 / s) + 15E + 9) eps / 2` with `E` the kernel exponent,
  at most 188.4 eps here; `scripts/sliced/kernel_ratio_error_bound.jl` compares both errors with it
  against a BigFloat value.
- The rejection of 2D-2V markers in `test/redistribution/method.jl` builds its markers from fixed
  matrices instead of unseeded `rand` draws, as the test layout check of the shared pre-commit
  hook requires.
- The kick–drift and the non-separable parametrisation of the projection evaluate to `NaN` for
  markers of equal weight: the spline basis in `ln w` had the spacing zero. It now spans
  `[ln w, ln w + 1]`, and the stages are the same map for every marker, as they must be.
- `charge_reweight`, the Newton iteration of the charge-conserving reweighting, no longer stalls
  short of its tolerance. Near the solution the decrease of Φ in a Newton step (about 1e-25 against
  Φ ≈ 6) is far below the rounding error of Φ (one ulp, 8.9e-16), so whether the Armijo test
  accepted the full step depended on how the sum rounded. Where Φ rounded up, the line search
  halved the step to 1e-12 and the iteration stopped after 50 iterations at a residual near 1e-10
  (`converged = false`, and `remap` of a `ChargeConservingReweighting` threw "no positive weights
  reproduce the reference grid charge"). This happened on Linux with Julia 1.13 in the example of
  the manual page on the charge-conserving reweighting and with Julia 1.14 in
  `test/projection/charge.jl`. The line search now evaluates the change of Φ along the step,
  `Σ w (exp(s Aᵀδ) − 1) − s δᵀρ` with `expm1`, instead of the difference of two values of Φ, so
  its rounding error stays below the decrease of the step. Each of 20 starts within 1e-11 of the
  grid charge converges in one step (`test/projection/charge.jl`); before the fix one of them
  stopped after 50 iterations and one took 29.
- The Schur step of the gauge rezoning (`solver = :schur`) takes the minimum-norm solution of the
  Jacobi-equilibrated Schur system, `pinv(D⁻¹ S D⁻¹; rtol = 1e-10)` with `D = diag(G |H|⁻¹ Gᵀ)^½`
  (which is `diag(S)^½` when every `H_a > 0`), so that its truncation does not depend on the
  units of a constraint, in place of a dense LU solve, whose outcome on a Schur matrix that is
  singular to round-off depended on the platform: on `wave_case(; N = 144, T = 0)` at seed 0 the
  constraint matrix has rank 24 of 32, and the remap threw `SingularException` on CI's ubuntu
  runners with Julia 1 and pre and passed elsewhere (K35). A remap whose constraint
  matrix is rank-deficient and whose nodes are all reached now passes; the fast subset of the
  benchmark pins the class `:pass` of that row. Two refusals throw an `ArgumentError`:
  `gauge_newton` refuses a constraint whose scale is exactly zero, as at a node of the grid that
  no marker with a non-zero `w |v|^k` reaches, before its first iteration: its scaled residual
  is `0/0`, and Newton's stop test never holds there; and `gauge_newton_step` refuses a Schur
  matrix with a non-finite entry, which the pseudo-inverse alone does not refuse. The test of the
  eight-marker example bounds its Schur–KKT difference by `8 eps κ(S) max(1, max |α|)` in place
  of `8 eps`.
- The gauge rezoning refuses every constraint whose scale `M_i^(k)[w, |v|]` is not positive and
  finite, on the plain path and with a finite `V_box`, with an `ArgumentError` that names the
  constraint `(k, i)` and says whether its scale is zero, negative or not finite. The guard
  refused only an exact zero, so a negative scale, at a node where negative weights dominate, and
  a NaN scale, from a NaN in the markers, reached Newton's method: the scaled residual
  `|c| / scale` was then negative or NaN, a negative residual passed the stop test `residual < tol`
  (a start that violated only the constraints of such a node recorded the residual 0), and
  `remap` returned without an error. A negative weight whose node moments stay positive still
  remaps.
- `projection_target_weights` and `projection_targets` now produce consistent target weights
  `w*_k ∝ f(x*_k, v*_k) / g*_h(x*_k / L, v*_k / V)` whenever `target_exponent > 0`, removing the
  `f^{1 + a}` moment bias that occurred when non-uniform target marker densities `g*_h ∝ f_h^a`
  were paired with `w*_k ∝ f(x*_k, v*_k)`. `projection_target_weights` gains an optional
  `target = nothing` keyword (keeping `target = nothing` and `target_exponent == 0` unchanged)
  with guards on target shape (`DimensionMismatch`), finite non-negative target nodes
  (`ArgumentError`), finite positive hat-interpolated `g*_h` at every target point (`DomainError`),
  and finite positive total of the unnormalised target weights (`DomainError`). The `wave_example`
  overview numbers (`docs/src/projection/index.md`, `scripts/projection/example.jl`,
  `test/projection/example.jl`) update to `F / F_0 = 0.0596`, `ΔK = 0.0742` and
  `max |v| = 2.37`; `test/standard/results.jl` compares all 22 fast-subset rows against the
  2026-12-04 committed summary. `KNOWN_ISSUES.md` records K53 and K54 (unguarded axes,
  length mismatch, mixed-sign `fval`, or non-finite inputs, and extreme-scale normalisation
  overflow/underflow in `projection_target_weights`). Tests: `test/projection/targets.jl`,
  `test/projection/example.jl`, `test/standard/results.jl`.
- `cotangent_lift_modes` now uses the repulsive sign
  `Ψ_k(q, p) = N⁻¹ Σ_{a,b} (p_a − p_b) sin(k (q_a − q_b))` corresponding to the even repulsive
  pairwise kernel `ψ_k(Δq) = k⁻¹ cos(k Δq)` (`−∇ψ_k(Δq) = sin(k Δq)`), so `variational_closed_loop`
  separates nearby markers when `θ_{0,k} > 0` instead of attracting them. Its docstring states the
  even-kernel hypothesis explicitly, its accumulator promotes integer inputs via `float` and keeps
  generic precision (`Float32`, `BigFloat`, `ForwardDiff.Dual`), and entry guards throw
  `DimensionMismatch` on `length(q) != length(p)` and `ArgumentError` on empty inputs, `M < 0`,
  or non-1-based indexing. The manual page `docs/src/redistribution/closedloop.md` updates the sign
  and even-kernel statement, and both `docs/src/redistribution/closedloop.md` and
  `docs/src/verification/redistribution.md` update the measured variational-closure values
  (`‖DΘ‖ = 1.01`, exact defect `6.4 ⋅ 10⁻¹⁶`, FD defect `2.4 ⋅ 10⁻¹⁰`). `KNOWN_ISSUES.md` records
  K67–K72 (narrow-type mixed-precision/integer differences, extreme-scale overflow/underflow and
  unguarded non-finite/self-pair handling in `cotangent_lift_modes`, return-type inference of
  `variational_closed_loop`, unseeded `rand` in `test/redistribution/method.jl`, and the untested
  `(q, Float32.(p))` mixed-precision order in `test/redistribution/closedloop.jl`). Tests:
  `test/redistribution/closedloop.jl`.
- `scripts/sliced/long_time_experiment.jl` now computes the final anchor-excursion column from
  `ex.after.x` rather than `ex.info.q̄`, labels the table headers `|x̂-a|` and `|x̄-a|`, guards its
  script entry point with `abspath(PROGRAM_FILE) == @__FILE__` so tests can load `output_excursion`
  and `row` directly, reports the actual unsqueezed output excursion `0.361` instead of the skipped
  squeeze's `3.462` (`3.46` in the manual table) on the `no squeeze (control)` row, and asserts
  this invariant in its `@testset`. `docs/src/sliced/long-time.md` updates the
  `no squeeze (control)` row and column note accordingly. Tests:
  `test/sliced/experiments_long_time.jl`.

### Changed

- **Standardised ExplicitImports quality checks in `test/quality/explicit_imports.jl`.** Replaced
  standalone `check_*` calls with `test_explicit_imports(ParticleRemapping; ...)` (enabling all
  seven checks including public import and qualified-access checks with owner-annotated ignore
  tuples) and added `test_explicit_imports` coverage for `ParticleRemappingVlasovMethodsExt`
  (`ParticleRemappingMakieExt` is documented as skipped because `Makie` is not in
  `test/Project.toml`). Tests only: no source file changes.
- **Test allocation checks take the minimum of five warm readings through `min_allocated`.**
  `test/helpers/allocations.jl` defines `min_allocated([n = 5,] f, args...; kw...)`, and
  `test/common/symplectic.jl` routes all three allocation assertions through it (keeping the two
  zero-allocation checks under the existing `check_bounds != 1` guard) alongside unit tests for
  the helper. Tests only: no source file changes.
- Every figure and animation follows the common style. The figure files of the
  spline-projection redistribution are named `redistribution-*`; the slice-coloured stages of the
  sliced map are `sliced-slices.{pdf,mp4}`, and `sliced-stages.{pdf,mp4}` are its S2 and A1.
- The numerical examples of the gauge rezoning and of the canonical transport move to the page
  *Numerical experiments* of their chapter; the properties table of *Combining the two
  constructions* moves to the new limitations page.
- The manual has one structure per chapter: an overview with the algorithm step by step in SVG
  figures and an animation, the pages of the construction, an *Algorithm* page, *Numerical
  experiments* with the standard experiments, the additional experiments (with a page *Hole
  filling* where the construction has a hole experiment), and the limitations. The chapters run
  projection, spline-projection redistribution, gauge rezoning and canonical transport, sliced
  redistribution; *Figures and animations* follows *Library*. The page *Standard experiments*
  closes the foundations, and the comparison gives the results of all constructions side by side.
  Headings are no questions: *Symplectic redistribution*, *Constructions that fail*, and others.
  The numerical examples of the gauge rezoning and the canonical transport are now on the page
  *Clustered markers and a separable density*, and *Combining the two constructions* is a section
  of the *Algorithm* page.
- The manual is built with DocumenterVitepress instead of Documenter's HTML writer, in the style
  of the VitePress tutorial on the Kolmogorov n-width: its colours, content width, code themes,
  local search and outline. `docs/make.jl` builds the site into one directory for each deploy
  base: `docs/build/1` for a local build, a push to `main` or a pull request, and `docs/build/1`,
  `docs/build/2`, … for the aliases of a release tag; the animations are embedded as
  `./<name>.mp4`, so that VitePress bundles them with their page.
- The Documentation workflow publishes the manual to the `gh-pages` branch:
  `docs/make.jl` ends in `DocumenterVitepress.deploydocs`, and the deploy decision comes from the
  CI environment. A push to `main` publishes `dev`, a release tag publishes `stable` and the
  version aliases, and a pull request publishes a preview under `previews/PR<n>`. A local build
  deploys nothing.
- The evidence of K2, K3 and K4 is re-measured by `scripts/redistribution/failure_cases.jl` on
  the same machine and code: K3 returns after 44 s instead of 46 s (timing noise), with the
  momentum change 0.165.
- The package depends on GeometricSolvers (`0.1` from the General registry, closing K15 of
  `KNOWN_ISSUES.md`). The Julia floor rises from 1.12 to 1.13, the floor of GeometricSolvers, and
  the ForwardDiff floor from 1 to 1.4, the floor that GeometricSolvers needs. Under registered
  `GeometricSolvers 0.1.0` (which keeps a step leaving a stationary point whenever it lowers
  `‖F‖`), the `control A` fit at `x_h = π` from `θ = 0` leaves the saddle and ends on `MAXITERS`
  (`1.58`, `0.90`, `0.694`, charge residual `4.9e-2`, disk `1.59`, fill `0.55`, `dlnw = 0.107`);
  `test/projection/experiments/hole_filling.jl`, `scripts/projection/hole_filling.jl`, and
  `docs/src/projection/holes.md` are updated to match. The `weight_dependent` fit at `x_h = π`
  does not stay on the saddle on Julia 1.13.4 with these dependencies: it leaves it in some CI
  jobs and under `Downgrade`, and ends there in others (K17).
- The hole-filling experiment records both outcomes of the `weight_dependent` fit from `θ = 0` at
  `x_h = π`. With GeometricSolvers 0.1.0 and 0.1.1 on Julia 1.13.4 the fit leaves the saddle in
  some runs and ends on `MAXITERS` with the hole filled (CI runs 46667238974 and 46826643193:
  empty disk 1.41 and 1.42, fill 0.94 and 1.05, objective 0.317 and 0.330), and it ends on the
  saddle in others (the job "Julia min" of run 46667238974, and Julia 1.14.0-beta2). The row
  "weight-dependent" at `x_h = π` of the tables of the manual page *Hole filling*, of the test and
  of `scripts/projection/hole_filling.jl` now gives the escape, each number as the range over
  both GeometricSolvers versions (empty disk 1.40–1.42, fill 0.93–1.06, objective 0.317–0.330),
  and the saddle numbers stay in a new row "at the saddle" of the manual and in the constant
  `SADDLE` of the test and the script. The row of control A at `x_h = π` is
  quoted as the range over Linux and macOS: with GeometricSolvers 0.1.1 on Julia 1.13.4 its fit
  ends on `MAXITERS` at 1.58, 0.90, 0.694 on Linux and at 1.65, 0.82, 0.704 on macOS (aarch64),
  so the row gives 1.57–1.65, 0.81–0.90, 0.694–0.704, and after the charge-conserving
  reweighting 4.3e-2–4.9e-2, 1.58–1.68, 0.55 and 0.095–0.108. The test and the script accept
  `MAXITERS` with the first row, or `SUCCESS, stationary` (on a Julia with a prerelease tag also
  `LINESEARCH_FAILED`) with the second, on every Julia (`accepted_codes`, `quoted_numbers`). The
  test checks that the fit that leaves the saddle fills the hole (empty disk below 0.9 times and
  fill above that of `θ = 0` plus 0.2), and that the fit on the saddle leaves it open (empty disk
  above 0.9 times and fill below that of `θ = 0` plus 0.1). It no longer compares the fill of the
  non-separable map with that of the weight-dependent map at `x_h = π`: with the escape the
  weight-dependent fill (0.93–1.06) is not below the non-separable one (0.93–0.94). The manual
  (*Hole filling*, *Construction*, *Properties, limitations and higher dimensions*, the
  verification page) states both outcomes, and K17 of `KNOWN_ISSUES.md` records them.
- The hole-filling experiment of the projection fits by GeometricSolvers' Gauss–Newton method with
  `DogLeg`: `hole_filling_experiment` takes `solver` (default `:gauss_newton`), `seed` for the
  start `1e-3 .* randn(Xoshiro(seed), n)` of every fit, and precomputed `targets`; each entry of
  `results` holds the `status` of its fit, and `verbose = true` prints its return code. On Linux
  the Levenberg–Marquardt fit at `x_h = π` left the saddle of the weight-dependent fit that it
  stalls at on macOS, and 9 checks of `test/projection/experiments/hole_filling.jl` failed;
  GeometricSolvers at `d41d379` returns the start point of a step that leaves a stationary point,
  with `SUCCESS` and `stationary`, so the fit from `θ = 0` ends on the saddle that way on Julia
  1.13.4, 1.14.0-beta1 and the nightly builds 1.15.0-DEV.996 and 1.15.0-DEV.1022, and with the
  targets moved by `1e-13` relative; on the nightly build 1.15.0-DEV.1003 (AMD EPYC 9V74, znver4)
  it ends at the same numbers with `LINESEARCH_FAILED`. The test and the script check the numbers
  of the saddle row on every Julia. Its return code is `SUCCESS, stationary` on a Julia without a
  prerelease tag (`isempty(VERSION.prerelease)`), and `SUCCESS, stationary` or
  `LINESEARCH_FAILED` on a Julia with one (`accepted_codes`, 1.14.0-beta1 among them); the
  stationarity ratio, below `1e-8`, is checked wherever the fit ends stationary. The tables of the
  manual page *Hole filling*, of the test and of `scripts/projection/hole_filling.jl` are restated
  from the new fit, each row with the return code of its fit. A number of a fit that does not end on the stationarity test is quoted as the
  range over the runs with the targets moved by `1e-13` relative (`Xoshiro(1:10)`) and on Julia
  1.13 and 1.14 where its digits move in a run or a run lies less than a tenth of a unit of its
  last digit from a rounding boundary; these are 14 cells of the
  two tables (at `x_h = π/2` the objective of control A, max |ln| of the weight-dependent map
  and of control B, and the fill, the objective, and the empty disk and the fill after the
  charge-conserving reweighting of control C; at `x_h = π` the empty disk, the fill and the
  empty disk after the charge-conserving reweighting of the non-separable map, and the fill,
  the objective, and the empty disk and the fill after the charge-conserving reweighting of
  control C). The test checks such a range widened on each side by its width, and prints the
  values of every fitted row; `scripts/projection/hole_filling_ranges.jl` rebuilds the 14 ranges
  from the experiment and the ten runs with the targets moved, each end rounded outward, and
  checks that each lies within its quote (14 of 14 on Julia 1.13.4 and 1.14.0-beta1). At `x_h = π/2` every fitted row changes but control B: the
  weight-dependent map gives the empty disk 1.43 and the fill 0.90 (was 1.58 and 0.94), the
  non-separable map 1.56 and 0.90 (was 1.54 and 0.94), and the weight-dependent and the
  non-separable fit end on `MAXITERS`. At `x_h = π` the saddle row, control A (which ends on the
  stationarity test as well) and control B keep their numbers (control A 1.88 and 0.47), the
  non-separable map gives the empty disk 1.51–1.52 and the fill 0.93–0.94 (was 1.50 and 0.94),
  and control C 2.04 and 0.54–0.55 (was 2.00 and 0.55). The claim that the kicks and drifts do
  not fill the hole at `x_h = π` is a property of the saddle: the manual (*Hole filling*,
  *Properties, limitations and higher dimensions*, *Construction*, the verification page) now
  says that the `±v` coupling makes the fit from `θ = 0` lead to a mirror-symmetric saddle at a
  point with `∂_x W = 0`, and that the kicks and drifts fill the hole once a seeded start breaks
  the symmetry: over the seeds 101–105 the empty disk is 1.35–1.45 and the fill 0.97–1.06 after
  the 40 iterations (row "seeded"). New rows "seeded" give control A and control B at `x_h = π`
  from the same starts, quoted as ranges over the five seeds (empty disk 1.49–1.61 and 1.51–1.98,
  fill 0.81–0.90 and 0.62–0.78); control A ends on `MAXITERS`, control B
  on the stationarity test for three seeds and on `MAXITERS` for two. The test checks the saddle
  with the return codes above and, where its fit ends stationary, the stationarity ratio below
  `1e-8`, the seeded weight-dependent fit of the seed
  101 with bounds, and control A and control B from the seed 101 within their ranges widened on
  each side by their width; the script runs the five seeds for the three variants, and runs every
  experiment again with the targets moved by `1e-13` relative. The test and the script bound the
  relative momentum change of every fit by `1e-15` (was `1e-12`), and the manual quotes it as
  below `10^{-15}`. `KNOWN_ISSUES.md`: K16 (the weight-dependent fit does not converge) and K17
  (on a prerelease Julia the saddle fit does not always end stationary; reported as
  JuliaGNI/GeometricSolvers.jl#124).
- The test of the seeded controls at `x_h = π` also compares control A and control B with the
  `θ = 0` result of the same run (the widened fill range of control B admits the 0.47 of
  `θ = 0`): the fill above that of `θ = 0` plus 0.07, the charge residual above 2 times and
  `max |ln(w′/w*)|` above 2.5 times. The empty disk is not compared (control B's 1.51–1.98 holds
  1.88). The manual states it.
- The manual page *Structural statements and target weights after a push* quotes the mass error
  of the BUG solution at the fixed rank one as below `10^{-12}` (was `1.1·10^{-13}`): the
  number is at the level of rounding, 1.1e-13 on macOS with Julia 1.13, 1.6e-13 with Julia 1.14,
  7.1e-14 to 8.0e-14 on the Linux runners of CI, and 2.6e-13 on Windows with Julia 1.13, so
  `test/projection/experiments/dlra_weights.jl` and `scripts/projection/dlra_weights.jl` check that
  bound and no longer its digits.
- Compatibility with `SimpleSplines` moves from `"0.4"` to `"0.5"` (compat-only bump; no
  behavioural change and no change to the Julia `1.12` floor).
- The README now links to the dev manual (`docs-dev` badge), lists the four modules in the
  manual's chapter order (`Projection`, `Redistribution`, `Remapping`, `SlicedRedistribution`),
  and demonstrates `NonSeparableRemap` (`Projection`) in the quick start.
- The numbers of the projection's fits with the Gauss–Newton method: the remap table of the
  target weights after a push (*Structural statements and target weights after a push*), and the
  checkerboard, the long run and the non-separable remap history with the positive density
  (*Numerical experiments* of the projection, *Comparison*). Each table gives the return code of
  its fits, and a number whose digits move with the targets moved by `1e-13` relative or between
  Julia 1.13 and 1.14 is quoted as the range over those runs. The weight in `Q_2 ∪ Q_4` of the
  checkerboard falls from 0.348 to 0.1875 (kick–drift) and from 0.393 to 0.3625
  (non-separable), and both maps leave cells empty in the long run (3–6 and 12, were 0 and 7).
  The kick–drift remap history fails at `t = 10` on Julia 1.13 and at `t = 15` on Julia 1.14
  (was `t = 15`), and the script accepts either outcome.
  `scripts/standard/standard_experiments.jl` checks the remap histories and their return codes,
  `test/standard/results.jl` the numbers of the checkerboard and the long run on the members of
  the test set that replace these tables, `test/projection/experiments/dlra_weights.jl` and
  `scripts/projection/dlra_weights.jl` the return code of each fit of the remap table.
- `algorithm_svg(:projection)` draws the steps of the kick–drift map on the 144 markers of
  `wave_example()`, the case `W(144, 5)` of the standard test set on `[0, 2π)`, instead of the
  hole problem, with the method of `case_method(:projection, ·)` (`HatProjection(16, 17)`,
  `maxit = 20`, `target_exponent = 0.25`), so that the steps show the remap of the page *One
  example, every method* and of the standard tables; the hat grid is drawn from the hats and the
  box of the example, there is no hole outline, and the velocity window `max(V, 1.1 max |v|)`
  holds every stage.
- The hole examples move out of the non-hole pages: the target-flow and hole-stage panels and the
  *Target weights after a push* section move to `docs/src/projection/holes.md`
  (`docs/src/projection/checks.md` is now *Structural statements*), and the 2D-2V
  hole-between-the-axes example moves from `docs/src/sliced/limitations.md` to
  `docs/src/sliced/holes.md`, with all links and `docs/src/figures.md` updated. The clustered
  markers (`clustered_example()`) are added as a second example on the projection overview (`K21`
  cited there and listed in `docs/src/projection/limitations.md`); `scripts/projection/example.jl`
  and `test/projection/example.jl` (group `core`) print and check every quoted number of both
  overview examples (with the clustered ranges measured over the unperturbed run, ten perturbed
  runs on Julia 1.13 and 1.14, and the x86_64 CI runners, and the test's `agrees` checking each
  quoted range widened on both sides by `max(hi - lo, quoted_unit(hi))` as in
  `test/projection/experiments/hole_filling.jl`). `plot_lumped_projection` and `plot_target_flow`
  (docstrings and `ParticleRemappingMakieExt`) draw the hole outline only where `problem` has a
  `hole` field, and they and `moser_flow_history` read the markers from `problem.markers`.
- The main example of the projection chapter is `wave_example()`, the case `W(144, 5)` of the
  standard test set on `[0, 2π)`, instead of the hole problem, remapped by the method of the
  algorithm steps (the kick–drift map on `HatProjection(16, 17)`, `maxit = 20`, the exact density
  and `target_exponent = 0.25`): the fit ends `MAXITERS` at `F/F0 = 0.0718`, and no marker leaves
  `|v| ≤ 3`. The construction page (at the default exponent), the algorithm page, the steps of the
  non-separable page, the home page, the README and `scripts/projection/make_figures.jl` run
  `wave_example()` on `HatProjection(16, 17)` too; the algorithm page runs the lumped projection
  with `target_exponent = 0.25` and states the `DomainError` of zero target weights at the default
  exponent. `scripts/projection/example.jl` and `test/projection/example.jl` check the quoted
  numbers; the test also reads the overview with CRLF line ends and checks that the other pages
  run `wave_example()`, and `test/projection/remap.jl` checks the examples of the manual on
  `wave_example()`. K21 keeps the clustered example only; K44 and K45 record the unchecked page
  parameters and home-remap exponent in `test/projection/{example,remap}.jl`.
- `algorithm_svg(key)` now returns `(; key, panels, player)` with JSON player data in place of the
  SMIL `animation` field; the four overview pages (`projection`, `redistribution`, `remapping`,
  `sliced`) import their generated `algorithm-<key>.json` in `<script setup>` and embed
  `<AlgorithmPlayer>` above the static panels, with `figures.md`, `library.md` and
  `verification.md` updated accordingly.
- `KickDriftRemap` and `NonSeparableRemap` take the keyword `target_exponent = 0`, and
  `projection_targets` passes it on: the density-interpolation flow moves the markers to the
  target marker density `g ∝ f_h^a` of the markers' own lumped projection, scaled to the total
  `N`, in place of the equidistribution on the box (`a = 0`, unchanged). `moser_targets` takes the
  nodal values of that density as the keyword `target`, and throws a `DomainError` where the
  denominator of the flow is not positive, which `run_case` records as a failure in place of the
  `InexactError` that ended a run. In the standard method, `case_method` and `pic_method` build the
  projection and the non-separable stages with `target_exponent = 0.25`, and `case_method` gives
  the sliced map the largest `|v|` of the case's markers as its target box `Vmax` in place of the
  box of the case: on the fast subset of `W(144)` the three constructions with the positive
  density leave no marker outside the box. The sliced map of family P keeps the box of the
  markers at `t = 0`.
- The 16 committed standard benchmark tables in `docs/src/assets/standard/` and every run date,
  failure map, class table, `T_b` table and paragraph, quoted number, and prose claim across the
  seven benchmark and experiment pages (`standard.md`, `basic.md`, `comparison.md`, and the four
  `*/experiments.md` pages) are those of the 2026-12-04 full run (Julia 1.13.4, ParticleRemapping
  0.1.0, VlasovMethods 0.5.1), with consistent target weights `w* ∝ f / g*_h` for
  `target_exponent = 0.25`, the sliced target box at the markers' largest `|v|`, and the
  minimum-norm Schur step of the gauge rezoning. On `W(144)`, seed 0 gives `T_b = 2.5, 25, 25, 25`
  on `V = 2.5, 3, 3.5, 4`, while across seeds 0 to 4 no rung qualifies for `T_b` on any velocity
  box; the table of `T_b` on `standard.md` lists every failing construction per rung, and its
  paragraph names the failing constructions for all four empty `seeds = 0:4` boxes. `basic.md`
  keeps `wave_case(; N = 144, T = 5)` (`N = 16` for `:spline`), where all five non-spline
  constructions pass at seed 0 and only the non-separable stages fail across seeds 0 to 4 (3 of 5
  seeds). The gauge rezoning's throws on W at 16 markers are the `ArgumentError` of an empty node
  of its grid. `test/standard/results.jl` compares all 22 lines of the fast subset against
  `W144/summary.csv` (the three changed constructions and the gauge rezoning at `T = 0` included),
  asserts that `docs/src/assets/standard/` holds only the 16 files of `TABLE_NAMES`, generalises
  `tb_empty_sentence` and `tb_paragraph` for all four empty `seeds = 0:4` boxes on LF and CRLF
  line ends, and checks the updated `basic.md` assertions. K35 is closed: the minimum-norm Schur
  step and the empty-node guard replace the dense solve of the singular Schur matrix that it
  recorded. K37 (the pre-exponent 33–75 seed range on `wave_case(; N = 900, T = 25)`) is closed.
- Restructured the test suite for parallel execution and fast CI: `test/runtests.jl` now runs
  through `ParallelTestRunner` (`test/Project.toml` replaces `SafeTestsets` with
  `ParallelTestRunner = "2.10"`), and `test/ci-groups.toml` splits CI into
  `groups = ["core", "quality", "slow"]` with `split = true` and `once = ["quality"]`. Moved
  `test/algorithm_figures.jl` into `slow` (restoring the 60 s `core` budget) and `quality/aqua.jl`
  and `quality/explicit_imports.jl` into `quality`. Added optional spline-resolution keywords
  (`nξ`, `nv`, `nw`, `nℓ`, `stages` on `hole_filling_experiment`; `method_kwargs` on
  `dlra_weights_experiment`, keeping defaults unchanged) and shortened
  `test/projection/experiments/hole_filling.jl` and `test/projection/experiments/dlra_weights.jl`
  to reduced-size functional tests in `core`, while full-resolution verification of every published
  table number remains in `scripts/projection/hole_filling.jl` and
  `scripts/projection/dlra_weights.jl`.
- Relaxed verbatim English prose-sentence assertions in `test/standard/results.jl` (`tb_paragraph`,
  the three `basic.md` sentence checks, the three gauge-throw sentences, verbatim `QUOTED`/
  `QUOTED_CASES` prose phrases, and the `K36` reference form on `redistribution/experiments.md`)
  to section-scoped numeric and factual checks (`section(heading)` / `extract_section`), while
  keeping every CSV table, numeric-token, rounding-boundary, `<video>`, anchor, `docs/make.jl`
  order, `FAILURE_LIMITS`, `run_case`, LF/CRLF, no-ranking, and 22-row fast-subset check strict;
  updated `committed_table_files` to ignore files under `docs/src/assets/standard/P_long/` while
  continuing to reject any other stray file.
- Rewrote the Home and Foundations manual pages (`docs/src/index.md`, `docs/src/background.md`,
  `docs/src/symplectic.md`, and `docs/src/obstructions.md`) as a graduate-level scientific
  computing tutorial while preserving all existing `@id` anchors, `@example` quick-start and
  animation blocks, and `wave_example()` / `HatProjection(16, 17)` quick-start invariants: added
  a one-page structural taxonomy table, practitioner decision guide, and corrected roadmaps to
  `index.md`; added the Vlasov–Poisson/Maxwell derivation, weak-form consistency, quantitative
  phase-mixing analysis, classical PIC remapping literature citations (`BirdsallLangdon:2004`,
  `HockneyEastwood:1988`, `Lapenta:2002`, `WangMillerColella:2011`, `Faghihi:2020`), and a
  collision-free notation glossary to `background.md`; derived the weighted-marker Lagrangian and
  Noether momentum conservation from Low's action, added a matrix-form exterior-calculus primer,
  corrected the global exactness statement on `T^d × R^d` (`H^1(T^d; R) ≅ R^d` locally-Hamiltonian
  / vanishing-flux caveat), and added a 2-marker gauge-step worked example and exercises to
  `symplectic.md`; corrected the `PairwiseSplineHamiltonian` mean-field framing, tightened the
  one-map global diffeomorphism hypothesis, corrected the Poisson-map Casimir pullback phrasing,
  qualified the coarse-graining numerical diffusion statement, corrected the canonical-transport
  construction ordinal, removed raw `test/*.jl` paths and tolerance dumps in favour of links to
  `Verification`, and added two hand-calculable worked examples (2-marker weight-dependent
  separation and explicit Maxwellian fold pair) and exercises to `obstructions.md`. Added
  `test/verification/foundations_docs.jl` under `"core"` in `test/runtests.jl`.
- Rewrote all 10 tutorial pages of the Hamiltonian particle projection chapter
  (`docs/src/projection/{index,construction,nonseparable,charge,lowrank,algorithm,experiments,checks,holes,limitations}.md`)
  and updated `docs/src/verification/projection.md` as a graduate scientific-computing tutorial
  while preserving all 29 existing `@id` anchors, the interactive `<AlgorithmPlayer>`, all 10
  `<video>` embeds, and all benchmark and example invariants: fixed the row-swapped Hessian
  relation `S (P ∇²φ_s) = J ∇²φ_s` in `nonseparable.md`; removed the minimum-image and hardcoded
  `L/32` contradiction in `construction.md` in favour of lifted differences and `method.projection`
  cell widths `ℓ_x = L / n_X`, `ℓ_v = 2V / (n_V - 1)`; distinguished cyclic-banded theoretical
  `O(N)` cost from the dense `O(n²N + n³)` solver in `charge.md`; documented default `rmin = 1`
  and first-order rank-adaptive BUG theory alongside the empirical `tol = 1e-13, rmin = 4` check
  in `lowrank.md`; distinguished standalone `ChargeConservingReweighting` throws from
  `charge_converged = false` returns, updated hole-fill retention to `0.70`–`0.82`, removed
  implemented `target_exponent` from open questions, and replaced bare `K`-codes with verification
  links in `limitations.md`; removed the spline copy-paste phrase and bare `K18` from
  `experiments.md`; fixed the false `x_h = π`-only claim and consolidated CI rounding rules,
  perturbation ranges, and the `K10`–`K45` audit ledger in `docs/src/verification/projection.md`;
  added first-principles derivations (consistent `target_exponent` weights and Maxwellian fold shift,
  Moser five-point discretisation, equal-weight B-spline fallback, Gauss–Newton QR/DogLeg trust
  region, non-separable tangent sensitivities, KL `I`-projection, BUG tangent-space ODEs, and the
  mirror-symmetric saddle at `x_h = π`), three numerically verified worked examples, and 13
  graduate exercises. Added `test/verification/projection_docs.jl` under `"core"` in
  `test/runtests.jl`.
- Rewrote the ten Spline-projection redistribution tutorial pages (`docs/src/redistribution/index.md`,
  `projection.md`, `hamiltonians.md`, `solver.md`, `closedloop.md`, `algorithm.md`, `experiments.md`,
  `setup.md`, `holes.md`, and `limitations.md`) as a graduate-level scientific computing tutorial
  and updated `docs/src/verification/redistribution.md` while preserving all 27 existing `@id`
  anchors, `<AlgorithmPlayer :player="spline" />`, all eight `<video>` embeds, and all standard
  benchmark invariants: aligned the mean-field obstruction framing in `index.md`, `hamiltonians.md`,
  and `experiments.md` with `obstructions.md` (pairwise Hamiltonians remain mean-field in `(x, p)`
  and break translation-invariant decoupling, while `(x, v)` hole filling comes from the KKT gauge
  step and stretching); derived Greville abscissae and Marsden's identity (`Marsden:1970`,
  `deBoor:2001`), relative-`L^2` KKT weighting, repulsive `+`-sign `cotangent_lift_modes`
  Fourier-moment gradients, and Cayley-transform symplecticity (`HairerLubichWanner:2006`); added
  explicit domain hypotheses (`(\bar{x}_a, \bar{v}_a) \in \Omega` in `projection.md`, bounded
  momentum box `[-p_scale, p_scale]^{Nd}` in `hamiltonians.md`), corrected the Banach contraction
  statement to the implicit-midpoint fixed-point operator `T` in the spectral norm (`opnorm`) in
  `solver.md`, added the `p_scale = 2.5 max_a max(|p_a|, |p̄_a|)` formula and `τ` factors on all
  Hessian blocks of the symplectic Euler IFT Jacobian, reconciled the 3d3v cost expressions using
  `k_H = 4` and `d^2` in `limitations.md`, expanded `algorithm.md` with full equations and all 19
  `SplineRedistribution` defaults, added four hand-verifiable worked examples and 12 chapter
  exercises, removed all bare `K`-codes and dual-relaxation research-log digits from the tutorial
  pages, and consolidated the dual-relaxation audit, the R1 `5.14e-11` (`fd4`) versus `3.9e-11`
  (`fd_jacobian(...; order = 4)`) explanation, and `K1`–`K4`, `K36`, and `K67`–`K72` pointers in
  `docs/src/verification/redistribution.md`. Added `test/verification/redistribution_docs.jl` under
  `"core"` in `test/runtests.jl`.
- Rewrote the Gauge rezoning and canonical transport chapter (`docs/src/remapping/index.md`,
  `gauge.md`, `transport.md`, `algorithm.md`, `examples.md`, `experiments.md`, `limitations.md`) as
  a graduate-level tutorial and updated `docs/src/verification/remapping.md` while preserving all
  23 `@id` anchors, both `<AlgorithmPlayer>` embeds, all 16 `<video>` tags, and all standard
  benchmark invariants: documented the Jacobi-equilibrated dense SVD pseudo-inverse
  (`pinv(D⁻¹ S D⁻¹; rtol = 1e-10)`), rank-deficient `G` handling, non-finite Schur and zero-scale
  / empty-node `ArgumentError` guards, and exact `\max(1, \max|\alpha|)\kappa(S) 8\varepsilon`
  Schur–KKT agreement factor across `gauge.md`, `algorithm.md`, and `limitations.md`; documented
  `DensityTarget` (with a runnable non-separable example) alongside `SeparableMaxwellianTarget` and
  removed the stale separable-only claims in `limitations.md`; fixed the formula typos
  `a = J_+^{-1/2}` → `a = J^{-1/2}` in `examples.md` and
  `J_\pm^f = J(X) / \sqrt{2\pi}` → `J_\pm^f = \pm J(X) / \sqrt{2\pi}` in `transport.md`; added
  explicit derivations of the `\ell^1` merit directional derivative (`NocedalWright:2006`), the
  exact `1/e` no-fold weight threshold (`Corless:1996`), and the `d`-dimensional spherical volume
  Jacobian; added verified citations (`Low:1958`, `Kraus:2017gempic`, `HairerLubichWanner:2006`,
  `NocedalWright:2006`, `Corless:1996`) and six graduate exercises; qualified the worst-case
  `O(N \log N)` sort cost and removed the outdated `"A dynamical test"` open question in
  `limitations.md`; removed bare `K`-codes and raw `test/*.jl` paths from tutorial pages and
  documented `K9`, `K41`, `K42`, `DensityTarget` tests, and `:kkt`/`:schur` solver benchmarks in
  `docs/src/verification/remapping.md`. Added `test/verification/remapping_docs.jl` under `"core"`
  in `test/runtests.jl`.
- Rewrote the nine Sliced redistribution tutorial pages (`docs/src/sliced/{index,structure,algorithm,experiments,suites,long-time,holes,failures,limitations}.md`)
  as a graduate-level scientific computing tutorial and updated `docs/src/verification/sliced.md`,
  preserving all 41 existing `@id` anchors, `<AlgorithmPlayer :player="sliced" />`, all 16 `<video>`
  embeds, and all standard-benchmark invariants: framed sliced quantile cotangent lifts in
  Knothe–Rosenblatt / Brenier optimal-transport context (`Rosenblatt:1952`, `Knothe:1957`,
  `Brenier:1991`, `Villani:2009`); reconciled the 6-panel walkthrough numbering with the 4
  algebraic stages and defined "slot" before first use (`index.md`, `algorithm.md`); added
  first-principles derivations of `S(u)` (1D quantile OT, hyperbolic mollification, and ANOVA
  decomposition `E_0 ⊕ E_1 ⊕ E_2`), `\kappa_b` (`\kappa^2 + \rho\kappa - 1 = 0`), and the
  weight-squeeze matrix `M` with canonical duality `M^{-\top}`, added the strict-ordering hypothesis
  in the quantile limit, stated smoothness/domain/flow-existence hypotheses without undefined `W`
  in the composition-defect proposition, and added five graduate exercises (`structure.md`);
  documented the `(1 - 1/n_x)` spacing factor for `\varepsilon_p` and added a 4-marker
  hand-verifiable worked example verified against `SlicedRedistribution` (`algorithm.md`);
  disclosed the `Vmax = 2.25` switch in `standard_remap_history(:sliced)` versus
  `case_method(:sliced, long)` (`experiments.md`); clarified the `\ell^2` operator-norm bound versus
  coordinatewise `\ell^\infty` excursions (`holes.md`, `failures.md`, `limitations.md`), the
  non-periodic Euclidean `\mathbb{R}^N` action of the lifts and squeeze (`index.md`,
  `algorithm.md`, `structure.md`, `limitations.md`), the exact non-uniform checkerboard probe setups
  and strictly positive Gaussian KDE underflow behaviour (`failures.md`), and canonical `\omega` on
  `(x, p)` versus presymplectic `\omega_N` on `(x, v, w)` (`limitations.md`); removed all bare
  `K`-codes and raw `test/*.jl` paths from the tutorial pages and consolidated standard/PIC test
  cross-references and tracked `SlicedRedistribution` known issues (`K5`–`K7`, `K27`, `K46`,
  `K56`–`K57`, `K61`–`K65`) in `docs/src/verification/sliced.md` linking
  `@ref verification-known-issues`. Added `test/verification/sliced_docs.jl` under `"core"` in
  `test/runtests.jl`.
- Rewrote the closing and cross-cutting documentation pages (`docs/src/standard.md`,
  `docs/src/basic.md`, `docs/src/comparison.md`, `docs/src/verification.md`, and
  `docs/src/figures.md`) as a graduate tutorial while preserving all existing `@id` anchors,
  `<video>` embeds, `docs/make.jl` navigation invariants, and standard benchmark tables:
  added physics intuition for two-wave resonance overlap, two-stream, bump-on-tail, and nonlinear
  Landau damping (`P3`, `landau_damping_case`), a plain-language failure-map reading guide, and
  the 17-run long-time self-consistent PIC baseline (`docs/src/assets/standard/P_long/summary.csv`,
  `MomentMergeSplit`, `run_long_pic`, `LONG_PIC_METHODS`, `long_pic_method`) in `standard.md`
  while removing research-plan TODO prose and bare `K2`; added per-method visual and quantitative
  interpretation in `basic.md` and moved detailed quoting/rounding-boundary bookkeeping to
  `verification.md` (`@id verification-quoting-rule`); removed the contradicted bump-on-tail open
  question and all bare `K`-codes from `comparison.md`, derived the Maxwellian fold shift
  `|v| = v_th / sqrt(1 - a)` under consistent weights `w* ∝ f / g* ∝ f^(1 - a)`, attributed the
  `0.20`–`0.34 s` vs `0.004`–`0.007 s` timings to `scripts/projection/hole_filling.jl` (`nL = 48`,
  `N = 2280`, 50-iteration cap), and integrated the long-time PIC comparison; updated `verification.md` with
  exact test-file counts (`core = 58`, `quality = 2`, `slow = 6`, `total = 66`), chapter order
  matching `docs/make.jl` including `Known issues`, the exact Schur–KKT agreement factor
  `max(1, max|α|) κ(S) 8ε`, `scripts/check_notes_sync.jl`, all `test/verification/*.jl` files,
  and `scripts/standard/long_time_pic.jl`; fixed `figures.md` by including `X2` in Inventory prose
  (closing `K52` in `KNOWN_ISSUES.md` and `docs/src/verification/known_issues.md`), adding
  `redistribution-step.mp4`, correcting the four Projection `.mp4` filenames, linking
  `plot_gauge_orbits` to `@ref kernel-gauge`, labelling `standard-long-run.mp4` as kind `E`,
  completing figure/widget inventory omissions (`index.md`, `background.md`, `standard.md`,
  `G1`/`G2`, `X1`, and `plot_implicit_weight_fold`), citing `Wong:2011`, and removing bare
  `K`-codes; updated `K55` to `docs/src/background.md:165-166` in both `KNOWN_ISSUES.md` and
  `docs/src/verification/known_issues.md`. Added `test/verification/closing_docs.jl` under
  `"core"` in `test/runtests.jl`.
- Compatibility with `SimpleSplines` widens from `"0.5"` to `"0.5, 0.6"` (compat-only bump; no
  behavioural change and no change to the Julia `1.13` floor): core `ParticleRemapping` and `docs/`
  resolve `SimpleSplines 0.6`, while `test/` and `scripts/` keep resolving alongside
  `VlasovMethods 0.5.1` (`SimpleSplines = "0.4, 0.5"`). All other `[compat]` bounds across
  `Project.toml`, `test/Project.toml`, `scripts/Project.toml`, and `docs/Project.toml` already
  admit the latest registered releases.
- Realistic long-time PIC harness and solver performance/stability improvements:
  - `split_quantile_ot_lift` (`src/sliced/lift.jl`) now exploits the block-diagonal plus rank-one
    structure of `∇²S` via per-slice Cholesky/LU solves and the exact Sherman–Morrison shift
    (`O(Σ n_b³)` instead of `O(N³)`, closing `K7`); `kernel_density_ratio` uses precomputed
    `sincos` in 1D.
  - `kick_drift_map` (`src/projection/parametrisation.jl`) dispatches on `Val(par.variant)` with
    concrete return types (closing `K20`), and `_residual_jacobian` for `KickDriftParametrisation`
    uses exact analytic stage sensitivities (`d2bspline3`) instead of dense `ForwardDiff.jacobian`.
  - `moser_targets`, `projection_targets`, `projection_target_weights`, `KickDriftRemap`, and
    `NonSeparableRemap` add opt-in `moser_floor = 0` (`density_floor = 0`) and `clamp_box = false`
    options (enabled in `realistic_pic_method`, where `:projection`/`:projection_charge` also scale
    their basis to `nξ = 12, nv = 14, nw = 6` and `:nonseparable`/`:nonseparable_charge` use
    `maxit = 10`) to prevent zero-denominator `DomainError` crashes on repeated remaps.
  - `run_realistic_pic` checks `wall_time_limit` against solver time (`time_push + time_remap`)
    rather than diagnostic FD time, adds `symp_every = 1` (`--symp-every`, `--symp-pairs`,
    `--no-cum-symp` in `scripts/long_pic/simulate.jl`), uses the exact identity canonical Jacobian
    for `GaugeRezoning` in `_advance_cumulative_symp!`, and raises the `P_scale` threshold from
    `1e-6` to `1e-2` so zero-momentum jittered cases normalise by `M₀ v_th`.
- Velocity-box containment, convex moment-conserving gauge projection, and 4th-order `M₄'` grid
  remeshing for realistic long-time PIC benchmarks:
  - `GaugeRezoning` (`src/remapping/gauge.jl`) adds a `QRIteration` SVD fallback on
    `LAPACKException` in `gauge_newton_step` and opt-in velocity-box barrier parameters
    (`V_box = nothing`, `barrier = 1e-5`, `μ_up_cap = 1.0`, `μ_dn_cap = 3.0`), preserving the
    diagonal Hessian and exact closed-loop symplecticity while eliminating tail blow-up and
    adaptive SVD failures (`V_box = case.V` in `realistic_pic_method(:gauge, case)`).
  - Added `gauge_moment_project` (`src/remapping/gauge.jl`) and `GaugeProjectedRemap`
    (`src/standard/realistic_pic.jl`), projecting redistributed markers onto the pre-remap grid
    charge and global kinetic energy via a convex KL-entropy gauge step in weight space with
    `W_a > |P_a| / (m V_box)` (exact momentum, mass, grid charge, kinetic energy, open-loop
    symplecticity, and velocity-box containment).
  - Added opt-in `state_anchors` and `quantile_momentum_targets` on `SlicedQuantileRemap`
    (`src/sliced/map.jl`) and opt-in `energy_weight` on `fit_remap_parameters`, `KickDriftRemap`,
    and `NonSeparableRemap` (`src/projection/fit.jl`, `src/projection/remap.jl`), enabled with
    `GaugeProjectedRemap` in `realistic_pic_method`; replaced allocating `_φterms` and per-marker
    `ForwardDiff.jacobian` in `nonseparable_map` (`src/projection/parametrisation.jl`) with
    zero-allocation B-spline slope/Hessian loops and scalar `2 × 2` linear algebra (3.3× faster
    `NonSeparableRemap` at `N = 2500`).
  - Added `M4PrimeGridResample` (`:grid_m4prime` in `REALISTIC_PIC_METHODS`,
    `src/standard/reference.jl`) implementing Monaghan (1985) / Cottet–Koumoutsakos (2000)
    4th-order moment-preserving grid remeshing, and synced `scripts/long_pic/io.jl` `P_scale`
    threshold to `1e-2`.
  - Updated Tier B long-time PIC benchmarks (`scripts/long_pic/{simulate,animate,plot_summary}.jl`):
    `TIER_B_METHODS` runs `(:none, :gauge, :sliced, :projection, :grid_m4prime, :fe_projection,
    :moment_merge_split)` with a `600 s` default per-run solver timeout (`300 s` for Tier A),
    Tier B overview animations (`overview.mp4` and `overview_particles.mp4`) render as a 2-row
    by 4-column grid (row 1: `none`, `gauge`, `sliced`, `projection`; row 2: Galerkin reference,
    `grid_m4prime`, `fe_projection`, `moment_merge_split`), `plot_summary.jl` registers
    `"grid_m4prime"`, and both scripts cap `log10` diagnostic traces at `TRACE_CEIL = 1e12` so
    large cumulative closed-loop defects do not overflow CairoMakie `Float32` axis limits.
- Long-time PIC benchmark finding fixes and diagnostics (`K78`):
  - `_closed_loop_canonical_map` (`src/common/symplectic.jl`) and `_tangent_step_scale`
    (`ext/ParticleRemappingVlasovMethodsExt/realistic_long_run.jl`) now keep finite velocities
    for zero-weight markers (`w_a == 0`) instead of forming `0 / 0 = NaN` or `Inf`, preventing
    `M4PrimeGridResample` cumulative symplecticity traces from turning `NaN` once empty lattice
    cells receive zero weight.
  - Added `ParticleRemapping.adaptive_distortion_trigger(N; poisson_factor = 1.1, ...)`
    (`src/standard/realistic_pic.jl`) scaling `rstd_threshold = poisson_factor * √(gx * gv / N)`
    with the Poisson cell-count baseline, and wired `scripts/long_pic/simulate.jl`
    `build_trigger` to pass `N` so Tier B (`N = 50_625`) adaptive triggers do not remain silent.
  - Added `post_remap_max_rel_energy` to `METRICS_CSV_COLUMNS` and `metrics_row` in
    `scripts/long_pic/io.jl` to separate post-remap energy drift from pre-remap initial leapfrog
    transients (such as the `t = 1.50` peak on `nonlinear_landau` Tier B).
  - Recorded `K78` in `KNOWN_ISSUES.md` and `docs/src/verification/known_issues.md` documenting
    the `O(1/ε²)` closed-loop finite-difference blow-up of `symp_cumulative` on piecewise-discontinuous
    closed-loop remaps.
- Added problem-specific diagnostic and literature-comparison post-processing in
  `scripts/long_pic/problem_diagnostics.jl` for all four realistic long-time 1D1V Vlasov–Poisson
  cases (`linear_landau`, `nonlinear_landau`, `two_stream`, `bump_on_tail`): writes per-tier
  `problem_diagnostics.{png,pdf}`, cross-tier `literature_comparison_{fixed,adaptive}.{png,pdf}`,
  per-run `problem_metrics.csv`, and combined `problem_metrics_summary.csv` with linear/nonlinear
  Landau damping and regrowth envelopes (`γ = -0.1534`, `γ₁ = -0.2812`, `γ₂ = +0.0815`),
  exact linear instability rates (`two_stream` `γ = 0.2592`, `bump_on_tail` `γ = 0.1981`),
  BGK electron-hole drift, spatially averaged velocity marginals and bump plateau zooms, and
  `post_remap_max_rel_energy`.
- Symplectic remapping physical accuracy modifications for variable-weight long-time PIC:
  - Added `SlicedRedistribution.weighted_canonical_squeeze` (`src/sliced/squeeze.jl`),
    generalising the canonical weight squeeze to arbitrary positive weights `w` via
    `M = diag(μ) + (μ ⊙ w)(1 − μ)ᵀ / Σ w`, and `ParticleRemapping.WeightedMomentSqueeze`
    (`src/standard/realistic_pic.jl`), composing a symplectic map with cubic B-spline
    control-variate weight estimation, strictly convex maximum-entropy reweighting onto periodic
    cubic B-spline grid moments `K_mom = (0, 1, 2)` (charge, current, local kinetic energy), and
    `weighted_canonical_squeeze` with exact open-loop symplecticity and momentum conservation.
  - Extended `GaugeRezoning` (`src/remapping/gauge.jl`) with opt-in `shape_order = 1` (`3` for
    periodic cubic B-splines), `vel_weight = 0` (velocity-weighted objective
    `w_a (1 + vel_weight v_a²)`), `target_relax = 1`, and a zero-allocation direct Schur
    accumulator with equilibrated Cholesky and pseudoinverse fallback.
  - Extended `SlicedQuantileRemap` (`src/sliced/map.jl`) with opt-in
    `velocity_momentum_lift = false` (sorting each `x`-slice by velocity `ṽ = p̃ / (m w)` and
    applying a local slice-momentum-conserving symplectic linear lift) and `KickDriftRemap` /
    `NonSeparableRemap` (`src/projection/remap.jl`) with opt-in `fit_weights = :target` (`:input`
    fits `P / (m w)` against `vt` using incoming marker weights without `w / w*` amplification).
  - Updated `realistic_pic_method` (`src/standard/realistic_pic.jl`) to use cubic B-spline
    velocity-weighted `GaugeRezoning` (`:gauge`) and `WeightedMomentSqueeze` on `:sliced`,
    `:projection`, `:projection_charge`, `:nonseparable`, and `:nonseparable_charge`.
  - Added `v_symmetric = false` to `stratified_weighted_markers` (`src/standard/realistic_pic.jl`),
    enabled in `realistic_pic_case` for `:two_stream`, `:linear_landau`, and `:nonlinear_landau`
    so `v`-even initial ensembles have zero initial total momentum to round-off for both even
    and odd lattice sides `n`, and added `--seed` (default `1234`) to
    `scripts/long_pic/simulate.jl`.
  - Updated overview animations (`scripts/long_pic/animate.jl`) to plot per-remap open-loop and
    closed-loop symplectic 2-form defects directly in each panel rather than only
    `symp_cumulative`, so symplecticity errors stay visible on `--no-cum-symp` Tier B runs and
    without the K78 cumulative y-scale distortion; added a closed-loop fallback to panel (d) of
    `overview_symplecticity` in `scripts/long_pic/plot_summary.jl`.
  - Added selective per-marker gap-threshold targeting (`gap_threshold = 0` default) to
    `gauge_targets` and `GaugeRezoning` (`src/remapping/gauge.jl`): when `gap_threshold > 0`, only
    interior markers bordering a velocity gap wider than `gap_threshold` times the group mean gap
    receive local midpoint targets, cutting unnecessary velocity perturbation and homotopy folds.
  - Updated `realistic_pic_method` (`src/standard/realistic_pic.jl`) to conserve cubic B-spline
    local heat flux (`k = 3`: `K = (0, 2, 3)` with `gap_threshold = 2.0` on `:gauge`, and
    `K_mom = (0, 1, 2, 3)` on `:sliced`, `:projection`, and `:nonseparable`), use
    `variant = :weight_dependent` on `:projection` for `N ≤ 10_000` (keeping `:control_B` at
    Tier B), and remove the redundant `:projection_charge` and `:nonseparable_charge` presets
    whose inner `ChargeConservingReweighting` weights were overwritten by `WeightedMomentSqueeze`
    (which already enforces exact cubic B-spline charge alongside current, energy, and heat flux).
  - Documented `weighted_canonical_squeeze`, `velocity_momentum_lift`, cubic B-spline
    velocity-weighted `GaugeRezoning`, `WeightedMomentSqueeze`, `fit_weights = :input`,
    `v_symmetric` sampling, problem-specific diagnostics, and overview symplecticity plotting
    conventions across `docs/src/`.

### Removed

- `remap_animation_frames`, `remap_stage_states`, `plot_remap_stages`, `animate_remap` and
  `animate_moser_targets` of the projection, `plot_redistribution_markers` and
  `animate_redistribution` of the spline-projection redistribution, and `animate_gauge_homotopy`
  of the gauge rezoning: `remap_states`, `remap_frames`, `plot_stages`, `animate_stages` and
  `plot_remap` with `targets` replace them. The projection adds `experiment_remap` for the remaps
  of `hole_filling_experiment`.
- Breaking: the Levenberg–Marquardt fit of the projection. `fit_remap_parameters`,
  `KickDriftRemap` and `NonSeparableRemap` default to `solver = :gauss_newton`, GeometricSolvers'
  `GaussNewton(; globalization = DogLeg())`, and refuse `solver = :levenberg_marquardt` and every
  other symbol with `ArgumentError("unknown solver :<name>; use :gauss_newton")`. Every fit
  returns a `SolverStatus` as `status`, and `info.status` of `remap` is never `nothing`, which
  closes K13 (the return type of the fit was a union over the two solvers). A call that passed no
  `solver` gets another fit and other numbers. The manual states the method, its QR step and its
  cost per iteration. The remap examples of the home page and of the projection's overview and
  algorithm pages show the return code of their fit, which `test/projection/remap.jl` checks; the
  text beside the figures of the steps of the kick–drift and the non-separable map names it.
- Breaking: `svg_stage_animation` (`src/common/svg.jl`), its `_fmt4` helper, the `.animation`
  field of `algorithm_svg`, and the SMIL animations of the four overview pages; `svg_player_json`,
  `write_algorithm_player` and `AlgorithmPlayer` replace them.
