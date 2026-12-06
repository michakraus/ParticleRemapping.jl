# [Verification](@id verification)

```@meta
CurrentModule = ParticleRemapping
```

Every mathematical statement and every quoted number in this manual is backed by an automated test
file under `test/`, a standalone reproduction script under `scripts/`, or a live `@example` block
evaluated during the documentation build. Every structural identity test includes a must-fail
negative control asserting the margin by which the identity breaks when a hypothesis is dropped.
This chapter maps each verification artefact to the chapter it checks, ordered to match the manual:

- [Diagnostics](@ref verification-diagnostics),
- [Hamiltonian particle projection](@ref projection-verification),
- [Spline-projection redistribution](@ref rd-verification),
- [Gauge rezoning and canonical transport](@ref remap-verification),
- [Sliced redistribution](@ref sliced-verification),
- [Known issues](@ref verification-known-issues).

The closing sections consolidate the manual's [quoting and rounding rules](@ref verification-quoting-rule)
and record the [findings against the four source notes](@ref verification-findings).

## Running the checks

From the package root:

```
julia --startup-file=no --project=test test/runtests.jl              # all test groups (parallel)
julia --startup-file=no --project=test test/runtests.jl core         # fast unit, functional, and docs tests
julia --startup-file=no --project=test test/runtests.jl quality      # Aqua and explicit imports
julia --startup-file=no --project=test test/runtests.jl slow         # algorithm figures and standard checks
julia --startup-file=no --project=test test/<construction>/<file>.jl # one test file
julia --startup-file=no --project=scripts scripts/<construction>/<file>.jl
julia --startup-file=no --project=scripts scripts/standard/long_time_pic.jl --subset=fast
julia --startup-file=no scripts/check_notes_sync.jl --docs-only
```

`test/runtests.jl` executes every test file in an isolated worker process via
`ParallelTestRunner`, organised into the three CI groups declared in `test/ci-groups.toml`
(`groups = ["core", "quality", "slow"]`, `split = true`, `once = ["quality"]`). The group `core`
holds fast unit, invariance, conservation, reduced-size functional experiment, and tutorial
documentation verification tests (each under 60 s cold); `quality` holds `Aqua` and
`ExplicitImports`; `slow` holds `test/algorithm_figures.jl`, `test/standard.jl`, and the four
standard-benchmark driver and table checks. Full-resolution scripts that regenerate published
tables (`scripts/projection/hole_filling.jl`, `scripts/projection/dlra_weights.jl`,
`scripts/standard/benchmark.jl`, `scripts/standard/long_time_pic.jl`) live under `scripts/`.

The `TESTS` table in `test/runtests.jl` registers 66 test files across the three groups:

| group | test files | contents |
|:--|--:|:--|
| `core` | 58 | common layer, four constructions, reduced experiment tests, fast standard/PIC tests, and documentation verification suites |
| `quality` | 2 | `Aqua` and `ExplicitImports` |
| `slow` | 6 | `algorithm_figures.jl`, `standard.jl`, standard measures, driver, benchmark, and benchmark-page checks |
| **total** | **66** | |

## [Quoting and rounding rules](@id verification-quoting-rule)

All benchmark and experiment numbers quoted across `standard.md`, `basic.md`, `comparison.md`, and
the four `*/experiments.md` pages follow one uniform reproducibility protocol (enforced
automatically by `test/standard/results.jl` and `scripts/check_notes_sync.jl`):

1. **Single-value quotes.** A deterministic or converged quantity is quoted to three significant
   digits — or additional digits whenever three would place the value within a tenth of a unit of
   its last quoted digit from a rounding boundary (`abs(x - q) <= 0.4 * unit`). Every single-value
   quote is verified invariant at those digits under relative perturbations of ``10^{-13}`` to
   marker positions or targets and across Julia 1.13 and 1.14.
2. **Range quotes across seeds or perturbations.** When a value varies across seeds (or when a
   budget-limited fit ending on `MAXITERS`, a line-search failure, or spline redistribution moves
   at its quoted digits under ``10^{-13}`` relative perturbation or between Julia minor versions),
   the cell reports the range `lo–hi`. Five-seed benchmark ranges are formatted to the decimal of
   the second significant digit of their width (`hi - lo`), or zero decimals for integer counts;
   cells whose default-seed digits move under perturbation quote only the range over seeds. On
   [One example, every method](@ref basic-example), the seed-0 values do not move at their quoted
   digits and are therefore listed as single values followed by the five-seed range in parentheses.
3. **Wall-clock timings.** Machine-dependent runtimes (one warm-up followed by one timed single-thread
   run on the named host, or script timings such as `scripts/projection/hole_filling.jl` and
   `scripts/standard/long_time_pic.jl`) are quoted to two or three significant digits and are
   checked against their committed tables rather than asserted against live wall clocks.

## Documentation and notes-sync verification

Seven fast `core` test files under `test/verification/` and one standalone consistency script guard
the tutorial prose, mathematics, cross-references, citations, and known-issues parity:

- **`scripts/check_notes_sync.jl`** (`--docs-only`, `--docs-dir`, `--notes-dir`, `--scripts-dir`,
  `--note`): stdlib-only checker verifying `docs/src/refs.bib` integrity and all `@cite`/`\cite*`
  keys, `\includegraphics` PDFs against `scripts/<construction>/make_figures.jl`, `\label`/`\eqref`/
  `\ref` and `(@id ...)` uniqueness, committed benchmark dates and `% sync-check:` numbers, and
  1-to-1 ID parity between `KNOWN_ISSUES.md` and `docs/src/verification/known_issues.md`.
- **`test/verification/notes_sync.jl`**: verifies all 30 entries of `docs/src/refs.bib` against
  their authoritative metadata records, `KNOWN_ISSUES.md` ↔ `docs/src/verification/known_issues.md`
  parity, `docs/make.jl` wiring, and `scripts/check_notes_sync.jl` across `--docs-only` and
  synthetic drift fixtures (LF and CRLF).
- **`test/verification/foundations_docs.jl`**: checks `index.md`, `background.md`, `symplectic.md`,
  and `obstructions.md` (structural taxonomy, practitioner decision guide, Vlasov–Poisson and
  exterior-calculus derivations, worked examples verified against live Julia calls, exercises,
  anchors, tables, and zero bare `K`-codes).
- **`test/verification/projection_docs.jl`**: checks all 10 tutorial pages of `docs/src/projection/`
  and `docs/src/verification/projection.md`.
- **`test/verification/redistribution_docs.jl`**: checks all 10 tutorial pages of
  `docs/src/redistribution/` and `docs/src/verification/redistribution.md`.
- **`test/verification/remapping_docs.jl`**: checks all 7 tutorial pages of `docs/src/remapping/`
  and `docs/src/verification/remapping.md`.
- **`test/verification/sliced_docs.jl`**: checks all 9 tutorial pages of `docs/src/sliced/` and
  `docs/src/verification/sliced.md`.
- **`test/verification/closing_docs.jl`**: checks `standard.md`, `basic.md`, `comparison.md`,
  `verification.md`, `figures.md`, `docs/make.jl`, `KNOWN_ISSUES.md`, and
  `docs/src/verification/known_issues.md` — including live CSV verification of all 17 rows of
  `docs/src/assets/standard/P_long/summary.csv`, the Maxwellian fold-shift derivation, exact
  `test/runtests.jl` group counts, the Schur–KKT scale factor, figure inventory completeness, whole-document
  Markdown AST hygiene, `@ref`/`@cite` resolution, and zero bare `K`-codes or ranking words.

## The common layer, standard benchmark, and long-time PIC baseline

- **`test/common/markers.jl`**: [`Markers`](@ref) constructors and dimension guards; canonical
  momenta, totals, and kinetic energy in ``d = 1, 2``; [`from_canonical`](@ref) as inverse of
  [`canonical`](@ref); and [`gauge_step`](@ref) invariants and non-positive stretch refusal.
- **`test/common/symplectic.jl`**: [`pack`](@ref), [`unpack`](@ref), [`canonical_J`](@ref),
  [`symplecticity_defect`](@ref) (with scaling control), [`fd_jacobian`](@ref) (orders 2 and 4),
  [`presymplectic_matrix`](@ref) (skew-symmetry, rank, kernel), and [`pullback_residual`](@ref)
  (state-dependent gauge step below ``10^{-8}`` vs free-streaming control above ``0.1``).
- **`test/common/grids.jl`**: [`PeriodicGrid`](@ref), [`cellof`](@ref), hat functions
  [`shape`](@ref) and [`shape_matrix`](@ref) (partition of unity), and [`grid_moment`](@ref).
- **`test/common/bsplines.jl`**: cubic B-spline [`bspline3`](@ref) and derivative
  [`dbspline3`](@ref) against ForwardDiff; [`UniformBasis`](@ref), [`eachnonzero`](@ref), and
  [`basis_values`](@ref).
- **`test/common/interface.jl`**: [`conservation_report`](@ref) of a gauge step (preserving
  momenta and grid current while changing grid charge and kinetic energy).
- **`test/common/stages.jl`**: [`interpolate_stages`](@ref) endpoints, gauge-step invariants,
  periodic shortest-path wrapping (with non-periodic control), and empty/mismatched guards.
- **`test/common/svg.jl`**: [`svg_stage_panels`](@ref) and [`svg_player_json`](@ref) schema,
  shared weight colour/size scales, targets, all four overlay kinds, escaping, colour
  normalisation, and refusal guards.
- **`test/algorithm_figures.jl`** (group `slow`): [`algorithm_svg`](@ref) and
  [`write_algorithm_player`](@ref) across all constructions, JSON player validation (size bound
  150 000 bytes), overview `<script setup>` / `<AlgorithmPlayer>` wiring, and projection
  `wave_example()` stage/hat-grid verification (LF and CRLF).
- **`test/projection_examples.jl`**: [`lattice_example`](@ref), [`clustered_example`](@ref), and
  [`wave_example`](@ref) invariants, exact densities along characteristics, guards, and remaps.
- **`test/standard/cases.jl`**: [`StandardCase`](@ref) box guards, [`wave_case`](@ref),
  [`hole_case`](@ref), [`lattice_case`](@ref), [`stress_case`](@ref), [`case_density`](@ref), and
  [`STANDARD_LADDERS`](@ref).
- **`test/standard/measures.jl`** (group `slow`): [`case_evenness`](@ref), [`case_outside`](@ref),
  [`case_representation`](@ref), [`case_charge_noise`](@ref), [`case_reference`](@ref),
  [`case_weights`](@ref), [`case_conservation`](@ref), and [`case_displacement`](@ref).
- **`test/standard/reference.jl`**: [`GridResample`](@ref) (lumped and exact) lattice, total
  weight, density matching, zero weights, out-of-box handling, and refusals.
- **`test/standard/driver.jl`** (group `slow`): [`case_method`](@ref) and [`run_case`](@ref) across
  all constructions and references, failure recording, exception propagation, and warm-up.
- **`test/standard/pic.jl`**: [`two_stream_case`](@ref) (P1), [`landau_damping_case`](@ref) (P3),
  [`pic_method`](@ref), [`LONG_PIC_METHODS`](@ref), [`long_pic_method`](@ref), and
  [`MomentMergeSplit`](@ref) (exact weight, momentum, kinetic-energy, and linear-hat charge
  conservation, Bhatia–Davis box containment including skewed 1-ULP regimes, deterministic
  heaviest-marker splitting, and constructor/input guards).
- **`test/standard/pic_run.jl`**: `ParticleRemappingVlasovMethodsExt` loading and logger
  preservation, [`bump_on_tail_case`](@ref) (P2), [`run_pic`](@ref) (reproducing VlasovMethods'
  two-stream rate `0.25925` within ``2 \%`` and `integrate_vp` field energy on P2, plus remapped
  runs and failure guards), and [`run_long_pic`](@ref) across P1, P2, and P3 (energy/momentum
  drift, spatial Fourier mode spectrum, saturation statistics, and `scripts/standard/long_time_pic.jl`
  fast-subset and CLI guards).
- **`test/standard/failure_map.jl`**: [`FAILURE_LIMITS`](@ref), [`FAILURE_KEEPS`](@ref),
  [`FAILURE_CLASSES`](@ref), [`failure_reasons`](@ref), and [`failure_class`](@ref) across all
  failure classes, priority ordering, and boundary equalities.
- **`test/standard/benchmark.jl`** (group `slow`): `scripts/standard/benchmark.jl` plan counts,
  fast-subset 22-row run, `tb.csv`, gauge constraint rank at `T = 0` vs `5`, family P runs, seed
  folding, and CLI guards.
- **`test/standard/results.jl`** (group `slow`): verifies every quoted single-remap and short-time
  family P benchmark number on `standard.md`, `basic.md`, `comparison.md`, and the four
  `*/experiments.md` pages against `docs/src/assets/standard/` under the
  [quoting and rounding rules](@ref verification-quoting-rule), checks all failure-map, `T_b`, and
  default-point tables, checks `FAILURE_LIMITS` literals and zero ranking language, verifies
  `docs/make.jl` navigation and overview links (LF and CRLF), and re-runs the 22-row fast subset
  against `W144/summary.csv`.
- **`test/standard.jl`** (group `slow`): standard densities, [`standard_remap_history`](@ref),
  explicit import check for `src/standard.jl`, [`ShiftedRemap`](@ref) states/frames,
  [`standard_frames`](@ref), and all 18 standard experiment `<video>` embeds and `figures.md`
  `X2` entries (LF and CRLF).
- **`scripts/standard/long_time_pic.jl`** and **`docs/src/assets/standard/P_long/`**: standalone
  driver (`--subset=full|fast`, `--results-dir=DIR`) that generates the 17-run long-time PIC
  baseline tables `docs/src/assets/standard/P_long/summary.csv` and
  `docs/src/assets/standard/P_long/histories.csv` (`landau` ``T = 250``, `two_stream` ``T = 300``,
  `bump_on_tail` ``T = 200``).
- **`test/quality/aqua.jl`** and **`test/quality/explicit_imports.jl`** (group `quality`):
  `Aqua.test_all` and strict explicit-import hygiene across all modules.

The foundation chapters are verified where each construction invokes their results: the
factorisation lemma, gauge step, and streaming pull-back in `test/remapping/canonicity.jl`; the
three forms of symplecticity in suites 1 and 2 of `test/sliced/experiments.jl`; the presymplectic
form in `test/redistribution/canonical.jl`; one map for all markers, compressibility bracket, and
velocity–momentum fold in `test/projection/structure.jl` and `test/redistribution/canonical.jl`;
the closed-loop identity in `test/redistribution/closedloop.jl`; and frozen versus state-dependent
parameters in `test/projection/stages.jl`. Live `@example` blocks in the foundation chapters
evaluate during the documentation build.

## [Findings against the sources](@id verification-findings)

The package reproduces the four source notes where they are right and documents every discrepancy
where they are not. The standalone LaTeX notes take their checks, numbers, and figures from this
package and quote the measured values; the fit-formulation note below is the one structural
difference retained intentionally.

**Hamiltonian particle projection** (the note `Hamiltonian-Particle-Projection.tex`).

- The lower bounds by which the first-order determinant and the determinant with
  ``(I - \tfrac12 \mathbb{J} K)^{-1}`` miss the non-separable stage are quoted as ``\ge 0.32`` and
  ``\ge 0.48``; the measured minima are ``0.315`` and ``0.475``, so the note rounds the bounds up
  ([non-separable stages](@ref projection-nonseparable)).
- The relative errors of the projected target weights are quoted without noting that they hold for
  the hole at ``x_h = \pi``; at ``x_h = \pi/2`` two velocity bands differ in the second digit
  ([verification of the projection](@ref projection-verification)).
- The fit section describes a minimum-image distance, an adjoint recursion, and a kinetic-energy
  constraint; the package fits lifted positions via `GeometricSolvers`'s Gauss–Newton method with a
  dogleg trust region and forward-mode Jacobians, without a kinetic-energy constraint
  ([the fit](@ref projection-fit)).

**Symplectic redistribution of weighted particles in phase space** (the note and its original
script `verify_symplectic_redistribution.jl`). Run unchanged in a cold process, the original script
gives 27 passes, 2 failures, and 1 error: the bound of R1 lies below fourth-order finite-difference
round-off, one symplectic Euler step of R4 reaches a spurious root (caustic), and R5 needs more
than 4 periodic cells in SimpleSplines 0.4. Several 16-marker figures in the research log come from
an 8-step relaxation of size ``0.02`` absent from the script; the minimum weight ``0.0227``, raw
momentum defect ``0.215``, 36-marker overshoot ``-0.140``, and two symplectic Euler Jacobian values
do not reproduce under either relaxation ([verification of the redistribution](@ref rd-verification)).

**Hamiltonian remapping of weighted particles in 1D-1V** (the note
`Hamiltonian-Particle-Remapping.tex`). Every number reproduces. The residual
``2.0 \times 10^{-8}`` of the eight-marker example is rounded in the note; the measured value is
``1.95 \times 10^{-8}``. The agreement ``7 \times 10^{-16}`` between the Schur-complement step and
the full KKT step is a round-off value whose digits vary with solver and platform; the package
checks their agreement within ``\max(1, \max\lvert\alpha\rvert)\,\kappa(S)\,8\varepsilon``, where
``\kappa(S)`` is the largest condition number of the Schur matrix along the continuation path
([eight markers on two nodes](@ref remap-eight-example)).

**Sliced redistribution** (the derivation's verification script; the
[sliced chapter](@ref sliced-overview) serves as the write-up from which
`Sliced-Symplectic-Particle-Redistribution.tex` is prepared).

- The archival script misses a closing `]` at line 638; the repaired working copy passes its 23
  checks in a cold process and is ported verbatim into `test/sliced/forwarddiff.jl`
  ([verification of the sliced redistribution](@ref sliced-verification)).
- Headline numbers in the derivation mix two runs: the package measures 14 empty cells before and 0
  after the long-time remap, relative standard deviation ``0.598 \to 0.367``, and ``L^2``
  difference ``0.104`` ([suite 5b](@ref sliced-long-time)).
- The derivation writes ``\det M = 1`` for the canonical weight squeeze; the true determinant is
  ``\prod_a \mu_a`` ([the canonical weight squeeze](@ref sliced-squeeze-structure)).
- The derivation carries the wrong sign for ``\dot{\theta}`` in the extended composition-defect
  flow; ``\dot{\theta} = -\partial H / \partial \bar{w}`` is right, and suite 4 checks the opposite
  sign as a must-fail control ([composition with a later flow step](@ref sliced-composition-defect)).
