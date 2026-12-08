# [Verification: sliced redistribution](@id sliced-verification)

Every numerical claim of the [sliced redistribution](@ref sliced-overview) chapter is backed by a
test in `test/sliced/`, `test/verification/`, or `test/standard/`, a driver script in
`scripts/sliced/`, or a live `@example` block in the documentation. The module
[`SlicedRedistribution`](@ref ParticleRemapping.SlicedRedistribution) ports the standalone
verification script `verify_symplectic_redistribution.jl` and corresponds to the companion note
`Sliced-Symplectic-Particle-Redistribution.tex`. Observations marked *derivation* on
[Constructions that fail](@ref sliced-failures) summarise exploratory probes from that companion
derivation. The tables of suites 1–5b appear on [structural suites](@ref sliced-suites),
[hole filling](@ref sliced-holes), and
[long-time run: variants and repeated remaps](@ref sliced-long-time-page).

## Tests

Twelve chapter-specific test files run in the `core` group of `test/runtests.jl`, complemented by
the shared standard-benchmark, PIC, and algorithm-figure tests listed below.

| file | what it checks | controls and error checks |
|:--|:--|:--|
| `test/sliced/binning.jl` | [`uniform_quantile_targets`](@ref ParticleRemapping.SlicedRedistribution.uniform_quantile_targets): midpoints of ``n`` equal cells, symmetric, spacing ``2L/n``; [`sorted_slices`](@ref ParticleRemapping.SlicedRedistribution.sorted_slices): equal-size partition ordered by slice key and intra-slice key; [`slice_anchors`](@ref ParticleRemapping.SlicedRedistribution.slice_anchors): slice centre per marker | ``N = 24`` markers in 5 slices throws `ArgumentError` |
| `test/sliced/lift.jl` | across eight combinations of ``\beta_{\mathrm{mean}}``, ``\beta_{\mathrm{intra}}``, and ``\varepsilon``: lift equals ForwardDiff gradient of ``S``, Hessian equals ForwardDiff Hessian; ``\nabla^2 S \, \mathbf{1} = \mathbf{1}``, ``\nabla^2 S \succeq (1 - \max\beta) I``, slice-constant vectors orthogonal to ``\mathbf{1}`` have eigenvalue ``1 - \beta_{\mathrm{mean}}``; cotangent step solves ``\nabla^2 S \, \tilde{v} = v``; both sums conserved; translation equivariance; lift and dual lift symplectic with and without anchors; sharp quantile limit ``\tilde{u}_a \to \bar{u} + \tau_r`` at ``\beta = 1``, ``\varepsilon = 10^{-9}`` under strict ordering | omitting the cotangent part gives defect ``> 10^{-1}`` and leaves ``v`` unchanged; a mutant preserving slice means instead of the global mean misses the quantile limit by ``> 10^{-3}`` |
| `test/sliced/squeeze.jl` | [`canonical_weight_squeeze`](@ref ParticleRemapping.SlicedRedistribution.canonical_weight_squeeze) against dense ``M`` and ``M^{-\top}``; ``\det M = \prod_a \mu_a``; total momentum conservation; common shift ``\frac{1}{N}\sum_c (1 - \mu_c) p_c``; ForwardDiff Jacobian symplectic and equal to the block linear cotangent lift | ``\sum_a \mu_a \ne N`` throws `ArgumentError`; for ``\sum_a \mu_a = N(1 + \delta)``, ``M`` changes total momentum by ``\delta \sum_c (1 - \mu_c) p_c`` (``> 10^{-3}``) |
| `test/sliced/reweighting.jl` | [`kernel_density_ratio`](@ref ParticleRemapping.SlicedRedistribution.kernel_density_ratio): single source/target equals ``w K`` with periodic kernel; equal-weight self-evaluation returns the weight; periodicity in ``x``; ``1 \times N`` matrix matches vector; 2D product kernel. [`squeeze_multipliers`](@ref ParticleRemapping.SlicedRedistribution.squeeze_multipliers): ``\sum_a \mu_a = N`` and ``\mu > 0`` after one and three passes; single pass equals normalised density ratio plus floor | corrector passes change the multipliers |
| `test/sliced/diagnostics.jl` | [`periodic_wrap`](@ref ParticleRemapping.SlicedRedistribution.periodic_wrap), [`phase_quadrant_counts`](@ref ParticleRemapping.SlicedRedistribution.phase_quadrant_counts), [`phase_cell_statistics`](@ref ParticleRemapping.SlicedRedistribution.phase_cell_statistics) (one marker per cell, moved, wrapped, and dropped markers, relative std), [`cell_count_history`](@ref ParticleRemapping.SlicedRedistribution.cell_count_history), [`smoothed_density_difference`](@ref ParticleRemapping.SlicedRedistribution.smoothed_density_difference) (zero for identical sets, 1 for doubled weights, periodic in ``x``) | |
| `test/sliced/map.jl` | defaults of [`SlicedQuantileRemap`](@ref ParticleRemapping.SlicedRedistribution.SlicedQuantileRemap); plan of the 120-marker stages example (5 velocity slices of 24, 12 position slices of 10, orders, anchors, uniform quantile targets, mollifier widths ``\varepsilon_q = 2(2L_x/n_v)`` and ``\varepsilon_p = 2(2L_p/n_x)`` where ``L_p = m w_{\mathrm{ref}} V_{\max}(1 - 1/n_x)`` carries the ``(1 - 1/n_x)`` factor relative to the adjacent target spacing); total weight and momentum conservation, ``\bar{w} = w_{\mathrm{ref}} \mu > 0``, `q̄` equals output positions ``\bar{x}``; frozen map reproduces output and is symplectic | frozen map without cotangent parts has defect ``> 10^{-1}`` |
| `test/sliced/peraxis.jl` | [`per_axis_sliced_lift`](@ref ParticleRemapping.SlicedRedistribution.per_axis_sliced_lift) matches per-axis lifts; 2D-2V remap of 36 markers (``B_v = 3``, ``B_x = 6``) conserves total weight and momentum, yields positive weights, and slices each axis by its own velocity; frozen 2D-2V map is symplectic; on a 360-marker checkerboard in ``(x_1, x_2)`` with uniform ``(x_\ell, v_\ell)`` marginals, per-axis lifts leave fewer than 36 markers in empty quadrants ([a hole between the axes](@ref sliced-hole-between-axes)) | mismatched slice-list length throws `DimensionMismatch`; the same lifts fill a checkerboard in ``(x_1, v_1)`` with more than 72 markers per quadrant |
| `test/sliced/frames.jl` | [`remap_states`](@ref ParticleRemapping.remap_states) of the standard example (five labels, input/output bounds, canonical stages at old weights conserving momentum, gauge step setting ``w_{\mathrm{ref}}\mu``); [`remap_frames`](@ref ParticleRemapping.remap_frames) (frame count, held states, halved ``\beta`` midpoint, canonical/gauge invariants, 2D-2V states/frames); [`lift_frames`](@ref ParticleRemapping.SlicedRedistribution.lift_frames) on checkerboard (unwrapped positions ``\max \lvert x \rvert > 1.2``, halved ``\beta``, `frames_per_stage = 0`); [`position_plane_frames`](@ref ParticleRemapping.SlicedRedistribution.position_plane_frames) on 2D-2V frames | post-squeeze velocities at old weights differ from output by ``> 0.1``; straight-line interpolation misses the canonical lift frame; marker-count mismatch throws `DimensionMismatch`; dimension guards throw `ArgumentError` |
| `test/sliced/forwarddiff.jl` | bit-for-bit verification of the port against the verbatim source script; see below | |
| `test/sliced/experiments.jl` | suites 1–5a ([structural suites](@ref sliced-suites), [hole filling](@ref sliced-holes)) with source thresholds and `states` vectors; probes of [Constructions that fail](@ref sliced-failures): wall fold (pass 3 frame 1 ``\lambda_{\min} < 0``, pass 4 frame 3 non-finite, no fold at ``k_w = 0``), rotated-frame lift (`(198, 2, 200, 0)`, 25 `states`), checkerboard fixed-momentum reweighting control (min weight ratio ``< 0.2``, max speed ``> 5`` vs ``\le 1.05`` after lifts) | every control of suites 1–4; one-slice lifts keep ``(200, 0, 200, 0)``; unconverged 3-sweep midpoint step has defect ``> 10^{-6}`` |
| `test/sliced/experiments_long_time.jl` | suite 5b: source thresholds, before/after cell counts, rstd, ``L^2`` difference, and Hessian lower bounds ``1 - \max\beta`` | without squeeze: cells re-empty, rstd exceeds pre-remap value, ``L^2`` error triples; ``\beta = 0.88`` hits ``\lambda_{\min} = 0.12``; ``\varepsilon = 0.1`` spacings increases ``\lvert \hat{x} - x^{\mathrm{anc}} \rvert`` by ``> 1.4\times`` |
| `test/verification/sliced_docs.jl` | all 41 chapter anchors, `<AlgorithmPlayer>`, all 16 `<video>` embeds, OT citations (`Rosenblatt:1952`, `Knothe:1957`, `Brenier:1991`, `Villani:2009`), derivations of ``S(u)``, ``\kappa_b``, and ``M``, 4-marker worked example arithmetic, constructor defaults, graduate exercises, recursive `Markdown.Table` integrity, zero bare `K`-codes/local paths/ranking words in tutorial pages, and known-issues cross-references | guards against missing derivations, ambiguous stage numbering, invalid KDE wording, missing `Vmax` disclosure, and bare `K`-codes |

### Shared standard-benchmark, PIC, and figure tests

Sliced redistribution is also covered by the cross-construction tests:

- `test/standard/` (including `test/standard/cases.jl`, `test/standard/driver.jl`,
  `test/standard/failure_map.jl`, `test/standard/benchmark.jl`, and `test/standard/results.jl`):
  checks `case_method(:sliced, ...)`, `run_case(:sliced, ...)`, failure-map classification across
  families W, C, E, S, and P, and every benchmark number quoted on
  [Numerical experiments](@ref sliced-experiments).
- `test/standard/pic_run.jl` and `test/standard/pic.jl`: tests `:sliced` inside coupled
  Vlasov–Poisson PIC runs (families P1 two-stream and P2 bump-on-tail via `VlasovMethods`).
- `test/standard.jl`: verifies `standard_method(:sliced, ...)`, `standard_remap_history(:sliced)`,
  `standard_frames` on the checkerboard, long run, and remap history, and the three `<video>` tags
  on [Numerical experiments](@ref sliced-experiments).
- `test/algorithm_figures.jl`: verifies `algorithm_svg(:sliced)` (40 markers, 6 panels, 6 player
  steps) and the `<AlgorithmPlayer :player="sliced" />` embed in [Overview](@ref sliced-overview).

## Scripts

| script | what it does |
|:--|:--|
| `scripts/sliced/verify_sliced_redistribution.jl` | runs suites 1–5 and the failure probes, prints every value, checks all thresholds of the source script, and times suite 5b |
| `scripts/sliced/long_time_experiment.jl` | runs all variants of the long-time remap (defaults, no squeeze, ``\beta = 0.88``, three mollifier widths) and the repeated-remap run every 100 steps; prints the tables of [suite 5b](@ref sliced-long-time) and asserts every claim including ``\lvert \bar{x} - x^{\mathrm{anc}} \rvert = 0.361`` for the no-squeeze control |
| `scripts/sliced/make_figures.jl` | writes chapter PDFs and MP4s to `results/sliced/` or `--results-dir`: `sliced-remap.pdf` (S1), `sliced-stages.pdf` (S2), `sliced-stages.mp4` (A1), `sliced-slices.pdf`, `sliced-slices.mp4`, `checkerboard.pdf`, `wave-remap.pdf`, `cell-count-history.pdf`, `long-time-run.mp4`, and `long-time-run-no-remap.mp4` |
| `scripts/sliced/kernel_ratio_error_bound.jl` | prints the rounding errors of [`kernel_density_ratio`](@ref ParticleRemapping.SlicedRedistribution.kernel_density_ratio) and of the closed-form kernel that `test/sliced/reweighting.jl` compares it with, against a BigFloat value, and checks their sum against the first-order bound of that test |

## Controls that must fail

The tables of [structural suites](@ref sliced-suites), [hole filling](@ref sliced-holes), and
[long-time run](@ref sliced-long-time-page) report the measured values; every control must exceed
its failure threshold:

- Suite 1: velocity split without recoil, ``\bar{v} = \bar{p}/(m w)`` (``> 10^{-1}``), and a
  canonical map reading ``w`` directly across ``\mathrm{d}w`` (``> 10^{-1}``).
- Suite 2: flow step without recoil (``> 10^{-2}``), and unconverged 3-sweep midpoint step.
- Suite 3: lifts without cotangent parts (``> 10^{-1}``), and state-dependent squeeze multipliers
  (``> 10^{-2}``).
- Suite 4: composed map defect (``> 10^{-2}``), and extended flow with flipped sign
  ``\dot{\theta} = +\partial H / \partial \bar{w}`` (``> 10^{-1}``).
- Suite 5a: one-slice marginal lifts (``Q_2 + Q_4 < 20``).
- Suite 5b: no-squeeze control (cells re-empty, ``L^2`` error triples), ``\beta = 0.88``
  (``\lambda_{\min} = 0.12``), and narrow mollifier ``\varepsilon = 0.1`` spacings (larger
  anchor excursion).

## Comparison with the source script

`test/sliced/forwarddiff.jl` embeds, in module `ScriptReference`, the source script's hand-written
`Dual` arithmetic, linear solver, `jacobian_dual`, canonical matrix, sliced lift, and weight
squeeze. On the suite-3 plan and multipliers (16 markers) at a random state, it verifies:

- both lifts and the squeeze (with and without anchors) match to relative tolerance
  ``8 \varepsilon_{\mathrm{mach}}``;
- ForwardDiff Jacobians match the script's `Dual` Jacobians (composed map and first lift) to
  ``8 \varepsilon_{\mathrm{mach}} N \operatorname{cond}(J) \lVert J \rVert``, differing only by
  linear-solve pivoting.

Reference numbers in `test/sliced/experiments.jl` and `test/sliced/experiments_long_time.jl` come
from a cold run (Julia 1.13.4, aarch64) of the working copy of the source script (the archival copy
in the project directory has a syntax error; see [findings](@ref verification-findings)). Controls
agree to relative tolerance ``10^{-13}``:

| quantity | source script (cold run) | the package |
|:--|--:|:--|
| suite 1, no recoil | 0.5073615519131363 | rtol ``10^{-13}`` |
| suite 1, across ``\mathrm{d}w`` | 0.9740596015484777 | rtol ``10^{-13}`` |
| suite 2, no recoil | 0.030573267254231595 | rtol ``10^{-13}`` |
| suite 3, no cotangent parts | 0.7600914624090467 | rtol ``10^{-13}`` |
| suite 3, multipliers from the state | 10.786509290207738 | rtol ``10^{-13}`` |
| suite 4, defect of the composition | 0.03572970047023824 | rtol ``10^{-13}`` |
| suite 5a, quadrants after the sliced lifts | ``(98, 101, 112, 89)`` | equal |
| suite 5a, quadrants after the one-slice lifts | ``(200, 0, 200, 0)`` | equal |
| suite 5b, empty, fewest, most per cell before; after | ``(14, 0, 20)``; ``(0, 1, 15)`` | equal |
| suite 5b, relative std before | 0.5976086723909207 | rtol ``8 \varepsilon_{\mathrm{mach}}`` |
| suite 5b, relative std after | 0.367197786605922 | rtol ``8 \varepsilon_{\mathrm{mach}} \cdot 900`` |
| suite 5b, ``L^2`` difference | 0.10414395551641199 | rtol ``8 \varepsilon_{\mathrm{mach}} \cdot 900`` |

Two package probes reproduce derivation observations directly:
[`rotated_frame_lift_probe`](@ref ParticleRemapping.SlicedRedistribution.rotated_frame_lift_probe)
reproduces the quadrant counts ``(198, 2, 200, 0)``, and
[`repulsion_wall_probe`](@ref ParticleRemapping.SlicedRedistribution.repulsion_wall_probe) reproduces
the Jacobian fold and subsequent non-finite linear solve.

## Known issues

All active issues tracked for `SlicedRedistribution` in `KNOWN_ISSUES.md` are summarised below;
full reproducers and discovery dates live in `KNOWN_ISSUES.md` and the
[known issues appendix](@ref verification-known-issues).

| ID | Location | Kind | Summary |
|:--|:--|:--|:--|
| `K5` | `src/sliced/map.jl:164` | `docs` | `remap(::SlicedQuantileRemap, ·)` computes ``\mu`` from the state by a predictor–corrector loop, so the map is canonical only for the frozen plan and ``\mu``. |
| `K6` | `src/sliced/squeeze.jl` | `found late` | In the 900-marker long-time experiment, the weight squeeze displaces tail-slot markers by up to ``3.46`` from their anchors. |
| `K27` | `src/sliced/diagnostics.jl:8` | `defect` | `periodic_wrap(x, Lx)` rounds a position a few ulp below ``-L_x`` up to ``L_x``, outside ``[-L_x, L_x)``. |
| `K46` | `ext/ParticleRemappingMakieExt/sliced.jl:204-205` | `found late` | `_animate_run` and `animate_long_time_run` pass zero-span limits to Makie `limits!` when `times[end] == 0.0` or all `empty` and `rstd` entries are zero. |
| `K56` | `src/sliced/frames.jl:115` | `found late` | `lift_frames` validates only that `before.x` is an `AbstractVector`, leaving negative counts, mismatched plan length, zero weights/mass, and non-finite coordinates unguarded. |
| `K57` | `src/sliced/frames.jl:167` | `found late` | `position_plane_frames` slices `mk.x[1, :]` and `mk.x[2, :]` with 1-based row indices, throwing `BoundsError` on 0-based `AbstractMatrix` markers. |
| `K61` | `src/sliced/frames.jl:125` | `found late` | `lift_frames` allocates its buffer from `before`, throwing `MethodError: Cannot convert` when `before` holds `SubArray` fields. |
| `K62` | `src/sliced/frames.jl:164` | `found late` | `position_plane_frames` returns an `OffsetVector` rather than a `Vector` on a 0-based `AbstractVector` of stages. |
| `K63` | `src/sliced/frames.jl:122` | `found late` | `lift_frames` computes `m .* w .* v` and `p ./ (m .* w)` without scaling, overflowing or underflowing at extreme mass and weight scales. |
| `K64` | `test/sliced/frames.jl:235-242` | `missing test` | `test/sliced/frames.jl` tests 1D-1V refusal in `position_plane_frames` only on 100 markers, so dropping `mk.x isa AbstractMatrix` survives. |
| `K65` | `test/sliced/frames.jl:185-233` | `missing test` | `test/sliced/frames.jl` does not test an empty typed vector of 1D-1V stages in `position_plane_frames`, so widening `A <: AbstractMatrix` in `_plane_stage_type` survives. |
