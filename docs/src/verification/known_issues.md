# [Known issues](@id verification-known-issues)

This appendix summarises the active entries tracked in `KNOWN_ISSUES.md` at the root of the
repository. Full reproducers, raw run logs, and discovery dates remain in `KNOWN_ISSUES.md`.
Entries are grouped by subsystem; closed IDs are omitted and never reused.

## Upstream

| ID | Location | Kind | Summary |
|:--|:--|:--|:--|
| `K1` | `src/redistribution/hamiltonians.jl:42` | `upstream` | SimpleSplines 0.4 returns `NaN` derivatives for a periodic B-spline basis evaluated at a dual number at knot ``x = 0``; `Redistribution` evaluates the self pair ``x_a - x_a`` at plain `0`. |
| `K17` | `scripts/projection/hole_filling.jl` | `upstream` | The weight-dependent hole-filling fit from ``\theta = 0`` at ``x_h = \pi`` either leaves the mirror-symmetric saddle (`MAXITERS`) or stops on it (`SUCCESS` / `LINESEARCH_FAILED`) depending on rounding across runs and Julia builds. |

## Remapping

| ID | Location | Kind | Summary |
|:--|:--|:--|:--|
| `K9` | `src/remapping/gauge.jl:247` | `found late` | `gauge_newton_step` with `solver = :schur` converts the periodic block-tridiagonal Schur complement to a dense `Matrix` and solves by Jacobi-equilibrated `pinv` at ``O((\lvert K \rvert N_g)^3)`` cost instead of ``O(\lvert K \rvert^3 N_g)``. |
| `K41` | `src/remapping/gauge.jl:247` | `found late` | The minimum-norm Schur step truncates singular values at `rtol = 1e-10` for all element types, below `Float32` round-off, and throws `MethodError` on `BigFloat` because `LinearAlgebra` has no `svd!` for `BigFloat`. |
| `K42` | `src/remapping/gauge.jl:202` | `defect` | `gauge_kkt_matrix` infers `Any`, so the `solver = :kkt` branch of `gauge_newton_step` infers `Tuple{Any, Any}`. |

## Redistribution

| ID | Location | Kind | Summary |
|:--|:--|:--|:--|
| `K2` | `src/redistribution/method.jl:62` | `defect` | `declustering_relaxation` sums pairwise repulsion over all pairs; the default `relax_step = 0.006` fits 16 markers, while at larger ``N`` relaxed targets leave the velocity box and `kkt_spline_projection` fails. |
| `K3` | `src/redistribution/method.jl:108` | `defect` | `remap` with `SplineRedistribution` returns without throwing when the symplectic step misses its targets; only `info.target_error` exposes the failure. |
| `K4` | `docs/src/redistribution/solver.md` | `found late` | The verification case has implicit-midpoint contraction number 2.266 (above the sufficient bound 1) and single-step symplectic Euler reaches a spurious root; two substeps are used for symplectic Euler. |
| `K36` | `src/redistribution/method.jl:108` | `defect` | The class of `SplineRedistribution` on `wave_case(; N = 16, T = 25)` at seed 0 on ``V = 3`` depends on round-off: it passes on Julia 1.13.4 and leaves markers outside the box on Julia 1.14.0-beta1. |
| `K67` | `src/redistribution/closedloop.jl:149-155` | `found late` | `cotangent_lift_modes` evaluates `q[a] - q[b]`, `sin`/`cos`, and `p[a] - p[b]` in the input element types before scaling by `inv_n::T`, losing precision or overflowing on mixed-precision inputs and wrapping extreme signed integers. |
| `K68` | `src/redistribution/closedloop.jl:149-155` | `found late` | `cotangent_lift_modes` forms `(p[a] - p[b])`, `inv_n * (p[a] - p[b]) * k`, and `k * (q[a] - q[b])` without power-of-two scaling, overflowing near `floatmax(T)`, underflowing subnormal `p`, and throwing `DomainError` in `sin` for huge `q`. |
| `K69` | `src/redistribution/closedloop.jl:147-158` | `found late` | `cotangent_lift_modes` does not guard non-finite `q` or `p` at entry and iterates over self-pairs `a == b`, forming `Inf - Inf = NaN` for infinite `p`. |
| `K70` | `src/redistribution/closedloop.jl:184` | `defect` | `variational_closed_loop` returns `jacobians = nothing` or `(DΦ, DΘ)` from the runtime `Bool` keyword `jacobians`, and its Jacobian closures widen `(DΦ, DΘ)` to `Tuple{Any, Any}`, so `@inferred` fails. |
| `K71` | `test/redistribution/method.jl:59` | `missing test` | The multi-dimensional rejection testset in `test/redistribution/method.jl` constructs test markers with unseeded `rand(2, 4)` calls from the global RNG. |
| `K72` | `test/redistribution/closedloop.jl:139-144` | `missing test` | `test/redistribution/closedloop.jl` tests mixed `Float32`/`Float64` inputs to `cotangent_lift_modes` only in `(Float32.(q), p)` order, so replacing `promote_type(eltype(q), eltype(p))` with `eltype(p)` survives. |

## Projection

| ID | Location | Kind | Summary |
|:--|:--|:--|:--|
| `K10` | `src/projection/targets.jl:105` | `found late` | `moser_targets` solves the five-point Poisson problem with a dense pseudo-inverse at ``O(M^3)`` cost rather than an ``O(M \log M)`` Fourier–cosine transform. |
| `K11` | `src/projection/targets.jl` | `defect` | For markers outside ``[-V, V]``, the density-interpolation flow of `projection_targets` sends targets far outside the box, where the density underflows and repeated remaps stop with zero target weight (or proceed as in `K18`). |
| `K12` | `src/projection/charge.jl` | `defect` | With one marker column at the centre of each cubic spline cell, the Hessian of `charge_reweight` is singular to round-off and stops with `converged = false`; `KickDriftRemap` and `NonSeparableRemap` still substitute `wc` with `charge_converged = false`. |
| `K16` | `src/projection/experiments/hole_filling.jl` | `found late` | With ``\beta = 10^{-3}``, `GaussNewton(; globalization = DogLeg())` does not reach a minimum of the weight-dependent hole-filling fit within the 40-iteration budget; published rows report the state at the budget. |
| `K18` | `src/projection/remap.jl:148` | `defect` | `remap` of `KickDriftRemap` and `NonSeparableRemap` checks only positivity of target weights; near-underflow weights pass, overflow the residual norm and objective to `Inf`, and produce `NaN` weights on the next remap. |
| `K19` | `scripts/standard/standard_experiments.jl` | `missing test` | Positive-density numbers for kick–drift and non-separable projection in the standard experiments are checked by `scripts/standard/standard_experiments.jl` only, not by `test/standard.jl`. |
| `K20` | `src/projection/parametrisation.jl:107` | `defect` | `kick_drift_map` and `remap_stages` on `KickDriftParametrisation` infer `Tuple{Any, Any}` because `_stage_functions` selects closures by runtime `variant::Symbol`, leaving `F0` and `F` inferred as `Any`. |
| `K21` | `src/projection/remap.jl:161` | `defect` | On `clustered_example`, density-interpolation targets in the tails receive weights down to ``3 \cdot 10^{-6}`` and the gauge step divides momentum errors by them, sending about a third of markers far outside ``[-V, V]``. |
| `K39` | `src/projection/targets.jl` | `found late` | `projection_targets` accepts any finite non-negative `target_exponent`; at large exponents (such as `10`), targets leave ``[-V, V]`` with zero weight, which `remap` subsequently refuses with `DomainError`. |
| `K40` | `src/projection/targets.jl` | `found late` | With a negative marker weight and `target_exponent > 0`, negative nodes of ``f_h`` throw a bare `DomainError` from `^` (for non-integer exponent) or a target-node `ArgumentError` (for exponent `1`) rather than naming the marker weights (see `K39`). |
| `K44` | `test/projection/example.jl:154` | `missing test` | The page tests in `test/projection/example.jl` do not check the overview's `HatProjection(16, 17)`, `target_exponent = 0.25`, and stage window, nor `target_exponent = 0.25` in `nonseparable.md`, `index.md`, and `README.md`. |
| `K45` | `test/projection/remap.jl:164` | `missing test` | The manual-examples testset in `test/projection/remap.jl` checks only `MAXITERS` for the home-page `NonSeparableRemap`, so dropping `target_exponent = 0.25` still passes. |
| `K53` | `src/projection/targets.jl:219-244` | `found late` | `projection_target_weights` does not guard offset axes, mismatched `xt`/`vt` lengths, mixed-sign `fval` with positive total, or non-finite inputs and non-positive `L`/`V`. |
| `K54` | `src/projection/targets.jl:235, 244` | `found late` | `projection_target_weights` normalises via `(sum(w) / total) .* raw_w`, whose intermediate ratio can overflow to `Inf` or underflow to `0.0` at extreme weight scales. |
| `K58` | `src/projection/structure.jl:193` | `found late` | `mean_field_step_frames` validates only the endpoints of `s`, leaving interior `s` outside `[0, 1]` or `NaN`, non-positive `every`, negative `hold`, empty `Z0`, and infinite `τ` unguarded. |
| `K59` | `src/projection/structure.jl:202` | `found late` | `mean_field_step_frames` slices `s[2:end]` with 1-based indexing, dropping elements or throwing `BoundsError` on 0-based `AbstractVector` inputs. |
| `K60` | `ext/ParticleRemappingMakieExt/projection.jl:236` | `found late` | `animate_mean_field_step` lacks guards for empty `frames` or `boundary`, non-finite or `±floatmax` coordinates, and `framerate <= 0`. |
| `K66` | `src/projection/structure.jl:198,203-204` | `defect` | `ensemble_implicit_midpoint` and `particle_implicit_midpoint` infer `Tuple{Any, Vector}` and `Any`, propagating `Any` SSA values into `mean_field_step_frames` (whose return type remains concrete). |

## SlicedRedistribution

| ID | Location | Kind | Summary |
|:--|:--|:--|:--|
| `K5` | `src/sliced/map.jl:164` | `docs` | `remap(::SlicedQuantileRemap, ·)` computes the squeeze multipliers ``\mu`` from the state by a predictor–corrector loop, so the map is canonical only for the frozen plan and ``\mu``. |
| `K6` | `src/sliced/squeeze.jl` | `found late` | In the 900-marker long-time experiment, the weight squeeze displaces markers by up to 3.46 from their anchors. |
| `K7` | `src/sliced/lift.jl` | `found late` | Each sliced lift assembles a dense ``N \times N`` Hessian and solves by LU at ``O(N^3)`` cost rather than exploiting its block-diagonal plus rank-one structure via Sherman–Morrison at ``O(\sum n_b^3)``. |
| `K27` | `src/sliced/diagnostics.jl:8` | `defect` | `periodic_wrap(x, Lx)` rounds a position a few ulp below ``-L_x`` up to ``L_x``, outside ``[-L_x, L_x)``. |
| `K46` | `ext/ParticleRemappingMakieExt/sliced.jl:204-205` | `found late` | `_animate_run` and `animate_long_time_run` pass zero-span limits to Makie `limits!` when `times[end] == 0.0` or all `empty` and `rstd` values are zero. |
| `K56` | `src/sliced/frames.jl:115` | `found late` | `lift_frames` validates only that `before.x` is an `AbstractVector`, leaving negative `frames_per_stage`, negative `hold`, mismatched plan length, zero weights/mass, and non-finite coordinates unguarded. |
| `K57` | `src/sliced/frames.jl:167` | `found late` | `position_plane_frames` indexes `mk.x[1, :]` and `mk.x[2, :]` with 1-based row indices, throwing `BoundsError` on 0-based `AbstractMatrix` markers. |
| `K61` | `src/sliced/frames.jl:125` | `found late` | `lift_frames` allocates its frame buffer from `before`, throwing `MethodError: Cannot convert` when `before` holds `SubArray` fields. |
| `K62` | `src/sliced/frames.jl:164` | `found late` | `position_plane_frames` builds its output with a comprehension over `frames`, returning an `OffsetVector` rather than a `Vector` for 0-based stage vectors. |
| `K63` | `src/sliced/frames.jl:122` | `found late` | `lift_frames` computes `m .* w .* v` and `p ./ (m .* w)` without scaling, overflowing to `Inf` or underflowing to `0` at extreme mass and weight scales. |
| `K64` | `test/sliced/frames.jl:235-242` | `missing test` | `test/sliced/frames.jl` tests 1D-1V refusal in `position_plane_frames` only on 100 markers, so dropping the `mk.x isa AbstractMatrix` guard survives. |
| `K65` | `test/sliced/frames.jl:185-233` | `missing test` | `test/sliced/frames.jl` does not test an empty typed vector of 1D-1V stages in `position_plane_frames`, so widening `A <: AbstractMatrix` in `_plane_stage_type` survives. |

## Common

| ID | Location | Kind | Summary |
|:--|:--|:--|:--|
| `K22` | `src/common/svg.jl:129` | `defect` | `_marker_styles` fails to separate equal weights with ``\lvert w \rvert \ge 2^{53}`` and overflows `(wa - lo) / (hi - lo)` at `±floatmax`, throwing `InexactError: Int64(NaN)`. |
| `K23` | `src/common/svg.jl:124` | `found late` | `_marker_styles` reassigns captured locals `wref` and `hi`, boxing both and inferring `Vector{T} where T<:Tuple{Vector, Any}`. |
| `K24` | `src/algorithm_figures.jl:188` | `found late` | `algorithm_svg` dispatches on runtime `Symbol` `key`, widening its intermediate stage `NamedTuple` to `Any` fields while keeping a concrete return type. |
| `K76` | `src/common/grids.jl:22` | `found late` | `PeriodicGrid(L, Ng)` underflows `Δx = float(L) / Ng` to `0.0` for subnormal `L < Ng * nextfloat(0.0)`, causing `cellof` to throw `InexactError` on `0.0 / 0.0`. |

## Standard test set

| ID | Location | Kind | Summary |
|:--|:--|:--|:--|
| `K25` | `src/standard/cases.jl:303` | `defect` | `stress_case(:S1; V)` integrates ``g(V)`` by a 10 000-cell midpoint rule, which loses accuracy on very large boxes and refuses ``V \gtrsim 4.2 \cdot 10^4``; benchmark boxes 2.5–4 are unaffected. |
| `K26` | `src/standard/cases.jl:130` | `not verified` | `wave_case` imposes no practical upper bound on `T` below `Int` step overflow, so huge `T` values would push indefinitely. |
| `K28` | `ext/ParticleRemappingVlasovMethodsExt/run.jl:20` | `found late` | `_growth_rate` fits ``\log W`` over the window without guarding non-finite or zero field energy, returning `rate = NaN` if a run fails at the window end or zeroes all weights. |
| `K29` | `ext/ParticleRemappingVlasovMethodsExt/run.jl:84` | `found late` | `run_pic` calls `maximum(abs, v)` outside its remap `try` block, throwing a raw reduction error if a custom remap returns zero markers. |
| `K30` | `ext/ParticleRemappingVlasovMethodsExt/bump_on_tail.jl:14` | `found late` | `bump_on_tail_case` converts `Int(N)` without an upper guard, throwing a raw `InexactError` for `N > typemax(Int)`. |
| `K31` | `src/standard/pic.jl:37` | `found late` | The P1 density evaluates ``v^2 \exp(-v^2 / 2)`` as `Inf * 0 = NaN` for ``\lvert v \rvert \gtrsim 1.34 \cdot 10^{154}``. |
| `K32` | `src/standard/failure_map.jl:188` | `found late` | `_window_rate` returns `NaN` when ``W = 0`` in the window, causing every `:growth` comparison to evaluate `false` and pass without recording a `:growth` failure. |
| `K33` | `src/standard/failure_map.jl:84` | `defect` | `_window_rate` duplicates the seven-line `_growth_rate` helper of `ext/ParticleRemappingVlasovMethodsExt/run.jl:20`. |
| `K34` | `scripts/standard/benchmark.jl:185` | `missing test` | No test observes that `benchmark_rows` forwards an entry's `warmup` flag to `run_case`, because tests do not assert wall times. |
| `K43` | `src/standard.jl:113` | `found late` | The positive density of W evaluates ``v^2 \exp(-v^2 / 1.4)`` as `NaN` for ``\lvert v \rvert \gtrsim 1.34 \cdot 10^{154}`` and throws `DomainError` in `sin` near `floatmax`. |
| `K47` | `src/standard.jl:262` | `found late` | `_box_stages` and `standard_frames(h)` use untyped comprehensions and return `Vector{Any}` on empty inputs. |
| `K48` | `src/standard.jl:309` | `found late` | `standard_frames(h)` checks only `h.remapped === nothing`, silently truncating mismatched snapshot/time lengths and returning `Vector{Any}` on empty snapshots. |
| `K49` | `src/standard.jl:304` | `found late` | `standard_frames(case, method, result; run)` throws `ArgumentError: offset arrays are not supported` in `vcat` when `run.snapshots` or `run.times` are 0-based `AbstractVector`s. |
| `K50` | `ext/ParticleRemappingMakieExt/standard.jl:14` | `found late` | `animate_standard(path, h)` computes `ceil(2 * m) / 2`, overflowing `vlim` near `floatmax / 2` and silently falling back to `1.0` when `m` is `NaN`. |
| `K51` | `test/standard.jl:203-270` | `missing test` | Every snapshot time tested in `test/standard.jl` is a multiple of `0.5`, so mutating `round(t; digits = 2)` to `digits = 1` in `standard_frames` survives. |
| `K52` | `docs/src/figures.md:56` | `docs` | The opening sentence of `## Inventory` in `docs/src/figures.md` omits `X2` from the list of standard pictures even though the table and coverage paragraph include it. |
| `K74` | `test/standard/results.jl:897` | `found late` | The `V = ...` negative lookahead `(?![\d.])` in `test/standard/results.jl` rejects an un-backticked sentence-ending period such as `"V = 4."`; `docs/src/standard.md` wraps box expressions in backticks. |
| `K77` | `test/standard/pic.jl:387-417` | `missing test` | Skewed Bhatia–Davis 1-ULP regression tests (`mk64_lo`, `mk64_hi`, `mk32_bd`) in `test/standard/pic.jl` assert velocity box containment and positive weights but omit moment-conservation assertions. |

## Manual

| ID | Location | Kind | Summary |
|:--|:--|:--|:--|
| `K55` | `docs/src/background.md:98` | `docs` | `empty_cells` in `docs/src/background.md` counts markers with ``\lvert v \rvert \ge 4`` outside the grid as extra occupied cells, yielding negative empty-cell counts `-8` and `-12`. |
| `K73` | `scripts/check_notes_sync.jl:283` | `found late` | `strip_fenced_code` treats a Markdown line starting with an inline triple-backtick code span as an unclosed fence and suppresses subsequent lines; 0 lines in `docs/src/**/*.md` hit this. |
| `K75` | `scripts/check_notes_sync.jl:356` | `found late` | `extract_docs_citations` does not match `DocumenterCitations` style-override syntax `[Key](@cite%numeric%)`; 0 lines in `docs/src/**/*.md` use `@cite%`. |
