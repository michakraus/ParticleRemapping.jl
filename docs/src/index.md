# ParticleRemapping.jl

```@meta
CurrentModule = ParticleRemapping
```

*Symplectic remapping, projection, and redistribution of weighted particle-in-cell markers.*

Particle-in-cell (PIC) methods discretise the Vlasov phase-space density ``f(x, v, t)`` by an
ensemble of ``N`` weighted markers ``(x_a, v_a, w_a)``. Under nonlinear self-consistent or
external fields, phase mixing stretches any regular initial loading into fine filaments and opens
under-sampled regions (**holes**), inflating the statistical noise of every grid moment.
Classical PIC remapping restores an even marker distribution by depositing the particles onto a
phase-space grid and resampling, which introduces numerical diffusion and destroys the discrete
Hamiltonian structure of the marker system.

This package and its manual address one foundational question in geometric kinetic plasma
simulation: **which redistributions of weighted markers preserve the canonical symplectic
structure of the marker ensemble, and what can they achieve?**

The answer rests on a single geometric identity. In Low's phase-space action discretised with
weighted markers, marker ``a`` carries canonical momentum ``p_a = m w_a v_a``, where ``m`` is
the species mass. Rescaling a marker's velocity and weight inversely at fixed ``(x_a, p_a)``
leaves the canonical coordinates untouched. The [factorisation lemma](@ref factorisation-lemma)
proves that *every* symplectic redistribution splits into a canonical map ``\psi`` on
``(x, p)`` followed by a free choice of new weights (a [gauge step](@ref gauge-step)). At the
same time, [Liouville's theorem](@ref liouville-holes) implies that any single canonical map
applied identically to all markers preserves the canonical volume of every hole. Overcoming this
obstruction requires either changing the weights, moving markers with a weight-dependent
Hamiltonian, or coupling the markers beyond a mean field. The manual develops four constructions
that explore these routes systematically.

## Structural taxonomy of the four constructions

The table below summarises the mathematical structure, exact invariants, hole-filling mechanism,
and ``3\text{D}3\text{V}`` scaling of the four constructions implemented in `ParticleRemapping.jl`.
The [Comparison and open questions](@ref comparison) chapter gives the full side-by-side
benchmark results and detailed operation counts.

| Construction | Symplectic form preserved | Exact invariants | Frozen vs. closed-loop symplecticity | Hole filling in ``(x, p)`` vs. ``(x, v)`` | ``3\text{D}3\text{V}`` scaling |
|:--|:--|:--|:--|:--|:--|
| **[Hamiltonian particle projection](@ref projection-index)** ([`Projection`](@ref)) | ``\omega`` on ``(x, p)`` and ``\omega_N`` on ``(x, v, w)`` | ``P``, total weight; grid charge with charge-conserving reweighting | Open-loop (symplectic for frozen fitted parameters ``\theta``; closed-loop defect measured by the [closed-loop identity](@ref closed-loop-identity)) | Fills holes in ``(x, p)`` and ``(x, v)`` when input weights vary (``\operatorname{div} u = \{W, \partial_w \Psi\}``); cannot shrink ``(x, p)`` holes for equal weights | Stages work in any ``d``, but the ``2d``-dimensional hat grid (``\sim 10^9`` nodes) and tensor-product stage basis bind first; routes use low-rank target weights and sparse or low-rank stages |
| **[Spline-projection redistribution](@ref redistribution-overview)** ([`Redistribution`](@ref)) | ``\omega`` on ``(x, p)`` and ``\omega_N`` on ``(x, v, w)`` | ``P``, total weight (positive KKT spline weights) | Open-loop (symplectic for frozen solved parameters ``\theta``; closed-loop symplectic only under a [variational closure](@ref variational-closure)) | Preserves ``(x, p)`` hole volume (even pairwise Hamiltonians are mean-field); fills holes in ``(x, v)`` through non-uniform KKT weights and area-preserving stretching | ``O(N^2)`` pair sums and pairwise tensor-product spline basis (``N_\theta \sim 10^9``) bind first; coarse collective Fourier-moment basis reduces ``N_\theta`` |
| **[Gauge rezoning](@ref remap-gauge)** ([`Remapping`](@ref)) | ``\omega`` and ``\omega_N`` (identity on ``(x, p)``) | ``x``, ``p``, ``P``, grid current ``j_i``; constrained grid charge ``\rho_i`` and kinetic energy | **Closed-loop symplectic** for arbitrary state-dependent stretches ``\lambda(x, v, w) > 0`` | Identity on ``(x, p)`` (cannot fill holes in ``x``); redistributes velocities along rays in ``(x, v)`` via non-uniform weights | Diagonal marker Hessian; Schur complement on ``n_K N_g^d`` multipliers has a sparse ``27``-node stencil in ``3\text{D}`` (dense solve is the current bottleneck) |
| **[Canonical transport](@ref remap-transport)** ([`Remapping`](@ref)) | ``\omega`` and ``\omega_N`` | ``P`` when ``\psi`` conserves ``P``; represented density up to quantile error | Open-loop for a prescribed ``\psi`` (closed-loop symplectic if ``\psi`` is state-independent) | Single-marker ``\psi`` moves but cannot shrink ``(x, p)`` holes; weight matching requires sign-resolved current preservation | Continuum matching holds along velocity rays; discrete matching in ``d > 1`` requires direction bins and remains open |
| **[Sliced redistribution](@ref sliced-overview)** ([`SlicedRedistribution`](@ref)) | ``\omega`` on ``(x, p)`` and ``\omega_N`` on ``(x, v, w)`` | ``P``, total weight | Open-loop (symplectic for frozen slices and squeeze multipliers ``\mu``) | Couples markers through order-based quantile slices and weight squeeze; fills holes in ``(x, p)`` and ``(x, v)`` even for equal weights | Implemented in any ``d`` per axis; dense ``N \times N`` lift solves and ``O(N^2)`` kernel density ratio bind first, and per-axis slices miss cross-axis correlations |

## Practitioner decision guide

No single construction satisfies every requirement simultaneously; each trades exact invariants,
hole-filling reach, state dependence, and dimensional cost against the others. Use the regime
map below to select a starting method and inspect its caveats before running a simulation.

| Simulation regime | Recommended starting construction | Key caveats and requirements |
|:--|:--|:--|
| **Equal-weight (importance-sampled) markers with severe ``(x, v)`` holes** (e.g. empty quadrants or filamented shear layers) | [Sliced redistribution](@ref sliced-overview) | Weight-dependent Hamiltonians cannot compress equal-weight ensembles (``\nabla W = 0``), and gauge rezoning cannot move positions. Sliced redistribution couples markers by order and fills holes in any ``d``, but weights follow a kernel estimate and the map is open-loop symplectic for frozen slices and multipliers. |
| **Uniformly loaded (weighted) markers with moderate clustering and a smooth target density** | [Hamiltonian particle projection](@ref projection-index) (kick–drift or non-separable stages) | Uses ``\nabla W \neq 0`` to compress marker density directly; non-separable stages avoid the opposite-velocity expansion of separable kicks. Requires a positive density on the box (or a dynamical low-rank density) and a nonlinear least-squares fit. |
| **Strict conservation of grid charge, grid current, and kinetic energy, with velocity-space clustering only** | [Gauge rezoning](@ref remap-gauge) | The only construction that is closed-loop symplectic for state-dependent parameters and preserves grid charge, grid current, and kinetic energy simultaneously. Positions ``x_a`` and velocity signs are unchanged, so spatial holes remain open and the Newton homotopy terminates at a fold for extreme target stretches. |
| **Exact density reproduction after a known canonical deformation ``\psi``** | [Canonical transport](@ref remap-transport) | Recovers exact consistency with a target density up to current-quantile discretisation error. Admissibility requires ``\psi`` to preserve the sign-resolved current profile, and folded velocity–momentum sheets must be treated layer by layer. |
| **Small-``N`` ensemble requiring exact target matching, positive weights, and exact ``(W, P)``** | [Spline-projection redistribution](@ref redistribution-overview) | Solves a single linear system for the pairwise Hamiltonian parameters and uses a KKT spline projection for positive weights. Default parameters target small ensembles (``N \sim 16``); large ``N`` faces caustic / contraction limits and ``O(N^2)`` pair costs. |
| **Higher dimensions (``2\text{D}2\text{V}``–``3\text{D}3\text{V}``) under a tight runtime budget** | [Sliced redistribution](@ref sliced-overview) (per-axis) or kick–drift [Hamiltonian particle projection](@ref projection-index) with low-rank targets | Per-axis sliced redistribution already runs in arbitrary ``d`` (at dense ``O(N^3)`` lift cost unless replaced by block-diagonal plus rank-one solves); ``3\text{D}3\text{V}`` grid-based projection and pairwise splines require sparse or low-rank discretisations ([Higher dimensions](@ref comparison-higher-dimensions)). |

## The manual

The manual is structured as a self-contained graduate tutorial followed by four construction
chapters, a cross-method comparison, and full verification and API references.

**Foundations.**

1. [Background](background.md) derives the Vlasov–Poisson system, weak-form marker consistency,
   phase mixing and filamentation, situates symplectic remapping in the classical PIC literature,
   states the four requirements (R1)–(R4), and provides the shared [Notation](@ref notation)
   glossary.
2. [Canonical structure of weighted markers](symplectic.md) derives the discrete marker
   Lagrangian and Hamilton's equations from Low's action, reviews exterior calculus in matrix
   form, establishes the [factorisation lemma](@ref factorisation-lemma) and the three forms of
   symplecticity, works through a 2-marker gauge step by hand, and closes with exercises.
3. [Symplectic redistribution](@ref obstructions) proves the five structural obstructions that
   govern every construction: finite marker sets, [Liouville's theorem](@ref liouville-holes)
   and mean-field persistence, [weight-dependent compressibility](@ref weight-dependent-hamiltonians),
   the [velocity–momentum fold](@ref velocity-momentum-fold), and
   [state-dependent parameters](@ref state-dependent-parameters) with the closed-loop identity
   and variational closure, illustrated by hand-calculable examples and exercises.
4. [Standard experiments](@ref standard-experiments) defines the common benchmark suite
   (checkerboard, long-time two-wave run, and self-consistent PIC test cases) and failure map
   applied uniformly to every construction.
5. [One example, every method](@ref basic-example) runs every construction on the same basic
   two-wave marker set with stage-by-stage animations so their mechanisms can be compared
   directly.

**Constructions.**

1. [Hamiltonian particle projection](@ref projection-index) ([`Projection`](@ref)): kicks and
   drifts, or non-separable stages, of a weight-dependent Hamiltonian, fitted to target points
   of a density-interpolation flow, with charge-conserving reweighting and target weights from a
   dynamical low-rank density.
2. [Spline-projection redistribution](@ref redistribution-overview)
   ([`Redistribution`](@ref)): one symplectic step of a translation- and permutation-invariant
   pairwise spline Hamiltonian, whose parameters solve a linear system, with weights from a
   positive, moment-compatible KKT spline projection.
3. [Gauge rezoning and canonical transport](@ref remap-overview) ([`Remapping`](@ref)): the two
   extreme cases of the factorisation in ``1\text{D}1\text{V}``. Gauge rezoning keeps positions
   and momenta fixed and solves a constrained optimisation for the velocity stretches, conserving
   grid charge and kinetic energy. Canonical transport applies a prescribed canonical map and
   assigns consistent weights by current-quantile matching.
4. [Sliced redistribution](@ref sliced-overview) ([`SlicedRedistribution`](@ref)): explicit
   sliced quantile cotangent lifts combined with a canonical weight squeeze.

Every construction chapter follows the same layout:

- an **overview** with step-by-step SVG diagrams, an interactive step player on a small example,
  and the chapter's canonical example rendered with the same four standard views (before/after,
  stage sequence, animation, and conservation report);
- the **theory pages** deriving the mathematical properties and discretisations;
- the **algorithm** page giving the full step-by-step specification;
- the **numerical experiments** running the [standard experiments](@ref standard-experiments)
  plus construction-specific and hole-filling studies;
- **properties, limitations, and higher dimensions**, including ``3\text{D}3\text{V}`` cost
  analyses and open questions.

**Closing chapters.**

- [Comparison and open questions](@ref comparison) documents the non-symplectic reference
  baselines ([Previous methods](@ref comparison-previous-methods)), compares all constructions
  across the standard benchmark suite, conserved quantities, structural limits, and
  ``3\text{D}3\text{V}`` bottlenecks ([Comparison](@ref comparison)), and collects open research
  problems ([Open questions](@ref open-questions)).
- [Verification](@ref verification) documents every test file and reproduction script, the
  numerical checks against the four research notes, and the
  [Known issues](@ref verification-known-issues) appendix summarising active repository issues.
- [Library](library.md) documents the public API, one page per module.
- [Figures and animations](@ref figures) states the visual style conventions and inventories
  every figure and animation in the manual and notes.
- [References](references.md) collects the verified bibliography across geometric PIC methods,
  classical particle remapping, optimal transport, splines, and numerical optimisation.

## Quick start

A marker set is a [`Markers`](@ref) object holding positions, velocities, weights, and the
species mass. The common layer computes canonical momenta and ensemble invariants:

```@example home
using ParticleRemapping
mk = Markers([0.3, 1.2, 2.0], [0.5, -1.0, 2.0], [0.2, 0.5, 0.3]; m = 2.0)
(p = momentum(mk), P = total_momentum(mk), kinetic = kinetic_energy(mk))
```

Every construction defines a method type that [`remap`](@ref) applies to a marker set, returning
a [`RemapResult`](@ref) containing the new markers and method diagnostics. Calling
[`conservation_report`](@ref) reports the changes in conserved quantities (and, when given a
grid, in grid charge, current, and kinetic energy). Each snippet below runs the overview example
of its chapter.

Hamiltonian particle projection with non-separable stages on the 144 markers of the two-wave
example ([`wave_example`](@ref ParticleRemapping.wave_example)), using ``16 \times 17`` hat
functions toward the target marker density ``g \propto f_h^{1/4}``; `objective_ratio` is the
fitted objective relative to the identity and `code` is the solver return code (`MAXITERS` after
a budget of 5 iterations):

```@example home
prob = wave_example()
method = NonSeparableRemap(; L = prob.L, V = prob.V, nξ = 6, nv = 7, nℓ = 3,
    projection = HatProjection(16, 17), maxit = 5,
    density = (xs, vs) -> prob.density.(xs, vs), target_exponent = 0.25)
r = remap(method, prob.markers)
(objective_ratio = r.info.objective_ratio, code = r.info.status.code,
    report = conservation_report(prob.markers, r.markers))
```

Spline-projection redistribution of 16 clustered markers; `target_error` is the scaled distance
of the final canonical state from the relaxed targets:

```@example home
ex = redistribution_example()
r = remap(SplineRedistribution(), ex.markers)
(target_error = r.info.target_error, report = conservation_report(ex.markers, r.markers))
```

Gauge rezoning of 6400 clustered markers with exact constraints on grid charge and kinetic
energy:

```@example home
s = gauge_rezoning_setup()
r = remap(s.method, s.markers)
conservation_report(s.markers, r.markers; grid = s.grid)
```

Current-quantile matching after the identity map for 20000 markers sampled from a perturbed
Maxwellian; the new weights reproduce the target density up to the quantile error:

```@example home
q = quantile_matching_setup(; N = 20_000)
r = remap(q.identity, q.markers)
conservation_report(q.markers, r.markers; grid = q.grid)
```

Sliced redistribution of 900 markers after 500 time steps in a two-wave electric field:

```@example home
using CairoMakie
mk = electric_wave_simulation(electric_wave_markers()).markers
r = remap(SlicedQuantileRemap(), mk)
plot_remap(mk, r.markers; period = (-π, π),
    titles = ("(a) after 500 steps in the field", "(b) after the sliced remap"))
```

Plotting functions such as [`plot_remap`](@ref) require a Makie backend; `using CairoMakie`
loads the `ParticleRemappingMakieExt` extension automatically.

## Running the tests, the scripts, and the documentation

The repository maintains three auxiliary environments (`test`, `scripts`, and `docs`) beside the
package itself. From the package root:

```
julia --startup-file=no --project=test test/runtests.jl            # all test groups (parallel)
julia --startup-file=no --project=test test/runtests.jl core       # fast unit and functional tests
julia --startup-file=no --project=test test/runtests.jl quality    # Aqua and ExplicitImports
julia --startup-file=no --project=test test/runtests.jl slow       # algorithm figures and benchmarks
julia --startup-file=no --project=test test/remapping/gauge.jl     # one test file
julia --startup-file=no --project=scripts scripts/sliced/verify_sliced_redistribution.jl
julia --startup-file=no --project=scripts scripts/projection/make_figures.jl
julia --startup-file=no --project=docs docs/make.jl                # build this manual
```

`test/runtests.jl` executes every test file in isolation through `ParallelTestRunner`, organised
into the three groups declared in `test/ci-groups.toml`: `core` (fast unit, invariance,
conservation, and reduced-size functional experiment tests), `quality` (`Aqua` and
`ExplicitImports`), and `slow` (algorithm figures and standard-benchmark checks). Full-resolution
scripts that reproduce every published table and figure live in `scripts/<construction>/` and
`scripts/standard/` and run under `--project=scripts`. See [Verification](@ref verification) for
the complete inventory.
