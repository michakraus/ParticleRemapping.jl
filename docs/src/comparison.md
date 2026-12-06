# [Comparison](@id comparison)

```@meta
CurrentModule = ParticleRemapping
```

The four symplectic constructions answer the same question with different choices of the canonical
map ``\psi`` and the new weights ([the constructions](@ref constructions)). This page sets them
side by side against the non-symplectic reference baselines detailed in
[Previous methods](@ref comparison-previous-methods): what each moves, what it conserves exactly,
what it requires, how each behaves in single remaps and long-time self-consistent PIC runs, and
what binds first in ``3\text{D}3\text{V}``. Remaining research problems are collected in
[Open questions](@ref open-questions). No construction is ranked above the others; each table row
records a structural property or benchmark condition, and which property dominates depends on the
kinetic simulation that calls the remap. The overview page of each chapter displays its remap with
the same four views ([standard pictures](@ref figures) S1, S2, A1, and T1) on its canonical
example.

## [Results of the standard experiments](@id comparison-standard)

Every construction remaps the same cases of the [standard test set](@ref standard-test-set)
([standard experiments](@ref standard-experiments)); the page *Numerical experiments* of each
chapter presents the figures and detailed measures on the checkerboard `hole_case(; k = 2)` and the
long run `wave_case(; N = 900, T = 25)`. The table below lists, per construction, the
[failure-map](@ref standard-failure-map) class on each family at its default point, from the run of
2026-12-04, Julia 1.13.4, ParticleRemapping 0.1.0 and VlasovMethods 0.5.1. Each class names the
first condition violated in the priority order of the failure map, and `pass` marks a row that
satisfies every condition at that seed. The columns are: W, `wave_case(; N = 900, T = 25)` at seed
0 on ``V = 3``; C, `hole_case(; k = 2)` at seed 505; E, `lattice_case()`, the plain 144-marker
lattice; S1 with 144 markers at seed 0 on ``V = 4``; S2 with 144 markers; S3 with 144 markers at
seed 0; S4 with 144 markers on ``V = 3.5``; P1, `two_stream_case()`, 900-marker lattice with
remapping every 40 steps; and P2, `bump_on_tail_case()`, ``10^4`` markers at seed 1234 with
remapping every 50 steps. "—" marks inapplicable combinations: `:represented` applies only to W and
C, canonical transport and `:grid_exact` do not run on P, and spline-projection redistribution runs
on P at 900 markers only. `:grid_lumped` and `:grid_exact` are non-symplectic reference resamples
that conserve total weight only.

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

The failure patterns follow directly from the [obstructions](@ref obstructions). Gauge rezoning and
canonical transport with ``\psi = \mathrm{id}`` preserve every position ``x_a`` and every velocity
sign, so empty quadrants in the checkerboard remain empty in ``x``. Hamiltonian particle projection
on equal-weight markers reduces to a single area-preserving diffeomorphism: it fills quadrants only
by folding the occupied region rather than shrinking the empty canonical volume, and it requires a
strictly positive density across the box. Sliced redistribution couples markers by rank order and
fills holes regardless of input weights, yet its weights follow a kernel density estimate rather
than a prescribed target density. Spline-projection redistribution couples markers through a
pairwise Hamiltonian, but its default relaxation and contraction regime target small ensembles
(``N \sim 16``; see its [experiments page](@ref rd-experiments)). The class `outside` flags any
marker leaving the velocity box; the [failure map](@ref standard-failure-map) details the full
sweep over sizes, seeds, and boxes.

### Long-time self-consistent PIC comparison

The single-remap table above tests geometric behaviour on one step, whereas practical kinetic
simulations execute hundreds of plasma periods with repeated remaps. The
[long-time PIC baseline](@ref standard-long-time-pic) (`docs/src/assets/standard/P_long/summary.csv`,
from the long-time PIC baseline (2026-12-05, Julia 1.13.4, ParticleRemapping 0.1.0, VlasovMethods
0.5.1)) evaluates repeated remaps across nonlinear Landau damping (`landau`, ``T = 250``, 10
remaps), two-stream saturation (`two_stream`, ``T = 300``, 12 remaps), and bump-on-tail saturation
(`bump_on_tail`, ``T = 200``, 10 remaps), comparing symplectic constructions (`gauge`, `sliced`,
`nonseparable`) against the unremapped baseline (`none`), naive grid resampling (`grid_lumped`),
and non-symplectic moment-preserving merging/splitting (`moment_merge_split`,
[`MomentMergeSplit`](@ref)).

The central lesson of the long-time baseline is that **symplecticity alone does not bound energy
drift** when a remap omits kinetic-energy and grid-charge constraints:

- **`gauge` (closed-loop symplectic, constrained charge and kinetic energy):** maintains relative
  energy drift of ``1.45 \cdot 10^{-4}`` to ``7.64 \cdot 10^{-4}`` across all three cases,
  comparable to the unremapped leapfrog run (`none`: ``5.09 \cdot 10^{-5}`` to
  ``8.27 \cdot 10^{-4}``), and keeps bump-on-tail momentum drift near baseline (``0.0659`` vs
  ``0.0644``). Because it cannot relocate positions, it compensates via large velocity stretches in
  sparse tails (`max |v|` up to ``78.1`` in `landau`, up to 56 markers outside the box) and raises
  the late-time bump-on-tail field energy mean (``1.48`` vs ``0.583``).
- **`moment_merge_split` (non-symplectic, exact weight, momentum, kinetic-energy, and linear-hat
  charge conservation):** keeps relative energy drift to ``1.50 \cdot 10^{-3}``–``3.77 \cdot 10^{-3}``
  with zero markers leaving ``[-V, V]`` (`outside_max = 0`), matches the unremapped bump-on-tail
  saturation level (``0.582`` vs ``0.583``), and runs in ``0.0228``–``0.182`` s total remap time.
  Its trade-offs are loss of the discrete symplectic form and larger momentum drift on
  `bump_on_tail` (``0.398`` vs ``0.0644``) from the cubic-spline vs linear-hat field mismatch.
- **`grid_lumped` (non-symplectic, total weight only):** stays inside ``[-V, V]`` at
  sub-millisecond remap cost (``2.82 \cdot 10^{-4}``–``7.31 \cdot 10^{-4}`` s), but accumulates
  ``70 \%``–``121 \%`` relative energy drift and severely damps bump-on-tail saturation
  (``\overline{W}_{\mathrm{late}} = 0.0441`` vs ``0.583``).
- **`sliced` and `nonseparable` (open-loop symplectic at frozen parameters, no kinetic-energy or
  charge constraints):** despite preserving ``\omega`` for frozen parameters, repeated remaps
  introduce uncompensated kinetic-energy and charge jumps that accumulate ``176 \%``–``325 \%``
  relative energy drift for `sliced` and ``306 \%``–``1791 \%`` for `nonseparable` (on `landau` and
  `two_stream`), along with heavy tail excursions (up to 200 and 286 markers outside ``[-V, V]``
  respectively) and damped late-time saturation for `sliced`.

Combining closed-loop symplecticity, bounded velocities, spatial hole filling, and exact energy and
charge conservation simultaneously remains an open algorithmic challenge.

## Moved and kept quantities

| | [Hamiltonian particle projection](@ref projection-index) | [spline-projection redistribution](@ref redistribution-overview) | [gauge rezoning](@ref remap-gauge) | [canonical transport](@ref remap-transport) | [sliced redistribution](@ref sliced-overview) |
|:--|:--|:--|:--|:--|:--|
| dimension in the package | 1D-1V (stages in any ``d``) | 1D-1V | 1D-1V | 1D-1V | any ``d``, per axis |
| ``\psi`` | kicks and drifts, or non-separable stages, of a weight-dependent Hamiltonian | one step (or substeps) of a pairwise spline Hamiltonian | identity | a given canonical map | sliced quantile cotangent lifts and a linear weight squeeze |
| positions | moved by ``\psi`` | moved by ``\psi`` | unchanged | moved by ``\psi`` | moved by ``\psi`` |
| new weights | target weights from a projected or low-rank density, or charge-conserving | weighted KKT spline projection at the targets | stretches ``\lambda_a`` from a constrained optimisation | current-quantile matching | ``w_{\mathrm{ref}} \mu_a`` from the squeeze multipliers |
| ``\omega`` | exactly, for fixed parameters | exactly, for fixed parameters | exactly, for any state dependence | exactly, for a fixed ``\psi`` | exactly, for frozen slices and multipliers |
| total momentum ``P`` | exactly | exactly | exactly | exactly when ``\psi`` keeps it | exactly |
| total weight | exactly | exactly | exactly (moment ``k = 0``) | up to the quantile error | exactly |
| grid charge | not kept; exactly with charge-conserving reweighting | not kept | exactly (constraint) | up to the quantile error | not kept |
| kinetic energy | not kept (constraint not implemented in the fit) | not kept | exactly (constraint) | up to the quantile error | not kept |
| represented density | consistent with ``f_h`` up to fit residual | consistent with KKT projection at targets | in the constrained moments | consistent with target density, up to quantile error | through the multipliers, approximately |

## Requirements of each construction

| | needs | computed from the markers |
|:--|:--|:--|
| Hamiltonian particle projection | a box, a hat projection, a B-spline parametrisation of the stages, a regularisation | target points (density-interpolation flow), parameters (least-squares fit), consistent target weights |
| spline-projection redistribution | a box, a phase-space spline basis, relaxation parameters, a pairwise spline basis | relaxed targets, KKT weights, parameters (one linear solve per step) |
| gauge rezoning | a grid, constrained moment set ``\mathcal{K}``, target stretches | stretches via Newton homotopy |
| canonical transport | a grid, an admissible canonical map, a target density | cumulative currents and their quantiles per cell |
| sliced redistribution | a box, slice counts ``B_v`` and ``B_x`` (dividing ``N``), lift and kernel parameters | slices and anchors, squeeze multipliers (predictor–corrector loop) |

## Limits of each construction

Each chapter analyses its own limits on its *Properties, limitations and higher dimensions* page,
with implementation issues catalogued in [Known issues](@ref verification-known-issues). The core
structural limits across the five methods are:

- **Hamiltonian particle projection.** Effective compressibility requires varying input weights
  ([weight-dependent Hamiltonians](@ref weight-dependent-hamiltonians)); with separable stages, a
  kick compressing markers at one velocity expands them at the opposite velocity, which
  [non-separable stages](@ref projection-nonseparable) avoid at higher per-stage cost. Target
  weights must stay strictly positive, which fails when hats are finer than the marker spacing.
  Details: [limitations](@ref projection-limitations).
- **Spline-projection redistribution.** The forward symplectic step reaches its targets on the
  identity-connected branch when the contraction bound holds; the verification set-up exceeds the
  sufficient bound and uses substeps ([the parameter solver](@ref rd-solver)). Default relaxation
  parameters target the 16-marker set-up; at larger ``N`` pairwise repulsion sends targets outside
  the box and the step can miss its targets without throwing
  ([verification set-up](@ref rd-setup), [hole filling](@ref rd-holes),
  [standard experiments](@ref rd-experiments), [limitations](@ref redistribution-limitations)).
- **Gauge rezoning.** Velocities move strictly along rays at fixed positions ``x_a``, so spatial
  holes cannot be filled. Continuation terminates at a fold when extreme target stretches have no
  feasible multiplier ([one constraint in closed form](@ref remap-charge-example)). The current
  Schur-complement solver forms a dense matrix rather than exploiting block-tridiagonal sparsity.
  Details: [limitations](@ref remapping-limitations).
- **Canonical transport.** A consistent weight field exists if and only if ``\psi`` preserves the
  sign-resolved current profile, and a smooth canonical map cannot in general equidistribute
  markers ([the limit of equidistribution](@ref remap-limit)). Folded velocity–momentum sheets must
  be handled layer by layer ([the fold](@ref velocity-momentum-fold)). Details:
  [limitations](@ref remapping-limitations).
- **Sliced redistribution.** Symplecticity holds for frozen slices and multipliers, while the
  multipliers are estimated from the state. The weight squeeze can displace markers substantially
  from their anchors in long runs, and each lift currently solves a dense ``N \times N`` linear
  system instead of a block-diagonal plus rank-one solve ([cost](@ref sliced-cost-3d3v)). Details:
  [limitations](@ref sliced-limitations).

Every construction except gauge rezoning computes state-dependent parameters and is symplectic only
for frozen parameters; gauge rezoning stays closed-loop symplectic for arbitrary state-dependent
stretches ([parameters that depend on the state](@ref state-dependent-parameters)). The two
constructions of the remapping chapter also compose directly: current-quantile matching supplies
target stretches for gauge rezoning ([combining the two constructions](@ref remap-comparison)).

## [Higher dimensions](@id comparison-higher-dimensions)

Every structural theorem holds in ``d`` spatial dimensions; the discretisation and computational
bottlenecks diverge rapidly as ``d`` increases. Each chapter derives exact operation counts on its
*Properties, limitations and higher dimensions* page from a package script verified at ``d = 1``.
The table collects what binds first in ``3\text{D}3\text{V}``.

| | in the package | what binds first in ``3\text{D}3\text{V}`` | route derived in the chapter |
|:--|:--|:--|:--|
| [Hamiltonian particle projection](@ref projection-higher-dimensions) | stages in any ``d``, rest in 1D-1V | ``2d``-dimensional hat grid (``1.2 \cdot 10^9`` nodes), dense Poisson pseudo-inverse, and stage parameters (``3.1 \cdot 10^6`` kick–drift, ``2.4 \cdot 10^8`` non-separable) with dense fit Jacobian | FFT/DCT Poisson solver, dynamical low-rank target weights, adjoint gradients with L-BFGS or matrix-free Gauss–Newton, sparse or low-rank stage basis |
| [spline-projection redistribution](@ref redistribution-higher-dimensions) | 1D-1V | pairwise tensor-product basis (``N_\theta \approx 3 \cdot 10^9``), ``O(N^2)`` pair sums, dense ``2Nd \times 2Nd`` Newton Jacobian | coarse collective (Fourier-moment) basis with Tikhonov solve and fold branch recovery; cut-off kernel relaxation |
| [gauge rezoning](@ref remapping-higher-dimensions) | 1D-1V | Schur complement on ``n_K N_g^d`` multipliers: dense LU (lower bound on current dense `pinv`) takes ``1.9 \cdot 10^{14}`` flops at ``N_g = 32``, ``n_K = 2`` | sparse solver exploiting the 27-node 3D stencil; per-marker stretch and diagonal Hessian stay ``O(N)``; stretches still preserve velocity direction |
| [canonical transport](@ref remapping-higher-dimensions) | 1D-1V | discrete matching: continuum matching holds along velocity rays, whereas no exact discrete ray pairing exists | direction bins, radial cumulative current, canonical maps preserving direction-resolved current |
| [sliced redistribution](@ref sliced-higher-dimensions) | any ``d``, per axis | dense ``N \times N`` lift solves, ``O(N^2)`` kernel density ratio (only ``1.6 \cdot 10^{-4}`` markers per kernel volume at ``N = 900``), and cross-axis correlations missed by per-axis slices | block-diagonal plus rank-one Sherman–Morrison lift solves; dimension-scaled kernel widths; conditioned or rotated-frame lifts |
