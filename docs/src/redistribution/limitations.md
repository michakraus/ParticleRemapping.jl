# [Properties, limitations and higher dimensions](@id rd-limitations-page)

```@meta
CurrentModule = ParticleRemapping.Redistribution
```

This page summarises the exact structural properties of spline-projection redistribution,
catalogues its practical limitations and open research questions, and analyses its computational
complexity in ``d`` spatial dimensions (in particular 3D-3V).

## [Properties](@id redistribution-properties)

| quantity | status |
|:--|:--|
| symplectic form ``\omega_N`` | exact for frozen parameters: every implicit midpoint or symplectic Euler step at fixed ``\theta`` is symplectic, and so is any composition of substeps followed by the gauge step ([parameter solver](@ref rd-linear-parameter-solver), [factorisation lemma](@ref factorisation-lemma)); the state-dependent target-matching closed loop ``\theta = \Theta(z)`` is not symplectic (defect ``0.396`` in [Control E](@ref rd-closed-loop)) |
| total weight | exact: the weighted KKT projection constrains ``\sum_a \bar{w}_a`` identically ([KKT projection](@ref rd-kkt-projection), [example](@ref rd-experiments-standard)) |
| total momentum ``P`` | exact when the forward Newton solve converges: Noether's identity holds for every ``\theta`` on ``[-p_{\mathrm{scale}}, p_{\mathrm{scale}}]^{Nd}``, and the KKT projection enforces discrete compatibility ([KKT projection](@ref rd-kkt-projection), [schemes](@ref rd-experiments-schemes)); lost if Newton diverges (``0.165`` in [hole filling](@ref rd-holes)) |
| kinetic energy | not conserved: no constraint holds it; changes by ``0.1323`` of ``1.0812`` in the [example](@ref rd-experiments-standard) |
| grid charge | not conserved: no constraint holds it |
| grid current | not conserved: no constraint holds it |
| represented density (consistency) | target weights satisfy ``\bar{w}_a = \Delta\bar{\Omega}_a f_h^{\mathrm{KKT}}(\bar{x}_a, \bar{v}_a)`` from the positive lumped spline corrected to discrete mass and momentum ([KKT projection](@ref rd-kkt-projection)); markers sit at the targets only when the canonical step reaches them |
| equidistribution and hole filling | pairwise Hamiltonians remain mean-field in ``(x, p)`` (Liouville hole volume persists), while non-uniform KKT weights and stretching fill ``(x, v)`` gaps; on 16 markers relaxation reduces kernel-density CV ``0.2199 \to 0.1939`` ([projection](@ref rd-projection)), whereas the single-step solve diverges on the 244-marker [hole-filling case](@ref rd-holes) |
| parameters computed from the state | yes: targets, KKT weights, ``p_{\mathrm{scale}}``, and ``\theta`` depend on the incoming markers; the map is symplectic in the open-loop reading ([closed loops](@ref rd-closed-loop)) |
| cost of one remap | relaxation ``O(I_r N^2 d)``; projection and KKT weights ``O(N (k+1)^{2d} + d^2 \lvert\mathcal{I}\rvert + d^3)``; assembly of ``G`` from gradient pair sums ``O(N^2 d (k_H+1)^{3d})`` into a dense ``2Nd \times N_\theta`` matrix; minimum-norm solve ``O((2Nd)^2 N_\theta)``; each Newton iterate ``O(N^2 d^2 (k_H+1)^{3d} + (2Nd)^3)`` with Hamiltonian spline degree ``k_H = 4``; about 0.04 s at ``N = 16`` and 44 s at ``N = 244`` ([higher dimensions](@ref redistribution-higher-dimensions)) |
| dimensions implemented in the package | ``d = 1`` (1D-1V); `remap` throws `ArgumentError` for higher-dimensional markers ([verification](@ref rd-verification)) |

## [Limitations](@id redistribution-limitations)

- **Targets are reached only on the identity-connected branch.** Solving ``G\theta^* = \bar{z} - z``
  makes ``\bar{z}`` a root of the step equations, but forward Newton continuation tracks the branch
  starting from ``z``; when the spectral-norm contraction condition fails substantially, Newton
  converges to a spurious root (single-step symplectic Euler in [schemes](@ref rd-experiments-schemes))
  or diverges ([hole filling](@ref rd-holes)). Separating an ``\varepsilon``-close pair by ``O(1)``
  in one step forces ``\lVert \nabla^2 H_{\theta^*} \rVert_2 \gtrsim \varepsilon^{-1}``
  ([Remark](@ref rd-coarse-basis)); composing substeps shrinks per-step displacements.
- **Unscaled pairwise relaxation.** Summing pairwise Gaussian repulsion over all pairs makes the
  force scale with neighbour count; a step calibrated for ``N = 16`` ejects targets outside
  ``\Omega_v`` at larger ``N`` ([Outside the verification set-up](@ref rd-experiments-failures)).
- **Spline-box domain requirement.** The partition of unity and Marsden's identity hold only for
  targets inside ``\Omega_v = [-V_{\max}, V_{\max}]^d`` ([KKT projection](@ref rd-kkt-projection));
  any target outside ``\Omega_v`` zeroes its spline basis functions and breaks the KKT solve.
- **Conditional positivity of KKT weights.** Although the relative-``L^2`` metric
  ``W = \operatorname{diag}((c^{\mathrm{pos}})^{-2})`` shields small tail coefficients from
  additive sign flips, strict positivity ``\bar{w}_a > 0`` still requires the moment discrepancy of
  ``c^{\mathrm{pos}}`` to be small enough that ``c^{\mathrm{KKT}} > 0``.
- **Open-loop symplecticity only.** Because target matching in ``(x, v)`` with density-coupled
  weights contracts an open neighbourhood of states towards a lower-dimensional manifold of uniform
  layouts, it cannot be symplectic as a closed loop ([cotangent lifts](@ref rd-cotangent-lift)).
  The variational closure is exact closed-loop symplectic, but drives pairwise repulsion rather
  than matching prescribed targets.
- **Forward evaluation in ``(\bar{x}, \bar{v})`` rather than ``\bar{p}``.** Because
  density-coupled weights fold the map ``\bar{v} \mapsto m\Delta\bar{\Omega} f_h(\bar{x}, \bar{v})\bar{v}``
  ([velocity–momentum fold](@ref velocity-momentum-fold)), the construction prescribes
  ``(\bar{x}_a, \bar{v}_a)`` and evaluates ``\bar{p}_a`` forward, while the coarse-basis regime
  must recover ``\hat{v}_a`` along the local branch of the fold ([Remark](@ref rd-coarse-basis)).
- **Only total weight and total momentum are constrained.** Kinetic energy, grid charge, and grid
  current are not constrained.
- **Quadratic momentum-basis growth and dense ``O(N^2)`` / ``O((2Nd)^3)`` cost.** Because
  ``N_\theta = M_p + M_x M_p^2``, the pairwise basis size, pair sums, and dense ``2Nd \times 2Nd``
  Newton solves rapidly become prohibitive as ``N`` or ``d`` grows
  ([higher dimensions](@ref redistribution-higher-dimensions)).

## [Known issues](@id redistribution-known-issues)

Implementation defects, solver edge cases, and upstream workarounds affecting
`ParticleRemapping.Redistribution` — including the periodic B-spline dual-number workaround at
``x = 0``, unscaled relaxation step size at large ``N``, silent non-convergence in `remap`,
super-unit contraction numbers on the verification case, Julia-version sensitivity on the
16-marker standard wave row, and edge-input / inference notes for the closed-loop utilities — are
tracked in [Known issues](@ref verification-known-issues) and cross-referenced in
[Verification: spline-projection redistribution](@ref rd-verification).

## [Open questions](@id redistribution-open-questions)

- **Coarse-basis regime at large ``N``.** With ``N_\theta \ll 2Nd - d``, Tikhonov regularisation
  matches targets approximately and recovers velocities along the fold branch
  ([Remark](@ref rd-coarse-basis)). Scaling experiments at large ``N`` remain open.
- **Scale-invariant relaxation with contraction guarantees.** Designing kernel widths proportional
  to the ``N^{-1/(2d)}`` equidistribution spacing, a displacement-capped step size, and an
  *a priori* bound connecting relaxation displacements to the spectral-norm contraction number.
- **Target-matching variational closures.** Determining whether a smooth potential
  ``\mathcal{V}(\theta)`` exists whose stationary closure
  ``\partial_\theta H = \partial_\theta \mathcal{V}`` steers markers towards prescribed relaxed
  targets while preserving closed-loop symplecticity ([variational closure](@ref variational-closure)).
- **Additional linear moment constraints in KKT projection.** Kinetic energy
  ``\sum_a \tfrac{m}{2}\bar{w}_a \lvert\bar{v}_a\rvert^2`` and grid charge
  ``\sum_a \bar{w}_a S(x_j - \bar{x}_a)`` are linear in the spline coefficients ``c`` and could
  enter ``A`` as extra rows; characterizing rank and positivity of ``c^{\mathrm{KKT}}`` under these
  additional rows remains open.
- **Collective ``O(N)`` Fourier-moment solver.** [`FourierMomentHamiltonian`](@ref) evaluates
  ``H_\theta`` and ``\nabla H_\theta`` in ``O(N)`` operations, but the parameter matrix and Newton
  solver currently target only [`PairwiseSplineHamiltonian`](@ref).
- **Repeated open-loop remaps.** Quantifying long-time phase-space drift under repeated remaps
  with state-dependent parameters ([open questions](@ref open-questions)).

## [Higher dimensions](@id redistribution-higher-dimensions)

### Statements in ``d`` dimensions

Every analytical statement of this chapter holds in arbitrary dimension ``d`` for
``x \in \mathbb{T}^d`` and ``v \in \Omega_v = [-V_{\max}, V_{\max}]^d``: the pullback of
``\omega_N`` and the factorisation lemma, the velocity–momentum fold determinant
``(m\Delta\Omega)^d f_h^{d-1}(f_h + \bar{v} \cdot \nabla_{\bar{v}} f_h)``, Marsden's identity and
``L^2`` moment conservation in each velocity component, the KKT projection with ``d + 1``
constraints of full rank whenever ``\{\bar{v}_a\} \subset \Omega_v`` span ``\mathbb{R}^d``
affinely, the uncoupled-Hamiltonian obstructions, permutation/translation symmetry and Noether's
identity on ``(\mathbb{T}^d)^N \times [-p_{\mathrm{scale}}, p_{\mathrm{scale}}]^{Nd}``, the linear
parameter system on the ``(2Nd - d)``-dimensional subspace ``\mathcal{M}_0``, the spectral-norm
contraction condition, and the closed-loop identity.

### Implementation in the package

The package implements ``d = 1``: [`PhaseSpaceSplines`](@ref), [`PairwiseSplineHamiltonian`](@ref),
[`declustering_relaxation`](@ref), and [`SplineRedistribution`](@ref) operate on scalar positions
and velocities, and `remap` rejects matrix-valued multi-dimensional markers with an
`ArgumentError`. The 2D fold determinant is verified in [Verification](@ref rd-verification).

### The cost in 3d3v

Let ``n_x`` and ``n_v`` be the cells per coordinate of the phase-space spline of degree ``k``
(periodic in ``x``, clamped in ``v``), ``n_{x,c}`` and ``n_{p,c}`` those of the pairwise
Hamiltonian of degree ``k_H`` (periodic in ``x``, clamped in ``\hat{p}``), and ``I_r`` the number
of relaxation steps. Package defaults are ``n_x = 8``, ``n_v = 10``, ``k = 3``, ``n_{x,c} = 10``,
``n_{p,c} = 8``, ``k_H = 4``, and ``I_r = 10`` (see [Verification](@ref rd-verification) for the
sizing script).

| step | size | cost | ``d = 1`` | ``d = 3`` (3d3v) |
|:--|:--|:--|:--|:--|
| phase-space spline | ``\lvert\mathcal{I}\rvert = n_x^d (n_v + k)^d`` | | ``104`` | ``1\,124\,864`` |
| evaluation matrix ``E``, number density, lumped projection | ``N \times \lvert\mathcal{I}\rvert``, ``(k+1)^{2d}`` nonzeros per row | ``O(N (k+1)^{2d} + \lvert\mathcal{I}\rvert)`` | ``16`` per row | ``4096`` per row |
| KKT projection | ``A`` is ``(d+1) \times \lvert\mathcal{I}\rvert`` | ``O(N (k+1)^{2d} + d^2 \lvert\mathcal{I}\rvert + d^3)`` | ``2`` rows | ``4`` rows |
| relaxation | ``N`` points in ``2d`` dimensions | ``O(I_r N^2 d)``, pair sums | | |
| Hamiltonian basis | ``M_x = n_{x,c}^d``, ``M_p = (n_{p,c} + k_H)^d``, ``N_\theta = M_p + M_x M_p^2`` | | ``N_\theta = 1452`` | ``N_\theta \approx 2.99 \cdot 10^{9}`` |
| gradient pair sums of ``\nabla \Psi_k`` | ``(k_H + 1)^{3d}`` nonzero ``(m, l, r)`` per ordered pair | ``O(N^2 d (k_H+1)^{3d})`` | ``125`` per pair | ``1\,953\,125`` per pair |
| linear system for ``\theta`` | ``G`` is ``2Nd \times N_\theta``, rank ``2Nd - d`` | dense QR ``O((2Nd)^2 N_\theta)``; minimum norm via ``G G^{\mathsf{T}}``: ``O(N^3 d^2 (k_H+1)^{3d})`` | ``31`` at ``N = 16`` | ``100\,663\,293`` at ``N = 16^6`` |
| each Newton iterate | Hessian ``2Nd \times 2Nd``, dense | ``O(N^2 d^2 (k_H+1)^{3d} + (2Nd)^3)`` | ``32 \times 32`` | |

The rank ``2Nd - d`` reflects ``2d`` canonical coordinates per marker minus the ``d`` conserved
components of total momentum fixed by Noether's identity. Exact target matching requires
``N_\theta \ge 2Nd - d``. In the coarse-basis regime ``N_\theta \ll 2Nd - d``
([Remark](@ref rd-coarse-basis)), Tikhonov normal equations cost ``O(2Nd \, N_\theta^2 + N_\theta^3)``,
and per-marker velocity recovery in ``d`` unknowns costs ``O(N ((k+1)^{2d} + d^3))`` per Newton
iteration. With a Fourier-moment basis over wave vectors ``\mathcal{K}``,
``N_\theta = M_p + 2\lvert\mathcal{K}\rvert M_p^2`` and evaluating ``H_\theta`` and its gradient
drops to ``O(N \lvert\mathcal{K}\rvert M_p^2)`` with no ``O(N^2)`` pair sums.

### Obstacles and a route to 3d3v

In the order in which they bind:

1. **Parameter count.** Because ``M_p = (n_{p,c} + k_H)^d`` enters quadratically,
   ``N_\theta \approx 2.99 \cdot 10^9`` at the default 3d3v resolution, ruling out dense
   full-rank exact target matching.
2. **Pair sums and dense Newton Hessians.** ``O(N^2 d^2 (k_H + 1)^{3d})`` Hessian assembly and
   ``O((2Nd)^3)`` dense solves restrict the current pairwise solver to small ``N``.
3. **Relaxation scaling and caustics.** Both unscaled pairwise repulsion and single-step caustic
   sensitivity worsen with ``N``.

A viable 3d3v path combines the ``O(N)`` collective Fourier-moment Hamiltonian in the coarse-basis
Tikhonov regime with local branch velocity recovery, contraction-controlled substeps, a
compact-support ``O(N)`` relaxation scaled to the ``N^{-1/(2d)}`` spacing, and the existing
linear-in-``N`` KKT projection (whose linear solve is only ``(d + 1) \times (d + 1)``).
