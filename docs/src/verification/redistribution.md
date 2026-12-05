# [Verification: spline-projection redistribution](@id rd-verification)

The source note *Symplectic redistribution of weighted particles in phase space* checks every
analytical identity, algorithmic stage, and negative control with `SimpleSplines.jl` in
`verify_symplectic_redistribution.jl` (testsets R1–R5, 34 assertions in the original note script)
on the 1D-1V domain ``[0, 2\pi) \times [-3.5, 3.5]``, periodic in space and clamped in velocity.
The table lists each statement alongside the negative control that must fail when a structural
hypothesis is dropped.

| Testset | Statement | Positive check | Negative control |
|:--|:--|:--|:--|
| R1 | [pull-back](@ref presymplectic-form), [fold](@ref velocity-momentum-fold) | ``\lVert\Pi^*\omega - \omega_{\mathrm{analytic}}\rVert < 10^{-13}`` | Maxwellian ``D_{\bar{v}} P_{\bar{x}}`` vanishes at ``\lvert\bar{v}\rvert = v_{\mathrm{th}}`` and changes sign for ``\lvert\bar{v}\rvert > v_{\mathrm{th}}`` |
| R2 | [``L^2`` lemma](@ref rd-l2-lemma), [KKT](@ref rd-kkt-projection) | KKT spline gives ``\bar{w}_a > 0``, mass and momentum errors ``< 10^{-14}``, lower density CV | Control D: ``\min f_h^{L^2} < 0``; Control C: raw evaluation leaves ``\lvert\sum \bar{p}^{\mathrm{raw}}_a - \sum p_a\rvert > 10^{-4}`` |
| R3 | [obstructions](@ref rd-obstructions), [symmetric Hamiltonians](@ref rd-symmetric-hamiltonians) | pairwise quartic spline ``H_\theta``: ``\lvert\sum_a \nabla_{x_a} H_\theta\rvert < 10^{-15}``, ``S_N``-equivariance ``< 10^{-14}`` | Control A: uncoupled ``h(x, p)`` breaks ``\sum p_a``; Control B: mean-force subtraction breaks ``\Psi^*\omega = \omega``; Control C: raw ``\bar{p}^{\mathrm{raw}}`` makes ``G\theta = \Delta z`` inconsistent |
| R4 | [parameter solver](@ref rd-linear-parameter-solver) | forward Newton midpoint and symplectic Euler hit ``(\bar{x}, \bar{p})`` to ``< 10^{-13}``, IFT versus FD Jacobian ``< 10^{-9}``, ``\lvert\sum \bar{p}_a - \sum p_a\rvert < 10^{-15}`` | unregularised large displacements that violate the contraction condition cross caustics onto spurious roots |
| R5 | [closed-loop identity](@ref closed-loop-identity), [variational closure](@ref variational-closure) | variational cotangent-lift closure: ``\lVert D\Phi^{\mathsf{T}} \mathbb{J} D\Phi - \mathbb{J}\rVert < 10^{-12}`` with ``\lVert D\Theta\rVert > 10^{-2}`` | Control E: non-variational target matching gives ``\lVert D\Phi^{\mathsf{T}} \mathbb{J} D\Phi - \mathbb{J}\rVert > 10^{-3}``, matching the identity to ``< 10^{-8}`` |

## The note's script in a cold process

The research log records that the consolidated script never ran in a cold process: its numbers
for 16 and 36 markers came from an interactive session, and the four-marker check of R5 never
ran. Run unchanged in a cold process (Julia 1.13.4, SimpleSplines 0.4, the test environment of the
package), it gives **27 passes, 2 failures and 1 error** of 30 reached assertions:

- **R1 fails (and why the note's `fd4` gives ``5.14 \cdot 10^{-11}`` while the package's `fd_jacobian` gives ``3.9 \cdot 10^{-11}``).**
  The note script measures ``\lVert\Pi^*\omega - \omega_{\mathrm{analytic}}\rVert = 5.14 \cdot 10^{-11}``
  against the bound ``10^{-13}``, whereas the package script `scripts/redistribution/verify_symplectic_redistribution.jl`
  reports ``3.94 \cdot 10^{-11}`` (tabulated as ``3.9 \cdot 10^{-11}`` below). Both evaluate the
  algebraically identical fourth-order Richardson central-difference stencil at step
  ``h = 10^{-5}`` on the quadratic map ``\Pi(x, v, w) = (x, m w v)``, where truncation error
  vanishes identically and the residual is pure floating-point round-off on the floor
  ``\sim \varepsilon / h \approx 2.2 \cdot 10^{-11}``: the note script's `fd4` sums the four
  evaluations left-to-right as
  `(-F(z .+ 2e) .+ 8 .* F(z .+ e) .- 8 .* F(z .- e) .+ F(z .- 2e)) ./ (12h)` (``5.14 \cdot 10^{-11}``),
  whereas [`fd_jacobian`](@ref ParticleRemapping.fd_jacobian)`(F, y; order = 4)` pairs symmetric
  differences as `(8 .* (F(z .+ e) .- F(z .- e)) .- (F(z .+ 2e) .- F(z .- 2e))) ./ (12h)`
  (``3.94 \cdot 10^{-11}``). The note's bound ``10^{-13}`` lies two orders of magnitude below the
  round-off floor of either summation order. The package differentiates ``\Pi`` exactly via
  automatic differentiation (error ``0``) and bounds the fourth-order difference quotient by
  ``100 \varepsilon / h``.
- **R4 fails for symplectic Euler.** The forward Newton solve converges (residual
  ``1.3 \cdot 10^{-16}``) to a root ``0.184`` away from ``(\bar{x}, \bar{p})`` (scaled norm). At
  the target, ``\lVert\tau \nabla_x \nabla_{\bar{p}} H_{\theta^*}\rVert_2 = 1.39 > 1``: the
  invertibility condition of the proposition fails, and the identity-connected branch ends on
  another root (a caustic as in [Remark](@ref rd-coarse-basis)). The research log reports the same
  miss (``0.150``) as the caustic control at the larger relaxation ``0.02 \times 8``; the script
  reproduces ``0.150`` for ``0.02 \times 8`` and misses the target at ``0.006 \times 10`` as well.
- **R5 errors.** `PairwiseSplineHamiltonian(Lx, 0.25; nx_cells = 4, np_cells = 4)` throws
  `ArgumentError: a periodic B-spline basis of degree 4 needs more than 4 cells, got n = 4`
  in SimpleSplines 0.4 before any assertion of R5. With ``5`` cells — the only change — the note's
  script runs R5: Control E gives a defect ``0.396`` and a relative identity error
  ``5.96 \cdot 10^{-10}`` (both pass), while the variational closure gives
  ``\lVert D\Phi^{\mathsf{T}} \mathbb{J} D\Phi - \mathbb{J}\rVert = 5.03 \cdot 10^{-10}``, which
  **fails** the bound ``10^{-12}`` because the outer fourth-order difference Jacobian
  (``h = 10^{-5}``) differentiated through an inner Newton solve hits a round-off floor near
  ``10^{-10}``.

## How the package passes for the right reason

- R1 compares the automatic-differentiation pullback against the analytic form to round-off and
  bounds the fourth-order difference quotient by its round-off floor ``100 \varepsilon / h``.
- R4 retains the single symplectic Euler step as the caustic control: it asserts that the
  invertibility bound fails (``> 1``), that the step misses the target by more than ``0.1``, and
  that the target itself solves the step equations to round-off. The positive check runs two
  [substeps](@ref rd-solver), each with contraction number below one (at most ``0.78``), reaching
  the target to ``2.2 \cdot 10^{-15}``.
- R5 uses ``5`` periodic cells and computes closed-loop Jacobians by implicit differentiation
  ([`implicit_step_jacobian`](@ref)). The variational defect drops to ``6.4 \cdot 10^{-16}`` and
  the closed-loop identity holds to ``3.6 \cdot 10^{-15}`` relative; fourth-order differences stay
  as a secondary check against their ``10^{-8}`` round-off bound.
- A self pair ``a = b`` of [`PairwiseSplineHamiltonian`](@ref) has constant relative position
  ``0``; because SimpleSplines 0.4 returns `NaN` partials for dual numbers at knot ``0`` of a
  periodic basis (`K1`), the package evaluates self pairs at plain `0`.

## Dual-relaxation audit: numbers of the note and of the research log

All dual-relaxation audit numbers comparing the script set-up (10 steps of size ``0.006``, the
default in the tutorial pages) against the research-log set-up (8 steps of size ``0.02``) are
consolidated here. `scripts/redistribution/verify_symplectic_redistribution.jl` prints every entry
below and runs all checks (71 assertions, ~52 s cold). **Bold** marks a quoted number that the
package does not reproduce.

| Quantity | Quoted | Script set-up (`0.006 × 10`) | Log set-up (`0.02 × 8`) |
|:--|:--|:--|:--|
| ``\lVert\Pi^*\omega - \omega\rVert``, differences | ``< 10^{-13}`` (note) | **``3.9 \cdot 10^{-11}``** (`fd_jacobian`; `fd4`: ``5.14 \cdot 10^{-11}``) | |
| kernel-density CV, before → after | ``0.220 \to 0.158`` (log) | ``0.2199 \to 0.1939`` | ``0.2199 \to 0.1580`` |
| ``\min \bar{w}_a`` | ``0.0227`` (log) | **``0.01975``** | **``0.01680``** |
| mass error of ``\bar{w}`` | ``1.11 \cdot 10^{-16}`` (log) | ``1.1 \cdot 10^{-16}`` | ``0`` |
| momentum error of ``\bar{p}`` | ``0.0`` (log) | ``5.6 \cdot 10^{-17}`` | ``2.8 \cdot 10^{-16}`` |
| Control D, ``\min f_h^{L^2}``, 16 markers | ``< 0`` (note) | ``-0.1327`` | ``-0.1327`` |
| Control D, ``\min f_h^{L^2}``, 36 markers | ``-0.140`` (log) | **``-0.0551``** | |
| Control C, raw momentum defect | ``0.215`` (log) | **``0.01417``** | **``0.01117``** |
| Control C, least-squares residual of ``G\theta = \Delta z`` | ``> 10^{-4}`` (note) | ``3.54 \cdot 10^{-3}`` | ``2.79 \cdot 10^{-3}`` |
| rank of ``G`` | ``31`` (log) | ``31`` | ``31`` |
| ``\lvert\sum_a \nabla_{x_a} H_\theta\rvert`` | ``4.86 \cdot 10^{-17}`` (log) | ``7.6 \cdot 10^{-17}`` | ``4.86 \cdot 10^{-17}`` |
| permutation error | ``2.10 \cdot 10^{-16}`` (log) | ``1.8 \cdot 10^{-16}`` | ``2.10 \cdot 10^{-16}`` |
| Control A, momentum change | ``> 10^{-2}`` (note) | ``0.157`` | ``0.157`` |
| Control B, symplecticity defect | ``> 10^{-2}`` (note) | ``0.0914`` | ``0.0914`` |
| midpoint target error | ``8.04 \cdot 10^{-15}`` (log) | ``9.9 \cdot 10^{-15}`` | ``8.04 \cdot 10^{-15}`` |
| midpoint momentum error | ``1.67 \cdot 10^{-16}`` (log) | ``5.6 \cdot 10^{-17}`` | ``1.67 \cdot 10^{-16}`` |
| midpoint contraction number (1 step / 4 substeps) | ``< 1`` (note, sufficient) | ``2.27`` / ``0.80`` | ``2.01`` / ``0.99`` |
| midpoint IFT versus FD Jacobian | ``6.48 \cdot 10^{-10}`` (log) | ``5.8 \cdot 10^{-10}`` | ``6.48 \cdot 10^{-10}`` |
| midpoint FD symplecticity | ``2.73 \cdot 10^{-8}`` (log) | ``1.5 \cdot 10^{-8}`` | ``2.73 \cdot 10^{-8}`` |
| symplectic Euler target error, one step | ``< 10^{-13}`` (note) | **``0.184``** | ``0.150`` (log: caustic) |
| symplectic Euler, ``\lVert\tau \nabla_x \nabla_{\bar{p}} H\rVert_2`` | ``< 1`` (note) | ``1.39`` | ``1.47`` |
| symplectic Euler target error, two substeps | | ``2.2 \cdot 10^{-15}`` | ``6.3 \cdot 10^{-15}`` |
| symplectic Euler IFT versus FD Jacobian | ``2.47 \cdot 10^{-10}`` (log) | ``3.5 \cdot 10^{-10}`` | **``2.53 \cdot 10^{-10}``** |
| symplectic Euler FD symplecticity | ``2.90 \cdot 10^{-8}`` (log) | ``1.3 \cdot 10^{-8}`` | **``2.72 \cdot 10^{-8}``** |
| Control E defect | ``> 10^{-3}`` (note) | ``0.396`` | |
| Control E identity, FD / exact | ``< 10^{-8}`` (note) | ``6.0 \cdot 10^{-10}`` / ``3.6 \cdot 10^{-15}`` | |
| variational closure defect, FD / exact | ``< 10^{-12}`` (note) | **``2.4 \cdot 10^{-10}``** / ``6.4 \cdot 10^{-16}`` | |
| variational closure ``\lVert D\Theta\rVert`` | ``> 10^{-2}`` (note) | ``1.01`` | |

The research log's 16-marker figures for relaxation CV, symmetry, midpoint target error, and
midpoint Jacobians reproduce to the quoted digits under the ``0.02 \times 8`` relaxation (the step
cited in the log for the caustic), whereas the script's default is ``0.006 \times 10``. The
minimum weight ``0.0227``, raw momentum defect ``0.215``, 36-marker overshoot ``-0.140``, and the
two symplectic Euler Jacobian values do not reproduce under either relaxation; the exact
interactive set-up that produced them was not recorded.

## Tracked known issues

All tracked issues concerning `ParticleRemapping.Redistribution` are consolidated in
[Known issues](@ref verification-known-issues) (keeping bare issue codes out of the tutorial
chapters):

| ID | Topic |
|:--|:--|
| `K1` | Upstream SimpleSplines 0.4 `NaN` derivative for dual numbers at knot ``x = 0`` of a periodic basis; `PairwiseSplineHamiltonian` evaluates self pairs at plain `0`. |
| `K2` | Unscaled pairwise relaxation step (`relax_step = 0.006`) ejects targets outside ``\Omega_v`` at larger ``N`` (e.g., 900 markers), causing `kkt_spline_projection` to throw. |
| `K3` | `remap(::SplineRedistribution, ·)` returns without throwing when forward Newton fails to reach the targets (e.g., 244-marker hole-filling case); only `info.target_error` and `info.residual` expose it. |
| `K4` | The 16-marker verification set-up has midpoint contraction number ``2.266 > 1`` and single-step symplectic Euler caustic ``1.391 > 1``; two substeps restore contraction for symplectic Euler. |
| `K36` | On `wave_case(; N = 16, T = 25)` at seed 0 on ``V = 3``, `SplineRedistribution` passes on Julia 1.13.4 (`0` outside) and leaves markers outside the box on Julia 1.14.0-beta1 due to round-off sensitivity. |
| `K67` | `cotangent_lift_modes` evaluates `q[a] - q[b]`, `sin`/`cos`, and `p[a] - p[b]` in input element types before multiplying by `inv_n::T`, losing precision on mixed-precision inputs or wrapping extreme signed integers. |
| `K68` | `cotangent_lift_modes` lacks power-of-two scaling for extreme `p` near `floatmax(T)`, subnormal `p`, and huge `q`. |
| `K69` | `cotangent_lift_modes` does not guard non-finite `q`/`p` at entry and iterates over self-pairs `a == b` (`Inf - Inf = NaN`). |
| `K70` | `variational_closed_loop` returns `Union{Nothing, Tuple{Any, Any}}` for `jacobians` from a runtime `Bool` keyword, so `@inferred` fails. |
| `K71` | `test/redistribution/method.jl` builds its multi-dimensional rejection fixture with unseeded `rand(2, 4)`. |
| `K72` | `test/redistribution/closedloop.jl` checks mixed `Float32`/`Float64` precision in `(Float32.(q), p)` order only, not `(q, Float32.(p))`. |

## The test files

| File | Checks | Controls that must fail |
|:--|:--|:--|
| `test/redistribution/canonical.jl` | R1: pull-back of ``\omega`` (exact and by differences), its kernel of Euler scaling fields, the factorisation freedom of a canonical map followed by a state-dependent positive split, the fold determinant in 1D and 2D, ``p_{\max}``, the two branches | a split that keeps the old weights in the velocity changes ``\bar{p}`` and breaks the pull-back (residual ``> 10^{-2}``) |
| `test/redistribution/projection.jl` | R2: ``L^2`` moments, KKT weights and moments, rank of ``A``, KKT stationarity, branch recovery | Control D (``\min f_h^{L^2} < -0.1``), Control C (raw momentum defect) |
| `test/redistribution/relaxation.jl` | R2: lower clustering, decreasing energy at every step, the log's CV ``0.220 \to 0.158`` with eight steps of size ``0.02``, the soft wall | |
| `test/redistribution/hamiltonians.jl` | R3: symmetry, derivatives against automatic differentiation, rank ``2Nd - d = 31`` and ``\mathcal{M}_0``, Fourier-moment and centroid-frame forms | Controls A, B, C |
| `test/redistribution/solver.jl` | R4: midpoint hit, symplecticity, IFT versus FD, substeps, pseudo-time path | the single symplectic Euler step: contraction number ``> 1``, target missed by more than ``0.1`` (caustic) |
| `test/redistribution/closedloop.jl` | R5: Control E (midpoint and symplectic Euler) against the identity, variational closure (exact and by differences), the stationarity of ``\theta`` | Control E (defect ``> 10^{-3}``), fixed-grid no-go (``(D\Phi)^{\mathsf{T}} \mathbb{J} (D\Phi) = 0``) |
| `test/redistribution/method.jl` | the whole redistribution through `remap`: the set-up, one midpoint step to the targets with exact weight and momentum, two symplectic Euler substeps, the canonical step at fixed parameters, the rejection of markers in more than one dimension | the single symplectic Euler step through `remap` (caustic) |
| `test/redistribution/frames.jl` | the states and frames of the standard pictures ([`remap_states`](@ref ParticleRemapping.remap_states), [`remap_frames`](@ref ParticleRemapping.remap_frames)): the first state is the input and the last the result, the symplectic step keeps the weights and reaches the targets in ``(x, p)``, the gauge step keeps ``(x, p)``, the substeps of symplectic Euler, the pseudo-time path at the old weights | the end point of the step at the old weights is more than ``0.1`` from the target velocities; pseudo-time values that do not end at ``1`` are rejected |
| `test/verification/redistribution_docs.jl` | anchors, `<AlgorithmPlayer>`, 8 video embeds, mathematical fixes, derivations, worked examples verified against Julia, exercises, Markdown table integrity, `@ref`/`@cite` resolution, and zero `K`-code leakage across the 10 tutorial pages | regressions in mean-field framing, contraction statement, ``\tau`` / ``p_{\mathrm{scale}}`` formulas, derivations, cost table, R1 discrepancy explanation, or `K`-code leakage |

## The scripts

| Script | What it does |
|:--|:--|
| `scripts/redistribution/verify_symplectic_redistribution.jl` | runs R1–R5 for both relaxations, prints every number of the table above next to the quoted value, and checks the statements and the controls (71 assertions) |
| `scripts/redistribution/failure_cases.jl` | prints the numbers of the [verification set-up](@ref rd-setup), of [hole filling](@ref rd-holes) and of the [limitations](@ref rd-limitations-page): the standard example with both schemes and substeps, the 900-marker relaxation (`K2`), the 244-marker hole-filling case (`K3`, 44 s) and the basis sizes for ``d = 1, 2, 3`` |
| `scripts/redistribution/make_figures.jl` | writes to `results/redistribution/` the standard pictures `redistribution-remap.pdf` (S1), `redistribution-stages.pdf` (S2) and `redistribution-stages.mp4` (A1), and `redistribution-fold.pdf`, `redistribution-projections.pdf`, `redistribution-relaxation.pdf`, `redistribution-relaxation.mp4`, `redistribution-relaxation-900.pdf`, `redistribution-newton.pdf` and `redistribution-closed-loop.pdf` |
