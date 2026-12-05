# [Charge-conserving reweighting](@id projection-charge)

```@meta
CurrentModule = ParticleRemapping.Projection
```

Moving markers with ``R_\theta`` and assigning target weights ``w^*_a`` both alter the discrete
charge density deposited onto the field solver's spatial grid. Let ``\{\Lambda^g_i\}_{i=1}^{n}``
be the periodic spatial shape functions on ``\mathbb{T}^d``, satisfying non-negativity
``\Lambda^g_i \geq 0`` and partition of unity ``\sum_{i=1}^n \Lambda^g_i \equiv 1``, and let

```math
\rho_i = q \sum_{a=1}^{N} w_a \, \Lambda^g_i(x_a) , \qquad i = 1, \dots, n ,
```

be the reference grid charge before the remap (with species charge ``q`` per unit weight). Because
*any* choice of positive output weights at fixed ``(x'_a, p'_a)`` is a [gauge step](@ref gauge-step)
preserving both ``\omega`` and total momentum ``P``, we can adjust the final weights away from
``w^*_a`` to enforce the exact grid-charge constraints without sacrificing symplecticity.

## Exponential tilting as an ``I``-projection

Let ``A \in \mathbb{R}^{n \times N}`` be the charge-deposition matrix at the post-map positions
``x'_a`` with entries ``A_{ia} = \Lambda^g_i(x'_a)``. Among all positive weight vectors
``w \in \mathbb{R}_{>0}^N`` satisfying the linear charge constraints ``A w = \rho / q``, we seek
the vector closest to the target weights ``w^* > 0`` in the **Kullback–Leibler divergence**
(relative entropy, or ``I``-divergence of [Csiszar:1975](@citet)):

```math
D_{\mathrm{KL}}(w \parallel w^*)
= \sum_{a=1}^{N} \left( w_a \ln\frac{w_a}{w^*_a} - w_a + w^*_a \right) .
```

Unlike an ``L^2`` distance, ``D_{\mathrm{KL}}(\cdot \parallel w^*)`` acts as a natural logarithmic
barrier at ``w_a = 0`` and preserves positivity automatically. Introducing Lagrange multipliers
``\lambda \in \mathbb{R}^n``, the Lagrangian is

```math
\mathcal{L}(w, \lambda)
= \sum_{a=1}^{N} \left( w_a \ln\frac{w_a}{w^*_a} - w_a + w^*_a \right)
  - \lambda^\top \left(A w - \frac{\rho}{q}\right) .
```

Setting the primal stationarity condition ``\partial \mathcal{L} / \partial w_a = 0`` gives

```math
\ln\frac{w_a}{w^*_a} - (A^\top \lambda)_a = 0
\implies
w'_a(\lambda) = w^*_a \exp\!\Big(\sum_{i=1}^{n} \lambda_i \Lambda^g_i(x'_a)\Big) .
```

This **exponential tilting** formula is the unique ``I``-projection of ``w^*`` onto the affine
charge-conservation subspace ``\{w > 0 : A w = \rho / q\}`` [Csiszar:1975](@cite). Substituting
``w'(\lambda)`` back into ``\mathcal{L}`` (and dropping the constant ``\sum_a w^*_a`` and sign)
yields the unconstrained convex dual minimisation problem:

```math
\min_{\lambda \in \mathbb{R}^n} \Phi(\lambda) ,
\qquad
\Phi(\lambda) = \sum_{a=1}^{N} w^*_a \exp\big((A^\top \lambda)_a\big) - \frac{1}{q} \lambda^\top \rho .
```

!!! info "Proposition (charge-conserving reweighting)"
    Let post-map positions ``x'_a`` and strictly positive target weights ``w^*_a > 0`` be given.

    1. If ``\lambda`` solves ``A w'(\lambda) = \rho / q``, then ``w'_a > 0`` for all ``a``, the
       grid charge equals ``\rho`` exactly, total weight is conserved
       (``\sum_a w'_a = \sum_a w_a``), and the gauge step with ``w'`` preserves ``\omega`` and
       ``P`` exactly.
    2. The weights ``w'`` are the unique minimiser of ``D_{\mathrm{KL}}(w \parallel w^*)`` over
       ``\{w > 0 : A w = \rho / q\}``, and ``\lambda`` minimises the convex dual ``\Phi``.
    3. A solution exists if and only if there exist strictly positive weights ``u > 0`` satisfying
       ``A u = \rho / q``. In particular, no solution exists if any shape function with
       ``\rho_i > 0`` has no post-map marker in its support.

!!! details "Proof"
    (1) Exponentials are strictly positive, and the constraint sets the grid charge. Partition of
    unity gives ``\sum_a w'_a = \sum_i \sum_a w'_a \Lambda^g_i(x'_a) = \sum_i \rho_i / q =
    \sum_a w_a``. Holding ``(x'_a, p'_a)`` fixed makes the weight update a
    [gauge step](@ref gauge-step), preserving ``\omega`` and ``P``.
    (2) ``D_{\mathrm{KL}}(\cdot \parallel w^*)`` is strictly convex on ``\mathbb{R}_{>0}^N`` and
    the constraints are affine, so any stationary point is the unique global minimiser. The dual
    gradient and Hessian are
    ``\nabla \Phi(\lambda) = A w'(\lambda) - \rho / q`` and
    ``\nabla^2 \Phi(\lambda) = A \operatorname{diag}(w'(\lambda)) A^\top \succeq 0``.
    (3) Necessity is immediate. Conversely, if ``A u = \rho / q`` with ``u > 0``, writing
    ``s = A^\top \lambda`` gives ``\lambda^\top \rho / q = s^\top u`` and
    ``\Phi(\lambda) = \sum_a (w^*_a e^{s_a} - u_a s_a)``. Each scalar term is coercive as
    ``|s_a| \to \infty``, so ``\Phi`` attains a finite minimum on ``\operatorname{range}(A^\top)``
    where ``\nabla \Phi = 0``. If row ``i`` of ``A`` vanishes while ``\rho_i > 0``, no non-negative
    weights satisfy ``(A w)_i = \rho_i / q``.

Because the correction acts solely on the weights, the canonical momenta ``p'_a`` — and hence both
``P`` and the grid current ``(q / m) \sum_a p'_a \Lambda^g_i(x'_a)`` — remain unchanged, while
velocities rescale by ``w^*_a / w'_a``. By contrast, the minimum-norm additive correction
``w^{\mathrm{add}} = w^* + A^\top (A A^\top)^{-1}(\rho / q - A w^*)``
([`additive_charge_correction`](@ref)) satisfies the linear constraints in one solve but can
produce **negative weights** whenever small target weights sit beneath a positive charge excess.

### Worked example: three-marker exponential tilting versus additive correction

Consider ``N = 3`` markers on a two-node periodic linear hat grid (``q = 1``) placed at node 1,
the cell midpoint, and node 2, so the deposition matrix is

```math
A = \begin{pmatrix} 1 & 1/2 & 0 \\ 0 & 1/2 & 1 \end{pmatrix} .
```

Suppose the target weights are ``w^* = (0.02, 0.48, 0.50)`` (giving ``A w^* = (0.26, 0.74)``) and
the reference grid charge is ``\rho = (0.10, 0.90)`` — requiring ``0.16`` units of charge to move
from node 1 to node 2:

1. **Additive correction fails positivity.** Since
   ``A A^\top = \begin{pmatrix} 5/4 & 1/4 \\ 1/4 & 5/4 \end{pmatrix}``, solving
   ``(A A^\top) \mu = (-0.16, 0.16)^\top`` gives ``\mu = (-0.16, 0.16)^\top`` and
   ``w^{\mathrm{add}} = w^* + A^\top \mu = (-0.14, 0.48, 0.66)``. Marker 1 becomes strictly
   negative (``-0.14``), which is unphysical.
2. **Closed-form exponential tilting.** Setting ``t = \exp((\lambda_1 - \lambda_2) / 2) > 0`` gives
   ``w' \propto (0.02 \, t^2, 0.48 \, t, 0.50)``. Matching the ratio ``\rho_1 / \rho_2 = 1 / 9``
   reduces to the scalar quadratic equation

   ```math
   9 (0.02 \, t^2 + 0.24 \, t) = 0.24 \, t + 0.50
   \iff
   0.18 \, t^2 + 1.92 \, t - 0.50 = 0 ,
   ```

   whose unique positive root is ``t \approx 0.2544``. Normalising to total weight ``1`` produces
   strictly positive weights ``w' \approx (0.0021, 0.1958, 0.8021)`` with exact grid charge
   ``A w' = (0.10, 0.90)`` and minimal KL divergence ``D_{\mathrm{KL}}(w' \parallel w^*) \approx
   0.1988``. Any feasible perturbation along ``\ker(A) = \operatorname{span}\{(1, -2, 1)^\top\}``
   strictly increases ``D_{\mathrm{KL}}``.

```@example charge
using LinearAlgebra

A = [1.0 0.5 0.0; 0.0 0.5 1.0]
wstar = [0.02, 0.48, 0.50]
ρ = [0.10, 0.90]

w_add = wstar .+ A' * ((A * A') \ (ρ .- A * wstar))
t_root = (-1.92 + sqrt(1.92^2 + 4 * 0.18 * 0.50)) / (2 * 0.18)
w_raw = [wstar[1] * t_root^2, wstar[2] * t_root, wstar[3]]
w_tilt = w_raw ./ sum(w_raw)

kl(w, ws) = sum(a -> w[a] * log(w[a] / ws[a]) - w[a] + ws[a], eachindex(w))
kl_opt = kl(w_tilt, wstar)
kl_pert = kl(w_tilt .+ 0.005 .* [1.0, -2.0, 1.0], wstar)

(; w_add = round.(w_add; digits = 4),
   t_root = round(t_root; digits = 4),
   w_tilt = round.(w_tilt; digits = 4),
   charge_err = maximum(abs, A * w_tilt .- ρ),
   kl_opt = round(kl_opt; digits = 4),
   kl_pert = round(kl_pert; digits = 4))
```

## Newton solver, sparsity structure, and implementation cost

Newton's method minimises the strictly convex dual ``\Phi(\lambda)`` by solving the symmetric
positive-definite system

```math
H(\lambda) \, \delta = -F(\lambda) , \qquad
F(\lambda) = A w'(\lambda) - \frac{\rho}{q} , \qquad
H(\lambda) = A \operatorname{diag}\big(w'(\lambda)\big) A^\top ,
```

at each step, paired with an Armijo backtracking line search (constant ``10^{-4}``). Near
convergence, the decrease ``\Phi(\lambda + s\delta) - \Phi(\lambda)`` can be as small as
``10^{-25}`` while ``\Phi(\lambda) \sim O(1)``, so subtracting two evaluations of ``\Phi`` suffers
catastrophic cancellation. [`charge_reweight`](@ref) therefore evaluates the change directly via
`expm1`:

```math
\Delta \Phi(s)
= \sum_{a=1}^{N} w'_a(\lambda) \, \operatorname{expm1}\!\big(s (A^\top \delta)_a\big)
  - \frac{s}{q} \delta^\top \rho .
```

### Cyclic-banded theory versus dense implementation

On a periodic grid of ``n`` cubic B-splines (degree ``3``, support width ``4`` cells), two basis
functions ``\Lambda^g_i`` and ``\Lambda^g_j`` overlap if and only if
``\lvert i - j \rvert \bmod n \le 3``. In theory, the Newton Hessian ``H(\lambda) =
A \operatorname{diag}(w') A^\top`` is therefore **cyclic-banded** with half-bandwidth ``3`` (at
most ``7`` non-zeros per row in ``d = 1``), so sparse assembly and a cyclic-banded Cholesky solve
cost ``O(N + n) = O(N)`` operations per Newton iteration.

In the package's ``1\text{D}`` implementation (`src/projection/charge.jl`), where typical grid sizes
are modest (``n \le 32``), [`spline_charge_matrix`](@ref) allocates a **dense** ``n \times N``
matrix `A` and [`charge_reweight`](@ref) forms and factors the **dense** ``n \times n`` matrix
`Symmetric(A * Diagonal(w) * A')` at cost ``O(n^2 N + n^3)`` per iteration. For large ``n`` or
``3\text{D}3\text{V}`` grids, replacing this dense solve with sparse assembly and a cyclic-banded
or sparse Cholesky solver recovers the theoretical ``O(N)`` scaling
([the cost in 3d3v](@ref projection-cost-3d3v)).

### Code usage

[`ChargeConservingReweighting`](@ref) wraps [`charge_reweight`](@ref) on periodic cubic B-splines
(``q = 1``, default `tol = 1e-13`, `maxit = 50`). It stops when
``\max_i \lvert (A w' - \rho)_i \rvert < \texttt{tol} \cdot \max_i \rho_i`` and checks
`isposdef(H)` at each step. When called standalone via `remap(::ChargeConservingReweighting, ...)`,
non-convergence throws an `ErrorException`; when attached via `charge = ...` to
[`KickDriftRemap`](@ref) or [`NonSeparableRemap`](@ref), `remap` returns the final weights with
`info.charge_converged = false` ([Limitations](@ref projection-limitations)).

```@example charge
using ParticleRemapping, Random
Random.seed!(20261121)
L, N = 2π, 400
x = L .* rand(N)
w = exp.(0.5 .* randn(N))
w .*= L / sum(w)
ρ = spline_grid_charge(UniformBasis(0.0, L / 16, 16, true), x, w)   # charge before the map
xs = mod.(x .+ 0.3 .* sin.(x), L)                                   # positions after a map
wstar = w .* exp.(0.3 .* randn(N))
wstar .*= sum(w) / sum(wstar)                                       # target weights
markers = Markers(xs, randn(N), wstar)
result = remap(ChargeConservingReweighting(L, 16), markers; reference_charge = ρ)
result.info
```

Quantitative checks of Newton convergence, null-space orthogonality of the relative-entropy
gradient, negative weights of [`additive_charge_correction`](@ref), and infeasible empty-support
detection are summarised in [Structural statements](@ref projection-checks) and
[Verification](@ref projection-verification).

## Exercises

1. **Exactness of total weight under exponential tilting.** Show that the constant vector
   ``\mathbf{1} = (1, \dots, 1)^\top \in \mathbb{R}^n`` satisfies ``A^\top \mathbf{1} =
   \mathbf{1}_N`` by partition of unity, and deduce that ``\Phi(\lambda + c \mathbf{1})`` is
   strictly convex in ``c \in \mathbb{R}`` with unique minimiser enforcing ``\sum_a w'_a =
   \sum_a w_a``.
2. **Singular Hessian on centred columns.** Place one marker at the centre ``(i - \tfrac{1}{2})h``
   of each of ``n = 16`` uniform periodic cubic B-spline cells on ``[0, 2\pi)``. Show that each
   marker overlaps four consecutive splines with symmetric weights ``(1/48, 23/48, 23/48, 1/48)``,
   so the alternating vector ``\lambda_i = (-1)^i`` satisfies
   ``(A^\top \lambda)_a = \pm(1/48 - 23/48 + 23/48 - 1/48) = 0`` and lies in ``\ker(A^\top)``,
   making ``A \operatorname{diag}(w) A^\top`` singular even though every spline cell contains a
   marker. Verify by contrast that shifting the markers onto the grid knots ``(i - 1)h`` leaves
   three nonzero weights per marker whose alternating sum is ``\pm 1/3 \neq 0``, giving a
   nonsingular Hessian.
3. **Cancellation in the Armijo test.** Suppose ``\Phi(\lambda) = 6`` and a Newton step near
   convergence reduces ``\Phi`` by ``10^{-18}`` in `Float64`. Explain why checking
   ``\Phi(\lambda + s\delta) \le \Phi(\lambda) + 10^{-4} s F^\top \delta`` via naive subtraction
   can reject the full Newton step ``s = 1``, whereas the `expm1` formulation in
   [`charge_reweight`](@ref) evaluates ``\Delta\Phi(s)`` accurately.
