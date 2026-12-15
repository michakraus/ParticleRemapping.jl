# [Algorithm](@id remap-algorithm)

```@meta
CurrentModule = ParticleRemapping.Remapping
```

This page states the discrete algorithms for gauge rezoning and current-quantile matching step by
step, each accompanied by a hand-verifiable worked example. It closes by combining the two
constructions so that matched velocities from canonical transport serve as targets for exact
moment-conserving gauge rezoning.

## [Gauge rezoning](@id remap-gauge-algorithm)

At ``\mu = 0``, ``\alpha = 0``, the moment constraints and first-order stationarity hold trivially
for zero targets ``\mu^* = 0``, and every diagonal curvature equals ``H_a = w_a / s^2 > 0``. A
homotopy continuation [NocedalWright:2006](@cite) tracks this branch of strict local minimisers
from ``\tau = 0`` toward the full targets at ``\tau = 1``.

!!! info "Algorithm (gauge rezoning)"
    Input: 1D-1V markers ``(x_a, v_a, w_a)``, constrained moment set ``\mathcal{K}``, scale ``s``,
    initial continuation step ``\Delta\tau_0``, smallest step ``\Delta\tau_{\min}``, tolerances
    `tol` and `steptol`, Newton iteration limit `maxit`, and linear `solver` (`:schur` or `:kkt`).

    1. Compute ``p_a = m w_a v_a``, shape-function values ``S_i(x_a)``, constraint scales
       ``\sigma_{i,k} = \mathcal{M}_i^{(k)}[w, |v|]``, and target log-stretches ``\mu^*``. Set
       ``\tau = 0``, ``\mu = 0``, ``\alpha = 0``, and ``\Delta\tau = \Delta\tau_0``.
    2. Set ``\tau' = \min(1, \tau + \Delta\tau)`` and replace ``\mu^*`` by ``\tau' \mu^*`` in
       ``J``. Before iteration ``0``, check that every constraint scale ``\sigma_{i,k}`` is
       non-zero; if any ``\sigma_{i,k} = 0`` (e.g. an empty grid node, or a node where every
       reaching marker has ``v_a = 0`` for ``k = 2``), throw an `ArgumentError` naming the first
       zero-scale constraint ``(k, i)``. Starting from ``(\mu, \alpha)``, repeat up to `maxit`
       times:
        1. evaluate ``c(\mu)``, ``\mathsf{G}``, ``\nabla J``, and ``H`` at the current
           ``(\mu, \alpha)``;
        2. if any ``H_a / w_a \le 0``, reject and go to step 3 with failure;
        3. solve for ``(\Delta\mu, \alpha^+)``: with `solver = :schur`, form
           ``S = \mathsf{G}\operatorname{diag}(H)^{-1}\mathsf{G}^\top``, throw an `ArgumentError`
           if any entry of ``S`` is non-finite, equilibrate by
           ``D = \operatorname{diag}(\mathsf{G}|H|^{-1}\mathsf{G}^\top)^{1/2}`` (with zero
           diagonal entries set to ``1``), solve via the minimum-norm dense SVD pseudo-inverse
           ``\alpha^+ = D^{-1}\operatorname{pinv}(D^{-1} S D^{-1};\, \text{rtol} = 10^{-10}) D^{-1}(c - \mathsf{G}\operatorname{diag}(H)^{-1}\nabla J)``,
           and recover ``\Delta\mu = -\operatorname{diag}(H)^{-1}(\nabla J + \mathsf{G}^\top \alpha^+)``
           (or solve the full sparse KKT system directly with `solver = :kkt`);
        4. stop with success if
           ``\max_{i,k} |c_i^{(k)}| / \sigma_{i,k} < \text{tol}`` and
           ``\max_a |\Delta\mu_a| < \text{steptol}``;
        5. update ``\nu \leftarrow \max(\nu,\, 2 \max_{i,k} |\alpha^+_{(k,i)} \sigma_{i,k}|)``,
           backtrack ``t \in \{1, \tfrac12, \tfrac14, \dots\}`` down to ``t > 10^{-10}`` until
           ``\Psi_\nu(\mu + t\Delta\mu) \le \Psi_\nu(\mu)`` (accepting ``t = 1`` if
           ``t \le 10^{-10}`` only when the scaled residual is already below ``10^{-10}``), and set
           ``\mu \leftarrow \mu + t\Delta\mu``, ``\alpha \leftarrow \alpha^+``.
       Report failure if the iteration budget `maxit` is exhausted.
    3. On success accept ``\tau \leftarrow \tau'`` with ``(\mu, \alpha)`` and grow
       ``\Delta\tau \leftarrow \min(2\Delta\tau, \Delta\tau_0)``. On failure keep the last accepted
       ``(\tau, \mu, \alpha)`` and halve ``\Delta\tau``.
    4. Repeat steps 2–3 until ``\tau = 1`` or ``\Delta\tau < \Delta\tau_{\min}``.
    5. Apply the gauge step with the last accepted ``\mu``: ``W_a = w_a e^{-\mu_a}`` and
       ``V_a = p_a / (m W_a)``, preserving ``P_a = p_a`` to round-off.

The method type is [`GaugeRezoning`](@ref) with default parameters `K = (0, 2)`, `s = 1`,
`dτ0 = 0.05`, `dτmin = 1e-3` (``10^{-3}``), `tol = 1e-13` (``10^{-13}``), `steptol = 1e-10`
(``10^{-10}``), `maxit = 30`, `solver = :schur`, `V_box = nothing`, `barrier = 1e-5`,
`μ_up_cap = 1.0`, `μ_dn_cap = 3.0`, `shape_order = 1`, `vel_weight = 0.0`, and
`target_relax = 1.0`. For the default unconstrained linear-hat problem (`V_box = nothing`,
`shape_order = 1`, `vel_weight = 0`, `target_relax = 1`), step 2 is [`gauge_newton`](@ref), step
2.3 is [`gauge_newton_step`](@ref), and steps 2–4 are [`gauge_homotopy`](@ref), where
`solver = :schur` solves the Jacobi-equilibrated system ``D^{-1} S D^{-1}`` by `pinv`
(`rtol = 1e-10`, with a `LinearAlgebra.QRIteration()` SVD fallback on `LAPACKException`) so
rank-deficient constraint Jacobians still yield a minimum-norm step. When
`shape_order = 3`, `vel_weight > 0`, `target_relax != 1`, or `V_box` is finite with
`solver = :schur` (and `compare_solvers = false`), `remap` uses a direct Schur-complement homotopy
that accumulates ``S`` per marker into pre-allocated buffers (without assembling a sparse
``\mathsf{G}`` matrix on every Newton iteration) and solves ``D^{-1} S D^{-1}`` by Cholesky
factorisation first—falling back to equilibrated `pinv` when Cholesky fails, curvature is
non-positive, or the relative residual exceeds ``10^{-6}``—so large-``N`` cubic B-spline solves
avoid both sparse allocation overhead and unnecessary dense SVD calls while staying invariant to
constraint-row scaling. When `V_box` is finite, the homotopy runs on the boxed barrier objective ``J_{\mathrm{box}}``
with fraction-to-the-boundary damping (``0.99`` of the step to the nearest bound ``\mu_{\min, a}``
or ``\mu_{\max, a}``) so every velocity stays bounded while preserving the diagonal Hessian and
exact closed-loop symplecticity. Setting `shape_order = 3`, `vel_weight > 0`, and
`target_relax < 1` aligns the constraints with cubic B-spline field solvers, prevents tail-marker
over-stretching, and bounds resonant-band velocity shifts ([basis alignment and velocity weighting](@ref remap-gauge)).

```@example gauge
using ParticleRemapping, CairoMakie, Random
Random.seed!(1)
mk = Markers(2π .* rand(400), randn(400), 0.5 .+ rand(400))
method = GaugeRezoning(PeriodicGrid(2π, 8); K = (0, 2), dτ0 = 0.25)
r = remap(method, mk)
(τ = r.info.τ, min_curvature = r.info.min_curvature,
    gap_before = mean_gap_ratio(method.grid, mk.x, mk.v),
    gap_after = mean_gap_ratio(method.grid, r.markers.x, r.markers.v),
    report = conservation_report(mk, r.markers; grid = method.grid))
```

The continuation terminates before ``\tau = 1`` when the solution branch hits a fold: some
curvature ``H_a`` tends to zero and no nearby local minimiser continues the branch. The final
``\tau`` quantifies the fraction of the target spread compatible with the constraints. The
[single-constraint worked example](@ref remap-charge-example) exhibits this fold mechanism in
closed form; note that it is a fold of the constrained optimisation branch, distinct from the
[velocity–momentum fold](@ref velocity-momentum-fold) of the continuum sheet map.

### [Worked example: eight markers on two nodes](@id remap-eight-example)

!!! info "Example (the algorithm step by step)"
    Take the periodic interval ``[0, 2)`` with ``N_g = 2`` nodes, ``x_1 = 0`` and ``x_2 = 1``,
    ``\Delta x = 1``, ``m = 1``, ``s = 1``, and ``\mathcal{K} = \{0, 2\}``. Eight equal-weight
    markers (``w_a = 0.25``) with positive velocities sit four per cell. The linear hat functions
    are ``S_1(x) = 1 - x`` on ``[0, 1)``, ``S_1(x) = x - 1`` on ``[1, 2)``, and ``S_2 = 1 - S_1``.

**Step 1: data, targets, and scales.**

| marker ``a`` | 1    | 2      | 3      | 4    | 5    | 6       | 7       | 8    |
|:-------------|:-----|:-------|:-------|:-----|:-----|:--------|:--------|:-----|
| ``x_a``      | 0.2  | 0.4    | 0.6    | 0.8  | 1.2  | 1.4     | 1.6     | 1.8  |
| ``v_a``      | 1.00 | 1.05   | 1.10   | 2.50 | 0.50 | 1.80    | 1.85    | 1.90 |
| ``S_1(x_a)`` | 0.8  | 0.6    | 0.4    | 0.2  | 0.2  | 0.4     | 0.6     | 0.8  |
| ``V^*_a``    | 1.0  | 1.5    | 2.0    | 2.5  | 0.5  | 0.9667  | 1.4333  | 1.9  |
| ``\mu^*_a``  | 0    | 0.3567 | 0.5978 | 0    | 0    | −0.6217 | −0.2552 | 0    |

Each cell forms one velocity-sign group, and the targets space speeds evenly between the extreme
speeds of each cell. The charge scales are ``\mathcal{M}_1^{(0)} = \mathcal{M}_2^{(0)} = 1``, with
corresponding energy scales ``\mathcal{M}_i^{(2)}``. At the unconstrained targets, the residual is
``c(\mu^*) = (c^{(0)}_1, c^{(0)}_2, c^{(2)}_1, c^{(2)}_2) = (0.0398, 0.0609, -0.0958, -0.1063)``:
the targets add charge and remove kinetic energy at both nodes.

**Why homotopy is needed.** A direct Newton step from ``\mu = 0``, ``\alpha = 0`` at full targets
``\tau = 1`` yields ``\max_a |\Delta\mu_a| = 0.56`` and updated multipliers whose smallest
curvature is ``H_a / w_a = -0.065``. Step 2.2 rejects this non-convex iterate immediately.

**Steps 2–4: homotopy continuation.** With ``\Delta\tau_0 = 1/4``, continuation reaches ``\tau = 1``
in four accepted steps, ``\tau = 0.25, 0.5, 0.75, 1``, without a rejection. Each step warm-starts
from the previous solution and converges quadratically; the final step ``\tau = 1`` proceeds as:

| iteration | ``\max \lvert c \rvert / \text{scale}`` | ``\max_a \lvert\Delta\mu_a\rvert`` | ``\min_a H_a/w_a`` |
|:----------|:----------------------------------------|:-----------------------------------|:-------------------|
| 0         | ``8.7 \times 10^{-15}``                 | ``1.65 \times 10^{-1}``            | 0.740              |
| 1         | ``3.5 \times 10^{-3}``                  | ``1.81 \times 10^{-2}``            | 0.791              |
| 2         | ``5.8 \times 10^{-5}``                  | ``3.42 \times 10^{-4}``            | 0.824              |
| 3         | ``1.95 \times 10^{-8}``                 | ``1.19 \times 10^{-7}``            | 0.826              |
| 4         | ``3.9 \times 10^{-15}``                 | ``1.18 \times 10^{-13}``           | 0.826              |

Every iteration accepts the full Newton step length ``t = 1``. The ``4 \times 4`` Schur-complement
solve matches the full ``12 \times 12`` KKT solve to backward-stable round-off: across every step
of the continuation, the maximum discrepancy in ``(\Delta\mu, \alpha^+)`` stays below
``\max(1, \max\lvert\alpha\rvert)\,\kappa(S)\,8\varepsilon``, where ``\kappa(S)`` is the largest
condition number of the Schur matrix along the path.

**Step 5: final state.** The converged multipliers are

```math
(\alpha^{(0)}_1, \alpha^{(0)}_2, \alpha^{(2)}_1, \alpha^{(2)}_2)
= (-0.1184, 0.1688, -0.0446, 0.0260) ,
```

yielding the remapped markers:

| marker ``a``  | 1        | 2       | 3       | 4       | 5       | 6        | 7        | 8       |
|:--------------|:---------|:--------|:--------|:--------|:--------|:---------|:---------|:--------|
| ``\mu_a``     | −0.0336  | 0.3806  | 0.6315  | 0.0312  | 0.0977  | −0.5262  | −0.2145  | 0.0591  |
| ``\lambda_a`` | 0.9669   | 1.4632  | 1.8805  | 1.0317  | 1.1026  | 0.5908   | 0.8070   | 1.0609  |
| ``V_a``       | 0.9669   | 1.5363  | 2.0685  | 2.5792  | 0.5513  | 1.0635   | 1.4929   | 2.0157  |
| ``W_a``       | 0.2585   | 0.1709  | 0.1329  | 0.2423  | 0.2267  | 0.4231   | 0.3098   | 0.2356  |
| ``H_a/w_a``   | 0.908    | 0.971   | 1.024   | 1.185   | 1.104   | 1.087    | 0.951    | 0.826   |

Stationarity holds to ``4 \times 10^{-14}``, all four constraints to ``4 \times 10^{-15}``, and the
grid current and every momentum ``p_a = m W_a V_a`` to round-off. Because every ``H_a > 0``, the
second-order sufficient proposition confirms a strict local minimiser. The ratio of largest to mean
speed gap drops from ``2.80`` to ``1.06`` in cell 1 and from ``2.79`` to ``1.07`` in cell 2. The
end markers (whose targets are ``\mu^* = 0``) shift by up to ``0.1`` in log-stretch to balance
nodal charge and energy.

The example is built by [`eight_marker_example`](@ref) and run by [`eight_marker_homotopy`](@ref)
([verification](@ref remap-verification)):

```@example gauge
data = eight_marker_homotopy()
info = data.result.info
(rejected = data.direct.iterations[end].min_curvature,
    τ = [h.τ for h in info.history], α = info.α, μ = info.μ,
    V = data.result.markers.v, W = data.result.markers.w)
```

```@example gauge
plot_eight_marker_example(data)
```

*The eight-marker example. (a) Markers in ``(x, v)`` before (open) and after (filled); marker area
is proportional to weight, grey bars show targets, and dashed lines mark nodes. (b) Scaled
constraint residual across Newton iterations of each homotopy step. (c) Smallest curvature
``H_a/w_a`` along the continuation; the cross marks the rejected direct attempt without homotopy.*

The animation follows the markers along the continuation from ``\tau = 0`` to ``\tau = 1``:

```@example gauge
animate_eight_marker_homotopy("remapping-ex2-homotopy.mp4", data); nothing # hide
```

```@raw html
<video src="./remapping-ex2-homotopy.mp4" controls loop muted playsinline style="width:100%"></video>
```

## [Convex KL-entropy gauge projection](@id remap-moment-project-algorithm)

When a spatial-redistribution map moves markers to new canonical coordinates ``(X_a, P_a)`` whose
initial weights ``w^{\mathrm{pr}}_a`` do not reproduce the pre-remap nodal charge
``M_i^{(0),\mathrm{ref}}`` and global kinetic energy ``K_{\mathrm{ref}}``,
[`gauge_moment_project`](@ref) projects the weights onto the exact moment manifold in ``W``-space
([derivation](@ref remap-moment-project)).

!!! info "Algorithm (convex KL-entropy gauge projection)"
    Input: redistributed markers `(X, P, w_pr)` (`mk_in`), pre-remap reference markers (`mk_ref`),
    `PeriodicGrid` `grid`, velocity bound `V_box` (default `Inf`), barrier weight `barrier`
    (default ``10^{-6}``), homotopy steps `dτ0 = 1.0`, `dτmin = 1e-4`, tolerances `tol = 1e-12`,
    `steptol = 1e-9`, and `maxit = 40`.

    1. Evaluate the pre-remap targets ``M_i^{(0),\mathrm{ref}} = \sum_a w^{\mathrm{ref}}_a S_i(x^{\mathrm{ref}}_a)``
       and ``K_{\mathrm{ref}} = \sum_a (p^{\mathrm{ref}}_a)^2 / (2 m w^{\mathrm{ref}}_a)``, the
       shape matrix ``S_{ia} = S_i(X_a)``, and the initial moments ``(M^{(0)}_{\mathrm{in}}, K_{\mathrm{in}})``
       from strictly feasible weights ``W^{(0)}_a = \max(w^{\mathrm{pr}}_a, 1.05 W_{\min, a} + 10^{-14})``,
       where ``W_{\min, a} = |P_a| / (m V_{\mathrm{box}})``.
    2. Continue along the linear target homotopy
       ``(M^{(0)}(\tau), K(\tau)) = (1 - \tau)(M^{(0)}_{\mathrm{in}}, K_{\mathrm{in}}) + \tau (M^{(0),\mathrm{ref}}, K_{\mathrm{ref}})``
       starting with a direct attempt at ``\tau = 1`` (`dτ0 = 1.0`):
        1. evaluate the constraint residual ``c(W) \in \mathbb{R}^{N_g + 1}``, its sparse Jacobian
           ``\mathsf{G}(W)``, the KL-barrier gradient ``\nabla \Phi(W)``, and the diagonal Hessian
           ``H_a(W, \beta)``;
        2. if any ``H_a \le 0``, reject the step so the outer homotopy halves ``\Delta\tau``;
        3. solve the ``(N_g + 1) \times (N_g + 1)`` Jacobi-equilibrated Schur-complement system
           ``S \alpha^+ = c - \mathsf{G} \operatorname{diag}(H)^{-1} \nabla \Phi`` via
           `_equilibrated_pinv` and recover ``\Delta W = -\operatorname{diag}(H)^{-1}(\nabla \Phi + \mathsf{G}^\top \alpha^+)``;
        4. damp ``t \le 0.99 \, t_{\max}`` so ``W + t \Delta W > W_{\min}`` stays strictly feasible,
           and backtrack on the scaled ``\ell^1`` merit function until convergence (`res < tol` and
           ``\max_a |\Delta W_a| / W_a < \text{steptol}``).
    3. Return `from_canonical(X, P, W; m)` together with the achieved ``\tau`` and relative mass,
       kinetic-energy, and nodal-charge residuals `(dM, dK, dQ)`.

## [Current-quantile matching](@id remap-matching)

The discrete transport algorithm replaces the continuum cumulative momentum integral by a midpoint
cumulative sum over markers in each spatial cell. Let ``\hat{f}(x, v) \ge 0`` be the density to be
preserved—either an analytical expression or a numerical density from a reference solver—and define
its cell-averaged cumulative current on each sign branch:

```math
\hat{F}_c(V) = \frac{1}{\Delta x} \int_{C_c} \int_0^V \hat{f}(X, V') \, V' \, \mathrm{d}V' \,
\mathrm{d}X .
```

The package provides two target representations implementing [`cell_cumulative_current`](@ref),
[`cell_current_total`](@ref), and [`cell_current_inverse`](@ref):

- [`SeparableMaxwellianTarget`](@ref) represents separable densities ``\hat{f}(x, v) = J(x) M(v)``
  via the cell means ``\bar{J}_c`` of ``J``, so ``\hat{F}_c(V) = \bar{J}_c \, G(V)`` is inverted in
  closed form through [`maxwellian_current_inverse`](@ref).
- [`DensityTarget`](@ref) represents any general non-negative 1D-1V density ``\hat{f}(x, v)``,
  periodic on ``[0, L)`` and possibly non-separable or asymmetric between ``v > 0`` and ``v < 0``.
  It tabulates ``\hat{F}_c(sV)`` on `nv + 1` equidistant speeds in ``[0, v_{\max}]`` using the
  midpoint rule on `nx` spatial points per cell and the composite trapezoidal rule in velocity
  (defaults `nx = 8`, `nv = 400`), inverting the table by piecewise-linear interpolation.

Because ``\tilde{n} \, \mathrm{d}X \, \mathrm{d}P`` counts markers, the cell average of
``\Phi_X(P)`` discretises to a cumulative sum of canonical momenta:

```math
\frac{1}{\Delta x} \int_{C_c} \Phi_X(P) \, \mathrm{d}X
= \frac{1}{m \Delta x} \iint_{C_c \times [0, P]} P' \, \tilde{n} \, \mathrm{d}X \, \mathrm{d}P'
\approx \frac{1}{m \Delta x} \sum_{X_a \in C_c, \; 0 < P_a < P} P_a .
```

Evaluating the sum at a marker's own momentum counts half of that marker (the midpoint rule).
Equating the two cell averages produces the discrete matching algorithm.

!!! info "Algorithm (current-quantile matching)"
    Input: 1D-1V markers ``(x_a, v_a, w_a)``, a canonical map ``\psi`` (for instance a cotangent
    lift integrated by classical fourth-order Runge–Kutta [HairerLubichWanner:2006](@cite)), and a
    target supplying ``\hat{F}_c`` for every cell and sign branch.

    1. Compute ``p_a = m w_a v_a`` and ``(X_a, P_a) = \psi(x_a, p_a)``.
    2. For each cell ``C_c`` and each sign ``s \in \{+1, -1\}``, sort the markers with
       ``X_a \in C_c`` and ``\operatorname{sgn}(P_a) = s`` by ``|P_a|``:
       ``|P_{(1)}| \le \dots \le |P_{(n)}|``. (Any marker with ``P_a = 0`` lies on neither branch
       and triggers an `ArgumentError`.)
    3. Form the midpoint cumulative momenta
       ``\Pi_{(r)} = \big( \sum_{j < r} |P_{(j)}| + \tfrac{1}{2} |P_{(r)}| \big) / (m \, \Delta x)``
       and the discrete compatibility residual
       ``R_c^s = \sum_j |P_{(j)}| / \big( m \, \Delta x \, |\hat{F}_c(s \infty)| \big) - 1``.
    4. Close the discrete branch totals by rescaling ``\Pi_{(r)} \leftarrow \Pi_{(r)} / (1 + R_c^s)``
       so that the cumulative momentum terminates at ``|\hat{F}_c(s\infty)|``.
    5. Invert the cumulative current to set ``|V_{(r)}| = \hat{F}_c^{-1}(\Pi_{(r)})`` on branch
       ``s``, ``V_{(r)} = s |V_{(r)}|``, and ``W_{(r)} = |P_{(r)}| / (m \, |V_{(r)}|)``.

The method type is [`CurrentQuantileMatching`](@ref); steps 2–5 are [`current_quantile_match`](@ref)
and steps 3–5 on one branch are [`branch_quantile_matching`](@ref).

Because steps 2–5 modify only velocities and weights at fixed ``(X, P)``, they constitute a gauge
step. By the [factorisation lemma](@ref factorisation-lemma), the composite map is exactly
symplectic for ``\omega_N`` whenever ``\psi`` is canonical, and ``P_a = m W_a V_a`` holds to
round-off. Step 4 absorbs finite-sample fluctuations in the cell momentum totals; a large
``|R_c^s|`` diagnoses an incompatible canonical map ``\psi`` for which the representation of
``\hat{f}`` breaks down. For a related gauge-step effect where weights are assigned from a density
estimate at fixed momenta, see
[reweighting at fixed momenta](@ref sliced-failure-reweighting).

On ``4000`` markers sampled from ``f = (1 + 0.4 \cos x) M(v)`` in ``8`` cells, matching after
``\psi = \mathrm{id}`` yields sampling-level compatibility residuals and preserves every momentum
to round-off:

```@example transport
using ParticleRemapping
small = quantile_matching_setup(; N = 4000, Ng = 8)
r = remap(small.identity, small.markers)
(max_residual = r.info.max_residual,
    momentum = maximum(abs.(momentum(r.markers) .- momentum(small.markers)) ./
                       abs.(momentum(small.markers))))
```

For a non-separable density with asymmetric velocity branches—such as a spatially modulated shifted
Maxwellian—[`DensityTarget`](@ref) tabulates the positive and negative branch currents separately:

```@example transport
using Random
grid_ns = PeriodicGrid(2π, 8)
f_nonsep(x, v) = (1 + 0.3cos(x)) * exp(-(v - 0.3sin(x))^2 / 2) / sqrt(2π)
dt = DensityTarget(grid_ns, f_nonsep; vmax = 6.0)
rng = Random.Xoshiro(7)
xs = Float64[]
while length(xs) < 4000
    u = 2π * rand(rng)
    rand(rng) * 1.3 < 1 + 0.3cos(u) && push!(xs, u)
end
vs = [0.3sin(x) + randn(rng) for x in xs]
mk_ns = Markers(xs, vs, fill(2π / 4000, 4000))
r_ns = remap(CurrentQuantileMatching(grid_ns, (x, p) -> (x, p), dt), mk_ns)
(cell2_branches = (cell_current_total(dt, 2, 1), cell_current_total(dt, 2, -1)),
    cell6_branches = (cell_current_total(dt, 6, 1), cell_current_total(dt, 6, -1)),
    max_residual = r_ns.info.max_residual,
    momentum = maximum(abs.(momentum(r_ns.markers) .- momentum(mk_ns)) ./
                       abs.(momentum(mk_ns))))
```

### [Worked example: five markers in one cell](@id remap-five-example)

!!! info "Example (the matching step by step)"
    Take one cell of width ``\Delta x = 1`` with ``m = 1``, target ``\hat{f} = M(v)`` (so
    ``\bar{J}_c = 1`` and ``\hat{F}_c = G``), and five markers on the positive branch with equal
    weights ``w_0 = 0.1`` and velocities ``v = (0.2, 0.5, 0.75, 1.1, 1.45)``. The positive branch
    represents total charge ``\int_0^\infty M = 1/2``, carried exactly by five markers of weight
    ``0.1``.

1. Sorted canonical momenta: ``|P| = m w_0 v = (0.02, 0.05, 0.075, 0.11, 0.145)``.
2. Midpoint cumulative momenta: ``\Pi = (0.01, 0.045, 0.1075, 0.2, 0.3275)``; for example,
   ``\Pi_{(3)} = 0.02 + 0.05 + 0.075/2 = 0.1075``.
3. Total branch current: ``\sum |P| / (m \Delta x) = 0.4``, compared with
   ``\hat{F}_c(\infty) = 1/\sqrt{2\pi} = 0.39894``, giving ``R = 0.00265``.
4. Rescaled quantiles: ``\Pi / (1 + R) = (0.00997, 0.04488, 0.10722, 0.19947, 0.32663)``.
5. Inverted speeds via ``G^{-1}``, e.g.
   ``V_{(5)} = \sqrt{-2 \ln (1 - \sqrt{2\pi} \cdot 0.32663)} = 1.8482``, and weights
   ``W_{(r)} = |P_{(r)}| / (m V_{(r)})``:

| ``r``       | 1       | 2       | 3       | 4       | 5       |
|:------------|:--------|:--------|:--------|:--------|:--------|
| ``v_{(r)}`` | 0.2     | 0.5     | 0.75    | 1.1     | 1.45    |
| ``V_{(r)}`` | 0.2250  | 0.4886  | 0.7912  | 1.1774  | 1.8482  |
| ``W_{(r)}`` | 0.0889  | 0.1023  | 0.0948  | 0.0934  | 0.0785  |

Each remapped marker lands on its exact current quantile of ``M``:
``\hat{F}_c(V_{(r)}) = \Pi_{(r)}/(1 + R)`` holds to ``2 \times 10^{-17}``, whereas the old
velocities miss those quantiles by up to ``0.067``. Every momentum is preserved identically, so the
current is exact; charge and kinetic energy are reproduced only to the accuracy of the five-point
quantile rule (``\sum W = 0.458`` and ``\sum W V^2 = 0.486`` against ``1/2`` for both, compared
with ``0.5`` and ``0.417`` initially). Quantile error shrinks as the number of markers per cell and
branch increases (the [numerical example](@ref remap-transport-example) uses roughly ``6000``).
When exact charge and energy conservation are required, the matched velocities serve as targets for
[gauge rezoning](@ref remap-gauge).

The example is implemented by [`quantile_matching_example`](@ref)
([verification](@ref remap-verification)):

```@example transport
e = quantile_matching_example()
(Π = e.Π, R = e.R, Πc = e.Πc, V = e.V, W = e.W, charge = sum(e.W),
    energy = sum(e.W .* e.V .^ 2),
    miss = maximum(abs.(e.Jbar .* maxwellian_current.(e.v) .- e.Πc)))
```

```@example transport
using CairoMakie
plot_matching_example(e)
```

*The five-marker example. (a) Cumulative current ``\hat{F}(V)``; each closed quantile (dashed
horizontal) maps to its matched velocity (filled), compared with the initial velocities (open).
(b) Weights before (grey) and after matching.*

The animation builds the matching one marker at a time:

```@example transport
animate_matching_example("remapping-ex4-matching.mp4", e); nothing # hide
```

```@raw html
<video src="./remapping-ex4-matching.mp4" controls loop muted playsinline style="width:100%"></video>
```

## [Combining the two constructions](@id remap-comparison)

Gauge rezoning and canonical transport trade off exact moment conservation against density
consistency; [properties](@ref remapping-properties) compares them side by side, and the
[chapter comparison](../comparison.md) places both alongside the other constructions in the manual.

The two constructions compose cleanly. Current-quantile matching produces velocities consistent
with a target density ``\hat{f}``; supplying those matched velocities as log-stretch targets
``\mu^*_a = \ln(V_a / v_a)`` to [`GaugeRezoning`](@ref) via `remap(::GaugeRezoning, markers; targets)`
restores exact grid charge and exact kinetic energy while keeping symplecticity. Grid current
remains exact whenever ``\psi`` preserves the discrete grid current. Below, matched velocities from
``\psi = \mathrm{id}`` drive charge- and energy-conserving gauge rezoning:

```@example comparison
using ParticleRemapping
grid = PeriodicGrid(2π, 8)
target = SeparableMaxwellianTarget(grid, 0.4)
mk = quantile_matching_setup(; N = 8000, Ng = 8).markers
matched = remap(CurrentQuantileMatching(grid, (x, p) -> (x, p), target), mk).markers
μstar = log.(matched.v ./ mk.v)
r = remap(GaugeRezoning(grid; K = (0, 2), dτ0 = 0.25), mk; targets = μstar)
(τ = r.info.τ, report = conservation_report(mk, r.markers; grid))
```
