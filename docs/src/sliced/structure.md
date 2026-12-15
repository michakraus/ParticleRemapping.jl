# [The stages and their structure](@id sliced-structure)

```@meta
CurrentModule = ParticleRemapping.SlicedRedistribution
```

The foundations establish when a redistribution of weighted markers is symplectic — in the
[three forms of the condition](@ref symplecticity-conditions) (full state space, constant-weight
leaf, and pseudo-time flow) — and prove why any map acting on each marker independently preserves
every phase-space hole ([uncoupled maps](@ref uncoupled-maps)). This page derives the three
algebraic building blocks of the sliced redistribution from first principles — the sliced quantile
potential ``S(u)``, the attenuation factor ``\kappa_b``, and the momentum-conserving squeeze matrix
``M`` — and proves four structural statements:

1. coupling markers is necessary but not sufficient to fill a hole;
2. each sliced quantile cotangent lift is a global symplectic diffeomorphism on ``\mathbb{R}^{2N}``;
3. the weight squeeze is an ``O(N)`` linear canonical map that conserves total momentum;
4. the composed map satisfies ``\mathcal{R}^* \omega_N = \omega_N`` for frozen data, whereas
   composing a remap with a subsequent weight-dependent Hamiltonian flow produces an explicit
   composition defect.

Suites 1–4 of the [structural suites](@ref sliced-suites) and the
[verification ledger](@ref sliced-verification) test every statement numerically with ForwardDiff
Jacobians and negative controls.

## [Coupling is necessary, not sufficient](@id sliced-coupling-not-sufficient)

A canonical map of the full ``N``-marker ensemble preserves the ``2Nd``-dimensional phase-space
volume of ``\mathbb{R}^{2Nd}``, not the single-marker volume in ``\mathbb{R}^{2d}``. Coupling the
markers therefore removes the [obstruction of uncoupled maps](@ref uncoupled-maps).

Coupling alone, however, is not sufficient to fill a hole. By Brenier's polar factorisation theorem
[Brenier:1991, Villani:2009](@cite), the one-dimensional optimal transport map pushing a marginal
density onto a uniform target is the unique monotone quantile map, the gradient of a convex
potential. When a single quantile lift acts on all ``N`` markers at once (one slice), each marker's
rank approaches its marginal cumulative distribution function as ``N \to \infty``, so the lift
effectively depends only on that marker's own coordinate. If both one-dimensional marginals are
already uniform — as on the [checkerboard](@ref sliced-checkerboard) — a marginal quantile lift is
close to the identity and leaves the empty quadrants empty.

The **Knothe–Rosenblatt rearrangement** [Rosenblatt:1952, Knothe:1957, Villani:2009](@cite) resolves
this by conditioning: it transports one coordinate conditionally on the remaining coordinates,
reducing multivariate rearrangement to a triangular sequence of explicit one-dimensional quantile
maps. Discretely, partitioning markers into velocity slices ``S_1, \dots, S_{B_v}`` approximates
conditioning on ``v``: within a narrow velocity band, the conditional position distribution is no
longer uniform across a checkerboard hole, so a one-dimensional quantile lift spreads positions
across the entire box regardless of their global correlation with ``v``.

## [The sliced quantile lift](@id sliced-lift-structure)

### First-principles derivation of ``S(u)``

Fix a partition of ``\{1, \dots, N\}`` into ``B`` slices ``S_1, \dots, S_B`` of sizes ``n_b``, an
ordering ``a_1, \dots, a_{n_b}`` of each slice, strictly increasing centred target quantiles
``\tau^{(b)}_1 < \dots < \tau^{(b)}_{n_b}`` with ``\sum_{r=1}^{n_b} \tau^{(b)}_r = 0``, relaxation
parameters ``\beta_{\mathrm{mean}}, \beta_{\mathrm{intra}} \in [0, 1)``, a mollifier width
``\varepsilon > 0``, and positive attenuation factors ``\kappa_b > 0``.

We construct a strictly convex potential ``S : \mathbb{R}^N \to \mathbb{R}`` in three steps so that
its gradient ``\tilde{u} = \nabla S(u)`` approximates the conditional quantile map while its
Hessian ``\nabla^2 S(u)`` stays uniformly positive definite for the cotangent lift
``\tilde{v} = v^{\mathrm{anc}} + (\nabla^2 S(u))^{-1}(v - v^{\mathrm{anc}})``.

**Step 1: 1D quantile optimal transport as a pairwise potential.**
For strictly ordered targets ``\tau^{(b)}_1 < \dots < \tau^{(b)}_{n_b}`` with zero mean, note that
``\lvert \tau^{(b)}_r - \tau^{(b)}_s \rvert \operatorname{sign}(r - s) = \tau^{(b)}_r - \tau^{(b)}_s``
for every pair ``(r, s)``. Summing over ``s = 1, \dots, n_b`` and using
``\sum_s \tau^{(b)}_s = 0`` yields the identity

```math
\frac{1}{n_b} \sum_{s=1}^{n_b} \big\lvert \tau^{(b)}_r - \tau^{(b)}_s \big\rvert \operatorname{sign}(r - s)
= \frac{1}{n_b} \sum_{s=1}^{n_b} (\tau^{(b)}_r - \tau^{(b)}_s)
= \tau^{(b)}_r .
```

When the markers in slice ``b`` are strictly ordered as ``u_{a_1} < u_{a_2} < \dots < u_{a_{n_b}}``,
``\operatorname{sign}(u_{a_r} - u_{a_s}) = \operatorname{sign}(r - s)`` for all ``r \ne s``. Since
``\frac{\partial}{\partial u_{a_r}} \lvert u_{a_r} - u_{a_s} \rvert = \operatorname{sign}(u_{a_r} - u_{a_s})``,
the convex piecewise-linear pairwise energy

```math
S_{\mathrm{OT}, b}(u)
= \frac{1}{2 n_b} \sum_{r, s = 1}^{n_b} \big\lvert \tau^{(b)}_r - \tau^{(b)}_s \big\rvert \,
  \lvert u_{a_r} - u_{a_s} \rvert
```

has gradient ``\partial S_{\mathrm{OT}, b} / \partial u_{a_r} = \tau^{(b)}_r`` — the exact
one-dimensional quantile optimal-transport map onto ``\tau^{(b)}`` [Brenier:1991, Villani:2009](@cite).

**Step 2: Smooth hyperbolic mollification.**
The piecewise-linear potential ``S_{\mathrm{OT}, b}`` is non-differentiable at coincidences
``u_{a_r} = u_{a_s}`` and has zero second derivative everywhere else, so its Hessian is singular and
cannot drive a cotangent lift. Replacing each absolute value by the smooth convex hyperbola
``\sqrt{(u_{a_r} - u_{a_s})^2 + \varepsilon^2}`` (with ``\varepsilon > 0``) and scaling by
``1 / \kappa_b`` gives the smooth pairwise energy

```math
S_{\varepsilon, b}(u)
= \frac{1}{2 n_b \kappa_b} \sum_{r, s = 1}^{n_b}
  \big\lvert \tau^{(b)}_r - \tau^{(b)}_s \big\rvert \sqrt{(u_{a_r} - u_{a_s})^2 + \varepsilon^2} ,
```

whose Hessian is a positive-semidefinite weighted graph Laplacian ``\Lambda_b`` on slice ``b`` with
zero row sums (``\Lambda_b \mathbf{1}_b = 0``).

**Step 3: ANOVA orthogonal subspace decomposition ``\mathbb{R}^N = E_0 \oplus E_1 \oplus E_2``.**
Decompose ``\mathbb{R}^N`` into three mutually orthogonal subspaces (the one-way ANOVA splitting of
the partition ``S_1, \dots, S_B``):

```math
\mathbb{R}^N = E_0 \oplus E_1 \oplus E_2 ,
```

where

- ``E_0 = \operatorname{span}\{\mathbf{1}\}`` is the one-dimensional subspace of constant vectors,
  with orthogonal projection ``(P_0 u)_a = \bar{u} = \frac{1}{N} \sum_{c=1}^{N} u_c``;
- ``E_1 = \{w \in \mathbb{R}^N : w \text{ is constant on each } S_b \text{ and } \mathbf{1}^\top w = 0\}``
  captures slice-mean contrasts, with ``(P_1 u)_a = \bar{u}_b - \bar{u}`` for ``a \in S_b`` and
  ``\bar{u}_b = \frac{1}{n_b} \sum_{c \in S_b} u_c``;
- ``E_2 = \{w \in \mathbb{R}^N : \sum_{a \in S_b} w_a = 0 \text{ for all } b\}`` captures
  intra-slice deviations, with ``(P_2 u)_a = u_a - \bar{u}_b`` for ``a \in S_b``.

Because ``P_0``, ``P_1``, and ``P_2`` are mutually orthogonal projections summing to ``I``, the
identity quadratic potential ``\tfrac{1}{2}\lVert u \rVert_2^2`` splits orthogonally into
``\tfrac{1}{2}\lVert P_0 u \rVert_2^2 + \tfrac{1}{2}\lVert P_1 u \rVert_2^2 + \tfrac{1}{2}\lVert P_2 u \rVert_2^2``.
To preserve the global mean (weight ``1`` on ``E_0``), relax slice means towards ``\bar{u}`` by
``\beta_{\mathrm{mean}} \in [0, 1)`` (weight ``1 - \beta_{\mathrm{mean}}`` on ``E_1``), and blend
intra-slice deviations with the mollified quantile energy by ``\beta_{\mathrm{intra}} \in [0, 1)``
(weight ``1 - \beta_{\mathrm{intra}}`` on ``E_2`` plus ``\beta_{\mathrm{intra}} \sum_b S_{\varepsilon, b}``),
we arrive directly at the **sliced quantile potential**:

```math
\begin{aligned}
S(u) ={}& \frac{1}{2N} \Big( \sum_{c=1}^{N} u_c \Big)^2
       + \frac{1 - \beta_{\mathrm{mean}}}{2} \sum_{b=1}^{B} n_b \, (\bar{u}_b - \bar{u})^2
       + \frac{1 - \beta_{\mathrm{intra}}}{2} \sum_{b=1}^{B} \sum_{a \in S_b} (u_a - \bar{u}_b)^2 \\
      &+ \sum_{b=1}^{B} \frac{\beta_{\mathrm{intra}}}{2 n_b \kappa_b} \sum_{r, s = 1}^{n_b}
         \big\lvert \tau^{(b)}_r - \tau^{(b)}_s \big\rvert \sqrt{(u_{a_r} - u_{a_s})^2 + \varepsilon^2} .
\end{aligned}
```

### Gradient, Hessian, and attenuation factor ``\kappa_b``

Differentiating ``S(u)`` term by term using ``P_0 + P_1 + P_2 = I`` gives, for marker ``a = a_r``
in slice ``b``,

```math
\tilde{u}_a = \frac{\partial S}{\partial u_a}
  = \beta_{\mathrm{mean}} \, \bar{u} + (\beta_{\mathrm{intra}} - \beta_{\mathrm{mean}}) \, \bar{u}_b
  + (1 - \beta_{\mathrm{intra}}) \, u_a
  + \frac{\beta_{\mathrm{intra}}}{n_b \kappa_b} \sum_{s=1}^{n_b} \big\lvert \tau^{(b)}_r - \tau^{(b)}_s \big\rvert
    \frac{u_a - u_{a_s}}{\sqrt{(u_a - u_{a_s})^2 + \varepsilon^2}} ,
```

and the symmetric Hessian

```math
\nabla^2 S(u) = \frac{\beta_{\mathrm{mean}}}{N} \mathbf{1} \mathbf{1}^\top
  + \sum_{b=1}^{B} \frac{\beta_{\mathrm{intra}} - \beta_{\mathrm{mean}}}{n_b} \mathbf{1}_b \mathbf{1}_b^\top
  + (1 - \beta_{\mathrm{intra}}) \, I + \sum_{b=1}^{B} \Lambda_b(u) ,
```

where ``\mathbf{1}_b`` is the indicator vector of slice ``b`` and ``\Lambda_b(u)`` is the weighted
graph Laplacian on slice ``b`` with non-negative off-diagonal edge weights

```math
w_{rs}^{(b)}(u) = \frac{\beta_{\mathrm{intra}}}{n_b \kappa_b} \big\lvert \tau^{(b)}_r - \tau^{(b)}_s \big\rvert
  \frac{\varepsilon^2}{\big((u_{a_r} - u_{a_s})^2 + \varepsilon^2\big)^{3/2}} \ge 0 \qquad (r \ne s) .
```

The functions [`sliced_quantile_potential`](@ref), [`split_quantile_ot_lift`](@ref), and
[`sliced_quantile_hessian`](@ref) compute ``S``, ``\nabla S``, and ``\nabla^2 S``; the
[verification ledger](@ref sliced-verification) records their ForwardDiff derivative checks.

**Derivation of ``\kappa_b``.**
Let ``R_b = \tfrac{1}{2}(\tau^{(b)}_{n_b} - \tau^{(b)}_1)`` be the half-span of slice ``b``'s
targets and define the dimensionless mollifier width ``\rho = \varepsilon / R_b``. For finite
``\varepsilon > 0``, the mollified sign ``\Delta u / \sqrt{\Delta u^2 + \varepsilon^2}`` is
strictly smaller in magnitude than ``1``, shrinking the spread of the quantile term — by
``O(1)`` when ``\varepsilon \ll R_b`` and by ``O(R_b / \varepsilon) = O(1/\rho)`` when
``\varepsilon \gg R_b``. To compensate this attenuation smoothly across both regimes, define the
attenuation factor ``\kappa_b \in (0, 1]`` by the self-consistent rational balance

```math
\kappa = \frac{1}{\kappa + \rho} \quad \Longleftrightarrow \quad \kappa^2 + \rho\kappa - 1 = 0 .
```

Because the product of the two roots of ``\kappa^2 + \rho\kappa - 1 = 0`` is ``-1 < 0``, there is a
unique positive root, obtained directly from the quadratic formula:

```math
\kappa_b = \frac{\sqrt{4 + \rho^2} - \rho}{2} , \qquad
\rho = \frac{\varepsilon}{\max\big(\tfrac{1}{2}(\tau^{(b)}_{n_b} - \tau^{(b)}_1), \, 10^{-12}\big)} .
```

This root satisfies both desired asymptotes: as ``\rho \to 0`` (``\varepsilon \to 0``),
``\kappa_b = 1 - \tfrac{1}{2}\rho + O(\rho^2) \to 1``, recovering the unattenuated sharp quantile
map; as ``\rho \to \infty``, ``\kappa_b = 2 / (\sqrt{4 + \rho^2} + \rho) \sim 1 / \rho = R_b / \varepsilon``,
cancelling the ``O(1/\varepsilon)`` decay of ``\Delta u / \sqrt{\Delta u^2 + \varepsilon^2}`` so
that the quantile force remains ``O(1)``. Because ``\kappa_b > 0`` depends only on the frozen
targets and ``\varepsilon`` (never on ``u``), any positive choice preserves convexity and
symplecticity in the proposition below.

!!! info "Proposition (the sliced lift is a global symplectic diffeomorphism)"
    For a fixed partition, order, targets, ``\beta_{\mathrm{mean}}, \beta_{\mathrm{intra}} \in [0, 1)``,
    ``\varepsilon > 0``, and ``\kappa_b > 0``:
    1. ``\nabla^2 S \succeq (1 - \max(\beta_{\mathrm{mean}}, \beta_{\mathrm{intra}})) \, I`` and
       ``\nabla^2 S \, \mathbf{1} = \mathbf{1}``; every slice-constant vector orthogonal to
       ``\mathbf{1}`` (i.e. in ``E_1``) is an eigenvector with eigenvalue ``1 - \beta_{\mathrm{mean}}``.
    2. ``u \mapsto \nabla S(u)`` is a global diffeomorphism of ``\mathbb{R}^N`` satisfying
       ``\sum_a \tilde{u}_a = \sum_a u_a`` and ``\nabla S(u + c \mathbf{1}) = \nabla S(u) + c \mathbf{1}``
       for all ``c \in \mathbb{R}``.
    3. For any constant anchors ``v^{\mathrm{anc}} \in \mathbb{R}^N``, the anchored cotangent lift
       ```math
       \tilde{u} = \nabla S(u) , \qquad
       \tilde{v} = v^{\mathrm{anc}} + \big( \nabla^2 S(u) \big)^{-1} (v - v^{\mathrm{anc}})
       ```
       is a global symplectic diffeomorphism of ``(u, v) \in \mathbb{R}^{2N}`` satisfying
       ``\sum_a \tilde{v}_a = \sum_a v_a``, and ``\tilde{v}`` is invariant under
       ``u \mapsto u + c \mathbf{1}``.
    4. The same holds for the dual lift ``\hat{p} = \nabla S(p)``,
       ``\hat{x} = x^{\mathrm{anc}} + (\nabla^2 S(p))^{-1} (x - x^{\mathrm{anc}})``.

    With ``(u, v) = (x, p)``, the position lift ``\Psi_q`` conserves ``\sum_a x_a`` and total
    momentum ``\sum_a p_a``; with ``(u, v) = (p, x)``, the momentum lift ``\Psi_p`` likewise
    conserves both sums.

!!! details "Proof"
    *1.* By construction, the ANOVA subspaces ``E_0``, ``E_1``, and ``E_2`` are mutually orthogonal
    and span ``\mathbb{R}^N``. Each graph Laplacian ``\Lambda_b`` is symmetric with
    ``\Lambda_b \mathbf{1}_b = 0``, so it vanishes on ``E_0 \oplus E_1`` and maps ``E_2`` into
    itself; ``\mathbf{1}\mathbf{1}^\top / N = P_0`` vanishes on ``E_1 \oplus E_2``; and
    ``\sum_b \mathbf{1}_b \mathbf{1}_b^\top / n_b = P_0 + P_1`` acts as the identity on
    ``E_0 \oplus E_1`` and zero on ``E_2``. Therefore ``\nabla^2 S`` is block diagonal on
    ``E_0 \oplus E_1 \oplus E_2`` with blocks

    ```math
    \begin{aligned}
    \nabla^2 S|_{E_0} &= \bigl(\beta_{\mathrm{mean}} + (\beta_{\mathrm{intra}} - \beta_{\mathrm{mean}})
      + (1 - \beta_{\mathrm{intra}})\bigr) I_{E_0} = I_{E_0} , \\
    \nabla^2 S|_{E_1} &= \bigl((\beta_{\mathrm{intra}} - \beta_{\mathrm{mean}})
      + (1 - \beta_{\mathrm{intra}})\bigr) I_{E_1} = (1 - \beta_{\mathrm{mean}}) I_{E_1} , \\
    \nabla^2 S|_{E_2} &= (1 - \beta_{\mathrm{intra}}) I_{E_2} + \sum_{b=1}^{B} \Lambda_b|_{E_2}
      \succeq (1 - \beta_{\mathrm{intra}}) I_{E_2} ,
    \end{aligned}
    ```

    where ``\Lambda_b \succeq 0`` because every edge weight ``w_{rs}^{(b)} \ge 0``. All three lower
    bounds are at least ``1 - \max(\beta_{\mathrm{mean}}, \beta_{\mathrm{intra}}) > 0``.

    *2.* Set ``c_0 = 1 - \max(\beta_{\mathrm{mean}}, \beta_{\mathrm{intra}}) > 0``. By 1, ``S`` is
    ``c_0``-strongly convex:
    ``(\nabla S(u) - \nabla S(u'))^\top (u - u') \ge c_0 \lVert u - u' \rVert_2^2``, so ``\nabla S``
    is injective. For every ``y \in \mathbb{R}^N``, ``u \mapsto S(u) - y^\top u`` is continuous and
    coercive (growing at least like ``\tfrac{c_0}{2}\lVert u \rVert_2^2 - \lVert y \rVert_2 \lVert u \rVert_2``),
    hence attains a global minimum where ``\nabla S(u) = y``, proving surjectivity. Because
    ``\nabla^2 S(u)`` is invertible everywhere, the inverse function theorem ensures ``(\nabla S)^{-1}``
    is smooth. For translation equivariance,
    ``S(u + t \mathbf{1}) = S(u) + t \sum_c u_c + \tfrac{N}{2} t^2`` because every pairwise
    difference and mean-contrast term is shift-invariant; differentiating at ``t = 0`` gives
    ``\mathbf{1}^\top \nabla S(u) = \sum_c u_c``, and shifting ``u`` by ``c\mathbf{1}`` shifts
    ``\nabla S`` by ``c\mathbf{1}`` while leaving ``\nabla^2 S`` unchanged.

    *3.* The cotangent lift ``(u, v) \mapsto (\phi(u), \mathrm{D}\phi(u)^{-\top} v)`` of any
    diffeomorphism ``\phi`` of ``\mathbb{R}^N`` is symplectic [HairerLubichWanner:2006](@cite);
    here ``\mathrm{D}\phi = \nabla^2 S`` is symmetric. Conjugating by constant translations
    ``v \mapsto v \mp v^{\mathrm{anc}}`` preserves symplecticity. By 1,
    ``(\nabla^2 S)^{-1} \mathbf{1} = \mathbf{1}`` and by symmetry
    ``\mathbf{1}^\top (\nabla^2 S)^{-1} = \mathbf{1}^\top``, so
    ``\mathbf{1}^\top \tilde{v} = \mathbf{1}^\top v^{\mathrm{anc}} + \mathbf{1}^\top(v - v^{\mathrm{anc}})
    = \mathbf{1}^\top v``. Shift invariance of ``\tilde{v}`` follows from that of ``\nabla^2 S``.

    *4.* The phase-space rotation ``J : (x, p) \mapsto (p, -x)`` is symplectic. The dual lift is
    ``J^{-1} \circ \Psi \circ J`` with ``(u, v) = (p, -x)`` and anchors ``-x^{\mathrm{anc}}``.

!!! note "Euclidean domain and state-dependent slices"
    **Euclidean ``\mathbb{R}^N`` (non-periodic) action.** The proposition holds on Euclidean
    ``\mathbb{R}^N`` without periodic wrapping: ``\Psi_q`` and ``\Psi_p`` (and the squeeze
    ``T_\mu`` below) compute ordinary differences ``u_a - u_c`` in ``\mathbb{R}^N`` and never wrap
    positions across ``\pm L_x``. Periodic wrapping into ``[-L_x, L_x)`` is external to the
    canonical stages (only the density-ratio kernel and diagnostics are periodic in ``x``).

    **State-dependent slices.** In [`remap`](@ref ParticleRemapping.remap), velocity slices are
    sorted from ``v`` and position slices from ``\tilde{x}``. These partitions and anchors are
    piecewise constant functions of the input state: on every open region where no two markers
    exchange their sort order, the lifts coincide with the smooth symplectic diffeomorphism of the
    proposition; across order-exchange hyperplanes, the map jumps. Whether the full map with
    state-dependent slices is globally injective across those hyperplanes is an open question
    ([finite marker sets](@ref finite-marker-sets)).

**Quantile limit (strict ordering required).**
Set ``\beta_{\mathrm{mean}} = \beta_{\mathrm{intra}} = 1`` and suppose that the markers in slice
``b`` are **strictly ordered** like their centred targets, with no ties:

```math
u_{a_1} < u_{a_2} < \dots < u_{a_{n_b}} .
```

Then for every ``r \ne s``, ``u_{a_r} - u_{a_s} \ne 0``, so as ``\varepsilon \to 0`` we have
``(u_{a_r} - u_{a_s}) / \sqrt{(u_{a_r} - u_{a_s})^2 + \varepsilon^2} \to \operatorname{sign}(r - s)``
and ``\kappa_b \to 1``. Substituting into ``\nabla S`` gives

```math
\tilde{u}_{a_r} \longrightarrow \bar{u} + \frac{1}{n_b} \sum_{s=1}^{n_b} (\tau^{(b)}_r - \tau^{(b)}_s)
= \bar{u} + \tau^{(b)}_r ,
```

the exact one-dimensional quantile optimal-transport map onto ``\tau^{(b)}`` shifted to the global
mean [Brenier:1991, Villani:2009](@cite). The strict-ordering hypothesis (no ties) is essential: if
two markers tie (``u_{a_r} = u_{a_s}`` for ``r \ne s``), then
``(u_{a_r} - u_{a_s}) / \sqrt{(u_{a_r} - u_{a_s})^2 + \varepsilon^2} = 0`` identically for every
``\varepsilon > 0`` rather than ``\operatorname{sign}(r - s)``, so the limit misses
``\bar{u} + \tau^{(b)}_r``. For ``\beta_{\mathrm{mean}}, \beta_{\mathrm{intra}} < 1``, the lift
relaxes slice means towards ``\bar{u}`` by ``\beta_{\mathrm{mean}}`` and intra-slice deviations
towards the mollified targets by ``\beta_{\mathrm{intra}}``. The
[verification ledger](@ref sliced-verification) records the numerical check of the sharp limit at
``\varepsilon = 10^{-9}``.

### Block-Cholesky and Sherman–Morrison Hessian inversion

The Hessian ``\nabla^2 S(u)`` decomposes into a block-diagonal matrix over the ``B`` slices plus a
single rank-one global mean coupling:

```math
\nabla^2 S(u) = H_{\mathrm{blk}}(u) + \frac{\beta_{\mathrm{mean}}}{N} \mathbf{1}\mathbf{1}^\top ,
\qquad
H_{\mathrm{blk}}(u) = \operatorname{diag}\bigl(H_1(u), \dots, H_B(u)\bigr) ,
```

where each ``n_b \times n_b`` slice block

```math
H_b(u) = (1 - \beta_{\mathrm{intra}}) I_{n_b}
  + \frac{\beta_{\mathrm{intra}} - \beta_{\mathrm{mean}}}{n_b} \mathbf{1}_b \mathbf{1}_b^\top
  + \Lambda_b(u)
```

is symmetric positive definite: on ``\operatorname{span}\{\mathbf{1}_b\}`` its eigenvalue is
``1 - \beta_{\mathrm{mean}} > 0``, and on ``\mathbf{1}_b^\perp`` its eigenvalues are at least
``1 - \beta_{\mathrm{intra}} > 0``. Moreover, because ``H_b \mathbf{1}_b = (1 - \beta_{\mathrm{mean}}) \mathbf{1}_b``,
the action of ``H_{\mathrm{blk}}^{-1}`` on ``\mathbf{1}`` is known in closed form:
``H_{\mathrm{blk}}^{-1} \mathbf{1} = (1 - \beta_{\mathrm{mean}})^{-1} \mathbf{1}``.
Applying the Sherman–Morrison formula to solve ``\nabla^2 S(u)\, x = r`` therefore requires only
one ``n_b \times n_b`` Cholesky factorisation per slice:

```math
y_b = H_b^{-1} r_b \quad (b = 1, \dots, B), \qquad
x = y - \frac{\beta_{\mathrm{mean}}}{N} \Big( \sum_{a=1}^{N} y_a \Big) \mathbf{1} .
```

The denominator simplifies identically because
``1 + \frac{\beta_{\mathrm{mean}}}{N} \mathbf{1}^\top H_{\mathrm{blk}}^{-1} \mathbf{1} = 1 + \frac{\beta_{\mathrm{mean}}}{1 - \beta_{\mathrm{mean}}} = (1 - \beta_{\mathrm{mean}})^{-1}``,
which cancels the factor ``(1 - \beta_{\mathrm{mean}})^{-1}`` in ``H_{\mathrm{blk}}^{-1} \mathbf{1}``.
Thus [`split_quantile_ot_lift`](@ref) and [`dual_quantile_ot_lift`](@ref) invert ``\nabla^2 S(u)``
exactly in ``O(\sum_{b=1}^B n_b^3)`` operations and ``O(\max_b n_b^2)`` workspace, without ever
assembling the dense ``N \times N`` matrix.

## [The canonical weight squeeze](@id sliced-squeeze-structure)

### First-principles derivation of ``M`` and ``M^{-\top}``

After the two lifts ``\Psi_p \circ \Psi_q``, marker ``a`` sits at ``(\hat{x}_a, \hat{p}_a)`` with
slot momentum ``\hat{p}_a \approx m w_{\mathrm{ref}} v_r``. If we immediately set non-uniform
weights ``\bar{w}_a = w_{\mathrm{ref}} \mu_a`` at fixed momenta ``\hat{p}_a``, the gauge velocity
``\bar{v}_a = \hat{p}_a / (m w_{\mathrm{ref}} \mu_a)`` would blow up wherever ``\mu_a \ll 1``
([reweighting at fixed momenta](@ref sliced-failure-reweighting)).

To prevent velocity blow-up, we want a linear canonical map ``T_\mu : (x, p) \mapsto (\bar{x}, \bar{p})``
that scales each momentum proportionally to its positive slot multiplier ``\mu_a`` (with
``\sum_{a=1}^{N} \mu_a = N``) while conserving total momentum ``\sum_{a=1}^{N} \bar{p}_a = \sum_{a=1}^{N} p_a``.
Consider the minimal momentum-scaling ansatz with a single scalar shift ``c \in \mathbb{R}``:

```math
\bar{p}_a = \mu_a (p_a + c) , \qquad a = 1, \dots, N .
```

Enforcing total-momentum conservation ``\sum_{a=1}^{N} \bar{p}_a = \sum_{a=1}^{N} p_a`` gives

```math
\sum_{a=1}^{N} \mu_a p_a + c \sum_{a=1}^{N} \mu_a = \sum_{a=1}^{N} p_a .
```

Substituting the normalisation ``\sum_{a=1}^{N} \mu_a = N`` uniquely determines the common shift:

```math
c = \frac{1}{N} \sum_{c'=1}^{N} (1 - \mu_{c'}) \, p_{c'} .
```

In matrix notation, ``\bar{p} = M p`` with

```math
M = \operatorname{diag}(\mu) \Big( I + \frac{1}{N} \mathbf{1} (\mathbf{1} - \mu)^\top \Big) .
```

Now invoke **canonical duality**: a linear map ``(x - x^{\mathrm{anc}}, p) \mapsto (A(x - x^{\mathrm{anc}}), M p)``
around constant anchors ``x^{\mathrm{anc}} \in \mathbb{R}^N`` preserves
``\sum_{a=1}^{N} \mathrm{d}x_a \wedge \mathrm{d}p_a = \mathrm{d}x^\top \wedge \mathrm{d}p`` if
and only if ``A^\top M = I``, i.e. ``A = M^{-\top}``. Writing
``M^\top = (I + \tfrac{1}{N}(\mathbf{1} - \mu)\mathbf{1}^\top)\operatorname{diag}(\mu)`` and
applying the **Sherman–Morrison formula** ``(I + u v^\top)^{-1} = I - \frac{u v^\top}{1 + v^\top u}``
with ``u = (\mathbf{1} - \mu) / N`` and ``v = \mathbf{1}`` — where
``v^\top u = \frac{1}{N}\sum_{a=1}^N (1 - \mu_a) = 0`` by normalisation — gives ``M^{-\top}`` in
closed form and reduces both forward and dual actions to ``O(N)`` operations.

!!! info "Proposition (weight squeeze)"
    Let ``\mu \in (0, \infty)^N`` and ``x^{\mathrm{anc}} \in \mathbb{R}^N`` be constants, and let
    ``M = \operatorname{diag}(\mu) \bigl( I + \tfrac{1}{N} \mathbf{1} (\mathbf{1} - \mu)^\top \bigr)``.
    1. If ``\sum_{a=1}^{N} \mu_a = N``, then ``\det M = \prod_{a=1}^{N} \mu_a > 0``.
    2. If ``\sum_{a=1}^{N} \mu_a = N``, then
       ``M^{-\top} = \operatorname{diag}(\mu)^{-1} \bigl( I - \tfrac{1}{N} (\mathbf{1} - \mu) \mathbf{1}^\top \bigr)``.
    3. The map ``T_\mu : (x, p) \mapsto (\bar{x}, \bar{p})``, defined by ``\bar{p} = M p`` and
       ``\bar{x} - x^{\mathrm{anc}} = M^{-\top} (x - x^{\mathrm{anc}})``, is a linear symplectic
       diffeomorphism on ``\mathbb{R}^{2N}`` for every invertible ``M``. When
       ``\sum_{a=1}^{N} \mu_a = N``, its components are
       ```math
       \bar{p}_a = \mu_a \Big( p_a + \frac{1}{N} \sum_{c=1}^{N} (1 - \mu_c) \, p_c \Big) , \qquad
       \bar{x}_a = x^{\mathrm{anc}}_a + \frac{1}{\mu_a} \Big( (x_a - x^{\mathrm{anc}}_a)
         - (1 - \mu_a) \frac{1}{N} \sum_{c=1}^{N} (x_c - x^{\mathrm{anc}}_c) \Big) ,
       ```
       requiring ``O(N)`` operations.
    4. ``\sum_{a=1}^{N} \bar{p}_a = \sum_{a=1}^{N} p_a`` for all ``p \in \mathbb{R}^N`` if and only
       if ``\sum_{a=1}^{N} \mu_a = N``.

!!! details "Proof"
    *1.* By the matrix determinant lemma, ``\det(I + u v^\top) = 1 + v^\top u``. With
    ``u = \mathbf{1}/N`` and ``v = \mathbf{1} - \mu``, we have
    ``v^\top u = (N - \sum_a \mu_a) / N = 0``, so ``\det M = \det(\operatorname{diag}(\mu)) = \prod_a \mu_a``.

    *2.* Since ``M^\top = (I + u v^\top)\operatorname{diag}(\mu)`` with
    ``u = (\mathbf{1} - \mu)/N``, ``v = \mathbf{1}``, and ``v^\top u = 0``, the Sherman–Morrison
    formula yields ``(I + u v^\top)^{-1} = I - u v^\top``, hence
    ``M^{-\top} = \operatorname{diag}(\mu)^{-1} (I - \tfrac{1}{N}(\mathbf{1} - \mu)\mathbf{1}^\top)``.

    *3.* The linear map ``(x, p) \mapsto (A x, B p)`` satisfies
    ``\mathrm{d}(A x)^\top \wedge \mathrm{d}(B p) = \mathrm{d}x^\top A^\top B \wedge \mathrm{d}p = \mathrm{d}x^\top \wedge \mathrm{d}p``
    if and only if ``A^\top B = I``; here ``A = M^{-\top}`` and ``B = M``. Translating by the
    constant vector ``x^{\mathrm{anc}}`` is canonical. Expanding ``M p`` and
    ``M^{-\top}(x - x^{\mathrm{anc}})`` using 2 yields the ``O(N)`` component formulas.

    *4.* Direct multiplication gives
    ``\mathbf{1}^\top M = \mu^\top + \tfrac{1}{N} \bigl(\sum_a \mu_a\bigr) (\mathbf{1} - \mu)^\top``,
    which equals ``\mathbf{1}^\top`` if and only if ``\sum_a \mu_a = N``. More generally, when
    ``\sum_a \mu_a = N(1 + \delta)``, the total momentum changes by
    ``\delta \sum_{c=1}^{N} (1 - \mu_c) p_c``.

Combining ``T_\mu`` with the gauge weights ``\bar{w}_a = w_{\mathrm{ref}} \mu_a`` gives the output
velocities

```math
\bar{v}_a = \frac{\bar{p}_a}{m \bar{w}_a} = \frac{p_a + c}{m w_{\mathrm{ref}}} ,
```

which match the slot velocities before the squeeze up to the common constant shift
``c / (m w_{\mathrm{ref}})``. The canonical price appears in the positions: ``\bar{x}_a - x^{\mathrm{anc}}_a``
is divided by ``\mu_a``, so a slot with a small multiplier ``\mu_a \ll 1`` can displace its marker
far from its anchor in Euclidean ``\mathbb{R}^N``. The [verification ledger](@ref sliced-verification)
documents the unit tests comparing the ``O(N)`` formula against dense ``M``, ``\det M``, and the
momentum defect for ``\sum_a \mu_a \ne N``.

### [Variable-weight canonical squeeze](@id sliced-weighted-squeeze-structure)

The uniform-weight squeeze above assumes that every marker carries the common reference weight
``w_{\mathrm{ref}}`` before reweighting. When incoming markers carry variable weights ``w_a > 0``
spanning several orders of magnitude — as in stratified weighted PIC initialisations — assigning
``\bar{w}_a = w_{\mathrm{ref}} \mu_a`` rescales each velocity by ``w_a / w_{\mathrm{ref}}`` even
when ``\mu = \mathbf{1}``, distorting the velocity distribution and ejecting low-weight tail
markers past the velocity box boundary.

To reweight variable-weight markers from ``w_a`` to ``\bar{w}_a = \mu_a w_a`` while conserving
total mass ``W_{\mathrm{tot}} = \sum_{a=1}^{N} w_a = \sum_{a=1}^{N} w_a \mu_a`` and total
momentum ``\sum_{a=1}^{N} \bar{p}_a = \sum_{a=1}^{N} p_a``, generalise the momentum scaling to
[`weighted_canonical_squeeze`](@ref SlicedRedistribution.weighted_canonical_squeeze):

```math
M = \operatorname{diag}(\mu) + \frac{1}{W_{\mathrm{tot}}} (\mu \odot w)(\mathbf{1} - \mu)^\top ,
\qquad
\bar{p} = M p ,
\qquad
\bar{x} = x^{\mathrm{anc}} + M^{-\top}(x - x^{\mathrm{anc}}) .
```

Because ``(\mathbf{1} - \mu)^\top w = W_{\mathrm{tot}} - \sum_a w_a \mu_a = 0``, the matrix
determinant lemma and Sherman–Morrison formula give both the determinant and the dual inverse in
closed ``O(N)`` form:

```math
\det M = \prod_{a=1}^{N} \mu_a > 0 ,
\qquad
M^{-\top} u = \operatorname{diag}(\mu)^{-1} \left( u - \frac{w^\top u}{W_{\mathrm{tot}}} (\mathbf{1} - \mu) \right) .
```

In components, letting ``c_w = \frac{1}{W_{\mathrm{tot}}} \sum_{c=1}^{N} (1 - \mu_c) p_c`` and
``s_w = \frac{1}{W_{\mathrm{tot}}} \sum_{c=1}^{N} w_c (x_c - x^{\mathrm{anc}}_c)``:

```math
\bar{p}_a = \mu_a \bigl( p_a + w_a c_w \bigr) ,
\qquad
\bar{x}_a = x^{\mathrm{anc}}_a + \frac{1}{\mu_a} \Bigl( (x_a - x^{\mathrm{anc}}_a) - s_w (1 - \mu_a) \Bigr) .
```

For frozen ``(w, \mu, x^{\mathrm{anc}})`` with ``\sum_a w_a \mu_a = W_{\mathrm{tot}}``, this map has
four exact properties:

1. **Exact open-loop symplecticity:** ``M^\top M^{-\top} = I`` holds identically, so
   ``(x, p) \mapsto (\bar{x}, \bar{p})`` preserves ``\sum_a \mathrm{d}x_a \wedge \mathrm{d}p_a``.
2. **Exact open-loop momentum conservation:** ``\mathbf{1}^\top M = \mu^\top + \frac{\sum_a w_a \mu_a}{W_{\mathrm{tot}}}(\mathbf{1} - \mu)^\top = \mathbf{1}^\top``, so ``\sum_a \bar{p}_a = \sum_a p_a`` for every ``p \in \mathbb{R}^N``.
3. **Uniform-weight limit:** when ``w_a \equiv w_{\mathrm{ref}}``, ``W_{\mathrm{tot}} = N w_{\mathrm{ref}}``
   and ``M`` reduces identically to [`canonical_weight_squeeze`](@ref).
4. **Exact velocity and position preservation at state anchors:** setting ``x^{\mathrm{anc}} = x``
   gives ``\bar{x} = x`` regardless of ``\mu``. Furthermore, whenever the new weights
   ``\bar{w}_a = \mu_a w_a`` satisfy the global current balance ``\sum_a \mu_a p_a = \sum_a p_a``
   (as guaranteed when local grid current ``k = 1`` is constrained in
   [variable-weight cubic B-spline moment squeeze](@ref remap-weighted-moment-squeeze)), the shift
   ``c_w`` vanishes identically at the state, so ``\bar{p}_a = \mu_a p_a`` and every velocity stays
   unchanged: ``\bar{v}_a = \bar{p}_a / (m \bar{w}_a) = p_a / (m w_a) = v_a``.

## [The composed map](@id sliced-composed-map)

!!! info "Theorem (sliced redistribution)"
    Freeze the slices, orders, targets, and anchors of both lifts and the positive multipliers
    ``\mu \in (0, \infty)^N`` with ``\sum_{a=1}^{N} \mu_a = N``. Let ``\bar{W}(x, v, w) > 0`` be
    any smooth weight rule. Then ``\mathcal{R} = \mathcal{F} \circ T_\mu \circ \Psi_p \circ \Psi_q``,
    with ``\mathcal{F} : \bar{w} = \bar{W}, \ \bar{v} = \bar{p} / (m \bar{w})``, satisfies
    ``\mathcal{R}^* \omega_N = \omega_N`` on ``(x, v, w)`` and conserves total momentum
    ``\sum_{a=1}^{N} m \bar{w}_a \bar{v}_a = \sum_{a=1}^{N} m w_a v_a``. With
    ``\bar{W} = w_{\mathrm{ref}} \mu`` and ``w_{\mathrm{ref}} = \frac{1}{N} \sum_{a=1}^{N} w_a``,
    it also conserves total weight ``\sum_{a=1}^{N} \bar{w}_a = \sum_{a=1}^{N} w_a``. In ``d``
    dimensions, the same holds for the per-axis lifts and squeezes using one common multiplier
    vector ``\mu``.

!!! details "Proof"
    By the two propositions above, ``\Psi_q``, ``\Psi_p``, and ``T_\mu`` are global symplectic
    diffeomorphisms of ``\mathbb{R}^{2N}`` that conserve ``\sum_a p_a``, so their composition
    ``\psi = T_\mu \circ \Psi_p \circ \Psi_q`` is a symplectic diffeomorphism conserving
    ``\sum_a p_a``. Because ``(\bar{x}, \bar{p}) = \psi(x, p)`` depends on ``(x, v, w)`` solely
    through ``(x, p)``, and ``\mathcal{F}`` preserves ``(\bar{x}, \bar{p})`` while setting
    ``\bar{w} = \bar{W}`` and ``\bar{v} = \bar{p} / (m \bar{w})``, the full-space
    [symplecticity condition](@ref symplecticity-conditions) gives
    ``\mathcal{R}^* \omega_N = \omega_N``. Total momentum satisfies
    ``\sum_a m \bar{w}_a \bar{v}_a = \sum_a \bar{p}_a = \sum_a p_a``, and total weight satisfies
    ``\sum_a w_{\mathrm{ref}} \mu_a = w_{\mathrm{ref}} N = \sum_a w_a``. In ``d`` dimensions,
    canonical pairs ``(x_{a\ell}, p_{a\ell})`` of distinct axes ``\ell = 1, \dots, d`` are
    canonically independent, each per-axis lift and squeeze acts on its own canonical pair, and the
    single weight rule ``\bar{w}_a = w_{\mathrm{ref}}\mu_a`` is shared across axes.

In [`SlicedQuantileRemap`](@ref), the multipliers ``\mu`` are computed from the state itself via
[`squeeze_multipliers`](@ref). That remap is the map of the theorem evaluated at the input's own
multipliers: it is canonical for the frozen ``\mu``, not as a closed-loop map of the state
([parameters that depend on the state](@ref state-dependent-parameters)). Suite 3 of the
[structural suites](@ref sliced-suites) demonstrates this directly: letting ``\mu`` depend smoothly
on ``(\hat{x}, \hat{p})`` produces a symplecticity defect of ``10.8``.

## [Composition with a later flow step](@id sliced-composition-defect)

After a redistribution, the PIC simulation advances markers under a Hamiltonian that depends on the
remapped weights — for example
``H(x, p; \bar{w}) = \sum_a \lvert p_a \rvert^2 / (2 m \bar{w}_a) + \sum_a \bar{w}_a q \phi(x_a)`` —
holding ``\bar{w}`` constant during the time step (the second of the
[two readings](@ref two-readings)). Symplectic integrators preserve ``\omega`` at fixed parameters
[MarsdenWest:2001, HairerLubichWanner:2006](@cite); when the parameters ``\bar{w} = \bar{W}(z)``
depend on the pre-remap canonical state ``z = (x, p)``, composing the remap with the flow creates a
non-zero symplecticity defect of the exact form of the
[closed-loop identity](@ref closed-loop-identity).

!!! info "Proposition (composition defect)"
    Let ``H : \mathbb{R}^{2N} \times (0, \infty)^N \to \mathbb{R}`` be a smooth parameterised
    Hamiltonian with flow ``\Phi^{\lambda}_s`` on ``\mathbb{R}^{2N}`` at fixed parameters
    ``\lambda \in (0, \infty)^N``, let ``\psi : \mathbb{R}^{2N} \to \mathbb{R}^{2N}`` be a smooth
    canonical map (``\psi^* \omega = \omega``), and let
    ``\bar{W} : \mathbb{R}^{2N} \to (0, \infty)^N`` be a smooth weight rule. On any open domain of
    ``z \in \mathbb{R}^{2N}`` where the orbit ``s \mapsto \Phi^{\bar{W}(z)}_s(\psi(z))`` exists on
    ``[0, t]``, define the composed map ``C(z) = \Phi^{\bar{W}(z)}_t(\psi(z))``. Then

    ```math
    C^* \omega - \omega = -\sum_{a=1}^{N} \mathrm{d}A_a \wedge \mathrm{d}\bar{W}_a , \qquad
    A_a(z) = \int_0^t \frac{\partial H}{\partial \lambda_a}\big(\Phi^{\bar{W}(z)}_s(\psi(z)); \, \bar{W}(z)\big) \, \mathrm{d}s .
    ```

    The defect vanishes whenever the weights do not depend on the state (``\mathrm{d}\bar{W} = 0``).
    Moreover, on the extended phase space ``(x, p, \bar{w}, \theta) \in \mathbb{R}^{2N} \times (0, \infty)^N \times \mathbb{R}^N``
    equipped with ``\tilde{\omega} = \sum_a (\mathrm{d}x_a \wedge \mathrm{d}p_a + \mathrm{d}\bar{w}_a \wedge \mathrm{d}\theta_a)``,
    the extended flow with ``\dot{\bar{w}}_a = 0`` and
    ``\dot{\theta}_a = -\partial H / \partial \bar{w}_a`` is symplectic.

!!! details "Proof"
    On ``(x, p, \lambda, \theta)`` with canonical 2-form
    ``\tilde{\omega} = \sum_a (\mathrm{d}x_a \wedge \mathrm{d}p_a + \mathrm{d}\lambda_a \wedge \mathrm{d}\theta_a)``,
    consider the extended Hamiltonian ``\tilde{H}(x, p, \lambda, \theta) = H(x, p; \lambda)``. Its
    Hamilton equations give the equations of ``H(\cdot\,; \lambda)`` for ``(x, p)``, together with
    ``\dot{\lambda}_a = \partial \tilde{H} / \partial \theta_a = 0`` and
    ``\dot{\theta}_a = -\partial \tilde{H} / \partial \lambda_a = -\partial H / \partial \lambda_a``.
    Where the orbit exists on ``[0, t]``, its smooth flow is
    ``\tilde{\Phi}_t(x, p, \lambda, \theta) = \bigl(G(x, p, \lambda), \, \lambda, \, \theta - \mathcal{A}(x, p, \lambda)\bigr)``,
    with ``G(x, p, \lambda) = \Phi^\lambda_t(x, p)`` and
    ``\mathcal{A}_a(x, p, \lambda) = \int_0^t \frac{\partial H}{\partial \lambda_a}(\Phi^\lambda_s(x, p); \lambda) \, \mathrm{d}s``.
    Because ``\tilde{\Phi}_t`` is a smooth Hamiltonian flow, it preserves ``\tilde{\omega}``:

    ```math
    G^* \omega + \sum_{a=1}^{N} \mathrm{d}\lambda_a \wedge \mathrm{d}(\theta_a - \mathcal{A}_a)
    = \omega + \sum_{a=1}^{N} \mathrm{d}\lambda_a \wedge \mathrm{d}\theta_a ,
    ```

    which cancels ``\sum_a \mathrm{d}\lambda_a \wedge \mathrm{d}\theta_a`` and leaves
    ``G^* \omega - \omega = \sum_a \mathrm{d}\lambda_a \wedge \mathrm{d}\mathcal{A}_a = -\sum_a \mathrm{d}\mathcal{A}_a \wedge \mathrm{d}\lambda_a``
    as 2-forms on ``(x, p, \lambda)``. Writing ``C = G \circ (\psi, \bar{W})``, pulling back along
    ``z \mapsto (\psi(z), \bar{W}(z))``, setting ``A_a(z) = \mathcal{A}_a(\psi(z), \bar{W}(z))``,
    and using ``\psi^* \omega = \omega`` yields ``C^* \omega - \omega = -\sum_a \mathrm{d}A_a \wedge \mathrm{d}\bar{W}_a``.
    The final claim is simply ``\tilde{\Phi}_t^* \tilde{\omega} = \tilde{\omega}``.

For the free-streaming Hamiltonian ``H(x, p; \bar{w}) = \sum_a \lvert p_a \rvert^2 / (2 m \bar{w}_a)``,
``\partial H / \partial \bar{w}_a = -\lvert p_a \rvert^2 / (2 m \bar{w}_a^2)`` is constant along
the orbit, so ``A_a = -t \lvert \bar{p}_a \rvert^2 / (2 m \bar{w}_a^2)``. Suite 4 of the
[structural suites](@ref sliced-composition-suite) checks this formula to machine precision,
verifies its vanishing for constant weights, and confirms that flipping the sign to
``\dot{\theta}_a = +\partial H / \partial \bar{w}_a`` destroys symplecticity on the extended space.

## Exercises

1. **ANOVA spectrum of a two-marker slice.** Consider ``N = 4`` markers partitioned into two slices
   ``S_1 = \{1, 2\}`` and ``S_2 = \{3, 4\}`` with targets ``\tau^{(b)} = (-R, +R)``. Write explicit
   orthonormal basis vectors for ``E_0``, ``E_1``, and ``E_2``, and verify that ``\nabla^2 S(u)``
   is diagonal in this basis with eigenvalues ``1``, ``1 - \beta_{\mathrm{mean}}``, and
   ``(1 - \beta_{\mathrm{intra}}) + 2 w_{12}^{(b)}(u)`` (``b = 1, 2``). Check your closed-form
   inverse ``(\nabla^2 S)^{-1}`` numerically against [`sliced_quantile_hessian`](@ref).
2. **Attenuation asymptotics and ties in the quantile limit.** From
   ``\kappa_b^2 + \rho\kappa_b - 1 = 0``, prove that ``\kappa_b = 1 - \tfrac{1}{2}\rho + O(\rho^2)``
   as ``\rho \to 0`` and ``\kappa_b = \rho^{-1} - \rho^{-3} + O(\rho^{-5})`` as ``\rho \to \infty``.
   Then construct a 3-marker slice with a tie ``u_{a_1} = u_{a_2} < u_{a_3}`` and compute
   ``\lim_{\varepsilon \to 0} \nabla S(u)`` explicitly at ``\beta_{\mathrm{mean}} = \beta_{\mathrm{intra}} = 1``,
   showing that the tied markers fail to reach ``\bar{u} + \tau^{(b)}_1`` and ``\bar{u} + \tau^{(b)}_2``.
3. **Momentum defect and Sherman–Morrison inverse of the squeeze.** For any
   ``\mu \in (0, \infty)^N`` with ``\sum_a \mu_a = N(1 + \delta)``, compute ``\mathbf{1}^\top M p - \mathbf{1}^\top p``
   and confirm it equals ``\delta \sum_c (1 - \mu_c) p_c``. When ``\delta = 0``, verify by direct
   matrix multiplication that ``M^\top M^{-\top} = I`` using the closed-form formula in the
   weight-squeeze proposition.
4. **Canonical trade-off in tail slots.** Starting from the component formula of ``T_\mu`` for
   ``N \ge 2`` markers, suppose a single tail marker has ``\mu_1 \ll 1`` while all other markers
   have ``\mu_a \approx 1`` and
   ``x_1 - x^{\mathrm{anc}}_1 \ne \frac{1}{N} \sum_{c=1}^{N} (x_c - x^{\mathrm{anc}}_c)``. Show
   that ``\lvert \bar{x}_1 - x^{\mathrm{anc}}_1 \rvert`` scales as ``\Theta(1 / \mu_1)`` while
   ``\bar{v}_1`` stays ``O(1)``, and verify how this behaves under
   [`canonical_weight_squeeze`](@ref) as ``\mu_1 \to 0^+``.
5. **Composition defect for a one-marker free flow.** Take ``N = 1``, ``\psi(x, p) = (x, p)``,
   ``H(x, p; \bar{w}) = p^2 / (2 m \bar{w})``, and a smooth weight rule ``\bar{W}(x, p) > 0``.
   Compute ``\det(\mathrm{D}C(x, p)) - 1`` directly by differentiating
   ``C(x, p) = (x + t p / (m \bar{W}(x, p)), \, p)`` and verify that it matches the coefficient of
   ``\mathrm{d}x \wedge \mathrm{d}p`` in ``-\mathrm{d}A \wedge \mathrm{d}\bar{W}``.
