# [Target weights from a dynamical low-rank density](@id projection-lowrank)

```@meta
CurrentModule = ParticleRemapping.Projection
```

The [reweighting](@ref projection-final-reweighting) step transfers any relative error in the
target weights directly into the post-remap velocities via ``v'_a = p'_a / (m w^*_a)``. In a
kinetic simulation, the true phase-space density ``f(t, x, v)`` is generally unknown in closed
form, and a lumped hat projection of the markers suffers large relative errors in the Maxwellian
tails. A natural alternative is to evolve a lightweight low-rank approximation ``f_r(t, x, v)`` of
the Vlasov equation alongside the markers [KochLubich:2007, EinkemmerLubich:2018](@cite) and sample
target weights ``w^*_a = c \, f_r(y^*_a)`` (or ``c \, f_r(y^*_a) / g^*_h(y^*_a)`` for
`target_exponent > 0`).

## Tangent-space projection and the BUG ODEs

Consider the ``1\text{D}1\text{V}`` Vlasov equation in a prescribed electric field ``E(x)``,

```math
\partial_t f + v \, \partial_x f + E(x) \, \partial_v f = 0 ,
```

and approximate ``f`` on the manifold ``\mathcal{M}_r`` of rank-``r`` separable functions

```math
f(t, x, v) \approx f_r(t, x, v) = \sum_{i, j = 1}^{r} X_i(t, x) \, S_{ij}(t) \, V_j(t, v) ,
```

where ``\{X_i\}_{i=1}^r`` are orthonormal in ``L^2(\mathbb{T}^d)`` and ``\{V_j\}_{j=1}^r`` are
orthonormal in ``L^2([-V_d, V_d]^d)``. Let ``P_X`` and ``P_V`` denote the orthogonal ``L^2``
projectors onto ``\operatorname{span}\{X_i\}`` and ``\operatorname{span}\{V_j\}``. By
[KochLubich:2007](@citet), the orthogonal projector onto the tangent space ``T_{f_r}\mathcal{M}_r``
is

```math
P(f_r) \, \dot{f} = P_X \dot{f} + P_V \dot{f} - P_X P_V \dot{f} ,
```

where ``P_X`` acts in ``x`` and ``P_V`` acts in ``v``. Enforcing the Dirac–Frenkel variational
principle ``\partial_t f_r = P(f_r)(-v \partial_x f_r - E \partial_v f_r)`` defines the dynamical
low-rank evolution. Defining the ``r \times r`` Galerkin matrices

```math
C^1_{jl} = \langle V_j, v V_l \rangle , \qquad
C^2_{jl} = \langle V_j, \partial_v V_l \rangle , \qquad
D^1_{ik} = \langle X_i, \partial_x X_k \rangle , \qquad
D^2_{ik} = \langle X_i, E X_k \rangle ,
```

the three split subflows of the tangent-space projection (with ``K = X S`` at frozen ``V``,
``L = V S^\top`` at frozen ``X``, and ``S`` at frozen ``X, V``) obey the linear matrix ODEs
[EinkemmerLubich:2018](@cite):

```math
\partial_t K = -\partial_x K \, C^{1\top} - E \, K \, C^{2\top} , \qquad
\partial_t L = -v \, L \, D^{1\top} - \partial_v L \, D^{2\top} , \qquad
\partial_t S = -D^1 S \, C^{1\top} - D^2 S \, C^{2\top} .
```

Unlike projector-splitting integrators (which integrate the ``S``-step backward in time), the
**rank-adaptive basis-update and Galerkin (BUG) integrator** of [CerutiKuschLubich:2022](@citet)
evolves all substeps *forward* in time and adapts the rank automatically without inverting
potentially tiny singular values of ``S``:

1. Integrate the ``K``-step from ``K(t_0) = X_0 S_0`` (frozen ``V_0``) and the ``L``-step from
   ``L(t_0) = V_0 S_0^\top`` (frozen ``X_0``) in parallel over ``\Delta t``.
2. Form augmented orthonormal bases ``\hat{X} = \operatorname{orth}([K(t_1), X_0])`` and
   ``\hat{V} = \operatorname{orth}([L(t_1), V_0])`` of dimension at most ``2r``.
3. Project ``S_0`` into the augmented bases, ``\hat{S}_0 = \langle \hat{X}, X_0 \rangle \, S_0 \,
   \langle V_0, \hat{V} \rangle``, recompute ``C^1, C^2`` in ``\hat{V}`` and ``D^1, D^2`` in
   ``\hat{X}``, and integrate the Galerkin ``S``-step forward over ``\Delta t``.
4. Compute the SVD ``\hat{S}(t_1) = P \Sigma Q^\top`` and truncate to the smallest numerical rank
   ``r_n`` whose discarded tail satisfies
   ``\big(\sum_{k > r_n} \sigma_k^2\big)^{1/2} \le \vartheta \lVert \Sigma \rVert_F``, clamped to
   ``[r_{\min}, r_{\max}]``.

### Three properties affecting target weights

1. **No sign or mass preservation.** Truncating the SVD conserves neither total mass nor
   positivity. In the far tails ``f_r`` can turn negative, where a target weight ``w^*_a \le 0``
   breaks the gauge step. [Charge-conserving reweighting](@ref projection-charge) removes the mass
   error from the grid charge whenever all target weights remain positive.
2. **Absolute ``L^2`` truncation versus relative tail accuracy.** The tolerance ``\vartheta`` bounds
   an absolute ``L^2`` error ``O(\Delta t + n_{\mathrm{steps}} \vartheta)``, whereas the velocity
   error of the gauge step depends on the *relative* weight error ``\delta f / f``. Relative errors
   therefore grow rapidly with ``\lvert v \rvert`` as ``f`` decays exponentially
   ([target weights after a push](@ref projection-push-test)).
3. **Rank-one trapping.** Starting at ``r = 1`` with a separable initial condition
   ``f_0(x, v) = a(x) b(v)`` where ``b`` is even in ``v`` makes
   ``C^1 = \langle b, v b \rangle / \lVert b \rVert^2 = 0`` and ``D^1 = 0`` for free streaming
   (``E = 0``). The projected dynamics is trapped at a fixed point of rank ``1``, even though the
   exact free-streaming solution ``(1 + \alpha \cos(x - v t)) b(v)`` has rank ``3`` for every
   ``t > 0``. Callers must therefore pad the initial factorisation with extra zero-coefficient
   orthonormal modes (e.g. `rmin = 4`).

## [The BUG integrator](@id projection-bug)

[`VlasovGrid`](@ref) discretises ``x \in [0, L)`` on ``n_x`` equispaced points with Fourier
spectral differentiation ``D_x`` and ``v \in [-V_d, V_d]`` on ``n_v`` points with fourth-order
central differences ``D_v`` (zero boundary extension outside ``[-V_d, V_d]``). Columns of ``X``
are orthonormal in ``h_x \sum`` and columns of ``V`` in ``h_v \sum``, so that
``\lVert f_r \rVert_{L^2} = \lVert S \rVert_F``. Each substep of [`bug_step`](@ref) uses one
classical fourth-order Runge–Kutta step, and [`numerical_rank`](@ref) selects ``r_n``.

### Default `rmin = 1` and convergence order

In `src/projection/lowrank.jl`, [`lowrank_factorise`](@ref), [`bug_step`](@ref), and
[`dlra_solve`](@ref) all default to **`rmin = 1`** (and `rmax = typemax(Int)`). When evolving a
rank-1 separable initial state that would otherwise remain trapped at rank 1, callers explicitly
pass `rmin = 4` (as in the example below and in [Target weights after a push](@ref projection-push-test))
so that [`lowrank_factorise`](@ref) appends three random orthonormal columns with zero singular
values.

By [CerutiKuschLubich:2022](@citet), the rank-adaptive augmented BUG integrator is **first-order
in time in general** (with robust error bound ``O(\Delta t + n_{\mathrm{steps}} \vartheta)``
independent of small singular values). On the smooth fixed-field benchmark below with negligible
truncation (`tol = 1e-13`, `rmin = 4`, ``\Delta t = 0.01`` versus ``\Delta t / 2``), the error
against the full-grid RK4 reference [`vlasov_full_solve`](@ref) is ``2.3 \cdot 10^{-8}`` at
``\Delta t = 0.01`` and ``3.8 \cdot 10^{-9}`` at ``\Delta t = 0.005`` — showing a super-linear
empirical drop in this smooth negligible-truncation regime, while general rank-adaptive BUG
remains first-order in ``\Delta t``.

[`lowrank_evaluate`](@ref) interpolates ``f_r`` at arbitrary marker targets by trigonometric
interpolation in ``x`` and cubic Lagrange interpolation in ``v``; [`vlasov_characteristics`](@ref)
supplies the characteristic reference.

```@example lowrank
using ParticleRemapping, CairoMakie, Random
Random.seed!(20261122)
f0(x, v) = (1 + 0.3 * cos(x)) * exp(-v^2 / 2) / sqrt(2π)
g = VlasovGrid(64, 256, 2π, 6.0, x -> -0.5 * sin(x))
F0 = f0.(g.x, g.v')
fr, ranks = dlra_solve(g, F0, 3.0, 0.01; tol = 1e-4, rmin = 4)
F = vlasov_full_solve(g, F0, 3.0, 0.01)
l2(G) = sqrt(g.hx * g.hv * sum(abs2, G))
(; largest_rank = maximum(ranks), error = l2(lowrank_full(fr) .- F) / l2(F0))
```

```@example lowrank
fig = Figure(; size = (900, 330))
ax = Axis(fig[1, 1]; title = "f_r at T = 3, ϑ = 1e-4", xlabel = "x", ylabel = "v",
    limits = (0, 2π, -4, 4))
heatmap!(ax, g.x, g.v, lowrank_full(fr); colormap = :Blues)
ax = Axis(fig[1, 2]; title = "numerical rank", xlabel = "t", ylabel = "r")
stairs!(ax, (1:length(ranks)) .* 0.01, ranks)
fig
```

Low-rank Vlasov solution for ``E(x) = -0.5 \sin x`` at ``\vartheta = 10^{-4}`` (`rmin = 4`) and
its adaptive numerical rank up to ``T = 3``. Quantitative checks of free streaming, fourth-order
velocity convergence against characteristics, negligible-truncation step halving (`tol = 1e-13,
rmin = 4`), truncation bounds at ``\vartheta = 10^{-4}, 10^{-6}``, and the rank-1 must-fail
controls are summarised in [Structural statements](@ref projection-checks) and
[Verification](@ref projection-verification).

## Exercises

1. **Exact rank of free streaming.** Using the addition identity
   ``\cos(x - v t) = \cos x \cos(v t) + \sin x \sin(v t)``, prove that the exact free-streaming
   solution of ``\partial_t f + v \partial_x f = 0`` from ``f_0(x, v) = (1 + \alpha \cos x) b(v)``
   has exact rank ``3`` for every ``t > 0``, and verify directly that at ``t = 0`` the rank-1
   Galerkin matrices ``C^1`` and ``D^1`` vanish whenever ``b(-v) = b(v)``.
2. **Orthonormality and ``L^2`` norm.** Show that when ``h_x X^\top X = I_r`` and
   ``h_v V^\top V = I_r``, the discrete ``L^2`` norm of ``F = X S V^\top`` satisfies
   ``h_x h_v \sum_{i,j} F_{ij}^2 = \lVert S \rVert_F^2``, so truncating singular values of ``S``
   at ``\vartheta \lVert S \rVert_F`` is exact in the discrete ``L^2`` norm.
3. **Tail relative error amplification.** Suppose ``f(x, v) = (2\pi)^{-1/2} e^{-v^2/2}`` and the
   low-rank truncation introduces an absolute pointwise error of size ``\varepsilon = 10^{-5}``.
   At what velocity ``\lvert v \rvert`` does the relative target-weight error ``\varepsilon / f``
   reach ``10 \%``? Compare with the band errors reported in
   [Target weights after a push](@ref projection-push-test).
