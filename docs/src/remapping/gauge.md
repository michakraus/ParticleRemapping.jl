# [Velocity rezoning by the gauge step](@id remap-gauge)

```@meta
CurrentModule = ParticleRemapping.Remapping
```

Gauge rezoning isolates the [gauge step](@ref gauge-step) in the
[factorisation lemma](@ref factorisation-lemma) by setting the canonical map to the identity,
``\psi = \mathrm{id}``. In the variational particle-in-cell framework
[Low:1958, Kraus:2017gempic](@cite), holding every marker's canonical coordinates ``(x_a, p_a)``
fixed guarantees exact symplecticity and exact discrete current conservation while leaving one
positive scalar stretch ``\lambda_a`` per marker free to redistribute velocities along their rays.

## The map and its exact properties

Parametrise each positive stretch as ``\lambda_a = e^{\mu_a}`` with ``\mu_a \in \mathbb{R}`` and
keep the canonical momentum ``p_a = m w_a v_a`` as the primary variable:

```math
X_a = x_a , \qquad P_a = p_a , \qquad W_a = w_a \, e^{-\mu_a} , \qquad
V_a = \frac{p_a}{m W_a} = e^{\mu_a} v_a .
```

Each marker moves along its velocity ray at fixed position ``x_a``. A marker with ``v_a = 0``
remains stationary, and no marker crosses ``v = 0``. A positive log-stretch ``\mu_a > 0`` speeds
the marker up and reduces its weight; ``\mu_a < 0`` slows it down and increases its weight.

!!! info "Proposition (exact properties of gauge rezoning)"
    For every choice of ``\mu \in \mathbb{R}^N``, including stretches that depend on the entire
    ensemble, the rezoning map has the following properties.

    1. It preserves the presymplectic form ``\omega_N`` and leaves every ``x_a`` and ``p_a``
       unchanged.
    2. It leaves the grid current ``j_i = (q/m) \sum_a p_a S_i(x_a)`` and the total momentum
       ``\sum_a p_a`` unchanged.
    3. For every test function ``\varphi(x, v)``,
       ```math
       \sum_a W_a \, \varphi(X_a, V_a) - \sum_a w_a \, \varphi(x_a, v_a)
       = \sum_a w_a \Big( e^{-\mu_a} \varphi(x_a, e^{\mu_a} v_a) - \varphi(x_a, v_a) \Big) .
       ```
    4. In particular, the grid moments change by
       ```math
       \mathcal{M}_i^{(k)}[W, V] - \mathcal{M}_i^{(k)}[w, v]
       = \sum_a w_a \, S_i(x_a) \, v_a^k \big( e^{(k-1) \mu_a} - 1 \big) =: c_i^{(k)}(\mu) ,
       ```
       so the first moment ``k = 1`` is invariant for every ``\mu``.

!!! details "Proof"
    (1) is the [factorisation lemma](@ref factorisation-lemma) with ``\psi = \mathrm{id}``.
    (2) follows from (1) because ``\mathcal{M}_i^{(1)} = \frac{1}{m} \sum_a p_a S_i(x_a)`` depends
    only on ``x`` and ``p``. (3) substitutes ``X_a = x_a``, ``V_a = e^{\mu_a} v_a``, and
    ``W_a = w_a e^{-\mu_a}`` into the first sum. (4) sets ``\varphi(x, v) = S_i(x) \, v^k`` in (3),
    giving ``e^{-\mu_a} S_i(x_a) (e^{\mu_a} v_a)^k - S_i(x_a) v_a^k
    = S_i(x_a) v_a^k (e^{(k-1)\mu_a} - 1)``. When ``k = 1`` the exponential factor is ``e^0 - 1 = 0``.

The moment-change map is [`gauge_constraints`](@ref). For arbitrary stretches, the grid current is
preserved to round-off while all other moments change by ``c^{(k)}(\mu)``:

```@example gauge
using ParticleRemapping, LinearAlgebra, Random
Random.seed!(1)
grid = PeriodicGrid(3.0, 4)
mk = Markers(3 .* rand(40), randn(40), 0.2 .+ rand(40); m = 1.3)
μ = 0.4 .* randn(40)
after = from_canonical(mk.x, momentum(mk), mk.w .* exp.(-μ); m = mk.m)
prob = GaugeRezoningProblem(grid, mk; K = (0, 2))
c, G = gauge_constraints(prob, μ)
(current = norm(grid_moment(grid, after, 1) - grid_moment(grid, mk, 1)),
    charge = norm(c[1:4] - (grid_moment(grid, after, 0) - grid_moment(grid, mk, 0))),
    energy = norm(c[5:8] - (grid_moment(grid, after, 2) - grid_moment(grid, mk, 2))))
```

## Constraints

While the grid current (``k = 1``) is conserved automatically, the zeroth and second moments are not.
Imposing the nonlinear equality constraints

```math
\begin{aligned}
c_i^{(0)}(\mu) &= \sum_a w_a S_i(x_a) \big( e^{-\mu_a} - 1 \big) = 0 , \\
c_i^{(2)}(\mu) &= \sum_a w_a S_i(x_a) \, v_a^2 \big( e^{\mu_a} - 1 \big) = 0 ,
\end{aligned}
\qquad i = 1, \dots, N_g ,
```

has three immediate physical consequences:

1. ``c_i^{(0)} = 0`` for all ``i`` keeps the nodal charge density ``\rho_i`` exact. Because the
   electrostatic potential ``\phi_h`` solves the discrete Poisson equation with right-hand side
   ``\rho``, the potential ``\phi_h``, the electric field ``E_h``, and the field energy
   ``U(\rho)`` remain unchanged.
2. ``c_i^{(2)} = 0`` for all ``i`` preserves every nodal kinetic energy
   ``\frac{m}{2} \mathcal{M}_i^{(2)}``. Summing over ``i`` via the partition of unity
   ``\sum_i S_i(x) = 1`` preserves the total kinetic energy
   ``\frac{m}{2} \sum_a w_a v_a^2 = \frac{m}{2} \sum_i \mathcal{M}_i^{(2)}``.
3. Consequently, the total Hamiltonian ``H = \frac{m}{2} \sum_a w_a v_a^2 + U(\rho)`` has the exact
   same value before and after rezoning. Individual marker energies change by
   ``P_a^2 / (2 m W_a) = e^{\mu_a} p_a^2 / (2 m w_a)``; only the sums weighted by each nodal shape
   function remain invariant.

Higher moments—for instance heat flux ``k = 3``—enter identically via an index set
``\mathcal{K} \subset \{0, 2, 3, \dots\}``; ``k = 1`` is never included because it is already
satisfied. Moments outside ``\mathcal{K}`` are unconstrained and change according to identity (3).

### Basis alignment (`shape_order = 3`)

When a Vlasov–Poisson field solver deposits charge with periodic cubic B-splines (as in
`VlasovMethods.PoissonField`), constraining only linear hat moments (`shape_order = 1`) leaves a
non-zero cubic B-spline charge perturbation ``\delta\rho_{\mathrm{cub}}`` at every remap. Even
when total energy is conserved, this basis mismatch injects spurious electrostatic field energy
into the plasma. Setting `shape_order = 3` on [`GaugeRezoning`](@ref) and
[`GaugeRezoningProblem`](@ref) evaluates the moment constraints ``c_i^{(k)}(\mu)`` on the periodic
cubic B-spline basis (``4`` active nodes per marker instead of ``2``), matching the field solver's
deposition basis and keeping the electrostatic field energy unchanged across every remap. The
explicit optimality and sparsity expressions below are written for `shape_order = 1` (``2`` active
nodes) and extend identically to ``4`` active nodes per marker for `shape_order = 3`.

## Targets

To relieve velocity clustering, group markers by spatial cell ``C_c = [x_c, x_{c+1})`` and by the
sign ``s = \operatorname{sgn}(v)`` ([`velocity_groups`](@ref)). In any group with ``n \ge 3``
markers, sort the speeds ``|v_{(1)}| \le \dots \le |v_{(n)}|`` and set equispaced target speeds

```math
|V^*_{(r)}| = |v_{(1)}| + \frac{r - 1}{n - 1} \big( |v_{(n)}| - |v_{(1)}| \big) ,
\qquad
\mu^*_{(r)} = \ln \frac{|V^*_{(r)}|}{|v_{(r)}|} , \qquad r = 1, \dots, n .
```

These default targets ([`gauge_targets`](@ref)) preserve the speed ordering and range of each group:
the slowest and fastest markers carry ``\mu^*_{(1)} = \mu^*_{(n)} = 0``. Groups with fewer than
three markers receive ``\mu^* = 0``. Scaling the targets by a damping factor
``\alpha_{\mathrm{relax}} \in (0, 1]`` (`target_relax`, default `1`) limits how far resonant-band
markers move in a single remap; undamped equispacing (`target_relax = 1`) with loose stretch caps
can shift resonant particles strongly enough to damp nonlinear trapping oscillations and increase
phase-space distortion. Alternative targets—such as matched velocities from
[current-quantile matching](@ref remap-matching)—enter the exact same optimisation problem.

Because unconstrained targets generally violate the moment constraints, gauge rezoning solves the
equality-constrained nonlinear programme [NocedalWright:2006](@cite)

```math
\min_{\mu \in \mathbb{R}^N} \;
J(\mu) = \sum_{a=1}^{N} \frac{\tilde{w}_a}{2 s^2} \big( \mu_a - \mu_a^* \big)^2 ,
\qquad
\tilde{w}_a = w_a \big(1 + \gamma_v \, v_a^2\big) ,
\qquad \text{subject to} \qquad
c_i^{(k)}(\mu) = 0 , \quad i = 1, \dots, N_g , \; k \in \mathcal{K} .
```

The logarithmic variable ``\mu_a`` enforces ``\lambda_a > 0`` automatically. Weighting the
quadratic penalty by ``w_a`` penalises deviations of heavy markers more strongly and makes the
stationarity equation below invariant under a uniform rescaling of all weights. Adding the
velocity-weight factor ``\gamma_v = \texttt{vel\_weight} \ge 0`` (default ``0``) is important
whenever the kinetic-energy constraint ``c^{(2)}`` acts on variable-weight ensembles with light
Maxwellian tails: because ``c^{(2)}`` carries ``v_a^2`` leverage, weighting ``J`` by ``w_a`` alone
lets the optimiser satisfy local kinetic energy by dumping disproportionate stretches onto
low-weight, high-``|v_a|`` tail markers. Setting ``\gamma_v > 0`` (such as `vel_weight = 1.0`)
balances that leverage across core and tail while keeping the Lagrangian Hessian strictly diagonal.
The scalar ``s > 0`` only rescales the Lagrange multipliers. `vel_weight` is a parameter on
[`GaugeRezoning`](@ref) applied by `remap` to both the quadratic and barrier terms;
[`GaugeRezoningProblem`](@ref), [`gauge_objective`](@ref), and the explicit optimality equations
below correspond to the default ``\gamma_v = 0`` (``\tilde{w}_a = w_a``) case.

## Optimality conditions

Because each constraint sums single-marker contributions, the constraint Jacobian ``\mathsf{G}`` has
entries

```math
\mathsf{G}_{(k,i), a} := \frac{\partial c_i^{(k)}}{\partial \mu_a}
= (k - 1) \, w_a \, S_i(x_a) \, v_a^k \, e^{(k-1)\mu_a} .
```

Each column of ``\mathsf{G}`` contains at most ``2 |\mathcal{K}|`` non-zeros, corresponding to the
two grid nodes of the cell holding ``x_a``. Introducing Lagrange multipliers ``\alpha_i^{(k)}``,
the Lagrangian is
``\mathcal{L}(\mu, \alpha) = J(\mu) + \sum_{i, k} \alpha_i^{(k)} c_i^{(k)}(\mu)``. Define the
multipliers interpolated to marker ``a``,

```math
A_a^{(k)} = \sum_i \alpha_i^{(k)} S_i(x_a) ,
```

which sums over the two nodes of marker ``a``'s cell. Then
``\sum_i \alpha_i^{(k)} \mathsf{G}_{(k,i), a} = (k - 1) w_a A_a^{(k)} v_a^k e^{(k-1)\mu_a}``, so
first-order stationarity decouples marker by marker:

```math
\frac{\partial \mathcal{L}}{\partial \mu_a}
= w_a \Big[ \frac{\mu_a - \mu_a^*}{s^2}
+ \sum_{k \in \mathcal{K}} (k - 1) \, A_a^{(k)} \, v_a^k \, e^{(k-1) \mu_a} \Big] = 0 .
```

Differentiating once more reveals that the Hessian of the Lagrangian with respect to ``\mu`` is
strictly diagonal:

```math
H_a = \frac{\partial^2 \mathcal{L}}{\partial \mu_a^2}
= w_a \Big[ \frac{1}{s^2} + \sum_{k \in \mathcal{K}} (k - 1)^2 \, A_a^{(k)} \, v_a^k \,
e^{(k-1) \mu_a} \Big] ,
\qquad \frac{\partial^2 \mathcal{L}}{\partial \mu_a \partial \mu_b} = 0 \quad (a \neq b) .
```

For the standard pair ``\mathcal{K} = \{0, 2\}``, these simplify to

```math
\frac{\mu_a - \mu_a^*}{s^2} = A_a^{(0)} e^{-\mu_a} - A_a^{(2)} v_a^2 e^{\mu_a} , \qquad
\frac{H_a}{w_a} = \frac{1}{s^2} + A_a^{(0)} e^{-\mu_a} + A_a^{(2)} v_a^2 e^{\mu_a} .
```

The interpolated multipliers act as local restoring forces: a negative ``A^{(0)}`` drives ``\mu_a``
downward, increasing marker weights to raise nodal charge; a negative ``A^{(2)}`` drives ``\mu_a``
upward, speeding markers up to raise nodal kinetic energy. Stationarity and the diagonal Hessian
are computed by [`gauge_stationarity`](@ref) and [`gauge_hessian`](@ref) and verified against
automatic differentiation ([verification](@ref remap-verification)).

!!! info "Proposition (second-order sufficient condition)"
    Let ``(\mu, \alpha)`` satisfy first-order stationarity ``\nabla_\mu \mathcal{L}(\mu, \alpha) = 0``
    and feasibility ``c(\mu) = 0``, and suppose ``\mathsf{G}`` has full row rank. If ``H_a > 0``
    for every marker ``a``, then ``\mu`` is a strict local minimiser of the constrained problem.

!!! details "Proof"
    When every diagonal entry ``H_a > 0``, the diagonal Hessian ``\operatorname{diag}(H)`` is
    positive definite on ``\mathbb{R}^N`` and hence on the tangent space ``\ker \mathsf{G}``. By
    the second-order sufficient optimality theorem [NocedalWright:2006](@cite), ``\mu`` is a strict
    local minimiser.

In practice the converse also governs the solver. Suppose ``H_b < 0`` at a single marker ``b``. The
feasible tangent direction ``d = e_b + \delta``, where ``\delta`` is the minimum-norm solution of
``\mathsf{G}_{\cdot, \neq b} \, \delta = -\mathsf{G}_{\cdot, b}`` supported on the remaining
markers, satisfies ``d \in \ker \mathsf{G}`` and
``d^\top H d = H_b + \sum_{a \neq b} H_a \delta_a^2``. With ``n`` markers sharing the nodes of
marker ``b``, ``\delta_a = O(n^{-1})`` and ``\sum_{a \neq b} H_a \delta_a^2 = O(n^{-1}\max_a H_a)``.
Once ``H_b < 0`` exceeds this ``O(n^{-1})`` margin, ``d^\top H d < 0`` and the stationary point is a
saddle: one marker can trade its stretch against the many others sharing its nodes.

### Velocity-box logarithmic barrier

Unconstrained log-stretches can push sparse tail markers far beyond a target velocity domain
``[-V_{\mathrm{box}}, V_{\mathrm{box}}]`` when matching local charge and energy moments. To bound
the remapped velocities while keeping the Hessian strictly diagonal, [`GaugeRezoning`](@ref)
supports a finite velocity ceiling `V_box`, barrier weight ``\gamma > 0`` (`barrier`), and stretch
caps ``\mu_{\mathrm{up}}, \mu_{\mathrm{dn}} > 0`` (`μ_up_cap`, `μ_dn_cap`). For each marker
``a``, define the feasible open stretch interval ``(\mu_{\min, a}, \mu_{\max, a})`` by

```math
\mu_{\min, a} = -\mu_{\mathrm{dn}} , \qquad
\mu_{\max, a} = \begin{cases}
\min\!\big(\mu_{\mathrm{up}},\, \ln(V_{\mathrm{box}} / |v_a|)\big) , & |v_a| < 0.98\, V_{\mathrm{box}} , \\
\min(\mu_{\mathrm{up}},\, 0.02) , & |v_a| \ge 0.98\, V_{\mathrm{box}} ,
\end{cases}
```

clamping each target ``\mu^*_a`` strictly inside ``[0.8\,\mu_{\min, a}, 0.8\,\mu_{\max, a}]`` (and
drawing markers already near ``\pm V_{\mathrm{box}}`` inward toward ``0.95\, V_{\mathrm{box}}``).
Adjoining a weighted logarithmic barrier to ``J(\mu)`` yields the boxed objective

```math
J_{\mathrm{box}}(\mu)
= \sum_{a=1}^{N} w_a \left[
    \frac{(\mu_a - \tau \mu_a^*)^2}{2 s^2}
    - \gamma \Big( \ln(\mu_{\max, a} - \mu_a) + \ln(\mu_a - \mu_{\min, a}) \Big)
  \right] .
```

Because the barrier acts marker by marker, the Lagrangian Hessian remains strictly diagonal:

```math
\begin{aligned}
\frac{\partial J_{\mathrm{box}}}{\partial \mu_a}
&= w_a \left[ \frac{\mu_a - \tau \mu_a^*}{s^2}
   + \gamma \left( \frac{1}{\mu_{\max, a} - \mu_a} - \frac{1}{\mu_a - \mu_{\min, a}} \right) \right] , \\
H_{\mathrm{box}, a}
&= H_a + \gamma w_a \left( \frac{1}{(\mu_{\max, a} - \mu_a)^2}
   + \frac{1}{(\mu_a - \mu_{\min, a})^2} \right) .
\end{aligned}
```

The strictly positive barrier curvature pushes ``H_{\mathrm{box}, a}`` away from zero near the
stretch limits, damping fold singularities while keeping every Newton step inside
``(\mu_{\min, a}, \mu_{\max, a})`` via fraction-to-the-boundary damping (``0.99`` of the distance to
the nearest bound). Because the map still leaves every ``(x_a, p_a)`` fixed, closed-loop
symplecticity and discrete current conservation remain exact.

## The Newton step

Newton's method linearises the KKT system ``\nabla_\mu \mathcal{L}(\mu, \alpha) = 0``,
``c(\mu) = 0`` at the current iterate ``(\mu, \alpha)`` in terms of the primal step ``\Delta\mu``
and the updated multipliers ``\alpha^+ = \alpha + \Delta\alpha``:

```math
\begin{aligned}
\nabla_\mu \mathcal{L}(\mu + \Delta\mu, \alpha + \Delta\alpha)
&\approx \nabla J(\mu) + \mathsf{G}^\top \alpha + \operatorname{diag}(H) \, \Delta\mu
+ \mathsf{G}^\top \Delta\alpha \\
&= \nabla J(\mu) + \operatorname{diag}(H) \, \Delta\mu + \mathsf{G}^\top \alpha^+ , \\
c(\mu + \Delta\mu) &\approx c(\mu) + \mathsf{G} \, \Delta\mu .
\end{aligned}
```

Setting both linearisations to zero produces the sparse saddle-point KKT system of dimension
``N + |\mathcal{K}| N_g`` ([`gauge_kkt_matrix`](@ref)):

```math
\begin{pmatrix} \operatorname{diag}(H) & \mathsf{G}^\top \\ \mathsf{G} & 0 \end{pmatrix}
\begin{pmatrix} \Delta \mu \\ \alpha^+ \end{pmatrix}
= - \begin{pmatrix} \nabla J(\mu) \\ c(\mu) \end{pmatrix} ,
\qquad \nabla J(\mu)_a = \frac{w_a}{s^2} ( \mu_a - \mu^*_a ) .
```

Because ``\operatorname{diag}(H)`` is diagonal, the first block row eliminates ``\Delta\mu``
explicitly marker by marker,

```math
\Delta \mu = - \operatorname{diag}(H)^{-1} \big( \nabla J + \mathsf{G}^\top \alpha^+ \big) , \qquad
\Delta \mu_a = - \frac{w_a}{H_a} \Big[ \frac{\mu_a - \mu^*_a}{s^2}
+ \sum_{k \in \mathcal{K}} (k - 1) A_a^{(k),+} v_a^k e^{(k-1)\mu_a} \Big] ,
```

leaving the condensed Schur-complement system of size ``|\mathcal{K}| N_g`` for ``\alpha^+`` alone:

```math
S \, \alpha^+ = c(\mu) - \mathsf{G} \operatorname{diag}(H)^{-1} \nabla J(\mu) ,
\qquad S := \mathsf{G} \operatorname{diag}(H)^{-1} \mathsf{G}^\top .
```

The Schur complement ([`gauge_schur_matrix`](@ref)) has entries

```math
S_{(k,i),(l,j)}
= \sum_a \frac{(k - 1)(l - 1) \, w_a^2 \, S_i(x_a) S_j(x_a) \, v_a^{k + l} \,
e^{(k + l - 2)\mu_a}}{H_a} ,
```

which vanish unless nodes ``i`` and ``j`` share a cell (``|i - j| \le 1`` modulo ``N_g``). Thus
``S`` is symmetric and periodic block-tridiagonal with blocks of size ``|\mathcal{K}|``, and it is
positive definite whenever every ``H_a > 0`` and ``\mathsf{G}`` has full row rank. Assembling ``S``
costs ``O(|\mathcal{K}|^2 N)`` operations, and a specialised periodic block-tridiagonal solver
would cost ``O(|\mathcal{K}|^3 N_g)``.

### Jacobi-equilibrated pseudo-inverse solve and guards

When markers cluster on grid nodes or share identical speeds, the constraint Jacobian ``\mathsf{G}``
can become rank-deficient even though every node has non-zero constraint scale. Moreover, moments
of different order ``k`` carry different physical units, so unscaled singular-value truncation would
depend on units. To handle rank-deficient ``\mathsf{G}`` in a unit-invariant manner,
[`gauge_newton_step`](@ref) with the default `solver = :schur` forms the diagonal Jacobi
equilibration matrix

```math
D = \operatorname{diag}\!\big(\mathsf{G} \, |H|^{-1} \, \mathsf{G}^\top\big)^{1/2}
```

(replacing any exact zero diagonal entry of ``D`` by ``1``; when every ``H_a > 0``, ``D`` equals
``\operatorname{diag}(S)^{1/2}``, while using ``|H|^{-1}`` prevents cancellation if any ``H_a < 0``)
and computes the minimum-norm equilibrated pseudo-inverse step via a dense singular-value
decomposition (falling back to QR-iteration SVD via `LinearAlgebra.QRIteration()` if LAPACK's
divide-and-conquer SVD fails to converge on an extreme-scale matrix),

```math
\alpha^+ = D^{-1} \, \operatorname{pinv}\!\big(D^{-1} S D^{-1};\, \text{rtol} = 10^{-10}\big) \,
D^{-1} \big( c(\mu) - \mathsf{G} \operatorname{diag}(H)^{-1} \nabla J(\mu) \big) ,
```

followed by ``\Delta\mu = -\operatorname{diag}(H)^{-1}(\nabla J + \mathsf{G}^\top \alpha^+)``.
Singular values of ``D^{-1} S D^{-1}`` at or below ``10^{-10}`` of the largest are treated as zero;
rescaling any constraint row of ``\mathsf{G}`` and ``c`` by a positive constant leaves ``\Delta\mu``
unchanged up to round-off. Because the package computes `pinv` on a dense matrix, this solve costs
``O((|\mathcal{K}| N_g)^3)`` operations; solver benchmarks, precision caveats, and sparse
alternatives are recorded in [Verification](@ref remap-verification) and
[Known issues](@ref verification-known-issues). Selecting `solver = :kkt` solves the full sparse KKT
system directly.

Two `ArgumentError` guards protect the Newton iteration from silent non-finite arithmetic:

- **Non-finite Schur matrix:** [`gauge_newton_step`](@ref) (`solver = :schur`) throws an
  `ArgumentError` if ``S`` contains any `Inf` or `NaN` entry (for example from non-finite ``\mathsf{G}``,
  overflow, or zero curvature).
- **Zero-scale / empty-node constraint:** before iteration ``0``, [`gauge_newton`](@ref) checks the
  constraint scales ``\sigma_{i,k} = \mathcal{M}_i^{(k)}[w, |v|]`` and throws an `ArgumentError`
  naming the first constraint ``(k, i)`` whose scale is not positive and finite, and whether it is
  zero, negative or not finite: ``\sigma_{i,k} = 0`` at an empty grid node with no reaching
  markers, or at a node where every reaching marker has ``v_a = 0`` for ``k = 2``;
  ``\sigma_{i,k} < 0`` at a node where negative weights dominate; and a NaN or infinite
  ``\sigma_{i,k}`` from non-finite markers. The scaled residual would otherwise be ``0/0``,
  negative, NaN or zero, and the convergence test would misread it. A negative weight whose node
  moments stay positive passes the check.

The sparsity structure appears clearly on 40 position-sorted markers on 8 nodes: the KKT matrix
combines the diagonal block ``\operatorname{diag}(H)`` with the two-node-per-marker blocks
``\mathsf{G}`` and ``\mathsf{G}^\top``, while the Schur complement couples each node periodically
to its two nearest neighbours in blocks of size ``|\mathcal{K}| = 2`` (rows ordered by ``k`` first):

```@example gauge
using CairoMakie
small = gauge_rezoning_setup(; Ng = 8, markers_per_node = 5)
o = sortperm(small.markers.x)
sorted = Markers(small.markers.x[o], small.markers.v[o], small.markers.w[o])
sprob = GaugeRezoningProblem(small.method, sorted)
plot_kkt_structure(sprob, zeros(length(sorted)), zeros(16))
```

### Exact ``\ell^1`` merit function and descent proof

A full Newton step can overshoot on the nonlinear exponential constraints. Globalisation monitors
the scaled ``\ell^1`` exact penalty merit function ([`gauge_merit`](@ref);
[NocedalWright:2006](@cite), Chapter 18)

```math
\Psi_\nu(\mu) = J(\mu) + \nu \sum_{i, k} \frac{| c_i^{(k)}(\mu) |}{\sigma_{i,k}} ,
\qquad \sigma_{i,k} := \mathcal{M}_i^{(k)}[w, |v|] > 0 .
```

!!! info "Proposition (descent of the ℓ¹ merit function)"
    Let ``(\Delta\mu, \alpha^+)`` solve the KKT system at ``\mu`` with ``H_a > 0`` for all ``a``
    and ``(\Delta\mu, c(\mu)) \neq 0``. If the penalty parameter satisfies
    ```math
    \nu > \max_{i, k} \big| \alpha^+_{(k,i)} \, \sigma_{i,k} \big| ,
    ```
    then the one-sided directional derivative of ``\Psi_\nu`` along ``\Delta\mu`` is strictly
    negative:
    ```math
    D\Psi_\nu(\mu)[\Delta\mu]
    \le - \sum_{a=1}^{N} H_a (\Delta\mu_a)^2
    - \sum_{i,k} \Big( \nu - \big|\alpha^+_{(k,i)} \sigma_{i,k}\big| \Big)
      \frac{|c_i^{(k)}(\mu)|}{\sigma_{i,k}} < 0 .
    ```

!!! details "Proof"
    By the second KKT block row, ``\mathsf{G} \Delta\mu = -c(\mu)``. Expanding each constraint
    along ``\mu + t \Delta\mu`` for ``t \in (0, 1]`` gives
    ```math
    c_i^{(k)}(\mu + t \Delta\mu) = c_i^{(k)}(\mu) + t (\mathsf{G}\Delta\mu)_{(k,i)} + O(t^2)
    = (1 - t) c_i^{(k)}(\mu) + O(t^2) .
    ```
    Taking absolute values and dividing by ``t`` as ``t \to 0^+`` shows that the right-hand
    directional derivative of ``|c_i^{(k)}(\mu + t\Delta\mu)|`` is ``-|c_i^{(k)}(\mu)|`` (this
    holds both when ``c_i^{(k)}(\mu) \neq 0`` and when ``c_i^{(k)}(\mu) = 0``, since ``O(t^2)/t \to 0``).
    Therefore
    ```math
    D\Psi_\nu(\mu)[\Delta\mu]
    = \nabla J(\mu)^\top \Delta\mu - \nu \sum_{i,k} \frac{|c_i^{(k)}(\mu)|}{\sigma_{i,k}} .
    ```
    From the first KKT block row, ``\nabla J(\mu) = -\operatorname{diag}(H)\Delta\mu - \mathsf{G}^\top \alpha^+``.
    Taking the inner product with ``\Delta\mu`` and applying ``\mathsf{G}\Delta\mu = -c(\mu)`` yields
    ```math
    \nabla J(\mu)^\top \Delta\mu
    = -\Delta\mu^\top \operatorname{diag}(H)\Delta\mu - (\alpha^+)^\top (\mathsf{G}\Delta\mu)
    = -\sum_{a=1}^{N} H_a (\Delta\mu_a)^2 + \sum_{i,k} \alpha^+_{(k,i)} c_i^{(k)}(\mu) .
    ```
    Bounding ``\alpha^+_{(k,i)} c_i^{(k)}(\mu) \le |\alpha^+_{(k,i)} \sigma_{i,k}| \,
    |c_i^{(k)}(\mu)| / \sigma_{i,k}`` gives
    ```math
    D\Psi_\nu(\mu)[\Delta\mu]
    \le -\sum_{a=1}^{N} H_a (\Delta\mu_a)^2
    - \sum_{i,k} \Big(\nu - |\alpha^+_{(k,i)} \sigma_{i,k}|\Big)
      \frac{|c_i^{(k)}(\mu)|}{\sigma_{i,k}} .
    ```
    Because every ``H_a > 0`` and ``\nu > \max_{i,k} |\alpha^+_{(k,i)} \sigma_{i,k}|``, both sums
    are non-negative, and at least one is strictly positive whenever ``(\Delta\mu, c(\mu)) \neq 0``.

In [`gauge_newton`](@ref), the penalty parameter is updated monotonically via
``\nu \leftarrow \max\big(\nu,\, 2 \max_{i,k} |\alpha^+_{(k,i)} \sigma_{i,k}|\big)``, guaranteeing
a strict margin above the threshold. Backtracking selects the first step length
``t \in \{1, \tfrac12, \tfrac14, \dots\}`` satisfying ``\Psi_\nu(\mu + t\Delta\mu) \le \Psi_\nu(\mu)``
down to the backtracking floor ``t > 10^{-10}``. If backtracking reaches ``t \le 10^{-10}``, the
full step ``t = 1`` is accepted only when the scaled constraint residual is already below
``10^{-10}`` (avoiding floating-point stalling close to convergence); otherwise the Newton call
reports failure so the outer homotopy halves ``\Delta\tau``.

## [Worked example: one constraint in closed form](@id remap-charge-example)

!!! info "Example (charge constraint at one node)"
    Take ``n = 4`` markers on the support of a single node with ``S = 1`` for all markers
    (equivalently, one global charge constraint), ``\mathcal{K} = \{0\}``, and ``s = 1``. The
    initial data and equispaced targets are

    | marker ``a``                    | 1     | 2        | 3        | 4     |
    |:--------------------------------|:------|:---------|:---------|:------|
    | ``v_a``                         | 0.5   | 0.6      | 1.4      | 3.0   |
    | ``w_a``                         | 0.1   | 0.4      | 0.4      | 0.1   |
    | ``V^*_a`` (equispaced targets)  | 0.5   | 1.3333   | 2.1667   | 3.0   |
    | ``\mu^*_a = \ln (V^*_a / v_a)`` | 0     | 0.7985   | 0.4367   | 0     |

    At the unconstrained targets the total charge drops to ``\sum_a w_a e^{-\mu^*_a} = 0.6385``
    instead of ``1`` because the two heavy interior markers are sped up and therefore lightened.

**Stationarity in closed form.** With one multiplier ``A = A^{(0)}``, stationarity for
``\mathcal{K} = \{0\}`` reads ``(\mu_a - \mu^*_a)/s^2 = A e^{-\mu_a}``. Setting
``u_a = \mu_a - \mu^*_a`` yields ``u_a e^{u_a} = s^2 A \, e^{-\mu^*_a} =: z_a``, which is inverted
by the principal branch ``W_0`` of the Lambert ``W`` function [Corless:1996](@cite)
([`lambert_w0`](@ref)), the inverse of ``u \mapsto u e^u`` on ``[-1, \infty)`` defined for
``z_a \ge -1/e``:

```math
\mu_a(A) = \mu^*_a + W_0\big( s^2 A \, e^{-\mu^*_a} \big) .
```

**Second-order condition.** Substituting ``A e^{-\mu_a} = u_a / s^2`` from stationarity gives

```math
\frac{H_a}{w_a} = \frac{1}{s^2} + A e^{-\mu_a} = \frac{1 + W_0(z_a)}{s^2} ,
```

which is strictly positive on the principal branch ``z_a > -1/e`` and vanishes at the branch point
``z_a = -1/e``, where ``W_0(-1/e) = -1``. The second real branch ``W_{-1} < -1`` [Corless:1996](@cite)
gives ``H_a < 0`` and corresponds to saddle points.

**Existence and uniqueness of the multiplier.** Because ``W_0`` is strictly increasing,
``\mu_a(A)`` increases strictly with ``A`` and the charge residual
``c^{(0)}(A) = \sum_a w_a ( e^{-\mu_a(A)} - 1 )`` decreases strictly, tending to ``-\sum_a w_a < 0``
as ``A \to \infty``. Keeping every marker on the principal branch requires
``A \ge A_{\lim} = - e^{\min_a \mu^*_a} / (s^2 e)``. A principal-branch stationary point therefore
exists if and only if ``c^{(0)}(A_{\lim}) \ge 0`` (with a strict local minimiser ``H_a > 0`` for
all ``a`` precisely when ``c^{(0)}(A_{\lim}) > 0``, and the fold point ``H_a = 0`` at
``c^{(0)}(A_{\lim}) = 0``), and when it exists it is unique—the unique root of ``c^{(0)}``, found
by bisection. For ``A \neq 0``, using ``e^{-\mu_a} = W_0(z_a) / (s^2 A)`` lets the root condition
be rewritten equivalently as ``\sum_a w_a W_0(s^2 A e^{-\mu^*_a}) = s^2 A \sum_a w_a``.

**Result.** Bisection yields ``A = -0.35537``, close to ``A_{\lim} = -1/e = -0.36788``:

| marker ``a``              | 1        | 2       | 3       | 4        |
|:--------------------------|:---------|:--------|:--------|:---------|
| ``\mu_a``                 | −0.7595  | 0.6043  | 0.1222  | −0.7595  |
| ``\lambda_a = e^{\mu_a}`` | 0.4679   | 1.8300  | 1.1300  | 0.4679   |
| ``V_a``                   | 0.2339   | 1.0980  | 1.5820  | 1.4037   |
| ``W_a``                   | 0.2137   | 0.2186  | 0.3540  | 0.2137   |
| ``H_a / w_a``             | 0.2405   | 0.8058  | 0.6855  | 0.2405   |

The charge ``\sum_a W_a = 1`` holds to round-off. The two light end markers, whose targets are
``\mu^* = 0``, absorb the charge deficit by slowing down and gaining weight because the quadratic
objective penalises their deviation by their small weight. Unconstrained kinetic energy drops from
``\sum_a w_a v_a^2 = 1.8530`` to ``\sum_a W_a V_a^2 = 1.5823``, and marker 4 slows below marker 3,
showing that a single constraint with few markers need not preserve speed ordering.

**The fold and the exact ``1/e`` no-fold weight threshold.** Scale the targets by ``\beta > 0``,
replacing ``\mu^*`` with ``\beta \mu^*``. Assume non-negative targets ``\mu^*_a \ge 0`` whose
minimum ``0`` is attained on the set of end markers ``E = \{a : \mu^*_a = 0\}`` with combined
weight ``w_{\mathrm{end}} = \sum_{a \in E} w_a``, while interior markers ``a \notin E`` have
``\mu^*_a > 0``. Then ``A_{\lim} = -1/(s^2 e)`` is independent of ``\beta``. Evaluating each term
at ``A = A_{\lim}``:

- For every end marker ``a \in E``, ``z_a = -1/e`` gives ``W_0(-1/e) = -1``, so
  ``\mu_a(A_{\lim}) = -1`` and ``e^{-\mu_a(A_{\lim})} = e``.
- For every interior marker ``a \notin E``, writing ``u_a = \beta \mu^*_a > 0`` gives
  ``z_a = -e^{-1 - u_a} \in (-1/e, 0)``. Using the Lambert derivative identity
  ``W_0'(z) = W_0(z) / (z (1 + W_0(z)))`` [Corless:1996](@cite),
  ```math
  \frac{\mathrm{d}}{\mathrm{d}u_a}\Big( u_a + W_0(-e^{-1-u_a}) \Big)
  = 1 - \frac{W_0(z_a)}{1 + W_0(z_a)}
  = \frac{1}{1 + W_0(z_a)} > 0 ,
  ```
  so ``\mu_a(A_{\lim})`` increases strictly with ``\beta`` toward ``+\infty`` as ``\beta \to \infty``
  (since ``z_a \to 0^-`` and ``W_0(z_a) \to 0``), and hence ``e^{-\mu_a(A_{\lim})} \to 0``.

Consequently, ``c^{(0)}(A_{\lim})`` decreases strictly with ``\beta`` from
``(e - 1)\sum_a w_a > 0`` at ``\beta = 0`` down to the exact asymptotic limit

```math
\lim_{\beta \to \infty} c^{(0)}(A_{\lim}) = e \, w_{\mathrm{end}} - \sum_a w_a .
```

This yields a sharp criterion for the existence of a fold:

- If ``w_{\mathrm{end}} / \sum_a w_a < 1/e \approx 0.3679``, the limit is strictly negative, so
  ``c^{(0)}(A_{\lim})`` crosses zero at a unique finite fold scale ``\beta_f > 0`` where the end
  markers hit the Lambert branch point ``\mu_a = -1`` and ``H_a / w_a = 0``; for ``\beta > \beta_f``
  no stationary point with ``H_a > 0`` exists. In our example ``w_{\mathrm{end}} / \sum_a w_a = 0.2 < 1/e``,
  producing the fold at ``\beta_f = 1.3205`` with ``\mu_1 = \mu_4 = -1``.
- If ``w_{\mathrm{end}} / \sum_a w_a \ge 1/e \approx 0.3679``, then ``c^{(0)}(A_{\lim}) > 0`` for
  every finite ``\beta > 0`` and **no fold occurs at any target scale**. For instance, with
  ``w = (0.3, 0.2, 0.4, 0.1)``, ``w_{\mathrm{end}} / \sum_a w_a = 0.4 \ge 1/e`` and
  ``\lim_{\beta \to \infty} c^{(0)}(A_{\lim}) = 0.4 e - 1 \approx 0.0873 > 0``.

The same Lambert-``W`` reduction applies to a pure kinetic-energy constraint ``\mathcal{K} = \{2\}``:
stationarity gives ``\mu_a = \mu^*_a - W_0\big( s^2 A^{(2)} v_a^2 e^{\mu^*_a} \big)``.

The example is implemented by [`charge_constraint_example`](@ref), [`charge_stationary_point`](@ref),
and [`charge_fold`](@ref) ([verification](@ref remap-verification)):

```@example gauge
ex1 = charge_constraint_example()
s1 = charge_stationary_point(ex1)
βf = charge_fold(ex1)
(A = s1.A, A_lim = charge_multiplier_limit(ex1), μ = s1.μ, V = s1.V, W = s1.W, Hw = s1.Hw,
    charge = sum(s1.W), β_f = βf, μ_fold = charge_stationary_point(ex1, βf).μ)
```

```@example gauge
plot_charge_example(ex1)
```

*The charge-constraint example. (a) Speeds before, at the targets, and after the constrained remap;
marker area is proportional to weight. (b) The constraint ``c^{(0)}(A)`` for three target scales
``\beta``; the dashed line is ``A_{\lim} = -1/e``. For ``\beta > \beta_f`` the curve has no root.
(c) The curvatures ``H_a/w_a`` as functions of ``\beta``; they vanish for the end markers at the
fold ``\beta_f = 1.3205``.*

The animation follows the stationary point from ``\beta = 0`` up to ``\beta_f``:

```@example gauge
animate_charge_fold("remapping-ex1-fold.mp4", ex1); nothing # hide
```

```@raw html
<video src="./remapping-ex1-fold.mp4" controls loop muted playsinline style="width:100%"></video>
```

## [Convex weight-space KL-entropy moment projection](@id remap-moment-project)

In ``\mu``-space, the nodal charge constraint ``c_i^{(0)}(\mu) = \sum_a w_a S_i(x_a)(e^{-\mu_a} - 1)``
is exponentially nonlinear in ``\mu_a``. Whenever an interpolated charge multiplier ``A_a^{(0)}`` is
negative—at grid nodes that must gain charge—its contribution ``w_a A_a^{(0)} e^{-\mu_a}`` to
``H_a`` is negative and can trigger the Lambert fold derived above. This mechanism becomes acute
when a gauge step follows a spatial-redistribution map (such as sliced quantile lifting or a fitted
Hamiltonian projection) whose new positions ``X_a`` and momenta ``P_a`` do not already satisfy the
pre-remap grid charge ``M_i^{(0),\mathrm{ref}}`` and total kinetic energy ``K_{\mathrm{ref}}``.

Changing variables directly to the post-remap positive weights ``W_a > 0`` at fixed canonical
coordinates ``(X_a, P_a)`` removes this non-convexity completely. Minimising the generalised
Kullback–Leibler (KL) relative entropy [Csiszar:1975](@cite) to a positive prior weight vector
``w^{\mathrm{pr}}`` with a velocity-box barrier ``W_a > W_{\min, a} := |P_a| / (m V_{\mathrm{box}})``
gives the constrained convex programme implemented by [`gauge_moment_project`](@ref):

```math
\min_{W > W_{\min}} \;
\Phi(W) = \sum_{a=1}^{N} \Big( W_a \ln\frac{W_a}{w^{\mathrm{pr}}_a} - W_a + w^{\mathrm{pr}}_a
  - \gamma \, w^{\mathrm{pr}}_a \ln(W_a - W_{\min, a}) \Big)
```

subject to the ``N_g`` **linear** nodal charge constraints and one **strictly convex** global
kinetic-energy constraint:

```math
c_i^{(0)}(W) = \sum_{a=1}^{N} W_a S_i(X_a) - M_i^{(0),\mathrm{ref}} = 0 \quad (i = 1, \dots, N_g) ,
\qquad
c^{(K)}(W) = \sum_{a=1}^{N} \frac{P_a^2}{2 m W_a} - K_{\mathrm{ref}} = 0 .
```

Summing the linear nodal charge constraints over ``i`` via the partition of unity
``\sum_i S_i(X_a) = 1`` enforces exact total mass conservation ``\sum_a W_a = M_0``. Because
``(X_a, P_a)`` remain fixed, total momentum ``\sum_a P_a`` and the open-loop symplectic structure of
any preceding canonical map are preserved identically.

The Lagrangian ``\mathcal{L}(W, \alpha, \beta) = \Phi(W) + \sum_i \alpha_i c_i^{(0)}(W) + \beta c^{(K)}(W)``
has a strictly diagonal Hessian in ``W``:

```math
H_a(W, \beta)
= \frac{\partial^2 \mathcal{L}}{\partial W_a^2}
= \frac{1}{W_a} + \frac{\gamma \, w^{\mathrm{pr}}_a}{(W_a - W_{\min, a})^2}
  + \beta \, \frac{P_a^2}{m W_a^3} .
```

Crucially, the linear grid-charge constraints contribute **zero second derivative**, eliminating
charge-multiplier folds altogether. Only the single scalar kinetic-energy multiplier ``\beta`` enters
``H_a``, and whenever ``\beta \ge 0`` (the generic case when kinetic energy must be lowered or held),
``H_a > 0`` holds unconditionally for every marker.

!!! info "Proposition (Cauchy–Schwarz feasibility bound for fixed-momentum gauge projection)"
    Fix canonical momenta ``P \in \mathbb{R}^N``, mass ``m > 0``, and total mass ``M_0 > 0``.
    Over all strictly positive weight vectors ``W \in (0, \infty)^N`` satisfying
    ``\sum_{a=1}^{N} W_a = M_0``, the kinetic energy satisfies the sharp lower bound

    ```math
    K(W) = \sum_{a=1}^{N} \frac{P_a^2}{2 m W_a}
    \ge \frac{1}{2 m M_0} \left( \sum_{a=1}^{N} |P_a| \right)^2 =: K_{\min}(P) ,
    ```

    with equality if and only if ``W_a \propto |P_a|`` for all ``a``. Consequently, exact kinetic
    energy conservation ``K(W) = K_{\mathrm{ref}}`` at fixed ``P`` is feasible only if
    ``K_{\min}(P) \le K_{\mathrm{ref}}``.

!!! details "Proof"
    Apply the Cauchy–Schwarz inequality to ``u_a = |P_a| / \sqrt{W_a}`` and ``v_a = \sqrt{W_a}``:

    ```math
    \left( \sum_{a=1}^{N} |P_a| \right)^2
    = \left( \sum_{a=1}^{N} \frac{|P_a|}{\sqrt{W_a}} \sqrt{W_a} \right)^2
    \le \left( \sum_{a=1}^{N} \frac{P_a^2}{W_a} \right) \left( \sum_{a=1}^{N} W_a \right)
    = 2 m K(W) \, M_0 .
    ```

    Dividing by ``2 m M_0`` gives ``K(W) \ge K_{\min}(P)``, with equality precisely when ``u`` and
    ``v`` are collinear, i.e. ``|P_a| / W_a = \text{const}``.

This bound directly governs the composition of a spatial redistribution map with a trailing gauge
projection (`ParticleRemapping.GaugeProjectedRemap`): if the preceding canonical map inflates
``\sum_a |P_a|`` so that ``K_{\min}(P) \ge K_{\mathrm{ref}}``, no positive weight reassignment at
fixed ``P`` can restore the pre-remap kinetic energy. Keeping ``K_{\min}(P) < K_{\mathrm{ref}}``—by
state-anchored quantile lifts in [sliced redistribution](@ref sliced-algorithm) or by energy-weighted
fits and parameter backtracking in [Hamiltonian particle projection](@ref projection-algorithm)—guarantees
that [`gauge_moment_project`](@ref) reaches ``\tau = 1`` with exact mass, momentum, grid charge,
kinetic energy, and velocity-box containment.

## [Variable-weight cubic B-spline moment squeeze (`WeightedMomentSqueeze`)](@id remap-weighted-moment-squeeze)

Holding ``(X_a, P_a)`` fixed in `GaugeProjectedRemap` while projecting only nodal charge
``M_i^{(0)}`` and global kinetic energy ``K`` leaves local grid-current errors
``\delta J_i = \sum_a P_a S_i(X_a) - \sum_a p_a S_i(x_a)`` uncorrected whenever the preceding
canonical map moves particles spatially. In a self-consistent Vlasov–Poisson simulation, charge
continuity ``\partial_t \rho = -\partial_x J`` immediately converts any spurious local current
``\delta J`` into unphysical Langmuir oscillations of amplitude ``W \sim O(1)`` even though total
energy ``H = K + W`` stays conserved. Moreover, reweighting at fixed ``P`` alters velocities via
``\bar{v}_a = P_a / (m \bar{w}_a)`` and can amplify errors wherever ``\bar{w}_a`` differs from
``w_a``.

`ParticleRemapping.WeightedMomentSqueeze` resolves both mechanisms simultaneously by pairing
strictly convex cubic B-spline maximum-entropy moment reweighting with the
[variable-weight canonical squeeze](@ref sliced-weighted-squeeze-structure):

1. **Consistent target weights ``w^* > 0``:** at the post-map coordinates ``(X_a, V_a)`` with
   ``V_a = P_a / (m w_a)`` (evaluated at the incoming weights ``w_a``, avoiding ``w_a / w^*_a``
   velocity jumps), estimate phase-space-consistent target weights ``w^*_a`` from a periodic-``x`` /
   clamped-``v`` cubic B-spline density ratio (`:control_variate` by default, or `:direct` /
   `:keep_weights`).
2. **Cubic B-spline maximum-entropy reweighting:** solve the strictly convex unconstrained dual
   Newton problem for Lagrange multipliers ``\lambda`` so that the strictly positive weights
   ```math
   \bar{w}_a = w^*_a \exp\!\left( \sum_{k \in \mathcal{K}} V_a^k \sum_i \lambda_i^{(k)} B_i^{(3)}(X_a) \right) > 0
   ```
   match the pre-remap periodic cubic B-spline moments ``\mathcal{M}_i^{(k)}`` for
   ``\mathcal{K} = \{0, 1, 2\}`` (charge, local current, and local kinetic energy, with optional
   heat flux ``k = 3``) to ``10^{-12}``.
3. **State-anchored variable-weight canonical squeeze:** set ``\mu_a = \bar{w}_a / w_a``
   (normalised so ``\sum_a w_a \mu_a = W_{\mathrm{tot}}``) and apply
   [`weighted_canonical_squeeze`](@ref ParticleRemapping.SlicedRedistribution.weighted_canonical_squeeze)
   with anchor ``x^{\mathrm{anc}} = X``.

This three-step coupling has three decisive consequences:

- **Exact velocity and box preservation:** summing the ``k = 1`` grid-current constraint over all
  nodes ``i`` using partition of unity ``\sum_i B_i^{(3)} \equiv 1`` forces
  ``\sum_a \mu_a P_a = \sum_a P_a``. Consequently, the rank-one momentum shift ``c_w`` in
  `weighted_canonical_squeeze` vanishes identically at the remapped state, giving
  ``\bar{p}_a = \mu_a P_a`` and ``\bar{v}_a = \bar{p}_a / (m \bar{w}_a) \equiv V_a``. Because
  ``x^{\mathrm{anc}} = X``, positions stay ``\bar{x}_a = X_a`` as well, every weight stays
  strictly positive, and no marker is pushed outside ``[-V_{\mathrm{box}}, V_{\mathrm{box}}]``.
- **Exact cubic B-spline charge, current, and local kinetic energy:** matching the cubic B-spline
  basis of `VlasovMethods.PoissonField` eliminates basis-mismatch field-energy jumps, spurious
  Langmuir currents, and local thermal-energy drift to the dual Newton tolerance
  (``\lesssim 10^{-12}``).
- **Exact open-loop symplecticity and momentum conservation:** for frozen ``(w, \mu, x^{\mathrm{anc}})``,
  the composition with any open-loop symplectic spatial map (`SlicedQuantileRemap`,
  `KickDriftRemap`, `NonSeparableRemap`) preserves ``\omega_N`` and total momentum to round-off.
  For parametrised projection maps, backtracking along ``s \cdot \theta`` (``s = 2^{-k}``) guarantees
  feasibility if the full step exits the velocity box or fails moment convergence.

## Exercises

1. **Pure kinetic-energy constraint in closed form.** For a single global kinetic-energy constraint
   ``\mathcal{K} = \{2\}`` with ``S = 1``, derive the stationary stretches
   ``\mu_a(A^{(2)}) = \mu^*_a - W_0\big(s^2 A^{(2)} v_a^2 e^{\mu^*_a}\big)`` and verify that
   ``H_a / w_a = (1 + W_0(z_a)) / s^2`` vanishes at the branch point ``z_a = -1/e``. Determine the
   limiting multiplier ``A_{\lim}^{(2)}`` and show which marker reaches the branch point first when
   ``v_a > 0``.
2. **Sharpness of the ``1/e`` fold criterion.** For the four-marker velocities
   ``v = (0.5, 0.6, 1.4, 3.0)`` and symmetric weights ``w(\eta) = (\eta/2, (1-\eta)/2, (1-\eta)/2, \eta/2)``,
   use [`charge_constraint_example`](@ref) and [`charge_fold`](@ref) to compute ``\beta_f(\eta)``
   for ``\eta \in \{0.20, 0.30, 0.36\}`` and verify that ``\beta_f(\eta)`` diverges as
   ``\eta \uparrow 1/e \approx 0.3679``, while for ``\eta = 0.40`` the residual
   ``c^{(0)}(A_{\lim})`` approaches ``0.4 e - 1`` from above as ``\beta \to \infty``.
3. **Merit descent versus objective increase.** Construct an infeasible-start Newton step
   starting from an iterate with positive curvatures ``H_a > 0`` and non-zero constraint residual
   ``c(\mu) \neq 0`` such that ``\nabla J(\mu)^\top \Delta\mu > 0`` (so ``\Delta\mu`` increases
   ``J`` alone), then compute ``D\Psi_\nu(\mu)[\Delta\mu]`` using [`gauge_newton_step`](@ref)
   and [`gauge_merit`](@ref) to confirm numerically that ``\Psi_\nu`` decreases along ``\Delta\mu``
   once ``\nu > \max_{i,k} |\alpha^+_{(k,i)} \sigma_{i,k}|``.

## Where to go next

The [algorithm](@ref remap-gauge-algorithm) page turns the KKT Newton step and homotopy into a
complete solver and walks through an eight-marker two-node example; the
[detailed examples](@ref remap-gauge-example) page applies it to 6400 clustered markers on 16 nodes
up to the homotopy fold; and [limitations and higher dimensions](@ref remapping-limitations)
collects structural boundaries and the ``d``-dimensional extension.
