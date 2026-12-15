# [Construction](@id projection-construction)

```@meta
CurrentModule = ParticleRemapping.Projection
```

Hamiltonian particle projection constructs a symplectic redistribution as the composition

```math
\mathcal{R} = \varrho \circ R_\theta, \qquad
R_\theta = D_S \circ K_S \circ \dots \circ D_1 \circ K_1 ,
```

of ``S`` explicit kick–drift stages ``K_s, D_s`` acting at the old marker weights, followed by a
final reweighting [gauge step](@ref gauge-step) ``\varrho``. The parameters ``\theta`` are fitted
so that ``R_\theta`` steers the markers toward target points produced by a density-interpolation
flow. This page derives each component from first principles — projection, Moser target flow,
consistent power-law target weights, centroid-shifted Hamiltonians, B-spline parametrisation, stage
Jacobians, Gauss–Newton dogleg fitting, and the final reweighting — in the execution order of the
[algorithm](@ref projection-algorithm).

All figures on this page use the 144 markers of the chapter's main example
([`wave_example`](@ref ParticleRemapping.wave_example)): the two-wave electric-field run at
``T = 5`` shifted onto ``[0, 2\pi)`` in the velocity box ``[-3, 3]``.

```@example construction
using ParticleRemapping, CairoMakie, Random
Random.seed!(20261119)
ex = wave_example()
nothing # hide
```

## [Projection](@id projection-projection)

Let ``\{\Lambda_\alpha\}`` be a tensor-product B-spline basis on
``\Omega = \mathbb{T}^d \times [-V, V]^d``, periodic in ``x`` and clamped in ``v``, satisfying
non-negativity ``\Lambda_\alpha \geq 0`` and partition of unity ``\sum_\alpha \Lambda_\alpha \equiv 1``.
Writing ``y_a = (x_a, v_a)`` for ``a = 1, \dots, N``, the **lumped projections** of the represented
phase-space density and of the marker density are

```math
f_h(y) = \sum_\alpha \frac{\sum_{a=1}^{N} w_a \, \Lambda_\alpha(y_a)}{\int_\Omega \Lambda_\alpha} \, \Lambda_\alpha(y) ,
\qquad
g_h(y) = \sum_\alpha \frac{\sum_{a=1}^{N} \Lambda_\alpha(y_a)}{\int_\Omega \Lambda_\alpha} \, \Lambda_\alpha(y) .
```

The lumped projection replaces the exact ``L^2`` mass matrix ``M_{\alpha\beta} = \int_\Omega
\Lambda_\alpha \Lambda_\beta`` by its row-sum diagonal ``\operatorname{diag}(\int_\Omega
\Lambda_\alpha)``. Two properties make lumping essential here:

1. **Positivity.** Because ``w_a > 0`` and ``\Lambda_\alpha \geq 0``, every nodal coefficient of
   ``f_h`` and ``g_h`` is non-negative. An exact ``L^2`` projection can oscillate below zero near
   sharp gradients or empty holes, which breaks the denominator of the density-interpolation flow.
2. **Exact mass conservation.** Summing over ``\alpha`` and invoking
   ``\sum_\alpha \Lambda_\alpha = 1`` yields ``\int_\Omega f_h = \sum_{a=1}^N w_a`` and
   ``\int_\Omega g_h = N``.

In ``d = 1``, [`HatProjection`](@ref) defines an ``n_X \times n_V`` tensor product of bilinear hat
functions in the scaled coordinates ``(s, r) = (x / L, v / V) \in [0, 1) \times [-1, 1]`` with cell
spacings ``h_s = 1 / n_X`` and ``h_r = 2 / (n_V - 1)`` (default ``32 \times 33``). Interior
velocity nodes carry cell area ``h_s h_r``, whereas the two clamped boundary nodes ``j = 1`` and
``j = n_V`` carry half-volume ``\tfrac{1}{2} h_s h_r`` so that the discrete quadrature of the
nodal values reproduces the exact integrals. [`lumped_projection`](@ref) assembles the nodal
matrix, and [`hat_interpolate`](@ref) evaluates the bilinear interpolant.

```@example construction
plot_lumped_projection(ex; projection = HatProjection(16, 17))
```

(a) Markers of [`wave_example`](@ref ParticleRemapping.wave_example), coloured and sized by weight;
(b) lumped represented density ``f_h`` on ``16 \times 17`` hat functions; (c) lumped marker density
``g_h``.

## [Target points](@id projection-targets)

### Moser density-interpolation flow

To construct smooth, well-distributed target points ``y^*_a = (x^*_a, v^*_a)`` from the current
marker density ``g_h`` toward a desired target marker density ``g^*_h`` (with
``\int_\Omega g^*_h = N``), we apply the homotopy construction of [Moser:1965](@citet). Define the
linear density path

```math
g_t(y) = (1 - t) \, g_h(y) + t \, g^*_h(y) , \qquad t \in [0, 1] .
```

We seek a time-dependent vector field ``u_t`` whose flow ``\chi_t`` pushes ``g_h`` forward to
``g_t``, i.e. satisfies the continuity equation

```math
\partial_t g_t + \operatorname{div}(g_t u_t) = 0
\iff
\operatorname{div}(g_t u_t) = -\partial_t g_t = g_h - g^*_h .
```

Making the gradient-flux ansatz ``g_t u_t = \nabla \phi`` with a time-independent potential ``\phi``
reduces the problem to a single elliptic Poisson equation:

```math
\Delta \phi = g_h - g^*_h \quad \text{in } \Omega ,
\qquad \phi \text{ periodic in } x ,
\qquad \partial_n \phi = 0 \text{ on } |v^i| = V .
```

(Equivalently, setting ``\tilde{\phi} = -\phi`` gives ``\Delta \tilde{\phi} = g^*_h - g_h`` and
``\dot{y} = -\nabla \tilde{\phi} / ((1 - t) g_h + t g^*_h)``; the package uses the sign
``\Delta \phi = g_h - g^*_h`` so that markers flow *along* ``+\nabla \phi`` from regions where
``g_h > g^*_h`` into regions where ``g_h < g^*_h``.) The Neumann solvability condition
``\int_\Omega (g_h - g^*_h) = N - N = 0`` holds identically by normalisation. Solving for ``\phi``
in the scaled coordinates ``(s, r) = (x / L, v / V)`` treats space and velocity isotropically, and
the resulting characteristic ODE is

```math
\dot{y} = u_t(y) = \frac{\nabla \phi(y)}{(1 - t) \, g_h(y) + t \, g^*_h(y)} , \qquad t \in [0, 1] .
```

For a uniform target ``g^*_h = \bar{g} = N / |\Omega|``, the denominator satisfies
``g_t \geq t \bar{g} > 0`` for all ``t > 0`` and ``g_0(y_a) = g_h(y_a) > 0`` at every marker
position. The target points are the time-one images ``y^*_a = \chi_1(y_a)``. In the continuum,
``\chi_1`` pushes ``g_h`` forward exactly to ``g^*_h``; the map ``\chi_1`` is deliberately
non-symplectic (it changes phase-space volume to close holes) and serves solely to supply targets
for the subsequent symplectic fit.

### Five-point discretisation on the hat grid

In ``d = 1``, [`moser_laplacian`](@ref) discretises ``\Delta_{s,r} \phi = g_h - g^*_h`` on the
``n_X \times n_V`` nodes ``(s_i, r_j)`` (``i = 1, \dots, n_X``, ``j = 1, \dots, n_V``) using the
five-point stencil

```math
(\Delta_h \phi)_{i,j}
= \frac{\phi_{i+1,j} - 2 \phi_{i,j} + \phi_{i-1,j}}{h_s^2}
+ \frac{\phi_{i,j+1} - 2 \phi_{i,j} + \phi_{i,j-1}}{h_r^2} ,
```

with periodic index wrap ``i \pm 1 \bmod n_X`` in ``s`` and a second-order homogeneous Neumann
condition in ``r`` enforced via ghost nodes ``\phi_{i,0} = \phi_{i,2}`` at ``j = 1`` and
``\phi_{i,n_V+1} = \phi_{i,n_V-1}`` at ``j = n_V``, yielding ``2(\phi_{i,2} - \phi_{i,1})/h_r^2``
and ``2(\phi_{i,n_V-1} - \phi_{i,n_V})/h_r^2`` on the velocity boundaries. Because the constant
vector spans the null space of ``\Delta_h``, [`moser_targets`](@ref) computes the minimum-norm
solution ``\phi = \Delta_h^+ (g_h - g^*_h)`` via the Moore–Penrose pseudo-inverse, evaluates
``\nabla \phi`` on the grid by centred differences (with ``\partial_r \phi = 0`` on ``j = 1, n_V``),
interpolates ``g_h``, ``g^*_h``, and ``\nabla \phi`` bilinearly with [`hat_interpolate`](@ref), and
integrates ``\dot{y} = u_t(y)`` from ``t = 0`` to ``t = 1`` using ``40`` classical fourth-order
Runge–Kutta steps.

### Consistent target weights for power-law target densities (`target_exponent`)

Uniform targets (``g^*_h = \bar{g}``) spread markers evenly over the whole box ``\Omega``, placing
many markers in the exponentially small velocity tails where ``f(x, v) \ll 1``. As seen in the
[clustered example](@ref projection-clustered-example), tiny tail weights amplify momentum fit
errors through ``v'_a = p'_a / (m w^*_a)``. To keep more markers in the bulk while still
eliminating holes, [`projection_targets`](@ref) supports a power-law target marker density

```math
g^*_h \propto f_h^a , \qquad a = \texttt{target\_exponent} \ge 0 ,
```

normalised on the hat grid so that ``\sum_\alpha g^*_{h,\alpha} \int_\Omega \Lambda_\alpha = N``.
(Note that ``a = 0`` selects the strictly uniform box density ``\bar{g} = N / |\Omega|``, whereas
any ``a > 0`` evaluates ``f_{h,\alpha}^a``, which vanishes at nodes where ``f_{h,\alpha} = 0``.)

### Positivity regularisation and box clamping in the Moser flow

In evacuated cells where both the incoming marker density ``g_h`` and the power-law target density
``f_h^a`` vanish, the Moser flow denominator ``(1 - t) g_h + t g^*_h`` hits zero and terminates
integration. Setting `moser_floor` ``\delta > 0`` on [`projection_targets`](@ref) (or on
[`KickDriftRemap`](@ref) / [`NonSeparableRemap`](@ref)) regularises the nodal target density before
normalisation to

```math
g^*_{h,\alpha} \propto \big(\max(f_{h,\alpha}, 0) + \delta \max_\beta f_{h,\beta}\big)^a
\qquad (\text{with floor } \delta \max_\beta g_{h,\beta} \text{ at } a = 0),
```

and floors the denominator at ``\delta \max_\beta g^*_{h,\beta}`` so ``(1 - t) g_h + t g^*_h > 0``
everywhere along the flow. Enabling `clamp_box = true` additionally clamps intermediate RK4 velocity
stages to ``[-V, V]`` (while wrapping spatial stages periodically on ``[0, L)``), preventing tail
markers from stepping outside the hat-basis support during Moser integration.

What target weights ``w^*_a`` must pair with ``g^*_h``? Weak-form consistency requires that for
every smooth test function ``\varphi``, the target ensemble reproduces the continuum integral of
``f``:

```math
\sum_{a=1}^{N} w^*_a \, \varphi(y^*_a)
\approx \iint_{\Omega} w^*(y) \, g^*_h(y) \, \varphi(y) \, \mathrm{d}y
\overset{!}{=} \iint_{\Omega} f(y) \, \varphi(y) \, \mathrm{d}y .
```

Matching integrands yields the **consistent target weights** implemented in
[`projection_target_weights`](@ref):

```math
w^*_a = c \, \frac{f(y^*_a)}{g^*_h(y^*_a)} , \qquad
c = \frac{\sum_{b=1}^{N} w_b}{\sum_{b=1}^{N} f(y^*_b) / g^*_h(y^*_b)} , \qquad
p^*_a = m \, w^*_a \, v^*_a .
```

When ``a = 0``, ``g^*_h = \bar{g}`` is constant and cancels into ``c``, recovering
``w^*_a = c \, f(y^*_a)`` with ``c \approx |\Omega| / N``. Crucially, if ``a > 0`` were paired with
naive weights ``w^{\mathrm{naive}}_a \propto f(y^*_a)`` (omitting the division by ``g^*_h``), the
represented density would converge to

```math
g^*_h(y) \, w^{\mathrm{naive}}(y) \propto f(y)^{1 + a} \neq f(y) ,
```

introducing a systematic cold bias: for a Maxwellian ``f(v) \propto \exp(-v^2 / (2 v_{\mathrm{th}}^2))``,
``f^{1+a}`` has variance ``v_{\mathrm{th}}^2 / (1 + a)`` rather than ``v_{\mathrm{th}}^2``.

Dividing by ``g^*_h \propto f^a`` simultaneously restores exact weak-form consistency and softens
the [velocity–momentum fold](@ref velocity-momentum-fold). With consistent weights
``w^*(v) \propto f(v) / g^*(v) \propto f(v)^{1 - a}``, a Maxwellian has

```math
w^*(v) \propto \exp\!\left(-\frac{(1 - a) v^2}{2 v_{\mathrm{th}}^2}\right)
\implies
\frac{\mathrm{d}}{\mathrm{d}v}\big(m w^*(v) v\big)
= m w^*(v) \left(1 - \frac{(1 - a) v^2}{v_{\mathrm{th}}^2}\right) ,
```

which vanishes at the shifted fold speed

```math
|v_{\mathrm{fold}}(a)| = \frac{v_{\mathrm{th}}}{\sqrt{1 - a}} \qquad (0 \le a < 1) .
```

Increasing ``a`` from ``0`` toward ``1`` pushes the fold outward from ``v_{\mathrm{th}}`` toward
``\infty`` (the equal-weight importance-sampling limit ``a \to 1^-``) and compresses the dynamic
range of the target weights. Conversely, on a uniformly loaded weighted PIC ensemble whose marker
density ``g_h`` is already close to uniform across ``[-V, V]``, choosing ``a > 0`` pulls markers
out of the tails into the core and requires a positivity floor `moser_floor` that inflates tail
weights by orders of magnitude; keeping `target_exponent = 0` with `clamp_box = true` matches the
natural uniform marker density of the ensemble without introducing tail-weight distortion.

### Worked example: consistent power-law weights and fold shift

Take a 1D Maxwellian ``f(v) = (2\pi v_{\mathrm{th}}^2)^{-1/2} \exp(-v^2 / (2 v_{\mathrm{th}}^2))``
with ``v_{\mathrm{th}} = 1`` and compare ``a = 0`` (uniform targets) against ``a = 0.25`` (the
standard-benchmark exponent) at a core velocity ``v_1^* = 0`` and a tail velocity ``v_2^* = 2``:

- **Fold shift:** ``v_{\mathrm{fold}}(0) = 1.0000``, whereas
  ``v_{\mathrm{fold}}(0.25) = 1 / \sqrt{0.75} = 2 / \sqrt{3} \approx 1.1547``.
- **Tail-to-core weight ratio:** under ``a = 0``, ``w_2^* / w_1^* = f(2)/f(0) = e^{-2} \approx 0.1353``;
  under ``a = 0.25`` with consistent weights ``w^* \propto f / g^* \propto f^{3/4}``,
  ``w_2^* / w_1^* = e^{-3/2} \approx 0.2231`` — a factor ``e^{1/2} \approx 1.6487`` larger in the
  tail, directly reducing velocity amplification in the gauge step.
- **Naive-weight bias:** pairing ``g^* \propto f^{0.25}`` with naive weights ``w \propto f``
  represents ``f^{1.25}``, whose velocity variance drops from ``1.0`` to ``1 / 1.25 = 0.8``
  (a ``20 \%`` temperature error).

We verify these analytical ratios alongside [`projection_targets`](@ref) on a four-marker
``4 \times 5`` hat grid:

```@example construction
vth, a = 1.0, 0.25
v_fold = vth / sqrt(1 - a)
ratio_uniform = exp(-2.0)
ratio_consistent = exp(-2.0 * (1 - a))
tail_boost = ratio_consistent / ratio_uniform
naive_variance = vth^2 / (1 + a)

hp4 = HatProjection(4, 5)
xs4 = [0.25π, 0.75π, 1.25π, 1.75π]
vs4 = [0.0, 0.0, 2.0, -2.0]
ws4 = [0.35, 0.35, 0.15, 0.15]
f_maxw(xs, vs) = exp.(-vs .^ 2 ./ 2) ./ sqrt(2π)
tg0 = projection_targets(hp4, xs4, vs4, ws4; L = 2π, V = 3.0,
    density = f_maxw, target_exponent = 0.0)
tga = projection_targets(hp4, xs4, vs4, ws4; L = 2π, V = 3.0,
    density = f_maxw, target_exponent = 0.25)
(; v_fold = round(v_fold; digits = 4),
   ratio_uniform = round(ratio_uniform; digits = 4),
   ratio_consistent = round(ratio_consistent; digits = 4),
   tail_boost = round(tail_boost; digits = 4),
   naive_variance,
   min_w_uniform = round(minimum(tg0.w); digits = 4),
   min_w_power = round(minimum(tga.w); digits = 4))
```

On the ``4 \times 5`` grid, raising `target_exponent` from `0.0` to `0.25` increases the smallest
target weight from ``0.0416`` to ``0.0749`` while preserving total weight ``1.0`` exactly.

Returning to [`wave_example`](@ref ParticleRemapping.wave_example) on ``16 \times 17`` hats at the
default `target_exponent = 0`, the figure and animation below show the Moser flow from ``t = 0`` to
``t = 1`` ([`moser_flow_history`](@ref)):

```@example construction
targets = projection_targets(HatProjection(16, 17), ex.markers.x, ex.markers.v, ex.markers.w;
    ex.L, ex.V, density = (xs, vs) -> ex.density.(xs, vs))
plot_target_flow(ex, targets)
```

Each marker, coloured and sized by weight, moves along the segment toward its target (open circle)
on the ``16 \times 17`` hat grid at `target_exponent = 0`; the overview
[example](@ref projection-example) uses `target_exponent = 0.25`.

```@example construction
history = moser_flow_history(ex; projection = HatProjection(16, 17))
animate_stages("moser-targets.mp4", [fill(history[1], 10); history; fill(history[end], 10)];
    period = (0, 2π))
nothing # hide
```

```@raw html
<video src="./moser-targets.mp4" controls loop muted playsinline style="width:100%"></video>
```

## [The remap Hamiltonian](@id projection-hamiltonian)

During the canonical stages, marker positions are **lifted** to ``\mathbb{R}^d``: each marker keeps
its initial representative and is wrapped back onto ``\mathbb{T}^d`` only after the final stage.
Define the total weight, weight fractions, and weighted centroid of the lifted positions:

```math
w_{\mathrm{tot}} = \sum_{b=1}^{N} w_b , \qquad
\alpha_a = \frac{w_a}{w_{\mathrm{tot}}} , \qquad
X_{\mathrm{c}}(x) = \sum_{b=1}^{N} \alpha_b \, x_b .
```

For each stage ``s = 1, \dots, S``, choose a smooth kick potential ``\kappa_s(\xi, w)`` periodic
in ``\xi \in \mathbb{T}^d`` and a smooth drift potential ``\eta_s(v, w)`` on ``[-V, V]^d``. The
stage Hamiltonians are

```math
H^K_s(x) = \sum_{a=1}^{N} \kappa_s\big(x_a - X_{\mathrm{c}}(x), \, w_a\big) , \qquad
H^D_s(p) = \sum_{a=1}^{N} \eta_s\big(p_a / (m w_a), \, w_a\big) .
```

Because ``H^K_s`` depends solely on ``x`` and ``H^D_s`` solely on ``p``, their time-one Hamiltonian
flows are explicit. Using ``\partial X_{\mathrm{c}} / \partial x_a = \alpha_a I``, the chain rule
gives

```math
\nabla_{x_a} H^K_s
= \nabla_\xi \kappa_s(x_a - X_{\mathrm{c}}, w_a)
  - \alpha_a \sum_{b=1}^{N} \nabla_\xi \kappa_s(x_b - X_{\mathrm{c}}, w_b) ,
```

so the kick and drift stages read

```math
\begin{aligned}
K_s: \quad p_a &\mapsto p_a - \nabla_\xi \kappa_s(x_a - X_{\mathrm{c}}, w_a)
  + \alpha_a \sum_{b=1}^{N} \nabla_\xi \kappa_s(x_b - X_{\mathrm{c}}, w_b) , \\
D_s: \quad x_a &\mapsto x_a + \frac{1}{m w_a} \nabla_v \eta_s\big(p_a / (m w_a), w_a\big) .
\end{aligned}
```

The package implements these stages on ``d \times N`` arrays as [`centroid_kick`](@ref) and
[`velocity_drift`](@ref).

!!! info "Proposition (the kick–drift map)"
    For every fixed parameter vector ``\theta``:

    1. ``R_\theta = D_S \circ K_S \circ \dots \circ D_1 \circ K_1`` is symplectic on
       ``(\mathcal{Z}, \omega)``;
    2. ``R_\theta`` conserves the total canonical momentum ``P = \sum_{a=1}^N p_a`` exactly;
    3. in velocity coordinates, the centroid correction adds the uniform Galilean boost

       ```math
       b_s = \frac{1}{m w_{\mathrm{tot}}} \sum_{b=1}^{N} \nabla_\xi \kappa_s(x_b - X_{\mathrm{c}}, w_b)
       ```

       to every marker velocity;
    4. each pair ``D_s \circ K_s`` is one step of symplectic Euler for the separable Hamiltonian
       ``H^K_s + H^D_s`` (with the artificial time step absorbed into ``\kappa_s`` and ``\eta_s``).

!!! details "Proof"
    (1) Each ``K_s`` and ``D_s`` is the exact time-one flow of a smooth Hamiltonian, hence
    symplectic; symplectomorphisms form a group under composition. (2) Under a rigid translation
    ``x_a \mapsto x_a + \delta`` for all ``a``, the weighted centroid shifts to
    ``X_{\mathrm{c}} + \delta``, leaving ``x_a - X_{\mathrm{c}}`` and hence ``H^K_s`` invariant;
    ``H^D_s`` is independent of ``x``. By Noether's theorem — or directly from
    ``\sum_a \nabla_{x_a} H^K_s = (1 - \sum_a \alpha_a) \sum_b \nabla_\xi \kappa_s = 0`` — total
    momentum ``P`` is conserved exactly. (3) Dividing ``\alpha_a \sum_b \nabla_\xi \kappa_s`` by
    ``m w_a`` yields ``(m w_{\mathrm{tot}})^{-1} \sum_b \nabla_\xi \kappa_s``, independent of
    ``a``. (4) Symplectic Euler on ``H^K_s(x) + H^D_s(p)`` updates ``p`` explicitly from ``x``,
    then updates ``x`` explicitly from the new ``p``, which is ``D_s \circ K_s``.

!!! note "Remark (why the centroid shift is necessary)"
    Removing the weighted mean force at *unshifted* positions,
    ``F_a(x) = \nabla \kappa(x_a, w_a) - \alpha_a \sum_b \nabla \kappa(x_b, w_b)``
    ([`naive_kick`](@ref)), still conserves ``P`` but destroys symplecticity. The shear
    ``(x, p) \mapsto (x, p - F(x))`` has Jacobian
    ``\begin{pmatrix} I & 0 \\ -DF & I \end{pmatrix}``, which is symplectic if and only if ``DF``
    is symmetric. In ``d = 1``,
    ``\partial F_a / \partial x_b = \kappa''(x_a, w_a) \delta_{ab} - \alpha_a \kappa''(x_b, w_b)``,
    so symmetry demands ``\alpha_a \kappa''(x_b, w_b) = \alpha_b \kappa''(x_a, w_a)`` for all
    ``a \neq b``, which fails generically. Shifting the argument by ``X_{\mathrm{c}}(x)`` makes
    ``F = \nabla H^K`` an exact gradient, guaranteeing a symmetric Hessian ``DF = \nabla^2 H^K``.

Quantitative checks of symplecticity, momentum conservation, and the [`naive_kick`](@ref) must-fail
control appear in [Structural statements](@ref projection-checks) and
[Verification](@ref projection-verification).

The kick is of the weight-dependent class analysed in
[weight-dependent Hamiltonians](@ref weight-dependent-hamiltonians), with effective single-particle
Hamiltonian

```math
\Psi^K_s(\xi, w)
= \kappa_s(\xi - X_{\mathrm{c}}, w)
  - \frac{w}{w_{\mathrm{tot}}} \, \xi \cdot \sum_{b=1}^{N} \nabla_\xi \kappa_s(x_b - X_{\mathrm{c}}, w_b) .
```

Its compressibility in ``(x, p)`` is therefore

```math
\{W, \partial_w \Psi^K_s\}
= \{W, \partial_w \kappa_s\}
  + \frac{1}{w_{\mathrm{tot}}} \nabla_p W \cdot \sum_{b=1}^{N} \nabla_\xi \kappa_s(x_b - X_{\mathrm{c}}, w_b) .
```

The second term is the uniform Galilean boost ``b_s``, which translates all velocities equally and
cannot fill holes in ``(x, v)``. Genuine marker compression arises solely from the explicit
``w``-dependence of ``\kappa_s`` and ``\eta_s``.

## [Parametrisation](@id projection-parametrisation)

The generating functions are expanded in tensor-product cubic B-splines:

```math
\kappa_s(\xi, w) = w \sum_{i, l} \lambda^s_{il} \, B_i(\xi) \, C_l(\ln w) , \qquad
\eta_s(v, w) = w \sum_{j, l} \mu^s_{jl} \, \hat{B}_j(v) \, C_l(\ln w) ,
```

where ``\{B_i\}_{i=1}^{n_\xi}`` are periodic cubic B-splines on ``\mathbb{T}^d``,
``\{\hat{B}_j\}_{j=1}^{n_v}`` are clamped cubic B-splines on ``[-V, V]^d``, and
``\{C_l\}_{l=1}^{n_w}`` are cubic B-splines in ``\ell = \ln w`` covering
``[\min_a \ln w_a, \max_a \ln w_a]``. Using ``\ln w`` resolves weights that span several orders of
magnitude between core and tail. The leading factor ``w`` cancels ``1 / w_a`` in the velocity and
position updates:

```math
v_a \mapsto v_a - \frac{1}{m} \sum_{i,l} \lambda^s_{il} \, \nabla B_i(x_a - X_{\mathrm{c}}) \, C_l(\ell_a) + b_s ,
\qquad
x_a \mapsto x_a + \frac{1}{m} \sum_{j,l} \mu^s_{jl} \, \nabla \hat{B}_j(v_a) \, C_l(\ell_a) .
```

Without the factor ``w``, the displacements of tail markers would scale as ``1 / w_a`` and dominate
the least-squares conditioning. Collecting all stage coefficients gives
``\theta = (\lambda^s_{il}, \mu^s_{jl})_{s=1}^S``, with ``\theta = 0`` corresponding to
``R_0 = \mathrm{id}``. Constant modes in ``\xi`` or ``v`` have zero gradient and are damped to zero
by the Tikhonov regularisation in the fit.

### Equal-weight B-spline fallback

When all incoming markers carry identical weights ``w_1 = \dots = w_N = w_0``, the log-weight
interval collapses to a point (``\max \ell_a - \min \ell_a = 0``), which would yield zero knot
spacing and `NaN` spline evaluations. To prevent this degeneracy, [`KickDriftParametrisation`](@ref)
and [`NonSeparableParametrisation`](@ref) construct the log-weight basis on the unit-length
fallback interval ``[\ln w, \ln w + 1]`` whenever ``\max \ell_a = \min \ell_a``. Every marker then
evaluates ``C_l(\ln w)`` at the same left endpoint, so ``\kappa_s(\xi, w_0)`` and
``\eta_s(v, w_0)`` depend only on ``\xi`` and ``v``. Geometrically, the weight-dependent family
reduces cleanly to a weight-independent mean-field Hamiltonian, so every stage acts as one
area-preserving map of ``(x, v)`` (as proved in
[one map for all markers](@ref one-map-for-all-markers)).

In ``d = 1``, [`KickDriftParametrisation`](@ref) defaults to ``n_\xi = 32`` periodic splines in
``\xi``, ``n_v = 40`` splines in ``v``, ``n_w = 16`` splines in ``\ln w``, and ``S = 2`` stages
(``2304`` parameters), together with the two ablation controls (`:control_A`, `:control_B`) used in
[Hole filling](@ref projection-hole-filling); [`kick_drift_map`](@ref) evaluates ``R_\theta``.

## [Compressibility of the stages in ``(x,v)``](@id projection-stage-jacobians)

While the [compressibility bracket](@ref weight-dependent-hamiltonians) governs density evolution in
``(x, p)``, equidistribution is measured in ``(x, v)``. For ``d = 1``, write a kick and a drift in
velocity variables as ``v \mapsto v + \Delta v(x, \ell)`` and ``x \mapsto x + \Delta x(v, \ell)``
with ``\ell_a = \ln W(x_a, v_a)`` sampled from a smooth weight field ``W``.

!!! info "Proposition (stage Jacobians)"
    With the centroid ``X_{\mathrm{c}}`` and Galilean boost ``b_s`` held fixed, a kick and a drift
    act on ``(x, v)`` with exact Jacobian determinants

    ```math
    \det D K = 1 + \partial_\ell \Delta v \, \partial_v \ln W , \qquad
    \det D D = 1 + \partial_\ell \Delta x \, \partial_x \ln W .
    ```

!!! details "Proof"
    The kick leaves ``x`` fixed and updates ``v \mapsto v + \Delta v(x, \ln W(x, v))``, so its
    ``2 \times 2`` Jacobian is lower triangular with diagonal entries ``1`` and
    ``1 + \partial_\ell \Delta v \, \partial_v \ln W``. The drift has an upper-triangular Jacobian
    with diagonal entries ``1 + \partial_\ell \Delta x \, \partial_x \ln W`` and ``1``.

Three structural consequences follow immediately:

1. **No ``\ell``-dependence means no compression.** If ``\partial_\ell \Delta v = 0`` and
   ``\partial_\ell \Delta x = 0``, then ``\det D K = \det D D = 1`` identically: the canonical
   stages are area-preserving in ``(x, v)`` and cannot close a hole.
2. **``\pm v`` coupling of kicks.** Because ``\Delta v(x, \ell)`` does not depend on ``v`` except
   through ``\ell = \ln W(x, v)``, whenever ``W`` is even in ``v`` (such as a Maxwellian),
   ``\partial_v \ln W(x, -v) = -\partial_v \ln W(x, +v)`` while ``\partial_\ell \Delta v(x, \ell)``
   is identical at ``\pm v``. A single kick that compresses markers at ``+v`` therefore expands
   them at ``-v`` by the exact opposite amount.
3. **Drifts compress only along spatial weight gradients.** Whenever ``\partial_x W = 0``,
   ``\det D D = 1`` and drifts cannot compress the marker density locally.

At a hole centred where ``\partial_x W = 0`` and ``W`` is even in ``v``, the infinitesimal
kick–drift compressibility is therefore anti-symmetric between ``+v`` and ``-v``. As analysed in
[Hole filling](@ref projection-hole-filling), this symmetry creates a mirror-symmetric saddle of
the least-squares objective at ``x_h = \pi`` when starting from ``\theta = 0``; breaking the
symmetry (or using [non-separable stages](@ref projection-nonseparable)) allows the composed map to
fill the hole without opening a mirror hole at ``-v``. Numerical checks of
[`kick_drift_jacobian_determinants`](@ref) appear in [Structural statements](@ref projection-checks).

## [The fit](@id projection-fit)

Let ``(x^S_a(\theta), p^S_a(\theta))`` denote the lifted canonical image of marker ``a`` under
``R_\theta``, and let ``K_0 = \sum_{a=1}^N p_a^2 / (2 m w_a)`` and
``K(\theta) = \sum_{a=1}^N (p^S_a(\theta))^2 / (2 m w^*_a)`` be the pre- and post-map kinetic
energies. The parameter vector ``\theta \in \mathbb{R}^{n_\theta}`` minimises the regularised
nonlinear least-squares objective

```math
J(\theta)
= \frac{1}{2} \sum_{a=1}^{N} \left(
    \frac{\lvert x^S_a(\theta) - x^*_a \rvert^2}{\ell_x^2}
    + \frac{\lvert p^S_a(\theta) / (m w^*_a) - v^*_a \rvert^2}{\ell_v^2}
  \right)
  + \frac{\gamma_K}{2} \left( \frac{K(\theta) - K_0}{K_0} \right)^2
  + \frac{\beta}{2} \lVert \theta \rVert_2^2 ,
```

where ``\gamma_K = \texttt{energy\_weight} \ge 0`` (default ``0``, omitting the scalar energy row),
``x^S_a - x^*_a`` is the **plain difference of lifted positions** (positions are lifted onto
``\mathbb{R}^d`` before the flow and before ``R_\theta`` and are never wrapped during the fit), and
``\ell_x``, ``\ell_v`` are the cell widths of `method.projection`:

```math
\ell_x = \frac{L}{n_X} , \qquad \ell_v = \frac{2 V}{n_V - 1} .
```

For the default `HatProjection(32, 33)`, both denominators equal ``32``; for any other hat
grid (such as `HatProjection(16, 17)` in the overview example), [`remap`](@ref) passes the actual
cell widths of `method.projection` to [`fit_remap_parameters`](@ref). Measuring the momentum
residual in velocity units using the target weight ``w^*_a`` (`fit_weights = :target`, the default)
avoids the implicit fold equation while scaling position and velocity errors identically to the hat
mesh.

### Weight-consistent fitting (`fit_weights = :input`)

Because the canonical stages ``R_\theta`` act at the incoming marker weights ``w_a``, their output
momenta scale as ``p^S_a(\theta) = m w_a V^S_a(\theta)``. Under `fit_weights = :target`, dividing
by the target weight ``m w^*_a`` produces the velocity residual
``(w_a / w^*_a) V^S_a(\theta) - v^*_a``. Whenever incoming and target weights differ by orders of
magnitude in the Maxwellian tails (for instance under coarse hat projections or Moser positivity
floors), that ratio demands ``10^3\text{–}10^6\times`` velocity jumps that no smooth cubic B-spline
Hamiltonian can represent, stalling the Gauss–Newton fit near ``F / F_0 \approx 1`` while injecting
large spurious currents into ``p^S``.

Setting `fit_weights = :input` on [`KickDriftRemap`](@ref) or [`NonSeparableRemap`](@ref) replaces
``w^*_a`` by the marker's own incoming weight ``w_a`` in the velocity residual and kinetic-energy
term, fitting ``p^S_a(\theta) / (m w_a) - v^*_a`` in consistent velocity units. This pairs directly
with a trailing [variable-weight cubic B-spline moment squeeze](@ref remap-weighted-moment-squeeze)
(`ParticleRemapping.WeightedMomentSqueeze`), which reconstructs positive phase-space-consistent
weights and exact cubic B-spline moments ``(M^{(0)}, M^{(1)}, M^{(2)})`` at ``(X, V)`` without
altering the fitted velocities.

### Gauss–Newton normal equations, QR step, and Powell's dogleg trust region

Stack the ``2 d N`` dimensionless marker residuals into ``r(\theta) \in \mathbb{R}^{2 d N}`` and
form the augmented residual and Jacobian

```math
\tilde{r}(\theta) = \begin{pmatrix} r(\theta) \\ \sqrt{\beta} \, \theta \end{pmatrix}
\in \mathbb{R}^{2 d N + n_\theta} , \qquad
\tilde{J}(\theta) = \begin{pmatrix} J_r(\theta) \\ \sqrt{\beta} \, I_{n_\theta} \end{pmatrix} ,
```

so that ``J(\theta) = \tfrac{1}{2} \lVert \tilde{r}(\theta) \rVert_2^2`` with gradient
``g(\theta) = \tilde{J}(\theta)^\top \tilde{r}(\theta)`` and Gauss–Newton Hessian approximation
``B(\theta) = \tilde{J}(\theta)^\top \tilde{J}(\theta) = J_r(\theta)^\top J_r(\theta) + \beta I``.
At iterate ``\theta_k``, the Gauss–Newton quadratic model [NocedalWright:2006](@cite) is

```math
m_k(p)
= \frac{1}{2} \lVert \tilde{r}_k + \tilde{J}_k p \rVert_2^2
= J(\theta_k) + g_k^\top p + \frac{1}{2} p^\top B_k p .
```

Because ``\beta > 0``, ``\tilde{J}_k`` has full column rank and ``B_k`` is strictly positive
definite. Rather than forming the normal matrix ``B_k`` explicitly (which squares the condition
number ``\kappa(\tilde{J}_k)``), the unconstrained Gauss–Newton step ``p^{\mathrm{GN}}_k`` solves
the linear least-squares problem ``\min_p \lVert \tilde{J}_k p + \tilde{r}_k \rVert_2`` via thin QR
factorisation ``\tilde{J}_k = Q_k R_k``:

```math
R_k \, p^{\mathrm{GN}}_k = -Q_k^\top \tilde{r}_k .
```

To globalise the step when ``R_\theta`` is strongly nonlinear, `solver = :gauss_newton` uses
`GeometricSolvers`'s `GaussNewton(; globalization = DogLeg())` trust-region method
[NocedalWright:2006](@cite). Within trust-region radius ``\Delta_k > 0``, Powell's dogleg path
connects the origin, the steepest-descent **Cauchy point**

```math
p^{\mathrm{C}}_k = -\frac{\lVert g_k \rVert_2^2}{\lVert \tilde{J}_k g_k \rVert_2^2} \, g_k ,
```

and the full Gauss–Newton step ``p^{\mathrm{GN}}_k``:

```math
p(\tau) =
\begin{cases}
\tau \, p^{\mathrm{C}}_k , & 0 \le \tau \le 1 , \\
p^{\mathrm{C}}_k + (\tau - 1)(p^{\mathrm{GN}}_k - p^{\mathrm{C}}_k) , & 1 \le \tau \le 2 ,
\end{cases}
```

choosing the unique point along ``p(\tau)`` of norm ``\Delta_k`` when
``\lVert p^{\mathrm{GN}}_k \rVert_2 > \Delta_k`` (and taking ``p^{\mathrm{GN}}_k`` otherwise).
The ratio of actual to predicted reduction
``\rho_k = (J(\theta_k) - J(\theta_k + p_k)) / (m_k(0) - m_k(p_k))`` updates ``\Delta_k`` and
accepts or rejects the step.

For both [`KickDriftParametrisation`](@ref) and [`NonSeparableParametrisation`](@ref), `J_r` is
evaluated analytically without automatic differentiation over ``\theta``:

- For [`KickDriftParametrisation`](@ref), the forward sensitivity recursion propagates
  ``\partial X / \partial \theta`` and ``\partial P / \partial \theta`` stage by stage through each
  kick and drift using the first and second cubic B-spline derivatives: across kick ``s``,
  ``\partial_\theta p_a`` accumulates the local spline gradient ``-\partial_\theta (\nabla_\xi \kappa_s)``
  plus the centroid-coupled chain term
  ``-\nabla^2_\xi \kappa_s (\partial_\theta x_a - \sum_b \alpha_b \partial_\theta x_b)`` and its
  weighted ensemble mean; across drift ``s``, ``\partial_\theta x_a`` accumulates
  ``\partial_\theta (\nabla_v \eta_s / m)`` plus ``(\nabla^2_v \eta_s / (m^2 w_a)) \partial_\theta p_a``.
- For [`NonSeparableParametrisation`](@ref), `J_r` comes from the linearised implicit-midpoint step
  equations derived in [Non-separable stages](@ref projection-nonseparable).
- When `energy_weight` ``\gamma_K > 0``, the single scalar kinetic-energy residual row
  ``r_K(\theta) = \sqrt{\gamma_K} (K(\theta) - K_0) / K_0`` appends the exact sensitivity row
  ```math
  \frac{\partial r_K}{\partial \theta}
  = \frac{\sqrt{\gamma_K}}{m K_0} \sum_{a=1}^{N} \frac{p^S_a}{w^*_a} \frac{\partial p^S_a}{\partial \theta}
  ```
  directly from the already computed momentum (or velocity) sensitivities.

By default, [`fit_remap_parameters`](@ref) starts from ``\theta_0 = 0`` with ``\beta = 10^{-3}``,
`energy_weight = 0`, and at most ``40`` iterations; passing a non-negative integer `seed` to
[`KickDriftRemap`](@ref) or [`NonSeparableRemap`](@ref) perturbs the start to
``\theta_0 = 10^{-3} \xi`` with ``\xi \sim \mathcal{N}(0, I)`` from `Xoshiro(seed)` to break
symmetric saddles.

### Adjoint gradient for large parameter counts

Because ``R_\theta = \Phi_{2S} \circ \dots \circ \Phi_1`` is a composition of ``2S`` explicit
stages ``z^{(r)} = \Phi_r(z^{(r-1)}; \theta_r)``, the exact gradient can also be computed without
forming ``J_r`` by the reverse-mode adjoint recursion:

```math
a^{(2S)} = \frac{\partial J}{\partial z^{(2S)}} , \qquad
a^{(r-1)} = (D_z \Phi_r)^\top a^{(r)} , \qquad
\frac{\partial J}{\partial \theta_r} = (\partial_{\theta_r} \Phi_r)^\top a^{(r)} + \beta \, \theta_r .
```

For a kick, ``D_z \Phi_r = \begin{pmatrix} I & 0 \\ -\nabla^2 H^K_s & I \end{pmatrix}``, whose
Hessian is block-diagonal plus a rank-``d`` centroid term, so one forward and one adjoint sweep
costs ``O(N)`` operations independent of ``n_\theta`` — the natural route for ``3\text{D}3\text{V}``
fits ([higher dimensions](@ref projection-cost-3d3v)).

To enforce exact moment conservation alongside velocity-box containment in long-time
self-consistent runs, the fitted canonical map ``R_\theta`` composes with either:

- a trailing [convex KL-entropy gauge projection](@ref remap-moment-project)
  (`ParticleRemapping.GaugeProjectedRemap`), which holds ``(X, P)`` fixed and projects weights onto
  exact linear-hat grid charge and global kinetic energy, backtracking along ``s \cdot \theta``
  (``s = 2^{-k}``) whenever ``K_{\min}(P) \ge 0.98\, K_0`` or projection fails to converge; or
- a trailing [variable-weight cubic B-spline moment squeeze](@ref remap-weighted-moment-squeeze)
  (`ParticleRemapping.WeightedMomentSqueeze`, paired with `fit_weights = :input`), which
  additionally constrains periodic cubic B-spline local current ``M^{(1)}`` and local kinetic
  energy ``M^{(2)}`` so that remap-induced currents cannot excite spurious Langmuir oscillations,
  while preserving exact velocities, positive weights, and open-loop symplecticity.

## [Reweighting](@id projection-final-reweighting)

The final step wraps the lifted positions onto ``[0, L)^d`` and applies the
[gauge step](@ref gauge-step) with target weights ``w^*_a``:

```math
x'_a = x^S_a \bmod L , \qquad p'_a = p^S_a , \qquad w'_a = w^*_a , \qquad
v'_a = \frac{p'_a}{m w'_a} .
```

Because ``(x_a, p_a)`` is held fixed, the gauge step preserves ``\omega`` and total momentum ``P``
exactly for every choice of positive weights ``w^*_a``.

However, holding momentum fixed transfers any relative weight error directly to the velocity. If
``w^*_a = w^{\mathrm{exact}}_a (1 + \varepsilon_a)``, then

```math
v'_a = \frac{p'_a}{m w^{\mathrm{exact}}_a (1 + \varepsilon_a)}
= v^{\mathrm{exact}}_a \left(1 - \frac{\varepsilon_a}{1 + \varepsilon_a}\right) ,
```

carrying relative velocity error ``-\varepsilon_a / (1 + \varepsilon_a)``. Piecewise linear hat
projections suffer large relative errors in the Maxwellian tails ([hole filling](@ref projection-hole-filling)),
motivating both power-law target densities (`target_exponent > 0`) and the
[dynamical low-rank target weights](@ref projection-lowrank) introduced later in this chapter.

## Exercises

1. **Weak-form bias of inconsistent weights.** Suppose markers are distributed with density
   ``g^*(v) = C_a f(v)^a`` for a 1D Maxwellian ``f(v) = (2\pi v_{\mathrm{th}}^2)^{-1/2}
   \exp(-v^2 / (2 v_{\mathrm{th}}^2))`` and ``a \in (0, 1)``. Compute the second moment
   ``\int v^2 w(v) g^*(v) \, \mathrm{d}v / \int w(v) g^*(v) \, \mathrm{d}v`` for (i) consistent
   weights ``w^*(v) \propto f(v) / g^*(v)`` and (ii) naive weights ``w^{\mathrm{naive}}(v) \propto
   f(v)``, verifying the variance ratio ``1 / (1 + a)``.
2. **Symmetry of the centroid-shifted Hessian.** For ``d = 1`` and ``N = 2`` markers with unequal
   weights ``w_1 \neq w_2``, write out the ``2 \times 2`` matrix ``DF`` explicitly for both the
   centroid-shifted kick ``F = \nabla H^K`` and [`naive_kick`](@ref). Show directly that ``DF`` is
   symmetric in the first case and asymmetric in the second whenever ``\kappa''(x_1, w_1) \neq
   \kappa''(x_2, w_2)``.
3. **Neumann ghost-node symmetry.** Show that the five-point matrix ``A`` built by
   [`moser_laplacian`](@ref) is *not* symmetric in the Euclidean inner product because boundary
   rows ``j = 1, n_V`` carry factor ``2 / h_r^2`` on their interior neighbour, whereas multiplying
   each row by the hat quadrature weight ``V_j = \text{\_node\_volume}(hp, j)`` yields a symmetric
   negative-semidefinite matrix ``D_V A`` whose kernel is spanned by the constant vector.
4. **QR versus normal equations.** For an augmented Jacobian ``\tilde{J} = [J_r; \sqrt{\beta} I]``
   with singular values ``\sigma_i`` of ``J_r``, compute the condition number of ``\tilde{J}`` and
   of the normal matrix ``\tilde{J}^\top \tilde{J}`` as a function of ``\beta``. Verify in Julia on
   a rank-deficient ``J_r`` with ``\beta = 10^{-12}`` that QR solves the linearised Gauss–Newton
   step accurately when normal equations lose half their digits.
