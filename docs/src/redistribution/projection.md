# [Positive, moment-compatible spline projection](@id rd-projection)

```@meta
CurrentModule = ParticleRemapping.Redistribution
```

Before moving any marker canonically, we need a smooth, strictly positive approximation ``f_h`` of
the distribution represented by the incoming markers, together with target coordinates
``(\bar{x}_a, \bar{v}_a)`` and target weights ``\bar{w}_a > 0`` whose discrete total mass and
total momentum match the incoming ensemble identically. This page develops the spline basis,
explains why the standard Galerkin ``L^2`` projection fails positivity, derives Marsden's identity
and the Greville abscissae from first principles, and constructs the relative-``L^2`` weighted
Karush–Kuhn–Tucker (KKT) projection.

## The ``L^2`` projection, Greville abscissae, and positivity loss

Let ``\{\Lambda_I(x, v)\}_{I \in \mathcal{I}}`` be a tensor-product B-spline basis of degree
``(k_x, k_v)`` on ``\Omega = \Omega_x \times \Omega_v``, periodic on ``\Omega_x = \mathbb{T}^d``
and defined on an open (clamped) knot vector on ``\Omega_v = [-V_{\max}, V_{\max}]^d`` containing
all marker velocities. Writing ``f_h(x, v) = \sum_{I \in \mathcal{I}} c_I \Lambda_I(x, v)``, the
Galerkin ``L^2`` projection of the Klimontovich distribution ``f_N = \sum_{a=1}^N w_a
\delta_{(x_a, v_a)}`` solves

```math
\sum_{J \in \mathcal{I}} M_{IJ} \, c_J^{L^2} = b_I := \sum_{a=1}^{N} w_a \Lambda_I(x_a, v_a),
\qquad M_{IJ} = \int_\Omega \Lambda_I \Lambda_J \, \mathrm{d}x \, \mathrm{d}v.
```

In the package, [`PhaseSpaceSplines`](@ref) builds the 1D-1V cubic basis (``8 \times 10`` cells on
``[0, 2\pi) \times [-3.5, 3.5]`` by default), [`deposit_phase_space`](@ref) assembles ``b``, and
[`l2_spline_projection`](@ref) solves ``M c^{L^2} = b``.

### Greville abscissae and Marsden's identity

Exact momentum conservation of both the ``L^2`` projection and the KKT projection relies on exact
reproduction of constants and linear polynomials by clamped B-splines
[Marsden:1970, deBoor:2001](@cite). Let ``t_1 \le t_2 \le \dots \le t_{n + k + 1}`` be a 1D open
(clamped) knot vector of degree ``k \ge 1`` on ``[-V_{\max}, V_{\max}]``, where the endpoint knots
have multiplicity ``k + 1`` and ``\{B_{j,k}\}_{j=1}^n`` are the normalised B-splines.
**Marsden's identity** [Marsden:1970](@cite) states that for every ``v \in [-V_{\max}, V_{\max}]``
and every ``y \in \mathbb{R}``,

```math
(v - y)^k = \sum_{j=1}^{n} \psi_{j,k}(y) \, B_{j,k}(v), \qquad
\psi_{j,k}(y) := \prod_{r=1}^{k} (t_{j+r} - y).
```

Expanding both sides in powers of ``y`` (or differentiating ``k`` times and ``k - 1`` times with
respect to ``y``) equates the coefficients of ``y^k`` and ``y^{k-1}``:

1. *Coefficient of ``(-1)^k y^k``:* ``1 = \sum_{j=1}^n B_{j,k}(v)`` (partition of unity).
2. *Coefficient of ``(-1)^{k-1} k y^{k-1}``:*
   ```math
   v = \sum_{j=1}^{n} \xi_j \, B_{j,k}(v), \qquad
   \xi_j := \frac{1}{k} \sum_{r=1}^{k} t_{j+r},
   ```
   where ``\xi_j`` is the ``j``-th **Greville abscissa** [deBoor:2001](@cite).

Taking the tensor product with the periodic spatial B-splines (which satisfy
``\sum_{I_x} B_{I_x}(x) = 1`` on ``\Omega_x``) yields, for every ``(x, v) \in \Omega``,

```math
1 = \sum_{I \in \mathcal{I}} \Lambda_I(x, v), \qquad
v_i = \sum_{I \in \mathcal{I}} \gamma^v_{I, i} \, \Lambda_I(x, v) \quad (i = 1, \dots, d),
```

where ``\gamma^v_{I, i}`` is the Greville abscissa of the ``i``-th velocity factor of multi-index
``I``, independent of ``x``. Consequently, if ``E_{a,I} = \Lambda_I(\bar{x}_a, \bar{v}_a)`` for
targets ``(\bar{x}_a, \bar{v}_a) \in \Omega`` and
``\Gamma = [\mathbf{1}_{\lvert\mathcal{I}\rvert}, \gamma^v_{\cdot,1}, \dots, \gamma^v_{\cdot,d}]
\in \mathbb{R}^{\lvert\mathcal{I}\rvert \times (d+1)}``, then

```math
E \Gamma = [\mathbf{1}_N, \bar{V}]
```

identically on ``\Omega_v = [-V_{\max}, V_{\max}]^d``. Outside ``\Omega_v``, the clamped B-splines
vanish and neither the partition of unity nor Marsden's identity holds.

### [Lemma (continuous moment conservation versus pointwise positivity)](@id rd-l2-lemma)

!!! info "Lemma (continuous moment conservation versus pointwise positivity)"
    Let ``k_v \ge 1`` with an open knot vector on ``\Omega_v = [-V_{\max}, V_{\max}]^d``, and
    assume ``(x_a, v_a) \in \Omega`` for all ``a = 1, \dots, N``. Then the ``L^2`` projection
    conserves the continuous total mass and total momentum:
    ```math
    \int_\Omega f_h^{L^2} \, \mathrm{d}x \, \mathrm{d}v = \sum_{a=1}^{N} w_a, \qquad
    \int_\Omega m v \, f_h^{L^2} \, \mathrm{d}x \, \mathrm{d}v = \sum_{a=1}^{N} p_a.
    ```
    For spline degrees ``\max(k_x, k_v) \ge 1``, however, ``M^{-1}`` has negative off-diagonal
    entries, so ``f_h^{L^2}`` does not preserve positivity and can take negative values in
    depleted regions of phase space.

!!! details "Proof"
    By the partition of unity ``\sum_I \Lambda_I(x, v) = 1`` on ``\Omega``, summing
    ``\sum_J M_{IJ} c_J^{L^2} = b_I`` over ``I`` gives
    ``\int_\Omega f_h^{L^2} \, \mathrm{d}x\,\mathrm{d}v = \sum_a w_a``. By Marsden's identity
    ``v_i = \sum_I \gamma^v_{I,i} \Lambda_I(x, v)`` on ``\Omega``, contracting the Galerkin system
    with ``m \gamma^v_{I,i}`` yields
    ``\int_\Omega m v_i f_h^{L^2} \, \mathrm{d}x\,\mathrm{d}v = \sum_a m w_a v_{a,i} = \sum_a
    p_{a,i}``. On the other hand, ``M`` is strictly banded with positive off-diagonal entries for
    degree ``\ge 1``, so ``M^{-1}`` oscillates in sign away from the diagonal and produces negative
    overshoots in sparse phase-space regions (Control D in [Verification](@ref rd-verification)).

[`spline_moments`](@ref) integrates mass and momentum by Gauss quadrature and reports the minimum
nodal value. On the 16 clustered markers of [`redistribution_example`](@ref):

```@example rd-projection
using ParticleRemapping, CairoMakie
ex = redistribution_example()
mk = ex.markers
x, v, w, m = mk.x, mk.v, mk.w, mk.m
p = momentum(mk)
ps = PhaseSpaceSplines()
c_l2 = l2_spline_projection(ps, x, v, w)
l2 = spline_moments(ps, c_l2; m = m)
(mass_error = l2.mass - sum(w), momentum_error = l2.momentum - sum(p), minimum = l2.minimum)
```

Both moments match to round-off, yet ``\min f_h^{L^2} = -0.1327 < 0`` (and ``-0.0551`` on a
``6 \times 6`` lattice). A negative density cannot define positive marker weights.

## De-clustering relaxation and local sampling volumes

To redistribute clustered markers smoothly without scrambling marker labels, the coordinates
``(x_a, v_a)`` undergo damped repulsive gradient descent on the smoothed particle-count energy

```math
\mathcal{E}_{\mathrm{rep}}(x, v) = \frac{1}{2} \sum_{\substack{a, b = 1 \\ a \ne b}}^{N}
K_\sigma(x_a - x_b, v_a - v_b) + \sum_{a=1}^{N} U_{\mathrm{wall}}(v_a),
```

where ``K_\sigma(\Delta x, \Delta v) = \exp\!\big(-\tfrac{1}{2}(\Delta x / \sigma_x)^2 -
\tfrac{1}{2}(\Delta v / \sigma_v)^2\big)`` uses the periodic displacement
``\Delta x \in [-L/2, L/2)`` with widths ``(\sigma_x, \sigma_v)`` matched to the nominal spacing,
and ``U_{\mathrm{wall}}(v) = \tfrac{k_{\mathrm{wall}}}{2}(\lvert v \rvert - v_{\mathrm{wall}})^2``
for ``\lvert v \rvert > v_{\mathrm{wall}}`` (zero otherwise) softly confines velocities inside
``\Omega_v``.

In [`declustering_relaxation`](@ref), starting from ``(\bar{x}, \bar{v}) = (x, v)``, each iteration
applies ``(\bar{x}, \bar{v}) \leftarrow (\bar{x}, \bar{v}) - \eta \nabla \mathcal{E}_{\mathrm{rep}}``
with default step ``\eta = 0.006``, 10 iterations, ``v_{\mathrm{wall}} = 2.0``, and
``k_{\mathrm{wall}} = 2.5``; [`declustering_energy`](@ref) evaluates ``\mathcal{E}_{\mathrm{rep}}``
and [`kernel_density_cv`](@ref) measures clustering via the coefficient of variation of the
Gaussian kernel density on a ``20 \times 20`` grid. On the 16-marker example, the default
relaxation reduces the kernel-density CV from ``0.2199`` to ``0.1939``.

```@example rd-projection
relaxed = declustering_relaxation(x, v; Lx = ex.Lx, σx = ex.σx, σv = ex.σv)
cv(h) = kernel_density_cv(mod.(h[1], ex.Lx), h[2]; Lx = ex.Lx, σx = ex.σx, σv = ex.σv)
plot_target_relaxation(relaxed.history; Lx = ex.Lx, cv = cv.(relaxed.history))
```

Panel (a) traces the 10-step displacement from the clustered markers (dots) to the relaxed targets
(open circles), and panel (b) tracks the monotone drop in kernel-density CV. The animation below
runs 40 steps of size ``0.02`` to make the repulsive motion clearly visible:

```@example rd-projection
long = declustering_relaxation(x, v; Lx = ex.Lx, σx = ex.σx, σv = ex.σv, step = 0.02,
    iterations = 40)
animate_target_relaxation("redistribution-relaxation.mp4", long.history; Lx = ex.Lx)
nothing # hide
```

```@raw html
<video src="./redistribution-relaxation.mp4" controls loop muted playsinline style="width:100%"></video>
```

Because the relaxed points ``(\bar{x}_a, \bar{v}_a)`` are only approximately uniform, assigning a
constant quadrature volume ``\lvert\Omega\rvert / N`` would bias the local mass wherever density
variations remain. Depositing unit weights at the targets into the positive lumped-mass number
density

```math
n_h(x, v) = \sum_{I \in \mathcal{I}} d_I \Lambda_I(x, v), \qquad
d_I = \max\!\left(\frac{1}{\mu_I} \sum_{a=1}^{N} \Lambda_I(\bar{x}_a, \bar{v}_a),
\; \varepsilon_n\right), \qquad \mu_I = \int_\Omega \Lambda_I \, \mathrm{d}x\,\mathrm{d}v > 0,
```

defines the local importance-sampling volume ``\Delta\bar{\Omega}_a := 1 / n_h(\bar{x}_a,
\bar{v}_a) > 0`` ([`number_density_volumes`](@ref), default ``\varepsilon_n = 10^{-6}``), which
reduces to ``\lvert\Omega\rvert / N`` on a uniform layout.

## Relative-``L^2`` weighted KKT spline projection

Replacing the Galerkin mass matrix ``M`` by its positive row-sum (lumped) diagonal
``\mu_I = \sum_J M_{IJ} = \int_\Omega \Lambda_I \, \mathrm{d}x\,\mathrm{d}v > 0`` produces a
strictly positive prior spline

```math
c^{\mathrm{pos}}_I = \max\!\left(\frac{b_I}{\mu_I}, \, c_{\min}\right) > 0, \qquad
f_h^{\mathrm{pos}}(x, v) = \sum_{I \in \mathcal{I}} c^{\mathrm{pos}}_I \Lambda_I(x, v),
```

computed by [`lumped_spline_projection`](@ref) (default ``c_{\min} = 10^{-4}``). Evaluating
``\bar{w}^{\mathrm{raw}}_a = \Delta\bar{\Omega}_a f_h^{\mathrm{pos}}(\bar{x}_a, \bar{v}_a)``
yields positive weights, but mass lumping, the floor ``c_{\min}``, and finite-sample quadrature at
``(\bar{x}_a, \bar{v}_a)`` break exact discrete mass and momentum conservation.

To restore both discrete moments with minimal relative distortion, we choose the diagonal metric
``W = \operatorname{diag}((c^{\mathrm{pos}})^{-2})`` and minimise the **relative-``L^2``
objective**

```math
\min_{c \in \mathbb{R}^{\lvert\mathcal{I}\rvert}} \;
\frac{1}{2} (c - c^{\mathrm{pos}})^{\mathsf{T}} W (c - c^{\mathrm{pos}})
= \frac{1}{2} \sum_{I \in \mathcal{I}}
\left(\frac{c_I - c^{\mathrm{pos}}_I}{c^{\mathrm{pos}}_I}\right)^2
\qquad \text{subject to } A c = \mu_{\mathrm{mom}}.
```

Forming the Lagrangian
``\mathcal{L}(c, \lambda) = \tfrac{1}{2}(c - c^{\mathrm{pos}})^{\mathsf{T}} W (c - c^{\mathrm{pos}})
+ \lambda^{\mathsf{T}}(A c - \mu_{\mathrm{mom}})`` and setting ``\nabla_c \mathcal{L} = 0`` gives

```math
c^{\mathrm{KKT}} - c^{\mathrm{pos}} = -W^{-1} A^{\mathsf{T}} \lambda, \qquad
\lambda = \big(A W^{-1} A^{\mathsf{T}}\big)^{-1} \big(A c^{\mathrm{pos}} - \mu_{\mathrm{mom}}\big).
```

Componentwise, ``c^{\mathrm{KKT}}_I - c^{\mathrm{pos}}_I = -(c^{\mathrm{pos}}_I)^2
(A^{\mathsf{T}} \lambda)_I``, so the relative perturbation satisfies

```math
\frac{c^{\mathrm{KKT}}_I - c^{\mathrm{pos}}_I}{c^{\mathrm{pos}}_I}
= -c^{\mathrm{pos}}_I \, (A^{\mathsf{T}} \lambda)_I.
```

Unlike an unweighted Euclidean projection (``W = I``), where an ``O(\delta)`` additive correction
can overwhelm a small tail coefficient ``c^{\mathrm{pos}}_I \ll \delta`` and flip its sign, the
relative-``L^2`` weight scales each update by ``(c^{\mathrm{pos}}_I)^2``, concentrating the
correction in high-density cells and protecting positivity in the tails.

### [Proposition (discrete momentum compatibility and weighted KKT projection)](@id rd-kkt-projection)

!!! info "Proposition (discrete momentum compatibility and weighted KKT spline projection)"
    Let ``(x, p) \mapsto (\bar{x}, \bar{p})`` be generated by symplectic Euler or implicit
    midpoint applied to a translation-invariant Hamiltonian ``H_\theta(x, p)``, and assume that
    every target lies inside the spline domain:
    ``(\bar{x}_a, \bar{v}_a) \in \Omega`` with ``\bar{v}_a \in [-V_{\max}, V_{\max}]^d`` for all
    ``a = 1, \dots, N``.

    1. *Necessary compatibility condition.* Every parameter vector ``\theta`` gives
       ``\sum_a \bar{p}_a = \sum_a p_a``. Hence, if
       ``\bar{w}_a = \Delta\bar{\Omega}_a f_h(\bar{x}_a, \bar{v}_a)`` and
       ``\bar{p}_a = m \bar{w}_a \bar{v}_a``, the discrete momentum identity
       ```math
       \sum_{a=1}^{N} \Delta\bar{\Omega}_a f_h(\bar{x}_a, \bar{v}_a) \, m \bar{v}_a
       = \sum_{a=1}^{N} p_a
       ```
       is necessary for a ``\theta`` that generates ``(\bar{x}, \bar{p})`` to exist.
    2. *Degeneracy of uniform velocity shifts.* Attempting to enforce the identity at a fixed
       ``f_h`` (with ``\operatorname{supp} f_h \subset \Omega_x \times \operatorname{int}\Omega_v``)
       and a constant ``\Delta\Omega`` by shifting ``\bar{v}_a \mapsto \bar{v}_a + \delta v`` has a
       nearly singular Jacobian, because the continuous integral of its derivative vanishes by
       integration by parts:
       ```math
       \int_\Omega m \big(f_h(x, v) I_d + v \otimes \nabla_v f_h(x, v)\big)
       \, \mathrm{d}x\,\mathrm{d}v = 0.
       ```
    3. *Weighted KKT spline projection.* Start from the strictly positive lumped-mass
       coefficients ``c^{\mathrm{pos}}_I = \max(b_I / \mu_I, c_{\min}) > 0``, let
       ``E_{a,I} = \Lambda_I(\bar{x}_a, \bar{v}_a)`` be the ``N \times \lvert\mathcal{I}\rvert``
       evaluation matrix on ``\Omega``, and assemble the ``(d + 1) \times \lvert\mathcal{I}\rvert``
       discrete moment matrix
       ```math
       A = \begin{pmatrix} \Delta\bar{\Omega}^{\mathsf{T}} E \\
       m \, (\operatorname{diag}(\Delta\bar{\Omega}) \bar{V})^{\mathsf{T}} E \end{pmatrix},
       \qquad
       \mu_{\mathrm{mom}} = \begin{pmatrix} \sum_a w_a \\ \sum_a p_a \end{pmatrix}
       \in \mathbb{R}^{d+1},
       ```
       where ``\bar{V} \in \mathbb{R}^{N \times d}`` has rows ``\bar{v}_a^{\mathsf{T}}``. If the
       target velocities ``\{\bar{v}_a\} \subset [-V_{\max}, V_{\max}]^d`` span ``\mathbb{R}^d``
       affinely and ``k_v \ge 1``, then ``A`` has full row rank ``d + 1``. With
       ``W = \operatorname{diag}((c^{\mathrm{pos}})^{-2})``, the unique minimiser of
       ``\tfrac{1}{2}(c - c^{\mathrm{pos}})^{\mathsf{T}} W (c - c^{\mathrm{pos}})`` subject to
       ``A c = \mu_{\mathrm{mom}}`` is
       ```math
       c^{\mathrm{KKT}} = c^{\mathrm{pos}} - W^{-1} A^{\mathsf{T}}
       \big(A W^{-1} A^{\mathsf{T}}\big)^{-1} \big(A c^{\mathrm{pos}} - \mu_{\mathrm{mom}}\big),
       ```
       and ``\bar{w}_a := \Delta\bar{\Omega}_a f_h^{\mathrm{KKT}}(\bar{x}_a, \bar{v}_a)`` conserves
       discrete mass ``\sum_a \bar{w}_a = \sum_a w_a`` and discrete momentum
       ``\sum_a m \bar{w}_a \bar{v}_a = \sum_a p_a`` identically, with ``\bar{w}_a > 0`` whenever
       the relative moment discrepancy of ``c^{\mathrm{pos}}`` is small enough that
       ``c^{\mathrm{KKT}} > 0``.

!!! details "Proof"
    (i) Translation invariance gives ``\sum_a \nabla_{x_a} H_\theta = 0``, so
    ``\sum_a (\bar{p}_a - p_a) = -\tau \sum_a \nabla_{x_a} H_\theta = 0`` for both symplectic Euler
    and implicit midpoint. Any target with ``\sum_a \bar{p}_a \ne \sum_a p_a`` therefore lies
    outside the column space of the parameter matrix ``G`` (Control C).

    (ii) Integrating ``v_i \partial_{v_j} f_h`` by parts on ``\Omega_v`` with vanishing boundary
    values gives ``-\delta_{ij} \int_{\Omega_v} f_h \, \mathrm{d}v``, cancelling
    ``\delta_{ij} \int_{\Omega_v} f_h \, \mathrm{d}v``.

    (iii) Because ``(\bar{x}_a, \bar{v}_a) \in \Omega`` for every ``a``, the partition of unity and
    Marsden's identity give ``E \Gamma = [\mathbf{1}_N, \bar{V}]``, where the columns of ``\Gamma``
    are ``\mathbf{1}_{\lvert\mathcal{I}\rvert}`` and the velocity Greville abscissae
    ``\gamma^v_{\cdot,1}, \dots, \gamma^v_{\cdot,d}``. Hence
    ```math
    A \Gamma = \begin{pmatrix} 1 & 0 \\ 0 & m I_d \end{pmatrix}
    \begin{pmatrix} \mathbf{1}_N^{\mathsf{T}} \\ \bar{V}^{\mathsf{T}} \end{pmatrix}
    \operatorname{diag}(\Delta\bar{\Omega})
    \begin{pmatrix} \mathbf{1}_N & \bar{V} \end{pmatrix},
    ```
    which is congruent to the weighted empirical Gram matrix of ``(1, \bar{v}_a)`` and strictly
    nonsingular whenever ``\Delta\bar{\Omega}_a > 0`` and ``\{\bar{v}_a\}`` span ``\mathbb{R}^d``
    affinely. Therefore ``\operatorname{rank} A = d + 1``, ``A W^{-1} A^{\mathsf{T}}`` is symmetric
    positive definite, and ``c^{\mathrm{KKT}}`` is the unique KKT solution.

### Worked example: two-marker Marsden identity and KKT weight projection

Consider ``N = 2`` markers of mass ``m = 1`` on ``\Omega = [0, 2\pi) \times [-2, 2]`` with
cubic spline basis `PhaseSpaceSplines(; Lx = 2π, Vmax = 2.0, nx = 4, nv = 4, degree = 3)`. The
clamped velocity knot vector ``(-2, -2, -2, -2, -1, 0, 1, 2, 2, 2, 2)`` has seven Greville
abscissae ``\xi = (-2, -\tfrac{5}{3}, -1, 0, 1, \tfrac{5}{3}, 2)``, which reproduce every
``v \in [-2, 2]`` identically by Marsden's identity.

Take incoming markers ``(x_1, v_1, w_1) = (1.0, -0.5, 0.4)`` and
``(x_2, v_2, w_2) = (4.0, 1.0, 0.6)``, whose exact discrete moments are

```math
M_{\mathrm{tot}} = 0.4 + 0.6 = 1.0, \qquad
P_{\mathrm{tot}} = 0.4(-0.5) + 0.6(1.0) = 0.4.
```

Suppose relaxation moves them to targets ``(\bar{x}_1, \bar{v}_1) = (1.5, -0.8)`` and
``(\bar{x}_2, \bar{v}_2) = (4.5, 0.8)`` inside ``\Omega``. Because ``\bar{v}_1 \ne \bar{v}_2``,
the two conservation equations ``\bar{w}_1 + \bar{w}_2 = 1.0`` and
``-0.8\bar{w}_1 + 0.8\bar{w}_2 = 0.4`` determine the target weights uniquely by hand:
``\bar{w}_2 - \bar{w}_1 = 0.5``, hence ``(\bar{w}_1, \bar{w}_2) = (0.25, 0.75)``. By contrast,
evaluating the raw lumped prior yields ``\bar{w}^{\mathrm{raw}} \approx (0.3255, 0.5371)`` with
momentum ``0.1693 \ne 0.4`` (Control C).

```@example rd-projection
ps2 = PhaseSpaceSplines(; Lx = 2π, Vmax = 2.0, nx = 4, nv = 4, degree = 3)
ξ = [-2.0, -5 / 3, -1.0, 0.0, 1.0, 5 / 3, 2.0]
γv = vec([ξ[j] for _ in 1:4, j in 1:7])
v_test = [-1.7, -0.8, 0.0, 0.8, 1.9]
E_test = spline_evaluation_matrix(ps2, fill(1.0, length(v_test)), v_test)
marsden_err = maximum(abs, E_test * γv .- v_test)

x2, v2, w2 = [1.0, 4.0], [-0.5, 1.0], [0.4, 0.6]
x2_bar, v2_bar = [1.5, 4.5], [-0.8, 0.8]
c_pos2 = lumped_spline_projection(ps2, x2, v2, w2)
ΔΩ2 = number_density_volumes(ps2, x2_bar, v2_bar)
kkt2 = kkt_redistribution_weights(ps2, c_pos2, x2_bar, v2_bar, ΔΩ2, sum(w2), sum(w2 .* v2))
(marsden_err = marsden_err, raw_weights = round.(kkt2.raw_weights; digits = 4),
 raw_momentum = round(sum(kkt2.raw_weights .* v2_bar); digits = 4),
 kkt_weights = kkt2.weights,
 kkt_momentum_err = sum(kkt2.weights .* v2_bar) - sum(w2 .* v2))
```

## Application to the 16-marker verification example

[`kkt_redistribution_weights`](@ref) combines [`lumped_spline_projection`](@ref),
[`number_density_volumes`](@ref), [`spline_evaluation_matrix`](@ref),
[`kkt_moment_matrix`](@ref), and [`kkt_spline_projection`](@ref):

```@example rd-projection
x̄, v̄ = relaxed.x, relaxed.v
ΔΩ = number_density_volumes(ps, x̄, v̄)
c_pos = lumped_spline_projection(ps, x, v, w)
kkt = kkt_redistribution_weights(ps, c_pos, x̄, v̄, ΔΩ, sum(w), sum(p); m = m)
w̄ = kkt.weights
(min_weight = minimum(w̄), mass_error = sum(w̄) - sum(w),
 momentum_error = sum(w̄ .* m .* v̄) - sum(p),
 raw_momentum_defect = sum(kkt.raw_weights .* m .* v̄) - sum(p))
```

On the 16 clustered markers, the KKT projection achieves ``\min \bar{w}_a = 0.01975`` with mass
and momentum errors at round-off (``1.1 \cdot 10^{-16}`` and ``5.6 \cdot 10^{-17}``), while the
raw lumped prior leaves a momentum defect of ``0.01417`` (Control C). See
[Verification: spline-projection redistribution](@ref rd-verification) for full comparison tables
across relaxation settings.

```@example rd-projection
plot_spline_projections(phase_space_spline_grid(ps, c_l2),
    phase_space_spline_grid(ps, kkt.coefficients); markers = mk, targets = (x̄, v̄))
```

Panel (a) displays the ``L^2`` projection with its zero contour and negative blue undershoots
(Control D), panel (b) displays the positive KKT spline on the same signed colour scale, and
panel (c) compares ``\min_x f_h(x, v)`` across ``v``.

## Exercises

1. **Quadratic reproduction and kinetic energy.** Differentiate Marsden's identity ``k - 2`` times
   with respect to ``y`` and evaluate at ``y = 0`` (equivalently, equate the coefficients of
   ``y^{k-2}``) for a clamped B-spline basis of degree ``k \ge 2`` to derive the coefficients
   ``\eta_j = \binom{k}{2}^{-1} \sum_{1 \le r < s \le k} t_{j+r} t_{j+s}`` such that
   ``v^2 = \sum_j \eta_j B_{j,k}(v)``. Conclude that the Galerkin ``L^2`` projection also conserves
   continuous kinetic energy ``\int \tfrac{m}{2} v^2 f_h^{L^2}`` for ``k_v \ge 2``, and write down
   the additional row of ``A`` required to enforce discrete kinetic energy conservation in the KKT
   projection.
2. **Relative-``L^2`` versus Euclidean metric.** Using the 16-marker example above, replace
   ``W = \operatorname{diag}((c^{\mathrm{pos}})^{-2})`` with ``W = I`` in the KKT formula
   ``c^{\mathrm{KKT}} = c^{\mathrm{pos}} - W^{-1} A^{\mathsf{T}} (A W^{-1} A^{\mathsf{T}})^{-1}
   (A c^{\mathrm{pos}} - \mu_{\mathrm{mom}})``. Compare ``\min_I c^{\mathrm{KKT}}_I`` and
   explain why tail coefficients are far more likely to turn negative under ``W = I``.
3. **Rank deficiency of ``A``.** Suppose all ``N`` target velocities lie on a single hyperplane
   ``u^{\mathsf{T}} \bar{v}_a = \alpha`` with ``u \ne 0`` in ``\mathbb{R}^d`` (for ``d = 1``, all
   ``\bar{v}_a`` equal). Verify that the empirical Gram matrix ``A \Gamma`` in the proof of
   [Proposition](@ref rd-kkt-projection) is rank-deficient (``\operatorname{rank}(A \Gamma) \le d``),
   and apply the left null vector ``(m \alpha, -u^{\mathsf{T}})`` directly to ``A`` (showing
   ``(m \alpha, -u^{\mathsf{T}}) A = 0``) to conclude ``\operatorname{rank} A \le d`` and identify
   the linear combination of mass and momentum constraints that becomes inconsistent when
   ``u^{\mathsf{T}} \sum_a p_a \ne m \alpha \sum_a w_a``.
