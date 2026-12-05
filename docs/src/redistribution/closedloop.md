# [Closed loops](@id rd-closed-loop)

```@meta
CurrentModule = ParticleRemapping.Redistribution
```

Once ``\theta^*`` is computed from the incoming ensemble ``z = (x, p)``, the open-loop map
``z' \mapsto \Psi_\tau^{\theta^*}(z')`` with ``\theta^*`` frozen is exact symplectic by
[Proposition (linear parameter solver)](@ref rd-linear-parameter-solver). In a simulation, however,
``\theta = \Theta(z)`` depends on the state ``z`` being remapped, yielding the **closed-loop map**
``\Phi(z) := \Psi_\tau^{\Theta(z)}(z)``. By the [closed-loop identity](@ref closed-loop-identity),
defining ``g_k(z) := \tfrac{\partial H}{\partial \theta_k}(z_{\mathrm{stage}}(z); \Theta(z))`` at
the stage point of either implicit midpoint or symplectic Euler gives

```math
(D\Phi)^{\mathsf{T}} \mathbb{J} (D\Phi) - \mathbb{J}
= -\tau \Big((Dg)^{\mathsf{T}} (D\Theta) - (D\Theta)^{\mathsf{T}} (Dg)\Big).
```

Two consequences follow immediately. First, any rule that resets positions onto a state-independent
grid (implemented as [`fixed_grid_closed_loop`](@ref)) has vanishing position rows in ``D\Phi``,
so ``(D\Phi)^{\mathsf{T}} \mathbb{J} (D\Phi) = 0`` and the map is never symplectic. Second, the
closed loop *is* exact symplectic whenever ``\Theta(z)`` satisfies the
[variational closure](@ref variational-closure)
``\partial_\theta H(z_{\mathrm{stage}}; \theta) = \partial_\theta \mathcal{V}(\theta)`` for some
smooth potential ``\mathcal{V}(\theta)``, because ``Dg = \nabla^2 \mathcal{V}(\Theta)\, D\Theta``
makes ``(Dg)^{\mathsf{T}} D\Theta`` symmetric so the right-hand side vanishes identically.

In this chapter, [`closed_loop_defect`](@ref) evaluates both sides of the identity from
``(D\Phi, D\Theta, Dg)``, while [`implicit_step_jacobian`](@ref) differentiates the implicit step
equations exactly without finite-difference round-off.

## Repulsive cotangent-lift modes and Fourier-moment gradients

To construct a genuinely closed-loop symplectic de-clustering step, we need a translation-invariant
generator that spreads spatial clusters while conserving total momentum ``P``.

### [Remark (spatial de-clustering by closed-loop cotangent lifts)](@id rd-cotangent-lift)

!!! note "Remark (spatial de-clustering by closed-loop cotangent lifts)"
    An autonomous potential Hamiltonian
    ``H_{\mathrm{eff}}(z) = \operatorname{stat}_\theta [H(z; \theta) - \mathcal{V}(\theta)]``
    conserves ``H_{\mathrm{eff}}`` along its flow (``\{H_{\mathrm{eff}}, H_{\mathrm{eff}}\} = 0``),
    so pure functions of ``x`` alone cannot drive gradient descent in ``x``. To spread spatial
    clusters while satisfying the variational closure, couple ``\theta`` to translation-invariant
    cotangent-lift generators built from even repulsive pairwise kernels ``\psi_k(\Delta q)``:
    ```math
    H_{\mathrm{var}}(q, p; \theta) = -\frac{1}{N} \sum_{k=1}^{M} \theta_k \sum_{a,b=1}^{N}
    (p_a - p_b) \cdot \nabla\psi_k(q_a - q_b), \qquad
    \mathcal{V}(\theta) = \frac{\kappa}{2} \lVert \theta - \theta_0 \rVert_2^2,
    ```
    with ``\theta_{0,k} > 0`` and ``\kappa > 0``. At leading order,
    ``\dot{q}_a \approx -\tfrac{2}{N} \sum_{k,b} \theta_{0,k} \nabla\psi_k(q_a - q_b)`` drives a
    repulsive gradient flow on ``q``, while the conjugate update
    ``\dot{p}_a = -\nabla_{q_a} H_{\mathrm{var}}`` and the stationarity closure
    ``\theta_k = \theta_{0,k} + \kappa^{-1} \partial_{\theta_k} H_{\mathrm{var}}(z_{\mathrm{stage}})``
    preserve both ``\sum_a p_a`` and exact closed-loop symplecticity ``\Phi^*\omega = \omega``.
    By contrast, contracting an open ``2 N d``-dimensional neighbourhood of ``(x, v)`` states
    towards a lower-dimensional manifold of uniform layouts alters ``(x, p)``-volume once
    ``\bar{w}_a`` is determined from ``(\bar{x}_a, \bar{v}_a)``, so full ``(x, v)`` target matching
    necessarily operates in the open-loop sense of
    [Proposition](@ref rd-linear-parameter-solver).

### First-principles derivation of the repulsive sign and exact gradients

Take the 1D periodic Fourier kernels ``\psi_k(\Delta q) = k^{-1}\cos(k \Delta q)`` for wavenumbers
``k = 1, \dots, M``. Each ``\psi_k`` is **even** and attains a local maximum at ``\Delta q = 0``
(repulsive pairwise potential), so its spatial derivative is **odd**:

```math
\nabla\psi_k(\Delta q) = -\sin(k \Delta q), \qquad
-\nabla\psi_k(\Delta q) = +\sin(k \Delta q).
```

Substituting ``-\nabla\psi_k(q_a - q_b) = +\sin(k(q_a - q_b))`` into ``H_{\mathrm{var}}(q, p;
\theta) = \sum_{k=1}^M \theta_k \Psi_k(q, p)`` yields the repulsive ``+`` sign implemented in
[`cotangent_lift_modes`](@ref):

```math
\Psi_k(q, p) = +\frac{1}{N} \sum_{a,b=1}^{N} (p_a - p_b) \sin\!\big(k(q_a - q_b)\big).
```

Differentiating ``\Psi_k`` with respect to ``q_a`` and ``p_a`` collects the two appearances of
index ``a`` (as first index ``(a, b)`` and as second index ``(c, a)``):

```math
\begin{aligned}
\nabla_{q_a} \Psi_k(q, p)
&= \frac{1}{N} \sum_{b=1}^{N} (p_a - p_b) \, k\cos\!\big(k(q_a - q_b)\big)
 + \frac{1}{N} \sum_{c=1}^{N} (p_c - p_a)\big(-k\cos(k(q_c - q_a))\big) \\
&= \frac{2 k}{N} \sum_{b=1}^{N} (p_a - p_b) \cos\!\big(k(q_a - q_b)\big), \\
\nabla_{p_a} \Psi_k(q, p)
&= \frac{1}{N} \sum_{b=1}^{N} \sin\!\big(k(q_a - q_b)\big)
 - \frac{1}{N} \sum_{c=1}^{N} \sin\!\big(k(q_c - q_a)\big) \\
&= \frac{2}{N} \sum_{b=1}^{N} \sin\!\big(k(q_a - q_b)\big),
\end{aligned}
```

where the second equality in each line uses evenness of ``\cos`` and oddness of ``\sin``.
Two exact conservation laws follow immediately from the parity of the kernel gradient:

1. **Exact momentum conservation:** in ``\nabla_{q_a} \Psi_k``, the factor ``(p_a - p_b)`` is
   antisymmetric under ``a \leftrightarrow b`` while ``\cos(k(q_a - q_b))`` is symmetric, so
   ```math
   \sum_{a=1}^{N} \nabla_{q_a} \Psi_k(q, p) = 0.
   ```
2. **Zero net centre-of-mass drift and repulsion:** because ``\sin(k(q_a - q_b))`` is odd
   (antisymmetric under ``a \leftrightarrow b``),
   ```math
   \sum_{a=1}^{N} \nabla_{p_a} \Psi_k(q, p) = 0,
   ```
   and for two nearby markers with ``0 < q_2 - q_1 < \pi / k``, ``\nabla_{p_1}\Psi_k < 0`` and
   ``\nabla_{p_2}\Psi_k > 0``: when ``\theta_k > 0``, ``\dot{q}_a = \theta_k \nabla_{p_a}\Psi_k``
   pushes the pair apart.

With the stationarity closure ``\theta = \theta_0 + \kappa^{-1} \Psi(z_{1/2})``, the closed-loop
implicit midpoint step coincides with the implicit midpoint step of the autonomous effective
Hamiltonian

```math
H_{\mathrm{eff}}(z) = \theta_0 \cdot \Psi(z) + \frac{1}{2\kappa} \lVert \Psi(z) \rVert_2^2,
```

since ``\nabla_z H_{\mathrm{eff}}(z) = \sum_{k=1}^M \big(\theta_{0,k} + \kappa^{-1}\Psi_k(z)\big)
\nabla_z \Psi_k(z)``, confirming directly why the closed-loop map is exact symplectic.

### Worked example: two-marker variational repulsion

Take ``N = 2`` nearby markers at ``q = (0.5, 0.9)`` (initial separation ``q_2 - q_1 = 0.4``) with
momenta ``p = (0.2, -0.1)``, single mode ``M = 1``, ``\theta_0 = (0.1,)``, and ``\kappa = 2.0``.
Substituting into the formulas above by hand gives:

- ``\Psi_1(q, p) = (p_1 - p_2)\sin(q_1 - q_2) = 0.3\sin(-0.4) \approx -0.116826``,
- ``\nabla_q \Psi_1 = (0.3\cos(-0.4), \; -0.3\cos(-0.4)) \approx (+0.276318, \; -0.276318)``
  (sums to ``0``),
- ``\nabla_p \Psi_1 = (\sin(-0.4), \; \sin(0.4)) \approx (-0.389418, \; +0.389418)`` (sums to ``0``,
  pushing marker 1 left and marker 2 right).

Solving the variational closed-loop step with [`variational_closed_loop`](@ref) increases the
separation from ``0.4000`` to ``0.4336``, conserves ``p_1 + p_2 = 0.1`` to round-off, and keeps
the closed-loop symplecticity defect at round-off (``\sim 10^{-16}``) even though
``\lVert D\Theta \rVert \approx 0.3366 > 0``:

```@example rd-closed-loop
using ParticleRemapping, CairoMakie, LinearAlgebra
q2, p2 = [0.5, 0.9], [0.2, -0.1]
vals2, dq2, dp2 = cotangent_lift_modes(q2, p2, 1)
vl2 = variational_closed_loop(vcat(q2, p2); θ0 = [0.1], κ = 2.0)
DΦ2, DΘ2 = vl2.jacobians
J2 = canonical_J(2)
(Psi1 = round(vals2[1]; digits = 6),
 dq = round.(vec(dq2); digits = 6),
 dp = round.(vec(dp2); digits = 6),
 separation_before = q2[2] - q2[1],
 separation_after = round(vl2.z[2] - vl2.z[1]; digits = 4),
 momentum_err = sum(vl2.z[3:4]) - sum(p2),
 norm_DΘ = round(norm(DΘ2); digits = 4),
 closed_loop_defect = norm(transpose(DΦ2) * J2 * DΦ2 - J2))
```

## Comparing non-variational target matching and variational closure

The four-marker reference [`closed_loop_example`](@ref) uses
``z = (0.5, 0.9, 2.8, 4.7, 0.04, -0.06, 0.03, -0.01)`` with a quartic pairwise spline Hamiltonian
(``p_{\mathrm{scale}} = 0.25``, ``5 \times 4`` cells; periodic degree-4 B-splines require at least
5 cells) to contrast two closed loops:

1. **Control E — target matching** ([`target_matching_closed_loop`](@ref)): targets repel in space
   via ``\bar{x}_a = x_a + 0.04 \sum_{b \ne a} \Delta_{ab} e^{-\Delta_{ab}^2 / 2}`` at fixed
   ``\bar{p} = p``, and ``\Theta(z)`` solves the Tikhonov-regularised (``\lambda = 10^{-2}``)
   implicit midpoint system ([`target_matching_parameters`](@ref)).
2. **Variational closure** ([`variational_closed_loop`](@ref)): one implicit midpoint step of
   ``H_{\mathrm{var}}`` with ``M = 3`` even repulsive modes ``\psi_k(\Delta q) = k^{-1}\cos(k\Delta q)``,
   ``\theta_0 = (0.06, 0.03, 0.015)``, and ``\kappa = 2``, solved jointly with
   ``\theta = \theta_0 + \kappa^{-1}\Psi(z_{1/2})``.

Both functions compute exact Jacobians by implicit differentiation ([`implicit_step_jacobian`](@ref)):

```@example rd-closed-loop
ex = closed_loop_example()
cl = target_matching_closed_loop(ex.H, ex.z)
lhs, rhs = closed_loop_defect(cl.jacobians...)
vl = variational_closed_loop(ex.z)
DΦ, DΘ = vl.jacobians
J = canonical_J(4)
(control_E_defect = norm(lhs), identity_error = norm(lhs - rhs) / norm(lhs),
 variational_defect = norm(transpose(DΦ) * J * DΦ - J), parameter_jacobian = norm(DΘ))
```

```@example rd-closed-loop
plot_closed_loop_defect(lhs, rhs; variational = transpose(DΦ) * J * DΦ - J)
```

Control E produces a large closed-loop defect (``0.396``) that matches the closed-loop identity to
``3.6 \cdot 10^{-15}`` relative (panels a, b, d). The variational closure achieves a closed-loop
defect of ``6.4 \cdot 10^{-16}`` while ``\lVert D\Theta \rVert = 1.01`` (panel c). Finite-difference
checks and symplectic Euler Control E results are tabulated in
[Verification: spline-projection redistribution](@ref rd-verification).

## Exercises

1. **Odd versus even kernels in cotangent lifts.** Suppose ``\psi_k(\Delta q)`` were chosen as an
   *odd* kernel ``\sin(k\Delta q)`` rather than an even kernel ``k^{-1}\cos(k\Delta q)``. Compute
   ``\Psi_k(q, p) = -\tfrac{1}{N}\sum_{a,b} (p_a - p_b)\nabla\psi_k(q_a - q_b)`` and show why
   the resulting expression vanishes identically (or, if paired with ``p_a + p_b``, breaks centre-of-mass
   invariance).
2. **Exactness of the closed-loop identity under symplectic Euler.** Repeat the Control E check on
   [`closed_loop_example`](@ref) with `scheme = SymplecticEulerStep()`. Verify that the closed-loop
   defect stays ``O(0.4)`` and that ``(D\Phi)^{\mathsf{T}} \mathbb{J} (D\Phi) - \mathbb{J}`` still
   matches ``-\tau\big((Dg)^{\mathsf{T}} D\Theta - (D\Theta)^{\mathsf{T}} Dg\big)`` to machine
   precision.
3. **Limiting behaviour of ``\kappa`` in the variational closure.** In
   ``H_{\mathrm{eff}}(z) = \theta_0 \cdot \Psi(z) + \lVert\Psi(z)\rVert_2^2 / (2\kappa)``,
   analyse the two limits ``\kappa \to \infty`` and ``\kappa \to 0^+``. Show that as
   ``\kappa \to \infty``, ``D\Theta \to 0`` and the closed-loop map reduces to the open-loop flow
   at frozen ``\theta_0``.
