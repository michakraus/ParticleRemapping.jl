# [Translation- and permutation-invariant ensemble Hamiltonians](@id rd-hamiltonians)

```@meta
CurrentModule = ParticleRemapping.Redistribution
```

Given momentum-compatible targets ``(\bar{x}, \bar{p})``, we seek a smooth ensemble Hamiltonian
``H_\theta(x, p)`` whose symplectic flow conserves total momentum ``P = \sum_a p_a`` identically
and treats all markers symmetrically. This page first proves why uncoupled Hamiltonians and
ad-hoc mean-force subtraction fail, then constructs three invariant linear families — pairwise
periodic B-splines, collective ``O(N)`` Fourier-moment Hamiltonians, and centroid-frame
Hamiltonians on ``\mathbb{R}^d`` — and clarifies how their mean-field structure interacts with
Liouville hole persistence.

## Failure of single-particle Hamiltonians and ad-hoc force projection

Recall from [uncoupled maps](@ref uncoupled-maps) and
[one map for all markers](@ref one-map-for-all-markers) that even symmetric pairwise Hamiltonians
are **mean-field Hamiltonians**: at fixed parameters ``\theta``, every marker evolves under the
same frozen single-marker Hamiltonian determined by the empirical stage measure, so Liouville hole
persistence still holds in canonical coordinates ``(x, p)``. Why, then, do we abandon uncoupled
Hamiltonians ``\sum_a h(x_a, p_a)`` in favour of pairwise coupling? Because uncoupled
Hamiltonians suffer from **translation-invariant decoupling**: as part (i) of the lemma below
proves, imposing translation invariance on an uncoupled sum forces ``\nabla_x h \equiv 0``, so
no individual momentum ``p_a`` can change at all. Pairwise coupling through relative positions
``x_a - x_b`` breaks this decoupling while conserving ``P``, whereas hole filling in ``(x, v)``
comes from combining the canonical step with the non-uniform KKT spline weight step (the
[gauge step](@ref gauge-step)) and phase-space stretching.

### [Lemma (obstructions for uncoupled Hamiltonians and mean-force subtraction)](@id rd-obstructions)

!!! info "Lemma (obstructions for uncoupled Hamiltonians and mean-force subtraction)"
    Let ``N \ge 2``.

    1. Let ``H(x, p) = \sum_{a=1}^{N} h(x_a, p_a)`` be an uncoupled sum of ``C^1``
       single-particle Hamiltonians. Then ``H(x_1 + \xi, \dots, x_{N} + \xi, p) = H(x, p)``
       for all ``(x, p)`` and all ``\xi \in \mathbb{R}^d`` if and only if ``\nabla_x h \equiv 0``,
       in which case ``\dot{p}_a = 0`` for every marker.
    2. Let ``h \in C^2(\Omega_x \times \mathbb{R}^d)`` satisfy ``\nabla_p \nabla_x h(x_0, p_0) \ne 0``
       at some point ``(x_0, p_0)``. Then the zero-mean-force vector field
       ```math
       \dot{x}_a = \nabla_p h(x_a, p_a), \qquad
       \dot{p}_a = -\nabla_x h(x_a, p_a) + \frac{1}{N} \sum_{c=1}^{N} \nabla_x h(x_c, p_c)
       ```
       conserves ``\sum_a p_a``, but ``\mathcal{L}_X \omega \ne 0``: it is neither Hamiltonian
       nor symplectic.

!!! details "Proof"
    (i) Differentiating ``H(x_1 + \xi, \dots, x_N + \xi, p) = H(x, p)`` at ``\xi = 0`` yields
    ``\sum_a \nabla_x h(x_a, p_a) = 0`` for all ``(x, p)``. Evaluating at ``(x_a, p_a) = (y, u)``
    for every ``a`` gives ``N \nabla_x h(y, u) = 0``, so ``\nabla_x h \equiv 0`` (Control A).

    (ii) A vector field ``(\dot{x}, \dot{p})`` on ``\mathbb{R}^{2 N d}`` satisfies
    ``\mathcal{L}_X \omega = 0`` only if
    ``\partial \dot{x}_b / \partial x_a = -(\partial \dot{p}_a / \partial p_b)^{\mathsf{T}}`` for
    all ``a, b``. For ``a \ne b``, the modified field has ``\partial \dot{x}_b / \partial x_a = 0``
    whereas ``-\partial \dot{p}_a / \partial p_b = -\tfrac{1}{N} \nabla_p \nabla_x h(x_b, p_b)^{\mathsf{T}}
    \ne 0`` at ``(x_b, p_b) = (x_0, p_0)`` (Control B).

Two negative controls on the packed 16-marker state ``z = (x, p)`` illustrate both obstructions:
[`uncoupled_control_step`](@ref) (Control A) violates momentum conservation (by ``0.157``), while
[`mean_force_control_step`](@ref) (Control B) conserves momentum but has symplecticity defect
``0.0914``:

```@example rd-hamiltonians
using ParticleRemapping, CairoMakie, ForwardDiff, LinearAlgebra
ex = redistribution_example()
q, p = canonical(ex.markers)
N = length(q)
res_ref = remap(SplineRedistribution(), ex.markers)
p_scale = res_ref.info.p_scale
z = vcat(q, p)
D = ForwardDiff.jacobian(y -> mean_force_control_step(y, p_scale), z)
J = canonical_J(N)
(control_A_momentum_change = sum(uncoupled_control_step(z, p_scale)[(N + 1):end]) - sum(p),
 control_B_momentum_change = sum(mean_force_control_step(z, p_scale)[(N + 1):end]) - sum(p),
 control_B_symplecticity_defect = norm(transpose(D) * J * D - J))
```

## Pairwise and collective symmetric Hamiltonians

To conserve total momentum while exchanging individual momenta, ``H_\theta`` must couple markers
through relative positions ``x_a - x_b`` symmetrically across labels. Because total weight
``\sum_a w_a = \mathcal{M}`` is independent of ``N``, individual momenta scale as
``p_a = O(N^{-1})`` while positions stay ``O(1)``. To keep all basis values and derivatives
dimensionless and of order unity, we normalise the momentum argument by

```math
p_{\mathrm{scale}} = p_{\mathrm{scale,factor}} \max_{1 \le a \le N}
\max(\lvert p_a \rvert, \lvert \bar{p}_a \rvert),
```

with default ``p_{\mathrm{scale,factor}} = 2.5`` ([`SplineRedistribution`](@ref)). The factor
``2.5`` leaves ample safety margin inside the clamped momentum spline box
``[-p_{\mathrm{scale}}, p_{\mathrm{scale}}]^{N d}`` for intermediate stage points and Newton
iterates.

### [Proposition (symmetric pairwise and collective Hamiltonians)](@id rd-symmetric-hamiltonians)

!!! info "Proposition (symmetric pairwise and collective Hamiltonians)"
    Let ``\{\chi_r : [-1, 1]^d \to \mathbb{R}\}_{r=1}^{M_p}`` be a smooth tensor-product B-spline
    basis in the scaled momentum ``\hat{p} = p / p_{\mathrm{scale}} \in [-1, 1]^d``, and
    ``\{\phi_m : \Omega_x \to \mathbb{R}\}_{m=1}^{M_x}`` a smooth periodic basis on
    ``\Omega_x = \mathbb{T}^d`` (such as periodic B-splines). On the bounded momentum-box domain
    ``(\mathbb{T}^d)^N \times [-p_{\mathrm{scale}}, p_{\mathrm{scale}}]^{N d}``, define the
    linearly parametrised ensemble Hamiltonian
    ```math
    \begin{aligned}
    H_\theta(x, p) ={}& p_{\mathrm{scale}} \sum_{a=1}^{N} \sum_{r=1}^{M_p} \theta^{(0)}_r
    \chi_r\!\left(\frac{p_a}{p_{\mathrm{scale}}}\right) \\
    &+ \frac{p_{\mathrm{scale}}}{2 N} \sum_{a,b=1}^{N} \sum_{m=1}^{M_x} \sum_{l,r=1}^{M_p}
    \theta^{(2)}_{m,l,r} \, \phi_m(x_a - x_b) \,
    \chi_l\!\left(\frac{p_a}{p_{\mathrm{scale}}}\right)
    \chi_r\!\left(\frac{p_b}{p_{\mathrm{scale}}}\right),
    \end{aligned}
    ```
    with parameter vector ``\theta = (\theta^{(0)}, \theta^{(2)}) \in \mathbb{R}^{N_\theta}``,
    ``N_\theta = M_p + M_x M_p^2``. Then:

    1. *Permutation invariance:* ``H_\theta(\sigma x, \sigma p) = H_\theta(x, p)`` for every
       permutation ``\sigma \in S_N`` and every ``\theta``.
    2. *Continuous translation invariance:* ``H_\theta(x_1 + \xi, \dots, x_N + \xi, p) =
       H_\theta(x, p)`` for every ``\xi \in \mathbb{R}^d``, so Noether's identity
       ```math
       \sum_{a=1}^{N} \nabla_{x_a} H_\theta(x, p) = 0
       ```
       holds identically on the bounded momentum box
       ``(\mathbb{T}^d)^N \times [-p_{\mathrm{scale}}, p_{\mathrm{scale}}]^{N d}`` where the
       clamped splines ``\chi_r`` are supported and smooth.
    3. *Collective factorisation in ``O(N)``:* when ``\{\phi_m(\Delta x)\}`` is the Fourier basis
       ``\{\cos(k \cdot \Delta x), \sin(k \cdot \Delta x)\}_{k \in \mathcal{K}}``, the pair sum
       factors through the collective moments
       ```math
       C_{k,r}(x, p) = \frac{1}{N} \sum_{b=1}^{N} \cos(k \cdot x_b) \,
       \chi_r\!\left(\frac{p_b}{p_{\mathrm{scale}}}\right), \qquad
       S_{k,r}(x, p) = \frac{1}{N} \sum_{b=1}^{N} \sin(k \cdot x_b) \,
       \chi_r\!\left(\frac{p_b}{p_{\mathrm{scale}}}\right),
       ```
       reducing the evaluation of ``H_\theta``, ``\nabla_x H_\theta``, and ``\nabla_p H_\theta``
       from ``O(N^2)`` to ``O(N \lvert\mathcal{K}\rvert M_p^2)`` operations.
    4. *Centroid-frame B-spline alternative on ``\mathbb{R}^d``:* on ``\Omega_x = \mathbb{R}^d``,
       let ``x_{\mathrm{c}}(x) = \tfrac{1}{N} \sum_b x_b`` and
       ``h_\theta(\tilde{x}, p) = p_{\mathrm{scale}} \sum_I \theta_I B_I(\tilde{x}, p /
       p_{\mathrm{scale}})``. Then ``H^{\mathbb{R}^d}_\theta(x, p) := \sum_a h_\theta(x_a -
       x_{\mathrm{c}}(x), p_a)`` is permutation- and translation-invariant on the spline support
       box, costs ``O(N)`` operations, and generates the recoil-coupled gradients
       ```math
       \nabla_{p_a} H^{\mathbb{R}^d}_\theta = \nabla_p h_\theta(x_a - x_{\mathrm{c}}, p_a), \qquad
       \nabla_{x_a} H^{\mathbb{R}^d}_\theta = \nabla_{\tilde{x}} h_\theta(x_a - x_{\mathrm{c}}, p_a)
       - \frac{1}{N} \sum_{c=1}^{N} \nabla_{\tilde{x}} h_\theta(x_c - x_{\mathrm{c}}, p_c).
       ```

!!! details "Proof"
    Relabelling the summation indices ``(a, b) \mapsto (\sigma(a), \sigma(b))`` leaves
    ``H_\theta`` unchanged, proving (i). Since ``(x_a + \xi) - (x_b + \xi) = x_a - x_b``,
    ``H_\theta(x + \xi, p) = H_\theta(x, p)`` on the smooth support
    ``(\mathbb{T}^d)^N \times [-p_{\mathrm{scale}}, p_{\mathrm{scale}}]^{N d}``; differentiating
    at ``\xi = 0`` gives Noether's identity (ii). Expanding
    ``\cos(k \cdot (x_a - x_b)) = \cos(k \cdot x_a)\cos(k \cdot x_b) + \sin(k \cdot x_a)\sin(k \cdot x_b)``
    and
    ``\sin(k \cdot (x_a - x_b)) = \sin(k \cdot x_a)\cos(k \cdot x_b) - \cos(k \cdot x_a)\sin(k \cdot x_b)``
    rewrites the pair energy as the quadratic form
    ``\tfrac{p_{\mathrm{scale}} N}{2} \sum_{k \in \mathcal{K}} \big(C_k^{\mathsf{T}} \Theta^c_k C_k
    + S_k^{\mathsf{T}} \Theta^c_k S_k + S_k^{\mathsf{T}} \Theta^s_k C_k - C_k^{\mathsf{T}} \Theta^s_k S_k\big)``,
    proving (iii). For (iv), ``\partial \tilde{x}_c / \partial x_a = (\delta_{ca} - N^{-1}) I_d``
    produces the recoil term in ``\nabla_{x_a} H^{\mathbb{R}^d}_\theta``; unlike the ad-hoc field
    of [Lemma](@ref rd-obstructions), ``\nabla_{p_a} H^{\mathbb{R}^d}_\theta`` depends on every
    ``x_b`` through ``x_{\mathrm{c}}(x)``, restoring exact symmetry of ``\nabla^2 H^{\mathbb{R}^d}_\theta``.

In the package, [`PairwiseSplineHamiltonian`](@ref) implements the 1D-1V pairwise form with
periodic quartic (degree ``k_H = 4``) B-splines ``\phi_m`` on ``[0, 2\pi)`` and clamped quartic
B-splines ``\chi_r`` on ``[-1, 1]``. With ``10`` spatial cells and ``8`` momentum cells,
``M_x = 10``, ``M_p = 8 + 4 = 12``, and ``N_\theta = 12 + 10 \cdot 12^2 = 1452``. The basis values,
basis gradients, and full derivatives are evaluated by [`basis_hamiltonians`](@ref),
[`basis_hamiltonian_gradients`](@ref), and [`pairwise_hamiltonian_derivatives`](@ref). Note that
self pairs ``a = b`` have constant difference ``0`` (a pure momentum term), so their spatial
derivative vanishes identically.

### Worked example: two-marker pairwise force symmetry and Noether conservation

Take ``N = 2`` markers at ``q = (0.5, 1.8)`` with momenta ``p = (0.2, -0.1)`` and scale
``p_{\mathrm{scale}} = 0.5`` (so ``\hat{p} = (0.4, -0.2) \in [-1, 1]``). On a minimal quartic
pairwise basis `PairwiseSplineHamiltonian(2π, 0.5; nx_cells = 5, np_cells = 4)` with deterministic
parameters ``\theta_k = \cos(0.3 k)``, each ordered pair ``(1, 2)`` and ``(2, 1)`` contributes
opposite forces ``\partial_{q_1} \phi_m(q_1 - q_2) = -\partial_{q_2} \phi_m(q_1 - q_2)``:

- **Newton's third law / Noether identity:** ``\nabla_{q_1} H_\theta = -0.012041`` and
  ``\nabla_{q_2} H_\theta = +0.012041``, summing to ``0`` to round-off despite non-zero momentum
  exchange between the two markers.
- **Velocity drifts:** ``\nabla_p H_\theta = (-1.6761, -0.2012)``, distinct for the two markers.
- **Translation invariance, permutation equivariance, and Hessian symmetry:** shifting ``q`` by
  ``1.0``, swapping markers ``1 \leftrightarrow 2``, and forming ``\nabla^2 H_\theta -
  (\nabla^2 H_\theta)^{\mathsf{T}}`` all agree to machine precision.

```@example rd-hamiltonians
q2, p2 = [0.5, 1.8], [0.2, -0.1]
H2 = PairwiseSplineHamiltonian(2π, 0.5; nx_cells = 5, np_cells = 4)
θ2 = [cos(0.3 * k) for k in 1:hamiltonian_parameter_count(H2)]
Hq2, Hp2, Hzz2 = pairwise_hamiltonian_derivatives(H2, q2, p2, θ2)
Hq2_s, Hp2_s, _ = pairwise_hamiltonian_derivatives(H2, q2 .+ 1.0, p2, θ2)
Hq2_p, Hp2_p, _ = pairwise_hamiltonian_derivatives(H2, q2[[2, 1]], p2[[2, 1]], θ2)
(Hq = round.(Hq2; digits = 6), Hp = round.(Hp2; digits = 4),
 noether = sum(Hq2),
 shift_err = norm(Hq2_s - Hq2) + norm(Hp2_s - Hp2),
 perm_err = norm(Hq2_p - Hq2[[2, 1]]) + norm(Hp2_p - Hp2[[2, 1]]),
 hess_asym = norm(Hzz2 - transpose(Hzz2)))
```

## Verification on the 16-marker ensemble and collective alternatives

Checking Noether's identity, permutation equivariance, and translation invariance on the 16-marker
verification ensemble confirms machine-precision symmetry (see
[Verification](@ref rd-verification) for full benchmark residuals):

```@example rd-hamiltonians
H = PairwiseSplineHamiltonian(ex.Lx, p_scale; nx_cells = 10, np_cells = 8)
θ = [sin(0.5 * k) / 100 for k in 1:hamiltonian_parameter_count(H)]
Hq, Hp, _ = pairwise_hamiltonian_derivatives(H, q, p, θ)
perm = sortperm([sin(17.3 * k) for k in 1:N])
Hq_p, Hp_p, _ = pairwise_hamiltonian_derivatives(H, q[perm], p[perm], θ)
Hq_s, _, _ = pairwise_hamiltonian_derivatives(H, q .+ 1.2345, p, θ)
(noether = sum(Hq), permutation = norm(Hq_p - Hq[perm]) + norm(Hp_p - Hp[perm]),
 translation = norm(Hq_s - Hq))
```

[`FourierMomentHamiltonian`](@ref) implements the collective ``O(N)`` factorisation through
[`collective_moments`](@ref); [`ensemble_hamiltonian`](@ref) and
[`ensemble_hamiltonian_gradient`](@ref) match the direct ``O(N^2)`` double sum
[`fourier_pairwise_hamiltonian`](@ref) identically:

```@example rd-hamiltonians
F = FourierMomentHamiltonian([1, 2, 3], p_scale; np_cells = 4)
θF = [cos(0.4 * k) for k in 1:hamiltonian_parameter_count(F)]
(moments = ensemble_hamiltonian(F, q, p, θF), pairs = fourier_pairwise_hamiltonian(F, q, p, θF),
 noether = sum(ensemble_hamiltonian_gradient(F, q, p, θF)[1]))
```

[`CentroidFrameHamiltonian`](@ref) implements the recoil-coupled ``O(N)`` form on ``\mathbb{R}``
with clamped B-splines in ``\tilde{x} = x - x_{\mathrm{c}} \in [-X_{\max}, X_{\max}]``. Its
gradient Jacobian is symmetric, confirming that ``\mathbb{J}\nabla H^{\mathbb{R}}`` is genuinely
Hamiltonian:

```@example rd-hamiltonians
C = CentroidFrameHamiltonian(4.0, p_scale; nq_cells = 6, np_cells = 4)
θC = [sin(0.2 * k) for k in 1:hamiltonian_parameter_count(C)]
qc = q .- 3.0
DC = ForwardDiff.jacobian(
    y -> vcat(ensemble_hamiltonian_gradient(C, y[1:N], y[(N + 1):end], θC)...),
    vcat(qc, p))
(noether = sum(ensemble_hamiltonian_gradient(C, qc, p, θC)[1]),
 asymmetry = norm(DC - transpose(DC)) / norm(DC))
```

### [Remark (no circular-mean centering on the torus)](@id rd-circular-mean)

!!! note "Remark (no circular-mean centering on the torus)"
    On ``\mathbb{T}^1 = \mathbb{R} / L\mathbb{Z}``, replacing ``x_{\mathrm{c}}`` in the centroid
    frame by the circular mean
    ``\bar{\vartheta}(x) = \tfrac{L}{2\pi} \operatorname{atan2}\!\big(\sum_b \sin\tfrac{2\pi x_b}{L},
    \sum_b \cos\tfrac{2\pi x_b}{L}\big)`` is translation-covariant away from
    ``\hat{\rho}_1(x) := \tfrac{1}{N} \sum_b e^{\mathrm{i} 2\pi x_b / L} = 0``, but becomes
    singular precisely at uniform spatial distributions (``\hat{\rho}_1 = 0``) — the very target
    configurations of redistribution. The pairwise periodic-spline and Fourier-moment forms remain
    globally smooth for every configuration on ``\mathbb{T}^d``.

Near a uniform spacing, ``\lVert\nabla \bar{\vartheta}\rVert`` diverges like ``1 / \lvert\hat{\rho}_1\rvert``:

```@example rd-hamiltonians
ϑ(q) = atan(sum(sin, q), sum(cos, q))
uniform = collect(range(0, 2π; length = 9)[1:8])
bump = sin.(uniform .+ 0.4)
[(ε = ε, ρ̂₁ = abs(sum(cis, uniform .+ ε .* bump)) / 8,
  gradient = norm(ForwardDiff.gradient(ϑ, uniform .+ ε .* bump)))
 for ε in (1e-1, 1e-2, 1e-3)]
```

## Exercises

1. **Collective ``O(N)`` Fourier-moment gradients.** Starting from the quadratic form
   ``E_{\mathrm{pair}} = \tfrac{p_{\mathrm{scale}} N}{2} \sum_{k \in \mathcal{K}}
   \big(C_k^{\mathsf{T}} \Theta^c_k C_k + S_k^{\mathsf{T}} \Theta^c_k S_k +
   S_k^{\mathsf{T}} \Theta^s_k C_k - C_k^{\mathsf{T}} \Theta^s_k S_k\big)``, apply the chain rule
   to derive explicit formulas for ``\nabla_{x_a} H_\theta`` and ``\nabla_{p_a} H_\theta`` in
   ``O(N \lvert\mathcal{K}\rvert M_p^2)`` operations, and verify algebraically that
   ``\sum_{a=1}^N \nabla_{x_a} H_\theta = 0``.
2. **Symplectic recoil versus ad-hoc mean-force subtraction.** Compute the off-diagonal cross
   blocks ``\partial \dot{x}_b / \partial x_a`` and ``-\partial \dot{p}_a / \partial p_b`` for the
   centroid-frame Hamiltonian ``H^{\mathbb{R}^d}_\theta(x, p) = \sum_c h_\theta(x_c - x_{\mathrm{c}},
   p_c)`` with ``a \ne b``, and show explicitly how the ``x_{\mathrm{c}}``-dependence of
   ``\nabla_{p_b} h_\theta`` cancels the ``O(N^{-1})`` obstruction of
   [Lemma](@ref rd-obstructions) (ii).
3. **Why a clamped momentum box needs a safety factor.** Explain what happens to
   ``\nabla_{p_a} H_\theta`` and to the forward Newton step if a marker's intermediate momentum
   exceeds ``p_{\mathrm{scale}}`` during an implicit midpoint step, and verify numerically on the
   two-marker example how ``p_{\mathrm{scale,factor}} = 1.0`` versus ``2.5`` affects the support
   margin.
