# [Symplectic discretisation and parameter solver](@id rd-solver)

```@meta
CurrentModule = ParticleRemapping.Redistribution
```

With momentum-compatible targets ``(\bar{x}, \bar{p})`` from the
[weighted KKT projection](@ref rd-kkt-projection) and a linearly parametrised symmetric ensemble
Hamiltonian ``H_\theta(x, p)`` from [Symmetric ensemble Hamiltonians](@ref rd-hamiltonians), we
now construct the canonical map ``\psi : (x, p) \mapsto (\bar{x}, \bar{p})``. Because ``H_\theta``
is linear in ``\theta``, evaluating a one-step symplectic integrator at the known stage point
converts the inverse parameter problem into a single linear system. This page states the linear
parameter solver, proves Banach contraction for the implicit-midpoint fixed-point operator ``T``
in the spectral norm, derives Cayley-transform symplecticity from first principles, and analyses
symplectic Euler, substeps, caustics, and the coarse-basis regime.

## Linearity of the inverse parameter problem

Write the linear parametrisation of the ensemble Hamiltonian compactly as

```math
H_\theta(z) = \sum_{k=1}^{N_\theta} \theta_k \Psi_k(z), \qquad
z = (x, p) \in \mathbb{R}^{2 N d}, \qquad
\mathbb{J} = \begin{pmatrix} 0 & I_{N d} \\ -I_{N d} & 0 \end{pmatrix}.
```

The momentum basis functions ``\chi_r(p_a / p_{\mathrm{scale}})`` are normalised by the
characteristic scale

```math
p_{\mathrm{scale}} = p_{\mathrm{scale,factor}} \max_{1 \le a \le N}
\max(\lvert p_a \rvert, \lvert \bar{p}_a \rvert),
```

with default ``p_{\mathrm{scale,factor}} = 2.5`` ([`SplineRedistribution`](@ref)), so that both
initial and target momenta — together with intermediate Newton iterates — remain strictly inside
``[-p_{\mathrm{scale}}, p_{\mathrm{scale}}]^{N d}``.

Advancing ``H_\theta`` over one artificial-time step ``\tau > 0`` (default ``\tau = 1``) by the
second-order symmetric implicit midpoint rule or the first-order Type-2 symplectic Euler method
[HairerLubichWanner:2006](@cite) yields

```math
\begin{aligned}
&\text{implicit midpoint:} &
\bar{x}_a - x_a &= \tau \nabla_{p_a} H_\theta\!\left(\frac{x + \bar{x}}{2}, \frac{p + \bar{p}}{2}\right), &
\bar{p}_a - p_a &= -\tau \nabla_{x_a} H_\theta\!\left(\frac{x + \bar{x}}{2}, \frac{p + \bar{p}}{2}\right), \\
&\text{symplectic Euler:} &
\bar{x}_a - x_a &= \tau \nabla_{\bar{p}_a} H_\theta(x, \bar{p}), &
\bar{p}_a - p_a &= -\tau \nabla_{x_a} H_\theta(x, \bar{p}).
\end{aligned}
```

In the package these schemes are represented by [`ImplicitMidpointStep`](@ref) and
[`SymplecticEulerStep`](@ref).

### [Proposition (linear parameter solver and forward branch invertibility)](@id rd-linear-parameter-solver)

!!! info "Proposition (linear parameter solver and forward branch invertibility)"
    Let ``z = (x, p)`` and ``\bar{z} = (\bar{x}, \bar{p})`` lie in
    ``(\mathbb{T}^d)^N \times [-p_{\mathrm{scale}}, p_{\mathrm{scale}}]^{N d}`` and satisfy the
    discrete momentum compatibility ``\sum_a \bar{p}_a = \sum_a p_a`` enforced by the
    [KKT projection](@ref rd-kkt-projection).

    1. *Linearity in ``\theta``.* In both schemes the stage point —
       ``z_{1/2} = \tfrac{1}{2}(z + \bar{z})`` for implicit midpoint and
       ``z_{\mathrm{SE}} = (x, \bar{p})`` for symplectic Euler — is determined completely by
       ``(z, \bar{z})``. Hence ``\theta \in \mathbb{R}^{N_\theta}`` solves the linear system
       ```math
       G(z_{\mathrm{stage}}) \, \theta = \bar{z} - z, \qquad
       G_{:,k}(z_{\mathrm{stage}}) := \tau \mathbb{J} \nabla_z \Psi_k(z_{\mathrm{stage}}) \in \mathcal{M}_0,
       ```
       where ``\mathcal{M}_0 := \{ (\delta x, \delta p) \in \mathbb{R}^{2 N d} :
       \sum_a \delta p_a = 0 \}`` has dimension ``2 N d - d``.
    2. *Dimensionless conditioning (``N_\theta \ge 2 N d - d``).* Set
       ``S = \operatorname{diag}(I_{N d}, p_{\mathrm{scale}}^{-1} I_{N d})``. If the stage
       points ``z_{\mathrm{stage},a}`` are pairwise distinct and
       ``\operatorname{rank} G(z_{\mathrm{stage}}) = 2 N d - d``, then the scaled minimum-norm
       solution
       ```math
       \theta^* = (S G)^+ S (\bar{z} - z)
       ```
       satisfies ``G(z_{\mathrm{stage}})\theta^* = \bar{z} - z`` identically and makes ``\bar{z}``
       an exact root of the implicit midpoint or symplectic Euler equations.
    3. *Contraction of the fixed-point operator ``T`` and Cayley symplecticity.* Let
       ``\lVert \cdot \rVert_2`` denote the **spectral norm (operator 2-norm)** (`opnorm`). For
       implicit midpoint, define the scaled fixed-point operator
       ```math
       T(\hat{z}_{\mathrm{out}}) := \hat{z}_{\mathrm{in}} + \tau S \mathbb{J}
       \nabla_z H_{\theta^*}\!\left(S^{-1} \frac{\hat{z}_{\mathrm{in}} + \hat{z}_{\mathrm{out}}}{2}\right)
       ```
       in scaled coordinates ``\hat{z} = S z``. If
       ```math
       \sup_{z' \in \mathcal{B}} \frac{\tau}{2}
       \big\lVert S \mathbb{J} \nabla_z^2 H_{\theta^*}(z') S^{-1} \big\rVert_2 < 1
       ```
       on a convex ball ``\mathcal{B}`` containing ``z`` and ``\bar{z}`` (mapped into itself by
       ``T``), then the **implicit-midpoint fixed-point operator ``T``** is a strict contraction in
       the spectral norm whose unique fixed point in ``\mathcal{B}`` is ``S\bar{z}``. The
       resulting symplectic forward map ``\Psi_\tau^{\theta^*}`` (which is volume-preserving, not
       a contraction) satisfies ``\Psi_\tau^{\theta^*}(z) = \bar{z}`` with nonsingular symplectic
       Jacobian
       ```math
       D_z \Psi_\tau^{\theta^*}(z) =
       \Big(I - \tfrac{\tau}{2}\mathbb{J} \nabla_z^2 H_{\theta^*}(z_{1/2})\Big)^{-1}
       \Big(I + \tfrac{\tau}{2}\mathbb{J} \nabla_z^2 H_{\theta^*}(z_{1/2})\Big).
       ```
       For symplectic Euler, the implicit momentum equation is locally invertible on the
       identity-connected branch whenever
       ``\big\lVert \tau \nabla_x \nabla_{\bar{p}} H_{\theta^*}(x, \bar{p}) \big\rVert_2 < 1``.

!!! details "Proof"
    (i)–(ii) Substituting ``H_\theta = \sum_k \theta_k \Psi_k`` into either scheme produces
    ``G(z_{\mathrm{stage}}) \theta = \bar{z} - z``. Noether's identity
    ``\sum_a \nabla_{x_a} \Psi_k = 0`` implies ``\sum_a G_{p,a,k} = 0``, so
    ``\operatorname{range} G \subseteq \mathcal{M}_0``. Because discrete momentum compatibility
    places ``\bar{z} - z \in \mathcal{M}_0``, full rank ``\operatorname{rank} G = 2 N d - d``
    guarantees ``\bar{z} - z \in \operatorname{range} G``, so ``\theta^* = (S G)^+ S(\bar{z} - z)``
    solves the linear system exactly.

    (iii) Differentiating ``T(\hat{z}_{\mathrm{out}})`` with respect to ``\hat{z}_{\mathrm{out}}``
    yields
    ``DT(\hat{z}_{\mathrm{out}}) = \tfrac{\tau}{2} S \mathbb{J} \nabla_z^2 H_{\theta^*}(z') S^{-1}``,
    where ``z' = \tfrac{1}{2}(z + S^{-1}\hat{z}_{\mathrm{out}})``. Whenever
    ``\sup_{z' \in \mathcal{B}} \lVert DT(S z') \rVert_2 < 1`` in the spectral norm, the mean-value
    inequality and Banach's fixed-point theorem ensure that ``T`` is a strict contraction with
    unique fixed point ``S\bar{z}`` in ``\mathcal{B}``; the spectral norm bound also ensures
    ``I - \tfrac{\tau}{2}\mathbb{J} \nabla_z^2 H_{\theta^*}`` is invertible. Implicitly
    differentiating ``\bar{z} - z = \tau \mathbb{J} \nabla_z H_{\theta^*}(\tfrac{1}{2}(z + \bar{z}))``
    with respect to ``z`` gives
    ``\big(I - \tfrac{\tau}{2}\mathbb{J} H_{zz}\big) D_z \Psi_\tau^{\theta^*} =
    I + \tfrac{\tau}{2}\mathbb{J} H_{zz}``, which yields the stated Cayley-transform Jacobian.

### Cayley-transform symplecticity of the implicit midpoint step

To prove directly why ``D_z \Psi_\tau^{\theta^*}`` preserves the canonical symplectic form
[HairerLubichWanner:2006](@cite), set ``H_{zz} := \nabla_z^2 H_{\theta^*}(z_{1/2})`` and
``A := \tfrac{\tau}{2} \mathbb{J} H_{zz}``. Because ``H_{zz}`` is symmetric
(``H_{zz}^{\mathsf{T}} = H_{zz}``) and ``\mathbb{J}`` satisfies ``\mathbb{J}^{\mathsf{T}} =
-\mathbb{J}`` and ``\mathbb{J}^2 = -I``, the matrix ``A`` is infinitesimally symplectic
(Hamiltonian):

```math
A^{\mathsf{T}} \mathbb{J} + \mathbb{J} A
= \frac{\tau}{2} \big(H_{zz}^{\mathsf{T}} \mathbb{J}^{\mathsf{T}} \mathbb{J} + \mathbb{J}^2 H_{zz}\big)
= \frac{\tau}{2} (H_{zz} - H_{zz}) = 0.
```

Using ``A^{\mathsf{T}} \mathbb{J} + \mathbb{J} A = 0``, the quadratic forms of ``I + A`` and
``I - A`` coincide identically:

```math
(I + A)^{\mathsf{T}} \mathbb{J} (I + A)
= \mathbb{J} + \underbrace{(A^{\mathsf{T}} \mathbb{J} + \mathbb{J} A)}_{=\, 0} + A^{\mathsf{T}} \mathbb{J} A
= \mathbb{J} - (A^{\mathsf{T}} \mathbb{J} + \mathbb{J} A) + A^{\mathsf{T}} \mathbb{J} A
= (I - A)^{\mathsf{T}} \mathbb{J} (I - A).
```

Multiplying on the left by ``(I - A)^{-\mathsf{T}}`` and on the right by ``(I - A)^{-1}`` proves
that the Cayley transform ``D_z \Psi_\tau^{\theta^*} = (I - A)^{-1}(I + A)`` is exact symplectic:

```math
\big(D_z \Psi_\tau^{\theta^*}\big)^{\mathsf{T}} \mathbb{J} \big(D_z \Psi_\tau^{\theta^*}\big)
= \mathbb{J}.
```

### Worked example: fixed-point contraction versus symplectic forward map

Consider a single harmonic oscillator ``H(x, p) = \tfrac{1}{2}(x^2 + p^2)`` with ``\tau = 1``,
``S = I_2``, and constant Hessian ``H_{zz} = I_2``. Then
``A = \tfrac{\tau}{2}\mathbb{J} H_{zz} = \begin{pmatrix} 0 & 0.5 \\ -0.5 & 0 \end{pmatrix}``.

- **Fixed-point operator ``T`` is a strict contraction:**
  ``\lVert DT \rVert_2 = \lVert A \rVert_2 = 0.5 < 1``, so Picard or Newton iteration converges to
  the unique root from any starting point.
- **Forward map ``\Psi_\tau`` is symplectic (never a contraction):**
  ```math
  D\Psi_\tau = (I - A)^{-1}(I + A)
  = \frac{1}{1.25} \begin{pmatrix} 0.75 & 1 \\ -1 & 0.75 \end{pmatrix}
  = \begin{pmatrix} 0.6 & 0.8 \\ -0.8 & 0.6 \end{pmatrix},
  ```
  an exact 3–4–5 Pythagorean rotation with ``\lVert D\Psi_\tau \rVert_2 = 1.0``,
  ``\det D\Psi_\tau = 1``, and ``(D\Psi_\tau)^{\mathsf{T}} \mathbb{J} (D\Psi_\tau) = \mathbb{J}``.

```@example rd-solver
using ParticleRemapping, CairoMakie, LinearAlgebra
J1 = canonical_J(1)
A1 = 0.5 * J1 * [1.0 0.0; 0.0 1.0]
DΨ1 = (I - A1) \ (I + A1)
(contraction_T = opnorm(A1), forward_opnorm = opnorm(DΨ1),
 DΨ = round.(DΨ1; digits = 4), symp_defect = norm(transpose(DΨ1) * J1 * DΨ1 - J1))
```

## Implicit-function Jacobian for symplectic Euler and package workflow

For the Type-2 symplectic Euler step ``\bar{p} + \tau \nabla_x H_\theta(x, \bar{p}) = p`` and
``\bar{x} = x + \tau \nabla_{\bar{p}} H_\theta(x, \bar{p})``, differentiating implicitly with
respect to ``(x, p)`` yields every Hessian block multiplied by ``\tau``:

```math
\begin{aligned}
\frac{\partial \bar{p}}{\partial (x, p)} &=
\big(I + \tau H_{x\bar{p}}\big)^{-1} \big(-\tau H_{xx}, \; I\big), \\
\frac{\partial \bar{x}}{\partial (x, p)} &=
\big(I + \tau H_{\bar{p}x}, \; 0\big) + \tau H_{\bar{p}\bar{p}} \,
\frac{\partial \bar{p}}{\partial (x, p)},
\end{aligned}
```

where ``H_{xx} = \nabla_x^2 H_{\theta^*}(x, \bar{p})``,
``H_{x\bar{p}} = \nabla_x \nabla_{\bar{p}} H_{\theta^*}(x, \bar{p})``,
``H_{\bar{p}x} = H_{x\bar{p}}^{\mathsf{T}}``, and
``H_{\bar{p}\bar{p}} = \nabla_{\bar{p}}^2 H_{\theta^*}(x, \bar{p})``.

The solver pipeline in `ParticleRemapping.Redistribution` executes five steps:

1. Compute the stage point ``z_{\mathrm{stage}}`` from ``(z, \bar{z})``
   ([`redistribution_stage_point`](@ref)).
2. Assemble ``G(z_{\mathrm{stage}})`` from the basis Hamiltonian gradients
   ([`redistribution_parameter_matrix`](@ref)).
3. Compute ``\theta^* = (S G)^+ S(\bar{z} - z)`` using [`redistribution_scaling`](@ref) and
   [`solve_redistribution_parameters`](@ref).
4. Solve the forward nonlinear step with ``\theta^*`` frozen by Newton's method along a homotopy
   ``\theta \mapsto s\theta^*`` (``s = 0.25, 0.5, 0.75, 1`` for implicit midpoint;
   ``s = 0.2, 0.4, 0.6, 0.8, 1`` for symplectic Euler) to scaled residual below ``10^{-14}``
   ([`forward_redistribution_step`](@ref)).
5. Return the exact IFT Jacobian (Cayley transform for implicit midpoint; the block formula with
   ``\tau`` above for symplectic Euler).

[`redistribution_contraction_number`](@ref) evaluates the spectral-norm contraction number
``\tfrac{\tau}{2}\lVert S \mathbb{J} \nabla_z^2 H_{\theta^*}(z_{1/2}) S^{-1} \rVert_2`` (implicit
midpoint) or ``\lVert \tau \nabla_x \nabla_{\bar{p}} H_{\theta^*}(x, \bar{p}) \rVert_2``
(symplectic Euler). On the 16-marker verification example:

```@example rd-solver
ex = redistribution_example()
mk = ex.markers
q, p = canonical(mk)
N = length(q)
res = remap(SplineRedistribution(), mk)
q̄, v̄ = res.info.targets_x, res.info.targets_v
p̄ = res.info.target_weights .* mk.m .* v̄
H = res.info.hamiltonian
S = redistribution_scaling(N, H.p_scale)
G = redistribution_parameter_matrix(H, ImplicitMidpointStep(), q, p, q̄, p̄)
θ = solve_redistribution_parameters(H, ImplicitMidpointStep(), q, p, q̄, p̄)
mid = forward_redistribution_step(H, ImplicitMidpointStep(), q, p, θ)
J = canonical_J(N)
(rank = rank(Diagonal(S) * G), parameters = length(θ),
 linear_residual = norm(S .* (G * θ - vcat(q̄ .- q, p̄ .- p))),
 target_error = norm(S .* (mid.z - vcat(q̄, p̄))),
 symplecticity = norm(transpose(mid.jacobian) * J * mid.jacobian - J),
 momentum_change = sum(mid.z[(N + 1):end]) - sum(p),
 contraction = redistribution_contraction_number(H, ImplicitMidpointStep(), q, p, q̄, p̄, θ))
```

Here ``\operatorname{rank}(S G) = 2 N d - d = 31`` and the implicit midpoint homotopy reaches
``\bar{z}`` to ``9.9 \cdot 10^{-15}`` with Cayley symplecticity defect ``5.5 \cdot 10^{-15}``.
Notice that the contraction number at the stage point is ``2.27 > 1``: the Banach contraction
hypothesis is *sufficient*, not necessary, and Newton's homotopy still follows the branch to
``\bar{z}``. For symplectic Euler, however,
``\lVert \tau \nabla_x \nabla_{\bar{p}} H_{\theta^*}(x, \bar{p}) \rVert_2 = 1.39 > 1``, and the
identity-connected homotopy lands on a spurious root (a caustic) at scaled distance ``0.184`` from
``\bar{z}`` — even though ``\bar{z}`` itself satisfies the symplectic Euler equations to round-off.

## Substeps, caustics, and the coarse-basis regime

[`redistribution_substeps`](@ref) decomposes the displacement into ``K`` linear momentum-compatible
substeps towards ``z + (k/K)(\bar{z} - z)``, solving one linear parameter system per substep. Each
substep is symplectic at its frozen parameters, so the composition is symplectic. Two substeps
bring the symplectic Euler spectral norm down to ``0.78 < 1`` and hit ``\bar{z}`` to round-off;
three substeps bring every implicit midpoint contraction number below ``1``:

```@example rd-solver
se1 = redistribution_substeps(H, SymplecticEulerStep(), q, p, q̄, p̄)
se2 = redistribution_substeps(H, SymplecticEulerStep(), q, p, q̄, p̄; substeps = 2)
z̄ = vcat(q̄, p̄)
(one_step = (contraction = se1.contraction, target_error = norm(S .* (se1.z - z̄))),
 two_substeps = (contraction = se2.contraction, target_error = norm(S .* (se2.z - z̄))))
```

```@example rd-solver
plot_newton_convergence(mid.history, only(se1.history), vcat(se2.history...);
    labels = ["midpoint, 1 step", "symplectic Euler, 1 step", "symplectic Euler, 2 substeps"])
```

Every homotopy stage converges quadratically to machine precision, including the single symplectic
Euler step that converges to the wrong branch. The animation below follows the implicit midpoint
step in pseudo-time ``\Psi_{s\tau}^{\theta^*}(z)`` for ``s \in [0, 1]`` at fixed weights
([`pseudotime_path`](@ref)), followed by the gauge step
([`remap_frames`](@ref ParticleRemapping.remap_frames)):

```@example rd-solver
animate_stages("redistribution-step.mp4", remap_frames(SplineRedistribution(), mk, res);
    targets = (q̄, v̄), period = (0, ex.Lx))
nothing # hide
```

```@raw html
<video src="./redistribution-step.mp4" controls loop muted playsinline style="width:100%"></video>
```

### [Remark (caustics and the coarse-basis regime)](@id rd-coarse-basis)

!!! note "Remark (caustics and the coarse-basis regime ``N_\theta \ll 2 N d - d``)"
    Two practical regimes arise when two clustered markers sit within
    ``\lvert z_a - z_b \rvert = \varepsilon \ll 1``:

    1. Because ``\nabla_{z_a} H_\theta = \nabla_{z_b} H_\theta`` whenever ``z_a = z_b``,
       separating an ``\varepsilon``-close pair by ``O(1)`` in one step forces
       ``\lVert \nabla^2 H_{\theta^*} \rVert_2 \gtrsim \varepsilon^{-1}``, violating the
       contraction bound and generating spurious root branches (caustics). Bounding single-step
       displacements proportionally to ``\varepsilon`` — or composing several symplectic substeps —
       preserves contraction.
    2. For large ``N`` with a coarse collective basis (``N_\theta \ll 2 N d - d``), solve the
       Tikhonov-regularised least-squares problem
       ``\min_\theta \lVert S(G\theta - (\bar{z} - z)) \rVert_2^2 + \lambda \lVert \theta \rVert_2^2``,
       advance ``(\hat{x}, \hat{p}) = \Psi_\tau^{\theta^*}(x, p)`` symplectically, and recover
       ``\hat{v}_a`` near ``\bar{v}_a`` along the continuous branch of
       ``m \Delta\hat{\Omega}_a f_h(\hat{x}_a, \hat{v}_a)\hat{v}_a = \hat{p}_a`` with
       ``\hat{w}_a = \Delta\hat{\Omega}_a f_h(\hat{x}_a, \hat{v}_a)``.

Passing `λ > 0` to [`solve_redistribution_parameters`](@ref) activates Tikhonov regularisation,
and [`recover_velocity_branch`](@ref) performs Newton branch recovery in ``v`` starting from
``\bar{v}_a`` along the appropriate branch of the [velocity–momentum fold](@ref velocity-momentum-fold)
(see [Verification](@ref rd-verification) for full solver and branch-recovery benchmarks):

```@example rd-solver
θλ = solve_redistribution_parameters(H, ImplicitMidpointStep(), q, p, q̄, p̄; λ = 1e-6)
coarse = forward_redistribution_step(H, ImplicitMidpointStep(), q, p, θλ)
q̂, p̂ = coarse.z[1:N], coarse.z[(N + 1):end]
ps = PhaseSpaceSplines()
rec = recover_velocity_branch(ps, res.info.coefficients, q̂, p̂, v̄, res.info.volumes; m = mk.m)
(target_error = norm(S .* (coarse.z - z̄)), velocity_offset = maximum(abs, rec.v - v̄),
 momentum_change = sum(rec.w .* mk.m .* rec.v) - sum(p))
```

## Exercises

1. **Symplecticity of the Type-2 symplectic Euler Jacobian.** Let
   ``M = (I + \tau H_{x\bar{p}})^{-1}``. Using the block IFT formula
   ``D\Psi_{\mathrm{SE}} = \begin{pmatrix} I + \tau H_{\bar{p}x} - \tau^2 H_{\bar{p}\bar{p}} M H_{xx} & \tau H_{\bar{p}\bar{p}} M \\ -\tau M H_{xx} & M \end{pmatrix}``,
   verify algebraically that ``(D\Psi_{\mathrm{SE}})^{\mathsf{T}} \mathbb{J} (D\Psi_{\mathrm{SE}}) = \mathbb{J}``
   for every ``\tau > 0`` whenever ``H_{xx}``, ``H_{\bar{p}\bar{p}}`` are symmetric and
   ``H_{\bar{p}x} = H_{x\bar{p}}^{\mathsf{T}}``.
2. **Scaling invariance of the contraction number.** Show that the dimensionless spectral norm
   ``\tfrac{\tau}{2}\lVert S \mathbb{J} \nabla_z^2 H_{\theta^*} S^{-1} \rVert_2`` is invariant
   under rescaling the momentum unit ``p \mapsto \alpha p``, ``p_{\mathrm{scale}} \mapsto \alpha
   p_{\mathrm{scale}}``, ``H_\theta \mapsto \alpha H_\theta`` for any ``\alpha > 0``, whereas the
   unscaled norm ``\tfrac{\tau}{2}\lVert \mathbb{J} \nabla_z^2 H_{\theta^*} \rVert_2`` is not.
3. **Substep contraction scaling.** Using the 16-marker example above, run
   [`redistribution_substeps`](@ref) with [`ImplicitMidpointStep`](@ref) for ``K = 1, 2, 3, 4``
   substeps and observe how the maximum contraction number scales as ``O(1/K)``. Why does linear
   interpolation ``z_k = z + (k/K)(\bar{z} - z)`` keep every intermediate substep inside the
   zero-net-momentum subspace ``\mathcal{M}_0``?
