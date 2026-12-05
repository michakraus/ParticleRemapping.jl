# [Algorithm](@id rd-algorithm)

```@meta
CurrentModule = ParticleRemapping.Redistribution
```

[`SplineRedistribution`](@ref) assembles the five stages of the chapter into a single
[`remap`](@ref ParticleRemapping.remap) call for 1D-1V markers ``(x_a, v_a, w_a)_{a=1}^N`` of mass
``m`` with canonical momenta ``p_a = m w_a v_a`` on ``\Omega = [0, L_x) \times [-V_{\max}, V_{\max}]``.
For derivations and proofs, see [Positive spline projection](@ref rd-projection),
[Symmetric ensemble Hamiltonians](@ref rd-hamiltonians), and
[Symplectic discretisation and parameter solver](@ref rd-solver).

## Step-by-step equations

1. **Positive lumped spline projection** ([`PhaseSpaceSplines`](@ref),
   [`lumped_spline_projection`](@ref)). Deposit the incoming markers onto the tensor-product
   B-spline basis ``\{\Lambda_I\}_{I \in \mathcal{I}}`` (periodic in ``x`` with ``n_x`` cells,
   clamped in ``v`` with ``n_v`` cells, degree ``k``) and form the strictly positive prior:
   ```math
   b_I = \sum_{a=1}^{N} w_a \Lambda_I(x_a \bmod L_x, v_a), \qquad
   \mu_I = \int_\Omega \Lambda_I \, \mathrm{d}x\,\mathrm{d}v, \qquad
   c^{\mathrm{pos}}_I = \max\!\left(\frac{b_I}{\mu_I}, \, c_{\min}\right).
   ```

2. **De-clustering relaxation with soft velocity wall** ([`declustering_relaxation`](@ref)).
   Starting from ``(\bar{x}^{(0)}, \bar{v}^{(0)}) = (x, v)``, run ``I_r`` damped gradient-descent
   steps of size ``\eta`` on the smoothed particle-count energy
   ```math
   \mathcal{E}_{\mathrm{rep}}(\bar{x}, \bar{v}) = \frac{1}{2} \sum_{\substack{a,b=1 \\ a \ne b}}^{N}
   \exp\!\left(-\frac{\Delta x_{ab}^2}{2\sigma_x^2} - \frac{(\bar{v}_a - \bar{v}_b)^2}{2\sigma_v^2}\right)
   + \sum_{a=1}^{N} U_{\mathrm{wall}}(\bar{v}_a),
   ```
   where ``\Delta x_{ab} \in [-L_x/2, L_x/2)`` is the periodic difference and
   ``U_{\mathrm{wall}}(v) = \tfrac{k_{\mathrm{wall}}}{2}(\lvert v \rvert - v_{\mathrm{wall}})^2``
   for ``\lvert v \rvert > v_{\mathrm{wall}}`` (zero otherwise), updating
   ``(\bar{x}^{(j+1)}, \bar{v}^{(j+1)}) = (\bar{x}^{(j)}, \bar{v}^{(j)}) - \eta \nabla
   \mathcal{E}_{\mathrm{rep}}(\bar{x}^{(j)}, \bar{v}^{(j)})`` to produce targets
   ``(\bar{x}, \bar{v})`` inside ``\Omega``.

3. **Local sampling volumes and weighted KKT projection** ([`number_density_volumes`](@ref),
   [`kkt_redistribution_weights`](@ref)). Deposit unit weights at the targets to define
   ``d_I = \max(\mu_I^{-1} \sum_a \Lambda_I(\bar{x}_a \bmod L_x, \bar{v}_a), \varepsilon_n)`` and
   local volumes ``\Delta\bar{\Omega}_a = 1 / \sum_I d_I \Lambda_I(\bar{x}_a \bmod L_x, \bar{v}_a)``.
   Assemble ``E_{a,I} = \Lambda_I(\bar{x}_a \bmod L_x, \bar{v}_a)``, the ``2 \times \lvert\mathcal{I}\rvert``
   moment matrix ``A = \begin{pmatrix} \Delta\bar{\Omega}^{\mathsf{T}} E \\ m(\Delta\bar{\Omega} \circ \bar{v})^{\mathsf{T}} E \end{pmatrix}``,
   and the relative-``L^2`` metric ``W = \operatorname{diag}((c^{\mathrm{pos}})^{-2})``, then
   solve for the KKT coefficients, target weights, and target momenta:
   ```math
   c^{\mathrm{KKT}} = c^{\mathrm{pos}} - W^{-1} A^{\mathsf{T}}
   \big(A W^{-1} A^{\mathsf{T}}\big)^{-1} \big(A c^{\mathrm{pos}} - \mu_{\mathrm{mom}}\big), \qquad
   \bar{w}_a = \Delta\bar{\Omega}_a \sum_{I} c^{\mathrm{KKT}}_I \Lambda_I(\bar{x}_a \bmod L_x, \bar{v}_a), \qquad
   \bar{p}_a = m \bar{w}_a \bar{v}_a,
   ```
   where ``\mu_{\mathrm{mom}} = (\sum_a w_a, \sum_a p_a)^{\mathsf{T}}``.

4. **Momentum scaling, linear parameter solve, and symplectic substeps**
   ([`PairwiseSplineHamiltonian`](@ref), [`solve_redistribution_parameters`](@ref),
   [`redistribution_substeps`](@ref)). Compute the dimensionless momentum scale
   ```math
   p_{\mathrm{scale}} = p_{\mathrm{scale,factor}} \max_{1 \le a \le N}
   \max(\lvert p_a \rvert, \lvert \bar{p}_a \rvert), \qquad
   S = \operatorname{diag}(I_N, \, p_{\mathrm{scale}}^{-1} I_N),
   ```
   build the quartic pairwise spline Hamiltonian ``H_\theta = \sum_{k=1}^{N_\theta} \theta_k \Psi_k``
   on ``[0, L_x) \times [-p_{\mathrm{scale}}, p_{\mathrm{scale}}]``, and partition the displacement
   into ``K`` linear substeps ``z_j = z + (j / K)(\bar{z} - z)`` (``j = 1, \dots, K``). For each
   substep from the current state ``z_{\mathrm{in}}`` to ``z_j``:
   - evaluate the stage point ``z_{\mathrm{stage}}`` (``\tfrac{1}{2}(z_{\mathrm{in}} + z_j)`` for
     [`ImplicitMidpointStep`](@ref), ``(x_{\mathrm{in}}, p_j)`` for [`SymplecticEulerStep`](@ref))
     and assemble ``G_{:,k} = \tau \mathbb{J} \nabla_z \Psi_k(z_{\mathrm{stage}})``;
   - compute the scaled minimum-norm parameter vector
     ```math
     \theta^* = (S G)^+ S (\bar{z} - z)
     ```
     (applied to the substep increment ``z_j - z_{\mathrm{in}}``);
   - advance ``z_{\mathrm{in}}`` to ``(\hat{x}, \hat{p})`` with frozen ``\theta^*`` by Newton's
     method along the homotopy ``s \theta^*`` ([`forward_redistribution_step`](@ref)).

5. **Gauge step and periodic wrap.** Assign the target weights ``\bar{w}_a`` at fixed canonical
   momenta ``\hat{p}_a`` and wrap spatial positions onto ``[0, L_x)``:
   ```math
   x^{\mathrm{new}}_a = \operatorname{mod}(\hat{x}_a, L_x), \qquad
   v^{\mathrm{new}}_a = \frac{\hat{p}_a}{m \bar{w}_a}, \qquad
   w^{\mathrm{new}}_a = \bar{w}_a.
   ```
   By the [factorisation lemma](@ref factorisation-lemma), every positive split
   ``(\hat{x}, \hat{p}) \mapsto (\hat{x}, \hat{p}/(m \bar{w}), \bar{w})`` preserves the
   presymplectic form ``\omega_N`` identically.

## Parameter defaults of `SplineRedistribution`

All keyword arguments of [`SplineRedistribution`](@ref) and their defaults are summarised below:

| keyword | default | role |
|:--|:--|:--|
| `Lx` | ``2\pi`` | periodic spatial domain length ``L_x`` |
| `Vmax` | ``3.5`` | velocity box half-width ``V_{\max}`` of `PhaseSpaceSplines` |
| `nx` | ``8`` | number of periodic spatial cells in `PhaseSpaceSplines` |
| `nv` | ``10`` | number of clamped velocity cells in `PhaseSpaceSplines` |
| `degree` | ``3`` | B-spline degree ``k`` of `PhaseSpaceSplines` |
| `c_min` | ``10^{-4}`` | positivity floor ``c_{\min}`` in `lumped_spline_projection` |
| `ε_n` | ``10^{-6}`` | positivity floor ``\varepsilon_n`` in `number_density_volumes` |
| `σx` | ``L_x / 4`` | spatial Gaussian kernel width ``\sigma_x`` for relaxation and CV |
| `σv` | ``1.2`` | velocity Gaussian kernel width ``\sigma_v`` for relaxation and CV |
| `relax_step` | ``0.006`` | gradient-descent step size ``\eta`` in `declustering_relaxation` |
| `relax_iterations` | ``10`` | number of relaxation steps ``I_r`` |
| `v_wall` | ``2`` | onset speed ``v_{\mathrm{wall}}`` of the soft confining wall ``U_{\mathrm{wall}}`` |
| `k_wall` | ``2.5`` | stiffness ``k_{\mathrm{wall}}`` of the soft confining wall |
| `nx_cells` | ``10`` | periodic spatial cells ``n_{x,c}`` of `PairwiseSplineHamiltonian` (degree ``k_H = 4``) |
| `np_cells` | ``8`` | clamped momentum cells ``n_{p,c}`` of `PairwiseSplineHamiltonian` (degree ``k_H = 4``) |
| `p_scale_factor` | ``2.5`` | safety multiplier in ``p_{\mathrm{scale}} = p_{\mathrm{scale,factor}} \max_a \max(\lvert p_a \rvert, \lvert \bar{p}_a \rvert)`` |
| `scheme` | `ImplicitMidpointStep()` | one-step symplectic integrator (`ImplicitMidpointStep()` or `SymplecticEulerStep()`) |
| `substeps` | ``1`` | number of linear momentum-compatible symplectic substeps ``K`` |
| `τ` | ``1`` | artificial-time step length ``\tau`` per substep |
