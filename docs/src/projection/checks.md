# [Structural statements](@id projection-checks)

```@meta
CurrentModule = ParticleRemapping.Projection
```

Every theoretical proposition in this chapter is paired with an automated numerical verification
and an explicit **must-fail control** that breaks one hypothesis of the proposition. Derivatives
are evaluated by forward-mode automatic differentiation so that tolerances reflect floating-point
round-off rather than finite-difference truncation error. The complete mapping to test files and
reproducibility scripts (including `scripts/projection/checks.jl`) is recorded in
[Verification](@ref projection-verification).

## Summary of structural checks

The first three rows verify the general obstructions from
[Symplectic redistribution](@ref obstructions) using functions in `ParticleRemapping.Projection`;
the remaining five rows verify the constructions developed in this chapter.

| statement | verified result | must-fail control |
|:--|:--|:--|
| [compressibility](@ref weight-dependent-hamiltonians), ``d = 1, 2, 3`` | ``\lvert\operatorname{div} u - \{W, \partial_w \Psi\}\rvert \leq 1.1 \cdot 10^{-15}`` at random points for random ``\Psi`` and ``W`` | opposite sign: ``\geq 7.8 \cdot 10^{-2}``; frozen weight: ``\geq 3.9 \cdot 10^{-2}`` |
| [fold](@ref velocity-momentum-fold), ``d = 1, 2, 3`` | relative error of determinant ``\leq 1.7 \cdot 10^{-15}`` for random positive ``f``; Maxwellian changes sign at ``\lvert v\rvert = v_{\mathrm{th}}``, two roots at ``p = p_{\max}/2``, none at ``p = 3 p_{\max}/2`` | ``f^d`` in place of ``f^{d-1}``: ``\geq 2.4 \cdot 10^{-3}`` (``d \geq 2``) |
| [mean-field Hamiltonian](@ref one-map-for-all-markers), [holes persist](@ref holes-persist) | symplectic Euler and implicit midpoint on 274 markers: ``\lvert\psi(z_a) - z'_a\rvert \leq 6.8 \cdot 10^{-16}`` with displacements up to ``0.39``; ``\lvert\det D\psi - 1\rvert \leq 2.2 \cdot 10^{-16}``; hole area ``0.384845`` unchanged, zero markers inside image | two coincident markers with weights ``0.5`` and ``2`` under a weight-dependent Hamiltonian: images separate by ``0.14`` |
| [kick–drift map](@ref projection-hamiltonian), ``d = 1, 2`` | ``\max \lvert DR_\theta^\top \mathbb{J} DR_\theta - \mathbb{J}\rvert \leq 2.9 \cdot 10^{-15}``; ``\lvert\Delta P\rvert \leq 8.9 \cdot 10^{-16}``; boost spread ``2.8 \cdot 10^{-17}``; kick + drift matches symplectic Euler of ``H^K + H^D`` to ``3.1 \cdot 10^{-15}`` | naive kick: defect ``0.86`` (``d=1``) and ``1.6`` (``d=2``) with ``\lvert\Delta P\rvert \leq 8.9 \cdot 10^{-16}``; state-dependent ``\theta = \theta(z)`` ([parameters that depend on the state](@ref state-dependent-parameters)): defect ``0.17`` and ``0.16`` versus ``8.6 \cdot 10^{-15}`` frozen |
| [stage Jacobians](@ref projection-stage-jacobians) | exact formula matches forward-mode AD to ``\leq 2.2 \cdot 10^{-16}``; at ``\pm v``: ``\det DK - 1 = \mp 0.047`` | without ``\ell``-dependence: ``\det DK = 1`` identically |
| [non-separable stages](@ref projection-nonseparable), ``d = 1, 2`` | velocity form matches implicit midpoint of ``H^N_s`` to ``4.4 \cdot 10^{-16}``; two-stage symplecticity defect ``\leq 1.1 \cdot 10^{-15}``; ``\lvert\Delta P\rvert \leq 4.4 \cdot 10^{-16}``; determinant error ``\leq 4.4 \cdot 10^{-15}``, divergence error ``\leq 8.9 \cdot 10^{-16}``; at ``x = \pi``, ``\pm v``: ``\det DN - 1 = \mp 0.120`` separable versus ``-0.144`` at both for non-separable ``\phi_s`` | trapezoidal rule: defect ``7.5 \cdot 10^{-4}`` and ``3.6 \cdot 10^{-4}`` with ``\Delta P = 0``; no centroid shift: ``\lvert\Delta P\rvert = 0.29`` and ``1.7``; first-order determinant: error ``\geq 0.315``; reversed sign of ``\tfrac{1}{2} \mathbb{J} K``: error ``\geq 0.475`` |
| [charge-conserving reweighting](@ref projection-charge), ``d = 1``, 400 markers, 16 splines | Newton converges in 5 iterations; grid charge exact to ``7.1 \cdot 10^{-16}``; total weight and ``P`` exact; ``\min w' > 0``; relative-entropy gradient orthogonal to ``\ker(A)`` to ``9.1 \cdot 10^{-16}``, 50 feasible perturbations strictly increase ``D_{\mathrm{KL}}`` | target weights alone: charge error ``0.29``; additive correction: exact charge with ``\min w' = -0.015``; markers compressed to ``[0, \pi)``: infeasibility detected |
| [BUG integrator](@ref projection-bug), ``64 \times 256`` grid, ``T = 3`` | free streaming from ``r_{\min} = 4``: numerical rank 3, error against full grid ``7.6 \cdot 10^{-7}`` (``1.9 \cdot 10^{-7}`` at half step); full grid against characteristics for ``E = -0.5 \sin x``: ``2.7 \cdot 10^{-5}`` (``3.6 \cdot 10^{-4}`` on half ``n_v``); ``\vartheta = 10^{-4}, 10^{-6}``: ranks ``13, 31``, errors ``3.6 \cdot 10^{-3}, 2.8 \cdot 10^{-5}`` below ``n_{\mathrm{steps}} \vartheta``; mass errors ``6.8 \cdot 10^{-5}, 3.2 \cdot 10^{-7}`` | free streaming from ``r_{\min} = 1``: trapped at rank 1, error ``0.28``; fixed rank 1 with field: error ``0.16`` |

All structural checks pass. Accompanying figures illustrating the persistent hole under a
mean-field step, the Maxwellian velocity–momentum fold, and the ``\pm v`` coupling at ``x = \pi``
appear in [one map for all markers](@ref one-map-for-all-markers),
[the velocity–momentum fold](@ref velocity-momentum-fold), and
[Non-separable stages](@ref projection-nonseparable).
