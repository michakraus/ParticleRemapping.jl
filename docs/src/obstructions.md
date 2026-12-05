# [Symplectic redistribution](@id obstructions)

```@meta
CurrentModule = ParticleRemapping
```

The [factorisation lemma](@ref factorisation-lemma) classifies every symplectic redistribution
of weighted markers as a canonical map ``\psi`` on ``(x, p)`` followed by a free choice of new
weights. This chapter establishes the five structural obstructions that determine what such a
map can and cannot achieve, shaping every construction in the manual:

1. **Finite marker sets:** symplecticity on a finite ensemble imposes almost no restriction by
   itself; geometric content arises when one smooth, low-parameter map moves all markers
   ([finite marker sets](@ref finite-marker-sets)).
2. **Liouville persistence for single-marker and mean-field maps:** any canonical diffeomorphism
   shared by all markers — including exact flows and symplectic steps of mean-field and even
   pairwise Hamiltonians — preserves the canonical volume of every hole
   ([Liouville](@ref liouville-holes), [one map for all markers](@ref one-map-for-all-markers)).
3. **Weight-dependent compressibility:** a Hamiltonian depending explicitly on marker weights
   compresses or expands the canonical marker density at a rate equal to the Poisson bracket
   ``\{W, \partial_w \Psi\}``, vanishing identically for equal weights
   ([weight-dependent Hamiltonians](@ref weight-dependent-hamiltonians)).
4. **The velocity–momentum fold:** tying new weights to a decaying density ``f_h(\bar{x}, \bar{v})``
   bounds canonical momentum by ``p_{\max}`` and creates a two-sheeted fold at the thermal
   sphere, forcing every construction to map forward from target velocities rather than inverting
   ``\bar{p}`` ([the fold](@ref velocity-momentum-fold)).
5. **State-dependent parameters:** determining map parameters from the incoming markers creates
   an explicit closed-loop symplecticity defect that vanishes only under a variational closure
   ([state-dependent parameters](@ref state-dependent-parameters)).

Numerical tolerances, negative-control margins, and test-suite inventories for every theorem in
this chapter live in [Verification](@ref verification) (specifically
[Hamiltonian particle projection](@ref projection-verification) and
[Spline-projection redistribution](@ref rd-verification)).

## [Finite marker sets](@id finite-marker-sets)

On a finite set of ``N`` markers, symplecticity alone imposes no constraint on where individual
markers land. Independent marker translations ``x_a \mapsto x_a + c_a``,
``p_a \mapsto p_a + b_a`` with constants ``c_a, b_a`` satisfying ``\sum_a b_a = 0`` preserve
``\omega``, conserve total momentum ``P``, and send any finite configuration to any other with
the same ``P``.

Symplecticity becomes genuinely restrictive in two settings:

1. When the map is required to be symplectic *as a function of the full ensemble state* (the
   closed-loop property enjoyed by the [gauge step](@ref gauge-step) and the
   [elementary canonical maps](@ref elementary-canonical-maps)); or
2. When a single smooth, low-parameter map on ``\mathcal{M}`` (or on ``\mathcal{M} \times
   \mathbb{R}_{>0}``) moves all markers coherently, just as the physical Vlasov flow does.

The remainder of this chapter works out the mathematical consequences of the second setting.

## [Liouville's theorem for the marker density](@id liouville-holes)

Suppose the markers sample a smooth marker number density ``g(x, v) > 0`` with a smooth weight
field ``w(x, v) > 0`` representing ``f = g w``. The *sheet map*
``\sigma(x, v) = (x, m w(x, v) v)`` pushes the markers forward to canonical coordinates
``(x, p)``, where they carry a canonical marker density ``n(x, p)`` (computed explicitly in
[the fold](@ref velocity-momentum-fold)).

Let ``\psi : \mathcal{M} \to \mathcal{M}`` be a single-marker symplectic diffeomorphism applied
identically to every marker. By Liouville's theorem, ``\psi`` preserves phase-space volume,
``|\psi(D)| = |D|`` for every measurable set ``D \subset \mathcal{M}``. Equating the marker
count ``\iint_D n \, \mathrm{d}x \, \mathrm{d}p = \iint_{\psi(D)} \tilde{n} \, \mathrm{d}\bar{x}
\, \mathrm{d}\bar{p}`` gives the pushed-forward canonical density

```math
\tilde{n} = n \circ \psi^{-1} .
```

For a hole — a region where ``n`` is zero or small — every superlevel set satisfies
``|\{\tilde{n} > c\}| = |\psi(\{n > c\})| = |\{n > c\}|``. A smooth canonical map shared by all
markers therefore *rearranges* the canonical marker density; it cannot shrink or fill a hole in
``(x, p)``, though it may transport the hole into low-density tails of ``f``. The canonical
transport of the third construction states the resulting equidistribution limit precisely
([the limit of equidistribution](@ref remap-limit)).

### [One map for all markers](@id one-map-for-all-markers)

Ensemble Hamiltonians ``H : \mathcal{Z} \to \mathbb{R}`` appear to couple all ``N`` markers
globally, yet a wide class of them still acts through a single canonical diffeomorphism of
``\mathcal{M}``. Let ``\mu_N = \sum_{a=1}^N \delta_{z_a}`` denote the empirical measure of the
markers on ``\mathcal{M}``.

!!! info "Definition (mean-field Hamiltonian)"
    A Hamiltonian ``H : \mathcal{Z} \to \mathbb{R}`` is a *mean-field Hamiltonian* if, for
    every measure ``\mu`` in a neighbourhood of the empirical measures, there exists a smooth
    single-marker potential ``\Psi_\mu : \mathcal{M} \to \mathbb{R}`` such that

    ```math
    \nabla_{z_a} H(z) = \nabla \Psi_{\mu_N}(z_a) \qquad \text{for all } a = 1, \dots, N .
    ```

Three ubiquitous families are mean-field Hamiltonians:

- **Uncoupled sums:** ``H(z) = \sum_a h(z_a)``, with ``\Psi_\mu = h``.
- **Moment-coupled Hamiltonians:** ``H(z) = \sum_a h(z_a; \Lambda(\mu_N))`` where ``\Lambda``
  is a vector of empirical moments ``\int \varphi \, \mathrm{d}\mu_N``, for which
  ``\Psi_\mu(\zeta) = h(\zeta; \Lambda(\mu)) + \int \partial_\Lambda h(\zeta'; \Lambda(\mu))
  \cdot \varphi(\zeta) \, \mathrm{d}\mu(\zeta')``.
- **Even pairwise potentials:** ``H(z) = \frac{1}{2} \sum_{a, b = 1}^N u(z_a - z_b)`` with
  ``u(-r) = u(r)``, for which ``\Psi_\mu(\zeta) = \int u(\zeta - \zeta') \, \mathrm{d}\mu(\zeta')``.

More generally, any smooth functional ``H(z) = F(\mu_N)`` of the empirical measure is a
mean-field Hamiltonian with ``\Psi_\mu = \delta F / \delta \mu``.

!!! info "Proposition (one map for all markers)"
    Let ``H`` be a mean-field Hamiltonian, and let ``\bar{z} = R(z)`` be either its exact
    time-``\tau`` flow or one step of symplectic Euler or the implicit midpoint rule with step
    ``\tau``. Assume that:

    1. the ensemble step equations have a unique solution ``\bar{z}`` on the empirical markers;
       and
    2. for the discrete integrators, holding the stage empirical measure ``\hat\mu`` fixed
       (``\hat\mu = \sum_a \delta_{(x_a, \bar{p}_a)}`` for symplectic Euler, or
       ``\hat\mu = \sum_a \delta_{(z_a + \bar{z}_a)/2}`` for implicit midpoint), the implicit
       single-marker step equation generated by the frozen Hamiltonian ``\Psi_{\hat\mu}``
       defines a global diffeomorphism ``\psi : \mathcal{M} \to \mathcal{M}`` (which holds for
       sufficiently small ``\tau``, for instance under a contractive Jacobian bound on
       ``\tau D^2 \Psi_{\hat\mu}`` preventing caustics).

    Then ``\psi`` is a single symplectic diffeomorphism of ``\mathcal{M}`` satisfying
    ``\bar{z}_a = \psi(z_a)`` for every ``a = 1, \dots, N``.

!!! details "Proof"
    *Exact flow.* Along the solution ``z(t)``, every marker solves
    ``\dot{z}_a = \mathbb{J} \nabla \Psi_t(z_a)`` with the common non-autonomous single-marker
    Hamiltonian ``\Psi_t = \Psi_{\mu_N(t)}`` on ``\mathcal{M}``. Its time-``\tau`` flow
    ``\psi`` is a symplectic diffeomorphism of ``\mathcal{M}`` satisfying
    ``z_a(\tau) = \psi(z_a(0))`` for all ``a``.

    *Symplectic Euler.* The ensemble step satisfies
    ``\bar{p}_a = p_a - \tau \nabla_{x_a} H(x, \bar{p})``,
    ``\bar{x}_a = x_a + \tau \nabla_{p_a} H(x, \bar{p})``. Setting
    ``\hat\mu = \sum_a \delta_{(x_a, \bar{p}_a)}``, the mean-field property turns the ensemble
    step into the autonomous single-marker symplectic Euler step of ``\Psi_{\hat\mu}``:
    ```math
    \bar{p}_a = p_a - \tau \nabla_\xi \Psi_{\hat\mu}(x_a, \bar{p}_a) , \qquad
    \bar{x}_a = x_a + \tau \nabla_\eta \Psi_{\hat\mu}(x_a, \bar{p}_a) .
    ```
    By hypothesis (2), with ``\hat\mu`` frozen this implicit step defines a global symplectic
    diffeomorphism ``\psi : \mathcal{M} \to \mathcal{M}``, and by uniqueness of the step
    solution ``\psi(z_a) = \bar{z}_a`` for every ``a``. The proof for the implicit midpoint
    rule is identical with ``\hat\mu = \sum_a \delta_{(z_a + \bar{z}_a)/2}``.

### [Holes persist](@id holes-persist)

!!! info "Corollary (holes persist)"
    Under the hypotheses of Proposition (one map for all markers), if an open set
    ``U \subset \mathcal{M}`` contains no marker ``z_a``, then ``\psi(U)`` contains no marker
    ``\bar{z}_a`` and ``\operatorname{vol} \psi(U) = \operatorname{vol} U``. If the input
    markers sample a density ``G`` on ``\mathcal{M}``, the output markers sample
    ``G \circ \psi^{-1}`` and preserve the volume ``|\{G > s\}|`` of every superlevel set.

!!! details "Proof"
    If ``\bar{z}_a \in \psi(U)``, invertibility of ``\psi`` yields
    ``z_a = \psi^{-1}(\bar{z}_a) \in U``, a contradiction. Volume invariance follows from
    ``\psi^* \omega_{\mathcal{M}} = \omega_{\mathcal{M}}``, which implies
    ``\det D\psi \equiv 1``.

A mean-field Hamiltonian therefore cannot shrink the canonical volume of a hole in ``(x, p)``,
regardless of how its parameters are chosen. It *can* deform the shape of ``U`` — stretching a
circular hole into a narrow filament that reduces the largest empty disk while keeping
``\operatorname{vol} U`` fixed. Passing to ``(x, v)`` via the chart
``\chi(x, p) = (x, p / (m W(x, p)))`` for a smooth weight field ``W`` maps holes to holes
wherever ``\chi`` is a diffeomorphism; non-uniform weight changes alter the ``(x, v)``-volume
of ``\chi(U)`` without closing ``U`` in ``(x, p)``.

The example [`mean_field_example`](@ref ParticleRemapping.Projection.mean_field_example) places
274 markers on a jittered lattice with a circular hole cut out and evolves them under a
moment-coupled mean-field Hamiltonian
``h(\zeta; \Lambda) = \eta^2/2 + 0.4 \cos\xi + \Lambda_1 \sin(\xi + \eta/2) + \Lambda_1
\Lambda_2 \cos\xi`` with ``\varphi(\zeta) = (\sin\xi \, \eta, \cos\xi + 0.3 \eta^2)`` and
single-marker generator
[`mean_field_single_hamiltonian`](@ref ParticleRemapping.Projection.mean_field_single_hamiltonian).
One implicit-midpoint step moves the ensemble identically to the frozen single-marker map
``\psi`` (verified to machine precision in
[Hamiltonian particle projection](@ref projection-verification)), preserving the area of the
shaded hole and keeping every marker outside its image:

```@example obstructions
using ParticleRemapping, CairoMakie, Random
Random.seed!(20261119)
ex = mean_field_example()
plot_mean_field_step(mean_field_step_example(ex))
```

The animation follows the same implicit-midpoint step continuously along the frozen
single-marker Hamiltonian, showing the markers and the advected hole boundary:

```@example obstructions
animate_mean_field_step("mean-field-step.mp4", mean_field_step_frames(ex))
nothing # hide
```

```@raw html
<video src="./mean-field-step.mp4" controls loop muted playsinline style="width:100%"></video>
```

### [Uncoupled maps](@id uncoupled-maps)

The special case ``H(z) = \sum_a h(z_a)`` gives an uncoupled single-marker map.

!!! info "Proposition (obstruction for uncoupled maps)"
    Let ``\psi`` be a symplectic diffeomorphism of ``\mathcal{M} = \mathbb{R}^{2d}`` applied
    identically to every marker, ``(\bar{x}_a, \bar{p}_a) = \psi(x_a, p_a)``. If an open set
    ``U \subset \mathcal{M}`` contains no marker, then ``\psi(U)`` contains no marker and
    ``|\psi(U)| = |U|``. With equal output weights ``\bar{w}_a = c``, the hole in ``(x, v)``
    retains exact volume ``|U| / (m c)^d``.

!!! details "Proof"
    The first assertion is Corollary (holes persist) for ``H(z) = \sum_a h(z_a)``. When
    ``\bar{w}_a = c``, ``(\bar{x}, \bar{v}) = (\bar{x}, \bar{p} / (m c))`` is a linear scaling
    of determinant ``(m c)^{-d}``.

**Pairwise Hamiltonians versus genuine escape routes.** It is essential not to confuse two
distinct obstructions:

1. **Even pairwise potentials are still mean-field Hamiltonians.** As noted above, a symmetric
   pairwise spline Hamiltonian ``H_\theta(x, p) = \frac{1}{2} \sum_{a,b} u_\theta(z_a - z_b)``
   ([symmetric pairwise Hamiltonians](@ref rd-symmetric-hamiltonians)) satisfies
   ``\nabla_{z_a} H_\theta(z) = \nabla \Psi_{\mu_N}(z_a)`` and therefore *still obeys*
   Proposition (one map for all markers) and Liouville hole persistence in ``(x, p)``. What
   pairwise coupling breaks is **translation-invariant decoupling**: an uncoupled
   translation-invariant Hamiltonian ``\sum_a h(x_a, p_a)`` forces ``\nabla_x h \equiv 0`` and
   cannot exchange momentum at all ([obstructions for uncoupled Hamiltonians](@ref rd-obstructions)),
   whereas pairwise coupling through ``x_a - x_b`` exchanges individual momenta while conserving
   ``P = \sum_a p_a``. In [Spline-projection redistribution](@ref redistribution-overview),
   hole filling in ``(x, v)`` comes from **non-uniform weight changes** (the positive KKT spline
   projection / gauge step) combined with area-preserving stretching of empty regions, not from
   escaping Liouville's theorem in ``(x, p)`` via pairs.
2. **Two routes escape the single-marker obstruction in ``(x, p)`` itself:**
   - **Weight-dependent Hamiltonians** move markers of different weights under different
     canonical maps (next section; [Hamiltonian particle projection](@ref projection-index)).
   - **Order-coupled maps** couple markers through their rank ordering inside slices rather
     than through a smooth empirical-measure functional
     ([Sliced redistribution](@ref sliced-overview)).

## [Weight-dependent Hamiltonians](@id weight-dependent-hamiltonians)

Let ``\nu_N = \sum_{a=1}^N \delta_{(z_a, w_a)}`` be the empirical measure on
``\mathcal{M} \times \mathbb{R}_{>0}``, and consider a weight-dependent ensemble Hamiltonian
satisfying

```math
\nabla_{z_a} H(z; w) = \nabla_\zeta \Psi(z_a, w_a)
```

for a smooth generator ``\Psi(\zeta, w)`` (which may depend on ``\nu_N``). Because each marker
evolves under ``\dot{z}_a = \mathbb{J} \nabla_\zeta \Psi(z_a, w_a)`` at its own constant weight
``w_a``, markers with different weights follow *different* symplectic maps and can cross through
one another in ``\mathcal{M}``.

In the continuum limit where markers sample a density ``G`` on ``\mathcal{M}`` with a smooth
weight field ``w_a = W(z_a)``, write
``\{A, B\} = \sum_{i=1}^d (\partial_{\xi^i} A \, \partial_{\eta_i} B - \partial_{\eta_i} A \,
\partial_{\xi^i} B)`` for the canonical Poisson bracket on ``\mathcal{M}``
([`canonical_bracket`](@ref ParticleRemapping.Projection.canonical_bracket)).

!!! info "Proposition (compressibility)"
    The markers move on ``\mathcal{M}`` under the effective velocity field

    ```math
    u(\zeta) = \mathbb{J} \nabla_\zeta \Psi\big(\zeta, W(\zeta)\big) .
    ```

    Its phase-space divergence is

    ```math
    \operatorname{div} u = \{W, \partial_w \Psi\} ,
    ```

    evaluated at ``w = W(\zeta)``. Along marker trajectories, the marker density evolves as

    ```math
    \frac{\mathrm{d}}{\mathrm{d}t} \ln G = -\{W, \partial_w \Psi\} ,
    ```

    while the weight field is purely advected, ``\partial_t W + u \cdot \nabla W = 0``.

!!! details "Proof"
    Writing ``u = (\nabla_\eta \Psi, -\nabla_\xi \Psi)`` evaluated at ``w = W(\xi, \eta)``
    and applying the chain rule gives
    ```math
    \begin{aligned}
    \operatorname{div} u
    &= \sum_{i=1}^{d} \left(
        \partial_{\xi^i}\big[\partial_{\eta_i} \Psi(\xi, \eta, W)\big]
        - \partial_{\eta_i}\big[\partial_{\xi^i} \Psi(\xi, \eta, W)\big]
    \right) \\
    &= \sum_{i=1}^{d} \left(
        \partial_{\xi^i} \partial_{\eta_i} \Psi + \partial_w \partial_{\eta_i} \Psi \, \partial_{\xi^i} W
        - \partial_{\eta_i} \partial_{\xi^i} \Psi - \partial_w \partial_{\xi^i} \Psi \, \partial_{\eta_i} W
    \right) \\
    &= \sum_{i=1}^{d} \left(
        \partial_{\xi^i} W \, \partial_{\eta_i}(\partial_w \Psi)
        - \partial_{\eta_i} W \, \partial_{\xi^i}(\partial_w \Psi)
    \right)
    = \{W, \partial_w \Psi\} .
    \end{aligned}
    ```
    The continuity equation ``\partial_t G + \operatorname{div}(G u) = 0`` yields
    ``\frac{\mathrm{d}}{\mathrm{d}t} \ln G = -\operatorname{div} u``, and conservation of each
    marker's weight along characteristics gives ``\partial_t W + u \cdot \nabla W = 0``.

The formula holds while ``W`` remains single-valued; once markers of distinct weights overlap,
the marker density becomes a sum over sheets, with the identity holding on each sheet.

!!! info "Corollary (equal weights)"
    If all markers carry equal weights, then ``\nabla W \equiv 0``, so ``\operatorname{div} u
    \equiv 0``. Every weight-dependent Hamiltonian reduces to a mean-field Hamiltonian, and
    Corollary (holes persist) applies.

Thus [Hamiltonian particle projection](@ref projection-index) can compress marker density only
where input weights vary (as in uniform loading ``w_a \propto f``), and cannot shrink canonical
holes under importance sampling. Full multi-dimensional verification of
[`effective_divergence`](@ref ParticleRemapping.Projection.effective_divergence),
[`compressibility_bracket`](@ref ParticleRemapping.Projection.compressibility_bracket), and
[`frozen_weight_divergence`](@ref ParticleRemapping.Projection.frozen_weight_divergence) with
negative controls is documented in [Hamiltonian particle projection](@ref projection-verification).

### Worked example: 2-marker coincident-point separation and exact compressibility

Consider two ``1\text{D}1\text{V}`` markers (``m = 1``) starting at the **identical canonical
point** ``(x_0, p_0) = (0, 1)``, but carrying distinct weights:

- Marker 1: ``w_1 = \tfrac{1}{2}`` (so ``v_1 = p_0 / (m w_1) = 2``),
- Marker 2: ``w_2 = 2`` (so ``v_2 = p_0 / (m w_2) = \tfrac{1}{2}``).

Evolve both markers over ``\tau = 1`` under the translation-invariant weight-dependent
Hamiltonian

```math
\Psi(x, p, w) = \tfrac{1}{2} \ln(w) \, p^2 .
```

Hamilton's equations at constant weight give ``\dot{p}_a = -\partial_x \Psi = 0`` (conserving
total momentum ``P = 2`` identically) and ``\dot{x}_a = \partial_p \Psi = \ln(w_a) \, p_a``.
At ``\tau = 1``:

- **Marker 1:** ``\bar{p}_1 = 1``, ``\bar{x}_1 = 0 + \ln(\tfrac{1}{2}) \cdot 1 = -\ln 2 \approx -0.6931``.
- **Marker 2:** ``\bar{p}_2 = 1``, ``\bar{x}_2 = 0 + \ln(2) \cdot 1 = +\ln 2 \approx +0.6931``.

Two initially coincident canonical states separate by ``|\bar{x}_2 - \bar{x}_1| = 2\ln 2
\approx 1.3863 > 0``: **no single-marker map ``\psi : \mathcal{M} \to \mathcal{M}`` can map
``(0, 1)`` to two distinct points**. Moreover, for an exponential weight field
``W(x, p) = e^{c x}`` (``c = 0.4``), the effective field is ``u(x, p) = (\ln W \, p, 0) =
(c x p, 0)`` with direct divergence ``\operatorname{div} u = c p``; independently,
``\partial_w \Psi = p^2 / (2 w)`` gives
``\{W, \partial_w \Psi\} = (\partial_x W) \, \partial_p(p^2 / (2 W)) = (c W)(p / W) = c p``.
When ``c = 0`` (equal weights), both the divergence and the separation vanish.

```@example obstructions
Ψ_ex(x, p, w) = 0.5 * log(w) * p[1]^2
W_ex(x, p) = exp(0.4 * x[1])
ζ0 = [0.7, 1.5]
(separation = log(2.0) - (-log(2.0)),
 effective_div = effective_divergence(Ψ_ex, W_ex, ζ0, 1),
 bracket = compressibility_bracket(Ψ_ex, W_ex, ζ0, 1),
 exact = 0.4 * ζ0[2])
```

## [The velocity–momentum fold](@id velocity-momentum-fold)

Whenever a redistribution ties new weights to a decaying phase-space density evaluated at the
new velocity, the velocity–momentum relation ceases to be globally invertible. Fix a position
``\bar{x}``, a phase-space volume element ``\Delta\Omega > 0``, and a density
``f_h(\bar{x}, \cdot) > 0``, and set ``\bar{w} = \Delta\Omega \, f_h(\bar{x}, \bar{v})``. The
resulting canonical momentum is the map

```math
P_{\bar{x}}(\bar{v}) = m \, \Delta\Omega \, \bar{v} \, f_h(\bar{x}, \bar{v}) .
```

The same map governs three parts of the theory: the *sheet map*
``\sigma(x, v) = (x, m w(x, v) v)`` (with ``\Delta\Omega f_h = w``), the *implicit weight
equation* ``\bar{w} = c f_h(\bar{x}, \bar{p} / (m \bar{w}))`` suggested by requirement (R3) at
fixed ``(\bar{x}, \bar{p})``, and target-momentum assignment in spline-projection redistribution.

!!! info "Proposition (velocity–momentum fold)"
    Let ``f_h(\bar{x}, \cdot)`` be ``C^1`` and strictly positive on ``\mathbb{R}^d`` with
    ``|\bar{v}| f_h(\bar{x}, \bar{v}) \to 0`` as ``|\bar{v}| \to \infty``. Then:

    1. The Jacobian of ``P_{\bar{x}}`` is
       ``D_{\bar{v}} P_{\bar{x}} = m \Delta\Omega \big(f_h I + \bar{v} \otimes \nabla_{\bar{v}} f_h\big)``,
       with determinant
       ```math
       \det D_{\bar{v}} P_{\bar{x}} = (m \Delta\Omega)^d \, f_h^{\,d-1}
       \big( f_h + \bar{v} \cdot \nabla_{\bar{v}} f_h \big) .
       ```
    2. Its image is strictly bounded:
       ``|P_{\bar{x}}(\bar{v})| \le p_{\max}(\bar{x}) := \max_{\bar{v}} m \Delta\Omega \,
       |\bar{v}| f_h(\bar{x}, \bar{v}) < \infty``.
    3. For an isotropic Maxwellian
       ``f_h(\bar{x}, \bar{v}) = C(\bar{x}) \exp\!\big(-|\bar{v}|^2 / (2 v_{\mathrm{th}}^2)\big)``,
       the determinant vanishes on the thermal sphere ``|\bar{v}| = v_{\mathrm{th}}``, is
       positive for ``|\bar{v}| < v_{\mathrm{th}}``, and is negative for
       ``|\bar{v}| > v_{\mathrm{th}}``. Along each ray from the origin, ``|P_{\bar{x}}|``
       rises monotonically from ``0`` to ``p_{\max} = m \Delta\Omega \, v_{\mathrm{th}}
       C e^{-1/2}`` and decays back to ``0``, so ``P_{\bar{x}}(\bar{v}) = \bar{p}`` admits
       exactly two solutions (one subthermal, one suprathermal) for
       ``0 < |\bar{p}| < p_{\max}`` and zero solutions for ``|\bar{p}| > p_{\max}``.

!!! details "Proof"
    Differentiating ``\bar{v}_i f_h`` with respect to ``\bar{v}_j`` gives
    ``f_h \delta_{ij} + \bar{v}_i \partial_{\bar{v}_j} f_h``. Factoring out ``f_h I`` and
    applying the matrix determinant lemma ``\det(I + u \otimes w) = 1 + u \cdot w`` yields the
    determinant formula. Boundedness follows from continuity and decay at infinity. For the
    Maxwellian, ``f_h + \bar{v} \cdot \nabla_{\bar{v}} f_h = (1 - |\bar{v}|^2 / v_{\mathrm{th}}^2) f_h``,
    and ``r \mapsto r e^{-r^2 / (2 v_{\mathrm{th}}^2)}`` achieves its unique positive maximum at
    ``r = v_{\mathrm{th}}``.

**Canonical sheets and folded layers.** For a smooth ``1\text{D}1\text{V}`` weight field,
``\partial_v p = m \, \partial_v(w v)``. Under the *single-sheet condition*
``\partial_v(w v) > 0`` (which holds for equal-weight importance sampling), ``\sigma`` is a
sign-preserving diffeomorphism onto its image and the canonical marker density is

```math
n = \frac{g}{m \, \partial_v(w v)} \circ \sigma^{-1} .
```

For uniform loading ``w \propto f`` with a Maxwellian ``f``, the sheet folds along
``|v| = v_{\mathrm{th}}``: ``n(x, p)`` develops an integrable inverse-square-root singularity at
``|p| = p_{\max}``, and the canonical transport treats one sheet layer at a time.

**Architectural consequence.** Because momenta above ``p_{\max}(\bar{x})`` have no velocity
preimage and momenta below it have at least two, no construction computes ``(\bar{x}, \bar{p})``
first and attempts to invert ``P_{\bar{x}}`` for ``\bar{v}``. Instead, every target-based
construction specifies target velocities ``(\bar{x}_a, \bar{v}_a)`` first and evaluates
``\bar{w}_a`` and ``\bar{p}_a = m \bar{w}_a \bar{v}_a`` forward, uniquely and smoothly across
the thermal sphere. Dimension-``1, 2, 3`` determinant checks and root-count verifications are
recorded in [Hamiltonian particle projection](@ref projection-verification) and
[Spline-projection redistribution](@ref rd-verification).

### Worked example: explicit Maxwellian subthermal/suprathermal fold pair

Take the unnormalised ``1\text{D}`` Maxwellian ``f_h(\bar{v}) = \exp(-\bar{v}^2 / (2 v_{\mathrm{th}}^2))``
(``C = 1``) with ``v_{\mathrm{th}} = 1.3``, ``m = 1.5``, and ``\Delta\Omega = 0.2`` (so
``m \Delta\Omega = 0.3``). The peak momentum on the fold ``\bar{v} = v_{\mathrm{th}} = 1.3`` is

```math
p_{\max} = m \Delta\Omega \, v_{\mathrm{th}} e^{-1/2} = 0.39 \, e^{-1/2} \approx 0.236547 .
```

Choose the subthermal velocity ``v_{\mathrm{sub}} = \tfrac{1}{2} v_{\mathrm{th}} = 0.65``
(dimensionless speed ``s_1 = \tfrac{1}{2}``):

- Weight ``\bar{w}_{\mathrm{sub}} = 0.2 \, e^{-1/8} \approx 0.176499``.
- Momentum ``P(v_{\mathrm{sub}}) = 0.3 (0.65) e^{-1/8} = 0.195 \, e^{-1/8} \approx 0.172087 < p_{\max}``.
- Determinant ``\det D_{\bar{v}} P(v_{\mathrm{sub}}) = 0.3 (1 - \tfrac{1}{4}) e^{-1/8} =
  0.225 \, e^{-1/8} \approx +0.198562 > 0``.

Seeking a distinct positive velocity ``v_{\mathrm{supra}} = s_2 v_{\mathrm{th}}`` with
``P(v_{\mathrm{supra}}) = P(v_{\mathrm{sub}})`` leads to
``s_2 e^{-s_2^2 / 2} = \tfrac{1}{2} e^{-1/8}``, or equivalently
``(-s_2^2) e^{-s_2^2} = -\tfrac{1}{4} e^{-1/4}``. Using the lower real branch ``W_{-1}`` of the
Lambert ``W`` function [Corless:1996](@cite) gives

```math
s_2 = \sqrt{-W_{-1}\!\left(-\tfrac{1}{4} e^{-1/4}\right)} \approx 1.608311 , \qquad
v_{\mathrm{supra}} = s_2 v_{\mathrm{th}} \approx 2.090804 ,
```

which carries a smaller weight ``\bar{w}_{\mathrm{supra}} \approx 0.054871``, the **exact same
canonical momentum** ``P(v_{\mathrm{supra}}) \approx 0.172087``, and a **negative determinant**
``\det D_{\bar{v}} P(v_{\mathrm{supra}}) = 0.3 (1 - s_2^2) e^{-s_2^2 / 2} \approx -0.130593 < 0``.

[`velocity_fold_momentum`](@ref ParticleRemapping.Redistribution.velocity_fold_momentum),
[`velocity_fold_determinant`](@ref ParticleRemapping.Redistribution.velocity_fold_determinant),
[`maxwellian_fold_momentum_bound`](@ref ParticleRemapping.Redistribution.maxwellian_fold_momentum_bound),
and [`maxwellian_fold_roots`](@ref ParticleRemapping.Projection.maxwellian_fold_roots) plot the
fold curve and verify the pair numerically:

```@example obstructions
vth, m, ΔΩ = 1.3, 1.5, 0.2
f(v) = isotropic_maxwellian(v; vth = vth)
vs = collect(range(-4.5, 4.5; length = 601))
plot_velocity_momentum_fold(vs, velocity_fold_momentum.(f, vs; m = m, ΔΩ = ΔΩ),
    velocity_fold_determinant.(f, vs; m = m, ΔΩ = ΔΩ); vth = vth,
    pmax = maxwellian_fold_momentum_bound(; vth = vth, m = m, ΔΩ = ΔΩ))
```

```@example obstructions
P(v) = velocity_fold_momentum(f, v; m = m, ΔΩ = ΔΩ)
D(v) = velocity_fold_determinant(f, v; m = m, ΔΩ = ΔΩ)
function suprathermal_preimage(P, target, lo, hi)
    for _ in 1:200
        mid = (lo + hi) / 2
        P(mid) > target ? (lo = mid) : (hi = mid)
    end
    lo
end
v_sub = 0.5vth
v_supra = suprathermal_preimage(P, P(v_sub), vth, 10vth)
(v_sub = v_sub, v_supra = v_supra,
 momentum = (P(v_sub), P(v_supra)),
 det = (D(v_sub), D(v_supra)),
 pmax = maxwellian_fold_momentum_bound(; vth = vth, m = m, ΔΩ = ΔΩ))
```

## [Parameters that depend on the state](@id state-dependent-parameters)

Every practical redistribution computes parameters from the incoming marker ensemble: stretches,
Hamiltonian coefficients, quantile slices, or squeeze multipliers. This section clarifies how
that state dependence interacts with symplecticity.

### [Two readings of symplecticity](@id two-readings)

The [factorisation lemma](@ref factorisation-lemma) characterises maps that preserve the
presymplectic form ``\omega_N`` on ``(x, v, w)``, where weights are coordinates. The physical
Vlasov dynamics, however, does *not* preserve ``\omega_N``. For one ``1\text{D}1\text{V}``
marker under free streaming ``\Phi_t(x, v, w) = (x + v t, v, w)``, we have
``\mathrm{d}\bar{x} = \mathrm{d}x + t \, \mathrm{d}v`` and
``\mathrm{d}\bar{p} = m(w \, \mathrm{d}v + v \, \mathrm{d}w)``, giving

```math
\Phi_t^* \omega_N - \omega_N
= m(\mathrm{d}x + t \, \mathrm{d}v) \wedge (w \, \mathrm{d}v + v \, \mathrm{d}w)
- m \, \mathrm{d}x \wedge (w \, \mathrm{d}v + v \, \mathrm{d}w)
= m \, t \, v \, \mathrm{d}v \wedge \mathrm{d}w \neq 0 .
```

The pullback residual of free streaming over ``t = 0.9`` equals ``m t |v|``, the exact
coefficient of ``\mathrm{d}v \wedge \mathrm{d}w``:

```@example obstructions
stream(z) = [z[1] + 0.9z[2], z[2], z[3]]
(pullback_residual(stream, [0.3, -1.2, 0.8]; m = 1.7), 1.7 * 0.9 * 1.2)
```

Instead, the physical flow of ``H(x, p; w)`` preserves ``\omega`` on each fixed-weight leaf
``L_w``. On the extended space ``(x, p, w)``, it is a Poisson diffeomorphism for the degenerate
canonical bracket

```math
\{F, G\} = \sum_{a=1}^{N} \big( \nabla_{x_a} F \cdot \nabla_{p_a} G - \nabla_{p_a} F \cdot \nabla_{x_a} G \big) ,
```

whose Casimir functions are the smooth functions of ``(w_1, \dots, w_N)`` alone. For any
Poisson diffeomorphism ``\Phi``, the **pullback** ``\Phi^*`` maps Casimirs to Casimirs: for
every smooth observable ``F`` and every Casimir ``C``,

```math
\{F, \Phi^* C\} = \Phi^* \{\Phi_* F, C\} = 0 .
```

Taking ``C = w_a``, the pulled-back weight coordinate ``\bar{w}_a = \Phi^* w_a`` must itself be
a Casimir, restricting any Poisson map on ``(x, p, w)`` to ``\bar{w}_a = F_a(w_1, \dots, w_N)``
independent of ``(x, p)``.

These two readings yield a sharp practical distinction. Each redistribution ``G_\lambda \circ \psi``
preserves ``\omega_N``, while between consecutive remaps the physical dynamics preserves
``\omega`` at the current weights. Whenever the new weights or the parameters of ``\psi`` depend
on the incoming state, the composite map "flow, redistribution, flow" is no longer a canonical
map of the initial data — exactly analogous to adaptive time stepping in geometric numerical
integration [HairerLubichWanner:2006](@cite). What a symplectic redistribution delivers is a
map free of **grid-projection coarse-graining diffusion** in the canonical coordinates
``(x, p)`` (keeping ``(x, p)`` exact under a gauge step or transporting them canonically via
``\psi``), while finite-resolution density approximation ``f_h`` still enters the assigned
weights ``\bar{w}_a`` and state-dependent parameters break multi-step composition symplecticity.
The [composition defect](@ref sliced-composition-defect) quantifies this effect for a subsequent
flow step.

### [Frozen and closed-loop parameters](@id closed-loop-identity)

Let ``R_\theta : \mathcal{Z} \to \mathcal{Z}`` be a smooth family of symplectic maps
parametrised by ``\theta \in \mathbb{R}^{N_\theta}``. Computing ``\theta = \Theta(z)`` from
the ensemble produces the closed-loop map ``\Phi(z) = R_{\Theta(z)}(z)``, whose total Jacobian
splits as

```math
D\Phi = D_z R_\theta + \partial_\theta R_\theta \, D\Theta .
```

The *open-loop* map ``R_\theta`` with ``\theta`` frozen is symplectic by construction; in the
*closed-loop* map ``\Phi``, perturbing the input ensemble also perturbs ``\Theta(z)``, mirroring
multiplier variations in projected variational integrators [Kraus:2017](@cite). For one step of
a parametrised Hamiltonian, the exact closed-loop defect takes a compact two-form identity.

!!! info "Theorem (closed-loop identity)"
    Let ``H(x, p; \theta)`` be ``C^2`` in ``(x, p, \theta)``, and let
    ``\Phi(x, p) = (\bar{x}, \bar{p})`` be defined through a ``C^1`` parameter map
    ``\theta = \Theta(x, p)`` by either the type-2 symplectic Euler step with
    ``z_{\mathrm{stage}} = (x, \bar{p})`` or the implicit midpoint step with
    ``z_{\mathrm{stage}} = \tfrac{1}{2}(x + \bar{x}, p + \bar{p})`` and step ``\tau``. Then on
    the domain of ``\Phi``,
    ```math
    \Phi^* \omega - \omega
    = -\tau \sum_{k=1}^{N_\theta} \mathrm{d}\!\left(
        \frac{\partial H}{\partial \theta_k}(z_{\mathrm{stage}}; \theta)
    \right)\!\Big|_{\theta = \Theta(x, p)} \wedge \mathrm{d}\Theta_k(x, p) .
    ```
    In matrix form, setting
    ``g_k(z) := \frac{\partial H}{\partial \theta_k}\big(z_{\mathrm{stage}}(z); \Theta(z)\big)``,
    ```math
    (D\Phi)^{\mathsf{T}} \mathbb{J} (D\Phi) - \mathbb{J}
    = -\tau \Big( (Dg)^{\mathsf{T}} (D\Theta) - (D\Theta)^{\mathsf{T}} (Dg) \Big) .
    ```

!!! details "Proof"
    *Symplectic Euler.* Define ``S(x, \bar{p}; \theta) := \sum_a x_a \cdot \bar{p}_a +
    \tau H(x, \bar{p}; \theta)``. Substituting the symplectic Euler equations into the total
    exterior derivative of ``S(x, \bar{p}; \Theta(x, p))`` gives
    ```math
    \begin{aligned}
    \mathrm{d}S
    &= \sum_a \big(\bar{p}_a + \tau \nabla_{x_a} H(x, \bar{p}; \Theta)\big) \cdot \mathrm{d}x_a
     + \sum_a \big(x_a + \tau \nabla_{\bar{p}_a} H(x, \bar{p}; \Theta)\big) \cdot \mathrm{d}\bar{p}_a
     + \tau \sum_k g_k \, \mathrm{d}\Theta_k \\
    &= \sum_a p_a \cdot \mathrm{d}x_a + \sum_a \bar{x}_a \cdot \mathrm{d}\bar{p}_a
     + \tau \sum_k g_k \, \mathrm{d}\Theta_k .
    \end{aligned}
    ```
    Applying ``\mathrm{d}`` and using ``\mathrm{d}^2 S = 0`` yields
    ``0 = \sum_a \mathrm{d}p_a \wedge \mathrm{d}x_a + \sum_a \mathrm{d}\bar{x}_a \wedge
    \mathrm{d}\bar{p}_a + \tau \sum_k \mathrm{d}g_k \wedge \mathrm{d}\Theta_k``, which
    rearranges to the identity.

    *Implicit midpoint.* Setting ``x_{1/2} = \tfrac{1}{2}(x + \bar{x})`` and
    ``p_{1/2} = \tfrac{1}{2}(p + \bar{p})``, note the algebraic identity
    ```math
    \mathrm{d}\bar{x}_a \wedge \mathrm{d}\bar{p}_a - \mathrm{d}x_a \wedge \mathrm{d}p_a
    = \mathrm{d}x_{1/2,a} \wedge \mathrm{d}(\bar{p}_a - p_a)
    + \mathrm{d}(\bar{x}_a - x_a) \wedge \mathrm{d}p_{1/2,a} .
    ```
    Substituting the midpoint equations into the exterior derivative of
    ``H(x_{1/2}, p_{1/2}; \Theta(x, p))`` yields
    ```math
    \mathrm{d}H
    = -\frac{1}{\tau} \sum_a (\bar{p}_a - p_a) \cdot \mathrm{d}x_{1/2,a}
    + \frac{1}{\tau} \sum_a (\bar{x}_a - x_a) \cdot \mathrm{d}p_{1/2,a}
    + \sum_k g_k \, \mathrm{d}\Theta_k .
    ```
    Taking ``\mathrm{d}`` (``\mathrm{d}^2 H = 0``), multiplying by ``\tau``, and applying
    skew-symmetry of ``\wedge`` gives the identity; evaluating on tangent vectors via
    ``u^{\mathsf{T}} \mathbb{J} w = (\mathrm{d}x \wedge \mathrm{d}p)(u, w)`` yields the matrix
    form.

### [Fixed grids and the variational closure](@id variational-closure)

!!! info "Corollary (fixed-grid no-go and variational closure)"
    Under the hypotheses of Theorem (closed-loop identity):

    1. *Fixed-grid no-go.* Any closed-loop rule ``\Phi`` that resets marker positions onto a
       state-independent grid, ``\bar{x}_a = x_a^{\mathrm{grid}}``, has
       ``\mathrm{d}\bar{x}_a \equiv 0`` for all ``a`` and therefore
       ``\Phi^* \omega \equiv 0 \neq \omega``, even when ``\Phi(z) = R_{\Theta(z)}(z)`` is
       realised pointwise by an open-loop symplectic step.
    2. *Variational closure.* If ``\theta = \Theta(x, p)`` is determined by the stationarity
       condition
       ```math
       \frac{\partial H}{\partial \theta_k}(z_{\mathrm{stage}}; \theta)
       = \frac{\partial \mathcal{V}}{\partial \theta_k}(\theta) , \qquad k = 1, \dots, N_\theta ,
       ```
       for a ``C^2`` potential ``\mathcal{V}(\theta)`` of ``\theta`` alone, then
       ``\Phi^* \omega = \omega`` holds in the **closed-loop** sense even when
       ``\mathrm{d}\Theta \neq 0``.

!!! details "Proof"
    Part 1 follows directly from ``\Phi^* \omega = \sum_a \mathrm{d}\bar{x}_a \wedge
    \mathrm{d}\bar{p}_a = 0``. For Part 2, substituting
    ``g_k = \partial_{\theta_k} \mathcal{V}(\Theta)`` into the closed-loop identity yields
    ```math
    \sum_k \mathrm{d}g_k \wedge \mathrm{d}\Theta_k
    = \sum_{k, l} \frac{\partial^2 \mathcal{V}}{\partial \theta_l \partial \theta_k}(\Theta) \,
    \mathrm{d}\Theta_l \wedge \mathrm{d}\Theta_k = 0
    ```
    by symmetry of the Hessian ``\nabla_\theta^2 \mathcal{V}`` and skew-symmetry of ``\wedge``.

The same cancellation holds for a type-2 generating function ``S(x, \bar{p}; \theta)`` with
``\partial_\theta S = 0``: defining ``\bar{S}(x, \bar{p}) = S(x, \bar{p}; \Theta(x, \bar{p}))``
gives ``\partial_x \bar{S} = \partial_x S`` and ``\partial_{\bar{p}} \bar{S} = \partial_{\bar{p}} S``.
Stationarity of a generating function, however, cannot directly express a least-squares fit to
external target points. Consequently, the constructions in this manual use open-loop
(parameter-wise) symplecticity — except [gauge rezoning](@ref remap-gauge), whose gauge step is
closed-loop symplectic for any state-dependent stretches. Numerical checks of
[`closed_loop_defect`](@ref ParticleRemapping.Redistribution.closed_loop_defect) for both
target-matching and variational closures appear in [Closed loops](@ref rd-closed-loop),
[Hamiltonian particle projection](@ref projection-verification), and
[Spline-projection redistribution](@ref rd-verification).

## Exercises

1. **Even pairwise potentials are mean-field Hamiltonians.** Let
   ``H(z) = \frac{1}{2} \sum_{a, b = 1}^N u(z_a - z_b)`` with a smooth function
   ``u : \mathbb{R}^{2d} \to \mathbb{R}``. Compute ``\nabla_{z_a} H(z)`` explicitly and show
   that ``\nabla_{z_a} H(z) = \nabla \Psi_{\mu_N}(z_a)`` with
   ``\Psi_\mu(\zeta) = \int u(\zeta - \zeta') \, \mathrm{d}\mu(\zeta')`` whenever ``u`` is
   even (``u(-r) = u(r)``). Verify by a 2-marker counterexample why an *odd* kernel
   ``u(-r) = -u(r)`` fails this representation.
2. **Compressibility of separable kick–drift stages.** Take a separable ``1\text{D}1\text{V}``
   weight-dependent Hamiltonian ``\Psi(x, p, w) = A(x, w) + B(p, w)`` and compute
   ``\{W, \partial_w \Psi\}`` explicitly. Assuming ``B(p, w)`` is even in ``p`` (for instance
   ``B(p, w) = \frac{1}{2} \beta(w) p^2``), show why a purely spatial weight gradient
   ``\partial_x W \neq 0``, ``\partial_p W = 0`` produces opposite compressibility signs at
   ``p > 0`` and ``p < 0``, motivating the non-separable stages of
   [Hamiltonian particle projection](@ref projection-nonseparable).
3. **Moving the velocity–momentum fold with a power-law target density.** Suppose the target
   marker density is chosen as ``g(\bar{x}, \bar{v}) \propto f_h(\bar{x}, \bar{v})^a`` with
   ``0 \le a < 1``, so that consistent target weights scale as
   ``\bar{w} = c \, f_h(\bar{x}, \bar{v})^{1 - a}``. Repeat Proposition (velocity–momentum fold)
   for an isotropic Maxwellian ``f_h(\bar{v}) = C \exp(-|\bar{v}|^2 / (2 v_{\mathrm{th}}^2))``
   and prove that the fold sphere moves outward to ``|\bar{v}| = v_{\mathrm{th}} / \sqrt{1 - a}``,
   receding to infinity in the equal-weight limit ``a \to 1``.
4. **Closed-loop identity and variational closure by hand.** Consider the 1-marker symplectic
   Euler drift ``\bar{p} = p``, ``\bar{x} = x + \tau \theta p`` generated by
   ``H(x, p; \theta) = \frac{1}{2} \theta p^2`` with a state-dependent scalar parameter
   ``\theta = \Theta(x, p)``. Compute the ``2 \times 2`` Jacobian ``D\Phi`` and
   ``D\Phi^{\mathsf{T}} \mathbb{J} D\Phi - \mathbb{J}`` directly, verify agreement with
   Theorem (closed-loop identity), and choose ``\mathcal{V}(\theta) = \frac{1}{2} \alpha \theta^2``
   (``\alpha > 0``) to solve ``\partial_\theta H = \mathcal{V}'(\theta)`` for ``\Theta(x, p)``
   and confirm that the closed-loop symplecticity defect vanishes identically.
