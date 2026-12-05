# [Canonical transport with consistent weights](@id remap-transport)

```@meta
CurrentModule = ParticleRemapping.Remapping
```

The second pole of the [factorisation lemma](@ref factorisation-lemma) fixes a single canonical
transformation ``\psi`` on ``(x, p)`` [HairerLubichWanner:2006](@cite)—applied uniformly to every
marker—and then determines the new marker weights via a [gauge step](@ref gauge-step) so that the
remapped ensemble represents the same phase-space density ``f``. We develop the theory in the
continuum limit, where the markers form a smooth density in phase space, and then bridge to the
discrete algorithm for both separable ([`SeparableMaxwellianTarget`](@ref)) and general
non-separable ([`DensityTarget`](@ref)) target densities.

## Transport of the canonical marker density

Adopt the continuum framework of
[Liouville's theorem for the marker density](@ref liouville-holes): the markers carry a smooth
phase-space density ``g(x, v) > 0`` and a smooth weight field ``w(x, v) > 0`` representing
``f = g \, w``. Under the single-sheet condition ``\partial_v (w v) > 0`` of the
[velocity–momentum fold](@ref velocity-momentum-fold), the sheet map
``\sigma(x, v) = (x, m \, w(x, v) \, v)`` pushes ``g`` forward to the canonical marker density

```math
n = \frac{g}{m \, \partial_v (w v)} \circ \sigma^{-1} .
```

Here we treat one layer of the sheet. Because ``\psi`` is area-preserving on ``(x, p)``, it
transports the canonical density by composition with its inverse, ``\tilde{n} = n \circ \psi^{-1}``.

After ``\psi`` acts, the gauge step assigns a new weight field ``W(X, V) > 0`` at fixed
``(X, P)``, with ``V = P / (m W)`` and the single-sheet condition ``\partial_V (W V) > 0``. The
same Jacobian counting argument from ``(X, V)`` to ``(X, P)``, with
``\mathrm{d}P = m \, \partial_V (W V) \, \mathrm{d}V``, yields the new marker density and the
density represented after the remap:

```math
g'(X, V) = \tilde{n}(X, m W V) \, m \, \partial_V (W V) , \qquad f'(X, V) = g'(X, V) \, W(X, V) .
```

This exact relation is implemented by [`represented_density`](@ref).

## Consistency of the weights

!!! info "Proposition (current-quantile matching)"
    Define, at fixed ``X`` and on each velocity-sign branch,
    ```math
    F_X(V) = \int_0^V f(X, V') \, V' \, \mathrm{d}V' , \qquad
    \Phi_X(P) = \frac{1}{m} \int_0^P \tilde{n}(X, P') \, P' \, \mathrm{d}P' .
    ```
    Then ``f' = f`` if and only if, for every ``X`` and ``V``,
    ```math
    F_X(V) = \Phi_X\big( m \, W(X, V) \, V \big) .
    ```

!!! details "Proof"
    Fix ``X`` and substitute ``P = m W V``, so that ``\mathrm{d}P = m \, \partial_V (W V) \, \mathrm{d}V``
    and ``W V = P / m``. Substituting the expression for ``f'`` gives
    ```math
    f' \, V \, \mathrm{d}V = \tilde{n} \, m \, \partial_V(W V) \, W \, V \, \mathrm{d}V
    = \tilde{n} \cdot \frac{P}{m} \cdot m \, \partial_V(W V) \, \mathrm{d}V
    = \tilde{n} \, \frac{P}{m} \, \mathrm{d}P .
    ```
    At ``V = 0`` we have ``P = 0``. Integrating from ``0`` to ``V`` yields
    ``\int_0^V f' V' \, \mathrm{d}V' = \Phi_X(m W V)`` for every ``V``. Thus ``F_X(V) = \Phi_X(m W V)``
    holds if and only if ``\int_0^V (f' - f) V' \, \mathrm{d}V' = 0`` for all ``V``. Differentiating
    in ``V`` yields ``(f' - f) V = 0``, so ``f' = f`` for ``V \neq 0`` and by continuity everywhere.
    Reading the steps backwards gives the converse.

The derivation relies critically on the exact Jacobian ``\partial_V(W V) = W + V \partial_V W``.
The naive frozen-weight approximation ``g' = \tilde{n} \, m \, W`` drops ``V \partial_V W`` and
fails as soon as ``W`` varies with ``V``. Numerically (composite Simpson's rule), the exact
identity holds to relative error ``1.8 \times 10^{-14}`` while the frozen-weight approximation
fails by ``5 \times 10^{-2}`` ([verification](@ref remap-verification)):

```@example transport
using ParticleRemapping
m = 1.3
ñ(X, P) = (1 + 0.3sin(X)) * exp(-P^2 / 2) * (1 + 0.2P^2)
W(X, V) = 1 + 0.3cos(X) + 0.2tanh(V)
dWV(X, V) = W(X, V) + 0.2V * sech(V)^2                  # ∂_V (W V)
pts = [(X, V) for X in (0.4, 2.1) for V in (-2.5, -0.7, 0.9, 3.0)]
exact = represented_density(ñ, W, dWV; m)
frozen = represented_density(ñ, W, dWV; m, frozen = true)
(exact = maximum(cumulative_current_error(exact, ñ, W, X, V; m) for (X, V) in pts),
    frozen = minimum(cumulative_current_error(frozen, ñ, W, X, V; m) for (X, V) in pts))
```

On each sign branch, ``F_X`` is strictly increasing in ``|V|`` wherever ``f > 0`` (since
``\partial_V F_X = f V`` has the sign of ``V``), and ``\Phi_X`` is strictly increasing in ``|P|``
wherever ``\tilde{n} > 0``. Inverting ``F_X`` defines the new velocity and weight explicitly by
*current-quantile matching*:

```math
V(X, P) = F_X^{-1}\big( \Phi_X(P) \big) , \qquad W = \frac{P}{m \, V} ,
```

on each sign branch. A marker whose canonical momentum sits at a given quantile of the cumulative
momentum receives the velocity at the matching quantile of the cumulative current of ``f``.

!!! info "Corollary (compatibility)"
    A consistent weight field with ``f' = f`` exists if and only if, for every ``X``,
    ```math
    J_\pm^\psi(X) := \frac{1}{m} \int_{\pm P > 0} P \, \tilde{n}(X, P) \, \mathrm{d}P
    = \int_{\pm V > 0} V f(X, V) \, \mathrm{d}V =: J_\pm^f(X) .
    ```
    For ``\psi = \mathrm{id}`` both sides agree identically. The condition requires ``\psi`` to
    preserve the sign-resolved current profile of the markers.

!!! details "Proof"
    On the positive branch ``V > 0``, ``F_X`` maps ``[0, \infty)`` onto ``[0, J_+^f(X))`` while
    ``\Phi_X`` maps ``[0, \infty)`` onto ``[0, J_+^\psi(X))``. Surjectivity and well-definedness of
    ``F_X^{-1} \circ \Phi_X`` require the two ranges to coincide, ``J_+^\psi(X) = J_+^f(X)``. On
    the negative branch ``V < 0``, both ``V'`` and the integration orientation ``\mathrm{d}V'`` are
    negative, so ``F_X(V)`` and ``\Phi_X(P)`` remain positive and map ``(-\infty, 0]`` onto
    ``[0, \lvert J_-^f(X)\rvert)`` and ``[0, \lvert J_-^\psi(X)\rvert)``, respectively. Matching
    these ranges gives ``\lvert J_-^\psi(X)\rvert = \lvert J_-^f(X)\rvert``, and since both
    ``J_-^f(X)`` and ``J_-^\psi(X)`` are negative, ``J_-^\psi(X) = J_-^f(X)``. Conversely, when
    both equalities hold, ``P \mapsto V`` is a strictly increasing bijection on each branch with
    ``V P > 0``, hence ``W = P / (m V) > 0``. Differentiating ``F_X(V) = \Phi_X(P)`` gives
    ``\partial_P V = \tilde{n} P / (m f V)``, so
    ``\partial_V (W V) = \partial_V P / m = f V / (\tilde{n} P) > 0``, verifying the single-sheet
    condition.

Physically, the gauge step cannot alter any canonical momentum ``P_a``, and in any consistent
representation the momentum density at ``X`` equals ``m`` times the current density of ``f``. The
canonical map ``\psi`` must therefore deliver the exact target current on each velocity-sign branch.

!!! info "Corollary (uniqueness)"
    For a given canonical map ``\psi``, the consistent weight field is unique. When
    ``\psi = \mathrm{id}``, the unique solution is ``W = w`` and ``V = v``; all design freedom
    resides in ``\psi``.

!!! details "Proof"
    Strict monotonicity of ``F_X`` on each branch makes ``F_X^{-1}(\Phi_X(P))`` unique. For
    ``\psi = \mathrm{id}``, ``\tilde{n} = n``; substituting ``p' = m w v'`` with
    ``\mathrm{d}p' = m \, \partial_{v'}(w v') \, \mathrm{d}v'`` into ``\Phi_X`` yields
    ```math
    \Phi_X(m w v) = \frac{1}{m} \int_0^v \frac{g}{m \, \partial_{v'}(w v')} \, m w v' \,
    m \, \partial_{v'}(w v') \, \mathrm{d}v' = \int_0^v g \, w \, v' \, \mathrm{d}v' = F_X(v) .
    ```
    Hence ``V = v`` and ``W = p / (m v) = w``.

!!! info "Corollary (the limit of equidistribution)"
    The remapped marker density is ``g' = f / W = m f V / P``. Achieving a uniform marker density
    ``g' \equiv \bar{g}`` requires ``W = f / \bar{g}`` and ``P = m f V / \bar{g}``, which demands
    ``\partial_V (f V) > 0`` throughout the support and a transported canonical density
    ``\tilde{n}(X, m f V / \bar{g}) = \bar{g}^2 / \big( m \, \partial_V (f V) \big)``. Because
    ``\tilde{n} = n \circ \psi^{-1}`` with ``\psi`` area-preserving, a canonical ``\psi`` can reach
    this state only if ``n`` and this target are equimeasurable: the phase-space areas
    ``|\{ n > c \}|`` and ``|\{ \tilde{n} > c \}|`` must agree for every level ``c``.

!!! details "Proof"
    Setting ``g' = \bar{g}`` in ``g' = f / W`` gives ``W = f/\bar{g}`` and
    ``P = m W V = m f V / \bar{g}``, turning the single-sheet condition ``\partial_V(W V) > 0``
    into ``\partial_V(f V) > 0``. Solving ``g' = \tilde{n} \, m \, \partial_V(W V)`` for
    ``\tilde{n}`` gives ``\tilde{n} = \bar{g}^2 / (m \partial_V(f V))``. Because every canonical
    map preserves phase-space area, it preserves the measure of every super-level set of the
    density it transports, giving equimeasurability.

### [The limit](@id remap-limit)

For a Maxwellian distribution, ``\partial_V (f V) < 0`` whenever ``|V| > v_{\mathrm{th}}``, so a
uniform marker distribution with consistent weights does not even form a single sheet in ``(X, P)``;
equimeasurability generally fails as well. A smooth canonical map paired with consistent weights
can therefore relocate canonical marker density, but it cannot equidistribute markers or fill a
phase-space hole where ``n`` is small—it can only move that depleted region, for instance into the
velocity tails of ``f`` where fewer markers are required. This is the consistent-weight
manifestation of the [holes persist](@ref holes-persist) obstruction from
[one map for all markers](@ref one-map-for-all-markers).

## Admissible canonical maps

For a canonical map generated by a Hamiltonian ``h(x, p)`` [HairerLubichWanner:2006](@cite), the
compatibility condition linearises into a direct constraint on ``h``.

!!! info "Proposition (admissible generators)"
    Let ``\psi_t`` be the Hamiltonian flow of ``h(x, p)`` satisfying ``\partial_x h(x, 0) = 0``, so
    that the line ``p = 0`` is invariant and no marker changes velocity sign. Then
    ```math
    \frac{\mathrm{d}}{\mathrm{d} t} J_\pm^{\psi_t} \Big|_{t = 0}
    = - \frac{1}{m} \bigg[ \partial_x \int_{\pm p > 0} p \, n \, \partial_p h \, \mathrm{d}p
    + \int_{\pm p > 0} n \, \partial_x h \, \mathrm{d}p \bigg] .
    ```
    The flow preserves compatibility to first order if and only if the bracket vanishes on both
    branches; along a finite-time flow the same identity applies to the transported density
    ``\tilde{n}_t``.

!!! details "Proof"
    For any smooth test function ``\varphi(x)``, changing variables via the area-preserving flow
    ``(X, P) = \psi_t(x, p)`` gives
    ```math
    \int \varphi \, J_+^{\psi_t} \, \mathrm{d}X
    = \frac{1}{m} \iint_{P > 0} \varphi(X) \, P \, \tilde{n}_t \, \mathrm{d}X \, \mathrm{d}P
    = \frac{1}{m} \iint_{p > 0} \varphi(x_t) \, p_t \, n(x, p) \, \mathrm{d}x \, \mathrm{d}p ,
    ```
    with ``(x_t, p_t) = \psi_t(x, p)``. By Hamilton's equations, ``\dot{x}_t = \partial_p h`` and
    ``\dot{p}_t = -\partial_x h``, so differentiating at ``t = 0`` gives
    ``\varphi'(x) \, p \, \partial_p h - \varphi(x) \, \partial_x h`` inside the integral.
    Integrating the first term by parts in ``x`` yields the stated formula. Because ``p = 0`` is
    invariant, the domain ``p > 0`` does not move and contributes no boundary term; the negative
    branch ``p < 0`` follows identically.

!!! info "Example (cotangent lift)"
    Consider the linear-in-momentum generator ``h(x, p) = p \, a(x)``, whose canonical flow is the
    cotangent lift ``X = \varphi_t(x)``, ``P = p / \varphi_t'(x)`` with
    ``\dot{\varphi}_t = a(\varphi_t)``. Substituting ``\partial_p h = a`` and
    ``\partial_x h = p a'`` into the bracket yields
    ``\partial_x (a \, m J_\pm) + a' \, m J_\pm = m (a^2 J_\pm)' / a``. The lift is therefore
    admissible if and only if ``a^2 J_+`` and ``a^2 J_-`` are both constant, i.e.
    ``a = c \, J_+^{-1/2}`` and ``J_+ / |J_-|`` is spatially constant (as holds for any ``f`` even
    in ``v``). Along the finite flow, ``J_\pm(\varphi_t(x)) \, \varphi_t'(x)^2 = J_\pm(x)`` holds
    identically (derived below). Such a lift transports markers faster through low-current regions
    and slower through high-current regions.

In the package, [`cotangent_lift`](@ref) and [`cotangent_lift_flow`](@ref) integrate the coupled
ODEs for ``(x, \varphi')`` by classical fourth-order Runge–Kutta. Cotangent lifts are one of the
[elementary canonical maps](@ref elementary-canonical-maps) and also form the stages of the
[sliced redistribution](@ref sliced-lift-structure). More generally, because the admissibility
condition is linear in ``h``, admissible generators form a linear subspace from which a practical
remap may select coefficients that reduce marker clustering.

## [Worked example: a separable density in closed form](@id remap-lift-example)

!!! info "Example (cotangent lift with matching)"
    Let ``f(x, v) = J(x) \, M(v)`` with Maxwellian ``M(v) = e^{-v^2/2} / \sqrt{2\pi}``, spatial
    profile ``J(x) = 1 + 0.4 \cos x`` on ``[0, 2\pi)`` ([`cosine_profile`](@ref)), and equal-weight
    markers ``w_0``, so ``g = f / w_0`` and ``p = m w_0 v``. Define the positive cumulative
    Maxwellian current and its inverse ([`maxwellian_current`](@ref),
    [`maxwellian_current_inverse`](@ref)):
    ```math
    G(V) = \int_0^{|V|} v M(v) \, \mathrm{d}v = \frac{1 - e^{-V^2/2}}{\sqrt{2\pi}} , \qquad
    G^{-1}(y) = \sqrt{-2 \ln \big( 1 - \sqrt{2\pi} \, y \big)} ,
    ```
    with total ``G(\infty) = 1 / \sqrt{2\pi}``.

**Step 1: densities and signed branch currents.** Because ``M`` is even and ``V'\,\mathrm{d}V' > 0``
on both branches, ``F_X(V) = J(X) \, G(|V|) > 0`` for both ``V > 0`` and ``V < 0``. Evaluating the
unoriented branch integrals ``\int_{\pm V > 0} V f(X, V) \, \mathrm{d}V`` yields the signed branch
totals ``J_\pm^f = \pm J(X) / \sqrt{2\pi}``, so ``|J_\pm^f| = J(X) / \sqrt{2\pi}`` and
``J_+^f / |J_-^f| = 1``. With ``\partial_v(w_0 v) = w_0``, the canonical marker density is
``n(x, p) = J(x) \, M(p / (m w_0)) / (m w_0^2)``.

**Step 2: canonical transport.** Apply the cotangent lift of ``\dot{x} = a(x)``, namely
``X = \varphi_t(x)`` and ``P = p / \varphi_t'(x)``. Its inverse is ``x = \varphi_t^{-1}(X)`` and
``p = P \, \varphi_t'(x)``, so ``\tilde{n} = n \circ \psi^{-1}`` reads

```math
\tilde{n}(X, P) = \frac{J(x) \, M\big( P \varphi_t'(x) / (m w_0) \big)}{m w_0^2} ,
\qquad x = \varphi_t^{-1}(X) .
```

**Step 3: cumulative momentum.** Substituting ``u = P' \varphi_t'(x) / (m w_0)``, so that
``P' = m w_0 u / \varphi_t'(x)`` and ``\mathrm{d}P' = m w_0 \, \mathrm{d}u / \varphi_t'(x)``,

```math
\Phi_X(P) = \frac{1}{m} \int_0^P \frac{J(x) \, M(u)}{m w_0^2} \, P' \, \mathrm{d}P'
= \frac{J(x)}{\varphi_t'(x)^2} \, G\Big( \frac{P \varphi_t'(x)}{m w_0} \Big)
```

for both ``P > 0`` and ``P < 0`` (since ``G`` is even and ``P'\,\mathrm{d}P' > 0`` on both
branches).

**Step 4: compatibility.** Letting ``P \to +\infty`` gives
``J_+^\psi(X) = J(x) / (\sqrt{2\pi} \, \varphi_t'(x)^2)``, so compatibility holds if and only if
``J(\varphi_t(x)) \, \varphi_t'(x)^2 = J(x)``. For a general velocity field ``a(x)``, the relative
compatibility residual ([`lift_compatibility_residual`](@ref)) is

```math
R(x) = \frac{J(x)}{\varphi_t'(x)^2 \, J(\varphi_t(x))} - 1 .
```

**Step 5: closed-form admissible flow.** Setting ``a = J^{-1/2}`` separates variables in
``\dot{\varphi} = J(\varphi)^{-1/2}``. With the antiderivative
``\Theta(x) = \int_0^x J(y)^{1/2} \, \mathrm{d}y`` ([`lift_theta`](@ref)),

```math
\Theta(\varphi_t(x)) = \Theta(x) + t .
```

Differentiating in ``x`` gives ``J(\varphi_t)^{1/2} \varphi_t' = J(x)^{1/2}``, hence
``\varphi_t'(x) = \big( J(x) / J(\varphi_t(x)) \big)^{1/2}`` and ``R \equiv 0``
([`admissible_lift`](@ref)).

**Step 6: current-quantile matching.** Because ``R = 0``, ``J(x) / \varphi_t'^2 = J(X)``, reducing
the matching equation to ``J(X) \, G(V) = J(X) \, G(P \varphi_t' / (m w_0))``. Thus

```math
V = \frac{P \, \varphi_t'(x)}{m w_0} = \frac{p}{m w_0} = v , \qquad
W = \frac{P}{m V} = \frac{w_0}{\varphi_t'(x)} .
```

Every marker moves in ``x`` at unchanged velocity while its weight scales by ``1 / \varphi_t'(x)``
([`admissible_lift_matching`](@ref)). This is precisely the canonical family
``X = \varphi(x)``, ``V = c(x) v + b(x)``, ``W = w / (\varphi' c)`` with ``c = 1``, ``b = 0``
checked by [`symplectic_condition_checks`](@ref).

**Step 7: effect on marker distribution.** Before remapping, spatial marker density is proportional
to ``J(x)``. After remapping, it is proportional to
``J(x) / \varphi_t'(x) = \big( J(x) J(X) \big)^{1/2}``—the geometric mean of ``J`` at departure
and arrival—while the summed weights per cell still represent ``J(X)``. The peak-to-trough marker
density ratio starts at ``7/3 = 2.33`` at ``t = 0``; at half a period of ``\Theta``,
``t = \Theta(2\pi)/2 = 3.1089``, markers travel from crests of ``J`` to troughs and back, reducing
the density ratio to ``1.18``.

**Closed-form values at ``t = 1.5``.**

| ``x``                              | 0       | ``\pi/2`` | ``\pi``  | 4        |
|:-----------------------------------|:--------|:----------|:---------|:---------|
| ``X = \varphi_{1.5}(x)``           | 1.3197  | 3.3328    | 4.8586   | 5.4954   |
| ``\varphi_{1.5}'(x)``              | 1.1285  | 1.2832    | 0.7530   | 0.7590   |
| ``W / w_0 = 1/\varphi_{1.5}'``     | 0.8862  | 0.7793    | 1.3281   | 1.3176   |
| ``R(x)`` for ``a = 1 + 0.5\cos x`` | 3.70    | 4.03      | −0.53    | −0.85    |

For ``a = J^{-1/2}``, ``J(X) \varphi'^2 / J(x) = 1`` holds to ``3 \times 10^{-16}`` and the
matched velocity reproduces ``v`` to ``2 \times 10^{-15}``. By contrast, the inadmissible lift
``a = 1 + 0.5 \cos x`` violates compatibility by several hundred per cent
([verification](@ref remap-verification)):

```@example transport
xs = [0.0, π / 2, π, 4.0]
lifts = [admissible_lift(x, 1.5) for x in xs]
J(x) = cosine_profile(x)
R = [lift_compatibility_residual(J, x,
         cotangent_lift_flow(x -> 1 + 0.5cos(x), x -> -0.5sin(x), x, 1.5)...) for x in xs]
(X = first.(lifts), dφ = last.(lifts), W_over_w0 = 1 ./ last.(lifts), R_inadmissible = R,
    V_minus_v = maximum(abs(admissible_lift_matching(x, v, 1.5, 0.01).V - v)
                        for x in xs, v in (-1.3, 0.4, 2.2)),
    half_period = lift_theta(2π) / 2)
```

## Exercises

1. **Frozen-weight Jacobian error.** Show from ``f' = \tilde{n} \, m \, \partial_V(W V) \, W`` that
   dropping the velocity derivative ``V \partial_V W`` introduces a relative pointwise error of
   ``V \partial_V \ln W / (1 + V \partial_V \ln W)`` in ``f'``. Evaluate this formula for the
   weight field ``W(X, V) = 1 + 0.3\cos X + 0.2\tanh V`` used above and compare its size against
   [`cumulative_current_error`](@ref) (and its sign against the signed numerator inside
   [`cumulative_current_error`](@ref)).
2. **Momentum-dependent admissible generators.** Apply the admissible-generator proposition to a
   pure shear Hamiltonian ``h(x, p) = b(p)`` with ``b(0) = 0``. Show that every such shear is
   admissible when ``n = n(p)`` is spatially uniform, and derive the condition
   ``\partial_x \int_{\pm p > 0} p \, b'(p) \, n(x, p) \, \mathrm{d}p = 0`` for a spatially varying
   canonical density.
3. **Asymmetric non-separable current profiles.** Consider the shifted Maxwellian
   ``f(x, v) = (1 + 0.3\cos x) \exp(-(v - 0.3\sin x)^2 / 2) / \sqrt{2\pi}``. Compute
   ``J_+^f(x)`` and ``J_-^f(x)`` analytically in terms of ``\operatorname{erf}``, show that
   ``J_+^f(x) / |J_-^f(x)|`` depends on ``x`` (so no cotangent lift ``h = p \, a(x)`` is
   admissible), and compare the cell averages of ``J_\pm^f`` against [`DensityTarget`](@ref) via
   [`cell_current_total`](@ref).

## Where to go next

The [algorithm](@ref remap-matching) page discretises current-quantile matching for both
[`SeparableMaxwellianTarget`](@ref) and [`DensityTarget`](@ref) and works through a five-marker
example; the [detailed examples](@ref remap-transport-example) page tests the admissible and
inadmissible lifts on ``2 \times 10^5`` markers; and
[limitations and higher dimensions](@ref remapping-higher-dimensions) derives the ``d``-dimensional
ray-matching identity.
