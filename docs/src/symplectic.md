# Canonical structure of weighted markers

This chapter derives the Hamiltonian and presymplectic geometry of weighted particle-in-cell
markers from first principles and characterises every redistribution that preserves it. Starting
from Low's phase-space action, we derive the discrete marker Lagrangian, Hamilton's equations,
and Noether momentum conservation; review exterior calculus in matrix form; compute the
presymplectic pullback ``\omega_N`` and its gauge kernel; and prove the
[factorisation lemma](@ref factorisation-lemma): a redistribution is symplectic if and only if it
is a canonical map of positions and momenta followed by a free choice of new weights. A
hand-calculable 2-marker gauge step and graduate exercises close the chapter. The
[next chapter](@ref obstructions) determines what such maps can and cannot achieve.

```@meta
CurrentModule = ParticleRemapping
```

## [Weighted markers](@id weighted-markers)

Consider ``N`` markers, ``a = 1, \dots, N``, of one species with mass ``m > 0`` and charge
``q``. Marker ``a`` carries a position ``x_a`` in the spatial domain ``\Omega_x`` (either
``\mathbb{R}^d`` or the periodic torus ``\mathbb{T}^d``), a velocity ``v_a \in \mathbb{R}^d``,
and a positive weight ``w_a > 0``. The ensemble represents the phase-space density
``f_N = \sum_{a=1}^N w_a \, \delta(x - x_a) \, \delta(v - v_a)``, with total weight
``W = \sum_{a=1}^N w_a``, total momentum ``P = m \sum_{a=1}^N w_a v_a``, and kinetic energy
``K = \frac{1}{2} m \sum_{a=1}^N w_a |v_a|^2``.

In `ParticleRemapping.jl`, an ensemble is stored as a [`Markers`](@ref) struct: length-``N``
vectors `x`, `v`, `w` for ``d = 1``, or ``d \times N`` matrices `x`, `v` paired with a
length-``N`` vector `w`. The functions [`momentum`](@ref), [`canonical`](@ref),
[`from_canonical`](@ref), [`total_weight`](@ref), [`total_momentum`](@ref), and
[`kinetic_energy`](@ref) compute the canonical coordinates and ensemble invariants:

```@example symplectic
using ParticleRemapping
mk = Markers([0.3, 1.2, 2.0], [0.5, -1.0, 2.0], [0.2, 0.5, 0.3]; m = 2.0)
(p = momentum(mk), P = total_momentum(mk), kinetic = kinetic_energy(mk))
```

### Grid moments in one dimension

The ``1\text{D}1\text{V}`` constructions evaluate macroscopic fields on a uniform periodic grid
of ``N_g`` nodes ``x_i = (i - 1) \Delta x``, ``\Delta x = L / N_g``, on ``[0, L)``. The linear
B-spline (hat) shape functions ``S_i`` are supported on ``[x_{i-1}, x_{i+1}]``; on the cell
``[x_i, x_{i+1})``, the only two non-zero basis functions are

```math
S_i(x) = 1 - \frac{x - x_i}{\Delta x} , \qquad S_{i+1}(x) = \frac{x - x_i}{\Delta x} ,
```

with ``i + 1`` taken modulo ``N_g``. Because ``\sum_{i=1}^{N_g} S_i(x) \equiv 1`` (partition of
unity), the grid velocity moments

```math
\mathcal{M}_i^{(k)} = \sum_{a=1}^{N} w_a \, S_i(x_a) \, v_a^k ,
\qquad i = 1, \dots, N_g , \quad k = 0, 1, 2, \dots
```

satisfy ``\sum_{i=1}^{N_g} \mathcal{M}_i^{(k)} = \sum_{a=1}^N w_a v_a^k``. In particular,
``\rho_i = q \mathcal{M}_i^{(0)}`` is the nodal charge, ``j_i = q \mathcal{M}_i^{(1)}`` is the
nodal current, and ``\frac{m}{2} \mathcal{M}_i^{(2)}`` is the nodal kinetic energy. The package
represents the grid by [`PeriodicGrid`](@ref) and evaluates the moments with
[`grid_moment`](@ref):

```@example symplectic
using Random
Random.seed!(1)
grid = PeriodicGrid(2π, 8)
mk = Markers(2π .* rand(200), randn(200), 0.5 .+ rand(200); m = 1.0)
# partition of unity: nodal moments sum to marker totals
sum(grid_moment(grid, mk, 2)) ≈ sum(mk.w .* mk.v .^ 2)
```

## [The Lagrangian and the canonical coordinates](@id canonical-coordinates)

The canonical structure of weighted markers follows directly from the variational formulation of
the Vlasov–Poisson and Vlasov–Maxwell systems [Low:1958, SquireQinTang:2012,
EvstatievShadwick:2013, BottinoSonnendrucker:2015, Kraus:2017gempic](@cite). In the phase-space
action of [Low:1958](@citet), a continuum plasma with initial distribution ``f_0(x_0, v_0)`` in
an electrostatic potential ``\phi(x, t)`` has the action functional

```math
\mathcal{S}[x, v, \phi]
= \int_{t_0}^{t_1} \!\left[
    \iint f_0(x_0, v_0) \Big( m \, v \cdot \dot{x} - \tfrac{1}{2} m |v|^2 - q \, \phi(x) \Big)
    \, \mathrm{d}x_0 \, \mathrm{d}v_0
    + \frac{\varepsilon_0}{2} \int_{\Omega_x} |\nabla_x \phi|^2 \, \mathrm{d}x
\right] \mathrm{d}t .
```

Substituting the discrete Klimontovich measure
``f_0(x_0, v_0) \approx \sum_{a=1}^N w_a \, \delta(x_0 - x_{a,0}) \, \delta(v_0 - v_{a,0})``
integrates out the initial labels ``(x_0, v_0)`` and yields the discrete weighted-marker
Lagrangian (for a given potential ``\phi``, or coupled to a finite-element field energy):

```math
L(x, \dot{x}, v; w) = \sum_{a=1}^{N} w_a \Big( m \, v_a \cdot \dot{x}_a
- \tfrac{1}{2} m |v_a|^2 - q \, \phi(x_a) \Big) .
```

### Euler–Lagrange variation, canonical momenta, and Noether's theorem

Computing the first variation of ``\int_{t_0}^{t_1} L(x, \dot{x}, v; w) \, \mathrm{d}t`` with
respect to ``v_a`` and ``x_a`` at fixed weights ``w_a > 0`` gives

```math
\delta \int_{t_0}^{t_1} L \, \mathrm{d}t
= \int_{t_0}^{t_1} \sum_{a=1}^{N} \left[
    m w_a (\dot{x}_a - v_a) \cdot \delta v_a
    - \left( \frac{\mathrm{d}}{\mathrm{d}t}(m w_a v_a) + q w_a \nabla_x \phi(x_a) \right) \cdot \delta x_a
\right] \mathrm{d}t
+ \left[ \sum_{a=1}^{N} m w_a v_a \cdot \delta x_a \right]_{t_0}^{t_1} .
```

Three structural facts follow immediately from this single variation:

1. **Equations of motion.** Requiring the interior integral to vanish for arbitrary
   ``\delta v_a`` and ``\delta x_a`` with ``w_a > 0`` yields ``\dot{x}_a = v_a`` and
   ``\frac{\mathrm{d}}{\mathrm{d}t}(m w_a v_a) = q w_a E(x_a)`` with ``E = -\nabla_x \phi``.
2. **Poincaré–Cartan one-form and canonical coordinates.** The boundary term identifies the
   conjugate momenta ``p_a = \partial L / \partial \dot{x}_a`` and the Poincaré–Cartan one-form
   ``\vartheta``:
   ```math
   p_a = m \, w_a \, v_a , \qquad
   \vartheta = \sum_{a=1}^{N} \frac{\partial L}{\partial \dot{x}_a} \cdot \mathrm{d}x_a
   = \sum_{a=1}^{N} p_a \cdot \mathrm{d}x_a .
   ```
   Its negative exterior derivative defines the canonical symplectic two-form on ``(x, p)``:
   ```math
   \omega = -\mathrm{d}\vartheta = \sum_{a=1}^{N} \mathrm{d}x_a \wedge \mathrm{d}p_a
   = \sum_{a=1}^{N} \sum_{i=1}^{d} \mathrm{d}x_a^i \wedge \mathrm{d}p_{a,i} .
   ```
   Eliminating ``v_a = p_a / (m w_a)`` via the Legendre transform gives the ensemble Hamiltonian
   ```math
   H(x, p; w) = \sum_{a=1}^{N} \frac{|p_a|^2}{2 m w_a} + U(x; w) ,
   ```
   where ``U(x; w)`` collects the potential and self-consistent field energy (for a
   ``1\text{D}1\text{V}`` PIC grid potential ``\phi_h = \sum_i \phi_i S_i``, ``U`` depends on
   the markers solely through the nodal charge ``\rho_i``, with
   ``\partial U / \partial \rho_i = \phi_i``). Hamilton's equations read
   ```math
   \dot{x}_a = \frac{\partial H}{\partial p_a} = \frac{p_a}{m w_a} = v_a , \qquad
   \dot{p}_a = -\frac{\partial H}{\partial x_a} = q \, w_a \, E(x_a) .
   ```
   Dividing the second equation by ``m w_a`` recovers ``\dot{v}_a = (q/m) E(x_a)``: the physical
   acceleration in ``(x, v)`` is independent of ``w_a``, yet the canonical momentum ``p_a`` and
   the symplectic structure ``\omega`` depend explicitly on the weights [Kraus:2017gempic](@cite).
3. **Noether's theorem for total momentum.** Consider the continuous spatial translation group
   ``\mathbb{R}^d`` acting by ``x_a \mapsto x_a + \epsilon c`` (``c \in \mathbb{R}^d``), with
   infinitesimal generator ``\delta x_a = c``, ``\delta v_a = 0``. Whenever the potential energy
   ``U(x; w)`` is translation-invariant (``\sum_a \nabla_{x_a} U = 0``), the Lagrangian satisfies
   ``\left.\frac{\mathrm{d}}{\mathrm{d}\epsilon}\right|_{\epsilon=0} L(x + \epsilon c, \dot{x}, v; w) = 0``.
   Evaluating the variation along any solution therefore leaves only the boundary term,
   ```math
   \frac{\mathrm{d}}{\mathrm{d}t} \left( \sum_{a=1}^{N} p_a \cdot c \right) = 0
   \qquad \forall c \in \mathbb{R}^d ,
   ```
   proving that the momentum map
   ```math
   P = \sum_{a=1}^{N} p_a = m \sum_{a=1}^{N} w_a v_a
   ```
   is conserved identically. Requirement (R2) of [Background](@ref requirements) asks every
   redistribution to preserve this same Noether invariant.

!!! info "Definition (ensemble phase space)"
    The *single-marker phase space* is ``\mathcal{M}`` (``\mathbb{T}^d \times \mathbb{R}^d`` or
    ``\mathbb{R}^{2d}``) with points ``\zeta = (\xi, \eta)``. The *ensemble phase space* is
    ``\mathcal{Z} = \mathcal{M}^N`` with points ``z = (z_1, \dots, z_N)``,
    ``z_a = (x_a, p_a)``, equipped with the canonical two-form ``\omega``. The weights
    ``w = (w_1, \dots, w_N)`` are parameters of the Hamiltonian ``H(x, p; w)``, not coordinates
    of ``\mathcal{Z}``. In matrix form, Hamilton's equations read
    ``\dot{z}_a = \mathbb{J} \nabla_{z_a} H`` with
    ``\mathbb{J} = \begin{pmatrix} 0 & I \\ -I & 0 \end{pmatrix}`` ([`canonical_J`](@ref)).

## Exterior calculus in matrix form

Throughout this manual we move freely between coordinate-free differential forms and explicit
Jacobian matrices that can be verified numerically [HairerLubichWanner:2006,
MarsdenWest:2001](@cite). Five rules provide the complete dictionary on a manifold with local
coordinates ``y \in \mathbb{R}^M``:

1. **Two-forms and the wedge product.** A differential two-form
   ``\alpha = \frac{1}{2} \sum_{i,j=1}^M A_{ij}(y) \, \mathrm{d}y^i \wedge \mathrm{d}y^j`` is
   skew-symmetric (``\mathrm{d}y^i \wedge \mathrm{d}y^j = -\mathrm{d}y^j \wedge \mathrm{d}y^i``)
   and is represented uniquely by the skew-symmetric matrix ``A(y) = -A(y)^{\mathsf{T}}`` through
   the bilinear pairing ``\alpha_y(u, w) = u^{\mathsf{T}} A(y) w`` on tangent vectors
   ``u, w \in \mathbb{R}^M``. For canonical coordinates ``z = (x, p)``,
   ``(\mathrm{d}x \wedge \mathrm{d}p)(u, w) = u^x \cdot w^p - u^p \cdot w^x = u^{\mathsf{T}} \mathbb{J} w``,
   so ``\omega`` has constant matrix ``\mathbb{J}``.
2. **Pullback along a map.** Given a smooth map ``\bar{y} = \Phi(y)`` with Jacobian matrix
   ``D\Phi(y)``, the pullback ``\Phi^* \alpha`` acts on tangent vectors by
   ``(\Phi^* \alpha)_y(u, w) = \alpha_{\Phi(y)}\big(D\Phi(y) u, D\Phi(y) w\big)``, so its
   representing matrix is ``D\Phi(y)^{\mathsf{T}} A(\Phi(y)) D\Phi(y)``. Hence a canonical map
   ``\Phi : \mathcal{Z} \to \mathcal{Z}`` satisfies ``\Phi^* \omega = \omega`` if and only if
   ```math
   D\Phi(z)^{\mathsf{T}} \mathbb{J} D\Phi(z) = \mathbb{J} ,
   ```
   and a redistribution ``\mathcal{R}`` preserves a state-dependent form ``\omega_N`` (with
   matrix ``\Omega(y)``) if and only if
   ``D\mathcal{R}(y)^{\mathsf{T}} \Omega(\mathcal{R}(y)) D\mathcal{R}(y) = \Omega(y)``.
3. **Exterior derivative and ``\mathrm{d}^2 = 0``.** The exterior derivative ``\mathrm{d}`` maps
   ``k``-forms to ``(k + 1)``-forms via the product rule and always satisfies ``\mathrm{d}^2 = 0``.
   A form ``\alpha`` is *closed* if ``\mathrm{d}\alpha = 0`` and *exact* if ``\alpha = \mathrm{d}\beta``.
   Every exact form is closed; conversely, by the Poincaré lemma every closed form is *locally*
   exact, while global exactness requires vanishing periods around non-contractible cycles (a
   distinction that matters directly on the periodic torus ``\mathbb{T}^d``).
4. **Interior product (contraction).** Contracting a two-form ``\alpha`` with a vector field
   ``\xi`` produces the one-form ``(\iota_\xi \alpha)(\eta) = \alpha(\xi, \eta)``, which in
   coordinates has row vector ``\xi^{\mathsf{T}} A(y)``. A vector field lies in the kernel
   ``\ker \alpha`` (``\iota_\xi \alpha = 0``) if and only if ``A(y) \xi(y) = 0``.
5. **Cartan's magic formula.** The Lie derivative ``\mathcal{L}_X`` measures the infinitesimal
   change of a differential form along the flow of a vector field ``X`` and obeys
   ```math
   \mathcal{L}_X = \mathrm{d}\iota_X + \iota_X \mathrm{d} .
   ```
   Whenever a two-form ``\alpha`` is closed (``\mathrm{d}\alpha = 0``), the flow of ``X``
   preserves ``\alpha`` if and only if ``\mathcal{L}_X \alpha = \mathrm{d}(\iota_X \alpha) = 0``,
   that is, if and only if the one-form ``\iota_X \alpha`` is closed.

## [The presymplectic form on weighted markers](@id presymplectic-form)

A redistribution may change positions, velocities, and weights simultaneously. Its natural
state space is the ``(2d + 1)N``-dimensional manifold of states ``y = (x_a, v_a, w_a)_{a=1}^N``
with ``w_a > 0``. Define the *kinematic projection* onto canonical phase space ``\mathcal{Z}``:

```math
\Pi(x, v, w) = (x, p) , \qquad p_a = m \, w_a \, v_a .
```

Applying Leibniz's rule, ``\mathrm{d}p_a = m (w_a \, \mathrm{d}v_a + v_a \, \mathrm{d}w_a)``,
pulls the canonical symplectic form back to the state space:

```math
\omega_N = \Pi^* \omega
= \sum_{a=1}^{N} m \big( w_a \, \mathrm{d}x_a \wedge \mathrm{d}v_a
+ (v_a \cdot \mathrm{d}x_a) \wedge \mathrm{d}w_a \big) .
```

Because ``\mathrm{d}\omega_N = \Pi^*(\mathrm{d}\omega) = 0``, ``\omega_N`` is closed, but since
the state space has dimension ``(2d + 1)N`` while ``\mathcal{Z}`` has dimension ``2dN``,
``\omega_N`` is degenerate (**presymplectic**) with rank ``2dN``. A smooth redistribution
``\mathcal{R} : (x, v, w) \mapsto (\bar{x}, \bar{v}, \bar{w})`` with ``\bar{w} > 0`` is
*symplectic* when ``\mathcal{R}^* \omega_N = \omega_N``.

For ``1\text{D}1\text{V}`` states packed as ``(x_1, v_1, w_1, x_2, \dots)``, the skew-symmetric
matrix of ``\omega_N`` is returned by [`presymplectic_matrix`](@ref). It matches the explicit
pullback ``D\Pi^{\mathsf{T}} \mathbb{J} D\Pi``
([`kinematic_pullback`](@ref ParticleRemapping.Redistribution.kinematic_pullback)) to machine
zero with automatic differentiation and to round-off with fourth-order central differences
(because ``\Pi`` is quadratic, the finite-difference truncation error vanishes identically):

```@example symplectic
using LinearAlgebra
y0 = [0.4, -0.8, 0.25, 1.9, 1.3, 0.40]          # (x₁, v₁, w₁, x₂, v₂, w₂)
Ω = presymplectic_matrix(y0; m = 1.7)
Ω_fd = kinematic_pullback(y0; m = 1.7, jacobian = (F, y) -> fd_jacobian(F, y; order = 4))
(automatic = norm(kinematic_pullback(y0; m = 1.7) - Ω), differences = norm(Ω_fd - Ω),
 rank = rank(Ω))
```

### [The kernel: the gauge direction](@id kernel-gauge)

To identify the ``N``-dimensional kernel of ``\omega_N``, contract it with an arbitrary tangent
vector
``\xi = \sum_a \big(\xi^x_a \cdot \nabla_{x_a} + \xi^v_a \cdot \nabla_{v_a} + \xi^w_a \partial_{w_a}\big)``:

```math
\iota_\xi \omega_N = \sum_{a=1}^{N} m \Big(
    \xi^x_a \cdot (w_a \, \mathrm{d}v_a + v_a \, \mathrm{d}w_a)
    - (w_a \xi^v_a + v_a \xi^w_a) \cdot \mathrm{d}x_a
\Big) .
```

Since ``w_a > 0``, ``\iota_\xi \omega_N = 0`` if and only if ``\xi^x_a = 0`` and
``w_a \xi^v_a + v_a \xi^w_a = 0`` for every ``a``. Consequently,
``\ker \omega_N = \ker \mathrm{d}\Pi`` has dimension ``N`` and is spanned by the **Euler scaling
fields**

```math
\xi_a = w_a \frac{\partial}{\partial w_a} - v_a \cdot \nabla_{v_a} ,
\qquad \xi_a(p_b) = m \, \delta_{ab} \, (w_a v_a - v_a w_a) = 0 .
```

Integrating ``\dot{w}_a = w_a``, ``\dot{v}_a = -v_a`` over flow parameter ``s`` gives
``(v_a, w_a) \mapsto (e^{-s} v_a, e^{s} w_a)``. Setting ``\lambda_a = e^{-s} > 0`` yields the
rescaling ``(v_a, w_a) \mapsto (\lambda_a v_a, w_a / \lambda_a)`` along the hyperbola
``w_a v_a = p_a / m`` at fixed canonical momentum. The fibres
``\Pi^{-1}(x, p) = \{ (x, p / (m w), w) : w \in \mathbb{R}_{>0}^N \}`` are connected.
[`euler_scaling_fields`](@ref ParticleRemapping.Redistribution.euler_scaling_fields) assembles
these ``N`` fields as columns of a matrix, and ``\Omega`` annihilates every column:

```@example symplectic
norm(Ω * euler_scaling_fields(y0))
```

```@example symplectic
using CairoMakie
plot_gauge_orbits()
```

Panel (a) shows the hyperbolae ``w v = p / m`` traced by the gauge direction, marking the images
of ``(v, w) = (1, 1)`` under stretches ``\lambda = 1/2, 1, 2``; panel (b) shows the
``(x, v)`` cell of one marker under the same stretches, whose area scales by ``\lambda`` while
its weight scales by ``1 / \lambda``.

## [The factorisation lemma](@id factorisation-lemma)

The kernel computation yields a complete structural classification of symplectic redistributions.

!!! info "Lemma (factorisation)"
    Let ``\mathcal{R}`` be a smooth map of the marker state space such that
    ``\mathrm{d}(\Pi \circ \mathcal{R})`` has full rank ``2Nd`` everywhere. Then
    ``\mathcal{R}^* \omega_N = \omega_N`` if and only if there exists a canonical map
    ``\psi : (\mathcal{Z}, \omega) \to (\mathcal{Z}, \omega)`` satisfying
    ``\Pi \circ \mathcal{R} = \psi \circ \Pi``. The output weights are completely unrestricted:
    ``\bar{w} = \bar{W}(x, v, w)`` may be any smooth positive function of the state, and the
    output velocities are fixed uniquely by ``\bar{v}_a = \bar{p}_a / (m \bar{w}_a)`` with
    ``(\bar{x}, \bar{p}) = \psi(x, p)``.

!!! details "Proof"
    *Sufficiency.* If ``\Pi \circ \mathcal{R} = \psi \circ \Pi`` with ``\psi^* \omega = \omega``,
    functoriality of the pullback gives
    ``\mathcal{R}^* \omega_N = \mathcal{R}^* \Pi^* \omega = (\Pi \circ \mathcal{R})^* \omega
    = (\psi \circ \Pi)^* \omega = \Pi^* \psi^* \omega = \Pi^* \omega = \omega_N``.

    *Necessity.* Assume ``\mathcal{R}^* \omega_N = \omega_N``, pick any
    ``\xi \in \ker \mathrm{d}\Pi(y)``, and let ``\eta`` be any tangent vector at ``y``. Then
    ```math
    \omega\big(\mathrm{d}(\Pi \circ \mathcal{R})\xi, \, \mathrm{d}(\Pi \circ \mathcal{R})\eta\big)
    = (\mathcal{R}^* \omega_N)(\xi, \eta) = \omega_N(\xi, \eta) = 0 .
    ```
    Because ``\mathrm{d}(\Pi \circ \mathcal{R})`` has full rank ``2Nd``, the vector
    ``\mathrm{d}(\Pi \circ \mathcal{R})\eta`` spans the entire tangent space of ``\mathcal{Z}``.
    By non-degeneracy of ``\omega``, ``\mathrm{d}(\Pi \circ \mathcal{R})\xi = 0``. Hence
    ``\Pi \circ \mathcal{R}`` is locally constant along the connected fibres of ``\Pi``, so it
    descends to a well-defined map ``\psi`` with ``\Pi \circ \mathcal{R} = \psi \circ \Pi``.
    Using the smooth global section ``\sigma(x, p) = (x, p/m, 1)`` of ``\Pi``, we write
    ``\psi = \Pi \circ \mathcal{R} \circ \sigma``, which is smooth. Finally,
    ``\Pi^*(\psi^* \omega - \omega) = \mathcal{R}^* \omega_N - \omega_N = 0``, and because
    ``\Pi`` is a surjective submersion, ``\Pi^*`` is injective on differential forms, proving
    ``\psi^* \omega = \omega``. The weights enter solely as the fibre coordinate and are
    therefore free.

Every symplectic redistribution therefore factors into a canonical map ``\psi`` on ``(x, p)``
followed by a choice of new weights ``\bar{W}`` at the new momenta. The four constructions of
the manual are four systematic choices of ``(\psi, \bar{W})`` ([the constructions](@ref constructions)).

## [Three forms of the symplecticity condition](@id symplecticity-conditions)

Depending on whether input weights are varied, held fixed, or evolved continuously in a
pseudo-time ``\tau``, the symplecticity condition takes three equivalent working forms.

!!! info "Proposition (three forms of the condition)"
    1. **Full state space.** ``\mathcal{R}^* \omega_N = \omega_N`` on all states if and only if
       ``(\bar{x}, \bar{p}) = \psi(x, p)`` for a canonical map ``\psi`` depending on
       ``(x, v, w)`` only through ``(x, p)``, together with any positive weight rule
       ``\bar{w}_a = \bar{W}_a(x, v, w) > 0`` and ``\bar{v}_a = \bar{p}_a / (m \bar{w}_a)``.
    2. **Leaf of constant input weights.** Restricted to the leaf
       ``L_w = \{(x, v, w) : w \text{ fixed}\}``, ``\mathcal{R}|_{L_w}`` preserves
       ``\omega_N|_{L_w} = m \sum_a w_a \, \mathrm{d}x_a \wedge \mathrm{d}v_a`` if and only if
       ``(\bar{x}, \bar{p}) = \psi_w(x, p)`` for a canonical map ``\psi_w`` that may depend
       parametrically on ``w``, with ``\bar{v}_a = \bar{p}_a / (m \bar{w}_a)``.
    3. **Pseudo-time flow.** The flow of a smooth vector field ``X`` on the state space
       preserves ``\omega_N`` if and only if ``(\dot{x}, \dot{p})`` is independent of ``w`` and
       defines a *locally Hamiltonian* vector field on ``(\mathcal{Z}, \omega)`` (that is,
       ``\mathrm{d}(\iota_X \omega_N) = 0``), while the weight rates ``\gamma_a = \dot{w}_a``
       are arbitrary functions of the state. On ``\mathcal{M} = \mathbb{R}^{2d}`` (or on
       ``\mathcal{M} = \mathbb{T}^d \times \mathbb{R}^d`` whenever the periods / flux of
       ``\iota_X \omega`` along the ``d`` non-contractible cycles of ``\mathbb{T}^d`` vanish,
       i.e. an *exact* symplectic flow), there exists a global periodic generator
       ``\mathcal{G}_\tau(x, p)`` such that
       ```math
       \frac{\mathrm{d}x_a}{\mathrm{d}\tau} = \frac{\partial \mathcal{G}_\tau}{\partial p_a} , \qquad
       \frac{\mathrm{d}w_a}{\mathrm{d}\tau} = \gamma_a , \qquad
       \frac{\mathrm{d}v_a}{\mathrm{d}\tau} = -\frac{1}{m w_a} \frac{\partial \mathcal{G}_\tau}{\partial x_a}
                                              - \frac{\gamma_a}{w_a} \, v_a .
       ```
       The final term ``-(\gamma_a / w_a) v_a`` is the *weight-recoil acceleration*: it adjusts
       ``v_a`` in step with ``w_a`` so that
       ``\mathrm{d}p_a / \mathrm{d}\tau = -\partial \mathcal{G}_\tau / \partial x_a``.

!!! details "Proof"
    *Part 1.* Direct restatement of the factorisation lemma.

    *Part 2.* For fixed ``w > 0``, ``\Pi_w = \Pi|_{L_w} : (x, v) \mapsto (x, m w v)`` is a
    diffeomorphism onto ``\mathcal{Z}`` with ``\omega_N|_{L_w} = \Pi_w^* \omega``. Setting
    ``\psi_w = (\Pi \circ \mathcal{R})|_{L_w} \circ \Pi_w^{-1}`` gives
    ``(\mathcal{R}|_{L_w})^* \omega_N = \Pi_w^* \psi_w^* \omega``, which equals
    ``\Pi_w^* \omega`` if and only if ``\psi_w^* \omega = \omega``, with no restriction on how
    ``\psi_w`` depends on ``w``.

    *Part 3.* Work in coordinates ``(x, p, w)``, where ``\omega_N = \sum_a \mathrm{d}x_a \wedge
    \mathrm{d}p_a`` has no ``\mathrm{d}w`` components. Contracting with ``X`` yields
    ```math
    \iota_X \omega_N = \sum_{a=1}^{N} \big( \dot{x}_a \cdot \mathrm{d}p_a - \dot{p}_a \cdot \mathrm{d}x_a \big) ,
    ```
    where ``\dot{x}_a = \mathrm{d}x_a(X)`` and ``\dot{p}_a = \mathrm{d}p_a(X)``. By Cartan's
    magic formula and ``\mathrm{d}\omega_N = 0``, invariance is equivalent to
    ``\mathcal{L}_X \omega_N = \mathrm{d}(\iota_X \omega_N) = 0``. Collecting the
    ``\mathrm{d}w_b \wedge \mathrm{d}p_a`` and ``\mathrm{d}w_b \wedge \mathrm{d}x_a``
    components of ``\mathrm{d}(\iota_X \omega_N) = 0`` forces
    ``\partial_{w_b} \dot{x}_a = 0`` and ``\partial_{w_b} \dot{p}_a = 0``, so ``(\dot{x}, \dot{p})``
    descends to a vector field on ``\mathcal{Z}`` independent of ``w``, while the weight rates
    ``\gamma_a = \mathrm{d}w_a(X)`` drop out completely.

    The remaining condition states that the one-form
    ``\alpha = \sum_a (\dot{x}_a \cdot \mathrm{d}p_a - \dot{p}_a \cdot \mathrm{d}x_a)`` on
    ``\mathcal{Z}`` is closed (``\mathrm{d}\alpha = 0``). By the Poincaré lemma, ``\alpha`` is
    *locally* exact, so ``(\dot{x}, \dot{p})`` is locally Hamiltonian. On
    ``\mathcal{M} = \mathbb{R}^{2d}``, ``H^1(\mathbb{R}^{2d}; \mathbb{R}) = 0`` and every closed
    one-form is globally exact. On the periodic phase space ``\mathcal{M} = \mathbb{T}^d \times \mathbb{R}^d``,
    however, the first de Rham cohomology is non-trivial,
    ``H^1(\mathbb{T}^d; \mathbb{R}) \cong \mathbb{R}^d \neq 0`` (and hence
    ``H^1(\mathcal{Z}; \mathbb{R}) \cong \mathbb{R}^{Nd}``). A closed one-form ``\alpha`` is
    therefore globally exact — admitting a single-valued periodic Hamiltonian
    ``\mathcal{G}_\tau(x, p)`` with ``\alpha = \mathrm{d}\mathcal{G}_\tau`` — if and only if its
    periods (flux) around every non-contractible loop of ``\mathbb{T}^d`` vanish (for instance, a
    constant force ``\dot{x}_a = 0, \dot{p}_a = b \neq 0`` has ``\alpha = -b \cdot \mathrm{d}x``,
    which is closed with non-zero period ``-b L`` and no periodic generator). When ``\alpha =
    \mathrm{d}\mathcal{G}_\tau``, differentiating ``v_a = p_a / (m w_a)`` yields
    ``\dot{v}_a = \dot{p}_a / (m w_a) - (\gamma_a / w_a) v_a``. Reading the calculation in reverse
    proves sufficiency.

Form 2 is what constructions use when they build ``\psi_w`` at fixed input weights (as in
[weight-dependent Hamiltonians](@ref weight-dependent-hamiltonians));
[Parameters that depend on the state](@ref state-dependent-parameters) analyses how parameter
dependence interacts with the full-space condition. The [structural suites](@ref sliced-suites)
verify all three forms numerically with ForwardDiff Jacobians and negative controls that omit
the recoil term or read ``w`` at fixed ``(x, p)``.

## [The gauge step](@id gauge-step)

Every symplectic redistribution decomposes into a canonical map ``\psi`` on ``(x, p)`` followed
by a **gauge step** along ``\ker \omega_N``:

```math
G_\lambda : (x_a, v_a, w_a) \mapsto \left( x_a, \; \lambda_a v_a, \; \frac{w_a}{\lambda_a} \right) ,
\qquad \lambda_a > 0 .
```

The gauge step leaves ``(x, p)`` unchanged identically:
``\bar{p}_a = m (w_a / \lambda_a) (\lambda_a v_a) = p_a``, regardless of what ``\lambda_a``
depends on. Therefore ``\Pi \circ G_\lambda = \Pi`` and ``G_\lambda^* \omega_N = \omega_N`` for
*every* positive function ``\lambda(x, v, w) > 0``, **even when ``\lambda`` depends on the
entire ensemble**. It conserves total momentum ``P`` automatically, and it is the only factor
that changes phase-space volume in ``(x, v)``: at fixed ``\lambda_a``, the single-marker
Jacobian of ``(x_a, v_a) \mapsto (x_a, \lambda_a v_a)`` equals ``\lambda_a^d``, scaling the
marker's ``(x, v)``-volume by ``\lambda_a^d`` while scaling its weight by ``1 / \lambda_a``.

Equivalently, specifying new positive weights ``\bar{w}_a`` at fixed ``(x_a, p_a)`` fixes the
stretches ``\lambda_a = w_a / \bar{w}_a`` and the new velocities

```math
\bar{v}_a = \frac{p_a}{m \bar{w}_a} = \frac{w_a}{\bar{w}_a} \, v_a ,
```

changing the kinetic energy from ``K = \sum_a |p_a|^2 / (2 m w_a)`` to
``\bar{K} = \sum_a |p_a|^2 / (2 m \bar{w}_a) = \sum_a \lambda_a K_a`` (where
``K_a = \frac{1}{2} m w_a |v_a|^2``). By contrast, changing weights at fixed *velocity* sends
``p_a \mapsto (\bar{w}_a / w_a) p_a``, which violates ``\mathcal{R}^* \omega_N = \omega_N``
whenever ``\bar{w}_a`` depends on ``(x, v)``.

### Worked example: a 2-marker gauge step by hand

Consider ``N = 2`` markers in ``1\text{D}1\text{V}`` with species mass ``m = 2``:

| Marker ``a`` | ``x_a`` | ``v_a`` | ``w_a`` | ``p_a = m w_a v_a`` | ``K_a = \tfrac{1}{2} m w_a v_a^2`` |
|:--|--:|--:|--:|--:|--:|
| 1 | ``0.5`` | ``2.0`` | ``0.25`` | ``1.0`` | ``1.00`` |
| 2 | ``1.5`` | ``-1.0`` | ``0.75`` | ``-1.5`` | ``0.75`` |

The initial invariants are total weight ``W = 0.25 + 0.75 = 1.0``, total momentum
``P = 1.0 + (-1.5) = -0.5``, and kinetic energy ``K = 1.00 + 0.75 = 1.75``.

Apply the non-uniform gauge step with stretches ``\lambda_1 = \tfrac{1}{2}`` (compressing marker
1 toward ``v = 0``) and ``\lambda_2 = 2`` (expanding marker 2 outward):

- **Marker 1:** ``\bar{x}_1 = 0.5``, ``\bar{v}_1 = \tfrac{1}{2}(2.0) = 1.0``,
  ``\bar{w}_1 = 0.25 / \tfrac{1}{2} = 0.50``, so ``\bar{p}_1 = 2 (0.50)(1.0) = 1.0 = p_1`` and
  ``\bar{K}_1 = \lambda_1 K_1 = 0.50``.
- **Marker 2:** ``\bar{x}_2 = 1.5``, ``\bar{v}_2 = 2(-1.0) = -2.0``,
  ``\bar{w}_2 = 0.75 / 2 = 0.375``, so ``\bar{p}_2 = 2 (0.375)(-2.0) = -1.5 = p_2`` and
  ``\bar{K}_2 = \lambda_2 K_2 = 1.50``.

Inspecting the invariants after the gauge step reveals three core lessons:

1. **Canonical momenta and ``\omega_N`` are preserved identically:** ``\bar{p} = (1.0, -1.5) = p``,
   ``\bar{P} = -0.5 = P``, and ``D G_\lambda^{\mathsf{T}} \Omega(\bar{y}) D G_\lambda = \Omega(y)``.
2. **Total weight is not automatically conserved:** ``\bar{W} = 0.50 + 0.375 = 0.875 \neq 1.0``.
   Keeping ``W`` (or nodal charge ``\rho_i``) requires an explicit constraint on ``\lambda``.
3. **Kinetic energy changes linearly in the stretches:** ``\bar{K} = 0.50 + 1.50 = 2.00 \neq 1.75``
   (``\Delta K = +0.25``). [Gauge rezoning](@ref remap-gauge) adds Lagrange multipliers to hold
   grid charge and kinetic energy fixed while staying strictly inside the gauge orbit.

We verify all exact arithmetic and presymplectic pullback invariance with [`gauge_step`](@ref)
and `ForwardDiff`:

```@example symplectic
using ForwardDiff

mk2 = Markers([0.5, 1.5], [2.0, -1.0], [0.25, 0.75]; m = 2.0)
λ2 = [0.5, 2.0]
mk2_bar = gauge_step(mk2, λ2)

y2 = [0.5, 2.0, 0.25, 1.5, -1.0, 0.75]
G2(y) = [y[1], λ2[1] * y[2], y[3] / λ2[1], y[4], λ2[2] * y[5], y[6] / λ2[2]]
DG2 = ForwardDiff.jacobian(G2, y2)
Ω_before = presymplectic_matrix(y2; m = 2.0)
Ω_after = presymplectic_matrix(G2(y2); m = 2.0)

(p_before = momentum(mk2), p_after = momentum(mk2_bar),
 W = (total_weight(mk2), total_weight(mk2_bar)),
 P = (total_momentum(mk2), total_momentum(mk2_bar)),
 K = (kinetic_energy(mk2), kinetic_energy(mk2_bar)),
 pullback_defect = norm(transpose(DG2) * Ω_after * DG2 - Ω_before))
```

Even when the stretch depends nonlinearly on the marker state, [`pullback_residual`](@ref)
(fourth-order central differences with step ``10^{-5}``) vanishes to the finite-difference
truncation floor:

```@example symplectic
λ(z) = 1 + z[1]^2 + sin(z[2]) * z[3]^2 + 0.3z[3]
gauge(z) = [z[1], λ(z) * z[2], z[3] / λ(z)]
pullback_residual(gauge, [0.3, -1.2, 0.8]; m = 1.7)
```

## [Kicks, drifts and cotangent lifts](@id elementary-canonical-maps)

Three families of elementary canonical maps on ``\mathcal{Z}`` supply the building blocks for
every construction in this manual:

- **Coupled kicks:** ``p_a \mapsto p_a + \nabla_{x_a} \chi(x_1, \dots, x_N)`` at fixed ``x``
  (time-one flow of ``H(x, p) = -\chi(x)``).
- **Coupled drifts:** ``x_a \mapsto x_a + \nabla_{p_a} \eta(p_1, \dots, p_N)`` at fixed ``p``
  (time-one flow of ``H(x, p) = \eta(p)``).
- **Cotangent lifts:** given a smooth diffeomorphism ``\varphi : \Omega_x \to \Omega_x``, the
  lifted map ``\bar{x}_a = \varphi(x_a)``, ``\bar{p}_a = D\varphi(x_a)^{-\mathsf{T}} p_a``
  preserves ``\vartheta`` and therefore ``\omega``. In one dimension,
  ```math
  \mathrm{d}\bar{x}_a \wedge \mathrm{d}\bar{p}_a
  = \varphi'(x_a) \, \mathrm{d}x_a \wedge
    \left( \frac{\mathrm{d}p_a}{\varphi'(x_a)} - \frac{p_a \varphi''(x_a)}{\varphi'(x_a)^2} \, \mathrm{d}x_a \right)
  = \mathrm{d}x_a \wedge \mathrm{d}p_a .
  ```
  Exchanging the roles of ``x`` and ``p`` gives the momentum cotangent lift of the gradient of a
  convex potential in ``p``; [Sliced redistribution](@ref sliced-overview) composes both.

By the factorisation lemma, composing a kick and a drift followed by any positive weight rule
preserves ``\omega_N``, as does a spatial cotangent lift paired with ``\bar{w}_a = w_a / \varphi'(x_a)``
(which keeps ``\bar{v}_a = v_a``):

```@example symplectic
m = 1.7
function kick_drift_reweight(z)
    x, v, w = z
    P = m * w * v - sin(x)                 # kick with χ = cos x
    X = x + P^3 / 5                        # drift with η = p⁴/20
    W = 0.5 + x^2 + w * cos(v)^2           # arbitrary positive weight
    [X, P / (m * W), W]
end
φ(x) = x + 0.3sin(x)
lift(z) = [φ(z[1]), z[2], z[3] / (1 + 0.3cos(z[1]))]
(pullback_residual(kick_drift_reweight, [1.1, 0.4, 2.5]; m),
    pullback_residual(lift, [1.1, 0.4, 2.5]; m))
```

## Exercises

1. **Cotangent lift in matrix form.** Compute the ``2 \times 2`` Jacobian ``D\Phi(x, p)`` of the
   ``1\text{D}1\text{V}`` spatial cotangent lift ``\Phi(x, p) = (\varphi(x), p / \varphi'(x))``
   for a smooth diffeomorphism ``\varphi`` with ``\varphi'(x) > 0``. Verify directly that
   ``D\Phi^{\mathsf{T}} \mathbb{J} D\Phi = \mathbb{J}``, and show that choosing
   ``\bar{w} = w / \varphi'(x)`` is the unique positive weight rule that preserves velocity
   ``\bar{v} = v``.
2. **Locally versus globally Hamiltonian flows on ``\mathbb{T}^1 \times \mathbb{R}``.** Consider
   the constant-force vector field ``X = b \, \partial_p`` (``\dot{x} = 0``, ``\dot{p} = b \neq 0``)
   on the periodic cylinder ``[0, L) \times \mathbb{R}``. Show that ``\mathcal{L}_X \omega = 0``
   by Cartan's magic formula, compute the period ``\oint_{[0, L)} \iota_X \omega``, and prove
   that no single-valued periodic Hamiltonian ``\mathcal{G}(x, p)`` generates ``X``. What
   condition on a ``1\text{D}`` electric field ``E(x)`` guarantees that ``\dot{p} = q w E(x)``
   admits a periodic potential ``\phi(x)``?
3. **Failure of fixed-velocity reweighting.** Let
   ``\mathcal{R}(x, v, w) = \big(x, v, \bar{W}(x)\big)`` change weights as a smooth function of
   position while holding ``x`` and ``v`` fixed. Compute the pullback defect
   ``\mathcal{R}^* \omega_N - \omega_N`` explicitly in terms of ``\mathrm{d}x \wedge \mathrm{d}v``
   and ``\mathrm{d}x \wedge \mathrm{d}w``, and identify the exact condition under which
   ``\mathcal{R}^* \omega_N = \omega_N``.
4. **Constrained 2-marker gauge step.** For the 2-marker ensemble in the worked example above
   (``m = 2``, ``w = (0.25, 0.75)``, ``v = (2.0, -1.0)``), write down the two nonlinear
   equations in ``(\lambda_1, \lambda_2) \in \mathbb{R}_{>0}^2`` enforcing simultaneous
   conservation of total weight (``\bar{W} = W``) and kinetic energy (``\bar{K} = K``). Solve
   the resulting quadratic equation explicitly and verify both positive roots in Julia using
   [`gauge_step`](@ref).
