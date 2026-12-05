# Background

This chapter motivates the problem addressed throughout the manual. We derive the Vlasov–Poisson
system and its weak-form discretisation by weighted particle-in-cell (PIC) markers, explain
quantitatively why phase mixing and filamentation create clustering and phase-space holes,
situate symplectic remapping within the classical non-symplectic PIC remapping literature, state
the four design requirements (R1)–(R4), and fix a collision-free [Notation](@ref notation)
glossary used across all chapters. The canonical structure of weighted markers is derived in the
next chapter, [Canonical structure of weighted markers](symplectic.md).

## The Vlasov–Poisson system and its particle discretisation

Consider a single collisionless species of charged particles with mass ``m > 0`` and charge
``q`` moving in ``d`` spatial and ``d`` velocity dimensions, with position
``x \in \Omega_x`` (either ``\mathbb{R}^d`` or the periodic torus ``\mathbb{T}^d`` of side
length ``L``) and velocity ``v \in \mathbb{R}^d``. The distribution function ``f(x, v, t) \ge 0``
evolves under the **Vlasov equation**

```math
\frac{\partial f}{\partial t} + v \cdot \nabla_x f + \frac{q}{m} E(x, t) \cdot \nabla_v f = 0 .
```

In the electrostatic **Vlasov–Poisson** model, the self-consistent electric field
``E(x, t) = -\nabla_x \phi(x, t)`` is determined by Poisson's equation

```math
-\Delta_x \phi(x, t) = \frac{\rho(x, t)}{\varepsilon_0} , \qquad
\rho(x, t) = q \int_{\mathbb{R}^d} f(x, v, t) \, \mathrm{d}v + \rho_{\mathrm{bg}} ,
```

where ``\varepsilon_0`` is the vacuum permittivity and ``\rho_{\mathrm{bg}}`` is a uniform
neutralising background charge density chosen so that ``\int_{\Omega_x} \rho \, \mathrm{d}x = 0``
on a periodic domain ``\Omega_x = \mathbb{T}^d``. In the electromagnetic **Vlasov–Maxwell**
generalisation, the acceleration ``(q/m) E`` is replaced by the Lorentz acceleration
``(q/m)(E + v \times B)`` coupled to Maxwell's equations; the marker kinematics and the
symplectic remapping framework developed in this manual apply equally to both systems.

Along the characteristic curves

```math
\dot{x} = v , \qquad \dot{v} = \frac{q}{m} E(x, t) ,
```

the distribution function is conserved, ``\frac{\mathrm{d}}{\mathrm{d}t} f(x(t), v(t), t) = 0``,
and the phase-space flow is incompressible:
``\nabla_x \cdot v + \nabla_v \cdot \big((q/m) E(x, t)\big) = 0``.

### Weak-form marker consistency

A PIC discretisation [HockneyEastwood:1988, BirdsallLangdon:2004](@cite) approximates ``f`` by
an ensemble of ``N`` weighted markers ``(x_a, v_a, w_a)_{a=1}^N`` with ``w_a > 0`` via the
Klimontovich empirical measure

```math
f(x, v, t) \approx f_N(x, v, t) = \sum_{a=1}^{N} w_a \, \delta(x - x_a(t)) \, \delta(v - v_a(t)) .
```

Because ``f`` is constant along characteristics, each marker moves according to
``\dot{x}_a = v_a``, ``\dot{v}_a = (q/m) E(x_a, t)`` at constant weight ``\dot{w}_a = 0``.

To relate the discrete weights ``w_a`` to the smooth distribution ``f``, let ``g(x, v) > 0`` be
the **marker number density** in phase space, normalised to ``\iint g(x, v) \, \mathrm{d}x \,
\mathrm{d}v = N`` (so ``g / N`` is the sampling probability density). Testing ``f_N`` against any
smooth compactly supported observable ``\varphi(x, v)`` gives the Monte Carlo or quadrature
approximation

```math
\langle f_N, \varphi \rangle
= \sum_{a=1}^{N} w_a \, \varphi(x_a, v_a)
\approx \iint_{\Omega_x \times \mathbb{R}^d} w(x, v) \, \varphi(x, v) \, g(x, v) \, \mathrm{d}x \, \mathrm{d}v ,
```

where ``w(x, v)`` is a smooth weight field interpolating ``w_a = w(x_a, v_a)``. Requiring weak
consistency ``\langle f_N, \varphi \rangle \to \langle f, \varphi \rangle = \iint f(x, v) \,
\varphi(x, v) \, \mathrm{d}x \, \mathrm{d}v`` for every smooth test function ``\varphi`` yields
the pointwise consistency relation ``w \, g = f``, namely

```math
w_a = \frac{f(x_a, v_a)}{g(x_a, v_a)} .
```

Two standard loadings sit at opposite ends of this relation:

- **Uniform (lattice or equidistributed) loading:** markers are placed uniformly over a bounded
  box ``\Omega \subset \Omega_x \times \mathbb{R}^d`` with constant density
  ``g = \bar{g} = N / |\Omega|``, giving spatially and velocity-varying weights
  ``w_a = (|\Omega| / N) \, f(x_a, v_a)``.
- **Importance sampling:** markers are drawn from ``g \propto f`` so that all markers carry the
  same weight ``w_a = (\iint f) / N``.

From the weak form with ``\varphi = 1`` and ``\varphi = m v``, the total weight
``W = \sum_{a=1}^N w_a`` represents the total particle number (or mass in units of ``m``) and
``P = m \sum_{a=1}^N w_a v_a`` represents the total physical momentum.

### The canonical momentum

The marker weights enter the mechanics directly. Substituting ``f_N`` into the phase-space
Lagrangian of [Low:1958](@citet) assigns marker ``a`` the kinetic energy
``\frac{1}{2} m w_a |\dot{x}_a|^2``, so its conjugate canonical momentum is

```math
p_a = m \, w_a \, v_a .
```

The coordinates ``(x_a, p_a)_{a=1}^N`` are canonical for the marker ensemble, and the sum
``P = \sum_{a=1}^N p_a`` is both the physical momentum and the Noether invariant of spatial
translations. The [next chapter](@ref canonical-coordinates) derives this structure from Low's
action in full detail.

## Phase mixing, filamentation, and holes

Although the continuum characteristic flow preserves phase-space volume, any finite marker
ensemble degrades under **phase mixing** and **filamentation**. The mechanism is already
visible in one-dimensional free streaming (``E = 0``): an initial perturbation
``f_0(x, v) = f_M(v) (1 + \alpha \cos(k x))`` evolves into

```math
f(x, v, t) = f_M(v) \big(1 + \alpha \cos(k x - k v t)\big) ,
```

whose velocity-space wavenumber grows linearly as ``k_v(t) = k t``. The characteristic filament
thickness in velocity shrinks as ``\delta v(t) \sim 2\pi / (k t)``; once ``\delta v(t)`` falls
below the initial inter-marker velocity spacing ``\Delta v_0``, discrete markers can no longer
resolve the alternating ridges and troughs. In a nonlinear electrostatic wave, differential
rotation inside trapping islands and exponential stretching near hyperbolic X-points amplify
this anisotropy much faster: markers pile up along narrow filaments while leaving behind empty
or sparsely populated regions called **holes**.

In a PIC simulation, a hole degrades accuracy in two ways. First, every grid moment deposited
from the markers carries statistical sampling variance scaling inversely with the local marker
count, so under-sampled cells amplify electrostatic field noise
[BirdsallLangdon:2004, HockneyEastwood:1988](@cite). Second, a hole leaves a region of phase
space completely blind to newly growing instabilities (for example, in the suprathermal tail of
a bump-on-tail distribution). Under importance sampling, any low-density region of ``f`` is
simultaneously a hole in the marker distribution.

The following example loads ``40 \times 40`` markers on a regular lattice in
``[0, 2\pi) \times [-4, 4]`` with weights ``w_a \propto f(x_a, v_a)`` for
``f(x, v) = (1 + 0.3 \cos x) \, e^{-v^2/2} / \sqrt{2\pi}``, and pushes them in the fixed
electric field ``E(x) = -0.5 \sin x`` (with ``q/m = 1``) using the symplectic leapfrog scheme.
Each panel counts the empty cells of a ``16 \times 16`` phase-space grid as filamentation
develops.

```@example background
using ParticleRemapping, CairoMakie

f(x, v) = (1 + 0.3cos(x)) * exp(-v^2 / 2) / sqrt(2π)
E(x) = -0.5sin(x)

n = 40
x0 = vec([(i - 0.5) * 2π / n for i in 1:n, j in 1:n])
v0 = vec([-4 + (j - 0.5) * 8 / n for i in 1:n, j in 1:n])
w0 = f.(x0, v0) .* (2π * 8 / n^2)

function push(x, v, T; dt = 0.01)
    x, v = copy(x), copy(v)
    for _ in 1:round(Int, T / dt)
        v .+= dt / 2 .* E.(x)
        x .= mod.(x .+ dt .* v, 2π)
        v .+= dt / 2 .* E.(x)
    end
    x, v
end

empty_cells(x, v) = 16^2 - length(unique(zip(floor.(Int, x ./ (2π / 16)),
    floor.(Int, (v .+ 4) ./ (8 / 16)))))

fig = Figure(size = (1000, 330))
for (k, T) in enumerate((0.0, 10.0, 40.0))
    x, v = push(x0, v0, T)
    ax = Axis(fig[1, k]; xlabel = "x", ylabel = "v", limits = (0, 2π, -4, 4),
        title = "t = $(T), empty cells: $(empty_cells(x, v))")
    plot_markers!(ax, Markers(x, v, w0); colorrange = extrema(w0))
end
fig
```

The animation tracks the same leapfrog evolution from the uniform lattice at ``t = 0`` through
trapping and filamentation at ``t = 40``.

```@example background
let x = x0, v = v0
    states = [RemapStage(Markers(x, v, w0), "t = 0.0")]
    for k in 1:160
        x, v = push(x, v, 0.25)
        push!(states, RemapStage(Markers(x, v, w0), "t = $(k / 4)"))
    end
    frames = [fill(states[1], 8); states; fill(states[end], 8)]
    animate_stages("background-clustering.mp4", frames; window = (0, 2π, -4, 4))
end
nothing # hide
```

```@raw html
<video src="./background-clustering.mp4" controls loop muted playsinline style="width:100%"></video>
```

## Classical PIC remapping versus symplectic redistribution

To counteract clustering and holes, the classical PIC literature developed two main families of
non-symplectic particle management techniques:

- **Grid-based phase-space remapping:** markers are deposited onto an Eulerian or adaptive
  phase-space grid to reconstruct a smooth approximation ``f_h`` and fresh markers are placed at
  the grid nodes with weights proportional to ``f_h`` [WangMillerColella:2011](@cite), or
  constrained resampling solves a local optimisation problem to preserve low-order moments on
  each cell [Faghihi:2020](@cite).
- **Particle rezoning (merging and splitting):** neighbouring markers in over-populated cells
  are merged into fewer heavier markers, while heavy markers in sparse regions are split into
  several lighter ones, subject to exact conservation of local charge, momentum, and kinetic
  energy [Lapenta:2002](@cite).

Both families reduce sampling noise effectively, but neither preserves the canonical symplectic
two-form ``\omega = \sum_{a=1}^N \mathrm{d}x_a \wedge \mathrm{d}p_a`` of a geometric PIC
discretisation:

1. **Grid-based resampling breaks invertibility and adds diffusion.** Projecting markers onto a
   fixed phase-space grid discards sub-grid filament structure, introducing irreversible
   coarse-graining numerical diffusion. Moreover, resetting positions onto a state-independent
   grid ``\bar{x}_a = x_a^{\mathrm{grid}}`` forces ``\mathrm{d}\bar{x}_a = 0``, so the pullback
   of the canonical form vanishes identically, ``\Phi^* \omega \equiv 0 \neq \omega``
   ([fixed-grid no-go](@ref variational-closure)).
2. **Merging and splitting alter the phase-space manifold and Jacobian.** Changing the marker
   count ``N`` maps between phase spaces of different dimensions, while even fixed-``N``
   moment-matching replacements determine ``(\bar{x}_a, \bar{v}_a, \bar{w}_a)`` without enforcing
   the symplectic Jacobian identity ``D\Phi^{\mathsf{T}} \mathbb{J} D\Phi = \mathbb{J}``.

This manual asks the complementary geometric question: *when we insist on preserving the
canonical two-form of the marker system, which redistributions exist, what obstructions govern
them, and how do they perform on standard kinetic test problems?*

### [Requirements](@id requirements)

A *redistribution map* takes an input ensemble ``(x_a, v_a, w_a)_{a=1}^N`` with ``w_a > 0`` to
an output ensemble ``(\bar{x}_a, \bar{v}_a, \bar{w}_a)_{a=1}^N`` with ``\bar{w}_a > 0`` and new
canonical momenta ``\bar{p}_a = m \bar{w}_a \bar{v}_a``. We formulate four requirements:

- **(R1) Symplecticity.** The map ``(x, p) \mapsto (\bar{x}, \bar{p})`` preserves the canonical
  symplectic two-form ``\omega = \sum_{a=1}^N \mathrm{d}x_a \wedge \mathrm{d}p_a`` (equivalently,
  the redistribution preserves the presymplectic pullback ``\omega_N = \Pi^* \omega`` on
  ``(x, v, w)``).
- **(R2) Momentum conservation.** Total momentum is preserved exactly: ``\bar{P} = P``.
- **(R3) Density consistency.** The output weights represent the same phase-space density:
  ``\bar{w}_a = c' f_h(\bar{x}_a, \bar{v}_a)``, where ``f_h`` approximates the represented
  density and ``c' > 0`` is a normalisation factor (or more generally ``\bar{w}_a \approx
  f_h(\bar{x}_a, \bar{v}_a) / \bar{g}(\bar{x}_a, \bar{v}_a)``).
- **(R4) Equidistribution.** The output markers ``(\bar{x}_a, \bar{v}_a)`` cover phase space
  more evenly than the clustered input, reducing holes and spacing anisotropy.

Every construction in this manual satisfies (R1) exactly (for frozen parameters, and in the case
of gauge rezoning for arbitrary state dependence). Which of (R2)–(R4) and which additional
invariants (total weight, grid charge, grid current, kinetic energy) each construction keeps
exactly or approximately are summarised below and compared quantitatively in
[Comparison and open questions](@ref comparison).

## [The constructions](@id constructions)

The marker weights supply a crucial geometric degree of freedom. Rescaling velocity and weight
inversely at fixed canonical momentum, ``(x_a, v_a, w_a) \mapsto (x_a, \lambda_a v_a,
w_a / \lambda_a)`` with ``\lambda_a > 0``, acts as the identity on ``(x, p)`` and therefore
preserves ``\omega_N`` for *any* positive stretches ``\lambda_a``, even when ``\lambda_a``
depends on the state of the entire ensemble. The [factorisation lemma](@ref factorisation-lemma)
proves that *every* symplectic redistribution factors into a canonical map ``\psi`` on
``(x, p)`` followed by such a [gauge step](@ref gauge-step). Conversely,
[Symplectic redistribution](@ref obstructions) proves that any single canonical map applied
identically to all markers moves holes without shrinking their canonical volume
([Liouville](@ref liouville-holes)); filling holes therefore requires changing the weights,
using a weight-dependent Hamiltonian, or coupling markers beyond a mean field.

The four constructions of this manual choose ``\psi`` and the new weights ``\bar{w}`` as
follows:

| Chapter | Module | Canonical map ``\psi`` | New weights ``\bar{w}`` | Exact invariants |
|:--|:--|:--|:--|:--|
| [Hamiltonian particle projection](@ref projection-index) | [`Projection`](@ref) | Kicks and drifts, or non-separable stages, of a weight-dependent Hamiltonian fitted to density-interpolation targets | Projected or dynamical low-rank density, or charge-conserving reweighting | ``\omega`` (frozen parameters), ``P``, total weight; grid charge in the charge-conserving variant |
| [Spline-projection redistribution](@ref redistribution-overview) | [`Redistribution`](@ref) | Symplectic step (or substeps) of a translation- and permutation-invariant pairwise spline Hamiltonian solved to relaxed targets | Positive, moment-compatible KKT spline projection at the targets | ``\omega`` (frozen parameters), ``P``, total weight |
| [Gauge rezoning and canonical transport](@ref remap-overview) | [`Remapping`](@ref) | Identity (gauge rezoning), or a prescribed canonical map (canonical transport) | Stretches from constrained optimisation (gauge rezoning), or current-quantile matching (canonical transport) | ``\omega`` (closed-loop for gauge rezoning), ``x``, ``p``, ``P``, grid current; constrained grid charge and kinetic energy |
| [Sliced redistribution](@ref sliced-overview) | [`SlicedRedistribution`](@ref) | Explicit sliced quantile cotangent lifts and a canonical weight squeeze | Squeeze multipliers from kernel density ratio | ``\omega`` (frozen slices and multipliers), ``P``, total weight |

The first two chapters fit or solve for the parameters of a Hamiltonian flow to reach target
points. The third fixes ``\psi`` (either the identity or a prescribed canonical map) and focuses
all design freedom on the weights. The fourth builds an explicit coupled map directly from
order-based slices. Every construction shares the common interface
[`remap`](@ref)`(method, markers)` returning a [`RemapResult`](@ref), evaluated against the same
[standard experiments](@ref standard-experiments) with [`conservation_report`](@ref). Where
parameters, slices, or multipliers are computed from the incoming markers, symplecticity holds
at their frozen values; [Parameters that depend on the state](@ref state-dependent-parameters)
characterises the exact closed-loop defect and when variational closure eliminates it.

## [Notation](@id notation)

The table below fixes the notation shared across the Foundations and construction chapters,
avoiding symbol collisions between phase-space coordinates, weights, moments, grids, and maps.

| Symbol | Meaning |
|:--|:--|
| ``d`` | Number of spatial (and velocity) dimensions (``1\text{D}1\text{V}`` has ``d = 1``, ``3\text{D}3\text{V}`` has ``d = 3``) |
| ``N``, ``a, b`` | Number of markers and marker indices (``a, b \in \{1, \dots, N\}``) |
| ``m``, ``q``, ``\varepsilon_0`` | Species mass, species charge, and vacuum permittivity |
| ``\Omega_x``, ``\Omega`` | Spatial domain (``\mathbb{R}^d`` or ``\mathbb{T}^d``) and bounded phase-space box |
| ``x_a``, ``v_a``, ``w_a`` | Position, velocity, and positive weight (``w_a > 0``) of marker ``a`` |
| ``p_a = m w_a v_a`` | Canonical momentum of marker ``a`` |
| ``W = \sum_a w_a``, ``P = \sum_a p_a`` | Total weight (represented mass in units of ``m``) and total canonical momentum |
| ``K = \tfrac{1}{2} m \sum_a w_a \lvert v_a \rvert^2`` | Total marker kinetic energy (``= \sum_a \lvert p_a \rvert^2 / (2 m w_a)``) |
| ``\mathcal{M}``, ``\zeta = (\xi, \eta)`` | Single-marker phase space (``\mathbb{T}^d \times \mathbb{R}^d`` or ``\mathbb{R}^{2d}``) and its generic point |
| ``\mathcal{Z} = \mathcal{M}^N``, ``z = (z_1, \dots, z_N)`` | Ensemble canonical phase space with ``z_a = (x_a, p_a)`` |
| ``\mathbb{J}`` | Canonical symplectic matrix ``\begin{pmatrix} 0 & I \\ -I & 0 \end{pmatrix}`` |
| ``\vartheta``, ``\omega = -\mathrm{d}\vartheta = \sum_a \mathrm{d}x_a \wedge \mathrm{d}p_a`` | Poincaré–Cartan one-form and canonical symplectic two-form on ``\mathcal{Z}`` |
| ``\Pi(x, v, w) = (x, p)``, ``\omega_N = \Pi^* \omega`` | Kinematic projection and presymplectic two-form on the ``(2d + 1)N``-dimensional state space |
| ``\mathrm{d}``, ``\iota_\xi``, ``\mathcal{L}_X``, ``\Phi^*`` | Exterior derivative, interior product, Lie derivative, and pullback along a map ``\Phi`` |
| ``\{A, B\}`` | Canonical Poisson bracket ``\sum_i (\partial_{\xi^i} A \, \partial_{\eta_i} B - \partial_{\eta_i} A \, \partial_{\xi^i} B)`` |
| ``f``, ``f_N``, ``f_h`` | Continuum phase-space density, Klimontovich marker sum, and finite-resolution density approximation |
| ``g``, ``n``, ``\mu_N`` | Marker density in ``(x, v)``, marker density in ``(x, p)``, and empirical measure ``\sum_a \delta_{z_a}`` |
| ``\phi``, ``E = -\nabla_x \phi``, ``\rho`` | Electrostatic potential, electric field, and charge density |
| ``L``, ``N_g``, ``\Delta x = L / N_g`` | Periodic domain length, number of spatial grid nodes, and grid spacing |
| ``S_i`` | Linear B-spline (hat) shape function centred at grid node ``x_i`` |
| ``\mathcal{M}_i^{(k)} = \sum_a w_a S_i(x_a) v_a^k`` | ``k``-th grid velocity moment at node ``i`` (charge ``\rho_i = q \mathcal{M}_i^{(0)}``, current ``j_i = q \mathcal{M}_i^{(1)}``) |
| ``\mathcal{R}``, ``\psi``, ``G_\lambda``, ``\lambda_a`` | Redistribution map, canonical map on ``\mathcal{Z}``, gauge step, and positive velocity stretches |
| ``(\bar{x}_a, \bar{v}_a, \bar{w}_a, \bar{p}_a)`` | Output (post-remapping) state of marker ``a`` (individual chapters note any chapter-specific hats or primes) |
| ``\theta``, ``\Theta(z)``, ``\tau`` | Parameter vector of a Hamiltonian family, state-dependent parameter map, and pseudo-time step |
| ``v_{\mathrm{th}}``, ``p_{\max}`` | Thermal velocity and peak canonical momentum of the velocity–momentum fold |

In [Symplectic redistribution](@ref obstructions), two chapter-local map symbols carry explicit
arguments to distinguish them from the scalar ensemble totals ``W`` and ``P``: ``W(\zeta)``
(or ``W(x, p)``) denotes the smooth weight field in canonical coordinates, and
``P_{\bar{x}}(\bar{v})`` denotes the single-marker velocity–momentum fold map at fixed position
``\bar{x}``.
