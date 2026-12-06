# [Previous methods](@id comparison-previous-methods)

```@meta
CurrentModule = ParticleRemapping
```

Classical particle-in-cell (PIC) remapping techniques restore phase-space sampling uniformity
without preserving the discrete canonical symplectic two-form
``\omega = \sum_{a=1}^N \mathrm{d}x_a \wedge \mathrm{d}p_a``. To anchor the symplectic
constructions of this manual against established non-symplectic baselines, `ParticleRemapping.jl`
implements four reference methods spanning the main families in the PIC literature:

1. **Lumped phase-space grid resampling** ([`GridResample`](@ref), keys `:grid_lumped` and
   `:grid_exact`): low-order bilinear Eulerian phase-space deposition and lattice resampling
   conserving total weight only [WangMillerColella:2011](@cite).
2. **Fourth-order ``M_4'`` grid remeshing** ([`M4PrimeGridResample`](@ref), key `:grid_m4prime`):
   direct particle-to-lattice remeshing with the moment-preserving extrapolated cubic B-spline
   kernel ``M_4'`` conserving zeroth, first, and second moments on interior cells
   [Monaghan:1985, CottetKoumoutsakos:2000, WangMillerColella:2011](@cite).
3. **Conservative finite-element particle projection** ([`ConservativeFEProjection`](@ref), key
   `:fe_projection`): weak-equality projection between particle and continuous Lagrange
   finite-element bases conserving all moments in the finite-element space
   [PusztayKnepleyAdams:2022, AdamsFinnKnepleyPusztay:2026](@cite).
4. **Cell-local moment-preserving merging and splitting** ([`MomentMergeSplit`](@ref), key
   `:moment_merge_split`): particle rezoning that merges over-populated phase-space cells into
   variance-bounded pairs and splits heavy markers to preserve marker count, momentum, kinetic
   energy, and linear-hat grid charge [Lapenta:2002, BhatiaDavis:2000](@cite).

Each method shares the common [`remap`](@ref) interface and is evaluated beside the symplectic
constructions in [Comparison](@ref comparison) and in the long-time Vlasov–Poisson benchmarks.

## [Grid resampling (`GridResample`)](@id prev-grid-resample)

Phase-space grid remapping [WangMillerColella:2011](@cite) deposits the incoming marker ensemble
``(x_a, v_a, w_a)_{a=1}^N`` onto an Eulerian phase-space mesh, reconstructs an approximate
distribution ``f_h(x, v)``, and replaces the ensemble with fresh markers placed at regular lattice
nodes. Constrained variants add local optimisation to match selected moments per cell
[Faghihi:2020](@cite); [`GridResample`](@ref) implements the unconstrained lumped-grid baseline
that serves as the simplest reference in the [standard test set](@ref standard-test-set).

### Algorithm

Given ``N = n^2`` markers on ``[-L/2, L/2) \times [-V, V]`` and a tensor-product linear hat
projection `HatProjection(nX, nV)` (default ``16 \times 17``):

1. **Target lattice.** Place ``N`` new markers at the ``n \times n`` cell centres
   ```math
   \bar{x}_i = -\frac{L}{2} + \left(i - \frac{1}{2}\right) \Delta x , \qquad
   \bar{v}_j = -V + \left(j - \frac{1}{2}\right) \Delta v , \qquad
   \Delta x = \frac{L}{n} , \quad \Delta v = \frac{2V}{n} ,
   ```
   for ``i, j \in \{1, \dots, n\}``.
2. **Density reconstruction.**
   - In the lumped variant (`:grid_lumped`, `density = nothing`), deposit the incoming weights onto
     the hat grid via the diagonal (lumped) mass normalisation,
     ```math
     g_{k,\ell} = \frac{\sum_{a=1}^N w_a \, S_k(x_a / L) \, \tilde{S}_\ell(v_a / V)}
                       {\iint S_k(\xi) \, \tilde{S}_\ell(\eta) \, \mathrm{d}\xi \, \mathrm{d}\eta} ,
     ```
     and interpolate ``f_h(\bar{x}_i, \bar{v}_j) = \frac{1}{LV} \sum_{k,\ell} g_{k,\ell}
     S_k(\bar{x}_i / L) \tilde{S}_\ell(\bar{v}_j / V)`` at every lattice centre. Markers with
     ``\lvert v_a \rvert > V`` are clamped to the boundary velocity nodes of the hat basis.
   - In the exact-density variant (`:grid_exact`, available when the analytic density ``f`` is
     known), evaluate ``f(\bar{x}_i, \bar{v}_j)`` directly.
3. **Global weight rescaling.** Assign raw cell weights
   ``\tilde{w}_{ij} = f_h(\bar{x}_i, \bar{v}_j) \, \Delta x \, \Delta v`` and rescale uniformly by
   ``c = \bigl(\sum_a w_a\bigr) / \bigl(\sum_{i,j} \tilde{w}_{ij}\bigr)`` so that
   ``\bar{w}_{ij} = c \, \tilde{w}_{ij}`` preserves the total weight exactly.

### Conservation and structural properties

- **Kept:** total weight ``W = \sum_a w_a`` to round-off, non-negativity ``\bar{w}_a \ge 0``
  (whenever ``w_a \ge 0``), exact containment ``\bar{v}_a \in [-V, V]``, and uniform phase-space
  coverage in ``O(N)`` time.
- **Not kept:** total momentum ``P``, total kinetic energy ``K``, and spatial grid charge
  ``\rho_i`` all drift at every remap. Because linear hat deposition and interpolation perform two
  consecutive non-negative bilinear convolutions of cell width ``h_v``, each remap injects a
  deterministic positive kinetic-energy bias ``\Delta K / K \approx +h_v^2 / (3 \langle v^2 \rangle)``
  that compounds over repeated remaps and damps wave saturation in long-time runs
  ([Comparison](@ref comparison)).
- **Non-symplecticity:** resetting positions onto a state-independent lattice forces
  ``\mathrm{d}\bar{x}_a = 0``, so the pullback of the canonical two-form vanishes identically,
  ``\Phi^* \omega \equiv 0 \neq \omega`` ([variational closure](@ref variational-closure)).

## [Fourth-order ``M_4'`` grid remeshing (`M4PrimeGridResample`)](@id prev-m4prime)

Any non-negative remeshing kernel ``W \ge 0`` satisfies ``\sum_j (v_j - v)^2 W((v_j - v)/\Delta v) > 0``
strictly and therefore adds positive numerical velocity diffusion (artificial heating) at every
remap [CottetKoumoutsakos:2000](@cite). Practical grid-remeshing schemes in vortex-particle and
kinetic PIC codes avoid this heating by using high-order moment-preserving kernels
[Monaghan:1985, CottetKoumoutsakos:2000, WangMillerColella:2011](@cite).
[`M4PrimeGridResample`](@ref) (key `:grid_m4prime`) implements direct tensor-product remeshing onto
the ``n \times n`` phase-space lattice using Monaghan's third-order / fourth-order extrapolated
cubic B-spline kernel ``M_4'`` [Monaghan:1985](@cite):

```math
M_4'(s) = \begin{cases}
1 - \dfrac{5}{2} s^2 + \dfrac{3}{2} \lvert s \rvert^3 , & 0 \le \lvert s \rvert < 1 , \\[8pt]
\dfrac{1}{2} (2 - \lvert s \rvert)^2 (1 - \lvert s \rvert) , & 1 \le \lvert s \rvert < 2 , \\[6pt]
0 , & \lvert s \rvert \ge 2 .
\end{cases}
```

### Algorithm

Given ``N = n^2`` markers on ``[-L/2, L/2) \times [-V, V]``:

1. **Target lattice.** Place ``N`` fresh markers at the uniform ``n \times n`` cell centres
   ``(\bar{x}_i, \bar{v}_j)`` with spacing ``\Delta x = L / n`` and ``\Delta v = 2 V / n``
   (the same lattice as [`GridResample`](@ref)).
2. **Tensor-product ``M_4'`` deposition.** For each incoming marker ``(x_a, v_a, w_a)``, compute
   fractional lattice coordinates ``u_x = (x_a + L/2) / \Delta x - 1/2`` and
   ``u_v = (v_a + V) / \Delta v - 1/2``, and deposit ``w_a`` onto the ``4 \times 4`` stencil
   ``i \in \{\lfloor u_x \rfloor - 1, \dots, \lfloor u_x \rfloor + 2\}``,
   ``j \in \{\lfloor u_v \rfloor - 1, \dots, \lfloor u_v \rfloor + 2\}``:
   ```math
   \bar{w}_{\operatorname{mod}(i, n)+1,\, \operatorname{clamp}(j+1, 1, n)}
   \mathrel{+}= w_a \, M_4'(u_x - i) \, M_4'(u_v - j) .
   ```
   Spatial indices wrap periodically modulo ``n``; velocity stencil taps outside ``[1, n]`` are
   clamped into the boundary velocity cells ``j = 1`` or ``j = n``.

### Conservation and structural properties

- **Exact moment identities.** For every real ``u``, the four-point stencil satisfies
  ```math
  \sum_{k \in \mathbb{Z}} M_4'(u - k) = 1 , \qquad
  \sum_{k \in \mathbb{Z}} (k - u) \, M_4'(u - k) = 0 , \qquad
  \sum_{k \in \mathbb{Z}} (k - u)^2 \, M_4'(u - k) = 0 .
  ```
  Consequently, total weight ``W`` is conserved identically everywhere (even at clamped velocity
  boundaries), and every interior marker (more than ``2 \Delta v`` from ``\pm V``) transfers its
  zeroth, first, and second velocity moments—mass, momentum, and kinetic energy—to the target
  lattice to machine precision, eliminating the ``O(h_v^2)`` numerical heating of bilinear
  resampling.
- **Unconstrained sign of weights.** Because ``M_4'(s) < 0`` for ``1 < \lvert s \rvert < 2`` (as
  required by Godunov's barrier for any kernel conserving second moments), small negative weights
  can appear near steep phase-space gradients, analogous to [`ConservativeFEProjection`](@ref).
- **Non-symplecticity.** Resetting positions onto a fixed lattice forces ``\mathrm{d}\bar{x}_a = 0``,
  so ``\Phi^* \omega \equiv 0 \neq \omega``.

## [Conservative finite-element particle projection (`ConservativeFEProjection`)](@id prev-fe-projection)

[PusztayKnepleyAdams:2022](@citet) formulated conservative projections between discrete particle
bases and continuous finite-element (FE) spaces through *weak equality*, and
[AdamsFinnKnepleyPusztay:2026](@citet) extended this framework to particle resampling for
long-time kinetic Vlasov–Poisson simulations. Rather than depositing onto a lumped hat grid and
rescaling total mass globally, weak-equality projection maps the particle measure to an FE space
``V_h`` of polynomial order ``p`` and back to new particle locations so that **every moment
represented in ``V_h`` is conserved to machine precision**.

### Algorithm

Let ``V_h = \operatorname{span}\{\varphi_1, \dots, \varphi_{N_f}\}`` be the tensor-product
continuous Lagrange ``Q_p`` finite-element space on ``[-L/2, L/2) \times [-V_{\mathrm{eff}},
V_{\mathrm{eff}}]`` with ``n_x`` periodic elements in ``x`` (``N_x = p n_x`` degrees of freedom)
and ``n_v`` non-periodic elements in ``v`` (``N_v = p n_v + 1`` degrees of freedom), where
``V_{\mathrm{eff}} = \max\bigl(V, \max_a \lvert v_a \rvert\bigr)`` accommodates all incoming
markers without clamping. The default polynomial order is biquadratic ``p = 2`` (``Q_2``), so
``N_f = N_x N_v`` and each basis function factors as ``\varphi_{k,\ell}(x, v) = \phi_k(x)
\psi_\ell(v)``.

1. **Particle-to-FE weak equality.** Define the ``N_f \times N`` sparse particle projection matrix
   ``(M_p)_{ia} = \varphi_i(x_a, v_a)`` and the ``N_f \times N_f`` FE mass matrix
   ``(M_f)_{ij} = \iint \varphi_i \varphi_j \, \mathrm{d}x \, \mathrm{d}v``. Requiring weak
   equality ``\iint \varphi_i f_h \, \mathrm{d}x \, \mathrm{d}v = \sum_{a=1}^N w_a
   \varphi_i(x_a, v_a)`` for every ``\varphi_i \in V_h`` gives the FE representation
   ```math
   M_f u = M_p w , \qquad f_h(x, v) = \sum_{j=1}^{N_f} u_j \varphi_j(x, v) .
   ```
2. **FE-to-particle resampling by minimum-norm pseudoinverse.** Place ``N = n^2`` target markers
   on the uniform ``n \times n`` cell-centre lattice ``(\bar{x}_r, \bar{v}_s)`` of
   ``[-L/2, L/2) \times [-V_{\mathrm{eff}}, V_{\mathrm{eff}}]`` with
   ``n \ge \max(N_x + 1, N_v)`` (avoiding the symmetric cell-centre resonance of periodic ``Q_p``
   bases at ``n = N_x``) so that the target projection matrix ``(\bar{M}_p)_{ib} =
   \varphi_i(\bar{x}_b, \bar{v}_b)`` has full row rank ``N_f \le N``. Enforcing weak equality between the FE distribution ``f_h`` and
   the resampled particle ensemble yields the underdetermined linear system
   ```math
   \bar{M}_p \bar{w} = M_f u = M_p w .
   ```
   Choosing the minimum-``\ell_2``-norm solution gives the Moore–Penrose pseudoinverse
   ```math
   \bar{w} = \bar{M}_p^\dagger M_p w = \bar{M}_p^\mathsf{T} (\bar{M}_p \bar{M}_p^\mathsf{T})^{-1} M_p w .
   ```
   In general unstructured settings, [AdamsFinnKnepleyPusztay:2026](@citet) solve this system with
   a matrix-free Krylov least-squares solver (LSQR). On a tensor-product lattice, ``\bar{M}_p``
   factors as ``A_x \otimes A_v`` with 1D evaluation matrices ``A_x \in \mathbb{R}^{N_x \times n}``
   and ``A_v \in \mathbb{R}^{N_v \times n}``, so [`ConservativeFEProjection`](@ref) computes thin
   QR factorisations ``A_x^\mathsf{T} = Q_x R_x`` and ``A_v^\mathsf{T} = Q_v R_v`` and evaluates
   ```math
   \bar{W} = Q_x \bigl(R_x^{-\mathsf{T}} B R_v^{-1}\bigr) Q_v^\mathsf{T} , \qquad
   B_{k,\ell} = \sum_{a=1}^N w_a \, \phi_k(x_a) \, \psi_\ell(v_a) ,
   ```
   which matches the exact Moore–Penrose pseudoinverse to machine precision in ``O(N)`` time
   without forming the normal equations ``A_x A_x^\mathsf{T}``.

### Conservation and structural properties

- **Exact moment conservation theorem.** For any function
  ``g(x, v) = \sum_{i=1}^{N_f} c_i \varphi_i(x, v) \in V_h``,
  ```math
  \sum_{b=1}^N \bar{w}_b \, g(\bar{x}_b, \bar{v}_b)
  = c^\mathsf{T} \bar{M}_p \bar{w}
  = c^\mathsf{T} M_p w
  = \sum_{a=1}^N w_a \, g(x_a, v_a) .
  ```
  For biquadratic ``Q_2`` elements (``p = 2``), ``1``, ``v``, ``v^2``, and every periodic ``Q_2``
  spatial basis function ``\phi_k(x)`` (multiplied by ``1``, ``v``, or ``v^2``) lie in ``V_h``.
  Consequently, total weight ``W``, total momentum ``P``, total kinetic energy ``K``, and local
  ``Q_2`` spatial charge, current, and kinetic-energy moments are all conserved to round-off.
- **Unconstrained sign of weights.** Because the minimum-norm ``L^2``/FE projection imposes no
  positivity inequality constraint, small negative weights ``\bar{w}_b < 0`` can appear in sparse
  phase-space tails or near steep filament gradients, analogous to dispersive undershoots in
  high-order Eulerian finite-element solvers.
- **Non-symplecticity.** As with [`GridResample`](@ref), target marker positions are fixed on the
  lattice (``\mathrm{d}\bar{x}_a = 0``), so ``\Phi^* \omega \equiv 0 \neq \omega``.

## [Cell-local moment-preserving merging and splitting (`MomentMergeSplit`)](@id prev-merge-split)

Particle rezoning by merging and splitting [Lapenta:2002](@cite) avoids projecting onto a global
phase-space grid altogether: it combines nearby markers inside over-populated phase-space cells
while preserving local physical invariants, and splits heavy markers in under-populated regions
to maintain the marker budget. [`MomentMergeSplit`](@ref) implements a fixed-``N``, deterministic,
positive-weight baseline of this family on ``[-L/2, L/2) \times [-V, V]``.

### Algorithm

Given ``N`` positive-weight markers and a phase-space grid of ``n_x \times n_v`` cells (spatial
cells of [`PeriodicGrid`](@ref)`(L, n_x)` on ``[0, L)`` and ``n_v`` uniform velocity bins on
``[-V, V]``) with threshold `max_per_cell` ``\ge 2``:

1. **Cell partitioning.** Assign every marker with ``\lvert v_a \rvert \le V`` to its
   ``(i_x, i_v)`` cell; markers with ``\lvert v_a \rvert > V`` pass through unchanged.
2. **Variance-bounded cell merging.** Leave cells with ``n_c \le \text{max\_per\_cell}`` markers
   untouched. In each cell with ``n_c > \text{max\_per\_cell}`` markers, compute the cell's total
   weight ``W_c = \sum_{a \in c} w_a``, weighted mean position ``\bar{x}_c`` (in local cell
   coordinates of the periodic cell), weighted mean velocity ``\bar{v}_c``, velocity standard
   deviation ``\sigma_c = \sqrt{W_c^{-1} \sum_{a \in c} w_a (v_a - \bar{v}_c)^2}``, and velocity
   range ``[v_{\min}, v_{\max}] \subseteq [-V, V]``. Replace the ``n_c`` markers by two positive
   markers at position ``\bar{x}_c`` with velocities ``(v_1, v_2)`` and weights ``(w_1, w_2)``:
   - If ``[\bar{v}_c - \sigma_c, \bar{v}_c + \sigma_c] \subseteq [v_{\min}, v_{\max}]``, choose the
     symmetric pair
     ```math
     v_{1,2} = \bar{v}_c \mp \sigma_c , \qquad w_1 = w_2 = \frac{W_c}{2} .
     ```
   - Otherwise, apply the **Bhatia–Davis inequality** [BhatiaDavis:2000](@cite),
     ``\sigma_c^2 \le (\bar{v}_c - v_{\min})(v_{\max} - \bar{v}_c)``, to form an asymmetric pair
     strictly inside ``[v_{\min}, v_{\max}]``. For example, when ``\bar{v}_c + \sigma_c > v_{\max}``,
     setting ``\Delta_+ = v_{\max} - \bar{v}_c`` and ``\Delta_- = \sigma_c^2 / \Delta_+ \le
     \bar{v}_c - v_{\min}`` yields
     ```math
     v_1 = \bar{v}_c - \Delta_- , \quad v_2 = v_{\max} , \qquad
     w_1 = W_c \frac{\Delta_+}{\Delta_+ + \Delta_-} , \quad
     w_2 = W_c \frac{\Delta_-}{\Delta_+ + \Delta_-} ,
     ```
     and symmetrically when ``\bar{v}_c - \sigma_c < v_{\min}``. By direct algebra,
     ``w_1 + w_2 = W_c``, ``w_1 v_1 + w_2 v_2 = W_c \bar{v}_c``, and
     ``w_1 v_1^2 + w_2 v_2^2 = W_c (\bar{v}_c^2 + \sigma_c^2)``, while ``w_1, w_2 > 0`` and
     ``v_1, v_2 \in [v_{\min}, v_{\max}]``.
   Because all merged markers lie inside one spatial cell of `PeriodicGrid(L, n_x)` and both
   daughters sit at the weighted mean ``\bar{x}_c``, the linear-hat (CIC) grid charge deposited to
   the cell's two bounding nodes is conserved identically.
3. **Count-restoring splitting.** Merging reduces the ensemble count by
   ``\Delta N = \sum_{n_c > \text{max\_per\_cell}} (n_c - 2)``. To restore the exact marker count
   ``N``, iteratively select the heaviest in-box marker ``(x_*, v_*, w_*)`` and split it into two
   equal-weight daughters ``(x_* - \delta, v_*, w_* / 2)`` and ``(x_* + \delta, v_*, w_* / 2)``,
   with ``\delta \le \Delta x / 8`` clamped so both daughters remain strictly inside the parent's
   spatial cell. The split preserves weight, momentum, kinetic energy, and linear-hat grid charge
   exactly.

### Conservation and structural properties

- **Kept:** exact marker count ``N``, strictly positive weights ``\bar{w}_a > 0``, exact total
  weight ``W``, total momentum ``P``, total kinetic energy ``K``, and linear-hat (CIC) grid charge
  on `PeriodicGrid(L, n_x)`, with zero new velocity excursions outside ``[-V, V]``.
- **Field-basis mismatch:** when coupled to a higher-order spline Poisson solver (such as the
  cubic B-spline `PoissonField` of `VlasovMethods`), linear-hat charge conservation does not
  exactly match cubic-spline charge deposition, introducing small per-remap potential-energy
  jumps ``\Delta W`` and momentum drift.
- **Non-symplecticity:** cell assignment, discrete merging, and greedy heaviest-marker splitting
  are discontinuous, non-invertible operations that do not preserve ``\omega``.

## Summary of non-symplectic reference methods

| Method | Key | Conserved invariants | Weight sign | Box containment | Complexity | Symplectic | References |
|:--|:--|:--|:--|:--|:--|:--|:--|
| [`GridResample`](@ref) | `:grid_lumped` | Total weight ``W`` only | ``\bar{w}_a \ge 0`` | Exact ``\lvert \bar{v}_a \rvert \le V`` | ``O(N)`` | No (``\Phi^*\omega \equiv 0``) | [WangMillerColella:2011, Faghihi:2020](@cite) |
| [`M4PrimeGridResample`](@ref) | `:grid_m4prime` | ``W`` everywhere; ``P``, ``K`` on interior cells | Signed (small ``\bar{w}_a < 0``) | Exact ``\lvert \bar{v}_a \rvert \le V`` | ``O(N)`` (``4 \times 4`` stencil) | No (``\Phi^*\omega \equiv 0``) | [Monaghan:1985, CottetKoumoutsakos:2000, WangMillerColella:2011](@cite) |
| [`ConservativeFEProjection`](@ref) | `:fe_projection` | ``W``, ``P``, ``K``, and all ``Q_2`` phase-space moments | Signed (may have ``\bar{w}_a < 0``) | ``\lvert \bar{v}_a \rvert \le V_{\mathrm{eff}}`` | ``O(N)`` (tensor QR) | No (``\Phi^*\omega \equiv 0``) | [PusztayKnepleyAdams:2022, AdamsFinnKnepleyPusztay:2026](@cite) |
| [`MomentMergeSplit`](@ref) | `:moment_merge_split` | ``N``, ``W``, ``P``, ``K``, linear-hat grid charge | ``\bar{w}_a > 0`` | Exact (in-box markers stay in ``[-V, V]``) | ``O(N + \Delta N \cdot N)`` | No (discrete merge/split) | [Lapenta:2002, BhatiaDavis:2000](@cite) |
