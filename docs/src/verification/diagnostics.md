# [Diagnostics](@id verification-diagnostics)

```@meta
CurrentModule = ParticleRemapping
```

Every benchmark and long-time simulation in `ParticleRemapping.jl` records a structured suite of
geometric, conservation, sampling-health, and electrostatic diagnostics. This page defines each
diagnostic mathematically, states how it is computed and scaled, and explains how to read the
symplecticity plots across single remaps, repeated long-time PIC runs, and continuum references.

## [Symplecticity diagnostics](@id verification-diagnostics-symplecticity)

Preserving the canonical symplectic two-form
``\omega = \sum_{a=1}^N \mathrm{d}x_a \wedge \mathrm{d}p_a`` (with canonical momentum
``p_a = m w_a v_a``) is requirement (R1) of this manual ([requirements](@ref requirements)).
Because exact dense Jacobians scale as ``O(N^3)`` while realistic PIC runs use
``N \in [10^3, 10^5]`` markers, the package implements four complementary symplecticity checks
covering small-``N`` exact matrix verification, presymplectic ``(x, v, w)`` verification,
matrix-free per-remap open-loop versus closed-loop checks, and cumulative multi-remap tracking.

### Exact canonical Jacobian defect (`symplecticity_defect`)

For an ensemble of ``N`` markers in ``d`` spatial dimensions, [`pack`](@ref) arranges the
canonical coordinates into the vector ``z = [\operatorname{vec}(x);\, \operatorname{vec}(p)]
\in \mathbb{R}^{2Nd}`` (inverted by [`unpack`](@ref)), on which [`canonical_J`](@ref) builds the
canonical symplectic matrix
```math
\mathbb{J} = \begin{pmatrix} 0 & I_{Nd} \\ -I_{Nd} & 0 \end{pmatrix} .
```
Given a canonical map ``R : \mathbb{R}^{2Nd} \to \mathbb{R}^{2Nd}``,
[`symplecticity_defect`](@ref) computes the Jacobian ``D R(z)`` — via `ForwardDiff.jacobian` by
default, or via second- or fourth-order central finite differences ([`fd_jacobian`](@ref)) when
``R`` does not admit dual numbers — and returns
```math
\delta_J(R, z) = \max_{i,j} \bigl\lvert (D R(z)^{\mathsf{T}} \mathbb{J} \, D R(z) - \mathbb{J})_{ij} \bigr\rvert ,
\qquad \lVert D R(z) \rVert_2 .
```
A map is symplectic at ``z`` if and only if ``\delta_J(R, z) = 0`` (to round-off or
finite-difference truncation error). Returning ``\lVert D R(z) \rVert_2`` alongside ``\delta_J``
rules out degenerate near-zero Jacobians. Dense assembly costs ``O(N^2)`` memory and ``O(N^3)``
time, making [`symplecticity_defect`](@ref) the exact reference check on small ensembles
(``N \lesssim 200``).

### Presymplectic pullback residual (`pullback_residual`)

On the ``3N``-dimensional marker state space ``\tilde{z} = (x_1, v_1, w_1, \dots, x_N, v_N, w_N)``
in ``1\text{D}1\text{V}``, pulling ``\omega`` back along ``\Pi(x, v, w) = (x, m w v)`` yields the
degenerate presymplectic two-form
```math
\omega_N = \Pi^* \omega = \sum_{a=1}^N m \bigl(w_a \, \mathrm{d}x_a \wedge \mathrm{d}v_a
+ v_a \, \mathrm{d}x_a \wedge \mathrm{d}w_a\bigr) ,
```
whose ``3N \times 3N`` skew-symmetric matrix ``\Omega(\tilde{z})`` is assembled by
[`presymplectic_matrix`](@ref). Its ``N``-dimensional kernel is spanned by the gauge-step
generators ``w_a \partial_{w_a} - v_a \partial_{v_a}``. For a redistribution map ``\Phi`` acting
directly on ``(x, v, w)``, [`pullback_residual`](@ref) evaluates
```math
\delta_\Omega(\Phi, \tilde{z})
= \max_{i,j} \bigl\lvert \bigl(D\Phi(\tilde{z})^{\mathsf{T}} \Omega(\Phi(\tilde{z})) D\Phi(\tilde{z})
  - \Omega(\tilde{z})\bigr)_{ij} \bigr\rvert ,
```
which tests symplecticity without inverting ``p_a = m w_a v_a`` and detects any violation in
either the canonical coordinates or the weight-velocity gauge coupling.

### Matrix-free 2-form defect (`matrix_free_symplecticity_defect`)

For large ensembles (``N = 2500`` to ``N = 50\,625``), forming ``D\Phi`` is prohibitive. Instead,
`ParticleRemapping.symplectic_2form(u, w)` evaluates the canonical two-form in ``O(N)`` time and
``O(1)`` extra allocations (with overflow-safe exponent scaling for IEEE floats):
```math
\omega(u, w) = \sum_{a=1}^N \bigl(u_{x,a} w_{p,a} - u_{p,a} w_{x,a}\bigr) .
```
`ParticleRemapping.matrix_free_symplecticity_defect(Φ, z; n_pairs = 4, ε = 1e-6, seed = 0)`
draws `n_pairs` deterministic unit tangent pairs ``(u_j, w_j) \in \mathbb{R}^{2N} \times
\mathbb{R}^{2N}``: odd pairs take the Darboux partner ``w_j = -\mathbb{J} u_j`` (so
``\omega(u_j, w_j) = 1``), while even pairs mix an independent random unit vector with
``-\mathbb{J} u_j`` so skew blocks that anti-commute with ``\mathbb{J}`` are also detected.
Each directional derivative is approximated by central finite differences,
```math
D\Phi(z) \, u_j \approx \frac{\Phi(z + \varepsilon u_j) - \Phi(z - \varepsilon u_j)}{2\varepsilon} ,
```
and the normalised two-form defect is
```math
\delta_\omega(\Phi, z)
= \max_{j=1,\dots,n_{\mathrm{pairs}}}
  \frac{\bigl\lvert \omega\bigl(D\Phi(z) u_j,\, D\Phi(z) w_j\bigr) - \omega(u_j, w_j) \bigr\rvert}
       {\max\bigl(\lvert \omega(u_j, w_j) \rvert,\, \lVert u_j \rVert_2 \lVert w_j \rVert_2\bigr)} .
```
Each call requires only ``4 n_{\mathrm{pairs}}`` evaluations of ``\Phi`` and ``O(N)`` memory,
returns ``\mathrm{NaN}`` if any perturbed evaluation is non-finite, and equals ``1.0`` whenever
the output positions are independent of the input state (``D\bar{x} = 0 \implies \Phi^*\omega
\equiv 0``), as in fixed-lattice resampling.

### Weight-scaled tangent pairs, open-loop, and closed-loop defects (`remap_symplecticity_defects`)

In weighted PIC ensembles, marker weights ``w_a`` span many orders of magnitude between core and
tail. An unscaled canonical momentum perturbation ``\delta p_a = O(\varepsilon)`` implies a
velocity perturbation ``\delta v_a = \delta p_a / (m w_a)`` that blows up for tiny-weight tail
markers, triggering artificial remap failures or finite-difference truncation noise.
`ParticleRemapping.remap_symplecticity_defects(method, before, result; n_pairs = 4, ε = 1e-6,
seed = 0)` therefore constructs **weight-scaled tangent pairs** whose momentum components scale
with ``\lvert m w_a \rvert``:
```math
u_p \propto \lvert m w \rvert \odot r , \qquad w_p \propto \lvert m w \rvert \odot r' ,
```
normalised to unit Euclidean norm. Using ``\lvert m w_a \rvert`` keeps both ``\lVert \delta x
\rVert_2`` and ``\lVert \delta v \rVert_2`` of order ``O(\varepsilon)`` uniformly across all
markers, including signed weights produced by unconstrained finite-element projection.

At each remap event, `remap_symplecticity_defects` measures two distinct quantities corresponding
to the [two readings of symplecticity](@ref two-readings):

- **Open-loop (frozen-parameter) defect (`symp_open_loop`):** holds all state-derived remap
  parameters fixed at their values from `result` (gauge multipliers ``\mu`` for
  [`GaugeRezoning`](@ref), slice plan and squeeze multipliers ``\mu`` for
  [`SlicedQuantileRemap`](@ref), fitted stage parameters ``\theta`` for
  [`KickDriftRemap`](@ref) and [`NonSeparableRemap`](@ref)) and evaluates
  ``\delta_\omega(\Phi_{\mathrm{open}}, z_0)``. This tests whether the underlying parameterised
  canonical map preserves ``\omega`` algebraically (typically ``10^{-10}``–``10^{-14}`` for
  symplectic constructions).
- **Closed-loop (state-dependent) defect (`symp_closed_loop`):** differentiates the full
  end-to-end map ``\Phi_{\mathrm{closed}}(z) = \mathrm{pack}(\bar{x}, \bar{p})`` obtained by
  converting ``z = (x, p)`` to markers via [`from_canonical`](@ref)`(x, p, w_0; m)` and calling
  [`remap`](@ref)`(method, mk)` afresh at each perturbed state, recomputing all parameters from
  the perturbed ensemble. This measures the full state-dependent defect derived in
  [Parameters that depend on the state](@ref state-dependent-parameters). For
  [`GaugeRezoning`](@ref), the gauge step acts as the identity on ``(x, p)`` regardless of how
  stretches depend on the state, so both open-loop and closed-loop defects remain near
  finite-difference round-off (``\sim 10^{-10}``). For non-symplectic references with no distinct
  parameterised canonical map ([`GridResample`](@ref), [`M4PrimeGridResample`](@ref),
  [`ConservativeFEProjection`](@ref), [`MomentMergeSplit`](@ref)), `symp_open_loop` equals
  `symp_closed_loop`.

In long-time simulations (`run_realistic_pic`), per-remap symplecticity checks are subsampled every
`symp_every` remap events (`0` skips them), cumulative composite tracking can be toggled via
`track_cumulative_symp`, and `wall_time_limit` bounds only the solver time (`time_push + time_remap`),
keeping diagnostic finite-difference overhead decoupled from solver timeouts. For
[`GaugeRezoning`](@ref), every successful remap leaves `(x, p)` unchanged, so cumulative tangent
tracking applies the exact identity canonical Jacobian ``D\Phi = I`` directly without finite
differences.

### Cumulative composite 2-form defect (`symp_cumulative`)

In a long-time self-consistent PIC simulation (`ParticleRemapping.run_realistic_pic`), the
Vlasov–Poisson leapfrog push between remaps is symplectic, so it preserves ``\omega`` identically
on any tangent pair; only remap events can alter the canonical two-form. To measure the
**accumulated** non-symplecticity of the composite multi-remap flow over ``t \in [0, T]``, the
runner initialises `n_pairs` weight-scaled tangent pairs ``(U_j^{(0)}, W_j^{(0)})`` at ``t = 0``
with initial invariants ``\omega_{0,j} = \omega(U_j^{(0)}, W_j^{(0)})`` and normalisation
denominators ``D_j = \max\bigl(\lvert \omega_{0,j} \rvert,\, \lVert U_j^{(0)} \rVert_2 \lVert
W_j^{(0)} \rVert_2\bigr)``.

- Before the first remap (and throughout an unremapped `:none` run), ``\delta_{\mathrm{cum}}(t) = 0``.
- At each remap event ``r``, each pair is pushed forward through the closed-loop remap Jacobian
  ``D\Phi_{\mathrm{closed}}`` via central directional differences scaled by
  ``s(u) = \max\bigl(\lVert u_x \rVert_2,\, \lVert u_p / (m w) \rVert_2\bigr)`` with step
  ``\varepsilon / s(u)`` so both position and velocity perturbations remain bounded by
  ``\varepsilon`` even after repeated stretches:
  ```math
  U_j^{(r)} = D\Phi_{\mathrm{closed}}(z_r) \, U_j^{(r-1)} , \qquad
  W_j^{(r)} = D\Phi_{\mathrm{closed}}(z_r) \, W_j^{(r-1)} ,
  ```
  and the cumulative composite defect is updated to
  ```math
  \delta_{\mathrm{cum}}(t) = \max_{j=1,\dots,n_{\mathrm{pairs}}}
    \frac{\bigl\lvert \omega\bigl(U_j^{(r)}, W_j^{(r)}\bigr) - \omega_{0,j} \bigr\rvert}{D_j} .
  ```
- Between remaps ``\delta_{\mathrm{cum}}(t)`` stays constant, producing a staircase profile that
  jumps only at remap timestamps.

### Plotting conventions for logarithmic symplecticity diagnostics

Because exact zeros (such as `:none`, pre-first-remap segments, or adaptive runs that trigger
zero remaps) cannot be placed directly on a logarithmic axis, the benchmark plotting and animation
scripts clamp finite values at `TRACE_FLOOR = 1e-16` (`max(abs(v), 1e-16)`) while extending the
lower axis limit by ``0.5`` decades below the floor (to ``10^{-16.5}``) with integer-decade ticks
starting at ``10^{-16}`` and a dotted reference line at ``10^{-16}``. As a result:

- Floor-clamped zero traces sit visibly above the bottom axis spine rather than merging into it.
- Runs with zero remap events carry an explicit annotation (`No remap events (defect = 0, plotted at 10⁻¹⁶ floor)` in single-method figures, and `No remaps (defect = 0)` with a floor trace in overview animations).
- Continuum reference solvers (`spline_galerkin`, `grid_arakawa`) do not evolve discrete marker
  coordinates and display `Symplecticity: N/A (continuum solver)`.
- Coincident open-loop and closed-loop values are rendered with larger outlined open-loop circles
  around filled closed-loop diamonds so both series remain distinguishable.
- **Overview animations plot per-remap open-loop and closed-loop defects directly** (falling back
  to `symp_cumulative` only when no per-remap data exists). Plotting only `symp_cumulative` hides
  symplecticity whenever cumulative tracking is disabled (`--no-cum-symp`), pins exact-identity
  constructions such as [`GaugeRezoning`](@ref) onto the ``10^{-16}`` floor behind the mass trace,
  and stretches the shared vertical scale across dozens of decades whenever closed-loop
  finite-difference discontinuities amplify tangent norms geometrically (see `K78` in
  [Known issues](@ref verification-known-issues)). Plotting `symp_open_loop` (teal dashed line with
  open circles) alongside `symp_closed_loop` (purple dotted line with filled diamonds) separates
  algebraic map symplecticity (``\lesssim 10^{-9}`` for symplectic maps versus ``O(1)`` for
  non-symplectic baselines) from closed-loop state dependence on a compact shared scale. Likewise,
  panel `(d)` of `overview_symplecticity` in `scripts/long_pic/plot_summary.jl` falls back to the
  maximum per-remap closed-loop defect when no run carries finite `symp_cumulative`.

## [Conservation diagnostics](@id verification-diagnostics-conservation)

### Single-remap conservation (`conservation_report`, `case_conservation`)

For any pair of marker ensembles `before` and `after`, [`conservation_report`](@ref) returns the
changes in total weight ``\Delta W``, total canonical momentum norm ``\lVert \Delta P \rVert_2``,
and total kinetic energy ``\Delta K``, and — when supplied a [`PeriodicGrid`](@ref) — the
largest relative changes across nodes of the linear-hat grid moments
``\mathcal{M}_i^{(k)} = \sum_a w_a S_i(x_a) v_a^k`` for ``k = 0`` (charge), ``k = 1`` (current),
and ``k = 2`` (kinetic energy), normalised against ``\mathcal{M}_i^{(k)}(\lvert v \rvert)``.
[`case_conservation`](@ref) returns the dimensionless relative forms used by the
[failure map](@ref standard-failure-map):
```math
\frac{\lvert \Delta W \rvert}{\sum_a \lvert w_a \rvert} , \qquad
\frac{\lvert \Delta P \rvert}{m \sum_a \lvert w_a \rvert \lvert v_a \rvert} , \qquad
\frac{\lvert \Delta K \rvert}{K_{\mathrm{before}}} , \qquad
\frac{\max_i \lvert \Delta \mathcal{M}_i^{(k)} \rvert}{\max_i \mathcal{M}_i^{(k)}(\lvert v \rvert)}
\quad (k = 0, 1) .
```

### Long-time self-consistent PIC conservation and per-remap energy jumps

At every saved frame of a self-consistent Vlasov–Poisson run (`run_realistic_pic`), the total
energy is ``E(t) = K(t) + W_{\mathrm{field}}(t)``, where ``W_{\mathrm{field}}`` is evaluated from
a fresh cubic B-spline `PoissonField` deposit of the current markers. Relative conservation errors
are defined as
```math
\varepsilon_M(t) = \frac{\lvert M(t) - M_0 \rvert}{\max(\lvert M_0 \rvert,\, 10^{-16})} , \qquad
\varepsilon_P(t) = \frac{\lvert P(t) - P_0 \rvert}{P_{\mathrm{scale}}} , \qquad
\varepsilon_E(t) = \frac{\lvert E(t) - E_0 \rvert}{\max(\lvert E_0 \rvert,\, 10^{-16})} ,
```
where ``v_{\mathrm{th}} = \sqrt{2 K_0 / M_0}`` and
```math
P_{\mathrm{scale}} = \begin{cases}
\lvert P_0 \rvert & \text{if } \lvert P_0 \rvert > 10^{-2} \lvert M_0 \rvert v_{\mathrm{th}} , \\
\max(\lvert M_0 \rvert v_{\mathrm{th}},\, 10^{-16}) & \text{otherwise} .
\end{cases}
```
This thermal-momentum scale keeps ``\varepsilon_P(t)`` well-conditioned on symmetric
zero-momentum initial distributions (such as two-stream instability and Landau damping), where
random initial cell jitter yields ``\lvert P_0 \rvert \sim 10^{-3}\text{–}10^{-2} \ll \lvert M_0 \rvert v_{\mathrm{th}}``
while nonzero-drift beams (such as bump-on-tail) normalise by ``\lvert P_0 \rvert``. At each remap event, the runner also records the signed jumps
``(\Delta K, \Delta W, \Delta E)`` computed from fresh field deposits immediately before and
after [`remap`](@ref), separating kinetic-energy mismatch from electrostatic charge-basis
mismatch.

## [Sampling health, representation, and containment diagnostics](@id verification-diagnostics-sampling)

- **Phase-space evenness and hole fraction ([`case_evenness`](@ref), [`phase_cell_statistics`](@ref)):**
  bins markers inside ``[-L/2, L/2) \times [-V, V]`` onto a ``g_x \times g_v`` grid and reports
  the empty-cell count/fraction and the relative standard deviation of cell marker counts
  (`rstd = std(counts) / mean(counts)`), both on the full box and restricted to cells whose
  centre has positive represented density. The same `empty_cell_frac` and `cell_rstd` statistics
  drive `AdaptiveDistortionTrigger` in long-time runs.
- **Effective particle count (Kish ``N_{\mathrm{eff}}``):** measures weight uniformity via
  ```math
  N_{\mathrm{eff}} = \frac{\bigl(\sum_{a=1}^N w_a\bigr)^2}{\sum_{a=1}^N w_a^2} ,
  ```
  evaluated with ``w_{\max}``-scaled sums to prevent overflow. Equal positive weights attain
  ``N_{\mathrm{eff}} = N``; strong weight dispersion or sign oscillation lowers ``N_{\mathrm{eff}}``.
- **Weight spread ([`case_weights`](@ref)):** records `min`, `max`, `ratio = max / min`
  (``\infty`` if ``\min w \le 0``), and `small_share` (the fraction of total weight held by
  markers below ``10^{-2}`` of the mean weight).
- **Box containment and marker displacement ([`case_outside`](@ref), [`case_displacement`](@ref)):**
  counts markers leaving ``[-V, V]`` (`outside_count`, including non-finite velocities), their
  weight share, ``\max_a \lvert v_a \rvert``, non-finite marker count, and marker-by-marker
  changes (`max_dx` periodically wrapped, `max_dv`, `max_weight_change`).
- **Smoothed density representation error ([`case_representation`](@ref)):** evaluates the relative
  ``L^2`` distance ``\lVert \sum_a w_a K(\cdot - x_a, \cdot - v_a) - K * f \rVert_2 / \lVert
  K * f \rVert_2`` on an `ngrid × ngrid` box grid using a periodic Gaussian kernel with widths
  ``h_x = 0.45 L / (2\pi)`` and ``h_v = 0.35 V / 2.25`` (precomputed once by
  [`case_reference`](@ref)).
- **Grid charge noise ([`case_charge_noise`](@ref)):** evaluates the relative ``L^2`` error
  ``\lVert \mathcal{M}^{(0)} - E \rVert_2 / \lVert E \rVert_2`` between the deposited linear-hat
  grid charge and the exact midpoint-quadrature grid charge ``E_i = \int S_i(x) \rho(x) \,
  \mathrm{d}x``.

## [Electrostatic physics and continuum reference diagnostics](@id verification-diagnostics-physics)

To assess physical fidelity beyond conservation laws, the self-consistent PIC and continuum
runners record:

- **Spatial Fourier mode spectrum:** amplitudes
  ``\lvert \hat{\rho}_m(t) \rvert = L^{-1} \bigl\lvert \sum_a w_a \mathrm{e}^{-\mathrm{i} m k_0 x_a} \bigr\rvert``
  for modes ``m = 1, \dots, 4`` (``k_0 = 2\pi / L``), alongside the electrostatic field energy
  ``W_{\mathrm{field}}(t)``. Linear growth or damping rates ``\gamma`` are extracted by
  least-squares fits to ``\tfrac{1}{2} \ln W_{\mathrm{field}}(t)`` over the linear window.
- **Relative ``L^2`` electric-field error against continuum truth:** at matching timestamps,
  ```math
  \varepsilon_E^{\mathrm{field}}(t) = \frac{\lVert E(t) - E_{\mathrm{ref}}(t) \rVert_2}
                                           {\lVert E_{\mathrm{ref}}(t) \rVert_2} ,
  ```
  evaluated on `x_eval` against the continuum reference (`spline_galerkin` or `grid_arakawa`),
  together with the discrete velocity-grid recurrence time ``T_{\mathrm{rec}} = 2\pi /
  (k \Delta v_{\mathrm{ref}})`` beyond which finite-grid continuum solutions experience numerical
  filament recurrence.
- **Continuum Casimir and entropy invariants:** continuum reference runs additionally record the
  ``L^2`` Casimir ``C_2(t) = \tfrac{1}{2} \iint f(x, v, t)^2 \, \mathrm{d}x \, \mathrm{d}v`` and
  the masked Boltzmann entropy
  ``S_B(t) = -\iint_{f > 0} f(x, v, t) \ln f(x, v, t) \, \mathrm{d}x \, \mathrm{d}v``.
- **Problem-specific physics diagnostics (`scripts/long_pic/problem_diagnostics.jl`):** total
  energy conservation alone cannot distinguish a physically accurate simulation from one in which a
  remap injects spurious electrostatic energy ``W(t)`` at the expense of kinetic energy ``K(t)`` or
  damps resonant trapping oscillations. To evaluate physical fidelity quantitatively against
  analytical dispersion theory and the continuum `spline_galerkin` reference,
  `scripts/long_pic/problem_diagnostics.jl` computes per-case field-energy diagnostics and writes
  `problem_diagnostics.{png,pdf}`, `problem_metrics.csv`, cross-tier literature comparisons, and
  `problem_metrics_summary.csv`:
  - **Electrostatic field-energy evolution ``W(t)`` and fitted rates:** linear Landau damping rate
    and oscillation frequency (``\gamma = -0.1534``, ``\omega_r = 1.4157``) with noise-floor
    crossover time ``t_{\mathrm{noise}}``; nonlinear Landau initial damping and trapping regrowth
    envelopes (``\gamma_1 = -0.2812``, ``\gamma_2 = +0.0815``) and ``\lVert E(t) \rVert_2``;
    two-stream and bump-on-tail linear growth rates (``\gamma = 0.2592`` and ``0.1981``), peak
    saturation energy ``W_{\max}``, and late-time mean ``\overline{W}_{\mathrm{late}}``.
  - **BGK electron-hole centre drift ``\Delta x_{\mathrm{hole}}(t)`` (`two_stream`):** tracks the
    periodic centre of the saturated vortex trough relative to ``x = L/2``. A non-zero initial total
    momentum drives immediate secular drift of the hole, whereas zero-momentum symmetric sampling
    keeps the hole stationary through saturation and isolates finite-``N`` or remap-induced drift.
  - **Spatially averaged velocity distribution ``\langle f \rangle_x(v, T)``:** measures the ``L^1``
    deviation from the continuum reference (and the bump plateau profile in `bump_on_tail`),
    exposing velocity-space ringing, tail distortion, or diffusive smearing hidden in global norms.
  - **Post-remap energy error (`post_remap_max_rel_energy`):** evaluates
    ``\max_{t \ge t_{\mathrm{remap},1}} \varepsilon_E(t)``, separating remap-induced energy drift
    from pre-remap initial leapfrog transients (such as the large-amplitude ``t \approx 1.5`` peak
    in nonlinear Landau damping).

## Summary of diagnostics and verification tests

| Diagnostic | Entry point | Scaling | Primary test file |
|:--|:--|:--|:--|
| Exact canonical Jacobian defect | [`symplecticity_defect`](@ref), [`fd_jacobian`](@ref) | ``O(N^3)`` | `test/common/symplectic.jl` |
| Presymplectic pullback residual | [`pullback_residual`](@ref), [`presymplectic_matrix`](@ref) | ``O(N^3)`` | `test/common/symplectic.jl` |
| Matrix-free 2-form defect | `matrix_free_symplecticity_defect`, `symplectic_2form` | ``O(n_{\mathrm{pairs}} N)`` | `test/common/symplectic.jl` |
| Open-loop and closed-loop remap defects | `remap_symplecticity_defects` | ``O(n_{\mathrm{pairs}} N)`` | `test/standard/pic.jl`, `test/standard/pic_run.jl` |
| Cumulative multi-remap 2-form defect | `run_realistic_pic` (`symp_cumulative`) | ``O(n_{\mathrm{pairs}} N)`` per remap | `test/standard/pic_run.jl` |
| Single-remap conservation | [`conservation_report`](@ref), [`case_conservation`](@ref) | ``O(N)`` | `test/common/interface.jl`, `test/standard/measures.jl` |
| Long-time conservation and remap jumps | `run_realistic_pic` (`rel_*`, `remaps`) | ``O(N)`` per frame/remap | `test/standard/pic_run.jl` |
| Evenness, Kish ``N_{\mathrm{eff}}``, containment | [`case_evenness`](@ref), [`case_outside`](@ref), [`case_weights`](@ref) | ``O(N)`` | `test/standard/measures.jl`, `test/standard/pic_run.jl` |
| Representation error and charge noise | [`case_representation`](@ref), [`case_charge_noise`](@ref) | ``O(N n_{\mathrm{grid}}^2)``, ``O(N)`` | `test/standard/measures.jl` |
| Mode spectrum, field ``L^2`` error, ``C_2``, ``S_B`` | `run_realistic_pic`, `run_continuum_reference` | ``O(N)``, ``O(n_x n_v)`` | `test/standard/pic_run.jl` |
