# [Algorithm](@id sliced-algorithm)

```@meta
CurrentModule = ParticleRemapping.SlicedRedistribution
```

The sliced redistribution acts on 1D-1V markers ``(x_a, v_a, w_a)``, ``a = 1, \dots, N``, targeting
the phase-space box ``[-L_x, L_x) \times [-V_{\max}, V_{\max}]``. In ``d`` dimensions it acts along
each canonical axis ([per-axis version](@ref sliced-per-axis)). Write
``w_{\mathrm{ref}} = \frac{1}{N} \sum_{a=1}^{N} w_a`` and ``p_a = m w_a v_a``. The slice counts
``B_v`` and ``B_x`` divide ``N``, giving equal slice sizes ``n_v = N / B_v`` and ``n_x = N / B_x``.
After the second sorting step places marker ``a`` into position slice ``b \in \{1, \dots, B_x\}``
at intra-slice momentum rank ``r \in \{1, \dots, n_x\}``, the pair ``(b, r)`` — together with its
target cell centre ``(x^{\mathrm{anc}}_a, v_r)`` — is called the marker's **slot**; the positive
scalar ``\mu_a`` is its slot multiplier.

Parameter subscripts ``q`` and ``p`` distinguish the two lifts ``\Psi_q`` and ``\Psi_p``, matching
keywords such as `β_mean_q` and `ε_p_spacings` of [`SlicedQuantileRemap`](@ref). Importantly, the
lifts ``\Psi_q``, ``\Psi_p`` and the squeeze ``T_\mu`` act on Euclidean ``\mathbb{R}^N`` without
periodic wrapping; only [`kernel_density_ratio`](@ref) and the phase-space diagnostics wrap
periodically in ``x``, so any wrapping of output positions into ``[-L_x, L_x)`` is external.

## [The map](@id sliced-map-algorithm)

**Algorithm (sliced redistribution).**

1. **Velocity slices.** Sort the markers by ``v`` into ``B_v`` slices of ``n_v`` markers and order
   each slice by ``x``. The position targets are the ``n_v`` uniform cell midpoints
   ``\tau^x_r = -L_x + (2r - 1) L_x / n_v`` of ``[-L_x, L_x]``. The momentum anchor of a marker in
   velocity slice ``b`` is
   ``p^{\mathrm{anc}}_a = m w_{\mathrm{ref}} \bigl(-V_{\max} + (2b - 1) V_{\max} / B_v\bigr)``.
2. **Position lift ``\Psi_q``.** Compute
   ``(\tilde{x}, \tilde{p}) = \bigl(\nabla S_1(x), \, p^{\mathrm{anc}} + (\nabla^2 S_1(x))^{-1} (p - p^{\mathrm{anc}})\bigr)``
   using the [sliced quantile potential](@ref sliced-lift-structure) ``S_1`` with parameters
   ``\beta_{\mathrm{mean}, q}``, ``\beta_{\mathrm{intra}, q}``, and ``\varepsilon_q``.
3. **Position slices.** Sort the lifted markers by ``\tilde{x}`` into ``B_x`` slices of ``n_x``
   markers and order each slice by ``\tilde{p}``. Marker ``a`` in slice ``b`` at rank ``r`` now
   occupies slot ``(b, r)`` with position anchor ``x^{\mathrm{anc}}_a = -L_x + (2b - 1) L_x / B_x``
   and momentum target ``\tau^p_r = m w_{\mathrm{ref}} v_r``, where
   ``v_r = -V_{\max} + (2r - 1) V_{\max} / n_x`` is the slot velocity.
4. **Momentum lift ``\Psi_p``.** Compute
   ``(\hat{x}, \hat{p}) = \bigl(x^{\mathrm{anc}} + (\nabla^2 S_2(\tilde{p}))^{-1} (\tilde{x} - x^{\mathrm{anc}}), \, \nabla S_2(\tilde{p})\bigr)``
   using the potential ``S_2`` with parameters ``\beta_{\mathrm{mean}, p}``,
   ``\beta_{\mathrm{intra}, p}``, and ``\varepsilon_p``.
5. **Multipliers.** Compute positive slot multipliers ``\mu`` with ``\sum_{a=1}^{N} \mu_a = N``
   from the input marker density ([predictor–corrector loop](@ref sliced-multipliers)).
6. **Weight squeeze ``T_\mu``.** Apply
   ``(\bar{x}, \bar{p}) = T_\mu(\hat{x}, \hat{p})`` around the anchors ``x^{\mathrm{anc}}``
   ([weight squeeze](@ref sliced-squeeze-structure)).
7. **Gauge step ``\mathcal{F}``.** Keep ``\bar{x}``, set ``\bar{w}_a = w_{\mathrm{ref}} \mu_a``,
   and set ``\bar{v}_a = \bar{p}_a / (m \bar{w}_a)``.

[`remap`](@ref) with [`SlicedQuantileRemap`](@ref) executes steps 1–7: [`sliced_lift_plan`](@ref)
constructs the slices, targets, and anchors; [`apply_sliced_lift`](@ref) evaluates ``\Psi_q`` and
``\Psi_p``; [`squeeze_multipliers`](@ref) computes ``\mu``; and [`canonical_weight_squeeze`](@ref)
applies ``T_\mu``.

**Mollifier widths and the ``(1 - 1/n_x)`` factor.**
For ``\Psi_q``, the adjacent position-target spacing is ``\tau^x_{r+1} - \tau^x_r = 2 L_x / n_v``,
so the code sets ``\varepsilon_q = \texttt{ε\_q\_spacings} \cdot (2 L_x / n_v)`` (default
``\texttt{ε\_q\_spacings} = 2.0``). For ``\Psi_p``, the adjacent momentum-target spacing is
``\tau^p_{r+1} - \tau^p_r = 2 m w_{\mathrm{ref}} V_{\max} / n_x``, whereas the largest momentum
target magnitude is

```math
L_p = \max_{1 \le r \le n_x} \lvert \tau^p_r \rvert
    = m w_{\mathrm{ref}} V_{\max} \Big(1 - \frac{1}{n_x}\Big) .
```

The implementation sets ``\varepsilon_p = \texttt{ε\_p\_spacings} \cdot (2 L_p / n_x)``, so the
reference length ``2 L_p / n_x`` equals ``(1 - 1/n_x)`` times the adjacent momentum-target spacing
``2 m w_{\mathrm{ref}} V_{\max} / n_x`` (for example, ``0.9`` of a spacing at ``n_x = 10`` and
``0.5`` of a spacing at ``n_x = 2``).

```@example sliced-algorithm
using ParticleRemapping
mk = electric_wave_simulation(electric_wave_markers()).markers
result = remap(SlicedQuantileRemap(), mk)
(; weight = sum(result.markers.w) - sum(mk.w),
   momentum = total_momentum(result.markers) - total_momentum(mk),
   empty_cells = (phase_cell_statistics(mk.x, mk.v).empty,
                  phase_cell_statistics(result.markers.x, result.markers.v).empty))
```

The slices, orders, anchors, and multipliers depend on the input state; steps 2, 4, and 6 are
canonical on Euclidean ``\mathbb{R}^{2N}`` for each frozen choice of them
([theorem](@ref sliced-composed-map)).

### State-anchored lifts, quantile momentum targets, and trailing gauge projection

When the sliced lift is composed with a trailing [convex KL-entropy gauge projection](@ref remap-moment-project)
(`ParticleRemapping.GaugeProjectedRemap`), exact kinetic-energy conservation at fixed canonical
momenta ``P`` requires the Cauchy–Schwarz feasibility bound
``K_{\min}(P) = (\sum_a |P_a|)^2 / (2 m M_0) \le K_{\mathrm{ref}}``.
Three options on [`SlicedQuantileRemap`](@ref) and [`sliced_lift_plan`](@ref) keep the lifted
momenta strictly inside this feasible region without altering open-loop symplecticity:

1. **State anchors (`state_anchors = true`):** sets the frozen lift anchors to the pre-lift state
   itself, ``p^{\mathrm{anc}} = p`` in ``\Psi_q`` and ``x^{\mathrm{anc}} = \tilde{x}`` in ``\Psi_p``.
   Because the anchors remain frozen constants during differentiation of the lift, the anchored
   cotangent lift stays an exact Type-2 canonical transformation, while ``p - p^{\mathrm{anc}} = 0``
   at the start of ``\Psi_q`` prevents artificial momentum amplification from slice-centre offsets.
2. **Quantile momentum targets (`quantile_momentum_targets = true`):** draws the ``n_x``
   intra-slice momentum targets ``\tau^p_r`` from the empirical order-statistic quantiles of the
   centred lifted momenta ``\tilde{p}`` rather than uniform spacing across ``[-V_{\max}, V_{\max}]``,
   so the ``\Psi_p`` lift does not inflate ``\sum_a |P_a|`` toward the velocity-box boundary.
3. **Pure-lift mode (`iterations = 0`):** skips the KDE predictor–corrector loop and keeps unit
   multipliers ``\mu = \mathbf{1}`` (so ``T_\mu = \mathrm{id}``), delegating exact weight
   reconstruction, nodal grid-charge conservation, kinetic-energy conservation, and velocity-box
   containment to a trailing moment projection such as
   [`gauge_moment_project`](@ref ParticleRemapping.gauge_moment_project) or
   [variable-weight cubic B-spline moment squeeze](@ref remap-weighted-moment-squeeze).

### Velocity-ordered momentum lift for variable-weight ensembles (`velocity_momentum_lift`)

On variable-weight PIC ensembles whose weights span several orders of magnitude between core and
tail, sorting each position slice by canonical momentum ``\tilde{p}_a = m w_a \tilde{v}_a``
interleaves high-speed tail markers (``w_a \ll w_{\mathrm{ref}}``, hence small ``|\tilde{p}_a|``)
with core markers near ``v \approx 0``. Applying a core-scale momentum shift ``\Delta p`` to a
tail marker divides by ``m w_a`` and produces huge post-lift velocities ``\hat{v}_a \gg V_{\max}``,
forcing any trailing weight projection to inflate tail weights by orders of magnitude. At the same
time, pulling every position slice toward global empirical momentum quantiles erases spatial
modulations ``\delta f(x, v)``.

Setting `velocity_momentum_lift = true` on [`SlicedQuantileRemap`](@ref) (with ``0 \le \beta_{\mathrm{intra}, p} < 1``)
avoids both failure modes in steps 3–4 (both in 1D and per axis for ``d > 1``):

1. Sort each position slice ``b`` by the lifted velocity ``\tilde{v}_a = \tilde{p}_a / (m w_a)``
   rather than by ``\tilde{p}_a``.
2. Within each slice of ``n_b \ge 3`` markers, build equispaced target velocities spanning the
   slice's own velocity range ``[\tilde{v}_{(1)}, \tilde{v}_{(n_b)}]``, shift them by the unique
   constant ``\Delta v_b`` that conserves local slice momentum
   ``\sum_{a \in b} w_a v^*_a = \sum_{a \in b} w_a \tilde{v}_a``, clamp to ``[-V_{\max}, V_{\max}]``,
   and form frozen momentum targets ``p^{\mathrm{tgt}}_a = m w_a v^*_a`` (adjusted globally so
   ``\sum_a p^{\mathrm{tgt}}_a = \sum_a \tilde{p}_a``).
3. Apply the linear symplectic lift around the frozen anchors ``x^{\mathrm{anc}}``:
   ```math
   \hat{p}_a = (1 - \beta_{\mathrm{intra}, p}) \, \tilde{p}_a + \beta_{\mathrm{intra}, p} \, p^{\mathrm{tgt}}_a ,
   \qquad
   \hat{x}_a = x^{\mathrm{anc}}_a + \frac{\tilde{x}_a - x^{\mathrm{anc}}_a}{1 - \beta_{\mathrm{intra}, p}} .
   ```

For frozen ``(p^{\mathrm{tgt}}, x^{\mathrm{anc}})``, the Jacobian is diagonal with reciprocal
factors ``(1 - \beta_{\mathrm{intra}, p})^{-1}`` on ``x`` and ``(1 - \beta_{\mathrm{intra}, p})``
on ``p``, so the lift is an exact linear symplectic diffeomorphism on ``\mathbb{R}^{2N}`` that
conserves total momentum, keeps velocity targets inside ``[-V_{\max}, V_{\max}]``, and preserves
spatial variations across slices. When `state_anchors = true`, ``x^{\mathrm{anc}} = \tilde{x}``
keeps positions unchanged during the velocity lift; pairing `velocity_momentum_lift = true` with
`iterations = 0` also skips the uniform weight squeeze and preserves the incoming weights ``w`` for
a trailing [variable-weight cubic B-spline moment squeeze](@ref remap-weighted-moment-squeeze).

## Worked example: four markers on a mini-checkerboard

To make every matrix, attenuation factor, and canonical conservation law transparent by hand,
consider ``N = 4`` markers of unit mass ``m = 1`` in ``[-1, 1)^2`` with two markers in ``Q_3``
(``x < 0, v < 0``), two in ``Q_1`` (``x > 0, v > 0``), and zero markers in ``Q_2`` and ``Q_4``:

```math
x = (-0.70, \, -0.30, \, 0.30, \, 0.70) , \quad
v = (-0.80, \, -0.20, \, 0.30, \, 0.90) , \quad
w = (0.20, \, 0.30, \, 0.35, \, 0.15) .
```

Their total weight is ``\sum_a w_a = 1`` (so ``w_{\mathrm{ref}} = 0.25``), their canonical momenta
are ``p = m w v = (-0.160, \, -0.060, \, 0.105, \, 0.135)``, and total momentum is
``P = \sum_a p_a = 0.020``. Choose ``B_v = B_x = 2`` (so ``n_v = n_x = 2``), ``L_x = V_{\max} = 1``,
``\beta_{\mathrm{mean}, q} = 0.75``, ``\beta_{\mathrm{intra}, q} = 0.80``,
``\texttt{ε\_q\_spacings} = 0.75``, ``\beta_{\mathrm{mean}, p} = 0.50``,
``\beta_{\mathrm{intra}, p} = 0.75``, ``\texttt{ε\_p\_spacings} = 1.5``, and kernel widths
``h_x = h_v = 0.5``.

1. **Velocity slices and ``\Psi_q``.** Sorting by ``v`` yields slices ``S_1 = (1, 2)`` and
   ``S_2 = (3, 4)``, each already ordered by ``x``, with position targets
   ``\tau^x = (-0.5, 0.5)`` (half-span ``R_q = 0.5``) and momentum anchors
   ``p^{\mathrm{anc}} = (-0.125, -0.125, 0.125, 0.125)``. The mollifier width is
   ``\varepsilon_q = 0.75 \cdot (2 \cdot 1 / 2) = 0.75``, giving ``\rho_q = 0.75 / 0.5 = 3/2`` and
   exact attenuation factor
   ``\kappa_q = (\sqrt{4 + 9/4} - 3/2) / 2 = (5/2 - 3/2) / 2 = 0.5``.
   In both slices the marker separation is ``\Delta x = 0.40``, forming an ``8\text{--}15\text{--}17``
   right triangle with ``\varepsilon_q = 0.75``:
   ``\sqrt{0.40^2 + 0.75^2} = 0.85`` and ``\Delta x / 0.85 = 8/17``. With ``\bar{x} = 0``,
   ``\bar{x}_1 = -0.5``, and ``\bar{x}_2 = 0.5``, the gradient formula gives

   ```math
   \tilde{x}_1 = (0.80 - 0.75)(-0.5) + 0.20(-0.70) - \frac{0.80}{2 \cdot 0.5} \cdot 1 \cdot \frac{8}{17}
               = -0.165 - \frac{6.4}{17} \approx -0.5415 ,
   ```

   and similarly ``\tilde{x} = (-0.5415, \, 0.2915, \, -0.2915, \, 0.5415)``. Markers 2 and 3 have
   crossed ``x = 0`` into ``Q_4`` and ``Q_2``, giving one marker per quadrant ``(1, 1, 1, 1)``.
   On the ANOVA subspaces ``E_0 \oplus E_1 \oplus E_2``, ``\nabla^2 S_1`` has exact eigenvalues
   ``\lambda_0 = 1``, ``\lambda_1 = 1 - 0.75 = 0.25``, and (twice)
   ``\lambda_2 = 0.20 + 2 \cdot 0.80 \cdot 0.75^2 / 0.85^3 \approx 1.6655``. Projecting
   ``\Delta p = p - p^{\mathrm{anc}} = (-0.035, 0.065, -0.020, 0.010)`` onto ``E_0``, ``E_1``, and
   ``E_2`` gives ``e_0 = (0.005, 0.005, 0.005, 0.005)``,
   ``e_1 = (0.010, 0.010, -0.010, -0.010)``, and ``e_2 = (-0.050, 0.050, -0.015, 0.015)``.
   Inverting ``\nabla^2 S_1`` by three scalar divisions produces
   ``\tilde{p} = p^{\mathrm{anc}} + e_0 / 1 + e_1 / 0.25 + e_2 / \lambda_2 \approx (-0.1100, -0.0500, 0.0810, 0.0990)``,
   whose sum is still ``0.0200 = P``.

2. **Position slices and ``\Psi_p``.** Sorting by ``\tilde{x}`` forms slices ``(1, 3)`` (left) and
   ``(2, 4)`` (right), with position anchors ``x^{\mathrm{anc}} = (-0.5, 0.5, -0.5, 0.5)`` and
   momentum targets ``\tau^p = (-0.125, 0.125)``. Here ``L_p = 1 \cdot 0.25 \cdot 1 \cdot (1 - 1/2) = 0.125``
   illustrates the ``(1 - 1/n_x) = 1/2`` factor directly:
   ``\varepsilon_p = 1.5 \cdot (2 \cdot 0.125 / 2) = 0.1875``, so ``\rho_p = 0.1875 / 0.125 = 3/2``
   and again ``\kappa_p = 0.5``. The dual lift yields
   ``\hat{x} \approx (-0.4663, 0.2296, -0.1996, 0.4363)`` and
   ``\hat{p} \approx (-0.1624, -0.1205, 0.1529, 0.1500)``, keeping all four quadrants occupied and
   ``\sum_a \hat{p}_a = 0.0200``.

3. **Weight squeeze ``T_\mu`` and gauge step ``\mathcal{F}``.** Three predictor–corrector passes
   give multipliers ``\mu \approx (1.0883, 0.9203, 0.8824, 1.1091)`` summing to ``4`` (larger in
   the originally populated ``Q_1, Q_3`` corners and smaller in the newly filled ``Q_2, Q_4``
   quadrants), with common momentum shift ``c = \frac{1}{4}\sum_{a=1}^{4} (1 - \mu_a)\hat{p}_a \approx 0.0016``.
   Applying ``T_\mu`` and ``\mathcal{F}`` produces
   ``\bar{x} \approx (-0.4690, 0.2062, -0.1596, 0.4425)``,
   ``\bar{v} \approx (-0.6434, -0.4757, 0.6181, 0.6065)``, and
   ``\bar{w} \approx (0.2721, 0.2301, 0.2206, 0.2773)``, conserving total weight and momentum to
   round-off, keeping quadrant counts ``(1, 1, 1, 1)``, and attaining a frozen symplecticity defect
   below ``10^{-14}``.

```@example sliced-worked-example
using ParticleRemapping, ForwardDiff, LinearAlgebra

x = [-0.70, -0.30, 0.30, 0.70]
v = [-0.80, -0.20, 0.30, 0.90]
w = [0.20, 0.30, 0.35, 0.15]
mk = Markers(x, v, w; m = 1.0)
method = SlicedQuantileRemap(;
    Lx = 1.0, Vmax = 1.0, B_v = 2, B_x = 2,
    β_mean_q = 0.75, β_intra_q = 0.80, ε_q_spacings = 0.75,
    β_mean_p = 0.50, β_intra_p = 0.75, ε_p_spacings = 1.5,
    hx = 0.5, hv = 0.5)
res = remap(method, mk)
plan = res.info.plan

# Frozen-plan symplecticity check via ForwardDiff
function frozen_psi(z)
    st = apply_sliced_lift(plan, z[1:4], z[5:8])
    qb, pb = canonical_weight_squeeze(st.q̂, st.p̂, res.info.μ, plan.q_anc)
    vcat(qb, pb)
end
J = ForwardDiff.jacobian(frozen_psi, vcat(x, momentum(mk)))

(;
    q̃ = round.(res.info.q̃; digits = 4),
    p̃ = round.(res.info.p̃; digits = 4),
    q̂ = round.(res.info.q̂; digits = 4),
    p̂ = round.(res.info.p̂; digits = 4),
    μ = round.(res.info.μ; digits = 4),
    x̄ = round.(res.markers.x; digits = 4),
    v̄ = round.(res.markers.v; digits = 4),
    w̄ = round.(res.markers.w; digits = 4),
    quadrants = (phase_quadrant_counts(x, v), phase_quadrant_counts(res.markers.x, res.markers.v)),
    symp_defect = maximum(abs, transpose(J) * canonical_J(4) * J - canonical_J(4)),
    weight_err = abs(sum(res.markers.w) - sum(w)),
    momentum_err = abs(total_momentum(res.markers) - total_momentum(mk))
)
```

## [The stages coloured by slice](@id sliced-stages-by-slice)

The figure follows the standard example of the [overview](@ref sliced-overview) — 120 markers
pushed by the two-wave electric field of the [long-time experiment](@ref sliced-long-time) to
``T = 25`` — through the stages with ``B_v = 5`` velocity slices and ``B_x = 12`` position slices
([`sliced_stages_example`](@ref)). Momenta are plotted in velocity units ``p / (m w_{\mathrm{ref}})``
(one common scale for all markers), and panels (a)–(c) colour markers by their slice membership;
the overview draws the same stages at the input weights, coloured and sized by weight.

```@example sliced-algorithm
using CairoMakie
set_theme!(remap_theme())
ex = sliced_stages_example()
plot_sliced_stages(ex.before, ex.result)
```

- **(a) Input**: markers and boundaries of the five velocity slices (dashed), one colour per slice.
- **(b) ``\Psi_q``**: each velocity slice spreads across the 24 position targets (bottom ticks),
  while momenta update by ``(\nabla^2 S_1)^{-1}`` around the slice momentum anchors.
- **(c) ``\Psi_p``**: twelve position slices (between dashed lines, colours repeating after seven)
  move their momenta towards the ten momentum targets (grey horizontal lines).
- **(d) ``T_\mu``**: the squeeze scales momenta by ``\mu_a`` and position offsets by ``1 / \mu_a``;
  markers in slots with small ``\mu_a`` move beyond ``\pm L_x`` in Euclidean ``\mathbb{R}^N``, and
  the plotting helper wraps their positions into ``[-\pi, \pi)``. Colour and size show
  ``w_{\mathrm{ref}} \mu_a``.
- **(e) Multipliers**: ``\mu`` versus slot momentum, tracking the input density ratio (near unity
  in the bulk, small in the tails).
- **(f) ``\mathcal{F}``**: final markers with weights ``w_{\mathrm{ref}} \mu_a`` (colour and size)
  and velocities ``\bar{p}_a / (m \bar{w}_a)``.

The animation interpolates linearly between consecutive stages in this plane, coloured by velocity
slice:

```@example sliced-algorithm
animate_sliced_stages("sliced-slices.mp4", ex.before, ex.result)
nothing # hide
```

```@raw html
<video src="./sliced-slices.mp4" controls loop muted playsinline style="width:100%"></video>
```

## [Slices and quantile targets](@id sliced-slices)

[`sorted_slices`](@ref)`(slice_key, order_key, B)` partitions ``N`` markers into ``B`` equal slices
by `slice_key` and sorts each slice by `order_key`. [`uniform_quantile_targets`](@ref)`(L, n)`
returns the ``n`` cell midpoints ``-L + (2r - 1) L / n`` of ``[-L, L]``, serving both as
intra-slice targets and as slice centres. [`slice_anchors`](@ref) assigns each marker its slice
centre.

```@example sliced-algorithm
bins = sorted_slices([0.3, -1.2, 0.8, -0.1, 1.5, -0.7], [5.0, 1.0, 3.0, 2.0, 4.0, 6.0], 2)
(; bins, targets = uniform_quantile_targets(1.0, 3),
   anchors = slice_anchors(bins, uniform_quantile_targets(2.0, 2)))
```

## [The lifts](@id sliced-lifts)

**Algorithm (sliced quantile lift ``(u, v) \mapsto (\tilde{u}, \tilde{v})``).**

1. Compute the global mean ``\bar{u}`` and slice means ``\bar{u}_b``.
2. For each marker ``a = a_r`` in slice ``b``, evaluate the mollified pairwise sum
   ``\rho_a = \sum_{s=1}^{n_b} \lvert \tau_r - \tau_s \rvert (u_a - u_{a_s}) / \sqrt{(u_a - u_{a_s})^2 + \varepsilon^2}``
   and set

   ```math
   \tilde{u}_a = \beta_{\mathrm{mean}} \bar{u}
     + (\beta_{\mathrm{intra}} - \beta_{\mathrm{mean}}) \bar{u}_b
     + (1 - \beta_{\mathrm{intra}}) u_a
     + \frac{\beta_{\mathrm{intra}}}{n_b \kappa_b} \rho_a .
   ```
3. Form each ``n_b \times n_b`` symmetric positive-definite slice block ``H_b(u)`` and factor it
   in place by Cholesky.
4. Solve ``\nabla^2 S(u)(\tilde{v} - v^{\mathrm{anc}}) = v - v^{\mathrm{anc}}`` via the exact
   block-Cholesky and Sherman–Morrison formula derived in
   [Block-Cholesky and Sherman–Morrison Hessian inversion](@ref sliced-lift-structure).

[`split_quantile_ot_lift`](@ref) implements this lift, and [`dual_quantile_ot_lift`](@ref) applies
it with ``(u, v) = (p, x)``. [`sliced_quantile_potential`](@ref) and
[`sliced_quantile_hessian`](@ref) expose ``S`` and ``\nabla^2 S`` directly.

```@example sliced-algorithm
u = [-0.9, -0.2, 0.1, 0.25, 0.7, 1.4]
v = [0.3, -0.1, 0.2, 0.0, -0.4, 0.1]
bins = [[1, 2, 3], [4, 5, 6]]
taus = [uniform_quantile_targets(1.0, 3), uniform_quantile_targets(1.0, 3)]
ũ, ṽ = split_quantile_ot_lift(u, v, bins, taus; β_mean = 0.5, β_intra = 0.9, ε = 0.05)
(; ũ, ṽ, sum_u = (sum(u), sum(ũ)), sum_v = (sum(v), sum(ṽ)))
```

Each slice of three spreads towards ``\bar{u}_b + (-\tfrac{2}{3}, 0, \tfrac{2}{3})`` with
``\beta_{\mathrm{intra}} = 0.9``, while its slice mean relaxes halfway (``\beta_{\mathrm{mean}} = 0.5``)
towards the global mean; both coordinate sums are conserved.

## [The squeeze multipliers](@id sliced-multipliers)

The slot multipliers come from the ratio of two kernel density estimates
([`kernel_density_ratio`](@ref)),

```math
r_a = \frac{\sum_{c=1}^{N} w_c \, K(\xi_a - x_c, \, \nu_a - v_c)}{\sum_{c=1}^{N} K(\xi_a - \xi_c, \, \nu_a - \nu_c)} ,
\qquad
K(\Delta x, \Delta v) = \exp\Big( -\frac{1}{2} \Big( \frac{2 s^2 (1 - \cos(\Delta x / s))}{h_x^2}
  + \frac{\Delta v^2}{h_v^2} \Big) \Big) , \quad s = \frac{L_x}{\pi} ,
```

dividing the smoothed density of the input markers at evaluation points ``(\xi, \nu)`` by the
smoothed density of the evaluation points themselves. Unlike the Euclidean lifts and squeeze, this
kernel is periodic in ``x`` with period ``2 L_x``.

**Algorithm (predictor–corrector multipliers).**

1. Initialise ``(\xi, \nu) = (\hat{x}, \, \hat{p} / (m w_{\mathrm{ref}}))``.
2. Repeat `iterations` times (default ``3``): set ``\mu_a \propto r_a + 0.08 \, w_{\mathrm{ref}}``
   (with floor `ratio_floor = 0.08`) normalised to ``\sum_{a=1}^{N} \mu_a = N``; squeeze
   ``(\hat{x}, \hat{p})`` with these ``\mu`` and update
   ``(\xi, \nu) = (\bar{x}, \, \bar{p} / (m w_{\mathrm{ref}} \mu))``.

The floor ``0.08 \, w_{\mathrm{ref}}`` keeps every multiplier strictly positive. The corrector
passes re-evaluate the density ratio at the post-squeeze positions and velocities.
[`squeeze_multipliers`](@ref) implements this loop.

## [Per-axis version for ``d > 1``](@id sliced-per-axis)

For ``d \times N`` positions and velocities, canonical pairs ``(x_{a\ell}, p_{a\ell})`` for
``\ell = 1, \dots, d`` are independent. [`remap`](@ref) applies steps 1–4 independently to each
axis (velocity slices by ``v_\ell``, position slices by ``\tilde{x}_\ell``), computes one shared
vector of multipliers ``\mu`` using the ``2d``-dimensional product kernel, and squeezes every axis
with the same ``\mu``. [`per_axis_sliced_lift`](@ref) applies the position lift to each axis for
supplied slices. Because each lift inspects only the two-dimensional marginal ``(x_\ell, v_\ell)``,
a hole in the joint distribution of two distinct axes is not filled by the lifts alone
([higher dimensions](@ref sliced-higher-dimensions)).

```@example sliced-algorithm
using Random: MersenneTwister
rng = MersenneTwister(31)
x2, v2, w2 = 2π .* rand(rng, 2, 36) .- π, 0.8 .* randn(rng, 2, 36), 0.5 .+ rand(rng, 36)
mk2 = Markers(x2, v2, w2; m = 1.1)
r2 = remap(SlicedQuantileRemap(; B_v = 3, B_x = 6), mk2)
(; weight = sum(r2.markers.w) - sum(w2),
   momentum = total_momentum(r2.markers) - total_momentum(mk2))
```

## [Parameters](@id sliced-parameters)

| parameter | [`SlicedQuantileRemap`](@ref) defaults | autonomous map (suite 3) | checkerboard (suite 5a) |
|:--|:--|:--|:--|
| box ``L_x``, ``V_{\max}`` | ``\pi``, 2.25 | ``\pi``, 2.0 | 1, 1 |
| slices ``B_v``, ``B_x`` | 15, 90 (``N = 900``) | 4, 4 (``N = 16``) | 10, 20 (``N = 400``) |
| ``\beta_{\mathrm{mean}}``, ``\beta_{\mathrm{intra}}`` of ``\Psi_q`` | 0.75, 0.78 | 0.60, 0.72 | 0.80, 0.85 |
| ``\beta_{\mathrm{mean}}``, ``\beta_{\mathrm{intra}}`` of ``\Psi_p`` | 0.78, 0.80 | 0.60, 0.72 | 0.80, 0.85 |
| ``\varepsilon_q`` | ``2 \cdot (2 L_x / n_v)`` | 0.4 | 0.15 |
| ``\varepsilon_p`` | ``2 \cdot (2 L_p / n_x)`` (factor ``1 - 1/n_x``) | ``1.5 \cdot (2 L_p / n_x)`` | ``0.15 \, m w`` |
| multipliers | density ratio, ``h_x = 0.45``, ``h_v = 0.35``, floor ``0.08``, 3 passes | ``\propto 0.25 + e^{-v_j^2/2.5}`` | none |
| final weights | ``w_{\mathrm{ref}} \mu`` | limited kernel ratio | unchanged |

## Cost

Each lift solves the ``B`` independent ``n_b \times n_b`` slice blocks by in-place Cholesky
factorisation and couples the global mean rank-one update by Sherman–Morrison in
``O(\sum_b n_b^3)`` operations and ``O(\max_b n_b^2)`` memory (with ``n_b = N / B \sim \sqrt{N}``
in realistic PIC runs, this scales as ``O(N^{3/2})`` time and ``O(N)`` memory rather than
``O(N^3)`` / ``O(N^2)``). In ``d = 1``, [`kernel_density_ratio`](@ref) expands the periodic spatial
factor via ``\cos((\xi_a - x_c)/s) = \cos(\xi_a/s)\cos(x_c/s) + \sin(\xi_a/s)\sin(x_c/s)`` using
precomputed `sincos` tables, reducing trigonometric evaluations from ``O(N^2)`` to ``O(N)`` while
the pairwise sum remains ``O(N^2)`` when `iterations > 0` (and ``O(0)`` when `iterations = 0`).
The [cost in 3d3v](@ref sliced-cost-3d3v) section quantifies these counts in six-dimensional phase
space, and the [standard benchmark](@ref standard-results) reports measured wall times across
marker counts.
