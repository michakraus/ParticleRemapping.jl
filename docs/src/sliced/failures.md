# [Constructions that fail](@id sliced-failures)

```@meta
CurrentModule = ParticleRemapping.SlicedRedistribution
```

Understanding why natural alternatives fail clarifies why every component of the sliced
redistribution is necessary. Each section below identifies a failing construction, diagnoses the
mathematical mechanism behind its failure, and gives a quantitative control. Controls marked *port*
are implemented in [`SlicedRedistribution`](@ref) and checked automatically in the
[verification ledger](@ref sliced-verification); historical remarks marked *derivation* summarise
exploratory experiments that motivated the final design.

## Maps that do not couple the markers

Any symplectic map applied identically and independently to each marker preserves single-marker
phase-space volume and therefore cannot fill a phase-space hole
([uncoupled maps](@ref uncoupled-maps)). This obstruction is topological and holds regardless of
how the single-marker map is parametrised.

## [Lifts of the marginals](@id sliced-failure-marginal)

A one-slice quantile lift couples all ``N`` markers globally, but as ``N`` grows each marker's rank
approaches its marginal cumulative distribution function, so the lift reduces effectively to a
one-dimensional marginal map. *Port*, two controls:

- [`checkerboard_experiment`](@ref): applying a single slice in each lift leaves the quadrant
  counts at ``(200, 0, 200, 0)``, because both one-dimensional marginals of the checkerboard are
  already uniform. Moreover, without slice anchors the cotangent factor ``(\nabla^2 S)^{-1}`` has
  ``\ell^2`` operator norm ``\lVert (\nabla^2 S)^{-1} \rVert_2 \le 1 / (1 - \beta_{\mathrm{intra}}) = 6.67``,
  while its coordinatewise ``\ell^\infty`` amplification is larger (``12.30``), pushing individual
  positions up to ``\lvert x \rvert = 6.77`` ([hole filling](@ref sliced-checkerboard)).
- [`rotated_frame_lift_probe`](@ref): draws ``N = 400`` checkerboard markers (`seed = 42`,
  ``m = 1``) in ``Q_1`` and ``Q_3`` with **non-uniform weights**
  ``w_a = (1 + 0.5\cos(\pi x_a) e^{-v_a^2}) / N`` and action scale ``u_0 = \sqrt{m / N}``. It
  applies a one-slice convex quantile lift (``\beta = 0.25``, mollifier ``0.08 u_0``, no target
  weights) across four passes of the **six rotated canonical frames**
  ``(Q, P) = (\cos\theta \, x u_0 + \sin\theta \, p / u_0, \, -\sin\theta \, x u_0 + \cos\theta \, p / u_0)``
  at angles ``\theta \in \{0, \, \pi/4, \, \pi/2, \, 3\pi/4, \, \pi/6, \, 2\pi/3\}``. After all 24
  sub-steps, only two markers enter the empty quadrants: ``(198, 2, 200, 0)``.

Conditioning via velocity and position slices resolves this obstruction: within a narrow velocity
slice the conditional position distribution is concentrated on one side of ``x = 0``, so ``\Psi_q``
spreads markers across the entire interval regardless of their global correlation with ``v``.

The animation follows the rotated-frame lift probe on the checkerboard through its four passes of
six rotated frames:

```@example sliced-failures
using ParticleRemapping, CairoMakie
set_theme!(remap_theme())
probe = rotated_frame_lift_probe()
animate_stages("sliced-rotated-frame-lift.mp4",
    interpolate_stages(probe.states; frames_per_stage = 8, hold = 2))
nothing # hide
```

```@raw html
<video src="./sliced-rotated-frame-lift.mp4" controls loop muted playsinline style="width:100%"></video>
```

## [A repulsion with a confining wall](@id sliced-failure-wall)

A natural alternative to a convex quantile potential is a repulsive gradient step
``\Phi(Q) = Q - \alpha \nabla U(Q)`` combining Gaussian pair repulsion (width ``\sigma``) with a
quartic confining wall ``k_w Q^4 / 4``, lifted to ``(Q, P)`` via ``(\mathrm{D}\Phi)^{-\top} P``.
Its symmetric Jacobian ``\mathrm{D}\Phi = I - \alpha \nabla^2 U`` has diagonal entries
``1 - \alpha(\dots + 3 k_w Q_a^2)``, which turn negative whenever ``\lvert Q_a \rvert`` grows large
enough: ``\Phi`` ceases to be a diffeomorphism (it folds), ``\mathrm{D}\Phi`` becomes singular or
indefinite, and the cotangent lift blows up.

*Port*, [`repulsion_wall_probe`](@ref) uses the same non-uniform checkerboard markers
(`seed = 42`, ``N = 400``, ``m = 1``, weights ``w_a = (1 + 0.5\cos(\pi x_a) e^{-v_a^2}) / N``),
action scale ``u_0 = \sqrt{m / N}``, rescaled parameters ``\alpha u_0^2``, ``\sigma u_0``, and
``k_w / u_0^4`` (with ``\alpha = 0.12``, ``\sigma = 0.35``, ``k_w = 0.4``), and the six rotated
frames ``\theta \in \{0, \, \pi/4, \, \pi/2, \, 3\pi/4, \, \pi/6, \, 2\pi/3\}`` per pass:

| quantity | value |
|:--|:--|
| first sub-step with ``\lambda_{\min}(\mathrm{D}\Phi) \le 0`` | pass 3, frame 1, ``\lambda_{\min} = -4.78`` |
| first sub-step with a non-finite ``\mathrm{D}\Phi`` | pass 4, frame 3 |
| the same without the wall (``k_w = 0``), 12 passes | no fold |

By contrast, the sliced quantile potential ``S(u)`` is globally strongly convex with
``\nabla^2 S \succeq (1 - \max(\beta_{\mathrm{mean}}, \beta_{\mathrm{intra}})) I \succ 0``
everywhere on ``\mathbb{R}^N``, guaranteeing that ``\nabla S`` never folds
([sliced-lift proposition](@ref sliced-lift-structure)).

## [Reweighting at fixed momenta](@id sliced-failure-reweighting)

After the two lifts, markers sit at ``(\hat{x}_a, \hat{p}_a)``. Assigning density-consistent
weights ``\bar{w}_a`` directly at fixed momenta ``\hat{p}_a`` and setting
``\bar{v}_a = \hat{p}_a / (m \bar{w}_a)`` is symplectic (a [gauge step](@ref gauge-step)), but
dividing ``\hat{p}_a`` by very small weights sends markers far out of the velocity box, recreating
the holes just filled.

- *Derivation*: on the checkerboard, the true step-function density is zero inside ``Q_2`` and
  ``Q_4``. A Gaussian kernel density estimate is **strictly positive** everywhere on the phase
  cylinder and never vanishes mathematically, but deep inside empty quadrants at narrow bandwidth it
  becomes **exponentially small** (and underflows to floating-point zero), driving weights towards
  zero and causing ``\bar{v}_a = \hat{p}_a / (m \bar{w}_a)`` to diverge.
- *Port*, [`checkerboard_reweighting_control`](@ref): reweighting the lifted checkerboard with
  [`kernel_density_ratio`](@ref) (``h_x = h_v = 0.25``, periodic on ``[-1, 1)``) gives strictly
  positive weights ranging from ``0.171`` to ``2.35`` times the input weight, inflating the largest
  speed to ``5.69`` (compared with ``1.04`` after the lifts alone).
- *Port*, [`long_time_remap_experiment`](@ref)`(; squeeze = false)`: skipping the squeeze on the
  900-marker long-time run leaves 3 empty cells, raises the relative standard deviation to ``0.740``
  (worse than ``0.598`` before remapping, against ``0.367`` with the squeeze), triples the ``L^2``
  density error to ``0.337``, and drives ``\lvert \bar{v} \rvert`` up to ``31.9``.

This failure mode motivates the [canonical weight squeeze](@ref sliced-squeeze-structure) ``T_\mu``:
scaling ``\hat{p}_a`` by ``\mu_a`` before setting ``\bar{w}_a = w_{\mathrm{ref}}\mu_a`` cancels
``\mu_a`` in ``\bar{v}_a = \bar{p}_a / (m \bar{w}_a)`` and keeps velocities in their target slots.

The animation follows the reweighting control on the lifted checkerboard from the post-lift state
to the reweighted state at fixed momenta:

```@example sliced-failures
ex = checkerboard_experiment()
ctrl = checkerboard_reweighting_control()
animate_stages("sliced-reweighting-control.mp4",
    interpolate_stages([RemapStage(ex.sliced, "after the sliced lifts"),
        RemapStage(ctrl.markers, "reweighted at fixed momenta")]))
nothing # hide
```

```@raw html
<video src="./sliced-reweighting-control.mp4" controls loop muted playsinline style="width:100%"></video>
```

## [Stiff relaxation and narrow mollifiers](@id sliced-failure-stiff)

The cotangent factor ``(\nabla^2 S)^{-1}`` amplifies conjugate offsets most strongly along soft
eigendirections of ``\nabla^2 S``. By the [sliced-lift proposition](@ref sliced-lift-structure),
slice-mean contrasts in ``E_1`` have exact eigenvalue ``1 - \beta_{\mathrm{mean}}`` independent of
``\varepsilon``, while intra-slice modes in ``E_2`` have eigenvalue ``1 - \beta_{\mathrm{intra}}``
plus the graph Laplacian ``\Lambda_b``, whose edge weights
``\propto \varepsilon^2 / ((u_r - u_s)^2 + \varepsilon^2)^{3/2}`` decay rapidly for separations
exceeding ``\varepsilon``. Thus ``1 / (1 - \max(\beta_{\mathrm{mean}}, \beta_{\mathrm{intra}}))``
bounds the ``\ell^2`` operator norm ``\lVert (\nabla^2 S)^{-1} \rVert_2``, while coordinatewise
``\ell^\infty`` excursions can exceed that scalar bound.

- *Derivation*: setting ``\beta_{\mathrm{mean}} = \beta_{\mathrm{intra}} = 0.88`` with a narrow
  mollifier produces minimum eigenvalue ``0.12`` (``\ell^2`` operator norm ``1 / 0.12 \approx 8.33``),
  amplifying slice-mean offsets and displacing markers far from their anchors. Separating
  ``\beta_{\mathrm{mean}}`` from ``\beta_{\mathrm{intra}}`` and setting ``\varepsilon`` to
  ``1.5\text{--}2`` target spacings mitigates this stiffness ([parameters](@ref sliced-parameters)).
- *Port*, `scripts/sliced/long_time_experiment.jl`: with
  ``\beta_{\mathrm{mean}} = \beta_{\mathrm{intra}} = 0.88``, both Hessians reach minimum eigenvalue
  ``0.1200``, ``\lvert \hat{x} - x^{\mathrm{anc}} \rvert`` grows from ``0.361`` to ``0.921``, and
  ``\lvert \bar{x} - x^{\mathrm{anc}} \rvert`` reaches ``13.2``. With ``\varepsilon`` reduced to
  ``0.1`` target spacings, ``\lvert \hat{x} - x^{\mathrm{anc}} \rvert`` rises to ``0.559`` and one
  cell remains empty. Sweeping ``\varepsilon`` from ``0.1`` to ``2`` spacings increases the smallest
  eigenvalues only modestly — from ``0.2200`` to ``0.2226`` for ``\Psi_q`` (floor ``0.22``) and
  from ``0.2000`` to ``0.2187`` for ``\Psi_p`` (floor ``0.20``) — showing that a wider mollifier
  stiffens most intra-slice modes while leaving the softest slice-mean directions governed by
  ``1 - \beta_{\mathrm{mean}}``.

## [Multipliers that depend on the state](@id sliced-failure-state-mu)

A weight squeeze whose multipliers ``\mu`` are differentiated through the squeezed state is no
longer a constant-matrix linear cotangent lift. *Port*, suite 3
([autonomous map](@ref sliced-autonomous-suite)): evaluating
``\mu \propto 0.3 + \exp(-\hat{x}^2/4 - (\hat{p}/L_p)^2/2)`` smoothly inside the Jacobian produces
a symplecticity defect of ``10.8``. The density-ratio multipliers of [`SlicedQuantileRemap`](@ref)
likewise depend on the input state, so the practical remap is canonical for frozen multipliers only
([parameters that depend on the state](@ref state-dependent-parameters)). Designing state-dependent
multipliers that remain symplectic in closed loop is an open question.

## Dropping a part of a canonical map

*Port*, the negative controls of suites 1–3 ([structural suites](@ref sliced-suites)): omitting the
cotangent factor ``(\nabla^2 S)^{-1}`` breaks symplecticity by ``0.760``; omitting the gauge
velocity recoil ``\bar{v} = \bar{p}/(m\bar{w})`` produces defects ``0.507`` (for a map) and
``0.0306`` (for a pseudo-time flow step); and reading ``w`` directly at fixed ``(x, p)`` breaks
``\omega_N`` across weight leaves by ``0.974``. Every ingredient in
``\mathcal{R} = \mathcal{F} \circ T_\mu \circ \Psi_p \circ \Psi_q`` is structurally essential.
