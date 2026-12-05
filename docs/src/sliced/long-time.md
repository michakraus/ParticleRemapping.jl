# [Long-time run: variants and repeated remaps](@id sliced-long-time-page)

```@meta
CurrentModule = ParticleRemapping.SlicedRedistribution
```

This page examines the sliced redistribution on the 900-marker long-time electric-wave problem: a
single remap at ``T = 25`` with the default velocity box ``V_{\max} = 2.25``, a sensitivity study
across relaxation, mollifier, and squeeze variants, and a simulation with repeated remaps every 100
steps. The [numerical experiments](@ref sliced-experiments) page sets the same problem inside the
shared benchmark box ``V = 3`` beside all other constructions.

## [The remap after the long run](@id sliced-long-time)

[`long_time_remap_experiment`](@ref) initialises ``30 \times 30`` markers at cell centres of
``[-\pi, \pi) \times [-1.4, 1.4]`` with weights proportional to
``f_0(x, v) = (1 + 0.35 \cos x)(0.40 + v^2) e^{-v^2/1.4}`` (``\sum_a w_a = 1``, ``m = 1.2``),
advances them through 500 drift–kick–drift steps of ``\Delta t = 0.05`` in the two-wave electric
field ``E(t, x) = -0.85 \sin x - 0.75 \sin(2x - 1.3 t)`` to ``T = 25``
([`electric_wave_markers`](@ref), [`electric_wave_simulation`](@ref)), and applies one
[`remap`](@ref) using the default [`SlicedQuantileRemap`](@ref) (``L_x = \pi``, ``V_{\max} = 2.25``,
``B_v = 15``, ``B_x = 90``). Cell statistics count markers in the ``10 \times 10`` grid of
``[-\pi, \pi) \times [-2.25, 2.25]`` ([`phase_cell_statistics`](@ref)), and the ``L^2`` density
difference compares periodic kernel-smoothed densities on a ``30 \times 30`` grid
([`smoothed_density_difference`](@ref), ``h_x = 0.45``, ``h_v = 0.35``):

| quantity | before | after | threshold |
|:--|--:|--:|:--|
| empty cells | 14 | 0 | before ``\ge 10``, after ``= 0`` |
| fewest, most markers in a cell | 0, 20 | 1, 15 | |
| relative std of the cell counts | 0.598 | 0.367 | after ``< 0.65 \times`` before |
| relative ``L^2`` difference of the smoothed densities | | 0.104 | ``< 0.12`` |
| total momentum error | | ``1.1 \times 10^{-16}`` | ``< 10^{-15}`` |
| total weight error | | 0 | ``< 10^{-15}`` |
| smallest eigenvalue of ``\nabla^2 S_1``, ``\nabla^2 S_2`` | | 0.2226, 0.2187 | ``\ge 0.22``, ``\ge 0.20`` |

Because the multipliers ``\mu`` are computed from the state via [`squeeze_multipliers`](@ref), the
remap is symplectic for those frozen multipliers ([theorem](@ref sliced-composed-map)) rather than
as a closed-loop map of the state.

```@example sliced-experiments
using ParticleRemapping, CairoMakie
set_theme!(remap_theme())
ex = long_time_remap_experiment()
plot_wave_remap(ex)
```

The animation tracks this single remap through its velocity-slice lift, position-slice lift,
weight squeeze, and gauge step, coloured by slice:

```@example sliced-experiments
animate_sliced_stages("long-time-remap.mp4", ex.before, RemapResult(ex.after, ex.info))
nothing # hide
```

```@raw html
<video src="./long-time-remap.mp4" controls loop muted playsinline style="width:100%"></video>
```

### Variants

The script `scripts/sliced/long_time_experiment.jl` repeats the same ``T = 25`` remap across five
parameter and ablation variants. Columns report empty cells, minimum and maximum count per cell,
and relative standard deviation after the remap; the relative ``L^2`` density difference; the
smallest eigenvalues ``\lambda_q``, ``\lambda_p`` of ``\nabla^2 S_1`` and ``\nabla^2 S_2``; the
largest excursion from position anchors ``x^{\mathrm{anc}}`` (`q_anc`) after the lifts
(``\hat{x} = \texttt{info.q̂}``) and at output (``\bar{x} = \texttt{after.x}``, equal to `info.q̄`
with the squeeze and `info.q̂` without it); and the largest output speed ``\lvert \bar{v} \rvert``:

| variant | empty | min | max | rstd | ``L^2`` | ``\lambda_q`` | ``\lambda_p`` | ``\lvert\hat{x} - x^{\mathrm{anc}}\rvert`` | ``\lvert\bar{x} - x^{\mathrm{anc}}\rvert`` | ``\lvert\bar{v}\rvert`` |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| defaults | 0 | 1 | 15 | 0.367 | 0.104 | 0.2226 | 0.2187 | 0.361 | 3.46 | 2.87 |
| no squeeze (control) | 3 | 0 | 18 | 0.740 | 0.337 | 0.2226 | 0.2187 | 0.361 | 0.361 | 31.9 |
| ``\beta_{\mathrm{mean}} = \beta_{\mathrm{intra}} = 0.88`` | 0 | 3 | 18 | 0.337 | 0.096 | 0.1200 | 0.1200 | 0.921 | 13.2 | 2.88 |
| ``\varepsilon`` = 0.1 spacings | 1 | 0 | 17 | 0.398 | 0.097 | 0.2200 | 0.2000 | 0.559 | 2.48 | 2.74 |
| ``\varepsilon`` = 0.5 spacings | 1 | 0 | 16 | 0.369 | 0.096 | 0.2202 | 0.2006 | 0.438 | 1.98 | 2.72 |
| ``\varepsilon`` = 1 spacing | 0 | 1 | 16 | 0.353 | 0.097 | 0.2206 | 0.2034 | 0.374 | 2.48 | 2.77 |

Three physical mechanisms stand out in the table:

- **Skipping the squeeze (`no squeeze`).** Setting ``\bar{w} = w_{\mathrm{ref}} \mu`` at fixed
  momenta ``\hat{p}`` leaves positions unchanged (``\lvert \bar{x} - x^{\mathrm{anc}} \rvert = 0.361``)
  but inflates ``\bar{v} = \hat{p} / (m \bar{w})`` up to ``31.9`` in low-weight tail slots,
  re-emptying 3 cells and tripling the ``L^2`` density error
  ([reweighting at fixed momenta](@ref sliced-failure-reweighting)).
- **Stiff relaxation (``\beta = 0.88``).** Pushing ``\beta_{\mathrm{mean}}`` and
  ``\beta_{\mathrm{intra}}`` towards ``1`` drops both minimum Hessian eigenvalues to
  ``1 - 0.88 = 0.1200``, amplifying position excursions after ``\Psi_p`` from ``0.361`` to
  ``0.921`` and after ``T_\mu`` to ``13.2``
  ([stiff relaxation and narrow mollifiers](@ref sliced-failure-stiff)).
- **Squeeze excursion at defaults.** Even at the default parameters, tail slots with small
  ``\mu_a`` amplify ``\hat{x}_a - x^{\mathrm{anc}}_a`` by ``1/\mu_a`` up to ``3.46`` in Euclidean
  ``\mathbb{R}^N`` ([limitations](@ref sliced-limitations)).

### Remaps during the run

Applying the default [`SlicedQuantileRemap`](@ref) after every 100 steps (``t = 5, 10, 15, 20``)
keeps phase-space coverage even throughout the simulation. At ``t = 0``, the initial lattice covers
``\lvert v \rvert \le 1.4`` only, explaining the 20 initial empty cells in the ``\lvert v \rvert \le 2.25``
statistics box:

| ``t`` | empty cells, no remap | rstd, no remap | empty cells, remaps | rstd, remaps |
|--:|--:|--:|--:|--:|
| 0 | 20 | 0.699 | 20 | 0.699 |
| 2.5 | 16 | 0.664 | 16 | 0.664 |
| 5 | 17 | 0.663 | 0 | 0.389 |
| 10 | 17 | 0.592 | 0 | 0.304 |
| 15 | 13 | 0.569 | 0 | 0.349 |
| 20 | 13 | 0.600 | 0 | 0.315 |
| 25 | 14 | 0.598 | 0 | 0.427 |

Averaged over snapshots with ``t \ge 5``, the mean relative standard deviation drops from ``0.587``
without remaps to ``0.365`` with remaps every 100 steps (`scripts/sliced/long_time_experiment.jl`).

```@example sliced-experiments
initial = electric_wave_markers()
plain = electric_wave_simulation(initial; record_every = 10)
remapped = electric_wave_simulation(initial; record_every = 10,
    remap_method = SlicedQuantileRemap(), remap_every = 100)
h_plain = cell_count_history(plain.snapshots, plain.times)
h_remap = cell_count_history(remapped.snapshots, remapped.times)
plot_cell_count_history([h_plain, h_remap]; labels = ["no remap", "remap every 100 steps"],
    remap_times = remapped.remap_times)
```

The animations compare both runs (colour and size: marker weight; bottom panel: empty cells and ten
times the relative standard deviation):

```@example sliced-experiments
animate_long_time_run("long-time-run.mp4", remapped, h_remap)
animate_long_time_run("long-time-run-no-remap.mp4", plain, h_plain)
nothing # hide
```

With a remap after every 100 steps:

```@raw html
<video src="./long-time-run.mp4" controls loop muted playsinline style="width:100%"></video>
```

Without remaps:

```@raw html
<video src="./long-time-run-no-remap.mp4" controls loop muted playsinline style="width:100%"></video>
```
