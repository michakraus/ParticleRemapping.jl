# [Figures and animations](@id figures)

```@meta
CurrentModule = ParticleRemapping
```

Every chapter of a construction presents its algorithm, its canonical remap, and its standard
experiments with the same set of views and one shared visual style. This page defines the visual
style conventions and inventories every static figure, interactive step widget, and animation across
the manual and companion LaTeX notes.

## The standard pictures of a remap

| id | picture | function |
|:--|:--|:--|
| S1 | the markers before and after the remap, side by side, with the target points where the construction has them | [`plot_remap`](@ref) |
| S2 | one panel for each stage of the remap: the markers before it, after each stage of the canonical map ``\psi`` at the old weights, and after the gauge step | [`plot_stages`](@ref) of [`remap_states`](@ref) |
| A1 | the animation of S2: the markers move through the stages | [`animate_stages`](@ref) of [`remap_frames`](@ref) |
| T1 | the changes of the conserved quantities, as a table | [`conservation_report`](@ref) |
| G1 | the steps of the algorithm on a small example: one SVG panel per step, with the overlays of the step (grids, slices, rays, targets, arrows) | `algorithm_svg(key).panels` ([`algorithm_svg`](@ref)) |
| G2 | the interactive Vue/SVG player (`AlgorithmPlayer`) through the steps of G1, fed from JSON | `algorithm_svg(key).player`, [`write_algorithm_player`](@ref) |
| X1 | the markers before and after the remap of each [standard experiment](@ref standard-experiments), and the cell counts of the run with repeated remaps | [`plot_remap`](@ref), `plot_cell_count_history` |
| X2 | the animations of the [standard experiments](@ref standard-experiments): the remap stages (preceded by the run on the long run) and the runs with repeated remaps | [`animate_standard`](@ref) of [`standard_frames`](@ref), `animate_long_time_run` |

Between two states, animations interpolate positions, canonical momenta ``p = m w v``, and weights
linearly ([`interpolate_stages`](@ref)), unless the construction defines its own canonical path
(such as a homotopy or Hamiltonian flow). A canonical stage at fixed weights therefore moves markers
along straight segments in ``(x, v)``, whereas a gauge step at fixed ``(x, p)`` moves each marker
along its hyperbola ``v \propto 1/w``.

## Style

[`remap_theme`](@ref) sets the fonts, the colourblind-safe Okabe–Ito / Wong palette
[Wong:2011](@cite), and Makie defaults; both the manual and the figure scripts activate it via
`set_theme!(remap_theme())`. Every figure and animation follows these conventions:

- **Markers in phase space** are coloured and sized by weight using the `viridis` colour map, with
  marker area proportional to weight and one shared colour range and size reference across all
  panels or frames of a figure. For 200 markers or more, the colour range and size reference span
  the 0.5 % to 99.5 % weight quantiles so extreme weights do not wash out the bulk; the colour
  scale is linear unless a figure specifies `colorscale = log10`. Any figure encoding another
  quantity (such as slice membership or quadrant of origin) states so in its caption.
- **Target points** are open circles in vermillion; **displacements** are thin grey segments;
  **outlines** of holes and regions are dark grey.
- **Curves and series** cycle through Wong's palette [Wong:2011](@cite) in order.
- **Fields** use `cividis` when non-negative (densities, counts, magnitudes) and `balance` with a
  symmetric colour range when signed.
- **Categories** (such as slices) cycle through Wong's palette [Wong:2011](@cite).
- **Panels** of multi-panel figures are titled "(a) …", "(b) …". Axis labels of mathematical
  quantities are LaTeX strings (``x``, ``v``); word labels are plain text.
- **Animations** are `.mp4` files at 20 frames per second, displaying the stage or continuation
  parameter in the title and holding the first and last frames briefly.

## Inventory

The picture kinds are: the standard pictures S1, S2, A1, T1, G1, G2, X1, and X2 above; C, a step of
the construction; W, a worked example in closed form; E, a numerical experiment; N, a solver and
its convergence; L, a long run with repeated remaps; and D, a demonstration of a structural fact.
A figure included in a companion LaTeX note is listed by its `\label`; an animation mentioned in a
note is marked *named*. The figure scripts `scripts/<construction>/make_figures.jl` write each note
figure to `results/<construction>/`.

**Coverage.** Every construction chapter has G1 and G2 (`AlgorithmPlayer`) on its overview page,
S1, S2, A1, and T1 on the canonical example of its overview page, and X1 on its *Numerical
experiments* page; each companion note includes S1 and S2. Kinds C, E, N, and D vary by chapter
according to the mechanism illustrated. Repeated-remap long runs (L) complete for gauge rezoning,
canonical transport, and sliced redistribution; Hamiltonian particle projection fails at its second
or third remap as out-of-box targets underflow, and spline-projection redistribution exceeds its
velocity box at 900 markers under default relaxation parameters (see
[Known issues](@ref verification-known-issues)).

Every standard experiment that completes within the manual build budget also carries an animation
on its *Numerical experiments* page (and `standard-long-run.mp4` on the
[standard experiments](@ref standard-experiments) page); cases that throw, together with the
144-marker spline-projection redistribution whose 40 pseudo-time Newton solves exceed the build
budget, omit the animation and explain why on their page.

### Foundations

| picture | kind | function | page | note | file | weight-coded |
|:--|:--|:--|:--|:--|:--|:--|
| sliced redistribution of 900 markers after 500 two-wave steps (quick start) | S1 | [`plot_remap`](@ref) | [home](index.md) | — | — | yes |
| clustering of 40 × 40 markers under a leapfrog push at ``t = 0, 10, 40`` (3-panel) | E | `plot_markers!` | [background](background.md) | — | — | yes |
| clustering of 40 × 40 markers under a leapfrog push, animated | E | [`animate_stages`](@ref) | [background](background.md) | — | `background-clustering.mp4` (manual only) | yes |

### Standard experiments

| picture | kind | function | page | note | file | weight-coded |
|:--|:--|:--|:--|:--|:--|:--|
| checkerboard and long run at ``T = 25`` (2-panel) | E | [`plot_remap`](@ref) | [standard experiments](@ref standard-experiments) | — | — | yes |
| the long run to ``T = 25`` without remaps | E | `animate_long_time_run` | [standard experiments](@ref standard-experiments) | — | `standard-long-run.mp4` (manual only) | yes |

### One example, every method

| picture | kind | function | page | note | file | weight-coded |
|:--|:--|:--|:--|:--|:--|:--|
| the markers of `wave_case(; N = 144, T = 5)` | E | [`plot_markers`](@ref) | [one example](@ref basic-example) | — | — | yes |
| before and after, for each construction | S1 | [`plot_remap`](@ref) | [one example](@ref basic-example) | — | — | yes |
| kick–drift projection, animated | A1 | [`animate_stages`](@ref) | [one example](@ref basic-projection) | — | `basic-projection.mp4` (manual only) | yes |
| non-separable stages, animated | A1 | [`animate_stages`](@ref) | [one example](@ref basic-nonseparable) | — | `basic-nonseparable.mp4` (manual only) | yes |
| spline-projection redistribution on 16 markers, animated | A1 | [`animate_stages`](@ref) | [one example](@ref basic-spline) | — | `basic-spline.mp4` (manual only) | yes |
| gauge rezoning, animated | A1 | [`animate_stages`](@ref) | [one example](@ref basic-gauge) | — | `basic-gauge.mp4` (manual only) | yes |
| canonical transport, animated | A1 | [`animate_stages`](@ref) | [one example](@ref basic-transport) | — | `basic-transport.mp4` (manual only) | yes |
| sliced redistribution, animated | A1 | [`animate_stages`](@ref) | [one example](@ref basic-sliced) | — | `basic-sliced.mp4` (manual only) | yes |

### Hamiltonian particle projection

| picture | kind | function | page | note | file | weight-coded |
|:--|:--|:--|:--|:--|:--|:--|
| algorithm steps on `wave_example()` (SVG panels and `AlgorithmPlayer`) | G1, G2 | [`algorithm_svg`](@ref), [`write_algorithm_player`](@ref) | [overview](@ref projection-index) | — | `algorithm-projection.json` (manual only) | yes |
| before and after, with targets | S1 | [`plot_remap`](@ref) | [overview](@ref projection-example) | `fig:standard-remap` | `projection-remap.pdf` | yes |
| before, kicks, drifts, gauge step | S2 | [`plot_stages`](@ref) | [overview](@ref projection-example) | `fig:standard-stages` | `projection-stages.pdf` | yes |
| animation with the stage parameters scaled from zero | A1 | [`animate_stages`](@ref) | [overview](@ref projection-example) | named | `projection-stages.mp4` | yes |
| conserved quantities | T1 | [`conservation_report`](@ref) | [overview](@ref projection-example) | text | — | — |
| clustered markers before and after, with targets | S1 | [`plot_remap`](@ref) | [clustered markers](@ref projection-clustered-example) | — | — | yes |
| clustered markers, animated | A1 | [`animate_stages`](@ref) | [clustered markers](@ref projection-clustered-example) | — | `projection-clustered.mp4` (manual only) | yes |
| markers, ``f_h`` and ``g_h`` | C | `plot_lumped_projection` | [construction](@ref projection-construction) | — | `projection-projection.pdf` | yes in (a); (b), (c) are fields |
| markers, targets and displacements | C | `plot_target_flow` | [construction](@ref projection-construction) | — | `projection-target-flow.pdf` | yes |
| the density-interpolation flow | C | [`animate_stages`](@ref) | [construction](@ref projection-construction) | named | `moser-targets.mp4` | yes |
| wave example with the lumped projection, ``g \propto f_h^{1/4}`` | C | [`plot_remap`](@ref) | [algorithm](@ref projection-algorithm) | — | — | yes |
| kick–drift stages on the wave example, charge-conserving | C | [`plot_stages`](@ref) | [algorithm](@ref projection-algorithm) | — | — | yes |
| non-separable stages on the wave example, charge-conserving | C | [`plot_stages`](@ref) | [non-separable stages](@ref projection-nonseparable) | — | — | yes |
| hole filling, ``x_h = \pi/2`` and ``x_h = \pi`` | E | `plot_hole_filling` | [hole filling](@ref projection-hole-filling) | `fig:hole-pi2`, `fig:hole-pi` | `projection-hole-pi2.pdf`, `projection-hole-pi.pdf` | yes |
| the charge correction | E | `plot_charge_correction` | [hole filling](@ref projection-hole-filling) | `fig:charge` | `projection-charge.pdf` | no: the colour marks the run |
| target flow near the hole, ``x_h = \pi`` | E | `plot_target_flow` | [hole filling](@ref projection-hole-filling) | — | — | yes |
| kick–drift stages near the hole, ``x_h = \pi/2`` | E | `plot_hole_stages` | [hole filling](@ref projection-hole-filling) | — | `projection-stages-kick-drift-pi2.pdf` | yes |
| non-separable stages near the hole, ``x_h = \pi`` | E | `plot_hole_stages` | [hole filling](@ref projection-hole-filling) | — | `projection-stages-non-separable-pi.pdf` | yes |
| the hole-filling remaps, animated | E | [`animate_stages`](@ref) | [hole filling](@ref projection-hole-filling) | named | `remap-kick-drift-pi2.mp4`, `remap-non-separable-pi.mp4` | yes |
| target weights after a push | E | `plot_dlra_weights` | [hole filling](@ref projection-push-test) | `fig:dlra` | `projection-dlra.pdf` | yes in (a), (b); (c) is a signed field, (d), (e) are series |
| the low-rank density along the push | E | `animate_dlra` | [hole filling](@ref projection-push-test) | named | `dlra.mp4` | no: the density is the point |
| a mean-field step and the image of a hole | D | `plot_mean_field_step` | [obstructions](@ref obstructions) | `fig:structure` | `projection-mean-field.pdf` | no: the markers carry no weights |
| a mean-field step and the moving hole, animated | D | `animate_mean_field_step` | [obstructions](@ref obstructions) | — | `mean-field-step.mp4` (manual only) | no: the markers carry no weights |
| the fold of the implicit weight | D | `plot_implicit_weight_fold` | library | `fig:structure` | `projection-fold.pdf` | — (a curve) |
| the coupling of ``+v`` and ``-v`` | D | `plot_pm_v_coupling` | [non-separable stages](@ref projection-nonseparable) | `fig:structure` | `projection-pm-v.pdf` | — (curves) |
| checkerboard and long run before and after (kick–drift and non-separable) | X1 | [`plot_remap`](@ref) | [experiments](@ref projection-experiments) | — | — | yes |
| checkerboard, kick–drift map, animated | E | [`animate_standard`](@ref) | [experiments](@ref projection-experiments) | — | `checkerboard-kick-drift.mp4` (manual only) | yes |
| checkerboard, non-separable map, animated | E | [`animate_standard`](@ref) | [experiments](@ref projection-experiments) | — | `checkerboard-non-separable.mp4` (manual only) | yes |
| long run, kick–drift map, animated | E | [`animate_standard`](@ref) | [experiments](@ref projection-experiments) | — | `long-run-kick-drift.mp4` (manual only) | yes |
| long run, non-separable map, animated | E | [`animate_standard`](@ref) | [experiments](@ref projection-experiments) | — | `long-run-non-separable.mp4` (manual only) | yes |

### Spline-projection redistribution

| picture | kind | function | page | note | file | weight-coded |
|:--|:--|:--|:--|:--|:--|:--|
| algorithm steps on the 16-marker example (SVG panels and `AlgorithmPlayer`) | G1, G2 | [`algorithm_svg`](@ref), [`write_algorithm_player`](@ref) | [overview](@ref redistribution-overview) | — | `algorithm-spline.json` (manual only) | yes |
| before and after, with the relaxed targets | S1 | [`plot_remap`](@ref) | [overview](@ref redistribution-overview) | Fig. 1 | `redistribution-remap.pdf` | yes |
| before, targets, step at the old weights, gauge step | S2 | [`plot_stages`](@ref) | [overview](@ref redistribution-overview) | Fig. 2 | `redistribution-stages.pdf` | yes |
| the step in pseudo-time, then the gauge step | A1 | [`animate_stages`](@ref) | [overview](@ref redistribution-overview) | named | `redistribution-stages.mp4` | yes |
| conserved quantities | T1 | [`conservation_report`](@ref) | [overview](@ref redistribution-overview) | properties table | — | — |
| the velocity–momentum fold | D | `plot_velocity_momentum_fold` | [obstructions](@ref velocity-momentum-fold) | Fig. 3 | `redistribution-fold.pdf` | — (curves) |
| ``L^2`` and KKT projections | C | `plot_spline_projections` | [projection](@ref rd-projection) | Fig. 4 | `redistribution-projections.pdf` | size; the colour shows the signed density |
| relaxation paths and clustering | C | `plot_target_relaxation` | [projection](@ref rd-projection) | Fig. 5 | `redistribution-relaxation.pdf` | no: the relaxation moves points without weights |
| the relaxation, animated | C | `animate_target_relaxation` | [projection](@ref rd-projection) | named | `redistribution-relaxation.mp4` | no: as above |
| Newton residuals | N | `plot_newton_convergence` | [solver](@ref rd-solver) | Fig. 6 | `redistribution-newton.pdf` | — (curves) |
| implicit-midpoint pseudo-time step and gauge step, animated | C | [`animate_stages`](@ref) | [solver](@ref rd-solver) | — | `redistribution-step.mp4` (manual only) | yes |
| closed-loop defect matrices | D | `plot_closed_loop_defect` | [closed loops](@ref rd-closed-loop) | Fig. 7 | `redistribution-closed-loop.pdf` | no: signed matrices |
| 900 relaxed targets leaving the velocity box | E | `plot_target_relaxation` | [verification set-up](@ref rd-setup) | Fig. 8 | `redistribution-relaxation-900.pdf` | no: points without weights |
| the lattice and the clustered set-up | E | [`plot_remap`](@ref) | [verification set-up](@ref rd-setup) | — | — | yes |
| the stages of a single symplectic Euler step | E | [`plot_stages`](@ref) | [verification set-up](@ref rd-setup) | — | — | yes |
| single symplectic Euler step on the verification set-up, animated | E | [`animate_stages`](@ref) | [verification set-up](@ref rd-setup) | — | `redistribution-setup-symplectic-euler.mp4` (manual only) | yes |
| 900 relaxed targets leaving the velocity box, animated | E | `animate_target_relaxation` | [verification set-up](@ref rd-setup) | — | `redistribution-setup-relaxation-900.mp4` (manual only) | no: points without weights |
| hole-filling remap on 244 markers (unconverged target miss), animated | E | [`animate_stages`](@ref) | [hole filling](@ref rd-holes) | — | `redistribution-hole.mp4` (manual only) | yes |
| long run on 16 and 144 markers before and after | X1 | [`plot_remap`](@ref) | [experiments](@ref rd-experiments) | — | — | yes |
| long run on 16 markers, animated | E | [`animate_standard`](@ref) | [experiments](@ref rd-experiments) | — | `long-run-spline-16.mp4` (manual only) | yes |

### Gauge rezoning and canonical transport

| picture | kind | function | page | note | file | weight-coded |
|:--|:--|:--|:--|:--|:--|:--|
| algorithm steps for gauge rezoning and canonical transport (SVG panels and `AlgorithmPlayer`) | G1, G2 | [`algorithm_svg`](@ref), [`write_algorithm_player`](@ref) | [overview](@ref remap-overview) | — | `algorithm-gauge.json`, `algorithm-transport.json` (manual only) | yes |
| gauge rezoning, before and after | S1 | [`plot_remap`](@ref) | [overview](@ref remap-overview) | `fig:gauge-remap` | `remapping-gauge-remap.pdf` | yes; no targets, since 6400 open circles would hide the markers |
| gauge rezoning, states along the homotopy | S2 | [`plot_stages`](@ref) | [overview](@ref remap-overview) | `fig:gauge-stages` | `remapping-gauge-stages.pdf` | yes |
| gauge rezoning, animation along the homotopy | A1 | [`animate_stages`](@ref) | [overview](@ref remap-overview) | named | `remapping-gauge-stages.mp4` | yes |
| gauge rezoning, conserved quantities | T1 | [`conservation_report`](@ref) | [overview](@ref remap-overview) | properties table | — | — |
| canonical transport, before and after | S1 | [`plot_remap`](@ref) | [overview](@ref remap-overview) | `fig:transport-remap` | `remapping-transport-remap.pdf` | yes |
| canonical transport, before, ``\psi`` at the old weights, matched | S2 | [`plot_stages`](@ref) | [overview](@ref remap-overview) | `fig:transport-stages` | `remapping-transport-stages.pdf` | yes |
| canonical transport, animation | A1 | [`animate_stages`](@ref) | [overview](@ref remap-overview) | named | `remapping-transport-stages.mp4` | yes |
| canonical transport, conserved quantities | T1 | [`conservation_report`](@ref) | [overview](@ref remap-overview) | properties table | — | — |
| one charge constraint and its fold | W | `plot_charge_example` | [gauge](@ref remap-charge-example) | `fig:ex1` | `remapping-ex1.pdf` | size; the colour identifies the marker across the panels |
| the fold, animated | W | `animate_charge_fold` | [gauge](@ref remap-charge-example) | named | `remapping-ex1-fold.mp4` | size; the colour identifies the marker |
| eight markers on two nodes | W | `plot_eight_marker_example` | [algorithm](@ref remap-eight-example) | `fig:ex2` | `remapping-ex2.pdf` | yes |
| eight markers, homotopy | W | `animate_eight_marker_homotopy` | [algorithm](@ref remap-eight-example) | named | `remapping-ex2-homotopy.mp4` | yes |
| pattern of the KKT matrix and its Schur complement | C | `plot_kkt_structure` | [gauge](@ref remap-gauge) | — | `remapping-kkt.pdf` | no: a matrix (field colour map) |
| gauge rezoning of 6400 markers, stretches and gaps | E | `plot_gauge_experiment` | [examples](@ref remap-gauge-example) | `fig:gauge` | `remapping-gauge.pdf` | yes in (a), (b); (c), (d) are distributions |
| the homotopy in cells 1 and 2 | E | [`animate_stages`](@ref) | [examples](@ref remap-gauge-example) | named | `remapping-gauge-homotopy.mp4` | yes |
| the cotangent lift and the matching, densities and residuals | W, E | `plot_lift_example` | [examples](@ref remap-transport-example) | `fig:ex3` | `remapping-ex3.pdf` | no: curves and counts per cell |
| the lift with the matching, animated | E | `animate_lift_matching` | [examples](@ref remap-transport-example) | named | `remapping-ex3-lift.mp4` | yes |
| five markers in one cell | W | `plot_matching_example` | [algorithm](@ref remap-five-example) | `fig:ex4` | `remapping-ex4.pdf` | size; the colour links quantile, velocity and weight of a marker |
| five markers, animated | W | `animate_matching_example` | [algorithm](@ref remap-five-example) | named | `remapping-ex4-matching.mp4` | size; the colour identifies the marker |
| gauge orbits | D | `plot_gauge_orbits` | [canonical structure](@ref kernel-gauge) | — | `remapping-gauge-orbits.pdf` | yes |
| the velocity–momentum sheet | D | `plot_velocity_momentum_sheet` | library | — | `remapping-sheet.pdf` | no: curves |
| checkerboard, long run, and repeated-remap cell counts (gauge and transport) | X1 | [`plot_remap`](@ref), `plot_cell_count_history` | [experiments](@ref remap-experiments) | — | — | yes in scatter panels; curves for counts |
| checkerboard, gauge rezoning, animated | E | [`animate_standard`](@ref) | [experiments](@ref remap-experiments) | — | `checkerboard-gauge.mp4` (manual only) | yes |
| checkerboard, transport (positive density), animated | E | [`animate_standard`](@ref) | [experiments](@ref remap-experiments) | — | `checkerboard-transport-positive.mp4` (manual only) | yes |
| checkerboard, transport (represented density), animated | E | [`animate_standard`](@ref) | [experiments](@ref remap-experiments) | — | `checkerboard-transport-represented.mp4` (manual only) | yes |
| long run, gauge rezoning, animated | E | [`animate_standard`](@ref) | [experiments](@ref remap-experiments) | — | `long-run-gauge.mp4` (manual only) | yes |
| long run, transport (positive density), animated | E | [`animate_standard`](@ref) | [experiments](@ref remap-experiments) | — | `long-run-transport-positive.mp4` (manual only) | yes |
| long run, transport (represented density), animated | E | [`animate_standard`](@ref) | [experiments](@ref remap-experiments) | — | `long-run-transport-represented.mp4` (manual only) | yes |
| repeated remaps, gauge rezoning, animated | L | [`animate_standard`](@ref) | [experiments](@ref remap-experiments) | — | `remap-history-gauge.mp4` (manual only) | yes |
| repeated remaps, transport (positive density), animated | L | [`animate_standard`](@ref) | [experiments](@ref remap-experiments) | — | `remap-history-transport-positive.mp4` (manual only) | yes |
| repeated remaps, transport (represented density), animated | L | [`animate_standard`](@ref) | [experiments](@ref remap-experiments) | — | `remap-history-transport-represented.mp4` (manual only) | yes |

### Sliced redistribution

| picture | kind | function | page | note | file | weight-coded |
|:--|:--|:--|:--|:--|:--|:--|
| algorithm steps on the 40-marker example (SVG panels and `AlgorithmPlayer`) | G1, G2 | [`algorithm_svg`](@ref), [`write_algorithm_player`](@ref) | [overview](@ref sliced-overview) | — | `algorithm-sliced.json` (manual only) | yes |
| before and after | S1 | [`plot_remap`](@ref) | [overview](@ref sliced-overview) | `fig:standard-remap` | `sliced-remap.pdf` | yes |
| before, ``\Psi_q``, ``\Psi_p``, ``T_\mu``, gauge step | S2 | [`plot_stages`](@ref) | [overview](@ref sliced-overview) | `fig:standard-stages` | `sliced-stages.pdf` | yes |
| animation along the canonical path | A1 | [`animate_stages`](@ref) | [overview](@ref sliced-overview) | named | `sliced-stages.mp4` | yes |
| conserved quantities | T1 | [`conservation_report`](@ref) | [overview](@ref sliced-overview) | text | — | — |
| the stages coloured by slice | C | `plot_sliced_stages` | [algorithm](@ref sliced-algorithm) | `fig:stages` | `sliced-slices.pdf` | partly: the lift panels colour by slice, which is their point |
| the stages coloured by slice, animated | C | `animate_sliced_stages` | [algorithm](@ref sliced-algorithm) | named | `sliced-slices.mp4` | no: the slices are the point |
| the checkerboard | E | `plot_checkerboard_filling` | [hole filling](@ref sliced-holes) | `fig:checkerboard` | `checkerboard.pdf` | no: equal weights; the colour shows the quadrant of origin |
| a remap in the long run, markers and cell counts | E | `plot_wave_remap` | [long-time run](@ref sliced-long-time-page) | `fig:wave-remap` | `wave-remap.pdf` | yes; the counts are a field |
| empty cells and spread of the counts over time | L | `plot_cell_count_history` | [long-time run](@ref sliced-long-time-page) | `fig:history` | `cell-count-history.pdf` | — (curves) |
| the long runs with and without remaps | L | `animate_long_time_run` | [long-time run](@ref sliced-long-time-page) | named | `long-time-run.mp4`, `long-time-run-no-remap.mp4` | yes |
| per-axis lifts on a hole between the axes | D | table of an `@example` | [hole filling](@ref sliced-hole-between-axes) | numbers | — | — |
| checkerboard, long run, and repeated-remap cell counts | X1 | [`plot_remap`](@ref), `plot_cell_count_history` | [experiments](@ref sliced-experiments) | — | — | yes in scatter panels; curves for counts |
| checkerboard, sliced remap, animated | E | [`animate_standard`](@ref) | [experiments](@ref sliced-experiments) | — | `checkerboard-sliced.mp4` (manual only) | yes |
| long run, sliced remap, animated | E | [`animate_standard`](@ref) | [experiments](@ref sliced-experiments) | — | `long-run-sliced.mp4` (manual only) | yes |
| repeated remaps, sliced remap, animated | L | [`animate_standard`](@ref) | [experiments](@ref sliced-experiments) | — | `remap-history-sliced.mp4` (manual only) | yes |
| suite 1: factorisation on ``(x, v, w)``, animated | D | [`animate_stages`](@ref) | [structural suites](@ref sliced-factorisation-suite) | — | `sliced-suite-1.mp4` (manual only) | yes |
| suite 2: pseudo-time flow with recoil, animated | D | [`animate_stages`](@ref) | [structural suites](@ref sliced-flow-suite) | — | `sliced-suite-2.mp4` (manual only) | yes |
| suite 3: autonomous map in 1D, animated | D | [`animate_stages`](@ref) | [structural suites](@ref sliced-autonomous-suite) | — | `sliced-suite-3.mp4` (manual only) | yes |
| suite 4: composition with a free-flow step, animated | D | [`animate_stages`](@ref) | [structural suites](@ref sliced-composition-suite) | — | `sliced-suite-4.mp4` (manual only) | yes |
| single remap after the long run, coloured by slice, animated | E | `animate_sliced_stages` | [long-time run](@ref sliced-long-time) | — | `long-time-remap.mp4` (manual only) | no: the slices are the point |
| sliced lifts on the checkerboard, animated | E | [`animate_stages`](@ref) | [hole filling](@ref sliced-checkerboard) | — | `sliced-checkerboard-lifts.mp4` (manual only) | no: equal weights |
| per-axis remap on a 2D-2V hole between the axes, animated | D | [`animate_stages`](@ref) | [hole filling](@ref sliced-hole-between-axes) | — | `sliced-hole-between-axes.mp4` (manual only) | yes |
| rotated-frame quantile lift probe, animated | D | [`animate_stages`](@ref) | [constructions that fail](@ref sliced-failure-marginal) | — | `sliced-rotated-frame-lift.mp4` (manual only) | yes |
| reweighting the lifted checkerboard at fixed momenta, animated | D | [`animate_stages`](@ref) | [constructions that fail](@ref sliced-failure-reweighting) | — | `sliced-reweighting-control.mp4` (manual only) | yes |
