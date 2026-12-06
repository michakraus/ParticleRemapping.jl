# Common library

```@meta
CurrentModule = ParticleRemapping
```

```@docs
ParticleRemapping
```

The common layer holds what the four constructions share: the marker sets, the canonical
structure, the grids and bases, the remap interface and the plots of marker sets. The names of
each construction are on its own library page; `using ParticleRemapping` makes all of them
available.

## Markers

```@docs
Markers
spatial_dimension
momentum
velocity
canonical
from_canonical
gauge_step
total_weight
total_momentum
kinetic_energy
```

## Canonical structure

```@docs
pack
unpack
canonical_J
symplecticity_defect
fd_jacobian
presymplectic_matrix
pullback_residual
```

## Grids and bases

```@docs
PeriodicGrid
cellof
shape
shape_matrix
grid_moment
bspline3
dbspline3
UniformBasis
eachnonzero
basis_values
```

## The remap interface

```@docs
AbstractRemap
RemapResult
remap
conservation_report
```

## The states of a remap

Every construction gives the states of its remap, from the markers before it to the markers after
it, as a vector of [`RemapStage`](@ref): [`remap_states`](@ref) for a figure with one panel per
stage, and [`remap_frames`](@ref) for an animation.

```@docs
RemapStage
remap_states
remap_frames
interpolate_stages
```

## Plots

The plotting functions need a Makie backend, for example `using CairoMakie`, which loads the
extension `ParticleRemappingMakieExt`. Every figure and animation of the manual uses the style of
[`remap_theme`](@ref); the [figures and animations](@ref figures) page states its rules.

```@docs
remap_theme
plot_markers
plot_markers!
plot_remap
plot_stages
animate_stages
```

## SVG pictures of the steps

The overview page of each construction introduces its algorithm with SVG pictures, which need no
plotting package: one panel per step and JSON data for the Vue/SVG player.

```@docs
SVGFigure
svg_stage_panels
svg_player_json
svg_line
svg_rect
svg_text
svg_arrow
svg_category_colors
algorithm_svg
write_algorithm_player
```

## Standard experiments

The [standard experiments](@ref standard-experiments), which every construction runs.

```@docs
STANDARD_METHODS
standard_method
ShiftedRemap
checkerboard_density
electric_wave_density
standard_wave_markers
standard_remap_history
standard_frames
animate_standard
```

## The standard test set

The [standard test set](@ref standard-test-set): the cases, their measures, the reference and the
driver.

```@docs
StandardCase
STANDARD_LADDERS
wave_case
hole_case
lattice_case
stress_case
case_density
case_evenness
case_outside
case_representation
case_charge_noise
case_weights
case_conservation
case_displacement
case_reference
GridResample
M4PrimeGridResample
ConservativeFEProjection
REFERENCE_METHODS
case_method
run_case
```

## The downstream family P

The family P of the standard test set, Vlasov–Poisson runs of VlasovMethods' particle model with
a remap every `R` steps, of which `bump_on_tail_case`, `run_pic` and `run_long_pic` need
`using VlasovMethods`, which loads the extension `ParticleRemappingVlasovMethodsExt`.

```@docs
two_stream_case
bump_on_tail_case
landau_damping_case
MomentMergeSplit
PIC_METHODS
pic_method
run_pic
LONG_PIC_METHODS
long_pic_method
run_long_pic
```

## The failure map

The named thresholds by which a row of `run_case` or of `run_pic` fails, and the class of its
failure, which the benchmark script `scripts/standard/benchmark.jl` writes beside every row.

```@docs
FAILURE_LIMITS
FAILURE_KEEPS
FAILURE_CLASSES
failure_reasons
failure_class
```

## The examples of the projection chapter

The three marker sets of the projection chapter, each with its exact density: a mildly deformed
lattice, the clustered markers of the spline-projection redistribution, and `wave_example`, the
case `W(144, 5)` of the standard test set shifted onto the box `[0, 2π)` of the projection.

```@docs
lattice_example
clustered_example
wave_example
```
