# [Hole filling](@id rd-holes)

```@meta
CurrentModule = ParticleRemapping.Redistribution
```

This page tests [`SplineRedistribution`](@ref) outside the 16-marker
[verification set-up](@ref rd-setup) on a marker ensemble containing an elliptic phase-space hole.
Even after scaling the relaxation step down proportionally to ``1/N`` so that all targets stay
inside the velocity box, the single-step forward Newton solve loses convergence onto the
identity-connected branch. Reproducibility scripts and tracked implementation issues are recorded
in [Verification: spline-projection redistribution](@ref rd-verification) and
[Known issues](@ref verification-known-issues).

## Single-step failure on a 244-marker elliptic hole

Consider the 244 markers of
[`hole_filling_problem`](@ref ParticleRemapping.Projection.hole_filling_problem) with `nL = 16`,
`hole_a = 0.9`, and `hole_b = 0.8` (a ``16 \times 16`` lattice on ``[0, 2\pi) \times [-4, 4]``
with an elliptic hole removed). To prevent the unscaled relaxation blow-up seen in
[Outside the verification set-up](@ref rd-experiments-failures), we set
`SplineRedistribution(; Vmax = 4.0, relax_step = 0.006 * 16 / 256)`. On a single step, `remap`
runs for about 44 s and returns without raising an error, leaving the diagnostics below:

| quantity | value |
|:--|:--|
| target error (scaled) | ``1.98 \cdot 10^{8}`` |
| contraction number | ``4.85 \cdot 10^{8}`` |
| Newton residual at the end point | ``3.96 \cdot 10^{8}`` |
| change of the total weight | ``1.8 \cdot 10^{-15}`` |
| change of the total momentum | ``0.165`` |
| change of the kinetic energy | ``3394`` (of ``2.933``) |

The spectral-norm contraction number ``4.85 \cdot 10^{8}`` places ``\theta^*`` many orders of
magnitude outside the contractive regime of [Proposition](@ref rd-linear-parameter-solver).
Consequently, Newton's method diverges and the returned state ``(\hat{x}, \hat{p})`` does not
solve the implicit midpoint equations: neither the targets nor total momentum conservation hold,
and only the KKT target weights preserve total mass. Because `remap` does not currently throw on
non-convergence, callers must inspect `res.info.target_error` and `res.info.residual` (tracked in
[Known issues](@ref verification-known-issues)).

The animation linearly interpolates across the four stages of this failed remap — input markers,
relaxed targets, unconverged symplectic step at old weights, and final gauge step — on the fixed
lattice window with the elliptic hole outlined:

```@example rd-holes
using ParticleRemapping, CairoMakie
set_theme!(remap_theme())
prob = hole_filling_problem(; nL = 16, hole_a = 0.9, hole_b = 0.8)
m3 = SplineRedistribution(;
    Vmax = 4.0, relax_step = 0.006 * 16 / 256)
r3 = remap(m3, prob.markers)
fr = interpolate_stages(remap_states(m3, prob.markers, r3); period = (0, 2π))
animate_stages("redistribution-hole.mp4", fr; period = (0, 2π), window = (0, 2π, -4, 4),
    decorate! = (ax, _) -> plot_hole_outline!(ax, prob.hole))
nothing # hide
```

```@raw html
<video src="./redistribution-hole.mp4" controls loop muted playsinline style="width:100%"></video>
```
