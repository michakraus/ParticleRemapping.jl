# [The verification set-up](@id rd-setup)

```@meta
CurrentModule = ParticleRemapping.Redistribution
```

The default parameters of [`SplineRedistribution`](@ref) are calibrated for the 16-marker
verification set-up [`redistribution_example`](@ref): in that regime every stage performs as
analysed in the theory pages, and one implicit midpoint step reaches the relaxed targets to
round-off. This page examines the 16-marker run in detail, compares implicit midpoint and
symplectic Euler across single steps and substeps, and demonstrates why the default unscaled
relaxation fails when the marker count increases. See [hole filling](@ref rd-holes) for a
larger-scale single-step caustic failure, and
[Verification: spline-projection redistribution](@ref rd-verification) together with
[Known issues](@ref verification-known-issues) for reproducibility scripts and tracked issue
entries.

## [The standard example in detail](@id rd-experiments-standard)

[`redistribution_example`](@ref) places ``4 \times 4`` markers at cell centres of a uniform
lattice on ``[0, 2\pi) \times [-2.4, 2.4]`` and clusters them with 60 leapfrog steps in a static
force field:

```@example rd-experiments
using ParticleRemapping, CairoMakie
set_theme!(remap_theme())
ex = redistribution_example()
mk = ex.markers
plot_remap(ex.initial, mk; period = (0, ex.Lx),
    titles = ("(a) lattice", "(b) after 60 leapfrog steps"))
```

The leapfrog push preserves the marker weights. Running [`SplineRedistribution`](@ref) with its
defaults produces:

```@example rd-experiments
method = SplineRedistribution()
res = remap(method, mk)
i = res.info
(cv_before = i.cv_before, cv_after = i.cv_after, min_weight = minimum(i.target_weights),
 contraction = only(i.contraction), newton_residual = only(i.residual),
 target_error = i.target_error)
```

De-clustering relaxation lowers the kernel-density coefficient of variation from ``0.2199`` to
``0.1939`` ([Positive spline projection](@ref rd-projection)). The KKT weights remain strictly
positive, spanning ``0.0198`` to ``0.1232`` (compared with ``0.0161`` to ``0.1318`` initially).
At the implicit midpoint stage point, the spectral-norm contraction number is ``2.266`` — above
the sufficient bound ``1`` of [Proposition](@ref rd-linear-parameter-solver) — yet the homotopy
Newton solve still converges onto the target branch to scaled distance ``9.87 \cdot 10^{-15}``.
Total weight and total momentum are conserved to round-off, while unconstrained kinetic energy
changes by ``0.1323`` out of ``1.0812``.

The animation from the [overview](@ref redistribution-overview) follows this default remap through
its relaxed targets, implicit midpoint pseudo-time flow, and gauge step:

```@raw html
<video src="./redistribution-stages.mp4" controls loop muted playsinline style="width:100%"></video>
```

## [Schemes and substeps](@id rd-experiments-schemes)

Comparing [`ImplicitMidpointStep`](@ref) and [`SymplecticEulerStep`](@ref) in one step and in
linearly interpolated substeps ([`redistribution_substeps`](@ref)) on the same 16 clustered
markers:

```@example rd-experiments
runs = ["midpoint, 1 step" => SplineRedistribution(),
    "midpoint, 3 substeps" => SplineRedistribution(; substeps = 3),
    "symplectic Euler, 1 step" => SplineRedistribution(; scheme = SymplecticEulerStep()),
    "symplectic Euler, 2 substeps" =>
        SplineRedistribution(; scheme = SymplecticEulerStep(), substeps = 2)]
[(run = name, target_error = r.info.target_error, contraction = r.info.contraction,
  momentum_change = conservation_report(mk, r.markers).momentum)
 for (name, r) in ((name, remap(m, mk)) for (name, m) in runs)]
```

| run | target error | contraction number of each step |
|:--|:--|:--|
| midpoint, 1 step | ``9.87 \cdot 10^{-15}`` | ``2.266`` |
| midpoint, 3 substeps | ``1.61 \cdot 10^{-15}`` | ``0.965``, ``0.755``, ``0.619`` |
| symplectic Euler, 1 step | ``0.184`` | ``1.391`` |
| symplectic Euler, 2 substeps | ``2.18 \cdot 10^{-15}`` | ``0.782``, ``0.690`` |

Every run conserves total momentum to round-off (at most ``1.1 \cdot 10^{-16}``). With a single
step of symplectic Euler, ``\lVert\tau \nabla_x \nabla_{\bar{p}} H_{\theta^*}\rVert_2 = 1.391 > 1``
and the homotopy lands on a spurious root (a caustic as in [Remark](@ref rd-coarse-basis)); two
substeps reduce both contraction numbers below ``1`` and hit the targets to round-off. Plotting
the stages of the single symplectic Euler step shows the resulting velocity offset after the gauge
step:

```@example rd-experiments
se = SplineRedistribution(; scheme = SymplecticEulerStep())
rse = remap(se, mk)
plot_stages(remap_states(se, mk, rse); targets = (rse.info.targets_x, rse.info.targets_v),
    period = (0, ex.Lx))
```

Panel (c) displays the symplectic Euler end point at the old weights, and panel (d) shows markers
stopping away from their target circles after the gauge step. The animation traces the single
symplectic Euler step in pseudo-time followed by the gauge step:

```@example rd-experiments
animate_stages("redistribution-setup-symplectic-euler.mp4", remap_frames(se, mk, rse);
    targets = (rse.info.targets_x, rse.info.targets_v), period = (0, ex.Lx))
nothing # hide
```

```@raw html
<video src="./redistribution-setup-symplectic-euler.mp4" controls loop muted playsinline style="width:100%"></video>
```

## [Outside the verification set-up](@id rd-experiments-failures)

### More markers: unscaled relaxation leaves the velocity box

Because [`declustering_relaxation`](@ref) sums pairwise repulsive forces over all ``N - 1`` other
markers without dividing by ``N``, the force amplitude grows linearly with marker density. Applying
the default step size ``0.006`` (calibrated for ``N = 16``) to ``N = 900`` markers with uniform
positions on ``[0, 2\pi)``, standard normal velocities, and equal weights displaces points by up to
``3.74`` over 10 steps and ejects ``309`` of the ``900`` targets outside the spline velocity box
``\lvert v \rvert \le 3.5``, up to ``\lvert\bar{v}\rvert = 6.16``:

```@example rd-experiments
using Random
rng = MersenneTwister(1)
x9, v9 = 2π .* rand(rng, 900), randn(rng, 900)
r9 = declustering_relaxation(x9, v9; Lx = method.Lx, σx = method.σx, σv = method.σv)
fig = plot_target_relaxation(r9.history; Lx = method.Lx)
hlines!(content(fig[1, 1]), [-method.Vmax, method.Vmax]; color = :gray25, linestyle = :dash)
fig
```

The dashed lines mark the clamped velocity boundary ``\pm V_{\max}``. Because all clamped velocity
B-splines vanish outside ``[-V_{\max}, V_{\max}]``, the domain hypothesis of
[Proposition](@ref rd-kkt-projection) fails and `remap(SplineRedistribution(), markers)` throws
`ArgumentError: matrix contains Infs or NaNs` inside [`kkt_spline_projection`](@ref).

The animation shows the 900 relaxed points crossing the velocity boundary step by step:

```@example rd-experiments
animate_target_relaxation("redistribution-setup-relaxation-900.mp4", r9.history;
    Lx = method.Lx)
nothing # hide
```

```@raw html
<video src="./redistribution-setup-relaxation-900.mp4" controls loop muted playsinline style="width:100%"></video>
```

## Summary

On the 16-marker verification set-up, every component of spline-projection redistribution works as
analysed: relaxation lowers clustering, the KKT projection produces positive weights conserving
discrete mass and momentum, and the canonical step reaches the targets in one implicit midpoint
step or two symplectic Euler substeps. The contraction bound is sufficient rather than necessary
(implicit midpoint converges at ``2.266``, whereas single-step symplectic Euler crosses a caustic
at ``1.391``). At larger ``N``, unscaled pairwise relaxation pushes targets out of ``\Omega_v``,
and single-step displacements across large ensembles exit the identity-connected branch
([Limitations](@ref redistribution-limitations)).
