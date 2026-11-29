# The failure map of the standard test set: the named thresholds by which a row of `run_case` or
# of `run_pic` fails, and the class of its failure.

"""
    FAILURE_LIMITS

The thresholds of the failure map ([`failure_reasons`](@ref)), each measured on the standard test
set (one remap per construction and case, Julia 1.13.4, one BLAS thread):

- `fit_ratio = 0.5`: a fit of the projection or of the non-separable stages fails when it ends
  with a return code other than `SUCCESS` (the one code of a converged solve) and `F/F0 > 0.5`.
  The projection ends with `MAXITERS` at `F/F0` from `0.006` to `0.389` on `W(144, ·)`, the
  non-separable stages from `0.021` to `0.563` on W, with `0.515` at `W(576, 25)` and `0.563` at
  `W(900, 25)` above the limit, `0.95` on `E(144)`, and `0.99` on `S2(576)` with
  `LINESEARCH_FAILED`.
- `conservation = 1e-10`: the largest relative change of a total weight or a total momentum that
  a construction keeps ([`FAILURE_KEEPS`](@ref)). The largest change measured is `8.4e-14` (the
  momentum of the projection on `S3(576)`), `7.1e-15` on W (the weight of the gauge rezoning on
  `W(576, 25)`); the spline-projection redistribution changes the momentum by `3.3e-3` to `1.3`
  at 144 markers where its Newton solve does not converge.
- `displacement = 1.0` and `kinetic_energy = 1e-2`: a remap of a case of family `:E` does harm
  when it moves a marker by more than one lattice spacing in `x` or in `v`, or changes the
  kinetic energy by more than `1 %`. The remaps that undo the mild deformation move markers by at
  most `0.39` spacing in `x` and `0.55` in `v` and change the kinetic energy by at most `1.2e-5`;
  the harmful ones move markers by `1.7` to `30` spacings or change the kinetic energy by
  `5.8 %` to `17.1 %`.
- `growth = 0.1` and `growth_floor = 0.05`: a run of the family P fails when its growth rate on
  the window of its family deviates by more than `10 %` from the rate of the run without remaps,
  where that run grows at a rate above `0.05`. `10 %` is three times the change of the rate of
  the lattice between 576 and 900 markers (`−3.3 %`) and below the change of every remap measured
  (`−167 %` to `−55 %` on P1, `−73 %` to `−32 %` on P2 at 10⁴ markers); the equal-weight sample of
  P1 does not grow (`−0.017`).
- `windows`: the fit windows of the rate, `(12.0, 25.0)` for `:P1` (where the run without remaps
  grows at `0.2593`, within `0.01 %` of VlasovMethods' two-stream rate `0.2592499317`) and
  `(5.0, 17.5)` for `:P2`.

Every comparison is strict: a value equal to its limit passes.
"""
const FAILURE_LIMITS = (fit_ratio = 0.5, conservation = 1e-10, displacement = 1.0,
    kinetic_energy = 1e-2, growth = 0.1, growth_floor = 0.05,
    windows = (P1 = (12.0, 25.0), P2 = (5.0, 17.5)))

"""
    FAILURE_KEEPS

The keys of the constructions and of the references that keep a total exactly, the
constructions as the table *Moved and kept quantities* of the comparison states: `weight`, the
total weight (every key of [`STANDARD_METHODS`](@ref) and [`REFERENCE_METHODS`](@ref) but the
transport, which keeps it only up to its quantile error), and `momentum`, the total momentum
(every key of `STANDARD_METHODS`, the transport with the identity map of
[`case_method`](@ref); the references do not keep it). The failure map judges the conservation of a
total only for these keys.
"""
const FAILURE_KEEPS = (
    weight = (
        :projection, :nonseparable, :spline, :gauge, :sliced, :grid_lumped, :grid_exact),
    momentum = (:projection, :nonseparable, :spline, :gauge, :transport, :sliced))

"""
    FAILURE_CLASSES

The classes of a failure, in the order of their priority: `:throws` (the remap throws),
`:nonfinite` (a non-finite result or field energy), `:outside` (a marker outside the box after a
remap), `:weight` and `:momentum` (a kept total changes), `:fit` (a fit or a homotopy ends before
its target), `:evenness` (the cell counts on the box are less even after the remap), `:harm`
(a remap of family `:E` moves markers or changes the kinetic energy) and `:growth` (a run of
family P grows at another rate). [`failure_class`](@ref) gives the first class of a row's
reasons, `:pass` when it has none.
"""
const FAILURE_CLASSES = (
    :throws, :nonfinite, :outside, :weight, :momentum, :fit, :evenness,
    :harm, :growth)

# What the construction of a row keeps, by its label; an unknown label keeps nothing.
function _failure_keeps(row)
    k = Symbol(row.label)
    (weight = k in FAILURE_KEEPS.weight, momentum = k in FAILURE_KEEPS.momentum)
end

_digits4(x) = string(round(x; sigdigits = 4))

# Half the least-squares slope of log W over the times t in [w[1], w[2]]; `nothing` when the
# history ends before the window does.
function _window_rate(t, W, w)
    t[end] >= w[2] || return nothing
    sel = findall(s -> w[1] <= s <= w[2], t)
    τ, y = t[sel], log.(W[sel])
    d = τ .- sum(τ) / length(τ)
    sum(d .* (y .- sum(y) / length(y))) / sum(abs2, d) / 2
end

"""
    failure_reasons(row, case::StandardCase; keeps) -> Vector{@NamedTuple{class::Symbol, detail::String}}

The reasons why `row`, a row of [`run_case`](@ref) or of [`run_pic`](@ref) on `case`, fails, in
the order of [`FAILURE_CLASSES`](@ref); empty when the row passes. Each reason holds its `class`
and a `detail` that names the measured value. With `L =` [`FAILURE_LIMITS`](@ref), a row of
`run_case` fails with

1. `:nonfinite` when the remap failed with the class `NonFiniteResult`, `:throws` (with the class
   of the exception as `detail`) for any other failure; a failed row has no other reason;
2. `:outside` when a marker lies outside the box after the remap, `after.outside.count > 0`;
3. `:weight` when `keeps.weight` and the relative change of the total weight exceeds
   `L.conservation`, `:momentum` likewise for the total momentum ([`case_conservation`](@ref));
4. `:fit` when the fit ends with a return code other than `"SUCCESS"` and
   `F/F0 > L.fit_ratio`, or when the homotopy of the gauge rezoning ends at `τ < 1`;
5. `:evenness` when the relative standard deviation `rstd` of the cell counts on the box
   ([`case_evenness`](@ref)) is larger after the remap than before;
6. `:harm`, for a case of family `:E` only, with `n = isqrt(row.N)`, when `max_dx > L.displacement ·
   case.L / n`, `max_dv > L.displacement · 2case.V / n` (a marker moves by more than one lattice
   spacing) or `|kinetic_energy_change| > L.kinetic_energy` ([`case_displacement`](@ref)).

A row of `run_pic` (a row with the field `remaps`) fails with `:nonfinite` for a failure of the
class `NonFiniteResult` or `NonFiniteField`, `:throws` for any other failure (with the class and
the step `failed_at` as `detail`), and no other reason after a failure; otherwise with `:outside`
when any remap leaves a marker outside the box (the markers after a push, `outside_push`, are not
judged), `:weight` and `:momentum` when any remap's [`case_conservation`](@ref) exceeds
`L.conservation` where `keeps` says so, and `:growth` when the run without remaps grows on the
window `w = L.windows[case.family]`, `γ_ref > L.growth_floor`, and
`|γ − γ_ref| / γ_ref > L.growth`, with `γ` and `γ_ref` half the least-squares slope of `log W` and
of `log W_reference` over the times in `w`.

`keeps = (; weight, momentum)` says which totals the construction keeps; by default those of
[`FAILURE_KEEPS`](@ref) for the key `Symbol(row.label)`, so that an unknown label (a method of
the caller, or `"none"`, the run without remaps) keeps nothing. Every comparison is strict, and a
comparison with `NaN` is false: such a value passes the rule it reaches.
"""
function failure_reasons(row, case::StandardCase; keeps = _failure_keeps(row))
    reasons = @NamedTuple{class::Symbol, detail::String}[]
    reason(class, detail) = push!(reasons, (; class, detail))
    L = FAILURE_LIMITS
    pic = hasproperty(row, :remaps)
    if row.status === :failure
        nonfinite = pic ? ("NonFiniteResult", "NonFiniteField") : ("NonFiniteResult",)
        detail = pic ? "$(row.error_class) at step $(row.failed_at)" :
                 string(row.error_class)
        reason(row.error_class in nonfinite ? :nonfinite : :throws, detail)
        return reasons
    end
    pic && return _pic_reasons!(reasons, row, case, keeps)
    out = row.after.outside
    out.count > 0 && reason(:outside,
        "$(out.count) markers outside the box, max |v| = $(_digits4(out.max_v))")
    c = row.conservation
    keeps.weight && c.weight > L.conservation &&
        reason(:weight, "the total weight changes by $(_digits4(c.weight))")
    keeps.momentum && c.momentum > L.conservation &&
        reason(:momentum, "the total momentum changes by $(_digits4(c.momentum))")
    s = row.solver
    if s.code isa AbstractString && s.code != "SUCCESS" && s.objective_ratio > L.fit_ratio
        reason(:fit, "$(s.code) with F/F0 = $(_digits4(s.objective_ratio))")
    elseif s.tau isa Real && s.tau < 1
        reason(:fit, "the homotopy ends at τ = $(_digits4(s.tau))")
    end
    b, a = row.before.evenness.rstd, row.after.evenness.rstd
    a > b && reason(:evenness, "rstd $(_digits4(b)) → $(_digits4(a))")
    if case.family === :E
        n = isqrt(row.N)
        d = row.displacement
        hx, hv = L.displacement * case.L / n, L.displacement * 2case.V / n
        harm = String[]
        d.max_dx > hx && push!(harm, "max |Δx| = $(_digits4(d.max_dx)) > $(_digits4(hx))")
        d.max_dv > hv && push!(harm, "max |Δv| = $(_digits4(d.max_dv)) > $(_digits4(hv))")
        abs(d.kinetic_energy_change) > L.kinetic_energy &&
            push!(harm, "kinetic energy change $(_digits4(d.kinetic_energy_change))")
        isempty(harm) || reason(:harm, join(harm, ", "))
    end
    reasons
end

function _pic_reasons!(reasons, row, case, keeps)
    L = FAILURE_LIMITS
    reason(class, detail) = push!(reasons, (; class, detail))
    counts = [r.outside.count for r in row.remaps]
    i = findfirst(>(0), counts)
    i === nothing || reason(:outside,
        "$(counts[i]) markers outside the box after the remap at step " *
        "$(row.remaps[i].step), at most $(maximum(counts))")
    for (total, keep) in ((:weight, keeps.weight), (:momentum, keeps.momentum))
        keep || continue
        changes = [getproperty(r.conservation, total) for r in row.remaps]
        any(>(L.conservation), changes) &&
            reason(total, "the total $total changes by up to $(_digits4(maximum(changes)))")
    end
    if row.W_reference !== nothing
        w = L.windows[case.family]
        dt = case.parameters.dt
        γ = _window_rate(row.t, row.W, w)
        γ_ref = _window_rate((0:(length(row.W_reference) - 1)) .* dt, row.W_reference, w)
        if γ !== nothing && γ_ref !== nothing && γ_ref > L.growth_floor &&
           abs(γ - γ_ref) / γ_ref > L.growth
            reason(:growth, "rate $(_digits4(γ)) against $(_digits4(γ_ref)) without remaps on $w")
        end
    end
    reasons
end

"""
    failure_class(row, case::StandardCase; keeps) -> Symbol

The class of the first of the [`failure_reasons`](@ref)`(row, case; keeps)`, a class of
[`FAILURE_CLASSES`](@ref), or `:pass` when the row has none.
"""
function failure_class(row, case::StandardCase; keeps = _failure_keeps(row))
    reasons = failure_reasons(row, case; keeps)
    isempty(reasons) ? :pass : first(reasons).class
end

export FAILURE_LIMITS, FAILURE_KEEPS, FAILURE_CLASSES, failure_reasons, failure_class
