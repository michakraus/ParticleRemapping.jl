# The numbers of the runs with remaps of the standard experiments: the sections "Remaps during the
# run" of the pages "Numerical experiments" of the projection, the remapping and the sliced
# chapters.
#
#     julia --startup-file=no --project=scripts scripts/standard/standard_experiments.jl
#
# Runs the long run with a remap after every 100 steps for the projection maps with the positive
# density and for the other constructions of those sections. Prints the return code of each fit of
# the projection maps, and checks the outcomes of `HISTORY` that the projection page quotes, with
# the digits they are quoted with, a number quoted as a range within that range widened on each
# side by its width. The numbers of a single remap of the checkerboard and of the long run come
# from the benchmark of the standard test set, scripts/standard/benchmark.jl.

using ParticleRemapping
using Printf
using Test

short(e) = first(replace(e, "\n" => " "), 100)

# One unit of the last digit of the number `quoted`.
function quoted_unit(quoted::AbstractString)
    m = match(r"^-?(\d+)(?:\.(\d+))?(?:e(-?\d+))?$", quoted)
    decimals = m.captures[2] === nothing ? 0 : length(m.captures[2])
    exponent = m.captures[3] === nothing ? 0 : parse(Int, m.captures[3])
    10.0^(exponent - decimals)
end

# `x` agrees with the number `quoted` to the digits that `quoted` shows: within half a unit of its
# last digit. A range `lo–hi` holds `x` once it is widened on each side by its width, and by at
# least one unit of the last digit of `hi`.
function agrees(x, quoted::AbstractString)
    if occursin('–', quoted)
        lo, hi = split(quoted, '–')
        d = max(parse(Float64, hi) - parse(Float64, lo), quoted_unit(hi))
        return parse(Float64, lo) - d <= x <= parse(Float64, hi) + d
    end
    abs(x - parse(Float64, quoted)) <= 0.5 * quoted_unit(quoted) * (1 + 1e-9)
end

# The return code of a fit by its name, with "stationary" where the stationarity test ended it.
const stop = ParticleRemapping.Projection._fit_stop

# The remaps after every 100 steps with the positive density: the outcomes that the runs give. In
# each outcome, every fit lists the return codes and iterations that it ends on and the largest |v|
# after it (`nothing` where no page quotes it), followed by the time and the error of the remap that
# fails. The kick–drift run fails at t = 10 on Julia 1.13 and at t = 15 on Julia 1.14, through a
# zero or an underflowing target weight (GitHub issues #76 and #79; legacy K11 and K18).
const HISTORY = Dict(
    :projection => (
        (fits = (((("MAXITERS", 20),), "26.8–36.2"),), t_fail = 10.0,
            error = "DomainError with 0.0"),
        (
            fits = (((("MAXITERS", 20),), "26.8–36.2"),
                ((("MAXITERS", 20), ("SUCCESS", 1)), nothing)),
            t_fail = 15.0,
            error = "DomainError with NaN")),
    :nonseparable => (
        (fits = (((("MAXITERS", 5),), "31.44"), ((("MAXITERS", 5),), "2.6e303")),
        t_fail = 15.0, error = "DomainError with NaN"),))

# The record `h` of a run with remaps matches the outcome `o` of `HISTORY`.
function history_matches(h, o)
    length(h.log) == length(o.fits) + 1 || return false
    for (l, (codes, max_v)) in zip(h.log, o.fits)
        !l.failed && (l.stop, l.iterations) in codes &&
        (max_v === nothing || agrees(l.max_v, max_v)) || return false
    end
    last(h.log).failed && last(h.log).t == o.t_fail && h.error !== nothing &&
        startswith(h.error, o.error)
end

# A remap by `method` at the time `t` that records the return code and the iterations of its fit
# and the largest |v| after it, or the time of the remap that throws.
struct RecordedRemap{M} <: AbstractRemap
    method::M
    t::Float64
    log::Vector{Any}
end
function ParticleRemapping.remap(r::RecordedRemap, mk::Markers)
    res = try
        remap(r.method, mk)
    catch
        push!(r.log, (; r.t, failed = true))
        rethrow()
    end
    push!(r.log,
        (; r.t, failed = false, stop = stop(res.info.status), res.info.iterations,
            max_v = maximum(abs, res.markers.v)))
    res
end

# The long run with a remap by the projection map `key` after every 100 steps, with the positive
# density at the time of each remap, as `standard_remap_history` runs it; returns the record of
# the remaps and the error message.
function recorded_history(key; Nx = 30, Nv = 30, Δt = 0.05)
    log = Any[]
    method(t) = RecordedRemap(
        standard_method(key, :wave;
            density = (x, v) -> electric_wave_density(x, v; variant = :positive,
                steps = round(Int, t / Δt), Nx, Nv)),
        t, log)
    error = try
        electric_wave_simulation(electric_wave_markers(; Nx, Nv); steps = 500,
            record_every = 10, remap_method = method, remap_every = 100)
        nothing
    catch e
        sprint(showerror, e)
    end
    log, error
end

checked = Dict{Symbol, Any}()

println("== remaps after every 100 steps (mean rstd for t ≥ 5; empty cells at t = 0, 12.5, 25)")
for key in (:projection, :nonseparable)
    log, error = recorded_history(key)
    for l in log
        l.failed ? @printf("%-28s t = %4.1f: fails\n", "$key, positive", l.t) :
        @printf("%-28s t = %4.1f: fit %s after %d, max |v| after %.3g\n", "$key, positive",
            l.t, l.stop, l.iterations, l.max_v)
    end
    println(rpad("$key, positive", 28), "fails: ", short(something(error, "no error")))
    checked[Symbol(:history_, key)] = (; log, error)
end
for (key, variant) in ((:gauge, :represented), (:transport, :represented),
    (:transport, :positive), (:sliced, :represented))
    h = standard_remap_history(key; variant)
    if h.error === nothing
        @printf("%-28s %.3f → %.3f, empty %s\n", "$key, $variant", h.rstd_plain,
            h.rstd_remap, h.h_remap.empty[[1, 26, 51]])
    else
        println(rpad("$key, $variant", 28), "fails: ", short(h.error))
    end
end

@testset "the quoted outcomes of the remaps of the projection maps, positive density" begin
    for (key, outcomes) in HISTORY
        h = checked[Symbol(:history_, key)]
        @test any(o -> history_matches(h, o), outcomes)
    end
end
