using ParticleRemapping
using Test

# The names that the expression `ex` uses, outside the `using` statements and the docstrings.
function used_names!(names, ex)
    if ex isa Symbol
        push!(names, ex)
    elseif ex isa Expr
        ex.head in (:using, :import) && return names
        documented = ex.head === :macrocall && ex.args[1] == GlobalRef(Core, Symbol("@doc"))
        foreach(a -> used_names!(names, a), documented ? ex.args[4:end] : ex.args)
    end
    names
end

# `check_no_stale_explicit_imports` of test/quality/explicit_imports.jl passes an explicit import
# of a name that the package re-exports, as it re-exports every name of SlicedRedistribution, so
# this testset reads the imports of src/standard.jl itself.
@testset "every explicit import of src/standard.jl is used" begin
    src = joinpath(pkgdir(ParticleRemapping), "src")
    files = [joinpath(src, "standard.jl");
             joinpath.(src, "standard", readdir(joinpath(src, "standard")))]
    used = Set{Symbol}()
    foreach(f -> used_names!(used, Meta.parseall(read(f, String))), files)
    imported = Symbol[]
    for ex in Meta.parseall(read(joinpath(src, "standard.jl"), String)).args
        ex isa Expr && ex.head === :using && ex.args[1].head === :(:) || continue
        append!(imported, [a.args[end] for a in ex.args[1].args[2:end]])
    end
    @test :phase_cell_statistics in imported
    @test filter(!in(used), imported) == Symbol[]
end

@testset "densities of the standard experiments" begin
    @test checkerboard_density(0.5, 0.5) == 0.5
    @test checkerboard_density(-0.5, 0.5) == 0.0
    @test checkerboard_density(-0.5, 0.5; variant = :positive) == 0.25
    @test checkerboard_density(1.5, 0.5; variant = :positive) == 0.0
    @test_throws ArgumentError checkerboard_density(0.0, 0.0; variant = :uniform)
    # the density of the long run at t = 0 is f₀ of the lattice, normalised like the weights
    mk = electric_wave_markers()
    f = [electric_wave_density(x, v; steps = 0) for (x, v) in zip(mk.x, mk.v)]
    @test isapprox(f .* (2π / 30) .* (2.8 / 30), mk.w; rtol = 1e-12)
    # the inverse of the discrete steps: f is constant along the computed characteristics
    T = standard_wave_markers(; steps = 40)
    f0 = [electric_wave_density(x, v; steps = 0) for (x, v) in zip(mk.x, mk.v)]
    fT = [electric_wave_density(x, v; steps = 40) for (x, v) in zip(T.x, T.v)]
    @test isapprox(fT, f0; rtol = 1e-9)
    # the represented density vanishes beyond the lattice, the positive one does not
    @test electric_wave_density(0.0, 3.0; steps = 0) == 0
    @test electric_wave_density(0.0, 3.0; steps = 0, variant = :positive) > 0
end

# The distance of the positions `a` and `b` on the circle of length `L`.
circle_distance(a, b, L) = abs(periodic_wrap(a - b, L / 2))

# The markers `mk` and the result `r` of a remap on `[−L/2, L/2)` shifted by `s.shift` into
# `[0, L)`, as the method inside the `ShiftedRemap` `s` sees them.
shifted(s, mk::Markers) = Markers(mod.(mk.x .+ s.shift, s.L), mk.v, mk.w; m = mk.m)
shifted(s, r::RemapResult) = RemapResult(shifted(s, r.markers), r.info)

# The stages `outer` of a shifted remap are the stages `inner` of its method shifted back into
# `[−L/2, L/2)`: the same count and labels, the same velocities, weights and mass, each position
# within `8 eps L` of the inner one on the circle, every position in `[−L/2, L/2)`, and the first
# and the last stage at the markers `before` and `after` of the remap.
function shifted_stages_ok(s, outer, inner, before, after)
    tol = 8 * eps(Float64) * s.L
    near(a, b) = maximum(circle_distance.(a, b, s.L)) <= tol
    @test length(outer) == length(inner) > 2
    @test [st.label for st in outer] == [st.label for st in inner]
    @test all(st -> all(x -> -s.L / 2 <= x < s.L / 2, st.markers.x), outer)
    @test near(outer[1].markers.x, before.x)
    @test near(outer[end].markers.x, after.x)
    for (a, b) in zip(outer, inner)
        @test a.markers.v == b.markers.v && a.markers.w == b.markers.w
        @test a.markers.m == b.markers.m
        @test near(a.markers.x .+ s.shift, b.markers.x)
    end
end

@testset "the states of a shifted remap" begin
    case = wave_case(; N = 16, T = 5.0)
    for key in (:projection, :nonseparable, :spline)
        s = case_method(key, case)
        @test s isa ShiftedRemap && s.L == 2π && s.shift == s.L / 2
        result = remap(s, case.markers)
        @test all(x -> -s.L / 2 <= x < s.L / 2, result.markers.x)
        states = remap_states(s, case.markers, result)
        inner = remap_states(s.method, shifted(s, case.markers), shifted(s, result))
        shifted_stages_ok(s, states, inner, case.markers, result.markers)
        # the inner states lie on [0, L), so the shift back moves some of them
        @test any(st -> any(>=(π), st.markers.x), inner)
    end
    # a shift other than L/2, at which a shift by `-shift` in place of `+shift` gives other
    # states, on markers whose mass is not the mass 1.2 of the wave cases
    s = ShiftedRemap(case_method(:spline, case).method, 1.0, 2π)
    mk = Markers(case.markers.x, case.markers.v, case.markers.w; m = 2.5)
    result = remap(s, mk)
    @test result.markers.m == 2.5
    for (outer, inner) in (
        (remap_states(s, mk, result),
        remap_states(s.method, shifted(s, mk), shifted(s, result))),
        (remap_frames(s, mk, result; frames_per_stage = 3, hold = 1),
        remap_frames(s.method, shifted(s, mk), shifted(s, result);
            frames_per_stage = 3, hold = 1)))
        shifted_stages_ok(s, outer, inner, mk, result.markers)
        @test all(st -> st.markers.m == 2.5, outer)
    end
end

@testset "the frames of a shifted remap follow its method with the keywords passed on" begin
    case = wave_case(; N = 16, T = 5.0)
    for key in (:nonseparable, :spline)
        s = case_method(key, case)
        result = remap(s, case.markers)
        before, inside = shifted(s, case.markers), shifted(s, result)
        frames = remap_frames(s, case.markers, result; frames_per_stage = 3, hold = 1)
        inner = remap_frames(s.method, before, inside; frames_per_stage = 3, hold = 1)
        shifted_stages_ok(s, frames, inner, case.markers, result.markers)
        @test length(inner) != length(remap_frames(s.method, before, inside))
    end
end

@testset "a shifted remap leaves markers that are not its input to its method" begin
    case = wave_case(; N = 16, T = 5.0)
    other = wave_case(; N = 16, T = 5.0, seed = 1).markers
    @test other.x != case.markers.x
    # the projection's guard refuses them
    s = case_method(:projection, case)
    result = remap(s, case.markers)
    @test_throws r"^ArgumentError: the markers are not the input of the remap" remap_states(
        s, other, result)
    # the spline-projection redistribution has no guard and gives its states
    s = case_method(:spline, case)
    result = remap(s, case.markers)
    states = remap_states(s, other, result)
    @test length(states) ==
          length(remap_states(s.method, shifted(s, other), shifted(s, result)))
    @test maximum(circle_distance.(states[1].markers.x, other.x, s.L)) <=
          8 * eps(Float64) * s.L
end

@testset "standard remap history" begin
    h = standard_remap_history(:sliced)
    @test h.error === nothing
    @test h.remapped.remap_times ≈ [5, 10, 15, 20]
    # no cell is empty right after a remap; between remaps a few cells empty again
    after_remap = [findfirst(≈(t), h.h_remap.times) for t in h.remapped.remap_times]
    @test all(==(0), h.h_remap.empty[after_remap])
    @test maximum(h.h_remap.empty[h.h_remap.times .>= 5]) <= 3
    @test h.rstd_remap < 0.7 * h.rstd_plain
    # the method of each remap comes from standard_method, which refuses an unknown key
    @test_throws ArgumentError standard_method(:unknown, :checkerboard)
end
