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
