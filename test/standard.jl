using ParticleRemapping
using Test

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
