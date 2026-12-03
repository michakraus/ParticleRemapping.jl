# Animations of the standard experiments.

function ParticleRemapping.animate_standard(
        path, case::StandardCase, method::AbstractRemap, result::RemapResult;
        run = nothing, kwargs...)
    frames = standard_frames(case, method, result; run)
    ParticleRemapping.animate_stages(
        path, frames; period = (-case.L / 2, case.L / 2), kwargs...)
end

function ParticleRemapping.animate_standard(path, h::NamedTuple; kwargs...)
    frames = standard_frames(h)
    m = maximum(f -> maximum(abs, f.markers.v), frames)
    vlim = m > 0 ? ceil(2 * m) / 2 : 1.0
    _animate_run(path, frames, h.h_remap, h.remapped.remap_times;
        framerate = 10, Lx = π, vlim, kwargs...)
end
