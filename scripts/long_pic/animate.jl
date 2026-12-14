# Render single-method and multi-panel overview MP4 animations from HDF5 trajectories
# produced by `scripts/long_pic/simulate.jl`.
#
#     julia --startup-file=no --project=scripts scripts/long_pic/animate.jl \
#         --case two_stream [--tier A|B|all] [--trigger fixed|adaptive|both] \
#         [--runs-dir DIR] [--results-dir DIR] [--fps 12] \
#         [--mode projection|particles|both] [--methods csv] \
#         [--no-single] [--no-overview]

using CairoMakie
using CairoMakie: RGBf
using Printf

if !isdefined(@__MODULE__, :load_long_pic_hdf5)
    include(joinpath(@__DIR__, "io.jl"))
end

const NEGATIVE_CLIP_COLOR = RGBf(0.85, 0.22, 0.30)
const NEGATIVE_CLIP_EPS = -1e-10
const TRACE_FLOOR = 1e-16
const TRACE_CEIL = 1e12

const ALL_REALISTIC_CASES = (
    "two_stream", "bump_on_tail", "linear_landau", "nonlinear_landau")
const VALID_TIERS = ("A", "B")
const VALID_TRIGGERS = ("fixed", "adaptive")
const VALID_ANIMATE_MODES = ("projection", "particles", "both")
const DEFAULT_PIC_METHOD_ORDER = (
    "none", "gauge", "sliced", "projection", "projection_charge",
    "nonseparable", "nonseparable_charge", "grid_lumped", "grid_m4prime", "fe_projection",
    "moment_merge_split")
const TIER_B_ROW1_METHODS = ("none", "gauge", "sliced", "projection")
const TIER_B_ROW2_PIC_METHODS = ("grid_m4prime", "fe_projection", "moment_merge_split")
const REFERENCE_SOLVERS = ("spline_galerkin", "grid_arakawa")
const VALID_ANIMATE_METHODS = (
    DEFAULT_PIC_METHOD_ORDER..., "reference_spline_galerkin", "reference_grid_arakawa")

"""
    is_continuum_run(run) -> Bool

Return `true` when `run` is a continuum reference trajectory rather than a PIC run.
"""
function is_continuum_run(run)
    run.tier == "reference" || run.method in REFERENCE_SOLVERS
end

"""
    output_stem(run) -> String

Return the output filename stem for `run`: `"reference_<solver>"` for continuum runs and
`run.method` for PIC runs.
"""
function output_stem(run)
    is_continuum_run(run) ? "reference_$(run.method)" : String(run.method)
end

"""
    status_badge(run) -> String

Format a compact status badge for failed or timed-out runs, or `""` for successful runs.
"""
function status_badge(run)
    if run.status == "success"
        return ""
    elseif run.status == "timeout"
        return run.failed_at > 0 ? "[TIMEOUT @ step $(run.failed_at)]" : "[TIMEOUT]"
    else
        return run.failed_at > 0 ? "[FAILED @ step $(run.failed_at)]" : "[FAILED]"
    end
end

"""
    clamp_error_trace(vals; floor = TRACE_FLOOR, ceiling = TRACE_CEIL) -> Vector{Float64}

Map each finite value `v` to `clamp(abs(Float64(v)), floor, ceiling)` and each non-finite
value to `NaN` for safe `Float32`/`log10` plotting.
"""
function clamp_error_trace(vals::AbstractVector{<:Real};
        floor::Float64 = TRACE_FLOOR, ceiling::Float64 = TRACE_CEIL)
    out = Vector{Float64}(undef, length(vals))
    for i in eachindex(vals)
        v = Float64(vals[i])
        out[i] = isfinite(v) ? clamp(abs(v), floor, ceiling) : NaN
    end
    out
end

floor10(x::Real) = floor(log10(x))

"""
    log_ylimits(series_list; floor = TRACE_FLOOR, ceiling = TRACE_CEIL, fallback = (10.0^(floor10(TRACE_FLOOR) - 0.5), 1.0)) -> Tuple{Float64, Float64}

Compute positive `log10`-safe y-axis limits across `series_list` with 0.5 decades of lower
padding below the lowest finite value so floor-clamped traces sit clearly above the bottom
axis spine, and cap the data extent at `ceiling` (with 0.5 decades of upper padding) so
CairoMakie `Float32` transforms cannot overflow. Returns `fallback` when every entry across
all series is non-finite or non-positive.
"""
function log_ylimits(series_list; floor::Float64 = TRACE_FLOOR,
        ceiling::Float64 = TRACE_CEIL,
        fallback::Tuple{Float64, Float64} = (10.0^(floor10(TRACE_FLOOR) - 0.5), 1.0))
    has_finite = false
    ymin = Inf
    ymax = -Inf
    for s in series_list
        for raw in s
            v = Float64(raw)
            if isfinite(v) && v > 0.0
                has_finite = true
                if v < ymin
                    ymin = v
                end
                if v > ymax
                    ymax = v
                end
            end
        end
    end
    has_finite || return fallback
    lo_val = min(floor, ymin, ceiling)
    base_exp = floor10(lo_val)
    lo_exp = base_exp - 0.5
    hi_val = min(max(ymax, 10.0^(base_exp + 2.0)), ceiling)
    hi_exp = ceil(log10(hi_val)) + 0.5
    (10.0^lo_exp, 10.0^hi_exp)
end

function _format_pow10(e::Int)
    rich("10", superscript(replace(string(e), "-" => "−")))
end

function safe_ticks_log(lo::Float64, hi::Float64)
    e0 = ceil(Int, log10(lo))
    e1 = floor(Int, log10(hi))
    step_e = max(1, ceil(Int, (e1 - e0) / 5))
    exps = collect(e0:step_e:e1)
    isempty(exps) && (exps = [e0])
    (10.0 .^ exps, [_format_pow10(e) for e in exps])
end

"""
    frame_index_for_time(t_vec, t_target) -> Int

Return the last frame index in `t_vec` with `t_vec[idx] <= t_target + 1e-9`, clamped to
`1:length(t_vec)`, or `0` when `t_vec` is empty.
"""
function frame_index_for_time(t_vec::AbstractVector{<:Real}, t_target::Real)
    isempty(t_vec) && return 0
    idx = searchsortedlast(t_vec, Float64(t_target) + 1e-9)
    clamp(idx, 1, length(t_vec))
end

"""
    phase_space_slice(run, k::Int) -> Tuple{Vector{Float64}, Vector{Float64}, Matrix{Float64}}

Return `(xs, vs, F)` for frame `k` of `run`: cell-edge coordinates for PIC histograms,
periodic-wrapped `x` column for continuum grids, and a zero placeholder slice when `run`
has zero frames.
"""
function phase_space_slice(run, k::Int)
    nx_e, nv_e, nf = size(run.f)
    F = if nf == 0
        zeros(Float64, max(nx_e, 1), max(nv_e, 1))
    else
        idx = clamp(k, 1, nf)
        Float64.(run.f[:, :, idx])
    end
    if !is_continuum_run(run)
        xs = collect(range(0.0, run.L; length = size(F, 1) + 1))
        vs = collect(range(-run.V, run.V; length = size(F, 2) + 1))
        return xs, vs, F
    else
        x_base = isempty(run.x_eval) ?
                 collect(range(0.0, run.L; length = size(F, 1) + 1)[1:size(F, 1)]) :
                 run.x_eval
        v_base = isempty(run.v_eval) ?
                 collect(range(-run.V, run.V; length = size(F, 2))) : run.v_eval
        xs = vcat(x_base, run.L)
        Fp = vcat(F, F[1:1, :])
        return xs, v_base, Fp
    end
end

"""
    has_particle_data(run) -> Bool

Return `true` when `run` carries non-empty per-frame particle trajectories
`(particles_x, particles_v, particles_w)`.
"""
function has_particle_data(run)
    if hasproperty(run, :has_particles) && !Bool(run.has_particles)
        return false
    end
    hasproperty(run, :particles_x) && hasproperty(run, :particles_v) &&
        hasproperty(run, :particles_w) &&
        run.particles_x !== nothing && !isempty(run.particles_x) &&
        run.particles_v !== nothing && !isempty(run.particles_v) &&
        run.particles_w !== nothing && !isempty(run.particles_w)
end

"""
    particle_density_color(run, k::Int) -> Tuple{Vector{Float32}, Vector{Float32}, Vector{Float32}}

Extract finite `(x, v, f)` vectors for frame `k` of a PIC run with stored particle
trajectories, where `f_a = w_a * N / (2 * L * V)` shares phase-space density units `[0, fmax]`
with `f(x, v)`.
"""
function particle_density_color(run, k::Int)
    n_part, nf = size(run.particles_x)
    if n_part == 0 || nf == 0
        return (Float32[], Float32[], Float32[])
    end
    idx = clamp(k, 1, nf)
    n_active = 0
    @inbounds for a in 1:n_part
        if isfinite(run.particles_x[a, idx]) && isfinite(run.particles_v[a, idx]) &&
           isfinite(run.particles_w[a, idx])
            n_active += 1
        end
    end
    n_active == 0 && return (Float32[], Float32[], Float32[])
    scale = Float32(n_active) / Float32(2.0 * run.L * run.V)
    xs = Float32[]
    vs = Float32[]
    fs = Float32[]
    sizehint!(xs, n_active)
    sizehint!(vs, n_active)
    sizehint!(fs, n_active)
    @inbounds for a in 1:n_part
        xa = run.particles_x[a, idx]
        va = run.particles_v[a, idx]
        wa = run.particles_w[a, idx]
        fa = wa * scale
        if isfinite(xa) && isfinite(va) && isfinite(fa)
            push!(xs, xa)
            push!(vs, va)
            push!(fs, fa)
        end
    end
    (xs, vs, fs)
end

function _last_finite_point(t::AbstractVector{<:Real}, y::AbstractVector{<:Real})
    n = min(length(t), length(y))
    for i in n:-1:1
        if isfinite(t[i]) && isfinite(y[i])
            return (Float64(t[i]), Float64(y[i]))
        end
    end
    nothing
end

function compute_shared_fmax(runs)
    cont_runs = [r for r in runs if is_continuum_run(r) && size(r.f, 3) >= 1]
    pool = isempty(cont_runs) ? [r for r in runs if size(r.f, 3) >= 1] : cont_runs
    fmax = 0.0
    for r in pool
        frame1 = view(r.f, :, :, 1)
        for val in frame1
            fv = Float64(val)
            if isfinite(fv) && fv > fmax
                fmax = fv
            end
        end
    end
    fmax > 0.0 ? max(fmax, 1e-6) : 1.0
end

function _plot_safe_trace!(ax, t::AbstractVector{<:Real}, y::AbstractVector{<:Real};
        kwargs...)
    (isempty(t) || isempty(y)) && return nothing
    n = min(length(t), length(y))
    n_fin = count(i -> isfinite(t[i]) && isfinite(y[i]), 1:n)
    n_fin == 0 && return nothing
    if n_fin == 1
        idx = findfirst(i -> isfinite(t[i]) && isfinite(y[i]), 1:n)
        col = get(kwargs, :color, :steelblue)
        lbl = get(kwargs, :label, nothing)
        if lbl === nothing
            return scatter!(ax, [t[idx]], [y[idx]]; color = col, markersize = 7)
        else
            return scatter!(ax, [t[idx]], [y[idx]]; color = col, markersize = 7,
                label = lbl)
        end
    end
    lines!(ax, t[1:n], y[1:n]; kwargs...)
end

function _plot_safe_scatter!(ax, t::AbstractVector{<:Real}, y::AbstractVector{<:Real};
        kwargs...)
    (isempty(t) || isempty(y)) && return nothing
    n = min(length(t), length(y))
    mask = [isfinite(t[i]) && isfinite(y[i]) for i in 1:n]
    any(mask) || return nothing
    scatter!(ax, t[1:n][mask], y[1:n][mask]; kwargs...)
end

function _plot_safe_connected_markers!(ax, t::AbstractVector{<:Real},
        y::AbstractVector{<:Real}; line_kwargs = (;), marker_kwargs = (;))
    (isempty(t) || isempty(y)) && return nothing
    n = min(length(t), length(y))
    idx = [i for i in 1:n if isfinite(t[i]) && isfinite(y[i])]
    isempty(idx) && return nothing
    ts = t[idx]
    ys = y[idx]
    if length(idx) >= 2
        lines!(ax, ts, ys; line_kwargs...)
    end
    scatter!(ax, ts, ys; marker_kwargs...)
end

function _format_single_title(run, k::Int)
    tval = isempty(run.t) ? 0.0 : run.t[clamp(k, 1, length(run.t))]
    badge = status_badge(run)
    suffix = isempty(badge) ? "" : "   |   $badge"
    if is_continuum_run(run)
        return @sprintf("%s — %s   |   t = %.2f   |   %d×%d%s",
            run.label, run.case_title, tval, run.nx, run.nv, suffix)
    else
        n_so_far = count(rt -> rt <= tval + 1e-9, run.remap_times)
        return @sprintf("%s — %s   |   t = %.2f   |   N = %d   |   remaps = %d/%d%s",
            run.label, run.case_title, tval, run.N, n_so_far, run.n_remaps, suffix)
    end
end

function _populate_single_diagnostics!(gl, run, t_end::Float64, t_obs)
    rel_M = clamp_error_trace(run.rel_mass)
    rel_P = clamp_error_trace(run.rel_momentum)
    rel_E = clamp_error_trace(run.rel_energy)
    yl_mpe = log_ylimits((rel_M, rel_P, rel_E))

    symp_cum = clamp_error_trace(run.symp_cumulative)
    symp_open = clamp_error_trace(run.symp_open_loop)
    symp_closed = clamp_error_trace(run.symp_closed_loop)
    yl_symp = log_ylimits((symp_cum, symp_open, symp_closed))

    ax_mpe = Axis(gl[2, 1];
        xlabel = "t",
        ylabel = "Relative error",
        title = "Mass, Momentum, Energy",
        yscale = log10,
        limits = ((0.0, t_end), yl_mpe),
        yticks = safe_ticks_log(yl_mpe[1], yl_mpe[2]))
    if !isempty(run.remap_times)
        vlines!(ax_mpe, run.remap_times; color = (:gray50, 0.25), linewidth = 0.8)
    end
    p_m = _plot_safe_trace!(ax_mpe, run.t, rel_M;
        label = "Mass |ΔM / M₀|", color = :steelblue, linewidth = 2)
    p_p = _plot_safe_trace!(ax_mpe, run.t, rel_P;
        label = "Momentum |ΔP / P_scale|", color = :darkorange,
        linewidth = 2, linestyle = :dash)
    p_e = _plot_safe_trace!(ax_mpe, run.t, rel_E;
        label = "Energy |ΔE / E₀|", color = :crimson, linewidth = 2.2)
    vlines!(ax_mpe, t_obs; color = (:black, 0.65), linestyle = :dot, linewidth = 1.5)
    if any(!isnothing, (p_m, p_p, p_e))
        axislegend(ax_mpe; position = :rb, framevisible = true,
            backgroundcolor = (:white, 0.82), labelsize = 11)
    else
        text!(ax_mpe, 0.5 * t_end, sqrt(yl_mpe[1] * yl_mpe[2]);
            text = "No finite conservation frames", align = (:center, :center),
            color = :gray40, fontsize = 12)
    end

    ax_symp = Axis(gl[2, 2];
        xlabel = "t",
        ylabel = "Symplectic 2-form defect",
        title = "Symplecticity Diagnostic",
        yscale = log10,
        limits = ((0.0, t_end), yl_symp),
        yticks = safe_ticks_log(yl_symp[1], yl_symp[2]))
    hlines!(ax_symp, [TRACE_FLOOR];
        color = (:gray65, 0.55), linestyle = :dot, linewidth = 0.9)
    p_sc = _plot_safe_trace!(ax_symp, run.t, symp_cum;
        label = "Cumulative composite", color = :teal, linewidth = 2)
    p_so = _plot_safe_scatter!(ax_symp, run.remap_times, symp_open;
        label = "Open-loop (per remap)", color = (:white, 0.0),
        strokecolor = :darkorange, strokewidth = 1.8,
        marker = :circle, markersize = 9)
    p_scl = _plot_safe_scatter!(ax_symp, run.remap_times, symp_closed;
        label = "Closed-loop (per remap)", color = :purple,
        marker = :diamond, markersize = 6)
    vlines!(ax_symp, t_obs; color = (:black, 0.65), linestyle = :dot, linewidth = 1.5)
    if is_continuum_run(run)
        text!(ax_symp, 0.5 * t_end, sqrt(yl_symp[1] * yl_symp[2]);
            text = "Symplecticity: N/A (continuum solver)", align = (:center, :center),
            color = :gray40, fontsize = 12)
    elseif !any(!isnothing, (p_sc, p_so, p_scl))
        text!(ax_symp, 0.5 * t_end, sqrt(yl_symp[1] * yl_symp[2]);
            text = "No symplecticity defect data", align = (:center, :center),
            color = :gray40, fontsize = 12)
    else
        if isempty(run.remap_times)
            text!(ax_symp, 0.5 * t_end, sqrt(yl_symp[1] * yl_symp[2]);
                text = "No remap events (defect = 0, plotted at 10⁻¹⁶ floor)",
                align = (:center, :center), color = :gray40, fontsize = 11)
            axislegend(ax_symp; position = :rt, framevisible = true,
                backgroundcolor = (:white, 0.82), labelsize = 11)
        else
            axislegend(ax_symp; position = :rb, framevisible = true,
                backgroundcolor = (:white, 0.82), labelsize = 11)
        end
    end
    nothing
end

"""
    render_single_animation(run, outpath; fmax, fps = 12) -> String

Render a three-panel MP4 animation for a single PIC or continuum run:
- Top row: phase-space heatmap `f(x, v, t)` on `[NEGATIVE_CLIP_EPS, fmax]` (`:viridis` with
  crimson `lowclip`).
- Bottom-left: `log10` relative mass, momentum, and energy errors with remap ticks and a
  moving time cursor.
- Bottom-right: `log10` cumulative composite symplecticity defect and per-remap open-loop
  and closed-loop markers with a moving time cursor.
"""
function render_single_animation(run, outpath::AbstractString;
        fmax::Float64, fps::Int = 12)
    fps >= 1 || throw(ArgumentError("fps must be >= 1, got $fps"))
    mkpath(dirname(abspath(outpath)))

    nf = length(run.t)
    nframes_rec = max(1, nf)
    t_vals = nf == 0 ? [0.0] : run.t
    t_end = max(isempty(run.t) ? run.tfinal : run.t[end], 1e-6)

    xs_plot, vs_plot, _ = phase_space_slice(run, 1)
    frame_idx = Observable(1)
    f_obs = @lift(phase_space_slice(run, $frame_idx)[3])
    t_obs = @lift(t_vals[clamp($frame_idx, 1, length(t_vals))])
    title_obs = @lift(_format_single_title(run, $frame_idx))

    fig = Figure(size = (1160, 840), fontsize = 13)
    gl = fig[1, 1] = GridLayout()

    ax_ps = Axis(gl[1, 1:2];
        xlabel = "x",
        ylabel = "v",
        title = title_obs,
        limits = ((0.0, run.L), (-run.V, run.V)))
    hm = heatmap!(ax_ps, xs_plot, vs_plot, f_obs;
        colorrange = (NEGATIVE_CLIP_EPS, fmax),
        colormap = :viridis,
        lowclip = NEGATIVE_CLIP_COLOR)
    Colorbar(gl[1, 3], hm; label = "f(x, v)   [red: f < 0]")

    badge = status_badge(run)
    if !isempty(badge)
        badge_visible = @lift(nf == 0 || $frame_idx >= nf)
        text!(ax_ps, 0.98 * run.L, 0.88 * run.V;
            text = badge,
            align = (:right, :top),
            color = :crimson,
            font = :bold,
            fontsize = 14,
            visible = badge_visible)
    end

    _populate_single_diagnostics!(gl, run, t_end, t_obs)

    rowsize!(gl, 1, Relative(0.56))
    rowsize!(gl, 2, Relative(0.44))
    colsize!(gl, 1, Relative(0.46))
    colsize!(gl, 2, Relative(0.46))
    colgap!(gl, 18)
    rowgap!(gl, 16)

    record(fig, outpath, 1:nframes_rec; framerate = fps) do k
        frame_idx[] = k
    end
    String(outpath)
end

"""
    render_single_particle_animation(run, outpath; fmax, fps = 12) -> String

Render a three-panel MP4 animation for a single PIC run showing the actual PIC markers
`(x, v)` colored by phase-space density `f_a = w_a * N / (2 * L * V)` on the shared
`[NEGATIVE_CLIP_EPS, fmax]` `:viridis` scale (with crimson `lowclip` and dark purple
background matching `:viridis` zero), paired with conservation and symplecticity panels.
"""
function render_single_particle_animation(run, outpath::AbstractString;
        fmax::Float64, fps::Int = 12)
    fps >= 1 || throw(ArgumentError("fps must be >= 1, got $fps"))
    has_particle_data(run) || throw(ArgumentError(
        "render_single_particle_animation requires non-empty particle trajectories"))
    mkpath(dirname(abspath(outpath)))

    nf = length(run.t)
    nframes_rec = max(1, nf)
    t_vals = nf == 0 ? [0.0] : run.t
    t_end = max(isempty(run.t) ? run.tfinal : run.t[end], 1e-6)

    N_part = size(run.particles_x, 1)
    ms = clamp(220.0 / sqrt(max(N_part, 1)), 1.6, 5.5)
    bg_zero = Makie.to_colormap(:viridis)[1]

    frame_idx = Observable(1)
    pts_obs = @lift(particle_density_color(run, $frame_idx))
    px_obs = @lift($pts_obs[1])
    pv_obs = @lift($pts_obs[2])
    pf_obs = @lift($pts_obs[3])
    t_obs = @lift(t_vals[clamp($frame_idx, 1, length(t_vals))])
    title_obs = @lift(_format_single_title(run, $frame_idx) * "   |   particles")

    fig = Figure(size = (1160, 840), fontsize = 13)
    gl = fig[1, 1] = GridLayout()

    ax_ps = Axis(gl[1, 1:2];
        xlabel = "x",
        ylabel = "v",
        title = title_obs,
        backgroundcolor = bg_zero,
        limits = ((0.0, run.L), (-run.V, run.V)))
    sc = scatter!(ax_ps, px_obs, pv_obs;
        color = pf_obs,
        colorrange = (NEGATIVE_CLIP_EPS, fmax),
        colormap = :viridis,
        lowclip = NEGATIVE_CLIP_COLOR,
        markersize = ms,
        strokewidth = 0)
    Colorbar(gl[1, 3], sc; label = "fₐ = wₐ N / (2LV)   [red: fₐ < 0]")

    badge = status_badge(run)
    if !isempty(badge)
        badge_visible = @lift(nf == 0 || $frame_idx >= nf)
        text!(ax_ps, 0.98 * run.L, 0.88 * run.V;
            text = badge,
            align = (:right, :top),
            color = :crimson,
            font = :bold,
            fontsize = 14,
            visible = badge_visible)
    end

    _populate_single_diagnostics!(gl, run, t_end, t_obs)

    rowsize!(gl, 1, Relative(0.56))
    rowsize!(gl, 2, Relative(0.44))
    colsize!(gl, 1, Relative(0.46))
    colsize!(gl, 2, Relative(0.46))
    colgap!(gl, 18)
    rowgap!(gl, 16)

    record(fig, outpath, 1:nframes_rec; framerate = fps) do k
        frame_idx[] = k
    end
    String(outpath)
end

function _master_run_key(run)
    t_last = -Inf
    for v in run.t
        fv = Float64(v)
        if isfinite(fv) && fv > t_last
            t_last = fv
        end
    end
    (t_last, length(run.t))
end

function _select_master_run_index(runs::AbstractVector)
    argmax(i -> _master_run_key(runs[i]), eachindex(runs))
end

function _populate_overview_diag!(cell, run, rel_M, rel_P, rel_E, symp_open, symp_closed,
        symp_cum, t_end::Float64, yl_shared::Tuple{Float64, Float64}, yt_shared, t_obs,
        r::Int, nrows::Int, c::Int)
    ax_diag = Axis(cell[2, 1];
        xlabel = r == nrows ? "t" : "",
        ylabel = c == 1 ? "Error / defect" : "",
        yscale = log10,
        limits = ((0.0, t_end), yl_shared),
        yticks = yt_shared,
        xticklabelsvisible = (r == nrows),
        yticklabelsvisible = (c == 1))
    hlines!(ax_diag, [TRACE_FLOOR];
        color = (:gray65, 0.55), linestyle = :dot, linewidth = 0.9)
    if yl_shared[2] >= TRACE_CEIL
        hlines!(ax_diag, [TRACE_CEIL];
            color = (:gray65, 0.55), linestyle = :dot, linewidth = 0.9)
    end
    _plot_safe_trace!(ax_diag, run.t, rel_M; color = :steelblue, linewidth = 1.6)
    _plot_safe_trace!(ax_diag, run.t, rel_P;
        color = :darkorange, linewidth = 1.6, linestyle = :dashdot)
    _plot_safe_trace!(ax_diag, run.t, rel_E; color = :crimson, linewidth = 1.8)
    p_so = _plot_safe_connected_markers!(ax_diag, run.remap_times, symp_open;
        line_kwargs = (; color = :teal, linewidth = 1.4, linestyle = :dash),
        marker_kwargs = (; color = (:white, 0.0), strokecolor = :teal, strokewidth = 1.5,
            marker = :circle, markersize = 6.5))
    p_sc = _plot_safe_connected_markers!(ax_diag, run.remap_times, symp_closed;
        line_kwargs = (; color = :purple, linewidth = 1.3, linestyle = :dot),
        marker_kwargs = (; color = :purple, marker = :diamond, markersize = 5.0))
    p_fallback = nothing
    if !is_continuum_run(run) && !isempty(run.remap_times) &&
       p_so === nothing && p_sc === nothing
        p_fallback = _plot_safe_trace!(ax_diag, run.t, symp_cum;
            color = :teal, linewidth = 1.5, linestyle = :dash)
    end
    if run.status != "success"
        for (trace, col) in ((rel_M, :steelblue), (rel_P, :darkorange), (rel_E, :crimson))
            pt = _last_finite_point(run.t, trace)
            if pt !== nothing
                scatter!(ax_diag, [pt[1]], [pt[2]];
                    color = col, marker = :xcross, markersize = 8, strokewidth = 1.3)
            end
        end
        for (trace, col) in ((symp_open, :teal), (symp_closed, :purple))
            pt = _last_finite_point(run.remap_times, trace)
            if pt !== nothing
                scatter!(ax_diag, [pt[1]], [pt[2]];
                    color = col, marker = :xcross, markersize = 8, strokewidth = 1.3)
            end
        end
        if p_fallback !== nothing
            pt = _last_finite_point(run.t, symp_cum)
            if pt !== nothing
                scatter!(ax_diag, [pt[1]], [pt[2]];
                    color = :teal, marker = :xcross, markersize = 8, strokewidth = 1.3)
            end
        end
    end
    y_note = 10.0^(log10(yl_shared[1]) +
                   0.92 * (log10(yl_shared[2]) - log10(yl_shared[1])))
    if is_continuum_run(run)
        text!(ax_diag, 0.97 * t_end, y_note;
            text = "Symplecticity: N/A (continuum solver)",
            align = (:right, :top), color = :gray40, fontsize = 9.5)
    elseif isempty(run.remap_times)
        if !isempty(run.t)
            lines!(ax_diag, [run.t[1], run.t[end]], [TRACE_FLOOR, TRACE_FLOOR];
                color = :teal, linewidth = 1.5, linestyle = :dash)
        end
        text!(ax_diag, 0.97 * t_end, y_note;
            text = "No remaps (defect = 0)",
            align = (:right, :top), color = :gray40, fontsize = 9.5)
    elseif p_so === nothing && p_sc === nothing && p_fallback === nothing
        text!(ax_diag, 0.97 * t_end, y_note;
            text = "Symplecticity: N/A",
            align = (:right, :top), color = :gray40, fontsize = 9.5)
    end
    vlines!(ax_diag, t_obs; color = (:black, 0.6), linestyle = :dot, linewidth = 1.3)
    nothing
end

function _render_overview_grid(runs::AbstractVector, outpath::AbstractString;
        fmax::Float64, fps::Int = 12, use_particles::Bool = false,
        ncols::Union{Nothing, Int} = nothing)
    isempty(runs) && throw(ArgumentError("no runs available for overview animation"))
    fps >= 1 || throw(ArgumentError("fps must be >= 1, got $fps"))
    ncols !== nothing && ncols < 1 &&
        throw(ArgumentError("ncols must be >= 1, got $ncols"))
    mkpath(dirname(abspath(outpath)))

    n = length(runs)
    ncols = ncols === nothing ? (n <= 4 ? min(2, n) : (n <= 9 ? 3 : 4)) : ncols
    nrows = cld(n, ncols)

    # Master timeline: latest finite timestamp, tie-broken by frame count
    master_idx = _select_master_run_index(runs)
    master_run = runs[master_idx]
    t_master = isempty(master_run.t) ? [0.0] : master_run.t
    nframes = length(t_master)
    t_end = max(_master_run_key(master_run)[1], 1e-6)

    rel_Ms = [clamp_error_trace(r.rel_mass) for r in runs]
    rel_Ps = [clamp_error_trace(r.rel_momentum) for r in runs]
    rel_Es = [clamp_error_trace(r.rel_energy) for r in runs]
    symp_opens = [clamp_error_trace(r.symp_open_loop) for r in runs]
    symp_closeds = [clamp_error_trace(r.symp_closed_loop) for r in runs]
    symp_cums = [clamp_error_trace(r.symp_cumulative) for r in runs]
    has_per_remap = any(s -> any(isfinite, s), symp_opens) ||
                    any(s -> any(isfinite, s), symp_closeds)
    yl_series = has_per_remap ? vcat(rel_Ms, rel_Ps, rel_Es, symp_opens, symp_closeds) :
                vcat(rel_Ms, rel_Ps, rel_Es, symp_cums)
    yl_shared = log_ylimits(yl_series)
    yt_shared = safe_ticks_log(yl_shared[1], yl_shared[2])

    bg_zero = Makie.to_colormap(:viridis)[1]
    frame_idx = Observable(1)
    t_obs = @lift(t_master[$frame_idx])
    title_kind = use_particles ? "Particle Phase-Space Overview" :
                 "Method Comparison Overview"
    super_title = @lift(@sprintf("%s — %s   |   t = %.2f",
        master_run.case_title, title_kind, t_master[$frame_idx]))

    fig = Figure(size = (460 * ncols + 110, 400 * nrows + 110), fontsize = 12)
    Label(fig[0, 1:ncols], super_title; fontsize = 17, font = :bold)
    uses_cum_fallback = !has_per_remap && any(s -> any(isfinite, s), symp_cums)
    legend_elems = if uses_cum_fallback
        [LineElement(color = :steelblue, linewidth = 2),
            LineElement(color = :darkorange, linewidth = 2, linestyle = :dashdot),
            LineElement(color = :crimson, linewidth = 2),
            LineElement(color = :teal, linewidth = 2, linestyle = :dash)]
    else
        [LineElement(color = :steelblue, linewidth = 2),
            LineElement(color = :darkorange, linewidth = 2, linestyle = :dashdot),
            LineElement(color = :crimson, linewidth = 2),
            [LineElement(color = :teal, linewidth = 1.6, linestyle = :dash),
                MarkerElement(color = (:white, 0.0), strokecolor = :teal,
                    strokewidth = 1.5, marker = :circle, markersize = 7)],
            [LineElement(color = :purple, linewidth = 1.5, linestyle = :dot),
                MarkerElement(color = :purple, marker = :diamond, markersize = 6)]]
    end
    legend_labels = if uses_cum_fallback
        ["Mass |ΔM / M₀|", "Momentum |ΔP / P_scale|",
            "Energy |ΔE / E₀|", "Cumulative symplectic defect"]
    else
        ["Mass |ΔM / M₀|", "Momentum |ΔP / P_scale|",
            "Energy |ΔE / E₀|", "Open-loop symp. defect", "Closed-loop symp. defect"]
    end
    Legend(fig[1, 1:ncols], legend_elems, legend_labels;
        orientation = :horizontal, nbanks = ncols == 1 ? 2 : 1, framevisible = true,
        backgroundcolor = (:white, 0.9), tellheight = true)

    local hm_ref
    for (idx, run) in enumerate(runs)
        r = fld(idx - 1, ncols) + 1
        c = mod(idx - 1, ncols) + 1
        cell = fig[r + 1, c] = GridLayout()

        run_k_obs = @lift(frame_index_for_time(run.t, t_master[$frame_idx]))
        badge = status_badge(run)
        panel_title = isempty(badge) ? run.label : "$(run.label)  $badge"
        scatter_cell = use_particles && !is_continuum_run(run) && has_particle_data(run)

        ax_ps = if scatter_cell
            Axis(cell[1, 1];
                title = panel_title,
                ylabel = c == 1 ? "v" : "",
                backgroundcolor = bg_zero,
                limits = ((0.0, run.L), (-run.V, run.V)),
                xticklabelsvisible = false,
                yticklabelsvisible = (c == 1))
        else
            Axis(cell[1, 1];
                title = panel_title,
                ylabel = c == 1 ? "v" : "",
                limits = ((0.0, run.L), (-run.V, run.V)),
                xticklabelsvisible = false,
                yticklabelsvisible = (c == 1))
        end

        pl = if scatter_cell
            N_part = size(run.particles_x, 1)
            ms = clamp(140.0 / sqrt(max(N_part, 1)), 1.2, 3.8)
            pts_obs = @lift(particle_density_color(run, $run_k_obs))
            px_obs = @lift($pts_obs[1])
            pv_obs = @lift($pts_obs[2])
            pf_obs = @lift($pts_obs[3])
            scatter!(ax_ps, px_obs, pv_obs;
                color = pf_obs,
                colorrange = (NEGATIVE_CLIP_EPS, fmax),
                colormap = :viridis,
                lowclip = NEGATIVE_CLIP_COLOR,
                markersize = ms,
                strokewidth = 0)
        else
            xs_plot, vs_plot, _ = phase_space_slice(run, 1)
            f_obs = @lift(phase_space_slice(run, $run_k_obs)[3])
            heatmap!(ax_ps, xs_plot, vs_plot, f_obs;
                colorrange = (NEGATIVE_CLIP_EPS, fmax),
                colormap = :viridis,
                lowclip = NEGATIVE_CLIP_COLOR)
        end
        idx == 1 && (hm_ref = pl)

        if !isempty(badge)
            last_t = isempty(run.t) ? -Inf : run.t[end]
            held_obs = @lift(isempty(run.t) || t_master[$frame_idx] >= last_t - 1e-9)
            text!(ax_ps, 0.97 * run.L, 0.88 * run.V;
                text = badge,
                align = (:right, :top),
                color = :crimson,
                font = :bold,
                fontsize = 11,
                visible = held_obs)
        end

        _populate_overview_diag!(cell, run, rel_Ms[idx], rel_Ps[idx], rel_Es[idx],
            symp_opens[idx], symp_closeds[idx], symp_cums[idx], t_end, yl_shared,
            yt_shared, t_obs, r, nrows, c)

        rowsize!(cell, 1, Relative(0.62))
        rowsize!(cell, 2, Relative(0.38))
        rowgap!(cell, 6)
    end

    Colorbar(fig[2:(nrows + 1), ncols + 1], hm_ref; label = "f(x, v)   [red: f < 0]")
    colgap!(fig.layout, 20)
    rowgap!(fig.layout, 14)

    record(fig, outpath, 1:nframes; framerate = fps) do k
        frame_idx[] = k
    end
    String(outpath)
end

"""
    render_overview_animation(runs, outpath; fmax, fps = 12, ncols = nothing) -> String

Render a multi-panel overview MP4 comparing all loaded `runs` (remapping methods, `none`,
and continuum reference when present) via phase-space heatmaps. Selects the master timeline
from the run reaching the latest finite timestamp (breaking ties by frame count) and holds
the final frame with a failure/timeout annotation for runs that terminated early. Pass
`ncols` to override the automatic column count.
"""
function render_overview_animation(runs::AbstractVector, outpath::AbstractString;
        fmax::Float64, fps::Int = 12, ncols::Union{Nothing, Int} = nothing)
    _render_overview_grid(runs, outpath; fmax, fps, use_particles = false, ncols)
end

"""
    render_overview_particle_animation(runs, outpath; fmax, fps = 12, ncols = nothing) -> String

Render a multi-panel overview MP4 comparing all loaded `runs` where PIC runs with stored
particle trajectories render as density-colored particle scatter plots and continuum
reference runs (or runs without particle datasets) render as phase-space heatmaps. Pass
`ncols` to override the automatic column count.
"""
function render_overview_particle_animation(runs::AbstractVector, outpath::AbstractString;
        fmax::Float64, fps::Int = 12, ncols::Union{Nothing, Int} = nothing)
    _render_overview_grid(runs, outpath; fmax, fps, use_particles = true, ncols)
end

function _parse_animate_methods(raw::AbstractString)
    isempty(strip(raw)) &&
        throw(ArgumentError("--methods requires a non-empty comma-separated method list"))
    methods = String[]
    for part in split(raw, ",")
        token = String(strip(part))
        isempty(token) &&
            throw(ArgumentError("--methods contains an empty entry in \"$raw\""))
        token in VALID_ANIMATE_METHODS || throw(ArgumentError(
            "unknown method \"$token\" in --methods; valid methods are $VALID_ANIMATE_METHODS"))
        token in methods || push!(methods, token)
    end
    methods
end

"""
    parse_animate_args(args) -> NamedTuple

Validate and parse CLI options for `scripts/long_pic/animate.jl`. Throws `ArgumentError`
on unknown flags, missing values, invalid option names, empty paths, or non-positive `--fps`.
"""
function parse_animate_args(args)
    case_arg = "all"
    tier_arg = "A"
    trigger_arg = "fixed"
    runs_dir = joinpath(dirname(dirname(@__DIR__)), "runs", "long_pic")
    results_dir = joinpath(dirname(dirname(@__DIR__)), "results", "long_pic")
    fps = 12
    mode = "both"
    methods_override = nothing
    no_single = false
    no_overview = false

    nargs = length(args)
    i = 1
    while i <= nargs
        flag = String(args[i])
        if flag == "--no-single"
            no_single = true
            i += 1
            continue
        elseif flag == "--no-overview"
            no_overview = true
            i += 1
            continue
        elseif flag in ("--case", "--tier", "--trigger", "--runs-dir",
            "--results-dir", "--fps", "--mode", "--methods")
            i < nargs || throw(ArgumentError("$flag requires a value"))
            val = String(args[i + 1])
            if flag == "--case"
                case_arg = val
            elseif flag == "--tier"
                tier_arg = val
            elseif flag == "--trigger"
                trigger_arg = val
            elseif flag == "--runs-dir"
                isempty(strip(val)) &&
                    throw(ArgumentError("--runs-dir requires a non-empty directory path"))
                runs_dir = val
            elseif flag == "--results-dir"
                isempty(strip(val)) &&
                    throw(ArgumentError("--results-dir requires a non-empty directory path"))
                results_dir = val
            elseif flag == "--fps"
                parsed = tryparse(Int, val)
                (parsed !== nothing && parsed >= 1) || throw(ArgumentError(
                    "--fps requires an integer >= 1, got \"$val\""))
                fps = parsed
            elseif flag == "--mode"
                val in VALID_ANIMATE_MODES || throw(ArgumentError(
                    "--mode must be one of $VALID_ANIMATE_MODES, got \"$val\""))
                mode = val
            elseif flag == "--methods"
                methods_override = _parse_animate_methods(val)
            end
            i += 2
        else
            throw(ArgumentError("unknown CLI flag \"$flag\""))
        end
    end

    cases = if case_arg == "all"
        collect(ALL_REALISTIC_CASES)
    else
        case_arg in ALL_REALISTIC_CASES || throw(ArgumentError(
            "--case must be one of $ALL_REALISTIC_CASES or all, got \"$case_arg\""))
        [case_arg]
    end

    tiers = if tier_arg == "all"
        collect(VALID_TIERS)
    else
        tier_arg in VALID_TIERS || throw(ArgumentError(
            "--tier must be A, B, or all, got \"$tier_arg\""))
        [tier_arg]
    end

    triggers = if trigger_arg == "both"
        collect(VALID_TRIGGERS)
    else
        trigger_arg in VALID_TRIGGERS || throw(ArgumentError(
            "--trigger must be fixed, adaptive, or both, got \"$trigger_arg\""))
        [trigger_arg]
    end

    (; cases, tiers, triggers, runs_dir, results_dir, fps, mode,
        methods = methods_override, no_single, no_overview)
end

"""
    discover_runs(runs_dir, case_name, tier, trigger; methods = nothing) -> Vector{NamedTuple}

Load continuum reference HDF5 trajectories (`reference_<solver>.h5`) and PIC HDF5
trajectories (`<tier>_<trigger>/<method>.h5`) for `(case_name, tier, trigger)` in canonical
order. For Tier B with `methods === nothing`, returns row 1 (`none`, `gauge`, `sliced`,
`projection`) followed by row 2 (the preferred continuum reference, `grid_m4prime`,
`fe_projection`, `moment_merge_split`) for the 2-row by 4-column overview grid.
"""
function discover_runs(runs_dir::AbstractString, case_name::AbstractString,
        tier::AbstractString, trigger::AbstractString;
        methods::Union{Nothing, Vector{String}} = nothing)
    case_dir = joinpath(runs_dir, case_name)
    combo_dir = joinpath(case_dir, "$(tier)_$(trigger)")
    runs = NamedTuple[]

    if tier == "B" && methods === nothing
        if isdir(combo_dir)
            for key in TIER_B_ROW1_METHODS
                h5_path = joinpath(combo_dir, "$(key).h5")
                isfile(h5_path) && push!(runs, load_long_pic_hdf5(h5_path))
            end
        end
        for solver in REFERENCE_SOLVERS
            ref_path = joinpath(case_dir, "reference_$(solver).h5")
            if isfile(ref_path)
                push!(runs, load_long_pic_hdf5(ref_path))
                break
            end
        end
        if isdir(combo_dir)
            for key in TIER_B_ROW2_PIC_METHODS
                h5_path = joinpath(combo_dir, "$(key).h5")
                isfile(h5_path) && push!(runs, load_long_pic_hdf5(h5_path))
            end
        end
        return runs
    end

    # Continuum reference(s) first so ground truth anchors overview grids
    for solver in REFERENCE_SOLVERS
        ref_key = "reference_$(solver)"
        if methods !== nothing && !(ref_key in methods)
            continue
        end
        ref_path = joinpath(case_dir, "$(ref_key).h5")
        if isfile(ref_path)
            push!(runs, load_long_pic_hdf5(ref_path))
        end
    end

    if isdir(combo_dir)
        pic_keys = if methods === nothing
            present = String[]
            for m in DEFAULT_PIC_METHOD_ORDER
                isfile(joinpath(combo_dir, "$(m).h5")) && push!(present, m)
            end
            for entry in sort(readdir(combo_dir))
                endswith(entry, ".h5") || continue
                stem = entry[1:(end - 3)]
                stem in present || push!(present, stem)
            end
            present
        else
            [m for m in methods if !startswith(m, "reference_")]
        end

        for key in pic_keys
            h5_path = joinpath(combo_dir, "$(key).h5")
            isfile(h5_path) && push!(runs, load_long_pic_hdf5(h5_path))
        end
    end

    runs
end

"""
    run_animate_plan(opts; io = stdout) -> Vector{String}

Render all requested individual and overview animations described by `opts`, returning the
list of written MP4 file paths.
"""
function run_animate_plan(opts; io::IO = stdout)
    written = String[]
    found_any = false
    for case_name in opts.cases
        for tier in opts.tiers
            for trigger in opts.triggers
                runs = discover_runs(opts.runs_dir, case_name, tier, trigger;
                    methods = opts.methods)
                isempty(runs) && continue
                found_any = true

                out_dir = joinpath(opts.results_dir, case_name, "$(tier)_$(trigger)")
                mkpath(out_dir)
                fmax_global = compute_shared_fmax(runs)

                println(io,
                    @sprintf("[%s %s_%s] rendering %d runs (mode=%s, fmax=%.4g, fps=%d)",
                        case_name, tier, trigger, length(runs), opts.mode, fmax_global,
                        opts.fps))
                flush(io)

                want_projection = opts.mode in ("projection", "both")
                want_particles = opts.mode in ("particles", "both")
                overview_ncols = (tier == "B" && opts.methods === nothing &&
                                  length(runs) > 4) ? 4 : nothing

                if want_projection
                    if !opts.no_single
                        for r in runs
                            mp4_path = joinpath(out_dir, "$(output_stem(r)).mp4")
                            render_single_animation(r, mp4_path;
                                fmax = fmax_global, fps = opts.fps)
                            push!(written, mp4_path)
                            println(io, "  wrote $mp4_path")
                            flush(io)
                        end
                    end

                    if !opts.no_overview
                        ov_path = joinpath(out_dir, "overview.mp4")
                        render_overview_animation(runs, ov_path;
                            fmax = fmax_global, fps = opts.fps, ncols = overview_ncols)
                        push!(written, ov_path)
                        println(io, "  wrote $ov_path")
                        flush(io)
                    end
                end

                if want_particles
                    particle_runs = [r
                                     for r in runs
                                     if !is_continuum_run(r) && has_particle_data(r)]
                    if isempty(particle_runs)
                        println(io,
                            "  [skip] no particle datasets in $(case_name)/$(tier)_$(trigger); " *
                            "skipping particle animations")
                        flush(io)
                    else
                        if !opts.no_single
                            for r in particle_runs
                                mp4_path = joinpath(out_dir,
                                    "$(output_stem(r))_particles.mp4")
                                render_single_particle_animation(r, mp4_path;
                                    fmax = fmax_global, fps = opts.fps)
                                push!(written, mp4_path)
                                println(io, "  wrote $mp4_path")
                                flush(io)
                            end
                        end

                        if !opts.no_overview
                            ov_path = joinpath(out_dir, "overview_particles.mp4")
                            render_overview_particle_animation(runs, ov_path;
                                fmax = fmax_global, fps = opts.fps, ncols = overview_ncols)
                            push!(written, ov_path)
                            println(io, "  wrote $ov_path")
                            flush(io)
                        end
                    end
                end
            end
        end
    end
    found_any || throw(ArgumentError(
        "no HDF5 runs found under \"$(opts.runs_dir)\" for cases=$(opts.cases), " *
        "tiers=$(opts.tiers), triggers=$(opts.triggers)"))
    written
end

function main(args = ARGS; io::IO = stdout)
    opts = parse_animate_args(args)
    run_animate_plan(opts; io)
end

if abspath(PROGRAM_FILE) == @__FILE__
    main(ARGS)
end
