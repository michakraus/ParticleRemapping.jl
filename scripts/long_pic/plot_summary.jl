# Render individual static diagnostic figures, four overview comparison figures, and
# cross-trigger comparison figures (PNG + PDF) from HDF5 trajectories produced by
# `scripts/long_pic/simulate.jl`.
#
#     julia --startup-file=no --project=scripts scripts/long_pic/plot_summary.jl \
#         --case two_stream [--tier A|B|all] [--trigger fixed|adaptive|both] \
#         [--runs-dir DIR] [--results-dir DIR] [--methods csv] \
#         [--no-individual] [--no-overview] [--no-trigger-comparison]

using CairoMakie
using CairoMakie: RGBf
using LinearAlgebra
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
const DEFAULT_PIC_METHOD_ORDER = (
    "none", "gauge", "sliced", "projection", "projection_charge",
    "nonseparable", "nonseparable_charge", "grid_lumped", "grid_m4prime", "fe_projection",
    "moment_merge_split")
const TIER_B_PIC_METHOD_ORDER = (
    "none", "gauge", "sliced", "projection", "grid_m4prime", "fe_projection",
    "moment_merge_split")
const REFERENCE_SOLVERS = ("spline_galerkin", "grid_arakawa")
const VALID_PLOT_METHODS = (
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

"""
    clamp_positive_trace(vals; floor = TRACE_FLOOR) -> Vector{Float64}

Map each finite value `v` to `max(Float64(v), floor)` and each non-finite value to `NaN`
for safe `log10` plotting of positive quantities such as electric field energy.
"""
function clamp_positive_trace(vals::AbstractVector{<:Real}; floor::Float64 = TRACE_FLOOR)
    out = Vector{Float64}(undef, length(vals))
    for i in eachindex(vals)
        v = Float64(vals[i])
        out[i] = isfinite(v) ? max(v, floor) : NaN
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
all series is non-finite or non-positive. Pass `floor = nothing` to let the lower limit
track the minimum positive data value (down to `TRACE_FLOOR`).
"""
function log_ylimits(series_list;
        floor::Union{Nothing, Float64} = TRACE_FLOOR,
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
    lo_val = min(floor === nothing ? max(ymin, TRACE_FLOOR) : min(floor, ymin), ceiling)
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

function _linear_ylimits(series_list; fallback::Tuple{Float64, Float64} = (0.0, 1.0),
        nonneg::Bool = false)
    has_finite = false
    ymin = Inf
    ymax = -Inf
    for s in series_list
        for raw in s
            v = Float64(raw)
            if isfinite(v)
                has_finite = true
                ymin = min(ymin, v)
                ymax = max(ymax, v)
            end
        end
    end
    has_finite || return fallback
    span = ymax - ymin
    pad = span > 0.0 ? 0.08 * span : max(0.1 * abs(ymax), 0.5)
    lo = nonneg ? max(0.0, ymin - pad) : ymin - pad
    hi = ymax + pad
    lo < hi ? (lo, hi) : (lo, lo + 1.0)
end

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

"""
    compute_recurrence_time(ref_run) -> Float64

Compute the discrete grid recurrence time `T_rec = 2π / (k_wave * dv_ref)` strictly from a
continuum reference run's `v_eval` spacing. Returns `NaN` if `ref_run` is `nothing`, not a
continuum run, or has invalid `k_wave` / `v_eval`.
"""
function compute_recurrence_time(ref_run)
    (ref_run === nothing || !is_continuum_run(ref_run)) && return NaN
    length(ref_run.v_eval) > 1 || return NaN
    dv_ref = abs(Float64(ref_run.v_eval[2]) - Float64(ref_run.v_eval[1]))
    k_wave = Float64(ref_run.k_wave)
    (isfinite(dv_ref) && dv_ref > 0.0 && isfinite(k_wave) && k_wave > 0.0) || return NaN
    2.0 * Float64(pi) / (k_wave * dv_ref)
end

function _periodic_linear_interp(x_src::AbstractVector{<:Real},
        y_src::AbstractVector{<:Real}, x_dst::AbstractVector{<:Real}, L::Float64)
    ns = length(x_src)
    out = Vector{Float64}(undef, length(x_dst))
    for (j, xq_raw) in enumerate(x_dst)
        xq = mod(Float64(xq_raw), L)
        i0 = searchsortedlast(x_src, xq)
        if i0 <= 0
            x_left = Float64(x_src[ns]) - L
            x_right = Float64(x_src[1])
            y_left = Float64(y_src[ns])
            y_right = Float64(y_src[1])
        elseif i0 >= ns
            x_left = Float64(x_src[ns])
            x_right = Float64(x_src[1]) + L
            y_left = Float64(y_src[ns])
            y_right = Float64(y_src[1])
        else
            x_left = Float64(x_src[i0])
            x_right = Float64(x_src[i0 + 1])
            y_left = Float64(y_src[i0])
            y_right = Float64(y_src[i0 + 1])
        end
        denom = x_right - x_left
        alpha = denom > 0.0 ? (xq - x_left) / denom : 0.0
        out[j] = (1.0 - alpha) * y_left + alpha * y_right
    end
    out
end

"""
    compute_field_l2_error(run, ref_run; floor = TRACE_FLOOR) -> Tuple{Vector{Float64}, Vector{Float64}}

Compute the relative `L²` electric-field error `‖E(t) - E_ref(t)‖₂ / ‖E_ref(t)‖₂` against
`ref_run` on shared `x_eval` at matching timestamps (interpolating `ref_run.E` periodically
only if `x_eval` grids differ). Clamps finite values at `floor`.
"""
function compute_field_l2_error(run, ref_run; floor::Float64 = TRACE_FLOOR)
    (isempty(run.t) || isempty(ref_run.t) || isempty(run.x_eval) ||
     isempty(ref_run.x_eval)) && return (Float64[], Float64[])

    same_grid = length(run.x_eval) == length(ref_run.x_eval) &&
                maximum(abs.(run.x_eval .- ref_run.x_eval)) <= 1e-8 * max(run.L, 1.0)
    t_out = Float64[]
    err_out = Float64[]

    for (k, tk) in enumerate(run.t)
        idx = searchsortedfirst(ref_run.t, tk)
        kr = if idx > length(ref_run.t)
            length(ref_run.t)
        elseif idx == 1
            1
        else
            abs(ref_run.t[idx] - tk) <= abs(ref_run.t[idx - 1] - tk) ? idx : idx - 1
        end
        abs(ref_run.t[kr] - tk) <= 1e-6 * max(1.0, abs(tk)) || continue

        E_r = same_grid ? view(ref_run.E, :, kr) :
              _periodic_linear_interp(ref_run.x_eval, view(ref_run.E, :, kr),
            run.x_eval, Float64(run.L))
        E_k = view(run.E, :, k)
        ref_nrm = norm(E_r)
        diff_nrm = norm(E_k .- E_r)
        val = if isfinite(ref_nrm) && isfinite(diff_nrm)
            max(ref_nrm > 1e-14 ? diff_nrm / ref_nrm : diff_nrm, floor)
        else
            NaN
        end
        push!(t_out, Float64(tk))
        push!(err_out, val)
    end
    (t_out, err_out)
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

function _plot_run_trace!(ax, t::AbstractVector{<:Real}, y::AbstractVector{<:Real},
        status::AbstractString; color, linestyle = :solid, linewidth = 2.0,
        label = nothing)
    (isempty(t) || isempty(y)) && return nothing
    n = min(length(t), length(y))
    n_fin = count(i -> isfinite(t[i]) && isfinite(y[i]), 1:n)
    n_fin == 0 && return nothing
    plt = if n_fin == 1
        idx = findfirst(i -> isfinite(t[i]) && isfinite(y[i]), 1:n)
        if label === nothing
            scatter!(ax, [t[idx]], [y[idx]]; color, markersize = 7)
        else
            scatter!(ax, [t[idx]], [y[idx]]; color, markersize = 7, label)
        end
    else
        if label === nothing
            lines!(ax, t[1:n], y[1:n]; color, linestyle, linewidth)
        else
            lines!(ax, t[1:n], y[1:n]; color, linestyle, linewidth, label)
        end
    end
    if status != "success"
        last_pt = _last_finite_point(t, y)
        if last_pt !== nothing
            scatter!(ax, [last_pt[1]], [last_pt[2]];
                color, marker = :xcross, markersize = 11, strokewidth = 1.5)
        end
    end
    plt
end

function _plot_safe_scatter!(ax, t::AbstractVector{<:Real}, y::AbstractVector{<:Real};
        kwargs...)
    (isempty(t) || isempty(y)) && return nothing
    n = min(length(t), length(y))
    mask = [isfinite(t[i]) && isfinite(y[i]) for i in 1:n]
    any(mask) || return nothing
    scatter!(ax, t[1:n][mask], y[1:n][mask]; kwargs...)
end

function _save_png_pdf(fig, out_prefix::AbstractString)
    mkpath(dirname(abspath(out_prefix)))
    png_path = "$(out_prefix).png"
    pdf_path = "$(out_prefix).pdf"
    save(png_path, fig)
    save(pdf_path, fig)
    (png_path, pdf_path)
end

function _method_style(run, idx::Int)
    palette = Makie.wong_colors()
    if is_continuum_run(run)
        return (; color = :black, linestyle = :solid, linewidth = 2.6, marker = :circle)
    elseif run.method == "none"
        return (; color = :gray35, linestyle = :dash, linewidth = 2.1, marker = :rect)
    else
        col = palette[mod1(idx, length(palette))]
        styles = (:solid, :dashdot, :dot, :dash)
        markers = (:circle, :diamond, :utriangle, :dtriangle, :pentagon, :hexagon, :star5)
        ls = styles[mod1(fld(idx - 1, length(palette)) + 1, length(styles))]
        mk = markers[mod1(idx, length(markers))]
        return (; color = col, linestyle = ls, linewidth = 2.0, marker = mk)
    end
end

function _pick_reference_run(runs)
    for solver in REFERENCE_SOLVERS
        idx = findfirst(r -> is_continuum_run(r) && r.method == solver, runs)
        idx !== nothing && return runs[idx]
    end
    idx = findfirst(is_continuum_run, runs)
    idx === nothing ? nothing : runs[idx]
end

"""
    render_individual_diagnostics(run, out_prefix; fmax) -> Tuple{String, String}

Write `<out_prefix>.png` and `<out_prefix>.pdf` containing the individual static diagnostic
dashboard for `run`: initial/mid/final phase-space snapshots, conservation errors,
symplecticity diagnostics, per-remap energy jumps `(ΔK, ΔW, ΔE)`, and sampling health
(`N_eff`, empty-cell fraction, `cell_rstd`, `max |v|`, `outside_count`).
"""
function render_individual_diagnostics(run, out_prefix::AbstractString; fmax::Float64)
    nf = length(run.t)
    t_end = max(isempty(run.t) ? run.tfinal : run.t[end], 1e-6)
    badge = status_badge(run)
    title_suffix = isempty(badge) ? "" : "   $badge"

    fig = Figure(size = (1560, 1180), fontsize = 12)
    Label(fig[0, 1:3],
        "$(run.label) — $(run.case_title)  (tier $(run.tier), trigger $(run.trigger))$title_suffix";
        fontsize = 17, font = :bold)

    # Row 1: Initial, mid, final phase-space snapshots
    snap_indices = nf == 0 ? (0, 0, 0) : (1, cld(nf, 2), nf)
    snap_names = ("Initial", "Mid", "Final")
    local hm_ref
    for (j, (k, name)) in enumerate(zip(snap_indices, snap_names))
        xs_s, vs_s, F_s = phase_space_slice(run, k)
        t_lbl = nf == 0 ? "no frames" : @sprintf("t = %.2f", run.t[k])
        ax_s = Axis(fig[1, j];
            title = "$name ($t_lbl)",
            xlabel = "x",
            ylabel = j == 1 ? "v" : "",
            limits = ((0.0, run.L), (-run.V, run.V)),
            yticklabelsvisible = (j == 1))
        hm = heatmap!(ax_s, xs_s, vs_s, F_s;
            colorrange = (NEGATIVE_CLIP_EPS, fmax),
            colormap = :viridis,
            lowclip = NEGATIVE_CLIP_COLOR)
        j == 1 && (hm_ref = hm)
        if !isempty(badge) && (nf == 0 || j == 3)
            text!(ax_s, 0.97 * run.L, 0.88 * run.V;
                text = badge, align = (:right, :top),
                color = :crimson, font = :bold, fontsize = 12)
        end
    end
    Colorbar(fig[1, 4], hm_ref; label = "f(x, v)   [red: f < 0]")

    # Row 2, Col 1: Conservation errors
    rel_M = clamp_error_trace(run.rel_mass)
    rel_P = clamp_error_trace(run.rel_momentum)
    rel_E = clamp_error_trace(run.rel_energy)
    yl_mpe = log_ylimits((rel_M, rel_P, rel_E))
    ax_mpe = Axis(fig[2, 1];
        title = "Conservation Errors",
        xlabel = "t",
        ylabel = "Relative error",
        yscale = log10,
        limits = ((0.0, t_end), yl_mpe),
        yticks = safe_ticks_log(yl_mpe[1], yl_mpe[2]))
    if !isempty(run.remap_times)
        vlines!(ax_mpe, run.remap_times; color = (:gray50, 0.22), linewidth = 0.8)
    end
    p1 = _plot_run_trace!(ax_mpe, run.t, rel_M, run.status;
        color = :steelblue, linewidth = 2, label = "|ΔM / M₀|")
    p2 = _plot_run_trace!(ax_mpe, run.t, rel_P, run.status;
        color = :darkorange, linestyle = :dash, linewidth = 2, label = "|ΔP / P_scale|")
    p3 = _plot_run_trace!(ax_mpe, run.t, rel_E, run.status;
        color = :crimson, linewidth = 2.2, label = "|ΔE / E₀|")
    if any(!isnothing, (p1, p2, p3))
        axislegend(ax_mpe; position = :rb, framevisible = true,
            backgroundcolor = (:white, 0.85), labelsize = 10)
    else
        text!(ax_mpe, 0.5 * t_end, sqrt(yl_mpe[1] * yl_mpe[2]);
            text = "No finite conservation data", align = (:center, :center),
            color = :gray40)
    end

    # Row 2, Col 2: Symplecticity diagnostic
    symp_cum = clamp_error_trace(run.symp_cumulative)
    symp_open = clamp_error_trace(run.symp_open_loop)
    symp_closed = clamp_error_trace(run.symp_closed_loop)
    yl_symp = log_ylimits((symp_cum, symp_open, symp_closed))
    ax_symp = Axis(fig[2, 2];
        title = "Symplecticity Diagnostic",
        xlabel = "t",
        ylabel = "2-form defect",
        yscale = log10,
        limits = ((0.0, t_end), yl_symp),
        yticks = safe_ticks_log(yl_symp[1], yl_symp[2]))
    hlines!(ax_symp, [TRACE_FLOOR];
        color = (:gray65, 0.55), linestyle = :dot, linewidth = 0.9)
    s1 = _plot_run_trace!(ax_symp, run.t, symp_cum, run.status;
        color = :teal, linewidth = 2, label = "Cumulative")
    s2 = _plot_safe_scatter!(ax_symp, run.remap_times, symp_open;
        color = (:white, 0.0), strokecolor = :darkorange, strokewidth = 1.8,
        marker = :circle, markersize = 9, label = "Open-loop")
    s3 = _plot_safe_scatter!(ax_symp, run.remap_times, symp_closed;
        color = :purple, marker = :diamond, markersize = 6, label = "Closed-loop")
    if is_continuum_run(run)
        text!(ax_symp, 0.5 * t_end, sqrt(yl_symp[1] * yl_symp[2]);
            text = "Symplecticity: N/A (continuum solver)", align = (:center, :center),
            color = :gray40)
    elseif !any(!isnothing, (s1, s2, s3))
        text!(ax_symp, 0.5 * t_end, sqrt(yl_symp[1] * yl_symp[2]);
            text = "No symplecticity defect data", align = (:center, :center),
            color = :gray40)
    else
        if isempty(run.remap_times)
            text!(ax_symp, 0.5 * t_end, sqrt(yl_symp[1] * yl_symp[2]);
                text = "No remap events (defect = 0, plotted at 10⁻¹⁶ floor)",
                align = (:center, :center), color = :gray40, fontsize = 11)
            axislegend(ax_symp; position = :rt, framevisible = true,
                backgroundcolor = (:white, 0.85), labelsize = 10)
        else
            axislegend(ax_symp; position = :rb, framevisible = true,
                backgroundcolor = (:white, 0.85), labelsize = 10)
        end
    end

    # Row 2, Col 3: Per-remap energy jumps (ΔK, ΔW, ΔE)
    dK = clamp_error_trace(run.remap_dK)
    dW = clamp_error_trace(run.remap_dW)
    dE = clamp_error_trace(run.remap_dE)
    yl_jmp = log_ylimits((dK, dW, dE))
    ax_jmp = Axis(fig[2, 3];
        title = "Per-Remap Energy Jumps",
        xlabel = "t",
        ylabel = "|ΔEnergy|",
        yscale = log10,
        limits = ((0.0, t_end), yl_jmp),
        yticks = safe_ticks_log(yl_jmp[1], yl_jmp[2]))
    j1 = _plot_safe_scatter!(ax_jmp, run.remap_times, dK;
        color = :steelblue, marker = :circle, markersize = 7, label = "|ΔK|")
    j2 = _plot_safe_scatter!(ax_jmp, run.remap_times, dW;
        color = :forestgreen, marker = :utriangle, markersize = 7, label = "|ΔW|")
    j3 = _plot_safe_scatter!(ax_jmp, run.remap_times, dE;
        color = :crimson, marker = :diamond, markersize = 7, label = "|ΔE|")
    if any(!isnothing, (j1, j2, j3))
        axislegend(ax_jmp; position = :rb, framevisible = true,
            backgroundcolor = (:white, 0.85), labelsize = 10)
    else
        text!(ax_jmp, 0.5 * t_end, sqrt(yl_jmp[1] * yl_jmp[2]);
            text = "No remap events", align = (:center, :center), color = :gray40)
    end

    # Row 3, Col 1: Effective particle count N_eff
    neff_bounds = run.N > 0 ? (run.n_eff, [0.0, Float64(run.N)]) : (run.n_eff,)
    yl_neff = _linear_ylimits(neff_bounds;
        fallback = (0.0, max(Float64(run.N), 1.0)), nonneg = true)
    ax_neff = Axis(fig[3, 1];
        title = "Effective Particle Count N_eff",
        xlabel = "t",
        ylabel = "N_eff",
        limits = ((0.0, t_end), yl_neff))
    n1 = _plot_run_trace!(ax_neff, run.t, run.n_eff, run.status;
        color = :steelblue, linewidth = 2, label = "N_eff")
    if run.N > 0 && n1 !== nothing
        hlines!(ax_neff, [Float64(run.N)];
            color = (:gray45, 0.7), linestyle = :dash, linewidth = 1.3, label = "N = $(run.N)")
        axislegend(ax_neff; position = :rb, framevisible = true,
            backgroundcolor = (:white, 0.85), labelsize = 10)
    elseif n1 === nothing
        text!(ax_neff, 0.5 * t_end, 0.5 * (yl_neff[1] + yl_neff[2]);
            text = "N/A (continuum or empty)", align = (:center, :center), color = :gray40)
    end

    # Row 3, Col 2: Empty-cell fraction and cell weight rstd
    yl_grid = _linear_ylimits((run.empty_cell_frac, run.cell_rstd);
        fallback = (0.0, 1.0), nonneg = true)
    ax_grid = Axis(fig[3, 2];
        title = "Phase-Space Sampling Uniformity",
        xlabel = "t",
        ylabel = "Metric value",
        limits = ((0.0, t_end), yl_grid))
    g1 = _plot_run_trace!(ax_grid, run.t, run.empty_cell_frac, run.status;
        color = :darkorange, linewidth = 2, label = "Empty-cell frac")
    g2 = _plot_run_trace!(ax_grid, run.t, run.cell_rstd, run.status;
        color = :purple, linestyle = :dash, linewidth = 2, label = "Cell weight rstd")
    if any(!isnothing, (g1, g2))
        axislegend(ax_grid; position = :rt, framevisible = true,
            backgroundcolor = (:white, 0.85), labelsize = 10)
    else
        text!(ax_grid, 0.5 * t_end, 0.5 * (yl_grid[1] + yl_grid[2]);
            text = "N/A (continuum or empty)", align = (:center, :center), color = :gray40)
    end

    # Row 3, Col 3: Box excursions (max |v| above outside_count)
    box_gl = fig[3, 3] = GridLayout()
    yl_mv = _linear_ylimits((run.max_v, [run.V]); fallback = (0.0, run.V), nonneg = true)
    ax_mv = Axis(box_gl[1, 1];
        title = "Velocity Bound & Outside Count",
        ylabel = "max |v|",
        limits = ((0.0, t_end), yl_mv),
        xticklabelsvisible = false)
    _plot_run_trace!(ax_mv, run.t, run.max_v, run.status; color = :crimson, linewidth = 1.8)
    hlines!(ax_mv, [run.V]; color = (:gray40, 0.7), linestyle = :dash, linewidth = 1.2)

    out_f = Float64.(run.outside_count)
    yl_out = _linear_ylimits((out_f,); fallback = (0.0, 1.0), nonneg = true)
    ax_out = Axis(box_gl[2, 1];
        xlabel = "t",
        ylabel = "outside",
        limits = ((0.0, t_end), yl_out))
    _plot_run_trace!(ax_out, run.t, out_f, run.status; color = :teal, linewidth = 1.8)
    rowgap!(box_gl, 6)

    colgap!(fig.layout, 18)
    rowgap!(fig.layout, 18)

    _save_png_pdf(fig, out_prefix)
end

function _overview_legend_entries(runs)
    handles = Any[]
    labels = String[]
    pic_idx = 0
    for r in runs
        if !is_continuum_run(r) && r.method != "none"
            pic_idx += 1
        end
        st = _method_style(r, max(pic_idx, 1))
        push!(handles,
            LineElement(color = st.color, linestyle = st.linestyle, linewidth = st.linewidth))
        badge = status_badge(r)
        push!(labels, isempty(badge) ? r.label : "$(r.label) $badge")
    end
    (handles, labels)
end

function _iter_styled_runs(runs)
    out = Tuple{Any, NamedTuple}[]
    pic_idx = 0
    for r in runs
        if !is_continuum_run(r) && r.method != "none"
            pic_idx += 1
        end
        push!(out, (r, _method_style(r, max(pic_idx, 1))))
    end
    out
end

"""
    render_overview_conservation(runs, out_prefix) -> Tuple{String, String}

Write `overview_conservation.{png,pdf}` comparing mass, momentum, energy relative errors,
and per-remap energy jumps across all loaded runs.
"""
function render_overview_conservation(runs::AbstractVector, out_prefix::AbstractString)
    isempty(runs) &&
        throw(ArgumentError("no runs provided to render_overview_conservation"))
    styled = _iter_styled_runs(runs)
    t_end = max(maximum(r -> isempty(r.t) ? r.tfinal : r.t[end], runs), 1e-6)

    rel_Ms = [clamp_error_trace(r.rel_mass) for r in runs]
    rel_Ps = [clamp_error_trace(r.rel_momentum) for r in runs]
    rel_Es = [clamp_error_trace(r.rel_energy) for r in runs]
    rem_dEs = [clamp_error_trace(r.remap_dE) for r in runs]

    yl_M = log_ylimits(rel_Ms)
    yl_P = log_ylimits(rel_Ps)
    yl_E = log_ylimits(rel_Es)
    yl_dE = log_ylimits(rem_dEs)

    fig = Figure(size = (1500, 940), fontsize = 12)
    Label(fig[0, 1:2],
        "$(runs[1].case_title) — Conservation Comparison";
        fontsize = 17, font = :bold)

    ax_M = Axis(fig[1, 1]; title = "(a) Relative Mass Error", xlabel = "t",
        ylabel = "|ΔM / M₀|", yscale = log10,
        limits = ((0.0, t_end), yl_M), yticks = safe_ticks_log(yl_M[1], yl_M[2]))
    ax_P = Axis(fig[1, 2]; title = "(b) Relative Momentum Error", xlabel = "t",
        ylabel = "|ΔP / P_scale|", yscale = log10,
        limits = ((0.0, t_end), yl_P), yticks = safe_ticks_log(yl_P[1], yl_P[2]))
    ax_E = Axis(fig[2, 1]; title = "(c) Relative Energy Error", xlabel = "t",
        ylabel = "|ΔE / E₀|", yscale = log10,
        limits = ((0.0, t_end), yl_E), yticks = safe_ticks_log(yl_E[1], yl_E[2]))
    ax_dE = Axis(fig[2, 2]; title = "(d) Per-Remap Energy Jump |ΔE|", xlabel = "t",
        ylabel = "|ΔE_remap|", yscale = log10,
        limits = ((0.0, t_end), yl_dE), yticks = safe_ticks_log(yl_dE[1], yl_dE[2]))

    any_remap = false
    for (i, (r, st)) in enumerate(styled)
        _plot_run_trace!(ax_M, r.t, rel_Ms[i], r.status;
            color = st.color, linestyle = st.linestyle, linewidth = st.linewidth)
        _plot_run_trace!(ax_P, r.t, rel_Ps[i], r.status;
            color = st.color, linestyle = st.linestyle, linewidth = st.linewidth)
        _plot_run_trace!(ax_E, r.t, rel_Es[i], r.status;
            color = st.color, linestyle = st.linestyle, linewidth = st.linewidth)
        p = _plot_safe_scatter!(ax_dE, r.remap_times, rem_dEs[i];
            color = st.color, marker = st.marker, markersize = 6)
        p !== nothing && (any_remap = true)
    end
    if !any_remap
        text!(ax_dE, 0.5 * t_end, sqrt(yl_dE[1] * yl_dE[2]);
            text = "No remap events across loaded runs", align = (:center, :center),
            color = :gray40)
    end

    handles, labels = _overview_legend_entries(runs)
    Legend(fig[1:2, 3], handles, labels; framevisible = true)
    colgap!(fig.layout, 18)
    rowgap!(fig.layout, 18)

    _save_png_pdf(fig, out_prefix)
end

"""
    render_overview_symplecticity(runs, out_prefix) -> Tuple{String, String}

Write `overview_symplecticity.{png,pdf}` comparing cumulative composite symplecticity
defects, per-remap open-loop and closed-loop defects, and the energy-vs-symplecticity
trade-off across all loaded runs.
"""
function render_overview_symplecticity(runs::AbstractVector, out_prefix::AbstractString)
    isempty(runs) &&
        throw(ArgumentError("no runs provided to render_overview_symplecticity"))
    styled = _iter_styled_runs(runs)
    t_end = max(maximum(r -> isempty(r.t) ? r.tfinal : r.t[end], runs), 1e-6)

    symp_cums = [clamp_error_trace(r.symp_cumulative) for r in runs]
    symp_opens = [clamp_error_trace(r.symp_open_loop) for r in runs]
    symp_closeds = [clamp_error_trace(r.symp_closed_loop) for r in runs]
    rel_Es = [clamp_error_trace(r.rel_energy) for r in runs]

    yl_cum = log_ylimits(symp_cums)
    yl_open = log_ylimits(symp_opens)
    yl_closed = log_ylimits(symp_closeds)

    final_symp = Float64[]
    max_dE = Float64[]
    trade_styles = NamedTuple[]
    for (i, (r, st)) in enumerate(styled)
        last_s = _last_finite_point(r.t, symp_cums[i])
        max_e = NaN
        for v in rel_Es[i]
            if isfinite(v) && (!isfinite(max_e) || v > max_e)
                max_e = v
            end
        end
        if last_s !== nothing && isfinite(max_e)
            push!(final_symp, last_s[2])
            push!(max_dE, max_e)
            push!(trade_styles, st)
        end
    end
    trade_uses_closed = false
    if isempty(final_symp)
        trade_uses_closed = true
        for (i, (r, st)) in enumerate(styled)
            is_continuum_run(r) && continue
            max_e = NaN
            for v in rel_Es[i]
                if isfinite(v) && (!isfinite(max_e) || v > max_e)
                    max_e = v
                end
            end
            isfinite(max_e) || continue
            max_c = NaN
            for v in symp_closeds[i]
                if isfinite(v) && (!isfinite(max_c) || v > max_c)
                    max_c = v
                end
            end
            if !isfinite(max_c) && isempty(r.remap_times)
                max_c = TRACE_FLOOR
            end
            if isfinite(max_c)
                push!(final_symp, max_c)
                push!(max_dE, max_e)
                push!(trade_styles, st)
            end
        end
    end
    xl_tr = log_ylimits((final_symp,))
    yl_tr = log_ylimits((max_dE,))

    fig = Figure(size = (1500, 940), fontsize = 12)
    Label(fig[0, 1:2],
        "$(runs[1].case_title) — Symplecticity Diagnostic Comparison";
        fontsize = 17, font = :bold)

    ax_cum = Axis(fig[1, 1]; title = "(a) Cumulative Composite 2-Form Defect",
        xlabel = "t", ylabel = "Cumulative defect", yscale = log10,
        limits = ((0.0, t_end), yl_cum), yticks = safe_ticks_log(yl_cum[1], yl_cum[2]))
    ax_open = Axis(fig[1, 2]; title = "(b) Per-Remap Open-Loop Defect",
        xlabel = "t", ylabel = "Open-loop defect", yscale = log10,
        limits = ((0.0, t_end), yl_open), yticks = safe_ticks_log(yl_open[1], yl_open[2]))
    ax_closed = Axis(fig[2, 1]; title = "(c) Per-Remap Closed-Loop Defect",
        xlabel = "t", ylabel = "Closed-loop defect", yscale = log10,
        limits = ((0.0, t_end), yl_closed),
        yticks = safe_ticks_log(yl_closed[1], yl_closed[2]))
    trade_title = trade_uses_closed ? "(d) Energy Error vs Max Closed-Loop Defect" :
                  "(d) Energy Error vs Cumulative Defect"
    trade_xlabel = trade_uses_closed ? "Max per-remap closed-loop defect" :
                   "Final cumulative defect"
    ax_trade = Axis(fig[2, 2]; title = trade_title,
        xlabel = trade_xlabel, ylabel = "max |ΔE / E₀|",
        xscale = log10, yscale = log10,
        limits = (xl_tr, yl_tr),
        xticks = safe_ticks_log(xl_tr[1], xl_tr[2]),
        yticks = safe_ticks_log(yl_tr[1], yl_tr[2]))

    for ax_f in (ax_cum, ax_open, ax_closed, ax_trade)
        hlines!(ax_f, [TRACE_FLOOR];
            color = (:gray65, 0.55), linestyle = :dot, linewidth = 0.9)
    end
    vlines!(ax_trade, [TRACE_FLOOR];
        color = (:gray65, 0.55), linestyle = :dot, linewidth = 0.9)

    any_cum = false
    any_open = false
    any_closed = false
    for (i, (r, st)) in enumerate(styled)
        p1 = _plot_run_trace!(ax_cum, r.t, symp_cums[i], r.status;
            color = st.color, linestyle = st.linestyle, linewidth = st.linewidth)
        p2 = _plot_safe_scatter!(ax_open, r.remap_times, symp_opens[i];
            color = st.color, marker = st.marker, markersize = 6)
        p3 = _plot_safe_scatter!(ax_closed, r.remap_times, symp_closeds[i];
            color = st.color, marker = st.marker, markersize = 6)
        p1 !== nothing && (any_cum = true)
        p2 !== nothing && (any_open = true)
        p3 !== nothing && (any_closed = true)
    end
    pic_runs = [r for r in runs if !is_continuum_run(r)]
    all_pic_no_remaps = !isempty(pic_runs) && all(r -> isempty(r.remap_times), pic_runs)
    if !any_cum
        text!(ax_cum, 0.5 * t_end, sqrt(yl_cum[1] * yl_cum[2]);
            text = "No finite cumulative defect data", align = (:center, :center),
            color = :gray40)
    elseif all_pic_no_remaps
        text!(ax_cum, 0.5 * t_end, sqrt(yl_cum[1] * yl_cum[2]);
            text = "No remap events across loaded runs (defect = 0 at 10⁻¹⁶ floor)",
            align = (:center, :center), color = :gray40, fontsize = 11)
    end
    any_open || text!(ax_open, 0.5 * t_end, sqrt(yl_open[1] * yl_open[2]);
        text = "No open-loop defect data", align = (:center, :center), color = :gray40)
    any_closed || text!(ax_closed, 0.5 * t_end, sqrt(yl_closed[1] * yl_closed[2]);
        text = "No closed-loop defect data", align = (:center, :center), color = :gray40)

    if !isempty(final_symp)
        for (xs_v, ys_v, st) in zip(final_symp, max_dE, trade_styles)
            scatter!(ax_trade, [xs_v], [ys_v];
                color = st.color, marker = st.marker, markersize = 10)
        end
    else
        text!(ax_trade, sqrt(xl_tr[1] * xl_tr[2]), sqrt(yl_tr[1] * yl_tr[2]);
            text = "No finite paired defect/energy data", align = (:center, :center),
            color = :gray40)
    end

    handles, labels = _overview_legend_entries(runs)
    Legend(fig[1:2, 3], handles, labels; framevisible = true)
    colgap!(fig.layout, 18)
    rowgap!(fig.layout, 18)

    _save_png_pdf(fig, out_prefix)
end

"""
    render_overview_physics(runs, out_prefix) -> Tuple{String, String}

Write `overview_physics.{png,pdf}` comparing electric field energy `energy_pot` (with
analytic `exp(2γt)` slope and recurrence time `T_rec` computed strictly from the continuum
reference `v_eval`), relative `L²` electric-field error against the continuum reference on
shared `x_eval`, and leading Fourier modes `|ρ₁|`, `|ρ₂|`.
"""
function render_overview_physics(runs::AbstractVector, out_prefix::AbstractString)
    isempty(runs) && throw(ArgumentError("no runs provided to render_overview_physics"))
    styled = _iter_styled_runs(runs)
    ref_run = _pick_reference_run(runs)
    t_end = max(maximum(r -> isempty(r.t) ? r.tfinal : r.t[end], runs), 1e-6)

    epots = [clamp_positive_trace(r.energy_pot) for r in runs]
    yl_ep = log_ylimits(epots; floor = nothing)

    e_errs = Vector{Tuple{Vector{Float64}, Vector{Float64}}}(undef, length(runs))
    non_ref_errs = Vector{Float64}[]
    for (i, r) in enumerate(runs)
        if ref_run !== nothing && r !== ref_run
            te, ee = compute_field_l2_error(r, ref_run)
            e_errs[i] = (te, ee)
            push!(non_ref_errs, ee)
        else
            e_errs[i] = (Float64[], Float64[])
        end
    end
    yl_err = log_ylimits(non_ref_errs)

    mode1s = [size(r.mode_spectrum, 2) >= 1 ?
              clamp_error_trace(view(r.mode_spectrum, :, 1)) :
              Float64[] for r in runs]
    mode2s = [size(r.mode_spectrum, 2) >= 2 ?
              clamp_error_trace(view(r.mode_spectrum, :, 2)) :
              Float64[] for r in runs]
    yl_m1 = log_ylimits(mode1s; floor = nothing)
    yl_m2 = log_ylimits(mode2s; floor = nothing)

    fig = Figure(size = (1500, 940), fontsize = 12)
    ref_note = ref_run === nothing ? "no continuum ref" : "ref: $(ref_run.label)"
    Label(fig[0, 1:2],
        "$(runs[1].case_title) — Physics & Field Comparison ($ref_note)";
        fontsize = 17, font = :bold)

    ax_ep = Axis(fig[1, 1]; title = "(a) Electric Field Energy W(t)", xlabel = "t",
        ylabel = "½∫E² dx", yscale = log10,
        limits = ((0.0, t_end), yl_ep), yticks = safe_ticks_log(yl_ep[1], yl_ep[2]))
    ax_er = Axis(fig[1, 2]; title = "(b) Relative Electric Field L² Error", xlabel = "t",
        ylabel = "‖E − E_ref‖₂ / ‖E_ref‖₂", yscale = log10,
        limits = ((0.0, t_end), yl_err), yticks = safe_ticks_log(yl_err[1], yl_err[2]))
    ax_m1 = Axis(fig[2, 1]; title = "(c) Leading Fourier Mode |ρ₁(t)|", xlabel = "t",
        ylabel = "|ρ₁|", yscale = log10,
        limits = ((0.0, t_end), yl_m1), yticks = safe_ticks_log(yl_m1[1], yl_m1[2]))
    ax_m2 = Axis(fig[2, 2]; title = "(d) Second Fourier Mode |ρ₂(t)|", xlabel = "t",
        ylabel = "|ρ₂|", yscale = log10,
        limits = ((0.0, t_end), yl_m2), yticks = safe_ticks_log(yl_m2[1], yl_m2[2]))

    any_err = false
    for (i, (r, st)) in enumerate(styled)
        _plot_run_trace!(ax_ep, r.t, epots[i], r.status;
            color = st.color, linestyle = st.linestyle, linewidth = st.linewidth)
        te, ee = e_errs[i]
        p_err = _plot_run_trace!(ax_er, te, ee, r.status;
            color = st.color, linestyle = st.linestyle, linewidth = st.linewidth)
        p_err !== nothing && (any_err = true)
        _plot_run_trace!(ax_m1, r.t, mode1s[i], r.status;
            color = st.color, linestyle = st.linestyle, linewidth = st.linewidth)
        _plot_run_trace!(ax_m2, r.t, mode2s[i], r.status;
            color = st.color, linestyle = st.linestyle, linewidth = st.linewidth)
    end
    if !any_err
        msg = ref_run === nothing ? "No continuum reference loaded" :
              "No overlapping timestamps with reference"
        text!(ax_er, 0.5 * t_end, sqrt(yl_err[1] * yl_err[2]);
            text = msg, align = (:center, :center), color = :gray40)
    end

    handles, labels = _overview_legend_entries(runs)

    # Analytic linear growth/damping slope exp(2γt) on electric field energy
    anchor_run = ref_run === nothing ? runs[1] : ref_run
    gamma = Float64(anchor_run.gamma_analytic)
    if isfinite(gamma) && !isempty(anchor_run.t) && t_end > 0.0
        t_window_hi = min(t_end, 20.0)
        t_lin = [tk for tk in anchor_run.t if isfinite(tk) && tk <= t_window_hi]
        if length(t_lin) >= 2
            anchor_ep = clamp_positive_trace(anchor_run.energy_pot)
            i0 = findfirst(isfinite, anchor_ep)
            if i0 !== nothing
                e0 = max(anchor_ep[i0], TRACE_FLOOR)
                t0 = anchor_run.t[i0]
                y_lin = [max(e0 * exp(2.0 * gamma * (tk - t0)), TRACE_FLOOR)
                         for tk in t_lin]
                ln_g = lines!(ax_ep, t_lin, y_lin;
                    color = :dimgray, linestyle = :dot, linewidth = 2.0)
                push!(handles, ln_g)
                push!(labels, @sprintf("Analytic exp(2γt) (γ=%.4f)", gamma))
            end
        end
    end

    # Continuum grid recurrence time T_rec = 2π / (k_wave * dv_ref)
    T_rec = compute_recurrence_time(ref_run)
    if isfinite(T_rec) && 0.0 < T_rec < t_end
        vl = vlines!(ax_ep, [T_rec];
            color = (:gray35, 0.85), linestyle = :dashdot, linewidth = 1.6)
        push!(handles, vl)
        push!(labels, @sprintf("T_rec = %.1f (ref)", T_rec))
    end

    Legend(fig[1:2, 3], handles, labels; framevisible = true)
    colgap!(fig.layout, 18)
    rowgap!(fig.layout, 18)

    _save_png_pdf(fig, out_prefix)
end

"""
    render_overview_sampling(runs, out_prefix) -> Tuple{String, String}

Write `overview_sampling.{png,pdf}` comparing sampling health metrics across all loaded
runs: `N_eff`, `empty_cell_frac`, `cell_rstd`, `max |v|`, and `outside_count`.
"""
function render_overview_sampling(runs::AbstractVector, out_prefix::AbstractString)
    isempty(runs) && throw(ArgumentError("no runs provided to render_overview_sampling"))
    styled = _iter_styled_runs(runs)
    t_end = max(maximum(r -> isempty(r.t) ? r.tfinal : r.t[end], runs), 1e-6)
    V_box = maximum(r -> Float64(r.V), runs)

    yl_neff = _linear_ylimits([r.n_eff for r in runs]; fallback = (0.0, 1.0), nonneg = true)
    yl_emp = _linear_ylimits([r.empty_cell_frac for r in runs];
        fallback = (0.0, 1.0), nonneg = true)
    yl_rstd = _linear_ylimits([r.cell_rstd for r in runs];
        fallback = (0.0, 1.0), nonneg = true)
    yl_mv = _linear_ylimits(vcat([r.max_v for r in runs], [[V_box]]);
        fallback = (0.0, V_box), nonneg = true)
    yl_out = _linear_ylimits([Float64.(r.outside_count) for r in runs];
        fallback = (0.0, 1.0), nonneg = true)

    fig = Figure(size = (1500, 940), fontsize = 12)
    Label(fig[0, 1:2],
        "$(runs[1].case_title) — Sampling Health Comparison";
        fontsize = 17, font = :bold)

    ax_neff = Axis(fig[1, 1]; title = "(a) Effective Particle Count N_eff",
        xlabel = "t", ylabel = "N_eff", limits = ((0.0, t_end), yl_neff))
    ax_emp = Axis(fig[1, 2]; title = "(b) Empty Phase-Space Cell Fraction",
        xlabel = "t", ylabel = "Empty-cell frac", limits = ((0.0, t_end), yl_emp))
    ax_rstd = Axis(fig[2, 1]; title = "(c) Cell Weight Relative Std",
        xlabel = "t", ylabel = "cell_rstd", limits = ((0.0, t_end), yl_rstd))

    box_gl = fig[2, 2] = GridLayout()
    ax_mv = Axis(box_gl[1, 1]; title = "(d) Velocity Bound & Outside Count",
        ylabel = "max |v|", limits = ((0.0, t_end), yl_mv), xticklabelsvisible = false)
    ax_out = Axis(box_gl[2, 1]; xlabel = "t", ylabel = "outside",
        limits = ((0.0, t_end), yl_out))
    rowgap!(box_gl, 6)

    for (r, st) in styled
        _plot_run_trace!(ax_neff, r.t, r.n_eff, r.status;
            color = st.color, linestyle = st.linestyle, linewidth = st.linewidth)
        _plot_run_trace!(ax_emp, r.t, r.empty_cell_frac, r.status;
            color = st.color, linestyle = st.linestyle, linewidth = st.linewidth)
        _plot_run_trace!(ax_rstd, r.t, r.cell_rstd, r.status;
            color = st.color, linestyle = st.linestyle, linewidth = st.linewidth)
        _plot_run_trace!(ax_mv, r.t, r.max_v, r.status;
            color = st.color, linestyle = st.linestyle, linewidth = st.linewidth)
        _plot_run_trace!(ax_out, r.t, Float64.(r.outside_count), r.status;
            color = st.color, linestyle = st.linestyle, linewidth = st.linewidth)
    end
    hlines!(ax_mv, [V_box]; color = (:gray35, 0.7), linestyle = :dash, linewidth = 1.2)

    handles, labels = _overview_legend_entries(runs)
    Legend(fig[1:2, 3], handles, labels; framevisible = true)
    colgap!(fig.layout, 18)
    rowgap!(fig.layout, 18)

    _save_png_pdf(fig, out_prefix)
end

function _finite_max_clamped(vals::AbstractVector{<:Real}; floor::Float64 = TRACE_FLOOR)
    best = NaN
    for raw in vals
        v = Float64(raw)
        if isfinite(v)
            av = max(abs(v), floor)
            if !isfinite(best) || av > best
                best = av
            end
        end
    end
    best
end

"""
    render_trigger_comparison(fixed_runs, adaptive_runs, out_prefix) -> Tuple{String, String}

Write `<out_prefix>.png` and `<out_prefix>.pdf` comparing `fixed` vs `adaptive` trigger
runs for all PIC methods present in both triggers.
"""
function render_trigger_comparison(fixed_runs::AbstractVector,
        adaptive_runs::AbstractVector, out_prefix::AbstractString)
    fix_map = Dict{String, Any}(r.method => r for r in fixed_runs if !is_continuum_run(r))
    adp_map = Dict{String, Any}(r.method => r
    for r in adaptive_runs
    if !is_continuum_run(r))
    common_keys = [r.method
                   for r in fixed_runs
                   if !is_continuum_run(r) && haskey(adp_map, r.method)]
    isempty(common_keys) &&
        throw(ArgumentError("no common PIC methods found between fixed and adaptive runs"))

    n = length(common_keys)
    xs_pos = collect(1:n)
    x_labels = [fix_map[k].label for k in common_keys]

    rem_fix = Float64[fix_map[k].n_remaps for k in common_keys]
    rem_adp = Float64[adp_map[k].n_remaps for k in common_keys]

    dE_fix = [_finite_max_clamped(fix_map[k].rel_energy) for k in common_keys]
    dE_adp = [_finite_max_clamped(adp_map[k].rel_energy) for k in common_keys]

    symp_fix = [begin
                    pt = _last_finite_point(fix_map[k].t, clamp_error_trace(fix_map[k].symp_cumulative))
                    pt === nothing ? NaN : pt[2]
                end
                for k in common_keys]
    symp_adp = [begin
                    pt = _last_finite_point(adp_map[k].t, clamp_error_trace(adp_map[k].symp_cumulative))
                    pt === nothing ? NaN : pt[2]
                end
                for k in common_keys]

    all_runs = vcat([fix_map[k] for k in common_keys], [adp_map[k] for k in common_keys])
    t_end = max(maximum(r -> isempty(r.t) ? r.tfinal : r.t[end], all_runs), 1e-6)
    yl_dE = log_ylimits((dE_fix, dE_adp))
    yl_symp = log_ylimits((symp_fix, symp_adp))
    yl_tr = log_ylimits([clamp_error_trace(r.rel_energy) for r in all_runs])
    yl_rem = _linear_ylimits((rem_fix, rem_adp); fallback = (0.0, 1.0), nonneg = true)

    fig = Figure(size = (1500, 960), fontsize = 12)
    first_r = fix_map[common_keys[1]]
    Label(fig[0, 1:2],
        "$(first_r.case_title) (tier $(first_r.tier)) — Fixed vs Adaptive Trigger Comparison";
        fontsize = 17, font = :bold)

    ax_rem = Axis(fig[1, 1]; title = "(a) Total Remap Count", ylabel = "Remaps",
        xticks = (xs_pos, x_labels), xticklabelrotation = pi / 6,
        limits = ((0.4, n + 0.6), yl_rem))
    barplot!(ax_rem, xs_pos .- 0.18, rem_fix; width = 0.34, color = :steelblue,
        label = "Fixed")
    barplot!(ax_rem, xs_pos .+ 0.18, rem_adp; width = 0.34, color = :darkorange,
        label = "Adaptive")
    axislegend(ax_rem; position = :lt, framevisible = true,
        backgroundcolor = (:white, 0.85))

    ax_de = Axis(fig[1, 2]; title = "(b) Max Relative Energy Error",
        ylabel = "max |ΔE / E₀|", yscale = log10,
        xticks = (xs_pos, x_labels), xticklabelrotation = pi / 6,
        limits = ((0.4, n + 0.6), yl_dE), yticks = safe_ticks_log(yl_dE[1], yl_dE[2]))
    p_df = _plot_safe_scatter!(ax_de, xs_pos .- 0.14, dE_fix;
        color = :steelblue, marker = :circle, markersize = 10, label = "Fixed")
    p_da = _plot_safe_scatter!(ax_de, xs_pos .+ 0.14, dE_adp;
        color = :darkorange, marker = :diamond, markersize = 10, label = "Adaptive")
    if any(!isnothing, (p_df, p_da))
        axislegend(ax_de; position = :rb, framevisible = true,
            backgroundcolor = (:white, 0.85))
    else
        text!(ax_de, 0.5 * (n + 1), sqrt(yl_dE[1] * yl_dE[2]);
            text = "No finite energy error data", align = (:center, :center),
            color = :gray40)
    end

    ax_sy = Axis(fig[2, 1]; title = "(c) Final Cumulative Symplectic Defect",
        ylabel = "Final defect", yscale = log10,
        xticks = (xs_pos, x_labels), xticklabelrotation = pi / 6,
        limits = ((0.4, n + 0.6), yl_symp),
        yticks = safe_ticks_log(yl_symp[1], yl_symp[2]))
    hlines!(ax_sy, [TRACE_FLOOR];
        color = (:gray65, 0.55), linestyle = :dot, linewidth = 0.9)
    p_sf = _plot_safe_scatter!(ax_sy, xs_pos .- 0.14, symp_fix;
        color = :steelblue, marker = :circle, markersize = 10, label = "Fixed")
    p_sa = _plot_safe_scatter!(ax_sy, xs_pos .+ 0.14, symp_adp;
        color = :darkorange, marker = :diamond, markersize = 10, label = "Adaptive")
    if any(!isnothing, (p_sf, p_sa))
        axislegend(ax_sy; position = :rb, framevisible = true,
            backgroundcolor = (:white, 0.85))
    else
        text!(ax_sy, 0.5 * (n + 1), sqrt(yl_symp[1] * yl_symp[2]);
            text = "No finite symplecticity defect data", align = (:center, :center),
            color = :gray40)
    end

    ax_tr = Axis(fig[2, 2]; title = "(d) Energy Error Traces (solid=fixed, dash=adaptive)",
        xlabel = "t", ylabel = "|ΔE / E₀|", yscale = log10,
        limits = ((0.0, t_end), yl_tr), yticks = safe_ticks_log(yl_tr[1], yl_tr[2]))
    palette = Makie.wong_colors()
    handles = Any[]
    labels = String[]
    for (idx, k) in enumerate(common_keys)
        col = k == "none" ? :gray35 : palette[mod1(idx, length(palette))]
        rf = fix_map[k]
        ra = adp_map[k]
        _plot_run_trace!(ax_tr, rf.t, clamp_error_trace(rf.rel_energy), rf.status;
            color = col, linestyle = :solid, linewidth = 2.0)
        _plot_run_trace!(ax_tr, ra.t, clamp_error_trace(ra.rel_energy), ra.status;
            color = col, linestyle = :dash, linewidth = 2.0)
        push!(handles, LineElement(color = col, linewidth = 2.2))
        push!(labels, rf.label)
    end
    push!(handles, LineElement(color = :black, linestyle = :solid, linewidth = 2.0))
    push!(labels, "Fixed trigger")
    push!(handles, LineElement(color = :black, linestyle = :dash, linewidth = 2.0))
    push!(labels, "Adaptive trigger")
    Legend(fig[1:2, 3], handles, labels; framevisible = true)

    colgap!(fig.layout, 18)
    rowgap!(fig.layout, 22)

    _save_png_pdf(fig, out_prefix)
end

function _parse_plot_methods(raw::AbstractString)
    isempty(strip(raw)) &&
        throw(ArgumentError("--methods requires a non-empty comma-separated method list"))
    methods = String[]
    for part in split(raw, ",")
        token = String(strip(part))
        isempty(token) &&
            throw(ArgumentError("--methods contains an empty entry in \"$raw\""))
        token in VALID_PLOT_METHODS || throw(ArgumentError(
            "unknown method \"$token\" in --methods; valid methods are $VALID_PLOT_METHODS"))
        token in methods || push!(methods, token)
    end
    methods
end

"""
    parse_plot_args(args) -> NamedTuple

Validate and parse CLI options for `scripts/long_pic/plot_summary.jl`. Throws
`ArgumentError` on unknown flags, missing values, invalid option names, or empty paths.
"""
function parse_plot_args(args)
    case_arg = "all"
    tier_arg = "A"
    trigger_arg = "fixed"
    runs_dir = joinpath(dirname(dirname(@__DIR__)), "runs", "long_pic")
    results_dir = joinpath(dirname(dirname(@__DIR__)), "results", "long_pic")
    methods_override = nothing
    no_individual = false
    no_overview = false
    no_trigger_comparison = false

    nargs = length(args)
    i = 1
    while i <= nargs
        flag = String(args[i])
        if flag == "--no-individual"
            no_individual = true
            i += 1
            continue
        elseif flag == "--no-overview"
            no_overview = true
            i += 1
            continue
        elseif flag == "--no-trigger-comparison"
            no_trigger_comparison = true
            i += 1
            continue
        elseif flag in ("--case", "--tier", "--trigger", "--runs-dir",
            "--results-dir", "--methods")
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
            elseif flag == "--methods"
                methods_override = _parse_plot_methods(val)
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

    (; cases, tiers, triggers, runs_dir, results_dir, methods = methods_override,
        no_individual, no_overview, no_trigger_comparison)
end

"""
    discover_runs(runs_dir, case_name, tier, trigger; methods = nothing) -> Vector{NamedTuple}

Load continuum reference HDF5 trajectories (`reference_<solver>.h5`) and PIC HDF5
trajectories (`<tier>_<trigger>/<method>.h5`) for `(case_name, tier, trigger)` in canonical
order.
"""
function discover_runs(runs_dir::AbstractString, case_name::AbstractString,
        tier::AbstractString, trigger::AbstractString;
        methods::Union{Nothing, Vector{String}} = nothing)
    case_dir = joinpath(runs_dir, case_name)
    combo_dir = joinpath(case_dir, "$(tier)_$(trigger)")
    runs = NamedTuple[]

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
            if tier == "B"
                [m
                 for m in TIER_B_PIC_METHOD_ORDER if isfile(joinpath(combo_dir, "$(m).h5"))]
            else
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
            end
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
    run_plot_plan(opts; io = stdout) -> Vector{String}

Render all requested individual, overview, and cross-trigger static diagnostic figures
described by `opts`, returning the list of written PNG and PDF paths.
"""
function run_plot_plan(opts; io::IO = stdout)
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
                    @sprintf("[%s %s_%s] plotting %d runs (fmax=%.4g)",
                        case_name, tier, trigger, length(runs), fmax_global))
                flush(io)

                if !opts.no_individual
                    ind_dir = joinpath(out_dir, "individual")
                    mkpath(ind_dir)
                    for r in runs
                        prefix = joinpath(ind_dir, "$(output_stem(r))_diagnostics")
                        png_p, pdf_p = render_individual_diagnostics(r, prefix;
                            fmax = fmax_global)
                        push!(written, png_p, pdf_p)
                        println(io, "  wrote $png_p and $pdf_p")
                        flush(io)
                    end
                end

                if !opts.no_overview
                    for (name, fn) in (
                        ("overview_conservation", render_overview_conservation),
                        ("overview_symplecticity", render_overview_symplecticity),
                        ("overview_physics", render_overview_physics),
                        ("overview_sampling", render_overview_sampling))
                        prefix = joinpath(out_dir, name)
                        png_p, pdf_p = fn(runs, prefix)
                        push!(written, png_p, pdf_p)
                        println(io, "  wrote $png_p and $pdf_p")
                        flush(io)
                    end
                end
            end

            if !opts.no_trigger_comparison
                fixed_runs = discover_runs(opts.runs_dir, case_name, tier, "fixed";
                    methods = opts.methods)
                adaptive_runs = discover_runs(opts.runs_dir, case_name, tier, "adaptive";
                    methods = opts.methods)
                fixed_pic = [r for r in fixed_runs if !is_continuum_run(r)]
                adaptive_pic = [r for r in adaptive_runs if !is_continuum_run(r)]
                if !isempty(fixed_pic) && !isempty(adaptive_pic)
                    common = intersect([r.method for r in fixed_pic],
                        [r.method for r in adaptive_pic])
                    if !isempty(common)
                        found_any = true
                        tc_prefix = joinpath(opts.results_dir, case_name,
                            "$(tier)_trigger_comparison")
                        png_p, pdf_p = render_trigger_comparison(
                            fixed_pic, adaptive_pic, tc_prefix)
                        push!(written, png_p, pdf_p)
                        println(io, "  wrote $png_p and $pdf_p")
                        flush(io)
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
    opts = parse_plot_args(args)
    run_plot_plan(opts; io)
end

if abspath(PROGRAM_FILE) == @__FILE__
    main(ARGS)
end
