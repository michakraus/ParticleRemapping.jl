# Extension runners for realistic long-time 1D1V Vlasov–Poisson PIC benchmarks and continuum
# reference runs (`run_realistic_pic`, `run_continuum_reference`).

function _particle_histogram_f32(x::AbstractVector{Float64}, v::AbstractVector{Float64},
        w::AbstractVector{Float64}, L::Float64, V::Float64, nx::Int, nv::Int)
    F = zeros(Float64, nx, nv)
    hx = L / nx
    hv = 2.0 * V / nv
    inv_cell = inv(hx * hv)
    @inbounds for a in eachindex(x, v, w)
        xa = x[a]
        va = v[a]
        wa = w[a]
        (isfinite(xa) && isfinite(va) && isfinite(wa)) || continue
        abs(va) <= V || continue
        xw = mod(xa, L)
        ix = clamp(floor(Int, xw / hx) + 1, 1, nx)
        iv = clamp(floor(Int, (va + V) / hv) + 1, 1, nv)
        F[ix, iv] += wa
    end
    F .*= inv_cell
    Float32.(F)
end

function _kish_n_eff(w::AbstractVector{Float64})
    isempty(w) && return 0.0
    wmax = maximum(abs, w)
    isfinite(wmax) || return NaN
    wmax > 0.0 || return 0.0
    s1 = 0.0
    s2 = 0.0
    @inbounds for wa in w
        ws = wa / wmax
        s1 += ws
        s2 += ws * ws
    end
    s2 > 0.0 ? (s1 * s1) / s2 : 0.0
end

function _tangent_step_scale(u::AbstractVector{Float64}, mw::AbstractVector{Float64},
        N::Int)
    pos_nrm = norm(@view u[1:N])
    vel_max = 0.0
    @inbounds for a in 1:N
        mwa = mw[a]
        up = u[N + a]
        if mwa != 0.0
            dva = abs(up / mwa)
            isfinite(dva) || return dva
            dva > vel_max && (vel_max = dva)
        end
    end
    vel_nrm = 0.0
    if vel_max > 0.0
        vel_sq = 0.0
        @inbounds for a in 1:N
            mwa = mw[a]
            if mwa != 0.0
                dv = (u[N + a] / mwa) / vel_max
                vel_sq += dv * dv
            end
        end
        vel_nrm = vel_max * sqrt(vel_sq)
    end
    max(pos_nrm, vel_nrm)
end

# Propagate cumulative canonical tangent pairs `(U_j, W_j)` through one closed-loop remap
# Jacobian `DΦ` via central directional finite differences scaled so both `‖δx‖` and `‖δv‖`
# stay at most `ε`, returning the updated maximum normalised symplectic 2-form defect.
function _advance_cumulative_symp!(pairs_cur, ω0s, denoms, method, before::Markers,
        ε::Float64 = 1e-6)
    N = length(before)
    d = 2N
    if isempty(pairs_cur) || length(pairs_cur[1][1]) != d
        return NaN
    end
    # GaugeRezoning preserves every marker's canonical coordinates (x, p) identically on any
    # successful remap, so its closed-loop canonical Jacobian is the identity DΦ = I.
    if method isa ParticleRemapping.GaugeRezoning
        max_def = 0.0
        for j in eachindex(pairs_cur)
            u, w = pairs_cur[j]
            ω_cur = ParticleRemapping.symplectic_2form(u, w)
            isfinite(ω_cur) || return NaN
            def = abs(ω_cur - ω0s[j]) / denoms[j]
            isfinite(def) || return NaN
            def > max_def && (max_def = def)
        end
        return max_def
    end
    z0 = pack(before.x, momentum(before))
    all(isfinite, z0) || return NaN
    mw = Float64.(before.m .* before.w)
    Φ = ParticleRemapping._closed_loop_canonical_map(method, before)
    zp = Vector{Float64}(undef, d)
    zm = Vector{Float64}(undef, d)
    max_def = 0.0

    for j in eachindex(pairs_cur)
        u, w = pairs_cur[j]
        su = _tangent_step_scale(u, mw, N)
        sw = _tangent_step_scale(w, mw, N)
        if !(isfinite(su) && isfinite(sw))
            return NaN
        end

        u_new = zeros(Float64, d)
        if su > 0.0
            step_u = ε / su
            @. zp = z0 + step_u * u
            @. zm = z0 - step_u * u
            fp = Φ(zp)
            fm = Φ(zm)
            if length(fp) != d || length(fm) != d || !all(isfinite, fp) ||
               !all(isfinite, fm)
                return NaN
            end
            ParticleRemapping._central_diff_scaled!(u_new, fp, fm, ε, su)
        end

        w_new = zeros(Float64, d)
        if sw > 0.0
            step_w = ε / sw
            @. zp = z0 + step_w * w
            @. zm = z0 - step_w * w
            gp = Φ(zp)
            gm = Φ(zm)
            if length(gp) != d || length(gm) != d || !all(isfinite, gp) ||
               !all(isfinite, gm)
                return NaN
            end
            ParticleRemapping._central_diff_scaled!(w_new, gp, gm, ε, sw)
        end

        pairs_cur[j] = (u_new, w_new)
        ω_cur = ParticleRemapping.symplectic_2form(u_new, w_new)
        isfinite(ω_cur) || return NaN
        def = abs(ω_cur - ω0s[j]) / denoms[j]
        isfinite(def) || return NaN
        def > max_def && (max_def = def)
    end
    max_def
end

function _checked_positive_count(num::Float64, den::Float64, label::String)
    q = num / den
    isfinite(q) && q <= Float64(typemax(Int) ÷ 2) || throw(ArgumentError(
        "$label count $num / $den = $q is not finite or exceeds Int range"))
    max(1, round(Int, q))
end

function _check_realistic_pic_options(case::ParticleRemapping.RealisticPICCase,
        save_dt::Real, wall_time_limit::Real, n_hist_x::Integer, n_hist_v::Integer,
        symp_pairs::Integer, symp_every::Integer, n_modes::Integer)
    case.nx >= 4 || throw(ArgumentError(
        "run_realistic_pic needs case.nx >= 4, got nx = $(case.nx)"))
    isfinite(save_dt) && save_dt > 0 || throw(ArgumentError(
        "run_realistic_pic needs finite save_dt > 0, got save_dt = $save_dt"))
    isfinite(wall_time_limit) && wall_time_limit >= 0 || throw(ArgumentError(
        "run_realistic_pic needs finite wall_time_limit >= 0, got wall_time_limit = $wall_time_limit"))
    1 <= n_hist_x <= typemax(Int) || throw(ArgumentError(
        "run_realistic_pic needs n_hist_x >= 1, got n_hist_x = $n_hist_x"))
    1 <= n_hist_v <= typemax(Int) || throw(ArgumentError(
        "run_realistic_pic needs n_hist_v >= 1, got n_hist_v = $n_hist_v"))
    1 <= symp_pairs <= typemax(Int) || throw(ArgumentError(
        "run_realistic_pic needs symp_pairs >= 1, got symp_pairs = $symp_pairs"))
    0 <= symp_every <= typemax(Int) || throw(ArgumentError(
        "run_realistic_pic needs symp_every >= 0, got symp_every = $symp_every"))
    1 <= n_modes <= typemax(Int) || throw(ArgumentError(
        "run_realistic_pic needs n_modes >= 1, got n_modes = $n_modes"))
end

function _wrap_x_f32(x::AbstractVector{Float64}, L::Float64)
    out = Vector{Float32}(undef, length(x))
    @inbounds for a in eachindex(x)
        xa = x[a]
        if isfinite(xa)
            xf = Float32(mod(xa, L))
            out[a] = (xf < 0.0f0 || xf >= L) ? 0.0f0 : xf
        else
            out[a] = NaN32
        end
    end
    out
end

function _record_realistic_frame!(hist, k::Int, Wk::Float64, field, x::Vector{Float64},
        v::Vector{Float64}, w::Vector{Float64}, m::Float64, cum_symp::Float64,
        E_buf::Vector{Float64})
    L = hist.L
    V = hist.V
    hL = L / 2.0
    x_box = periodic_wrap.(x .- hL, hL)
    mk = Markers(x_box, v, w, m)
    M_k = Float64(sum(w))
    P_k = Float64(total_momentum(mk))
    K_k = Float64(kinetic_energy(mk))
    E_k = K_k + Wk

    # Evaluate electric field on x_eval using the freshly updated field.
    field(E_buf, hist.x_eval)
    push!(hist.E_frames, copy(E_buf))
    push!(hist.f_frames,
        _particle_histogram_f32(x, v, w, L, V, hist.n_hist_x, hist.n_hist_v))
    push!(hist.t, k * hist.dt)
    push!(hist.mass, M_k)
    push!(hist.momentum, P_k)
    push!(hist.energy_kin, K_k)
    push!(hist.energy_pot, Wk)
    push!(hist.energy, E_k)
    push!(hist.n_eff, _kish_n_eff(w))
    st = phase_cell_statistics(x_box, v; gx = hist.gx_diag, gv = hist.gv_diag,
        Lx = hL, Vmax = V)
    push!(hist.empty_cell_frac, st.empty / (hist.gx_diag * hist.gv_diag))
    push!(hist.cell_rstd, Float64(st.rstd))
    push!(hist.outside_count, count(va -> !(abs(va) <= V), v))
    push!(hist.max_v, isempty(v) ? 0.0 : Float64(maximum(abs, v)))
    push!(hist.modes, _mode_amplitudes(x, w, L, hist.n_modes))
    push!(hist.symp_cumulative, cum_symp)
    if hist.save_particles
        push!(hist.x_frames, _wrap_x_f32(x, L))
        push!(hist.v_frames, Float32.(v))
        push!(hist.w_frames, Float32.(w))
    end
    nothing
end

function _run_realistic_pic_impl(case::ParticleRemapping.RealisticPICCase, method,
        label::String, trigger::ParticleRemapping.AbstractRemapTrigger,
        save_dt::Float64, wall_time_limit::Float64, n_hist_x::Int, n_hist_v::Int,
        symp_pairs::Int, symp_every::Int, track_cumulative_symp::Bool, n_modes::Int,
        save_particles::Bool)
    L = case.L
    V = case.V
    hL = L / 2.0
    dt = case.dt
    tfinal = case.tfinal
    steps = _checked_positive_count(tfinal, dt, "run_realistic_pic: steps")
    save_every = _checked_positive_count(save_dt, dt, "run_realistic_pic: save_every")

    x_eval = collect(range(0.0, L; length = n_hist_x + 1)[1:n_hist_x])
    v_eval = n_hist_v == 1 ? [0.0] : collect(range(-V, V; length = n_hist_v))

    x = Float64.(case.markers.x) .+ hL
    v = Float64.(case.markers.v)
    w = Float64.(case.markers.w)
    m = Float64(case.markers.m)
    a = zeros(Float64, length(x))
    PS = VlasovMethods.PoissonSolvers
    field = PoissonField(PS.Potential(PS.PeriodicBasisSpline((0.0, L), 4, case.nx)))
    E_buf = Vector{Float64}(undef, n_hist_x)

    gx_diag = trigger isa ParticleRemapping.AdaptiveDistortionTrigger ? trigger.gx : 16
    gv_diag = trigger isa ParticleRemapping.AdaptiveDistortionTrigger ? trigger.gv : 16

    hist = (;
        t = Float64[],
        f_frames = Matrix{Float32}[],
        E_frames = Vector{Float64}[],
        mass = Float64[],
        momentum = Float64[],
        energy_kin = Float64[],
        energy_pot = Float64[],
        energy = Float64[],
        n_eff = Float64[],
        empty_cell_frac = Float64[],
        cell_rstd = Float64[],
        outside_count = Int[],
        max_v = Float64[],
        modes = Vector{Float64}[],
        symp_cumulative = Float64[],
        x_frames = Vector{Float32}[],
        v_frames = Vector{Float32}[],
        w_frames = Vector{Float32}[],
        save_particles,
        L, V, dt, x_eval, n_hist_x, n_hist_v, n_modes, gx_diag, gv_diag)

    # Initialise weight-scaled cumulative tangent pairs for symp_cumulative tracking.
    cum_pairs = track_cumulative_symp ?
                ParticleRemapping._weight_scaled_tangent_pairs(
        Float64, m .* w, symp_pairs, case.seed) :
                Tuple{Vector{Float64}, Vector{Float64}}[]
    cum_ω0 = [ParticleRemapping.symplectic_2form(u, wp) for (u, wp) in cum_pairs]
    cum_denoms = [max(abs(ω0), norm(u) * norm(wp))
                  for (ω0, (u, wp)) in zip(cum_ω0, cum_pairs)]
    cum_symp = track_cumulative_symp ? 0.0 : NaN

    W0 = Float64(_fresh_energy(field, x, w, 0.0))
    _record_realistic_frame!(hist, 0, W0, field, x, v, w, m, cum_symp, E_buf)

    remaps = NamedTuple[]
    time_push = 0.0
    time_remap = 0.0
    last_remap_step = 0
    status = :success
    error_class = nothing
    error_message = nothing
    failed_at = nothing

    wall_start = time_ns()
    for k in 1:steps
        time_push += @elapsed full_leapfrog_step!(x, v, a, w, field, dt, (k - 0.5) * dt)
        coords_ok = all(isfinite, x) && all(isfinite, v)
        half_field_ok = coords_ok && isfinite(energy(field))
        if !coords_ok || !half_field_ok
            status = :failure
            error_class = "NonFiniteField"
            error_message = "non-finite state or field energy after step $k"
            failed_at = k
            break
        end

        t_k = k * dt
        need_save = (k % save_every == 0) || (k == steps)
        do_remap = false
        x_box_check = Float64[]
        if method !== nothing
            x_box_check = periodic_wrap.(x .- hL, hL)
            mk_check = Markers(x_box_check, v, w, m)
            do_remap = ParticleRemapping.should_remap(
                trigger, k, t_k, last_remap_step, mk_check, L, V)
        end

        recorded_k = false
        if do_remap
            before = Markers(x_box_check, copy(v), copy(w); m)
            W_before = Float64(_fresh_energy(field, x, w, t_k))
            K_before = Float64(kinetic_energy(before))
            E_before = K_before + W_before
            if !isfinite(W_before)
                status = :failure
                error_class = "NonFiniteField"
                error_message = "non-finite field energy before remap at step $k"
                failed_at = k
                break
            end

            t_rm_start = time_ns()
            result = try
                remap(method, before)
            catch e
                e isa _REMAP_FAILURES || rethrow()
                status = :failure
                error_class = string(nameof(typeof(e)))
                error_message = sprint(showerror, e)
                failed_at = k
                nothing
            end
            rm_elapsed = (time_ns() - t_rm_start) * 1e-9
            time_remap += rm_elapsed

            if result === nothing
                break
            end

            after = result.markers
            n_bad = count(.!(isfinite.(after.x) .& isfinite.(after.v) .&
            isfinite.(after.w)))
            if n_bad > 0
                status = :failure
                error_class = "NonFiniteResult"
                error_message = "$n_bad of $(length(after)) markers have a non-finite " *
                                "position, velocity or weight after the remap"
                failed_at = k
                break
            end

            x_new = Float64.(after.x) .+ hL
            v_new = Vector{Float64}(after.v)
            w_new = Vector{Float64}(after.w)
            W_after = Float64(_fresh_energy(field, x_new, w_new, t_k))
            if !isfinite(W_after)
                status = :failure
                error_class = "NonFiniteField"
                error_message = "non-finite field energy after remap at step $k"
                failed_at = k
                break
            end

            K_after = Float64(kinetic_energy(after))
            E_after = K_after + W_after
            dK = K_after - K_before
            dW = W_after - W_before
            dE = E_after - E_before
            remap_idx = length(remaps) + 1
            defects = if symp_every > 0 && (remap_idx - 1) % symp_every == 0
                ParticleRemapping.remap_symplecticity_defects(
                    method, before, result; n_pairs = symp_pairs, seed = k)
            else
                (; open_loop = NaN, closed_loop = NaN)
            end
            if track_cumulative_symp
                cum_symp = _advance_cumulative_symp!(
                    cum_pairs, cum_ω0, cum_denoms, method, before)
            end
            outside_after = count(va -> !(abs(va) <= V), after.v)

            x = x_new
            v = v_new
            w = w_new
            length(a) == length(x) || (a = zeros(Float64, length(x)))
            last_remap_step = k
            push!(remaps,
                (; step = k, t = t_k, time = rm_elapsed, dK, dW, dE,
                    symp_open_loop = defects.open_loop,
                    symp_closed_loop = defects.closed_loop, outside_after))
            if need_save
                _record_realistic_frame!(
                    hist, k, W_after, field, x, v, w, m, cum_symp, E_buf)
                recorded_k = true
            end
        elseif need_save
            Wk = Float64(_fresh_energy(field, x, w, t_k))
            if !isfinite(Wk)
                status = :failure
                error_class = "NonFiniteField"
                error_message = "non-finite field energy after step $k"
                failed_at = k
                break
            end
            _record_realistic_frame!(hist, k, Wk, field, x, v, w, m, cum_symp, E_buf)
            recorded_k = true
        end

        solver_elapsed = time_push + time_remap
        if solver_elapsed >= wall_time_limit
            if !recorded_k
                Wk = Float64(_fresh_energy(field, x, w, t_k))
                if isfinite(Wk)
                    _record_realistic_frame!(
                        hist, k, Wk, field, x, v, w, m, cum_symp, E_buf)
                end
            end
            status = :timeout
            error_class = "WallTimeLimit"
            error_message = "solver time limit ($(wall_time_limit) s) exceeded after step $k"
            failed_at = k
            break
        end
    end
    wall_seconds = (time_ns() - wall_start) * 1e-9

    nf = length(hist.t)
    f_arr = Array{Float32, 3}(undef, n_hist_x, n_hist_v, nf)
    E_mat = Matrix{Float64}(undef, n_hist_x, nf)
    mode_mat = Matrix{Float64}(undef, nf, n_modes)
    for j in 1:nf
        f_arr[:, :, j] .= hist.f_frames[j]
        E_mat[:, j] .= hist.E_frames[j]
        mode_mat[j, :] .= hist.modes[j]
    end

    particles_x, particles_v, particles_w = if save_particles && nf > 0
        N_max = maximum(length, hist.x_frames; init = 0)
        if N_max > 0
            px = fill(NaN32, N_max, nf)
            pv = fill(NaN32, N_max, nf)
            pw = fill(NaN32, N_max, nf)
            for j in 1:nf
                nj = length(hist.x_frames[j])
                px[1:nj, j] .= hist.x_frames[j]
                pv[1:nj, j] .= hist.v_frames[j]
                pw[1:nj, j] .= hist.w_frames[j]
            end
            (px, pv, pw)
        else
            (zeros(Float32, 0, 0), zeros(Float32, 0, 0), zeros(Float32, 0, 0))
        end
    else
        (zeros(Float32, 0, 0), zeros(Float32, 0, 0), zeros(Float32, 0, 0))
    end

    M0 = hist.mass[1]
    P0 = hist.momentum[1]
    E0 = hist.energy[1]
    Ekin0 = hist.energy_kin[1]
    rel_mass = abs.(hist.mass .- M0) ./ max(abs(M0), 1e-16)
    v_th = M0 > 0.0 && Ekin0 > 0.0 ? sqrt(2.0 * Ekin0 / M0) : 1.0
    P_scale = abs(P0) > 1e-2 * abs(M0) * v_th ? abs(P0) : max(abs(M0) * v_th, 1e-16)
    rel_momentum = abs.(hist.momentum .- P0) ./ P_scale
    rel_energy = abs.(hist.energy .- E0) ./ max(abs(E0), 1e-16)

    (; case_name = case.name, case.title, method = label, N = length(case.markers),
        case.nx, dt, tfinal, steps, save_dt, L, V, case.k, case.gamma_analytic,
        status, error_class, error_message, failed_at, wall_seconds, time_push, time_remap,
        t = hist.t, x_eval, v_eval, f = f_arr, E = E_mat,
        mass = hist.mass, momentum = hist.momentum, energy_kin = hist.energy_kin,
        energy_pot = hist.energy_pot, energy = hist.energy,
        rel_mass, rel_momentum, rel_energy,
        n_eff = hist.n_eff, empty_cell_frac = hist.empty_cell_frac,
        cell_rstd = hist.cell_rstd, outside_count = hist.outside_count, max_v = hist.max_v,
        mode_spectrum = mode_mat, symp_cumulative = hist.symp_cumulative, remaps,
        particles_x, particles_v, particles_w,
        julia = string(VERSION), package = string(pkgversion(ParticleRemapping)),
        vlasovmethods = string(pkgversion(VlasovMethods)))
end

function ParticleRemapping.run_realistic_pic(case::ParticleRemapping.RealisticPICCase,
        method_key::Symbol;
        trigger::ParticleRemapping.AbstractRemapTrigger = ParticleRemapping.FixedCadenceTrigger(20),
        save_dt::Real = 0.5, wall_time_limit::Real = 300.0, n_hist_x::Integer = 64,
        n_hist_v::Integer = 128, symp_pairs::Integer = 4, symp_every::Integer = 1,
        track_cumulative_symp::Bool = true, n_modes::Integer = 4,
        save_particles::Bool = false)
    _check_realistic_pic_options(case, save_dt, wall_time_limit, n_hist_x, n_hist_v,
        symp_pairs, symp_every, n_modes)
    method = ParticleRemapping.realistic_pic_method(method_key, case)
    _run_realistic_pic_impl(case, method, string(method_key), trigger, Float64(save_dt),
        Float64(wall_time_limit), Int(n_hist_x), Int(n_hist_v), Int(symp_pairs),
        Int(symp_every), track_cumulative_symp, Int(n_modes), save_particles)
end

function ParticleRemapping.run_realistic_pic(case::ParticleRemapping.RealisticPICCase,
        method::AbstractRemap;
        trigger::ParticleRemapping.AbstractRemapTrigger = ParticleRemapping.FixedCadenceTrigger(20),
        save_dt::Real = 0.5, wall_time_limit::Real = 300.0, n_hist_x::Integer = 64,
        n_hist_v::Integer = 128, symp_pairs::Integer = 4, symp_every::Integer = 1,
        track_cumulative_symp::Bool = true, n_modes::Integer = 4,
        save_particles::Bool = false,
        label = string(nameof(typeof(method))))
    _check_realistic_pic_options(case, save_dt, wall_time_limit, n_hist_x, n_hist_v,
        symp_pairs, symp_every, n_modes)
    _run_realistic_pic_impl(case, method, string(label), trigger, Float64(save_dt),
        Float64(wall_time_limit), Int(n_hist_x), Int(n_hist_v), Int(symp_pairs),
        Int(symp_every), track_cumulative_symp, Int(n_modes), save_particles)
end

# ---------------------------------------------------------------------------------------------
# Continuum reference runners (`:grid_arakawa` on VlasovMethods 0.6+, `:spline_galerkin`
# conditionally when `GalerkinMidpoint` is defined)
# ---------------------------------------------------------------------------------------------

function _grid_electric_field(phi::AbstractVector{Float64}, hx::Float64)
    nx = length(phi)
    E = Vector{Float64}(undef, nx)
    inv2hx = inv(2.0 * hx)
    @inbounds for i in 1:nx
        ip = i == nx ? 1 : i + 1
        im = i == 1 ? nx : i - 1
        E[i] = -(phi[ip] - phi[im]) * inv2hx
    end
    E
end

function _masked_boltzmann_entropy(F::AbstractMatrix, wx::AbstractVector{Float64},
        wv::AbstractVector{Float64})
    s = 0.0
    @inbounds for j in axes(F, 2)
        wvj = wv[j]
        for i in axes(F, 1)
            fij = Float64(F[i, j])
            fij > 0.0 && (s -= wx[i] * wvj * fij * log(fij))
        end
    end
    s
end

function _continuum_time_grid(tfinal::Float64, dt::Float64, save_dt::Float64;
        cfl_dt::Float64 = Inf)
    nframes_minus_1 = _checked_positive_count(tfinal, save_dt,
        "run_continuum_reference: frames")
    actual_save_dt = tfinal / nframes_minus_1
    t_save = collect(0:nframes_minus_1) .* actual_save_dt
    target_dt = min(dt, cfl_dt)
    q_sub = actual_save_dt / target_dt - 1e-12
    isfinite(q_sub) && q_sub <= Float64(typemax(Int) ÷ 2) || throw(ArgumentError(
        "run_continuum_reference: substeps $actual_save_dt / $target_dt exceeds Int range"))
    nsub = max(1, ceil(Int, q_sub))
    dt_eff = actual_save_dt / nsub
    widemul(nframes_minus_1, nsub) <= typemax(Int) || throw(ArgumentError(
        "run_continuum_reference: total steps $nframes_minus_1 * $nsub exceeds Int range"))
    nsteps = nframes_minus_1 * nsub
    (; t_save, nsub, dt_eff, nsteps)
end

function _continuum_buffers(nx::Int, nv::Int, nf::Int)
    (; f_arr = zeros(Float32, nx, nv, nf),
        E_mat = zeros(Float64, nx, nf),
        mass = zeros(Float64, nf),
        momentum = zeros(Float64, nf),
        energy_kin = zeros(Float64, nf),
        energy_pot = zeros(Float64, nf),
        energy = zeros(Float64, nf),
        casimir_l2 = zeros(Float64, nf),
        entropy_boltzmann = zeros(Float64, nf))
end

function _continuum_result(case::ParticleRemapping.RealisticPICCase, solver::Symbol,
        t_save, x_eval, v_eval, buf, last_frame::Int, wall_seconds::Float64,
        status::Symbol, dt_eff::Float64, nsteps::Int, nx::Int, nv::Int)
    r = 1:last_frame
    (; case_name = case.name, case.title, solver,
        t = t_save[r], x_eval, v_eval,
        f = buf.f_arr[:, :, r], E = buf.E_mat[:, r],
        mass = buf.mass[r], momentum = buf.momentum[r],
        energy_kin = buf.energy_kin[r], energy_pot = buf.energy_pot[r],
        energy = buf.energy[r], casimir_l2 = buf.casimir_l2[r],
        entropy_boltzmann = buf.entropy_boltzmann[r],
        wall_seconds, status, dt = dt_eff, nsteps, nx, nv, case.L, case.V,
        case.k, case.gamma_analytic,
        julia = string(VERSION), package = string(pkgversion(ParticleRemapping)),
        vlasovmethods = string(pkgversion(VlasovMethods)))
end

function _run_grid_arakawa_reference(case::ParticleRemapping.RealisticPICCase, nx::Int,
        nv::Int, dt::Float64, save_dt::Float64)
    L, V, tfinal = case.L, case.V, case.tfinal
    tg = _continuum_time_grid(tfinal, dt, save_dt; cfl_dt = 1.8 * (L / nx) / V)
    t_save, nsub, dt_eff, nsteps = tg.t_save, tg.nsub, tg.dt_eff, tg.nsteps

    PS = VlasovMethods.PoissonSolvers
    basis = PS.FFTWBasis((0.0, L), nx)
    x_eval = collect(Float64, basis.xgrid[1:nx])
    v_eval = collect(range(-V, V; length = nv))
    values = [Float64(case.f(xi, vj)) for xi in x_eval, vj in v_eval]
    dist = VlasovMethods.GridDistribution(values, (0.0, L), (-V, V))
    model = VlasovMethods.VlasovPoisson(dist, PS.Potential(basis))
    hx = Float64(step(dist.x))
    hv = Float64(step(dist.v))
    wx = fill(hx, nx)
    wv = fill(hv, nv)
    G = model.work

    GI = VlasovMethods.GeometricIntegrators
    int = VlasovMethods.GeometricIntegrator(
        model, (0.0, tfinal), dt_eff, GI.RK4();
        closure = VlasovMethods.PeriodicVelocityClosure())
    prob = int.equation
    solstep = GI.GeometricIntegratorsBase.solutionstep(
        int.integrator, GI.GeometricEquations.initialstate(prob))

    nf = length(t_save)
    buf = _continuum_buffers(nx, nv, nf)

    function record!(k::Int, F::AbstractMatrix)
        ρ = zeros(Float64, nx)
        @inbounds for j in 1:nv, i in 1:nx

            ρ[i] += hv * Float64(F[i, j])
        end
        ϕ = G * ρ
        E_vec = _grid_electric_field(Float64.(ϕ), hx)
        M = 0.0
        P = 0.0
        Ekin = 0.0
        C2 = 0.0
        cell_area = hx * hv
        @inbounds for j in 1:nv
            vj = v_eval[j]
            v2 = 0.5 * vj * vj
            for i in 1:nx
                fij = Float64(F[i, j])
                M += cell_area * fij
                P += cell_area * vj * fij
                Ekin += cell_area * v2 * fij
                C2 += 0.5 * cell_area * fij * fij
            end
        end
        Epot = 0.5 * hx * dot(ρ, ϕ)
        H = Ekin + Epot
        buf.f_arr[:, :, k] .= Float32.(F)
        buf.E_mat[:, k] .= E_vec
        buf.mass[k] = M
        buf.momentum[k] = P
        buf.energy_kin[k] = Ekin
        buf.energy_pot[k] = Epot
        buf.energy[k] = H
        buf.casimir_l2[k] = C2
        buf.entropy_boltzmann[k] = _masked_boltzmann_entropy(F, wx, wv)
        isfinite(H) && all(isfinite, F)
    end

    ok = record!(1, reshape(solstep.q, nx, nv))
    status = ok ? :success : :failure
    last_frame = ok ? 1 : 0
    wall_start = time_ns()
    step_idx = 0
    if ok
        for fidx in 2:nf
            for _ in 1:nsub
                GI.reset!(solstep, step_idx * dt_eff)
                GI.integrate!(solstep, int.integrator)
                step_idx += 1
            end
            ok = record!(fidx, reshape(solstep.q, nx, nv))
            if !ok
                status = :failure
                break
            end
            last_frame = fidx
        end
    end
    wall_seconds = (time_ns() - wall_start) * 1e-9

    _continuum_result(case, :grid_arakawa, t_save, x_eval, v_eval, buf, last_frame,
        wall_seconds, status, dt_eff, nsteps, nx, nv)
end

function _eval_spline_matrices(xb, vb, x_eval::Vector{Float64}, v_eval::Vector{Float64})
    Bx = zeros(Float64, length(x_eval), SimpleSplines.nbasis(xb))
    Bv = zeros(Float64, length(v_eval), SimpleSplines.nbasis(vb))
    bx_buf = zeros(Float64, SimpleSplines.local_width(xb))
    bv_buf = zeros(Float64, SimpleSplines.local_width(vb))
    for (i, x) in enumerate(x_eval)
        j0 = SimpleSplines.evaluate_all!(bx_buf, xb, x, 0)
        for (t, val) in pairs(bx_buf)
            iszero(val) && continue
            Bx[i, SimpleSplines.basis_index(xb, j0 + t - 1)] = val
        end
    end
    for (i, v) in enumerate(v_eval)
        j0 = SimpleSplines.evaluate_all!(bv_buf, vb, v, 0)
        for (t, val) in pairs(bv_buf)
            iszero(val) && continue
            Bv[i, SimpleSplines.basis_index(vb, j0 + t - 1)] = val
        end
    end
    Bx, Bv
end

function _eval_spline_electric_field(xb, phi_hat::AbstractVector, x_eval::Vector{Float64})
    E = zeros(Float64, length(x_eval))
    buf = zeros(Float64, SimpleSplines.local_width(xb))
    for (i, x) in enumerate(x_eval)
        j0 = SimpleSplines.evaluate_all!(buf, xb, x, 1)
        dphi = 0.0
        for (t, val) in pairs(buf)
            iszero(val) && continue
            dphi += phi_hat[SimpleSplines.basis_index(xb, j0 + t - 1)] * val
        end
        E[i] = -dphi
    end
    E
end

function _run_spline_galerkin_reference(case::ParticleRemapping.RealisticPICCase, nx::Int,
        nv::Int, dt::Float64, save_dt::Float64)
    isdefined(VlasovMethods, :GalerkinMidpoint) || throw(ArgumentError(
        "run_continuum_reference(:spline_galerkin) requires VlasovMethods with " *
        "GalerkinMidpoint (not defined in VlasovMethods $(pkgversion(VlasovMethods))); " *
        "use solver = :grid_arakawa or a VlasovMethods build with GalerkinMidpoint"))

    L, V, tfinal = case.L, case.V, case.tfinal
    tg = _continuum_time_grid(tfinal, dt, save_dt)
    t_save, nsub, dt_eff, nsteps = tg.t_save, tg.nsub, tg.dt_eff, tg.nsteps

    x_eval = collect(range(0.0, L; length = nx + 1)[1:nx])
    v_eval = collect(range(-V, V; length = nv))

    ncv = max(4, nv - 3)
    xb = SimpleSplines.PeriodicBSplineBasis(SimpleSplines.UniformMesh(nx, (0.0, L)), 3)
    vb = SimpleSplines.BSplineBasis(
        SimpleSplines.UniformMesh(ncv, (-V, V)), 3, SimpleSplines.Free())

    TensorSplineDistribution = getproperty(VlasovMethods, :TensorSplineDistribution)
    SplineFactorSpace = getproperty(VlasovMethods, :SplineFactorSpace)
    GalerkinMidpoint = getproperty(VlasovMethods, :GalerkinMidpoint)
    ShiftedKineticEnergy = getproperty(VlasovMethods, :ShiftedKineticEnergy)
    _midpoint_step = getproperty(VlasovMethods, :_midpoint_step)
    _spline_load = getproperty(VlasovMethods, :_spline_load)
    _load_potential = getproperty(VlasovMethods, :_load_potential)
    _tensor_values = getproperty(VlasovMethods, :_tensor_values)

    PS = VlasovMethods.PoissonSolvers
    dist = TensorSplineDistribution(xb, vb, case.f)
    space = SplineFactorSpace(xb, vb)
    model = VlasovMethods.VlasovPoisson(dist, PS.Potential(xb);
        energy_gauge = ShiftedKineticEnergy())
    gm = GalerkinMidpoint(model, (0.0, tfinal), dt_eff; tol = 1e-12, max_iterations = 30)

    xq, vq = dist.xquadrature, dist.vquadrature
    Bx, Bv = _eval_spline_matrices(dist.xbasis, dist.vbasis, x_eval, v_eval)
    ix = collect(Float64, SimpleSplines.basis_integrals(xq))
    iv = collect(Float64, SimpleSplines.basis_integrals(vq))
    vq_nodes = SimpleSplines.quadrature_nodes(vq)
    vq_weights = SimpleSplines.quadrature_weights(vq)
    V0 = SimpleSplines.basis_values(vq, 0)
    iv_v = collect(Float64, V0 * (vq_weights .* vq_nodes))
    iv_v2 = collect(Float64, V0 * (vq_weights .* (0.5 .* vq_nodes .^ 2)))
    wx_q = collect(Float64, SimpleSplines.quadrature_weights(xq))
    wv_q = collect(Float64, vq_weights)

    nf = length(t_save)
    buf = _continuum_buffers(nx, nv, nf)

    function record!(k::Int, A::AbstractMatrix)
        load = _spline_load(model, A)
        phi_hat = _load_potential(model, load)
        E_vec = _eval_spline_electric_field(dist.xbasis, phi_hat, x_eval)
        M = dot(ix, A * iv)
        P = dot(ix, A * iv_v)
        Ekin = dot(ix, A * iv_v2)
        Epot = 0.5 * dot(phi_hat, load)
        H_cons = Ekin + Epot - 0.5 * V^2 * M
        C2 = 0.5 * abs2(norm(space.Ux * A * space.Uv'))
        f_quad, _, _ = _tensor_values(dist, A)
        S_B = _masked_boltzmann_entropy(f_quad, wx_q, wv_q)
        F_eval = Bx * A * transpose(Bv)
        buf.f_arr[:, :, k] .= Float32.(F_eval)
        buf.E_mat[:, k] .= E_vec
        buf.mass[k] = M
        buf.momentum[k] = P
        buf.energy_kin[k] = Ekin
        buf.energy_pot[k] = Epot
        buf.energy[k] = H_cons
        buf.casimir_l2[k] = C2
        buf.entropy_boltzmann[k] = S_B
        isfinite(H_cons) && all(isfinite, F_eval)
    end

    A = copy(dist.coefficients)
    ok = record!(1, A)
    status = ok ? :success : :failure
    last_frame = ok ? 1 : 0
    wall_start = time_ns()
    step_idx = 0
    if ok
        for fidx in 2:nf
            for _ in 1:nsub
                step_idx += 1
                A = _midpoint_step(gm, A, step_idx)
            end
            ok = record!(fidx, A)
            if !ok
                status = :failure
                break
            end
            last_frame = fidx
        end
    end
    wall_seconds = (time_ns() - wall_start) * 1e-9

    _continuum_result(case, :spline_galerkin, t_save, x_eval, v_eval, buf, last_frame,
        wall_seconds, status, dt_eff, nsteps, nx, nv)
end

function ParticleRemapping.run_continuum_reference(
        case::ParticleRemapping.RealisticPICCase;
        solver::Symbol = :grid_arakawa, nx::Integer = 64, nv::Integer = 256,
        dt::Real = 0.05, save_dt::Real = 0.5)
    solver in (:grid_arakawa, :spline_galerkin) || throw(ArgumentError(
        "run_continuum_reference: solver must be :grid_arakawa or :spline_galerkin, got :$solver"))
    4 <= nx <= typemax(Int) || throw(ArgumentError(
        "run_continuum_reference needs nx >= 4, got nx = $nx"))
    8 <= nv <= typemax(Int) || throw(ArgumentError(
        "run_continuum_reference needs nv >= 8, got nv = $nv"))
    dtf, sdf = Float64(dt), Float64(save_dt)
    isfinite(dtf) && dtf > 0 || throw(ArgumentError(
        "run_continuum_reference needs finite dt > 0, got dt = $dt"))
    isfinite(sdf) && sdf > 0 || throw(ArgumentError(
        "run_continuum_reference needs finite save_dt > 0, got save_dt = $save_dt"))

    if solver === :grid_arakawa
        return _run_grid_arakawa_reference(case, Int(nx), Int(nv), dtf, sdf)
    else
        return _run_spline_galerkin_reference(case, Int(nx), Int(nv), dtf, sdf)
    end
end
