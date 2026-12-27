using ParticleRemapping
using Test

struct ZeroBasedVector{T} <: AbstractVector{T}
    data::Vector{T}
end
Base.size(v::ZeroBasedVector) = (length(v.data),)
Base.axes(v::ZeroBasedVector) = (0:(length(v.data) - 1),)
Base.getindex(v::ZeroBasedVector, i::Int) = v.data[i + 1]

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
    # extreme finite |v| where v^2 overflows and exp(-v^2 / 1.4) underflows returns 0.0
    # without NaN or DomainError in the backward characteristic
    for v_ext in (1e155, -1e155, 1e160, 1e300, 3e307, 1e308, -1e308)
        for variant in (:represented, :positive), steps in (0, 500)

            @test electric_wave_density(1.0, v_ext; variant, steps) === 0.0
        end
    end
    for v_int in (4_000_000_000, typemax(Int64), typemin(Int64), Int8(100), Int8(-128),
        10^10 // 1)
        for variant in (:represented, :positive), steps in (0, 500)

            @test electric_wave_density(1.0, v_int; variant, steps) === 0.0
        end
    end
    @test electric_wave_density(1.0, Int8(20); steps = 0, variant = :positive) ===
          electric_wave_density(1.0, 20.0; steps = 0, variant = :positive)
    for (x_nf, v_nf) in ((NaN, 100.0), (NaN, 1e155), (Inf, 100.0), (Inf, 1e155),
        (1.0, Inf), (1.0, -Inf), (1.0, NaN))
        @test isnan(electric_wave_density(x_nf, v_nf; steps = 0, variant = :positive))
    end
    @test isnan(electric_wave_density(NaN, 1e155; steps = 500, variant = :positive))
    for (x_inf, v_inf) in ((Inf, 1e155), (1.0, Inf), (1.0, -Inf))
        # Base.sin throws DomainError on ±Inf (not a package guard message)
        # ast-grep-ignore: test-throws-bare-type
        @test_throws DomainError electric_wave_density(x_inf, v_inf; steps = 500,
            variant = :positive)
    end
    wc = wave_case(; N = 16, T = 5.0)
    for v_ext in (1e155, 1e160, 1e300, 3e307, 1e308)
        @test wc.positive(1.0, v_ext) === 0.0
        @test wc.represented(1.0, v_ext) === 0.0
    end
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

# Two marker sets on `[−L/2, L/2)` agree within 8 ulp: periodic distance for `x`, relative
# tolerance for `v` and `w`, and equal mass.
function markers_near(a::Markers, b::Markers, L::Real)
    length(a) == length(b) &&
        maximum(circle_distance.(a.x, b.x, L)) <= 8 * eps(Float64(L)) &&
        isapprox(a.v, b.v; rtol = 8 * eps(Float64)) &&
        isapprox(a.w, b.w; rtol = 8 * eps(Float64)) &&
        a.m == b.m
end

@testset "standard_frames on standard cases" begin
    board = hole_case(; k = 2)
    # the sliced checkerboard: 160 frames of 400 markers in [-1, 1)
    m_sl = case_method(:sliced, board)
    r_sl = remap(m_sl, board.markers)
    fr_sl = standard_frames(board, m_sl, r_sl)
    @test fr_sl isa Vector{RemapStage{Markers{Float64, Vector{Float64}, Vector{Float64}}}}
    @test length(fr_sl) == 160
    @test all(f -> length(f.markers) == 400, fr_sl)
    @test all(f -> all(x -> -1 <= x < 1, f.markers.x), fr_sl)
    @test markers_near(fr_sl[1].markers, board.markers, board.L)
    @test markers_near(fr_sl[end].markers, r_sl.markers, board.L)

    # canonical transport and gauge rezoning on the checkerboard
    m_tr = case_method(:transport, board; variant = :positive)
    r_tr = remap(m_tr, board.markers)
    # control: raw transport frames step outside [-1, 1) onto [0, 2)
    @test any(f -> any(x -> !(-1 <= x < 1), f.markers.x),
        remap_frames(m_tr, board.markers, r_tr))
    fr_tr = standard_frames(board, m_tr, r_tr)
    @test length(fr_tr) == 84
    @test all(f -> length(f.markers) == 400, fr_tr)
    @test all(f -> all(x -> -1 <= x < 1, f.markers.x), fr_tr)
    @test markers_near(fr_tr[1].markers, board.markers, board.L)
    @test markers_near(fr_tr[end].markers, r_tr.markers, board.L)

    m_g = case_method(:gauge, board)
    r_g = remap(m_g, board.markers)
    fr_g = standard_frames(board, m_g, r_g)
    @test length(fr_g) > 16
    @test all(f -> length(f.markers) == 400, fr_g)
    @test all(f -> all(x -> -1 <= x < 1, f.markers.x), fr_g)
    @test markers_near(fr_g[1].markers, board.markers, board.L)
    @test markers_near(fr_g[end].markers, r_g.markers, board.L)

    # sliced long run with run snapshots prepended: 51 + 160 = 211 frames
    long = wave_case(; N = 900, T = 25)
    init900 = electric_wave_markers()
    run900 = electric_wave_simulation(init900; record_every = 10)
    m_long = case_method(:sliced, long)
    r_long = remap(m_long, long.markers)
    fr_long = standard_frames(long, m_long, r_long; run = run900)
    @test length(fr_long) == 211
    @test all(f -> length(f.markers) == 900, fr_long)
    @test all(f -> all(x -> -π <= x < π, f.markers.x), fr_long)
    @test fr_long[1].label == "t = 0.0"
    @test fr_long[2].label == "t = 0.5"
    @test fr_long[51].label == "t = 25.0"
    @test markers_near(fr_long[1].markers, init900, long.L)
    @test markers_near(fr_long[51].markers, long.markers, long.L)
    @test markers_near(fr_long[end].markers, r_long.markers, long.L)
    # shifted snapshot positions in `run` are boxed into [-π, π)
    s1 = run900.snapshots[1]
    run_shifted = (; snapshots = [Markers(s1.x .+ 2π, s1.v, s1.w; m = s1.m)], times = [0.0])
    fr_run_sh = standard_frames(long, m_long, r_long; run = run_shifted)
    @test all(x -> -π <= x < π, fr_run_sh[1].markers.x)
    @test markers_near(fr_run_sh[1].markers, init900, long.L)
    # two-digit time formatting (separates digits = 2 from digits = 1) and 0-based `run` vectors
    run_q = (; snapshots = run900.snapshots[1:2], times = [0.0, 0.25])
    fr_q = standard_frames(long, m_long, r_long; run = run_q)
    @test fr_q[2].label == "t = 0.25"
    run_zb = (; snapshots = ZeroBasedVector(run900.snapshots[1:2]),
        times = ZeroBasedVector([0.0, 0.25]))
    fr_zb = standard_frames(long, m_long, r_long; run = run_zb)
    @test fr_zb isa Vector{RemapStage{Markers{Float64, Vector{Float64}, Vector{Float64}}}}
    @test axes(fr_zb) == (Base.OneTo(length(fr_zb)),)
    @test length(fr_zb) == 2 + 160
    @test fr_zb[1].label == "t = 0.0"
    @test fr_zb[2].label == "t = 0.25"
    # empty `_box_stages` keeps `Vector{RemapStage}` rather than `Vector{Any}`
    empty_box = @inferred ParticleRemapping._box_stages(RemapStage[], 1.0)
    @test empty_box isa Vector{RemapStage} && isempty(empty_box)
    # `_box_stages` preserves concrete type when `2Lx` does not widen `T`, and falls back when it does
    mk32 = Markers(Float32[4.0, 5.0], Float32[0.1, 0.2], Float32[0.5, 0.5]; m = 1.0f0)
    st32 = [RemapStage(mk32, "a")]
    box32_same = @inferred ParticleRemapping._box_stages(st32, 1.0f0)
    @test box32_same isa
          Vector{RemapStage{Markers{Float32, Vector{Float32}, Vector{Float32}}}}
    box32_pi = @inferred ParticleRemapping._box_stages(st32, π)
    @test box32_pi isa Vector{RemapStage}
    @test box32_pi[1].markers isa Markers{Float64, Vector{Float64}, Vector{Float64}}
    mk_i8 = Markers(Int8[4, 5], Int8[0, 1], Int8[1, 1]; m = Int8(1))
    box_i8 = @inferred ParticleRemapping._box_stages([RemapStage(mk_i8, "a")], Int8(2))
    @test box_i8 isa Vector{RemapStage}
    @test box_i8[1].markers isa Markers{Int64, Vector{Int64}, Vector{Int64}}

    # spline N = 16 long run with run snapshots prepended: 51 + 102 = 153 frames
    small = wave_case(; N = 16, T = 25)
    init16 = electric_wave_markers(; Nx = 4, Nv = 4)
    run16 = electric_wave_simulation(init16; record_every = 10)
    m_sp = case_method(:spline, small)
    r_sp = remap(m_sp, small.markers)
    fr_sp = standard_frames(small, m_sp, r_sp; run = run16)
    @test length(fr_sp) == 153
    @test all(f -> length(f.markers) == 16, fr_sp)
    @test all(f -> all(x -> -π <= x < π, f.markers.x), fr_sp)
    @test fr_sp[1].label == "t = 0.0"
    @test fr_sp[51].label == "t = 25.0"
    @test markers_near(fr_sp[1].markers, init16, small.L)
    @test markers_near(fr_sp[51].markers, small.markers, small.L)
    @test markers_near(fr_sp[end].markers, r_sp.markers, small.L)

    # guards on `run`, checked in order: length mismatch, empty snapshots, marker count
    @test_throws r"^ArgumentError: run\.snapshots \(2\) and run\.times \(1\) must have the same length$" standard_frames(
        long, m_long, r_long;
        run = (; snapshots = run900.snapshots[1:2], times = run900.times[1:1]))
    @test_throws r"^ArgumentError: run\.snapshots \(0\) and run\.times \(1\) must have the same length$" standard_frames(
        long, m_long, r_long; run = (; snapshots = Markers[], times = [0.0]))
    @test_throws r"^ArgumentError: run\.snapshots must not be empty$" standard_frames(
        long, m_long, r_long; run = (; snapshots = Markers[], times = Float64[]))
    @test_throws r"^ArgumentError: every snapshot in run\.snapshots must hold 900 markers, got 16$" standard_frames(
        long, m_long, r_long; run = (; snapshots = [small.markers], times = [0.0]))
    @test_throws r"^ArgumentError: every snapshot in run\.snapshots must hold 900 markers, got 16$" standard_frames(
        long, m_long, r_long;
        run = (; snapshots = [long.markers, small.markers], times = [0.0, 0.5]))
end

@testset "standard_frames on a standard remap history" begin
    init900 = electric_wave_markers()
    h = standard_remap_history(:sliced)
    # control: plain and remapped runs diverge
    @test !markers_near(h.plain.markers, h.remapped.markers, 2π)
    fr = standard_frames(h)
    @test fr isa Vector{RemapStage{Markers{Float64, Vector{Float64}, Vector{Float64}}}}
    @test length(fr) == 51
    @test all(f -> length(f.markers) == 900, fr)
    @test all(f -> all(x -> -π <= x < π, f.markers.x), fr)
    @test markers_near(fr[1].markers, init900, 2π)
    @test markers_near(fr[end].markers, h.remapped.markers, 2π)
    @test fr[1].label == "t = 0.0"
    @test fr[2].label == "t = 0.5"
    @test fr[end].label == "t = 25.0"
    @test [f.label for f in fr if endswith(f.label, ", after a remap")] ==
          ["t = 5.0, after a remap", "t = 10.0, after a remap",
        "t = 15.0, after a remap", "t = 20.0, after a remap"]

    # a copy whose first snapshot lies outside [-π, π) is wrapped into [-π, π)
    s1 = h.remapped.snapshots[1]
    shifted_snaps = [Markers(s1.x .+ 2π, s1.v, s1.w; m = s1.m); h.remapped.snapshots[2:end]]
    h_shifted = (; h..., remapped = (; h.remapped..., snapshots = shifted_snaps))
    fr_sh = standard_frames(h_shifted)
    @test all(f -> all(x -> -π <= x < π, f.markers.x), fr_sh)
    @test markers_near(fr_sh[1].markers, init900, 2π)

    # two-digit time formatting for regular and remap-time labels, and empty history typing
    h_q = (; key = :sliced,
        remapped = (; snapshots = h.remapped.snapshots[1:2], times = [0.25, 0.75],
            remap_times = [0.75]))
    fr_hq = standard_frames(h_q)
    @test [f.label for f in fr_hq] == ["t = 0.25", "t = 0.75, after a remap"]
    empty_hist = @inferred standard_frames((; key = :sliced,
        remapped = (; snapshots = Markers[], times = Float64[],
            remap_times = Float64[])))
    @test empty_hist isa Vector{RemapStage} && isempty(empty_hist)

    # a failed remap history throws with its construction key
    h_fail = standard_remap_history(:projection; variant = :represented)
    @test h_fail.remapped === nothing
    @test_throws r"^ArgumentError: no frames: the construction :projection failed on the remap history$" standard_frames(
        h_fail)
end

# The video tags and `no animation` flag of a manual page, cut at `\r?\n`.
function page_video_info(text::AbstractString)
    lines = split(text, r"\r?\n")
    video_lines = [strip(l) for l in lines if occursin("<video", l)]
    has_no_animation = any(l -> occursin("no animation", l), lines)
    (; video_lines, has_no_animation)
end

# The X2 row count and listed backticked video names in `docs/src/figures.md`, cut at `\r?\n`.
function figures_x2_info(text::AbstractString, names)
    lines = split(text, r"\r?\n")
    x2_rows = count(l -> occursin("| X2 |", l), lines)
    present = [any(l -> occursin("`$n`", l), lines) for n in names]
    (; x2_rows, present)
end

@testset "standard experiment videos on the manual pages" begin
    docs = joinpath(pkgdir(ParticleRemapping), "docs", "src")
    expected_videos = (
        "standard.md" => ["standard-long-run.mp4"],
        "projection/experiments.md" => [
            "checkerboard-kick-drift.mp4",
            "checkerboard-non-separable.mp4",
            "long-run-kick-drift.mp4",
            "long-run-non-separable.mp4"
        ],
        "redistribution/experiments.md" => ["long-run-spline-16.mp4"],
        "remapping/experiments.md" => [
            "checkerboard-gauge.mp4",
            "checkerboard-transport-positive.mp4",
            "checkerboard-transport-represented.mp4",
            "long-run-gauge.mp4",
            "long-run-transport-positive.mp4",
            "long-run-transport-represented.mp4",
            "remap-history-gauge.mp4",
            "remap-history-transport-positive.mp4",
            "remap-history-transport-represented.mp4"
        ],
        "sliced/experiments.md" => [
            "checkerboard-sliced.mp4",
            "long-run-sliced.mp4",
            "remap-history-sliced.mp4"
        ]
    )
    no_anim_pages = Set(["projection/experiments.md", "redistribution/experiments.md"])
    all_names = reduce(vcat, last.(expected_videos))
    @test length(all_names) == 18

    function lf_crlf(path)
        lf = replace(read(path, String), "\r\n" => "\n")
        crlf = replace(lf, "\n" => "\r\n")
        @test !occursin('\r', lf) && count("\r\n", crlf) == count('\n', lf) > 0
        (lf, crlf)
    end

    for (page, names) in expected_videos
        lf, crlf = lf_crlf(joinpath(docs, page))
        info_lf = page_video_info(lf)
        info_crlf = page_video_info(crlf)
        @test info_lf == info_crlf
        expected_tags = ["<video src=\"./$n\" controls loop muted playsinline style=\"width:100%\"></video>"
                         for n in names]
        @test length(info_lf.video_lines) == length(expected_tags)
        @test Set(info_lf.video_lines) == Set(expected_tags)
        if page in no_anim_pages
            @test info_lf.has_no_animation
        end
    end

    fig_lf, fig_crlf = lf_crlf(joinpath(docs, "figures.md"))
    f_lf = figures_x2_info(fig_lf, all_names)
    f_crlf = figures_x2_info(fig_crlf, all_names)
    @test f_lf == f_crlf
    @test f_lf.x2_rows == 1
    @test all(f_lf.present)
end
