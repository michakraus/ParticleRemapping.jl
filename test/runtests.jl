using ParallelTestRunner
using ParticleRemapping

const TESTS = [
    "core" => [
        "Markers" => "common/markers.jl",
        "Symplectic structure" => "common/symplectic.jl",
        "Grids" => "common/grids.jl",
        "B-splines" => "common/bsplines.jl",
        "Remap interface" => "common/interface.jl",
        "Remap stages" => "common/stages.jl",
        "SVG pictures" => "common/svg.jl",
        "Notes and bibliography sync" => "verification/notes_sync.jl",
        "Foundations tutorial documentation" => "verification/foundations_docs.jl",
        "Projection tutorial documentation" => "verification/projection_docs.jl",
        "Redistribution tutorial documentation" => "verification/redistribution_docs.jl",
        "Remapping tutorial documentation" => "verification/remapping_docs.jl",
        "Sliced tutorial documentation" => "verification/sliced_docs.jl",
        "Closing tutorial documentation" => "verification/closing_docs.jl",
        "Projection examples" => "projection_examples.jl",
        "Standard test set: cases" => "standard/cases.jl",
        "Standard test set: reference" => "standard/reference.jl",
        "Standard test set: family P" => "standard/pic.jl",
        "Standard test set: family P runs" => "standard/pic_run.jl",
        "Standard test set: failure map" => "standard/failure_map.jl",
        "Remapping: symplecticity condition" => "remapping/canonicity.jl",
        "Remapping: gauge rezoning" => "remapping/gauge.jl",
        "Remapping: gauge worked examples" => "remapping/gauge_examples.jl",
        "Remapping: canonical transport" => "remapping/transport.jl",
        "Remapping: transport worked examples" => "remapping/transport_examples.jl",
        "Remapping: numerical examples" => "remapping/experiments.jl",
        "Remapping: frames" => "remapping/frames.jl",
        "Projection: structure" => "projection/structure.jl",
        "Projection: stages" => "projection/stages.jl",
        "Projection: charge" => "projection/charge.jl",
        "Projection: low rank" => "projection/lowrank.jl",
        "Projection: targets" => "projection/targets.jl",
        "Projection: parametrisation" => "projection/parametrisation.jl",
        "Projection: diagnostics" => "projection/diagnostics.jl",
        "Projection: remap" => "projection/remap.jl",
        "Projection: frames" => "projection/frames.jl",
        "Projection: overview example" => "projection/example.jl",
        "Projection: hole filling" => "projection/experiments/hole_filling.jl",
        "Projection: DLRA weights" => "projection/experiments/dlra_weights.jl",
        "Redistribution: canonical structure" => "redistribution/canonical.jl",
        "Redistribution: spline projection" => "redistribution/projection.jl",
        "Redistribution: relaxation" => "redistribution/relaxation.jl",
        "Redistribution: Hamiltonians" => "redistribution/hamiltonians.jl",
        "Redistribution: solver" => "redistribution/solver.jl",
        "Redistribution: closed loop" => "redistribution/closedloop.jl",
        "Redistribution: method" => "redistribution/method.jl",
        "Redistribution: frames" => "redistribution/frames.jl",
        "Sliced: binning" => "sliced/binning.jl",
        "Sliced: lift" => "sliced/lift.jl",
        "Sliced: squeeze" => "sliced/squeeze.jl",
        "Sliced: reweighting" => "sliced/reweighting.jl",
        "Sliced: diagnostics" => "sliced/diagnostics.jl",
        "Sliced: map" => "sliced/map.jl",
        "Sliced: per-axis" => "sliced/peraxis.jl",
        "Sliced: frames" => "sliced/frames.jl",
        "Sliced: ForwardDiff against the script" => "sliced/forwarddiff.jl",
        "Sliced: experiments 1-5a and failures" => "sliced/experiments.jl",
        "Sliced: long-time run" => "sliced/experiments_long_time.jl"
    ],
    "quality" => [
        "Aqua" => "quality/aqua.jl",
        "Explicit imports" => "quality/explicit_imports.jl"
    ],
    "slow" => [
        "Algorithm figures" => "algorithm_figures.jl",
        "Standard experiments" => "standard.jl",
        "Standard test set: measures" => "standard/measures.jl",
        "Standard test set: driver" => "standard/driver.jl",
        "Standard test set: benchmark" => "standard/benchmark.jl",
        "Standard test set: results on the pages" => "standard/results.jl"
    ]
]

const SELECTED = filter(!startswith("--"), ARGS)
const GROUPS = isempty(SELECTED) ? ["core", "quality", "slow"] : SELECTED
const UNKNOWN = setdiff(SELECTED, first.(TESTS))
isempty(UNKNOWN) ||
    error("no test group ", join(UNKNOWN, ", "), " in runtests.jl; its groups are ",
        join(first.(TESTS), ", "))

runtests(ParticleRemapping, filter(startswith("--"), ARGS);
    testsuite = Dict(label => :(include($(joinpath(@__DIR__, path))))
    for (group, files) in TESTS if group in GROUPS for (label, path) in files),
    serial = [label for (group, files) in TESTS if group in ("metal", "cuda")
              for (label, _) in files],
    serial_position = :after,
    retries = 0,
    exeflags = ["--threads=$(Threads.nthreads())"],
    max_default_jobs = max(1, Sys.CPU_THREADS ÷ Threads.nthreads()))
