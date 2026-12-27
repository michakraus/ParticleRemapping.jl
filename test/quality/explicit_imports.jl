using ExplicitImports
using ParticleRemapping
using Test

# Non-public qualified accesses across ParticleRemapping and its submodules.
# Each name carries its owning module in a comment.
const NON_PUBLIC_QUALIFIED = (
    :IEEEFloat,    # Base
    :Dual,         # ForwardDiff
    :derivative,   # ForwardDiff
    :gradient,     # ForwardDiff
    :hessian,      # ForwardDiff
    :jacobian,     # ForwardDiff
    :partials,     # ForwardDiff
    :value,        # ForwardDiff
    :QRIteration  # LinearAlgebra
)

# ParticleRemappingVlasovMethodsExt ignore tuples. Declared before the root
# test_explicit_imports call because ExplicitImports walks every extension
# already loaded in the same worker process.
const VLASOV_NON_OWNER_IMPORTS = (
    :PeriodicBasisSpline,  # PoissonSolvers (not a direct dependency; imported via VlasovMethods)
    :Potential            # PoissonSolvers (not a direct dependency; imported via VlasovMethods)
)
const VLASOV_NON_PUBLIC_IMPORTS = (
    :_REMAP_FAILURES,      # ParticleRemapping
    :PeriodicBasisSpline,  # PoissonSolvers (imported via VlasovMethods)
    :Potential,            # PoissonSolvers (imported via VlasovMethods)
    :energy,               # VlasovMethods
    :full_leapfrog_step!,  # VlasovMethods
    :update!              # VlasovMethods
)
const VLASOV_NON_OWNER_QUALIFIED = (
    :FFTWBasis,            # PoissonSolvers (not a direct dependency; accessed via VlasovMethods)
)
const VLASOV_NON_PUBLIC_QUALIFIED = (
    :AbstractRemapTrigger,         # ParticleRemapping
    :AdaptiveDistortionTrigger,    # ParticleRemapping
    :FixedCadenceTrigger,          # ParticleRemapping
    :RealisticPICCase,             # ParticleRemapping
    :_central_diff_scaled!,        # ParticleRemapping
    :_closed_loop_canonical_map,   # ParticleRemapping
    :_weight_scaled_tangent_pairs, # ParticleRemapping
    :_window_rate,                 # ParticleRemapping
    :realistic_pic_method,         # ParticleRemapping
    :remap_symplecticity_defects,  # ParticleRemapping
    :run_continuum_reference,      # ParticleRemapping
    :run_realistic_pic,            # ParticleRemapping
    :should_remap,                 # ParticleRemapping
    :symplectic_2form,             # ParticleRemapping
    :FFTWBasis,                    # PoissonSolvers (accessed via VlasovMethods)
    :GeometricIntegrators          # VlasovMethods (GeometricIntegrators module)
)

test_explicit_imports(ParticleRemapping;
    all_explicit_imports_via_owners = (; ignore = VLASOV_NON_OWNER_IMPORTS),
    all_explicit_imports_are_public = (; ignore = VLASOV_NON_PUBLIC_IMPORTS),
    all_qualified_accesses_via_owners = (; ignore = VLASOV_NON_OWNER_QUALIFIED),
    all_qualified_accesses_are_public = (;
        ignore = (NON_PUBLIC_QUALIFIED..., VLASOV_NON_PUBLIC_QUALIFIED...)))

# Extension ParticleRemappingVlasovMethodsExt (trigger VlasovMethods is in test/Project.toml).
using VlasovMethods
const VLASOV_EXT = Base.get_extension(ParticleRemapping, :ParticleRemappingVlasovMethodsExt)
@test VLASOV_EXT isa Module
test_explicit_imports(VLASOV_EXT;
    all_explicit_imports_via_owners = (; ignore = VLASOV_NON_OWNER_IMPORTS),
    all_explicit_imports_are_public = (; ignore = VLASOV_NON_PUBLIC_IMPORTS),
    all_qualified_accesses_via_owners = (; ignore = VLASOV_NON_OWNER_QUALIFIED),
    all_qualified_accesses_are_public = (; ignore = VLASOV_NON_PUBLIC_QUALIFIED))

# Extension ParticleRemappingMakieExt is skipped: Makie is not in test/Project.toml.
