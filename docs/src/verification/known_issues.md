# [Known issues](@id verification-known-issues)

Known defects, missing tests, documented limitations, and follow-up items for `ParticleRemapping.jl`
are tracked on [GitHub Issues](https://github.com/michakraus/ParticleRemapping.jl/issues).

## Issue labels and legacy IDs

Each tracked issue carries one `kind:` label describing its category:

| Label | Scope |
|:--|:--|
| `kind:defect` | Behavioural, numerical, or type-inference defect in the package or its extensions. |
| `kind:missing-test` | Missing regression test or mutant coverage in `test/`. |
| `kind:dead-code` | Unreachable or unused code. |
| `kind:docs` | Documentation gap or documented design limitation. |
| `kind:upstream` | Defect or version sensitivity originating in a dependency. |
| `kind:not-verified` | Edge case whose runtime behaviour has not been exercised end-to-end. |
| `kind:found-late` | Edge case or design limit recorded outside the triggering specification. |

Migrated audit entries carry the
[`migrated-from-known-issues`](https://github.com/michakraus/ParticleRemapping.jl/issues?q=label%3Amigrated-from-known-issues)
label, a `[K<n>]` title prefix, and a `Legacy ID: K<n>` line in the issue body so cross-references
in `CHANGELOG.md` and the chapter verification pages remain searchable.

## Chapter verification ledgers

Subsystem-specific verification tables and issue indices live on the corresponding verification
pages:

- [Hamiltonian particle projection](@ref projection-verification)
- [Spline-projection redistribution](@ref rd-verification)
- [Gauge rezoning and canonical transport](@ref remap-verification)
- [Sliced redistribution](@ref sliced-verification)
