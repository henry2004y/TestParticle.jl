using Test

# Shared fixtures. Each test file guards its own include of this, so any single
# test file can still be run on its own from the REPL.
include("test_common.jl")

@testset "TestParticle.jl" begin
    include("test_numerical_field.jl")
    include("test_explicit_fields.jl")
    include("test_mixed_fields.jl")
    include("test_time_dependent_fields.jl")
    include("test_field_exceptions.jl")
    include("test_relativistic.jl")
    include("test_normalized_fields.jl")
    include("test_zerovector.jl")
    include("test_derivatives.jl")
    include("test_erased.jl")
    include("test_perp_field.jl")
end

include("test_boris.jl")
include("test_utility.jl")
include("test_api_surface.jl")
include("test_benchmark_env.jl")
include("test_phasespace.jl")
include("test_gc.jl")
include("test_gc_relativistic.jl")
include("test_work_rates.jl")

if "makie" in ARGS
    include("test_Makie.jl")
end

if "enzyme" in ARGS
    include("test_enzyme.jl")
end

include("test_ad.jl")

include("test_hybrid.jl")
include("test_adiabaticity.jl")
include("test_boris_kernel.jl")
include("test_boris_gpu.jl")
include("test_gpu_features.jl")
include("test_spherical_gpu.jl")
include("test_raw_output.jl")
include("test_boundary.jl")
include("test_collisions.jl")
include("test_aspen_physics.jl")
include("test_aspen_diagnostics.jl")
include("test_adaptive_boris.jl")
include("test_adaptive_multistep_boris.jl")
include("test_reproducibility.jl")
include("test_seed_reproducibility.jl")
include("test_symplectic.jl")
include("test_canonical.jl")
include("test_traceproblem.jl")
include("test_jld2_ext.jl")
include("test_exosphere_ext.jl")
