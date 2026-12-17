module BorisPushers

using Reexport
@reexport using SciMLBase
import SciMLBase: AbstractODEProblem, EnsembleProblem, EnsembleSolution,
    EnsembleSerial, EnsembleThreads, BasicEnsembleAlgorithm,
    ReturnCode, build_solution, LinearInterpolation, solve,
    reeval_internals_due_to_modification!
import OrdinaryDiffEqCore
import OrdinaryDiffEqCore: OrdinaryDiffEqAlgorithm, OrdinaryDiffEqAdaptiveAlgorithm,
    OrdinaryDiffEqMutableCache, OrdinaryDiffEqConstantCache,
    AbstractController, AbstractControllerCache,
    alg_order, alg_cache, isfsal, initialize!, perform_step!,
    accept_step_controller, default_controller, setup_controller_cache,
    step_accept_controller!, step_reject_controller!, stepsize_controller!,
    _ode_addsteps!, default_linear_interpolation, get_fsalfirstlast,
    postamble!, _postamble!, ODEIntegrator, ODE_DEFAULT_ISOUTOFDOMAIN
using StaticArrays
using MuladdMacro
using LinearAlgebra
using Random: default_rng, Xoshiro
import Adapt
using ChunkSplitters: index_chunks
import BorisPushersCore: boris_rotate, update_velocity_boris,
    update_velocity_boris_kick, update_velocity_vay, update_velocity_vay_kick,
    update_velocity_higuera_cary, update_velocity_higuera_cary_kick,
    update_velocity_multistep, update_velocity_multistep_kick

include("algorithms.jl")
include("alg_utils.jl")
include("parameters.jl")
include("boris_controller.jl")
include("boris_caches.jl")
include("dense_output.jl")
include("boris_step.jl")
include("boris_perform_step.jl")
include("saveat.jl")
include("boris_solve.jl")

struct _HostCPU end

@inline _is_cpu_backend(::_HostCPU) = true
@inline _is_cpu_backend(b) = false

@inline _normalize_backend(b::Symbol) = b === :cpu ? _HostCPU() : b
@inline _normalize_backend(::Val{:cpu}) = _HostCPU()
@inline _normalize_backend(b) = b

@inline _parent_array(a::Array) = a
@inline _parent_array(a::SizedArray) = _parent_array(a.data)
@inline function _parent_array(
        a::Union{
            SubArray, Base.ReshapedArray, Base.ReinterpretArray,
            LinearAlgebra.Transpose, LinearAlgebra.Adjoint,
            Base.PermutedDimsArrays.PermutedDimsArray,
        }
    )
    return _parent_array(parent(a))
end
@inline _parent_array(a::AbstractArray) = a
@inline _is_host_array(a::AbstractArray) =
    _parent_array(a) isa Union{Array, SArray, MArray}

function _ka_get_backend end
function _ka_is_on_backend end
function _solve_device_raw! end
function _solve_device_serial end
function _trace_boris_device! end
function _pin_device_array! end
function _alloc_device_zeros end

@inline _is_on_backend(::Array, b) = _is_cpu_backend(b)
@inline function _is_on_backend(a::AbstractArray, b)
    _is_cpu_backend(b) && return _is_host_array(a)
    applicable(_ka_is_on_backend, a, b) && return _ka_is_on_backend(a, b)
    return false
end

@noinline function _throw_unrecognized_storage(xv_in::AbstractArray)
    throw(
        ArgumentError(
            "Cannot infer execution backend for $(typeof(xv_in)) without " *
                "KernelAbstractions.jl loaded; load KernelAbstractions.jl for " *
                "device arrays or pass `backend = :cpu` for custom host matrices."
        )
    )
end

@inline function _resolve_backend(xv_in::AbstractMatrix, backend)
    backend !== nothing && return _normalize_backend(backend)
    _is_host_array(xv_in) && return _HostCPU()
    applicable(_ka_get_backend, xv_in) && return _ka_get_backend(xv_in)
    return _throw_unrecognized_storage(xv_in)
end

@noinline function _throw_unsupported_backend(
        backend, pkg::Module = BorisPushers,
        ext_name::Symbol = :BorisPushersKernelAbstractionsExt
    )
    if Base.get_extension(pkg, ext_name) === nothing
        throw(
            ArgumentError(
                "Backend $(repr(backend)) of type $(typeof(backend)) is not " *
                    "supported without KernelAbstractions.jl loaded; load " *
                    "KernelAbstractions.jl for device backends or pass `:cpu` " *
                    "for host execution."
            )
        )
    end
    throw(
        ArgumentError(
            "Unsupported backend $(repr(backend)) of type $(typeof(backend)); " *
                "expected a `KernelAbstractions.Backend` or `:cpu`."
        )
    )
end

include("ensemble_kernel.jl")
include("boris_trace.jl")

"""
    adapt_field_to_gpu(field, backend)

Adapt interpolation fields or parameters to device memory using Adapt.jl.
Analytic functions and CPU backends return the input unchanged.
"""
adapt_field_to_gpu(field, ::_HostCPU) = field
adapt_field_to_gpu(field::Function, ::_HostCPU) = field
_adapt_E_to_gpu(E, backend, B_host, B_gpu) = adapt_field_to_gpu(E, backend)

"""
    adapt_params(p, backend)

Adapt parameter container `p` for device execution.
Default implementation adapts the field functions `p.E` and `p.B`.
"""
adapt_params(p, ::_HostCPU) = p
adapt_params(pp::PerParticleParams, ::_HostCPU) = pp

export Boris, AdaptiveBoris
export Vay, AdaptiveVay, HigueraCary, AdaptiveHigueraCary
export MultistepBoris, MultistepBoris2, MultistepBoris4, MultistepBoris6
export AdaptiveMultistepBoris
export EnsembleKernel, ParticleProps
export advance_boris, update_velocity, update_velocity_half, update_velocity_node
export trace_boris, trace_boris!

public AbstractBoris, PerParticleParams
public adapt_field_to_gpu, adapt_params, eval_fields
public SavingPlan, use_saveat, saveat_reached, saveat_interpolate
public update_velocity_boris, update_velocity_multistep, update_velocity_resync,
    update_velocity_vay, update_velocity_higuera_cary
public trace_boris_checkpointed

end
