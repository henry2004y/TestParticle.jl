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
using KernelAbstractions: @kernel, @index, @Const, synchronize, Backend, CPU
import KernelAbstractions as KA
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
include("kernels.jl")
include("ensemble_kernel.jl")
include("boris_trace.jl")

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
