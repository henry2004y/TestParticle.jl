module TestParticle

using LinearAlgebra: norm, ×, ⋅, normalize
using FastInterpolations: constant_interp, linear_interp, cardinal_interp,
    Extrap, PeriodicBC, gradient, deriv1,
    OnTheFly, PreCompute, FillExtrap, ClampExtrap, WrapExtrap, AbstractExtrap,
    NoBC, NoExtrap, StorePolicy
using SciMLBase: AbstractODEProblem, AbstractODEFunction, AbstractODESolution, ReturnCode,
    BasicEnsembleAlgorithm, EnsembleProblem,
    EnsembleThreads, EnsembleSerial, EnsembleDistributed, EnsembleSplitThreads,
    DEFAULT_SPECIALIZATION, FullSpecialize, ODEFunction, ODEProblem, remake,
    LinearInterpolation, build_solution,
    DiscreteCallback, terminate!, EnsembleContext, isadaptive, DEFAULT_PROB_FUNC
import SciMLBase
import SciMLBase: solve
using Random: default_rng, AbstractRNG, Xoshiro
using StaticArrays: SVector, SA, StaticArray, StaticVector, SMatrix
import ForwardDiff
import DiffResults
using ChunkSplitters: index_chunks
using FunctionWrappers: FunctionWrapper
using PrecompileTools: @setup_workload, @compile_workload
using MuladdMacro: @muladd
using PlasmaPopulations: Particle, Proton, Electron, Positron, Population, pdf,
    CartesianGridVDF,
    gyrofrequency, C_SI, E_SI, MU0_SI, EPS0_SI, KB_SI

import Adapt
import Base: +, -, *, /
import LinearAlgebra: ×

export prepare, prepare_canonical
export Particle, Proton, Electron, Positron
export TraceProblem, TraceCanonicalProblem, TraceGCProblem, solve
export FullOrbit, RelativisticOrbit, Canonical, RelativisticCanonical,
    GuidingCenter, RelativisticGuidingCenter
export trace!, trace_relativistic!, trace, trace_relativistic,
    trace_canonical!, trace_canonical,
    trace_canonical_relativistic!, trace_canonical_relativistic,
    trace_gc!, trace_gc, trace_gc_relativistic!, trace_gc_relativistic,
    trace_gc_drifts!, trace_gc_flr!, trace_gc_exb!
export AdaptiveHybrid, OpticalDepthBoris
export vdf_backward_trace, vdf_forward_trace
export save_trajectory
export get_fields, get_work_rates
export build_interpolator
export EnsembleProblem, EnsembleSerial, EnsembleThreads, EnsembleDistributed,
    EnsembleSplitThreads, remake, DiscreteCallback, TerminateOutside

public ReturnCode, Field, ErasedField, ZeroField, PerpField, PotentialField,
    CartesianGrid, RectilinearGrid, StructuredGrid,
    c, Rₑ, BMoment_Earth, eV,
    get_gc, get_gc_velocity,
    full_to_gc, gc_to_full, velocity_to_canonical, canonical_to_velocity,
    canonical_hamiltonian,
    get_gyroperiod, get_gyroradius, get_energy,
    energy2velocity, get_curvature_radius, get_adiabaticity,
    adiabaticity_components,
    get_particle_flux, get_particle_crossings, get_first_crossing,
    sample_unit_sphere, sample_velocity_ball, generate_sphere,
    jacobian, derivative_t,
    get_magnetic_properties, get_work_channels,
    get_dx!, get_dv!,
    LazyTimeInterpolator,
    GPUGrid, GPUUniformAxis, GPUNonUniformAxis, GPUGridSlab, value_and_jacobian,
    AbstractAdiabaticityCriterion, CurvatureAdiabaticity, GradBAdiabaticity,
    CombinedAdiabaticity, JacobianAdiabaticity,
    AbstractBoundary, OpenBoundary, PeriodicBox, ReflectingBox, AbsorbingBox,
    AbsorbingSphere, AbsorbingShell, is_outside, apply_boundary,
    ExitFate, FATE_ACTIVE, FATE_INNER_BOUNDARY, FATE_OUTER_BOUNDARY,
    FATE_THERMALIZED, FATE_OUTSIDE, FATE_MAX_SUBSTEPS, boundary_fate,
    AbstractDetector, PlaneDetector, DiskDetector, SphereDetector,
    trace_first_crossing, trace_first_crossing!,
    EnergyHistogram, VDFHistogram, energy_bin, vdf_bin,
    accumulate_energy!, accumulate_vdf!,
    trace_gc_kernel!, trace_boris_subcycled!, trace_boris_collisional!,
    AbstractCollisionModel, NoCollision, CompositeCollision,
    AbstractNeutralBackground, BackgroundPlasma, BackgroundNeutral, ExosphereBackground,
    sample_photoions,
    LangevinCollision, CoulombCollision, coulomb_rates,
    ReactionKind, REACTION_OTHER, REACTION_ELASTIC, REACTION_EXCITATION,
    REACTION_IONIZATION, REACTION_CHARGE_EXCHANGE, REACTION_CAPTURE, REACTION_STRIPPING,
    REACTION_PHOTOIONIZATION,
    CollisionEvent, AbstractCollisionRecorder, NoRecorder, CollisionEventRecorder,
    ExosphereRecorder,
    RadialDepositionHistogram, radial_bin, radial_edges, radial_centers,
    AbstractScatteringLaw, IsotropicScattering, ForwardScattering,
    ScreenedRutherfordScattering, TabulatedAngularScattering,
    AbstractSecondaryEnergyModel, FixedEnergyShare, FixedSecondaryEnergy,
    OpalSecondaryEnergy, TabulatedSecondaryEnergy,
    AbstractCrossSection, ConstantCrossSection, PowerLawCrossSection, TabulatedCrossSection,
    SpeedCrossSection,
    AbstractMCCChannel, ElasticCollision, ChargeExchangeCollision,
    ExcitationCollision, IonizationCollision,
    ElectronCaptureCollision, ElectronStrippingCollision,
    MCCCollision, NeutralAtmosphere, ChargeStateCollision,
    SpontaneousTransition, PhotoionizationTransition,
    sph2cart, cart2sph, sph2cartvec, cart2sphvec,
    bin_velocity_space, project_vdf,
    FillExtrap, ClampExtrap, WrapExtrap, PeriodicBC, OnTheFly, PreCompute, StorePolicy

include("types.jl")
include("utility/utility.jl")
include("utility/detectors.jl")
include("utility/boundaries.jl")
include("utility/field_geometry.jl")
include("utility/work.jl")
include("utility/interpolation.jl")
include("utility/gpu_grid.jl")
include("prepare.jl")
include("collisions/prng.jl")
include("collisions/backgrounds.jl")
include("collisions/scattering.jl")
include("collisions/recorders.jl")
include("collisions/models.jl")
include("collisions/optical_depth.jl")
include("gc/gc.jl")
include("gc/equations.jl")
include("equations.jl")
include("canonical.jl")
include("problem.jl")
include("hybrid.jl")
include("deprecated.jl")

"""
    trace_first_crossing(
        u0, param, tspan, dt, detector::AbstractDetector, alg;
        isoutside = ODE_DEFAULT_ISOUTOFDOMAIN
    ) -> SVector{6}

Trace a single trajectory from `u0` over `tspan` with step `dt` using `alg` without storing
the trajectory, returning the linearly interpolated state `[x..., v...]` at the first
crossing of `detector`, or a `NaN`-filled `SVector{6}` if no crossing occurs.
"""
function trace_first_crossing end

"""
    trace_first_crossing!(
        crossings_out, xv_in, param, tspan, dt, detector::AbstractDetector, alg = Boris();
        isoutside = ODE_DEFAULT_ISOUTOFDOMAIN, props = nothing, backend, workgroup_size
    )

Evaluate [`trace_first_crossing`](@ref) for a batch of `N` particles stored in `(N, 6)`
matrix `xv_in`, writing the interpolated `[x..., v...]` crossing states into `(N, 6)`
matrix `crossings_out` (`NaN`-filled rows for particles that never cross). Requires
`BorisPushers` to be loaded.
"""
function trace_first_crossing! end

"""
    trace_gc_kernel!(
        y_out, y_in, param, dt, t0, nt, model = GuidingCenter();
        isoutside = ODE_DEFAULT_ISOUTOFDOMAIN, status = nothing, backend, workgroup_size
    )

Advance a batch of `N` guiding-center particles stored in `(N, 5)` matrix `y_in` over `nt`
fixed RK4 steps of size `dt` on a CPU or GPU backend via `KernelAbstractions`. Requires
`KernelAbstractions` to be loaded.
"""
function trace_gc_kernel! end

"""
    trace_boris_subcycled!(
        xv_out, xv_in, param, dt_macro, t0, nt, alg = Boris();
        safety = 0.1, k_max = 16, boundary = OpenBoundary(), props = nothing,
        backend, workgroup_size
    )

Advance `N` particles in `(N, 6)` matrix `xv_in` over `nt` macro intervals `dt_macro` using
bounded per-particle gyro-subcycling (`1 <= k <= k_max`) and `isbits` `boundary` handling.
Requires `BorisPushers` to be loaded.
"""
function trace_boris_subcycled! end

"""
    trace_boris_collisional!(
        xv_out, xv_in, param, dt, t0, nt, collisions::AbstractCollisionModel, alg = Boris();
        boundary = OpenBoundary(), seed = 0, props = nothing,
        collision_counts = nothing, states_in = nothing, states_out = nothing,
        fates = nothing, E_min = nothing, recorder = NoRecorder(),
        backend, workgroup_size
    )

Advance `N` particles in `(N, 6)` matrix `xv_in` over `nt` steps `dt` from `t0` using
symmetric EM-BAOAB splitting (`E/B/F` Boris push interleaved with continuous plasma or
neutral-gas Monte Carlo collisions `collisions`) and `isbits` `boundary` handling. Passing
`alg = OpticalDepthBoris(...)` enables adaptive per-step gyroperiod and optical-depth
subcycling inside each interval `dt`.

Seeds each trajectory deterministically from `(seed, i)` for bit-identical CPU and GPU
runs, optionally reads/writes integer per-particle charge-state multipliers via `states_in`
and `states_out` (defaulting to `Int8(1)`), records termination [`ExitFate`](@ref) codes in
`fates` with optional thermalization cutoff `E_min` [J], and accumulates events or radial
deposition profiles into `recorder` ([`CollisionEventRecorder`](@ref) on CPU,
[`RadialDepositionHistogram`](@ref) on CPU or GPU). Requires `BorisPushers` to be loaded.
"""
function trace_boris_collisional! end

"""
    save_trajectory(filepath, sol; states_matrix = true)
    save_trajectory(filepath, t_vec, u_vec; states_matrix = true)
    save_trajectory(sol, filepath; states_matrix = true)
    save_trajectory(t_vec, u_vec, filepath; states_matrix = true)

Save a trajectory, `EnsembleSolution`, or `(; u, t)` raw-output `NamedTuple` to a JLD2
file at `filepath`, returning `filepath`. Requires `JLD2.jl` to be loaded.

Saved layout when `states_matrix = true`:
- Single trajectory (`sol`, `(t_vec, u_vec)`, or raw `(; u, t)` with vector `u`): stores
  `"t"`, component vectors (`"x"`, `"y"`, `"z"`, and `"vx"`, `"vy"`, `"vz"`), and a
  `(dim, n)` `"states"` matrix at the file root.
- `EnsembleSolution`: stores `"num_trajectories"` at the root and writes each trajectory
  (including its `(dim, n)` `"states"` matrix) inside a `"trajectory_i"` group.
- Raw 3D batch `(; u, t)` (`u::AbstractArray{<:Any, 3}`): stores `"t"`,
  `"num_trajectories"`, and the 3D `u` array unchanged under `"states"` at the file root.
"""
function save_trajectory end

function save_trajectory(args...; kwargs...)
    throw(
        ArgumentError(
            "save_trajectory requires JLD2.jl. Please run `using JLD2` to enable trajectory saving."
        )
    )
end

struct _SameB{itd, FB <: AbstractField{itd}} <: AbstractField{itd}
    B::FB
end

@inline (f::_SameB)(xu, t) = f.B(xu, t)
@inline (f::_SameB{false})(xu) = f.B(xu)

Adapt.adapt_structure(to, f::_SameB) = _SameB(Adapt.adapt(to, f.B))

function _trace_first_crossing_unchecked end
function _subcycle_step end
function _advance_collisional_particle end
function _thermal_v2_cutoff end
function _encode_fate end
function _trace_first_crossing_device! end
function _trace_boris_subcycled_device! end
function _trace_boris_collisional_device! end

@doc """
    Proton

Standard proton species constant (`Particle`), re-exported from `PlasmaPopulations`.
""" Proton

@doc """
    Electron

Standard electron species constant (`Particle`), re-exported from `PlasmaPopulations`.
""" Electron

@doc """
    Positron

Standard positron species constant (`Particle`), re-exported from `PlasmaPopulations`.
""" Positron

include("precompile.jl")

end
