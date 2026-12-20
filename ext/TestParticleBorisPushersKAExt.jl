module TestParticleBorisPushersKAExt

using TestParticle
import TestParticle: AbstractField, Field, ZeroField, PerpField, FieldInterpolator,
    FieldInterpolator1D, FieldInterpolator2D, SphericalFieldInterpolator, GPUGridSlab,
    AbstractBoundary, AbstractDetector,
    AbstractCollisionModel, NoCollision, CompositeCollision,
    AbstractNeutralBackground, BackgroundPlasma, BackgroundNeutral,
    LangevinCollision, CoulombCollision,
    MCCCollision, NeutralAtmosphere, ChargeStateCollision,
    SpontaneousTransition, _ScaledRate,
    AbstractCollisionRecorder, NoRecorder, RadialDepositionHistogram, ReactionKind,
    REACTION_IONIZATION, REACTION_EXCITATION, REACTION_CAPTURE, REACTION_STRIPPING,
    radial_bin, is_time_dependent, _to_gpu_grid, ODE_DEFAULT_ISOUTOFDOMAIN,
    _SameB, _trace_first_crossing_unchecked, _subcycle_step,
    _advance_collisional_particle, _thermal_v2_cutoff, _encode_fate,
    _trace_first_crossing_device!, _trace_boris_subcycled_device!,
    _trace_boris_collisional_device!,
    _adapt_recorder_for_backend, _sync_recorder_from_backend!

using BorisPushers
import BorisPushers: AbstractBoris, adapt_field_to_gpu, adapt_params,
    _particle_params, _wrap_props, _is_on_backend

using KernelAbstractions: @kernel, @index, @Const, @atomic, synchronize, Backend, CPU
import KernelAbstractions as KA
import Adapt
using StaticArrays: SVector

@inline function _sync(backend::B) where {B <: Backend}
    nameof(B) === :JLBackend && return nothing
    return synchronize(backend)
end

# --- First-Crossing and Subcycled Kernels ---

@kernel function _trace_first_crossing_kernel!(
        crossings_out, @Const(xv_in), p, @Const(tspan), @Const(dt),
        @Const(detector), alg, @Const(isoutside)
    )
    i = @index(Global)
    @inbounds u0 = SVector(
        xv_in[i, 1], xv_in[i, 2], xv_in[i, 3],
        xv_in[i, 4], xv_in[i, 5], xv_in[i, 6]
    )
    p_i = _particle_params(p, i)
    st = _trace_first_crossing_unchecked(u0, p_i, tspan, dt, detector, alg, isoutside)
    @inbounds for c in 1:6
        crossings_out[i, c] = st[c]
    end
end

function TestParticle._trace_first_crossing_device!(
        crossings_out::AbstractMatrix, xv_in::AbstractMatrix, p, tspan, dt::Real,
        detector::AbstractDetector, alg::AbstractBoris, isoutside::F,
        props, backend::Backend, workgroup_size::Int
    ) where {F}
    n = size(xv_in, 1)
    props_dev = if props === nothing || _is_on_backend(props, backend)
        props
    else
        Adapt.adapt(backend, props)
    end
    p_dev = adapt_params(_wrap_props(p, props_dev), backend)
    isoutside_dev = isoutside === ODE_DEFAULT_ISOUTOFDOMAIN ?
        ODE_DEFAULT_ISOUTOFDOMAIN : adapt_field_to_gpu(isoutside, backend)
    det_dev = Adapt.adapt(backend, detector)
    kernel! = _trace_first_crossing_kernel!(backend, workgroup_size)
    kernel!(
        crossings_out, xv_in, p_dev, tspan, dt, det_dev, alg, isoutside_dev;
        ndrange = n
    )
    _sync(backend)
    return crossings_out
end

@kernel function _trace_boris_subcycled_kernel!(
        xv_out, @Const(xv_in), p, @Const(dt_macro), @Const(t0), @Const(nt),
        alg, @Const(safety), @Const(k_max), @Const(boundary)
    )
    i = @index(Global)
    @inbounds begin
        r = SVector(xv_in[i, 1], xv_in[i, 2], xv_in[i, 3])
        v = SVector(xv_in[i, 4], xv_in[i, 5], xv_in[i, 6])
    end
    p_i = _particle_params(p, i)
    for it in 1:nt
        t = t0 + (it - 1) * dt_macro
        r, v, absorbed = _subcycle_step(
            r, v, p_i, dt_macro, t, alg, safety, k_max, boundary
        )
        absorbed && break
    end
    @inbounds begin
        xv_out[i, 1] = r[1]
        xv_out[i, 2] = r[2]
        xv_out[i, 3] = r[3]
        xv_out[i, 4] = v[1]
        xv_out[i, 5] = v[2]
        xv_out[i, 6] = v[3]
    end
end

function TestParticle._trace_boris_subcycled_device!(
        xv_out::AbstractMatrix, xv_in::AbstractMatrix, p, dt_macro::Real, t0::Real,
        nt::Integer, alg::AbstractBoris, safety::Real, k_max::Int,
        boundary::AbstractBoundary, props, backend::Backend, workgroup_size::Int
    )
    n = size(xv_in, 1)
    props_dev = if props === nothing || _is_on_backend(props, backend)
        props
    else
        Adapt.adapt(backend, props)
    end
    p_dev = adapt_params(_wrap_props(p, props_dev), backend)
    b_dev = Adapt.adapt(backend, boundary)
    kernel! = _trace_boris_subcycled_kernel!(backend, workgroup_size)
    kernel!(
        xv_out, xv_in, p_dev, dt_macro, t0, nt, alg, safety, k_max, b_dev;
        ndrange = n
    )
    _sync(backend)
    return xv_out
end

# --- Collisional Adaptation, Atomic Recorder, and Kernel ---

_adapt_coll_field(x::Union{Real, ZeroField, SVector}, ::CPU) = x
_adapt_coll_field(x::Union{Real, ZeroField, SVector}, ::Backend) = x
_adapt_coll_field(sr::_ScaledRate, ::CPU) = sr
function _adapt_coll_field(sr::_ScaledRate, backend::Backend)
    return _ScaledRate(sr.scale, _adapt_coll_field(sr.field, backend))
end
_adapt_coll_field(f, ::CPU) = f
_adapt_coll_field(f, backend::Backend) = BorisPushers.adapt_field_to_gpu(f, backend)

_adapt_collision_bg(bg::BackgroundPlasma, ::CPU) = bg
function _adapt_collision_bg(bg::BackgroundPlasma, backend::Backend)
    return BackgroundPlasma(
        bg.q, bg.m,
        _adapt_coll_field(bg.n, backend),
        _adapt_coll_field(bg.T, backend),
        _adapt_coll_field(bg.u, backend),
        _adapt_coll_field(bg.coulomb_log, backend),
        bg.kB, bg.eps0
    )
end

_adapt_collision_bg(bg::BackgroundNeutral, ::CPU) = bg
function _adapt_collision_bg(bg::BackgroundNeutral, backend::Backend)
    return BackgroundNeutral(
        bg.m,
        _adapt_coll_field(bg.n, backend),
        _adapt_coll_field(bg.T, backend),
        _adapt_coll_field(bg.u, backend),
        bg.kB
    )
end
_adapt_collision_bg(bg::AbstractNeutralBackground, ::CPU) = bg
_adapt_collision_bg(bg::AbstractNeutralBackground, backend::Backend) =
    Adapt.adapt(backend, bg)

_adapt_collision(c::NoCollision, ::CPU) = c
_adapt_collision(c::NoCollision, ::Backend) = c
_adapt_collision(c::LangevinCollision, ::CPU) = c
function _adapt_collision(c::LangevinCollision, backend::Backend)
    return LangevinCollision(
        _adapt_coll_field(c.ν, backend),
        _adapt_coll_field(c.T, backend),
        _adapt_coll_field(c.u, backend),
        c.kB
    )
end
_adapt_collision(c::CoulombCollision, ::CPU) = c
function _adapt_collision(c::CoulombCollision, backend::Backend)
    return CoulombCollision(
        _adapt_collision_bg(c.background, backend),
        c.substep_tol,
        c.max_substeps
    )
end
_adapt_collision(c::MCCCollision, ::CPU) = c
function _adapt_collision(c::MCCCollision, backend::Backend)
    return MCCCollision(
        _adapt_collision_bg(c.background, backend),
        map(ch -> Adapt.adapt(backend, ch), c.channels),
        c.ν_max
    )
end
_adapt_collision(c::NeutralAtmosphere, ::CPU) = c
function _adapt_collision(c::NeutralAtmosphere, backend::Backend)
    return NeutralAtmosphere(map(s -> _adapt_collision(s, backend), c.species), c.ν_max)
end
_adapt_collision(c::ChargeStateCollision, ::CPU) = c
function _adapt_collision(c::ChargeStateCollision, backend::Backend)
    return ChargeStateCollision(c.states, map(m -> _adapt_collision(m, backend), c.models))
end
_adapt_collision(c::CompositeCollision, ::CPU) = c
function _adapt_collision(c::CompositeCollision, backend::Backend)
    return CompositeCollision(map(m -> _adapt_collision(m, backend), c.models))
end
_adapt_collision(c::SpontaneousTransition, ::CPU) = c
function _adapt_collision(c::SpontaneousTransition, backend::Backend)
    return SpontaneousTransition(
        _adapt_coll_field(c.rate, backend), c.new_state, c.kind, c.ν_max
    )
end
_adapt_collision(c::AbstractCollisionModel, ::CPU) = c
_adapt_collision(c::AbstractCollisionModel, backend::Backend) = Adapt.adapt(backend, c)

@inline _supports_ka_atomic(::CPU) = false
@inline _supports_ka_atomic(b::Backend) = nameof(typeof(b)) !== :JLBackend

struct _AtomicRadialDepositionRecorder{H <: RadialDepositionHistogram} <:
    AbstractCollisionRecorder
    hist::H
end

Adapt.adapt_structure(to, rec::_AtomicRadialDepositionRecorder) =
    _AtomicRadialDepositionRecorder(Adapt.adapt(to, rec.hist))

@inline function TestParticle._record_event!(
        rec::_AtomicRadialDepositionRecorder, t, r::SVector{3}, v_before::SVector{3},
        v_after::SVector{3}, ΔE, E_sec, kind::ReactionKind,
        ::Int16, ::Int16, ::Int8, ::Int8,
    )
    h = rec.hist
    T = eltype(h.energy_loss)
    CI = eltype(h.counts)
    b = radial_bin(h, r)
    b > Int32(0) || return nothing
    @inbounds begin
        @atomic h.energy_loss[b] += T(ΔE)
        @atomic h.secondary_energy[b] += T(E_sec)
        @atomic h.counts[b] += one(CI)
        if kind == REACTION_IONIZATION
            @atomic h.ionization_counts[b] += one(CI)
        elseif kind == REACTION_EXCITATION
            @atomic h.excitation_counts[b] += one(CI)
        elseif kind == REACTION_CAPTURE
            @atomic h.capture_counts[b] += one(CI)
        elseif kind == REACTION_STRIPPING
            @atomic h.stripping_counts[b] += one(CI)
        end
    end
    return nothing
end

@inline function TestParticle._adapt_recorder_for_backend(
        h::RadialDepositionHistogram, backend::Backend
    )
    h_dev = _is_on_backend(h.counts, backend) ? h : Adapt.adapt(backend, h)
    return _supports_ka_atomic(backend) ? _AtomicRadialDepositionRecorder(h_dev) : h_dev
end

function TestParticle._sync_recorder_from_backend!(
        host_h::RadialDepositionHistogram, dev_rec::_AtomicRadialDepositionRecorder
    )
    return _sync_recorder_from_backend!(host_h, dev_rec.hist)
end
function TestParticle._sync_recorder_from_backend!(
        host_h::RadialDepositionHistogram, dev_h::RadialDepositionHistogram
    )
    host_h === dev_h && return nothing
    copyto!(host_h.energy_loss, dev_h.energy_loss)
    copyto!(host_h.secondary_energy, dev_h.secondary_energy)
    copyto!(host_h.counts, dev_h.counts)
    copyto!(host_h.ionization_counts, dev_h.ionization_counts)
    copyto!(host_h.excitation_counts, dev_h.excitation_counts)
    copyto!(host_h.capture_counts, dev_h.capture_counts)
    copyto!(host_h.stripping_counts, dev_h.stripping_counts)
    return nothing
end

@kernel function _trace_boris_collisional_kernel!(
        xv_out, @Const(xv_in), p, @Const(dt), @Const(t0), @Const(nt),
        collisions, alg, @Const(boundary), @Const(seed), collision_counts,
        @Const(states_in), states_out, fates, recorder, has_states, @Const(E_min),
    )
    i = @index(Global)
    @inbounds begin
        r = SVector(xv_in[i, 1], xv_in[i, 2], xv_in[i, 3])
        v = SVector(xv_in[i, 4], xv_in[i, 5], xv_in[i, 6])
        state0 = states_in === nothing ? Int8(1) : Int8(states_in[i])
    end
    T = eltype(r)
    p_i = _particle_params(p, i)
    v2_min = _thermal_v2_cutoff(T, p_i, E_min)
    r_f, v_f, ncoll_tot, state_f, fate_f = _advance_collisional_particle(
        r, v, p_i, T(dt), T(t0), nt,
        collisions, alg, boundary, seed, i, state0, has_states, recorder, v2_min
    )
    if collision_counts !== nothing
        @inbounds collision_counts[i] = ncoll_tot
    end
    if states_out !== nothing
        @inbounds states_out[i] = eltype(states_out)(state_f)
    end
    if fates !== nothing
        @inbounds fates[i] = _encode_fate(eltype(fates), fate_f)
    end
    @inbounds begin
        xv_out[i, 1] = r_f[1]
        xv_out[i, 2] = r_f[2]
        xv_out[i, 3] = r_f[3]
        xv_out[i, 4] = v_f[1]
        xv_out[i, 5] = v_f[2]
        xv_out[i, 6] = v_f[3]
    end
end

function TestParticle._trace_boris_collisional_device!(
        xv_out::AbstractMatrix, xv_in::AbstractMatrix, p, dt::Real, t0::Real,
        nt::Integer, collisions::AbstractCollisionModel,
        alg, boundary::AbstractBoundary, seed_u64::UInt64, props,
        collision_counts, states_in, states_out, fates, E_min_arg,
        recorder::AbstractCollisionRecorder, has_states::Val{HasStates},
        backend::Backend, workgroup_size::Int,
    ) where {HasStates}
    n = size(xv_in, 1)
    props_dev = if props === nothing || _is_on_backend(props, backend)
        props
    else
        Adapt.adapt(backend, props)
    end
    states_in_dev = if states_in === nothing || _is_on_backend(states_in, backend)
        states_in
    else
        Adapt.adapt(backend, states_in)
    end
    p_dev0 = adapt_params(_wrap_props(p, props_dev), backend)
    p_dev = if props === nothing && hasproperty(p, :m) && !hasproperty(p_dev0, :m)
        (; p_dev0..., m = p.m)
    else
        p_dev0
    end
    coll_dev = _adapt_collision(collisions, backend)
    b_dev = Adapt.adapt(backend, boundary)
    rec_dev = _adapt_recorder_for_backend(recorder, backend)
    kernel! = _trace_boris_collisional_kernel!(backend, workgroup_size)
    kernel!(
        xv_out, xv_in, p_dev, dt, t0, nt, coll_dev, alg, b_dev, seed_u64,
        collision_counts, states_in_dev, states_out, fates, rec_dev, has_states,
        E_min_arg; ndrange = n
    )
    _sync(backend)
    _sync_recorder_from_backend!(recorder, rec_dev)
    return xv_out
end

# --- GPU Field Adaptation ---

BorisPushers.adapt_field_to_gpu(field::Field, ::CPU) = field
BorisPushers.adapt_field_to_gpu(field::ZeroField, ::CPU) = field
BorisPushers.adapt_field_to_gpu(field::ZeroField, ::Backend) = field
BorisPushers.adapt_field_to_gpu(slab::GPUGridSlab, ::CPU) = slab
BorisPushers.adapt_field_to_gpu(slab::GPUGridSlab, backend::Backend) =
    Adapt.adapt(backend, slab)

function BorisPushers.adapt_field_to_gpu(field::Field, backend::Backend)
    raw = field.field_function
    adapted_func = raw isa Function ? BorisPushers.adapt_field_to_gpu(raw, backend) :
        Adapt.adapt(backend, raw)
    return Field{is_time_dependent(field), typeof(adapted_func)}(adapted_func)
end

BorisPushers.adapt_field_to_gpu(f::Function, backend::Backend) = Adapt.adapt(backend, f)

function BorisPushers.adapt_field_to_gpu(
        fi::Union{
            FieldInterpolator, FieldInterpolator2D, FieldInterpolator1D,
            SphericalFieldInterpolator,
        },
        backend::Backend
    )
    backend isa CPU && return fi
    return _to_gpu_grid(fi, backend)
end

BorisPushers.adapt_field_to_gpu(ef::PerpField, ::CPU) = ef
function BorisPushers.adapt_field_to_gpu(ef::PerpField, backend::Backend)
    E_gpu = BorisPushers.adapt_field_to_gpu(ef.E, backend)
    B_gpu = BorisPushers.adapt_field_to_gpu(ef.B, backend)
    return PerpField{is_time_dependent(ef), typeof(E_gpu), typeof(B_gpu)}(E_gpu, B_gpu)
end

if isdefined(BorisPushers, :_adapt_E_to_gpu)
    function BorisPushers._adapt_E_to_gpu(
            ef::PerpField, backend::Backend, B_host, B_gpu
        )
        backend isa CPU && return ef
        E_gpu = BorisPushers.adapt_field_to_gpu(ef.E, backend)
        B_inner = ef.B === B_host ? _SameB(B_gpu) :
            BorisPushers.adapt_field_to_gpu(ef.B, backend)
        return PerpField{
            is_time_dependent(ef), typeof(E_gpu), typeof(B_inner),
        }(E_gpu, B_inner)
    end
end

end # module TestParticleBorisPushersKAExt
