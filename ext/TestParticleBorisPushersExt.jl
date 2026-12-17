module TestParticleBorisPushersExt

using TestParticle
import TestParticle: TraceProblem, FullOrbit, RelativisticOrbit, AdaptiveHybrid,
    AbstractAdiabaticityCriterion, CurvatureAdiabaticity, GradBAdiabaticity,
    CombinedAdiabaticity, JacobianAdiabaticity,
    _equations_model, _speed_of_light, _lorentz_factor, _model,
    AbstractField, Field, ZeroField, PerpField, FieldInterpolator, FieldInterpolator1D,
    FieldInterpolator2D, SphericalFieldInterpolator, GPUGridSlab,
    AbstractBoundary, OpenBoundary, AbsorbingShell, apply_boundary,
    ExitFate, FATE_ACTIVE, FATE_OUTSIDE, FATE_THERMALIZED, FATE_MAX_SUBSTEPS,
    _apply_boundary_fate,
    _to_gpu_grid, _project_perp, _eval_E_with_B,
    get_x, get_magnetic_properties, _promote_p, _promote_ad_type, _promote_ad_val,
    _gc_to_full, _gc_state_at_switch, _gc_switch_state_checked,
    init_gc_integrator, reinit_gc_integrator!, gc_step!,
    is_time_dependent, _foreach_chunk, ODE_DEFAULT_ISOUTOFDOMAIN, DEFAULT_PROB_FUNC,
    _isoutside_callback,
    AbstractDetector, _detector_signed_distance, _detector_valid_intersection,
    _segment_crossing_fraction, trace_first_crossing, trace_first_crossing!,
    trace_boris_subcycled!, trace_boris_collisional!, _run_backward_pass,
    AbstractCollisionModel, NoCollision, CompositeCollision,
    AbstractNeutralBackground, BackgroundPlasma, BackgroundNeutral,
    LangevinCollision, CoulombCollision,
    TabulatedCrossSection, ElasticCollision, ChargeExchangeCollision,
    ExcitationCollision, IonizationCollision, MCCCollision,
    NeutralAtmosphere, ChargeStateCollision, SpontaneousTransition, _ScaledRate,
    AbstractCollisionRecorder, NoRecorder, CollisionEventRecorder,
    RadialDepositionHistogram, ReactionKind,
    REACTION_IONIZATION, REACTION_EXCITATION, REACTION_CAPTURE, REACTION_STRIPPING,
    radial_bin, _make_local_recorder, _merge_recorder!, _record_event!,
    OpticalDepthBoris, _estimate_collision_rate, index_chunks,
    _make_particle_rng, _apply_collision, _apply_collision_state,
    _has_charge_states, _rng_seed

using BorisPushers
import BorisPushers: AbstractBoris, Boris, AdaptiveBoris, MultistepBoris,
    AdaptiveMultistepBoris, Vay, AdaptiveVay, HigueraCary, AdaptiveHigueraCary,
    CachedFields, update_velocity, update_velocity_half,
    update_velocity_node, update_velocity_resync, advance_boris, adapt_field_to_gpu,
    adapt_params, _node_fields,
    SavingPlan, use_saveat, saveat_reached, saveat_interpolate, _span_direction

using BorisPushers: Backend, CPU, KA, @kernel, @index, @Const

TestParticle.default_boris_alg(::Val{:default}) = Boris()

@static if isdefined(BorisPushers, :_particle_params)
    import BorisPushers: _particle_params, _wrap_props, _is_on_backend, _sync
else
    @inline _particle_params(p, i) = p
    @inline _wrap_props(p, ::Nothing) = p
    @inline _wrap_props(p, props) = throw(
        ArgumentError("Per-particle `props` requires BorisPushers >= 0.3.2.")
    )
    @inline _is_on_backend(::Array, ::CPU) = true
    @inline _is_on_backend(::Array, ::Backend) = false
    @inline _is_on_backend(a::AbstractArray, backend::Backend) =
        KA.get_backend(a) == backend
    @inline function _sync(backend::B) where {B <: Backend}
        nameof(B) === :JLBackend && return nothing
        return KA.synchronize(backend)
    end
end

using SciMLBase: AbstractEnsembleProblem, AbstractODEProblem, BasicEnsembleAlgorithm,
    EnsembleProblem, EnsembleSolution, EnsembleContext,
    FullSpecialize, LinearInterpolation, ODEProblem, ReturnCode,
    build_solution, isadaptive, EnsembleSerial, EnsembleThreads, CallbackSet,
    DiscreteCallback, terminate!, generate_sim_seeds, get_proposed_dt, value
import SciMLBase: solve, __solve

using LinearAlgebra: norm, ⋅, ×
using MuladdMacro: @muladd
using StaticArrays: SVector, SA, StaticArray
import Adapt
using Random: default_rng, Xoshiro
using PrecompileTools: @setup_workload, @compile_workload

# --- Boris ODE Problem Adaptation ---

const FOProblem = TraceProblem{FullOrbit}
const RelFOProblem = TraceProblem{RelativisticOrbit}
const BorisProblem = Union{FOProblem, RelFOProblem}
const RelOnlyBoris = Union{Vay, AdaptiveVay, HigueraCary, AdaptiveHigueraCary}

_boris_rhs(u, p, t) = nothing
_boris_rel_rhs(u, p, t) = nothing
_boris_rhs!(du, u, p, t) = nothing
_boris_rel_rhs!(du, u, p, t) = nothing
_equations_model(::typeof(_boris_rhs)) = FullOrbit
_equations_model(::typeof(_boris_rel_rhs)) = RelativisticOrbit
_equations_model(::typeof(_boris_rhs!)) = FullOrbit
_equations_model(::typeof(_boris_rel_rhs!)) = RelativisticOrbit

# Boris solvers build their own update from `p.q2m`, `p.E`, `p.B`, and optional `p.F`
# (plus `c` for relativistic orbits); `AdaptiveHybrid` only supports `FullOrbit` without `F`.
const _BORIS_HAS_FORCE = isdefined(BorisPushers, :_is_zero_force)
const _BORIS_HAS_DIRECT_SOLVE = isdefined(BorisPushers, :_solve_boris_direct)

@static if _BORIS_HAS_FORCE
    BorisPushers._is_zero_force(::ZeroField) = true
end

@inline function _check_boris_force(p)
    if !_BORIS_HAS_FORCE && hasproperty(p, :F) && !(p.F isa Union{ZeroField, Nothing})
        throw(
            ArgumentError(
                "External force `F` in Boris solvers requires BorisPushers >= 0.3.2."
            )
        )
    end
    return nothing
end

function _check_boris_problem(prob, alg::AbstractBoris = Boris())
    M = _equations_model(prob.f)
    M in (FullOrbit, RelativisticOrbit) || throw(
        ArgumentError(
            "Boris solvers need the default `FullOrbit` or `RelativisticOrbit` equations."
        )
    )
    _check_boris_force(prob.p)
    if alg isa RelOnlyBoris && M !== RelativisticOrbit
        throw(
            ArgumentError(
                "$(nameof(typeof(alg))) requires `TraceProblem{RelativisticOrbit}`."
            )
        )
    end
    return
end

function _check_hybrid_problem(prob)
    _equations_model(prob.f) === FullOrbit && prob.p.F isa ZeroField || throw(
        ArgumentError(
            "AdaptiveHybrid needs the default `FullOrbit` equations without `F`."
        )
    )
    return
end

@inline function _boris_promote_custom_p(::Type{T}, p, c_val) where {T}
    q2m = _promote_ad_val(T, p.q2m)
    has_F = hasproperty(p, :F) && !(p.F isa Union{ZeroField, Nothing})
    has_m = hasproperty(p, :m)
    return if c_val === nothing
        if has_F
            return (; q2m, m = _promote_ad_val(T, p.m), E = p.E, B = p.B, F = p.F)
        elseif has_m
            return (; q2m, m = _promote_ad_val(T, p.m), E = p.E, B = p.B)
        else
            return (; q2m, E = p.E, B = p.B)
        end
    else
        if has_F
            return (; q2m, m = _promote_ad_val(T, p.m), E = p.E, B = p.B, F = p.F, c = c_val)
        elseif has_m
            return (; q2m, m = _promote_ad_val(T, p.m), E = p.E, B = p.B, c = c_val)
        else
            return (; q2m, E = p.E, B = p.B, c = c_val)
        end
    end
end

@inline function _boris_promote_p(::FOProblem, ::Type{T}, p) where {T}
    p_T = _promote_p(T, p)
    p_T isa NamedTuple || return _boris_promote_custom_p(T, p, nothing)
    return hasproperty(p_T, :c) ? (; p_T..., c = nothing) : p_T
end

@inline function _boris_promote_p(::RelFOProblem, ::Type{T}, p) where {T}
    p_T = _promote_p(T, p)
    c_val = _promote_ad_val(T, _speed_of_light(p))
    return p_T isa NamedTuple ? (; p_T..., c = c_val) :
        _boris_promote_custom_p(T, p, c_val)
end

function __solve(
        eprob::EnsembleProblem{<:TraceProblem}, alg::AbstractBoris, ens::EnsembleKernel;
        collisions::AbstractCollisionModel = NoCollision(),
        kwargs...
    )
    collisions isa NoCollision || throw(
        ArgumentError(
            "EnsembleKernel does not accept `collisions`; use `trace_boris_collisional!` " *
                "for batched GPU/CPU collisional tracing or `EnsembleThreads`/`EnsembleSerial`."
        )
    )
    base_prob = eprob.prob
    _check_boris_problem(base_prob, alg)
    base_model = _equations_model(base_prob.f)
    base_F = hasproperty(base_prob.p, :F) ? base_prob.p.F : ZeroField()
    T = eltype(base_prob.u0)
    adapted_base = TraceProblem{base_model}(
        base_prob.f, base_prob.u0, base_prob.tspan,
        _boris_promote_p(base_prob, T, base_prob.p);
        prob_func = base_prob.prob_func
    )
    prob_func = eprob.prob_func
    wrapped_prob_func = if prob_func === DEFAULT_PROB_FUNC
        DEFAULT_PROB_FUNC
    else
        (prob, ctx) -> (
            new_prob = prob_func(prob, ctx);
            _check_boris_problem(new_prob, alg);
            _equations_model(new_prob.f) === base_model || throw(
                ArgumentError("prob_func cannot change the orbit model in EnsembleKernel.")
            );
            new_F = hasproperty(new_prob.p, :F) ? new_prob.p.F : ZeroField();
            (
                new_F === base_F ||
                    (new_F isa Union{ZeroField, Nothing} && base_F isa Union{ZeroField, Nothing}) ||
                    new_F == base_F
            ) || throw(
                ArgumentError(
                    "prob_func cannot change external force `F` in EnsembleKernel; " *
                        "set `F` on the base problem instead."
                )
            );
            new_prob
        )
    end
    eprob_adapted = EnsembleProblem(
        adapted_base;
        prob_func = wrapped_prob_func,
        output_func = eprob.output_func,
        reduction = eprob.reduction,
        u_init = eprob.u_init,
        safetycopy = eprob.safetycopy
    )
    return invoke(
        __solve,
        Tuple{AbstractEnsembleProblem, AbstractBoris, EnsembleKernel},
        eprob_adapted, alg, ens; kwargs...
    )
end

@inline _is_mutable_boris_u0(::Nothing, ::StaticArray) = Val(false)
@inline _is_mutable_boris_u0(::Nothing, u0) = Val(false)
@inline _is_mutable_boris_u0(callback, ::StaticArray) = Val(false)
@inline _is_mutable_boris_u0(callback, u0) = Val(true)

@inline function _scale_boris_p(p::NamedTuple, state::Int8)
    state == Int8(1) && return p
    q2m_scaled = oftype(p.q2m, state) * p.q2m
    return hasproperty(p, :q) ?
        (; p..., q = oftype(p.q, state) * p.q, q2m = q2m_scaled) :
        (; p..., q2m = q2m_scaled)
end

function _boris_problem(
        prob::BorisProblem, ::Type{T} = eltype(prob.u0), ::Val{Mutable} = Val(false),
        initial_state::Int8 = Int8(1)
    ) where {T, Mutable}
    tspan = (_promote_ad_val(T, prob.tspan[1]), _promote_ad_val(T, prob.tspan[2]))
    p = _scale_boris_p(_boris_promote_p(prob, T, prob.p), initial_state)
    if Mutable
        rhs! = prob isa RelFOProblem ? _boris_rel_rhs! : _boris_rhs!
        return ODEProblem{true, FullSpecialize}(rhs!, Vector{T}(prob.u0), tspan, p)
    else
        rhs = prob isa RelFOProblem ? _boris_rel_rhs : _boris_rhs
        return ODEProblem{false, FullSpecialize}(rhs, SVector{6, T}(prob.u0), tspan, p)
    end
end

function _boris_initial_dt(prob::BorisProblem, alg; dtmax = nothing)
    hasproperty(alg, :safety) ||
        throw(ArgumentError("$(nameof(typeof(alg))) needs a time step `dt`."))
    q2m = prob.p.q2m
    u0 = prob.u0
    r0 = SVector{3}(u0[1], u0[2], u0[3])
    v0 = SVector{3}(u0[4], u0[5], u0[6])
    Bmag = norm(prob.p.B(r0, prob.tspan[1]))
    ω = abs(q2m) * Bmag
    tdir = sign(prob.tspan[2] - prob.tspan[1])
    if iszero(ω)
        dtmax !== nothing && return tdir * abs(dtmax)
        throw(ArgumentError("Magnetic field vanishes at tspan[1]; pass `dt` or `dtmax`."))
    end
    γ = _lorentz_factor(v0, _model(prob), prob.p)
    dt_val = (2π * alg.safety * γ) / ω
    dtmax !== nothing && (dt_val = min(dt_val, abs(dtmax)))
    return tdir * dt_val
end

function _boris_check_limits(prob::BorisProblem, dt, adaptive::Bool, maxiters)
    dt_val = value(dt)
    t0_val = value(prob.tspan[1])
    t1_val = value(prob.tspan[2])
    timescale = max(abs(t0_val), abs(t1_val), abs(t1_val - t0_val))
    min_dt = 10 * eps(typeof(dt_val)) * timescale
    if abs(dt_val) < min_dt
        throw(
            ArgumentError(
                "time step dt is too small, violating min_dt = 10 * eps(typeof(dt))"
            )
        )
    end

    if !adaptive
        ttotal_val = t1_val - t0_val
        nt = abs(round(Int, ttotal_val / dt_val))
        if nt > maxiters
            throw(
                ArgumentError("number of iterations nt ($nt) exceeds maxiters ($maxiters)")
            )
        end
    end

    return
end

@inline _isoutside_callback(isoutside::F, ::Nothing) where {F} = _isoutside_callback(isoutside)

function _isoutside_callback(isoutside::F, fate::Base.RefValue{ExitFate}) where {F}
    isoutside === ODE_DEFAULT_ISOUTOFDOMAIN && return nothing
    condition = (u, t, integrator) -> isoutside(u, integrator.p, t)
    affect! = function (integrator)
        integrator.u = integrator.uprev
        fate[] = FATE_OUTSIDE
        return terminate!(integrator)
    end
    return DiscreteCallback(condition, affect!)
end

Base.@constprop :aggressive function solve(
        prob::TraceProblem, alg::AbstractBoris;
        saveat = (),
        dt::Union{Nothing, Real} = nothing,
        adaptive::Bool = isadaptive(alg),
        isoutside::F = ODE_DEFAULT_ISOUTOFDOMAIN,
        callback = nothing,
        save_start::Bool = true,
        save_end::Bool = true,
        save_everystep::Bool = isempty(saveat),
        save_on::Bool = true,
        dense::Bool = false,
        dtmin::Union{Nothing, Real} = nothing,
        dtmax::Union{Nothing, Real} = nothing,
        maxiters::Int = 1_000_000,
        rng = nothing,
        seed = nothing,
        collisions::AbstractCollisionModel = NoCollision(),
        boundary::AbstractBoundary = OpenBoundary(),
        initial_state::Integer = Int8(1),
        E_min::Union{Nothing, Real} = nothing,
        recorder::AbstractCollisionRecorder = NoRecorder(),
        fate::Union{Nothing, Base.RefValue{ExitFate}} = nothing,
        kwargs...
    ) where {F}
    _check_boris_problem(prob, alg)
    T = eltype(prob.u0)

    if !(collisions isa NoCollision) || !(boundary isa OpenBoundary) || !(E_min isa Nothing)
        step = if dt === nothing
            _promote_ad_val(T, _boris_initial_dt(prob, alg; dtmax))
        else
            _promote_ad_val(T, dt)
        end
        _boris_check_limits(prob, step, adaptive, maxiters)
        init_state = Int8(initial_state)
        return _solve_boris_collisional(
            prob, alg, step, saveat, isoutside, callback,
            save_start, save_end, save_everystep, maxiters,
            rng, seed, collisions, boundary, init_state, E_min, recorder, fate
        )
    end

    fate !== nothing && (fate[] = FATE_ACTIVE)
    init_state = Int8(initial_state)

    if _BORIS_HAS_DIRECT_SOLVE && callback === nothing && !dense && isempty(kwargs)
        step_dir = if dt !== nothing
            _promote_ad_val(T, dt)
        elseif !adaptive && isadaptive(alg)
            _promote_ad_val(T, _boris_initial_dt(prob, alg; dtmax))
        else
            nothing
        end
        T_sol = step_dir === nothing ? T : _promote_ad_type(T, typeof(step_dir))
        T_sol = _promote_ad_type(T_sol, typeof(prob.tspan[1]))
        T_sol = _promote_ad_type(T_sol, typeof(prob.tspan[2]))
        ode_prob = _boris_problem(prob, T_sol, Val(false), init_state)
        sol = __solve(
            ode_prob, alg;
            dt = step_dir, adaptive, saveat, save_start, save_end,
            save_everystep = isempty(saveat) && save_everystep,
            save_on, dense = false, dtmin, dtmax, maxiters, isoutside
        )
        if fate !== nothing && sol.retcode == ReturnCode.Terminated
            fate[] = FATE_OUTSIDE
        end
        return sol
    end

    step = if dt === nothing
        _promote_ad_val(T, _boris_initial_dt(prob, alg; dtmax))
    else
        _promote_ad_val(T, dt)
    end
    _boris_check_limits(prob, step, adaptive, maxiters)

    T_sol = _promote_ad_type(typeof(step), typeof(prob.tspan[1]))
    T_sol = _promote_ad_type(T_sol, typeof(prob.tspan[2]))
    mut_u0 = _is_mutable_boris_u0(callback, prob.u0)
    ode_prob = _boris_problem(prob, T_sol, mut_u0, init_state)
    cb_out = _isoutside_callback(isoutside, fate)
    cb = cb_out === nothing ? callback :
        callback === nothing ? cb_out : CallbackSet(cb_out, callback)

    kw_fb = (
        ; dt = step, adaptive, saveat, save_start, save_end,
        save_everystep = isempty(saveat) && save_everystep,
        save_on, maxiters, callback = cb, dense, kwargs...,
    )
    dtmin !== nothing && (kw_fb = (; kw_fb..., dtmin))
    dtmax !== nothing && (kw_fb = (; kw_fb..., dtmax))
    return __solve(ode_prob, alg; kw_fb...)
end

@static if isdefined(SciMLBase, :supports_solve_rng)
    SciMLBase.supports_solve_rng(::TraceProblem, ::AbstractBoris) = true
    SciMLBase.supports_solve_rng(::TraceProblem, ::OpticalDepthBoris) = true
end

# --- AdaptiveHybrid Solver Implementation ---

@inline function solve(
        prob::TraceProblem, alg::AdaptiveHybrid,
        ensemblealg::EA = EnsembleSerial();
        trajectories::Int = 1,
        saveat = (),
        isoutside::F = ODE_DEFAULT_ISOUTOFDOMAIN,
        save_start::Bool = true, save_end::Bool = true,
        save_everystep::Bool = true, verbose::Bool = false,
        seed::Union{Nothing, Integer} = nothing
    ) where {EA <: BasicEnsembleAlgorithm, F}
    _check_hybrid_problem(prob)
    length(prob.u0) == 6 ||
        throw(ArgumentError("u0 must have 6 elements (full orbit state)."))
    prob.tspan[2] != prob.tspan[1] ||
        throw(ArgumentError("tspan[2] must not equal tspan[1]."))
    plan = SavingPlan(saveat, prob.tspan, typeof(prob.tspan[1]))
    args = (
        ensemblealg, prob, trajectories, alg,
        plan, isoutside, save_start, save_end, save_everystep, verbose, seed,
    )
    return alg.save_adiabaticity ? _solve(args..., Val(true)) : _solve(args..., Val(false))
end

@inline function _solve(
        ensemblealg::Union{EnsembleSerial, EnsembleThreads}, prob::FOProblem,
        trajectories, alg::AdaptiveHybrid,
        plan, isoutside::F,
        save_start, save_end, save_everystep, verbose, seed, v_save::Val{SaveAdia}
    ) where {F, SaveAdia}
    # The seeds of SciMLBase's ensemble solve, so every solver draws the same states.
    sim_seeds = (isnothing(seed) || prob.prob_func === DEFAULT_PROB_FUNC) ? nothing :
        generate_sim_seeds(nothing, seed, trajectories)
    trajectories >= 1 ||
        throw(ArgumentError("trajectories must be >= 1; got $trajectories."))
    if trajectories == 1
        t0 = time_ns()
        sol_1 = _hybrid_one(
            prob, 1, alg, plan, isoutside, save_start, save_end, save_everystep,
            verbose, sim_seeds, nothing, v_save, Val(false)
        )
        elapsed_time = (time_ns() - t0) * 1.0e-9
        return EnsembleSolution([sol_1], elapsed_time, true)
    end

    t0 = time_ns()
    sol_1, integrator_gc_1 = _hybrid_one(
        prob, 1, alg, plan, isoutside, save_start, save_end, save_everystep,
        verbose, sim_seeds, nothing, v_save, Val(true)
    )
    sols = Vector{typeof(sol_1)}(undef, trajectories)
    sols[1] = sol_1
    sols_out = if ensemblealg isa EnsembleSerial
        _hybrid_adaptive_serial!(
            sols, prob, 2:trajectories, alg, plan, isoutside,
            save_start, save_end, save_everystep, verbose, sim_seeds,
            integrator_gc_1, v_save
        )
    else
        _hybrid_adaptive_threads!(
            sols, prob, trajectories, alg, plan, isoutside,
            save_start, save_end, save_everystep, verbose, sim_seeds, v_save
        )
    end
    elapsed_time = (time_ns() - t0) * 1.0e-9

    return EnsembleSolution(sols_out, elapsed_time, true)
end

@inline _to_time_type(::Type{Tt}, x) where {Tt <: AbstractFloat} = Tt(value(x))
@inline _to_time_type(::Type{Tt}, x) where {Tt} = Tt(x)

@inline _adia_metric(κ, ∇B, JB, inv_Bmag, ::CurvatureAdiabaticity) = norm(κ)
@inline _adia_metric(κ, ∇B, JB, inv_Bmag, ::GradBAdiabaticity) = norm(∇B) * inv_Bmag
@inline _adia_metric(κ, ∇B, JB, inv_Bmag, ::JacobianAdiabaticity) =
    sqrt(sum(abs2, JB)) * inv_Bmag
@inline _adia_metric(κ, ∇B, JB, inv_Bmag, ::CombinedAdiabaticity) =
    max(norm(κ), norm(∇B) * inv_Bmag)
@inline function _adia_value(mp, q, m, vpar, μ, alg::AdaptiveHybrid)
    (; ∇B, κ, Bmag, JB) = mp
    iszero(Bmag) && return oftype(Bmag, Inf)
    inv_Bmag = inv(Bmag)
    q2m = q / m
    v2 = vpar * vpar + 2 * (μ / m) * Bmag
    v_tot = iszero(v2) ? zero(float(v2)) : sqrt(v2)
    ρ = v_tot * inv_Bmag / abs(q2m)
    return ρ * _adia_metric(κ, ∇B, JB, inv_Bmag, alg.adiabaticity)
end

@muladd @inline function _frame_vpar_μ(v, E, b̂, Bmag, m)
    inv_Bmag = inv(Bmag)
    vpar = b̂ ⋅ v
    w = v - vpar * b̂ - (E × b̂) * inv_Bmag
    return vpar, m * (w ⋅ w) * (inv_Bmag / 2)
end

# Check both the particle and its candidate guiding center: near a field null
# `r - ρ(r)` can land far away in an adiabatic field, while on a symmetry axis
# `κ(r)` can vanish even though `X_gc` sits in strong curvature.
@inline function _fo_adia_from_mp(
        r::SVector{3, T}, v, E_r, mp_r, Efunc, Bfunc, q, m, t, alg::AdaptiveHybrid,
        short_circuit::Bool
    ) where {T}
    iszero(mp_r.Bmag) && return oftype(mp_r.Bmag, Inf)
    vpar_r, μ_r = _frame_vpar_μ(v, E_r, mp_r.b̂, mp_r.Bmag, m)
    ϵ_r = _adia_value(mp_r, q, m, vpar_r, μ_r, alg)
    short_circuit && ϵ_r >= T(alg.threshold_fo_to_gc) && return ϵ_r

    q2m = q / m
    X_gc = r - (mp_r.B × v) / (q2m * (mp_r.B ⋅ mp_r.B))
    mp_gc = get_magnetic_properties(X_gc, t, Bfunc)
    iszero(mp_gc.Bmag) && return oftype(mp_gc.Bmag, Inf)
    E_gc = SVector{3, T}(_eval_E_with_B(Efunc, Bfunc, mp_gc.B, X_gc, t))
    vpar_gc, μ_gc = _frame_vpar_μ(v, E_gc, mp_gc.b̂, mp_gc.Bmag, m)
    ϵ_gc = _adia_value(mp_gc, q, m, vpar_gc, μ_gc, alg)
    return max(ϵ_r, ϵ_gc)
end

@inline function _fo_adia_value(
        r::SVector{3, T}, v, E_r, Efunc, Bfunc, q, m, t, alg::AdaptiveHybrid
    ) where {T}
    mp_r = get_magnetic_properties(r, t, Bfunc)
    ϵ = _fo_adia_from_mp(r, v, E_r, mp_r, Efunc, Bfunc, q, m, t, alg, false)
    return ϵ, mp_r.Bmag
end

@inline function _fo_dt(alg, q2m, Bmag)
    ω = abs(q2m) * Bmag
    dt = 2π * alg.safety_fo / ω # Inf for a vanishing field, hence clipped to dtmax
    return clamp(dt, alg.dtmin, alg.dtmax)
end

# Compare against the absolute deadline also used to clip steps. Subtracting
# `t - t_last_check` can round just below `check_dt` right after a step landed on
# the deadline, which would skip the check and leave the following step unclipped.
@inline function _check_due(it, t, t_last_check, check_interval, deadline, tdir)
    scale = max(abs(t), abs(t_last_check), abs(deadline))
    tol = scale isa AbstractFloat ? 4 * eps(scale) : zero(scale)
    return tdir * (t - t_last_check) > zero(t) &&
        (it % check_interval == 0 || tdir * (t - deadline) + tol >= zero(t))
end

"""
Multiplier on the check interval while the solver is in the full-orbit mode: `1`
next to the exit threshold `β`, growing with `ϵ/β` up to `check_margin_max`. `ϵ`
changes by `O(ϵ)` over one curvature radius, so an `ϵ` that is a factor `k` above
`β` needs of order `k` of those excursions before the mode can flip; checking in
between only costs time. The guiding-center side is deliberately left at the
nominal interval: shortening it there would delay detection of a transition
*into* a non-adiabatic region, which is the case the check exists for.
"""
@inline function _check_scale(ϵ, alg, mode)
    mode === :FO || return 1.0
    β = alg.threshold_fo_to_gc
    iszero(β) && return 1.0
    return clamp(ϵ / β - 1, 1.0, alg.check_margin_max)
end

@inline function _hybrid_save!(
        traj, tsave, plan, isave, t_last, y_last, t_out, y_out
    )
    if use_saveat(plan)
        nsave = length(plan.times)
        while isave <= nsave && saveat_reached(plan.times[isave], t_out, plan.dir)
            t_target = plan.times[isave]
            push!(traj, saveat_interpolate(t_last, y_last, t_out, y_out, t_target))
            push!(tsave, t_target)
            isave += 1
        end
    else
        push!(traj, y_out)
        push!(tsave, t_out)
    end

    return isave, t_out, y_out
end

# Out of line: inlined `@info` expansions in the hot loop slow it down whenever
# `verbose` is not a compile-time constant.
@noinline _log_mode(msg, ϵ, t) = @info msg ϵ t
@noinline _log_mode(msg, ϵ, t, r) = @info msg ϵ t r

@inline _record_adia!(::Val{false}, adia_t, adia_vals, adia_mode, tc, ec, mc) = nothing
@inline function _record_adia!(::Val{true}, adia_t, adia_vals, adia_mode, tc, ec, mc)
    if !isempty(adia_t) && adia_t[end] == tc
        adia_vals[end] = ec
        adia_mode[end] = mc
    else
        push!(adia_t, tc)
        push!(adia_vals, ec)
        push!(adia_mode, mc)
    end
    return nothing
end

# Tighten the guiding-center step check cadence down to every step once ε exceeds
# a quarter of `threshold_gc_to_fo`, leaving deeply adiabatic runs at the nominal
# `check_interval`.
@inline function _gc_check_interval(ϵ::T, alg::AdaptiveHybrid) where {T}
    α = T(alg.threshold_gc_to_fo)
    iszero(α) && return 1
    r = ϵ / α
    r <= T(1 // 4) && return alg.check_interval
    scale = clamp((T(2 // 5) - r) / T(3 // 20), zero(T), one(T))
    return max(1, round(Int, value(alg.check_interval * scale)))
end

@inline function _advance_gc_state(
        t_next, dt_step, y_next::SVector{5, T}, B_next, Bmag_next::T,
        phase::T, Bmag_curr::T, q2m, q, m, Efunc, need_full::Bool
    ) where {T}
    phase_next = T(mod2pi(phase - dt_step * (q2m * (Bmag_curr + Bmag_next)) / 2))
    xv_full = need_full ? _gc_to_full(
            y_next, Efunc, B_next, Bmag_next, q, m, t_next, phase_next
        ) : zero(SVector{6, T})
    return phase_next, xv_full
end

@inline function _enter_fo_from_gc(
        xv_fo, p_fo, q2m, t, dt_gc, tdir, alg, clip_dt::Bool
    )
    r = xv_fo[SVector(1, 2, 3)]
    v = xv_fo[SVector(4, 5, 6)]
    fields = _node_fields(p_fo, r, t)
    Tt = typeof(t)
    dt_lim = _to_time_type(Tt, _fo_dt(alg, q2m, norm(fields.B(r, t))))
    dt = clip_dt ? tdir * _to_time_type(Tt, clamp(abs(dt_gc), alg.dtmin, dt_lim)) :
        tdir * dt_lim
    v = update_velocity_half(v, r, dt, t, fields, Boris())
    return r, v, dt
end

struct _GCCheckpoint{Tt, T}
    t::Tt
    xv_gc::SVector{5, T}
    phase::T
    Bmag::T
    ϵ::T
    dt::Tt
    steps::Int
    isave::Int
    t_last::Tt
    y_last::SVector{6, T}
    ntraj::Int
end

@inline function _restore_gc_checkpoint!(gc_chk::_GCCheckpoint, traj, tsave)
    resize!(traj, gc_chk.ntraj)
    resize!(tsave, gc_chk.ntraj)
    return (
        gc_chk.t, gc_chk.xv_gc, gc_chk.phase, gc_chk.Bmag, gc_chk.ϵ,
        gc_chk.dt, gc_chk.steps, gc_chk.isave, gc_chk.t_last, gc_chk.y_last,
    )
end

@inline function _bisect_gc_to_fo!(
        integrator_gc, t::Tt, t_hi::Tt, xv_gc::SVector{5, T}, phase::T, Bmag_curr::T,
        ϵ::T, p_gc, q2m, q, m, Efunc, Bfunc, alg::AdaptiveHybrid,
        tspan_end::Tt, isoutside::F, need_save_gc::Bool,
        traj, tsave, plan, isave::Int, t_last::Tt, y_last::SVector{6, T},
        v_save::Val{SaveAdia}, adia_t, adia_vals, adia_mode,
        steps::Int, overshoot_limit::T
    ) where {Tt, T, F, SaveAdia}
    switched_at_boundary = false
    xv_fo = zero(SVector{6, T})
    for _ in 1:16
        dt_fo_loc = _to_time_type(Tt, _fo_dt(alg, q2m, Bmag_curr))
        abs(t_hi - t) <= dt_fo_loc / 2 && break
        dt_mid = (t_hi - t) / 2
        reinit_gc_integrator!(integrator_gc, xv_gc, (t, tspan_end), p_gc, dt_mid)
        code_m = gc_step!(integrator_gc, t + dt_mid, isoutside, p_gc, tspan_end)
        if code_m == ReturnCode.Terminated
            return (
                t, t_hi, xv_gc, phase, Bmag_curr, ϵ, xv_fo,
                isave, t_last, y_last, steps, false, code_m,
            )
        end
        code_m != ReturnCode.Success && break
        t_m = _to_time_type(Tt, integrator_gc.t)
        y_m = SVector{5, T}(integrator_gc.u)
        mp_m = get_magnetic_properties(get_x(y_m), t_m, Bfunc)
        ϵ_m = T(_adia_value(mp_m, q, m, y_m[4], y_m[5], alg))
        if ϵ_m < alg.threshold_gc_to_fo
            Bmag_m = T(mp_m.Bmag)
            phase, y_out = _advance_gc_state(
                t_m, t_m - t, y_m, mp_m.B, Bmag_m,
                phase, Bmag_curr, q2m, q, m, Efunc, need_save_gc
            )
            Bmag_curr = Bmag_m
            t = t_m
            xv_gc = y_m
            ϵ = ϵ_m
            if need_save_gc
                isave, t_last, y_last = _hybrid_save!(
                    traj, tsave, plan, isave, t_last, y_last, t, y_out
                )
            end
            _record_adia!(v_save, adia_t, adia_vals, adia_mode, t, ϵ, :GC)
            steps += 1
            steps >= alg.maxiters && break
        elseif ϵ_m <= overshoot_limit
            Bmag_m = T(mp_m.Bmag)
            phase, xv_fo = _advance_gc_state(
                t_m, t_m - t, y_m, mp_m.B, Bmag_m,
                phase, Bmag_curr, q2m, q, m, Efunc, true
            )
            Bmag_curr = Bmag_m
            t = t_m
            xv_gc = y_m
            ϵ = ϵ_m
            if need_save_gc
                isave, t_last, y_last = _hybrid_save!(
                    traj, tsave, plan, isave, t_last, y_last, t, xv_fo
                )
            end
            steps += 1
            switched_at_boundary = true
            break
        else
            t_hi = t_m
        end
    end
    if !switched_at_boundary
        xv_fo = _gc_to_full(xv_gc, Efunc, Bfunc, q, m, t, phase)
    end
    return (
        t, t_hi, xv_gc, phase, Bmag_curr, ϵ, xv_fo,
        isave, t_last, y_last, steps, switched_at_boundary, ReturnCode.Success,
    )
end

function _hybrid_one(
        prob::FOProblem, i::Int, alg::AdaptiveHybrid,
        plan, isoutside::F,
        save_start::Bool, save_end::Bool, save_everystep::Bool, verbose::Bool,
        sim_seeds, integrator_gc, v_save::Val{SaveAdia},
        ::Val{KeepInteg} = Val(true)
    ) where {F, SaveAdia, KeepInteg}
    (; tspan, p) = prob
    q2m, m, Efunc, Bfunc = p.q2m, p.m, p.E, p.B
    p_fo = (; q2m, m, E = Efunc, B = Bfunc)
    q = q2m * m
    p_gc = (; q, q2m, E = Efunc, B = Bfunc)
    Tt = typeof(tspan[1])
    tdir = _to_time_type(Tt, _span_direction(tspan))

    check_interval = alg.check_interval
    check_dt = _to_time_type(Tt, alg.check_dt)
    n_correct = alg.switch_correction

    new_prob = if prob.prob_func === DEFAULT_PROB_FUNC
        prob
    else
        sim_seed = isnothing(sim_seeds) ? nothing : sim_seeds[i]
        rng = isnothing(sim_seed) ? default_rng() : Xoshiro(sim_seed)
        p_i = prob.prob_func(prob, EnsembleContext(i, 1, 0, sim_seed, rng, nothing))
        _check_hybrid_problem(p_i)
        p_i
    end
    t = tspan[1]
    r_init = SVector{3}(new_prob.u0[1], new_prob.u0[2], new_prob.u0[3])
    v_init = SVector{3}(new_prob.u0[4], new_prob.u0[5], new_prob.u0[6])
    fields = _node_fields(p_fo, r_init, t)
    T = float(eltype(new_prob.u0))
    T = _promote_ad_type(T, typeof(q2m))
    T = _promote_ad_type(T, typeof(m))
    T = _promote_ad_type(T, typeof(tspan[1]))
    T = _promote_ad_type(T, typeof(tspan[2]))
    T = _promote_ad_type(T, eltype(fields.E.value))
    T = _promote_ad_type(T, eltype(fields.B.value))
    overshoot_limit = T(2) * T(alg.threshold_gc_to_fo)

    r = SVector{3, T}(r_init)
    v = SVector{3, T}(v_init)
    xv_fo = vcat(r, v)

    ϵ_init, Bmag_r = _fo_adia_value(r, v, fields.E(r, t), Efunc, Bfunc, q, m, t, alg)
    ϵ = T(ϵ_init)
    if ϵ < alg.threshold_gc_to_fo
        state_init, phase_init, valid_gc = _gc_switch_state_checked(
            xv_fo, Efunc, Bfunc, q, m, t, n_correct
        )
    else
        state_init = zero(SVector{5, T})
        phase_init = zero(T)
        valid_gc = false
    end
    is_adiabatic = valid_gc

    if is_adiabatic
        mode = :GC
        xv_gc = SVector{5, T}(state_init)
        phase = T(phase_init)

        Bmag_curr = T(norm(Bfunc(get_x(xv_gc), t)))
        ω = abs(q2m * Bmag_curr)
        dt = tdir * _to_time_type(Tt, 0.5 * 2π / ω)
        if integrator_gc === nothing
            integrator_gc = init_gc_integrator(xv_gc, (t, tspan[2]), p_gc, dt, alg)
        else
            reinit_gc_integrator!(integrator_gc, xv_gc, (t, tspan[2]), p_gc, dt)
        end
        verbose && _log_mode("Initial mode: GC", ϵ, t)
    else
        mode = :FO
        xv_gc = zero(SVector{5, T})
        phase = zero(T)
        dt = tdir * _to_time_type(Tt, _fo_dt(alg, q2m, Bmag_r))
        v = update_velocity_half(v, r, dt, t, fields, Boris())
        Bmag_curr = zero(T)
        verbose && _log_mode("Initial mode: FO", ϵ, t)
    end

    initial_capacity = if use_saveat(plan)
        length(plan.times) + 2
    elseif !save_everystep
        2
    elseif is_adiabatic
        64
    else
        estimated_steps = ceil(Int, value(abs((tspan[2] - tspan[1]) / dt)))
        max_cap = iszero(alg.threshold_fo_to_gc) ? 10000 : 512
        clamp(estimated_steps + div(estimated_steps, 10), 10, max_cap)
    end
    tsave = sizehint!(Vector{Tt}(undef, 0), initial_capacity)
    traj = sizehint!(Vector{SVector{6, T}}(undef, 0), initial_capacity)

    if save_start
        push!(traj, xv_fo)
        push!(tsave, t)
    end

    isave = 1
    t_last = t
    y_last = xv_fo
    steps = 0
    it = 1
    retcode = ReturnCode.Success
    t_last_check = t
    t_fo_holdoff = t
    check_scale = _to_time_type(Tt, _check_scale(ϵ, alg, mode))
    # A step chosen by a switch must be the one actually taken, otherwise the
    # staggered velocity and the step disagree.
    dt_fixed = false

    adia_cap = SaveAdia ? max(8, div(initial_capacity, check_interval) + 2) : 0
    adia_t = SaveAdia ? sizehint!(Vector{Tt}(undef, 0), adia_cap) : Vector{Tt}(undef, 0)
    adia_vals = SaveAdia ? sizehint!(Vector{T}(undef, 0), adia_cap) : Vector{T}(undef, 0)
    adia_mode = SaveAdia ? sizehint!(Vector{Symbol}(undef, 0), adia_cap) :
        Vector{Symbol}(undef, 0)
    _record_adia!(v_save, adia_t, adia_vals, adia_mode, t, ϵ, mode)

    need_save_gc = use_saveat(plan) || save_everystep
    gc_chk = _GCCheckpoint(
        t, xv_gc, phase, Bmag_curr, ϵ, dt, steps, isave, t_last, y_last, length(traj)
    )

    while tdir * (tspan[2] - t) > zero(Tt) && steps < alg.maxiters
        if mode == :GC
            deadline = t_last_check + tdir * check_dt

            # Never step past the next check deadline: a long guiding-center
            # step could otherwise enter a non-adiabatic region and only be
            # examined after leaving it again.
            code = gc_step!(integrator_gc, deadline, isoutside, p_gc, tspan[2])
            if code != ReturnCode.Success
                retcode = code
                break
            end

            t_next = _to_time_type(Tt, integrator_gc.t)
            y_next = SVector{5, T}(integrator_gc.u)
            it_next = it + 1
            it_gc = _gc_check_interval(ϵ, alg)
            # Also check right before clipping if the next natural GC step would
            # exceed `deadline`, avoiding a short remainder step just to check.
            dt_prop = get_proposed_dt(integrator_gc)
            dt_rem = tspan[2] - t_next
            dt_try = tdir * dt_prop > tdir * dt_rem ? dt_rem : dt_prop
            scale = max(abs(t_next), abs(t_last_check), abs(deadline))
            tol = scale isa AbstractFloat ? 4 * eps(scale) : zero(scale)
            pre_deadline = tdir * (t_next - t_last_check) > zero(Tt) &&
                tdir * (t_next + dt_try - deadline) > tol

            if _check_due(it_next, t_next, t_last_check, it_gc, deadline, tdir) ||
                    pre_deadline
                mp_next = get_magnetic_properties(get_x(y_next), t_next, Bfunc)
                ϵ_next = T(_adia_value(mp_next, q, m, y_next[4], y_next[5], alg))

                if ϵ_next ≥ alg.threshold_gc_to_fo
                    # issue #667: bisect/roll back when GC steps cross deep into
                    # a non-adiabatic region instead of crossing with frozen μ.
                    need_bisect = ϵ_next > overshoot_limit
                    switched_at_prev = false
                    xv_fo = zero(SVector{6, T})
                    t_hi = t_next
                    if t != gc_chk.t
                        mp_t = get_magnetic_properties(get_x(xv_gc), t, Bfunc)
                        ϵ_t = T(_adia_value(mp_t, q, m, xv_gc[4], xv_gc[5], alg))
                        if ϵ_t > overshoot_limit
                            need_bisect = true
                            t_hi = t
                            t, xv_gc, phase, Bmag_curr, ϵ, dt, steps, isave,
                                t_last, y_last = _restore_gc_checkpoint!(
                                gc_chk, traj, tsave
                            )
                        elseif ϵ_t ≥ alg.threshold_gc_to_fo
                            ϵ = ϵ_t
                            xv_fo = _gc_to_full(
                                xv_gc, Efunc, mp_t.B, mp_t.Bmag, q, m, t, phase
                            )
                            switched_at_prev = true
                        else
                            ϵ = ϵ_t
                        end
                    end

                    if switched_at_prev
                        t_fo_holdoff = t
                        clip_dt = true
                    elseif need_bisect
                        t, t_hi, xv_gc, phase, Bmag_curr, ϵ, xv_fo,
                            isave, t_last, y_last, steps, switched_at_boundary, code_b =
                            _bisect_gc_to_fo!(
                            integrator_gc, t, t_hi, xv_gc, phase, Bmag_curr,
                            ϵ, p_gc, q2m, q, m, Efunc, Bfunc, alg,
                            tspan[2], isoutside, need_save_gc,
                            traj, tsave, plan, isave, t_last, y_last,
                            v_save, adia_t, adia_vals, adia_mode,
                            steps, overshoot_limit
                        )
                        if code_b == ReturnCode.Terminated
                            retcode = code_b
                            break
                        end
                        if steps >= alg.maxiters && !switched_at_boundary
                            break
                        end
                        t_fo_holdoff = switched_at_boundary ? t : t_hi
                        clip_dt = switched_at_boundary
                    else
                        Bmag_next = T(mp_next.Bmag)
                        phase, xv_fo = _advance_gc_state(
                            t_next, t_next - t, y_next, mp_next.B, Bmag_next,
                            phase, Bmag_curr, q2m, q, m, Efunc, true
                        )
                        Bmag_curr = Bmag_next
                        t = t_next
                        xv_gc = y_next
                        dt = _to_time_type(Tt, get_proposed_dt(integrator_gc))
                        if need_save_gc
                            isave, t_last, y_last = _hybrid_save!(
                                traj, tsave, plan, isave, t_last, y_last, t, xv_fo
                            )
                        end
                        steps += 1
                        ϵ = ϵ_next
                        t_fo_holdoff = t
                        clip_dt = true
                    end

                    mode = :FO
                    it = 1
                    t_last_check = t
                    check_scale = _to_time_type(Tt, _check_scale(ϵ, alg, mode))
                    verbose && _log_mode("Switch GC → FO", ϵ, t, get_x(xv_gc))
                    _record_adia!(v_save, adia_t, adia_vals, adia_mode, t, ϵ, :FO)
                    r, v, dt = _enter_fo_from_gc(
                        xv_fo, p_fo, q2m, t, dt, tdir, alg, clip_dt
                    )
                    dt_fixed = true
                    continue
                else
                    Bmag_next = T(mp_next.Bmag)
                    phase, y_out = _advance_gc_state(
                        t_next, t_next - t, y_next, mp_next.B, Bmag_next,
                        phase, Bmag_curr, q2m, q, m, Efunc, need_save_gc
                    )
                    Bmag_curr = Bmag_next
                    t = t_next
                    xv_gc = y_next
                    dt = _to_time_type(Tt, get_proposed_dt(integrator_gc))
                    if need_save_gc
                        isave, t_last, y_last = _hybrid_save!(
                            traj, tsave, plan, isave, t_last, y_last, t, y_out
                        )
                    end
                    ϵ = ϵ_next
                    t_last_check = t
                    _record_adia!(v_save, adia_t, adia_vals, adia_mode, t, ϵ, :GC)
                    steps += 1
                    it = it_next
                    gc_chk = _GCCheckpoint(
                        t, xv_gc, phase, Bmag_curr, ϵ, dt,
                        steps, isave, t_last, y_last, length(traj)
                    )
                    continue
                end
            end

            B_next = Bfunc(get_x(y_next), t_next)
            Bmag_next = T(norm(B_next))
            phase, y_out = _advance_gc_state(
                t_next, t_next - t, y_next, B_next, Bmag_next,
                phase, Bmag_curr, q2m, q, m, Efunc, need_save_gc
            )
            Bmag_curr = Bmag_next
            t = t_next
            xv_gc = y_next
            dt = _to_time_type(Tt, get_proposed_dt(integrator_gc))
            if need_save_gc
                isave, t_last, y_last = _hybrid_save!(
                    traj, tsave, plan, isave, t_last, y_last, t, y_out
                )
            end
            steps += 1
            it = it_next

        else # Mode == :FO
            it_eff = max(1, round(Int, value(check_scale * check_interval)))
            deadline = t_last_check + tdir * check_scale * check_dt
            past_holdoff = tdir * (t - t_fo_holdoff) >= zero(Tt)
            check_now = past_holdoff && _check_due(
                it, t, t_last_check, it_eff, deadline, tdir
            )

            if check_now
                t_last_check = t
                mp_r = get_magnetic_properties(r, t, Bfunc)
                E_r = SVector{3, T}(_eval_E_with_B(Efunc, Bfunc, mp_r.B, r, t))
                Bmag_r = T(mp_r.Bmag)
                fields = CachedFields(
                    q2m, Returns(E_r), Returns(SVector{3, T}(mp_r.B)), r, t, nothing
                )
                v_node = update_velocity_node(v, r, dt, t, fields, Boris())
                have_v_node = true
                short_circuit = !SaveAdia && alg.check_margin_max == 1
                ϵ = T(
                    _fo_adia_from_mp(
                        r, v_node, E_r, mp_r, Efunc, Bfunc, q, m, t, alg, short_circuit
                    )
                )
                check_scale = _to_time_type(Tt, _check_scale(ϵ, alg, mode))
                deadline = t + tdir * check_scale * check_dt
                if ϵ < alg.threshold_fo_to_gc
                    xv_sync = vcat(r, v_node)
                    state_fo, phase_fo, valid_gc = _gc_switch_state_checked(
                        xv_sync, Efunc, Bfunc, q, m, t, n_correct
                    )
                    if valid_gc
                        mode = :GC
                        it = 1
                        check_scale = one(Tt)
                        verbose && _log_mode("Switch FO → GC", ϵ, t, r)
                        _record_adia!(v_save, adia_t, adia_vals, adia_mode, t, ϵ, :GC)
                        if need_save_gc
                            isave, t_last, y_last = _hybrid_save!(
                                traj, tsave, plan, isave, t_last, y_last, t, xv_sync
                            )
                        end
                        xv_gc = SVector{5, T}(state_fo)
                        phase = T(phase_fo)

                        Bmag_curr = T(norm(Bfunc(get_x(xv_gc), t)))
                        # Carry the full-orbit step over instead of resetting
                        # it, capped at half a gyroperiod.
                        omega = abs(q2m * Bmag_curr)
                        dt = tdir * min(abs(dt), _to_time_type(Tt, 0.5 * 2π / omega))
                        if integrator_gc === nothing
                            integrator_gc = init_gc_integrator(
                                xv_gc, (t, tspan[2]), p_gc, dt, alg
                            )
                        else
                            reinit_gc_integrator!(
                                integrator_gc, xv_gc, (t, tspan[2]), p_gc, dt
                            )
                        end
                        gc_chk = _GCCheckpoint(
                            t, xv_gc, phase, Bmag_curr, ϵ, dt,
                            steps, isave, t_last, y_last, length(traj)
                        )
                        continue
                    end
                    check_scale = one(Tt)
                    deadline = t + tdir * check_dt
                    _record_adia!(v_save, adia_t, adia_vals, adia_mode, t, ϵ, :FO)
                else
                    _record_adia!(v_save, adia_t, adia_vals, adia_mode, t, ϵ, :FO)
                end
            else
                fields = _node_fields(p_fo, r, t)
                Bmag_r = T(norm(fields.B(r, t)))
                v_node = v
                have_v_node = false
            end

            dt_new = dt_fixed ? dt : tdir * _to_time_type(Tt, _fo_dt(alg, q2m, Bmag_r))
            dt_fixed = false
            dt_rem = tspan[2] - t
            if tdir * dt_new > tdir * dt_rem
                dt_new = dt_rem
            end
            # Never step past the next check deadline (see the GC branch).
            dt_check = deadline - t
            if zero(dt_check) < tdir * dt_check < tdir * dt_new
                dt_new = dt_check
            end

            need_save = use_saveat(plan) || (save_everystep && it > 1)
            need_resync = dt_new != dt
            if (need_save || need_resync) && !have_v_node
                v_node = update_velocity_node(v, r, dt, t, fields, Boris())
            end
            if need_resync
                v = update_velocity_half(v_node, r, dt_new, t, fields, Boris())
                dt = dt_new
            end

            v_prev = v
            r_next, v = advance_boris(v, r, dt, t, fields, Boris())
            t_next = t + dt
            if isoutside(vcat(r_next, v), p, t_next)
                retcode = ReturnCode.Terminated
                v = v_prev
                break
            end

            if need_save
                isave, t_last, y_last = _hybrid_save!(
                    traj, tsave, plan, isave, t_last, y_last, t, vcat(r, v_node)
                )
            end

            r = r_next
            t = t_next
            it += 1
            steps += 1
        end
    end

    if mode == :FO && use_saveat(plan) && t != t_last
        v_final = update_velocity_node(v, r, dt, t, p_fo, Boris())
        y_final = vcat(r, v_final)
        isave, t_last, y_last = _hybrid_save!(
            traj, tsave, plan, isave, t_last, y_last, t, y_final
        )
        if save_end && (isempty(tsave) || tsave[end] != t)
            push!(traj, y_final)
            push!(tsave, t)
        end
    elseif save_end && (isempty(tsave) || tsave[end] != t)
        if mode == :GC
            push!(traj, _gc_to_full(xv_gc, Efunc, Bfunc, q, m, t, phase))
        else
            v_final = update_velocity_node(v, r, dt, t, p_fo, Boris())
            push!(traj, vcat(r, v_final))
        end
        push!(tsave, t)
    end

    sol_alg = :hybrid
    interp = LinearInterpolation(tsave, traj)
    if steps >= alg.maxiters && retcode == ReturnCode.Success
        retcode = ReturnCode.MaxIters
    end
    stats = SaveAdia ?
        (adiabaticity = (t = adia_t, components = adia_vals, mode = adia_mode),) :
        nothing

    sol = build_solution(prob, sol_alg, tsave, traj; interp, retcode, stats)
    return KeepInteg ? (sol, integrator_gc) : sol
end

function _hybrid_adaptive_serial!(
        sols::Vector{S}, prob::FOProblem, irange, alg::AdaptiveHybrid,
        plan, isoutside::F,
        save_start, save_end, save_everystep, verbose, sim_seeds,
        integrator_gc, v_save::Val{SaveAdia}
    ) where {S, F, SaveAdia}
    out = sols
    @inbounds for i in irange
        sol, integrator_gc = _hybrid_one(
            prob, i, alg, plan, isoutside, save_start, save_end, save_everystep,
            verbose, sim_seeds, integrator_gc, v_save
        )
        if out isa Vector{S} && sol isa S
            out[i] = sol
        else
            if !(sol isa eltype(out))
                S_new = promote_type(eltype(out), typeof(sol))
                widened = Vector{S_new}(undef, length(out))
                for k in 1:(i - 1)
                    widened[k] = out[k]
                end
                out = widened
            end
            out[i] = sol
        end
    end
    return out
end

function _hybrid_adaptive_chunk!(
        sols::Vector{S}, prob::FOProblem, irange, alg::AdaptiveHybrid,
        plan, isoutside::F,
        save_start, save_end, save_everystep, verbose, sim_seeds, v_save::Val{SaveAdia}
    ) where {S, F, SaveAdia}
    integrator_gc = nothing
    override = nothing
    @inbounds for (local_idx, i) in enumerate(irange)
        sol, integrator_gc = _hybrid_one(
            prob, i, alg, plan, isoutside, save_start, save_end, save_everystep,
            verbose, sim_seeds, integrator_gc, v_save
        )
        if override === nothing && sol isa S
            sols[i] = sol
        else
            if override === nothing
                override = Vector{Any}(undef, length(irange))
                for k in 1:(local_idx - 1)
                    override[k] = sols[irange[k]]
                end
            end
            override[local_idx] = sol
        end
    end
    return override
end

function _hybrid_adaptive_threads!(
        sols::Vector{S}, prob::FOProblem, trajectories::Int, alg::AdaptiveHybrid,
        plan, isoutside::F,
        save_start, save_end, save_everystep, verbose, sim_seeds, v_save::Val{SaveAdia}
    ) where {S, F, SaveAdia}
    n_rem = trajectories - 1
    overrides = Vector{Tuple{UnitRange{Int}, Vector{Any}}}()
    lock_ov = ReentrantLock()
    _foreach_chunk(EnsembleThreads(), n_rem) do subrange
        irange = (first(subrange) + 1):(last(subrange) + 1)
        ov = _hybrid_adaptive_chunk!(
            sols, prob, irange, alg, plan, isoutside,
            save_start, save_end, save_everystep, verbose, sim_seeds, v_save
        )
        if ov !== nothing
            @lock lock_ov push!(overrides, (irange, ov))
        end
    end
    isempty(overrides) && return sols

    T_widened = S
    for (_, ov) in overrides
        for sol in ov
            T_widened = promote_type(T_widened, typeof(sol))
        end
    end
    widened = Vector{T_widened}(undef, trajectories)
    for i in 1:trajectories
        isassigned(sols, i) && (widened[i] = sols[i])
    end
    for (irange, ov) in overrides
        for (local_idx, i) in enumerate(irange)
            widened[i] = ov[local_idx]
        end
    end
    return widened
end

# --- Zero-Storage Backward Liouville Tracing ---

@inline @muladd function _trace_first_crossing_unchecked(
        u0, param, tspan, dt, source::AbstractDetector, alg::AbstractBoris, isoutside::F
    ) where {F}
    t0_raw, t1_raw = tspan
    tdir = t1_raw >= t0_raw ? 1 : -1
    step_raw = tdir * abs(dt)
    t_zero = float(zero(t0_raw + t1_raw + step_raw))
    t0 = oftype(t_zero, t0_raw)
    t1 = oftype(t_zero, t1_raw)
    step = oftype(t_zero, step_raw)

    r0 = SVector{3}(u0[1], u0[2], u0[3])
    v0 = SVector{3}(u0[4], u0[5], u0[6])

    s0 = _detector_signed_distance(r0, source)
    v_half = update_velocity_half(v0, r0, step, t0, param, alg)
    T = promote_type(eltype(v_half), eltype(r0), typeof(s0), typeof(t0), typeof(t1))

    r_prev = SVector{3, T}(r0)
    v_prev = SVector{3, T}(v0)
    s_prev = T(s0)
    if iszero(s_prev) && _detector_valid_intersection(r_prev, source)
        return vcat(r_prev, v_prev)
    end

    t0_val = value(t0)
    t1_val = value(t1)
    step_val = value(step)
    span_val = abs(t1_val - t0_val)
    abs_step = abs(step_val)
    n_full = abs_step == 0 ? 0 : floor(Int, span_val / abs_step)
    time_scale = max(abs(t0_val), abs(t1_val), span_val)
    tol = 100 * eps(typeof(abs_step)) * time_scale

    t_prev = t0
    for it in 1:n_full
        t_cur = (it == n_full && abs(span_val - n_full * abs_step) <= tol) ?
            t1 : (t0 + it * step)
        r_next, v_half_next = advance_boris(v_half, r_prev, step, t_prev, param, alg)
        v_next = update_velocity_node(v_half_next, r_next, step, t_cur, param, alg)
        if isoutside !== ODE_DEFAULT_ISOUTOFDOMAIN &&
                isoutside(vcat(r_next, v_next), param, t_cur)
            return fill(T(NaN), SVector{6, T})
        end
        s_next = T(_detector_signed_distance(r_next, source))
        crossed, θ = _segment_crossing_fraction(r_prev, r_next, s_prev, s_next, source)
        if crossed
            r_cross = r_prev + θ * (r_next - r_prev)
            v_cross = v_prev + θ * (v_next - v_prev)
            return vcat(r_cross, v_cross)
        end
        r_prev = SVector{3, T}(r_next)
        v_prev = SVector{3, T}(v_next)
        v_half = v_half_next
        s_prev = s_next
        t_prev = t_cur
    end

    dt_rem = t1 - t_prev
    if abs(value(dt_rem)) > tol
        v_half_resync = n_full == 0 ?
            update_velocity_half(v_prev, r_prev, dt_rem, t_prev, param, alg) :
            update_velocity_resync(v_half, r_prev, step, dt_rem, t_prev, param, alg)
        r_next, v_half_next = advance_boris(
            v_half_resync, r_prev, dt_rem, t_prev, param, alg
        )
        v_next = update_velocity_node(v_half_next, r_next, dt_rem, t1, param, alg)
        if isoutside === ODE_DEFAULT_ISOUTOFDOMAIN ||
                !isoutside(vcat(r_next, v_next), param, t1)
            s_next = T(_detector_signed_distance(r_next, source))
            crossed, θ = _segment_crossing_fraction(
                r_prev, r_next, s_prev, s_next, source
            )
            if crossed
                r_cross = r_prev + θ * (r_next - r_prev)
                v_cross = v_prev + θ * (v_next - v_prev)
                return vcat(r_cross, v_cross)
            end
        end
    end

    return fill(T(NaN), SVector{6, T})
end

@muladd function TestParticle.trace_first_crossing(
        u0, param, tspan, dt, source::AbstractDetector,
        alg::AbstractBoris = Boris(); isoutside::F = ODE_DEFAULT_ISOUTOFDOMAIN
    ) where {F}
    !iszero(dt) || throw(ArgumentError("dt must not be zero."))
    if isadaptive(alg)
        throw(
            ArgumentError(
                "$(nameof(typeof(alg))) is adaptive; `trace_first_crossing` requires a " *
                    "fixed-step Boris algorithm."
            )
        )
    end
    _check_boris_force(param)
    return _trace_first_crossing_unchecked(u0, param, tspan, dt, source, alg, isoutside)
end

function TestParticle._run_backward_pass(
        vx, vy, vz, x0, param, tspan, dt, source::AbstractDetector,
        f_src, isoutside, alg::RelOnlyBoris, ensemblealg
    )
    throw(
        ArgumentError(
            "$(nameof(typeof(alg))) requires `TraceProblem{RelativisticOrbit}`."
        )
    )
end

function TestParticle._run_backward_pass(
        vx, vy, vz, x0, param, tspan, dt, source::AbstractDetector,
        f_src, isoutside, alg::Union{Boris, MultistepBoris}, ensemblealg
    )
    _check_boris_force(param)
    p_fo = if hasproperty(param, :c)
        if param isa NamedTuple
            (; param..., c = nothing)
        else
            _boris_promote_custom_p(float(eltype(x0)), param, nothing)
        end
    else
        param
    end

    isoutside_fn = isoutside === nothing ? ODE_DEFAULT_ISOUTOFDOMAIN : isoutside
    nx, ny, nz = length(vx), length(vy), length(vz)
    grid = CartesianIndices((nx, ny, nz))
    n = length(grid)
    dt_back = -abs(dt)

    u0_probe = SVector{6}(x0[1], x0[2], x0[3], vx[1], vy[1], vz[1])
    st_probe = trace_first_crossing(
        u0_probe, p_fo, tspan, dt_back, source, alg; isoutside = isoutside_fn
    )
    f_probe = f_src(SVector{3, eltype(st_probe)}(vx[1], vy[1], vz[1]))
    T_out = promote_type(eltype(st_probe), typeof(f_probe))
    f3d = Array{T_out, 3}(undef, nx, ny, nz)

    ens = ensemblealg isa Union{EnsembleSerial, EnsembleThreads} ? ensemblealg :
        EnsembleThreads()
    _foreach_chunk(ens, n) do irange
        @inbounds for idx in irange
            ix, iy, iz = Tuple(grid[idx])
            u0 = SVector{6}(x0[1], x0[2], x0[3], vx[ix], vy[iy], vz[iz])
            st = trace_first_crossing(
                u0, p_fo, tspan, dt_back, source, alg; isoutside = isoutside_fn
            )
            f3d[ix, iy, iz] = any(isnan, st) ? zero(T_out) :
                T_out(f_src(st[SA[4, 5, 6]]))
        end
    end
    return f3d
end

KA.@kernel function _trace_first_crossing_kernel!(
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

function TestParticle.trace_first_crossing!(
        crossings_out::AbstractMatrix, xv_in::AbstractMatrix, p, tspan, dt::Real,
        detector::AbstractDetector, alg::AbstractBoris = Boris();
        isoutside::F = ODE_DEFAULT_ISOUTOFDOMAIN,
        props = nothing,
        backend::Backend = KA.get_backend(xv_in),
        workgroup_size::Int = 256
    ) where {F}
    !iszero(dt) || throw(ArgumentError("dt must not be zero."))
    if isadaptive(alg)
        throw(
            ArgumentError(
                "$(nameof(typeof(alg))) is adaptive; `trace_first_crossing!` requires a " *
                    "fixed-step Boris algorithm."
            )
        )
    end
    _check_boris_force(p)
    size(xv_in, 2) == 6 ||
        throw(DimensionMismatch("xv_in must have 6 columns; got size $(size(xv_in))."))
    size(crossings_out) == size(xv_in) ||
        throw(
        DimensionMismatch(
            "crossings_out size $(size(crossings_out)) must match xv_in size $(size(xv_in))."
        )
    )
    n = size(xv_in, 1)
    if props !== nothing && length(props) != n
        throw(
            DimensionMismatch(
                "props length $(length(props)) must match particle count $n."
            )
        )
    end
    n == 0 && return crossings_out

    if backend isa CPU
        p_eff = _wrap_props(p, props)
        Threads.@threads for i in 1:n
            @inbounds u0 = SVector(
                xv_in[i, 1], xv_in[i, 2], xv_in[i, 3],
                xv_in[i, 4], xv_in[i, 5], xv_in[i, 6]
            )
            p_i = _particle_params(p_eff, i)
            st = _trace_first_crossing_unchecked(
                u0, p_i, tspan, dt, detector, alg, isoutside
            )
            @inbounds for c in 1:6
                crossings_out[i, c] = st[c]
            end
        end
    else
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
    end
    return crossings_out
end

@inline @muladd function _subcycle_step(
        r, v, p, dt_macro, t, alg, safety, k_max::Int, boundary::AbstractBoundary
    )
    B = p.B(r, t)
    Bmag = norm(B)
    T = promote_type(
        float(eltype(r)), float(eltype(v)), typeof(dt_macro), typeof(t),
        typeof(Bmag), typeof(p.q2m),
    )
    γ = BorisPushers._lorentz_factor(SVector{3, T}(v), BorisPushers._speed_of_light(p))
    ω = abs(T(p.q2m)) * T(Bmag) / γ
    dt_abs = abs(value(dt_macro))
    k = if value(ω) > zero(value(ω))
        dt_loc = value(T(2π) * T(safety) / ω)
        ratio = dt_loc > 0 ? dt_abs / dt_loc : zero(dt_abs)
        if !(ratio > 1)
            1
        elseif ratio >= k_max
            k_max
        else
            ceil(Int, ratio)
        end
    else
        1
    end
    dt_sub = T(dt_macro) / k
    v_cur = SVector{3, T}(v)
    r_cur = SVector{3, T}(r)
    absorbed = false
    v_half = update_velocity_half(v_cur, r_cur, dt_sub, t, p, alg)
    t_cur = T(t)
    for isub in 1:k
        r_next, v_half = advance_boris(v_half, r_cur, dt_sub, t_cur, p, alg)
        v_node = update_velocity_node(v_half, r_next, dt_sub, t_cur + dt_sub, p, alg)
        r_b, v_b, hit = apply_boundary(r_next, v_node, boundary)
        if hit
            r_cur = r_next
            v_cur = v_node
            absorbed = true
            break
        end
        if !(boundary isa OpenBoundary) && (r_b != r_next || v_b != v_node)
            v_half = update_velocity_half(v_b, r_b, dt_sub, t_cur + dt_sub, p, alg)
            r_cur = r_b
            v_cur = v_b
        else
            r_cur = r_next
            v_cur = v_node
        end
        t_cur += dt_sub
    end
    return r_cur, v_cur, absorbed
end

KA.@kernel function _trace_boris_subcycled_kernel!(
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

function TestParticle.trace_boris_subcycled!(
        xv_out::AbstractMatrix, xv_in::AbstractMatrix, p, dt_macro::Real, t0::Real,
        nt::Integer, alg::AbstractBoris = Boris();
        safety::Real = 0.1, k_max::Integer = 16,
        boundary::AbstractBoundary = OpenBoundary(),
        props = nothing,
        backend::Backend = KA.get_backend(xv_in),
        workgroup_size::Int = 256
    )
    nt >= 0 || throw(ArgumentError("nt must be non-negative; got $nt."))
    if isadaptive(alg)
        throw(
            ArgumentError(
                "$(nameof(typeof(alg))) is adaptive; `trace_boris_subcycled!` requires a " *
                    "fixed-step Boris algorithm."
            )
        )
    end
    _check_boris_force(p)
    k_max >= 1 || throw(ArgumentError("k_max must be >= 1; got $k_max."))
    safety > 0 || throw(ArgumentError("safety must be positive; got $safety."))
    size(xv_in, 2) == 6 ||
        throw(DimensionMismatch("xv_in must have 6 columns; got size $(size(xv_in))."))
    size(xv_out) == size(xv_in) ||
        throw(
        DimensionMismatch(
            "xv_out size $(size(xv_out)) must match xv_in size $(size(xv_in))."
        )
    )
    n = size(xv_in, 1)
    if props !== nothing && length(props) != n
        throw(
            DimensionMismatch(
                "props length $(length(props)) must match particle count $n."
            )
        )
    end
    n == 0 && return xv_out

    if backend isa CPU
        p_eff = _wrap_props(p, props)
        Threads.@threads for i in 1:n
            @inbounds begin
                r = SVector(xv_in[i, 1], xv_in[i, 2], xv_in[i, 3])
                v = SVector(xv_in[i, 4], xv_in[i, 5], xv_in[i, 6])
            end
            p_i = _particle_params(p_eff, i)
            for it in 1:nt
                t = t0 + (it - 1) * dt_macro
                r, v, absorbed = _subcycle_step(
                    r, v, p_i, dt_macro, t, alg, safety, Int(k_max), boundary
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
    else
        props_dev = if props === nothing || _is_on_backend(props, backend)
            props
        else
            Adapt.adapt(backend, props)
        end
        p_dev = adapt_params(_wrap_props(p, props_dev), backend)
        b_dev = Adapt.adapt(backend, boundary)
        kernel! = _trace_boris_subcycled_kernel!(backend, workgroup_size)
        kernel!(
            xv_out, xv_in, p_dev, dt_macro, t0, nt, alg, safety, Int(k_max), b_dev;
            ndrange = n
        )
        _sync(backend)
    end
    return xv_out
end

# --- EM-BAOAB Collisional + Neutral MCC Kernels and Solvers ---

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
_adapt_collision_bg(bg::AbstractNeutralBackground, backend::Backend) = Adapt.adapt(backend, bg)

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

@inline function _check_collisional_args(
        alg, p, collisions::AbstractCollisionModel, dt, has_props::Bool = false,
        needs_m::Bool = false,
    )
    if isadaptive(alg)
        throw(
            ArgumentError(
                "$(nameof(typeof(alg))) is adaptive; collisional Boris requires a " *
                    "fixed-step Boris algorithm."
            )
        )
    end
    _check_boris_force(p)
    if !(collisions isa NoCollision) || needs_m
        if alg isa RelOnlyBoris
            throw(
                ArgumentError(
                    "$(nameof(typeof(alg))) is relativistic-only and does not support " *
                        "collisional EM-BAOAB stepping."
                )
            )
        end
        (has_props || hasproperty(p, :m)) || throw(
            ArgumentError("Collision models require parameter field `m` (particle mass).")
        )
        (hasproperty(p, :c) && p.c !== nothing) && throw(
            ArgumentError(
                "Collisional Boris stepping does not yet support relativistic particles (`c`)."
            )
        )
    end
    if !(collisions isa NoCollision)
        value(dt) > 0 || throw(
            ArgumentError(
                "Time step `dt` must be positive when collisions are active; got $dt."
            )
        )
    else
        !iszero(value(dt)) || throw(ArgumentError("dt must not be zero."))
    end
    return nothing
end

@inline function _check_collisional_args(
        od::OpticalDepthBoris, p, collisions::AbstractCollisionModel, dt,
        has_props::Bool = false, needs_m::Bool = false,
    )
    od.alg isa AbstractBoris || throw(
        ArgumentError(
            "OpticalDepthBoris inner `alg` must be an `AbstractBoris`; " *
                "got $(typeof(od.alg))."
        )
    )
    value(dt) > 0 || throw(
        ArgumentError("OpticalDepthBoris requires positive time step `dt`; got $dt.")
    )
    return _check_collisional_args(od.alg, p, collisions, dt, has_props, needs_m)
end

@inline function _baoab_gamma(u::SVector{3, T}, p) where {T}
    c_val = hasproperty(p, :c) ? p.c : nothing
    c_val === nothing && return one(T)
    return sqrt(one(T) + sum(abs2, u) / T(c_val)^2)
end

@static if hasfield(CachedFields, :a_ext)
    @inline _scale_cached_q2m(f::CachedFields, q2m_eff) =
        CachedFields(q2m_eff, f.E, f.B, f.r, f.t, f.c, f.a_ext)
else
    @inline _scale_cached_q2m(f::CachedFields, q2m_eff) =
        CachedFields(q2m_eff, f.E, f.B, f.r, f.t, f.c)
end

@inline _step_fields(fields, state::Int8, ::Val{false}) = fields
@inline _step_fields(fields::CachedFields, state::Int8, ::Val{true}) =
    _scale_cached_q2m(fields, oftype(fields.q2m, state) * fields.q2m)

@inline _thermal_v2_cutoff(::Type{T}, p, ::Nothing) where {T} = nothing
@inline function _thermal_v2_cutoff(::Type{T}, p, E_min::Real) where {T}
    E_T = T(E_min)
    E_T <= zero(T) && return zero(T)
    return T(2) * E_T / T(p.m)
end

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
        KA.@atomic h.energy_loss[b] += T(ΔE)
        KA.@atomic h.secondary_energy[b] += T(E_sec)
        KA.@atomic h.counts[b] += one(CI)
        if kind == REACTION_IONIZATION
            KA.@atomic h.ionization_counts[b] += one(CI)
        elseif kind == REACTION_EXCITATION
            KA.@atomic h.excitation_counts[b] += one(CI)
        elseif kind == REACTION_CAPTURE
            KA.@atomic h.capture_counts[b] += one(CI)
        elseif kind == REACTION_STRIPPING
            KA.@atomic h.stripping_counts[b] += one(CI)
        end
    end
    return nothing
end

@inline _adapt_recorder_for_backend(r::NoRecorder, ::Backend) = r
@inline function _adapt_recorder_for_backend(
        h::RadialDepositionHistogram, backend::Backend
    )
    h_dev = _is_on_backend(h.counts, backend) ? h : Adapt.adapt(backend, h)
    return _supports_ka_atomic(backend) ? _AtomicRadialDepositionRecorder(h_dev) : h_dev
end

@inline _sync_recorder_from_backend!(::AbstractCollisionRecorder, ::Any) = nothing
function _sync_recorder_from_backend!(
        host_h::RadialDepositionHistogram, dev_rec::_AtomicRadialDepositionRecorder
    )
    return _sync_recorder_from_backend!(host_h, dev_rec.hist)
end
function _sync_recorder_from_backend!(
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

@inline _encode_fate(::Type{ExitFate}, fate::ExitFate) = fate
@inline _encode_fate(::Type{T}, fate::ExitFate) where {T <: Integer} = T(Int8(fate))

@inline @muladd function _em_baoab_step(
        r::SVector{3, T}, v::SVector{3, T}, fields, p, dt, t, t_next,
        alg::AbstractBoris, collisions::AbstractCollisionModel,
        boundary::AbstractBoundary, rng, state::Int8, has_states::Val{HasStates},
        recorder::AbstractCollisionRecorder = NoRecorder(),
        v2_min::Union{Nothing, T} = nothing,
    ) where {T, HasStates}
    dt_T = T(dt)
    half_dt = T(0.5) * dt_T
    fields1 = _step_fields(fields, state, has_states)
    v1 = SVector{3, T}(update_velocity(v, r, half_dt, t, fields1, alg))
    γ1 = _baoab_gamma(v1, p)
    r_mid_raw = r + (v1 / γ1) * half_dt
    r_mid, v1_b, fate_mid = _apply_boundary_fate(r_mid_raw, v1, boundary)
    if fate_mid != FATE_ACTIVE
        return SVector{3, T}(r_mid), SVector{3, T}(v1_b), fields, rng, Int32(0), state, fate_mid
    end
    r_mid_T = SVector{3, T}(r_mid)
    v2, rng_next, ncoll, state_next = _apply_collision_state(
        SVector{3, T}(v1_b), r_mid_T, t + half_dt, dt_T, p, collisions, rng, state, recorder
    )
    γ2 = _baoab_gamma(v2, p)
    r_raw = r_mid_T + (v2 / γ2) * half_dt
    r_b, v_b, fate_b = _apply_boundary_fate(r_raw, v2, boundary)
    if fate_b != FATE_ACTIVE
        return SVector{3, T}(r_b), SVector{3, T}(v_b), fields, rng_next, ncoll, state_next, fate_b
    end
    r_b_T = SVector{3, T}(r_b)
    fields_next = _node_fields(p, r_b_T, t_next)
    fields2 = _step_fields(fields_next, state_next, has_states)
    v_next = SVector{3, T}(
        update_velocity(SVector{3, T}(v_b), r_b_T, half_dt, t_next, fields2, alg)
    )
    if v2_min !== nothing && sum(abs2, v_next) <= v2_min
        return r_b_T, v_next, fields_next, rng_next, ncoll, state_next, FATE_THERMALIZED
    end
    return r_b_T, v_next, fields_next, rng_next, ncoll, state_next, FATE_ACTIVE
end

@inline function _optical_depth_dt(
        r::SVector{3, T}, v::SVector{3, T}, fields, p, t::T,
        collisions::AbstractCollisionModel, state::Int8, has_states::Val{HasStates},
        od::OpticalDepthBoris, dt_cap::T,
    ) where {T, HasStates}
    q2m_eff = HasStates ? oftype(fields.q2m, state) * fields.q2m : fields.q2m
    B_loc = fields.B(r, t)
    Ω_c = abs(T(q2m_eff)) * hypot(T(B_loc[1]), T(B_loc[2]), T(B_loc[3]))
    dt_gyro = Ω_c > zero(T) ? (T(2) * T(π) * T(od.safety)) / Ω_c : T(Inf)
    ν_est = _estimate_collision_rate(v, r, t, p, collisions, state)
    dt_coll = ν_est > zero(T) ? T(od.max_optical_depth) / ν_est : T(Inf)
    dt_raw = min(dt_cap, T(od.dt_max), dt_gyro, dt_coll)
    dt_lo = min(dt_cap, T(od.dt_min))
    return clamp(dt_raw, dt_lo, dt_cap)
end

@inline function _coll_save!(
        traj, tsave, plan, isave, t_last, y_last, t_out, y_out, save_everystep::Bool
    )
    if use_saveat(plan)
        nsave = length(plan.times)
        while isave <= nsave && saveat_reached(plan.times[isave], t_out, plan.dir)
            t_target = plan.times[isave]
            push!(traj, saveat_interpolate(t_last, y_last, t_out, y_out, t_target))
            push!(tsave, t_target)
            isave += 1
        end
    elseif save_everystep
        push!(traj, y_out)
        push!(tsave, t_out)
    end
    return isave, t_out, y_out
end

@inline function _check_step_termination!(
        traj, tsave, plan, isave::Int, t_prev::T_sol, y_cur::SVector{6, T_sol},
        t_cur::T_sol, y_next::SVector{6, T_sol}, step_fate::ExitFate,
        isoutside::F, p_sol, save_end::Bool, save_everystep::Bool,
    ) where {T_sol, F}
    if step_fate != FATE_ACTIVE
        if step_fate == FATE_THERMALIZED
            if isoutside !== ODE_DEFAULT_ISOUTOFDOMAIN && isoutside(y_next, p_sol, t_cur)
                return true, FATE_OUTSIDE, isave, t_prev, y_cur
            end
            isave, t_prev, y_cur = _coll_save!(
                traj, tsave, plan, isave, t_prev, y_cur, t_cur, y_next,
                save_everystep && save_end
            )
        end
        return true, step_fate, isave, t_prev, y_cur
    elseif isoutside !== ODE_DEFAULT_ISOUTOFDOMAIN && isoutside(y_next, p_sol, t_cur)
        return true, FATE_OUTSIDE, isave, t_prev, y_cur
    end
    return false, FATE_ACTIVE, isave, t_prev, y_cur
end

@inline function _solve_boris_collisional_loop!(
        traj, tsave, plan, isave::Int,
        r::SVector{3, T_sol}, v::SVector{3, T_sol}, fields, p_sol,
        t0::T_sol, t1::T_sol, dt_T::T_sol, dt_rem,
        n_full::Int, has_rem::Bool, t_prev::T_sol, y_cur::SVector{6, T_sol},
        alg::AbstractBoris, collisions::AbstractCollisionModel, boundary::AbstractBoundary,
        coll_rng, state::Int8, has_states::Val{HasStates},
        isoutside::F, save_end::Bool, save_everystep::Bool,
        recorder::AbstractCollisionRecorder, v2_min,
    ) where {T_sol, HasStates, F}
    if v2_min !== nothing && sum(abs2, v) <= v2_min
        return ReturnCode.Terminated, t_prev, y_cur, FATE_THERMALIZED
    end
    retcode = ReturnCode.Success
    final_fate = FATE_ACTIVE
    for it in 1:n_full
        is_final = it == n_full && !has_rem
        t_cur = is_final ? t1 : (t0 + it * dt_T)
        r_next, v_next, fields_next, coll_rng, _, state, step_fate = _em_baoab_step(
            r, v, fields, p_sol, dt_T, t_prev, t_cur,
            alg, collisions, boundary, coll_rng, state, has_states, recorder, v2_min
        )
        y_next = vcat(r_next, v_next)
        terminated, term_fate, isave, t_prev, y_cur = _check_step_termination!(
            traj, tsave, plan, isave, t_prev, y_cur, t_cur, y_next, step_fate,
            isoutside, p_sol, save_end, save_everystep
        )
        if terminated
            final_fate = term_fate
            retcode = ReturnCode.Terminated
            break
        end
        isave, t_prev, y_cur = _coll_save!(
            traj, tsave, plan, isave, t_prev, y_cur, t_cur, y_next,
            save_everystep && (save_end || !is_final)
        )
        r = r_next
        v = v_next
        fields = fields_next
    end

    if retcode == ReturnCode.Success && has_rem
        r_next, v_next, fields_next, coll_rng, _, state, step_fate = _em_baoab_step(
            r, v, fields, p_sol, T_sol(dt_rem), t_prev, t1,
            alg, collisions, boundary, coll_rng, state, has_states, recorder, v2_min
        )
        y_next = vcat(r_next, v_next)
        terminated, term_fate, isave, t_prev, y_cur = _check_step_termination!(
            traj, tsave, plan, isave, t_prev, y_cur, t1, y_next, step_fate,
            isoutside, p_sol, save_end, save_everystep
        )
        if terminated
            final_fate = term_fate
            retcode = ReturnCode.Terminated
        else
            isave, t_prev, y_cur = _coll_save!(
                traj, tsave, plan, isave, t_prev, y_cur, t1, y_next,
                save_everystep && save_end
            )
        end
    end

    return retcode, t_prev, y_cur, final_fate
end

@inline function _solve_optical_depth_loop!(
        traj, tsave, plan, isave::Int,
        r::SVector{3, T_sol}, v::SVector{3, T_sol}, fields, p_sol,
        t0::T_sol, t1::T_sol, dt_user, maxiters::Int,
        t_prev::T_sol, y_cur::SVector{6, T_sol},
        od::OpticalDepthBoris, collisions::AbstractCollisionModel, boundary::AbstractBoundary,
        coll_rng, state::Int8, has_states::Val{HasStates},
        isoutside::F, save_end::Bool, save_everystep::Bool,
        recorder::AbstractCollisionRecorder, v2_min,
    ) where {T_sol, HasStates, F}
    if v2_min !== nothing && sum(abs2, v) <= v2_min
        return ReturnCode.Terminated, t_prev, y_cur, FATE_THERMALIZED
    end
    retcode = ReturnCode.Success
    final_fate = FATE_ACTIVE
    span = t1 - t0
    elapsed = zero(T_sol)
    tol = T_sol(100) * eps(T_sol) * abs(value(span))
    dt_user_T = dt_user === nothing ? T_sol(Inf) : T_sol(dt_user)

    for _ in 1:maxiters
        dt_rem = span - elapsed
        dt_rem > tol || break
        dt_cap = min(dt_rem, dt_user_T)
        t_node = t0 + elapsed
        dt_step = _optical_depth_dt(
            r, v, fields, p_sol, t_node, collisions, state, has_states, od, dt_cap
        )
        elapsed_try = elapsed + dt_step
        if elapsed_try <= elapsed
            retcode = ReturnCode.DtLessThanMin
            break
        end
        is_final = (span - elapsed_try) <= tol
        elapsed_next = is_final ? span : elapsed_try
        dt_actual = elapsed_next - elapsed
        t_cur = is_final ? t1 : (t0 + elapsed_next)
        r_next, v_next, fields_next, coll_rng, _, state, step_fate = _em_baoab_step(
            r, v, fields, p_sol, dt_actual, t_node, t_cur,
            od.alg, collisions, boundary, coll_rng, state, has_states, recorder, v2_min
        )
        y_next = vcat(r_next, v_next)
        terminated, term_fate, isave, t_prev, y_cur = _check_step_termination!(
            traj, tsave, plan, isave, t_prev, y_cur, t_cur, y_next, step_fate,
            isoutside, p_sol, save_end, save_everystep
        )
        if terminated
            final_fate = term_fate
            retcode = ReturnCode.Terminated
            break
        end
        isave, t_prev, y_cur = _coll_save!(
            traj, tsave, plan, isave, t_prev, y_cur, t_cur, y_next,
            save_everystep && (save_end || !is_final)
        )
        elapsed = elapsed_next
        r = r_next
        v = v_next
        fields = fields_next
    end

    if retcode == ReturnCode.Success && (span - elapsed) > tol
        retcode = ReturnCode.MaxIters
    end
    return retcode, t_prev, y_cur, final_fate
end

@inline function _init_collisional_solve(
        prob::TraceProblem, step, saveat, save_start::Bool, save_everystep::Bool,
        rng_arg, seed_arg, E_min, cap_guess::Int,
    )
    if E_min !== nothing && E_min < 0
        throw(ArgumentError("`E_min` must be non-negative; got $E_min."))
    end
    T_sol = if step === nothing
        float(eltype(prob.u0))
    else
        _promote_ad_type(float(eltype(prob.u0)), typeof(step))
    end
    T_sol = _promote_ad_type(T_sol, typeof(prob.tspan[1]))
    T_sol = _promote_ad_type(T_sol, typeof(prob.tspan[2]))
    p_sol = _boris_promote_p(prob, T_sol, prob.p)
    t0 = _promote_ad_val(T_sol, prob.tspan[1])
    t1 = _promote_ad_val(T_sol, prob.tspan[2])

    prob_sol = remake(
        prob; u0 = SVector{6, T_sol}(prob.u0), tspan = (t0, t1), p = p_sol
    )
    plan = SavingPlan(saveat, (t0, t1), T_sol)
    cap = use_saveat(plan) ? length(plan.times) + 2 :
        save_everystep ? cap_guess : 2
    tsave = sizehint!(Vector{T_sol}(undef, 0), cap)
    traj = sizehint!(Vector{SVector{6, T_sol}}(undef, 0), cap)

    r = SVector{3, T_sol}(prob.u0[1], prob.u0[2], prob.u0[3])
    v = SVector{3, T_sol}(prob.u0[4], prob.u0[5], prob.u0[6])
    y_cur = vcat(r, v)
    t_prev = t0
    if save_start
        push!(traj, y_cur)
        push!(tsave, t0)
    end

    seed_u64 = if seed_arg !== nothing
        UInt64(mod(Int128(seed_arg), Int128(typemax(UInt64)) + 1))
    elseif rng_arg !== nothing
        rand(rng_arg, UInt64)
    else
        rand(default_rng(), UInt64)
    end
    coll_rng = _make_particle_rng(seed_u64, 1)
    fields = _node_fields(p_sol, r, t0)
    v2_min = _thermal_v2_cutoff(T_sol, p_sol, E_min)
    return T_sol, p_sol, t0, t1, prob_sol, plan, tsave, traj, r, v, y_cur, t_prev, coll_rng, fields, v2_min
end

function _solve_boris_collisional(
        prob::TraceProblem, alg::AbstractBoris, step, saveat, isoutside::F, callback,
        save_start::Bool, save_end::Bool, save_everystep::Bool, maxiters::Int,
        rng_arg, seed_arg, collisions::AbstractCollisionModel, boundary::AbstractBoundary,
        initial_state::Int8 = Int8(1), E_min = nothing,
        recorder::AbstractCollisionRecorder = NoRecorder(),
        fate_ref::Union{Nothing, Base.RefValue{ExitFate}} = nothing,
    ) where {F}
    callback === nothing || throw(
        ArgumentError(
            "Discrete/continuous callbacks are not supported with collisional Boris; " *
                "use `isoutside` or `boundary`."
        )
    )
    _check_collisional_args(alg, prob.p, collisions, step, false, E_min !== nothing)
    if !(collisions isa NoCollision) && prob isa RelFOProblem
        throw(
            ArgumentError(
                "Collisional Boris stepping does not yet support `RelativisticOrbit`."
            )
        )
    end
    if !(collisions isa NoCollision) && value(prob.tspan[2] - prob.tspan[1]) < 0
        throw(
            ArgumentError(
                "Collisional Boris stepping requires forward integration `tspan[2] >= tspan[1]`."
            )
        )
    end

    t0_val = value(prob.tspan[1])
    t1_val = value(prob.tspan[2])
    span_val = abs(t1_val - t0_val)
    step_val = value(step)
    abs_step = abs(step_val)
    n_full = abs_step == 0 ? 0 : floor(Int, span_val / abs_step)

    T_sol, p_sol, t0, t1, prob_sol, plan, tsave, traj, r, v, y_cur, t_prev, coll_rng,
        fields, v2_min = _init_collisional_solve(
        prob, step, saveat, save_start, save_everystep,
        rng_arg, seed_arg, E_min, min(n_full + 3, 1024)
    )
    step_T = T_sol(step)
    dt_T = t1 == t0 ? abs(step_T) : copysign(step_T, t1 - t0)
    time_scale = max(abs(value(t0)), abs(value(t1)), abs(value(t1) - value(t0)))
    tol = 100 * eps(typeof(abs_step)) * time_scale
    dt_rem = t1 - (t0 + n_full * dt_T)
    has_rem = abs(value(dt_rem)) > tol
    nt_total = n_full + (has_rem ? 1 : 0)
    nt_total > maxiters && throw(
        ArgumentError("number of iterations nt ($nt_total) exceeds maxiters ($maxiters)")
    )

    state = initial_state
    isave = 1
    retcode, t_prev, y_cur, final_fate = if _has_charge_states(typeof(collisions)) ||
            state != Int8(1)
        _solve_boris_collisional_loop!(
            traj, tsave, plan, isave, r, v, fields, p_sol, t0, t1, dt_T, dt_rem,
            n_full, has_rem, t_prev, y_cur, alg, collisions, boundary,
            coll_rng, state, Val(true), isoutside, save_end, save_everystep,
            recorder, v2_min
        )
    else
        _solve_boris_collisional_loop!(
            traj, tsave, plan, isave, r, v, fields, p_sol, t0, t1, dt_T, dt_rem,
            n_full, has_rem, t_prev, y_cur, alg, collisions, boundary,
            coll_rng, state, Val(false), isoutside, save_end, save_everystep,
            recorder, v2_min
        )
    end
    fate_ref !== nothing && (fate_ref[] = final_fate)

    if save_end && (isempty(tsave) || tsave[end] != t_prev)
        push!(traj, y_cur)
        push!(tsave, t_prev)
    end

    interp = LinearInterpolation(traj, tsave)
    return SciMLBase.build_solution(
        prob_sol, alg, tsave, traj; dense = false, interp, retcode
    )
end

function solve(
        prob::TraceProblem, od::OpticalDepthBoris;
        saveat = (),
        dt::Union{Nothing, Real} = nothing,
        isoutside::F = ODE_DEFAULT_ISOUTOFDOMAIN,
        callback = nothing,
        save_start::Bool = true,
        save_end::Bool = true,
        save_everystep::Bool = isempty(saveat),
        maxiters::Int = 1_000_000,
        rng = nothing,
        seed = nothing,
        collisions::AbstractCollisionModel = NoCollision(),
        boundary::AbstractBoundary = OpenBoundary(),
        initial_state::Integer = Int8(1),
        E_min::Union{Nothing, Real} = nothing,
        recorder::AbstractCollisionRecorder = NoRecorder(),
        fate::Union{Nothing, Base.RefValue{ExitFate}} = nothing,
        kwargs...
    ) where {F}
    callback === nothing || throw(
        ArgumentError(
            "Discrete/continuous callbacks are not supported with OpticalDepthBoris; " *
                "use `isoutside` or `boundary`."
        )
    )
    maxiters >= 1 || throw(ArgumentError("maxiters must be >= 1; got $maxiters."))
    value(prob.tspan[2] - prob.tspan[1]) >= 0 || throw(
        ArgumentError(
            "OpticalDepthBoris requires forward integration `tspan[2] >= tspan[1]`."
        )
    )
    od.alg isa AbstractBoris || throw(
        ArgumentError(
            "OpticalDepthBoris inner `alg` must be an `AbstractBoris`; " *
                "got $(typeof(od.alg))."
        )
    )
    _check_boris_problem(prob, od.alg)
    prob isa RelFOProblem && throw(
        ArgumentError(
            "OpticalDepthBoris stepping does not yet support `RelativisticOrbit`."
        )
    )
    dt_check = dt === nothing ? 1.0 : dt
    _check_collisional_args(od, prob.p, collisions, dt_check, false, E_min !== nothing)

    T_sol, p_sol, t0, t1, prob_sol, plan, tsave, traj, r, v, y_cur, t_prev, coll_rng,
        fields, v2_min = _init_collisional_solve(
        prob, dt, saveat, save_start, save_everystep,
        rng, seed, E_min, min(maxiters + 2, 1024)
    )

    state = Int8(initial_state)
    isave = 1
    retcode, t_prev, y_cur, final_fate = if _has_charge_states(typeof(collisions)) ||
            state != Int8(1)
        _solve_optical_depth_loop!(
            traj, tsave, plan, isave, r, v, fields, p_sol, t0, t1, dt, maxiters,
            t_prev, y_cur, od, collisions, boundary, coll_rng, state, Val(true),
            isoutside, save_end, save_everystep, recorder, v2_min
        )
    else
        _solve_optical_depth_loop!(
            traj, tsave, plan, isave, r, v, fields, p_sol, t0, t1, dt, maxiters,
            t_prev, y_cur, od, collisions, boundary, coll_rng, state, Val(false),
            isoutside, save_end, save_everystep, recorder, v2_min
        )
    end
    fate !== nothing && (fate[] = final_fate)

    if save_end && (isempty(tsave) || tsave[end] != t_prev)
        push!(traj, y_cur)
        push!(tsave, t_prev)
    end

    interp = LinearInterpolation(traj, tsave)
    return SciMLBase.build_solution(
        prob_sol, od, tsave, traj; dense = false, interp, retcode
    )
end

@inline function _advance_collisional_interval(
        r::SVector{3, T}, v::SVector{3, T}, fields, p_i, t_cur::T, t_next::T, dt::T,
        collisions::AbstractCollisionModel, alg::AbstractBoris, boundary::AbstractBoundary,
        rng, state::Int8, has_states::Val{HasStates},
        recorder::AbstractCollisionRecorder, v2_min::Union{Nothing, T},
    ) where {T, HasStates}
    return _em_baoab_step(
        r, v, fields, p_i, dt, t_cur, t_next,
        alg, collisions, boundary, rng, state, has_states, recorder, v2_min
    )
end

@inline function _advance_collisional_interval(
        r::SVector{3, T}, v::SVector{3, T}, fields, p_i, t_cur::T, t_next::T, dt::T,
        collisions::AbstractCollisionModel, od::OpticalDepthBoris, boundary::AbstractBoundary,
        rng, state::Int8, has_states::Val{HasStates},
        recorder::AbstractCollisionRecorder, v2_min::Union{Nothing, T},
    ) where {T, HasStates}
    elapsed = zero(T)
    tol = T(100) * eps(T) * dt
    ncoll_sub = Int32(0)
    fate = FATE_ACTIVE
    completed = false
    for _ in 1:od.max_substeps
        rem = dt - elapsed
        t_sub = t_cur + elapsed
        dt_sub = _optical_depth_dt(
            r, v, fields, p_i, t_sub, collisions, state, has_states, od, rem
        )
        elapsed_try = elapsed + dt_sub
        elapsed_try <= elapsed && break
        hit_end = (dt - elapsed_try) <= tol
        elapsed_next = hit_end ? dt : elapsed_try
        dt_actual = elapsed_next - elapsed
        t_sub_next = hit_end ? t_next : (t_cur + elapsed_next)
        r, v, fields, rng, ncoll, state, fate = _em_baoab_step(
            r, v, fields, p_i, dt_actual, t_sub, t_sub_next,
            od.alg, collisions, boundary, rng, state, has_states, recorder, v2_min
        )
        ncoll_sub += ncoll
        if fate != FATE_ACTIVE || hit_end
            completed = true
            break
        end
        elapsed = elapsed_next
    end
    if !completed && fate == FATE_ACTIVE
        fate = FATE_MAX_SUBSTEPS
    end
    return r, v, fields, rng, ncoll_sub, state, fate
end

@inline function _advance_collisional_particle(
        r::SVector{3, T}, v::SVector{3, T}, p_i, dt::T, t0::T, nt::Integer,
        collisions::AbstractCollisionModel, alg::Union{AbstractBoris, OpticalDepthBoris},
        boundary::AbstractBoundary, seed_u64::UInt64, i::Integer,
        state::Int8, has_states::Val{HasStates},
        recorder::AbstractCollisionRecorder = NoRecorder(),
        v2_min::Union{Nothing, T} = nothing,
    ) where {T, HasStates}
    if v2_min !== nothing && sum(abs2, v) <= v2_min
        return r, v, Int32(0), state, FATE_THERMALIZED
    end
    rng = _make_particle_rng(seed_u64, i)
    fields = _node_fields(p_i, r, t0)
    ncoll_tot = Int32(0)
    fate = FATE_ACTIVE
    for it in 1:nt
        t_cur = t0 + T(it - 1) * dt
        t_next = t0 + T(it) * dt
        r, v, fields, rng, ncoll, state, fate = _advance_collisional_interval(
            r, v, fields, p_i, t_cur, t_next, dt,
            collisions, alg, boundary, rng, state, has_states, recorder, v2_min
        )
        ncoll_tot += ncoll
        fate != FATE_ACTIVE && break
    end
    return r, v, ncoll_tot, state, fate
end

KA.@kernel function _trace_boris_collisional_kernel!(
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

@inline function _run_cpu_collisional_chunk!(
        irange, xv_out::AbstractMatrix, xv_in::AbstractMatrix, p_eff,
        dt::Real, t0::Real, nt::Integer, collisions::AbstractCollisionModel,
        alg::Union{AbstractBoris, OpticalDepthBoris}, boundary::AbstractBoundary,
        seed_u64::UInt64, collision_counts, states_in, states_out, fates,
        recorder::AbstractCollisionRecorder, has_states::Val{HasStates}, E_min,
    ) where {HasStates}
    for i in irange
        @inbounds begin
            r = SVector(xv_in[i, 1], xv_in[i, 2], xv_in[i, 3])
            v = SVector(xv_in[i, 4], xv_in[i, 5], xv_in[i, 6])
            state0 = states_in === nothing ? Int8(1) : Int8(states_in[i])
        end
        T = eltype(r)
        p_i = _particle_params(p_eff, i)
        v2_min = _thermal_v2_cutoff(T, p_i, E_min)
        r_f, v_f, ncoll_tot, state_f, fate_f = _advance_collisional_particle(
            r, v, p_i, T(dt), T(t0), nt,
            collisions, alg, boundary, seed_u64, i, state0, has_states, recorder, v2_min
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
    return nothing
end

function TestParticle.trace_boris_collisional!(
        xv_out::AbstractMatrix, xv_in::AbstractMatrix, p, dt::Real, t0::Real,
        nt::Integer, collisions::AbstractCollisionModel,
        alg::Union{AbstractBoris, OpticalDepthBoris} = Boris();
        boundary::AbstractBoundary = OpenBoundary(),
        seed::Integer = 0,
        props = nothing,
        collision_counts::Union{Nothing, AbstractVector{<:Integer}} = nothing,
        states_in::Union{Nothing, AbstractVector{<:Integer}} = nothing,
        states_out::Union{Nothing, AbstractVector{<:Integer}} = nothing,
        fates::Union{Nothing, AbstractVector{<:Union{ExitFate, Integer}}} = nothing,
        E_min::Union{Nothing, Real} = nothing,
        recorder::AbstractCollisionRecorder = NoRecorder(),
        backend::Backend = KA.get_backend(xv_in),
        workgroup_size::Int = 256,
    )
    nt >= 0 || throw(ArgumentError("nt must be non-negative; got $nt."))
    if E_min !== nothing && E_min < 0
        throw(ArgumentError("`E_min` must be non-negative; got $E_min."))
    end
    _check_collisional_args(alg, p, collisions, dt, props !== nothing, E_min !== nothing)
    size(xv_in, 2) == 6 ||
        throw(DimensionMismatch("xv_in must have 6 columns; got size $(size(xv_in))."))
    size(xv_out) == size(xv_in) ||
        throw(
        DimensionMismatch(
            "xv_out size $(size(xv_out)) must match xv_in size $(size(xv_in))."
        )
    )
    n = size(xv_in, 1)
    if props !== nothing && length(props) != n
        throw(
            DimensionMismatch(
                "props length $(length(props)) must match particle count $n."
            )
        )
    end
    if collision_counts !== nothing && length(collision_counts) != n
        throw(
            DimensionMismatch(
                "collision_counts length $(length(collision_counts)) must match " *
                    "particle count $n."
            )
        )
    end
    if states_in !== nothing && length(states_in) != n
        throw(
            DimensionMismatch(
                "states_in length $(length(states_in)) must match particle count $n."
            )
        )
    end
    if states_out !== nothing && length(states_out) != n
        throw(
            DimensionMismatch(
                "states_out length $(length(states_out)) must match particle count $n."
            )
        )
    end
    if fates !== nothing && length(fates) != n
        throw(
            DimensionMismatch(
                "fates length $(length(fates)) must match particle count $n."
            )
        )
    end
    if !(backend isa CPU) && recorder isa CollisionEventRecorder
        throw(
            ArgumentError(
                "CollisionEventRecorder is only supported on CPU backends; " *
                    "use RadialDepositionHistogram on GPU backends."
            )
        )
    end
    collision_counts !== nothing && fill!(collision_counts, zero(eltype(collision_counts)))
    n == 0 && return xv_out

    seed_u64 = UInt64(mod(Int128(seed), Int128(typemax(UInt64)) + 1))
    has_states = Val(_has_charge_states(typeof(collisions)) || states_in !== nothing)
    E_min_arg = E_min === nothing ? nothing : float(E_min)

    if backend isa CPU
        p_eff = _wrap_props(p, props)
        if recorder isa NoRecorder
            Threads.@threads for i in 1:n
                _run_cpu_collisional_chunk!(
                    i:i, xv_out, xv_in, p_eff, dt, t0, nt, collisions, alg, boundary,
                    seed_u64, collision_counts, states_in, states_out, fates,
                    recorder, has_states, E_min_arg
                )
            end
        else
            chunks = collect(index_chunks(1:n; n = min(n, Threads.nthreads())))
            local_recs = [_make_local_recorder(recorder) for _ in 1:length(chunks)]
            Threads.@threads for cidx in eachindex(chunks)
                _run_cpu_collisional_chunk!(
                    chunks[cidx], xv_out, xv_in, p_eff, dt, t0, nt, collisions, alg,
                    boundary, seed_u64, collision_counts, states_in, states_out, fates,
                    local_recs[cidx], has_states, E_min_arg
                )
            end
            for loc in local_recs
                _merge_recorder!(recorder, loc)
            end
        end
    else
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
    end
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
    backend isa CPU && return field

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

struct _SameB{itd, FB <: AbstractField{itd}} <: AbstractField{itd}
    B::FB
end

@inline (f::_SameB{true})(xu, t) = f.B(xu, t)
@inline (f::_SameB{false})(xu, t) = f.B(xu)
@inline (f::_SameB{false})(xu) = f.B(xu)

Adapt.adapt_structure(to, f::_SameB) = _SameB(Adapt.adapt(to, f.B))

BorisPushers.adapt_field_to_gpu(ef::PerpField, ::CPU) = ef
function BorisPushers.adapt_field_to_gpu(ef::PerpField, backend::Backend)
    backend isa CPU && return ef
    E_gpu = BorisPushers.adapt_field_to_gpu(ef.E, backend)
    B_gpu = BorisPushers.adapt_field_to_gpu(ef.B, backend)
    return PerpField{is_time_dependent(ef), typeof(E_gpu), typeof(B_gpu)}(E_gpu, B_gpu)
end

if isdefined(BorisPushers, :eval_fields)
    @inline function BorisPushers.eval_fields(
            ef::PerpField{itd, FE, _SameB{itdB, FB}}, Bfunc::FB, r, t
        ) where {itd, FE <: AbstractField, itdB, FB <: AbstractField{itdB}}
        B = Bfunc(r, t)
        return _project_perp(ef.E(r, t), B), B
    end

    @inline function BorisPushers.eval_fields(ef::PerpField, Bfunc, r, t)
        B = Bfunc(r, t)
        E_raw = ef.E(r, t)
        B_proj = ef.B === Bfunc ? B : ef.B(r, t)
        return _project_perp(E_raw, B_proj), B
    end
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

@setup_workload begin
    @compile_workload begin
        x = range(-10, 10, length = 4)
        y = range(-10, 10, length = 6)
        z = range(-10, 10, length = 8)
        B = fill(0.0, 3, length(x), length(y), length(z))
        E = fill(0.0, 3, length(x), length(y), length(z))
        B[3, :, :, :] .= 10.0e-9
        E[3, :, :, :] .= 5.0e-10
        B_analytic(r) = SA[0.0, 0.0, 1.0e-9]
        E_analytic(r, t) = SA[1.0e-10, 0.0, 0.0]

        tspan = (0.0, 1.0)
        dt = 0.5
        # The slow particle stays inside the grid, where the interpolated field is finite.
        for (stateinit, param) in (
                (
                    [0.0, 0.0, 0.0, 0.0, 1.0, 0.0], prepare(;
                        E = build_interpolator(E, (x, y, z); bc = TestParticle.FillExtrap(NaN)),
                        B = build_interpolator(B, (x, y, z); bc = TestParticle.FillExtrap(NaN))
                    ),
                ),
                ([0.0, 0.0, 0.0, 0.0, 1.0e5, 0.0], prepare(; B = B_analytic)),
                (
                    [0.0, 0.0, 0.0, 0.0, 1.0e5, 0.0],
                    prepare(; E = E_analytic, B = B_analytic),
                ),
            )
            prob = TraceProblem(stateinit, tspan, param)

            solve(prob, Boris(); dt, saveat = 100 * dt)
            solve(prob, Boris(), EnsembleThreads(); dt, saveat = 100 * dt)
            solve(prob, Boris(), CPU(); dt, saveat = 100 * dt)

            alg_adaptive = AdaptiveBoris(safety = 0.1)
            sol = solve(prob, alg_adaptive)
            get_fields(sol)
            get_work_rates(sol)

            solve(prob, MultistepBoris2(; n = 2); dt)

            # `threshold = 0` never leaves the full-orbit mode, so the hybrid loop
            # is compiled here without needing the guiding-center integrator that
            # `TestParticleVernerExt` supplies.
            solve(prob, AdaptiveHybrid(threshold = 0.0, dtmax = 1.0))
        end

        let
            tspan32 = (0.0f0, 1.0f0)
            dt32 = 0.5f0
            stateinit32 = Float32[0.0, 0.0, 0.0, 0.0, 1.0e5, 0.0]
            param32_B = prepare(; B = B_analytic)
            param32_EB = prepare(; E = E_analytic, B = B_analytic)

            for param in (param32_B, param32_EB)
                prob32 = TraceProblem(stateinit32, tspan32, param)
                solve(prob32, Boris(); dt = dt32, save_everystep = false)
                solve(
                    prob32, Boris(), EnsembleThreads();
                    dt = dt32, trajectories = 2, save_everystep = false
                )
                solve(prob32, Boris(), CPU(); dt = dt32, save_everystep = false)
            end
        end
    end
end

end # module TestParticleBorisPushersExt
