# TraceProblem constructors and SciML interface integration

@inline ODE_DEFAULT_ISOUTOFDOMAIN(u, p, t) = false

# Only the particle constants follow the state's float type; other entries of `p`, such as
# user data, keep theirs.
const PARTICLE_CONSTANTS = (:q, :q2m, :m, :c)

@inline _promote_ad_val(::Type{T}, x::Union{AbstractFloat, Integer}) where {T} = T(x)
@inline _promote_ad_val(::Type{T}, x) where {T} = promote_type(T, typeof(x))(x)

@inline _promote_p(::Type{T}, p::NamedTuple{K}) where {T <: AbstractFloat, K} =
    NamedTuple{K}(
    map(
        (k, x) -> k in PARTICLE_CONSTANTS && x isa Real ? _promote_ad_val(T, x) : x,
        K, values(p)
    )
)
@inline _promote_p(::Type{T}, p) where {T} = p

@inline function _promote_trace_args(u0, tspan, p)
    T = eltype(u0)
    if T <: AbstractFloat
        tspan_T = (_promote_ad_val(T, tspan[1]), _promote_ad_val(T, tspan[2]))
        p_T = _promote_p(T, p)
        return tspan_T, p_T
    else
        return tspan, p
    end
end

# Default equations of each model. `_equations_model` is the reverse lookup, `nothing` for any
# other function.
_equations_model(f) = nothing
_equations_model(f::AbstractODEFunction) = _equations_model(SciMLBase.unwrapped_f(f.f))
for (M, iip, oop) in (
        (FullOrbit, trace!, trace),
        (RelativisticOrbit, trace_relativistic!, trace_relativistic),
        (Canonical, trace_canonical!, trace_canonical),
        (RelativisticCanonical, trace_canonical_relativistic!, trace_canonical_relativistic),
        (GuidingCenter, trace_gc!, trace_gc),
        (RelativisticGuidingCenter, trace_gc_relativistic!, trace_gc_relativistic),
    )
    @eval begin
        _equations(::Type{$M}) = ($iip, $oop)
        _equations_model(::Union{$(typeof(iip)), $(typeof(oop))}) = $M
    end
end

_default_f(::Type{M}, isinplace) where {M} = ODEFunction{isinplace, DEFAULT_SPECIALIZATION}(
    _equations(M)[isinplace ? 1 : 2]
)

# Default model where neither a problem nor its equations name one. Relativistic states have
# the same lengths, so they always need the model named.
@inline _state_model(u) = length(u) == 5 ? GuidingCenter() : FullOrbit()

# A plain `ODEProblem` has no model of its own: it follows from the equations, else from
# the state.
_model(::TraceProblem{M}) where {M} = M()
function _model(prob)
    M = _equations_model(prob.f)
    return isnothing(M) ? _state_model(prob.u0) : M()
end

"""
    TraceProblem(u0, tspan, p; prob_func = DEFAULT_PROB_FUNC)
    TraceProblem(f, u0, tspan, p; prob_func = DEFAULT_PROB_FUNC)
    TraceProblem{M}(...)

Problem specification for particle tracing in the model `M`: `FullOrbit` (the default),
`RelativisticOrbit`, `Canonical`, `RelativisticCanonical`, `GuidingCenter` or
`RelativisticGuidingCenter`, also written `TraceCanonicalProblem` and `TraceGCProblem`.
Supports the native solvers of each model and standard ODE solvers (e.g. Tsit5, Vern7).
`RelativisticOrbit` states hold `γv` in place of `v`, and `RelativisticGuidingCenter`
states hold `γv∥` in place of `v∥`. Boris solvers accept the default `FullOrbit` and
`RelativisticOrbit` equations (including external force `F`); `AdaptiveHybrid` accepts
`FullOrbit` without `F`.

When `f` is not provided, the model's equations are used: in-place for mutable arrays,
out-of-place for `StaticArray`s. The default equations of a model imply it, and `TraceProblem{M}`
throws on those of another. Custom `f` keeps `M`.

All models follow SI electromagnetic conventions (no ``1/c`` factor on
``\\mathbf{v} \\times \\mathbf{B}`` or ``q\\mathbf{A}``). Normalized units need no separate
equations: prepare `p` with `q = ±1, m = 1` (and `c = 1` when normalized to `c` in
relativistic mode). Convert Gaussian CGS inputs to SI or normalize with Gaussian reference
scales before calling [`prepare`](@ref).

# Examples
```jldoctest
julia> B(x) = SA[0.0, 0.0, 1.0e-8];

julia> p = prepare(; B, species = Electron);

julia> prob = TraceProblem(SA[0.0, 0.0, 0.0, 1.0e5, 0.0, 0.0], (0.0, 1.0e-3), p);

julia> solve(prob, Vern7()).retcode == TestParticle.ReturnCode.Success
true

julia> v0 = SA[0.6 * TestParticle.c, 0.0, 0.0];

julia> γ = inv(sqrt(1 - sum(abs2, v0) / TestParticle.c^2));

julia> u0_rel = SA[0.0, 0.0, 0.0, (γ * v0)...];

julia> prob_rel = TraceProblem{RelativisticOrbit}(u0_rel, (0.0, 1.0e-3), p);

julia> sol_rel = solve(prob_rel, Vern7());

julia> isapprox(sum(abs2, sol_rel.u[end][4:6]), sum(abs2, γ * v0); rtol = 1.0e-6)
true
```
"""
TraceProblem(u0, tspan, p; kw...) = TraceProblem{FullOrbit}(u0, tspan, p; kw...)
TraceProblem(f, u0, tspan, p; kw...) =
    TraceProblem{something(_equations_model(f), FullOrbit)}(f, u0, tspan, p; kw...)

function TraceProblem{M}(u0, tspan, p; prob_func = DEFAULT_PROB_FUNC) where {M}
    return TraceProblem{M}(_default_f(M, !(u0 isa StaticArray)), u0, tspan, p; prob_func)
end

function TraceProblem{M}(f, u0, tspan, p; prob_func = DEFAULT_PROB_FUNC) where {M}
    _f = ODEFunction{!(u0 isa StaticArray), DEFAULT_SPECIALIZATION}(f)
    return TraceProblem{M}(_f, u0, tspan, p; prob_func)
end

function TraceProblem{M}(
        f::AbstractODEFunction{iip}, u0, tspan, p; prob_func = DEFAULT_PROB_FUNC
    ) where {M, iip}
    _equations_model(f) in (nothing, M) ||
        throw(ArgumentError("The equations of $(_equations_model(f)) do not fit the model $M."))
    u0 = _initial_state(M, u0, tspan, p)
    tspan, p = _promote_trace_args(u0, tspan, p)
    return TraceProblem{
        M, typeof(u0), typeof(tspan), iip, typeof(p), typeof(f), typeof(prob_func),
    }(f, u0, tspan, p, prob_func)
end

function SciMLBase.remake(
        prob::TraceProblem{M}; f = prob.f, u0 = prob.u0, tspan = prob.tspan, p = prob.p,
        prob_func = prob.prob_func, kwargs...
    ) where {M}
    # Default equations follow `u0` between mutable and static arrays.
    if f === prob.f && _equations_model(f) === M
        f = _default_f(M, !(u0 isa StaticArray))
    end
    return TraceProblem{something(_equations_model(f), M)}(f, u0, tspan, p; prob_func)
end

function solve(
        prob::TraceProblem, alg::SciMLBase.AbstractODEAlgorithm,
        ensemblealg::BasicEnsembleAlgorithm;
        trajectories::Int = 1,
        safetycopy::Bool = false,
        kwargs...
    )
    ensemble_prob = EnsembleProblem(prob; prob_func = prob.prob_func, safetycopy)
    return solve(ensemble_prob, alg, ensemblealg; trajectories, kwargs...)
end

const _GCModel = Union{GuidingCenter, RelativisticGuidingCenter}
const _GC_ODE_FUNC = ODEFunction{false, FullSpecialize}(trace_gc)
const _GC_REL_ODE_FUNC = ODEFunction{false, FullSpecialize}(trace_gc_relativistic)

_gc_default_func(::Type{GuidingCenter}) = _GC_ODE_FUNC
_gc_default_func(::Type{RelativisticGuidingCenter}) = _GC_REL_ODE_FUNC

# A guiding-center problem converts a full-orbit `u0` with its own model, so the model is
# named once, also for the `u0` of `prob_func` and `remake`.
_initial_state(::Type, u0, tspan, p) = u0
function _initial_state(::Type{M}, u0, tspan, p) where {M <: _GCModel}
    hasproperty(p, :F) && !(p.F isa ZeroField) && throw(
        ArgumentError("Guiding-center equations do not support the external force `F`.")
    )
    length(u0) == 6 && return full_to_gc(u0, p; t = tspan[1], model = M())
    length(u0) == 5 || throw(
        ArgumentError(
            "A guiding-center `u0` is `[X..., v∥, μ]` or a full-orbit state, " *
                "not of length $(length(u0))."
        )
    )
    return u0
end

@inline function _gc_ode_problem(
        ::Type{M}, u0::SVector{5, T}, tspan::Tuple{T, T}, p,
        f::AbstractODEFunction = _gc_default_func(M),
        prob_func = DEFAULT_PROB_FUNC
    ) where {M <: _GCModel, T}
    return TraceProblem{
        M, SVector{5, T}, Tuple{T, T}, false,
        typeof(p), typeof(f), typeof(prob_func),
    }(f, u0, tspan, p, prob_func)
end

function _gc_initial_dt(prob::TraceProblem{M}, ::Type{T}) where {M <: _GCModel, T}
    q2m = SciMLBase.value(prob.p.q2m)
    Bmag = SciMLBase.value(norm(prob.p.B(get_x(prob.u0), prob.tspan[1])))
    if Bmag == 0 || q2m == 0
        return T(1.0e-6)
    end
    tdir = sign(SciMLBase.value(prob.tspan[2] - prob.tspan[1]))
    tdir == 0 && (tdir = one(tdir))
    γ = SciMLBase.value(_gc_gamma(M(), prob.u0[4], prob.u0[5], Bmag, prob.p))
    return T(tdir * 0.5 * 2π * γ / abs(q2m * Bmag))
end

function _isoutside_callback(isoutside::F) where {F}
    isoutside === ODE_DEFAULT_ISOUTOFDOMAIN && return nothing

    condition = (u, t, integrator) -> isoutside(u, integrator.p, t)
    affect! = function (integrator)
        integrator.u = integrator.uprev
        return terminate!(integrator)
    end

    return DiscreteCallback(condition, affect!)
end

function solve(
        prob::TraceProblem{M}, alg::SciMLBase.AbstractODEAlgorithm;
        dt::Union{Nothing, Real} = nothing,
        adaptive::Bool = isadaptive(alg),
        dense::Bool = false,
        isoutside::F = ODE_DEFAULT_ISOUTOFDOMAIN,
        callback = nothing,
        kwargs...
    ) where {M <: _GCModel, F}
    T = eltype(prob.u0)
    if dt === nothing
        adaptive || throw(
            ArgumentError("$(nameof(typeof(alg))) needs a time step `dt`.")
        )
        step = _gc_initial_dt(prob, T)
        T_sol = T
    else
        ttotal = prob.tspan[2] - prob.tspan[1]
        if !adaptive && sign(dt) != sign(ttotal) && ttotal != 0
            throw(
                ArgumentError(
                    "dt must have the same sign as tspan[2] - tspan[1] for " *
                        "$(nameof(typeof(alg)))."
                )
            )
        end
        step = _promote_ad_val(T, dt)
        T_sol = _promote_ad_type(T, typeof(step))
    end
    T_sol = _promote_ad_type(T_sol, typeof(prob.tspan[1]))
    T_sol = _promote_ad_type(T_sol, typeof(prob.tspan[2]))

    D_p = _static_dual_type(typeof(prob.p))
    D_p !== Union{} && (T_sol = _promote_ad_type(T_sol, D_p))

    default_f = _gc_default_func(M)
    ode_prob = if prob.u0 isa SVector{5, T_sol} && prob.tspan isa Tuple{T_sol, T_sol} &&
            prob.f === default_f
        prob
    else
        # The constructor already promoted `p` and a float `tspan` to `T`.
        tspan = (T_sol(prob.tspan[1]), T_sol(prob.tspan[2]))
        f = prob.f.f in _equations(M) ? default_f :
            ODEFunction{false, FullSpecialize}(prob.f.f)
        _gc_ode_problem(M, SVector{5, T_sol}(prob.u0), tspan, prob.p, f, prob.prob_func)
    end

    cb_out = _isoutside_callback(isoutside)
    cb = cb_out === nothing ? callback :
        callback === nothing ? cb_out : SciMLBase.CallbackSet(cb_out, callback)

    return SciMLBase.__solve(
        ode_prob, alg; dt = step, adaptive, dense, callback = cb, kwargs...
    )
end
