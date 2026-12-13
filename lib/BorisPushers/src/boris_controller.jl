"""
    BorisController(safety)

Step size controller that tracks the local gyroperiod rather than a local error
estimate, proposing `dt = safety * 2π / |q B / m|`. Since no error estimate is
formed, steps are never rejected and `safety` is a fraction of the gyroperiod
rather than a tolerance.
"""
struct BorisController{QT} <: AbstractController
    safety::QT
end

mutable struct BorisControllerCache{QT, EEstT, UT} <: AbstractControllerCache
    controller::BorisController{QT}
    q::QT
    EEst::EEstT
    atmp::UT
end

function default_controller(
        ::Type{QT},
        alg::Union{
            AdaptiveBoris, AdaptiveMultistepBoris, AdaptiveVay, AdaptiveHigueraCary,
        }
    ) where {QT}
    return BorisController(QT(alg.safety))
end

function setup_controller_cache(
        alg, atmp, controller::BorisController{QT}, ::Type{EEstT}, args...
    ) where {QT, EEstT}
    return BorisControllerCache{QT, EEstT, typeof(atmp)}(
        controller, one(QT), oneunit(EEstT), atmp
    )
end

@inline function _gyroperiod_dt(B, v, q2m, c, safety)
    ω = abs(q2m) * norm(B)
    iszero(ω) && return nothing
    γ = _lorentz_factor(v, c)
    return (2 * (π * safety) * γ) / ω
end

"""
    gyroperiod_dt(integrator, safety)

Return `safety * 2π γ / |q B / m|` evaluated at the position and time the last
step landed on, or `nothing` when the magnetic field vanishes there.
"""
function gyroperiod_dt(integrator, safety)
    p = integrator.p
    u = integrator.u
    B = p.B(SVector(u[1], u[2], u[3]), integrator.t + integrator.dt)
    dt_mag = _gyroperiod_dt(B, SVector(u[4], u[5], u[6]), p.q2m, _speed_of_light(p), safety)
    dt_mag === nothing && return nothing
    return integrator.tdir * dt_mag
end

function stepsize_controller!(integrator, cache::BorisControllerCache{QT}, alg) where {QT}
    dt_proposed = gyroperiod_dt(integrator, cache.controller.safety)
    q_raw = dt_proposed === nothing ? one(QT) : integrator.dt / dt_proposed
    cache.q = q_raw isa QT ? q_raw : QT(SciMLBase.value(q_raw))
    return cache.q
end

# No error estimate is formed, so a step is never rejected.
accept_step_controller(integrator, ::BorisControllerCache, alg) = true

function step_accept_controller!(integrator, cache::BorisControllerCache, alg, q)
    return integrator.dt / cache.q
end

function step_reject_controller!(integrator, ::BorisControllerCache, alg)
    return nothing
end

if isdefined(OrdinaryDiffEqCore, :_discontinuity_detection_enabled)
    OrdinaryDiffEqCore._discontinuity_detection_enabled(::BorisControllerCache) = false
end
