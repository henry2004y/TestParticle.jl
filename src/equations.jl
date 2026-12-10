# Tracing equations.

get_x(u) = @inbounds SA[u[1], u[2], u[3]]
get_v(u) = @inbounds SA[u[4], u[5], u[6]]

@inline function get_dv(v::AbstractVector{T}, x, p, t) where {T <: AbstractFloat}
    E, B = _eval_EB(T, p.E, p.B, x, t)
    F = _eval_field(T, p.F, x, t)
    q2m = p.q2m isa Union{AbstractFloat, Integer} ? T(p.q2m) : p.q2m
    m = p.m isa Union{AbstractFloat, Integer} ? T(p.m) : p.m
    dv = q2m * (v × B + E) + F / m
    return dv isa ZeroVector ?
        zero(SVector{3, _promote_ad_type(T, typeof(q2m))}) : SVector{3}(dv)
end

@inline function get_dv(v, x, p, t)
    E, B = _eval_EB(p.E, p.B, x, t)
    dv = p.q2m * (v × B + E) + p.F(x, t) / p.m
    return dv isa ZeroVector ?
        zero(SVector{3, promote_type(eltype(v), typeof(p.q2m))}) : dv
end

"""
    get_dx!(dx, v, x, p, t)

In-place solver components for `DynamicalODEProblem` (location).
"""
get_dx!(dx, v, x, p, t) = _store!(dx, v)

"""
    get_dv!(dv, v, x, p, t)

In-place solver components for `DynamicalODEProblem` (velocity).
"""
get_dv!(dv, v, x, p, t) = _store!(dv, @inline get_dv(v, x, p, t))

function get_relativistic_v(γv; c = c)
    γ²v² = γv ⋅ γv
    return γv / √(1 + γ²v² / oftype(float(γ²v²), c)^2)
end

@inline function _store!(dy, rhs)
    @inbounds for i in eachindex(rhs)
        dy[i] = rhs[i]
    end
    return
end

"""
    trace!(dy, y, p, t)

ODE equations for charged particle moving in EM field and external force field with in-place form.
"""
trace!(dy, y, p, t) = _store!(dy, @inline trace(y, p, t))

"""
    trace(y, p, t)::SVector{6}

ODE equations for charged particle moving in EM field and external force field with out-of-place form.
"""
function trace(y, p, t)
    v = get_v(y)
    return vcat(v, get_dv(v, y, p, t))
end

_speed_of_light(p) = hasproperty(p, :c) ? p.c : c

"""
    trace_relativistic!(dy, y, p, t)

ODE equations for relativistic charged particle (x, γv) moving in EM field with in-place form.
The speed of light is `p.c` when present, `c` in SI otherwise.
"""
trace_relativistic!(dy, y, p, t) = _store!(dy, @inline trace_relativistic(y, p, t))

"""
    trace_relativistic(y, p, t) -> SVector{6}

ODE equations for relativistic charged particle (x, γv) moving in EM field with out-of-place form.
"""
function trace_relativistic(y, p, t)
    v = get_relativistic_v(get_v(y); c = _speed_of_light(p))
    return vcat(v, get_dv(v, y, p, t))
end

"""
    _lorentz_factor(u, model, p)

Lorentz factor of the velocity part `u` of a full-orbit state; relativistic states store `γv`
in place of `v`. Other models have no velocity part, so they have no method.
"""
_lorentz_factor(u, ::FullOrbit, p) = one(eltype(u))
_lorentz_factor(γv, ::RelativisticOrbit, p) = sqrt(1 + (γv ⋅ γv) / _speed_of_light(p)^2)
