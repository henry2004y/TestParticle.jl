mutable struct BorisConstantCache{vType, tType, fType} <: OrdinaryDiffEqConstantCache
    v_half::vType
    dt_prev::tType
    fields::fType
end

mutable struct BorisCache{uType, rateType, vType, tType, fType} <:
    OrdinaryDiffEqMutableCache
    u::uType
    uprev::uType
    tmp::uType
    k::rateType
    v_half::vType
    dt_prev::tType
    fields::fType
end

@inline _position(u) = SVector(u[1], u[2], u[3])
@inline function _empty_half_velocity(u, fields, dt)
    T = float(eltype(u))
    T = _promote_ad_type(T, typeof(fields.q2m))
    T = _promote_ad_type(T, typeof(dt))
    T = _promote_ad_type(T, eltype(fields.E.value))
    T = _promote_ad_type(T, eltype(fields.B.value))
    c = fields.c
    if c !== nothing
        T = _promote_ad_type(T, typeof(c))
    end
    return zero(SVector{3, T})
end

# A Boris step forms no derivative stages, so the mutable caches have no first
# and last stage to hand to the integrator, unlike the caches of a Runge-Kutta
# method.
get_fsalfirstlast(::BorisCache, u) = (nothing, nothing)

function alg_cache(
        alg::AbstractBoris, u, rate_prototype, ::Type{uEltypeNoUnits},
        ::Type{uBottomEltypeNoUnits}, ::Type{tTypeNoUnits}, uprev, uprev2, f, t, dt,
        reltol, p, calck, ::Val{false}, args...; kwargs...
    ) where {uEltypeNoUnits, uBottomEltypeNoUnits, tTypeNoUnits}
    fields = _node_fields(p, _position(u), t)
    return BorisConstantCache(
        _empty_half_velocity(u, fields, dt), zero(dt), fields
    )
end

function alg_cache(
        alg::AbstractBoris, u, rate_prototype, ::Type{uEltypeNoUnits},
        ::Type{uBottomEltypeNoUnits}, ::Type{tTypeNoUnits}, uprev, uprev2, f, t, dt,
        reltol, p, calck, ::Val{true}, args...; kwargs...
    ) where {uEltypeNoUnits, uBottomEltypeNoUnits, tTypeNoUnits}
    fields = _node_fields(p, _position(u), t)
    return BorisCache(
        u, uprev, similar(u), similar(rate_prototype),
        _empty_half_velocity(u, fields, dt), zero(dt), fields
    )
end
