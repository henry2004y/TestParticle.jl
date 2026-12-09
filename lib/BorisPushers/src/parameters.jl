@inline _promote_ad_type(::Type{T}, ::Type{<:Union{AbstractFloat, Integer}}) where {T} = T
@inline _promote_ad_type(::Type{T}, ::Type{Any}) where {T} = T
@inline _promote_ad_type(::Type{T}, ::Type{S}) where {T, S} = promote_type(T, S)

@inline _speed_of_light(p) = hasproperty(p, :c) ? p.c : nothing

@inline _lorentz_factor(u, ::Nothing) = one(eltype(u))
@inline function _lorentz_factor(u, c::Real)
    T = _promote_ad_type(float(eltype(u)), typeof(c))
    return sqrt(one(T) + sum(abs2, u) / T(c)^2)
end

"""
    CachedFields(q2m, E, B, r, t, c)

A parameter container whose field functions return the values already taken at
`(r, t)`.

A step needs the fields at one point only, but a solver asks for that point
twice: once to synchronise the state at the end of a step, and once to advance
the next one from the same node. Carrying the values across the step boundary
saves the second evaluation, and it does so without the step functions having to
know where the fields came from, since they read them in the same way.
"""
struct CachedFields{Q, E, B, R, T, C}
    q2m::Q
    E::Returns{E}
    B::Returns{B}
    r::R
    t::T
    c::C
end

@inline eval_fields(Efunc, Bfunc, r, t) = (Efunc(r, t), Bfunc(r, t))

@inline function _node_fields(p, r, t)
    E_raw, B_raw = eval_fields(p.E, p.B, r, t)
    T0 = _promote_ad_type(float(eltype(r)), typeof(t))
    TE = _promote_ad_type(T0, eltype(E_raw))
    TB = _promote_ad_type(T0, eltype(B_raw))
    E = SVector{3, TE}(E_raw)
    B = SVector{3, TB}(B_raw)
    return CachedFields(p.q2m, Returns(E), Returns(B), r, t, _speed_of_light(p))
end

"""
    _fields_at(fields, p, r, t)

The fields at `(r, t)`, taking the cached ones if they were taken there and
evaluating them otherwise. The state can move between steps, which a callback
does, and fields carried across such a move would belong to the wrong place.
"""
@inline function _fields_at(fields::CachedFields, p, r, t)
    return fields.r == r && fields.t == t ? fields : _node_fields(p, r, t)
end
