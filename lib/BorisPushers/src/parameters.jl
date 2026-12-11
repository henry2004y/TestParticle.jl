@inline _promote_ad_type(::Type{T}, ::Type{<:Union{AbstractFloat, Integer}}) where {T} = T
@inline _promote_ad_type(::Type{T}, ::Type{Any}) where {T} = T
@inline _promote_ad_type(::Type{T}, ::Type{S}) where {T, S} = promote_type(T, S)

function _is_ad_real_type(::Type{S}) where {S}
    return S <: Real && !(S <: Union{AbstractFloat, Integer, Rational, Irrational})
end

function _collect_ad_type(
        ::Type{T}, @nospecialize(S), seen::Base.IdSet{Any}, depth::Int
    ) where {T}
    depth > 12 && return T
    S in seen && return T
    if S isa Union
        T_u = T
        for u in Base.uniontypes(S)
            T_u = _collect_ad_type(T_u, u, seen, depth + 1)
        end
        return T_u
    end
    S isa DataType || return T
    if S <: Real
        return _is_ad_real_type(S) ? _promote_ad_type(T, S) : T
    end
    isabstracttype(S) && !(S <: AbstractArray) && return T
    push!(seen, S)
    T_acc = T
    if S <: AbstractArray
        T_acc = _collect_ad_type(T_acc, eltype(S), seen, depth + 1)
    end
    for ft in fieldtypes(S)
        T_acc = _collect_ad_type(T_acc, ft, seen, depth + 1)
    end
    return T_acc
end

@generated function _static_ad_type(::Type{T}, ::Type{P}) where {T, P}
    R = _collect_ad_type(T, P, Base.IdSet{Any}(), 0)
    return :($R)
end

function _type_has_dynamic_field(
        @nospecialize(S), seen::Base.IdSet{Any}, depth::Int
    )
    depth > 12 && return false
    S in seen && return false
    if S isa Union
        return any(u -> _type_has_dynamic_field(u, seen, depth + 1), Base.uniontypes(S))
    end
    S isa DataType || return true
    S === Any && return true
    S === Core.Box && return true
    S <: Real && return false
    isabstracttype(S) && return true
    push!(seen, S)
    if S <: AbstractArray
        _type_has_dynamic_field(eltype(S), seen, depth + 1) && return true
    end
    for ft in fieldtypes(S)
        _type_has_dynamic_field(ft, seen, depth + 1) && return true
    end
    return false
end

@generated function _has_dynamic_field(::Type{P}) where {P}
    res = _type_has_dynamic_field(P, Base.IdSet{Any}(), 0)
    return :($res)
end

@inline _speed_of_light(p) = hasproperty(p, :c) ? p.c : nothing

@inline _lorentz_factor(u, ::Nothing) = one(eltype(u))
@inline function _lorentz_factor(u, c::Real)
    T = _promote_ad_type(float(eltype(u)), typeof(c))
    return sqrt(one(T) + sum(abs2, u) / T(c)^2)
end

"""
    ParticleProps(q2m, m; weight = 1.0, species_id = Int32(0))
    ParticleProps(; q, m, weight = 1.0, species_id = Int32(0))
    ParticleProps(species; weight = 1.0, species_id = Int32(0))

`isbits` per-particle physical properties (`q2m`, `m`, `weight`, `species_id`) for
multi-species and weighted GPU/CPU ensemble tracing.
"""
struct ParticleProps{T <: Real}
    q2m::T
    m::T
    weight::T
    species_id::Int32
end

function ParticleProps(
        q2m::Real, m::Real;
        weight::Real = one(float(promote_type(typeof(q2m), typeof(m)))),
        species_id::Integer = Int32(0)
    )
    T = float(promote_type(typeof(q2m), typeof(m), typeof(weight)))
    return ParticleProps{T}(T(q2m), T(m), T(weight), Int32(species_id))
end

function ParticleProps(;
        q::Real, m::Real,
        weight::Real = one(float(promote_type(typeof(q), typeof(m)))),
        species_id::Integer = Int32(0)
    )
    return ParticleProps(q / m, m; weight, species_id)
end

function ParticleProps(
        species;
        weight::Real = one(float(promote_type(typeof(species.q), typeof(species.m)))),
        species_id::Integer = Int32(0)
    )
    return ParticleProps(species.q / species.m, species.m; weight, species_id)
end

struct _SingleParticleParams{P, T}
    base::P
    q2m::T
    m::T
end

function Base.getproperty(sp::_SingleParticleParams, sym::Symbol)
    sym === :q2m && return getfield(sp, :q2m)
    sym === :m && return getfield(sp, :m)
    sym === :q && return getfield(sp, :q2m) * getfield(sp, :m)
    return getproperty(getfield(sp, :base), sym)
end

function Base.hasproperty(sp::_SingleParticleParams, sym::Symbol)
    (sym === :q2m || sym === :m || sym === :q) && return true
    return hasproperty(getfield(sp, :base), sym)
end

@inline _speed_of_light(sp::_SingleParticleParams) = _speed_of_light(getfield(sp, :base))

"""
    PerParticleParams(base, props)

Parameter wrapper pairing shared field parameters `base` with an array of per-particle
[`ParticleProps`](@ref) for single-kernel multi-species GPU and CPU ensembles.
"""
struct PerParticleParams{P, V <: AbstractVector}
    base::P
    props::V
end

function Adapt.adapt_structure(to, pp::PerParticleParams)
    return PerParticleParams(Adapt.adapt(to, pp.base), Adapt.adapt(to, pp.props))
end

@inline _particle_params(p, i) = p
@inline function _particle_params(pp::PerParticleParams, i)
    prop = @inbounds pp.props[i]
    return _SingleParticleParams(pp.base, prop.q2m, prop.m)
end

@inline _wrap_props(p, ::Nothing) = p
@inline _wrap_props(p, props::AbstractVector{<:ParticleProps}) = PerParticleParams(p, props)

@inline _props_eltype(::AbstractVector{ParticleProps{T}}) where {T} = T
@inline _props_eltype(::AbstractVector{T}) where {T <: ParticleProps} = fieldtype(T, :q2m)

@inline _is_zero_force(::Nothing) = true
@inline _is_zero_force(x) = false

@inline function _eval_ext_accel(p, r, t)
    if hasproperty(p, :F) && !_is_zero_force(p.F)
        return SVector{3}(p.F(r, t)) / p.m
    end
    return nothing
end

@inline function _eval_ext_accel(sp::_SingleParticleParams, r, t)
    base = getfield(sp, :base)
    if hasproperty(base, :F) && !_is_zero_force(base.F)
        return SVector{3}(base.F(r, t)) / getfield(sp, :m)
    end
    return nothing
end

"""
    CachedFields(q2m, E, B, r, t, c[, a_ext])

A parameter container whose field functions return the values already taken at
`(r, t)`.

A step needs the fields at one point only, but a solver asks for that point
twice: once to synchronise the state at the end of a step, and once to advance
the next one from the same node. Carrying the values across the step boundary
saves the second evaluation, and it does so without the step functions having to
know where the fields came from, since they read them in the same way.
"""
struct CachedFields{Q, E, B, R, T, C, A}
    q2m::Q
    E::Returns{E}
    B::Returns{B}
    r::R
    t::T
    c::C
    a_ext::A
end

function CachedFields(q2m, E::Returns{ET}, B::Returns{BT}, r, t, c) where {ET, BT}
    return CachedFields{typeof(q2m), ET, BT, typeof(r), typeof(t), typeof(c), Nothing}(
        q2m, E, B, r, t, c, nothing
    )
end

@inline eval_fields(Efunc, Bfunc, r, t) = (Efunc(r, t), Bfunc(r, t))
@inline _eval_ext_accel(f::CachedFields, r, t) = f.a_ext

@inline function _node_fields(p, r, t)
    E_raw, B_raw = eval_fields(p.E, p.B, r, t)
    a_raw = _eval_ext_accel(p, r, t)
    T0 = _promote_ad_type(float(eltype(r)), typeof(t))
    TE = _promote_ad_type(T0, eltype(E_raw))
    TB = _promote_ad_type(T0, eltype(B_raw))
    E = SVector{3, TE}(E_raw)
    B = SVector{3, TB}(B_raw)
    a_ext = if a_raw === nothing
        nothing
    else
        TA = _promote_ad_type(T0, eltype(a_raw))
        SVector{3, TA}(a_raw)
    end
    return CachedFields(p.q2m, Returns(E), Returns(B), r, t, _speed_of_light(p), a_ext)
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
