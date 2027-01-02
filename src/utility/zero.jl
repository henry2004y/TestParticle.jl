"""
    ZeroField()

Zero-valued, time-independent `AbstractField` representing an absent field. Returns
`zero(SVector{3, T})` for floating-point inputs and `ZeroVector()` otherwise so field
arithmetic drops the term by dispatch.
"""
struct ZeroField <: AbstractField{false} end

struct ZeroVector end

# ZeroVector operations
(+)(::ZeroVector, x) = x
(+)(x, ::ZeroVector) = x
(+)(::ZeroVector, ::ZeroVector) = ZeroVector()
(-)(::ZeroVector, x) = -x
(-)(x, ::ZeroVector) = x
(-)(::ZeroVector, ::ZeroVector) = ZeroVector()
(*)(::ZeroVector, _) = ZeroVector()
(*)(_, ::ZeroVector) = ZeroVector()
(*)(::ZeroVector, ::ZeroVector) = ZeroVector()
(/)(::ZeroVector, _) = ZeroVector()
(×)(::ZeroVector, _) = ZeroVector()
(×)(_, ::ZeroVector) = ZeroVector()
(×)(::ZeroVector, ::ZeroVector) = ZeroVector()

# Convert ZeroVector to SVector{3} when needed
(::Type{T})(::ZeroVector) where {T <: StaticArray} = T(0, 0, 0)

Base.getindex(::ZeroVector, I...) = 0
Base.length(::ZeroVector) = 3
Base.eltype(::Type{ZeroVector}) = Int
Base.eltype(::ZeroVector) = Int
Base.iterate(::ZeroVector, state = 1) = state > 3 ? nothing : (0, state + 1)

# Field interface. Field values are also stored, differentiated and combined with
# `⋅`/`×`/`vcat`, so floats get a real zero vector.
function (::ZeroField)(y)
    T = eltype(y)
    if T <: AbstractFloat || T <: Complex{<:AbstractFloat}
        return zero(SVector{3, T})
    else
        return ZeroVector()
    end
end

(z::ZeroField)(y, t) = z(y)

# Field value as `SVector{3, T}`, for the equations that add up field terms. A `ZeroField`
# term becomes a `ZeroVector`, which the arithmetic drops by dispatch.
@inline _promote_ad_type(::Type{T}, ::Type{<:Union{AbstractFloat, Integer}}) where {T} = T
@inline _promote_ad_type(::Type{T}, ::Type{Any}) where {T} = T
@inline _promote_ad_type(::Type{T}, ::Type{S}) where {T, S} = promote_type(T, S)

@inline function _eval_field(::Type{T}, f, x, t) where {T}
    val = f(x, t)
    return SVector{3, _promote_ad_type(T, eltype(val))}(val)
end
_eval_field(::Type, ::ZeroField, x, t) = ZeroVector()
