module BorisPushersCoreStaticArraysCoreExt

import BorisPushersCore: _to_tuple3, _wrap3
using StaticArraysCore: SVector, StaticVector

@inline function _to_tuple3(v::StaticVector{3}, ::Type{T}) where {T}
    t = Tuple(v)
    return (T(t[1]), T(t[2]), T(t[3]))
end

@inline function _wrap3(::StaticVector{3}, res::NTuple{3, T}) where {T}
    return SVector{3, T}(res)
end

end
