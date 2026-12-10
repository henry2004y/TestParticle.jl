# Device-compatible grid field interpolators.

"""
    GPUUniformAxis{T, B}

Uniformly spaced grid axis of a [`GPUGrid`](@ref TestParticle.GPUGrid); a cell is located
with a multiply.
"""
struct GPUUniformAxis{T, B}
    x0::T
    inv_dx::T
    n::Int32
    xmax::T
    bc::B
end

# `GPUGrid.fill` holds the fill value once, so axes only carry a 0-byte tag.
_axis_bc_tag(::FillExtrap) = FillExtrap(nothing)
_axis_bc_tag(bc) = bc

function GPUUniformAxis(x0::T, dx::T, n::Integer, bc) where {T}
    return GPUUniformAxis(x0, inv(dx), Int32(n), x0 + T(n - 1) * dx, _axis_bc_tag(bc))
end

"""
    GPUNonUniformAxis{T, V<:AbstractVector{T}, B}

Non-uniformly spaced grid axis of a [`GPUGrid`](@ref TestParticle.GPUGrid); a cell is
bracketed with a binary search.
"""
struct GPUNonUniformAxis{T, V <: AbstractVector{T}, B}
    coords::V
    x0::T
    xmax::T
    n::Int32
    bc::B
end

GPUNonUniformAxis(coords::AbstractVector, bc) =
    GPUNonUniformAxis(
    coords, first(coords), last(coords), Int32(length(coords)), _axis_bc_tag(bc)
)

Adapt.@adapt_structure GPUNonUniformAxis

# `D` holds the spanned location components as a type parameter so that indexing a
# location with them compiles to constant offsets.
struct CartesianCoords{D} end

struct SphericalCoords end

"""
    GPUGrid{N, C, X, V, A<:AbstractArray{V, N}} <: AbstractFieldInterpolator

Multilinear interpolator over an `N`-dimensional grid of `V` values that can be evaluated
inside a device kernel. Each axis is a [`GPUUniformAxis`](@ref TestParticle.GPUUniformAxis)
or a [`GPUNonUniformAxis`](@ref TestParticle.GPUNonUniformAxis) carrying its boundary
condition; queries outside a filling axis return `fill`. With `CartesianCoords{D}`, the grid
spans the location components `D`; with `SphericalCoords`, it spans `(r, θ, ϕ)` and
rotates a vector result back into the Cartesian basis.
"""
struct GPUGrid{N, C, X <: NTuple{N, Any}, V, A <: AbstractArray{V, N}} <: AbstractFieldInterpolator
    data::A
    axes::X
    fill::V
    coords::C
end

Adapt.@adapt_structure GPUGrid

@inline function _nan_fill(::Type{V}) where {V}
    if V <: SVector
        T = eltype(V)
        return SVector{length(V), T}(ntuple(_ -> T(NaN), length(V)))
    elseif V <: Number
        return V(NaN)
    else
        return zero(V)
    end
end

@inline _primal_float(x::AbstractFloat) = x
@inline _primal_float(x::ForwardDiff.Dual) = _primal_float(ForwardDiff.value(x))
@inline _primal_float(x::Real) = float(x)

@inline _lerp(c0, c1, w) = muladd(w, c1 - c0, c0)

@inline function _search_bracket(coords::AbstractVector{T}, val::Real, n::Int32) where {T}
    TW = promote_type(T, typeof(val))
    c_first = @inbounds coords[1]
    c_last = @inbounds coords[n]
    val <= c_first && return (Int32(1), zero(TW))
    val >= c_last && return (n - Int32(1), one(TW))

    low = Int32(1)
    high = n
    @inbounds while low <= high
        mid = (low + high) >> 1
        if coords[mid] <= val
            low = mid + Int32(1)
        else
            high = mid - Int32(1)
        end
    end
    i = clamp(high, Int32(1), n - Int32(1))
    @inbounds begin
        c_i = coords[i]
        c_next = coords[i + 1]
    end
    w = (val - c_i) / (c_next - c_i)
    return (i, clamp(w, zero(TW), one(TW)))
end

@inline function _axis_bc(
        ax::Union{GPUUniformAxis{T}, GPUNonUniformAxis{T}}, val::Real
    ) where {T}
    v = val isa Union{AbstractFloat, Integer} ? T(val) : promote_type(T, typeof(val))(val)
    isnan(v) && return (v, true)
    return _apply_extrap(v, ax.x0, ax.xmax, ax.bc)
end

@inline function _axis_cell(ax::GPUUniformAxis{T}, v_adj::Real) where {T}
    fv = clamp((v_adj - ax.x0) * ax.inv_dx, zero(T), T(ax.n - Int32(1)))
    i0 = min(unsafe_trunc(Int32, _primal_float(fv)), ax.n - Int32(2))
    return (i0 + Int32(1), fv - T(i0))
end

@inline function _axis_cell(ax::GPUNonUniformAxis{T}, v_adj::Real) where {T}
    return _search_bracket(ax.coords, v_adj, ax.n)
end

@inline function _axis_eval(
        ax::Union{GPUUniformAxis{T}, GPUNonUniformAxis{T}}, val::Real
    ) where {T}
    v_adj, out = _axis_bc(ax, val)
    out && return (Int32(1), zero(v_adj), true)
    i, w = _axis_cell(ax, v_adj)
    return (i, w, false)
end

# Lerps along the last remaining axis, prepending its corner index to `I`, so that the
# innermost lerps pair values adjacent in memory. Adding `1` (rather than `Int32(1)`)
# promotes each axis index to `Int` once so GPU array indexing avoids redundant extensions
# and stays within the 64-register occupancy tier.
@inline _multilinear(data, ::Tuple{}, ::Tuple{}, I...) = @inbounds data[I...]
@inline function _multilinear(data, i::Tuple, w::Tuple, I...)
    lo = _multilinear(data, Base.front(i), Base.front(w), i[end], I...)
    hi = _multilinear(data, Base.front(i), Base.front(w), i[end] + 1, I...)
    return _lerp(lo, hi, w[end])
end

# Unroll the out-of-bounds tuple check at compile time; `any(last, bcs)` compiles to a
# runtime loop with dynamic tuple indexing that inflates GPU register usage.
@inline _any_out(::Tuple{}) = false
@inline _any_out(bcs::Tuple) = first(bcs)[2] || _any_out(Base.tail(bcs))

# Check boundaries before locating cells so cell indices and weights do not stay live
# across per-axis out-of-bounds branches (which otherwise spills registers to local memory).
@inline function _interpolate(g::GPUGrid{N}, q::NTuple{N, Real}) where {N}
    bcs = map(_axis_bc, g.axes, q)
    _any_out(bcs) && return g.fill + zero(first(bcs)[1]) * zero(g.fill)
    cells = map(_axis_cell, g.axes, map(first, bcs))
    return _multilinear(g.data, map(first, cells), map(last, cells))
end

@inline (g::GPUGrid{N, <:CartesianCoords})(q::NTuple{N, Real}) where {N} = _interpolate(g, q)
@inline (g::GPUGrid{N, CartesianCoords{D}})(xu::AbstractVector) where {N, D} =
    _interpolate(g, map(d -> xu[d], D))

@inline function (g::GPUGrid{3, SphericalCoords})(q::NTuple{3, Real})
    r, θ, ϕ = cart2sph(q...)
    return _to_cartesian(_interpolate(g, (r, θ, ϕ)), θ, ϕ)
end
@inline (g::GPUGrid{3, SphericalCoords})(xu::AbstractVector) = g((xu[1], xu[2], xu[3]))

@inline (g::GPUGrid)(x::Real, xs::Real...) = g((x, xs...))

_gpu_coords(::FieldInterpolator) = CartesianCoords{(1, 2, 3)}()
_gpu_coords(::FieldInterpolator2D) = CartesianCoords{(1, 2)}()
_gpu_coords(fi::FieldInterpolator1D) = CartesianCoords{(fi.dir,)}()
_gpu_coords(::SphericalFieldInterpolator) = SphericalCoords()

# Equally spaced vectors get a uniform axis: locating a cell is then a multiply, not a search.
function _to_gpu_axis(g::AbstractVector, backend, bc)
    T = float(eltype(g))
    n = length(g)
    x0 = T(first(g))
    dx = g isa AbstractRange ? T(step(g)) : (T(last(g)) - x0) / (n - 1)
    uniform = g isa AbstractRange ||
        all(i -> abs(g[i] - (x0 + (i - 1) * dx)) <= sqrt(eps(T)) * abs(dx), 1:n)
    uniform && return GPUUniformAxis(x0, dx, n, bc)
    coords = collect(T, g)
    return GPUNonUniformAxis(
        Adapt.adapt(backend, coords), first(coords), last(coords),
        Int32(n), _axis_bc_tag(bc)
    )
end

function _to_gpu_grid(
        fi::Union{
            FieldInterpolator, FieldInterpolator2D, FieldInterpolator1D,
            SphericalFieldInterpolator,
        },
        backend
    )
    bcs = _device_bcs(fi.spec)
    axes = map((g, bc) -> _to_gpu_axis(g, backend, bc), fi.spec.grids, bcs)
    data = Adapt.adapt(backend, _itp_data(fi.itp))
    return GPUGrid(data, axes, _fill_value(bcs, eltype(data)), _gpu_coords(fi))
end
