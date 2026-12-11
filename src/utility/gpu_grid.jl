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

# --- Time-Dependent Double-Buffered Device Slab ---

"""
    GPUGridSlab(g1::GPUGrid, g2::GPUGrid, t1, t2)
    GPUGridSlab(fi1, fi2, t1, t2, backend)

`isbits` double-buffered linear time slab between two spatial [`GPUGrid`](@ref) snapshots
`g1` at `t1` and `g2` at `t2` (`t2 > t1`). Queries `(x, t)` clamp `t` into `[t1, t2]` and
linearly interpolate between `g1(x)` and `g2(x)`.
"""
struct GPUGridSlab{G1 <: GPUGrid, G2 <: GPUGrid, T <: AbstractFloat} <: AbstractField{true}
    g1::G1
    g2::G2
    t1::T
    t2::T
    inv_dt::T
end

Adapt.@adapt_structure GPUGridSlab

function GPUGridSlab(g1::G1, g2::G2, t1::Real, t2::Real) where {G1 <: GPUGrid, G2 <: GPUGrid}
    t2 > t1 || throw(ArgumentError("GPUGridSlab requires t2 > t1; got ($t1, $t2)."))
    T = float(promote_type(eltype(g1.fill), eltype(g2.fill), typeof(t1), typeof(t2)))
    t1_T = T(t1)
    t2_T = T(t2)
    return GPUGridSlab{G1, G2, T}(g1, g2, t1_T, t2_T, inv(t2_T - t1_T))
end

function GPUGridSlab(
        fi1::Union{
            FieldInterpolator, FieldInterpolator2D, FieldInterpolator1D,
            SphericalFieldInterpolator,
        },
        fi2::Union{
            FieldInterpolator, FieldInterpolator2D, FieldInterpolator1D,
            SphericalFieldInterpolator,
        },
        t1::Real, t2::Real, backend
    )
    return GPUGridSlab(_to_gpu_grid(fi1, backend), _to_gpu_grid(fi2, backend), t1, t2)
end

@inline function (s::GPUGridSlab{G1, G2, T})(xu, t::Real) where {G1, G2, T}
    TW = promote_type(T, typeof(t))
    z = zero(promote_type(TW, eltype(s.g1.fill), eltype(s.g2.fill)))
    t <= s.t1 && return s.g1(xu) .+ z
    t >= s.t2 && return s.g2(xu) .+ z
    α = (TW(t) - TW(s.t1)) * TW(s.inv_dt)
    w1 = one(TW) - α
    return muladd.(w1, s.g1(xu), α .* s.g2(xu))
end

@inline function (s::GPUGridSlab)(xu)
    throw(ArgumentError("Time-dependent GPUGridSlab must be called with `(xu, t)`."))
end

# --- Analytical Trilinear Value + Jacobian on 3D Cartesian GPUGrid ---

@inline function _axis_eval_deriv(ax::GPUUniformAxis{T}, val::Real) where {T}
    v = val isa Union{AbstractFloat, Integer} ? T(val) : promote_type(T, typeof(val))(val)
    isnan(v) && return (Int32(1), zero(v), zero(v), true)
    v_adj, out = _apply_extrap(v, ax.x0, ax.xmax, ax.bc)
    out && return (Int32(1), zero(v_adj), zero(v_adj), true)
    fv = clamp((v_adj - ax.x0) * ax.inv_dx, zero(T), T(ax.n - Int32(1)))
    i0 = min(unsafe_trunc(Int32, _primal_float(fv)), ax.n - Int32(2))
    w = fv - T(i0)
    in_bounds = (v >= ax.x0 && v <= ax.xmax)
    dw = if ax.bc isa ClampExtrap && !in_bounds
        zero(w)
    else
        oftype(w, ax.inv_dx)
    end
    return (i0 + Int32(1), w, dw, false)
end

@inline function _axis_eval_deriv(ax::GPUNonUniformAxis{T}, val::Real) where {T}
    v = val isa Union{AbstractFloat, Integer} ? T(val) : promote_type(T, typeof(val))(val)
    isnan(v) && return (Int32(1), zero(v), zero(v), true)
    v_adj, out = _apply_extrap(v, ax.x0, ax.xmax, ax.bc)
    out && return (Int32(1), zero(v_adj), zero(v_adj), true)
    c_first = @inbounds ax.coords[1]
    c_last = @inbounds ax.coords[ax.n]
    TW = promote_type(T, typeof(v_adj))
    if v_adj <= c_first
        dw = (ax.bc isa ClampExtrap && v < ax.x0) ? zero(TW) :
            inv(@inbounds(ax.coords[2]) - c_first)
        return (Int32(1), zero(TW), TW(dw), false)
    elseif v_adj >= c_last
        dw = (ax.bc isa ClampExtrap && v > ax.xmax) ? zero(TW) :
            inv(c_last - @inbounds(ax.coords[ax.n - Int32(1)]))
        return (ax.n - Int32(1), one(TW), TW(dw), false)
    end
    i, w = _search_bracket(ax.coords, v_adj, ax.n)
    inv_h = @inbounds inv(ax.coords[i + 1] - ax.coords[i])
    return (i, w, TW(inv_h), false)
end

@inline function _trilinear_value_and_jacobian(data, i1, w1, dw1, i2, w2, dw2, i3, w3, dw3)
    i1_p = Int(i1) + 1
    i2_p = Int(i2) + 1
    i3_p = Int(i3) + 1
    @inbounds begin
        c000 = data[Int(i1), Int(i2), Int(i3)]
        c100 = data[i1_p, Int(i2), Int(i3)]
        c010 = data[Int(i1), i2_p, Int(i3)]
        c110 = data[i1_p, i2_p, Int(i3)]
        c001 = data[Int(i1), Int(i2), i3_p]
        c101 = data[i1_p, Int(i2), i3_p]
        c011 = data[Int(i1), i2_p, i3_p]
        c111 = data[i1_p, i2_p, i3_p]
    end

    c00 = _lerp(c000, c100, w1)
    c10 = _lerp(c010, c110, w1)
    c01 = _lerp(c001, c101, w1)
    c11 = _lerp(c011, c111, w1)
    c0 = _lerp(c00, c10, w2)
    c1 = _lerp(c01, c11, w2)
    val = _lerp(c0, c1, w3)

    d1_00 = (c100 - c000) * dw1
    d1_10 = (c110 - c010) * dw1
    d1_01 = (c101 - c001) * dw1
    d1_11 = (c111 - c011) * dw1
    d1_0 = _lerp(d1_00, d1_10, w2)
    d1_1 = _lerp(d1_01, d1_11, w2)
    col1 = _lerp(d1_0, d1_1, w3)

    d2_0 = (c10 - c00) * dw2
    d2_1 = (c11 - c01) * dw2
    col2 = _lerp(d2_0, d2_1, w3)

    col3 = (c1 - c0) * dw3

    J = SMatrix{3, 3}(
        col1[1], col1[2], col1[3],
        col2[1], col2[2], col2[3],
        col3[1], col3[2], col3[3]
    )
    return val, J
end

"""
    value_and_jacobian(g::GPUGrid, r) -> (val, J)
    value_and_jacobian(s::GPUGridSlab, r, t) -> (val, J)

Evaluate a 3D Cartesian [`GPUGrid`](@ref TestParticle.GPUGrid) or [`GPUGridSlab`](@ref)
together with its analytical spatial Jacobian `J[i, j] = ∂Bᵢ / ∂xⱼ`, enabling guiding-center
stepping on GPU backends without nested automatic differentiation.
"""
@inline function value_and_jacobian(
        g::GPUGrid{3, CartesianCoords{(1, 2, 3)}, X, <:SVector{3}}, r::NTuple{3, Real}
    ) where {X}
    i1, w1, dw1, o1 = _axis_eval_deriv(g.axes[1], r[1])
    i2, w2, dw2, o2 = _axis_eval_deriv(g.axes[2], r[2])
    i3, w3, dw3, o3 = _axis_eval_deriv(g.axes[3], r[3])
    if o1 || o2 || o3
        z = zero(w1) * zero(first(g.fill))
        vzero = g.fill + zero(SVector{3, typeof(z)})
        Jzero = zero(SMatrix{3, 3, typeof(z), 9})
        return vzero, Jzero
    end
    return _trilinear_value_and_jacobian(
        g.data, i1, w1, dw1, i2, w2, dw2, i3, w3, dw3
    )
end

@inline function value_and_jacobian(
        g::GPUGrid{3, CartesianCoords{(1, 2, 3)}, X, <:SVector{3}}, r::AbstractVector
    ) where {X}
    return value_and_jacobian(g, (r[1], r[2], r[3]))
end

@inline function value_and_jacobian(
        s::GPUGridSlab{
            <:GPUGrid{3, CartesianCoords{(1, 2, 3)}, X1, <:SVector{3}},
            <:GPUGrid{3, CartesianCoords{(1, 2, 3)}, X2, <:SVector{3}},
            T,
        },
        r, t::Real
    ) where {X1, X2, T}
    TW = promote_type(T, typeof(t))
    z = zero(promote_type(TW, eltype(s.g1.fill), eltype(s.g2.fill)))
    if t <= s.t1
        v1, J1 = value_and_jacobian(s.g1, r)
        return v1 .+ z, J1 .+ z
    elseif t >= s.t2
        v2, J2 = value_and_jacobian(s.g2, r)
        return v2 .+ z, J2 .+ z
    end
    α = (TW(t) - TW(s.t1)) * TW(s.inv_dt)
    w1 = one(TW) - α
    v1, J1 = value_and_jacobian(s.g1, r)
    v2, J2 = value_and_jacobian(s.g2, r)
    return muladd.(w1, v1, α .* v2), muladd.(w1, J1, α .* J2)
end

@inline function _get_B_jacobian(
        x::SVector{3}, t,
        g::GPUGrid{3, CartesianCoords{(1, 2, 3)}, X, <:SVector{3}}
    ) where {X}
    return value_and_jacobian(g, x)
end

@inline function _get_B_jacobian(
        x::SVector{3}, t,
        s::GPUGridSlab{
            <:GPUGrid{3, CartesianCoords{(1, 2, 3)}, X1, <:SVector{3}},
            <:GPUGrid{3, CartesianCoords{(1, 2, 3)}, X2, <:SVector{3}},
        }
    ) where {X1, X2}
    return value_and_jacobian(s, x, t)
end
