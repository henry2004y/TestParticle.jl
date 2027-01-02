# Device-compatible isbits boundary geometries for particle tracing.

"""
    AbstractBoundary

Abstract supertype for `isbits` computational domain boundaries.
"""
abstract type AbstractBoundary end

"""
    is_outside(r, boundary::AbstractBoundary) -> Bool

Return `true` when position `r` lies outside an absorbing `boundary`.
"""
function is_outside end

"""
    apply_boundary(r, v, boundary::AbstractBoundary) -> (r_new, v_new, absorbed::Bool)

Apply an `isbits` computational domain `boundary` condition to `(r, v)`, returning the
updated position, velocity, and absorption flag.
"""
function apply_boundary end

@inline (b::AbstractBoundary)(u, p, t) = is_outside(_boundary_x(u), b)

"""
    OpenBoundary()

Unbounded open domain with no reflections or absorption.
"""
struct OpenBoundary <: AbstractBoundary end

@inline is_outside(r, ::OpenBoundary) = false
@inline apply_boundary(r, v, ::OpenBoundary) = (r, v, false)

function _validate_box(name, lo, hi)
    (length(lo) == 3 && length(hi) == 3) ||
        throw(ArgumentError("$name requires 3-element bounds `lo` and `hi`."))
    T = float(promote_type(eltype(lo), eltype(hi)))
    lo_s = SVector{3, T}(lo[1], lo[2], lo[3])
    hi_s = SVector{3, T}(hi[1], hi[2], hi[3])
    all(hi_s .> lo_s) || throw(ArgumentError("$name requires hi > lo on all axes."))
    return T, lo_s, hi_s
end

"""
    PeriodicBox(lo, hi)

Rectangular periodic box wrapping each coordinate `k` into `[lo[k], hi[k])`.
"""
struct PeriodicBox{T <: AbstractFloat} <: AbstractBoundary
    lo::SVector{3, T}
    hi::SVector{3, T}
    span::SVector{3, T}
end

function PeriodicBox(lo, hi)
    T, lo_s, hi_s = _validate_box("PeriodicBox", lo, hi)
    return PeriodicBox{T}(lo_s, hi_s, hi_s - lo_s)
end

@inline is_outside(r, ::PeriodicBox) = false

@inline _boundary_primal(x::Real) = float(SciMLBase.value(x))
@inline _boundary_x(u) = SVector{3}(u[1], u[2], u[3])

@inline function _wrap_coord(x::Real, lo::T, hi::T, span::T) where {T}
    TW = promote_type(T, typeof(x))
    s = TW(span)
    δ = x - TW(lo)
    k = floor(_boundary_primal(δ / s))
    y = TW(lo) + (δ - TW(k) * s)
    if y >= TW(hi)
        y = TW(lo)
    elseif y < TW(lo)
        y += s
    end
    return y
end

@inline function apply_boundary(r::SVector{3}, v::SVector{3}, b::PeriodicBox)
    r_new = SVector{3}(
        _wrap_coord(r[1], b.lo[1], b.hi[1], b.span[1]),
        _wrap_coord(r[2], b.lo[2], b.hi[2], b.span[2]),
        _wrap_coord(r[3], b.lo[3], b.hi[3], b.span[3]),
    )
    return r_new, v, false
end

"""
    ReflectingBox(lo, hi)

Rectangular reflecting box `[lo, hi]` bouncing coordinates and flipping normal velocity
components across box walls.
"""
struct ReflectingBox{T <: AbstractFloat} <: AbstractBoundary
    lo::SVector{3, T}
    hi::SVector{3, T}
    span::SVector{3, T}
end

function ReflectingBox(lo, hi)
    T, lo_s, hi_s = _validate_box("ReflectingBox", lo, hi)
    return ReflectingBox{T}(lo_s, hi_s, hi_s - lo_s)
end

@inline is_outside(r, ::ReflectingBox) = false

@inline function _reflect_axis(x::Real, vx::Real, lo::T, hi::T, span::T) where {T}
    TW = promote_type(T, typeof(x), typeof(vx))
    if lo <= x <= hi
        return TW(x), TW(vx)
    end
    s = TW(span)
    δ = TW(x) - TW(lo)
    k = floor(_boundary_primal(δ / (2 * s)))
    rem = δ - TW(k) * (2 * s)
    if rem < zero(TW)
        rem += 2 * s
    end
    if rem > s
        return TW(lo) + (2 * s - rem), -TW(vx)
    else
        return TW(lo) + rem, TW(vx)
    end
end

@inline function apply_boundary(r::SVector{3}, v::SVector{3}, b::ReflectingBox)
    x1, vx1 = _reflect_axis(r[1], v[1], b.lo[1], b.hi[1], b.span[1])
    x2, vx2 = _reflect_axis(r[2], v[2], b.lo[2], b.hi[2], b.span[2])
    x3, vx3 = _reflect_axis(r[3], v[3], b.lo[3], b.hi[3], b.span[3])
    return SVector{3}(x1, x2, x3), SVector{3}(vx1, vx2, vx3), false
end

"""
    AbsorbingBox(lo, hi)

Rectangular absorbing box terminating particles that exit `[lo, hi]`. Also callable as an
`isoutside(u, p, t)` predicate.
"""
struct AbsorbingBox{T <: AbstractFloat} <: AbstractBoundary
    lo::SVector{3, T}
    hi::SVector{3, T}
end

function AbsorbingBox(lo, hi)
    T, lo_s, hi_s = _validate_box("AbsorbingBox", lo, hi)
    return AbsorbingBox{T}(lo_s, hi_s)
end

@inline function is_outside(r, b::AbsorbingBox)
    return r[1] < b.lo[1] || r[1] > b.hi[1] ||
        r[2] < b.lo[2] || r[2] > b.hi[2] ||
        r[3] < b.lo[3] || r[3] > b.hi[3]
end

@inline apply_boundary(r::SVector{3}, v::SVector{3}, b::AbsorbingBox) =
    (r, v, is_outside(r, b))

"""
    AbsorbingSphere(radius; center = SA[0.0, 0.0, 0.0])
    AbsorbingSphere(center, radius)

Spherical absorbing domain terminating particles at `|r - center| > radius`. Also callable
as an `isoutside(u, p, t)` predicate.
"""
struct AbsorbingSphere{T <: AbstractFloat} <: AbstractBoundary
    center::SVector{3, T}
    radius::T
end

function AbsorbingSphere(radius::Real; center = SA[0.0, 0.0, 0.0])
    length(center) == 3 ||
        throw(ArgumentError("AbsorbingSphere requires a 3-element `center`."))
    radius > 0 ||
        throw(ArgumentError("AbsorbingSphere radius must be positive; got $radius."))
    T = float(promote_type(typeof(radius), eltype(center)))
    c_s = SVector{3, T}(center[1], center[2], center[3])
    return AbsorbingSphere{T}(c_s, T(radius))
end

AbsorbingSphere(center, radius::Real) = AbsorbingSphere(radius; center)

@inline function is_outside(r, b::AbsorbingSphere)
    δ = SVector{3}(r[1] - b.center[1], r[2] - b.center[2], r[3] - b.center[3])
    return hypot(δ[1], δ[2], δ[3]) > b.radius
end

@inline apply_boundary(r::SVector{3}, v::SVector{3}, b::AbsorbingSphere) =
    (r, v, is_outside(r, b))

"""
    AbsorbingShell(r_min, r_max; center = SA[0.0, 0.0, 0.0])
    AbsorbingShell(center, r_min, r_max)

Spherical-shell absorbing domain terminating particles whose radial distance
`|r - center|` lies outside `[r_min, r_max]`. Also callable as an `isoutside(u, p, t)`
predicate.
"""
struct AbsorbingShell{T <: AbstractFloat} <: AbstractBoundary
    center::SVector{3, T}
    r_min::T
    r_max::T
    function AbsorbingShell{T}(
            center::SVector{3, T}, r_min::T, r_max::T
        ) where {T <: AbstractFloat}
        r_min >= 0 ||
            throw(ArgumentError("AbsorbingShell r_min must be non-negative; got $r_min."))
        r_max > r_min ||
            throw(
            ArgumentError(
                "AbsorbingShell requires r_max > r_min; got r_min = $r_min, r_max = $r_max."
            )
        )
        return new{T}(center, r_min, r_max)
    end
end

function AbsorbingShell(r_min::Real, r_max::Real; center = SA[0.0, 0.0, 0.0])
    length(center) == 3 ||
        throw(ArgumentError("AbsorbingShell requires a 3-element `center`."))
    T = float(promote_type(typeof(r_min), typeof(r_max), eltype(center)))
    c_s = SVector{3, T}(center[1], center[2], center[3])
    return AbsorbingShell{T}(c_s, T(r_min), T(r_max))
end

AbsorbingShell(center, r_min::Real, r_max::Real) = AbsorbingShell(r_min, r_max; center)

@inline function is_outside(r, b::AbsorbingShell)
    d = hypot(r[1] - b.center[1], r[2] - b.center[2], r[3] - b.center[3])
    return d < b.r_min || d > b.r_max
end

@inline apply_boundary(r::SVector{3}, v::SVector{3}, b::AbsorbingShell) =
    (r, v, is_outside(r, b))

"""
    ExitFate::Int8

Particle termination/status classification returned by [`boundary_fate`](@ref) and the
collisional/optical-depth Boris tracers:
- `FATE_ACTIVE` (`0`): particle remained active in the domain above `E_min`.
- `FATE_INNER_BOUNDARY` (`1`): absorbed at the inner boundary (`r < r_min` of [`AbsorbingShell`](@ref)).
- `FATE_OUTER_BOUNDARY` (`2`): absorbed at the outer boundary (`AbsorbingShell`, [`AbsorbingSphere`](@ref), or [`AbsorbingBox`](@ref)).
- `FATE_THERMALIZED` (`3`): kinetic energy dropped to or below `E_min`.
- `FATE_OUTSIDE` (`4`): terminated by a custom `isoutside(u, p, t)` predicate.
- `FATE_MAX_SUBSTEPS` (`5`): adaptive optical-depth substep budget exhausted before interval completion.
"""
@enum ExitFate::Int8 begin
    FATE_ACTIVE = Int8(0)
    FATE_INNER_BOUNDARY = Int8(1)
    FATE_OUTER_BOUNDARY = Int8(2)
    FATE_THERMALIZED = Int8(3)
    FATE_OUTSIDE = Int8(4)
    FATE_MAX_SUBSTEPS = Int8(5)
end

@doc """
    FATE_ACTIVE

[`ExitFate`](@ref) indicating the particle remained active in the domain above `E_min`
(`0`).
""" FATE_ACTIVE

@doc """
    FATE_INNER_BOUNDARY

[`ExitFate`](@ref) indicating absorption at the inner boundary of an
[`AbsorbingShell`](@ref) (`1`).
""" FATE_INNER_BOUNDARY

@doc """
    FATE_OUTER_BOUNDARY

[`ExitFate`](@ref) indicating absorption at the outer boundary (`2`).
""" FATE_OUTER_BOUNDARY

@doc """
    FATE_THERMALIZED

[`ExitFate`](@ref) indicating kinetic energy dropped to or below `E_min` (`3`).
""" FATE_THERMALIZED

@doc """
    FATE_OUTSIDE

[`ExitFate`](@ref) indicating termination by a custom `isoutside(u, p, t)` predicate (`4`).
""" FATE_OUTSIDE

@doc """
    FATE_MAX_SUBSTEPS

[`ExitFate`](@ref) indicating the adaptive optical-depth substep budget was exhausted (`5`).
""" FATE_MAX_SUBSTEPS

"""
    boundary_fate(r, boundary::AbstractBoundary) -> ExitFate

Classify position `r` against `boundary` as [`FATE_ACTIVE`](@ref ExitFate),
[`FATE_INNER_BOUNDARY`](@ref ExitFate), or [`FATE_OUTER_BOUNDARY`](@ref ExitFate).
"""
@inline boundary_fate(r, b::AbstractBoundary) =
    is_outside(r, b) ? FATE_OUTER_BOUNDARY : FATE_ACTIVE

@inline boundary_fate(r, ::Union{OpenBoundary, PeriodicBox, ReflectingBox}) = FATE_ACTIVE

@inline boundary_fate(r, b::Union{AbsorbingBox, AbsorbingSphere}) =
    is_outside(r, b) ? FATE_OUTER_BOUNDARY : FATE_ACTIVE

@inline function boundary_fate(r, b::AbsorbingShell)
    d = hypot(r[1] - b.center[1], r[2] - b.center[2], r[3] - b.center[3])
    d < b.r_min && return FATE_INNER_BOUNDARY
    d > b.r_max && return FATE_OUTER_BOUNDARY
    return FATE_ACTIVE
end

@inline function _apply_boundary_fate(r::SVector{3}, v::SVector{3}, b::AbstractBoundary)
    r_new, v_new, absorbed = apply_boundary(r, v, b)
    return r_new, v_new, absorbed ? FATE_OUTER_BOUNDARY : FATE_ACTIVE
end

@inline function _apply_boundary_fate(
        r::SVector{3}, v::SVector{3}, b::Union{OpenBoundary, PeriodicBox, ReflectingBox}
    )
    r_new, v_new, _ = apply_boundary(r, v, b)
    return r_new, v_new, FATE_ACTIVE
end

@inline function _apply_boundary_fate(
        r::SVector{3}, v::SVector{3}, b::Union{AbsorbingBox, AbsorbingSphere, AbsorbingShell}
    )
    return r, v, boundary_fate(r, b)
end
