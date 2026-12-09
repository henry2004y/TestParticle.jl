"""
    AbstractDetector

Abstract supertype for allocation-free, `isbits` detector and source surfaces used by
[`trace_first_crossing`](@ref), [`get_first_crossing`](@ref), and
[`vdf_backward_trace`](@ref).
"""
abstract type AbstractDetector end

"""
    PlaneDetector(point, normal)

Infinite plane passing through `point` with unit normal vector `normal`.
"""
struct PlaneDetector{T} <: AbstractDetector
    point::SVector{3, T}
    normal::SVector{3, T}
    function PlaneDetector{T}(point::SVector{3, T}, normal::SVector{3, T}) where {T}
        return new{T}(point, normal)
    end
end

function PlaneDetector(point, normal_vec)
    p = SVector{3}(point[1], point[2], point[3])
    n_raw = SVector{3}(normal_vec[1], normal_vec[2], normal_vec[3])
    n2 = sum(abs2, n_raw)
    iszero(n2) && throw(ArgumentError("PlaneDetector normal must be nonzero."))
    n = n_raw / sqrt(n2)
    T = float(promote_type(eltype(p), eltype(n)))
    return PlaneDetector{T}(SVector{3, T}(p), SVector{3, T}(n))
end

"""
    DiskDetector(center, normal, radius)

Circular disk of `radius` centered at `center` with unit normal vector `normal`.
"""
struct DiskDetector{T} <: AbstractDetector
    center::SVector{3, T}
    normal::SVector{3, T}
    radius::T
    function DiskDetector{T}(
            center::SVector{3, T}, normal::SVector{3, T}, radius::T
        ) where {T}
        return new{T}(center, normal, radius)
    end
end

function DiskDetector(center, normal_vec, radius::Real)
    radius > 0 ||
        throw(ArgumentError("DiskDetector radius must be positive; got $radius."))
    c = SVector{3}(center[1], center[2], center[3])
    n_raw = SVector{3}(normal_vec[1], normal_vec[2], normal_vec[3])
    n2 = sum(abs2, n_raw)
    iszero(n2) && throw(ArgumentError("DiskDetector normal must be nonzero."))
    n = n_raw / sqrt(n2)
    T = float(promote_type(eltype(c), eltype(n), typeof(radius)))
    return DiskDetector{T}(SVector{3, T}(c), SVector{3, T}(n), T(radius))
end

"""
    SphereDetector(center, radius)

Sphere of `radius` centered at `center`.
"""
struct SphereDetector{T} <: AbstractDetector
    center::SVector{3, T}
    radius::T
    function SphereDetector{T}(center::SVector{3, T}, radius::T) where {T}
        return new{T}(center, radius)
    end
end

function SphereDetector(center, radius::Real)
    radius > 0 ||
        throw(ArgumentError("SphereDetector radius must be positive; got $radius."))
    c = SVector{3}(center[1], center[2], center[3])
    T = float(promote_type(eltype(c), typeof(radius)))
    return SphereDetector{T}(SVector{3, T}(c), T(radius))
end

@inline function _detector_signed_distance(r, d::PlaneDetector)
    return (r - d.point) ⋅ d.normal
end

@inline function _detector_signed_distance(r, d::DiskDetector)
    return (r - d.center) ⋅ d.normal
end

@inline function _detector_signed_distance(r, d::SphereDetector)
    δ = r - d.center
    d2 = sum(abs2, δ)
    return iszero(d2) ? -oftype(float(d2), d.radius) : sqrt(d2) - d.radius
end

@inline _detector_valid_intersection(r, ::Union{PlaneDetector, SphereDetector}) = true

@inline function _detector_valid_intersection(r, d::DiskDetector)
    δ = r - d.center
    return sum(abs2, δ) <= d.radius^2
end

function get_first_crossing(sol, detector::AbstractDetector)
    u = sol.u
    u1 = first(u)
    r1 = get_x(u1)
    s1 = _detector_signed_distance(r1, detector)
    T = promote_type(float(eltype(u1)), typeof(s1))
    if iszero(s1) && _detector_valid_intersection(r1, detector)
        return SVector{6, T}(u1)
    end

    @inbounds for i in 2:length(u)
        u2 = u[i]
        r2 = get_x(u2)
        s2 = _detector_signed_distance(r2, detector)
        if s1 * s2 < 0 || (!iszero(s1) && iszero(s2))
            θ = s1 / (s1 - s2)
            r_cross = r1 + θ * (r2 - r1)
            if _detector_valid_intersection(r_cross, detector)
                return SVector{6, T}(muladd.(θ, u2 - u1, u1))
            end
        end
        u1, r1, s1 = u2, r2, s2
    end

    return fill(T(NaN), SVector{6, T})
end

function get_first_crossing(
        sols::Union{AbstractVector, Tuple, SciMLBase.EnsembleSolution},
        detector::AbstractDetector
    )
    trajs = sols isa SciMLBase.EnsembleSolution ? sols.u : sols
    first_st = get_first_crossing(first(trajs), detector)
    states = Vector{typeof(first_st)}(undef, length(trajs))
    states[1] = first_st
    Threads.@threads for i in 2:length(trajs)
        states[i] = get_first_crossing(trajs[i], detector)
    end
    return states
end
