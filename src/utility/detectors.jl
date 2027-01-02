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
    T = promote_type(float(eltype(δ)), typeof(d.radius))
    return (
            iszero(SciMLBase.value(δ[1])) && iszero(SciMLBase.value(δ[2])) &&
            iszero(SciMLBase.value(δ[3]))
        ) ? -T(d.radius) : hypot(δ[1], δ[2], δ[3]) - d.radius
end

@inline function _segment_crossing_fraction(
        r1, r2, s1, s2, detector::Union{PlaneDetector, DiskDetector}
    )
    T = promote_type(float(eltype(r1)), float(eltype(r2)), typeof(s1), typeof(s2))
    if s1 * s2 < 0 || (!iszero(s1) && iszero(s2))
        θ = T(s1 / (s1 - s2))
        r_cross = r1 + θ * (r2 - r1)
        if _detector_valid_intersection(r_cross, detector)
            return true, θ
        end
    end
    return false, zero(T)
end

@inline function _segment_crossing_fraction(r1, r2, s1, s2, detector::SphereDetector)
    d = r2 - r1
    δ1 = r1 - detector.center
    R = detector.radius
    T = promote_type(
        float(eltype(d)), float(eltype(δ1)), typeof(s1), typeof(s2), typeof(R)
    )
    scale_d = float(maximum(abs, SciMLBase.value.(d)))
    (iszero(scale_d) || !isfinite(scale_d)) && return false, zero(T)

    d_s = d / scale_d
    a = T(sum(abs2, d_s))
    iszero(SciMLBase.value(a)) && return false, zero(T)

    # Parameter of closest approach along segment: θ_mid = -(δ1 ⋅ d) / (d ⋅ d).
    θ_mid = -T(((δ1 / scale_d) ⋅ d_s) / a)
    d_norm = T(scale_d) * sqrt(a)
    R_T = T(R)
    R_over_d = R_T / d_norm
    if θ_mid + R_over_d <= zero(T) || θ_mid - R_over_d > one(T)
        if !iszero(s1) && iszero(s2)
            return true, one(T)
        end
        return false, zero(T)
    end

    # Compute perpendicular closest-approach vector from the nearer segment endpoint
    # to avoid catastrophic cancellation between large longitudinal terms.
    p_perp = if SciMLBase.value(θ_mid) <= 0.5
        δ1 + θ_mid * d
    else
        (r2 - detector.center) + (θ_mid - one(T)) * d
    end
    p_norm = if iszero(SciMLBase.value(p_perp[1])) &&
            iszero(SciMLBase.value(p_perp[2])) && iszero(SciMLBase.value(p_perp[3]))
        zero(T)
    else
        T(hypot(p_perp[1], p_perp[2], p_perp[3]))
    end

    if p_norm <= R_T
        Δθ = if iszero(SciMLBase.value(R_T))
            zero(T)
        else
            u_p = p_norm / R_T
            Δu = one(T) - u_p
            iszero(SciMLBase.value(Δu)) ? zero(T) :
                R_over_d * sqrt(Δu * (one(T) + u_p))
        end
        θ1 = θ_mid - Δθ
        if zero(T) < θ1 <= one(T)
            return true, θ1
        end
        θ2 = θ_mid + Δθ
        if zero(T) < θ2 <= one(T)
            return true, θ2
        end
    end
    if !iszero(s1) && iszero(s2)
        return true, one(T)
    end
    return false, zero(T)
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
        crossed, θ = _segment_crossing_fraction(r1, r2, s1, s2, detector)
        if crossed
            return SVector{6, T}(muladd.(θ, u2 - u1, u1))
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

# --- On-the-Fly Device / Host Particle Histograms ---

"""
    EnergyHistogram(counts, emin, emax; log_scale = false)

`Adapt`-compatible 1D kinetic energy histogram for binning particle ensembles on CPU or GPU.
Supports linear (`log_scale = false`) or base-10 logarithmic (`log_scale = true`) energy
spacing over `[emin, emax)`.
"""
struct EnergyHistogram{T <: AbstractFloat, V <: AbstractVector}
    counts::V
    emin::T
    inv_de::T
    nbins::Int32
    log_scale::Bool
end

Adapt.@adapt_structure EnergyHistogram

function EnergyHistogram(
        counts::AbstractVector, emin::Real, emax::Real; log_scale::Bool = false
    )
    nbins = length(counts)
    nbins > 0 || throw(ArgumentError("EnergyHistogram requires at least 1 bin."))
    emax > emin || throw(ArgumentError("EnergyHistogram requires emax > emin."))
    if log_scale && emin <= 0
        throw(ArgumentError("Log-scale EnergyHistogram requires emin > 0."))
    end
    T = float(promote_type(eltype(counts), typeof(emin), typeof(emax)))
    lo = log_scale ? log10(T(emin)) : T(emin)
    hi = log_scale ? log10(T(emax)) : T(emax)
    inv_de = T(nbins) / (hi - lo)
    return EnergyHistogram{T, typeof(counts)}(counts, lo, inv_de, Int32(nbins), log_scale)
end

@inline function _energy_bin_raw(
        emin::T, inv_de::T, nbins::Int32, log_scale::Bool, E::Real
    ) where {T}
    E_T = T(E)
    (log_scale && E_T <= zero(T)) && return Int32(0)
    val = log_scale ? log10(E_T) : E_T
    f = (val - emin) * inv_de
    (zero(T) <= f && f < T(nbins)) || return Int32(0)
    return clamp(unsafe_trunc(Int32, floor(f)) + Int32(1), Int32(1), nbins)
end

"""
    energy_bin(h::EnergyHistogram, E::Real) -> Int32

Return the 1-based bin index for kinetic energy `E` in `h`, or `Int32(0)` if `E` falls
outside `[emin, emax)` (or `E <= 0` when `h.log_scale` is `true`).
"""
@inline function energy_bin(h::EnergyHistogram{T}, E::Real) where {T}
    return _energy_bin_raw(h.emin, h.inv_de, h.nbins, h.log_scale, E)
end

@inline function _kinetic_energy(v::SVector{3, T}, m::Real, ::Nothing) where {T}
    return T(0.5) * T(m) * sum(abs2, v)
end

@inline function _kinetic_energy(u::SVector{3, T}, m::Real, c::Real) where {T}
    c_T = T(c)
    u2 = sum(abs2, u)
    γ = sqrt(one(T) + u2 / (c_T * c_T))
    return T(m) * u2 / (γ + one(T))
end

"""
    accumulate_energy!(h::EnergyHistogram, xv, m; c = nothing, weights = nothing)

Accumulate kinetic energy counts from an `(N, 6)` state array `xv` into `h.counts` on CPU
or device backends. Returns `h.counts`.
"""
function accumulate_energy!(
        h::EnergyHistogram, xv::AbstractMatrix, m::Real;
        c::Union{Nothing, Real} = nothing,
        weights::Union{Nothing, AbstractVector} = nothing
    )
    size(xv, 2) == 6 ||
        throw(DimensionMismatch("xv must have 6 columns; got size $(size(xv))."))
    W = eltype(h.counts)
    n = size(xv, 1)
    weights !== nothing && length(weights) != n && throw(
        DimensionMismatch("weights length $(length(weights)) must match particle count $n.")
    )
    @inbounds for i in 1:n
        v = SVector(xv[i, 4], xv[i, 5], xv[i, 6])
        E = _kinetic_energy(v, m, c)
        b = energy_bin(h, E)
        if b > 0
            w = weights === nothing ? one(W) : W(weights[i])
            h.counts[b] += w
        end
    end
    return h.counts
end

"""
    VDFHistogram(counts, v0, vmax)

`Adapt`-compatible 3D Cartesian velocity distribution histogram for CPU or GPU ensembles,
covering `v[d] ∈ [v0[d], vmax[d])` along each velocity axis.
"""
struct VDFHistogram{T <: AbstractFloat, A <: AbstractArray{<:Real, 3}}
    counts::A
    v0::SVector{3, T}
    inv_dv::SVector{3, T}
    nbins::SVector{3, Int32}
end

Adapt.@adapt_structure VDFHistogram

function VDFHistogram(counts::AbstractArray{<:Real, 3}, v0, vmax)
    nx, ny, nz = size(counts)
    (nx > 0 && ny > 0 && nz > 0) ||
        throw(ArgumentError("VDFHistogram requires positive bin dimensions."))
    T = float(promote_type(eltype(counts), eltype(v0), eltype(vmax)))
    v0_s = SVector{3, T}(v0[1], v0[2], v0[3])
    vmax_s = SVector{3, T}(vmax[1], vmax[2], vmax[3])
    all(vmax_s .> v0_s) || throw(ArgumentError("VDFHistogram requires vmax > v0."))
    nb = SVector{3, Int32}(Int32(nx), Int32(ny), Int32(nz))
    inv_dv = SVector{3, T}(
        T(nx) / (vmax_s[1] - v0_s[1]),
        T(ny) / (vmax_s[2] - v0_s[2]),
        T(nz) / (vmax_s[3] - v0_s[3])
    )
    return VDFHistogram{T, typeof(counts)}(counts, v0_s, inv_dv, nb)
end

@inline function _vdf_axis_bin(v_i::Real, v0_i::T, inv_dv_i::T, n_i::Int32) where {T}
    f = (T(v_i) - v0_i) * inv_dv_i
    (zero(T) <= f && f < T(n_i)) || return Int32(0)
    return clamp(unsafe_trunc(Int32, floor(f)) + Int32(1), Int32(1), n_i)
end

@inline function _vdf_bin_raw(
        v0::SVector{3, T}, inv_dv::SVector{3, T}, nbins::SVector{3, Int32}, v
    ) where {T}
    ix = _vdf_axis_bin(v[1], v0[1], inv_dv[1], nbins[1])
    iy = _vdf_axis_bin(v[2], v0[2], inv_dv[2], nbins[2])
    iz = _vdf_axis_bin(v[3], v0[3], inv_dv[3], nbins[3])
    if ix > Int32(0) && iy > Int32(0) && iz > Int32(0)
        nx = nbins[1]
        ny = nbins[2]
        return ix + nx * ((iy - Int32(1)) + ny * (iz - Int32(1)))
    end
    return Int32(0)
end

"""
    vdf_bin(h::VDFHistogram, v) -> Int32

Return the 1-based linear bin index in `h.counts` for 3-velocity `v`, or `Int32(0)` if `v`
lies outside `[h.v0, vmax)`.
"""
@inline function vdf_bin(h::VDFHistogram{T}, v) where {T}
    return _vdf_bin_raw(h.v0, h.inv_dv, h.nbins, v)
end

"""
    accumulate_vdf!(h::VDFHistogram, xv; weights = nothing)

Accumulate 3D velocity-space counts from an `(N, 6)` state array `xv` into `h.counts` on
CPU or device backends. Returns `h.counts`.
"""
function accumulate_vdf!(
        h::VDFHistogram, xv::AbstractMatrix;
        weights::Union{Nothing, AbstractVector} = nothing
    )
    size(xv, 2) == 6 ||
        throw(DimensionMismatch("xv must have 6 columns; got size $(size(xv))."))
    W = eltype(h.counts)
    n = size(xv, 1)
    weights !== nothing && length(weights) != n && throw(
        DimensionMismatch("weights length $(length(weights)) must match particle count $n.")
    )
    @inbounds for i in 1:n
        v = SVector(xv[i, 4], xv[i, 5], xv[i, 6])
        b = vdf_bin(h, v)
        if b > 0
            w = weights === nothing ? one(W) : W(weights[i])
            h.counts[b] += w
        end
    end
    return h.counts
end
