# Angular scattering laws and secondary-electron energy distribution models.

"""
    AbstractScatteringLaw

Abstract supertype for center-of-mass angular scattering laws used by MCC channels.
"""
abstract type AbstractScatteringLaw end

"""
    IsotropicScattering()

Isotropic center-of-mass scattering drawing a direction uniformly on the unit sphere.
"""
struct IsotropicScattering <: AbstractScatteringLaw end

"""
    ForwardScattering()

Zero-deflection forward center-of-mass scattering preserving the pre-collision direction
(standard for keV–MeV inelastic ion/neutral collisions in ASPEN).
"""
struct ForwardScattering <: AbstractScatteringLaw end

"""
    ScreenedRutherfordScattering(η)

Forward-peaked screened Rutherford differential scattering law parameterized by a positive
screening constant or callable `η(E_cm)`, sampling `cosθ = 1 - 2ηu / (1 + η - u)`.
"""
struct ScreenedRutherfordScattering{H} <: AbstractScatteringLaw
    η::H
end

function ScreenedRutherfordScattering(η::Real)
    η > 0 || throw(ArgumentError("Screening parameter `η` must be positive; got $η."))
    return ScreenedRutherfordScattering{typeof(float(η))}(float(η))
end

Adapt.adapt_structure(to, law::ScreenedRutherfordScattering) =
    ScreenedRutherfordScattering(Adapt.adapt(to, law.η))

"""
    TabulatedAngularScattering(energies, cos_theta_cdf)

Tabulated center-of-mass angular distribution interpolated bilinearly in quantile `u ∈ [0, 1]`
(rows) and center-of-mass energy `E_cm` [J] (`energies`, columns of `cos_theta_cdf ∈ [-1, 1]`).
GPU-adaptable via `Adapt.adapt`.
"""
struct TabulatedAngularScattering{E <: AbstractVector, C <: AbstractMatrix} <:
    AbstractScatteringLaw
    energies::E
    cos_theta_cdf::C
    global function _raw_tabulated_angular(
            energies::E, cos_theta_cdf::C
        ) where {E <: AbstractVector, C <: AbstractMatrix}
        return new{E, C}(energies, cos_theta_cdf)
    end
end

function _validate_cdf_table(energies::AbstractVector, table::AbstractMatrix, name::AbstractString)
    length(energies) >= 2 ||
        throw(ArgumentError("$name `energies` must have at least 2 points."))
    issorted(energies; lt = <=) ||
        throw(ArgumentError("$name `energies` must be strictly increasing."))
    size(table, 1) >= 2 ||
        throw(ArgumentError("$name table must have at least 2 quantile rows."))
    size(table, 2) == length(energies) ||
        throw(
        DimensionMismatch(
            "$name table columns ($(size(table, 2))) must match length(energies) ($(length(energies)))."
        )
    )
    return float(promote_type(eltype(energies), eltype(table)))
end

function TabulatedAngularScattering(energies::AbstractVector, cos_theta_cdf::AbstractMatrix)
    T = _validate_cdf_table(energies, cos_theta_cdf, "TabulatedAngularScattering")
    all(x -> -1 <= x <= 1, cos_theta_cdf) ||
        throw(ArgumentError("TabulatedAngularScattering entries must lie in [-1, 1]."))
    return _raw_tabulated_angular(Vector{T}(energies), Matrix{T}(cos_theta_cdf))
end

function Adapt.adapt_structure(to, law::TabulatedAngularScattering)
    return _raw_tabulated_angular(
        Adapt.adapt(to, law.energies), Adapt.adapt(to, law.cos_theta_cdf)
    )
end

@inline function _interp_cdf_table(energies, table, E_cm::T, u::T) where {T <: AbstractFloat}
    nu = Int32(size(table, 1))
    ne = Int32(length(energies))
    u_clamped = clamp(u, zero(T), one(T))
    f_u = u_clamped * T(nu - Int32(1))
    iu0, wu = if f_u >= T(nu - Int32(1))
        nu - Int32(1), one(T)
    elseif f_u <= zero(T)
        Int32(1), zero(T)
    else
        iu = unsafe_trunc(Int32, floor(f_u)) + Int32(1)
        iu, f_u - T(iu - Int32(1))
    end
    iu1 = iu0 + Int32(1)

    E_T = T(E_cm)
    @inbounds begin
        ie0, we = if E_T <= T(energies[1])
            Int32(1), zero(T)
        elseif E_T >= T(energies[ne])
            ne - Int32(1), one(T)
        else
            lo = Int32(1)
            hi = ne
            while hi - lo > Int32(1)
                mid = (lo + hi) >> 1
                if T(energies[mid]) <= E_T
                    lo = mid
                else
                    hi = mid
                end
            end
            e0 = T(energies[lo])
            e1 = T(energies[hi])
            lo, (E_T - e0) / (e1 - e0)
        end
        ie1 = ie0 + Int32(1)
        v0 = muladd(wu, T(table[iu1, ie0]) - T(table[iu0, ie0]), T(table[iu0, ie0]))
        v1 = muladd(wu, T(table[iu1, ie1]) - T(table[iu0, ie1]), T(table[iu0, ie1]))
        return muladd(we, v1 - v0, v0)
    end
end

@inline function _rotate_around_dir(
        ĝ::SVector{3, T}, cosθ::T, ϕ::T
    ) where {T <: AbstractFloat}
    sinθ = sqrt(max(zero(T), muladd(-cosθ, cosθ, one(T))))
    e1, e2 = _unit_perp_vectors(ĝ)
    sϕ, cϕ = sincos(ϕ)
    return cosθ * ĝ + sinθ * (cϕ * e1 + sϕ * e2)
end

@inline function _sample_cm_direction(
        ::IsotropicScattering, w::SVector{3, T}, g::T, E_cm::T, rng::_ParticleRNG
    ) where {T <: AbstractFloat}
    return _sample_unit_sphere(T, rng)
end

@inline function _sample_cm_direction(
        ::ForwardScattering, w::SVector{3, T}, g::T, E_cm::T, rng::_ParticleRNG
    ) where {T <: AbstractFloat}
    n̂ = g > zero(T) ? w / g : SVector{3, T}(zero(T), zero(T), one(T))
    return n̂, rng
end

@inline function _sample_cm_direction(
        law::ScreenedRutherfordScattering, w::SVector{3, T}, g::T, E_cm::T, rng::_ParticleRNG
    ) where {T <: AbstractFloat}
    g <= zero(T) && return SVector{3, T}(zero(T), zero(T), one(T)), rng
    η_val = law.η isa Real ? T(law.η) : max(floatmin(T), T(law.η(E_cm)))
    u1, rng1 = _rand_open(T, rng)
    u2, rng2 = _rand_open(T, rng1)
    cosθ = clamp(one(T) - (T(2) * η_val * u1) / (one(T) + η_val - u1), -one(T), one(T))
    return _rotate_around_dir(w / g, cosθ, T(2) * T(π) * u2), rng2
end

@inline function _sample_cm_direction(
        law::TabulatedAngularScattering, w::SVector{3, T}, g::T, E_cm::T, rng::_ParticleRNG
    ) where {T <: AbstractFloat}
    g <= zero(T) && return SVector{3, T}(zero(T), zero(T), one(T)), rng
    u1, rng1 = _rand_open(T, rng)
    u2, rng2 = _rand_open(T, rng1)
    cosθ = clamp(T(_interp_cdf_table(law.energies, law.cos_theta_cdf, E_cm, u1)), -one(T), one(T))
    return _rotate_around_dir(w / g, cosθ, T(2) * T(π) * u2), rng2
end

# --- Secondary-Electron Energy Models ---

"""
    AbstractSecondaryEnergyModel

Abstract supertype for `isbits`-friendly secondary-electron energy `E_sec` models in
ionizing and electron-stripping collisions.
"""
abstract type AbstractSecondaryEnergyModel end

"""
    FixedEnergyShare(share)

Allocates a fixed fraction `share ∈ [0, 1]` of available post-threshold center-of-mass
energy `(E_cm - E_thresh)` to secondary electrons.
"""
struct FixedEnergyShare{T <: AbstractFloat} <: AbstractSecondaryEnergyModel
    share::T
    function FixedEnergyShare{T}(share::T) where {T <: AbstractFloat}
        0 <= share <= 1 ||
            throw(ArgumentError("`share` must lie in [0, 1]; got $share."))
        return new{T}(share)
    end
end

function FixedEnergyShare(share::Real)
    T = float(typeof(share))
    return FixedEnergyShare{T}(T(share))
end

"""
    FixedSecondaryEnergy(E_sec)

Assigns a deterministic secondary-electron energy [J], given either as a constant or as a
callable `E_sec(E_cm)`, clamped to `[0, E_avail]`.
"""
struct FixedSecondaryEnergy{F} <: AbstractSecondaryEnergyModel
    E_sec::F
end

function FixedSecondaryEnergy(E_sec::Real)
    E_sec >= 0 || throw(ArgumentError("`E_sec` must be non-negative; got $E_sec."))
    return FixedSecondaryEnergy{typeof(float(E_sec))}(float(E_sec))
end

Adapt.adapt_structure(to, m::FixedSecondaryEnergy) =
    FixedSecondaryEnergy(Adapt.adapt(to, m.E_sec))

"""
    OpalSecondaryEnergy(w; max_fraction = 0.5)

Opal–Peterson–Beaty (1971) secondary-electron energy distribution `dσ/dE_sec ∝ 1/(w² + E_sec²)`
over `[0, max_fraction * E_avail]`, sampled via exact inverse CDF `w * tan(u * atan(E_max / w))`.
"""
struct OpalSecondaryEnergy{T <: AbstractFloat} <: AbstractSecondaryEnergyModel
    w::T
    max_fraction::T
    function OpalSecondaryEnergy{T}(w::T, max_fraction::T) where {T <: AbstractFloat}
        w > 0 || throw(ArgumentError("Opal width `w` must be positive; got $w."))
        0 < max_fraction <= 1 ||
            throw(ArgumentError("`max_fraction` must lie in (0, 1]; got $max_fraction."))
        return new{T}(w, max_fraction)
    end
end

function OpalSecondaryEnergy(w::Real; max_fraction::Real = 0.5)
    T = float(promote_type(typeof(w), typeof(max_fraction)))
    return OpalSecondaryEnergy{T}(T(w), T(max_fraction))
end

"""
    TabulatedSecondaryEnergy(energies, E_sec_cdf)

Tabulated secondary-electron energy quantile distribution (e.g., Rudd 1988 DDCS),
interpolated bilinearly in `u ∈ [0, 1]` and `E_cm` [J] and clamped to `[0, E_avail]`.
GPU-adaptable via `Adapt.adapt`.
"""
struct TabulatedSecondaryEnergy{E <: AbstractVector, C <: AbstractMatrix} <:
    AbstractSecondaryEnergyModel
    energies::E
    E_sec_cdf::C
    global function _raw_tabulated_secondary(
            energies::E, E_sec_cdf::C
        ) where {E <: AbstractVector, C <: AbstractMatrix}
        return new{E, C}(energies, E_sec_cdf)
    end
end

function TabulatedSecondaryEnergy(energies::AbstractVector, E_sec_cdf::AbstractMatrix)
    T = _validate_cdf_table(energies, E_sec_cdf, "TabulatedSecondaryEnergy")
    all(>=(0), E_sec_cdf) ||
        throw(ArgumentError("TabulatedSecondaryEnergy entries must be non-negative."))
    return _raw_tabulated_secondary(Vector{T}(energies), Matrix{T}(E_sec_cdf))
end

function Adapt.adapt_structure(to, m::TabulatedSecondaryEnergy)
    return _raw_tabulated_secondary(Adapt.adapt(to, m.energies), Adapt.adapt(to, m.E_sec_cdf))
end

@inline function _sample_secondary_energy(
        m::FixedEnergyShare, E_cm::T, E_avail::T, rng::_ParticleRNG
    ) where {T <: AbstractFloat}
    return T(m.share) * E_avail, rng
end

@inline function _sample_secondary_energy(
        m::FixedSecondaryEnergy, E_cm::T, E_avail::T, rng::_ParticleRNG
    ) where {T <: AbstractFloat}
    e = m.E_sec isa Real ? T(m.E_sec) : T(m.E_sec(E_cm))
    return clamp(e, zero(T), E_avail), rng
end

@inline function _sample_secondary_energy(
        m::OpalSecondaryEnergy, E_cm::T, E_avail::T, rng::_ParticleRNG
    ) where {T <: AbstractFloat}
    E_avail <= zero(T) && return zero(T), rng
    u, rng_next = _rand_open(T, rng)
    E_max = T(m.max_fraction) * E_avail
    w = T(m.w)
    E_sec = w * tan(u * atan(E_max / w))
    return clamp(E_sec, zero(T), E_avail), rng_next
end

@inline function _sample_secondary_energy(
        m::TabulatedSecondaryEnergy, E_cm::T, E_avail::T, rng::_ParticleRNG
    ) where {T <: AbstractFloat}
    E_avail <= zero(T) && return zero(T), rng
    u, rng_next = _rand_open(T, rng)
    e = T(_interp_cdf_table(m.energies, m.E_sec_cdf, E_cm, u))
    return clamp(e, zero(T), E_avail), rng_next
end
