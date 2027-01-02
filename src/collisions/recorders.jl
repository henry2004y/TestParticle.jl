# Event recorders and radial energy/reaction deposition histograms.

"""
    ReactionKind::Int8

Reaction channel category stored in [`CollisionEvent`](@ref):
`REACTION_OTHER` (`0`), `REACTION_ELASTIC` (`1`), `REACTION_EXCITATION` (`2`),
`REACTION_IONIZATION` (`3`), `REACTION_CHARGE_EXCHANGE` (`4`), `REACTION_CAPTURE` (`5`),
`REACTION_STRIPPING` (`6`), and `REACTION_PHOTOIONIZATION` (`7`).
"""
@enum ReactionKind::Int8 begin
    REACTION_OTHER = Int8(0)
    REACTION_ELASTIC = Int8(1)
    REACTION_EXCITATION = Int8(2)
    REACTION_IONIZATION = Int8(3)
    REACTION_CHARGE_EXCHANGE = Int8(4)
    REACTION_CAPTURE = Int8(5)
    REACTION_STRIPPING = Int8(6)
    REACTION_PHOTOIONIZATION = Int8(7)
end

@doc """
    REACTION_OTHER

[`ReactionKind`](@ref) for uncategorized collision events (`0`).
""" REACTION_OTHER

@doc """
    REACTION_ELASTIC

[`ReactionKind`](@ref) for elastic scattering events (`1`).
""" REACTION_ELASTIC

@doc """
    REACTION_EXCITATION

[`ReactionKind`](@ref) for inelastic excitation events (`2`).
""" REACTION_EXCITATION

@doc """
    REACTION_IONIZATION

[`ReactionKind`](@ref) for electron- or ion-impact ionization events (`3`).
""" REACTION_IONIZATION

@doc """
    REACTION_CHARGE_EXCHANGE

[`ReactionKind`](@ref) for charge-exchange events (`4`).
""" REACTION_CHARGE_EXCHANGE

@doc """
    REACTION_CAPTURE

[`ReactionKind`](@ref) for electron-capture events (`5`).
""" REACTION_CAPTURE

@doc """
    REACTION_STRIPPING

[`ReactionKind`](@ref) for electron-stripping events (`6`).
""" REACTION_STRIPPING

@doc """
    REACTION_PHOTOIONIZATION

[`ReactionKind`](@ref) for photoionization transition events (`7`).
""" REACTION_PHOTOIONIZATION

"""
    CollisionEvent{T <: AbstractFloat}

`isbits` record of a single Monte Carlo collision event captured by [`CollisionEventRecorder`](@ref):
- `t`: simulation time at the collision.
- `r`, `v_before`, `v_after`: collision position and pre-/post-collision projectile velocities.
- `ΔE`: projectile lab-frame kinetic energy change `0.5 * m * (|v_before|^2 - |v_after|^2)`.
- `E_sec`: center-of-mass secondary-electron kinetic energy sampled for ionizing/stripping channels.
- `kind`: [`ReactionKind`](@ref) category.
- `species_idx`, `channel_idx`: 1-based background species and channel indices.
- `state_before`, `state_after`: integer charge-state multipliers before and after the event.
"""
struct CollisionEvent{T <: AbstractFloat}
    t::T
    r::SVector{3, T}
    v_before::SVector{3, T}
    v_after::SVector{3, T}
    ΔE::T
    E_sec::T
    kind::ReactionKind
    species_idx::Int16
    channel_idx::Int16
    state_before::Int8
    state_after::Int8
end

"""
    AbstractCollisionRecorder

Abstract supertype for collision diagnostic recorders passed via `recorder` to `solve` or
[`trace_boris_collisional!`](@ref).
"""
abstract type AbstractCollisionRecorder end

"""
    NoRecorder()

Zero-overhead no-op collision recorder (default).
"""
struct NoRecorder <: AbstractCollisionRecorder end

@inline _record_event!(::NoRecorder, args...) = nothing
@inline _record_event!(
    ::NoRecorder, t, r::SVector{3}, v_before::SVector{3}, v_after::SVector{3},
    ΔE, E_sec, kind::ReactionKind, species_idx::Int16, channel_idx::Int16,
    state_before::Int8, state_after::Int8, ::SVector{3}, ::Real, ::Int16,
) = nothing
@inline function _record_event!(
        rec::AbstractCollisionRecorder, t, r::SVector{3}, v_before::SVector{3},
        v_after::SVector{3}, ΔE, E_sec, kind::ReactionKind,
        species_idx::Int16, channel_idx::Int16, state_before::Int8, state_after::Int8,
        ::SVector{3}, ::Real, ::Int16,
    )
    return _record_event!(
        rec, t, r, v_before, v_after, ΔE, E_sec, kind,
        species_idx, channel_idx, state_before, state_after,
    )
end
_make_local_recorder(r::NoRecorder) = r
_merge_recorder!(dst::NoRecorder, ::NoRecorder) = dst
@inline _adapt_recorder_for_backend(r::NoRecorder, ::Any) = r
@inline _sync_recorder_from_backend!(::AbstractCollisionRecorder, ::Any) = nothing

"""
    CollisionEventRecorder(T = Float64; max_events = typemax(Int))

CPU event log storing individual [`CollisionEvent`](@ref) instances up to `max_events`.
Multithreaded runs split local buffers across chunks and merge them deterministically.
"""
struct CollisionEventRecorder{T <: AbstractFloat} <: AbstractCollisionRecorder
    events::Vector{CollisionEvent{T}}
    max_events::Int
    function CollisionEventRecorder{T}(
            events::Vector{CollisionEvent{T}}, max_events::Int
        ) where {T <: AbstractFloat}
        max_events >= 0 ||
            throw(ArgumentError("`max_events` must be non-negative; got $max_events."))
        return new{T}(events, max_events)
    end
end

function CollisionEventRecorder(::Type{T} = Float64; max_events::Integer = typemax(Int)) where {
        T <: AbstractFloat,
    }
    return CollisionEventRecorder{T}(CollisionEvent{T}[], Int(max_events))
end

Base.length(rec::CollisionEventRecorder) = length(rec.events)
Base.isempty(rec::CollisionEventRecorder) = isempty(rec.events)
function Base.empty!(rec::CollisionEventRecorder)
    empty!(rec.events)
    return rec
end

function _record_event!(
        rec::CollisionEventRecorder{T}, t, r::SVector{3}, v_before::SVector{3},
        v_after::SVector{3}, ΔE, E_sec, kind::ReactionKind,
        species_idx::Int16, channel_idx::Int16, state_before::Int8, state_after::Int8
    ) where {T}
    length(rec.events) < rec.max_events || return nothing
    ev = CollisionEvent{T}(
        T(t), SVector{3, T}(r), SVector{3, T}(v_before), SVector{3, T}(v_after),
        T(ΔE), T(E_sec), kind, species_idx, channel_idx, state_before, state_after
    )
    push!(rec.events, ev)
    return nothing
end

function _make_local_recorder(rec::CollisionEventRecorder{T}) where {T}
    return CollisionEventRecorder{T}(CollisionEvent{T}[], rec.max_events)
end

function _merge_recorder!(
        dst::CollisionEventRecorder{T}, src::CollisionEventRecorder{T}
    ) where {T}
    rem = dst.max_events - length(dst.events)
    if rem > 0 && !isempty(src.events)
        n_copy = min(rem, length(src.events))
        n_start = length(dst.events)
        resize!(dst.events, n_start + n_copy)
        copyto!(dst.events, n_start + 1, src.events, 1, n_copy)
    end
    return dst
end

"""
    RadialDepositionHistogram(nbins, r_min, r_max; center = SA[0.0, 0.0, 0.0], T = Float64)

`Adapt`-compatible spherical-shell histogram accumulating collision energy deposition,
secondary-electron energy production, and reaction counts per radial shell over `[r_min, r_max)`.
Works on both CPU (via deterministic chunk reduction) and GPU backends.
"""
struct RadialDepositionHistogram{
        T <: AbstractFloat, V <: AbstractVector{T}, C <: AbstractVector{<:Integer},
    } <: AbstractCollisionRecorder
    center::SVector{3, T}
    r_min::T
    inv_dr::T
    nbins::Int32
    energy_loss::V
    secondary_energy::V
    counts::C
    ionization_counts::C
    excitation_counts::C
    capture_counts::C
    stripping_counts::C
    global function _raw_radial_hist(
            center::SVector{3, T}, r_min::T, inv_dr::T, nbins::Int32,
            energy_loss::V, secondary_energy::V,
            counts::C, ionization_counts::C, excitation_counts::C,
            capture_counts::C, stripping_counts::C,
        ) where {T <: AbstractFloat, V <: AbstractVector{T}, C <: AbstractVector{<:Integer}}
        return new{T, V, C}(
            center, r_min, inv_dr, nbins, energy_loss, secondary_energy,
            counts, ionization_counts, excitation_counts, capture_counts, stripping_counts,
        )
    end
end

function RadialDepositionHistogram(
        nbins::Integer, r_min::Real, r_max::Real;
        center = SA[0.0, 0.0, 0.0], T::Type{<:AbstractFloat} = Float64,
    )
    nbins >= 1 ||
        throw(ArgumentError("RadialDepositionHistogram requires `nbins >= 1`; got $nbins."))
    length(center) == 3 ||
        throw(ArgumentError("RadialDepositionHistogram requires a 3-element `center`."))
    TF = T
    c_s = SVector{3, TF}(center[1], center[2], center[3])
    all(isfinite, c_s) ||
        throw(ArgumentError("RadialDepositionHistogram requires a finite `center`; got $center."))
    r0 = TF(r_min)
    r1 = TF(r_max)
    (isfinite(r0) && isfinite(r1)) ||
        throw(ArgumentError("RadialDepositionHistogram requires finite `r_min` and `r_max`."))
    r0 >= zero(TF) ||
        throw(ArgumentError("RadialDepositionHistogram requires `r_min >= 0`; got $r_min."))
    r1 > r0 || throw(
        ArgumentError(
            "RadialDepositionHistogram requires distinct `r_max > r_min` in `$TF`; got r0 = $r0, r1 = $r1."
        )
    )
    n = Int(nbins)
    inv_dr = TF(n) / (r1 - r0)
    (isfinite(inv_dr) && inv_dr > zero(TF)) || throw(
        ArgumentError(
            "RadialDepositionHistogram requires a finite positive inverse bin width in `$TF`; got $inv_dr."
        )
    )
    return _raw_radial_hist(
        c_s, r0, inv_dr, Int32(n),
        zeros(TF, n), zeros(TF, n),
        zeros(Int64, n), zeros(Int64, n), zeros(Int64, n), zeros(Int64, n), zeros(Int64, n),
    )
end

function Adapt.adapt_structure(to, h::RadialDepositionHistogram)
    return _raw_radial_hist(
        h.center, h.r_min, h.inv_dr, h.nbins,
        Adapt.adapt(to, h.energy_loss),
        Adapt.adapt(to, h.secondary_energy),
        Adapt.adapt(to, h.counts),
        Adapt.adapt(to, h.ionization_counts),
        Adapt.adapt(to, h.excitation_counts),
        Adapt.adapt(to, h.capture_counts),
        Adapt.adapt(to, h.stripping_counts),
    )
end

"""
    radial_bin(h::RadialDepositionHistogram, r) -> Int32

Return the 1-based radial bin index for position `r`, or `Int32(0)` if `|r - h.center|`
lies outside `[r_min, r_max)`.
"""
@inline function radial_bin(h::RadialDepositionHistogram{T}, r) where {T}
    d = hypot(T(r[1]) - h.center[1], T(r[2]) - h.center[2], T(r[3]) - h.center[3])
    f = (d - h.r_min) * h.inv_dr
    (zero(T) <= f && f < T(h.nbins)) || return Int32(0)
    return clamp(unsafe_trunc(Int32, floor(f)) + Int32(1), Int32(1), h.nbins)
end

"""
    radial_edges(h::RadialDepositionHistogram)

Return the uniformly spaced shell boundary radii (`nbins + 1` elements) for `h`.
"""
function radial_edges(h::RadialDepositionHistogram{T}) where {T}
    r_max = h.r_min + T(h.nbins) / h.inv_dr
    return range(h.r_min, r_max; length = Int(h.nbins) + 1)
end

"""
    radial_centers(h::RadialDepositionHistogram)

Return the `nbins` radial shell midpoint radii for `h`.
"""
function radial_centers(h::RadialDepositionHistogram{T}) where {T}
    dr = inv(h.inv_dr)
    r0 = h.r_min + T(0.5) * dr
    r1 = h.r_min + (T(h.nbins) - T(0.5)) * dr
    return range(r0, r1; length = Int(h.nbins))
end

function Base.empty!(h::RadialDepositionHistogram)
    fill!(h.energy_loss, zero(eltype(h.energy_loss)))
    fill!(h.secondary_energy, zero(eltype(h.secondary_energy)))
    for arr in (
            h.counts, h.ionization_counts, h.excitation_counts,
            h.capture_counts, h.stripping_counts,
        )
        fill!(arr, zero(eltype(arr)))
    end
    return h
end

@inline function _record_event!(
        h::RadialDepositionHistogram{T, V, C}, t, r::SVector{3}, v_before::SVector{3},
        v_after::SVector{3}, ΔE, E_sec, kind::ReactionKind,
        ::Int16, ::Int16, ::Int8, ::Int8
    ) where {T, V, C}
    b = radial_bin(h, r)
    b > Int32(0) || return nothing
    CI = eltype(C)
    @inbounds begin
        h.energy_loss[b] += T(ΔE)
        h.secondary_energy[b] += T(E_sec)
        h.counts[b] += one(CI)
        if kind == REACTION_IONIZATION
            h.ionization_counts[b] += one(CI)
        elseif kind == REACTION_EXCITATION
            h.excitation_counts[b] += one(CI)
        elseif kind == REACTION_CAPTURE
            h.capture_counts[b] += one(CI)
        elseif kind == REACTION_STRIPPING
            h.stripping_counts[b] += one(CI)
        end
    end
    return nothing
end

function _make_local_recorder(h::RadialDepositionHistogram{T, V, C}) where {T, V, C}
    n = Int(h.nbins)
    CI = eltype(C)
    return _raw_radial_hist(
        h.center, h.r_min, h.inv_dr, h.nbins,
        zeros(T, n), zeros(T, n),
        zeros(CI, n), zeros(CI, n), zeros(CI, n), zeros(CI, n), zeros(CI, n),
    )
end

function _merge_recorder!(
        dst::RadialDepositionHistogram, src::RadialDepositionHistogram
    )
    dst.energy_loss .+= src.energy_loss
    dst.secondary_energy .+= src.secondary_energy
    dst.counts .+= src.counts
    dst.ionization_counts .+= src.ionization_counts
    dst.excitation_counts .+= src.excitation_counts
    dst.capture_counts .+= src.capture_counts
    dst.stripping_counts .+= src.stripping_counts
    return dst
end

"""
    ExosphereRecorder(field::Exosphere.GriddedNeutralField; species = Proton, mass = nothing,
                      weight = 1.0, default_species = 1, record_ena = true)

Two-way kinetic collision recorder accumulating counter-balancing `MomentSource(dn, dmom, dE)`
terms (and optionally emitted `NeutralParticle` ENAs from `ChargeExchangeCollision` events)
into a `TwoWayCoupling` `Exosphere.GriddedNeutralField`. Requires `Exosphere.jl` to be
loaded.

In fluid mode (`record_ena = false` or `field.particles === nothing`), charge exchange deposits
the net neutral-fluid momentum and energy exchange `(m * v_before - m_n * v_n, 0.5 * m * |v_before|^2 - 0.5 * m_n * |v_n|^2)`
into `field.sources` with `dn = 0`. In kinetic-ENA mode (`record_ena = true` and `field.particles !== nothing`),
charge exchange removes only the consumed background target's moments `(-1, -m_n * v_n, -0.5 * m_n * |v_n|^2)`
from `field.sources` while depositing the outgoing ENA into `field.particles` without double-counting.
"""
struct ExosphereRecorder{F, T <: AbstractFloat} <: AbstractCollisionRecorder
    field::F
    mass::T
    weight::T
    default_species::Int32
    record_ena::Bool
    function ExosphereRecorder{F, T}(
            field::F, mass::T, weight::T, default_species::Int32, record_ena::Bool
        ) where {F, T <: AbstractFloat}
        (isfinite(mass) && mass > zero(mass)) ||
            throw(ArgumentError("Projectile `mass` must be positive and finite; got $mass."))
        (isfinite(weight) && weight > zero(weight)) || throw(
            ArgumentError("Macroparticle `weight` must be positive and finite; got $weight.")
        )
        default_species >= Int32(1) || throw(
            ArgumentError(
                "ExosphereRecorder `default_species` must be >= 1; got $default_species."
            )
        )
        return new{F, T}(field, mass, weight, default_species, record_ena)
    end
end

function ExosphereRecorder(args...; kwargs...)
    throw(
        ArgumentError(
            "ExosphereRecorder requires Exosphere.jl. Run `using Exosphere` first."
        )
    )
end

function Adapt.adapt_structure(to, rec::ExosphereRecorder)
    f_dev = Adapt.adapt(to, rec.field)
    return ExosphereRecorder{typeof(f_dev), typeof(rec.mass)}(
        f_dev, rec.mass, rec.weight, rec.default_species, rec.record_ena
    )
end
