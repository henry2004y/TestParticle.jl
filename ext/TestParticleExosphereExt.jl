module TestParticleExosphereExt

using TestParticle
import TestParticle as TP
using TestParticle: KB_SI, _ParticleRNG, _randn3, _unit_perp_vectors, _sample_neutral_velocity
using Exosphere
import Exosphere as Exo
import Adapt
using StaticArrays: SVector

# --- ExosphereBackground Constructors & BackgroundNeutral Forwarding ---

function TP.ExosphereBackground(
        model::Exo.AbstractNeutralModel; species::Integer = 1, kB::Real = KB_SI
    )
    ns = Exo.n_components(model)
    s = Int(species)
    1 <= s <= ns || throw(
        ArgumentError("ExosphereBackground species $s out of range 1:$ns.")
    )
    kf = float(kB)
    isfinite(kf) && kf > zero(kf) || throw(
        ArgumentError("Boltzmann constant `kB` must be positive and finite; got $kB.")
    )
    return TP.ExosphereBackground{typeof(model), s, typeof(kf)}(model, kf)
end

function TP.ExosphereBackground(
        model::Exo.AbstractNeutralModel, ::Exo.UnitScale; species::Integer = 1
    )
    return TP.ExosphereBackground(model; species, kB = 1.0)
end

function TP.ExosphereBackground(pop::Exo.NeutralPopulation; kB::Real = KB_SI)
    kf = float(kB)
    isfinite(kf) && kf > zero(kf) || throw(
        ArgumentError("Boltzmann constant `kB` must be positive and finite; got $kB.")
    )
    return TP.ExosphereBackground{typeof(pop), 1, typeof(kf)}(pop, kf)
end

function TP.ExosphereBackground(pop::Exo.NeutralPopulation, ::Exo.UnitScale)
    return TP.ExosphereBackground(pop; kB = 1.0)
end

function TP.BackgroundNeutral(
        model::Exo.AbstractNeutralModel; species::Integer = 1, kB::Real = KB_SI
    )
    return TP.ExosphereBackground(model; species, kB)
end

function TP.BackgroundNeutral(
        model::Exo.AbstractNeutralModel, scale::Exo.UnitScale; species::Integer = 1
    )
    return TP.ExosphereBackground(model, scale; species)
end

function TP.BackgroundNeutral(pop::Exo.NeutralPopulation; kB::Real = KB_SI)
    return TP.ExosphereBackground(pop; kB)
end

function TP.BackgroundNeutral(pop::Exo.NeutralPopulation, scale::Exo.UnitScale)
    return TP.ExosphereBackground(pop, scale)
end

# --- Neutral-Background Query & Velocity Sampling Protocol ---

@inline function TP._neutral_mass(
        bg::TP.ExosphereBackground{<:Exo.AbstractNeutralModel, S}, ::Type{T}
    ) where {S, T}
    return T(Exo.species_mass(bg.model, S))
end

@inline function TP._neutral_mass(
        bg::TP.ExosphereBackground{<:Exo.NeutralPopulation, 1}, ::Type{T}
    ) where {T}
    return T(bg.model.species.m)
end

@inline function TP._neutral_local_state(
        bg::TP.ExosphereBackground{<:Exo.ExosphereModel{FT, <:Tuple}, S},
        r::SVector{3, T},
        t,
    ) where {FT, S, T}
    comp = getfield(bg.model.comps, S)
    if comp isa Exo.NeutralPopulation && comp.velocity isa Exo.BiMaxwellianNeutral
        n = max(zero(T), T(Exo.neutral_density(bg.model, r; t = t, species = S)))
        return (n = n, vdf = comp.velocity)
    end
    st = Exo.neutral_state(bg.model, r; t = t, species = S, kB = bg.kB)
    return (
        n = max(zero(T), T(st.n)),
        u = SVector{3, T}(T(st.u[1]), T(st.u[2]), T(st.u[3])),
        T = max(zero(T), T(st.T)),
    )
end

@inline function TP._neutral_local_state(
        bg::TP.ExosphereBackground{<:Exo.AbstractNeutralModel, S},
        r::SVector{3, T},
        t,
    ) where {S, T}
    st = Exo.neutral_state(bg.model, r; t = t, species = S, kB = bg.kB)
    return (
        n = max(zero(T), T(st.n)),
        u = SVector{3, T}(T(st.u[1]), T(st.u[2]), T(st.u[3])),
        T = max(zero(T), T(st.T)),
    )
end

@inline function TP._neutral_local_state(
        bg::TP.ExosphereBackground{<:Exo.NeutralPopulation, 1},
        r::SVector{3, T},
        t,
    ) where {T}
    pop = bg.model
    if pop.velocity isa Exo.BiMaxwellianNeutral
        n = max(zero(T), T(Exo.neutral_density(pop.profile, r; t = t)))
        return (n = n, vdf = pop.velocity)
    end
    st = Exo.neutral_state(pop, r; t = t, kB = bg.kB)
    return (
        n = max(zero(T), T(st.n)),
        u = SVector{3, T}(T(st.u[1]), T(st.u[2]), T(st.u[3])),
        T = max(zero(T), T(st.T)),
    )
end

@inline TP._local_neutral_u(loc::NamedTuple{(:n, :vdf)}) = loc.vdf.u

@inline function TP._sample_local_neutral_v(
        ::Type{T}, bg::TP.ExosphereBackground, loc::NamedTuple{(:n, :u, :T)},
        m_n::T, rng::_ParticleRNG,
    ) where {T}
    return _sample_neutral_velocity(T, loc.u, loc.T, m_n, T(bg.kB), rng)
end

@inline function TP._sample_local_neutral_v(
        ::Type{T}, ::TP.ExosphereBackground, loc::NamedTuple{(:n, :vdf)},
        ::T, rng::_ParticleRNG,
    ) where {T}
    vdf = loc.vdf
    ax = SVector{3, T}(T(vdf.axis[1]), T(vdf.axis[2]), T(vdf.axis[3]))
    e1, e2 = _unit_perp_vectors(ax)
    inv_s2 = inv(sqrt(T(2)))
    σ_perp = T(vdf.vth_perp) * inv_s2
    σ_para = T(vdf.vth_para) * inv_s2
    ξ, rng_next = _randn3(T, rng)
    u = SVector{3, T}(T(vdf.u[1]), T(vdf.u[2]), T(vdf.u[3]))
    v_n = u + (σ_perp * ξ[1]) * e1 + (σ_perp * ξ[2]) * e2 + (σ_para * ξ[3]) * ax
    return v_n, rng_next
end

@inline function TP._local_neutral_vth_rms(
        ::Type{T}, bg::TP.ExosphereBackground, loc::NamedTuple{(:n, :u, :T)}, m_n::T,
    ) where {T}
    return loc.T > zero(T) ? sqrt(T(3) * (T(bg.kB) / m_n) * loc.T) : zero(T)
end

@inline function TP._local_neutral_vth_rms(
        ::Type{T}, ::TP.ExosphereBackground, loc::NamedTuple{(:n, :vdf)}, ::T,
    ) where {T}
    vdf = loc.vdf
    vp = T(vdf.vth_perp)
    vl = T(vdf.vth_para)
    return sqrt(vp * vp + T(0.5) * vl * vl)
end

# --- Photoionization Bridge ---

struct _ExospherePhotoRate{T <: AbstractFloat, M <: Exo.AbstractNeutralModel}
    ν_photo::T
    model::M
end

@inline function (f::_ExospherePhotoRate{T})(r, t) where {T}
    att = max(zero(T), T(Exo.photo_attenuation(f.model, r; t = t)))
    return f.ν_photo * att
end

function Adapt.adapt_structure(to, f::_ExospherePhotoRate)
    return _ExospherePhotoRate(f.ν_photo, Adapt.adapt(to, f.model))
end

struct _ShadowPhotoRate{T <: AbstractFloat, S <: Exo.ShadowCylinder}
    ν_photo::T
    shadow::S
end

@inline function (f::_ShadowPhotoRate{T})(r, t) where {T}
    return Exo.in_shadow(f.shadow, r) ? zero(T) : f.ν_photo
end

Adapt.adapt_structure(to, f::_ShadowPhotoRate) = f

function TP.PhotoionizationTransition(
        ν_photo::Real, model::Exo.AbstractNeutralModel;
        new_state::Integer = Int8(1),
        ν_max::Union{Nothing, Real} = nothing,
    )
    (isfinite(ν_photo) && ν_photo >= 0) || throw(
        ArgumentError(
            "Photoionization frequency `ν_photo` must be non-negative and finite; got $ν_photo."
        )
    )
    rate = _ExospherePhotoRate(float(ν_photo), model)
    return TP.SpontaneousTransition(
        rate; new_state, kind = TP.REACTION_PHOTOIONIZATION, ν_max
    )
end

function TP.PhotoionizationTransition(
        ν_photo::Real, sc::Exo.ShadowCylinder;
        new_state::Integer = Int8(1),
        ν_max::Union{Nothing, Real} = nothing,
    )
    (isfinite(ν_photo) && ν_photo >= 0) || throw(
        ArgumentError(
            "Photoionization frequency `ν_photo` must be non-negative and finite; got $ν_photo."
        )
    )
    rate = _ShadowPhotoRate(float(ν_photo), sc)
    return TP.SpontaneousTransition(
        rate; new_state, kind = TP.REACTION_PHOTOIONIZATION, ν_max
    )
end

# --- Multi-Species NeutralAtmosphere Builders ---

function TP.NeutralAtmosphere(
        model::Exo.AbstractNeutralModel,
        species_channels::Vararg{Tuple{Vararg{TP.AbstractMCCChannel}}, N};
        ν_max::Union{Nothing, Real} = nothing,
        kB::Real = KB_SI,
    ) where {N}
    ns = Exo.n_components(model)
    N == ns || throw(
        ArgumentError(
            "Expected $ns channel tuples (one per neutral species in model); got $N."
        )
    )
    N >= 1 || throw(ArgumentError("NeutralAtmosphere requires at least one species."))
    mccs = ntuple(Val(N)) do i
        chs = species_channels[i]
        !isempty(chs) || throw(ArgumentError("Species $i channel tuple must not be empty."))
        TP.MCCCollision(TP.ExosphereBackground(model; species = i, kB), chs...)
    end
    return TP.NeutralAtmosphere(mccs...; ν_max)
end

function TP.NeutralAtmosphere(
        model::Exo.AbstractNeutralModel,
        pairs::Vararg{
            Pair{<:Integer, <:Union{TP.AbstractMCCChannel, Tuple{Vararg{TP.AbstractMCCChannel}}}},
            N,
        };
        ν_max::Union{Nothing, Real} = nothing,
        kB::Real = KB_SI,
    ) where {N}
    N >= 1 || throw(
        ArgumentError("NeutralAtmosphere requires at least one species => channels pair.")
    )
    ns = Exo.n_components(model)
    mccs = ntuple(Val(N)) do i
        s = Int(first(pairs[i]))
        1 <= s <= ns || throw(ArgumentError("Species index $s out of range 1:$ns."))
        val = last(pairs[i])
        chs = val isa Tuple ? val : (val,)
        !isempty(chs) || throw(ArgumentError("Species $s channel tuple must not be empty."))
        TP.MCCCollision(TP.ExosphereBackground(model; species = s, kB), chs...)
    end
    return TP.NeutralAtmosphere(mccs...; ν_max)
end

function TP.NeutralAtmosphere(
        model::Exo.AbstractNeutralModel,
        ::Exo.UnitScale,
        species_channels::Vararg{Tuple{Vararg{TP.AbstractMCCChannel}}, N};
        ν_max::Union{Nothing, Real} = nothing,
    ) where {N}
    return TP.NeutralAtmosphere(model, species_channels...; ν_max, kB = 1.0)
end

function TP.NeutralAtmosphere(
        model::Exo.AbstractNeutralModel,
        ::Exo.UnitScale,
        pairs::Vararg{
            Pair{<:Integer, <:Union{TP.AbstractMCCChannel, Tuple{Vararg{TP.AbstractMCCChannel}}}},
            N,
        };
        ν_max::Union{Nothing, Real} = nothing,
    ) where {N}
    return TP.NeutralAtmosphere(model, pairs...; ν_max, kB = 1.0)
end

end # module TestParticleExosphereExt
