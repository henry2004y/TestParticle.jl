module TestParticleExosphereExt

using TestParticle
import TestParticle as TP
using TestParticle: KB_SI, _ParticleRNG, _randn3, _unit_perp_vectors, _sample_neutral_velocity
using Exosphere
import Exosphere as Exo
import Adapt
using LinearAlgebra: norm
using Random: AbstractRNG, default_rng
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
        first_ch::Tuple{Vararg{TP.AbstractMCCChannel}},
        rest_ch::Vararg{Tuple{Vararg{TP.AbstractMCCChannel}}, N};
        ν_max::Union{Nothing, Real} = nothing,
        kB::Real = KB_SI,
    ) where {N}
    species_channels = (first_ch, rest_ch...)
    M = N + 1
    ns = Exo.n_components(model)
    M == ns || throw(
        ArgumentError(
            "Expected $ns channel tuples (one per neutral species in model); got $M."
        )
    )
    mccs = ntuple(Val(M)) do i
        chs = species_channels[i]
        !isempty(chs) || throw(ArgumentError("Species $i channel tuple must not be empty."))
        TP.MCCCollision(TP.ExosphereBackground(model; species = i, kB), chs...)
    end
    return TP.NeutralAtmosphere(mccs...; ν_max)
end

function TP.NeutralAtmosphere(
        model::Exo.AbstractNeutralModel,
        first_pair::Pair{
            <:Integer, <:Union{TP.AbstractMCCChannel, Tuple{Vararg{TP.AbstractMCCChannel}}},
        },
        rest_pairs::Vararg{
            Pair{<:Integer, <:Union{TP.AbstractMCCChannel, Tuple{Vararg{TP.AbstractMCCChannel}}}},
            N,
        };
        ν_max::Union{Nothing, Real} = nothing,
        kB::Real = KB_SI,
    ) where {N}
    pairs = (first_pair, rest_pairs...)
    M = N + 1
    ns = Exo.n_components(model)
    mccs = ntuple(Val(M)) do i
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
        first_ch::Tuple{Vararg{TP.AbstractMCCChannel}},
        rest_ch::Vararg{Tuple{Vararg{TP.AbstractMCCChannel}}, N};
        ν_max::Union{Nothing, Real} = nothing,
    ) where {N}
    return TP.NeutralAtmosphere(model, first_ch, rest_ch...; ν_max, kB = 1.0)
end

function TP.NeutralAtmosphere(
        model::Exo.AbstractNeutralModel,
        ::Exo.UnitScale,
        first_pair::Pair{
            <:Integer, <:Union{TP.AbstractMCCChannel, Tuple{Vararg{TP.AbstractMCCChannel}}},
        },
        rest_pairs::Vararg{
            Pair{<:Integer, <:Union{TP.AbstractMCCChannel, Tuple{Vararg{TP.AbstractMCCChannel}}}},
            N,
        };
        ν_max::Union{Nothing, Real} = nothing,
    ) where {N}
    return TP.NeutralAtmosphere(model, first_pair, rest_pairs...; ν_max, kB = 1.0)
end

# --- Volumetric Pickup-Ion / Photoion Sampler (`sample_photoions`) ---

@inline function _local_production_rate(
        model::Exo.AbstractNeutralModel,
        x::SVector{3, FT},
        s::Int,
        t,
        ν_f::FT,
        center::SVector{3, FT},
        rcut_val::FT,
    ) where {FT <: AbstractFloat}
    norm(x - center) >= rcut_val || return zero(FT)
    att = max(zero(FT), FT(Exo.photo_attenuation(model, x; t = t)))
    att > zero(FT) || return zero(FT)
    n = max(zero(FT), FT(Exo.neutral_density(model, x; t = t, species = s)))
    n > zero(FT) || return zero(FT)
    return ν_f * n * att
end

@inline function _axis_active_flags(h::SVector{3, FT}) where {FT <: AbstractFloat}
    return (h[1] > zero(FT), h[2] > zero(FT), h[3] > zero(FT))
end

@inline function _corner_allowed(ic::Int, a1::Bool, a2::Bool, a3::Bool)
    return (a1 || (ic & 1) == 0) &&
        (a2 || ((ic >> 1) & 1) == 0) &&
        (a3 || ((ic >> 2) & 1) == 0)
end

@inline function _octant_offset(ic::Int, h::SVector{3, FT}, mag::FT, a1::Bool, a2::Bool, a3::Bool) where {FT <: AbstractFloat}
    s1 = (ic & 1) == 1 ? mag : -mag
    s2 = ((ic >> 1) & 1) == 1 ? mag : -mag
    s3 = ((ic >> 2) & 1) == 1 ? mag : -mag
    return SVector{3, FT}(
        a1 ? s1 * h[1] : zero(FT),
        a2 ? s2 * h[2] : zero(FT),
        a3 ? s3 * h[3] : zero(FT),
    )
end

function _collect_photoion_leaves!(
        centers::Vector{SVector{3, FT}},
        widths::Vector{SVector{3, FT}},
        rates::Vector{FT},
        bounds::Vector{FT},
        model::Exo.AbstractNeutralModel,
        c::SVector{3, FT},
        h::SVector{3, FT},
        depth::Int,
        s::Int,
        t,
        ν_f::FT,
        center::SVector{3, FT},
        rcut_val::FT,
    ) where {FT <: AbstractFloat}
    r_rel = norm(c - center)
    half = FT(0.5) * norm(h)
    r_rel + half <= rcut_val && return nothing

    straddle = r_rel - half < rcut_val
    a1, a2, a3 = _axis_active_flags(h)
    qc = _local_production_rate(model, c, s, t, ν_f, center, rcut_val)
    q_min = qc
    q_max = qc
    for ic in 0:7
        _corner_allowed(ic, a1, a2, a3) || continue
        pt = c + _octant_offset(ic, h, FT(0.5), a1, a2, a3)
        qp = _local_production_rate(model, pt, s, t, ν_f, center, rcut_val)
        q_min = min(q_min, qp)
        q_max = max(q_max, qp)
    end

    if depth < 3 && (straddle || (q_max > zero(FT) && (q_min == zero(FT) || q_max > FT(2) * q_min)))
        hh = SVector{3, FT}(
            a1 ? FT(0.5) * h[1] : zero(FT),
            a2 ? FT(0.5) * h[2] : zero(FT),
            a3 ? FT(0.5) * h[3] : zero(FT),
        )
        for ic in 0:7
            _corner_allowed(ic, a1, a2, a3) || continue
            cc = c + _octant_offset(ic, h, FT(0.25), a1, a2, a3)
            _collect_photoion_leaves!(
                centers, widths, rates, bounds, model, cc, hh, depth + 1,
                s, t, ν_f, center, rcut_val,
            )
        end
        return nothing
    end

    g_off = inv(FT(2) * sqrt(FT(3)))
    q_sum = zero(FT)
    n_quad = 0
    q_bound = q_max
    for ic in 0:7
        _corner_allowed(ic, a1, a2, a3) || continue
        qg_pt = c + _octant_offset(ic, h, g_off, a1, a2, a3)
        qg = _local_production_rate(model, qg_pt, s, t, ν_f, center, rcut_val)
        q_sum += qg
        n_quad += 1
        q_bound = max(q_bound, qg)
    end

    q_mean = q_sum / FT(n_quad)
    q_mean > zero(FT) || return nothing

    vol = (a1 ? h[1] : one(FT)) * (a2 ? h[2] : one(FT)) * (a3 ? h[3] : one(FT))
    push!(centers, c)
    push!(widths, h)
    push!(rates, q_mean * vol)
    push!(bounds, max(q_bound, q_mean) * FT(1.05))
    return nothing
end

function _sample_in_leaf(
        rng::AbstractRNG,
        model::Exo.AbstractNeutralModel,
        c_j::SVector{3, FT},
        h_j::SVector{3, FT},
        q_bound::FT,
        s::Int,
        t,
        ν_f::FT,
        center::SVector{3, FT},
        rcut_val::FT;
        max_tries::Int = 1024,
    ) where {FT <: AbstractFloat}
    qb = q_bound
    for _ in 1:max_tries
        ox = h_j[1] > zero(FT) ? (rand(rng, FT) - FT(0.5)) * h_j[1] : zero(FT)
        oy = h_j[2] > zero(FT) ? (rand(rng, FT) - FT(0.5)) * h_j[2] : zero(FT)
        oz = h_j[3] > zero(FT) ? (rand(rng, FT) - FT(0.5)) * h_j[3] : zero(FT)
        cand = SVector{3, FT}(c_j[1] + ox, c_j[2] + oy, c_j[3] + oz)
        q_cand = _local_production_rate(model, cand, s, t, ν_f, center, rcut_val)
        if q_cand > zero(FT)
            qb = max(qb, q_cand)
            if rand(rng, FT) * qb < q_cand
                return cand, qb
            end
        end
    end
    throw(ArgumentError("Failed to sample a valid photoionization position inside active cell $c_j."))
end

function _sample_photoions(
        rng::AbstractRNG,
        model::Exo.AbstractNeutralModel,
        grid::Exo.CartesianNeutralGrid{D},
        ν_photo::Real,
        nparticles::Integer;
        species::Integer = 1,
        dt::Union{Nothing, Real} = nothing,
        rcut::Union{Nothing, Real} = nothing,
        t = nothing,
        kB::Real = KB_SI,
        FT::Type{<:AbstractFloat} = Float64,
    ) where {D}
    nparticles >= 1 ||
        throw(ArgumentError("sample_photoions requires `nparticles >= 1`; got $nparticles."))
    (isfinite(ν_photo) && ν_photo > 0) || throw(
        ArgumentError(
            "Photoionization frequency `ν_photo` must be positive and finite; got $ν_photo."
        )
    )
    dt === nothing || (isfinite(dt) && dt > 0) || throw(
        ArgumentError("Time step `dt` must be positive and finite; got $dt.")
    )
    nc = Exo.n_components(model)
    s = Int(species)
    1 <= s <= nc || throw(ArgumentError("Species index $s out of range 1:$nc."))
    (isfinite(kB) && kB > 0) || throw(
        ArgumentError("Boltzmann constant `kB` must be positive and finite; got $kB.")
    )

    rcut_val = FT(rcut === nothing ? (hasproperty(model, :Rp) ? model.Rp : 0.0) : rcut)
    center = hasproperty(model, :center) ? SVector{3, FT}(model.center) : zero(SVector{3, FT})
    h = SVector{3, FT}(
        D >= 1 ? FT(grid.dx[1]) : zero(FT),
        D >= 2 ? FT(grid.dx[2]) : zero(FT),
        D >= 3 ? FT(grid.dx[3]) : zero(FT),
    )

    active_centers = SVector{3, FT}[]
    active_widths = SVector{3, FT}[]
    cell_rates = FT[]
    active_bounds = FT[]
    nu_f = FT(ν_photo)
    for idx in CartesianIndices(grid.dims)
        c = SVector{3, FT}(Exo.cell_center(grid, idx))
        _collect_photoion_leaves!(
            active_centers, active_widths, cell_rates, active_bounds,
            model, c, h, 0, s, t, nu_f, center, rcut_val,
        )
    end

    isempty(cell_rates) && throw(
        ArgumentError("Total photoionization production rate is zero in the sampling domain.")
    )
    total_rate = sum(cell_rates)
    total_rate > zero(FT) || throw(
        ArgumentError("Total photoionization production rate is zero in the sampling domain.")
    )

    n_active = length(cell_rates)
    cdf = Vector{FT}(undef, n_active)
    acc = zero(FT)
    inv_tot = inv(total_rate)
    @inbounds for j in 1:n_active
        acc += cell_rates[j] * inv_tot
        cdf[j] = acc
    end
    @inbounds cdf[end] = one(FT)

    np = Int(nparticles)
    xv = Matrix{FT}(undef, np, 6)
    @inbounds for i in 1:np
        u = (FT(i - 1) + rand(rng, FT)) / FT(np)
        j = min(searchsortedfirst(cdf, u), n_active)
        x, active_bounds[j] = _sample_in_leaf(
            rng, model, active_centers[j], active_widths[j], active_bounds[j],
            s, t, nu_f, center, rcut_val,
        )
        v = rand(rng, Exo.local_vdf(model, x; t = t, species = s, kB = kB))
        xv[i, 1] = x[1]
        xv[i, 2] = x[2]
        xv[i, 3] = x[3]
        xv[i, 4] = FT(v[1])
        xv[i, 5] = FT(v[2])
        xv[i, 6] = FT(v[3])
    end

    w_each = dt === nothing ? total_rate / FT(np) : (total_rate * FT(dt)) / FT(np)
    weights = fill(w_each, np)
    return (; xv, weights, total_rate)
end

function TP.sample_photoions(
        rng::AbstractRNG,
        model::Exo.AbstractNeutralModel,
        grid::Exo.CartesianNeutralGrid,
        ν_photo::Real,
        nparticles::Integer;
        kw...,
    )
    return _sample_photoions(rng, model, grid, ν_photo, nparticles; kw...)
end

function TP.sample_photoions(
        model::Exo.AbstractNeutralModel,
        grid::Exo.CartesianNeutralGrid,
        ν_photo::Real,
        nparticles::Integer;
        kw...,
    )
    return _sample_photoions(default_rng(), model, grid, ν_photo, nparticles; kw...)
end

function TP.sample_photoions(
        rng::AbstractRNG,
        model::Exo.AbstractNeutralModel,
        grid::Exo.CartesianNeutralGrid,
        ::Exo.UnitScale,
        ν_photo::Real,
        nparticles::Integer;
        kw...,
    )
    return _sample_photoions(rng, model, grid, ν_photo, nparticles; kw..., kB = 1.0)
end

function TP.sample_photoions(
        model::Exo.AbstractNeutralModel,
        grid::Exo.CartesianNeutralGrid,
        scale::Exo.UnitScale,
        ν_photo::Real,
        nparticles::Integer;
        kw...,
    )
    return TP.sample_photoions(default_rng(), model, grid, scale, ν_photo, nparticles; kw...)
end

function _bounds_to_grid(lo, hi, dims, ::Type{FT}) where {FT <: AbstractFloat}
    D = length(dims)
    (1 <= D <= 3 && length(lo) == D && length(hi) == D) || throw(
        ArgumentError(
            "Domain bounds `lo`, `hi`, and `dims` must have matching length in 1:3; " *
                "got lengths ($(length(lo)), $(length(hi)), $D)."
        )
    )
    all(>(0), dims) || throw(ArgumentError("Grid `dims` must all be >= 1; got $dims."))
    all(d -> hi[d] > lo[d], 1:D) ||
        throw(ArgumentError("Domain bounds require `hi > lo` along every axis."))
    dx = ntuple(d -> FT(hi[d] - lo[d]) / FT(dims[d]), Val(D))
    origin = ntuple(d -> FT(lo[d]) + FT(0.5) * dx[d], Val(D))
    dims_t = ntuple(d -> Int(dims[d]), Val(D))
    return Exo.CartesianNeutralGrid(origin, dx, dims_t; FT = FT)
end

function TP.sample_photoions(
        rng::AbstractRNG,
        model::Exo.AbstractNeutralModel,
        lo,
        hi,
        dims,
        ν_photo::Real,
        nparticles::Integer;
        FT::Type{<:AbstractFloat} = Float64,
        kw...,
    )
    grid = _bounds_to_grid(lo, hi, dims, FT)
    return _sample_photoions(rng, model, grid, ν_photo, nparticles; FT, kw...)
end

function TP.sample_photoions(
        model::Exo.AbstractNeutralModel,
        lo,
        hi,
        dims,
        ν_photo::Real,
        nparticles::Integer;
        kw...,
    )
    return TP.sample_photoions(default_rng(), model, lo, hi, dims, ν_photo, nparticles; kw...)
end

function TP.sample_photoions(
        rng::AbstractRNG,
        model::Exo.AbstractNeutralModel,
        lo,
        hi,
        dims,
        ::Exo.UnitScale,
        ν_photo::Real,
        nparticles::Integer;
        kw...,
    )
    return TP.sample_photoions(rng, model, lo, hi, dims, ν_photo, nparticles; kw..., kB = 1.0)
end

function TP.sample_photoions(
        model::Exo.AbstractNeutralModel,
        lo,
        hi,
        dims,
        scale::Exo.UnitScale,
        ν_photo::Real,
        nparticles::Integer;
        kw...,
    )
    return TP.sample_photoions(
        default_rng(), model, lo, hi, dims, scale, ν_photo, nparticles; kw...
    )
end

function TP.sample_photoions(
        rng::AbstractRNG,
        field::Exo.GriddedNeutralField{<:Exo.CartesianNeutralGrid},
        ν_photo::Real,
        nparticles::Integer;
        kw...,
    )
    return _sample_photoions(rng, field, field.grid, ν_photo, nparticles; kw...)
end

function TP.sample_photoions(
        field::Exo.GriddedNeutralField{<:Exo.CartesianNeutralGrid},
        ν_photo::Real,
        nparticles::Integer;
        kw...,
    )
    return _sample_photoions(default_rng(), field, field.grid, ν_photo, nparticles; kw...)
end

function TP.sample_photoions(
        rng::AbstractRNG,
        field::Exo.GriddedNeutralField{<:Exo.CartesianNeutralGrid},
        ::Exo.UnitScale,
        ν_photo::Real,
        nparticles::Integer;
        kw...,
    )
    return _sample_photoions(rng, field, field.grid, ν_photo, nparticles; kw..., kB = 1.0)
end

function TP.sample_photoions(
        field::Exo.GriddedNeutralField{<:Exo.CartesianNeutralGrid},
        scale::Exo.UnitScale,
        ν_photo::Real,
        nparticles::Integer;
        kw...,
    )
    return TP.sample_photoions(default_rng(), field, scale, ν_photo, nparticles; kw...)
end

# --- Two-Way Kinetic Feedback Recorder (`ExosphereRecorder`) ---

function TP.ExosphereRecorder(
        field::Exo.GriddedNeutralField;
        species = Proton,
        mass::Union{Nothing, Real} = nothing,
        weight::Real = 1.0,
        default_species::Integer = 1,
        record_ena::Bool = true,
    )
    Exo.coupling_mode(field) isa Exo.TwoWayCoupling || throw(
        ArgumentError(
            "ExosphereRecorder requires a TwoWayCoupling GriddedNeutralField " *
                "(set `two_way = true` or `particle_capacity > 0`)."
        )
    )
    m_val = float(@something mass species.m)
    w_val = float(weight)
    FT = eltype(field.n)
    ns = Exo.n_components(field)
    ds = Int(default_species)
    1 <= ds <= ns ||
        throw(ArgumentError("ExosphereRecorder `default_species` $ds out of range 1:$ns."))
    return TP.ExosphereRecorder{typeof(field), FT}(
        field, FT(m_val), FT(w_val), Int32(ds), record_ena
    )
end

function Base.empty!(rec::TP.ExosphereRecorder{<:Exo.GriddedNeutralField})
    Exo.reset_sources!(rec.field)
    return rec
end

@inline function TP._record_event!(
        rec::TP.ExosphereRecorder{<:Exo.GriddedNeutralField, FT},
        t,
        r::SVector{3},
        v_before::SVector{3},
        v_after::SVector{3},
        ΔE,
        E_sec,
        kind::TP.ReactionKind,
        species_idx::Int16,
        channel_idx::Int16,
        state_before::Int8,
        state_after::Int8,
        v_n::SVector{3},
        m_n::Real,
        bg_species_idx::Int16,
    ) where {FT}
    s = if bg_species_idx > Int16(0)
        Int(bg_species_idx)
    elseif species_idx > Int16(0)
        Int(species_idx)
    else
        Int(rec.default_species)
    end
    1 <= s <= Exo.n_components(rec.field) || return nothing
    pos = SVector{3, FT}(FT(r[1]), FT(r[2]), FT(r[3]))
    vb = SVector{3, FT}(FT(v_before[1]), FT(v_before[2]), FT(v_before[3]))
    va = SVector{3, FT}(FT(v_after[1]), FT(v_after[2]), FT(v_after[3]))
    vn = SVector{3, FT}(FT(v_n[1]), FT(v_n[2]), FT(v_n[3]))
    mn = FT(m_n)
    emit_ena = rec.record_ena && kind == TP.REACTION_CHARGE_EXCHANGE &&
        rec.field.particles !== nothing
    if kind == TP.REACTION_PHOTOIONIZATION
        (state_before == Int8(0) && state_after != Int8(0)) || return nothing
        dn = -rec.weight
        dmom = -(rec.weight * rec.mass) * vb
        dE = -FT(0.5) * rec.weight * rec.mass * (vb[1] * vb[1] + vb[2] * vb[2] + vb[3] * vb[3])
    elseif kind == TP.REACTION_IONIZATION || kind == TP.REACTION_CAPTURE || emit_ena
        dn = -rec.weight
        dmom = -(rec.weight * mn) * vn
        dE = -FT(0.5) * rec.weight * mn * (vn[1] * vn[1] + vn[2] * vn[2] + vn[3] * vn[3])
    elseif kind == TP.REACTION_CHARGE_EXCHANGE
        dn = zero(FT)
        dmom = rec.weight * (rec.mass * vb - mn * vn)
        ke_vb = vb[1] * vb[1] + vb[2] * vb[2] + vb[3] * vb[3]
        ke_vn = vn[1] * vn[1] + vn[2] * vn[2] + vn[3] * vn[3]
        dE = FT(0.5) * rec.weight * (rec.mass * ke_vb - mn * ke_vn)
    else
        dn = zero(FT)
        dmom = (rec.weight * rec.mass) * (vb - va)
        dE = rec.weight * FT(ΔE)
    end
    Exo.deposit_neutral_source!(rec.field, pos, Exo.MomentSource(dn, dmom, dE), s)
    if emit_ena
        ena = Exo.NeutralParticle{FT}(pos, vb, rec.mass, rec.weight, Int32(s))
        Exo.deposit_neutral_particle!(rec.field, ena)
    end
    return nothing
end

@inline function TP._record_event!(
        rec::TP.ExosphereRecorder{<:Exo.GriddedNeutralField, FT},
        t,
        r::SVector{3},
        v_before::SVector{3},
        v_after::SVector{3},
        ΔE,
        E_sec,
        kind::TP.ReactionKind,
        species_idx::Int16,
        channel_idx::Int16,
        state_before::Int8,
        state_after::Int8,
    ) where {FT}
    return TP._record_event!(
        rec, t, r, v_before, v_after, ΔE, E_sec, kind,
        species_idx, channel_idx, state_before, state_after,
        zero(SVector{3, FT}), zero(FT), Int16(0),
    )
end

function TP._make_local_recorder(
        rec::TP.ExosphereRecorder{<:Exo.GriddedNeutralField, FT}
    ) where {FT}
    f = rec.field
    dims = size(f.n)[1:(ndims(f.n) - 1)]
    ns = Exo.n_components(f)
    src_loc = f.sources === nothing ? nothing :
        Exo.NeutralSourceBuffer(eltype(f.sources.dn), dims, ns)
    pbuf_loc = f.particles === nothing ? nothing :
        Exo.NeutralParticleBuffer(
            eltype(f.n), max(length(f.particles.particles), 64);
            resizable = f.particles.resizable,
        )
    f_loc = Exo.GriddedNeutralField(
        f.grid, f.n, f.u, f.T, f.masses, src_loc, pbuf_loc,
        f.attenuation, f.background, f.Rp,
    )
    return TP.ExosphereRecorder{typeof(f_loc), FT}(
        f_loc, rec.mass, rec.weight, rec.default_species, rec.record_ena
    )
end

function TP._merge_recorder!(
        dst::TP.ExosphereRecorder{<:Exo.GriddedNeutralField},
        src::TP.ExosphereRecorder{<:Exo.GriddedNeutralField},
    )
    if dst.field.sources !== nothing && src.field.sources !== nothing
        Exo.merge_sources!(dst.field.sources, src.field.sources)
    end
    if dst.field.particles !== nothing && src.field.particles !== nothing
        for p in Exo.active_particles(src.field.particles)
            Exo.deposit_neutral_particle!(dst.field, p)
        end
    end
    return dst
end

function TP._adapt_recorder_for_backend(
        rec::TP.ExosphereRecorder{<:Exo.GriddedNeutralField}, backend
    )
    if rec.field.particles !== nothing
        throw(
            ArgumentError(
                "ExosphereRecorder with a NeutralParticleBuffer (particle_capacity > 0) " *
                    "is only supported on CPU backends; construct GriddedNeutralField with " *
                    "particle_capacity = 0 for GPU source deposition."
            )
        )
    end
    if nameof(typeof(backend)) !== :JLBackend &&
            rec.field.sources !== nothing &&
            !hasproperty(rec.field.sources, :dmom_x)
        throw(
            ArgumentError(
                "ExosphereRecorder requires atomic SoA NeutralSourceBuffer on GPU " *
                    "backends; use CPU or JLBackend with Exosphere v0.1.0."
            )
        )
    end
    return Adapt.adapt(backend, rec)
end

function _sync_source_buffers!(host_src, dev_src)
    copyto!(host_src.dn, dev_src.dn)
    if hasproperty(host_src, :dmom_x) && hasproperty(dev_src, :dmom_x)
        copyto!(host_src.dmom_x, dev_src.dmom_x)
        copyto!(host_src.dmom_y, dev_src.dmom_y)
        copyto!(host_src.dmom_z, dev_src.dmom_z)
    else
        copyto!(host_src.dmom, dev_src.dmom)
    end
    copyto!(host_src.dE, dev_src.dE)
    return nothing
end

function TP._sync_recorder_from_backend!(
        host_rec::TP.ExosphereRecorder{<:Exo.GriddedNeutralField},
        dev_rec::TP.ExosphereRecorder{<:Exo.GriddedNeutralField},
    )
    (
        host_rec.field === dev_rec.field ||
            host_rec.field.sources === nothing ||
            dev_rec.field.sources === nothing
    ) && return nothing
    _sync_source_buffers!(host_rec.field.sources, dev_rec.field.sources)
    return nothing
end

end # module TestParticleExosphereExt
